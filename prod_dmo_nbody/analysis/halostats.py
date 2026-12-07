"""Halo statistics of one output from its catalogue and the kept modes: quadratic and tidal bias, secondary bias,
subhaloes and alignments (items B2-B5 of the work plan).

The catalogue of an output is not kept (except in the runs that keep their catalogues), so they are measured at
the output, after the other products.
The distinct haloes are binned in M200m (Rockstar's ``M200b``) with the adaptive bins of the halo power spectra
(:func:`~prod_dmo_nbody.analysis.bias.adaptive_edges`, at least 200 haloes from 50 particles), so that the bins of
``halostats/bias2``, ``subhalos`` and ``alignments`` are those of ``bias/200m``.
The initial field is the matter modes of output 0 grown to the output with the linear growth factor; without it,
the quadratic, tidal and secondary bias and the alignments are NaN.

* ``halostats/bias2``: for each bin, the halo modes are regressed on the final matter modes and on the operators
  delta_L^2 and s_L^2 of the initial field smoothed by a Gaussian of radius R (:data:`R_SMOOTH`),

      delta_h(k) = b1 delta_m(k) + b2/2 [delta_L^2](k) + bs2 [s_L^2](k) + noise,

  over the modes with ``0 < |k| <=`` :data:`K_FIT` and k_z > 0, by least squares (:func:`regress`).
  This is the Eulerian expansion to second order (Desjacques, Jeong & Schmidt 2018, Phys. Rep. 733, 1, eq. 2.79),
  with the quadratic operators of the linear field, the method of Schmittfull, Baldauf & Seljak (2015, PRD 91,
  043530).
  The feasibility study found b2 of this fit degenerate with b1 on N-body haloes, so ``halostats/modes`` keeps
  the halo modes of every bin for a later estimator.
* ``halostats/secondary``: in adaptive bins of at least :data:`N_SECONDARY` haloes, b of the lower and upper
  quartiles of each property of :data:`PROPERTIES`, from the cross of the halo modes with the grown initial
  modes at k <= :data:`K_BIAS` (:func:`~prod_dmo_nbody.analysis.bnl.bias_cross`); each quartile holds at least
  200 haloes.
* ``subhalos``: the subhaloes above 50 particles of M_vir, assigned to their distinct halo
  (:func:`~prod_dmo_nbody.io.rockstar.ultimate_hosts`), counted per host bin in mu = M_vir,sub / M200m,host and
  r / R200m,host.
* ``alignments``: for the distinct haloes above :data:`SHAPE_MIN_PARTICLES` particles of M_vir, the regression
  b_K = sum e_ij s_ij / sum s_ij s_ij of the orientation tensor of the major axis, e_ij = a_i a_j - delta_ij / 3,
  on the tidal tensor of the smoothed initial field at the halo, s_ij = (k_i k_j / k^2 - delta_ij / 3) delta_L
  (the linear alignment of Catelan, Kamionkowski & Blandford 2001, MNRAS 320, L7), and <(a . v_n)^2> for the
  eigenvectors v_n of s_ij by increasing eigenvalue (1/3 each for random axes; v_1 is the direction of stretching).

Ported from the feasibility study (``wp1feas/halostats.py``, format 1), with the adaptive bins in place of fixed
bins of 0.25 dex, and the lengths in comoving Mpc/h.
"""

import numpy as np
import scipy.fft as sfft
from scipy.ndimage import map_coordinates

from prod_dmo_nbody import cosmology
from prod_dmo_nbody.analysis import bias, bnl
from prod_dmo_nbody.analysis.mesh import Mesh
from prod_dmo_nbody.io.store import Column, Group

K_FIT = 0.12
"""Largest ``|k|`` of the regression of ``halostats/bias2``, in h/Mpc (feasibility)."""
K_BIAS = bnl.K_BIAS
"""Largest ``|k|`` of the secondary bias, in h/Mpc."""
R_SMOOTH = (2.5, 5.0, 10.0)
"""Gaussian smoothing radii of the operators and of the tidal field, in Mpc/h; b2 depends on them."""
MIN_PARTICLES = bias.MIN_PARTICLES
"""Smallest distinct halo of the bins, in particles of M200m, and smallest subhalo, in particles of M_vir."""
N_SECONDARY = 4 * bias.N_PER_BIN
"""Fewest haloes of a bin of the secondary bias, so that each quartile holds at least 200."""
PROPERTIES = (("c200m", "R200m / r_s"), ("spin_bullock", "Bullock spin"), ("xoff_rvir", "X_off / R_vir"),
              ("c_to_a", "axis ratio c/a"), ("t_u", "T/|U|"))
"""The properties of the secondary bias and their descriptions."""
SAMPLES = ("all", "lower quartile", "upper quartile")
MU_EDGES = np.round(np.arange(-4.0, 0.0001, 0.1), 6)
"""Edges of log10(M_vir,sub / M200m,host)."""
R_SUB_EDGES = np.geomspace(0.01, 2.0, 31)
"""Edges of the distance of a subhalo to the centre of its host, in R200m of the host."""
SHAPE_MIN_PARTICLES = 500
"""Smallest halo of the alignments, in particles of M_vir."""
MIN_SHAPES = 10
"""Fewest haloes of a bin with alignments."""
MIN_REF_MODES = 10
"""Fewest modes of a regression; a box whose fundamental mode is above K_FIT has none."""
NG_MAX = 512
"""Largest mesh of the halo fields and of the operators."""
ESTIMATOR_B2 = ("delta_h = b1 delta_m + b2/2 [delta_L^2] + bs2 [s_L^2], least squares over 0 < |k| <= k_fit, "
                "k_z > 0; operators of the grown initial field smoothed by a Gaussian of radius R")


def reference_modes(box, kmax):
    """Return the integer wavevectors (n, 3) with q_z > 0 and ``0 < |k| <= kmax`` (h/Mpc): independent modes."""
    kf = 2.0 * np.pi / box
    qmax = int(np.floor(kmax / kf))
    q = np.arange(-qmax, qmax + 1)
    qx, qy, qz = np.meshgrid(q, q, np.arange(1, qmax + 1), indexing="ij")
    keep = (qx**2 + qy**2 + qz**2) * kf**2 <= kmax**2
    return np.stack([qx[keep], qy[keep], qz[keep]], axis=1).astype(np.int64)


def mesh_size(box, kmax, ng_max=NG_MAX):
    """Return the even mesh whose Nyquist frequency is about 4 kmax (at least 16 cells, at most `ng_max`)."""
    return int(max(16, min(ng_max, 2 * np.ceil(2.0 * kmax * box / np.pi))))


def at(d, q):
    """Return the rfft modes `d` of a mesh at the integer wavevectors `q` (q_z >= 0); raise if beyond the mesh."""
    n = d.shape[0]
    if len(q) and np.abs(q).max() >= n // 2:
        raise ValueError(f"the {n}^3 mesh does not hold every wavevector (largest component {np.abs(q).max()})")
    return d[q[:, 0] % n, q[:, 1] % n, q[:, 2]]


def halo_modes(box, ng, pos, q, workers=None):
    """Return the density modes of the haloes at `pos` (Mpc/h), painted on an ng^3 mesh, at the wavevectors `q`."""
    return at(Mesh(box, ng).add(np.asarray(pos, np.float64)).modes(workers), q)


def operators(index, delta, box, ng, radius, ref, workers=None):
    """Return [delta_L^2] and [s_L^2] at the modes `ref`, the six s_ij grids and the smoothed delta_L grid.

    Parameters
    ----------
    index, delta : numpy.ndarray
        Integer wavevectors (n, 3) and values of the modes of the linear field, ``P = |delta|^2 / V``.
    box : float
        Side of the box, in Mpc/h.
    ng : int
        Side of the mesh of the operators; its Nyquist frequency must exceed the modes and k_fit.
    radius : float
        Gaussian smoothing radius, in Mpc/h.
    ref : numpy.ndarray
        Integer wavevectors (m, 3) at which the operators are returned.

    Returns
    -------
    tuple
        ([delta_L^2](ref), [s_L^2](ref), s_ij as six float32 (ng, ng, ng) grids in the order xx, yy, zz, xy, xz,
        yz, delta_L(x) smoothed); the grids sample x = i L / ng.
    """
    index = np.asarray(index, np.int64)
    kf = 2.0 * np.pi / box
    g = np.zeros((ng, ng, ng // 2 + 1), complex)
    keep = (np.abs(index[:, 0]) < ng // 2) & (np.abs(index[:, 1]) < ng // 2) & (index[:, 2] < ng // 2)
    g[index[keep, 0] % ng, index[keep, 1] % ng, index[keep, 2]] = np.asarray(delta)[keep]
    qx = sfft.fftfreq(ng, 1.0 / ng)[:, None, None]
    qy = sfft.fftfreq(ng, 1.0 / ng)[None, :, None]
    qz = sfft.rfftfreq(ng, 1.0 / ng)[None, None, :]
    q2 = qx**2 + qy**2 + qz**2
    g *= np.exp(-0.5 * q2 * kf**2 * radius**2)
    norm = ng**3 / box**3  # delta(x) = irfftn(delta_k) ng^3 / V
    dx = sfft.irfftn(g, s=(ng,) * 3, workers=workers) * norm
    with np.errstate(invalid="ignore", divide="ignore"):
        inv = np.where(q2 > 0, 1.0 / q2, 0.0)
    comps = []
    for a, b in ((qx, qx), (qy, qy), (qz, qz), (qx, qy), (qx, qz), (qy, qz)):
        t = a * b * inv - (1.0 / 3.0 if a is b else 0.0)
        comps.append((sfft.irfftn(g * t, s=(ng,) * 3, workers=workers) * norm).astype(np.float32))
    s2 = sum(c.astype(float) ** 2 for c in comps[:3]) + 2.0 * sum(c.astype(float) ** 2 for c in comps[3:])

    def to_k(f):
        return at(sfft.rfftn(f - f.mean(), workers=workers) * box**3 / ng**3, ref)

    return to_k(dx**2), to_k(s2), comps, dx


def regress(y, xs):
    """Return the least-squares coefficients of complex `y` on the complex columns `xs`, and their covariance.

    The real and imaginary parts are independent observations; the covariance is the residual variance times
    the inverse normal matrix.
    """
    a = np.concatenate([np.stack([x.real for x in xs], 1), np.stack([x.imag for x in xs], 1)])
    b = np.concatenate([y.real, y.imag])
    coef, *_ = np.linalg.lstsq(a, b, rcond=None)
    r = b - a @ coef
    s2 = (r @ r) / max(1, len(b) - len(xs))
    return coef, s2 * np.linalg.inv(a.T @ a)


def tidal_at(comps, pos, box):
    """Return the tensors s_ij (n, 3, 3) of the six grids `comps` interpolated (trilinear, periodic) at `pos`."""
    ng = comps[0].shape[0]
    c = (np.asarray(pos, float) / box * ng).T
    v = [map_coordinates(g, c, order=1, mode="grid-wrap") for g in comps]
    t = np.empty((len(pos), 3, 3))
    t[:, 0, 0], t[:, 1, 1], t[:, 2, 2] = v[0], v[1], v[2]
    t[:, 0, 1] = t[:, 1, 0] = v[3]
    t[:, 0, 2] = t[:, 2, 0] = v[4]
    t[:, 1, 2] = t[:, 2, 1] = v[5]
    return t


def alignment(axes, tid, min_shapes=MIN_SHAPES):
    """Return b_K, its error and <(a . v_n)^2> (n = 1, 2, 3) of unit major axes `axes` (n, 3) in tidal tensors `tid`.

    b_K = sum e_ij s_ij / sum s_ij s_ij with e_ij = a_i a_j - delta_ij / 3; its error is that of the per-halo
    residuals.  With fewer than `min_shapes` haloes every number is NaN.
    """
    if len(axes) < min_shapes:
        return np.nan, np.nan, np.full(3, np.nan)
    e = axes[:, :, None] * axes[:, None, :] - np.eye(3) / 3.0
    ss = np.einsum("nij,nij->n", tid, tid).sum()
    bk = np.einsum("nij,nij->n", e, tid).sum() / ss
    err = np.sqrt((np.einsum("nij,nij->n", e - bk * tid, tid) ** 2).sum()) / ss
    _, vec = np.linalg.eigh(tid)  # ascending eigenvalues
    return float(bk), float(err), (np.einsum("ni,nij->nj", axes, vec) ** 2).mean(axis=0)


def subhalo_counts(hosts_m200m, hosts_pos, host_bin, nb, subs_mvir, subs_pos, subs_host, box, a, omega_m):
    """Return the counts [bin, mu, r] of subhaloes in mu = M_vir,sub / M200m,host and r / R200m,host.

    `subs_host` indexes the host of each subhalo in the host arrays; a subhalo of a host outside every bin
    (``host_bin`` = -1) is not counted.
    """
    counts = np.zeros((nb, len(MU_EDGES) - 1, len(R_SUB_EDGES) - 1), np.int64)
    hb = host_bin[subs_host] if len(subs_host) else np.zeros(0, int)
    m_h = np.asarray(hosts_m200m, float)[subs_host]
    d = np.asarray(subs_pos, float) - np.asarray(hosts_pos, float)[subs_host]
    d -= box * np.rint(d / box)
    with np.errstate(divide="ignore", invalid="ignore"):
        rr = np.sqrt((d**2).sum(axis=1)) / cosmology.radius(m_h, "200m", a, omega_m)
        mu = np.log10(np.asarray(subs_mvir, float) / m_h)
    for i in range(nb):
        s = hb == i
        counts[i] = np.histogram2d(mu[s], rr[s], [MU_EDGES, R_SUB_EDGES])[0]
    return counts


def _bins(m, edges):
    b = np.digitize(m, edges) - 1
    b[(b < 0) | (b >= len(edges) - 1)] = -1
    return b


def groups(hosts, subs, *, box, a, omega_m, particle_mass, d_m, initial=None, workers=None):
    """Return the groups ``halostats/bias2``, ``halostats/modes``, ``halostats/secondary``, ``subhalos`` and
    ``alignments`` of one output.

    Parameters
    ----------
    hosts : dict
        Rockstar's columns of the distinct haloes, with ``pos`` (n, 3) in Mpc/h.
    subs : dict
        ``pos`` (Mpc/h), ``Mvir`` (Msun/h) and ``host`` (index in `hosts`) of the subhaloes.
    box, a, omega_m, particle_mass : float
        The run (Mpc/h, Msun/h) and the scale factor of the output.
    d_m : numpy.ndarray
        Matter modes of the unfolded mesh of the output (:meth:`~prod_dmo_nbody.analysis.mesh.Mesh.modes`).
    initial : dict, optional
        Output 0: its ``a``, the ``index`` and ``delta`` of its matter modes.
    workers : int, optional
        Threads of the FFTs.
    """
    kf = 2.0 * np.pi / box
    m200 = np.asarray(hosts["M200b"], float)
    pos = np.asarray(hosts["pos"], float)
    m_min = MIN_PARTICLES * particle_mass
    edges = bias.adaptive_edges(m200, m_min)
    nb = len(edges) - 1
    b_of = _bins(m200, edges)
    n_halos = np.bincount(b_of[b_of >= 0], minlength=nb)[:nb].astype(np.int64)
    mean_mass = np.array([m200[b_of == i].mean() if n_halos[i] else np.nan for i in range(nb)])
    nr = len(R_SMOOTH)

    # the reference modes and the initial field grown to the output
    k_fit, reach, ref, lin, ic = 0.0, 0.0, np.zeros((0, 3), np.int64), np.zeros(0, complex), None
    if initial is not None:
        idx0 = np.asarray(initial["index"], np.int64)
        g = cosmology.growth_factor(a, omega_m) / cosmology.growth_factor(initial["a"], omega_m)
        ic = (idx0, np.asarray(initial["delta"], complex) * g)
        reach = kf * np.sqrt((idx0.astype(float) ** 2).sum(axis=1)).max()
        k_fit = min(K_FIT, reach, kf * (d_m.shape[0] // 2 - 1))
        ref = reference_modes(box, k_fit)
        lin, _ = bnl.lookup(*ic, ref)
    fits = ic is not None and len(ref) >= MIN_REF_MODES
    ng_h = mesh_size(box, max(k_fit, kf))
    mat = at(d_m, ref)
    hv = [halo_modes(box, ng_h, pos[b_of == i], ref, workers) if fits and n_halos[i] >= bias.N_PER_BIN else None
          for i in range(nb)]

    # quadratic and tidal bias, and alignments
    coef = np.full((nr, nb, 3), np.nan)
    cov = np.full((nr, nb, 3, 3), np.nan)
    axes = np.stack([hosts["A[x]"], hosts["A[y]"], hosts["A[z]"]], axis=1).astype(float)
    norm = np.linalg.norm(axes, axis=1)
    shape_ok = (np.asarray(hosts["Mvir"], float) >= SHAPE_MIN_PARTICLES * particle_mass) & (norm > 0) & (b_of >= 0)
    axes = axes[shape_ok] / norm[shape_ok, None]
    b_shape = b_of[shape_ok]
    n_shape = np.bincount(b_shape, minlength=nb)[:nb].astype(np.int64)
    bk, bk_err, cos2 = np.full((nr, nb), np.nan), np.full((nr, nb), np.nan), np.full((nr, nb, 3), np.nan)
    jac = np.diag([1.0, 2.0, 1.0])
    for ir, rad in enumerate(R_SMOOTH if fits else ()):
        k_cut = min(reach, 6.0 / rad)
        # no aliasing of the squares onto k <= k_fit: k_Ny >= k_cut + k_fit / 2
        ng_op = min(NG_MAX, 2 * int(np.ceil(((k_cut + k_fit / 2) * box / np.pi + 2) / 2)))
        sel = kf * np.sqrt((ic[0].astype(float) ** 2).sum(axis=1)) <= k_cut
        od2, os2, comps, _ = operators(ic[0][sel], ic[1][sel], box, ng_op, rad, ref, workers)
        for i in range(nb):
            if hv[i] is not None:
                c, v = regress(hv[i], [mat, od2, os2])
                coef[ir, i], cov[ir, i] = jac @ c, jac @ v @ jac
        tid = tidal_at(comps, pos[shape_ok], box)
        del comps
        for i in range(nb):
            s = b_shape == i
            bk[ir, i], bk_err[ir, i], cos2[ir, i] = alignment(axes[s], tid[s])
    ratios = {}
    for name in ("b_to_a", "c_to_a"):
        v = np.asarray(hosts[name], float)[shape_ok]
        ratios[name] = np.array([np.median(v[b_shape == i]) if n_shape[i] else np.nan for i in range(nb)])

    # secondary bias
    edges3 = bias.adaptive_edges(m200, m_min, n_per_bin=N_SECONDARY)
    nb3 = len(edges3) - 1
    b3 = _bins(m200, edges3)
    n3 = np.bincount(b3[b3 >= 0], minlength=nb3)[:nb3].astype(np.int64)
    r200 = cosmology.radius(m200, "200m", a, omega_m)
    with np.errstate(invalid="ignore", divide="ignore"):
        prop = {"c200m": r200 / (1e-3 * np.asarray(hosts["Rs"], float)),
                "spin_bullock": np.asarray(hosts["spin_bullock"], float),
                "xoff_rvir": np.asarray(hosts["Xoff"], float) / np.asarray(hosts["Rvir"], float),
                "c_to_a": np.asarray(hosts["c_to_a"], float), "t_u": np.asarray(hosts["T/|U|"], float)}
    np_ = len(PROPERTIES)
    sb, sb_err = np.full((np_, nb3, 3), np.nan), np.full((np_, nb3, 3), np.nan)
    smed = np.full((np_, nb3, 2), np.nan)
    low = (kf * np.sqrt((ref.astype(float) ** 2).sum(axis=1)) <= K_BIAS) if fits else np.zeros(0, bool)
    if fits and low.sum() >= 3:
        ref_low, lin_low, ones = ref[low], lin[low], np.ones(int(low.sum()))
        ng_b = mesh_size(box, K_BIAS)
        every = np.ones(len(ref_low), bool)
        for i in np.flatnonzero(n3 >= N_SECONDARY):
            in_bin = b3 == i
            for ip, (name, _) in enumerate(PROPERTIES):
                v = prop[name]
                ok = in_bin & np.isfinite(v)
                q1, q3 = np.percentile(v[ok], [25, 75])
                for j, s in enumerate((ok, ok & (v <= q1), ok & (v >= q3))):
                    h = halo_modes(box, ng_b, pos[s], ref_low, workers)
                    sb[ip, i, j], sb_err[ip, i, j] = bnl.bias_cross(h, lin_low, ones, every)
                smed[ip, i] = np.median(v[ok & (v <= q1)]), np.median(v[ok & (v >= q3)])

    # subhaloes
    sub_ok = np.asarray(subs["Mvir"], float) >= m_min
    counts = subhalo_counts(m200, pos, b_of, nb, np.asarray(subs["Mvir"], float)[sub_ok],
                            np.asarray(subs["pos"], float).reshape(-1, 3)[sub_ok],
                            np.asarray(subs["host"], np.int64)[sub_ok], box, a, omega_m)

    me = Column(np.asarray(edges, float), "Msun/h", "bin edges in M200m of the distinct haloes")
    nh = Column(n_halos, "1", "distinct haloes per bin")
    mm = Column(mean_mass, "Msun/h", "mean M200m of the haloes of each bin")
    rs = Column(np.asarray(R_SMOOTH, float), "Mpc/h", "Gaussian smoothing radius of the operators")
    hm = np.full((nb, len(ref)), np.nan + 0j, dtype=np.complex64)
    for i in range(nb):
        if hv[i] is not None:
            hm[i] = hv[i]
    return [
        Group("halostats/bias2", {
            "mass_edges": me, "n_halos": nh, "mean_mass": mm, "r_smooth": rs,
            "b1": Column(coef[:, :, 0], "1", "coefficient of delta_m [radius, mass]"),
            "b2": Column(coef[:, :, 1], "1", "b2 [radius, mass]; not validated on N-body haloes"),
            "bs2": Column(coef[:, :, 2], "1", "coefficient of s_L^2 [radius, mass]"),
            "cov": Column(cov, "1", "covariance of (b1, b2, bs2) [radius, mass, 3, 3]"),
        }, {"mass_definition": "200m", "estimator": ESTIMATOR_B2, "k_fit": float(k_fit), "n_ref_modes": len(ref),
            "ng": int(ng_h), "min_haloes": bias.N_PER_BIN}),
        Group("halostats/modes", {
            "mass_edges": me, "n_halos": nh,
            "index": Column(ref.astype(np.int32), "1", "integer wavevector, 0 < |k| <= k_fit, q_z > 0"),
            "delta": Column(hm, "(Mpc/h)^3", "density modes of the distinct haloes of each bin [mass, mode]; "
                                             "NaN in a bin below min_haloes"),
        }, {"mass_definition": "200m", "k_fit": float(k_fit), "ng": int(ng_h), "min_haloes": bias.N_PER_BIN}),
        Group("halostats/secondary", {
            "mass_edges": Column(np.asarray(edges3, float), "Msun/h", "bin edges in M200m, at least "
                                 f"{N_SECONDARY} haloes each"),
            "n_halos": Column(n3, "1", "distinct haloes per bin"),
            "b": Column(sb, "1", "b of the cross with the grown initial modes [property, mass, sample]"),
            "b_err": Column(sb_err, "1", "error of b from the residuals of the modes"),
            "property_median": Column(smed, "1", "median of the property in the lower and upper quartiles "
                                                 "[property, mass, 2]"),
        }, {"mass_definition": "200m", "k_bias": float(K_BIAS), "min_haloes": N_SECONDARY,
            "properties": ",".join(p for p, _ in PROPERTIES), "samples": ",".join(SAMPLES)}),
        Group("subhalos", {
            "mass_edges": me, "n_hosts": Column(n_halos, "1", "distinct haloes per bin"),
            "counts": Column(counts, "1", f"subhaloes above {MIN_PARTICLES} particles of M_vir [mass, mu, r]"),
            "mu_edges": Column(MU_EDGES, "1", "edges of log10(M_vir,sub / M200m,host)"),
            "r_edges": Column(R_SUB_EDGES, "1", "edges of the distance to the host centre, in R200m of the host"),
            "mu_complete": Column(np.log10(m_min / np.asarray(edges[:-1], float)), "1",
                                  "log10 mu above which every host of the bin resolves its subhaloes"),
        }, {"mass_definition": "200m (hosts), vir (subhaloes)", "min_particles": MIN_PARTICLES}),
        Group("alignments", {
            "mass_edges": me, "r_smooth": rs,
            "n_shape": Column(n_shape, "1", f"distinct haloes above {SHAPE_MIN_PARTICLES} particles of M_vir "
                                            "with a major axis"),
            "b_k": Column(bk, "1", "regression of the major-axis orientation tensor on s_ij [radius, mass]"),
            "b_k_err": Column(bk_err, "1", "error of b_k from the per-halo residuals"),
            "cos2": Column(cos2, "1", "<(a . v_n)^2> for the eigenvectors of s_ij by increasing eigenvalue "
                                      "[radius, mass, n]"),
            "b_to_a_median": Column(ratios["b_to_a"], "1", "median b/a of those haloes"),
            "c_to_a_median": Column(ratios["c_to_a"], "1", "median c/a of those haloes"),
        }, {"mass_definition": "200m (bins), vir (selection)", "min_particles": SHAPE_MIN_PARTICLES,
            "min_haloes": MIN_SHAPES}),
    ]
