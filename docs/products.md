# Product files

Every output of a run leaves one HDF5 file, `$PDN_DATA/runs/<id>/products/out_<NNN>.h5`, in place of its particles.
This page gives the layout of the file, the groups it holds and how to read it.
The releases, which gather the products of many runs into tables, are in [Using the outputs](using_outputs.md).

## Layout

The root group carries `format` (`prod_dmo_nbody.products/1`), `run_id`, `output`, `a`, `z`, `code_version` and `suite_sha256`.
Each product is a group.
A `{mdef}` in its name is one of vir, 200m, 200c and 500c, and the group then carries a `mass_definition` attribute equal to it.
Every dataset carries `units` and `description` attributes.
The file is written to a temporary name and renamed once complete, so a file under its final name is always whole.
The writer refuses a group that departs from its schema: a missing dataset or attribute, a wrong unit, shape or dtype, or a non-finite value where the schema requires finite ones.
`prod_dmo_nbody.io.store.check` lists the departures of an existing file.

## Groups

```{include} _generated/products_schema.md
```

### Power spectra

We measure the power spectra on cloud-in-cell meshes of side $\min(N, 1024)$, interlaced (Sefusatti et al. 2016) and divided by the window.
The meshes cover foldings 1, 4, 16, 64, ... of the box (Jenkins et al. 1998).
Each fold contributes the shells up to half its Nyquist frequency beyond those of the fold before.
The folds of each geometry are the fewest that reach the largest $k$ of the power spectrum.

- For the matter, the largest $k$ is four times the Nyquist frequency of the particles, $k_{\rm Nyq} = \pi N / L$, and at most 300 h/Mpc, the top of the $k$ grid of `emu_pk`.
- For the haloes, it is $k_{\rm Nyq}$, and at most 10 h/Mpc, the top of the range `emu_pk` is trusted in.

The halo fields are painted on the folded meshes of the matter and crossed with them fold by fold.
Beyond $k_{\rm Nyq}$ the matter power spectrum carries the discreteness of the particles.
`spectra/mm` stores `k_nyquist_particles` and `kmax`, and the loaders cut at a multiple of the former ([Using the outputs](using_outputs.md)).
The power spectra include their shot noise.
`spectra/mm` carries $V/N_{\rm p}$ as `shot_noise`, and the halo power spectra carry the value of each mass bin.

```{include} _generated/suite_folds.md
```

β^NL keeps its own mesh, of Nyquist frequency 3 h/Mpc where the particles and a side of 512 allow, as in Mead & Verde (2021).
Its power spectra stop at 1.5 h/Mpc.

### Mass bins

The halo mass function counts the distinct haloes in bins of 0.1 dex, with the Poisson error.
The halo power spectra, the bias and the concentrations use bins of $M_\Delta$ that hold at least 200 distinct haloes each, built from slices of 0.05 dex down to 50 particles.
Their edges differ from output to output and are stored in each group.
β^NL uses 24 fixed bins of peak height from 0.3 to 5.1, the same in every output and run.
The accretion rates use the bins of 0.1 dex of the mass function, so that their bins, outputs and runs can be added.

### Large-scale bias

`bias/<mdef>` holds the large-scale bias of every bin by five methods, each under its name (`b_<method>`, `b_<method>_err`, `n_k_<method>`).

| Method | Estimator |
|---|---|
| `fit_hm` | $b_0$ of $b_0 + b_2 k^2$ fitted to $P_{\rm hm}/P_{\rm mm}$ at $k\le0.08$ h/Mpc, with at least four shells |
| `fit_hm_min3` | the same fit with at least three shells |
| `fit_hm_k012` | the same fit to $k\le0.12$ h/Mpc |
| `mean_hm` | the inverse-variance mean of $P_{\rm hm}/P_{\rm mm}$ at $k\le0.1$ h/Mpc |
| `mean_hh` | the inverse-variance mean of $\sqrt{(P_{\rm hh}-V/N)/P_{\rm mm}}$ at $k\le0.1$ h/Mpc |

The products keep the five methods, and the choice between them is left to the user.
The fits also store `b2_<method>` and `chi2_dof_<method>`.

### Halo statistics

The halo statistics (`halostats/*`, `subhalos` and `alignments`) bin the distinct haloes in $M_{\rm 200m}$ with the edges of `bias/200m`.
The secondary bias uses bins of at least 800 haloes, so that each quartile holds 200.
The median $X_{\rm off}/R_{\rm vir}$ of `halostats/secondary` exceeds 1 in the bins of fewest particles, which is unphysical.
Until the columns of Rockstar are checked, we recommend leaving `Xoff` aside.

The quadratic, tidal and secondary bias and the alignments use the matter modes of output 0 grown to the output.
They are NaN when output 0 has no product file.
They are also NaN in boxes with fewer than ten independent modes at $|k|\le0.12$ h/Mpc, such as the 100 Mpc/h test boxes, which have nine.
In the feasibility study, b2 of `halostats/bias2` was degenerate with b1 on N-body haloes.
`halostats/modes` therefore keeps the halo modes of every bin at $|k|\le0.12$ h/Mpc for a later estimator.

### Profiles

`profiles/200m` keeps one row per sampled halo.
The sample is the distinct haloes above 1 000 particles of $M_{\rm 200m}$, at most 1 000 per 0.1 dex, drawn at random with the seed of the run and output.
Each row holds the particle counts in 40 logarithmic shells of $r/R_{\rm 200m}$ from 0.01 to 5, and the count inside 0.01 $R_{\rm 200m}$.
It also holds, per shell, the sums of the radial velocity, of its square and of the square of the tangential velocity.
The velocities are in physical km/s relative to the halo's velocity, without the Hubble flow.
A stacked profile in any bin of mass is the sum of the rows of its haloes.
The counts times `particle_mass` give $M(<r)$, for a refit of the concentration at any mass definition whose radius lies between 0.01 and 5 $R_{\rm 200m}$.

### Accretion rates

Rockstar gives every halo of an output its descendant in the next one.
The main progenitor of a halo is the most massive halo of the output before whose descendant it is.
Two groups follow the distinct haloes along these main branches.
[Accretion rates of the haloes](validation/accretion.md) tests them on laptop runs, and the numbers of this section are those of `c00_L0200_N0256` there.

`accretion/<mdef>` holds the growth since the output before, 50 to 110 Myr earlier, of the distinct haloes whose main progenitor is distinct.
Per mass bin it gives the mean, its error and the scatter of $\ln(M/M_{\rm p})$ and of $M - M_{\rm p}$, with $M_{\rm p}$ the mass of the main progenitor.
The mean accretion rate is `mean_dm / dt_gyr`, and $\Gamma = {\rm d}\ln M/{\rm d}\ln a$ is `mean_dlnm / dlna`.
The bins are in the midpoint mass $\sqrt{M M_{\rm p}}$, in which the noise of the two masses cancels to first order in the mean.
Bins of the mass at the output raise the mean and bins of the mass before lower it: at $z=0$ and 50 to 100 particles, $\Gamma$ is 0.55 in the midpoint mass, 0.81 and 0.30 in the two others, and above 1 000 particles 0.91, 0.94 and 0.88.
`mean_dlnm_final` and `mean_dlnm_initial` keep these two means as a bracket.
Over one interval the scatter is that of the masses: 2.8 to 6.2 in $\Gamma$ at $z=0$, against 0.8 to 0.9 over one crossing time.
The first output with haloes has no such group, nor has an output that Rockstar ran unlinked.

`accretion_dyn/200m` holds $\Gamma_{\rm dyn} = \Delta\ln M_{\rm 200m}/\Delta\ln a$ over one crossing time, $t_{\rm dyn} = 2R_{\rm 200m}/V_{\rm 200m} = a^{3/2}/(5H_0\sqrt{\Omega_{\rm m}})$, which is 5.19 Gyr at $z=0$ in c00.
Bera & Diemer (2026, Eqs. 3 and 4) fit the median of this rate as a function of the peak height, the slope of the linear power spectrum and the linear growth rate.
The earlier output is the one closest to one crossing time before, at most 0.25 $t_{\rm dyn}$ from it, and `lag_over_t_dyn` stores the interval.
The first output with this group is at $z=4.0$, 0.79 crossing times after the output at $z=5$; from $z=3.8$ the interval is within 7.4% of one crossing time, and from $z=2$ within 3.6%.
The sample is the distinct haloes of at least 50 particles whose main progenitor at the earlier output is distinct.
`counts` is their histogram in mass and in $\Gamma_{\rm dyn}$, from −5 to 15 in steps of 0.1, which gives the median in any bin of mass or of peak height.
The group also holds the 16th, 50th and 84th percentiles, the mean and the scatter of each mass bin with at least five haloes.
The median departs from the model of Bera & Diemer by −0.9 ± 0.7% at 50 to 100 particles, −2.0 ± 0.7% at 100 to 300 and −2.6 ± 1.1% above.
Bera & Diemer also require 50 particles of the progenitor.
That cut removes the haloes that grew most: the median then departs by −62% at 50 to 100 particles, −15% at 100 to 300 and −2.8% above.
`counts_min` is the histogram with their cut, and `n_below_min` counts the haloes it removes.

The 17 GADGET-4 runs at c00 keep their catalogues and merger trees, which give the complete histories.
`prod-dmo-nbody accretion <run>` adds the two groups to the product files of such a run when it was analysed before these groups existed.

## Reading a file

The files need only h5py:

```python
import h5py

with h5py.File("out_131.h5") as f:
    k = f["spectra/mm/k"][:]
    pk = f["spectra/mm/pk"][:]
    dn = f["hmf/200m/dndlnm"][:]
    print(f["hmf/200m/dndlnm"].attrs["units"], f.attrs["z"])
```

`prod_dmo_nbody.io.store.read` returns the attributes and the groups with their units.
