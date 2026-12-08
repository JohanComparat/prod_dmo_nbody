# Using the outputs

The products of the finished runs reach the emulators through releases.
`prod-dmo-nbody release build <version>` reads the product files of every run whose finalise stage is done, or of one stage of the suite with `--stage`.
It writes `$PDN_DATA/releases/<version>/`, which `prod_dmo_nbody.load` reads.
This page gives what a release holds and how to load it.

## A release

| File | Content |
|---|---|
| `hmf_<mdef>.h5` | the mass function as one table (group `table`), one row per run, output and mass bin with haloes; then the groups `hmf/<mdef>` of every output |
| `pk_mm.h5`, `pk_hm_<mdef>.h5`, `pk_hh_<mdef>.h5` | the matter, halo-matter and halo power spectra as one table on the $k$ grid of `emu_pk` (group `table`), then the shells of every output as measured |
| `bias_<mdef>.h5`, `conc_<mdef>.h5`, `bnl_<mdef>.h5`, `bnl_sigma.h5` | the bias and its $k \to 0$ fit, the concentrations, $\beta^{\rm NL}$ and $\sigma(R)$ |
| `accretion_<mdef>.h5`, `accretion_dyn_200m.h5` | the growth of the haloes between two outputs, and their accretion rate over one crossing time |
| `profiles_200m.h5`, `halotable.h5`, `halostats.h5`, `subhalos.h5`, `alignments.h5` | the profiles, the halo tables, the halo statistics, the subhaloes and the alignments |
| `cosmologies.csv` | each cosmology and its vector $\theta$ |
| `outputs.csv` | run, output, $a$, $z$ and the sha256 of each product file |
| `MANIFEST.json` | the runs, the sha256 of every product file read and of every file written, the code version and the sha256 of the suite |

Every file but the table holds the groups of each output as `/<run>/out_<NNN>/<group>`, with the datasets, units and attributes of the product files ([Product files](products.md)).
The matter and halo modes (`spectra/modes`, `halostats/modes`) stay in the product files.
They are the largest groups, and the emulators are trained on the other groups.

A release is built from the product files alone.
It refuses a product file whose sha256 differs from that of its ledger record.
The same products give files with the same bytes.
A release is written to a temporary directory and renamed, and an existing version is kept as it is.

## The table of the mass function

Each row holds the cosmology vector `theta`, $(\Omega_{\rm b}, \Omega_{\rm m}, H_0, n_{\rm s}, 10^9 A_{\rm s}, w_0, w_a, \sum m_\nu)$, in the order and with the names of `emu_hmf.box.PARAMS`.
The mass of a bin is its mean mass $M$.
$\sigma(M)$ is the top-hat variance of the linear power spectrum of the cosmology at the Lagrangian radius of $M$ in the mean density of the cb field, grown to the output with the growth factor.
`dlnsigma_dlnm` is its logarithmic slope, and `nu` is $1.686/\sigma$.
The multiplicity is $f(\sigma) = ({\rm d}n/{\rm d}\ln M)\,(M/\bar\rho_{\rm cb})\,|{\rm d}\ln\sigma/{\rm d}\ln M|^{-1}$, with the Poisson error of the bin.
`n_particles` is $M$ over the particle mass, so that a resolution cut is made when the table is loaded.
A release refuses the runs with massive neutrinos until their $\sigma(M)$ is built from the power spectrum of the cb field.

## The tables of the power spectra

The power spectra are rebinned onto the $k$ grid of `emu_pk`: 411 nodes evenly spaced in $\ln k$ from $10^{-4}$ to 300 h/Mpc.
Each node holds the mean of the shells whose $k$ lies between the geometric midpoints around it, weighted by their modes, and `n_modes` holds the modes summed.
A node without a shell is NaN.
At low $k$, where the shells are $2\pi/L$ apart, most nodes are NaN.
A row is one run and output (`pk_mm.h5`) or one run, output and mass bin (`pk_hm_<mdef>.h5`, `pk_hh_<mdef>.h5`), with `theta`, `z`, `shot_noise`, `kmax` and `k_nyquist_particles`.
The product files keep the shells as measured, with their exact mode counts.

## Loading

```python
from prod_dmo_nbody import load

rows = load.load_training_set("hmf", mdef="200m", zmax=2.0, min_particles=20)   # the latest release
rows["theta"].shape, rows["sigma"].shape, rows["f"].shape                         # (n, 8), (n,), (n,)

from emu_hmf.model import HmfCorrection
f_emu = HmfCorrection().fsigma(rows["sigma"][0], rows["theta"][0], rows["z"][0])

pk = load.load_spectra("mm", zmax=2.0, nyquist_factor=1.0)   # P_mm on emu_pk's grid, NaN beyond k_Nyq
pk["k"].shape, pk["pk"].shape                                  # (411,), (n, 411)

load.ratio_pairs()                    # (run, its twin at Planck) for the ratio boxes
load.stacked("bias_200m", "c00_L2896_N0420", 131)   # the groups of one output in a release file
load.run_products("c00_L2896_N0420", 131)            # the groups of one product file
```

A ratio box shares the phases of its twin at Planck, of the same geometry, so the ratio of their measurements cancels the resolution and most of the cosmic variance.
