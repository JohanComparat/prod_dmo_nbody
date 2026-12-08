# References

This page lists the external codes and the papers this package builds on.
A publication that uses the products of the suite cites the codes of the first table.
Each reference links to its record in the NASA Astrophysics Data System, against which we checked its authors, journal, volume and page on 7 December 2026.
The h5py book has no record there.

## Codes of the runs

| Code | Use in this package | Reference |
|---|---|---|
| [GADGET-4](https://wwwmpa.mpa-garching.mpg.de/gadget4/) | gravity on the CPU nodes, the N-GenIC initial conditions, the light-cone mass shells | [Springel V., Pakmor R., Zier O., Reinecke M., 2021, MNRAS, 506, 2871](https://ui.adsabs.harvard.edu/abs/2021MNRAS.506.2871S) |
| [PKDGRAV3](https://bitbucket.org/dpotter/pkdgrav3) | gravity on the H100 nodes for the runs with massive neutrinos | [Potter D., Stadel J., Teyssier R., 2017, Comput. Astrophys. Cosmol., 4, 2](https://ui.adsabs.harvard.edu/abs/2017ComAC...4....2P) |
| [Rockstar](https://bitbucket.org/pbehroozi/rockstar-galaxies) | haloes of every output | [Behroozi P. S., Wechsler R. H., Wu H.-Y., 2013, ApJ, 762, 109](https://ui.adsabs.harvard.edu/abs/2013ApJ...762..109B) |
| [consistent-trees](https://bitbucket.org/pbehroozi/consistent-trees) | merger trees | [Behroozi P. S., Wechsler R. H., Wu H.-Y., Busha M. T., Klypin A. A., Primack J. R., 2013, ApJ, 763, 18](https://ui.adsabs.harvard.edu/abs/2013ApJ...763...18B) |
| [CAMB](https://camb.info) | linear power spectrum of every cosmology | [Lewis A., Challinor A., Lasenby A., 2000, ApJ, 538, 473](https://ui.adsabs.harvard.edu/abs/2000ApJ...538..473L) |
| [CLASS](https://github.com/lesgourg/class_public) | background and linear species of the PKDGRAV3 runs | [Blas D., Lesgourgues J., Tram T., 2011, JCAP, 07, 034](https://ui.adsabs.harvard.edu/abs/2011JCAP...07..034B) |
| [CONCEPT](https://github.com/jmd-dk/concept) | its class utility writes the CLASS tables that PKDGRAV3 reads | [Dakin J., Hannestad S., Tram T., 2022, MNRAS, 513, 991](https://ui.adsabs.harvard.edu/abs/2022MNRAS.513..991D) |
| [HEALPix](https://healpix.sourceforge.io) | pixels of the light-cone mass shells | [Górski K. M., Hivon E., Banday A. J., Wandelt B. D., Hansen F. K., Reinecke M., Bartelmann M., 2005, ApJ, 622, 759](https://ui.adsabs.harvard.edu/abs/2005ApJ...622..759G) |
| [FFTW](https://www.fftw.org) | Fourier transforms of GADGET-4 and PKDGRAV3 | [Frigo M., Johnson S. G., 2005, Proc. IEEE, 93, 216](https://ui.adsabs.harvard.edu/abs/2005IEEEP..93..216F) |

## Python packages

| Package | Reference |
|---|---|
| [NumPy](https://numpy.org) | [Harris C. R., et al., 2020, Nature, 585, 357](https://ui.adsabs.harvard.edu/abs/2020Natur.585..357H) |
| [SciPy](https://scipy.org) | [Virtanen P., et al., 2020, Nat. Methods, 17, 261](https://ui.adsabs.harvard.edu/abs/2020NaMet..17..261V) |
| [Numba](https://numba.pydata.org) | [Lam S. K., Pitrou A., Seibert S., 2015, Proc. Second Workshop on the LLVM Compiler Infrastructure in HPC, 1](https://ui.adsabs.harvard.edu/abs/2015llvm.confE...1L) |
| [h5py](https://www.h5py.org) | Collette A., 2013, Python and HDF5, O'Reilly |
| [mpi4py](https://mpi4py.readthedocs.io) | [Dalcin L., Fang Y.-L. L., 2021, Comput. Sci. Eng., 23, 47](https://ui.adsabs.harvard.edu/abs/2021CSE....23d..47D) |

## Methods and measurements

| Subject | Reference |
|---|---|
| Planck 2015 cosmology, c00 | [Planck Collaboration XIII, 2016, A&A, 594, A13](https://ui.adsabs.harvard.edu/abs/2016A%26A...594A..13P) |
| Uchuu, whose cosmology and output time the suite shares | [Ishiyama T., et al., 2021, MNRAS, 506, 4210](https://ui.adsabs.harvard.edu/abs/2021MNRAS.506.4210I) |
| fixed amplitudes of the initial conditions | [Angulo R. E., Pontzen A., 2016, MNRAS, 462, L1](https://ui.adsabs.harvard.edu/abs/2016MNRAS.462L...1A) |
| folding of the particles for the power spectra at high $k$ | [Jenkins A., et al., 1998, ApJ, 499, 20](https://ui.adsabs.harvard.edu/abs/1998ApJ...499...20J) |
| interlacing of the meshes | [Sefusatti E., Crocce M., Scoccimarro R., Couchman H. M. P., 2016, MNRAS, 460, 3624](https://ui.adsabs.harvard.edu/abs/2016MNRAS.460.3624S) |
| beyond-linear halo bias $\beta^{\rm NL}$ | [Mead A. J., Verde L., 2021, MNRAS, 503, 3095](https://ui.adsabs.harvard.edu/abs/2021MNRAS.503.3095M) |
| halo mass function of the hmf gate (Tinker08) | [Tinker J., Kravtsov A. V., Klypin A., Abazajian K., Warren M., Yepes G., Gottlöber S., Holz D. E., 2008, ApJ, 688, 709](https://ui.adsabs.harvard.edu/abs/2008ApJ...688..709T) |
| accretion rate over one crossing time, $\Gamma_{\rm dyn}$, and its model (`bera26` of Colossus) | [Bera A., Diemer B., 2026, arXiv:2606.09997](https://arxiv.org/abs/2606.09997) |
| Colossus, which evaluates that model on the validation page | [Diemer B., 2018, ApJS, 239, 35](https://ui.adsabs.harvard.edu/abs/2018ApJS..239...35D) |
| halo bias drawn on the validation pages | [Tinker J. L., Robertson B. E., Kravtsov A. V., Klypin A., Warren M. S., Yepes G., Gottlöber S., 2010, ApJ, 724, 878](https://ui.adsabs.harvard.edu/abs/2010ApJ...724..878T) |

## Codes of the S8-pair campaign

| Code | Reference |
|---|---|
| [monofonIC](https://bitbucket.org/ohahn/monofonic) | [Michaux M., Hahn O., Rampf C., Angulo R. E., 2021, MNRAS, 500, 663](https://ui.adsabs.harvard.edu/abs/2021MNRAS.500..663M) |
| [SWIFT](https://swift.strw.leidenuniv.nl) | [Schaller M., et al., 2024, MNRAS, 530, 2378](https://ui.adsabs.harvard.edu/abs/2024MNRAS.530.2378S) |
| FLAMINGO model | [Schaye J., et al., 2023, MNRAS, 526, 4978](https://ui.adsabs.harvard.edu/abs/2023MNRAS.526.4978S) |
| CAMELS | [Villaescusa-Navarro F., et al., 2021, ApJ, 915, 71](https://ui.adsabs.harvard.edu/abs/2021ApJ...915...71V) |
| Astrid model in CAMELS | [Ni Y., et al., 2023, ApJ, 959, 136](https://ui.adsabs.harvard.edu/abs/2023ApJ...959..136N) |
| [MP-Gadget](https://github.com/MP-Gadget/MP-Gadget) | [Bird S., et al., 2022, MNRAS, 512, 3703](https://ui.adsabs.harvard.edu/abs/2022MNRAS.512.3703B) |

## Companion work

The suite is specified in paper I, the technical paper of `ggah_mod`, in its appendix on the halo suite.
The emulators trained on the releases are `emu_hmf` (halo mass function) and `emu_pk` (power spectra).
The sizing of the suite and its first measurements come from the feasibility study of the work package, quoted in `PLAN.md` with the JSON file of each number.
