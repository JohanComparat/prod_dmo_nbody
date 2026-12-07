# References

This page lists the external codes and the papers this package builds on.
A publication that uses the products of the suite cites the codes of the first table.

## Codes of the runs

| Code | Use in this package | Reference |
|---|---|---|
| [GADGET-4](https://wwwmpa.mpa-garching.mpg.de/gadget4/) | gravity on the CPU nodes, the N-GenIC initial conditions, the light-cone mass shells | Springel V., Pakmor R., Zier O., Reinecke M., 2021, MNRAS, 506, 2871 |
| [PKDGRAV3](https://bitbucket.org/dpotter/pkdgrav3) | gravity on the H100 nodes for the runs with massive neutrinos | Potter D., Stadel J., Teyssier R., 2017, Comput. Astrophys. Cosmol., 4, 2 |
| [Rockstar](https://bitbucket.org/pbehroozi/rockstar-galaxies) | haloes of every output | Behroozi P. S., Wechsler R. H., Wu H.-Y., 2013, ApJ, 762, 109 |
| [consistent-trees](https://bitbucket.org/pbehroozi/consistent-trees) | merger trees | Behroozi P. S., Wechsler R. H., Wu H.-Y., Busha M. T., Klypin A. A., Primack J. R., 2013, ApJ, 763, 18 |
| [CAMB](https://camb.info) | linear power spectrum of every cosmology | Lewis A., Challinor A., Lasenby A., 2000, ApJ, 538, 473 |
| [CLASS](https://lesgourg.github.io/class_public/class.html) | background and linear species of the PKDGRAV3 runs | Blas D., Lesgourgues J., Tram T., 2011, JCAP, 07, 034 |
| [CONCEPT](https://github.com/jmd-dk/concept) | its class utility writes the CLASS tables that PKDGRAV3 reads | Dakin J., Hannestad S., Tram T., 2022, MNRAS, 513, 991 |
| [HEALPix](https://healpix.sourceforge.io) | pixels of the light-cone mass shells | Górski K. M., Hivon E., Banday A. J., Wandelt B. D., Hansen F. K., Reinecke M., Bartelmann M., 2005, ApJ, 622, 759 |
| [FFTW](https://www.fftw.org) | Fourier transforms of GADGET-4 and PKDGRAV3 | Frigo M., Johnson S. G., 2005, Proc. IEEE, 93, 216 |

## Python packages

| Package | Reference |
|---|---|
| [NumPy](https://numpy.org) | Harris C. R., et al., 2020, Nature, 585, 357 |
| [SciPy](https://scipy.org) | Virtanen P., et al., 2020, Nat. Methods, 17, 261 |
| [Numba](https://numba.pydata.org) | Lam S. K., Pitrou A., Seibert S., 2015, Proc. Second Workshop on the LLVM Compiler Infrastructure in HPC, 7 |
| [h5py](https://www.h5py.org) | Collette A., 2013, Python and HDF5, O'Reilly |
| [mpi4py](https://mpi4py.readthedocs.io) | Dalcin L., Fang Y.-L. L., 2021, Comput. Sci. Eng., 23, 47 |

## Methods and measurements

| Subject | Reference |
|---|---|
| Planck 2015 cosmology, c00 | Planck Collaboration XIII, 2016, A&A, 594, A13 |
| Uchuu, whose cosmology and output time the suite shares | Ishiyama T., et al., 2021, MNRAS, 506, 4210 |
| fixed amplitudes of the initial conditions | Angulo R. E., Pontzen A., 2016, MNRAS, 462, L1 |
| folding of the particles for the power spectra at high $k$ | Jenkins A., et al., 1998, ApJ, 499, 20 |
| interlacing of the meshes | Sefusatti E., Crocce M., Scoccimarro R., Couchman H. M. P., 2016, MNRAS, 460, 3624 |
| beyond-linear halo bias $\beta^{\rm NL}$ | Mead A. J., Verde L., 2021, MNRAS, 503, 3095 |
| halo mass function of the hmf gate (Tinker08) | Tinker J., Kravtsov A. V., Klypin A., Abazajian K., Warren M., Yepes G., Gottlöber S., Holz D. E., 2008, ApJ, 688, 709 |
| halo bias drawn on the validation pages | Tinker J. L., Robertson B. E., Kravtsov A. V., Klypin A., Warren M. S., Yepes G., Gottlöber S., 2010, ApJ, 724, 878 |

## Codes of the S8-pair campaign

| Code | Reference |
|---|---|
| [monofonIC](https://bitbucket.org/ohahn/monofonic) | Michaux M., Hahn O., Rampf C., Angulo R. E., 2021, MNRAS, 500, 663 |
| [SWIFT](https://swift.strw.leidenuniv.nl) | Schaller M., et al., 2024, MNRAS, 530, 2378 |
| FLAMINGO model | Schaye J., et al., 2023, MNRAS, 526, 4978 |
| CAMELS | Villaescusa-Navarro F., et al., 2021, ApJ, 915, 71 |
| Astrid model in CAMELS | Ni Y., et al., 2023, ApJ, 959, 136 |
| [MP-Gadget](https://github.com/MP-Gadget/MP-Gadget) | Bird S., et al., 2022, MNRAS, 512, 3703 |

## Companion work

The suite is specified in paper I, the technical paper of `ggah_mod`, in its appendix on the halo suite.
The emulators trained on the releases are `emu_hmf` (halo mass function) and `emu_pk` (power spectra).
The sizing of the suite and its first measurements come from the feasibility study of the work package, quoted in `PLAN.md` with the JSON file of each number.
