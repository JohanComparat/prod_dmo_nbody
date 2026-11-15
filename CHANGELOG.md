# Changelog

## 0.1.0 (unreleased)

- The suite specification: the 27 cosmologies of the face-centred central composite design, the ten box geometries and the 132 output times, frozen in `suite/suite.yaml` (155 runs, $2.66\times10^{7}$ core-hours and 3 480 H100 hours predicted).
- `prod-dmo-nbody suite generate`, `check` and `show`.
- Site profiles for the laptop, Kraken CPU, Kraken GPU and a generic machine, from `PDN_*` environment variables; `prod-dmo-nbody site`.
- `prod_dmo_nbody.cosmology`: the growth factor (closed form) and the comoving distance of the runs.
- `prod_dmo_nbody.linear`: P_lin at $z=0$ from CAMB with the cosmology's $A_{\rm s}$, its $\sigma_8$ checked against `suite/suite.yaml` to $10^{-3}$, and the N-GenIC table.
- `prod_dmo_nbody.config`: Config.sh, the GADGET-4 parameters, the output lists, rockstar.cfg and run.json of a GADGET-4 run, with 16 snapshot files per node and the HEALPix mass shells.
- The light-cone settings of the suite: shells of 50 Mpc/h at $N_{\rm side}=1024$ out to $z=2$, or less where GADGET-4's limit of 1 000 box replicas stops a smaller box; `suite/suite.yaml` regenerated.
- `prod_dmo_nbody.io`: atomic writes, the HDF5 product store with its schemas, and the multi-file snapshot reader with GADGET-4's file-to-node map.
- `prod_dmo_nbody.analysis`: interlaced CIC meshes with folding, accumulated by chunk and summed over MPI ranks; shell-averaged spectra; the halo mass function.
