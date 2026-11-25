# The S8 pair

This campaign runs DM-only and hydrodynamical boxes at S8 = S8_Planck (1 − 0.001) and S8_Planck (1 + 0.001), all from one white noise, and turns their outputs at z = 0.15 and z = 0 into projected maps and power spectra for talk slides.
It is separate from the WP1 suite: it has its own directory of outputs, its own deployed copy on Kraken and no entry in `suite/suite.yaml`.

## Runs

The cosmology is Planck 2018 (TT,TE,EE+lowE+lensing; Planck Collaboration 2020, Table 2) at fixed Ω_m = 0.3153, Ω_b = 0.0493017, h = 0.6736 and n_s = 0.9649, with σ_8 = 0.8102889 and 0.8119111 (S8 = 0.8306943 and 0.8323574); `config.yaml` holds every value and `s8pair.py cosmology` checks them.
The neutrinos are massless and the simulations carry no radiation; CLASS uses N_ur = 3.046 for the transfer functions only.

| Run | Code | Initial conditions | Physics |
|---|---|---|---|
| `dmo_s8m`, `dmo_s8p` | GADGET-4 (6fb393b, `nbody/gadget4`) | one fluid, 256³ | gravity |
| `eagle_s8m`, `eagle_s8p` | SWIFT 4893386, EAGLE-XL subgrid | two fluids, 2 × 256³ | CAMELS SWIFT-EAGLE, fiducial `1P_p1_0` |
| `flamingo_s8m`, `flamingo_s8p` | SWIFT v2026.04, FLAMINGO subgrid | two fluids, 2 × 256³ | FLAMINGO L1_m8 (SWIFT `examples/FLAMINGO`) |
| `astrid_s8m`, `astrid_s8p` | MP-Gadget 3fe3ed4d | two fluids, 2 × 256³ | Astrid of CAMELS (Ni et al. 2023) |

Every box is 25 Mpc/h on a side and starts at z = 127, as in CAMELS.
The particle masses are 1.02 × 10⁸ Msun (CDM), 1.89 × 10⁷ Msun (gas) and 1.21 × 10⁸ Msun (DM-only).
The softening is 1/25 of the mean spacing comoving (5.80 kpc) and at most 1.50 kpc physical, the fractions CAMELS SWIFT-EAGLE uses, in all runs but Astrid, which keeps the MP-Gadget default of 1/30 of the spacing.

## Initial conditions

We generate every initial condition with monofonIC (Michaux et al. 2021) from one seed (20261125, N-GenIC generator), with fixed amplitudes and second-order LPT.
The DM-only boxes take the total-matter transfer function; the hydrodynamical boxes take the CDM and baryon transfer functions of CLASS on two interleaved sc lattices, written once in SWIFT's format and once in Gadget's HDF5, which `s8pair.py to-bigfile` converts to the bigfile that MP-Gadget reads.
`s8pair.py check-ics` compares the displacement fields of all twelve species-and-file combinations mode by mode with the DM-only box at S8−: the phases agree to within the second-order term, and between the members of the pair the amplitude ratio is σ_8+/σ_8− in every k-shell (`ics_check.json`).

## Choices and their limits

- SWIFT-EAGLE takes CAMELS' `used_parameters.yml` of `1P_p1_0` (`params/`) at the SWIFT revision CAMELS ran, with the cosmology, softenings, tables and outputs replaced; CAMELS generated the gas in SWIFT from DM-only initial conditions, while we start from two fluids.
- FLAMINGO takes the m8 parameters, the highest resolution FLAMINGO was calibrated at; our gas particles are 7 times lighter than m8's, so the model runs outside its calibration. The splitting threshold (4 m_gas) and the nibbling floor (0.5 m_gas) follow FLAMINGO's ratios to the gas mass; neutrinos, light-cones and on-the-fly spectra are off.
- CAMELS has not published the Astrid parameter file. We set the values that Ni et al. (2023, Sec. 2) state (wind speed factor 3.7 and σ_0 = 353 km/s, seeds of 5 × 10⁵ Msun/h in haloes of 5 × 10¹⁰ Msun/h, Bondi boost 100, accretion capped at 2 L_Edd, thermal and kinetic efficiencies 0.05, kinetic threshold 0.05, repositioning) and keep the MP-Gadget defaults for the rest (`s8pair.py`, `ASTRID_BASE`).

## Running it

From the laptop, `jobs/deploy.sh` sends this checkout to `~/software/prod_dmo_nbody_s8pair` on kraken-cpu, beside the production copies.
On the frontend:

```bash
cd ~/software/prod_dmo_nbody_s8pair/campaigns/s8pair
source jobs/_env.sh
s8p_py setup $S8P_DATA/full --n 256                  # monofonIC configurations, run directories, plan.json
bash jobs/build_codes.sh $S8P_DATA/full              # the codes in $PDN_CODES and the tables in $S8P_TABLES
bash jobs/submit.sh ics $S8P_DATA/full               # initial conditions and their check
bash jobs/submit.sh run $S8P_DATA/full eagle_s8m 64 48 2 <ics job>
bash jobs/submit.sh analyse $S8P_DATA/full <last run job>
```

Each run job continues from the restart files of the previous one and exits at once when the z = 0 output exists.
`jobs/analyse.sh` writes, per run and output, `analysis/maps_z*.npz` (surface densities of DM, gas and stars, mass-weighted temperature, integrated thermal pressure and electron column on 512² pixels through a 5 Mpc/h slab) and `analysis/pk_z*.txt` (total matter and each component, CIC on 512³).
From the laptop, `jobs/fetch.sh <tag>` brings the light products back to `~/data/prod_dmo_nbody_s8pair/<tag>/`.
