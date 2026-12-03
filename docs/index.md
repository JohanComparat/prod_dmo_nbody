# prod_dmo_nbody

`prod_dmo_nbody` runs the dark-matter-only N-body suite of WP1 (the halo layer) of the UNCUT project on GRICAD Kraken, and turns each output into the halo and matter statistics that the emulators of the halo layer are trained on.
GADGET-4 runs on the CPU nodes and PKDGRAV3 on the H100 nodes for the runs with massive neutrinos; Rockstar finds the haloes of every output.
The suite is described in *The suite*, and the settings of each machine in *Sites and environment variables*.

```{include} ../README.md
:start-after: <!-- install-start -->
:end-before: <!-- install-end -->
```

```{include} ../README.md
:start-after: <!-- quickstart-start -->
:end-before: <!-- quickstart-end -->
```

```{toctree}
:maxdepth: 1
:titlesonly:
:caption: Guide

suite
sites
configuration
stages
products
using_outputs
status
validation/c00_L0200_N0256
validation/c00_L0369_N0256
validation/c8_L0120
validation/c8_L0480
validation/kraken_L1334
validation/c8_blind
validation/universality
validation/universality_stats
validation/d38_L1334
testing
runbook
```

```{toctree}
:maxdepth: 1
:titlesonly:
:caption: Reference

api/index
api/site
api/suite
api/cosmology
api/linear
api/config
api/io
api/analysis
api/stages
api/ops
api/release
changelog
```
