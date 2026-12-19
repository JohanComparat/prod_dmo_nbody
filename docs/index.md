# prod_dmo_nbody

`prod_dmo_nbody` runs the dark-matter-only N-body suite of WP1 (the halo layer) of the UNCUT project on GRICAD Kraken, and turns each output into the halo and matter statistics that the emulators of the halo layer are trained on.
GADGET-4 runs on the CPU nodes and PKDGRAV3 on the H100 nodes for the runs with massive neutrinos.
Rockstar finds the haloes of every output.
The suite is 272 runs of 132 outputs each.
An output is analysed as it is written, its particles are deleted and its products are kept.

The documentation has five parts.

- *Getting started*: [what the package does](overview.md), [its installation](install.md), [the external codes](codes.md) and [a first run on a laptop](tutorial.md).
- *The suite and its runs*: [the suite](suite.md), [the settings of each machine](sites.md), [the stages of a run](stages.md), [the commands on Kraken](runbook.md) and [what to do when a run fails](recovery.md).
- *Products*: [the product files](products.md), [the releases and their loaders](using_outputs.md) and [the simulations run with the products of each](simulations.md).
- *Explorations*: [the validation runs and the checks made so far](explorations/index.md), each with its question, its runs and its result.
- *Reference*: [the commands](cli.md), [the scripts](tools.md), [the glossary](glossary.md), [the references of the codes and papers](references.md) and the API.

```{include} ../README.md
:start-after: <!-- quickstart-start -->
:end-before: <!-- quickstart-end -->
```

```{toctree}
:maxdepth: 1
:titlesonly:
:caption: Getting started

overview
install
codes
tutorial
```

```{toctree}
:maxdepth: 1
:titlesonly:
:caption: The suite and its runs

suite
sites
configuration
stages
runbook
recovery
testing
status
```

```{toctree}
:maxdepth: 1
:titlesonly:
:caption: Products

products
using_outputs
simulations
```

```{toctree}
:maxdepth: 1
:titlesonly:
:caption: Explorations

explorations/index
validation/c00_L0200_N0256
validation/c00_L0369_N0256
validation/accretion
validation/c8_L0120
validation/c8_L0480
validation/c8_blind
validation/r1_cut
validation/error_budget
validation/ratio_variants
validation/kraken_L1334
validation/d38_L1334
validation/universality
validation/universality_stats
validation/campaign
validation/timing
validation/timing_laptop
```

```{toctree}
:maxdepth: 1
:titlesonly:
:caption: Reference

cli
tools
glossary
references
campaigns
api/index
api/site
api/suite
api/cosmology
api/linear
api/config
api/io
api/analysis
api/checks
api/stages
api/ops
api/release
changelog
```
