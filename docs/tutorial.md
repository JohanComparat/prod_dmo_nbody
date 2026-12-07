# A first run on a laptop

This page takes one small run through every stage on a laptop.
The run is a box of 100 Mpc/h with $32^3$ particles at the Planck cosmology c00, with GADGET-4, Rockstar and consistent-trees.
It uses the same commands, stages and files as a production run on Kraken, and ends on a release loaded in Python.
The outputs shown are those of a run of 6 December 2026 on 24 cores, where the three stages took 9 min 15 s.
The page needs the package installed with the extras `cosmo` and `mpi` ([Installation](install.md)) and the external codes built ([External codes](codes.md)).

## A directory for the outputs

```bash
export PDN_DATA=$HOME/data/pdn_tutorial
prod-dmo-nbody site
```

```text
site: laptop
  PDN_PROJECT          -
  PDN_DATA             /home/<user>/data/pdn_tutorial
  PDN_SCRATCH          /home/<user>/data/pdn_tutorial/scratch
  PDN_RESTART          /home/<user>/data/pdn_tutorial/restart
  PDN_CODES            /home/<user>/software/nbody_codes
  ...
```

The snapshots, the restart files and the products all follow `PDN_DATA` on a laptop.

## A test suite

The smallest run of the frozen suite takes 529 core-hours, so we write a test suite.
It holds three boxes of 100 Mpc/h at c00, with every eleventh output of the suite.

```bash
prod-dmo-nbody suite tests --path $PDN_DATA/tests.yaml --every 11
prod-dmo-nbody suite show --path $PDN_DATA/tests.yaml
```

```text
priority  run                      stage      nodes     core-h  H100-h
       0  c00_L0100_N0016          planck         1          0       0
       1  c00_L0100_N0032          planck         1          0       0
       2  c00_L0100_N0064          planck         1          0       0
3 runs, 0 core-h, 0 H100-h predicted
```

Every command below names this file with `--suite`.
By default a command reads `suite/suite.yaml`.
The run has 14 outputs: the initial conditions at $z=49$, the output at $z=5$, and twelve more down to $z=0$.

## Setup

```bash
prod-dmo-nbody setup c00_L0100_N0032 --suite $PDN_DATA/tests.yaml
```

```text
c00_L0100_N0032: setup done
```

Setup does three things.

- It solves the linear power spectrum with CAMB into `$PDN_DATA/linear/c00/`.
- It writes the input files of the codes into `$PDN_DATA/runs/c00_L0100_N0032/config/` ([Configuration of a run](configuration.md)).
- It builds GADGET-4 for the `Config.sh` of the run.

The first build takes a few minutes.
Later runs with the same `Config.sh` reuse it.

## The run

```bash
prod-dmo-nbody run c00_L0100_N0032 --suite $PDN_DATA/tests.yaml --stage all --mpi-extra="--bind-to none"
```

```text
c00_L0100_N0032: setup done
c00_L0100_N0032: nbody done
c00_L0100_N0032: finalise done
```

The nbody stage runs GADGET-4 in parts and analyses each output between two parts.
The analysis of an output is Rockstar, the product file, the gates, then the deletion of the snapshot ([Stages of a run](stages.md)).
While the stage runs, `$PDN_DATA/restart/c00_L0100_N0032/` holds GADGET-4's files and `$PDN_DATA/scratch/c00_L0100_N0032/` the snapshots that wait for their analysis.
Both are empty once finalise is done.
The command can be interrupted and given again.
It then skips every stage and output recorded `done`, and GADGET-4 continues from its restart files.

## What is done

```bash
prod-dmo-nbody status --suite $PDN_DATA/tests.yaml
prod-dmo-nbody ledger c00_L0100_N0032
```

```text
run                      stage      state        setup    nbody    finalise   outputs
c00_L0100_N0032          planck     done         done     done     done       14/14
planck     1/3 runs done, 14/42 outputs, 0 of 0 core-h predicted done
all        1/3 runs done, 14/42 outputs, 0 of 0 core-h predicted done
```

```text
finalise     done         2026-12-06T22:31:33  {"wall_s": 0.21753692626953125}
nbody        done         2026-12-06T22:31:33  {"n_done": 14}
output_000   done         2026-12-06T22:22:48  {"a": 0.02, "wall_s": 0.19191598892211914}
output_001   done         2026-12-06T22:23:02  {"a": 0.16730834961427907, "wall_s": 14.491098642349243}
...
output_013   done         2026-12-06T22:31:33  {"a": 0.9999999999999999, "wall_s": 17.052939653396606}
setup        done         2026-12-06T22:22:17  {"wall_s": 4.430537939071655}
```

The analysis of an output took 14 to 19 s here.
The full records are the JSON files of `$PDN_DATA/ledger/c00_L0100_N0032/`.
The record of an output holds the value and the limit of each gate.

## What the run keeps

```bash
ls $PDN_DATA/runs/c00_L0100_N0032
```

```text
catalogues  config  lightcone  logs  manifest.json  products
```

| Directory | Content |
|---|---|
| `products/` | `out_000.h5` to `out_013.h5`, one per output |
| `catalogues/` | Rockstar's `out_<k>.list.gz`, and the merger trees in `trees/` and `hlists/`, since a run at c00 keeps its catalogues |
| `lightcone/` | the HEALPix mass shells |
| `config/`, `logs/` | the input files and the logs of the codes |
| `manifest.json` | the size and sha256 of every file kept |

The run keeps 46 MB.

## A product file

```python
import os
import h5py

path = os.path.expandvars("$PDN_DATA/runs/c00_L0100_N0032/products/out_011.h5")
with h5py.File(path) as f:
    print(f.attrs["z"])                              # 0.156
    print(f["spectra/mm/k"].shape)                   # (15,)
    print(f["hmf/200m/dndlnm"].attrs["units"])       # (Mpc/h)^-3
    f.visit(print)                                   # every group and dataset
```

Every dataset carries its `units` and `description`.
[Product files](products.md) lists the groups.
In a box this small most halo statistics are noise, and the groups that need large-scale modes are NaN.

## A release

```bash
prod-dmo-nbody release build v0.1 --suite $PDN_DATA/tests.yaml
```

```text
$PDN_DATA/releases/v0.1: 1 runs, 14 product files, 43 files
```

```python
from prod_dmo_nbody import load

rows = load.load_training_set("hmf", mdef="200m", zmax=2.0, min_particles=20)
rows["theta"].shape, rows["f"].shape          # (62, 8), (62,)

pk = load.load_spectra("mm", zmax=2.0)
pk["k"].shape, pk["pk"].shape                 # (411,), (10, 411)
```

The loaders read the latest release of `$PDN_DATA`.
[Using the outputs](using_outputs.md) describes its tables.

## From here to Kraken

On Kraken, `prod-dmo-nbody submit` replaces `prod-dmo-nbody run` and queues the run through OAR.
A deploy and a certificate come first ([Running on Kraken](runbook.md)).
`rm -r $PDN_DATA` removes everything this page wrote.
