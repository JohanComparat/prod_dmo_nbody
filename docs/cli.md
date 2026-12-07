# Commands

`prod-dmo-nbody` is the command line of this package.
On Kraken, where the package runs from a deployed copy, the same commands are `python -m prod_dmo_nbody.cli`.
This page lists every command with its arguments, written from the argument parser when the documentation is built.
A command returns 0 on success, 1 when what it ran failed, and 2 when a setting or an argument is wrong.

| Task | Commands |
|---|---|
| the machine | `site`, `version` |
| the suite | `suite generate`, `suite check`, `suite show`, `suite tests` |
| one run, in this process | `setup`, `run` |
| one run, through the scheduler | `certify`, `submit` |
| what is done | `status`, `next`, `ledger` |
| the outputs | `release build`, `release list` |

```{include} _generated/cli.md
```
