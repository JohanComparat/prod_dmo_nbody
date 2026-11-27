# Kraken runs at L1334_N0315 and the C8 corner c21

This page reports the Kraken runs read on 2026-11-27: the pilot `c00_L1334_N0315` (GADGET-4), its three PKDGRAV3 runs at 0, 0.06 and 0.3 eV, and the C8 corner run `c21_L0480_N0752`.
`tools/kraken_l1334_page.py` writes it from the ledger and logs fetched to the laptop, and every number quoted is in `docs/validation/kraken_L1334.json`.

## Outputs and gates

| run | code | outputs done | last output | nbody stage | growth (limit) | hmf (limit) | products (GB) | analysis (h) |
|---|---|---|---|---|---|---|---|---|
| `c00_L1334_N0315` | GADGET-4, the pilot (Planck, 1334 Mpc/h, 315^3) | 22/132 | 21 | failed | 0.999 (0.024) | – | 1.23 | 3.0 |
| `c00_L1334_N0315_pkd000` | PKDGRAV3, sum m_nu = 0 eV | 132/132 | 131 | done | 0.971 (0.045) | 0.865 (0.300) | 7.53 | 7.0 |
| `c00_L1334_N0315_pkd006` | PKDGRAV3, sum m_nu = 0.06 eV | 132/132 | 131 | done | 0.977 (0.045) | 0.788 (0.300) | 7.52 | 6.6 |
| `c00_L1334_N0315_pkd030` | PKDGRAV3, sum m_nu = 0.3 eV | 128/132 | 127 | failed-gate | 1.003 (0.044) | 0.865 (0.300) | 7.20 | 6.7 |

Each gate passes when its value lies within the limit of 1: the growth gate is the ratio of the low-k shells to $(D/D_0)^2$ (the limit is 2 per cent plus the linear power at the largest k used), the hmf gate the median ratio of dn/dln M at 200m to Tinker08.
The hmf gate applies from z = 2, which the pilot has not reached.
The nbody stage of the 0.3 eV run still reads `failed-gate` until its next job.

Output 127 of `c00_L1334_N0315_pkd030` first failed the hmf gate against Tinker08 at the massless $\sigma_8$; we evaluated the gates again from its product with the $\sigma_8$ and $\Omega$ of the cb field, which gives 0.865.

## The pilot stopped on a restart read

Part 4 of the pilot loaded 7 restart groups from /bettik and 12 ranks terminated with: `TERMINATE: ******!!!!!******  Code termination on task=81, function my_fread(), file src/io/../io/../io/io_streamcount.h, line 87: I/O error (fread) has occured: Communication error on send`.
The run kept 22 outputs; its restart files read back without error afterwards, so a resubmission resumes from them.

## The c21 corner run hung on a restart read

- `gadget.p001.log`: no sync point; 0 restart groups loaded, restart load or save reported finished: no.
- `gadget.p002.log`: from z = 49.00 to z = 4.98 in 1442 sync points; 0 restart groups loaded, restart load or save reported finished: yes.
- `gadget.p003.log`: no sync point; 12 restart groups loaded, restart load or save reported finished: no.

Job 1748571 ran from 2026-11-24T21:48:47 to 2026-11-26T03:43:24 and ended `stopped` (the job received a termination signal): the last part loaded every restart group, never reported the load finished, took no step and wrote nothing more until the walltime.
Its restart files read back without error afterwards; the hang is the /bettik fault of 2026-11-24, not GADGET-4, and the run resumes from z = 4.98.
