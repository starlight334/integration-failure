# Provenance

Each number in `README.md` traces to one signed run. The run records the command, the
script hash, the input and output hashes, the exit code and the duration, and is signed
with Ed25519.

## The checks in this repository

| Item | Value |
| --- | --- |
| Script | `verify/v62_paperD.py`, 173 lines, 6152 bytes |
| Script seal | `seal_6045f96d31f0` (sha256 `a17aeb36…72fed89a`) |
| Run | `run_6a7c3020a21d`, exit 0, 449 ms, 12 checks, 0 failed |
| Output | `verify/out/v62.json`, 1855 bytes |
| Claim | `claim_d1273aa412ee` |

Inputs to the run, both under their own seals: `verify/common.py` (`seal_cf9c7c1481ee`)
and `verify/simplex.py` (`seal_9b94d34cd258`).

## Numbers and where they come from

All of the following are literal values in `verify/out/v62.json`:

| Name | Value | Meaning |
| --- | --- | --- |
| `A_cases` | 120.000000 | feasible LPs solved, both ends, over K = 2..5 |
| `A_worst_lower_gap` | 0.000000000000 | worst gap between the LP lower end and `max(0, sum q - (K-1))` |
| `A_worst_upper_gap` | 0.000000000000 | worst gap between the LP upper end and `min q` |
| `A_upper_witness_mass_3` | 1.000000000000 | total mass of the explicit construction, K = 3 |
| `A_upper_witness_allfail_3` | 0.700000 | all-fail mass reached by that construction, K = 3 |
| `A_upper_witness_allfail_4` | 0.700000 | same, K = 4 |
| `B_marginal_gap_3` | 0.000000000000 | largest difference between the two (K-1)-order marginal sets, K = 3 |
| `B_marginal_gap_4` | 0.000000000000 | same, K = 4 |
| `B_allfail_even_3` | 0.000000 | all-fail mass, even-parity distribution, K = 3 |
| `B_allfail_odd_3` | 0.125000 | all-fail mass, odd-parity distribution, K = 3 |
| `B_allfail_even_4` | 0.062500 | same pair, K = 4 |
| `B_allfail_odd_4` | 0.000000 | same pair, K = 4 |

## The `data/` files

`data/*.json` are derived outputs of the full study, not inputs to the checks above. They
were produced by earlier runs of the author's pipeline and are included so that the
experiment is inspectable. They are not covered by the seals listed here; a reader who
wants to rely on a number inside them should recompute it.

## Two errors corrected during the build of the checks

1. The first version of the upper-end witness put all mass on the all-fail atom, which
   gives 1 rather than `min q`. The construction above is the one that reaches the bound.
2. The threshold separating the two parity distributions was written as a fixed 0.1,
   which fails at K = 4 where the gap is 0.0625. It is now scaled as `1/2^(K+1)`.

Both were caught by the checks themselves, which is the reason they are kept rather than
quietly fixed.

## One difference between the sealed script and this copy

The sealed script imported `common.py` and `simplex.py` from a sibling working directory.
The copy in this repository adds that directory as a local path entry instead, so the
script runs from a clean clone. That is a change of two characters and it changes no
arithmetic: re-running the repository copy reproduces the same numbers, field for field.

One caveat about bytes. The run output is written on Windows, so it carries CRLF line
endings; the repository stores the same file with LF. The committed blob is therefore 82
bytes shorter than the file the run produced, and a re-run inside a clone will make it 82
bytes longer again. Nothing else differs. Anyone checking this should compare the parsed
content or the field values, not the blob hash.


