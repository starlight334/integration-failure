# Integration failure: what the single-member rates can and cannot certify

When several models or several checks run on the same case, a report usually gives
each member's failure rate. The number a team actually needs is the chance that
**all** of them fail together. This repository contains the code and the derived
numbers for a paper about how far that number is pinned down.

## What is here

| Path | Content |
| --- | --- |
| `paper/文献源_独立失效下的集成可靠性认证成本.md` | The paper source, in Chinese |
| `verify/v62_paperD.py` | The checks described below |
| `verify/common.py`, `verify/simplex.py` | Report helper and the two-phase simplex used by the checks |
| `verify/out/v62.json` | The numbers produced by the checks |
| `data/*.json` | Derived result files from the full run, kept for reference |

## The two statements that are checked

**1. The single-member rates give a sharp interval, and it is the linear-programming optimum.**
Let `q(1..K)` be the failure rates and `p_[K]` the probability that all fail. Then

```
max(0, sum q - (K-1))  <=  p_[K]  <=  min q
```

On K = 2,3,4,5 with 30 random rate vectors each, the linear program over the 2^K atoms
and this closed form agree to 0 (312 cases total across orders, 120 feasible LPs solved
for both ends). The upper end is reached by an explicit construction: put `min q` on the
all-fail atom, `q(i) - min q` on the atom where only member i fails, and the rest on the
atom where nobody fails.

**2. Marginals of order K-1 do not identify `p_[K]`.**
Two distributions on the K-cube can agree on every marginal of order up to K-1 and still
disagree about all failing. The parity construction is explicit: mass 1/2^K on patterns
with an even number of failures, versus mass 1/2^K on the odd ones. Every (K-1)-order
marginal is uniform in both. The all-fail mass is 0 versus 0.125 at K = 3, and
0.0625 versus 0 at K = 4.

So the report pins the target down exactly when the highest observed order reaches K,
and not one order earlier. What is missing at order K-1 is a single tensor direction,
which is why the width has a closed form rather than an optimisation.

## Running the checks

```
python verify/v62_paperD.py
```

The script writes `verify/out/v62.json` and exits non-zero if any check fails. It needs
only `numpy`; the linear program is solved by the bundled two-phase simplex, because
`scipy` is not assumed to be present.

## Provenance

Every number quoted above comes from one signed run, `run_6a7c3020a21d`, whose script is
`verify/v62_paperD.py` under seal `seal_6045f96d31f0`, and the claim binding is
`claim_d1273aa412ee`. `PROVENANCE.md` lists the mapping. The `data/` files are the
derived outputs of the larger study, not inputs to these checks; they are included so
that a reader can see the shape of the full experiment.

## Scope

The paper is a partial-identification study. It says what a report can certify, not what
any particular ensemble will do. No clinical data, no patient identifiers, and no claims
about deployment are involved.
