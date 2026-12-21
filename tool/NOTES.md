# MiraAlign

## Algorithm

Progressive profile-profile multiple sequence alignment with iterative
refinement, implemented from scratch in C++17 (`src/main.cpp`).

Scoring uses a hand-built physicochemical substitution table
(hydrophobicity, volume, charge, polarity, aromatic and
special-residue features, plus a same-group bonus; diagonal 5.0,
off-diagonal clamped to [-5.0, 4.9]) and affine gaps. Default gap
penalties are open -13.0, extension -1.7. Pairwise distances come
from global affine-gap pairwise alignments (score converted to a
distance); for extremely large pairwise workloads
(pairs x maxLen^2 > 2e9) a 3-mer count distance is used instead.

Guide trees are built by UPGMA (average linkage), single linkage,
complete linkage, and neighbour-joining over the pairwise distances.
Multi-start candidates are generated: progressive alignment under
each of the four trees with the default gaps, a star alignment
around the medoid sequence, progressive alignment under the UPGMA
tree with two alternate gap settings (open -11.0/ext -1.2 and
open -15.0/ext -1.5), and a consensus-reference alignment (most
frequent residue per column of the first candidate, then each
sequence aligned to it). For large inputs the candidate list is
truncated (3 or 5 candidates by estimated work).

Profile-profile dynamic programming scores columns by
frequency-weighted substitution scores and scales gap penalties by
the fraction of non-gap residues in the column being gapped
(gapFactor = 0.25 + 0.75 x res/total). Each candidate is refined by
realigning tree bipartitions (subtree vs. complement) and single
sequences against the rest, accepting a change only when the
sum-of-pairs (SP) score, evaluated with the default gaps, improves.
The best refined candidate by SP is written out. Deterministic
tie-breaking and ordering are used throughout; no randomness is
involved. Refinement stops after a 150 s internal time budget.

## Workflow

Entry point: `align/run.sh <in.fasta> <out.afa> <threads>`.
`run.sh` builds `miraalign` via `build.sh` (g++ -O2 -std=c++17
-pthread) if the binary is missing, then runs it with the caller's
relative paths preserved. The binary parses unaligned protein FASTA,
computes pairwise distances (parallelised over the thread count),
builds guide trees, generates and refines candidates, selects the
best by SP, and writes aligned FASTA with every input name exactly
once, equal row lengths, and ungapped residues preserved.

Source files: `src/main.cpp`, `build.sh`, `run.sh`, `tool.json`,
`NOTES.md`. Only the C++ standard library is used; no external
libraries, pretrained weights, or competing programs are called,
linked, or vendored.

## References

No external research references were used for implementation beyond
general textbook knowledge of progressive alignment, UPGMA,
neighbour-joining, and affine-gap dynamic programming. No competing
program or library was called, linked, vendored, or copied.

## Development results

Measured on the supplied development set only (`../dev/mini/`,
families BB11001-BB11008), with the scorer in `../score.py`, using:

```
python3 run_all.py results_final 4
```

(`run_all.py` runs `align/run.sh` on each family's `in.fasta` with
4 threads and calls `score_run`.) All 8 families were valid
(no failures). Overall: TC 0.4102, SP 0.5990, reverse SP 0.8376.
Total wall time 6.98 s across the 8 families.

Per-family TC / SP:

| Family | TC | SP |
|---|---|---|
| BB11001 | 0.9123 | 0.9503 |
| BB11002 | 0.0000 | 0.3571 |
| BB11003 | 0.4170 | 0.5621 |
| BB11004 | 0.2446 | 0.4656 |
| BB11005 | 0.1023 | 0.4133 |
| BB11006 | 0.2708 | 0.4479 |
| BB11007 | 0.6408 | 0.8171 |
| BB11008 | 0.6939 | 0.7789 |

A profile-HMM (Viterbi) refinement variant was tried during
development and rejected: it produced valid alignments but never
improved the SP score over the profile-DP refinement, so it was
removed. Free-end gaps in profile DP and in pairwise distances,
conservation weighting, and several substitution-table coefficient
changes were likewise tested and rejected on the same development
set.

## Limits

CPU only, protein sequences only. Very large families or very long
sequences may be slow (pairwise and profile DP are quadratic in
sequence length); the k-mer distance fallback and candidate
truncation mitigate the largest cases, and refinement stops after
the 150 s internal budget. Fragment families with little shared
core (e.g. BB11002) and large divergent families (e.g. BB11005)
score poorly. Output is deterministic for a fixed input and
thread count.
