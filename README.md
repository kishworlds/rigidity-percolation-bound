# An explicit upper bound for the rigidity percolation threshold of the triangular lattice

This repository contains the programs, the certificates, their outputs and the paper for the following result.

> Let each bond of the triangular lattice be open independently with probability p, and let p_c^rig be the critical
> probability for an infinite cluster that is rigid as a bar-and-joint framework in generic position in the plane. Then
> **p_c^rig < 0.9426**.

A. E. Holroyd, *Existence and uniqueness of infinite components in generic rigidity percolation*, Ann. Appl. Probab. 8
(1998), 944–973, [doi:10.1214/aoap/1028903458](https://doi.org/10.1214/aoap/1028903458), proved
2 sin(π/18) < p_c^rig < 1, without a value for the upper bound. We have not found an explicit upper bound in the
literature. The bound is far from the numerical value, which is about 0.660.

- Author: Kish.
- Hexagon record: [hexagon:2612.05969v1](https://hexagonmath.org/2612.05969v1)
- Paper: [`paper/rigidity-percolation-bound.pdf`](paper/rigidity-percolation-bound.pdf) (TeX source:
  [`paper/rigidity-percolation-bound.tex`](paper/rigidity-percolation-bound.tex))
- Which program gives which number of the paper: [`numbers.md`](numbers.md)

## How this was made

The construction, the proofs, the programs and most of the paper text were produced by the AI system Claude (Anthropic),
working under the author's direction. The proofs and the computations were checked by separate AI review passes, which
also wrote their own programs without reading the search program or the first checker (in [`review/`](review/)).

## What is proved, and how

A block event on two adjacent 4 × 4 rhombi of the lattice (96 bonds) asks for a rigid open graph that crosses both
rhombi in both directions. Two such graphs that share a rhombus have at least two common vertices (Lemma 6, the gluing
lemma), so their union is rigid, and the block events form a 1-independent bond percolation model on ℤ². By a theorem of
P. Balister, T. Johnston, M. Savery and A. Scott ([doi:10.1214/25-EJP1341](https://doi.org/10.1214/25-EJP1341),
[arXiv:2206.12335v2](https://arxiv.org/abs/2206.12335v2)) such a model percolates when every edge is open with
probability greater than 0.8457. It remains to show that the block event has probability greater than 0.8457 at p = 0.9426.

This last step is the computation in this repository. A search program writes a list of disjoint cylinder events (some
bonds open, some closed) contained in the block event: 18,049,990 of them, stored as a decision tree in the certificate
`code/results/cert3_B4_p094.gz`. They give the lower bound LB_4(p) = Σ N_{o,c} p^o (1 − p)^c, and
LB_4(0.9426) = 0.84611871… in exact rational arithmetic. Two checking programs, which share no code with the search or
with each other, replay the tree and verify each of the 18,049,990 cylinders. A third one (`review/v3/replay.cpp`), written
in the last review of the paper, does the same. The search program itself does not have to be trusted.

What the result rests on, and what it does not claim:

- The proofs in the paper (the gluing lemma and the renormalization) are ordinary written proofs. There is no
  formalization in Lean or another proof assistant.
- The theorem of Balister, Johnston, Savery and Scott is used as stated by its authors. Its proof is computer-assisted,
  and that computation is not repeated here.
- The bound p_c^rig ≤ 0.933 in Remark 12 is conditional on a theorem that is available only as a preprint.
- The Monte Carlo values in Remark 13 and the sanity check in Remark 7 are numerical, not proofs.

The case of 3 × 3 rhombi (Remark 11) is small enough to be searched completely. It gives an explicit polynomial of degree
43 and the weaker bound 0.9761.

## How to check

Requirements: a C compiler (and a C++17 compiler for `review/v3`), `make`, `gzip`, `shasum` and Python 3 (standard library
only). About 200 MB of free disk space is enough. All commands run from the root of the repository.

```sh
make                       # build the nine C programs
make -j4 check             # run every check, and compare each output with the saved one
```

`make check` ends with `ALL CHECKS PASSED`, or stops at the first output that differs. The checks do not depend on each
other, except that the exact evaluations read the tables just printed by the checkers, so `-j4` runs them side by side.
New outputs go to `out/`; the saved ones are never changed. The proof of the theorem needs only the first group below:

```sh
# the certificate for L = 4
code/check4 code/results/cert3_B4_p094.gz                               # first checker: rank modulo 2^31-1 (2 to 4 min)
gzip -dc code/results/cert3_B4_p094.gz | review/v2/chk4 1 18            # second checker: its own pebble game (about 30 s)
python3 code/lb_from_counts.py code/results/check4_B4_p094.txt 0.9426   # LB_4(0.9426) > 0.8457, exact
python3 review/v2/lb4.py review/v2/chk4_out.txt                         # the same from the other checker's table, exact
```

The remaining checks are the case L = 3 (`search_L3`, `check_L3`, `disjoint_L3`, `recount_L3`, `poly_L3`), tests of the
programs (`chk4_mut`, `probe`, `rank4`, `rankcheck_L3`, `validate`), the sanity check of the gluing lemma (`glue`) and the
numbers and the table of the paper (`table`, `paper_numbers`, `numbers`). Each is also a `make` target of its own, for
example `make check4`. [`numbers.md`](numbers.md) gives the command behind each of them.

The programs of the last review pass, which use no code from the others, are run by

```sh
make -j4 review3
```

They replay the certificate with a third checker (`replay`), test that this checker rejects damaged nodes (`replay_mut`),
test the gluing lemma for L = 3 and L = 4 over all crossings of a square (`glue_all`), compute the L = 3 probability by a
third decomposition (`exact3`; its polynomial is LB_3) and compare the L = 3 certificate with a direct count on random
subcubes (`cube3`).

Two long runs are not part of these checks:

```sh
make certificate           # repeat the search for L = 4 and compare the certificate it writes (about 1 hour)
make montecarlo            # repeat the Monte Carlo estimates of Remark 13 (about 6 min)
```

On 2026-12-22 this repository was copied into an empty folder on an Apple M5 Pro with macOS 26.7.3, Apple clang 21.0.0 and
Python 3.9.6, and run there one job at a time (without `-j`), while other programs were running on the same machine:

- `make` took a few seconds.
- `make check` ended with `ALL CHECKS PASSED`, so every new output was identical to the saved one. It took 17 minutes; in an
  earlier copy on the same day, 10 minutes. More than half of this is the sanity check of the gluing lemma (`glue`).
- `make review3` ended with `REVIEW PROGRAMS PASSED` after 2 minutes.
- `make montecarlo` ended with `SAME ESTIMATES` after 6 minutes.
- The search of `make certificate` was run in the earlier copy, with an identical compiled `cert3`. It took 62 minutes.
  `make` itself was interrupted before the search finished, so the two comparisons of this target were made separately: the
  printed table is identical to the saved one, and the decompressed certificate has the SHA-256 given below.

The parallel form `-j4` was not part of this test, and neither was another platform or compiler.

The certificate that `make certificate` writes is compared after decompression, because a gzip file contains the time at
which it was made. The SHA-256 of the file here is
`8dad810c180142a1854252dd5d2b98089d2f2e4594334fd2c53cd133ab403ff3`; that of the decompressed stream (694,651,195 bytes) is
`be1048a6f9232c162c0ff47063d87fbf623412a6e9384d159d7d06f64165d755`. The search decides with floating-point numbers
which cylinders are too small to follow, so on another platform it may write a slightly different certificate. This does
not affect the check of the certificate given here, which uses integers only.

## The certificate format

The decompressed stream starts with one line of text, `CERT3 B 4 96 45 0.94 3e-9` (block event, L, number of bonds,
number of lattice points, reference probability, cutoff). After it come the nodes of the decision tree in depth-first
order, one record each: `P` (cut off) and `B` (the event fails) are leaves; `G`, one byte k, k bytes (the witness bonds
w_1, …, w_k) and 6 bytes (the vertex set, one bit per lattice point) is a good node, followed by its k children. The
lattice point (a, b) has the number 5a + b, and the horizontal, vertical and diagonal bond with base (a, b) have the
numbers 3(4a + b), 3(4a + b) + 1 and 3(4a + b) + 2.

## Layout

```
paper/rigidity-percolation-bound.tex, .pdf   the paper (amsart; compiles on its own with tectonic)
numbers.md                      paper number -> program -> saved output
numbers_check.py                looks every number of numbers.md up in its saved output
Makefile                        builds the programs and runs the checks
code/
  cert3.c                       the search for L = 4; writes the certificate
  check4.c                      the first checker for L = 4 (rigidity by rank modulo 2^31-1)
  lb_from_counts.py             LB_4 in exact rational arithmetic
  cert2.c                       the search for L = 3; writes one line per cylinder
  check_cert.py                 the checker for L = 3 (rigidity by rank modulo 2^61-1) and the values of LB_3
  disjoint.c                    pairwise disjointness of the cylinders for L = 3
  blocks.c, pebble.h            the block event and the pebble game, used by the two searches; also the Monte Carlo program
  sweep1.sh                     the Monte Carlo runs
  validate.py, pgtest.c         tests of blocks.c and pebble.h against matrix ranks
  results/                      the certificates (cert3_B4_p094.gz, cyl_B3.txt) and the saved outputs
review/v1/                      the reviewer's programs for L = 3 (rev.c, poly.py, rankcheck.py) and the sanity
                                check of the gluing lemma (gluecheck.py), with their outputs
review/v2/                      the reviewer's programs for L = 4: the second checker (chk4.c), its variant that deletes a
                                witness bond (chk4_mut.c), the index conventions (probe.py, probe.sh), the spot check by
                                rank (rank4.py) and the exact evaluation (lb4.py), with their outputs
review/v3/                      the programs of the last review pass: a third checker for L = 4 (replay.cpp), its variant that
                                deletes a witness bond (replay_mut.cpp), exhaustive tests for small L (small.cpp, cube3.cpp),
                                and the comparison with the paper (poly.py, eval.py)
checks/                         numbers and table of the paper computed from the saved outputs
```

`blocks.c` and `sweep1.log` also contain a second block event (`A`, on hexagons) that was tried first and is not used in
the paper.

For this repository the programs were changed only where they named folders or files of the working copy: the path of
`blocks` and the option `B` in `sweep1.sh`, the path of the certificate in `probe.py`, the paths of the inputs in
`eval.py`, and comments in the C programs, `pebble.h` and two Python programs of `code/`, in `paper_numbers.py`,
`make_table.py` and in `geo.hpp`. `Makefile`, `numbers_check.py` and `probe.sh` were written for this repository, and the
outputs `chk4_mut.log`, `probe.log`, `rank4.log`, `rankcheck.log` and `validate.log` were made again for it.

## License

- Programs, certificates and outputs: Apache License 2.0 ([`LICENSE`](LICENSE)).
- Paper (`paper/rigidity-percolation-bound.tex`, `paper/rigidity-percolation-bound.pdf`): Creative Commons Attribution
  4.0 International (CC BY 4.0, [`paper/LICENSE`](paper/LICENSE)).

## Citation

```
Kish., An explicit upper bound for the rigidity percolation threshold of the triangular lattice, 2026.
https://github.com/kishworlds/rigidity-percolation-bound
```
