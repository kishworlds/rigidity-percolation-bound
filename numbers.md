# Which program gives which number of the paper

Every number below is in a saved output in this repository. `python3 numbers_check.py` (repository root, standard
library only, runs in under a second) looks each one up in the file named in the table and prints `ALL NUMBERS FOUND`.
The row names (first column) are the row names in `numbers_check.py`.

Paths and commands are relative to the repository root, after `make`. `CERT` stands for
`code/results/cert3_B4_p094.gz`. `make -j4 check` runs every command below except the two marked "optional" and compares
the outputs with the saved ones; the last column is the name of the `make` target. Times are in the README.

In the logs, `B` is the block event of the paper (Definition 4), `m` the number of bonds, `n` the number of lattice
points, `pi_3` is LB_3, and `cnt o c N` is the entry N_{o,c}. A decimal such as 0.8461187184 is the rounded value of an
exact rational number; the comparison printed after it is made with the exact number.

## The theorem and the certificate for L = 4 (Section 6)

| row | number in the paper | program (command) | output | target |
|---|---|---|---|---|
| Thm1 | LB_4(9426/10000) = 0.84611871… > 0.8457, hence the bound 0.9426 (Theorem 1, Proposition 10) | `python3 code/lb_from_counts.py code/results/check4_B4_p094.txt 0.9426 0.9425 0.933 0.9329 0.94` | `checks/lb4_ours.log` | `lb_check4` |
| Thm1-second | the same, by the second script from the table of the second checker | `python3 review/v2/lb4.py review/v2/chk4_out.txt code/results/cert3_B4_p094.txt` | `checks/lb4_review.log` | `lb_chk4` |
| LB4-9425, LB4-9425-second | LB_4(9425/10000) = 0.84540957… < 0.8457 | the same two commands | `checks/lb4_ours.log`, `checks/lb4_review.log` | |
| search | the search with p0 = 0.94 and cutoff 3·10⁻⁹: 96 bonds, 284,150,620 nodes, 18,049,990 good, cut-off probability about 0.102 at p = 0.94 | `code/cert3 B 4 0.94 3e-9 out/cert3_B4_p094.gz` (optional) | `code/results/cert3_B4_p094.txt`, `CERT` | `certificate` |
| (hash) | the certificate has 43 MB (43,032,900 bytes) and SHA-256 `8dad810c…ab403ff3` | `shasum -a 256 CERT` | `CERT` | `hash` |
| checker1 | first checker: all 18,049,990 good nodes accepted, 1,647,444 failing leaves, 264,453,186 cut off; 45 lattice points | `code/check4 CERT` | `code/results/check4_B4_p094.txt` | `check4` |
| checker2 | second checker: the same counts, no good node rejected | `gzip -dc CERT \| review/v2/chk4 1 18` | `review/v2/chk4_out.txt` | `chk4` |
| tables-equal | the search and the two checkers print the same table (N_{o,c}) | compared by `numbers_check.py` | the three outputs above | `numbers` |
| root | the root is good with 53 witness bonds | `code/check4 CERT` | `code/results/check4_B4_p094.txt` | `check4` |
| table-shape | 121 nonzero entries, 43 ≤ o ≤ 67 (Table 1), 0 ≤ c ≤ 6 | `python3 checks/paper_numbers.py` | `checks/paper_numbers.log` | `paper_numbers` |
| table1 | every entry of Table 1 (Appendix A), with the column sums | `python3 checks/make_table.py` | `checks/table_L4.tex` | `table` |
| conventions | 48 candidate index conventions tried, one fits | `sh review/v2/probe.sh CERT` | `review/v2/probe.log` | `probe` |
| mutant | the variant that deletes one witness bond rejects each of the first 200,000 good nodes | `gzip -dc CERT \| review/v2/chk4_mut 1 18 200000` | `review/v2/chk4_mut.log` | `chk4_mut` |
| rank-spot | the first 20,000 good nodes confirmed by rank modulo 2⁶¹ − 1 | `gzip -dc CERT \| python3 review/v2/rank4.py 20000` | `review/v2/rank4.log` | `rank4` |

## L = 3 (Remark 11)

| row | number in the paper | program (command) | output | target |
|---|---|---|---|---|
| L3-geometry | 54 bonds; 27 of the 28 lattice points are met by them | `python3 checks/paper_numbers.py` | `checks/paper_numbers.log` | `paper_numbers` |
| L3-search | the search runs to completion with no cutoff; 26,292 good nodes | `code/cert2 B 3 0.965 0 out/cyl_B3_new.txt` | `code/results/cert2_B3_exact.txt`, `code/results/cyl_B3.txt` (the certificate) | `search_L3` |
| L3-check | the good nodes checked (rank modulo 2⁶¹ − 1, breadth-first search); LB_3(9761/10000) = 0.84592056…, LB_3(9654/10000) = 0.77039559… | `python3 code/check_cert.py 3 out/cyl_B3.txt` (a copy of `code/results/cyl_B3.txt`; the program writes `*.counts` next to it) | `code/results/check_B3.log`, `code/results/cyl_B3.txt.counts` | `check_L3` |
| L3-disjoint | the cylinders are pairwise disjoint | `code/disjoint code/results/cyl_B3.txt` | `code/results/disjoint_B3.log` | `disjoint_L3` |
| L3-poly, L3-poly-from-table | the 14 coefficients of LB_3, degree 43, LB_3(1) = 1 | `python3 checks/paper_numbers.py` | `code/results/poly_B3.txt`, `checks/paper_numbers.log` | `paper_numbers` |
| L3-recount | the independent recount: 44,763 good and 529,071 failing cylinders, their sum is 1 identically, the same polynomial | `review/v1/rev count`, then `python3 review/v1/poly.py review/v1/mycount.txt code/results/poly_B3.txt` | `review/v1/mycount.txt`, `checks/poly3_review.log` | `recount_L3`, `poly_L3` |

## Other remarks

| row | number in the paper | program (command) | output | target |
|---|---|---|---|---|
| glue | Remark 7 (sanity check, not a proof): 4,000 configurations, seed 20261205, 7,816 cases, at least 12 common vertices | `python3 review/v1/gluecheck.py 4 4000 20261205` | `review/v1/gluecheck_L4.log` | `glue` |
| KSS | Remark 12: LB_4(933/1000) = 0.77069610… > 0.77 | `lb_from_counts.py` as above | `checks/lb4_ours.log` | `lb_check4` |
| MC-094 | Remark 13 (not a proof): Monte Carlo estimate 0.898 ± 0.004 of π_4(0.94), 20,000 samples | `sh code/sweep1.sh B` (optional) | `code/results/sweep1.log` | `montecarlo` |
| MC-LB | Remark 13: LB_4(0.94) = 0.82713 | `lb_from_counts.py` as above | `checks/lb4_ours.log` | `lb_check4` |
| MC-cross | Remark 13 (not a proof): the level 0.8457 is crossed near 0.928, 0.855, 0.815, 0.741, 0.704 for L = 4, 6, 8, 16, 32 (linear interpolation) | `python3 checks/paper_numbers.py` | `checks/paper_numbers.log` | `paper_numbers` |
| degrees | Remark 13: vertices on the top and right sides have degree at most 2, the corner (2L, L) degree 0 | `python3 checks/paper_numbers.py` | `checks/paper_numbers.log` | `paper_numbers` |

Tests of the programs that no number of the paper depends on: `code/validate.py` with `code/pgtest.c`
(`code/results/validate.log`, target `validate`) and `review/v1/rankcheck.py` (`review/v1/rankcheck.log`, target
`rankcheck_L3`) compare the two pebble games with matrix ranks on random graphs and random configurations.

The numbers quoted from other papers (0.8457, 0.8639, 0.77, 0.660…) are not computed here.
