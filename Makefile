# make              build the C programs
# make -j4 check    run every check and compare its output with the saved one (independent checks run side by side)
# make -j4 review3  run the programs of the last review pass (review/v3)
# make certificate  repeat the L=4 search and compare the certificate it writes (long, not needed for the proof)
# make montecarlo   repeat the Monte Carlo estimates of Remark 13 (not a proof)
# Every recipe writes to out/ and never changes a saved output. A difference stops make with an error.
CC = cc
CFLAGS = -O2
CXX = c++
CXXFLAGS = -O2 -std=c++17
PY = python3
CERT = code/results/cert3_B4_p094.gz
CYL = code/results/cyl_B3.txt
STREAM_SHA = be1048a6f9232c162c0ff47063d87fbf623412a6e9384d159d7d06f64165d755
CERT_SHA = 8dad810c180142a1854252dd5d2b98089d2f2e4594334fd2c53cd133ab403ff3
T = /usr/bin/time -p
SHELL = /bin/sh

BIN = code/blocks code/cert2 code/cert3 code/check4 code/disjoint code/pgtest review/v1/rev review/v2/chk4 review/v2/chk4_mut

CHECKS = hash check4 chk4 chk4_mut probe rank4 search_L3 check_L3 disjoint_L3 recount_L3 rankcheck_L3 validate glue \
  lb_check4 lb_chk4 poly_L3 table paper_numbers numbers

REVIEW3 = replay replay_mut glue_all exact3 cube3

.PHONY: all check review3 certificate montecarlo $(CHECKS) $(REVIEW3)
all: $(BIN)
check: $(CHECKS)
	@echo ALL CHECKS PASSED

code/blocks: code/blocks.c code/pebble.h
	$(CC) $(CFLAGS) -o $@ code/blocks.c -lm
code/cert2: code/cert2.c code/blocks.c code/pebble.h
	$(CC) $(CFLAGS) -o $@ code/cert2.c -lm
code/cert3: code/cert3.c code/blocks.c code/pebble.h
	$(CC) $(CFLAGS) -o $@ code/cert3.c -lm
code/check4: code/check4.c
	$(CC) $(CFLAGS) -o $@ code/check4.c
code/disjoint: code/disjoint.c
	$(CC) $(CFLAGS) -o $@ code/disjoint.c
code/pgtest: code/pgtest.c code/pebble.h
	$(CC) $(CFLAGS) -o $@ code/pgtest.c
review/v1/rev: review/v1/rev.c
	$(CC) $(CFLAGS) -o $@ review/v1/rev.c
review/v2/chk4: review/v2/chk4.c
	$(CC) $(CFLAGS) -o $@ review/v2/chk4.c
review/v2/chk4_mut: review/v2/chk4_mut.c
	$(CC) $(CFLAGS) -o $@ review/v2/chk4_mut.c

out:
	mkdir -p out

# --- the L=4 certificate ---
hash: | out
	test "`shasum -a 256 $(CERT) | cut -c1-64`" = $(CERT_SHA)
	test "`gzip -dc $(CERT) | shasum -a 256 | cut -c1-64`" = $(STREAM_SHA)
check4: code/check4 | out
	$(T) code/check4 $(CERT) > out/check4.txt 2> out/check4.time
	cmp out/check4.txt code/results/check4_B4_p094.txt
chk4: review/v2/chk4 | out
	gzip -dc $(CERT) | $(T) review/v2/chk4 1 18 > out/chk4.txt 2> out/chk4.time
	cmp out/chk4.txt review/v2/chk4_out.txt
chk4_mut: review/v2/chk4_mut | out
	gzip -dc $(CERT) 2>/dev/null | review/v2/chk4_mut 1 18 200000 > out/chk4_mut.log
	cmp out/chk4_mut.log review/v2/chk4_mut.log
probe: review/v2/chk4 | out
	sh review/v2/probe.sh $(CERT) > out/probe.log
	cmp out/probe.log review/v2/probe.log
rank4: | out
	gzip -dc $(CERT) 2>/dev/null | $(T) $(PY) review/v2/rank4.py 20000 > out/rank4.log 2> out/rank4.time
	cmp out/rank4.log review/v2/rank4.log
lb_check4: check4
	$(PY) code/lb_from_counts.py out/check4.txt 0.9426 0.9425 0.933 0.9329 0.94 > out/lb4_ours.log
	cmp out/lb4_ours.log checks/lb4_ours.log
lb_chk4: chk4
	$(PY) review/v2/lb4.py out/chk4.txt code/results/cert3_B4_p094.txt > out/lb4_review.log
	cmp out/lb4_review.log checks/lb4_review.log

# --- L=3 ---
search_L3: code/cert2 | out
	$(T) code/cert2 B 3 0.965 0 out/cyl_B3_new.txt > out/cert2_B3_exact.txt 2> out/cert2_L3.time
	cmp out/cert2_B3_exact.txt code/results/cert2_B3_exact.txt
	cmp out/cyl_B3_new.txt $(CYL)
check_L3: | out
	cp $(CYL) out/cyl_B3.txt
	$(T) $(PY) code/check_cert.py 3 out/cyl_B3.txt > out/check_B3.log 2> out/check_L3.time
	cmp out/check_B3.log code/results/check_B3.log
	cmp out/cyl_B3.txt.counts code/results/cyl_B3.txt.counts
disjoint_L3: code/disjoint | out
	$(T) code/disjoint $(CYL) > out/disjoint_B3.log 2> out/disjoint_L3.time
	cmp out/disjoint_B3.log code/results/disjoint_B3.log
recount_L3: review/v1/rev | out
	$(T) review/v1/rev count > out/mycount.txt 2> out/recount_L3.time
	cmp out/mycount.txt review/v1/mycount.txt
poly_L3: recount_L3
	$(PY) review/v1/poly.py out/mycount.txt code/results/poly_B3.txt > out/poly3_review.log
	cmp out/poly3_review.log checks/poly3_review.log
rankcheck_L3: review/v1/rev | out
	cd review/v1 && $(T) $(PY) rankcheck.py 3000 > ../../out/rankcheck.log 2> ../../out/rankcheck.time
	cmp out/rankcheck.log review/v1/rankcheck.log

# --- tests of the programs, and the sanity check of Lemma 6 ---
validate: code/blocks code/pgtest | out
	$(T) $(PY) code/validate.py 300 B 3 100 > out/validate.log 2> out/validate.time
	cmp out/validate.log code/results/validate.log
glue: | out
	$(T) $(PY) review/v1/gluecheck.py 4 4000 20261205 > out/gluecheck_L4.log 2> out/glue.time
	cmp out/gluecheck_L4.log review/v1/gluecheck_L4.log

# --- numbers and tables of the paper, from the saved outputs ---
table: | out
	$(PY) checks/make_table.py > out/table_L4.tex
	cmp out/table_L4.tex checks/table_L4.tex
paper_numbers: | out
	$(PY) checks/paper_numbers.py > out/paper_numbers.log
	cmp out/paper_numbers.log checks/paper_numbers.log
numbers:
	$(PY) numbers_check.py

# --- the last review pass: a third checker, and exhaustive tests for small L ---
review3: $(REVIEW3)
	@echo REVIEW PROGRAMS PASSED
review/v3/replay: review/v3/replay.cpp review/v3/geo.hpp
	$(CXX) $(CXXFLAGS) -o $@ review/v3/replay.cpp
review/v3/replay_mut: review/v3/replay_mut.cpp review/v3/geo.hpp
	$(CXX) $(CXXFLAGS) -o $@ review/v3/replay_mut.cpp
review/v3/small: review/v3/small.cpp review/v3/geo.hpp
	$(CXX) $(CXXFLAGS) -o $@ review/v3/small.cpp
review/v3/cube3: review/v3/cube3.cpp review/v3/geo.hpp
	$(CXX) $(CXXFLAGS) -o $@ review/v3/cube3.cpp
replay: review/v3/replay | out
	gzip -dc $(CERT) | $(T) review/v3/replay 4 2000 > out/replay4.txt 2> out/replay.time
	grep '^trailing: none' out/replay4.txt
	grep '^cnt' out/replay4.txt > out/replay4.cnt
	grep '^cnt' code/results/check4_B4_p094.txt | cmp - out/replay4.cnt
replay_mut: review/v3/replay_mut | out
	gzip -dc $(CERT) 2>/dev/null | review/v3/replay_mut 4 > out/replay_mut.txt
	grep 'mutated nodes 300000, wrongly accepted 0$$' out/replay_mut.txt
glue_all: review/v3/small | out
	review/v3/small glue 3 > out/glue3.txt
	grep 'only at w: 0$$' out/glue3.txt
	$(T) review/v3/small glue 4 > out/glue4.txt 2> out/glue4.time
	grep 'only at w: 0$$' out/glue4.txt
exact3: review/v3/small replay | out
	$(T) review/v3/small exact3 > out/exact3.txt 2> out/exact3.time
	$(PY) review/v3/eval.py paper/rigidity-percolation-bound.tex > out/eval.txt
	grep 'Table 1 of tex == my replay: True' out/eval.txt
	grep 'good+bad==1: True' out/eval.txt
	grep 'tex polynomial == pi_3 of my exact enumeration: True' out/eval.txt
cube3: review/v3/cube3 | out
	$(T) review/v3/cube3 $(CYL) 14 60 > out/cube3.txt 2> out/cube3.time
	grep 'mismatches 0$$' out/cube3.txt

# --- optional, long ---
certificate: code/cert3 | out
	$(T) code/cert3 B 4 0.94 3e-9 out/cert3_B4_p094.gz > out/cert3_B4_p094.txt 2> out/cert3.err
	cmp out/cert3_B4_p094.txt code/results/cert3_B4_p094.txt
	test "`gzip -dc out/cert3_B4_p094.gz | shasum -a 256 | cut -c1-64`" = $(STREAM_SHA)
	@echo SAME CERTIFICATE
montecarlo: code/blocks | out
	$(T) sh code/sweep1.sh B > out/sweep1_B.log 2> out/sweep1_B.time
	grep '^B' code/results/sweep1.log | cmp - out/sweep1_B.log
	@echo SAME ESTIMATES
