# Looks up every number of numbers.md in the saved output it names.
# Run from the repository root:  python3 numbers_check.py   (standard library only, under a second)
import os, sys

ROOT = os.path.dirname(os.path.abspath(__file__))
SEARCH4 = ('design B L 4 m 96 p0 0.940000 eps 3e-09 nodes 284150620 evals 901787969 goodcyl 18049990 '
           'good 0.82712536 bad 0.07070183 undecided 0.10217281')

# (row, file relative to the repository root, strings that must occur in that file)
ROWS = [
    ('Thm1', 'checks/lb4_ours.log', ['LB(0.9426) = 0.8461187184   > 0.77: True   > 0.8457: True',
                                     'smallest k/10^4 in [0.9,1] with LB > 0.8457 (confirmed exactly): 0.9426']),
    ('Thm1-second', 'checks/lb4_review.log', ['LB(9426/10000) = 0.8461187184 > 8457/10000']),
    ('LB4-9425', 'checks/lb4_ours.log', ['LB(0.9425) = 0.8454095775   > 0.77: True   > 0.8457: False']),
    ('LB4-9425-second', 'checks/lb4_review.log', ['LB(9425/10000) = 0.8454095775 <= 8457/10000']),
    ('search', 'code/results/cert3_B4_p094.txt', [SEARCH4]),
    ('checker1', 'code/results/check4_B4_p094.txt', ['check4: L=4 m=96 n=45 p0=0.94 eps=3e-9 : certified good cylinders 18049990 '
                                                     '(pruned 264453186, bad 1647444) -- all rigid (rank mod 2^31-1) with the 4 crossings']),
    ('checker2', 'review/v2/chk4_out.txt', ['header: CERT3 B 4 96 45 0.94 3e-9', 'stream ended cleanly: yes',
                                            'nodes 284150620 good 18049990 bad 1647444 pruned 264453186',
                                            'good cylinders failing verification: 0']),
    ('root', 'code/results/check4_B4_p094.txt', ['cnt 53 0 1\n']),
    ('table-shape', 'checks/paper_numbers.log', ['L=4: classes 121 cylinders 18049990',
                                                 'L=4: smallest number of open bonds in a good cylinder 43 ; largest number of closed bonds 6 ; '
                                                 'cylinder with no closed bond: o = [53]']),
    ('conventions', 'review/v2/probe.log', ['probe vconv 1 econv 18 good 3000 fails 0\n']),
    ('mutant', 'review/v2/chk4_mut.log', ['probe vconv 1 econv 18 good 200000 fails 200000\n']),
    ('rank-spot', 'review/v2/rank4.log', ['rank-only spot check: cylinders 20000 pass 20000 fail 0']),
    ('L3-geometry', 'checks/paper_numbers.log', ['geometry L=3: bonds 54, lattice points 28, met by a bond 27, max degree on top/right sides 2, '
                                                 'degree of corner (2L,L) 0']),
    ('L3-search', 'code/results/cert2_B3_exact.txt', ['design B L 3 m 54', 'eps 0 ', 'goodcyl 26292 ', 'undecided 0.00000000']),
    ('L3-poly', 'code/results/poly_B3.txt', ['29 4\n31 280\n32 -466\n33 2127\n34 -5528\n35 6287\n36 -5299\n37 5839\n38 -13050\n39 21902\n'
                                             '40 -11213\n41 -8902\n42 11077\n43 -3057\n']),
    ('L3-poly-from-table', 'checks/paper_numbers.log', ['L=3: polynomial from cylinder table equals poly_B3.txt: True',
                                                        'L=3: lowest degree 29 highest degree 43', 'L=3: sum of coefficients (pi_3(1)) = 1']),
    ('L3-check', 'code/results/check_B3.log', ['verified 26292 good cylinders (rigidity by exact rank mod 2^61-1, crossings by BFS); m=54',
                                               '9761/10000 = 0.9761;  LB(p0) = 0.8459205695', '4827/5000 = 0.9654;  LB(p0) = 0.7703955939']),
    ('L3-disjoint', 'code/results/disjoint_B3.log', ['cylinders 26292, overlapping pairs 0']),
    ('L3-recount', 'checks/poly3_review.log', ['good cylinders 44763 bad 529071', 'good+bad == 1 identically: True', 'matches poly_B3.txt: True']),
    ('KSS', 'checks/lb4_ours.log', ['LB(0.933) = 0.7706961065   > 0.77: True']),
    ('glue', 'review/v1/gluecheck_L4.log', ['L 4 configs 4000 pairs with both events 7816 min shared vertices 12 violations 0']),
    ('MC-094', 'code/results/sweep1.log', ['B L=4 m=96 p=0.9400 P=0.89755 +- 0.00429 (N=20000)']),
    ('MC-LB', 'checks/lb4_ours.log', ['LB(0.94) = 0.8271253637']),
    ('MC-cross', 'checks/paper_numbers.log', ['MC design B L=4: estimate crosses 0.77 at p~0.912, crosses 0.8457 at p~0.928',
                                              'L=6: estimate crosses 0.77 at p~0.842, crosses 0.8457 at p~0.855',
                                              'L=8: estimate crosses 0.77 at p~0.799, crosses 0.8457 at p~0.815',
                                              'L=16: estimate crosses 0.77 at p~0.735, crosses 0.8457 at p~0.741',
                                              'L=32: estimate crosses 0.77 at p~0.699, crosses 0.8457 at p~0.704']),
    ('degrees', 'checks/paper_numbers.log', ['geometry L=4: bonds 96, lattice points 45, met by a bond 44, max degree on top/right sides 2, '
                                             'degree of corner (2L,L) 0']),
]

bad = 0
def read(f): return open(os.path.join(ROOT, f), encoding='utf-8').read()
for row, f, needles in ROWS:
    try:
        text = read(f)
    except OSError as e:
        print('MISSING FILE', row, f, e); bad += 1; continue
    for s in needles:
        if s not in text:
            print('NOT FOUND', row, f, repr(s)); bad += 1

# conventions: the other 47 conventions fail on every one of the first 3,000 good cylinders (or cannot be read)
probe = [l for l in read('review/v2/probe.log').splitlines() if l.startswith('probe')]
if len(probe) != 48 or sum(l.endswith(' fails 0') for l in probe) != 1 or sum(l.endswith(' fails 3000') for l in probe) != 47:
    print('NOT FOUND', 'conventions: 48 candidates, one without failures'); bad += 1

# tables-equal: the search and both checkers print the same table N_{o,c}
tables = [[l for l in read(f).splitlines() if l.startswith('cnt ')] for f in
          ('code/results/cert3_B4_p094.txt', 'code/results/check4_B4_p094.txt', 'review/v2/chk4_out.txt')]
if not (len(tables[0]) == 121 and tables[0] == tables[1] == tables[2]):
    print('NOT FOUND', 'tables-equal'); bad += 1

# table1: every line of the table in the paper is the one made from the first checker's output
paper = read('paper/rigidity-percolation-bound.tex')
rows = [l for l in read('checks/table_L4.tex').splitlines() if l and not l.startswith('%')]
missing = [l for l in rows if l not in paper]
if len(rows) != 27 or missing:
    print('NOT FOUND', 'table1', missing[:2]); bad += 1

print('checked', len(ROWS) + 2, 'rows')
if bad:
    print(bad, 'NUMBERS NOT FOUND'); sys.exit(1)
print('ALL NUMBERS FOUND')
