"""paper_numbers.py -- recompute, from the saved tables only, the auxiliary numbers quoted in the paper
that are not printed verbatim by the programs in code/ and review/.
Reads (paths relative to the repository root):
  code/results/cyl_B3.txt.counts   (L=3 cylinder table, written by code/check_cert.py)
  code/results/poly_B3.txt         (L=3 polynomial)
  code/results/check4_B4_p094.txt  (L=4 cylinder table, written by code/check4.c)
  code/results/sweep1.log          (Monte Carlo, code/blocks.c)
All exact numbers use Python fractions.  usage: python3 checks/paper_numbers.py  (run from the repository root)"""
from fractions import Fraction as F
from math import comb

def table(fn, prefix=None):
    out = {}
    for l in open(fn):
        t = l.split()
        if prefix:
            if not t or t[0] != prefix: continue
            t = t[1:]
        if len(t) == 3: out[(int(t[0]), int(t[1]))] = int(t[2])
    return out

def poly(cnt, deg):
    a = [0] * (deg + 1)
    for (o, c), n in cnt.items():
        for j in range(c + 1): a[o + j] += n * comb(c, j) * (-1) ** j
    return a

c3 = table('code/results/cyl_B3.txt.counts')
a3 = poly(c3, 54)
ref = {int(k): int(v) for k, v in (l.split() for l in open('code/results/poly_B3.txt') if not l.startswith('#'))}
print('L=3: classes', len(c3), 'cylinders', sum(c3.values()))
print('L=3: polynomial from cylinder table equals poly_B3.txt:', {k: v for k, v in enumerate(a3) if v} == ref)
print('L=3: lowest degree', min(ref), 'highest degree', max(ref), 'number of nonzero coefficients', len(ref))
print('L=3: sum of coefficients (pi_3(1)) =', sum(ref.values()))
print('L=3: smallest number of open bonds in a good cylinder', min(o for o, c in c3), '; cylinder with no closed bond: o =', [o for (o, c) in c3 if c == 0])
P3 = lambda p: sum(v * p ** k for k, v in ref.items())
for s in ['9761/10000', '9760/10000', '9654/10000', '9653/10000']:
    v = P3(F(s)); print(f'L=3: pi_3({s}) = {float(v):.10f}', '> 8457/10000' if v > F(8457, 10000) else '<= 8457/10000', '| > 77/100' if v > F(77, 100) else '| <= 77/100')

def bisect(f, th, lo, hi, it=60):
    lo, hi = F(lo), F(hi)
    assert f(lo) < th < f(hi)
    for _ in range(it):
        mid = (lo + hi) / 2
        if f(mid) > th: hi = mid
        else: lo = mid
    return float(lo), float(hi)
print('L=3: pi_3(p) = 0.8457 at p in', bisect(P3, F(8457, 10000), '0.97', '0.98', 40))
print('L=3: pi_3(p) = 0.77   at p in', bisect(P3, F(77, 100), '0.96', '0.97', 40))

c4 = table('code/results/check4_B4_p094.txt', 'cnt')
print('L=4: classes', len(c4), 'cylinders', sum(c4.values()))
print('L=4: smallest number of open bonds in a good cylinder', min(o for o, c in c4), '; largest number of closed bonds', max(c for o, c in c4),
      '; cylinder with no closed bond: o =', [o for (o, c) in c4 if c == 0])
LB4 = lambda p: sum(n * p ** o * (1 - p) ** c for (o, c), n in c4.items())
print('L=4: LB_4(p) = 0.8457 at p in', bisect(LB4, F(8457, 10000), '0.94', '0.95', 30))
print('L=4: LB_4(p) = 0.77   at p in', bisect(LB4, F(77, 100), '0.93', '0.94', 30))

# Monte Carlo (not a proof): linear interpolation of the estimates in sweep1.log
mc = {}
for l in open('code/results/sweep1.log'):
    t = l.split()
    if len(t) < 6 or t[0] != 'B': continue
    L = int(t[1][2:]); p = float(t[3][2:]); P = float(t[4][2:]); mc.setdefault(L, []).append((p, P))
for L in sorted(mc):
    pts = sorted(mc[L]); row = []
    for th in (0.77, 0.8457):
        x = None
        for (p1, P1), (p2, P2) in zip(pts, pts[1:]):
            if P1 < th <= P2: x = p1 + (th - P1) * (p2 - p1) / (P2 - P1); break
        row.append(f'{x:.3f}' if x else 'n/a')
    print(f'MC design B L={L}: estimate crosses 0.77 at p~{row[0]}, crosses 0.8457 at p~{row[1]}')

# geometry of Own(l) for a horizontal link (Q = [0,2L]x[0,L]); bonds with base (a,b), 0<=a<2L, 0<=b<L
for L in (3, 4):
    pts = [(a, b) for a in range(2 * L + 1) for b in range(L + 1)]
    bonds = []
    for a in range(2 * L):
        for b in range(L):
            bonds += [((a, b), (a + 1, b)), ((a, b), (a, b + 1)), ((a + 1, b), (a, b + 1))]
    deg = {v: 0 for v in pts}
    for u, v in bonds: deg[u] += 1; deg[v] += 1
    top_right = [v for v in pts if (v[1] == L or v[0] == 2 * L)]
    print(f'geometry L={L}: bonds {len(bonds)}, lattice points {len(pts)}, met by a bond {sum(1 for v in pts if deg[v])},',
          f'max degree on top/right sides {max(deg[v] for v in top_right)}, degree of corner (2L,L) {deg[(2 * L, L)]}')
