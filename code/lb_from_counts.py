"""lb_from_counts.py -- exact rational evaluation of LB(p) = sum N p^o (1-p)^c from the 'cnt o c N' lines printed by check4
(2026-12-05).  Reports LB at given p values and the smallest p0 = k/10^4 with LB(p0) > threshold.
usage: python3 lb_from_counts.py check4_output.txt  [p ...]"""
import sys
from fractions import Fraction
cnt = [tuple(map(int, l.split()[1:])) for l in open(sys.argv[1]) if l.startswith('cnt ')]
LB = lambda p: sum(N * p ** o * (1 - p) ** c for o, c, N in cnt)
print(f"{len(cnt)} (o,c) classes, {sum(N for _, _, N in cnt)} cylinders")
for ps in sys.argv[2:] or ['0.93', '0.94', '0.95']:
    p = Fraction(ps); v = LB(p)
    print(f"LB({ps}) = {float(v):.10f}   > 0.77: {v > Fraction('0.77')}   > 0.8457: {v > Fraction('0.8457')}")
for th in (Fraction('0.77'), Fraction('0.8457')):
    # float scan to locate, then exact rational confirmation of the chosen k (LB need not be monotone, so we only claim LB(k/10^4) > th)
    fl = lambda k: sum(N * (k / 10000) ** o * (1 - k / 10000) ** c for o, c, N in cnt)
    ks = [k for k in range(9000, 10001) if fl(k) > float(th) + 1e-9]
    best = None
    for k in ks:
        if LB(Fraction(k, 10000)) > th: best = k; break
    print(f"smallest k/10^4 in [0.9,1] with LB > {float(th)} (confirmed exactly): {best/10000 if best else None}" + (f"  LB = {float(LB(Fraction(best,10000))):.10f}" if best else ""))
