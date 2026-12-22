"""check_cert.py -- independent verification of a cert2 certificate for design B (2026-12-05).
Rebuilds the block geometry itself (does not use blocks.c), and for every good cylinder (T open, C closed, W vertex set):
  1. T and C are disjoint;
  2. the open edges of T inside W form a generically RIGID graph: rank of the rigidity matrix at fixed integer
     coordinates, computed mod the prime 2^61-1, equals 2|W|-3.  (rank mod q <= rank over Q <= generic rank <= 2|W|-3,
     so equality PROVES generic rigidity -- no trust in the pebble game needed);
  3. inside that rigid graph there are the four inner crossings of the event (BFS).
Pairwise disjointness of the cylinders is checked by disjoint.c.  Then the lower bound polynomial
  LB(p) = sum_cyl p^|T| (1-p)^|C|   (valid for every p, because E is increasing and the cylinders are disjoint)
is evaluated in exact rational arithmetic and the smallest p0 = k/10^4 with LB(p0) > threshold is reported.
usage: python3 check_cert.py L cylfile [threshold ...]"""
import sys, random
from fractions import Fraction
Q = (1 << 61) - 1

def build_B(L):
    V = [(a, b) for a in range(2 * L + 1) for b in range(L + 1)]
    idx = {v: i for i, v in enumerate(V)}
    E = []
    for a in range(2 * L):
        for b in range(L):
            E.append(((a, b), (a + 1, b))); E.append(((a, b), (a, b + 1))); E.append(((a + 1, b), (a, b + 1)))
    return V, idx, E

def rank_mod(rows, ncols):
    rows = [r[:] for r in rows if any(r)]
    rk = 0
    for c in range(ncols):
        piv = None
        for i in range(rk, len(rows)):
            if rows[i][c]: piv = i; break
        if piv is None: continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        inv = pow(rows[rk][c], Q - 2, Q); pr = rows[rk]
        for i in range(rk + 1, len(rows)):
            f = rows[i][c]
            if f:
                f = f * inv % Q
                rows[i] = [(x - f * y) % Q for x, y in zip(rows[i], pr)]
        rk += 1
        if rk == len(rows): break
    return rk

def main():
    L = int(sys.argv[1]); fn = sys.argv[2]
    ths = [Fraction(t) for t in sys.argv[3:]] or [Fraction('0.77'), Fraction('0.8457')]
    V, idx, E = build_B(L); m = len(E); n = len(V)
    rnd = random.Random(20261205)
    X = [(rnd.randrange(1, Q), rnd.randrange(1, Q)) for _ in range(n)]
    cnt = {}; ncyl = 0
    for line in open(fn):
        ts, cs, ws = line.split()
        T = int(ts, 16); C = int(cs, 16)
        assert T & C == 0, "T and C overlap"
        assert T >> m == 0 and C >> m == 0
        W = [i for i, ch in enumerate(ws) if ch == '1']; Wset = set(W)
        F = [E[e] for e in range(m) if (T >> e) & 1 and idx[E[e][0]] in Wset and idx[E[e][1]] in Wset]
        # rigidity by rank mod Q
        col = {v: k for k, v in enumerate(W)}
        rows = []
        for (u, v) in F:
            iu, iv = idx[u], idx[v]; r = [0] * (2 * len(W))
            dx = (X[iu][0] - X[iv][0]) % Q; dy = (X[iu][1] - X[iv][1]) % Q
            r[2 * col[iu]] = dx; r[2 * col[iu] + 1] = dy; r[2 * col[iv]] = (-dx) % Q; r[2 * col[iv] + 1] = (-dy) % Q
            rows.append(r)
        assert len(W) >= 2 and rank_mod(rows, 2 * len(W)) == 2 * len(W) - 3, "witness not rigid"
        adj = {}
        for (u, v) in F: adj.setdefault(u, []).append(v); adj.setdefault(v, []).append(u)
        def path(strip, src, dst):
            st = [v for v in adj if strip(v) and src(v)]; seen = set(st)
            while st:
                x = st.pop()
                if dst(x): return True
                for y in adj[x]:
                    if y not in seen and strip(y): seen.add(y); st.append(y)
            return False
        for s in range(2):
            x0 = s * L
            assert path(lambda t: x0 <= t[0] <= x0 + L and 1 <= t[1] <= L - 1, lambda t: t[0] == x0, lambda t: t[0] == x0 + L), "no H crossing"
            assert path(lambda t: x0 + 1 <= t[0] <= x0 + L - 1 and 0 <= t[1] <= L, lambda t: t[1] == 0, lambda t: t[1] == L), "no V crossing"
        k = (bin(T).count('1'), bin(C).count('1')); cnt[k] = cnt.get(k, 0) + 1; ncyl += 1
    print(f"verified {ncyl} good cylinders (rigidity by exact rank mod 2^61-1, crossings by BFS); m={m}")
    def LB(p): return sum(c * p ** o * (1 - p) ** cl for (o, cl), c in cnt.items())
    for th in ths:
        lo = None
        for k in range(5000, 10001):
            p = Fraction(k, 10000)
            if LB(p) > th: lo = p; break
        print(f"threshold {th} ({float(th)}): smallest p0=k/10^4 with LB(p0) > threshold: {lo} = {float(lo) if lo else None};  LB(p0) = {float(LB(lo)) if lo else None}")
    for p in ['0.95', '0.96', '0.965', '0.97', '0.98']:
        print(f"LB({p}) = {float(LB(Fraction(p))):.8f}")
    with open(fn + '.counts', 'w') as f:
        for (o, cl), c in sorted(cnt.items()): f.write(f"{o} {cl} {c}\n")

if __name__ == '__main__':
    main()
