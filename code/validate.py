"""validate.py -- (1) pebble game vs rigidity-matrix rank over GF(P) with random integer coordinates;
(2) block event of blocks.c (design B / A) vs an independent Python implementation built only on matrix ranks.
Usage: python3 validate.py [ntests]"""
import random, subprocess, sys, os
P = (1 << 61) - 1
HERE = os.path.dirname(os.path.abspath(__file__))

def rank_mod(rows, ncols):
    rows = [r[:] for r in rows]; rk = 0; col = 0
    piv_row = 0
    for c in range(ncols):
        pr = None
        for i in range(piv_row, len(rows)):
            if rows[i][c] % P: pr = i; break
        if pr is None: continue
        rows[piv_row], rows[pr] = rows[pr], rows[piv_row]
        inv = pow(rows[piv_row][c], P - 2, P)
        for i in range(piv_row + 1, len(rows)):
            if rows[i][c] % P:
                f = rows[i][c] * inv % P
                rows[i] = [(x - f * y) % P for x, y in zip(rows[i], rows[piv_row])]
        piv_row += 1
        if piv_row == len(rows): break
    return piv_row

def rig_rank(n, edges, coords):
    rows = []
    for (u, v) in edges:
        r = [0] * (2 * n)
        dx = coords[u][0] - coords[v][0]; dy = coords[u][1] - coords[v][1]
        r[2*u] = dx % P; r[2*u+1] = dy % P; r[2*v] = (-dx) % P; r[2*v+1] = (-dy) % P
        rows.append(r)
    return rank_mod(rows, 2 * n) if rows else 0

def pair_matrix(n, edges, coords):
    r0 = rig_rank(n, edges, coords)
    rel = {}
    for a in range(n):
        for b in range(a + 1, n):
            rel[(a, b)] = int(rig_rank(n, edges + [(a, b)], coords) == r0)
    return r0, rel

def test_pebble(ntests):
    proc = subprocess.Popen([os.path.join(HERE, 'pgtest')], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)
    bad = 0
    for t in range(ntests):
        n = random.randint(3, 9)
        allp = [(a, b) for a in range(n) for b in range(a + 1, n)]
        m = random.randint(1, len(allp)); E = random.sample(allp, m); random.shuffle(E)
        coords = [(random.randrange(P), random.randrange(P)) for _ in range(n)]
        r0, rel = pair_matrix(n, E, coords)
        proc.stdin.write(f"{n} {m} " + " ".join(f"{u} {v}" for u, v in E) + "\n"); proc.stdin.flush()
        out = list(map(int, proc.stdout.readline().split()))
        exp = [r0] + [rel[(a, b)] for a in range(n) for b in range(a + 1, n)]
        if out != exp: bad += 1; print("MISMATCH", n, E, out, exp)
    proc.stdin.close(); proc.wait()
    print(f"pebble vs matrix rank: {ntests} random graphs, mismatches {bad}")

if __name__ == '__main__':
    random.seed(12345)
    test_pebble(int(sys.argv[1]) if len(sys.argv) > 1 else 300)

def parse_info(design, L):
    out = subprocess.run([os.path.join(HERE, 'blocks'), 'info', design, str(L)], capture_output=True, text=True).stdout.splitlines()
    edges = []; X = []
    for ln in out:
        if ln.startswith('e'):
            a = ln.split()[1].replace('(', ' ').replace(')', ' ').replace(',', ' ').replace('-', ' -').split()
            # format "(a,b)-(c,d)": tokens may include '-' joins; parse robustly
        if ln.startswith('X:'):
            X = [tuple(map(int, t.strip('()').split(','))) for t in ln[2:].split()]
    import re
    for ln in out:
        mm = re.match(r'e\d+ \((-?\d+),(-?\d+)\)-\((-?\d+),(-?\d+)\)', ln)
        if mm: a, b, c, d = map(int, mm.groups()); edges.append(((a, b), (c, d)))
    return edges, X

def py_event(design, L, edges, X, cfg):
    verts = sorted({v for e in edges for v in e}); idx = {v: i for i, v in enumerate(verts)}; n = len(verts)
    E = [(idx[u], idx[v]) for (u, v), o in zip(edges, cfg) if o]
    coords = [(random.randrange(P), random.randrange(P)) for _ in range(n)]
    r0, rel = pair_matrix(n, E, coords)
    R = lambda a, b: 1 if a == b else rel[(min(a, b), max(a, b))]
    comps = []
    for (u, v) in E:
        W = frozenset([u, v] + [w for w in range(n) if R(u, w) and R(v, w)])
        comps.append(W)
    for W in set(comps):
        if design == 'A':
            if all(idx[x] in W for x in X): return 1
            continue
        CE = [(u, v) for (u, v) in E if u in W and v in W]
        def path(strip, src, dst):
            S = [i for i in W if strip(verts[i]) and src(verts[i])]; seen = set(S)
            while S:
                x = S.pop()
                if dst(verts[x]): return True
                for (u, v) in CE:
                    for (p_, q_) in ((u, v), (v, u)):
                        if p_ == x and q_ not in seen and strip(verts[q_]): seen.add(q_); S.append(q_)
            return False
        ok = True
        for s in range(2):
            x0 = s * L
            if not path(lambda t: x0 <= t[0] <= x0 + L and 1 <= t[1] <= L - 1, lambda t: t[0] == x0, lambda t: t[0] == x0 + L): ok = False; break
            if not path(lambda t: x0 + 1 <= t[0] <= x0 + L - 1 and 0 <= t[1] <= L, lambda t: t[1] == 0, lambda t: t[1] == L): ok = False; break
        if ok: return 1
    return 0

def test_event(design, L, ntests, pr):
    edges, X = parse_info(design, L)
    proc = subprocess.Popen([os.path.join(HERE, 'blocks'), 'eval', design, str(L)], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)
    bad = 0; ones = 0
    for t in range(ntests):
        p = random.choice(pr)
        cfg = [1 if random.random() < p else 0 for _ in edges]
        proc.stdin.write(''.join(map(str, cfg)) + '\n'); proc.stdin.flush()
        c = int(proc.stdout.readline()); py = py_event(design, L, edges, X, cfg); ones += py
        if c != py: bad += 1; print('EVENT MISMATCH', design, L, cfg, c, py)
    proc.stdin.close(); proc.wait()
    print(f"event {design} L={L}: {ntests} random configs (event true in {ones}), mismatches {bad}")

if __name__ == '__main__' and len(sys.argv) > 2:
    test_event(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), [0.75, 0.85, 0.9, 0.95])
