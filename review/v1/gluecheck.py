# Empirical test of the gluing lemma: for two renormalised edges e,f sharing a square S,
# whenever both events hold, EVERY qualifying rigid component of Q_e and of Q_f share >=2 vertices.
# Rigidity by rank mod 2^61-1 at random coordinates (no pebble game).
import random, sys, itertools
P=(1<<61)-1
L=int(sys.argv[1]); N=int(sys.argv[2]); seed=int(sys.argv[3])
rng=random.Random(seed)
coord={}
def xy(v):
    if v not in coord: coord[v]=(rng.randrange(1,P),rng.randrange(1,P))
    return coord[v]
def row(u,v):
    (xu,yu),(xv,yv)=xy(u),xy(v); dx=(xu-xv)%P; dy=(yu-yv)%P
    return {(u,0):dx,(u,1):dy,(v,0):(-dx)%P,(v,1):(-dy)%P}
class Basis:
    def __init__(s): s.rows={}
    def reduce(s,r):
        r=dict(r)
        while r:
            piv=min(r)
            if piv not in s.rows: return r
            f=r[piv]
            for k,val in s.rows[piv].items():
                nv=(r.get(k,0)-f*val)%P
                if nv: r[k]=nv
                else: r.pop(k,None)
        return r
    def add(s,r):
        r=s.reduce(r)
        if not r: return
        piv=min(r); inv=pow(r[piv],P-2,P); s.rows[piv]={k:v*inv%P for k,v in r.items()}
def owned(sq):
    i,j=sq; bs=[]
    for a in range(i*L,i*L+L):
        for b in range(j*L,j*L+L):
            bs+=[((a,b),(a+1,b)),((a,b),(a,b+1)),((a+1,b),(a,b+1))]
    return bs
def qualifying(squares,openset):
    bonds=[e for s in squares for e in owned(s) if e in openset]
    bs=Basis(); adj={}
    for u,v in bonds:
        bs.add(row(u,v)); adj.setdefault(u,[]).append(v); adj.setdefault(v,[]).append(u)
    memo={}
    def rigid(u,v):
        k=(u,v) if u<v else (v,u)
        if k not in memo: memo[k]=not bs.reduce(row(u,v))
        return memo[k]
    done=set(); res=[]
    for e in bonds:
        if e in done: continue
        u,v=e; C={u,v}
        for w in adj:
            if w not in C and rigid(w,u) and rigid(w,v): C.add(w)
        for x,y in bonds:
            if x in C and y in C: done.add((x,y))
        def cross(alo,ahi,blo,bhi,horiz):
            ok=lambda t: t in C and alo<=t[0]<=ahi and blo<=t[1]<=bhi
            st=[t for t in C if ok(t) and (t[0]==alo if horiz else t[1]==blo)]; vis=set(st)
            while st:
                t=st.pop()
                if (t[0]==ahi if horiz else t[1]==bhi): return True
                for w in adj[t]:
                    if w not in vis and ok(w): vis.add(w); st.append(w)
            return False
        good=True
        for (i,j) in squares:
            if not (cross(i*L,i*L+L,j*L+1,j*L+L-1,True) and cross(i*L+1,i*L+L-1,j*L,j*L+L,False)): good=False;break
        if good: res.append(frozenset(C))
    return res
S=(0,0); nb=[(1,0),(-1,0),(0,1),(0,-1)]
allsq=[S]+nb; allb=[e for s in allsq for e in owned(s)]
both=0; minint=10**9; viol=0; multi=0
for it in range(N):
    p=rng.choice([0.75,0.8,0.85,0.9,0.95])
    op={e for e in allb if rng.random()<p}
    q={n:qualifying([S,n],op) for n in nb}
    for n in nb:
        if len(q[n])>1: multi+=1
    for n1,n2 in itertools.combinations(nb,2):
        for A in q[n1]:
            for B in q[n2]:
                both+=1; k=len(A&B); minint=min(minint,k)
                if k<2: viol+=1; print('VIOLATION',n1,n2,sorted(op))
print('L',L,'configs',N,'pairs with both events',both,'min shared vertices',minint,'violations',viol,'cases with >1 qualifying component in one Q',multi)
