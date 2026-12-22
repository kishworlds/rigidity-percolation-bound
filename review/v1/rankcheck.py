# Independent evaluator by rigidity-matrix rank mod prime (no pebble game), compared against rev eval.
import random, subprocess, sys
P=(1<<61)-1
NV=28
def vid(a,b): return a*4+b
B=[]
for a in range(6):
    for b in range(3):
        B.append((vid(a,b),vid(a+1,b))); B.append((vid(a,b),vid(a,b+1))); B.append((vid(a+1,b),vid(a,b+1)))
VA=[v//4 for v in range(NV)]; VB=[v%4 for v in range(NV)]
rng=random.Random(12345)
X=[rng.randrange(1,P) for _ in range(NV)]; Y=[rng.randrange(1,P) for _ in range(NV)]
def row(u,v):
    r={}
    dx=(X[u]-X[v])%P; dy=(Y[u]-Y[v])%P
    r[2*u]=dx; r[2*u+1]=dy; r[2*v]=(-dx)%P; r[2*v+1]=(-dy)%P
    return r
class Basis:
    def __init__(s): s.rows={}  # pivot -> row dict (normalized pivot=1)
    def reduce(s,r):
        r=dict(r)
        while r:
            piv=min(r)
            if piv not in s.rows: return r
            f=r[piv]; br=s.rows[piv]
            for k,val in br.items():
                nv=(r.get(k,0)-f*val)%P
                if nv: r[k]=nv
                else: r.pop(k,None)
        return r
    def add(s,r):
        r=s.reduce(r)
        if not r: return False
        piv=min(r); inv=pow(r[piv],P-2,P)
        s.rows[piv]={k:v*inv%P for k,v in r.items()}
        return True
def event(mask):
    bs=Basis(); adj=[[] for _ in range(NV)]
    for k,(u,v) in enumerate(B):
        if mask>>k&1:
            bs.add(row(u,v)); adj[u].append(v); adj[v].append(u)
    memo={}
    def rigid(u,v):
        if u>v: u,v=v,u
        if (u,v) not in memo: memo[(u,v)]=not bs.reduce(row(u,v))
        return memo[(u,v)]
    done=set()
    for k,(u,v) in enumerate(B):
        if not (mask>>k&1) or k in done: continue
        C={u,v}
        for w in range(NV):
            if w in C or not adj[w]: continue
            if rigid(w,u) and rigid(w,v): C.add(w)
        for j,(x,y) in enumerate(B):
            if mask>>j&1 and x in C and y in C: done.add(j)
        def cross(alo,ahi,blo,bhi,horiz):
            ok=lambda v: v in C and alo<=VA[v]<=ahi and blo<=VB[v]<=bhi
            st=[v for v in range(NV) if ok(v) and ((VA[v]==alo) if horiz else (VB[v]==blo))]
            vis=set(st)
            while st:
                v=st.pop()
                if (VA[v]==ahi) if horiz else (VB[v]==bhi): return True
                for w in adj[v]:
                    if w not in vis and ok(w): vis.add(w); st.append(w)
            return False
        if cross(0,3,1,2,True) and cross(1,2,0,3,False) and cross(3,6,1,2,True) and cross(4,5,0,3,False): return 1
    return 0
N=int(sys.argv[1]); r2=random.Random(777)
masks=[]
for i in range(N):
    p=[0.9654,0.9761,0.93,0.88,0.8][i%5]
    m=0
    for k in range(54):
        if r2.random()<p: m|=1<<k
    masks.append(m)
out=subprocess.run(['./rev','eval'],input='\n'.join('%x'%m for m in masks),capture_output=True,text=True).stdout.split()
mis=0; cnt={}
for i,m in enumerate(masks):
    e=event(m); p=[0.9654,0.9761,0.93,0.88,0.8][i%5]
    c=cnt.setdefault(p,[0,0]); c[0]+=1; c[1]+=e
    if e!=int(out[i]): mis+=1
print('configs',N,'mismatch',mis)
for p,c in cnt.items(): print('p',p,'n',c[0],'freq',c[1]/c[0])
