# rank-only spot check (no pebble game) of the first N good cylinders of the L=4 stream, read from stdin
import sys, random
P=(1<<61)-1; L=4; N=int(sys.argv[1])
vid=lambda a,b:a*5+b
B={}
for a in range(8):
    for b in range(4):
        c=a*4+b
        B[c*3]=(vid(a,b),vid(a+1,b)); B[c*3+1]=(vid(a,b),vid(a,b+1)); B[c*3+2]=(vid(a+1,b),vid(a,b+1))
r=random.Random(4); X=[r.randrange(1,P) for _ in range(45)]; Y=[r.randrange(1,P) for _ in range(45)]
def rank(edges):
    rows={}; rk=0
    for u,v in edges:
        dx=(X[u]-X[v])%P; dy=(Y[u]-Y[v])%P
        row={2*u:dx,2*u+1:dy,2*v:(-dx)%P,2*v+1:(-dy)%P}
        while row:
            piv=min(row)
            if piv not in rows: break
            f=row[piv]
            for k2,val in rows[piv].items():
                nv=(row.get(k2,0)-f*val)%P
                if nv: row[k2]=nv
                else: row.pop(k2,None)
        if row:
            piv=min(row); inv=pow(row[piv],P-2,P); rows[piv]={k2:v2*inv%P for k2,v2 in row.items()}; rk+=1
    return rk
f=sys.stdin.buffer; f.readline(); sys.setrecursionlimit(10000)
good=0; bad=0
def cross(Mv,adj,alo,ahi,blo,bhi,h):
    ok=lambda v: v in Mv and alo<=v//5<=ahi and blo<=v%5<=bhi
    st=[v for v in Mv if ok(v) and ((v//5==alo) if h else (v%5==blo))]; vis=set(st)
    while st:
        v=st.pop()
        if (v//5==ahi) if h else (v%5==bhi): return True
        for w in adj.get(v,[]):
            if w not in vis and ok(w): vis.add(w); st.append(w)
    return False
class Done(Exception): pass
def replay(O,C):
    global good,bad
    t=f.read(1)
    if t in(b'P',b'B'): return
    k=f.read(1)[0]; W=list(f.read(k)); m=f.read(6)
    Mv={v for v in range(45) if m[v>>3]>>(v&7)&1}
    Xs=O|set(W); assert not (set(W)&(O|C)) and len(set(W))==k
    E=[B[e] for e in Xs if B[e][0] in Mv and B[e][1] in Mv]
    adj={}
    for u,v in E: adj.setdefault(u,[]).append(v); adj.setdefault(v,[]).append(u)
    ok=set(adj)==Mv and rank(E)==2*len(Mv)-3 and cross(Mv,adj,0,4,1,3,1) and cross(Mv,adj,1,3,0,4,0) and cross(Mv,adj,4,8,1,3,1) and cross(Mv,adj,5,7,0,4,0)
    good+=ok; bad+=not ok
    if good+bad>=N: raise Done
    Oc=set(O)
    for w in W: replay(Oc,C|{w}); Oc.add(w)
try: replay(set(),set())
except Done: pass
print('rank-only spot check: cylinders',good+bad,'pass',good,'fail',bad)
