# usage (repository root, after out/replay4.txt and out/exact3.txt are made): python3 review/v3/eval.py paper/rigidity-percolation-bound.tex
import sys,re
from poly import *
t=rd('out/replay4.txt','cnt'); 
tex=open(sys.argv[1]).read(); body=tex.split(r'\midrule')[1]
T={}
for line in body.strip().split(r'\\'):
    w=[x.strip().replace(r'\,','') for x in line.strip().split('&')]
    if len(w)==8:
        for c,x in enumerate(w[1:]):
            if x: T[int(w[0]),c]=int(x)
print('entries',len(t),'total',sum(t.values()),'Table 1 of tex == my replay:',T==t)
tot=[int(x.strip().replace(r'\,','')) for x in tex.split(r'\midrule')[2].split(r'\\')[0].split('&')[1:]]
print('column totals ok:',tot==[sum(N for (o,c),N in t.items() if c==k) for k in range(7)])
for f in ('code/results/cert3_B4_p094.txt','code/results/check4_B4_p094.txt','review/v2/chk4_out.txt'):
    try: print(f, rd(f,'cnt')==t)
    except Exception as e: print(f,e)
for a,d in ((9426,10000),(9425,10000),(933,1000),(94,100),(9329,10000)):
    n,m=frac(t,a,d); print(a,d,dec(n,m),'>0.8457:',n*10000>8457*m,'>0.77:',n*100>77*m)
# the inequality via the fully expanded integer polynomial as well
P=poly(t); n=sum(v*9426**k*10000**(max(P)-k) for k,v in P.items()); print('expanded polynomial, degree',max(P),': LB4(.9426) =',dec(n,10000**max(P)))
# monotone on [.94,1]? derivative sign on a fine grid is not needed for the proof
g3=rd('out/exact3.txt','cnt'); b3=rd('out/exact3.txt','bad'); p3=poly(g3); q3=poly(b3)
print('L=3 mine: good',sum(g3.values()),'bad',sum(b3.values()),'good+bad==1:',{k:p3.get(k,0)+q3.get(k,0) for k in set(p3)|set(q3) if p3.get(k,0)+q3.get(k,0)}=={0:1})
print('pi_3 =',p3)
s=re.search(r'\\LB_3\(p\)=(.*?)with \$\\LB_3',tex,re.S).group(1); s=re.sub(r'\\\]|\\\[|\\qquad|[,\s]','',s)
tp={int(m[1]):int(m[0]) for m in re.findall(r'([+-]?\d+)p\^\{(\d+)\}',s)}; print('tex polynomial == pi_3 of my exact enumeration:',tp==p3, 'at 1:',sum(tp.values()))
for a in (9761,9760,9654): 
    n=sum(v*a**k*10000**(43-k) for k,v in p3.items()); print('pi_3',a,dec(n,10000**43))
