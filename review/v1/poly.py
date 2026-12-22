import sys
from fractions import Fraction as F
from math import comb
G={};Bd={}
for l in open(sys.argv[1]):
    t=l.split()
    if t[0] in'GB': (G if t[0]=='G' else Bd)[(int(t[1]),int(t[2]))]=int(t[3])
def poly(D):
    a=[0]*55
    for (o,c),n in D.items():
        for j in range(c+1): a[o+j]+=n*comb(c,j)*(-1)**j
    return a
g=poly(G); b=poly(Bd)
tot=[x+y for x,y in zip(g,b)]
print('good cylinders',sum(G.values()),'bad',sum(Bd.values()))
print('good+bad == 1 identically:',tot==[1]+[0]*54)
print('nonzero coeffs:',[(k,v) for k,v in enumerate(g) if v])
ref={}
if len(sys.argv)>2:
    for l in open(sys.argv[2]):
        if l.startswith('#') or not l.strip(): continue
        k,v=l.split(); ref[int(k)]=int(v)
    mine={k:v for k,v in enumerate(g) if v}
    print('matches poly_B3.txt:',mine==ref)
def ev(p): return sum(c*p**k for k,c in enumerate(g))
for s in ['9654/10000','9653/10000','9761/10000','9760/10000','1']:
    v=ev(F(s)); print(s,float(v), '>0.77' if v>F(77,100) else '<=0.77', '>0.8457' if v>F(8457,10000) else '<=0.8457')
