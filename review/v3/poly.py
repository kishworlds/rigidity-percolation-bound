# exact comparison: count tables -> polynomials in p, integer arithmetic; and LB at rational points by pure integers
import sys
from math import comb
from collections import defaultdict
def rd(f,tag):
    t={}
    for l in open(f):
        w=l.split()
        if w and w[0]==tag: t[int(w[1]),int(w[2])]=int(w[3])
    return t
def poly(t):
    r=defaultdict(int)
    for (o,c),N in t.items():
        for i in range(c+1): r[o+i]+=(-1)**i*comb(c,i)*N
    return {k:v for k,v in sorted(r.items()) if v}
def frac(t,a,d):  # sum N a^o (d-a)^c / d^(o+c) as integer numerator over d^M
    M=max(o+c for o,c in t); return sum(N*a**o*(d-a)**c*d**(M-o-c) for (o,c),N in t.items()),d**M
def dec(n,d,k=12): return "0."+str(n*10**k//d).zfill(k)
