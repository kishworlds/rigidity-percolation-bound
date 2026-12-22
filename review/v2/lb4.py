import sys
from fractions import Fraction as F
cnt={}
for l in open(sys.argv[1]):
    t=l.split()
    if t and t[0]=='cnt': cnt[(int(t[1]),int(t[2]))]=int(t[3])
print('classes',len(cnt),'cylinders',sum(cnt.values()))
if len(sys.argv)>2:
    ref={}
    for l in open(sys.argv[2]):
        t=l.split()
        if t and t[0]=='cnt': ref[(int(t[1]),int(t[2]))]=int(t[3])
    print('count table equals',sys.argv[2],':',ref==cnt)
def lb(p): return sum(n*p**o*(1-p)**c for (o,c),n in cnt.items())
for s,th in [('9426/10000','8457/10000'),('9425/10000','8457/10000'),('933/1000','77/100'),('9329/10000','77/100'),('94/100','8457/10000')]:
    v=lb(F(s)); print('LB(%s) = %.10f'%(s,float(v)),'>' if v>F(th) else '<=',th)
