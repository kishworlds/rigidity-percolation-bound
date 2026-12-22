import gzip, itertools, sys
f=gzip.open(sys.argv[1],'rb')  # code/results/cert3_B4_p094.gz
print(f.readline())
assert f.read(1)==b'G'; k=f.read(1)[0]; W=list(f.read(k)); mask=f.read(6)
print(k,W,mask.hex())
L=4
bonds=lambda a,b:[((a,b),(a+1,b)),((a,b),(a,b+1)),((a+1,b),(a,b+1))]
res=[]
for cellmajor in (0,1):
  for corder in (0,1):
    for pm in itertools.permutations(range(3)):
      idx={}
      for a in range(2*L):
        for b in range(L):
          cell=a*L+b if corder else b*2*L+a
          for t,e in enumerate(bonds(a,b)):
            kk=cell*3+pm[t] if cellmajor else pm[t]*2*L*L+cell
            idx[kk]=e
      vs=set()
      for w in W: vs|=set(idx[w])
      deg={}
      for w in W:
        for v in idx[w]: deg[v]=deg.get(v,0)+1
      res.append((len(vs),min(deg.values()),cellmajor,corder,pm,sorted(vs)))
for r in sorted(res)[:8]: print(r[:5])
best=[r for r in res if r[0]==28 and r[1]>=2]
for r in best:
    print('candidate',r[2:5]); 
    for b in range(4,-1,-1): print(''.join('#' if (a,b) in r[5] else '.' for a in range(9)))
bits=[i for i in range(48) if mask[i>>3]>>(i&7)&1]; print('mask bits',bits)
