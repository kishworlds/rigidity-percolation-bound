// Independent recount (reviewer). L=3 two-box event, triangular lattice, generic 2D rigidity.
// Own pebble game; own decomposition. Usage: rev count | rev eval (reads hex masks from stdin)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define NV 28
#define NB 54
static int bu[NB], bv[NB];
static int VA[NV], VB[NV];
static int vid(int a,int b){return a*4+b;}
static void setup(void){
  int k=0;
  for(int a=0;a<7;a++)for(int b=0;b<4;b++){VA[vid(a,b)]=a;VB[vid(a,b)]=b;}
  for(int a=0;a<6;a++)for(int b=0;b<3;b++){
    bu[k]=vid(a,b);bv[k]=vid(a+1,b);k++;
    bu[k]=vid(a,b);bv[k]=vid(a,b+1);k++;
    bu[k]=vid(a+1,b);bv[k]=vid(a,b+1);k++;
  }
  if(k!=NB)abort();
}
static int peb[NV], out[NV][2], seen[NV];
static int findp(int v){
  seen[v]=1;
  for(int k=0;k<2;k++){
    int w=out[v][k];
    if(w<0||seen[w])continue;
    if(peb[w]>0 || findp(w)){
      peb[w]--; 
      int s=(out[w][0]<0)?0:1; if(out[w][s]>=0)abort();
      out[w][s]=v; out[v][k]=-1; peb[v]++;
      return 1;
    }
  }
  return 0;
}
// returns 1 if 4 pebbles could be gathered on u,v (i.e. edge uv independent of current set)
static int gather(int u,int v){
  while(peb[u]<2){memset(seen,0,sizeof seen);seen[u]=seen[v]=1;if(!findp(u))break;}
  while(peb[v]<2){memset(seen,0,sizeof seen);seen[u]=seen[v]=1;if(!findp(v))break;}
  return peb[u]==2&&peb[v]==2;
}
static int adj[NV][6], nadj[NV];
static int inC[NV];
static int cross(int alo,int ahi,int blo,int bhi,int horiz){
  // path inside C, vertices restricted to box [alo,ahi]x[blo,bhi], from a=alo to a=ahi (horiz) or b=blo to b=bhi
  int q[NV],h=0,t=0,vis[NV];memset(vis,0,sizeof vis);
  for(int v=0;v<NV;v++){
    if(!inC[v])continue;
    if(VA[v]<alo||VA[v]>ahi||VB[v]<blo||VB[v]>bhi)continue;
    if(horiz? VA[v]==alo : VB[v]==blo){vis[v]=1;q[t++]=v;}
  }
  while(h<t){
    int v=q[h++];
    if(horiz? VA[v]==ahi : VB[v]==bhi)return 1;
    for(int i=0;i<nadj[v];i++){
      int w=adj[v][i];
      if(vis[w]||!inC[w])continue;
      if(VA[w]<alo||VA[w]>ahi||VB[w]<blo||VB[w]>bhi)continue;
      vis[w]=1;q[t++]=w;
    }
  }
  return 0;
}
static long nevals=0;
static int event(uint64_t m){
  nevals++;
  for(int v=0;v<NV;v++){peb[v]=2;out[v][0]=out[v][1]=-1;nadj[v]=0;}
  for(int k=0;k<NB;k++) if(m>>k&1){
    int u=bu[k],v=bv[k];
    adj[u][nadj[u]++]=v;adj[v][nadj[v]++]=u;
    if(gather(u,v)){peb[u]--;int s=(out[u][0]<0)?0:1;out[u][s]=v;}
  }
  uint64_t done=0;
  for(int k=0;k<NB;k++){
    if(!(m>>k&1)||(done>>k&1))continue;
    int u=bu[k],v=bv[k];
    memset(inC,0,sizeof inC);inC[u]=inC[v]=1;int sz=2;
    for(int w=0;w<NV;w++){
      if(w==u||w==v||nadj[w]==0)continue;
      if(!gather(w,u)&&!gather(w,v)){inC[w]=1;sz++;}
    }
    for(int j=0;j<NB;j++) if((m>>j&1)&&inC[bu[j]]&&inC[bv[j]])done|=1ULL<<j;
    if(sz<10)continue;
    if(cross(0,3,1,2,1)&&cross(1,2,0,3,0)&&cross(3,6,1,2,1)&&cross(4,5,0,3,0))return 1;
  }
  return 0;
}
static uint64_t good[NB+1][NB+1], bad[NB+1][NB+1];
static long nodes=0;
static const uint64_t ALL=(1ULL<<NB)-1;
static void rec(uint64_t O,uint64_t C){
  nodes++;
  uint64_t U=ALL&~(O|C);
  int o=__builtin_popcountll(O),c=__builtin_popcountll(C);
  if(!event(O|U)){bad[o][c]++;return;}
  uint64_t X=O|U;
  for(int k=NB-1;k>=0;k--) if(U>>k&1){ if(event(X&~(1ULL<<k))) X&=~(1ULL<<k); }
  uint64_t W=X&U;
  uint64_t Oc=O;
  for(int k=0;k<NB;k++) if(W>>k&1){ rec(Oc,C|(1ULL<<k)); Oc|=1ULL<<k; }
  good[__builtin_popcountll(Oc)][c]++;
}
int main(int argc,char**argv){
  setup();
  if(argc>1&&!strcmp(argv[1],"eval")){
    unsigned long long m;
    while(scanf("%llx",&m)==1)printf("%d\n",event(m));
    return 0;
  }
  rec(0,0);
  fprintf(stderr,"nodes %ld evals %ld\n",nodes,nevals);
  for(int o=0;o<=NB;o++)for(int c=0;c<=NB;c++){
    if(good[o][c])printf("G %d %d %llu\n",o,c,(unsigned long long)good[o][c]);
    if(bad[o][c])printf("B %d %d %llu\n",o,c,(unsigned long long)bad[o][c]);
  }
  return 0;
}
