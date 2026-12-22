// Reviewer's independent check of the L=4 certificate stream (CERT3). Own geometry, own pebble game.
// Reads the decompressed stream on stdin.  usage: chk4 vconv econv [maxgood]
// Index conventions are not read from the prover's code: they are found by trying all 48 (see probe.sh).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define L 4
#define NA (2*L+1)
#define NBR (L+1)
#define NV (NA*NBR)
#define M (3*2*L*L)
typedef unsigned __int128 u128;
static int vconv, econv;
static int VA[NV], VB[NV], bu[M], bv[M];
static int vid(int a,int b){return vconv? a*NBR+b : b*NA+a;}
static const int perm[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
static void setup(void){
  for(int a=0;a<NA;a++)for(int b=0;b<NBR;b++){VA[vid(a,b)]=a;VB[vid(a,b)]=b;}
  int cellmajor=econv/12, corder=(econv/6)%2; const int*pm=perm[econv%6];
  int ncell=2*L*L;
  for(int a=0;a<2*L;a++)for(int b=0;b<L;b++){
    int cell= corder? a*L+b : b*2*L+a;
    for(int t=0;t<3;t++){
      int slot=pm[t];
      int k= cellmajor? cell*3+slot : slot*ncell+cell;
      if(t==0){bu[k]=vid(a,b);bv[k]=vid(a+1,b);}
      if(t==1){bu[k]=vid(a,b);bv[k]=vid(a,b+1);}
      if(t==2){bu[k]=vid(a+1,b);bv[k]=vid(a,b+1);}
    }
  }
}
static int peb[NV], out[NV][2], seen[NV];
static int findp(int v){
  seen[v]=1;
  for(int k=0;k<2;k++){
    int w=out[v][k];
    if(w<0||seen[w])continue;
    if(peb[w]>0||findp(w)){
      peb[w]--; int s=(out[w][0]<0)?0:1; if(out[w][s]>=0)abort();
      out[w][s]=v; out[v][k]=-1; peb[v]++; return 1;
    }
  }
  return 0;
}
static int gather(int u,int v){
  while(peb[u]<2){memset(seen,0,sizeof seen);seen[u]=seen[v]=1;if(!findp(u))break;}
  while(peb[v]<2){memset(seen,0,sizeof seen);seen[u]=seen[v]=1;if(!findp(v))break;}
  return peb[u]==2&&peb[v]==2;
}
static int adj[NV][6], nadj[NV], inM[NV];
static int cross(int alo,int ahi,int blo,int bhi,int horiz){
  int q[NV],h=0,t=0,vis[NV];memset(vis,0,sizeof vis);
  for(int v=0;v<NV;v++){
    if(!inM[v]||VA[v]<alo||VA[v]>ahi||VB[v]<blo||VB[v]>bhi)continue;
    if(horiz?VA[v]==alo:VB[v]==blo){vis[v]=1;q[t++]=v;}
  }
  while(h<t){
    int v=q[h++];
    if(horiz?VA[v]==ahi:VB[v]==bhi)return 1;
    for(int i=0;i<nadj[v];i++){int w=adj[v][i];
      if(vis[w]||VA[w]<alo||VA[w]>ahi||VB[w]<blo||VB[w]>bhi)continue;
      vis[w]=1;q[t++]=w;}
  }
  return 0;
}
// X = open bonds; mask = claimed vertex set. returns 0 if OK else failure code
static int verify(u128 X,const unsigned char*mask){
  int nm=0;
  for(int v=0;v<NV;v++){inM[v]=(mask[v>>3]>>(v&7))&1;nm+=inM[v];peb[v]=2;out[v][0]=out[v][1]=-1;nadj[v]=0;}
  if(nm<3)return 1;
  int indep=0;
  for(int k=0;k<M;k++) if((X>>k)&1){
    int u=bu[k],v=bv[k];
    if(!inM[u]||!inM[v])continue;
    adj[u][nadj[u]++]=v;adj[v][nadj[v]++]=u;
    if(gather(u,v)){peb[u]--;int s=(out[u][0]<0)?0:1;out[u][s]=v;indep++;}
  }
  for(int v=0;v<NV;v++)if(inM[v]&&nadj[v]==0)return 2;
  if(indep!=2*nm-3)return 3;
  if(!cross(0,L,1,L-1,1))return 4;
  if(!cross(1,L-1,0,L,0))return 5;
  if(!cross(L,2*L,1,L-1,1))return 6;
  if(!cross(L+1,2*L-1,0,L,0))return 7;
  return 0;
}
static uint64_t cnt[M+1][M+1], nP,nB,nG,nodes, fail[8], maxgood=~0ULL;
static int rd(void){int c=getchar();if(c==EOF){fprintf(stderr,"UNEXPECTED EOF nodes=%llu\n",(unsigned long long)nodes);exit(3);}return c;}
static int pop(u128 x){return __builtin_popcountll((uint64_t)x)+__builtin_popcountll((uint64_t)(x>>64));}
static void replay(u128 O,u128 C){
  nodes++;
  int t=rd();
  if(t=='P'){nP++;return;}
  if(t=='B'){nB++;return;}
  if(t!='G'){fprintf(stderr,"BAD TAG %d at node %llu\n",t,(unsigned long long)nodes);exit(4);}
  int k=rd(); unsigned char w[M],mask[(NV+7)/8];
  u128 W=0;
  for(int i=0;i<k;i++){
    w[i]=rd();
    if(w[i]>=M){fprintf(stderr,"edge index out of range\n");exit(5);}
    u128 bit=(u128)1<<w[i];
    if((O|C|W)&bit){fprintf(stderr,"witness edge already decided/duplicate at node %llu\n",(unsigned long long)nodes);exit(6);}
    W|=bit;
  }
  for(int i=0;i<(NV+7)/8;i++)mask[i]=rd();
  int r=verify(k? ((O|W)&~((u128)1<<w[nodes%k])) : (O|W),mask);
  if(r){fail[r]++;}
  nG++; cnt[pop(O|W)][pop(C)]++;
  if(nG>=maxgood){printf("probe vconv %d econv %d good %llu fails %llu\n",vconv,econv,(unsigned long long)nG,
     (unsigned long long)(fail[1]+fail[2]+fail[3]+fail[4]+fail[5]+fail[6]+fail[7]));exit(0);}
  u128 Oc=O;
  for(int i=0;i<k;i++){u128 bit=(u128)1<<w[i]; replay(Oc,C|bit); Oc|=bit;}
}
int main(int argc,char**argv){
  vconv=atoi(argv[1]);econv=atoi(argv[2]); if(argc>3)maxgood=strtoull(argv[3],0,10);
  setup();
  char hdr[256]; if(!fgets(hdr,sizeof hdr,stdin))return 2;
  printf("header: %s",hdr);
  replay(0,0);
  int extra=getchar();
  printf("stream ended cleanly: %s\n",extra==EOF?"yes":"NO (trailing bytes)");
  printf("nodes %llu good %llu bad %llu pruned %llu\n",(unsigned long long)nodes,(unsigned long long)nG,(unsigned long long)nB,(unsigned long long)nP);
  uint64_t tf=0;for(int i=1;i<8;i++){tf+=fail[i];printf("fail[%d] %llu\n",i,(unsigned long long)fail[i]);}
  printf("good cylinders failing verification: %llu\n",(unsigned long long)tf);
  for(int o=0;o<=M;o++)for(int c=0;c<=M;c++)if(cnt[o][c])printf("cnt %d %d %llu\n",o,c,(unsigned long long)cnt[o][c]);
  return 0;
}
