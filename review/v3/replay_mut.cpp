// full replay of the L=4 certificate (stdin = decompressed stream)
#include "geo.hpp"
#include <unistd.h>
static Geo*g; static FILE*in=stdin; static int m,n; static char st[128]; // 0 undecided 1 open 2 closed
static u64 cnt[128][128],nG,nP,nB,peeled; static long sampled; static int every;
static int rd(){int c=getc_unlocked(in);if(c==EOF){puts("EOF!");exit(3);}return c;}
static Ech*ec; static int no,ncl;
static bool rigid(const char*open,const char*W){
  // peel vertices of degree 2 (H rigid if H-v rigid, two neighbours), then full rank on the core
  int deg[256]={0};char in_[256];int nv=0;for(int v=0;v<n;v++){in_[v]=W[v];nv+=W[v];}
  if(nv<3)return false;
  for(int k=0;k<m;k++)if(open[k]&&W[g->E[k][0]]&&W[g->E[k][1]]){deg[g->E[k][0]]++;deg[g->E[k][1]]++;}
  bool ch=true;while(ch&&nv>2){ch=false;for(int v=0;v<n&&nv>2;v++)if(in_[v]){if(deg[v]<2)return false;if(deg[v]==2){in_[v]=0;nv--;peeled++;ch=true;for(auto&q:g->adj[v])if(open[q.second]&&in_[q.first])deg[q.first]--;}}}
  int col[256],c=0;for(int v=0;v<n;v++)if(in_[v])col[v]=c++;
  ec->reset(2*c);u64 r[256];
  for(int k=0;k<m;k++){int u=g->E[k][0],v=g->E[k][1];if(open[k]&&in_[u]&&in_[v]){memset(r,0,16*c);row(*g,u,v,col[u],col[v],r);int a=std::min(col[u],col[v]),b=std::max(col[u],col[v]);ec->add(r,2*a,2*b+1);if(ec->rk==2*c-3)return true;}}
  return ec->rk==2*c-3;}
static void node(){int t=rd();if(t=='P'){nP++;return;}if(t=='B'){nB++;
    if(every&&nB%every==0){char o[128];for(int k=0;k<m;k++)o[k]=st[k]!=2;if(event(*g,o)){puts("BAD LEAF WRONG");exit(9);}}return;}
  if(t!='G'){puts("tag");exit(4);}
  int k=rd();int w[128];if(k>m)exit(5);for(int i=0;i<k;i++){w[i]=rd();if(w[i]>=m||st[w[i]]){puts("dup/decided");exit(6);}st[w[i]]=1;}
  char W[256]={0};for(int i=0;i<(n+7)/8;i++){int b=rd();for(int j=0;j<8;j++)if(b>>j&1){if(8*i+j>=n){puts("mask");exit(6);}W[8*i+j]=1;}}
  char o[128];for(int e=0;e<m;e++)o[e]=st[e]==1;
  // mutation test: delete witness bond number (nG mod k); every node must then be rejected
  {o[w[nG%k]]=0;bool ok=rigid(o,W);for(int s=0;s<2&&ok;s++)for(int h=0;h<2;h++)if(!crossing(*g,o,W,s,h))ok=false;static long acc=0;acc+=ok;
   if(nG+1==300000){printf("mutated nodes 300000, wrongly accepted %ld\n",acc);exit(0);}}
  nG++;cnt[no+k][ncl]++;
  if(every&&nG%every==0){sampled++;if(!event(*g,o)){puts("EVENT FAILS");exit(9);}}  // event recomputed from scratch, ignoring W
  if(nG%2000000==0){fprintf(stderr,"%llu\n",nG);}
  for(int i=0;i<k;i++)st[w[i]]=0;
  for(int i=0;i<k;i++){st[w[i]]=2;ncl++;node();ncl--;st[w[i]]=1;no++;}
  for(int i=0;i<k;i++)st[w[i]]=0;no-=k;}
int main(int c,char**v){int L=atoi(v[1]);every=c>2?atoi(v[2]):0;g=new Geo(L);m=g->m();n=g->n;ec=new Ech(2*n);char h[256];if(!fgets(h,256,in))return 2;printf("header %s",h);
  node();printf("trailing: %s\n",getc(in)==EOF?"none":"YES");
  printf("nodes %llu good %llu bad %llu pruned %llu; from-scratch event samples %ld; mean peeled %.2f\n",nG+nP+nB,nG,nB,nP,sampled,(double)peeled/nG);
  for(int o=0;o<=m;o++)for(int q=0;q<=m;q++)if(cnt[o][q])printf("cnt %d %d %llu\n",o,q,cnt[o][q]);}
