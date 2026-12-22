// Third, independent check (review v3).  Geometry straight from the paper's definitions; rigidity by the
// rank of the rigidity matrix modulo 2^61-1 at my own pseudo-random points.  No code taken from code/ or review/v2/.
#pragma once
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <map>
#include <set>
#include <array>
#include <algorithm>
#include <cstring>
typedef uint64_t u64; typedef unsigned __int128 u128;
static const u64 P61=(1ULL<<61)-1;
static inline u64 mul(u64 a,u64 b){u128 t=(u128)a*b;u64 r=(u64)(t&P61)+(u64)(t>>61);if(r>=P61)r-=P61;return r;}
static inline u64 sub(u64 a,u64 b){return a>=b?a-b:a+P61-b;}
static u64 inv(u64 a){u64 r=1,e=P61-2;while(e){if(e&1)r=mul(r,a);a=mul(a,a);e>>=1;}return r;}
static u64 rs=0x9E3779B97F4A7C15ULL^20261222ULL;
static u64 rnd(){rs+=0x9E3779B97F4A7C15ULL;u64 z=rs;z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);}
struct Geo{
  int L,n; std::vector<int>A,B; std::vector<std::array<int,2>>E; std::vector<std::vector<std::pair<int,int>>> adj; std::vector<u64>X,Y;
  int id(int a,int b)const{return a*(L+1)+b;}
  Geo(int L_):L(L_){ // horizontal link: Q=[0,2L]x[0,L]; Own = bonds with base in [0,2L-1]x[0,L-1]
    for(int a=0;a<=2*L;a++)for(int b=0;b<=L;b++){A.push_back(a);B.push_back(b);X.push_back(rnd()%P61);Y.push_back(rnd()%P61);}
    n=A.size();
    for(int a=0;a<2*L;a++)for(int b=0;b<L;b++){E.push_back({id(a,b),id(a+1,b)});E.push_back({id(a,b),id(a,b+1)});E.push_back({id(a+1,b),id(a,b+1)});}
    // self-test: unit Euclidean length, |d|^2 = da^2+da*db+db^2
    std::set<std::pair<int,int>> s;
    for(auto&e:E){int da=A[e[0]]-A[e[1]],db=B[e[0]]-B[e[1]];if(da*da+da*db+db*db!=1)abort();s.insert({std::min(e[0],e[1]),std::max(e[0],e[1])});}
    if((int)s.size()!=6*L*L)abort();
    adj.resize(n);for(int k=0;k<(int)E.size();k++){adj[E[k][0]].push_back({E[k][1],k});adj[E[k][1]].push_back({E[k][0],k});}
  }
  int m()const{return E.size();}
};
// echelon basis; rows are sparse because of the column order (vertex index a*(L+1)+b)
struct Ech{ int nc; std::vector<std::vector<u64>> piv; std::vector<char> has; std::vector<int> hi; int rk=0;
  Ech(int nc_):nc(nc_),piv(nc_,std::vector<u64>(nc_)),has(nc_,0),hi(nc_,0){}
  void reset(int c){nc=c;std::fill(has.begin(),has.end(),0);rk=0;}
  // reduce row v (support in [lo,h]); returns pivot col or -1
  int reduce(u64*v,int lo,int&h){for(int c=lo;c<=h;c++){if(!v[c])continue;if(!has[c])return c;u64 f=v[c];auto&r=piv[c];
      for(int j=c;j<=hi[c];j++)if(r[j])v[j]=sub(v[j],mul(f,r[j]));if(hi[c]>h)h=hi[c];}return -1;}
  bool add(u64*v,int lo,int h){int c=reduce(v,lo,h);if(c<0)return false;u64 i=inv(v[c]);for(int j=0;j<nc;j++)piv[c][j]=(j>=c&&j<=h)?mul(v[j],i):0;hi[c]=h;has[c]=1;rk++;return true;}
};
static inline void row(const Geo&g,int u,int v,int cu,int cv,u64*r){u64 dx=sub(g.X[u],g.X[v]),dy=sub(g.Y[u],g.Y[v]);r[2*cu]=dx;r[2*cu+1]=dy;r[2*cv]=sub(0,dx);r[2*cv+1]=sub(0,dy);}
// crossing by DFS. s=0: S_z, s=1: S_z'
static bool crossing(const Geo&g,const char*open,const char*inW,int s,bool H){
  int L=g.L,a0=s*L; auto ok=[&](int v){return inW[v]&&(H?(g.A[v]>=a0&&g.A[v]<=a0+L&&g.B[v]>=1&&g.B[v]<=L-1):(g.A[v]>=a0+1&&g.A[v]<=a0+L-1));};
  char vis[256]={0};int st[256],sp=0;
  for(int v=0;v<g.n;v++)if(ok(v)&&(H?g.A[v]==a0:g.B[v]==0)){vis[v]=1;st[sp++]=v;}
  while(sp){int v=st[--sp];if(H?g.A[v]==a0+L:g.B[v]==L)return true;for(auto&q:g.adj[v])if(open[q.second]&&!vis[q.first]&&ok(q.first)){vis[q.first]=1;st[sp++]=q.first;}}
  return false;}
// all rigid components of the open graph; calls f(inW) for each, stops when f returns true
template<class F> static bool components(const Geo&g,const char*open,F f){
  static thread_local std::vector<u64> r; int nc=2*g.n; r.assign(nc,0); static Ech*e=nullptr;static int en=0; if(!e||en!=nc){e=new Ech(nc);en=nc;} e->reset(nc);
  auto put=[&](int u,int v,int&lo,int&h){std::fill(r.begin(),r.end(),0);row(g,u,v,u,v,r.data());lo=2*std::min(u,v);h=2*std::max(u,v)+1;};
  int lo,h; for(int k=0;k<g.m();k++)if(open[k]){put(g.E[k][0],g.E[k][1],lo,h);e->add(r.data(),lo,h);}
  std::vector<char> done(g.m(),0),inW(g.n);
  auto closed=[&](int u,int v){put(u,v,lo,h);return e->reduce(r.data(),lo,h)<0;};
  for(int k=0;k<g.m();k++)if(open[k]&&!done[k]){int u=g.E[k][0],v=g.E[k][1];
    for(int w=0;w<g.n;w++)inW[w]=(w==u||w==v)||(closed(u,w)&&closed(v,w));
    for(int j=0;j<g.m();j++)if(open[j]&&inW[g.E[j][0]]&&inW[g.E[j][1]])done[j]=1;
    if(f(inW.data()))return true;}
  return false;}
static bool event(const Geo&g,const char*open,char*Wout=nullptr){
  std::vector<char> all(g.n,1); for(int s=0;s<2;s++)for(int h=0;h<2;h++)if(!crossing(g,open,all.data(),s,h))return false;
  return components(g,open,[&](const char*W){for(int s=0;s<2;s++)for(int h=0;h<2;h++)if(!crossing(g,open,W,s,h))return false;if(Wout)memcpy(Wout,W,g.n);return true;});}
