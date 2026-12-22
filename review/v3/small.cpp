// small.cpp brute | exact3 | mc p N | glue L
#include "geo.hpp"
#include <cmath>
static std::map<std::pair<int,int>,long long> good,bad; static long nodes;
static void rec(const Geo&g,std::vector<char>&st,int o,int c){nodes++;std::vector<char>op(g.m());std::vector<char>W(g.n);
  for(int k=0;k<g.m();k++)op[k]=st[k]!=2; if(!event(g,op.data(),W.data())){bad[{o,c}]++;return;}
  // greedy minimal witness set inside the component W (own order: last bond first), then split
  std::vector<char>t(g.m());std::vector<int>c1;for(int k=0;k<g.m();k++){t[k]=st[k]==1;if(!st[k]&&W[g.E[k][0]]&&W[g.E[k][1]]){t[k]=1;c1.push_back(k);}}
  std::vector<int>w;for(int i=(int)c1.size()-1;i>=0;i--){t[c1[i]]=0;if(!event(g,t.data())){t[c1[i]]=1;w.push_back(c1[i]);}}
  if(!event(g,t.data()))abort(); good[{o+(int)w.size(),c}]++;
  for(size_t i=0;i<w.size();i++){st[w[i]]=2;rec(g,st,o+i,c+1);st[w[i]]=1;}
  for(int k:w)st[k]=0;}
static void paths(const Geo&g,int s,int v,u64 used,std::set<u64>&out,long&np){
  int L=g.L,a0=s*L; if(g.B[v]==L){out.insert(used);np++;}
  // all bonds of T inside S, also those not owned; interior visits to bottom/top rows allowed
  static const int D[6][2]={{1,0},{-1,0},{0,1},{0,-1},{1,-1},{-1,1}};
  for(auto&d:D){int a=g.A[v]+d[0],b=g.B[v]+d[1];if(a<a0+1||a>a0+L-1||b<0||b>L)continue;int w=g.id(a,b);if(used>>w&1)continue;paths(g,s,w,used|1ULL<<w,out,np);}}
int main(int c,char**v){std::string t=v[1];
  if(t=="brute"){Geo g(2);std::vector<char>op(g.m());long long N[30]={0},tot=0;for(u64 x=0;x<(1ULL<<g.m());x++){for(int k=0;k<g.m();k++)op[k]=x>>k&1;if(event(g,op.data())){N[__builtin_popcountll(x)]++;tot++;}}
    printf("L=2 configs in event %lld\n",tot);for(int i=0;i<=g.m();i++)if(N[i])printf("full %d %lld\n",i,N[i]);}
  if(t=="exact3"){Geo g(3);std::vector<char>st(g.m(),0);rec(g,st,0,0);long long G=0,B=0;for(auto&x:good)G+=x.second;for(auto&x:bad)B+=x.second;printf("nodes %ld good %lld bad %lld\n",nodes,G,B);
    for(auto&x:good)printf("cnt %d %d %lld\n",x.first.first,x.first.second,x.second);for(auto&x:bad)printf("bad %d %d %lld\n",x.first.first,x.first.second,x.second);}
  if(t=="mc"){Geo g(4);double p=atof(v[2]);long N=atol(v[3]),h=0;std::vector<char>op(g.m());for(long i=0;i<N;i++){for(auto&o:op)o=(rnd()>>11)*0x1p-53<p;h+=event(g,op.data());}double q=(double)h/N;printf("MC L=4 p=%.4f N=%ld pi=%.5f +- %.5f (2se)\n",p,N,q,2*sqrt(q*(1-q)/N));}
  if(t=="glue"){Geo g(atoi(v[2]));long viol=0,tests=0,ctrl=0;for(int s=0;s<2;s++){std::set<u64>U;long np=0;for(int a=s*g.L+1;a<=s*g.L+g.L-1;a++){int w=g.id(a,0);paths(g,s,w,1ULL<<w,U,np);}
      printf("square %d: %ld V-crossings, %zu vertex sets\n",s,np,U.size());
      for(u64 u:U)for(int w=0;w<g.n;w++)if(u>>w&1){tests++;std::vector<char>op(g.m());for(int k=0;k<g.m();k++){bool x=true;for(int q:g.E[k])if(q!=w&&(u>>q&1))x=false;op[k]=x;}
        std::vector<char>all(g.n,1);if(crossing(g,op.data(),all.data(),s,true))ctrl++;
        if(components(g,op.data(),[&](const char*W){return crossing(g,op.data(),W,s,true);}))viol++;}}
    printf("glue L=%d: %ld (vertex set, w) pairs; H-crossing exists without rigidity in %ld; rigid graph with H-crossing meeting P_B only at w: %ld\n",g.L,tests,ctrl,viol);}
}
