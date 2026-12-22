// L=3: exhaustive comparison on random subcubes: brute force event (my rank predicate) vs the L=3 cylinder list (cyl_B3.txt)
#include "geo.hpp"
#include <string>
#include <fstream>
#include <iostream>
#include <sstream>
int main(int c,char**v){Geo g(3);std::vector<std::pair<u64,u64>>cy;std::ifstream f(v[1]);std::string l;
 while(std::getline(f,l)){std::istringstream s(l);std::string a,b;s>>a>>b;cy.push_back({strtoull(a.substr(48).c_str(),0,16),strtoull(b.substr(48).c_str(),0,16)});}
 int K=atoi(v[2]),R=atoi(v[3]);printf("cylinders %zu\n",cy.size());long long all=0,allc=0;int bad=0;
 for(int r=0;r<R;r++){std::vector<int>p(54);for(int i=0;i<54;i++)p[i]=i;for(int i=53;i>0;i--)std::swap(p[i],p[rnd()%(i+1)]);
  u64 fr=0,O=0;for(int i=0;i<K;i++)fr|=1ULL<<p[i];int nc=rnd()%3;for(int i=K;i<54;i++)if(i>=K+nc)O|=1ULL<<p[i];
  long long b=0,q=0;for(u64 x=0;x<(1ULL<<K);x++){u64 S=O;for(int i=0;i<K;i++)if(x>>i&1)S|=1ULL<<p[i];char op[64];for(int e=0;e<54;e++)op[e]=S>>e&1;b+=event(g,op);}
  u64 Cl=((1ULL<<54)-1)&~O&~fr;for(auto&y:cy){if(y.first&Cl||y.second&O)continue;q+=1LL<<(K-__builtin_popcountll((y.first|y.second)&fr));}
  if(b!=q){bad++;printf("MISMATCH %lld %lld\n",b,q);}all+=b;allc+=q;}
 printf("K=%d subcubes %d: brute %lld, cylinders %lld, of %lld; mismatches %d\n",K,R,all,allc,(long long)R<<K,bad);}
