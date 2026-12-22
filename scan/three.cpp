// Degree-n three-copy transform. Real, site-averaged permutation moments.
// Factored transformations on homogeneous polynomials; integer constants.
#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <array>
#include <algorithm>
#include <map>
#include <cmath>
#include <cassert>
#include <cstdint>
#include <tuple>
#include <cstdlib>
#include <gmpxx.h>
using namespace std;
using Z=mpz_class;
using I=__int128_t;
using T=array<int,6>;
using W=array<int,3>;
int n,q,maxpt,diag;
I C[75][75];
I ipow(int x,int a){I z=1;while(a--)z*=x;return z;}
int parity(int a){return (a&1)?-1:1;}
long long key(const T&h){long long z=0;for(int u:h)z=(z<<7)+u;return z;}
T canonical(T h){
 sort(h.begin(),h.begin()+3);sort(h.begin()+3,h.end());
 int s=h[0]+h[1]+h[2];
 if(2*s>n||(2*s==n&&lexicographical_compare(h.begin()+3,h.end(),h.begin(),h.begin()+3)))
    for(int t=0;t<3;t++)swap(h[t],h[t+3]);
 return h;
}
int known(const T&h){
 int k=n-h[2]-h[5],r=h[0]+h[1]+h[5];
 return k<=n/2?k+min(r,n-r):-1;
}
struct Phase{
 I u=0,v=0;
 void add(const Phase &a,int p){
    switch((p%3+3)%3){
       case 0:u+=a.u;v+=a.v;break;
       case 1:u-=a.v;v+=a.u-a.v;break;
       case 2:u+=a.v-a.u;v-=a.u;break;
    }
 }
};
map<W,vector<pair<W,I>>> dft;
const vector<pair<W,I>>& trip(W t){
 if(dft.count(t))return dft.at(t);
 auto &result=dft[t];
 if((t[1]-t[2])%3)return result;
 map<W,Phase> p; p[W{}].u=1;
 for(int k=0;k<3;k++)for(int s=0;s<t[k];s++){
    map<W,Phase> b;
    for(const auto&m:p)for(int j=0;j<3;j++){
      W h=m.first;h[j]++;b[h].add(m.second,k*j);
    }
    p.swap(b);
 }
 map<W,Phase> f;
 for(auto&m:p){W w=m.first;sort(w.begin(),w.end());f[w].add(m.second,0);}
 for(auto &m:f){assert(m.second.v==0);if(m.second.u)result.push_back({m.first,m.second.u});}
 return result;
}
struct Item{int i;I c;};
struct Layer{
 int mode=0,l=0,r=0,a=1,b=1,c=1,d=-1;
 map<long long,int> ids;
 vector<T> heads;
 vector<int> offsets;
 vector<Item> entries;
 // mode 0 = free / fixed; 1=pair; 2,3=triple; 4=Schur
 int add(T h){
    if(mode==0)h=canonical(h);
    auto x=ids.emplace(key(h),(int)heads.size());
    if(x.second)heads.push_back(h);
    return x.first->second;
 }
 void link(Layer&prev){
  int large=0;
  for(auto h:heads){
    offsets.push_back(entries.size());
    if(mode==1){
      int u=h[l],v=h[r],m=u+v;
      for(int y=0;y<=m;y++){
         I val=0;
         for(int j=max(0,y-v);j<=min(y,u);j++)
          val+=C[u][j]*C[v][y-j]*ipow(a,u-j)*ipow(b,j)*ipow(c,v-y+j)*ipow(d,y-j);
         if(!val)continue;
         T t=h;t[l]=m-y;t[r]=y;
         entries.push_back({prev.add(t),val});
      }
    }else if(mode==2||mode==3){
      int i=3*(mode-2);
      for(auto &w:trip(W{h[i],h[i+1],h[i+2]})){
          auto t=h;copy(w.first.begin(),w.first.end(),t.begin()+i);
          entries.push_back({prev.add(t),w.second});
      }
    }else{
      int a=h[0],b=h[1],c=h[2],m=h[3],i=h[4],j=h[5];
      map<int,I> row;
      for(int t=0;t<=m;t++){
        int sy=t==j?1:(mode==4&&m-t==j?parity(b+c):0);
        if(!sy)continue;
        // v_i^T M^otimes m v_j / [binom(m,i)*binom(m,j)] 
        // Here keep the full binomial weights. Reflection for ordinary.
        for(int z=max(0,i+t-m);z<=min(i,t);z++)for(int e=0;e<=c;e++){
          T w{a,m-i-t+z+c-e,z+c-e,b,t-z+e,i-z+e};
          I coef=C[m][t]*C[m-t][i-z]*C[t][z]*C[c][e]*sy*parity(e);
          if(mode==4&&i*2<m)coef*=2;
          row[prev.add(w)]+=coef;
        }
      }
      for(auto &x:row)if(x.second)entries.push_back({x.first,x.second});
    }
    large=max(large,(int)entries.size()-offsets.back());
  }
  offsets.push_back(entries.size());
  cerr<<mode<<" "<<heads.size()<<" nnz "<<entries.size()<<" max "<<large<<"\n";
 }
};
Layer pairmap(int l,int r,int a=1,int b=1,int c=1,int d=-1){
 Layer v;v.mode=1;v.l=l;v.r=r;v.a=a;v.b=b;v.c=c;v.d=d;return v;
}
struct Plan{
 vector<Layer> ops;
 vector<int> refs;
 int nc;
 Plan(bool pt,const map<long long,int>&cols,int p){
  nc=p;ops.push_back({});
  if(pt){
   // e0,e1,e2,o0,o1,o2 -> X,A,C,Y,D,B (see below)
   ops.push_back(pairmap(1,2));ops.push_back(pairmap(4,5));
   ops.push_back(pairmap(0,3));
   ops.push_back(pairmap(1,4,1,1,-1,1));  // A,D
   ops.push_back(pairmap(2,5,1,1,-1,1));  // C,B
   ops.push_back(pairmap(0,1,q+1,-1,0,1));
   ops.push_back(pairmap(3,4,q-1,-1,0,1));
   // Reorder C and D and then B,C for common Schur layout
   ops.push_back(pairmap(2,4,0,1,1,0)); // X A D Y C B
   ops.push_back(pairmap(4,5,0,1,1,0));
  }else{
   ops.push_back(Layer{2});ops.push_back(Layer{3});ops.push_back(pairmap(0,3));
  }
  ops.push_back(Layer{pt?5:4});
  for(int m=0;m<=n;m++)for(int c=0;c<=(n-m)/2;c++)for(int b=0;b<=n-m-2*c;b++){
   int a=n-m-2*c-b;
   if(pt&&a+b>maxpt)continue;
   if(!pt&&a>maxpt)continue;
   vector<int> J;
   for(int i=0;i<=m;i++){
      if(pt?((i+b+c)%2==0):(2*i<=m&&(m-2*i)%3==0&&(2*i<m||(b+c)%2==0)))J.push_back(i);
   }
   for(int i:J)for(int j:J)if(j<=i&&(!diag||i==j))ops.back().add(T{a,b,c,m,i,j});
  }
  for(int k=ops.size()-1;k>0;k--){
    ops[k].link(ops[k-1]);ops[k].ids.clear();
  }
  for(auto h:ops[0].heads){
     int e=known(h);
     refs.push_back(e<0?cols.at(key(h)):-e-1);
  }
  cerr<<"raw "<<refs.size()<<" cols "<<nc<<endl;
 }
 vector<Z> base(const vector<Z>& trial){
   vector<Z> v;
   for(int t:refs){Z z=0;if(t<0){z=1;for(int k=0;k<n+t+1;k++)z*=q;}if(trial.size()){if(t>=0)z=trial[t+1];else z*=trial[0];}v.push_back(z);}
   for(size_t h=1;h<ops.size();h++){
    auto &S=ops[h];vector<Z> w(S.heads.size());
    for(size_t i=0;i<w.size();i++)for(int j=S.offsets[i];j<S.offsets[i+1];j++){
      auto t=S.entries[j];if(v[t.i]!=0)if(t.c>=INT64_MIN&&t.c<=INT64_MAX)w[i]+=v[t.i]*(long)t.c;else {I u=t.c<0?-t.c:t.c;Z b=((Z((unsigned long)(u>>64))<<64)+(unsigned long)u); if(t.c<0)b=-b;w[i]+=v[t.i]*b;}
    }
    swap(v,w);
   }
   return v;
 }
 template<class F>
 void eval(int start,int len,double* out){
   vector<F> v(refs.size()*len);
   for(size_t i=0;i<refs.size();i++)if(refs[i]>=start&&refs[i]<start+len)
       v[i*len+refs[i]-start]=1;
   vector<int> nonzero(refs.size(),1);
   for(size_t h=1;h<ops.size();h++){
    auto &S=ops[h];vector<F> w(S.heads.size()*len);
    vector<int> active(S.heads.size(),0);
    for(size_t i=0;i<active.size();i++){
       F* dest=w.data()+i*len;
       for(int j=S.offsets[i];j<S.offsets[i+1];j++){
         auto t=S.entries[j];
         if(!nonzero[t.i])continue;
         F f=(F)t.c;
         const F* src=v.data()+t.i*len;
         for(int z=0;z<len;z++)dest[z]+=src[z]*f;
       }
       for(int j=0;j<len;j++)if(dest[j]!=0){active[i]=1;break;}
    }
    swap(v,w);swap(active,nonzero);
   }
   for(size_t i=0;i<v.size()/len;i++)for(int j=0;j<len;j++)out[i*(nc+1)+start+j+1]=(double)v[i*len+j];
 }
};
int main(int argc,char**argv){
 assert(argc>=6);
 n=atoi(argv[1]);q=atoi(argv[2]);maxpt=atoi(argv[3]);diag=atoi(argv[4]);
 string prefix=argv[5];int chunk=argc>6?atoi(argv[6]):64;
 assert(n<=60&&n>0&&q>=3);
 for(int i=0;i<=n;i++){C[i][0]=1;for(int j=1;j<=i;j++)C[i][j]=C[i-1][j]+C[i-1][j-1];}
 map<long long,int> cols;
 for(int k=0;k<=n/2;k++)for(int i=0;3*i<=k;i++)for(int j=i;j<=(k-i)/2;j++)
 for(int u=0;3*u<=n-k;u++)for(int v=u;v<=(n-k-u)/2;v++){
   T h{i,j,k-i-j,u,v,n-k-u-v};
   if(h==canonical(h)&&known(h)<0){int t=cols.size();cols.emplace(key(h),t);}
 }
 vector<Z> trial;
 if(argc>7){
    ifstream f(argv[7]);Z a;
    while(f>>a)trial.push_back(a);
    assert(trial.size()==1+cols.size()&&trial[0]>0);
 }
 ofstream mat(prefix+".bin",ios::binary),ids(prefix+".rows");
 for(int pt=0;pt<=1;pt++){
   Plan p(pt,cols,cols.size());auto &tags=p.ops.back().heads;
   auto exact=p.base(trial);
   if(trial.size()){
      for(size_t k=0;k<tags.size();k++){
         ids<<pt;for(int z:tags[k])ids<<" "<<z;ids<<" "<<exact[k]<<"\n";
      }
      continue;
   }
   vector<double> out((cols.size()+1)*tags.size());
   for(size_t k=0;k<tags.size();k++){
       ids<<pt;for(int h:tags[k])ids<<" "<<h;ids<<" "<<exact[k]<<"\n";
       out[k*(cols.size()+1)]=exact[k].get_d();
   }
   for(int off=0;off<(int)cols.size();off+=chunk){
      if(n<=19)p.eval<I>(off,min(chunk,int(cols.size())-off),out.data());
      else p.eval<double>(off,min(chunk,int(cols.size())-off),out.data());
   }
   mat.write((char*)out.data(),out.size()*sizeof(double));assert(mat);
   cerr<<"completed "<<pt<<" n="<<n<<" in "<<clock()/double(CLOCKS_PER_SEC)<<" CPU seconds\n";
 }
}
