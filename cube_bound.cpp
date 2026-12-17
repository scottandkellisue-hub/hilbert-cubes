// Enumerate admissible additive cubes, ordered by their positive axes.
// Build: g++ -std=c++17 -O3 -march=native -fopenmp cube_bound.cpp -o cube_bound
// Usage: ./cube_bound MAX_DIAMETER DIMENSION [axis1 axis2 ...]
// An optional complete axis list restricts the search to that single path.
// All user-facing sizes are in original units. Internally, axes are halved.
// Only dimensions 7 and 8 and even diameters from 2 to 120000 are supported.
// See README.md for invariants, reference runs, and the interpretation of counters.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
using W=uint64_t;

const int P[]={3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61};
const int L=17,M=60000;
constexpr W bit(int i){return 1ULL<<i;}
struct residues {
 unsigned char r[L];
};
residues red[M+1];
// Bit r in h indicates a missing residue. A new axis keeps only the
// missing residues whose shift is also missing (reflection does not matter).
inline W step(W h,int p,int r){return h & ((h>>r)|(h<<(p-r)));}
struct Holes {
 W h[L];
 void init(){for(int i=0;i<L;i++)h[i]=bit(P[i])-2;}
 template<int N=17>inline bool add(Holes &b,int x,int at=0)const{
    auto &z=red[x];
    for(int i=at;i<N;i++)if(!(b.h[i]=step(h[i],P[i],z.r[i])))return false;
    return true;
 }
};
int B,dim=8;
int axis[8]={};
constexpr int lutN=7;
constexpr int WN=(M/2+64)/64;
alignas(64) W wheel[lutN][1<<9][WN];
alignas(64) unsigned short lookup[lutN][1<<19];
// A difference r between two holes is usable in either direction.
// The seven tables for primes through 19 store 64 choices per word.
void initialize(){
 for(int x=0;x<=M;x++) for(int i=0;i<L;i++)red[x].r[i]=x%P[i];
 for(int i=0;i<lutN;i++){
  int p=P[i];
  for(int m=0;m<(1<<(p/2));m++){
   for(int x=0;x<WN*64;x++) {
    int r=min(x%p,p-x%p);
    if(!r||((m>>(r-1))&1))wheel[i][m][x>>6]|=bit(x&63);
   }
  }
  for(int h=0;h<(1<<p);h++){
   unsigned k=0;
   for(int r=1;r<=p/2;r++)k|=unsigned(step(h,p,r)!=0)<<(r-1);
   lookup[i][h]=k;
  }
 }
}
struct Stat {
 W n[10]={}, tries[10]={};
 void combine(const Stat &s){ for(int i=0;i<=8;i++)n[i]+=s.n[i],tries[i]+=s.tries[i]; }
 void show()const {
   for(int i=1;i<=8;i++)cerr<<"  "<<i<<": "<<n[i]<<"/"<<tries[i];
   cerr<<"\n";
 }
};
struct Search:Stat{
 int a[9]; Holes cache;
 template<int K> void rec(int sum,const Holes &g){
   int lo=K?a[K-1]+1:1, left=dim-K;
   int hi=(B-sum-left*(left-1)/2)/left;
   if(axis[K]){
     lo=max(lo,axis[K]);hi=min(hi,axis[K]);
   }
   if(lo>hi)return;
   // The fifth axis needs primes only through 31. Reconstruct the other
   // masks directly from the 4-axis prefix when adding axis six.
   if constexpr(K==4) cache=g;
   Holes f;
   if constexpr(K<=5){
     const W* t[lutN];
     constexpr int l=(K<=2?3:K==3?5:7);
     for(int i=0;i<l;i++)t[i]=wheel[i][lookup[i][g.h[i]]];
     for(int w=lo>>6;w<=(hi>>6);w++){
       W bits=t[0][w]&t[1][w]&t[2][w];
       if constexpr(l>=5)bits &=t[3][w]&t[4][w];
       if constexpr(l>=7)bits &=t[5][w]&t[6][w];
       if(w==(lo>>6))bits&=~0ULL<<(lo&63);
       if(w==(hi>>6))bits&=~0ULL>>(63-(hi&63));
       while(bits){
         int x=64*w+__builtin_ctzll(bits);bits&=bits-1;tries[K+1]++;
         if constexpr(K==5){
          if(!g.add<10>(f,x,l))continue;
          bool ok=true;
          for(int i=10;i<L;i++) if(!(f.h[i]=step(step(cache.h[i],P[i],red[a[4]].r[i]),P[i],red[x].r[i]))){ok=false;break;}
          if(!ok)continue;
         }
         else if constexpr(K==4){if(!g.add<10>(f,x,l))continue;}
         
         if constexpr(K==4 || K==5) g.add<7>(f,x);
         else g.add<L>(f,x);
         a[K]=x;n[K+1]++;
         rec<K+1>(sum+x,f);
       }
     }
   }else{
     // One hole modulo p forces every future axis to be divisible by p.
     // The stride is small enough to multiply safely (stop when it exceeds hi).
     int stride=1;
     for(int i=0;i<L;i++)if(__builtin_popcountll(g.h[i])==1){
        stride*=P[i];if(stride>hi)return;
     }
     // With short stride a bit mask may be faster. Both branches
     // still enforce every prime through 61 before descending.
     if constexpr(K==6){
       if(stride<=30 && dim==8 && hi-lo>64){
        const W* t[lutN];
        for(int i=0;i<7;i++)t[i]=wheel[i][lookup[i][g.h[i]]];
        for(int w=lo>>6;w<=(hi>>6);w++){
          W bits=t[0][w]&t[1][w]&t[2][w]&t[3][w]&t[4][w]&t[5][w]&t[6][w];
          if(w==(lo>>6))bits&=~0ULL<<(lo&63);
          if(w==(hi>>6))bits&=~0ULL>>(63-(hi&63));
          while(bits){
            int x=64*w+__builtin_ctzll(bits);bits&=bits-1;tries[K+1]++;
            if(!g.add<L>(f,x,7))continue;
            g.add<7>(f,x);a[K]=x;n[K+1]++;rec<K+1>(sum+x,f);
          }
        }
        return;
       }
     }
     for(int x=(lo+stride-1)/stride*stride; x<=hi;x+=stride){
       tries[K+1]++;
       if(!g.add(f,x))continue;
       a[K]=x;
       if(K+1==dim){
        if(!check(K+1))continue;
        n[K+1]++;
        #pragma omp critical
        {cout<<2*(sum+x)<<" :";for(int j=0;j<=K;j++)cout<<" "<<2*a[j];cout<<endl;}
       }
       else if constexpr(K<7){n[K+1]++;rec<K+1>(sum+x,f);}
     }
   }
 }
 // Full leaves: compute the exact integer subset sums and test all larger primes.
 bool check(int n)const{
   int q[256]={0};
   for(int i=0;i<n;i++)for(int j=0;j<1<<i;j++)q[j+(1<<i)]=q[j]+a[i];
   sort(q,q+(1<<n));if(adjacent_find(q,q+(1<<n))!=q+(1<<n))return false;
   for(int p=67;p<1<<n;p+=2){
      bool prime=true;
      for(int k=3;k*k<=p;k+=2)if(!(p%k)){prime=false;break;}
      if(!prime)continue;
      bool r[256]={};int count=0;
      for(int i=0;i<1<<n;i++)if(!r[q[i]%p])r[q[i]%p]=true,++count;
      if(count==p)return false;
   }
   return true;
 }
 void start(int x,int y){
  Holes g,b;g.init(); if(!g.add(b,x)||!b.add(g,y))return;
  if(!g.h[0]||!g.h[1])return;
  
  a[0]=x;a[1]=y;n[2]++;
  rec<2>(x+y,g);
 }
};
int main(int argc,char **argv){
 if(argc<3){cerr<<"Expected MAX_DIAMETER DIMENSION [complete even axis list]\n";return 2;}
 B=stoi(argv[1])/2;dim=stoi(argv[2]);
 if(B<=0||B>M||2*B!=stoi(argv[1])||(dim!=7&&dim!=8)||(argc!=3&&argc!=3+dim))return 2;
 if(argc!=3)for(int i=0;i<dim;i++){
    axis[i]=stoi(argv[i+3])/2;
    if(axis[i]<=0||axis[i]>B||2*axis[i]!=stoi(argv[i+3])||(i&&axis[i]<=axis[i-1]))return 2;
 }
 initialize();
 vector<pair<int,int>> starts;
 for(int x=1;x*dim<=B;x++)for(int y=x+1;x+(dim-1)*y<=B;y++)if((!axis[0]||(axis[0]==x&&axis[1]==y))&&(x%3==0||y%3==0))starts.emplace_back(x,y);
 shuffle(starts.begin(),starts.end(),mt19937(13));
 long long jobs=starts.size();
 if(axis[0])cerr<<"Single path verification.\n";
 cerr<<"jobs "<<jobs<<" / "<<starts.size()<<" at bound "<<B*2<<" dim "<<dim<<" threads "<<omp_get_max_threads()<<"\n";
 double t=omp_get_wtime();
 Stat stats;atomic<long long> pos(0);
 #pragma omp parallel
 {
  Search w;
  #pragma omp for schedule(dynamic,1)
  for(long long i=0;i<jobs;i++){
    auto [x,y]=starts[i];
    w.start(x,y);
    long long n=++pos;
    if(n%max(1LL,jobs/20)==0){
      #pragma omp critical
      {double sec=omp_get_wtime()-t;cerr<<n<<" done "<<sec<<"s. Expected "<<sec*starts.size()/n<<"s total.\n";}
    }
  }
  #pragma omp critical
  stats.combine(w);
 }
 stats.show();cerr<<"Time "<<omp_get_wtime()-t<<" seconds\n";
}
