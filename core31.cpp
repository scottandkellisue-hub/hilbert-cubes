// Enumerate an (n-1)-element core at scale 6, then insert a final even axis.
// Usage: core DIM EVEN_LIMIT PRIME_CUTOFF STEM [SHARD SHARDS]
// 3<=DIM<=8, 0<EVEN_LIMIT<=120000, PRIME_CUTOFF in {5,7,11,...,43}.
// Shards are zero-based and are disjoint. Write STEM.axes and STEM.counts.
// Build: g++ -O3 -march=native -std=c++17 -fopenmp core.cpp -o core
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
#include <omp.h>
using std::array;
using std::vector;
using Word=uint64_t;
using AxisSet=array<int,8>;
constexpr int Q[]={5,7,11,13,17,19,23,29,31,37,41,43};
constexpr int SMALL=6,NP=12;
constexpr Word one(int i){return Word(1)<<i;}
constexpr Word all(int q){return one(q)-1;}
inline int lowbit(Word v){return __builtin_ctzll(v);}
inline int pop(Word v){return __builtin_popcountll(v);}
int dimension,depth,half,capacity,cut,words;
constexpr int nprimes=9;
int blocks=1,shard=0;
struct Residues{ uint8_t mod[NP]; };
vector<Residues> remainder_at;

// A symmetric set of signed sums is encoded by its represented ABSOLUTE
// residues in {0,...,(p-1)/2}. Table construction uses scalar arithmetic.
struct Row{
    uint16_t child[19]{};
    int start=0;
};
struct Automaton{
    vector<Row> tbl;
    vector<Word> filter;
    void prepare(int p){
        const int size=1<<(1+p/2);
        tbl.resize(size);
        filter.assign(size_t(size)*words,0);
        for(int a=0;a<size;++a){
            Row &r=tbl[a];
            r.start=a*words;
            for(int t=0;t<p;++t){
                unsigned next=0;
                for(int c=0;c<=p/2;++c)if(a>>c&1){
                    int x=(c+t)%p, y=(c-t+p)%p;
                    next |= 1u<<std::min(x,p-x);
                    next |= 1u<<std::min(y,p-y);
                }
                // Child zero denotes failure, as a signed sum set is nonempty.
                r.child[t]=next+1==unsigned(size)?0:next;
            }
            for(int t=1;t<=capacity;++t)if(r.child[t%p])
                filter[r.start+t/64] |= one(t%64);
        }
    }
};
Automaton machine[SMALL];

struct State{
    uint16_t id[SMALL];
    Word sign[NP-SMALL];
    void initialize(){
        for(auto& i:id)i=1;
        for(auto& s:sign)s=1;
    }
    // Direct signed sum calculation for larger odd moduli.
    template<int I> inline bool extend(State& dest,const Residues& rem)const{
        constexpr int p=Q[I];
        const Word mask=sign[I-SMALL];
        const int a=rem.mod[I], b=p-a;
        Word u=(mask<<a)|(mask>>b)|(mask<<b)|(mask>>a);
        dest.sign[I-SMALL]=u&all(p);
        return (u&all(p))!=all(p);
    }
    template<int K> inline bool take(int x,State& dest)const{
        const auto& rem=remainder_at[x];
        if(nprimes>6&&!extend<6>(dest,rem))return false;
        if(nprimes>7&&!extend<7>(dest,rem))return false;
        if(nprimes>8&&!extend<8>(dest,rem))return false;
        if(nprimes>9&&!extend<9>(dest,rem))return false;
        if(nprimes>10&&!extend<10>(dest,rem))return false;
        if(nprimes>11&&!extend<11>(dest,rem))return false;
        if constexpr(K!=7) {
            for(int i=0;i<SMALL;++i){
                uint16_t t=machine[i].tbl[id[i]].child[rem.mod[i]];
                if constexpr(K<=2){if(!t)return false;}
                dest.id[i]=t;
            }
        }
        return true;
    }
    const Word* allowed(int j)const{
        auto &m=machine[j];
        return m.filter.data()+m.tbl[id[j]].start;
    }
};

// All terminal decisions are recomputed in the original positive-sum model.
// They do not use the signed residue tables. All bit shifts have exponent <64.
struct Totals{
    Word nodes[8]{};
    Word proper=0,attempts=0,viable=0,solutions=0;
    void add(const Totals& other){
        for(int i=0;i<8;i++)nodes[i]+=other.nodes[i];
        proper+=other.proper;attempts+=other.attempts;viable+=other.viable;solutions+=other.solutions;
    }
    void print(std::ostream& s)const{
        for(int i=2;i<=depth;i++)s<<" "<<nodes[i];
        s<<" "<<proper<<" "<<attempts<<" "<<viable<<" "<<solutions<<"\n";
    }
};
struct Search{
    Totals tally;
    vector<AxisSet> output;
    AxisSet core{};
    int stamp=0;
    vector<int> mark;
    Search():mark(half+1,0){}
    int fresh(){
        if(stamp==2000000000){
            std::fill(mark.begin(),mark.end(),0);stamp=0;
        }
        return ++stamp;
    }
    void finish(int sum){
        // Units here are half the diameter. Thus core b_i becomes 3*b_i.
        int s[128]={0}, g=fresh();
        mark[0]=g;
        for(int i=0;i<depth;++i){
            int h=1<<i;
            for(int k=0;k<h;k++){
                int a=s[k]+3*core[i];
                if(mark[a]==g)return;
                mark[a]=g;s[k+h]=a;
            }
        }
        ++tally.proper;
        const int maximum=half-3*sum;
        Word missed[NP];int step=1;
        for(int i=0;i<nprimes;i++){
            int q=Q[i];Word used=0;
            for(int k=0;k<(1<<depth);k++)used|=one(s[k]%q);
            Word f=all(q)^used;
            if(!f)std::abort();
            missed[i]=f;
            if((f&(f-1))==0){
                if(step>maximum/q)return;
                step*=q;
            }
        }
        // The possible residues of the inserted axis are the differences of
        // two omissions. Build these sets by literal pairwise subtraction.
        Word diff[NP];
        for(int i=0;i<nprimes;i++){
            const int q=Q[i];Word f=missed[i];
            if(2*pop(f)>q){diff[i]=all(q);continue;}
            Word u=0;
            for(Word a=f;a;a&=a-1)for(Word b=f;b;b&=b-1)
                u|=one((lowbit(a)-lowbit(b)+q)%q);
            diff[i]=u;
        }
        for(int e=step;e<=maximum;e+=step){
            if(e%3==0 && e<=3*core[depth-1])continue;
            ++tally.attempts;
            bool ok=true;
            for(int i=0;i<nprimes;++i)if(!(diff[i]&one(e%Q[i]))){ok=false;break;}
            if(!ok)continue;
            ++tally.viable;
            // Core sums and translated sums are individually distinct.
            for(int k=0;k<(1<<depth);++k)if(mark[s[k]+e]==g){ok=false;break;}
            if(!ok)continue;
            ++tally.solutions;
            AxisSet a{};
            for(int i=0;i<depth;i++)a[i]=6*core[i];
            a[depth]=2*e;
            std::sort(a.begin(),a.end());
            output.push_back(a);
        }
    }
    template<int K> void enumerate(int sum,const State& prev){
        // K core entries have already been chosen; all are strictly increasing.
        const int remain=depth-K, low=core[K-1]+1;
        const int budget=capacity-sum-remain*(remain-1)/2;
        if(budget<remain*low)return;
        const int high=budget/remain;
        State child{};
        // Every complete signed residue set stays complete. The compiled
        // tables sieve entire ranges of possible next axes at once.
        const Word *a=prev.allowed(0),*b=prev.allowed(1),*c=prev.allowed(2),
                   *d=prev.allowed(3),*e=prev.allowed(4),*f=prev.allowed(5);
        for(int w=low/64;w<=high/64;++w){
            Word avail=a[w];
            if(nprimes>1)avail&=b[w];
            if constexpr(K>=3){
                if(nprimes>2)avail&=c[w];
                if(nprimes>3)avail&=d[w];
            }
            if constexpr(K>=4){
                if(nprimes>4)avail&=e[w];
                if(nprimes>5)avail&=f[w];
            }
            if(w==low/64)avail &= UINT64_MAX<<(low%64);
            if(w==high/64)avail &= UINT64_MAX>>(63-high%64);
            while(avail){
                int x=w*64+lowbit(avail);avail&=avail-1;
                if(!prev.take<K+1>(x,child))continue;
                core[K]=x;++tally.nodes[K+1];
                if(K+1==depth)finish(sum+x);
                else if constexpr(K<6)enumerate<K+1>(sum+x,child);
            }
        }
    }
    void start(int a,int b){
        core[0]=a;core[1]=b;
        State zero{},one_step{},two_steps{};
        zero.initialize();
        if(!zero.take<1>(a,one_step)||!one_step.take<2>(b,two_steps))std::abort();
        ++tally.nodes[2];
        if(depth==2)finish(a+b);else enumerate<2>(a+b,two_steps);
    }
};

int main(int argc,char**argv){
    if(argc!=5&&argc!=7){
        std::cerr<<"core DIM EVEN_LIMIT PRIME_CUTOFF STEM [SHARD SHARDS]\n";return 2;
    }
    dimension=std::stoi(argv[1]);depth=dimension-1;
    int limit=std::stoi(argv[2]);cut=std::stoi(argv[3]);std::string stem=argv[4];
    if(argc==7){shard=std::stoi(argv[5]);blocks=std::stoi(argv[6]);}
    if(dimension<3||dimension>8||limit<2||limit%2||limit>120000||shard<0||shard>=blocks||
       std::find(Q,Q+NP,cut)==Q+NP)return 2;
    if(Q[nprimes-1]!=cut)return 2;
    half=limit/2; capacity=(half-1)/3;words=1+capacity/64;
    double beg=omp_get_wtime();
    remainder_at.resize(capacity+1);
    for(int x=0;x<=capacity;++x)for(int j=0;j<NP;++j)remainder_at[x].mod[j]=x%Q[j];
    for(int j=0;j<SMALL;++j)machine[j].prepare(Q[j]);
    struct Pair{int a,b;};
    vector<Pair> jobs;int serial=0;
    for(int a=1;a<=capacity/depth;++a){
        for(int b=a+1;a+(depth-1)*b+(depth-1)*(depth-2)/2<=capacity;++b){
            if(serial++%blocks==shard)jobs.push_back({a,b});
        }
    }
    std::ofstream counts(stem+".counts"),out(stem+".axes");
    if(!counts||!out)return 3;
    std::cerr<<"dim "<<dimension<<" limit "<<limit<<" prime "<<cut<<" shard "<<shard<<" / "<<blocks
             <<" jobs "<<jobs.size()<<" / "<<serial<<" threads "<<omp_get_max_threads()<<"\n";
    counts<<"# dim "<<dimension<<" limit "<<limit<<" prime "<<cut<<" shard "<<shard<<" / "<<blocks<<"\n";
    counts<<"# first_mod_32";
    for(int i=2;i<=depth;++i)counts<<" n"<<i;
    counts<<" proper insertions locally_valid solutions\n";
    Totals combined[32];
    vector<AxisSet> list;
    std::atomic<int> finished(0);
    const int todo=int(jobs.size());
    #pragma omp parallel
    {
        Search task;
        Totals own[32];
        #pragma omp for schedule(dynamic,1)
        for(int j=0;j<todo;++j){
            Pair v=jobs[j];task.tally=Totals{};
            task.start(v.a,v.b);
            own[v.a%32].add(task.tally);
            int x=++finished;
            if(x%std::max(1,todo/20)==0){
                #pragma omp critical
                {std::cerr<<x<<" / "<<todo<<" elapsed "<<omp_get_wtime()-beg<<"s\n";}
            }
        }
        #pragma omp critical
        {
            list.insert(list.end(),task.output.begin(),task.output.end());
            for(int k=0;k<32;k++)combined[k].add(own[k]);
        }
    }
    Totals total;
    for(int k=0;k<32;k++){counts<<k;combined[k].print(counts);total.add(combined[k]);}
    counts<<"ALL";total.print(counts);std::cerr<<"ALL";total.print(std::cerr);
    std::sort(list.begin(),list.end());
    if(std::adjacent_find(list.begin(),list.end())!=list.end()||list.size()!=total.solutions)return 4;
    for(auto &s:list){
        for(int j=8-dimension;j<8;j++)out<<s[j]<<(j==7?'\n':' ');
    }
    counts.close();out.close();
    if(!counts||!out)return 5;
    std::cerr<<"complete "<<omp_get_wtime()-beg<<"s\n";
    return 0;
}
