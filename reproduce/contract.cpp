/*
   Search for a 1-Lipschitz map from the m-cube to the n-cube.
   Usage: contract output.map [seed=0] [seconds=4] [mode=seed%8] < boundaries.txt
   Input: m n, then 8 pairs of decimal boundary words x y (LSB is bit 0).
   Emits 2 bytes per output word in little-endian order.
   No file is written until the whole map has been verified.
*/
#include <algorithm>
#include <utility>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <deque>
#include <fstream>
#include <iostream>
#include <random>
#include <vector>
#include <stdexcept>
#include <string>
using namespace std;
using u64=uint64_t;
using Clock=chrono::steady_clock;
using I=int;
inline int pc(u64 w){return __builtin_popcountll(w);}
inline int fbit(u64 w){return __builtin_ctzll(w);}
inline u64 adj6(u64 w) {
    u64 y=w;
#define SW(A,B) y|=((w&(A))<<(B))|((w&~(A))>>(B))
    SW(0x5555555555555555ULL,1);
    SW(0x3333333333333333ULL,2);
    SW(0x0f0f0f0f0f0f0f0fULL,4);
    SW(0x00ff00ff00ff00ffULL,8);
    SW(0x0000ffff0000ffffULL,16);
    SW(0x00000000ffffffffULL,32);
#undef SW
    return y;
}
struct Record { int idx,oldsize; u64 mask; };
struct Csp {
    int m,n,M,N,B;
    int x[8],y[8];
    vector<u64> dom,sup;
    vector<int> size,touched;
    deque<int> q;
    vector<Record> trail;
    vector<double> prior;
    vector<int> vprior;
    mt19937 gen;
    int mode;
    Clock::time_point start;
    double limit;
    long long changes=0,expanded=0,branches=0,bad=0;
    int min_unresolved=1<<30;
    Csp(int seed,double limit,int mode):gen(seed),mode(mode),start(Clock::now()),limit(limit) {
        if(!(cin>>m>>n) || m<1 || n<1 || m>18 || n>16 || m+n>30) throw runtime_error("invalid dimensions");
        M=1<<m; N=1<<n; B=(N+63)>>6;
        for(int i=0;i<8;i++){
            if(!(cin>>x[i]>>y[i]) || x[i]<0 || x[i]>=M || y[i]<0 || y[i]>=N) throw runtime_error("invalid anchor");
        }
        dom.assign((size_t)M*B,0);
        sup.assign(B,0);
        size.assign(M,0);
        touched.assign(M,0);
        prior.assign(N,0);
        vprior.assign(M,0);
        double weights[8];
        for(auto& d:weights) d=(seed==0?1:0.6+gen()%81/100.0);
        for(int w=0;w<N;w++) {
            for(int i=0;i<8;i++) prior[w]-=pc(w^y[i])*weights[i];
            if(seed) prior[w]+=0.5*(gen()%1000)*0.001;
        }
        for(int v=0;v<M;v++) {
            int sum=0;
            for(int i=0;i<8;i++) sum+=pc(v^x[i]);
            vprior[v]=(seed?int(gen()%100000):-sum);
        }
    }
    inline double seconds() const { return chrono::duration<double>(Clock::now()-start).count(); }
    void checkTime() const { if(seconds()>limit) throw runtime_error("time limit"); }
    inline bool has(int v,int w) const {return (dom[v*B+(w>>6)]>>(w&63))&1;}
    inline void queue(int v){
        if(!touched[v]){ touched[v]=1;q.push_back(v);}
    }
    bool init(){
        for(int i=0;i<8;i++) for(int j=0;j<i;j++)
            if(pc(x[i]^x[j])<pc(y[i]^y[j])) return false;
        // Precompute each anchor's output balls at all relevant radii.
        vector<u64> ball((size_t)8*(m+1)*B,0);
        for(int i=0;i<8;i++){
            for(int w=0;w<N;w++) {
                int d=pc(w^y[i]);
                if(d<=m) ball[(i*(m+1)+d)*B+(w>>6)]|=1ULL<<(w&63);
            }
            for(int d=1;d<=m;d++){
                int k=(i*(m+1)+d)*B;
                for(int b=0;b<B;b++) ball[k+b]|=ball[k+b-B];
            }
        }
        for(int v=0;v<M;v++){
            auto a=&dom[v*B];
            for(int b=0;b<B;b++) a[b]=~0ULL;
            for(int i=0;i<8;i++){
                int off=(i*(m+1)+pc(x[i]^v))*B;
                for(int b=0;b<B;b++) a[b]&=ball[off+b];
            }
            for(int b=0;b<B;b++) size[v]+=pc(a[b]);
            if(!size[v]) return false;
            queue(v);
        }
        sort(q.begin(),q.end(),[&](I a,I b){return size[a]<size[b];});
        return propagate(false);
    }
    // Closed Hamming ball of radius one around the entire current domain.
    inline void support(int v) {
        auto d=&dom[v*B];
        for(int b=0;b<B;b++) {
            u64 a=adj6(d[b]);
            for(int k=1;k<B;k<<=1) a|=d[b^k];
            sup[b]=a;
        }
    }
    bool propagate(bool record=true) {
        while(!q.empty()){
            int u=q.front(); q.pop_front(); touched[u]=0;
            if((++expanded&1023)==0)checkTime();
            support(u);
            for(int bit=1;bit<M;bit<<=1){
                int v=u^bit;
                // A fixed neighbor can still lose its only supporting image.
                int sz=size[v];
                auto a=&dom[v*B];
                for(int b=0;b<B;b++) {
                    const u64 old=a[b], now=old&sup[b];
                    if(old!=now){
                        if(record)trail.push_back({v*B+b,sz,old});
                        sz-=pc(old^now);
                        a[b]=now;
                    }
                }
                if(sz<size[v]) {
                    size[v]=sz;
                    changes++;
                    if(sz==0)return false;
                    queue(v);
                }
            }
        }
        return true;
    }
    void rollback(size_t t){
        for(int v:q)touched[v]=0;
        q.clear();
        while(trail.size()>t){
            auto& r=trail.back();
            dom[r.idx]=r.mask;size[r.idx/B]=r.oldsize;
            trail.pop_back();
        }
    }
    bool assign(int v,int w){
        auto a=&dom[v*B];
        for(int b=0;b<B;b++) if(a[b]){
            u64 next=(b==(w>>6)?1ULL<<(w&63):0ULL);
            if(a[b]!=next)trail.push_back({v*B+b,size[v],a[b]});
            a[b]=next;
        }
        size[v]=1;
        queue(v);
        return propagate();
    }
    vector<int> choices(int v) const {
        vector<int> out;
        for(int b=0;b<B;b++) for(u64 s=dom[v*B+b];s;s&=s-1) out.push_back(64*b+fbit(s));
        return out;
    }
    int pick(int& unresolved){
        int best=-1,top=1<<29,order=-(1<<29);
        unresolved=0;
        for(int v=0;v<M;v++)if(size[v]>1){
            unresolved++;
            if(size[v]>top) continue;
            int merit=vprior[v];
            if(mode&4) {
                for(int bit=1;bit<M;bit<<=1) {
                    int s=size[v^bit]; if(s>1) merit+=1000000/(s+1);
                }
            }
            if(top>size[v] || merit>order){
                top=size[v];best=v;order=merit;
            }
        }
        return best;
    }
    bool dfs(){
        int unresolved;
        int v=pick(unresolved);
        if(unresolved<min_unresolved)min_unresolved=unresolved;
        if(!unresolved) return true;
        if((++branches&255)==0)checkTime();
        auto vals=choices(v);
        vector<pair<double,int>> score;
        for(int w:vals){
            double s=prior[w]*((mode&1)?1.5:0.025);
            for(int bit=1;bit<M;bit<<=1){
                int u=v^bit;
                if(size[u]==1)continue;
                int count=has(u,w);
                for(int k=1;k<N;k<<=1)count+=has(u,w^k);
                s+=log(double(max(1,count)))+((mode&2)?0.4*has(u,w):0);
            }
            score.push_back({-s,w});
        }
        sort(score.begin(),score.end());
        size_t t=trail.size();
        for(auto [s,w]:score) {
            if(assign(v,w)&&dfs())return true;
            bad++; rollback(t);
        }
        return false;
    }
    void save(const string& file) {
        vector<int> t(M);
        for(int v=0;v<M;v++){
            auto z=choices(v);
            if(z.size()!=1)throw runtime_error("not complete");
            t[v]=z[0];
        }
        for(int v=0;v<M;v++) for(int k=1;k<M;k<<=1)
            if(pc(t[v]^t[v^k])>1) throw runtime_error("noncontraction");
        for(int i=0;i<8;i++) if(t[x[i]]!=y[i]) throw runtime_error("boundary error");
        ofstream out(file,ios::binary);
        for(int w:t){
            out.put(w&255);
            out.put((w>>8)&255);
        }
        if(!out) throw runtime_error("output write failed");
    }
    void logSummary(){
        fprintf(stderr,"%.3fs: %lld nodes, %lld rollbacks, %lld revisions, %lld changes, best %d unresolved.\n",
            seconds(),branches,bad,expanded,changes,min_unresolved);
    }
};
int main(int argc,char** argv){
    if(argc<2){cerr<<"Usage: contract outputfile [seed=0] [seconds=4] [mode=seed%8] < inputs\n";return 2;}
    try{
        int seed=(argc>2?atoi(argv[2]):0);
        Csp c(seed,argc>3?atof(argv[3]):4.,argc>4?atoi(argv[4]):seed%8);
        try{
            if(!c.init()){cerr<<"infeasible by propagation\n";c.logSummary();return 1;}
            cerr<<"After propagation: "<<count(c.size.begin(),c.size.end(),1)<<" / "<<c.M<<" fixed\n";
            if(!c.dfs()){cerr<<"infeasible after exhaustion\n";c.logSummary();return 1;}
            c.save(argv[1]); c.logSummary();
            return 0;
        }catch(exception& e){cerr<<e.what()<<"\n";c.logSummary();return 2;}
    }catch(exception& e){cerr<<e.what()<<"\n";return 2;}
}
