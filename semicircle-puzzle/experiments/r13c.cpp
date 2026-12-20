// Enumerate contact-compatible grids, eliminating the enclosing center at each leaf.
// Float arithmetic is used only to screen. All returned poses are verified separately.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <immintrin.h>

namespace {
using Mask = unsigned;
constexpr int N=15, M=30, W=11, K=27;
constexpr Mask ALL=(1u<<K)-1;
constexpr double Tau=6.28318530717958647693;
using Domains=std::array<Mask,N>;

struct alignas(32) Table {
    float v[32];

    Mask below(float t) const {
        const __m256 threshold=_mm256_set1_ps(t);
        Mask mask=0;
        for(int k=0;k<32;k+=8) {
            auto ok=_mm256_cmp_ps(_mm256_load_ps(v+k),threshold,_CMP_LE_OQ);
            mask|=Mask(_mm256_movemask_ps(ok))<<k;
        }
        return mask;
    }

    float minimum(Mask mask) const {
        float lo=v[__builtin_ctz(mask)];
        for(mask&=mask-1;mask;mask&=mask-1)
            lo=std::min(lo,v[__builtin_ctz(mask)]);
        return lo;
    }

    // Three grid increments along each axis. Pad to eight-wide vectors.
    void fill(const double* g,double c,double s,const double* err,double offset) {
        float a=g[0]*c+g[1]*s,b=g[1]*c-g[0]*s,f=g[2];
        float base=a*err[0]+b*err[1]+f*err[2]+offset;
        for(int k=0;k<32;++k) v[k]=base+a*(k/9)+b*(k/3%3)+f*(k%3);
    }
};

struct Arc {int other,idx;};
struct Solver {
    std::array<Arc,N> arcs[N];
    int degree[N]{};
    Table pair[2*M],wall[W];
    float limits[2*M];
    int nw;
    const int *wid;
    const double *weights;
    int steps;
    double best;
    Domains solution;
    int leaves,visited;

    bool propagate(Domains& dom,Mask pending) const {
        while(pending){
            int i=__builtin_ctz(pending);
            pending&=pending-1;
            for(int k=0;k<degree[i];++k){
                Arc arc=arcs[i][k];
                int e=arc.idx,j=arc.other;
                float lo=pair[e].minimum(dom[i]);
                Mask keep=dom[j]&pair[e^1].below(limits[e]-lo);
                if(!keep) return false;
                if(keep!=dom[j]){
                    dom[j]=keep;
                    pending|=1u<<j;
                }
            }
        }
        return true;
    }

    // Simultaneous lower bound on the eleven wall errors after moving center.
    double lower(const Domains& dom) const {
        double h[W];
        for(int w=0;w<W;++w) h[w]=wall[w].minimum(dom[wid[w]]);
        double bound=-1e6;
        for(int t=0;t<nw;++t){
            const double *wt=weights+W*t;
            double z=0;
            for(int w=0;w<W;++w) z+=h[w]*wt[w];
            if(z>=best) return z;
            bound=std::max(bound,z);
        }
        return bound;
    }

    void visit(Domains dom,Mask pending){
        ++visited;
        if(!propagate(dom,pending))return;
        int pick=-1,count=K+1;
        for(int i=0;i<N;++i){
            int n=__builtin_popcount(dom[i]);
            if(n>1 && (n<count || (n==count && degree[i]>degree[pick]))){
                count=n;
                pick=i;
            }
        }
        if(pick<0) ++leaves;
        double bound=lower(dom);
        if(bound>=best) return;
        if(pick<0){
            best=bound;
            solution=dom;
            return;
        }
        for(Mask alts=dom[pick];alts && visited<steps;alts&=alts-1){
            dom[pick]=alts&(-alts);
            visit(dom,1u<<pick);
        }
    }
};
}

extern "C" int project(int count,const double* samples,const double* poses,
    const int* edges,const double* left,const double* right,const double* rhs,
    const int* ids,const double* gradients,const double* err,int nw,const double* weights,
    int nodes,double ceiling,double threshold,int* indices,double* result,long long* stats) {
    Solver s;
    s.wid=ids; s.weights=weights; s.nw=nw; s.steps=nodes;
    for(int j=0;j<M;++j){
        int a=edges[2*j],b=edges[2*j+1];
        s.arcs[a][s.degree[a]++]={b,2*j};
        s.arcs[b][s.degree[b]++]={a,2*j+1};
        s.limits[2*j]=s.limits[2*j+1]=rhs[j];
    }
    int found=0;
    for(int z=0;z<count;++z){
        const double *phase=samples+3*z;
        const double angle=(phase[2]-.5)*Tau,c=std::cos(angle),sn=std::sin(angle);
        double base[N][3],delta[N][3];
        Domains dom;
        dom.fill(ALL);
        for(int i=0;i<N;++i){
            const double *p=poses+3*i;
            double grid[3]={(c*p[0]+sn*p[1])*1e6+phase[0]-.5,
                            (c*p[1]-sn*p[0])*1e6+phase[1]-.5,
                            std::remainder(p[2]-angle,Tau)*1e6};
            for(int j=0;j<3;++j){
                base[i][j]=std::nearbyint(grid[j])-1;
                delta[i][j]=base[i][j]-grid[j];
            }
            // Body 8 has no large angular derivative at any contact.
            if(i==8)dom[i]&=0x2492492;
            if(std::abs(grid[2])>3141590)
                for(int k=0;k<K;++k)
                    if(std::abs(base[i][2]+k%3)>3141592) dom[i]&=~(1u<<k);
        }
        bool ok=true;
        for(int w=0;w<W;++w){
            int i=ids[w];
            s.wall[w].fill(gradients+3*w,c,sn,delta[i],err[w]);
            dom[i]&=s.wall[w].below(ceiling);
            if(!dom[i])ok=false;
        }
        if(!ok)continue;
        for(int e=0;e<M;++e){
            s.pair[2*e].fill(left+3*e,c,sn,delta[edges[2*e]],0);
            s.pair[2*e+1].fill(right+3*e,c,sn,delta[edges[2*e+1]],0);
        }
        s.best=threshold;
        s.leaves=s.visited=0;
        s.visit(dom,(1u<<N)-1);
        stats[0]+=s.visited;
        stats[1]+=s.leaves;
        stats[2]+=(s.visited==nodes);
        if(s.best>=threshold)continue;
        indices[found]=z;
        for(int i=0;i<N;++i){
            int k=__builtin_ctz(s.solution[i]);
            double *row=result+3*(found*N+i);
            row[0]=(base[i][0]+k/9)/1e6;
            row[1]=(base[i][1]+k/3%3)/1e6;
            row[2]=(base[i][2]+k%3)/1e6;
        }
        ++found;
    }
    return found;
}
