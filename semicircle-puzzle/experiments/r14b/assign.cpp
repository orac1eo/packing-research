// Branch over integer pose corrections constrained by a contact-space error budget.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace {
constexpr int N=32, M=41;
struct Search {
    const double *tri, *target, *norms, *grad, *dual;
    int triples, limit, capacity;
    double cutoff, *out;
    int count=0, nodes=0;
    double q[N], slack[N+1][M];

    void visit(int k, double remaining) {
        if (++nodes>limit) return;
        const double *row=tri+N*k;
        double offset=target[k];
        for (int j=k+1;j<N;++j) offset-=row[j]*q[j];
        double center=offset/row[k];
        int first=std::nearbyint(center);
        int step=center>=first ? -1:1;
        for(int z=0; nodes<limit; ++z) {
            q[k]=first+((z+1)/2)*step;
            step=-step;
            double diff=row[k]*q[k]-offset;
            double left=remaining-diff*diff;
            // Visit in increasing distance to the real-valued coordinate.
            if(left<0 && z>0) break;
            if(left<0) return;
            double *r=slack[k];
            const double *vec=grad+k*M;
            for(int j=0;j<M;++j) r[j]=slack[k+1][j]-diff*vec[j];
            bool bad=false;
            for(int j=0;j<30;++j) {
                if(r[j]<0 && r[j]*r[j]>left*norms[k*M+j]) { bad=true; break; }
            }
            if (bad) continue;
            if (k>0) {
                visit(k-1,left);
                continue;
            }
            double cost=-1000;
            for(int j=0;j<triples;++j) {
                double h=0;
                for(int w=0;w<11;++w) h-=dual[j*11+w]*r[30+w];
                cost=std::max(cost,h);
                if(cost>=cutoff) break;
            }
            if(cost>=cutoff) continue;
            double *dst=out+count*(N+1);
            *dst=cost;
            std::copy(q,q+N,dst+1);
            if(++count==capacity) {nodes=limit;return;}
        }
    }
};
}

extern "C" int run(const double *t,const double *z,const double *e,const double *g,
                   const double *norms,const double *dual,int triples,int limit,
                   double radius,double cutoff,int cap,double *out,int *visits) {
    Search s{t,z,norms,g,dual,triples,limit,cap,cutoff,out};
    std::copy(e,e+M,s.slack[N]);
    s.visit(N-1,radius*radius);
    *visits=s.nodes;
    return s.count;
}
