// Small deterministic list of completions in QR coordinates. Scores are
// heuristics for scheduling the separate, larger geometric search.
#include <algorithm>
#include <array>
#include <cmath>

namespace {
constexpr int N=31, Rows=30, Width=8;
struct State {
    double cost=0, rank=0;
    double z[N]{};
    double slack[Rows]{};
};
void rank_one(const double *R,const double *goal,const double *Q,
              const double *bias,double *output) {
    std::array<State,Width> current;
    std::copy_n(bias,Rows,current[0].slack);
    int count=1;
    for (int k=N-1;k>=0;--k) {
        std::array<State,3*Width> next;
        int used=0;
        const double *row=R+k*N;
        for(int j=0;j<count;++j) {
            const State &p=current[j];
            double rhs=goal[k];
            for(int i=k+1;i<N;++i) rhs-=row[i]*p.z[i];
            double center=std::nearbyint(rhs/row[k]);
            for(int offset=-1;offset<=1;++offset) {
                auto &q=next[used++];
                std::copy(p.z+k+1,p.z+N,q.z+k+1);
                q.z[k]=center+offset;
                double d=row[k]*q.z[k]-rhs;
                q.cost=p.cost+d*d;
                double loss=0;
                #pragma omp simd reduction(+:loss)
                for(int i=0;i<Rows;++i) {
                    q.slack[i]=p.slack[i]-d*Q[k*Rows+i];
                    double e=std::min(0.,q.slack[i]);
                    loss+=e*e;
                }
                q.rank=q.cost+loss*(k>10 ? 1. : k>4 ? 3. : 12.);
            }
        }
        count=std::min(used,Width);
        std::array<int,3*Width> ids;
        for(int i=0;i<used;++i) ids[i]=i;
        std::partial_sort(ids.begin(),ids.begin()+count,ids.begin()+used,
                          [&](int a,int b){return next[a].rank<next[b].rank;});
        for(int i=0;i<count;++i) current[i]=next[ids[i]];
        if(k==14) output[0]=current[0].rank;
    }
    output[1]=current[0].cost;
    output[2]=current[0].rank;
}
}
extern "C" void beam(int n,const double *tri,const double *goal,const double *Q,
                     const double *bias,double *out) {
    for(int b=0;b<n;++b)
        rank_one(tri+b*N*N,goal+b*N,Q+b*N*Rows,bias+b*Rows,out+b*3);
}
