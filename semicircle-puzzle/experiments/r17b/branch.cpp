// Search triangular integer coordinates under relaxed contact and wall cuts.
#include <algorithm>
#include <cmath>

namespace {
constexpr int N=32, M=32;
struct Tree {
    const double *tri, *goal, *grad, *variance;
    int limit, capacity;
    double *out;
    double assign[N], residual[N+1][M];
    int count=0, nodes=0;
    bool full() const { return count==capacity || nodes>=limit; }

    void walk(int k, double budget) {
        ++nodes;
        const double *row=tri+N*k;
        double target=goal[k];
        for(int i=k+1;i<N;++i) target-=row[i]*assign[i];
        const double center=target/row[k], first=std::nearbyint(center);
        int step=center>=first ? -1:1;
        for(int n=0; !full(); ++n) {
            assign[k]=first+((n+1)/2)*step;
            step=-step;
            double diff=assign[k]*row[k]-target;
            double left=budget-diff*diff;
            if(left<0) return;
            int bad=0;
            // The squared norm of unassigned row entries bounds the
            // largest remaining correction by Cauchy-Schwarz.
            #pragma omp simd reduction(|:bad)
            for(int j=0;j<M;++j) {
                double slack=residual[k+1][j]-diff*grad[k*M+j];
                residual[k][j]=slack;
                double deficit=std::min(slack,0.);
                bad|=deficit*deficit>left*variance[k*M+j];
            }
            if (bad) continue;
            if(k) walk(k-1,left);
            else {
                std::copy(assign,assign+N,out+N*count);
                ++count;
            }
        }
    }
};
}

extern "C" int poses(const double *tri,const double *goal,const double *grad,
                     const double *variance,const double *bias,int limit,
                     int cap,double radius,double *out,int *visits) {
    Tree tree{tri,goal,grad,variance,limit,cap,out};
    std::copy(bias,bias+M,tree.residual[N]);
    tree.walk(N-1,radius*radius);
    *visits=tree.nodes;
    return tree.count;
}
