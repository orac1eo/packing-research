// Triangular enumeration with a simultaneous lower bound on the correction.
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace {
constexpr int N = 40;

struct Tree {
    const double *tri, *goal, *grad, *variance;
    int limit, capacity;
    double *out;
    double assign[N], residual[N+1][N];
    int count=0, nodes=0;
    alignas(32) double rows[N][N], inv[N][N];

    bool joint(int k, double left, uint64_t mask) const {
        // lambda_j = max(0,-slack_j) / squared free row length.
        // For any nonnegative lambda, the weighted requirement cannot
        // exceed the length of the combined free row times sqrt(left).
        alignas(32) double direction[N]{};
        double need=0;
        while (mask) {
            int j=__builtin_ctzll(mask);
            mask &= mask-1;
            const double lambda=-residual[k][j]*inv[k][j];
            need-=lambda*residual[k][j];
            #pragma omp simd
            for(int i=0;i<N;++i) direction[i]+=lambda*rows[j][i];
        }
        double norm=0;
        #pragma omp simd reduction(+:norm)
        for(int i=0;i<k;++i) norm+=direction[i]*direction[i];
        return need*need <= left*norm*(1+1e-11)+1e-26;
    }

    void walk(int k, double budget) {
        ++nodes;
        const double *row=tri+N*k;
        double target=goal[k];
        for(int i=k+1;i<N;++i) target-=row[i]*assign[i];
        const double center=target/row[k], first=std::nearbyint(center);
        int step=center>=first ? -1:1;
        for(int n=0; nodes<limit && count<capacity; ++n) {
            assign[k]=first+((n+1)/2)*step;
            step=-step;
            const double diff=assign[k]*row[k]-target;
            const double left=budget-diff*diff;
            if(left<0) return;
            uint64_t bad=0, mask=0;
            #pragma omp simd reduction(|:bad,mask)
            for(int j=0;j<N;++j) {
                double slack=residual[k+1][j]-diff*grad[k*N+j];
                residual[k][j]=slack;
                double deficit=std::min(slack,0.);
                bad |= deficit*deficit>left*variance[k*N+j];
                mask |= slack<0 ? (uint64_t(1)<<j) : 0u;
            }
            if(bad) continue;
            if((mask & (mask-1)) && !joint(k,left,mask)) continue;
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
    Tree t{tri,goal,grad,variance,limit,cap,out};
    for(int i=0;i<N;++i) for(int j=0;j<N;++j) {
        t.rows[j][i]=grad[i*N+j];
        t.inv[i][j]=1/std::max(1e-16,variance[i*N+j]);
    }
    std::copy(bias,bias+N,t.residual[N]);
    t.walk(N-1,radius*radius);
    *visits=t.nodes;
    return t.count;
}
