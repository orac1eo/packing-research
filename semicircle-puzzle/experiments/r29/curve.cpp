// Enumerate a 31-dimensional fit with paired wall and curvature bounds.
// Slots 85..86 hold negative mode coefficients, so their slacks are modes.
#include <algorithm>
#include <cmath>
#include <cstdint>
#ifdef __AVX2__
#include <immintrin.h>
#endif

namespace {
constexpr int N = 31, Pairs = 30, Linear = 85, Rows = 96;
struct Tree {
    const double *tri, *goal, *grad, *variance, *quad;
    int limit, capacity, count = 0, nodes = 0;
    double *out;
    double z[N];
    alignas(32) double slack[N + 1][Rows];

    bool survives(int k, double diff, double left) {
        const auto *a = grad + Rows*k, *v = variance + Rows*k;
        const double *old = slack[k+1];
        double *s = slack[k];
        int j = 0;
#ifdef __AVX2__
        const auto zero = _mm256_setzero_pd();
        const auto scale = _mm256_set1_pd(diff), budget = _mm256_set1_pd(left);
        for (; j < Rows; j+=4) {
            const auto r = _mm256_sub_pd(_mm256_load_pd(old+j),
                                         _mm256_mul_pd(scale, _mm256_loadu_pd(a+j)));
            _mm256_store_pd(s+j, r);
            const auto minus = _mm256_min_pd(r, zero);
            auto mask = _mm256_movemask_pd(_mm256_cmp_pd(_mm256_mul_pd(minus,minus),
                                              _mm256_mul_pd(budget,_mm256_loadu_pd(v+j)),_CMP_GT_OQ));
            if (j == 84) mask &= 9;
            if (mask) return false;
        }
#endif
        for (; j < Rows; ++j) {
            s[j] = old[j] - diff*a[j];
            if (j != Linear && j != Linear+1 && s[j]<0 && s[j]*s[j] > left*v[j]) return false;
        }
        if (k>12 || k%3) return true;
        const double x=s[85], y=s[86];
        // A negative eigenvalue can cancel part of the positive component.
        // Bound both projections over the same remaining Euclidean ball.
        for (int i = 0; i < Pairs; ++i) {
            const double *q = quad + 6*i;
            if (k > 0 && s[i] > q[5] + 0.6) continue;
            const double high = std::abs(q[0]*x + q[1]*y);
            const double low = std::abs(q[1]*x - q[0]*y);
            const double delta=std::sqrt(left*(v[85]+v[86]));
            const double plus=q[2]>0 ? std::max(0.,high-delta) : high+delta;
            const double minus=q[3]>0 ? std::max(0.,low-delta) : low+delta;
            const double cost=q[2]*plus*plus + q[3]*minus*minus;
            const double room=s[i]-q[4]+q[5]-cost;
            if (room < 0 && room*room > left*v[i]+1e-20) return false;
        }
        return true;
    }

    void visit(int k, double budget) {
        ++nodes;
        const double *row=tri+k*N;
        double target=goal[k];
        for (int i=k+1;i<N;++i) target-=row[i]*z[i];
        const double center=target/row[k], first=std::nearbyint(center);
        int step=center>=first ? -1 : 1;
        for (int n=0;nodes<limit && count<capacity;++n) {
            z[k]=first+((n+1)/2)*step;
            step=-step;
            double diff=z[k]*row[k]-target;
            double left=budget-diff*diff;
            if (left<0) return;
            if (!survives(k,diff,left)) continue;
            if (k) visit(k-1,left);
            else std::copy(z,z+N,out+N*count++);
        }
    }
};
}

extern "C" int poses(const double *tri, const double *goal, const double *grad,
                     const double *variance, const double *bias, int limit,
                     int cap, double radius, double *out, int *visits) {
    Tree t{tri,goal,grad,variance,bias+Rows,limit,cap,0,0,out};
    std::copy(bias,bias+Rows,t.slack[N]);
    t.visit(N-1,radius*radius);
    *visits=t.nodes;
    return t.count;
}
