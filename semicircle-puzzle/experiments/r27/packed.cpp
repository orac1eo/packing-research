// Propagate every balanced wall triple. Screen in short contiguous blocks
// so an early conflict avoids updating the remaining projections.
#include <algorithm>
#include <cmath>
#include <cstdint>
#ifdef __AVX2__
#include <immintrin.h>
#endif

namespace {
constexpr int D = 40, Rows = 85, Stride = 88;

struct Tree {
    const double *tri, *goal, *grad, *variance;
    int limit, capacity;
    double *out;
    double assign[D];
    int count = 0, nodes = 0;
    alignas(32) double residual[D + 1][Stride], rows[D][D], inv[D][D];

    bool joint(int k, double left, uint64_t mask) const {
        alignas(32) double direction[D]{};
        double need = 0;
        while (mask) {
            const int j = __builtin_ctzll(mask);
            mask &= mask - 1;
            const double lambda = -residual[k][j] * inv[k][j];
            need -= lambda * residual[k][j];
            #pragma omp simd
            for (int i = 0; i < D; ++i) direction[i] += lambda * rows[j][i];
        }
        double norm = 0;
        #pragma omp simd reduction(+:norm)
        for (int i = 0; i < k; ++i) norm += direction[i]*direction[i];
        return need*need <= left*norm*(1+1e-11)+1e-26;
    }

    bool possible(int k, double diff, double left) {
        uint64_t mask = 0;
        const double *g = grad + k * Rows, *v = variance + k * Rows;
        double *next = residual[k];
        const double *prev = residual[k+1];
        int j = 0;
#ifdef __AVX2__
        const auto zero = _mm256_setzero_pd();
        const auto shift = _mm256_set1_pd(diff), budget = _mm256_set1_pd(left);
        for (; j + 4 <= Rows; j += 4) {
            auto slack = _mm256_sub_pd(_mm256_load_pd(prev+j),
                                       _mm256_mul_pd(shift, _mm256_loadu_pd(g+j)));
            _mm256_store_pd(next+j, slack);
            const auto deficit = _mm256_min_pd(slack, zero);
            const auto bad = _mm256_cmp_pd(_mm256_mul_pd(deficit, deficit),
                                            _mm256_mul_pd(budget, _mm256_loadu_pd(v+j)), _CMP_GT_OQ);
            if (_mm256_movemask_pd(bad)) return false;
            if (j < D) mask |= uint64_t(_mm256_movemask_pd(slack)) << j;
        }
#endif
        for (; j < Rows; ++j) {
            const double s = next[j] = prev[j] - diff * g[j];
            if (s < 0 && s*s > left*v[j]) return false;
            if (j < D && s < 0) mask |= uint64_t(1) << j;
        }
        return !(mask & (mask - 1)) || joint(k, left, mask);
    }

    void walk(int k, double budget) {
        ++nodes;
        const double *row = tri + D*k;
        double target = goal[k];
        for (int i = k+1; i < D; ++i) target -= row[i]*assign[i];
        const double center = target/row[k], first = std::nearbyint(center);
        int step = center >= first ? -1 : 1;
        for (int n = 0; nodes < limit && count < capacity; ++n) {
            assign[k] = first + ((n+1)/2)*step;
            step = -step;
            const double diff = assign[k]*row[k] - target;
            const double left = budget - diff*diff;
            if (left < 0) return;
            if (!possible(k, diff, left)) continue;
            if (k) walk(k-1, left);
            else std::copy(assign, assign+D, out+D*count++);
        }
    }
};
} // namespace

extern "C" int poses(const double *tri, const double *goal, const double *grad,
                     const double *variance, const double *bias, int limit,
                     int cap, double radius, double *out, int *visits) {
    Tree t{tri, goal, grad, variance, limit, cap, out};
    for (int i = 0; i < D; ++i) for (int j = 0; j < D; ++j) {
        t.rows[j][i] = grad[i * Rows + j];
        t.inv[i][j] = 1 / std::max(1e-16, variance[i * Rows + j]);
    }
    std::copy(bias, bias + Rows, t.residual[D]);
    for (int j = D; j < Rows; ++j) t.residual[D][j] += 1e-11;
    t.walk(D-1, radius*radius);
    *visits = t.nodes;
    return t.count;
}
