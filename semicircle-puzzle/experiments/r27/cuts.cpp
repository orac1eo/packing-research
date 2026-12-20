// Forty free integer coordinates. Keep a short list of the most recent
// blocking wall triples at each depth and test all remaining triples at leaves.
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace {
constexpr int D = 40, Main = 40, Extra = 45, Rows = Main + Extra;
constexpr int Watch = 4;

struct Search {
    const double *tri, *goal, *grad, *variance, *bias;
    int limit, capacity;
    double *out;
    double assign[D], error[D], residual[D + 1][Main];
    int count = 0, nodes = 0;
    int watch[D][Watch] = {};
    alignas(32) double rows[Main][D], inv[D][Main];

    bool joint(int k, double left, uint64_t mask) const {
        alignas(32) double direction[D]{};
        double need = 0;
        while (mask) {
            int j = __builtin_ctzll(mask);
            mask &= mask - 1;
            const double lambda = -residual[k][j] * inv[k][j];
            need -= lambda * residual[k][j];
            #pragma omp simd
            for (int i = 0; i < D; ++i) direction[i] += lambda * rows[j][i];
        }
        double norm = 0;
        #pragma omp simd reduction(+:norm)
        for (int i = 0; i < k; ++i) norm += direction[i] * direction[i];
        return need * need <= left * norm * (1 + 1e-11) + 1e-26;
    }

    bool blocks(int k, int j, double left) const {
        double slack = bias[j];
        for (int i = k; i < D; ++i) slack -= error[i] * grad[i * Rows + j];
        slack += 1e-11;
        return slack < 0 && slack * slack > left * variance[k * Rows + j];
    }

    bool separated(int k, double left) {
        if (k % 4 != 0) {
            for (int j : watch[k]) if (j && blocks(k, j, left)) return true;
            return false;
        }
        for (int j = Main; j < Rows; ++j) {
            if (!blocks(k, j, left)) continue;
            for (int i = k + 1; i < std::min(k + 4, D); ++i) {
                if (watch[i][0] == j) continue;
                for (int a = Watch - 1; a > 0; --a) watch[i][a] = watch[i][a - 1];
                watch[i][0] = j;
            }
            return true;
        }
        return false;
    }

    void walk(int k, double budget) {
        ++nodes;
        const double *row = tri + D * k;
        double target = goal[k];
        for (int i = k + 1; i < D; ++i) target -= row[i] * assign[i];
        const double center = target / row[k], first = std::nearbyint(center);
        int step = center >= first ? -1 : 1;
        for (int n = 0; nodes < limit && count < capacity; ++n) {
            assign[k] = first + ((n + 1) / 2) * step;
            step = -step;
            error[k] = assign[k] * row[k] - target;
            const double left = budget - error[k] * error[k];
            if (left < 0) return;
            uint64_t bad = 0, mask = 0;
            #pragma omp simd reduction(|:bad,mask)
            for (int j = 0; j < Main; ++j) {
                const double slack = residual[k+1][j] - error[k] * grad[k * Rows + j];
                residual[k][j] = slack;
                const double deficit = std::min(slack, 0.);
                bad |= deficit * deficit > left * variance[k * Rows + j];
                mask |= slack < 0 ? (uint64_t(1) << j) : 0u;
            }
            if (bad || ((mask & (mask - 1)) && !joint(k, left, mask))) continue;
            if (separated(k, left)) continue;
            if (k) walk(k - 1, left);
            else std::copy(assign, assign + D, out + D * count++);
        }
    }
};
} // namespace

extern "C" int poses(const double *tri, const double *goal, const double *grad,
                     const double *variance, const double *bias, int limit,
                     int cap, double radius, double *out, int *visits) {
    Search t{tri, goal, grad, variance, bias, limit, cap, out};
    for (int i = 0; i < D; ++i) for (int j = 0; j < Main; ++j) {
        t.rows[j][i] = grad[i * Rows + j];
        t.inv[i][j] = 1 / std::max(1e-16, variance[i * Rows + j]);
    }
    std::copy(bias, bias + Main, t.residual[D]);
    t.walk(D - 1, radius * radius);
    *visits = t.nodes;
    return t.count;
}
