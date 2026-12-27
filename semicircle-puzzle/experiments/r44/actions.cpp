// The four actions are B^v A^u. Only their relative actions enter pair loss.
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace {
constexpr int N = 15;
constexpr int L = 4;
using Cost = double[N][L];
struct Search {
    const double *table[6];
    int labels;
    int choice[N]{};
    double loss[N][L][N][L]{};
    Cost partial[N + 1]{};
    double best;
    int winner = -1;
    std::int64_t nodes = 0;

    void prepare() {
        for (int i = 0; i < N; ++i)
            for (int j = i + 1; j < N; ++j)
                for (int p = 0; p < labels; ++p)
                    for (int q = 0; q < labels; ++q) {
                        int t = (p ^ q) < 2 ? (p ^ q) : 2 + (p % 2) * 2 + q % 2;
                        double d = t ? std::min(0., table[t][i * N + j]) : 0.;
                        loss[i][p][j][q] = d * d;
                    }
    }

    void visit(int i, double spent, unsigned seen, bool conflict) {
        ++nodes;
        if (i == N) {
            if (labels == 4 && (!conflict || __builtin_popcount(seen) < 3)) return;
            int mask = 0, sizes[L]{};
            for (int j = 0; j < N; ++j) {
                mask |= choice[j] << (2 * j);
                ++sizes[choice[j]];
            }
            if (*std::max_element(sizes, sizes + labels) > N - 3) return;
            best = spent;
            winner = mask;
            return;
        }
        for (int p = 0; p < (i == 0 ? 1 : labels); ++p) {
            double next = spent + partial[i][i][p];
            if (next >= best) continue;
            double bound = next;
            for (int j = i + 1; j < N && bound < best; ++j) {
                double cheapest = best;
                for (int q = 0; q < labels; ++q) {
                    auto &v = partial[i + 1][j][q];
                    v = partial[i][j][q] + loss[i][p][j][q];
                    cheapest = std::min(cheapest, v);
                }
                bound += cheapest;
            }
            if (bound >= best) continue;
            choice[i] = p;
            bool crossed = conflict;
            for (int j = 0; !crossed && j < i; ++j)
                crossed = ((choice[j] ^ p) & 1) && table[1][j * N + i] < -0.025;
            visit(i + 1, next, seen | (1u << p), crossed);
        }
    }
};
}  // namespace

extern "C" void minimize(int n, int a, int labels, double limit, const double *ref,
                         const double *rot, int *code, double *scores, std::int64_t *nodes) {
    for (int b = 0; b < (labels == 2 ? 1 : n); ++b) {
        auto slice = [n](const double *src, int k) { return src + (k + n) % n * N * N; };
        Search tree{{nullptr, slice(ref, a), slice(ref, b), slice(rot, b - a),
                     slice(rot, a - b), slice(ref, 2 * a - b)}, labels};
        tree.best = limit;
        tree.prepare();
        tree.visit(0, 0., 0, false);
        scores[b] = tree.best;
        code[b] = tree.winner;
        nodes[b] = tree.nodes;
    }
}
