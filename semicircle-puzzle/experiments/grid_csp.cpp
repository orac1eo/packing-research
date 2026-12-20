// Bounded minimax search for additive pair constraints over small choice sets.
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace {

using Mask = std::uint32_t;
constexpr int MAX_SHAPES = 32;
constexpr double FORBIDDEN = 1e6;
using Domains = std::array<Mask, MAX_SHAPES>;

int first(Mask bits) { return __builtin_ctz(bits); }
int count(Mask bits) { return __builtin_popcount(bits); }
Mask bit(int choice) { return Mask{1} << choice; }

struct Arc {
    int neighbor;
    int edge;
    bool forward;
};

struct Graph {
    std::array<std::vector<Arc>, MAX_SHAPES> arcs;
    Graph(const int* pairs, int m) {
        for (int e = 0; e < m; ++e) {
            int i = pairs[2 * e];
            int j = pairs[2 * e + 1];
            arcs[i].push_back({j, e, true});
            arcs[j].push_back({i, e, false});
        }
    }
};

struct Search {
    const Graph& graph;
    int n, k;
    const double* cost;
    const double* left;
    const double* right;
    const double* limits;
    int* result;
    int remaining;
    double best = FORBIDDEN;

    // Filter a neighboring domain against the minimum of the changed domain.
    // For an additive inequality, every remaining choice then has a support.
    bool propagate(Domains& domains, Mask pending) const {
        while (pending) {
            int i = first(pending);
            pending &= pending - 1;
            for (const Arc& arc : graph.arcs[i]) {
                const double* a = (arc.forward ? left : right) + arc.edge * k;
                const double* b = (arc.forward ? right : left) + arc.edge * k;
                double minimum = std::numeric_limits<double>::infinity();
                for (Mask bits = domains[i]; bits; bits &= bits - 1) {
                    double value = a[first(bits)];
                    if (value < minimum) minimum = value;
                }
                int j = arc.neighbor;
                Mask keep = domains[j];
                for (Mask bits = keep; bits; bits &= bits - 1) {
                    int choice = first(bits);
                    // Use the original addition, preserving the caller's exact
                    // floating-point inequality at the boundary.
                    if (minimum + b[choice] > limits[arc.edge]) {
                        keep &= ~bit(choice);
                    }
                }
                if (!keep) return false;
                if (keep != domains[j]) {
                    domains[j] = keep;
                    pending |= bit(j);
                }
            }
        }
        return true;
    }

    bool restrict_cost(Domains& domains, Mask& pending) const {
        for (int i = 0; i < n; ++i) {
            Mask keep = domains[i];
            for (Mask bits = keep; bits; bits &= bits - 1) {
                int choice = first(bits);
                if (!(cost[i * k + choice] < best)) keep &= ~bit(choice);
            }
            if (!keep) return false;
            if (keep != domains[i]) {
                domains[i] = keep;
                pending |= bit(i);
            }
        }
        return true;
    }

    void dfs(Domains domains, Mask pending) {
        if (remaining == 0) return;
        --remaining;
        if (!restrict_cost(domains, pending) || !propagate(domains, pending)) return;

        int branch = -1;
        int smallest = k + 1;
        for (int i = 0; i < n; ++i) {
            int size = count(domains[i]);
            if (size > 1 && (size < smallest ||
                (size == smallest && graph.arcs[i].size() > graph.arcs[branch].size()))) {
                branch = i;
                smallest = size;
            }
        }
        if (branch == -1) {
            double objective = -std::numeric_limits<double>::infinity();
            for (int i = 0; i < n; ++i) {
                int choice = first(domains[i]);
                double value = cost[i * k + choice];
                if (value > objective) objective = value;
            }
            if (objective < best) {
                best = objective;
                for (int i = 0; i < n; ++i) result[i] = first(domains[i]);
            }
            return;
        }

        const double* unary = cost + branch * k;
        Mask alternatives = domains[branch];
        while (alternatives && remaining) {
            int choice = first(alternatives);
            for (Mask bits = alternatives; bits; bits &= bits - 1) {
                int other = first(bits);
                if (unary[other] < unary[choice]) choice = other;
            }
            if (!(unary[choice] < best)) break;
            alternatives &= ~bit(choice);
            Domains trial = domains;
            trial[branch] = bit(choice);
            dfs(trial, bit(branch));
        }
    }

    void run() {
        Domains domains{};
        Mask all = k == 32 ? ~Mask{0} : bit(k) - 1;
        for (int i = 0; i < n; ++i) {
            result[i] = -1;
            domains[i] = all;
        }
        dfs(domains, n == 32 ? ~Mask{0} : bit(n) - 1);
    }
};

}  // namespace

extern "C" void grid_csp_solve(
    std::size_t batch, int n, int k, int m, const double* cost, const int* pairs,
    const double* left, const double* right, const double* limits, int max_nodes,
    int* result
) {
    Graph graph(pairs, m);
    for (std::size_t b = 0; b < batch; ++b) {
        Search search{
            graph, n, k, cost + b * n * k, left + b * m * k, right + b * m * k,
            limits, result + b * n, max_nodes
        };
        search.run();
    }
}
