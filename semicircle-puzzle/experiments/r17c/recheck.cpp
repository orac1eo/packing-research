// Independent finite-domain checker using prefix masks of sorted projections.
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using Mask = std::bitset<729>;
using Value = std::int64_t;
using Pose = std::array<Value, 3>;
using Domains = std::array<Mask, 15>;

struct Term {
    int body;
    std::vector<Value> levels;
    std::vector<Mask> prefix;
    Value minimum(const Mask &options) const {
        // Find the first nonempty intersection with any prefix.
        size_t lo = 0, hi = levels.size() - 1;
        while (lo < hi) {
            size_t mid = (lo + hi) / 2;
            if ((options & prefix[mid]).any()) hi = mid;
            else lo = mid + 1;
        }
        return levels[lo];
    }
    Mask allowed(Value limit) const {
        auto end = std::upper_bound(levels.begin(), levels.end(), limit);
        assert(end != levels.begin());
        return prefix[end - levels.begin() - 1];
    }
};

struct Constraint {
    Value cap;
    std::vector<Term> terms;
    std::uint32_t touched;
};
std::vector<Constraint> rows;
std::uint64_t count_nodes;

bool feasible(Domains choices, std::uint32_t changed) {
    ++count_nodes;
    while (changed) {
        std::uint32_t pending = 0;
        for (const auto &row : rows) {
            if (!(row.touched & changed)) continue;
            Value low[15], slack = row.cap;
            for (const auto &t : row.terms) {
                low[t.body] = t.minimum(choices[t.body]);
                slack -= low[t.body];
            }
            if (slack < 0) return false;
            for (const auto &t : row.terms) {
                Mask &m = choices[t.body];
                Mask keep = m & t.allowed(slack + low[t.body]);
                if (keep != m) {
                    assert(keep.any());
                    m = keep;
                    pending |= 1u << t.body;
                }
            }
        }
        changed = pending;
    }
    int body = -1;
    for (int i = 0; i < 15; ++i) {
        if (choices[i].count() > 1 && (body == -1 || choices[i].count() < choices[body].count()))
            body = i;
    }
    if (body == -1) return true;
    Mask left;
    Mask whole = choices[body];
    auto remaining = whole.count() / 2;
    for (size_t i = 0; remaining; ++i) {
        if (whole[i]) {
            left.set(i);
            --remaining;
        }
    }
    choices[body] = left;
    if (feasible(choices, 1u << body)) return true;
    choices[body] = whole ^ left;
    return feasible(choices, 1u << body);
}

int main() {
    Domains options;
    std::array<std::vector<Pose>, 15> poses;
    for (int i = 0; i < 15; ++i) {
        int a, b, c;
        if (!(std::cin >> a >> b >> c) || std::min({a,b,c}) < 0 || std::max({a,b,c}) > 4)
            return 2;
        for (int x = -a; x <= a; ++x)
            for (int y = -b; y <= b; ++y)
                for (int t = -c; t <= c; ++t) {
                    options[i].set(poses[i].size());
                    poses[i].push_back({x, y, t});
                }
    }
    int n;
    while (std::cin >> n) {
        Constraint row{};
        if (!(std::cin >> row.cap) || n < 1 || n > 3) return 2;
        for (int j = 0; j < n; ++j) {
            Term t;
            Value x, y, h;
            if (!(std::cin >> t.body >> x >> y >> h) || t.body < 0 || t.body >= 15) return 2;
            assert(!(row.touched & (1u << t.body)));
            row.touched |= 1u << t.body;
            std::vector<std::pair<Value, size_t>> order;
            for (auto p : poses[t.body]) {
                Value score = x*p[0] + y*p[1] + h*p[2];
                order.emplace_back(score, order.size());
            }
            std::sort(order.begin(), order.end());
            Mask current;
            for (auto [score, idx] : order) {
                current.set(idx);
                if (t.levels.empty() || t.levels.back() != score) {
                    t.levels.push_back(score);
                    t.prefix.push_back(current);
                } else t.prefix.back() = current;
            }
            row.terms.push_back(std::move(t));
        }
        rows.push_back(std::move(row));
    }
    if (!std::cin.eof()) return 2;
    bool result = feasible(options, 32767);
    std::cout << count_nodes << " " << result << "\n";
}
