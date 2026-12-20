// Separate integer replay of the radial charge certificate.
// The lookup table only predicts an angle. Each lower bound is rechecked.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <vector>

namespace {
using Int = std::int64_t;
using Wide = __int128;
constexpr Int scale = 1'000'000'000'000'000;
constexpr Int pi = 1'000'000;
constexpr Int unit = 10'000'000;
constexpr Int buckets = 65'536;
Int cos_lo[pi + 1], cos_hi[pi + 1];
int index_at[buckets + 1];

void prepare() {
    // Q-scaled bounds on one step, as in the round 13 Taylor estimates.
    constexpr Wide s = 3'141'592'653, c = 999'999'999'995'065;
    Int x = scale, y = scale, a = 0, b = 0;
    for (Int k = 0; k < pi / 2; ++k) {
        cos_lo[k] = x;
        cos_hi[k] = y;
        cos_lo[pi-k] = -y;
        cos_hi[pi-k] = -x;
        Int next_a = (a*c + x*s) / scale;
        Int next_b = (b*(c+1) + y*(s+1) + scale-1) / scale;
        x = std::max<Wide>(0, (x*c - b*(s+1)) / scale);
        y = (y*(c+1) - a*s + scale-1) / scale;
        a = next_a;
        b = next_b;
    }
    int k = pi;
    for (Int i = 0; i <= buckets; ++i) {
        while (k && Wide(cos_lo[k])*buckets < Wide(2*i-buckets)*scale) --k;
        index_at[i] = k;
    }
}

// Interpolate acos on [-1,1] with 8 fractional bits of bucket precision.
Int arc(Wide n, Wide d) {
    if (n >= d) return 0;
    if (n <= -d) return pi;
    const int pos = ((n+d)*(128*buckets)) / d;
    const int j = pos / 256;
    const int f = pos % 256;
    int k = ((256-f)*index_at[j] + f*index_at[j+1]) / 256;
    const Wide threshold = n*scale;
    while (k && Wide(cos_lo[k])*d < threshold) --k;
    while (k < pi && Wide(cos_lo[k+1])*d >= threshold) ++k;
    return k;
}

struct Ring {
    Int r, weight;
    Int half_width(Int d) const {
        if (d == 0) return r < unit ? pi : 0;
        return arc(r*r + d*d - unit*unit, 2*r*d);
    }
};

std::vector<Ring> rings;
Int radius, capacity, visited, settled, minimum = std::numeric_limits<Int>::max();

bool close_box(Int left, Int right, Int start, Int end) {
    ++visited;
    Int reach = cos_lo[std::max<Int>(0, end - pi/2)];
    if (Wide(left*left + unit*unit - radius*radius)*scale + Wide(2*unit*left)*reach > 0)
        return true;
    Int charge = 0;
    for (const auto& ring : rings) {
        if (ring.r > right+unit || ring.r+unit < left) continue;
        Int p = std::min(ring.half_width(left), ring.half_width(right));
        if (!p) continue;
        Int q = arc(Wide(cos_hi[start]) * (start < pi/2 ? right : left),
                    Wide(ring.r)*scale);
        Int direct = std::max<Int>(0, std::min(2*std::min(p,q), p+q-end));
        Int wrapped = std::max<Int>(0, p+q-(2*pi-end));
        charge += ring.weight * (direct + wrapped);
    }
    if (15*charge > capacity) {
        ++settled;
        minimum = std::min(minimum, 15*charge);
        return true;
    }
    Int dx = right-left, dy = end-start;
    if (dx <= 1 && dy <= 1) return false;
    if (dy <= 1 || dx >= 20*dy) {
        Int mid = left + dx/2;
        return close_box(left,mid,start,end) && close_box(mid,right,start,end);
    }
    Int mid = start + dy/2;
    return close_box(left,right,start,mid) && close_box(left,right,mid,end);
}
} // namespace

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    std::ifstream input(argv[1]);
    Int target, r, w, sum = 0;
    if (!(input >> target) || target != 2'834'000) return 2;
    radius = 10*target;
    while (input >> std::ws && input.peek() != EOF) {
        if (!(input >> r >> w) || r <= 0 || r >= target || r == unit/10 ||
            w <= 0 || w > 20'000'000'000LL - sum) return 2;
        rings.push_back({10*r, w});
        sum += w;
    }
    if (!input.eof() || !sum) return 2;
    capacity = 2*pi*sum;
    prepare();
    if (!close_box(0,radius,0,pi) || !settled) return 1;
    std::cout << "R in microunits " << target << " rings " << rings.size()
              << " boxes " << visited << " leaves " << settled << "\n"
              << "15 * minimum " << minimum << " > capacity " << capacity << "\n";
}
