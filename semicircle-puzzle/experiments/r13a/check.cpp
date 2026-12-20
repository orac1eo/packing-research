// Integer lower certificate for the angular budget of every contained half disk.
// The libm call proposes an index only. An integer inequality certifies it.
#include <algorithm>

#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

using I = std::int64_t;
using Wide = __int128;
constexpr I Q = 1000000000000000LL;
constexpr I L = 1000000;  // angle unit pi/L
constexpr I U = 10000000; // distance unit 1/U

namespace {
I lower[L+1], upper[L+1];

void cosine_table() {
    // Bounds on Q times sin(pi/L) and cos(pi/L), from the Taylor inequalities.
    constexpr Wide s = 3141592653LL, c = 999999999995065LL;
    I lo = Q, hi = Q, a = 0, b = 0;
    for (I i=0; i<=L/2; ++i) {
        lower[i] = lo;
        upper[i] = hi;
        lower[L-i] = -hi;
        upper[L-i] = -lo;
        const I next_lo = std::max<I>(0, (lo*c - b*(s+1))/Q);
        const I next_hi = (hi*(c+1) - a*s + Q-1)/Q;
        const I next_a = (a*c + lo*s)/Q;
        const I next_b = (b*(c+1) + hi*(s+1) + Q-1)/Q;
        lo = next_lo;
        hi = next_hi;
        a = next_a;
        b = next_b;
    }
    lower[L/2] = upper[L/2] = 0;
}

I angle(Wide numerator, Wide denominator) {
    // Lower bound on acos(clamp(numerator/denominator)) in angular units.
    if (numerator >= denominator) return 0;
    if (numerator <= -denominator) return L;
#ifdef INTEGER_ONLY
    // No ordering assumption is needed for soundness. Each accepted lower
    // endpoint passes the same integer test as the accelerated path.
    I lo = 0, hi = L;
    while (hi - lo > 1) {
        const I mid = (lo + hi)/2;
        if (Wide(lower[mid])*denominator >= numerator*Q) lo = mid;
        else hi = mid;
    }
    return lo;
#else
    double x = double(numerator)/double(denominator);
    I k = std::clamp<I>(I(std::acos(x)*(L/3.141592653589793)),0,L);
    while (k>0 && Wide(lower[k])*denominator < numerator*Q) --k;
    return k;
#endif
}

I disk(I r, I d) {
    if (d==0) return r<U ? L : 0;
    return angle(r*r+d*d-U*U,2*r*d);
}

struct Ring { I r, w; };
std::vector<Ring> rings;
I radius, total = 0, boxes = 0, leaves = 0, fails = 0;
I smallest = INT64_MAX;

void check(I d, I e, I a, I b) {
    ++boxes;
    // Admissible box [d,e] x [a,b]. The farthest allowed direction
    // is radial or a diameter endpoint. Its reach decreases with angle.
    I reach = b <= L/2 ? Q : lower[b-L/2];
    if (Wide(d*d+U*U-radius*radius)*Q + Wide(2*d*U)*reach > 0) return;
    I sum = 0;
    for (Ring ring : rings) {
        I r = ring.r;
        if (r>e+U || d>r+U) continue;
        I beta = std::min(disk(r,d),disk(r,e));
        if (!beta) continue;
        // The denominator is fixed, so maximize d*cos(alpha) on the box.
        I gamma = angle(Wide(upper[a])*(upper[a]>=0 ? e : d), Wide(Q)*r);
        // Intersection length of two arcs, including the wrap component.
        I one = std::min({2*beta,2*gamma,beta+gamma-b});
        I two = beta+gamma+b-2*L;
        sum += ring.w*(std::max<I>(0,one) + std::max<I>(0,two));
    }
    if (15*sum > 2*L*total) {
        smallest=std::min(smallest,sum);
        ++leaves;
        return;
    }
    if (e-d<=1 && b-a<=1) {
        if (++fails<=5) std::cerr<<"unresolved "<<d<<" "<<a<<" "<<double(sum)/(2*L*total)<<"\n";
        if (fails>=5) throw std::runtime_error("Incomplete certificate");
        return;
    }
    if (e-d>1 && (b-a<=1 || e-d >= 20*(b-a))) {
        I mid=(d+e)/2;
        check(d,mid,a,b);
        check(mid,e,a,b);
    } else {
        I mid=(a+b)/2;
        check(d,e,a,mid);
        check(d,e,mid,b);
    }
}
} // namespace

int main(int argc, char** argv) {
    if (argc!=2) return 2;
    std::ifstream file(argv[1]);
    I target=0, r, weight;
    if (!(file>>target) || target<2700000 || target>3000000) return 2;
    radius=10*target;
    while (file >> std::ws && file.peek()!=EOF) {
        if (!(file>>r>>weight)) return 2;
        if (r<=0 || r==1000000 || r>=target || weight<=0 || weight>20000000000LL-total) return 2;
        rings.push_back({10*r,weight});
        total+=weight;
    }
    if (!file.eof() || !total) return 2;
    cosine_table();
    try { check(0,radius,0,L); }
    catch (const std::runtime_error&) { return 1; }
    if (fails || !leaves) return 1;
    std::cout<<"R in microunits "<<target<<" rings "<<rings.size()
             <<" boxes "<<boxes<<" leaves "<<leaves<<"\n"
             <<"15 * minimum "<<15*smallest<<" > capacity "<<2*L*total<<"\n";
}
