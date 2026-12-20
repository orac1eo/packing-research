// Canonical six-decimal phase projection. Separate from all scoring code.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

extern "C" void grid_csp_solve(
    std::size_t, int, int, int, const double*, const int*, const double*,
    const double*, const double*, int, int*);

namespace {
constexpr int N = 15;
constexpr int K = 27;
constexpr double Scale = 1e6;
constexpr double Tau = 6.28318530717958647693;
using Triple = std::array<double, 3>;

inline double project(const Triple& x, const double* coeff) {
    return x[0] * coeff[0] + x[1] * coeff[1] + x[2] * coeff[2];
}
}  // namespace

// The Python side validates array shapes and types before entering this kernel.
extern "C" int project_block(
    int count, const double* phases, const double* poses, int m, const int* edges,
    const double* a, const double* b, const double* limits,
    int nw, const int* ids, const double* grad, const double* offsets,
    double ceiling, int nodes, int* hit, double* result) {
    std::vector<double> left(K*m), right(K*m);
    std::array<Triple, N*K> delta;
    std::array<Triple, N> base;
    std::array<double, N*K> cost;
    std::array<int, N> chosen;
    int found = 0;
    for (int z = 0; z < count; ++z) {
        const double* phase = phases + 3*z;
        const double angle = (phase[2]-0.5)*Tau;
        const double c = std::cos(angle), s = std::sin(angle);
        for (int i = 0; i < N; ++i) {
            const double* p = poses + 3*i;
            const double x = (c*p[0]+s*p[1])*Scale + (phase[0]-0.5);
            const double y = (c*p[1]-s*p[0])*Scale + (phase[1]-0.5);
            const double t = std::remainder(p[2]-angle, Tau)*Scale;
            base[i] = {std::nearbyint(x)-1, std::nearbyint(y)-1, std::nearbyint(t)-1};
            for (int k = 0; k < K; ++k) {
                const double u = base[i][0]+k/9-x, v = base[i][1]+k/3%3-y;
                const double theta = base[i][2]+k%3;
                delta[i*K+k] = {c*u-s*v, s*u+c*v, theta-t};
                // No full-turn representatives. Even the serialized branch
                // endpoints must stay inside the signed principal interval.
                cost[i*K+k] = std::abs(theta) > 3141592 ? 1e6 : -100.;
            }
        }
        for (int j=0; j<nw; ++j) {
            for (int k=ids[j]*K; k<(ids[j]+1)*K; ++k) {
                double wall = offsets[j]+project(delta[k],grad+3*j);
                cost[k] = wall > ceiling ? 1e6 : std::max(cost[k],wall);
            }
        }
        for (int j=0; j<m; ++j) {
            const int first = K*edges[2*j], second = K*edges[2*j+1];
            for (int k=0; k<K; ++k) {
                left[j*K+k] = project(delta[first+k],a+3*j);
                right[j*K+k] = project(delta[second+k],b+3*j);
            }
        }
        grid_csp_solve(1,N,K,m,cost.data(),edges,left.data(),right.data(),
                       limits,nodes,chosen.data());
        if (chosen[0]<0) continue;
        hit[found]=z;
        for (int i=0;i<N;++i) {
            int k=chosen[i];
            double* row=result+3*(found*N+i);
            row[0]=(base[i][0]+k/9)/Scale;
            row[1]=(base[i][1]+k/3%3)/Scale;
            row[2]=(base[i][2]+k%3)/Scale;
        }
        ++found;
    }
    return found;
}
