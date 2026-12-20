// Scan one grid coordinate, then intersect a line with the target circle.
// All lengths except the input target radius are measured in millionths.
#include <algorithm>
#include <cmath>

extern "C" int scan(const double *data, int n, double radius, int limit,
                    int *output, int capacity) {
    int count = 0;
    const double rho = (radius - 1) * 1e6;
    for (int i = 0; i < n; ++i) {
        // Two centers at distance rho from 2 and 11. Choose the nearer origin.
        const double *p = data + 6*i;
        double mx = (p[0]+p[4])/2, my = (p[1]+p[5])/2;
        double u = (p[1]-p[5])/2, v = (p[4]-p[0])/2;
        double h2 = rho*rho/(u*u+v*v) - 1;
        if (!(h2 > 0)) return -1;
        double h = std::copysign(std::sqrt(h2), -mx*u-my*v);
        double center[2] = {mx + u*h, my + v*h};
        const double *q = p + 2;
        // Sweep along the dominant tangent component for good conditioning.
        int a = std::abs(q[0]-center[0]) > std::abs(q[1]-center[1]);
        int b = 1-a;
        for (int k = -limit; k <= limit; ++k) {
            double x = q[a] + k - center[a];
            double y = center[b] + std::copysign(std::sqrt(rho*rho-x*x), q[b]-center[b]);
            double near = std::nearbyint(y);
            // Loose prefilter. Recompute circumradii from integers in Python.
            if (std::abs(y-near) > 0.00002) continue;
            if (count >= capacity) return -2;
            output[3*count] = i;
            output[3*count+1+a] = k;
            output[3*count+1+b] = static_cast<int>(near - q[b]);
            ++count;
        }
    }
    return count;
}
