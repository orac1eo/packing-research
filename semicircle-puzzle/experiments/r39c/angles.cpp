// Apply the round 24 selector to arbitrary signed angles, without an interval scan.
#include "../r24/four.cpp"

extern "C" void selected(const int *angles, int count, const double *pose, const double *data,
                         const double *dual, double *out) {
    Contact rows[11];
    for (int i = 0; i < 11; ++i) {
        const auto *d = data + 5 * i;
        rows[i] = {{d[0], d[1]}, d[2], d[3], d[4]};
    }
    for (int i = 0; i < count; ++i) {
        collect(angles[i], pose, rows, dual, out + 6 * slots * i);
    }
}
