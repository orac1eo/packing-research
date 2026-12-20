// Four different assignments of the fixed part of the contact graph per angle.
#include "../r15/profile.cpp"

namespace {
constexpr double ceiling = 0.192;
constexpr int slots = 4;

void insert(double *out, double price, int a, int b, int c, int q, int tilt) {
    int j = slots - 1;
    while (j && price < out[6 * (j - 1)]) {
        std::copy_n(out + 6 * (j - 1), 6, out + 6 * j);
        --j;
    }
    double *item = out + 6 * j;
    item[0] = price;
    item[1] = a; item[2] = b; item[3] = c;
    item[4] = q; item[5] = tilt;
}

void collect(int angle, const double *p, const Contact *rows, const double *dual, double *out) {
    for (int j = 0; j < slots; ++j) out[6 * j] = ceiling;
    const double &cut = out[6 * (slots - 1)];
    const double t = p[5] - angle * 1e-6, c = std::cos(t), s = std::sin(t);
    const double u = std::remainder(p[29] - t, 6.28318530717958647693) * 1e6;
    const double turn = std::nearbyint(u) - u;
    Offset patch[4][25];
    int count[4]{};
    constexpr int body[4] = {2, 8, 11, 9};
    for (int i = 0; i < 4; ++i) {
        const double *v = p + 3 * body[i];
        double dx = (v[0] - p[3]) * 1e6, dy = (v[1] - p[4]) * 1e6;
        double x = c * dx + s * dy, y = c * dy - s * dx;
        double ax = std::nearbyint(x) - x, ay = std::nearbyint(y) - y;
        for (int k = 0; k < 25; ++k) {
            double a = ax + k / 5 - 2, b = ay + k % 5 - 2;
            Point z{c * a - s * b, s * a + c * b};
            double cost = i == 1 || i == 2 ? rows[4 + i].price(z) : 0;
            if (cost >= ceiling) continue;
            double wall = i == 3 ? 0 : rows[i+2].rhs - rows[i+2].normal.dot(z);
            patch[i][count[i]++] = {z, wall, cost, k};
        }
    }
    for (int q = 0; q < count[3]; ++q) {
        Point center = patch[3][q].pos;
        Offset sides[2][25];
        int sizes[2]{};
        for (int i = 0; i < 2; ++i) {
            for (int j = 0; j < count[2*i]; ++j) {
                auto v = patch[2*i][j];
                v.pair += rows[10-i].price(v.pos - center);
                if (v.pair < cut) sides[i][sizes[i]++] = v;
            }
        }
        if (!sizes[0] || !sizes[1]) continue;
        for (int dt = -2; dt <= 2; ++dt) {
            double fixed = rows[7].price(center, turn + dt);
            if (fixed >= cut) continue;
            for (int j = 0; j < count[1]; ++j) {
                const auto &eight = patch[1][j];
                double cost = fixed + eight.pair + rows[8].price(eight.pos-center, turn + dt);
                if (cost >= cut) continue;
                for (int a = 0; a < sizes[0]; ++a) {
                    const auto &two = sides[0][a];
                    if (cost + two.pair >= cut) continue;
                    for (int b = 0; b < sizes[1]; ++b) {
                        const auto &eleven = sides[1][b];
                        double loss = cost + two.pair + eleven.pair;
                        if (loss >= cut) continue;
                        double walls = 0;
                        for (int k = 0; k < 6; ++k) {
                            const double *d = dual + 4*k;
                            walls = std::max(walls, d[0] + d[1]*two.wall + d[2]*eight.wall + d[3]*eleven.wall);
                            if (loss + walls >= cut) break;
                        }
                        if (loss + walls < cut)
                            insert(out, loss + walls, two.choice, eight.choice, eleven.choice, q, dt);
                    }
                }
            }
        }
    }
}
}

extern "C" void four(int first, int count, const double *pose, const double *data,
                     const double *dual, double *out) {
    Contact rows[11];
    for (int i = 0; i < 11; ++i) {
        const double *d = data + 5*i;
        rows[i] = {{d[0],d[1]},d[2],d[3],d[4]};
    }
    for (int i = 0; i < count; ++i) collect(first+i,pose,rows,dual,out+24*i);
}
