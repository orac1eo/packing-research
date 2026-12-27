// Enumerate the integer image of a rotating projected simplex.
// Each level uses bounds on the next coordinate conditional on a prefix.
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace {
constexpr int N = 9;
struct Search {
    const double* normals;
    const int* offsets;
    const int* inverse;
    int* out;
    int capacity;
    long long* nodes;
    int count = 0, angle = 0;
    int origin[N]{}, selected[N]{};
    double phase[N]{}, delta[N]{};

    void emit() {
        int* row = out + (N + 1) * count++;
        row[0] = angle;
        for (int i=0; i<N; ++i) {
            int pose = origin[i];
            for (int j=0; j<N; ++j) pose += inverse[i*N+j] * selected[j];
            row[i+1] = pose;
        }
    }

    void visit(int k) {
        ++nodes[k];
        double low = -1e8, high = 1e8;
        for (int i=offsets[k]; i<offsets[k+1]; ++i) {
            const double* a = normals + i*(N+1);
            double bound = a[N];
            for (int j=0; j<k; ++j) bound -= a[j]*delta[j];
            if (a[k]>0) high = std::min(high,bound);
            else low = std::max(low,-bound);
            if (low>high) return;
        }
        int begin = static_cast<int>(std::ceil(low-phase[k]));
        int end = static_cast<int>(std::floor(high-phase[k]));
        for (int i=begin; i<=end && count<capacity; ++i) {
            selected[k] = i;
            delta[k] = phase[k]+i;
            if (k+1<N) visit(k+1);
            else emit();
        }
    }
};
}

extern "C" int scan(int first, int end, const double* core, const int* basis, const int* inverse,
                    const double* planes, const int* offsets, int* out, int capacity,
                    long long* nodes) {
    Search s{planes,offsets,inverse,out,capacity,nodes};
    for (int a=first; a<end && s.count<capacity; ++a) {
        s.angle=a;
        double raw[N];
        const double c=std::cos(a*1e-6), t=std::sin(a*1e-6);
        for(int i=0;i<8;i+=2) {
            raw[i]=c*core[i]-t*core[i+1];
            raw[i+1]=t*core[i]+c*core[i+1];
        }
        raw[8]=std::remainder(a+core[8],6283185.307179586476925);
        for(int j=0;j<N;++j) s.origin[j]=static_cast<int>(std::nearbyint(raw[j]));
        for(int i=0;i<N;++i) {
            s.phase[i]=0;
            for(int j=0;j<N;++j) s.phase[i]+=basis[i*N+j]*(s.origin[j]-raw[j]);
        }
        s.visit(0);
    }
    return s.count;
}
