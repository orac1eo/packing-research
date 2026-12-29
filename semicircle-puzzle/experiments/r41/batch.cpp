// Round 38 residual test with contiguous gradient rows and batched invocation.
// The vector loop uses AVX2 on x86 and falls back to scalar comparisons elsewhere.
#ifdef __AVX2__
#include <immintrin.h>
#endif
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace {
constexpr int Dim=31, Rows=85, Joint=40, Pairs=30;
struct Node {
    double slack[Rows];
    double x, y;
};

struct Search {
    const double *r, *goal, *grad, *mode, *quad, *reserve;
    int limit, capacity;
    double radius2, *out;
    int count=0, nodes=0;
    double values[Dim], variance[Dim][Rows], inverse[Dim][Joint];
    double partial_norm[Dim], joint[Joint][Dim];
    Node state[Dim+1];

    // Any unassigned residual with squared norm <= budget moves (x,y)
    // by at most reach. Bound its effect on z^T H z by expansion at z.
    bool curved(int k, double budget, const Node &s) const {
        const double reach=std::sqrt(partial_norm[k]*budget);
        const double norm2=s.x*s.x+s.y*s.y;
        if (norm2>radius2 && std::sqrt(norm2)>std::sqrt(radius2)+reach) return false;
        if (k>8) return true;
        for (int j=0;j<Pairs;++j) {
            const double *h=quad+5*j;
            const double u=h[0]*s.x+h[1]*s.y, v=h[1]*s.x+h[2]*s.y;
            const double cost=u*s.x+v*s.y;
            // Reserve h[4] is already included in the linear slack.
            const double shortfall=cost+h[4]-s.slack[j]-h[3]*reach*reach;
            if (shortfall<=0) continue;
            if (shortfall>std::sqrt(budget*variance[k][j])+2*reach*std::hypot(u,v)) return false;
        }
        return true;
    }

    bool possible(int k,double delta,double budget) {
        const auto &parent=state[k+1];
        auto &s=state[k];
        const double *g=grad+k*Rows;
        uint64_t mask=0;
        int col=0;
#ifdef __AVX2__
        const auto zero=_mm256_setzero_pd();
        const auto factor=_mm256_set1_pd(delta), left=_mm256_set1_pd(budget);
        for(;col+4<=Rows;col+=4) {
            const auto old=_mm256_loadu_pd(parent.slack+col);
            const auto move=_mm256_loadu_pd(g+col);
            const auto gap=_mm256_sub_pd(old,_mm256_mul_pd(factor,move));
            _mm256_storeu_pd(s.slack+col,gap);
            const auto negative=_mm256_cmp_pd(gap,zero,_CMP_LT_OQ);
            const auto cap=_mm256_mul_pd(left,_mm256_loadu_pd(variance[k]+col));
            const auto exceeds=_mm256_cmp_pd(_mm256_mul_pd(gap,gap),cap,_CMP_GT_OQ);
            if(_mm256_movemask_pd(_mm256_and_pd(negative,exceeds))) return false;
            if(col<Joint) mask|=uint64_t(_mm256_movemask_pd(negative))<<col;
        }
#endif
        for(;col<Rows;++col) {
            const double gap=s.slack[col]=parent.slack[col]-delta*g[col];
            if(gap<0) {
                if(gap*gap>budget*variance[k][col]) return false;
                if(col<Joint) mask|=uint64_t(1)<<col;
            }
        }
        if(mask & (mask-1)) {
            double d[Dim]{}, need=0;
            while(mask) {
                int j=__builtin_ctzll(mask);
                mask&=mask-1;
                const double weight=-s.slack[j]*inverse[k][j];
                need-=weight*s.slack[j];
                for(int i=0;i<k;++i) d[i]+=weight*joint[j][i];
            }
            double length=0;
            for(int i=0;i<k;++i) length+=d[i]*d[i];
            if(need*need>budget*length*(1+1e-11)+1e-26) return false;
        }
        s.x=parent.x+delta*mode[2*k];
        s.y=parent.y+delta*mode[2*k+1];
        return curved(k,budget,s);
    }

    void walk(int k,double remaining) {
        ++nodes;
        double t=goal[k];
        for(int i=k+1;i<Dim;++i) t-=r[k*Dim+i]*values[i];
        const double center=t/r[k*Dim+k], first=std::nearbyint(center);
        int direction=center>=first?1:-1;
        for(int i=0;nodes<limit && count<capacity;++i) {
            values[k]=first+((i+1)/2)*direction;
            if(i) direction=-direction;
            const double delta=r[k*Dim+k]*values[k]-t;
            const double left=remaining-delta*delta;
            // A depth cap affects this prefix only. Descendants still have
            // the full remaining budget, including the reserved amount.
            if(left<reserve[k]) return;
            if(!possible(k,delta,left)) continue;
            if(k) walk(k-1,left);
            else std::copy_n(values,Dim,out+Dim*count++);
        }
    }
};
}

static int curved(const double* r,const double* goal,const double* grad,
                      const double* bias,const double* mode,const double* quad,
                      int limit,int capacity,double radius,double trust,double* out,int* visits,
                      const double* reserve) {
    Search tree{r,goal,grad,mode,quad,reserve,limit,capacity,trust*trust,out};
    auto &root=tree.state[Dim];
    root.x=mode[2*Dim];
    root.y=mode[2*Dim+1];
    double xx=0,xy=0,yy=0;
    for(int i=0;i<Dim;++i) {
        tree.partial_norm[i]=.5*(xx+yy+std::hypot(xx-yy,2*xy));
        const double x=mode[2*i],y=mode[2*i+1];
        xx+=x*x; xy+=x*y; yy+=y*y;
        for(int j=0;j<Rows;++j) {
            const double z=i?grad[(i-1)*Rows+j]:0;
            const double v=tree.variance[i][j]=i?tree.variance[i-1][j]+z*z:0;
            if(j<Joint) {
                tree.inverse[i][j]=1/std::max(1e-16,v);
                tree.joint[j][i]=grad[i*Rows+j];
            }
        }
    }
    for(int j=0;j<Rows;++j) root.slack[j]=bias[j]+(j<Pairs?quad[5*j+4]:0);
    tree.walk(Dim-1,radius*radius);
    *visits=tree.nodes;
    return tree.count;
}

// Store surviving vectors consecutively and return per-task counts. The caller
// reserves exactly capacity rows per task, including capped trees.
extern "C" int batch(int count, const double *r, const double *goal,
                     const double *grad, const double *bias, const double *mode,
                     const double *quad,int limit,int capacity,double radius,
                     double trust,double *out,int *counters,const double *reserve) {
    int size=0;
    for(int i=0;i<count;++i) {
        const int n=curved(r+i*Dim*Dim,goal+i*Dim,grad+i*Rows*Dim,bias+i*Rows,
                           mode+i*(Dim+1)*2,quad,limit,capacity,radius,trust,
                           out+size*Dim,counters+2*i,reserve);
        counters[2*i+1]=n;
        size+=n;
    }
    return size;
}
