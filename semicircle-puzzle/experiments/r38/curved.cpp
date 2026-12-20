// Enumerate triangular coordinates with a two-dimensional quadratic correction.
// The linear part is the joint residual test of round 27, specialized to 31 integers.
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
    const double *r, *goal, *grad, *mode, *quad;
    int limit, capacity;
    double radius2, *out;
    int count=0, nodes=0;
    double values[Dim], variance[Dim][Rows], inverse[Dim][Joint];
    double partial_norm[Dim];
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
        for(int j=0;j<Rows;++j) {
            const double gap=s.slack[j]=parent.slack[j]-delta*g[j];
            if(gap<0) {
                if(gap*gap>budget*variance[k][j]) return false;
                if(j<Joint) mask|=uint64_t(1)<<j;
            }
        }
        if(mask & (mask-1)) {
            double d[Dim]{}, need=0;
            while(mask) {
                int j=__builtin_ctzll(mask);
                mask&=mask-1;
                const double weight=-s.slack[j]*inverse[k][j];
                need-=weight*s.slack[j];
                for(int i=0;i<k;++i) d[i]+=weight*grad[i*Rows+j];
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
            if(left<0) return;
            if(!possible(k,delta,left)) continue;
            if(k) walk(k-1,left);
            else std::copy_n(values,Dim,out+Dim*count++);
        }
    }
};
}

extern "C" int curved(const double* r,const double* goal,const double* grad,
                      const double* bias,const double* mode,const double* quad,
                      int limit,int capacity,double radius,double trust,double* out,int* visits) {
    Search tree{r,goal,grad,mode,quad,limit,capacity,trust*trust,out};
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
            if(j<Joint) tree.inverse[i][j]=1/std::max(1e-16,v);
        }
    }
    for(int j=0;j<Rows;++j) root.slack[j]=bias[j]+(j<Pairs?quad[5*j+4]:0);
    tree.walk(Dim-1,radius*radius);
    *visits=tree.nodes;
    return tree.count;
}
