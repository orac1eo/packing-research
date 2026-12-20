// Rank rotations by the necessary contact slack of the almost-stationary pieces.
// These scores propose phases only. Search always revisits the full contact system.
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace {
constexpr double tau = 6.283185307179586;
struct Vec { double x,y; };
struct Frame {
    double c,s;
    Vec delta(const double* p,const double* base) const {
        double x = (p[0]-base[0])*1e6, y = (p[1]-base[1])*1e6;
        double u = c*x+s*y, v = c*y-s*x;
        return {std::nearbyint(u)-u,std::nearbyint(v)-v};
    }
    Vec move(Vec err,int k,double anchor) const {
        double x=err.x+k/3-1,y=err.y+k%3-1;
        return {c*x-s*y+anchor,s*x+c*y};
    }
};
}

extern "C" void rank_frames(const double *poses,int count,double anchor,double *scores){
    const double *one=poses+3;
    for(int i=0;i<count;++i) {
        double a=one[2]-(i-3141592)*1e-6;
        Frame f{std::cos(a),std::sin(a)};
        Vec e8=f.delta(poses+24,one),e9=f.delta(poses+27,one),e2=f.delta(poses+6,one);
        double ninth=std::remainder(poses[29]-a,tau)*1e6;
        double turn=std::nearbyint(ninth)-ninth;
        double best=100;
        for(int k=0;k<9;++k){
            Vec u=f.move(e8,k,anchor);
            double s18=.760*(anchor-u.x)+.649*u.y;
            double wall=.52-.6386*u.x-.7695*u.y;
            if(s18<-.002 || wall<-.18 || s18>.9 || wall>.73) continue;
            double cost=.053*s18+.089*std::abs(wall-.14);
            if(cost>=best) continue;
            for(int l=0;l<9;++l){
                Vec v=f.move(e9,l,anchor);
                double s19=.9423*(anchor-v.x)-.3347*v.y;
                double s89=.9423*(u.x-v.x)+.3347*(u.y-v.y);
                double z=turn+std::floor((s19+.002)/.879-turn);
                if(z< -1.5 || z>1.5 || s89+.853*z<-.001) continue;
                double cost9=cost+.100*(s19-.879*z)+.103*(s89+.853*z);
                if(cost9>=best)continue;
                for(int j=0;j<9;++j){
                    Vec w=f.move(e2,j,anchor);
                    double s29=.7795*(v.x-w.x)-.6264*(v.y-w.y);
                    if(s29<-.005 || w.y>.71)continue;
                    double score=cost9+.124*s29+.120*std::abs(w.y-.37);
                    best=std::min(best,score);
                }
            }
        }
        scores[i]=best;
    }
}
