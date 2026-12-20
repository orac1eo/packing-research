// Search an extended strip along the inexpensive (1,11) slack direction.
#include "../r15/profile.cpp"

namespace {
constexpr double cap = .165;
struct Choice {
    double wall, price;
    int x, y;
};

struct Frame {
    double c, s;
    Point phase[4];

    Point error(int body, int x, int y) const {
        double a = phase[body].x+x, b = phase[body].y+y;
        return {c*a-s*b, s*a+c*b};
    }
    Point offset(int body, double x, double y) const {
        return {std::nearbyint(c*x+s*y-phase[body].x),
                std::nearbyint(c*y-s*x-phase[body].y)};
    }
};

void scan_angle(double angle, const double *p, const Contact *rows,
                const double *dual, double *best) {
    const double t = p[5]-angle*1e-6;
    Frame f{std::cos(t),std::sin(t),{}};
    constexpr int ids[4]={2,8,11,9};
    for(int i=0;i<4;++i) {
        double x=(p[3*ids[i]]-p[3])*1e6, y=(p[3*ids[i]+1]-p[4])*1e6;
        double a=f.c*x+f.s*y,b=f.c*y-f.s*x;
        f.phase[i]={std::nearbyint(a)-a,std::nearbyint(b)-b};
    }
    double a=std::remainder(p[29]-t, 6.28318530717958647693)*1e6;
    double tilt=std::nearbyint(a)-a;
    best[0]=cap;
    // Body 8 lies in a narrow region even when the other three centers move.
    Choice eight[49];
    Point pos8[49];
    int m=0;
    for(int x=-3;x<=3;++x) for(int y=-3;y<=3;++y) {
        Point r=f.error(1,x,y);
        double cost=rows[5].price(r);
        if(cost>=cap) continue;
        pos8[m]=r;
        eight[m++]={rows[3].rhs-rows[3].normal.dot(r),cost,x,y};
    }
    for(int x=-9;x<=9;++x) for(int y=-9;y<=9;++y) {
        Point q=f.error(3,x,y);
        const double h=.33473*q.x-.94231*q.y;
        const double u=rows[7].normal.dot(q);
        if(h < -2.2 || h > 9.2 || u < -.84 || u > 1.5) continue;
        for(int dt=-2;dt<=2;++dt) {
            double theta=tilt+dt;
            double cost=rows[7].price(q,theta);
            if(cost>=best[0]) continue;
            Choice tops[49];
            int count=0;
            for(int k=0;k<m;++k) {
                double v=cost+eight[k].price+rows[8].price(pos8[k]-q,theta);
                if(v>=best[0]) continue;
                tops[count]=eight[k];
                tops[count++].price=v;
            }
            if(!count) continue;
            Choice list[2][49];
            int n[2]={};
            for(int j=0;j<2;++j) {
                Point mid=j ? f.offset(2,-.79*h,-.89*h) : f.offset(0,1.14*h,.05*h);
                for(int dx=-3;dx<=3;++dx) for(int dy=-3;dy<=3;++dy) {
                    int i=static_cast<int>(mid.x)+dx, l=static_cast<int>(mid.y)+dy;
                    Point r=f.error(2*j,i,l);
                    double w=rows[10-j].price(r-q);
                    if(j) w+=rows[6].price(r);
                    if(w+cost>=best[0]) continue;
                    list[j][n[j]++]={rows[2+2*j].rhs-rows[2+2*j].normal.dot(r),w,i,l};
                }
                if(!n[j]) break;
            }
            if(!n[1]) continue;
            for(int k=0;k<count;++k) for(int i=0;i<n[0];++i) {
                Choice b=tops[k], r=list[0][i];
                double partial=b.price+r.price;
                if(partial>=best[0]) continue;
                bool old=std::max({std::abs(x),std::abs(y),std::abs(b.x),std::abs(b.y),
                                   std::abs(r.x),std::abs(r.y)})<=2;
                for(int l=0;l<n[1];++l) {
                    Choice w=list[1][l];
                    double price=partial+w.price;
                    if(price>=best[0] || (old && std::max(std::abs(w.x),std::abs(w.y))<=2)) continue;
                    double loss=0;
                    for(int z=0;z<6;++z) {
                        auto d=dual+4*z;
                        loss=std::max(loss,d[0]+d[1]*r.wall+d[2]*b.wall+d[3]*w.wall);
                        if(loss+price>=best[0]) break;
                    }
                    if(loss+price>=best[0]) continue;
                    best[0]=loss+price;
                    int shifts[]={r.x,r.y,b.x,b.y,w.x,w.y,x,y,dt};
                    std::copy(shifts,shifts+9,best+1);
                }
            }
        }
    }
}
}

extern "C" void tube(int start,int step,int count,const double *poses,
                     const double *data,const double *dual,double *results) {
    Contact rows[11];
    for(int i=0;i<11;++i) {
        auto d=data+i*5;
        rows[i]={{d[0],d[1]},d[2],d[3],d[4]};
    }
    for(int i=0;i<count;++i)
        scan_angle(start+i*step,poses,rows,dual,results+10*i);
}
