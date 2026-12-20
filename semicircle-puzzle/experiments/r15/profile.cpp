// Rank a fixed five-body grid assignment after minimizing over continuous center shifts.
#include <algorithm>
#include <cmath>

namespace {
struct Point {
    double x, y;
    Point operator-(Point q) const { return {x-q.x, y-q.y}; }
    double dot(Point q) const { return x*q.x + y*q.y; }
};
struct Contact {
    Point normal;
    double tilt, rhs, weight;
    double price(Point p, double angle=0) const {
        double s = rhs - normal.dot(p) - tilt*angle;
        return s < -0.00005 ? 1.0 : weight*s;
    }
};
struct Offset {
    Point pos;
    double wall, pair;
    int choice;
};

void rank(double angle, const double *poses, const Contact *rows,
          const double *dual, double *result) {
    double t = poses[5]-angle*1e-6;
    double c=std::cos(t), s=std::sin(t);
    double theta=std::remainder(poses[29]-t,6.28318530717958647693)*1e6;
    double turn=std::nearbyint(theta)-theta;
    Offset patch[4][25];
    int size[4]{};
    constexpr int ids[4]={2,8,11,9};
    for(int i=0;i<4;++i) {
        auto p=poses+ids[i]*3;
        double dx=(p[0]-poses[3])*1e6, dy=(p[1]-poses[4])*1e6;
        double x=c*dx+s*dy, y=c*dy-s*dx;
        double u=std::nearbyint(x)-x, v=std::nearbyint(y)-y;
        for(int j=0;j<25;++j){
            double a=u+j/5-2,b=v+j%5-2;
            Point r={c*a-s*b,s*a+c*b};
            double cost=(i==1 || i==2) ? rows[i+4].price(r) : 0;
            if(cost>=0.20) continue;
            double wall=i==3 ? 0 : rows[i+2].rhs-rows[i+2].normal.dot(r);
            patch[i][size[i]++]={r, wall, cost, j};
        }
    }
    result[0]=0.20;
    for(int j=0;j<size[3];++j){
        Point q=patch[3][j].pos;
        Offset list[2][25];
        int n[2]{};
        for(int h=0;h<2;++h){
            for(int k=0;k<size[2*h];++k){
                Offset p=patch[2*h][k];
                p.pair+=rows[10-h].price(p.pos-q);
                if(p.pair<result[0]) list[h][n[h]++]=p;
            }
        }
        if(!n[0] || !n[1]) continue;
        for(int dt=-2;dt<=2;++dt){
            double cost=rows[7].price(q,turn+dt);
            if(cost>=result[0]) continue;
            for(int k=0;k<size[1];++k){
                const auto &p8=patch[1][k];
                double subtotal=cost+p8.pair+rows[8].price(p8.pos-q,turn+dt);
                if(subtotal>=result[0]) continue;
                for(int a=0;a<n[0];++a){
                    const auto &p2=list[0][a];
                    double partial=subtotal+p2.pair;
                    if(partial>=result[0]) continue;
                    for(int b=0;b<n[1];++b){
                        const auto &p11=list[1][b];
                        double price=partial+p11.pair;
                        if(price>=result[0]) continue;
                        double walls=0;
                        for(int h=0;h<6;++h){
                            auto d=dual+4*h;
                            walls=std::max(walls,d[0]+d[1]*p2.wall+d[2]*p8.wall+d[3]*p11.wall);
                            if(walls+price>=result[0]) break;
                        }
                        if(walls+price<result[0]){
                            result[0]=walls+price;
                            result[1]=p2.choice; result[2]=p8.choice; result[3]=p11.choice;
                            result[4]=j; result[5]=dt;
                        }
                    }
                }
            }
        }
    }
}
}

extern "C" void profile(int start, int count, const double *poses, const double *data,
                        const double *dual, double *results) {
    Contact rows[11];
    for(int i=0;i<11;++i){
        auto d=data+5*i;
        rows[i]={{d[0],d[1]},d[2],d[3],d[4]};
    }
    for(int i=0;i<count;++i) rank(start+i,poses,rows,dual,results+6*i);
}
