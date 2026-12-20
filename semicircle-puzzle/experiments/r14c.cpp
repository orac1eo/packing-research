// Profile the five nearly immobile centers after fixing the angle and
// relative position of body 1 on the microunit grid.
#include <algorithm>
#include <cmath>

namespace {
constexpr double TAU = 6.28318530717958647693;
struct Point {
    double x, y;
    Point operator+(Point p) const { return {x+p.x,y+p.y}; }
    Point operator-(Point p) const { return {x-p.x,y-p.y}; }
    double dot(Point p) const { return x*p.x+y*p.y; }
};
struct Row {
    Point n;
    double tilt, rhs, weight;
    double loss(double demand) const {
        double t = rhs-demand;
        return t < -0.00005 ? 100 : weight * (t + t*t);
    }
};
struct Choice {Point p; double cost;};
struct List {
    Choice values[25];
    int size;
    double extend(Point p, const Row& row, double angle) const {
        double best = 100;
        for(int i=0;i<size;++i){
            Choice v=values[i];
            double l = row.loss((v.p-p).dot(row.n)+angle*row.tilt);
            best = std::min(best,v.cost+l);
        }
        return best;
    }
};
}

extern "C" void profile(int offset, int count, const double* poses,
                        const double* data, double* result) {
    // Rows 0..4 are walls for 1a,1b,2,8,11. Rows 5..10 evaluate
    // contacts 8-1, 11-1, 9-1, 8-9, 11-9, 2-9 in this order.
    Row row[11];
    for(int i=0;i<11;++i) {
        auto d=data+i*5;
        row[i]={{d[0],d[1]},d[2],d[3],d[4]};
    }
    const int ids[4]={2,8,11,9};
    for(int z=0;z<count;++z){
        double t=poses[5]-(z+offset-3141592)*1e-6;
        double c=std::cos(t),s=std::sin(t);
        double theta=std::remainder(poses[9*3+2]-t,TAU)*1e6;
        double da=std::nearbyint(theta)-theta;
        Point patch[4][25];
        for(int i=0;i<4;++i){
            auto p=poses+ids[i]*3;
            double dx=(p[0]-poses[3])*1e6,dy=(p[1]-poses[4])*1e6;
            double x=c*dx+s*dy,y=c*dy-s*dx;
            double u=std::nearbyint(x)-x,v=std::nearbyint(y)-y;
            for(int j=0;j<25;++j){
                double a=u+j/5-2,b=v+j%5-2;
                patch[i][j]={c*a-s*b,s*a+c*b};
            }
        }
        double* output=result+3*z;
        output[0]=100;
        for(int k=0;k<6;++k){
            // Choose target slips at the two wall endpoints of body 1.
            double a=row[0].rhs - (k%3==0 ? 0.38 : 0.055) - (k/3)*0.145;
            double b=row[1].rhs - (k%3==1 ? 0.38 : 0.055) - (k/3)*0.145;
            Point n=row[0].n,m=row[1].n;
            double det=n.x*m.y-n.y*m.x;
            Point d={(a*m.y-b*n.y)/det,(b*n.x-a*m.x)/det};
            double fixed=row[0].loss(a)+row[1].loss(b);
            List cand[3]{};
            for(int i=0;i<3;++i){
                for(Point p:patch[i]){
                    double l=row[i+2].loss(row[i+2].n.dot(p+d));
                    if(i>0) l+=row[i+4].loss(row[i+4].n.dot(p));
                    if(l<0.20) cand[i].values[cand[i].size++]={p,l};
                }
                if(!cand[i].size) break;
            }
            if(!cand[2].size) continue;
            for(Point q:patch[3]){
                double l=fixed+cand[0].extend(q,row[10],0);
                if(l>=std::min(output[0],0.25))continue;
                l+=cand[2].extend(q,row[9],0);
                if(l>=std::min(output[0],0.25))continue;
                for(int turn=-2;turn<=2;++turn){
                    double angle=da+turn;
                    double cost=l+row[7].loss(q.dot(row[7].n)+angle*row[7].tilt);
                    if(cost>=std::min(output[0],0.25))continue;
                    cost+=cand[1].extend(q,row[8],angle);
                    if(cost<std::min(output[0],0.25)){
                        output[0]=cost;
                        output[1]=d.x;
                        output[2]=d.y;
                    }
                }
            }
        }
    }
}
