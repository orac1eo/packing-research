// The archived profile exports the same grid, contact prices and point algebra.
#include "../r15/profile.cpp"

namespace {
constexpr int offsets=25;

void second(const double *frame,const double *pose,const Contact *row,
            const double *dual,double *out) {
    out[0]=0.20;
    const double t=pose[5]-frame[0]*1e-6;
    const double c=std::cos(t),s=std::sin(t);
    const double angle=std::remainder(pose[29]-t,6.28318530717958647693)*1e6;
    const double tilt=std::nearbyint(angle)-angle;
    auto grid=[&](int i,int k){
        double x=(pose[3*i]-pose[3])*1e6,y=(pose[3*i+1]-pose[4])*1e6;
        double u=c*x+s*y,v=c*y-s*x;
        double a=std::nearbyint(u)-u+k/5-2,b=std::nearbyint(v)-v+k%5-2;
        return Point{c*a-s*b,s*a+c*b};
    };
    Point pos[3][offsets];
    const int body[3]={2,8,11};
    for(int i=0;i<3;++i) for(int k=0;k<offsets;++k) pos[i][k]=grid(body[i],k);
    for(int j=0;j<offsets;++j){
        Point q=grid(9,j);
        for(int dt=-2;dt<=2;++dt){
            double h=tilt+dt;
            double fixed=row[7].price(q,h);
            if(fixed>=out[0]) continue;
            Offset leaf[3][offsets];
            int count[3]={};
            for(int i=0;i<3;++i){
                for(int k=0;k<offsets;++k){
                    Point r=pos[i][k];
                    double cost=i==0 ? row[10].price(r-q) :
                                i==1 ? row[5].price(r)+row[8].price(r-q,h) :
                                       row[6].price(r)+row[9].price(r-q);
                    if(cost+fixed>=out[0]) continue;
                    leaf[i][count[i]++]={r,row[i+2].rhs-row[i+2].normal.dot(r),cost,k};
                }
                if(!count[i]) break;
            }
            if(!count[2]) continue;
            for(int a=0;a<count[0];++a) for(int b=0;b<count[1];++b){
                auto u=leaf[0][a],v=leaf[1][b];
                double partial=fixed+u.pair+v.pair;
                if(partial>=out[0]) continue;
                for(int z=0;z<count[2];++z){
                    auto w=leaf[2][z];
                    if(j==frame[5] && dt==frame[6] && u.choice==frame[2]
                       && v.choice==frame[3] && w.choice==frame[4]) continue;
                    double pair=partial+w.pair;
                    if(pair>=out[0]) continue;
                    double price=pair;
                    for(int m=0;m<6;++m){
                        auto d=dual+4*m;
                        price=std::max(price,pair+(d[0]+d[1]*u.wall+d[2]*v.wall+d[3]*w.wall));
                    }
                    if(price>=out[0]) continue;
                    out[0]=price;out[1]=u.choice;out[2]=v.choice;out[3]=w.choice;
                    out[4]=j;out[5]=dt;
                }
            }
        }
    }
}
}

extern "C" void alternatives(int count,const double *frames,const double *poses,
                           const double *data,const double *dual,double *out){
    Contact rows[11];
    for(int i=0;i<11;++i){
        auto d=data+i*5;
        rows[i]={{d[0],d[1]},d[2],d[3],d[4]};
    }
    for(int i=0;i<count;++i) second(frames+7*i,poses,rows,dual,out+6*i);
}
