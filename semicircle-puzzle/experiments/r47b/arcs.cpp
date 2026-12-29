// Integrate polygon widths at the radial contact by merging the arc knots.
#include <algorithm>
#include <cmath>
namespace {
constexpr double pi=3.14159265358979323846;
constexpr double grid=1e6, step=pi/4095, lower=-0.02, upper=0.02, inset=3e-7;

struct Arc {
    double t,y,x,ny,nx;
    Arc(double origin) {
        t=origin+step*std::floor((lower-origin)/step);
        ny=std::sin(t); nx=std::cos(t);
        advance();
        while (ny<=lower) advance();
    }
    void advance(){
        x=nx; y=ny;
        nx=x*std::cos(step)-y*std::sin(step);
        ny=y*std::cos(step)+x*std::sin(step);
    }
    double at(double s) const {return x+(s-y)*(nx-x)/(ny-y);}
};

double integrate(double x, double y, double w){
    if(x>=0 && y>=0) return w*(x+y)*.5;
    if(x<=0 && y<=0) return 0;
    return w*.5*std::max(x,y)*std::max(x,y)/std::abs(x-y);
}

double radial(double left, double right, double dist) {
    // Coordinates in the common line-of-centers frame. The right
    // polygon uses the reflected angular coordinate pi-angle.
    Arc a(left-pi/2), b(pi/2-right);
    double s=lower, f=a.at(s)+b.at(s)-dist, total=0.;
    while(s<upper){
        double t=std::min(upper,std::min(a.ny,b.ny));
        double g=a.at(t)+b.at(t)-dist;
        total+=integrate(f,g,t-s);
        s=t; f=g;
        if(t==a.ny) a.advance();
        if(t==b.ny) b.advance();
    }
    return total*grid;
}
double wedge(double h,double a,double d,double e){
    return integrate(h+d*(a-e),h-d*(1-e),1+a-2*e);
}
}

extern "C" void sweep(int count, const double* inputs, double* results) {
    for(int i=0;i<count;++i){
        const double* r=inputs+7*i;
        double* out=results+10*i;
        const double left=r[0], right=r[1], dist=r[2];
        const double h=r[3], a=r[4], d0=r[5], theta=r[6];
        const double radial0=radial(left,right,dist);
        out[0]=radial0;
        out[1]=wedge(h,a,std::tan(d0/grid)*grid,0.);
        // Fixed closest tilt under the triangle formula.
        double best=10.;
        int j0=0;
        for (int j=-3; j<=3; ++j){
            double area=wedge(h,a,std::tan((d0+j)/grid)*grid,0.);
            if (area<best){best=area; j0=j;}
        }
        out[2]=best; out[3]=j0;
        out[4]=out[5]=out[6]=out[7]=999;
        out[8]=10.; out[9]=0;
        // If near shifts do not suffice, continue across the entire
        // permitted neighborhood. Negative margin closes a key only
        // if the inner rectangles already intersect above tolerance.
        for(int index=0;index<=1080;++index){
            const int j = index%2!=0 ? (index+1)/2 : -index/2;
            if(std::abs(d0+j)>512.0 || std::abs(theta+j)>pi*grid) continue;
            const double d=std::tan((d0+j)/grid)*grid;
            const double lo=wedge(h,a,d,inset);
            if(lo>1.+1e-11) continue;
            const double hi=wedge(h,a,d,0.);
            const double area=j==0 ? radial0 : radial(left,right+j/grid,dist);
            ++out[9];
            if(area<=1.+1e-9){
                if (std::abs(j)<=3 && out[4]==999) out[4]=j;
                if(out[5]==999) out[5]=j;
            }
            if(std::max(hi,area)<out[8]){
                out[8]=std::max(hi,area);
            }
            if(hi<=1.-1e-11 && area<=1.-1e-9){
                if(std::abs(j)<=3) out[6]=j;
                out[7]=j;
                break;
            }
        }
    }
}
