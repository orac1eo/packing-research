// Reuse the final arc sweep after enumerating the first free support.
#include "arc46.cpp"

extern "C" void two(const Point* source,const Point* origin,const int* triples,
                    int count,double radius,double width,double inner,double extent,
                    double center_bound,const Point* expected,double* out) {
    Point p[Walls];
    for(int k=0;k<count;++k) {
        std::copy_n(source,Walls,p);
        const int f=triples[3*k], i=triples[3*k+1], j=triples[3*k+2];
        const Point o=*origin;
        Point normal=p[i]-o;
        const bool swap=std::abs(normal.y)>std::abs(normal.x);
        auto at=[swap](Point v){return swap ? Point{v.y,v.x} : v;};
        const Point u=at(p[i]), c=at(o);
        const double sign=at(normal).x>0 ? 1:-1;
        const double high=radius-Unit+center_bound+Floor;
        const double low=radius-Unit-center_bound-width-Floor;
        int start=int(std::ceil(u.y-extent)), end=int(std::floor(u.y+extent));
        for(int s=start;s<=end;++s) {
            const double y=s-c.y;
            double x1=c.x+sign*std::sqrt(high*high-y*y);
            double x2=c.x+sign*std::sqrt(low*low-y*y);
            if(x2<x1) std::swap(x1,x2);
            for(int x=int(std::ceil(x1));x<=int(std::floor(x2));++x) {
                if(std::abs(x-u.x)>extent) continue;
                p[i]=at({double(x),double(s)});
                const Point* test=(expected && (p[i]-expected[i]).norm2()<.01) ? expected+j : nullptr;
                double result[7]{};
                scan(p,o,f,i,j,radius,width,inner,extent,center_bound,0.,1.,test,result);
                for(int z=0;z<7;++z) out[7*k+z]+=result[z];
            }
        }
    }
}
