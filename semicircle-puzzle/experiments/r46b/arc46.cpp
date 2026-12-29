// Intersect two known supports and sweep the thin third-center arc.
// Lengths and radii are in grid steps. Columns are indexed by the
// smaller normal component to stay on a single-valued circle graph.
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace {
struct Point {
    double x, y;
    Point operator+(Point b) const { return {x+b.x, y+b.y}; }
    Point operator-(Point b) const { return {x-b.x, y-b.y}; }
    Point operator*(double a) const { return {x*a, y*a}; }
    Point perp() const { return {-y,x}; }
    double dot(Point b) const { return x*b.x+y*b.y; }
    double norm2() const { return dot(*this); }
    double norm() const { return std::sqrt(norm2()); }
};
constexpr double Unit=1e6;
constexpr int Walls=11, Fixed[5]={0,1,3,8,9};
constexpr double Floor=2e-8;

double length(int j, double r) { return j<2 ? r : r-Unit; }

Point intersection(const Point* p, Point origin, int a, int b, double r) {
    Point u = p[b]-p[a];
    const double x=length(a,r), y=length(b,r);
    const double along=.5*(1+(x-y)*(x+y)/u.norm2());
    Point mid=p[a]+u*along;
    const double sign=u.perp().dot(origin-mid)>0 ? 1 : -1;
    return mid+u.perp()*(sign*std::sqrt(x*x/u.norm2()-along*along));
}

bool fits(const Point* p, Point o, double radius, double pad) {
    for(int i: Fixed) {
        const double limit=length(i,radius)+pad;
        if((o-p[i]).norm2()>limit*limit) return false;
    }
    return true;
}

void scan(const Point* p, Point origin, int a, int b, int j,
          double radius, double width, double inner, double extent, double center_bound,
          double mean, double sigma, const Point* expected, double* out) {
    const Point h=intersection(p,origin,a,b,radius);
    const Point l=intersection(p,origin,a,b,radius-width);
    const double distance=(h-l).norm();
    // Preliminary guard only. Candidate centers face all five fixed walls later.
    if ((h-origin).norm()>center_bound+2*distance ||
        !fits(p,h,radius,2*distance+Floor)) return;
    out[0] = 1;
    Point normal=p[j]-origin;
    normal=normal*(1/normal.norm());
    const bool swap=std::abs(normal.y)>std::abs(normal.x);
    auto at=[swap](Point v){return swap ? Point{v.y,v.x} : v;};
    const Point u=at(p[j]), top=at(h), bottom=at(l);
    const double sign=at(normal).x>0?1:-1;
    const double high2=(radius-Unit)*(radius-Unit);
    const double low2=(radius-width-Unit)*(radius-width-Unit);
    const int start=int(std::ceil(u.y-extent)), end=int(std::floor(u.y+extent));
    for (int s=start;s<=end;++s) {
        const double y=s-top.y, y0=s-bottom.y;
        const double hi=top.x+sign*std::sqrt(high2-y*y);
        const double lo=bottom.x+sign*std::sqrt(low2-y0*y0);
        const double x=std::nearbyint(.5*(hi+lo));
        if(std::abs(x-u.x)>extent || x<std::min(hi,lo)-Floor || x>std::max(hi,lo)+Floor) continue;
        const Point point=at({x,double(s)});
        const double f=(point-h).norm()+Unit-radius;
        const double f0=(point-l).norm()+Unit-radius+width;
        if(f>Floor || f0< -Floor || f0<=f) continue;
        const double alpha=std::clamp(-f/(f0-f),0.,1.);
        const double offset=width*alpha;
        const double root=radius-offset;
        const Point t=intersection(p,origin,a,b,root);
        if ((t-origin).norm()>center_bound || !fits(p,t,root,Floor)) continue;
        if (std::abs((point-t).norm()+Unit-root)>8*Floor) continue;
        // Positive barycentric coefficients are necessary for an enclosing support.
        Point v=p[a]-t, w=p[b]-t, z=point-t;
        const double d=v.perp().dot(w);
        if(w.perp().dot(z)*d<=0 || z.perp().dot(v)*d<=0) continue;
        const double k=((point-p[j]).dot(normal.perp())-mean)/sigma;
        const double weight=std::exp(-.5*k*k)/(sigma*std::sqrt(2*std::acos(-1.)));
        out[1]+=1;
        out[2]+=weight;
        if(offset<=inner+Floor) {out[3]+=1;out[4]+=weight;}
        if(expected && (point-*expected).norm2()<.01) {out[5]+=1;out[6]=offset;}
    }
}
}

extern "C" void arcs(int count,const Point* points,const Point* origins,
                     const int* triples,int n,double radius,double width,double inner,
                     double extent,double center_bound,const double* moments,
                     const Point* expected,double* out) {
    for(int i=0;i<count;++i) {
        for(int t=0;t<n;++t) {
            const int* row=triples+3*t;
            auto m=moments+2*(i*n+t);
            scan(points+i*Walls,origins[i],row[0],row[1],row[2],radius,width,inner,
                 extent,center_bound,m[0],m[1],expected ? expected+i : nullptr,out+7*(i*n+t));
        }
    }
}
