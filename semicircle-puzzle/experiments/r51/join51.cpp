// Restrict each supporting center to the arc of one fixed support.
// Every length is expressed in integer grid steps.
#include "../r46b/arc46.cpp"
#include <vector>

namespace {
struct Interval {
    double low, high;
    Point point;
};

constexpr double Guard = 2e-6;
constexpr double Bound = 0.8;
constexpr double Extent = 256.;

// At the high radius take the normal through the origin O. In this
// frame each candidate center has coordinates (rho + error, s). The
// error is bounded by width plus the sagitta of the short arc.
bool segment(Point* p, Point o, int f, double radius, double width,
             Point& base, Point& tangent, double& low, double& high) {
    const double rho = length(f, radius);
    Point v = o - p[f];
    const double r = v.norm();
    if (std::abs(r-rho)>Bound+width+Guard) return false;
    const Point n = v*(1/r);
    tangent = n.perp();
    base = p[f]+n*rho;
    low = -Bound-Guard;
    high = Bound+Guard;
    for (int a:Fixed) if (a!=f) {
        const Point d = base-p[a];
        const double rhs = length(a,radius)+width+Guard-d.norm();
        const double slope = tangent.dot(d)/d.norm();
        if (slope > 0) high = std::min(high,rhs/slope);
        else if (slope < 0) low = std::max(low,rhs/slope);
        else if (rhs < 0) return false;
    }
    return low <= high;
}

void intervals(Point* p, Point origin, int f, int j, Point base, Point tangent,
               double low, double high, double r, double width,
               std::vector<Interval>& out, double& span) {
    const Point original=p[j];
    const Point normal=original-origin;
    const bool swap=std::abs(normal.y)>std::abs(normal.x);
    auto at=[swap](Point a) {return swap ? Point{a.y,a.x} : a;};
    const Point ref=at(original), a=at(base+tangent*low), b=at(base+tangent*high);
    const double sign=at(normal).x>0?1:-1;
    const int start=int(std::ceil(ref.y-Extent)), end=int(std::floor(ref.y+Extent));
    const double rr=(r-Unit)*(r-Unit);
    const double margin=6*(width+Guard);
    for(int y=start;y<=end;++y) {
        double s=a.x+sign*std::sqrt(rr-(y-a.y)*(y-a.y));
        double t=b.x+sign*std::sqrt(rr-(y-b.y)*(y-b.y));
        if (s>t) std::swap(s,t);
        const int first=int(std::ceil(s-margin)), last=int(std::floor(t+margin));
        for (int x=first;x<=last;++x) {
            if (std::abs(x-ref.x)>Extent) continue;
            p[j]=at({double(x),double(y)});
            double u=tangent.dot(intersection(p,origin,f,j,r)-base);
            double v=tangent.dot(intersection(p,origin,f,j,r-width)-base);
            if (u>v) std::swap(u,v);
            if (u>high+Guard || v<low-Guard) continue;
            out.push_back({u-Guard,v+Guard,p[j]});
            span=std::max(span,v-u+2*Guard);
        }
    }
    p[j]=original;
    std::sort(out.begin(),out.end(),[](const Interval& a, const Interval& b) {
        return a.low < b.low;
    });
}

bool refine(Point* p, Point o, int f, int i, int j, double r, double width,
            Point& center, double& root) {
    const Point top=intersection(p,o,f,i,r);
    const Point bottom=intersection(p,o,f,i,r-width);
    const double h=(p[j]-top).norm()+Unit-r;
    const double l=(p[j]-bottom).norm()+Unit-r+width;
    if (h>Floor || l< -Floor || l<=h) return false;
    root=r-width*std::clamp(-h/(l-h),0.,1.);
    center=intersection(p,o,f,i,root);
    if ((center-o).norm()>Bound || !fits(p,center,root,Floor)) return false;
    if (std::abs((p[j]-center).norm()+Unit-root)>8*Floor) return false;
    const Point a=p[f]-center,b=p[i]-center,c=p[j]-center;
    const double det=a.perp().dot(b);
    return b.perp().dot(c)*det>0 && c.perp().dot(a)*det>0;
}
}

extern "C" int join_arcs(const Point* source, const Point* origin, const int* triples,
                         int n, double radius, double width, int capacity, double* output) {
    int count=0;
    Point p[Walls];
    std::copy_n(source,Walls,p);
    for (int f:Fixed) {
        Point base,tangent;
        double low,high;
        if (!segment(p,*origin,f,radius,width,base,tangent,low,high)) continue;
        std::vector<Interval> lists[Walls];
        double span[Walls]{};
        bool ready[Walls]{};
        for (int m=0;m<n;++m) {
            if (triples[3*m]!=f) continue;
            const int i=triples[3*m+1], j=triples[3*m+2];
            for (int a: {i,j}) if (!ready[a]) {
                intervals(p,*origin,f,a,base,tangent,low,high,radius,width,lists[a],span[a]);
                ready[a]=true;
            }
            auto start=lists[j].begin(), stop=lists[j].end();
            for (const auto& a:lists[i]) {
                while (start!=stop && start->low < a.low-span[j]-1e-12) ++start;
                for (auto b=start;b!=stop && b->low<=a.high;++b) {
                    if (b->high < a.low) continue;
                    p[i]=a.point;
                    p[j]=b->point;
                    Point center;
                    double root;
                    if (!refine(p,*origin,f,i,j,radius,width,center,root)) continue;
                    if (count < capacity) {
                        const double hit[]={double(f),double(i),double(j),p[i].x,p[i].y,
                                            p[j].x,p[j].y,root,center.x,center.y};
                        std::copy_n(hit,10,output+10*count);
                    }
                    ++count;
                }
            }
            p[i]=source[i];
            p[j]=source[j];
        }
    }
    return count;
}
