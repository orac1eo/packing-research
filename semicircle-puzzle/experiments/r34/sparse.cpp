// Independent enumerator. Domains are prefixes of reversible permutations.
// Restoring a saved prefix length undoes every deletion below that node.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

namespace {
using Int = std::int64_t;
using Id = std::uint16_t;
using Pose = std::array<int,3>;
constexpr int N=15, MaxTerms=1024;
struct Pool {
    std::vector<Pose> p;
    std::vector<Id> ids, pos;
    void discard(int k,int &size) {
        int last=--size;
        std::swap(ids[k],ids[last]);
        pos[ids[k]]=k;
        pos[ids[last]]=last;
    }
} pool[N];

struct Projection {
    int body;
    std::vector<Int> values;
};
struct Constraint { int begin, end, mask; Int rhs; };
std::vector<Constraint> cons;
std::vector<Projection> terms;
struct State {
    int size[N]{};
    Id low[MaxTerms]{},high[MaxTerms]{};
};
int span;
std::uint64_t nodes;
Pose answer[N];

Int minimum(State &s,int k) {
    const auto &t=terms[k];
    int i=t.body;
    const auto &d=pool[i];
    auto &arg=s.low[k];
    if (d.pos[arg]>=s.size[i]) {
        arg=d.ids[0];
        for(int j=1;j<s.size[i];++j)
            if(t.values[d.ids[j]]<t.values[arg]) arg=d.ids[j];
    }
    return t.values[arg];
}

bool trim(State &s,int k,Int limit) {
    const auto &t=terms[k];
    int i=t.body;
    auto &d=pool[i];
    int &n=s.size[i];
    auto &arg=s.high[k];
    if(n==1 || t.values[arg]<=limit) return false;
    // The cached upper value remains an upper bound even if its pose is gone.
    const int before=n;
    Int peak=INT64_MIN;
    for(int j=0;j<n;) {
        Id id=d.ids[j];
        if(t.values[id]>limit) d.discard(j,n);
        else {
            if(t.values[id]>peak) {peak=t.values[id];arg=id;}
            ++j;
        }
    }
    assert(n>0);
    return before!=n;
}

int translate(State &s) {
    int changed=0;
    for(int axis : {0,1}) {
        int l=-32,u=32;
        for(int i=0;i<N;++i) {
            int a=32,b=-32;
            const auto &d=pool[i];
            for(int j=0;j<s.size[i];++j) {
                int v=d.p[d.ids[j]][axis];
                a=std::min(a,v); b=std::max(b,v);
            }
            l=std::max(l,a); u=std::min(u,b);
        }
        if(l>u+span) return -1;
        for(int i=0;i<N;++i) {
            auto &d=pool[i];
            for(int j=0;j<s.size[i];) {
                int z=d.p[d.ids[j]][axis];
                if(z>u+span || z<l-span) {
                    d.discard(j,s.size[i]); changed|=1<<i;
                } else ++j;
            }
            if(!s.size[i]) return -1;
        }
    }
    return changed;
}

bool visit(State &s,int dirty) {
    ++nodes;
    for (;;) {
        while(dirty) {
            int next=0;
            for(const auto &row:cons) {
                if(!(row.mask & dirty)) continue;
                Int left=row.rhs;
                for(int k=row.begin;k<row.end;++k) left-=minimum(s,k);
                if(left<0) return false;
                for(int k=row.begin;k<row.end;++k)
                    if(trim(s,k,left+terms[k].values[s.low[k]])) next|=1<<terms[k].body;
            }
            dirty=next;
        }
        if(!span || !(dirty=translate(s))) break;
        if(dirty<0) return false;
    }
    int i=-1;
    for(int j=0;j<N;++j) if(s.size[j]>1 && (i<0 || s.size[j]<s.size[i])) i=j;
    if(s.size[1]>1) i=1;
    if(i<0) {
        for(int j=0;j<N;++j) answer[j]=pool[j].p[pool[j].ids[0]];
        return true;
    }
    // Enumerate a single pose per child. The discarded suffix is never
    // changed by descendants. Children permute only their active prefixes.
    for(int j=0;j<s.size[i];++j) {
        State child=s;
        auto &d=pool[i];
        std::swap(d.ids[0],d.ids[j]);
        d.pos[d.ids[0]]=0; d.pos[d.ids[j]]=j;
        child.size[i]=1;
        if(visit(child,1<<i)) return true;
    }
    return false;
}
}

int main(int argc,char **argv) {
    if(argc!=2) return 1;
    span=std::stoi(argv[1]);
    State s;
    for(int i=0;i<N;++i) {
        int a,b,c;
        if(!(std::cin>>a>>b>>c)||std::max({a,b,c})>8||std::min({a,b,c})<0) return 1;
        for(int x=-a;x<=a;++x) for(int y=-b;y<=b;++y) for(int h=-c;h<=c;++h) {
            auto &d=pool[i];d.p.push_back({x,y,h});
            d.ids.push_back(s.size[i]); d.pos.push_back(s.size[i]++);
        }
    }
    int n;
    while(std::cin>>n) {
        int begin=terms.size();
        Constraint r{begin,begin+n,0,0};
        if(n<1||n>4||r.end>MaxTerms||!(std::cin>>r.rhs)||std::abs(r.rhs)>1000000000000000LL) return 1;
        for(int j=begin;j<r.end;++j) {
            Int a,b,c;int i;
            if(!(std::cin>>i>>a>>b>>c)||i<0||i>=N||(r.mask&(1<<i))||
               std::max({std::abs(a),std::abs(b),std::abs(c)})>1000000000000000LL) return 1;
            Projection t{i,{}};
            for(auto p:pool[i].p) t.values.push_back(a*p[0]+b*p[1]+c*p[2]);
            const auto &v=t.values;
            s.low[j]=std::min_element(v.begin(),v.end())-v.begin();
            s.high[j]=std::max_element(v.begin(),v.end())-v.begin();
            terms.push_back(std::move(t));r.mask|=1<<i;
        }
        cons.push_back(r);
    }
    if(!std::cin.eof()) return 1;
    bool ok=visit(s,(1<<N)-1);
    std::cout<<nodes<<" "<<ok<<"\n";
    if(ok) for(auto p:answer) std::cout<<p[0]<<" "<<p[1]<<" "<<p[2]<<"\n";
}
