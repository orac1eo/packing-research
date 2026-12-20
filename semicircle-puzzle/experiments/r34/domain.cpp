// Finite integer feasibility with cached extrema and event-driven propagation.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

namespace {
using Value = std::int64_t;
using Word = std::uint64_t;
using Pose = std::array<int, 3>;
constexpr int Bodies = 15, MaxTerms = 1024, MaxOptions = 3456;
constexpr int Words = MaxOptions / 64;
struct Entry { Value value; int id; };
struct Term {
    int body;
    std::vector<Entry> sorted;
    std::vector<Value> projection;
};
struct Row { Value cap; int start, end, mask; };
struct Domain {
    Word bits[Words]{};
    int count = 0;
    bool has(int j) const { return bits[j/64] & (Word{1} << (j%64)); }
    void add(int j) { bits[j/64] |= Word{1} << (j%64); ++count; }
    void erase(int j) { bits[j/64] &= ~(Word{1} << (j%64)); --count; }
};
struct State {
    Domain domains[Bodies];
    std::uint16_t lo[MaxTerms]{}, hi[MaxTerms]{};
};
std::vector<Pose> choices[Bodies];
std::vector<Term> terms;
std::vector<Row> rows;
std::uint64_t nodes = 0;
int span = 0;
Pose answer[Bodies];

template<class F>
void each(const Domain &d, int body, F f) {
    const int words = (choices[body].size()+63)/64;
    for (int k=0; k<words; ++k) {
        Word bits = d.bits[k];
        while (bits) {
            f(k*64 + __builtin_ctzll(bits));
            bits &= bits-1;
        }
    }
}

// A common translation into [-w,w] requires both axis ranges <= 2w.
int ranges(State &s) {
    int changed = 0;
    for (int axis : {0,1}) {
        int maxlow = -32, minhigh = 32;
        for (int i=0; i<Bodies; ++i) {
            int low=32, high=-32;
            each(s.domains[i],i,[&](int j) {
                int z=choices[i][j][axis];
                low=std::min(z,low);
                high=std::max(z,high);
            });
            maxlow=std::max(maxlow,low);
            minhigh=std::min(minhigh,high);
        }
        if (maxlow-minhigh>span) return -1;
        for (int i=0; i<Bodies; ++i) {
            auto &d=s.domains[i];
            each(d,i,[&](int j) {
                int z=choices[i][j][axis];
                if (z>minhigh+span || z<maxlow-span) {
                    d.erase(j);
                    changed |= 1<<i;
                }
            });
            if (!d.count) return -1;
        }
    }
    return changed;
}

bool propagate(State &s, int changed) {
    for (;;) {
        while (changed) {
            int next=0;
            for (const auto &row: rows) {
                if (!(row.mask & changed)) continue;
                Value left=row.cap;
                Value low[4];
                for (int j=row.start; j<row.end; ++j) {
                    const auto &t=terms[j];
                    const auto &d=s.domains[t.body];
                    auto &a=s.lo[j];
                    if (d.count==1) {
                        each(d,t.body,[&](int id){low[j-row.start]=t.projection[id];});
                    } else {
                        while (!d.has(t.sorted[a].id)) ++a;
                        low[j-row.start]=t.sorted[a].value;
                    }
                    left-=low[j-row.start];
                }
                if (left<0) return false;
                for (int j=row.start; j<row.end; ++j) {
                    const auto &t=terms[j];
                    auto &d=s.domains[t.body];
                    if (d.count==1) continue;
                    const Value cap=left+low[j-row.start];
                    auto &h=s.hi[j];
                    if (t.sorted[h].value<=cap) continue;
                    const int before=d.count;
                    if (d.count<40) {
                        each(d,t.body,[&](int id){ if(t.projection[id]>cap) d.erase(id); });
                        while (!d.has(t.sorted[h].id)) --h;
                    } else {
                        while (t.sorted[h].value>cap) {
                            int id=t.sorted[h--].id;
                            if (d.has(id)) d.erase(id);
                        }
                    }
                    if (before!=d.count) next|=1<<t.body;
                }
            }
            changed=next;
        }
        if (!span) return true;
        changed=ranges(s);
        if (changed<=0) return !changed;
    }
}

bool visit(State &s, int changed) {
    ++nodes;
    if (!propagate(s,changed)) return false;
    int body=-1;
    for (int j : {1,9,8,2,11,5,0,7,6,4,12,10,14,3,13}) {
        int n=s.domains[j].count;
        if (n>1 && (body<0 || n<s.domains[body].count)) body=j;
        if (body==1) break;
    }
    if (body<0) {
        for (int i=0; i<Bodies; ++i)
            each(s.domains[i],i,[&](int j){ answer[i]=choices[i][j]; });
        return true;
    }
    const auto d=s.domains[body];
    State child=s;
    int half=d.count/2;
    each(d,body,[&](int j){
        if (half-->0) child.domains[body].erase(j);
        else s.domains[body].erase(j);
    });
    return visit(child,1<<body) || visit(s,1<<body);
}
} // namespace

int main(int argc,char **argv) {
    if (argc==2) span=std::stoi(argv[1]);
    State s;
    for(int i=0;i<Bodies;++i) {
        int x,y,t;
        if(!(std::cin>>x>>y>>t) || std::min({x,y,t})<0 || std::max({x,y,t})>8 ||
           (2*x+1)*(2*y+1)*(2*t+1)>MaxOptions) return 1;
        for(int a=-x;a<=x;++a) for(int b=-y;b<=y;++b) for(int c=-t;c<=t;++c) {
            s.domains[i].add(choices[i].size());
            choices[i].push_back({a,b,c});
        }
    }
    int n;
    while(std::cin>>n) {
        int first=terms.size();
        Row r{0,first,first+n,0};
        if(n<1 || n>4 || r.end>MaxTerms || !(std::cin>>r.cap) ||
           std::abs(r.cap)>1000000000000000LL) return 1;
        for(int j=first;j<r.end;++j) {
            int i;
            Value x,y,h;
            if(!(std::cin>>i>>x>>y>>h) || i<0 || i>=Bodies || (r.mask&(1<<i)) ||
               std::max({std::abs(x),std::abs(y),std::abs(h)})>1000000000000000LL) return 1;
            r.mask |= 1<<i;
            Term term{i,{},{}};
            for(auto p: choices[i]) {
                Value v=p[0]*x+p[1]*y+p[2]*h;
                term.sorted.push_back({v,int(term.projection.size())});
                term.projection.push_back(v);
            }
            std::sort(term.sorted.begin(),term.sorted.end(),[](auto a,auto b){return a.value<b.value;});
            s.hi[j]=term.sorted.size()-1;
            terms.push_back(std::move(term));
        }
        rows.push_back(r);
    }
    if(!std::cin.eof()) return 1;
    bool feasible=visit(s,(1<<Bodies)-1);
    std::cout<<nodes<<" "<<feasible<<"\n";
    if (feasible) for(auto p:answer) std::cout<<p[0]<<" "<<p[1]<<" "<<p[2]<<"\n";
}
