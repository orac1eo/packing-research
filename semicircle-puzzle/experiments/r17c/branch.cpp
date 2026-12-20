// Integer finite-domain proof. Each input row bounds a sum of at most three projections.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using I = int64_t;
using Bits = uint64_t;
constexpr int N = 15, W=64;
struct Pose {int x,y,t;};
struct Entry {I value; int id;};
struct Term {
    int i;
    vector<Entry> entries;
};
struct Row {I bound; int start,len;};
vector<Row> rows;
vector<Term> terms;
array<vector<Pose>,N> domain;
struct Masks {
    Bits w[W]={};
    bool get(int j) const {return w[j>>6] & (Bits(1)<<(j&63));}
    void set(int j){w[j>>6]|=Bits(1)<<(j&63);}
    void clear(int j){w[j>>6]&=~(Bits(1)<<(j&63));}
};
struct State {
    Masks m[N];
    int count[N],lo[256],hi[256];
    bool propagate(){
        bool again=true;
        while(again) {
            again=false;
            for(auto &row:rows) {
                I right=row.bound;
                for(int j=row.start;j<row.start+row.len;++j){
                    auto &u=terms[j];auto &mask=m[u.i];auto &v=u.entries;
                    while(!mask.get(v[lo[j]].id))++lo[j];
                    right-=v[lo[j]].value;
                }
                if(right<0)return false;
                for(int j=row.start;j<row.start+row.len;++j) {
                    auto &u=terms[j];auto &mask=m[u.i];auto &v=u.entries;
                    I cap=right+v[lo[j]].value;
                    while(v[hi[j]].value>cap){
                        int id=v[hi[j]--].id;
                        if(mask.get(id)){mask.clear(id);--count[u.i];again=true;}
                    }
                }
            }
        }
        return true;
    }
};
long long nodes;
bool dfs(State &s) {
    ++nodes;
    if(!s.propagate())return false;
    int i=-1;
    for(int j=0;j<N;++j)if(s.count[j]>1 && (i<0 || s.count[j]<s.count[i]))i=j;
    if(i<0)return true;
    State child=s;
    int half=s.count[i]/2;
    for(int id=0;id<(int)domain[i].size() && half;++id)if(s.m[i].get(id)){
        child.m[i].clear(id);--child.count[i];--half;
    }
    if(dfs(child)){s=child;return true;}
    half=s.count[i]/2;
    for(int id=0;id<(int)domain[i].size();++id)if(s.m[i].get(id)){
        if(half) --half;
        else {s.m[i].clear(id);--s.count[i];}
    }
    return dfs(s);

}
int main(){
    State s{};
    for(int i=0;i<N;++i){
        int x,y,t;if(!(cin>>x>>y>>t) || min({x,y,t})<0 || max({x,y,t})>7)return 1;
        for(int a=-x;a<=x;++a)for(int b=-y;b<=y;++b)for(int c=-t;c<=t;++c){
            s.m[i].set(s.count[i]++);
            domain[i].push_back({a,b,c});
        }
    }
    int k;
    while(cin>>k) {
        Row row; row.start=terms.size();row.len=k;
        if(k<1 || k>3 || row.start+k>256 || !(cin>>row.bound) || abs(row.bound)>1000000000000000LL)return 1;
        int seen=0;
        while(k--){
            int i; I a,b,c;
            if(!(cin>>i>>a>>b>>c) || min({a,b,c})< -1000000000000000LL ||
                 max({a,b,c})>1000000000000000LL || i<0 || i>=N || (seen&(1<<i)))return 1;
            seen|=1<<i;
            Term u;u.i=i;
            for(auto p:domain[i])u.entries.push_back({a*p.x+b*p.y+c*p.t,(int)u.entries.size()});
            sort(u.entries.begin(),u.entries.end(),[](auto p,auto q){return p.value<q.value;});
            s.hi[terms.size()]=s.count[i]-1;terms.push_back(move(u));
        }
        rows.push_back(row);
    }
    if(!cin.eof())return 1;
    bool feasible=dfs(s);
    cout<<nodes<<" "<<feasible<<"\n";
    if(feasible)for(int i=0;i<N;++i) for(int j=0;j<(int)domain[i].size();++j)if(s.m[i].get(j)){
        auto p=domain[i][j];cout<<p.x<<" "<<p.y<<" "<<p.t<<"\n";
    }
}
