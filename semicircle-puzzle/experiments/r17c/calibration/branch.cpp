// Integer propagation on finite pose domains. Every row is a sum of body terms.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using I = int64_t;
constexpr int N = 15;
struct Pose {int x,y,t;};
struct Term {
    int i; I a,b,c;
    I value(const Pose &p) const {return a*p.x+b*p.y+c*p.t;}
};
struct Row {I bound; vector<Term> terms;};
vector<Row> rows;
array<vector<Pose>,N> domain;
using Sizes = array<int,N>;
long long nodes;
bool dfs(Sizes sz) {
    ++nodes;
    bool again = true;
    while(again) {
        again=false;
        for(auto &row:rows) {
            I right=row.bound;
            I lo[N],hi[N];
            for(auto &u:row.terms) {
                int i=u.i;
                I a=INT64_MAX,b=INT64_MIN;
                for(int j=0;j<sz[i];++j){
                    I v=u.value(domain[i][j]); a=min(a,v); b=max(b,v);
                }
                lo[i]=a; hi[i]=b; right-=a;
            }
            if(right<0)return false;
            for(auto &u:row.terms){
                int i=u.i; I cap=lo[i]+right;
                if(hi[i]<=cap)continue;
                again=true;
                for(int j=0;j<sz[i];){
                    if(u.value(domain[i][j])<=cap)++j;
                    else swap(domain[i][j],domain[i][--sz[i]]);
                }
            }
        }
    }
    int best=-1;
    for(int i=0;i<N;++i) if(sz[i]>1 && (best<0 || sz[i]<sz[best]))best=i;
    if(best<0)return true;
    Sizes child=sz; child[best]=1;
    for(int j=0;j<sz[best];++j) {
        swap(domain[best][0],domain[best][j]);
        if(dfs(child))return true;
    }
    return false;
}
int main(){
    Sizes sz{};
    for(int i=0;i<N;++i){
        int x,y,t;cin>>x>>y>>t;
        for(int a=-x;a<=x;++a)for(int b=-y;b<=y;++b)for(int c=-t;c<=t;++c)
            domain[i].push_back({a,b,c});
        sz[i]=domain[i].size();
    }
    int k;
    while(cin>>k) {
        Row row; cin>>row.bound;
        while(k--){Term u;cin>>u.i>>u.a>>u.b>>u.c;row.terms.push_back(u);}
        rows.push_back(row);
    }
    bool feasible=dfs(sz);
    cout<<nodes<<" "<<feasible<<"\n";
    if(feasible)for(auto &v:domain)cout<<v[0].x<<" "<<v[0].y<<" "<<v[0].t<<"\n";
}
