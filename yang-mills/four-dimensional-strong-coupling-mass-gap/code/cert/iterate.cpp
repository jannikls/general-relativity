// Fixed grid descent. Integer data supplied by iterate.py, no stored witness required.
#include <cstdint>
#include <vector>
#include <iostream>
#include <algorithm>
#include <stdexcept>
using namespace std;
using Z=__uint128_t;
using I=uint64_t;
struct Term {int index; I weight;};
struct Action {int state; int begin,end;};
constexpr I U=100000000000000ULL;
I up(Z a,Z b){
    if(a>Z(100)*U*b)throw runtime_error("range");
    return I((a+b-1)/b);
}
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    vector<Term> terms;
    vector<int> offset{0};
    vector<Action> actions;
    int i,k,j,n,m,l;
    while(cin>>i>>k && i>=0){
        Action a{i,int(offset.size())-1,0};
        while(k--){
            cin>>j;
            while(j--){
                Term x;cin>>x.index>>x.weight;
                if(x.weight>100*U)throw runtime_error("weight");
                terms.push_back(x);
            }
            offset.push_back(int(terms.size()));
        }
        a.end=int(offset.size())-1;actions.push_back(a);
    }
    cin>>n>>m>>l;
    cerr<<n<<" states, "<<terms.size()<<" terms, "<<l<<" envelopes\n";
    vector<I> v(m),e(l);
    for(auto& x:v){cin>>x;if(x>U)throw runtime_error("cap");}
    vector<vector<pair<int,int>>> group(l);
    for(auto& g:group){
        cin>>k;
        while(k--){cin>>i>>j;g.push_back({i,j});}
    }
    if(!cin)throw runtime_error("input");
    for(int it=0;it<72;it++){
        for(int p=0;p<l;p++){
            I h=0;
            for(auto [b,z]:group[p]){
                Z x=v[b],y=1;
                if(z>5)throw runtime_error("flags");
                while(z--){x*=1004;y*=1000;}
                h=max(h,up(x,y));
            }
            e[p]=h;
        }
        for(const auto& a:actions){
            I w=0;
            for(int p=a.begin;p<a.end && w<v[a.state];p++){
                Z x=0;
                if(offset[p+1]-offset[p]>100000)throw runtime_error("row length");
                for(int q=offset[p];q<offset[p+1];q++){
                    auto t=terms[q];x+=Z(t.weight)*e[t.index];
                }
                w=max(w,up(x,U));
            }
            v[a.state]=min(v[a.state],w);
        }
    }
    for(i=0;i<n;i++)cout<<v[i]<<'\n';
}
