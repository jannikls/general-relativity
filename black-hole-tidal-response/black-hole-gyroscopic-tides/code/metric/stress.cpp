// Fault injection in independent ingoing Einstein equations, using the same angular grid.
#include "cut.hpp"
int main(){
    using namespace ingoing;
    M=15;flint_set_num_threads(1);init();
    int faults=0;
    for(auto legs:vector<vector<string>>{{"E22","E2-2","B30"},{"E20","E22","B3-2"},{"B21","B2-1","B30"},
                {"E22","E3-1","B2-1"},{"E22","E4-2","B30"},{"E22","E3-1","B4-1"}}){
        int rates[]={1,3,-4};Modes u;
        LOOP(a,8){
            az[a]=deg[a]=freq[a]=0;
            LOOP(i,3)if(a&(1<<i)){
                Id t(legs[i]);az[a]+=t.m;deg[a]+=t.l;freq[a]+=rates[i];
            }
        }
        LOOP(i,3){
            Id t(legs[i]);u.push_back({t.odd?Twist:Area,1<<i,t.l,transfer(t)/(t.odd?-4:1)});
        }
        solve(u,1);solve(u,2);
        // A wrong time derivative, a lost normal connection and a dropped pair
        // must each be detectable in R_ll,R_lA. Check strictly off grid.
        auto failed=[&](int mutation){
            int count=0;
            for(Node node:{Node(8,13),Node(11,17)}){
                Modes v=u;
                if(mutation==2)v[2].value=0;
                if(mutation==3)v.erase(remove_if(v.begin(),v.end(),[](auto& t){
                    return __builtin_popcount(t.mask&7)==2;
                }),v.end());
                if(mutation==1)LOOP(i,8)freq[i]=-freq[i];
                auto r=Cut(node,v).constraints();
                if(mutation==1)LOOP(i,8)freq[i]=-freq[i];
                for(auto& c:r)LOOP(i,16)if(used(i)&&c.c[i])count++;
            }
            return count;
        };
        assert(!failed(0));
        cout<<legs[0]<<" "<<legs[1]<<" "<<legs[2];
        for(int j:{1,2,3}){
            int n=failed(j);assert(n>0);cout<<" "<<n;faults++;
        }
        cout<<endl;
    }
    cout<<"rejected "<<faults<<endl;
    flint_cleanup_master();return 0;
}
