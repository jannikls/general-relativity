#include "cut.hpp"
// Probe the rank-one solvability obstruction without dividing by the pair rate.
void drive(){
    using namespace ingoing;
    vector<string> names={"E22","E2-2","B30"};
    for(array<int,3> nu:{array<int,3>{1,3,-4},array<int,3>{3,-2,-1},array<int,3>{2,-2,0}}){
        LOOP(a,8){
            deg[a]=freq[a]=az[a]=0;
            LOOP(i,3)if(a&(1<<i)){
                Id l(names[i]);deg[a]+=l.l;freq[a]+=nu[i];az[a]+=l.m;
            }
        }
        Modes u;
        LOOP(i,3){
            Id t(names[i]);u.push_back({t.odd?Twist:Area,1<<i,t.l,transfer(t)/(t.odd?-4:1)});
        }
        solve(u,1);
        Q residual;
        for(auto& p:angles)residual-=p.w*Cut(p,u).constraints()[2].c[11];
        assert(residual==Q(-256,45)*(nu[0]-nu[1]));
        cout<<"EE rotation "<<nu[0]<<" "<<nu[1]<<" "<<residual;
        if(!freq[3]){cout<<" obstructed"<<endl;continue;}
        solve(u,2);
        Q twist;
        for(auto& v:u)if(v.field==Twist&&v.l==1&&v.mask==3)twist+=v.value;
        assert(twist*freq[3]*Q(2,3)==residual);
        cout<<" twist "<<twist<<endl;
    }
}
// Integer-only scan. Maximum value < 2^58, no rounding of quartics.
void scan(){
    const int limit=20000;
    vector<long long> w(limit+1);
    for(long long i=2;i<=limit;i++)w[i]=(i-1)*i*(i+1)*(i+2);
    int hits=0;
    for(int c=3;c<=limit;c++){
        int a=2,b=c-1;
        while(a<=b){
            auto t=w[a]+w[b];
            if(t==w[c]&&a+b>c&&(a+b+c)%2){
                cout<<"allowed zero "<<a<<" "<<b<<" "<<c<<endl;hits++;
            }
            if(t>=w[c])b--;
            if(t<=w[c])a++;
        }
    }
    cout<<"EEB zeros through "<<limit<<" "<<hits<<endl;
}
int main(){
    M=15;flint_set_num_threads(1);init();
    drive();scan();flint_cleanup_master();
}
