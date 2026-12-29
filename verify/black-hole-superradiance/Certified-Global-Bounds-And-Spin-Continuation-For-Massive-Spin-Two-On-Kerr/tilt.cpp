#define main original_main
#include "spin2_gen4_cert.cpp"
#undef main
int main(){
    using namespace peak;
    B maxDiff, maxTilt, maxX;
    int count=0;
    for(int id=0;id<131;id++){
        Precision low(96);
        Segment u(profiles[id]);
        B k120;
        { Precision high(120); Segment v(profiles[id]); k120=v.k; }
        B diff=abs(k120-u.k);
        if(diff>maxDiff) maxDiff=diff;
        if(diff>0) count++;
        if(abs(u.k)>maxTilt) maxTilt=abs(u.k);
        auto h=u.X[0]+sym(B("4e-10")+abs(u.k)*B("1e-8"));
        B gap;arb_nonnegative_part(gap.v,(1-u.X[3]).v);
        B x=h*(1+sqrt(gap));
        if(upper(x)>maxX)maxX=upper(x);
        require(x>0 && x<B("1.5"),"horizon mixed factor");
        if(id>=96 && id<=125)cout<<id<<" "<<x.canonical(6)<<" "<<((1+x)*(1+x)+u.X[1]+sym(B("1e-8"))).canonical(6)<<endl;
    }
    cout<<"distinct tilts "<<count<<" max diff "<<maxDiff.str(9)<<" max tilt "<<maxTilt.str(9)<<" x upper "<<maxX.str(9)<<endl;
}
