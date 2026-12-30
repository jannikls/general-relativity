#include "gp.hpp"
B height(){return 299*sqr(pi())/10000;}
B slope(){return -364*sqr(pi())/10000;}
void control(){
    int n=bits==256?79:88;
    B h=height(),p=slope(),q=rootQ(h,p,1);
    auto t=germ(h,p,1,1,n);
    B K=13824*h*(h+p)-63*(3*h+13*p);
    B mis=(q+6144*h*h*h/K)/sqr(pi());
    require(lt(mis,num("-.68"))&&q.pos(),"misprint");
    cout<<"g2 "<<decimal(q/(2*sqr(pi())),24)<<" misprint_second "<<decimal(mis,24)<<endl;
    for(B r:{B(3)/4,B(13)/16,B(1)}){
        to(t,r,n,-1,.094,.008);
        cout<<"left "<<decimal(r,4)<<" "<<decimal(field(t.r,t.y).S,23)<<endl;
    }
    to(t,2903745*two(-21),n,-1,.094,.012);
    auto j=jet(t.r,t.y,0);
    B x=a()-t.r,z=-j.a/x,w=(z-jet(t.r,t.y,z).b)/x;
    cout<<"entry";
    for(B v:{t.y[0],t.y[1],t.y[2],z,w})cout<<" "<<decimal(v,23);
    cout<<endl;
    to(t,a()-two(bits==256?-69:-95),n,-1,.09,.01);
    auto e=terminal(t);
    cout<<"amplitude "<<decimal(e.A,bits==256?14:21)<<" nu "<<decimal(2-e.lam,bits==256?17:21)<<endl;
    auto u=germ(e.y[0],e.y[1],2,1,n);
    to(u,num("2.64"),n,-1,.112,.005);
    State trial=u;
    for(int i=0;i<8;i++){
        auto f=field(trial.r,trial.y);
        B d=mid(-f.S/(-trial.y[1]/2+(2*trial.r-6)*trial.y[2]+9*sqr(trial.r-2)*f.N/(4*f.k)));
        if(lt(mag(d),two(-85)))break;
        pointStep(trial,d,n,0);
    }
    B center=mid(trial.r);
    B left=center-two(-75),right=center+two(-75);
    require(lt(u.r,left)&&lt(left,right)&&lt(right,num("2.65")),"S bracket");
    for(int j=0;j<500;j++){
        B d=two(-20);
        bool last=lt(left-u.r,d);if(last)d=left-u.r;
        B y=span(u.r,u.r+d);
        auto v=pointStep(u,d,17,0);
        auto a=field(y,v);
        B Sdot=-v[1]/2+(2*y-6)*v[2]+9*sqr(y-2)*a.N/(4*a.k);
        require(Sdot.pos(),"scalar monotonicity");
        if(last){u.r=left;break;}
        require(j<499,"bracket steps");
    }
    require(lt(field(left,u.y).S,0),"left scalar");
    Y box=pointStep(u,right-left,n,0);
    require(lt(0,field(right,u.y).S),"right scalar");
    B r=span(left,right);
    auto f=field(r,box);
    B V=-box[1]/2+(2*r-6)*box[2]+9*sqr(r-2)*f.N/(4*f.k);
    require(V.pos(),"transverse crossing");
    cout<<"simple_S_zero "<<decimal(span(left,right),21)<<" velocity "<<decimal(V,12)<<endl;
}
void roots(){
    for(B y:{num("2.70417331880720891505657737527241501858710028838034378541429892200105"),
             num("3.19709907598095398609849143522393702591819235")}){
        int dir=lt(y,3)?1:-1;
        B d=two(dir>0?-205:-128);
        require(lt(0,dir*(beta(y+d)-1))&&lt(dir*(beta(y-d)-1),0),"cross bracket");
        cout<<"algebraic "<<decimal(err(y,d),32)<<endl;
    }
}
int main(int argc,char** argv){
 try{
    require(argc==2,"bits");
    flint_set_num_threads(1);bits=stoi(argv[1]);require(bits==256||bits==512,"precision");
    cout<<"precision "<<bits<<endl;roots();control();
    cout<<"verified"<<endl;
 }catch(exception& e){cerr<<e.what()<<" steps "<<steps<<endl;return 1;}
 flint_cleanup();
}
