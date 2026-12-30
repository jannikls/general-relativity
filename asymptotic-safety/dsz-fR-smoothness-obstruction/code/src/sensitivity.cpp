// Center derivatives from a holomorphic terminal estimate and centered differences.
#include "moving.hpp"
using namespace std;
struct CJ{
    Z a,b,c;
    CJ(long i=0):a(i){}
    CJ(Z a,Z b=0,Z c=0):a(a),b(b),c(c){}
};
CJ operator+(CJ x,CJ y){return {x.a+y.a,x.b+y.b,x.c+y.c};}
CJ operator-(CJ x,CJ y){return {x.a-y.a,x.b-y.b,x.c-y.c};}
CJ operator*(CJ x,CJ y){return {x.a*y.a,x.b*y.a+x.a*y.b,x.c*y.a+x.b*y.b+x.a*y.c};}
CJ operator/(CJ x,CJ y){
    Z a=x.a/y.a,b=(x.b-y.b*a)/y.a;
    return {a,b,(x.c-y.c*a-y.b*b)/y.a};
}
using CState=array<Z,3>;
auto jet(Z r,CState y,Z z){
    return Field<CJ>({r,1},{y[0],y[1],y[2]/2},{y[1],y[2],z/2},{y[2],z},2);
}
B centerH(){return 299*sqr(pi())/10000;}
B centerP(){return -364*sqr(pi())/10000;}
void tube(){
    B h=centerH(),p=centerP(),d=two(-46);
    fixedDisk(h,p,1,two(-14));
    auto t=germ(h,p,1,1,38);
    // Compare the germ for the scaled perturbation with the actual center.
    B q=rootQ(h,p,1);
    auto L=local(disk(two(-18)),Z(h)+disk(two(-14)),Z(p)+disk(two(-14)),
                 Z(q)+disk(two(-8)));
    B damp=-ball(acb_realref(L.Gq.v));
    require(lt(mag(h)+mag(p)+mag(q),2)&&damp.pos()&&lt(2*(L.Gh.norm()+L.Gp.norm()),1024*damp),"origin feedback");
    Y delta={2*d,2*d,1024*d};
    B x=two(-18);
    for(int j=0;j<800;j++){
        B target=a()-x;
        double H=min({.01,.08*dbl(t.r),.08*dbl(a()-t.r)});
        bool last=H>=dbl(target-t.r);
        B step;arb_set_d(step.v,H);if(last)step=target-t.r;
        B y=err(t.r+step/2,step/2);
        Y box=pointStep(t,step,38);
        Y w,end;
        for(int i=0;i<3;i++)w[i]=upper(delta[i]*2);
        for(int k=0;k<12;k++){
            Field<Z> e(Z(y),Z(box[0])+disk(w[0]),Z(box[1])+disk(w[1]),Z(box[2])+disk(w[2]));
            Z b=Z(step)/e.k;
            end=transport(delta,Y{},step,{(e.H*b).norm(),(e.P*b).norm(),ball(acb_realref((e.Q*b).v))});
            bool ok=true;
            for(int i=0;i<3;i++)if(!lt(maxb(end[i],delta[i]),w[i])){
                w[i]=upper(2*maxb(end[i],delta[i]));ok=false;
            }
            if(ok)break;
            require(k<11,"complex propagation");
        }
        delta=end;
        if(last){t.r=target;break;}
        require(j<799,"step count");
    }
    CState y;
    for(int i=0;i<3;i++)y[i]=Z(t.y[i])+disk(delta[i]);
    auto u=jet(Z(t.r),y,0);
    Z z=-(u.N/u.k).a/Z(x);
    auto v=jet(Z(t.r),y,z);
    Z w=(z-(v.N/v.k).b)/Z(x);
    require(lt(w.norm(),two(18))&&lt(z.norm(),1),"initial jets "+show(z.norm())+" "+show(w.norm()));
    Z r(span(t.r,a()));
    for(auto& c:y){c=c+disk(2*x);require(lt(c.norm(),1),"small triple");}
    auto g=jet(r,y,0);
    B lam=ball(acb_realref((g.Q/g.k).a.v)),src=(g.N/g.k).b.norm();
    require(lt(B(156)/100,lam)&&lt(lam,B(1575)/1000)&&lt(src,2*(lam-1)),"last tube "+show(lam)+" "+show(src));
    auto a0=jet(r,y,disk(2));
    require(lt((a0.Q/a0.k).b.norm(),256),"lambda derivative");
    Z dd=disk(two(-6));
    for(auto& c:y)c=c+dd;
    auto e=jet(r+dd,y,disk(2)+dd);
    B hmax=(2*(e.N/e.k).c).norm();
    require(lt(hmax,4096),"H estimate "+show(hmax));
    cout<<"complex 2^-46 tail 2^39 x^0.985"<<endl;
}
B approximant(B h,B p,int depth){
    int n=bits==256?81:144;
    auto t=germ(h,p,1,1,n);
    B x=two(-depth);
    for(int i=0;!lt(a()-t.r,x);i++){
        require(i<3000,"target");
        double H=min({.006,.10*dbl(t.r),.10*dbl(a()-t.r)});
        B d;arb_set_d(d.v,H);pointStep(t,d,n);
    }
    require(lt(x/2,a()-t.r),"last distance");
    x=a()-t.r;
    auto j=jet(t.r,t.y,0);
    B z=-j.a/x;
    auto f=Field<J>({t.r,1},{t.y[0],t.y[1],t.y[2]/2},{t.y[1],t.y[2],z/2},{t.y[2],z},2);
    B nu=2-(f.Q/f.k).a;
    J F=f.N/f.k;
    B w=(z-F.b)/x;
    B val=expb(nu*logb(x))*(w-2*F.c/nu);

    return val;
}
void gradient(){
    B h=centerH(),p=centerP();
    int depth=bits==256?91:170;
    B d=two(bits==256?-80:-119);
    B rem=two(85)*expb(B(985)/1000*logb(two(-depth)))+two(61)*sqr(d*two(46));
    for(int i=0;i<2;i++){
        B dh=i?B(0):d,dp=i?d:B(0);
        B lo=approximant(h-dh,p-dp,depth),hi=approximant(h+dh,p+dp,depth);
        B D=err((hi-lo)/(2*d),rem);
        B coarse=i?num("24.178"):num("251.6987");
        require(lt(mag(D-coarse),B(1)/10),"gradient "+show(D,34));
        cout<<(i?"Ap ":"Ah ");
        if(bits==256)cout<<"within 0.1 of "<<(i?"24.178":"251.6987")<<endl;
        else cout<<decimal(D,21)<<endl;
    }
}
int main(int argc,char** argv){
 try{
    require(argc==2,"bits");flint_set_num_threads(1);bits=stoi(argv[1]);
    require(bits==256||bits==512,"precision");
    cout<<"precision "<<bits<<endl;tube();gradient();cout<<"verified"<<endl;
 }catch(exception& e){cerr<<e.what()<<" steps "<<steps<<endl;return 1;}
 flint_cleanup();
}
