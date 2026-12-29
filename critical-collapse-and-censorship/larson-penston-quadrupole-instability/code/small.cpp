#include "wave.hpp"
#include "far.hpp"
using namespace wave;
constexpr int idx[]={0,1,2,4};
F val(T x,F u,F v,int du=0,int dv=0){
    F y=0;
    for(int i=B-1;i>=dv;i--){
        F w=0;
        for(int k=K;k>=du;k--)w=w*u+abs(x.c[i][k])*(du?k:1)*(dv?i:1);
        y=y*v+w;
    }
    return up(y+x.e/(du?1-u:dv?1-v:1));
}
void test(int id){
    int lo=10000*id,hi=lo+10000,m=lo+5000,h=10000,R=90000;
    T U;U.c[0][1]=1;T W;W.c[1][0]=1;
    T q=(m+h*U)/1000000000;
    T s=(352156330+5920*q*1000000+R*W)/1000000000;
    V y=propagate(q,s,0,4096);
    y[1]=y[1]+353*y[0]/1000;
    y[3]=y[3]+y[2];
    T j=y[3];
    F lead=j.c[1][0];j.c[1][0]=0;
    F box[]={.02301L,.08001L,.13301L,0,.08801L};
    F grad[]={2.381L,3.981L,5.001L,0,1.741L};
    F dt[]={.501L,.501L,.901L,0,.501L};
    F u=.500001L;
    F H=1.00001L*1000000000/h,D=1.00001L*1000000000/R;
    F Ae=y[5].norm(1),de=y[6].norm(1);
    require(y[5].mid()-Ae>-.052L&&y[5].mid()+Ae<-.046L&&y[6].mid()-de>7.1L&&y[6].mid()+de<10.3L,"entry");
    require(val(y[5],u,0,1)*H<130&&val(y[6],u,0,1)*H<490,"background derivative");
    auto margin=[&](F v){
        F r=val(j,u,v);
        for(int i:idx)r+=box[i]*val(y[i],u,v);
        return lead*v-up(r);
    };
    int pct=5;
    while(pct<98&&margin(F(pct)/100)<1e-9L)pct++;
    F v=F(pct)/100+.000001L;
    F ds=lead*1000000000/R-val(j,u,v,0,1)*D;
    F drive=val(j,u,v,1)*H;
    for(int i:idx){
        F b=val(y[i],u,v);
        ds-=box[i]*val(y[i],u,v,0,1)*D+dt[i]*b;
        drive+=box[i]*val(y[i],u,v,1)*H+(4096*grad[i]+6*dt[i])*b;
    }
    require(ds<100&&abs(drive)<100,"sensitivity size");
    require(margin(1)>1e-9L&&margin(F(pct)/100)>1e-9L&&lead>1e-8L,"count");
    require(ds>0.01L&&drive+1e-6L<5.91L*ds,"slope");
    cout<<"small "<<id<<" "<<lo<<" "<<hi<<" "<<pct<<" 1 "<<int(ds*10000-0.1L)<<" "<<int(drive*10000+1.1L)<<endl;
}
void identity(){
    using namespace collapse;
    Precision bits(256);collapse::N=126;collapse::D=0;
    auto u=shoot(0,span(83290803,83290811,100000000)*6-2,0);
    auto v=shoot(0,-span(134111728050,134111728062,100000000000),1);
    auto det=u[2]*v[3]-u[3]*v[2];
    require(det.range().disjoint_from_zero(),"GHJ Jacobian");
    cout<<"identity "<<det.range().canonical(6)<<endl;
}
int main(int argc,char**argv){
    require(fegetround()==FE_TONEAREST,"rounding");
    bool ok=true;
    for(int j=1;j<argc;j++){
        try{int i=stoi(argv[j]);if(i==-1){far::check();::identity();}else test(i);}
        catch(const exception&e){cerr<<"error "<<argv[j]<<" "<<e.what()<<endl;ok=false;}
    }
    wave::tape.clear();wave::tape.shrink_to_fit();
    collapse::tape.clear();collapse::tape.shrink_to_fit();flint_cleanup_master();
    return ok?0:1;
}
