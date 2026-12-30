#include "gs.hpp"
#include <fstream>
const int radbits=74;
const int bb=159;
const int hh=162;
const int mm=3;
Y uniform(Map g){
    B R=two(-radbits);
    fixedDisk(g.h,g.p,g.c,two(-g.K));
    auto t=germ(g.h,g.p,g.c,g.dir,88,g.K);
    Y delta;delta.fill(21*R/diskWidth());
    if(g.c==2){
        B Q=rootQ(g.h,g.p,2);
        B Width=diskWidth();
        Z h=Z(g.h)+disk(Width),p=Z(g.p)+disk(Width),r(a());
        auto f=Field<Z>(r,h,p,0,2);
        Z b=-9*(r-2)*(r-2)*5*r*(r+3)*(6-r)*(2*r+3)/(6912*f.T);
        Z dis=f.Q*f.Q-4*b*f.N;
        acb_sqrt(dis.v,dis.v,bits);
        Z q=(-f.Q-dis)/(2*b);
        auto u=Field<Z>(r,h,p,q,2);
        Z l=u.Q/u.k;
        Z T=u.T,S=u.S,v=(7*p+(6+r)*q)/2,s=-p/2+(2*r-6)*q;
        Z F=5*(r+3)*(63+r*(27-r))/1728,G=5*r*(r+3)*(6-r)*(2*r+3)/1728;
        Z Fp=5*((63+r*(27-r))+(r+3)*(27-2*r))/1728;
        Z Gp=G*(1/r+1/(r+3)-1/(6-r)+2/(2*r+3));
        Z U=F*p-G*q,A=4*h-2*r*p-U/T;
        Z Ap=2*p-2*r*q-(Fp*p+F*q-Gp*q-U*v/T)/T;
        Z z=(p/192+(21+r)*q/192-(312+82*r)*q/1536-s*A-S*Ap)/(u.k*(1-l));
        B diff=upper((q-Z(Q)).norm()+two(-18)*z.norm()+two(-17));
        require(lt(diff,two(-12)),"germ bound "+show(diff));
        delta[2]=upper(2*diff*R/Width);
        delta[1]=upper(R+two(-18)*delta[2]);
        delta[0]=upper(R+two(-18)*delta[1]);
    }
    for(int j=0;j<800;j++){
        double r=dbl(t.r);
        double H=min({.032,.105*r,.105*abs(dbl(a()-t.r))});
        bool last=H>=abs(dbl(g.target-t.r));
        B d;arb_set_d(d.v,H*g.dir);if(last)d=g.target-t.r;
        B y=err(t.r+d/2,d/2);
        Y box=pointStep(t,d,88);
        Y w,end;
        for(int i=0;i<3;i++)w[i]=upper(delta[i]*2);
        for(int k=0;k<12;k++){
            Field<Z> e(Z(y),Z(box[0])+disk(w[0]),Z(box[1])+disk(w[1]),Z(box[2])+disk(w[2]));
            Z b=Z(d)/e.k;
            end=transport(delta,Y{},d,{(e.H*b).norm(),(e.P*b).norm(),ball(acb_realref((e.Q*b).v))});
            bool ok=true;
            for(int i=0;i<3;i++)if(!lt(maxb(end[i],delta[i]),w[i])){
                w[i]=upper(2*maxb(end[i],delta[i]));ok=false;
            }
            if(ok)break;
            require(k<11,"holomorphic transport");
        }
        delta=end;
        if(last){

            for(auto& v:delta)require(lt(v,two(-mm)),"complex endpoint "+show(v));
            return t.y;
        }
    }
    throw runtime_error("uniform steps");
}
B rstar(){return num("2.70417331880720891505657737527241501858710028838034378541429892200105");}
B place(Point x,int sign){
    State t=germ(x[1],x[2],2,1,87);
    int n=sign?79:40;
    for(int i=0;i<1200;i++){
        auto f=field(t.r,t.y);
        B v=speed(t.r,t.y), d;
        double h=min(.025,.105*dbl(t.r-a()));
        if(v.pos()){
            B delta=-f.T/v;
            if(lt(delta,two(sign?-90:-27))){
                auto c=corner(t,-1);
                if(!sign)return c.rc;
                B q=err(t.y[2],two(-74)),p=t.y[1]+span(0,2*delta)*q;
                B r=t.r+span(0,2*delta);
                B H=t.y[0]+span(0,2*delta)*p;
                B S=2*H+(3-5*r/2)*p+9*sqr(r-2)*q/4;
                B k=r*(6-r)*(13*r-18)/768,D=9*sqr(r-2)/4,V=speed(r,{H,p,q});
                B W=5*(r+3)*(r*(6-r)*(2*r+3)*q-(63+r*(27-r))*p)/1728;
                B C=((41*r*r+312*r-756)*q-8*(21+r)*p)/1536,L=4*H-2*r*p;
                B be=D*W/(k*V);
                B G=(p/2+(6-2*r)*q-D*(C+L*S)/k)/V;
                B m=upper(2*(mag(f.S)-mag(G)*f.T/be));
                B Q=(-2*H+(5*r/2-3)*p+err(0,m))/D;
                require(lt(-f.T/V,2*delta)&&V.pos()&&be.pos()&&arb_contains_interior(q.v,Q.v),"fine tube");
                B result=t.r-f.T/V;
                require(lt(num("1.45e-48"),sign*(result-rstar()))&&lt(sign*(result-rstar()),num("1.80e-48")),"gap");
                require(lt(0,sign*(result-rstar())-two(-205)),"endpoint ordering");
                return result;
            }
            h=min(h,.105*dbl(delta));
        }
        arb_set_d(d.v,h);pointStep(t,d,n,0);
    }
    throw runtime_error("collision steps");
}
void critical(){
    ifstream f("critical.txt");Point x[3];
    for(auto& a:x)for(int j=0;j<4;j++){string s;f>>s;a.push_back(num(s.c_str()));}
    Matrix J(3,Point(3));
    B b=two(-bb),w=two(-hh),R=two(-radbits),d=two(-130);
    Point slope(3),res(3);
    for(int id=0;id<2;id++){
        Map g(id,x[0]);
        Y y=uniform(g);
        for(int j=0;j<3;j++)res[j]=res[j]+g.dir*y[j];
        for(int i=0;i<2;i++){
            auto a=g.run(i?B(0):d,i?d:B(0),75,true);
            auto z=g.run(i?B(0):-d,i?-d:B(0),75,true);
            for(int j=0;j<3;j++){
                B val=err(g.dir*(a[j]-z[j])/(2*d),two(-mm)*(2*sqr(d/R)/R+16*b/sqr(R)));
                if(!id&&i)slope[j]=val;else J[j][id+i]=val;
            }
        }
    }
    auto C=inverse(J);
    B norm;
    for(int i=0;i<3;i++){
        B row;
        for(int j=0;j<3;j++){
            B v=-(i==j);for(int k=0;k<3;k++)addmul(v,C[i][k],J[k][j]);
            row=row+mag(v);
        }
        norm=maxb(norm,row);
        B test=row+(mag(dp(C[i],res))+w*mag(dp(C[i],slope)))/b;
        require(lt(test,B(11)/100)&&lt(norm,B(6)/1000),"graph constants");
        require(lt(test,B(1)/2),"graph");
    }
    Point X=x[0];for(int j=0;j<3;j++)X[j]=err(X[j],b);
    B whole=place(X,0);
    require(lt(num("2.70417"),whole)&&lt(whole,num("2.70418")),"collision interval");
    for(int i=1;i<=2;i++){
        int sign=2*i-3;
        Point y=x[i];y[3]=x[0][3]+sign*w;
        auto left=Map(0,y).run(0,0,89,true),right=Map(1,y).run(0,0,89,true);
        Point z(3);for(int j=0;j<3;j++)z[j]=left[j]-right[j];
        B rad=two(-202);
        for(int j=0;j<3;j++){
            B v=norm+mag(dp(C[j],z))/rad;
            require(lt(v,1)&&lt(mag(x[0][j]-y[j])+rad,b),"endpoint image "+show(v));
            y[j]=err(y[j],rad);
        }
        place(y,sign);
    }
    cout<<"slope "<<decimal(err(x[0][3],w)/sqr(pi()),47)<<" steps "<<steps<<endl;
}
int main(int argc,char** argv){
 try{
 require(argc==2,"bits");flint_set_num_threads(1);bits=stoi(argv[1]);
 require(bits==256||bits==512,"precision");
 cout<<"critical "<<bits<<" halfwidth 2^-162 norm < 0.006 image < 0.11"<<endl;
 critical();cout<<"opposite offsets 1.45e-48 1.80e-48"<<endl;
 cout<<"verified"<<endl;
 }catch(exception& e){cerr<<e.what()<<" steps "<<steps<<endl;return 1;}
 flint_cleanup();
}
