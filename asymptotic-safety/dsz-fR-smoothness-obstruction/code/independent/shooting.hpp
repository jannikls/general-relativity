#include "right.hpp"
using Mat=vector<V>;
State shoot(int i,A h,A p,int n,bool prove){
    int c=i==0?1:i==3?3:2,dir=(i%2)?-1:1;
    A r=c==3?h:c==2?a0():A(0);

    State init=c==3?State{-(6+r)*p/6,p,p*qr(r)}:State{h,p,0};
    Path y(point,r,init);
    start(y,dir*pow2(-startPower(c)),n,c);
    ComplexTrack track;if(prove)track.e=analyticDisk(h,p,c);
    march(y,i<2?dec("1.19"):dec("2.54"),n,-1,.121,.023,c==3?h:i==2?dec("2.60"):A(0),prove?&track:nullptr);
    if(prove)for(auto& x:track.e)check(x<1,"complex radius "+str(x));
    return y.point();
}
A halfSlope(){return pow2(-163);}
V refine(V x,bool joint,int n,bool prove){
    int size=joint?6:3;
    V defect(size),slope(size);
    Mat jac(size,V(size));
    A b=pow2(strip?-160:-194),d=pow2(prove?(strip?-132:-148):-79);
    for(int i=0;i<(joint?4:2);i++){
        int a=i==0?0:i==3?4:1,k=i==0?3:a+1,idx=i<2?0:3,sign=i%2?-1:1;
        auto y=shoot(i,x[a],x[k],n,prove);
        for(int j=0;j<3;j++)defect[idx+j]=defect[idx+j]+sign*y[j];
        for(int v:{a,k})if(v<size||strip){
            A dh=v==a?d:A(0),dp=v==k?d:A(0);
            auto P=shoot(i,x[a]+dh,x[k]+dp,n,false),M=shoot(i,x[a]-dh,x[k]-dp,n,false);
            for(int j=0;j<3;j++){
                A u=sign*(P[j]-M[j])/(2*d);
                if(prove){
                    A R=smallR();
                    u=inflate(u,(2*d*d/R+12*b)/(R*R));
                }
                if(v<size)jac[idx+j][v]=u;else slope[idx+j]=u;
            }
        }
    }
    arb_mat_t mat,inv;
    arb_mat_init(mat,size,size);arb_mat_init(inv,size,size);
    for(int i=0;i<size;i++)for(int j=0;j<size;j++)arb_set(arb_mat_entry(mat,i,j),mid(jac[i][j]).t);
    check(arb_mat_inv(inv,mat,prec),"inverse");
    Mat C(size,V(size));
    for(int i=0;i<size;i++)for(int j=0;j<size;j++)arb_get_mid_arb(C[i][j].t,arb_mat_entry(inv,i,j));
    arb_mat_clear(inv);arb_mat_clear(mat);
    A worst;
    for(int i=0;i<size;i++){
        A shift;
        for(int j=0;j<size;j++)mac(shift,C[i][j],defect[j]);
        if(!prove){x[i]=mid(x[i]-shift);continue;}
        A score=norm(shift/b);
        if(strip){
            A response;for(int j=0;j<size;j++)mac(response,C[i][j],slope[j]);
            score=score+norm(response*halfSlope()/b);
        }
        for(int j=0;j<size;j++){
            A u=i==j?-1:0;
            for(int k=0;k<size;k++)mac(u,C[i][k],jac[k][j]);
            score=score+norm(u);
        }
        check(score<1,"Newton norm "+str(score)+" shift "+str(shift/b));
        worst=max(worst,up(score));
        x[i]=inflate(x[i],b);
    }
    if(strip)x[3]=inflate(x[3],halfSlope());
    if(prove)cout<<"inclusion "<<size<<" "<<str(worst,9)<<" ";
    return x;
}
V match(vector<string> seeds,bool joint){
    V x;
    for(auto& s:seeds)x.push_back(dec(s));
    if(!joint)x[3]=x[3]*pi2();
    for(int n:{33,52,80})x=refine(x,joint,n,false);
    x=refine(x,joint,83,true);
    auto L=shoot(0,x[0],x[3],43,false),M=shoot(1,x[1],x[2],43,false);
    for(int j=0;j<3;j++)check(arb_overlaps(L[j].t,M[j].t),"left mismatch");
    if(joint){
        auto U=shoot(2,x[1],x[2],46,false),V=shoot(3,x[4],x[5],46,false);
        for(int j=0;j<3;j++)check(arb_overlaps(U[j].t,V[j].t),"right mismatch");
    }
    cout<<"origin "<<str(x[0]/pi2(),27)<<" "<<str(x[3]/pi2(),27)<<endl;
    return x;
}
void jointRoot(){
    auto x=match({".25417520684","-.15277623111","-.33683604282","-.32480073838","2.60615256143",".32818357613"},true);
    A R=x[4],P=x[5];
    State y{-(6+R)*P/6,P,qr(R)*P};
    auto f=field(R,y);
    A v=velocity(R,y),be=beta(R),s0=(2*R-6)*y[2]-P/2;
    A z=(f.v+f.u*s0/v)/(f.k*(1-be)),sd=s0+f.D*z;
    A tensor=f.u/v,scalar=(f.v-f.k*z)/sd;
    check(0<v&&0<sd&&tensor<0&&0<scalar&&norm(tensor+scalar)<pow2(-156),"trace cancellation");
    near(R,"2.6061525614263624078650229302023042733505635","5e-44");
    cout<<"joint "<<str(R,47)<<" p "<<str(P,37)<<" beta "<<str(be,25)<<" z "<<str(z,17)
        <<" derivatives "<<str(v,17)<<" "<<str(sd,17)<<" residues "<<str(tensor,17)<<" "<<str(scalar,17)<<endl;
    six(R,P);
}
