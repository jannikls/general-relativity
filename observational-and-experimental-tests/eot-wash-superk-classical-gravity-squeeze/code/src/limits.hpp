#pragma once
#include "ball.hpp"
// Integrate the triangular density autocorrelation of a pair of cubes.
B cubeF(const B& z,const B& a){
    B b=sqroot(sq(z)+sq(a)), c=sqroot(sq(b)+sq(a));
    auto J1=[&](B t,B r){
        if(arb_is_zero(t.t))return sq(a)/2;
        return (a*r+sq(t)*asinhb(a/t))/2;
    };
    auto J3=[&](B t,B r){return (a*powb(r,3)+3*sq(t)*J1(t,r))/4;};
    B m=2*a*asinhb(a/b);
    if(!arb_is_zero(z.t))m=m-z*atnb(sq(a)/(z*c));
    B s00=(2*a*J1(b,c)+sq(z)*m)/3;
    B s10=(J3(b,c)-J3(z,b))/3;
    B s11=(powb(c,5)-2*powb(b,5)+powb(z,5))/15;
    return sq(a)*s00-2*a*s10+s11;
}
B lpf(const B& G){
    B a(".046"),L(".376");
    auto F=[&](B z){return cubeF(z,a);};
    B I=(2*F(a)-2*F(0)-F(L+a)-F(L-a)+2*F(L))/(2*pi());
    // For R <= 100 nm. 1-exp(-R^2 k^2) <= R^2 k^2, 1-cos <=2, Parseval.
    B Imin=I-2*sq(B("1e-7"))*powb(a,3);
    B y=sq(B("1.74e-15"))*powb(a,6)/(4*sq(4*pi()*G)*Imin);
    cout<<"I2(0) "<<I<<" y_cap "<<y<<" x_floor "<<1/(4*y)<<"\n";
    between(y,"9.9178e-13","9.91783e-13");
    return 1/(4*y);
}
B poisson(int n){
    auto cdf=[&](B m){
        B t(1);for(int j=n;j>0;j--) t=1+m*t/j;
        return ex(-m)*t;
    };
    B l(400),u(420),p(".05");
    check(cdf(u)<p && p<cdf(l),"Poisson initial");
    for(int i=0;i<88;i++){
        B m=(l+u)/2,v=cdf(m);
        if(v<p)u=m;else{check(p<v,"Poisson unresolved");l=m;}
    }
    return hull(l,u);
}
B signal(){
    // 16-point Gauss-Legendre on each 1 MeV panel. Cauchy remainder in PROOF.md.
    constexpr int n=16; B x[n],w[n],J;
    for(int j=0;j<n;j++)arb_hypgeom_legendre_p_ui_root(x[j].t,w[j].t,n,j,prec);
    ifstream f("efficiency.csv");string s;getline(f,s);int panels=0;
    while(getline(f,s)){
        replace(s.begin(),s.end(),',',' ');istringstream row(s);int lo,hi,c,y;row>>lo>>hi>>c>>y;
        check(bool(row)&&y>227&&y<2041,"efficiency");
        for(int i=max(lo,20);i<min(hi,80);i++){
            check(i==20+panels++,"continuity");
            for(int j=0;j<n;j++){
                B E=i+(1+x[j])/2,t=E/B(".51099895"),d=1+2*t,l=lnb(d);
                B kn=2*pi()*sq(B("2.8179403e-13"))*((1+t)/sq(t)*(2*(1+t)/d-l/t)+l/(2*t)-(1+3*t)/sq(d));
                B fp=1-kn*B("3.343e23")/B(".016");
                B u=sq(E*B("1.8")/B("197.327"));
                check(0<fp && fp<1,"pair");
                J=J+w[j]/2*64*B(".8")*(y-227)/1814*fp*sq(1-u/8)*ex(-u/2)/E;
            }
        }
    }
    check(panels==60,"panels");
    return widen(J,B("2e-28"));
}
B tied(B K,int n,B P,B t){
    // Solve P R^n (1+(tR)^2)=K. Both endpoints certified at every bisection.
    B a(0),b("1e-5");
    auto f=[&](B r){return P*powb(r,n)*(1+sq(t*r));};
    check(f(a)<K && K<f(b),"cutoff endpoints");
    for(int i=0;i<84;i++){
        B r=(a+b)/2; if(f(r)<K)a=r;else{check(K<f(r),"cutoff unresolved");b=r;}
    }
    return hull(a,b);
}
void tradeoff(){
    B G("6.67430e-11"),h("1.054571817e-34"),c(299792458),m("1.66053906660e-27");
    B D=G*h/(4*sqroot(pi())),A=3*sq(h)/(4*powb(sqroot(4*pi()),3));
    B U=lpf(G);
    B omega("1e-9"), H=B("67900")/B("3.085677581491367e22");
    B dt=12*sq(pi())*omega*powb(H/(2*pi()*25),3);
    B C=B(".75")*sq(4*pi()*G)/(B("3.3e-67")*powb(c,3));
    B PX=3*sq(h)*B("3.7e-3")/(4*sq(m));
    cout<<"LVK Dt "<<dt<<" x_cov(rounded ceiling) "<<C<<" A "<<A<<" D "<<D<<" PX "<<PX<<"\n";
    between(dt,"3.25e-67","3.3e-67");between(C,"5.9335e22","5.9336e22");
    B J=signal();
    B Nt=B("22.5e9")*1497*86400*B("6.02214e23")/B("18.01528");
    B k=G*sq(B("1.602176634e-19"))/(12*sq(pi())*sqroot(pi())*B("8.8541878128e-12")*powb(c,3));
    B count=k*Nt*J;
    cout<<"K "<<k<<" J "<<J<<" Nt "<<Nt<<" count.m3 "<<count<<"\n";
    between(count,"1.1193e-22","1.1194e-22");
    ifstream f("angles.csv");string s;getline(f,s);int total=0,markers=0;
    while(getline(f,s)){
        replace(s.begin(),s.end(),',',' ');istringstream row(s);
        int x,y,deg,n,full;row>>x>>y>>deg>>n>>full;
        check(bool(row)&&abs((y-683)*250-1710*n)<855,"bin"); total+=n;markers+=n*full;
    }
    check(markers==376 && total==377,"SK counts");
    B K[3]={D,A*U,A*C}; string labels[3]={"DP","ultra","cov"};
    B tX=B("140000")/B("6.582119569e-16")/c, tH=B("1e14")/c, tS=B("20e6")/B("6.582119569e-16")/c;
    for(int N:{markers,total}){
        B ul=poisson(N),p=D*ul*B("1.05")/count;
        cout<<"N "<<N<<" UL "<<ul<<" padded "<<ul*B("1.05")<<" Psk "<<p<<"\n";
        between(p,"3.813e-21","3.824e-21");
        for(int i=0;i<3;i++){
            int n=i==0?3:5;
            B r=root(K[i]/p,n),rx=root(K[i]/PX,n);
            B xen=tied(K[i],n,PX,tX),heat=tied(K[i],n,B("1e-11"),tH);
            // Upper envelope of the SK bound from the least suppressed energy 20 MeV.
            B sk=tied(K[i],n,p,tS),cut=i==2?heat:xen;
            check(rx<r && sk<cut && (i==2?xen<heat:heat<xen),"dominance");
            cout<<labels[i]<<" coeff "<<K[i]<<" white[nm] "<<r*B("1e9")<<" Xwhite "<<rx*B("1e9")<<" cut[nm] "<<cut*B("1e9")
                <<" Xcut "<<xen*B("1e9")<<" heat "<<heat*B("1e9")<<" SKcut_at_most "<<sk*B("1e9")<<"\n";
            if(i==0){between(r,"6.379e-9","6.386e-9");between(cut,"4.457e-11","4.459e-11");}
            if(i==1){between(r,"2.619e-8","2.622e-8");between(cut,"5.05e-10","5.051e-10");}
            if(i==2){
                between(r,"4.927e-6","4.931e-6");between(cut,"6.443e-8","6.444e-8");
                B end=hull(B("37.06e-6"),B("37.07e-6"));
                cout<<"ratios conditional on Gaussian endpoint "<<end/r<<" "<<end/cut<<"\n";
            }
        }
    }
    // Interface inequalities exported to the independent Lean proof.
    between(U,"2.5205e11","2.5208e11");between(A,"1.8724e-70","1.8725e-70");
    between(D,"9.9276e-46","9.9277e-46");between(PX,"1.1192e-17","1.11923e-17");
    between(tX,"7.094e11","7.095e11");between(tH,"3.33e5","3.34e5");
}
