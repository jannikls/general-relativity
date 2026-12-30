// Simultaneous power series for G' and f''; G is an independent variable.
// Derivatives are taken at fixed inner or outer coordinate.
namespace transport {
struct Jet{
 B v,d;
 Jet(long a=0):v(a){}
 Jet(B a,B b=0):v(a),d(b){}
 friend Jet operator+(Jet a,Jet b){return {a.v+b.v,a.d+b.d};}
 friend Jet operator-(Jet a,Jet b){return {a.v-b.v,a.d-b.d};}
 friend Jet operator*(Jet a,Jet b){return {a.v*b.v,a.v*b.d+a.d*b.v};}
 friend Jet operator/(Jet a,Jet b){B q=a.v/b.v;return {q,(a.d-q*b.d)/b.v};}
};
B size1(Jet j){return absb(j.v)+absb(j.d);}
B size1(B b){return absb(b);}
Jet fat(Jet j,B e){return {widen(j.v,e),widen(j.d,e)};}
B fat(B b,B e){return widen(b,e);}
template<class S>using State=array<S,3>;
template<class S>struct Local{
 S a,b,c,q,A,J,H;
 Local(S u,S d,S x,S e2,S w){
   S r1=(0-4*u*d)*x,r2=2*u*(2*u-2-d)*x*x,r3=4*u*u*x*x*x,r4=u*u*x*x*x*x;
   A=d*(d+2)+6*u*e2+r1+r2+r3+r4;
   J=r1+2*r2+3*r3+4*r4;H=2*r2+6*r3+12*r4;
   a=1-w;b=(0-2*u)*x*(1+x);q=(0-u)*x*x;c=6+d+b-q;
 }
 State<S> initial(S vel)const{return {1,vel+S(B(5)/2),(a*J*vel+4*J-a*H)/A};}
 State<S> advance(State<S> v,B t,bool horizon,int N)const{
   // Majorize f and G/128 together in the dual number algebra.
   B r=2*absb(t),M=size1(c)+128+size1(b)*r+size1(q)*sq(r);
   B lead=horizon?B(2):1/size1(S(1)/a);
   B bound=horizon?r*(1+B(4)/N+M/(N*N)):
             2*r*(1+B(3)/N)+sq(r)*(1+B(5)/N+M/(N*(N-1)));
   insist(bound<lead&&(2*size1(b)*r+4*size1(q)*sq(r))<128*N,"tail induction");
   vector<S> f(N),g(N);f[0]=v[0];g[0]=v[2];
   f[1]=v[1]-S(B(5)/2)*v[0];
   for(int n=1;n<N;n++){
     if(horizon||n>=2){
       int j=n-(horizon?1:2);
       S rhs=g[j]-(j*(j+5)+c)*f[j];
       if(j>=1)rhs=rhs-b*f[j-1];
       if(j>=2)rhs=rhs-q*f[j-2];
       if(!horizon)rhs=rhs-2*(n*n-1)*f[n-1];
       f[n]=rhs/(horizon?S(2*n*(n+2)):a*(n*(n-1)));
     }
     g[n]=((0-2*b)*f[n-1]-(n>1?4*q*f[n-2]:S(0)))/n;
   }
   B E=0;
   for(int n=N-4;n<N;n++)E=E+(size1(f[n])+size1(g[n])/128)*ipow(r,n);
   E=E*two(1-N);
   S F=0,D=0,G=0;
   for(int n=N-1;n>=0;n--){D=D*S(t)+F;F=F*S(t)+f[n];G=G*S(t)+g[n];}
   F=fat(F,E);D=fat(D,E*(N+1)/absb(t));G=fat(G,128*E);
   return {F,S(1+t)*D+S(B(5)/2)*F,G};
 }
 array<State<S>,3> matrix(B t,int N)const{
    array<State<S>,3> mat{};
    for(int i=0;i<3;i++){State<S> unit{};unit[i]=1;mat[i]=advance(unit,t,false,N);}
    return mat;
 }
};
template<class S> State<S> mv(const array<State<S>,3>&m,const State<S>&v){
 State<S> w{};for(int i=0;i<3;i++)for(int j=0;j<3;j++)w[i]=w[i]+m[j][i]*v[j];return w;
}
B chart(bool inner,B nu,B d0){
 const int N=224;
 B E=two(-205),x=inner?B(1):B(27),stop=two(inner?31:-62),u=B(529)/100;
 Jet eps(span(0,E),span(-E,0)),e2=eps*eps,d(widen(d0,24*sq(E)),widen(0,24*sq(E)));
 auto local=[&](){return Local<Jet>(u,d,inner?eps*Jet(x):Jet(x),e2,(inner?Jet(1):e2)/Jet(sq(x)));};
 State<Jet> v,w;
 if(inner){
    auto h=local();
    v=w=h.advance(h.initial(0),B(3)/8,true,N);x=B(11)/8;
 }else{
    auto h=local();
    B err=widen(0,2700000*sq(E));
    v=h.initial(Jet(-27,err));w=h.initial(Jet(-108,err));
 }
 int count=0;
 while(inner?x<stop:stop<x){
    B next=point(x*(inner?(x<2?B(17)/16:B(9)/8):B(7)/8));
    if(inner?!(next<stop):!(stop<next))next=stop;
    auto m=local().matrix(next/x-1,N);
    v=mv(m,v);if(!inner)w=mv(m,w);
    x=next;count++;
 }
 insist(arb_equal(x.a,stop.a),"chart endpoint");
 if(inner)w=v;
 auto angle=[&](State<Jet> y){return ang(nu*y[0].v/y[1].v);};
 insist((v[1].v*w[1].v).sign()==1,"phase cut");
 B theta=span(angle(v),angle(w));
 B p=span(v[1].v,w[1].v),q=span(v[0].v,w[0].v);
 B der=nu*(p*span(v[0].d,w[0].d)-q*span(v[1].d,w[1].d))/sq(p);
 cout<<(inner?"INNER":"OUTER")<<" "<<count<<" "<<theta.show(28)<<" derivative "<<der.show(6)<<endl;
 insist(absb(der)<two(-30),"phase sensitivity");
 return theta;
}
void series(B D){
 B nu=root(-D),d=B(1)/4-D,F=ex(pi()/nu);
 cout<<"NU "<<nu.show(46)<<"\nFACTOR "<<F.show(45)<<endl;
 B a=chart(true,nu,d),b=chart(false,nu,d);
 B H=1000*(2*two(-62)+two(-205)),last;
 insist(H<two(-49)&&B(45)/100<nu&&nu<B(46)/100,"middle");
 // Chart lifts may differ by an integer multiple of pi.
 B L=(b-a)/nu+93*ln(2);
 while(L<143)L=L+pi()/nu;
 for(int k=1;k<=5;k++){
    B box=widen(L,2*H/nu);
    insist(ex(-box)<two(-205),"parameter range");
    B T=1/(4*pi()*(1+ex(box)));
    cout<<"ROOT "<<k<<" "<<box.show(21)<<" "<<T.show(19)<<endl;
    if(k>1){
      B r=last/T;
      cout<<"RATIO "<<k-1<<" "<<r.show(19)<<" relative "<<(r/F-1).show(5)<<endl;
      insist(absb(r/F-1)<decimal("1e-10"),"temperature ratio");
    }
    last=T;L=L+pi()/nu;
 }
}
int anchor(const Basis& K,B mu,B eps){
 B u=sq(mu),e2=sq(eps),v=mu*root(1-e2),d=B(1)/4-K.eigen(v,0,158)-u*e2;
 Local<B> h(u,d,eps,e2,1);insist(0<h.A,"A horizon");
 auto y=h.advance(h.initial(0),B(3)/8,true,168);
 B x=eps*11/8;
 while(mu*x<26){
    B step=x<2*eps?B(1)/16:B(1)/8;
    Local<B> a(u,d,x,e2,e2/sq(x));
    y=mv(a.matrix(step,168),y);
    x=x*(1+step);
 }
 B w=y[1]+(mu*x*span(B(1)/2,2)-B(5)/2)*y[0];
 insist(24<mu*x&&w.sign(),"shoot "+mu.show(6)+" "+w.show(8));
 return w.sign();
}
}
void radial(const Basis& K,B D){
 transport::series(D);
 map<int,vector<int>> samples={{2,{35,241}},{3,{35,100,208,241}},
 {4,{35,60,120,190,224,241}},{6,{35,44,62,125,198,219,234,241}},
 {8,{35,40,47,63,97,133,170,200,220,231,237,241}}};
 for(auto &row:samples){
   cout<<"SCAN "<<row.first;int expected=-1;
   for(auto m:row.second){
     int r=transport::anchor(K,B(m)/100,1/ipow(10,row.first));
     cout<<" "<<m<<(r>0?"+":"-")<<flush;
     insist(r==expected,"anchor");expected=-expected;
   }
   cout<<endl;
 }
}
