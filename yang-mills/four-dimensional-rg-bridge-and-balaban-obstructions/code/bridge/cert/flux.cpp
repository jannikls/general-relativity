// Included in bridge.cpp. Compact 2D and 4D tori of side 2.
struct J { A x,d;
  friend J operator+(J a,J b){return {a.x+b.x,a.d+b.d};}
  friend J operator*(J a,J b){return {a.x*b.x,a.x*b.d+a.d*b.x};}
  friend J operator*(A a,J b){return {a*b.x,a*b.d};}
};
J powj(J a,int n){return {power(a.x,n),n*power(a.x,n-1)*a.d};}
A tor(int g,A b,int n,bool twist,bool blocked){
  A sum=1,t=1,D=B(g,b);
  for(int j=1;j<=32;j++){
    A c=B(g+j,b)/D;
    sum=sum+(g?1:2)*((twist && (j%2))?-1:1)*(blocked?power(power(c,4),n*n/4):power(c,n*n));
    t=t*b/(2*(g+j));
  }
  t=t*b/(2*(33+g));
  require(t<1 && b<1,"planar remainder");
  return inflate(sum,4*power(t,n*n));
}
void planar(int g,A b){
  for(int n:{2,4,8}){
    A z=tor(g,b,n,false,false),w=tor(g,b,n,true,false);
    A y=tor(g,b,n,false,true),v=tor(g,b,n,true,true);
    A d=loga((1+w/z)/(1+v/y));
    require(d.contains_zero() && abs(d)<power(q(1,10),60),"torus");
    cout<<"planar "<<g<<" N="<<n;show("Z",z,22);show("twist",w,22);
    show("p",(1-w/z)/2,56);show("d",d,55);cout<<"\n";
  }
}
// Cauchy remainder from the raw partition and 24 planar + 64 cube terms.
void retained(int,A,A);
struct Tiny {
  int g;
  A b,err,derr;
  Tiny(int group,A beta):g(group),b(beta){
    A r=g?q(2,5):q(7,25),m=q(101,100)*b/r,ur=u(g,r);
    A H=power(F(g,96*r/45),45)+power(F(g,r),96)*(1+24*(g?1:2)*power(ur,4)+64*mult(g,1)*power(ur,6));
    require(m<q(1,20),"tiny");
    err=upper(H*power(m,8)/(1-m));
    derr=upper(3*H*power(m,8)*(8-7*m)/power(1-m,2)+96*b*err);
  }
  J link(A x,A v)const{
    if(arb_is_zero(x.v))return {0,b*v/(2+2*g)};
    A h=u(g,b*x);
    return {h,b*v*(1-h*h-(1+2*g)*h/(b*x))};
  }
  J Z(A a,A t,bool twist)const{
    J r=link(1+(a-1)*t,a-1),s=link(1-t,-1);
    J planes=powj(r,4)+A(3)*powj(s,4);
    J cubes=powj(s,6)+powj(s,3)*powj(r,3);
    J approx=J{1,0}+A((g?1:2)*(twist?4:6))*planes+A(32*mult(g,1))*cubes;
    return {inflate(approx.x,err),inflate(approx.d,derr)};
  }
  A match(A a)const{
    return loga(Z(a,1,false).x)+24*(loga(F(g,a*b))-a*loga(F(g,b)))-loga(Z(1,0,false).x);
  }
  void run()const{
    A l=1,h=q(101,100);
    require(match(l)<0 && match(h)>0,"matching");
    for(int i=0;i<60;i++){
      A x=mid((l+h)/2),v=match(x);
      if(v<0)l=x;
      else if(v>0)h=x;
      else{
        A j=mid((x+l)/2),k=mid((x+h)/2);
        if(match(j)<0)l=j;
        if(match(k)>0)h=k;
        break;
      }
    }
    A a=hull(l,h),delta=0;
    require(a>1 && a<q(101,100),"a");
    cout<<"tiny "<<g;show("b",b,20);show("aLo",l,20);show("aHi",h,20);
    show("zErr",err,26);show("dErr",derr,26);cout<<"\n";
    for(int i:{0,1,2,3,4}){
      A t=q(i,4);
      J z=Z(a,t,false),w=Z(a,t,true);
      A R=w.x/z.x,qt=w.x/(z.x+w.x),response=w.d/w.x-z.d/z.x;
      // Direct log P derivative and weighted insertion agree in balls.
      A check=(z.d+w.d)/(z.x+w.x)-z.d/z.x;
      require(arb_overlaps(check.v,(qt*response).v),"path identity");
      cout<<"path "<<g;show("t",t,2);show("R",R,25);show("B",response,25);show("qB",qt*response,25);
      cout<<"\n";
      if(i==0)delta=-loga((1+R)/2);
      if(i==4)delta=delta+loga((1+R)/2);
      if(i<3)require(response>0,"positive insertion");
    }
    A integral=0;
    for(int k=0;k<24;k++){
      A r,v;arb_hypgeom_legendre_p_ui_root(r.v,v.v,24,k,precision);
      A t=(1+r)/2;
      require(t>0 && t<1 && v>0,"quadrature");
      J z=Z(a,t,false),w=Z(a,t,true);
      integral=integral+v/2*w.x/(z.x+w.x)*(w.d/w.x-z.d/z.x);
    }
    A M=206*b,gap=2+M-expa(M);
    require(gap>0,"complex disk");
    integral=inflate(integral,4*96*b*expa(M)/gap*power(q(1,4),48)*4/3);
    require(integral>0 && arb_overlaps(integral.v,delta.v),"integrated defect");
    cout<<"gauss "<<g;show("integral",integral,25);cout<<"\n";
    retained(g,b,a);
    require(delta>0,"signed log");
    cout<<"exact4 "<<g;show("minusD",delta,25);cout<<"\n";
  }
};
// 4D side two, retained endpoint. Every coarse face is a commutator.
void retained(int g,A b,A a){
  A x=a*b;
  require(x<1,"commutator window");
  array<J,2> Z{};
  for(int twisted=0;twisted<=1;twisted++){
    array<J,13> coeff{};
    A D=B(g,x),u0=u(g,x),fac=1,H=0,Hd=0;
    J h{0,0},one{1,0};
    for(int n=1;n<=12;n++){
      A c=B(g+n,x)/D;
      A dc=c*(n+x*(u(g+n,x)-u0));
      J p=powj({c,dc},4);coeff[n]=p;
      H=H+mult(g,n)*p.x;Hd=Hd+mult(g,n)*abs(p.d);
      h=h+A((twisted && (n%2))?-2:2)*p;
      fac=fac*x/(2*(g+n));
    }
    fac=fac*x/(2*(13+g));
    A E=2*mult(g,13)*power(fac,4),Ed=56*E;
    if(!g){
      h.x=inflate(h.x,E);h.d=inflate(h.d,Ed);
      Z[twisted]=one+h; // U(1) retains just the 12 factor in the ratio.
      continue;
    }
    J z=one;
    for(int i=0;i<6;i++)for(int n=1;n<=12;n++){
      A s=(twisted && !i && (n%2))?-1:1;
      z=z+s*coeff[n];
      for(int j=i+1;j<6;j++)for(int m=1;m<=12;m++){
        z=z+(s*(i+j==5?1:1+min(n,m)))*(coeff[n]*coeff[m]);
      }
    }
    A rest=6*E*power(1+H+E,5);
    A restd=6*Ed*power(1+H+E,5)+30*E*power(1+H+E,4)*(Hd+Ed);
    int choose[7]={1,6,15,20,15,6,1};
    for(int k=3;k<=6;k++){
      rest=rest+choose[k]*power(H,k);
      restd=restd+choose[k]*k*power(H,k-1)*Hd;
    }
    Z[twisted]={inflate(z.x,rest),inflate(z.d,restd)};
  }
  auto [z,w]=Z;
  A R=w.x/z.x,response=w.d/w.x-z.d/z.x;
  require(R<1 && response<0,"retained response");
  cout<<"retained "<<g;show("b",b);show("a",a);show("R",R);show("dlogx",response,23);show("B",response*(a-1)/a,29);cout<<"\n";
}
void strong(){
  A x=q(4,5),y=inv(0,u(1,x));
  for(int g:{1,0}){
    A b=g?x:y;
    planar(g,b);
    for(A s:{q(1,1000),q(1,250)})Tiny(g,g?s:inv(0,u(1,s))).run();
    retained(g,b,1);retained(g,b,q(11,10));
  }
  A s=q(1,5),z=(expa(2*s)-1)/(expa(2*s)+1);
  require(5*z<1 && 5*u(0,y)<1 && 5*u(1,q(8232,10000))>1,"windows");
  cout<<"rates";show("su",5*z);show("u1",5*u(0,y));show("fail",5*u(1,q(8232,10000)));
  show("suCut",loga(q(3,2))/2);show("abCut",inv(0,q(1,5)));show("suMatchCut",inv(1,q(1,5)));cout<<"\n";
  for(int n:{2,4,8,16,32})for(int g:{1,0}){
    A rho=g?5*z:5*u(0,y);
    A bound=(g?1:2)*n*n*power(rho,n*n)/5;
    cout<<"area "<<g<<" N="<<n;show("logBound",loga(bound));cout<<"\n";
  }
}
// Fixed 2^4 torus: transfer lower bound, real moment tail, coarse comparison.
struct Coarse {
  A base,H,T;
  Coarse(int g,A x):base((g?1:2)*power(u(g,x),4)){
    A y=x/(2*(g+1)),z=y*x/(2*(g+2));
    require(x<3,"factorial envelope");
    // T covers all n>=2. For x<3 a ratio at n=2 is at most (4/3)^2/16.
    T=q(9,8)*mult(g,2)*power(z,4);
    H=mult(g,1)*power(u(g,x),4)+T;
  }
  A upperZ()const{return 1+6*(base+T)+power(1+H,6)-1-6*H;}
  A upperP()const{return base+T+H*(power(1+H,5)-1);}
};
void finite(int g,A b,bool small){
  A r=g?q(2,5):q(7,25);
  A h=96*b/45,c=power(F(g,b),96);
  A U=power(F(g,h),45)/c;
  A v=(g?1:2)*power(u(g,b),4);
  require(1+24*v>Coarse(g,b).upperZ(),"deletion N2");
  if(small){
    // Even raw coefficients are nonnegative, so only the true raw tail
    // needs a majorant for the upper estimate.
    A main=1+24*v+64*mult(g,1)*power(u(g,b),6);
    U=main+power(b/r,8)*power(F(g,96*r/45),45)/c;
  }
  A a=root([&](A x){return 24*(loga(F(g,x*b))-x*loga(F(g,b)))-loga(U);},1,4,100);
  A pf=4*v/U,pc;
  if(small){
    pc=Coarse(g,b*a).upperP();
    require(pf>pc,"transfer sign");
  }else{
    Density D(g,b*a/4);
    A odd=D.mass(1)+D.tail,even=D.mass(0)+D.tail;
    // The local ratio compares k(-U) and k(U).
    require(odd+even<1,"coarse sign envelope");
    pc=odd/(1-even+odd);
  }
  A bottom=loga((1-pc)/(1-pf));
  cout<<"transfer "<<g;show("b",b);show("ZU",U);show("aMax",a);show("pFmin",pf,20);
  show("pCmax",pc,20);show("minusDmin",bottom,20);cout<<"\n";
}
void boxes(){
  for(A s:{q(1,10),q(3,20),q(4,5)}){
    for(int g:{1,0})finite(g,g?s:inv(0,u(1,s)),s<q(1,2));
  }
}
