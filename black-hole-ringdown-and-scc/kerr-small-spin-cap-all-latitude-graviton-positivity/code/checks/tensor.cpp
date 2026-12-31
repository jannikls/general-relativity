// Independent full small-p test. See independent.cpp for the connection and arithmetic.
#define main other_program
#include "independent.cpp"
#undef main
#include <thread>
#include <atomic>
// Complex disk in e, one Bernstein ellipse, rest real, t-sliced.
Ball majorant(Ball p,Ball t,Ball beta,Ball ImT){
  Ball e=rat(1,1000),ray=(1+I())/root(2),r0=rat(5,2);
  Ball B=norm(beta),T=norm(t),P=norm(p);
  demand(B<18 && T<3 && P<dec("0.3"),"ellipse norms");
  Ball u=4,v=rat(3,100),g=high(B/87),r=100;
  auto polynomial=[&](Ball z){return t+z*(p+z);};
  auto sigma=[&](Ball z){return (3*(p+2*z)/2+I()*beta)/polynomial(z);};
  while(r0<r){
    Ball l=high(r*127/128);
    if(l<r0)l=r0;
    Ball h=r-l,R=span(l,r),z=R*ray,K=polynomial(z),s=sigma(z);
    Ball potential=norm(s*(z*s-1)+z*(3-s*(p+2*z))/K)+norm(z*s)/900;
    Ball rate=high(real((2*z*s-1+I()*K)/R))+(1+norm(K))/900;
    Ball grow=high(expb(h*rate)),L=maxb(1,grow)*h,W=L*h/2;
    if(rate<dec("-0.0001") || dec("0.0001")<rate){
      L=high((expb(h*rate)-1)/rate);
      W=high((expb(h*rate)-1-h*rate)/sq(rate));
    }
    Ball den=l-potential*W;
    demand(0<den,"ellipse step");
    u=high((u+L*v)*l/den);
    v=high(grow*v+L*potential*u/l);
    g=high(g+imag(beta*ray/K)*h);
    r=l;
  }
  Ball z=ray*r0,A=norm(polynomial(z));
  Ball pref=A*root(A)*expb(g);
  Ball sum=1,der=2+T,last=1,previous;
  for(int n=0;n<150;n++){
    Ball first=B+P*(n+rat(1,2)+T)+e*(n+2+T)*(std::abs(1-n)+T);
    Ball next=high(r0*(first*last+r0*(std::abs(n-2)+T)*previous)/((n+1)*(n+3-ImT)));
    previous=last;last=next;
    sum=sum+next;der=der+next*(n+3+T);
  }
  // Multiplier sum < .1 for n>=150 by P<.3, T<3, B<18. Use .75.
  sum=sum+6*(previous+last);der=der+1000*(previous+last);
  Ball phase=expb(((1+T)*e+P+r0/2)*r0/(1-e*r0));
  return high(pref*phase*(u*der+r0*sum*(v+u*norm(sigma(z))))/(2-ImT));
}
Ball ellipse(int j,int axis){
  Ball sup;
  for(int i=-5;i<5;i++){
    Ball B=span(j-6,j-5),T=span(rat(i,5),rat(i+1,5)),p=span(0,dec(".00185")),im;
    if(axis==0) B=B+widen(0,dec("1.969"));
    if(axis==1){im=dec("1.575");T=T*dec("2.175")+I()*span(-im,im);}
    else T=T*dec("1.5");
    if(axis==2)p=widen(0,dec(".19"));
    sup=maxb(sup,majorant(p,T,B,im));
  }
  return sup;
}
Ball jet(){
  Ball x=rat(11,1000),a=1,b=0,W=1,Y;
  for(int i=0;i<69;i++){
    Ball U=18+std::abs(3-2*i)*dec(".153")+std::abs(2*i*i-6*i+3)*dec(".001");
    Ball V=std::abs(i-4)*(std::abs(i-2)+3);
    Ball next=(U*a+V*b)/((i+1)*dec(".999"));
    W=W+power(x,i+1)*next;Y=Y+power(x,i)*(i+1)*next;b=a;a=next;
  }
  W.show();Y.show();(a+b).show();puts("jet bounds");
  demand(W<dec("1.5") && Y<40 && a+b<dec("1e65"),"jet");return W;
}
Ball cosine(int i,int n,int k=1){return cosb(pi()*rat(k*(2*i+1),2*n));}
Ball leb(int n){return high(1+2*logb(Ball(n))/pi());}
Ball error(Ball b,Ball rho,int n){return high(4*b/((rho-1)*power(rho,n-1)));}
void verifyCell(int j){
  std::array<int,3> n{};
  Ball E,L=1,M;
  for(int ax:{2,1,0}){
    Ball rho=ax==2?Ball(400):ax==1?rat(5,2):Ball(8);
    Ball value=ellipse(j,ax);
    std::printf("axis %d M ",ax);value.show();
    int k=3;
    while(!(L*error(501*value,rho,k)<rat(budget[j],100))){
       ++k;demand(k<120,"order");
    }
    E=E+L*error(501*value,rho,k);
    L=L*leb(k);n[ax]=k;
    if(ax==0)M=value;
  }
  demand(M<dec("1e36"),"surrogate bound");
  int ne=5;
  while(!(2*L*error(M,77000,ne)<dec("1e-8")))++ne;
  const int count=n[0]*n[1]*n[2];
  std::printf(" beta=%d orders %d %d %d %d solves %d\n",j-6,n[0],n[1],n[2],ne,count*ne);
  std::vector<std::vector<Ball>> weights(ne,std::vector<Ball>(ne));
  std::vector<Ball> eps(ne);
  for(int k=0;k<ne;k++){
    eps[k]=dec("5e-8")*(1+cosine(k,ne));
    for(int r=1;r<ne;r++)weights[r][k]=2*cosine(k,ne,r)/ne;
  }
  std::vector<Ball> price(count);
  std::atomic<int> next{0};
  auto work=[&](){
    for(int i=next.fetch_add(1);i<count;i=next.fetch_add(1)){
       Ball b=(2*j-11+cosine(i/(n[1]*n[2]),n[0]))/2;
       Ball t=rat(3,2)*cosine((i/n[2])%n[1],n[1]);
       Ball p=dec(".000925")*(1+cosine(i%n[2],n[2]));
       std::vector<Ball> y(ne);
       for(int k=0;k<ne;k++)y[k]=widen(connection(p,t,b,eps[k]),dec("1e-20"));
       // Enclose actual coefficients, including all sample errors, without midpoint selection.
       Ball bound;
       for(int r=1;r<ne;r++){
          Ball c;
          for(int k=0;k<ne;k++)c=c+weights[r][k]*y[k];
          bound=bound+norm(c)*r*r;
       }
       price[i]=high(bound*20000000);
    }
    flint_cleanup();
  };
  std::thread second(work);work();second.join();
  Ball sup;
  for(auto& q:price)sup=maxb(sup,q);
  Ball linear=high(E+L*sup),constant=high(2*L*error(M,77000,ne)+dec("2e-20"));
  printf("beta %d derivative ",j-6);sup.show();printf("linear ");linear.show();printf("absolute ");constant.show();printf("budget %d\n",budget[j]);
  demand(linear<budget[j] && constant<dec("1e-6"),"tensor price");
}
int main(){
  setbuf(stdout,nullptr);puts(FLINT_VERSION);bits=384;
  jet();
  demand(dec("1.88")<leb(4) && leb(4)<dec("1.89"),"natural logarithm");
  for(int j:{6,19,0,1,2,3,4,5,7,8,9,10,11,12,13,14,15,16,17,18})verifyCell(j);
  puts("PASS 20 independent tensor enclosures");
}
