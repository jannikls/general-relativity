// MST in the convention of Nasipak (arXiv:2412.06503, App. B, Eq. 76).
// Eliminate each half-line using products of opposite off-diagonals.
// For |n| >= 32, 1.7 < nu < 2.1, |tau| < 1, |Q| < 8, eps < 1/4,
// both maps send [-1,1] strictly inside itself with Lipschitz constant
// below 1/1000. Start with that whole ball, not a zero boundary condition.
B interval(B a,B b){B x;arb_union(x.x,a.x,b.x,bits);return x;}
void mst(B z,int m,B w){
 Kerr k(z);B c=k.a*w;
 auto ang=angular(2,m,2,c,true);
 B e=2*w,tau=(e-m*k.a)/k.d,Q=ang.E+sqr(c)-2*m*c;
 require(bound(tau)<1 && bound(Q)<8 && e>0 && 4*e<1);
 auto beta=[&](B L){
  B v=L*(L+1);require(!has0(v));
  return v-Q+sqr(e)+e*k.d*tau*(1+(4+sqr(e))/v);
 };
 auto prod=[&](B x){
  B den=sqr(x)*(4*sqr(x)-1);require(!has0(den));
  return sqr(e*k.d)*(sqr(x+2)+sqr(e))*(sqr(x-2)+sqr(e))*(sqr(x)+sqr(tau))/den;
 };
 auto fraction=[&](B nu){
  require(10*nu>17 && 10*nu<21);
  B v=beta(nu);
  for(int direction:{-1,1}){
   B tail=interval(-1,1);
   for(int j=32;j>=1;j--){
    B L=nu+direction*j,den=beta(L)-tail;
    require(!has0(den));
    tail=prod(direction>0?L:L+1)/den;
   }
   v=v-tail;
  }
  return v;
 };
 B left=2-sqr(e)*9/10,right=2-sqr(e)/4;
 require(fraction(left)<0 && fraction(right)>0);
 for(int j=0;j<90;j++){
  B mid=(left+right)/2;
  B y=fraction(mid);
  require(y>0||y<0);
  (y>0?right:left)=mid;
 }
 B nu=interval(left,right);
 require(has0(fraction(nu))); // all finite denominator tests on the entire final interval
 B cs;arb_cos_pi(cs.x,(2*nu).x,bits);
 B answer=-2*cs*exp(-4*PI()*w);
 C loop=trace(k.d,k.a,m,w,Q);
 B node=rescaled(k,m,w,(w-m*z/2)/k.h,ang.E);
 cout<<"MST "<<bits<<" z "<<z.str(8)<<" l=2 m="<<m<<" omega "<<w.str(6)
   <<" E "<<ang.E.str(16)<<" nu "<<nu.str(26)<<" scaled "<<answer.str(24)
   <<" loop "<<loop.real().str(24)<<" node "<<node.str(24)<<endl;
 require(has0(loop.imag()) && has0(loop.real()-answer) && has0(node-answer) && has0(node-loop.real()));
 require(radius(answer)<decimal("1e-23")&&radius(loop.real())<decimal("1e-23")&&radius(node)<decimal("1e-12"));
}
