A box(A a,A b,int k,int n){return hull(a+(b-a)*k/n,a+(b-a)*(k+1)/n);}
A bd(Z h,Z t,Z b,A d,int n,int end){
 A U=end,du=(U+d)/n,total=(sq(d)-sq(U))/2-pi()*t.re()/4;
 Z v=Z(1,1)/sqrt(A(2));
 for(int sj:{JJ,-JJ}){ const A s=q(sj,2);
 Z B=b+h*(t-I*s)/2,C0=-I*t/2-3*s/2,C2=-I*(t*t+(1-sq(s))+2*I*s*t)/4;
 A b0=1/(1-hi(0,(h.re()+ab(h.im()))/sqrt(A(2)))/U),M=up(ab(C0)+b0*ab(B)/U+sq(b0)*ab(C2)/sq(U));
 total=total+b0*ab(B)/U+sq(b0)*ab(C2)/(2*sq(U))+d*M/U+(sq(sq(d)/4+M)+q(1,4))/(2*sq(U));
 A a=3;
 for(int k=0;k<n;k++){
 A u=du*(k+1)-d,l=(k==n-1)?U/2:sqrt(sq(u)/4+5);
 Z z(hull(u-du,u),d),w=z*v-h;
 A f=hull(a,l);
 Z V=z*z/4+C0+(C2/w-I*B)/w;
 total=total+du*up(sqrt(sq(up(ab(sq(f)+V)))+sq(up(ab((l-a)/du))))/(2*f));a=l;
 }
 h=conj(h);t=conj(t);b=conj(b);
 }
 return up(total);
}
