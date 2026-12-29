// Output the radial coefficients s^2 b^2 delta Psi_i divided by
// e^(lambda tau) Y''(0), with s=-u. All operations at 448 bits.
array<A,2> curvature(A z,A h,const A* a,A lam){
 auto c=a[0],t=a[1],w=a[4],j=a[5],v=a[6],m=a[7];
 A d=A(1)-z,G=A(1)+Q-d*(K+h)*(K+h),u=z*lam;
 A T=((z+u-G)*t+u*c+A(2)*j+A(4)*w-A(2)*G*m)/d;
 A H=G+d*h*h+u;
 return {(T+(A(1)-h*h)*t)/(z*z),
 (d*(A(1)-H)*t-A(2)*d*(j+G*m)-A(4)*G*v+(H-A(2))*(A(4)*w+u*c))/(A(4)*G*G*z*z)};
}
void sample(A z,State const& y,A lam){
 z.print(30);
 for(int i:{1,9})for(auto x:curvature(z,y[0],&y[i],lam)){
   cout<<"|";x.print(35);
 }
 cout<<endl;
}
// Cover the entire step. Accumulate Lt from paired Taylor coefficients
// before interval evaluation to avoid losing the cone cancellation.
void cover(Flow& flow,A z,A step,A lam,A mix,bool center){
 A delta=step/2;A half=delta;arb_add_error(delta.a,half.a);
 A Z=z+delta,d=A(1)-Z;
 State acc{};
 A lt;
 auto project=[&](State& y){return (lam-Q)*y[2]+lam*y[1]+A(2)*(y[6]-(A(1)+Q)*y[8])+A(4)*y[5];};
 for(int n=center?NC:order-1;n>=0;--n){
   State y{};
   for(int i=0;i<9;i++){
     if(center&&i>0&&n<2)continue;
     arb_set(y[i].a,flow.Y[i].at(n));
     if(i){A a;arb_set(a.a,flow.Y[i+8].at(n));y[i]=y[i]+mix*a;}
     acc[i]=acc[i]*delta+y[i];
   }
   if(!center||n>=2)lt=lt*delta+project(y);
 }
 State err{};
 for(int i=0;i<9;i++){
   A ra=center?pow2(-472):flow.err[i].mag();
   if(i)ra=ra+mix.mag()*(center?pow2(-472):flow.err[i+8].mag());
   arb_add_error(err[i].a,ra.a);acc[i]=acc[i]+err[i];
 }
 lt=lt+project(err);
 auto [h,c,t,f,p,w,j,v,m]=array<A,9>{acc[0],acc[1],acc[2],acc[3],acc[4],acc[5],acc[6],acc[7],acc[8]};
 A u=Z*lam,G=A(1)+Q-d*(K+h)*(K+h),H=G+d*h*h+u;
 A div=center?A(1):Z*Z;
 A p0=(lt/d-lam*c+A(2)*(K+h)*(K+h)*m+(A(2)*K*h+Q-lam)*t)/div;
 A p4=(d*(A(1)-H)*t-A(2)*d*(j+G*m)-A(4)*G*v+(H-A(2))*(A(4)*w+u*c))/(A(4)*G*G*div);
 cout<<"cover|";Z.print(12);cout<<"|";p0.print(9);cout<<"|";p4.print(9);cout<<endl;
 check(p0.lt(A(-1)/4)&&p4.lt(A(-1)/20));
}
