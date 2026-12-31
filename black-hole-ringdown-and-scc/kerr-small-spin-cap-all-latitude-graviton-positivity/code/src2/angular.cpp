#include "angular.hpp"
#ifdef FINITE
#include "deform.hpp"
#endif
using Row=array<A,5>;using Mat=vector<Row>;using Vec=vector<A>;
constexpr int n=42,w=4;
Mat matrix(A a,bool r){
 Mat m(n+4);
 A c=r?0:-a,l=r?-2:0,b=r?a:1;
 for(int k=0;k<n+4;k++){
   m[k][0]=q(w*(2*k+1),2)+JJ*l;
   if(k)m[k][1]=2*JJ*b*sqrt(q(k,2*w));
   if(k>=2)m[k][2]=-w*sqrt(A(k*(k-1)))/2;
 }
 for(int k=0;k<n+6;k++){
  Row row={b*sqrt(A(k*(k-1)))/(2*w),l*sqrt(q(k,2*w)),c+b*q(2*k+1,2*w),l*sqrt(q(k+1,2*w)),b*sqrt(A((k+1)*(k+2)))/(2*w)};
  for(int i=0;i<5;i++)if(k+i>=2 && k+i<n+6)for(int j=0;j<=i;j++)if(k+j>=2)
    m[k+i-2][i-j]=m[k+i-2][i-j]+row[i]*row[j];
 }
 return m;
}
int inertia(Mat& m,A z,bool proposal=false){
 int cnt=0,n=m.size();
 for(int i=0;i<n;i++){
  A d=m[i][0]-z;
  if(proposal)d=mid(d);
  check(arb_is_finite(d.a)&&!arb_contains_zero(d.a),"pivot");
  cnt+=d<0;m[i][0]=d;
  for(int j=std::min(n-i-1,4);j>0;j--){
   A f=m[i+j][j]/d;
   if(proposal)f=mid(f);
   for(int k=1;k<=j;k++){
    A &v=m[i+j][j-k];arb_submul(v.a,f.a,m[i+k][k].a,prec);
    if(proposal)v=mid(v);
   }
   m[i+j][j]=f;
  }
 }
 return cnt;
}
A approximate(const Mat& m,int mode){
 A l=-32,h=100;
 for(int k=0;k<25;k++){
  A z=mid((l+h)/2);Mat q=m;
  if(inertia(q,z,true)>mode)h=z;else l=z;
 }
 return l;
}
int sturm(A a,bool r,A E,int div){
 A y=1,v=0;int count=0;
 for(int k=-4*div;k<4*div;k++){
  A x=hull(q(k,div),q(k+1,div));
  A c=low(pot(x,a,r))-E;
  if(arb_contains_zero(c.a))c=low(c)-q(1,1000000000);
  A d=sqrt(ab(c)),h=d/div,C,S;
  if(c<0){check(h<3,"sturm spacing");arb_sin_cos(S.a,C.a,h.a,prec);}else{S=sinh(h);C=cosh(h);}
  A z=C*y+S*v/d;v=C*v+c*S*y/d;
  check(!arb_contains_zero(z.a),"sturm node");
  count+=((y<0)!=(z<0));y=z;
 }
 check(!arb_contains_zero(v.a),"sturm end");
 return count+((y<0)!=(v<0));
}
A basis[2*MV+1][n];
void eigen(int i,Record& rec){
 A a=acell(i);bool r=i>=AC;
 Mat M=matrix(mid(a),r),L(M.begin(),M.begin()+n);
 Mat M1=matrix(mid(a)+1,r),M2=matrix(mid(a)-1,r);
 const int nr=ranks(i);const A ext=r?(JJ==4?q(7,10):JJ==2?q(37,10):q(19,10)):A(190);
 A gap[MR];
 for(int j=0;j<nr;j++){
   A z=approximate(L,j+1)-q(3,5);
   if(r && j==nr-1)z=-hi(-z,-(ext-q(1,5)));
   int count=sturm(a,r,z,24);
   if(count>j+1)count=sturm(a,r,z,60);
   if(count>j+1)count=sturm(a,r,z,200);
   if(count>j+1){printf("count at %d %d = %d\n",i,j,count);fflush(stdout);}
   check(count<=j+1,"level count");gap[j]=z;
   check(z<ext,"outside");
#ifdef FINITE
   gap[j]=low(z-q(2,100));
#endif
 }
 rec.next=-bound(-gap[nr-1]);
 A prev=-100;
 for(int mode=0;mode<nr;mode++){
   Mat Q=L;A z=approximate(L,mode);inertia(Q,z,true);
   Vec v(n);v[0]=1;
   for(int j=0;j<5;j++){
    for(int k=0;k<n;k++)for(int l=1;l<=4&&l<=k;l++)v[k]=mid(v[k]-Q[k][l]*v[k-l]);
    for(int k=n-1;k>=0;k--){
     v[k]=mid(v[k]/Q[k][0]);
     for(int l=1;l<=4&&k+l<n;l++)v[k]=mid(v[k]-Q[k+l][l]*v[k+l]);
    }
    A d=0;for(auto&r:v)d=d+sq(r);d=sqrt(d);for(auto&r:v)r=mid(r/d);
   }
   A norm=0,dot=0;Vec mv(n+4),d1(n+4),d2(n+4);
   for(int k=0;k<n+4;k++)for(int l=0;l<=4&&l<=k;l++){
     A b=M[k][l],c=(M1[k][l]-M2[k][l])/2,d=(M1[k][l]+M2[k][l])/2-b;
     if(k-l<n){mv[k]=mv[k]+b*v[k-l];d1[k]=d1[k]+c*v[k-l];d2[k]=d2[k]+d*v[k-l];}
     if(k<n&&l){mv[k-l]=mv[k-l]+b*v[k];d1[k-l]=d1[k-l]+c*v[k];d2[k-l]=d2[k-l]+d*v[k];}
   }
   for(int k=0;k<n;k++){norm=norm+sq(v[k]);dot=dot+v[k]*mv[k];}
   A E=mid(dot/norm),res=0,rad=radius(a);
   for(int k=0;k<n+4;k++)res=res+sq(up(ab(mv[k]-(k<n?E*v[k]:A(0)))+rad*ab(d1[k])+sq(rad)*ab(d2[k])));
   A R=up(sqrt(res/norm)),D=-hi(E-gap[mode],prev-E);
#ifdef FINITE
   R=up(R+deformation(v,norm));
#endif
   if(!(2*R<D)){printf("gap %d %d ",i,mode);R.print();D.print();puts("");fflush(stdout);}
   check(2*R<D,"isolation");
   A ep=E+R,em=E-R;prev=ep;
   A Y=r?A(12):A(16);
#ifdef FINITE
   Y=Y+q(1,1000);
   check(ep<ext && ep<gap[mode],"finite exterior and isolation");
#endif
   A eps=R*sqrt(sqrt((D+E+Y)/sq(D))/D)+sq(R/D)*sqrt(sqrt(ep+Y));
#ifdef FINITE
   eps=eps+pow(A(10),-12);
#endif
   Level& out=rec.lev[mode];out.lo=-bound(-em);out.hi=bound(ep);
   A last=0;
   for(int j=-MV;j<=MV;j++){
    A y=0;
    for(int k=0;k<n;k++)arb_addmul(y.a,basis[j+MV][k].a,v[k].a,prec);
    y=err(y/sqrt(norm),eps);
    if(j>-MV){
     A x=hull(q(j-1,50),q(j,50)),c=up(ab(pot(x,a,r)-err(E,R)))/20000;
#ifdef FINITE
     c=c+q(1,1000000);
#endif
     check(c<1,"chord");
     A b=err(hull(last,y),c*hi(ab(last),ab(y))/(1-c));
     out.U[j+MV-1]=bound(sq(up(ab(b))));
     out.L[j+MV-1]=arb_contains_zero(b.a)?0:-bound(-sq(low(ab(b))));
    }
    last=y;
   }
 }
}
int main(int argc,char**argv){
 init(argc,argv);
 for(int j=-MV;j<=MV;j++){
  A x=q(j,50),f=sqrt(sqrt(w/pi()))*exp(-w*sq(x)/2),fm=0;
  for(int k=0;k<n;k++){basis[j+MV][k]=f;A t=(sqrt(A(2*w))*x*f-sqrt(A(k))*fm)/sqrt(A(k+1));fm=f;f=t;}
 }
 vector<Record> data(AC+AR);parallel(AC+AR,[&](int i){eigen(i,data[i]);});
 FILE*f=fopen(angularName().c_str(),"wb");check(f&&fwrite(data.data(),sizeof(Record),AC+AR,f)==AC+AR&&!fclose(f),"angular file");
 for(int i:{0,500,700,799,800,1000,1299}){
  auto& rec=data[i];printf("angular %d ",i);
  for(int m=0;m<ranks(i);m++){auto&v=rec.lev[m];dy(v.lo).print(7);dy(v.hi).print(7);dy(v.L[MV]).print(7);}
  dy(rec.next).print(7);puts("");
 }
 puts("1300 angular slabs, ranks and complement");
}
