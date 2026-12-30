#pragma once
#include "ball.hpp"
// second coefficient rather than second derivative
struct J{
 B a,b,c;
 J(long v=0):a(v){}
 J(B v,B d=0,B q=0):a(v),b(d),c(q){}
 friend J operator+(J x,J y){return {x.a+y.a,x.b+y.b,x.c+y.c};}
 friend J operator-(J x,J y){return {x.a-y.a,x.b-y.b,x.c-y.c};}
 friend J operator*(J x,J y){return {x.a*y.a,x.a*y.b+x.b*y.a,x.c*y.a+x.b*y.b+x.a*y.c};}
 friend J operator/(J x,J y){B a=x.a/y.a,b=(x.b-a*y.b)/y.a;return {a,b,(x.c-a*y.c-b*y.b)/y.a};}
};
struct Angular{
 struct Link{int i,j;B weight;int order;};
 vector<int> shell;
 vector<Link> links;
 int L,N;
 Angular(int l):L(l){
   map<pair<int,int>,int> pos;
   for(int k=0;k<=L;k++)for(int s=k%2;s<=min(k,2);s+=2){
    pos[{k,s}]=int(shell.size());shell.push_back(k);}
   N=int(shell.size());
   for(auto item:pos){
    int k=item.first.first,s=item.first.second;int i=item.second;
    auto add=[&](int p,int r,B x,int h){if(pos.count({p,r})){
     int j=pos.at({p,r});need(abs(i-j)<=4,"bandwidth");
     links.push_back({max(i,j),min(i,j),x,h});}};
    auto a=[&](int j){return rat((j+1)*(j+1)-s*s,(2*j+1)*(2*j+3));};
    add(k,s,a(k)+(k>s?a(k-1):B(0)),2);
    add(k+2,s,sqrt(a(k)*a(k+1)),2);
    if(s<2){
     B g=s==0?sqrt(B(12)):B(2);
     add(k+1,s+1,-g*sqrt(rat((k+s+1)*(k+s+2),(2*k+1)*(2*k+3))),1);
     if(k>=s+2)add(k-1,s+1,g*sqrt(rat((k-s)*(k-s-1),(2*k-1)*(2*k+1))),1);
    }
   }
 }
 // lower bound subtracts a CONSTANT penalty computed over the full parameter box
 J pivot(J z,J shift,B loss=0,bool *ok=nullptr)const{
   vector<array<J,5>> A(N);
   for(int i=0;i<N;i++){int k=shell[i];A[i][0]=shift+J(k*(k+1))-(k>=L-1?J(loss):J(0));}
   J z2=z*z;
   for(auto&e:links)A[e.i][e.i-e.j]=A[e.i][e.i-e.j]+J(e.weight)*(e.order==1?z:z2);
   if(ok)*ok=true;
   for(int i=N-1;i>0;i--){
    if(!(A[i][0].a>0)){if(ok){*ok=false;return J(0);}throw runtime_error("angular complement");}
    for(int j=max(i-4,0);j<i;j++){
     J f=A[i][i-j]/A[i][0];
     for(int k=max(i-4,0);k<=j;k++)A[j][j-k]=A[j][j-k]-f*A[i][i-k];
    }
   }
   return A[0][0];
 }
 B loss(B z)const{
   need(z>0&&z<5,"angular range");
   return sq(sq(z)+4*z)/((L+1)*(L+2)-4*z);
 }
 B nu(B z)const{
   B l=0,r=4*z+1;
   // Locate a Newton seed, then prove signs with both Schur bounds.
   for(int i=0;i<10;i++){B p=mid((l+r)/2);bool ok;
    auto j=pivot(mid(z),p,0,&ok);
    if(ok&&j.a>0)r=p;else l=p;
   }
   for(int i=0;i<7;i++){J q=pivot(mid(z),J(r,1));r=mid(r-q.a/q.b);}
   B e=pow2(18-bits);
   for(int i=0;i<12;i++){
    if(r-e>0&&pivot(z,r-e).a<0&&pivot(z,r+e,loss(z)).a>0)return wide(r,e);
    e=e*256;
   }
   throw runtime_error("angular bracket "+z.out());
 }
};
void model(){
 Angular op(38),small(10);
 B c("0.65"),s("0.721");
 auto jet=[&](const Angular&A,B x,B p,B ls){J z(x,1);return A.pivot(z,J(rat(1,4))+z*z/J(sq(p)),ls);};
 for(int i=0;i<8;i++){
   J v=jet(op,c,s,0);B u=rat(1,4)+sq(c/s);
   B g=op.pivot(c,J(u,1)).b;
   s=mid(s+v.a*s/(2*(u-rat(1,4))*g));
   J w=jet(op,c,s,0);c=mid(c-w.b/(2*w.c));
 }
 B d("1e-60"),lo=s-d,hi=s+d;
 need(jet(op,c,hi,0).a<0,"model existence");
 B left=mid(c-rat(1,512)),right=mid(c+rat(1,512));
 B p=op.loss(B(1));
 J center=jet(op,c,lo,p),curv=jet(op,hull(left,right),lo,p);
 need(curv.c>1&&center.a>sq(center.b)/4,"convex min "+curv.c.out()+" "+center.a.out());
 // Even at hi the negative region is confined to this tiny c interval.
 B radius("1e-28");J at=jet(op,c,hi,p);
 need(jet(op,hull(left,right),hi,p).c>1&&magb(at.b)<radius/4&&magb(at.a)<sq(radius)/4,"localization");
 int count=0;
 auto cover=[&](auto&&self,B x,B y,int n)->void{
   need(n<50,"model complement "+x.out());
   J z(hull(x,y),1);bool ok;
   auto v=small.pivot(z,J(rat(1,4))+z*z/J(sq(hi)),small.loss(y),&ok);
   if(ok&&v.a>0){count++;return;}
   // Centered form avoids cancellation at the minimum.
   if(ok&&jet(small,(x+y)/2,hi,small.loss(y)).a>magb(v.b)*(y-x)/2){count++;return;}
   B m=mid((x+y)/2);self(self,x,m,n+1);self(self,m,y,n+1);
 };
 cover(cover,0,left,0);cover(cover,right,4,0);
 cout<<"MODEL "<<wide(s,d).out(55)<<" "<<(wide(c,radius)/wide(s,d)).out(32)<<" "<<count<<" "<<curv.c.out(5)<<endl;
 B x("2.540833175967966470984761598569359360973"),h("1e-36");
 need(op.pivot(x-h,sq(x-h)).a<0&&op.pivot(x+h,sq(x+h),op.loss(x+h)).a>0,"marginal");
 cout<<"MARGINAL "<<wide(x,h).out(41)<<" "<<(sqrt(B(2))*wide(x,h)).out(41)<<endl;
}
