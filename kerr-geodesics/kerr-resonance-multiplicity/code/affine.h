// First order affine forms on [-1,1]^4. Each operation pays for its
// local binary64 rounding in the absolute remainder.
struct A4 {
 double m,a[4],r;
 A4(double v=0):m(v),a{},r(0){}
 A4(I x):A4(x.mid()){r=(x-m).mag();}
 A4(I x,int i):A4(x){a[i]=r;r=0;}
 double lin()const{return abs(a[0])+abs(a[1])+abs(a[2])+abs(a[3]);}
 double rad()const{return (lin()+r)*(1+0x1p-48)+1e-70;}
 I range()const{return wide(m-rad(),m+rad());}
};
A4 operator+(const A4& x,const A4& y){
 A4 z(x.m+y.m);
 for(int i=0;i<4;i++)z.a[i]=x.a[i]+y.a[i];
 z.r=(x.r+y.r+0x1p-46*(abs(x.m)+abs(y.m)+x.lin()+y.lin()))*(1+0x1p-46)+1e-70;
 assert(z.r>=0&&z.r<1e90&&abs(z.m)+z.lin()<1e90);
 return z;
}
A4 operator-(A4 x){
 x.m=-x.m;for(double &a:x.a)a=-a;return x;
}
A4 operator-(const A4& x,const A4& y){return x+(-y);}
A4 operator*(const A4& x,const A4& y){
 A4 z(x.m*y.m);
 for(int i=0;i<4;i++)z.a[i]=x.a[i]*y.m+y.a[i]*x.m;
 double l=x.rad(),h=y.rad();
 z.r=(abs(x.m)*y.r+abs(y.m)*x.r+l*h+0x1p-46*(abs(x.m)+l)*(abs(y.m)+h))*(1+0x1p-46)+1e-70;
 assert(z.r>=0&&z.r<1e90&&abs(z.m)+z.lin()<1e90);
 return z;
}
A4 sq(A4 x){return x*x;}
struct Retry{};
A4 inv(A4 y){
 I r=y.range();if(r.l<1e-6)throw Retry{};
 // 1/(c+x) = 1/c - x/c^2 + x^2/(c^2*(c+x))
 I c=y.m;y.m=0;
 I err=sq(I(y.rad()))/(sq(c)*r);
 return A4(1/c)-y*A4(1/sq(c))+A4(I{0,err.h});
}
A4 operator/(A4 x,A4 y){return x*inv(y);}
A4 root(A4 y){
 I r=y.range();if(r.l<1e-6)throw Retry{};
 I c=y.m;y.m=0;
 I err=sq(I(y.rad()))/(8*r*root(r));
 return A4(root(c))+y*A4(.5/root(c))+A4(I{-err.h,0});
}
