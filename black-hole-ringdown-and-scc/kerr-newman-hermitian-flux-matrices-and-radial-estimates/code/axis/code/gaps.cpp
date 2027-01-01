#include "balls.hpp"
// Independent outer gap. Complex coordinates are paired real balls (sigma=+1).
struct Pair {B r,i;};
Pair operator+(Pair a,Pair b){return {a.r+b.r,a.i+b.i};}
Pair operator-(Pair a,Pair b){return {a.r-b.r,a.i-b.i};}
Pair operator*(Pair a,Pair b){return {a.r*b.r-a.i*b.i,a.r*b.i+a.i*b.r};}
Pair operator*(B k,Pair a){return {k*a.r,k*a.i};}
Pair invert(Pair a){B n=a.r*a.r+a.i*a.i;return {a.r/n,-a.i/n};}
int main(int argc,char**argv){
    prec=argc>1?stoi(argv[1]):256;
    B I=box(0,1),v=box(0,dyad(1,12)),v2=v*v;
    long kept=0,out=0;
    for(int i=0;i<128;i++)for(int j=0;j<128;j++){
        B x=box(dyad(i,7),dyad(i+1,7)), y=box(dyad(j,7),dyad(j+1,7));
        if((100*(1-x)*y-(1-y)).pos()){out++;continue;}
        Pair z={1,x}, delta=z*z-(2*v)*z+Pair{v2*I,0}, S=z*z+Pair{v2*I,0};
        Pair d=invert(delta),s=S*d;
        // A b^2 <= 4 q/(1-q) <=396
        Pair w=Pair{0,2}*(((1-y)*(1-y))*d-(y*y)*(s*s+(396*I*v2)*d));
        // Re sqrt(w)>1/4 iff |w|+Re(w)>1/8.
        B h=w.r*w.r+w.i*w.i;
        require((root(h)+w.r-B(1)/8).pos(),"ray gap");
        kept++;
    }
    cout<<"prec="<<prec<<" rotated ray Re sqrt>1/4 kept="<<kept<<" discarded="<<out<<endl;
    // Real exterior: t=1/r, Delta/r^2 in [0,(1-t)^2], S/r^2 in [1,2].
    // Bound exact first-order determinant, not the scalar gauge potential.
    for(int i=0;i<256;i++){
        B t=box(dyad(i,8),dyad(i+1,8)),H=t*(1-t)*I, D=(1-t)*(1-t)*I;
        B U=t*t*D*I, kh=box(0,8);
        B re=1-kh*U+(B(9)/4)*(U-I*H*H)*box(0,dyad(1,12));
        B im=3*(H-2*t*D*I)*box(-dyad(1,6),dyad(1,6));
        require((re-B(12)/25).pos()&&(B(1)/8-im).pos()&&(B(1)/8+im).pos(),"small kappa");
    }
    for(int j=8;j<16;j++){
    B rho=box(dyad(j,4),dyad(j+1,4)),eta=box(0,B(1)/4),e2=box(0,dyad(1,12));
    B neg=rho*(1-eta)-B(9)/4*e2;
    require((neg-B(1)/3).pos(),"large kappa");
    }
    cout<<"prec="<<prec<<" small kappa 256 cells Re(det)/omega^2>12/25 |Im|/omega^2<1/8; large kappa Re(det)/(lambda^2 U)<-1/3 PASS\n";
}
