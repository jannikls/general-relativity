// Additional Arb tests of the analytic normalizations in the transition regions.
#define main principal_verifier
#include "certify.cpp"
#undef main
void check(const char *label,const B&v){
    if(!v.positive()){fprintf(stderr,"failed %s\n",label);exit(1);}
    printf("%s margin_down=%a\n",label,v.down());
}
int main(int argc,char **argv){
    if(argc!=2)return 2;
    if(string(argv[1])!="256"&&string(argv[1])!="512")return 2;
    prec=string(argv[1])=="256"?256:512;
    flint_set_num_threads(1);
    printf("FLINT=%s bits=%ld threads=1\n",FLINT_VERSION,(long)prec);
    B unit=hull(0,1),signedUnit=hull(-1,1);
    B q=unit,D=1-q,e=8/(3+(9+16*q).root()),p=unit/128,pSquared=sq(p);
    B dv=2*pSquared*unit/(1L<<34),hv=512*unit/(1L<<34);
    auto scaled=[](B v,B t){return J(v,-v*(1-t),v*(1-t)*(1-2*t));};
    J d=scaled(dv,pSquared*dv),h=scaled(hv,pSquared*hv),z=1-J(pSquared)*d;
    B normalized=signedUnit+rat(17,4)*pSquared+signedUnit*e;
    J E=d*J(normalized)+z*(2*J(pSquared)*d-J((D-2-2*q*e)*pSquared/4)*h-J(3*q*pSquared*pSquared/4)*h*h+J(signedUnit)*h);
    B eta=rat(1,256),eps=rat(1,65536),r=rat(1,64);
    check("middle.value",eps-E.v.ab());
    check("middle.dot",eps-E.d.ab());
    check("middle.ddot",eps-E.dd.ab());
    check("middle.weak",rat(1,4)-8*(r+2*eta+eps));
    check("middle.flat",eta/2-2*eps);
    // H = 2^20 S^4. Distinct signed intervals enclose C/Y and E^(i)/Y.
    B iy=unit/(1L<<20),cy=4*signedUnit*iy,ey=eps*signedUnit*iy;
    check("middle.falling",rat(1,4)-3*cy/2+ey-3*ey/2-iy/8);
    check("middle.oscillatory",hull(rat(1,3),1)+cy+ey-rat(1,4));
    check("middle.oscillatory.dot",3-(hull(1,2)+ey).ab());
    check("middle.oscillatory.ddot",5-(hull(1,4)+ey).ab());
    // If D < (16 S)^-2, x >= X, the adverse part / R is tiny.
    B err=(1+10*pSquared+rat(4,3)*(2*pSquared+2*p))*pSquared*unit/(1L<<35)
           +rat(4,3)*p*unit/(1L<<17);
    check("smallD.passing",rat(1,64)-err.ab());
    // Large frequency barrier. Normalize errors by Omega and the tangent
    // multiplier by delta. Small-D middle has x <= 2^20.
    B cutoff(1L<<20);
    B singular=hull(0,(cutoff+2)/2);
    B nb=rat(4,3)*(514+2*singular),nd=514+2*singular;
    B err0=14+10+nb,errDerivative=14+16+nb+nd;
    B shift=hull(0,1L<<22);
    B budget=(1+shift)*errDerivative+err0+(1+27*shift)/16;
    check("barrier.drift",B(1L<<55)-budget);
    check("barrier.left",1-(65536/2+1024)*rat(1,1L<<20)-rat(1,2));
    check("barrier.right",1-B(1024)/cutoff-B(65536)/(2*cutoff)-rat(1,2));
    check("barrier.right.smallD",1-rat(1,2)-B(65536)/(2*cutoff)-rat(1,4));
    puts("PASS tails");
}
