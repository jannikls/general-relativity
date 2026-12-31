// A bounded continuous-cut witness for one P, one P3, all F and U.
#define main table_program
#include "verify.cpp"
#undef main
int main(int argc,char**argv){
    if(argc!=2)return 2;
    P=std::atoi(argv[1]); if(P!=256 && P!=512)return 2;
    flint_set_num_threads(1);
    R e=R(1)/65536,h=R(1)/2,V=1600,L=ln(1/e);
    R a=mu(0,h),b=mu(1,h),c=mu(2,h),d=mu(3,h)*(1-powi(e,8))/2;
    R I3=R(3)/8,I4=R(7)/24,I5=R(15)/64,I6=R(31)/160;
    R T=a*(1-powi(e,2))*I3-b*(1-powi(e,4))*I4/2;
    R ratio=1-c*I6/(a*I4);
    R den=V*((1+ratio)*T-d*I6);
    pos(den,"denominator");
    R u=L/den,v=ratio*u,X=V*u*I6,B=V*(u+v)*I5;
    pos(u,"opposite");pos(v,"equal");pos(9-u,"cap O");pos(2-v,"cap E");
    pos(B-800,"outside low spin");pos(X,"positive cubic");pos(B-X,"slack");
    zero(V*(u+v)*T-L-d*X,"P");
    zero(V*(u-v)*a*I4-c*X,"P3");
    printf("# bits=%ld flint=%s threads=1\n",long(P),FLINT_VERSION);
    report("rho4",u/9);report("rho0",v/2);report("X",X);report("B",B);report("alpha3",2*root(X,2));
    puts("# PASS");
    return 0;
}
