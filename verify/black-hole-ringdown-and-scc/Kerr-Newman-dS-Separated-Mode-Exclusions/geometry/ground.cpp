// Use the same regular radial transfer as the base proof. No continuation panels.
// Bracket the half-index mass on the entire spin range by uniform endpoint signs.
int main(){
  Precision bits(256);
  A S(".00325"),F0,F1,der;
  int n=128;
  for(int j=0;j<n;++j){
    A w=A(".19")*hull(A(j),A(j+1))/n;
    Geometry geom(w);
    A g=geom.k/2;
    auto determinant=[&](A mass,int jet){
      A d=w*(abs(mass)+g*g);
      require(d<A(".004"),"ground projection");
      // A Rayleigh quotient on the constant and a reduced-resolvent error.
      A mean=w*(mass/3-g*g*hull(2/(3*(1+w*geom.L)),A(2)/3));
      J eig(inflate(Z(mean),upper(d*d/(2-2*d))),
            inflate(Z(0),upper(jet?4*w*g:A(0))));
      return geom.F(J(g,jet),J(mass),eig,720);
    };
    A p=determinant(0,0).f.re(),q=determinant(S,0).f.re(),r=determinant(hull(0,S),1).d.re();
    require(p>0&&q<0&&r>0,"signs");
    F0=j?hull(F0,p):p;F1=j?hull(F1,q):q;der=j?hull(der,r):r;
  }
  std::cout<<n<<" closed w cells in [0,.19], g=kappa_b/2, real z\n"
           <<"F(0) "<<F0.canonical(12)<<" F(.00325) "<<F1.canonical(12)
           <<" F_z(full mass interval) "<<der.canonical(12)<<"\n";
}
