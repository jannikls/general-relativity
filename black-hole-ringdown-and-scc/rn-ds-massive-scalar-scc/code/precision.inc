#undef main
A orbit(const Geo& g,int sign){
  auto dp=[&](A r){return 2*r*(1-g.L*(2*r*r+g.aa))-2*g.M;};
  auto root=[&](A r){return 4*g.D(r)+4*sign*g.a*sqrt(g.D(r))-r*dp(r);};
  A l=1,r=3;
  for(int n=0;n<160;n++){
    A x=(l+r)/2;
    if(root(x)>0)r=x;
    else if(root(x)<0)l=x;
    else throw std::runtime_error("orbit sign");
  }
  require(root(l)<0&&root(r)>0,"orbit bracket");
  A R=hull(l,r),d=sqrt(g.D(R)),u=R*R/(g.a+sign*d);
  A rate=sqrt(6*R*R-2*g.a*u-(1-g.L*(6*R*R+g.aa))*u*u)/
               (u*(sign*g.H(R)/d+g.a));
  require(rate>0,"orbit instability");
  return rate/(2*g.k);
}
int main(int argc,char** argv){
 try{
   Precision bits(448);
   if(argc!=2)throw std::runtime_error("arg");
   int id=std::stoi(argv[1]);
   Geo g(id==6?A(9)/20:A(3*(id%2))/8,id/2==1?A(1)/256:id/2==2?A(1)/16:A(1)/64);
   A w=g.k/2,x=mid((g.H(1)+g.H(3))/g.vol(1,3)),y=mid(g.aa*x/3);
   for(int k=0;k<6;k++){
     auto [f,h]=strip(g,x,y,w);
     A d=f[1]*h[2]-f[2]*h[1];
     x=mid(x+(f[2]*h[0]-f[0]*h[2])/d);
     y=mid(y+(f[0]*h[1]-f[1]*h[0])/d);
   }
   auto [f,h]=strip(g,x,y,w);
   A X=inflate(x,A("1e-49")),Y=inflate(y,A("1e-49"));
   auto [F,G]=strip(g,X,Y,w);
   A d=F[1]*G[2]-F[2]*G[1];
   A u=x+(F[2]*h[0]-f[0]*G[2])/d,v=y+(f[0]*G[1]-F[1]*h[0])/d;
   require(X.strictly_contains(u)&&Y.strictly_contains(v),"Newton");
   A t=trans(g,u,v,w),m=g.M*sqrt(w*u);
   require(t>1&&arb_rel_accuracy_bits(m.v)>165&&arb_rel_accuracy_bits(t.v)>165,"precision");
   std::cout<<id<<" "<<m.canonical(44)<<" "<<t.canonical(44)<<" "<<(m/sqrt(g.k)).canonical(16)
            <<" "<<(u*w).canonical(16)<<" "<<u.canonical(16)<<" "<<v.canonical(16)
            <<" "<<orbit(g,1).canonical(12)<<" "<<orbit(g,-1).canonical(12)<<"\n";
   flint_cleanup_master();
 }catch(const std::exception& e){std::cerr<<e.what();return 1;}
}
