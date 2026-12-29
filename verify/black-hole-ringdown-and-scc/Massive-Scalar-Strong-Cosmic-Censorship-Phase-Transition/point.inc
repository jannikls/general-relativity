#undef main
// Two fixed points only. No continuation or spectral sweep here.
int main(){
 try{
  Precision bits(256);
  for(int j:{0,1}){
    Geo g(A(3*j)/8,A(1)/64);
    A w=g.k/2;
    A expected(j?"0.04535886271664694":"0.04866362891174061");
    A x=mid(expected*expected/(g.M*g.M*w)),y=mid(g.aa*x/3);
    for(int k=0;k<2;k++){
      auto [f,h]=strip(g,x,y,w);
      A d=f[1]*h[2]-f[2]*h[1];
      x=mid(x+(f[2]*h[0]-f[0]*h[2])/d);
      y=mid(y+(f[0]*h[1]-f[1]*h[0])/d);
    }
    auto [f,h]=strip(g,x,y,w);
    A X=inflate(x,A("1e-7")),Y=inflate(y,A("1e-7"));
    auto [F,G]=strip(g,X,Y,w);
    A d=F[1]*G[2]-F[2]*G[1];
    A u=x+(F[2]*h[0]-f[0]*G[2])/d,v=y+(f[0]*G[1]-F[1]*h[0])/d;
    require(X.strictly_contains(u)&&Y.strictly_contains(v),"fixed Newton");
    A t=trans(g,u,v,w),m=g.M*sqrt(w*u);
    require(t>1&&abs(m-expected)<A("1e-9"),"fixed result");
    std::cout<<"a8="<<3*j<<" Mmu="<<m.canonical(9)<<" T="<<t.canonical(8)
             <<" kminus="<<g.k.canonical(15)<<"\n";
  }
  flint_cleanup_master();
 }catch(const std::exception& e){std::cerr<<e.what();return 1;}
}
