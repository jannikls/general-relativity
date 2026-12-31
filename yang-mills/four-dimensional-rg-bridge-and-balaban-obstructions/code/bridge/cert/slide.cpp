// Pointwise slide tests with actual noncommuting SU(2) words.
using Quaternion=array<A,4>;
Quaternion prod(const Quaternion& x,const Quaternion& y){
  const auto& [a,b,c,d]=x;
  const auto& [e,f,g,h]=y;
  return {a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e};
}
Quaternion adj(Quaternion v){for(int j=1;j<=3;j++)v[j]=-v[j];return v;}
void slide(int n,int g){
  int V=n*n*n*n,N=0;A residual=0;
  auto edge=[&](int a,int j,int axis,int row,bool move){
    Quaternion z{q(3,5),0,0,0};
    z[1+(g?(a+2*j+a/3)%3:0)]=q(4,5);
    if(move && j==1-axis && (a/(axis?n:1))%n==row && (a/(axis?1:n))%n==0)
      for(auto& c:z)c=-c;
    return z;
  };
  auto shift=[&](int a,int j){
    int d=1;for(int k=0;k<j;k++)d*=n;
    return a+((a/d)%n==n-1?1-n:1)*d;
  };
  for(int axis:{0,1})for(int row=0;row<n;row++){
    A before=0,after=0;
    for(int a=0;a<V;a++)for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){
      auto x=[&](bool move){
        auto v=[&](int b,int k){return edge(b,k,axis,row,move);};
        auto p=prod(prod(v(a,i),v(shift(a,i),j)),prod(adj(v(shift(a,j),i)),adj(v(a,j))));
        int mask=move?row:(row+n-1)%n;
        bool neg=j==1 && a%(n*n)==(axis?n:1)*mask;
        return neg?-p[0]:p[0];
      };
      A c=x(false),d=x(true);
      int parity=0,k0=1;
      for(int k=0;k<4;k++){
        if(k!=i && k!=j)parity=2*parity+(a/k0)%2;
        k0*=n;
      }
      require(arb_overlaps(c.v,d.v),"local slide");
      A coef=parity?A(-1):q(15,8);
      before=before+coef*c;after=after+coef*d;N++;
    }
    require((before-after).contains_zero(),"quartet slide");
    residual=residual+abs(before-after);
  }
  require(residual<power(q(1,10),60),"slide width");
  cout<<"slide "<<g<<" N="<<n<<" faces="<<N;show("error",residual,60);cout<<"\n";
}
