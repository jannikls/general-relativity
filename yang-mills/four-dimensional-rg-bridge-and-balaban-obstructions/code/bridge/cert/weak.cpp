// Flat adjoint covariant scalar Laplacian. flags = number of antiperiodic axes.
A det0(int n,int flags){
  vector<A> s[2];
  for(int j:{0,1})for(int a=0;a<n;++a)
    s[j].push_back(4*power(sn(pi()*(2*a+j)/(2*n)),2));
  A prod=1;
  for(int i=0;i<n;++i)for(int j=0;j<n;++j){
    A p=s[flags>=1][i]+s[flags>=2][j];
    for(int k=0;k<n;++k){
      A r=p+s[0][k];
      for(int l=0;l<n;++l)if(i+j+k+l+flags)prod=prod*(r+s[0][l]);
    }
  }
  require(prod>0,"covariant determinant");
  return prod;
}
using Mat=array<array<A,24>,24>;
using Mode=array<int,4>;
// At fixed folded momentum, compress the 2-form curl image projector
// to the retained tiles. Work in a face-centered Fourier basis.
Mat gram(int L,Mode k){
  Mat G{};
  for(int m=0;m<16;m++){
    A s[4],r=0;
    for(int i=0;i<4;i++){
      s[i]=2*sn(pi()*(k[i]+2*L*((m>>i)&1))/(4*L));r=r+s[i]*s[i];
    }
    if(arb_is_zero(r.v))continue;
    int a=0,ix[6];
    A D[6][4];
    for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){
      D[a][j]=s[i];D[a][i]=-s[j];
      ix[a]=4*a+((m>>i)&1)+2*((m>>j)&1);a++;
    }
    for(int i=0;i<6;i++)for(int j=0;j<=i;j++){
      A t=0;
      for(int l=0;l<4;l++)t=t+D[i][l]*D[j][l];
      auto& c=G[ix[i]][ix[j]];c=c+t/(4*r);
    }
  }
  return G;
}
J logdet(const Mat& G,A t,A a){
  A b=a*t/(1-t),d=a/power(1-t,2);
  J M[24][24];
  for(int i=0;i<24;i++)for(int j=0;j<=i;j++)
    M[i][j]={int(i==j)+b*G[i][j],d*G[i][j]};
  J out{0,0};
  for(int i=0;i<24;i++){
    J u=M[i][i];require(u.x>0,"Gram determinant");
    out=out+J{loga(u.x),u.d/u.x};
    J inv{1/u.x,-u.d/(u.x*u.x)};
    for(int j=i+1;j<24;j++){
      J fac=A(-1)*(M[j][i]*inv);
      for(int l=j;l<24;l++)M[l][j]=M[l][j]+fac*M[l][i];
    }
  }
  return out;
}
void response(int L,A Q){
  map<Mode,int> modes;
  for(int p=0;p<=2;p++)for(int m=0;m<L*L*L*L;m++){
    int z=m;Mode k;
    for(int i=0;i<4;i++){
      int j=2*(z%L)+(i<p);z/=L;
      k[i]=min(j,2*L-j);
    }
    sort(k.begin(),k.end());modes[k]+=p?(3-p):-3;
  }
  A a=q(23,8);
  array<A,6> ts{0,q(1,4),q(1,2),q(9,10),q(9999,10000),q(99999999,100000000)};
  array<J,6> S{};
  for(auto [k,w]:modes){
    Mat G=gram(L,k);
    for(size_t i=0;i<ts.size();i++)S[i]=S[i]+A(w)*logdet(G,ts[i],a);
  }
  for(size_t i=0;i<ts.size();i++){
    A t=ts[i],dh=a/4-1,h=1+dh*t;
    A ratio=expa(3*loga(h)-q(9,2)*loga(1-t)-S[i].x/2);
    A resp=3*dh/h+q(9,2)/(1-t)-S[i].d/2;
    require(arb_rel_accuracy_bits(resp.v)>90,"Gaussian cancellation");
    if(i==0)require((resp+q(3,2)*dh).contains_zero() && ratio.contains(1),"uniform tangent");
    if(i==4)require(abs(Q-ratio)<q(1,100),"skeleton limit");
    cout<<"saddle N="<<2*L;show("t",t,9);show("ratio",ratio);show("B",resp);cout<<"\n";
  }
}
// Compact Maxwell sum. The two omitted tails are dominated geometrically.
J theta(A x,int odd){
  A c=pi()*pi()/2;
  J out{0,0};
  for(int n=odd;n<=12;n+=2){
    A e=c*n*n,y=(n?2:1)*expa(-e*x);
    out=out+J{y,-e*y};
  }
  require(x>q(7,10),"Maxwell domain");
  A R=4*expa(-169*c*x);
  return {inflate(out.x,R),inflate(out.d,169*c*R)};
}
A reduced(int n){
  A out=sqrt(2*pi())/2;
  for(int j:{0,1}){
    vector<A> s[2];
    for(int k:{0,1})for(int i=0;i<n;i++)s[k].push_back(power(sn(pi()*(2*i+k)/(2*n)),2));
    A t=1;
    for(int a=0;a<n;a++)for(int b=0;b<n;b++)for(int c=0;c<n;c++)if(j+a+b+c){
      A w,r=2*sqrt(s[j][a]+s[0][b]+s[0][c]);
      arb_asinh(w.v,(r/2).v,precision);
      A y=expa(-2*n*w);
      t=t*power((1-y)/(1+y),2);
    }
    out=out*power(t,j?1:3);
  }
  return out;
}
void weak(){
  map<int,A> K;
  for(int n:{4,6,8,12,16,24,32}){
    A d=det0(n,0),e=det0(n,1),f=det0(n,2);
    K[n]=32*sqrt(2*pi())*power(d,3)/(power(A(n),6)*e*e*f);
    require(arb_overlaps(reduced(n).v,K[n].v),"dimension reduction");
    if(!K.count(n/2))continue;
    A Q=K.at(n/2)/K[n]*power(sqrt(q(32,23)),3);
    require(n==8?Q<1:Q>1,"weak sign");
    cout<<"weak N="<<n;show("K",K[n]);show("Q",Q);show("signed",K[n]*(Q-1));
    show("abelianRate",q(9,32)*power(A(n),4)*(1-cs(pi()/(n*n))));cout<<"\n";
    if(n<=16)response(n/2,Q);
  }
  for(A b:{inv(0,u(1,q(21078,10000))),q(10111331,10000000),q(21078,10000),inv(0,u(1,6)),inv(0,u(1,29))}){
    A y=inv(1,u(0,b));
    cout<<"match";show("SU",y,20);show("circle",b,20);show("u",u(0,b));cout<<"\n";
    A prev=0;
    for(int j:{0,1,2}){
      A h=1-q(9*j,64),x=h*b;
      J z=theta(x,0),w=theta(x,1);
      A R=w.x/z.x,resp=-q(9,32)*b*(w.d/w.x-z.d/z.x);
      require(R>prev && resp>0,"Maxwell monotonicity");
      cout<<"maxwell "<<j;show("R",R,36);show("B",resp);show("qB",R*resp/(1+R),36);
      if(!j)prev=R;
      if(j==2)show("minusD",loga((1+R)/(1+prev)),36);
      cout<<"\n";
    }
  }
}
