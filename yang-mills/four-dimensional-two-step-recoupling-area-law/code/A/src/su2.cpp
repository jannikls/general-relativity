#include "cond.hpp"
#include "high.hpp"
// Independent recombination. Input order is fixed by pack.py. Decimal strings
// are rounded back out past the binary64 inputs before any cancellation.
ifstream datafile("overlaps.txt");
R readR(){string s;require(bool(datafile>>s),"truncated overlap");return R(s);}
R bigR(){R x=readR();require(lo(x)>R("-1e-20"),"negative norm");return hi(x*R("1.00000001")+R("1e-25"));}
R ball(){R x=readR(),y=bigR();return inflate(x,y+R("1e-12")*(1+abs(x)));}
int bit(int i,int p){return (i>>(2-p))&1;}
int perm(int m,int a,int b,int c){
  auto edge=[&](int i,int j){return bit(m,i+j-1);};
  return 4*edge(a,b)+2*edge(a,c)+edge(b,c);
}
struct Moment{
  R v,w,y,err,der,raw;
  void read(int E,R delta,R G,R u){
    v=bigR();w=readR();y=bigR();
    const int count[]={54,368,6423,74712};require(abs(readR()-count[E/2-2])<q(1,2),"column multiplicity");
    err=sqrt(bigR());der=sqrt(bigR());readR();
    R col=bigR(),ec=bigR();
    // Choice of perpendicular axis may vary. Project the error
    // of each of the three truncated weights separately.
    R shift=delta*sqrt(3*G);
    raw=hi(sq(sqrt(col)+sqrt(ec)+shift));
    err=hi(err+shift*power(u,E/2));
    der=hi(der+200*shift*power(u,E/2));
  }
  R column(R t){
    return hi(sq(sqrt(v+2*t*w+sq(t)*y+R("1e-12"))+err+t*der));
  }
};
struct Twist{
  R a,b,c,W[4][4],block[7][5];Moment col[4];
  void read(R delta,R G,R u,R *k){
    a=ball();b=inflate(ball(),delta*200);c=inflate(ball(),delta*20000);
    for(int j=0;j<4;j++)col[j].read(4+2*j,delta,G,u);
    for(auto &row:W)for(R &x:row)x=inflate(ball(),5*delta);
    for(int f=0;f<7;f++){
      int j=popcount(unsigned(f));
      for(int l=0;l<(j==1?5:2);l++){
        int E=l<2?4:2,F= l<2?4+2*l:2*l;
        R kap=E==4?k[j]:16*sq(u);
        R x=bigR(),y=bigR();
        block[f][l]=hi(sq(sqrt(x)+sqrt(y)+delta*sqrt(6*kap*power(u,F)*G)));
      }
    }
  }
};
R single(Twist &w,R u,R h,R V){
  R norm=0,a=0;
  for(int i=0;i<4;i++){
    R sum=0;
    for(int j=0;j<4;j++){
      R c=0;
      for(int l=0;l<4;l++)inc(c,w.W[i][l]*w.W[l][j]);
      inc(a,sq(c));inc(sum,abs(w.W[i][j]));
    }
    norm=peak(norm,sum*sq(u));
  }
  return hi(sq(p4(u)*sqrt(a)+V)+sq(h+V)+2*V*sq(norm+sqrt(h)));
}
R recovery2;
void extra(){
  ifstream f("aux.txt");
  for(int i:{105,110}){
    int ix;require(bool(f>>ix)&&i==ix,"aux index");
    R z[4];
    for(int k=0;k<4;k++){
      string a,b;require(bool(f>>a>>b),"aux");
      z[k]=hi(R(a)+R(b)*R("1.00001")+R("1e-10"));
    }
    R x=(sq(z[0])+2*sq(z[1])+sq(z[2]))/4,y=(sq(z[1])+2*sq(z[2])+sq(z[3]))/4;
    R w=(sq(x)+sq(y))/2;
    cout<<"aux "<<i<<" "<<ceil12(x)<<" "<<ceil12(w)<<endl;
    if(i==105)require(x<R("1.034")&&w<R("1.035"),"3D double");
    else require(w<R("1.046"),"chord");
  }
  long coeff[]={1000,603,227,57,10,2};
  for(int i=1;i<=5;i++)
    require(bess(2*i+1,R("8.32"))/bess(1,R("8.32"))<q(coeff[i],1000),"conditional kernel");
  R D=R("1.035")*(1+3*sq(bess(3,R("4.16"))/bess(1,R("4.16"))));
  R r=R(".185"),C1=(r+power(r,3))*D+4*p4(r), C2=2*sq(r)*D+4*p4(r);
  R p=2*(SU2(R("1.1")).u[1]+ln(R("1.046"))/(32*R(".06")));
  require(3*SU2(R("1.04")).u[2]<1,"adjoint insertion");
  require(C1<1&&C2<1&&p<1,"minor range");
  recovery2=lo(4*(64*sq(1-sq(C1))+56*sq(1-sq(C2)))+192*sq(1+3*SU2(R("1.016")).u[2]-sq(p))+32);
  cout<<"second "<<-ceil12(-recovery2)<<endl;
}
R node(int idx){
  require(idx>=1016000&&idx<=1036000,"domain");
  R b=q(idx,1000000);SU2 s(b);R u=s.u[1];
  require(s.u[2]<q(690,1000)*sq(u)&&s.u[3]<q(360,1000)*power(u,3),"spin discount");
  for(int j=4;j<=5;j++)require(s.u[j]<q(360,1000)*power(u,j),"higher spins");
  R delta=bigR()*R("1.01"),eps=bigR()*R("1.01"),pre=power(2*bess(1,2*b)/(2*b*sq(s.c)),24);
  R G=hi(pre*ball()*(1+eps));
  R recovery[2];for(auto &x:recovery)x=lo(readR()*R(".99999")-R("1e-9"));
  // The four temporal windings in (4,2,2) are orthogonal to the vacuum by center charge.
  for(auto &x:recovery)x=lo(x+8*power(u,8)*p4(R(".966")));
  R dia[8][5][5][4]{};
  while(true){
    int m,i,j,f,g;require(bool(datafile>>m),"diagonal");if(m==-1)break;
    datafile>>i>>j>>f>>g;
    require(m>=0&&m<8&&i>=0&&j>=0&&i+j<=4&&f>=0&&g>=0&&f<=1&&g<=1,"index");
    inc(dia[m][i][j][2*f+g],hi(ball())*pre*(1+eps));
  }
  R diag[4]={};
  for(int j=0;j<=3;j++){
    int F=j==0?0:j==1||j==3?4:6;
    int L=j==3?2:4;
    for(int m=0;m<8;m++){
      R z=0;
      for(int i=0;i<=L;i+=2)for(int l=0;i+l<=L;l+=2){
        int e[]={i,l,L-i-l};
        for(auto p:{array<int,3>{0,1,2},{0,2,1},{1,2,0}}){
          auto [x,y,t]=p;
          if(!e[t]&&!bit(F,t)){inc(z,dia[perm(m,x,y,t)][e[x]][e[y]][2*bit(F,x)+bit(F,y)]);break;}
        }
      }
      diag[j]=peak(diag[j],z);
    }
    require(diag[j]>0,"missing diagonal");
  }
  R kap[4][11]={},k4[4]={};
  for(auto &[key,a]:grouped){
    R x=1;int f=key[0];
    for(int j=1;j<=5;j++)if(key[j+1])x=x*power(s.u[j],key[j+1]);
    x=x/(f==1||f==2?3:1);
    inc(kap[f][key[1]],x*q(a[2],1000000));
    if(key[1]==4)inc(k4[f],x*a[1]);
  }

  Twist T[8];for(auto &t:T)t.read(delta,G,u,k4);
  R B[13];for(auto &x:B)x=G;
  for(int j=48;j<200;j++){
    R x=q(j,200),z=0;if(!(u<x))continue;
    for(auto &t:T){
      R a=(1-power(x,12))*sq(t.a);
      for(int l=0;l<4;l++)inc(a,(power(x,4+l*2)-power(x,12))*t.col[l].raw);
      z=peak(z,a);
    }
    inc(z,power(x,12)*G);
    for(int E=6;E<=12;E+=2)B[E]=small(B[E],z/power(x,E));
  }
  auto productCap=[&](int type){
        R h=0;
        for(auto &t:T){
          R l;
          auto &r=pw6[type];
          for(int cut=3;cut<=5;cut++){
            auto &c=ceiling6[type][cut-3];
            R low=c[0]*sq(t.a),high=r[6]*G;
            for(int k=2;k<=cut;k++)inc(low,c[k]*t.col[k-2].raw);
            for(int k=cut+1;k<=5;k++)inc(high,max(0L,r[k]-r[6])*t.col[k-2].raw);
            // Only pairs admitting a low channel can have interference.
            auto &o=near6[type][cut-3];
            R shared=o[6]*G;
            for(int k=cut+1;k<=5;k++)inc(shared,max(0L,o[k]-o[6])*t.col[k-2].raw);
            R a=hi(low+high+2*sqrt(low*small(shared,high)));
            l=cut==3?a:small(l,a);
          }
          h=peak(h,l/1000);
        }
        return h;
  };
  R rest[4],strip[4],u12=power(u,12);
  for(int f=0;f<4;f++){
    rest[f]=s.tail(3,12,f)*G;
    for(int E=6;E<=10;E+=2){
      R same=kap[f][E]*power(u,E)*B[E];
      if(E==6){
        R h=productCap(f);
        cout<<"gain "<<idx<<" "<<f<<" "<<ceil12(same)<<" "<<ceil12(u12*h)<<endl;
        same=small(same,u12*h);
      }
      inc(rest[f],same+kap[f][E]*power(u,E+2)*B[E+2]);
    }
    strip[f]=u12*small(diag[f],f==3?16*B[10]:kap[f][4]*B[8]/p4(u));
  }
  for(int j=0;j<4;j++){
    R alt=u12*(productCap(4+j)+sq(u)*diag[j]);
    cout<<"strip "<<idx<<" "<<j<<" "<<ceil12(strip[j])<<" "<<ceil12(alt)<<endl;
    strip[j]=small(strip[j],alt);
  }
  R z[4]={};
  for(int m=0;m<8;m++){
    auto &t=T[m];
    R J[7];
    for(unsigned f=0;f<7;f++){
      int j=popcount(f);
      J[f]=hi(t.block[f][0]+2*t.block[f][1]+2*strip[j]+rest[j]);
    }
    R a=t.a,y=2*(t.b+24*u*a),dy=u/b+s.u[2]-sq(u);
    R yy=4*(t.c+48*u*t.b+(24*dy+576*sq(u))*a);
    R mu=hi(sqrt(J[0])),lambda=100;
    require(a>mu&&a<q(5,4),"Temple separation");
    for(int j=10;j<=36;j++){
      R al=power(u,5)*j/10,N0=1+24*sq(al)/p4(u);
      R vm=a+al*y,ray=lo((a+2*al*y+sq(al)*yy)/N0);
      R second=sq(vm)+u12*(sq(1+48*al)*G-sq(vm));
      for(auto &c:t.col)inc(second,c.column(al));
      second=hi(second/N0);require(ray>mu && second>sq(mu),"Temple");
      lambda=small(lambda,(second-mu*ray)/(ray-mu));
    }

    R bound=p4(lambda)+sq(J[0])+sq(rest[3]);
    for(int j=0;j<3;j++){
      int f=4>>j,v=j==0?m:j==1?perm(m,1,0,2):perm(m,2,0,1);
      R *g=t.block[f];
      inc(bound,single(T[v],u,J[f],g[2]+g[3]+g[4]+strip[3])+sq(J[7-f]));
    }
    int k=popcount(unsigned(m));z[k]=peak(z[k],bound);
  }
  R sum=0,no=0;
  for(int j=0;j<2;j++){
    R a=(sq(z[j])+2*sq(z[j+1])+sq(z[j+2]))/4;
    require(a>recovery[j] && recovery[j]>0,"minor sign");
    inc(sum,sq(a-recovery[j]));inc(no,sq(a));
  }
  R result=hi(ln(sum/2-recovery2*sq(p4(u))));
  cout<<"su2 "<<idx<<" "<<ceil12(result)<<" "<<ceil12(ln(no/2))<<" "<<ceil12(G);
  for(int j=6;j<=12;j+=2)cout<<" "<<ceil12(B[j]);cout<<endl;
  return result;
}
int main(int argc,char **argv){
  Precision bits(stoi(argv[1]));cout<<"bits "<<precision<<" "<<flint_version<<endl;
  extra();enumerate();fusion6();patterns(3);
  int idx;map<int,R> Z;
  while(datafile>>idx){require(!Z.contains(idx),"duplicate");Z[idx]=dec(ceil12(node(idx)));}
  require(Z.size()>=2,"nodes");
  ifstream low("lower.txt");int i;long v;
  while(low>>i>>v){
    if(i>=Z.rbegin()->first)break;
    auto r=Z.upper_bound(i),l=prev(r); int step=i<1024800||i>=1025100?50:i<1024950?5:1;int j=i+step;
    require(j<=r->first,"crossed chord");
    R x=q(l->first,1000000),y=q(r->first,1000000),t=q(i,1000000);
    SU2 a(x),b(y),c(t);
    R F=l->second+768*ln(a.c),H=r->second+768*ln(b.c),slope=(H-F)/(y-x);
    R D=2*(F+(t-x)*slope-768*ln(c.c)+q(step,1000000)*pos(slope-768*c.u[1]))-dec(v);
    cout<<"cell 2 "<<i<<" "<<j<<" "<<ceil12(D)<<'\n';
  }
  flint_cleanup();
}
