// Independent Arb computation. No includes, functions or generated code from the package.
#include <flint/acb.h>
#include <flint/arb.h>
#include <array>
#include <algorithm>
#include <fstream>
#include <sstream>
#include <string>
#include <iostream>
#include <cmath>
#include <stdexcept>
using namespace std;
static long bits;
static void demand(bool ok,string reason){if(!ok) throw runtime_error(reason);}
class Ball {
public:
 acb_t val;
 Ball(long n=0){acb_init(val);acb_set_si(val,n);}
 Ball(const Ball& rhs){acb_init(val);acb_set(val,rhs.val);}
 ~Ball(){acb_clear(val);}
 Ball& operator=(const Ball& rhs){acb_set(val,rhs.val);return *this;}
 arb_ptr data(){return acb_realref(val);}
 arb_srcptr data() const {return acb_realref(val);}
 Ball imag() const {Ball z;arb_set(z.data(),acb_imagref(val));return z;}
 Ball real() const {Ball z;arb_set(z.data(),data());return z;}
 Ball endpoint(bool upper)const{
   demand(acb_is_real(val)&&acb_is_finite(val),"endpoint");
   Ball z;
   (upper?arb_get_ubound_arf:arb_get_lbound_arf)(arb_midref(z.data()),data(),bits);
   return z;
 }
 Ball root() const{Ball z;arb_sqrt(z.data(),data(),bits);return z;}
 Ball mag()const{Ball z;acb_abs(z.data(),val,bits);return z;}
 Ball sinc()const{Ball z;acb_sinc(z.val,val,bits);return z;}
 Ball cosine()const{Ball z;acb_cos(z.val,val,bits);return z;}
 Ball exponential()const{Ball z;arb_exp(z.data(),data(),bits);return z;}
 long floor()const {auto z=endpoint(false);return arf_get_si(arb_midref(z.data()),ARF_RND_FLOOR);}
};
Ball operator+(const Ball&a,const Ball&b){Ball z;acb_add(z.val,a.val,b.val,bits);return z;}
Ball operator-(const Ball&a,const Ball&b){Ball z;acb_sub(z.val,a.val,b.val,bits);return z;}
Ball operator*(const Ball&a,const Ball&b){Ball z;acb_mul(z.val,a.val,b.val,bits);return z;}
Ball operator/(const Ball&a,const Ball&b){Ball z;acb_div(z.val,a.val,b.val,bits);return z;}
bool operator>(const Ball&a,const Ball&b){return arb_gt(a.data(),b.data());}
Ball square(const Ball& a){Ball z;acb_sqr(z.val,a.val,bits);return z;}
Ball span(const Ball& a,const Ball& b){Ball z;arb_union(z.data(),a.data(),b.data(),bits);return z;}
Ball parse(const string& s){
 auto pos=s.find('/');
 return Ball(stol(s))/(pos==string::npos?1:stol(s.substr(pos+1)));
}
Ball pi;
bool same(Ball t,Ball u){return arb_overlaps(t.data(),u.data());}
Ball factor(Ball a){
 Ball t=square(a);
 return (1+t)*((1+t)/(1-t)).root()/(2*square(pi));
}
void budget(string src){
 // Femtounit fees sum exactly. Recompute the positive integral using an
 // adverse |t| bound of 3 and the exact exponential form of tanh.
 ifstream price(src+"/debits.txt"),idx(src+"/index.txt"),rad(src+"/gain.txt"),expected("data/cover.csv");
 string line;getline(expected,line);
 int total=0,all=0;
 for(int block=0;block<56;block++){
   int row=block%45+(block>=45?34:0),ref=block/45;
   int edge=row<20?74*row:1480+37*(row-20);
   Ball a=Ball(edge)/7400,b=Ball(row==44?2400:edge+(row<20?74:37))/7400;
   long charges[2]={},i,f,j,c,d,den;int n=0,used=0,units=row<19?120:128;
   int early=0,late=0,first=0;
   Ball integral;
   while(true){
     demand(bool(price>>i>>f>>j>>c>>d)&&i==row&&f==ref&&c>=0&&d>=0,"fees");
     charges[0]+=c; charges[1]+=d;
     if(j==-4)break;
     if(j<0){early+=j==-2;late+=j==-3;first+=j==-1;continue;}
     string lo,hi,x,y;
     demand(j==n++&&bool(idx>>i>>f>>lo>>hi>>x>>y>>den)&&i==row&&f==ref&&den>0,"index");
     int end=units+(units<240?8:units<600?10:16)/(1+ref);
     demand(same(a,parse(lo))&&same(b,parse(hi))&&same(Ball(units)/400,parse(x))&&same(Ball(end)/400,parse(y)),"cuts");
     long area=units*(end-units);units=end;
     demand(bool(getline(rad,line)),"short gain input");
     if(line.find("fail ")==0)continue;
     double dl,dh;istringstream read(line);
     demand(bool(read>>dl>>dh)&&isfinite(dl)&&isfinite(dh)&&dh>=dl,"radial interval");
     if(dl<=0)continue;
     Ball D;arb_set_d(D.data(),dl);
     Ball X=pi*(4*parse(x)/square(b)-2*b/(1-square(b)).root());
     demand(X>36,"small X");
     Ball credit=D-(3+1/pi)*(1/(1+X.exponential()))-2*D/(1+X.exponential());
     demand(credit>0,"credit");
     integral=integral+credit*den*area;used++;
   }
   demand(units==888&&first==1&&early==(row<19?29:30)&&late==15,"support");
   all+=n;
   if(ref!=(row>=34))continue;
   long g=(integral*factor(a)/160000).floor();
   long p=-(factor(b)*(-charges[0])/1000000).floor();
   long m=-(factor(b)*(-charges[1])/1000000).floor();
   demand(bool(getline(expected,line)),"csv");
   replace(line.begin(),line.end(),',',' ');
   istringstream want(line);string L,H; long G,P,M,N,U,K;
   demand(bool(want>>i>>L>>H>>G>>P>>M>>N>>U>>K)&&i==row&&same(a,parse(L))&&same(b,parse(H)),"row");
   cout<<i<<" "<<g<<" "<<p<<" "<<m<<" "<<g-p-m<<" "<<used<<"/"<<n<<endl;
   demand(g==G&&p==P&&m==M&&g-p-m==N&&N>=42749097&&used==U&&n==K,"margin");
   total++;
 }
 demand(total==45&&all==4575&&!(idx>>line)&&!(rad>>line)&&!(price>>line)&&!(expected>>line),"record count");
 cout<<"PASS C++ full assembly"<<endl;
}
// No rate files are used for the following proof. Independently bisect
// rectangles in scaled distance, height and shape until the ratio exceeds .21.
using Range=array<Ball,2>;
using Domain=array<Range,6>;
Ball tail(int chart,const Domain& box){
 auto arg=[&](int i){return span(box[i][0],box[i][1]);};
 Ball h=arg(0),v=arg(1),k=arg(2),y=arg(3),rho=arg(4),tau=arg(5);
 const Ball c=square(v),a=square(k),u=a*c, mu=square(Ball(109)/1000);
 // Z physical / R^2 in first chart, kappa^2 Z physical at outer end.
 Ball F,D,T,G,imag;arb_one(acb_imagref(imag.val));
 for(int i=chart==2?4:0;i<5;i++){
   Ball t=i==4?h:h*span(Ball(i)/4,Ball(i+1)/4);
   Ball w=y+(chart?-1:1)*imag*t*v;
   Ball s=k*w;
   T=w*(2*s).sinc();
   Ball z=(chart?square(s.cosine()):square(w*s.sinc()))/2;
   Ball q=chart?u:c;
   F=(z*(z+rho*q)+tau*square(q))/T;
   D=(2*z+rho*q)*(chart?a:Ball(1))+(chart?1:-1)*(2*s).cosine()*F/T;
   if(!acb_is_finite(D.val))return -1;
   if(i!=4)G=G+D.real().endpoint(false);
 }
 G=(chart==2?F.imag()/v:G*h/4).endpoint(false);
 if(!(G>0))return -1;
 Ball inv=chart?c*square(a):c;
 // 1/(1+|f|^2) <= min((inv/G)^2, (inv*v/|F|)^2).
 Ball l=square(inv/G).endpoint(true);
 if(F.mag()>0){Ball z=square(inv*v/F.mag()).endpoint(true);if(l>z)l=z;}
 if(!(1>8*l))return -1;
 Ball z=9*a-Ball(15)/(4*square(T));
 if(!acb_is_finite(z.val))return -1;
 Ball penalty=mu*(c*z.real().mag()+F.real().mag()*v*z.imag().mag()/G);
 Ball slope=(16+square(1+4*l)/(1-2*l))*mu*square(D.mag());
 return (1-penalty-(square(inv*(2+mu*c*z.mag()))+slope)/(4*square(G))).endpoint(false);
}
void cover(int chart,Domain box,const array<double,6>& priority,int depth,int& count,int& excluded,Ball& least){
 if(box[1][0]*box[2][0]>Ball(11)/1000){excluded++;return;}
 Ball z=tail(chart,box);
 if(z>Ball(21)/100){count++;if(least>z)least=z;return;}
 demand(depth<42,"branch depth");
 auto order=priority;
 int j=max_element(order.begin(),order.end())-order.begin();
 order[j]/=2;
 auto before=box[j];Ball m=(before[0]+before[1])/2;
 for(int i=0;i<2;i++){
    box[j]=before;box[j][i]=m;
    cover(chart,box,order,depth+1,count,excluded,least);
 }
}
int main(int argc,char**argv){
 demand(argc==3,"bits input");bits=stol(argv[1]);demand(bits==256||bits==512,"precision");
 arb_const_pi(pi.data(),bits);
 cout<<FLINT_VERSION<<" "<<bits<<endl;
 demand(Ball(38)/100>pi/2-Ball(6)/5,"overlap");
 for(int i=0;i<3;i++){
    Domain box={Range{Ball(1)/2,Ball(3)/2},Range{0,Ball(1)/4},Range{0,i?Ball(38)/100:Ball(6)/5},Range{1,1},Range{0,Ball(33)/10},Range{Ball(-11)/25,Ball(11)/25}};
    if(i==2){box[1][0]=box[1][1];box[2][1]=Ball(44)/1000;box[3][0]=0;}
    int n=0,m=0;Ball least=1;
    array<double,6> pr[3]={{14,16,40,0,4,3},{12,10,14,0,1,1},{12,0,3,18,1,1}};
    cover(i,box,pr[i],0,n,m,least);
    cout<<"chart "<<i<<" accepted "<<n<<" excluded "<<m<<" least ";
    arb_printn(least.data(),15,0);cout<<endl;
 }
 cout<<"PASS C++ tail through .011"<<endl;
 budget(argv[2]);
}
