// Real balls. Comparison of knot abscissae uses explicit disjointness checks.
#include <flint/arb.h>
#include <flint/arb_hypgeom.h>
#include <algorithm>
#include <array>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>
#include <stdexcept>
using namespace std;
thread_local long prec=256;
void insist(bool h,const string &s){if(!h)throw runtime_error(s);}
struct B{
 arb_t a;
 B(){arb_init(a);} B(int n):B(){arb_set_si(a,n);}
 B(const string& s):B(){insist(!arb_set_str(a,s.c_str(),prec)&&arb_is_finite(a),"decimal "+s);}
 B(const B&x):B(){arb_set(a,x.a);}
 B&operator=(const B&x){arb_set(a,x.a);return *this;}
 ~B(){arb_clear(a);}
};
B pi(){B t;arb_const_pi(t.a,prec);return t;}
#define binary(op,fn) B op(const B&x,const B&y){B z;fn(z.a,x.a,y.a,prec);return z;}
binary(operator+,arb_add) binary(operator-,arb_sub) binary(operator*,arb_mul) binary(operator/,arb_div)
binary(mx,arb_max) binary(mn,arb_min) binary(hull,arb_union)
#define unary(op,fn) B op(const B&x){B z;fn(z.a,x.a,prec);return z;}
unary(ln,arb_log) unary(ex,arb_exp) unary(sq,arb_sqrt) unary(erfcB,arb_hypgeom_erfc) unary(inv,arb_hypgeom_erfcinv)
bool lt(const B&x,const B&y){return arb_lt(x.a,y.a);}
B powi(const B&x,int n){B y;arb_pow_ui(y.a,x.a,n,prec);return y;}
B root(const B&x,int n){B y;arb_root_ui(y.a,x.a,n,prec);return y;}
using Row=vector<B>;using Mat=vector<Row>;
thread_local ostringstream output;
void show(const string&label,const B&x){
 insist(arb_is_finite(x.a),label+" not finite");
 char* z=arb_get_str(x.a,prec==256?40:65,0);output<<label<<" "<<z<<"\n";flint_free(z);
}
Mat read(string name,int size,bool nan=false){
 ifstream f("data/"+name+".txt");insist(bool(f),name);
 Mat t;string l;
 while(getline(f,l)){
    istringstream q(l);Row r;string u;
    while(q>>u)r.push_back(nan&&u=="nan"?B(0):(nan&&u=="inf"?B(999):B(u)));
    insist(int(r.size())==size,name+" columns");t.push_back(r);
 }
 return t;
}
struct Tab{
 Mat t;vector<double>x;
 Tab(string name,int n=2):t(read(name,n)){
    for(auto&r:t){
      if(!x.empty())insist(lt(t[x.size()-1][0],r[0]),"unordered");
      x.push_back(arf_get_d(arb_midref(r[0].a),ARF_RND_NEAR));
    }
 }
 B get(const B&e,int j=1)const{
    double d=arf_get_d(arb_midref(e.a),ARF_RND_NEAR);
    size_t i=lower_bound(x.begin(),x.end(),d)-x.begin();
    if(i<t.size()&&arb_equal(e.a,t[i][0].a))return t[i][j];
    insist(i>0&&i<t.size()&&lt(t[i-1][0],e)&&lt(e,t[i][0]),"outside or ambiguous interpolation");
    auto &a=t[i-1],&b=t[i];return a[j]+(b[j]-a[j])*(e-a[0])/(b[0]-a[0]);
 }
};
Row partitionAt(B lo,B hi,initializer_list<const Tab*> tabs){
 Row v{lo,hi};
 for(auto p:tabs)for(auto&r:p->t)if(lt(lo,r[0])&&lt(r[0],hi))v.push_back(r[0]);
 sort(v.begin(),v.end(),lt);
 v.erase(unique(v.begin(),v.end(),[](auto&a,auto&b){return arb_equal(a.a,b.a);}),v.end());
 for(size_t j=1;j<v.size();j++)insist(lt(v[j-1],v[j]),"overlap");
 return v;
}
void stats(string tag,B w){
 B pg=erfcB(sq(0-ln(w)));
 show(tag+".share",w);show(tag+".P10max",w/ex(1));show(tag+".conditionalZ",sq(2)*inv(2*w));
 show(tag+".TS",0-2*ln(w));show(tag+".PGp",pg);show(tag+".PGz",sq(2)*inv(2*pg));
}
B pl(const Tab&t,B time){
 B sum;auto v=partitionAt(72000000,B("2.6e9"),{&t});
 for(size_t i=1;i<v.size();i++){
    B a=v[i-1],b=v[i],u=t.get(a),m=(t.get(b)-u)/(b-a);
    sum=sum+m*ln(b/a)+(u-m*a)*(1/a-1/b);
 }
 return 4*pi()*86400*time*B("5.8e-8")*sum;
}
void exposure(const Tab&K,const Tab&I,const Tab&A){
 B yr=B("365.25"),k=pl(K,335),i=pl(I,4605),a=pl(A,18*yr);
 show("E2.K",k);show("E2.IC",i);show("E2.A",a);
 stats("E2.KI",k/(k+i));stats("E2.KIA",k/(k+i+a));
 stats("E2.IC70",k/(k+70+a));
 B lo=72000000,hi("2.6e9"),best,bi;
 for(auto&e:partitionAt(lo,hi,{&K,&I,&A})){
    B x=335*K.get(e),y=4605*I.get(e),z=18*yr*A.get(e);
    best=mx(best,x/(x+y+z));bi=mx(bi,x/(x+y));
 }
 stats("PL.sup",best);stats("PL.supKI",bi);
 insist(lt(best,B(".016954"))&&lt(B(".016953"),best),"PL max");
 Tab J("IC9lim"),U("AUGlim");
 auto v=partitionAt(lo,hi,{&K,&J,&U});B w0,ub;
 B f=4*pi()*335*86400,c=B("2.44")/ln(10);
 // Each E/L(E) monotone on its own affine segment. Bound positive numerator
 // and denominator terms separately on subsegments to cover the full continuum.
 for(size_t j=1;j<v.size();j++){
    B x=v[j-1],y=v[j];int n=j==1?1000:100;
    for(int r=0;r<n;r++){
        B l=r==0?x:x+(y-x)*r/n,h=r+1==n?y:x+(y-x)*(r+1)/n;
        B z=f*mx(K.get(l),K.get(h));
        B o=c*(B("2.243")*mn(l/J.get(l),h/J.get(h))+B("1.310")*mn(l/U.get(l),h/U.get(h)));
        ub=mx(ub,z/(z+o));
    }
 }
 w0=f*K.get(lo)/(f*K.get(lo)+c*lo*(B("2.243")/J.get(lo)+B("1.310")/U.get(lo)));
 show("proxy.PGzBound",sq(2)*inv(2*erfcB(sq(0-ln(ub)))));show("proxy.supLower",w0);show("proxy.supUpper",ub);stats("proxy.at72",w0);
 insist(lt(ub,B(".0251"))&&lt(B("2.48"),sq(2)*inv(2*erfcB(sq(0-ln(ub))))),"proxy floor");
 stats("IC.rounded",B(".01")/B(".99"));show("IC.rounded.P10",B(".01")*ex(B("-.99")));
}
void spectra(const Tab&K,const Tab&I,const Tab&A,int mass){
 string tag="M"+to_string(mass)+".";Tab s("input"+to_string(mass),11);
 B lo=72000000,hi("2.6e9");
 auto nodes=partitionAt(lo,hi,{&s,&K,&I,&A});
 B total,nu,ph,km;
 for(size_t j=1;j<nodes.size();j++){
    B u=nodes[j-1],v=nodes[j],dx=v-u;
    auto fold=[&](const Tab&t,B days){
       B x=s.get(u,3),y=s.get(v,3);
       return 4*pi()*days*86400*dx*((2*x+y)*t.get(u)+(x+2*y)*t.get(v))/6;
    };
    B b=fold(K,335);km=km+b;total=total+b+fold(I,4605)+fold(A,B("6574.5"));
    nu=nu+dx*(s.get(u,1)+s.get(v,1))/2;ph=ph+dx*(s.get(u,2)+s.get(v,2))/2;
 }
 show(tag+"Nband",nu);show(tag+"Gband",ph);show(tag+"GoverN",ph/nu);show(tag+"GoverN220",s.get(220000000,2)/s.get(220000000,1));
 show(tag+"K",km);show(tag+"total",total);show(tag+"share",km/total);
 if(!mass){
   B d=sq(km/(4*pi()*4*pi()*335*86400))/B("3.0856775814913673e18");
   show(tag+"d_pc",d);show(tag+"near",d/(3*B("17425.214278985473")));
   insist(lt(B(".26"),ph/nu)&&lt(ph/nu,B(".27")),"burst ratio");
 }
 B all,noKG;ifstream f("data/limits.txt");int idx;string name,en,val;array<B,6> maxima;int nt=0;
 while(f>>idx>>name>>en>>val){
    nt++;B edge(en),sum;int col=4+idx;
    for(size_t j=1;j<s.t.size();j++){
        auto &a=s.t[j-1],&b=s.t[j];if(!lt(edge,b[0]))continue;
        B x=mx(a[0],edge); B y=a[col]+(b[col]-a[col])*(x-a[0])/(b[0]-a[0]);
        sum=sum+(b[0]-x)*(b[col]+y)/2;
    }
    B R=sum*B("3.15576e17")/(total*B(val));show(tag+name+"."+en,R);
    all=mx(R,all);if(idx)noKG=mx(R,noKG);maxima[idx]=mx(maxima[idx],R);
 }
 insist(nt==28,"thresholds");show(tag+"R",all);show(tag+"RwithoutKG",noKG);show(tag+"KMcap",km/total/all);
 show(tag+"PanyCap",1-ex(0-1/all));
 if(mass==22000)insist(lt(all,B("2.8"))&&lt(B("2.5"),all),"off-grid");
 if(mass==100000)insist(lt(noKG,1)&&lt(3,all),"KG");
 if(mass){
    B norm=4*pi()*mass*B("5.6095886e23")/B("2.1507437221339495e22");
    B S=4*pi()*powi(mass/B("2.176434e-5"),2);
    show(tag+"fitk2",norm/total*S*S);show(tag+"kmax",ln(total/norm)/ln(S));
 }
}
void thermal(){
 B mp("2.176434e-5"),tp("5.391247e-44"),p=pi();
 B mu=hull(B("0.004387534232695659022"),B("0.004387534232695659565"));
 B beta=hull(B("1.640691542647667962"),B("1.640691542647668631"));
 B qP=sq(beta/(1+beta)),sig=4*p/(mp*mp),T=B("1.220890e19")*mp/(8*p),age("4.3549e17");
 B mass("1e9"),n("1e-20"),x=B(".93827208816")*mass/T,r=1/(ex(x)+1),s=1/(sig*mass*mass),z=x-ln((1-n)/n);
 show("GSL.x",x);show("GSL.s",s);show("GSL.nstar",r);show("GSL.sr",s*r);show("GSL.perNet",z);
 show("GSL.Fclassical",z*(n-s*r));show("GSL.Fmirror",z*s*(n-r));show("GSL.perGross",z*(n-s*r)/((1-s*r)*n));
 show("bath.redistributedGamma1",s);show("bath.redistributedGamma2",s*s);
 show("GSL.at10TeV",B(".93827208816")/10000-ln((1-n)/n));
 insist(lt(-47,z)&&lt(z,-46)&&lt(s*r,n)&&lt(n,r),"witness");
 show("Tgram",T);show("sigma",sig);show("qP",qP);show("PageTime",1-powi(qP,3));
 show("te1e9",powi(mass/mp,3)*tp/(3*mu));
 B af=B(".5")*7*powi(p,4)/(8*15*2*p),as=4*powi(p,4)/(15*2*p);
 for(auto c:{6*af,10*af,4*as+90*af})show("C4Teq",4*p*root(4*mu/c,4));
 auto edge=[&](int j,B time){return mp*root(time*mu/(tp*powi(sq(4*p),j)),3+j);};
 for(int j=0;j<=6;j++){
    string label="j"+to_string(j)+".";
    show(label+"survive",edge(j,(3+j)*age));show(label+"frozen",edge(j,3*age));
    for(auto t:{"1e25","1e27","1e28","1e29","1e30"})show(label+t,edge(j,B(t)));
 }
 for(B q:{B(".5"),qP})for(int a:{3,10,30,100,300}){
    B u=q*mp*root(3*mu*a/((1-powi(q,3))*tp),3);string k=(lt(q,B(".6"))?"half":"page")+to_string(a);
    show(k+".upper",u);for(auto t:{"1e27","1e28","1e29"})show(k+".kmin"+t,ln(B(t)*mu/(tp*powi(u/mp,3)))/ln(sig*u*u));
 }
 for(int m:{270000,9270000,9290000,3220,3240,100000})for(int j:{0,1,2,4}){
    B y=3*B(".397293")*powi(B(m)/B("1e9"),3)*powi(sq(sig)*m,j)/(3+j);
    show("remaining."+to_string(m)+"."+to_string(j),y);
    if((j==2&&m==9270000)||(j==4&&m==3220))insist(lt(y,age),"death");
    if((j==2&&m==9290000)||(j==4&&m==3240))insist(lt(age,y),"survival");
 }
 show("KG.unit",B("1.19e-17")*B("3.15576e17"));
 for(auto t:{"5.8e-8","3.3e-9","7.5e-10"})show(string("primaryMatch.")+t,edge(4,B("4.676e19")/B(t)));
}
// Stability across nonnegative mixtures of the discrete templates.
// Exact saddle of the 44-by-28 normalised table, certified by explicit primal and dual weights.
void mixture(){
 auto m=read("mix",33);insist(m.size()==44,"mix rows");
 size_t a=0,b=0;
 for(size_t i=0;i<m.size();i++)if(arb_equal(m[i][0].a,B(30000).a))b=i;
 insist(b!=0 && arb_equal(m[a][0].a,B(4000).a),"active");
 B p=m[a][5],q=m[a][26],r=m[b][5],t=m[b][26],D=q-p+r-t;
 B w=(r-t)/D,l=(q-t)/D;
 B upper,lower("1e40"),wide("1e40"),single("1e40"),drop("1e40");
 insist(lt(0,w)&&lt(w,1)&&lt(0,l)&&lt(l,1),"dual");
 for(int j=5;j<33;j++)upper=mx(upper,w*m[a][j]+(1-w)*m[b][j]);
 for(auto&row:m){
    B full,omitted;
    for(int j=5;j<33;j++){full=mx(full,row[j]);if(j>=10)omitted=mx(omitted,row[j]);}
    single=mn(single,full);drop=mn(drop,omitted);
    lower=mn(lower,l*row[5]+(1-l)*row[26]);
    wide=mn(wide,(983*row[5]+17*row[26])/(1000*row[4]));
 }
 show("mix.single",single);show("mix.omitSingle",drop);show("mix.four",w);show("mix.KGweight",l);show("mix.primal",upper);show("mix.dual",lower);show("mix.wideLower",wide);
 insist(lt(B("2.55053"),lower)&&lt(upper,B("2.55054"))&&lt(drop,1)&&lt(B("1.18"),wide),"minimax");
}

void windows(){
 auto dwarf=read("dwarfs",5);insist(dwarf.size()==3,"dwarf rows");
 auto dm=read("dmfold",33);insist(dm.size()==131,"dm rows");
 auto c=read("chianese",12,true),h=read("thoss",13,true);
 insist(c.size()==21&&h.size()==300,"archives");
 for(int j=0;j<=6;j++){
   B k=B(j)/2,ge,ve;string tag="grid"+to_string(j)+".";
   if(j>=2){
     int l=(j-2)*5/2,r=((j-2)*5+1)/2;
     for(int i=1;i<12;i++){
        B e=l==r?c[l][i]:sq(c[l][i]*c[r][i]);
        if(i<=9)ge=mx(e,ge);else ve=mx(e,ve);
     }
     show(tag+"gamma0",ge);show(tag+"nu0",ve);show(tag+"onset",mx(ge,ve)/2);
   }
   B first,last,cc,gg,maxg,maxnu,maxk; int count=0,runs=0,ix=0;bool prior=false;
   B dsLow,dsHigh;array<B,4> extra;
   if(j>=2&&j<=4){
     auto &d=dwarf[j-2];insist(arb_equal(d[0].a,k.a),"k alignment");
     dsLow=dsHigh=d[1];
     for(int t=2;t<=4;t++){dsLow=mn(dsLow,d[t]);dsHigh=mx(dsHigh,d[t]);}
   }
   for(auto&a:h){
      if(!lt(a[0],B("1e10")))break;
      auto ok=[&](B t){return lt(t,k)||arb_equal(t.a,k.a);};
      B g;for(int z=3;z<=7;z++)g=mx(g,a[z]);
      if(ok(a[1])&&arb_is_zero(cc.a))cc=a[0];
      if(ok(g)&&!lt(a[0],1000)&&arb_is_zero(gg.a))gg=a[0];
      bool pass=ok(g)&&ok(a[1])&&ok(a[2])&&lt(mx(ge,ve),a[0])&&!lt(a[0],1000);
      if(!lt(a[0],1000)){
         auto& row=dm.at(ix++);
         insist(arb_equal(row[0].a,a[0].a),"mass alignment");
         B sk=powi(sq(4*pi())*a[0]/(2*B("2.176434e-5")),j);
         B rg;for(int z=5;z<33;z++)rg=mx(rg,row[z]/sk);
         B nullmean=(row[2]+row[3])/sk,kmean=row[1]/sk;
         if(pass){
           maxg=mx(maxg,rg);maxnu=mx(maxnu,nullmean);maxk=mx(maxk,kmean);
           insist(lt(rg,1)&&lt(nullmean,ln(10))&&lt(kmean,3),"fold change");
         }
      }
      if(pass && j>=2 && j<=4){
        for(int z=0;z<4;z++)if(lt(z%2?dsHigh:dsLow,a[0]/(z<2?1:2))&&arb_is_zero(extra[z].a))extra[z]=a[0]/2;
      }
      if(pass){if(!prior)runs++;if(!count)first=a[0];last=a[0];count++;}prior=pass;
   }
   if(j>=2&&j<=4)for(int z=0;z<4;z++)show(tag+"dSphFirstQ"+to_string(z),extra[z]);
   show(tag+"cmbFirst",cc);show(tag+"galFirst",gg);show(tag+"count",count);show(tag+"runs",runs);
   if(count){show(tag+"maxUHEratio",maxg);show(tag+"maxIA",maxnu);show(tag+"maxKM",maxk);show(tag+"first0",first);show(tag+"last0",last);show(tag+"firstQ",first/2);show(tag+"lastQ",last/2);}
   insist((j>=2)==(count>0),"nonempty");
 }
}
void run(long p,string&out){
 prec=p;thermal();windows();mixture();
 Tab k("KM"),i("IC12"),a("AUG");exposure(k,i,a);
 for(int m:{0,22000,30000,70000,100000,200000,500000,1000000})spectra(k,i,a,m);
 out=output.str();flint_cleanup();
}
int main(){
 string a,b;thread x(run,256,ref(a)),y(run,512,ref(b));x.join();y.join();
 cout<<"BEGIN 256\n"<<a<<"BEGIN 512\n"<<b<<"PASS\n";
}
