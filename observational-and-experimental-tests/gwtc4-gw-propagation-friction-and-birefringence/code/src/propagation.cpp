// Arithmetic on frozen decimals. No double inputs, midpoint used only to propose sort order.
#include <flint/arb.h>
#include <flint/flint.h>
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
static slong P;
static string mutation;
static long checks=0,outputs=0;
void require(bool ok,const string& name){
    ++checks; if(!ok) throw runtime_error(name);
}
struct B {
    arb_t x;
    B(){arb_init(x);}
    B(long a):B(){arb_set_si(x,a);}
    explicit B(string a):B(){require(!arb_set_str(x,a.c_str(),P)&&arb_is_finite(x),"decimal");}
    B(const B& a):B(){arb_set(x,a.x);}
    B(B&& a) noexcept:B(){arb_swap(x,a.x);}
    B& operator=(B a){arb_swap(x,a.x);return *this;}
    ~B(){arb_clear(x);}
};
#define BIN(OP,F) B operator OP(const B& a,const B& b){B c; F(c.x,a.x,b.x,P);return c;}
BIN(+,arb_add) BIN(-,arb_sub) BIN(*,arb_mul) BIN(/,arb_div)
bool operator<(const B& a,const B& b){return arb_lt(a.x,b.x);}
bool match(const B& a,const B& b){return arb_overlaps(a.x,b.x);}
B mag(const B& a){B b;arb_abs(b.x,a.x);return b;}
B ex(const B& a){B b;arb_exp(b.x,a.x,P);return b;}
B ln(const B& a){B b;arb_log(b.x,a.x,P);return b;}
B root(const B& a,unsigned k=2){B b;arb_root_ui(b.x,a.x,k,P);return b;}
B power(const B& a,unsigned k){B b;arb_pow_ui(b.x,a.x,k,P);return b;}
string display(const B& a){
    char *t=arb_get_str(a.x,32,0); string s(t);flint_free(t);return s;
}
void emit(const string& label,const B& a){
    require(arb_is_finite(a.x)&&arb_rel_accuracy_bits(a.x)>=P-42,"accuracy "+label);
    cout<<label<<","<<display(a)<<"\n";++outputs;
}
vector<vector<string>> readcsv(const string& file){
    ifstream f(file);string line;require(bool(getline(f,line)),"csv "+file);
    vector<vector<string>> rows;
    while(getline(f,line)){
        stringstream in(line);string v;rows.emplace_back();
        while(getline(in,v,','))rows.back().push_back(v);
    }
    return rows;
}
const array<string,3> SN={"Pantheon+","DESY5","Union3"};
const array<long,3> cut={144,170,192};
const array<string,5> redshift={"0.01","0.1","0.5","1","1.5"};
B threshold(int i){return B(cut.at(i))/10000;}
B xi_ratio(B b,B n,B x){return 1+(b-1)*(1-ex(0-n*x));}
B cmfactor(B x){B m("0.3065");return (0-ln(m+(1-m)*ex(0-3*x)))/(6*(1-m));}
void theory(){
    B bright=B("43.8")/B("40.7");
    emit("GW170817.central",bright);
    require(1<bright && bright<B("1.08"),"bright");
    // Coordinate edges of a descriptive error box, not probability content.
    B em=root(power(B("1.4"),2)+power(B("1.9"),2));
    B lower=B("36.9")/(B("40.7")+em),upper=B("46.7")/(B("40.7")-em);
    emit("GW170817.box_low",lower);emit("GW170817.box_high",upper);
    for(int i=0;i<3;i++){
        B a=threshold(i),A=B("1.01")*a,n("1.91");
        require(a<A,"strict");
        string k=SN[i]+".";
        emit(k+"XiGap_1.91",a/(2*n));
        emit(k+"XiGap_2.5",a/5);
        // Additional choice F(0)=1 and Sigma=1/F for the extended lensing premise.
        B s=B(array<long,3>{245,266,285}.at(i))/100000;
        B floor=root(1+s)-1;
        require(B("0.0012")<floor&&floor<B("0.0015")&&floor<1-root(1-s),"lensing");
        emit(k+"lens_floor",floor);
        emit(k+"prior_Xi",a*ln(100)/(B("9.565")*B("9.9")));
        emit(k+"prior_cm",2*a/B("12.95"));
        // z=1.5 minimum signal within Xi family with 0.1 <= n <= 10
        emit(k+"XiGap_n10",a/20);
        emit(k+"XiDist_n10",a/20*(1-1/power(B("2.5"),10)));
        for(long sign:{-1L,1L}){
            B r=sign*A,b=1+r/((mutation=="half"?1:2)*n);
            require(match(2*n*(b-1),r),"half");
            require(B("0.9")<b && b<B("1.9"),"historic");
            string q=k+(sign==1?"plus.":"minus.");
            emit(q+"Xi",b);
            for(auto& z:redshift){
                B x=ln(1+B(z)),u=ex(r*x/2),v=xi_ratio(b,n,x),w=ex(r*cmfactor(x));
                require(match(u,root(1/ex(0-r*x))),"conformal");
                require(0<sign*(u-1)&&0<sign*(v-1)&&0<sign*(w-1),"sign");
                require(mag(v-1)<mag(u-1)&&mag(w-1)<mag(u-1),"shape");
                require(mag(u-1)<B("0.009"),"size");
                if(z=="0.01") require(lower<u&&u<upper&&mag(u-1)<B("0.0001"),"local");
                emit(q+"constant."+z,u);emit(q+"XiRatio."+z,v);emit(q+"cmRatio."+z,w);
            }
        }
        struct Forecast {string name,index,width;};
        for(auto f:vector<Forecast>{{"O5spec","2.7","0.075"},{"O5photo","2.7","0.41"},
                {"ETspectral","1.91","0.18"},{"ETplusCE","1.91","0.06"},
                {"ETbright","2.5","0.008"},{"LISAreal","2.5","0.023"},{"LISAopt","2.5","0.011"}}){
            B d=A/(2*B(f.index)),s=B(f.width);
            B sn=mutation=="forecast"?d*s:d/s;
            require(match(sn*s,d)&&sn<B("0.49"),"forecast");
            emit(k+f.name+".proxy",sn);
        }
        // Controlled toy budgets. Exact Gaussian known-z SNR for a fractional shift.
        struct Toy {string name,z;long N;string sigma;};
        for(auto f:vector<Toy>{{"O5","0.1",10,"0.1"},{"ET","1",1000,"0.05"},
                {"CE","1.5",1000,"0.05"},{"LISA","1.5",30,"0.03"}}){
            B d=xi_ratio(1+A/(2*n),n,ln(1+B(f.z)))-1,s(f.sigma);
            B sn=root(f.N)*d/s;
            require(match(sn*sn,f.N*power(d/s,2))&&0<sn,"stack");
            emit(k+f.name+".toy",sn);
            emit(k+f.name+".N3_cont",power(3*s/d,2));
        }
    }
}
void scale(const string& prefix,const string& alpha,B A){
    // k=2|alpha-2|, no numeric rounding of the exponent
    static const map<string,int> ks={{"-3",-10},{"-2",-8},{"-1",-6},{"0",-4},{"0.5",-3},
        {"1",-2},{"1.5",-1},{"2.5",1},{"3",2},{"3.5",3},{"4",4}};
    int k=ks.at(alpha);
    require(0<A,"positive");
    B E=root(k>0?1/(A*A):A*A,static_cast<unsigned>(abs(k)));
    if(mutation=="power")E=1/E;
    require(match(power(E,static_cast<unsigned>(abs(k))),k>0?1/(A*A):A*A),"power");
    B ev=mutation=="units"?E*B("1e9"):E;
    B planck=ev/B("1.22e28");
    require(match(planck*B("1.22e19")*B("1e9"),E),"units");
    emit(prefix+".Aabs",A);emit(prefix+".eV",ev);emit(prefix+".Planck",planck);
    if(k==2 || k==4){
        require(planck<B("1e-18"),"subPlanck endpoint");
        if(prefix.rfind("G4.",0)==0){
            bool sup=prefix.find("positive")!=string::npos;
            B photon=k==2?(sup?B("1e20"):B("1.1e20")):(sup?B("7e11"):B("7.2e11"));
            B g=ev/B("1e9"),factor=photon/g;
            require(B("1e19")<factor&&match(factor*g,photon),"photon");
            emit(prefix+".LHAASO_GeV",photon);emit(prefix+".photon_to_GW",factor);
        }
    }
}
void dispersion(){
    auto orig=readcsv("original3.csv"),updated=readcsv("updated.csv");
    require(orig.size()==9&&updated.size()==22,"rows");
    for(auto& r:orig){
        B m(r.at(3)+"e"+r.at(1));
        if(r[0]=="mg"){require(match(m,B("2.42e-23")),"mass3");emit("legacy.mg",m);continue;}
        scale("legacy."+r[0]+".negative",r[0],B(r[2]+"e"+r[1]));
        scale("legacy."+r[0]+".positive",r[0],m);
    }
    for(auto& r:updated){
        string key="G"+r.at(0)+"."+r.at(1);
        B h(r.at(4)+"e"+r.at(2));
        if(r[1]=="mg"){
            B ref=r[0]=="3"?B("2.23e-23"):B("1.92e-23");
            if(mutation=="mass")h=10*h;
            require(match(h,ref),"mass");
            emit(key,h);emit(key+".square",h*h); continue;
        }
        B l(r.at(3)+"e"+r.at(2));
        require(l<h,"order");
        if(l<0&&0<h){
            scale(key+".negative",r[1],0-l);scale(key+".positive",r[1],h);
        } else scale(key+".envelope",r[1],mag(l)<mag(h)?mag(h):mag(l));
    }
    auto folded=readcsv("folded.csv");
    require(folded.size()==20,"folded rows");
    for(auto& row:folded){
        scale("fold"+row[0]+"."+row[1],row.at(1),B(row.at(3)+"e"+row.at(2)));
    }
    emit("mg.improvement",B("2.23")/B("1.92"));
    B km("0.04"),right=ex(km),left=ex(0-km);
    if(mutation=="chiral")left=right;
    require(match(left*right,1)&&right<B("1.041")&&B("0.96")<left,"chiral");
    emit("chiral.low",left);emit("chiral.high",right);emit("chiral.relative",right/left);
    B wang("0.09"),wa("1e-22"),ng("6.8e-21");
    require(wa<ng&&ng<wang,"PV");emit("PV.Wang.GeV",wang);emit("PV.WangAmp.GeV",wa);
    emit("PV.Ng.GeV",ng);emit("PV.Ng_over_WangAmp",ng/wa);
    B low=(B("4.07")-B("10.4"))*B("1e-17"),high=(B("4.07")+B("10.2"))*B("1e-17");
    require(low<0 && 0<high,"zeta");emit("PV.zeta_low_m",low);emit("PV.zeta_high_m",high);
    auto table=readcsv("ssb.csv");require(table.size()==16,"SSB");
    for(auto &r:table){
        B b(r.at(1)),est(r.at(2));
        require(mag(b-est)<B("0.005") && B("0.80")<b && b<B("1.53"),"SSB interval");
        emit("SSB."+r[0]+".m",b*B("1e-14"));
    }
}
struct Draw { B a,n,alpha; int pipeline; };
void empirical(){
    map<string,vector<Draw>> draws;
    ifstream input("draws.txt");string group,name,first,second;
    while(input>>group>>name>>first>>second){
        B a(first),n(second);
        require(name=="icarogw"||name=="gwcosmo","name");
        if(group!="cm") require(0<n&&0<a,"domain");
        B al=group=="cm"?mag(a):mag((mutation=="run"?1:2)*n*(a-1));
        draws[group].push_back({a,n,al,int(name=="gwcosmo")});
    }
    auto inv=readcsv("inventory.csv"),sirens=readcsv("sirens.csv");
    require(draws.size()==4&&inv.size()==8&&sirens.size()==32,"input");
    ifstream bright("bright.txt");
    vector<B> axis,density,areas;
    while(bright>>first>>second){
        axis.emplace_back(first); density.emplace_back(second);
        auto j=axis.size()-1;
        if(!j) areas.emplace_back(0L);
        else areas.emplace_back(areas[j-1]+(axis[j]-axis[j-1])*(density[j]+density[j-1])/2);
    }
    require(areas.size()==1000,"bright size");
    size_t rindex=2;
    for(int q:{500,1585,5000,8415,9500}){
        B target=areas.back()*q/10000;
        size_t j=1;
        while(areas.at(j)<target)j++;
        require(areas[j-1]<target&&target<areas[j],"bright bracket");
        B x=axis[j-1]+(axis[j]-axis[j-1])*(target-areas[j-1])/(areas[j]-areas[j-1]);
        require(mag(x-B(sirens.back().at(rindex++)))<B("1e-10"),"bright grid");
        emit("GW170817.H0."+to_string(q),x);
    }
    for(auto& [key,v]:draws){
        long counts[2][4]={};
        for(auto &d:v){
            long *c=counts[d.pipeline];++c[0];
            for(int i=0;i<3;i++){
                B t=threshold(i);
                require(t<d.alpha||d.alpha<t,"cut tie");
                c[i+1]+=int(d.alpha<t);
            }
        }
        for(int p=0;p<2;p++){
            auto row=find_if(inv.begin(),inv.end(),[&](const auto& r){return r[0]==key&&r[1]==(p?"gwcosmo":"icarogw");});
            require(row!=inv.end(),"inventory");
            for(int j=0;j<4;j++)require(counts[p][j]==stol(row->at(j+2)),"run");
        }
        for(int i=0;i<3;i++){
            B portion=(B(counts[0][i+1])/counts[0][0]+B(counts[1][i+1])/counts[1][0])/2;
            require(0<portion&&portion<B("0.011"),"portion");emit(key+".below."+SN[i],portion);
        }
        for(auto& r:sirens){
            if(r[0]!=key)continue;
            string q=r[1];
            vector<pair<B,long>> y;
            bool ratioQ=q[0]=='R';
            B x,cf;
            if(ratioQ){x=ln(1+B(q.substr(1)));cf=cmfactor(x);}
            for(auto& d:v){
                B value=ratioQ?(key=="cm"?ex(d.a*cf):xi_ratio(d.a,d.n,x)):
                    q=="abs_alpha0"?d.alpha:q=="n"?d.n:d.a;
                y.emplace_back(value,counts[1-d.pipeline][0]);
            }
            sort(y.begin(),y.end(),[](const auto& a,const auto& b){
                return arf_cmp(arb_midref(a.first.x),arb_midref(b.first.x))<0;
            });
            for(size_t j=1;j<y.size();++j)require(y[j-1].first<y[j].first,"strict sorting");
            long total=2*counts[0][0]*counts[1][0],weight=0;
            size_t j=0,c=0;
            for(int quant:{500,1585,5000,8415,9500}){
                long goal=total*quant;
                while(weight*10000<goal)weight+=y.at(j++).second;
                B a=y.at(j-1).first;
                require(mag(a-B(r.at(2+c)))<B("1e-12"),"quantile");
                emit(key+"."+q+"."+to_string(quant),a);
                ++c;
                if((quant==500||quant==9500)&&(ratioQ||q=="Xi0"||q=="cM")){
                    for(long sign:{-1L,1L}){
                        B run=sign*B("1.01")*threshold(2),b=1+run/B("3.82");
                        B pred=ratioQ?(key=="cm"?ex(run*cf):xi_ratio(b,B("1.91"),x)):(q=="cM"?run:b);
                        require(quant==500?a<pred:pred<a,"containment");
                    }
                }
            }
        }
    }
}
int main(int argc,char** argv){
    try{
        P=argc>1?stol(argv[1]):0;require(P==256||P==512,"precision");
        mutation=argc>2?argv[2]:"";
        cout<<"quantity,ball\n";
        theory();dispersion();empirical();
        require(mutation.empty(),"unknown mutation");
        cerr<<"PASS bits="<<P<<" checks="<<checks<<" outputs="<<outputs<<"\n";
        flint_cleanup();return 0;
    } catch(const exception& e){cerr<<"REJECT "<<e.what()<<"\n";flint_cleanup();return 2;}
}
