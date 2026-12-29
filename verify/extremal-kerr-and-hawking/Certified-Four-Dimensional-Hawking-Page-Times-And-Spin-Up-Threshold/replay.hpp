// Lightweight serial replay of the decimal enclosures. Geometry adapted from R1.
#include <map>
#include <set>
#include <tuple>
static A readbox(std::istream& s){
    std::string u;s>>u;
    auto i=u.find(','),j=u.find("]e-");
    require(u.size()>6 && u[0]=='[' && i<j && j!=std::string::npos,"interval syntax");
    A x(u.substr(1,i-1)),y(u.substr(i+1,j-i-1));
    int n=std::stoi(u.substr(j+3));
    require(!(x>y) && n>=0 && n<=100,"box order or scale");
    return hull(x,y)/power(10,n);
}
struct Extremum {A slope, curvature, V;};
static Extremum extremum(A p,A u,A cweight,A v) {
    A q=2-p,d=p-q,k=d/(4*p),delta=u*u,r=p+delta, a2=p*q;
    A U=r*r+a2,D=delta*(d+delta),D1=d+2*delta;
    A z=a2*D/(U*U);
    require(abs(z)<A("1e-10") && p>1,"area expansion");
    A z1=a2*(D1-4*r*D/U)/(U*U);
    A z2=a2*(2-8*r*D1/U-4*D/U+24*r*r*D/(U*U))/(U*U);
    A F=1,F1=0,F2=0,c=1;
    for(int j=1;j<=12;++j) {
        c=c*(2*j-3)/(2*j+1);
        F=F+c*power(z,j);
        F1=F1+j*c*power(z,j-1);
        if(j>=2) F2=F2+j*(j-1)*c*power(z,j-2);
    }
    F=inflate(F,A("1e-106")); F1=inflate(F1,A("1e-106")); F2=inflate(F2,A("1e-106"));
    A H1=2*r*F+U*F1*z1;
    A H2=2*F+4*r*F1*z1+U*(F2*z1*z1+F1*z2);
    A V=expa(k*(r-10)-q/(2*p)*loga((d+delta)/(10-q)))/sqrt(10-p);
    A V1=V*u*(2*k-q/(p*(d+delta)));
    A H=2*k*U/(d+delta), Hprime=H*u*(4*r/U-2/(d+delta));
    A t=2-2*k*(2*p+delta),W=t/(d+delta)-2*r/U;
    A W1=2*u*((-2*k-t/(d+delta))/(d+delta)-2/U+4*r*r/(U*U));
    A h=1-u*V, b=2000000*pi();
    require(h>0,"cutoff");
    A bulk=u*W-2*V*H/h;
    A bulk1=W+u*W1-2*(V1*H+V*Hprime)/h-2*V*H*(V+u*V1)/(h*h);
    return {b*v*H1+bulk/6,b*(H1+2*delta*H2)+cweight*bulk1/6,V};
}
static void islands(std::istream& in){
    A limit=A("1e-6"),bottom=A("1e-11"),range=hull(A(0),A(9));
    for(int i=0;i<128;++i){
        A p=hull(1+A(14)/1000+A(986*i)/128000,
                 1+A(14)/1000+A(986*(i+1))/128000);
        A k=(p-1)/(2*p);
        auto box=extremum(p,hull(0,9*limit),range,hull(0,limit));
        require(extremum(p,range*bottom,range,bottom).slope<0 &&
                extremum(p,range*limit,range,limit).slope>0 && box.curvature>0,"weighted bracket");
        require((1+k*k)/(p*k)<155 && k>A("0.0068") && box.V>A("0.01") && box.V<10,"delay constants");
    }
    require(loga(9*limit*10/(bottom*expa(-155)*A("0.01")))/A("0.0068")<27000,"delay difference");
    std::cout<<"QES boxes=128 weights=(0,9] max_delay_change=27000\n";
    for(int s:{0,2500,5000,7500,9000,9900,9990,9999}){
        A a=A(s)/10000,p=1+sqrt(1-a*a),k=(p-1)/(2*p),Ceff=0,base=0,delay0=0;
        for(int l=0;l<=2;l++){
            for(int m=-l;m<=l;m++){
                std::string op;int x,i,j;in>>op>>x>>i>>j;
                require(op=="kk" && s==x && l==i && j==m,"KK labels");
                A w=readbox(in),lambda=readbox(in),V=readbox(in),gamma=readbox(in);
                require(w>0 && gamma>0 && gamma<1 && lambda>A("-1e-20") && V>0,"KK row");
                Ceff=Ceff+gamma;
            }
            A lo=bottom,hi=limit;
            for(int it=0;it<110;it++){
                A v=mid((lo+hi)/2),slope=extremum(p,Ceff*v,Ceff,v).slope;
                if(slope<0)lo=v;
                else if(slope>0)hi=v;
                else break;
            }
            A v=hull(lo,hi),u=Ceff*v,delta=u*u,delay=-loga(u*extremum(p,u,Ceff,v).V)/k;
            require(hi-lo<limit*A("1e-12"),"wide QES");
            if(!l){base=delta;delay0=delay;}
            else require(delta>base && delay<delay0,"QES shift");
            std::cout<<"island "<<s<<" "<<l<<" "<<interval(Ceff,18)<<" "<<interval(delta,42)
                     <<" "<<interval(delay,14)<<" "<<interval(delta/base,14)<<" "<<interval(delay-delay0,14)<<"\n";
        }
    }
}
struct Totals {
    A f,h,g;
    Totals operator+(const Totals &b)const{return {f+b.f,h+b.h,g+b.g};}
    Totals times(int n)const{return {n*f,n*h,n*g};}
};
static Totals triple(std::istream& in){return {readbox(in),readbox(in),readbox(in)};}
static A width(A x){return upper(x)-lower(x);}
static void display(std::string name,Totals x){
    A R=x.h/(8*pi()*x.f),r=R/(1+R),P=1-r*sqrt(r);
    require(width(R)<A("1e-15") && width(P)<A("1e-16"),"precision");
    std::cout<<name<<" "<<interval(x.f,25)<<" "<<interval(x.h,24)<<" "<<interval(R,21)<<" "<<interval(P,21)
             <<" "<<interval(x.g,16)<<" "<<interval(x.g/x.f,11)<<"\n";
}
static void rates(std::istream& in){
    std::map<int,Totals> band,rest,full,high;
    std::map<std::pair<int,int>,int> end;
    std::set<std::tuple<int,int,int>> jobs;
    int count=0,gl=0;
    for(int it=0;it<706;++it){
        std::string kind;int j,b,n=0;in>>kind>>j>>b;
        require(in && (j==0 || j==1 || j==2 || j==4) && j<=b && b<=63 && (b-j)%2==0,"spin");
        if(kind=="integral"){
            int leaves;in>>n>>leaves;require(n>=1 && n<=58 && b<24 && leaves>0,"panel");
            gl+=40*leaves;
            Totals z=triple(in);require(z.f>0 && z.h>0 || (lower(z.f)>A("-1e-36") && lower(z.h)>A("-1e-36")),"panel sign");
            if(j==0 && n>=41){
                require(b>=2 && b<=16,"high labels");
                high[b]=high[b]+z;
            }else band[j]=band[j]+z;
        }else{
            if(kind=="ir" && b<24)in>>end[{j,b}];
            else require(kind=="shell" && b>=24,"shell");
            rest[j]=rest[j]+triple(in);
        }
        require(jobs.emplace(j,b,n).second,"duplicate");
    }
    auto take=[&](int j,int b,int n){require(jobs.erase({j,b,n})==1,"missing");};
    for(int j:{0,1,2,4})for(int b=j;b<64;b+=2){
        take(j,b,0);
        if(b<24){
            int n=end.at({j,b});
            require(n>0 && n<=58,"IR labels");
            for(int i=1;i<=n;++i){take(j,b,i);++count;}
        }
    }
    Totals highsum;
    for(int m=1;m<=8;m++){
        A a=A(999)/1000,p=1+sqrt(1-a*a),sync=m*a/(2*p);
        for(int i=41;i<=43;i++)take(0,2*m,i);
        for(int i=44;;i++){
            take(0,2*m,i);
            if(powi(2,i-44)/100>sync*13/20)break;
        }
        highsum=highsum+high[2*m];
        std::cout<<"partial "<<m<<" "<<interval(high[2*m].f,22)<<" "<<interval(highsum.f,22)<<" "<<interval(highsum.g,22)<<"\n";
        if(m==5)require(highsum.f>A("0.000286"),"high five");
    }
    require(jobs.empty() && count==492 && highsum.f>A("0.000314"),"coverage");
    std::cout<<"Schwarzschild panels="<<count<<" Gauss_nodes_all="<<gl<<"\n";
    Totals common;
    for(auto label:{"angular","uv","scalarKerr"}){
        std::string tag;in>>tag;require(tag==label,"tail label");
        Totals z=triple(in);if(tag!="scalarKerr")common=common+z;
    }
    for(int j:{0,1,2,4}){
        Totals z=rest[j]+common;
        std::cout<<"tail "<<j<<" "<<interval(z.f,26)<<" "<<interval(z.h,26)<<" "<<interval(z.g,20)<<"\n";
        full[j]=band[j]+Totals{hull(0,upper(z.f)),hull(0,upper(z.h)),inflate(A(0),upper(z.g))};
        display("species"+std::to_string(j),full[j]);
    }
    Totals pg=full[2]+full[4],light=pg+full[1].times(3),scalar=full[0];
    display("photon_graviton",pg);display("light",light);
    A DL=light.g-2*light.f,Ds=scalar.g-2*scalar.f,N=-DL/Ds;
    require(Ds<0 && N>31 && N<32 && DL+31*Ds>0 && DL+32*Ds<0,"linear balance");
    std::cout<<"balance "<<interval(N,11)<<" "<<interval(DL+31*Ds,16)<<" "<<interval(DL+32*Ds,16)<<"\n";
}
int main(){
    try{
        Precision bits(256);
        rates(std::cin);islands(std::cin);
        std::string junk;require(!(std::cin>>junk) && std::cin.eof(),"extra record");
        flint_cleanup();return 0;
    } catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}
}
