#include "wave.hpp"
using namespace wave;
void run(int id){
    ifstream input("grid.txt");
    string str;
    for(int i=0;i<=id;i++)require(bool(getline(input,str)),"panel");
    int idx,lo,hi,m,h,S,H,R,end;
    istringstream row(str);
    require(bool(row>>idx>>lo>>hi>>m>>h>>S>>H>>R>>end),"grid");
    T u;u.c[0][1]=1;T v;v.c[1][0]=1;
    T q=(m+h*u)/1000000000;
    T s=(S+((H*(q*1000000000-m))/1000000)+R*v)/1000000000;
    require(q.gap()>1e-9L&&q.mid()>0&&q.norm()*end<0.7L,"cone position");
    V y=propagate(q,s,idx,end);
    auto a=cone(q,s,y[5],y[6],end);
    T f;for(int i=0;i<5;i++)f=f+y[i]*a[i];
    F lead=abs(f.c[1][0]);
    f.c[1][0]=0;
    auto margin=[&](F b){
        F n=f.e;
        for(int i=0;i<B;i++)for(auto t:f.c[i])n+=abs(t)*(i?b:1);
        return (b*lead*(1-1e-12L)-up(n))*(1-1e-12L);
    };
    int pct=5;
    while(pct<=100&&!(margin(pct*0.01L)>1e-10L))pct++;
    if(pct>100||!(margin(1)>1e-10L)){
        cerr<<"FAIL "<<id<<" "<<str<<" "<<lead<<" "<<f.e<<" "<<margin(1)<<endl;
        throw runtime_error("Rouche");
    }
    cout<<"panel "<<id<<" "<<str<<" "<<pct<<" 1"<<endl;
}
int main(int argc,char**argv){
    require(fegetround()==FE_TONEAREST,"rounding");
    bool ok=true;
    for(int j=1;j<argc;j++){
        try{run(stoi(argv[j]));}
        catch(const exception&e){cerr<<"error "<<argv[j]<<" "<<e.what()<<endl;ok=false;}
    }
    wave::tape.clear();wave::tape.shrink_to_fit();flint_cleanup_master();
    return ok?0:1;
}
