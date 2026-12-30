// Solver header is the part of modes.cpp before its CLI. The included
// contour routine gets the new sampling length from the staging script.
#include "solver.hpp"
static string decimal(arb_srcptr x){
    char *t=arb_get_str(x,62,0);string s(t);flint_free(t);return s;
}
static Z complex_ratio(const Z&a,const Z&b){Z w;acb_div(w.v,a.v,b.v,prec);return w;}
int main(int argc,char**argv){
    check(argc==2,"bits");flint_set_num_threads(1);
    prec=stoi(argv[1]);n=151;d=3;mode="mono";
    string val;ifstream al("alpha");getline(al,val);Z a(val,"0");
    ifstream f("mono.coeff");
    int id;string k,line;
    while(f>>id>>k&&id!=-1){getline(f,line);table.emplace_back(new Patch(id,k,f));}
    check(id==-1&&table.size()==32,"expected 32 steps");
    ofstream out("grid.txt");
    for(int j=0;j<=216;j++){
        Z s=8*root(j,432),w=eval(s);
        for(int i=1;i<=17;i++){
            w=w*(single(1)+(2*s)/(2*i-1))*(single(1)+complex_ratio(a*s,single(i+1)+(-1*a)));
        }
        check(acb_is_finite(w.v),"nonfinite");
        out<<decimal(acb_realref(w.v))<<";"<<decimal(acb_imagref(w.v))<<"\n";
        if(j%54==0){cout<<"sample "<<prec<<" "<<j<<" ";acb_printn(w.v,15,0);cout<<endl;}
    }
    out.close();
    Rect count;count.count("5","6",2);count.count("1.05","7.8",1);
    cout<<"PASS rebuilt 432 "<<prec<<endl;
}
