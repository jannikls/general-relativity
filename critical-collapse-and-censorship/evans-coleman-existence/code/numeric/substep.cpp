#include "solver.hpp"
static void printarb(ofstream&f,arb_srcptr x){
    auto s=arb_get_str(x,87,0);f<<s;flint_free(s);
}
int main(int argc,char**argv){
    check(argc==3,"bits");flint_set_num_threads(1);
    prec=stoi(argv[1]);d=3;mode="mono";
    int id,k;string kind,scale;
    ifstream input("local.in");input>>n>>id>>kind>>k;getline(input,scale);
    tileK=Real(scale.substr(1));
    check(arb_is_positive(tileK.v),"K");
    Patch t(id,kind,input);
    int part=stoi(argv[2]); ofstream out("local"+to_string(part));
    for(int j=k*part/2;j<k*(part+1)/2;j++){
        Z s=Z("4.5","662.12")+Z("10.73","0")*root(j,k);
        Block cols(3,Column(3)),left,center,right;Column sound;
        for(int i=0;i<3;i++)cols[i][i]=single(1);
        t.apply(s,cols,center,left,right,sound);
        for(int row=0;row<3;row++)for(int col=0;col<(int)cols.size();col++){
            auto&z=cols[col][row];check(acb_is_finite(z.v),"sample");
            if(row||col)out<<"|";
            printarb(out,acb_realref(z.v));out<<";";printarb(out,acb_imagref(z.v));
        }
        out<<"\n";
    }
}
