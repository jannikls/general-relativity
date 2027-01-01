// A portable prefix tree for the continuous inequality.
// Leaves are checked from their cells, without choosing a subdivision heuristic.
#define main cover_driver
#include "cover.cpp"
#undef main
#include <fstream>
long certified=0, excluded=0, splits=0, deepest=0;
long width(Cell b, int i){return b[i].hi-b[i].lo;}
void visit(Cell b, long depth, istream *in){
    require(depth<=72,"depth");
    deepest=max(depth,deepest);
    char mark=0;
    int k=0;
    if(in){
        require(bool(*in>>mark),"truncated partition");
    }else{
        const int verdict=test(b);
        if(verdict>0)mark='+';
        else if(verdict<0)mark='-';
        else{
            long w=0;
            for(int j=0;j<3;j++){
                long length=width(b,j)*(j==2?4:j==0?2:1);
                if(length>w){w=length;k=j;}
            }
            mark='A'+k;
        }
        cout<<mark;
    }
    if(mark=='+' || mark=='-'){
        const int expected=mark=='+'?1:-1;
        require(test(b)==expected,"invalid leaf");
        if(expected==1)certified++;else excluded++;
        return;
    }
    require(mark>='A'&&mark<='C',"bad branch");
    k=mark-'A';require(width(b,k)>=2,"nondivisible");
    const long m=b[k].lo+width(b,k)/2;
    Cell left=b;left[k].hi=m;b[k].lo=m;
    splits++;visit(left,depth+1,in);visit(b,depth+1,in);
}
int main(int argc,char** argv){
    try{
        require(argc==2||argc==3,"partition bits [file]");
        prec=stoi(argv[1]);require(prec==256||prec==512,"precision");
        ifstream file;
        if(argc==3){file.open(argv[2]);require(file.good(),"input");}
        for(int i=0;i<16;i++){
            visit({Range{2*W+i*(W/16),2*W+(i+1)*(W/16)},Range{0,W},Range{0,W}},0,argc==3?&file:nullptr);
            if(argc==2)cout<<'\n';
        }
        if(argc==3){file>>ws;require(file.eof()&&!file.bad(),"trailing data");}
        require(certified==42196&&excluded==7256&&splits==49436&&deepest==20,"unexpected totals");
        cerr<<"PASS bits="<<prec<<" certified="<<certified<<" excluded="<<excluded
            <<" splits="<<splits<<" depth="<<deepest<<"\n";
        flint_cleanup();
        return 0;
    }catch(const exception& e){cerr<<e.what()<<"\n";return 1;}
}
