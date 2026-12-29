#include "variation.hpp"
#include "outer.hpp"
#include "strip.hpp"
void emit(const char* label,A a,int n){
    Inner::test(10*rad(a)*power(A(10),n),1,label);
    std::cout<<label<<" "<<a.canonical(n)<<"\n";
}
void run(std::string arg){
    if(arg=="cubic"||arg=="well"){
        Precision p(340);int m=arg=="cubic"?3:2;
        Inner v(m,m==2?1080:360);
        A r=v.compute();emit(m==2?"finite2":"finite3",r,31);
    }else if(arg=="outer"){
        Precision p(410);
        A z=shooting();auto [c,j]=exterior(z);
        emit("Z0",z,31);emit("Zfinite",c,28);emit("action",j,28);
    }else{
        int i=std::stoi(arg);
        require(i>=0&&i<16,"strip shard");
        ordered_map(i==0?9:8,[&](size_t k){
            int col=i+16*int(k);
            try{strip(col);}catch(const std::exception& e){throw std::domain_error(std::to_string(col)+" "+e.what());}
            return col;
        });
        std::cout<<"strip "<<i<<" step=16 through=128 q<60 derivative<8000\n";
    }
}
int main(int argc,char** argv){
    try{
        require(argc==2,"job");run(argv[1]);flint_cleanup_master();return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
