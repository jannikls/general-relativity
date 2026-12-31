// Second isolation method. Decimal search in lambda with directed ball signs.
#include <flint/arb.h>
#include <flint/flint.h>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>
#include <stdexcept>
using namespace std;
int main(){
    flint_set_num_threads(1);
    string key;
    int size, count=0;
    while(cin>>key>>size){
        vector<long> a(size);
        for(auto& k:a) if(!(cin>>k))return 1;
        for(int prec: {256,512}){
            arb_t x,y,v;
            arb_init(x);arb_init(y);arb_init(v);
            auto test=[&](string d){
                if(arb_set_str(x,d.c_str(),prec))throw runtime_error(d);
                arb_mul(x,x,x,prec);
                arb_one(y);arb_sub(y,y,x,prec);arb_div(y,x,y,prec);
                arb_zero(v);
                for(auto it=a.rbegin();it!=a.rend();it++){
                    arb_mul(v,v,y,prec);arb_add_si(v,v,*it,prec);
                }
                if(arb_is_positive(v))return 1;
                if(arb_is_negative(v))return -1;
                throw runtime_error("undecided: "+d);
            };
            string z="0.",upper;
            for(int i=1;i<=(prec==256?66:100);++i){
                int j=9;
                while(j>=0&&test(z+to_string(j))>0)--j;
                if(j<0)return 2;
                if(j<9)upper=z+to_string(j+1);
                z+=to_string(j);
                if(upper.empty()||test(upper)!=1||test(z)!=-1)return 3;
                if(i==55||i==66||i==100)cout<<prec<<" "<<key<<" "<<i<<" "<<z<<" "<<upper<<" signs - +\n";
            }
            arb_clear(x);arb_clear(y);arb_clear(v);
        }
        ++count;
    }
    flint_cleanup();
    return count!=4;
}
