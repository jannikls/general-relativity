#pragma once
#include "kernel.hpp"
#include <mutex>
#include <flint/arb_mat.h>
using namespace std;
inline int nt;
template<class F> void parallel(int n,F task){
 atomic<int> next{0};
 auto work=[&](){for(;;){int j=next++;if(j>=n)break;task(j);}flint_cleanup();};
 vector<thread> pool;for(int j=1;j<nt;j++)pool.emplace_back(work);work();for(auto&th:pool)th.join();
}
inline A cospi(A a){A c;arb_cos_pi(c.a,a.a,prec);return c;}
constexpr int P=210,T=48,B=60;
inline A node(int j,int n){return cospi(q(2*j+1,2*n));}
inline void init(int argc,char**argv){
 check(argc>=3,"arguments");prec=atoi(argv[1]);nt=atoi(argv[2]);
 check(prec==256||prec==512,"prec");check(0<nt&&nt<=16,"threads");
 printf("FLINT %s bits %ld workers %d\n",FLINT_VERSION,prec,nt);fflush(stdout);
}
