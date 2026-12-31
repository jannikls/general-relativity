#pragma once
#include "grid.hpp"
constexpr int AC=800,AR=500,MV=200;
struct Level{long lo,hi,L[2*MV],U[2*MV];};
#ifndef RC
#define RC 5
#endif
constexpr int MR=RC;                       // ranks in the central family
constexpr int RR=JJ==1?1:2;                // ranks in the far-well family
inline int ranks(int i){return i<AC?MR:RR;}
struct Record{Level lev[MR];long next;};
#ifdef FINITE
inline string angularName(){return "finite"+to_string(prec);}
#else
inline string angularName(){return "angular"+to_string(prec);}
#endif
inline A acell(int i){return i<AC?hull(q(i-700,100),q(i-699,100)):hull(q(i-AC,AR),q(i-AC+1,AR));}
inline A pot(A v,A a,bool r){return r?sq(v*(a*v-2))+2*JJ*(a*v-1):sq(sq(v)-a)+2*JJ*v;}
