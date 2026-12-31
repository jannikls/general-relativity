#pragma once
#include "base.hpp"
constexpr int X=208,Y=144,Zn=400,scale=32;
inline int ix(int i,int j,int k){return (i*(Y+1)+j)*(Zn+1)+k;}
inline A dy(long v,int shift=-scale){A r;arb_set_si(r.a,v);arb_mul_2exp_si(r.a,r.a,shift);return r;}
inline long bound(A a,int s=scale){
 arb_mul_2exp_si(a.a,a.a,s);a=up(a);check(arb_is_finite(a.a)&&arf_cmpabs_2exp_si(arb_midref(a.a),62)<0,"fixed range");
 return arf_get_si(arb_midref(a.a),ARF_RND_CEIL);
}
inline A gridP(int i){return 4-4*cospi(q(i,X));}
inline A gridT(int j){return -q(3,2)*cospi(q(j,Y));}
inline A gridB(int k){return 4-10*cospi(q(k,Zn));}
inline string gridName(){return "grid"+to_string(prec);}
