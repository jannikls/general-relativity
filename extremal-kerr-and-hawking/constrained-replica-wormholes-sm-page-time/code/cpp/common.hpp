#pragma once
#include <grproof/v5/validated_kernel.hpp>
#include <iostream>
#include <map>
using namespace grproof;
using R = Arb;
using Z = Acb;
using grproof::v5::kernel::norm;
#define REALFUN(name) inline R name(const R &x){R y; arb_##name(y.v,x.v,precision); require(y.finite(), #name);return y;}
REALFUN(exp)
REALFUN(log)
REALFUN(asinh)
REALFUN(sinh)
REALFUN(cosh)
REALFUN(cos_pi)
REALFUN(expm1)
REALFUN(atan)
#undef REALFUN
R sq(R a){return a*a;}
R magrad(R a){R b; arb_get_rad_arb(b.v,a.v);return b;}
Z center(Z a){return Z(mid(a.re()),mid(a.im()));}
R top(R a,R b){return std::max(upper(a),upper(b));}
R bot(R a,R b){return std::min(lower(a),lower(b));}
R upmin(R a,R b){return std::min(upper(a),upper(b));}
R frac(long a,long b){return R(a)/b;}
void record(std::string key, R a, int bits = 0){
  require(a.finite(), "nonfinite record");
  if (bits && arb_rel_accuracy_bits(a.v)<bits) {
    std::cerr<<key<<" "<<a.str(50)<<" accuracy "<<arb_rel_accuracy_bits(a.v)<<"\n";
    throw std::domain_error("accuracy");
  }
  std::cout<<key<<" "<<a.canonical(72)<<"\n";
}
