inline long down14(A v){
 A y=low(v*pow(A(10),14));check(arb_is_finite(y.a)&&arf_cmpabs_2exp_si(arb_midref(y.a),62)<0,"out range");
 return arf_get_si(arb_midref(y.a),ARF_RND_FLOOR);
}
