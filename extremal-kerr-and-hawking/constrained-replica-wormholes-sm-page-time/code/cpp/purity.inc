    // log(1+2n) for a geometric distribution, -log(1-2n+2n^2) for Bernoulli.
    arb_poly_scalar_mul_2exp_si(u.v,n.v,1);
    if(fd){
      if(!arb_lt(arb_poly_get_coeff_ptr(n.v,0),frac(1,2).v))return false;
      arb_poly_mullow(l1.v,u.v,n.v,m,precision);
      arb_poly_sub(u.v,l1.v,u.v,precision);
    }
    arb_poly_add(u.v,one.v,u.v,precision);
    if(!arb_poly_length(u.v)||!arb_is_positive(arb_poly_get_coeff_ptr(u.v,0)))return false;
    arb_poly_log_series(s.v,u.v,m,precision);
    if(fd)arb_poly_neg(s.v,s.v);
