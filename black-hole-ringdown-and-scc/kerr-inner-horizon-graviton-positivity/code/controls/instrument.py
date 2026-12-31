"""Instrument a disposable remote build. No edit to the package."""
from pathlib import Path
src=Path('src/fine.cpp').read_text()
assert src.count('energy(')==3
src=src.replace('energy(','recheck(')
def edit(a,b):
    global src
    assert src.count(a)==1,a
    src=src.replace(a,b)
edit('B eLow(', '#include "reverse.hpp"\nB eLow(')
edit('int a=row[0]', 'calls=backward=tighter=slopes=cuts=thermal=nslab=0; int a=row[0]')
edit('H=small(H,1+large(0,top+dec+4*end*(Cmax-Cmin))*sqr(u));','''B test=1+large(0,top+dec+4*end*(Cmax-Cmin))*sqr(u);
    ++backward; tighter+=(test<H);
    require((end+m)*(1-Cmin)>4 && Cmax>Cmin);
    H=small(H,test);''')
edit('B tau=y/w', '''B arg=T*m;
  B thermal2=arg*(1+coth(PI()*arg));
  require(thermal2<1/PI()+2*arg);
  require(has0(fac*2*(1-exp(-2*m*X))*16*sqr(PI()) - (y1-y0)*thermal2*m*m*(1+sqr(z1))));
  ++thermal;
  B tau=y/w''')
edit('B h=small(B(14)', 'require(z<next && !(H<next));++nslab; B h=small(B(14)')
edit('if(delta>0)g=small(g,delta/(X*sqrt(slope)));', '''require(delta>0); ++slopes;
      B direct=sqr(X)*(1-squareC*(1-sqr(X)))-4*X*(1+Cmax)/m;
      B alt=(next-1+4*sqr(u)*(1+Cmax)/(1-Cmax))/sqrt(direct);
      B local=delta/(X*sqrt(slope));
      require(direct>0 && has0(local-alt));
      cuts+=(local<G);
      g=small(g,local);'''.replace('squareC','sqr(Cmax)'))
# upper() rounds the analytic numerator to a point. Use the same upward
# endpoint in the independent factored denominator comparison.
src=src.replace('B alt=(next-1+4*sqr(u)*(1+Cmax)/(1-Cmax))/sqrt(direct);','B alt=delta/sqrt(direct);')
edit('out<<upper(loss)', 'out<<calls<<" "<<backward<<" "<<tighter<<" "<<slopes<<" "<<cuts<<" "<<thermal<<" "<<nslab<<" | ";out<<upper(loss)')
Path('controls/fresh.cpp').write_text(src)
