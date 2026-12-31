set -eu
# Same independent operator as finite_control. Subdivide the real interval to
# keep the inner series well inside its disk at smaller Q.
python3 - <<'PY'
from pathlib import Path
src=Path('finite_control.cpp').read_text()
line='State o=op.go(1+d,-d,1,126),i=op.go(1-d,d,1,126);'
new="""auto march=[&](int direction){
     F r=1-direction*d;
     F b=direction*min(0.25L*r,0.30L*d);
     State y=op.go(r,b,1,72);r+=b;
     while(fabsl(1-r)>1.e-17L){
       F gap=d-fabsl(1-r);
       F step=direction*min({0.36L*r,0.36L*gap,1.8L*gap*(d+fabsl(1-r))/(w*r*r),fabsl(1-r)});
       y=op.go(r,step,0,50,y);r+=step;
     }
     return y;
   };
   State o=march(-1),i=march(1);"""
if src.count(line)!=1:raise RuntimeError('operator changed')
src=src.replace(line,new).replace('setprecision(13)','setprecision(17)').replace('o;o<<sys','o;o<<setprecision(12)<<sys')
src=src.replace('3.L/w,target-b','3.L/w,3.8L*b*abs(2*d+b*path)/(w*norm(origin+b*path)),target-b')
src=src.replace('1.8L*gap','3.0L*gap').replace('1.e-17L','3.e-16L')
src=src.replace('Z z=alpha+F(j-k);','F z=F(j-k);').replace('Z z=alpha+F(j);','F z=F(j);')
src=src.replace('int start=singular?1:0;', 'if(singular==2)throw runtime_error("RN only"); int start=singular?1:0;')
src=src.replace('min(j,6-start)','min(j,5-start)')
Path('charge.cpp').write_text(src)
PY
c++ -std=c++17 -O3 -ffp-contract=off -pthread charge.cpp -o check
./check <<'IN' >axis.txt
rn .59756669 0 10 0 12
rn .59762669 0 10 0 12
rn .59758669 0 11 0 16
rn .59760669 0 11 0 16
rn .9384240482 0 6 0 16
rn .9384440482 0 6 0 16
rn .9878014854 0 5 0 16
rn .9878074854 0 5 0 16
rn .992 0 5 0 16
IN
cat axis.txt
python3 - <<'PY'
from decimal import Decimal as D
rows=[(D(r.split()[1]),D(r.split()[-1])) for r in open('axis.txt')]
for (q,a),(p,b) in zip(rows[::2],rows[1::2]):
    print('charge', (q+p)/2,'slope',(b-a)/(p-q))
PY
