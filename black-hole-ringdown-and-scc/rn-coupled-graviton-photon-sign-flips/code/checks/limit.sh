set -eu
date -u >&2
sed -e 's/0.27Q/0.18Q/' -e 's/,sg,80/,sg,107/' -e 's/52+2/77+2/' -e 's/-1,86/-1,118/' -e 's/R calc(/R a2,prob; R calc(/' -e 's/return ans;/a2=norm(A);prob=trans;return ans;/' -e '/ string q;int l,t,j;/,$d' checks/reciprocal.cpp >limit.cpp
cat >>limit.cpp <<'CPP'
 int p=atoi(argv[2]), l=atoi(argv[3]);
 R d=powq(10,-p);
 Mode mode(sqrtq(1-d*d),l,l);
 R direct=0,delta=0,cons=0;
 mode.calc(d,direct,delta,cons);
 cout<<p<<" "<<l<<" "<<n;
 put(mode.a2);
 put(mode.prob/powq(d,8));
 R sum=0;
 for(int k=0;k<12;k++)for(int j=0;j<n;j++)
  sum+=weights[j]*mode.calc(d*(k+(1+nodes[j])/2),direct,delta,cons)/2;
 put(sum/powq(d,9));cout<<endl;
}
CPP
g++ -std=gnu++17 -O3 limit.cpp -lquadmath -o limit
for p in 2 3 4 5; do for l in 1 2;do for n in 16 32;do echo "$n $p $l";done;done;done | xargs -P 6 -n3 ./limit | sort -n -k1,1 -k2,2 -k3,3 >out
cat out
python3 -B - <<'PY'
from decimal import Decimal as D
for p in '2345':
 for k in ('16','32'):
  rows=[r.split() for r in open('out') if r.startswith(p+' ') and r.split()[2]==k]
  assert len(rows)==2
  print('d=1e-'+p,'n',k,'Tvv/d^10 partial',sum(D(r[5]) for r in rows))
PY
date -u >&2
