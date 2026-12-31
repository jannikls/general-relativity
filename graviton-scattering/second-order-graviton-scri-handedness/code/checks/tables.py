"""Recreate TeX data rows from enclosed predictions and independent observations."""
from pathlib import Path
import csv,sys
from decimal import Decimal as D, getcontext
getcontext().prec=60
root=Path(__file__).resolve().parents[1]
def data(file): return list(csv.DictReader((root/file).open()))
rows=data('independent/independent-cases.csv')
out=Path(sys.argv[1])
out.mkdir(exist_ok=True,parents=True)
def write(name,items):
    (out/(name+'.tex')).write_text(''.join(' & '.join('$'+item+'$' for item in row)+r' \\'+'\n' for row in items))
def fmt(x,n):
    if 0<abs(x)<D('.0001'):
        m,e=format(x,'.'+str(n-1)+'e').split('e')
        return m+r'\times 10^{'+str(int(e))+'}'
    return format(x,'.'+str(n)+'g')
def pair(z,k):
    a,b=[D(z[k+'_'+s]) for s in ['re','im']]
    return f'{a:.6f}'+(f'{b:+.6f}'+r'\ii' if abs(b)>D('5e-7') else '')
def err(i):return format(D(rows[i]['max_host_bit_abs_difference'])*10**15,'.4f')
table=[]
for k in range(0,20,2):
    z=rows[k]
    t,V,U=map(D,(z['signed_absorption_re'],z['prediction_re'],z['prediction_im']))
    table.append([format(D(z['Mw']),'.2f'),fmt(t,8),fmt(V,9),fmt(-U,9),fmt(V/t,10),err(k),err(k+1)])
write('quadrupole',table)
write('mixed',[[r'\mathrm{'+z['field']+'}',f"({z['i']},{z['j']})"+r'\to '+z['c'],format(D(z['Mw']),'.2f'),pair(z,'independent'),pair(z,'signed_absorption'),err(i)] for i,z in enumerate(rows) if 23<=i<=27])
write('octupole',[[format(D(rows[i]['Mw']),'.2f'),fmt(D(rows[i]['prediction_re']),12),err(i),err(i+1)] for i in [28,30,32]])
write('third',[[str(rows[i]['c']),format(D(rows[i]['independent_re']),'.17f'),format(D(rows[i]['independent_im']),'.17f'),err(i)] for i in range(20,23)])
