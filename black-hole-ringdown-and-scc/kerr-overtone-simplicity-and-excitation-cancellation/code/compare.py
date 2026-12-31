"""Motohashi, Zenodo 14380191. Only numerical comparisons here."""
from benchmarks import *
import zipfile, csv, io,hashlib
file=sys.argv[1]
assert hashlib.md5(Path(file).read_bytes()).hexdigest()=='4f14846fa2205f3409bf6f1e1ec3120c'
def old(s,w):return (2*I*w*(1-(1-R(s)**2).sqrt())).exp()
def rd(w,b):return 16*(4*I*w*R(2).log()).exp()*b
with zipfile.ZipFile(file) as data:
    for n in [0,5,6]:
        tab={}
        for r in csv.reader(io.TextIOWrapper(data.open(f'KerrQNMEFs-2/l2/s-2l2m2n{n}.dat')),skipinitialspace=True):
            tab[r[0]]=[C(*r[j:j+2]) for j in (1,3,7)]
        for s in (['0','.8'] if n==0 else ['.9','.999']):
            w,A,b,_=rows[s,n,1]
            t=rd(w,b)
            err=[abs(x-y) for x,y in zip(tab['0'+s.lstrip('0')+('0'*(9-len(s))) if s!='0' else '0.00000000'],[2*w,A,t])]
            print('RD',s,n,'abs errors w,A,B',*[u.str(5) for u in err])
            assert max(err[:2])<R('1e-29') and err[-1]<R('1e-11')
            if s=='.8':
                lam=A+(R(s)*w)**2-4*R(s)*w
                zbc=old(s,w)*t
                sn=(lam*(lam+2)-12*I*w-12*R(s)*w*(R(s)*w-2))/(16*(2*w)**4)*zbc
                print('ZBC Table I',f(zbc),f(sn))
                assert abs(zbc-C('-.240807','.150102'))<R('5e-7')
                assert abs(sn-C('-.0911231','.0613455'))<R('1e-7')
            if s=='.9':
                strain=t*(1-R(s)**2)**(2*I*w)/(2*w)**2
                print('Oshita Table I comparison with Kubota-Motohashi scaling, then Eq 21',f(abs(strain)),f(strain.arg()),f((strain/I).arg()))
        if n>0:
            checks=[]
            for r in list(csv.reader(open('excitation.csv')))[1:]:
                key='0.'+r[0]+'00'
                if key not in tab:continue
                k=1+3*(n-5)
                w=C(*r[k:k+2])
                b=C(*r[k+6:k+8])
                W,_,B=tab[key]
                checks.append((abs(2*w-W).upper(),abs(rd(w,b)-B).upper()))
            print(n,len(checks),'grid matches max deviations',*[max(x).str(6) for x in zip(*checks)])
            assert max(u for u,v in checks)<R('1e-13') and max(v for u,v in checks)<R('1e-10')
