from analyze import parse,C,A
import sys
from math import log,isfinite,isclose
if len(sys.argv)<2: raise SystemExit("extension trace required")
base=parse('base3.txt')
for fn in ['fine-march.log','base-march.log','fine-probes.log']:
    print(fn)
    seen=[]
    with open(fn) as f:
        for line in f:
            if line.startswith('# N') or line.startswith('# BDF'):
                print(line.strip())
            if not line[0].isdigit():continue
            u=list(map(float,line.split())); t=u[0]
            if not all(map(isfinite,u)): raise ValueError("nonfinite control")
            seen.append(t)
            m=(len(u)-3)//2
            if 'march' in fn:
                r,s=u[-2:]
                if len(u)!=5 or not (isclose(r,u[1]*(t/2)**5/A,rel_tol=1e-14)
                                    and isclose(s,u[2]*t**4/(8*A),rel_tol=1e-14)):
                    raise ValueError("inconsistent march reduction")
            else:r=u[1]*(t/2)**5/A;s=u[m+1]*t**4/(8*A)
            if t in base:print(int(t),'field delta %.7g primitive delta %.7g'%(r-base[t]['R'],s-base[t]['S']))
    expected=list(range(100,2001,100))*2 if 'march' in fn else [200,400,800,1600,3200,800,1600,3200,6400,12800,25600,51200]
    if seen!=expected: raise ValueError("missing or reordered controls")
for ext in sys.argv[1:]:
    a=parse(ext)
    if list(a)!=[102400,204800]: raise ValueError("extension cuts")
    if not (abs(a[204800]['band']-0.999090)<5e-7 and
            abs(log(a[204800]['Q']/a[102400]['Q'],2)+6.998824)<5e-7):
        raise ValueError("published extension digits")
    print(ext,'extension from v=102400')
    data={**base,**a}
    print('v field primitive octave partial extended-window p_band')
    for t,x in data.items():
        w=sum(u['Q'] for k,u in data.items() if k>=t)
        slope=log(data[2*t]['Q']/x['Q'],2) if 2*t in data else float('nan')
        print(int(t),*(f'{z:.11g}' for z in [x['R'],x['S'],x['band'],w*t**7/C,w*t**7/(C*(1-(t/409600)**7)),slope]))
    print('final Kdiff',a[204800]['e'])
    for k in ['R','band']:
        print('last extrap.',k,data[51200][k]-4*data[102400][k]+4*data[204800][k])
