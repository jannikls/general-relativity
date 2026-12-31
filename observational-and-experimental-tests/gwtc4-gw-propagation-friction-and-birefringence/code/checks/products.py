"""Standalone reduction. Nothing in results/ or src/ is opened.
Output lists are compared afterwards in compare.py. Use a single BLAS thread."""
import ast,csv,gzip,io,json,math,tarfile,re,heapq
from pathlib import Path
from decimal import Decimal as D
from fractions import Fraction
import numpy as np
from scipy.special import lpmv
from scipy.optimize import brentq
import h5py
def check(test,*context):
    if not test: raise ValueError(context)
root=Path('data')
out=Path('out')
def save(name,headers,seq):
    with (out/(name+'.csv')).open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(headers.split())
        writer.writerows(seq)
def distribution(x,p):
    check(np.all(np.diff(x)>0) and np.all(p>=0),'bad grid')
    area=np.r_[0,np.cumsum(np.diff(x)*(p[:-1]+p[1:]),dtype=np.longdouble)]
    check(np.isfinite(area[-1]) and area[-1]>0,'area')
    return np.array(area/area[-1],float)
def sirens():
    qs=[500,1585,5000,8415,9500]
    summaries=[];cuts=[];counts=[];pairs=[]
    for group in ['wide','narrow','spectral','cm']:
        maps=[]; lens=[]; fracs=[]
        for file in sorted(root.glob('c4*PROD*.json')):
            category=next((k for v,k in [('narrow','narrow'),('spectral','spectral'),('cMCDM','cm')] if v in file.name),'wide')
            if category!=group:continue
            data=json.loads(file.read_bytes(),parse_float=D)
            post=data['posterior']['content']
            priors={'H0':(65,77) if group=='narrow' else (10,120)}
            if group=='cm': priors.update(cM=(-2.95,10))
            else: priors.update(Xi0=(.435,10),n=(.1,10))
            for k,lim in priors.items():
                a=data['priors'][k]
                check(a['__name__']=='Uniform' and (float(a['kwargs']['minimum']),float(a['kwargs']['maximum']))==lim,k,file)
            pool={}; pipe=file.name.split('_PROD')[0].split('_')[-1]
            if group=='cm':
                c=post['cM']; slope=c
                pool['cM']=list(map(float,c)); raw=zip(c,[0]*len(c))
            else:
                b,t=post['Xi0'],post['n']
                check(len(b)==len(t) and min(b)>0 and min(t)>0)
                slope=[(u-1)*(v+v) for u,v in zip(b,t)]
                pool['Xi0']=list(map(float,b));pool['n']=list(map(float,t));raw=zip(b,t)
            pairs.extend((group,pipe,u,v) for u,v in raw)
            pool['abs_alpha0']=[float(abs(x)) for x in slope]
            length=len(slope); lens.append(length)
            cnt=[sum(10000*abs(x)<=cut for x in slope) for cut in (144,170,192)]
            counts.append([group,pipe,length,*cnt])
            fracs.append([Fraction(m,2*length) for m in cnt])
            for z in (.01,.1,.5,1,1.5):
                h=1+z
                if group=='cm':
                    factor=math.log(h**3/(.3065*h**3+.6935))/(6*.6935)
                    r=[math.exp(v*factor) for v in pool['cM']]
                else: r=[u+(1-u)/h**v for u,v in zip(pool['Xi0'],pool['n'])]
                pool['R'+str(z)]=r
            maps.append(pool)
        check(len(maps)==2,group)
        for tag,w in zip(['Pantheon+','DESY5','Union3'],zip(*fracs)): cuts.append([group,tag,sum(w),100*float(sum(w))])
        for k in maps[0]:
            streams=[sorted((v,j) for v in m[k]) for j,m in enumerate(maps)]
            achieved=[0,0]; result=[]
            for v,j in heapq.merge(*streams):
                achieved[j]+=1
                if 5000*(achieved[0]*lens[1]+achieved[1]*lens[0])>=qs[len(result)]*math.prod(lens):result.append(v)
                if len(result)==len(qs):break
            summaries.append([group,k,*result])
            if group=='wide' and k in ('Xi0','R1.5'):
                print('mixture',k,result,'unweighted control',np.quantile(maps[0][k]+maps[1][k],[.05,.5,.95]))
    check(len(pairs)==43494)
    b=json.loads(next(root.glob('c4*170817*.json')).read_bytes())
    x=np.array(b['prior']); y=np.array(b['posterior'])
    summaries.append(['GW170817','H0',*np.interp(np.array(qs)/10000,distribution(x,y),x)])
    save('quantiles','group variable q05 q1585 q50 q8415 q95',summaries)
    save('fractions','group SN fraction percent',cuts)
    save('counts','group pipe length Pantheon DESY5 Union3',counts)
    # Bind every released scalar used by Arb through a canonical decimal digest.
    import hashlib
    print('PAIR_DIGEST',hashlib.sha256(''.join(f'{g} {p} {D(u).normalize()} {D(v).normalize()}\n' for g,p,u,v in sorted(pairs)).encode()).hexdigest())
    print('GRID_DIGEST',hashlib.sha256(''.join(f'{u} {v}\n' for u,v in zip(x,y)).encode()).hexdigest())
    prior=json.loads(next(root.glob('c3*.json')).read_bytes())
    h=np.array(prior.pop('H0_grid')); control=[]
    for tag,post in prior.items():
        check(len(post)==46 and 'GW170817' not in post)
        joint=np.prod(np.array(list(post.values()),dtype=np.longdouble),axis=0)
        control.append([tag,h[np.argmax(joint)],*np.interp([.05,.16,.50,.84,.95],distribution(h,joint),h)])
    save('control','config mode q05 q16 q50 q84 q95',control)
    early=np.loadtxt(root/'ExtendedDataFigure2.csv',delimiter=',',skiprows=1)
    check(early.shape==(131072,3))
    save('early','q05 q1585 q50 q8415 q95',np.percentile(early,np.array(qs)/100,axis=0).T)
def assignments(code):
    # Parse single list literals only, never evaluate release code.
    if isinstance(code,bytes): code=code.decode()
    values={}
    for line in re.finditer(r'(?m)^([a-zA-Z0-9_]+)\s*=\s*\[',code):
        name=line[1]
        if name in ['sup_events_O3a','sup_events_O3b','o3_events','o4a_events','excluded','o4a_evts','o4a_excluded']:
            val=ast.literal_eval(code[line.end()-1:code.index(']',line.end())+1])
            check(all(type(x)==str for x in val),name)
            values[name]=val
    return values
def members(name):
    with tarfile.open(root/(name+'.tar.gz'),'r|gz') as archive:
        for obj in archive:
            if obj.isfile() and 'old_data' not in obj.name:
                yield obj.name,archive,obj
def multiply(allgrids,axis):
    # Rescaled direct product, extended precision accumulation.
    val=np.ones(len(axis),np.longdouble)
    for x,y in allgrids:
        check(np.all(np.diff(x)>0) and min(y)>=0)
        val*=np.interp(axis,x,y,left=0,right=0)
        val/=max(val)
    return val
def legacy():
    raw={}
    for path,t,m in members('liv'):
        base=path.split('/')[-1]
        if base=='liv_plot.ipynb':
            doc=json.load(t.extractfile(m))
            a=assignments('\n'.join(''.join(cell['source']) for cell in doc['cells'] if cell['cell_type']=='code'))
            ids=a['sup_events_O3a']+a['sup_events_O3b']
        if base=='tab_liv.tex':
            line=next(s for s in t.extractfile(m).read().decode().splitlines() if s.startswith('GWTC-3 (43'))
            printed=[float(v.strip(' \\')) for v in line.split('&')[1:] if v.strip()]
        if base.endswith(('_pdf.dat.gz','_mg.dat.gz')):
            check(base not in raw,base)
            raw[base]=t.extractfile(m).read()
    check(len(set(ids))==len(ids)==43)
    rows=[]; fields=[]
    for k,power in zip(['mg','0','0p5','1','1p5','2p5','3','3p5','4'],[-23,-45,-38,-32,-26,-14,-8,-2,4]):
        suffix='mg' if k=='mg' else 'alpha'+k+'_pdf'
        grids=[np.loadtxt(io.BytesIO(gzip.decompress(raw['liv_'+event+'_'+suffix+'.dat.gz']))) for event in ids]
        x=np.linspace(min(g[0,0] for g in grids),max(g[0,-1] for g in grids),5000)
        val=multiply(grids,x)
        x=x/10.**power
        def upper(s):
            i=np.argsort(s*x)
            i=i[s*x[i]>0]
            z=s*x[i]
            return np.interp(.9,distribution(z,val[i]),z)
        if k=='mg':
            v=np.interp(.9,distribution(x,val),x)
            fields.append(round(v,2)); rows.append([k,power,'',v,''])
            print('legacy mg',v)
        else:
            lo,hi=upper(-1),upper(1)
            q=100*np.interp(0,x,distribution(x,val))
            fields.extend((round(lo,2),round(hi,2),round(q)))
            rows.append([k.replace('p','.'),power,lo,hi,q])
    check(fields==printed and len(fields)==25,fields,printed)
    save('legacy','alpha exponent negative positive_or_mass GR',rows)
    print('legacy 25/25')
    return ids
def revised():
    raw={}; tables={3:[],4:[]}
    for path,t,m in members('MDR'):
        base=path.split('/')[-1]
        if '/pdfs/' in path and base.endswith('_pdf.dat'):
            check(base not in raw,base)
            raw[base]=t.extractfile(m).read()
        if base=='o4a_gw_s_name_map.csv':
            index={row['superevent_id']:row['gw_name'] for row in csv.DictReader(io.StringIO(t.extractfile(m).read().decode()))}
        if base=='mdr_plots.py': d=assignments(t.extractfile(m).read())
        if base=='tab_mdr_amplitude.tex':
            for line in t.extractfile(m).read().decode().splitlines():
                if line.startswith('GWTC-'):tables[int(line[5])].extend(map(float,re.findall(r'reviewed\{([^}]+)\}',line)))
    first=d['o3_events'];second=[index[s] for s in d['o4a_events'] if s not in d['excluded']]
    check(len(first)==43 and len(second)==40 and len(set(first+second))==83 and 'GW231123_135430' not in second)
    def joint(a,n):
        label='mg' if a=='mg' else 'alpha_'+('%.1f'%a).replace('-','m').replace('.','p')
        arrays=[np.loadtxt(io.BytesIO(raw['mdr_'+event+'_'+label+'_pdf.dat'])) for event in first+second]
        x=np.linspace(max(g[0,0] for g in arrays),min(g[0,-1] for g in arrays),n)
        old=multiply(arrays[:43],x)
        both=old*multiply(arrays[43:],x)
        return x,old,both/max(both)
    rows=[]; folded=[]; numbers={3:[],4:[]}
    for a,e in zip([-3,-2,-1,0,.5,1.5,2.5,3,3.5,4],[-84,-71,-58,-45,-39,-26,-14,-9,-3,3]):
        x,p,q=joint(a,10000)
        i,j=np.flatnonzero((p>.001)|(q>.001))[[0,-1]]
        # 1 peV^(2-a) expressed in units of 10^e eV^(2-a)
        scale=10.**int(12*(a-2)-e)
        for cat,y in [(3,p),(4,q)]:
            if a==0:
                u=x[i:j]; good=u>=0
                mass=1e11*np.sqrt(u[good])
                post=distribution(mass,y[i:j][good])
                mg=mass[np.argmax(post>=.9)]
                print('mass',cat,mg,'first grid m',mass[0],'interpolated',np.interp(.9,post,mass))
                rows.append([cat,'mg',-23,'',mg,''])
                numbers[cat].insert(0,round(mg,2))
            z=x[i:j]; f=distribution(z,y[i:j])
            l,h=[scale*z[np.argmax(f>=v)] for v in (.05,.95)]
            gr=f[np.argmax(z>=0)]*100
            rows.append([cat,a,e,l,h,gr])
            numbers[cat].extend([round(l,2),round(h,2),round(gr,1)])
            def solve(x,y):
                full=distribution(x,y); r=x*scale
                return brentq(lambda s:np.interp(s,r,full)-np.interp(-s,r,full)-.9,0,max(abs(r)),xtol=1e-14)
            b=solve(x,y)
            energy=(b*10.**e)**(1/(2-a))
            folded.append([cat,a,e,b,energy,energy/1.22e28])
            if cat==4 and a>2: print('UV',a,b,e,energy,energy/1.22e28)
            if cat==4 and a in (0,2.5,3,4):
                xx,_,yy=joint(a,40001)
                if a==0:
                    nonneg=xx>0
                    grid=np.r_[0,1e11*np.sqrt(xx[nonneg])]
                    weights=np.r_[np.interp(0,xx,np.array(yy,float)),yy[nonneg]]
                    print('full mass with zero, sensitivity only',np.interp(.9,distribution(grid,weights),grid))
                else: print('40001 B90, sensitivity only',a,solve(xx,yy))
    check(numbers==tables and len(numbers[4])==31,numbers,tables)
    save('revised','catalog alpha exponent lo hi_or_mass GR',rows)
    save('magnitudes','catalog alpha exponent B90 energy_eV Planck',folded)
    print('revised 62/62')
    return first,second
def ssb():
    for path,t,m in members('SSB'):
        if path.endswith('/ssb_plots.py'): d=assignments(t.extractfile(m).read())
        if path.endswith('GWTC-4.0.h5'): buf=t.extractfile(m).read()
        if path.endswith('tab_ssb_kij_coeffs.tex'):
            table={}
            for line in t.extractfile(m).read().decode().splitlines():
                if 'reviewed' in line:
                    cell=re.search(r'_\{(\d\d)\}',line)[1]
                    key=('Re' if 'Re' in line else 'Im' if 'Im' in line else '')+cell
                    table[key]=float(re.search(r'reviewed\{([\d.]+)',line)[1])
    ids=[e for e in d['o4a_evts'] if e not in d['o4a_excluded']]
    check(len(set(ids))==len(ids)==40 and len(table)==16)
    with h5py.File(io.BytesIO(buf),'r') as f:
        samples=[tuple(f[e][key][:] for key in ['ra','dec','kv5_eff','weights']) for e in ids]
    # Explicit normalization of associated Legendre functions including Condon-Shortley.
    columns=[(l,m,s) for l in range(4) for m in range(l+1) for s in (['Re','Im'] if m else [''])]
    allcoef=[]; min_diag=math.inf
    for b in range(50):
        matrix=np.empty((4000,40,16))
        rhs=np.empty((4000,40))
        for j,(ra,dec,amp,w) in enumerate(samples):
            gen=np.random.Generator(np.random.PCG64(121*j+b))
            check(w.min()>=0 and w.sum()>0)
            cum=(w/w.sum()).cumsum()
            idx=np.searchsorted(cum/cum[-1],gen.uniform(size=4000),side='right')
            rhs[:,j]=amp[idx]*1e14*np.sign(gen.uniform(size=4000)-.5)
            u=np.sin(dec[idx]); phi=ra[idx]
            for i,(l,m,part) in enumerate(columns):
                c=math.sqrt((2*l+1)*math.factorial(l-m)/(4*math.pi*math.factorial(l+m)))
                factor=1 if not m else 2*np.cos(m*phi) if part=='Re' else -2*np.sin(m*phi)
                matrix[:,j,i]=factor*c*lpmv(m,l,u)
        q,r=np.linalg.qr(matrix)
        min_diag=min(min_diag,np.min(abs(np.diagonal(r,axis1=1,axis2=2))))
        fit=np.linalg.solve(r,q.transpose(0,2,1)@rhs[:,:,None])[:,:,0]
        allcoef.append(abs(fit))
    allcoef=np.vstack(allcoef)
    check(min_diag>0 and np.isfinite(allcoef).all() and allcoef.shape==(200000,16))
    print('200000 QR systems, min |diag(R)|',min_diag)
    rows=[]
    for (l,m,s),v,split in zip(columns,np.percentile(allcoef,90,axis=0),np.percentile(allcoef[:100000],90,axis=0)):
        label=s+str(l)+str(m)
        check(round(v,2)==table[label],label,v,table[label])
        rows.append([label,table[label],v,split])
    save('polarization','component table QR first_half',rows)
    print('O4a 16/16')
    return ids
if __name__=='__main__':
    sirens()
    a=legacy(); b,c=revised(); d=ssb()
    save('selections','product event',[(name,e) for name,ids in zip(('original3','updated3','O4a_MDR','O4a_SSB'),(a,b,c,d)) for e in ids])
    print('O4a MDR/SSB symmetric difference',set(c)^set(d))
