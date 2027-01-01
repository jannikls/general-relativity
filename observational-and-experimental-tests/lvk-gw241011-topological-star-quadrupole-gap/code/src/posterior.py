"""Read the public files directly. No upstream module is imported."""
import csv,zipfile,tarfile,io,json,gzip,math,hashlib,sys
from fractions import Fraction as R
from pathlib import Path
import numpy as np,h5py
from scipy.stats import gaussian_kde
def ok(x,*why):
    if not x:raise ValueError(why)
def rows(n):return list(csv.DictReader(open('evidence/'+n+'.tsv'),delimiter='\t'))
def compare(u,v,info,tol=2e-9):
    ok(math.isclose(float(u),float(v),abs_tol=tol,rel_tol=tol),info,u,v)
def checkfiles(files):
    for r in rows('sources'):
        if r['file'] in files:
            with open(r['file'],'rb') as f:ok(hashlib.file_digest(f,'sha256').hexdigest()==r['SHA256'],r['file'])
def Wt(w):
    # All rows are dyadics, use exact integer bins, independent common exponent.
    ok(np.isfinite(w).all() and w.min()>=0 and w.sum()>0)
    vals=[R(float(a)) for a in w]; exp=max(a.denominator.bit_length() for a in vals)
    return [a.numerator<<(exp+1-a.denominator.bit_length()) for a in vals]
def prob(W,mask):
    return R(sum(W[i] for i in np.flatnonzero(mask)),sum(W))
def qtiles(v,w):
    i=np.argsort(v)
    return v[i[np.searchsorted(np.cumsum(w[i]),np.sum(w)*np.array([.05,.5,.95]))]]
def radius(d):return 1/(2*np.cosh(np.arccosh(-2*d-1)/3)-1)
def spin():
    checkfiles(['spin.tar.gz'])
    seen=0; report=Path('evidence/highspin.log').read_text()
    with tarfile.open('spin.tar.gz','r|gz') as f:
        for m in f:
            if not (m.name.startswith('data/spin_induced_quadrupole/GW241011_') and m.name.endswith('_posterior_samples.h5')):continue
            data=f.extractfile(m).read();digest=hashlib.sha256(data).hexdigest()
            ok(m.name+' '+str(len(data))+' '+digest in report)
            print(m.name,digest)
            one='1param' in m.name
            with h5py.File(io.BytesIO(data),'r') as h:
                for key in h:
                    if 'siqm_analysis' not in key:continue
                    res=':Resampled' in key
                    a=h[key]
                    if not res:
                        for col in (['dQuadMonS'] if one else ['dQuadMon1','dQuadMon2']):
                            desc=a['priors/analytic/'+col][0].decode()
                            ok(desc.startswith('Uniform(minimum=-500, maximum=500,'),desc)
                    g=a['posterior_samples'];s=g['dQuadMon1'];b=g['dQuadMon2']
                    ok(np.isfinite(s).all() and np.isfinite(b).all() and max(abs(s).max(),abs(b).max())<=500)
                    w=g['weights'] if 'weights' in g.dtype.names else np.ones(len(g))
                    W=Wt(w);seen+=1;idx=s<-1;p=prob(W,idx)
                    print(key,'rows',len(s),'Kish',w.sum()**2/np.sum(w*w),'primary',idx.sum(),p,float(p),'q',qtiles(s,w))
                    if one:
                        ok((s==b).all() and (s==g['dQuadMonS']).all() and not any(idx) and len(g)==(7342 if res else 13344))
                        continue
                    expect=(4116,116,2063,0) if res else (6827,212,3423,0)
                    ok((len(s),sum(idx),sum(b<-1),sum(idx&(b<-1)))==expect)
                    print('secondary',prob(W,b<-1),'min D2 in tail',b[idx].min(),'minimax',np.maximum(s,b).min(),'tail spins',g['a_1'][idx].min(),g['a_1'][idx].max())
                    print('conditional x',radius(qtiles(s[idx],w[idx])))
                    ok(b[idx].min()>42.74)
                    for mask,prior in [(idx,R(499,1000)),(idx&(s>-5),R(1,250)),(idx&(s>-81/32),R(49,32000)),(b<-1,R(499,1000))]:
                        mass=prob(W,mask);bf=mass*(1-prior)/(prior*(1-mass))
                        ok(str(mass) in report and str(float(bf)) in report)
                        print('tail',int(sum(mask)),mass,'odds/prior odds',float(bf))
                    if not res:
                        ok(p==R(1825131662450324731,59815238059793526003))
                        compare(min(b[idx]),42.74958081290799,'secondary',1e-14)
                        image=np.zeros((120,100),int)
                        np.add.at(image,(np.floor(20*(s+3)).astype(int),np.floor((b+500)/10).astype(int)),1)
                        ok(np.array_equal(image,np.loadtxt('evidence/hist.tsv')))
                        print('all histogram cells agree')
            if seen==4:break
    ok(seen==4)
    print('PASS GW241011')
def checkrow(r,values,n,tol=2e-9):
    ok(len(r)-n==len(values))
    for k,t in zip(list(r)[n:],values):compare(t,r[k],(r['analysis'],r.get('method'),k),tol)
def estimates(name,data):
    # Recreate the specified random grid using one pooled eval per event.
    D=np.linspace(-100 if name=='GWTC3' else -200,100,1000)
    logq=np.zeros_like(D)
    for x,w in data:
        if name!='GWTC3':
            knots=np.linspace(min(x),max(x),1001)
            points=np.concatenate([knots,-1000-knots,1000-knots])
            val=gaussian_kde(x,weights=w)(points).reshape(3,-1).sum(axis=0)
            cdf=np.cumsum(val)/sum_np(val)
            x=np.interp(rng.uniform(size=10**5),cdf,knots,left=0,right=1)
        logq+=np.log(gaussian_kde(x)(D))
    yield 'release_grid',D,np.exp(logq-logq.max())
    # Alternative reflection as an even periodic mass array, circular Fourier convolution.
    for factor,step in [(.5,.025),(1,.05),(1,.025),(2,.025)]:
        n=round(1000/step); grid=np.linspace(-500,500,n+1)
        dif=np.abs(np.fft.fftfreq(2*n)*2*n*step)
        product=np.ones(n+1)
        for x,w in data:
            u=w/w.sum();var=np.dot(u,(x-u@x)**2)/(1-u@u)
            width=factor*np.sqrt(var)*(u@u)**.2
            j,r=np.divmod((x+500)/step,1);j=j.astype(int)
            mass=np.zeros(2*n)
            for i,amt in [(j,u*(1-r)),(j+1,u*r)]:
                np.add.at(mass,i,amt);np.add.at(mass,-i,amt)
            smooth=np.fft.irfft(np.fft.rfft(mass)*np.fft.rfft(np.exp(-.5*(dif/width)**2)))[:n+1]
            product*=np.clip(smooth,0,None)/smooth.max()
        yield f'Scott_x{factor:g}_step{step:g}',grid,product
def cumulative(d,y):
    a=np.r_[0,np.cumsum((y[1:]+y[:-1])*np.diff(d)/2)]
    return a/a[-1],a[-1]
def compare_common(name,data):
    for tag,d,y in estimates(name,data):
        r,=[r for r in rows('common') if (r['analysis'],r['method'])==(name,tag)]
        c,norm=cumulative(d,y)
        density=y/norm;point=np.interp(0,d,density);p=np.interp(-1,d,c)
        probs=np.array([.05,.5,.95]);quant=np.interp(probs,c,d)
        def flatx(left,n):
            x=np.linspace(left,1,n+1)
            D=-.25/x**3-.75/x**2
            z,integ=cumulative(x,np.interp(D,d,density,left=0,right=0))
            return [(1-left)*point/integ,*np.interp(probs,z,x)]
        B,*xx=flatx(radius(-500.),200000)
        flatD=radius(np.interp(probs*p,c,d));BD=point*499/p
        result=[*quant,p,p*501/(499*(1-p)),1000*point,BD,B,*flatD,*xx]
        checkrow(r,result,2,2.e-8)
        print(name,tag,'quantiles',quant,'p',p,'point/branch',BD,B,'maxabs',max(abs(float(v)-a) for v,a in zip(list(r.values())[2:],result)))
        for left,dmin in [(.5,-5),(2/3,-81/32)]:
            s,=[s for s in rows('slice') if (s['analysis'],s['method'],float(s['xmin']))==(name,tag,left)]
            wt=p-np.interp(dmin,d,c)
            checkrow(s,[left,wt,(-1-dmin)*point/wt,*flatx(left,100000)],2,2.e-8)
def catalog():
    checkfiles(['SIM3.tar.gz','SIM4.tar.gz','sim3.zip','Phenom.zip','EOB.zip'])
    ev=rows('events')
    ok(len(ev)==34 and len(rows('common'))==15 and len(rows('population'))==6 and len(rows('slice'))==30)
    for name,file,num,col in [('GWTC3','sim3',13,'dQuadMonS'),('Phenom','Phenom',15,'dQuadMonS'),('EOB','EOB',6,'dchi_kappaS')]:
        old=name=='GWTC3'
        dcc=tarfile.open('SIM3.tar.gz' if old else 'SIM4.tar.gz')
        def read(fname):return np.loadtxt(io.BytesIO(gzip.decompress(dcc.extractfile(fname).read())))
        for field in ('mu','pop'):
            if old:a=read('sim/hier_analysis/cache/sim/O1O2O3/sym_'+field+'.txt.gz')
            else:
                code='fti' if name=='EOB' else 'phenom'
                a=np.array(json.load(dcc.extractfile('SIM/hier/hier_post_sim_'+code+'.json'))[field])
            ok(np.isfinite(a).all())
            p,=[j for j in rows('population') if (j['analysis'],j['field'])==(name,field)]
            result=[len(a),sum(a<-500),sum(a<-1),np.mean(a<-1),*np.quantile(a,[.05,.5,.95]),sum(a>500)]
            checkrow(p,result,2)
            print(name,field,*result)
        data=[]
        with zipfile.ZipFile(file+'.zip') as z:
            files=sorted(i for i in z.namelist() if i.endswith('sym_prior.h5' if old else '.h5') and '190412m_pv2' not in i)
            ok(len(files)==num)
            for path in files:
                with h5py.File(io.BytesIO(z.read(path))) as h:
                    if old:
                        key,=[a for a in h if 'posterior_samples' in h[a]]
                    else:key='fti_dkappaS' if name=='EOB' else 'siqm_analysis_xphm'
                    g=h[key+'/posterior_samples']; x=g[col];weighted='weights' in g.dtype.names
                    w=g['weights'] if weighted else np.ones(len(x))
                    ok(np.isfinite(x).all() and np.max(np.abs(x))<=500 and weighted!=old)
                    r,=[v for v in ev if v['analysis']==name and v['member']==path+':'+key+'/posterior_samples']
                    ok(col==r['column'] and str(weighted)==r['weighted'])
                    if old:
                        label=path.split('_')[1][1:]
                        a=read('sim/sim_dkappa_sym_GW'+label+'.dat.gz')
                        ok(np.array_equal(np.sort(a),np.sort(x)))
                    W=Wt(w);p=prob(W,x<-1)
                    ok(p==R(r['tail_fraction_exact']))
                    for stated,calc in zip(list(r.values())[4:11],[len(x),sum_np(w)**2/np.sum(w*w),min(x),*qtiles(x,w),max(x)]):compare(stated,calc,path)
                    compare(r['tail'],p,path);compare(r['branch_vs_rest'],p*501/(499*(1-p)),path)
                    alt=key+':ResampledWindow/posterior_samples'
                    if alt in h:compare(r['resampled_tail'],np.mean(h[alt][col]<-1),path)
                    else:ok(r['resampled_tail']=='-')
                    print(name,path,len(x),p,float(p));data.append((x,w))
        dcc.close()
        compare_common(name,data)
    print('PASS all events, population, products and slices')
sum_np=np.sum
rng=np.random.RandomState(2863)
if 'catalog' in sys.argv:catalog()
if 'spin' in sys.argv:spin()
