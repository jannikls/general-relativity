"""Recombine public LVK data. Run from the project directory without -O.
Treat all tar members as data. Never load pickles, follow links or execute vendor code.
"""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

import ast, csv, gzip, io, json, re, tarfile
from pathlib import Path
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.special import sph_harm_y
import h5py

out = Path('results')
out.mkdir(exist_ok=True)
def write(name, header, rows):
    with (out / (name+'.csv')).open('w', newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)

def strings(code, name):
    return ast.literal_eval(re.search(r'^'+name+r'\s*=\s*(\[[^\]]+\])',code,re.M)[1])

def read(t, member):
    m=t.getmember(member) if isinstance(member,str) else member
    assert m.isfile()
    return t.extractfile(m).read()

def product(grids,x):
    logp=np.zeros_like(x)
    for a,b in grids:
        assert np.all(np.diff(a)>0) and np.isfinite(b).all() and (b>=0).all()
        with np.errstate(divide='ignore'):
            logp += np.log(np.interp(x,a,b,left=0,right=0))
    assert np.isfinite(logp.max())
    return np.exp(logp-logp.max())

def cdf(x,y):
    p=cumulative_trapezoid(y,x,initial=0)
    assert p[-1]>0 and np.all(np.diff(p)>=0)
    return p/p[-1]

def original():
    with tarfile.open('data/liv.tar.gz') as t:
        files={m.name:read(t,m) for m in t if m.isfile() and 'old_data/' not in m.name}
        root='release_data_products/liv/'
        tex=read(t,root+'tab_liv.tex').decode()
        vals=[float(v) for v in re.findall(r'\d+(?:\.\d+)?',next(s for s in tex.splitlines() if s.startswith('GWTC-3 (43')))][2:]
        assert len(vals)==25
        code='\n'.join(''.join(c['source']) for c in json.loads(read(t,root+'liv_plot.ipynb'))['cells'])
        events=strings(code,'sup_events_O3a')+strings(code,'sup_events_O3b')
        assert len(set(events))==43
        rows=[]
        for i,(tag,exp) in enumerate(zip(['mg','0','0p5','1','1p5','2p5','3','3p5','4'],[-23,-45,-38,-32,-26,-14,-8,-2,4])):
            suffix='mg' if not i else 'alpha'+tag+'_pdf'
            grids=[np.loadtxt(io.BytesIO(gzip.decompress(files[f'{root}gwtc{2 if e in events[:31] else 3}_data/{e}/liv_{e}_{suffix}.dat.gz']))) for e in events]
            x=np.linspace(min(a[0] for a,b in grids),max(a[-1] for a,b in grids),5000)
            y=product(grids,x)
            x/=10.**exp
            p=cdf(x,y)
            if i==0:
                rows.append(['mg',exp,'',vals[0],'','',np.interp(.9,p,x),''])
            else:
                q=np.interp(0,x,p)
                def half(sign):
                    z=sign*x
                    ids=np.flatnonzero(z>0)[::sign]
                    u=z[ids]
                    return np.interp(.9,cdf(u,y[ids]),u)
                lo,hi=-half(-1),half(1)
                rows.append([tag.replace('p','.'),exp,*vals[3*i-2:3*i+1],-lo,hi,q*100])
    write('original3','alpha exponent neg90_print pos90_or_mg_print Qgr_pct_print neg90_grid pos90_or_mg_grid Qgr_pct_grid',rows)
    for row in rows:
        assert round(float(row[6]),2)==row[3]
        if row[0]!='mg':
            assert round(float(row[5]),2)==row[2] and round(float(row[7]))==row[4]
    print('original',len(rows),'rows matched at printed precision')
    return events

def updated():
    pdfs={}
    with tarfile.open('data/MDR.tar.gz','r|gz') as t:
        for m in t:
            if not m.isfile():continue
            if m.name=='MDR/mdr_plots.py':code=read(t,m).decode()
            if m.name.endswith('tab_mdr_amplitude.tex'):tex=read(t,m).decode()
            if m.name.endswith('o4a_gw_s_name_map.csv'):
                names={r['superevent_id']:r['gw_name'] for r in csv.DictReader(io.StringIO(read(t,m).decode()))}
            if '/pdfs/' in m.name and m.name.endswith('_pdf.dat'):
                pdfs[m.name]=np.loadtxt(io.BytesIO(read(t,m)))
    prev=strings(code,'o3_events')
    new=[names[e] for e in strings(code,'o4a_events') if e not in strings(code,'excluded')]
    assert len(set(prev))==43 and len(set(new))==40 and 'GW231123_135430' not in new
    tables={r:sum(([float(v) for v in re.findall(r'reviewed\{(-?[\d.]+)\}',line)]
              for line in tex.splitlines() if line.startswith(f'GWTC-{r}.0 ')),[]) for r in (3,4)}
    assert all(len(t)==31 for t in tables.values())
    rows=[]; folded=[]
    for i,(a,exp) in enumerate(zip(['mg',-3,-2,-1,0,.5,1.5,2.5,3,3.5,4],[-23,-84,-71,-58,-45,-39,-26,-14,-9,-3,3])):
        if not i: continue
        key='alpha_'+f'{a:.1f}'.replace('-','m').replace('.','p')
        grids=[pdfs[f'MDR/pdfs/GWTC-{r}/mdr_{e}_{key}_pdf.dat'] for r,ev in [(3,prev),(4,new)] for e in ev]
        x=np.linspace(max(g[0,0] for g in grids),min(g[0,-1] for g in grids),10000)
        yy=[product(grids[:43],x),product(grids,x)]
        x=x*1e-12**(2-a)/10.**exp
        # The LVK script trims both tails before reporting A and deriving mg.
        indices=np.where(np.maximum(*yy)>1e-3)[0]
        s=slice(indices[0],indices[-1])
        for r,y in zip((3,4),yy):
            p=cdf(x[s],y[s])
            u=x[s]
            if a==0:
                mask=u>=0
                mass=np.sqrt(u[mask]*10)  # 10^-45 eV^2 to (10^-23 eV)^2
                m=mass[np.searchsorted(cdf(mass,y[s][mask]),.9)]
                assert round(float(m),2)==tables[r][0],(r,m)
                rows.append([r,'mg',-23,'',tables[r][0],'','',m,''])
            values=[*u[np.searchsorted(p,[.05,.95])],100*p[np.searchsorted(u,0)]]
            printed=tables[r][3*i-2:3*i+1]
            row=[r,a,exp,*printed,*values]
            assert [round(float(z),2 if j<2 else 1) for j,z in enumerate(values)]==printed,(r,a,values,printed)
            rows.append(row)
            # Additional statistic on the *untrimmed* grid. No sign conditioning.
            full=cdf(x,y)
            ax=np.unique(np.abs(x))
            c=np.interp(ax,x,full)-np.interp(-ax,x,full)
            assert np.all(np.diff(c)>=0) and c[-1]==1
            q90=np.interp(.90,c,ax)
            assert abs(np.interp(q90,x,full)-np.interp(-q90,x,full)-.9)<1.e-10
            folded.append([r,a,exp,format(q90,'.16g')])
    write('folded','catalog alpha exponent abs90_full_grid',folded)
    write('updated','catalog alpha exponent lo_print hi_or_mg_print Qgr_pct_print lo_grid hi_or_mg_grid Qgr_pct_grid',rows)
    print('updated',len(rows),'rows matched at printed precision')
    return prev,new

def ssb():
    with tarfile.open('data/SSB.tar.gz') as t:
        code=read(t,'SSB/ssb_plots.py').decode()
        tex=read(t,'SSB/tab_ssb_kij_coeffs.tex').decode()
        printed=np.array(re.findall(r'reviewed\{([\d.]+)\}',tex),float)
        events=[e for e in strings(code,'o4a_evts') if e not in strings(code,'o4a_excluded')]
        with h5py.File(io.BytesIO(read(t,'SSB/ssb_posterior_samples_GWTC-4.0.h5'))) as h:
            samples=[np.array([h[e][k] for k in ('ra','dec','kv5_eff','weights')]) for e in events]
    assert len(events)==40 and all(np.isfinite(s).all() for s in samples)
    # Match the release's deterministic weighted draws and restore the unknown sign.
    draws=[]
    for b in range(50):
        cols=[]; rhs=[]
        for j,(ra,dec,k,w) in enumerate(samples):
            rng=np.random.default_rng(b+121*j)
            ii=rng.choice(len(w),4000,p=w/w.sum())
            rhs.append(k[ii]*np.where(rng.random(4000)<.5,-1,1))
            th,ph=np.pi/2-dec[ii],ra[ii]
            parts=[]
            for l in range(4):
                for m in range(l+1):
                    y=sph_harm_y(l,m,th,ph)
                    parts.extend([2*y.real,-2*y.imag] if m else [y.real])
            cols.append(parts)
        mat=np.array(cols).transpose(2,0,1)
        u,s,v=np.linalg.svd(mat,full_matrices=False)
        assert s.min()>0
        z=np.einsum('bij,bi->bj',u,np.array(rhs).T)/s
        draws.append(np.einsum('bij,bi->bj',v,z))
    calc=np.quantile(np.abs(np.vstack(draws))/1e-14,.9,axis=0)
    labels='00 10 Re11 Im11 20 Re21 Im21 Re22 Im22 30 Re31 Im31 Re32 Im32 Re33 Im33'.split()
    print('SSB (1e-14 m)',calc)
    write('ssb','component abs90_print_1e-14m abs90_svd_1e-14m',zip(labels,printed,calc))
    assert np.array_equal(printed,np.round(calc,2))
    return events

if __name__=='__main__':
    old=original()
    prev,new=updated()
    pol=ssb()
    write('events','product event',[(k,e) for k,l in [('original3',old),('updated3',prev),('O4a_MDR',new),('O4a_SSB',pol)] for e in l])
