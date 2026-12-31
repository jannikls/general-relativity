"""Read-only validation of stored certificates. Use exact decimal endpoints for displayed balls."""
from pathlib import Path
from decimal import Decimal as D,getcontext
import hashlib,re
getcontext().prec=200
hosts=['arm64','x86a','x86b']
def digest(file):
    return hashlib.sha256(Path(file).read_bytes()).hexdigest()
def nums(line):
    for match in re.findall(r'\[[^]]+\]|\S+',line):
        if match[0]=='[':
            a,r=match.strip('[]').split('+/-')
            x=D(a.strip() or '0');e=D(r)
            yield (x-e,x+e)
        elif re.fullmatch(r'[+\-\d.eE]+',match):
            yield (D(match),D(match))
def conversions(task, s):
    """Regression checks on displayed midpoints, independent of replica agreement."""
    pi=D('3.141592653589793238462643383279502884197')
    kap=D(7)/(2528*pi*pi)
    g=D('106.75')
    ts=D('131.7')
    def close(field,value):
        lo,hi=fields[field]
        tol=abs(value)*D('1e-11')
        assert abs(lo-value)<tol and abs(hi-value)<tol, ('conversion mismatch',task,field)
    def mid(pair):
        return sum(pair)/2
    def read(key):
        return mid(fields[key])
    for index,block in enumerate(s.split('PASS')[:-1]):
        fields={k:next(nums(v)) for k,v in re.findall(r'([\w.]+) (\[[^]]+\])',block)}
        header=dict(re.findall(r'(\w+)=(\S+)',block.splitlines()[int(index>0)]))
        if task=='bounds':
            assert header['boxes']=='35000' and header['cells']=='5060'
            H=pi*D('2.435323e18')*(D('2.1e-9')*D('.018')).sqrt()
            T=(90*(H*D('2.435323e18'))**2/(pi*pi*g)).sqrt().sqrt()
            r=ts/T
            C=45*kap*(H/T)**3/(2*pi*pi*g)
            cs=C*r**3
            cd=C*(D('1.6e13')/T)**3
            for key,val in [('kappa',kap),('H',H),('T',T),('r',r),('C',C),('Cf',cs),('Cd',cd)]:
                close(key,val)
            U=D(159)**4*(D('.858')/D(1).exp()+D('2.588e-48')*(90*D('.858')).exp()/90**2)/ts**3
            line=cs*D('1.588')*U
            for stem,val in [('improved_rough',C*r*r*17/16),('rough',C*r*r*D('1.21')),
                             ('TVone',cs*D('.794')),('TVtwo',cs*D('1.588')),
                             ('unimodal',cs*D('1.294')),('smooth_scale',cs),
                             ('window_unit_line',line),('window_bounded',cs/3-line*r.ln())]:
                close(stem+'_Y',val)
                close(stem+'_orders',(D('8.7e-11')/val).log10())
                if stem not in ('improved_rough','unimodal'):
                    close(stem+'_eta',val*D('7.04'))
            close('GKS14_at_1e7',D('6e-10')*D('410.7')*D('2997.92458')**3/(2*kap))
            close('Y_at_11.69',abs(read('response_11.69'))*cd)
            close('single_Y_upper',cd*read('sup_upper'))
            close('one_sign_Y_upper',cd*max(read('pos_upper'),read('neg_upper')))
            close('arbitrary_sign_Y_upper',cd*(read('pos_upper')+read('neg_upper')))
            assert fields['single_Y_upper'][1]<D('1.836e-19')
            assert fields['one_sign_Y_upper'][1]<D('1.757e-19')
            assert fields['arbitrary_sign_Y_upper'][1]<D('3.498e-19')
            continue
        rows=[list(nums(l)) for l in block.splitlines() if l.startswith(('[','0','1'))]
        assert len(rows)==dict(helical=16,decay=22,large=16,modes=13)[task]
        assert all(len(row)==(8 if task=='modes' else 11) for row in rows)
        assert mid(rows[-1][0])==D('1.5')
        if task=='modes':
            k=D(header['k'])
            assert k==(16,32)[index]
            ar=mid(rows[7][1])
            ahr=k*ar/mid(rows[7][2])
            rho=3*ahr**2
        else:
            assert int(header['w'])==(-8,8)[index]
            assert D(header['seed'])==D('1e-3' if task=='large' else '1e-6')
            rho=read('rho_comoving')
            assert rows[-1][1][0]>10000 and 0<fields['J'][0]<=fields['J'][1]<D('.05')
            if task=='decay':
                assert mid(rows[15][0])==D('.70') and rows[15][-1][0]>D('.99923')
        th=(30*rho*10**10/(pi*pi*g)).sqrt().sqrt()
        a_s=th*D('2.435323e13')/ts
        entropy=4*rho*10**10/(3*th)
        close('a_sph',a_s)
        if task=='modes':
            charge=D('4e-10')*k**6*read('sum_amplitude_sq')*(1+(ahr/(a_s*k))**2)/pi**2
            tag='_per_dlnk_bound'
        else:
            close('entropy',entropy)
            charge=272*2*read('J')
            tag='_bound'
        predicted=kap*charge/(a_s*a_s*entropy)
        close('Y'+tag,predicted)
        close('eta'+tag,predicted*D('7.04'))

def check():
    if not __debug__:
        raise RuntimeError("Run validation without -O or PYTHONOPTIMIZE")
    for host in hosts:
        l=Path(f'logs/{host}.log').read_text()
        assert 'clean temporary-directory' in l and l.count('byte match ')==9
        for f in ['helical.cpp','modes.inc','modes.cpp','ball.hpp','build.sh','bounds.cpp']:
            assert digest('src/'+f) in l
        if host=='x86a':
            peak=max(map(int,re.findall('peak RSS (\\d+) KiB',l)))
            assert peak<1200000 and re.search(r'per-process VM KiB 1200000\b',l)
            print('x86a peak child RSS KiB',peak)
    for task in ('bounds','helical','decay','modes','large'):
        data=[]
        for host in hosts:
            for bits in ([512] if task=='large' else [256,512]):
                s=Path(f'results/{host}/{task}-{bits}.txt').read_text()
                assert s.count('PASS')==(1 if task=='bounds' else 2) and 'nan' not in s
                assert f'prec={bits}' in s
                if task!='bounds':
                    assert s.count('validated=1')==2
                    if task!='modes':assert s.count('gradual='+str(int(task=='decay')))==2
                conversions(task,s)
                path=Path(f'results/{host}/{task}-{bits}.txt')
                log=Path('logs',host+'.log').read_text()
                assert 'byte match '+path.name in log and digest(path)+'  '+path.name in log
                rows=[]
                for l in s.splitlines():
                    if 'flint=' in l:continue
                    cells=list(nums(l))
                    if l.startswith(('smax_cells','fmax_cells')):
                        assert cells[0][1] < (D('1.0625') if l.startswith('smax') else D('.794'))
                        continue # upper endpoints of interval covers, not exact maxima
                    if l.startswith('steps '):
                        # Maxima of interval widths depend on precision and FLINT version.
                        assert cells[2][1]<D('1e-23')
                        if task!='modes':
                            assert cells[3][1]<D('1e-23') and cells[4][1]<D('.02')
                        cells=cells[:2]
                    if l.startswith(('[','0','1')):
                        i=5
                        assert cells[i+2][0]<=0<=cells[i+2][1]
                        if task!='modes':assert cells[8][0]<=0<=cells[8][1]
                    rows.extend(cells)
                data.append(rows)
        assert len(set(map(len,data)))==1
        for i,col in enumerate(zip(*data)):
            assert max(x[0] for x in col)<=min(x[1] for x in col),(task,i,col)
        print(task,len(data),'runs, joint overlap in',len(data[0]),'columns including all trajectory samples')
    l=Path('logs/lean.log').read_text()
    base=l.split('base PASS')[0]
    assert 'version 4.37.1' in base and digest('lean/Erasure.lean') in base
    assert 'sorry' not in base and 'error' not in base and 'warning' not in base
    assert base.count('[propext, Classical.choice, Quot.sound]')==16
    assert 'clean temporary-directory' in l and l.count('rejected ')==8
    for name in ['Charge','Initial','Redshift','Nonlinear','Bound','Onset','Constant','Factor']:
        assert 'rejected '+name in l and re.search(name+r'\.lean:\d+:\d+: error',l)
    print('Lean base and eight live rejections PASS')
    print('Conversion identities PASS')
if __name__=='__main__':check()

