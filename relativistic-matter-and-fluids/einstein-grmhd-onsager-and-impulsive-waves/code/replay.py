"""Recompute both sets of certificates, checking the recorded enclosures."""
import ast, hashlib, json, os, re, subprocess, sys, tempfile
from decimal import Decimal,localcontext
from fractions import Fraction as F
from pathlib import Path
if not __debug__ or sys.flags.optimize:
    raise SystemExit("Use unoptimized Python")
sys.dont_write_bytecode=True
root=Path(__file__).resolve().parent
os.chdir(root)

def require(ok,why):
    if not ok: raise ValueError(why)
def digest(data):
    return hashlib.sha256(data).hexdigest()

def intervals(row):
    i=int(re.match(r'shard=(\d+) ',row)[1])
    w=F(80+i%8,112)
    d=1/(3*w)
    P=(1+3*w*w)/(4*w)
    def inside(ball,x,places=88):
        if ball=='0':
            require(x==0,'zero endpoint')
            return
        lo,hi,e=map(int,re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-(\d+)',ball).groups())
        require(e==places and 0<=hi-lo<=1 and lo<=x*10**e<=hi,'interval '+ball)
    with localcontext() as ctx:
        ctx.prec=120
        q=d*(1-d*d)/(w*(1-w*w))
        D=(Decimal(q.numerator)/Decimal(q.denominator)).ln()
        for label in ('D_matter','DR_integral'):
            inside(re.search('^'+label+'=(.*)$',row,re.M)[1],D)
        gaussian=re.findall(r'^gaussian (\d+) (\d+) (.*)$',row,re.M)
        require([(int(m),int(b)) for m,b,_ in gaussian]==[(m,b) for m in (1,4,16,64)
                                                    for b in (1,2,3)],'Gaussian mesh')
        coeff=Decimal(-1).exp()*(1-Decimal(-2).exp())/4
        for m,b,ball in gaussian:
            inside(ball,coeff*Decimal(2)**((2-int(b))*int(m)))
        bounds=re.findall(r'^layer_bound (\d+) (.*)$',row,re.M)
        require([int(m) for m,_ in bounds]==[1,4,16,64],'frozen layer mesh')
        for m,ball in bounds:
            inside(ball,D*Decimal(2)**(-8*int(m)))
    inside(re.search(r'tidal_zz=(.*)$',row,re.M)[1],F(1+i%8,16))
    samples=re.findall(r'^profile (\d+) (.*)$',row,re.M)
    require([int(k) for k,_ in samples]==list(range(33)),'profile mesh')
    for k,ball in samples:
        v=w+(d-w)*F(int(k),32)
        inside(ball,(d-w)*4*(1+v*v)/(1-v*v)**2*((1+3*v*v)/(4*v)-P))
    scales=re.findall(r'^scales (\d+) (\d+) (.*)$',row,re.M)
    require([(int(m),int(b)) for m,b,_ in scales]==[(m,b) for m in (1,4,16,64)
                                                    for b in (1,2,3)],'scales')
    for m,b,ball in scales:
        inside(ball,F(2)**((2-int(b))*int(m)),24)

def waves():
    sys.path.insert(0,str(root/'waves'))
    from arb_env import flint,arb
    import algebra, shocks, sympy
    print('SymPy',sympy.__version__,'python-flint',flint.__version__,flint.ctx.prec,'bits')
    for f in (root/'waves').glob('*.py'):
        tree=ast.parse(f.read_text())
        for node in ast.walk(tree):
            if isinstance(node,ast.Constant) and isinstance(node.value,float):
                raise TypeError(f.name+' contains a float')
    algebra.run()
    require(algebra.checks==691,'identity count')
    fresh=shocks.run().encode()
    saved=Path('waves/certificates.json').read_bytes()
    actual,old=json.loads(fresh),json.loads(saved)
    require(fresh==saved,"regenerated shock records differ")
    for data in [actual,old]:
        for case in data.values():
            for field,bound in [('residuals','1e-100'),('kerr_schild','1e-100'),('difference','1e-88')]:
                for val in ([case[field]] if field=='difference' else case[field]):
                    x=arb(val)
                    require(0 in x and abs(x)<arb(bound),field)
    print('PASS 6 shocks, 108 flux residuals < 1e-100, 6 quadrature differences < 1e-88')
    print('Recomputed JSON',digest(fresh),'byte equality',saved==fresh)

def crossing():
    os.chdir(root/'coupling')
    log=subprocess.check_output([sys.executable,'-B','coupled_onsager_raw.py'],text=True)
    require('shock 221 cumulative identities' in log,'symbolic count')
    print(log,end='')
    data=Path('certificates.txt').read_bytes()
    cmd=[os.environ.get('CXX','clang++'),'-std=c++20','-pthread','-I.','-Wall','-Wextra','-Werror']
    if 'FLINT_PREFIX' in os.environ:
        p=os.environ['FLINT_PREFIX']
        cmd+=['-isystem',p+'/include','-L'+p+'/lib']
    with tempfile.TemporaryDirectory() as work:
        for mode,flags in [('release',['-O2']),('sanitize',['-O1','-fsanitize=address,undefined',
                '-ftrapv','-fno-sanitize-recover=all','-fno-omit-frame-pointer'])]:
            target=Path(work)/mode
            subprocess.run(cmd+flags+['coupled_onsager_cert.cpp','-o',target,'-lflint','-lgmp','-lmpfr'],check=True)
            rows=[]
            for i in range(16):
                p=subprocess.run([target,str(i)],capture_output=True,timeout=120)
                require(p.returncode==0 and not p.stderr,f'{mode} {i} {p.stderr!r}')
                require(p.stdout.startswith(f'shard={i} '.encode()),'order')
                intervals(p.stdout.decode())
                rows.append(p.stdout)
            require(b''.join(rows)==data,'replay differs')
            print('PASS',mode,'16/16 at 400 bits, byte equality',digest(data))
    print('PASS entropy and integral, tidal coefficients, 528 profile, 192 power, 192 Gaussian, 64 layer enclosures')
if __name__=='__main__':
    waves()
    crossing()
