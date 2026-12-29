import sys
if sys.flags.optimize:
    raise SystemExit("Verification requires unoptimized Python. Refusing -O and -OO.")
"""Exact algebra check of the expression bodies in the pinned native source.
The numeric interval and coefficient implementations are checked separately.
"""
import ast,sys,re,hashlib
import sympy as S
from pathlib import Path
src=Path(sys.argv[1] if len(sys.argv)>1 else Path(__file__).resolve().parent)
def read(name,expected):
    data=(src/name).read_bytes()
    if hashlib.sha256(data).hexdigest()!=expected:raise RuntimeError('unevaluated input')
    return data.decode()
cpp=read('ori_piran_cert.cpp','ab342bd353be74d32718d464c654bacccfc48a110cd3a615f74a2ec7b8e93778')
py=read('ori_piran_matched_raw.py','c59119d70907531807a56270df7c814448567ced7b199a5331c1c1f7cfc02427')
def verify(label,*terms):
    for j,x in enumerate(terms):
        if S.expand(S.together(x).as_numer_denom()[0])!=0:raise ValueError((label,j,S.factor(x)))
    print('PASS',label,len(terms),flush=True)
wave=next(e for e in ast.parse(py).body if getattr(e,'name','')=='wave')
wave.body=wave.body[:next(i for i,e in enumerate(wave.body) if isinstance(e,ast.Assign) and getattr(e.targets[0],'id',None)=='rows')]
env=dict(S=S)
exec(compile(ast.Module(body=wave.body,type_ignores=[]),'polar','exec'),env)
def var(k):return S.Symbol(k)
def rows(section,env):
    # Restricted syntax of these two specific blocks only.
    txt=section.replace('for(int j=0;j<5;j++){','LOOP;').replace('\n    }','\nEND;')
    txt=txt.replace('for(auto& i:sp)i=f*i','sp=[f*i for i in sp]')
    loop=False
    for cmd in txt.split(';'):
        cmd=cmd.strip()
        if not cmd:continue
        if cmd in ('LOOP','END'):
            loop=cmd=='LOOP'
            continue
        decl=cmd.startswith(('E ','B '))
        cmd=re.sub('^(E |B |Line |W |array<Line,5> |Grid )','',cmd)
        cmd=cmd.replace('Line{','{').replace('{','[').replace('}',']')
        for line in cmd.split(',') if decl else [cmd]:
            for i in range(5 if loop else 1):
                env['j']=i
                exec(line,env)
    return S.Matrix(env['R'])
q,z,s,a,h,m,L,H,da,dN,n=[var(i) for i in 'q z s a h m L H da dN n'.split()]
xi=q*z
Y=S.Matrix(env['y'])
K,B,C,M,P=Y
rhs=S.Matrix([B,env['sk']/(1-z),M,env['sc']/(1-var('xi')),env['sp']])
u=S.diag(*[(s+i)*L-s for i in (2,2,4,4,3)])
f=var('f')
e=dict(t=z,l=L,q=q,g=1+q,a=a,m=m,n=n,h=h,H=H,da=da,dN=dN,s=s,ff=f,J0=f/(1-z))
chunk=cpp[cpp.index('    E s(rate)'):cpp.index('    for(int i=0;i<N;i++)step(first,i);')]
native=rows(chunk.replace('s(rate),','').replace('c.f','ff').replace('c.J','J0'),e)
verify('matrix() all coefficients',*(native-f*(rhs.subs(var('xi'),xi)-u*Y).jacobian(Y)))
x=var('xi')
U=var('u')
rho=var('density')
e=dict(u=U,xi=x,a=a,s=s,density=rho)
chunk=cpp[cpp.index('    B q=xi*u'):cpp.index('    for(auto &x:R)')]
outer=rows(chunk,e)
if 'for(auto &x:R)x[2]=x[2]-x[3];' not in cpp:raise RuntimeError('J basis')
outer[:,2]-=outer[:,3]
F=(1+x*U*a)/(1+x*U)
delt=U*(2*F-(1+x*U)*rho/(1-a))/(1-U)
verify('exterior mass and density',e['m']-delt,e['dd']-rho*(2-(1+x*U+2*x*U*a)*e['N0']))
N=e['N0']
# x and u move inversely, keeping q fixed.
verify('exterior derivative',N.diff(a)*e['da']+N.diff(rho)*e['dd']+
       2*e['l']*(x*N.diff(x)-U*N.diff(U))-e['dN'])
repl={q:x*U,z:1/U,h:e['h'],H:e['H'],m:e['m'],L:e['l'],da:e['da'],dN:e['dN'],n:e['n']}
change=S.eye(5)
change[3,2]=1
analytical=(1-x)*change*(rhs+(S.eye(5)*u[2,2]-u)*Y).jacobian(Y)*change.inv()
verify('generator() all coefficients',*(outer-analytical.xreplace(repl)))
