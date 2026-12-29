"""Generate and validate one independent spin."""
import os,sys,time,json,subprocess,tempfile,platform
from angular import *
from locate import locate
from forcing import compose
def fmt(r):return r.str(128).replace(' ','')
def pair(z):return fmt(z.real)+' '+fmt(z.imag)
def enc(x,d=34):
    lo,hi=x.lower()*10**d,x.upper()*10**d
    l=int(lo.lower().floor().unique_fmpz()); u=int(hi.upper().ceil().unique_fmpz())
    check(u-l<=2,'precision',x)
    return [l,u]
def data(z):return [enc(t) for t in (z.real,z.imag,abs(z),z.arg())]
def solve(spin,binaries):
    if not __debug__: raise RuntimeError('Assertions required')
    start=time.monotonic()
    def log(*s):print(spin,round(time.monotonic()-start,2),*s,file=sys.stderr,flush=True)
    ctx.prec=448;ctx.threads=1
    a=R(spin); b=(1-a*a).sqrt()
    center=locate(spin,106)
    log('located',center.str(12))
    deep=spin=='0.999' and os.getenv('KERR_STANDARD')!='1'
    w=pad(center,R('1e-110' if deep else '1e-100'))
    def eigen(z):return eig(2,a*z,76,1)[0]
    E0=eigen(center)[0]; Es=eigen(center+R('1e-36'))[0]
    Eo=eigen(pad(center,R('1.01e-9')))[0]
    EE=eigen(w)
    p,et,norm=parent_poly(EE)
    beta=float(b)
    K=62 if deep else 54
    d=eig(4,2*a*w,120 if deep else 106,K)
    projs,loss,gap=project(d,2*a*w)
    log('angles',et.str(3),loss.str(3))
    N=int(6400/(beta*float(abs(w))))
    J=int(N*.72)
    q=252 if deep else 228
    L=int(335/beta)+64
    F,major=compose(a,w,EE[0],p,et,b,L,q,projs)
    log('kernels',L,major[0].str(3),*[v[1][0].str(3) for v in F[0]],F[0][0][0][0,0].str(8))
    with tempfile.TemporaryFile(mode='w+') as f:
        print(N,K,L,J,fmt(a),pair(center),*[pair(x) for x in (E0,Es,Eo,EE[0])],file=f)
        print(fmt(gap),fmt(loss),*map(fmt,major),*[pair(projs[t][3]/norm) for t in range(3)],file=f)
        for k in range(K):
            print(pair(d[k][0]),pair(projs[k][2]),file=f)
            for channel in F:
                for mat,er in channel:
                    print(fmt(er[k]),' '.join(pair(mat[k,j]) for j in range(L)),file=f)
        outputs=[]
        if os.getenv('KERR_KEEP_INPUT'):
            import shutil
            f.seek(0)
            with open('input'+spin,'w') as stream: shutil.copyfileobj(f,stream)
        for binary in binaries:
            f.seek(0)
            out=subprocess.check_output(['./'+binary,os.environ.get('RADIAL_THREADS','1')],stdin=f)
            outputs.append(out)
            import hashlib
            log(binary,'stdout',hashlib.sha256(out).hexdigest())
            log(binary)
        check(len(set(outputs))==1,'release/sanitizer disagreement')
    v=list(map(R,out.decode().splitlines()))
    check(len(v)==16,'length')
    numbers=[C(x,y) for x,y in zip(*[iter(v)]*2)]
    log('spherical direct',numbers[0].str(42))
    log('widest radius',max(mag(z.rad()) for z in numbers).str(6))
    row={'spin':spin,'N':N,'J':J,'K':K,'L':L,'q':q,'w':data(w)}
    for basis,(x,y) in zip(('Y','S','S5','S6'),(numbers[:2],numbers[2:4],numbers[4:6],numbers[6:])):
        if os.getenv('KERR_GRID_ONLY')=='1' and basis in ('S5','S6'):continue
        for label,z in zip(('dir','mix','total'),(x,y,x+y)):
            row[basis+'_'+label]=data(z)
            row[basis+'_psi_'+label]=data(8*z/w**2)
    return json.dumps(row,sort_keys=True,separators=(',',':'))
if __name__=='__main__':print(solve(sys.argv[1],sys.argv[2:] or ['cert']))
