"""Generate and validate the native output before reading any proof data."""
from cases import cases
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
from certificate import end,arb,records
from profile import close
def job(args):
    binary,n,l,label,x,r=args
    path=Path(f'balls/{n}_{l}_{label}.ball')
    result=subprocess.run([binary,str(n),str(l),str(x),str(r)]+(['pair'] if label=='pair' else []),
                          stdout=subprocess.PIPE,check=True)
    path.write_bytes(result.stdout)
def run(binary):
    Path('balls').mkdir(exist_ok=True)
    jobs=[]
    for n,l,m,d in cases():
        for label,x,r in [('lo',m-d,0),('hi',m+d,0),('pair',m,d)]:
            jobs.append((binary,n,l,label,x,r))
        if (n,l)==(16,2):jobs.append((binary,n,l,'range',m,d))
    with ThreadPoolExecutor(max_workers=9) as pool:
        for i,_ in enumerate(pool.map(job,jobs),1):
            if i%15==0:print('Native jobs completed',i,flush=True)
def evaluate(binary):
    table=['denominator,ell,lower,upper,det_lo,det_hi,weyl0_lower,weyl4_lower']
    def pretty(a):return a.str(10)
    for n,l,m,d in cases():
        a,_,e=end(n,l,'lo',arb(str(m-d)))
        b,_,h=end(n,l,'hi',arb(str(m+d)))
        assert a<0<b and arb(str(m+d))<arb(3)/25
        lines=records(Path(f'balls/{n}_{l}_pair.ball').read_text(),'pair')
        x,y=[list(map(arb,line.split('|'))) for line in lines]
        assert 0<x[0]<y[0]<1
        bounds=[]
        for i in [1,2]:
            determinant=x[i]*y[i+2]-x[i+2]*y[i]
            norm=max((abs(x[j])+abs(y[j])).abs_upper() for j in (i,i+2))
            bound=(abs(determinant)/norm).abs_lower()
            assert bound>arb(1)/10**12
            bounds.append(bound)
        print(n,l,'det',pretty(a),pretty(b),'max tail',max(v.abs_upper() for v in e+h).str(4),
              'two-radius bounds',*map(pretty,bounds))
        table.append(','.join([str(n),str(l),str(m-d),str(m+d),*map(pretty,[a,b,*bounds])]))
        if (n,l)==(16,2):
            lam=arb(str(m),str(d))
            _,cols,_=end(n,l,'range',lam)
            mix=-cols[0][1]/cols[1][1]
            assert -arb(162)/1000<mix<-arb(161)/1000
            print('Full bracket shear/scalar seed ratio',mix.str(18))
            data=subprocess.check_output([binary,'16','2',str(m),str(d),mix.str(70)],text=True)
            Path('balls/profile.ball').write_text(data)
            lines=records(data,'profile')
            assert lines[-19].split()[0]=='3.6.0'
            close(lines,mix,lam)
            samples=['z,abs_scaled_Psi0,abs_scaled_Psi4']
            for row in lines[:-19]:
                if row.startswith('cover|'):
                    _,p0,p4=map(arb,row.split('|')[1:])
                    assert p0<-arb(3)/4 and p4<-arb(3)/20
                    continue
                z,a0,a4,b0,b4=map(arb,row.split('|'))
                vals=[z,-(a0+mix*b0),-(a4+mix*b4)]
                assert vals[1]>arb(1)/4 and vals[2]>arb(1)/20
                samples.append(','.join(x.str(16) for x in vals))
            assert len(samples)>300
            print('Closed center and mesh intervals, samples',len(samples)-1)
            Path('profile.csv').write_text('\n'.join(samples)+'\n')
    Path('spectrum.csv').write_text('\n'.join(table)+'\n')
