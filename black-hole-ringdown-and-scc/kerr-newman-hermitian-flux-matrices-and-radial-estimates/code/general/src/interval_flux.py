"""Pass a certified angular interval through the radial IVPs, including negative m.
The baseline files remain byte-for-byte unchanged. Reuse the integrator via two
checked source substitutions. This also records the full input enclosure.
"""
if not __debug__:
    raise RuntimeError("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
from spectrum import *
here=Path(__file__).resolve().parent
def implement():
    src=(here/'flux.py').read_text().split('def run(path):')[0]
    start=src.index('    # Exact dyadic')
    end=src.index('    K,N,c=',start)
    assert 'L=witnesses(Q,a*w,m,30,1)[br<0].mid()' in src[start:end]
    src=src[:start]+'''    L=witnesses(Q,a*w,m,62,1)[br<0]
    assert L.rad()<R("1e-66"),L
'''+src[end:]
    assert src.count('L.str(24)')==1
    src=src.replace('L.str(24)','L.str(95)')
    env={}
    exec(compile(src,"interval variant of flux.py","exec"),env)
    return env['solve']
def run(path):
    solve=implement()
    t=time.monotonic()
    mx=R(0)
    with open(path,'x') as out:
        print("10a 10Q m pct branch lambda amplification horizon out in determinant JostTail growth",file=out)
        for ap,qp in [(5,5),(9,4),(7,7),(3,8)]:
            for m,pct,br in [(1,80,1),(2,95,1),(2,95,-1),(1,90,-1),(2,120,1),(2,-70,1)]:
                pair=[]
                for sign in [1,-1]:
                    data,err=solve(R(ap)/10,R(qp)/10,sign*m,pct,br)
                    mx=max(mx,err)
                    print(ap,qp,sign*m,pct,br,*(v.replace(' ','') for v in data),file=out,flush=True)
                    pair.append([R(x) for x in data[:2]])
                assert all(x.overlaps(y) for x,y in zip(*pair))
                print(ap,qp,m,pct,br,data[1],err.str(5),flush=True)
    print("PASS 48 interval flux tests including 32 amplified; 24 reversal pairs; max",mx.str(8))
    print("seconds",time.monotonic()-t,"ru_maxrss_native",resource.getrusage(0).ru_maxrss)
if __name__=="__main__":
    setup(sys.argv[1])
    run(sys.argv[2])
