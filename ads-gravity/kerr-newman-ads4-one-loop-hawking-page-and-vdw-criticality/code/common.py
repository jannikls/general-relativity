import json,sys,resource,os,hashlib,collections
from pathlib import Path
if not __debug__:
    raise RuntimeError("Certification requires Python assertions. Remove -O and PYTHONOPTIMIZE.")
counts=collections.Counter()
def check(name,residual):
    import sympy as s
    if residual!=0 and s.cancel(residual)!=0: raise ValueError((name,s.factor(residual)))
    counts[name]+=1
def finish(name,result):
    import sympy,flint
    assert flint.ctx.threads==1 and len(os.listdir('/proc/self/task'))==1
    assert 0 < resource.getrlimit(resource.RLIMIT_AS)[0] <= 1024000000
    data={'result':result,'zero_tests':dict(counts),'version':{'python':sys.version.split()[0],
        'sympy':sympy.__version__,'python-flint':flint.__version__},
        'source':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(sys.argv[0]),Path(__file__))}}
    Path(name+'.json').write_text(json.dumps(data,sort_keys=True,indent=2,ensure_ascii=False)+'\n')
    print(name,'OK',sum(counts.values()),'zero tests, peak KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
