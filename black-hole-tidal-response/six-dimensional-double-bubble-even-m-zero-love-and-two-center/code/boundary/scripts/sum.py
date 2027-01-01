"""Re-sum strict tiling, including optional 4-way refinements."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import glob,json,platform,sys
from flint import arb,ctx,fmpq
def load(filename):
    def nodup(pairs):
        assert len(pairs)==len(dict(pairs))
        return dict(pairs)
    with open(filename) as f: return json.load(f,object_pairs_hook=nodup)
def check(path,bits):
    ctx.prec=bits
    base=('T10 T11 T12 T13 T+a T+b T-a T-b J20 J21 J2h0 J2h1 outer'.split()
          +['J3%d%s'%(j,k) for j in range(4) for k in '012h'])
    assert len(set(base))==29
    for kind,lo,hi in [('dist',147681139,147681678),('alt',454789882,454790865)]:
        data={}; orig={}
        for name in sorted(glob.glob(path+'/n_'+kind+'_*.json')):
            o=load(name)
            assert len(o)==1 and not (set(data)&set(o))
            data.update(o)
            assert name.endswith('_'+next(iter(o)).replace('/','_')+'.json')
        I=J=arb(0)
        for reg in base:
            children=[reg] if reg in data else [reg+'/'+v for v in ('00','01','10','11')]
            for box in children:
                pair=data.pop(box)
                assert len(pair)==2
                a,b=map(arb,pair)
                assert a.is_finite() and b.is_finite() and not (b<0)
                I+=a; J+=b; orig[box]=pair
        assert not data
        ll=-I*3/8; gap=J*3/8; hh=ll+gap
        print("worker",bits,kind,'boxes',len(orig),'Klo',ll.str(25),'gap',gap.str(16),'Khi',hh.str(25))
        assert gap>0 and ll>fmpq(lo,10**11) and hh<fmpq(hi,10**11)
        print('contained in',lo,hi,'times 10^-11 PASS')
        json.dump(orig,open('%s-%d.json'%(kind,bits),'w'),sort_keys=True,indent=2)
if __name__=='__main__':
    for b in (256,512): check('res%d'%b,b)
