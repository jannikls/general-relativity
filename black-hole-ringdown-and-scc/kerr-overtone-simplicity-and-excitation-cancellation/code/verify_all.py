"""Recompute all proof obligations. Run from this directory."""
if not __debug__: raise RuntimeError("Proof requires assertions. Remove -O")
from cover import *
from bridge import bridge
import band,rectangle,algebra,ast
from multiprocessing import Pool
def table(file,fields,data):
    with open(ROOT/file,'w') as f:
        writer=csv.writer(f)
        writer.writerow(fields)
        writer.writerows(data)
def test(k):
    try:return sample(k)
    except Exception as e:raise RuntimeError('sample '+str(k)+' '+str(e)) from None
def run():
    for name in ['core','band','models','chain','cover','points','scatter','samples','bridge','rectangle','algebra','verify_all']:
        for node in ast.walk(ast.parse((ROOT/(name+'.py')).read_text())):
            if isinstance(node,ast.Constant):assert not isinstance(node.value,(float,complex))
            if isinstance(node,ast.Call) and isinstance(node.func,ast.Name):assert node.func.id not in ('float','complex')
    print("python-flint",flint.__version__,flush=True)
    algebra.run()
    ctx.prec=860
    X=points.ep()
    bridge(X)
    ctx.prec=128
    with Pool(10) as p:
        raw=p.map_async(audit,range(8),chunksize=1)
        vals=p.map_async(test,spins,chunksize=1)
        additional=p.map_async(band.bandvalue,band.nodes+band.extra,chunksize=1)
        traces=joint(raw.get())
        table('panels.csv',['left_units','right_units']+['w%d_%s'%(i,j) for i in range(8) for j in ('real','imag')]+['gap56'],traces)
        seq=vals.get()
        assert [x[0] for x in seq]==spins
        table('excitation.csv',['a_millionths']+[k+'_'+v for k in ['w5','w6','B5','B6','sum'] for v in ['real','imag','abs']]+['gap'],seq)
        print(len(seq),'pairs of validated factors',flush=True)
        for k in [840000,897000,897667,899000,900000,960000]:
            row=seq[spins.index(k)]
            print(k,*row[7:],flush=True)
        y=seq[spins.index(897000)]
        assert R(y[16])<R('.066675')
        row=seq[spins.index(900000)]
        assert R(row[9])>6 and R(row[12])>7 and R(row[15])<1
        for i,k in [(9,899000),(12,900000)]:
            v=seq[spins.index(k)]
            assert all(R(v[i])>R(y[i]) for y in seq if y!=v and 880000<=y[0]<=915000)
        refined=additional.get()
        rows=band.continuous(refined)
        table('bandnodes.csv',['a_ten_millionths']+[k+'_'+v for k in ['w5','w6','B5','B6','sum'] for v in ['real','imag','abs']]+['gap'],refined)
        table('continuous.csv',['left_1e7','right_1e7']+[k+'_'+v for k in ['B5','B6','sum'] for v in ['real','imag','abs']]+['gap56'],rows)
        ctx.prec=128
        rectangle.count(p)
    print("VERIFIED")
if __name__=='__main__':run()
