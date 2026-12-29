"""Lobatto nodes, spin = tanh(t), t=(1+x) log(1999)/4."""
from run import *
from pathlib import Path
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions required')
    j=int(sys.argv[1])
    ctx.prec=448
    x=(R(j)/33).cos_pi()
    a=((1+x)*R(1999).log()/4).tanh()
    spin=fmt(a)
    check(R(spin).contains(a),'spin serialization')
    # Use the deep settings, including the safer binomial kernel inversion, near a=1.
    source=Path('run.py').read_text()
    source=source.replace("spin=='0.999'", "a>R('0.989')").replace('center=locate(spin,106)',"center=locate(a,116)")
    source=source.replace('u-l<=2','u-l<=10**7')
    loc=Path('locate.py').read_text().replace('a>.99999','a>.982')
    ns={'__name__':'spin_solver'}
    exec(source,ns)
    exec(loc.replace('(62,digits)','(74,digits)'),ns)
    row=json.loads(ns['solve'](spin,['release','sanitize']))
    row.update(node=j,degree=33)
    print(json.dumps(row,sort_keys=True,separators=(',',':')))
