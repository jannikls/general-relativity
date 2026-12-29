"""Generate the convergence test, changing the centre chart to x=z/(1+3z)."""
from trials import D, threshold
from pathlib import Path
src=Path('shoot.cpp').read_text()
for old,new in [
    ('end/(1+end)','end/(1+3*end)'),
    ('?x/(1-x)','?x/(1-3*x)'),
    ('2*L*(1-x)','2*L*(1-3*x)'),
    ('2*x*(1-x)','2*x*(1-3*x)'),
    ('R("1e14")','R("1e38")')]:
    assert src.count(old)==1
    src=src.replace(old,new)
Path('focused.cpp').write_text(src)
def cases():
    yield D(0),282,'s',7
    for q in (D('1e-10'),D('.00001'),D('.00014'),D('.005'),threshold,D('.0106')):
        yield q,282,'s',7
    for q in (D('.00001'),D('.00014'),D('.005'),threshold,D('.0106')):
        for sign in (-1,1):
            if q==D('.0106') and sign==1:continue
            yield q+sign*D('1e-9'),140,'s',5
    yield D(0),160,'s',5
Path('focused.trials').write_text(''.join(f"{i} {q} {n} {act} {iterations}\n" for i,(q,n,act,iterations) in enumerate(cases())))
