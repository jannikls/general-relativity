"""Inject one coefficient error in memory. Expect a specific polynomial mismatch."""
if not __debug__:
    raise RuntimeError("verification requires assertions enabled")
import io
from contextlib import redirect_stdout
from pathlib import Path
def run(filename,old,new,expected):
    path=Path(__file__).with_name(filename)
    src=path.read_text()
    assert src.count(old)==1,old
    try:
        with redirect_stdout(io.StringIO()):
            exec(compile(src.replace(old,new),str(path),'exec'),{'__name__':'__main__'})
    except AssertionError as exc:
        label,poly=exc.args[0]
        assert label==expected and poly and poly!='0',(label,poly)
        print(filename,old,'->',new,'REJECTED at',label,'residual prefix',poly[:75])
        return
    raise AssertionError('survived '+old)
for old,new,label in [
    ('4*R*i for i','3*R*i for i','signed current'),
    ('2*g0*R*h*l','3*g0*R*h*l','dipole'),
    ('X+h*c*a','X-h*c*a','full W^2'),
    ('g0*X-4*R*l*h','g0*X-3*R*l*h','twist'),
    ('a=2*s-U','a=3*s-U','mass'),
    ('s**2*e*(U-s*V','s**2*e*(U+s*V','full W^2'),
    ('-2*d*W*(1+s**2)','-2*d*W*(1-s**2)','full W^2')]:
    run('bolts.py',old,new,label)
for old,new,label in [
    ('4*Q*(Q**2+d)','5*Q*(Q**2+d)','GRS auxiliary function'),
    ('+G*G0*S*T','-G*G0*S*T','GRS full AD'),
    ('conjugate(V)/8','conjugate(V)/7','projected determinant SOS')]:
    run('reduction.py',old,new,label)
