"""Generate interval-checked nodes for the area and density curves."""
import sys
import kernels as a
from kernels import R

a.setup(int(sys.argv[1]))
off = a.spec("60", "NO")
critical, area = a.solve("60", "NO", "H", 4)
def point(kind, *numbers):
    out = []
    for value in numbers:
        s = f"{float(value.mid()):.8f}"
        assert abs(R(s)-value) < R("1e-7")
        out.append(s)
    print(kind, *out)

for i in range(101):
    B = R(i+50)/1000
    v = [a.evaluate("H", off, 4, B, m, a.lam)[0] for m in (critical, R("4.5"))]
    point("TOUCH", B, *v)

# At z >= 69 the uniform winding estimate is used in place of cancellation.
J = {s: a.kernel(R(0),s)[0] for s in ("Q","H")}
def single(z,s):
    if z < 69:
        return a.kernel(z,s)[0]
    return R(0, (4*J[s]*(-(2*a.pi*z).sqrt()).exp()).upper())
def difference(B,m):
    delta = -4*(J["Q"]-J["H"])
    for offset in off:
        z = (m*m+offset)*B/(4*a.pi)
        delta += 4*(single(z,"Q")-single(z,"H"))
    return delta

for i in range(181):
    t = R(i)/30-3
    B = (R(10).log()*t).exp()
    point("GAP",t,difference(B,R(1)),difference(B,R(4)))
for i in range(121):
    x = R(40+i)/80
    point("HISTORY",x,*[((-3*(1+p+q))*x.log()+3*q*(x-1)).exp()
                        for p,q in [(R("-.75"),R("-.8")),(R("-.752"),R("-.86"))]])
