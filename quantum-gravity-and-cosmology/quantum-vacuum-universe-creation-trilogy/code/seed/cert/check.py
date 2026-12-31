"""Offline transcript audit and 130-digit Decimal cross-check without a compiler."""
from decimal import Decimal as D, localcontext
import json
from math import comb, factorial
from pathlib import Path
import sys

sys.dont_write_bytecode = True
import settings as run

HERE = Path(__file__).resolve().parent


def require(test, name):
    if not test:
        raise ValueError(f"Arb evidence failed at {name}")


def audit(raw):
    rec = json.loads((HERE / "receipt.json").read_text())
    require(rec["inputs"]["engine.cpp"] == "06be6a03d534e7e4963625ccc9caef1d4ac4bedb972ccdd3dd7f57082eab6723", "source hashes")
    require(set(rec["hosts"]) == set(run.HOSTS) == {"x86a", "x86b"}, "hosts")
    require(len({x["hostname"] for x in rec["hosts"].values()}) == 2, "independent hosts")
    for host in rec["hosts"].values():
        require(host["system"] == "Linux" and host["arch"] == "x86_64", "platform")
        require(host["compiler"].startswith("g++ ") and host["env"] == run.ENV, "compiler")
        require(host["source"] == rec["inputs"]["engine.cpp"], "source")
        require(set(host["builds"]) == {"release", "sanitized"}, "both modes")
        for mode, build in host["builds"].items():
            require(build["command"] == run.commands()[mode], "build command")
            require(set(build["runs"]) == {"256", "512"}, "precisions")
            for calc in build["runs"].values():
                require(calc["flint"].startswith("3.") and calc["threads"] == 1, "FLINT")
                require(calc["rejected"] == run.MUTATIONS and len(calc["rejected"]) == 12,
                        "all rejections")
                require(calc["ledger"] == run.digest(raw), "ledger digest")


def pi():
    def atan(n):
        return sum((-1)**i / D((2*i+1)*n**(2*i+1)) for i in range(115))
    return 16*atan(5) - 4*atan(239)


# Independent polynomial calculation. All coefficients are univariate and nonnegative.
N = 9


class Series:
    def __init__(self, x):
        if isinstance(x, Series):
            self.c = x.c
        elif isinstance(x, (list, tuple)):
            self.c = tuple(map(D, x)) + (D(0),) * (N-len(x))
        else:
            self.c = (D(x),) + (D(0),) * (N-1)
        require(len(self.c) == N, "series length")

    def __add__(self, other):
        return Series([a+b for a, b in zip(self.c, Series(other).c)])

    __radd__ = __add__

    def __mul__(self, other):
        b = Series(other).c
        return Series([sum(a*y for a,y in zip(self.c,b[i::-1])) for i in range(N)])

    __rmul__ = __mul__

    def __pow__(self, n):
        y = Series(1)
        for _ in range(n):
            y = y*self
        return y

    def substitute(self, x):
        return sum(a*x**i for i,a in enumerate(self.c))

    def derivative(self):
        return Series([i*t for i,t in enumerate(self.c) if i])


def tensor():
    z = Series([0,1])
    div = D(8)/7
    b = Series([1]*N)
    f = 1 + z*b*D('.125')
    I = Series([div**(j+1) for j in range(N)])
    q = Series([0,div]+[div**j/(8*j) for j in range(2,N)])
    lag = Series([D('.56')]+[2*(D(1)/j+D(1)/7)*div**j for j in range(1,N)])
    u = sum((2*z+z*z)**k * (D(comb(2*k,k))/(4**k*(2*k-1))) for k in range(1,N))
    cart = 1 + 2*((1+z)*b.substitute(u))**2

    def advect(start, j):
        if j:
            return advect(f*start.derivative(), j-1)
        return start.c[0]

    def compose(start, order):
        return sum(q**k * (advect(start, order+k)/factorial(k)) for k in range(7))

    a, p, pp = [compose(b, j) for j in range(3)]
    y = f*b*(lag+2*D(2).ln())
    c = (D(1)/3+z*b*D('.0625'))*I**2
    d = I*(D(1)/6)
    dc = b*(I**2+4*c*I)
    dd = b*I**2

    def norm(s):
        coeffs = (cart*s.substitute(u)).c
        return (sum(D(16*comb(j+2,2))*(factorial(j)*v)**2 for j,v in enumerate(coeffs[:7]))).sqrt()

    def mass(w):
        t, pt = compose(y,0)+p*w, compose(y,1)+pp*w
        return b**3*(dc*p*a+c*(pt*a+p*t))+b**4*(dd*a*a+2*d*t*a)

    # Evaluate the affine log dependence at log r = 0 and 1 before taking norms.
    fixed = mass(lag)
    growth = Series([x-y for x,y in zip(mass(lag+2).c,fixed.c)])
    h, h0, h1 = norm(b**3*a*(c*p+b*d*a)), norm(fixed), norm(growth)
    shell = 8*(pi()*div).sqrt()
    return dict(H6_single=h, H6_mass_constant=h0, H6_mass_log=h1, H6_shell=shell,
                H6_L1_single=shell*h, H6_L1_mass=shell*(h0+(1+D(2).ln())*h1))


def expected():
    t = D(1)/65536
    gap = 1 - t/50
    v = D(3)/4*(D(79)/80)**2
    hf = lambda p: (D(p)/(4*p+1)).sqrt()*(1-D(1)/(8*p+2))
    beta = (D(101)/3).sqrt()*D(-60).exp()
    values = dict(tortoise_jacobian=D(8)/7,
                  delay_offset=2*((D(8)/7).ln()+D(1)/7),
                  delay_integral=D("2.56"), flat_cubic=-D(1)/3, flat_quartic=D(1)/6,
                  flat_amplitude=D("0.5"), inverse_jacobian_sample=D(11)/12,
                  inverse_second_sample=D(11)/216, omitted_coefficient=-D(11)/648,
                  V_mass_constant=2+D('.375')*(2/D(1).exp()+D('.56')),
                  kernel_bound=D(1)/16, kernel_mass_bound=D(10)/7,
                  wave_bound=D(32)/15,
                  wave_mass_bound=(4*D(2).ln()+D('1.12')+D(320)/105)*16/15,
                  profile_value_min=D(11)/15,profile_slope_min=D(47)/60,
                  profile_defect_min=D(11*47)/(15*60*54))
    values.update(tensor())
    values.update(g_upper=(4*t/3).exp()/gap,br_factor=D(16)/3+D('.16')/gap,
                  brr_factor=28,DH_factor=12,DHr_factor=74,
                  H_improved_ratio=D('0.125')+320*t,Hr_improved_ratio=D('.25')+D(11840)*t/3,
                  V80=v,R80_cap=D(160)/79,compactness_R3=3*v,R3_mass_floor=D('1.5'),
                  R3_ball_mass=27*v/6,Hc_min=hf(20),Hc_max=hf(25),
                  ingoing_min_R3=3*hf(20)-1,V8=D(147)/256,wall_gap=D(299)/1024,
                  wall_excursion=D('.375')*D('1.5').sqrt()*D(10).ln(),
                  field_after_drop=D('1.5').sqrt()*(D(80).ln()-pi()/2),
                  field_saturation=(2*pi()).sqrt(),inverse_growth_upper=beta,
                  light_lower=2-2*beta,H0_light_margin=(D(6)/7-beta)/(8*101**2)-beta)
    front_mass = D(".288")*(-D(25)/3).exp()
    eta = D(-29).exp()
    H0 = (D(".75")/(3*(1-eta)**2-4*eta)).sqrt()
    sigma = D(-60).exp()
    R = 2-sigma
    def normalized_z(t):
        y = R+t*sigma/100
        return (y-R**3/4-D(11)/12*(y**3-R**3))/sigma
    values.update(front_enclosed_mass=front_mass,
                  front_rate=2*front_mass/9-181*D(-40).exp(),
                  front_defect=D(-70).exp()/30000000,
                  early_H_cap=H0, early_P_cap=(8*eta).sqrt()*H0,
                  early_force=(1-D("-1.5").exp())/300-D(".001"),
                  extreme_light_margin=R-2*((1+sigma/400)/(1-sigma/5)).sqrt()*(1-sigma),
                  extreme_Z_lo=normalized_z(19), extreme_Z_hi=normalized_z(21))
    return values


def main():
    raw = (HERE / "ledger.tsv").read_bytes()
    audit(raw)
    with localcontext() as context:
        context.prec = 130
        scalar = expected()
        require(scalar["H6_L1_single"] < 188*10**8 and scalar["H6_L1_mass"] < 858*10**9,
                "H6 limits")
        require(D("1.5").sqrt()*D(80).ln() - D(3).sqrt()*pi()/2 > scalar["field_saturation"],
                "joint derivative cutoff")
        lines = raw.decode("ascii").splitlines()
        require(len(lines) == len(scalar) == 55, "row count")
        for line, (label, value) in zip(lines, scalar.items()):
            name, n, bits = line.split("\t")
            require(name == label and bits == "192" and abs(value*2**192-int(n)) < 1, label)
    print("PASS 55 enclosures by independent 130-digit Decimal, 8 remote runs, 96 rejections recorded")


if __name__ == "__main__":
    main()
