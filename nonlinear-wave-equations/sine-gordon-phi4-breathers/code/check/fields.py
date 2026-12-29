from fractions import Fraction as Q
from math import comb, factorial
import os
import subprocess
def check(ok, why):
    if not ok:
        raise ValueError(why)

def negate(fn, message):
    try:
        fn()
    except ValueError as exc:
        check(str(exc) == message, "unexpected cause of negative control")
        return
    raise ValueError("missed negative control " + message)

def wedge(cap, b, c, expected):
    lam = Q(5,6)*b*b+Q(3,4)*c
    check(lam == expected, "different force")
    check(Q(5,8)*b*b+Q(9,16)*c == Q(3,4)*lam,"gradient budget")
    check(Q(4,5) <= cap <= 3 and cap*cap*lam <= Q(99,100)**2, "cap")
    # s^2 <= 18as+4a^2, evaluated at s=20a, on the increasing branch.
    check(20**2 > 18*20+4 and 6*20+3 == 123, "gap bootstrap")
    # Use pi < 22/7, cos(δ) >= 1-δ²/2 and sqrt(2)<3/2.
    delta = Q(1,50)
    sec = 1/(1-delta**2/2)
    check(Q(22,7)/(2*delta) < 9**2 and sec**2 < Q(1001,1000), "peak window")
    check(9*sec*(Q(3,2)+sec) < 30, "peak difference")
    check(3*(4*123+2)+12+1 < 10000 and 3*10+Q(3,2)*160+Q(7,2) < 10000,
          "projected error")
    eps = Q(1,10**10)
    H = Q(1,10**8)
    check(60*eps < H, "complement")
    rhs = Q(99,100)**2*(Q(1001,1000)+100*H)+90000*(3*eps+H+eps**2)
    check(rhs < Q(983,1000) < 1-H**2, "contradiction margin")
    # For 0<r<=1, bound r^(5/4) by r after reserving r^(-1/4)
    # on the only term needing that loss.
    small=Q(1,10**7)
    check(2*Q(22,7)*(Q(32,31)*(Q(3,2)+Q(32,31)))**2<100,"adaptive peak")
    check(Q(1,8)-Q(2,32)-Q(2,8*32)>0, "secant majorant")
    check(600*small+90000*(63*small+small**2)+(60*small)**2<Q(58,100)<Q(7,8),
          "adaptive contradiction")
    return rhs

def check_gap(m, eps_sq):
    check(m >= 1 and m*eps_sq <= Q(1,10**20), "subharmonic range")
    check(1-(1-Q(1,m))**2*(1-eps_sq) >= Q(1,m), "closed edge")
    check((1+Q(1,m))**2*(1-eps_sq)-1 >= Q(1,m), "open edge")

def harmonic_tests(drop_static=False, second_sign=-1):
    # Reconstruct the coefficients using real Laurent polynomials for a=cos(t).
    def product(f,g):
        ans = {}
        for i,x in f.items():
            for j,y in g.items():
                ans[i+j] = ans.get(i+j,0)+x*y
        return ans
    a = {-1: Q(1,2), 1: Q(1,2)}
    sq = product(a,a)
    shifted = {n:x*(0 if drop_static else 1) if n==0 else x*Q(second_sign,3)
               for n,x in sq.items()}
    for b,c,lam,_ in LAWS:
        coeff = 2*(2*b*b*product(a,shifted)[1]+c*product(sq,a)[1])
        radial = 4*(2*b*b*product(sq,shifted)[0]+c*product(sq,sq)[0])
        check(coeff==lam and radial==2*lam, "mode feedback")
        check(3*coeff*2/lam==6, "Euler exponent")
    # A purely angular dipole has nonzero monopole in its square.
    check(sq[0]/3==Q(1,6) and 2*sq[2]/3==Q(1,6), "angular mixing")
    check(product(sq,a)[3]*2*Q(1,6)/(-8)==-Q(1,192), "SG third row")
    a5=product(product(sq,sq),a)
    fifth=2*product(sq,{-3:Q(1,2),3:Q(1,2)})[1]*Q(-1,384)-2*a5[1]/120
    check(fifth==-Q(3,512) and 4**5*fifth==-6, "SG outer response")

LAWS=((Q(0),Q(1,6),Q(1,8),Q(14,5)),(Q(1),Q(1,2),Q(29,24),Q(9,10)),
      (Q(3,2),Q(-1,2),Q(3,2),Q(4,5)))


def signed():
    tiny=Q(1,10**9)
    check(80**2>Q('73.5')*80+12 and Q('4.5')*80+1<400, "fourth-moment translation")
    check(1-6400*tiny**2>Q(1,2) and 1-720*tiny>Q(3,4), "moment floors")
    # Multiplication by m in the two gap inequalities leaves 7/4 ± 1/(2m) − 1/(4m²).
    check(Q(7,4)-Q(1,2)-Q(1,4)>=1 and Q(3,4)*Q(8,10)>Q(1,2) and
          1-Q(9,10)**2*(1+12800*tiny**2)>Q(1,10),"low and separated blocks")
    check(7*6400<45000 and 18*6400<116000 and
          2*400+3*20**2+Q(3,4)*12800*tiny<3000,"first tests")
    check(Q(3,4)*(3*3000+3*45000+116000)+Q(3,8)*720+2<10**6 and
          Q('1.5')*(2*3000+45000)+6*80+2<10**6,"signed error")
    check(Q(1,32)-2*10**6*tiny>0 and Q(3,4)*3+10**6*tiny<3 and
          2*(3+10**6*tiny)<8, "signed positivity")
    check(6*400+12*4<5000 and
          2*tiny*4000**2+8*400*80+8*3*5000<500000, "commuted test")
    check(3*5000+3*6400+5*80+2+6<50000 and
          3*5000+(6+Q(9,2))*6400<90000,"projected cubic")
    check(Q('1.5')*(2*50000+500000)+45000+2<2*10**6 and
          Q('1.5')*(12+48)<100 and 100**2//4<10**6, "projection collection")
    check(60*400+500*4+30<30000 and Q('1.5')*60002+6*10**6<10**9,
          "peak collection")
    for b,c,lam,cap in LAWS:
        check(3*cap<=10 and lam*cap**2+10**9*cap**4*Q(3,10**10)**2<1,"signed fixed cap")
        if b:
            check(Q(1,10)<2*b*lam/3, "quartic endpoint")
    # (chi,r chi') as a two-variable linear form. Check the three coefficients of (24).
    for chi,rp in ((Q(1),Q(0)),(Q(0),Q(1))):
        div=3*chi+rp
        q=div/2-chi
        check(chi+q-div/2==0 and q-div/2==-chi and div/4-q==(chi-rp)/4, "Pohozaev")
    print("PASS signed estimates, endpoints for both quartics and weighted identity")

def peak_sine():
    lam=Q(1,8)
    check(Q(94,100)/Q("2.04")>Q(9,20) and Q(".06")/Q(".01")>4,"curvature split")
    check(Q(".98")**2*Q("1.98")/2>Q(".9"),"peak weight")
    check(Q(".9")*lam*4*Q(".98")>Q(1,3) and
          Q(".9")*lam*Q("1.8")*Q(".98")>Q(1,6),"sample penalty")
    # Mean over 2m evenly spaced signed extrema. Reduce exponents modulo 2m.
    for m in range(1,26):
        for n in range(m+1,7*m+1):
            check(((2*n)%(2*m)==0)==(n%m==0),"pair phase")
            check(((n+m)%(2*m)==0)==(n%m==0 and n//m%2==1),"signed phase")
            for r in (-2*m-n,2*m-n):
                check(abs(n)!=abs(r),"mixed gradient")
    third=Q(1,4)/6/(-8)
    correction=-2*lam*third+third/8-2*Q(5,16)/120
    check(correction==-Q(7,1536)<-Q(1,250) and
          Q(1,4)+Q(1,24)==Q(7,24)<Q(1,3),"sine endpoint")
    # Independent energy quadrature via the power series for
    # period / (2 pi) = 1 + sin²(a/2)/4 + 9 sin⁴(a/2)/64 + O(a^6).
    z=Q(1,16)
    t=-Q(1,48)/4+Q(9,64*16)
    check(2*z==lam and 2*t-3*z*z==correction,"pendulum comparison")
    print("PASS sine endpoint peak penalties, sampled phases, signed fourth-order coefficient")

from stokes import mp,reject
def tests():
 import sympy as s
 a,b,c,z,x,y=s.symbols('a b c z x y')
 v=x*(z+1/z)/2+y*(z-1/z)/(2*s.I)
 coeff=lambda val,j:s.expand(val).coeff(z,j)
 even=coeff(v*v,0)-(coeff(v*v,2)*z**2+coeff(v*v,-2)/z**2)/3
 out=s.expand(2*b*b*v*even+c*v**3)
 lam=5*b*b/6+3*c/4
 for j in [-1,1]:
  assert s.simplify(coeff(out,j)-lam*(x*x+y*y)*coeff(v,j))==0
 assert s.simplify(coeff(v*v*even,0)-5*(x*x+y*y)**2/24)==0
 assert s.simplify(coeff(v**4,0)-3*(x*x+y*y)**2/8)==0
 assert s.simplify((2*b*b*s.Rational(5,6)+s.Rational(3,2)*c)-2*lam)==0
 print('PASS symbolic phase pair, response, integrated sign and linearization eigenvalues',
       s.diff(lam*x**3,x),s.diff(lam*(x*x+y*y)*y,y).subs(y,0))
 for m in list(range(1,151))+[10**9,10**33]:
  for d in (Q(1,4*m),Q(-1,4*m)):
   for n in (m-1,m+1):assert abs(1-(1-d)*Q(n,m)**2)>=Q(1,m)
 # Translate and peak bounds, worst normalized budgets in SIGNED.
 assert 8*400*80+8*3*5000+2*4000**2*Q(1,10**9)<500000
 assert 3*50000+Q(3,2)*500000+Q(1,2)*90000+2<2*10**6
 assert Q(1,8)/4-2*Q(1,1000)>0
 for gamma,L in [(Q(14,5),Q(1,8)),(Q(9,10),Q(29,24)),(Q(4,5),Q(3,2))]:
  assert gamma*3<=10 and gamma**2*(L+Q(1,10**9))<1
  assert (1+Q(1,1000)+100*Q(1,10**8))*gamma**2*L+90000*(Q(3,10**10)+Q(1,10**8)+Q(1,10**20))+Q(1,10**16)<Q(983,1000)
 assert 10**9*Q(1,10**10)<Q(2,3)
 reject('loosen ma by factor ten in quartic budget',10**9*Q(1,10**9)<Q(2,3)*Q(29,24))
 reject('commute equal divisors at n=j=m/2',abs(Q(1,2)**2-Q(1,2)**2)>=Q(1,2))
 # Sine oscillator period by binomial integration, separately assemble the field coefficient.
 P=sum(s.binomial(2*i,i)**2*s.sin(a/2)**(2*i)/16**i for i in range(3))
 osc=s.series(1-P**-2,a,0,6).removeO()
 ep=2*Q(1,8)/192-Q(1,1536)-Q(1,192)
 assert osc==a*a/8-s.Rational(7,1536)*a**4 and ep==Q(-7,1536)<-Q(1,250)
 floor=Q(9,10)*Q(98,100)/8
 assert min(floor*4,floor*2*Q(9,20)*4)>Q(1,3)>Q(7,24)
 # Evaluate the sampled quadratic form on a complete real pair. Each test
 # input has mean square 1/2 over time. Work with exact resonant sums and
 # separately check the non-resonant geometrical sum by numerical sampling.
 for m in range(1,10):
  for n in range(m+1,4*m+1):
   vals=[mp.expjpi(mp.mpf(n)*j/m) for j in range(2*m)]
   avg=lambda f:mp.fsum(f(t) for t in vals)/(2*m)
   assert abs(avg(lambda t:t*t)-(n%m==0))<mp.mpf('1e-150')
   for angle in [mp.zero,mp.pi/2,mp.pi/7]:
    h=mp.expj(angle)
    cost=4*avg(lambda t:(t*h).real**2)+mp.mpf('0.45')*(mp.mpf(n)/m)**2*avg(lambda t:(t*h).imag**2)
    assert 2*mp.mpf('.9')*mp.mpf('.98')*cost/8>mp.mpf(1)/3
 samples=[s.pi*j for j in range(8)]
 attack1=[s.sin(2*t) for t in samples]
 attack2=[(-1)**j*s.cos(3*t) for j,t in enumerate(samples)]
 mean=sum(attack2)/len(attack2)
 reject('drop derivative test for sin(2 tau) at both peaks',8*floor*sum(t*t for t in attack1)/len(samples)>=Q(1,3))
 reject('subtract mean for signed cos(3 tau) samples',8*floor*sum((t-mean)**2 for t in attack2)/len(samples)>=Q(1,3))
 print('PASS 405 sampled real-pair tests including multiples and subharmonics')
 # Check weighted Pohozaev signs and radial Laplacian in three dimensions.
 t=s.symbols('t',positive=True);w=s.Function('w')(t);div=3*w+t*w.diff(t);q=div/2-w
 assert s.simplify(div/4-q-(w-t*w.diff(t))/4)==0
 assert s.simplify(2*(q.diff(t,2)+2*q.diff(t)/t)-5*w.diff(t,2)-t*w.diff(t,3)-4*w.diff(t)/t)==0
 reject('use strict mass coercivity at endpoint',1-(1+Q(1,10**9))*4/4>0)
 print('PASS signed gap, absorption, peak penalties, Pohozaev terms and period',osc)
def run():
    for b,c,lam,cap in LAWS:wedge(cap,b,c,lam)
    for m in (1,2,3,200,10**20):check_gap(m,Q(1,m*10**20))
    harmonic_tests()
    negate(lambda:harmonic_tests(True),'mode feedback')
    negate(lambda:harmonic_tests(False,1),'mode feedback')
    signed()
    peak_sine()
    tests()
if __name__=='__main__':run()
