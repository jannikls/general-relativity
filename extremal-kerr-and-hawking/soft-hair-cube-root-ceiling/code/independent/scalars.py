from flint import arb as R,ctx
ctx.prec=220
p=R.pi()
U=4*R(3).sqrt()*p*((8*R('1.5').exp()/p)**2).root(3)
a=R('.11');z=R('1.22')
e=(1-(1-4*a*(1-a)*(1-(-z*z).exp())).sqrt())/2
disk=(-e*e.log()-(1-e)*(1-e).log())*(16/(8*p.sqrt()*a*z)**2).root(3)
assert disk>R('.46790279') and R('110.3295168')<U<R('110.329517')
print('baseline',disk,U,U**(-3))
print('Kerr cap',R(2).root(3)*R('6.18531119'))
b=R('1.02e45')/R('.98').sqrt(); f=(b*b/16).root(3)
eps=R('1.5e-7'); k=R('.00015'); w=1-(2-R(2).sqrt())*eps
s=k*k/50
base=(1+eps)*w*w
A=(R('1e45')/base).root(3)
assert A>10**15
assert 2*(3*p/4)**2<12 and 4*((3*p)**2+(3*p/4)**4)<500
quad=1+R(120)/22500**2+R(1000)/22500**4
assert quad<(1+eps)**2 and k*A*eps>22500
hi=(base*base).root(3)/(1-eps)**2
low=R(16).root(3)*(s*(3-s.log())+k*k/(4*p)*(3+(16/s/k**4).log()/2))
lo=R('1.53795');gap=R('1e-48')
mult=hi*(1+gap/(lo*f))+low/lo
print('b f A_min norm2',b,f,A,quad)
print('high low finite uniform',hi,low,mult,hi/(1-low/lo))
assert R('1.00000039')<mult<R('1.00000040') and hi/(1-low/lo)<R('1.00000040')
print('REJECT .39 ppm with proposed allowances')
print('Poisson return factor', (b/R('1e45')).root(3)**2*(1+gap/(R('1.41635')*f))+R('.007')/R('1.41635'))
lam=R('.04')/b.root(3)
T=R('1e65')
assert lam-R('2.2')/T.root(3)>R('1e-17') and lam>R('4.4')/T.root(3)
assert R('5.52106')<R('2.2')*R(16).root(3)
t=R('1e-120')
grid=2*t*(1-t.log())+R('2.2')*((t*b)**2).root(3)+120*R('1e-317').root(5)+15*R('1e-326').root(5)+R('1e-100')
print('tail slope floor',lam,'grid gap allowance',grid)
assert grid<R('2.24430e-50')
d=R('.0019');g=R('1.00000040')
chord1=(((1+d)**2).root(3)/g-1)/d
chord2=(1-((1-d)**2).root(3)/g)/d
print('chords',chord1,chord2)
assert (1-d)*b>10**45 and R('.66624')<chord1<chord2<R('.66709')
for x,l in [('4.65461','1.53795'),('5.52106','1.41635')]:
    u=R(x); l=R(l)
    print(x,'bracket ratio',u/l,'f*upper',u*f,'exp',1/u**3,'kerr',1/(2*u**3),'scaled price',R('.66709')*u/R(16).root(3))
    for label,y in [('baseline stipulated','110.3295168'),('baseline safe','110.329517'),('baseline exact',U),('cap','6.18531119'),('Poisson corrected','5.52106')]:
        print('factor',label,(R(y)/u)**3)
# Sharp obstruction to halving the geometric cost. For K cells, mean loss >=1/K.
for k,c in [(R('113.5'),R('16.25')),(R(92),R('2.5'))]:
    eta=R('1.00001')
    ratio=1+k*eta*p/(3*c)
    # exact vMF angular A>=1-1/kappa. Log correction >-1e-20 by b'>1e23.
    shortfall=ratio.log()-(1+k*eta*p/(6*c)).log()-(ratio-1)/ratio+k/(ratio*eta*c)*(1-1/(k*10**24))-R('1.1e-10')
    assert shortfall>R('.5') and k*10**24/ratio>10**23
    print('strict averaged divergence excess per primary mark >',shortfall)
# two tail envelopes, low-sine and analytic allowances
assert 40*R(-31).exp()*99<R('1e-9')
for q in (12,14):assert R(680)/q**13<R('1e-10')
assert R('1e-12')*(1+R(10**72+1).log())<R('1e-8')
assert R('1.00001')/(p*p*R('.01545')*R(-1).exp()*(72000/(256*R('1.00001'))).sqrt())<20
assert R('1.00001')/(p*p*R('.29')*11/12*R(-1).exp()*(92/(256*R('1.00001'))).sqrt())<13
# Uniform pulse, exact sine kernel. x=cos(theta), only n=1 remains on full interval.
print('full pulse',p*p/8,'J',2*(R(1)-R(1)/4))
assert p*p/8>1 and p*p/8<R('1.5')
for r in [2,10,1000,10**6]:
    # centered support |x|<=1/r, numerator in [2(1-r^-2),2]
    lower=R('1.5')+(1-R(1)/r**2).log()
    print('centered T/tau',r,'L_I minus log window in',lower,'to 1.5')
    if r>=10:assert lower>R('1.48')
# A spike carrying .99 of the mass in a central .01 fraction of a full-length profile.
assert R('.99')**2*(R(100).log()+R('1.5')+R('.9999').log())>5
print('REJECT sharp inverse-time cutoff, 1.48 uniform constant and 1.5 for general shapes')
# Uniform first mark lower bound conditional on cell, in the varying dipole domain.
for h,c in [(R('113.5'),R('16.25')),(R(92),R('2.5'))]:
    htag=(2*h/(R('1.00001')*c)).log()-1
    claim=(1+R('1.00001')*p*h/(6*c)).log()+R('1e-10')
    print('one uniform mark given tag, MI lower and rejected half-cost',htag,claim)
    assert htag>claim
print('Scaled slope lower bound',R('.66624')*lo/R(16).root(3))
assert R('.66624')*lo/R(16).root(3)>R('.40662')
assert R('.66709')*R('4.65461')/R(16).root(3)<R('1.23224')
