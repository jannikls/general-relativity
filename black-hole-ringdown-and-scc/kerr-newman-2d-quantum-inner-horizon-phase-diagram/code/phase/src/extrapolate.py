from flint import ctx,arb
import re
ctx.prec=256
ctx.threads=1
def series(file):
    for line in open(file):
        if line.startswith("a="):yield arb(re.search(' C=(\\S+)',line)[1])
q1,q2=arb('.03'),arb('.05')
g=1-arb('.99')**2
ref=sum(arb(re.search(r'avg=(\S+)',line)[1]) for line in open("samples.txt") if 'a=0.99 Q=0 ' in line)
print("separable",ref.str(16))
def combination(a,b):
    # intercept of (g-Q^2)C in Q^2, divided by g
    intercept=((g-q1*q1)*a*q2*q2-(g-q2*q2)*b*q1*q1)/((q2*q2-q1*q1)*g)
    print("C03",a.str(12),"C05",b.str(12),"C0",intercept.str(12),"percent error",(100*(intercept/ref-1)).str(10))
v=list(series("extendedK.txt"))
for i in range(len(v)//2):
    print("LM",7+i)
    combination(*v[2*i:2*i+2])
# cross.cpp uses the full sum harness, which applies the angular prefactor
# a second time. Remove the duplicate prefactor from the printed result.
def pref(q):
    d2=g-q*q
    return (2*(1-d2.sqrt())-q*q)/(4*arb.pi()**2*d2)
x,y=series("cross.txt")
print("independent contraction with one prefactor restored")
combination(x/pref(q1),y/pref(q2))
