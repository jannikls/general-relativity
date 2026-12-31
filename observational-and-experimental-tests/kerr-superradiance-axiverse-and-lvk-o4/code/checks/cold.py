"""Start from an analytic binding-energy estimate, with no tabulated eigenfrequency."""
from pathlib import Path
src=Path(__file__).with_name('spectrum.py').read_text().split("print('Dimensionless")[0]
exec(src)
def seed(u,m,a):
 n=m+1
 return u*(1-(u/n)**2/2-(u/n)**4*(R('0.125')+(3*n-2*m-1)/(m+R('.5')))+2*a*u**5/(n**3*(m+R('.5'))*(m+1)))
# Clear poles of the ratios up to row 12 by using a two-component continuant.
def continuation():
    alt=src.replace('range(depth,0,-1)','range(depth,12,-1)')
    alt=alt.replace("    return (b+(1+2*ingoing)*r).mid()", """    f,h=r,C(1)
    for n in range(12,0,-1):
        nextf=-(c+(n-1)*(gamma+n-1))*h
        nexth=(b+n*(beta-2*n))*h+(n+1)*(n+1+2*ingoing)*f
        f,h=(nextf/n**2).mid(),(nexth/n**2).mid()
    return (b*h+(1+2*ingoing)*f).mid()""")
    area={}
    exec(alt,area)
    return area['root']
polefree=continuation()
for name,m,alpha in [('M33',1,'.252264230386'),('M33',2,'.524621897137'),('M33',3,'.8028363671'),('M33',4,'1.08347719542'),('Ark',2,'.610905934393')]:
 u=R(alpha);a=constants(name,m)[0]
 y=seed(u,m,a)
 print(name,m,'analytic start',out(y))
 z=polefree(u,a,m,3000,40,y)
 assert abs(mismatch(z,u,a,m,6000,60))<R('1e-22')
 print('solution',out(z.real),out(z.imag))
 ref=next(r for r in rows('results/witnesses') if r['id']==name and r['m']==str(m) and r['label']=='peak')
 assert abs(z-C(R(ref['Re']),R(ref['Im'])))<R(ref['radius'])
 print('inside witness')
a,g,L,limit=constants('M33',1)
for us in ('.052','.026047233872831747','.0260','.0261','.0260565','.0260568'):
 u=R(us)
 z=root(u,a,1,65000,36,seed(u,1,a))
 w=root(u,a,1,140000,52,z)
 print('weak limit',us,out(w.imag),'relative depth difference',out(abs(z.imag/w.imag-1)),'Im/needed',out(w.imag/limit),'occupation / leading',out(48*w.imag/(a*u**9)))
 assert abs(z.imag/w.imag-1)<R('1e-6')
