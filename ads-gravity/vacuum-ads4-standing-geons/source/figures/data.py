if not __debug__: raise SystemExit('Refusing optimized Python (-O/-OO)')
"""Generate the plotted curves and marker coordinates from the code archive."""
from fractions import Fraction as Q
import re,sys,zipfile
with zipfile.ZipFile(sys.argv[1]) as z:
    inp=z.read('cubic/input.inc').decode()
    data=z.read('cubic/certificate.txt').decode()
a=[1,Q(1,4),0,0,0,0]
b=[0]*6
d=b.copy()
jobs=[]
N=[]
for line in inp.splitlines():
    p=line.split()
    if p[0]=='term':
        i,j,k,l=map(int,p[1:5])
        t=Q(p[-1])
        jobs.append((i,j,k,l,t))
        b[i]+=a[j]*a[k]*a[l]*t
    if p[0]=='mode':N.append(Q(p[-1]))
for i,j,k,l,t in jobs:
    d[i]+=t*(b[j]*a[k]*a[l]+a[j]*b[k]*a[l]-a[j]*a[k]*b[l])/2
jets=[7*(N[2]*b[2]**2+N[4]*b[4]**2),9*N[5]*d[5]**2]
for j,(tone,power,scale) in enumerate([('sea',2,1000),('rust',4,10**7)]):
    def xy(t,y):return f'({24+j*219+2752*float(t):.5f},{34+18*scale*float(y):.5f})'
    print(r'\draw['+tone+',line width=1.2pt] '+' -- '.join(xy(t,jets[j]*t**power) for t in (Q(i,1024) for i in range(65)))+';')
    for section in data.split('tau 1/')[1:]:
        t=Q(1,int(section.split()[0]))
        E=[Q(int(x)+int(y),2*10**10) for x,y in re.findall(r'E \d \[(\d+),(\d+)\]e-10',section)]
        val=[E[2]+E[4],E[5]][j]
        print(r'\filldraw[fill='+tone+r',draw=white,line width=.8pt] '+xy(t,val)+
              (r' circle[radius=3pt];' if not j else r' ++(-2.7,-2.7) rectangle ++(5.4,5.4);'))
