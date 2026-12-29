"""Leading singular term alone. No finite-spin remainder is estimated here."""
from match import *
import csv
def far(d,D,b,p):
    f,h,k=sides(d,D,p)
    return b**(-C(1)/2+2*I*d)*f*f/(-4*I*D*(h*b**(-I*D)-k*b**(I*D)))
def compare():
    ctx.prec=300
    vals={}
    for mode in [0,1]:
        tr.calc(mode)
        d,D=tr.d,tr.D
        p=tr.P0
        pr=eig(2,C(1),66,1)[0]
        norm=parent_poly(pr)[2]
        c=eig(4,C(2),76,mode+1)[mode]
        v=c[1]
        mix=v[0]*abs(v[mode])/v[mode]/sum(abs(z)**2 for z in v).sqrt()
        for j in [4,5,6,7,8,12,16,20,24,28,32]:
            a=1-R(10)**(-j)
            b=(1-a*a).sqrt()
            p=tr.P0.mid()
            for _ in range(12):p=(tr.P0+b**(-2*I*d)*fixed(p,d)).mid()
            src=tr.moment_integral(p,330)
            v4=far(d,D,b,p)*sum(src)
            if mode==0:vals[j]=[p,v4,mix*norm*v4]
            else:vals[j][2]+=mix*norm*v4
    print('k,Pstar_re,Pstar_im,S_lead_re,S_lead_im,Y_lead_re,Y_lead_im')
    for j,row in vals.items():
        print(j,*[format(float(t),'.14g') for v in row for t in (v.real,v.imag)],sep=',')
if __name__=='__main__':compare()
