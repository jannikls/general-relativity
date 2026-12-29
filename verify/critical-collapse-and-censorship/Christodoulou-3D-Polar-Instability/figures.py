"""Vector figures. Only plotting uses rounded midpoints."""
import csv
from decimal import Decimal as D
from pathlib import Path
from xml.etree import ElementTree as ET
from html import escape
from certificate import arb
ink='#102f43'
sub='#416176'
teal='#007d76'
orange='#bd4c23'
blue='#485bb3'
colors=[teal,orange,blue]
def point(n):return str(round(D(n),3))
def draw():
    spectra=list(csv.DictReader(open('spectrum.csv')))
    profiles=list(csv.reader(open('profile.csv')))[1:]
    def start(title,subtitle):
        a.clear()
        a.append('<svg xmlns="http://www.w3.org/2000/svg" width="1180" height="680" viewBox="0 0 1180 680" font-family="Helvetica Neue,Arial,sans-serif"><title>'+escape(title)+'</title><rect width="1180" height="680" fill="#f8fafb"/>')
        txt(62,51,'CHRISTODOULOU    /    EINSTEIN–SCALAR     •     POLAR MODES',15,teal,'start',700)
        txt(60,102,title,36,ink,'start',700)
        txt(62,138,subtitle,19)
    def txt(x,y,s,size=17,col=sub,align='start',weight=400):
        a.append(f'<text x="{point(x)}" y="{point(y)}" font-size="{size}" fill="{col}" font-weight="{weight}" text-anchor="{align}">{escape(str(s))}</text>')
    def line(x,y,u,v,col='#d8e2e8',wd=1,dash='none'):
        a.append(f'<path d="M{point(x)} {point(y)} L{point(u)} {point(v)}" fill="none" stroke="{col}" stroke-width="{wd}" stroke-dasharray="{dash}"/>')
    def dot(x,y,col,r=6):
        a.append(f'<circle cx="{point(x)}" cy="{point(y)}" r="{r}" fill="{col}" stroke="#f8fafb" stroke-width="1"/>')
    def save(path):
        a.append('</svg>')
        s='\n'.join(a)
        ET.fromstring(s)
        Path(path).write_text(s+'\n')
    def mid(row):return (D(row['lower'])+D(row['upper']))/2
    a=[]
    start('Polar growth in the small-k limit','Each dot represents a 448-bit sign bracket. Dashed lines give the analytic limits at fixed ℓ.')
    X=lambda n:108+68*(D(n).ln()/D(2).ln()-2)
    Y=lambda v:570-520*v
    for i in range(8):
        y=Y(D(i)/10)
        line(108,y,939,y)
        txt(90,y+6,str(D(i)/10),16,sub,'end')
    for i in range(2,15,2):
        x=X(2**i)
        txt(x,597,f'1/{2**i}',16,sub,'middle')
    txt(105,181,'λ / k²',18,ink,'start',700)
    txt(940,627,'k²    →    0',18,ink,'end',600)
    for l,col,lab in zip([2,3,4],colors,['2/3','1/3','1/5']):
        y=Y(D(4)/(l*(l+1)))
        line(108,y,960,y,col,1,'6 5')
        txt(975,y+6,f'ℓ = {l}    ·    {lab}',20,col,'start',600)
        for row in spectra:
            if int(row['ell'])!=l:continue
            n=int(row['denominator'])
            dot(X(n),Y(n*mid(row)),col)
    txt(62,653,'The logarithmic axis runs toward smaller k². The brackets are narrower than the symbols.',16)
    save('christodoulou_small_k_instability.svg')
    start('Curvature of the growing quadrupole','k² = 1/16     •     Unit scalar seed     •     Absolute radial coefficients with the angular factor removed')
    def approx(x):return D(arb(x).mid().str(14,radius=False))
    X=lambda z:108-55*(1-z).ln()/D(10).ln()
    Y=lambda y:565-111*(1+y.ln()/D(10).ln())
    for y in ['0.1','1','10','100']:
        t=Y(D(y))
        line(108,t,684,t)
        txt(90,t+6,y,16,sub,'end')
    for i in range(0,11,2):txt(108+55*i,596,i,16,sub,'middle')
    txt(398,624,'−log₁₀(1 − z)',17,ink,'middle',600)
    for j,col in [(1,teal),(2,orange)]:
        for i,row in enumerate(profiles):
            dot(X(approx(row[0])),Y(approx(row[j])),col,3)
    txt(103,192,'Scaled |δΨ₀|',19,teal,'start',700)
    txt(258,192,'Scaled |δΨ₄|',19,orange,'start',700)
    line(727,185,727,580)
    txt(775,210,'Growth rate λ',23,ink,'start',700)
    txt(775,240,'Same background',17)
    for i,row in enumerate(r for r in spectra if r['denominator']=='16'):
        y=304+95*i
        v=mid(row)
        txt(775,y,f'ℓ = {i+2}',19,ink)
        txt(1110,y,f'{v:.8f}',19,colors[i],'end',600)
        line(775,y+23,1110,y+23,'#dbe5e9',10)
        line(775,y+23,775+v*8300,y+23,colors[i],10)
    txt(62,656,'Dots show mesh values. Interval estimates cover the center, each step and the remaining cone tail.',16)
    save('weyl_psi0_profile.svg')
