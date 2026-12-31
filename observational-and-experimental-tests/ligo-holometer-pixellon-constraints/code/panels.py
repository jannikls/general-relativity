"""Write standalone Palatino vector plots from the released decimal arrays."""
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre,j0
from scipy.integrate import quad
from scipy.stats import norm
root=Path('out')
root.mkdir(exist_ok=True)
c=299792458.
lp=np.sqrt(8*np.pi*6.67430e-11*1.054571817e-34/c**3)
unit=np.sqrt(3)*lp/(4*np.pi**2*c)
tp=lp/c/np.sqrt(8*np.pi)
def response(x,b=1.,d=0.):
    u,w=roots_legendre(40)
    u=(u+1)/2
    r=u[:,None]; s=b*u[None,:]
    D=np.hypot(r-s+d,d); E=np.hypot(r+d,s-d)
    def single(a):
        q=a*np.sqrt(3)/np.pi
        return (w*np.cos(a*(1-u)))@(np.sinc(q*D)-np.sinc(q*E))@(w*np.cos(a*b*(1-u)))/4
    return unit*np.array([single(a) for a in x])
def begin(name):
    global file
    file=(root/(name+'.tex')).open('w')
    emit(r"""\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,tikz}
\pdfobjcompresslevel=0 \pdfcompresslevel=0 \pdfinfoomitdate=1 \pdftrailerid{} \pdfsuppressptexinfo=15
\definecolor{navy}{RGB}{20,48,92}
\definecolor{red}{RGB}{140,45,25}
\definecolor{slate}{RGB}{74,85,104}
\begin{document}\setbox0=\hbox{\kern3pt
\begin{tikzpicture}[x=1pt,y=1pt,line cap=round,line join=round,thick/.style={line width=1.15pt},every node/.style={font=\small,inner sep=2pt,text=slate}]
""")
def emit(s): print(s,file=file)
def end():
    emit(r'\end{tikzpicture}\kern3pt}\pdfpagewidth=\wd0\pdfpageheight=\dimexpr\ht0+\dp0+6pt\relax\pdfhorigin=0pt\pdfvorigin=3pt\shipout\box0\end{document}')
    file.close()
def pt(x,y):return f'({x:.3f},{y:.3f})'
def line(x,y,a,b,opt='slate,line width=.6pt'):
    emit(r'\draw['+opt+'] '+pt(x,y)+'--'+pt(a,b)+';')
def curve(xx,yy,opt):
    emit(r'\draw[thick,'+opt+'] '+'--\n'.join(pt(i,j) for i,j in zip(xx,yy))+';')
def tag(x,y,s,opt=''):
    emit(r'\node['+opt+'] at '+pt(x,y)+' {'+s+'};')
def marker(x,y,col,r=1.6):
    emit(r'\fill['+col+'] '+pt(x,y)+f' circle ({r}pt);')
def legend(x,y,style,s):
    line(x,y,x+25,y,style+',thick')
    tag(x+29,y,s,'anchor=west')
def axes(x,y,W,H,xt,yt,xlab,ylab):
    for pos,s in yt:
        line(x,y+pos,x+W,y+pos,'slate!23,line width=.4pt')
        tag(x-3,y+pos,'$'+s+'$','anchor=east')
    for pos,s in xt:
        line(x+pos,y,x+pos,y-3)
        tag(x+pos,y-6,'$'+s+'$','anchor=north')
    line(x,y,x+W,y);line(x,y,x,y+H)
    tag(x+W/2,y-27,xlab)
    tag(x-39,y+H/2,ylab,'rotate=90')
navy='navy';red='red,dash pattern=on 5pt off 2.3pt'
slate='slate,dash pattern=on 1.2pt off 2.4pt'
f,y,p,e,_,_=np.loadtxt('data/s5.txt').T
x=2*np.pi*f*4000/c
t=response(x,.5)/(3*(68000/3.0856775814913673e22)**2/(10*np.pi**2*900**3))
fH,a,u=np.loadtxt('data/holo_real.txt').T[:,4:]
xH=2*np.pi*fH*1e6*39.06/c
h=response(xH,1,.63/39.06)/tp
def fit(t,y,p,e):
    v=1/np.sum((t/e)**2)
    return (v*np.dot(t,y/e**2),np.hypot(np.sqrt(v),v*np.dot(t,p/e**2)))
def joint(q):
    m,s=fit(t*x**2/(x**2+2*q*q),y,p,e)
    n,r=fit(h*xH**2/(xH**2+q*q),a,0*a,u)
    share=r*r/(s*s+r*r)
    return max(0,m*share+n*(1-share))+norm.ppf(.95)*s*np.sqrt(share),share
assert np.allclose([joint(0)[0],joint(1)[0]],[.0319116879656,.533978001855],rtol=1e-10)
begin('weights')
W=173; H=141
tag(0,164,r'\textbf{(a)}\quad S5 information fraction','anchor=west,text=navy')
tag(234,164,r'\textbf{(b)}\quad S5 share of joint weight','anchor=west,text=navy')
yt=[(H*j/4,s) for j,s in enumerate(['0','0.25','0.50','0.75','1'])]
axes(0,0,W,H,[((k-460)*W/540,str(k)) for k in (460,600,800,1000)],yt,'Frequency (Hz)','')
for val,opt in [(1+0*t,slate),(t,navy),(t*x**2/(x**2+2),red)]:
    cum=np.cumsum((val/e)**2)
    curve(W*(f-460)/540,H*cum/cum[-1],opt)
legend(-14,-49,slate,'Flat strain')
legend(63,-49,navy,'No IR')
legend(123,-49,red,'Smooth IR')
axes(234,0,W,H,[(W*k/5,s) for k,s in enumerate(['0','0.1','0.2','0.3','0.4','0.5'])],yt,r'Cutoff scale $\xi$','')
q=np.linspace(0,.5,251)
curve(234+W*q/.5,H*np.array([joint(j)[1] for j in q]),navy)
line(234,H/2,407,H/2,slate)
tag(320,-49,r'$w_{\rm S}=s_{\rm H}^2/(g^2+s_{\rm H}^2)$')
end()
begin('spectrum')
W=386
tag(0,240,r'\textbf{(a)}\quad Holometer, real cross power','anchor=west,text=navy')
tag(W,240,r'704 h \quad $\pm 1\sigma$','anchor=east')
fy=lambda f: W*(f-1)/7
Y=lambda a: 164+a*150
assert max(abs(a)+u)<.4
axes(0,104,W,120,[],[(60+j*30,str(j/5) if j else '0') for j in range(-2,3)],'',r'$\mathrm{Re}\,S_{12}/t_P$')
line(0,164,W,164,slate)
for i,j,k in zip(fH,a,u):
    line(fy(i),Y(j-k),fy(i),Y(j+k),'slate!75,line width=.85pt')
    marker(fy(i),Y(j),'navy',1.45)
tag(0,84,r'\textbf{(b)}\quad Unit-amplitude predictions','anchor=west,text=navy')
legend(228,84,navy,'No IR')
legend(302,84,red,'Smooth IR')
axes(0,0,W,65,[(fy(k),str(k)) for k in range(1,9)],[(j*20,s) for j,s in enumerate(['0','0.02','0.04','0.06'])],'Frequency (MHz)',r'$T_{12}/t_P$')
xx=np.linspace(1,8,251)
arg=2*np.pi*xx*1e6*39.06/c
th=response(arg,1,.63/39.06)/tp
assert 0<=th.min() and th.max()<.065
curve(fy(xx),1000*th,navy); curve(fy(xx),1000*th*arg**2/(1+arg**2),red)
end()
begin('bands')
def ceiling(lo,hi,B,V):
    factor=np.sqrt(2)*2*np.pi*B*1e6/c
    def I(x):
        U=factor*x
        return quad(lambda t:(1-j0(t))*(1/t-1/U),0,U,epsabs=1e-14)[0] if U else 0
    return -np.log(V)*(2.2e-6/(2*np.pi))**2*8*np.pi**2/(lp*2.2e9*9.4607304725808e15*(I(hi)-I(lo)))
assert abs(ceiling(0,17,46.6,.8)-.000615007186)<1e-11
assert abs(ceiling(17.59,17.61,46.6,.8)-1.16738426)<1e-8
legend(10,184,navy,r'$B=46.6$ m,\enspace $V^2=0.80$')
legend(234,184,red,r'$B=30$ m,\enspace $V^2=0.65$')
for j,X in enumerate([0,232]):
    tag(X,160,[r'\textbf{(a)}\quad Continuous from zero',r'\textbf{(b)}\quad Centered at $17.6$ MHz'][j],'anchor=west,text=navy')
    Y=lambda v:(np.log10(v)+[3.5,1.5][j])*28
    J=lambda q: q*W/np.log10(400) if j==0 else q*W/2
    W=171
    if j:xt=[(J(np.log10(q/2)),str(q)) for q in [2,5,10,20,50,100,200]]
    else:xt=[(J(np.log10(q/.1)),str(q)) for q in [.1,1,10,40]]
    axes(X,0,W,140,xt,[(Y(10.**k),'10^{'+str(k)+'}' if k else '1') for k in range(-3+2*j,2+2*j)],['Upper edge (MHz)','Full width (kHz)'][j],r'Ceiling on $\alpha$' if not j else '')
    line(X,Y(1),X+W,Y(1),slate)
    x=np.geomspace(*[(.1,40),(2,200)][j],141)
    for B,V,style in [(46.6,.8,navy),(30,.65,red)]:
        def fun(q):return ceiling(17.6-q/2000,17.6+q/2000,B,V) if j else ceiling(0,q,B,V)
        vals=Y([fun(q) for q in x])
        assert min(vals)>0 and max(vals)<140
        curve(X+J(np.log10(x/x[0])),vals,style)
        k=[17,20][j]
        marker(X+J(np.log10(k/x[0])),Y(fun(k)),style.split(',')[0],2.65)
end()
