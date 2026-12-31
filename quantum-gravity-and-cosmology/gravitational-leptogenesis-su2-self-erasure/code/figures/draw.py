"""Write vector plot sources in bp. Run here after samples.py, then pdflatex each TeX file."""
from math import sin,cos,pi,log10
from pathlib import Path
C={'blue':'0.07843 0.18824 0.36078','red':'0.54902 0.17647 0.09804','gray':'0.2902 0.33333 0.40784','pale':'0.83 0.85 0.89','shade':'0.945 0.949 0.964','white':'1 1 1'}
def start(w,h):
    global out
    out=[r'\documentclass{article}',r'\usepackage[T1]{fontenc}\usepackage{mathpazo,xcolor}',
    r'\usepackage[margin=0bp,paperwidth=%sbp,paperheight=%sbp]{geometry}'%(w,h),
    r'\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15',
    r'\pagestyle{empty}\setlength{\unitlength}{1bp}\setlength{\parindent}{0pt}\setlength{\topskip}{0pt}',
    r'\begin{document}\fontsize{9}{10}\selectfont\begin{picture}(%s,%s)'%(w,h-1)]
def end(name):
    Path(name+'.tex').write_text('\n'.join(out+[r'\end{picture}\end{document}'])+'\n')
def lit(s):out.append(r'\put(0,0){\pdfliteral{q '+s+' Q}}%')
def rect(x,y,X,Y):lit(f"{C['shade']} rg {x:.2f} {y:.2f} {X-x:.2f} {Y-y:.2f} re f")
def txt(x,y,s,align='',col='gray'):
    out.append(r'\put(%.2f,%.2f){\makebox(0,0)[%s]{\color[rgb]{%s}%s}}%%'%(x,y,align,C[col].replace(' ',','),s))
def line(pts,col='blue',width=1,dash=''):
    p=" ".join('%.2f %.2f '%p+('l' if i else 'm') for i,p in enumerate(pts))
    lit(f'{C[col]} RG {width} w 1 J 1 j [{dash}] 0 d {p} S')
def dot(x,y,col='red',r=1.65):
    lit(f"{C['white']} RG {r*2+1.6} w 1 J {x:.2f} {y:.2f} m {x:.2f} {y:.2f} l S {C[col]} RG {r*2} w {x:.2f} {y:.2f} m {x:.2f} {y:.2f} l S")
def axis(x0,y0,w,h,xl,xr,yl,yr,xt,yt,band=None):
    X=lambda x:x0+w*(x-xl)/(xr-xl)
    Y=lambda y:y0+h*(y-yl)/(yr-yl)
    if band:rect(X(band[0]),y0,X(band[1]),y0+h)
    for y in yt:
        line([(x0,Y(y)),(x0+w,Y(y))],'gray' if y==0 else 'pale',.46)
        txt(x0-4,Y(y),'$%s$'%y,'r')
    for x,s in xt:
        line([(X(x),y0-2),(X(x),y0)],'gray',.5)
        txt(X(x),y0-9,'$%s$'%s)
    line([(x0,y0+h),(x0,y0),(x0+w,y0)],'gray',.55)
    return X,Y
def read(n):return [tuple(map(float,l.split())) for l in Path(n+'.dat').read_text().splitlines()]
start(228,216)
for j,(bottom,title,col) in enumerate([(132,r'(a) \quad $y^2K(y)$','blue'),(27,r'(b) \quad $F(y)$','red')]):
    X,Y=axis(27,bottom,194,68,0,13,-1.2 if not j else -.65,1.2 if not j else .95,
             [(x,x) for x in range(0,13,2)] if j else [],[-1,0,1] if not j else [-.5,0,.5],(2,5*pi/4))
    txt(27,bottom+78,title,'l',col)
    fn=lambda y:(sin(y)**2/y-sin(y)*cos(y) if j else sin(y)**2-(sin(y)/y-cos(y))**2) if y else 0
    line([(X(i/40),Y(fn(i/40))) for i in range(521)],col,1.06)
    if j:
        for x in [2,5*pi/4]:dot(X(x),Y(fn(x)))
        line([(X(0),Y(.794)),(X(13),Y(.794))],'gray',.6,'2 2')
        txt(220,bottom+78,r'upper bound $0.794$','r')
    else:txt(220,bottom+78,r'$2\le y\le 5\pi/4$ shaded','r')
txt(124,5,r'Radiation phase $y$')
end('kernel')
start(228,164)
X,Y=axis(20,28,199,112,log10(.25),log10(256),-3.1,2.22,[(log10(a),a) for a in [.5,1,2,4,8,16,32,64,128,256]],[-3,-2,-1,0,1,2])
txt(20,153,r'Line response $f(x)$','l','blue')
txt(219,153,r'$\displaystyle -12/x$ tail','r','red')
line([(X(log10(x)),Y(y)) for x,y in read('response')],'blue',1.18)
line([(X(log10(x)),Y(-12/x)) for x,y in read('response') if x>=24],'red',.94,'3 2')
dot(X(log10(11.69)),Y(-2.694695),'red',2)
txt(X(log10(11.69))-6,Y(-2.62),r'$x=11.69$','r','red')
txt(119,6,r'$x=k/(a_d H_d)$')
end('washout')
start(466,210)
ticks=[(i,r'10^{%d}'%i if i else '1') for i in range(5)]
band=log10(161.2312),log10(507.39082)
for j,(left,lo,hi,ys,title) in enumerate([(26,-.87,1.3,[0,1],r'(a) \quad $\log_{10}(16/\mathcal H)$'),
    (265,-18,-9,[-18,-16,-14,-12,-10],r'(b) \quad $\log_{10}(|G|/m_a^3)$')]):
    X,Y=axis(left,29,194,139,0,4.2,lo,hi,ticks,ys,band)
    txt(left,197,title,'l','blue')
    txt(left+97,6,r'Scale factor $a$')
    for w,col in ([(8,'blue'),(-8,'red')] if j else [(8,'blue')]):
        def point(row):
            a,r,g=row
            return X(log10(a)),Y(max(lo,log10(abs(g) if j else r)))
        line([point(p) for p in read('curve'+str(w))],col,.82 if j else 1.15)
        for t in read('nodes'+str(w)):dot(*point(t),col,1.32 if j else 1.55)
    if j:
        for i,col in enumerate(('blue','red')):
            a=left+i*84
            line([(a,181),(a+15,181)],col,1.1)
            dot(a+7.5,181,col)
            txt(a+20,181,r'$w=+8$' if not i else r'$w=-8$','l',col)
    else:
        rect(left,177,left+13,185)
        txt(left+18,181,'Dissipative interval','l')
        txt(X(.4),Y(-.21),'exit','l')
        txt(X(3.47),Y(-.21),'return')
end('evolution')
