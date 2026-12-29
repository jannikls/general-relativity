"""Build the two vector figures with pdfLaTeX, mathpazo and TikZ."""
import math,csv,subprocess,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parent
pre=r"""\documentclass[10pt]{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,tikz}
\definecolor{navy}{RGB}{20,48,92}
\definecolor{wine}{RGB}{168,63,29}
\definecolor{teal}{RGB}{0,112,112}
\definecolor{slate}{RGB}{74,85,104}
\pdfinfoomitdate=1
\pdftrailerid{}
\pdfsuppressptexinfo=15
\begin{document}
\setbox0=\hbox{\begin{tikzpicture}[x=1pt,y=1pt,line cap=round,line join=round,line width=.85pt,slate,every node/.style={inner sep=.6pt,text=slate}]
"""
post=r"""\end{tikzpicture}}
\pdfpagewidth=\wd0\pdfpageheight=\dimexpr\ht0+\dp0\relax
\pdfhorigin=0pt\pdfvorigin=0pt
\shipout\box0
\end{document}
"""
def pt(x,y):return f'({x:.5f},{y:.5f})'
def path(points,style='slate'):
    return r'\draw['+style+'] '+' -- '.join(pt(*p) for p in points)+';'
def line(x,y,X,Y,s='slate'):return path([(x,y),(X,Y)],s)
def label(x,y,t,a='center',color='slate'):
    return r'\node[anchor='+a+',text='+color+'] at '+pt(x,y)+' {'+t+'};'
def dot(x,y,c,r=1.6):
    return r'\filldraw['+c+'] '+pt(x,y)+f' circle ({r:.4f}pt);'
def read(name):
    with (ROOT/name).open() as f:
        return list(csv.DictReader(f))

def rect(x,y,u,v,style):
    return r'\fill['+style+'] '+pt(x,y)+' rectangle '+pt(u,v)+';'

def axes(a,x,y,xx,yy,xlab):
    for v in yy:
        a.append(line(x(xx[0]),y(v),x(xx[-1]),y(v),'slate!23,line width=.4pt'))
        a.append(label(x(xx[0])-6,y(v),'$%g$'%v,'east'))
    a.append(path([(x(xx[0]),y(yy[-1])),(x(xx[0]),y(yy[0])),(x(xx[-1]),y(yy[0]))]))
    for v in xx:
        a.append(line(x(v),y(yy[0]),x(v),y(yy[0])-3))
        a.append(label(x(v),y(yy[0])-11,'$%g$'%v))
    a.append(label((x(xx[-1])+x(xx[0]))/2,y(yy[0])-26,xlab))

def key(a,x,y,t,style):
    a.append(line(x,y,x+18,y,style+',line width=1.25pt'))
    a.append(label(x+23,y,t,'west'))

def rates():
    a=[label(0,200,r'\textbf{Diagonal signs}','west','navy'),
       label(236,200,r'\textbf{Correction along $\ell=m$}','west','navy')]
    for j in range(2,7):
        a.append(label(43+35*(j-2),176,'$%d$'%j))
    for j in range(7):
        a.append(label(12,155-j*19,'$%d$'%j))
    a.append(label(12,176,r'$m\backslash\ell$'))
    for r in read('angular/data/catalog.csv'):
        if r['basis']!='0' or r['ell']!=r['k']: continue
        x=43+35*(int(r['ell'])-2)
        y=155-int(r['m'])*19
        b,c=[float(r[col+'_re']) for col in ('raw','completed')]
        flip=b*c<0
        a.append(rect(x-16,y-8.5,x+16,y+8.5,'wine!15' if flip else 'navy!5'))
        if flip:
            a.append(label(x,y,(r'$+\!\to\!-$' if b>0 else r'$-\!\to\!+$'),'center','wine'))
        else:
            a.append(label(x,y,'$+$' if b>0 else '$-$','center','navy'))
    a.append(label(103,14,r'$\mathcal B\ \to\ \mathcal B+\Delta\mathcal B$'))
    x=lambda v:257+(v-2)*18
    y=lambda v:39+(v+2)*36
    axes(a,x,y,[2,4,6,8,10,12],[-2,-1,0,1.5],r'$m$')
    a.append(line(x(2),y(0),x(12),y(0),'slate!65'))
    rows=[list(map(float,s.split())) for s in (ROOT/'angular/data/split.txt').read_text().splitlines() if int(s.split()[0])<=12]
    for j,style in [(2,'teal,dashed'),(3,'wine,dash pattern=on 2pt off 2pt'),(4,'navy')]:
        p=[(x(r[0]),y(r[j]/r[1] if j<4 else r[j])) for r in rows]
        a.append(path(p,style+',line width=1.25pt'))
        if j==4:
            a.extend(dot(u,v,'navy',1.45) for u,v in p)
    key(a,225,178,r'$\Delta_E/\mathcal B$','teal,dashed')
    key(a,295,178,r'$\Delta_P/\mathcal B$','wine,dash pattern=on 2pt off 2pt')
    key(a,365,178,r'$\Delta\mathcal B/\mathcal B$','navy')
    return a

def response():
    rows=read('dynamics/data/wide-300-12-36-200.csv')[::18]
    fits=read('dynamics/data/fits.csv')
    def at(r,c):return complex(float(r[c+'re']),float(r[c+'im']))
    def signal(r,ref):
        return abs(sum(at(r,c)-at(rows[0],c) for c in ref))
    def fit(r,t):
        x=t/100
        arg=2*2.050928966177988*math.log(x)
        return x**(float(r['p'])-2)*abs(at(r,'a_')+at(r,'b_')*math.cos(arg)+at(r,'c_')*math.sin(arg))
    a=[label(0,199,r'\textbf{Charge magnitude}  $|\Delta\widehat H|$','west','navy'),
       label(226,199,r'\textbf{Affine comparison}  $|\Delta\widehat H|/x^2$','west','navy')]
    x=lambda t:25+.88*t
    y=lambda v:34+45*v
    axes(a,x,y,[0,50,100,150,200],[0,.5,1,1.5,2,2.5],r'$v/M$')
    for ref,style in [('HC','wine,dashed'),('HCG','navy')]:
        a.append(path([(x(float(r['v'])),y(signal(r,ref))) for r in rows],style+',line width=1.4pt'))
    key(a,29,174,'Affine rays','navy')
    key(a,116,174,'IRG lift','wine,dashed')
    x=lambda t:258+(t-40)*1.1
    y=lambda v:34+375*(v-.4)
    a.append(rect(x(150),y(.4),x(200),y(.7),'teal!8'))
    axes(a,x,y,[40,80,120,160,200],[.4,.5,.6,.7],r'$v/M$')
    a.append(line(x(150),y(.4),x(150),y(.7),'teal!70,densely dotted'))
    a.append(label(x(175),y(.445),r'\small Prediction','center','teal'))
    a.append(path([(x(t),y(signal(rows[t],'HCG')/(t/100)**2)) for t in range(40,201)],'navy,line width=1.45pt'))
    f=next(r for r in fits if (r['reference'],r['from'],r['to'],r['model'])==('gnc','40','150','mean_double'))
    a.append(path([(x(t),y(fit(f,t))) for t in range(40,201)],'wine,dashed,line width=1.1pt'))
    key(a,248,174,'Pulse','navy')
    key(a,319,174,r'Mean and $2\delta$','wine,dashed')
    return a

def draw(out):
    out.mkdir(exist_ok=True,parents=True)
    for figure in (rates,response):
        name=figure.__name__
        with tempfile.TemporaryDirectory() as work:
            folder=Path(work)
            (folder/(name+'.tex')).write_text(pre+'\n'.join(figure())+'\n'+post)
            p=subprocess.run(['pdflatex','-halt-on-error','-interaction=nonstopmode','-no-shell-escape',name+'.tex'],
                             cwd=work,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            log=(folder/(name+'.log')).read_text(errors='replace')
            if p.returncode or any(w in log.lower() for w in ('warning','overfull','underfull','missing character')):
                raise RuntimeError(log[-3500:])
            (out/(name+'.pdf')).write_bytes((folder/(name+'.pdf')).read_bytes())
            print('Generated',name+'.pdf')
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path,help='output folder for the two vector PDFs')
    args=parser.parse_args()
    draw(args.directory)
