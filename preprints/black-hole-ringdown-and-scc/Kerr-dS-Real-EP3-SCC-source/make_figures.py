"""Typeset the figures from replay data. Run in the manuscript directory."""
import csv, re, math
from build import tex_environment, typeset
from pathlib import Path
from decimal import Decimal as D
if not __debug__: raise RuntimeError("no optimization")
OUT=Path('figures')
OUT.mkdir(exist_ok=True)
def rows(name):
    with open('code/'+name+'.csv') as f: return list(csv.DictReader(f))
def begin():
    global lines
    lines=[r"""\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,tikz}
\usetikzlibrary{arrows.meta}
\pdfinfoomitdate=1\pdfsuppressptexinfo=15\pdftrailerid{}\input{glyphtounicode}\pdfgentounicode=1
\definecolor{navy}{HTML}{14305C}
\definecolor{burgundy}{HTML}{8C2D19}
\definecolor{slate}{HTML}{4A5568}
\colorlet{grid}{slate!18}
\pagestyle{empty}
\begin{document}
\setbox0=\hbox{\begin{tikzpicture}[x=1pt,y=1pt,text=navy,line width=.8pt,font=\small,line cap=round,line join=round]
\path[use as bounding box] (0,0) rectangle (510,188);
"""]
def finish(name):
    lines.append(r"""\end{tikzpicture}}
\pdfpagewidth=\wd0\pdfpageheight=\dimexpr\ht0+\dp0\relax
\hoffset=-1in\voffset=-1in
\shipout\box0
\end{document}""")
    return '\n'.join(lines)+'\n'
def pos(x,y): return f'({x:.5f},{y:.5f})'
def label(x,y,msg,opt=''):
    lines.append(r'\node[inner sep=0pt,'+opt+'] at '+pos(x,y)+' {'+msg+'};')
def path(ps,opt='grid'):
    lines.append(r'\draw['+opt+'] '+'--'.join(pos(*p) for p in ps)+';')
def marker(x,y,col,shape=0,r=2.35):
    p=pos(x,y)
    if shape==0: lines.append(r'\fill['+col+'] '+p+f' circle ({r}pt);')
    elif shape==1: lines.append(r'\draw[line width=1.1pt,draw='+col+',fill=white] '+pos(x-r*.85,y-r*.85)+' rectangle '+pos(x+r*.85,y+r*.85)+';')
    elif shape==2: path([(x,y+r*1.14),(x-r,y-r*.8),(x+r,y-r*.8),(x,y+r*1.14)],col+',fill='+col)
    else: path([(x-r,y),(x,y+r),(x+r,y),(x,y-r),(x-r,y)],col+',fill='+col)
def title(x,t):
    label(x,179,t,r'font=\bfseries')
def frame(x,w,lo,hi,xt,yt,bot=41,top=157):
    X=lambda v: x+w*(v-lo[0])/(hi[0]-lo[0])
    Y=lambda v: bot+(top-bot)*(v-lo[1])/(hi[1]-lo[1])
    for v in yt:
        path([(x,Y(v)),(x+w,Y(v))])
        label(x-5,Y(v),'$'+str(v)+'$',r'anchor=east,text=slate,font=\footnotesize')
    for v in xt:
        label(X(v),bot-10,'$'+str(v)+'$',r'text=slate,font=\footnotesize')
        path([(X(v),bot),(X(v),bot-2)],'slate')
    path([(x,top),(x,bot),(x+w,bot)],'slate')
    return X,Y
def cusp():
    begin()
    data=rows('arms')
    centers=re.findall(r'^box (.*)',Path('code/certify.log').read_text(),re.M)
    slopes=re.findall(r'^A B X .+',Path('code/raw.log').read_text(),re.M)
    for idx,(left,xmax,ymax,xt,yt) in enumerate([(31,35,37,[0,10,20,30],[-30,-15,0,15,30]),
            (205,25,11,[0,5,10,15,20,25],[-10,-5,0,5,10])]):
        title(left+63,['(a)  Kerr--de Sitter','(b)  Kerr--Newman--dS'][idx])
        X,Y=frame(left,126,(0,-ymax),(xmax,ymax),xt,yt,32,158)
        label(left+63,6,r'$X_c$')
        label(left-23,163,r'$Y_c$')
        x,b=map(D,re.findall(r'\[([0-9.]+) ',centers[idx])[2:4])
        d=D(slopes[idx].split()[-2])
        points=[]
        for a in data:
            if D(a['f'])!=D(1)/(1+idx):continue
            dx=D(a['x'])-x
            points.append((float(-dx*10**6),float((D(a['b'])-b-d*dx)*10**6)))
        assert len(points)==8
        for zoom in (False,True):
            if zoom:
                xx,yy=left+4,138
                path([(xx-4,yy-20),(xx+49,yy-20),(xx+49,yy+20),(xx-4,yy+20),(xx-4,yy-20)],'grid,fill=white')
                path([(xx,yy),(xx+48,yy)])
                label(xx+2,yy+13,'detail',r'anchor=west,font=\scriptsize')
                A=lambda t:xx+6*(X(t)-left)
                B=lambda t:yy+16*(Y(t)-Y(0))
            else: A,B=X,Y
            for sign,col,shape in [(1,'navy',0),(-1,'burgundy',1)]:
                pp=sorted((A(t),B(v)) for t,v in points if v*sign>0)
                if zoom: pp=pp[:2]
                path([(A(0),B(0))]+pp,col+',line width=1.1pt')
                for i,j in pp: marker(i,j,col,shape,1.8 if zoom or i-left<12 else 2.45)
            marker(A(0),B(0),'slate',3,2.4 if zoom else 3.4)
    title(426,'(c)  Complex loop')
    x,y,r=426,96,49
    path([(x-65,y),(x+65,y)])
    path([(x,y-61),(x,y+61)])
    label(x+63,y-16,r'$\mathrm{Re}\,u$')
    label(x-6,y+58,r'$\mathrm{Im}\,u$','anchor=east')
    for j,col in enumerate(('navy','burgundy','slate')):
        a=60+j*120
        pt=lambda u:pos(x+r*math.cos(math.radians(u)),y+r*math.sin(math.radians(u)))
        lines.append(r'\draw['+col+',fill='+col+'!5,line width=1.1pt] '+pt(a)+r' circle (12.25pt);')
        lines.append(r'\node[text='+col+r',font=\bfseries] at '+pt(a)+' {'+str(j+1)+'};')
        lines.append(r'\draw[-{Stealth[length=5pt]},line width=1.1pt,'+col+'] '+pt(a+18)+f' arc ({a+18}:{a+102}:49pt);')
    label(x,10,r'$u^3=-\zeta,\quad |\zeta|=1$')
    return finish('cusp')
def ratios():
    begin()
    rows0=rows('modes')
    data=rows0+rows('tracks')
    ce=D(re.findall(r'^(\[1\.049.*)',Path('code/certify.log').read_text(),re.M)[0].split('[')[-1].split()[0])
    for i,(left,w,lo,hi,xt,yt) in enumerate([(29,114,(-.5,4.5),(0,.85),[],[0,.25,.5,.75]),
        (189,129,(5.5,18.5),(0,.55),[6,8,12,18],[0,.1,.2,.3,.4,.5]),
        (367,131,(.948,.992),(.4,1.11),[.95,.965,.98,.99],[.4,.5,.7,.9,1.1])]):
        title(left+w/2,['(a)  Cubic input E','(b)  Through D','(c)  Through N'][i])
        X,Y=frame(left,w,(lo[0],hi[0]),(lo[1],hi[1]),xt,yt,44,156)
        path([(left,Y(.5)),(left+w,Y(.5))],'slate,dash pattern=on 4pt off 2pt,line width=1.1pt')
        if i==0:
            label(15,163,r'$\beta_{\rm mode}$')
            for j,beta in enumerate([float(ce)]+[float(a['beta_mode']) for a in rows0[:4]]):
                path([(X(j),44),(X(j),Y(beta))],'navy!42,line width=1.1pt')
                marker(X(j),Y(beta),'burgundy' if not j else 'navy',0 if j else 3,3.2)
                label(X(j),33,['EP','dS','PS','PS','PS'][j],r'font=\scriptsize')
                label(X(j),18,['0','0','0','1','2'][j])
            label(left-3,18,'$m$','anchor=east')
            continue
        specs=[('dS',1,1),('PS',1,-1),('PS',1,1)] if i==1 else [('NE',j,j) for j in range(3)]
        for j,(fam,l,m) in enumerate(specs):
            pts=sorted((X(float(a['c' if i==1 else 'x'])),Y(float(a['beta_mode']))) for a in data
                       if a['label']==fam and int(a['ell_seed'])==l and int(a['m'])==m and D(a['b'])==D('.7'))
            assert len(pts)==4
            col=['navy','burgundy','slate'][j]
            path(pts,col+',line width=1.05pt')
            for p in pts:marker(*p,col,j)
            k=left+j*48
            marker(k,8,col,j)
            label(k+5,8,fam+' $'+str(m)+'$',r'font=\footnotesize,anchor=west')
        label(left+w/2,20,['','$c$','$x$'][i])
    return finish('ratios')
def generate():
    return dict(cusp=cusp(),ratios=ratios())
if __name__=='__main__':
    with tex_environment() as env:
        for name,src in generate().items():
            (OUT/(name+'.tex')).write_text(src)
            typeset(OUT, name+'.tex', env)
            print(name,'OK')
