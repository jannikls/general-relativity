"""Build the plots with pdfLaTeX and TikZ. Argument is output directory."""
from pathlib import Path
from math import sin,cos,pi,log10
import csv, subprocess,sys,tempfile,shutil,re
root=Path(__file__).resolve().parents[1]
def data(file): return list(csv.DictReader((root/file).open()))
rows=data('independent/independent-cases.csv')
coarse=data('cases.csv')
quad=[tuple(float(z[k]) for k in ['Mw','signed_absorption_re','prediction_re','prediction_im']) for z in rows[:20:2]]
assert len(quad)==10 and len(coarse)==len(rows)==34
def frame(h): return [rf'\path[use as bounding box] (0,0) rectangle (456,{h});']
def xy(x,y):return f'({x:.4f},{y:.4f})'
def line(s,pts,sty='slate!26,line width=.42pt'):
    s.append(r'\draw['+sty+'] '+'--'.join(xy(*z) for z in pts)+';')
def label(s,x,y,t,co='slate',an='center'):
    s.append(r'\node[text='+co+',anchor='+an+'] at '+xy(x,y)+r' {\sub{'+t+'}};')
def point(s,x,y,c,kind=0):
    if kind==1:s.append(r'\fill['+c+'] '+xy(x-2,y-2)+' rectangle '+xy(x+2,y+2)+';')
    elif kind==2:s.append(r'\draw['+c+',fill=white,line width=1pt] '+xy(x,y)+' circle (2.05pt);')
    else:s.append(r'\fill['+c+'] '+xy(x,y)+' circle (2.25pt);')
def phase():
    s=frame(193)
    f,t,V,minusU=quad[5];assert f==.3
    x=lambda q:242+202*q
    y=lambda z:95+211*z
    for j in range(-3,4):
        h=y(j/10)
        line(s,[(40,h),(444,h)],'slate!65,line width=.65pt' if not j else 'slate!22,line width=.4pt')
        label(s,33,h,'$'+('0' if not j else str(j/10))+'$','slate','east')
    for j,tick in enumerate([r'-\pi',r'-\pi/2','0',r'\pi/2',r'\pi']):
        a=x(j/2-1)
        line(s,[(a,y(-.3)),(a,y(.3))],'slate!38,dashed,line width=.5pt')
        label(s,a,20,'$'+tick+'$')
    for c,fn,style in [('ink',lambda q:V*sin(pi*q)-minusU*cos(pi*q),'solid'),('clay',lambda q:t*sin(pi*q),'dashed')]:
        line(s,[(x(j/160),y(fn(j/160))) for j in range(-160,161)],c+',line width=1.2pt,'+style)
        for q in (-.5,0,.5):point(s,x(q),y(fn(q)),c,2 if c=='clay' else 0)
    line(s,[(242,101),(242,y(-minusU)-5)],'slate,line width=.9pt,<->')
    label(s,230,126,r'$C_U$','slate','east')
    label(s,40,181,r'\textbf{Reduced response}', 'ink','west')
    for a,c,name,opt in [(225,'ink','Future null infinity','solid'),(361,'clay','Horizon','dashed')]:
        line(s,[(a,181),(a+22,181)],c+',line width=1.2pt,'+opt)
        label(s,a+28,181,name,c,'west')
    label(s,242,6,r'Relative phase $\varphi$','ink')
    return s
def carriers():
    s=frame(186)
    for n,offset in enumerate([32,270]):
        x=lambda q:offset+175*q/.8
        y=lambda z:34+119*z
        label(s,offset,174,[r'\textbf{(a) \quad Memory coefficients}',r'\textbf{(b) \quad Circular enhancement}'][n],'ink','west')
        for j in range(6):
            Y=y(j/5)
            line(s,[(offset,Y),(x(.8),Y)])
            label(s,offset-6,Y,'$'+((str(j/5).rstrip('0').rstrip('.')) if not n else (('10^{'+str(j)+'}') if j else '1'))+'$','slate','east')
        for j in range(5):
            X=x(j/5)
            line(s,[(X,30),(X,34)],'slate,line width=.65pt')
            label(s,X,21,'$'+(str(j/5) if j else '0')+'$')
        label(s,x(.4),6,r'$M\omega$','ink')
        line(s,[(offset,153),(offset,34),(x(.8),34)],'slate!70,line width=.6pt')
        for c,i,style in ([('ink',2,2),('clay',3,1)] if n==0 else [('ink',0,0)]):
            pts=[(x(row[0]),y(abs(row[i]) if not n else log10(row[2]/row[1])/5)) for row in quad]
            line(s,pts,c+',line width=1.05pt'+(',dashed' if c=='clay' else ''))
            for pt in pts:point(s,*pt,c,style)
    label(s,100,113,r'$C_V$','ink')
    label(s,84,88,r'$C_U$','clay')
    label(s,335,118,r'$C_V/t$','ink')
    line(s,[(x(.1)+4,y(log10(quad[1][2]/quad[1][1])/5)),(x(.1)+15,103),(x(.1)+23,103)],'clay,line width=.8pt')
    label(s,x(.1)+27,99,r'$1{,}633.45$','clay','west')
    return s
def residuals():
    s=frame(204)
    x=lambda i:54+11.72*i
    for i,j,name in [(0,19,r'GR \quad $(2,2)$'),(20,24,r'Other GR'),(25,27,'EM'),(28,33,'EE / BB')]:
        label(s,x((i+j)/2),193,name,'ink')
        line(s,[(x(i)-4,185),(x(j)+4,185)],'slate!65,line width=.65pt')
    for base,m,b,step,expo,color,name in [(115,1e11,.8,.2,11,'slate','Initial'),(31,1e15,1.5,.5,15,'ink','Refined')]:
        y=lambda v:base+15*(v-b)/step
        label(s,2,base+53,name,color,'west')
        label(s,2,base+39,r'$\times 10^{-'+str(expo)+'}$',color,'west')
        for j in range(5 if expo==11 else 4):
            h=y(b+step*j)
            line(s,[(x(0)-5,h),(x(33)+5,h)])
            label(s,x(0)-9,h,'$'+format(b+step*j,'.1f')+'$','slate','east')
        for i in [19.5,24.5,27.5]:line(s,[(x(i),base-3),(x(i),base+61)],'slate!48,densely dashed,line width=.55pt')
        for i,r in enumerate(rows):
            assert r['id']==coarse[i]['id']
            v=float(coarse[i]['error'] if expo==11 else r['max_host_bit_abs_difference'])*m
            point(s,x(i),y(v),'clay' if i==22 else color,1 if i==22 else 0)
        if expo==15:
            for j in [0,4,8,12,16,19,22,25,28,30,33]:label(s,x(j),17,'$'+str(j)+'$')
    label(s,246,5,r'Case index in calculation order','ink')
    return s
def build(out):
    out.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out) as folder:
        d=Path(folder)
        shutil.copyfile(root/'figures/frame.tex',d/'frame.tex')
        for fn in (phase,carriers,residuals):
            name=fn.__name__
            (d/(name+'-body.tex')).write_text('\n'.join(fn())+'\n')
            p=subprocess.run(['pdflatex','-no-shell-escape','-halt-on-error','-interaction=nonstopmode','-jobname='+name,'frame.tex'],cwd=d,capture_output=True)
            assert p.returncode==0,p.stdout[-1200:]
            log=(d/(name+'.log')).read_text()
            assert not re.search(r'Warning:|Overfull|Underfull|Missing character',log),log[-900:]
            shutil.copyfile(d/(name+'.pdf'),out/(name+'.pdf'))
if __name__=='__main__':build(Path(sys.argv[1]))
