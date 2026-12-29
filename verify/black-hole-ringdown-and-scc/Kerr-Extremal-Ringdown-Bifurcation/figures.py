"""Vector figures. Only the plotted coordinates are rounded for display."""
if not __debug__:raise RuntimeError('Assertions required')
from engine import *
import csv,xml.etree.ElementTree as ET
from html import escape
navy='#102e46'
muted='#526779'
orange='#b84b20'
sea='#007c77'
blues=['#323386','#394fa1','#3269b0','#147aa5','#008684','#147455','#586d2d']
def draw():
    # Pin the output of this specific published replay, including unused columns.
    import hashlib,io
    raw=Path('charts.csv').read_bytes()
    pins=[line.split('  ')[0] for line in Path('SHA256SUMS').read_text().splitlines()
          if line.endswith('  charts.csv')]
    assert pins==[hashlib.sha256(raw).hexdigest()], 'charts.csv snapshot mismatch'
    groups={}
    with io.StringIO(raw.decode('ascii'),newline='') as f:
        for t in list(csv.reader(f))[1:]:
            m,n=map(int,t[:2])
            groups.setdefault((m,n),[]).append(list(map(R,t[5:])))
    assert len(groups)==12 and sum(map(len,groups.values()))==330
    def label(x,y,msg,size=16,fill=navy,anchor='start',weight=400):
        out.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{fill}" font-weight="{weight}">{escape(msg)}</text>')
    def line(x,y,X,Y,color='#d1dce0',width=1):
        out.append(f'<path d="M{x} {y}L{X} {Y}" stroke="{color}" stroke-width="{width}"/>')
    def rect(x,y,w,h,fill,alpha=1):
        out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{fill}" opacity="{alpha}"/>')
    def num(x):return str(int(x.mid().floor().unique_fmpz()))
    for err in (False,True):
        title='The error in the scaled frequency' if err else 'Which modes keep damping at extremality?'
        out=['<svg xmlns="http://www.w3.org/2000/svg" width="1360" height="820" viewBox="0 0 1360 820">',f'<title>{title}</title>','<g font-family="Helvetica Neue, Arial, sans-serif">']
        rect(0,0,1360,820,'#f5f8f8')
        label(60,47,'KERR QUADRUPOLE     •     s = −2,  ℓ = 2',15,sea,weight=700)
        label(60,99,title,40,weight=700)
        label(60,139,'Upper bounds on |(m − 2ω)/b − δ − i(j + ½)| across closed panels' if err else 'Damping −Im ω in mass units.  Moving right takes the black hole to exact extremality.',21,muted)
        for col,m in enumerate([2,1]):
            left=55+635*col
            x0=left+73
            width=438
            rect(left,175,610,530,'white')
            label(left+28,216,f'm = {m}',25,weight=700)
            label(left+535,214,'7 zero-damping modes' if m==2 else '2 zero-damping modes',16,muted,'end')
            high=R('.15' if m==2 else '.09') if err else R('.05' if m==2 else '.03')
            bottom=629
            height=363 if err else 290
            if not err:
                label(x0,245,'Damped modes',15,orange,weight=700)
                label(x0+width,245,'at b = 0',15,orange,'end')
                for i,n in enumerate([5] if m==2 else [1,0]):
                    track=groups[m,n]
                    y0=(286 if m==2 else 269+34*i)
                    label(x0-11,y0+5,f'n = {n}',15,orange,'end',700)
                    val='0.70739882' if m==2 else ['0.11862790','0.03825546'][i]
                    for k,row in enumerate(track):
                        x=x0+width*(len(track)-k-1)//len(track)
                        right=x0+width*(len(track)-k)//len(track)
                        dy=(-row[3]-R(val))*60000
                        e=row[8]*60000
                        rect(x,num(y0-dy-e-1),right-x,num(2*e+3),orange,'0.28')
                        line(x,num(y0-dy),right,num(y0-dy),orange,2)
                    label(x0+width+5,y0+5,val,14,orange)
                line(x0,319,x0+width,319,'#f1c8b7',1)
            steps=3 if m==1 else 5
            for i in range(steps+1):
                y=bottom-i*height//steps
                line(x0,y,x0+width,y)
                label(x0+width+11,y+6,('0.'+str(int((high*100*i/steps+R(1)/2).mid().floor().unique_fmpz())).zfill(2)) if i else '0',15,muted)
            for i in range(5):
                x=x0+i*width//4
                line(x,bottom-height,x,bottom,'#e1e9eb')
                label(x,bottom+24,['1','0.75','0.50','0.25','0'][i],15,muted,'middle')
            label(x0+width//2,bottom+55,'b / b₀',18,navy,'middle',600)
            for j,n in enumerate([0,1,2,3,4,6,7] if m==2 else [2,3]):
                data=groups[m,n]
                color=blues[j if m==2 else 1+4*j]
                pp=[]
                for k,row in enumerate(data):
                    b,h,re,im=row[:4]
                    p0=C('2.050928966177988',R(j)+R(1)/2) if m==2 else C(0,R('2.419070585858468')+j)
                    v=(abs(C(re,im)-p0)+row[8]+R('1e-14')).upper() if err else b*im/2
                    yy=bottom-height*v/high
                    x=x0+R(width)*(34-k)/34
                    if err:
                        pp.extend([(num(min(x+R(width)/68,R(x0+width))),num(yy)),(num(max(x-R(width)/68,R(x0))),num(yy))])
                    else:pp.append((num(x),num(yy)))
                out.append('<polyline fill="none" stroke="'+color+'" stroke-width="2.8" stroke-linejoin="round" points="'+' '.join(x+','+y for x,y in pp)+'"/>')
                label(x0-11,int(pp[-1][1])+5,f'n = {n}',15,color,'end',700)
        label(60,752,'Each step uses the full disk radius and its center offset. The right edge shows the first panel bound as b → 0⁺.' if err else 'Lower curves connect chart centers. Orange strips show damping about each extremal value on separate scales of 0.0001 per 6 px.',17,muted)
        label(60,787,'b₀ = √19999 / 10000     •     a = 0.9999 at the left edge     •     n follows the Schwarzschild labels',16,muted)
        out.append('</g></svg>')
        s='\n'.join(out)
        ET.fromstring(s)
        Path('uniform_b0_enclosures.svg' if err else 'extremal_zdm_dm_tracks.svg').write_text(s+'\n')
