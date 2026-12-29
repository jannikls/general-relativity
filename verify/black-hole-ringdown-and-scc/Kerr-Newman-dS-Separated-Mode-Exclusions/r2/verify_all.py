#!/usr/bin/env python3
"""Check the first set of enclosures, coverage, rational inequalities and Lean exports."""
import os
import re
import subprocess
import sys
from pathlib import Path
from fractions import Fraction as R

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
os.chdir(ROOT)
sys.path.insert(0,str(ROOT.parent))
from replay import check, digest as sha, read_table, LIMITS
os.environ.update(LIMITS)
C = Path('cert')
D = Path('results')
b = R(63,64)
H = 13+4*b+b*b
G = R(7,2500)
orbit = R('.434402153182699721586101833904395390272402825301223377486561')

def interval(x):
    m = re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-(\d+)',x)
    check(m, 'interval syntax '+x)
    lo, hi, p = map(int,m.groups())
    check(lo<=hi and 0<p<=64, 'interval order or precision')
    return R(lo,10**p), R(hi,10**p)

def overlap(x,y):
    return max(x[0],y[0])<=min(x[1],y[1])

def inside(x,lo,hi):
    return R(lo)<=x[0]<=x[1]<=R(hi)

def kappa(a):
    return (1-b)*(3-b)*(4+2*b)/(2*(H+a*a)*(b*b+a*a))

def jobs():
    order=[-2,-1,0,6,56,63]+[k for k in range(64) if k not in (0,6,56,63)]
    lists = dict(
      rn=[f'{j} {i} {min(8,173-i)}' for j in range(2) for i in range(0,173,8)],
      circle=['0 2','1 2'], base=[f'0 {i} 32' for i in range(32)],
      bridge=[f'{i} 64' for i in reversed(range(64))],
      spiral=[f'{j} {i} 512' for i in order for j in range(2)],
      scalar=list(map(str,range(44))), scalarwide=list(map(str,[44,45,46,47,*range(44)])),
      scalarps=list(map(str,range(128))), signed=[f'{i} 32' for i in range(32)],
      retro=list(map(str,range(44))), asymptotic=['0'])
    for name,n in [('modes',10),('connect',10),('joint',6)]:
        lists[name]=(C/f'{name}.jobs').read_text().splitlines()
        check(len(lists[name])==n,'mode job count')
    return lists

def receipts():
    config=jobs()
    check(set(config)=={p.stem for p in C.glob('*.cpp')}=={p.stem for p in C.glob('*.jobs')}
          =={p.stem for p in D.glob('*.txt')},'inventory')
    for name,args in config.items():
        src=C/f'{name}.cpp'
        check(re.search(r'Precision (bits|precision256)\(256\)',src.read_text()),'precision')
        output=read_table(ROOT, name, args)
        for job,part in zip(args,output,strict=True):
            lines=part.decode().splitlines()
            params=job.split()
            if name=='rn':
                side,start,count=map(int,params)
                check(len(lines)==count and all(x.split()[:2]==[str(side),str(start+j)]
                    for j,x in enumerate(lines)),'RN rows')
            else:
                check(len(lines)==1,'shard lines')
                if name not in ('modes','joint','connect','asymptotic'):
                    check(lines[0].split()[:len(params)]==params,'shard order')
        print(f'PASS {name:11} {len(args):3} paired jobs  {sha(b"".join(output))}')
    n=sum(map(len,config.values()))
    check(n==597,'aggregate jobs')
    print(f'PASS {n} FLINT/Arb 256-bit release and ASan/UBSan/-ftrapv pairs')

def rows(name):
    return [s.split() for s in (D/f'{name}.txt').read_text().splitlines()]

def covers():
    total=0
    for side,idx,n,p,e in rows('rn'):
        check(int(n)>512 and inside(interval(p),'-.651','-.563') and inside(interval(e),'.12','.35'),'peak and phase')
        total+=int(n)
    check(total==182568,'sharpened static tests')
    signed=[int(x) for line in rows('signed') for x in line[2:]]
    check(len(signed)==256 and min(signed)==1 and max(signed)==60
          and all(len(line)==10 for line in rows('signed')),'signed frequency')
    for k,n,arcs,loss in rows('circle'):
        check(arcs=='8192' and inside(interval(loss),0,'.29'),'circle loss')
    for name,count in [('base',1505),('bridge',23290),('spiral',4548040)]:
        total=0
        for v in rows(name):
            check(len(v)==(10 if name=='bridge' else 11),'worker fields')
            nums=list(map(int,v[-8:]))
            check(min(nums)>0,'nonempty test')
            if name=='spiral':
                check(min(nums)>512 if int(v[1])<0 else min(nums)>=8,'peak boxes')
            total+=sum(nums)
        check(total==count,'counts '+name)
    for name,expected in [('scalar',(918,505344)),('scalarwide',(5882,3128832)),('scalarps',(524999,2)),
                          ('retro',(5849,3394048))]:
        a=c=0
        for line in rows(name):
            check(len(line)==17,'arc fields')
            for n,d in zip(map(int,line[1::2]),map(int,line[2::2])):
                if name=='scalarps':
                    check(n>=512 and 0<=d<=14,'refinements')
                    c=max(c,d)
                else:
                    check(n>0 and d>=512*n and d%512==0,'mesh')
                    c+=d
                a+=n
        check((a,c)==expected,'arc totals '+name)
    print('PASS 346 coupled rows and all scalar spin, shift, mass, frequency and arc subdivisions in the prescribed covers')

def inequalities():
    # charged quartic on the present slice. Factor out h before
    # comparing coefficients, so the two sides are independent of spin.
    coeff=[1]
    for root in [b,1,3,-4-b]:
        coeff=[x-root*y for x,y in zip([0]+coeff,coeff+[0])]
    check(coeff==[-3*b*(4+b),4*(1+b)*(3+b),-H,0,1],'factored quartic')
    q=3*b*(4+b)/H
    mass=2*(1+b)*(3+b)/H
    e=H*(1-mass**2/q)
    check(R('.822')<q<R('.823') and R('.883')<mass<R('.884') and
          R('.918')<e<R('.920') and q-mass**2>R('.04'),'static boost')
    f=lambda y:y**2+2*mass*y**3+q*y**4-1/H
    fp=lambda y:2*y+6*mass*y**2+4*q*y**3
    c=R('-.6')
    for y in (R('-.651'),R('-.563')):
        check(2+12*mass*y+12*q*y*y<R('-.7') and
              f(y)>R('.028') and f(c)+fp(c)*(y-c)<R('.02948'),'coupled peak')
    t=6*R('.775')/R('.651')-3*mass
    check(t>0 and t*t>9*mass**2+16*q and
          -R('.7')*R('.2')+R('.031')*4*q<R('-.02'),'stationary curvature')
    # Bounds from the signed circular test, with u=t/m.
    check(R('3.52')-R('1.44')-R('1.145')-R('.38')-R('.24')-R('.088')>0
          and R('.24')**2<2*(R('.96')-R('1.145')/4)*R('.044'),'signed rows')
    check(R('.435')*(1+R('.435')**2/H)<R('.45') and R('.435')**2<R('.19'),'signed geometry')
    check(6+R('1.44')+R('200.38')*G*G+R('.08')<R('.88')*9 and
          R('200.38')+16/R('.96')<R('.88')*250 and
          R('37.8')+2<R('.88')*46 and (R('37.8')*G)**2<4*R('.04')*R('.08') and
          R('1.62')+R('.06')+R('.04')<R('.88')*2,'spectral bound')
    check(R(568337638211,2**40)<G/kappa(0)==R(135849609,262816000)<R(568337638212,2**40),'dyadic')
    check(R(129,250)<G/kappa(0) and R(1,2**3322)<R(1,10**1000)<R(1,2**3321),'coupled radius')
    c=R('.005001')
    w=R('.000025')
    T=R(1,12)
    check((1+w/H)*R('.005')<c and 480*c*c<R('.110')**2,'shift')
    check(480+w+R('.220')<512 and R('1.999')-R('.220')/64>1 and R('.5')-2/H>R(1,3),'spiral')
    check(w*(R('.5')+R(1,64)+G*G)<R('.000014'),'angular comparison')
    check((R('12.4')-R('3.47')**2)*39>R('3.47')**2,'edge square')
    check(R('3.47')**2/44+R(1,160)<R('.30'),'first surcharge')
    check(R('12.4')/R('1.92')<R('6.7') and R('12.4')/R('1.295')<11,'edge bounds')
    check((60*c)**2<4*(R('.022')-86*c*c)*(R('1.25')-2*w),'mixed frequency')
    check(577*c*c<R('.015'),'growing angular')
    for margin,j,s,d in [(R('.24'),0,R('.5'),R('13.4')),(R('.418'),2,0,R(22))]:
        err=163*(G*G+2*G*T)+R('.022')*j+R('1.25')*(G*G+T*T)+d*T*T
        check(margin>err and margin-R('.88')*j-s+R('.84')*480*T*T>err,'circle margins')
        check(2*(R('.84')*480-163-d-R('1.25'))*T>326*G,'large t')
    # Positive x=-y. Bounds use exact signs of each polynomial monomial.
    lo,hi=1/(H+w),1/H
    ml,mh=[2*t*(1+b)*(3+b) for t in (lo,hi)]
    ql,qh=[3*t*b*(4+b) for t in (lo,hi)]
    for i in range(133):
        x,y=R(482+i,1000),R(483+i,1000)
        check(2-12*ml*x+12*qh*y*y<R('-.64'),'f second derivative')
        check(-R('.14')< -2*y+6*ml*x*x-4*qh*y**3 and -2*x+2*w*hi*y+6*mh*y*y-4*ql*x**3<R('.14'),'f prime')
        check(qh*(1-x)*(1/b-x)*(y-R(1,3))*(y+1/(4+b))<R('.06'),'f positive upper')
    h=R('.110')+w
    Y=R('.615')
    check(1-h*Y*Y>R('.95') and
       4*h*((R('.06')+Y*R('.14'))/R('.95')+2*h*Y*Y*R('.06')/R('.95')**2)<R('.10'),'correction derivative')
    check((R('.18')*R('1.02')-R('.03'))*R('.435')<R('.07'),'low frequency overlap')
    k=R(100,3)
    check(250+46*k+2*k*k<4006 and R('.90')*k==30 and 30*G==R('.084')
          and R('.084')**2<4*R('.8')*R('.99') and R('.19')*G*G<R('.01')
          and 4006+30+R('.19')+R('.8')<4037,'angular cutoff')
    print('PASS quartic, peak bounds, exact dyadics, Young estimates, row margins, angular bounds and chart overlaps')

def centers():
    # A comparison with earlier shooting centers. No existence inference uses this file.
    coords={}
    for line in (ROOT/'data/centers.txt').read_text().splitlines():
        p=line.split()
        i=int(p[1])
        check(i not in coords and p[:5]==['0',str(i),'512','7','8'] and len(p)==7,
              'ground center index')
        coords[i]=list(map(interval,p[5:]))
    check(len(coords)==4,'comparison centers')
    return coords

def check_mode(a,wr,wi,beta,q,d0):
    check(0<a[0]<=a[1]<R('.62') and wr[0]>0>wi[1] and beta[0]>0,'root coordinates')
    check(q[1]<R(1,4) and d0[1]<R(1,2),'contraction')
    check(overlap(beta,(-wi[1]/kappa(a[0]),-wi[0]/kappa(a[1]))),'normalized beta')
    for x in (a,wr,wi,beta):
        check(x[1]-x[0]<R(1,10**21),'root width')

def finite():
    m2=rows('modes')
    con=rows('connect')
    args=jobs()
    half=(R(1,2),)*2
    for i,line in enumerate(m2):
        check(len(line)==12 and line[:3]==args['modes'][i].split()[:3]==['2',str(int(i==0)),str(int(i==7))],'m2 key')
        vals=list(map(interval,line[3:]))
        a,wr,wi,lr,li,beta,slope,q,r=vals
        check_mode(a,wr,wi,beta,q,r)
        if i==0:
            check(beta==half and inside(slope,'-2.35653315','-2.35508896') and inside(a,'.3172461016129466905768732','.3172461016129466905768733'),'coupled contact')
        else:
            tag=R(args['modes'][i].split()[3])
            check(a[0]<=tag<=a[1] and (beta[0]>R('.5') if i in (1,2,9) else beta[1]<R('.5')),'fixed pole')
            if i==7:
                check(tag==orbit and a[1]>=tag+R(1,10**60) and beta[1]<R('.482209'),'orbit witness')
        j,*endpoints=args['connect'][i].split()
        check(i==int(j)==int(con[i][0]) and len(endpoints)==5,'link row')
        for x,t in zip(vals[:5],endpoints):
            check(inside(x,R(t)-R('2e-25'),R(t)+R('2e-25')),'connection box')
        check(interval(con[i][1])[0]>R('.161') and interval(con[i][2])[0]>R('3e-7'),'nonzero transmission')
    terms=[]
    for row in (ROOT/'data/intertwiner.tsv').read_text().splitlines()[1:]:
        j,p,*powers,c=row.split()
        if int(p)==0:
            t=R(c)
            terms.append('{'+','.join([j,*powers,str(t.numerator),str(t.denominator)])+'},')
    embedded=(C/'connect.cpp').read_text().split('const int rows[][9]={\n')[1].split('};')[0].splitlines()
    check(terms==embedded,'polynomial spin map')
    print('PASS coupled slopes, beta, spin transfer and interior wedges on 10 enclosures')
    ground=centers()
    contact=[]
    for i,v in enumerate(rows('joint')):
        m,cross=map(int,v[:2])
        check((m,cross)==[(2,1),(3,1),(4,1),(1,0),(2,0),(3,0)][i],'scalar case')
        check(args['joint'][i].split()[:2]==v[:2] and len(v)==15,'scalar fields')
        a,wr,wi=map(interval,v[2:5])
        lr,li=map(interval,v[5].replace('e-23,[','e-23 [').split())
        beta,slope,q,r,s,lam,ug,lg,wedge=map(interval,v[6:])
        check_mode(a,wr,wi,beta,q,r)
        if cross:
            check(beta==half and slope[1]<0,'transverse contact')
            contact.append(a)
        else:
            check(R(args['joint'][i].split()[2])==orbit and a[0]<=orbit<=a[1]-R('1e-60') and beta[0]>1,'fixed scalar')
        check(wedge[0]>R('1e-18') and s[0]>0 and lam[1]<1,'incoming and label')
        w=a[1]**2
        Xi=1+w/(H+w)
        om=wr[1]-wi[0]
        delta=w*(s[1]+om**2)+2*a[1]*Xi*m*om*(Xi-1)
        check(max(Xi**2*m*(m+1)+delta,lr[1]+2*a[1]*Xi*m*wr[1])<(m+1)*(m+2)-delta,'scalar angular gap')
        p=int(a[0]*512/R('.9'))
        check(a[1]*512/R('.9')<p+1,'panel span')
        for val,ratio,center,rad in [(s,ug,ground[p][0],R(1,16)),(lam,lg,ground[p][1],R(1,128))]:
            check(overlap(ratio,(2*val[0]/kappa(a[0]),2*val[1]/kappa(a[1]))),'ground normalization')
            check(inside(ratio,center[1]-rad,center[0]+rad),'ground center comparison')
    check(R('.435')<contact[2][0]<contact[2][1]<contact[1][0]<contact[1][1]<contact[0][0],'spin order')
    _,a,b1,slope,shift=map(interval,rows('asymptotic')[0])
    check(a[0]<=orbit<=a[1] and slope[1]<0<b1[0] and inside(shift,'.30394017024547479444','.30394017024547479445'),'tail')
    check(overlap(shift,(-b1[0]/slope[0],-b1[1]/slope[1])),'tail ratio')
    print('PASS scalar angular labels, ground center comparison, 6 transmission tests, 3 local contacts above .435 and positive asymptotic shift')

def main():
    receipts()
    covers()
    inequalities()
    finite()
    for cmd in [('lean/export.py','--check'),('lean/verify.py','--check-log')]:
        sys.stdout.flush()
        subprocess.run([sys.executable,'-B',*cmd],check=True)
    print('PASS R2 numerical tables, arithmetic and stored Lean results')


if __name__=='__main__':
    main()
