"""Reproduce the v3 drawing coordinates, published fit and independent comparisons."""
import csv,io,sys,math,json,re,zlib,hashlib,cmath
from pathlib import Path
from decimal import Decimal as D,getcontext
import fig3
getcontext().prec=60
def extract(pdf):
    if fig3.extract(pdf)!=Path('fig3.csv').read_text():raise ValueError('Fig. 3')
    b=Path(pdf).read_bytes()
    parts=[]
    for p in re.finditer(rb'\bstream\r?\n',b):
        try:t=zlib.decompress(b[p.end():]).decode('latin1')
        except zlib.error:continue
        if '0.5019607843 G' in t and '0.75 0 0.75' in t:
            parts.append(t)
    def paths(token):
        t,=[t for t in parts if token in t]
        xy=re.findall(r'(?m)^([\d.]+ [\d.]+ m\n(?:[\d.]+ [\d.]+ l\n){19})\nS',t)
        if len(xy)!=3:raise ValueError('wrong path count',len(xy))
        for path,color in zip(xy,['0.5019607843 G','2 J 2.5 w','0.75 0 0.75']):
            if color not in t[:t.index(path)][-110:]:raise ValueError('stroke')
        curves=[[[D(x) for x in v.split()[:2]] for v in curve.splitlines()] for curve in xy]
        for c in curves:
            for j,(x,y) in enumerate(c):
                if abs(x-c[0][0]-(c[-1][0]-c[0][0])*j/19)>D('2e-6'):raise ValueError('grid')
        return [[y for x,y in c] for c in curves]
    A=paths('387.189145 m')
    P=paths('117.499975 m')
    lines=['spin,total_abs,total_arg,dir_abs,dir_arg,mix_abs,mix_arg']
    for k in range(20):
        row=[str(D(k)/20)]
        for j in range(3):
            amp=D('.08')+D('.08')*(A[j][k]-D('183.559535'))/D('221.902209') if j<2 else D('.0164')+D('.0002')*(A[j][k]-D('82.905212'))/D('54.309308')
            phase=D('.5')*(P[j][k]-D('150.061731'))/D('239.884615')
            row.extend(format(x,'.12f') for x in [amp,phase])
        lines.append(','.join(row))
    return '\n'.join(lines)+'\n'
def load():
    r={d['spin']:d for d in map(json.loads,open('spins.jsonl'))}
    for path in Path('records/points').glob('*.jsonl'):
        d=json.loads(path.read_text())
        r[d['spin']]=d
    return r
def val(d,k,j):return D(sum(d[k][j]))/D(2*10**34)
def number(d,k):return complex(*[float(val(d,k,j)) for j in (0,1)])
def csvtext(rows):
    s=io.StringIO()
    csv.writer(s,lineterminator='\n').writerows(rows)
    return s.getvalue()
def comparisons():
    rows=load()
    F=list(csv.DictReader(open('fig1.csv')));G=list(csv.DictReader(open('fig3.csv')))
    polys=['.137 -.00485 .0167 -.2604 .8975 -1.617 1.434 -.5063','-.08375 .09052 .1573 -.947 3.078 -5.277 4.554 -1.574']
    out=[['spin','black','blue','green','II','Sdir','Ydir','blackPhase','bluePhase','greenPhase','III','SdirPhase','YdirPhase','gray','Stotal','Ytotal','grayPhase','StotalPhase','YtotalPhase','magenta','Smix','magentaPhase','SmixPhase','II_Y_pct']]
    for f,g in zip(F,G,strict=True):
        a=f['spin']
        if a!=g['spin']:raise ValueError('grid')
        row=rows[a];v=[a]
        for i,s in enumerate(['abs','arg']):
            y=D(0)
            for u in polys[i].split()[::-1]:y=D(u)+D(a)*y
            if i==0:err=(y/val(row,'Y_dir',2)-1)*100
            v.extend([f['dir_'+s],g['blue_'+s],g['green_'+s],format(y,'.12f')]+[format(val(row,k+'_dir',2+i),'.12f') for k in 'SY'])
        for c in ['total','mix']:
            for i,s in enumerate(['abs','arg']):
                v.extend([f[c+'_'+s]]+[format(val(row,k+'_'+c,2+i),'.12f') for k in ('SY' if c=='total' else 'S')])
        out.append(v+[format(err,'.8f')])
    Z=[['spin','S34_re','S34_im','Ytotal_re','Ytotal_im','Stotal_re','Stotal_im','Y_inf','S_inf']]
    for a,x,y in csv.reader(io.StringIO('0,.1531,-.0104\n0.6864,.1399,-.0028\n0.692085,.1396,-.0027\n0.7464,.1369,-.0024\n0.8038,.1336,-.0021\n0.8578,.1297,-.0021')):
        q=[[val(rows[a],c+'_total',j) for j in [0,1]] for c in 'YS']
        Z.append([a,x,y]+[format(t,'.12f') for u in q for t in u]+[format(max(abs(s-D(x)),abs(t-D(y))),'.12f') for s,t in q])
    return csvtext(out),csvtext(Z)
def report():
    table,z=comparisons()
    data=list(csv.DictReader(io.StringIO(table)))
    for a,b in [('black','blue'),('II','blue'),('II','green'),('III','bluePhase'),('III','greenPhase'),('gray','Stotal'),('gray','Ytotal'),('magenta','Smix'),('magentaPhase','SmixPhase'),('blackPhase','bluePhase')]:
        v=[float(d[a])-float(d[b]) for d in data]
        print(a,b,'rms',math.sqrt(sum(t*t for t in v)/20),'max',max(map(abs,v)), 'from .55',max(map(abs,v[11:])), '0/.9',v[0],v[18])
    print(table.splitlines()[-1],z)
    row=load()['0']
    for k in ['S_dir','S_mix','S_total']:
        print(k,number(row,k),number(row,k)/number(row,'w')**2)
    for d in data[::18]:
        z=number(load()[d['spin']],'S_dir')
        def val2(m,p):return abs(z+cmath.rect(float(d[m]),float(d[p])))
        print(d['spin'],d['gray'],d['Stotal'],val2('magenta','magentaPhase'),val2('Smix','magentaPhase'),val2('magenta','SmixPhase'))
if __name__=='__main__':
    if len(sys.argv)>1:Path('fig1.csv').write_text(extract(sys.argv[1]))
    for p,v in zip(['comparison.csv','zhang.csv'],comparisons()):Path(p).write_text(v)
    report()
