"""Verify extracted numerical tables against the deposited records. Run from archive root."""
from decimal import Decimal as D, getcontext
from pathlib import Path
import re,sys
if not __debug__:raise RuntimeError('Assertions required')
getcontext().prec=90
text=Path(sys.argv[1]).read_text().replace('−','-')
def read(name):return Path(name).read_text().splitlines()
def ev(name):return read('evidence/'+name)
def groups(s):return re.findall(r'\[([^\]]+)\]',s)
def ball(s):
    m,r=map(D,s.strip('[]').split(' +/- '))
    return (m-r,m+r)
def rounded(token,interval):
    val=D(token.replace('×10','e'))
    half=D('0.5').scaleb(val.as_tuple().exponent)
    lo,hi=interval
    assert val-half<lo<=hi<val+half,(token,lo,hi)
def scalar(token,value):rounded(token,(D(value),D(value)))
def vals(line):
    return re.findall(r'[+-]?\d+\.\d+(?:×10[+-]?\d+)?',line)
def tab(n):
    s=text.split('TABLE '+n+'.',1)[1]
    return [l.strip() for l in s.splitlines() if len(vals(l))>=2 and l.strip().startswith(('Graviton ','Photon ','Light ','Massless SM + graviton ','Real scalar ','Weyl ','Scalar '))]
order='grav pg light photon full scalar'.split()
labels=['Graviton','Photon + graviton','Light','Photon','Massless SM + graviton','Real scalar']
counts=['0001','0011','0311','0010','4 45 12 1','1000']
def rows(n,labels=labels):
    ans=tab(n)[:len(labels)]
    for v,l in zip(ans,labels,strict=True):assert v.startswith(l+' '),(n,v)
    return list(map(vals,ans))
bounds=read('records/bounds.log')
roots={tuple(line.split()[:2]):list(map(ball,groups(line))) for line in bounds if 'pole area equator' in line}
raw={line.split('\t')[0]:line.split('\t')[1:] for line in ev('darwin.response.512')}
table3=rows('III',labels*2)
for i,f in enumerate(order):
    r=roots[f,'QA']
    row=tab('I')[i]
    assert row.endswith('Equator' if i in (3,5) else 'Poles')
    assert re.search(r'\((.*?)\)',row)[1].replace(', ',' ' if i==4 else '')==counts[i]
    for v,rng in zip(rows('I')[i],sorted(r),strict=True):rounded(v,rng)
    for j,k in enumerate(['QA','HE']):
        src=[l.split() for l in ev('sources.txt') if l.startswith(f+' '+k+' ')]
        assert len(src)==9 and all(D(y[2])-D(x[2])==D('.0006') for x,y in zip(src,src[1:]))
        assert D(rows('II')[i][j])==D(src[4][2])
        for token,rng,idx in zip(table3[i+j*6],roots[f,k],[0,2,3],strict=True):
            rounded(token,rng)
            low,high=ball(raw[f+' '+k][idx])
            assert low<=rng[0]<=rng[1]<=high
print('I-III: six field counts, orientations, 12 centers, 18 ordered and 36 fixed-order contact roundings OK')
band={tuple(v.split()[j] for j in (0,2)):v.split('\t') for v in ev('darwin.band.512')}
ends={tuple(v.split()[j] for j in (0,2)):v.split('\t') for v in ev('darwin.end.512')}
transfer=ev('darwin.transfer.512')
for f,tag,items,bud in zip(order,'DAFEGH',rows('IV'),rows('VI'),strict=True):
    s,p,e,l,h=items
    r=band[tag,f]
    assert D(s)==D(r[0].split()[1])
    rounded(p,ball(r[2]));rounded(e,ball(r[3]))
    for suffix,v in zip('01',[l,h]):
        assert D(v)==D(ends[('P' if tag=='A' else tag)+suffix,f][0].split()[1])
    u,v=bud
    line,=[w for w in transfer[:6] if D(w.split()[0])==D(s)]
    tail,margin,_=map(ball,groups(line))
    assert tail[1]<D(u.replace('×10','e'))<D(v.replace('×10','e'))<margin[0]
print('IV, VI: 12 signed endpoints, central and flanking spins, 6 wing bounds and 6 strict allowances OK')
diag=ev('diagnostics.txt')
data=[r for r in diag if 'unweighted kA' in r]
for r,idx in zip(rows('V',['Graviton','Photon','Weyl','Scalar']),[0,1,4,-1],strict=True):
    w=data[idx].split('total ')[1].replace('lowest l ','').split()
    for i,j in zip([1,2,3,4],[0,1,3,2]):scalar(r[i],w[j])
print('V: 16 floating balance entries OK')
for f,items in zip(['pg','light','full'],rows('VII',labels[1:3]+labels[4:5]),strict=True):
    assert len(items)==6
    for i,line in enumerate(l for l in transfer if l.startswith(f+' ')):
        a,b=[D(u).scaleb(-12) for u in groups(line)[0].split(',')]
        assert D(items[2*i])<=a<b<=D(items[2*i+1])
jobs=text.split('TABLE VIII.',1)[1]
count=0
for row in ev('bands.txt'):
    tag,a,mask,L,q=row.split()
    line,=[v for v in jobs.splitlines() if re.match(r'^\s*'+tag+r'\s+0\.',v)]
    assert D(line.split()[1])==D(a) and line.split()[-2]==L
    n={int(v[0].split()[-1]) for (k,_),v in band.items() if k==tag}
    assert n=={int(line.split()[-1])}
    count+=n.pop()
assert count==33536 and 6*count==201216
print('VII-VIII: nine Page brackets and eight central job counts, spins and cutoffs OK')
for t,b in zip(['0.945097016','0.944702097','0.944497615'],roots['weyl','QA']):
    rounded(t,b);assert t in text
for line,tokens in zip([r for r in read('records/tower.log') if 'pole area equator' in r],[(None,None,'0.944497661'),('0.945097059','0.944702142','0.944497662')],strict=True):
    for t,b in zip(tokens,groups(line)):
        if t:rounded(t,ball(b));assert t in text
for key,p,e in [('pg D 0.872700','8.50342443e-5','-7.99168078e-5'),('pg Q 0.872700','-0.00169085','-0.00143461')]:
    for v,b in zip([p,e],raw[key]):rounded(v,ball(b))
for u,b in zip(['-5.31862e-4','-5.60637e-4'],band['A','scalar'][2:4]):rounded(u,ball(b))
for u,b in zip(['-0.0003781548565','0.0000137191372'],groups(transfer[6])[:2]):rounded(u,ball(b))
rounded('40.70456794',ball(groups(next(r for r in bounds if 'cap degrees' in r))[0]))
rounded('0.9201943145495289',roots['full','HE'][0])
assert '0.920194314,' in '\n'.join(ev('numeric.csv'))
for f,v,t in zip(['pg','light','full'],['0.07097654','0.27513757','0.44071457'],['0.00782','0.03235','0.08680']):
    r,=[l for l in diag if l.startswith(f+' cubic 0.998')]
    assert v in r and t in text and v in text
    scalar(t,r.split()[-1])
print('Additional Weyl roots, cap, signed profiles, interpolation distinction, Page examples OK')
