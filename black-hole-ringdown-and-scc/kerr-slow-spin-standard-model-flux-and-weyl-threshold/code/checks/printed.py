"""Verify the publication's extracted numeric tokens. Run after run.sh.
Arguments are the output of pdftotext -raw, manuscript.tex and manuscript.bbl.
Numbers in equations include indices. Merged powers refer to Poppler text.
"""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import re,sys
def need(test, *msg):
    if not test: raise ValueError(msg)
def read(p): return Path(p).read_text()
def nums(s):return re.findall(r'\d+\.\d+|\.\d+|\d+',s)
def ball(t):
    m,r=t.strip('[]').split(' +/- ')
    return Q(m)-Q(r),Q(m)+Q(r)
def close(x,y,n):
    need(abs(Q(x)-Q(y))<=Q(1,2*10**n),'rounding',x,y)
raw,tex,bib=map(read,sys.argv[1:])
pages=raw.rstrip('\n\f').split('\f')
need(len(pages)==34,'pages')
for i,page in enumerate(pages[1:],2):
    need(page.strip().split()[0]==str(i),'folio',i)
p=raw.replace('−','-')
e=read('evidence/validation.log')
rows=[tuple(map(int,l.split())) for l in read('data/rows.txt').splitlines()]
need(len(rows)==84 and '1512 certified spin rows' in e,'ledger')
tables=p.split('TABLE VIII.')[1].split('\f')[0]
seen=[]
for c,part in enumerate(tables.split('TABLE IX.')):
    pair=[[],[]]
    for line in part.splitlines():
        if re.fullmatch(r'[-\d ]+',line.strip()) and len(line.split())==12:
            t=tuple(map(int,line.split()))
            for i in [0,1]:pair[i].append((c,)+t[6*i:6*i+6])
    seen+=pair[0]+pair[1]
need(seen==[(c,l,h,g,f,w,g+f+5*w) for c,l,h,g,f,w,a,b in rows],'all printed signed rows')
counts=Counter(rows=6*len(seen))
mixtures=[]
for n in (None,0,1,3,5,6):
    score=[]
    for chart in (0,1):
        m=min((g if n is None else g+f+n*w)*(1000000 if chart or n==6 else 1000000+3*l*l//2)
              for c,l,h,g,f,w,a,b in rows if c==chart)
        need(m%1000000==0,'score')
        score.append(m//1000000)
    need(' '.join(map(str,score)) in p,'minima',score)
    mixtures.append(min(score))
for index in [0,2,3,4]:
    v='0.%06d'%mixtures[index]
    need(nums(p).count(v)>=2 and Q(v)==Q(mixtures[index],10**6),'floors',v)
need(Q(36,10)-Q(1000000,530**2)==Q(562,14045) and Q(36,10)*Q(53,100)**2==Q('1.01124'),'overlap')
need(Q('0.0167')/Q('0.001')==Q('16.7'),'change')
need(all(str(v) in p for v in (84*3*6,210*48*60,208*144*400,132*88,800,500,700*3)),'counts')
limit=e.split('expanded512-osc.log 512 True 387 1260')[1]
centers=[]
for j in (4,2,1):
    m,r=re.search(r'^'+str(j)+r' tail .* total \[(.*?) \+/- (.*?)e-40\]',limit,re.M).groups()
    need(re.search(re.escape(m)+r' '+re.escape(r)+r' *× *10-40',p),'coefficient',j)
    centers.append(Q(m))
q='575.674714380960735851961983758602625'
lo,hi=map(Q,re.search(r'^critical ratio (\S+) (\S+)',e,re.M).groups())
a,b='575.6747143809607358519619','575.6747143809607358519620'
need(575<Q(a)<lo<hi<Q(b)<576 and a in p and b in p,'strict interval')
need(p.count(q)==2 and 'critical ['+q+' +/- 2.88e-34]' in limit,'extended')
need('±3×10-34' in p.replace(' ','') and Q('2.88e-34')<Q('3e-34'),'radius')
need(Q(a)<Q(q)-Q('3e-34')<Q(q)+Q('3e-34')<Q(b),'nesting')
g,f,w=centers
need(abs(-(g+f)/w-Q(q))<Q('3e-34') and w<0,'division')
for n in (3,575,576):
    target=re.search(r'^N '+str(n)+r' (\S+) (\S+)',e,re.M)
    v=g+f+n*w
    need(Q(target[1])<=v<=Q(target[2]),n)
    digits=16 if n==3 else 18
    literal=next(x for x in nums(p) if x.startswith({3:'0.193525',575:'0.0002280',576:'0.0001099'}[n]))
    close(abs(v),literal,digits)
    if n==3:need(v<Q('0.19353'),n)
    else:need(abs(v)>(n+2)*Q('3.641e-11') and (v>0)==(n==575),n)
need('10156' in p and '3.641×10-11' in p.replace(' ','') and
     ball(re.search(r'^matching (\[.*\])',e,re.M)[1])[1]<Q('3.640654e-11')<Q('3.641e-11'),'far')
need(578*Q('3.641e-11')<Q('2.105e-8'),'far mixture')
bad=(Q('0.195353728561515323')-Q('0.0008149204643907888'))/Q('0.000337933432747455526')
need(Q('575.6719792874')<=bad<Q('575.6719792875')<Q('575.672'),'old corner')
for row in re.findall(r'^j=\d chart=0 l=0 h=20 target=.* net (\[.*\])',read('evidence/components.log'),re.M):
    x=abs(sum(ball(row))/2)
    need(any(abs(Q(t)-x)<=Q(1,2*10**11) for t in nums(p) if t.startswith('.0')),'alternate',row)
for center in ('0.922017','0.749732','0.484734'):
    need('old ['+center+' +/- ' in e and center[1:] in p,'angular mass',center)
ex=read('logs/arm/256.4.exterior')
for key,v in zip('tail small_p large_t large_p small_b t_above_30 large_delta large_b translated_t_above_4_within'.split(),
                 '1.1828 8.1923 5.9957 1.3300 6.6326 1.5117 8.5681 1.0376 1.4608'.split()):
    m,k=re.search('^'+key+r' \[(.*?)e-(\d+) ',ex,re.M).groups()
    close(m,v,4)
    need(v+'×10-'+k in p,'exterior',v,k)
for value in ('8.805170×10-6','1.5280303×10-5'):
    need(value in p,'charge',value)
gain=re.search(r'^row 0 0 20 (.*)',read('logs/arm/256.4.cover'),re.M)[1]
for v,t in zip(re.findall(r'\[(.*?) \+/-',gain),('.019354303488','.000649352644','.000094254208','.001887445585')):
    close(v,t,12)
    need(t in p,t)
for x in ('.04249245','.00256746','.00087533'):
    need(x in p and x in read('evidence/spot.log'),x)
failures=[tuple(map(int,y)) for y in re.findall(r'violations of the sum (\d+) violations of the gain (\d+)',read('evidence/differential.log'))]
need(failures[::2]==[(0,0)]*3 and failures[1::2]==[(126,174),(92,171),(78,154)] and sum(a for a,b in failures)==296,'differential')
need('checked 100 axioms' in read('evidence/formal.txt') and '34 separate proof failures' in read('evidence/formal.txt') and '10 separate proof failures' in read('evidence/formal.txt'),'formal receipt')
# Check directed bounds and rounded displays against packed results.
squeezed=re.sub(r'\s+','',p)
def printed(value):
    t=value.replace('e-','×10-').replace('e+','×10')
    need(t in squeezed,'display',t)
for j,bound in [(4,'2.84e-11'),(2,'2.64e-12'),(1,'7.64e-13')]:
    need(Q(re.search(r'^max absolute row spread j '+str(j)+r' (\S+)',e,re.M)[1])<Q(bound),j)
    printed(bound)
for x,v in zip(re.findall(r'\[.*?\]',re.search(r'^independent exterior (.*)',e,re.M)[1]),
               ('8.8051696902390e-6','1.5280302886827e-5')):
    need(ball(x)[1]<Q(v),x)
    printed(v)
for x,v in zip(re.search(r'^exterior log margins (\S+) (\S+)',e,re.M).groups(),('3.09761e-13','1.13173e-13')):
    need(Q(x)>Q(v),x)
    printed(v)
need(Q(re.search(r'^smallest raw slack (\S+)',e,re.M)[1])>Q('7.15578e-7'),'slack')
printed('7.15578e-7')
for v in re.findall(r' residual (\[.*?\]) second',e):
    need(ball(v)[1]<Q('1.3e-14'),'witness')
for j,(old,rad,new,err,power) in enumerate((
 ('0.484734','6.28e-7','2.07','.00741',8),('0.749732','5.95e-7','1.319','.000939',7),
 ('0.922017','3.63e-7','1.733','.000855',6))):
    c1,c2=re.findall(r'^correct (\[.*?\]) old (\[.*?\])',e,re.M)[j]
    need(ball(c1)==((Q(new)-Q(err))/10**power,(Q(new)+Q(err))/10**power) and
         ball(c2)==(Q(old)-Q(rad),Q(old)+Q(rad)),j)
    printed('('+new+'±'+err+')e-'+str(power))
    printed(old[1:]+'±'+rad)
contour=read('evidence/contours.log')
for u,v in zip(re.findall(r'complex box \d log upper (\[.*?\])',contour)[-4:],('43.969','192.034','86.430','287.769')):
    need(ball(u)[1]<Q(v),u)
    printed(v)
for i,t in enumerate(('-.0268','-.1444','-.0440')):
    u=re.findall(r'face '+str(i)+r' maximum excess (\[.*?\])',contour)
    need(len(u)==2 and max(ball(x)[1] for x in u)<Q(t),t)
    printed(t)
costs=[ball(x)[1] for x in re.findall(r'\[.*?\]',re.search(r'^truncation (.*)',limit,re.M)[1])]
for u,v in zip((costs[0],costs[1],sum(costs[2:])),('1.4e-45','1.606e-40','3.76e-46')):
    need(u<Q(v),v)
    printed(v)
for file in Path('logs').glob('*/*.complex'):
    need(ball(read(file).split(' total ')[1].strip())[1]<Q('1.066e-30'),file)
for file in Path('logs').glob('*/*.join'):
    need(max(ball(x)[1] for x in re.findall('moment (\\[.*?\\]) comparison',read(file)))<Q('9.11e19'),file)
    need(max(ball(x)[1] for x in re.findall('matching error (\\[.*?\\])',read(file)))<Q('3.641e-11'),file)
print('directed budgets, spread, angular witness, contour and matching displays verified')
# The printed bibliography has its own independent sequence of reference numbers.
# Strip URL fields before checking visible title/identifier/publication numbers.
refraw='\n'.join(pag.split('\n',1)[1] for pag in pages[-2:])
items=bib.split('\\bibitem{')[1:]
need(len(items)==32,'bibliography')
expected=[]
for i,item in enumerate(items,1):
    content=re.sub(r'\\href\{[^}]+\}','',item.split('}',1)[1])
    expected+=[str(i)]+nums(content)
need(nums(refraw)==expected,'visible reference sequence',nums(refraw),expected)
counts['bibliography']=len(expected)
counts['folios']=33
# The separate rows and references above are removed before the scalar pass.
body='\n'.join([pages[0]]+[s.split('\n',1)[1] for s in pages[1:-2]])
body='\n'.join(line for line in body.splitlines() if not (re.fullmatch(r'[-−\d ]+',line.strip()) and len(line.split())==12))
# Equation numbers, powers, section numbering and plot coordinates are editorial tokens.
fig=' '.join(read(f'figures/{f}.tex') for f in ('bounds','ladder','sites','frame'))
sources=set(nums(tex+' '+fig))
figure_literals=set(nums(fig))
evidence=set(nums(' '.join(read('evidence/'+x) for x in ('validation.log','contours.log','formal.txt','spot.log','differential.log','components.log'))))
evidence.update(t[1:] for t in list(evidence) if t.startswith("0."))
for t in read('data/rows.txt').split():evidence.add(t.lstrip('-'))
# Approved exact analytic parameters in the displayed estimates, including scaled variables.
analytic=set('''.00011 .001 0.001 .004 .005 .01 .012 .014 .02 .026 .0288 .045 .0465 .05 .06 .093 .1 .10 .109 .12 .15 .2 .24 .25 .3 .325 .35 .40 .4 .43 .44 .48 .5 .53 .6 .659 .67 .69 0.7 .7 .8 .9 .94 .950 .97 1.001 1.07 1.3 1.43 1.5 1.6 1.7 1.8 1.9 1.93 2.30 2.4 2.40 2.55 3.286 3.3 3.6 3.7 3.9 4.2 4.5 5.5 9.2 16.8 25.6
36 38 40 42 45 46 48 49 50 52 54 56 60 63 64 69 76 80 88 96 100 120 128 130 132 139 144 160 172 190 193 200 207 208 210 216 235 248 254 256 260 262 310 316 320 323 360 363 384 387 400 420 460 484 496 500 512 530 560 575 576 640 720 755 800 992 1000 1260 1512 1572 2048 3000 3100 3600 4050 4096 4400 4432 8000 20000 100000'''.split())
derived=set('''0.0167 0.0109 0.0058 .000746 .000109 .000228 .000008805170 .000094254208 .000649352644 .000855 .000939 .001887445585 .00254354188 .00322762923 .00741 .01673038526 .019354303488 .0268 .0440 .1444 0.1935250157988832 0.19353 1.01124 1.0376 1.066 1.13173 1.1828 1.19 1.3300 1.4 1.4608 1.5117 1.5280302886827 1.5280303 1.606 2.105 2.64 2.84 2.86 3.09761 3.640654 3.641 3.76 5.9957 6.6326 7.15578 7.64 8.1923 8.5681 8.8051696902390 8.805170 9.11 16.7 43.969 86.430 192.034 287.769 575.6719792874 575.672 0.000109924365408329 0.000228007467339126 0.010930 0.04432 95 296 562 650 1285 1386 1800 1888 2100 4723 5838 6728 10930 12070 13476 14045 14741 16712 19354 20614 11616 604800 11980800'''.split())
derived.update((a,b,str(mixtures[4])))
need("smallest raw slack" in e and "(0, 2200, 2300, 1)" in e and "[2.2,2.3]" in p,'least slack')
derived.update(('2.2','2.3'))
merged={str(b)+str(j) for b,j in [(80,2),(15,2),(2,36),(2,62),(2,83),(28,2),(4050,2),(500,6),(700,6)]+[(10,k) for k in (4,6,7,10,11,12,13,15,19,23,156)]}
missing=[]
for line in body.splitlines():
    for token in nums(line):
        if token.isdigit() and int(token)<=34:cat='indices and small integers'
        elif token in merged:cat='merged powers'
        elif token in derived:cat='derived or rounded'
        elif token in analytic:cat='analytic and mesh parameters'
        elif token in evidence:cat='evidence literals'
        elif token in figure_literals:cat='figure labels'
        elif (token.isdigit() and int(token)<=34) or (token.startswith('.') and token[1:].isdigit() and int(token[1:])<=34 and ('(' in line or 'FLINT' in line or 'Lean' in line)):cat='indices and labels'
        elif token in ('4.37','3.0','3.6','1973','1974','2026','86','2.1'):cat='versions and dates'
        else:missing.append((token,line));continue
        if token not in sources and cat not in ('indices and small integers','merged powers','indices and labels') and not re.fullmatch(r'\.\d{1,2}',token):
            if token not in ('604800','11980800','11616'):missing.append((token,'absent from sources'));continue
        counts[cat]+=1
print('unmapped',missing[:40])
print('all extracted number tokens',len(nums(raw)),'covered',sum(counts.values()),dict(counts))
need(not missing and len(nums(raw))==sum(counts.values()),'coverage')
print('PASS all signed rows, chart minima, coefficient balls, thresholds, bibliography and token register')
