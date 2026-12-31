"""Verify every visible decimal-digit token and the numerical displays in the paper."""
import re, json, os, hashlib, subprocess as sp, xml.etree.ElementTree as ET
from pathlib import Path
from decimal import Decimal as D,getcontext,ROUND_FLOOR
from collections import Counter
if not __debug__:raise SystemExit('Enable assertions')
os.chdir(Path(__file__).resolve().parent)
getcontext().prec=100
getcontext().Emin=-999999999
getcontext().Emax=999999999
paper=Path('paper/manuscript.pdf')
e=Path('evidence')
def tokens(file):
    b=sp.check_output(['pdftotext','-bbox',file,'-'])
    for p,page in enumerate(ET.fromstring(b).findall('.//{*}page'),1):
        for w in page:
            for v in re.findall(r'\d+(?:\.\d+)?',w.text or ''):
                yield p,v,w.text,float(w.get('xMin')),float(w.get('yMin'))
def lines(file):return Path(file).read_text().splitlines()
def bounds(line,key):
    a,b,p=map(int,re.search(r'\b'+key+r'=\[(-?\d+),(-?\d+)\]e-(\d+)',line).groups())
    return D(a).scaleb(-p),D(b).scaleb(-p)
def calc():
    main=lines('reduction/logs/arb512.log')
    aux=lines('bridge/logs/arb512.log')
    indep=[s.split() for s in lines('independent/independent512.log')]
    def pick(*prefix):
        hit=[r[len(prefix):] for r in indep if r[:len(prefix)]==list(map(str,prefix))]
        assert len(hit)==1,prefix
        return hit[0]
    def ball(x,rel='1e-45'):
        v=D(x);err=abs(v)*D(rel)
        return v-err,v+err
    def field(rows,start,key,index=0):
        return bounds([r for r in rows if r.startswith(start)][index],key)
    checks={}
    def note(s,basis):
        checks[s.lstrip('-')]=basis
    def display(s,interval,source,kind='prefix'):
        a,b=interval;v=D(s);h=D(1).scaleb(v.as_tuple().exponent)
        if kind=='prefix':assert v<=a<=b<v+h,(s,a,b)
        if kind=='round':assert v-h/2<a<=b<v+h/2,(s,a,b)
        if kind=='lower':assert v<a<=b,(s,a,b)
        if kind=='upper':assert a<=b<v,(s,a,b)
        for t in s.split('E'):note(t,source+' ('+kind+')')
    def both(lo,hi,interval,source):
        display(lo,interval,source,'lower')
        display(hi,interval,source,'upper')
    low,high=field(main,'G inf','value')
    g='734079444239892904116028977450936608181552'
    assert D(g).scaleb(-42)==low and D(int(g)+1).scaleb(-42)==high
    u,v=ball(pick('G','inf')[0]); assert low<u<v<high
    note(g,'reduction G inf, integer lower endpoint scaled by 10^-42')
    display('0.73407944423989290411602897745093660818',(low,high),'reduction G inf')
    for s,x in zip(['0.20273255405408219','0.40827722426035304','0.82222470125206972'],pick('window'),strict=True):
        display(s,ball(x),'independent window')
    display('0.01422125451772315',field(main,'AF ','large'),'reduction AF large')
    assert field(main,'AF ','large')[1]<D(1)/65
    display('1.373E-75',ball(pick('budget')[2]),'independent budget tail','upper')
    for n,s in enumerate('4.8409 8.8407 8.4891 7.1559 6.1295 5.5070 5.1441 4.9242'.split(),2):
        display(s,ball(pick('doubling',n)[0]),'independent doubling '+str(n))
    for n,s in zip([8,12,16,24,32],'-0.02290234 0.27038155 0.36896771 0.42829053 0.44727260'.split(),strict=True):
        display(s,ball(pick('signed',n)[0]),'independent signed '+str(n),'round')
    assert field(aux,'saddle N=12 ','B',-1)[0]>0
    display('1.15539757727596128E-172500',ball(pick('grid','S',5,10)[0]),'independent grid S 5 10')
    flow=[r.split() for r in main if r.startswith('flow ')]
    assert len(flow)==902 and sum(1 for r in flow if r[3]=='0')==82
    assert len(flow)*3==2706 and len(flow)-82==820
    def pos(t,k):return sum(r[8]=='+' for r in flow if r[1]==t and int(r[3])==k)
    assert pos('S',1)==38 and sum(pos('S',k) for k in range(2,11))==0
    assert pos('A',1)==40 and pos('A',10)==37
    for s in '38 37 41 82 902 820 2706'.split():note(s,'flow grid cardinality or sign count')
    a,b=field(aux,'start 1 ','cut')
    assert (a,b)==(D('.2002245631455311'),D('.2002245631455312'))
    note('0.2002245631455311','bridge start cut, lower endpoint')
    assert Counter(row[1] for row in indep if row[0]=='step')=={'1':55,'0':96}
    for z,b,u,c,j,k in [(23,'1.09571694','0.502522','0.601184',6,8),(30,'1.39067926','0.593854','0.676948',9,11),(40,'1.77958334','0.679187','0.741641',13,14),(60,'2.47929981','0.774719','0.810138',21,22)]:
        display(b,ball(pick('input',0,z)[0]),'independent input 0 '+str(z),'round')
        display(u,ball(pick('step',1,z,1)[0],'1e-22'),'independent step 1 '+str(z)+' 1','round')
        display(c,ball(pick('step',0,z,24)[0],'1e-22'),'independent step 0 '+str(z)+' 24','round')
        assert pick('entry',1,z)==[str(j),str(k)] and pick('entry',0,z)==['0','0']
    display('0.25751180683317054683',field(main,'AF ','c'),'reduction AF c')
    display('0.00751',field(main,'AF ','gap'),'reduction AF gap','lower')
    display('1.92568097375227511110',field(main,'AF ','b'),'reduction AF b')
    display('0.68654',field(main,'U 2 ','low'),'reduction U 2 low','lower')
    display('0.2326767157',field(main,'U 2 ','cost'),'reduction U 2 cost')
    display('1.54',field(aux,'gain ','mean'),'bridge gain mean','lower')
    display('0.07149223',field(aux,'coupled ','guarantee'),'bridge coupled guarantee')
    display('0.15984868',field(aux,'coupled ','multiplier'),'bridge coupled multiplier')
    for case,s,q in [('8 7','0.058455934817','-0.063253518526'),('14 20','0.050944252989','-0.005246639437'),('16 26','0.050471819407','-0.001664067996'),('8 4','0.019214719597','-0.000322822229')]:
        tag='flux '+case+' '
        display(s,field(main,tag,'delta'),'reduction '+tag+'delta','round')
        display(q,field(main,tag,'Q'),'reduction '+tag+'Q','round')
    r=pick('trial');assert r[0]=='1024' and 8**4==4096 and 4096*6==24576 and 4*4**4==1024
    display('0.01921471959676955',ball(r[1]),'independent trial')
    display('0.01921',ball(r[1]),'independent trial','round')
    both('-0.00032282222867320','-0.00032282222867318',ball(r[2]),'independent trial')
    r=pick('perturbed')
    both('0.01921462657198574','0.01921462657198576',ball(r[0]),'independent perturbed')
    both('-0.00025680108035953','-0.00025680108035951',ball(r[1]),'independent perturbed')
    both('2.9861E-12','3.0139E-12',field(aux,'exact4 1 ','minusD',1),'bridge exact4 1 second input')
    both('2.8307E-12','3.1693E-12',field(aux,'gauss 1 ','integral',1),'bridge gauss 1 second input')
    assert 65537==256**2+1 and 120==12*2+12*8 and 160==32*5 and 10240==160*64
    assert D('0.8232')/2==D('0.4116') and D(512)/255<=D('2.01')
    assert D('2.01')*D('1.01')*D('1.008')<D('2.1')==2*D('1.05')
    assert 1-5*D('.2')**4==D('.992') and 1+5*D('.2')**4==D('1.008')
    for s in '2.01 2.1 0.992 1.008 1.05'.split():note(s,'independent-face Taylor bound')
    for s in '4.1 42.90 5.22 5.24 3.1'.split():note(s,'cited theorem, counting factor or equation reference')
    for s in '2.3 0.8232 0.99999999 0.5 0.4116 0.4 0.10 0.3 0.04 0.40 0.28 1.01 0.004 0.001 0.8 18.5'.split():note(s,'specified input, scale or comparison parameter')
    note('4.37','Lean toolchain and both compilation receipts')
    return checks
def check():
    known=calc()
    info=json.loads((e/'numbers.json').read_text())
    assert info['sha256']==hashlib.sha256(paper.read_bytes()).hexdigest()
    data=info['records']
    files={f:lines('paper/'+f) for f in ['manuscript.tex','manuscript.bbl']}
    fig={p:Counter(v for _,v,*_ in tokens('paper/figures/'+name+'.pdf')) for p,name in [(17,'spectrum'),(22,'flows'),(28,'cells')]}
    actual=Counter();counters=Counter()
    for (p,v,word,x,y),(pg,val,src,role) in zip(tokens(paper),data,strict=True):
        assert (p,v)==(pg,val)
        actual[p]+=1
        if src:
            assert ''.join(files[f][l-1][c-1] for f,l,c in src)==v.replace('.','')
            if src[0][0]=='manuscript.tex' and '.' in v:assert v in known,v
        elif role=='figure':
            fig[p][v]-=1
        elif role=='page':
            assert str(p)==v and y<55
        else:
            assert v.isdigit() and 1<=int(v)<=22 and role=='counter'
        counters[role]+=1
    assert all(all(v==0 for v in c.values()) for c in fig.values())
    assert len(data)==sum(actual.values())==2066 and len(actual)==34
    assert sum(len(v.replace('.','')) for _,v,_,_ in data)==3355
    text=sp.check_output(['pdftotext','-layout',paper,'-']).decode()
    assert Counter(re.findall(r'\d',text))==Counter(d for _,v,_,_ in data for d in v if d.isdigit())
    for x in known:assert any(v==x and t for _,v,t,_ in data),x
    assert len((e/'numerals.tsv').read_text().splitlines())==len(data)+1
    print(len(data),'tokens and 3355 digits verified',dict(counters))
if __name__=='__main__':check()

