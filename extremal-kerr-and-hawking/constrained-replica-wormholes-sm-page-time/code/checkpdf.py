from collections import Counter
import re,csv
from pathlib import Path
from decimal import Decimal as D, getcontext
getcontext().prec=100
def txt(p):return Path(p).read_text()
def num(t):return re.findall(r'\d+(?:\.\d+)?',t)
src=txt('manuscript.tex')
aux=txt('manuscript.aux')
bbl=txt('manuscript.bbl')
raw=txt('raw.txt')
nums=Counter(num(raw))
visible=src.split('\\title{',1)[1]
visible=visible.replace(r"\tenpower","10^14").replace(r"\eightyone","81^2")
visible=re.sub(r'\\setlength\{[^}]+\}\{[^}]+\}','',visible)
visible=re.sub(r'\\label\{[^}]+\}','',visible)
visible=re.sub(r'\\[dt]?frac(\d)(\d)',r'\1/\2',visible)
labels=dict(re.findall(r'^\\newlabel\{(\w+)\}\{\{([^}]+)\}',aux,re.M))
cites=dict(re.findall(r'^\\bibcite\{(\w+)\}\{\{(\d+)\}',aux,re.M))
def cite(m):
    c=[cites[a] for a in m[1].split(',')]
    return ' '.join(c if len(c)<3 else [c[0],c[-1]])
visible=re.sub(r'\\cite\{([^}]+)\}',cite,visible)
visible=re.sub(r'\\(?:eq)?ref\{(\w+)\}',lambda m:labels[m[1]],visible)
visible=re.sub(r'\\includegraphics.*','',visible)
bibliography=re.sub(r'\\href\{[^}]+\}','',bbl.split('{99}',1)[1])
bibliography=re.sub(r'\\bibitem\{(\w+)\}',lambda m:cites[m[1]],bibliography)
pages=[p for p in raw.split('\f') if p.strip()]
headers=Counter(str(i) for i in range(2,len(pages)+1))
for n,p in enumerate(pages[1:],2):assert p.strip().startswith(str(n)+'\n')
def seq(n):return Counter(str(j) for j in range(1,n+1))
eq=Counter()
for sec in visible.split('\\section{')[1:]:
    count=0
    for m in re.finditer(r'\\begin\{(equation|align|multline|gather)\}(.*?)\\end\{\1\}',sec,re.S):
        count+=1 if m[1] in ('multline','equation') else 1+m[2].count('\\\\')-m[2].count('\\nonumber')
    eq+=seq(count)
theorems=seq(len(re.findall(r'\\begin\{(theorem|proposition|definition|lemma|corollary|remark)\}',visible)))
subs=Counter()
for sec in visible.split('\\appendix')[1].split('\\section{')[1:]:
    subs+=seq(sec.count('\\subsection{'))
figs=seq(3)
for fig in ['age','radius','sections']:figs+=Counter(num(txt(fig+'.pdf.txt')))
expected=Counter(num(visible))+eq+Counter(num(bibliography))+headers+subs+theorems+figs
print('raw',nums.total(),'expected',expected.total(),'source+crossrefs',len(num(visible)),'bibliography',len(num(bibliography)),'pages',headers.total(),'floats',figs.total(),'eq',eq.total(),'sub',subs.total(),'theorems',theorems.total())
print('extra',nums-expected,'short',expected-nums)
print('extra decimals',sorted(s for s in nums if '.' in s and len(s)<8))

assert nums==expected
records={k:(D(lo),D(hi)) for k,lo,hi in list(csv.reader(open("results.csv")))[1:]}
for model,key,l,h in list(csv.reader(open('inputs/rates.csv')))[1:]:
    if model=='smg': records['smg_'+key]=D(l),D(h)
prices={}
def claim(token,key,method='nearest',scale=0):
    lo,hi=(v*D(10)**scale for v in records[key])
    n=D(token)
    if method=='nearest':assert lo.quantize(n)==hi.quantize(n)==n,(token,key,lo,hi)
    elif method=='representative':assert lo<=n<=hi,(token,key)
    elif method=='lower':assert n<=lo,(token,key,lo)
    elif method=='upper':assert n>=hi,(token,key,hi)
    elif method=='exact':assert lo<=n<=hi
    else:raise ValueError(method)
    assert token.replace('-','−') in raw,(token,'missing')
    if n<0:assert len(re.findall(re.escape(token.replace('-','−'))+'(?![0-9])',raw))==nums[token.lstrip('-')],('sign',token)
    prices[token.lstrip('-')]=[key,method,scale,token,str(lo),str(hi)]
for tok,key in [('0.01755013693078264','smg_P'),('0.361840614878268','smg_S'),('1.640691542648','k1'),('0.476067234326','k2'),('0.510261893988','page1'),('0.290162545458','page2_over_B'),('1.154700538379','stable_x_min'),('4.158402871356','stable_cost_min'),('0.429405477273','formal_x_at_page'),('-0.861708','formal_a1_at_page'),('-0.446833','formal_a2_at_page'),('0.244626','formal_a3_at_page'),('0.816834688887','page2_area'),('0.967076779540','earliest_stable_exchange'),('0.980068709714','equal_mass_exchange'),('20.67806508428','S1_over_B_at_equal_mass_exchange'),('-0.19191426252302510733600','lambda_GM2'),('0.76766','k_low')]:
    claim(tok,key)
claim('0.104992593863133','S2','representative')
claim('3.868240325898','stability_gap_at_page','lower')
claim('0.3546484316145','robust_gap','lower')
claim('0.767657050092100429344004376','k_low','exact')
claim('0.767657050092100429344004379','k_high','exact')
def pair(key,lo,hi,scale=0):
    claim(lo,key,'lower',scale)
    claim(hi,key,'upper',scale)
    assert any(lo.replace('-','−') in ln and hi.replace('-','−') in ln for ln in raw.splitlines()),key
for row in """formal_x_at_page 0.42940547727335 0.42940547727336
formal_a1_at_page -0.86170820206574 -0.86170820206572
formal_a2_at_page -0.44683280826293 -0.44683280826291
formal_a3_at_page 0.24462618140843 0.24462618140844
S2_spin0 0.002607187179307702 0.002607187179307746
S2_spin1 0.000971355279340156 0.000971355279340162
S2_spin2 0.000295729455084282 0.000295729455084335
S2_spin4 0.000022181541632481 0.000022181541632571
smg_P 0.017550136930782636 0.017550136930782639
smg_S 0.361840614878267941 0.361840614878268044
S2 0.104992593863132671 0.104992593863134688
k1 1.640691542647667961 1.640691542647668632
k2 0.476067234325908557 0.476067234325917759
page1 0.510261893987743521 0.510261893987743636
page2_over_B 0.290162545457907516 0.290162545457913243
page2_over_B 0.29016254545790 0.29016254545792
stability_gap_at_page 3.868240325898094912 3.868240325898100639""".splitlines(): pair(*row.split())
pair('y_low','-5.275072','-5.275071',14)
pair('dy_low','-4.548352','-4.548351',14)
pair('y_high','4.137176','4.137177',14)
pair('dy_high','3.566573','3.566574',14)
for n in ('0.000007','0.0005','0.0075','0.043','0.12','0.26','0.46','0.68','0.90','4.25'):
    assert n in txt('cpp/flux.hpp')
for n in ['frac(34,25)','frac(14,100)','frac(18,100)','frac(22,100)']:assert n in txt('cpp/flux.hpp')
for n in ['frac(119,100)','frac(21,100)']:assert n in txt('cpp/wave.hpp')
engineering=set('0.000007 0.0005 0.0075 0.043 0.12 0.26 0.46 0.68 0.90 4.25 1.36 0.14 0.18 0.22 0.19 0.21'.split())
externals=set('2.2 3.19 3.22 3.26 3.30 4.49 4.50 4.54 5.1 5.12'.split())
axis=set('0.2 0.4 0.5 0.6 0.8 0.94 0.96 0.98 1.5'.split())
decimals={k for k in nums if '.' in k}
identifiers=set(k for k in num(bibliography) if '.' in k)
assert decimals == set(prices)|engineering|externals|axis|identifiers,(decimals-(set(prices)|engineering|externals|axis|identifiers))
assert 3*3**2*3**2-16==227 and 3*4*9-16==23*4 and 27-16==11
assert [3*j*j-25 for j in (1,2,3)]==[-22,-13,2]
assert 46==2*15+16 and 100*4*225==16*75**2
assert 4+90+24+2==120 and 8+8+7+6==29
assert 512==16**2*2 and 507==13**2*3
assert len(cites)==35
assert re.search(r'AI Assistance Disclosure.*?released as research data\.',raw,re.S)
print('certified decimals',len(prices),'locations',sum(nums[v] for v in prices),'all decimal locations',sum(nums[v] for v in decimals))
print('PASS',nums.total(),'of',expected.total(),'printed numeric tokens')
with open('printed.csv','w') as f:
    w=csv.writer(f)
    w.writerow(['key','rule','exponent_of_ten','printed','scaled_lower','scaled_upper','occurrences'])
    for k,v in prices.items():w.writerow(v+[nums[k]])

