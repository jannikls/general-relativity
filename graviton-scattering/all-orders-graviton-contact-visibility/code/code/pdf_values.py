"""Check the ordered numeric occurrences of the release against the evidence.
Input is UTF-8 pdftotext -raw output and the matching references.bib.
Run from the root of the certificate distribution. See README.md for scope.
"""
from pathlib import Path
from fractions import Fraction
from decimal import Decimal
from collections import Counter,defaultdict
import re,sys,ast
def require(ok,context):
    if not ok: raise ValueError(context)
def log(name):return (Path("logs")/name).read_text()
def num(s):
    return [m.group() for m in token.finditer(s)]
token=re.compile(r"(?<!\d)(?:1,566|\d+(?:\.\d+)*)")
raw=Path(sys.argv[1]).read_text().replace("−","-")
bib=Path(sys.argv[2]).read_text()
pages=raw.split("\f")
require(not pages.pop() and len(pages)==37,"pagination")
records=[];body=[];refs=[];bibliography=False
for page,s in enumerate(pages,1):
    for line,txt in enumerate(s.splitlines(),1):
        nums=num(txt)
        if not nums:continue
        row=[page,line,txt,nums,[""]*len(nums)]
        records.append(row)
        if page>1 and line==1:
            require(txt==str(page),txt)
            row[4][0]="page"
            continue
        if txt.startswith("[1] M. Jiang"):bibliography=True
        (refs if bibliography else body).append(row)
def rowcheck(row,expected,role):
    require(row[3]==list(map(str,expected)),(role,row[2],expected))
    require(not any(row[4]),row)
    row[4][:]=[role]*len(expected)
def locate(needle):
    hits=[i for i,row in enumerate(body) if needle in row[2]]
    require(len(hits)==1,(needle,hits))
    return hits[0]
# Authoritative publication fields, in citation order.
pubs=dict(re.findall(r"@misc\{(\w+),.*?howpublished = \{(.*?)\}\s*\n\}",bib,re.S))
order="jiang chow spinor entire regge hilbert rsw young soft lovelocka lovelockb navarro second third metric effective chiral lorentz minimal quasi systems iso kerr ringdown master resum qnm signs causality waves eikonal islands matching loops multi elastic".split()
require(len(pubs)==len(order)==36,"bibliography")
expected=[u for j,k in enumerate(order,1) for u in [str(j),*num(pubs[k])]]
require([v for row in refs for v in row[3]]==expected,"bibliographic numbers")
for row in refs:rowcheck(row,row[3],"bibliography")
# Complete cells, exterior contributions and independent/directed residues.
cycles={};counts=Counter()
for line in log("cycles.txt").splitlines()[:-1]:
    m,h,d,*terms,n=map(int,line.replace("=","").split())
    require(sum(terms)==n,"exterior sum")
    cycles[m,h,d]=terms+[n]
    counts[m,2*m+d]+=n*(1+(2*h!=m))
def matrix(label,family):
    offset=5 if family in ["independent","degree18"] else 6
    name=label+(".balanced" if offset==5 else ".det")
    result={}
    if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
    for line in log(name).splitlines():
        a=line.split()
        if a[0]!=family:continue
        key=tuple(map(int,a[1:4]))
        residues=list(map(int,a[offset:offset+3]))
        require(residues==[int(a[-1])%p for p in (1000003,1000033,1000037)],"residue")
        require(all(residues) and int(a[4])==cycles[key][-1],"rank")
        result[key]=residues
    return result
direct=matrix("A","base")
for left,right in ((4,6),(7,8)):
    rows=[row for row in body if row[0]==(12 if left==4 else 14) and re.match(r"^\d \d \d ",row[2])]
    keys=[key for key in cycles if left<=key[0]<=right]
    require(len(rows)==len(keys),"ledger length")
    for row,key in zip(rows,keys):
        fields=[*key,*cycles[key],*direct.get(key,["–"]*3)]
        require(row[2].split()==list(map(str,fields)),row[2])
        rowcheck(row,[abs(x) for x in fields if x!="–"],"sector")
i=locate(r"W\m 4 5 6 7 8")
rowcheck(body[i],range(4,9),"cell")
for j,w in enumerate(range(8,21,2),1):
    fields=[w]+[counts.get((m,w),"–") for m in range(4,9)]
    require(body[i+j][2].split()==list(map(str,fields)),("cell",fields))
    rowcheck(body[i+j],[x for x in fields if x!="–"],"cell")
i=locate("h n ρ1 ρ2 ρ3")
for family in ["FC6","degree18"]:
    mat=matrix("A",family)
    for h in (3,4,6):
        i+=1
        rowcheck(body[i],[h,cycles[6,h,0][-1],*mat[6,h,0]],"product")
i=locate("Construction ρ1 ρ2 ρ3")
for family in ("base","independent"):
    for label in "AB":
        i+=1
        rowcheck(body[i],matrix(label,family)[8,8,4],"residue")
# Exact example and its two slopes.
rays=log("rays.txt")
L,R=ast.literal_eval(re.search(r"^point (.*)$",rays,re.M)[1].replace("] [","], ["))
i=locate("0 (20,-22)")
for j,(x,y) in enumerate(zip(L,R)):
    row=body[i+j]
    require(row[2]==("%d %s %s"%(j,str(x).replace(" ",""),str(y).replace(" ",""))),row[2])
    rowcheck(row,[j,*map(abs,x),*map(abs,y)],"spinors")
require("hard brackets 147 -549" in rays and "(0, 154), (3, 0), (4, -7)" in rays,"ray")
require("null sum P,E,H,mixed 2520 -9261" in rays and "generic patterns 29 of 30" in rays,"rays")
require(rays.count("trial,pair,")==120,"sample count")
require("exceptional ray 1 1 2 (4, 2, 4)" in rays and "raw degrees 8 12" in rays,"exceptional degree")
for slope,deg in [(1,4),(2,6)]:
    degree=(deg+2)//2
    i=locate(f"Slope α = {slope}")
    for j,nums in enumerate([[slope,degree],[1],[2],[0],[3],[4],[deg,2]]):
        rowcheck(body[i+j],nums,"ray-figure")
    rowcheck(body[locate(f"{slope} {deg} 2 {degree}")],[slope,deg,2,degree],"ray-degree")
for m,words in ((7,"Seven"),(8,"Eight")):
    i=locate(words+" legs total")
    vals=[counts[m,20],0,50,100,150]
    for h in range(m+1):
        vals.extend([cycles[m,max(h,m-h),20-2*m][-1],h])
    for j,x in enumerate(vals):rowcheck(body[i+j],[x],"sector-figure")
i=locate("-4 -2 2 4 6")
for j,vals in enumerate(([4,2,2,4,6],[1],[1],[1],[1],[1])):
    rowcheck(body[i+j],vals,"profile-axis")
# Demand both endpoints of every enclosing ball lie in each printed decimal bin.
labels="I1 I2 sigma1 sigma2 limit_F majorant_at_2^-80".split()
balls=defaultdict(list)
for filename in ("A.arb","B.arb","C.arb","A.overlap","B.overlap"):
    for key,c,r in re.findall(r"^(\S+) \[([^ ]+) \+/- ([^\]]+)\]",log(filename),re.M):
        m,e=map(lambda x:Fraction(Decimal(x)),(c,r))
        balls[key].append((m-e,m+e))
def decimal_bin(key,value,power=0):
    width=Fraction(1,10**len(value.split(".")[1]))
    a=Fraction(Decimal(value))
    require(len(balls[key])==14 and all(a<=min(abs(lo),abs(hi))*10**power
          and max(abs(lo),abs(hi))*10**power<a+width for lo,hi in balls[key]),value)
i=locate("I1 0.")
for j,key in enumerate(labels):
    row=body[i+j]
    prefix=["I1 ","I2 ","c1 -","c2 -","L ","1020E "][j]
    require(row[2].startswith(prefix),row[2])
    decimal_bin(key,row[3][-1],20 if j==5 else 0)
    rowcheck(row,[*num(prefix),row[3][-1]],"ball")
i=locate("= 1.123879737")
decimal_bin("limit_F",body[i][3][0])
rowcheck(body[i],["1.12387973759650772796941936"],"limit")
require(all(hi<Fraction(1966,10**23) for lo,hi in balls[labels[-1]]),"error bound")
require("1.966 × 10-20" in raw and raw.count("2-80")==2,"tail expression")
# Reconcile computed prose totals as well as detailed rows.
require((len(cycles),len(direct),len(counts),sum(counts.values()))==(70,59,19,1566),"census")
require(len(cycles)-len(direct)==11 and counts[5,14]==22 and counts[6,12]==7,"slices")
require(counts[7,20]==746 and counts[8,20]==386 and 2*cycles[8,8,4][-1]==36,"weight twenty")
require(len(direct)+len(matrix("A","FC6"))==62 and 62*3==186,"minors")
require(log("A.controls").count("exit 1 expected")==42,"controls")
axioms=log("axioms.log").splitlines()
require("4.37.1" in axioms[0] and len(axioms[1:-1])==143,"inventory")
require(sorted(Counter(s.split("' ")[1] for s in axioms[1:-1]).values())==[2,8,11,12,110],"axioms")
require([log(n+".log").count("REJECT ") for n in ("mutations","extra")]==[44,12] and 44+12==56,"mutations")
# Distinguish references from bracket labels by their location.
eq=defaultdict(set)
remaining=defaultdict(list)
page_cites={3,4,7,32,33,34}
cites=[]
for page,line,txt,nums,roles in body:
    for j,m in enumerate(token.finditer(txt)):
        if roles[j]:continue
        val=m[0]
        if val.startswith("1,") and val!="1,566":raise ValueError(txt)
        prefix=txt[:m.start()]
        tag=re.search(r"\(([IVX]+)\.$",prefix)
        if tag and txt[m.end():].startswith(")"):
            roles[j]="equation"
            eq[tag[1]].add(int(val))
        elif page in page_cites and not txt.startswith("[45]") and any(a.start()<m.start()<a.end() for a in re.finditer(r"\[\d+(?:[–, ]+\d+)*\]",txt)):
            roles[j]="citation"
            cites.append(int(val))
        else:
            remaining[page].append(val)
            roles[j]="formula-or-prose"
# Equation runs are checked by section. Citation runs follow first use,
# with repeated spin and operator references and a compressed range 15-17.
sections="I II III IV V VI VII VIII IX X XI XII XIII XIV XV".split()
totals=[2,2,7,17,5,14,9,8,14,2,3,8,8,15,1]
require(eq=={sec:set(range(1,n+1)) for sec,n in zip(sections,totals)},"equations")
require(cites==[*range(1,10),1,*range(10,15),7,15,*range(17,37)],"citations")
# Ordered reference strings for all remaining prose, small formula constants,
# source locators, indices and hypotheses. Each line starts with its page.
# Poppler joins the indicator 1 followed by its subscript 2 on page 13.
# Bracket endpoints, e.g. 01 and 12, are pairs of labels in the manuscript.
reference="""1 31 2026 4 2 4 4 2 1,566 19 18
2 2 2 0 1 4 4 4 2 0 12 4 34 4 12 13 1 2 1 2 3 1 3 4
3 1 8 1 2 1 2 1 2 8 7 2 2.66 2 2 1 2 2 3 3 1 3 2 47
4 26 2 1 1 1 0 2 1 4 4 4 2 4 4 1 4 4 4 2 2 2 2 4 4 1 1 2 1 3 1 0 2
5 4 2 1 1 2 1 2 2 5 3 2 5 12 1 3 2 1 0 1 0 0 1 1 2 2 3 12 0 34 0 1 2 2 1 2 0 1 12 1 1 2 12 1 1 2 2 1 2 1 2 0
6 1 2 1 1 2 1 1 1 2 1 2 12 2 1 2 2 1 2 4 4 4 12 4
7 1 2 4 4 12 4 12 4 4 12 1 1 12 5 4 4 0 2 4 1 2 2 2 4 2 6 5 3 1 0 1 2 12
8 2 0 34 12 4 4 2 12 34 0 12 12 13 13 14 14 0 4 4 4 2 3 2 3 4 2 3 2 3 1 2 2 3 1
9 8 2 2 1 2 8 2 2 4 4 2 1 0 0 4 0 1 2 3 4 1 2 2 1 5 1 2 1 1 2 2 1 1 2 2 2 12 147 12 549 2 1 7 0 3 0 3 4 154 0 7 2 9 21 1 2 0 1 7 31 2 4 16 64 3 0 4 4 0 1 2 3
10 1 3 120 6 2 4 29 30 01 0 01 0 2520 9261 2 2 4 0 0 4 1 1 2 1 1 1 1
11 1 1 1 0 0 1 1 2 0 0 2 1 1 0 0 2 0 0 2 0 0 2 2 2 0 1 1 1 0 2
12 2 1000003 1000033 1000037 0 1 2 3 4 1 2 3
13 4 2 2 12 2 19 70 59 11 1,566 14 3 4 5 26 25 6 2 1 6 10 9 1 2 14 15 5 2 1 3 2 6 2 3 22 22 20 2 166 129 50 28 746 84 84 2 60 57 16 18 386 8 52 43 11 4 2 18 18 18 36 34 2 0 0
14 2 1000003 1000033 1000037 0 1 2 3 4 1 2 3
15 2 0 0 0 0 1 2 0 1 2 0 2 4 0 1 2 0 4
16 2 2 1 1 1 2 1 4 4 1 8 4 2 1000003 1000033 1000037 4
17 6 0 6 60 72 18 72 1 1 2 0 2 28 8 28 8 36 18 1 1 2 3 4 6 1 2 4 7 7 59 62 1 2 3 0 1 01 01 01 01 0 1 1 1 2 2 2 3 01 0 01 4 23 02 4 0 4 0 1 3 7 100 60
18 2 1 0 0 1 1 1 1 2 3
19 1 0 0 0 1 0 1 0 0 2 0 2 3 1 2 3 2 2 2 2 1 1
20 2 2 2 2 2 2 4 2 2 1 1 0 2 4 2 0 2 0 0 0 0 0 0 0 3 0
21 1 1 1 2 2 0 2 0 1 2 2 2 1
22 2 2 3 1 1 1 2
23 1 0 2 0 2 0 0 0 1 2 1 1 0 1 4
24 2 1 1 0 2 2 1 3 3 2 2 2
25 1 4 1 1 0 0 1 1 0 1 5 2 2 2 1 2 2 1 4 2
26 0 2 2 0 0 1 1 0 2 4 11 21 4 4 4 4 4 4 2 2 2 1 2 0 5 2
27 2 0 2 2 2 6 1 0 1 0 0 2 0 0 2 2 1 2 1 2 1 0 0
28 0 2 6 2 5 2 2 2 2 2 7 2
29 2 0 2 7 1 2 2 2 0 1 1 0 3 2 1 3 3 2 2 2 2
30 1 2 2 2 7 10 13 10 2 5 9 10 1 2 1 2 2 2 2 3 3 3 0 2 2 2 2 2 2 3 1 3 2 2 2 3 2 1 1 2 4
31 3 0 3 8 2 1 2 2 3 27 3 2 2 3 2 2 2 1 0 2 3 2 1 3 2 3 1 6 2 1 3
32 3 2 80 1 2 3 2 0 2 1 3 2 3 1 3 2 2 2 2 2 3 3 4 2 3 2 3 3 10 21 10 126 5 1 2 3 2 24 4 2 80 1.966 10 20 256 512 1
33 1.2 1 3 1 6 13 14 12 23 31 2 45 56 64 2 6 3 0 6 1
34 4.4 3 4.3 1 2 2 62 8 20 1 2 3 62 186 18 42 4.37.1 143 110
35 44 12 56 3"""
expected={int(p):seq for p,*seq in map(str.split,reference.splitlines())}
require(remaining==expected,"formula or prose reference stream")
# Extra arithmetic checks for data also repeated inline.
for m,h,d in ((5,3,4),(5,4,4),(5,5,4),(8,8,4)):
    *terms,n=cycles[m,h,d]
    expression="".join((str(t) if i==0 else f"{t:+d}") for i,t in enumerate(terms) if t)
    require(expression+"="+str(n) in re.sub(r"\s","",raw),expression)
require([cycles[7,h,6][-1] for h in range(4,8)]==[166,129,50,28],"seven")
require([cycles[8,h,4][-1] for h in range(4,9)]==[84,60,57,16,18],"eight")
require([cycles[6,h,0][-1] for h in (3,4,6)]==[1,1,2],"dressing")
require("147 and [12] = -549" in raw and "P = 2520 and E = -9261" in raw,"signs")
for tag in "AB":
    checks=[s.split() for s in log(tag+".boundary").splitlines() if s[0].isdigit()]
    require(sum(int(s[1]) for s in checks)==100 and sum(int(s[-3]) for s in checks)==60,"boundary")
require([2+2*a for a in (0,1,7,31)]==[2,4,16,64],"dressed levels")
require((15*4,15*4+12,(14*2+8)//2)==(60,72,18),"product weights")
require(Fraction(21,10)*(2+10)==Fraction(126,5),"norm bound")
require("256 bits" in log("A.arb") and "512 bits" in log("A.arb"),"precision")
counter=Counter()
lines=["page\tline\tindex\tvalue\trole"]
for page,line,txt,nums,roles in records:
    for j,(value,role) in enumerate(zip(nums,roles),1):
        require(role,txt)
        counter[role]+=1
        lines.append(f"{page}\t{line}\t{j}\t{value}\t{role}")
require(sum(counter.values())==len(num(raw)),"full coverage")
if len(sys.argv)>3:Path(sys.argv[3]).write_text("\n".join(lines)+"\n")
print(sorted(counter.items()))
print("accepted",sum(counter.values()),"of",len(num(raw)),"numeric tokens")

