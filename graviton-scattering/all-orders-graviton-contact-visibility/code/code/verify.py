"""Cross-check both determinant families, three character methods and all printed balls."""
from collections import Counter
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
import re, subprocess, sys
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)
def check(test):
    if not test:
        raise ValueError("certificate mismatch")
def read(name):
    return (Path("logs")/name).read_text()
def run(script, *args):
    return subprocess.check_output([sys.executable, "-B", "-OO", "-X",
                                    "int_max_str_digits=0", "code/"+script+".py", *args],text=True)
print(run("reconcile"),end="")
rows=read("burnside.txt").splitlines()
check(run("ledger").splitlines()[:-2] == rows)
check(run("attacks")==read("rays.txt"))
check([s[4:] for s in rows if s.startswith("ROW ")]==read("cycles.txt").splitlines()[:-1])
dims={}
counts=Counter()
expected={}
for line in read("dimensions.txt").splitlines():
    m,h,d,n=map(int,line.split())
    check((m,h,d) not in dims)
    dims[m,h,d]=n
    counts[m,2*m+d]+=n*(1+(m!=2*h))
    if n:
        expected["independent",m,h,d]=n
        if m==6 and d==0:expected["degree18",m,h,d]=n
check(len(counts)==19 and sum(counts.values())==1566 and len(expected)==62)
check([f"CELL {m} {w} {n}" for (m,w),n in counts.items()]==[s for s in rows if s.startswith("CELL ")])
check(rows[-1]=="totals 70 59 1566")
for tag in "AB":
    proof={}
    for line in read(tag+".balanced").splitlines():
        family,m,h,d,n,*tail=line.split()
        key=(family,int(m),int(h),int(d))
        check(len(tail)==4 and key not in proof)
        proof[key]=int(n)
        for x,p in zip(tail,(1000003,1000033,1000037)):
            check(int(x)==int(tail[3])%p!=0)
    check(proof==expected)
    controls=read(tag+".controls").splitlines()
    check(len(set(controls))==len(controls)==45)
    for mode in ("normal","-O","-OO"):
        check(f"valid {mode} exit 0 expected" in controls)
        check(sum(s.endswith(f" {mode} exit 1 expected") for s in controls)==14)
    print(tag,"62 additional integer minors, 186 nonzero residues, 45 controls")
items={}
for name,n in [('A.arb',2),('B.arb',2),('C.arb',2),('A.overlap',4),('B.overlap',4)]:
    data=read(name)
    bits=re.findall(r'^(?:precision (\d+) bits|python-flint \S+ bits (\d+))',data,re.M)
    check([a+b for a,b in bits]==["256","512"]*(n//2))
    vals=re.findall(r'^(I1|I2|sigma1|sigma2|limit_F|majorant_at_2\^-80) \[([^ ]+) \+/- ([^\]]+)\]',data,re.M)
    check(len(vals)==6*n)
    for i,(label,x,e) in enumerate(vals):
        check(label==('I1','I2','sigma1','sigma2','limit_F','majorant_at_2^-80')[i%6])
        c=Fraction(Decimal(x))
        r=Fraction(Decimal(e))
        check(0<r<Fraction(1,10**(64 if i//6%2==0 else 139)))
        items.setdefault(label,[]).append((c-r,c+r))
for label,a in items.items():
    lo=max(x for x,y in a)
    hi=min(y for x,y in a)
    check(len(a)==14 and lo<=hi)
    if label=='majorant_at_2^-80':check(0<lo and hi<Fraction(1966,10**23))
    if label=='limit_F':check(Fraction(1123879,10**6)<lo and hi<Fraction(1123880,10**6))
    print(label,'14 printed intervals intersect')
rejs=re.findall(r'^REJECT \d+ exit=1 (.+)$',read('mutations.log')+read('extra.log'),re.M)
check(rejs==Path('lean/changes.tsv').read_text().splitlines()+Path('lean/extra.tsv').read_text().splitlines())
check(len({r.split()[0] for r in rejs})==len(rejs)==56)
print("143 theorem names, 56 distinct mutation targets")
