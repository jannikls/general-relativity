from pathlib import Path
import random
a,b=5400000,6000000
def spans():return [(i,i+60000)for i in range(a,b,60000)]
def write(name,rows,ext='txt'):
    rows=list(rows)
    print(name,len(rows))
    Path('data/'+name+'.'+ext).write_text(''.join(' '.join(map(str,row))+'\n' for row in rows))
last=[14,18,22,25,28,31,34,37]
bounds=[720,360,219,140,100,75,56,45,34,27,22,18,16,14,13,12,11,10,9,8]
def pairs():
    for m in range(1+max(bounds)):
        for l in range(max(2,m),last[m]+1 if m<8 else m+sum(m<=h for h in bounds)):
            yield m,l
def band(m,l):
    neg=min(32*m,290)
    split=m<=23 and l-m<=5
    edges=[-neg,0,290] if split and m else [-neg,290]
    n=64 if m<=25 else 54 if m<70 else 46 if m<125 else 42
    mesh=152 if m<24 else 188 if m<64 else 240 if m<140 else 308 if m<290 else 392
    freq=16 if m<21 else 20 if m<36 else 24 if m<62 else 28 if m<96 else 32 if m<166 else 38
    panels=198 if m==l and m<26 else 132 if m<28 or m==l and m<=100 else 96
    rho=30 if m<15 else 33 if m<140 else 31 if m<250 else 27
    if l-m>5 and m<=8:rho=26
    for x,y in zip(edges,edges[1:]):yield m,l,x,y,n,mesh,freq,panels,a,b,rho
def field():
    rows=[r for m,l in pairs() if m!=l or m<165 for r in band(m,l)]
    random.Random(1080).shuffle(rows)
    rows.sort(key=lambda t:0 if t[0]==t[1] and t[0]<=100 or tuple(t[:2]) in [(0,2),(2,8),(3,25),(7,37),(360,361),(180,181),(8,27),(19,29)] else 1)
    return rows
if __name__=='__main__':
    write('field',field())
