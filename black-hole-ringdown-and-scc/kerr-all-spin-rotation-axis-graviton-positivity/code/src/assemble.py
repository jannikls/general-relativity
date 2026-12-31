"""Run in the collected package root. No Arb or Lean imports."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
from fractions import Fraction as F
import csv,math,sys
def lines(p):return p.read_text().splitlines()
def rates(d):
    r={}
    for m,n in enumerate(['rates.txt','ratesb.txt']):
        for l in lines(d/n)[1:]:
            a,b,c,z,h,_=l.split()
            k=int(a),7*m+int(b),int(c)
            assert k not in r
            r[k]=F(z)
    assert len(r)==6188
    return r
def reference(d):
    ref=lines(Path('src/reference/final.txt'))
    for b in ('256','512'):
        rows=lines(d/('control'+b+'.txt'))
        assert len(rows)==len(ref)==45 and sorted(rows)==sorted(ref)
        print(d,b,'control lines identical',len(set(rows)&set(ref)),'out of 45')
        for x,y in zip(sorted(rows),sorted(ref)):
            x=x.split();y=y.split()
            assert x[:2]==y[:2] and x[-1]==y[-1]=='OK'
            assert abs(F(x[-2])-F(y[-2]))<F(1,100000)
def main():
    source=rates(Path('src/reference'))
    hosts=['A','B','C']
    runs=[];unrefined=[]; sets={}
    for host in hosts:
        d=Path('logs')/host
        for name in ['rates','gain','ledger','angular','checks','cross']:
            assert lines(d/(name+'.log'))[-1]=='DONE'
        assert (d/'extra.log').read_text().count('233280 undecided 0')==2
        if '--reference' in sys.argv:reference(d)
        for b in ('256','512'):
            r=rates(d/b)
            delta={k:r[k]-source[k] for k in r}
            key=min(delta,key=delta.get)
            print(host,b,'rates changed',sum(v!=0 for v in delta.values()),'largest drop',key,float(source[key]),float(r[key]))
            assert '226080 undecided 0' in (d/b/'tail.txt').read_text()
            assert lines(d/b/'tails.log')[-1]=='PASS'
            a=d/'angular'/b
            assert len(lines(a/'ang0.txt'))+len(lines(a/'angx0.txt'))==747
            assert len(lines(a/'excA0.txt'))+len(lines(a/'excB0.txt'))==733
            for i in range(5):assert 'modes 312' in lines(a/('gen%d.txt'%i))[0]
            assert '1040' in lines(a/'lemtest.txt')[-1]
            assert 'violations 0' in lines(a/'diagnostics.txt')[-1]
            test=lines(a/'scatter.txt')
            assert len(test)==18 and 'ground checks 45' in test[-1] and 'random 3409' in test[-2]
            print('scatter max |D-Dcollocation|',max(float(t.split()[-1]) for t in test[1:16]),test[-2])
            assert len(lines(a/'gain.txt'))==4575
            assert lines(a/'cross.txt')[-1]=='PASS 4575'
            assert len(lines(a/'ledger.txt'))==56 and len(lines(a/'cross.txt'))==58
            x={};y={}
            for c,l in zip(lines(a/'cross.txt')[1:57],lines(a/'ledger.txt')):
                i,ref,L,H,G,A,B,N,U,J=map(int,c.split())
                ii,f,t0,t1,g,s,t,n,u,j=l.split()
                assert int(ii)==i and int(f)==ref and F(t0)*7400==L and F(t1)*7400==H
                assert (U,J)==(int(u),int(j)) and G-A-B==N and int(g)-int(s)-int(t)==int(n)
                assert max(abs(G-int(g)),abs(A-int(s)),abs(B-int(t)))<=1
                if ref:assert i>=34
                item=(L,H,min(G,int(g)),max(A,int(s)),max(B,int(t)),U,J)
                if not ref:y[i]=item
                if ref==int(i>=34):x[i]=item
            for tab in [x,y]:
                assert len(tab)==45 and tab[0][0]==0 and tab[44][1]==2400
                assert all(tab[i][0]<tab[i][1] for i in range(45))
                assert all(tab[i][1]==tab[i+1][0] for i in range(44))
            print('base min',min(g-s-t for L,H,g,s,t,u,j in y.values()),'selected min',min(g-s-t for L,H,g,s,t,u,j in x.values()))
            runs.append(x);unrefined.append(y)
            for name in ['ledger.txt','jobs.txt','index.txt','cross.txt','gain.txt']:
                sets.setdefault(name,set()).add(tuple(lines(a/name)[1:] if name=='cross.txt' else lines(a/name)))
    print('distinct transcripts',{k:len(v) for k,v in sets.items()})
    assert len(runs)==6
    out=[]
    for i in range(45):
        rows=[x[i] for x in runs]
        l,h=rows[0][:2];assert all(k[:2]==(l,h) for k in rows)
        g=min(x[2] for x in rows);s=max(x[3] for x in rows);t=max(x[4] for x in rows)
        assert g-s-t>=42749097
        out.append((l,h,g,s,t,g-s-t,min(x[5] for x in rows),rows[0][-1]))
    for endpoint in [370,740,1480,1850,2072,2220,2400]:
        print('through',F(endpoint,7400),min((r[5],i) for i,r in enumerate(out) if r[0]<endpoint))
    print('used',sum(x[6] for x in out),'of',sum(x[7] for x in out))
    with open('data/cover.csv','w') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow('cell a_left a_right gain_nano loss_plus_nano loss_minus_nano floor_nano used panels'.split())
        for i,(l,h,*rest) in enumerate(out):w.writerow([i,F(l,7400),F(h,7400),*rest])
    with open('lean/Rows.lean','w') as f:
        print('import ComparisonAxis\nnamespace Axis\nstructure Row where\n  left : ℕ\n  right : ℕ\n  gain : ℕ\n  plus : ℕ\n  minus : ℕ\ndef rows : List Row := [',file=f)
        print(',\n'.join('  ⟨'+', '.join(map(str,r[:5]))+'⟩' for r in out)+']\nend Axis',file=f)
    print('PASS')
if __name__=='__main__':main()
