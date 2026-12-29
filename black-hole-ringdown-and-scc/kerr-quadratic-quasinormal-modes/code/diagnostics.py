"""Small complex least squares with explicit columns and residual summaries. No interval inference."""
from pathlib import Path
import math,csv,json
from decimal import Decimal as D
from literature import csvtext
columns=['Y_dir','S_dir','Y_total','S_total']
def mid(t):return sum(t)/2e30
def ball(d,c):return complex(*map(mid,d[c][:2]))
def b(k):return (10**(-k)*(2-10**(-k)))**.5
def data():
    archived={int(d['k']):d for d in csv.DictReader(open('extremal.csv'))}
    hi={k:{c:complex(float(r[p+'r']),float(r[p+'i'])) for c,p in zip(columns+['w'],['Y','S','Yt','St','w'])} for k,r in archived.items()}
    terms={r['k']:r for r in map(json.loads,open('leading_balls.jsonl'))}
    return hi,terms
def ls(X,Y):
    Q=[];R=[];rhs=[]
    def inner(x,y):return sum(u.conjugate()*v for u,v in zip(x,y))
    for j,col in enumerate(X):
        x=list(col)
        s=[]
        for q in Q:
            w=inner(q,x)
            x=[u-w*v for u,v in zip(x,q)]
            s.append(w)
        d=inner(x,x).real**.5
        R.append(s+[d]);Q.append([u/d for u in x])
        rhs.append(inner(Q[-1],Y))
    z=[0]*len(X)
    for k in reversed(range(len(X))):z[k]=(rhs[k]-sum(R[j][k]*z[j] for j in range(k+1,len(X))))/R[k][k]
    er=[y-sum(t*x for t,x in zip(z,row)) for y,row in zip(Y,zip(*X))]
    return z,(inner(er,er).real/len(Y))**.5,max(map(abs,er))
def fits():
    hi,T=data()
    k=list(range(4,9))
    B=[b(j) for j in k]
    lines=[['channel','raw_rms','fixed_rms','fixed_R0_re','fixed_R0_im','free_scale_re','free_scale_im','free_rms']]
    for c in columns:
        z=[hi[j][c] for j in k]
        lead=[ball(T[j],c) for j in k]
        X=[[1]*len(k),B]
        bg=ls(X,z)
        fixed=ls(X,[x-y for x,y in zip(z,lead)])
        free=ls(X+[lead],z)
        lines.append([c,bg[1],fixed[1],fixed[0][0].real,fixed[0][0].imag,free[0][2].real,free[0][2].imag,free[1]])
    detuning=[2*(1-hi[j]['w'])/b(j) for j in k]
    P0=complex(2.050928966177988,.5)
    delta=[v-ball(T[j],'Pstar') for v,j in zip(detuning,k)]
    shift=[v-P0 for v in detuning]
    models=[ls([B,[x*x for x in B]],y) for y in (delta,shift)]
    return csvtext(lines),models,delta,shift
def charts():
    paths=list(Path('records/charts').glob('*.jsonl'))
    sol={};raw={}
    for path in paths:
        d=json.loads(path.read_text())
        raw[d['k'],d['n']]=d
        sol[d['k'],d['n']]={c:complex(*map(float,d[c])) for c in columns+['w']}
    T={r['k']:r for r in map(json.loads,open('records/leading/1.jsonl'))}
    rows=[['k','n','Y_re','Y_im','S_re','S_im','max_refinement','detuning_error','Y_reg_re','Y_reg_im','K_Y','K_S']]
    for k in range(4,13):
        n=max(j for i,j in sol if i==k)
        r=sol[k,n];prev=sol[k,96 if n>96 else 64]
        u,v=raw[k,n],raw[k,96 if n>96 else 64]
        gap=float(max(sum((D(x)-D(y))**2 for x,y in zip(u[c],v[c])).sqrt() for c in columns))
        P=2*(1-r['w'])/b(k)
        reg=[r[c]-ball(T[k],c) for c in columns[2:]]
        scale=[abs(x-y)/b(k) for x,y in zip(reg,[.1034-.00506j,.10526-.00498j])]
        rows.append([k,n,*[t for c in columns[2:] for t in (r[c].real,r[c].imag)],gap,abs(P-ball(T[k],'Pstar')),reg[0].real,reg[0].imag,*scale])
    return csvtext(rows)
if __name__=='__main__':
    out,models,delta,shift=fits()
    print(out,models,delta,shift)
    Path('fits.csv').write_text(out)
    if Path('records/leading/1.jsonl').exists() and len(list(Path('records/charts').glob('*.jsonl')))>=18:
        print(s:=charts());Path('high_spin.csv').write_text(s)
