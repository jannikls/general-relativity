# Floating proposal only. certify.py checks its defects and fixes them exactly.
import numpy as np,json,sys
exec(open('code/opt.py').read().split('B=16;')[0].replace('n,K,J,it=map(int,sys.argv[1:5]); out=sys.argv[5]',"n=int(sys.argv[1]);K=6"))
B=28 if n==2 else 21
P=core(B)
tag=sys.argv[2] if len(sys.argv)>2 else 'su'
old=json.load(open(f'data/{tag}{n}.json'))
assert K==old['K']
a=[P]
for t,v in zip(grid(B)*(2*pi/n),old['p'][1:]):
 x=np.zeros(len(t))
 x.reshape(2*B+1,-1)[B-K:B+K+1,B-K:B+K+1]=np.reshape(v[0],(L,L))
 D=t*P-bracket(x,P,B)
 y=x+bracket(P,D,B)
 print(n,'D',np.abs(D).sum(),'projected',np.abs(t*P-bracket(y,P,B)).sum())
 a.append((y-y[::-1])/2)
a=np.array(a); a[0]=(P+P[::-1])/2;a[:,np.all(grid(B)%n==0,axis=0)]=0
a=np.rint(a*1e15).astype('int64')
json.dump(dict(B=B,a=a.tolist()),open(f'data/{tag}core{n}.json','w'))
