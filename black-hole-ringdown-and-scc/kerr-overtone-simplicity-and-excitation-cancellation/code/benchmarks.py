from independent import *
ctx.prec=220
rows={(s,n,i):list(map(lambda x:C(*x),r)) for s,n,i,*r in map(json.loads,open('solver.jsonl'))}
def f(z):return z.str(17,radius=False)
if __name__=='__main__':
    for s,n,i in sorted(rows):
        if i==0:continue
        w,A,b,_=rows[s,n,i]
        print(s,n,'changes in w,A,B',*[("same 48 digits" if z.contains(0) else z.abs_upper().str(3)) for z in [a-b for a,b in zip(rows[s,n,0][:3],rows[s,n,1][:3])]])
        print(f(w),f(b),f(abs(b)))
        if n==6:
            u,_,v,_=rows[s,5,i]
            print('gap,sum,|sum|',f(abs(w-u)),f(v+b),f(abs(v+b)))
        t=(4*I*w*R(2).log()).exp()*b
        if n==0 or s=='.9':
            print('Lo',f(t),'2M=1',f(16*t),'mag,phase',f(abs(16*t)),f(t.arg()))
            lam=A+(R(s)*w)**2-4*R(s)*w
            sn=(lam*(lam+2)-12*I*w-12*R(s)*w*(R(s)*w-2))/(16*w**4)*t
            print('SN',f(sn))
            if s=='.9' and n==6:
                ref=(4*I*u*R(2).log()).exp()*v
                print('Lo and RD sums',f(t+ref),f(16*(t+ref)),f(abs(16*(t+ref))))
