from group import *
def fine():
    for x,y,m,v,k,K,n,N,T,F,h in blocks():
        if v:
            if k==0 and m<=1290:n,N=52,6144
            if k==1 and m<840:n,N=44,4352
            if k==2 and K==2:n,N=32,3072
            if k==2 and K<0:n,N,F=13,3456,int(m<980)
            if k==3 and K<0:n,N,F=19,2304,1
            if k==3 and K==3:n,N=24,1792
            if k in (4,5):n,N=22,1408
            if k>=8 and m>=25:n,N,h=24,640,26
        yield x,y,m,v,k,K,n,N,T,F,h
if __name__=='__main__':write('fine',fine())
