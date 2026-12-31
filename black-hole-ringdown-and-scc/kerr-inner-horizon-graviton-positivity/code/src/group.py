from deck import *
def groups():
    ed=sorted(set([v+1 for v in bounds]+[8,9,10,11,12,13,14,15,16,18,20,22,25,28,31,34,38,43,48,54,61,69,78,89,101,115,130,148,167,188,211,235,261,290,320,350,380,410,440,466,496,530,570,620,680,755,795,845,905,980,1070,1170,1290,1450,1650,1900,2250,2700,3401]))
    yield (3401,0,0,-1,16,3072,620,0,30)
    for m,v in zip(ed,ed[1:]):
        k=sum(m<=h for h in bounds)
        n=22 if m<28 else 18 if m<100 else 16 if m<440 else 12
        N=240 if m<20 else 320 if m<40 else 448 if m<78 else 704 if m<150 else 1024 if m<680 else 1536
        span=255 if m==8 else 290 if m<=10 else 350 if m<=12 else 420 if m<16 else 480 if m<38 else 530 if m<1170 else 620
        while k<(2 if m>=721 else 3 if m>235 else 5 if m>89 else 7 if m>37 else 9 if m>22 else 0):
            fine=k<=1 and m<1170
            yield m,v-1,k,k,31 if fine else n,3072 if fine else 2048 if k<=1 else N,span,int(k<3 and m<840),46
            k+=1
        yield m,v-1,k,-1,n,N,span,0,46
def ordered():return sorted(groups(),key=lambda t:(t[2]>1,t[2],t[0]))
def blocks():
    for idx in [8,6,4,2,0]:
        for m,v,k,K,n,N,T,F,h in ordered():
            if k==1 and m>=620:n,N=19,2688
            if k==2 and m<380:n,N=28,2304
            if k==3 and K<0 and m<=460:N=1408
            if m>=1170 and K<0 and k>0:n=9
            if k==0:n,N,F=(20,4096,0) if not v else (28,4096,0) if m>=1450 else (46,5120,1)
            if k==1 and m<620:n,N=38,3456
            if v and m<=1290 and k<=1 and idx>=4:
                for x,y in reversed(spans()[idx:idx+2]):
                    yield x,y,m,v,k,K,n,N,T,F,h
            else:yield spans()[idx][0],spans()[idx+1][1],m,v,k,K,n,N,T,F,h
if __name__=='__main__':write('stack',blocks())
