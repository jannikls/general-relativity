from vertical import low
from groups import count
import random,sys
def specs(M,k):
 lo=-min(290,22*M+3);hi=290
 if M>12:lo=-290
 if M%2 and k<5 and M<19:hi=173 if M<9 else 211
 n=72 if M<23 else 55 if M<50 else 43 if M<125 else 39
 rho=52 if M<25 else 46 if M<75 else 43 if M<150 else 39
 freq=16 if M<22 else 18 if M<42 else 22 if M<80 else 26 if M<125 else 32 if M<210 else 38
 if k>=8:freq=19 if M<18 else 22
 mesh=144 if M<42 else 180 if M<112 else 232 if M<220 else 320
 panels=224 if M<18 else 120 if M<65 else 80
 yield [3740,4000,M,M+2*k,lo,hi,n,rho,freq,mesh,20,panels]
def work(M):return low[M-1]+1 if M<=12 else count(M)
