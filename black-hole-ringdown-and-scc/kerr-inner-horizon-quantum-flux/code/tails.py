"""Tail constants for the finite shells and the full infrared strip. Rational arithmetic."""
from functools import lru_cache
from fractions import Fraction as Q
from math import factorial
def edge_stop(s,m):
    from fractions import Fraction as Q
    def ceil(x):return -(-x.numerator//x.denominator)
    cutoff,eta={'0.90':(5,1253),'0.95':(3,1447),'0.99':(0,1000)}.get(s,(0,1000))
    return max(30,10+4*cutoff+ceil(Q(4000*max(m,0),eta)))

from uv.check import ROWS,check_constants,bound
def need(test,label):
    if not test:raise ArithmeticError(label)
def exp_lo(x):
    return sum((x/128)**k/factorial(k) for k in range(13))**128
def ir_tail(first):
    n=Q(first)+Q(1,2)
    need(n>=Q("4.5"),"degree")
    k=Q("7.6")
    ratio=(1+1/n)**3/exp_lo(k)
    need(ratio<1,"IR ratio")
    return Q("0.0003")*3000*n**3/exp_lo(k*n)/(1-ratio)
def ir_check():
    a,b,w=Q(".14"),Q(".715"),Q(".004")
    need(1-Q(".99")**2>a*a and 1-Q(".70")**2<b*b,"spin")
    for left,right,h,powr in [(5,20,Q(".98"),3),(55,200,Q("1.88"),2),(192,500,Q("18.8"),2)]:
        need(h/right**powr>w*w,"positive")
        need(h*(Q(1,left**(powr-1))-Q(1,right**(powr-1)))/(powr-1)-w*w*(right-left)>2*w,"drop")
    need(2*Q(".6")*Q(".96")/Q("1.04")**4>Q(".98"),"monopole")
    need((1-Q(2,55)-4*w/55-Q(1,55**2))/(1+Q(1,55**2))**2>Q(".94"),"large radius")
    for r in map(Q,["2.1","5"]):
        lb=(1-2/r-4*w/(4*r))/(1+1/r**2)**2
        need(lb>(Q(".03") if r<5 else Q(".54")),"forbidden")
    need(Q(".03")*20/25>w*w and Q(".54")*20/500**2>w*w,"turn")
    need(4*a*(1+a)>Q(".63"),"event")
    for r,hh,delta in [(Q("1.5"),Q(".63"),Q(".08")),(Q("2.1"),Q("1.73"),Q(".225"))]:
        need(-2*r**3+6*r*r-2*r-2>Q("1.73"),"concave endpoint")
        need(1-2*r/(1+r*r)<delta,"Delta")
        need(20*hh>9*w*w*r**3+8*r*delta*(2*r+delta),"increasing")
    N=Q("4.5")
    def B(u):return (u-Q(".51")/u)/2
    for u in map(Q,[5,20,380]):
        M=((1+u/2+Q(".51")/10)**2+1)/((u-Q(".51")/5)/2)
        need(M < (7 if u==5 else 14 if u==20 else 194),"metric")
    k=Q(".89")
    for u,M in [(5,14),(20,194)]:
        need(1-2*w/N-(w*M/N+1/B(u))**2-Q(".51")/(4*N*N*B(u)**2)>k*k,"barrier")
    need(1-2*w/N>Q(".99")**2 and 1+2*w/N+(w/N)**2<Q("1.01")**2,"nu")
    def loglo(v):return 2*sum((((v-1)/(v+1))**i)/i for i in range(1,18,2))
    need(6*loglo(Q(2))+loglo(Q(76,64))>Q("4.33"),"length")
    need(7*(16+36*(Q("1.01")/k)**2)/(2*Q(".99"))<260,"energy")
    need(2*260/exp_lo(Q("7.7")*N)<Q(".2"),"normalization")
    u=Q(380)
    moment=(1+2*w/N)**2+(w/N)**2*sum(v*v+v**4/16 for v in [u,Q(".51")/u])+Q(".51")/(4*N*N)
    need(Q(22,7)*moment/(B(u)**2*Q(".99"))<Q(".1"),"arc")
    need(2*k*Q("4.33")>Q("7.7"),"decay")
    need((2*Q("1.36")+Q(".4")/N)*(2*Q(".525")+Q(".1")/N)+Q(".04")/N**2 <4,"thermal")
    need(ir_tail(4)<Q("1.2e-13") and ir_tail(6)<Q("9e-20"),"IR total")
@lru_cache(None)
def uv_tail(s,L):
    row=next(row for row in reversed(ROWS) if Q(row[0])<=Q(s))
    _,eta,K,N,_=map(Q,row)
    bound(row,check_constants())
    total=0
    # m<=0 grouped into one angular span.
    for m in range(L+1):
        W=Q(edge_stop(s,m)-10,4)
        g=W-m/eta
        need(W>=5 and L+Q(1,2)<=3*W and K*g>=9 and K>3/W,"eligible")
        total+=11*N*N*(W/g)**4*W**3/((K-3/W)*exp_lo(K*g))
    return total
