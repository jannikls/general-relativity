"""Directed estimates for the upper continuation and the resulting absolute tail."""
from fractions import Fraction as Q
from math import factorial
def check():
    def test(b):
        if not b: raise ArithmeticError("ellipse bound")
    s=Q(".0001")
    test(1/(1-s)<Q("1.001"))
    test(s*s/(2*(1-s))<Q("1e-8"))
    test((Q(".14")*s)>Q("1e-5"))
    test((2*Q(".001"))**2-9*Q("1e-8")>Q("3e-6"))
    test(2*11*8+9*2<300 and 300*Q("1e-8")<=Q("3e-6"))
    test(50*3/Q("3e-6")<10**8)
    test(Q(".14")*Q(".99")>Q(".13"))
    test(11/Q(".13")<100)
    test(2/Q("1.001")/2 -Q(".715")>0)
    test((2/Q("1.11")-Q(".0715"))*Q(".4")>Q(".6"))
    test(Q(".285")**2*Q(".4")-2*Q(".005")>Q(".02"))
    test(Q(".02")**2/(2*(100**2+Q(".02")**2))>Q("1e-8"))
    test(2*Q(".39")*Q(".005")/Q("1.11")>Q(".002"))
    test(2*Q(".2")*Q(".6")*s*Q("1e-8")>Q("1e-13"))
    test(2+Q(22,7)*10<40)
    test(sum(Q(10)**i/factorial(i) for i in range(21))>Q(22,7)/(2*s))
    test(10**22*(4*10**6)**6 *3**40<10**85)
    N=10**17
    r=Q("1e-13")
    test(N*r==10000)
    test(10**100*N**15*Q(1,2**10000)*(1+2/r)<Q("1e-100"))
    test(Q(15,N)<r/2)
    test(Q(".75")*Q(".685")>Q(".5"))
    test(11*2233**2*4**4*16<10**12)
    print("PASS upper ellipse and joint tail beyond 10^17")
if __name__=="__main__":check()
