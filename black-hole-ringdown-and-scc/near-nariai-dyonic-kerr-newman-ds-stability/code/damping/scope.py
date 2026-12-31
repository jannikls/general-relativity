"""Integer-interval stress test just past the finite-spin edge."""
from south import south, Box, S

def point(a):
    if S % 10**14:
        raise ValueError('inexact input')
    return south(Box(22*S//100),Box(a*S//10**14),Box(S//100),Box(1634*S//10000)).v

def check():
    lo,hi=21000000000000,21150000000000
    if not (point(lo).lo*10**6>2726*S and point(hi).hi*10**6 < -104*S):
        raise ArithmeticError('south stress signs')
    while hi-lo>1:
        m=(lo+hi)//2
        test=point(m)
        if test.lo>0:
            lo=m
        elif test.hi<0:
            hi=m
        else:
            raise ArithmeticError('undecided sign')
    if (lo,hi)!=(21144462992490,21144462992491):
        raise ArithmeticError('unexpected sign bracket')
    print(f'South bulk entry positive at {lo}/10^14 and negative at {hi}/10^14')
if __name__=='__main__':
    check()
