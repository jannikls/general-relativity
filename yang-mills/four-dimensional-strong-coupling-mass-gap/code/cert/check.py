from fractions import Fraction as Q
def upper_exp(x):
    assert 0<=x<=1
    return 1+x+x*x/2+x**3/6+x**4*5/96
