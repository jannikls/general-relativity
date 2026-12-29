# Heuristic centers, rounded from probe.cpp. The proof uses only endpoint checks.
from decimal import Decimal
denoms=[4,8,16,32,64,100,256,1024,4096,16384]
centers="""
11461481509 3051164228 1279092457
7431644415 3137781120 1659658395
3963778590 1852335611 1053009639
2034653711 986706066 577347888
1029715093 507415621 300781746
661801282 327883359 195228571
259679032 129384182 77401593
65058203 32500794 19486176
16273171 8134819 4879998
4068831 2034305 1220527
"""
def cases():
    for n,line in zip(denoms,centers.strip().splitlines(),strict=True):
        for l,x in enumerate(line.split(),2):
            mid=Decimal(x)/10**11
            rad=Decimal(1)/10**10
            if n==16 and l==2:
                mid=Decimal("0.03963778590438653134")
                rad=Decimal("1e-20")
            yield n,l,mid,rad
