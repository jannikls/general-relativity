import qnm
print(qnm.__version__)
from qnm.spinsequence import KerrSpinSeq
k=KerrSpinSeq(s=-2,l=2,m=2,n=0,a_max=.70)
k.do_find_sequence()
for spin in [.67,.68,.69]:print(spin, k(a=spin)[0])
