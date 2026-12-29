"""Audit proof parameters, including the two safety-critical branches."""
if not __debug__: raise RuntimeError("Run without -O")
from fractions import Fraction as R
from pathlib import Path
def require(file,*strings):
    s=Path(file).read_text()
    for part in strings:assert part in s,(file,part)
    return s
outer=require("outer.cpp","I f(0,(d/(3-2*d)).h);","assert(!f.empty());",
              "I(.7265625,.90625)","I(.1328125,.25)")
opt=require("opt.cpp","I(.0625,.7265625),I(.078125,1),I(.068359375,.1328125)",
            "cusp?.00655:.0133","Box center{d.l,q.h,p.mid(),b.mid()}",
            "d.l>.3515&&d.h<.3525&&p.l>.0815&&p.h<.0825",
            "d.l>.6257&&d.h<.6259&&p.l>.1049&&p.h<.10505")
assert opt.index("if(cusp&&z.l<=0)return false;")<opt.index("if(b.l>0&&!K.g[3].zero())return true;")
require("tail.cpp","I(0,.7265625),I(0,1),I(0,1),I(0,1),I(0,.1328125)",".0133")
require("fastcover.cpp","depth>=17","I(0,.7265625),I(0,1),I(0,1),I(0,1)","p.clip(0,.1328125)")
require("interval.h","FE_TONEAREST","0x1p-51*max(abs(l),abs(h))+1e-80","1e90",
        "0x1p-41","4096*t.l","tab[3585][6],yt[38][129]")
require("affine.h","0x1p-48","0x1p-46","1e-70","1e90")
require("certify_cusp.py","B('.01'),1,B('.2'),1","B('.05'),1,1,1","*1000+B('1e-42')",
        "B('1.12')","B('-.2')","B('.3')","B('.49')","/4","r=B('1e-10')","r=B('1e-32')")
require("exact_signs.py","range(1,901)","side*F('1e-14')","F('1.8')")
for x,y in [('93/128',.7265625),('17/128',.1328125),('29/32',.90625),
            ('1/16',.0625),('5/64',.078125),('35/512',.068359375)]:
    assert R(x)==R(y)
p=R(3,38)
assert 16*p/((1-2*p)**2*(2*R(29,32)-1))<R(23,10)
assert R(3,2)*(R(32,9)-1)==R(23,6)
assert (R('.074')/R('.926'))**2<R(.00655)
assert R('.074')/R(93,128)>R(5,64)
assert R(35,512)<R('.074') and R(1,16)<R('.074')
assert R(1173,10000)<R(17,128)
assert 1-(R(1173,10000)/R(8827,10000))**2==R(76540000,77915929)
assert 1-R(1,3)**2==R(8,9)
assert 3585*6+38*129==26412
print("Repaired upper bound and z guard in order. Spin cutoffs (nearest binary64) 0.0133 0.00655")
print("p threshold 1173/10000; p > 0.074 for optimizer. Large d 29/32, p <= 3/38, Kd > 23/6, K < 23/10")
print("d,p barriers 93/128 17/128; d,q,p lower 1/16 5/64 35/512; elementary squared 8/9 76540000/77915929")
print("IEEE 754; table indices rescaled to [128,256]; positive paths < 32 operations")
print("binary64 2^-53 padding 2^-51 1e-80; affine depth 17 2^-48 2^-46 1e-70 limit 1e90")
print("grid 3585 x 6 step 1/4096 plus 38 x 129 (128 per octave), 2^-41")
print("paths weights (0.01,1,0.2,1) (0.05,1,1,1) root 1000 1e-42 g in (1,1.12) b in (-0.2,0.3)")
print("witness bracket radius 1e-14 series 900 endpoint sign radius 1.8")
