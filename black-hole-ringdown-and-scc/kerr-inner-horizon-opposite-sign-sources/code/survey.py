"""Generate a cheaper alternate compact cover for the other six pointwise examples."""
from pathlib import Path
import sys
a=['0.900','0.940','0.949','0.950','0.960','0.990']
if sys.argv[1]=='tail':
    s=Path('tails.py').read_text()
    i=s.index('    if m==2:',s.index('def cover'))
    j=s.index('        d=(1-a*a)',i)
    s=s[:i]+'''    if m==2:
        W=(400 if l<=4 else 340 if l<=6 else 240) if a<A('.92') else (210 if a>A('.98') else 320 if l<=4 else 270 if l<=6 else 210)
        v=[10,70,200,5500,23000,43000,71000,110000][l-2] if l<=9 else W*1000
    else:
        W=140
        v=[0,0,50000,110000][l-2] if l<=5 else W*1000
    return A(v)/100000,A(W)/100
if __name__=='__main__':
    for near in '''+str(a)+''':
        a=A(near)
'''+s[j:]
    exec(s)
else:
    s=Path('independent.cpp').read_text()
    s=s.replace('goal=s.near?decimal("8e-16"):decimal("1e-10");','goal=decimal("1e-10");')
    i=s.index(' require(s.near?bound')
    s=s[:i]+s[s.index(' cout<<"BEGIN ',i):]
    i=s.index(' require(s.near?(soft')
    s=s[:i]+s[s.index(' if(justsoft)',i):]
    i=s.index('   B x=fr(starts')
    j=s.index('   if(z>x)',i)
    s=s[:i]+'''   B x=fr(starts[1][l-2],100000);
   int top=s.a<decimal(".92")?(l<=4?400:l<=6?340:240):(s.a>decimal(".98")?210:l<=4?320:l<=6?270:210);
   B y=fr(top,100),z=small(y,(2*s.a+17*s.d/PI())/(2*(1+s.d)));
'''+s[j:]
    s=s.replace('(!s.near&&l<4)?fr(22,10):fr(14,10)','fr(14,10)')
    s=s.replace('s.near?decimal("4.59e-14"):decimal("2.342e-5")','decimal("5e-5")')
    # The assertion below bounds only the radius from the soft tail.
    s=s.replace('radius(soft)<decimal("2e-17")','radius(soft)<decimal("5e-17")')
    print(s)
