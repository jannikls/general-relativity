"""A separate experiment on the isolated old verifier. Only replace uses of
frequency endpoints, not equal-valued geometric or Young constants."""
from pathlib import Path
src=Path('cover.cpp').read_text()
def change(old,new,count=1):
    global src
    if src.count(old)!=count: raise ValueError(old)
    src=src.replace(old,new)
change('B half,quarter,sixteenth;', 'B half,quarter,sixteenth,cap,capSquared;')
change('sixteenth=rat(1,16);','sixteenth=rat(1,16);cap=quarter+rat(1,1048576);capSquared=sq(cap);')
change('positivePart(C)*rat(1,64)','positivePart(C)*capSquared*quarter')
change('L*quarter+C*sixteenth','L*cap+C*capSquared')
change('a*quarter*Px','a*cap*Px')
change('1-share-rat(1,24)','1-share-cap/6')
change('a2*sixteenth*sq','a2*capSquared*sq',3)
change('j*D-a*quarter','j*D-a*cap')
change('t=a*quarter*D.inv()','t=a*cap*D.inv()')
for arg in ('cosine(l,k,s,m)','offset','mix'):
    change(arg+'*quarter;',arg+'*cap;')
change('w=w-rat(1,58);','w=w-16*capSquared/58;')
Path('wide.cpp').write_text(src)
