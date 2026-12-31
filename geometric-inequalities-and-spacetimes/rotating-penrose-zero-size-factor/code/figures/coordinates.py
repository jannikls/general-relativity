"""Generate figure coordinates on a compute host with standard Python."""
from math import sqrt, log10
def line(label,points):
    print(r'\draw['+label+r'] plot coordinates {')
    for x,y in points: print(f'({x:.4f},{y:.4f})')
    print('};')
def at(j,mode):
    den=sqrt(.25+j*j)
    ratio=[(.5+.622*j*j)/den,sqrt(j)/den,sqrt(.25+.6401*j*j)/den][mode]
    return (42+720*j,22+1250*(ratio-.90))
for k,style in [(2,'slate,dashed'),(0,'navy,line width=1.2pt'),(1,'redink,line width=1.2pt')]:
    line(style,[at(i/500,k) for i in range(251) if k!=1 or i>=125])
print('% SECOND')
for style,c,ex in [('slate,dashed',19,1/3),('navy',130,1/2),('redink',6000,2/3)]:
    line(style,[(42+30*(x+16),22+20*(6+log10(c)+ex*x)) for x in (-16,-4)])
line('slate,densely dotted',[(42,22+20*(6+log10(.378))),(402,22+20*(6+log10(.378)))])
