"""Render the integer comparisons directly. No sampling of the profiles."""
from verify import checktable,comparisons,ROWS,M
from html import escape
checktable()
print('<svg viewBox="0 0 1240 534" width="1240" height="534" xmlns="http://www.w3.org/2000/svg" role="img" aria-labelledby="title desc">')
print('<title id="title">Certified lower bounds by latitude</title><desc id="desc">The positive weighted floors are smallest on the first direct interval. The second chart extends to reciprocal coordinate zero. Its smallest matter totals occur on the row from 0.10 to 0.12.</desc>')
print('<rect width="1240" height="534" fill="#fafbfc"/><g font-family="Inter, Helvetica, Arial, sans-serif" fill="#192c40">')
def txt(x,y,s,size=15,anchor="start",fill="#192c40",bold=400):
 print(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{fill}" font-weight="{bold}">{escape(s)}</text>')
def line(x,y,x1,y1,color="#d8e0e6",width=1):
 print(f'<path d="M {x:.2f} {y:.2f}L{x1:.2f} {y1:.2f}" stroke="{color}" stroke-width="{width}" fill="none"/>')
txt(44,40,"Certified lower bounds by latitude",26,bold=650)
txt(44,68,"Each step is valid on a full interval. Heights are conservative bounds on the weighted profiles.",16,fill="#43596c")
colors=['#283858','#0768af','#bc5315','#007666']
names=['Graviton alone','One Weyl field','Three Weyl fields','Up to five Weyl fields']
for i,x in enumerate((48,316,588,880)):
 line(x,101,x+32,101,colors[i],4)
 txt(x+42,106,names[i],16,bold=600)
for r,X in enumerate((96,696)):
 width=498
 def xx(a):return X+width*(a/3600 if not r else (530-a)/530)
 def yy(v):return 427-252*v/0.1
 txt(X,151,("Direct chart   ·   52 intervals","Reciprocal chart   ·   32 intervals")[r],18,bold=600)
 for k in range(6):
  y=yy(k/50)
  line(X,y,X+width,y,"#708499" if k==0 else "#d7dfe7",1.3 if k==0 else 1)
  txt(X-12,y+5,f"{k/50:.2f}",14,"end","#43596c")
 for a in ([0,600,1200,1800,2400,3000,3600] if not r else [530,400,300,200,100,0]):
  x=xx(a)
  line(x,427,x,432,"#708499")
  txt(x,451,f"{a/1000:g}",14,"middle","#43596c")
 txt(X+width/2,479,("Scaled latitude  ξ","Reciprocal coordinate  γ = 1/√ξ")[r],16,"middle")
 for i,n in enumerate((-1,1,3,5)):
  prev=None
  for (chart,l,h),(g,p,w) in ROWS.items():
   if chart!=r:continue
   v=(g if n<0 else min(g+p,g+p+n*w))*(M if r else M+l*l+l*l//2)
   if not (v>0): raise ValueError(f'nonpositive ordinate at {chart}, {l}, {n}')
   y=yy(v/M**2)
   if prev is not None:line(xx(l),prev,xx(l),y,colors[i],1.6)
   print(f'<path d="M {xx(l):.2f} {y:.2f}H{xx(h):.2f}" stroke="{colors[i]}" stroke-width="2.7"><title>{names[i]} · [{l/1000:g}, {h/1000:g}] · {v/M**2:.12f}</title></path>')
   prev=y
txt(44,515,"Matter totals include gravity and one photon. Both panels increase in ξ from left to right. The right edge is the limiting scale.",15,fill="#43596c")
print('</g></svg>')
