"""Write the two step plots to standard output. Run from the package root."""
from decimal import Decimal as D
from pathlib import Path
import re
if not __debug__: raise RuntimeError("Enable assertions")
data=Path("evidence/columns.txt").read_text().splitlines()
print(r"\begin{tikzpicture}[font=\small,line join=round,line cap=round]")
for pane in (0,1):
    ext=bool(pane)
    name="Exterior start" if ext else "Comparison"
    color="physnavy" if ext else "rust"
    bot,top=(D("0.01575"),D("0.01605")) if ext else (D(".1"),D(".8"))
    ticks=[".0158",".0159",".0160"] if ext else [".2",".4",".6",".8"]
    def ht(x): return (x-bot)/(top-bot)
    print(r"\begin{scope}[xshift=%scm,x=5.75cm,y=4.2cm]"%("8.05" if ext else "0"))
    print(r"\node[anchor=west] at (-.04,1.15) {\textsc{(%s) %s}};"%("b" if ext else "a",name))
    for tick in ticks:
        v=ht(D(tick))
        print(r"\draw[slate!30,line width=.6pt] (0,%.6f) node[left,text=black] {$0%s$}--(1,%.6f);"%(v,tick,v))
    print(r"""\draw[slate!30,line width=.6pt] (.5,0)--(.5,1) (1,0)--(1,1);
\draw[slate,line width=.8pt] (0,1.025)--(0,0)--(1.025,0);
\node[below] at (0,0) {$0$};
\node[below] at (.5,0) {$1/2$};
\node[below] at (1,0) {$1$};
\node at (1.09,0) {$u$};""")
    print(r"\draw[%s,line width=1pt] "%color)
    for i in range(512):
        row=data[i if ext else 512+i]
        a,b=re.search(r"\[([0-9.]+) \+/- (.*?)\]",row).groups()
        v=ht(D(a)-D(b))
        assert 0<v<1
        print("(%.7f,%.7f)--(%.7f,%.7f)%s"%(i/512,v,(i+1)/512,v,";" if i==511 else "--"))
    print(r"\end{scope}")
print(r"\end{tikzpicture}")
