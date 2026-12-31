"""Vector figures from the archived interval and shooting tables."""
import csv
from math import log10
from pathlib import Path
__author__="Jannik Schilling"
ink="#142f45"
gray="#476073"
grid="#d5e0e6"
colors=["#086d75","#ad4e20","#5644a3","#a33160","#204e85"]
def label(x,y,t,size=16,color=ink,bold=400,anchor="start"):
    body.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{color}" font-weight="{bold}">{t}</text>')
def line(x,y,a,b,color=grid,width=1,dash=""):
    pat=f' stroke-dasharray="{dash}"' if dash else ""
    body.append(f'<path d="M {x:.2f} {y:.2f} L{a:.2f} {b:.2f}" fill="none" stroke="{color}" stroke-width="{width}"{pat}/>')
def dot(x,y,c,empty=False,size=5):
    body.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{size}" fill="{"white" if empty else c}" stroke="{c}" stroke-width="2"/>')
def start(title,subtitle):
    body.clear()
    body.append(f'<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="660" viewBox="0 0 1120 660" font-family="Helvetica,Arial,sans-serif"><title>{title}</title><desc>{subtitle}</desc><rect width="1120" height="660" fill="#fbfcfd"/>')
    label(45,53,title,30,ink,700)
    label(45,85,subtitle,18,gray)
def end():
    return "\n".join(body+["</svg>",""])
body=[]
def spread():
    start("How much do five causal polytropes differ?","Each mark gives the excess over the smallest value at the same tidal deformability. The intervals are narrower than the marks.")
    data=[t.split() for t in Path("certificates.txt").read_text().splitlines() if t.startswith("match")]
    for col,(s,t) in enumerate([(5,"1,000"),(0,"100,000")]):
        x=100+530*col
        label(x-36,152,"Λ = "+t,24,ink,700)
        for i in range(0,21,5):
            y=508-15*i
            line(x,y,x+390,y)
            label(x-14,y+6,str(i)+"%",16,gray,400,"end")
        for field,color,name,shift in [(-3,colors[0],"Ī",-8),(-1,colors[1],"Q̄",8)]:
            v=[int(row[field].split(",")[0][1:]) for row in data[s:s+5]]
            for i,num in enumerate(v):
                xx=x+37+79*i+shift
                pct=100*(num/min(v)-1)
                yy=508-pct*15
                line(xx,508,xx,yy,color,3)
                dot(xx,yy,color)
                if num==max(v):
                    label(xx,yy-15,f"{pct:.3f}%",17,color,700,"middle")
        for i,n in enumerate(["0.5","1","1.5","2","2.5"]):
            label(x+37+79*i,541,n,17,ink,400,"middle")
        label(x+195,574,"Polytropic index n",17,gray,400,"middle")
    for x,c,t in [(749,colors[0],"Moment of inertia"),(920,colors[1],"Spin quadrupole")]:
        dot(x,143,c)
        label(x+14,149,t,17,c,600)
    line(45,599,1075,599)
    label(45,631,"Arb enclosures   /   The extrema apply to the five matched models in each panel. Intermediate indices remain open.",16,gray)
    return end()
def modes():
    start("Polar quadrupole oscillations","Numerical candidates in units of stellar radius R. Lines join sampled models and do not establish branch identity.")
    data=list(csv.DictReader(Path("modes.csv").read_text().splitlines()))
    for i,tag in enumerate(["Γ = 3","Γ = 2","Γ = 5/3"]):
        dot(59+i*117,128,colors[i])
        label(73+i*117,134,tag,16,colors[i],700)
    for i,tag in enumerate(["Coupled f","Coupled w","Cowling"]):
        x=550+167*i
        line(x,128,x+33,128,ink,2,["","6 4","2 4"][i])
        dot(x+16,128,ink,i==1,3)
        label(x+44,134,tag,16)
    for panel in [0,1]:
        left=110+530*panel
        label(left-40,188,["Real frequency  ·  R Re ω","Damping  ·  −R Im ω"][panel],20,ink,700)
        X=lambda u:left+400*(u-.10)/.28
        Y=lambda u:540-320*((log10(u)+4.2)/4.8 if panel else u/3.6)
        for val in ([.5,1,1.5,2,2.5,3,3.5] if not panel else [.0001,.001,.01,.1,1]):
            yy=Y(val)
            line(left,yy,left+400,yy)
            label(left-10,yy+5,str(val),15,gray,400,"end")
        for val in [.1,.15,.2,.25,.3,.35]:
            label(X(val),566,f"{val:.2f}",15,gray,400,"middle")
        line(left,540,left+400,540,gray)
        label(left+200,595,"Compactness M/R",16,gray,400,"middle")
        for i,n in enumerate([.5,1,1.5]):
            for k,field in enumerate(["f_R_im","w_R_im"] if panel else ["f_R_re","w_R_re","cow_R"]):
                pts=[(X(float(t["C"])),Y(abs(float(t[field])))) for t in data if float(t["n"])==n]
                for (x,y),(xx,yy) in zip(pts,pts[1:]):
                    line(x,y,xx,yy,colors[i],2,["","7 4","2 4"][k])
                for x,y in pts:dot(x,y,colors[i],k==1,4 if k!=2 else 2)
    label(45,637,"Exploratory shooting   /   The two highest-compactness Γ = 3 models exceed the causal sound-speed limit.",16,gray)
    return end()
def render():
    return {"iloveq.svg":spread(),"modes.svg":modes()}
if __name__=="__main__":
    for name,data in render().items():
        Path(name).write_text(data)
