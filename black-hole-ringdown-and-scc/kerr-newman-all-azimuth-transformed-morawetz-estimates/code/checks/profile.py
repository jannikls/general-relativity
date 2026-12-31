"""Generate the sampled trial curve. Run beside numeric/direct.py, from numeric/."""
import runpy
s=runpy.run_path("direct.py")
m=s["mp"]
trial=s["trial"]
data=trial.__globals__
with open("profile.tsv","w") as out:
    print("log2_x","scaled_trial",sep="\t",file=out)
    for i in range(129):
        r=m.mpf(8)+m.mpf(i)/8
        data["x"]=2**r
        print(m.nstr(r,9),m.nstr(trial(m.mpf("0.499")),18),sep="\t",file=out)
