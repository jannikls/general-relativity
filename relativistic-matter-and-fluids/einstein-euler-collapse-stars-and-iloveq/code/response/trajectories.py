"""Numerical diagnostics only. Seeds label candidates, not proven branches."""
from modes import Star
from concurrent.futures import ProcessPoolExecutor
__author__ = "Jannik Schilling"
cases=[
(.5,.125,.53239,.41725,2.784846-1.8603j),
(.5,1/3,.59454,.50338,1.89932-.79716j),
(.5,.7,.58276,.516,1.4556-.2387j),
(.5,1.27691138,.55876,.5044,1.158324-.053216j),
(1.,.125,.56524,.4714,2.910664-1.96817j),
(1.,.25,.61805,.542,2.280939-1.108074j),
(1.,.42052880329982926,.62710,.56827,1.91211-.54859j),
(1.5,.09,.558,.48167,3.38382-2.62302j),
(1.5,.145,.6151,.54739,3.010735-1.963392j),
(1.5,.1991065032424318,.64171,.5829,2.74462-1.51279j)]
def run(case):
    n,p,c,f,w=case
    def trial(tol,length):
        s=Star(n,p,tol)
        co=s.find(c,True)
        a=s.find(f-.0002j,False,length)
        b=s.find(w,False,length)
        if abs(co.imag)>1e-8 or not (a.imag<0 and b.imag<-.01 and abs(a-f)<.005 and abs(w-b)<.01):
            raise ValueError((co,a,b))
        return [s.c,s.R,co.real,a.real,a.imag,b.real,b.imag]
    x=trial(2e-8,20)
    y=trial(3e-11,34)
    err=max(abs(a-b) for a,b in zip(x,y))
    if err>1e-5:
        raise ValueError((case,x,y))
    return ",".join("%.12g"%v for v in [n,p,*y,err])
if __name__=="__main__":
    with ProcessPoolExecutor(3) as pool:
        print("n,sigma,C,R,cow_R,f_R_re,f_R_im,w_R_re,w_R_im,max_change")
        for record in pool.map(run,cases):
            print(record,flush=True)
