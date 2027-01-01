from stationary import *
def stress():
    results=[]
    for a in [.853,.99]:
        bg=Stationary(a,39,16 if a<.9 else 17,.96)
        rows=[]
        for l,m in [(2,-2),(3,0),(4,-4),(4,3)]:
            y=solve(a,l,m,bg,230 if a<.9 else 510,48,.96)
            rows.append(y)
            print(a,l,m,y['cal'],resource.getrusage(0).ru_maxrss,flush=True)
        results.append(dict(spin=a,modes=rows,residual=bg.error))
    json.dump(results,open('stress.json','w'),default=serial,allow_nan=False)
if __name__=='__main__':stress()
