from stationary import *
def refine(n,k,tilt,tag,full):
    runs={'sharp':(44,19,.78,1),'check':(43,18,.69,1),'final99':(47,20,.82,1),
          'verify99':(49,20,.90,0),'tight':(47,21,.72,0),'tighter':(48,21,.76,0)}
    if runs.get(tag)!=(n,k,tilt,full): raise ValueError('unknown high-spin run')
    bg=Stationary(.99,n,k,tilt)
    print(tag,bg.error,resource.getrusage(0).ru_maxrss,flush=True)
    rows=[]
    modes=[(4,-4),(2,-2),(3,0),(4,3)]
    if full:modes+=[(l,m) for l in [2,3,4] for m in range(-l,l+1) if (l,m) not in modes]
    for l,m in modes:
        nr=530 if m<0 else 340 if m<l else 236
        y=solve(.99,l,m,bg,nr,46,tilt)
        rows.append(y)
        print(l,m,y['cal'],y['half'][2:],flush=True)
        json.dump([dict(spin=.99,modes=rows,residual=bg.error,basis=[n,k],tilt=tilt,rss_KiB=resource.getrusage(0).ru_maxrss)],open(tag+'.json','w'),default=serial,allow_nan=False)
if __name__=='__main__':refine(int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),sys.argv[4],int(sys.argv[5]))
