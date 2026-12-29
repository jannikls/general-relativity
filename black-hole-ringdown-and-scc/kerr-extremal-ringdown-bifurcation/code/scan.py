from glue import *
import multiprocessing as mp
def pack(records):
    return [t[:5]+[x.str(21,more=True) for x in t[5:7]+[v for c in t[7:10] for v in (c.real,c.imag)]+t[10:]] for t in records]
def zjob(job):return pack(zbranch(job))
def djob(job):return pack(dbranch(job))
def scan():
    jobs=[(m,j) for m in (2,1) for j in range(7 if m==2 else 2)]
    with mp.Pool(8) as pool:
        z=pool.map_async(zjob,jobs,chunksize=1)
        d=pool.map_async(djob,range(3),chunksize=1)
        data=z.get()+d.get()
    with open('charts.csv','w') as f:
        writer=csv.writer(f)
        writer.writerow(['m','n','type','index','count','bc','h','x_re','x_im','A_re','A_im','z_re','z_im','ex','eA','ez'])
        for branch in data:
            writer.writerows(branch)
if __name__=='__main__':scan()
