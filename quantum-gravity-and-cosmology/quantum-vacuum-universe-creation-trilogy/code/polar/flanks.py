"""Extend both original refined endpoints to the extended center mesh."""
from panels import header, LIMIT, keys, cf, sp, sys

SIDES=['0.8619698595246','0.86196985952495']

def todo(host):
    return [(a,l,j) for a in SIDES for l,j in keys(host) if l>=15 or j>=91]

def work(key):
    a,l,j=key
    args=f'{a} {l} {j} 1'
    pair=[]
    for mode in ('release','checked'):
        r=sp.run(['./sample-'+mode,args],stdout=sp.PIPE,stderr=sp.PIPE)
        if r.returncode or r.stderr or not r.stdout:
            raise RuntimeError([mode,args,r.returncode,r.stderr])
        pair.append(r.stdout)
    if pair[0]!=pair[1]:
        raise RuntimeError(args)
    return pair[0].decode('ascii').strip()

if __name__=='__main__':
    host=sys.argv[1]
    pool=LIMIT[host]
    header(host,'sample','sample',pool)
    with cf.ThreadPoolExecutor(max_workers=pool) as ex:
        for fut in cf.as_completed([ex.submit(work,k) for k in todo(host)]):
            print(fut.result(),flush=True)
    print('PASS',len(todo(host)))
