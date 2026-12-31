"""Post-unblinding diagnostics only. No changes to the locked bank."""
from common import np, EV, N, F, Data, q, dump
from echo import prepare, score, segments, LO, HI, D, G


def run(e):
    z = Data(e)
    raw,Q,_ = prepare(z)
    firs = [z.fir(d) for d in range(2)]
    data = segments(z)
    norms = []
    for i in range(0,N,128):
        p = score(data[:,i:i+128],Q,firs,True)[2]
        norms.append(np.linalg.norm(p,axis=-1))
    v = np.concatenate(norms)
    # A time split challenges the exchangeability assumption. No second choice
    # of bank, calibration set or on-source result is made from these numbers.
    early,late = np.split(np.argsort(z.bg),2)
    k = int(np.ceil(.90*(len(early)+1)))
    r = np.partition(v[early],k-1,axis=0)[k-1]
    inside = v[late]<=r
    coverage = inside.mean(axis=0)
    rng = np.random.default_rng(413+EV.index(e))
    test = inside[np.arange(len(late)),rng.integers(len(G),size=len(late)),
                  rng.integers(len(D),size=len(late))]
    # A fixed example of a second echo at twice the first lag.
    # Perturb only the inter-detector phase/timing. Score the frozen bank.
    examples = {}
    for case,sign,shift in [('matched',1,0),('flip',-1,0),('1ms',1,4),('2ms',1,8)]:
        xx = np.zeros((2,1,F))
        for d in [0,1]:
            for t,scale in [(1200,1),(2400,-.5)]:
                t += shift*d
                xx[d,0,t+LO:t+HI] = (sign if d else 1)*scale*raw[d,0]
        examples[case] = score(xx,Q,firs)[0][0,0]
    dump(f'results/{e}_stress.json',dict(early_calibration_n=len(early),order=k,
         late_n=len(late),fraction_inside_by_template=q(coverage.ravel()),
         random_cell_inside=int(test.sum()),median_late_max=np.median(v[late].max((1,2))),
         median_early_max=np.median(v[early].max((1,2))),
         noiseless_score=examples,relative_score={s:x/examples['matched'] for s,x in examples.items()}))


if __name__=='__main__':
    for e in EV[:2]:
        run(e)
