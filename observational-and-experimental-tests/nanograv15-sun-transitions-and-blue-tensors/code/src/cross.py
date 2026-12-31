"""Secondary paired test. Only this diagnostic imports the primary model."""
import json
from science import rare,stats,np
import model,refine
if not __debug__: raise RuntimeError('checks require assertions')
def compare(n,logT,r,w,independent,refll):
    spectra,info=model.evalmodel('md',np.column_stack([np.log10(r),n,logT]))
    same=(independent>0)
    assert np.array_equal(same,spectra>0)
    worst=np.max(abs(spectra[same]/independent[same]-1))
    ll=model.ll(spectra)
    valid=info['valid']&(info['Pmax']<1)&(info['dneff']<.30)
    a=np.mean(np.exp(refll)*w)
    b=np.mean(np.exp(ll)*w*valid)
    print('paired',len(r),'max relative Y',worst,'vetoed positive-weight',np.sum(~valid&(w>0)),'lnZ',np.log(a),np.log(b),'relative diff',b/a-1)
    assert worst<1.e-11 and abs(b/a-1)<.0001
    return a,b
print('Begin paired test')
print('paired averages',stats([rare(3166000+i,compare) for i in range(16)]))
data=[json.loads(line) for line in open('results/refine.jsonl')]
archived={q['rep']:q['metrics']['perturbative']['logz'] for q in data if q['name']=='md' and q['cap']==.3}
assert len(archived)==12
def original(rep):
    v=refine.integrate(('md',.3,rep))['metrics']['perturbative']['logz']
    if rep in archived:
        print('same seed',rep,v,'archive',archived[rep])
        assert abs(v-archived[rep])<1.e-9
    else: print('new rep',rep,v)
    return np.exp(v)
base=[original(i) for i in range(12)]
extra=[original(i) for i in range(101,133)]
print('12 primary scrambles',stats(base))
print('32 new primary scrambles',stats(extra))
print('PASS paired and seed checks')
