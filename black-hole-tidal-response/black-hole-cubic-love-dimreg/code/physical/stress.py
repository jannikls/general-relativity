"""Count counterfactual failures on the documented sample, including internal-leg weights."""
from combine import *
R=json.loads((root/'data/predictions.json').read_text())['rows']
S=list(map(json.loads,(root/'data/sectors.jsonl').read_text().splitlines()))
def changes(s):
    t,v,b=[F(s[k]) for k in 'TVS']
    shift=norm=F(0);legs=C.parse(s['legs'])
    for (i,j,k,l),kind,J,f in s['terms']:
        if kind!='V':continue
        x=F(0);dx=F(0)
        for a,c in [(i,j),(k,l)]:
            W=J+legs[a][1]+legs[c][1]
            x+=(sum(F(1,legs[i][1]) for i in [a,c] if legs[i][0]=='B')+F(1,J))/W
            dx+=F(1,J*W)
        shift+=F(f)*dx/x
        norm+=F(f)*F(2,J*(J+1))
    return [t+v+b,v+b,v,shift,norm,b]
stats=[sum(bool(i) for i in col) for col in zip(*map(changes,S))]
print(dict(zip(['bare','tensor_only','no_vector','omit_internal_weight','wrong_flux','no_scalar'],stats)))
print('quadrupoles sensitive to middle column',sum(bool(cov.invs('E2E2B2B2',C.parse(s['legs']))[1]) for s in S[:12]))
print('strict test records',len(S))
