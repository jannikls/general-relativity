from pathlib import Path
src=Path('checks/population.py').read_text()
exec(src.split('reps=20000')[0])
# Direct normal log ratios on each observed spin by template and destination.
events=len(x)
v=score(np.broadcast_to(x[:,None],(events,events)),True)
lookup=v.transpose(2,0,1).copy()
gen=np.random.default_rng(774411)
for groups in [np.split(np.argsort(s,kind='stable'),4),np.split(np.argsort(s,kind='stable'),4)]:
 total=0;ties=0
 for block in range(100):
  ix=np.broadcast_to(np.arange(events),(1000,events)).copy()
  for g in groups:ix[:,g]=gen.permuted(ix[:,g],axis=1)
  gains=np.zeros((1000,len(params)))
  for j in range(events):gains+=lookup[j,ix[:,j],:]
  hits=gains.max(axis=1)-stat
  total+=(hits>=-1e-12).sum()
  ties+=(np.abs(hits)<1e-12).sum()
 print('100000 independent shuffles',int(total), 'ties',int(ties),'tail',(total+1)/100001)
print('ties at quartile boundaries',[(s[np.argsort(s)[i-1]],s[np.argsort(s)[i]]) for i in (21,42,63)])
of=next(r for r in used['5.0'] if r['commonName']=='GW241011_233834')
print('influential O4b event',[(k,of[k]) for k in ('chi_eff','chi_eff_lower','chi_eff_upper','mass_1_source','mass_2_source','p_astro')])
for lo in [.026047233872831747,.0260565,.0260568]:
 print('window memberships at low edge',lo)
 for subset in (A,B):
  ma=fields(subset)[0]*4.925490947e-6/6.582119569e-16
  u=ma*win[0]
  print('winner hits',sum(((u>=lo)&(u<=.2750851775870328)).any(axis=1)),'scan mask changes',sum(np.count_nonzero((ma*h>=lo)!=(ma*h>=.026047233872831747)) for h,f in grid if f==.25))
