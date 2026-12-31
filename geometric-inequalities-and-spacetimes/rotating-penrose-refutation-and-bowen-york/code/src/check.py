"""Cross-check six evidence streams using exact decimal endpoints."""
from pathlib import Path
from fractions import Fraction as Q
import re
allruns=[]
for host in ('arm','x86a','x86b'):
    log=Path('data',host+'.log').read_text()
    assert log.count('Scratch removed')==1
    if host=='x86a':
        rss=list(map(int,re.findall('RSS_KiB=([0-9]+)',log)))
        assert len(rss)==2 and max(rss)<2900000
    assert len(log.split('FLINT '))==3
    for bit,run in zip([256,512],log.split('FLINT ')[1:]):
        assert 'prec='+str(bit) in run.splitlines()[0] and run.count('\nPASS\n')==1
        assert 'Bernstein all_spin=46/55 positive pieces=128 twist=303/1000 boxes=4' in run
        obs={}
        for line in run.splitlines():
            if line.startswith(('J=','extreme','local ','rt','wave ','orbital ')):
                key=' '.join(line.split()[:2]) if line.startswith(('wave ','orbital ')) else line.split()[0]
                for name,mid,rad in re.findall(r'(\w+)=\[([0-9.e+-]+) \+/- ([0-9.e+-]+)\]',line):
                    assert (key,name) not in obs
                    obs[key,name]=Q(mid)-Q(rad),Q(mid)+Q(rad)
        assert len(obs)==198
        assert all(abs(v-Q('286.51969'))<=Q('4.31e-6') for v in obs['local','spin'])
        assert all(abs(v-Q('0.83892774527081091657'))<=Q('2.49e-21') for v in obs['local','C'])
        assert len([1 for k,v in obs if k.startswith('J=') and v=='C'])==27
        assert obs['J=286.51970','C'][1]<obs['J=300','C'][0]<obs['J=300','C'][1]<obs['extreme','C'][0]
        assert obs['extreme','C'][1]<Q(106,125)
        for k in ('rt21','rt23','rt33'):assert obs[k,'area_ratio'][0]>1
        assert obs['local','curvature_J'][0]>0
        assert obs['wave e=2','RP'][0]>obs['wave e=1','RP'][1]>obs['wave e=1','RP'][0]>obs['J=1','RP'][1]
        print(host,bit,len(obs),'enclosures')
        allruns.append(obs)
keys=allruns[0].keys()
assert all(x.keys()==keys for x in allruns)
for k in keys:
    assert max(x[k][0] for x in allruns)<=min(x[k][1] for x in allruns),k
print('Common intersection in every reported ball')
lean=Path('data/lean.log').read_text()
assert 'version 4.37.1' in lean and 'Scratch removed' in lean
assert len(re.findall(r"^'Audit\.\w+' depends on axioms: \[propext, Classical.choice, Quot.sound\]$",lean,re.M))==24
assert len(re.findall(r'^REJECT ',lean,re.M))==36 and 'All 12 live negative controls rejected' in lean
assert 'sorryAx' not in lean and 'Certificate.lean:' not in lean
assert '24/24 negative controls rejected' in lean
names=re.findall(r'^theorem (\w+)',Path('lean/Certificate.lean').read_text(),re.M)
assert re.findall(r"^'Audit\.(\w+)' depends on axioms:",lean,re.M)==names
assert re.findall(r'^REJECT (\w+)$',lean,re.M)==names
print('Lean 24 declarations, 24 and 12 negative controls PASS')
