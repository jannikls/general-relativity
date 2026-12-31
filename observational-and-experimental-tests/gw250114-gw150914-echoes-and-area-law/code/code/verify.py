"""Offline cross-checks from compact products. Requires only NumPy and Python."""
from pathlib import Path
import csv
import hashlib
import io
import json
import math
import numpy as np

N = 1024
EVENTS = ['GW250114','GW150914']


def sha(file):
    return hashlib.sha256(Path(file).read_bytes()).hexdigest()


def read(file):
    return json.loads(Path('results/'+file+'.json').read_text())


def table(file):
    a = np.loadtxt('results/'+file+'.csv',delimiter=',',skiprows=1)
    if not np.isfinite(a).all():
        raise ValueError('Nonfinite numerical table: '+file)
    return a


def close(x,y):
    np.testing.assert_allclose(x,y,rtol=1e-10,atol=1e-9,equal_nan=False)


def check_rank(x,rep):
    tail = int(np.count_nonzero(x[:-1]>=x[-1]))
    assert len(x)==N+1 and rep['n']==N and tail==rep['ge']
    close(rep['observed'],x[-1])
    assert rep['p']==(1+tail)/(N+1)


def check_event(e):
    bg = np.loadtxt(f'data/{e}_trials.csv',delimiter=',',skiprows=1)
    dq = json.loads(Path('data/'+e+'_dq.json').read_text())
    assert bg.shape==(N,4) and np.isfinite(bg).all()
    assert np.array_equal(bg[:,0],np.arange(N))
    assert np.all(bg[:,1]==np.floor(bg[:,1])) and len(np.unique(bg[:,1]))==N
    assert np.all(bg[:,2:]==dq['origin_offset_samples'])
    assert min(abs(bg[:,1]-dq['origin_integer_gps']))>12
    assert not np.any((bg[:,1]>=dq['psd_start']-2)&(bg[:,1]<dq['psd_end']+2))
    for det in ['H','L']:
        assert all(any(a<=t-1 and t+2<b for a,b in dq[det]) for t in bg[:,1])
    echo = read(e+'_echo')
    trials = table(e+'_echo_trials')
    assert trials.shape==(N+1,5) and np.all(trials[:,[1,4]]>=0)
    close(trials[:,0],np.arange(N+1))
    close([echo['lag']*4096,echo['ratio']],trials[-1,2:4])
    assert np.all(np.asarray(echo['singular'])>0)
    check_rank(trials[:,1],echo['main'])
    check_rank(trials[:,4],echo['flip'])
    scan = table(e+'_delay_scan')
    assert scan.shape==(2955,5) and echo['order']==math.ceil(.90*(N+1))
    assert np.all(scan[:,2:]>=0)
    close(scan[:,0],np.tile(np.arange(737,1722),3))
    close(scan[:,1],np.repeat([-.5,0,.5],985))
    close(scan[:,4],(scan[:,2]+scan[:,3])/(np.hypot(1.,scan[:,1])*min(echo['singular'])))
    close(max(scan[:,4]),echo['upper90'])
    j = np.argmax(scan[:,2])
    close([scan[j,2],scan[j,0],scan[j,1]],trials[-1,1:4])

    name = 'blind_'+e
    meta,commit = read(name+'_commit'),read(name+'_scored')
    assert meta['code']==commit['code']=={p:sha(p) for p in ['code/common.py','code/echo.py','PLAN.md']}
    assert sha('results/'+name+'_scores.csv')==commit['scores']
    key,sc = table(name+'_key'),table(name+'_scores')
    assert sc.shape==(5*N,4) and key.shape==(5*N,5)
    assert np.all(sc[:,[0,3]]>=0)
    assert np.isin(sc[:,1],np.arange(737,1722)).all()
    assert np.isin(sc[:,2],[-.5,0,.5]).all()
    # Check the documented draw as well as the hash of the supplied table.
    rng = np.random.default_rng(970142+EVENTS.index(e))
    cell,trial = divmod(rng.permutation(5*N),N)
    expected = np.column_stack((trial,np.take([0.,.05,.1,.2,.5],cell),
                                rng.integers(737,1722,5*N),rng.integers(-1,2,5*N)/2,
                                rng.random(5*N)*(2*np.pi)))
    assert np.array_equal(key,expected), 'Seeded injection key changed'
    payload = io.BytesIO()
    np.save(payload,np.ascontiguousarray(key,dtype='<f8'))
    assert hashlib.sha256(payload.getvalue()).hexdigest()==meta['labels']
    assert np.isin(key[:,3],[-.5,0,.5]).all() and np.all((key[:,2]>=737)&(key[:,2]<=1721))
    rec = read(name+'_recovery')
    cut = sorted(sc[key[:,1]==0,0])[math.ceil(.99*(N+1))-1]
    close(cut,rec['threshold'])
    for amp in [0.,.05,.1,.2,.5]:
        mask = key[:,1]==amp
        idx = key[mask,0].astype(int)
        assert np.array_equal(np.sort(idx),np.arange(N))
        if not amp:
            close(trials[idx,1:],sc[mask])
        r = rec['by_amplitude'][str(amp)]
        close(np.median(sc[mask,0]),r['median'])
        hit = sc[mask,0]>cut
        assert hit.sum()==r['n'] and hit.mean()==r['fraction']
        assert np.sum(hit & (abs(sc[mask,1]-key[mask,2])<=8))==r['within_8_samples']

    ring = read(e+'_ring')
    raw = table(e+'_ring_trials')
    assert raw.shape==(N+1,15) and np.array_equal(raw[:,0],np.arange(N+1))
    powers = raw[:,1:].reshape(N+1,7,2)
    for i,start in enumerate(['4','6','8','10.5','12','16','20']):
        summary = ring['fits'][start]
        assert summary['start_sample']>0
        check_rank(powers[:,i,0],summary['power220'])
        check_rank(powers[:,i,1],summary['delta'])
    for d in ring['white']:
        assert d['whitened_cov_max_error']<1e-6 and d['cholesky_relative_error']<1e-12
    grid,refits = table(e+'_ring_grid'),table(e+'_ring_refits')
    for start in [6,10.5]:
        s = ring['fits'][str(start)]
        g = grid[grid[:,0]==start]
        assert len(g)==11616
        close(g[:,1],np.tile(np.arange(40,100.5,.5),96))
        close(g[:,2],np.repeat(np.arange(96)/100,121))
        subset = refits[refits[:,0]==start]
        close(subset[:,1],np.arange(N))
        edge = np.isin(subset[:,2],[40,100]) | np.isin(subset[:,3],[0,.95])
        assert edge.sum()==s['single_injection_refits']['boundary_count']
        for i,k in enumerate(['220','220+221']):
            b = g[np.argmax(g[:,i+3])]
            close([b[1],b[2],b[i+3]],[s[k]['best_mass'],s[k]['best_spin'],s[k]['power']])
        check_rank(np.r_[refits[refits[:,0]==start,-1],max(g[:,4])-max(g[:,3])],
                   s['free_gain_vs_injected_single'])
    parity = read(e+'_parity')
    extract = table(e+'_polarization_extract')
    for k,j in [('primary',7),('ring220',12)]:
        for control in ['sky','fixed_delay','L1_flip','plus_noise']:
            stats = parity[k][control]
            count = stats['positive_count']
            assert stats['n']==parity['n'] and 0<=count<=stats['n']
            close(count/stats['n'],stats['fraction_positive'])
        assert np.all(abs(extract[:,j:j+4])<=1)
        assert np.all(extract[:,j]*extract[:,j+3]<=1e-12)
        a,b = np.array(parity[k]['H1_L1_coeff_real_imag']) @ [1,1j]
        close(np.angle(-b*np.conj(a)),parity[k]['offset_from_pi_rad'])
    assert parity['n']==read('catalog')[e]['n']
    print(e,'rank',1+echo['main']['ge'],'/',1+N,'upper90',echo['upper90'])
    return trials[:,1],powers.max(axis=1)


def main():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    with open('data/inputs.csv') as f:
        manifest = list(csv.DictReader(f))
    assert len({r['url'] for r in manifest})==len(manifest)==13
    for row in manifest:
        if row['path'].startswith('data/'):
            assert sha(row['path'])==row['sha256']
        if 'gwosc.org/' in row['url']:
            assert row['second_sha256']==row['sha256']
    score,power = zip(*[check_event(e) for e in EVENTS])
    joint = np.maximum(*score)
    check_rank(joint,read('echo_family'))
    for i,k in enumerate(['power220','delta']):
        check_rank(np.maximum(*power)[:,i],read('ring_family')[k])
    split = read('GW250114_split_areas')
    for k in ['220_10.5M','220+221_6M','pyRing']:
        r = split[k]
        assert r['pairs']==r['final_n']*split['initial_n']
        assert 0<=r['nonincreasing']<=r['pairs'] and r['pairs']>0
        lo,mid,hi = r['ratio']
        assert 0<lo<=mid<=hi and np.isfinite(hi)
        close(r['fraction_nonincreasing'],r['nonincreasing']/r['pairs'])
    print('Family rank',read('echo_family')['ge']+1,'/',N+1,
          'GW150914 wins',int(sum(score[1][:-1]>score[0][:-1])),'background pairs')
    print('Compact numerical audit passed')


if __name__=='__main__':
    main()
