"""Sky-conditional H/L polarization inversion in a specified quadrature frame."""
from common import Data, EV, F, N, pe, imr, lal, np, signal, json, rows, dump, q
from scipy.interpolate import CubicSpline


def geometry(x):
    h, l = [lal.CachedDetectors[d] for d in (lal.LHO_4K_DETECTOR,lal.LLO_4K_DETECTOR)]
    matrix, delays = [], []
    for ra,dec,g in zip(x['ra'],x['dec'],x['geocent_time']):
        t = lal.LIGOTimeGPS(g)
        sid = lal.GreenwichMeanSiderealTime(t)
        matrix.append([lal.ComputeDetAMResponse(d.response,ra,dec,0.,sid) for d in (h,l)])
        delays.append(lal.TimeDelayFromEarthCenter(h.location-l.location,ra,dec,t))
    return np.array(matrix),np.array(delays)


def circular(z):
    p,c = z[...,0],z[...,1]
    left = abs(p-1j*c)**2
    right = abs(p+1j*c)**2
    return (left-right)/(left+right)


def solve(R, h, l):
    y = np.stack(np.broadcast_arrays(h,l),axis=-1)
    w = np.linalg.solve(R,y[...,None])[...,0]
    v = circular(w)
    assert np.max(abs(circular(w.conj())+v)) < 1e-12
    assert np.max(abs((R@w[...,None])[...,0]-y)) < 1e-8
    return v


def primary(z, model, peak, shifts, noise_idx):
    # Refit the two real primary coefficients at each L1 timing offset.
    result = []
    a,b = -532,25
    spline = CubicSpline(np.arange(model.shape[1])-peak, model, axis=1)
    for d,grid in enumerate([np.array([0.]),np.arange(-6.,6.01,1/32)]):
        fir = z.fir(d)
        r = len(fir)//2
        y = z.pieces(d,a-r,b+r)
        data = signal.fftconvolve(y,fir[None,:],axes=-1,mode='valid')
        h = spline(np.arange(a-r,b+r)[None,:]+grid[:,None])
        h = signal.fftconvolve(h,fir[None,None,:],axes=-1,mode='valid').transpose(1,2,0)
        weights = np.linalg.pinv(h)
        c = (weights[:,0]-1j*weights[:,1]) @ data.T
        if d == 0:
            result.append((c[0,-1],np.full(len(noise_idx),c[0,-1]),c[0,noise_idx]))
        else:
            k = (shifts-grid[0])*32
            i = np.floor(k).astype(int)
            assert i.min()>=0 and i.max()+1<len(grid)
            def interp(idx):
                return c[i,idx]+(k-i)*(c[i+1,idx]-c[i,idx])
            result.append((c[len(grid)//2,-1],interp(-1),interp(noise_idx)))
    return result


def phase(h,l):
    # L1 minus H1 phase after removing a nominal pi sign.
    return np.angle(-l*np.conj(h))


def summarize(v):
    return dict(V_I=q(v),positive_count=int((v>0).sum()),n=len(v),
                fraction_positive=float(np.mean(v>0)),fraction_abs_above_09=np.mean(abs(v)>.9))


def run(e):
    z = Data(e)
    x = pe(e)
    R,tau = geometry(x)
    cond = np.linalg.cond(R)
    det = np.linalg.det(R)
    assert np.all(np.isfinite(cond))
    for sign in (-1,1):
        y = R @ np.array([1.,sign*1j])
        assert abs(solve(R,*y.T)-sign).max() < 1e-10
    lag = (z.ix[0]-z.ix[1])/F
    dt = tau-lag
    rng = np.random.default_rng(6681+EV.index(e))
    idx = rng.integers(N,size=len(x))
    echo = json.load(open(f'results/{e}_echo.json'))
    y,peak = imr(*echo['parameters'])
    assert np.median(np.diff(np.unwrap(np.angle(y[0]+1j*y[1]))[peak-200:peak]))>0
    im = primary(z,y,peak,F*dt,idx)
    for vals,rep in zip(im,echo['primary_fit']):
        assert abs(vals[0]-np.dot(rep['coeff'],[1,-1j]))<1e-8
    ring = json.load(open(f'results/{e}_ring.json'))
    coeff = np.array(ring['fits']['10.5']['220']['fixed_coeff']) @ [1,-1j]
    f,t = ring['modes_Hz_s'][0]
    correction = np.exp((1/t-2j*np.pi*f)*dt)
    err = np.loadtxt(f'results/{e}_ring_noise.csv',delimiter=',',skiprows=1)[idx,1:]
    err = err.reshape(-1,2,2) @ [1,-1j]
    rd = [(coeff[i],np.full(len(dt),coeff[i])*factor,err[:,i]*factor)
          for i,factor in enumerate([1.,correction])]
    summary = dict(n=len(x),delay_ms=q(1000*tau),sample_delay_ms=1000*lag,condition=q(cond),
                   condition_max=cond.max(),fraction_condition_over_10=np.mean(cond>10),
                   positive_determinant=np.mean(det>0),cos_iota_positive=np.mean(x['cos_iota']>0))
    extract = [1000*tau,det,cond,x['cos_iota'],idx]
    header = ['delay_ms','det','condition','cos_iota','noise_trial']
    for name,fit in [('primary',im),('ring220',rd)]:
        (h0,h,dh),(l0,l,dl) = fit
        v = solve(R,h,l)
        noisy = solve(R,h+dh,l+dl)
        fixed = solve(R,h0,l0)
        flipped = solve(R,h,-l)
        assert np.all(v*flipped <= 1e-12)
        summary[name] = dict(H1_L1_coeff_real_imag=[[a.real,a.imag] for a in [h0,l0]],
                    L_minus_H_rad=np.angle(l0*h0.conjugate()),offset_from_pi_rad=phase(h0,l0),
                    L_over_H_magnitude=abs(l0/h0),sky_offset_rad=q(phase(h,l)),
                    perturbed_offset_rad=q(phase(h+dh,l+dl)),sky=summarize(v),
                    fixed_delay=summarize(fixed),plus_noise=summarize(noisy),
                    L1_flip=summarize(flipped),timing_sign_change=np.mean(v*fixed<0),
                    noise_sign_change=np.mean(v*noisy<0),
                    sky_cond_le_10=summarize(v[cond<=10]) if np.any(cond<=10) else None)
        extract.extend([phase(h,l),v,fixed,noisy,flipped])
        header.extend([name+'_'+label for label in ('offset','V_I','fixed','perturbed','flip')])
    sample = np.linspace(0,len(x)-1,512,dtype=int)
    rows(f'results/{e}_polarization_extract.csv',['index']+header,
         ([i,*r] for i,r in zip(sample,np.array(extract).T[sample])))
    dump(f'results/{e}_parity.json',summary)


if __name__ == '__main__':
    for e in EV[:2]:
        run(e)
