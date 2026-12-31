"""Finite-interval GLS. All strain and template inputs start at the cut."""
from common import Data, F, N, EV, area, pe, modes, lal, q, rows, dump, rank, np, linalg, fft

STARTS = (4, 6, 8, 10.5, 12, 16, 20)
L = 256
MASS = np.arange(40, 100.01, .5)
SPIN = np.arange(96) / 100


def whiten(z, d):
    # Regularize the downsampling roll-off in the strain PSD, before differencing.
    p = z.psd[d]
    floor = .1 * np.median(p[(z.f >= 200) & (z.f <= 350)])
    s = np.maximum(p, floor) * (2*np.sin(np.pi*z.f/F))**4
    cov = linalg.toeplitz(fft.irfft(s)[:L-2] * F/2)
    chol = np.tril(linalg.cholesky(cov, lower=True))
    rel = np.linalg.norm(chol @ chol.T-cov)/np.linalg.norm(cov)
    inv = linalg.solve_triangular(chol, np.eye(L-2), lower=True)
    identity_error = abs(inv @ cov @ inv.T - np.eye(L-2)).max()
    assert rel < 1e-12 and identity_error < 1e-6
    W = linalg.solve_triangular(chol, np.diff(np.eye(L), n=2, axis=0), lower=True)
    # Row i is timestamped at i+2, and cannot see later samples.
    assert not np.triu(W, 3).any()
    assert np.max(abs(W @ np.ones(L))) < 1e-8
    return W, dict(psd_floor_scaled=floor, condition=np.linalg.cond(cov),
                   cholesky_relative_error=rel, whitened_cov_max_error=identity_error)


def design(ft):
    t = np.arange(L)/F
    y = np.exp((2j*np.pi*ft[..., 0] - 1/ft[..., 1])[..., None]*t)
    return np.stack((y.real, y.imag), axis=-1).swapaxes(-3, -2).reshape(*ft.shape[:-2], L, -1)


def grid():
    # Dimensionless Kerr frequency and damping are functions of spin only.
    mass, spin = np.meshgrid(MASS, SPIN)
    mass, spin = mass.ravel(), spin.ravel()
    f = np.array([modes(70., a) for a in SPIN])
    ft = np.repeat(f, len(MASS), axis=0)
    ft[:, :, 0] *= 70/mass[:, None]
    ft[:, :, 1] *= mass[:, None]/70
    assert np.allclose(ft[1841], modes(mass[1841], spin[1841]), rtol=1e-10)
    return mass, spin, ft


def basis(W, x):
    return [np.linalg.qr(w @ x, mode='reduced')[0] for w in W]


def power(Q, y):
    """y[d] columns are trials. Return total powers (grid, trial) for both models."""
    p = sum((u @ v)**2 for u, v in zip(Q, y))
    p = p.reshape(-1, 4, y[0].shape[1])
    return np.stack((p[:, :2].sum(1), p.sum(1)))


def bank(Q):
    return [u.swapaxes(-1, -2).reshape(-1, L-2) for u in Q]


def fit(des, Y, j):
    coeff = np.array([np.linalg.lstsq(x[:, :j], y, rcond=None)[0] for x,y in zip(des,Y)])
    return coeff, [x[:, :j] @ a for x,a in zip(des,coeff)]


def run(e):
    z = Data(e)
    x = pe(e)
    m, a = np.median(x['final_mass']), np.median(x['final_spin'])
    tm = m*lal.MTSUN_SI
    ai = area(x['mass_1'],x['a_1']) + area(x['mass_2'],x['a_2'])
    ref = modes(m, a)
    mass, spin, ft = grid()
    W, info = zip(*(whiten(z,d) for d in range(2)))
    des = [w @ design(ref) for w in W]
    Q = bank(basis(W, design(ref)))
    G = bank(basis(W, design(ft)))
    out = dict(reference_mass=m, reference_spin=a, M_ms=tm*1000, modes_Hz_s=ref,
               white=info, samples=L, grid_points=len(mass), fits={})
    table, trials, scans, injections = [], [], [], []
    for h in STARTS:
        j = round(h*tm*F)
        assert j > 0
        y = [w @ z.pieces(d, j, j+L).T for d,w in enumerate(W)]
        observed = [v[:, -1] for v in y]
        fixed = power(Q, y)[:, 0]
        delta = fixed[1]-fixed[0]
        trials.append(np.array([fixed[0],delta]))
        free = power(G,[v[:, None] for v in observed])[:,:,0]
        summary = dict(start_sample=j, start_ms=1000*j/F, power220=rank(fixed[0,-1],fixed[0,:-1]),
                       delta=rank(delta[-1],delta[:-1]),
                       noise_rms=[np.sqrt(np.mean(v[:, :-1]**2)) for v in y])
        for r, label in enumerate(['220','220+221']):
            n = 2+2*r
            b = free[r].argmax()
            c, pred = fit([w @ design(ft[b]) for w in W], observed, n)
            c0, pred0 = fit(des, observed, n)
            assert abs(sum(u@u for u in pred)-free[r,b]) < 1e-6
            assert abs(sum(u@u for u in pred0)-fixed[r,-1]) < 1e-6
            ratio = area(mass[b],spin[b])/np.median(ai)
            edge = bool(mass[b] in MASS[[0,-1]] or spin[b] in SPIN[[0,-1]])
            loss = free[r,b]-fixed[r,-1]
            summary[label] = dict(fixed_coeff=c0, fitted_coeff=c, best_mass=mass[b], best_spin=spin[b],
                                  fitted_modes_Hz_s=ft[b,:r+1], grid_edge=edge, power=free[r,b],
                                  fixed_to_free_gain=loss, area_over_IMR_initial_median=ratio)
            table.append([h,j,1000*j/F,label,*ft[b,0],mass[b],spin[b],int(edge),free[r,b],
                          fixed[r,-1],loss,ratio,delta[-1],summary['delta']['p']])
            if h == 10.5 and r == 0:
                rows(f'results/{e}_ring_trace.csv',
                     ['ms_from_peak','H1_white','H1_ref220','L1_white','L1_ref220'],
                     zip(1000*(np.arange(2,L)+j)/F,observed[0],pred0[0],observed[1],pred0[1]))
                # Exact additive error samples in the fixed-220 linear estimator.
                err = [np.linalg.lstsq(d[:, :2],v[:,:-1],rcond=None)[0] for d,v in zip(des,y)]
                rows(f'results/{e}_ring_noise.csv',['trial','Hcos','Hsin','Lcos','Lsin'],
                     zip(range(N),*err[0],*err[1]))
            if r == 0:
                pred_single = pred
        if h in (6,10.5):
            # Real noise + fitted free 220. Refit both entire Kerr grids in each trial.
            vals = []
            for lo in range(0,N,64):
                yy = [v[:,lo:lo+64]+u[:,None] for v,u in zip(y,pred_single)]
                pv = power(G, yy)
                bi = pv[0].argmax(0)
                vals.append(np.c_[mass[bi],spin[bi],area(mass[bi],spin[bi])/np.median(ai),
                                  pv[1].max(0)-pv[0].max(0)])
            vals = np.vstack(vals)
            boundary = np.isin(vals[:,0],MASS[[0,-1]]) | np.isin(vals[:,1],SPIN[[0,-1]])
            summary['free_gain_vs_injected_single'] = rank(free[1].max()-free[0].max(),vals[:,3])
            summary['single_injection_refits'] = dict(mass_spin_ratio=q(vals[:,:3]),
                                                      boundary_count=int(sum(boundary)))
            injections.extend([[h,k,*v] for k,v in enumerate(vals)])
            scans.extend(zip(np.repeat(h,len(mass)),mass,spin,free[0],free[1]))
        out['fits'][str(h)] = summary
    arr = np.array(trials)
    for k,name in enumerate(['max_power220','max_delta']):
        v = arr[:,k].max(0)
        out[name] = rank(v[-1],v[:-1])
    dump(f'results/{e}_ring.json',out)
    rows(f'results/{e}_ring.csv',
         ['start_M','offset_samples','offset_ms','model','f220_Hz','tau220_s','Mdet','chi','edge',
          'power','ref_power','gain','area_ratio','fixed_delta','fixed_delta_rank'],table)
    rows(f'results/{e}_ring_trials.csv',['trial']+[f'{s}_{h}M' for h in STARTS for s in ('power','delta')],
         zip(range(N+1),*arr.reshape(-1,N+1)))
    rows(f'results/{e}_ring_refits.csv',['start_M','trial','mass','spin','area_ratio','gain'],injections)
    rows(f'results/{e}_ring_grid.csv',['start_M','mass','spin','power220','power220_221'],scans)
    return arr.max(0)


if __name__ == '__main__':
    v = np.maximum(*[run(e) for e in EV[:2]])
    dump('results/ring_family.json',{name:rank(u[-1],u[:-1]) for name,u in zip(['power220','delta'],v)})
