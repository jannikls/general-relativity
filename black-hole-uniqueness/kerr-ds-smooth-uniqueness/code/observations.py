"""Reproduce the two tetrad passes and export full precision plot data."""
import sys
if sys.flags.optimize:
    raise SystemExit("Unoptimized Python required")
import contextlib, io, json
from pathlib import Path
import frame_metrics as m
mp=m.mp
def run():
    report=io.StringIO()
    observations=[]
    passes=[]
    for prec in (140,170):
        mp.mp.dps=prec
        m.saved={}; m.worst={}; m.tests=[]
        with contextlib.redirect_stdout(report):
            m.evaluate_samples(False)
        assert len(m.tests)==len(m.saved)==52
        passes.append(m.saved)
        observations.append({t:d for t,d in m.tests})
    lo,hi=passes
    assert set(lo)==set(hi)
    worst=m.peak(x-y for k in hi for x,y in zip(lo[k],hi[k]))
    assert worst<mp.mpf('1e-60')
    print('max absolute change over 10 observables per sample',m.ps(worst),file=report)
    for k in ('Curzon(1.9)','Kasner(2.73)','PD(b=0.08,n=0.12)','Q-corner(j=3,k=-5)','Q-corner(j=3,k=5)'):
        print('V',k,mp.nstr(hi[k][4],68),file=report)
    print('PASS precision replay',file=report)
    text=report.getvalue()
    for k,d in observations[1].items():
        for key in ('negV_scaled','f_scaled','lead_err','ReV','ImV','abs_f','gap'):
            if key in d:
                assert abs(d[key]-observations[0][k][key])<mp.mpf('1e-60')
    samples={k:{a:mp.nstr(t,65) for a,t in d.items()} for k,d in observations[1].items()}
    return text,json.dumps(samples,indent=2,sort_keys=True)+'\n'

if __name__=='__main__':
    text,rows=run()
    assert text==Path('evidence/numeric_replay.log').read_text()
    print(rows,end='')
