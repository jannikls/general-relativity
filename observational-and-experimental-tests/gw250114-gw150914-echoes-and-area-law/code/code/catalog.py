"""Summarize the two full-signal PE releases and save analysis masks and PSDs."""
from common import EV, Data, np, area, delay, rows, dump, pe, modes, lal, q


def main():
    report = dict(MTSUN=lal.MTSUN_SI,MRSUN=lal.MRSUN_SI)
    for e in EV[:2]:
        x = pe(e)
        m,a = x['final_mass'],x['final_spin']
        delay_s = delay(m,a)
        assert .18<delay_s.min()<delay_s.max()<.42
        init = area(x['mass_1'],x['a_1'])+area(x['mass_2'],x['a_2'])
        ratio = area(m,a)/init
        res = {k:q(x[k]) for k in ('mass_1','mass_2','final_mass','final_spin','redshift','chirp_mass')}
        res.update(n=len(x),delay_s=q(delay_s),delay_range=[min(delay_s),max(delay_s)],
                   kerr_220_221=q(np.array([modes(mm,aa) for mm,aa in zip(m,a)])),IMR_area_ratio=q(ratio),
                   IMR_nonincreasing=int(sum(ratio<=1)),initial_area=q(init))
        if e==EV[0]:
            res['network_snr'] = q(x['network_matched_filter_snr'])
        report[e] = res
        rows('data/'+e+'_posterior_extract.csv',['index','Mf_detector','chi_f','delay_sec','Afinal_Ainitial'],(
            [j,m[j],a[j],delay_s[j],ratio[j]] for j in np.linspace(0,len(x)-1,256,dtype=int)))
        Data(e).save()
    dump('results/catalog.json',report)


if __name__=='__main__':
    main()
