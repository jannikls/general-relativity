"""Area consistency checks. Read only named numeric members of the release."""
import io
import tarfile
from common import np, h5py, area, dump, q, rows


def compare(initial, final):
    # All pairs, without storing the Cartesian product. Distribution under
    # independent sampling of the two published empirical marginals.
    y = np.sort(final)
    def count(r):
        return int(np.searchsorted(y,initial*r,side='right').sum())
    n = len(initial)*len(final)
    ratios = []
    for frac in (.05,.5,.95):
        lo,hi = 0.,float(y.max()/initial.min())+1.
        for _ in range(50):
            mid = (lo+hi)/2
            if count(mid) < np.ceil(n*frac):
                lo = mid
            else:
                hi = mid
        ratios.append(hi)
    return dict(final_n=len(final),final=q(final),pairs=n,nonincreasing=count(1.),
                fraction_nonincreasing=count(1.)/n,ratio=ratios)


def main():
    with tarfile.open('raw/lvk.tar.gz') as tar:
        def read(name):
            return io.BytesIO(tar.extractfile('data/'+name).read())
        with h5py.File(read('area_law_inspiral_data.hdf5')) as f:
            i, = np.flatnonzero(f['times'][:]==-40)
            initial = f[f'area_insp_{i}'][:]
        report = dict(initial=q(initial),initial_n=len(initial))
        datasets = dict(initial=initial)
        for label in ['220_10.5M','220+221_6M']:
            with h5py.File(read('ringdown_areas/'+label+'_final_mass_spin_area.hdf5')) as f:
                af = f['Area_f'][:]
                check = 8*np.pi*area(f['M_f'][:],f['chi_f'][:])
                assert np.allclose(af,check,rtol=1.e-6)
                datasets[label] = af
        datasets['pyRing'] = np.load(read('remnant_area_pyring_reweighted.npy'),allow_pickle=False)
    for label,af in datasets.items():
        assert np.all(np.isfinite(af)) and np.all(af>0)
        if label!='initial':
            report[label] = compare(initial,af)
    dump('results/GW250114_split_areas.json',report)
    rows('data/GW250114_area_extract.csv',['series','index','area_Msun_squared'],
         ([label,i,af[i]] for label,af in datasets.items()
          for i in np.linspace(0,len(af)-1,256,dtype=int)))


if __name__ == '__main__':
    main()
