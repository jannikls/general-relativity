"""Pin used assets only. Invoke from a disposable replay, never a source tree."""
import csv
import hashlib
import json
import subprocess
from pathlib import Path

if not __debug__:
    raise RuntimeError('Enable assertions for input verification')

BASE = 'https://gwosc.org/api/v2/'
EVENTS = ['GW250114_082203','GW150914']
ZEN = {
    'raw/NR.h5': ('16877102','posterior_samples_NRSur7dq4.h5'),
    'raw/lvk.tar.gz': ('16877102','GW250114_data_release.tar.gz'),
    'raw/PE15.h5': ('6513631','IGWN-GWTC2p1-v2-GW150914_095045_PEDataRelease_mixed_cosmo.h5')
}
RECORD_ROOTS = {
    '16877102': 'https://zenodo.org/records/16877102/files/',
    '6513631': 'https://zenodo.org/records/6513631/files/',
}

MANIFEST = Path('data/inputs.csv')


def digest(path,algorithm='sha256'):
    with open(path,'rb') as f:
        return hashlib.file_digest(f,algorithm).hexdigest()


def sources():
    out = {}
    for e in EVENTS:
        p = 'data/'+e+'.json'
        out[p] = BASE+'events/'+e+'/strain-files'
        meta = json.loads(Path(p).read_bytes())
        assert not meta['next']
        use = [v for v in meta['results'] if v['sample_rate_kHz']==4]
        assert sorted(v['detector'] for v in use)==['H1','L1']
        for v in use:
            key = v['detector']+'-'+str(v['gps_start'])+'-4kHz'
            assert v['detail_url']==BASE+'strain-files/'+key
            path = 'data/'+key+'.json'
            out[path] = v['detail_url']
            det = json.loads(Path(path).read_bytes())
            assert all(v[k]==det[k] for k in ('gps_start','detector','sample_rate_kHz','hdf5_url'))
            url = v['hdf5_url']
            assert url.startswith('https://gwosc.org/archive/data/')
            raw = 'raw/'+url.split('/')[-1]
            assert Path(raw).stat().st_size==det['filesize_bytes']
            out[raw] = url
    for p,(record,name) in ZEN.items():
        out[p] = 'https://zenodo.org/api/records/'+record+'/files/'+name+'/content'
    out['raw/lvk.tar.gz'] = 'https://zenodo.org/records/16877102/files/GW250114_data_release.tar.gz?download=1'
    return out


def mirror(url):
    if not url.startswith('https://gwosc.org/archive/data/'):
        return ''
    run,bucket,name = url.rsplit('/',3)[1:]
    folder = {'O1':'O1/strain.4k/hdf.v1',
              'O4b_4KHZ_R1':'O4b/O4b_4KHZ_R1/STRAIN_HDF'}[run]
    return f'https://osdf-director.osg-htc.org/gwdata/{folder}/{name[2:4]}/{bucket}/{name}'


def candidates(row,prefer_archive):
    url = row['url']
    alt = mirror(url)
    if alt:
        yield from ([alt,url] if prefer_archive else [url,alt])
        tail = alt.split('.org/',1)[1]
        for host in ['osdf1.amst.nrp.internet2.edu','lond-osdf-xcache01.es.net','amst-osdf-xcache01.es.net']:
            yield 'https://'+host+':8443/'+tail
    elif row['path'] in ZEN:
        record,name = ZEN[row['path']]
        yield url
        for other in (RECORD_ROOTS[record]+name+'?download=1',
                      f'https://zenodo.org/api/records/{record}/files/{name}/content'):
            if other != url:
                yield other
    else:
        yield url


def get(row,path,prefer_archive):
    import tempfile, time
    for attempt in range(3):
        if attempt:
            time.sleep(35*attempt)
        for url in candidates(row,prefer_archive):
            print('request',url,flush=True)
            with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
                part = Path(tmp)/'download'
                status = subprocess.run(['curl','-fsSL','--proto','=https','--proto-redir','=https',
                    '--connect-timeout','20','--max-time','350','-o',str(part),url])
                if status.returncode or part.stat().st_size != int(row['bytes']):
                    continue
                if digest(part) != row['sha256']:
                    print('digest mismatch',url,flush=True)
                    continue
                part.replace(path)
                return
    raise IOError('No verified copy available for '+str(path))


def verify(cache=None,live=False,prefer_archive=False):
    """Existing sealed metadata or fresh metadata, and either cache or new raw inputs."""
    Path('raw').mkdir(exist_ok=True)
    with MANIFEST.open() as f:
        manifest = list(csv.DictReader(f))
    for row in manifest:
        path = Path(row['path'])
        assert path.parent in (Path('data'),Path('raw')) and row['url'].startswith('https://')
        if path.parent==Path('raw') and cache is not None:
            src = (cache/path.name).resolve(strict=True)
            path.symlink_to(src)
        elif live or not path.exists():
            get(row,path,prefer_archive)
        if path.stat().st_size!=int(row['bytes']) or digest(path)!=row['sha256']:
            raise ValueError('input changed: '+str(path))
        if row['zenodo_md5']:
            assert digest(path,'md5')==row['zenodo_md5']
        else:
            assert row['second_sha256']==row['sha256']
        print('verified',path,flush=True)
    assert len(manifest)==13 and sources()=={v['path']:v['url'] for v in manifest}


if __name__=='__main__':
    verify()
