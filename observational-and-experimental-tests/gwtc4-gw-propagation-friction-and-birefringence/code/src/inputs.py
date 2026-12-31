"""Integrity checks and optional redownload of missing public files."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

import csv,hashlib,re,subprocess,sys
from pathlib import Path
def check(p,r):
    assert p.stat().st_size==int(r['bytes']),p
    for key,algo in [('sha256','sha256'),('zenodo_md5','md5')]:
        if r[key]:
            with p.open('rb') as f:
                assert hashlib.file_digest(f,algo).hexdigest()==r[key],p
if __name__=='__main__':
    with open('sources.csv') as manifest:
        records=list(csv.DictReader(manifest))
    assert len(records)==len({r['file'] for r in records})==37
    assert sum(bool(r['zenodo_md5']) for r in records)==10
    assert all(Path(r['file']).name==r['file'] and r['file'] not in ('', '.', '..') for r in records)
    mode=sys.argv[1:]
    assert set(mode) <= {"--numerical","--sirens","--fetch-missing"}
    assert not ("--numerical" in mode and "--sirens" in mode)
    if "--numerical" in mode:
        records=[r for r in records if r["file"].endswith((".json",".csv",".tar.gz"))]
        assert len(records)==14
    if "--sirens" in mode:
        records=[r for r in records if r["file"].startswith("c4_")]
        assert len(records)==9
    base=Path('data')
    base.mkdir(exist_ok=True)
    for r in records:
        p=base/r['file']
        if not p.exists() and '--fetch-missing' in sys.argv:
            tmp=p.with_suffix(p.suffix+'.part')
            subprocess.run(['curl','-fLsS','--retry','3','--max-time','240','-o',str(tmp),r['url']],check=True)
            check(tmp,r)
            tmp.rename(p)
        check(p,r)
    if len(records)<37:
        print("verified numerical subset",len(records),"SHA-256 and",sum(bool(r["zenodo_md5"]) for r in records),"MD5 values")
        sys.exit(0)
    assert set(base.iterdir())=={base/r['file'] for r in records}
    for r in records:
        n=r['file']
        if r['zenodo_md5']:
            landing='zenodo3.html' if n.startswith('c3_') else 'zenodo.html'
            html=(base/landing).read_text()
            mark=re.search(re.escape(n[3:])+r'</a>\s*</div>\s*<small[^>]*>md5:([a-f0-9]{32})',html)
            assert mark and mark[1]==r['zenodo_md5'] and n[3:] in r['url'],n
        if n.endswith(('.tar.gz','.csv')):
            assert any(r['url'] in p.read_text() for p in base.glob('dcc*.html')),n
    print('verified',len(records),'SHA-256 digests and',sum(bool(r['zenodo_md5']) for r in records),'Zenodo MD5 digests')
