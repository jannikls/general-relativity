"""From run root, fetch missing originals only. Verify against original receipts when present."""
if not __debug__: raise SystemExit('Assertions required. Run without -O or PYTHONOPTIMIZE.')
import concurrent.futures,hashlib,subprocess,json,pathlib,datetime
P=pathlib.Path
dest=P('data/raw')
dest.mkdir(parents=True,exist_ok=True)
rec=P('data/sources.json')
import sys
old=json.loads(rec.read_text())
assert len(old)==23
if sys.argv[1:] not in ([],["--all"]): raise SystemExit("use --all for contextual documents")
def validate(key,url,p):
    b=p.read_bytes()
    if key.endswith('.pdf') and not b.startswith(b'%PDF'):
        raise ValueError(f'Invalid PDF: {key}')
    if key=='ceffyl_data.zip' and hashlib.md5(b).hexdigest()!='b18bfd6fcfa310b7b9f9f0b4293eaefe':
        raise ValueError('Unexpected KDE release')
    size,digest=len(b),hashlib.sha256(b).hexdigest()
    if rec.exists():
        r=old[key]
        if (url,size,digest)!=(r['url'],r['size'],r['sha256']):
            raise ValueError(f'Input differs from pin: {key}')
    return size,digest
def get(item):
    key,url=item
    p=dest/key
    if not p.exists():
        tmp=p.with_suffix(p.suffix+'.part')
        try:
            u=subprocess.check_output(['curl','-fsSL','--max-time','180','--retry','2','-w','%{url_effective}',url,'-o',str(tmp)]).decode()
            size,digest=validate(key,url,tmp)
            tmp.replace(p)
        finally: tmp.unlink(missing_ok=True)
    else:
        u=old.get(key,{}).get('effective',url)
        size,digest=validate(key,url,p)
    entry=dict(url=url,effective=u,size=size,sha256=digest,
               mtime_utc=datetime.datetime.fromtimestamp(p.stat().st_mtime,datetime.timezone.utc).isoformat())
    if key in old:
        entry=old[key]
    print(key,size,entry['sha256'],flush=True)
    return key,entry
urls=json.loads(P('src/sources.json').read_text())
if set(urls)!=set(old): raise ValueError('incomplete source map')
for name in urls:
    if name.endswith('.pdf') and len(sys.argv)==1: continue
    get((name,urls[name]))
