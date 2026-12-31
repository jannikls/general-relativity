"""Check an official snapshot against whole-record hashes and compact release projections."""
from pathlib import Path
import sys,hashlib,tarfile,json,csv
def digest(b):return hashlib.sha256(b).hexdigest()
def canonical(e):return digest(json.dumps(e,sort_keys=True,separators=(',',':'),allow_nan=False).encode())
def projection(e):
 keys=['commonName','version','catalog.shortName','network_matched_filter_snr','p_astro']
 keys.extend(k+s for k in ['mass_1_source','mass_2_source','chi_eff','final_mass_source'] for s in ['','_lower','_upper'])
 return {k:e[k] for k in keys}
if __name__=='__main__':
 if not __debug__:raise RuntimeError('Assertions required')
 manifest=list(csv.DictReader(open('sources/events.csv')))
 assert len(manifest)==519 and len({(r['release'],r['id']) for r in manifest})==519
 path=Path(sys.argv[1])
 assert digest(path.read_bytes())=='bae8d73ee39296f40c680bb5a1eb7c0405415a558d5d95271e2de86b596b3800'
 with tarfile.open(path) as a:
  def members(k):return json.load(a.extractfile('snapshot-2026-12-18/'+k+'/'+k+'.json'))['events']
  cumulative=members('GWTC')
  allrows=members('allevents')
 assert len(cumulative)==492
 sets={tag:json.load(open('sources/'+tag+'.json'))['events'] for tag in {r['release'] for r in manifest}}
 for r in manifest:
  name,tag=r['id'],r['release']
  e=(allrows if tag=='GWTC-4.0' else cumulative)[name]
  assert tag==e['catalog.shortName'] and canonical(e)==r['sha256']
  assert e['jsonurl']==r['url'] and projection(e)==sets[tag][name]
 assert sum(map(len,sets.values()))==519
 print('PASS 519 release records, complete hashes and selected fields')
