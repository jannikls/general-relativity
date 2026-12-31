import requests,datetime,json,time,concurrent.futures as cf
from pathlib import Path
out=Path('literature')
def get(q):
 for i in range(3):
  try:
   r=requests.get('https://inspirehep.net/api/literature',params=dict(q=q,fields='titles,arxiv_eprints,citation_count,earliest_date,dois',size=100),timeout=30)
   r.raise_for_status()
   h=r.json()['hits']
   return dict(time=datetime.datetime.now(datetime.timezone.utc).isoformat(),query=q,url=r.url,total=h['total'],rows=[(z['id'],z['metadata'].get('arxiv_eprints',[{}])[0].get('value'),z['metadata']['titles'][0]['title'],z['metadata'].get('citation_count')) for z in h['hits']])
  except Exception as e:
   time.sleep(2*(i+1));err=str(e)
 return dict(query=q,error=err)
def save(n,q):
 a=get(q)
 print(n,a.get('total'),a.get('error'),flush=True)
 (out/(n+'.json')).write_text(json.dumps(a,indent=2,ensure_ascii=False)+'\n')
 return a
def f(s):
 a=save(s,'arxiv:'+s)
 if a.get('rows'):
  q='refersto:recid:'+a['rows'][0][0]
  if a['rows'][0][-1]>100:q+=' and (title Kerr or abstract superradiance or title rotating or title superradiant)'
  save('forward-'+s,q)
with cf.ThreadPoolExecutor(3) as pool:
 list(pool.map(f,'2611.32438 2407.20921 1905.08762 1905.08255 2111.02248 2510.24006 2406.13949 2112.14361 2101.11648 1301.4995 1105.3445'.split()))
 for i,q in enumerate(['(title Kerr and (title island* or title "Page curve" or title "quantum extremal"))','(abstract superradiance and (abstract island* or abstract "quantum extremal surface"))','(abstract Kerr and abstract "quantum extremal surface")','(title greybody and title island*)','(title horizon and title island* and title outside)']):
  save('search'+str(i),'date 2020->2026 and '+q)
