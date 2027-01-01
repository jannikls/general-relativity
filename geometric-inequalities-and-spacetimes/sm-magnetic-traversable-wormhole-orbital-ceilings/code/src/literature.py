"""Public metadata only. Writes a fresh JSON result to stdout."""
import requests, time, sys, json, datetime, xml.etree.ElementTree as ET
from hashlib import sha256
out=[]
def get(u,**p):
    item=dict(url=requests.Request("GET",u,params=p).prepare().url,utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
    out.append(item)
    for k in range(3):
        try:
            r=requests.get(u,params=p,timeout=24)
            item.update(status=r.status_code,sha256=sha256(r.content).hexdigest())
            r.raise_for_status()
            print(item["url"],len(r.content),file=sys.stderr)
            return r
        except Exception as e:
            if k==2: item.update(error=str(e))
            else: time.sleep(3*(1+k))
def mini(m):
    return [m.get("control_number"),m.get("arxiv_eprints",[{}])[0].get("value"),m.get("earliest_date",m.get("preprint_date")),m.get("titles",[{}])[0].get("title"),m.get("authors",[{}])[0].get('full_name')]
base="https://inspirehep.net/api/"
qs=[]
for a in ['1807.04726','2008.06618','2004.06084']:
    r=get(base+'arxiv/'+a)
    if r is not None:
        m=r.json()['metadata'];out[-1]['record']=mini(m)
        qs.append("refersto:recid:"+str(m['control_number'])+" and date 2018->2026")
qs+=['a Milekhin, A and date 2021->2026 and (t wormhole or t wormholes or t traversable)', 't wormhole* and (abstract "electroweak" or abstract "magnetic black holes" or abstract "Maldacena-Milekhin-Popov") and date 2018->2026','a Ambjorn, J and a Olesen, P and date 1989']
for q in qs:
    for page in range(1,9):
        r=get(base+"literature",q=q,size=100,page=page,fields="control_number,titles,arxiv_eprints,earliest_date,preprint_date,authors.full_name",sort='mostrecent')
        if r is None: break
        h=r.json()['hits']; out[-1].update(total=h['total'],rows=[mini(x['metadata']) for x in h['hits']])
        if page*100>=h['total']: break
        time.sleep(1)
for p in [dict(id_list='1807.04726,2004.06084,2008.06618,1807.07917,1908.03273,2511.22671,2511.21017,2606.12528,2609.33511,2610.09847,2611.35086,2601.14573,2406.14357,2504.09304,2512.22928,2603.26051'),dict(search_query='(ti:wormhole OR ti:wormholes) AND (abs:electroweak OR abs:"Maldacena-Milekhin-Popov" OR au:Milekhin) AND submittedDate:[201801010000 TO 202612312359]')]:
    time.sleep(4)
    r=get('https://export.arxiv.org/api/query',max_results=100,**p)
    if r is None:continue
    root=ET.fromstring(r.content)
    out[-1]['rows']=[[t.findtext('{*}id'),t.findtext('{*}published')," ".join(t.findtext('{*}title').split())] for t in root.findall('{*}entry')]
print(json.dumps(out,indent=1,ensure_ascii=False))
