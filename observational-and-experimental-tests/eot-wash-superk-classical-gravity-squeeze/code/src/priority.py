"""Network searches record dates, result IDs, titles and status (UTC)."""
from urllib.parse import urlencode
from urllib.request import urlopen, Request
from datetime import datetime, timezone
import xml.etree.ElementTree as ET
import json,time,concurrent.futures as cf
from pathlib import Path
terms=[('gravity','smearing','decoherence'),('gravity','torsion','smearing'),('Diosi','Super-Kamiokande'),('postquantum','gravity','diffusion'),('XENONnT','gravity','decoherence'),('Eot-Wash','collapse'),('gravity','Pathfinder','diffusion'),('gravity','smeared','Newtonian'),('gravity','Super-Kamiokande','collapse'),('gravity','classical','Braccini'),('gravity','Oppenheim','Sajjad')]
def query(api):
    for i,words in enumerate(terms):
        if api=='INSPIRE':
            url='https://inspirehep.net/api/literature?'+urlencode({'q':' and '.join('("' +x+'")' for x in words)+' and date < 2026-12-31','size':50,'sort':'mostrecent','fields':'titles,arxiv_eprints,earliest_date,dois'})
        else:
            url='https://export.arxiv.org/api/query?'+urlencode({'search_query':' AND '.join('all:"'+x+'"' for x in words)+' AND submittedDate:[199001010000 TO 202612302359]','max_results':50,'sortBy':'submittedDate','sortOrder':'descending'})
        out={'source':api,'words':words,'url':url,'utc':datetime.now(timezone.utc).isoformat()}
        for retry in range(2):
            try:
                with urlopen(Request(url,headers={'User-Agent':'Gravity-bibliography/1.0'}),timeout=40) as f: r=f.read()
                if api=='INSPIRE':
                    h=json.loads(r)['hits'];out.update(total=h['total'],rows=[(z['id'],z['metadata']) for z in h['hits']])
                else:
                    t=ET.fromstring(r);out.update(total=int(t.findtext('{*}totalResults')),rows=[[z.findtext('{*}'+x) for x in ('id','title','published')] for z in t.findall('{*}entry')])
                break
            except Exception as e:
                out.setdefault('errors',[]).append(str(e));time.sleep(5)
        Path(f'data/search/{api}-{i:02}.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
        print(api,words,out.get('total'),out.get('errors'),flush=True)
        time.sleep(4 if api=='arxiv' else 1)
with cf.ThreadPoolExecutor(2) as p:list(p.map(query,['INSPIRE','arxiv']))
