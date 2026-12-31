"""Look up direct citations to close papers and search public OpenRSI issue titles."""
from urllib.parse import urlencode
from urllib.request import urlopen,Request
from datetime import datetime,timezone
from pathlib import Path
import json,time,hashlib
def get(u):
    r=Request(u,headers={'User-Agent':'Gravity-bibliography/1.0'})
    with urlopen(r,timeout=45) as f:return f.read()
for k,id in enumerate(['2605.05375','2611.38148','2506.05507','2002.11761']):
    d={'utc':datetime.now(timezone.utc).isoformat(),'paper':id}
    try:
        url='https://inspirehep.net/api/arxiv/'+id
        ctl=json.loads(get(url))['metadata']['control_number']
        q='refersto:recid:'+str(ctl)+' and date < 2026-12-31'
        if k==3:q+=' and (smearing or decoherence or "collapse models" or "Diosi" or "postquantum")'
        u='https://inspirehep.net/api/literature?'+urlencode({'q':q,'size':100,'fields':'titles,arxiv_eprints,earliest_date'})
        d.update(url=u,lookup=url)
        h=json.loads(get(u))['hits']
        d.update(total=h['total'],rows=[(z['id'],z['metadata']) for z in h['hits']])
    except Exception as e:d.update(error=str(e))
    print(id,d.get('total'),d.get('error'),flush=True)
    Path('data/search/cites-'+id+'.json').write_text(json.dumps(d,indent=2,ensure_ascii=False)+'\n')
    time.sleep(2)
for k,q in enumerate(['"Super-Kamiokande" "Diosi"','"Eöt-Wash" "smearing"','"Pathfinder" "XENONnT"']):
    u='https://api.github.com/search/issues?'+urlencode({'q':'repo:OpenRSI-Foundation/physics-commons created:<=2026-12-30 '+q,'per_page':60})
    d={'utc':datetime.now(timezone.utc).isoformat(),'url':u}
    try:
        h=json.loads(get(u));d.update(total=h['total_count'],rows=[(z['html_url'],z['created_at'],z['title']) for z in h['items']])
    except Exception as e:d.update(error=str(e))
    print(q,d.get('total'),d.get('error'),flush=True)
    Path(f'data/search/github-{k}.json').write_text(json.dumps(d,indent=2,ensure_ascii=False)+'\n')
    time.sleep(3)
