"""Small bibliographic receipt from INSPIRE with search terms and stable record IDs."""
import json,subprocess,urllib.parse
from pathlib import Path
terms=['a Borgs, C and date 1984 and title gauge','a Seiler, E and date 1978 and title gauge','a Munster, G and date 1981 and title gauge','a Balaban, T and title gauge and date 1980->1990','a Chatterjee, Sourav and title Yang-Mills and date 2019->2026','title lattice and title area law and date 2025->2026','title lattice and title mass gap and date 2025->2026']
out={}
for t in terms:
 u='https://inspirehep.net/api/literature?'+urllib.parse.urlencode(dict(q=t,size=20,fields='titles,dois,arxiv_eprints'))
 try:
  r=json.loads(subprocess.check_output(['curl','-fsSL','--max-time','12',u]))
  out[t]=dict(total=r['hits']['total'],hits=[dict(id=v['id'],title=v['metadata']['titles'][0]['title'],arxiv=v['metadata'].get('arxiv_eprints',[]),doi=v['metadata'].get('dois',[])) for v in r['hits']['hits']])
 except Exception as e: print(t,str(e));continue
 print(t,out[t]['total'])
Path('data/literature.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
