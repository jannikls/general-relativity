import requests,datetime,hashlib,time,json
queries=['a Alexey Milekhin and date 2021->2026','titles.title:wormhole* and (abstracts.value:electroweak or abstracts.value:"magnetic black holes" or abstracts.value:"Maldacena-Milekhin-Popov") and date 2018->2026','titles.title:wormhole* and (fulltext:"electroweak corona" or fulltext:"Ambjorn-Olesen") and date 2018->2026','titles.title:wormhole* and (abstracts.value:"achronal" or abstracts.value:"smeared null") and date 2018->2026','titles.title:wormhole* and (abstracts.value:"channel capacity" or abstracts.value:"information transfer") and date 2018->2026']
out=[]
for query in queries:
    r=requests.get('https://inspirehep.net/api/literature',params=dict(q=query,size=100,fields='titles,control_number,arxiv_eprints,earliest_date'),timeout=50)
    r.raise_for_status()
    hits=r.json()['hits'];records=[a['metadata'] for a in hits['hits']]
    out.append(dict(url=r.url,utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),sha256=hashlib.sha256(r.content).hexdigest(),total=hits['total'],rows=[[a.get('control_number'),a.get('arxiv_eprints',[{}])[0].get('value'),a.get('earliest_date'),a['titles'][0]['title']] for a in records]))
    time.sleep(1)
print(json.dumps(out,indent=1,ensure_ascii=False))
