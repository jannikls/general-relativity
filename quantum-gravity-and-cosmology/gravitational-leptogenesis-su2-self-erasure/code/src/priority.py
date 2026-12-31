"""Re-query public reference metadata. Network snapshot is not a proof of priority."""
import urllib.parse as u,urllib.request as r,json
def api(path):
    with r.urlopen('https://inspirehep.net/api/'+path, timeout=40) as data:
        return json.load(data)
for ax in ['2601.13532','2412.09490','2104.00583','2404.19726','1706.03765']:
    ref=str(api('arxiv/'+ax)['metadata']['control_number'])
    res=api('literature?'+u.urlencode(dict(q='refersto:recid:'+ref,fields='titles,arxiv_eprints,references',size=200)))['hits']
    print('#',ax,ref,res['total'],sep='\t',flush=True)
    for h in res['hits']:
        m=h['metadata']
        if not any(i.get('record',{}).get('$ref','').endswith('/'+ref) for i in m.get('references',[])):continue
        print(ax,h['id'],m.get('arxiv_eprints',[{}])[0].get('value',''),m['titles'][0]['title'],sep='\t')
