"""Fetch only published Kerr shift data. Record checksums and selected rows."""
from verified import checked
import urllib.request, json, hashlib
commit='0afe6281bec6a6224bfd55fe4600d5966c6a7135'
out={}
for model in ['cubic_even','quartic_1','quartic_2']:
    for side in ['plus','minus']:
        for l in [2,3]:
            name=f'{model}_domega_{side}_l{l}_m{l}_n0.txt'
            url=f'https://raw.githubusercontent.com/pacmn91/BeyondKerrQNM/{commit}/QNM_shifts/{name}'
            b=urllib.request.urlopen(url,timeout=40).read()
            rows={t[0]:t[1:] for t in (line.split() for line in b.decode().splitlines()) if t and t[0] in ('0.','0.67','0.68','0.69')}
            assert len(rows)==4
            out[f'{model}_{side}_{l}']=dict(url=url,sha256=hashlib.sha256(b).hexdigest(),rows=rows)
payload=json.dumps(out,indent=2)+"\n"
checked("kerr.json",payload.encode())
print(payload,end="")

