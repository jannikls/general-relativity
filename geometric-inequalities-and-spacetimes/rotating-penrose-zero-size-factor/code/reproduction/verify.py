"""Compare the released PDF to the page-by-page number index using Poppler."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O and PYTHONOPTIMIZE.")
import csv, hashlib, re, subprocess, sys
from pathlib import Path
p=Path(sys.argv[1])
root=Path(__file__).resolve().parent
assert hashlib.sha256(p.read_bytes()).hexdigest()==(root/'products.sha256').read_text().split()[0]
pages=subprocess.check_output(['pdftotext','-raw',str(p),'-']).decode('utf-8').split('\f')
assert len(pages)==31 and not pages[-1].strip()
index=list(csv.DictReader((root/'numbers.tsv').read_text().splitlines(),delimiter='\t'))
seen=digits=joins=0
for n,s in enumerate(pages[:-1],1):
    tokens=re.findall(r'[0-9]+(?:\.[0-9]+)*',s)
    rows=[row for row in index if int(row['page'])==n]
    assert len(rows)==len(tokens)
    offset=0
    for i,(r,t) in enumerate(zip(rows,tokens),1):
        assert int(r['token'])==i and r['value']==t and r['check']=='match'
        assert int(r['first_glyph'])==offset+1 and int(r['last_glyph'])==offset+len(t)
        assert r['reading'].replace('^','')==t
        seen+=1
        digits+=len(t.replace('.',''))
        joins+=int('^' in r['reading'])
        offset+=len(t)
assert seen==len(index)==2317 and digits==3921 and joins==8
print(seen,'tokens,',digits,'digits and',joins,'superscript joins matched')

