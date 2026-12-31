"""Recheck witnesses with identical mathematical constants in descending order of expected cost."""
import csv
rows=[]
for f in ['first','second','third','fourth']:rows+=list(csv.DictReader(open(f+'.csv')))
rows.sort(key=lambda r: (r['label'].startswith('low') and r['m']=='1',r['id']=='Cyg',-float(r['alpha'])),reverse=True)
with open('all.csv','w') as stream:
    w=csv.DictWriter(stream,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
