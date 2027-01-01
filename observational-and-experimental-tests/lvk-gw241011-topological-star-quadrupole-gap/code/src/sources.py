"""Remote-only inventory. Archive files are pinned, metadata responses may change."""
import csv, subprocess, hashlib, os, sys, json, glob
from pathlib import Path
records={'z3.json':7007370,'z4.json':21403342,'zspin.json':17343574}
archives={'sim3.zip':('z3.json','IGWN-GWTC3-TGR-v1-sim.zip'),'Phenom.zip':('z4.json','SIM-Phenom.zip'),
          'EOB.zip':('z4.json','SIM-EOB.zip'),'spin.tar.gz':('zspin.json','GW241011_GW241110_data_release.tar.gz')}
dcc={'SIM3.tar.gz':'https://dcc.ligo.org/public/0180/P2100456/002/sim.tar.gz',
     'SIM4.tar.gz':'https://dcc.ligo.org/public/0206/P2600129/002/SIM.tar.gz'}
def fetch(url,file):
    subprocess.run(['curl','-LSsf','--retry','6','--retry-delay','30','--connect-timeout','30',
                    '--speed-limit','1000','--speed-time','120',url,'-o',file],check=True)
def digest(file,method='sha256'):
    with open(file,'rb') as f:return hashlib.file_digest(f,method).hexdigest()
if len(sys.argv)>1:
    from guard import reference, match
    reference()
    match(sys.argv[1], 'evidence/sources.tsv')
    for row in csv.DictReader(open(sys.argv[1]),delimiter='\t'):
        name=row['file']
        if name.endswith('.pdf'):continue
        if not Path(name).exists():fetch(row['URL'],name)
        sha=digest(name)
        if name not in records:
            if not (sha==row['SHA256']): raise ValueError(name)
        if name in records:
            if json.load(open(name))['id'] != records[name]: raise ValueError(name)
            if sha != row['SHA256']: print('Mutable API response changed:',name)
        else:
            if os.stat(name).st_size != int(row['bytes']): raise ValueError(name)
            if name in archives:
                meta,key=archives[name]
                item,=[a for a in json.load(open(meta))['files'] if a['key']==key]
                if (item['links']['self'] != row['URL'] or item['size'] != int(row['bytes'])
                        or item['checksum'] != row['Zenodo_MD5']
                        or 'md5:'+digest(name,'md5') != item['checksum']): raise ValueError(name)
        print(name,sha,flush=True)
else:
    urls={file:'https://zenodo.org/api/records/'+str(v) for file,v in records.items()}
    for name,(m,key) in archives.items():
        rec=json.load(open(m))
        if not (rec['id']==records[m]): raise ValueError('src/sources.py verification failed at original line 27')
        item,=[i for i in rec['files'] if i['key']==key]
        if not (item['size']==os.stat(name).st_size and item['checksum']=='md5:'+digest(name,'md5')): raise ValueError('src/sources.py verification failed at original line 29')
        urls[name]=item['links']['self']
    urls.update(dcc)
    for f in sorted(glob.glob('*.pdf')):urls[f]='https://arxiv.org/pdf/'+f[:-4]
    with open('sources.tsv','w') as f:
        out=csv.writer(f,delimiter='\t',lineterminator='\n')
        out.writerow(['file','bytes','SHA256','Zenodo_MD5','URL'])
        for name,url in urls.items():
            checksum='-'
            if name in archives:
                m,key=archives[name]
                checksum=next(i['checksum'] for i in json.load(open(m))['files'] if i['key']==key)
            out.writerow([name,os.stat(name).st_size,digest(name),checksum,url])
    print("All 4 Zenodo archive sizes and MD5s match the record metadata.")
