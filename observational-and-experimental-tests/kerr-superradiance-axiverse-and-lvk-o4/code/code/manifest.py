"""Fingerprint downloaded primary papers without redistributing the articles."""
import csv,hashlib,sys
from pathlib import Path
ids='2102.09091 2102.09093 2402.12325 1409.2453 2101.11655 0710.3165 liu 0810.3447 0901.0920 2012.05544 1906.11243 1906.11242 2311.08697 2311.09478 2506.13877 2601.16267 2606.11322 0811.1594 1404.5620 2210.01810 1908.07272 0407299 0908.0013 1808.09309 2609.04998 2004.08342 2111.03606 2508.18082 2507.08219 2509.08054 2111.03634 1904.09242 2007.03222 2009.07206 2406.10337 2412.03655 2507.21788 2607.01317 0705.2880 2201.10941 2103.06812 1411.2263'.split()
def url(i):
    if i=='liu':return 'https://iopscience.iop.org/article/10.1088/2041-8205/719/1/L109/pdf'
    if i=='0407299':i='astro-ph/'+i
    return 'https://arxiv.org/pdf/'+i
if __name__=='__main__':
    w=csv.writer(sys.stdout);w.writerow(['key','url','bytes','sha256','accessed_UTC'])
    for i in ids:
        b=Path('work',i+'.pdf').read_bytes()
        assert b.startswith(b'%PDF')
        w.writerow([i,url(i),len(b),hashlib.sha256(b).hexdigest(),'2026-12-30'])
