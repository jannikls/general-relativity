hosts='hetzner2 hetzner3 studio'.split()
suites={'charged':['42 27 60 5','50 34 74 8'],'coarse':['30 18 42 5'],'branch':['200 88'],'maxwell':[''],'drift':[''],'src':[''],'breaker':['']}
import json
from pathlib import Path
root=Path(__file__).resolve().parent
src=root.parent/'law'
def digest(job):return json.loads((root.parent/'versions.json').read_text())['independent'][job]
