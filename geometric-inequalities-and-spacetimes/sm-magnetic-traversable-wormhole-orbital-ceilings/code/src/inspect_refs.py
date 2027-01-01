import concurrent.futures as cf, requests, subprocess, re,hashlib
targets={'1807.04726':'rotation|centrifugal|weak scale|qubits|anec|achronal|54 |radiation|shorter than','2004.06084':'higgs|suppression|Schwinger|pair creation|radius of the','2008.06618':'qubits|bits |signals|achronal','2611.35086':'9Q|magnetic black|standard model|wormhole','2206.14008':'critical|crossover','2601.14573':'crossover|critical','2511.22671':'threshold|binding energy','2610.09847':'vacuum polarization|strong field|Euler.Heisenberg|rotation','2606.12528':'transmission|standard model','2511.21017':'higher.derivative|Maldacena','2512.22928':'area|Maldacena','2603.26051':'MMP|capacity|Jafferis'}
def check(a):
 u='https://arxiv.org/pdf/'+a
 r=requests.get(u,timeout=60);r.raise_for_status()
 s=subprocess.check_output(['pdftotext','-layout','-','-'],input=r.content).decode()
 k=[str(i)+' '+l.strip() for i,l in enumerate(s.splitlines()) if re.search(targets[a],l,re.I)]
 return a,hashlib.sha256(r.content).hexdigest(),k
with cf.ThreadPoolExecutor(3) as pool:
 for job in [pool.submit(check,a) for a in targets]:
  try:
   a,sh,k=job.result()
   print(a,sh,len(k))
   print('\n'.join(k[:(35 if a in ('1807.04726','2004.06084') else 10)]))
  except Exception as e: print(e)
