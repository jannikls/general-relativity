"""Small bounded pool, one case per task. Keep output serial and preserve exceptions."""
import concurrent.futures, subprocess, sys
def job(k):
    return subprocess.check_output([sys.executable,'-B','-u','finite.py',str(k)],text=True)
if __name__=='__main__':
    order=[2,10,26,30,31,11,24,28,29,32,33,27]+[k for k in range(28) if k not in (2,10,26,11,24,27)]
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        for record in pool.map(job,order):
            print(record,end='',flush=True)
