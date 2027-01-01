# Optional work sharing by multiple invocations of boxes, in one fresh run directory.
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sys,os,runpy
_,k,r,bits=sys.argv
if bits=='512':
    try: os.mkdir('job_'+k+'_'+r.replace('/','_'))
    except FileExistsError: sys.exit(0)
runpy.run_path('scripts/chain.py',run_name='__main__')
