import sys
if sys.flags.optimize:
    raise SystemExit("REFUSED: optimized Python (-O/-OO)")
sys.dont_write_bytecode=True
import os,asyncio
def check():
    if os.environ.get('MODAL_PROFILE')!='personal' or any(k.startswith('MODAL_TOKEN') for k in os.environ):
        raise SystemExit('require personal profile with no token overrides')
    from modal.config import _lookup_workspace,config,_profile
    if _profile!='personal': raise SystemExit('profile mismatch')
    response=asyncio.run(_lookup_workspace(*(config.get(k,profile='personal') for k in ('server_url','token_id','token_secret'))))
    if response.username!='jannik-21093': raise SystemExit('workspace mismatch')
    print('personal',response.username,flush=True)
if __name__=='__main__': check()
