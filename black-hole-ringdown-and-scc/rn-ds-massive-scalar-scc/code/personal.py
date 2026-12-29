if not __debug__: raise SystemExit("Refusing optimized Python (-O/-OO)")
"""Refuse to dispatch to any workspace except the authorized one."""
def check():
    import os, asyncio
    if os.environ.get("MODAL_PROFILE")!="personal" or any(os.getenv(k) for k in ["MODAL_TOKEN_ID","MODAL_TOKEN_SECRET","MODAL_SERVER_URL"]):
        raise SystemExit("Require explicit personal profile and no overrides")
    from modal.config import Config,_lookup_workspace,_profile
    assert _profile=="personal"
    c=Config()
    info=asyncio.run(_lookup_workspace(*(c.get(k,profile="personal",use_env=False) for k in ("server_url","token_id","token_secret"))))
    if info.username!="jannik-21093": raise SystemExit("Wrong workspace")
    print("personal",info.username,flush=True)
if __name__=="__main__": check()
