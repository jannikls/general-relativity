if not __debug__: raise SystemExit("Unoptimized Python required")
import os, asyncio
def check():
    if os.environ.get("MODAL_PROFILE")!="personal" or any(os.environ.get(k) for k in ("MODAL_TOKEN_ID","MODAL_TOKEN_SECRET","MODAL_SERVER_URL","MODAL_CONFIG_PATH","MODAL_PROFILE_ENVIRONMENT")):
        raise RuntimeError("require personal profile with no overrides")
    from modal.config import Config, _profile, _lookup_workspace
    if _profile!="personal":
        raise RuntimeError("unexpected profile")
    cfg=Config()
    info=asyncio.run(_lookup_workspace(*(cfg.get(k,profile="personal",use_env=False) for k in ("server_url","token_id","token_secret"))))
    print("Modal",_profile,info.workspace_name,info.username,flush=True)
    if (info.workspace_name or info.username)!="jannik-21093":
        raise RuntimeError("workspace mismatch")
if __name__=="__main__": check()

import hashlib
SPINS = (50, 100, 300, 500, 700, 950, 990, 999)
MODES = ((2,1), (2,2), (3,1), (3,2), (3,3))
def digest(b):
    return hashlib.sha256(b).hexdigest()

def jobs(what):
    if what=="scatter":
        grid=[f"{a} {l} {m}" for a in SPINS for l,m in MODES]
        return ("scatter.cpp",grid+["static"]+
                [f"axis {a} {l}" for a in (1,*SPINS) for l in (2,3)]+
                [f"panel {i}" for i in range(32)]+[f"limit {l} {m}" for l,m in MODES],"scattering.txt")
    if what=="tidal":
        return ("vacuum.cpp",[f"{a} {A} {n} tidal" for a in (300,700,950)
                    for A in (0,150,450) for n in (16,32,64)],"tidal.csv")
    if what=="evolve":
        return ("vacuum.cpp",[f"{a} {A} {n}" for a in (300,700,950)
                    for A in (0,10,50,150,300,450) for n in (16,32,64)],"evolution.csv")
    raise ValueError(what)
