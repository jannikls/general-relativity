from pathlib import Path
if not __debug__:
    raise RuntimeError("Enable Python assertions")
T=Path(__file__).resolve().parents[1]
