if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O and PYTHONOPTIMIZE.")
import subprocess, sys
from pathlib import Path
subprocess.run([sys.executable, "-B", "replay.py", "lean"],cwd=Path(__file__).resolve().parents[1],check=True)
