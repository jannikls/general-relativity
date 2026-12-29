"""Re-run special export cases. Zero has no phase. Use higher depth at .995."""
from pathlib import Path
import sys
src=Path('run.py').read_text().replace("deep=spin=='0.999'", "deep=spin!='0'").replace('locate(spin,106)','locate(spin,114)')
src=src.replace('def data(z):return','def data(z):\n    if z.contains(0): return [enc(t) for t in (z.real,z.imag,abs(z))]+[None]\n    return')
sys.argv.extend(["release","sanitize"])
exec(src)
