"""Verify the data inventory, angular calculations and saved pulse histories."""
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

base = Path(__file__).resolve().parent

def main():
    files = sorted(base.rglob("*"))
    if any(f.is_symlink() for f in files):
        raise ValueError("Unexpected symbolic link")
    names = [f.relative_to(base).as_posix() for f in files if f.is_file() and f != base / "SHA256SUMS"]
    manifest = "".join(sha256((base / name).read_bytes()).hexdigest() + "  " + name + "\n"
                       for name in sorted(names)).encode()
    if manifest != (base / "SHA256SUMS").read_bytes():
        raise ValueError("File inventory or content differs from SHA256SUMS")
    print(f"Checked {len(names)} file digests.", flush=True)
    for folder in ("angular", "dynamics"):
        subprocess.run([sys.executable, "-B", "-I", "verify.py"], cwd=base / folder, check=True)
    print("All offline comparisons passed.")

if __name__ == "__main__":
    main()
