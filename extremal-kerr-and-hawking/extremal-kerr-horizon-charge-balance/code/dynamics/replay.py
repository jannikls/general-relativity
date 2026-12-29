"""Recompute one or all extended-precision histories into a new directory."""
import argparse
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile

BASE = Path(__file__).resolve().parent
ENV = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1",
           GRPROOF_LOCAL_MAX_THREADS="2", LC_ALL="C")


def execute(args, work, dest=None):
    if dest is None:
        subprocess.run(args, cwd=work, env=ENV, check=True)
    else:
        with dest.open("xb") as stream:
            subprocess.run(args, cwd=work, env=ENV, stdout=stream, check=True)


def main():
    grid = sorted(p.stem for p in (BASE / "data").glob("*-200.csv"))
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="new directory for the output")
    parser.add_argument("--case", choices=["all", "short"] + grid, default="all")
    args = parser.parse_args()
    if platform.system() != "Linux" or platform.machine() != "x86_64":
        parser.error("Use x86-64 Linux for the extended-precision replay.")
    dest = args.directory.resolve()
    dest.mkdir()
    with tempfile.TemporaryDirectory() as temporary:
        work = Path(temporary)
        cpp = ["g++", "-std=c++20", "-ffp-contract=off", str(BASE / "wave.cpp")]
        execute([*cpp, "-O2", "-o", "wave"], work)
        if args.case == "short":
            execute([*cpp, "-O1", "-fsanitize=address,undefined", "-ftrapv",
                     "-fno-sanitize-recover=all", "-fno-omit-frame-pointer", "-no-pie",
                     "-o", "sanitize"], work)
            for name in ("wave", "sanitize"):
                execute(["./" + name, "192", "8", "16", "10"], work, dest / (name + ".jets"))
            release = (dest / "wave.jets").read_bytes()
            if release != (dest / "sanitize.jets").read_bytes():
                raise ArithmeticError("short runs differ")
            if release != (BASE / "data" / "jets-192-8-16-10.txt").read_bytes():
                raise ArithmeticError("short runs agree with one another but differ from the archive")
            print("Short release and instrumented histories match the archive.")
            (work / "jets").write_bytes(release)
            for kind, last_cut in (("wide", 5), ("narrow", 10)):
                out = dest / (kind + "-short.csv")
                execute([sys.executable, "-B", str(BASE / "horizon.py"), "192", "8", "16",
                         str(last_cut), kind], work, out)
                stored = (BASE / "data" / (kind + "-192-8-16-200.csv")).read_bytes()
                if not stored.startswith(out.read_bytes()) or len(out.read_text().splitlines()) != 2 + 8*last_cut:
                    raise ArithmeticError("short " + kind + " reconstruction differs from the archive")
                print(f"{kind.capitalize()} reconstruction agrees through {last_cut} M.")
            return
        for label in grid if args.case == "all" else [args.case]:
            print("Computing", label, flush=True)
            kind, n, k, rate, cut = label.split("-")
            stop = str(int(cut) + 14) if kind == "wide" else cut
            execute(["./wave", n, k, rate, stop], work, work / "jets")
            execute([sys.executable, "-B", str(BASE / "horizon.py"), n, k, rate, cut, kind],
                    work, dest / (label + ".csv"))
            (work / "jets").unlink()


if __name__ == "__main__":
    main()
