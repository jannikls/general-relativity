if not __debug__: raise SystemExit("Refusing optimized Python (-O or -OO). Assertions are required.")
from cover_check import ROOT,load,need,audit
from pathlib import Path
from fractions import Fraction as F
import os
os.chdir(ROOT)
def partition():
    lines = iter(Path("certificate.log").read_bytes().splitlines(keepends=True))
    records = []
    radial = []
    parts = 0
    for i in range(48):
        header = next(lines)
        tag, num, leaves, pieces = header.split()
        need(
            tag == b"L"
            and int(num) == i
            and int(leaves) == len(range(i, 220479, 48))
            and int(pieces) >= int(leaves),
            "native projection",
        )
        parts += int(pieces)
        group = [header]
        for j in range(i, 216, 48):
            s = next(lines)
            arr = s.split()
            need(len(arr) == 11 and arr[0] == b"R" and int(arr[1]) == j, "missing root")
            radial.append(tuple(map(int, arr[1:])))
            group.append(s)
        d, n = next(lines), next(lines)
        need(
            d == f"D {i} 1 gap>0.015\n".encode() and n == f"N {i} 308 error<2e-20\n".encode(),
            "patch or node failure",
        )
        records.append(b"".join(group + [d, n]))
    expected = (
        "stationary 9 residual<1e-59 gradient<2e-41 height=(1.72440400090661477061063485269570695,"
        "1.72440400090661477061063485269570696)e-7\n"
        "surface 14784 retained 196 error < 2e-16 weighted < 2e-13 1e-13 1e-14\n"
        "dc_fixed_b < -3e-7 | exterior 46 interior 6\n"
        "basin 46 dc_fixed_a < -2e-8 hessian < -1e-7 I | unshifted corner dc_fixed_a > 8e-8\n"
    )
    records.append(b"".join(lines))
    need(records[-1] == expected.encode(), "surface gates")
    need(parts == 271673, "native fragment count")
    total = [sum(t[i] for t in radial) for i in range(1, 10)]
    need(total == [2515, 70, 1323, 0, 35, 1329, 175, 474, 0], "ledger")
    print("PASS native 220479 rows,", parts, "closed fragments")
    print("PASS trials, retries, splits, empty, real, current, atlas, contractions, open", total)
    print("PASS 48 Rouché patches, 14784 certified nodes")
    print(expected, end="")
    return records, sorted(radial)


def check_peak(rows):
    x, y, a, u = map(
        F, (ROOT / "max1.seed").read_text().split()
    )
    need(
        F("1.72440400090661477061063485269570695e-7")
        < y
        < F("1.72440400090661477061063485269570696e-7"),
        "height",
    )
    need(
        F(".0795") ** 2 < 1 - a * a < F(".0825") ** 2 and F(".44825") < u < F(".44960"), "interior"
    )
    S = a - 2 * x
    v = [
        x**2,
        (1 - a * a) * (2 * x / S) ** 2,
        (S / (1 - 2 * x)) ** 2,
        ((u * u + y * y) / x**2 - 1) ** 2,
    ]
    base = 1 << 64
    w = [(z.numerator * base * base, z.denominator) for z in v]
    matches = [
        i
        for i, t in enumerate(rows)
        if all(t[2 * k] ** 2 * d < n < t[2 * k + 1] ** 2 * d for k, (n, d) in enumerate(w))
    ]
    need(len(matches) == 1 and rows[matches[0]][0] * 256 // base == 111, "seed containment")
    print("PASS exact seed in bin 111, zero-based row", matches[0])


rows,hulls=load()
check_peak(rows)
audit(rows,hulls,partition()[1])
