"""Public Khera-Ma-Yang v3 PDF only. Recover axes from tick marks, without CSV input."""

import csv
import hashlib
import io
import re
import subprocess
import sys
import zlib
from decimal import Decimal as D
from decimal import localcontext
from itertools import accumulate
from pathlib import Path

pdf_sha = "6878ea900f720003f5081e44a6624893c7f6a7b423da71e36734cd37417150e8"


def extract(pdf):
    data = Path(pdf).read_bytes()
    if hashlib.sha256(data).hexdigest() != pdf_sha:
        raise ValueError("wrong PDF version")

    def form(n):
        pos = re.search(rb"(?m)^" + str(n).encode() + rb" 0 obj\b", data).end()
        z = data.index(b"stream", pos) + 6
        return zlib.decompress(data[z:].lstrip(b"\r\n")).decode("latin1")

    def axis(stream, left, values):
        # least squares over the tick strokes spanning exactly 3.5 points
        pat = rf"^{left} ([.0-9]+) m\s+([.0-9]+) ([.0-9]+) l"
        ticks = [
            float(y)
            for y, x, yy in re.findall(pat, stream, re.M)
            if yy == y and abs(float(x) - float(left) - 3.5) < 2e-6
        ]
        if len(ticks) != len(values):
            raise ValueError(ticks)
        a, b = sum(ticks) / len(ticks), sum(values) / len(values)
        c = sum((x - a) * (y - b) for x, y in zip(ticks, values)) / sum((x - a) ** 2 for x in ticks)
        return lambda x: b + c * (x - a)

    main = []
    for num, left, x0, ticks in [
        (579, "59.684375", "61.487272", [0.08, 0.10, 0.12, 0.14, 0.16]),
        (580, "64.965625", "66.659058", [-0.2, -0.1, 0.0, 0.1, 0.2, 0.3]),
    ]:
        s = form(num)
        y = axis(s.split("re W n")[0], left, ticks)
        paths = re.findall(r"^" + x0 + r" [0-9.]+ m\n(?:[.0-9]+ [0-9.]+ l\n){19}\s*S", s, re.M)
        if len(paths) < 2:
            raise ValueError("missing strokes")
        main.append(
            [[y(float(line.split()[1])) for line in path.splitlines()[:20]] for path in paths[:2]]
        )
    supp = []
    for num, left, ticks in [
        (587, "61.970155", [0.105, 0.11, 0.115, 0.12, 0.125, 0.13, 0.135]),
        (588, "65.989902", [-0.08, -0.06, -0.04, -0.02, 0.0]),
    ]:
        s = form(num)
        y = axis(s.split("re W n")[0], left, ticks)
        if (
            not s.index("0.1215686275 0.4666666667 0.7058823529 rg")
            < s.index("/M0 Do")
            < s.index("0 0.5019607843 0 rg")
            < s.index("/M1 Do")
            < s.index("(spherical)")
            < s.index("(spheroidal)")
        ):
            raise ValueError("legend sequence")
        colors = []
        for j in [0, 1]:
            rel = re.findall(r"1 0 0 1 ([-.0-9]+) ([-.0-9]+) cm /M" + str(j) + r" Do", s)
            if len(rel) != 20 or any(abs(float(x) - 16.286124402) > 1e-8 for x, _ in rel[1:]):
                raise ValueError(rel)
            colors.append([y(px) for px in accumulate(float(dy) for _, dy in rel)])
        supp.append(colors)
    txt = subprocess.check_output(
        ["pdftotext", "-layout", "-f", "11", "-l", "11", str(pdf), "-"]
    ).decode()
    fit = [
        line.split("(+, +)")[-1].split()
        for line in txt.splitlines()
        if "(+, +)" in line and "2 2 0 +" in line
    ]
    if len(fit) != 2 or any(len(coeff) != 8 for coeff in fit):
        raise ValueError(fit)
    cross = [
        line.split("(+, −)")[-1].split()
        for line in txt.splitlines()
        if "(+, −)" in line and "2 2 0 +" in line
    ]
    if len(cross) != 2 or any(len(coeff) != 8 for coeff in cross):
        raise ValueError(cross)
    buf = io.StringIO()
    out = csv.writer(buf, lineterminator="\n")
    out.writerow(
        "chi gray_abs gray_arg black_abs black_arg blue_abs blue_arg green_abs green_arg TableII TableIII II_mixed III_mixed".split()
    )
    with localcontext() as c:
        c.prec = 55
        for k in range(20):
            chi = D(k) / 20

            def evalfit(co):
                v = D(0)
                for a in reversed(co):
                    v = v * chi + D(a)
                return str(v)

            out.writerow(
                [str(chi)]
                + [f"{g[l][j][k]:.13f}" for g in (main, supp) for j in (0, 1) for l in (0, 1)]
                + list(map(evalfit, fit + cross))
            )
    return buf.getvalue()


if __name__ == "__main__":
    print(extract(sys.argv[1]), end="")
