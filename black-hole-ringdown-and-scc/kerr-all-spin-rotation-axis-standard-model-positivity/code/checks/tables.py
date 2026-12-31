"""Verify the machine-readable loss comparisons and ordinary upper-spin bounds."""
import csv
import io
import re
import sys
from pathlib import Path
from fractions import Fraction as Q
if not __debug__:
    raise SystemExit("Verification requires assertions")
if sys.argv[1:] not in ([], ["--emit"]):
    raise SystemExit("Use no argument to check or --emit to write tables")

def read(path):
    return Path(path).read_text(encoding="utf-8")

def check(filename, names, records):
    buf = io.StringIO()
    out = csv.writer(buf, lineterminator="\n")
    out.writerow(names.split())
    out.writerows(records)
    file = Path("data", filename)
    if sys.argv[1:]:
        file.write_text(buf.getvalue(), encoding="utf-8")
    assert read(file) == buf.getvalue(), file
    print(filename, len(records), "rows verified")

def signed():
    expected = {}
    for fname, offset, sectors in (("cover", 0, "gpw"), ("weyl", 65, "w")):
        for i, row in enumerate(csv.DictReader(io.StringIO(read(f"data/{fname}.csv")))):
            for sector in sectors:
                for side in ("Plus", "Minus"):
                    key = (offset + i, sector, side)
                    assert key not in expected
                    expected[key] = (fname, i, row["left"], row["right"], int(row[sector+side]))
    assert len(expected) == 470
    blocks = read("logs/enclosures.log").split("DEBITS_OK")
    assert len(blocks) == 3 and "ENCLOSURES_OK" in blocks[-1]
    measured = []
    for part in blocks[:2]:
        found = {}
        pairs = re.findall(r"^(\d+) (0\.5|1\.0|2) (\d+) (\d+) vs (\d+) (\d+)$", part, re.M)
        assert len(pairs) == 235
        for index, spin, a, b, x, y in pairs:
            field = {"2":"g", "1.0":"p", "0.5":"w"}[spin]
            for side, need, cost in (("Plus",a,x), ("Minus",b,y)):
                key = (int(index), field, side)
                assert key not in found
                assert int(need) <= int(cost) == expected[key][-1]
                found[key] = int(need)
        assert found.keys() == expected.keys()
        measured.append(found)
    records = []
    for key, (table, row, left, right, cost) in expected.items():
        a, b = [m[key] for m in measured]
        records.append([table, row, left, right, key[1], key[2], cost, a, b, cost-a, cost-b])
    for column in (-2,-1):
        spare = [row[column] for row in records]
        assert (min(spare), max(spare)) == (0,71031)
    check("signed.csv", "table row left right field azimuth cost independent adverse spareIndependent spareAdverse", records)

def spin(j):
    return Q(2000*j, 10**6 + j*j)

def ordinary():
    cells = []
    for name in ("Extension", "Budget"):
        for line in read(f"lean/{name}.lean").splitlines():
            if "⟨⟨" in line:
                cells.append(list(map(int, re.findall(r"\d+", line))))
    assert len(cells) == 270
    records, exceptions = [], []
    for i, parts in enumerate(cells):
        assert len(parts) == 20
        l,h = parts[:2]
        assert (l,h) == (3730-10*i, 3740-10*i)
        left,right = spin(h),spin(l)
        assert left < right
        if records:
            assert records[-1][2] == left
        losses = sum(parts[3:7])
        assert parts[2]-losses == parts[7] and parts[8]-losses == parts[9]
        g, p, w = parts[9], sum(parts[10:14]), sum(parts[14:18])
        one, three = g-p-w, g-p-3*w
        assert [one,three] == parts[18:]
        uniform = w
        if g-p-5*w < 8435:
            assert l >= 3700 and Q(11,25) <= left < right <= Q(13,25)
            uniform = 80000
            exceptions.append(i)
        records.append([i,left,right,l,h,g,p,w,uniform,one,three,g-p-5*uniform])
    assert exceptions == [0,1,2,3]
    assert records[0][1] == Q(18700,37469) and records[-1][2] == Q(1300,1301)
    assert records[-1][5:8] == [12001,1186,476]
    for j, floor in enumerate([10339,9387,8435],9):
        assert min((r[j],r[0]) for r in records) == (floor,269)
    check("ordinary.csv", "i left right chartLo chartHi gravityFloor photonCost weylCost weylUniform C1 C3 C5", records)

signed()
ordinary()
print("TABLES_OK")
