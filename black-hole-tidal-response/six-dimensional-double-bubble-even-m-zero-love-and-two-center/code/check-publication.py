"""Compare a Poppler layout extraction to the complete published number inventory."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import csv
import hashlib
from pathlib import Path
import re
import sys

base = Path(__file__).resolve().parent / "results"
text = Path(sys.argv[1]).read_bytes()
expected = (base / "numbers.log").read_text().split("SHA256 ")[-1].strip()
pages = text.decode("utf-8").split("\f")
if not pages[-1].strip():
    pages.pop()
assert len(pages) == 38
seen = []
for number, page in enumerate(pages, 1):
    for line, row in enumerate(page.splitlines(), 1):
        for m in re.finditer(r"[0-9]+(?:\.[0-9]+)*", row):
            seen.append((number, line, m.start()+1, m.group()))
with (base / "numbers.tsv").open() as f:
    reference = []
    for row in csv.DictReader(f, delimiter="\t"):
        assert row["basis"]
        reference.append((*map(int, (row["page"], row["line"], row["column"])), row["token"]))
assert len(reference) == len(seen) == 2772
for i, (found, wanted) in enumerate(zip(seen, reference), 1):
    if found != wanted:
        raise SystemExit(f"Numeric occurrence {i} differs. Found {found}, expected {wanted}")
assert hashlib.sha256(text).hexdigest() == expected, "Other extracted text differs"
print("All 2772 numeric occurrences and the full extraction match")

