"""Whitespace interchange. Leave the big signed integers intact for C++."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
import json
records=json.load(open("data/screens.json"))
print(len(records))
for z in records:
    print(z['w'],z['m'],z['b'],z['n'])
    for g in z['graphs']:
        for edges in g:
            print(len(edges),*(x for e in edges for x in e))
    for label in ('fourth','augmented'):
        M=z[label]
        for (soft,h,c,d),row in zip(M['tags'],M['rows']):
            print(d,*h,*(x for pt in soft for s in pt for x in s),*row)
        print(M['det'])
