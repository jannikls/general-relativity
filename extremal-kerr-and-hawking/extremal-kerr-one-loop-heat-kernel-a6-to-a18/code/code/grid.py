"""Deterministic small integer points of the analytically continued Kerr metric."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable optimized Python (-O, -OO, PYTHONOPTIMIZE).")
import sys, random
host,part=sys.argv[1:3]
offset=['alpha','beta','gamma'].index(host)
# Allow r<y. This is rational evaluation away from the polar divisor.
points=[(r,y) for r in range(2,32) for y in range(1,29) if r!=y]
random.Random(12691242).shuffle(points)
grid=[(2,0),(3,1)]+[p for p in points if p!=(3,1)][offset*240:offset*240+222]
assert len(set(grid))==224
for r,y in grid[int(part)::2]:
    print(r,y)
