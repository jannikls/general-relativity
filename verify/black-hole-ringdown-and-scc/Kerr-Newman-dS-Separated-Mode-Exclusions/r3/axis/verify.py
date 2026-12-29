"""Check the stored enclosures and the rational inequalities at chart boundaries."""
from fractions import Fraction as R
from pathlib import Path
import re
import sys

sys.dont_write_bytecode = True
root = Path(__file__).resolve().parent
sys.path.insert(0,str(root.parents[1]))
from replay import check, digest, receipt


def verify():
    G, W, S, H, T = map(R, ['.0028', '.19', '.00325', '7/64', '1/12'])
    check(R('.435')**2 < W, 'spin coverage')
    geom = root.parents[1] / 'geometry'
    data = (geom / 'ground-release.txt').read_bytes()
    check(data == (geom / 'ground-sanitize.txt').read_bytes(), 'ground builds')
    head, line = data.decode().splitlines()
    check(head == '128 closed w cells in [0,.19], g=kappa_b/2, real z', 'ground domain')
    vals = re.fullmatch(r'F\(0\) \[(-?\d+),(-?\d+)\]e-12 F\(\.00325\) \[(-?\d+),(-?\d+)\]e-12 '
                        r'F_z\(full mass interval\) \[(-?\d+),(-?\d+)\]e-12', line)
    check(vals, 'ground enclosures')
    l0,u0,l1,u1,lz,uz = map(int,vals.groups())
    check(0 < l0 <= u0 and l1 <= u1 < 0 and 0 < lz <= uz, 'ground signs')
    d = W*(S + G**2 + H**2)
    check(d < R('.004') and R('1.99') + W*(G**2+H**2) < 2-d, 'rank one')
    check(W+480 < 512 and R('1.99') < 480*T*T and T < R(5,46) < H, 'spiral')
    check(R('.96') - R('1.2')/4 == R('.66') and 16 < 2*R('.66')*13, 'large edges')
    check(R('1.44') + R('.48') < R('2.69') == 2*R('1.2') + R('.05') + R('.24'), 'first edge')
    margin = R('3.5') - R('2.69') - 4*T - 26*T*T - 400*G*T - 2*W*(G**2 + T*T)
    check(margin > R('.19') and 2*T*(R('.88')*480 - 26 - 200 - 2*W) > 4 + 400*G, 'circle')
    print(f'PASS ground signs, s* < {S}, angular isolation, spiral interface and circle margin > .19')
    for name in ('circle', 'spiral', 'base'):
        jobs = ([f'{i} 8' for i in range(8)] if name != 'base'
                else [f'{s} {i} 16' for s in range(4) for i in range(16)])
        table = receipt(root, name, jobs)
        if name == 'base':
            check(len(table)==64 and all(line[:-8]==job.split() and len(line)==11 and
                  min(map(int,line[-8:]))>0 for job,line in zip(jobs,table,strict=True)),
                  'all 64 axis rectangles')
            check(sum(sum(map(int,x[3:])) for x in table)==92744, 'total axis cells')
            check(table[47]==['2','15','16']+['1024']*8, 'redundant direct rectangle')
            print('PASS all 64 axis rectangles with 92744 cells including 8 jobs beyond the interface')
            selected = [16*s+i for s in range(4) for i in range(14)]
            table = [table[i] for i in selected]
            jobs = [jobs[i] for i in selected]
            check(H == R(14, 128) and len(table) == 56, 'base endpoint')
        count = 0
        for line, job in zip(table, jobs):
            check(line[:-8] == job.split(), name + ' key')
            for n in map(int, line[-8:]):
                check(n > 0 and (name != 'circle' or n == 2048) and (name != 'spiral' or n >= 1026), name + ' subdivision')
                count += n
        check(count==dict(base=32901, circle=131072, spiral=89791)[name], 'axis cell count')
        print(f'PASS axis {name} with {len(jobs)} release/sanitized jobs and {count} accepted cells')


    core = (root/'cert/base.cpp').read_text().split('int main(')[0]
    check((root/'cert/overlap.cpp').read_text().startswith(core), 'overlap identical recursion')
    extra = receipt(root, 'overlap', [str(i) for i in range(16)])
    covered = set()
    for i, line in enumerate(extra):
        check(line == [str(i)]+['64']*8, 'overlap count')
        for k in range(8):
            covered.add((16+i//2, 240+8*(i%2)+k))
    check(covered == {(w,t) for w in range(16,24) for t in range(240,256)}, 'overlap partition')
    check((R(16,32),R(24,32),R(240,2048),R(256,2048)) == (R(2,4),R(3,4),R(15,128),R(1,8)), 'original panel')
    print('PASS 16 paired overlap jobs, 8192 cells, complete recheck of base job 47 domain')


if __name__ == '__main__':
    verify()
