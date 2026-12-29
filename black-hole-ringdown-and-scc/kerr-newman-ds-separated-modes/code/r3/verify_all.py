#!/usr/bin/env python3
"""Check scalar chart coverage, rate brackets and coupled continuation."""
import os
import sys
import re
import subprocess
from collections import Counter
from fractions import Fraction as R
from pathlib import Path
sys.dont_write_bytecode = True
root = Path(__file__).resolve().parent
os.chdir(root)
sys.path.insert(0,str(root.parent))
from replay import check, receipt, digest, LIMITS
from identities import check_identities
os.environ.update(LIMITS)
r2 = root.parent / "r2"
orbit = R(".434402153182699721586101833904395390272402825301223377486561")
b = R(63,64)
d = -4-b
nb = (1-b)*(3-b)*(b-d)/4
H = d*d-4*b-3


def inputs():
    # Include the frequency input near the positive orbit, plus the signed angular bounds.
    for stem, args in [('signed', [f'{i} 32' for i in range(32)]),
                       ('scalar', list(map(str,range(44)))),
                       ('scalarwide', list(map(str,[44,45,46,47,*range(44)]))),
                       ('scalarps', list(map(str,range(128)))),
                       ('retro', list(map(str,range(44))))]:
        rows = receipt(r2, stem, args)
        check(all(row[0]==key.split()[0] for row,key in zip(rows,args)), stem)
        if stem=='scalarps':
            check(sum(sum(map(int,row[1::2])) for row in rows) == 524999, "R2 orbit arc count")
    print("PASS R2 circle inputs including scalarps, job keys and individual hashes")


def tree(vals):
    # A full binary tree, leaves encoded by depths in left-to-right order.
    pos, mult = 0, 0
    for v in vals:
        check(0 <= v <= 6, 'leaf depth')
        width = 32 >> min(5,v)
        check(pos%width == 0 and pos+width <= 32, 'dyadic alignment')
        pos += width
        mult += 1+(v==6)
    check(pos == 32, 'missing damping')
    return mult


def loop_checks(name):
    cpp = (root/'cert'/(name+'.cpp')).read_bytes()
    target = {'phase': '84db58b708d55b33c47240ae58fea919adcf4f34a4b7bccaac753964d76571a6',
              'strip': '9859602713a3d484321c6c58862cd9cc0d1305b7535c3187075bf7d27091eeca'}
    check(digest(cpp) == target[name], name + ' exact endpoint comparison')
    jobs = []
    for row in range(5):
        count,n = (1024,4096) if row < 2 else (256,2048)
        for group in range(row*count//8,(row+1)*count//8):
            jobs.append(f"{group} {count} {n}" + (" 5" if name=='strip' else ''))
    rows = receipt(root, name, jobs)
    check(len(rows)==352, "radius batches")
    ends = list(map(R, ['1.0018','1.01129','1.025','1.060','1.115','1.235']))
    edge, counts, arcs = ends[0],Counter(),0
    for job,line in zip(jobs,rows):
        check(line[:3]==job.split()[:3] and len(line)==11, "loop job key")
        group,count,n = map(int,line[:3])
        for i,col in enumerate(line[3:]):
            r,j = divmod(8*group+i,count)
            width = (ends[r+1]-ends[r])/count
            check(ends[r]+j*width == edge, "radius gap")
            edge += width
            if name=='strip':
                val = list(map(int,col.split(',')))
                arcs += n*tree(val)
                counts.update(val)
            else:
                check(int(col) in [n,2*n], "line subdivision")
                arcs += int(col)
                counts[0] += 1
    check(edge == ends[-1], "radius end")
    check((counts,arcs) == (({0:2461,1:648,2:124},11096064) if name=='strip'
                             else ({0:2816},9961472)), name+" totals")
    print(f"PASS {name} 352 pairs, 2816 radius cells, {sum(counts.values())} leaves, {arcs} accepted arcs")


def mult(a):
    return a*a*(H+a*a)


def geometry(x):
    f = (x-b)*(x-1)*(3-x)*(x-d)
    D = 2*x*(H-2*x*x)+3*b+d*(4*b+3)
    n = x*D-4*f
    return n*n/(16*f), x*n/D, n, D*D+2*f*D/x-2*f*(2*H-12*x*x)


def bracket(z, places):
    match = re.fullmatch(r'\[(\d+),(\d+)\]e-'+str(places),z)
    check(match, z)
    u,v = map(int, match.groups())
    check(v == u+1, 'one ulp')
    return R(u,10**places), R(v,10**places)


def orbit_checks():
    line, = receipt(root,'rate',['0'])
    r0,r1 = bracket(line[0],68)
    a0,a1 = bracket(line[1],68)
    slope,_ = bracket(line[2],8)
    check(slope>R('.029') and line[3]=='1024','derivative comparison')
    check(orbit<a0<a1<orbit+R("1e-60"),'spin precision')
    check(R("1.01129")<r0<r1<R("1.013"),'crossing is inside derivative domain')
    check(mult(orbit)<geometry(r1)[0]<geometry(r0)[0]<mult(orbit+R('1e-60')), "root maps to spin")
    # Evaluate sign of G0² - 1/4 at both rational endpoints independently.
    def sign_at(x):
        B,q,n,K = geometry(x)
        l,u = orbit,orbit+R('1e-60')
        for _ in range(120):
            a = (l+u)/2
            if mult(a) < B:
                l = a
            else:
                u = a
        def sign_poly(w):
            return 16*nb**2*(x*x+w+n/(4*(H+w)))**2-(b*b+w)**2*K
        # The positive expression G0 decreases in w with n held fixed.
        if sign_poly(u*u)>0:
            return 1
        check(sign_poly(l*l)<0, "root sign unresolved")
        return -1
    check(sign_at(r0)==1 and sign_at(r1)==-1, "root signs")
    for _ in range(16):
        mid = (r0+r1)/2
        if sign_at(mid)>0:
            r0 = mid
        else:
            r1 = mid
    check(mult(a0)<geometry(r1)[0]<geometry(r0)[0]<mult(a1), "68-place spin from radius")
    print("PASS rate pair and independent exact rational radius and spin brackets at 68 places")


def glue():
    W = R('.189')
    check((orbit+R('1e-60'))**2<W and b*b+W<R('1.16'), 'geometry constants')
    check(geometry(R("1.0018"))[1]>R('.997') and geometry(R("1.235"))[1]<R('.90'), 'shift range')
    check(geometry(R("1.235"))[0]>R('.07')*(H+R('.07')), 'w0')
    check(W/R('.07')*(1+W/H)<R('2.75'), 'angular moment')
    check(1-b*b>R('.03') and 2*(1-b)*(1-d)<R('.19') and 2*H-12<24, 'slope endpoints')
    for a,c in [('.03','.19'),('2','24')]:
        check(R(a)/R('1.16')>R('2.75')*R(c)/(4*H), 'time comparison')
    for lo,hi,du in [('0','.35','.003'),('.35','.38','.001'),('.38','.435','.002')]:
        low,high,delta = map(R,(lo,hi,du))
        check(delta*(1+low**2)**2>R('.003')*(high*R('1.011')+delta*(1+high**2)),'upper q')
    check(nb/((H+W)*(b*b+W))>R('.002'), 'damping')
    check(nb/(H*b*b)+R('1e-8')*R('1.19')<R('.0028'), 'uniform slack')
    check(R('2e-8')*250==R('5e-6')<R('.0001'), 'endpoint phase')
    check(R('.434') < orbit and R('.434')*R('.90')**2/W**2 > 9, 'spin gain')
    check((R('.997')+W)/R('.434') < 3 and R('.90')**2/W > 4, 'N upper, K lower')
    check(9/(R('1.92')*3) > 1 and orbit+R('1e-60') < R('1/2'), 'epsilon cap vs spin')
    check(R('.018')*9 == R('.162') and
          250*R('1e-8')*22 == R('.000055') < R('.0001') < R('.162'), 'joint margin')
    print("PASS spin-dependent clearance and endpoint phase loss")
    print("PASS shift overlap, angular moment, rate comparison and damping clearance")


def reject_mutations():
    for bad in ([1],[1,1,1],[2,1,2],[-1],[7]):
        try:
            tree(bad)
        except ValueError:
            continue
        raise ArithmeticError('accepted invalid tree')
    print("PASS coverage negative controls reject 5 invalid trees")


def main():
    inputs()
    glue()
    orbit_checks()
    check_identities()
    for name in ['phase','strip']:
        loop_checks(name)
    reject_mutations()
    for args in [['axis/verify.py'],['retro/verify.py'],['coupled/verify.py'],['coupled/map.py'],
                 ['coupled/panels.py'],['lean/verify.py','--check-log']]:
        sys.stdout.flush()
        subprocess.run([sys.executable,'-B',*args],check=True)
    print('PASS R3 numerical tables, arithmetic and stored Lean results')


if __name__ == "__main__":
    main()
