#!/usr/bin/env python3
"""Regenerate the three vector figures and their label ledger.

Python 3.12+, pdfLaTeX, and the local Palatino assets suffice for the
default build. --check compares bytes without writing any files.
--live repeats the compression experiment in a temporary directory.
It needs C++20 with FLINT/Arb, MPFR and GMP. Set CXX and FLINT_PREFIX
when they are installed outside the standard search paths.
"""
import argparse
from decimal import Decimal as D, getcontext
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
import tempfile

ROOT = Path(__file__).resolve().parent
DATA = (ROOT / 'code') if (ROOT / 'code').is_dir() else ROOT
FIGS = ROOT / 'figures'
getcontext().prec = 85
PALETTE = dict(navy='14305C', red='8C2D19', slate='465264', grid='D6DCE5',
               light='E8EBF0', white='FFFFFF')
DEGREES = range(5, 91, 5)


def require(cond, detail):
    if not cond:
        raise ValueError(detail)


def interval(value):
    """Expand a pair of enclosing integers times a common power of ten."""
    m = re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-(\d+)', value)
    require(m, value)
    unit = D(1).scaleb(-int(m[3]))
    lo, hi = D(m[1]) * unit, D(m[2]) * unit
    require(lo <= hi, value)
    return lo, hi


def records(name):
    for line in (DATA / name).read_text().splitlines():
        yield line.split()


def named(name, key):
    match, = [interval(row[1]) for row in records(name) if row[0] == key]
    return match


def rounded(box, digits):
    values = {f'{x:.{digits}f}' for x in box}
    require(len(values) == 1, (box, digits))
    return values.pop()


def digest(b):
    return hashlib.sha256(b).hexdigest()


def tex_env(work):
    home = work / 'texmf'
    home.mkdir()
    packs = {
        'mathpazo': 'b42822082e609bc2c707bb2657ff5bf6f491718ab391d2c884f7dfed0d51ec15',
        'palatino': 'a5950b7ce364231aace8830cdedbe6ab511bfe663a2f1ba0bd270e618463b6f1',
    }
    if not (ROOT/'tools'/'texlive').is_dir():
        packs = {}  # Use system TeX Live in the public archive.
    for name, sha in packs.items():
        path = ROOT / 'tools' / 'texlive' / (name + '.tar.xz')
        require(digest(path.read_bytes()) == sha, path)
        with tarfile.open(path) as f:
            f.extractall(home, filter='data')
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(('TEX', 'BIB', 'TFM', 'VFFONTS', 'T1FONTS', 'PDFTEX'))}
    env.update(TEXMFHOME=str(home), TZ='UTC', SOURCE_DATE_EPOCH='1798416000',
               FORCE_SOURCE_DATE='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    return env


def experiment(work):
    """Vary only the Chebyshev cutoff, retaining all original tail checks.

    Each call recomputes the compressed polynomials, moments, arithmetic
    balls and truncation allowances. The forward and adjoint prefixes are
    computed once. The replacement uses a single worker, with the original
    order of summation. No certificate source is modified.
    """
    src = (DATA / 'kg_breather_cert.cpp').read_text()
    for old, new in [('A triangle(){', 'A triangle(int degree){'),
                     ('int D=m==3?90:145,J=N-1;', 'int D=degree,J=N-1;'),
                     ('P+1,6,', 'P+1,1,')]:
        require(src.count(old) == 1, old)
        src = src.replace(old, new)
    src = src[:src.index('        A num=i.triangle();')] + """
        for(int degree=5;degree<=90;degree+=5){
            A val=i.triangle(degree)/i.k;
            std::cout << degree << " " << val.canonical(40) << std::endl;
        }
    }
}
int main(){run("cubic"); flint_cleanup_master();}
"""
    cpp, program = work / 'compression.cpp', work / 'compression'
    cpp.write_text(src)
    prefix = os.getenv('FLINT_PREFIX', '/opt/homebrew')
    cxx = os.getenv('CXX', shutil.which('clang++') or 'g++')
    subprocess.run([cxx, '-std=c++20', '-pthread', '-O2', '-I' + str(DATA / 'include'),
                    '-isystem', prefix + '/include', '-L' + prefix + '/lib',
                    str(cpp), '-lflint', '-lmpfr', '-lgmp', '-o', str(program)],
                   check=True, cwd=work, env=dict(os.environ,
                   CLANG_MODULE_CACHE_PATH=str(work / 'cache')))
    return subprocess.check_output([program], cwd=work).replace(b' ', b'\t')


def rgb(key):
    return ' '.join(f'{v/255:.6f}' for v in bytes.fromhex(PALETTE[key]))


def pt(x, y):
    return f'{x:.4f} {y:.4f}'


class Plate:
    """Direct PDF paths in big points and typeset, selectable Palatino labels."""
    def __init__(self, height):
        self.height = height
        self.paths = ['q 1 J 1 j']
        self.labels = []

    def line(self, points, color='slate', width=0.6, dash=''):
        (x, y), *rest = points
        cmd = f'{rgb(color)} RG {width} w [{dash}] 0 d {pt(x,y)} m'
        cmd += ''.join(' ' + pt(a, b) + ' l' for a, b in rest)
        self.paths.append(cmd + ' S')

    def mark(self, x, y, color, size=1.6, hollow=False):
        a = size
        b = a * 0.55228475
        self.paths.append(
            f"{rgb('white' if hollow else color)} rg {rgb(color)} RG {0.5*a:.4f} w [] 0 d "
            f"{pt(x+a,y)} m {pt(x+a,y+b)} {pt(x+b,y+a)} {pt(x,y+a)} c "
            f"{pt(x-b,y+a)} {pt(x-a,y+b)} {pt(x-a,y)} c "
            f"{pt(x-a,y-b)} {pt(x-b,y-a)} {pt(x,y-a)} c "
            f"{pt(x+b,y-a)} {pt(x+a,y-b)} {pt(x+a,y)} c h "
            + ('B' if hollow else 'f'))

    def text(self, x, y, value, source='descriptive label', color='slate',
             anchor='', rotated=False):
        numbers = re.findall(r'\d+(?:\.\d+)?', value)
        require(not numbers or source != 'descriptive label', value)
        self.labels.append(dict(x=round(x, 4), y=round(y, 4), tex=value,
                                numbers=numbers, source=source,
                                color=color, anchor=anchor, rotated=rotated))

    def ygrid(self, left, right, y, value, emphasis=None):
        self.line([(left, y), (right, y)], emphasis or 'grid',
                  0.72 if emphasis else 0.52, '2 2' if emphasis else '')
        self.text(left-5, y, f'${value}$', 'ordinate tick', anchor='r')

    def tick(self, x, y, value, top=False):
        s = 1 if top else -1
        self.line([(x, y), (x, y + s*2.7)])
        self.text(x, y + 10*s, f'${value}$', 'abscissa tick')

    def tex(self):
        src = [r"""\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,graphicx,xcolor}
\usepackage[paperwidth=460bp,paperheight=HEIGHTbp,margin=0bp]{geometry}
\pagestyle{empty}
\pdfinfoomitdate=1
\pdftrailerid{}
\pdfsuppressptexinfo=15""".replace('HEIGHT', str(self.height))]
        src += [r'\definecolor{%s}{HTML}{%s}' % row for row in PALETTE.items()]
        src += [r'\begin{document}\setlength{\unitlength}{1bp}\small',
                r'\noindent\begin{picture}(459,%d)' % (self.height-1),
                r'\put(0,0){\pdfliteral page{', *self.paths, 'Q}}']
        for d in self.labels:
            lab = r'\color{%s}%s' % (d['color'], d['tex'])
            if d['rotated']:
                lab = r'\rotatebox[origin=c]{90}{%s}' % lab
            src.append(r'\put(%.4f,%.4f){\makebox(0,0)[%s]{%s}}' %
                       (d['x'], d['y']-1, d['anchor'], lab))
        return '\n'.join(src + [r'\end{picture}\par\end{document}'])

    def pdf(self, work, env, name):
        (work / (name+'.tex')).write_text(self.tex())
        build = subprocess.run(['pdflatex', '-interaction=nonstopmode',
                                '-halt-on-error', '-no-shell-escape', name+'.tex'],
                               cwd=work, env=env, capture_output=True)
        require(not build.returncode, build.stdout.decode(errors='replace')[-2400:])
        log = (work / (name+'.log')).read_text(errors='replace')
        bad = re.findall(r'^.*(?:warning|overfull|underfull|missing character|^!).*$',
                         log, re.I | re.M)
        require(not bad, bad)
        return (work / (name+'.pdf')).read_bytes()


def shooting():
    leaves = []
    for tag, idx, path, l, r, t, u in records('leaves.tsv'):
        require(tag == 'leaf' and re.fullmatch('1[01]*', path), idx)
        x, y = interval(l)[0], interval(r)[1]
        radius, energy = interval(t)[1], interval(u)[1]
        require(x < y and energy < D('-1e-18') and 0 < radius < 48, idx)
        leaves.append((x, y, (x+y)/2, float(radius), math.log10(-float(energy))))
    leaves.sort()
    gaps = [(a[1], b[0]) for a, b in zip(leaves, leaves[1:]) if b[0] > a[1]]
    require(len(leaves) == 2128 and len(gaps) == 2, gaps)
    bmin, bmax = leaves[0][0], leaves[-1][1]
    require(bmin == 1 and D('29.05') <= bmax <= D('29.05')+D('1e-38'), 'sweep')
    centers = [(a+b)/2 for a, b in gaps]
    for j, (l, r) in enumerate(gaps):
        require(abs(r-l-D('2e-14')) < D('1e-36'), j)
        q = named('bounds.txt', f'Q{j}')
        require(all(abs(v-centers[j]) < D('1e-36') for v in q), j)
    g = Plate(261)
    a, b, bottom, top = 36, 445, 149, 231
    X = lambda v: a+(b-a)*float((v-bmin)/(bmax-bmin))
    Y = lambda t: bottom+(top-bottom)*t/24
    g.text(a, 250, r'\textbf{(a) Exclusion radius by central value} $b$',
           color='navy', anchor='l')
    g.text(b, 250, f'{len(leaves):,} terminal intervals', 'leaves.tsv row count', anchor='r')
    g.text(8, (top+bottom)/2, r'Radius $x$', rotated=True)
    for t in (0, 6, 12, 18, 24):
        g.ygrid(a, b, Y(t), t)
    for v in (1, 5, 9, 13, 17, 21, 25, D('29.05')):
        g.tick(X(v), bottom, v)
    curve = []
    for l, r, mid, t, u in leaves:
        curve.extend([(X(l), Y(t)), (X(r), Y(t))])
        if r in [edge for edge, _ in gaps] or r == bmax:
            g.line(curve, 'navy', 0.96)
            curve = []
    require(not curve, 'sweep end')
    for j, center in enumerate(centers):
        u = X(center)
        peak = max(t for _, _, m, t, _ in leaves if abs(m-center) < 1)
        g.mark(u, Y(peak), 'red', 2.2)
        g.line([(u+4, Y(peak)), (u+10, Y(peak)-4), (u+16, Y(peak)-4)], 'red', .8)
        g.text(u+20, Y(peak)-4, r'$c_%d\simeq %s$' % (j, f'{center:.7f}'),
               f'leaves.tsv gap midpoint {j}, checked against bounds.txt Q{j}',
               color='red', anchor='l')
    g.text(8, 68, r'$\log_{10}(-E^+)$', 'decimal logarithm', rotated=True)
    for j, offset in enumerate((36, 269)):
        c = centers[j]
        X = lambda v: offset+176*(v+14)/14
        Y = lambda v: 32+(v+18)*74/18
        for t in (-18, -12, -6, 0):
            g.ygrid(offset, offset+176, Y(t), t, 'slate' if t == -18 else None)
        for t in (-14, -10, -6, -2, 0):
            g.tick(X(t), 32, t)
        g.text(offset+88, 7, r'$\log_{10}|b-c_%d|$' % j,
               f'decimal logarithm, seed index {j}')
        g.text(offset, 120, r'\textbf{%s}' %
               ('(b) Ground state' if j == 0 else '(c) First nodal state'),
               color='navy', anchor='l')
        for s, col in [(1, 'red'), (-1, 'navy')]:
            for _, _, m, _, value in leaves:
                if 0 < s*(m-c) <= 1:
                    g.mark(X(math.log10(float(abs(m-c)))), Y(value),
                           col, 0.59 if s < 0 else 0.91, s > 0)
            pos = offset+10+43*(s+1)/2
            g.mark(pos, 94, col, 1.65, s > 0)
            g.text(pos+5, 94, r'$b%sc_%d$' % ('<' if s < 0 else '>', j),
                   f'seed index {j}', color=col, anchor='l')
    return g


def strip():
    branches = [[], []]
    scale = D(2)/D(3).sqrt()
    edge = D(1)/65536
    heights = [named('bounds.txt', f'P{j}') for j in (0, 1)]
    for tag, j, i, x, dx, steps, y, ratio, v, w in records('columns.tsv'):
        j, i = int(j), int(i)
        center, width = interval(x)[0], interval(dx)[0]
        limit = heights[j][1] - (edge if center < edge else 0)
        require(tag == 'column' and interval(y)[0] > limit and
                0 < interval(ratio)[1] < D('0.95'), i)
        q, dq = interval(v)[1], interval(w)[1]
        require(0 < q < 10**7 and 0 < dq < 10**14, i)
        branches[j].append((i, center, width, math.log10(float(scale*q)),
                            math.log10(float(scale*dq))))
    g = Plate(207)
    bottom, top, width = 46, 156, 179
    g.text(9, (bottom+top)/2, r'$\log_{10}$ of upper bound',
           'decimal logarithm', rotated=True)
    for j, offset in enumerate((34, 266)):
        arr = sorted(branches[j])
        require([r[0] for r in arr] == list(range(865)), j)
        require(all(r[1]+r[2] == s[1] for r,s in zip(arr,arr[1:])), j)
        X = lambda i: offset+width*i/864
        Y = lambda v: bottom+(top-bottom)*(v+3)/15
        g.text(offset, 196, r'\textbf{%s}' %
               ('(a) Ground state' if j == 0 else '(b) First nodal state'),
               color='navy', anchor='l')
        g.text(offset+width, 196, r'$P_%d\simeq %s$' % (j, rounded(heights[j], 6)),
               f'branch {j}, bounds.txt P{j}', anchor='r')
        for t in range(-3, 13, 3):
            g.ygrid(offset, offset+width, Y(t), t)
        for i, exponent in ((0, None),(160,-12),(320,-7),(480,-2),(640,1),(864,4)):
            v = arr[i][1]
            require(v == (0 if exponent is None else D(2)**exponent), (j, i))
            lab = r'2^{%d}' % exponent if exponent is not None and exponent < 0 else str(int(v))
            g.tick(X(i), bottom, i)
            g.tick(X(i), top, lab, True)
            if i not in (0, 864):
                g.line([(X(i), bottom), (X(i), top)], 'light', .55)
        g.text(offset+width/2, 180, r'Column center $\mathop{\rm Re}x$')
        g.text(offset+width/2, 21, r'Column index $i$')
        for k, color, dash in [(4, 'red', '3 1.5'), (3, 'navy', '')]:
            g.line([(X(row[0]), Y(row[k])) for row in arr], color, 1.16, dash)
    for pos, color, dash, label in [(125, 'navy', '', r'$|S_j|$'),
                                    (235, 'red', '3 1.5', r"$|S'_j|$")]:
        g.line([(pos, 7), (pos+18, 7)], color, 1.3, dash)
        g.text(pos+24, 7, 'Bound for '+label, color=color, anchor='l')
    return g


def jump(cache):
    intervals = [(int(t), interval(b)) for t, b in
                 (row.split() for row in cache.decode('ascii').splitlines())]
    require([d for d, _ in intervals] == list(DEGREES), 'compression sequence')
    k3 = named('jump.txt', 'K=2Res')
    nu = named('jump.txt', 'half_jump_abs')
    require(k3[1]-k3[0] == D('1e-31') and D('0.9') < nu[0] < nu[1] < 1,
            'final jump')
    lo, hi = intervals[-1][1]
    require(k3[0] <= lo < hi <= k3[1], 'compression vs. final jump')
    curve = []
    g = Plate(188)
    left, right, y0, y1 = 36, 212, 34, 139
    g.text(left, 177, r'\textbf{(a) Enclosure of $K_3$}',
           'odd mode index', color='navy', anchor='l')
    g.text((right+left)/2, 158, r'$K_3\simeq %s$' % rounded(k3, 16),
           'mode index, jump.txt K=2Res')
    g.text(8, (y0+y1)/2, r'$\log_{10}$ of interval width',
           'decimal logarithm', rotated=True)
    X = lambda d: left + (d-5)*(right-left)/85
    Y = lambda t: y1 + t*(y1-y0)/40
    for v in range(-40, 1, 10):
        g.ygrid(left, right, Y(v), v)
    for v in (5, 20, 40, 60, 75, 90):
        g.tick(X(v), y0, v)
    for degree, (a, b) in intervals:
        require(a <= lo < hi <= b, f'compression degree {degree}')
        ordinate = math.log10(float(b-a))
        require(-40 < ordinate < 0, 'compression plot scale')
        curve.append((X(degree), Y(ordinate)))
    g.line(curve, 'navy', 1.05)
    for x, y in curve:
        g.mark(x, y, 'navy', 1.78, True)
    g.text((left+right)/2, 8, 'Chebyshev degree')
    left, right = 271, 447
    g.text(left, 177, r'\textbf{(b) Exponential lower bound}',
           color='navy', anchor='l')
    g.text((left+right)/2, 158, r'$\nu=\pi K_3/2\simeq %s$' % rounded(nu, 10),
           'third mode, half-jump normalization and jump.txt half_jump_abs')
    g.text(242, (y0+y1)/2, r'$\varepsilon_0\log(\varepsilon L_j/(\nu P_j))$',
           'detuning threshold subscript', rotated=True)
    X = lambda v: left + (v-1)*(right-left)/4
    Y = lambda t: y1 + t*(y1-y0)/10
    for t in range(-10, 1, 2):
        g.ygrid(left, right, Y(t), t)
    for v in range(1, 6):
        g.tick(X(v), y0, v)
    for j in (0, 1):
        p = named('bounds.txt', f'P{j}')
        slope = -float(D(8).sqrt() * sum(p)/2)
        color = 'red' if j else 'navy'
        g.line([(X(1), Y(slope)), (X(5), Y(5*slope))], color,
               1.25, '4 2' if j else '')
        for v in (1, 5):
            g.mark(X(v), Y(slope*v), color, 1.92, bool(j))
        g.text(X(4.1 if j else 4.62), Y(-3.12 if j else -6.68), f'$j={j}$',
               f'branch {j}, bounds.txt P{j}', color=color)
    g.text((left+right)/2, 8, r'$\varepsilon_0/\varepsilon$',
           'detuning threshold subscript')
    return g


def build(work, live=False):
    env = tex_env(work)
    cache = experiment(work) if live else (FIGS / 'convergence.tsv').read_bytes()
    result = {'convergence.tsv': cache}
    source = {'shooting': ['bounds.txt', 'leaves.tsv'],
              'strip': ['bounds.txt', 'columns.tsv'],
              'jump': ['bounds.txt', 'jump.txt', 'kg_breather_cert.cpp',
                       'include/grproof/arb_core.hpp']}
    ledger = {}
    for key, make in [('shooting', shooting), ('strip', strip), ('jump', lambda:jump(cache))]:
        plate = make()
        pdf = plate.pdf(work, env, key)
        sources = {f'code/{name}': digest((DATA/name).read_bytes()) for name in source[key]}
        if key == 'jump':
            sources['figures/convergence.tsv'] = digest(cache)
        result[key+'.pdf'] = pdf
        ledger[key] = dict(sha256=digest(pdf), sources=sources,
                           units='bp, origin lower left', labels=plate.labels)
    result['labels.json'] = (json.dumps(ledger, indent=2)+'\n').encode()
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='verify bytes without writes')
    parser.add_argument('--live', action='store_true', help='repeat interval calculation')
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as d:
        files = build(Path(d), args.live)
    if not args.check:
        FIGS.mkdir(exist_ok=True)
    for name, blob in files.items():
        dest = FIGS / name
        if args.check:
            require(dest.read_bytes() == blob, f'rebuild differs for {name}')
        else:
            dest.write_bytes(blob)
        print(digest(blob), name)
