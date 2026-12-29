"""Reproducible, three-pass pdfLaTeX build with a private TeX Live font tree."""
from contextlib import contextmanager
from hashlib import sha256
from pathlib import Path
import os, re, subprocess, tarfile, tempfile

ROOT = Path(__file__).resolve().parent
NAME = 'Kerr-dS-Real-EP3-SCC'
FONTS = {
    'palatino': 'a5950b7ce364231aace8830cdedbe6ab511bfe663a2f1ba0bd270e618463b6f1',
    'mathpazo': 'b42822082e609bc2c707bb2657ff5bf6f491718ab391d2c884f7dfed0d51ec15',
}

@contextmanager
def tex_environment():
    env = os.environ.copy()
    for key in ('TEXINPUTS','TEXMFOUTPUT','BIBINPUTS','TEXMFDBS','TEXMFCNF','TEXMFCONFIG','TEXMFVAR'):
        env.pop(key, None)
    with tempfile.TemporaryDirectory(dir=ROOT) as folder:
        for name, digest in FONTS.items():
            package = ROOT/'tools'/'texlive'/(name+'.tar.xz')
            if sha256(package.read_bytes()).hexdigest() != digest:
                raise RuntimeError('Unexpected font package: '+name)
            with tarfile.open(package) as archive:
                archive.extractall(folder, filter='data')
        env.update(TEXMFHOME=folder, TEXMFVAR=folder, TMPDIR=folder, SOURCE_DATE_EPOCH='1798416000',
                   FORCE_SOURCE_DATE='1', TZ='UTC')
        yield env

def check_log(log):
    problems = re.findall(r'^.*(?:Warning[ :]|Underfull|Overfull|^!|undefined references|undefined citations|Missing character|Error:|multiply defined).*$',
                          log, flags=re.M|re.I)
    if problems:
        raise RuntimeError('\n'.join(problems))
    if 'Output written on' not in log:
        raise RuntimeError('No completed build')

def typeset(root, source, env, job=None, passes=1):
    job = job or Path(source).stem
    args = ['pdflatex','-no-shell-escape','-halt-on-error','-interaction=nonstopmode',
            '-file-line-error','-jobname='+job,source]
    for _ in range(passes):
        p = subprocess.run(args, cwd=root, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if p.returncode:
            raise RuntimeError(p.stdout.decode(errors='replace')[-2400:])
    check_log((root/(job+'.log')).read_text())
    return root/(job+'.pdf')

def build(root):
    with tex_environment() as env:
        return typeset(root, 'manuscript.tex', env, NAME, 3)

if __name__ == '__main__':
    print(build(ROOT))
    print('PASS three pdfLaTeX runs, no final log diagnostics')
