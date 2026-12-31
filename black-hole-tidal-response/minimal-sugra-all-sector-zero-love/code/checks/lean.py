if not __debug__:
    raise SystemExit("Disable Python optimization for these checks.")
import re,sys
from pathlib import Path
def require(cond,where):
    if not cond: raise RuntimeError(where)
good=['Radial1','Radial2','Radial3','Radial4','Cap','Sources','Minors','Physics','Breaker','Full']
allnames=set()
negative={}
for n in good:
    src=Path(n+'.lean').read_text()
    if sys.argv[1]=='make':
        if n in ('Physics','Minors','Full'):continue
        txt=src.split('#print')[0]
        if n.startswith('Radial'):
            # Change leading kinetic coefficient in each row or the L coupling.
            for a,b in [('- w2*','+ w2*'),('- z2*','+ z2*'),('L*(3*b*s*w0','L*(5*b*s*w0'),('4*v1) =','5*v1) =')]:
                require(txt.count(a)==1,(n,a))
                txt=txt.replace(a,b)
        elif n=='Breaker':
            txt=txt.split('theorem broken_')[0].replace(' = 0 := by ring',' = b*s := by ring')
        else:
            txt=txt.replace(' := by',' + b*s*L*r := by')
        Path('Attack'+n+'.lean').write_text(txt.replace('theorem ','theorem attack_')+'end Audit\n')
        continue
    log=Path(n+'.log').read_text()
    require(log.endswith(n+' status 0\n') and not re.search(r'\b(sorryAx|sorry|admit|axiom|unsafe|error)\b',src+log),n)
    names=re.findall(r'^theorem (\w+)',src,re.M)
    reports=re.findall(r"^'Audit\.(\w+)' depends on axioms: \[([^\]]*)\]$",log,re.M)
    require(sorted(names)==sorted(x for x,y in reports),n)
    for name,deps in reports:
        require(set(deps.split(', '))<={'Classical.choice','Quot.sound','propext'} and name not in allnames,name)
        allnames.add(name)
        print(n,name,deps)
if sys.argv[1]=='make':sys.exit()
require(len(allnames)==99,'total')
for prefix,expected in [('Bad',24),('Attack',62)]:
    total=0
    for p in sorted(Path().glob(prefix+'*.lean')):
        log=p.with_suffix('.log').read_text()
        require(log.endswith(p.stem+' status 1\n'),p)
        decl={i:l.split()[1] for i,l in enumerate(p.read_text().splitlines(),1) if l.startswith('theorem ')}
        rejected=[]
        for line in log.splitlines():
            if 'error:' not in line:continue
            f,num,col,_,msg=line.split(':',4)
            require(msg.strip().startswith(('ring failed','unsolved goals')),(p,line))
            rejected.append(max(i for i in decl if i<=int(num)))
        require(sorted(rejected)==sorted(decl),p)
        print(p,'proof failures',len(rejected),*decl.values())
        total+=len(rejected)
    require(total==expected,(prefix,total))
print('PASS 99 reports, 24 archived mutations and 62 independent mutations')
