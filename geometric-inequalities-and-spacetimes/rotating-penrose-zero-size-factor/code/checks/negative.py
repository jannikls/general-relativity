if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O and PYTHONOPTIMIZE.")
"""Remote negative controls. Require AssertionError in the intended check."""
import io, contextlib, traceback, socket
print(socket.gethostname())
def edit(table,row,index,value):
    a=table.splitlines()
    b=a[row].split()
    assert b[index]!=str(value)
    b[index]=str(value)
    a[row]=' '.join(b)
    return '\n'.join(a)+'\n'
def trial(key,program,where,patch=None):
    tab=TABLES.copy()
    if patch:
        name,*params=patch
        tab[name]=edit(tab[name],*params)
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            exec(compile(program,key,'exec'),dict(TABLES=tab))
    except AssertionError as ex:
        lineno=traceback.extract_tb(ex.__traceback__)[-1].lineno
        check=program.splitlines()[lineno-1].strip()
        assert where and where in check, (key,lineno,check)
        print(key,'rejected at',lineno,check,flush=True)
        return
    assert not where,('survived',key)
    print(key,'unchanged passed',flush=True)
trial('profile',PROF,None)
trial('constants',CONS,None)
for label,change,at in [
    ('new coefficient .641',('new',0,1,641000000),'t>0 for t in tail'),
    ('timed demand .623',('timed',0,1,623000000),'sum(vals)'),
    ('new terminal slope 1',('new',2,-1,1000000000),'p[i]**2 <'),
    ('legacy4 negative slope',('legacy4',2,1,-1),'min(p)>=0'),
    ('full duplicate knot',('full',1,1,0),'a<b'),
    ('full shorten tail',('full',1,-1,29999999999),'x[n]==30*U'),
    ('new false cell count',('new',0,3,196),'len(x)==n+1'),
    ('legacy0 nonflat origin',('legacy0',2,0,1),'p[0]==x[0]'),
    ('legacy5 zero tail height',('legacy5',0,2,0),'min(h,c,J)>0'),
    ('timed changed header',('timed',0,0,315999999),'==pair')
]: trial(label,CONS if 'header' in label else PROF,at,change)
for label,prog,old,new,at in [
    ('loss .243',PROF,'245,1000','243,1000','4*loss*s/7'),
    ('chord 1.10',PROF,'107,100','110,100','**2*Q(47,400)'),
    ('last bin .6100',PROF,'6116,6068','6116,6100','sum(vals)'),
    ('linear .623',CONS,'c=r(622,1000)','c=r(623,1000)','assert all(t>'),
    ('share .9504',CONS,'9503,10000','9504,10000','assert s>'),
    ('extra 4e-12',CONS,'r(3,10**12)','r(4,10**12)','**2-r(245'),
    ('half loss 129',CONS,'H<130','H<129','H<129'),
    ('third constant 18',CONS,'<19**3','<18**3','<18**3'),
    ('bootstrap 5400',CONS,'53*A(6000).sqrt()<6000','53*A(5400).sqrt()<5400','1535+53'),
    ('jump sign',CONS,'before<after','before>after','before>after'),
    ('Kerr horizon factor',CONS,'2*m*(m+','3*m*(m+','3*m*(m+')
]:
    assert old in prog
    trial(label,prog.replace(old,new),at)
print('21/21 intended numerical rejections PASS')
