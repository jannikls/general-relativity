"""One independent script per mutant, plus line and assertion checks."""
import subprocess,sys,pathlib
for i,(job,old,new,guard) in enumerate([
    ('metric','a=(P*A).diff(z)/2','a=(P*A).diff(z)/3','zero(adjust(C'),
    ('metric','8*x**2*diff(Q,z)/3','7*x**2*diff(Q,z)/3','zero(adjust(C'),
    ('flow','(b-c)).subs(q','(b+c)).subs(q','ok(((1+h*h)'),
    ('flow','(3*z-1)*Z*G0','(3*z+1)*Z*G0','ok(f-num(norm'),
    ('kp','-c*(p-q)*s**4','+c*(p-q)*s**4','ok(W.as_expr()'),
    ('wave','-6*M*F/(r*(n*r+3*M))','+6*M*F/(r*(n*r+3*M))','ok(det-'),
],1):
    src=pathlib.Path('independent/'+job+'.py').read_text()
    assert src.count(old)==1 and old!=new
    dst=pathlib.Path(f'bad{i}.py')
    dst.write_text(src.replace(old,new))
    res=subprocess.run([sys.executable,'-B',str(dst)],capture_output=True,text=True)
    print(job,old,'->',new,'status',res.returncode)
    if res.returncode!=1 or 'AssertionError' not in res.stderr or guard not in res.stderr:
        print(res.stderr[-600:])
        raise RuntimeError('unexpected result')
    print('REJECTED',guard,res.stderr.strip().splitlines()[-1][:160])
print('PASS')
