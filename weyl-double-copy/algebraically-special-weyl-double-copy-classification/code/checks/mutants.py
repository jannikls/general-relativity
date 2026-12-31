"""Run one-edit variants in fresh Python processes. Require the targeted failed identity."""
import sys, subprocess, pathlib
cases=[
 ('spin','z-=(gamma','z+=(gamma','slots 2 0 0'),
 ('spin','2*f**2/(3*X)','2*f**2/(4*X)','D normalization'),
 ('spin','f*g/V','f*g/(2*V)','N normalization'),
 ('spin','-gamma[i]*beta[j]+gamma[j]*beta[i]','+gamma[i]*beta[j]-gamma[j]*beta[i]','III forced curl'),
 ('optics','q*(q+r)*Uc/2','q*(q+r)*Uc/3','Tr'),
 ('optics','h*l/3-2*v*a','h*l/3-3*v*a','coefficient Ds'),
 ('optics','D[h]-3*deriv','D[h]-4*deriv','split'),
 ('optics','X*b0/4','X*b0/3','B p log multiplier'),
 ('optics','(2*mu-U*r*r)','(2*mu+U*r*r)','leading power 0 2'),
 ('nonexp','-3*X*Z/2]','-3*X*Z/4]','Bianchi pZ'),
 ('nonexp','-3*X/(2*t*u),{**e0','-2*X/(2*t*u),{**e0','A angular commutator'),
 ('nonexp','-Z*Z*f/4','-Z*Z*f/5','B pf'),
 ('nonexp','2*m1*c+','3*m1*c+','B radial'),
 ('nonexp','exi=comm(e,E,(6,0)','exi=comm(e,E,(5,0)','exi'),
 ('nonexp','Emu=de(2*A-xi)','Emu=de(3*A-xi)','E(t mu)'),
 ('nonexp','e,E,(-1,1),xi','e,E,(-2,1),xi','real commutator zero'),
 ('controls','pu-bc(p,E,2,0,aa,gA)-r*u','pu-bc(p,E,2,0,aa,gA)','E(pa-ra)')]
for k,old,new,name in cases:
    src=pathlib.Path(k+'.py').read_text()
    assert src.count(old)==1,(k,old,src.count(old))
    mutant=pathlib.Path('variant.py')
    mutant.write_text(src.replace(old,new))
    test=subprocess.run([sys.executable,'-B',str(mutant)],capture_output=True,text=True,timeout=90)
    mutant.unlink()
    assert test.returncode==1 and ('ValueError: ('+repr(name)+',') in test.stderr,(old,name,test.stderr)
    print(k,repr(old),'->',repr(new),'REJECTED',test.stderr.splitlines()[-1])
print('all',len(cases),'one-edit negative controls rejected')
