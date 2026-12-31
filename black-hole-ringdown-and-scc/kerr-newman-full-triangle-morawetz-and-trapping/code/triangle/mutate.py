"""Generate one-change theorem tests and independently provable refutations."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
import re,sys
D=Path(sys.argv[1])
# Qualified name, old/new conclusion fragment, inputs, number of hypotheses.
tests=[
('Angular.bracket_one','16/25','17/25','(2/5)',2),
('Angular.bracket_two','5/9','6/9','0',2),
('Angular.h_formula','6*d^2','7*d^2','(2/5) (1/2)',4),
('Angular.cross_cancel','4*b-d','5*b-d','(15/4) (1/2) (20/21) (29/21) (2/21)',3),
('Angular.exact_squares','(z*b)^2','2*(z*b)^2','0 0 1 1 0 0 1 0',0),
('Angular.beta_square','1+(2*Q','2+(2*Q','(1/2)',1),
('Angular.spin_relation','3*((','4*((','(1/2)',2),
('Trapping.phi_factored','+4*M^2','+5*M^2','1 1 0 1',2),
('Trapping.dictionary','2*M^2/u','3*M^2/u','1 1 0 2',2),
('Trapping.physical_equation','2*(M+u)','3*(M+u)','1 1 0 2',0),
('Trapping.minimum_remainder','8*M^3','9*M^3','1 1 0 2 1',3),
('Trapping.slope_difference','8*M^3','4*M^3','1 1 0 2 1',3),
('Trapping.horizon_value','-s*((','s*((','1 1 0',0),
('Trapping.signed_frequency','w-m*','w+m*','1 1 1 2',2),
('Trapping.signed_carter','m^2/4','m^2/3','2 1 1 2 1',3),
('Trapping.radial_gap','-(m^2/4)','-(m^2/3)','0 1 2 1',2),
('Trapping.schwarzschild','(2*M)','(3*M)','1',0),
('Bulk.shifted_lambda','+2+','+3+','(3/2) 1 2 1',1),
('Bulk.centre_slope','u^2+u*v','u^2-u*v','1 1 2 1',0),
('Bulk.theta_division','8*(x+c)','9*(x+c)','3 2 0 0',2),
('Bulk.z_weight','1/5','2/5','(-9/10)',1),
('Bulk.kinetic_decomposition','(1-u)','(1+u)','1 1 1 1',0),
('Bulk.endpoint_right','21/10','20/10','(1/2)',1),
('Bulk.old_flux','14/5','7/5','1 0 1',1),
('Bulk.new_flux','21/5','14/5','1 0 (21/10) 0 1',4),
('Bulk.outgoing_bracket','=2*f','=f','1 1 1 0',0),
('Bulk.wronskian','=u*T-v*S','=u*T+v*S','0 1 0 0 0 0 1 0',0),
('Bulk.frequency_channel','/(4*A)','/(2*A)','1 1 1 1 1 1',2),
('Bulk.cancel_theta_loss','=q*l^2','=2*q*l^2','1 1 1 1 1',2),
('Bulk.cancel_gamma_loss','=q*g^2','=2*q*g^2','1 1 1 1 1',3),
('Bulk.affine_inverse','+d^2/','-d^2/','1 1',2),
('Bulk.affine_sqrt','-(b^2','+(b^2','1 2',2),
('Bulk.sign_condition','1+k*Z','1+2*k*Z','(-3/4) 1',3)]
pre='import Angular\nimport Trapping\nimport Bulk\nopen Angular Trapping Bulk\nset_option maxHeartbeats 2600000\n'
bad=pre+'namespace Trapping\n'
good=pre+'set_option linter.unusedVariables false\n'
rows=[]
for i,(qual,old,new,inputs,n) in enumerate(tests,1):
    ns,name=qual.split('.')
    text=(D/(ns+'.lean')).read_text()
    block=text.split('theorem '+name+' ',1)[1].split('\n\n',1)[0].strip()
    stmt,proof=block.split(' := by',1)
    assert stmt.count(old)==1,qual
    binders,rest=stmt.split(') :',1)
    assert old in rest,qual
    claim=rest.replace(old,new)
    prefix='theorem reject%02d '%i+binders+') :'+claim+' := by'
    lo=bad.count('\n')+prefix.count('\n')+1
    bad+=prefix+proof+'\n\n'
    hi=bad.count('\n')-1
    defs=', '.join(ns+'.'+x for x in ('density','phi','slope','poly') if re.search(r'\b'+x+r'\b',claim))
    norm='norm_num'+(' ['+defs+']' if defs else '')
    inst=inputs+(' (by norm_num)'*n)
    good+=('theorem witness%02d : ¬ (∀ '%i+binders+'),'+claim+') := by\n  intro h\n  have bad := h '+inst+'\n  '+norm+' at bad\n\n')
    rows.append(f'{i:02}\\t{qual}\\t{lo}\\t{hi}\\t{old}\\t{new}\\t{inputs}'.replace('\\t','\t'))
(D/'Mutations.lean.in').write_text(bad+'end Trapping\n')
(D/"Witnesses.lean").write_text(good)
(D/'cases.tsv').write_text('\n'.join(rows)+'\n')
print('generated',len(rows))
