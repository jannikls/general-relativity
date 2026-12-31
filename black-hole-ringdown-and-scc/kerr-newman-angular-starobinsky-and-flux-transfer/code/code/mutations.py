"""Generate independent altered theorem statements and matched positive controls."""
from pathlib import Path
import re, json
cases={
"Angular":("x l k u",[
("second_p","-2-2*u*k","-2-3*u*k"),
("second_v","4*u-x*k","3*u-x*k"),
("third_p","-x*k+2","-x*k+3"),
("third_v","2*u-x*k","2*u+x*k"),
("map_pp","x*(1+x)","x*(1-x)"),
("map_pv","2*u*h","3*u*h"),
("map_vp","-4*u*j","-3*u*j"),
("map_vv","x*(1+x)","x*(2+x)"),
("pole_factorization","F x l k-G","F x l k+G"),
("determinant","-s u*h","+s u*h"),
("composition","N x l k*p","N x l k*v"),
("north","F x l k+G","F x l k-G"),
("south","F x l k-G","F x l k+G"),
("pole_elimination","2*(2*l-3)","3*(2*l-3)"),
("static_form","9/4+2*x","9/4+3*x"),
("off_spectrum"," < 0"," > 0")]),
"Limits":("x d k E z w",[
("scaling","Q^6","Q^4"),
("fixed_E","3*d","4*d"),
("grav_factor","x^2*grav","x^3*grav"),
("em_factor","x*em","x^2*em"),
("opposite","F x l k-G","F x l k+G"),
("grav_product","144*w","143*w"),
("em_product","/(9*x^2)","/(8*x^2)"),
("spin_two","144*w","145*w"),
("spin_one","/9 =","/8 ="),
("root_zero","= 3/2","= 3/4"),
("shift_zero","E/3","E/2")]),
"Boundary":("w s B D x k R d r b",[
("gamma_h","8*s^3","4*s^3"),
("gamma_i","8*D","4*D"),
("endpoint_law","*(t/h)","*(h/t)"),
("weight_det","1-Q^2","1+Q^2"),
("wr_gap","/(8*x^2","/(4*x^2"),
("current_cancel","-p*v^2","+p*v^2"),
("cubic","-3*r^2","-4*r^2"),
("trap_location","= 2/","= 3/"),
("trap_cancellation","-3*","-2*"),
("phase_denominator","= b/c","= 2*b/c"),
("ring_area","2+2*s","2+3*s"),
("trapped_double","2*R*y","3*R*y"),
("static_roots","(-l-2)*","(-l-1)*")])}
for altered in [False,True]:
    label='Mutants' if altered else 'Controls'
    lines=['import Spectrum','import Boundary','noncomputable section','set_option maxHeartbeats 6000000']
    spans=[]
    for mod,(variables,changes) in cases.items():
        src=Path(mod+'.lean').read_text()
        ns='Boundary' if mod=='Boundary' else 'Coupled'
        lines+=['namespace '+ns,'section','variable ('+variables+' : ℝ)']
        for name,old,new in changes:
            text=src[src.index('theorem '+name+' '):].split('\n\n')[0]
            stmt,proof=text.split(':= by',1)
            if not (old in stmt):
                raise AssertionError(name)
            if altered: stmt=stmt.replace(old,new,1)
            start=len(lines)+1
            lines+=(stmt.replace('theorem '+name,'theorem '+label+'_'+name,1)+':= by'+proof).splitlines()
            spans.append([name,start,len(lines),old,new])
            lines+=['']
        lines+=['end','end '+ns]
    Path(label+'.lean').write_text('\n'.join(lines+['end','']))
    Path(label+'.json').write_text(json.dumps(spans,indent=1))
print('paired mutations',len(spans))
