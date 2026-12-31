import re
CHANGES = {
'index_obstruction': ('J < 0','0 < J'),
'vacuum_no_go': ('J = 0','J = -1'),
'split_growth': ('c*R^3','c*R^1'),
'flare_out': ('ric < 0','0 < ric'),
'magnetic_obstruction': ('z₁ = z₂','z₁ = -z₂'),
'action_derivative': ('3*d^2','2*d^2'),
'stationary_iff': ('3*d^2','4*d^2'),
'stationary_unique': ('b = c','b = 2*c'),
'shell_action': ('4*b','5*b'),
'released_slope': ('4/3','1/3'),
'renyi_exchange': ('C < D','D < C'),
'swap_weights': ('Wd - Wc','Wd + Wc'),
'crossover': ('k/(k+C)','k/(k+2*C)'),
'page_exclusion': ('3 < 16','4 < 16'),
'threshold': ('4 < 16','5 < 16'),
'exchange_unstable': ('1 < 0','1 > 0'),
'gs_positive': ('4 ≤ 2','5 ≤ 2'),
'eft_margin': ('gain < cost','gain > cost'),
'angular_gap': ('1 ≤ L','2 ≤ L'),
'neutral_shape': ('4 ≤ 3','3 ≤ 3'),
'volume_hessian': ('12*d^2','10*d^2'),
'charge_monotone': ('2*Q <','3*Q <'),
'smooth_constraint': ('-H/C^2 < 0','-H/C^2 > 0'),
'picone': ('2*w*u*du','3*w*u*du'),
'gpy_sign': ('c*k < 1','c*k < 2'),
'no_core_annulus': ('k*L + j*M','k*L - j*M'),
'robust_exclusion': ('1/3 < 16','1/2 < 16'),
'released_obstruction': ('-16/3 <','-17/3 <'),
'forced_index': ('2/5 < x','1/3 < x'),
'gs_gap': ('L/7 ≤','L/6 ≤'),
}

# Additional tests target an endpoint or a hypothesis instead of the conclusion.
EXTRA={
    'index_obstruction':('J < 0','J = 0'),'action_derivative':('1 - Q','1 + Q'),
    'shell_action':('2*Q','3*Q'),'released_slope':('2*Q','5*Q'),
    'crossover':('C*y <','C*y ≤'),'threshold':('4 ≤ 3','3 ≤ 3'),
    'neutral_shape':('1 ≤ j','0 ≤ j'),'robust_exclusion':('a ≤ 1/2','a ≤ 1'),
    'forced_index':('x < 1/2','x < 3/5'),'gs_gap':('8 ≤ L','5 ≤ L')}

def test_cases(src):
    blocks=dict(re.findall(r'^theorem (\w+) ([\s\S]+?)(?=\n\n)',src,re.M))
    if list(blocks)!=list(CHANGES) or len(blocks)!=30: raise ValueError('coverage')
    out='import Replica\nopen Replica\nset_option autoImplicit false\nset_option maxHeartbeats 800000\nnamespace Test\n'
    spans={}
    for i,(name,(old,new)) in enumerate([*CHANGES.items(),*EXTRA.items()]):
        stmt,body=blocks[name].split(':= by',1)
        if stmt.count(old)!=1: raise ValueError((name,old))
        ident='case_'+str(i+1)+'_'+name
        start=out.count('\n')+1
        out+='theorem '+ident+' '+stmt.replace(old,new)+':= by'+body+'\n'
        spans[ident]=(start,out.count('\n'))
    return out+'end Test\n',spans
