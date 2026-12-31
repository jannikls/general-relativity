"""Generate changed statements with byte-identical proof bodies. Run on a Python host."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
import re
s=open('Cert.lean').read().split('#print axioms')[0].rstrip()+'\n'
edits=[
('uniform_orbit','k+b','k+b+1','0,0,1'),
('dual_preserved','y ≤ 0','y ≤ 1','1,-1,1'),
('shrink_integral','2*s-1','2*s','0,0'),
('maximal_lattice','2 ≤ r','1 ≤ r','1'),
('cross_integrality','1 ≤ r','0 ≤ r','0'),
('chain_pairing','then 1','then 2','1,1'),
('no_mixed_top','<2*r','>2*r','0,0'),
('det_order_four','e+o=4','e+o=3','0,0,3,0'),
('sum_levels','d=s-4','d=s-5','5,0'),
('pairing_energy','n+2','n+4','0'),
('cross_subleading','2*b+2','2*b','0,0'),
('energy_tie','b+1','b+2','1,0'),
('three_low','hc : c≤1','hc : c≤2','0,0,2'),
('order_types','hi : 2≤c','hi : 1≤c','0,0,1,3'),
('energy_rigidity','a+b+c+d=4','a+b+c+d=5','0,0,2,3'),
('conf_position','2*d≤2','2*d≤4','2'),
('acc_velocity','2*d+2≤4','2*d+2≤6','2'),
('degree_zero_even','=p/m','=-(p/m)','1,1'),
('norm_det','-x^3','+x^3','1'),
('norm_trailing','3/4','4/5','1/2'),
('norm_gram','+y=','-y=','1,1'),
('norm_off','+t=t*x','-t=t*x','0,1'),
('boost_bound','b≤j','b≤j+1','1,1,0'),
('frame_growth','o j≤1+o','o j≤2+o','o(n)=2n, i=1 for positive n, j=1'),
('product_growth','b≤j','b≤j+1','0,0,0,1'),
('convolution_growth','0 < i','0 ≤ i','0,0,0,0'),
('amplitude_bound','d-1≤m','d-2≤m','2,0'),
('pure_weyl_excluded','3*q≤7','3*q≤8','1,2,3'),
('pure_cut','2*q≤4','2*q≤5','1,2,3'),
('c7_leading','3*b*e','2*b*e','1,0,1'),
('through14','=72','=71','evaluated sum 72'),
('five_through16','=66','=64','evaluated sum 66'),
('five_at18','=86','=85','evaluated sum 86'),
('escaping8','=8','=7','evaluated difference 8'),
('seven_kernel','0*x+','1*x+','1,0'),
('trace_square_no_jet','+2*((c','-2*((c','1,1,1,0,0,0,0,0,0'),
('ordered_gram22','1-p*star p+','1+p*star p+','real p=1'),
('ordered_gram21','=p*star p*p','=-p*star p*p','real p=1')]
out=s+'\nnamespace Rigid\nvariable {R : Type*} [Ring R] [StarRing R]\n'
with open('mutations.tsv','w') as f:
    for j,(name,old,new,example) in enumerate(edits,1):
        block=re.search(r'^theorem '+name+r' .*?(?=\n\n|\ntheorem |\nend )',s,re.M|re.S)[0]
        head,proof=block.split(':=',1)
        assert head.count(old)==1,(name,head)
        changed=head.replace(old,new).replace('theorem '+name,'theorem mutant'+str(j))
        start=out.count('\n')+1
        out+=changed+':='+proof+'\n\n'
        print(j,start,out.count('\n')-1,name,old,new,example,sep='\t',file=f)
open('Mutants.lean','w').write(out+'end Rigid\n')
print(len(edits),'mutations generated')
