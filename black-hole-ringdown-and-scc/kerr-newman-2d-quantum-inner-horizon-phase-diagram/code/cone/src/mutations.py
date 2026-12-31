"""Generate a fresh proof replay and a one-edit negative twin for each target."""
from pathlib import Path
import re,sys

def require(condition, detail="verification failed"):
    if not condition:
        raise AssertionError(detail)

edits=[
('A','far_K1','3*((','4*(('),
('A','far_B1','6-4/r','6-3/r'),
('A','far_A2','6-8/r','6-7/r'),
('A','far_K2','-2*(2','-3*(2'),
('A','far_B2','- 3*(r-1)^2*(2*(r-1)^3','- 4*(r-1)^2*(2*(r-1)^3'),
('A','far_Z2','+ 6*','+ 5*'),
('A','near_quadrupole','+ 4*I','- 4*I'),
('A','near_dipole','+ 4*P','+ 3*P'),
('A','dipole_phase','= -(2','= (2'),
('A','dipole_modulus','*(4+x^2)','*(3+x^2)'),
('A','four_ninths','= 4/9*','= 5/9*'),
('A','interference','= 4*x','= -4*x'),
('A','dens_l1_m1','1 + P2','1 - P2'),
('A','dens_l2_m0','1 - P2','1 + P2'),
('A','dens_l2_m1','1 - P2','1 + P2'),
('A','dens_l2_m2','1 + P2','1 - P2'),
('A','dens_cross','= -3*al','= 3*al'),
('A','pole_bracket','- 3*al','+ 3*al'),
('B','coeff_average','-59/5544','-58/5544'),
('B','coeff_pole','-2239/','-2238/'),
('B','coeff_equator','701/','702/'),
('B','coeff_neutrino','-457/','-456/'),
('B','equator_not_45','1 < 0','1 > 0'),
('B','split_window','0 < Phi','0 > Phi'),
('B','avg_bracket40','Phi 0','Phi 1'),
('B','neutrino_bracket40','61245/','61247/'),
('Matching','dip_equation','= 4*dip','= 5*dip'),
('Matching','dip_inner','*(2+u)','*(2-u)'),
('Matching','quad_B','2*(-4*','2*(-3*'),
('Matching','throat_indices','(v-5)','(v-4)'),
('Matching','mixing_rational','4/9*','4/11*'),
('Matching','quadrupole_normalization','4*(1/2)','3*(1/2)'),
('Matching','dipole_wronskian','= 5*','= 4*'),
('Matching','radial_twist','-2*e^2','-3*e^2'),
('Matching','angular_twist','-2*r^2','2*r^2'),
('Matching','weyl_weight','1/4','1/3'),
('Matching','flux_scaling','d^10','d^9'),
('Roots','equatorial_gap','-23/','23/'),
('Roots','all_slopes','slope e < slope n','slope n < slope e'),
('Roots','equator_above_diagonal',' < slope',' > slope'),
('Bounds','pole_lambda55','6562/10','6564/10'),
('Bounds','avg_lambda55','1181/10','1179/10'),
('Bounds','equator_lambda55','5593/10','5595/10'),
('Bounds','neutrino_lambda55','6740/10','6738/10')]
def emit(control):
    out=['import Matching','import Bounds','open KNCone Audit Complex','namespace Trial','set_option maxHeartbeats 1500000']
    ranges=[]
    for i,(module,name,a,b) in enumerate(edits,1):
        src=Path(module+'.lean').read_text()
        block=src.split('theorem '+name+' ',1)[1]
        block=re.split(r'\n(?=[^ \n])',block)[0].rstrip()
        st,proof=block.split(':= by',1) if ':= by' in block else block.split(':=',1)
        sep=':= by' if ':= by' in block else ':='
        require(a in st,(name,st))
        if not control:st=st.replace(a,b,1)
        fst=len(out)+1
        out+=('theorem m%02d_%s '%(i,name)+st+sep+proof).splitlines()
        ranges.append((fst,len(out),name,a,b))
    out.append('end Trial')
    Path(('Controls' if control else 'Mutants')+'.lean').write_text('\n'.join(out)+'\n')
    return ranges
if __name__=='__main__':
    if len(sys.argv)==1:
        emit(True)
        ranges=emit(False)
        Path('targets.tsv').write_text(''.join('\t'.join(map(str,row))+'\n' for row in ranges))
    else:
        log=Path('mutants.log').read_text()
        require('error' not in Path('controls.log').read_text())
        require('exited 1' in log)
        errs=re.findall(r'^Mutants\.lean:(\d+):\d+: error[^:]*: (.*)$',log,re.M)
        require(not re.search(r'unknown identifier|unknown constant|unexpected token|failed to synthesize|maximum heartbeats|timeout|unknown module|missing data|invalid field|ambiguous',log,re.I))
        found=set()
        records=Path('targets.tsv').read_text().splitlines()
        for row in records:
            a,b,name,old,new=row.split('\t')
            hits=[(i,msg) for i,msg in errs if int(a)<=int(i)<=int(b)]
            require(hits,(name,a,b))
            print(name,old,'->',new,'line',hits[0][0],hits[0][1])
            found.update(hits)
        require(found==set(errs) and len(records)==len(edits))
        print(len(records),'accepted controls and',len(records),'target-local rejections')
