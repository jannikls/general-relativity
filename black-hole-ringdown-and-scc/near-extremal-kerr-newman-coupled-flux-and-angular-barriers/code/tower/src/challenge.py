"""Generate theorem-level controls, mutants and axiom checks, or audit their actual transcripts."""
if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
import re,sys,pathlib
def read(name):return pathlib.Path(name).read_text()
def save(name,text):
    if len(sys.argv)>1:
        if read(name)!=text:raise ValueError('generated source mismatch: '+name)
    else:pathlib.Path(name).write_text(text)
modules='EnvBarrier Tower Bounds Vertical Cone Frames Hilbert Closure'.split()
header=''.join('import '+m+'\n' for m in modules)+'open Real EnvBarrier KN\n'
tests="""spin_cap|107/20000|106/20000
charge_sq|9999463775/10000000000|99995/100000
charge_range|99997/100000|99998/100000
exterior|0 < (r-1)|1 < (r-1)
lambda_monotone|≤ (l-1)|< (l-1)
s_high|6999/1000|7
s_low|4999/1000|5
m_bound|2*Q*l|3*Q*l
mu_cap|≤ s^2|≤ s^2-10
moment_order|≤ (s-3|< (s-3
channel_ranges|0 < s-5|2 < s-5
high_v|15/100|149/1000
high_u|61/1000|60/1000
loss_bound|< 15/100|< 14/100
root_bootstrap|: e ≤ c :=|: e < c :=
abs_loss|≤ max 1 e|< max 1 e
freq_cap|≤ b+a|≤ b-a
low_offset|8*b ≤ s|9*b ≤ s
low_minus|7999/1000|8
low_plus|1999/1000|2
low_k|1999/1000|2
low_mu|≤ 5|≤ 4
dipole_mu|≤ 12*t|≤ 11*t
radial_start|23/600|22/600
low_spin|2461/60000|2460/60000
low_loss|275/1000|274/1000
low_v_coefficient|536/10|534/10
low_dipole_loss|39/1000|38/1000
low_other_loss|15/100|14/100
compact_range|≤ 1 :=|< 1 :=
compact_identity|t*(1-t)+|t*(1+t)+
compact_error|≤ 1/40000|< 1/40000
phase_frequency|≤ 1 :=|≤ 9/10 :=
phase_square|2+18|1+18
global_slack|86/1000|2/10
end_slack|137/1000|2/10
v_numerator|272/1000|260/1000
v_budget|137/1000|136/1000
v_middle|86/1000|85/1000
u_budget|86/1000|50/1000
exp_sixteen|200:ℝ|210:ℝ
log_two_hundred|16/3|15/3
err_linear|317/10000|314/10000
err_budget|6023/1000|5900/1000
env_endpoint_eq|6/10000|10/10000
weak_point_pole|67/10000|68/10000
weak_point_eq|73/10000|74/10000
T_square|s^2*x|s^2*y
C_square|s^2*x|s^2*y
T_norm|x^2+y^2|x^2-y^2
frame_orthogonal|= 0|= 1
v_identity|x+(8*p-3)|x+(8*p+3)
u_identity|x+(3-4*p)|x+(3+4*p)
vertical_inverse|1+η^2|1-η^2
v_offdiag|40*b|39*b
u_offdiag|5*b|4*b
radius_high_charge|99/100|100/100
radius_small_charge|2*(1-d)|3*(1-d)
corner_radius|31/10000|30/10000
scalar_product|≤ h*v^2|< h*v^2
split_diagonal|6*a/R^2|7*a/R^2
real_phase|2*(|K||3*(|K|
vertical_phase|≤ 2*|≤ 1*
rate_normalize|= 2*√|= 3*√"""
def generate():
    blocks={}
    axioms=header
    for m in modules:
        src=read(m+'.lean')
        assert not re.search(r'\b(sorry|admit|axiom|unsafe|native_decide)\b',src)
        for obj in re.finditer(r'^theorem (\w+)\b.*?(?=\n\n|\nend |\ntheorem |\n/[-*])',src,re.S|re.M):
            n=obj[1]
            assert n not in blocks
            blocks[n]=obj[0]
            axioms+='#print axioms '+('EnvBarrier.' if m=='EnvBarrier' else 'KN.')+n+'\n'
    assert len(blocks)==sum(read(m+'.lean').count('\ntheorem ') for m in modules)
    save('Axioms.lean',axioms)
    for negative in [False,True]:
        s=header
        ranges=''
        for n,line in enumerate(tests.splitlines(),1):
            name,x,y=line.split('|',2)
            if name=='real_phase': x,y='= 2*(|K|','= 3*(|K|'
            block=blocks[name]
            k=block.index(':=')+2
            assert block[:k].count(x)==1,(name,x,block[:k])
            if negative:block=block[:k].replace(x,y,1)+block[k:]
            block=block.replace('theorem '+name,'theorem trial_'+name,1)
            start=s.count('\n')+1
            s+=block+'\n\n'
            ranges+=f'{name}\t{start}\t{s.count(chr(10))-1}\t{x}\t{y}\n'
        save(('Negative' if negative else 'Controls')+'.lean',s)
        save('ranges.tsv',ranges)
    print('built',len(blocks),'theorems',len(tests.splitlines()),'challenges')
def audit():
    generate()
    assert 'POSITIVE_EXIT=0' in read('rebuild.log') and 'CONTROLS_EXIT=0' in read('controls.log')
    assert 'NEGATIVE_EXIT=1' in read('negative.log')
    assert 'error:' not in read('controls.log') and 'error:' not in read('rebuild.log')
    expect=re.findall(r'^#print axioms (\S+)',read('Axioms.lean'),re.M)
    log=read('axioms.log')
    assert 'AXIOMS_EXIT=0' in log
    for n in expect:
        m=re.search("'"+re.escape(n)+"' (?:depends on axioms: \\[([^\\]]*)\\]|does not depend on any axioms)",log)
        assert m,n
        if m[1]:assert set(m[1].split(', '))<={'propext','Quot.sound','Classical.choice'},n
    print(len(expect),'axiom checks PASS')
    rows=read('ranges.tsv').splitlines()
    err=[int(m[1]) for m in re.finditer(r'^Negative.lean:(\d+):\d+: error',read('negative.log'),re.M)]
    assert err
    for forbidden in ('unexpected token','unknown identifier','maximum number of heartbeats','timeout','failed to synthesize','unknown constant','panic','declaration uses'):
        assert forbidden not in read('negative.log').lower(),forbidden
    for line in rows:
        n,a,b,x,y=line.split('\t')
        hits=[q for q in err if int(a)<=q<=int(b)]
        print(n,x,'->',y,'control PASS','rejected at',hits)
        assert hits,n
        for q in hits:err.remove(q)
    assert not err
    print('PASS',len(rows),'paired rejections, no unrelated errors')
if __name__=='__main__':
    audit() if len(sys.argv)>1 else generate()
