"""Verify numerical claims against the enclosures supplied with this paper."""
from pathlib import Path
from fractions import Fraction as Q
import re,sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'checks'))
from compare import getruns,fresh,balls
if not __debug__: raise RuntimeError("Enable assertions")
def validate(text):
    checked={}
    def need(tag,*fields):
        for s in fields:
            assert s in text, (tag,s)
            checked[s]=tag
    def box(tag,v,L,H):
        assert Q(L)<=v[0]<=v[1]<=Q(H),(tag,v,L,H)
        need(tag,L,H)
    def rounded(tag,v,m,r=None):
        d=Q(1,2*10**len(m.split('.')[1])) if r is None else Q(r)
        assert Q(m)-d<=v[0]<=v[1]<=Q(m)+d,(tag,v,m,r)
        need(tag,m)
        if r and 'e' not in r:need(tag,r)
    runs=getruns()
    f=fresh()
    for a in runs:
        for name,L,H,r in [
          ('rt21','1.00196465088952','1.00196465088953','0.196465'),
          ('rt23','1.01762629505298','1.01762629505299','1.762630'),
          ('rt33','1.02263537182085','1.02263537182086','2.263537')]:
            v=a[name,'area_ratio']
            box('cut '+name,v,L,H)
            rounded('excess '+name,tuple((x-1)*100 for x in v),r)
        for key,L,H in [
          ('R2','2.39826277962093','2.39826277962094'),
          ('y','0.17386271823065','0.17386271823066'),
          ('M','1.03795639891365','1.03795639891366'),
          ('spin','0.92820045876520','0.92820045876521'),
          ('RP','1.02948048264466','1.02948048264467'),
          ('C','0.83894165197741089','0.83894165197741091')]:
            box('extreme '+key,a['extreme',key],L,H)
        rounded('extreme spin',a['extreme','spin'],'0.928200')
        for j,c in [
          ('0.01','0.847999378087487'),('1','0.845006249412115'),
          ('10','0.839628561258646'),('100','0.838941544373182'),
          ('256','0.838927829278125'),('286.51970','0.838927745270811'),
          ('300','0.838927757905051'),('400','0.838928299741510'),
          ('1000','0.838932240748994'),('10000','0.838939279590241')]:
            rounded('C at '+j,a['j'+j,'C'],c)
            rounded('C at '+j,f['j'+j]['C'],c)
        assert a['j286.51970','C'][1]<Q('0.838927745270811')<a['j300','C'][0]
        assert a['j300','C'][1]<Q('0.838927757905052')<a['extreme','C'][0]
        assert a['extreme','C'][1]<Q(106,125)
        need('finite upper bound','0.838927757905052')
        for name,entries in [
          ('j1',[('1.25042312641005',None),('5.50775296393967',None),('1.00162124152457',None)]),
          ('wave1',[('1.2522','0.000059'),('5.5191','0.000090'),('1.0022','0.000033')]),
          ('wave2',[('1.2573','0.000022'),('5.553','0.000313'),('1.0040','0.000042')])]:
            for key,vals in zip(['M','R2','RP'],entries):
                rounded(name+' '+key,a[name,key],*vals)
        rounded('wider location',a['local','spin'],'286.51969','4.31e-6')
        rounded('wider value',a['local','C'],'0.83892774527081091657','2.49e-21')
        for D,c in [(30,'0.573921'),(100,'0.205752'),(1000,'0.021021')]:
            v=a['orbital'+str(D),'RP_bound']
            assert Q(c)-Q(1,10**6)<v[0]<=v[1]<Q(c)
            x=Q(29,20)**2
            assert (Q(c)-Q(1,10**6))**2<x/(x+Q(D,5)**2/(4*x))<Q(c)**2
            need('minimal area bound',c)
    print('All interval and rounding tests for cuts, extreme limit, finite spins, twist and orbital bounds passed')
    for s in ('sphere','fresh'):
        l=(root/('logs/'+s+'.log')).read_text().splitlines()
        for row in l:
            if row.startswith('rt'):
                name=row[:4]
                obs={'area_ratio':balls(row)['ratio']}
            elif row.startswith('extreme'):
                name='extreme'
                obs={n:balls(row)[n] for n in ('R2','M','C')}
            else:continue
            for key,v in obs.items():
                vs=[v]+[a[name,key] for a in runs]
                assert max(x for x,y in vs)<=min(y for x,y in vs)
    loc=(root/'logs/local.log').read_text()
    def I(label):
        row=next(l for l in loc.splitlines() if l.startswith(label+' '))
        return tuple(map(Q,row.split()[-2:]))
    box('refined location',I('stationary j'),'286.5196936426','286.5196936578')
    box('refined minimum',I('local minimum C'),'0.83892774527081091656835','0.83892774527081091656838')
    rounded('local rounding',I('local minimum C'),'0.83892774527081091657')
    for key,scale,low,hi in [('curvature',10,'1.49886','1.50096'),('b1',19,'4.75968','4.76438')]:
        box(key,tuple(x*10**scale for x in I(key)),low,hi)
    assert f['j286.51970']['eps'][1]<Q('7.54e-26')
    rounded('central sample',f['j286.51970']['C'],'0.83892774527081091657139','5.67e-24')
    need('residual and analytic enclosure','7.54','5.67','4.31','2.49')
    assert Q(106,125)/64==Q(53,4000)==Q('.01325')
    assert 1-Q(6,5)*Q(3,11)+Q(11,5)*Q(3,11)**2==Q(46,55)
    assert Q(303,1000)==Q('0.303')
    assert Q(3094789008958426929,4000000000000000000)>Q('.7736972522396067')
    assert Q(182915307769,250000000000)==Q('.731661231076')
    lower=Q((root/'logs/subsolution.log').read_text().splitlines()[1].split()[3])
    assert 1/lower**2<Q('0.173864953')<Q('0.17387')
    need('rational estimates','0.01325','0.303','0.173864953','0.17387','0.731661231076','0.7736972522396067')
    survey=(root/'logs/survey.log').read_text().splitlines()
    for i,c in enumerate(('1.02368131','1.02458106','1.02340226')):
        for l in survey[2*i:2*i+2]:
            v=Q(l.split()[9])
            rounded('exploratory survey',(v,v),c)
    assert sum(l.startswith('wave ') and l.endswith('True') for l in survey)==56
    assert sum(l.startswith('variation ') and Q(l.split()[-1])>0 for l in survey)==10
    assert '1.0234086' in (root/'NONAXISYM_THEOREM.md').read_text()
    need('earlier survey discrepancy','1.0234086')
    need('replay counts','6/6','198/198','27/27','2/2','114/114','8/8','24/24','12/12','4.37.1')
    print('Refinement, exact coefficients, orbital ceiling and separate survey checks passed')
    return checked
