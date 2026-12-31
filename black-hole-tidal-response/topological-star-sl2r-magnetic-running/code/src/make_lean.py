"""Generate explicit witnesses, not proof postulates. The Lean kernel checks each band equation."""
from magnetic import solve,S,b,s,lam
print('''import Mathlib.Tactic.Ring
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.LinearCombination
noncomputable section
namespace Resonance
set_option maxHeartbeats 1800000
structure V where
  w : ℝ
  v : ℝ
  z : ℝ
  q : ℝ
def flip (u : V) : V := ⟨u.w,u.v,-u.z,-u.q⟩
def neg (u : V) : V := ⟨-u.w,-u.v,-u.z,-u.q⟩
def zero : V := ⟨0,0,0,0⟩

/-- t is the previous Maxwell power, l is the spherical degree.
    u,y are the previous two columns, v is the current one. At resonance v=0. -/
def band (b s a l t : ℝ) (u y v : V) : Prop :=
  let n := t+1
  let L := l*(l+1)
  let c := L-t*(t-1)
  let p := 3*b*s/4
  let j := b*s*(3+n+1-(n+1)*n)
  let k := -b*s*(t+1)^2
  c*v.w+((b+s)*n*(n-1)-b*n-2*s)*u.w+4*u.v+j*y.w=0 ∧
  c*v.v+L*p*u.w+(s*t*(t+1)+b*t^2)*u.v+4*a*p*(t*u.q-s*(t+1)*y.q)+k*y.v=0 ∧
  c*v.z+((b+s)*n*(n-1)-s*n-2*b)*u.z+4*p*u.q+j*y.z=0 ∧
  c*v.q+L*u.z+(b*t*(t+1)+s*t^2)*u.q+4*a/3*(t*u.v-b*(t+1)*y.v)+k*y.q=0

theorem flip_band (b s a l t : ℝ) (u y v : V) (h : band b s a l t u y v) :
    band b s (-a) l t (flip u) (flip y) (flip v) := by
  unfold band at *
  dsimp only [flip] at *
  obtain ⟨w,r,z,q⟩ := h
  refine ⟨w,?_,?_,?_⟩
  · linear_combination r
  · linear_combination -z
  · linear_combination -q

theorem neg_band (b s a l t : ℝ) (u y v : V) (h : band b s a l t u y v) :
    band b s a l t (neg u) (neg y) (neg v) := by
  unfold band at *
  dsimp only [neg] at *
  obtain ⟨w,r,z,q⟩ := h
  refine ⟨?_,?_,?_,?_⟩
  · linear_combination -w
  · linear_combination -r
  · linear_combination -z
  · linear_combination -q
''')
def fmt(t):
    return str(S.expand(t.subs(lam,1))).replace('**','^')
for l in range(1,6):
    C,B=solve(l)
    n=2*l+1
    for j in range(4):
        key='c%d%d'%(l,j)
        ids=['zero']
        for k,col in enumerate(C):
            v=col[:,j]
            if v==S.zeros(4,1):
                ids.append('zero')
                continue
            name=key+'_'+str(k)
            expr=', '.join(map(fmt,v))
            args=' '.join(t if t in expr else '_'+t for t in ['b','s'])
            print('def',name,'('+args+' : ℝ) : V := ⟨'+expr+'⟩')
            ids.append('('+name+' b s)')
        ids+=['zero']
        for k in range(1,n+1):
            t=l+1-k
            print('theorem row_%d_%d_%02d (b s : ℝ) :'%(l,j,k))
            print('    band b s 1 %d (%d) %s %s %s := by'%(l,t,ids[k],ids[k-1],ids[k+1]))
            names=' '.join(sorted(set(a.split()[0].strip('(') for a in ids[k-1:k+2])))
            print('  unfold band '+names)
            print('  dsimp only')
            print('  refine ⟨?_,?_,?_,?_⟩ <;> ring')
print('end Resonance')
