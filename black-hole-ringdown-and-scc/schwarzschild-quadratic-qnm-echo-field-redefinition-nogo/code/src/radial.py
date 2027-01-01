"""Generate derivative proofs from rational polynomials using Lean's real calculus."""
exec(open('src/makelean.py').read().split('for k,((i,j),q)')[0])
def code(p):
 if p==r-2:return "((hasDerivAt_id' r).sub_const 2)"
 if p==2*r+3:return "(((hasDerivAt_id' r).const_mul 2).add_const 3)"
 if p==r:return "(hasDerivAt_id' r)"
 if not p.has(r):return '(hasDerivAt_const r ('+fmt(p)+' : ℝ))'
 if p.is_Pow:
  return '('+code(p.args[0])+'.pow '+str(p.args[1])+')'
 assert p.is_Add or p.is_Mul
 a=code(p.args[0])
 for q in p.args[1:]:a='('+a+('.add ' if p.is_Add else '.mul ')+code(q)+')'
 return a
with open('Radial.lean','w') as stream:
 print('import Mathlib\nset_option maxHeartbeats 6000000\nset_option maxRecDepth 8192\nset_option linter.unusedSimpArgs false\nset_option linter.unusedTactic false\nset_option linter.unnecessarySeqFocus false\nnamespace Radial',file=stream)
 for i,q in enumerate([*Q.values(),vs]):
  for tag in ['q','qx']:
   n,d=s.fraction(s.cancel(q));n=s.expand(n);d=s.factor(d)
   name=tag+str(i)
   print(f"""theorem {name} (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => {rat(q)}) (({rat(dx(q))}) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : ({fmt(d)} : ℝ) ≠ 0 := by positivity
  convert ({code(n)}.div {code(d)} hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms {name}
""",file=stream)
   q=dx(q)
 print('end Radial',file=stream)
