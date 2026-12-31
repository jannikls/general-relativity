"""Emit raw torus boxes and a Lean ledger over every ordering of the helicity counts."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from formal import lines,name,L,Z
from count import powers
from functools import cache
import json

@cache
def raw(a,b,d,x,y):
    # Raw multiplicities before highest-weight or momentum subtraction.
    return sum(c*powers(b,d-k).get((y-v,x-u),0)
               for k in range(d+1) for (u,v),c in powers(a,k).items())

def boxes(a,b,d,E):
    result=[]
    for j,x,y in [(0,0,0),(1,1,1),(2,2,0),(2,0,2),(3,1,1),(4,0,0)]:
        result.append([raw(a,b,d-j,x+i,y+k) for i,k in ((0,0),(2,0),(0,2),(2,2))])
    s=[p-q-r+t for p,q,r,t in result]
    assert min(s)>=0 and [s[0],s[1],s[2]+s[3],s[4],s[5]]==E
    return '⟨'+', '.join('⟨'+', '.join(map(str,row))+'⟩' for row in result)+'⟩'

def record(w,m,d,a,b,z0,z1,z2,z3,z4,n):
    t=name((w,m,b))
    key=(w,m,min(a,b))
    def matrices(tag):
        if not n:return '[]','certified_empty'
        assert Z[key]['n']==n
        u=tag+'_'+name(key)
        return 'V_'+u,f'⟨U_{u},D_{u},verify_{u}⟩'
    p=boxes(a,b,d,[z0,z1,z2,z3,z4])
    v,c=matrices('F')
    r,f=matrices('A')
    return t,f"""
def s_{t} : Sector := ⟨{w}, {m}, {b}, {d},
  {p}, {n}, {v}, {r}⟩
theorem sound_{t} : Sound s_{t} :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   {c}, {f}⟩
"""

text="""import Ledger
import Matrices
namespace W16
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192
"""
weights={}
dim={}
for row in lines:
    w,m,*_=map(int,row.values())
    if w<8:continue
    key,decl=record(*map(int,row.values()))
    weights.setdefault(w,[]).append(key)
    dim.setdefault((w,m),[]).append(int(row['dim']))
    text+=decl
for w,keys in weights.items():
    text+=f"\ndef w{w} : List Sector := ["+', '.join('s_'+k for k in keys)+']\n'
    text+=f"theorem all_{w} : AllSound w{w} :=\n  "+' '.join('extend_sound sound_'+k+' (' for k in keys)+'empty_sound'+')'*len(keys)+'\n'
    text+=f"""theorem coverage_{w} :
    (w{w}.map (fun s => (s.w,s.m,s.b))) =
      ((List.range {w//2-2}).flatMap fun i =>
        (List.range (i+4)).map fun b => ({w},i+3,b)) := by decide +kernel
theorem distinct_{w} :
    (w{w}.map (fun s => (s.m,s.b))).Nodup := by decide +kernel
"""
    for m in range(3,w//2+1):
        a=dim[w,m]
        text+=f"""
theorem helicities_{w}_{m} :
    ((w{w}.filter fun s => s.m == {m}).map Sector.n) = {a} := by decide +kernel
theorem multiplicity_{w}_{m} (t : Test) :
    rankSum ℚ t (w{w}.filter fun s => s.m == {m}) = {sum(a)} := by
  rw [sum_rank ℚ (select_sound all_{w} _) t]
  decide +kernel
"""
    N=sum(sum(x) for (v,_),x in dim.items() if v==w)
    text+=f"""
theorem total_{w} (t : Test) : rankSum ℚ t w{w} = {N} := by
  rw [sum_rank ℚ all_{w} t]
  decide +kernel
theorem rigid_{w} (t : Test) (x : Coefficients ℚ w{w}) (h : evalAll ℚ w{w} t x = 0) : x = 0 :=
  direct_kernel ℚ all_{w} t x h
"""
text+="""
def through16 := w8 ++ w10 ++ w12 ++ w14 ++ w16

theorem append_sound {xs ys : List Sector} (x : AllSound xs) (y : AllSound ys) :
    AllSound (xs ++ ys) := by
  intro s h
  rcases List.mem_append.mp h with p | p
  · exact x s p
  · exact y s p

theorem all_through16 : AllSound through16 :=
  append_sound (append_sound (append_sound (append_sound all_8 all_10) all_12) all_14) all_16

theorem ranks_through16 (t : Test) : rankSum ℚ t through16 = 220 := by
  rw [sum_rank ℚ all_through16 t]
  decide +kernel

theorem five_through16 (t : Test) :
    rankSum ℚ t (through16.filter fun s => s.m == 5) = 66 := by
  rw [sum_rank ℚ (select_sound all_through16 _) t]
  decide +kernel

theorem ranks_through14 (t : Test) :
    rankSum ℚ t (through16.filter fun s => s.w ≤ 14) = 72 := by
  rw [sum_rank ℚ (select_sound all_through16 _) t]
  decide +kernel

theorem injective16 (F : Type) [Field F] [CharZero F] (t : Test) :
    Function.Injective (evalAll F w16 t) := direct_injective F all_16 t

theorem zero_through16 (F : Type) [Field F] [CharZero F] (t : Test)
    (x : Coefficients F through16) (h : evalAll F through16 t x = 0) : x = 0 :=
  direct_kernel F all_through16 t x h

end W16
"""
(L/'Classification.lean').write_text(text)
