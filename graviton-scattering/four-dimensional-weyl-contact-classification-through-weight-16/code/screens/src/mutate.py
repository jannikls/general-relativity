"""Paired Lean challenges. Each change is an arithmetic assertion, on a single line."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from formal import Z,L,name,grid
cases=[]
def case(label,control,changed):
    assert control!=changed and '\n' not in control+changed
    cases.append((label,control,changed))

for key,z in Z.items():
    if key[0]!=16:continue
    for tag,label in [('F','fourth'),('A','augmented')]:
        t=tag+'_'+name(key)
        cols=list(map(list,zip(*z[label]['rows'])))
        n=z['n']
        j=(z['m']+z['b'])%n
        i=(j+(tag=='A'))%n
        def assertion():
            return f'valid {n} U_{t} {cols} D_{t} = true'
        good=assertion()
        cols[j][i]+=1 if tag=='F' else -1
        case(f'entry_{t}_row{i}_c{j}',good,assertion())
for m,n in enumerate([0,9,36,76,16,11],3):
    left=f'size (w16.filter fun s => s.m == {m}) = '
    case(f'count_m{m}',left+str(n),left+str(n+1))
for m,b,n in [(3,0,0),(4,1,1),(5,2,9),(6,2,18),(7,1,0),(8,3,1)]:
    left=f'count s_16_{m}_{b}.raw = '
    case(f'projection_m{m}_b{b}',left+str(n),left+str(n+1))
    full=f"expected s_16_{m}_{b} = "
    case(f"recount_m{m}_b{b}",full+str(n),full+str(n+1))
case('restricted','(w16.map retained).sum = 140','(w16.map retained).sum = 148')
case('lost7','pairResponse V_A_16_7_0 (-5) 3 0 = 0','pairResponse V_A_16_7_0 5 3 0 = 0')
case('recover7','pairResponse V_A_16_7_0 (-5) 3 1 ≠ 0','pairResponse V_A_16_7_0 (-5) 3 1 = 0')
case('recover8','entry V_A_16_8_3 0 0 ≠ 0','entry V_A_16_8_3 0 0 = 0')
case('through16','size through16 = 220','size through16 = 222')
case('weight16','size w16 = 148','size w16 = 140')
case('loop','oriented 4 8 = true','oriented 4 9 = true')
case('bad_vertex','oriented 4 8 = true','oriented 4 32 = true')
case('swap_graphs','admissible g_4_3 = true','admissible {g_4_3 with graphs := g_4_1.graphs} = true')
case('swap_helicity','admissible g_4_3 = true','admissible {g_4_3 with general := g_4_1.general} = true')
case('false_admission','g_7_0.added.all (extraOK s_16_7_0) = true','g_7_0.added.all (restrictedOK s_16_7_0) = true')
case('drop_extra','admissible g_8_3 = true','admissible {g_8_3 with added := []} = true')
for col,file in [(1,'Controls'),(2,'Mutations')]:
    lines=['import Inputs','import Characters','open W16','set_option maxHeartbeats 6000000','set_option maxRecDepth 8192']
    info=[]
    for row in cases:
        lines.append('example : '+row[col]+' := by decide +kernel')
        info.append(f'{len(lines)}\t{row[0]}')
    (L/(file+'.lean')).write_text('\n'.join(lines)+'\n')
(L/'changes.tsv').write_text('\n'.join(info)+'\n')
