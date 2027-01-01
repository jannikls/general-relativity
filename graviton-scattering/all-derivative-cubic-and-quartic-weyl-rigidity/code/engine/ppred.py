if not __debug__: raise SystemExit(90)
# On the flat pp-wave (exact, all jets of H): C.dC = p^2 H_ij h_ij in the gauge h_va = 0, for every h ; and Box on scalars = the Einstein operator G/(..).  Hence R + a (C.C)Box^r(C.C) reduces exactly.
import os,sys,io,contextlib; os.environ.update(FLAT='1',STATIC='1',PAR='1',TUNED='1'); sys.argv=['x']
with contextlib.redirect_stdout(io.StringIO()): exec(open('siklos.py').read())
Cup=up2([[[[Cl[a][b][c][d] for d in R] for c in R] for b in R] for a in R]); Cu4=[[[[psum(pm(pm(gu[a][m],gu[b][n]),Cup[m][n][c][d]) for m in R for n in R if gu[a][m] and gu[b][n]) for d in R] for c in R] for b in R] for a in R]
q=fsum(fm(Cu4[a][b][c][d],M1[a,b,c,d]) for a in R for b in R for c in R for d in R if Cu4[a][b][c][d]); show_=lambda A:{k:ps(f) for k,f in A.items()}
print('C.dC =',show_(q),'   (generators: 4 = (h_xx-h_yy)/2, 5 = h_xy; key = (generator, d_u, d_x, d_y, power of p))'); print('no constraint component, no trace:',{k[0] for k in q}=={4,5})
YY=psum(pm(Cu4[a][b][c][d],Cl[a][b][c][d]) for a in R for b in R for c in R for d in R); print('background C.C = 0:',not YY)
print('G, normalised to d_u:',{k:ps(f) for k,f in Gop.items()})
