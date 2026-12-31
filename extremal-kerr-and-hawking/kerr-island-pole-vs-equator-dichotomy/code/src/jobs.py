# Direct knots surrounding both transitions. Include the two disputed scalar spins.
import itertools
groups={'g':([4],.855,.8404),'p':([2],.9184,.9083),'pg':([2,4],.8728,.858),'light':([1,2,4],.897,.882),'all':([0,1,2,4],.9315,.921),'s':([0],.9488,.9429)}
knots=set()
for fields,a,b in groups.values():
 for h in fields:
  for c in (a,b):
   for j in range(-4,5):knots.add((round(c+j*.0006,6),h))
for a in [.5,.85,.8718,.8727,.8737,.9,.95]:
 for h in [0,1,2,4]:knots.add((a,h))
for a,h in sorted(knots):print(a,h,14,12,'main')
for a in [.855,.8727,.897,.9184,.9315,.9488]:
 for h in [0,1,2,4]:print(a,h,18,16,'fine')
for a in [.0,.05,.1,.15,.2,.25,.3,.35,.4,.45,.5,.55,.6,.65,.7,.75,.8,.825,.85,.875,.9,.92,.94,.96,.97,.98,.99,.995,.998,.999,.9999]:
 for h in [0,1,2,4]:print(a,h,12,10,'page')
