"""Refine time at fixed fine space. Out-of-sample inversion using independently generated tables."""
from independent_pde import run, inverse, np, csv
np.set_printoptions(precision=12)
fine,y,p=run(3,768,256,1)
with open('fine.csv','w',newline='') as fp:
    writer=csv.DictWriter(fp,fieldnames=fine[0])
    writer.writeheader(); writer.writerows(fine)
with open('replay/branches.csv') as fp:
    vals=[float(r['Tyy']) for r in csv.DictReader(fp) if r['n']=='3' and r['branch']!='sc' and float(r['t'])>=12]
inverse(y,np.vstack((np.zeros(4),np.array(vals).reshape(-1,4))),p)
assert abs(fine[-1]['B']-.98775202874)<1e-9 and abs(fine[-1]['Kratio']-3.39658967)<1e-6
print('PASS')
# Keep the independent dictionary so predictions can also be inspected without time stepping.
np.savetxt('dictionary.csv',np.column_stack([np.arange(12,97,12),y[1:]]),
           delimiter=',',comments='',header='t,T0,T1,T2,T3')
