from modes import *
ctx.prec=int(sys.argv[1])
rows=[]
for arg in sys.argv[2:]:
    ep,x=arg.split(',')
    e=R(ep)
    a=(1+e**2).sqrt()
    w=1+C(R(x),R('.087'))*e
    E=C('2.54')-5*(w-1)
    def A(y):return angular(2,2,a*w,y,130)
    for _ in range(5):
        h=R(2)**-55
        E=(E-A(E)*h/(A(E+h)-A(E))).mid()
    row=include(2,2,a,w,E,'throat '+arg,112 if ctx.prec==256 else 165)
    row['scaled']=str(R(row['omega'].split(' + ')[1][:-1])/(a-1).sqrt())
    print('scaled',row['scaled'],flush=True)
    rows.append(row)
    emit('edge'+sys.argv[1],rows)
