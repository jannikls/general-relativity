"""Instrument the supplied exterior solver. Print each channel separately."""
import sys
src=open('arbcorner.py').read().split('if __name__')[0]
src=src.replace('ctx.prec=640','ctx.prec='+sys.argv[1])
if int(sys.argv[1])>=1024:src=src.replace('return mid(sA),mid(sK),mid(sB),mid(sZ)','return sA,sK,sB,sZ')
idx=src.index('    tr=arb(0)')
exec(src[:idx]+'''
    # incident K1, final l=2 pair
    hcol=n2
    amp=(abs(Ji[0,hcol])**2/4+Q2*abs(Ji[n2+1,hcol])**2)/Q2
    x=w/d-m*a/d
    scale=fp*ifi*q/w/(d**8*(w/d)**3*x*(1+x*x))
    print("d",d.str(8),"m",m,"alpha",al,"sigma",s,"hi",hi,"bits",ctx.prec,"mix", (amp*scale/((a/d)**2*(4-m*m))).str(13),"dip", (abs(Ji[n2,hcol])**2*scale/(4+x*x)).str(13),flush=True)
''')
gamma_trace(sys.argv[2],sys.argv[3],int(sys.argv[4]),sys.argv[5],int(sys.argv[6]),int(sys.argv[7]))
