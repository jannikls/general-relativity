"""r+=1. Input x=r-, c=rc, f=a^2/(a^2+Q^2), b=mu^2/h. w=-i*s*kc."""
if not __debug__: raise RuntimeError("no optimization")
def geometry(x,c,f,half):
    d=x+1+c
    A=(d*d+x*x+1+c*c)/2
    B=x*c*d
    aa=2*f*B/(A+(A*A+4*f*B)**half)
    h=1/(A+aa)
    M=h*((x+1)*(x+c)*(1+c))/2
    kp=h*(1-x)*(c-1)*(1+d)/(2*(1+aa))
    kc=h*(c-x)*(c-1)*(c+d)/(2*(c*c+aa))
    km=h*(1-x)*(c-x)*(x+d)/(2*(x*x+aa))
    return d,aa,h,M,kp,kc,km

def radial(x,c,d,aa,h,b,sig,im,L):
    # sig=i*w, im=i*m*a*Xi
    v=1-x
    t=1-c
    l=1+d
    Y=[-h*v*t*l,-h*(v*t+v*l+t*l),-h*(v+t+l),-h]
    I=[sig*(1+aa)-im,2*sig,sig,0*sig]
    F=2*I[0]/Y[0]
    W=[I[i]-F*Y[i] for i in range(4)]
    P=[(i+1)*Y[i]+2*W[i] for i in range(4)]
    V=[(i+1)*W[i+1]-F*(I[i+1]+W[i+1]) for i in range(3)]
    V[0]-=L+b*h
    V[1]-=2*b*h
    V[2]-=b*h
    return Y,P,V

def angular(aa,h,b,aw,m,L,ii,half):
    al=aa*h
    t=-ii*al**half*(aw-m*al)
    v=t-abs(m)
    l=-t-abs(m)*al
    j=aw-m*(1+al)
    q=-j*j
    return al,2*(al-1+v),-4*al+2*l,L+v+q,3*l+v*v+2*j*aw-q*(al-1)-b*al
