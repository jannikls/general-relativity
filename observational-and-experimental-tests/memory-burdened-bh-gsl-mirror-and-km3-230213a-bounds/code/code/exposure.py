if not __debug__: raise SystemExit("run without -O")
import numpy as np
from scipy.special import erfc,ndtri
pi=np.pi
def tab(name):return np.loadtxt('data/'+name+'.txt').T
def val(name,e):
 x,y=tab(name);return np.interp(e,x,y,left=0,right=0)
def X(name,e):
 if name.endswith('lim'):
    return 2.44*e/np.log(10)/np.where(val(name,e)>0,val(name,e),np.inf)
 return 4*pi*86400*{'KM':335,'KMfig':335,'IC12':4605,'IC9fig':3142.5,'AUG':18*365.25}[name]*val(name,e)
E0,E1=7.2e7,2.6e9
def model(e):
 return np.array([X('KM',e),X('IC12',e),X('AUG',e),X('IC9lim',e)*70/31.21,X('AUGlim',e)*76.333333333*1.005/58.57])
if __name__=='__main__':
 E=np.geomspace(E0,E1,100001)
 F=5.8e-8/E**2
 for n in ('KM','KMfig','IC12','IC9fig','AUG','IC9lim','AUGlim'):
    print(n,np.trapezoid(F*X(n,E),E),'area at 220 PeV',val(n,2.2e8))
 K,I,A,B,C=model(E)
 for label,O in [('IC12',I),('direct',I+A),('proxy scan',B+C),('proxy cert',X('IC9lim',E)*2.243+X('AUGlim',E)*1.31),('9 lim raw',X('IC9lim',E)+X('AUGlim',E)),('9 fig',X('IC9fig',E)+A)]:
    w=K/(K+O)
    for tag,a in [('E^-2',np.trapezoid(F*K,E)/np.trapezoid(F*(K+O),E)),('best',max(w))]:
        print(label,tag,'w,pmax,z1,PGp,zPG',a,a/np.e,-ndtri(a),erfc(np.sqrt(-np.log(a))),-ndtri(erfc(np.sqrt(-np.log(a)))),'best GeV',E[w.argmax()])
