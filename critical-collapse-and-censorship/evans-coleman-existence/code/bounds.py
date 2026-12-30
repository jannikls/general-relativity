"""Decision bounds for the printed margins. Parse interval output without binary floats."""
import re
from flint import arb as R,ctx
def vals(line):return list(map(R,re.findall(r'\[[^][,]+\]',line)))
def rows(text,key):return [l for l in text.splitlines() if l.startswith(key)]
def single(text,key):
    line,=rows(text,key)
    return line
def integer(text):
    ctx.prec=512
    a=rows(text,'disk ')
    assert len(a)==28
    for i,line in enumerate(a):
        assert int(line.split()[1])==i
        assert R(line.split(' rate ')[1].split(' image ')[0])<R('.209')
        assert R(line.split(' image ')[1])<R('1.390e-75')
    l=single(text,'matching Z ')
    assert R(l.split(' Z ')[1].split(' Y/r ')[0])<R('1.27e-7')
    assert R(l.split(' Y/r ')[1])<R('.000266')
    l=single(text,'D ')
    assert abs(R(l[2:].split(' ys ')[0])-R('17.8026465555112870382344321135513712860599396'))<R('5e-44')
    assert abs(R(l.split(' ys ')[1].split(' sonic a ')[0])-R('0.653945480913159597018763842393183055678340223'))<R('3e-46')
def profile(text):
    ctx.prec=512
    assert vals(single(text,'short '))[0]<R('4.837e-21')
    parts=text.split('BEGIN ')
    assert len(parts)==3
    for k,data in zip((256,512),parts[1:]):
        assert data.startswith(str(k)+'\n') and 'PASS independent '+str(k) in data
        disks=[vals(l) for l in rows(data,'disk ')]
        assert len(disks)==28 and all(x<R('2.748e-78') and y<R('.4') for x,y in disks)
        assert all(disks[j][0]<disks[16][0] for j in range(28) if j!=16)
        z,y,r=vals(single(data,'shoot '))
        assert z<R('1.36e-11') and y<R('.089') and r<R('2.748e-78')
        D,ys=vals(single(data,'observables '))
        assert abs(D-R('17.80264655551128703823443211355137128606'))<R('5e-39')
        assert abs(ys-R('0.65394548091315959701876384239318305568'))<R('5e-39')
        assert vals(single(data,'geometry '))[0]>R('.026')
        assert vals(single(data,'exterior '))[2]>R('.0044')
        assert vals(single(data,'forced y3 lower '))[0]>R('.02043')
        assert vals(single(data,'Riccati 8203 16 '))[0]<R('5.937')
        assert vals(single(data,'axial maximum '))[0]<R('-2.73e-7')
        assert all(vals(l)[0]<-3 for l in rows(data,'sonic pivot '))
        a,b=vals(single(data,'physical root signs '))
        assert R('-9e-50')<a<R('-8.98e-50') and R('8.10e-50')<b<R('8.12e-50')
        assert abs(vals(single(data,'gamma '))[0]-R('0.35580192244308086478778287012628850042'))<R('5e-39')
def recorded(path):
    ctx.prec=512
    read=lambda name:(path/(name+'.txt')).read_text()
    profile(read('independent'))
    assert vals(single(read('initial'),'summary 0 2560 10528 '))[0]<R('6.941e-9')
    a=read('rectangles')
    for key,bound in [('independent majorant ','1.44e99'),('uniform ','2e-11')]:
        lines=rows(a,key)
        assert len(lines)==2 and all(abs(vals(l)[0])<R(bound) for l in lines)
    assert a.count('rectangle 5 6 winding 2 leaves 178')==a.count('rectangle 1.05 7.8 winding 1 leaves 176')==2
    for prec in (256,512):
        assert 'PASS growth %d 8900 8450 metric generator 885 leaves'%prec in read('growth')
    for l in rows(read('recount'),'PASS '):
        if l.split()[3]=='6077' and ' physical ' in l:
            assert R(l.split(' error ')[1].split(' uniform ')[0])<R('4.46e-8')
    print('PASS printed parameter, sign, transfer, tail, flux and contour bounds')

