from analyze import root,np,read,fit
assert __debug__
def series(base,w,n,dt,c=14,q=1):
    return read(base/f'w{w}_n{n}_c{c}_q{q}_dt{dt}.csv')
def signed_checks(d,w,n,case):
    for col in ('projection','center_curl'):
        z=d[col][d['t']>=1600]
        changes=np.count_nonzero(z[1:]*z[:-1]<0)
        drops=np.count_nonzero(np.diff(abs(z))<0)
        slope,err,gain=fit(d,col,1600,8000)
        print('signed',case,w,n,col,changes,drops,'%.9g %.9g %.9g'%(slope,err,gain))
        assert len(z)==801
        if case=='free':
            assert changes>0 and drops>0 and gain<0
        else:
            assert changes==drops==0 and np.all(z<0) and np.all(np.diff(z)<0)
            assert err<.015 and gain>(18 if w==10 else 12)
def main():
    total=0
    for series_name in ['series','long','free','high']:
        for p in (root/series_name/'data/release').glob('*.csv'):
            assert p.read_bytes()==(p.parent.parent/'san'/p.name).read_bytes()
            total+=1
    assert total==57
    print('57 paired trace comparisons passed')
    for p in root.rglob('*.csv'):read(p)
    base=root/'series/data/release'
    print('sigma N dt curl_rate shear_rate log_gain_curl log_gain_shear relative_constraint')
    for w in [0,1,3,10,30]:
        estimates=[]
        for n in [16,24,32]:
            values=[]
            for dt in [2,1,.5]:
                d=series(base,w,n,dt)
                local=series(root/'data/release',w,n,dt)
                pair=[]
                for var in ['curl','shear']:
                    rate,err,delta=fit(d,var)
                    assert .0017<rate<.0036 and err<.25 and delta>2.7
                    assert abs(fit(local,var)[0]-rate)<1.e-10
                    pair.append((rate,delta))
                constraint=d['constraint'][-1]/d['Gnorm'][-1]
                assert constraint<1.e-4
                print(w/1000,n,dt,*['%.9g'%x for x in (*[z[0] for z in pair],*[z[1] for z in pair],constraint)])
                values.append([a[0] for a in pair])
            span=np.max(np.ptp(values,axis=0))
            if w==30 and n==16:
                print('WARNING time-step spread on coarse hot shear',format(span,'.6g'))
                assert span<3.1e-5
            else:
                assert span<1.e-5
            estimates.append(values[2])
        dif=np.abs(np.diff(estimates,axis=0))
        assert np.all(dif[1]<dif[0])
    for n in [64,128,256]:
        for dt in [2,1,.5]:
            d=series(root/'high/data/release',0,n,dt,90)
            r=fit(d,'center_curl')[0]
            print('cold point',n,dt,'%.11g'%r)
            assert abs(r-.003580490139109075)<1.5e-6
    for case,w in [('long',10),('long',30),('free',10)]:
        d=series(root/case/'data/release',w,32,1,5)
        signed_checks(d,w,32,case)
        for k in ['curl','shear','core34','core34shear']:
            slope,err,gain=fit(d,k,1600,8000)
            print(case,w,k,'%.9g %.9g %.9g'%(slope,err,gain))
            if case=='free': assert gain<-2
            else: assert gain>(18 if w==10 else 12) and err<.035
    for w in [0,1,3,10,30]:
        d=[series(root/'data/short',w,32,t) for t in (1/32,1/64,1/128)]
        for col in ('curl','shear'):
            v=[np.linalg.norm(a[col]-b[col])/np.linalg.norm(b[col]) for a,b in zip(d,d[1:])]
            print('short',w,col,*['%.7g'%x for x in v])
            assert v[1]<v[0]
            early=[series(root/'data/initial',w,32,t) for t in (1/256,1/512,1/1024)]
            v=[np.linalg.norm(a[col]-b[col])/np.linalg.norm(b[col]) for a,b in zip(early,early[1:])]
            assert 3.98 < v[0]/v[1] < 4.02
            print('initial',w,col,*['%.7g'%x for x in v])
    for n in [48,64]:
        d=series(root/'data/longer',10,n,1,5)
        signed_checks(d,10,n,'longer')
        for k in ['curl','shear']:
            slope,err,gain=fit(d,k,1600,8000)
            print('longer',n,k,'%.9g %.9g %.9g'%(slope,err,gain))
            assert 18<gain<19 and err<.01
    for dt in (2,1,.5):
        d=series(base,30,16,dt)
        z=d['projection'][d['t']>=1600]
        print('coarse hot projection sign changes',dt,np.count_nonzero(z[1:]*z[:-1]<0))
    print('PASS')
if __name__=='__main__':main()
