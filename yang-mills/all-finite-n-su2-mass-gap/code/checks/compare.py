"""Input projection and comparison of the two numerical methods."""
import re, hashlib, hosts
root=src=hosts.ROOT
def inputs():
    files={p:(src/'cert'/p).read_bytes() for p in ['witnesses','trials']}
    files['paper.tex']=b''.join(b for b in (src/'manuscript.tex').read_bytes().splitlines(True) if re.match(rb'^\$[0-9]+m_',b))
    for p in ['axis.py','two.py','contacts.py','independent.cpp','bounds.py']:
        files[p]=(root/'checks'/p).read_bytes()
    return files
sha=lambda b:hashlib.sha256(b).hexdigest()
def commands(h):
    commands=['python3 -B axis.py']
    commands+=['python3 -B contacts.py','python3 -B bounds.py','python3 -B two.py']
    for flags in ['-O2','-O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -ftrapv']:
        inc=' -isystem /opt/homebrew/include -L/opt/homebrew/lib' if h=='studio' else ''
        commands+=['clang++ -std=c++20 -Wall -Wextra -Werror '+flags+inc+' independent.cpp -o check -lflint -lmpfr -lgmpxx -lgmp','./check 256','./check 512']
    return commands
def numeric(receipt,submitted):
    hosts.validate(submitted,(src/"evidence/gap.log").read_bytes())
    assert set(receipt)==set(submitted)=={'studio','hetzner2','hetzner3'}
    common=None
    for host,rec in receipt.items():
        assert rec['host'][:2]==submitted[host]['host'].splitlines()[:2]
        assert rec['host'][3]==submitted[host]['host'].splitlines()[2]
        assert rec["removed"] is True
        assert rec['inputs']=={p:sha(b) for p,b in inputs().items()}
        assert [c for c,_ in rec['outputs']]==commands(host)
        bodies=[]
        ax,cart,tail,disk=[t for _,t in rec['outputs'][:4]]
        assert '124 Cartesian checks, 40 colour designs, 140 Fischer contractions' in cart
        assert '[(6, 6), (21, 21), (45, 55)]' in cart
        assert 'Sturm variations 3 3' in tail and '263/250 1163/1000 1289/1000 odd 1671/1000' in tail
        assert disk.splitlines()[:6]==['disk 0 28 225 3','disk test 21107036 negative',
            'disk test 21107032 negative','disk 1 42 462 2','disk test 33548535 negative','disk 2 16 64 1']
        assert disk.splitlines()[6]=='disk gap 12441455 12441503 10000000 5a29e8ae2a900309bc24f6fe5104d9aa14208afeeaeddf273edb3f173c5beabd'
        for cmd,t in rec['outputs'][4:]:
            if cmd.startswith('clang++'):
                assert not t
                continue
            hdr,b=t.split('\n',1)
            assert 'FLINT '+hdr==submitted[host]['flint']+' '+cmd.split()[-1]
            bodies.append(b)
        assert len(bodies)==4 and len(set(bodies))==1
        curr=ax,cart,tail,disk,bodies[0]
        if common is None:common=curr
        assert common==curr
    ax,cart,tail,disk,body=common
    assert ax.splitlines()[-1]=='matrices 200 c7aeb859f6d04ca860d0445939bef39f9962edce4702409380fb9c021fac3685'
    for i,ratio in enumerate(['377058622658823/40960000000000000','218695199635898059/25920000000000000000']):
        assert ax.splitlines()[i].startswith('tail '+str(i)+' Bernstein minimum '+ratio+' coefficients ')
    lines=body.splitlines()
    assert lines[:3]==['seam 0 margin>0.008','seam 1 margin>0.008','tail cells 512']
    assert lines[-2:]==['determinants 200 540','determinants 6 16']
    assert 'basic N3 63653521080633' in lines and 'exact N5 room left 983/2000000' in lines
    nodes=[l.split() for l in lines if l.startswith('sturm ')]
    traces=[l.split() for l in lines if l.startswith('trace ')]
    data=[list(map(int,l.split())) for l in (src/'cert/trials').read_text().splitlines()]
    orig=[l.split() for l in (src/'evidence/gap.log').read_text().splitlines()]
    assert len(nodes)==205 and len(traces)==59 and len(lines)==271
    for idx,l in enumerate(nodes):
        m,j,e,a,s,b,t=map(int,l[1:])
        assert [m,j,e]==data[idx] and [a,b]==[j,j+1] and 0<min(s,t)<=max(s,t)<=80
        assert l[1:5]==orig[idx][1:5] and l[6]==orig[idx][6]
    forms=[l.split() for l in ax.splitlines() if l.startswith('forms ')]
    assert len(forms)==59 and len((src/'cert/witnesses').read_text().splitlines())==279
    slacks=[]
    for i,l in enumerate(traces,2):
        r=data[204+i];old=orig[204+i]
        n,w,x,g,d,q,s,t,u,a,b=r
        assert n==i==int(l[1]) and l[1:3]==old[1:3]
        assert int(l[2])==x+g==(1139 if n==2 else 1100 if n<=28 else 1112 if n<=39 else 1121)
        f=forms[n-2]
        assert f[1]==l[1] and f[2:-3]+([] if u else ['0'])+f[-3:]==old[7:]
        assert list(map(int,f[-3:]))==[1,a,b]
        v=list(map(int,l[3:]))
        assert len(v)==(3 if n==2 else 4)
        # Compare integer log fields only. The interval work ran over SSH.
        assert all(abs(y-10000*int(k))+1<=10000 for y,k in zip(v,old[3:]))
        slacks.append((min(v[:3])-(x+d)*10**11,i))
        if n>2:assert v[3]-1>x*10**11
    assert sorted(slacks)[0]==(49150000000,5) and sorted(slacks)[1][0]>49200000000
    print('12 independent bodies agree with all 410 labels, 59 rows and 235 offsets.')
    print('540 leading determinants, 16 extra disk determinants and 512 tail cells. Body',sha(body.encode()))
    return common
