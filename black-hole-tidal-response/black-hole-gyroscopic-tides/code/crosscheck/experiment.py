"""Generate alternate metric experiments in memory from the sealed metric code."""
from pathlib import Path
base=Path('../metric')
def make():
    s=(base/'refine.cpp').read_text()
    d=(base/'dynamic.cpp').read_text()
    def sub(s,a,b):
        assert s.count(a)==1,a
        return s.replace(a,b)
    def span(s,a,b,new):
        i=s.index(a)
        return s[:i]+new+s[s.index(b,i):]
    s=sub(s,'struct Curvature{','#include "curvature.hpp"\nstruct Curvature{')
    s=span(s,'        CO(i)for(int j=0;j<=i;j++){\n            CO(k)if(k!=i)','        if(flux){',
        '        christoffelRicci(g,inv,gam,ric);\n')
    s=span(s,'            CO(i)CO(j){\n                D[i][j]=root','        }\n    }\n    Q current',
        '            CO(i)CO(j)D[i][j]=root*inv[i][j];\n            symTrace(C,gam);\n')
    s=span(s,'    angles={{','    Vec xs;','    for(int j=1;j<=(high?19:12);++j)angles.emplace_back(j,high?29:17);\n')
    s=sub(s,'high?44:38','high?46:40')
    s=sub(s,'(i/2+1),26','(i/2+1),31')
    s=sub(s,'Q(3*i-7,13)','Q(5*i+2,17)')
    s=sub(s,'    cout<<"verified "', '''    if(!high){
        pinQ=true;
        for(Q q:{Q(512,105),Q(-1024,105),Q(256,75),Q(-5,7)})
        for(Q p:{Q(0),Q(1),Q(48,5),Q(-11,3)}){
            pinValue=q; pole=p; cout<<"probe "<<q<<" "<<p<<endl;
            Run r(true,1); r.edge({"J10","E20","E22","B3-2"});
        }
    }
    cout<<"verified "''')
    d=span(d,'        CO(i)CO(j){\n            // direct contracted','        if(!radial)return;',
        '''        christoffelRicci(g,inv,con,Ric);
        CO(i)CO(j)D[i][j]=g[1][1].a*S(Q(4)/g[1][1].a.c[0])*inv[i][j];
        symTrace(C,con);
''')
    d=span(d,'            Cp[i][j]=conp','    }\n    Vec current','        }\n        symTrace(Cp,conp);\n')
    d=sub(d,'j<=18;j++)nodes.emplace_back(j,23)','j<=21;j++)nodes.emplace_back(j,29)')
    d=sub(d,'Node off(7,11)','Node off(13,19)')
    d=sub(d,'Q(11-3*a,13)','Q(13*a-17,19)')
    d=sub(d,'    Vec total(3);','    Vec total(3); Ball ball[3];')
    d=sub(d,'        auto f=Space(Cut(p,u).g).current();','''        Space sp(Cut(p,u).g);
        auto f=sp.current();
        LOOP(i,3){
            int j=1<<((i+1)%3), k=1<<((i+2)%3);
            Ball term;
            LOOP(a,16)if((a&j)&&!(a&k))CO(b)CO(c){
                term.acc(sp.D[b][c].c[a],sp.C[b][c].c[15-a],false);
                term.acc(sp.C[b][c].c[a],sp.D[b][c].c[15-a],true);
            }
            ball[i]+=Ball(p.w)*term;
        }''')
    d=sub(d,'    if(vary)return total;','    LOOP(i,3)ball[i].verify(total[i]);\n    if(vary)return total;')
    d=sub(d,'vacuum18','vacuum21')
    d=sub(d,'    flint_cleanup_master();','    assert(counted==72); cout<<"verified "<<counted<<endl;\n    flint_cleanup_master();')
    return {'bulk.cpp':s.encode(),'dynamic.cpp':d.encode(),'curvature.hpp':Path('curvature.hpp').read_bytes(),
            **{x:(base/x).read_bytes() for x in ('low','high','enclose.hpp')}}
