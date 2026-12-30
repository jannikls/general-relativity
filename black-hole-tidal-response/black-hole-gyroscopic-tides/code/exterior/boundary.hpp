#include "radial.hpp"
F coeff(const Field& f,int v,int l,int i){
    auto it=f.numer.find({v,l});return it==f.numer.end()?F():expansion(it->second,i);
}
F symplecticConstant(const Field& t,const Field& a){
    int l=t.d,n=t.w+a.w+1;
    F value;
    for(int i=0;i<=n;i++)for(int j=0;j<=n-i;j++){
        int r=n-i-j;
        F p=t.w-i,q=a.w-j;
        auto at=[&](int v){return coeff(t,v,l,i);};
        auto aa=[&](int v){return coeff(a,v,l,j);};
        if(t.odd){
            F e=r==0?1:4*r*(r%2?-1:1);
            value+=l*(l+1)*e*(q-p)*at(Axial)*aa(Axial);
        }else{
            F k=(r==0)-(r==2),z=(r==1),one=(r==0);
            F bt=at(Size)-at(Lapse),ba=aa(Size)-aa(Lapse);
            value+=4*k*(q-p)*at(Phi)*aa(Phi)-4*z*(bt*aa(Phi)-ba*at(Phi))
                 +2*one*(bt*aa(Size)-ba*at(Size))+k*(p-q)*at(Size)*aa(Size);
        }
    }
    return value*norm2(l,t.m);
}
Triple fullFlux(const Bundle& u,F z,int n){
    auto data=evaluate(u,z);Triple sum={};
    for(int p=0;p<10;p++){
        auto v=assemble<16>(u,data,p);
        Einstein<16> g(v,z,sphere[p].x,false);
        SP(i)sum[i].mac(g.omega(2<<((i+1)%3),2<<((i+2)%3)),sphere[p].w);
    }
    for(auto& c:sum)c=c/powr(z,n);
    return sum;
}
F response(const vector<string>& in,int i){
    auto s=in;auto test=s[i];s.erase(s.begin()+i);
    F h=symplecticConstant(solve4({test}),solve4(s));
    s.push_back(test);auto key=name(s,',');
    F pp=point.at(key),r=-(pp+h)/4;
    cout<<"reading "<<key<<" "<<h<<" "<<pp<<" "<<r<<endl;
    return r;
}
F leading(const Field& f,int v,int l,int pole){
    auto it=f.numer.find({v,l});if(it==f.numer.end())return 0;
    F a,b,c;int j=0;
    for(auto& q:it->second){a+=q;b+=j*q;c+=j*(j-1)*q;j++;}
    insist(!a,"double horizon pole "+to_string(v));
    if(pole)return -b/4;
    insist(!b,"single horizon pole "+to_string(v));
    return c/8;
}
array<F,6> edgeSample(const Bundle& u,F z){
    auto data=evaluate(u,z);array<F,6> sum={};
    for(int p=0;p<10;p++){
        auto v=assemble<16>(u,data,p);
        Einstein<16> g(v,z,sphere[p].x,true);
        SP(i){
            const auto& t=*u.at(2<<i);int l=t.d;
            auto b=project(g,15-(2<<i),l,-t.m,p,t.odd,false);
            sum[i].mac(g.omega(2<<((i+1)%3),2<<((i+2)%3)),sphere[p].w);
            sum[i+3].mac((t.odd?F(1):1-z)*b.back(),sphere[p].w);
        }
    }
    return sum;
}
Triple atEdge(const Bundle& all){
    Bundle u;for(auto [m,f]:all)if(__builtin_popcount(m)<=2)u[m]=f;
    const int count=24;
    Row nodes;vector<array<F,6>> values;
    for(int j=0;j<count;j++){
        F z=sample(j);
        auto v=edgeSample(u,z);for(auto& x:v)x=x*powr(1+z,8);
        nodes.push_back(z);values.push_back(v);
    }
    array<F,6> limits={};
    array<F,6> top={};
    for(int j=0;j<count;j++){
        Row c=coefficients(nodes,j);F weight;for(auto& a:c)weight+=a;
        for(int i=0;i<6;i++){
            limits[i]+=weight*values[j][i]/256;
            top[i].mac(c.back(),values[j][i]);
        }
    }
    Triple h,known,flux;
    SP(i){
        const auto& t=*u.at(2<<i);const auto& a=*all.at(15-(2<<i));int l=t.d;
        F n=norm2(l,t.m),lam=l*(l+1);
        F b=leading(t,t.odd?Axial:Size,l,0);
        h[i]=t.odd?4*lam*b*limits[i+3]/(lam-2):-4*b*limits[i+3];
        known[i]=t.odd?-lam*n*b*leading(a,Axial,l,1)/4:
              2*n*b*(leading(a,Lapse,l,0)-2*leading(a,Phi,l,0));
        insist(!top[i]&&!top[i+3],"edge interpolation");
        insist(h[i]==known[i],"local vs global boundary term");
        cout<<"edge "<<i<<" "<<limits[i]<<" "<<limits[i+3]<<" "<<b<<" "<<h[i]<<" "<<known[i]<<endl;
    }
    SP(i)flux[i]=limits[i]+h[(i+1)%3]-h[(i+2)%3];
    return flux;
}
