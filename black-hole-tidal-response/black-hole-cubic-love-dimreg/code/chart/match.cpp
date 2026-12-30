#include "fields.hpp"
#include "continuation.hpp"
Vec conv(const Vec& a,const Vec& b){
    Vec c(a.size());
    for(size_t i=0;i<c.size();i++)for(size_t j=0;j<=i;j++)c[i]+=a[j]*b[i-j];
    return c;
}
// Contract at the background. The independent single electric solve must
// have only U, A and C; reduce K0/N0 analytically to 1-z^2.
Vec contract(const map<int,const Mode*>& sources,int target,const Mode& test,int W,int count){
    int nodes=W/2+4;
    Vec result(count),high(count);
    for(int t=2;t<nodes+2;t++){
        int y=t*t;
        Geometry g((target+1)*count,t);g.bg(count);
        for(auto& [m,a]:sources)a->fill(g,m,count,t);
        Vec f[K0];for(auto& u:f)u.resize(count);
        Vec vol(count),ang(count),dil(count),stretch(count),expn(count);
        for(int n=0;n<count;n++){
            g.evaluate(target,n,count);
            for(size_t j=0;j<test.basis.size();j++){
                auto [i,l,r]=test.basis[j];
                if(!test.odd&&i>C)assert(test.rows[n][j].v>=3);
                f[i][n]+=test.rows[n][j]*power(t,l+r);
            }
            auto e=[&](int i,int offset=0)->Q{return n<offset?0:g.data[g.out[i]][target*count+n-offset];};
            stretch[n]=g.data[g.f[K0].v.id][n];expn[n]=g.data[g.exp0.id][n];
            if(test.odd){
                vol[n]=e(8)-e(8,2);
                ang[n]=(2-y)*e(10)-y*e(9);dil[n]=(2-y)*e(9)-y*e(10);
            }else{
                vol[n]=e(0)-e(0,2);ang[n]=2*(2-y)*e(4)-y*(e(3)+e(5));
                for(int d=0;d<=n;d++){
                    ang[n]+=stretch[d]*h*e(6,d);dil[n]+=stretch[d]*2*k*e(7,d);
                }
            }
        }
        Vec value(count);
        if(test.odd){
            Vec a=conv(vol,f[V]),b=conv(ang,f[B]),c=conv(dil,f[D]);
            for(int i=0;i<count;i++)value[i]=-a[i]-b[i]-c[i];
            value=conv(value,expn);
        }else{
            for(int i=0;i<count;i++)for(int j=0;j<=i;j++){
                int d=i-j;
                value[i]+=dil[j]*f[U][d]+(ang[j]-vol[j])*f[A][d]+((h+2)*vol[j]+h*ang[j])*f[C][d]/2;
            }
        }
        // Lagrange cardinal polynomial integrated against the beta measure.
        Vec p={1};
        for(int u=2;u<nodes+2;u++)if(u!=t){
            Vec b(p.size()+1);
            for(size_t j=0;j<p.size();j++){Q c=p[j]/(y-u*u);b[j]+= -c*(u*u);b[j+1]+=c;}
            p=std::move(b);
        }
        Q weight;for(int j=0;j<nodes;j++)weight+=p[j]*moment(j);
        for(int n=0;n<count;n++){
            result[n]+=weight*value[n];high[n]+=p.back()*value[n];
        }
    }
    for(auto& u:high)assert(u.v>=2);
    return result;
}
int main(){
    string labels;int gauge;
    while(cin>>labels>>gauge){
        istringstream stream(labels);string id[4];int W=0,charge=0;
        map<int,const Mode*> src;
        for(int i=0;i<4;i++){
            getline(stream,id[i],',');W+=id[i][1]-'0';charge+=stoi(id[i].substr(2));
            if(i<3)src[1<<i]=&field(id[i]);
        }
        assert(!charge);
        for(int i=0;i<3;i++)for(int j=0;j<i;j++){
            auto a=src.at(1<<j),b=src.at(1<<i);
            src[(1<<i)+(1<<j)]=&field(id[j]+"_"+id[i],a,b,a->odd==b->odd?gauge:0);
        }
        int N=W+1,count=N+6;
        const Mode& test=field(id[3]);
        Vec raw=contract(src,7,test,W,count),sub=raw;
        Q pp=-raw[N]/(W*h);
        string residues;
        map<int,Mode> physical;
        for(auto& [m,a]:src)physical.emplace(m,*a);
        physical.emplace(8,test);
        for(int mask:{3,5,6}){
            const auto& a=*src.at(mask);if(a.odd)continue;
            map<int,Vec> eta;
            for(size_t i=0;i<a.basis.size();i++)if(a.basis[i].field==T){
                auto m=a.basis[i];
                auto& row=eta[m.l+m.r];
                for(int n=0;n<count;n++)row.push_back(a.rows[n][i]);
            }
            if(!eta.size())continue;
            for(int n=0;n<count;n++){
                auto& c=eta.begin()->second[n];
                if(c.v>=0)continue;
                assert(c.v==-1&&n>=2&&a.w-n>=2);
                Q r=c.coeff(-1);int J=a.w-n;
                auto& tt=field("T"+to_string(J)+to_string(a.m));
                for(size_t i=0;i<tt.basis.size();i++)if(tt.basis[i].field==T){
                    auto m=tt.basis[i];
                    for(int j=n;j<count;j++)eta.at(m.l+m.r)[j]+= -r*tt.rows[j-n][i]/h;
                }
                for(size_t i=0;i<tt.basis.size();i++){
                    auto [f,l,b]=tt.basis[i];
                    for(size_t o=0;o<a.basis.size();o++){
                        auto [u,d,e]=a.basis[o];
                        if(f==u&&d==l&&e==b)for(int j=n;j<count;j++)
                            physical.at(mask).rows[j][o]+= -r*tt.rows[j-n][i]/h;
                    }
                }
                Vec v=contract({{1,&tt},{2,src.at(7-mask)}},3,test,W-n,count-n);
                for(int j=n;j<count;j++)sub[j]+= -r*v[j-n]/h;
                pp+=r*v[N-n]/((W-n)*h*h);
                if(!residues.empty())residues+=",";
                residues+="["+to_string(mask)+","+to_string(n)+","+to_string(J)+","+to_string(a.m)+",\""+r.str()+"\",\""+v[N-n].str(2)+"\"]";
            }
            for(auto& [j,row]:eta)for(auto& c:row)assert(c.v>=0);
        }
        Q H,Hraw;
        assert(sub[N].v>=1&&pp.v>=0&&raw[N].v>=1);
        for(int j=0;j<count;j++){
            assert(sub[j].v>=0&&raw[j].v>=0);
            if(j>=count-2)assert(sub[j].v>=1);
            if(j!=N){H+=sub[j].coeff(0)/(N-j);Hraw+=raw[j].coeff(0)/(N-j);}
        }
        int degree=continuation(physical,W,sub);
        cout<<"{\"degree\":"<<degree<<",\"legs\":\""<<labels<<"\",\"gauge\":"<<gauge<<",\"N\":"<<N<<",\"residues\":["<<residues<<"],\"I0\":[";
        for(int j=0;j<count;j++)cout<<(j?",":"")<<"\""<<sub[j].str()<<"\"";
        cout<<"],\"order\":"<<sub[N].cut<<",\"Iprime\":\""<<sub[N].str(1)<<"\",\"IprimeRaw\":\""<<raw[N].str(1)<<"\",\"raw\":\""<<((raw[N]/(W*h)-Hraw)/4).str()<<"\",\"horizon\":\""<<H.str()<<"\",\"point\":\""<<pp.str()<<"\",\"ms\":\""<<(-(H+pp)/4).str()<<"\"}"<<endl;
        cerr<<"completed "<<labels<<" "<<gauge<<" cpu "<<clock()/double(CLOCKS_PER_SEC)<<endl;
    }
}
