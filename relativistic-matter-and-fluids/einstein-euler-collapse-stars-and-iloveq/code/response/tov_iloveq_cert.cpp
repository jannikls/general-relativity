// Validated power-series continuation in a rescaled enthalpy coordinate.
#include <grproof/ode_taylor.hpp>
#include <grproof/heun_leaver.hpp>
#include <iostream>
using namespace grproof;
using A=Arb;
template<class T> using Vec=std::vector<T>;
constexpr int P=124;
struct Node {
    char op;
    int a,b;
    ArbPoly p;
    A norm,err;
    Node(char o,int i,int j,A x):op(o),a(i),b(j){
        arb_poly_fit_length(p.v,P+1);
        _arb_vec_zero(p.v->coeffs,P+1);
        arb_set(p.v->coeffs,x.v);
    }
    arb_ptr c(){return p.v->coeffs;}
    A get(int k){ A x; arb_set(x.v,c()+k); return x; }
    void put(int k,A x){arb_set(c()+k,x.v);}
};
static Vec<Node> tape;
struct Expr {
    int id;
    Expr(char op,int a,int b,A c=0):id(tape.size()){tape.emplace_back(op,a,b,c);}
    Expr(A a):Expr('c',0,0,a){}
    Expr(int a):Expr(A(a)){}
    Node& node()const{return tape[id];}
    friend Expr operator+(Expr a,Expr b){return {'+',a.id,b.id};}
    friend Expr operator-(Expr a,Expr b){return {'-',a.id,b.id};}
    friend Expr operator-(Expr a){return 0-a;}
    friend Expr operator*(Expr a,Expr b){return {'*',a.id,b.id};}
    friend Expr operator/(Expr a,Expr b){return {'/',a.id,b.id};}
};
void coeff(int k){
    for(auto &z:tape){
        auto a=tape[z.a].c(), b=tape[z.b].c(), c=z.c();
        switch(z.op){
        case '+':arb_add(c+k,a+k,b+k,precision);break;
        case '-':arb_sub(c+k,a+k,b+k,precision);break;
        case '*':arb_dot(c+k,nullptr,0,a,1,b+k,-1,k+1,precision);break;
        case '/':
            require(!arb_contains_zero(b),"divisor");
            arb_dot(c+k,a+k,1,c,1,b+k,-1,k,precision);
            arb_div(c+k,c+k,b,precision);break;
        }
    }
}
A norm1(arb_srcptr p,int n){
    A s,t;
    for(int i=0;i<n;++i){
        arb_abs(t.v,p+i);
        arb_add(s.v,s.v,t.v,precision);
    }
    return upper(s);
}
// Tail after degree P in the unit-disk Wiener algebra.
void bound(){
    ArbPoly tmp;
    for(auto &z:tape){
        auto &a=tape[z.a], &b=tape[z.b];
        _arb_poly_set_length(z.p.v,P+1);
        _arb_poly_normalise(z.p.v);
        z.norm=norm1(z.c(),P+1);
        if(z.op=='+'||z.op=='-') z.err=a.err+b.err;
        if(z.op!='*' && z.op!='/') continue;
        bool div=z.op=='/';
        arb_poly_mul(tmp.v,div?z.p.v:a.p.v,b.p.v,precision);
        A high=tmp.v->length>P+1?norm1(tmp.v->coeffs+P+1,tmp.v->length-P-1):A(0);
        if(div){
            A gap=abs(b.get(0))-norm1(b.c()+1,P)-b.err;
            require(gap>0,"series inverse");
            z.err=upper((high+a.err+z.norm*b.err)/gap);
        } else z.err=upper(high+(a.norm+a.err)*b.err+b.norm*a.err);
    }
}
template<class F> Vec<A> step(F fun,A x,A h,const Vec<A>&base){
    tape.clear();
    int m=base.size();
    bool origin=arb_is_zero(x.v);
    Expr t(x); t.node().put(1,h);
    Vec<Expr> y(base.begin(),base.end());
    auto rhs=fun(t,y);
    if(!origin)for(auto &z:rhs)z=z*Expr(h)/t;
    ArbMat j(m,m);
    if(origin){
        Vec<Jet> seed(base.begin(),base.end());
        for(int i=0;i<m;i++){
            seed[i].c.push_back(1);
            auto v=fun(Jet(x),seed);
            for(int r=0;r<m;r++){
                require(v[r].at(0).contains_zero(),"incompatible centre");
                j.set(r,i,v[r].at(1));
            }
            seed[i].c.pop_back();
        }
    }
    coeff(0);
    for(int k=1;k<=P;k++){
        if(origin){
            coeff(k);
            ArbMat b(m,1),c(m,1),mat(m,m);
            for(int r=0;r<m;r++){
                b.set(r,0,rhs[r].node().get(k));
                for(int i=0;i<m;i++)mat.set(r,i,A(r==i?k:0)-j(r,i));
            }
            require(arb_mat_solve(c.v,mat.v,b.v,precision),"centre recurrence");
            for(int i=0;i<m;i++) y[i].node().put(k,c(i,0));
        }else for(int i=0;i<m;i++)y[i].node().put(k,rhs[i].node().get(k-1)/k);
        coeff(k);
    }
    A tol("1e-96");
    for(auto z:y)z.node().err=tol;
    if(m==3)y[2].node().err=100*tol;
    bound();
    Vec<A> res;
    for(int i=0;i<m;i++){
        auto &z=rhs[i].node();
        A need=(z.err+(origin?A(0):abs(z.get(P))))/(P+1);
        require(need<y[i].node().err,"tail");
        A v;
        arb_poly_evaluate(v.v,y[i].node().p.v,A(1).v,precision);
        res.push_back(inflate(v,y[i].node().err));
    }
    return res;
}
template<class F> Vec<A> solve(F fun,Vec<A> y){
    A t=0,h=A(1)/32;
    while(t<1){
        if(t+h>1)h=1-t;
        try{
            y=step(fun,t,h,y);
            t=t+h;
            if(h<A(1)/8) h=h*2;
        }catch(const std::domain_error& e){
            h=h/2;
            if(h<A(1)/4096){std::cerr<<t.str()<<" "<<e.what()<<"\n";throw;}
        }
    }
    return y;
}
A logarithm(A x){A y;arb_log(y.v,x.v,precision);return y;}
A love(A c,A y){
    A f=1-2*c, b=2-y+2*c*(y-1);
    return 8*power(c,5)*f*f*b/5/(2*c*(6-3*y+3*c*(5*y-8))
        +4*power(c,3)*(13-11*y+c*(3*y-2)+2*c*c*(1+y))+3*f*f*b*logarithm(f));
}
Vec<A> output(A c,A l,A w,A d,A s){
    // s = (v2 - L h2)/R^2. J/R^3 = d/6.
    A z=1/c-1,g=z*z-1,log=logarithm((z+1)/(z-1));
    A H=3*g*log/2-3*z+2*z/g, V=6+2/g-3*z*log;
    A j=d*d/36, k=(s+j*(1+l*(1+1/c)))/(V-l*H);
    A Q=1+8*k*c*c*c*c/(5*j), I=d/(6*w+2*d)/power(c,3);
    A y=-2*c/(1-2*c)-2-2*l/c,K=love(c,y);
    return {c,K,I,2*K/(3*power(c,5)),Q};
}
void show(Vec<A> result){
    for(auto v:result){
        require(v>0 && arb_rel_accuracy_bits(v.v)>150,"output precision");
        std::cout<<" "<<v.canonical(42);
    }
    std::cout<<"\n";
}
Vec<A> model(int a,int b,A sigma){
    // n=a/b, sigma=p_c/rho_c. x=1-(p/rho/sigma)^(1/b)
    A u0=2*(a+b)*sigma/((1+sigma)*(A(1)/3+sigma));
    auto system=[=]<typename T>(T x,Vec<T> y){
        T u=y[0],v=y[1],l=y[2],w=y[3],d=y[4],s=y[5];
        T q=1-x, rho=1,p=sigma,e=1;
        for(int i=0;i<a;i++)rho=rho*q;
        for(int i=0;i<b;i++)p=p*q;
        for(int i=0;i<2+2*a/b;i++)e=e*(1+p);
        T f=1-2*x*v,B=v+u*rho*p,N=x*B/f,ab=u*rho*(1+p),D=x*ab/f;
        T g=(a+b)*T(sigma)*(b==2?q:T(1))*f/((1+p)*B);
        T A0=-2*N+(ab-2*v)/B;
        T y0=A0-2*l/B;
        T F=x*u*f*e*d*d/6,G=2*x*u*f*e*D*w*w/3;
        return Vec<T>{2*g*u-u,g*(u*rho-v)-v,
            g*(-2*B/f-l*y0)-l,g*d,g*(D*(4*w+d)-3*d),
            g*(2*l*s/B+(1+N-x*l*N)*(F+G)+l*(F-G)/(2*B))};
    };
    auto r=solve(system,{u0,u0/3,-u0*(A(1)/3+sigma)/2,1,0,0});
    return output(r[1],r[2],r[3],r[4],r[5]/(r[0]*(1-2*r[1])));
}
Vec<A> buchdahl(){
    A alpha=(sqrt(A(33))-1)/4;
    auto fun=[=]<typename T>(T t,Vec<T> y){
        T x=2*t/3,z=1-x,q=2-x,g=z/q,N=q/z,D=q/(z*z),L=-2*q;
        T w=y[0],d=y[1],s=y[2],a=alpha;
        T F=4*q*z*z*d*d/6,G=8*q*q*w*w/3;
        return Vec<T>{g*d-a*w,g*(D*(4*w+d)-3*d)-a*d,
            g*(-4*s/z+(1+N-L*N)*(F+G)-(F-G)/z)-(2*a-1)*s};
    };
    A s0=fun(A(0),Vec<A>{1,2*alpha,0})[2]/(2*alpha+1);
    auto v=solve(fun,{1,2*alpha,s0});
    // Divide w,d by x^alpha and S by x^(2 alpha).
    auto result=output(A(4)/9,-A(8)/3,v[0],v[1],v[2]*27/16);
    A exact=4096/(10935*(308-81*logarithm(3)));
    require((result[1]-exact).contains_zero(),"Buchdahl tide");
    return result;
}
int main(int argc,char**argv){
    Precision bits(576);
    tape.reserve(512);
    int i=argc==2?std::stoi(argv[1]):-1;
    require(i>=0 && i<16,"shard index");
    int a[]={0,1,1,3,2,5}, b[]={1,2,1,2,1,2};
    if(i<10){
        const char* seed[]={
            "0.0409342254932434956895006771545068681926794030549110246332596186886369837460",
            "0.0379010859100019555102121228055105029955644591022790648228334911091124800280",
            "0.0363871386884546457350273072571721795805438288170004481944574699157660940871",
            "0.0359233042812826670659479678962169307610616547989138263540050223420006729253",
            "0.0364726647275138146620301312653945088395824667814212283257335411781581487133",
            "0.115956163012295369938115322510572624336534221189725437131020916976714409128",
            "0.107704298912455874657539639898474266396461946782863925448642267077923274336",
            "0.104535085444368054496694913554827560597366059668620462855192515750722426952",
            "0.105551546897208129798859499120681840358959664544429608479054840158797932858",
            "0.112453839303063339593603256688909442867425217932091745684204501877761281760",
        };
        int j=i%5+1;
        A p(seed[i]),eps("1e-66"),target=i<5?100000:1000;
        A left=model(a[j],b[j],p-eps)[3],right=model(a[j],b[j],p+eps)[3];
        require(left>target && right<target,"IVT signs");
        A box=inflate(p,eps);
        require((a[j]+b[j])*box<a[j],"causality");
        auto v=model(a[j],b[j],box);
        require(v[3].contains(target),"continuation");
        std::cout<<"match "<<j<<" "<<(i<5?100000:1000)<<" "<<box.canonical(68)
                 <<" "<<(left-target).canonical(73)<<" "<<(right-target).canonical(73);
        show(v);
    }else{
        int j=i-10;
        for(int p:{1,3,6,10,16,24,30}){
            std::cout<<"grid "<<j<<" "<<p;
            show(model(a[j],b[j],A(p)/100));
        }
        if(!j){
            std::cout<<"limit 0 B";
            show(buchdahl());
        }
    }
}
