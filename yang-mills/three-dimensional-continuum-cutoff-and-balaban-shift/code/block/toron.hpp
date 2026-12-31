// Bound a SU(2) holonomy integral ratio with tensor interpolation
// followed by coefficient inequalities in the Bernstein basis.
struct Tensor {
    int p,q;
    vector<R> v;
    R err;
    Tensor(int p_,int q_):p(p_),q(q_),v((p+1)*(q+1)*(q+1)){}
    R& at(int i,int j,int k){return v[(i*(q+1)+j)*(q+1)+k];}
    void transform(int d){
        int n=d?q:p;
        vector<R> u(n+1);
        for(int i=0;i<=n;i++)u[i]=(1-cp(Q(i,n)))/2;
        for(int a=0;a<=(d?p:q);a++)for(int b=0;b<=q;b++){
            auto z=[&](int i)->R&{return d==0?at(i,a,b):(d==1?at(a,i,b):at(a,b,i));};
            for(int j=1;j<=n;j++)for(int i=n;i>=j;i--)z(i)=(z(i)-z(i-1))/(u[i]-u[i-j]);
            vector<R> w(n+1);w[0]=z(n);
            for(int m=1;m<=n;m++){
                const R& y=u[n-m];
                for(int i=m;i>=0;i--)
                    w[i]=z(n-m)+((i?i*(1-y)*w[i-1]:R(0))-(m-i)*y*w[i])/m;
            }
            for(int i=0;i<=n;i++)z(i)=w[i];
        }
    }
};
R tail(int a,int b,int c,int p){
    vector<R> e(p+2);e[0]=1;
    auto lo=[](int n,int i){return freq(n,std::min(i,n-i),i==0?0:-1);};
    for(int i=0;i<b;i++)for(int j=0;j<c;j++){
        R u=2/(1+cheb(1+lo(b,i)+lo(c,j),a));
        for(int k=p+1;k>0;k--)e[k]+=u*e[k-1];
    }
    return e[p+1];
}
Tensor fit(int n,bool cube){
    const int p=cube?10:16, q=10,a=cube?2*n:n,b=2*n;
    Tensor t(p,q);
    vector<R> x(p+1),y(b*(q+1));
    for(int i=0;i<=p;i++)x[i]=cp(Q(i,p));
    for(int k=0;k<=q;k++)for(int j=0;j<b;j++)y[k*b+j]=freq(b,j,Q(k,q));
    R K=1;
    for(int j=0;j<=q;j++)for(int k=0;k<=j;k++){
        vector<R> w(p+1,1);
        for(int l=0;l<b;l++)for(int m=0;m<b;m++){
            R u=cheb(1+y[j*b+l]+y[k*b+m],a);
            for(int i=0;i<=p;i++){
                if(i==0&&j==0&&k==0&&l==0&&m==0)w[i]*=a*a;
                else w[i]*=2*(u-x[i]);
            }
        }
        if(j==0&&k==0){K=w[0];w[0]=0;equalR(logR(K),logK(a,b));}
        for(int i=0;i<=p;i++)t.at(i,j,k)=t.at(i,k,j)=w[i]*(n*n)/K;
    }
    // Pointwise error <= err*(x+y+z), using interpolation in that order.
    R E=tail(a,b,b,p),F=tail(b,a,b,q);
    t.err=t.at(p,q,q)*(E+(2*p+2)*(2*q+3)*F);
    emit("err."+to_string(n)+(cube?".B":".A"),t.err);
    for(int i=0;i<3;i++)t.transform(i);
    return t;
}
// Certify P_n/P_2n <= 1+c+d*x (A) or >= 1-c (B) for scaled determinants.
void compareP(Tensor& lo,Tensor& hi,R c,R d,bool cube){
    int p=lo.p,q=lo.q;
    R eps=(1+c+d)*(lo.err+hi.err);
    R first,minimum;
    int count=0;
    for(int i=0;i<=p+1;i++)for(int j=0;j<=q;j++)for(int k=0;k<=q;k++){
        if(!(i||j||k))continue;
        R x=Q(i,p+1),r=x+Q(j+k,q),b=0;
        for(int h:{0,1}){
            int a=i-h;if(a<0||a>p)continue;
            R z=cube?lo.at(a,j,k)-(1-c)*hi.at(a,j,k):(1+c+d*h)*hi.at(a,j,k)-lo.at(a,j,k);
            b+=(h?x:1-x)*z;
        }
        R v=b/r-eps;
        if(!arb_is_positive(v.x)){
            std::cerr<<"coefficient "<<i<<" "<<j<<" "<<k<<" cube="<<cube<<std::endl;
            emit("bad",v);positive(v);
        }
        if(++count==1)minimum=v;
        else arb_min(minimum.x,minimum.x,v.x,prec);
        if(i+j+k==1&&i==1)first=v;
    }
    check(count==(p+2)*(q+1)*(q+1)-1,"Bernstein count");
    positive(minimum);
    emit(cube?"B.minimum":"A.minimum",minimum);
    emit(cube?"B.margin100":"A.margin100",first);
}
void toron(){
    R previous,base,ln2=logR(2);
    for(int n=1;n<=128;n*=2){
        R h=2*logK(n,2*n)-logK(2*n,2*n);
        emit("shape."+to_string(n),h);
        if(n>1){
            R diff=8*ln2-4*(h-previous);
            emit("SU3.delta."+to_string(n/2),diff);
            positive((n==2?1:-1)*diff);
            if(n==32)base=3*diff/8;
        }
        previous=h;
    }
    R c=Q(2,1000),d=Q(15,1000),e=Q(1,10000);
    for(bool cube:{false,true}){
        auto lo=fit(16,cube),hi=fit(32,cube);
        compareP(lo,hi,cube?e:c,cube?R(0):d,cube);
    }
    R upper=base+2*logR(1+c+d/2)-logR(1-e);
    emit("SU2.delta16.upper",upper);positive(0-upper);
}
