struct State {A r,q,v;};
A rad(const A& q);
State step(State x, int sign, A h, A B, int N){
    auto [r,q,v]=x;
    bool center=arb_is_zero(r.v);
    A inv=center?A(0):1/r;
    A M=upper(abs(q)*A("1.2")+abs(v)*B/2);
    A ratio=B*inv;
    {
        require(h>0 && h<B && abs(q)<M && abs(v)*B<M,"step init");
        require(ratio+B*B*(1+ratio)*(1+M*M)/2<1,"Taylor induction");
    }
    V t(N+1),sq(N),f(N);
    t[0]=q;t[1]=v;
    for(int n=0;n<N-1;++n){
        sq[n]=dot(t,t,n);
        f[n]=sign*(t[n]-dot(t,sq,n));
        if(center) t[n+2]=f[n]/((n+2)*(n+3));
        else t[n+2]=(f[n]+(n?inv*f[n-1]:A(0)))/((n+1)*(n+2))-t[n+1]*inv;
    }
    A Q=t[N],D=0,b=abs(t[N]);
    for(int n=N-1;n>=0;--n){
        D=D*h+Q;Q=Q*h+t[n];
        if(n) b=b*h+abs(t[n]);
    }
    A z=h/B,u=1/(1-z),err=M*power(z,N+1)*u;
    if(sign>0){
        A width=0;
        for(int j=N;j>=0;--j)width=h*width+rad(t[j]);
        require(2*(width+err)<A("1e-51"),"uniform enclosure");
    }
    require(q>b*h+err,"positivity");
    return {r+h,inflate(Q,err),inflate(D,err*(N+u)/h)};
}
State march(A q,int R,int N){
    State x=step({0,q,0},1,A(1)/16,A(1)/4,N);
    for(int j=0;j<8;++j)x=step(x,1,A(1)/128,A(5)/128,N);
    for(int j=8;j<R*64;){
        int l=j<32?1:j<64?2:j<128?4:8;
        A h=A(l)/64;
        x=step(x,1,h,5*h,N);
        j+=l;
    }
    return x;
}
A robin(State x){
    return (x.r+1)*x.q+x.r*x.v;
}
A rad(const A& q){ A e; arb_get_rad_arb(e.v,q.v);return e; }
