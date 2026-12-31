// Canonical finite-time vacuum columns, common background. Real and imaginary components.
// Four entries per column: beta, beta', t, t'. b = h/2. Unit conversion m/M applied in power.
RHS equations(int k,bool rad){
 tape.clear();RHS y,f;for(auto &a:y)a=X('v',0,0);
 X a=y[A],r=y[R],h=y[H],p=y[F],e=y[E],v=y[V],s=y[SI],c=y[CO];
 f[A]=a*h;f[R]=-r*h;f[H]=(rad?X(0):(64*sq(a)*(1-c)-sq(v))/6)-sq(h);
 if(!rad){
  f[SI]=c*v/4;f[CO]=-s*v/4;f[V]=(-2)*h*v-4*sq(a)*s-3*C*g*sq(r*p)*e;
  f[F]=e;f[E]=g*sq(p)*(C*v-2*g*p);
 }else for(int i=SI;i<BASE;i++)f[i]=0;
 X sum=0;
 for(int j=0;j<8;j++){
    int i=BASE+4*j,sg=j<4?1:-1,K=sg*k;
    X b=y[i],d=y[i+1],t=y[i+2],z=y[i+3];
    f[i]=d;f[i+1]=(-2)*h*d-k*k*b;
    if(!rad){
      f[i+1]=f[i+1]+2*sq(r)*((sq(e)-sq(g*sq(p)))*b+g*sq(p)*(g*p+K)*t-e*z);
      f[i+2]=z;
      f[i+3]=-(k*k+2*g*K*p+C*v*(K+g*p))*t+2*e*d+2*g*sq(p)*(K-g*p+C*v)*b;
    }else f[i+2]=f[i+3]=0;
    sum=sum+2*sg*k*d*(f[i+1]-k*k*b);
 }
 f[Q]=sum;return f;
}
