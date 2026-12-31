// P_l^(2k) in the associated Legendre convention, without normalization.
V associated(const R& z,int k,int L){
 int m=2*k;V p(L+1);p[m]=1;
 for(int j=1;j<=m;j++)p[m]=p[m]*(2*j-1);
 p[m]=p[m]*powr(1-z*z,k);
 if(m<L)p[m+1]=(2*m+1)*z*p[m];
 for(int j=m+2;j<=L;j++)p[j]=((2*j-1)*z*p[j-1]-(j+m-1)*p[j-2])/(j-m);
 return p;
}
R dot(const V& a,const V& b){
 R z;for(size_t i=0;i<a.size();i++)arb_addmul(z.a,a[i].a,b[i].a,prec);return z;
}
void wave(int e){
 ifstream in("inputs/wave"+to_string(e)+".in");int E,N,L,K;in>>E>>N>>L>>K;
 check(in&&e==E&&L>=2*K&&K>=2&&N>=3);
 vector<pair<int,int>> modes;
 for(int k=0;k<=K;k++)for(int l=2*k+k%2;l<=L;l+=2)modes.emplace_back(l,k);
 int m=modes.size();
 Mat coef(N,m);R C;
 for(int i=0;i<N;i++)for(int h=0;h<m;h++){R v=read(in);if(!i&&!h)C=v;else coef.put(i-(!h),h,v);}
 end_input(in);
 int ns=12*(N+1),nv=6*L,nw=12*K;
 vector<V> cosines(nw,V(K+1)),src(nv,V(nw));
 for(int j=0;j<nw;j++)for(int k=0;k<=K;k++)cosines[j][k]=cospi(R((2*j+1)*k)/(2*nw));
 vector<V> basis(nv,V(m));
 R a=sqrtR(15)*e/20;
 for(int i=0;i<nv;i++){
  R z=node(i,nv,1),q=1-z*z;
  int h=0;for(int k=0;k<=K;k++){
   V p=associated(z,k,L);
   for(int l=2*k+k%2;l<=L;l+=2)basis[i][h++]=p[l];
  }
  for(int j=0;j<nw;j++){
   R D=q*cosines[j][1];src[i][j]=(9*q+4*a*a*(q-D*D)+12*a*z*D)/16;
  }
 }
 vector<Stats> results(nt);vector<thread> threads;
 for(int b=0;b<nt;b++)threads.emplace_back([&,b](){
  int start=b*ns/nt,n=(b+1)*ns/nt-start;
  Mat T(n,N),H(n,N),val(n,m),op(n,m);
  V D(n);
  for(int i=0;i<n;i++){
   R s=node(i+start,ns,1),t=2*s*s-1,d=1-s*s;D[i]=d;
   R prev=1,cur=t,der=0,dc=4*s;
   for(int h=0;h<N;h++){
    T.put(i,h,prev);H.put(i,h,(8*s*s-4*d-4*h*h*d)*prev-7*d*s*der);
    R next=2*t*cur-prev,dn=8*s*cur+2*t*dc-der;
    prev=cur;cur=next;der=dc;dc=dn;
   }
  }
  val.product(T,coef);op.product(H,coef);
  Stats &r=results[b];
  for(int i=0;i<n;i++){
   R d2=D[i]*D[i],base=1+C*D[i];
   V u(m),v(m);
   for(int h=0;h<m;h++){
    int l=modes[h].first;
    v[h]=op.get(i,h)-4*l*(l+1)*val.get(i,h);u[h]=d2*val.get(i,h);
   }
   for(int j=0;j<nv;j++){
    V A(K+1),B(K+1);A[0]=base;B[0]=-2*C;
    for(int h=0;h<m;h++){
     int k=modes[h].second;
     arb_addmul(A[k].a,u[h].a,basis[j][h].a,prec);
     arb_addmul(B[k].a,v[h].a,basis[j][h].a,prec);
    }
    for(int t=0;t<nw;t++){
     R U=dot(A,cosines[t]),res=powr(U,7)*dot(B,cosines[t])+d2*src[j][t];
     mini(r.low,U);maxi(r.high,absR(U));maxi(r.err,absR(res));
    }
   }
  }
 });
 for(auto &t:threads)t.join();
 Stats r;for(auto& x:results){mini(r.low,x.low);maxi(r.high,x.high);maxi(r.err,x.err);}
 R f=loss(2*(N+1),ns,1),g=loss(L,nv,1),h=loss(K,nw,0);
 R floor=r.low-(f+g+h)*r.high/((1-f)*(1-g)*(1-h));
 check(floor>0&&64*f<1&&64*g<1&&64*h<1);
 R eps=r.err/((1-64*f)*(1-64*g)*(1-64*h)*powr(floor,7));
 R M=1+4*C+sym(2*eps),area;
 V z(m);for(int k=0;k<m;k++)for(int i=0;i<N;i++)z[k]+=(i%2?-1:1)*coef.get(i,k);
 for(int i=0;i<2*L+1;i++){
  R w,x=gauss(i,2*L+1,w);V U(K+1);U[0]=1+C;
  int j=0;for(int k=0;k<=K;k++){
   V p=associated(x,k,L);
   for(int l=2*k+k%2;l<=L;l+=2)U[k]+=p[l]*z[j++];
  }
  for(auto& cs:cosines)area+=2*w*powr(dot(U,cs)+sym(eps/2),4)/nw;
 }
 R RP=M/sqrtR(area/4+1/area);
 cout<<"wave e="<<e<<" floor="<<floor<<" residual_bound="<<eps<<" M="<<M<<" R2="<<area<<" RP="<<RP<<endl;
 check(eps<num("0.00005")&&RP>num("1.00163"),"wave");
}
