// Second commuting mode. All array indices after 0 refer to the square disk.
R vr(const Row& r){
 R u;for(int a=0;a<(int)r.w.size();a++)u=u+r.w[a]*pw(r.z[a]-r.m,2);
 return u;
}
int level(int x,int y){
 int k=0;
 while(k<6&&(x+y)%2==0){int t=(x+y)/2;y=(y-x)/2;x=t;k++;}
 return k;
}
R cdf(R x){
 R a,y=x/sq(2);arb_hypgeom_erf(a.x,y.x,prec);return (1+a)/2;
}
void phase(acb_t a,R x){arb_sin_cos(acb_imagref(a),acb_realref(a),x.x,prec);}
R matEntropy(acb_mat_t A,R trace){
 int n=acb_mat_nrows(A);
 acb_ptr e=_acb_vec_init(n),ev=_acb_vec_init(n);acb_mat_t B;acb_mat_init(B,n,n);
 check(acb_mat_approx_eig_qr(e,nullptr,B,A,nullptr,0,prec),"quantum QR");
 // Rigorous similarity and isolated Gershgorin disks.
 acb_mat_t D,E;acb_mat_init(D,n,n);acb_mat_init(E,n,n);
 for(int i=0;i<n;++i)for(int j=0;j<n;++j){
   auto t=acb_mat_entry(B,i,j);
   acb_get_mid(t,t);
 }
 check(acb_mat_inv(D,B,prec),"eigenbasis inverse");
 acb_mat_mul(E,A,B,prec);acb_mat_mul(B,D,E,prec);
 for(int i=0;i<n;++i){
   acb_set(ev+i,acb_mat_entry(B,i,i));
   for(int j=0;j<n;++j)if(i!=j){
     R r;acb_abs(r.x,acb_mat_entry(B,i,j),prec);acb_add_error_arb(ev+i,r.x);
   }
   for(int j=0;j<i;++j)if(acb_overlaps(ev+j,ev+i)){
      cerr<<"overlap n "<<n<<" i "<<i<<" j "<<j<<endl;
      acb_printn(ev+i,20,0);acb_printn(ev+j,20,0);cout<<endl;
      check(false,"quantum isolation");
   }
 }
 acb_mat_clear(D);acb_mat_clear(E);
 R H;
 for(int i=0;i<n;++i){
   R a;arb_set(a.x,acb_realref(ev+i));check(0<a && arb_contains_zero(acb_imagref(ev+i)),"quantum spectrum");
   trace=trace-a;H=H-a*ln(a);
 }
 check(arb_contains_zero(trace.x),"quantum trace");
 acb_mat_clear(B);_acb_vec_clear(ev,n);_acb_vec_clear(e,n);
 return H;
}
R second(const vector<Row>& rows,int pos,int x,int y,R d){
 const auto& r=rows[pos];
 vector<int> idx,k;
 for(int i=1;i<(int)sites.size();i++){
    int l=level(x+sites[i].first,y+sites[i].second);
    if(l<6){idx.push_back(i);k.push_back(l);}
 }
 int m=idx.size();
 arb_mat_t A,b,c;arb_mat_init(A,m,m);arb_mat_init(b,m,1);arb_mat_init(c,m,1);
 auto X=[](int i,int j){R a;arb_set(a.x,arb_mat_entry(Inv,i,j));return a;};
 vector<R> var;
 R scale[]={R(".8"),R(".8"),1,R("1.3"),R("1.8"),2,R("2.5"),4,6,8,10};
 for(int i=0;i<6;i++)var.push_back(4*scale[pos-17]*vr(rows[pos-i])/(d*d*pw(2,i)));
 for(int i=0;i<m;i++){
    for(int j=0;j<m;j++)arb_set(arb_mat_entry(A,i,j),arb_mat_entry(Inv,idx[i],idx[j]));
    auto a=arb_mat_entry(A,i,i);arb_add(a,a,var[k[i]].x,prec);
    arb_neg(arb_mat_entry(b,i,0),arb_mat_entry(Inv,idx[i],0));
 }
 check(arb_mat_solve_precond(c,A,b,prec),"predictor");
 vector<R> w(m);R g2,v;
 for(int i=0;i<m;i++){
   arb_set(w[i].x,arb_mat_entry(c,i,0));R a;arb_abs(a.x,w[i].x);
   if(a<R("0.0005"))w[i]=0;else check(R("0.0005")<a,"filter ambiguity");
   v=v-w[i]*X(idx[i],0);
   for(int j=0;j<=i;j++)g2=g2+w[i]*w[j]*X(idx[i],idx[j])*(j==i?1:2);
 }
 arb_mat_clear(A);arb_mat_clear(b);arb_mat_clear(c);
 R g=d*sq(g2-v*v*d*d),a=v*d*d/g;check(0<g&&0<a,"secondary gain");
 const int N=12;
 R T=7,step=T/N,trace=2*cdf(T/2)-1;
 acb_ptr cf=_acb_vec_init(N);acb_t ph,t,u;acb_init(ph);acb_init(t);acb_init(u);
 for(int f=0;f<N;f++){
   acb_one(cf+f);
   for(int i=0;i<m;i++)if(!arb_is_zero(w[i].x)){
      const Row& l=rows[pos-k[i]];
      R angle=step*f*w[i]/(g*sq(pw(2,k[i])));
      acb_zero(t);
      for(int j=0;j<(int)l.w.size();j++){
        phase(ph,angle*l.z[j]);acb_mul_arb(u,ph,l.w[j].x,prec);acb_add(t,t,u,prec);
      }
      acb_mul(cf+f,cf+f,t,prec);
   }
 }
 int n=r.z.size();
 acb_mat_t P,B;acb_mat_init(P,N,N);acb_mat_init(B,N*n,N*n);
 for(int i=0;i<N;i++)for(int j=0;j<N;j++){
   R mid=(step*(i+j)-T)/2;
   R weight=ex((0-pw(step*(i-j),2))/8)*(cdf(mid+step)-cdf(mid));
   auto p=acb_mat_entry(P,i,j);
   acb_mul_arb(p,cf+abs(i-j),weight.x,prec);if(i<j)acb_conj(p,p);
 }
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){
   R dif=r.z[j]-r.z[i],G=sq(r.w[i]*r.w[j])*ex((0-dif*dif)/2);
   for(int f=0;f<N;f++){
      phase(ph,step*f*a*dif);acb_mul_arb(t,ph,G.x,prec);
      for(int l=0;l<N;l++)acb_mul(acb_mat_entry(B,i*N+f,j*N+l),t,acb_mat_entry(P,f,l),prec);
   }
 }
 R ans=matEntropy(B,trace)-matEntropy(P,trace)-trace*r.H;
 check(0<ans,"extra information");
 acb_mat_clear(P);acb_mat_clear(B);_acb_vec_clear(cf,N);acb_clear(ph);acb_clear(t);acb_clear(u);
 return ans;
}
R bonus(const vector<Row>& v,R d,int nt){
 vector<R> values(352);atomic<int> id{0};vector<thread> pool;
 check(v.size()==28&&v[17].j==0,"bonus layers");
 for(int t=0;t<nt;t++)pool.emplace_back([&]{
   for(int i;(i=id++)<352;){
     int x=(i%32)/4,y=2*(i%4)+1-(x%2);
     values[i]=second(v,17+i/32,x,y,d);
   }
   flint_cleanup();
 });
 for(auto &t:pool)t.join();
 R S;
 for(int j=0;j<=10;j++){
    R sum;
    for(int a=0;a<32;a++)sum=sum+values[32*j+a];
    R gain=sum*pw(2,j-1)/32;
    show("layer_bonus_"+to_string(j),gain);S=S+gain;
 }
 arb_mat_clear(Inv);
 show("bonus",S);
 return S;
}
