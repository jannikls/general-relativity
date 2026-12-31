long bin(int n,int j){
 long x=1;for(int k=1;k<=j;k++)x=x*(n+1-k)/k;return x;
}
using Grid=vector<V>;
int certify(Grid a,int depth){
 bool ok=true;for(auto& row:a)for(auto& c:row)ok=ok&&arb_is_nonnegative(c.a);
 if(ok)return 1;
 check(depth<20,"twist Bernstein");
 int n=a.size(),m=a[0].size();
 Grid l(m,V(n)),r(m,V(n));
 for(int i=0;i<n;i++)for(int k=0;k<m;k++){
  l[k][i]=a[i][0];r[m-k-1][i]=a[i][m-k-1];
  for(int j=0;j<m-k-1;j++)a[i][j]=(a[i][j]+a[i][j+1])/2;
 }
 return certify(l,depth+1)+certify(r,depth+1);
}
void bern(){
 ifstream in("inputs/bern.in");
 for(int h=0;h<8;h++){
  int n,a,b,c,d;in>>n>>a>>b>>c>>d;check(in&&n>0&&n<=25);
  const int degrees[]={14,9,25,18,10,9,17,18};
  check(n==degrees[h] && (h<4 ? (a==0&&b==1&&c==1010&&d==8607)
                             : (a==1010&&b==8607&&c==87&&d==500)), "Bernstein schema");
  R lo=R(a)/b,step=(R(c)/d-lo)/16;
  V f(n+1);for(auto& v:f)v=read(in);
  for(int t=0;t<16;t++){
   R u=lo+step*t;V g(n+1);
   for(int j=0;j<=n;j++){
    for(int k=j;k<=n;k++)g[j]+=f[k]*bin(k,j)*powr(u,k-j);
    g[j]=g[j]*powr(step,j)/bin(n,j);
   }
   for(int i=0;i<=n;i++){
    R B;for(int j=0;j<=i;j++)B+=g[j]*bin(i,j);
    check(B>0,"single Bernstein");
   }
  }
 }
 end_input(in);
 // Q scaled by 2000, indices are powers of x,y.
 Grid q(6,V(6)),p(6,V(6)),f(11,V(9)),b(11,V(9));
 q[0][0]=2000;q[1][1]=1734;q[2][2]=3000;q[3][3]=867;
 p=q;
 for(int i=0;i<=3;i++)p[i+2][i+2]+=q[i][i];
 p[0][1]+=4000;
 for(int i=0;i<6;i++)for(int j=0;j<6;j++)for(int k=0;k<6;k++)for(int l=0;l<6;l++){
  if(j+l>=2)f[i+k][j+l-2]+=p[i][j]*p[k][l]-q[i][j]*q[k][l];
  if(j+l>=1&&j+l<=7)f[i+k][j+l-1]-=4*q[i][j]*q[k][l];
  if(j+l<=6)f[i+k][j+l]-=R(303)/250*q[i][j]*q[k][l];
 }
 for(int i=0;i<=10;i++)for(int k=0;k<=8;k++)for(int j=0;j<=k;j++)
  b[i][k]+=f[i][j]*bin(k,j)/(bin(8,j)*(1L<<(2*j))*bin(10,i));
 cout<<"Bernstein all_spin=46/55 positive pieces=128 twist=303/1000 boxes="<<certify(b,0)<<endl;
 for(int D:{30,100,1000}){
  R M=R(29)/20,J=R(D)/5;
  check(J>2*M*M);
  cout<<"orbital D="<<D<<" RP_bound="<<M/sqrtR(M*M+J*J/(4*M*M))<<endl;
 }
}
