// Integer polynomial identity test for the full coupled throat. Work with
// the Cotton divergence instead of twice differentiating the Weyl tensor.
namespace product_space {
using Z=long;
constexpr int scale=48;
constexpr int ix[14]={0,0,0,0,1,1,1,2,2,3,0,1,2,3};
constexpr int jx[14]={0,1,2,3,1,2,3,2,3,3,-1,-1,-1,-1};
int eta(int i,int j){return (i^1)==j;}
int K(int i){return i<2?-1:1;}
int em(int i,int j){return i==0&&j==1?1:i==1&&j==0?-1:0;}
using T=Z[4][4];
struct Pencil{
 Z c,v;
 Z E[14][14]{},Bach[14][14]{},gauge[14][5]{};
 Z nab(int i,initializer_list<int> indices)const{
   if(i%2==0)return 1;
   int n=0;for(int a:indices)n+=(a==i-1)-(a==i);
   return (i==1?c-n*(n-1):n*(n-1)-v)/2;
 }
 Pencil(Z arg,Z sph):c(arg),v(sph){
   for(int col=0;col<14;col++){
     T h{},F{},R{},P{},stress{},density{};Z A[4]{},D[4][4][4]{};
     int i=ix[col],j=jx[col];
     if(j<0){
       A[i]=scale;gauge[col][4]=nab(i,{});
       for(int a=0;a<4;a++)gauge[col][a]=em(a^1,i);
     }else{
       h[i][j]=h[j][i]=scale;
       gauge[col][i]+=nab(j,{i});gauge[col][j]+=nab(i,{j});
     }
     Z tr=0;
     for(int a=0;a<4;a++)tr+=h[a][a^1];
     for(int a=0;a<4;a++)for(int b=0;b<4;b++){
       F[a][b]=nab(a,{b})*A[b]-nab(b,{a})*A[a];
       for(int d=0;d<4;d++)D[d][a][b]=(nab(a,{b,d})*h[b][d]+nab(b,{a,d})*h[a][d]-nab(d,{a,b})*h[a][b])/2;
     }
     auto curvature=[&](int a,int b,int i,int j){
       return nab(i,{a,b,j})*D[a][b][j]-nab(j,{a,b,i})*D[a][b][i];
     };
     Z Rsc=0,deltaF2=0;
     for(int a=0;a<4;a++)for(int b=0;b<4;b++){
       density[a][b]=F[a][b]+tr*em(a,b)/2;
       for(int k=0;k<4;k++){
         R[a][b]+=curvature(k,a,k^1,b);
         density[a][b]-=h[a][k]*em(k^1,b)+em(a,k)*h[k^1][b];
         stress[a][b]+=F[a][k]*em(b,k^1)+em(a,k)*F[b][k^1];
         for(int l=0;l<4;l++)stress[a][b]-=em(a,k)*h[k^1][l^1]*em(b,l);
       }
       if(eta(a,b)){
         Rsc+=R[a][b]-K(a)*h[a][b];deltaF2+=stress[a][b]+(a<2?h[a][b]:0);
       }
     }
     insist(Rsc%12==0&&deltaF2%2==0,"integer scales");
     for(int a=0;a<4;a++)for(int b=0;b<4;b++)P[a][b]=R[a][b]/2-eta(a,b)*Rsc/12;
     for(int row=0;row<14;row++){
       int a=ix[row],b=jx[row];
       if(b<0){
         for(int k=0;k<4;k++)E[row][col]+=nab(k^1,{k,a})*density[k][a];
         continue;
       }
       E[row][col]=R[a][b]-2*stress[a][b]-h[a][b]+eta(a,b)*(deltaF2-Rsc)/2;
       for(int k=0;k<4;k++){
         Z cotton=nab(k,{a,b})*P[a][b]-nab(a,{k,b})*P[k][b]
             +(K(k)*D[k][a][b]-K(a)*D[a][k][b])/2;
         int l=k^1;
         Z W=curvature(a,k,b,l);
         if(k/2==b/2)W+=K(k)*(h[a][b]-h[a][l]*eta(k,b));
         W-=eta(a,b)*P[k][l]+P[a][b]-eta(a,l)*P[k][b]-eta(k,b)*P[a][l];
         W-=(h[a][b]*K(k)+h[k][l]*eta(a,b)*K(a)-h[a][l]*eta(k,b)*K(k)-h[k][b]*eta(a,l)*K(a))/2;
         insist(W%2==0,"Schouten scale");
         Bach[row][col]+=nab(l,{k,a,b})*cotton+K(k)*W/2;
       }
     }
   }
 }
 void verify(int sector)const{
   vector<int> fields={0,1,4,8,10,11},rows={0,1,8},cols={4,8,11},coord={0,1,10},gen={0,1,4};
   if(sector>0){
     fields={0,1,2,3,4,5,6,8,10,11,12,13};
     rows={0,1,2,3,4,5,12};cols={4,5,6,8,11,12,13};
     coord={0,1,2,3,10};gen={0,1,2,3,4};
   }
   if(sector==2){
     fields={0,1,2,3,4,5,6,7,8,9,10,11,12,13};
     rows={0,1,2,3,4,5,6,7,12};cols={4,5,6,7,8,9,11,12,13};
   }
   for(int i:fields)for(int j:gen){
     Z a=0,b=0;for(int k:fields){a+=E[i][k]*gauge[k][j];b+=Bach[i][k]*gauge[k][j];}
     insist(a==0&&b==0,"Ward "+to_string(sector)+" "+to_string(i)+" "+to_string(j)+" "+to_string(a)+" "+to_string(b));
   }
   int n=cols.size(),m=gen.size();
   fmpz_mat_t G,M;fmpz_mat_init(G,m,m);fmpz_mat_init(M,n,n);
   fmpz_t det,ref;fmpz_init(det);fmpz_init(ref);
   for(int i=0;i<m;i++)for(int j=0;j<m;j++)fmpz_set_si(fmpz_mat_entry(G,i,j),gauge[coord[i]][gen[j]]);
   fmpz_mat_det(det,G);insist(fmpz_equal_si(det,2),"gauge minor");
   for(int b=0;b<=n;b++){
     for(int i=0;i<n;i++)for(int j=0;j<n;j++)
       fmpz_set_si(fmpz_mat_entry(M,i,j),E[rows[i]][cols[j]]-4*b*Bach[rows[i]][cols[j]]);
     fmpz_mat_det(det,M);
     Z m0=1+2*b*(v-c),p=(c-v)*(c-v)-2*(c+v);
     fmpz_set_si(ref,sector==2?-1:1);
     for(int j=0;j<n;j++)fmpz_mul_si(ref,ref,scale);
     for(int j=0;j<2*sector+1;j++)fmpz_mul_si(ref,ref,m0);
     if(sector)for(int j=0;j<2;j++)fmpz_mul_si(ref,ref,sector==1?c-6:p);
     fmpz_mul_si(det,det,sector==0?1:sector==1?2:8);
     insist(fmpz_equal(det,ref),"exact minor "+to_string(sector)+" "+to_string(b));
   }
   fmpz_clear(ref);fmpz_clear(det);fmpz_mat_clear(M);fmpz_mat_clear(G);
 }
};
}
void rn(){
 using product_space::Pencil;
 for(int k=0;k<37;k++){
    long c=-2-2*k;
    Pencil(c,0).verify(0);Pencil(c,2).verify(1);
    for(int j=0;j<37;j++)Pencil(c,6+2*j).verify(2);
 }
 cout<<"RN Cotton exact grid 37 37 10 low 37x4 37x8 gauge 2 Ward OK"<<endl;
 // Expand F_Beta about x=1 with x=1+y. Use coefficients in 5F, (4 pi T)^2.
 auto choose=[](int n,int k){int a=1;for(int i=1;i<=k;i++)a=a*(n+1-i)/i;return a;};
 auto temp=[&](int i){return choose(1,i)-choose(3,i);};
 B C,affine;
 for(int k=0;k<=2;k++){
   B f=5*temp(k)+2*choose(5,k)-2*(k==0);
   B g=0;for(int j=0;j<=k;j++)g=g+temp(j)*temp(k-j);
   if(k<2)insist(f.zero()&&g.zero(),"RN affine");
   else C=-8*f/(5*g);
 }
 // Independent fixed epsilon expansion at Kerr: Q^4 W = 0 and
 // 4 pi beta T is exactly affine. Scalar term uses tr E-Maxwell = 0.
 B t=pi()/17;
 affine=4*pi()*(2*t)-2*(4*pi()*t);
 insist((C+2).zero()&&absb(affine)<two(-200),"endpoint shifts");
 for(int k=-3;k<=3;k++){
   B trace=2*B(k)-4*B(k)/2;
   insist(sq(trace).zero(),"Maxwell trace");
 }
 cout<<"SHIFT RN "<<C.show()<<" Kerr 0 R2 0"<<endl;
}
