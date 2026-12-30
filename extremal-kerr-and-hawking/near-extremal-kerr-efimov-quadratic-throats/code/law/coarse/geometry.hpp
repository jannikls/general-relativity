// Curvature contractions and background coordinates adapted from the continuation predictor.
Expr lag(const Expr J[8][6],B beta,const Expr Pj[8][6],B gf){
  using H=Expr;using T=B;int id[4][4]={{0,-1,-1,1},{-1,3,4,-1},{-1,4,5,-1},{1,-1,-1,2}};   // coords t,R,x,phi
  int w[8]={2,1,0,0,0,0,1,0};H g[4][4],dg[4][4][4],dd2[4][4][4][4];
  auto fill=[&](int q,H&v,H*d1,H(*d2)[4]){T s((double)w[q]);v=J[q][0];d1[1]=J[q][1]+mul(s,J[q][0]);d1[2]=J[q][2];d2[1][1]=J[q][3]+mul(T(2)*s,J[q][1])+mul(s*s,J[q][0]);d2[1][2]=J[q][4]+mul(s,J[q][2]);d2[2][1]=d2[1][2];d2[2][2]=J[q][5];};
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(id[a][b]>=0){H v,d1[4],d2[4][4];fill(id[a][b],v,d1,d2);g[a][b]=v;for(int c=0;c<4;c++){dg[c][a][b]=d1[c];for(int e=0;e<4;e++)dd2[c][e][a][b]=d2[c][e];}}
  H A[4],dA[4][4];{H v,d1[4],d2[4][4];fill(6,v,d1,d2);for(int c=0;c<4;c++)dA[c][0]=d1[c];H d3[4],d4[4][4];fill(7,v,d3,d4);for(int c=0;c<4;c++)dA[c][3]=d3[c];}
  H u[4][4];H d1=g[0][0]*g[3][3]-g[0][3]*g[0][3],d2=g[1][1]*g[2][2]-g[1][2]*g[1][2];H i1=inv(d1),i2=inv(d2);
  u[0][0]=g[3][3]*i1;u[3][3]=g[0][0]*i1;u[0][3]=H(0)-g[0][3]*i1;u[3][0]=u[0][3];u[1][1]=g[2][2]*i2;u[2][2]=g[1][1]*i2;u[1][2]=H(0)-g[1][2]*i2;u[2][1]=u[1][2];
  bool P[4]={0,1,1,0};auto nz=[&](int a,int b){return P[a]==P[b];};
  H Gl[4][4][4],G[4][4][4]; // Gl[c][a][b]=Gamma_{c,ab}
  for(int c=0;c<4;c++)for(int a=0;a<4;a++)for(int b=a;b<4;b++){if((P[a]+P[b]+P[c])%2)   {H s=dg[a][c][b]+dg[b][c][a]-dg[c][a][b];Gl[c][a][b]=mul(rat(1,2),s);Gl[c][b][a]=Gl[c][a][b];}}
  // parity: with two block types, Gamma_{c,ab} is nonzero only if an odd number of indices lies in the (R,x) block
  for(int c=0;c<4;c++)for(int a=0;a<4;a++)for(int b=a;b<4;b++){if((P[a]+P[b]+P[c])%2==0)continue;H s(0);for(int e=0;e<4;e++)if(nz(c,e))s=s+u[c][e]*Gl[e][a][b];G[c][a][b]=s;G[c][b][a]=s;}
  // R_{abcd} = 1/2(d_b d_c g_ad + d_a d_d g_bc - d_a d_c g_bd - d_b d_d g_ac) + g_ef (G^e_bc G^f_ad - G^e_bd G^f_ac)
  H Ric[4][4];
  for(int b=0;b<4;b++)for(int d=b;d<4;d++){if(!nz(b,d))continue;H s(0);
    for(int a=0;a<4;a++)for(int c=0;c<4;c++){if(!nz(a,c))continue;H r=dd2[b][c][a][d]+dd2[a][d][b][c]-dd2[a][c][b][d]-dd2[b][d][a][c];r=mul(rat(1,2),r);
      for(int e=0;e<4;e++){if((P[e]+P[b]+P[c])%2)r=r+Gl[e][b][c]*G[e][a][d];if((P[e]+P[b]+P[d])%2)r=r-Gl[e][b][d]*G[e][a][c];}
      s=s+u[a][c]*r;}
    Ric[b][d]=s;Ric[d][b]=s;}
  H M[4][4],R(0),R2(0);for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(nz(a,b)){H s(0);for(int c=0;c<4;c++)if(nz(a,c))s=s+u[a][c]*Ric[c][b];M[a][b]=s;}
  for(int a=0;a<4;a++){R=R+M[a][a];for(int b=0;b<4;b++)if(nz(a,b))R2=R2+M[a][b]*M[b][a];}
  H F[4][4],F2(0);for(int a=0;a<4;a++)for(int b=0;b<4;b++)F[a][b]=dA[a][b]-dA[b][a];
  H X[4][4];for(int a=0;a<4;a++)for(int b=0;b<4;b++){H s(0);for(int c=0;c<4;c++)if(nz(a,c))s=s+u[a][c]*F[c][b];X[a][b]=s;} // F^a_b
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)F2=F2-X[a][b]*X[b][a];
  H sg=sq((H(0)-d1)*d2);
  // At zero perturbation only the linearized de Donder functional
  // enters the second derivative of its square.
  H gauge;
  if(Pj){
    H hh[4][4],dh[4][4][4];
    for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(id[a][b]>=0){
     int q=id[a][b];hh[a][b]=Pj[q][0];
     dh[1][a][b]=Pj[q][1]+mul(w[q],Pj[q][0]);
     dh[2][a][b]=Pj[q][2];
    }
    auto cov=[&](int c,int a,int b){
     H y=dh[c][a][b];
     for(int e=0;e<4;e++)y=y-G[e][c][a]*hh[e][b]-G[e][c][b]*hh[a][e];
     return y;
    };
    for(int k=1;k<=2;k++){
     H ck;
     for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(nz(a,b))
       ck=ck+u[a][b]*(cov(b,k,a)-mul(rat(1,2),cov(k,a,b)));
     gauge=gauge+u[k][k]*ck*ck;
    }
  }
  return sg*(R-F2-mul(T(2)*beta,R2-mul(T(1)/T(3),R*R))-mul(gf/2,gauge));
}
  static void jets(B x,const Expr*v,Expr J[8][6]){using H=Expr;B p=B(1)-x*x;for(int q=0;q<8;q++)for(int d=0;d<6;d++)J[q][d]=H(0);
    auto pm=[&](const H*f,H*o){o[0]=mul(p,f[0]);o[1]=mul(p,f[1])-mul(B(2)*x,f[0]);o[2]=mul(p,f[2])-mul(B(4)*x,f[1])-mul(B(2),f[0]);};
    H g[3],ph[3];pm(v+3,g);pm(v+6,ph);H w=v[9],k=v[10],e=v[11];int ix[3]={0,2,5};
    H ig=inv(g[0]);H w2=w*w;H gx[3];gx[0]=w2*ig;gx[1]=H(0)-w2*g[1]*ig*ig;gx[2]=mul(B(2),w2*g[1]*g[1]*ig*ig*ig)-w2*g[2]*ig*ig;
    for(int d=0;d<3;d++){J[3][ix[d]]=v[d];J[0][ix[d]]=k*k*g[d]-v[d];J[1][ix[d]]=k*g[d];J[2][ix[d]]=g[d];J[5][ix[d]]=gx[d];J[7][ix[d]]=ph[d];J[6][ix[d]]=k*ph[d];}J[6][0]=J[6][0]+e;}
