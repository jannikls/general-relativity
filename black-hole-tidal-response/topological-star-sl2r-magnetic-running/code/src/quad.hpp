// Second-order sources. Build Legendre polynomials from the degree recurrence.
using Poly=array<B,18>;
void parity(){
    Poly P[6]{};
    P[0][0]=1;P[1][1]=1;
    for(int k=2;k<=5;k++)for(int n=0;n<=k;n++)
        P[k][n]=((2*k-1)*(n?P[k-1][n-1]:B(0))-(k-1)*P[k-2][n])/k;
    int count=0;
    for(int i=1;i<=5;i++)for(int j=1;j<=5;j++){
        Poly t{};
        for(int a=1;a<=i;a++)for(int b=1;b<=j;b++)
            t[a+b-2]=t[a+b-2]+a*b*P[i][a]*P[j][b];
        for(int k=0;k<=i+j;k++)if((i+j+k)%2==0){
            for(int m:{0,1}){
                if(m&&k==0)continue;
                // Solve before multiplication by the angular Gaunt coefficient.
                Poly v{},S{};
                for(int n=0;n<=10;n++)
                    S[n]=m?t[n]:(n+1)*((n?t[n-1]:B(0))-t[n+1]);
                for(int n=i+j-1-m;n>=0;n-=2){
                    int f=(n+m-k)*(n+m+k+1);
                    require(f!=0,"parity pivot");
                    v[n]=(S[n]+(n+1)*(n+2)*v[n+2])/f;
                }
                for(int n=0;n<=10;n++)
                    zero(((n+m)*(n+m+1)-k*(k+1))*v[n]-(n+1)*(n+2)*v[n+2]-S[n],"quadratic residual");
                count++;
            }
        }
    }
    require(count==175,"quadratic cases");
    cout<<"quadratic unprojected radial solves="<<count<<"\n";
}
