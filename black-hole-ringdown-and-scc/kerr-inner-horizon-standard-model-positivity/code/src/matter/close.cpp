#include "mesh.hpp"
B J; // set at working precision in main
B H(B T,B G){
 require(T>decimal("1.69"));
 return decimal("1.005")*J*G*T*exp(-2*PI()*T)/(2*PI()-3/T);
}
B thermal(B l,B m,B T){
 B c=m+decimal("2.2")*T,b=sqr(c+1)/2+l+1;
 B a=PI()*b+2*sqrt(l*(l+1)+2*b+1);
 if(m>1)a=small(a,(l*(l+1)+sqr(c)+2*c)/(m-1));
 return H(T,a);
}
B other(){
 B d=decimal("0.90"),w=decimal("0.306"),e=1000,D=d*w;
 B k=decimal("0.235")*(log(decimal("1.88")/D)-1)-D/4;
 require(k>decimal("0.14"));
 require(1-2/sqr(e)-2*w/e-(15+decimal("0.25"))*sqr(w)/2>sqr(decimal("0.47")));
 require((w-decimal("0.214"))/decimal("4.34")>decimal("0.021"));
 B q=1+1/e,T=14;
 B a=2*J*1002000*200*powi(3300+5*T,4)*decimal("1.005")*T*exp(-2*PI()*T)/5;
 B b=J*(3*e)*e*200*powi(2*e,4)*40*(1+2*e)*exp(-k*e)/(1-powi(q,7)*exp(-k));
 B r=decimal(".021");
 B c=J*(3*e)*200*powi(4*e,4)*decimal("1.005")*r*e*exp(-2*PI()*r*e)/5/(1-powi(q,6)*exp(-2*PI()*r));
 require(a>0&&b>0&&c>0);
 cout<<"outer "<<a.str(9)<<" "<<b.str(9)<<" "<<c.str(9)<<endl;
 return a+b+c;
}
B value(istream&f){string t;f>>t;require(f);B q=decimal(t.c_str());require(!(q<0));return q/decimal("1e12");}
int main(int,char**v){
 bits=atoi(v[1]);J=decimal(".123");
 require((1+sqr(decimal("4.28")))/(16*sqr(PI()))<J);
 ifstream f("data/"+string(v[3])+".txt");
 cout<<"FLINT "<<flint_version<<" bits "<<bits<<endl;
 B tail=other();
 int m;f>>m;require(f&&m>0&&m<100);
 BS terms(m);vector<int> species(m);
 for(int j=0;j<m;j++){
  int s,n,k;f>>s>>n>>k;require((s==1||s==2)&&n>500&&k==1994);
  species[j]=s;B A,B0;
  for(int i=0;i<n;i++){
   int M,L,t;f>>M>>L>>t;require(f&&L>=M&&M>0&&t>=170&&t<=290);
   A=A+thermal(half(L),half(M),B(t)/100)+thermal(half(L),half(M),decimal("2.90"));
  }
  for(int i=0;i<=k;i++){
   int M,t;
   if(i<k){f>>M>>t;require(f&&t>=26&&t<=58);}
   else{M=4000+s;t=58;}
   require(M==12+s+2*i);
   B x=half(M),T=B(t)/10,C=1+decimal("2.2")*T/x;
   B cap=(100+10/x+sqr(C)+2*C/x)/(1-1/x);
   require(cap<170);
   B fee=2*H(T,10*cap*sqr(x));
   if(i==k){
    B ratio=powi(1+1/x,3)*exp(-2*PI()*T/x);require(ratio<1);fee=fee/(1-ratio);
   }
   B0=B0+fee;
  }
  terms[j]=A+B0+tail;
  cout<<"menu "<<j<<" spin2 "<<s<<" direct "<<A.str(10)<<" groups "<<B0.str(10)<<" sum "<<terms[j].str(10)<<endl;
 }
 int n;f>>n;require(n==13||n==27);
 for(int i=0;i<n;i++){
  int a;f>>a;require(a==3740+i*20);
  B loss[2];
  for(int s=1;s<=2;s++){
   int j;f>>j;require(f&&j>=0&&j<m&&species[j]==s);
   B t=terms[j];for(int c=0;c<3;c++)t=t+value(f);
   loss[s-1]=upper(t);
  }
  B u=loss[0]+loss[1],w=3*loss[0]+loss[1];
  cout<<"ROW "<<bits<<" "<<a<<" W "<<loss[0].str(11)<<" P "<<loss[1].str(11)<<" one "<<u.str(11)<<" three "<<w.str(11)<<endl;
 }
 string end;require(!(f>>end));
}
