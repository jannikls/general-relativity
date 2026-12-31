#pragma once
// v is the exact scaled Liouville coordinate centered at 0 or the left well.
// Bound ||P(|v|) psi|| by sum P_j ||v^j psi||, retaining every spill row.
inline A deformation(const vector<A>& coeff,A norm){
 const int df[5]={8,2,10,2,1}, root[3]={15,4,2}, spin[4]={2,8,8,2};
 vector<A> t=coeff;
 A price=0,edge=0;
 for(int j=0;j<=6;j++){
  int c=j<4?2*spin[j]:0;
  for(int i=0;i<3;i++)if(j>=i&&j-i<=4)c+=root[i]*df[j-i];
  A n2=0;vector<A> w(t.size()+1);
  for(size_t i=0;i<t.size();i++){
   n2=n2+sq(t[i]);
   w[i+1]=w[i+1]+sqrt(q(i+1,8))*t[i];
   if(i)w[i-1]=w[i-1]+sqrt(q(i,8))*t[i];
  }
  price=price+c*sqrt(n2/norm);edge=edge+c*pow(A(4),j);
  t.swap(w);
 }
 check(edge<40000,"comparison on [-4,4]");
 return up(price/2000000+pow(A(10),-12));
}
