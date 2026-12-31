// Alternate Sturm test. Work backwards in a larger compression, storing
// squared links and factoring one link out of each first off-diagonal.
// Only the two endpoints (including the worker's choice of shifts) are shared.
thread_local long calls, backward, tighter, slopes, cuts, thermal, nslab;
B recheck(int m,int ell,B c){
 B bracket=energy(m,ell,c);
 int k=ell-m, last=ell+43+int(c.guess());
 B w=c*(c+4),cc=c*c,lo=lower(bracket),hi=upper(bracket);
 B gap=(last+1)*(last+2)-lo-w;
 require(gap>0);
 B penalty=w*w/gap;
 B link2=0,diagNext=0;
 B piv[2][2]={{1,1},{1,1}},edge[2]={0,0};
 int counts[2]={};
 auto link=[m](int j){B v=B(j)*j;return (1-4/v)*(v-B(m)*m)/(4*v-1);};
 diagNext=B(-2*m)/((last+1)*(last+2));
 B ahead=link(last+1);
 for(int j=last;j>=m;--j){
  B d=B(-2*m)/(j*(j+1)),here=link(j);
  B diag=j*(j+1)+c*(4*d-c*(here+d*d+ahead));
  B e=(j==last)?B():4*c-cc*(d+diagNext);
  for(int s=0;s<2;s++){
   B cross=e+cc*link2*edge[s]/piv[s][1];
   B test=diag-(s?hi:lo)-(j>=last-1&&!s?penalty:B(0))
          -ahead*(cross*cross/piv[s][0]+cc*cc*link2/piv[s][1]);
   require(test>0 || test<0);
   counts[s]+=test<0;
   piv[s][1]=piv[s][0];piv[s][0]=test;edge[s]=cross;
  }
  link2=(j==last)?B():ahead;ahead=here;diagNext=d;
 }
 require(counts[0]==k && counts[1]==k+1);
 ++calls;
 return bracket;
}
