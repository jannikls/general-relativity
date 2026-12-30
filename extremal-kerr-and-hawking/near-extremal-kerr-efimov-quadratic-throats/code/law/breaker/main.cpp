#include "direct.hpp"
int main(int argc,char**argv){
 try{
 bits=stoi(argv[1]);flint_set_num_threads(1);
 Angular A(bits==256?50:77);
 for(string id:{"1.4","1.4366"}){
   B m(id);Phase p(A,m);B e=p.eps(10);
   if(id=="1.4"){
    int sign=0;B R=B("1476.625")/B("1.616255e-35"),cut=2*pi()/(sq(R)-2*pi());
    for(int j=-1;j<52;j++){
     B eps=j<0?B("0.18"):mid(p.eps(j)*rat(4,5));
     B test=shoot(A,m,eps);
     cout<<"SOLAR "<<bits<<" "<<j<<" "<<eps.out(18)<<" "<<test.out(10)<<endl;
     need(eps>cut&&test.sign()&&sign!=test.sign(),"solar crossing");sign=test.sign();
    }
   }
   B domain=wide(e,e*B("1e-30"));
   B u=sq(m),e2=sq(domain),c=m*sqrt(1-e2),d=wide(A.nu(mid(c)),10*rad(c))-u;
   B s=sqrt(d-rat(1,4)),y=68/m;
   int N=bits==256?131:235;
   Step exterior(u,d,y,e2,e2/sq(y),s);
   vector<Mat> stack;int n=0;
   while(y>256*domain){
    Step loc(u,d,y,e2,e2/sq(y),s);
    Mat W=loc.matrix(rat(-5,32),N);n++;
    for(int k=n;k%2==0;k/=2){W=mult(W,stack.back());stack.pop_back();}
    stack.push_back(W);y=y*rat(27,32);
   }
   Mat W=stack.back();stack.pop_back();
   while(!stack.empty()){W=mult(W,stack.back());stack.pop_back();}
   Vec v1=mv(W,exterior.init(-34)),v2=mv(W,exterior.init(-136));
   B r;
   int parts=64;
   for(int i=0;i<parts;i++){
    B ep=e*(1+B("1e-30")*hull(rat(2*i-parts,parts),rat(2*i+2-parts,parts)));
    Step H(u,d,ep,sq(ep),1,s);
    Vec reg=H.move(H.init(0),rat(1,2),true,2*N);
    B x=y,stop=ep*rat(3,2);
    vector<Mat> st;n=0;
    while(stop<x){
     B next=x*(x>3*ep?rat(27,32):rat(29,32));
     if(!(stop<next))next=stop;
     B t=next/x-1;need(t<0,"direction");
     Step loc(u,d,x,sq(ep),sq(ep/x),s);
     Mat J=loc.matrix(t,N);n++;
     for(int k=n;k%2==0;k/=2){J=mult(J,st.back());st.pop_back();}
     st.push_back(J);x=next;
    }
    Mat Z=st.back();st.pop_back();
    while(!st.empty()){Z=mult(Z,st.back());st.pop_back();}
    auto residual=[&](Vec v){
     Vec w=mv(Z,v);return (reg[0]*w[1]-reg[1]*w[0])/sqrt((sq(reg[0])+sq(reg[1]))*(sq(w[0])+sq(w[1])));
    };
    B l=hull(residual(v1),residual(v2));
    r=i?hull(r,l):l;
   }
   need(r<B("-2e-29")&&r>B("-2e-28"),"excluded range "+r.out(15));
   B lo,hi;arb_get_lbound_arf(arb_midref(lo.x),r.x,bits);arb_get_ubound_arf(arb_midref(hi.x),r.x,bits);
   cout<<"EXCLUDE "<<bits<<" "<<id<<" "<<parts<<" "<<lo.out(10)<<" "<<hi.out(10)<<endl;
 }
 }catch(exception&e){cerr<<"FAIL "<<e.what()<<endl;return 1;}
 cout<<"DONE"<<endl;flint_cleanup();
}
