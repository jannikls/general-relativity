#include "direct.hpp"
void mass_scan(const Angular&A){
 ifstream in("roots.txt");int k,n,count=0;
 string id;
 while(in>>k>>id>>n){
   B m(id),eps("1e-"+to_string(k)),h("2e-13");
   B a=shoot(A,m-h,eps),b=shoot(A,m+h,eps);
   need(a.sign()*b.sign()==-1,"anchor "+id+" "+a.out()+" "+b.out());
   Phase p(A,m);
   B error=p.eps(n)/eps-1;
   need(magb(error)<(k==2?B(".0014"):B(".00006")),"law label "+id+" "+error.out());
   cout<<"ANCHOR "<<k<<" "<<id<<" "<<n<<" "<<a.out(6)<<" "<<b.out(6)<<" "<<error.out(12)<<endl;
   count++;
 }
 need(count==27,"anchors");
}
void tower(const Angular&A,string id,Phase&p){
 int first=(id=="2.3"||id=="0.5")?3:6;
 B prev=0;
 for(int n=first;n<=(id=="2.3"?24:20);n++){
   if(n<10&&n>first+1)continue;
   B e=p.eps(n),c=0,h("1e-37");
   if(n<13){
    B w=shoot(A,p.m,mid(e)),step("1e-13");
    B slope=(shoot(A,p.m,mid(e*(1+step)))-w)/step;
    c=mid(-w/slope);
    h=B("1e-48")+magb(c)*B("1e-9");
   }
   B l=mid(e*(1+c-h)),r=mid(e*(1+c+h));
   B a=shoot(A,p.m,l),b=shoot(A,p.m,r);
   need(a.sign()*b.sign()==-1,"root "+id+" "+to_string(n)+" "+a.out()+" "+b.out()+" "+c.out());
   B err=hull(l,r)/e-1;
   // Avoid interval dependency in this last quotient by using the endpoint hull.
   err=hull(l/e-1,r/e-1);
   bool exception=(n==10&&(id=="1.4"||id=="1.4366"));
   if(n>=10)need(exception?err<B("-1e-30"):magb(err)<B("1e-30"),"claimed tolerance "+err.out());
   if(n>=20)need(magb(err)<B("1e-35"),"deep");
   B T=e/(4*pi()*(1+e));
   cout<<"ROOT "<<id<<" "<<n<<" "<<e.out(40)<<" "<<T.out(40)<<" "<<a.out(6)<<" "<<b.out(6)<<" "<<err.out(13)<<endl;
   if(n==first+1){
    B slope=err/sq(e)-prev,theory=p.slope(A);
    need(magb(slope/theory-1)<B("1e-5"),"drift "+slope.out()+" vs "+theory.out());
    cout<<"DRIFT "<<id<<" "<<first<<" "<<slope.out(12)<<" "<<theory.out(15)<<endl;
   }
   prev=err/sq(e);
 }
}
int main(int argc,char**argv){
 try{need(argc>1,"bits");bits=stoi(argv[1]);need(bits==256||bits==512,"precision");flint_set_num_threads(1);
 cout<<"BITS "<<bits<<" FLINT "<<flint_version<<endl;
 model();
 Angular op(bits==256?50:77);
 for(string id:{"0.4","0.5","0.7","1.0","1.2","1.4","1.4366","1.6","1.8","2.0","2.2","2.3","2.4"}){
  Phase p(op,B(id));p.show(op,id);
 }
 mass_scan(op);
 for(string id:{"1.4","2.3","1.0","1.4366","0.5","2.0"}){
   Phase p(op,B(id));tower(op,id,p);
 }
 cout<<"DONE"<<endl;
 }catch(exception&e){cerr<<"FAIL "<<e.what()<<endl;return 1;}
 flint_cleanup();return 0;
}
