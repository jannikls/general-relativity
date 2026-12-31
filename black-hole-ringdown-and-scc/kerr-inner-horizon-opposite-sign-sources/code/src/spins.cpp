B high(Kerr k,int l,int m,B W,int count,ostream&out){
 require(PI()*(W-m*k.u)/k.h>1&&PI()*(2*k.t*W-m*k.a)/k.d>1);
 require(3*W>W+2*k.u);
 int n=24;
 B cost,top=-10000;
 for(int i=1;i<=n;i++){
  B lo=B(i-1)/(n*W),hi=B(i)/(n*W),u=small(hi,large(lo,2*k.a/(l*(l+1))));
  B e=l*(l+1)*sqr(u)-4*k.a*u-sqr(k.a);
  B r=large(rate(k,m,lo,hi,e,ht(k)),-2*PI()*(2-large(0,m*k.a)*hi)/k.d);
  B w=1/hi;
  require(-r>4/w);
  top=large(top,r*w);
  B v=k.f*8*(w+2*k.u)*13*sqr(B(l)+w)*exp(r*w)/(-r-3/w);
  if(count)v=k.f*31200*powi(w,4)*exp(r*w)/(-r-4/w);
  cost=cost+v;
 }
 out<<" W="<<W.guess()<<" exponent="<<top.guess()<<" high="<<cost.str(6);
 return upper(cost);
}
B far(Kerr k,int L,int m,ostream&out){
 B u=B(3)/5,b=L*u;
 require(sqr(B(L)+B(1)/2)-8-k.a*L-(15+sqr(k.a))*sqr(B(L))/32>sqr(b));
 require(sqrt(1-4/sqr(b))*(2*b-3)*(2*b-1)/((2*b+3)*(2*b+1))>B(1)/10);
 require(16*u>k.d);
 B s=2*PI()/k.d-k.d;
 B h=2*u*log(2*s/k.d);
 B logM=h*L-PI()*m*k.a/k.d-log(B(10));
 B r=powi(B(L+1)/L,4)*exp(-h/2);
 require(r<1&&logM>1&&k.h<1&&2*k.u<3);
 B low=k.f*13*sqr(B(5*L)/4)*B(L)/4*16*(B(L)/4+5)*exp(-logM/2)/(1-r);
 out<<" inf="<<low.str(7);
 return inflate(B(),low+high(k,L,m,B(L)/4,true,out));
}
B mode(Kerr k,int s,int l,int m,ostream&out){
 if(l==24)return far(k,l,m,out);
 int w10=m<0?(s==800?(l<4?22:14):14):
   s==800?(l<4?64:l<6?56:l<8?48:l==8?41:l==9?37:30):
   s==900?(l<5?40:l<7?34:24):s==990?(l<6?21:17):(l<5?32:l<7?27:21);
 if(l>=12&&m>0)w10=s==800?30:s==900?24:s==990?17:21;
 B W=B(w10)/10;
 B top=high(k,l,m,W,0,out);
 Budget z;
 B a,cost;
 for(int i=1;i<=80;i++){
   B b=W*i/80,t=vertlog(k,l,m,a,b);
   if(!(t>1))break;
   B e=vertcharge(k,l,m,a,b,t);
   if(!(e<decimal("1e-6")))break;
   a=b;cost=cost+e;
 }
 if(m>0&&a<B(1)/100){
   a=B(1)/100;
   B M=tiny(k,a,m);require(M>1);
   cost=vertcharge(k,l,m,0,a,M);
 }
 out<<" from="<<a.guess()<<" vertical="<<cost.str(6);
 B cut=m>0?m*k.o+12*k.d/(2*PI()*k.t):B(0);
 if(a<cut){
   z.scatter=bandintegral(k,l,m,a,cut,true,z);
   out<<" ext="<<z.scatter.str(8);a=cut;
 }
 if(a<W)z.plain=bandintegral(k,l,m,a,W,false,z);
 out<<" main="<<z.plain.str(8)<<" ng="<<z.gn<<" na="<<z.an;
 return inflate(z.plain+z.scatter,cost+top);
}
int main(int argc,char**argv){
 flint_set_num_threads(1);
 int nt=atoi(argv[1]);for(int arg=2;arg<argc;arg++){int s=atoi(argv[arg]);require(nt>=1&&nt<=8);
 cout<<"FLINT "<<flint_version<<" spin="<<s<<" workers="<<nt<<endl;
 for(int prec:{256,512}){
  bits=prec; Kerr k=spin(B(s)/1000);
  atomic<int> next{0},failed{0};
  mutex mu;vector<B> values(46);
  auto run=[&](){
   for(int i;(i=next++)<46;){
     int l=2+i%23,m=i<23?2:-2; if(s==800 && m==2)continue;
     stringstream out;out<<"MODE "<<prec<<" "<<l<<" "<<m;
     try{
       values[i]=mode(k,s,l,m,out);
       out<<" value="<<values[i].str(12);
     }catch(exception&e){failed++;out<<" FAIL "<<e.what();}
     lock_guard<mutex> lk(mu);cout<<out.str()<<endl;
   }
   flint_cleanup();
  };
  vector<thread> team;
  for(int j=0;j<nt;j++)team.emplace_back(run);
  for(auto&t:team)t.join();
  if(failed){cout<<"INCOMPLETE "<<prec<<" "<<s<<endl;break;}
  B C;for(auto&v:values)C=C+v;
  cout<<(s==800?"NEGATIVE_M ":"TOTAL ")<<prec<<" "<<s<<" "<<C.str(14)<<endl;
 }
 } flint_cleanup_master();
}
