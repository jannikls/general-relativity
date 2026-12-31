struct Task {int l,m;B a,b;bool ext;};
void test(B spin0,int workers){
 Kerr k=spin(spin0);vector<Task> tasks;B totals;
 stringstream s;
 B S=soft(k,s);cout<<"S "<<S.str(20)<<endl;
 for(int m:{2,-2}){
   totals=totals+far(k,24,m,s);
   for(int l=2;l<=23;l++){
    int w10=m<0?14:l<5?36:l<7?31:l<9?26:21;
    B W=B(w10)/10;
    B top=high(k,l,m,W,0,s);
    B a,cost;
    int cells=160;
    for(int i=1;i<=cells;i++){
      B b=W*i/cells,t=vertlog(k,l,m,a,b);
      if(!(t>1))break;
      B e=vertcharge(k,l,m,a,b,t);
      if(!(e<decimal("2e-14")))break;
      a=b;cost=cost+e;
    }
    if(m>0){
     B start=l==2?decimal("0.00015"):l==3?decimal("0.0009"):l==4?decimal("0.003"):decimal("0.006");
     if(a<start){
       a=start;B M=tiny(k,a,m,l);require(M>1);
       cost=vertcharge(k,l,m,0,a,M);
     }
    }
    totals=inflate(totals,top+cost);
    cout<<"TAIL "<<l<<" "<<m<<" from="<<a.str(6)<<" low="<<cost.str(6)<<" high="<<top.str(6)<<endl;
    B cut=m>0?m*k.o+32*k.d/(2*PI()*k.t):B(0);
    auto make=[&](auto&& make,B x,B y,bool ex)->void{
      Cell c(k,l,m,(x+y)/2,(y-x)/2);
      if(c.ok(ex)){tasks.push_back({l,m,x,y,ex});return;}
      require(y-x>decimal("1e-10"));
      make(make,x,(x+y)/2,ex);make(make,(x+y)/2,y,ex);
    };
    if(a<cut){make(make,a,cut,true);a=cut;}
    if(a<W)make(make,a,W,false);
   }
 }
 cout<<"PLAN "<<tasks.size()<<" initial="<<totals.str()<<endl;
 atomic<int> next{0},failed{0};
 mutex mu;
 vector<B> result(tasks.size());
 auto run=[&](){
   for(int i;(i=next++)<(int)tasks.size();){
    auto&t=tasks[i];Budget b;stringstream out;
    out<<"CELL "<<i<<" "<<t.m<<" "<<t.l<<" "<<t.a.str(8)<<" "<<t.b.str(8);
    try{
     result[i]=bandintegral(k,t.l,t.m,t.a,t.b,t.ext,b);
     out<<" "<<b.an<<" "<<b.gn<<" value="<<result[i].str(19)<<" rad="<<radius(result[i]).str(6);
    }catch(exception&e){failed++;out<<" FAIL "<<e.what();}
    lock_guard<mutex> lk(mu);cout<<out.str()<<endl;
   }
   flint_cleanup();
 };
 vector<thread> team;
 for(int j=0;j<workers;j++)team.emplace_back(run);
 for(auto&t:team)t.join();
 if(failed){cout<<"INCOMPLETE "<<failed<<endl;return;}
 for(auto&v:result)totals=totals+v;
 cout<<"FINAL "<<bits<<" "<<spin0.str(16)<<" opt="<<totals.str(18)<<" raw="<<(totals-S).str(18)
     <<" lo="<<lower(totals-S).str(15)<<" hi="<<upper(totals-S).str(15)<<endl;
}
int main(int argc,char**argv){
 flint_set_num_threads(1);
 int n=atoi(argv[1]);require(n>=1&&n<=12);
 cout<<"FLINT "<<flint_version<<" workers="<<n<<endl;
 for(int p:{256,512})for(int j=2;j<argc;j++){
  bits=p;cout<<"BEGIN "<<p<<" "<<argv[j]<<endl;
  test(decimal(argv[j]),n);
 }
 flint_cleanup_master();
}
