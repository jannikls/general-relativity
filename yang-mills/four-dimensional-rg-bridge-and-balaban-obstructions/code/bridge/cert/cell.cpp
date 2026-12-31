using Edge=pair<int,int>;
struct Cell {
  set<Edge> moves={{1,2},{13,2},{2,4},{4,8}};
  map<Edge,int> tilt={{{3,4},1},{{9,2},1},{{1,8},1},{{5,2},-1},{{1,4},-1},{{3,8},-1}};
  map<Edge,vector<int>> staples;
  vector<int> fixed;
  Cell(){
    set<Edge> anchors;
    for(int i:{1,2,4,8})for(int j:{1,2,4,8})if(i<j)
      for(int x=0;x<16;x++)if(!(x&(i|j))){
        int sign=0,p=0,slots=0;Edge e;
        auto add=[&](int a,int k,int s){
          if(!(a&(k-1)))return;
          if(moves.count({a,k})){
            require(!sign,"adjacent moves");e={a,k};sign=s;
          }else{
            slots++;
            if(tilt.count({a,k}))p+=s*tilt.at({a,k});
          }
        };
        add(x,i,1);add(x+i,j,1);add(x+j,i,-1);add(x,j,-1);
        if(sign){
          if(!slots){require(anchors.insert(e).second,"anchor multiplicity");staples[e].insert(staples[e].begin(),0);}
          else staples[e].push_back(-sign*p);
        }else fixed.push_back(p);
      }
    require(anchors==moves && staples.size()==4 && fixed.size()==12,"conditional dimension");
    for(auto& [e,r]:staples){
      require(r.size()==3 && !r.front(),"anchor");
      cout<<"staple "<<e.first<<" "<<e.second;
      for(int a:r)cout<<" "<<a;
      cout<<"\n";
    }
    require(staples.at({1,2})==vector<int>{0,-3,3},"worst staples");
  }
  A normalization(A beta,A h)const{
    A z=1;
    for(int p:fixed)z=z*expa(beta*(cs(p*h)-1));
    for(auto& [e,r]:staples){
      A a=0,b=0;
      for(int p:r){a=a+cs(p*h);b=b+sn(p*h);}
      A R=sqrt(a*a+b*b);
      require(R>0,"nondegenerate");
      z=z*F(1,beta*R)*expa(-3*beta);
    }
    return z;
  }
};
void cell(){
  Cell C;
  A h=q(1,10),pert=q(1,20),alpha=h+pert;
  A fail=2*pi()/9;
  for(A delta:{q(3,10),q(2,5),A(1)}){
    A margin=1-delta*delta/2;
    for(A b:{q(4,5),q(23,10),A(3),A(4),A(6),A(10)}){
      A m=b*(1+2*cs(3*alpha))*margin;
      require(m>1,"unit target");
      A root=(acs((1/(b*margin)-1)/2))/3;
      require(root>alpha && root<fail,"stability bracket");
      require((b*(1+2*cs(3*root))*margin-1).contains_zero(),"sharp margin");
      A ratio=C.normalization(b,alpha)/C.normalization(b,h);
      require(ratio>0 && ratio<1,"ratio");
      cout<<"cell";show("b",b);show("delta",delta);show("lambda",m,20);
      show("ratio",ratio,22);show("eps1",2*sn((root-h)/2),20);
      show("eps0",2*sn((fail-h)/2),20);cout<<"\n";
    }
  }
  require(abs(1+2*cs(3*fail))<power(q(1,10),60),"lost mode");
  A sa=q(1,2);
  require(1+2*cs(3*sa)<q(6,5),"factor 3 obstruction");
  cout<<"break";show("hflat",fail);show("eps",2*sn(pert/2));show("wrong",1+2*cs(sa));
  show("actual",1+2*cs(3*sa));show("cosflip",cs(2));cout<<"\n";
  A R=1+2*cs(3*h),gain=6*cs(3*h)/R,meanGain=gain*u(1,q(23,10)*R);
  require(gain>1 && meanGain>1,"not a contraction");
  cout<<"gain";show("minimizer",gain);show("mean",meanGain);cout<<"\n";
  // Dirichlet graph on the seven remaining vertical links.
  A gap=3-sqrt(A(7));
  A delta=q(1,10),eps=q(1,25);
  A m=gap-power(2*sqrt(A(12))*eps+2*sqrt(A(3))*delta,2)/2;
  A radius=(sqrt(2*gap)-2*sqrt(A(3))*delta)/(2*sqrt(A(12)));
  require(m>0 && radius>eps,"Dirichlet gap");
  cout<<"coupled";show("gap",gap);show("delta",delta);show("eps",eps);
  show("guarantee",radius);show("multiplier",m);show("ratioFloor",expa(-120*q(23,10)*eps*eps));cout<<"\n";
}
