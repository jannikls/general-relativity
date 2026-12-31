#define MODES
#include "helical.cpp"
string modes(int bits,int k,int order,int speed){
 prec=bits;State y;B h0=sqrt(16*(1-cos(B("1.05")))/3),q=h0/30;
 y[A]=1;y[R]=1;y[V]=5*h0/C;y[SI]=sin(B("1.05"));y[CO]=cos(B("1.05"));y[F]=q;y[E]=q*h0;
 y[H]=sqrt((sq(y[V])/2+16*(1-y[CO])+3*(sq(y[E])+sq(g*sq(q)))/2)/3);
 for(int j=0;j<2;j++){
    int i=BASE+16*j;B b=1/(2*sqrt(B(k)));
    y[i]=b;y[i+1]=-y[H]*b;y[i+5]=-k*b;y[i+10]=b;y[i+15]=-k*b;
 }
 B eta=0,top=0,defect=0,etaRH=0,hr=0,ar=0,spec=0,rd=0;
 int steps=0;
 ostringstream o;o<<"flint="<<flint_version<<" prec="<<bits<<" validated=1 k="<<k<<" order="<<order<<" speed="<<speed<<"\n";
 o<<"eta a k_over_aH P_plus P_minus reduced_G integral defect\n";
 for(int ph=0;ph<2;ph++){
    Taylor ode(k,ph,order);
    vector<B> targets;
    if(!ph)for(auto s:{"0","0.3","0.5","0.6","0.64","0.675","0.677","0.679"})targets.push_back(B(s));
    else{
      etaRH=eta;hr=y[H];ar=y[A];rd=3*sq(hr*ar);
      for(int j=0;j<8;j++){int i=BASE+4*j;spec=spec+sq(ar)*(sq(y[i])+sq((y[i+1]+hr*y[i])/k));}
      for(auto s:{"0.70","0.73","0.80","1","1.5"})targets.push_back(B(s));
    }
    for(B end:targets){
     bool more=eta<end;
     while(more){
       double freq=ph?max(double(k),y[H].mid()):max({double(k),y[H].mid(),60.*abs(y[F].mid()),9.*abs(y[V].mid()),y[A].mid()});
       B h=B(1)/int(ceil(speed*freq));
       bool last=!(eta+h<end);if(last)h=end-eta;
       while(!ode.step(y,h,true)){h=h/2;last=false;require(h.mid()>1e-11,"tube");}
       eta=last?end:eta+h;more=!last;steps++;
       B G=0;
       for(int j=0;j<8;j++){int i=BASE+4*j;G=G+(j<4?k:-k)*(sq(y[i+1])-sq(k*y[i]));}
       require((G-y[Q]).zero(),"defect");
       defect=mx(defect,abs(G-y[Q]).upper());top=mx(top,abs(G).upper());
       require(defect<B("1e-7"),"wide at "+eta.str()+" "+defect.str());
     }
     B G=0,ps[2];
     for(int j=0;j<8;j++){
       int i=BASE+4*j;G=G+(j<4?k:-k)*(sq(y[i+1])-sq(k*y[i]));
       ps[j/4]=ps[j/4]+sq(y[i]);
     }
     B norm=B("4e-10")*cube(B(k))/sq(pi());
     o<<eta<<" "<<y[A]<<" "<<k/y[H]<<" "<<ps[0]*norm<<" "<<ps[1]*norm<<" "<<G<<" "<<y[Q]<<" "<<G-y[Q]<<"\n";
     if(ph)require((y[A]-ar*(1+hr*(eta-etaRH))).zero(),"RD transfer");
    }
 }
 B temp=sqrt(sqrt(30*rd*B("1e10")/(sq(pi())*B("106.75"))));
 B aS=B("2.435323e13")*temp/B("131.7"),entropy=2*sq(pi())*B("106.75")*cube(temp)/45;
 B Y=(B(28)/79*3/(384*sq(pi())))*B("4e-10")*cube(B(k))/sq(pi())*cube(B(k))*spec*(1+sq(ar*hr/(aS*k)))/(sq(aS)*entropy);
 o<<"steps "<<steps<<" max_sampled "<<top<<" max_abs_defect "<<defect<<" sum_amplitude_sq "<<spec<<" a_sph "<<aS<<" Y_per_dlnk_bound "<<Y<<" eta_per_dlnk_bound "<<Y*B("7.04")<<"\nPASS\n";return o.str();
}
int main(int argc,char**argv){
 int bits=atoi(argv[1]);string one,two;
 thread a([&](){one=modes(bits,16,42,8);});
 thread b([&](){two=modes(bits,32,46,9);});
 a.join();b.join();cout<<one<<two;
}
