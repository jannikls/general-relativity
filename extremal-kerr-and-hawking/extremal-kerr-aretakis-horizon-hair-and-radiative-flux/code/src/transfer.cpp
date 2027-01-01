#define main inverse_driver
#include "evolve.cpp"
#undef main
int main(){
 mpf_set_default_prec(512);
 Pencil pen(16,3);
 cout << setprecision(115);
 for(int den:{1,8,1024}){
  auto v=pen.transfer(R(1)/den);
  cout<<den;
  for(const auto& z:v)cout<<" "<<z;
  cout<<"\n";
 }
 for(int K:{80,96,112,128}){
   auto w=weights(K);
   R a=0,b=0;
   for(int j=1;j<=K;j++){a+=w[j];b+=w[j]/j;}
   cout <<"K "<<K<<" "<<a<<" "<<b<<"\n";
 }
}
