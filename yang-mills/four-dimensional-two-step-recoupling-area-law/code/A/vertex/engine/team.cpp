#include <thread>
#include <string>
#include <vector>
#include <cstdlib>
#include <iostream>
#include <atomic>
using namespace std;
int main(){
 vector<thread> w;
 atomic<bool> bad=false;
 for(int i=0;i<13;i++)w.emplace_back([i,&bad]{
   string c="S6=s6 ./tab3_5 r5 max5 2 1e-10 part"+to_string(i)+" "+to_string(i)+" 13 high 1311";
   if(system(c.c_str())) bad=true;
 });
 for(auto &t:w)t.join();
 return bad;
}
