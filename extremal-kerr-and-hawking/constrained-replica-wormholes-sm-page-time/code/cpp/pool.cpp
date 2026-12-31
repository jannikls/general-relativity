// Scheduling only. Each child has its own single-threaded FLINT instance.
#include <iostream>
#include <vector>
#include <atomic>
#include <string>
#include <thread>
#include <cstdlib>
int main(){
  std::vector<std::string> jobs;
  for (int l=7;l>=0;--l) for(int s:{1,0,2,4}) if(l>=s/2) for(int b:{512,256})
     jobs.push_back(std::to_string(b)+" "+std::to_string(s)+" "+std::to_string(l));
  std::atomic<size_t> next{0};
  std::atomic<bool> failed{false};
  auto run=[&](){
    while(!failed){
      size_t i=next++;
      if(i>=jobs.size())break;
      auto name=std::to_string(i);
      if(std::system(("./pure "+jobs[i]+" > raw"+name+" && ./safe "+jobs[i]+
        " > alt"+name+" && cmp raw"+name+" alt"+name).c_str())){failed=true;break;}
      std::cerr << ("checked "+jobs[i]+"\n");
    }
  };
  std::thread a(run),b(run),c(run);
  run();
  a.join();b.join();c.join();
  if(failed)return 1;
  for(size_t i=0;i<jobs.size();++i){
     std::cout<<"RUN "<<jobs[i]<<std::endl;
     if(std::system(("cat raw"+std::to_string(i)).c_str()))return 1;
  }
}
