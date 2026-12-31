#include <thread>
#include <atomic>
#include <string>
#include <vector>
#include <cstdlib>
#include <iostream>
int main(){
 std::vector<std::string> jobs;std::string j;
 while(std::getline(std::cin,j))if(!j.empty())jobs.push_back(j);
 std::atomic<size_t> next{0};std::atomic<int> bad{0};
 auto run=[&]{for(;;){size_t i=next++;if(i>=jobs.size())break;
 if(std::system(jobs[i].c_str())){std::cerr<<"failed "<<jobs[i]<<"\n";bad++;}}};
 std::thread a(run),b(run);run();a.join();b.join();return bad?1:0;
}
