#pragma once
#include "multiball.hpp"
#include <thread>
#include <mutex>
#include <atomic>
#include <fstream>
#include <sstream>
B realball(double x){B t;arb_set_d(t.x,x);return t;}
B sqrpos(B x){B b;arb_abs(b.x,x.x);return sqr(b);}
B absolute(B x){B b;arb_abs(b.x,x.x);return b;}
using Row=vector<int>;
using BS=vector<B>;
template<typename F>int parallel(char**av,string name,F job){
 basebits=bits=atoi(av[1]);int n=atoi(av[2]);name=av[3];
 ifstream in("data/"+name+".txt");require(in.good());
 vector<Row> tasks;
 for(string s;getline(in,s);){
  stringstream ss(s);Row r;for(int x;ss>>x;)r.push_back(x);
  if(r.size())tasks.push_back(r);
 }
 cout<<"BEGIN "<<name<<" "<<bits<<" "<<tasks.size()<<" FLINT "<<flint_version<<endl;
 atomic<int> idx{0},failed{0};
 mutex output;
 auto loop=[&](){
  for(int j;(j=idx++)<(int)tasks.size();){
   bits=basebits; stringstream report;
   try{job(tasks[j],report);}
   catch(exception&e){failed++;report<<" ERROR "<<e.what();}
   lock_guard<mutex> lk(output);
   cout<<"ROW "<<basebits<<" "<<j;for(int x:tasks[j])cout<<" "<<x;cout<<" : "<<report.str()<<endl;
  }
  flint_cleanup();
 };
 vector<thread> team;for(int i=0;i<n;i++)team.emplace_back(loop);
 for(auto&t:team)t.join();
 return failed?1:0;
}
