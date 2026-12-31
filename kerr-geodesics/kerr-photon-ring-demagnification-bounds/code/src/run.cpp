#include "finite.hpp"
int main(int argc,char**argv){
    check(argc==2,"bits");prec=stoi(argv[1]);check(prec==256||prec==512,"precision");
    cerr<<"FLINT "<<flint_version<<" bits "<<prec<<" std::thread workers 4"<<endl;
    extremum();
    ifstream input("seeds.tsv");vector<string> seeds;string seed;
    while(input>>seed)seeds.push_back(seed);
    check(seeds.size()==73,"seeds");staticLaws(seeds.front());seeds.erase(seeds.begin());
    twin(seeds);finite(seeds);precisionLaw();
    vector<pair<int,int>> jobs={{0,0}};
    for(int a:{2500,5000,7500,9000,9900,9999})for(int i:{0,17,30,50,70,90})jobs.emplace_back(a,i);
    atomic<size_t> next{0};
    vector<thread> pool;
    for(int i=0;i<4;i++)pool.emplace_back([&]{
        while(true){auto j=next++;if(j>=jobs.size())break;
            runKerr(jobs[j].first,jobs[j].second);
        }
        flint_cleanup();
    });
    for(auto& t:pool)t.join();
    continuum(17,1024,".0000024");continuum(30,512,".0001");
    for(auto& row:rows)cout<<row.first<<"\t"<<row.second<<"\n";
    cerr<<"PASS "<<rows.size()<<endl;
}
