#include "axis.hpp"
#include "grid.hpp"
int main(int argc,char** argv){
    try{
        require(argc==2,"job");std::string task(argv[1]);int k=task.at(1)-'0';
        if(task[0]=='r')real(k,task.at(2)-'1');
        else if(task[0]=='b')branch(k);
        else if(task[0]=='a')axis(k);
        else if(task[0]=='s')sweep(std::stoi(task.substr(1)),48);
        else if(task[0]=='g')strip(std::stoi(task.substr(1)),48);
        else throw std::domain_error("job");
        flint_cleanup_master();return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
