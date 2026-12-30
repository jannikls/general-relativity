#define main first_check
#include "gate.cpp"
#undef main
int main(int argc,char**argv){
    check(argc==2,"bits");flint_set_num_threads(1);
    prec=stoi(argv[1]);disk("6077","17527");
}
