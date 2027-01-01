// Display data from the same interval routine. No change to its predicates.
#define main certificate_main
#include "../src/cert.cpp"
#undef main
int main(){
    bits=512;
    flint_set_num_threads(1);
    for (bool old: {false,true}){
        vector<Profile> cells;
        for(int i=0;i<2048;i++){
            D t=cell(i,2048,true);
            cells.push_back(old?report(t):fresh(t));
        }
        for(int i=0;i<512;i++){
            auto r=strip(cells,cell(i,512,false),512,old,false);
            if(r.bad) return 1;
            printf("%s %d ",old?"comparison":"exterior",i);
            r.lower.print(); printf(" ");r.q.print();puts("");
        }
    }
    flint_cleanup_master();
}
