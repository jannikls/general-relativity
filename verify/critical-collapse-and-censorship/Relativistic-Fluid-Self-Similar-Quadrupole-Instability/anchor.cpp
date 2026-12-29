// Confirm that the independently computed Newtonian solution belongs to
// the uniqueness box at the closed left endpoint of the first pressure panel.
#define main certificate_main
#include "ori_piran_cert.cpp"
#undef main
int main() {
    try {
        Precision precision_guard(288);
        V p = background(0,0,158);
        const long lo[] = {29974483148154816L, -13411172805800462L};
        for (int i=0;i<2;++i) {
            A x=p[i].range();
            require(abs(x-rat(lo[i],10000000000000000L))<A("2e-16"),"anchor");
            cout << "zero-pressure coordinate " << i << " " << x.canonical(16) << "\n";
        }
        tape.clear(); tape.shrink_to_fit(); flint_cleanup_master();
        return 0;
    } catch (const exception &e) {
        cerr << e.what() << "\n";
        return 1;
    }
}
