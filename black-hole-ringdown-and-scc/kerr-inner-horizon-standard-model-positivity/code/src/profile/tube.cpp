namespace common_dummy {}
#include "ball.hpp"
#include <mutex>
#include <complex>
namespace sector {
#define main cone_run
#include "cone.cpp"
#undef main
}
namespace strip {
#define main join_run
#include "join.cpp"
#undef main
}
int main(int argc,char**argv){if(sector::cone_run(argc,argv))return 1;return strip::join_run(argc,argv);}
