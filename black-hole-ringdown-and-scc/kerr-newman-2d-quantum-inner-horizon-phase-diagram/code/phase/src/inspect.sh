set -eu
export TMPDIR="$PWD"
sed '/part.total+=p.total/i\
     if(std::abs(p.total*weight)>1e-5 || std::abs(p.horizon*weight)>1e-5) std::cout<<m<<" "<<w<<" "<<hi<<" "<<weight*p.total<<" "<<weight*p.incoming<<" "<<weight*p.horizon<<std::endl;
' survey.cpp >inspect.cpp
c++ -std=c++17 -DDBL -O3 -ffp-contract=off -fno-strict-aliasing inspect.cpp -o inspect
./inspect .99 .05 2 7 7 10 1 9
