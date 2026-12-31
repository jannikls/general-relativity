#!/bin/bash
set -euo pipefail
# Separate validation of the domain extension using the supplied ray verifier on an isolated copy.
sed -e 's/32,139,63,207/50,210,100,310/' -e 's/A(33)\/20/A(3)\/2/g' -e 's/235/360/g;s/160/256/g;s/A(36)/A(49)/g;s/-A(18)/-A(21)/g;s/40\*sqrt(A(40))/56*sqrt(A(56))/g;s/fac\/40/fac\/56/g;s/fac<42/fac<60/g' landau/budget.hpp > budget.hpp
sed -e 's/A(1)\/40/A(1)\/56/;s/)\*40;/)*56;/;s/ budget();/ for(int i=0;i<4;i++)ellipse(i);/' landau/complex.cpp > expanded.cpp
grep -E 'fac|A l=|r=A|Box p|bound\(p|ellipse\(i' budget.hpp expanded.cpp
g++ -O3 -std=c++17 -DNDEBUG -Ilandau expanded.cpp -lflint -lmpfr -lgmp -o expanded
./expanded 512
