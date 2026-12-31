set -eu
cxx=${CXX:-clang++}
flags="-I. -std=c++20"
if test "$(uname)" = Darwin; then flags="$flags -I/opt/homebrew/include -L/opt/homebrew/lib -Wno-deprecated-declarations -Wno-deprecated-literal-operator"; fi
$cxx $flags -O3 -DNDEBUG scatter.cpp -lflint -lmpfr -lgmp -o scatter
$cxx -std=c++20 -pthread ensemble.cpp -o ensemble
./ensemble
