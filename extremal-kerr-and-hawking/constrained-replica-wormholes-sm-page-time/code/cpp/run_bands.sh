set -eu
cxx=${CXX:-clang++}
flags="-I. -std=c++20"
if test "$(uname)" = Darwin; then flags="$flags -I/opt/homebrew/include -L/opt/homebrew/lib -Wno-deprecated-declarations -Wno-deprecated-literal-operator"; fi
libs="-lflint -lmpfr -lgmp"
$cxx $flags -O3 -DNDEBUG purity.cpp $libs -o pure
$cxx $flags -O1 -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all -ftrapv purity.cpp $libs -o safe
$cxx -std=c++20 -pthread pool.cpp -o pool
export ASAN_OPTIONS=halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1
./pool
