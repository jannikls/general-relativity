set -eu
cxx=${CXX:-clang++}
flags=""
if test "$(uname)" = Darwin; then flags="-I/opt/homebrew/include -L/opt/homebrew/lib -Wno-deprecated-declarations -Wno-deprecated-literal-operator"; fi
$cxx -std=c++20 -O3 -fno-fast-math $flags cubic.cpp -lflint -lmpfr -lgmp -o cubic
$cxx -std=c++20 -O1 -fsanitize=address,undefined -fno-sanitize-recover=all -ftrapv $flags cubic.cpp -lflint -lmpfr -lgmp -o sanitized
for b in 256 512;do
 ./cubic "$b" > "fast$b"
 ./sanitized "$b" > "safe$b"
 cmp "fast$b" "safe$b"
 cat "fast$b"
done
