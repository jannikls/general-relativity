set -eu
clang++ -O3 -std=c++17 -dynamiclib -I/opt/homebrew/include model.cpp /opt/homebrew/lib/libflint.dylib -o model.dylib
