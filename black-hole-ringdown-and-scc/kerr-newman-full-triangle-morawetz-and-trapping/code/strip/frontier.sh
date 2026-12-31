#!/bin/bash
# Specialize the same verifier to the original multiplier with the exact vertex test.
# The files below are generated in the scratch working directory.
set -eu
sed -e 's/Model eta=polys.size()==2?Model(1):Model(Ball(1)\/10);/Model eta=Model(1);/' \
    -e 's/Ball(i)\/100,Ball(i+1)\/100/(i==8?Ball(8219448)\/100000000:Ball(i)\/100),Ball(i+1)\/100/' \
    -e 's/dep>=10/dep>=22/' -e 's/depth>=22/depth>=54/' check.cpp > frontier.cpp
