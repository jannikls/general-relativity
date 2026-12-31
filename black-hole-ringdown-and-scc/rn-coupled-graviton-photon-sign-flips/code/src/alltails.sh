#!/bin/sh
set -eu
for bits in 256 512; do
 while read -r q n; do ./tail "$q" "$n" "$bits";done <more.txt
done
