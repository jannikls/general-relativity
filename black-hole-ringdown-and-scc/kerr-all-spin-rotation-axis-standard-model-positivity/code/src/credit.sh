#!/bin/bash
source src/env.sh
for b in 256 512;do
 (cd result/$b
 BITS=$b "$py" ../../src/credit.py >credit.txt
 head -1 credit.txt;tail -1 credit.txt)
done
date -u; echo CREDIT_OK
