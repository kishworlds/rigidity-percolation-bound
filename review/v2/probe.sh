#!/bin/sh
# probe.sh -- try all 48 index conventions of chk4 on the first 3,000 good cylinders of the L=4 certificate.
# Only the convention with 0 fails (vconv 1, econv 18) fits the file.   usage: sh probe.sh cert.gz   (needs ./chk4 built)
D=$(dirname "$0")
for v in 0 1; do
  e=0
  while [ $e -lt 24 ]; do
    gzip -dc "$1" 2>/dev/null | "$D/chk4" $v $e 3000 | grep '^probe'
    e=$((e+1))
  done
done
