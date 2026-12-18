#!/bin/bash
# usage: realt2_all.sh "CASE1 CASE2 ..."
for c in $1; do for g in ideal built flipped fixed; do
  [ -f realt2_${c}_${g}.json ] || python3 ../realt2.py $c $g > /dev/null 2>&1
done; done
