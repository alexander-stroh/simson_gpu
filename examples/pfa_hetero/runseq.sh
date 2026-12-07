#!/bin/sh
# runseq.sh <exe> dir1 dir2 ... : run the cases one after the other in this directory tree
E=$1; shift
for d in "$@"; do (cd $d && $E chan.nml > log.txt 2>&1); done
