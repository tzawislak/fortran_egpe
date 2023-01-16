#!/bin/bash


PRFX="tests/t2_"

# substitute the prefix in the input file
sed -i "s# tzprefix = .*# tzprefix = ${PRFX}#" gp.in

# create a reproducibility pack for each run
tar -cvf $PRFX_repro.tar gp.in *cuf Makefile submit.sh

# run the code
qsub q_script.sh
