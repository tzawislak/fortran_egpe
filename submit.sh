#!/bin/bash


PRFX="test"
mkdir -p $PRFX
PRFX="$PRFX/t1"


# substitute the prefix in the input file
sed -i "s# tzprefix = .*# tzprefix = ${PRFX}#" gp.in

# create a reproducibility pack for each run
tar -cvf ${PRFX}_repro.tar gp.in *cuf Makefile submit.sh

# run the code
#qsub q_script.sh
#./gpgpu.x < gp.i
