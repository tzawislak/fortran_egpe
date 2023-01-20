#!/bin/bash


PRFX="resbuffer"
mkdir -p $PRFX
PRFX="$PRFX/arxiv2108.02682_"


# substitute the prefix in the input file
sed -i "s# tzprefix = .*# tzprefix = \"${PRFX}\"#" gp.in

# create a reproducibility pack for each run
tar -cvf ${PRFX}repro.tar gp.in *cuf Makefile submit.sh q_script.sh

# run the code
#qsub q_script.sh
./gpgpu.x < gp.in
