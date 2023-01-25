#!/bin/bash


INFILE=torus.in
QSCRIPT=q_script.sh
DIRPRFX="resbuffer"

mkdir -p $DIRPRFX
PRFX="$DIRPRFX/noise_arxiv2108.02682_"

echo "Prefix: ${PRFX}"
echo "IN file: ${INFILE}"
echo "Q script file: ${QSCRIPT}"

# substitute the prefix in the input file
sed -i "s# tzprefix = .*# tzprefix = \"${PRFX}\"#" $INFILE

# create a reproducibility pack for each run
tar -cvf ${PRFX}repro.tar $INFILE *cuf Makefile *.sh 

# run the code
qsub q_script.sh
#./gpgpu.x < gp.in


#cd $DIRPRFX
#tar -cvf out.tar *.wdat *.wtxt *.out
