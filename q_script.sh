#!/bin/bash


#PBS -l select=1:ncpus=8:mem=1gb:gpu_type=P100
##PBS -l select=1:ncpus=8:mem=1gb:gpu_type=K80
#PBS -m abe
#PBS -M tomasz.zawislak@unitn.it
#PBS -l walltime=00:05:00 
#PBS -q short_gpuQ 
#PBS -N test
#PBS -o ./out/${PBS_JOBID}.out
#PBS -e ./err/${PBS_JOBID}.err

cd $PBS_O_WORKDIR

time ./gpgpu.x < gp.in
