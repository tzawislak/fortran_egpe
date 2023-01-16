#!/bin/bash


######PBS -l select=1:ncpus=10:mem=2gb:gpu_type=P100
#PBS -l select=1:ncpus=1:mem=1gb:gpu_type=K80
#PBS -m abe
#PBS -M tomasz.zawislak@unitn.it
#PBS -l walltime=00:00:20 
#PBS -q short_gpuQ 
#PBS -N test
#PBS -o ./out/$PRFX_$PBS_JOBID.out
#PBS -e ./err/$PRFX_$PBS_JOBID.err

cd $PBS_O_WORKDIR

time ./gpgpu.x < gp.in
