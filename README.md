# extended Gross-Pitaevskii equation solver in real and imaginary time evolution

## Table of contents

- Introduction
- Requirements
- Installation
- Configuration
- Developers


## Introduction



## Requirements

- Fortran compiler is required
- This tool uses CUDA and/or FFTW3. In order to run the code on CPU only FFTW3 library needs to be already installed. Therefore, there is no need to have CUDA installed if GPU calculations are not intended.

## Configuration

At the moment, the configuration is done manually. In order to begin, one needs to replace the path to either CUDA or FFTW in appropriate lines in the Makefile. Fortran compiler needs to be replaced as well if different from gfortran.

To build the project on:
- CPU: $ make cpu
- GPU: $ make gpu

## I/O

All input and output operations are done in WRITE****** subroutines in psi0.F90 file. This project generates input in WDATA format (see [here](https://gitlab.fizyka.pw.edu.pl/wtools/wdata/-/wikis/wdata%20format%20concept) ) for optimal use of memory.
By default, the following files are saved:

| name 		            | description                            	   | 
|-----------------------|----------------------------------------------|
| prefix_info.wtxt      | Run info                              	   |
| prefix_status.out     | Keeps logs of the run (energy, mu,...)       |
| prefix_psi.wdat       | Initial, intermediate and final wf    	   |
| prefix_psi_final.wdat | Final wave-function + mu as the last 8bytes  |
| prefix_vext.wdat      | Initial shape of V_{ext}                     |
| prefix_density.wtxt   | Init, interm. and final density              |

- `prefix` - specified in the input file as `inprefix`
- files `prefix_density.wtxt` and `prefix_psi.wdat` are being written every `itmod` iterations
- `prefix_psi_final.wdat` contains `nx*nz*ny` 16-byte complex numbers and two 8-byte real numbers at the end of the file, which both indicate the chemical potential. This file can be used to run time-dependent calculations if specified as `rprefix` in the input file


## Controll of the convergence (Im) and energy conservation (Re)

Imaginary time evolution runs for `niter` iterations at best. If however, the solution is found with satisfactory precision, the code may finish at `iter < niter`. The convergence criterion is the energy difference between two subsequent iterations. If `|E_{n+1} - E_{n}| < epsilon_e`, the code marks the end of calculations. The parameter `epsilon_e` can be set in the input file, but it is advised to be less or equal 1E-6.

Real time evolution assumes that the initial state is already of the lowest energy. The time evolution operator is unitary, therefore energy is conserved. Here, at each timestep, the code keeps track on the total energy shift with respect to the initial energy. To ensure the correctness of a result in that matter, one can stop the time evolution if the relative change of the energy with respect to the initial value is `epsilon_einit * 100%` 

## Input parameters 

- `inprefix` - prefix for all newly created files
- `treal` - is real or imaginary time evolution
- `rprefix` - prefix for input wavefunction
- `itmod` - write current state every `itmod` iterations
- `read_psi` - put `.true.` if you want to read the wave-function
- `rand_pct` - noise factor for initial wave-function. Advised to be non-zero to break rotational symmetry


## Developers

Initial version of the code was written by Santo Maria Roccuzzo. 
Currently, the project is maintained in Fortran by Tomasz Zawiślak
