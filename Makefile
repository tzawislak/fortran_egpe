
# CPU:
FXX= gfortran
LINK= -L/apps/fftw-3.3.10/lib/ -lfftw3 -lfftw3_omp -lm -fopenmp	# UniTrento cluster config
INCL= -I/apps/fftw-3.3.10/include
FFLAGS= -cpp -D_OPEN_MP_ -ffree-line-length-none #-Wextra -Wall -pedantic
	


# GPU:
GFXX= nvfortran
GFXXC= -fast
GLINK= -L/apps/nvidia-hpc-sdk-20.9-cuda-11/Linux_x86_64/20.9/math_libs/lib64 -lcufft
GFFLAGS= -cpp -D_USE_GPU_ #-Wextra -Wall -pedantic
	


####################################################################################
.PHONY: do_script

cpu:
	$(FXX) $(FFLAGS) -c constants.F90
	$(FXX) $(FFLAGS) -c psi0.F90		$(INCL) $(LINK)
	$(FXX) $(FFLAGS) -c calcHpsi.F90	$(INCL) $(LINK)
	$(FXX) $(FXXC) $(FFLAGS) -o cpu.x gp.F90 constants.o psi0.o calcHpsi.o  $(INCL) $(LINK)

gpu: prerequisites
	$(GFXX) $(GFFLAGS) -c query.CUF
	$(GFXX) $(GFFLAGS) -c constants.CUF
	$(GFXX) $(GFFLAGS) -c psi0.CUF	$(GINCL)
	$(GFXX) $(GFFLAGS) -c calcHpsi.CUF
	$(GFXX) $(GFXXC) $(GFFLAGS) -o gpu.x gp.CUF query.o constants.o psi0.o calcHpsi.o  $(GINCL)  $(GLINK)
	rm *.CUF
	

do_script: 
	cp query.F90 query.CUF
	cp constants.F90 constants.CUF
	cp calcHpsi.F90 calcHpsi.CUF
	cp psi0.F90 psi0.CUF
	cp gp.F90 gp.CUF

prerequisites: do_script


clean:
	rm *.mod *.o 
cleanall:
	rm *.mod *.o *.x 