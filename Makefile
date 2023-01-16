compile:
	nvfortran -c query.cuf
	nvfortran -c constants.cuf
	nvfortran -c psi0.cuf
	nvfortran -c calcHpsi.cuf
	nvfortran -fast -o gpgpu.x gp.cuf query.o constants.o psi0.o calcHpsi.o -L/apps/nvidia-hpc-sdk-20.9-cuda-11/Linux_x86_64/20.9/math_libs/lib64 -lcufft
clean:
	rm *.mod *.o 
cleanall:
	rm *.mod *.o *.x 

