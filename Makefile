CMP=nvfortran
LFLAG= -fast


compile:
	$(CMP) -c query.cuf
	$(CMP) -c constants.cuf
	$(CMP) -c psi0.cuf
	$(CMP) -c calcHpsi.cuf
	$(CMP) $(LFLAG) -o gpgpu.x gp.cuf query.o constants.o psi0.o calcHpsi.o -L/apps/nvidia-hpc-sdk-20.9-cuda-11/Linux_x86_64/20.9/math_libs/lib64 -lcufft

clean:
	rm *.mod *.o 

cleanall:
	rm *.mod *.o *.x 

