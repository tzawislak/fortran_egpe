MODULE psi0

        USE constants

#if defined(_USE_GPU_)
        USE cuFFT       ! NVIDIA CUDA Fast Fourier Transform (FFT) library: http://www.mat.unimi.it/users/sansotte/cuda/CUFFT_Library.pdf
#elif defined(_OPEN_MP_)
        USE, intrinsic :: iso_c_binding
        USE OMP_LIB
        INCLUDE 'fftw3.f03'
#else 
        use, intrinsic :: iso_c_binding
        INCLUDE 'fftw3.f03'
#endif


!----------------------------------------------------------------------------------!       
!                                USEGPU variables                                  !
!----------------------------------------------------------------------------------!
#if defined(_USE_GPU_)
        COMPLEX    (KIND=8), ALLOCATABLE, PINNED :: psi_h(:,:,:), vtilde_h(:,:,:), Vext_h(:,:,:), &
                                                    asc_h(:,:,:), gammaeps_h(:,:,:), psi_h2(:,:,:), psi_aux_h(:,:,:)
        COMPLEX    (KIND=8), ALLOCATABLE, DEVICE :: psi_d(:,:,:), hpsi(:,:,:), hpsi_en(:,:,:), psitilde(:,:,:), &
                                                    vtilde(:,:,:), rhotilde(:,:,:), vrho(:,:,:), &
                                                    psitilde_aux(:,:,:), psitilde_aux2(:,:,:), &
                                                    k1(:,:,:), k2(:,:,:), k3(:,:,:), k4(:,:,:), &
                                                    psi_old(:,:,:), psi_new(:,:,:)
        REAL       (KIND=8), ALLOCATABLE, DEVICE :: rho_d(:,:,:), phi_dd(:,:,:), x_d(:), y_d(:), z_d(:), &
                                                    kx_d(:), ky_d(:), kz_d(:), Vext_d(:,:,:), &
                                                    asc_d(:,:,:), gammaeps_d(:,:,:)
        INTEGER                                  :: planfw, planbk, cufft_stat, plan_deriva

!----------------------------------------------------------------------------------!
!                                  CPU variables                                   !
!----------------------------------------------------------------------------------!
#else 
        COMPLEX    (KIND=8), ALLOCATABLE         :: psi_h(:,:,:), vtilde_h(:,:,:), Vext_h(:,:,:), &
                                                    asc_h(:,:,:), gammaeps_h(:,:,:), psi_h2(:,:,:), psi_aux_h(:,:,:)
        COMPLEX    (KIND=8), ALLOCATABLE         :: psi_d(:,:,:), hpsi(:,:,:), hpsi_en(:,:,:), psitilde(:,:,:), &
                                                    vtilde(:,:,:), rhotilde(:,:,:), vrho(:,:,:), &
                                                    psitilde_aux(:,:,:), psitilde_aux2(:,:,:), &
                                                    k1(:,:,:), k2(:,:,:), k3(:,:,:), k4(:,:,:), &
                                                    psi_old(:,:,:), psi_new(:,:,:)
        REAL       (KIND=8), ALLOCATABLE         :: rho_d(:,:,:), phi_dd(:,:,:), x_d(:), y_d(:), z_d(:), &
                                                    kx_d(:), ky_d(:), kz_d(:), Vext_d(:,:,:), &
                                                    asc_d(:,:,:), gammaeps_d(:,:,:)
        type(C_PTR)                              :: planfw, planbk, planDpsi, planDpsiaux, planDhpsi
        INTEGER                                  :: error, omp_parallel
#endif

        REAL       (KIND=8), ALLOCATABLE         :: x(:), y(:), z(:), kx(:), ky(:), kz(:), phase(:,:,:), lz_h(:,:,:)
        CHARACTER  (LEN=256)                     :: inprefix, rprefix
        REAL       (KIND=8)                      :: epsilon_e, epsilon_einit, ringRho

        CONTAINS



!-------------------------------------------------------------------------------------------------!
!               Initialization                                                                    !
!-------------------------------------------------------------------------------------------------!

        SUBROUTINE init

                IMPLICIT NONE


                REAL    (KIND=8) :: xm, ym, zm, aux, aux1, a1, a2, raux
                INTEGER          :: nx_old

                INTEGER          :: ix, iy, iz

                INTEGER (KIND=4)              :: seedx(33)
                REAL    (KIND=8), ALLOCATABLE :: randx(:), randxyz(:,:,:)

                ! NAMELIST can contain varables that are not defined in .in file; inversely is not possible
                NAMELIST /input/ nx, ny, nz, &
                                 xmax, ymax, zmax, &
                                 omx, omy, omz, npart, &
                                 niter, itmod, itmod_wf, &
                                 dt, mass, treal, rand_pct, &
                                 read_psi, a, a_dd, trotate, trotateVext, &
                                 omega, t0, tf, tlhy, beta, &
                                 tvortex, omegaf, tpi_soliton, &
                                 tpi_vortex, tramp, texpansion, a0, af, time0, iter0, &
                                 delta_omega, nu, tbox, alphax, alphay, alphaz, &
                                 npot, hbox, tcyl, tpoly, nvert, rpoly, &
                                 tscissor, theta_sc, tlz, tlz_xy, inprefix, epsilon_e, &
                                 tring, ringRho, rprefix, epsilon_einit, omp_parallel


                READ(UNIT=5, NML=input)
                CLOSE(5)

                ALLOCATE(psi_h(nx,ny,nz))
                ALLOCATE(psi_d(nx,ny,nz))
                ALLOCATE(psi_aux_h(nx,ny,nz))
                ! ALLOCATE(phase(nx,ny,2))
                ALLOCATE(phase(nx,ny,1))
                ALLOCATE(lz_h(nx,ny,1))
                ALLOCATE(hpsi(nx,ny,nz))
                ALLOCATE(hpsi_en(nx,ny,nz))
                ALLOCATE(rho_d(nx,ny,nz))
                ALLOCATE(phi_dd(nx,ny,nz))
                ALLOCATE(vtilde_h(nx/2+1,ny,nz))
                ALLOCATE(vtilde(nx/2+1,ny,nz))
                ALLOCATE(rhotilde(nx/2+1,ny,nz))
                ALLOCATE(psitilde(nx,ny,nz))
                ALLOCATE(psitilde_aux(nx,ny,nz))
                ALLOCATE(psitilde_aux2(nx,ny,nz))
                ALLOCATE(vrho(nx/2+1,ny,nz))
                ALLOCATE(Vext_h(nx,ny,nz))
                ALLOCATE(Vext_d(nx,ny,nz))
                ALLOCATE(kx(nx),ky(ny),kz(nz))
                ALLOCATE(kx_d(nx),ky_d(ny),kz_d(nz))
                ALLOCATE(x(nx),y(ny),z(nz))
                ALLOCATE(x_d(nx),y_d(ny),z_d(nz))
                ALLOCATE(psi_old(nx,ny,nz))
                ALLOCATE(psi_new(nx,ny,nz))
                ALLOCATE(asc_h(nx,ny,nz))
                ALLOCATE(asc_d(nx,ny,nz))
                ALLOCATE(gammaeps_h(nx,ny,nz))
                ALLOCATE(gammaeps_d(nx,ny,nz))
                IF(treal)THEN
                        ALLOCATE(k1(nx,ny,nz))
                        ALLOCATE(k2(nx,ny,nz))
                        ALLOCATE(k3(nx,ny,nz))
                        ALLOCATE(k4(nx,ny,nz))
                END IF

                !$ PRINT *, "# Number of CPU's available:", omp_get_num_procs()
                !$ CALL OMP_set_num_threads( omp_parallel )  !omp_get_num_procs())
                !$ PRINT *, "# N threads:                ", OMP_GET_MAX_THREADS()        
                
                
                pi = 4.D0 * ATAN(1.D0)
                twopi = 2.D0 * pi

                omx = twopi * omx
                omy = twopi * omy
                omz = twopi * omz
                omega = omega * twopi

                omx0 = omx
                omy0 = omy

                abohr = 5.2917721E-5        ! Bohr radius in \mu m

                IF((omx.EQ.0.0).AND.(omy.EQ.0.0))THEN

                        az=SQRT(0.6347*1.E5/(mass*omz))
                        aho=az
                        az=az/aho
                        omho=omz

                ELSE IF(omx.EQ.0)THEN

                        ay=SQRT(0.6347*1.E5/(mass*omy))
                        az=SQRT(0.6347*1.E5/(mass*omz))
                        aho=SQRT(ay*az)
                        ay=ay/aho
                        az=az/aho
                        omho=SQRT(omy*omz)

                ELSE

                        ax=SQRT(0.6347*1.E5/(mass*omx))
                        ay=SQRT(0.6347*1.E5/(mass*omy))
                        az=SQRT(0.6347*1.E5/(mass*omz))
                        aho=(ax*ay*az)**(1.D0/3.D0)
                        ax=ax/aho
                        ay=ay/aho
                        az=az/aho
                        omho=(omx*omy*omz)**(1.D0/3.D0)

                END IF

                ! abohr=5.292E-5          ! Bohr radius in \mu m           -- defined twice

                a = a * abohr / aho
                a_dd = a_dd * abohr / aho

                IF(a_dd.EQ.0.D0 .AND. a.EQ.0.D0) THEN
                        eps_dd = 0.D0
                ELSE
                        eps_dd = a_dd / a
                END IF

                xmax = xmax / aho
                ymax = ymax / aho
                zmax = zmax / aho

                dx = 2 * xmax / nx
                dy = 2 * ymax / ny
                dz = 2 * zmax / nz

        !-------------------------------------------------------------------------------------------------!
        !               Initialize the grid                                                               !
        !-------------------------------------------------------------------------------------------------!

                DO ix=1, nx
                        x(ix) = -xmax + (ix-1)*dx
                END DO
                DO iy=1, ny
                        y(iy) = -ymax + (iy-1)*dy
                END DO
                DO iz=1, nz
                        z(iz) = -zmax + (iz-1)*dz
                END DO

                x_d=x; y_d=y; z_d=z

        !-------------------------------------------------------------------------------------------------!
        !               Initialize the wave function                                                      !
        !-------------------------------------------------------------------------------------------------!

                ! Random numbers
                ALLOCATE(randxyz(nx,ny,nz))
                ALLOCATE(randx(nx))
                seedx = 9487203

                CALL random_seed(put=seedx)
                CALL random_number(randxyz)
                CALL random_number(randx)

                ! Reading from a file
                IF(treal.OR.read_psi)THEN

                        CALL READPSIINIT
                        GO TO 10

                END IF

                IF((omx.EQ.0.0).AND.(omy.EQ.0.0))THEN

                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                psi_h(ix,iy,iz) = (1.D0+0.01D0*randxyz(ix,iy,iz)) * EXP(-0.5D0*((z(iz)/az)**2))
                                        END DO
                                END DO
                        END DO


                ELSE IF(omx.EQ.0.0)THEN

                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                psi_h(ix,iy,iz) = (1.D0+0.001D0*randx(ix)) * EXP(-0.5D0*0.01*((y(iy)/ay)**2+(z(iz)/az)**2))
                                        END DO
                                END DO
                        END DO

                ELSE

                ! Harmonic potential
                        print *, "# psi0: 3D gaussian init with noise: ", rand_pct 
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                psi_h(ix,iy,iz) = (1.D0 + rand_pct * (randxyz(ix,iy,iz))) * EXP(-0.5D0 * 0.1 * ((x(ix)/ax)**2 + (y(iy)/ay)**2 + (z(iz)/az)**2))
                                        END DO
                                END DO
                        END DO
                END IF

10 CONTINUE

        !-------------------------------------------------------------------------------------------------!
        !               Initialize the external potential                                                 !
        !-------------------------------------------------------------------------------------------------!

                ! Box potential
                IF(tbox)THEN

                        DO iz=1,nz
                                DO iy=1,ny
                                        DO ix=1,nx
                                                IF( ( (x(ix).GE.(alphax/aho)).OR.(x(ix).LE.((-alphax/aho)) ) ).OR. &
                                                    ( (y(iy).GE.(alphay/aho)).OR.(y(iy).LE.((-alphay/aho)) ) ).OR. &
                                                    ( (z(iz).GE.(alphaz/aho)).OR.(z(iz).LE.((-alphaz/aho)) ) ) )THEN
                                                        Vext_h(ix,iy,iz)=1.E4
                                                END IF
                                        END DO
                                END DO
                        END DO

                ELSE IF((omx.EQ.0.0).AND.(omy.EQ.0.0))THEN

                        DO iz=1,nz
                                DO iy=1,ny
                                        DO ix=1,nx
                                                Vext_h(ix,iy,iz) = 0.5D0 * ( (z(iz)/az**2)**npot )/10**(npot-2)
                                        END DO
                                END DO
                        END DO

                ELSE IF(omx.EQ.0.0)THEN
                        DO iz=1,nz
                                DO iy=1,ny
                                        DO ix=1,nx
                                                Vext_h(ix,iy,iz) = 0.5D0 * ( (y(iy)/ay**2)**npot + (z(iz)/az**2)**npot )/10**(npot-2)
                                        END DO
                                END DO
                        END DO

                ELSE IF(trotateVext)THEN
                ! Rotated harmonic potential
                        theta_trap = omega * time0 / 1000
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                Vext_h(ix,iy,iz) = 0.5D0 * (((cos(theta_trap) * x(ix) + sin(theta_trap) * y(iy))/ax**2)**2 + &
                                                                            ((cos(theta_trap) * y(iy) - sin(theta_trap) * x(ix))/ay**2)**2 + &
                                                                            (z(iz)/az**2)**2)
                                        END DO
                                END DO
                        END DO
                ELSE IF(tring)THEN
                        ! RING potential
                        print *, "# Ring trap choosen"
                        ringRho = ringRho / aho
                        print *, "# rho: ", ringRho
                        print *, "# rho: ", ringRho/(ax*ay)
                        DO iz=1,nz
                        DO iy=1,ny
                        DO ix=1,nx

                                !Vext_h(ix,iy,iz) = 0.5D0 * (((x(ix)/ax**2)**2 + (y(iy)/ay**2)**2)**(0.5) - ringRho/(ax*ay) )**2  + 0.5D0 *(z(iz)/az**2)**2
                                !Vext_h(ix,iy,iz) =3.125*( ((x(ix))**2 + (y(iy))**2)**(0.5) - 3 )**2  + 7.03125*(z(iz))**2
                                Vext_h(ix,iy,iz) = 0.5D0 * ((x(ix)/ax**2)**npot + (y(iy)/ay**2)**npot + (z(iz)/az**2)**npot)/10**(npot-2)

                                Vext_h(ix,iy,iz) = Vext_h(ix,iy,iz) -100 * exp(-1*((((x(ix)/ax**2)**2 + (y(iy)/ay**2)**2)**(0.5) - ringRho/(ax*ay))**2)/(2))  
                        END DO
                        END DO
                        END DO
                ELSE

                ! Harmonic potential
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                Vext_h(ix,iy,iz) = 0.5D0 * ((x(ix)/ax**2)**npot + (y(iy)/ay**2)**npot + (z(iz)/az**2)**npot)/10**(npot-2)
                                        END DO
                                END DO
                        END DO

                END IF

                ! Cylindric potential
                IF(tcyl)THEN

                        DO iz=1,nz
                                DO iy=1,ny
                                        DO ix=1,nx
                                                IF(SQRT(x(ix)**2+y(iy)**2).GE.(alphax/aho))THEN
                                                        Vext_h(ix,iy,iz) = Vext_h(ix,iy,iz) + hbox
                                                END IF
                                        END DO
                                END DO
                        END DO

                END IF

                ! Rotate the trap for the calculation of the scissors mode
                IF(tscissor.AND.(.NOT.treal))THEN
                        DO iz=1,nz
                                DO iy=1,ny
                                        DO ix=1,nx
                                                Vext_h(ix,iy,iz)=0.5D0*(((cos(theta_sc)*x(ix)-sin(theta_sc)*y(iy))/ax**2)**2+ &
                                                                        ((cos(theta_sc)*y(iy)+sin(theta_sc)*x(ix))/ay**2)**2+ &
                                                                        (z(iz)/az**2)**2)
                                        END DO
                                END DO
                        END DO
                END IF

        !-------------------------------------------------------------------------------------------------!
        !               Write external potential to a file                                                !
        !-------------------------------------------------------------------------------------------------!
                
                OPEN(UNIT=25, FILE= trim(inprefix) //'vext.wdat', STATUS='replace', FORM='unformatted', access='stream')
                        WRITE(25) Vext_h
                CLOSE(25)

                Vext_d = Vext_h

        !-------------------------------------------------------------------------------------------------!
        !               Phase imprinting                                                                  !
        !-------------------------------------------------------------------------------------------------!

                ! Soliton

                IF(tpi_soliton)THEN
                        DO iz=1,nz
                                DO iy=1,ny
                                        DO ix=1,nx
                                                caux=EXP(ci*0.5*pi*(1.D0+TANH(0.5D0*x(ix))))
                                                psi_h(ix,iy,iz)=TANH(0.5D0*x(ix))*psi_h(ix,iy,iz)*caux
                                        END DO
                                END DO
                        END DO
                END IF

                psi_h=psi_h*SQRT(npart/(SUM(ABS(psi_h)**2)*dx*dy*dz))

                ! Vortex

                IF(tpi_vortex)THEN
                        aux1 = (15.D0*npart*a)**0.2D0 ! Thomas-Fermi radius in harmonic units
                        DO iz=1,nz
                                DO iy=1,ny
                                        DO ix=1,nx
                                                aux=(x(ix)**2+y(iy)**2)
                                                IF(aux.NE.0)THEN
                                                        caux=(x(ix)-ci*y(iy))/SQRT(aux)
                                                ELSE
                                                        caux=1.D0
                                                END IF
                                                aux2=TANH(2.D0*SQRT(aux)/aux1)
                                                psi_h(ix,iy,iz)=psi_h(ix,iy,iz)*aux2*caux
                                        END DO
                                END DO
                        END DO
                END IF

        !-------------------------------------------------------------------------------------------------!
        !               Random noise                                                                      !
        !-------------------------------------------------------------------------------------------------!

                IF((.NOT.treal).AND.(rand_pct.GT.0.0))THEN
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                psi_h(ix,iy,iz) = (1.D0 + rand_pct * (randxyz(ix,iy,iz))) * psi_h(ix,iy,iz)
                                        END DO
                                END DO
                        END DO
                END IF

        !-------------------------------------------------------------------------------------------------!
        !               Write initial wave function to a file                                             !
        !-------------------------------------------------------------------------------------------------!
                tFilesExist=.false.
                CALL WRITEPSI
                CALL WRITEOBSERVABLES
                IF(treal)THEN
                        CALL WRITESTATUSREAL
                ELSE
                        CALL WRITESTATUS
                ENDIF
                tFilesExist=.true.
                
                ! Wf has been initialized on pinned memory. Now copy it to the GPU

                psi_d = psi_h
                mu_d = 0.D0
                en_d = 0.D0
                hpsi = 0.D0
                hpsi_en = 0.D0

                ncycle=1
                CALL WRITEWTXT
        !-------------------------------------------------------------------------------------------------!
        !               Initialize FFTs                                                                   !
        !-------------------------------------------------------------------------------------------------!

                ! Mesh in Fourier space

                kxmax = 1.D0/(2.D0*dx)
                kymax = 1.D0/(2.D0*dy)
                kzmax = 1.D0/(2.D0*dz)

                dkx = 1.D0/(nx*dx)
                dky = 1.D0/(ny*dy)
                dkz = 1.D0/(nz*dz)

                DO ix=1,nx/2+1
                        kx(ix)=(ix-1)*dkx
                END DO
                DO ix=nx/2+2,nx
                        kx(ix)=-kxmax+(ix-(nx/2+1))*dkx
                END DO

                DO iy=1,ny/2+1
                        ky(iy)=(iy-1)*dky
                END DO
                DO iy=ny/2+2,ny
                        ky(iy)=-kymax+(iy-(ny/2+1))*dky
                END DO

                DO iz=1,nz/2+1
                        kz(iz)=(iz-1)*dkz
                END DO
                DO iz=nz/2+2,nz
                        kz(iz)=-kzmax+(iz-(nz/2+1))*dkz
                END DO

                ! Fourier transform of the dipole-dipole interaction. Notice the the zero-momentum component is zero
                ! (the average ddi over a certain volume vanishes)
                ! aux here determines the dipole direction!
                DO iz=1,nz
                        aux = twopi*kz(iz)
                        DO iy=1,ny
                                DO ix=1,nx/2+1
                                        aux1 = twopi*SQRT(kx(ix)**2+ky(iy)**2+kz(iz)**2)
                                        IF(aux1.LT.1.E-6)THEN
                                                vtilde_h(ix,iy,iz)=0.D0
                                        ELSE
                                                vtilde_h(ix,iy,iz)=12.D0*pi*a_dd*((aux/aux1)**2-1.D0/3.D0)
                                        END IF
                                END DO
                        END DO
                END DO

                vtilde = vtilde_h

                
#if defined(_USE_GPU_)
                ! FFT-Plans for the calculation of the dipole-dipole mean field potential
                cufft_stat = cufftPlan3d(planfw,nz,ny,nx,CUFFT_D2Z)
                cufft_stat = cufftPlan3d(planbk,nz,ny,nx,CUFFT_Z2D)
                ! FFT-Plan for the calculation of the derivatives
                cufft_stat = cufftPlan3d(plan_deriva,nz,ny,nx,CUFFT_Z2Z)
#else
#if defined(_OPEN_MP_)
                error =  fftw_init_threads()
                if (error==0) then
                        PRINT *, "# Error when initializing FFTW for threads."
                else
                        call fftw_plan_with_nthreads(omp_parallel)
                end if
#endif
                planDpsiaux = fftw_plan_dft_3d( nz,ny,nx, psitilde_aux, psitilde_aux, FFTW_BACKWARD, FFTW_ESTIMATE)
                planDpsi    = fftw_plan_dft_3d( nz,ny,nx, psi_d,        psitilde,     FFTW_FORWARD,  FFTW_ESTIMATE)         
                planfw      = fftw_plan_dft_r2c_3d( nz,ny,nx, rho_d,        rhotilde,     FFTW_ESTIMATE)
                planbk      = fftw_plan_dft_c2r_3d( nz,ny,nx, vrho,         phi_dd,        FFTW_ESTIMATE)
                planDhpsi   = fftw_plan_dft_3d(nz,ny,nx,  psitilde_aux, hpsi,         FFTW_BACKWARD, FFTW_ESTIMATE)
#endif           

                kx_d = kx; ky_d = ky; kz_d = kz
        !----------------------------------------------------------------------------------------------------------------------
        ! Initialize the LHY correction
        !----------------------------------------------------------------------------------------------------------------------
                ntheta = 1000
                dtheta = pi/(ntheta-1)

                csum = (0.D0,0.D0)
                DO itheta=1, ntheta

	                theta = (itheta-1) * dtheta
			caux = (1.D0 + (a_dd/a) * (3.D0 * COS(theta)**2 - 1.D0))**5
			caux = SQRT(caux)
			csum = csum + SIN(theta)*caux

		END DO

		csum = csum*dtheta
		feps = DREAL(csum)
		gammaeps = (64*SQRT(pi)/(3.D0)) * SQRT(a**5) * feps

        END SUBROUTINE


        SUBROUTINE READPSIINIT

                PRINT *, "Reading a file"
                OPEN(UNIT=1, FILE=trim(rprefix) // 'psi_final.wdat', ACCESS='DIRECT', RECL=16 )
                    DO iz=1, nz
                            DO iy=1, ny
                                    DO ix=1, nx
                                            ! make sure psi has already been allocated
                                            READ(1, rec=(iz-1)*nx*ny + (iy-1)*nx + ix) psi_h(ix,iy,iz)
                                    END DO
                            END DO
                    END DO
                READ(1, rec=(nz-1)*nx*ny + (ny-1)*nx + nx+1) mu_h, mu_h
                PRINT *, "# Read chemical potential: ", mu_h
                CLOSE(1)

        END SUBROUTINE

        SUBROUTINE WRITEPSIFINAL
                ! this file may serve as an input to another run
                WRITE(filet, FMT='(a)') trim(inprefix) // 'psi_final.wdat'
                OPEN(UNIT=25, FILE=filet, STATUS='replace', FORM='unformatted', access='stream' )
                DO iz=1, nz
                        DO iy=1, ny
                                DO ix=1, nx
                                        WRITE(25) psi_h(ix,iy,iz)
                                END DO
                        END DO
                END DO
                WRITE(25) mu_h
                CLOSE(25)
        END SUBROUTINE

        SUBROUTINE WRITESTATUS
                IF(.NOT.tFilesExist)THEN
                        OPEN(UNIT=27, FILE=trim(inprefix) // 'status.out', STATUS='UNKNOWN')
                        WRITE(27,*) '   Iter           Norm                 Chem               Energy               dE'
                        CLOSE(27)
                ELSE
                        OPEN(UNIT=27, FILE=trim(inprefix) // 'status.out', STATUS='OLD', ACCESS='APPEND')
                        WRITE(27, FMT='(i8,(1x,e14.6),3(1x,e20.12))'), iter+iter0, norm_h, mu_h, en_h, ABS(en_d - en_prev)
                        CLOSE(27)
                ENDIF
        END SUBROUTINE

        SUBROUTINE WRITESTATUSREAL
                IF(.NOT.tFilesExist)THEN
                        OPEN(UNIT=27, FILE=trim(inprefix) // 'status.out', STATUS='UNKNOWN')
                        WRITE(27,*) '         Time           Norm                 Chem               Energy               dE'
                        CLOSE(27)
                ELSE
                        OPEN(UNIT=27, FILE=trim(inprefix) // 'status.out', STATUS='OLD', ACCESS='APPEND')
                        WRITE(27, FMT='(5(1x,e20.12))') time0+time, norm_d, mu_h, en_h, en_init-en_h
                        CLOSE(27)
                ENDIF
        END SUBROUTINE

        SUBROUTINE WRITEPSI
                WRITE(filet, FMT='(a)') trim(inprefix) // 'psi.wdat'
                
                IF(.NOT.tFilesExist)THEN
                        OPEN(UNIT=25, FILE=filet, STATUS='REPLACE', FORM='unformatted', access='stream' )
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                WRITE(25) psi_h(ix,iy,iz)
                                        END DO
                                END DO
                        END DO
                        CLOSE(25)
                ELSE
                        OPEN(UNIT=25, FILE=filet, POSITION='append', FORM='unformatted', access='stream' )
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                WRITE(25) psi_h(ix,iy,iz)
                                        END DO
                                END DO
                        END DO
                        CLOSE(25)
                ENDIF

        END SUBROUTINE

        SUBROUTINE WRITEOBSERVABLES
                WRITE(filet, FMT='(a)') trim(inprefix) // 'density.wdat'
                IF(.NOT.tFilesExist)THEN
                        OPEN(UNIT=25, FILE=filet, STATUS='REPLACE', FORM='unformatted', access='stream' )
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                WRITE(25) ABS(psi_h(ix,iy,iz))**2/aho**3
                                        END DO
                                END DO
                        END DO
                        CLOSE(25)
                ELSE
                        OPEN(UNIT=25, FILE=filet, POSITION='append', FORM='unformatted', access='stream' )
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                WRITE(25) ABS(psi_h(ix,iy,iz))**2/aho**3
                                        END DO
                                END DO
                        END DO
                        CLOSE(25)
                ENDIF

                !WRITE(filet, FMT='(a)') trim(inprefix) // 'phase_xy.wdat'
                !OPEN(UNIT=25, FILE=filet, POSITION='append', FORM='unformatted', access='stream' )
                !DO iy=1, ny
                !        DO ix=1, nx
                !                aux1 = REAL(psi_h(ix,iy,nz/2+1))
                !                aux2 = AIMAG(psi_h(ix,iy,nz/2+1))
                !                phase(ix,iy,1) = ATAN2(aux2,aux1)
                !
                                ! aux3 = REAL(psi_h(ix,iy,nz/2+2))
                                ! aux4 = AIMAG(psi_h(ix,iy,nz/2+2))
                                ! phase(ix,iy,2) = ATAN2(aux4,aux3)
                !
                !                IF(ABS(psi_h(ix,iy,nz/2+1))**2/aho**3.LE.1.D-25)THEN
                !                        aux = 0.
                !                ELSE
                !                       aux = phase(ix,iy,1)
                !                END IF
                !
                !                WRITE(25) aux
                !        END DO
                !END DO
                !CLOSE(25)

                !WRITE(filet, FMT='(a)') trim(inprefix) // 'phgrad_xy.wdat'
                !OPEN(UNIT=25, FILE=filet, POSITION='append', FORM='unformatted', access='stream' )
                !DO iy=1, ny-1
                !        DO ix=1, nx-1
                !                aux1 = (phase(ix+1,iy,1) - phase(ix,iy,1)) / (dx*aho)
                !                aux2 = (phase(ix,iy+1,1) - phase(ix,iy,1)) / (dy*aho)
                !                ! aux3 = (phase(ix,iy,2)   - phase(ix,iy,1)) / (dz*aho)
                !                ! aux4 = aux1*aux1 + aux2*aux2 + aux3*aux3
                !                aux4 = aux1*aux1 + aux2*aux2
                !                WRITE(25) aux4
                !        END DO
                !END DO
                !CLOSE(25)
        END SUBROUTINE

        SUBROUTINE WRITEWTXT
        !-------------------------------------------------------------------------------------------------!
        !               Create a .wtxt file and specify all variables and constants                       !
        !-------------------------------------------------------------------------------------------------!
                !--- Create an wtxt file with all relevant metadata ---!
                WRITE(filet, FMT='(a)') trim(inprefix) // 'info.wtxt'
                OPEN(UNIT=28, FILE=filet, STATUS='unknown')
                        WRITE(28, 200) nx, ny, nz, dx, dy, dz, 3, trim(inprefix), ncycle
                
                        WRITE(28, 201) 0.D0, dt
                        

                        !--- Write variables ---!
                        WRITE(28, '(a)') '# tag                  name                    type                    unit                  format'
                        WRITE(28, '(a)') 'var               psi                      complex                    none                    wdat'
                        WRITE(28, '(a)') 'var               density                  real                    none                    wdat'
                       ! WRITE(28, '(a)') 'var               phase_xy                 real                       none                    wdat'
                       ! WRITE(28, '(a)') 'var               phgrad_xy                real                       none                    wdat'
                        WRITE(28, '(a)') 'var               vext                     complex                    none                    wdat'

                        
                        
                        WRITE(28, '(a)') ''
                        !--- Write constants ---!
                        WRITE(28, '(a)') '# tag                  name                   value                    unit'
                        WRITE(28, 202) 'hbar', 0.6347*1.E5, '?/'
                        WRITE(28, 202) 'npart', npart, 'none'
                        WRITE(28, 202) 'mass', mass, 'u'
                        WRITE(28, 202) 'abohr', abohr, '\mu_m'
                        WRITE(28, 202) 'a',   a,    'a0*abohr/aho'
                        WRITE(28, 202) 'add', a_dd, 'a0*abohr/aho'
                        WRITE(28, 202) 'omx', omx/twopi, '2\pi'
                        WRITE(28, 202) 'omy', omy/twopi, '2\pi'
                        WRITE(28, 202) 'omz', omz/twopi, '2\pi'
                        WRITE(28, 202) 'aho', aho, '\?'
                        WRITE(28, 202) 'ringRho', ringRho, 'aho'
                        
                         

                CLOSE(28)


200 FORMAT(     /&
        'nx                       ', 1(1x,i5)/&
        'ny                       ', 1(1x,i5)/&
        'nz                       ', 1(1x,i5)/&
        'dx                        ', 1(1x,g20.6)/&
        'dy                        ', 1(1x,g20.6)/&
        'dz                        ', 1(1x,g20.6)/&
        'datadim                   ', 1(1x,i5)/&
        'prefix                 ', 1(a)/&   
        'cycles                   ', 1(1x,i5) /&
        )
201 FORMAT( /&
        't0                        ', 1(1x,g20.6)/& 
        '# time value for the first cycle'/&
        'dt                        ', 1(1x,g20.6)/& 
        '# time interval between cycles.' /&
        )
202 FORMAT( 'const                  ', a,'               ', 1(1x,g20.6),'        ', a )

        END SUBROUTINE

END MODULE


