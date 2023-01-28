!------------------------------------------------------------------------------------------------------------------------------------------!
!                                                       Host program                                                                       !
!------------------------------------------------------------------------------------------------------------------------------------------!

PROGRAM gp

#if defined(_USE_GPU_)
        USE query
#endif
        USE psi0
        USE calc_hpsi

        IMPLICIT NONE           ! used to inhibit a very old feature of Fortran that by default treats all variables that start with the
                                ! letters i, j, k, l, m and n as integers and all other variables as real arguments

        REAL             :: xm, ym, zm, xym, x2my2, x2py2, &
                            theta_irr, theta_rig, theta_true, lz
        INTEGER          :: ix, iy, iz, imod=0, istat, cntfin

!-------------------------------------------------------------------------------------------------!
!               Get device capabilities                                                           !
!-------------------------------------------------------------------------------------------------!
#if defined(_USE_GPU_)
        CALL deviceQuery
#endif
!-------------------------------------------------------------------------------------------------!
!               Inizialize the wf and the grids                                                   !
!-------------------------------------------------------------------------------------------------!

        CALL init

        !$cuf kernel do(3) <<<*,*>>>
        DO iz=1, nz
                DO iy=1, ny
                        DO ix=1, nx
                                psi_old(ix,iy,iz) = psi_d(ix,iy,iz)
                        END DO
                END DO
        END DO

        IF(.NOT.treal)THEN

        !-------------------------------------------------------------------------------------------------!
        !               IMAGINARY TIME                                                                    !
        !-------------------------------------------------------------------------------------------------!

                OPEN(UNIT=27, FILE=trim(tzprefix) // 'status.out', STATUS='UNKNOWN')
                        WRITE(27,*) '   Iter           Norm                 Chem               Energy               dE'
                CLOSE(27)

                dt = dt*omho/1000
                en_prev = 1.D0
                en_h = 0.D0

                DO iter = 1, niter

                        CALL calcHpsi

                        !-------------------------------------------------------------------------------------------------!
                        !               Perform a step forward in imaginary time                                          !
                        !-------------------------------------------------------------------------------------------------!

                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                psi_new(ix,iy,iz) = ( 1.D0 + mu_d * dt ) * psi_d(ix,iy,iz) - dt * hpsi(ix,iy,iz) + &
                                                                     beta * ( psi_d(ix,iy,iz) - psi_old(ix,iy,iz) )
                                        END DO
                                END DO
                        END DO

                        !-------------------------------------------------------------------------------------------------!
                        !               Normalize the WF                                                                  !
                        !-------------------------------------------------------------------------------------------------!

                        norm_d = 0.D0

                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                norm_d = norm_d + ABS(psi_new(ix,iy,iz))**2 *dx*dy*dz
                                        END DO
                                END DO
                        END DO

                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                psi_old(ix,iy,iz) = psi_d(ix,iy,iz)
                                        END DO
                                END DO
                        END DO

                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                psi_d(ix,iy,iz) = SQRT(npart/norm_d) * psi_new(ix,iy,iz)
                                        END DO
                                END DO
                        END DO

                        norm_d = 0.D0

                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                norm_d = norm_d + ABS(psi_d(ix,iy,iz))**2 *dx*dy*dz
                                        END DO
                                END DO
                        END DO

                        !-------------------------------------------------------------------------------------------------!
                        !               Calculate the chemical potential and the energy                                   !
                        !-------------------------------------------------------------------------------------------------!
                        en_prev = en_h
                        mu_d = 0.D0
                        en_d = 0.D0

                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                mu_d = mu_d + REAL(CONJG(psi_d(ix,iy,iz)) * hpsi(ix,iy,iz)) *dx*dy*dz / norm_d
                                                en_d = en_d + REAL(CONJG(psi_d(ix,iy,iz)) * hpsi_en(ix,iy,iz)) *dx*dy*dz / norm_d
                                        END DO
                                END DO
                        END DO

                        en_h = en_d

                        !-------------------------------------------------------------------------------------------------!
                        !               Print some output                                                                 !
                        !-------------------------------------------------------------------------------------------------!

                        IF(MOD(iter,itmod).EQ.0)THEN

                                psi_h = psi_d

                                imod = (iter + iter0) / itmod

                                CALL WRITEOBSERVABLES

                                mu_h = mu_d
                                norm_h = norm_d

                                CALL WRITESTATUS

                                ncycle = ncycle + 1     ! this variable is then written to .wtxt file

                                CALL WRITEWTXT

                        END IF

                        OPEN(UNIT=27, FILE=trim(tzprefix) // 'status.out', STATUS='OLD', ACCESS='APPEND')
                                WRITE(27, FMT='(i8,(1x,e14.6),3(1x,e20.12))'), iter+iter0, norm_h, mu_h, en_h, ABS(en_h - en_prev)
                        CLOSE(27)

                        ! Self-consistent loop termination
                        IF( ABS(en_h - en_prev) .LT. epsilon_e )THEN
                                print *, "# End of Self consistent loop"
                                print *, "# Subsequent Energy Difference: ", ABS(en_h - en_prev)
                                EXIT
                        END IF

                END DO


                !-------------------------------------------------------------------------------------------------!
                !               End of propagation in imaginary time. Write some output                           !
                !-------------------------------------------------------------------------------------------------!

                psi_h = psi_d
                mu_h = mu_d

                ! this file may serve as an input to another run
                WRITE(filet, FMT='(a)') trim(tzprefix) // 'psi_final.wdat'
                OPEN(UNIT=25, FILE=filet, STATUS='replace', FORM='unformatted', access='stream' )
                DO iz=1, nz
                        DO iy=1, ny
                                DO ix=1, nx
                                        WRITE(25) psi_h(ix,iy,iz)
                                END DO
                        END DO
                END DO
                CLOSE(25)


                CALL WRITEPSI
                CALL WRITEOBSERVABLES
                CALL WRITESTATUS

                ncycle = ncycle + 1     ! this variable is then written to .wtxt file

                CALL WRITEWTXT


                !-------------------------------------------------------------------------------------------------!
                !               Eventually calculate the moment of inertia and the deformation parameter          !
                !-------------------------------------------------------------------------------------------------!

                IF(trotate)THEN
#if defined(_USE_GPU_)
                        cufft_stat = cufftExecZ2Z(plan_deriva, psi_d, psitilde, CUFFT_FORWARD)
#else

#endif
                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                psitilde_aux(ix,iy,iz) = twopi * ky_d(iy) * psitilde(ix,iy,iz)
                                        END DO
                                END DO
                        END DO
#if defined(_USE_GPU_)
                        cufft_stat = cufftExecZ2Z(plan_deriva, psitilde_aux, psitilde_aux, CUFFT_INVERSE)
#else

#endif
                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                psitilde_aux2(ix,iy,iz) = x_d(ix) * psitilde_aux(ix,iy,iz) / (nx*ny*nz)
                                        END DO
                                END DO
                        END DO

                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                psitilde_aux(ix,iy,iz) = twopi * kx_d(ix) * psitilde(ix,iy,iz)
                                        END DO
                                END DO
                        END DO
#if defined(_USE_GPU_)
                        cufft_stat = cufftExecZ2Z(plan_deriva, psitilde_aux, psitilde_aux, CUFFT_INVERSE)
#else

#endif
                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                psitilde_aux2(ix,iy,iz) = psitilde_aux2(ix,iy,iz) - y_d(iy) * psitilde_aux(ix,iy,iz) / (nx*ny*nz)
                                        END DO
                                END DO
                        END DO

                        caux = 0.D0
                        !$cuf kernel do(3) <<<*,*>>>
                        DO ix=1, nx
                                DO iy=1, ny
                                        DO iz=1, nz
                                                caux = caux + CONJG(psi_d(ix,iy,iz)) * psitilde_aux2(ix,iy,iz)
                                        END DO
                                END DO
                        END DO

                        x2my2 = 0.D0; x2py2 = 0.D0
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                x2my2 = x2my2 + (x(ix)**2-y(iy)**2) * ABS(psi_h(ix,iy,iz))**2
                                                x2py2 = x2py2 + (x(ix)**2+y(iy)**2) * ABS(psi_h(ix,iy,iz))**2
                                        END DO
                                END DO
                        END DO

                        x2my2 = x2my2 *dx*dy*dz *aho**2/npart
                        x2py2 = x2py2 *dx*dy*dz *aho**2/npart

                        theta_rig = mass * x2py2
                        theta_irr = (x2my2/x2py2)**2 * theta_rig

                        lz = -REAL(caux) *dx*dy*dz *hbar/npart
                        theta_true = lz / omega

                        OPEN(UNIT=25, FILE=trim(tzprefix) // 'imag_nci.txt', STATUS='UNKNOWN', POSITION='APPEND')
                                WRITE(25,102) omega, theta_irr, theta_rig, theta_true, lz, lz/hbar
                        CLOSE(25)

                END IF

        ELSE

                !-------------------------------------------------------------------------------------------------!
                !               REAL TIME                                                                         !
                !-------------------------------------------------------------------------------------------------!

                OPEN(UNIT=27, FILE=trim(tzprefix) // 'gp.out', STATUS='UNKNOWN')
                        WRITE(27,*) '        Time    Omega      a_s              Chem            Energy          &
                                     < x^2 >          < y^2 >          < z^2 >           < xy >               Lz          Lz/hbar'
                CLOSE(27)

                dt = dt*omho/1000

                DO iter = 1, niter

                        time = iter * dt/omho*1000      ! physical time in ms

                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                psi_old(ix,iy,iz) = psi_d(ix,iy,iz)
                                        END DO
                                END DO
                        END DO

                !-------------------------------------------------------------------------------------------------!
                !               RK4 step                                                                          !
                !-------------------------------------------------------------------------------------------------!

                        CALL calcHpsi

                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                k1(ix,iy,iz) = - ci * dt * hpsi(ix,iy,iz)
                                                psi_d(ix,iy,iz) = psi_old(ix,iy,iz) + 0.5D0 * k1(ix,iy,iz)
                                        END DO
                                END DO
                        END DO

                        CALL calcHpsi

                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                k2(ix,iy,iz) = - ci * dt * hpsi(ix,iy,iz)
                                                psi_d(ix,iy,iz) = psi_old(ix,iy,iz) + 0.5D0 * k2(ix,iy,iz)
                                        END DO
                                END DO
                        END DO

                        CALL calcHpsi

                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                k3(ix,iy,iz) = - ci * dt * hpsi(ix,iy,iz)
                                                psi_d(ix,iy,iz) = psi_old(ix,iy,iz) + k3(ix,iy,iz)
                                        END DO
                                END DO
                        END DO

                        CALL calcHpsi

                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                k4(ix,iy,iz) = - ci * dt * hpsi(ix,iy,iz)
                                                psi_d(ix,iy,iz) = psi_old(ix,iy,iz) + ( k1(ix,iy,iz) + k4(ix,iy,iz) + &
                                                                              2.D0 * ( k2(ix,iy,iz) + k3(ix,iy,iz) ) ) / 6.D0
                                        END DO
                                END DO
                        END DO

                !-------------------------------------------------------------------------------------------------!
                !               Normalize the WF, just to be sure.                                                !
                !               This step could be avoided.                                                       !
                !-------------------------------------------------------------------------------------------------!

                        norm_d = 0.D0

                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                norm_d = norm_d + ABS(psi_d(ix,iy,iz))**2 *dx*dy*dz
                                        END DO
                                END DO
                        END DO

                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                psi_d(ix,iy,iz) = SQRT(npart/norm_d) * psi_d(ix,iy,iz)
                                        END DO
                                END DO
                        END DO

                        ! normold_d = norm_d
                        norm_d = 0.D0

                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                norm_d = norm_d + ABS(psi_d(ix,iy,iz))**2 *dx*dy*dz
                                        END DO
                                END DO
                        END DO

                !-------------------------------------------------------------------------------------------------!
                !               Print some output                                                                 !
                !-------------------------------------------------------------------------------------------------!

                        IF(MOD(iter,itmod).EQ.0)THEN

                                psi_h = psi_d

                                imod = (iter + iter0) / itmod

                                WRITE(filet, FMT='(a,i0.4,a)') trim(tzprefix) // "real_den2d_xy_", imod, '.vtk'
                                OPEN(UNIT=25, FILE=filet, STATUS='UNKNOWN')
                                        WRITE(25,2) nx, ny, 1, -xmax*aho, -ymax*aho, 0.0,  dx*aho, dy*aho, 0.0
                                        WRITE(25,3) nx*ny, "density_xy"
                                        DO iy=1, ny
                                                DO ix=1, nx
                                                        WRITE(25, "(e20.10E3)", ADVANCE='NO') ABS(psi_h(ix,iy,nz/2+1))**2/aho**3
                                                END DO
                                                WRITE(25,*)
                                        END DO
                                CLOSE(25)

                                WRITE(filet, FMT='(a,i0.4,a)') trim(tzprefix) // "real_den2d_xz_", imod, '.vtk'
                                OPEN(UNIT=25, FILE=filet, STATUS='UNKNOWN')
                                        WRITE(25,2) nx, nz, 1, -xmax*aho, -zmax*aho, 0.0,  dx*aho, dz*aho, 0.0
                                        WRITE(25,3) nx*nz, "density_xz"
                                        DO iz=1, nz
                                                DO ix=1, nx
                                                        WRITE(25, "(e20.10E3)", ADVANCE='NO') ABS(psi_h(ix,ny/2+1,iz))**2/aho**3
                                                END DO
                                                WRITE(25,*)
                                        END DO
                                CLOSE(25)

                                WRITE(filet, FMT='(a,i0.4,a)') trim(tzprefix) // "real_n2d_xy_", imod, '.vtk'
                                OPEN(UNIT=25, FILE=filet, STATUS='UNKNOWN')
                                        WRITE(25,2) nx, ny, 1, -xmax*aho, -ymax*aho, 0.0,  dx*aho, dy*aho, 0.0
                                        WRITE(25,3) nx*ny, "n_xy"
                                        DO iy=1, ny
                                                DO ix=1, nx
                                                        aux = 0.D0
                                                        DO iz=1, nz
                                                                aux = aux + ABS(psi_h(ix,iy,iz))**2
                                                        END DO
                                                        WRITE(25, "(e20.10E3)", ADVANCE='NO') aux*dz/aho**2
                                                END DO
                                                WRITE(25,*)
                                        END DO
                                CLOSE(25)

                                ! WRITE(filet, FMT='(a,i0.4,a)') trim(tzprefix) // "real_den1d_x_", imod, '.txt'
                                ! OPEN(UNIT=25, FILE=filet, STATUS='UNKNOWN')
                                !         DO ix=1, nx
                                !                 WRITE(25,*) x(ix)*aho, ABS(psi_h(ix,ny/2+1,nz/2+1))**2/aho**3
                                !         END DO
                                ! CLOSE(25)

                                WRITE(filet, FMT='(a,i0.4,a)') trim(tzprefix) // "real_phase_xy_", imod, '.vtk'
                                OPEN(UNIT=25, FILE=filet, STATUS='UNKNOWN')
                                        WRITE(25,2) nx, ny, 1, -xmax*aho, -ymax*aho, 0.0,  dx*aho, dy*aho, 0.0
                                        WRITE(25,3) nx*ny, "phase_xy"
                                        DO iy=1, ny
                                                DO ix=1, nx
                                                        aux1 = REAL(psi_h(ix,iy,nz/2+1))
                                                        aux2 = AIMAG(psi_h(ix,iy,nz/2+1))
                                                        phase(ix,iy,1) = ATAN2(aux2,aux1)

                                                        ! aux3 = REAL(psi_h(ix,iy,nz/2+2))
                                                        ! aux4 = AIMAG(psi_h(ix,iy,nz/2+2))
                                                        ! phase(ix,iy,2) = ATAN2(aux4,aux3)

                                                        IF(ABS(psi_h(ix,iy,nz/2+1))**2/aho**3.LE.1.D-25)THEN
                                                                aux = 0.
                                                        ELSE
                                                                aux = phase(ix,iy,1)
                                                        END IF

                                                        WRITE(25, "(e20.10E3)", ADVANCE='NO') aux
                                                END DO
                                                WRITE(25,*)
                                        END DO
                                CLOSE(25)

                                WRITE(filet, FMT='(a,i0.4,a)') trim(tzprefix) // "real_phgrad_xy_", imod, '.vtk'
                                OPEN(UNIT=25, FILE=filet, STATUS='UNKNOWN')
                                        WRITE(25,2) nx-1, ny-1, 1, -xmax*aho, -ymax*aho, 0.0,  dx*aho, dy*aho, 0.0
                                        WRITE(25,3) (nx-1)*(ny-1), "velocity_modulus_xy"
                                        DO iy=1, ny-1
                                                DO ix=1, nx-1
                                                        aux1 = (phase(ix+1,iy,1) - phase(ix,iy,1)) / (dx*aho)
                                                        aux2 = (phase(ix,iy+1,1) - phase(ix,iy,1)) / (dy*aho)
                                                        ! aux3 = (phase(ix,iy,2)   - phase(ix,iy,1)) / (dz*aho)
                                                        ! aux4 = aux1*aux1 + aux2*aux2 + aux3*aux3
                                                        aux4 = aux1*aux1 + aux2*aux2
                                                        WRITE(25, "(e20.10E3)", ADVANCE='NO') aux4
                                                END DO
                                                WRITE(25,*)
                                        END DO
                                CLOSE(25)

                                ! Vext_h = Vext_d
                                ! WRITE(filet, FMT='(a,i0.4,a)') trim(tzprefix) // "Vext_xy_", imod, '.vtk'
                                ! OPEN(UNIT=25, FILE=filet, STATUS='UNKNOWN')
                                !         WRITE(25,2) nx, ny, 1, -xmax*aho, -ymax*aho, 0.0,  dx*aho, dy*aho, 0.0
                                !         WRITE(25,3) nx*ny, "Vext_xy"
                                !         DO iy=1, ny
                                !                 DO ix=1, nx
                                !                         WRITE(25, "(e20.10E3)", ADVANCE='NO') REAL(Vext_h(ix,iy,nz/2+1))
                                !                 END DO
                                !                 WRITE(25,*)
                                !         END DO
                                ! CLOSE(25)

                        

                        !--------------------------------------------------------------------------------!
                        !               Print other averaged quantities                                  !
                        !--------------------------------------------------------------------------------!

                                xm = 0.D0; ym = 0.D0; zm = 0.D0; xym = 0.0
                                DO iz=1, nz
                                        DO iy=1, ny
                                                DO ix=1, nx
                                                        xm = xm + ( x(ix) )**2 * ABS(psi_h(ix,iy,iz))**2
                                                        ym = ym + ( y(iy) )**2 * ABS(psi_h(ix,iy,iz))**2
                                                        zm = zm + ( z(iz) )**2 * ABS(psi_h(ix,iy,iz))**2
                                                        xym = xym + ( x(ix)*y(iy) ) * ABS(psi_h(ix,iy,iz))**2
                                                END DO
                                        END DO
                                END DO

                                xm = SQRT(xm*dx*dy*dz/npart) * aho
                                ym = SQRT(ym*dx*dy*dz/npart) * aho
                                zm = SQRT(zm*dx*dy*dz/npart) * aho
                                xym = (xym*dx*dy*dz/npart) * aho

                                CALL calcHpsi

                                mu_d = 0.D0
                                en_d = 0.D0

                                !$cuf kernel do(3) <<<*,*>>>
                                DO iz=1, nz
                                        DO iy=1, ny
                                                DO ix=1, nx
                                                        mu_d = mu_d + REAL(CONJG(psi_d(ix,iy,iz)) * hpsi(ix,iy,iz)) *dx*dy*dz / norm_d
                                                        en_d = en_d + REAL(CONJG(psi_d(ix,iy,iz)) * hpsi_en(ix,iy,iz)) *dx*dy*dz / norm_d
                                                END DO
                                        END DO
                                END DO

                                mu_h = mu_d
                                en_h = en_d
                                norm_h = norm_d
                                ! normold_h = normold_d

                                ! time = iter*dt/omho*1000

                                aux = (ym-xm) / (xm+ym)

                                OPEN(UNIT=27, FILE=trim(tzprefix) // 'gp.out', STATUS='OLD', ACCESS='APPEND')
                                        ! WRITE(27,100) time0+time, norm_h, a, mu_h, en_h, xm*aho, ym*aho, zm*aho, xym*aho, lz, lz/hbar              ! already multiplied by aho?
                                        WRITE(27,100) time0+time, omega/twopi, a*aho/abohr, mu_h, en_h, xm*aho, ym*aho, zm*aho, xym*aho, lz, lz/hbar
                                CLOSE(27)

                        !--------------------------------------------------------------------------------!
                        !               Print the wave function in time                                  !
                        !--------------------------------------------------------------------------------!

                                IF(MOD(iter, itmod_wf).EQ.0)THEN
                                        psi_h = psi_d
                                        mu_h = mu_d
                                        cntfin = iter/itmod_wf;

                                        WRITE(filet, FMT='(a,i0.2,a)') "psi_", cntfin, '.dat'
                                        OPEN(UNIT=28, FILE=filet, STATUS='UNKNOWN')
                                                WRITE(28,*) psi_h, mu_h
                                        CLOSE(28)
                                ENDIF

                        END IF

                !-------------------------------------------------------------------------------------------------!
                !               Ramp the scattering length                                                        !
                !-------------------------------------------------------------------------------------------------!

                        IF(tramp)THEN

                                ! time=iter*dt/omho*1000

                                IF(time.LE.tf)THEN
                                        a = a0 + (time/tf) * (af-a0)
                                        ! print*, time, a
                                        a = a*abohr / aho

                                        csum = (0.D0,0.D0)
                                        DO itheta=1, ntheta                     ! parallelize?
                                                theta = (itheta-1) * dtheta
                                                caux = (1.D0 + (a_dd/a) * (3.D0 * COS(theta)**2 - 1.D0))**5
                                                caux = SQRT(caux)
                                                csum = csum + SIN(theta)*caux
                                        END DO
                                        csum = csum * dtheta
                                        feps = DREAL(csum)
                                        gammaeps = (64*SQRT(pi)/(3.D0)) * SQRT(a**5) * feps
                                END IF

                        END IF

                !-------------------------------------------------------------------------------------------------!
                !               Expansion experiment                                                              !
                !-------------------------------------------------------------------------------------------------!

                        IF(texpansion)THEN

                                ! time=iter*dt/omho*1000

                                IF(time.GE.tf)THEN
                                        wx=0.D0
                                        wy=0.D0
                                END IF

                        END IF

                !-------------------------------------------------------------------------------------------------!
                !               Rotating bucket experiment                                                        !
                !-------------------------------------------------------------------------------------------------!

                        IF(tvortex)THEN

                                ! time=iter*dt/omho*1000

                                IF(time.LE.tf)THEN
                                        omega = twopi * (time/tf) * omegaf
                                END IF

                        END IF

                END DO

                CLOSE(31)

        !-------------------------------------------------------------------------------------------------!
        !               End of everything. Write final outputs                                            !
        !-------------------------------------------------------------------------------------------------!

                psi_h = psi_d
                mu_h = mu_d

                OPEN(UNIT=28, FILE='psi.dat', STATUS='UNKNOWN')
                        WRITE(28,*) psi_h, mu_h
                CLOSE(28)

        END IF


100 FORMAT((1x,e12.5), 2(1x,f8.2), 2(1x,e17.10), 6(1x,e16.9))
101 FORMAT(i8,5(1x,e17.10))
102 FORMAT(6(1x,e17.10))

2 FORMAT('# vtk DataFile Version 3.0'/&
         '# This is a very nice data file'/&
         'ASCII'/&
         'DATASET STRUCTURED_POINTS'/&
         'DIMENSIONS', 3(1x,i5)/&
         'ORIGIN', 3(1x,e20.10E3)/&
         'SPACING', 3(1x,e20.10E3))

3 FORMAT('POINT_DATA ',i8/&
         'SCALARS ', (a), ' double'/&
         'LOOKUP_TABLE default')


END PROGRAM
