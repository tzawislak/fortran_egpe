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

        !$OMP PARALLEL       
        !$OMP DO
        !$cuf kernel do(3) <<<*,*>>>
        DO iz=1, nz
                DO iy=1, ny
                        DO ix=1, nx
                                psi_old(ix,iy,iz) = psi_d(ix,iy,iz)
                        END DO
                END DO
        END DO
        !$OMP END DO
        !$OMP END PARALLEL

        IF(.NOT.treal)THEN

        !-------------------------------------------------------------------------------------------------!
        !               IMAGINARY TIME                                                                    !
        !-------------------------------------------------------------------------------------------------!

                dt = dt*omho/1000
                en_prev = 1.D0
                en_h = 0.D0

                DO iter = 1, niter

                        CALL calcHpsi

                        !-------------------------------------------------------------------------------------------------!
                        !               Perform a step forward in imaginary time                                          !
                        !-------------------------------------------------------------------------------------------------!
                        !$OMP PARALLEL       
                        !$OMP DO
                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                psi_new(ix,iy,iz) = ( 1.D0 + mu_d * dt ) * psi_d(ix,iy,iz) - dt * hpsi(ix,iy,iz) + &
                                                                     beta * ( psi_d(ix,iy,iz) - psi_old(ix,iy,iz) )
                                        END DO
                                END DO
                        END DO
                        !$OMP END DO
                        !$OMP END PARALLEL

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

                        !$OMP PARALLEL   
                        !$OMP DO
                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                psi_old(ix,iy,iz) = psi_d(ix,iy,iz)
                                        END DO
                                END DO
                        END DO
                        !$OMP END DO
                        !$OMP BARRIER
                        !$OMP DO
                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                psi_d(ix,iy,iz) = SQRT(npart/norm_d) * psi_new(ix,iy,iz)
                                        END DO
                                END DO
                        END DO
                        !$OMP END DO
                        !$OMP END PARALLEL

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
                norm_h = norm_d

                CALL WRITEPSIFINAL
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
                        !$OMP PARALLEL       
                        !$OMP DO
                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                psitilde_aux(ix,iy,iz) = twopi * ky_d(iy) * psitilde(ix,iy,iz)
                                        END DO
                                END DO
                        END DO
                        !$OMP END DO

#if defined(_USE_GPU_)
                        cufft_stat = cufftExecZ2Z(plan_deriva, psitilde_aux, psitilde_aux, CUFFT_INVERSE)
#else

#endif
     
                        !$OMP DO
                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                psitilde_aux2(ix,iy,iz) = x_d(ix) * psitilde_aux(ix,iy,iz) / (nx*ny*nz)
                                        END DO
                                END DO
                        END DO
                        !$OMP END DO
     
                        !$OMP DO
                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                psitilde_aux(ix,iy,iz) = twopi * kx_d(ix) * psitilde(ix,iy,iz)
                                        END DO
                                END DO
                        END DO
                        !$OMP END DO
                        !$OMP END PARALLEL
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

                        OPEN(UNIT=25, FILE=trim(inprefix) // 'imag_nci.txt', STATUS='UNKNOWN', POSITION='APPEND')
                                WRITE(25,102) omega, theta_irr, theta_rig, theta_true, lz, lz/hbar
                        CLOSE(25)

                END IF

        ELSE

        !-------------------------------------------------------------------------------------------------!
        !               REAL TIME                                                                         !
        !-------------------------------------------------------------------------------------------------!

                dt = dt*omho/1000

                DO iter = 1, niter

                        time = iter * dt/omho*1000      ! physical time in ms

                        !$OMP PARALLEL       
                        !$OMP DO
                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                psi_old(ix,iy,iz) = psi_d(ix,iy,iz)
                                        END DO
                                END DO
                        END DO
                        !$OMP END DO
                        !$OMP END PARALLEL
                !-------------------------------------------------------------------------------------------------!
                !               RK4 step                                                                          !
                !-------------------------------------------------------------------------------------------------!

                        CALL calcHpsi

                        !$OMP PARALLEL       
                        !$OMP DO
                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                k1(ix,iy,iz) = - ci * dt * hpsi(ix,iy,iz)
                                                psi_d(ix,iy,iz) = psi_old(ix,iy,iz) + 0.5D0 * k1(ix,iy,iz)
                                        END DO
                                END DO
                        END DO
                        !$OMP END DO
                        !$OMP END PARALLEL

                        CALL calcHpsi
                        
                        !$OMP PARALLEL       
                        !$OMP DO
                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                k2(ix,iy,iz) = - ci * dt * hpsi(ix,iy,iz)
                                                psi_d(ix,iy,iz) = psi_old(ix,iy,iz) + 0.5D0 * k2(ix,iy,iz)
                                        END DO
                                END DO
                        END DO
                        !$OMP END DO
                        !$OMP END PARALLEL

                        CALL calcHpsi
                        
                        !$OMP PARALLEL       
                        !$OMP DO
                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                k3(ix,iy,iz) = - ci * dt * hpsi(ix,iy,iz)
                                                psi_d(ix,iy,iz) = psi_old(ix,iy,iz) + k3(ix,iy,iz)
                                        END DO
                                END DO
                        END DO
                        !$OMP END DO
                        !$OMP END PARALLEL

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
                        
                        !$OMP PARALLEL       
                        !$OMP DO
                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1, nz
                                DO iy=1, ny
                                        DO ix=1, nx
                                                psi_d(ix,iy,iz) = SQRT(npart/norm_d) * psi_d(ix,iy,iz)
                                        END DO
                                END DO
                        END DO
                        !$OMP END DO
                        !$OMP END PARALLEL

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
                !               Calculate the chemical potential and the energy                                   !
                !-------------------------------------------------------------------------------------------------!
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
                        mu_h = mu_d
                        IF(iter==1)THEN
                                en_init = en_h
                        ENDIF
                !-------------------------------------------------------------------------------------------------!
                !               Print some output                                                                 !
                !-------------------------------------------------------------------------------------------------!

                        IF(MOD(iter,itmod).EQ.0)THEN

                                psi_h = psi_d

                                imod = (iter + iter0) / itmod
                                
                                CALL WRITEOBSERVABLES
                                CALL WRITESTATUSREAL
                                CALL WRITEWTXT
                               

                        !--------------------------------------------------------------------------------!
                        !               Print the wave function in time                                  !
                        !--------------------------------------------------------------------------------!

                                IF(MOD(iter, itmod_wf).EQ.0)THEN
                                        psi_h = psi_d
                                        mu_h = mu_d
                                        cntfin = iter/itmod_wf;

                                        CALL WRITEPSI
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



                        IF( ABS( en_h/en_init -1 ) .GT. epsilon_einit )THEN
                                print *, "# End of real time propagation"
                                print *, "# Energy exceeded treshold:", ABS( en_h/en_init -1 )*100, "%"
                                EXIT
                        END IF

                END DO

        !-------------------------------------------------------------------------------------------------!
        !               End of everything. Write final outputs                                            !
        !-------------------------------------------------------------------------------------------------!

                psi_h = psi_d
                mu_h = mu_d

                CALL WRITEPSIFINAL
                CALL WRITESTATUSREAL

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
