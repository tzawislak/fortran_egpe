MODULE calc_hpsi

        USE psi0
        CONTAINS

        SUBROUTINE calcHpsi

                IMPLICIT NONE
        
                INTEGER          :: ix, iy, iz
        
                hpsi = 0.D0
                hpsi_en = 0.D0

        !-------------------------------------------------------------------------------------------------!
        !               Calculate the laplacian                                                           !
        !-------------------------------------------------------------------------------------------------!
#if defined(_USE_GPU_)
                cufft_stat = cufftExecZ2Z(plan_deriva, psi_d, psitilde, CUFFT_FORWARD)
#else
                call dfftw_execute_dft(planDpsi, psi_d, psitilde)
#endif
                !$OMP PARALLEL   
                !$OMP DO
                !$cuf kernel do(3) <<<*,*>>>
                DO iz=1,nz
                        DO iy=1,ny
                                DO ix=1,nx
                                        psitilde_aux(ix,iy,iz) = (kx_d(ix)**2 + ky_d(iy)**2 + kz_d(iz)**2) * psitilde(ix,iy,iz)
                                END DO
                        END DO
                END DO   
                !$OMP END DO
                !$OMP END PARALLEL              

#if defined(_USE_GPU_)
                cufft_stat = cufftExecZ2Z(plan_deriva, psitilde_aux, hpsi, CUFFT_INVERSE)
#else
                call dfftw_execute_dft(planDhpsi,   psitilde_aux, hpsi)
#endif             
                !$OMP PARALLEL   
                !$OMP DO   
                !$cuf kernel do(3) <<<*,*>>>
                DO iz=1,nz
                        DO iy=1,ny
                                DO ix=1,nx
                                        hpsi(ix,iy,iz) = 0.5 * twopi**2 * hpsi(ix,iy,iz)/(nx*ny*nz)
                                END DO
                        END DO
                END DO
                !$OMP END DO
                !$OMP END PARALLEL

        !-------------------------------------------------------------------------------------------------!
        !               Eventually add an angular momentum constraint L_z                                 !
        !-------------------------------------------------------------------------------------------------!

                IF(trotate)THEN
                        !$OMP PARALLEL   
                        !$OMP DO
                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1,nz
                                DO iy=1,ny
                                        DO ix=1,nx
                                                psitilde_aux(ix,iy,iz) = twopi*ky_d(iy) * psitilde(ix,iy,iz)
                                        END DO
                                END DO
                        END DO
                        !$OMP END DO
                        !$OMP END PARALLEL
#if defined(_USE_GPU_)
                        cufft_stat = cufftExecZ2Z(plan_deriva, psitilde_aux, psitilde_aux, CUFFT_INVERSE)
#else
                        call dfftw_execute_dft(planDpsiaux, psitilde_aux, psitilde_aux)
#endif 
                                                
                        !$OMP PARALLEL   
                        !$OMP DO
                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1,nz
                                DO iy=1,ny
                                        DO ix=1,nx
                                                hpsi(ix,iy,iz) = hpsi(ix,iy,iz) + &
                                                               omega/omho * x_d(ix) * psitilde_aux(ix,iy,iz) / (nx*ny*nz)
                                        END DO
                                END DO
                        END DO
                        !$OMP END DO   
                        !$OMP BARRIER
                        !$OMP DO
                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1,nz
                                DO iy=1,ny
                                        DO ix=1,nx
                                                psitilde_aux(ix,iy,iz) = twopi * kx_d(ix) * psitilde(ix,iy,iz)
                                        END DO
                                END DO
                        END DO                 
                        !$OMP END DO
                        !$OMP END PARALLEL
                        
#if defined(_USE_GPU_)
                        cufft_stat = cufftExecZ2Z(plan_deriva, psitilde_aux, psitilde_aux, CUFFT_INVERSE)
#else
                        call dfftw_execute_dft(planDpsiaux, psitilde_aux, psitilde_aux)
#endif
                        !$OMP PARALLEL   
                        !$OMP DO
                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1,nz
                                DO iy=1,ny
                                        DO ix=1,nx
                                                hpsi(ix,iy,iz) = hpsi(ix,iy,iz) - &
                                                               omega/omho * y_d(iy) * psitilde_aux(ix,iy,iz) / (nx*ny*nz)
                                        END DO
                                END DO
                        END DO
                        !$OMP END DO
                        !$OMP END PARALLEL

                END IF

        !-------------------------------------------------------------------------------------------------!
        !               Rotate the external potential trap                                                !
        !-------------------------------------------------------------------------------------------------!

                IF(trotateVext)THEN

                        theta_trap = omega * (time0+time) / 1000
                        !$OMP PARALLEL   
                        !$OMP DO
                        !$cuf kernel do(3) <<<*,*>>>
                        DO iz=1,nz
                                DO iy=1,ny
                                        DO ix=1,nx
                                                Vext_d(ix,iy,iz) = 0.5D0 * (((cos(theta_trap) * x_d(ix) + sin(theta_trap) * y_d(iy)) / ax**2)**2 + &
                                                                            ((cos(theta_trap) * y_d(iy) - sin(theta_trap) * x_d(ix)) / ay**2)**2 + &
                                                                            (z_d(iz)/az**2)**2)
                                        END DO
                                END DO
                        END DO
                        !$OMP END DO
                        !$OMP END PARALLEL

                END IF

    

        !-------------------------------------------------------------------------------------------------!
        !               Calculate Phi_dd=\int dr' V_dd(r-r')|psi(r'')|^2                                   !
        !-------------------------------------------------------------------------------------------------!
                !$OMP PARALLEL   
                !$OMP DO
                !$cuf kernel do(3) <<<*,*>>>
                DO iz=1,nz
                        DO iy=1,ny
                                DO ix=1,nx
                                        rho_d(ix,iy,iz) = ABS(psi_d(ix,iy,iz))**2
                                END DO
                        END DO
                END DO
                !$OMP END DO
                !$OMP END PARALLEL

#if defined(_USE_GPU_)
                cufft_stat = cufftExecD2Z(planfw, rho_d, rhotilde)
#else
                call dfftw_execute_dft_r2c(planfw, rho_d, rhotilde)
#endif 
                !$OMP PARALLEL   
                !$OMP DO
                !$cuf kernel do(3) <<<*,*>>>
                DO iz=1,nz
                        DO iy=1,ny
                                DO ix=1, nx/2+1
                                        vrho(ix,iy,iz) = vtilde(ix,iy,iz) * rhotilde(ix,iy,iz)
                                END DO
                        END DO
                END DO
                !$OMP END DO
                !$OMP END PARALLEL

#if defined(_USE_GPU_)
                cufft_stat = cufftExecZ2D(planbk, vrho, phi_dd)
#else
                call dfftw_execute_dft_c2r(planbk, vrho, phi_dd)
#endif 
                !$OMP PARALLEL   
                !$OMP DO
                !$cuf kernel do(3) <<<*,*>>>
                DO iz=1,nz
                        DO iy=1,ny
                                DO ix=1,nx
                                        phi_dd(ix,iy,iz) = phi_dd(ix,iy,iz) / (nx*ny*nz)
                                END DO
                        END DO
                END DO
                !$OMP END DO
                !$OMP BARRIER

        !-------------------------------------------------------------------------------------------------!
        !               Calculate V|psi>, where V is the full effective potential                         !
        !-------------------------------------------------------------------------------------------------!

                !$OMP DO
                !$cuf kernel do(3) <<<*,*>>>
                DO iz=1,nz
                        DO iy=1,ny
                                DO ix=1,nx
                                        hpsi_en(ix,iy,iz)   =        hpsi(ix,iy,iz)                                      + & 
                                                                     ( Vext_d(ix,iy,iz)                                  + &
                                                                       0.5D0 * 4.D0 * pi * a * rho_d(ix,iy,iz)           + &
                                                                       0.5D0 * phi_dd(ix,iy,iz)                          + &
                                                                       0.4D0 * gammaeps * rho_d(ix,iy,iz) * SQRT(rho_d(ix,iy,iz)) ) * psi_d(ix,iy,iz)
                                        
                                        hpsi(ix,iy,iz)      =        hpsi(ix,iy,iz)                                      + & 
                                                                     ( Vext_d(ix,iy,iz)                                  + &
                                                                       4.D0 * pi * a * rho_d(ix,iy,iz)                   + &
                                                                       phi_dd(ix,iy,iz)                                  + &
                                                                       gammaeps * rho_d(ix,iy,iz) * SQRT(rho_d(ix,iy,iz)) ) * psi_d(ix,iy,iz)
                                END DO
                        END DO
                END DO
                !$OMP END DO
                !$OMP END PARALLEL

        END SUBROUTINE

END MODULE
