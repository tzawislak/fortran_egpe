MODULE constants

#if defined(_USE_GPU_)
        USE cudafor
#endif
        

        IMPLICIT NONE
        REAL    (KIND=8)           :: pi, twopi, mass, npart, dt, rand_pct, &
                                      xmax, ymax, zmax, dx, dy, dz, & 
                                      ax, ay, az, omx, omy, omz, omho, &
                                      aho, abohr, mu_h, en_h, en_prev, en_init, norm_h, normold_h, a, a_dd, &
                                      eps_dd, kxmax, kymax, kzmax, dkx, dky, dkz, &
                                      theta, dtheta, feps, gammaeps, omega, theta_trap, &
                                      omega0, omegaf, t0, tf, beta, &
                                      aux, aux1, aux2, aux3, aux4, &
                                      a0, af, wx=1.D0, wy=1.D0, wz=1.D0, time0, &
                                      omx0, omy0, delta_omega, nu, alphax, alphay, alphaz, &
                                      hbox, rpoly, hbar=0.63507799*1.E5, theta_sc, omega_pert, lambda, time
        COMPLEX (KIND=8)           :: ci = (0.D0,1.D0), caux, csum
        INTEGER                    :: nx, ny, nz, iter, niter, itmod, itmod_wf, ndevice, iter0, &
                                      ntheta, itheta, iaux1, iaux2, iaux3, npot, nvert, ncycle
        LOGICAL                    :: treal, read_psi, trotate, trotateVext, tlhy, tvortex, &
                                      tpi_soliton, tpi_vortex, tpi_quadrupole, tramp, tring, &
                                      texpansion, tbox, tnpotential, tcyl, tpoly, tscissor, tlz, tlz_xy, &
                                      tFilesExist
#if defined(_USE_GPU_)
        REAL    (KIND=8), DEVICE   :: mu_d, en_d, norm_d, normold_d
#else
        REAL    (KIND=8)           :: mu_d, en_d, norm_d, normold_d
#endif
        
        CHARACTER(256)             :: filet, frmt, prefix
        doubleprecision            :: startT, TTime, stt

END MODULE
