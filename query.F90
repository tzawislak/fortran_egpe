MODULE query

        USE cudafor        

        IMPLICIT NONE

        CONTAINS

        SUBROUTINE deviceQuery

                TYPE ( cudaDeviceProp ) :: prop
                INTEGER                 :: nDevices=0,i,ierr

! Number of CUDA - capable devices

                ierr = cudaGetDeviceCount( nDevices )

                IF ( nDevices == 0) THEN
                        PRINT*, "No CUDA devices found"
                        STOP
                ELSE IF ( nDevices == 1) THEN
                        PRINT*, "One CUDA device found" 
                ELSE
                        PRINT*, ndevices,"CUDA devices found"
                END IF

! Loop over devices

                DO i = 0, nDevices-1

                        PRINT*, "       Device Number:", i

                        ierr = cudaGetDeviceProperties( prop, i )
                        
! General device info

                        PRINT*, "               Device Name : ", trim( prop%name )
                        PRINT*, "                       Compute Capability : ", prop%major,".",prop%minor
                        PRINT*, "                       Number of Multiprocessors :  ", prop%multiProcessorCount
                        PRINT*, "                       Max Threads per Multiprocessor : ", prop%maxThreadsPerMultiprocessor
                        PRINT*, "                       Global Memory ( GB ): ", prop%totalGlobalMem/1024.0**3
                        PRINT*, "                       Memory Clock Rate ( KHz ): ", prop%memoryClockRate
                        PRINT*, "                       Memory Bus Width ( bits ): ", prop%memoryBusWidth
                        PRINT*, "                       Peak Memory Bandwidth ( GB / s ): ", 2.0 * prop%memoryClockRate * &
                                                                                            ( prop%memoryBusWidth / 8) * 1.E-6
! Execution Configuration

                        PRINT*, "               Execution Configuration Limits " 
                        PRINT*, "                       Max Grid Dims : ", prop%maxGridSize
                        PRINT*, "                       Max Block Dims : ", prop%maxThreadsDim
                        PRINT*, "                       Max Threads per Block : ", prop%maxThreadsPerBlock

                END DO

        END SUBROUTINE
END MODULE
