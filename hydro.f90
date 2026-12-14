!Crown Copyright 2012 AWE.
!
! This file is part of CloverLeaf.
!
! CloverLeaf is free software: you can redistribute it and/or modify it under 
! the terms of the GNU General Public License as published by the 
! Free Software Foundation, either version 3 of the License, or (at your option) 
! any later version.
!
! CloverLeaf is distributed in the hope that it will be useful, but 
! WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or 
! FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more 
! details.
!
! You should have received a copy of the GNU General Public License along with 
! CloverLeaf. If not, see http://www.gnu.org/licenses/.

!>  @brief Controls the main hydro cycle.
!>  @author Wayne Gaudin
!>  @details Controls the top level cycle, invoking all the drivers and checks
!>  for outputs and completion.

SUBROUTINE hydro

    USE clover_module
    USE precision_mod, ONLY: wp, dp
    USE timestep_module
    USE viscosity_module
    USE PdV_module
    USE accelerate_module
    USE flux_calc_module
    USE advection_module
    USE reset_field_module

    IMPLICIT NONE

    INTEGER         :: loc(1), tile
    REAL(KIND=dp)   :: timer,timerstart,wall_clock,step_clock
  
    REAL(KIND=wp)   :: kernel_total,totals(parallel%max_task)
    REAL(KIND=dp)   :: grind_time,cells,rstep
    REAL(KIND=dp)   :: step_time,step_grind
    REAL(KIND=dp)   :: first_step,second_step

    timerstart = timer()

    !$ACC DATA &
    !$ACC COPYIN(chunk%tiles(1)%field%density0)   &
    !$ACC COPYIN(chunk%tiles(1)%field%density1)   &
    !$ACC COPYIN(chunk%tiles(1)%field%energy0)    &
    !$ACC COPYIN(chunk%tiles(1)%field%energy1)    &
    !$ACC COPYIN(chunk%tiles(1)%field%pressure)   &
    !$ACC COPYIN(chunk%tiles(1)%field%soundspeed) &
    !$ACC COPYIN(chunk%tiles(1)%field%viscosity)  &
    !$ACC COPYIN(chunk%tiles(1)%field%xvel0)      &
    !$ACC COPYIN(chunk%tiles(1)%field%yvel0)      &
    !$ACC COPYIN(chunk%tiles(1)%field%xvel1)      &
    !$ACC COPYIN(chunk%tiles(1)%field%yvel1)      &
    !$ACC COPYIN(chunk%tiles(1)%field%vol_flux_x) &
    !$ACC COPYIN(chunk%tiles(1)%field%vol_flux_y) &
    !$ACC COPYIN(chunk%tiles(1)%field%mass_flux_x)&
    !$ACC COPYIN(chunk%tiles(1)%field%mass_flux_y)&
    !$ACC COPYIN(chunk%tiles(1)%field%volume)     &
    !$ACC COPYIN(chunk%tiles(1)%field%work_array1)&
    !$ACC COPYIN(chunk%tiles(1)%field%work_array2)&
    !$ACC COPYIN(chunk%tiles(1)%field%work_array3)&
    !$ACC COPYIN(chunk%tiles(1)%field%work_array4)&
    !$ACC COPYIN(chunk%tiles(1)%field%work_array5)&
    !$ACC COPYIN(chunk%tiles(1)%field%work_array6)&
    !$ACC COPYIN(chunk%tiles(1)%field%work_array7)&
    !$ACC COPYIN(chunk%tiles(1)%field%cellx)      &
    !$ACC COPYIN(chunk%tiles(1)%field%celly)      &
    !$ACC COPYIN(chunk%tiles(1)%field%celldx)     &
    !$ACC COPYIN(chunk%tiles(1)%field%celldy)     &
    !$ACC COPYIN(chunk%tiles(1)%field%vertexx)    &
    !$ACC COPYIN(chunk%tiles(1)%field%vertexdx)   &
    !$ACC COPYIN(chunk%tiles(1)%field%vertexy)    &
    !$ACC COPYIN(chunk%tiles(1)%field%vertexdy)   &
    !$ACC COPYIN(chunk%tiles(1)%field%xarea)      &
    !$ACC COPYIN(chunk%tiles(1)%field%yarea)      &
    !$ACC COPY(chunk%left_snd_buffer)    &
    !$ACC COPY(chunk%left_rcv_buffer)    &
    !$ACC COPY(chunk%right_snd_buffer)   &
    !$ACC COPY(chunk%right_rcv_buffer)   &
    !$ACC COPY(chunk%bottom_snd_buffer)  &
    !$ACC COPY(chunk%bottom_rcv_buffer)  &
    !$ACC COPY(chunk%top_snd_buffer)     &
    !$ACC COPY(chunk%top_rcv_buffer)


    DO

        step_time = timer()

        step = step + 1

        CALL timestep()

        CALL PdV(.TRUE.)

        CALL accelerate()

        CALL PdV(.FALSE.)

        CALL flux_calc()

        CALL advection()

        CALL reset_field()

        advect_x = .NOT. advect_x
  
        time = time + dt

        IF(summary_frequency.NE.0) THEN
            IF(MOD(step, summary_frequency).EQ.0) CALL field_summary()
        ENDIF
        IF(visit_frequency.NE.0) THEN
            IF(MOD(step, visit_frequency).EQ.0) CALL visit()
        ENDIF

        ! Sometimes there can be a significant start up cost that appears in the first step.
        ! Sometimes it is due to the number of MPI tasks, or OpenCL kernel compilation.
        ! On the short test runs, this can skew the results, so should be taken into account
        !  in recorded run times.
        IF(step.EQ.1) first_step=(timer() - step_time)
        IF(step.EQ.2) second_step=(timer() - step_time)

        IF(time+g_small.GT.end_time.OR.step.GE.end_step) THEN

            complete=.TRUE.
            CALL field_summary()
            IF(visit_frequency.NE.0) CALL visit()

            wall_clock=timer() - timerstart
            IF ( parallel%boss ) THEN
                WRITE(g_out,*)
                WRITE(g_out,*) 'Calculation complete'
                WRITE(g_out,*) 'Clover is finishing'
                WRITE(g_out,*) 'Wall clock ', wall_clock
                WRITE(g_out,*) 'First step overhead', first_step-second_step
                WRITE(    0,*) 'Wall clock ', wall_clock
                WRITE(    0,*) 'First step overhead', first_step-second_step
            ENDIF

            IF ( profiler_on ) THEN
                ! First we need to find the maximum kernel time for each task. This
                ! seems to work better than finding the maximum time for each kernel and
                ! adding it up, which always gives over 100%. I think this is because it
                ! does not take into account compute overlaps before syncronisations
                ! caused by halo exhanges.
                kernel_total=profiler%timestep+profiler%ideal_gas+profiler%viscosity+profiler%PdV          &
                    +profiler%revert+profiler%acceleration+profiler%flux+profiler%cell_advection   &
                    +profiler%mom_advection+profiler%reset+profiler%summary+profiler%visit         &
                    +profiler%tile_halo_exchange+profiler%self_halo_exchange+profiler%mpi_halo_exchange
                CALL clover_allgather(kernel_total,totals)
                ! So then what I do is use the individual kernel times for the
                ! maximum kernel time task for the profile print
                loc=MAXLOC(totals)
                kernel_total=totals(loc(1))
                CALL clover_allgather(profiler%timestep,totals)
                profiler%timestep=totals(loc(1))
                CALL clover_allgather(profiler%ideal_gas,totals)
                profiler%ideal_gas=totals(loc(1))
                CALL clover_allgather(profiler%viscosity,totals)
                profiler%viscosity=totals(loc(1))
                CALL clover_allgather(profiler%PdV,totals)
                profiler%PdV=totals(loc(1))
                CALL clover_allgather(profiler%revert,totals)
                profiler%revert=totals(loc(1))
                CALL clover_allgather(profiler%acceleration,totals)
                profiler%acceleration=totals(loc(1))
                CALL clover_allgather(profiler%flux,totals)
                profiler%flux=totals(loc(1))
                CALL clover_allgather(profiler%cell_advection,totals)
                profiler%cell_advection=totals(loc(1))
                CALL clover_allgather(profiler%mom_advection,totals)
                profiler%mom_advection=totals(loc(1))
                CALL clover_allgather(profiler%reset,totals)
                profiler%reset=totals(loc(1))
                CALL clover_allgather(profiler%tile_halo_exchange,totals)
                profiler%tile_halo_exchange=totals(loc(1))
                CALL clover_allgather(profiler%self_halo_exchange,totals)
                profiler%self_halo_exchange=totals(loc(1))
                CALL clover_allgather(profiler%mpi_halo_exchange,totals)
                profiler%mpi_halo_exchange=totals(loc(1))
                CALL clover_allgather(profiler%summary,totals)
                profiler%summary=totals(loc(1))
                CALL clover_allgather(profiler%visit,totals)
                profiler%visit=totals(loc(1))

                IF ( parallel%boss ) THEN
                    WRITE(g_out,*)
                    WRITE(g_out,'(a58,2f16.4)')"Profiler Output                 Time            Percentage"
                    WRITE(g_out,'(a23,2f16.4)')"Timestep              :",REAL(profiler%timestep,KIND=dp),&
                        100.0_dp*(REAL(profiler%timestep,KIND=dp)/wall_clock)
                    WRITE(g_out,'(a23,2f16.4)')"Ideal Gas             :",REAL(profiler%ideal_gas,KIND=dp),&
                        100.0_dp*(REAL(profiler%ideal_gas,KIND=dp)/wall_clock)
                    WRITE(g_out,'(a23,2f16.4)')"Viscosity             :",REAL(profiler%viscosity,KIND=dp),&
                        100.0_dp*(REAL(profiler%viscosity,KIND=dp)/wall_clock)
                    WRITE(g_out,'(a23,2f16.4)')"PdV                   :",REAL(profiler%PdV,KIND=dp),&
                        100.0_dp*(REAL(profiler%PdV,KIND=dp)/wall_clock)
                    WRITE(g_out,'(a23,2f16.4)')"Revert                :",REAL(profiler%revert,KIND=dp),&
                        100.0_dp*(REAL(profiler%revert,KIND=dp)/wall_clock)
                    WRITE(g_out,'(a23,2f16.4)')"Acceleration          :",REAL(profiler%acceleration,KIND=dp),&
                        100.0_dp*(REAL(profiler%acceleration,KIND=dp)/wall_clock)
                    WRITE(g_out,'(a23,2f16.4)')"Fluxes                :",REAL(profiler%flux,KIND=dp),&
                        100.0_dp*(REAL(profiler%flux,KIND=dp)/wall_clock)
                    WRITE(g_out,'(a23,2f16.4)')"Cell Advection        :",REAL(profiler%cell_advection,KIND=dp),&
                        100.0_dp*(REAL(profiler%cell_advection,KIND=dp)/wall_clock)
                    WRITE(g_out,'(a23,2f16.4)')"Momentum Advection    :",REAL(profiler%mom_advection,KIND=dp),&
                        100.0_dp*(REAL(profiler%mom_advection,KIND=dp)/wall_clock)
                    WRITE(g_out,'(a23,2f16.4)')"Reset                 :",REAL(profiler%reset,KIND=dp),&
                        100.0_dp*(REAL(profiler%reset,KIND=dp)/wall_clock)
                    WRITE(g_out,'(a23,2f16.4)')"Summary               :",REAL(profiler%summary,KIND=dp),&
                        100.0_dp*(REAL(profiler%summary,KIND=dp)/wall_clock)
                    WRITE(g_out,'(a23,2f16.4)')"Visit                 :",REAL(profiler%visit,KIND=dp),&
                        100.0_dp*(REAL(profiler%visit,KIND=dp)/wall_clock)
                    WRITE(g_out,'(a23,2f16.4)')"Tile Halo Exchange    :",REAL(profiler%tile_halo_exchange,KIND=dp),&
                        100.0_dp*(REAL(profiler%tile_halo_exchange,KIND=dp)/wall_clock)
                    WRITE(g_out,'(a23,2f16.4)')"Self Halo Exchange    :",REAL(profiler%self_halo_exchange,KIND=dp),&
                        100.0_dp*(REAL(profiler%self_halo_exchange,KIND=dp)/wall_clock)
                    WRITE(g_out,'(a23,2f16.4)')"MPI Halo Exchange     :",REAL(profiler%mpi_halo_exchange,KIND=dp),&
                        100.0_dp*(REAL(profiler%mpi_halo_exchange,KIND=dp)/wall_clock)
                    WRITE(g_out,'(a23,2f16.4)')"Total                 :",REAL(kernel_total,KIND=dp),&
                        100.0_dp*(REAL(kernel_total,KIND=dp)/wall_clock)
                    WRITE(g_out,'(a23,2f16.4)')"The Rest              :",wall_clock-REAL(kernel_total,KIND=dp),&
                        100.0_dp*(wall_clock-REAL(kernel_total,KIND=dp))/wall_clock
                ENDIF
            ENDIF

            CALL clover_finalize

            EXIT

        END IF

        IF (parallel%boss) THEN
            wall_clock=timer()-timerstart
            step_clock=timer()-step_time
            WRITE(g_out,*)"Wall clock ",wall_clock
            WRITE(0    ,*)"Wall clock ",wall_clock
            cells = grid%x_cells * grid%y_cells
            rstep = step
            grind_time   = wall_clock/(rstep * cells)
            step_grind   = step_clock/cells
            WRITE(0    ,*)"Average time per cell ",grind_time
            WRITE(g_out,*)"Average time per cell ",grind_time
            WRITE(0    ,*)"Step time per cell    ",step_grind
            WRITE(g_out,*)"Step time per cell    ",step_grind

        END IF

    END DO


!$ACC END DATA

END SUBROUTINE hydro
