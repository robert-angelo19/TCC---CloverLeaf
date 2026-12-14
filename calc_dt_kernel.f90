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

!>  @brief Fortran timestep kernel
!>  @author Wayne Gaudin
!>  @details Calculates the minimum timestep on the mesh chunk based on the CFL
!>  condition, the velocity gradient and the velocity divergence. A safety
!>  factor is used to ensure numerical stability.

MODULE calc_dt_kernel_module
  USE precision_mod, ONLY: wp, dp
  USE wmma

CONTAINS

  SUBROUTINE calc_dt_kernel(x_min,x_max,y_min,y_max,             &
                            g_small,g_big,dtmin,                 &
                            dtc_safe,                            &
                            dtu_safe,                            &
                            dtv_safe,                            &
                            dtdiv_safe,                          &
                            xarea,                               &
                            yarea,                               &
                            cellx,                               &
                            celly,                               &
                            celldx,                              &
                            celldy,                              &
                            volume,                              &
                            density0,                            &
                            energy0,                             &
                            pressure,                            &
                            viscosity_a,                         &
                            soundspeed,                          &
                            xvel0,yvel0,                         &
                            dt_min,                              &
                            dt_min_val,                          &
                            dtl_control,                         &
                            xl_pos,                              &
                            yl_pos,                              &
                            jldt,                                &
                            kldt,                                &
                            small)

    IMPLICIT NONE

    INTEGER :: x_min,x_max,y_min,y_max
    REAL(KIND=dp) :: g_small,g_big,dtmin,dt_min_val
    REAL(KIND=dp) :: dt_min_val_dp
    REAL(KIND=dp) :: dtc_safe,dtu_safe,dtv_safe,dtdiv_safe
    REAL(KIND=wp), DIMENSION(x_min-2:x_max+3,y_min-2:y_max+2) :: xarea
    REAL(KIND=wp), DIMENSION(x_min-2:x_max+2,y_min-2:y_max+3) :: yarea
    REAL(KIND=wp), DIMENSION(x_min-2:x_max+2)             :: cellx
    REAL(KIND=wp), DIMENSION(y_min-2:y_max+2)             :: celly
    REAL(KIND=wp), DIMENSION(x_min-2:x_max+2)             :: celldx
    REAL(KIND=wp), DIMENSION(y_min-2:y_max+2)             :: celldy
    REAL(KIND=wp), DIMENSION(x_min-2:x_max+2,y_min-2:y_max+2) :: volume
    REAL(KIND=wp), DIMENSION(x_min-2:x_max+2,y_min-2:y_max+2) :: density0
    REAL(KIND=wp), DIMENSION(x_min-2:x_max+2,y_min-2:y_max+2) :: energy0
    REAL(KIND=wp), DIMENSION(x_min-2:x_max+2,y_min-2:y_max+2) :: pressure
    REAL(KIND=wp), DIMENSION(x_min-2:x_max+2,y_min-2:y_max+2) :: viscosity_a
    REAL(KIND=wp), DIMENSION(x_min-2:x_max+2,y_min-2:y_max+2) :: soundspeed
    REAL(KIND=wp), DIMENSION(x_min-2:x_max+3,y_min-2:y_max+3) :: xvel0,yvel0
    REAL(KIND=wp), DIMENSION(x_min-2:x_max+3,y_min-2:y_max+3) :: dt_min

    INTEGER          :: dtl_control
    REAL(KIND=dp)    :: xl_pos,yl_pos
    INTEGER          :: jldt,kldt
    INTEGER          :: small

    INTEGER          :: j,k

    REAL(KIND=dp)    :: jk_control
    REAL(KIND=dp)    :: div,dsx,dsy,dtut,dtvt,dtct,dtdivt,cc,dv1,dv2

    small=0
    dt_min_val_dp = REAL(g_big,KIND=dp)
    jk_control=1.1_dp

!$ACC DATA    &
!$ACC PRESENT(celldx,celldy,cellx,celly,density0,soundspeed,viscosity_a,volume) &
!$ACC PRESENT(xarea,xvel0,yarea,yvel0,dt_min) &
!$ACC COPYIN(g_small)

!$ACC KERNELS


!$ACC LOOP INDEPENDENT REDUCTION(MIN : dt_min_val_dp)
    DO k=y_min,y_max
!$ACC LOOP INDEPENDENT PRIVATE(dsx,dsy,cc,dv1,dv2,div,dtct,dtut,dtvt,dtdivt) REDUCTION(MIN : dt_min_val_dp)
      DO j=x_min,x_max

        dsx=REAL(celldx(j),KIND=dp)
        dsy=REAL(celldy(k),KIND=dp)

        cc=REAL(soundspeed(j,k),KIND=dp)*REAL(soundspeed(j,k),KIND=dp)
        cc=cc+2.0_dp*REAL(viscosity_a(j,k),KIND=dp)/REAL(density0(j,k),KIND=dp)
        cc=MAX(SQRT(cc),g_small)

        dtct=dtc_safe*MIN(dsx,dsy)/cc

        div=0.0

        dv1=(REAL(xvel0(j,k),KIND=dp)+REAL(xvel0(j,k+1),KIND=dp))*REAL(xarea(j,k),KIND=dp)
        dv2=(REAL(xvel0(j+1,k),KIND=dp)+REAL(xvel0(j+1,k+1),KIND=dp))*REAL(xarea(j+1,k),KIND=dp)

        div=div+dv2-dv1

        dtut=dtu_safe*2.0_dp*REAL(volume(j,k),KIND=dp)/MAX(ABS(dv1),ABS(dv2),g_small*REAL(volume(j,k),KIND=dp))

        dv1=(REAL(yvel0(j,k),KIND=dp)+REAL(yvel0(j+1,k),KIND=dp))*REAL(yarea(j,k),KIND=dp)
        dv2=(REAL(yvel0(j,k+1),KIND=dp)+REAL(yvel0(j+1,k+1),KIND=dp))*REAL(yarea(j,k+1),KIND=dp)

        div=div+dv2-dv1

        dtvt=dtv_safe*2.0_dp*REAL(volume(j,k),KIND=dp)/MAX(ABS(dv1),ABS(dv2),g_small*REAL(volume(j,k),KIND=dp))

        div=div/(2.0_dp*REAL(volume(j,k),KIND=dp))

        IF(div.LT.-g_small)THEN
          dtdivt=dtdiv_safe*(-1.0_dp/div)
        ELSE
          dtdivt=g_big
        ENDIF

        dt_min_val_dp=MIN(dt_min_val_dp,REAL(dtct,KIND=dp),REAL(dtut,KIND=dp), &
              REAL(dtvt,KIND=dp),REAL(dtdivt,KIND=dp))

      ENDDO
    ENDDO



!$ACC END KERNELS

!$ACC END DATA

    dt_min_val=dt_min_val_dp

    ! Extract the mimimum timestep information
    dtl_control=10.01*(jk_control-INT(jk_control))
    jk_control=jk_control-(jk_control-INT(jk_control))
    jldt=MOD(INT(jk_control),x_max)
    kldt=1+(jk_control/x_max)
    xl_pos=REAL(cellx(jldt),KIND=dp)
    yl_pos=REAL(celly(kldt),KIND=dp)

    IF(dt_min_val.LT.dtmin) small=1

    IF(small.NE.0)THEN
      WRITE(0,*) 'Timestep information:'
      WRITE(0,*) 'j, k                 : ',jldt,kldt
      WRITE(0,*) 'x, y                 : ',cellx(jldt),celly(kldt)
      WRITE(0,*) 'timestep : ',dt_min_val
      WRITE(0,*) 'Cell velocities;'
      WRITE(0,*) xvel0(jldt  ,kldt  ),yvel0(jldt  ,kldt  )
      WRITE(0,*) xvel0(jldt+1,kldt  ),yvel0(jldt+1,kldt  )
      WRITE(0,*) xvel0(jldt+1,kldt+1),yvel0(jldt+1,kldt+1)
      WRITE(0,*) xvel0(jldt  ,kldt+1),yvel0(jldt  ,kldt+1)
      WRITE(0,*) 'density, energy, pressure, soundspeed '
      WRITE(0,*) density0(jldt,kldt),energy0(jldt,kldt),pressure(jldt,kldt),soundspeed(jldt,kldt)
    ENDIF

  END SUBROUTINE calc_dt_kernel

END MODULE calc_dt_kernel_module

