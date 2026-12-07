MODULE hydro_procedures

!Modified version: 01/05/2026
!-------------------------------------------------------------------------------
! Section 1.0 Program header
!-------------------------------------------------------------------------------

  !For details of code ownership, model updates etc, see section 1.0 of
  !DigiBog_Hydro

  !Declarations

IMPLICIT NONE

  !Global type definition
  !Define a real kind type q with at least 8 decimal digits and an exponent range
  !from 10**30 to 10**(-30)
INTEGER, PARAMETER :: q = SELECTED_REAL_KIND(P = 8, R = 30)


CONTAINS


!-------------------------------------------------------------------------------
! Section 2.0   Initial transmissivity calculations
!-------------------------------------------------------------------------------

SUBROUTINE trans_height(x_extent, y_extent, no_layers, layer_attributes, &
                          transmissivity, activation_status)

    !This subroutine calculates the peat column's transmissivity from the
    !impermeable base of each column to the top of each layer


    !Declarations

    IMPLICIT NONE 

    !Subroutine arguments 

    !Scalar arguments with INTENT(IN) 
    INTEGER, INTENT(IN) :: x_extent, y_extent
 
    !Array arguments with INTENT(IN)
    INTEGER, DIMENSION(:,:), INTENT(IN) :: no_layers
    REAL(KIND=q), DIMENSION(:,:,:,:), INTENT(IN) :: layer_attributes
    CHARACTER(8), DIMENSION(:,:), INTENT(IN) :: activation_status

    !Array arguments with INTENT(INOUT)
    REAL(KIND=q), DIMENSION(:,:,:,:), INTENT(INOUT) :: transmissivity

    !Local scalars
    INTEGER :: x, y, z 
         
    !-- End of subroutine header -----------------------------------------------

    !Calculations
    
    DO x = 1, x_extent
      DO y = 1, y_extent
        !Calculations only needed for active columns and Dirichlet boundary
        !columns
        IF(activation_status(x, y)     == "on" &
          .OR. activation_status(x, y) == "diri") THEN
          transmissivity(x, y ,1, 1) = layer_attributes(x, y, 1, 1)
          transmissivity(x, y, 1, 2) = layer_attributes(x, y, 1, 1) &
                                     * layer_attributes(x, y, 1, 2)        
          DO z = 2, (no_layers(x, y) - 1)!Ignore ponding layer
            transmissivity(x, y, z, 1) = transmissivity(x, y, z - 1, 1) &
                                       + layer_attributes(x, y, z, 1)
            transmissivity(x, y, z, 2) = transmissivity(x, y, z - 1, 2) & 
                                       + (layer_attributes(x, y, z, 1) &
                                       * layer_attributes(x, y, z, 2))
          END DO
        END IF
      END DO
    END DO

END SUBROUTINE trans_height


!-------------------------------------------------------------------------------
! Section 3.0   Water capacity initialisation
!-------------------------------------------------------------------------------

SUBROUTINE layer_water_depth (x_extent, y_extent, no_layers, &
                                layer_attributes, layer_storage, &
                                activation_status)

    !This subroutine calculates the amount of water (expressed as a depth) capable 
    !of being stored in each layer in each column.

    !Declarations

    IMPLICIT NONE 

    !Subroutine arguments
    
    !Scalar arguments with INTENT(IN) 
    INTEGER, INTENT(IN) :: x_extent, y_extent

    !Array arguments with INTENT(IN) 
    INTEGER, DIMENSION(:,:), INTENT(IN) :: no_layers
    REAL(KIND=q), DIMENSION(:,:,:,:), INTENT(IN) :: layer_attributes
    CHARACTER(8), DIMENSION(:,:), INTENT(IN) :: activation_status
  
    !Array arguments with INTENT(INOUT) 
    REAL(KIND=q), DIMENSION(:,:,:,:), INTENT(INOUT) :: layer_storage

    !Local scalars
    INTEGER :: x, y, z
   
    !-- End of subroutine header -----------------------------------------------

    !Calculations
    
    DO x = 1, x_extent
      DO y = 1, y_extent
        !Calculations only needed for active columns
        IF (activation_status(x, y) == "on") THEN
          layer_storage(x, y, 1, 1) = layer_attributes(x, y, 1, 1)
          layer_storage(x, y, 1, 2) = layer_attributes(x, y, 1, 1) &
                                    * layer_attributes(x, y, 1, 3)        
          DO z = 2, no_layers(x, y)!Ponding layer included
            layer_storage(x, y, z, 1) = layer_storage(x, y, z - 1, 1) & 
                                      + layer_attributes(x, y, z ,1)
            layer_storage(x, y, z, 2) = layer_attributes(x, y, z, 1) &
                                      * layer_attributes(x, y, z, 3)
          END DO
        END IF
      END DO
    END DO

END SUBROUTINE layer_water_depth


!---------------------------------------------------------------------------------------
!Calculating the number of active cell around a discharge cell
!Added by Emmanuel Opoku-Agyemang, 01-05-2024
!---------------------------------------------------------------------------------------


SUBROUTINE active_cell(x_extent, y_extent, activation_status, cell_neighbour_count, cell_neighbour, &
                       cell_neighbour_number)

                               
 !This subroutine calculate the initial water table with reference to the peat surface elevation 
    
    
    !Declarations

    !Declarations

    IMPLICIT NONE  

    !Subroutine arguments
    
    !Scalar arguments with INTENT(IN)
    INTEGER, INTENT(IN) :: x_extent, y_extent
         
    !Array arguments with INTENT(IN) 
                                                             
    CHARACTER(8), DIMENSION(:,:), INTENT(IN) :: activation_status
    
    
  !Array arguments with INTENT(INOUT):
  !INTEGER, INTENT(INOUT) :: cell_neighbour_count  
  REAL(KIND=q), INTENT(INOUT) :: cell_neighbour_count
  REAL(KIND=q), DIMENSION(:,:), INTENT(INOUT) :: cell_neighbour
  REAL(KIND=q), INTENT(INOUT) :: cell_neighbour_number
    !Local scalars 
    INTEGER :: x, y, xn, yn  

 !-- End of subroutine header  -----------------------------------------

    DO x = 1, x_extent
      DO y = 1, y_extent
      !Locating the discharge cells 
      IF (activation_status(x, y) == "out") THEN 
    
      cell_neighbour_count = 0.0 
      
      DO xn = x - 1, (x + 1)
         DO yn = y - 1, (y + 1)
          IF (xn == x .OR. yn == y) THEN
           IF ((xn >=1) .AND. (xn <= x_extent-1) .AND. (yn >= 1) .AND. (yn <= y_extent-1)) THEN 
           IF (activation_status(xn, yn) == "on") THEN
           cell_neighbour_count = cell_neighbour_count + 1 
           cell_neighbour(x, y) = cell_neighbour_count 
            END IF
          END IF
        END IF
         END DO
        END DO
      END IF

      cell_neighbour_number = cell_neighbour_count
    END DO
    END DO
END SUBROUTINE active_cell

!===============================================================================
!  START OF SURFACE-WATER FLOW MODEL
!===============================================================================
! Developers: Emmanuel Opoku-Agyemang
! Mechanical Engineering, 
! School of Engineering, 
! University of Galway, Ireland
! email: e.opokuagyemang1@universityofgalway.ie
!
! Mingming Tong
! Mechanical Engineering, 
! School of Engineering, 
! University of Galway, Ireland
! email: mingming.tong@universityofgalway.ie
!
! Mark G. Healy
! Civil Engineering, 
! School of Engineering, 
! University of Galway, Ireland
! email:mark.healy@universityofgalway.ie
!
! This module was developed to represent surface-water movement and
! redistribution across the peatland domain and to couple surface-water
! processes with the subsurface hydrological model. It supports the
! representation of surface-water storage.
!
! The module forms part of the integrated peatland hydrological framework
! developed to investigate water-table dynamics and hydrological responses
! to peatland restoration.
!===============================================================================

!-------------------------------------------------------------------------------
!CELL SWITCHING SUBROUTINE FOR WETTING AND DRYING CRITERIA
SUBROUTINE initialized_ISO_state(x_extent, y_extent, water_table, ISO_mask, depth_thickness, &
                                 h_fd_old, ISO_DRY, ISO_WET, ponding_water, sim_period, &
                                 activation_status)
!Declarations
IMPLICIT NONE
!Subroutine arguments

!Scalar arguments with INTENT(IN)
    INTEGER, INTENT(IN) :: x_extent, y_extent, sim_period
         
    !Array arguments with INTENT(IN) 
    !INTEGER, DIMENSION(:,:), INTENT(IN) :: 
    REAL(KIND=q), DIMENSION(:,:), INTENT(IN) :: depth_thickness, &
                                                water_table, &
                                                h_fd_old

    !REAL(KIND=q) :: ponding_threshold
    
    INTEGER :: ISO_DRY, ISO_WET

    CHARACTER(8), DIMENSION(:,:), INTENT(IN) :: activation_status

    REAL(KIND=q), DIMENSION(:,:), INTENT(INOUT) :: ponding_water
                                              
                                                   
    INTEGER, DIMENSION(:,:), INTENT(INOUT) :: ISO_mask

    !THRESHOLD PARAMETERS FOR WETTING AND DRYING CRITERIA
    !It can be adjusted to control the sensitivity of the 
    !wetting and drying criteria. 
    REAL(KIND=q), PARAMETER :: WET_THRESHOLD = 2.0
    REAL(KIND=q), PARAMETER :: DRY_THRESHOLD = 2.0
!Local scalars
INTEGER :: x, y
!-- End of subroutine header  -----------------------------------------------
DO x = 1, x_extent
  DO y = 1, y_extent
  IF (activation_status(x, y) == "on") THEN
    !SELECT APPROPRIATE CRITERIA BASED ON SIMULATION PERIOD (SPIN-UP OR MAIN SIMULATION)
    ! 1 = SPIN-UP PERIOD, 2 = MAIN SIMULATION PERIOD
    IF (sim_period == 1) THEN                  
    ponding_water(x, y) = (depth_thickness(x, y) &
                          - water_table(x, y))
      IF (ponding_water(x, y) < WET_THRESHOLD &
          .AND. h_fd_old(x, y) > WET_THRESHOLD) THEN 
        ISO_mask(x, y) = ISO_WET             
      ELSE
       ISO_mask(x, y) = ISO_DRY  
      END IF
      
      ELSEIF (sim_period == 2) THEN
      ! Checking if the previous state of the cell is wet
      ! then apply the drying criterion to determine if the 
      ! cell should be marked as dry
      ponding_water(x, y) = (water_table(x, y) &
                            - depth_thickness(x, y))

      IF(ISO_mask(x, y) == ISO_WET) THEN
            !Drying criterion
          IF (h_fd_old(x, y) < DRY_THRESHOLD .AND. &
            ponding_water(x, y) <= DRY_THRESHOLD .AND. &
            water_table(x, y) < depth_thickness(x, y)) THEN
            ISO_mask(x, y) = ISO_DRY
           END IF
            !If the previous state of the cell is wet, then apply the 
            !drying criterion to determine if the cell should be marked as dry
            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
            !Wetting criterion
            IF (ponding_water(x, y) > WET_THRESHOLD .OR. & 
             h_fd_old(x, y) > WET_THRESHOLD) THEN
            ISO_mask(x, y) = ISO_WET
           END IF        
      END IF

    END IF
  END IF

 END DO
END DO
END SUBROUTINE initialized_ISO_state


!-----------------------------------------------------------------------------------------
!Section SW:  Subroutines for overland flow flux calculations using dynamic wave model
!in x-direction
!-----------------------------------------------------------------------------------------
SUBROUTINE HLL_flux_x(x_extent, y_extent, h_fd_old, hu_mtn_old, hv_mtn_old, &
                      Fx_flux,  ISO_mask, ISO_DRY, ISO_WET, &
                      activation_status)


!This subroutine calculates the numerical fluxes in the x-direction using the 
!HLL approximate Riemann solver. 
!The fluxes are used in the dynamic wave model for overland flow calculations.
    
    !Declarations

  IMPLICIT NONE 
  !Subroutine arguments   

    !Scalar arguments with INTENT(IN)
    INTEGER, INTENT(IN) :: x_extent, y_extent 
         
    !Array arguments with INTENT(IN) 
    !INTEGER, DIMENSION(:,:), INTENT(IN) :: 
    REAL(KIND=q), DIMENSION(:,:), INTENT(IN) :: h_fd_old, &
                                                hu_mtn_old, &
                                                hv_mtn_old
                                               

    !REAL(KIND=q), INTENT(IN) :: ovf_timestep
                               
                                
                                
                                
    !REAL(KIND=q), DIMENSION(:,:), INTENT(INOUT) :: ponding_water

    CHARACTER(8), DIMENSION(:,:), INTENT(IN) :: activation_status
  
    INTEGER, DIMENSION(:,:), INTENT(IN) :: ISO_mask
    INTEGER :: ISO_DRY, ISO_WET
    
    !Array arguments with INTENT(INOUT) 
    REAL(KIND=q), DIMENSION(:,:,:), INTENT(INOUT) :: Fx_flux
    !REAL(KIND=q), DIMENSION(:,:), INTENT(INOUT) :: dw_flux_xplus, dw_flux_xminus
    !Local scalars 
    INTEGER :: x, y

    REAL(KIND=q), PARAMETER :: epsilon = 1.0E-6

    REAL(KIND=q), PARAMETER :: g_gravity = 980.066

    REAL(KIND=q) :: h_L, h_R, hu_L, & 
                    hu_R, hv_L, hv_R

    REAL(KIND=q) :: u_L, u_R, v_L, v_R
    REAL(KIND=q) :: c_L, c_R, S_L, S_R 
    REAL(KIND=q) :: F1, F2, F3


    REAL(KIND=q), DIMENSION(x_extent, y_extent) :: LM_h_L, SM_h_L, &
                                                   LM_h_R, SM_h_R, &
                                                   LM_hu_L, SM_hu_L, &
                                                   LM_hu_R, SM_hu_R, &
                                                   LM_hv_L, SM_hv_L, &
                                                   LM_hv_R, SM_hv_R
!-- End of subroutine header  -----------------------------------------------

DO x = 1, (x_extent - 1)
  DO y = 1, (y_extent - 1)

  
!============================================
!2. INTERFACE (WET-DRY)  CALCULATE FLUXES 
!USING HLL SOL
!============================================

IF (activation_status(x, y) == "neu" &
      .AND. activation_status(x + 1, y) == "on") THEN
        IF(ISO_mask(x + 1, y) == ISO_WET) THEN
        h_L = h_fd_old(x + 1, y)
        !The BC is free outflow. If you want complete no flow, 
        !change the sign to negative (- hu_mtn_old(x + 1, y)
        hu_L = hu_mtn_old(x + 1, y)  
        hv_L = hv_mtn_old(x + 1, y)

        h_R = h_fd_old(x + 1, y)
        hu_R = hu_mtn_old(x + 1, y)
        hv_R = hv_mtn_old(x + 1, y)

        !Calculating the velocities---------------------
      u_L = hu_L / max(h_L, epsilon)
      v_L = hv_L / max(h_L, epsilon)

      u_R = hu_R / max(h_R, epsilon)
      v_R = hv_R / max(h_R, epsilon)
!------------wave speeds----------------
      c_L = sqrt(g_gravity * h_L)
      c_R = sqrt(g_gravity * h_R)

      S_L = min(u_L - c_L, u_R - c_R)
      S_R = max(u_L + c_L, u_R + c_R)
!--------------fluxes-----------------
      IF (S_L >= 0.0) THEN
        F1 = hu_L
        F2 = (hu_L**2 / h_L) + (0.5 * g_gravity * h_L**2)
        F3 = (hu_L * hv_L) / h_L
      ELSE IF (S_R <= 0.0) THEN
        F1 = hu_R
        F2 = (hu_R**2 / h_R) + (0.5 * g_gravity * h_R**2)
        F3 = (hu_R * hv_R) / h_R
      ELSE
        F1 = (S_R * hu_L - S_L * hu_R + S_L * S_R * (h_R - h_L)) / (S_R - S_L)

        F2 = (S_R * ((hu_L**2 / h_L) + (0.5 * g_gravity * h_L**2)) - &
              S_L * ((hu_R**2 / h_R) + (0.5 * g_gravity * h_R**2)) + &
              S_L * S_R * (hu_R - hu_L)) / (S_R - S_L)

        F3 = (S_R * ((hu_L * hv_L) / h_L) - &
              S_L * ((hu_R * hv_R) / h_R) + &
              S_L * S_R * (hv_R - hv_L)) / (S_R - S_L)
      END IF

      Fx_flux(x, y, 1) = F1
      Fx_flux(x, y, 2) = F2
      Fx_flux(x, y, 3) = F3
     END IF

    ELSEIF (activation_status(x, y) == "diri" &
      .OR. activation_status(x, y) == "out" &
       .AND. activation_status(x + 1, y) == "on") THEN
        IF(ISO_mask(x + 1, y) == ISO_WET) THEN
       
        h_L = h_fd_old(x + 1, y)
      !The BC is free outflow. If you want complete no flow, 
      !change the sign to negative (- hu_mtn_old(x + 1, y)
        hv_L = hv_mtn_old(x + 1, y)
        hu_L = hu_mtn_old(x + 1, y)   

        h_R = h_fd_old(x + 1, y)
        hu_R = hu_mtn_old(x + 1, y)
        hv_R = hv_mtn_old(x + 1, y)

  !Calculating the velocities---------------------
      u_L = hu_L / max(h_L, epsilon)
      v_L = hv_L / max(h_L, epsilon)

      u_R = hu_R / max(h_R, epsilon)
      v_R = hv_R / max(h_R, epsilon)
!------------wave speeds----------------
      c_L = sqrt(g_gravity * h_L)
      c_R = sqrt(g_gravity * h_R)

      S_L = min(u_L - c_L, u_R - c_R)
      S_R = max(u_L + c_L, u_R + c_R)
!--------------fluxes-----------------
      IF (S_L >= 0.0) THEN
        F1 = hu_L
        F2 = (hu_L**2 / h_L) + (0.5 * g_gravity * h_L**2)
        F3 = (hu_L * hv_L) / h_L
      ELSE IF (S_R <= 0.0) THEN
        F1 = hu_R
        F2 = (hu_R**2 / h_R) + (0.5 * g_gravity * h_R**2)
        F3 = (hu_R * hv_R) / h_R
      ELSE
        F1 = (S_R * hu_L - S_L * hu_R + S_L * S_R * (h_R - h_L)) / (S_R - S_L)

        F2 = (S_R * ((hu_L**2 / h_L) + (0.5 * g_gravity * h_L**2)) - &
              S_L * ((hu_R**2 / h_R) + (0.5 * g_gravity * h_R**2)) + &
              S_L * S_R * (hu_R - hu_L)) / (S_R - S_L)

        F3 = (S_R * ((hu_L * hv_L) / h_L) - &
              S_L * ((hu_R * hv_R) / h_R) + &
              S_L * S_R * (hv_R - hv_L)) / (S_R - S_L)
      END IF

      Fx_flux(x, y, 1) = F1
      Fx_flux(x, y, 2) = F2
      Fx_flux(x, y, 3) = F3
      END IF

    ELSEIF (activation_status(x, y) == "on" &
       .AND. activation_status(x + 1, y) == "on") THEN
    IF(ISO_mask(x, y) == ISO_WET .AND. ISO_mask(x + 1, y) == ISO_WET) THEN
  !Calculating the left and right states at the cell interface

         SM_h_L(x, y) = (h_fd_old(x, y) - h_fd_old(x - 1, y))/ &
                      (h_fd_old(x + 1, y) - h_fd_old(x, y) + epsilon)

        SM_h_R(x, y) = (h_fd_old(x + 1, y) - h_fd_old(x, y))/ &
                      (h_fd_old(x + 2, y) - h_fd_old(x + 1, y) + epsilon)

        LM_h_L(x, y) = max(0.0, min(0.0, min(1.0, SM_h_L(x, y))))
        LM_h_R(x, y) = max(0.0, min(0.0, min(1.0, SM_h_R(x, y))))



        SM_hu_L(x, y) = (hu_mtn_old(x, y) - hu_mtn_old(x - 1, y))/ &
                        (hu_mtn_old(x + 1, y) - hu_mtn_old(x, y) + epsilon)

         SM_hu_R(x, y) = (hu_mtn_old(x + 1, y) - hu_mtn_old(x, y))/ &
                        (hu_mtn_old(x + 2, y) - hu_mtn_old(x + 1, y) + epsilon)

        LM_hu_L(x, y) = max(0.0, min(0.0, min(1.0, SM_hu_L(x, y))))
        LM_hu_R(x, y) = max(0.0, min(0.0, min(1.0, SM_hu_R(x, y))))


        SM_hv_L(x, y) = (hv_mtn_old(x, y) - hv_mtn_old(x - 1, y))/ &
                      (hv_mtn_old(x + 1, y) - hv_mtn_old(x, y) + epsilon)

        SM_hv_R(x, y) = (hv_mtn_old(x + 1, y) - hv_mtn_old(x, y))/ &
                      (hv_mtn_old(x + 2, y) - hv_mtn_old(x + 1, y) + epsilon)


        LM_hv_L(x, y) = max(0.0, min(0.0, min(1.0, SM_hv_L(x, y))))
        LM_hv_R(x, y) = max(0.0, min(0.0, min(1.0, SM_hv_R(x, y))))


        h_L = h_fd_old(x, y) +   0.5*LM_h_L(x, y)*(h_fd_old(x + 1, y) - h_fd_old(x, y))
        hu_L = hu_mtn_old(x, y)  + 0.5*LM_hu_L(x, y)*(hu_mtn_old(x + 1, y) - hu_mtn_old(x, y))  
        hv_L = hv_mtn_old(x, y)  + 0.5*LM_hv_L(x, y)*(hv_mtn_old(x + 1, y) - hv_mtn_old(x, y))

        h_R = h_fd_old(x + 1, y) - 0.5*LM_h_R(x, y)*(h_fd_old(x + 2, y) - h_fd_old(x + 1, y))
        hu_R = hu_mtn_old(x + 1, y) - 0.5*LM_hu_R(x, y)*(hu_mtn_old(x + 2, y) - hu_mtn_old(x + 1, y))
        hv_R = hv_mtn_old(x + 1, y) - 0.5*LM_hv_R(x, y)*(hv_mtn_old(x + 2, y) - hv_mtn_old(x + 1, y))
!Calculating the velocities---------------------
      u_L = hu_L / max(h_L, epsilon)
      v_L = hv_L / max(h_L, epsilon)

      u_R = hu_R / max(h_R, epsilon)
      v_R = hv_R / max(h_R, epsilon)
!------------wave speeds----------------
      c_L = sqrt(g_gravity * h_L)
      c_R = sqrt(g_gravity * h_R)

      S_L = min(u_L - c_L, u_R - c_R)
      S_R = max(u_L + c_L, u_R + c_R)
!--------------fluxes-----------------
      IF (S_L >= 0.0) THEN
        F1 = hu_L
        F2 = (hu_L**2 / h_L) + (0.5 * g_gravity * h_L**2)
        F3 = (hu_L * hv_L) / h_L
      ELSE IF (S_R <= 0.0) THEN
        F1 = hu_R
        F2 = (hu_R**2 / h_R) + (0.5 * g_gravity * h_R**2)
        F3 = (hu_R * hv_R) / h_R
      ELSE
        F1 = (S_R * hu_L - S_L * hu_R + S_L * S_R * (h_R - h_L)) / (S_R - S_L)

        F2 = (S_R * ((hu_L**2 / h_L) + (0.5 * g_gravity * h_L**2)) - &
              S_L * ((hu_R**2 / h_R) + (0.5 * g_gravity * h_R**2)) + &
              S_L * S_R * (hu_R - hu_L)) / (S_R - S_L)

        F3 = (S_R * ((hu_L * hv_L) / h_L) - &
              S_L * ((hu_R * hv_R) / h_R) + &
              S_L * S_R * (hv_R - hv_L)) / (S_R - S_L)
      END IF

      Fx_flux(x, y, 1) = F1
      Fx_flux(x, y, 2) = F2
      Fx_flux(x, y, 3) = F3

     !Left is wet and right is dry, water flows from left to right (infiltration)
     ELSEIF(ISO_mask(x, y) == ISO_WET .AND. ISO_mask(x + 1, y) == ISO_DRY) THEN
      h_L = h_fd_old(x, y)
      hu_L = hu_mtn_old(x, y)
      hv_L = hv_mtn_old(x, y)

      h_R = h_fd_old(x + 1, y)
      hu_R = 0.0
      hv_R = 0.0

!Calculating the velocities---------------------
      u_L = hu_L / max(h_L, epsilon)
      v_L = hv_L / max(h_L, epsilon)

      u_R = hu_R / max(h_R, epsilon)
      v_R = hv_R / max(h_R, epsilon)
!------------wave speeds----------------
      c_L = sqrt(g_gravity * h_L)
      c_R = sqrt(g_gravity * h_R)

      S_L = u_L - c_L
      S_R = u_L + 2.0*c_L

!--------------fluxes-----------------
      IF (S_L >= 0.0) THEN
        F1 = hu_L
        F2 = (hu_L**2 / h_L) + (0.5 * g_gravity * h_L**2)
        F3 = (hu_L * hv_L) / h_L
      ELSE IF (S_R <= 0.0) THEN
        F1 = hu_R
        F2 = (hu_R**2 / h_R) + (0.5 * g_gravity * h_R**2)
        F3 = (hu_R * hv_R) / h_R
      ELSE
        F1 = (S_R * hu_L - S_L * hu_R + S_L * S_R * (h_R - h_L)) / (S_R - S_L)

        F2 = (S_R * ((hu_L**2 / h_L) + (0.5 * g_gravity * h_L**2)) - &
              S_L * ((hu_R**2 / h_R) + (0.5 * g_gravity * h_R**2)) + &
              S_L * S_R * (hu_R - hu_L)) / (S_R - S_L)

        F3 = (S_R * ((hu_L * hv_L) / h_L) - &
              S_L * ((hu_R * hv_R) / h_R) + &
              S_L * S_R * (hv_R - hv_L)) / (S_R - S_L)
      END IF

      Fx_flux(x, y, 1) = F1
      Fx_flux(x, y, 2) = F2
      Fx_flux(x, y, 3) = F3
    
    
!Right is wet and left is dry, water flows from right to left (infiltration)
!============================================
!2. INTERFACE (WET-DRY)  CALCULATE FLUXES 
!USING HLL SOL
!============================================
       ELSE IF(ISO_mask(x, y) == ISO_DRY .AND. ISO_mask(x + 1, y) == ISO_WET) THEN
        h_L = h_fd_old(x, y)
        hu_L = 0.0
        hv_L = 0.0


        h_R = h_fd_old(x + 1, y)
        hu_R = hu_mtn_old(x + 1, y)
        hv_R = hv_mtn_old(x + 1, y)

!Calculating the velocities---------------------
      u_L = hu_L / max(h_L, epsilon)
      v_L = hv_L / max(h_L, epsilon)

      u_R = hu_R / max(h_R, epsilon)
      v_R = hv_R / max(h_R, epsilon)
!------------wave speeds----------------
      c_L = sqrt(g_gravity * h_L)
      c_R = sqrt(g_gravity * h_R)

       S_L = u_R - 2.0*c_L
       S_R = u_R + c_L

!--------------fluxes-----------------
      IF (S_L >= 0.0) THEN
        F1 = hu_L
        F2 = (hu_L**2 / h_L) + (0.5 * g_gravity * h_L**2)
        F3 = (hu_L * hv_L) / h_L
      ELSE IF (S_R <= 0.0) THEN
        F1 = hu_R
        F2 = (hu_R**2 / h_R) + (0.5 * g_gravity * h_R**2)
        F3 = (hu_R * hv_R) / h_R
      ELSE
        F1 = (S_R * hu_L - S_L * hu_R + S_L * S_R * (h_R - h_L)) / (S_R - S_L)

        F2 = (S_R * ((hu_L**2 / h_L) + (0.5 * g_gravity * h_L**2)) - &
              S_L * ((hu_R**2 / h_R) + (0.5 * g_gravity * h_R**2)) + &
              S_L * S_R * (hu_R - hu_L)) / (S_R - S_L)

        F3 = (S_R * ((hu_L * hv_L) / h_L) - &
              S_L * ((hu_R * hv_R) / h_R) + &
              S_L * S_R * (hv_R - hv_L)) / (S_R - S_L)
      END IF

      Fx_flux(x, y, 1) = F1
      Fx_flux(x, y, 2) = F2
      Fx_flux(x, y, 3) = F3
    END IF

  ELSEIF (activation_status(x, y) == "on" &
       .AND. activation_status(x + 1, y) == "neu") THEN
        IF(ISO_mask(x, y) == ISO_WET) THEN
    
        h_L = h_fd_old(x, y)
        hu_L = hu_mtn_old(x, y)
        hv_L = hv_mtn_old(x, y)

        h_R = h_fd_old(x, y)
        !The BC is free outflow. If you want complete no flow, 
        !change the sign to negative (- hu_mtn_old(x, y))
        hv_R = hv_mtn_old(x, y)          
        hu_R = hu_mtn_old(x, y)          
                                
        !Calculating the velocities---------------------
      u_L = hu_L / max(h_L, epsilon)
      v_L = hv_L / max(h_L, epsilon)

      u_R = hu_R / max(h_R, epsilon)
      v_R = hv_R / max(h_R, epsilon)
!------------wave speeds----------------
      c_L = sqrt(g_gravity * h_L)
      c_R = sqrt(g_gravity * h_R)

      S_L = min(u_L - c_L, u_R - c_R)
      S_R = max(u_L + c_L, u_R + c_R)
!--------------fluxes-----------------
      IF (S_L >= 0.0) THEN
        F1 = hu_L
        F2 = (hu_L**2 / h_L) + (0.5 * g_gravity * h_L**2)
        F3 = (hu_L * hv_L) / h_L
      ELSE IF (S_R <= 0.0) THEN
        F1 = hu_R
        F2 = (hu_R**2 / h_R) + (0.5 * g_gravity * h_R**2)
        F3 = (hu_R * hv_R) / h_R
      ELSE
        F1 = (S_R * hu_L - S_L * hu_R + S_L * S_R * (h_R - h_L)) / (S_R - S_L)

        F2 = (S_R * ((hu_L**2 / h_L) + (0.5 * g_gravity * h_L**2)) - &
              S_L * ((hu_R**2 / h_R) + (0.5 * g_gravity * h_R**2)) + &
              S_L * S_R * (hu_R - hu_L)) / (S_R - S_L)

        F3 = (S_R * ((hu_L * hv_L) / h_L) - &
              S_L * ((hu_R * hv_R) / h_R) + &
              S_L * S_R * (hv_R - hv_L)) / (S_R - S_L)
      END IF

      Fx_flux(x, y, 1) = F1
      Fx_flux(x, y, 2) = F2
      Fx_flux(x, y, 3) = F3
      END IF

  ELSEIF (activation_status(x, y) == "on" &
       .AND. activation_status(x + 1, y) == "diri" &
       .OR. activation_status(x + 1, y) == "out") THEN
       IF(ISO_mask(x, y) == ISO_WET) THEN

        h_L = h_fd_old(x, y)
        hu_L = hu_mtn_old(x, y)
        hv_L = hv_mtn_old(x, y)

        h_R = h_fd_old(x, y)
        !The BC is free outflow. If you want complete no flow, 
        !change the sign to negative (- hu_mtn_old(x, y))
        hv_R = hv_mtn_old(x, y)          
        hu_R = hu_mtn_old(x, y)          
       
        !Calculating the velocities---------------------
      u_L = hu_L / max(h_L, epsilon)
      v_L = hv_L / max(h_L, epsilon)

      u_R = hu_R / max(h_R, epsilon)
      v_R = hv_R / max(h_R, epsilon)
!------------wave speeds----------------
      c_L = sqrt(g_gravity * h_L)
      c_R = sqrt(g_gravity * h_R)

      S_L = min(u_L - c_L, u_R - c_R)
      S_R = max(u_L + c_L, u_R + c_R)
!--------------fluxes-----------------
      IF (S_L >= 0.0) THEN
        F1 = hu_L
        F2 = (hu_L**2 / h_L) + (0.5 * g_gravity * h_L**2)
        F3 = (hu_L * hv_L) / h_L
      ELSE IF (S_R <= 0.0) THEN
        F1 = hu_R
        F2 = (hu_R**2 / h_R) + (0.5 * g_gravity * h_R**2)
        F3 = (hu_R * hv_R) / h_R
      ELSE
        F1 = (S_R * hu_L - S_L * hu_R + S_L * S_R * (h_R - h_L)) / (S_R - S_L)

        F2 = (S_R * ((hu_L**2 / h_L) + (0.5 * g_gravity * h_L**2)) - &
              S_L * ((hu_R**2 / h_R) + (0.5 * g_gravity * h_R**2)) + &
              S_L * S_R * (hu_R - hu_L)) / (S_R - S_L)

        F3 = (S_R * ((hu_L * hv_L) / h_L) - &
              S_L * ((hu_R * hv_R) / h_R) + &
              S_L * S_R * (hv_R - hv_L)) / (S_R - S_L)
      END IF

      Fx_flux(x, y, 1) = F1
      Fx_flux(x, y, 2) = F2
      Fx_flux(x, y, 3) = F3
    END IF
    END IF

  END DO 
 END DO
        
END SUBROUTINE HLL_flux_x


!-----------------------------------------------------------------------------------------
! Section B.0**   Subroutines for overland flow flux calculations using dynamic wave model
!in x-direction
!-----------------------------------------------------------------------------------------
SUBROUTINE HLL_flux_y(x_extent, y_extent, h_fd_old, hu_mtn_old, hv_mtn_old, &
                      Gy_flux,  ISO_mask, ISO_DRY, ISO_WET, &
                      activation_status)

!This subroutine calculates the numerical fluxes in the x-direction using the 
!HLL approximate Riemann solver. 
!The fluxes are used in the dynamic wave model for overland flow calculations.

!Declarations

 IMPLICIT NONE 
  !Subroutine arguments   

    !Scalar arguments with INTENT(IN)
    INTEGER, INTENT(IN) :: x_extent, y_extent 
         
    !Array arguments with INTENT(IN) 
    !INTEGER, DIMENSION(:,:), INTENT(IN) :: 
    REAL(KIND=q), DIMENSION(:,:), INTENT(IN) :: h_fd_old, &
                                                hu_mtn_old, &
                                                hv_mtn_old
                                               
    ! REAL(KIND=q), INTENT(IN) :: ovf_timestep
                               
                               
                                
    !REAL(KIND=q), DIMENSION(:,:), INTENT(INOUT) :: ponding_water                                           
    CHARACTER(8), DIMENSION(:,:), INTENT(IN) :: activation_status
    INTEGER, DIMENSION(:,:), INTENT(IN) :: ISO_mask
    INTEGER :: ISO_DRY, ISO_WET
   
    !Array arguments with INTENT(INOUT) 
    REAL(KIND=q), DIMENSION(:,:,:), INTENT(INOUT) :: Gy_flux

    !Local scalars 
    INTEGER :: x, y

    REAL(KIND=q), PARAMETER :: epsilon = 1.0E-6
    REAL(KIND=q), PARAMETER :: g_gravity = 980.066

    REAL(KIND=q) :: h_B, h_T, hu_B, & 
                    hu_T, hv_B, hv_T

    REAL(KIND=q) :: u_B, u_T, v_B, v_T
    REAL(KIND=q) :: c_B, c_T, S_B, S_T 
    REAL(KIND=q) :: G1, G2, G3


   REAL(KIND=q), DIMENSION(x_extent, y_extent) :: LM_h_B, SM_h_B, &
                                                  LM_h_T, SM_h_T, &
                                                  LM_hu_B, SM_hu_B, &
                                                  LM_hu_T, SM_hu_T, &
                                                  LM_hv_B, SM_hv_B, &
                                                  LM_hv_T, SM_hv_T
!-- End of subroutine header  -----------------------------------------------

DO y = 1, (y_extent - 1)
  DO x = 1, (x_extent - 1)


!============================================
!Implementing what happens at the boundaries
!============================================
    IF (activation_status(x, y) == "neu" &
      .AND. activation_status(x, y + 1) == "on") THEN
      IF(ISO_mask(x, y + 1) == ISO_WET) THEN
        h_B = h_fd_old(x, y + 1)
        hu_B = hu_mtn_old(x, y + 1)
        !The BC is free outflow. If you want complete no flow, 
        !change the sign to negative (- hu_mtn_old(x, y + 1))
        hv_B = hv_mtn_old(x, y + 1) 
        
        
        h_T = h_fd_old(x, y + 1)
        hu_T = hu_mtn_old(x, y + 1)
        hv_T = hv_mtn_old(x, y + 1)

 !Calculating the velocities---------------------
      u_B = hu_B / max(h_B, epsilon)
      v_B = hv_B / max(h_B, epsilon)
      u_T = hu_T / max(h_T, epsilon)
      v_T = hv_T / max(h_T, epsilon)

!------------wave speeds----------------
      c_B = sqrt(g_gravity * h_B)
      c_T = sqrt(g_gravity * h_T)

      S_B = min(v_B - c_B, v_T - c_T)
      S_T = max(v_B + c_B, v_T + c_T)

!--------------fluxes-----------------
  IF (S_B >= 0.0) THEN
      G1 = hv_B
      G2 = (hu_B * hv_B) / h_B
      G3 = (hv_B**2 / h_B) + (0.5 * g_gravity * h_B**2)
ELSE IF (S_T <= 0.0) THEN
      G1 = hv_T
      G2 = (hu_T * hv_T) / h_T
      G3 = (hv_T**2 / h_T) + (0.5 * g_gravity * h_T**2)
ELSE
     G1 = (S_T * hv_B - S_B * hv_T + S_B * S_T * (h_T - h_B)) / (S_T - S_B)

     G2 = (S_T * ((hu_B * hv_B) / h_B) - &
          S_B * ((hu_T * hv_T) / h_T) + &
          S_B * S_T * (hu_T - hu_B)) / (S_T - S_B)

    G3 = (S_T * ((hv_B**2 / h_B) + (0.5 * g_gravity * h_B**2)) - &
         S_B * ((hv_T**2 / h_T) + (0.5 * g_gravity * h_T**2)) + &
         S_B * S_T * (hv_T - hv_B)) / (S_T - S_B)
   END IF

      Gy_flux(x, y, 1) = G1
      Gy_flux(x, y, 2) = G2
      Gy_flux(x, y, 3) = G3  
      END IF
      
    ELSEIF (activation_status(x, y) == "diri" &
         .OR. activation_status(x, y) == "out" &
           .AND. activation_status(x, y + 1) == "on") THEN
        IF(ISO_mask(x, y + 1) == ISO_WET) THEN
        h_B = h_fd_old(x, y + 1)
        hu_B = hu_mtn_old(x, y + 1)
        hv_B = hv_mtn_old(x, y + 1)

        h_T = h_fd_old(x, y + 1)
        hu_T = hu_mtn_old(x, y + 1)
        hv_T = hv_mtn_old(x, y + 1)
      

 !Calculating the velocities---------------------
      u_B = hu_B / max(h_B, epsilon)
      v_B = hv_B / max(h_B, epsilon)
      u_T = hu_T / max(h_T, epsilon)
      v_T = hv_T / max(h_T, epsilon)

!------------wave speeds----------------
      c_B = sqrt(g_gravity * h_B)
      c_T = sqrt(g_gravity * h_T)
      S_B = min(v_B - c_B, v_T - c_T)
      S_T = max(v_B + c_B, v_T + c_T)

!--------------fluxes-----------------
  IF (S_B >= 0.0) THEN
      G1 = hv_B
      G2 = (hu_B * hv_B) / h_B
      G3 = (hv_B**2 / h_B) + (0.5 * g_gravity * h_B**2)
ELSE IF (S_T <= 0.0) THEN
      G1 = hv_T
      G2 = (hu_T * hv_T) / h_T
      G3 = (hv_T**2 / h_T) + (0.5 * g_gravity * h_T**2)
ELSE
     G1 = (S_T * hv_B - S_B * hv_T + S_B * S_T * (h_T - h_B)) / (S_T - S_B)

     G2 = (S_T * ((hu_B * hv_B) / h_B) - &
          S_B * ((hu_T * hv_T) / h_T) + &
          S_B * S_T * (hu_T - hu_B)) / (S_T - S_B)

    G3 = (S_T * ((hv_B**2 / h_B) + (0.5 * g_gravity * h_B**2)) - &
         S_B * ((hv_T**2 / h_T) + (0.5 * g_gravity * h_T**2)) + &
         S_B * S_T * (hv_T - hv_B)) / (S_T - S_B)
END IF

      Gy_flux(x, y, 1) = G1
      Gy_flux(x, y, 2) = G2
      Gy_flux(x, y, 3) = G3  
      END IF 

  ELSEIF (activation_status(x, y) == "on" &
       .AND. activation_status(x, y + 1) == "on") THEN
 IF(ISO_mask(x, y) == ISO_WET .AND. ISO_mask(x, y + 1) == ISO_WET) THEN
  !Calculating the left and right states at the cell interface
      
  SM_h_B(x, y) = (h_fd_old(x, y) - h_fd_old(x, y - 1))/ &
              (h_fd_old(x, y + 1) - h_fd_old(x, y) + epsilon)

  SM_h_T(x, y) = (h_fd_old(x, y + 1) - h_fd_old(x, y))/ &
              (h_fd_old(x, y + 2) - h_fd_old(x, y + 1) + epsilon)


  LM_h_B(x, y) = max(0.0, min(0.0, min(1.0, SM_h_B(x, y))))
  LM_h_T(x, y) = max(0.0, min(0.0, min(1.0, SM_h_T(x, y))))

  SM_hu_B(x, y) = (hu_mtn_old(x, y) - hu_mtn_old(x, y - 1))/ &
              (hu_mtn_old(x, y + 1) - hu_mtn_old(x, y) + epsilon)

  SM_hu_T(x, y) = (hu_mtn_old(x, y + 1) - hu_mtn_old(x, y))/ &
              (hu_mtn_old(x, y + 2) - hu_mtn_old(x, y + 1) + epsilon)


  LM_hu_B(x, y) = max(0.0, min(0.0, min(1.0, SM_hu_B(x, y))))
  LM_hu_T(x, y) = max(0.0, min(0.0, min(1.0, SM_hu_T(x, y))))


  SM_hv_B(x, y) = (hv_mtn_old(x, y) - hv_mtn_old(x, y - 1))/ &
                (hv_mtn_old(x, y + 1) - hv_mtn_old(x, y) + epsilon)

  SM_hv_T(x, y) = (hv_mtn_old(x, y + 1) - hv_mtn_old(x, y))/ &
                (hv_mtn_old(x, y + 2) - hv_mtn_old(x, y + 1) + epsilon)


  LM_hv_B(x, y) = max(0.0, min(0.0, min(1.0, SM_hv_B(x, y))))
  LM_hv_T(x, y) = max(0.0, min(0.0, min(1.0, SM_hv_T(x, y))))

  h_B = h_fd_old(x, y) +   0.5*LM_h_B(x, y)*(h_fd_old(x, y + 1) - h_fd_old(x, y))
  hu_B = hu_mtn_old(x, y)  + 0.5*LM_hu_B(x, y)*(hu_mtn_old(x, y + 1) - hu_mtn_old(x, y))  
  hv_B = hv_mtn_old(x, y)  + 0.5*LM_hv_B(x, y)*(hv_mtn_old(x, y + 1) - hv_mtn_old(x, y))

  h_T = h_fd_old(x, y + 1) - 0.5*LM_h_T(x, y)*(h_fd_old(x, y + 2) - h_fd_old(x, y + 1))
  hu_T = hu_mtn_old(x, y + 1) - 0.5*LM_hu_T(x, y)*(hu_mtn_old(x, y + 2) - hu_mtn_old(x, y + 1))
  hv_T = hv_mtn_old(x, y + 1) - 0.5*LM_hv_T(x, y)*(hv_mtn_old(x, y + 2) - hv_mtn_old(x, y + 1))
!Calculating the velocities---------------------
      u_B = hu_B / max(h_B, epsilon)
      v_B = hv_B / max(h_B, epsilon)
      u_T = hu_T / max(h_T, epsilon)
      v_T = hv_T / max(h_T, epsilon)

!------------wave speeds----------------
      c_B = sqrt(g_gravity * h_B)
      c_T = sqrt(g_gravity * h_T)
      S_B = min(v_B - c_B, v_T - c_T)
      S_T = max(v_B + c_B, v_T + c_T)

!--------------fluxes-----------------
  IF (S_B >= 0.0) THEN
      G1 = hv_B
      G2 = (hu_B * hv_B) / h_B
      G3 = (hv_B**2 / h_B) + (0.5 * g_gravity * h_B**2)
ELSE IF (S_T <= 0.0) THEN
      G1 = hv_T
      G2 = (hu_T * hv_T) / h_T
      G3 = (hv_T**2 / h_T) + (0.5 * g_gravity * h_T**2)
ELSE
     G1 = (S_T * hv_B - S_B * hv_T + S_B * S_T * (h_T - h_B)) / (S_T - S_B)

     G2 = (S_T * ((hu_B * hv_B) / h_B) - &
          S_B * ((hu_T * hv_T) / h_T) + &
          S_B * S_T * (hu_T - hu_B)) / (S_T - S_B)

    G3 = (S_T * ((hv_B**2 / h_B) + (0.5 * g_gravity * h_B**2)) - &
         S_B * ((hv_T**2 / h_T) + (0.5 * g_gravity * h_T**2)) + &
         S_B * S_T * (hv_T - hv_B)) / (S_T - S_B)
END IF

      Gy_flux(x, y, 1) = G1
      Gy_flux(x, y, 2) = G2
      Gy_flux(x, y, 3) = G3 

!============================================
!INTERFACE (WET-DRY)  CALCULATE FLUXES
!USING HLL SOLVER
!============================================
 !If the bottom cell is wet and the top cell is dry, then water flows 
 !from bottom to top (infiltration)
 ELSEIF(ISO_mask(x, y) == ISO_WET .AND. ISO_mask(x, y + 1) == ISO_DRY) THEN
  !Calculating the bottom and top states at the cell interface
      h_B = h_fd_old(x, y)
      hu_B = hu_mtn_old(x, y)
      hv_B = hv_mtn_old(x, y)

      h_T = h_fd_old(x, y + 1)
      hu_T = 0.0
      hv_T = 0.0
!Calculating the velocities---------------------
      u_B = hu_B / max(h_B, epsilon)
      v_B = hv_B / max(h_B, epsilon)
      u_T = hu_T / max(h_T, epsilon)
      v_T = hv_T / max(h_T, epsilon)

!------------wave speeds----------------
      c_B = sqrt(g_gravity * h_B)
      c_T = sqrt(g_gravity * h_T)

       S_B = v_B - c_B
       S_T = v_B + 2.0*c_B

!--------------fluxes-----------------
  IF (S_B >= 0.0) THEN
      G1 = hv_B
      G2 = (hu_B * hv_B) / h_B
      G3 = (hv_B**2 / h_B) + (0.5 * g_gravity * h_B**2)
ELSE IF (S_T <= 0.0) THEN
      G1 = hv_T
      G2 = (hu_T * hv_T) / h_T
      G3 = (hv_T**2 / h_T) + (0.5 * g_gravity * h_T**2)
ELSE
     G1 = (S_T * hv_B - S_B * hv_T + S_B * S_T * (h_T - h_B)) / (S_T - S_B)

     G2 = (S_T * ((hu_B * hv_B) / h_B) - &
          S_B * ((hu_T * hv_T) / h_T) + &
          S_B * S_T * (hu_T - hu_B)) / (S_T - S_B)

    G3 = (S_T * ((hv_B**2 / h_B) + (0.5 * g_gravity * h_B**2)) - &
         S_B * ((hv_T**2 / h_T) + (0.5 * g_gravity * h_T**2)) + &
         S_B * S_T * (hv_T - hv_B)) / (S_T - S_B)
END IF

      Gy_flux(x, y, 1) = G1
      Gy_flux(x, y, 2) = G2
      Gy_flux(x, y, 3) = G3


ELSEIF (ISO_mask(x, y) == ISO_DRY .AND. ISO_mask(x, y + 1) == ISO_WET) THEN

 !Calculating the south and north states at the cell interface
      h_B = h_fd_old(x, y)
      hu_B = 0.0
      hv_B = 0.0


      h_T = h_fd_old(x, y + 1)
      hu_T = hu_mtn_old(x, y + 1)
      hv_T = hv_mtn_old(x, y + 1)

!Calculating the velocities---------------------
      u_B = hu_B / max(h_B, epsilon)
      v_B = hv_B / max(h_B, epsilon)
      u_T = hu_T / max(h_T, epsilon)
      v_T = hv_T / max(h_T, epsilon)

!------------wave speeds----------------
      c_B = sqrt(g_gravity * h_B)
      c_T = sqrt(g_gravity * h_T)

       S_B = v_T - 2.0*c_T
       S_T = v_T + c_T


!--------------fluxes-----------------
  IF (S_B >= 0.0) THEN
      G1 = hv_B
      G2 = (hu_B * hv_B) / h_B
      G3 = (hv_B**2 / h_B) + (0.5 * g_gravity * h_B**2)
ELSE IF (S_T <= 0.0) THEN
      G1 = hv_T
      G2 = (hu_T * hv_T) / h_T
      G3 = (hv_T**2 / h_T) + (0.5 * g_gravity * h_T**2)
ELSE
     G1 = (S_T * hv_B - S_B * hv_T + S_B * S_T * (h_T - h_B)) / (S_T - S_B)

     G2 = (S_T * ((hu_B * hv_B) / h_B) - &
          S_B * ((hu_T * hv_T) / h_T) + &
          S_B * S_T * (hu_T - hu_B)) / (S_T - S_B)

    G3 = (S_T * ((hv_B**2 / h_B) + (0.5 * g_gravity * h_B**2)) - &
         S_B * ((hv_T**2 / h_T) + (0.5 * g_gravity * h_T**2)) + &
         S_B * S_T * (hv_T - hv_B)) / (S_T - S_B)
END IF

      Gy_flux(x, y, 1) = G1
      Gy_flux(x, y, 2) = G2
      Gy_flux(x, y, 3) = G3

END IF   

ELSEIF (activation_status(x, y) == "on" &
       .AND. activation_status(x, y + 1) == "neu") THEN
  IF(ISO_mask(x, y) == ISO_WET) THEN
        h_B = h_fd_old(x, y)
        hu_B = hu_mtn_old(x, y)
        hv_B = hv_mtn_old(x, y)

        h_T = h_fd_old(x, y)
        hu_T = hu_mtn_old(x, y)
        !The BC is free outflow. If you want complete no flow, 
        !change the sign to negative (- hu_mtn_old(x, y))
        hv_T = hv_mtn_old(x, y)  
                                  
  !Calculating the velocities---------------------
      u_B = hu_B / max(h_B, epsilon)
      v_B = hv_B / max(h_B, epsilon)
      u_T = hu_T / max(h_T, epsilon)
      v_T = hv_T / max(h_T, epsilon)

!------------wave speeds----------------
      c_B = sqrt(g_gravity * h_B)
      c_T = sqrt(g_gravity * h_T)
      S_B = min(v_B - c_B, v_T - c_T)
      S_T = max(v_B + c_B, v_T + c_T)

!--------------fluxes-----------------
  IF (S_B >= 0.0) THEN
      G1 = hv_B
      G2 = (hu_B * hv_B) / h_B
      G3 = (hv_B**2 / h_B) + (0.5 * g_gravity * h_B**2)
ELSE IF (S_T <= 0.0) THEN
      G1 = hv_T
      G2 = (hu_T * hv_T) / h_T
      G3 = (hv_T**2 / h_T) + (0.5 * g_gravity * h_T**2)
ELSE
     G1 = (S_T * hv_B - S_B * hv_T + S_B * S_T * (h_T - h_B)) / (S_T - S_B)

     G2 = (S_T * ((hu_B * hv_B) / h_B) - &
          S_B * ((hu_T * hv_T) / h_T) + &
          S_B * S_T * (hu_T - hu_B)) / (S_T - S_B)

    G3 = (S_T * ((hv_B**2 / h_B) + (0.5 * g_gravity * h_B**2)) - &
         S_B * ((hv_T**2 / h_T) + (0.5 * g_gravity * h_T**2)) + &
         S_B * S_T * (hv_T - hv_B)) / (S_T - S_B)
END IF

      Gy_flux(x, y, 1) = G1
      Gy_flux(x, y, 2) = G2
      Gy_flux(x, y, 3) = G3
END IF 

ELSEIF (activation_status(x, y) == "on" &
       .AND. activation_status(x, y + 1) == "diri" &
       .OR. activation_status(x, y + 1) == "out" ) THEN
  IF(ISO_mask(x, y) == ISO_WET) THEN
        h_B = h_fd_old(x, y)
        hu_B = hu_mtn_old(x, y)
        hv_B = hv_mtn_old(x, y)

        h_T =  h_fd_old(x, y)
        hu_T = hu_mtn_old(x, y)
        hv_T = hv_mtn_old(x, y)

!Calculating the velocities---------------------
u_B = hu_B / max(h_B, epsilon)
      v_B = hv_B / max(h_B, epsilon)
      u_T = hu_T / max(h_T, epsilon)
      v_T = hv_T / max(h_T, epsilon)

!------------wave speeds----------------
      c_B = sqrt(g_gravity * h_B)
      c_T = sqrt(g_gravity * h_T)
      S_B = min(v_B - c_B, v_T - c_T)
      S_T = max(v_B + c_B, v_T + c_T)

!--------------fluxes-----------------
  IF (S_B >= 0.0) THEN
      G1 = hv_B
      G2 = (hu_B * hv_B) / h_B
      G3 = (hv_B**2 / h_B) + (0.5 * g_gravity * h_B**2)
ELSE IF (S_T <= 0.0) THEN
      G1 = hv_T
      G2 = (hu_T * hv_T) / h_T
      G3 = (hv_T**2 / h_T) + (0.5 * g_gravity * h_T**2)
ELSE
     G1 = (S_T * hv_B - S_B * hv_T + S_B * S_T * (h_T - h_B)) / (S_T - S_B)

     G2 = (S_T * ((hu_B * hv_B) / h_B) - &
          S_B * ((hu_T * hv_T) / h_T) + &
          S_B * S_T * (hu_T - hu_B)) / (S_T - S_B)

    G3 = (S_T * ((hv_B**2 / h_B) + (0.5 * g_gravity * h_B**2)) - &
         S_B * ((hv_T**2 / h_T) + (0.5 * g_gravity * h_T**2)) + &
         S_B * S_T * (hv_T - hv_B)) / (S_T - S_B)
END IF

      Gy_flux(x, y, 1) = G1
      Gy_flux(x, y, 2) = G2
      Gy_flux(x, y, 3) = G3
END IF 

      END IF 
  END DO 
END DO

END SUBROUTINE HLL_flux_y


!-----------------------------------------------------------------------------------------
! Section:   Subroutines for overland flow flux calculations using dynamic wave model
!in x-direction
!-----------------------------------------------------------------------------------------

SUBROUTINE update_overland_flow(x_extent, y_extent, ovf_timestep, spatial_step, h_fd_old, hu_mtn_old, hv_mtn_old, &
                               ponding_water, q_excess_flux, flooded_cells, active_cells, ovf_daily_steps, &
                               Fx_flux, Gy_flux, h_fd_new, hu_mtn_new, hv_mtn_new, bed_slope_x, velocity, CFL_number, h_max, &
                               bed_slope_y, base_altitude, depth_thickness, surf_roughness, Cd_drag, u_vel, v_vel, &
                               total_abstraction, infiltration_rate, vertical_k, rainfall_intensity, percent_flooded, water_table, &
                               mod_dry_cells, dry_cells, percent_mod_dry, percent_dry, active_non_peat_cells, &
                               growth_support_cells, percent_support_zone, ISO_mask, ISO_WET, activation_status)
                               
!Declarations

 IMPLICIT NONE 
  !Subroutine arguments   

    !Scalar arguments with INTENT(IN)
    INTEGER, INTENT(IN) :: x_extent, y_extent, &
                           ovf_daily_steps
         
    !Array arguments with INTENT(IN) 
   ! INTEGER, DIMENSION(:,:), INTENT(IN) :: 
    REAL(KIND=q), DIMENSION(:,:), INTENT(INOUT) :: h_fd_old, &
                                                   hu_mtn_old, &
                                                   hv_mtn_old, &
                                                   h_fd_new, &
                                                   hu_mtn_new, &
                                                   hv_mtn_new, &
                                                   q_excess_flux
                                                   
    REAL(KIND=q), DIMENSION(:,:), INTENT(IN) :: ponding_water, &
                                                water_table
    
    REAL(KIND=q), INTENT(IN) :: spatial_step, & 
                                ovf_timestep, &
                                surf_roughness, &
                                rainfall_intensity, &
                                vertical_k
                                
                                
                               
    REAL(KIND=q), INTENT(INOUT) :: Cd_drag, &
                                   velocity, &
                                   infiltration_rate, &
                                   CFL_number, &
                                   h_max, &
                                   total_abstraction, &
                                   flooded_cells, &
                                   active_cells, &
                                   percent_flooded, &
                                   growth_support_cells, &
                                   percent_support_zone, &
                                   percent_mod_dry, &
                                   percent_dry, &
                                   mod_dry_cells, &
                                   dry_cells, &
                                   active_non_peat_cells
                                   

     INTEGER, DIMENSION(:,:), INTENT(IN) :: ISO_mask
     INTEGER :: ISO_WET

    REAL(KIND=q), PARAMETER :: epsilon = 1.0E-6, &
                               epsilon_2 = 1.0E-6

    REAL(KIND=q), PARAMETER :: g_gravity = 980.066

    REAL(KIND=q), DIMENSION(:,:), INTENT(IN) :: depth_thickness, &
                                                base_altitude
                                
    REAL(KIND=q), DIMENSION(:,:), INTENT(INOUT) :: bed_slope_x, &
                                                   bed_slope_y, &
                                                   u_vel, v_vel
                                                   

    CHARACTER(8), DIMENSION(:,:), INTENT(IN) :: activation_status
                                            
  
    !Array arguments with INTENT(INOUT) 
    REAL(KIND=q), DIMENSION(:,:,:), INTENT(INOUT) :: Fx_flux, Gy_flux

    !Local scalars 
    INTEGER :: x, y

!-- End of subroutine header  -----------------------------------------------

  !If soil is saturated, infiltration rate is set to the vertical hydraulic conductivity. 
   !In this case overland flow is generated when the soil is saturated.
  infiltration_rate = vertical_k 

  h_max = 0.0
  flooded_cells = 0.0
  active_cells = 0.0
  growth_support_cells = 0.0
  percent_support_zone = 0.0
  mod_dry_cells = 0.0
  dry_cells = 0.0
  percent_mod_dry = 0.0
  percent_dry = 0.0


  DO x = 2, (x_extent - 1)
    DO y = 2, (y_extent - 1)
      IF (activation_status(x, y) == "on") THEN
      

       active_cells = active_cells + 1

        IF(ponding_water(x, y) > 0.0) THEN
          h_fd_old(x, y) = h_fd_old(x, y) + q_excess_flux(x, y)
          !Set the excess water and flux to zero after adding to the water depth
          !so that it does not accumulate over time steps
          q_excess_flux(x, y) = 0.0
        END IF
       
          !---------local velocity values-----------------
          u_vel(x, y) = hu_mtn_old(x, y) / max(h_fd_old(x, y), 1.0E-6)
          v_vel(x, y) = hv_mtn_old(x, y) / max(h_fd_old(x, y), 1.0E-6)
          velocity = sqrt(u_vel(x, y)**2 + v_vel(x, y)**2)
          !---------local bed slope values-----------------
          bed_slope_x(x, y) = ((base_altitude(x + 1, y) + depth_thickness(x + 1, y)) - &
                              (base_altitude(x - 1, y) + depth_thickness(x - 1, y))) / (2.0*spatial_step)
                              
          bed_slope_y(x, y) = ((base_altitude(x, y + 1) + depth_thickness(x, y + 1)) - &
                              (base_altitude(x, y - 1) + depth_thickness(x, y - 1))) / (2.0*spatial_step)

        !-----------------drag coefficient calculation------------------------------------
          Cd_drag = ((g_gravity * surf_roughness**2) / (h_fd_old(x, y))**(1.0/3.0))
        
          !-----------------infiltration capacity calculation-----------------
          IF(h_fd_old(x, y) <= epsilon_2) THEN
            total_abstraction = 0.0
          ELSE
            !total_abstraction = (infiltration_rate + evaporation_rate)
            total_abstraction = (infiltration_rate)
          END IF
        
         h_max = max(h_max, h_fd_old(x, y))

         CFL_number = (spatial_step / ((velocity + sqrt(g_gravity * h_max))))

        !Update the water depth and momentum using the fluxes from the HLL solver
        h_fd_new(x, y) =  (h_fd_old(x, y) &
                          -(ovf_timestep / spatial_step) &
                          *(Fx_flux(x, y, 1) - Fx_flux(x - 1, y, 1)) &
                          -(ovf_timestep/spatial_step) &
                          *(Gy_flux(x, y, 1) - Gy_flux(x, y - 1, 1))) 

         h_fd_new(x, y) =   max(0.0001,  (h_fd_new(x, y) &
                            + (rainfall_intensity - total_abstraction) &
                            *ovf_timestep * ovf_daily_steps))
            
 

        hu_mtn_new(x, y) = (hu_mtn_old(x, y) & 
                            -(ovf_timestep / spatial_step) &
                            *(Fx_flux(x, y, 2) - Fx_flux(x - 1, y, 2)) &
                            -(ovf_timestep/spatial_step) &
                            *(Gy_flux(x, y, 2) - Gy_flux(x, y - 1, 2)) &
                            - ovf_timestep*(g_gravity * h_fd_old(x, y) &
                            *bed_slope_x(x, y))) &
                            /(1 + ovf_timestep*((g_gravity*(surf_roughness**2) &
                            *velocity)/((h_fd_old(x, y))**(4.0/3.0))))

          hv_mtn_new(x, y) = (hv_mtn_old(x, y) &
                            -(ovf_timestep / spatial_step) &
                            *(Fx_flux(x, y, 3) - Fx_flux(x - 1, y, 3)) &
                            -(ovf_timestep/spatial_step)  &
                            *(Gy_flux(x, y, 3) - Gy_flux(x, y - 1, 3))  &
                            - ovf_timestep*(g_gravity*h_fd_old(x, y) &
                            *bed_slope_y(x, y))) &
                            /(1 + ovf_timestep*((g_gravity*(surf_roughness**2) &
                            *velocity)/((h_fd_old(x, y))**(4.0/3.0))))
        
      
       
        !COMPUTING THE PERCENTAGE OF FLOODED CELLS
        IF((ISO_mask(x, y) == ISO_WET) &
        .OR. (depth_thickness(x, y) - water_table(x, y) < 0.0)) THEN
          flooded_cells = flooded_cells + 1
        END IF 
        !COMPUTING THE PERCENTAGE OF SPHAGNUM GROWTH SUPPORT CELLS
        IF((depth_thickness(x, y) - water_table(x, y)) > 0.0 .AND. &
          (depth_thickness(x, y) - water_table(x, y)) <= 20.0) THEN
          growth_support_cells = growth_support_cells + 1
          END IF 
        !COMPUTING THE PERCENTAGE OF MODERATELY DRY CELLS
        IF((depth_thickness(x, y) - water_table(x, y)) > 20.0 .AND. &
          (depth_thickness(x, y) - water_table(x, y)) < 40.0) THEN
          mod_dry_cells = mod_dry_cells + 1
          END IF 
        !COMPUTING THE PERCENTAGE OF DRY CELLS
        IF((depth_thickness(x, y) - water_table(x, y)) > 40.0) THEN
          dry_cells = dry_cells + 1
          END IF 
        END IF


    END DO
  END DO
 
  !COMPUTING THE PERCENTAGE OF FLOODED CELLS SPHAGNUM GROWTH
  percent_flooded = (REAL(flooded_cells)/REAL(active_cells - active_non_peat_cells))*100.0
 
  !COMPUTING THE PERCENTAGE OF SPHAGNUM GROWTH SUPPORT CELLS
  IF(active_cells > 0.0) THEN 
    percent_support_zone = (REAL(growth_support_cells)/REAL(active_cells - active_non_peat_cells))*100.0
  END IF 

  !COMPUTING THE PERCENTAGE OF MODERATELY DRY CELLS
  IF(active_cells > 0.0) THEN 
    percent_mod_dry = (REAL(mod_dry_cells)/REAL(active_cells - active_non_peat_cells))*100.0
  END IF

  !COMPUTING THE PERCENTAGE OF DRY CELLS
  IF(active_cells > 0.0) THEN 
    percent_dry = (REAL(dry_cells)/REAL(active_cells - active_non_peat_cells))*100.0
  END IF


END SUBROUTINE update_overland_flow


SUBROUTINE wet_dry_transition(x_extent, y_extent, spatial_step, ISO_mask, ISO_DRY, ISO_WET, ovf_timestep, &
                              depth_thickness, base_altitude, h_fd_new, water_table, effective_porosity, & 
                              flux_exchange_xLR, flux_exchange_xRL, flux_exchange_yBT, flux_exchange_yTB, &
                              ovf_daily_steps, vertical_k, activation_status)

!Declarations

 IMPLICIT NONE 
  !Subroutine arguments   

    !Scalar arguments with INTENT(IN)
    INTEGER, INTENT(IN) :: x_extent, y_extent, &
                           ovf_daily_steps
         
    !Array arguments with INTENT(IN)                                                                                          
    REAL(KIND=q), INTENT(IN) :: ovf_timestep, &
                                spatial_step, &
                                vertical_k, &
                                effective_porosity
                               
                                                                                                                             
    CHARACTER(8), DIMENSION(:,:), INTENT(IN) :: activation_status
    INTEGER, DIMENSION(:,:), INTENT(IN) :: ISO_mask
    INTEGER :: ISO_DRY, ISO_WET
   

      !Array arguments with INTENT(INOUT) 
    REAL(KIND=q), DIMENSION(:,:), INTENT(IN) :: h_fd_new, &
                                                water_table, &
                                                depth_thickness, &
                                                base_altitude

    REAL(KIND=q), DIMENSION(:,:), INTENT(INOUT) :: flux_exchange_xLR, &
                                                   flux_exchange_xRL, &
                                                   flux_exchange_yBT, &
                                                   flux_exchange_yTB
    
    !Local scalars 
    INTEGER :: x, y

 DO x = 1, x_extent
      DO y = 1, y_extent
          IF (activation_status(x, y) == "on") THEN
            IF (ISO_mask(x, y) == ISO_WET .AND. ISO_mask(x + 1, y) == ISO_DRY) THEN
              flux_exchange_xLR(x, y) = 0.25*(vertical_k*ovf_timestep/effective_porosity)*ovf_daily_steps & 
                                        *((h_fd_new(x, y) + depth_thickness(x, y) + base_altitude(x, y) &
                                        - (base_altitude(x + 1, y) + water_table(x + 1, y)))/spatial_step) 

            ELSEIF(ISO_mask(x, y) == ISO_DRY .AND. ISO_mask(x + 1, y) == ISO_WET) THEN
              flux_exchange_xRL(x, y) = 0.25*(vertical_k*ovf_timestep/effective_porosity)*ovf_daily_steps & 
                                        *((h_fd_new(x + 1, y) + depth_thickness(x + 1, y) + base_altitude(x + 1, y) &
                                        - (base_altitude(x, y) + water_table(x, y)))/spatial_step)
            END IF
          END IF 
      END DO 
END DO 


  DO y = 1, y_extent
      DO x = 1, x_extent
          IF (activation_status(x, y) == "on") THEN
            IF (ISO_mask(x, y) == ISO_WET .AND. ISO_mask(x, y + 1) == ISO_DRY) THEN
              flux_exchange_yBT(x, y) = 0.25*(vertical_k*ovf_timestep/effective_porosity)*ovf_daily_steps & 
                                        *((h_fd_new(x, y) + depth_thickness(x, y) + base_altitude(x, y) &
                                        - (base_altitude(x, y + 1) + water_table(x, y + 1)))/spatial_step)

            ELSEIF(ISO_mask(x, y) == ISO_DRY .AND. ISO_mask(x, y + 1) == ISO_WET) THEN
              flux_exchange_yTB(x, y) = 0.25*(vertical_k*ovf_timestep/effective_porosity)*ovf_daily_steps & 
                                        *((h_fd_new(x, y + 1) + depth_thickness(x, y + 1) + base_altitude(x, y + 1) &
                                        - (base_altitude(x, y) + water_table(x, y)))/spatial_step)
            END IF
          END IF 
      END DO
    END DO

END SUBROUTINE wet_dry_transition
!END OF SURFACE FLOW SUBROUTINES

!-------------------------------------------------------------------------------
! Section 4.0   Depth-averaged hydraulic conductivity calculations
!-------------------------------------------------------------------------------

  SUBROUTINE wat_k_mean(x_extent, y_extent, no_layers, water_table, wk_mean, &
                        layer_attributes, transmissivity, activation_status)
                        
    !This subroutine calculates the depth-averaged K below the water table for 
    !each column
    
    !Declarations

    IMPLICIT NONE 

    !Subroutine arguments   

    !Scalar arguments with INTENT(IN)
    INTEGER, INTENT(IN) :: x_extent, y_extent 
         
    !Array arguments with INTENT(IN) 
    INTEGER, DIMENSION(:,:), INTENT(IN) :: no_layers
    REAL(KIND=q), DIMENSION(:,:), INTENT(IN) :: water_table
    REAL(KIND=q), DIMENSION(:,:,:,:), INTENT(IN) :: layer_attributes, &
                                                    transmissivity
    CHARACTER(8), DIMENSION(:,:), INTENT(IN) :: activation_status
  
    !Array arguments with INTENT(INOUT) 
    REAL(KIND=q), DIMENSION(:,:), INTENT(INOUT) :: wk_mean

    !Local scalars 
    INTEGER :: x, y, z

    !-- End of subroutine header  -----------------------------------------------

    !Calculations
    
    DO x = 1, x_extent
      DO y = 1, y_extent
        !Calculations only needed for active columns and Dirichlet boundary
        !columns
        IF (activation_status(x, y) == "on" &
           .OR. activation_status(x, y) == "diri") THEN
          !If water table at/above the peatland surface - mean K is that of
          !peat profile below ponding layer
          IF (water_table(x, y) &
              >= transmissivity(x, y, no_layers(x, y) - 1, 1)) THEN 
            wk_mean(x, y) = transmissivity(x, y, no_layers(x, y) - 1, 2) &
                          / transmissivity(x, y, no_layers(x, y) - 1, 1)
          !If water table below the top of the first layer
          ELSE IF (water_table(x, y) < transmissivity(x, y, 1, 1)) THEN 
            wk_mean(x, y) = layer_attributes(x, y, 1, 2)
          !Water table equal to or above top of first layer and below top 
          !of mire surface
          ELSE  
            DO z = 1, (no_layers(x, y) - 2)
              !If water table equal to height of layer z
              IF (water_table(x, y) == transmissivity(x, y, z, 1)) THEN 
                wk_mean(x, y) = transmissivity(x, y, z, 2) &
                              / transmissivity(x, y ,z ,1)
              !If water table above top of layer z
              ELSE IF (water_table(x, y) > transmissivity(x, y, z , 1)) THEN 
                !If water table below top of layer z + 1
                IF (water_table(x, y) < transmissivity(x, y, z + 1, 1)) THEN 
                  wk_mean(x, y) = (transmissivity(x, y, z, 2) &
                                + (layer_attributes(x, y, z + 1, 2) &
                                * (water_table(x, y) &
                                - transmissivity(x, y, z, 1)))) &
                                / water_table(x, y)                      
                END IF
              END IF
            END DO
          END IF
        END IF
      END DO
    END DO        

  END SUBROUTINE wat_k_mean


!-------------------------------------------------------------------------------
!Calculating flux contributing by the active cell faces toward 
!the discharge cell in x-direction
!ADDED BY:  OPOKU-AGYEMANG E. 
!-------------------------------------------------------------------------------
  SUBROUTINE face_flux(x_extent, y_extent, spatial_step, water_table, discharge, & 
                      cell_discharge, number_discharge_cell, &
                      cell_neighbour_number, activation_status, jx_flux, jy_flux) 
    
    !Declarations

    IMPLICIT NONE   
                        
    !Subroutine arguments
    
    !Scalar arguments with INTENT(IN)
    INTEGER, INTENT(IN) :: x_extent, y_extent 

    REAL(KIND=q), INTENT(IN) :: spatial_step, & 
                                discharge
                          
                                
                              
    REAL(KIND=q), INTENT(INOUT) ::  cell_discharge
                        
    REAL(KIND=q), INTENT(IN) :: number_discharge_cell

                             
    !Array arguments with INTENT(IN) 
    REAL(KIND=q), INTENT(IN) :: cell_neighbour_number
    REAL(KIND=q), DIMENSION(:,:), INTENT(IN) :: water_table
                                                
    CHARACTER(8), DIMENSION(:,:), INTENT(IN) :: activation_status
    
    REAL(KIND=q), DIMENSION(:,:), INTENT(INOUT) :: jx_flux,  jy_flux
   
	
    !Local scalars
    INTEGER :: x, y   
                        					
    !-- End of subroutine header -----------------------------------------------
	
	!Flux from neighbouring active cell towards the discharge cell

    cell_discharge = (1000.0*discharge)/(REAL(number_discharge_cell)) 
    !Computing the discharge per cell withing the catcment area
   
     DO x = 1, (x_extent - 1) 
      DO y = 1, (y_extent - 1)
        IF (activation_status(x, y) == "on" &
           .AND. activation_status(x + 1, y) == "out") THEN                 
          jx_flux(x, y) = (cell_discharge/cell_neighbour_number) &
                          /(water_table(x, y)*spatial_step)
          END IF
        !IF STATEMENT
        IF (x>=2) THEN
           IF (activation_status(x, y) == "on" &
           .AND. activation_status(x - 1, y) == "out") THEN
           jx_flux(x - 1, y) = (-1.0)*(cell_discharge/cell_neighbour_number) &
                               /(water_table(x, y)*spatial_step)
          END IF
        END IF
      IF (activation_status(x, y) == "on" &
           .AND. activation_status(x, y + 1) == "out") THEN                      
           jy_flux(x, y) = (cell_discharge/cell_neighbour_number) &
                         /(water_table(x, y)*spatial_step)                                   
        END IF
       ! IF STATEMENT
        IF (y>=2) THEN
        IF (activation_status(x, y) == "on" & 
                 .AND. activation_status(x, y - 1) == "out") THEN
          jy_flux(x, y - 1) = (-1.0)*(cell_discharge/cell_neighbour_number) &
                                      /(water_table(x, y)*spatial_step)                       
          END IF
      END IF
      END DO
     END DO
 END SUBROUTINE face_flux

!-------------------------------------------------------------------------------
! Section 5.0   2-dimensional flux calculations
!-------------------------------------------------------------------------------
                      
  SUBROUTINE move_water(x_extent, y_extent, timestep, spatial_step, rainfall, xl_head_bc, xr_head_bc, &
                        yl_head_bc, yr_head_bc, base_altitude, water_change, water_table, wk_mean, jxc_flux, &
                        constant_head, flux_exchange_xLR, flux_exchange_xRL, jx_flux, jy_flux, jyc_flux, &
                        flux_exchange_yTB, flux_exchange_yBT, ISO_mask, ISO_WET, ISO_DRY, activation_status)                    
  
    !This subroutine calculates the net movement of water (expressed as a depth) 
    !between columns. It is assumed that a harmonic mean operates between the
    !mean (depth-averaged) K of each column. The output is a change in depth
    !(positive or negative) of water (volume per unit area)to be added to the
    !previous water-table elevation.
    
    !Declarations

    IMPLICIT NONE   
                        
    !Subroutine arguments
     !Scalar arguments with INTENT(IN)
	 
    INTEGER, INTENT(IN) :: x_extent, y_extent, &
                          xl_head_bc, xr_head_bc, &
                          yl_head_bc, yr_head_bc

    REAL(KIND=q), INTENT(IN) :: spatial_step, & 
                                timestep, &
                                rainfall, &
                                constant_head
                                
                               
   ! REAL(KIND=q), INTENT(INOUT) :: discharge
    !Array arguments with INTENT(IN) 
    REAL(KIND=q), DIMENSION(:,:), INTENT(IN) :: base_altitude, &
                                                water_table, &
                                                wk_mean
                                               
                                                                                               										
   REAL(KIND=q), DIMENSION(:,:), INTENT(IN) ::  flux_exchange_xLR, &
                                                flux_exchange_xRL, &
                                                flux_exchange_yTB, &
                                                flux_exchange_yBT


  INTEGER, DIMENSION(:,:), INTENT(IN) :: ISO_mask
  INTEGER :: ISO_WET, ISO_DRY


  ! REAL(KIND=q), INTENT(IN) :: cell_neighbour_number, &
  !                             number_discharge_cell

  CHARACTER(8), DIMENSION(:,:), INTENT(IN) :: activation_status

    !Array arguments with INTENT(INOUT)                                               
    REAL(KIND=q), DIMENSION(:,:), INTENT(INOUT) :: water_change


   REAL(KIND=q), DIMENSION(:,:), INTENT(INOUT) :: jx_flux,  jy_flux, &
                                                  jxc_flux, jyc_flux

    !Local scalars
    INTEGER :: x, y   

    !Local arrays 
    REAL(KIND=q), DIMENSION(x_extent, y_extent) :: x_flux, y_flux
	                        
    !-- End of subroutine header -----------------------------------------------

    !Calculations
    
    !Volume 'flux' (in x direction) between columns using Dupuit-Forchheimer
    !approximation
    !16.09.2013 Changed way in which flow to and from Diri cells works
    DO x = 2, (x_extent - 1)
      DO y = 2, (y_extent - 1)
        !Different rules apply to cells with different statuses
        !Case 1

        
        !discharge = discharge/number_discharge_cell

        IF(ISO_mask(x, y) == ISO_DRY) THEN

        IF (activation_status(x, y) == "neu" &
        !IF (activation_status(x, y) == "neu" &
           .AND. activation_status(x + 1, y) == "on") THEN 
          x_flux(x, y) = 0.0
        !Case 2
        ELSE IF (activation_status(x, y) == "diri" &
                 .AND. activation_status(x + 1, y) == "on") THEN
          IF (xl_head_bc == 1) THEN
          x_flux(x, y) = wk_mean(x + 1, y) &
                       * ((water_table(x, y) + water_table(x + 1, y)) / 2.0) &
                       * (base_altitude(x, y) + water_table(x, y) &
                       - base_altitude(x + 1, y)  - water_table(x + 1, y)) &
                       * 2.0 * timestep

          ELSE IF(xl_head_bc == 2) THEN
            x_flux(x, y) = wk_mean(x + 1, y) &
                       * ((water_table(x, y) + water_table(x + 1, y)) / 2.0) &
                       * (constant_head + water_table(x, y) &
                       - base_altitude(x + 1, y)  - water_table(x + 1, y)) &
                       * 2.0 * timestep
          END IF
        !Case 3
        ELSE IF (activation_status(x, y) == "on" &
                 .AND. activation_status(x + 1, y) == "neu") THEN
          x_flux(x, y) = 0.0
        !Case 4
        ELSE IF (activation_status(x, y) == "on" &
                 .AND. activation_status(x + 1, y) == "diri") THEN
            IF (xr_head_bc == 1) THEN
          x_flux(x, y) = wk_mean(x, y) &
                       * ((water_table(x, y) + water_table(x + 1, y)) / 2.0) &
                       * (base_altitude(x, y) + water_table(x, y) &
                       - base_altitude(x + 1, y)  - water_table(x + 1, y)) &
                       * 2.0 * timestep
          ELSE IF (xr_head_bc == 2) THEN
            x_flux(x, y) = wk_mean(x, y) &
                       * ((water_table(x, y) + water_table(x + 1, y)) / 2.0) &
                       * (base_altitude(x, y) + water_table(x, y) &
                       - constant_head  - water_table(x + 1, y)) &
                       * 2.0 * timestep
          END IF
        !Case 5
        ELSE IF (activation_status(x, y) == "on" &
                 .AND. activation_status(x + 1, y) == "on") THEN
          x_flux(x, y) = (2 * wk_mean(x, y) * wk_mean(x + 1, y)) &
                       / (wk_mean(x, y) + wk_mean(x + 1, y)) &
                       * ((water_table(x, y) + water_table(x + 1, y)) / 2.0) &
                       * (base_altitude(x, y) + water_table(x, y) &
                       - base_altitude(x + 1, y)  - water_table(x + 1, y)) &
                       * timestep

       IF(ISO_mask(x, y) == ISO_DRY) THEN
           IF (activation_status(x, y) == "on" &
             .AND. activation_status(x + 1, y) == "on") THEN
          jxc_flux(x, y) =  wk_mean(x, y)*(base_altitude(x, y) &
                           + water_table(x, y) &
                           - base_altitude(x + 1, y) &
                           - water_table(x + 1, y))/spatial_step   
                                         
           jxc_flux(x, y) = abs(jxc_flux(x, y))
      END IF
    END IF 
END IF              
		
	!Discharge cells in x-direction
    IF (activation_status(x, y) == "on" &
                 .AND. activation_status(x + 1, y) == "out") THEN
        x_flux(x, y)  =(jx_flux(x, y)*water_table(x, y)*spatial_step*timestep )
              
     END IF

      IF(x>=2) THEN !New line added
      IF (activation_status(x, y) == "on" &
      .AND. activation_status(x - 1, y) == "out") THEN

      x_flux(x - 1, y) = (jx_flux(x - 1, y)*water_table(x, y)*spatial_step*timestep)
 
        END IF
      END IF
    END IF

    END DO
  END DO

    !Volume 'flux' (in y direction) between 
    !columns using Dupuit-Forchheimer
    !approximation
    DO y = 2, (y_extent - 1)
      DO x = 2, (x_extent - 1)

        IF(ISO_mask(x, y) == ISO_DRY) THEN 
        !Different rules apply to cells with 
        !different statuses
        IF (activation_status(x, y) == "neu" &
        !IF (activation_status(x, y) == "neu" &
           .AND. activation_status(x, y + 1) == "on") THEN 
          y_flux(x, y) = 0.0
        !Case 2
        ELSE IF (activation_status(x, y) == "diri" &
                 .AND. activation_status(x, y + 1) == "on") THEN
          IF (yl_head_bc == 1) THEN
          y_flux(x, y) = wk_mean(x, y + 1) &
                       * ((water_table(x, y) + water_table(x, y + 1)) / 2.0) &
                       * (base_altitude(x, y) + water_table(x, y) &
                       - base_altitude(x, y + 1)  - water_table(x, y + 1)) &
                       * 2.0 * timestep
          ELSE IF (yl_head_bc == 2) THEN
            y_flux(x, y) = wk_mean(x, y + 1) &
                       * ((water_table(x, y) + water_table(x, y + 1)) / 2.0) &
                       * (constant_head + water_table(x, y) &
                       - base_altitude(x, y + 1)  - water_table(x, y + 1)) &
                       * 2.0 * timestep
          END IF

        !Case 3
        ELSE IF (activation_status(x, y) == "on" &
                 .AND. activation_status(x, y + 1) == "neu") THEN
          y_flux(x, y) = 0.0
        !Case 4
        ELSE IF (activation_status(x, y) == "on" &
                 .AND. activation_status(x, y + 1) == "diri") THEN
          IF (yr_head_bc == 1) THEN
          y_flux(x, y) = wk_mean(x, y) &
                       * ((water_table(x, y) + water_table(x, y + 1)) / 2.0) &
                       * (base_altitude(x, y) + water_table(x, y) &
                       - base_altitude(x, y + 1)  - water_table(x, y + 1)) &
                       * 2.0 * timestep
          ELSE IF (yr_head_bc == 2) THEN
           y_flux(x, y) = wk_mean(x, y) &
                       * ((water_table(x, y) + water_table(x, y + 1)) / 2.0) &
                       * (base_altitude(x, y) + water_table(x, y) &
                       - constant_head - water_table(x, y + 1)) &
                       * 2.0 * timestep
          END IF
        !Case 5
        ELSE IF (activation_status(x, y) == "on" &
                 .AND. activation_status(x, y + 1) == "on") THEN
          y_flux(x, y) = (2 * wk_mean(x, y) * wk_mean(x, y + 1)) &
                       / (wk_mean(x, y) + wk_mean(x, y + 1)) &
                       * ((water_table(x, y) + water_table(x, y + 1)) / 2.0) &
                       * (base_altitude(x, y) + water_table(x, y) &
                       - base_altitude(x, y + 1)  - water_table(x, y + 1)) &
                       * timestep

         !Computing the velocity of water movement between columns 
       !in the y-direction (cm/s) for use in the CFL condition
       IF(ISO_mask(x, y) == ISO_DRY) THEN 
          IF (activation_status(x, y) == "on" &
             .AND. activation_status(x, y + 1) == "on") THEN
              jyc_flux(x, y) = wk_mean(x, y)*(base_altitude(x, y) &
                              + water_table(x, y) &
                            - base_altitude(x, y + 1) &
                            - water_table(x, y + 1))/spatial_step  

              jyc_flux(x, y) = abs(jyc_flux(x, y))

        END IF
      END IF 
    END IF

	  ! !Discharge cells in y-direction   
      IF (activation_status(x, y) == "on" &
                 .AND. activation_status(x, y + 1) == "out") THEN
          y_flux(x, y) = (jy_flux(x, y)*water_table(x, y)*spatial_step*timestep)

       END IF

        IF(y>=2) THEN  
          IF (activation_status(x, y) == "on" &
                 .AND. activation_status(x, y - 1) == "out") THEN
          y_flux(x, y - 1) = (jy_flux(x, y - 1)*water_table(x, y)*spatial_step*timestep)
       END IF
      END IF

    END IF

    END DO
END DO

    !Convert volume into depth of water (in absence of soil matrix - i.e. the
    !depth of water if the drainable porosity were 1)
    !Ignore all edge cells (they have to be boundary conditions)
    DO x = 2, (x_extent - 1)
      DO y = 2, (y_extent - 1)
        IF (activation_status(x, y) == "on") THEN
           water_change(x, y) = (x_flux(x - 1, y) - x_flux(x ,y) &
                              +  y_flux(x, y - 1) - y_flux(x ,y)) &
                              / (spatial_step ** 2)

          !In Dry cell
          !IF(depth_thickness(x, y) - water_table(x, y) > 0.0) THEN 
         IF(ISO_mask(x, y) == ISO_DRY) THEN                  
          water_change(x, y) = water_change(x, y) + (rainfall * timestep) 

          !----------------------------------------------------------------
          !DRY-WET exchange fluxe
          !----------------------------------------------------------------

        
         ELSEIF(ISO_mask(x, y) == ISO_WET .AND. ISO_mask(x + 1, y) == ISO_DRY) THEN
            water_change(x + 1, y) = water_change(x + 1, y) + flux_exchange_xLR(x, y) &
                                 + (rainfall * timestep)

                                 

          ELSEIF (ISO_mask(x, y) == ISO_DRY .AND. ISO_mask(x + 1, y) == ISO_WET) THEN 
            water_change(x, y) = water_change(x, y) + flux_exchange_xRL(x, y) &
                                + (rainfall * timestep)

         

          ELSEIF (ISO_mask(x, y) == ISO_WET .AND. ISO_mask(x, y + 1) == ISO_DRY) THEN
            water_change(x, y + 1) = water_change(x, y + 1) + flux_exchange_yBT(x, y) &
                                + (rainfall * timestep)
          

          ELSEIF (ISO_mask(x, y) == ISO_DRY .AND. ISO_mask(x, y + 1) == ISO_WET) THEN 
            water_change(x, y) = water_change(x, y) + flux_exchange_yTB(x, y) &
                                + (rainfall * timestep)

        END IF 

        END IF
      END DO
    END DO

  END SUBROUTINE move_water


!-------------------------------------------------------------------------------
! Section 6.0   Water-table update
!-------------------------------------------------------------------------------

  SUBROUTINE water_table_update(x_extent, y_extent, no_layers, water_change, &
                                water_table, layer_attributes, layer_storage, &
                                activation_status) 
 
    !This subroutine updates the position of the water table based on the 
    !storage available in layers above or below the water table
    
    !Declarations

    IMPLICIT NONE  

    !Subroutine arguments
    
    !Scalar arguments with INTENT(IN)
    INTEGER, INTENT(IN) :: x_extent, y_extent 
         
    !Array arguments with INTENT(IN) 
    INTEGER, DIMENSION(:,:), INTENT(IN) :: no_layers
    REAL(KIND=q), DIMENSION(:,:,:,:), INTENT(IN) :: layer_attributes, &
                                                    layer_storage
    CHARACTER(8), DIMENSION(:,:), INTENT(IN) :: activation_status
 
    !Array arguments with INTENT(INOUT):
    REAL(KIND=q), DIMENSION(:,:), INTENT(INOUT) :: water_change, water_table
         
    !Local scalars 
    INTEGER :: x, y, z, marker
    REAL(KIND=q) :: test_depth
    
    !-- End of subroutine header -----------------------------------------------
                                 
    !Calculations
    
    !Ignore all edge cells (they have to be boundary conditions)
    DO x = 2, (x_extent - 1)
      DO y = 2, (y_extent - 1)
        IF (activation_status(x, y) == "on") THEN
          !Locate layer in which water table resides
          IF (water_table(x, y) <= layer_storage(x, y, 1, 1)) THEN
            marker = 1
          ELSE
            DO z = 1, (no_layers(x, y) - 1)
              IF (water_table(x, y) > layer_storage(x, y, z, 1)) THEN
                !If water table is in layer z + 1
                IF (water_table(x, y) <= layer_storage(x, y, z + 1, 1)) THEN
                  marker = z + 1
                  EXIT
                END IF
              END IF
            END DO
          END IF
          !Does water table rise?
          IF (water_change(x, y) > 0.0) THEN 
            !Ignore any water-table updates if water level already at top
            !of uppermost cell
            IF (water_table(x, y) < layer_storage(x, y, no_layers(x, y), 1)) &
                                                                        THEN
              z = marker
              !If water table at top of layer z 
              IF (water_table(x, y) == layer_storage(x, y, z, 1)) THEN
                !No storage available - advance to next layer
                z = z + 1
              END IF
              DO
                test_depth = layer_storage(x, y, z, 2) &
                           * (layer_storage(x, y, z, 1) - water_table(x, y)) &
                           / layer_attributes(x, y, z, 1)
                IF (water_change(x, y) <= test_depth) THEN
                  !Water table moves up within layer z
                  water_table(x, y) = water_table(x, y) + (water_change(x, y) &
                                    / layer_attributes(x, y, z, 3))
                  EXIT
                !Water table moves up to next layer or rises to the surface
                ELSE
                  !Has top of ponding layer been reached?
                  IF (z == no_layers(x, y)) THEN
                    water_table(x, y) = layer_storage(x, y, z, 1)
                    EXIT
                  ELSE
                    water_table(x, y) = layer_storage(x, y, z, 1)
                    water_change(x, y) = water_change(x, y) - test_depth
                    z = z + 1
                  END IF
                END IF              
              END DO
            END IF
          END IF
          !Does the water table fall?
          IF (water_change(x, y) < 0.0) THEN
            !Ignore any water-table updates if water table already at or 
            !below base of column
            IF (water_table(x, y) > 0.0 ) THEN
              z = marker
              DO 
                IF (z == 1) THEN
                  test_depth = layer_storage(x, y, 1, 2) * water_table(x ,y) &
                             / layer_attributes(x, y, 1, 1)
                ELSE
                  test_depth = layer_storage(x, y, z, 2) & 
                             * (water_table(x, y) &
                             - layer_storage(x, y, z - 1, 1)) &
                             / layer_attributes(x, y, z, 1)
                END IF
                IF (ABS(water_change(x, y)) <= test_depth) THEN 
                  !Water table falls within layer z or to top of layer z - 1
                  water_table(x, y) = water_table(x, y) + (water_change(x, y) &
                                    / layer_attributes(x, y, z, 3) )
                  EXIT
                ELSE !Water table falls to top of layer z - 1 (if it exists)
                     !and needs to fall further, provided a lower layer exits
                  !Has base of column been reached/exceeded?
                  IF (z == 1) THEN
                    water_table(x, y) = 0.0
                    !If this were to happen might show model instabilty, so
                    !perhaps add code to stop model run
                    EXIT
                  ELSE
                    water_table(x, y) = layer_storage(x, y, z - 1, 1)
                    water_change(x, y) = water_change(x, y) + test_depth
                    z = z - 1
                  END IF
                END IF              
              END DO
            END IF
          END IF
        END IF
      END DO
    END DO

  END SUBROUTINE water_table_update
  

SUBROUTINE excess_water_transfer(x_extent, y_extent, excess_water, water_table, depth_thickness, ISO_DRY, &
                                 effective_porosity, ISO_mask, q_excess_flux, timestep, ovf_timestep, &
                                 activation_status)

 !Declarations

    IMPLICIT NONE   
                        
    !Subroutine arguments
    
   !Scalar arguments with INTENT(IN)
    INTEGER, INTENT(IN) :: x_extent, y_extent 
                                                           
    !Array arguments with INTENT(IN) 
    REAL(KIND=q), DIMENSION(:,:), INTENT(IN) :: depth_thickness
                                                
                                                 
                                                                                         
    CHARACTER(8), DIMENSION(:,:), INTENT(IN) :: activation_status
    
    REAL(KIND=q), DIMENSION(:,:), INTENT(INOUT) :: excess_water, &
                                                   q_excess_flux, &
                                                   water_table
                                                  
    REAL(KIND=q), INTENT(IN) :: timestep, &
                                ovf_timestep, &
                                effective_porosity                                             
	
      INTEGER, DIMENSION(:,:), INTENT(IN) :: ISO_mask
      INTEGER :: ISO_DRY
    !Local scalars
    INTEGER :: x, y   
 !-- End of subroutine header  -----------------------------------------------
   DO x = 1, x_extent
    DO y = 1, y_extent
     
    IF(activation_status(x, y) == "on") THEN
    IF(ISO_mask(x, y) == ISO_DRY) THEN
      IF(water_table(x, y) > depth_thickness(x, y)) THEN
     excess_water(x, y) = water_table(x, y) - depth_thickness(x, y)

      !Converting excess water (saturation excess to unit flux)
      q_excess_flux(x, y) = (excess_water(x, y)*effective_porosity &
                            /timestep)*ovf_timestep
      
     END IF 
    END IF
  END IF 
 END DO 
END DO
END SUBROUTINE excess_water_transfer



SUBROUTINE stability_criteria(x_extent, y_extent, spatial_step, qmax_flux, timestep, &
                              ISO_mask, ISO_DRY, max_vel_x, max_vel_y, activation_status, &
                              max_courant_number, jxc_flux, jyc_flux) 
 IMPLICIT NONE   
                        
    !Subroutine arguments
    
   !Scalar arguments with INTENT(IN)
    INTEGER, INTENT(IN) :: x_extent, y_extent 

    REAL(KIND=q), INTENT(IN) :: spatial_step, & 
                                timestep
                            
     INTEGER, DIMENSION(:,:), INTENT(IN) :: ISO_mask
      INTEGER :: ISO_DRY

    CHARACTER(8), DIMENSION(:,:), INTENT(IN) :: activation_status
    
    REAL(KIND=q), DIMENSION(:,:), INTENT(INOUT) :: jxc_flux,  jyc_flux
    REAL(KIND=q), DIMENSION(:,:), INTENT(INOUT) :: qmax_flux, & 
                                                   max_vel_x, max_vel_y, &
                                                   max_courant_number

    !REAL(KIND=q), DIMENSION(:), INTENT(INOUT) ::   max_cou
                                                  
    !Local scalars
    REAL(KIND=q), DIMENSION(x_extent, y_extent) :: vel_west, vel_east, &
                                                   vel_south, vel_north
    INTEGER :: x, y


    DO x = 1, (x_extent - 1) 
      DO y = 1, (y_extent - 1)
        IF(ISO_mask(x, y) == ISO_DRY) THEN
        IF (activation_status(x, y) == "on") THEN

        vel_west(x, y) = (jxc_flux(x - 1, y))
        vel_east(x, y) = (jxc_flux(x, y))

        vel_south(x, y) = (jyc_flux(x, y - 1))
        vel_north(x, y) = (jyc_flux(x, y))

       max_vel_x(x, y) = max(vel_west(x, y), vel_east(x, y))
       max_vel_y(x, y) = max(vel_south(x, y), vel_north(x, y))


       qmax_flux(x, y) = max(max_vel_x(x, y), max_vel_y(x, y))

       max_courant_number(x, y) = qmax_flux(x, y)*(timestep/spatial_step)

        
        END IF
        END IF
    END DO
  END DO    
END SUBROUTINE stability_criteria


!-------------------------------------------------------------------------------
! Section 7.0   Calculating water table depth with reference to peat surface
!-------------------------------------------------------------------------------

SUBROUTINE water_table_depth_peat_surface(x_extent, y_extent, &
              x_position_1, y_position_1, x_position_2, y_position_2, & 
              x_position_3, y_position_3, x_position_4, y_position_4, &
              x_position_5, y_position_5, x_position_6, y_position_6, &
              x_position_7, y_position_7, x_position_8, y_position_8, &
              x_position_9, y_position_9, x_position_10, y_position_10, &
              x_position_11, y_position_11, x_position_12, y_position_12, &
              x_position_13, y_position_13, x_position_14, y_position_14, &
              x_position_15, y_position_15, x_position_16, y_position_16, &
              x_position_17, y_position_17, x_position_18, y_position_18, &
              x_position_19, y_position_19, x_position_20, y_position_20, &
              x_position_21, y_position_21, x_position_22, y_position_22, &
              x_position_23, y_position_23, x_position_24, y_position_24, &
              x_position_25, y_position_25, x_position_26, y_position_26, &
              x_position_27, y_position_27, x_position_28, y_position_28, &
              x_position_29, y_position_29, x_position_30, y_position_30, &
              x_position_31, y_position_31, x_position_32, y_position_32, &
              x_position_33, y_position_33, x_position_34, y_position_34, &
              x_position_35, y_position_35, x_position_36, y_position_36, &
              x_position_37, y_position_37, x_position_38, y_position_38, &
              x_position_39, y_position_39, x_position_40, y_position_40, &
              cell_water_level_1, cell_water_level_2, cell_water_level_3, & 
              cell_water_level_4, cell_water_level_5, cell_water_level_6, &
              cell_water_level_7, cell_water_level_8, cell_water_level_9, &
              cell_water_level_10, cell_water_level_11, cell_water_level_12, &
              cell_water_level_13, cell_water_level_14, cell_water_level_15, &
              cell_water_level_16, cell_water_level_17, cell_water_level_18, &
              cell_water_level_19, cell_water_level_20, cell_water_level_21, &
              cell_water_level_22, cell_water_level_23, cell_water_level_24, &
              cell_water_level_25, cell_water_level_26, cell_water_level_27, &
              cell_water_level_28, cell_water_level_29, cell_water_level_30, &
              cell_water_level_31, cell_water_level_32, cell_water_level_33, &
              cell_water_level_34, cell_water_level_35, cell_water_level_36, &
              cell_water_level_37, cell_water_level_38, cell_water_level_39, &
              cell_water_level_40, depth_thickness, water_table_depth, h_fd_new, &
              ISO_mask, ISO_DRY, ISO_WET, water_table, &
              activation_status)
 !This subroutine calculate the water table with reference to the peat surface elevation  
    !Declarations
    IMPLICIT NONE  
    !Subroutine arguments
    
    !Scalar arguments with INTENT(IN)
    INTEGER, INTENT(IN) :: x_extent, y_extent    
    
     !Scalar arguments with INTENT(IN)
    INTEGER, INTENT(IN) :: x_position_1, y_position_1, &
                           x_position_2, y_position_2, &
                           x_position_3, y_position_3, &
                           x_position_4, y_position_4, &
                           x_position_5, y_position_5, &
                           x_position_6, y_position_6, &
                           x_position_7, y_position_7, &
                           x_position_8, y_position_8, &
                           x_position_9, y_position_9, &
                           x_position_10, y_position_10

   INTEGER, INTENT(IN) :: x_position_11, y_position_11, &
                           x_position_12, y_position_12, &
                           x_position_13, y_position_13, &
                           x_position_14, y_position_14, &
                           x_position_15, y_position_15, &
                           x_position_16, y_position_16, &
                           x_position_17, y_position_17, &
                           x_position_18, y_position_18, &
                           x_position_19, y_position_19, &
                           x_position_20, y_position_20
                          
  INTEGER, INTENT(IN) :: x_position_21, y_position_21, &
                           x_position_22, y_position_22, &
                           x_position_23, y_position_23, &
                           x_position_24, y_position_24, &
                           x_position_25, y_position_25, &
                           x_position_26, y_position_26, &
                           x_position_27, y_position_27, &
                           x_position_28, y_position_28, &
                           x_position_29, y_position_29, &
                           x_position_30, y_position_30
                           
                           
  INTEGER, INTENT(IN) ::  x_position_31, y_position_31, &
                          x_position_32, y_position_32, &
                          x_position_33, y_position_33, &
                          x_position_34, y_position_34, &
                          x_position_35, y_position_35, &
                          x_position_36, y_position_36, &
                          x_position_37, y_position_37, &
                          x_position_38, y_position_38, &
                          x_position_39, y_position_39, &
                          x_position_40, y_position_40
                         


    REAL(KIND=q), INTENT(INOUT) :: cell_water_level_1, &
                                   cell_water_level_2, & 
                                   cell_water_level_3, &
                                   cell_water_level_4, &
                                   cell_water_level_5, &
                                   cell_water_level_6, &
                                   cell_water_level_7, &
                                   cell_water_level_8, &
                                   cell_water_level_9, &
                                   cell_water_level_10
                               
    REAL(KIND=q), INTENT(INOUT) :: cell_water_level_11, &
                                   cell_water_level_12, &
                                   cell_water_level_13, &
                                   cell_water_level_14, &
                                   cell_water_level_15, &
                                   cell_water_level_16, &
                                   cell_water_level_17, &
                                   cell_water_level_18, &
                                   cell_water_level_19, &
                                   cell_water_level_20

    REAL(KIND=q), INTENT(INOUT) :: cell_water_level_21, &
                                   cell_water_level_22, &
                                   cell_water_level_23, &
                                   cell_water_level_24, &
                                   cell_water_level_25, &
                                   cell_water_level_26, &
                                   cell_water_level_27, &
                                   cell_water_level_28, &
                                   cell_water_level_29, &
                                   cell_water_level_30

    
    REAL(KIND=q), INTENT(INOUT) :: cell_water_level_31, &
                                   cell_water_level_32, &
                                   cell_water_level_33, &
                                   cell_water_level_34, &
                                   cell_water_level_35, &
                                   cell_water_level_36, &
                                   cell_water_level_37, &
                                   cell_water_level_38, &
                                   cell_water_level_39, &
                                   cell_water_level_40

    !Array arguments with INTENT(IN) 
    REAL(KIND=q), DIMENSION(:,:), INTENT(IN) :: water_table, &
                                                depth_thickness, &
                                                h_fd_new
                                               
                                                

                                                             
    CHARACTER(8), DIMENSION(:,:), INTENT(IN) :: activation_status
    
    
      INTEGER, DIMENSION(:,:), INTENT(IN) :: ISO_mask

      INTEGER :: ISO_WET, ISO_DRY
     !Array arguments with INTENT(INOUT):
    REAL(KIND=q), DIMENSION(:,:), INTENT(INOUT) :: water_table_depth
                                                   
                                                
                                                                                                                                                                                            
    !Local scalars 
    INTEGER :: x, y

    DO x = 1, x_extent 
      DO y = 1, y_extent
      !Calculate water table depthwith reference to peat surface
      IF (activation_status(x, y) == "on") THEN
              IF(ISO_mask(x, y) == ISO_DRY) THEN
             water_table_depth(x, y) =  depth_thickness(x, y) &
                                       - water_table(x, y)
      
            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              water_table_depth(x, y) = -1.0*(h_fd_new(x, y))
            END IF 

      END IF
    
    !Calculate water table depth with reference to peat 
    !surface at piezometric monitoring points
    !Monitoring point 1  
    IF(activation_status (x, y) == "on") THEN 
       IF(x == x_position_1 .AND. y == y_position_1) THEN
          
             IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_1 =  depth_thickness(x, y) &
                                   - water_table(x, y) 

            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_1 = -1.0*(h_fd_new(x, y))
            END IF 

     END IF
    END IF
  ! Monitoring point 2
    IF(activation_status (x, y) == "on") THEN 
       IF(x == x_position_2 .AND. y == y_position_2) THEN

        IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_2 =  depth_thickness(x, y) &
                                   - water_table(x, y) 

            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_2 = -1.0*(h_fd_new(x, y))
         END IF 


      END IF
    END IF
  !Monitoring point 3
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_3 .AND. y == y_position_3) THEN
         
           IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_3 =  depth_thickness(x, y) &
                                   - water_table(x, y)  
                                   
            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_3 = -1.0*(h_fd_new(x, y))
            END IF 

       END IF
      END IF
  !Monitoring point 4
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_4 .AND. y == y_position_4) THEN

      IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_4 =  depth_thickness(x, y) &
                                   - water_table(x, y)                                    

            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_4 = -1.0*(h_fd_new(x, y))
            END IF 

       END IF
      END IF
  !Monitoring point 5
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_5 .AND. y == y_position_5) THEN
        
         IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_5 =  depth_thickness(x, y) &
                                   - water_table(x, y)                                  
                 
            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_5 = -1.0*(h_fd_new(x, y))
           END IF 


            
        END IF
      END IF
  !Monitoring point 6
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_6 .AND. y == y_position_6) THEN

            IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_6 =  depth_thickness(x, y) &
                                   - water_table(x, y) 

            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_6 = -1.0*(h_fd_new(x, y))
            END IF 

       END IF
      END IF
  !Monotoroing point 7
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_7 .AND. y == y_position_7) THEN         
             IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_7 =  depth_thickness(x, y) &
                                   - water_table(x, y)  
                                   
            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_7 = -1.0*(h_fd_new(x, y))
            END IF 

       END IF
      END IF

 !Monotoroing point 8
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_8 .AND. y == y_position_8) THEN
       
            IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_8 =  depth_thickness(x, y) &
                                   - water_table(x, y)
                 
            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_8 = -1.0*(h_fd_new(x, y))
            END IF 

       END IF
      END IF

!Monotoroing point 9
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_9 .AND. y == y_position_9) THEN
            
            IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_9 =  depth_thickness(x, y) &
                                   - water_table(x, y) 

            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_9 = -1.0*(h_fd_new(x, y))
            END IF 
            
        END IF
      END IF
!Monotoroing point 10
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_10 .AND. y == y_position_10) THEN

            IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_10 =  depth_thickness(x, y) &
                                   - water_table(x, y)  

            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_10 = -1.0*(h_fd_new(x, y))
            END IF 
       END IF
      END IF

!--------------------------------------------------------------------------

!Monitoring point 11
      
    IF(activation_status (x, y) == "on") THEN 
       IF(x == x_position_11 .AND. y == y_position_11) THEN

           IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_11 =  depth_thickness(x, y) &
                                   - water_table(x, y) 

            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_11 = -1.0*(h_fd_new(x, y))
            END IF 
    END IF
  END IF
  ! Monitoring point 12
    IF(activation_status (x, y) == "on") THEN 
       IF(x == x_position_12 .AND. y == y_position_12) THEN
  
            IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_12 =  depth_thickness(x, y) &
                                   - water_table(x, y)  
            
            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_12 = -1.0*(h_fd_new(x, y))

            END IF 

      END IF
    END IF
  !Monitoring point 13
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_13 .AND. y == y_position_13) THEN
           
        IF(ISO_mask(x, y) == ISO_DRY) THEN
              cell_water_level_13 =  depth_thickness(x, y) &
                                    - water_table(x, y) 

             ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
               cell_water_level_13 = -1.0*(h_fd_new(x, y))
        END IF 

       END IF
      END IF
  !Monitoring point 14
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_14 .AND. y == y_position_14) THEN

           IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_14 =  depth_thickness(x, y) &
                                   - water_table(x, y)  
                                   
            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_14 = -1.0*(h_fd_new(x, y))
            END IF 

       END IF
      END IF
  !Monitoring point 15
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_15 .AND. y == y_position_15) THEN
         
            IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_15 =  depth_thickness(x, y) &
                                   - water_table(x, y) 

            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_15 = -1.0*(h_fd_new(x, y))
            END IF 

        END IF
      END IF
  !Monitoring point 16
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_16 .AND. y == y_position_16) THEN

          IF(ISO_mask(x, y) == ISO_DRY) THEN
              cell_water_level_16 =  depth_thickness(x, y) &
                                    - water_table(x, y)  
              
              ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
                cell_water_level_16 = -1.0*(h_fd_new(x, y))
              END IF


       END IF
      END IF
  !Monotoroing point 17
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_17 .AND. y == y_position_17) THEN
            
              IF(ISO_mask(x, y) == ISO_DRY) THEN
              cell_water_level_17 =  depth_thickness(x, y) &
                                    - water_table(x, y)
  
            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_17 = -1.0*(h_fd_new(x, y))
            END IF 


       END IF
      END IF

 !Monotoroing point 18
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_18 .AND. y == y_position_18) THEN
        
             IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_18 =  depth_thickness(x, y) &
                                   - water_table(x, y)   
                                   
            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_18 = -1.0*(h_fd_new(x, y))
            END IF 

       END IF
      END IF

!Monotoroing point 19
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_19 .AND. y == y_position_19) THEN
            
           IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_19 =  depth_thickness(x, y) &
                                   - water_table(x, y)

            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_19 = -1.0*(h_fd_new(x, y))
            END IF 

        END IF
      END IF
!Monotoroing point 20
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_20 .AND. y == y_position_20) THEN

         IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_20 =  depth_thickness(x, y) &
                                   - water_table(x, y) 
                                  
            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_20 = -1.0*(h_fd_new(x, y))
            END IF 

       END IF
      END IF
!--------------------------------------------------------------------------
!Monitoring point 21
      
    IF(activation_status (x, y) == "on") THEN 
       IF(x == x_position_21 .AND. y == y_position_21) THEN
        
          IF(ISO_mask(x, y) == ISO_DRY) THEN
              cell_water_level_21 =  depth_thickness(x, y) &
                                    - water_table(x, y)                                    

              ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
                cell_water_level_21 = -1.0*(h_fd_new(x, y))
              END IF 
     END IF
    END IF
  ! Monitoring point 22
    IF(activation_status (x, y) == "on") THEN 
       IF(x == x_position_22 .AND. y == y_position_22) THEN
  
          IF(ISO_mask(x, y) == ISO_DRY) THEN
              cell_water_level_22 =  depth_thickness(x, y) &
                                    - water_table(x, y) 

              ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
                cell_water_level_22 = -1.0*(h_fd_new(x, y))
              END IF  
      END IF
    END IF
  !Monitoring point 23
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_23 .AND. y == y_position_23) THEN
          
              IF(ISO_mask(x, y) == ISO_DRY) THEN
              cell_water_level_23 =  depth_thickness(x, y) &
                                    - water_table(x, y)  

              ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
                cell_water_level_23 = -1.0*(h_fd_new(x, y))
              END IF  
       END IF
      END IF
  !Monitoring point 24
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_24 .AND. y == y_position_24) THEN

        IF(ISO_mask(x, y) == ISO_DRY) THEN
              cell_water_level_24 =  depth_thickness(x, y) &
                                    - water_table(x, y)  

              ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
                cell_water_level_24 = -1.0*(h_fd_new(x, y))
              END IF  
       END IF
      END IF
  !Monitoring point 25
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_25 .AND. y == y_position_25) THEN
         
           IF(ISO_mask(x, y) == ISO_DRY) THEN
              cell_water_level_25 =  depth_thickness(x, y) &
                                    - water_table(x, y) 
                                    
              ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
                cell_water_level_25 = -1.0*(h_fd_new(x, y))
              END IF

        END IF
      END IF
  !Monitoring point 26
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_26 .AND. y == y_position_26) THEN
         
          IF(ISO_mask(x, y) == ISO_DRY) THEN
              cell_water_level_26 =  depth_thickness(x, y) &
                                    - water_table(x, y)  
                                    
              ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
                cell_water_level_26 = -1.0*(h_fd_new(x, y))
              END IF 
       END IF
      END IF
  !Monotoroing point 27
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_27 .AND. y == y_position_27) THEN

            IF(ISO_mask(x, y) == ISO_DRY) THEN
              cell_water_level_27 =  depth_thickness(x, y) &
                                    - water_table(x, y) 
                                    
              ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
                cell_water_level_27 = -1.0*(h_fd_new(x, y))
              END IF

       END IF
      END IF

 !Monotoroing point 28
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_28 .AND. y == y_position_28) THEN
          
            IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_28 =  depth_thickness(x, y) &
                                   - water_table(x, y) 
                                   
            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_28 = -1.0*(h_fd_new(x, y))
            END IF  

       END IF
      END IF

!Monotoroing point 29
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_29 .AND. y == y_position_29) THEN

         IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_29 =  depth_thickness(x, y) &
                                   - water_table(x, y)  

            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_29 = -1.0*(h_fd_new(x, y))
            END IF 

        END IF
      END IF
!Monotoroing point 30
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_30 .AND. y == y_position_30) THEN

          IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_30 =  depth_thickness(x, y) &
                                   - water_table(x, y)  

            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_30 = -1.0*(h_fd_new(x, y))
            END IF 

       END IF
      END IF
!--------------------------------------------------------------------------
!Monitoring point 31
      
    IF(activation_status (x, y) == "on") THEN 
       IF(x == x_position_31 .AND. y == y_position_31) THEN
            
          IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_31 =  depth_thickness(x, y) &
                                   - water_table(x, y)  

            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_31 = -1.0*(h_fd_new(x, y))
            END IF     

     END IF
    END IF
  ! Monitoring point 32
    IF(activation_status (x, y) == "on") THEN 
       IF(x == x_position_32 .AND. y == y_position_32) THEN

       IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_32 =  depth_thickness(x, y) &
                                   - water_table(x, y) 

            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_32 = -1.0*(h_fd_new(x, y))
            END IF 

      END IF
    END IF
  !Monitoring point 33
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_33 .AND. y == y_position_33) THEN
          
          IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_33 =  depth_thickness(x, y) &
                                   - water_table(x, y) 
                                   

            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_33 = -1.0*(h_fd_new(x, y))
            END IF 

       END IF
      END IF
  !Monitoring point 34
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_34 .AND. y == y_position_34) THEN
        
          IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_34 =  depth_thickness(x, y) &
                                   - water_table(x, y)

            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_34 = -1.0*(h_fd_new(x, y))
            END IF 

       END IF
      END IF
  !Monitoring point 35
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_35 .AND. y == y_position_35) THEN
         
         IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_35 =  depth_thickness(x, y) &
                                   - water_table(x, y) 

            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_35 = -1.0*(h_fd_new(x, y))
            END IF  
        END IF
      END IF
  !Monitoring point 36
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_36 .AND. y == y_position_36) THEN
          
              IF(ISO_mask(x, y) == ISO_DRY) THEN
              cell_water_level_36 =  depth_thickness(x, y) &
                                    - water_table(x, y) 

              ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
                cell_water_level_36 = -1.0*(h_fd_new(x, y))
              END IF

       END IF
      END IF
  !Monotoroing point 37
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_37 .AND. y == y_position_37) THEN

      
             IF(ISO_mask(x, y) == ISO_DRY) THEN
              cell_water_level_37 =  depth_thickness(x, y) &
                                    - water_table(x, y) 

              ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
                cell_water_level_37 = -1.0*(h_fd_new(x, y))
              END IF

       END IF
      END IF

 !Monotoroing point 38
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_38 .AND. y == y_position_38) THEN

          IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_38 =  depth_thickness(x, y) &
                                   - water_table(x, y)

            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_38 = -1.0*(h_fd_new(x, y))
            END IF 

       END IF
      END IF

!Monotoroing point 39
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_39 .AND. y == y_position_39) THEN
  
           IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_39 =  depth_thickness(x, y) &
                                   - water_table(x, y) 
          

            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_39 = -1.0*(h_fd_new(x, y))
            END IF 

        END IF
      END IF
!Monotoroing point 40
      IF(activation_status (x, y) == "on") THEN 
        IF(x == x_position_40 .AND. y == y_position_40) THEN

          IF(ISO_mask(x, y) == ISO_DRY) THEN
             cell_water_level_40 =  depth_thickness(x, y) &
                                   - water_table(x, y)
          
            ELSEIF(ISO_mask(x, y) == ISO_WET) THEN
              cell_water_level_40 = -1.0*(h_fd_new(x, y))
            END IF 

         

       END IF
      END IF

  END DO
 END DO

!===============================================================================

 END SUBROUTINE water_table_depth_peat_surface



!-------------------------------------------------------------------------------
! Section 10.0   Check for steady-state hydrological behaviour
!-------------------------------------------------------------------------------

  SUBROUTINE steady_state_check(x_extent, y_extent, steady_columns, &
                                steady_threshold, hydro_status, water_change, &
                                activation_status) 
 
    !This subroutine checks whether the hydrologcal model has reached steady-
    !state behaviour in a critical proportion of columns, and, if so, notifies
    !the main program
    
    !It uses water_change as calculated in move_water so must always be called
    !BEFORE water_table_update because the latter subroutine can change values
    !of water_change

    !Declarations

    IMPLICIT NONE  

    !Subroutine arguments
    
    !Scalar arguments with INTENT(IN)
    INTEGER, INTENT(IN) :: x_extent, y_extent, steady_columns
    REAL(KIND=q), INTENT(IN) :: steady_threshold
  
    !Array arguments with INTENT(IN) 
    REAL(KIND=q), DIMENSION(:,:), INTENT(IN) :: water_change
    CHARACTER(8), DIMENSION(:,:), INTENT(IN) :: activation_status
 
    !Scalar arguments with INTENT(INOUT)
    CHARACTER(9), INTENT(INOUT) :: hydro_status
         
    !Local scalars: 
    INTEGER :: x, y, check_value
  
    !-- End of subroutine header -----------------------------------------------

    !Calculations
    
    check_value = 0
    DO x = 2, (x_extent - 1)
      DO y = 2, (y_extent - 1)
        IF (activation_status(x, y) == 'on') THEN
          IF (ABS(water_change(x, y)) <= steady_threshold) THEN
            check_value = check_value + 1
          END IF
        END IF
      END DO
    END DO

    IF (check_value >= steady_columns) THEN
      hydro_status = "steady"
    ELSE
      hydro_status = "transient"
    END IF

  END SUBROUTINE steady_state_check


!-------------------------------------------------------------------------------

  
END MODULE hydro_procedures
