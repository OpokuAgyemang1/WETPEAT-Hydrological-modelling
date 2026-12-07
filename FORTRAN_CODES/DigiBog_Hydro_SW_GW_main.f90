PROGRAM DigiBog_Hydro

!===============================================================================
! INTEGRATED SURFACE WATER-GROUNDWATER HYDROLOGICAL MODEL
!===============================================================================
!
! Model Description:
! This model integrates subsurface hydrological processes, surface-water flow,
! to simulate water movement within peatland environments.
! The subsurface-flow component is based on existing code developed by its
! respective original authors as described below. 
! The surface-water flow component was incorporated by the current model developers and 
! integrated with the subsurface hydrological framework.
! The integrated framework enables the simulation of interactions between
! surface water and subsurface groundwater.
!
! 
! Surface-water flow component: 
! Developed by the current model developers on May 2026.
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


!Code Attribution:
! Subsurface-flow component: Original developers and sources acknowledged
!                            in the relevant source files and documentation.
!Version: 27/08/2013
!
!-------------------------------------------------------------------------------
! Section 0 Licence 
!-------------------------------------------------------------------------------
!
!    Copyright (C) 2013 A.J. Baird, P.J. Morris and L.R. Belyea

!    This program is free software: you can redistribute it and/or modify
!    it under the terms of the GNU General Public License as published by
!    the Free Software Foundation, either version 3 of the License, or
!    (at your option) any later version.

!    This program is distributed in the hope that it will be useful,
!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!    GNU General Public License for more details.

!    You should have received a copy of the GNU General Public License
!    along with this program.  If not, see <http://www.gnu.org/licenses/>.

!-------------------------------------------------------------------------------
! Section 1.0 Program header
!-------------------------------------------------------------------------------

  !Description 
  !A model to simulate water tables in ombrotrophic bogs and other shallow
  !aquifers using the Boussinesq equation. The model uses centimetres and
  !seconds. Details of how the model works may be obtained from the code
  !owners (email addresses below).
 
  !Current code owners
  !Paul J. Morris, Andy J. Baird*, and Lisa R. Belyea
  !*School of Geography 
  !University of Leeds 
  !Leeds
  !LS2 9JT
  !p.j.morris@reading.ac.uk
  !a.j.baird@leeds.ac.uk
  !l.belyea@qmul.ac.uk
     
  !Modification history of code 
  !Programmer           Date           Modifications
  !============================================================================
  !Andrew J. Baird      08/04/2005     Original 1.5-d code
  !----------------------------------------------------------------------------
  !Paul J. Morris       24/02/2006     Conversion to 2.5-d and Fortran 
  !                                    Standards implemented
  !----------------------------------------------------------------------------
  !Paul J. Morris       27/02/2006     Testing, minor corrections
  !----------------------------------------------------------------------------
  !Paul J. Morris       05/03/2006     Subroutines 'column_activation' and 
  !                                    'steady_state_check' written. Former
  !                                    no longer exists (removed 18/07/2013).
  !----------------------------------------------------------------------------
  !Paul J. Morris       19/06/2006     Testing completed
  !----------------------------------------------------------------------------
  !Paul J. Morris       20/03/2007     Code cleaning
  !----------------------------------------------------------------------------
  !Paul J. Morris       24/04/2007     Further cleaning, including removal of
  !                                    replicated spatial step reference in
  !                                    'move_water' subroutine
  !----------------------------------------------------------------------------
  !Paul J. Morris       09/05/2007     Above-ground storage facilitated in 
  !                                    2.5-d version
  !----------------------------------------------------------------------------
  !Paul J. Morris       02/07/2008     Final code cleaning, full annotation
  !----------------------------------------------------------------------------
  !Andy J. Baird        18/07/2013     Addition of variable net rainfall read 
  !                                    in from file. Change to how boundary
  !                                    conditions specified; zero-flow
  !                                    Neumann condition also now allowed for,
  !                                    as are internal boundaries. Change to
  !                                    how output written to file (can now
  !                                    write to file multiple times before end
  !                                    of run).
  !----------------------------------------------------------------------------
  !Andy J. Baird        27/08/2013     Code cleaning and de-bugging of version
  !                                    from 18/07/2013
  !----------------------------------------------------------------------------

  !Model data 
    
  !Input files 
  !All input files are read by the main program, before any subroutines are 
  !called. These input files must be in the same folder as the project file
  !and all source files. The input files are:

  !hydro_parameters.txt
  !This file contains all the scalar parameters used in the model

  !hydro_no_layers.txt
  !This file contains the number of layers to be used in each vertical, 
  !square-sectioned column. Sorted in order of x, then y (i.e., for each x 
  !poaition, values for all y positions are given before moving onto next x).

  !hydro_thickness.txt
  !This file contains the vertical thickness of each peat layer which makes 
  !up the model aquifer. Sorted in order of x, then y, then z (i.e., one 
  !layer at a time, from bottom to top of each column).

  !hydro_k.txt
  !This file contains the hydraulic conductivity of each peat layer which 
  !makes up the model aquifer. Sorted in order of x, then y, then z (i.e., one
  !layer at a time, from bottom to top of each column).

  !hydro_s.txt
  !This file contains the drainable porosity of each peat layer which makes 
  !up the model aquifer. Sorted in order of x, then y, then z (i.e., one 
  !layer at a time, from bottom to top of each column).

  !hydro_column_status.txt
  !This files contains information on whether a column or cell is active
  !("on"), inactive ("off"), a Dirichlet boundary ("diri"), or a Neumann
  !boundary ("neu")

  !hydro_wt_bc.txt
  !This file contains the values for initial water-table height or the
  !boundary condition in each column. Sorted in order of x, then y.

  !hydro_baltitude.txt
  !This file contains the base altitude for each column, allowing the user
  !to represent a sloping or uneven substrate if necessary. Sorted in 
  !order of x, then y.
     
  !hydro_net_rainfall.txt
  !This file contains daily net rainfall for each day of the simulation

  !Output files 
  !Three output files are used, as follows 
 
  !hydro_wt_output.txt
  !This file records the water-table position, relative to the impermeable 
  !base, at the end of each write-out period
 
  !hydro_x_indices.txt
  !This file records the x position of each column, at the end of the 
  !model run, in order to allow the user to plot the water-table data in an 
  !(x, y, z) triplet
 
  !hydro_y_indices.txt
  !This file records the y position of each column, at the end of the 
  !model run, in order to allow the user to plot the water-table data in an 
  !(x, y, z) triplet
  
  !-------------------------------------------------------------------------------
  !Additional information on input and output files
  !added by: OPOKU-AGYEMANG EMMANUEL.    01-05-2026
  !University of Galway, Ireland.
  !email: e.opokuagyemang1@universityofgalway.ie

  !hydro_discharge_output.txt
  !This file contains daily discharge in Litre/second from the bog for each day of the simulation period.
  !Note the Unit conversion from litres/second to cm/s is done in the code. Therefore,  convert discharge to
  !litres/second before using in this code
  
  !Constant_head.txt
  !This file contains the time-varying constant head for Dirichlet boundary condition.

  !hydro_layer_thickness.txt
  !This file contains the layer thickness for each column to use to total thickness of the peat layer for each column. 
  !This is used to compute the water table depth with respect to peat surface.
  !The data is similar to the hydro_thickness.txt. Therefore copy the data from hydro_thickness.txt to this file.

  !hydro_no_layers_n.txt
  !This file contains the number of layers for each column. Same as hydro_no_layers.txt. 
  !Therefore copy the data from hydro_no_layers.txt to this file.
  !This is used to compute the total thickness of the peat layer for each column. 

  !Hydro_rainfall_intensity.txt
  !This file contains the daily rainfall intensity for overland flow calculations.
  
  !hydro_depth_thickness.txt
  !This file contains the computed peat depth for each column. 
  !This is used to compute the water table depth with respect to peat surface.

  !hydro_wet_distribution_output.txt
  !This file contains the daily % of proportion flooded area, SSA, moderate_dry, 
  !dry area and courant number in order as they  are listed in here

  !hydro_wtd_output.txt
  !This file contains all ouputs for the water table depth with respect to peat surface for each column.

 !output_dp_" ".txt
 !This file contains the water table depth with respect to peat surface for each output times interval. 
 !For easy post processing.

  !WT_output_" ".txt
  !This file contains all ouputs for the water table with respect to base for each column.
  !For easy post processing.

  !cell_water_Monitoring_1.txt
  !cell_water_Monitoring_2.txt
  !cell_water_Monitoring_3.txt
  !cell_water_Monitoring_4.txt
  !These files contain daily the water table depth recorded at the piezometer monitoring points 
  !for each day of the simulation period.

!-------------------------------------------------------------------------------

  !Code description 
  !Language: Fortran 95 
  !Software standards: "UK Meteorological Office Fortran 90 Standards".
  !http://research.metoffice.gov.uk/research/nwp/numerical/fortran90/
          !f90_standards.html

  !Declarations
 
  !Modules used
  USE hydro_procedures

  IMPLICIT NONE 
 
  !Global/local scalars 
  INTEGER :: alloc_error, &     !Internal array allocation error flag
             t_extent, &        !Length of simulation in timesteps
             output_interval, & !Output interval in timesteps
             output_interval_daily, &
             daily_timesteps, & !Number of timesteps per day
             ovf_daily_steps, &  !Number of timesteps per day for overland (Finer time step for overland flow to ensure numerical stability)
             time_counter, &    !Counter for use in main model loop
             output_counter, &  !Output counter for main model loop
             output_counter_daily, &
             rain_counter, &    !Counter to check for update to rainfall
             rain_intensity_counter, & !Counter to check for update to rainfall intensity for overland flow calculations
             aet_counter, &       !Counter to check for update to AET rate for overland flow calculations
             evap_counter, &     !Counter to check for update to Evaporation
             x_extent, &        !Model grid extent in x direction                       
             y_extent, &        !Model grid extent in y direction   
             z_extent, &        !Max number of layers per column                    
             x, &               !Spatial index counter                                   
             y, &               !Spatial index counter                                   
             z, &               !Spatial index counter
             steady_columns, &  !Threshold number of steady columns
             ios_error, &       ! error flag
            !Coordinates for piezometer wells for monitoring simulated water table level 
             x_position_1, &    !Position grid cell in x direction
             y_position_1, &    !Position grid cell in y direction			 		 
             x_position_2, &    !Position grid cell in x direction
             y_position_2, &    !Position grid cell in y direction
             x_position_3, &    !Position grid cell in x direction
             y_position_3, &    !Position grid cell in y direction
             x_position_4, &    !Position grid cell in x direction			 
             y_position_4, &    !Position grid cell in y direction
             x_position_5, &    !Position grid cell in x direction
             y_position_5, &    !Position grid cell in y direction
             x_position_6, &    !Position grid cell in x direction
             y_position_6, &    !Position grid cell in y direction
             x_position_7, &    !Position grid cell in x direction
             y_position_7, &    !Position grid cell in y direction 
             x_position_8, &    !Position grid cell in x direction
             y_position_8, &    !Position grid cell in y direction 
             x_position_9, &    !Position grid cell in x direction
             y_position_9, &    !Position grid cell in y direction 
             x_position_10, &    !Position grid cell in x direction
             y_position_10, &    !Position grid cell in y direction    
             x_position_11, &    !Position grid cell in x direction    
             y_position_11, &    !Position 
             x_position_12, &    !Position grid cell in x direction
             y_position_12, &    !Position grid cell in y direction
             x_position_13, &    !Position grid cell in x direction
             y_position_13, &    !Position grid cell in y direction
             x_position_14, &    !Position grid cell in x direction
             y_position_14, &    !Position grid cell in y direction
             x_position_15, &    !Position grid cell in x direction
             y_position_15, &    !Position grid cell in y direction
             x_position_16, &    !Position grid cell in x direction
             y_position_16, &    !Position grid cell in y direction
             x_position_17, &    !Position grid cell in x direction
             y_position_17, &     !Position grid cell in y direction
             x_position_18, &    !Position grid cell in x direction
             y_position_18, &    !Position grid cell in y direction
             x_position_19, &    !Position grid cell in x direction
             y_position_19, &     !Position grid cell in y direction
             x_position_20, &    !Position grid cell in x direction
             y_position_20, &    !Position grid cell in y direction
!-----------------------------------------------------------------------------------
             x_position_21, &    !Position grid cell in x direction    
             y_position_21, &    !Position grid cell in y direction
             x_position_22, &    !Position grid cell in x direction
             y_position_22, &    !Position grid cell in y direction
             x_position_23, &    !Position grid cell in x direction
             y_position_23, &    !Position grid cell in y direction
             x_position_24, &    !Position grid cell in x direction
             y_position_24, &    !Position grid cell in y direction
             x_position_25, &    !Position grid cell in x direction
             y_position_25, &    !Position grid cell in y direction
             x_position_26, &    !Position grid cell in x direction
             y_position_26, &    !Position grid cell in y direction
             x_position_27, &    !Position grid cell in x direction
             y_position_27, &     !Position grid cell in y direction
             x_position_28, &    !Position grid cell in x direction
             y_position_28, &    !Position grid cell in y direction
             x_position_29, &    !Position grid cell in x direction
             y_position_29, &     !Position grid cell in y direction
             x_position_30, &    !Position grid cell in x direction
             y_position_30, &    !Position grid cell in y direction
!-----------------------------------------------------------------------------------
             x_position_31, &    !Position grid cell in x direction    
             y_position_31, &    !Position grid cell in y direction
             x_position_32, &    !Position grid cell in x direction
             y_position_32, &    !Position grid cell in y direction
             x_position_33, &    !Position grid cell in x direction
             y_position_33, &    !Position grid cell in y direction
             x_position_34, &    !Position grid cell in x direction
             y_position_34, &    !Position grid cell in y direction
             x_position_35, &    !Position grid cell in x direction
             y_position_35, &    !Position grid cell in y direction
             x_position_36, &    !Position grid cell in x direction
             y_position_36, &    !Position grid cell in y direction
             x_position_37, &    !Position grid cell in x direction
             y_position_37, &     !Position grid cell in y direction
             x_position_38, &    !Position grid cell in x direction
             y_position_38, &    !Position grid cell in y direction
             x_position_39, &    !Position grid cell in x direction
             y_position_39, &     !Position grid cell in y direction
             x_position_40, &    !Position grid cell in x direction
             y_position_40, &    !Position grid cell in y direction
             x_position_41, &    !Position grid cell in x direction
             y_position_41, &    !Position grid cell in y direction
             x_position_42, &    !Position grid cell in x direction
             y_position_42 !    !Position grid cell in y direction

  !--------------------------------------------------------------------------------------          
  INTEGER :: disc_counter, &       !Counter to check for update to discharge
             const_head_counter, & !Counter to check for update to constant head
             xl_head_bc, &          
             xr_head_bc, &
             yl_head_bc, &
             yr_head_bc, &
             sim_period     !Spin-up or mainsimulation period

  INTEGER :: m, n ! Spatial index counter. This is temporal, i will delete it later

  REAL(KIND=q) :: timestep, &         !Model temporal hincrement
                  ovf_timestep, &     !Time step for overland flow calculations
                  spatial_step, &     !Model horizontal increment
                  rainfall, &         !Net rainfall (P-E)
                  pond_depth, &       !Depth of surface ponding
                  steady_threshold, &   !Steady-state criterion per column
                  cell_neighbour_count, &   !Couter for neibouring cell around dischagre cell
                  cell_water_level_1, &   ! Water table leve  
                  cell_water_level_2, & ! at 
                  cell_water_level_3, & ! simulated
                  cell_water_level_4, & ! monitoring
                  cell_water_level_5, & ! piezometer
                  cell_water_level_6, & ! wells
                  cell_water_level_7, & !
                  cell_water_level_8, &
                  cell_water_level_9, &
                  cell_water_level_10, &
                  cell_water_level_11, &
                  cell_water_level_12, &
                  cell_water_level_13, &
                  cell_water_level_14, &
                  cell_water_level_15, &
                  cell_water_level_16, &
                  cell_water_level_17, &
                  cell_water_level_18, &
                  cell_water_level_19, &
                  cell_water_level_20, &
                  cell_water_level_21, &
                  cell_water_level_22, &
                  cell_water_level_23, &
                  cell_water_level_24, &
                  cell_water_level_25, &
                  cell_water_level_26, &
                  cell_water_level_27, &
                  cell_water_level_28, &
                  cell_water_level_29, &
                  cell_water_level_30, &
                  cell_water_level_31, &
                  cell_water_level_32, &
                  cell_water_level_33, &
                  cell_water_level_34, &
                  cell_water_level_35, &
                  cell_water_level_36, &
                  cell_water_level_37, &
                  cell_water_level_38, &
                  cell_water_level_39, &
                  cell_water_level_40
                  
 REAL(KIND=q) ::  cell_neighbour_number, & !Number of active cells around the discharge cell
                  discharge, &             !Discharge (water flowing out of the bog through pumping or channels)
                  cell_discharge, &         !Discharge per cell around the discharge cell
                  number_discharge_cell, &      !Number of discharge cells in the model domain
                  courant_number, &                 !Courant number for numerical stability
                  constant_head                 !Time-invariant head for Dirichlet boundary condition (cm above base)

  CHARACTER(LEN=1) :: param_error  !Internal parameter error flag

  CHARACTER(LEN=9) :: hydro_status !Indicates model is steady or transient

  CHARACTER(LEN=35) :: data_file_name_1, &  !Parameter input file
                       data_file_name_2, &  !No. layers input file
                       data_file_name_3, &  !Layer thickness input file
                       data_file_name_4, &  !Layer K input file
                       data_file_name_5, &  !Layer s input file
                       data_file_name_6, &  !Activation status file
                       data_file_name_7, &  !Column WTs / BCs input file
                       data_file_name_8, &  !Base altitude input file
                       data_file_name_9, &  !Net rainfall rate for each day
                       data_file_name_10, & !WT output file
                       data_file_name_11, & !x coordinates output file
                       data_file_name_12, & !y coordinates output file
                       data_file_name_13, & !Water level monitoring file
                       data_file_name_14, & ! Water level at monitored cell
                       data_file_name_15, & ! cell count location 
                       data_file_name_17, & ! WT output file for each run with respective peat surface
                       data_file_name_18, & ! WT output file for each run with respect base
                       data_file_name_20, & ! Thickness peat depth for each column
                       data_file_name_21, & ! Daily Discharge file
                       data_file_name_23, & !x coordinates (corresponding to real map)
                       data_file_name_24, & !y coordinates (corresponding to real map)
                       data_file_name_25, & !WTD relative to peat surface 
                       data_file_name_26, & !Input file for number of layers to compute total thickness    
                       data_file_name_27, & !Input file for layer thickness to compute total thickness
                       data_file_name_28, & !output file for cell water level at monitored cell
                       data_file_name_29, & !output file for cell water level at monitored cell 
                       data_file_name_30, & !File containaining data variable contant head for Dirichlet boundary condition
                       data_file_name_32, & !File for output of stability criteria values
                       data_file_name_33    !File for raifall intensity for overland flow calculations
                    
            




  !Global/local arrays
  INTEGER, ALLOCATABLE, DIMENSION(:,:) :: no_layers !Number of layers per column
 
  REAL(KIND=q), ALLOCATABLE, DIMENSION(:,:) :: base_altitude, & !Above datum
                                               water_change, &
                                               water_table, &   !Above base
                                               wk_mean, &       !Depth-av. K						  
                                               water_table_dt, & ! Water table with respect to datum
                                               jx_flux, &        !flux in x direction towards the discharge cell
                                               jy_flux, &	       !flux in y direction towards the discharge cell
                                               jxc_flux, &      
                                               jyc_flux, &
                                               qmax_flux, &      !Maximum flux (velocity)
                                               cou_num, &          !Courant number for numerical stability
                                               max_courant_number, &      !Maximum Courant number for numerical stability
                                               cell_neighbour   ! Number of cells around a discharge cell  
                                               
                                               
REAL(KIND=q), ALLOCATABLE, DIMENSION(:,:) ::   water_table_depth

!---------------------------------------------------------------------------------------------------------------------------------
!Variable and parameters for overland flow calculations
REAL(KIND=q), ALLOCATABLE, DIMENSION(:,:) :: h_fd_new, & !Surface overland flow depth at end of timestep
                                             h_fd_old, & !Surface overland flow depth at start of timestep
                                             hu_mtn_new, &          !Surface overland flow momentum in x direction at end of timestep
                                             hu_mtn_old, &          !Surface overland flow momentum in x direction at start of timestep
                                             hv_mtn_new, &          !Surface overland flow momentum in y direction at end of timestep
                                             hv_mtn_old, &          !Surface overland flow momentum in y direction at start of timestep
                                             bed_slope_x, &         !Bed slope of water surface in x direction
                                             bed_slope_y, &         !Bed slope of water surface in y direction
                                             u_vel, &               !Velocity of overland flow in x direction
                                             v_vel, &               !Velocity of overland flow in y direction
                                             ponding_water, &       !Water depth in excess of ponding depth, used in calculating overland flow fluxes when ponding occurs
                                             unsat_depth, &           !Depth of soil within the unsaturated zone
                                             dw_flux_xplus, & 
                                             dw_flux_xminus, & 
                                             dw_flux_yplus, &
                                             dw_flux_yminus, &
                                             excess_water, &
                                             q_excess_flux, &
                                             outlet_discharge, &
                                             max_vel_x, &          !Maximum velocity in x direction 
                                             max_vel_y             !Maximum velocity in y direction
                                            
                                            


REAL(KIND=q), ALLOCATABLE, DIMENSION(:,:,:) :: Fx_flux, &      !Interface flux in x direction for shallow water equation
                                               Gy_flux 

!Variables for flux exchange between wet and dry cell
!which are side by side
REAL(KIND=q), ALLOCATABLE, DIMENSION(:,:) :: flux_exchange_xLR, & !Flux exchange in x direction when left cell is wet and right cell is dry
                                             flux_exchange_xRL, & !Flux exchange in x direction when right cell is wet and left cell is dry
                                             flux_exchange_yBT, & !Flux exchange in y direction when bottom cell is wet and top cell is dry
                                             flux_exchange_yTB  !Flux exchange in y direction when top cell is wet and bottom cell is dry

REAL(KIND=q) :: Cd_drag, & !Drag coefficient for overland flow
                velocity, &
                effective_porosity
                
                

REAL(KIND=q) :: surf_roughness, &       !Surface roughness coefficient for overland flow calculations
                vertical_k, &            !Vertical hydraulic conductivity for infiltration calculations
                infiltration_rate, &     !Infiltration rate (cm/s)
                CFL_number, &            !Courant-Friedrichs-Lewy number for numerical stability of overland flow calculations
                h_max, &                 !Maximum overland flow depth for numerical stability of overland flow calculations
                rainfall_intensity, &    !Rainfall intensity (cm/s) for overland flow calculations
                total_abstraction, &
                flooded_cells, &
                active_cells, &
                active_non_peat_cells, &  ! cell representing bunds and dams
                percent_flooded, &
                growth_support_cells, &
                percent_support_zone, &
                mod_dry_cells, &
                dry_cells, &
                percent_mod_dry, &
                percent_dry
                
INTEGER, ALLOCATABLE, DIMENSION(:,:) :: ISO_mask ! Mask to indicate whether column is wet (1) or dry (0) for 
                                                      ! switching between overland flow and groundwater flow calculations. 
                                                      !This is determined by whether the water table is at or above the surface 
                                                      !(wet) or below the surface (dry). 

!Mask to indicate whether column is wet (1) or dry (0) 
!for switching between overland flow and groundwater 
!flow calculations.
INTEGER :: ISO_DRY = 0, &
           ISO_WET = 1
  
REAL(KIND=q), PARAMETER :: WET_THRESHOLD = 0.02
!------------------------------------------------------------------------------------------------------------------------------------

 INTEGER, ALLOCATABLE, DIMENSION(:,:) :: no_layers_n ! number of layers for to compute total depth thickness   
 
 REAL(KIND=q), ALLOCATABLE, DIMENSION(:,:,:) :: layer_thickness !

 REAL(KIND=q), ALLOCATABLE, DIMENSION(:,:) :: depth_thickness ! total thickness for a column
  !layer_attributes stores layer thickness, K and s
  !transmissivity stores layer elevation above base and transmissivity
  !layer_storage stores layer elevation above base and each layer's water
  !capacity as volume per unit area; i.e. expressed as a depth  
  REAL(KIND=q), ALLOCATABLE, DIMENSION(:,:,:,:) :: layer_attributes, &
                                                   transmissivity, &
                                                   layer_storage 
  
  !activation_status indicates whether/how column participates in simulation
  CHARACTER(8), ALLOCATABLE, DIMENSION(:,:) :: activation_status


  REAL :: start_time, &
          end_time, &
          elapsed_time
!-------------------------------------------------------------------------------
! Section 2.0 Data input and initialisation
!-------------------------------------------------------------------------------
  
  !Name input data files and output data file
  data_file_name_1  = "hydro_parameters.txt"
  data_file_name_2  = "hydro_no_layers.txt"
  data_file_name_3  = "hydro_thickness.txt"
  data_file_name_4  = "hydro_k.txt"
  data_file_name_5  = "hydro_s.txt"
  data_file_name_6  = "hydro_column_status.txt"
  data_file_name_7  = "hydro_wt_bc_input.txt"
  data_file_name_8  = "hydro_baltitude.txt"
  data_file_name_9  = "hydro_net_rainfall.txt"
  data_file_name_10 = "hydro_wt_output.txt"
  data_file_name_11 = "hydro_x_indices.txt"
  data_file_name_12 = "hydro_y_indices.txt"
  data_file_name_13 = "cell_water_Monitoring_2.txt"
  data_file_name_14 = "cell_water_Monitoring_1.txt"
  data_file_name_15 = "cell_count_loc.txt"
  data_file_name_20 = "hydro_depth_thickness.txt"
  data_file_name_21 = "hydro_discharge.txt"
  data_file_name_23 = "x_coordinates.txt"
  data_file_name_24 = "y_coordinates.txt"
  data_file_name_25 = "hydro_wtd_output.txt"
  data_file_name_26 = "hydro_no_layers_n.txt"
  data_file_name_27 = "hydro_layer_thickness.txt"
  data_file_name_28 = "cell_water_Monitoring_3.txt"
  data_file_name_29 = "cell_water_Monitoring_4.txt"
  data_file_name_30 = "constant_head_input.txt"
  data_file_name_32 = "hydro_wet_distribution_output.txt"
  data_file_name_33 = "hydro_rainfall_intensity.txt"

 

  
  !Open files for input of data and file for output of data
  OPEN(UNIT=10,  FILE=data_file_name_1,  STATUS="OLD")
  OPEN(UNIT=20,  FILE=data_file_name_2,  STATUS="OLD")
  OPEN(UNIT=30,  FILE=data_file_name_3,  STATUS="OLD")
  OPEN(UNIT=40,  FILE=data_file_name_4,  STATUS="OLD")
  OPEN(UNIT=50,  FILE=data_file_name_5,  STATUS="OLD")
  OPEN(UNIT=60,  FILE=data_file_name_6,  STATUS="OLD")
  OPEN(UNIT=70,  FILE=data_file_name_7,  STATUS="OLD")
  OPEN(UNIT=80,  FILE=data_file_name_8,  STATUS="OLD")
  OPEN(UNIT=90,  FILE=data_file_name_9,  STATUS="OLD")
  OPEN(UNIT=100, FILE=data_file_name_10, STATUS="REPLACE")
  OPEN(UNIT=110, FILE=data_file_name_11, STATUS="REPLACE")
  OPEN(UNIT=120, FILE=data_file_name_12, STATUS="REPLACE")
  OPEN(UNIT=130, FILE=data_file_name_13, STATUS="REPLACE")
  OPEN(UNIT=140, FILE=data_file_name_14, STATUS="REPLACE")
  OPEN(UNIT=150, FILE=data_file_name_15, STATUS="REPLACE")
  OPEN(UNIT=200, FILE=data_file_name_20, STATUS="REPLACE")
  OPEN(UNIT=210, FILE=data_file_name_21, STATUS="OLD")
  OPEN(UNIT=230, FILE=data_file_name_23, STATUS="REPLACE")
  OPEN(UNIT=240, FILE=data_file_name_24, STATUS="REPLACE")
  OPEN(UNIT=250, FILE=data_file_name_25, STATUS="REPLACE")
  OPEN(UNIT=260, FILE=data_file_name_26, STATUS="OLD")
  OPEN(UNIT=270, FILE=data_file_name_27, STATUS="OLD")
  OPEN(UNIT=280, FILE=data_file_name_28, STATUS="REPLACE")
  OPEN(UNIT=290, FILE=data_file_name_29, STATUS="REPLACE")
  OPEN(UNIT=300, FILE=data_file_name_30, STATUS="OLD")
  OPEN(UNIT=320, FILE=data_file_name_32, STATUS="REPLACE")
  OPEN(UNIT=330, FILE=data_file_name_33, STATUS="OLD")
 
 
  
  !Read data from parameter file
  READ (10, *) t_extent
  READ (10, *) output_interval
  READ (10, *) output_interval_daily
  READ (10, *) daily_timesteps
  READ (10, *) ovf_daily_steps
  READ (10, *) x_extent
  READ (10, *) y_extent
  READ (10, *) z_extent
  READ (10, *) steady_columns
  READ (10, *) spatial_step
  READ (10, *) pond_depth
  READ (10, *) steady_threshold
  READ (10, *) surf_roughness
  READ (10, *) vertical_k
  READ (10, *) effective_porosity
  READ (10, *) xl_head_bc
  READ (10, *) xr_head_bc
  READ (10, *) yl_head_bc
  READ (10, *) yr_head_bc
  READ (10, *) sim_period
  READ (10, *) x_position_1
  READ (10, *) y_position_1
  READ (10, *) x_position_2
  READ (10, *) y_position_2
  READ (10, *) x_position_3
  READ (10, *) y_position_3
  READ (10, *) x_position_4
  READ (10, *) y_position_4
  READ (10, *) x_position_5
  READ (10, *) y_position_5
  READ (10, *) x_position_6
  READ (10, *) y_position_6
  READ (10, *) x_position_7
  READ (10, *) y_position_7
  READ (10, *) x_position_8
  READ (10, *) y_position_8
  READ (10, *) x_position_9
  READ (10, *) y_position_9
  READ (10, *) x_position_10
  READ (10, *) y_position_10
  READ (10, *) x_position_11
  READ (10, *) y_position_11
  READ (10, *) x_position_12
  READ (10, *) y_position_12
  READ (10, *) x_position_13
  READ (10, *) y_position_13
  READ (10, *) x_position_14
  READ (10, *) y_position_14
  READ (10, *) x_position_15
  READ (10, *) y_position_15
  READ (10, *) x_position_16
  READ (10, *) y_position_16
  READ (10, *) x_position_17
  READ (10, *) y_position_17
  READ (10, *) x_position_18
  READ (10, *) y_position_18
  READ (10, *) x_position_19
  READ (10, *) y_position_19
  READ (10, *) x_position_20
  READ (10, *) y_position_20
  READ (10, *) x_position_21
  READ (10, *) y_position_21
  READ (10, *) x_position_22
  READ (10, *) y_position_22
  READ (10, *) x_position_23
  READ (10, *) y_position_23
  READ (10, *) x_position_24
  READ (10, *) y_position_24
  READ (10, *) x_position_25
  READ (10, *) y_position_25
  READ (10, *) x_position_26
  READ (10, *) y_position_26
  READ (10, *) x_position_27
  READ (10, *) y_position_27
  READ (10, *) x_position_28
  READ (10, *) y_position_28
  READ (10, *) x_position_29
  READ (10, *) y_position_29
  READ (10, *) x_position_30
  READ (10, *) y_position_30
  READ (10, *) x_position_31
  READ (10, *) y_position_31
  READ (10, *) x_position_32
  READ (10, *) y_position_32
  READ (10, *) x_position_33
  READ (10, *) y_position_33
  READ (10, *) x_position_34
  READ (10, *) y_position_34
  READ (10, *) x_position_35
  READ (10, *) y_position_35
  READ (10, *) x_position_36
  READ (10, *) y_position_36
  READ (10, *) x_position_37
  READ (10, *) y_position_37
  READ (10, *) x_position_38
  READ (10, *) y_position_38
  READ (10, *) x_position_39
  READ (10, *) y_position_39
  READ (10, *) x_position_40
  READ (10, *) y_position_40
  READ (10, *) x_position_41
  READ (10, *) y_position_41
  READ (10, *) x_position_42
  READ (10, *) y_position_42

  !Error check on data
  WRITE (*, *) "The following parameter values have been read from ", &
                data_file_name_1
  WRITE (*, '(A19, I6, A7)')  "runtime =          ", t_extent, " tsteps"
  WRITE (*, '(A19, I4, A7)')  "output interval =  ", output_interval, " tsteps"
  WRITE (*, '(A19, I4, A7)')  "output interval_daily =  ", output_interval_daily, " tsteps"
  WRITE (*, '(A19, I4, A7)')  "tsteps per day =   ", daily_timesteps, " tsteps"
  WRITE (*, '(A19, I4, A7)')  "ovf tsteps per day =   ", ovf_daily_steps, " tsteps"
  WRITE (*, '(A19, I4, A8)')  "x extent =         ", x_extent, " columns"
  WRITE (*, '(A19, I4, A8)')  "y extent =         ", y_extent, " columns"
  WRITE (*, '(A19, I4, A7)')  "z extent =         ", z_extent, " layers"
  WRITE (*, '(A19, I7)')      "steady columns =   ", steady_columns
  WRITE (*, '(A19, F7.2, A3)')"spatial step =     ", spatial_step, " cm"
  WRITE (*, '(A19, F7.2, A3)')"ponding depth =    ", pond_depth, " cm"
  WRITE (*, '(A19, F6.3, A3)')"steady threshold = ", steady_threshold, " cm"
  WRITE (*, '(A19, F6.3, A3)')"surface roughness = ", surf_roughness, " [s/m1/3]"
  WRITE (*, '(A19, F6.3, A3)')"vertical hydr_k = ", vertical_k, " [cm/s]"
  WRITE (*, '(A19, F6.3, A3)')"effective porosity = ", effective_porosity, " [-]"
  WRITE (*, '(A19, I4, A8)')  "west side diri type bc =  ", xl_head_bc, "[-]"
  WRITE (*, '(A19, I4, A8)')  "east side diri type bc =  ", xr_head_bc, "[-]"
  WRITE (*, '(A19, I4, A8)')  "south side diri type bc =  ", yl_head_bc, "[-]"
  WRITE (*, '(A19, I4, A8)')  "north side diri type bc =  ", yr_head_bc, "[-]"
  WRITE (*, '(A19, I4, A8)')  "simulation period =     ", sim_period, " [-]"
  WRITE (*, '(A19, I4, A8)')  "x_position_1 =     ", x_position_1, " x_coord_1"
  WRITE (*, '(A19, I4, A8)')  "y_position_1 =     ", y_position_1, " y_coord_1"
  WRITE (*, '(A19, I4, A8)')  "x_position_2 =     ", x_position_2, " x_coord_2"
  WRITE (*, '(A19, I4, A8)')  "y_position_2 =     ", y_position_2, " y_coord_2"
  WRITE (*, '(A19, I4, A8)')  "x_position_3 =     ", x_position_3, " x_coord_3"
  WRITE (*, '(A19, I4, A8)')  "y_position_3 =     ", y_position_3, " y_coord_3"
  WRITE (*, '(A19, I4, A8)')  "x_position_4 =     ", x_position_4, " x_coord_4"
  WRITE (*, '(A19, I4, A8)')  "y_position_4 =     ", y_position_4, " y_coord_4"
  WRITE (*, '(A19, I4, A8)')  "x_position_5 =     ", x_position_5, " x_coord_5"
  WRITE (*, '(A19, I4, A8)')  "y_position_5 =     ", y_position_5, " y_coord_5"
  WRITE (*, '(A19, I4, A8)')  "x_position_6 =     ", x_position_6, " x_coord_6"
  WRITE (*, '(A19, I4, A8)')  "y_position_6 =     ", y_position_6, " y_coord_6"
  WRITE (*, '(A19, I4, A8)')  "x_position_7 =     ", x_position_7, " x_coord_7"
  WRITE (*, '(A19, I4, A8)')  "y_position_7 =     ", y_position_7, " y_coord_7"
  WRITE (*, '(A19, I4, A8)')  "x_position_8 =     ", x_position_8, " x_coord_8"
  WRITE (*, '(A19, I4, A8)')  "y_position_8 =     ", y_position_8, " y_coord_8"
  WRITE (*, '(A19, I4, A8)')  "x_position_9 =     ", x_position_9, " x_coord_9"
  WRITE (*, '(A19, I4, A8)')  "y_position_9 =     ", y_position_9, " y_coord_9"
  WRITE (*, '(A19, I4, A8)')  "x_position_10 =     ", x_position_10, " x_coord_10"
  WRITE (*, '(A19, I4, A8)')  "y_position_10 =     ", y_position_10, " y_coord_10"
!-----------------------------------------------------------------------------------
  WRITE (*, '(A19, I4, A8)')  "x_position_11 =     ", x_position_11, " x_coord_11"
  WRITE (*, '(A19, I4, A8)')  "y_position_11 =     ", y_position_11, " y_coord_11"
  WRITE (*, '(A19, I4, A8)')  "x_position_12 =     ", x_position_12, " x_coord_12"
  WRITE (*, '(A19, I4, A8)')  "y_position_12 =     ", y_position_12, " y_coord_12"
  WRITE (*, '(A19, I4, A8)')  "x_position_13 =     ", x_position_13, " x_coord_13"
  WRITE (*, '(A19, I4, A8)')  "y_position_13 =     ", y_position_13, " y_coord_13"
  WRITE (*, '(A19, I4, A8)')  "x_position_14 =     ", x_position_14, " x_coord_14"
  WRITE (*, '(A19, I4, A8)')  "y_position_14 =     ", y_position_14, " y_coord_14"
  WRITE (*, '(A19, I4, A8)')  "x_position_15 =     ", x_position_15, " x_coord_15"
  WRITE (*, '(A19, I4, A8)')  "y_position_15 =     ", y_position_15, " y_coord_15"
  WRITE (*, '(A19, I4, A8)')  "x_position_16 =     ", x_position_16, " x_coord_16"
  WRITE (*, '(A19, I4, A8)')  "y_position_16 =     ", y_position_16, " y_coord_16"
  WRITE (*, '(A19, I4, A8)')  "x_position_17 =     ", x_position_17, " x_coord_17"
  WRITE (*, '(A19, I4, A8)')  "y_position_17 =     ", y_position_17, " y_coord_17"
  WRITE (*, '(A19, I4, A8)')  "x_position_18 =     ", x_position_18, " x_coord_18"
  WRITE (*, '(A19, I4, A8)')  "y_position_18 =     ", y_position_18, " y_coord_18"
  WRITE (*, '(A19, I4, A8)')  "x_position_19 =     ", x_position_19, " x_coord_19"
  WRITE (*, '(A19, I4, A8)')  "y_position_19 =     ", y_position_19, " y_coord_19"
  WRITE (*, '(A19, I4, A8)')  "x_position_20 =     ", x_position_20, " x_coord_20"
  WRITE (*, '(A19, I4, A8)')  "y_position_20 =     ", y_position_20, " y_coord_20"
!-----------------------------------------------------------------------------------
  WRITE (*, '(A19, I4, A8)')  "x_position_21 =     ", x_position_21, " x_coord_21"
  WRITE (*, '(A19, I4, A8)')  "y_position_21 =     ", y_position_21, " y_coord_21"
  WRITE (*, '(A19, I4, A8)')  "x_position_22 =     ", x_position_22, " x_coord_22"
  WRITE (*, '(A19, I4, A8)')  "y_position_22 =     ", y_position_22, " y_coord_22"
  WRITE (*, '(A19, I4, A8)')  "x_position_23 =     ", x_position_23, " x_coord_23"
  WRITE (*, '(A19, I4, A8)')  "y_position_23 =     ", y_position_23, " y_coord_23"
  WRITE (*, '(A19, I4, A8)')  "x_position_24 =     ", x_position_24, " x_coord_24"
  WRITE (*, '(A19, I4, A8)')  "y_position_24 =     ", y_position_24, " y_coord_24"
  WRITE (*, '(A19, I4, A8)')  "x_position_25 =     ", x_position_25, " x_coord_25"
  WRITE (*, '(A19, I4, A8)')  "y_position_25 =     ", y_position_25, " y_coord_25"
  WRITE (*, '(A19, I4, A8)')  "x_position_26 =     ", x_position_26, " x_coord_26"
  WRITE (*, '(A19, I4, A8)')  "y_position_26 =     ", y_position_26, " y_coord_26"
  WRITE (*, '(A19, I4, A8)')  "x_position_27 =     ", x_position_27, " x_coord_27"
  WRITE (*, '(A19, I4, A8)')  "y_position_27 =     ", y_position_27, " y_coord_27"
  WRITE (*, '(A19, I4, A8)')  "x_position_28 =     ", x_position_28, " x_coord_28"
  WRITE (*, '(A19, I4, A8)')  "y_position_28 =     ", y_position_28, " y_coord_28"
  WRITE (*, '(A19, I4, A8)')  "x_position_29 =     ", x_position_29, " x_coord_29"
  WRITE (*, '(A19, I4, A8)')  "y_position_29 =     ", y_position_29, " y_coord_29"
  WRITE (*, '(A19, I4, A8)')  "x_position_30 =     ", x_position_30, " x_coord_30"
  WRITE (*, '(A19, I4, A8)')  "y_position_30 =     ", y_position_30, " y_coord_30"
!---------------------------------------------------------------------------------
  WRITE (*, '(A19, I4, A8)')  "x_position_31 =     ", x_position_31, " x_coord_31"
  WRITE (*, '(A19, I4, A8)')  "y_position_31 =     ", y_position_31, " y_coord_31"
  WRITE (*, '(A19, I4, A8)')  "x_position_32 =     ", x_position_32, " x_coord_32"
  WRITE (*, '(A19, I4, A8)')  "y_position_32 =     ", y_position_32, " y_coord_32"
  WRITE (*, '(A19, I4, A8)')  "x_position_33 =     ", x_position_33, " x_coord_33"
  WRITE (*, '(A19, I4, A8)')  "y_position_33 =     ", y_position_33, " y_coord_33"
  WRITE (*, '(A19, I4, A8)')  "x_position_34 =     ", x_position_34, " x_coord_34"
  WRITE (*, '(A19, I4, A8)')  "y_position_34 =     ", y_position_34, " y_coord_34"
  WRITE (*, '(A19, I4, A8)')  "x_position_35 =     ", x_position_35, " x_coord_35"
  WRITE (*, '(A19, I4, A8)')  "y_position_35 =     ", y_position_35, " y_coord_35"
  WRITE (*, '(A19, I4, A8)')  "x_position_36 =     ", x_position_36, " x_coord_36"
  WRITE (*, '(A19, I4, A8)')  "y_position_36 =     ", y_position_36, " y_coord_36"
  WRITE (*, '(A19, I4, A8)')  "x_position_37 =     ", x_position_37, " x_coord_37"
  WRITE (*, '(A19, I4, A8)')  "y_position_37 =     ", y_position_37, " y_coord_37"
  WRITE (*, '(A19, I4, A8)')  "x_position_38 =     ", x_position_38, " x_coord_38"
  WRITE (*, '(A19, I4, A8)')  "y_position_38 =     ", y_position_38, " y_coord_38"
  WRITE (*, '(A19, I4, A8)')  "x_position_39 =     ", x_position_39, " x_coord_39"
  WRITE (*, '(A19, I4, A8)')  "y_position_39 =     ", y_position_39, " y_coord_39"
  WRITE (*, '(A19, I4, A8)')  "x_position_40 =     ", x_position_40, " x_coord_40"
  WRITE (*, '(A19, I4, A8)')  "y_position_40 =     ", y_position_40, " y_coord_40"
!--------------------------------------------------------------------------------
  WRITE (*, '(A19, I4, A8)')  "x_position_41 =     ", x_position_41, " x_coord_41"
  WRITE (*, '(A19, I4, A8)')  "y_position_41 =     ", y_position_41, " y_coord_41"
  WRITE (*, '(A19, I4, A8)')  "x_position_42 =     ", x_position_42, " x_coord_42"
  WRITE (*, '(A19, I4, A8)')  "y_position_42 =     ", y_position_42, " y_coord_42"
!--------------------------------------------------------------------------------


  WRITE (*, '(A31)') "Are these values correct (Y/N)?"
  READ *, param_error
  SELECT CASE (param_error)
  CASE ("n")
    WRITE (*, *) "Error in data - model terminating"
    STOP
  CASE ("N")
    WRITE (*, *) "Error in data - model terminating"
    STOP
  CASE DEFAULT
    WRITE (*, *) "Data appear to be okay - model run continues"
  END SELECT

  !Allocate length to arrays
  ALLOCATE(no_layers(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for no_layers"
    STOP
  END IF
  
  ALLOCATE(base_altitude(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for base_altitude"
    STOP
  END IF

  ALLOCATE(water_change(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for water_change"
    STOP
  END IF

  ALLOCATE(water_table(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for water_table"
    STOP
  END IF
  
  ALLOCATE(wk_mean(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for wk_mean"
    STOP
  END IF

  ALLOCATE(layer_attributes(x_extent, y_extent, z_extent, 3), &
                                                      STAT = alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for layer_attributes"
    STOP
  END IF
  
  ALLOCATE(transmissivity(x_extent, y_extent, z_extent, 2), STAT = alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for transmissivity"
    STOP
  END IF
  
  ALLOCATE(layer_storage(x_extent, y_extent, z_extent, 2), STAT = alloc_error)                                                     
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for layer_storage"
    STOP
  END IF

  ALLOCATE(activation_status(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for activation_status"
    STOP
  END IF
  

  ALLOCATE(water_table_dt(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for water_table_dt"
    STOP
  END IF

ALLOCATE(jx_flux(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for jx_flux"
    STOP
  END IF

ALLOCATE(jy_flux(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for jy_flux"
    STOP
  END IF



ALLOCATE(jxc_flux(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for jxc_flux"
    STOP
  END IF

ALLOCATE(jyc_flux(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for jyc_flux"
    STOP
  END IF


  ALLOCATE(cell_neighbour(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for cell_neighbour"
    STOP
  END IF


 ALLOCATE(no_layers_n(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for no_layers_n"
    STOP
  END IF

  ALLOCATE(layer_thickness(x_extent, y_extent, z_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for layer_thickness"
    STOP
  END IF

  ALLOCATE(depth_thickness(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for depth_thickness"
    STOP
  END IF

!-----------------------------------------------------------------------------------
 ALLOCATE(h_fd_new(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for h_fd_new"
    STOP
  END IF


 ALLOCATE(h_fd_old(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for h_fd_old"
    STOP
  END IF


ALLOCATE(hu_mtn_new(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for hu_mtn_new"
    STOP
  END IF

ALLOCATE(hu_mtn_old(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for hu_mtn_old"
    STOP
  END IF


  ALLOCATE(hv_mtn_new(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for hv_mtn_new"
    STOP
  END IF

  ALLOCATE(hv_mtn_old(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for hv_mtn_old"
    STOP
  END IF


  ALLOCATE(bed_slope_x(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for bed_slope_x"
    STOP
  END IF

  ALLOCATE(bed_slope_y(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for bed_slope_y"
    STOP
  END IF



ALLOCATE(ponding_water(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for ponding_water"
    STOP
  END IF


ALLOCATE(Fx_flux(x_extent, y_extent, 3), STAT = alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for Fx_flux"
    STOP
  END IF

ALLOCATE(Gy_flux(x_extent, y_extent, 3), STAT = alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for Gy_flux"
    STOP
  END IF


ALLOCATE(unsat_depth(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for unsat_depth"
    STOP
  END IF

ALLOCATE(u_vel(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for u_vel"
    STOP
  END IF

ALLOCATE(v_vel(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for v_vel"
    STOP
  END IF

ALLOCATE(ISO_mask(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for ISO_mask"
    STOP
  END IF


ALLOCATE(dw_flux_xplus(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for dw_flux_xplus"
    STOP
  END IF

ALLOCATE(dw_flux_xminus(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for dw_flux_xminus"
    STOP
  END IF

ALLOCATE(dw_flux_yplus(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for dw_flux_yplus"
    STOP
  END IF

ALLOCATE(dw_flux_yminus(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for dw_flux_yminus"
    STOP
  END IF

ALLOCATE(water_table_depth(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for water_table_depth"
    STOP
  END IF

ALLOCATE(excess_water(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for excess_water"
    STOP
  END IF

ALLOCATE(q_excess_flux(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for q_excess_flux"
    STOP
  END IF

ALLOCATE(outlet_discharge(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for outlet_discharge"
    STOP
  END IF

ALLOCATE(flux_exchange_xLR(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for flux_exchange_xLR"
    STOP
  END IF

ALLOCATE(flux_exchange_xRL(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for flux_exchange_xRL"
    STOP
  END IF

ALLOCATE(flux_exchange_yBT(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for flux_exchange_yBT"
    STOP
  END IF

ALLOCATE(flux_exchange_yTB(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for flux_exchange_yTB"
    STOP
  END IF

 
  ALLOCATE(qmax_flux(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for qmax_flux"
    STOP
  END IF
 
 ALLOCATE(cou_num(x_extent, y_extent), STAT=alloc_error)
  IF (alloc_error /= 0) THEN
    WRITE (*, *) "Model could not allocate space for cou_num"
    STOP
  END IF

ALLOCATE(max_vel_x(x_extent, y_extent), STAT=alloc_error)
IF (alloc_error /= 0) THEN
  WRITE (*, *) "Model could not allocate space for max_vel_x"
  STOP
END IF

ALLOCATE(max_vel_y(x_extent, y_extent), STAT=alloc_error)
IF (alloc_error /= 0) THEN
  WRITE (*, *) "Model could not allocate space for max_vel_y"
  STOP
END IF


ALLOCATE(max_courant_number(x_extent, y_extent), STAT=alloc_error)
IF (alloc_error /= 0) THEN
  WRITE (*, *) "Model could not allocate space for max_courant_number"
  STOP
END IF


  !Read data from files to rank-two arrays
  DO x = 1, x_extent
    DO y = 1, y_extent
      READ (20, *) no_layers(x, y)
      !Incorporate above-ground storage layer
      no_layers (x, y) = no_layers(x, y) + 1
      READ (60, *) activation_status(x, y)
      READ (70, *) water_table(x, y)
      READ (80, *) base_altitude(x, y)
    END DO
  END DO
 
   DO x = 1, x_extent
    DO y = 1, y_extent
    READ(260, *) no_layers_n(x, y)
    END DO
  END DO


!Read data from files to rank-three arrays
   DO x = 1, x_extent
    DO y = 1, y_extent
      DO z = 1, no_layers_n(x, y)
      READ(270, *) layer_thickness(x, y, z)
      END DO
    END DO
 END DO


  !Initialise layer_attributes
  layer_attributes = 0.0

  DO x = 1, x_extent
    DO y = 1, y_extent
      !Initialise above-ground storage layer properties
      layer_attributes(x, y, no_layers(x, y), 1) = pond_depth
      layer_attributes(x, y, no_layers(x, y), 2) = 500
      layer_attributes(x, y, no_layers(x, y), 3) = 0.9
    END DO
  END DO
  
  !Read data from layer files to rank-four array
  DO x = 1, x_extent
    DO y = 1, y_extent
      DO z = 1, (no_layers(x, y) - 1)
        READ (30, *) layer_attributes(x, y, z, 1)
        READ (40, *) layer_attributes(x, y, z, 2)
        READ (50, *) layer_attributes(x, y, z, 3)
      END DO
    END DO
  END DO 


number_discharge_cell = 0.0

DO x = 1, x_extent
    DO y = 1, y_extent
      IF (activation_status(x, y) == "out") THEN
        number_discharge_cell = number_discharge_cell + 1
      END IF
    END DO
END DO



  !Initialise remaining arrays
  water_change = 1.0
  wk_mean = 1.0
  transmissivity = 1.0
  layer_storage = 1.0
  cell_neighbour = 0.0
  !Initialise elapsed time
  time_counter = 0
  
  !Initialise check counter for write out
  output_counter = 0
  output_counter_daily = 0
  
  !Calculate value of timestep in seconds
  timestep = (1.0/(REAL(daily_timesteps))) * 86400.0

  ovf_timestep = (1.0/(REAL(ovf_daily_steps*daily_timesteps))) * 86400.0


  !----------------------------------------------------------------------------
  !----------------------------------------------------------------------------
  !Compute the total depth thickness of each column
   DO y = 1, y_extent
      DO x = 1, x_extent
    !Computing the effective porosity for each active cell
     IF (activation_status(x, y) == "on") THEN
       IF (no_layers_n(x, y) == 1) THEN

          depth_thickness(x, y) = layer_thickness(x, y, 1)

       ELSE IF (no_layers_n(x, y) > 1) THEN
          depth_thickness(x, y) = 0.0
          DO z = 1, no_layers_n(x, y)
             depth_thickness(x, y) = depth_thickness(x, y) &
                                   + layer_thickness(x, y, z)
          END DO
       END IF

      ELSE
       depth_thickness(x, y) = 0.0
    END IF
   
   !Initialise flow depth arrays
   !Initial flow depth is based on the initial position of the water 
   !table and the total depth thickness of the column
   IF (activation_status(x, y) == "on") THEN
   h_fd_old(x, y) = max(0.00001,  (water_table(x, y) &
                               - depth_thickness(x, y)))
   h_fd_new(x, y) = h_fd_old(x, y)
   
   !INITIALISE WET/DRY STATUS OF EACH 
   !CELL BASED ON INITIAL FLOW DEPTH
   IF (h_fd_old(x, y) > 0.1) THEN
    ISO_mask(x, y) = ISO_WET
    ELSE
    ISO_mask(x, y) = ISO_DRY
  END IF
  
   !Initialise flow momentum arrays in x directions
   hu_mtn_old(x, y) = 0.0
   hu_mtn_new(x, y) = 0.0
   !Initialise flow momentum arrays in y directions
   hv_mtn_old(x, y) = 0.0
   hv_mtn_new(x, y) = 0.0
     END IF
  END DO
END DO
!---------------------------------------------------------------------------
!---------------------------------------------------------------------------

  !Read first net rainfall rate
  READ (090, *) rainfall
  READ (210, *) discharge
  READ (300, *) constant_head
  READ (330, *) rainfall_intensity
  
  !Initialise rain counter
  rain_counter = 0
  disc_counter = 0
  const_head_counter = 0
  rain_intensity_counter = 0
  aet_counter = 0.0
  const_head_counter = 0
  evap_counter = 0.0
  courant_number = 0.0

!-------------------------------------------------------------------------------
! Section 3.0 Calls to subroutines; time management; output
!-------------------------------------------------------------------------------

  !Start of computing the CPU time for iteration
   CALL CPU_TIME(start_time)
  !Calculate transmissivity profile for each column
  CALL trans_height(x_extent, y_extent, no_layers, layer_attributes, &
                    transmissivity, activation_status)

  !Calculate amount of water (expressed as a depth) which may be stored in each
  !layer within each column
  CALL layer_water_depth(x_extent, y_extent, no_layers, layer_attributes, &
                         layer_storage, activation_status)

  
  CALL active_cell(x_extent, y_extent, activation_status, cell_neighbour_count, cell_neighbour, &
                  cell_neighbour_number)

  

  !Start of hydrological loop
  DO
    
    !-----------------------------------------------
    !Deactivate this section if time-varyingconstant head is not required.
    !For instance, if the constant head is to be fixed at a single value for 
    !the entire simulation period, then this section can be deactivated
    !Alternatively, you can maitain but make sure that the constant head 
    !file contains only a single value of constant head
    !For the number of days in the simulation period. 
    !In this case, the constant head will be updated daily but will 
    !remain the same value.

    !Update constant head
    const_head_counter = const_head_counter + 1
    IF (const_head_counter == daily_timesteps) THEN
      !Re-set constant head counter
      const_head_counter = 0
      !Read next value of constant head
      READ (300, *) constant_head
    END IF
    !-----------------------------------------------


   !Subroutine for calculating overland flow on the surface of the peatland
  
  CALL initialized_ISO_state(x_extent, y_extent, water_table, ISO_mask, depth_thickness, &
                             h_fd_old, ISO_DRY, ISO_WET, ponding_water, sim_period, &
                             activation_status)


  CALL HLL_flux_x(x_extent, y_extent, h_fd_old, hu_mtn_old, hv_mtn_old, &
                   Fx_flux,  ISO_mask, ISO_DRY, ISO_WET, &
                  activation_status)

  CALL HLL_flux_y(x_extent, y_extent, h_fd_old, hu_mtn_old, hv_mtn_old, &
                  Gy_flux, ISO_mask, ISO_DRY, ISO_WET, &
                  activation_status)

  CALL update_overland_flow(x_extent, y_extent, ovf_timestep, spatial_step, h_fd_old, hu_mtn_old, hv_mtn_old, &
                            ponding_water, q_excess_flux, flooded_cells, active_cells, ovf_daily_steps, &
                            Fx_flux, Gy_flux, h_fd_new, hu_mtn_new, hv_mtn_new, bed_slope_x, velocity, CFL_number, h_max, &
                            bed_slope_y, base_altitude, depth_thickness, surf_roughness, Cd_drag, u_vel, v_vel, &
                            total_abstraction, infiltration_rate, vertical_k, rainfall_intensity, percent_flooded, water_table, &
                            mod_dry_cells, dry_cells, percent_mod_dry, percent_dry, active_non_peat_cells, &
                            growth_support_cells, percent_support_zone, ISO_mask, ISO_WET, activation_status)


  CALL wet_dry_transition(x_extent, y_extent, spatial_step, ISO_mask, ISO_DRY, ISO_WET, ovf_timestep, &
                          depth_thickness, base_altitude, h_fd_new, water_table, effective_porosity, & 
                          flux_exchange_xLR, flux_exchange_xRL, flux_exchange_yBT, flux_exchange_yTB, &
                          ovf_daily_steps, vertical_k, activation_status)


    !(Re-)calculate the depth-averaged K below the water table for each column
    CALL wat_k_mean(x_extent, y_extent, no_layers, water_table, wk_mean, &
                    layer_attributes, transmissivity, activation_status)


    !Calculating the flux contributed by active cell around the discharge cell
    CALL face_flux(x_extent, y_extent, spatial_step, water_table, discharge, & 
                    cell_discharge, number_discharge_cell, &
                    cell_neighbour_number, activation_status, jx_flux, jy_flux)
	 
    !Calculate the amount of water (expressed as a depth) that moves between 
    !each column. The flow law is based on the Boussinesq equation.				
  CALL move_water(x_extent, y_extent, timestep, spatial_step, rainfall, xl_head_bc, xr_head_bc, &
                  yl_head_bc, yr_head_bc, base_altitude, water_change, water_table, wk_mean, jxc_flux, &
                  constant_head, flux_exchange_xLR, flux_exchange_xRL, jx_flux, jy_flux,jyc_flux, &
                  flux_exchange_yTB, flux_exchange_yBT, ISO_mask, ISO_WET, ISO_DRY, activation_status)
					
    !Check for steady-state hydrological behaviour
    !CALL steady_state_check(x_extent, y_extent, steady_columns, &
                        !steady_threshold, hydro_status, water_change, &
                            !activation_status) 

    !Update position of the water table in each column
    CALL water_table_update(x_extent, y_extent, no_layers, water_change, &
                            water_table, layer_attributes, layer_storage, &
                            activation_status)
       

    CALL excess_water_transfer(x_extent, y_extent, excess_water, water_table, depth_thickness, ISO_DRY, &
                                 effective_porosity, ISO_mask, q_excess_flux, timestep, ovf_timestep, &
                                 activation_status)

    CALL stability_criteria(x_extent, y_extent, spatial_step, qmax_flux, timestep, &
                              ISO_mask, ISO_DRY, max_vel_x, max_vel_y, activation_status, &
                              max_courant_number, jxc_flux, jyc_flux) 

	!Calculate the water table depth with reference to peat surface and datum
     CALL water_table_depth_peat_surface(x_extent, y_extent, &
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

  CALL CPU_TIME(end_time)
  elapsed_time = (end_time - start_time)/60.0

    !Check for model write out
    output_counter = output_counter + 1
    IF (output_counter == output_interval) THEN
      !Re-set output counter
      output_counter = 0
      !Write results to file
      DO x = 1, x_extent
        DO y = 1, y_extent
          IF(activation_status (x,y) == "off" &
             .OR. activation_status (x,y) == "diri" &
             .OR. activation_status (x,y) == "neu" &
             .OR. activation_status (x,y) == "out") THEN
            WRITE(100, '(20F20.8)') -999.0
          ELSE
            WRITE(100, '(20F20.8)') water_table(x,y)
          END IF
        END DO
      END DO
   

  DO x = 1, x_extent
        DO y = 1, y_extent
          IF(activation_status (x,y) == "off" &
             .OR. activation_status (x,y) == "diri" &
             .OR. activation_status (x,y) == "neu" &
             .OR. activation_status (x,y) == "out") THEN
            WRITE(250, '(20F20.4)') -999.0
          ELSE
            WRITE(250, '(20F20.4)') water_table_depth(x, y)
          END IF
        END DO
  END DO


  WRITE(data_file_name_17, '(A,I0,A)') "output_dp_",time_counter,".txt"
  OPEN(UNIT=170, FILE=data_file_name_17, status='replace', action='write', iostat=ios_error)
  IF (ios_error /= 0) THEN
            WRITE(*,*) "Error opening file: ", data_file_name_17
            STOP
        END IF
		
     DO x = 1, x_extent
        DO y = 1, y_extent
       IF(activation_status (x,y) == "off" &
             .OR. activation_status (x,y) == "diri" &
             .OR. activation_status (x,y) == "neu" &
             .OR. activation_status (x,y) == "out") THEN
            WRITE(170, '(10F10.4)') -999.0
          ELSE
            WRITE(170, '(10F10.4)') water_table_depth(x, y)
          END IF
         END DO
        END DO 
   !Closing file
   CLOSE(UNIT=170) 
	  	  
	
!Writing results for different output into different txt files 
   WRITE(data_file_name_18, '(A,I0,A)') "WT_output_",time_counter,".txt"
   OPEN(UNIT=180, FILE=data_file_name_18, status='replace', action='write', iostat=ios_error)
   IF (ios_error /= 0) THEN
             WRITE(*,*) "Error opening file: ", data_file_name_18
             STOP
         END IF
     
      DO x = 1, x_extent
         DO y = 1, y_extent
   IF(activation_status (x,y) == "off" &
              .OR. activation_status (x,y) == "diri" &
              .OR. activation_status (x,y) == "neu" &
              .OR. activation_status (x,y) == "out") THEN
             WRITE(180, '(10F10.4)') -999.0
           ELSE
   WRITE(180, '(10F10.4)') water_table(x, y)
   END IF
          END DO
      END DO 
    !Closing file
    CLOSE(UNIT=180)
    

	
  END IF

!Write out for daily outputs
  output_counter_daily = output_counter_daily + 1
 IF (output_counter_daily == output_interval_daily) THEN
      !Re-set output counter
      output_counter_daily = 0
      !Write results to file
    DO x = 1, x_extent
        DO y = 1, y_extent
          IF(x == x_position_1 .AND. y == y_position_1) THEN
          WRITE(140,'(10F10.4)') cell_water_level_1, &
                                 cell_water_level_2, &
                                 cell_water_level_3, & 
                                 cell_water_level_4, & 
                                 cell_water_level_5, &
                                 cell_water_level_6, &
                                 cell_water_level_7, &
                                 cell_water_level_8, &
                                 cell_water_level_9, &
                                 cell_water_level_10 
        
         WRITE(130,'(10F10.4)') cell_water_level_11, &
                                 cell_water_level_12, &
                                 cell_water_level_13, & 
                                 cell_water_level_14, & 
                                 cell_water_level_15, &
                                 cell_water_level_16, &
                                 cell_water_level_17, &
                                 cell_water_level_18, &
                                 cell_water_level_19, &
                                 cell_water_level_20

          WRITE(280,'(10F10.4)') cell_water_level_21, &
                                 cell_water_level_22, &
                                 cell_water_level_23, & 
                                 cell_water_level_24, & 
                                 cell_water_level_25, &
                                 cell_water_level_26, &
                                 cell_water_level_27, &
                                 cell_water_level_28, &
                                 cell_water_level_29, &
                                 cell_water_level_30

          WRITE(290,'(10F10.4)') cell_water_level_31, &
                                  cell_water_level_32, &
                                  cell_water_level_33, & 
                                  cell_water_level_34, & 
                                  cell_water_level_35, &
                                  cell_water_level_36, &
                                  cell_water_level_37, &
                                  cell_water_level_38, &
                                  cell_water_level_39, &
                                  cell_water_level_40
                                 

          WRITE(320, '(20F20.6)') percent_flooded,  percent_support_zone, &
                                  percent_mod_dry, percent_dry, &
                                  courant_number

         END IF
        END DO
      END DO
    END IF

  !Updating flow depth for next iteration of overland flow subroutine
    DO x = 1, x_extent
        DO y = 1, y_extent
          IF(activation_status (x, y) == "on") THEN
            h_fd_old(x, y) = h_fd_new(x, y)
            hu_mtn_old(x, y) = hu_mtn_new(x, y)
            hv_mtn_old(x, y) = hv_mtn_new(x, y)
          END IF
        END DO
    END DO
    
    
    time_counter = time_counter + 1
    IF (time_counter == t_extent) THEN
      EXIT
    END IF
    
    !Update rainfall rate
    rain_counter = rain_counter + 1
    IF (rain_counter == daily_timesteps) THEN
      !Re-set rain counter
      rain_counter = 0
      !Read next value of rainfall
      READ (090, *) rainfall
    END IF
     

  !Update rainfall intensity 
    rain_intensity_counter = rain_intensity_counter + 1
    IF (rain_intensity_counter == daily_timesteps) THEN
      !Re-set rain intensity counter
      rain_intensity_counter = 0
      !Read next value of rainfall intensity
      READ (330, *) rainfall_intensity
    END IF


	 !Update discharge 
    disc_counter = disc_counter + 1
    IF (disc_counter == daily_timesteps) THEN
      !Re-set discharge counter
      disc_counter = 0
      !Read next value of discharge
      READ (210, *) discharge
    END IF 
	  

    !Computing the courant number
    courant_number = maxval(max_courant_number)

    !Terminate model run if steady-state has been reached
    !Note: 23.08.13. Add some on-screen confirmation here?
    IF (hydro_status == "steady") THEN
      EXIT
    END IF

    !On-screen counter to keep track of time
    WRITE(*, *) "t = ", time_counter

  END DO
  !End of hydrological loop
  !Write out the depth thickness of each column to a file
    DO x = 1, x_extent
      DO y = 1, y_extent
        IF(activation_status (x, y) == "off" &
           .OR. activation_status (x, y) == "diri" &
           .OR. activation_status (x, y) == "neu" &
           .OR. activation_status (x, y) == "out") THEN 
          WRITE(200, '(10F10.4)') -999.0
        ELSE
          WRITE(200, '(10F10.4)') depth_thickness(x, y)
        END IF
      END DO
  END DO

DO x = 1, x_extent
  DO y = 1, y_extent 
    IF(activation_status (x, y) == "out") THEN
      WRITE (150, *) "Active cells around the discharge cell(", x,",", y,") is", &
      cell_neighbour (x, y) 
    END IF
   END DO
 END DO


  !Write x and y indices to output files
  DO x = 1, x_extent
    DO y = 1, y_extent
      WRITE (110, '(1I10)') x
      WRITE (120, '(1I10)') y
    END DO
  END DO


!This is the write out x and y coordinates for the model domain. 
!The x and y coordinates together with water table depth (z) are 
!used to plot output in ArcGIS.
!It depends on the coordinates of the model domain
!It must edited to reflect the coordinates of the model domain.
!For the current model domain, x1 = 581733, x2 = 584829, y1 = 737742, y2 = 740229
!spatial resolution of the model domain is 3 m or (300 cm)
!IRENET95
DO m = 581733, 584829, 3
    DO n = 737742, 740229, 3
        WRITE (230,'(1I10)') m
        WRITE (240,'(1I10)') n
    END DO
END DO


!-------------------------------------------------------------------------------
!Check for model run time and number of discharge cells
WRITE(*, *) "overland flow timestep:", ovf_timestep
WRITE(*, *) "Number of discharge cells: ", number_discharge_cell
WRITE(*,*) "Elapsed run time: ", elapsed_time, "minutes"
    
END PROGRAM DigiBog_Hydro

!-------------------------------------------------------------------------------
! End of Program
!-------------------------------------------------------------------------------
