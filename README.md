# WETPEAT-Hydrological-modelling
Fortran-based surface water-groundwater code for simulating hydrological conditions in restored peatlands
Title: WETPEAT- Hydrological_modelling
Arranged by: EMMANUEL OPOKU-AGYEMANG
E-mail: e.opokuagyemang1@universityofgalway.ie
        eopokuagyemang@gmail.com
University of Galway, 2026.

Overview

This repository contains the source code and supporting input data that are ready to be run by the modified DigiBog_SW_GW model

The model is designed to investigate the effects of hydrological conditions and restoration measures on water table responses in peatland environments.

FOLDERS:
	> CLIMATE DATA FOLDERS contains climatic data used for the scenario modelling (January 2024 - June 202) and climate change scenarios under RCP 4.5 and 8.5
		i.constant_head_input.txt this file contains the time-varying constant head for Dirichlet boundary condition.
		ii. hydro_net_rainfall.txt contains daily net rainfall (rainfall - evapotranspiration) in cm/s.
		iii. hydro_rainfall_intensity.txt file contains the daily rainfall intensity for overland flow calculations.
		iv. hydro_discharge.txt   file contains daily discharge in Litre/second from the bog for each day of the simulation period.
            Note the Unit conversion from litres/second to cm/s is done in the code. Therefore,  convert discharge to
            litres/second before using in this code.
		  
	> SCENARIO INPUT DATA contains input data for the five scenarios.
	> WTD_DISTRIBUTION FILE: contains output data used to generate the violin plots for water table depth distribution. It also include ready to use R code for the visualisation.
	> SCE_OUTPUT_DATA_PROPORTION_OF_WETNESS: Contains data files used to generate box-plots, time-series plots and statistics for the scenario modelling.
	> CLIMATE_CHANGE_OUTPUT_FILES: Contains files for climate change scenario analysis.
	
The parameter file "hydro_parameters.txt" in the "2D-INTEGRATED_SW-GW-MODEL" contains additional parameters as described below:
        >> Line 1 - Total time step used in the simulation.
		>> Line 2 - The interval of in which the DigiBog model should write the output.
		>> Line 3 - The interval at which daily output at monitoring or target locations are recorded. Same as the number of time steps in a day.
		>> Line 4 - The number of time steps in a day (e.g., 1440 means that the simulation time step is 1 minute, and 8640 means that the simulation time step is 10 seconds).
		>> Line 5 - The factor use to divide the timestep to obtained smaller timestep for the surface water flow model.
		>> Line 6 - The number of cells in x direction.
		>> Line 7 - The number of cells in y direction.
		>> Line 8 - The maximum number of simulation layers.
		>> Line 9 - The minimum cells that needs to be in a steady state condition on each time step calculation.
		>> Line 10 - The grid cell size in cm. 
		>> Line 11 - The maximum inundation above the peat surface in cm.
		>> Line 12 - The maximum iteration error that is allowed in each simulation if a steady state condition is not achieved in cm
		>> Line 13 - Surface roughness coefficient for surface water flow model.
		>> Line 14 - Vertical hydralic conductivity/infiltration rate.
		>> Line 15 - Effective porosity.
		>> Line 16 - 19: Use to specify whether there is time-varying constant head at the dirichlet boundary or single value contant head (1 means single value and 2 means time-varying constant head.
		>> Line 20 - Use to specify if simulation is spin-up simulation or main simualtion.
		>> Line 21 - 104: These are a pair of x and y indices use to specify the location of piezometer/monitoring to extract time series water table depth for that location.
		
Further detail regarding the input files for the subsurface model (DIgiBog Hydro) readers can refer to the DigiBog Hydro User Manual.
Baird, A. J., Gill, P., & Young, D. (2020). DigiBog Hydro User Manual. https://water.leeds.ac.uk/wp-content/uploads/sites/36/2020/12/DigiBog_Hydro_user_manual_v1_FINAL.pdf
