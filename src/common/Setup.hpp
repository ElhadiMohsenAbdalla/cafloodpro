/*
    
Copyright (c) 2024 Centre for Water Systems,
                   University of Exeter

This file is part of cafloodpro.

cafloodpro is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <http://www.gnu.org/licenses/>
*/

#ifndef _SETUP_HPP_
#define _SETUP_HPP_


//! \file Setup.hpp
//!  Contains the structure with the main setup for the CA2D model.
//! \author Michele Guidolin, University of Exeter, 
//! contact: a.s.chen [at] exeter.ac.uk
//! \date 2024-05

#include"BaseTypes.hpp"
#include<string>
#include<vector>
#include "ArgsData.hpp"


//! Structure with the data that define the main variables used to
//! execute the CA2D model. 

enum class CouplingMode
{
    CAFLOOD_MASTER,
    LOOSE,
    SWMM_MASTER,
    DYNAMIC
};
enum class SwmmVersion
{
    SWMM5,
    SWMM6
};

//! How water is returned from the sewer to the surface.
enum class ExchangeLaw
{
    //! One signed law. Direction is set by the sign of
    //!   dH = (surface water elevation) - (node head)
    //! Flooding is determined by dH, NOT by the sewer model's flooding
    //! routine. Requires a large SURCHARGE DEPTH on every coupled junction
    //! in the .inp, otherwise the node head is capped at the rim and the
    //! return branch can never trigger.
    SIGNED,

    //! Pre-2026 behaviour: drainage only, with water returned from the
    //! sewer model's own flooding accounting. Regression use.
    LEGACY_OVERFLOW
};

//! One row of the 'WQ Pollutants CSV' table.
struct PollutantSpec
{
    std::string name;          //!< Must match a [POLLUTANTS] name in the .inp
    std::string units;         //!< Informational
    double      k_decay  = 0.0;//!< 1/d, first-order decay
    double      kd       = 0.0;//!< mL/g, solid-liquid partitioning
    double      w_s      = 0.0;//!< m/d, settling velocity (signed; <0 rises)
    double      tau_crit = 0.0;//!< N/m2, critical shear for resuspension
};

//! One row of the 'Node Coupling CSV' table. Unset fields keep the global
//! default from the setup file.
struct NodeCouplingOverride
{
    std::string node_id;
    double cd           = -1.0;   //!< <0 -> not specified
    double co           = -1.0;
    double cd_up        = -1.0;
    double co_up        = -1.0;
    double inlet_area   = -9999.0;//!< sentinel: <=0 is MEANINGFUL here
    double outlet_area  = -9999.0;
    double manhole_area = -1.0;
    double crest_length = -1.0;
    int    flap_gate    = -1;     //!< <0 -> not specified
};

struct Setup
{	
  bool loadSpatialRainDense;


	//bool hotStart = false;
	bool hotStart;
    std::string startingDepthFileName;

	//CA::AsciiGrid<CA::Real>* startingDepths = NULL;
	CA::AsciiGrid<CA::Real>* startingDepths;

	//bool addHeights = false;
	bool addHeights;
	//std::vector<double> addedHeight;
  std::vector<CA::Real> addedHeight;
	CA::AsciiGrid<CA::State>* heightAdjustmentMap;

	// array of band values, used to produce the banded output
	//double* bands;
  CA::Real* bands;
	unsigned int numberOfBands;

	//bool finalDepthsBandedOutput = false;
	//bool maxDepthsBandedOutput = false;
	//bool velsBandedOutput = false;
	bool finalDepthsBandedOutput;
	bool maxDepthsBandedOutput;
	bool velsBandedOutput;
	////bool MaxDepthsBandedOutput = false;

	
	//std::string finalDepthsBandedOutputName = "FinalDepthsBanded";
	std::string finalDepthsBandedOutputName;

  //  --- SIMULATION  --- 
  std::vector<CA::Unsigned> sim_version; 
  std::string    sim_name;	//!< Name of the simulation. 
  std::string    short_name;	//!< Short name used as base for output files. 
  std::string    preproc_name;	//!< Name used as base for the pre-processed files.
  MODEL::Type    model_type;	//!< The model used in the simulation

  //bool loadTerrain = true;
  bool loadTerrain;

  //bool loadRoughnesses = true;
  bool loadRoughnesses;

  //bool loadSpatialInfiltrations = true;
  bool loadSpatialInfiltrations;

  //bool loadSpatialRain = true;
  bool loadSpatialRain;

  //std::string timeGridName = "TimeGrid";
  std::string timeGridName;
  CA::AsciiGrid<CA::Real> eg;

  //CA::AsciiGrid<CA::Real> eg;

  //bool timeGridOut = false;
  bool timeGridOut;
  CA::Real thresholdDepth;

  CouplingMode coupling_mode;

  double swmm_interval;

  double Q_trigger;
  double Q_release;
  double V_release;

  double minActiveTime;


//#ifdef CAAPI_GDAL_OPTION

  //std::string gdalDriverName;
  //std::string geoCS;

//#endif

Setup() :
    hotStart(false),
    startingDepths(NULL),
    addHeights(false),
    finalDepthsBandedOutput(false),
    maxDepthsBandedOutput(false),
    velsBandedOutput(false),
    finalDepthsBandedOutputName("FinalDepthsBanded"),
    loadTerrain(true),
    loadRoughnesses(true),
    loadSpatialInfiltrations(true),
    loadSpatialRain(true),
    timeGridName("TimeGrid"),
    timeGridOut(false),

    coupling_mode(CouplingMode::CAFLOOD_MASTER),
    swmm_interval(1.0),
    Q_trigger(0.001),
    Q_release(0.0001),
    V_release(1.0),
    minActiveTime(300.0),

    strough_files(),
    strain_files(),
    stinf_files(),
    rainevent_files(),
    wlevent_files(),
    inflowevent_files(),
    timeplot_files(),
    rastergrid_files(),
    rainSpatialDense_files(),
    startingDepthFileName(""),
    loadSpatialRainDense(true),
    rainNetCDF(false)
{
}

  //  --- TIME VALUES  ---  
  CA::Real      time_start;	//!< Starting time of the simulation (seconds). 
  CA::Real      time_end;	//!< Ending time of the simulation (seconds). 
  CA::Real      time_maxdt;	//!< The initial and maximum time step.
  CA::Real      time_mindt;	//!< The minimum time step.
  CA::Real      time_updatedt;	//!< The time step to update the time step.
  CA::Real      time_alpha;	//!< The proportion of adaptive time step taken. 
  CA::Unsigned  time_maxiters;	//!< The maximum number of iterations. 

  //  --- SIMULATION PARAMETERS ---
  CA::Real      roughness_global; //!< Global default value.  
  CA::Real      infrate_global;   //!< Global default value (mm/hr).  
  CA::Real      tolerance;	  //!< The water difference between cell that can be ignored.
  CA::Real      ignore_wd;	  //!< The water depth that can be ignored.
  CA::Real      tol_slope;	  //!< The slope difference (in %) between cell used to compute dt.
  
  //! The elevation of boundary cell, a high value represent a CLOSED
  //! boundary a low value represents an OPEN boundary.
  CA::Real      boundary_elv;	   

  //  --- PROJECTION PARAMETER ---  
  bool          latlong;	//!< If true various raster file use Latitude/Longitude degrees values.

  //  --- ELEVATION  ---  
  //! ARC/INFO ASCII GRID format file with the specific
  //! elavation value for each cell and the no data value.
  std::string   elevation_ASCII;

  /// --- RAIN SPATIAL DENSE ---    
  //! This list must contains at least two files (in this order) that are used
  //! to create the spatial varying height adjustments:
  //! 1) CSV file with the times value sequence.  
  //! 2) ARC/INFO ASCII GRID map containing the rain values for each time provided in 1).
  std::vector<std::string> rainSpatialDense_files;

  bool rainNetCDF;

  /// --- SPATIAL HEIGH ADJUSTMENT ---    
  //! This list must contains two files (in this order) that are used
  //! to create the spatial varying height adjustments:
  //! 1) ARC/INFO ASCII GRID map containing the indices.
  //! 2) CSV file with the roughness value sequence at various indices.  
  std::vector<std::string> heighAdjustmentMap_files;
 
  /// --- SPATIAL/TEMPORAL ROUGHNESS ---    
  //! This list must contains two files (in this order) that are used
  //! to create the spatial/temporal varying roughness:
  //! 1) ARC/INFO ASCII GRID map containing the indices.
  //! 2) CSV file with the roughness value/time sequence at various indices.  
  //! \attention The model can work with only one single spatial roughness.
  std::vector<std::string> strough_files;    

  /// --- SPATIAL/TEMPORAL RAIN ---    
  //! This list must contains two files (in this order) that are used
  //! to create the spatial/temporal varying rain:
  //! 1) ARC/INFO ASCII GRID map containing the indices.
  //! 2) CSV file with the rain value/time sequence at various indices.  
  std::vector<std::string> strain_files;    

  /// --- SPATIAL/TEMPORAL INFILTRATION ---    
  //! This list must contains two files (in this order) that are used
  //! to create the spatial/temporal varying infiltration:
  //! 1) ARC/INFO ASCII GRID map containing the indices.
  //! 2) CSV file with the infitration value/time sequence at various indices.  
  std::vector<std::string> stinf_files;    

  //  --- RAIN EVENT  ---  
  //! CSV file(s) with the configuration of the rain event(s) to add
  //! into the grid.
  std::vector<std::string> rainevent_files;

  //  --- WATER LEVEL EVENT  ---  
  //! CSV file(s) with the configuration of the water level event(s)
  //! to add into the grid.
  std::vector<std::string> wlevent_files;

  //  --- INFLOW EVENT  ---  
  //! CSV file(s) with the configuration of the inflow event(s)
  //! to add into the grid.
  std::vector<std::string> inflowevent_files;
  
  //  --- TIMEPLOT  ---  
  //! CSV file(s) with the configuration of the time plot(s) to
  //! produce, i.e. the value of a physical variable (WD,WL,VEL) at
  //! specific time and location.
  std::vector<std::string> timeplot_files;

  //  --- RASTERS  ---  
  //! CSV file(s) with the configuration of the raster grid(s) to
  //! produce, i.e. the grid value of a physical variable (WD,WL,VEL) at
  //! specific time.
  std::vector<std::string> rastergrid_files;

  //  --- OUTPUT  ---  
  bool output_console;		//!< If true output info into console.
  CA::Real output_period;	//!< The period to ouput in seconds.
  bool output_computation;	//!< If true ouput computation time.
  bool terrain_info;		//!< If true print terrain info, like slope.
  bool ts_plot;                 //!< If true create a file that plot the time step.
  
  //  --- CHEKS  ---
  bool check_vols;		//!< If true compute the various input/ouput volumes. 

  //  --- REMOVE  ---
  bool remove_data;		//!< If true remove the data created by the model (no pre-proc).
  bool remove_prec_data;	//!< If true remove the data created by the pre-proces

  // ---  RASTER OUTPUT ---
  bool     rast_vel_as_vect;	//!< If true output the velocity raster as a vector field.  
  CA::Real rast_wd_tol;		//!< Ignore cell in raster that are lower than this tolerance.
  bool     rast_boundary;	//!< If true output the value of boundary cell. 
  int      rast_places;		//!< The number of decimal places after the comma.

  // ---  PEAK UPDATE ---
  bool  update_peak_dt;	        //!< If true update the peak at every time step. Default false.

  // --- OPTIMISATIONS ---
  bool     expand_domain;	//!< If true expand the computational domain when needed.
  bool     ignore_upstream;     //!< If true ignore upstream cells.
  CA::Real upstream_reduction;	//!< The amount of elevation to reduce
  bool     decompose_domain;	//!< If true decompose the domain in smaller boxes.
  CA::Real decompose_eff;       //!< The efficiency of the decomposition.


  // --- SWMM coupling ---- 
  bool    include_swmm; //!< If true the CAflood model will be couled with a drainge model of SWMM
  std::string   swmm_inp_file; //!< name of the SWMM inp file. must be located in the input directory folder. 
                                // The swmm netowrk must have the same coordinate systems as the grid netowrk
  double swmm_footprint_radius; // Radius arund the nodes to define the exchnage zones 
  double k_in; // m^2/s
  SwmmVersion swmm_version; // SWMM version to use.

  // --- Surface <-> sewer exchange -------------------------------------
  // Bound by SetupSchema.hpp. Add new parameters there, not to the
  // if-chain in Setup.cpp. All have defaults, so the setup file only needs
  // to list what differs.
  //
  // NOTE: the coupling interval is swmm_interval, above. The setup file
  // accepts either 'SWMM Interval' (historical) or 'Coupling Period'.

  ExchangeLaw exchange_law       = ExchangeLaw::SIGNED;
  double exchange_deadband       = 0.001;  //!< m
  double max_drain_frac          = 0.5;    //!< -
  double max_surcharge_frac      = 0.5;    //!< -
  double max_release_depth_step  = 0.05;   //!< m per surface step, legacy return

  //! Fraction of the head-equalising volume one step may exchange, in
  //! either direction. 0.5 = at most half way to dH = 0, so the exchange
  //! cannot overshoot and flip sign. 0 disables (pre-2026 behaviour).
  double head_eq_factor          = 0.5;    //!< -

  //! Local time stepping on the exchange term. The exchange is a source, so
  //! it can be advanced on its own sub-step with no treatment of the cell
  //! faces and no interface flux accounting. OFF reproduces the previous
  //! arithmetic exactly, which is what makes an A/B timing run meaningful.
  bool   exchange_substepping    = false;
  //! Upper bound on the sub-step count per node per surface step. Stored as
  //! a double because the setup schema has no integer table; cast on use.
  double max_exchange_substeps   = 32.0;   //!< -

  //! Largest depth change (m) one surface step may impose on a node cell
  //! through the exchange, either direction. <=0 disables. This is the
  //! control over what the coupling costs in run time: the exchange reaches
  //! the adaptive step only through the local gradient the depth change
  //! creates. 0.01 holds the induced velocity near 0.9 m/s on EAT8a.
  double max_exchange_depth_step = 0.0;    //!< m per surface step

  bool   block_drain_flooding    = true;   //!< flooding node takes no inflow
  //! Interpolate the SWMM node head across the coupling window rather than
  //! holding it at the value of the last update of the sewer model.
  bool   interpolate_node_head   = false;

  // Default node coupling geometry; per-node overrides via node_coupling_file.
  double cd_default              = 0.5;    //!< -   weir,    surface -> sewer
  double co_default              = 0.6;    //!< -   orifice, surface -> sewer
  double cd_up_default           = 0.5;    //!< -   weir,    sewer -> surface
  double co_up_default           = 0.6;    //!< -   orifice, sewer -> surface
  double inlet_area_default      = 0.0491; //!< m2  ONE 250 mm gully
  double outlet_area_default     = 0.0;    //!< m2  0 -> use manhole area
  double manhole_area_default    = 0.785;  //!< m2
  double crest_length_default    = 0.0;    //!< m   <=0 -> from manhole area

  std::string node_coupling_file;          //!< optional per-node table
  std::vector<NodeCouplingOverride> node_coupling;

  // --- Water quality ---------------------------------------------------
  bool        include_wq = false;
  std::string wq_pollutants_file;
  std::vector<PollutantSpec> wq_pollutants;

};







//! Initialise the setup structure usign a CSV file. 
//! Each row represents a new "variable" where the 
//! first column is the name of the element 
//! and the following columns have the multiple/single values.
//! \attention The order of elements is not important.
//! \param[in]  filename This is the file where the data is read.
//! \param[out] setup    The structure containing the read data.
//! \return A non zero value if there was an error.
int initSetupFromCSV(const std::string& filename, Setup& setup);


//! Read the per-node coupling override table (header row + one row per node).
//! Recognised columns, all optional:
//!   Node, Cd, Co, CdUp, CoUp, InletArea, OutletArea, ManholeArea,
//!   CrestLength, FlapGate
//! \return non-zero on error.
int initNodeCouplingFromCSV(const std::string& filename,
                            std::vector<NodeCouplingOverride>& out);


//! Read the pollutant table (header row + one row per species).
//! Recognised columns: Name, Units, k_decay, Kd, w_s, tau_crit
//! \return non-zero on error.
int initPollutantsFromCSV(const std::string& filename,
                          std::vector<PollutantSpec>& out);


#endif
