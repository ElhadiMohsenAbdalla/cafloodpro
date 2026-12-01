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


//! \file Setup.cpp
//! contact: a.s.chen [at] exeter.ac.uk
//! \date 2024-05


#include"ArgsData.hpp"
#include"Setup.hpp"
#include"SetupSchema.hpp"
#include"Utilities.hpp"
#include<sstream>
#include<algorithm>
#include<iostream>
#include<fstream>


// Initialise the setup structure usign a CSV file. 
int initSetupFromCSV(const std::string& filename, Setup& setup)
{
  // Default values
  setup.sim_name           ="Sim";
  setup.short_name         ="sim";
  setup.preproc_name       = "";
  setup.model_type         = MODEL::WCA2Dv2; // default.

  setup.roughness_global   = 0.01;
  setup.infrate_global     = 0.0;

  setup.tolerance          = 0.001;
  setup.tol_slope          = 0.1;
  setup.ignore_wd          = 0.001;

  setup.output_console     = false ;
  setup.terrain_info       = false ;
  setup.ts_plot            = false ;
  setup.output_period      = 300   ;
  setup.output_computation = false ;
  setup.check_vols         = false ;
  setup.remove_data        = true ;
  setup.remove_prec_data   = true ;
  setup.rast_vel_as_vect   = true ;


//#ifdef CAAPI_GDAL_OPTION

  //setup.gdalDriverName = "";
  //setup.geoCS = "";

//#endif


  //!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  //setup.rast_wd_tol        = 0.01 ;
  setup.rast_wd_tol        = 0.0;

  setup.rast_boundary      = false;
  setup.rast_places        = 6;
  setup.update_peak_dt     = false;
  setup.expand_domain      = false;
  setup.ignore_upstream    = false;
  setup.upstream_reduction = 1.0;
  setup.decompose_domain   = false;
  setup.decompose_eff      = 0.5;
 
  setup.latlong            = false;


  //!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  // SWMM 
  setup.include_swmm       = false; 
  setup.k_in               = 0.00001; // m^2/s
  setup.swmm_version = SwmmVersion::SWMM5;
  setup.swmm_footprint_radius = 40;

  
  setup.coupling_mode = CouplingMode::CAFLOOD_MASTER;
  setup.swmm_interval = 1.0;

  setup.Q_trigger = 0.001;
  setup.Q_release = 0.0001;
  setup.V_release = 1.0;
  setup.minActiveTime = 300.0;


  // Read values
  std::ifstream ifile(filename.c_str());
  
  if(!ifile)
  {
    std::cerr<<"Error opening CSV file: "<<filename<<std::endl;
    return 1;
  }
  
  // Parse the file line by line until the end of file 
  // and retrieve the tokens of each line.
  while(!ifile.eof())
  {
    // If true the token was identified;
    bool found_tok = false;

    std::vector<std::string> tokens( CA::getLineTokens(ifile, ',') );
    
    // If the tokens vector is empty we reached the eof or an
    // empty line... continue.
    if(tokens.empty())
      continue;

    // Comment line.
    {
      const std::string first = setup_schema::trim(tokens[0]);
      if(first.empty() || first[0] == '#')
        continue;
    }

    // Schema-bound keys. Add NEW parameters to the tables in
    // SetupSchema.hpp rather than to the if-chain below.
    {
      bool parse_error = false;
      if(setup_schema::bind(tokens, setup, parse_error))
      {
        if(parse_error)
          return 1;
        found_tok = true;
      }
    }

	/*
#ifdef CAAPI_GDAL_OPTION

	if (CA::compareCaseInsensitive("GDAL Driver", tokens[0], true))
	{
		std::string str;
		READ_TOKEN(found_tok, str, tokens[1], tokens[0]);

		setup.gdalDriverName = CA::trimToken(str);
	}

	if (CA::compareCaseInsensitive("GDAL Geo CS", tokens[0], true))
	{
		std::string str;
		READ_TOKEN(found_tok, str, tokens[1], tokens[0]);

		setup.geoCS = CA::trimToken(str);
	}


#endif
*/

    if(CA::compareCaseInsensitive("Simulation Name",tokens[0],true))
    {
      std::string str;
      READ_TOKEN(found_tok,str,tokens[1],tokens[0]);

      setup.sim_name = CA::trimToken(str);
    }

    if(CA::compareCaseInsensitive("Short Name",tokens[0],true))
    {
      std::string str;
      READ_TOKEN(found_tok,str,tokens[1],tokens[0]);

      setup.short_name = CA::trimToken(str);
    }

    if(CA::compareCaseInsensitive("Pre-proc Name",tokens[0],true))
    {
      std::string str;
      READ_TOKEN(found_tok,str,tokens[1],tokens[0]);

      setup.preproc_name = CA::trimToken(str);
    }

    if(CA::compareCaseInsensitive("Version",tokens[0],true))
    {
      found_tok=true;
      for (size_t i=1; i<tokens.size(); ++i)
      {
	CA::Unsigned value;
	READ_TOKEN(found_tok,value,tokens[i],tokens[0]);

	setup.sim_version.push_back(value);
      }
    }

    if(CA::compareCaseInsensitive("Model Type",tokens[0],true))
      READ_TOKEN(found_tok,setup.model_type,tokens[1],tokens[0]);


    if(CA::compareCaseInsensitive("Time Start",tokens[0],true))
      READ_TOKEN(found_tok,setup.time_start,tokens[1],tokens[0]);

    if(CA::compareCaseInsensitive("Time End",tokens[0],true))
      READ_TOKEN(found_tok,setup.time_end,tokens[1],tokens[0]);

    if(CA::compareCaseInsensitive("Max DT",tokens[0],true))
      READ_TOKEN(found_tok,setup.time_maxdt,tokens[1],tokens[0]);

    if(CA::compareCaseInsensitive("Min DT",tokens[0],true))
      READ_TOKEN(found_tok,setup.time_mindt,tokens[1],tokens[0]);

    if(CA::compareCaseInsensitive("Update DT",tokens[0],true))
      READ_TOKEN(found_tok,setup.time_updatedt,tokens[1],tokens[0]);

    if(CA::compareCaseInsensitive("Alpha",tokens[0],true))
      READ_TOKEN(found_tok,setup.time_alpha,tokens[1],tokens[0]);

    if(CA::compareCaseInsensitive("Max Iter",tokens[0],true))
      READ_TOKEN(found_tok,setup.time_maxiters,tokens[1],tokens[0]);

    if(CA::compareCaseInsensitive("Roughness Global",tokens[0],true))
      READ_TOKEN(found_tok,setup.roughness_global,tokens[1],tokens[0]);

    if(CA::compareCaseInsensitive("Infiltration Global",tokens[0],true))
      READ_TOKEN(found_tok,setup.infrate_global,tokens[1],tokens[0]);

    if(CA::compareCaseInsensitive("Tolerance",tokens[0],true))
      READ_TOKEN(found_tok,setup.tolerance,tokens[1],tokens[0]);

    if(CA::compareCaseInsensitive("Slope Tol",tokens[0],true))
    {
      // Attention the tollerance must be passed in percentile.
      std::string str = CA::trimToken(tokens[1]);
      READ_TOKEN(found_tok,setup.tol_slope,str,tokens[0]);
    }

    if(CA::compareCaseInsensitive("Ignore WD",tokens[0],true))
      READ_TOKEN(found_tok,setup.ignore_wd,tokens[1],tokens[0]);


    if(CA::compareCaseInsensitive("Boundary Ele",tokens[0],true))
      READ_TOKEN(found_tok,setup.boundary_elv,tokens[1],tokens[0]);

    if(CA::compareCaseInsensitive("Geographic Coordinate",tokens[0],true))
    {
      std::string str = CA::trimToken(tokens[1]);
      READ_TOKEN(found_tok,setup.latlong,str,tokens[0]);
    }

    if(CA::compareCaseInsensitive("Elevation ASCII",tokens[0],true))
    {
      std::string str;
      READ_TOKEN(found_tok,str,tokens[1],tokens[0]);
      
      setup.elevation_ASCII = CA::trimToken(str);
    }

    // Include SWMM or not -------------------------------

    if(CA::compareCaseInsensitive("Include SWMM",tokens[0],true))
    {
      std::string str = CA::trimToken(tokens[1]);
      READ_TOKEN(found_tok,setup.include_swmm,str,tokens[0]);
    }


   if (CA::compareCaseInsensitive("Coupling Mode", tokens[0], true))
    {
        std::string str = CA::trimToken(tokens[1]);

        if (str == "CAFLOOD_MASTER")
            setup.coupling_mode = CouplingMode::CAFLOOD_MASTER;
        else if (str == "LOOSE")
            setup.coupling_mode = CouplingMode::LOOSE;
        else if (str == "SWMM_MASTER")
            setup.coupling_mode = CouplingMode::SWMM_MASTER;
        else if (str == "DYNAMIC")
            setup.coupling_mode = CouplingMode::DYNAMIC;

        found_tok = true;  
    }

        
  
  if (CA::compareCaseInsensitive("SWMM Interval", tokens[0], true))
      READ_TOKEN(found_tok,setup.swmm_interval,tokens[1],tokens[0]);      


  if (CA::compareCaseInsensitive("Q Trigger", tokens[0], true))
    READ_TOKEN(found_tok, setup.Q_trigger, tokens[1], tokens[0]);

  if (CA::compareCaseInsensitive("V Release", tokens[0], true))
      READ_TOKEN(found_tok, setup.V_release, tokens[1], tokens[0]);

  if (CA::compareCaseInsensitive("Min Active Time", tokens[0], true))
      READ_TOKEN(found_tok, setup.minActiveTime, tokens[1], tokens[0]);

  if (CA::compareCaseInsensitive("Q Release", tokens[0], true))
      READ_TOKEN(found_tok, setup.Q_release, tokens[1], tokens[0]);


    // SWMM inp file -------------------------------
    

     if(CA::compareCaseInsensitive("SWMM inp file",tokens[0],true))
    {
      std::string str;
      READ_TOKEN(found_tok,str,tokens[1],tokens[0]);
      
      setup.swmm_inp_file = CA::trimToken(str);
      
    }


    if(CA::compareCaseInsensitive("Junction footprint",tokens[0],true))
      READ_TOKEN(found_tok,setup.swmm_footprint_radius,tokens[1],tokens[0]);

    if(CA::compareCaseInsensitive("Junction inlet coefficient",tokens[0],true))
      READ_TOKEN(found_tok,setup.k_in,tokens[1],tokens[0]);


    if(CA::compareCaseInsensitive("SWMM Version",tokens[0],true))
      {
          std::string str = CA::trimToken(tokens[1]);

          if (CA::compareCaseInsensitive(str, "SWMM5"))
          {
              setup.swmm_version = SwmmVersion::SWMM5;
          }
          else if (CA::compareCaseInsensitive(str, "SWMM6") ||
                  CA::compareCaseInsensitive(str, "OpenSWMM6"))
          {
              setup.swmm_version = SwmmVersion::SWMM6;
          }
          else
          {
              std::cerr
                  << "Unknown SWMM Version: "
                  << str
                  << std::endl;

              return 1;
          }

          found_tok = true;
      }

    



    // End of SWMM setup -----------------------------------------------

    if (CA::compareCaseInsensitive("Initial Water Depths", tokens[0], true))
    {
        std::string str;
        READ_TOKEN(found_tok, str, tokens[1], tokens[0]);

        setup.startingDepthFileName = CA::trimToken(str);
        
    }

	if (CA::compareCaseInsensitive("Spatial Height Adjustments", tokens[0], true))
	{
		found_tok = true;
		for (size_t i = 1; i<tokens.size(); ++i)
		{
			std::string str;
			READ_TOKEN(found_tok, str, tokens[i], tokens[0]);

			setup.heighAdjustmentMap_files.push_back(CA::trimToken(str));
		}
	}

    if (CA::compareCaseInsensitive("Rain Dense Spatial Temp", tokens[0], true))
    {
        found_tok = true;

#ifdef CAAPI_NETCDF_OPTION
        setup.rainNetCDF = true;
#endif
        for (size_t i = 1; i < tokens.size(); ++i)
        {
            std::string str;
            READ_TOKEN(found_tok, str, tokens[i], tokens[0]);

            setup.rainSpatialDense_files.push_back(CA::trimToken(str));
        }
    }

    /*
#ifdef CAAPI_NETCDF_OPTION

    if (CA::compareCaseInsensitive("Rain NetCDF", tokens[0], true))
    {

        setup.rainNetCDF = true;

        found_tok = true;
        for (size_t i = 1; i < tokens.size(); ++i)
        {
            std::string str;
            READ_TOKEN(found_tok, str, tokens[i], tokens[0]);

            setup.rainSpatialDense_files.push_back(CA::trimToken(str));
        }


    }


#endif
    */

    if(CA::compareCaseInsensitive("Roughness Spatial Temp",tokens[0],true))
    {
      found_tok=true;
      for (size_t i=1; i<tokens.size(); ++i)
      {
	std::string str;
	READ_TOKEN(found_tok,str,tokens[i],tokens[0]);

	setup.strough_files.push_back(CA::trimToken(str));
      }
    }

    if(CA::compareCaseInsensitive("Rain Spatial Temp",tokens[0],true))
    {
      found_tok=true;
      for (size_t i=1; i<tokens.size(); ++i)
      {
	std::string str;
	READ_TOKEN(found_tok,str,tokens[i],tokens[0]);

	setup.strain_files.push_back(CA::trimToken(str));
      }
    }

    if(CA::compareCaseInsensitive("Infiltration Spatial Temp",tokens[0],true))
    {
      found_tok=true;
      for (size_t i=1; i<tokens.size(); ++i)
      {
	std::string str;
	READ_TOKEN(found_tok,str,tokens[i],tokens[0]);

	setup.stinf_files.push_back(CA::trimToken(str));
      }
    }

    if(CA::compareCaseInsensitive("Rain Event CSV",tokens[0],true))
    {
      found_tok=true;
      for (size_t i=1; i<tokens.size(); ++i)
      {
	std::string str;
	READ_TOKEN(found_tok,str,tokens[i],tokens[0]);

	setup.rainevent_files.push_back(CA::trimToken(str));
      }
    }

    if(CA::compareCaseInsensitive("Water Level Event CSV",tokens[0],true))
    {
      found_tok=true;
      for (size_t i=1; i<tokens.size(); ++i)
      {
	std::string str;
	READ_TOKEN(found_tok,str,tokens[i],tokens[0]);

	setup.wlevent_files.push_back(CA::trimToken(str));
      }
    }

    if(CA::compareCaseInsensitive("Inflow Event CSV",tokens[0],true))
    {
      found_tok=true;
      for (size_t i=1; i<tokens.size(); ++i)
      {
	std::string str;
	READ_TOKEN(found_tok,str,tokens[i],tokens[0]);

	setup.inflowevent_files.push_back(CA::trimToken(str));
      }
    }

    if(CA::compareCaseInsensitive("Time Plot CSV",tokens[0],true))
    {
      found_tok=true;
      for (size_t i=1; i<tokens.size(); ++i)
      {
	std::string str;
	READ_TOKEN(found_tok,str,tokens[i],tokens[0]);

	setup.timeplot_files.push_back(CA::trimToken(str));
      }
    }

    if(CA::compareCaseInsensitive("Raster Grid CSV",tokens[0],true))
    {
      found_tok=true;
      for (size_t i=1; i<tokens.size(); ++i)
      {
	std::string str;
	READ_TOKEN(found_tok,str,tokens[i],tokens[0]);

	setup.rastergrid_files.push_back(CA::trimToken(str));
      }
    }

    if(CA::compareCaseInsensitive("Output Console",tokens[0],true))
    {
      std::string str = CA::trimToken(tokens[1]);
      READ_TOKEN(found_tok,setup.output_console,str,tokens[0]);
    }

    if(CA::compareCaseInsensitive("Output Period",tokens[0],true))
      READ_TOKEN(found_tok,setup.output_period,tokens[1],tokens[0]);

    if(CA::compareCaseInsensitive("Terrain Info",tokens[0],true))
    {
      std::string str = CA::trimToken(tokens[1]);
      READ_TOKEN(found_tok,setup.terrain_info,str,tokens[0]);
    }

    if(CA::compareCaseInsensitive("TS Plot",tokens[0],true))
    {
      std::string str = CA::trimToken(tokens[1]);
      READ_TOKEN(found_tok,setup.ts_plot,str,tokens[0]);
    }
    
    if(CA::compareCaseInsensitive("Output Computation Time",tokens[0],true))
    {
      std::string str = CA::trimToken(tokens[1]);
      READ_TOKEN(found_tok,setup.output_computation,str,tokens[0]);
    }

    if(CA::compareCaseInsensitive("Check Volumes",tokens[0],true))
    {
      std::string str = CA::trimToken(tokens[1]);
      READ_TOKEN(found_tok,setup.check_vols,str,tokens[0]);
    }

    if(CA::compareCaseInsensitive("Remove Proc Data",tokens[0],true))
    {
      std::string str = CA::trimToken(tokens[1]);
      READ_TOKEN(found_tok,setup.remove_data,str,tokens[0]);
    }

    if(CA::compareCaseInsensitive("Remove Pre-Proc Data",tokens[0],true))
    {
      std::string str = CA::trimToken(tokens[1]);
      READ_TOKEN(found_tok,setup.remove_prec_data,str,tokens[0]);
    }

    if(CA::compareCaseInsensitive("Raster VEL Vector",tokens[0],true))
    {
      std::string str = CA::trimToken(tokens[1]);
      READ_TOKEN(found_tok,setup.rast_vel_as_vect,str,tokens[0]);
    }

    if(CA::compareCaseInsensitive("Raster WD Tol",tokens[0],true))
    {
      std::string str = CA::trimToken(tokens[1]);
      READ_TOKEN(found_tok,setup.rast_wd_tol,str,tokens[0]);
    }

    if(CA::compareCaseInsensitive("Raster Boundary",tokens[0],true))
    {
      std::string str = CA::trimToken(tokens[1]);
      READ_TOKEN(found_tok,setup.rast_boundary,str,tokens[0]);
    }

    if(CA::compareCaseInsensitive("Raster Decimal Places",tokens[0],true))
      READ_TOKEN(found_tok,setup.rast_places,tokens[1],tokens[0]);

    if(CA::compareCaseInsensitive("Update Peak Every DT",tokens[0],true))
    {
      std::string str = CA::trimToken(tokens[1]);
      READ_TOKEN(found_tok,setup.update_peak_dt,str,tokens[0]);
    }

    if(CA::compareCaseInsensitive("Expand Domain",tokens[0],true))
    {
      std::string str = CA::trimToken(tokens[1]);
      READ_TOKEN(found_tok,setup.expand_domain,str,tokens[0]);
    }

    if(CA::compareCaseInsensitive("Ignore Upstream",tokens[0],true))
    {
      std::string str = CA::trimToken(tokens[1]);
      READ_TOKEN(found_tok,setup.ignore_upstream,str,tokens[0]);
    }

    if(CA::compareCaseInsensitive("Upstream Reduction",tokens[0],true))
      READ_TOKEN(found_tok,setup.upstream_reduction,tokens[1],tokens[0]);

    if(CA::compareCaseInsensitive("Domain Decomp",tokens[0],true))
    {
      std::string str = CA::trimToken(tokens[1]);
      READ_TOKEN(found_tok,setup.decompose_domain,str,tokens[0]);
    }

    if(CA::compareCaseInsensitive("Decomposition Eff",tokens[0],true))
      READ_TOKEN(found_tok,setup.decompose_eff,tokens[1],tokens[0]);

    // If the token was not identified stop!
    if(!found_tok)
    {
      std::cerr<<"Element '"<<CA::trimToken(tokens[0])<<"' not identified"<<std::endl;
      setup_schema::suggest(tokens[0]);
      return 1;
    }
  }

  // The updatedt cannot be more than 60 seconds.
  setup.time_updatedt = std::min(static_cast<CA::Real>(60.0),setup.time_updatedt);

  // The maximum dt cannot be more than update dt.
  setup.time_maxdt = std::min(setup.time_maxdt,setup.time_updatedt);

  // The end time must be a multiple of updatedt.
  // Get the reminder
  CA::Real r = std::fmod(setup.time_end, setup.time_updatedt);
  if(r>0.0)
    setup.time_end += setup.time_updatedt - r;
  
  // Check that there enough value for spatial/temporal roughness.
  if(setup.strough_files.size()>0 && setup.strough_files.size()!=2)
  {
    std::cerr<<"Spatial Temporal Roughness must contains two elements"<<std::endl;
    return 1;
  }

  // Check that there enough value for spatial/temporal rain.
  if(setup.strain_files.size()>0 && setup.strain_files.size()!=2)
  {
    std::cerr<<"Spatial Temporal Rain must contains two elements"<<std::endl;
    return 1;
  }

  // Check that there enough value for spatial/temporal infiltration.
  if(setup.stinf_files.size()>0 && setup.stinf_files.size()!=2)
  {
    std::cerr<<"Spatial Temporal Infiltration must contains two elements"<<std::endl;
    return 1;
  }

  // check that there are enough values,and for time being, not too many either, i.e. none or 2, for spatial height adjustments
  if (setup.heighAdjustmentMap_files.size()>0 && setup.heighAdjustmentMap_files.size() != 2)
  {
	  std::cerr << "Spatial Height Adjustment must contains two elements" << std::endl;
	  return 1;
  }


  // If the preproc base name is empty use the simulation short name.
  if(setup.preproc_name.empty())
    setup.preproc_name = setup.short_name;

  // The coupling interval must not be shorter than is useful, and must be
  // positive: the controller divides by it.
  if(setup.swmm_interval <= 0.0)
  {
    std::cerr<<"Coupling Period (SWMM Interval) must be > 0"<<std::endl;
    return 1;
  }

  // ---------------------------------------------------------------------
  // Referenced tables. Paths are relative to the directory holding the
  // setup file, matching the other '... CSV' keys.
  // ---------------------------------------------------------------------
  std::string dir;
  {
    const std::size_t slash = filename.find_last_of("/\\");
    if(slash != std::string::npos)
      dir = filename.substr(0, slash + 1);
  }

  if(!setup.node_coupling_file.empty())
  {
    if(initNodeCouplingFromCSV(dir + setup.node_coupling_file,
                               setup.node_coupling) != 0)
    {
      std::cerr<<"Error reading Node Coupling CSV: "
               <<dir + setup.node_coupling_file<<std::endl;
      return 1;
    }
  }

  if(setup.include_wq)
  {
    if(setup.wq_pollutants_file.empty())
    {
      std::cerr<<"Include WQ is true but no 'WQ Pollutants CSV' was given"
               <<std::endl;
      return 1;
    }
    if(initPollutantsFromCSV(dir + setup.wq_pollutants_file,
                             setup.wq_pollutants) != 0)
    {
      std::cerr<<"Error reading WQ Pollutants CSV: "
               <<dir + setup.wq_pollutants_file<<std::endl;
      return 1;
    }
  }

  return 0;
}


// ---------------------------------------------------------------------------
// Header-row table readers
//
// Scalars live in the setup file as key/value rows; anything with one row
// per object (node, pollutant) belongs here, so that the setup file stays
// short regardless of how many objects there are.
// ---------------------------------------------------------------------------

namespace {

//! Split one CSV line into trimmed fields.
//!
//! A '#' comments out the line ONLY when it is the first non-blank
//! character. Inline comments are deliberately not supported here, because
//! '#' is a legitimate character in a pollutant unit ("#/L").
std::vector<std::string> splitFields(std::string line)
{
  const std::size_t first = line.find_first_not_of(" \t\r\n");
  if(first == std::string::npos || line[first] == '#') line.clear();

  std::vector<std::string> out;
  std::istringstream is(line);
  std::string f;
  while(std::getline(is, f, ','))
    out.push_back(setup_schema::trim(f));
  return out;
}

//! Index of a column by name, or -1.
int columnIndex(const std::vector<std::string>& header, const char* name)
{
  for(std::size_t i = 0; i < header.size(); ++i)
    if(setup_schema::iequals(header[i], name))
      return static_cast<int>(i);
  return -1;
}

//! Read field 'col' of 'f' as a double, leaving 'dst' alone if absent/blank.
void readOptional(const std::vector<std::string>& f, int col, double& dst)
{
  if(col < 0 || col >= static_cast<int>(f.size()) || f[col].empty()) return;
  setup_schema::parseValue(f[col], dst);
}

void readOptional(const std::vector<std::string>& f, int col, int& dst)
{
  if(col < 0 || col >= static_cast<int>(f.size()) || f[col].empty()) return;
  setup_schema::parseValue(f[col], dst);
}

void readOptional(const std::vector<std::string>& f, int col, std::string& dst)
{
  if(col < 0 || col >= static_cast<int>(f.size())) return;
  dst = f[col];
}

//! Read the first non-blank, non-comment line as a header row.
bool readHeader(std::ifstream& in, std::vector<std::string>& header)
{
  std::string line;
  while(std::getline(in, line))
  {
    header = splitFields(line);
    if(!header.empty() && !header[0].empty())
      return true;
  }
  return false;
}

} // namespace


int initNodeCouplingFromCSV(const std::string& filename,
                            std::vector<NodeCouplingOverride>& out)
{
  out.clear();

  std::ifstream in(filename.c_str());
  if(!in)
  {
    std::cerr<<"Error opening file: "<<filename<<std::endl;
    return 1;
  }

  std::vector<std::string> header;
  if(!readHeader(in, header))
  {
    std::cerr<<"Node Coupling CSV has no header row"<<std::endl;
    return 1;
  }

  const int cNode  = columnIndex(header, "Node");
  if(cNode < 0)
  {
    std::cerr<<"Node Coupling CSV needs a 'Node' column"<<std::endl;
    return 1;
  }

  const int cCd    = columnIndex(header, "Cd");
  const int cCo    = columnIndex(header, "Co");
  const int cCdUp  = columnIndex(header, "CdUp");
  const int cCoUp  = columnIndex(header, "CoUp");
  const int cIn    = columnIndex(header, "InletArea");
  const int cOut   = columnIndex(header, "OutletArea");
  const int cMan   = columnIndex(header, "ManholeArea");
  const int cCrest = columnIndex(header, "CrestLength");
  const int cFlap  = columnIndex(header, "FlapGate");

  std::string line;
  while(std::getline(in, line))
  {
    const std::vector<std::string> f = splitFields(line);
    if(f.empty() || f[0].empty()) continue;

    NodeCouplingOverride n;
    readOptional(f, cNode,  n.node_id);
    if(n.node_id.empty()) continue;

    readOptional(f, cCd,    n.cd);
    readOptional(f, cCo,    n.co);
    readOptional(f, cCdUp,  n.cd_up);
    readOptional(f, cCoUp,  n.co_up);
    readOptional(f, cIn,    n.inlet_area);
    readOptional(f, cOut,   n.outlet_area);
    readOptional(f, cMan,   n.manhole_area);
    readOptional(f, cCrest, n.crest_length);
    readOptional(f, cFlap,  n.flap_gate);

    out.push_back(n);
  }

  return 0;
}


int initPollutantsFromCSV(const std::string& filename,
                          std::vector<PollutantSpec>& out)
{
  out.clear();

  std::ifstream in(filename.c_str());
  if(!in)
  {
    std::cerr<<"Error opening file: "<<filename<<std::endl;
    return 1;
  }

  std::vector<std::string> header;
  if(!readHeader(in, header))
  {
    std::cerr<<"WQ Pollutants CSV has no header row"<<std::endl;
    return 1;
  }

  const int cName = columnIndex(header, "Name");
  if(cName < 0)
  {
    std::cerr<<"WQ Pollutants CSV needs a 'Name' column"<<std::endl;
    return 1;
  }

  const int cUnits = columnIndex(header, "Units");
  const int cK     = columnIndex(header, "k_decay");
  const int cKd    = columnIndex(header, "Kd");
  const int cWs    = columnIndex(header, "w_s");
  const int cTau   = columnIndex(header, "tau_crit");

  std::string line;
  while(std::getline(in, line))
  {
    const std::vector<std::string> f = splitFields(line);
    if(f.empty() || f[0].empty()) continue;

    PollutantSpec p;
    readOptional(f, cName,  p.name);
    if(p.name.empty()) continue;

    readOptional(f, cUnits, p.units);
    readOptional(f, cK,     p.k_decay);
    readOptional(f, cKd,    p.kd);
    readOptional(f, cWs,    p.w_s);
    readOptional(f, cTau,   p.tau_crit);

    out.push_back(p);
  }

  if(out.empty())
  {
    std::cerr<<"WQ Pollutants CSV contains no pollutants"<<std::endl;
    return 1;
  }

  return 0;
}
