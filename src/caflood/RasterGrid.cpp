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

//! \file RasterGrid.cpp
//! contact: a.s.chen [at] exeter.ac.uk
//! \date 2024-05


#include"ArgsData.hpp"
#include"RasterGrid.hpp"
#include"Utilities.hpp"
#include<iostream>
#include<fstream>
#include<limits>

#include"Setup.hpp"


// -------------------------//
// Include the CA 2D functions //
// -------------------------//
#include CA_2D_INCLUDE(updatePEAKC)
#include CA_2D_INCLUDE(updatePEAKE)

#include CA_2D_INCLUDE(zeroedWD)
#include CA_2D_INCLUDE(zeroedVA)
#include CA_2D_INCLUDE(makeWL)


// Initialise the RasterGrid structure usign a CSV file. 
int initRasterGridFromCSV(const std::string& filename, RasterGrid& rg)
{
  std::ifstream ifile(filename.c_str());
  
  if(!ifile)
  {
    std::cerr<<"Error opening CSV file: "<<filename<<std::endl;
    return 1;
  }

  rg.pv     = PV::UNKNOWN;
  rg.peak   = false;
  rg.final  = false;
  rg.period = 0;
  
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

    if(CA::compareCaseInsensitive("Raster Grid Name",tokens[0],true))
    {
      std::string str;
      READ_TOKEN(found_tok,str,tokens[1],tokens[0]);
      
      rg.name = CA::trimToken(str);
    }

    if(CA::compareCaseInsensitive("Physical Variable",tokens[0],true))
      READ_TOKEN(found_tok,rg.pv,tokens[1],tokens[0]);

    if(CA::compareCaseInsensitive("Peak",tokens[0],true))
    {
      std::string str( CA::trimToken(tokens[1]) );
      READ_TOKEN(found_tok,rg.peak,str,tokens[0]);
    }

    if(CA::compareCaseInsensitive("Final",tokens[0],true))
    {
      std::string str( CA::trimToken(tokens[1]) );
      READ_TOKEN(found_tok,rg.final,str,tokens[0]);
    }

    if(CA::compareCaseInsensitive("Period",tokens[0],true))
      READ_TOKEN(found_tok,rg.period,tokens[1],tokens[0]);

    // If the token was not identified stop!
    if(!found_tok)
    {
      std::cerr<<"Element '"<<CA::trimToken(tokens[0])<<"' not identified"<<std::endl; \
      return 1;
    }
  }

  return 0;
}


int initRGData(const std::string& filename, CA::Grid& GRID, double nodata, const RasterGrid& rg, 
	       RGData& rgdata, RGPeak& rgpeak)
{

  rgdata.filename = filename;
  
	switch(rg.pv)
	{
	case PV::VEL:	 
	if(rgpeak.V.get() == 0) { rgpeak.V.reset(new CA::CellBuffReal(GRID)); rgpeak.V->clear(0.0); }
	case PV::WD:
	case PV::WL:
	if(rgpeak.WD.get() == 0) { rgpeak.WD.reset(new CA::CellBuffReal(GRID)); rgpeak.WD->clear(0.0); }
	break;
	case PV::WQ_CI:
	if(rgpeak.Ci.get() == 0) { rgpeak.Ci.reset(new CA::CellBuffReal(GRID)); rgpeak.Ci->clear(0.0); }
	break;
	case PV::WQ_BU:
	if(rgpeak.Bu.get() == 0) { rgpeak.Bu.reset(new CA::CellBuffReal(GRID)); rgpeak.Bu->clear(0.0); }
	break;
	case PV::WQ_MD:
	if(rgpeak.Md.get() == 0) { rgpeak.Md.reset(new CA::CellBuffReal(GRID)); rgpeak.Md->clear(0.0); }
	break;
	default:
	break;
	}

  if(rg.period > 0.0)
    rgdata.time_next = rg.period;
  else
    rgdata.time_next = std::numeric_limits<CA::Real>::max(); 

  return 0;
}


RGManager::RGManager(CA::Grid&  GRID, std::vector<RasterGrid>& rgs, 
		     const std::string& base, std::vector<std::string> names):
  _grid(GRID),
  _rgs(rgs),
  _datas(rgs.size()),
  _peak()
{
  for(size_t i = 0; i<_rgs.size(); ++i)
  {
    std::string filename(base+"_"+names[i]);
    initData(filename, _rgs[i], _datas[i], _peak);
  }
}
  

RGManager::~RGManager()
{

}


cpp11::shared_ptr<CA::CellBuffReal> RGManager::getPeak_Velocities()
{
	return _peak.V;
}// end of getPeak_Velocities


cpp11::shared_ptr<CA::CellBuffReal> RGManager::getPeak_Depths()
{
	return _peak.WD;
}// end of getPeak_Depths


cpp11::shared_ptr<CA::CellBuffReal> RGManager::getPeak_Concentrations() { return _peak.Ci; }
cpp11::shared_ptr<CA::CellBuffReal> RGManager::getPeak_Buildup()        { return _peak.Bu; }
cpp11::shared_ptr<CA::CellBuffReal> RGManager::getPeak_WaterColumnMass(){ return _peak.Md; }

bool RGManager::updatePeak(const CA::BoxList& domain, 
                            CA::CellBuffReal& WD, CA::CellBuffReal& V,
                            CA::CellBuffReal& Ci, CA::CellBuffReal& Bu, CA::CellBuffReal& Md,
                            CA::CellBuffState& MASK)
{
  bool VAPEAKupdated = false, WDPEAKupdated = false;
  bool CiPEAKupdated = false, BuPEAKupdated = false, MdPEAKupdated = false;

  
  for(size_t i = 0; i<_datas.size(); ++i)
  {
    if(_rgs[i].peak == true)
    {
      switch(_rgs[i].pv)
      {
      case PV::VEL:
        if(!VAPEAKupdated) { CA::Execute::function(domain, updatePEAKC, _grid, (*_peak.V), V, MASK); VAPEAKupdated = true; }
        break;
      case PV::WL:
      case PV::WD:	  
        if(!WDPEAKupdated) { CA::Execute::function(domain, updatePEAKC, _grid, (*_peak.WD), WD, MASK); WDPEAKupdated = true; }
        break;
      case PV::WQ_CI:
        if(_peak.Ci.get() != nullptr && !CiPEAKupdated)
        {
            CA::Execute::function(
                domain,
                updatePEAKC,
                _grid,
                (*_peak.Ci),
                Ci,
                MASK);

            CiPEAKupdated = true;
        }
        break;

      case PV::WQ_BU:
        if(_peak.Bu.get() != nullptr && !BuPEAKupdated)
        {
            CA::Execute::function(
                domain,
                updatePEAKC,
                _grid,
                (*_peak.Bu),
                Bu,
                MASK);

            BuPEAKupdated = true;
        }
        break;
        case PV::WQ_MD:
        if(_peak.Md.get() != nullptr && !MdPEAKupdated)
        {
            CA::Execute::function(
                domain,
                updatePEAKC,
                _grid,
                (*_peak.Md),
                Md,
                MASK);

            MdPEAKupdated = true;
        }
        break;
      default:
        break;
      }
    }
  }
  return (WDPEAKupdated || VAPEAKupdated || CiPEAKupdated || BuPEAKupdated || MdPEAKupdated);
}



bool RGManager::outputPeak(CA::Real t, CA::CellBuffReal& WD, CA::CellBuffReal& V, 
   CA::CellBuffReal& Ci,
    CA::CellBuffReal& Bu,
    CA::CellBuffReal& Md,
			   const std::string& saveid,  bool output)
{
  // This variables is used to indicates if the output to console
  // happen in the case of time plot.
  bool outputed    = false;
  
  // Since WL variable does not exist. We need to save WD and then use
  // ELV to compute WL. The following variable is used to save WD only
  // once if both WD and WL are requested. The same is the case for
  // VEL, which needs WD.
  bool VAPEAKsaved   = false;
  bool WDPEAKsaved   = false;
  
  for(size_t i = 0; i<_datas.size(); ++i)
  {	
    // Check if the peak values need to be saved.
    if(_rgs[i].peak == true)
    {
      if(!outputed && output)
      {
	std::cout<<"Write Raster Grid (MIN "<<t/60<<"): ";
	outputed = true;
      }

      // Non velocity raster grid.
      switch(_rgs[i].pv)
      {
      case PV::VEL:	  
	if(!VAPEAKsaved)
	{
	  if(output)
	    std::cout<<" VAPEAK";
	  
	  _peak.V->saveData(saveid+"_V","PEAK");
	  VAPEAKsaved = true;
	}
	// ATTENTION! The break is removed since in order to
	// post-process VA we need WD. 
	// break;
      case PV::WL:
      case PV::WD:
	if(!WDPEAKsaved)
	{
	  if(output)
	    std::cout<<" WDPEAK";
	  
	  _peak.WD->saveData(saveid+"_WD","PEAK");
	  WDPEAKsaved = true;
	}
	break;
      default:
	break;
      }
      
    }
    // Update the next time to save a raster grid.
    _datas[i].time_next += _rgs[i].period;
  }

  if(outputed && output)
    std::cout<<std::endl;

  return (WDPEAKsaved || VAPEAKsaved);
}


bool RGManager::output(bool ouputPeak, CA::Real t, CA::Real dt, CA::CellBuffReal& WD,
                        CA::CellBuffReal& V, CA::CellBuffReal& A,
                        CA::CellBuffReal& Ci, CA::CellBuffReal& Bu, CA::CellBuffReal& Md,
                        CA::EdgeBuffReal& edgeVels,
                        const std::string& saveid, bool output, bool final)
{


  bool outputed = false;
  bool VAsaved=false, VAPEAKsaved=false, WDsaved=false, WDPEAKsaved=false;
  bool CiSaved=false, CiPEAKsaved=false, BuSaved=false, BuPEAKsaved=false, MdSaved=false, MdPEAKsaved=false;

  if (!ouputPeak) {
    VAPEAKsaved = WDPEAKsaved = CiPEAKsaved = BuPEAKsaved = MdPEAKsaved = true;
  }

  for(size_t i = 0; i<_datas.size(); ++i)
  {
    if(t >= _datas[i].time_next || (final && _rgs[i].final) || (final && _rgs[i].peak))
    {	
      if(!outputed && output) { std::cout<<"Write Raster Grid (MIN "<<t/60<<"): "; outputed = true; }
      std::string strtime; CA::toString(strtime,std::floor(t+0.5));

      switch(_rgs[i].pv)
      {
      case PV::VEL:	  
        if(!VAsaved) { if(output) std::cout<<" VA"; V.saveData(saveid+"_V",strtime); A.saveData(saveid+"_A",strtime);
          _rgs[i]._timeStepList[strtime] = dt; VAsaved = true; }
      case PV::WL:
      case PV::WD:
        if(!WDsaved) { if(output) std::cout<<" WD"; WD.saveData(saveid+"_WD",strtime); WDsaved = true; }
        break;
      case PV::WQ_CI:
        std::cout << "Before saveData CI" << std::endl;


        if(!CiSaved) { if(output) std::cout<<" WQ_CI"; Ci.saveData(saveid+"_WQ_CI",strtime); CiSaved = true; }
        
        std::cout << "After saveData CI" << std::endl;
        break;
      case PV::WQ_BU:
        if(!BuSaved) { if(output) std::cout<<" WQ_BU"; Bu.saveData(saveid+"_WQ_BU",strtime); BuSaved = true; }
        break;
      case PV::WQ_MD:
        if(!MdSaved) { if(output) std::cout<<" WQ_MD"; Md.saveData(saveid+"_WQ_MD",strtime); MdSaved = true; }
        break;
      default:
        break;
      }
	
      if(_rgs[i].peak == true)
      {
        switch(_rgs[i].pv)
        {
        case PV::VEL:	  
          if(!VAPEAKsaved) { if(output) std::cout<<" VAPEAK"; _peak.V->saveData(saveid+"_V","PEAK"); VAPEAKsaved = true; }
        case PV::WL:
        case PV::WD:
          if(!WDPEAKsaved) { if(output) std::cout<<" WDPEAK"; _peak.WD->saveData(saveid+"_WD","PEAK"); WDPEAKsaved = true; }
          break;
        case PV::WQ_CI:
          if(!CiPEAKsaved) { if(output) std::cout<<" WQ_CIPEAK"; _peak.Ci->saveData(saveid+"_WQ_CI","PEAK"); CiPEAKsaved = true; }
          break;
        case PV::WQ_BU:
          if(!BuPEAKsaved) { if(output) std::cout<<" WQ_BUPEAK"; _peak.Bu->saveData(saveid+"_WQ_BU","PEAK"); BuPEAKsaved = true; }
          break;
        case PV::WQ_MD:
          if(!MdPEAKsaved) { if(output) std::cout<<" WQ_MDPEAK"; _peak.Md->saveData(saveid+"_WQ_MD","PEAK"); MdPEAKsaved = true; }
          break;
        default:
          break;
        }
      }
      _datas[i].time_next += _rgs[i].period;
    }
  }

  if(outputed && output) std::cout<<std::endl;
  return (WDPEAKsaved || VAPEAKsaved || CiPEAKsaved || BuPEAKsaved || MdPEAKsaved);
}

bool RGManager::writeOutput(bool ouputPeak, CA::Real t, CA::CellBuffReal& WD,
	CA::CellBuffReal& V, CA::CellBuffReal& A,
	CA::CellBuffReal& Ci, CA::CellBuffReal& Bu, CA::CellBuffReal& Md,          // NEW params
	bool output, bool final,
	CA::Grid& GRID, Setup setup, CA::BoxList& fulldomain, CA::Box& realbox,
	CA::AsciiGrid<CA::Real>& eg, CA::CellBuffState& MASK, CA::Real nodata,
	CA::CellBuffReal& ELV, const ArgsData& ad)
{
  std::cout << "INSIDE writeOutput()" << std::endl;
	CA::AsciiGrid<CA::Real>& agtmp1 = eg;
	CA::AsciiGrid<CA::Real>  agtmp2 = eg;

	bool outputed = false;
	bool VAsaved = false, VAPEAKsaved = false, WDsaved = false, WDPEAKsaved = false;
	bool CiSaved = false, CiPEAKsaved = false;         // NEW
	bool BuSaved = false, BuPEAKsaved = false;         // NEW
	bool MdSaved = false, MdPEAKsaved = false;         // NEW

	if (!ouputPeak) {
		VAPEAKsaved = WDPEAKsaved = CiPEAKsaved = BuPEAKsaved = MdPEAKsaved = true;
	}

	CA::CellBuffReal TMP1(GRID);
	CA::CellBuffReal TMP2(GRID);

	std::vector<RGData> rgdatas(_rgs.size());
	RGPeak rgpeak;

	for (size_t i = 0; i<_rgs.size(); ++i)
	{
		std::string filename = ad.output_dir + ad.sdir + setup.short_name + "_" + setup.rastergrid_files[i];
		initRGData(filename, GRID, nodata, _rgs[i], rgdatas[i], rgpeak);
	}

	for (size_t i = 0; i<_datas.size(); ++i)
	{
		if (t >= _datas[i].time_next || (final && _rgs[i].final))
		{
			if (!outputed && output) { std::cout << "Write Raster Grid (MIN " << t / 60 << "): "; outputed = true; }

			std::string strtime;
			CA::toString(strtime, std::floor(t + 0.5));

			std::string filename;

			switch (_rgs[i].pv)
			{
			case PV::VEL:
				if (!VAsaved)
				{
					// ... existing VEL block unchanged ...
				}
				break;

			case PV::WL:
				filename = rgdatas[i].filename + "_" + strtime + ".asc";
				TMP1.fill(fulldomain, nodata);
				CA::Execute::function(fulldomain, makeWL, GRID, TMP1, WD, ELV, MASK);
				TMP1.retrieveData(realbox, &agtmp1.data[0], agtmp1.ncols, agtmp1.nrows);
				if (setup.output_console) std::cout << "Write Raster Grid: " << filename << std::endl;
				agtmp1.writeAsciiGrid(filename, setup.rast_places);
				break;

			case PV::WD:
				filename = rgdatas[i].filename + "_" + strtime + ".asc";
				WD.retrieveData(realbox, &agtmp1.data[0], agtmp1.ncols, agtmp1.nrows);
				if (setup.output_console) std::cout << "Write Raster Grid: " << filename << std::endl;
				agtmp1.writeAsciiGrid(filename, setup.rast_places);
				break;

			case PV::WQ_CI:                               // NEW
				if (!CiSaved)
				{
					filename = rgdatas[i].filename + "_WQ_CI_" + strtime + ".asc";
          float ci_max = 0.0f;

          Ci.sequentialOp(
              fulldomain,
              ci_max,
              CA::Seq::Max
          );

          std::cout << "CiMax = " << ci_max << std::endl;

					Ci.retrieveData(realbox, &agtmp1.data[0], agtmp1.ncols, agtmp1.nrows);
					if (setup.output_console) std::cout << "Write Raster Grid: " << filename << std::endl;
					agtmp1.writeAsciiGrid(filename, setup.rast_places);
					CiSaved = true;
				}
				break;

			case PV::WQ_BU:                               // NEW
				if (!BuSaved)
				{
					filename = rgdatas[i].filename + "_WQ_BU_" + strtime + ".asc";
					Bu.retrieveData(realbox, &agtmp1.data[0], agtmp1.ncols, agtmp1.nrows);
					if (setup.output_console) std::cout << "Write Raster Grid: " << filename << std::endl;
					agtmp1.writeAsciiGrid(filename, setup.rast_places);
					BuSaved = true;
				}
				break;

			case PV::WQ_MD:                               // NEW
				if (!MdSaved)
				{
					filename = rgdatas[i].filename + "_WQ_MD_" + strtime + ".asc";
					Md.retrieveData(realbox, &agtmp1.data[0], agtmp1.ncols, agtmp1.nrows);
					if (setup.output_console) std::cout << "Write Raster Grid: " << filename << std::endl;
					agtmp1.writeAsciiGrid(filename, setup.rast_places);
					MdSaved = true;
				}
				break;

			default:
				break;
			}

			_datas[i].time_next += _rgs[i].period;
		}
	}

	if (outputed && output) std::cout << std::endl;

	return (WDPEAKsaved || VAPEAKsaved || CiPEAKsaved || BuPEAKsaved || MdPEAKsaved);
}

int RGManager::initData(const std::string& filename, const RasterGrid& rg, Data& rgdata, Peak& rgpeak)
{
  rgdata.filename = filename;
  
  switch(rg.pv)
  {
  case PV::VEL:	 
    if(rgpeak.V.get() == 0)
    {
      rgpeak.V.reset( new CA::CellBuffReal(_grid) ); 
      rgpeak.V->clear(0.0);
    }
    // ATTENTION! The break is removed since in order to
    // post-process VA we need WD. 
    //break;
  case PV::WD:
  case PV::WL:
    if(rgpeak.WD.get() == 0)
    {
      rgpeak.WD.reset( new CA::CellBuffReal(_grid) ); 
      rgpeak.WD->clear(0.0);
    }
    break;
  default:
    break;
    case PV::WQ_CI:
    if(rgpeak.Ci.get() == 0)
    {
        rgpeak.Ci.reset(new CA::CellBuffReal(_grid));
        rgpeak.Ci->clear(0.0);
    }
    break;

case PV::WQ_BU:
    if(rgpeak.Bu.get() == 0)
    {
        rgpeak.Bu.reset(new CA::CellBuffReal(_grid));
        rgpeak.Bu->clear(0.0);
    }
    break;

case PV::WQ_MD:
    if(rgpeak.Md.get() == 0)
    {
        rgpeak.Md.reset(new CA::CellBuffReal(_grid));
        rgpeak.Md->clear(0.0);
    }
    break;
  }

  if(rg.period > 0.0)
    rgdata.time_next = rg.period;
  else
    rgdata.time_next = std::numeric_limits<CA::Real>::max(); 

  return 0;
}
