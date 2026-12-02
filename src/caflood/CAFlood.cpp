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

//! \file CAFlood.cpp
//! The solver of CADDIES2D, split into initialize, update, finalizeStep
//! and finalize.

// ca2D.hpp has to come first. It opens a sandwich that the other CA
// headers are included inside of.
#include "ca2D.hpp"
#include "Masks.hpp"

// Now include our own header (forward-decls only, no CA types)
#include "CAFlood.hpp"

// Remaining project headers
#include "ArgsData.hpp"
#include "Setup.hpp"
#include "Rain.hpp"
#include "Inflow.hpp"
#include "WaterLevel.hpp"
#include "TimePlot.hpp"
#include "RasterGrid.hpp"
#include "TSPlot.hpp"
#include "SpatialTemporal.hpp"
#include "SpatialTemporalDense.hpp"
#include "WaterBalanceCSVLogger.hpp"
#include "SewerManager.hpp"
#include "FootprintBuilder.hpp"
#include "CouplingController.hpp"
#include <algorithm>
#include <memory>
#include <ctime>
#include <unordered_map>

#include CA_2D_INCLUDE(applyExchange)
#include CA_2D_INCLUDE(drainage)
#include CA_2D_INCLUDE(geoRatio)
#include CA_2D_INCLUDE(addHeight)
#include CA_2D_INCLUDE(outflowWCA2Dv1)
#include CA_2D_INCLUDE(waterdepthWCA2Dv1)
#include CA_2D_INCLUDE(velocityWCA2Dv1)
#include CA_2D_INCLUDE(infiltration)
#include CA_2D_INCLUDE(setBoundaryEle)
#include CA_2D_INCLUDE(removeUpstr)
#include CA_2D_INCLUDE(updatePEAKC)
#include CA_2D_INCLUDE(updatePEAKE)
#include CA_2D_INCLUDE(outflowWCA2Dv1GEO)
#include CA_2D_INCLUDE(waterdepthWCA2Dv1GEO)
#include CA_2D_INCLUDE(velocityWCA2Dv1GEO)
#include CA_2D_INCLUDE(infiltrationGEO)
#include CA_2D_INCLUDE(outflowWCA2Dv2)
#include CA_2D_INCLUDE(computeArea)
#include CA_2D_INCLUDE(computeDataCells)
#include CA_2D_INCLUDE(computeSlope)
#include CA_2D_INCLUDE(outflowDiffusive)
#include CA_2D_INCLUDE(velocityDiffusive)
#include CA_2D_INCLUDE(velocityDiffusivev2)
#include CA_2D_INCLUDE(outflowInertial)
#include CA_2D_INCLUDE(velocityInertial)
#include CA_2D_INCLUDE(waterdepth)
#include CA_2D_INCLUDE(timeToThreshold)
#include CA_2D_INCLUDE(banding)
#include CA_2D_INCLUDE(checkFloodNoDataNeighbourhood)
#include CA_2D_INCLUDE(zeroedWD)
#include CA_2D_INCLUDE(zeroedVA)
#include CA_2D_INCLUDE(makeWL)
#include CA_2D_INCLUDE(BuildupWashoff)
#include CA_2D_INCLUDE(pollutionTransport)
#include CA_2D_INCLUDE(pollutantMassBalance)
// ---------------------------------------------------------------------------
// Forward declarations (from CADDIES2D.cpp)
// ---------------------------------------------------------------------------
/* Round a number to the given digits.*/


//! Output to console the information about the simulation.
void outputConsole(CA::Unsigned iter, CA::Unsigned oiter, CA::Real t, CA::Real dt, 
		   CA::Real avgodt, CA::Real minodt, CA::Real maxodt, 
		   CA::Real vamax, CA::Real upstr_elv, const CA::BoxList& domain,
		   const Setup& setup)
{
  std::cout<<"-----"<<std::endl;
  std::cout<<"Total iterations = "<<iter<<" Simulation time (MIN) = "<<t/60
	   <<" Last DT = "<<dt<<std::endl;
  std::cout<<"Last iterations  = "<<oiter <<" Average DT ="<<avgodt/oiter
	   <<" Min DT = "<<minodt<<" Max DT = "<<maxodt<<std::endl;	
  std::cout<<"UPSTRELV = "<<upstr_elv<<std::endl;
  std::cout<<"VAMAX    = "<<vamax<<std::endl;    
  if(setup.expand_domain)
  {
    CA::Box B(domain.extent());
    std::cout<<"DOMAIN   = ("<<B.x()<<","<<B.y()<<"):("<<B.w()<<","<<B.h()<<")"<<std::endl;
  }
  std::cout<<"-----"<<std::endl;

}


//! Compute the next time step as a fraction of the period time step.
//! Check that dt is between  min max.
void computeDT(CA::Real& dt, CA::Unsigned& dtfrac, CA::Real dtn1, const Setup& setup)
{
  CA::Unsigned dtfracmax = static_cast<CA::Unsigned>(setup.time_maxdt / setup.time_mindt);
  
  // Find the fraction of time_maxdt second that is just less than dtn1.
  // If dt is smaller than dtn1 we need to decrease the
  // fraction and stop as soon as the result is higher than dtn1.
  // If dt is bigger than dtn1 we need to increase the
  // fraction and stop as soon as the restuts is lower tha dtn1.
  if(dt<=dtn1)
  {
    for(; dtfrac>=1;dtfrac--)
    {
      CA::Real tmpdt = setup.time_maxdt/static_cast<CA::Real>(dtfrac);
      if(tmpdt>=dtn1)
	break;
    }
    if(dtfrac==1)
      dt = setup.time_maxdt;
    else
    {
      dtfrac+=1;
      dt = setup.time_maxdt/static_cast<CA::Real>(dtfrac);
    }
  }
  else
  {
    for(; dtfrac<=dtfracmax;dtfrac++)
    {
      CA::Real tmpdt = setup.time_maxdt/static_cast<CA::Real>(dtfrac);
      if(tmpdt<=dtn1)
	break;
    }
    dt = setup.time_maxdt/static_cast<CA::Real>(dtfrac);
  }

  // Check that dt is between  min max.
  dt = std::min(std::max(dt,setup.time_mindt), setup.time_maxdt);  
}

// Calculates log2 of number.  
// Needed for Visual Studio
double Log2( double n )  
{  
    // log(n)/log(2) is log2.  
    return log( n ) / log( 2.0f );  
}

// Find the number of Bits needed to store value
CA::Unsigned getNumberBits(CA::Unsigned v)
{
  return std::ceil( Log2( static_cast<double>(v) ) );
}

// find the wetted area of grid for initial processing domain
CA::Box findWettedArea(CA::AsciiGrid<CA::Real> wetGrid, CA::Grid& GRID)
{

	//CA::Box      realbox(GRID.box().x() + 1, GRID.box().y() + 1, GRID.box().w() - 2, GRID.box().h() - 2);

	int firstX = 0;
	int firstY = 0;

	int lastX = 0;
	int lastY = 0;

	bool foundFirstWetCell = false;

	for (int col = 0; col < wetGrid.ncols; ++col) {

		bool wetCellInRow = false;

		for (int row = 0; row < wetGrid.nrows; ++row) {

			// check if cell is wet
			if (wetGrid.data[col + (row*wetGrid.ncols)] > 0.0) {


				if (!foundFirstWetCell) {
					foundFirstWetCell = true;
					firstX = col;
					firstY = row;
				}
				else {
					if (col < firstX) {
						firstX = col;
					}
				}

				if (col > lastX) {
					lastX = col;
				}

				if (row > lastY) {
					lastY = row;
				}


			}// end of wet cell

		}// end of looping rows
	}// end of looping columns


	 //if (!foundFirstWetCell) {
	 //return NULL;
	 //}
	 //else {


	 //std::cout << "First X,Y: " << firstX << "," << firstY << std::endl;
	 //std::cout << "Last  X,Y: " << lastX  << "," << lastY  << std::endl;


	return CA::Box(GRID.box().x() + 1 + firstX, GRID.box().y() + 1 + firstY, lastX - firstX + 1, lastY - firstY + 1);

	//}

}// end of findWettedArea

double computeSurfaceVolume(
    const CA::CellBuffReal& WD,
    const CA::BoxList& compdomain,
    double dx,
    double dy
)
{
    CA::Real sumWD = 0.0;

    // Sum water depth over the full computational domain
    WD.sequentialOp(compdomain, sumWD, CA::Seq::Add);

    // Convert summed depth [m] to volume [m3]
    return static_cast<double>(sumWD) * dx * dy;
}


// ---------------------------------------------------------------------------
// File-scope helpers (copied verbatim from CADDIES2D.cpp)
// ---------------------------------------------------------------------------

inline CA::Real fround(CA::Real n, unsigned d)
{
    return std::floor(n * std::pow(static_cast<CA::Real>(10.0), static_cast<CA::Real>(d))
                      + static_cast<CA::Real>(.5))
         / std::pow(static_cast<CA::Real>(10.0), static_cast<CA::Real>(d));
}

inline CA::Box extendBox(CA::Box extent, CA::Box& fullbox, CA::Unsigned lines, const char* borders)
{
    CA::Unsigned wmul = 0;
    CA::Unsigned hmul = 0;
    if (borders[3] > 0) {
        if (extent.x() > fullbox.x() + lines) extent.setX(extent.x() - lines);
        else extent.setX(fullbox.x());
        wmul++;
    }
    if (borders[2] > 0) {
        if (extent.y() > fullbox.y() + lines) extent.setY(extent.y() - lines);
        else extent.setY(fullbox.y());
        hmul++;
    }
    if (borders[1] > 0) wmul++;
    if (borders[4] > 0) hmul++;
    extent.setW(std::min((extent.w() + lines * wmul), fullbox.w()));
    extent.setH(std::min((extent.h() + lines * hmul), fullbox.h()));
    return extent;
}

// ---------------------------------------------------------------------------
// CafloodBMI_Impl. The state of the CA is held here and not in the header.
// ---------------------------------------------------------------------------
struct CafloodBMI_Impl
{
    // ---- Pointers to caller-owned objects ----
    const ArgsData*                     p_ad             = nullptr;
    Setup*                              p_setup          = nullptr;
    CA::AsciiGrid<CA::Real>*            p_eg             = nullptr;
    const std::vector<SpatialTemporal>* p_sts            = nullptr;
    const std::vector<RainEvent>*       p_res            = nullptr;
    const std::vector<WLEvent>*         p_wles           = nullptr;
    const std::vector<IEvent>*          p_ies            = nullptr;
    const std::vector<TimePlot>*        p_tps            = nullptr;
    std::vector<RasterGrid>*            p_rgs            = nullptr;
    CA::CellBuffReal**                  p_timeGrid       = nullptr;
    double*                             p_thresholdDepth = nullptr;
    double*                             p_currentTime    = nullptr;
    CA::State*                          p_resultcode     = nullptr;
    bool*                               p_abortIt        = nullptr;
    SpatialTemporalDense*               p_std            = nullptr;
    bool                                m_preProcessing  = false;
    bool                                rainEnabled      = true;

    // ---- CA Grid ----
    CA::Grid  GRID;

    // ---- Cell buffers ----
    std::unique_ptr<CA::CellBuffReal>   ELV;
    std::unique_ptr<CA::CellBuffReal>   WD;
    std::unique_ptr<CA::CellBuffReal>   V;
    std::unique_ptr<CA::CellBuffReal>   A;
    std::unique_ptr<CA::CellBuffReal>   DRAIN_VOL;
    std::unique_ptr<CA::CellBuffReal>   PRATIO;
    std::unique_ptr<CA::CellBuffReal>   PDT;
    std::unique_ptr<CA::CellBuffReal>   Bu;  // 	Dry Buildup Surface Mass: Inactive accumulated surface mass (kg).
    std::unique_ptr<CA::CellBuffReal>   Md;  // 	Water Column Mass Pool: Active mass dissolved or suspended in water (kg).
    std::unique_ptr<CA::CellBuffReal>   Ci;  // 	Active water concentration of pollutant in kg/m3.

    std::unique_ptr<CA::CellBuffState>  PMASK1;
    std::unique_ptr<CA::CellBuffState>  PMASK2;
    CA::CellBuffState*                  PMASK2_raw = nullptr;

    // ---- Edge buffers ----
    std::unique_ptr<CA::EdgeBuffReal>   OUTF1;
    std::unique_ptr<CA::EdgeBuffReal>   OUTF2;
    std::unique_ptr<CA::EdgeBuffReal>   Madv;  //   Advective Mass Flux of pollutants
    std::unique_ptr<CA::EdgeBuffReal>   Mdis;  //   Dispersive Mass Flux of pollutants 
    std::unique_ptr<CA::EdgeBuffReal>   MTOT;  //   Total Interface Mass Transfer 

    std::unique_ptr<CA::EdgeBuffReal>   PTOT;
    CA::EdgeBuffReal*                   POUTF1 = nullptr;
    CA::EdgeBuffReal*                   POUTF2 = nullptr;

    // ---- Alarms ----
    std::unique_ptr<CA::Alarms>         OUTFALARMS;
    std::unique_ptr<CA::Alarms>         VELALARMS;

    // ---- Tables ----
    std::unique_ptr<CA::TableReal>      ROUGH;
    std::unique_ptr<CA::TableReal>      RAIN;
    std::unique_ptr<CA::TableReal>      INF;

    // ---- Managers ----
    std::unique_ptr<WaterLevelManager>  wl_manager;
    std::unique_ptr<RainManager>        rain_manager;
    std::unique_ptr<InflowManager>      inflow_manager;
    std::unique_ptr<STRainDense>        STD_manager;
    std::unique_ptr<STRough>            strough;
    std::unique_ptr<STRain>             strain;
    std::unique_ptr<STInf>              stinf;
    std::unique_ptr<TPManager>          tp_manager;
    std::unique_ptr<RGManager>          rg_manager;

    // ---- Domains ----
    CA::Box        fullbox;
    CA::Box        realbox;
    CA::BoxList    fulldomain;
    CA::BoxList    realdomain;
    CA::BoxList    seqdomain;
    CA::BoxList    compdomain;
    CA::Borders  borders;

    // ---- Scalar state ----
    CA::Unsigned iter = 0, iter_dt = 0, dtfrac = 1, oiter = 0;
    CA::Real t = 0, dt = 0, dtn1 = 0, nodata = 0, high_elv = 0;
    CA::Real t_end_events = 0, ignore_wd = 0, tol_delwl = 0, tol_va = 0, tol_slope = 0;
    CA::Real period_time_dt = 0, time_dt = 0, start_updatedt = 0, previous_dt = 0;

    // clipNextDt() shrinks dt for the synchronisation of the coupling, but
    // computeDT() searches from `dtfrac` assuming dt == time_maxdt/dtfrac.
    // Clipping broke that invariant, so the next adaptive dt was computed
    // from the wrong starting point. We remember the unclipped value and
    // restore it before any dtfrac-based logic runs.
    CA::Real dt_natural = 0;
    bool     dt_clipped = false;
    CA::Real alpha = 0, rough = 0, minodt = 0, maxodt = 0, avgodt = 0, time_output = 0;
    CA::Real rain_volume = 0, inflow_volume = 0, wd_volume = 0, inf_volume = 0;
    CA::Real vamax = 0, possible_dt = 0, upstr_elv = 0, potential_va = 0;

    // -- Which bound is actually setting dt? -----------------------------
    //
    // For WCA2Dv2 the adaptive step is the smallest of FOUR quantities:
    //
    //   Max DT          a configured ceiling
    //   potential_va    the source terms (rain, inflow, water level), which
    //                   do NOT include the surface <-> sewer exchange:
    //                   setStepVolumes() only records volumes for the mass
    //                   balance, it does not feed this
    //   grid_max_va     alpha * dx / (max |velocity| ANYWHERE on the grid)
    //   possible_dt     the minimum of the per-cell PDT buffer, which is
    //                   where Slope Tolerance enters
    //
    // Every one of them is a global reduction, so a single cell can set the
    // step for the whole domain. Knowing WHICH of the four binds, and how
    // often, decides where any acceleration work should go: there is no
    // point sub-stepping or smoothing the coupling if dt is being set by
    // the per-cell criterion in a ponded region half a kilometre away.
    //
    // This costs four comparisons per dt update (roughly once per Update DT,
    // not once per step), so it is left on rather than put behind a flag.
    long long dtbind_maxdt = 0, dtbind_potva = 0, dtbind_gridva = 0,
              dtbind_possdt = 0, dtbind_calls = 0;
    CA::Real  dtbind_worst = 1e30;
    CA::Real  dtbind_worst_maxdt = 0, dtbind_worst_potva = 0,
              dtbind_worst_gridva = 0, dtbind_worst_possdt = 0;
    const char* dtbind_worst_who = "none";

    // -- Which CELL produces the per-cell minimum? -----------------------
    //
    // Only scanned on updates where possible_dt is the binding bound, so
    // the cost is one pass over the interior on a few hundred updates out
    // of a million steps. The tally answers the question that decides
    // whether a local fix is possible at all: is it always the same cell,
    // or does the minimum move around the domain?
    CA::Real pdt_worst_seen = 1e30;
    int      pdt_worst_x = -1, pdt_worst_y = -1;
    CA::Real pdt_worst_wd = 0, pdt_worst_elv = 0;
    CA::Real pdt_worst_nb[4] = {0, 0, 0, 0};   // neighbour water-surface elev
    long long pdt_scans = 0;
    std::vector<std::pair<long long, long long>> pdt_tally;  // cell, count

    // -- Which CELL holds the maximum velocity? --------------------------
    //
    // The mirror of the PDT scan, for the other global reduction. Scanned
    // only on updates where grid_max_va is the binding bound. A velocity
    // far above anything physical means the bound is being set by a
    // numerical spike rather than by flow, and the cell it sits on says
    // whether the coupling produced it.
    CA::Real va_worst_seen = 0.0;
    int      va_worst_x = -1, va_worst_y = -1;
    CA::Real va_worst_wd = 0, va_worst_elv = 0;
    CA::Real va_worst_nb[4] = {0, 0, 0, 0};
    long long va_scans = 0;
    std::vector<std::pair<long long, long long>> va_tally;

    // -- How many cells actually need the small step? --------------------
    //
    // THE number that decides whether two-level local time stepping is
    // worth building. Its speedup is
    //
    //     R / ((1 - f) + f * R)
    //
    // where R is how much larger a step you want and f is the fraction of
    // cells that cannot take it. At f = 0.004 that is 12x; at f = 0.35 it
    // is 2.5x and not worth the work. The argmin scans above report ONE
    // cell, which says nothing about f.
    //
    // For each WET cell this bins its own binding dt bound,
    //     min( PDT[cell],  alpha * dx / |v[cell]| )
    // against the global dt, and accumulates over the run.
    static const int    kDtBins = 8;
    long long dtdist_below[kDtBins] = {0, 0, 0, 0, 0, 0, 0, 0};
    long long dtdist_wet = 0;
    long long dtdist_scans = 0;
    CA::Real R = 6371, dy = 0, dx = 0;
    double V_surface_start = 0, V_surface_end = 0;
    double V_drain_step_member = 0, V_surcharge_step_member = 0;
    CA::Real Buildup = 0;
    CA::Real Washoff = 0;
    CA::Real MassBalance = 0;


    // ---- initilization of pollutant parameter values  ----
    // Buildup and washoff parameters
 
    CA::Real buildup_Bmax = 0; // 
    CA::Real buildup_k = 0; //     
    CA::Real washoff_k = 0; // 
    CA::Real washoff_n = 0; // 


    // dispersion coefficient  nu 

    CA::Real dispersion_nu = 0; //
    CA::Real q_thresh = 0; // threshold flow rate for pollutant  washoff 

    // first order decay coefficient for pollutant mass balance
    CA::Real decay_k = 0; // 


    std::vector<int> bits_pos;
    bool useInfiltration = false, checkbox = false, UpdatePEAK = false, RGwritten = false;
    CA::State boundary = 0;
    CA::Real outputNoData = -1;

    // ---- Output helpers ----
    std::vector<RGData>   rgdatas;
    RGPeak                rgpeak;
    TSPlot*               tsplot = nullptr;
    WaterBalanceCSVLogger* wb_csv = nullptr;
    CA::Clock*            total_timer = nullptr;

    CouplingMode mode_;

    // Raw storage for tsplot/wb_csv/timer (owned here)
    std::unique_ptr<TSPlot>              tsplot_owned;
    std::unique_ptr<WaterBalanceCSVLogger> wb_csv_owned;
    std::unique_ptr<CA::Clock>           timer_owned;

    // Constructor: CA::Box requires arguments, so use placement
    CafloodBMI_Impl()
        : GRID()
        , fullbox(0,0,0,0)
        , realbox(0,0,0,0)
    {
        timer_owned.reset(new CA::Clock());
        total_timer = timer_owned.get();
    }
};

// ---------------------------------------------------------------------------
// Attribute the adaptive step to whichever bound produced it.
//
// Called once per dt update with the four candidate values. Records how often
// each one wins, and keeps the full set from the single worst (smallest) step
// of the run so the margins can be read off afterwards.
//
// The attribution uses the smallest candidate rather than comparing against
// dtn1, because computeDT() afterwards snaps dtn1 down to a fraction of
// Max DT; comparing after that snap would misattribute most steps.
// ---------------------------------------------------------------------------
static void tallyDtBinding(CafloodBMI_Impl& s,
                           CA::Real c_maxdt,
                           CA::Real c_potva,
                           CA::Real c_gridva,
                           CA::Real c_possdt,
                           bool     havePossDt)
{
    ++s.dtbind_calls;

    CA::Real best = c_maxdt;
    const char* who = "Max DT";

    if (c_potva  < best) { best = c_potva;  who = "potential_va"; }
    if (c_gridva < best) { best = c_gridva; who = "grid_max_va";  }
    if (havePossDt && c_possdt < best) { best = c_possdt; who = "possible_dt"; }

    if      (who[0] == 'M') ++s.dtbind_maxdt;
    else if (who[0] == 'p' && who[1] == 'o' && who[2] == 't') ++s.dtbind_potva;
    else if (who[0] == 'g') ++s.dtbind_gridva;
    else                    ++s.dtbind_possdt;

    if (best < s.dtbind_worst)
    {
        s.dtbind_worst        = best;
        s.dtbind_worst_who    = who;
        s.dtbind_worst_maxdt  = c_maxdt;
        s.dtbind_worst_potva  = c_potva;
        s.dtbind_worst_gridva = c_gridva;
        s.dtbind_worst_possdt = havePossDt ? c_possdt : -1.0;
    }
}

// ---------------------------------------------------------------------------
// Find the cell holding the per-cell minimum, and record it.
//
// Called only on updates where possible_dt is the bound that won, and only
// while PDT still holds this update's values (before the refill). Indexing
// matches SewerManager::flatCellIndex(), which is the mapping already known
// to be correct for this grid.
// ---------------------------------------------------------------------------
// The ratios of the distribution of the time step. They are read
// by the report, which is always built.
static const double kDtRatios[8] = {1.0, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0, 100.0};

// The three scans below walk the buffers through their pointer to find
// the cell that is holding the time step back. That is only possible
// where the memory of the buffer is the memory of the host. The tally
// of which bound is binding uses scalars alone and is always built.
#ifndef CAFSWMM_KERNEL_EXCHANGE

static void scanWorstPdtCell(CafloodBMI_Impl& s)
{
    const CA::Real* pdt = static_cast<const CA::Real*>(*s.PDT);
    const CA::Real* wd  = static_cast<const CA::Real*>(*s.WD);
    const CA::Real* elv = static_cast<const CA::Real*>(*s.ELV);
    if (!pdt || !wd || !elv) return;

    auto cg = s.GRID.caGrid();
    const long long nx = static_cast<long long>(s.GRID.xNum());
    const long long ny = static_cast<long long>(s.GRID.yNum());
    const long long sx = static_cast<long long>(cg.cb_x_size);
    const long long bd = static_cast<long long>(cg.cb_border);

    auto at = [&](long long x, long long y) -> long long
    {
        return (y + bd) * sx + (x + bd);
    };

    CA::Real best = pdt[at(0, 0)];
    long long bx = 0, by = 0;

    for (long long y = 0; y < ny; ++y)
        for (long long x = 0; x < nx; ++x)
        {
            const CA::Real v = pdt[at(x, y)];
            if (v < best) { best = v; bx = x; by = y; }
        }

    ++s.pdt_scans;

    const long long key = by * nx + bx;
    bool found = false;
    for (auto& e : s.pdt_tally)
        if (e.first == key) { ++e.second; found = true; break; }
    if (!found && s.pdt_tally.size() < 4096)
        s.pdt_tally.emplace_back(key, 1LL);

    if (best < s.pdt_worst_seen)
    {
        s.pdt_worst_seen = best;
        s.pdt_worst_x = static_cast<int>(bx);
        s.pdt_worst_y = static_cast<int>(by);
        s.pdt_worst_wd  = wd [at(bx, by)];
        s.pdt_worst_elv = elv[at(bx, by)];

        // Neighbour water-surface elevations, so the local gradient the
        // criterion is reacting to can be read off directly.
        const long long dxs[4] = {-1, 1, 0, 0};
        const long long dys[4] = {0, 0, -1, 1};
        for (int k = 0; k < 4; ++k)
        {
            const long long nxx = bx + dxs[k], nyy = by + dys[k];
            if (nxx < 0 || nxx >= nx || nyy < 0 || nyy >= ny)
            { s.pdt_worst_nb[k] = 0.0; continue; }
            s.pdt_worst_nb[k] = elv[at(nxx, nyy)] + wd[at(nxx, nyy)];
        }
    }
}

// ---------------------------------------------------------------------------
// Find the cell holding the maximum velocity. Mirror of scanWorstPdtCell().
// ---------------------------------------------------------------------------
static void scanWorstVaCell(CafloodBMI_Impl& s)
{
    const CA::Real* v   = static_cast<const CA::Real*>(*s.V);
    const CA::Real* wd  = static_cast<const CA::Real*>(*s.WD);
    const CA::Real* elv = static_cast<const CA::Real*>(*s.ELV);
    if (!v || !wd || !elv) return;

    auto cg = s.GRID.caGrid();
    const long long nx = static_cast<long long>(s.GRID.xNum());
    const long long ny = static_cast<long long>(s.GRID.yNum());
    const long long sx = static_cast<long long>(cg.cb_x_size);
    const long long bd = static_cast<long long>(cg.cb_border);

    auto at = [&](long long x, long long y) -> long long
    {
        return (y + bd) * sx + (x + bd);
    };

    CA::Real best = 0.0;
    long long bx = 0, by = 0;

    for (long long y = 0; y < ny; ++y)
        for (long long x = 0; x < nx; ++x)
        {
            const CA::Real a = std::fabs(v[at(x, y)]);
            if (a > best) { best = a; bx = x; by = y; }
        }

    ++s.va_scans;

    const long long key = by * nx + bx;
    bool found = false;
    for (auto& e : s.va_tally)
        if (e.first == key) { ++e.second; found = true; break; }
    if (!found && s.va_tally.size() < 4096)
        s.va_tally.emplace_back(key, 1LL);

    if (best > s.va_worst_seen)
    {
        s.va_worst_seen = best;
        s.va_worst_x = static_cast<int>(bx);
        s.va_worst_y = static_cast<int>(by);
        s.va_worst_wd  = wd [at(bx, by)];
        s.va_worst_elv = elv[at(bx, by)];

        const long long dxs[4] = {-1, 1, 0, 0};
        const long long dys[4] = {0, 0, -1, 1};
        for (int k = 0; k < 4; ++k)
        {
            const long long nxx = bx + dxs[k], nyy = by + dys[k];
            if (nxx < 0 || nxx >= nx || nyy < 0 || nyy >= ny)
            { s.va_worst_nb[k] = 0.0; continue; }
            s.va_worst_nb[k] = elv[at(nxx, nyy)] + wd[at(nxx, nyy)];
        }
    }
}


// ---------------------------------------------------------------------------
// Distribution of the per-cell dt requirement, relative to the global dt.
//
// One pass over the interior per dt update (a few hundred times in a run of
// a million steps), so the cost is immaterial next to what it tells you.
// ---------------------------------------------------------------------------
static void scanDtDistribution(CafloodBMI_Impl& s, CA::Real dtGlobal)
{
    if (dtGlobal <= 0.0) return;

    const CA::Real* pdt = static_cast<const CA::Real*>(*s.PDT);
    const CA::Real* v   = static_cast<const CA::Real*>(*s.V);
    const CA::Real* wd  = static_cast<const CA::Real*>(*s.WD);
    if (!pdt || !v || !wd) return;

    auto cg = s.GRID.caGrid();
    const long long nx = static_cast<long long>(s.GRID.xNum());
    const long long ny = static_cast<long long>(s.GRID.yNum());
    const long long sx = static_cast<long long>(cg.cb_x_size);
    const long long bd = static_cast<long long>(cg.cb_border);

    const double adx = s.alpha * std::min(s.dx, s.dy);

    ++s.dtdist_scans;

    for (long long y = 0; y < ny; ++y)
        for (long long x = 0; x < nx; ++x)
        {
            const long long i = (y + bd) * sx + (x + bd);

            // Dry cells impose no constraint and would dominate the count.
            if (wd[i] <= s.ignore_wd) continue;
            ++s.dtdist_wet;

            double cellDt = static_cast<double>(pdt[i]);

            const double av = std::fabs(static_cast<double>(v[i]));
            if (av > 0.0) cellDt = std::min(cellDt, adx / av);

            const double r = cellDt / static_cast<double>(dtGlobal);

            for (int b = 0; b < CafloodBMI_Impl::kDtBins; ++b)
                if (r < kDtRatios[b]) ++s.dtdist_below[b];
        }
}

#endif  // CAFSWMM_KERNEL_EXCHANGE

static void reportDtBinding(const CafloodBMI_Impl& s)
{
    if (s.dtbind_calls == 0) return;

    const double n = static_cast<double>(s.dtbind_calls);
    auto pct = [&](long long c) { return 100.0 * static_cast<double>(c) / n; };

    std::cout << "\n=====================================\n"
              << "Adaptive dt: which bound is binding\n"
              << "=====================================\n"
              << "dt updates                 : " << s.dtbind_calls << "\n"
              << "  Max DT ceiling           : " << pct(s.dtbind_maxdt)  << " %\n"
              << "  potential_va (sources)   : " << pct(s.dtbind_potva)  << " %\n"
              << "  grid_max_va (velocity)   : " << pct(s.dtbind_gridva) << " %\n"
              << "  possible_dt (per-cell)   : " << pct(s.dtbind_possdt) << " %\n"
              << "smallest dt of the run     : " << s.dtbind_worst
              << " s, set by " << s.dtbind_worst_who << "\n"
              << "  its Max DT               : " << s.dtbind_worst_maxdt  << " s\n"
              << "  its potential_va bound   : " << s.dtbind_worst_potva  << " s\n"
              << "  its grid_max_va bound    : " << s.dtbind_worst_gridva << " s\n"
              << "  its possible_dt bound    : " << s.dtbind_worst_possdt << " s\n";

    if (s.dtdist_wet > 0)
    {
        const double wetAvg = static_cast<double>(s.dtdist_wet)
                            / static_cast<double>(std::max(1LL, s.dtdist_scans));

        std::cout << "-------------------------------------\n"
                  << "How many cells need the small step?\n"
                  << "  mean wet cells per scan     : "
                  << static_cast<long long>(wetAvg) << "\n"
                  << "  (f = fraction of wet cells whose own dt bound is "
                     "below R x the global dt;\n"
                  << "   two-level LTS speedup = R / ((1-f) + f*R))\n\n"
                  << "     R      f (%)    cells    LTS speedup\n";

        for (int b = 0; b < CafloodBMI_Impl::kDtBins; ++b)
        {
            const double f = static_cast<double>(s.dtdist_below[b])
                           / static_cast<double>(s.dtdist_wet);
            const double R = kDtRatios[b];
            const double sp = R / ((1.0 - f) + f * R);

            std::cout << "   " << (R < 10 ? "  " : (R < 100 ? " " : ""))
                      << R << "x   " << (100.0 * f) << "      "
                      << static_cast<long long>(f * wetAvg)
                      << "        " << sp << "x\n";
        }

        // The verdict, read off the 10x row.
        const double f10 = static_cast<double>(s.dtdist_below[4])
                         / static_cast<double>(s.dtdist_wet);
        std::cout << "\n";
        if (f10 < 0.02)
            std::cout << "  -> f is TINY. Two-level LTS would recover almost "
                         "the whole step-count gap, and the fine set is small "
                         "enough that the sub-cycling is nearly free.\n";
        else if (f10 < 0.10)
            std::cout << "  -> f is small. Two-level LTS is worth building; "
                         "expect most but not all of the gap.\n";
        else
            std::cout << "  -> f is LARGE. The restrictive cells are not a "
                         "small set, so LTS redistributes cost rather than "
                         "removing it. Fix what puts cells in the tail "
                         "instead.\n";
        std::cout << "-------------------------------------\n";
    }

    if (s.va_scans > 0 && s.va_worst_x >= 0)
    {
        std::cout << "-------------------------------------\n"
                  << "Cell holding the maximum velocity\n"
                  << "  scans (grid_max_va binding) : " << s.va_scans << "\n"
                  << "  worst cell                  : x=" << s.va_worst_x
                  << " y=" << s.va_worst_y << "\n"
                  << "  its |v|                     : " << s.va_worst_seen
                  << " m/s\n"
                  << "  its depth                   : " << s.va_worst_wd
                  << " m\n"
                  << "  its ground / water surface  : " << s.va_worst_elv
                  << " / " << (s.va_worst_elv + s.va_worst_wd) << " m\n"
                  << "  neighbour water surfaces    : "
                  << s.va_worst_nb[0] << " " << s.va_worst_nb[1] << " "
                  << s.va_worst_nb[2] << " " << s.va_worst_nb[3] << " m\n";

        long long top = 0, totalTallied = 0;
        std::size_t topIdx = 0;
        for (std::size_t i = 0; i < s.va_tally.size(); ++i)
        {
            totalTallied += s.va_tally[i].second;
            if (s.va_tally[i].second > top)
            { top = s.va_tally[i].second; topIdx = i; }
        }

        if (totalTallied > 0)
        {
            const long long nx = static_cast<long long>(s.GRID.xNum());
            const long long key = s.va_tally[topIdx].first;
            std::cout << "  distinct argmax cells       : "
                      << s.va_tally.size() << "\n"
                      << "  busiest cell                : x=" << (key % nx)
                      << " y=" << (key / nx) << ", "
                      << (100.0 * static_cast<double>(top)
                          / static_cast<double>(totalTallied))
                      << " % of scans\n";
        }

        if (s.va_worst_seen > 10.0)
            std::cout << "  -> |v| above 10 m/s is not flow in a 2 m cell. "
                         "This bound is being set by a NUMERICAL SPIKE, so "
                         "raising Alpha scales a number that does not mean "
                         "what it says. Find what produces the spike first.\n";
    }

    if (s.pdt_scans > 0 && s.pdt_worst_x >= 0)
    {
        std::cout << "-------------------------------------\n"
                  << "Cell holding the per-cell minimum\n"
                  << "  scans (possible_dt binding) : " << s.pdt_scans << "\n"
                  << "  worst cell                  : x=" << s.pdt_worst_x
                  << " y=" << s.pdt_worst_y << "\n"
                  << "  its PDT                     : " << s.pdt_worst_seen
                  << " s\n"
                  << "  its depth                   : " << s.pdt_worst_wd
                  << " m\n"
                  << "  its ground / water surface  : " << s.pdt_worst_elv
                  << " / " << (s.pdt_worst_elv + s.pdt_worst_wd) << " m\n"
                  << "  neighbour water surfaces    : "
                  << s.pdt_worst_nb[0] << " " << s.pdt_worst_nb[1] << " "
                  << s.pdt_worst_nb[2] << " " << s.pdt_worst_nb[3] << " m\n";

        // How concentrated is it? Report the busiest cell and its share.
        long long top = 0, totalTallied = 0;
        std::size_t topIdx = 0;
        for (std::size_t i = 0; i < s.pdt_tally.size(); ++i)
        {
            totalTallied += s.pdt_tally[i].second;
            if (s.pdt_tally[i].second > top)
            { top = s.pdt_tally[i].second; topIdx = i; }
        }

        if (totalTallied > 0)
        {
            const long long nx = static_cast<long long>(s.GRID.xNum());
            const long long key = s.pdt_tally[topIdx].first;
            std::cout << "  distinct argmin cells       : "
                      << s.pdt_tally.size() << "\n"
                      << "  busiest cell                : x=" << (key % nx)
                      << " y=" << (key / nx) << ", "
                      << (100.0 * static_cast<double>(top)
                          / static_cast<double>(totalTallied))
                      << " % of scans\n";

            if (s.pdt_tally.size() <= 8)
                std::cout << "  -> the minimum sits on a HANDFUL of fixed "
                             "cells. A local treatment (sub-cycling them, or "
                             "excluding quasi-static deep water from the "
                             "reduction) would recover the step for the rest "
                             "of the domain.\n";
            else
                std::cout << "  -> the minimum MOVES around the domain. There "
                             "is no small fixed set to treat locally; the "
                             "criterion itself, or Slope Tolerance, is the "
                             "lever.\n";
        }
    }

    if (pct(s.dtbind_gridva) > 50.0)
        std::cout << "-> dt is set by the MAXIMUM VELOCITY on the grid. One "
                     "cell sets the step for the whole domain. Alpha scales "
                     "this bound directly, and anything that creates a sharp "
                     "local water-level gradient (a surcharging node cell, a "
                     "steep wet front) shows up here.\n";
    else if (pct(s.dtbind_possdt) > 50.0)
        std::cout << "-> dt is set by the PER-CELL criterion, which is where "
                     "Slope Tolerance enters. Smoothing the coupling will not "
                     "help; look at where the per-cell minimum sits.\n";
    else if (pct(s.dtbind_potva) > 50.0)
        std::cout << "-> dt is set by the SOURCE TERMS (rain, inflow, water "
                     "level). Note the surface <-> sewer exchange does NOT "
                     "contribute to this bound, so the coupling is not what "
                     "is holding dt down.\n";

    std::cout << "=====================================\n";
}

// ---------------------------------------------------------------------------
// CafloodBMI constructor / destructor
// ---------------------------------------------------------------------------

CafloodBMI::CafloodBMI()
    : m_impl(new CafloodBMI_Impl())
{
}

CafloodBMI::~CafloodBMI() = default;



void CafloodBMI::enableRain()
{
    m_impl->rainEnabled = true;
}


void CafloodBMI::disableRain()
{
    m_impl->rainEnabled = false;
}

void CafloodBMI::setStepVolumes(double drained, double surcharged)
{
    auto& s = *m_impl;
    s.V_drain_step_member     = drained;
    s.V_surcharge_step_member = surcharged;
}

// ---------------------------------------------------------------------------
// Chen et al. (2007) synchronisation hooks
// ---------------------------------------------------------------------------

double CafloodBMI::getCurrentTime() const
{
    return m_impl->t;
}

double CafloodBMI::getNaturalDt() const
{
    const auto& s = *m_impl;
    return s.dt_clipped ? static_cast<double>(s.dt_natural)
                        : static_cast<double>(s.dt);
}

void CafloodBMI::clipNextDt(double maxDt)
{
    auto& s = *m_impl;

    if (maxDt <= 0.0) return;
    if (maxDt >= s.dt) return;

    // Keep the natural adaptive dt so that finalizeStep() can restore it
    // before computeDT() runs.
    if (!s.dt_clipped)
    {
        s.dt_natural = s.dt;
        s.dt_clipped = true;
    }

    s.dt = static_cast<CA::Real>(maxDt);
}

// ---------------------------------------------------------------------------
// initialize()
// ---------------------------------------------------------------------------

void CafloodBMI::initialize(
    const ArgsData& ad, Setup& setup, CA::AsciiGrid<CA::Real>& eg,
    const std::vector<SpatialTemporal>& sts,
    const std::vector<RainEvent>& res, const std::vector<WLEvent>& wles,
    const std::vector<IEvent>& ies,
    const std::vector<TimePlot>& tps, std::vector<RasterGrid>& rgs,
    CA::CellBuffReal** timeGrid, double& thresholdDepth,
    double& currentTime, CA::State& resultcode,
    bool& abortIt, SpatialTemporalDense& _std, bool preProcessing)
{
    auto& s = *m_impl;

    s.p_ad             = &ad;
    s.p_setup          = &setup;
    s.p_eg             = &eg;
    s.p_sts            = &sts;
    s.p_res            = &res;
    s.p_wles           = &wles;
    s.p_ies            = &ies;
    s.p_tps            = &tps;
    s.p_rgs            = &rgs;
    s.p_timeGrid       = timeGrid;
    s.p_thresholdDepth = &thresholdDepth;
    s.p_currentTime    = &currentTime;
    s.p_resultcode     = &resultcode;
    s.p_abortIt        = &abortIt;
    s.p_std            = &_std;
    s.m_preProcessing  = preProcessing;

    if (preProcessing) {
        if (setup.output_computation) {
            std::cout << "Pre-processing : " << setup.sim_name << std::endl;
            std::cout << "------------------------------------------" << std::endl;
        }
        if (setup.output_console) {
            time_t t_now = time(0); struct tm* now = localtime(&t_now);
            std::cout << "Simulation : " << setup.sim_name << std::endl;
            std::cout << "Model      : " << setup.model_type << std::endl;
            std::cout << "Date Start : " << (now->tm_year+1900) << "-" << (now->tm_mon+1) << '-' << now->tm_mday
                      << " " << now->tm_hour << ":" << now->tm_min << ":" << now->tm_sec << std::endl;
            std::cout << "------------------------------------------" << std::endl;
        }
        if (setup.loadTerrain) eg.readAsciiGrid(setup.elevation_ASCII);
        else eg.copyData(setup.eg);
    }

    s.outputNoData = -1;

    switch (setup.model_type) {
    case MODEL::WCA2Dv1: case MODEL::WCA2Dv2: break;
    case MODEL::Diffusive: case MODEL::Inertial:
        std::cout << "ATTENTION: The model " << setup.model_type << " is EXPERIMENTAL!" << std::endl;
        break;
    default:
        std::cerr << "Error the simulation does not support the model: " << setup.model_type << std::endl;
        return;
    }

    if (setup.output_console) {
        time_t t_now = time(0); struct tm* now = localtime(&t_now);
        std::cout << "Simulation : " << setup.sim_name << std::endl;
        std::cout << "Model      : " << setup.model_type << std::endl;
        std::cout << "Date Start : " << (now->tm_year+1900) << "-" << (now->tm_mon+1) << '-' << now->tm_mday
                  << " " << now->tm_hour << ":" << now->tm_min << ":" << now->tm_sec << std::endl;
        std::cout << "------------------------------------------" << std::endl;
    }

    // ---- CA GRID ----
    if (preProcessing) {
        CA::AsciiGrid<CA::Real> grid;
        grid.ncols = eg.ncols+2; grid.nrows = eg.nrows+2;
        grid.xllcorner = eg.xllcorner - eg.cellsize;
        grid.yllcorner = eg.yllcorner - eg.cellsize;
        grid.cellsize = eg.cellsize; grid.nodata = eg.nodata;
        s.GRID = CA::Grid(grid.ncols, grid.nrows, grid.cellsize,
                          grid.xllcorner, grid.yllcorner, ad.args.active());
        s.GRID.setDataDir(ad.data_dir);
    } else {
        s.GRID = CA::Grid(ad.data_dir, setup.preproc_name+"_Grid", "0", ad.args.active());
        if (setup.output_console) std::cout << "Loaded Grid data" << std::endl;
    }
    if (setup.output_console) { std::cout << "-----------------" << std::endl; s.GRID.printInfo(std::cout); std::cout << "-----------------" << std::endl; }
    s.GRID.setCAPrint(false);

    // ---- domains ----
    s.fullbox = s.GRID.box();
    s.fulldomain.add(s.fullbox);
    s.borders.addSegment(CA::Top); s.borders.addSegment(CA::Bottom);
    s.borders.addSegment(CA::Right); s.borders.addSegment(CA::Left);
    s.borders.addCorner(CA::TopLeft); s.borders.addCorner(CA::TopRight);
    s.borders.addCorner(CA::BottomLeft); s.borders.addCorner(CA::BottomRight);
    s.realbox = CA::Box(s.GRID.box().x()+1, s.GRID.box().y()+1, s.GRID.box().w()-2, s.GRID.box().h()-2);
    s.realdomain.add(s.realbox);
    s.seqdomain = CA::BoxList(s.fullbox);

    // ---- ELV ----
    s.ELV.reset(new CA::CellBuffReal(s.GRID));
    if (setup.timeGridOut) {
        (*timeGrid) = new CA::CellBuffReal(s.GRID);
        (*timeGrid)->fill(s.fullbox, s.outputNoData);
    }
    s.ELV->bordersValue(s.borders, eg.nodata);
    s.ELV->fill(s.fulldomain, eg.nodata);

    if (preProcessing) {
        s.ELV->insertData(s.realbox, &eg.data[0], eg.ncols, eg.nrows);
        if (sts.size() < 3) { std::cerr << "Error while processing spatial temporal data" << std::endl; return; }
        if (setup.addHeights) {
            CA::TableReal ADDED_HEIGHTS(s.GRID, setup.addedHeight.size());
            ADDED_HEIGHTS.update(0, setup.addedHeight.size(), &setup.addedHeight[0], setup.addedHeight.size());
            CA::CellBuffState BUILDING_MASK(s.GRID);
            BUILDING_MASK.insertData(s.realbox, &(setup.heightAdjustmentMap->data[0]),
                                     setup.heightAdjustmentMap->ncols, setup.heightAdjustmentMap->nrows);
            CA::Execute::function(s.fulldomain, addHeight, s.GRID, *s.ELV, BUILDING_MASK, ADDED_HEIGHTS);
            delete(setup.heightAdjustmentMap);
        }
        if (setup.latlong) {
            if (setup.output_console) std::cout << "Prepare Geographic Coordinate System" << std::endl;
            CA::CellBuffReal RATIO(s.GRID);
            CA::Real Rval = 6371;
            CA::Real dyval = std::abs(s.GRID.length()*(PI/180.0)*Rval*1000);
            CA::Real l = s.GRID.length()*(PI/180.0);
            CA::Execute::function(s.fulldomain, geoRatio, s.GRID, RATIO, dyval, Rval, l);
        }
    } else {
        if (!s.ELV->loadData(setup.preproc_name+"_ELV", "0")) {
            std::cerr << "Error while loading the Elevation pre-processed file" << std::endl; return;
        }
    }

    s.high_elv = 90000;
    s.ELV->sequentialOp(s.fulldomain, s.high_elv, CA::Seq::Max);
    if (setup.output_console) { std::cout << "Loaded Elevation data" << std::endl; std::cout << "Highest elevation = " << s.high_elv << std::endl; }

    CA::BoxList dd;
    if (setup.decompose_domain) {
        CA::domainDecomposition(s.GRID.box(), *s.ELV, eg.nodata, setup.decompose_eff, 200, dd);
        setup.ignore_upstream = false; setup.expand_domain = false;
    }

    // ---- cell buffers ----
    s.WD.reset(new CA::CellBuffReal(s.GRID));
    s.V.reset(new CA::CellBuffReal(s.GRID));
    s.A.reset(new CA::CellBuffReal(s.GRID));
    s.DRAIN_VOL.reset(new CA::CellBuffReal(s.GRID));
    s.WD->clear(); s.V->clear(); s.A->clear(); s.DRAIN_VOL->clear();

    // ---- cell buffers for pollutant mass balance ----
    s.Bu.reset(new CA::CellBuffReal(s.GRID));  // 	Dry Buildup Surface Mass: Inactive accumulated surface mass (kg).
    s.Md.reset(new CA::CellBuffReal(s.GRID));  // 	Water Column Mass Pool: Active mass dissolved or suspended in water (kg).
    s.Ci.reset(new CA::CellBuffReal(s.GRID));  // 	Active water concentration of pollutant in kg/m3.
    s.Bu->clear(); s.Md->clear(); s.Ci->clear();    


    s.PMASK1.reset(new CA::CellBuffState(s.GRID));
    s.PMASK2_raw = s.PMASK1.get();  // default alias

    if (setup.latlong) {
        s.PRATIO.reset(new CA::CellBuffReal(s.GRID));
        if (!s.PRATIO->loadData(setup.preproc_name+"_RATIO", "0")) {
            std::cerr << "Error while loading Geographic Coordinate data" << std::endl; return;
        }
    }
    if (setup.model_type != MODEL::WCA2Dv1) {
        s.PDT.reset(new CA::CellBuffReal(s.GRID));
        s.PDT->fill(s.fulldomain, setup.time_updatedt);
    }

    // ---- edge buffers ----
    s.OUTF1.reset(new CA::EdgeBuffReal(s.GRID));
    s.OUTF2.reset(new CA::EdgeBuffReal(s.GRID));
    s.OUTF1->clear(); s.OUTF2->clear();
    s.POUTF1 = s.OUTF1.get(); s.POUTF2 = s.OUTF2.get();

    if (setup.model_type == MODEL::WCA2Dv1) {
        s.PTOT.reset(new CA::EdgeBuffReal(s.GRID));
        s.PTOT->clear();
    }

    // ---- edge buffers for pollutant mass balance ----
    s.Madv.reset(new CA::EdgeBuffReal(s.GRID));  //   Advective Mass Flux of pollutants
    s.Mdis.reset(new CA::EdgeBuffReal(s.GRID));  //   Dispersive Mass Flux of pollutants
    s.MTOT.reset(new CA::EdgeBuffReal(s.GRID));  //   Total Interface Mass Transfer
    s.Madv->clear(); s.Mdis->clear(); s.MTOT->clear();


    // ---- alarms ----
    s.OUTFALARMS.reset(new CA::Alarms(s.GRID, caNeighbours+1));
    s.VELALARMS.reset(new CA::Alarms(s.GRID, 1));

    // ---- scalar values ----
    s.iter = 0; s.t = setup.time_start; s.dt = setup.time_maxdt; s.dtn1 = 0.0;
    s.nodata = eg.nodata;
    *s.p_currentTime = s.t;
    s.t_end_events = setup.time_start;
    s.ignore_wd = setup.ignore_wd; s.tol_delwl = setup.tolerance;
    s.tol_va = std::min(setup.ignore_wd, static_cast<CA::Real>(0.001));
    s.tol_slope = setup.tol_slope/100;
    s.period_time_dt = setup.time_updatedt; s.time_dt = s.t + s.period_time_dt;
    s.iter_dt = 0; s.start_updatedt = 0.0; s.previous_dt = s.dt; s.dtfrac = 1;
    s.alpha = setup.time_alpha; s.rough = setup.roughness_global;
    s.oiter = 0; s.minodt = setup.time_maxdt; s.maxodt = 0.0; s.avgodt = 0.0;
    s.time_output = s.t + setup.output_period;
    s.rain_volume = 0; s.inflow_volume = 0; s.wd_volume = 0; s.inf_volume = 0;
    s.vamax = 0; s.possible_dt = 0; s.upstr_elv = s.high_elv; s.potential_va = 0;
    s.R = 6371; s.dy = s.GRID.length(); s.dx = s.GRID.length();
    s.V_surface_start = 0; s.V_surface_end = 0;
    s.V_drain_step_member = 0; s.V_surcharge_step_member = 0;s.Buildup = 0; s.Washoff = 0; s.MassBalance = 0;

    // Buildup and washoff parameters for TSS (Total Suspended Solids)
    // Base literature values (Shanghai roof calibration, SWMM exponential B/W):
    //   C1 = 355 kg/ha, C2 = 0.4 /day, C3 = 0.074 (mm/h)^-1.3 h^-1, C4 = 1.3
    // Converted into this codebase's units: Bmax in kg/m^2 (area is m^2),
    // washoff_k rescaled for q in m/s and dt in seconds.

    s.buildup_Bmax = 0.0355;   // kg/m^2  (355 kg/ha / 10,000)
    s.buildup_k    = 0.4;      // day^-1  (no conversion needed, dt already handled in days)
    s.washoff_k    = 6866.0;   // rescaled from C3=0.074 for q in m/s, dt in s
    s.washoff_n    = 1.3;      // dimensionless, unchanged

    s.dispersion_nu = 0.3;     // fine as-is, within your cited 0.15-0.60 range

    s.q_thresh = 2.8e-8;       // m/s, about 0.1 mm/hr, below which the runoff is ignored

    s.decay_k = 0.0;           // 1/day, set to 0 for no decay; adjust as needed for pollutant decay


    if (setup.latlong) {
        s.dy = std::abs(s.GRID.length()*(PI/180.0)*s.R*1000);
        CA::Real midcoo = s.GRID.yCoo() + s.GRID.yNum()/2*s.GRID.length();
        s.dx = std::abs((s.GRID.length()*(PI/180.0))*std::cos(midcoo*(PI/180.0))*s.R*1000);
        if (setup.output_console) {
            std::cout << "DX : " << s.dx << std::endl; std::cout << "DY : " << s.dy << std::endl;
        }
    }

    // ---- MASK ----
    CA::createCellMask(s.fulldomain, s.GRID, *s.ELV, *s.PMASK1, s.nodata);
    CA::Execute::function(s.fulldomain, setBoundaryEle, s.GRID, *s.ELV, *s.PMASK1, setup.boundary_elv);

    // ---- Spatial/Temporal bits layout ----
    if (sts.size() < 3) { std::cerr << "Error while processing spatial temporal data" << std::endl; return; }
    int mask_free_bits = 32 - (caNeighbours+1) - 2;
    s.bits_pos.resize(6);
    int rough_bits = getNumberBits(sts[0].seqs.size());
    int rain_bits  = getNumberBits(sts[1].seqs.size());
    int inf_bits   = getNumberBits(sts[2].seqs.size());
    if ((rain_bits+inf_bits) > mask_free_bits) { std::cerr << "Too many values in ST rain or infiltration" << std::endl; return; }

    if ((rough_bits+rain_bits+inf_bits) <= mask_free_bits) {
        s.bits_pos[0] = (caNeighbours+1); s.bits_pos[1] = s.bits_pos[0]+rough_bits;
        s.bits_pos[2] = s.bits_pos[1];    s.bits_pos[3] = s.bits_pos[2]+rain_bits;
        s.bits_pos[4] = s.bits_pos[3];    s.bits_pos[5] = s.bits_pos[4]+inf_bits;
    } else {
        s.PMASK2.reset(new CA::CellBuffState(s.GRID));
        s.PMASK2->copy(*s.PMASK1);
        s.PMASK2_raw = s.PMASK2.get();
        s.bits_pos[0] = (caNeighbours+1); s.bits_pos[1] = s.bits_pos[0]+rough_bits;
        s.bits_pos[2] = (caNeighbours+1); s.bits_pos[3] = s.bits_pos[2]+rain_bits;
        s.bits_pos[4] = s.bits_pos[3];    s.bits_pos[5] = s.bits_pos[4]+inf_bits;
    }

    // ---- Tables ----
    s.ROUGH.reset(new CA::TableReal(s.GRID, sts[0].seqs.size()));
    s.RAIN.reset(new CA::TableReal(s.GRID, sts[1].seqs.size()));
    s.INF.reset(new CA::TableReal(s.GRID, sts[2].seqs.size()));

    // ---- Spatial Temporal load ----
    if (preProcessing) {
        loadAndPopulateSpatialTemporalMap(s.GRID, sts[0], *s.PMASK1,     s.bits_pos[0], s.bits_pos[1], setup.loadRoughnesses);
        loadAndPopulateSpatialTemporalMap(s.GRID, sts[1], *s.PMASK2_raw, s.bits_pos[2], s.bits_pos[3], setup.loadSpatialRain);
        loadAndPopulateSpatialTemporalMap(s.GRID, sts[2], *s.PMASK2_raw, s.bits_pos[4], s.bits_pos[5], setup.loadSpatialInfiltrations);
        if (_std.map_filenames.size() > 1 || setup.loadSpatialRainDense == false) {
#ifndef CAAPI_GDAL_OPTION
            if (loadSpatialTemporalDenseData(s.GRID, _std, s.realbox, setup.loadSpatialRainDense) != 0)
#else
            if (loadSpatialTemporalDenseData(s.GRID, _std, s.realbox, !setup.rainNetCDF) != 0)
#endif
            { std::cerr << "Error while Loading Spatiotemporal Dense data" << std::endl; return; }
            if (setup.output_console) std::cout << "Loaded Spatiotemporal Dense data" << std::endl;
        }
    } else {
        populateSpatialTemporalIndices(s.GRID, sts[0], *s.PMASK1,     s.bits_pos[0], s.bits_pos[1], setup.preproc_name+"_ROUGH", "0");
        populateSpatialTemporalIndices(s.GRID, sts[1], *s.PMASK2_raw, s.bits_pos[2], s.bits_pos[3]);
        populateSpatialTemporalIndices(s.GRID, sts[2], *s.PMASK2_raw, s.bits_pos[4], s.bits_pos[5], setup.preproc_name+"_INF", "0");
    }

    // ---- ST managers ----
    s.strough.reset(new STRough(s.GRID, sts[0]));
    s.strain.reset(new STRain(s.GRID, sts[1]));
    s.stinf.reset(new STInf(s.GRID, sts[2]));
    s.strain->addDomain(s.compdomain);
    if (setup.check_vols) s.strain->analyseArea(*s.WD, *s.PMASK1, s.fulldomain);
    s.useInfiltration = s.stinf->needed();

    if (setup.output_console) {
        std::cout << "Number bits for roughness    : " << rough_bits << std::endl;
        std::cout << "Number bits for rain         : " << rain_bits  << std::endl;
        std::cout << "Number bits for infiltration : " << inf_bits   << std::endl;
        std::cout << "New buffer allocated         : " << (s.PMASK2 ? "yes" : "no") << std::endl;
        std::cout << "Infiltration computation     : " << (s.useInfiltration ? "yes" : "no") << std::endl;
    }

    // ---- Event managers ----
    s.wl_manager.reset(new WaterLevelManager(s.GRID, wles));
    s.wl_manager->addDomain(s.compdomain);
    s.wl_manager->getElevation(*s.ELV);
    if (setup.check_vols) s.wl_manager->analyseArea(*s.WD, *s.PMASK1, s.fulldomain, s.PRATIO.get(), s.dy);

    s.rain_manager.reset(new RainManager(s.GRID, res));
    s.rain_manager->addDomain(s.compdomain);
    if (setup.check_vols) s.rain_manager->analyseArea(*s.WD, *s.PMASK1, s.fulldomain, s.PRATIO.get(), s.dy);

    s.STD_manager.reset(new STRainDense(s.GRID, _std));
    s.STD_manager->addDomain(s.compdomain);
    if (setup.check_vols) s.STD_manager->analyseArea(*s.WD, *s.PMASK1, s.fulldomain);

    s.inflow_manager.reset(new InflowManager(s.GRID, ies));
    s.inflow_manager->addDomain(s.compdomain);
    if (setup.check_vols) s.inflow_manager->analyseArea(*s.WD, *s.PMASK1, s.fulldomain, s.PRATIO.get(), s.dy);

    // ---- Time plots and raster grid ----
    std::string basefilename = ad.output_dir + ad.sdir + setup.short_name;
    s.tp_manager.reset(new TPManager(s.GRID, *s.ELV, tps, basefilename, setup.timeplot_files));
    s.rg_manager.reset(new RGManager(s.GRID, rgs, basefilename, setup.rastergrid_files));
    s.rgdatas.resize(rgs.size());
    for (size_t i = 0; i < rgs.size(); ++i) {
        std::string filename = ad.output_dir + ad.sdir + setup.short_name + "_" + setup.rastergrid_files[i];
        initRGData(filename, s.GRID, s.nodata, rgs[i], s.rgdatas[i], s.rgpeak);
    }
    s.tsplot_owned.reset(new TSPlot(basefilename + "_ts.csv", setup.ts_plot));
    s.tsplot = s.tsplot_owned.get();
    s.wb_csv_owned.reset(new WaterBalanceCSVLogger(basefilename));
    s.wb_csv = s.wb_csv_owned.get();

    // ---- Clear buffers ----
    s.OUTF1->clear(); s.OUTF2->clear(); s.A->clear(); s.V->clear(); s.WD->clear();
    s.Bu->clear(); s.Md->clear(); s.Ci->clear();   
    s.Madv->clear(); s.Mdis->clear(); s.MTOT->clear();

    // ---- Hot start ----
    if (setup.hotStart) {
        s.WD->insertData(s.realbox, &(setup.startingDepths->data[0]),
                         setup.startingDepths->ncols, setup.startingDepths->nrows);
        CA::Box initialWettedBox = findWettedArea((*setup.startingDepths), s.GRID);
        s.compdomain.add(initialWettedBox);
        delete(setup.startingDepths);
    }

    if (!setup.expand_domain) { s.compdomain.clear(); s.compdomain.add(s.fullbox); }
    else { s.seqdomain = s.compdomain; }

    if (setup.decompose_domain) { s.compdomain = dd; }

    // ---- Hot start: initial VA and dt ----
    if (setup.hotStart) {
        switch (setup.model_type) {
        case MODEL::WCA2Dv1:
            s.V->clear(); s.A->clear();
            if (setup.latlong)
                CA::Execute::function(s.compdomain, velocityWCA2Dv1GEO, s.GRID, *s.V, *s.A, *s.WD, *s.ELV, *s.PTOT, *s.PMASK1,
                                      *s.VELALARMS, *s.ROUGH, s.bits_pos[0], s.bits_pos[1], s.tol_va, s.period_time_dt, s.upstr_elv, *s.PRATIO, s.dy);
            else
                CA::Execute::function(s.compdomain, velocityWCA2Dv1, s.GRID, *s.V, *s.A, *s.WD, *s.ELV, *s.PTOT, *s.PMASK1,
                                      *s.VELALARMS, *s.ROUGH, s.bits_pos[0], s.bits_pos[1], s.tol_va, s.period_time_dt, s.upstr_elv);
            s.PTOT->clear(); break;
        case MODEL::WCA2Dv2:
            s.V->clear(); s.A->clear();
            if (!setup.latlong)
                CA::Execute::function(s.compdomain, velocityDiffusivev2, s.GRID, *s.V, *s.A, *s.PDT,
                                      *s.WD, *s.ELV, *s.POUTF2, *s.PMASK1, *s.VELALARMS,
                                      *s.ROUGH, s.bits_pos[0], s.bits_pos[1], s.tol_va, s.tol_slope, s.dt, s.upstr_elv);
            break;
        case MODEL::Diffusive:
            s.V->clear(); s.A->clear();
            if (!setup.latlong)
                CA::Execute::function(s.compdomain, velocityDiffusive, s.GRID, *s.V, *s.A, *s.PDT,
                                      *s.WD, *s.ELV, *s.POUTF2, *s.PMASK1, *s.VELALARMS,
                                      *s.ROUGH, s.bits_pos[0], s.bits_pos[1], s.tol_va, s.tol_slope, s.dt, s.upstr_elv);
            break;
        case MODEL::Inertial:
            if (!setup.latlong)
                CA::Execute::function(s.compdomain, velocityInertial, s.GRID, *s.V, *s.A, *s.PDT,
                                      *s.WD, *s.ELV, *s.POUTF2, *s.PMASK1, *s.VELALARMS, s.tol_va, s.alpha, s.dt, s.upstr_elv);
            break;
        }
        s.V->sequentialOp(s.seqdomain, s.vamax, CA::Seq::MaxAbs);
    }

    // ---- potential_va and dt ----
    s.potential_va = 0.0;
    s.potential_va = std::max(s.potential_va, s.rain_manager->potentialVA(s.t, s.period_time_dt));
    s.potential_va = std::max(s.potential_va, s.inflow_manager->potentialVA(s.t, s.period_time_dt));
    s.potential_va = std::max(s.potential_va, s.wl_manager->potentialVA(s.t, s.period_time_dt));
    s.potential_va = std::max(s.potential_va, s.strain->potentialVA(s.t, s.period_time_dt));
    s.potential_va = std::max(s.potential_va, s.STD_manager->potentialVA(s.t, s.period_time_dt));
    s.dtn1 = std::min(setup.time_maxdt, s.alpha * std::min(s.dx, s.dy) / s.potential_va);

    if (setup.hotStart) {
        CA::Real grid_max_va = s.vamax;
        switch (setup.model_type) {
        case MODEL::WCA2Dv1:
            s.dtn1 = std::min(s.dtn1, s.alpha * std::min(s.dx, s.dy) / grid_max_va); break;
        case MODEL::WCA2Dv2:
            s.dtn1 = setup.time_maxdt;
            s.PDT->sequentialOp(s.seqdomain, s.possible_dt, CA::Seq::Min);
            s.dtn1 = std::min(s.dtn1, s.alpha * std::min(s.dx, s.dy) / s.potential_va);
            s.dtn1 = std::min(s.dtn1, s.alpha * std::min(s.dx, s.dy) / grid_max_va);
            s.dtn1 = std::min(s.dtn1, s.possible_dt);
            tallyDtBinding(s, setup.time_maxdt,
                           s.alpha * std::min(s.dx, s.dy) / s.potential_va,
                           s.alpha * std::min(s.dx, s.dy) / grid_max_va,
                           s.possible_dt, true);
#ifndef CAFSWMM_KERNEL_EXCHANGE
            if (s.dtn1 >= s.possible_dt) scanWorstPdtCell(s);
            if (s.dtn1 >= s.alpha * std::min(s.dx, s.dy) / grid_max_va)
                scanWorstVaCell(s);
            scanDtDistribution(s, s.dtn1);
#endif
            s.PDT->fill(s.fulldomain, setup.time_updatedt); break;
        case MODEL::Diffusive: case MODEL::Inertial:
            s.dtn1 = setup.time_maxdt;
            s.PDT->sequentialOp(s.seqdomain, s.possible_dt, CA::Seq::Min);
            s.dtn1 = std::min(s.dtn1, s.alpha * std::min(s.dx, s.dy) / s.potential_va);
            s.dtn1 = std::min(s.dtn1, s.possible_dt); break;
        }
    }

    computeDT(s.dt, s.dtfrac, s.dtn1, setup);
    s.iter_dt = floor(setup.time_updatedt / s.dt + 0.5);

    s.rain_manager->prepare(s.t, s.period_time_dt, s.dt);
    s.inflow_manager->prepare(s.t, s.period_time_dt, s.dt);
    s.wl_manager->prepare(s.t, s.period_time_dt, s.dt);
    s.STD_manager->prepare(s.t, s.period_time_dt, s.dt);

    s.strough->update(*s.ROUGH, s.t, s.period_time_dt, s.dt, s.rough, setup.model_type);
    s.strain->update(*s.RAIN,  s.t, s.period_time_dt, s.dt);
    s.stinf->update(*s.INF,    s.t, s.period_time_dt, s.dt);

    s.t_end_events = std::max(s.t_end_events, s.rain_manager->endTime());
    s.t_end_events = std::max(s.t_end_events, s.inflow_manager->endTime());
    s.t_end_events = std::max(s.t_end_events, s.wl_manager->endTime());
    s.t_end_events = std::max(s.t_end_events, s.strain->endTime());
    s.t_end_events = std::max(s.t_end_events, s.STD_manager->endTime());

    if (setup.output_console)
        std::cout << "The events will end at " << s.t_end_events << " (s)" << std::endl;

    s.boundary = (setup.rast_boundary) ? 1 : 0;

    if (setup.output_console && setup.output_computation)
        std::cout << "Initialisation time taken (s) = " << s.total_timer->millisecond() / 1000.0 << std::endl;
    if (setup.output_console) std::cout << "Start main loop" << std::endl;

    s.checkbox = setup.expand_domain;
    s.UpdatePEAK = false;
    s.RGwritten  = false;
}

// ---------------------------------------------------------------------------
// isDone()
// ---------------------------------------------------------------------------

bool CafloodBMI::isDone() const
{
    auto& s = *m_impl;
    return !(s.iter < s.p_setup->time_maxiters && s.t < s.p_setup->time_end);
}

// ---------------------------------------------------------------------------
// update()
// ---------------------------------------------------------------------------

void CafloodBMI::update()
{
    auto& s = *m_impl;
    Setup& setup = *s.p_setup;

#ifdef CA2D_MPI
    s.WD->syncSubGrids();
#endif

    s.UpdatePEAK = false;
    s.RGwritten  = false;

    if (setup.expand_domain) { s.OUTFALARMS->deactivateAll(); s.OUTFALARMS->set(); }

    if (setup.output_console && s.t >= s.time_output) {
        outputConsole(s.iter, s.oiter, s.t, s.dt, s.avgodt, s.minodt, s.maxodt, s.vamax, s.upstr_elv, s.compdomain, setup);
        s.oiter = 0; s.avgodt = 0.0; s.minodt = setup.time_maxdt; s.maxodt = 0.0;
        s.time_output += setup.output_period;
        if (setup.check_vols) {
            s.WD->sequentialOp(s.fulldomain, s.wd_volume, CA::Seq::Add);
            s.wd_volume *= s.dx * s.dy;
            std::cout << "RAIN = " << s.rain_volume << " INFLOW = " << s.inflow_volume
                      << " INFILT = " << -s.inf_volume << " WD = " << s.wd_volume << std::endl;
        }
        if (setup.output_computation)
            std::cout << "Partial run time taken (s) = " << s.total_timer->millisecond() / 1000.0 << std::endl;
        s.Buildup = 0.0;
        s.Washoff = 0.0;

        CA::Real Cmax = 0.0;

        s.Bu->sequentialOp(s.fulldomain, s.Buildup, CA::Seq::Add);
        s.Md->sequentialOp(s.fulldomain, s.Washoff, CA::Seq::Add);
        s.Ci->sequentialOp(s.fulldomain, Cmax, CA::Seq::Max);

        std::cout
            << "Bu=" << s.Buildup
            << " Md=" << s.Washoff
            << " CiMax=" << Cmax
            << std::endl;

    }

    s.t += s.dt;
    CA::Real tround = fround(s.t, 2);
    if (std::fmod(tround, s.period_time_dt) < static_cast<CA::Real>(0.01)) s.t = tround;
    s.avgodt += s.dt;
    if (s.dt > s.maxodt) s.maxodt = s.dt;
    if (s.dt < s.minodt) s.minodt = s.dt;


    // --- COMPUTE OUTFLUX ---
    switch (setup.model_type) {
    case MODEL::WCA2Dv1:
        if (setup.latlong)
            CA::Execute::function(s.compdomain, outflowWCA2Dv1GEO, s.GRID, *s.POUTF1, *s.POUTF2,
                                  *s.ELV, *s.WD, *s.PMASK1, *s.OUTFALARMS,
                                  *s.ROUGH, s.bits_pos[0], s.bits_pos[1], s.ignore_wd, s.tol_delwl, s.dt, *s.PRATIO, s.dy);
        else
            CA::Execute::function(s.compdomain, outflowWCA2Dv1, s.GRID, *s.POUTF1, *s.POUTF2,
                                  *s.ELV, *s.WD, *s.PMASK1, *s.OUTFALARMS,
                                  *s.ROUGH, s.bits_pos[0], s.bits_pos[1], s.ignore_wd, s.tol_delwl, s.dt);
        break;
    case MODEL::WCA2Dv2:
        if (!setup.latlong) {
            CA::Real ratio_dt = s.dt / s.previous_dt;
            CA::State expand  = setup.expand_domain;
            CA::Execute::function(s.compdomain, outflowWCA2Dv2, s.GRID, *s.POUTF1, *s.POUTF2,
                                  *s.ELV, *s.WD, *s.PMASK1, *s.OUTFALARMS,
                                  *s.ROUGH, s.bits_pos[0], s.bits_pos[1], s.ignore_wd, s.tol_delwl, s.dt, ratio_dt, expand);
        }

        ///CA_FUNCTION outflowWCA2Dv2(CA_GRID grid, CA_EDGEBUFF_REAL_IO OUTF1, CA_EDGEBUFF_REAL_I OUTF2,
		///	   CA_CELLBUFF_REAL_I ELV, CA_CELLBUFF_REAL_I WD, 
		///	   CA_CELLBUFF_STATE_I MASK, CA_ALARMS_O ALARMS, 
 		///	   CA_TABLE_REAL_I IROUGH, CA_GLOB_STATE_I spos, CA_GLOB_STATE_I epos,
		///	   CA_GLOB_REAL_I ignore_wd, CA_GLOB_REAL_I tol_delwl,
		///	   CA_GLOB_REAL_I dt, CA_GLOB_REAL_I ratio_dt, CA_GLOB_STATE_I expand){			
        break;
    case MODEL::Diffusive:
        if (!setup.latlong)
            CA::Execute::function(s.compdomain, outflowDiffusive, s.GRID, *s.POUTF1,
                                  *s.ELV, *s.WD, *s.PMASK1, *s.OUTFALARMS,
                                  *s.ROUGH, s.bits_pos[0], s.bits_pos[1], s.ignore_wd, s.tol_delwl, s.dt);
        break;
    case MODEL::Inertial:
        if (!setup.latlong)
            CA::Execute::function(s.compdomain, outflowInertial, s.GRID, *s.POUTF1, *s.POUTF2,
                                  *s.ELV, *s.WD, *s.PMASK1, *s.OUTFALARMS,
                                  *s.ROUGH, s.bits_pos[0], s.bits_pos[1], s.ignore_wd, s.dt, s.previous_dt);
        break;
    }

    if (setup.expand_domain) {
        s.OUTFALARMS->get();
        if (s.OUTFALARMS->isActivated(0)) {
            CA::Box extent(s.compdomain.extent());
            s.compdomain.clear();
            s.compdomain.add(extendBox(extent, s.fullbox, 1, s.OUTFALARMS->isActivatedArray()));
            s.seqdomain = s.compdomain;
        }
    }

    // --- UPDATE WD ---

    switch (setup.model_type) {
    case MODEL::WCA2Dv1:
        if (setup.latlong)
            CA::Execute::function(s.compdomain, waterdepthWCA2Dv1GEO, s.GRID, *s.WD, *s.POUTF1, *s.PTOT, *s.PMASK2_raw,
                                  *s.RAIN, s.bits_pos[2], s.bits_pos[3], s.dt, s.period_time_dt, *s.PRATIO, s.dy);
        else
            CA::Execute::function(s.compdomain, waterdepthWCA2Dv1, s.GRID, *s.WD, *s.POUTF1, *s.PTOT, *s.PMASK2_raw,
                                  *s.RAIN, s.bits_pos[2], s.bits_pos[3], s.dt, s.period_time_dt);
        std::swap(s.POUTF1, s.POUTF2); break;
    case MODEL::WCA2Dv2: case MODEL::Diffusive: case MODEL::Inertial:
        if (!setup.latlong)
            CA::Execute::function(s.compdomain, waterdepth, s.GRID, *s.WD, *s.POUTF1, *s.POUTF2, *s.PMASK2_raw,
                                  *s.RAIN, s.bits_pos[2], s.bits_pos[3], s.dt, s.period_time_dt);
        std::swap(s.POUTF1, s.POUTF2); break;
    }

    //double V_surface_t = computeSurfaceVolume(*s.WD, s.compdomain, s.dx, s.dy);

    if (setup.timeGridOut && s.p_timeGrid != nullptr && *s.p_timeGrid != nullptr)
    {
        // The threshold is held as a double, but the CA function takes it
        // as a CA_REAL. On the host the conversion happens in the call; a
        // device takes the argument by its size and refuses eight bytes
        // for a four byte one, so it is converted here. The variable is
        // named because the arguments are taken by reference.
        CA::Real threshold_wd = static_cast<CA::Real>(*s.p_thresholdDepth);

        CA::Execute::function(s.compdomain, timeToThreshold, s.GRID,
                              *s.ELV, *s.WD, *s.PMASK2_raw, *s.OUTFALARMS,
                              **s.p_timeGrid, s.ignore_wd, threshold_wd,
                              s.t, s.outputNoData);
    }

    // A serial reduction over the whole domain used to run here
    // every iteration and its result was never read. Removed.


    //s.V_drain_step_member = 0.0; s.V_surcharge_step_member = 0.0;
    //s.V_surface_start = V_surface_t; s.V_surface_end = V_surface_t;

    // --- compute Inter-Cell Mass Transport Routing --------------------

    // This was always true, so the three pollutant kernels ran on
    // every iteration of every run (coupled or not) and produced the
    // Md=nan / CiMax=1e18 diagnostics. Honour the setup flag.
    const bool include_wq = setup.include_wq;


    if (include_wq)
    {

    
    //1.	Compute local bed shear velocity 
    // 2.	Compute local dispersion coefficient from bed shear velocity and water depth
            //        double Di = nu *
            //        std::sqrt(g * rough * Ui) *
            //        std::pow(hi, 5.0 / 6.0);
    // 3.	Compute inter-cell mass transport fluxes (advective and dispersive) using the local dispersion coefficient and water depth
    // 4.	Compute the total inter-cell mass transport fluxes (advective + dispersive) and update pollutant concentration in each cell accordingly
    // 5.	Compute the pollutant mass balance and update the pollutant concentration in each cell accordingly

    // --- COMPUTE Buildup & Washoff and update concentrations ---

    
        CA::Execute::function(s.compdomain, BuildupWashoff, s.GRID, *s.Bu, *s.Md,*s.Ci, *s.POUTF2, 
            *s.WD, *s.PMASK2_raw, s.buildup_Bmax, s.buildup_k, s.washoff_k, s.washoff_n, s.q_thresh, s.dt);

    // --- COMPUTE transport of pollutants based on diffusion and advection ---
    // inpu ts: water depth, pollutant concentration, inter-cell outflows fluxes ,time step
    // output: advective and dispersive mass flux  using the local dispersion
   
        CA::Execute::function(s.compdomain, pollutionTransport, s.GRID,*s.Madv, *s.Mdis, *s.MTOT,*s.Ci, *s.POUTF2, 
            *s.V,*s.WD,*s.PMASK2_raw, s.dispersion_nu,*s.ROUGH,s.bits_pos[0], s.bits_pos[1],s.ignore_wd,s.dy, s.dt);


    // --- COMPUTE pollutant mass balance and update concentrations ---

        CA::Execute::function(s.compdomain, pollutantMassBalance, s.GRID, *s.Md, *s.Ci, *s.MTOT,*s.WD,
             *s.PMASK2_raw, s.decay_k, s.dt);


    }

}  

 
// ---------------------------------------------------------------------------
// finalizeStep()
// ---------------------------------------------------------------------------


CA::CellBuffReal& CafloodBMI::accessWD()
{
    return *(m_impl->WD);
}


const CA::BoxList& CafloodBMI::getCompDomain() const 
{
    return m_impl->compdomain;
}


void CafloodBMI::finalizeStep()
{
    auto& s = *m_impl;
    Setup& setup = *s.p_setup;

    // The managers below have to see the dt that was actually used
    // this step (possibly clipped for coupling); the adaptive-dt machinery
    // further down must see the unclipped value. Capture the flag here and
    // restore just before the dtfrac block.
    const bool     dtWasClipped = s.dt_clipped;
    const CA::Real dtNatural    = s.dt_natural;
    s.dt_clipped = false;

    s.start_updatedt += s.dt;

    
   if (s.rainEnabled)
    {
        s.rain_manager->add(*s.WD, *s.PMASK1, s.t, s.dt);
        s.STD_manager->add(*s.WD, *s.PMASK1, s.t, s.dt);
    }


    s.inflow_manager->add(*s.WD, *s.PMASK1, s.t, s.dt, s.PRATIO.get(), s.dy);
    s.wl_manager->add(*s.WD, *s.ELV, *s.PMASK1, s.t, s.dt);
    s.wl_manager->add(*s.WD, *s.ELV, *s.PMASK1, s.t, s.dt);

    s.previous_dt = s.dt;

    // Restore the unclipped adaptive dt so that (dt, dtfrac) is a
    // consistent pair before computeDT() searches from dtfrac.
    if (dtWasClipped && dtNatural > 0.0)
        s.dt = dtNatural;

    // iter_dt counts the iterations on the assumption that every step
    // is a natural (unclipped) dt. Coupling clips add extra, shorter steps,
    // which used up the counter before the period had elapsed and then
    // `s.t = s.time_dt` below snapped the clock forward (about 10 % of the
    // simulated time was skipped in the pipes run: sum(dt) = 16164 s vs
    // 18000 s). Clipped steps no longer count; the period is closed by time
    // (t >= time_dt). In an uncoupled run dtWasClipped is always false, so
    // behaviour there is unchanged.
    if (s.t >= s.time_dt || (!dtWasClipped && --s.iter_dt == 0)) {
        s.start_updatedt = 0.0;
        if (setup.ignore_upstream) { s.VELALARMS->deactivateAll(); s.VELALARMS->set(); }
        s.t = s.time_dt;
        s.tsplot->output(s.t, s.dt);
        s.UpdatePEAK = true;
        

        s.rain_volume   += s.rain_manager->volume();
        s.inflow_volume += s.inflow_manager->volume();
        s.rain_volume   += s.strain->volume();
        s.rain_volume   += s.STD_manager->volume();

        // --- UPDATE VA ---
        switch (setup.model_type) {
        case MODEL::WCA2Dv1:
            s.V->clear(); s.A->clear();
            if (setup.latlong)
                CA::Execute::function(s.compdomain, velocityWCA2Dv1GEO, s.GRID, *s.V, *s.A, *s.WD, *s.ELV, *s.PTOT, *s.PMASK1,
                                      *s.VELALARMS, *s.ROUGH, s.bits_pos[0], s.bits_pos[1], s.tol_va, s.period_time_dt, s.upstr_elv, *s.PRATIO, s.dy);
            else
                CA::Execute::function(s.compdomain, velocityWCA2Dv1, s.GRID, *s.V, *s.A, *s.WD, *s.ELV, *s.PTOT, *s.PMASK1,
                                      *s.VELALARMS, *s.ROUGH, s.bits_pos[0], s.bits_pos[1], s.tol_va, s.period_time_dt, s.upstr_elv);
            s.PTOT->clear(); break;
        case MODEL::WCA2Dv2:
            s.V->clear(); s.A->clear();
            if (!setup.latlong)
                CA::Execute::function(s.compdomain, velocityDiffusive, s.GRID, *s.V, *s.A, *s.PDT,
                                      *s.WD, *s.ELV, *s.POUTF2, *s.PMASK1, *s.VELALARMS,
                                      *s.ROUGH, s.bits_pos[0], s.bits_pos[1], s.tol_va, s.tol_slope, s.dt, s.upstr_elv);
            break;
        case MODEL::Diffusive:
            s.V->clear(); s.A->clear();
            if (!setup.latlong)
                CA::Execute::function(s.compdomain, velocityDiffusive, s.GRID, *s.V, *s.A, *s.PDT,
                                      *s.WD, *s.ELV, *s.POUTF2, *s.PMASK1, *s.VELALARMS,
                                      *s.ROUGH, s.bits_pos[0], s.bits_pos[1], s.tol_va, s.tol_slope, s.dt, s.upstr_elv);
            break;
        case MODEL::Inertial:
            if (!setup.latlong)
                CA::Execute::function(s.compdomain, velocityInertial, s.GRID, *s.V, *s.A, *s.PDT,
                                      *s.WD, *s.ELV, *s.POUTF2, *s.PMASK1, *s.VELALARMS, s.tol_va, s.alpha, s.dt, s.upstr_elv);
            break;
        }

        s.V->sequentialOp(s.seqdomain, s.vamax, CA::Seq::MaxAbs);
        CA::Real grid_max_va = s.vamax;

        s.potential_va = 0.0;
        s.potential_va = std::max(s.potential_va, s.rain_manager->potentialVA(s.t, s.period_time_dt));
        s.potential_va = std::max(s.potential_va, s.inflow_manager->potentialVA(s.t, s.period_time_dt));
        s.potential_va = std::max(s.potential_va, s.wl_manager->potentialVA(s.t, s.period_time_dt));
        s.potential_va = std::max(s.potential_va, s.strain->potentialVA(s.t, s.period_time_dt));
        s.potential_va = std::max(s.potential_va, s.STD_manager->potentialVA(s.t, s.period_time_dt));

        switch (setup.model_type) {
        case MODEL::WCA2Dv1:
            s.dtn1 = setup.time_maxdt;
            s.dtn1 = std::min(s.dtn1, s.alpha * std::min(s.dx, s.dy) / s.potential_va);
            s.dtn1 = std::min(s.dtn1, s.alpha * std::min(s.dx, s.dy) / grid_max_va);
            break;
        case MODEL::WCA2Dv2:
            s.dtn1 = setup.time_maxdt;
            s.PDT->sequentialOp(s.seqdomain, s.possible_dt, CA::Seq::Min);
            s.dtn1 = std::min(s.dtn1, s.alpha * std::min(s.dx, s.dy) / s.potential_va);
            s.dtn1 = std::min(s.dtn1, s.alpha * std::min(s.dx, s.dy) / grid_max_va);
            s.dtn1 = std::min(s.dtn1, s.possible_dt);
            tallyDtBinding(s, setup.time_maxdt,
                           s.alpha * std::min(s.dx, s.dy) / s.potential_va,
                           s.alpha * std::min(s.dx, s.dy) / grid_max_va,
                           s.possible_dt, true);
#ifndef CAFSWMM_KERNEL_EXCHANGE
            if (s.dtn1 >= s.possible_dt) scanWorstPdtCell(s);
            if (s.dtn1 >= s.alpha * std::min(s.dx, s.dy) / grid_max_va)
                scanWorstVaCell(s);
            scanDtDistribution(s, s.dtn1);
#endif
            s.PDT->fill(s.fulldomain, setup.time_updatedt);
            break;
        case MODEL::Diffusive: case MODEL::Inertial:
            s.dtn1 = setup.time_maxdt;
            s.PDT->sequentialOp(s.seqdomain, s.possible_dt, CA::Seq::Min);
            s.dtn1 = std::min(s.dtn1, s.alpha * std::min(s.dx, s.dy) / s.potential_va);
            s.dtn1 = std::min(s.dtn1, s.possible_dt);
            break;
        }

        computeDT(s.dt, s.dtfrac, s.dtn1, setup);
        s.iter_dt = floor(setup.time_updatedt / s.dt + 0.5);
        s.time_dt += s.period_time_dt;

        s.rain_manager->prepare(s.t, s.period_time_dt, s.dt);
        s.inflow_manager->prepare(s.t, s.period_time_dt, s.dt);
        s.wl_manager->prepare(s.t, s.period_time_dt, s.dt);
        s.STD_manager->prepare(s.t, s.period_time_dt, s.dt);

        s.strough->update(*s.ROUGH, s.t, s.period_time_dt, s.dt, s.rough, setup.model_type);
        s.strain->update(*s.RAIN,  s.t, s.period_time_dt, s.dt);
        s.stinf->update(*s.INF,    s.t, s.period_time_dt, s.dt);

        if (setup.ignore_upstream) {
            s.VELALARMS->get();
            if (!s.VELALARMS->isActivated(0) && s.t > s.t_end_events) {
                CA::Execute::function(s.fulldomain, removeUpstr, s.GRID, *s.PMASK1, *s.ELV, s.upstr_elv);
                if (s.PMASK2_raw != s.PMASK1.get())
                    CA::Execute::function(s.fulldomain, removeUpstr, s.GRID, *s.PMASK2_raw, *s.ELV, s.upstr_elv);
                s.upstr_elv -= setup.upstream_reduction;
            }
        }

        if (s.useInfiltration) {
            s.A->clear();
            if (setup.latlong)
                CA::Execute::function(s.fulldomain, infiltrationGEO, s.GRID, *s.WD, *s.PMASK2_raw, *s.A,
                                      *s.INF, s.bits_pos[4], s.bits_pos[5], *s.PRATIO, s.dy);
            else
                CA::Execute::function(s.fulldomain, infiltration, s.GRID, *s.WD, *s.PMASK2_raw, *s.A,
                                      *s.INF, s.bits_pos[4], s.bits_pos[5]);
            if (setup.check_vols) {
                CA::Real vol = 0;
                s.A->sequentialOp(s.seqdomain, vol, CA::Seq::Add);
                s.inf_volume += vol;
            }
        }
    }



    // ---- OUTPUTS ----
    double dV_obs   = s.V_surface_end - s.V_surface_start;
    double dV_exp   = s.V_surcharge_step_member - s.V_drain_step_member;
    double residual = dV_obs - dV_exp;
    s.mode_ = s.p_setup->coupling_mode;

    s.wb_csv->log(s.t, s.V_surface_start, s.V_surface_end,
                s.V_drain_step_member, s.V_surcharge_step_member,
                dV_obs, dV_exp, residual);

    s.tp_manager->output(s.t, s.iter, *s.WD, *s.V, *s.Ci, *s.Bu, *s.Md, setup.output_console);

    if (setup.update_peak_dt) s.UpdatePEAK = true;

    // Peak update ONLY when CAFlood active
    if (s.UpdatePEAK)
        s.rg_manager->updatePeak(s.compdomain, *s.WD, *s.V, *s.Ci, *s.Bu, *s.Md, *s.PMASK1);

  
    // MAIN RASTER OUTPUT (CAFLOOD ONLY)
    if (!s.m_preProcessing)
    {
        s.RGwritten = s.rg_manager->output(
            true, s.t, s.previous_dt,
            *s.WD, *s.V, *s.A, *s.Ci, *s.Bu, *s.Md, *s.POUTF2,
            setup.short_name, setup.output_console,
            (s.iter >= setup.time_maxiters - 1 || s.t >= setup.time_end)
        );
    }
    
    else if (s.m_preProcessing)
    {
        CA::CellBuffReal TMP1(s.GRID), TMP2(s.GRID);

        CA::AsciiGrid<CA::Real>& agtmp1 = s.p_setup->eg;
        CA::AsciiGrid<CA::Real>  agtmp2 = s.p_setup->eg;

        bool VAsaved = false;

        for (size_t i = 0; i < (*s.p_rgs).size(); ++i)
        {
            if (s.t >= s.rgdatas[i].time_next)
            {
                std::string strtime;
                CA::toString(strtime, std::floor(s.t + 0.5));

                std::string filename;

                switch ((*s.p_rgs)[i].pv)
                {
                case PV::VEL:
                    if (!VAsaved)
                    {
                        std::string filenameV = removeExtension(s.rgdatas[i].filename) + "_V_" + strtime;
                        std::string filenameA = removeExtension(s.rgdatas[i].filename) + "_A_" + strtime;

                        TMP1.copy(*s.V);
                        TMP2.copy(*s.A);

                        CA::Execute::function(s.fulldomain, zeroedVA, s.GRID,
                                            TMP1, TMP2, *s.WD, *s.PMASK1,
                                            setup.rast_wd_tol);

                        TMP1.retrieveData(s.realbox, &agtmp1.data[0],
                                        agtmp1.ncols, agtmp1.nrows);

                        TMP2.retrieveData(s.realbox, &agtmp2.data[0],
                                        agtmp2.ncols, agtmp2.nrows);

                        agtmp1.writeAsciiGrid(filenameV, setup.rast_places);
                        agtmp2.writeAsciiGrid(filenameA, setup.rast_places);

                        VAsaved = true;
                    }
                    break;

                case PV::WL:
                    filename = removeExtension(s.rgdatas[i].filename) + "_" + strtime;

                    TMP1.fill(s.fulldomain, s.nodata);
                    TMP2.copy(*s.WD);

                    CA::Execute::function(s.fulldomain, zeroedWD, s.GRID,
                                        TMP2, *s.PMASK1,
                                        setup.rast_wd_tol, s.boundary);

                    CA::Execute::function(s.fulldomain, makeWL, s.GRID,
                                        TMP1, *s.WD, *s.ELV, *s.PMASK1);

                    TMP1.retrieveData(s.realbox, &agtmp1.data[0],
                                    agtmp1.ncols, agtmp1.nrows);

                    agtmp1.writeAsciiGrid(filename, setup.rast_places);
                    break;

                case PV::WD:
                    filename = removeExtension(s.rgdatas[i].filename) + "_" + strtime;

                    TMP1.copy(*s.WD);

                    CA::Execute::function(s.fulldomain, zeroedWD, s.GRID,
                                        TMP1, *s.PMASK1,
                                        setup.rast_wd_tol, s.boundary);

                    TMP1.retrieveData(s.realbox, &agtmp1.data[0],
                                    agtmp1.ncols, agtmp1.nrows);

                    agtmp1.writeAsciiGrid(filename, setup.rast_places);
                    break;

                default:
                    break;
                }

                s.rgdatas[i].time_next += (*s.p_rgs)[i].period;
            }
        }
    }
    s.iter++; s.oiter++;
    *s.p_currentTime = s.t;
    if (*s.p_abortIt) return;
}
const CA::CellBuffReal& CafloodBMI::getWD() const
{
    return *(m_impl->WD);
}

const CA::CellBuffReal& CafloodBMI::getELV() const
{
    return *(m_impl->ELV);
}

double CafloodBMI::getDt() const
{
    return m_impl->dt;
}

double CafloodBMI::getDx() const
{
    return m_impl->dx;
}

double CafloodBMI::getDy() const
{
    return m_impl->dy;
}


CA::Grid& CafloodBMI::getGrid()
{
    return m_impl->GRID;
}

// ---------------------------------------------------------------------------
// finalize()
// ---------------------------------------------------------------------------

int CafloodBMI::finalize()
{
    auto& s = *m_impl;
    Setup& setup = *s.p_setup;
    CA::AsciiGrid<CA::Real>& eg = *s.p_eg;

    s.wb_csv->close();
    

    if (!s.m_preProcessing) {
        if (!s.RGwritten) {
            s.rg_manager->updatePeak(s.compdomain, *s.WD, *s.V, *s.Ci, *s.Bu, *s.Md, *s.PMASK1);
            s.rg_manager->output(true, s.t, s.previous_dt, *s.WD, *s.V, *s.A, *s.Ci, *s.Bu, *s.Md, *s.POUTF2,
                                 setup.short_name, setup.output_console, true);
            s.rg_manager->outputPeak(s.t, *s.WD, *s.V, *s.Ci, *s.Bu, *s.Md, setup.short_name, setup.output_console);
        }
    }

    // Always report, even with the console output off: this is the number
    // that says where any acceleration work should go.
    reportDtBinding(s);

    if (setup.output_console && s.t >= s.time_output) {
        outputConsole(s.iter, s.oiter, s.t, s.dt, s.avgodt, s.minodt, s.maxodt, s.vamax, s.upstr_elv, s.compdomain, setup);
        if (setup.check_vols) {
            s.WD->sequentialOp(s.fulldomain, s.wd_volume, CA::Seq::Add);
            s.wd_volume *= s.dx * s.dy;
            std::cout << "RAIN = " << s.rain_volume << " INFLOW = " << s.inflow_volume
                      << " INFILT = " << -s.inf_volume << " WD = " << s.wd_volume << std::endl;
        }
    }

    if (setup.output_console && setup.output_computation)
        std::cout << "Total run time taken (s) = " << s.total_timer->millisecond() / 1000.0 << std::endl;

    if (setup.output_console) {
        time_t t_now = time(0); struct tm* now = localtime(&t_now);
        std::cout << "Simulation : " << setup.sim_name << std::endl;
        std::cout << "Model      : " << setup.model_type << std::endl;
        std::cout << "Date End   : " << (now->tm_year+1900) << "-" << (now->tm_mon+1) << '-' << now->tm_mday
                  << " " << now->tm_hour << ":" << now->tm_min << ":" << now->tm_sec << std::endl;
        std::cout << "------------------------------------------" << std::endl;
    }

    // --- time output grid ---
    if (s.p_timeGrid != nullptr && *s.p_timeGrid != nullptr) {
        std::string filename = s.p_ad->output_dir + s.p_ad->sdir + setup.short_name + "_" + setup.timeGridName + "_TIME";
        CA::AsciiGrid<CA::Real> timeGridOutput;
        timeGridOutput.ncols = eg.ncols; timeGridOutput.nrows = eg.nrows;
        timeGridOutput.xllcorner = eg.xllcorner; timeGridOutput.yllcorner = eg.yllcorner;
        timeGridOutput.nodata = s.outputNoData; timeGridOutput.cellsize = eg.cellsize;
        timeGridOutput.data.resize(timeGridOutput.ncols * timeGridOutput.nrows, s.outputNoData);
        (*s.p_timeGrid)->retrieveData(s.realbox, &timeGridOutput.data[0], timeGridOutput.ncols, timeGridOutput.nrows);
        timeGridOutput.writeAsciiGrid(filename, setup.rast_places);
    }

    // --- flood neighbourhood check ---
    CA::CellBuffState FLAGS(s.GRID);
    FLAGS.fill(s.fullbox, 0);
    CA::State borderMask = 0;
    borderMask = caWriteBitsState(1, borderMask, 29, 30);
    s.PMASK1->bordersValue(s.borders, borderMask);
    CA::Execute::function(s.fulldomain, checkFloodNoDataNeighbourhood, s.GRID,
                          *s.ELV, *s.WD, *s.PMASK1, FLAGS, eg.nodata);
    CA::State code = -1;
    FLAGS.sequentialOp(s.fulldomain, code, CA::Seq::Max);
    std::cout << "CODE: " << code << std::endl;
    *s.p_resultcode = code;

    // --- banded ASCII outputs ---
    if (setup.finalDepthsBandedOutput) {
        CA::TableReal BANDS(s.GRID, setup.numberOfBands);
        BANDS.update(0, setup.numberOfBands, &setup.bands[0], setup.numberOfBands);
        CA::CellBuffState finalDepthsbandedGrid(s.GRID);
        CA::Execute::function(s.realdomain, banding, s.GRID,
                              *s.WD, finalDepthsbandedGrid, BANDS, *s.PMASK2_raw, setup.numberOfBands);
        CA::AsciiGrid<CA::State> out;
        out.ncols = eg.ncols; out.nrows = eg.nrows;
        out.xllcorner = eg.xllcorner; out.yllcorner = eg.yllcorner;
        out.nodata = eg.nodata; out.cellsize = eg.cellsize;
        out.data.resize(out.ncols * out.nrows, eg.nodata);
        finalDepthsbandedGrid.retrieveData(s.realbox, &out.data[0], out.ncols, out.nrows);
        std::string filename = s.p_ad->output_dir + s.p_ad->sdir + setup.short_name + "_" + setup.finalDepthsBandedOutputName + "_MaxDepthBanded.asc";
        out.writeAsciiGrid(filename, setup.rast_places);
    }

    // ---- Post processing ----
    if (s.m_preProcessing) {
        if (setup.output_computation)
            std::cout << "Post-processing : " << setup.sim_name << std::endl;

        CA::AsciiGrid<CA::Real>& agtmp1 = eg;
        CA::AsciiGrid<CA::Real>  agtmp2 = eg;
        CA::CellBuffReal TMP1(s.GRID), TMP2(s.GRID);
        s.iter = 0; s.t = setup.time_start;
        CA::Real nodata_pp = agtmp1.nodata;
        agtmp1.nodata = 0;
        if ((*s.p_rgs).size() > 0) {
            agtmp1.data.resize(agtmp1.ncols * agtmp1.nrows, nodata_pp);
            agtmp2.data.resize(agtmp2.ncols * agtmp2.nrows, nodata_pp);
        }

        s.WD->copy(*s.rg_manager->getPeak_Depths());
        CA::Execute::function(s.fulldomain, zeroedWD, s.GRID, *s.WD, *s.PMASK1, setup.rast_wd_tol, s.boundary);

        for (size_t i = 0; i < s.rgdatas.size(); ++i) {
            if ((*s.p_rgs)[i].peak == true) {
                switch ((*s.p_rgs)[i].pv) {
                case PV::VEL: {
                    std::string filenameV = removeExtension(s.rgdatas[i].filename) + "_V_PEAK";
                    TMP1.fill(s.fulldomain, nodata_pp);
                    TMP1.copy(*s.rg_manager->getPeak_Velocities());
                    CA::Execute::function(s.fulldomain, zeroedVA, s.GRID, TMP1, TMP2, *s.WD, *s.PMASK1, setup.rast_wd_tol);
                    TMP1.retrieveData(s.realbox, &agtmp1.data[0], agtmp1.ncols, agtmp1.nrows);
                    agtmp1.writeAsciiGrid(filenameV, setup.rast_places);
                } break;
                case PV::WL: {
                    std::string filename_wl = removeExtension(s.rgdatas[i].filename) + "_WLPEAK";
                    TMP1.fill(s.fulldomain, nodata_pp);
                    CA::Execute::function(s.fulldomain, makeWL, s.GRID, TMP1, *s.WD, *s.ELV, *s.PMASK1);
                    TMP1.retrieveData(s.realbox, &agtmp1.data[0], agtmp1.ncols, agtmp1.nrows);
                    agtmp1.writeAsciiGrid(filename_wl, setup.rast_places);
                } break;
                case PV::WD: {
                    std::string filename_wd = removeExtension(s.rgdatas[i].filename) + "_PEAK";
                    s.WD->retrieveData(s.realbox, &agtmp1.data[0], agtmp1.ncols, agtmp1.nrows);
                    agtmp1.writeAsciiGrid(filename_wd, setup.rast_places);
                } break;
                default: break;
                }
            }
        }

        if (setup.remove_prec_data) {
            CA::CellBuffReal::removeData(s.p_ad->data_dir, setup.preproc_name + "_ELV", "0");
            CA::Grid::remove(s.p_ad->data_dir, setup.preproc_name + "_Grid", "0");
            if (CA::CellBuffReal::existData(s.p_ad->data_dir, setup.preproc_name + "_RATIO", "0"))
                CA::CellBuffReal::removeData(s.p_ad->data_dir, setup.preproc_name + "_RATIO", "0");
            if (CA::CellBuffState::existData(s.p_ad->data_dir, setup.preproc_name + "_ROUGH", "0"))
                CA::CellBuffState::removeData(s.p_ad->data_dir, setup.preproc_name + "_ROUGH", "0");
            if (CA::CellBuffState::existData(s.p_ad->data_dir, setup.preproc_name + "_INF", "0"))
                CA::CellBuffState::removeData(s.p_ad->data_dir, setup.preproc_name + "_INF", "0");
        }

        if (setup.output_computation)
            std::cout << "Total run time taken (s) = " << s.total_timer->millisecond() / 1000.0 << std::endl;
    }

    return 0;
}

double CafloodBMI::getCurrentVelocityMax() const
{
    return m_impl->vamax;
}
