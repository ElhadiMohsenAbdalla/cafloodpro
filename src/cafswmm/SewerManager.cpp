/*
    
Copyright (c) 2026 Centre for Water Systems,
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

//! \file SewerManager.cpp
//! \author Elhadi Abdalla, University of Exeter,
//! contact: a.s.chen [at] exeter.ac.uk
//! \date 2026-11

#include "SewerManager.hpp"
#include "ISwmmEngine.hpp"

#include <chrono>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <string>
#include <memory>
#include <iostream>

// -------------------------//
// Include the CA 2D functions //
// -------------------------//
// The CA function carries the same name as the member that calls
// it, so the two calls below are qualified to reach this one. Its
// arguments are taken by reference, so the exchange is held in a
// variable rather than passed as an expression.
#include CA_2D_INCLUDE(applyExchange)

// -------------------------//
// Access to the buffers    //
// -------------------------//
// The exchange touches exactly one cell per node, so the buffers are
// read and written through their raw pointer instead of going through
// sequentialOp(), fill() or a CA function. Over a region of one cell
// the fork and join of the parallel loop costs more than the work and
// there is nothing to share between the threads.
//
// That path has no check on the bounds, so the index of every node is
// validated once in init() and is not computed again.
//
// ATTENTION, writing the water depth directly does not raise the
// alarms that make the computational domain grow. When the domain is
// expanded during the simulation, water returned into a cell outside
// it is not routed until the domain grows for another reason.
// exchangeCellIndices() gives the caller the cells to add to the
// domain at the start of the simulation.

namespace {

// NOTE: caapi2D.hpp defines a global `PI` (and may define other short
// physical constants). Unqualified `PI` inside this anonymous namespace is
// therefore ambiguous, so every constant here is prefixed.
constexpr double SM_GRAVITY = 9.80665;
constexpr double SM_PI      = 3.141592653589793;

/// Flat buffer index for grid cell (x,y), matching CellBuff<T>'s internal
/// indexing: idx = (y + cb_border) * cb_x_size + (x + cb_border).
inline CA::Unsigned flatCellIndex(const CA::Grid& grid, int x, int y)
{
    auto cg = grid.caGrid();
    return static_cast<CA::Unsigned>(y + cg.cb_border) * cg.cb_x_size
         + static_cast<CA::Unsigned>(x + cg.cb_border);
}

} // namespace

// ---------------------------------------------------------------------------

SewerManager::SewerManager(std::unique_ptr<ISwmmEngine> engine)
    : swmm_(std::move(engine))
{
}

SewerManager::~SewerManager()
{
    // The sewer model is ended before the report is written. It
    // computes its continuity error while it terminates the run, so
    // reading the error before that returns zero whatever the model
    // has done.
    if (swmm_)
    {
        swmm_->end();
        swmmContinuity_ = swmm_->flowContinuityError();
    }

    massBalanceReport();

    std::cout << "\n"
              << "=====================================\n"
              << "SewerManager Profiling\n"
              << "=====================================\n";

    auto perCallUs = [](double totalSec, long long calls) -> double
    {
        return calls > 0
            ? (totalSec * 1.0e6) / static_cast<double>(calls)
            : 0.0;
    };

    std::cout << "applyExchange      : " << tApplyExchange_  << " s  ("
              << nExchangeCalls_ << " calls, "
              << perCallUs(tApplyExchange_, nExchangeCalls_) << " us/call)\n"
              << "step               : " << tSwmmStep_ << " s  ("
              << nSwmmCalls_ << " calls, "
              << perCallUs(tSwmmStep_, nSwmmCalls_) << " us/call, "
              << nSwmmSkipped_ << " skipped while SWMM was ahead)\n"
              << "updateOutfallBC    : " << tOutfallBC_ << " s  ("
              << nOutfallCalls_ << " calls, "
              << perCallUs(tOutfallBC_, nOutfallCalls_) << " us/call)\n"
              << "TOTAL              : "
              << (tApplyExchange_ + tSwmmStep_ + tOutfallBC_)
              << " s\n"
              << "=====================================\n";

    if (swmm_)
    {
        swmm_->report();
        swmm_->close();
    }
}

// ---------------------------------------------------------------------------

void SewerManager::init(const std::string& swmmInpFile,
                        std::vector<NodeFootprint>& footprints,
                        CA::Grid& grid)
{
    const std::string base =
        swmmInpFile.substr(0, swmmInpFile.find_last_of('.'));

    if (swmm_->open(swmmInpFile, base + ".rpt", base + ".out") != 0)
        throw std::runtime_error("SWMM open failed: " + swmmInpFile);

    swmm_->start(1);

    grid_       = &grid;
    footprints_ = &footprints;

    const std::size_t n = footprints.size();

    pendingExchangeVolume_.assign(n, 0.0);
    pendingOverflowVolume_.assign(n, 0.0);
    overflowRate_         .assign(n, 0.0);
    latFlowRate_          .assign(n, 0.0);
    lastExchangeSign_     .assign(n, 0);
    footprintCellIdx_     .assign(n, 0);
    footprintGroundElev_  .assign(n, 0.0);
    nodeHeadPrev_         .assign(n, 0.0);
    nodeHeadCurr_         .assign(n, 0.0);
    returnBudget_         .assign(n, 0.0);

    const int ncols = static_cast<int>(grid.xNum());
    const int nrows = static_cast<int>(grid.yNum());

    std::size_t nOutfalls       = 0;
    std::size_t nStorageNodes   = 0;
    std::size_t nUnlimitedInlets = 0;

    for (std::size_t i = 0; i < n; ++i)
    {
        auto& fp = footprints[i];

        fp.swmm_index = swmm_->nodeIndex(fp.node_id.c_str());
        if (fp.swmm_index < 0)
            throw std::runtime_error("Node not found in SWMM model: " + fp.node_id);

        fp.invert_elev = swmm_->nodeInvertElev(fp.swmm_index);
        fp.full_depth  = swmm_->nodeMaxDepth(fp.swmm_index);

        // The test for an outfall goes through the interface of the engine.
        fp.is_outfall = swmm_->isOutfall(fp.swmm_index);
        if (fp.is_outfall) ++nOutfalls;

        // Only a storage node reports a volume that can be used as a bound.
        // swmm_STORAGE == 2 in swmm5.h.
        fp.has_real_storage = (swmm_->nodeType(fp.swmm_index) == 2);
        if (fp.has_real_storage) ++nStorageNodes;

        if (fp.manhole_area <= 0.0) fp.manhole_area = 3.3;
        // inlet_area <= 0 is meaningful ("no orifice limit"), so it is
        // NOT replaced by a default here.
        if (fp.cd           <= 0.0) fp.cd           = 0.5;
        if (fp.co           <= 0.0) fp.co           = 0.6;
        if (fp.cd_up        <= 0.0) fp.cd_up        = 0.5;
        if (fp.co_up        <= 0.0) fp.co_up        = 0.6;

        // Upward flow leaves through the cover opening, not the gully grate.
        // ==0 means "unset" -> manhole area; <0 means "no orifice limit".
        if (fp.outlet_area == 0.0) fp.outlet_area = fp.manhole_area;

        if (fp.inlet_area <= 0.0 || fp.outlet_area < 0.0) ++nUnlimitedInlets;

        fp.full_volume = fp.full_depth * fp.manhole_area;

        // The crest length is only derived when it was not set in the setup.
        // The old code overwrote whatever the caller had set.
        if (fp.crest_length <= 0.0)
        {
            const double manholeDiameter =
                std::sqrt(4.0 * fp.manhole_area / SM_PI);
            fp.crest_length = SM_PI * manholeDiameter;
        }

        // The cell of the exchange is taken as it is and validated here.
        if (fp.ix < 0 || fp.ix >= ncols || fp.iy < 0 || fp.iy >= nrows)
            throw std::runtime_error(
                "Footprint cell out of grid range for node " + fp.node_id +
                " (ix=" + std::to_string(fp.ix) +
                ", iy=" + std::to_string(fp.iy) + ")");

        if (fp.domain.size() != 1)
            throw std::runtime_error(
                "Footprint for node " + fp.node_id +
                " is not a single box; the single-cell exchange assumes one "
                "1x1 box. Rebuild footprints with radius = 0.");

        footprintCellIdx_[i] = flatCellIndex(grid, fp.ix, fp.iy);
        footprintPoints_.add(CA::Point(static_cast<CA::Unsigned>(fp.ix),
                                       static_cast<CA::Unsigned>(fp.iy)));
    }

    wdScratch_.assign(footprints.size(), CA::Real(0));
    elvScratch_.assign(footprints.size(), CA::Real(0));

    // An outfall takes no part in the exchange. It is reported once.
    if (nOutfalls > 0)
    {
        std::cerr
            << "[SewerManager] NOTE: " << nOutfalls
            << " coupled node(s) are outfalls. They receive no surface "
               "drainage and return no surcharge; only their stage boundary "
               "is driven from the surface. Any discharge leaving the model "
               "through these nodes is NOT added to the 2D domain.\n";
    }

    if (nUnlimitedInlets > 0)
    {
        std::cerr
            << "[SewerManager] WARNING: " << nUnlimitedInlets
            << " node(s) have no orifice limit (inlet_area <= 0 or "
               "outlet_area < 0). The exchange follows the weir law alone "
               "and is not bounded by the capacity of the inlet. It "
               "reproduces the earlier versions and is not physical, since "
               "a grate of 0.25 m cannot pass several m3/s.\n";
    }

    // The signed law is now the ONLY release path from node to surface, so
    // SWMM must store excess as head rather than discarding it as flooding.
    std::cerr
        << "[SewerManager] CHECK: with signed exchange, every coupled "
           "junction needs a large SURCHARGE DEPTH in [JUNCTIONS] so SWMM "
           "stores excess as head instead of flooding it away. Set "
           "ALLOW_PONDING = NO. Any flooding SWMM still reports at a coupled "
           "node is volume this coupling cannot return, and is counted and "
           "warned about at the end of the run.\n";

    groundElevCached_ = false;
    swmmTimeAccum_    = 0.0;
}

void SewerManager::startStep()
{
    stepDrainedVol_    = 0.0;
    stepSurchargedVol_ = 0.0;
}

// ---------------------------------------------------------------------------
// 1) CAFlood -> SWMM  (surface drains into the sewer)
// ---------------------------------------------------------------------------

// ---------------------------------------------------------------------------
// Water quality set-up
// ---------------------------------------------------------------------------

bool SewerManager::initQuality(const std::vector<std::string>& surfaceSpecies)
{
#ifdef CAFSWMM_KERNEL_EXCHANGE
    std::cerr << "[SewerManager] Water quality is not available when the "
                 "exchange goes through the CA function: the mass buffers "
                 "are still read through their pointer. Build without "
                 "CAFSWMM_KERNEL_EXCHANGE to exchange pollutant.\n";
    return false;
#endif

    qualityActive_ = false;
    nPollut_       = 0;
    pollutIdx_.clear();
    pollutFactor_.clear();

    if (surfaceSpecies.empty()) return false;

    // Ordering is load-bearing: the per-node arrays are sized from the
    // footprint list, so init() must already have run.
    if (!footprints_)
    {
        std::cerr << "[SewerManager] initQuality() called before init(); "
                     "the footprints are not known yet. Mass exchange is OFF.\n";
        return false;
    }

    if (!swmm_ || !swmm_->supportsQuality())
    {
        std::cerr
            << "[SewerManager] Water quality requested but the sewer engine "
               "reports no quality support. Mass exchange is OFF; the water "
               "exchange is unaffected.\n";
        return false;
    }

    const int n = static_cast<int>(surfaceSpecies.size());
    pollutIdx_.assign(n, -1);
    pollutFactor_.assign(n, 0.0);

    for (int p = 0; p < n; ++p)
    {
        // BY NAME, never by index: the surface and sewer models order their
        // species independently and nothing enforces agreement.
        const int e = swmm_->pollutantIndex(surfaceSpecies[p].c_str());
        if (e < 0)
        {
            std::cerr
                << "[SewerManager] Pollutant '" << surfaceSpecies[p]
                << "' is not in the sewer model's [POLLUTANTS]. Mass exchange "
                   "is OFF for ALL species -- a partial exchange would lose "
                   "mass silently.\n";
            pollutIdx_.clear();
            pollutFactor_.clear();
            return false;
        }

        const double f = swmm_->qualityUnitFactor(e);
        if (!(f > 0.0))
        {
            std::cerr
                << "[SewerManager] Pollutant '" << surfaceSpecies[p]
                << "' is declared in COUNT/L, which has no mass equivalent, so "
                   "it cannot be exchanged with a surface model that carries "
                   "kg. Mass exchange is OFF.\n";
            pollutIdx_.clear();
            pollutFactor_.clear();
            return false;
        }

        pollutIdx_[p]    = e;
        pollutFactor_[p] = f;
    }

    nPollut_ = n;

    const std::size_t nNodes = footprints_ ? footprints_->size() : 0;
    pendingMass_ .assign(nNodes * static_cast<std::size_t>(n), 0.0);
    qualLoadRate_.assign(nNodes * static_cast<std::size_t>(n), 0.0);
    cumMassDrained_ .assign(n, 0.0);
    cumMassReturned_.assign(n, 0.0);

    std::cout << "[SewerManager] Water quality: " << n
              << " species matched to the sewer model by name. Mass exchange "
                 "is donor-cell and rides on the water exchange.\n";

    // Still needs the buffers; setQualityBuffers() flips the switch.
    return true;
}

void SewerManager::setQualityBuffers(const std::vector<CA::CellBuffReal*>& md)
{
    mdBuf_ = md;

    if (nPollut_ <= 0) { qualityActive_ = false; return; }

    if (static_cast<int>(mdBuf_.size()) != nPollut_)
    {
        std::cerr
            << "[SewerManager] setQualityBuffers: got " << mdBuf_.size()
            << " mass buffer(s) for " << nPollut_
            << " species. Mass exchange is OFF.\n";
        mdBuf_.clear();
        qualityActive_ = false;
        return;
    }

    for (auto* b : mdBuf_)
    {
        if (!b)
        {
            std::cerr << "[SewerManager] setQualityBuffers: null buffer. "
                         "Mass exchange is OFF.\n";
            mdBuf_.clear();
            qualityActive_ = false;
            return;
        }
    }

    qualityActive_ = true;
}

double SewerManager::cumulativeMassDrained(int p) const
{
    return (p >= 0 && p < static_cast<int>(cumMassDrained_.size()))
         ? cumMassDrained_[p] : 0.0;
}

double SewerManager::cumulativeMassReturned(int p) const
{
    return (p >= 0 && p < static_cast<int>(cumMassReturned_.size()))
         ? cumMassReturned_[p] : 0.0;
}

// -------------------------//
// The law of the exchange  //
// -------------------------//
// This is the weir and the orifice laws alone, with no limiter.
//
// It is kept apart from applyExchange() so that the loop over the
// sub-steps and the count of the sub-steps use the same expression.
// Two copies of the laws would drift apart, and the count would then
// size the sub-step for a discharge that the loop does not produce.
//
// Everything here depends on the geometry of the node, on the
// difference of head and on the depth of the cell. What depends on
// what has already been exchanged, that is the drain fraction, the
// budget of the return, the ledger of the network and the bound of the
// head equalisation, stays in the caller because those have to be
// evaluated and spent at every sub-step.
double SewerManager::exchangeDischarge(const NodeFootprint& fp,
                                       double dH,
                                       double wd) const
{
    if (dH > 0.0)
    {
        // ---- Drainage: surface -> sewer ------------------------------
        if (wd <= 0.0) return 0.0;

        // Effective head cannot exceed the water actually on the surface:
        // once the node head drops below ground the extra head is inside
        // the shaft, not over the weir.
        const double h = std::min(dH, wd);
        if (h < exchangeDeadband_) return 0.0;

        const double Qweir =
            fp.cd * fp.crest_length * std::sqrt(2.0 * SM_GRAVITY)
                  * std::pow(h, 1.5);

        // inlet_area <= 0 disables the capacity limit (legacy mode).
        if (fp.inlet_area > 0.0)
        {
            const double Qorifice =
                fp.co * fp.inlet_area * std::sqrt(2.0 * SM_GRAVITY * h);

            return std::min(Qweir, Qorifice);
        }

        return Qweir;
    }

    // ---- Surcharge: sewer -> surface ---------------------------------
    if (fp.has_flap_gate) return 0.0;

    const double h = -dH;   // node head above the surface level

    const double Qweir =
        fp.cd_up * fp.crest_length * std::sqrt(2.0 * SM_GRAVITY)
                 * std::pow(h, 1.5);

    if (fp.outlet_area > 0.0)
    {
        const double Qorifice =
            fp.co_up * fp.outlet_area * std::sqrt(2.0 * SM_GRAVITY * h);

        return -std::min(Qweir, Qorifice);
    }

    return -Qweir;
}

void SewerManager::applyExchange(CA::CellBuffReal& WD,
                                 const CA::CellBuffReal& ELV,
                                 double dt,
                                 double dx,
                                 double dy)
{
    if (swmmFinished_ || dt <= 0.0) return;

    const double cellArea = dx * dy;
    drainWindowElapsed_ += dt;

    auto t0 = std::chrono::high_resolution_clock::now();

    // The depth of the exchange cells is taken through the point list
    // when the exchange goes through the CA function, and through the
    // pointer of the buffer otherwise. The pointer is faster where the
    // memory is that of the host, and it does not exist where it is not.
#ifdef CAFSWMM_KERNEL_EXCHANGE
    WD.retrievePoints(footprintPoints_, &wdScratch_[0],
                      static_cast<CA::Unsigned>(wdScratch_.size()));
#else
    CA::Real* wdBuf = static_cast<CA::Real*>(WD);
#endif

    if (!groundElevCached_)
    {
        // The ground is read once, so it goes through the point list
        // whichever path the exchange takes afterwards.
        // ATTENTION, retrievePoints() only reads but is not declared
        // const in the CAAPI, hence the cast.
        const_cast<CA::CellBuffReal&>(ELV).retrievePoints(
            footprintPoints_, &elvScratch_[0],
            static_cast<CA::Unsigned>(elvScratch_.size()));

        for (std::size_t i = 0; i < footprints_->size(); ++i)
            footprintGroundElev_[i] =
                static_cast<double>(elvScratch_[i]);
        groundElevCached_ = true;

        // -- Table written once at the start of the simulation --
        // It compares the ground of the DEM under the cell of each node
        // with the rim of the node, that is its invert plus its depth,
        // and gives the discharge that the inlet can pass. A difference
        // between the rim and the ground is a permanent offset in the
        // difference of head, and an inlet that can pass far more than
        // the conduit leaving the node makes the water drain and return
        // over and over.
        if (!nodeTablePrinted_)
        {
            nodeTablePrinted_ = true;
            std::cout << "\n[SewerManager] Node exchange table (m / m3 s-1)\n"
                      << "  node      zDEM   invert     rim  rim-zDEM  inletA"
                         "  Qcap@0.1m  Qcap@0.3m\n";
            for (std::size_t i = 0; i < footprints_->size(); ++i)
            {
                const auto& fp = (*footprints_)[i];
                if (fp.is_outfall) continue;

                const double zg  = footprintGroundElev_[i];
                const double rim = fp.invert_elev + fp.full_depth;

                auto cap = [&](double h)
                {
                    const double qw = fp.cd * fp.crest_length
                                    * std::sqrt(2.0 * SM_GRAVITY)
                                    * std::pow(h, 1.5);
                    if (fp.inlet_area <= 0.0) return qw;
                    const double qo = fp.co * fp.inlet_area
                                    * std::sqrt(2.0 * SM_GRAVITY * h);
                    return std::min(qw, qo);
                };

                const double q1 = cap(0.1), q3 = cap(0.3);
                std::cout << "  " << fp.node_id << "\t"
                          << zg << "\t" << fp.invert_elev << "\t" << rim
                          << "\t" << (rim - zg) << "\t" << fp.inlet_area
                          << "\t" << q1 << "\t" << q3;
                if (std::fabs(rim - zg) > 0.3)
                    std::cout << "   <-- rim and DEM differ by > 0.3 m";
                if (q1 > 0.25)
                    std::cout << "   <-- inlet capacity >> a typical conduit";
                std::cout << "\n";
            }
            std::cout << std::endl;
        }
    }

    // Position of the START of this surface step inside the coupling window.
    // drainWindowElapsed_ has already been advanced by the full dt above, so
    // the sub-steps walk from windowStart up to it.
    const double windowStart = drainWindowElapsed_ - dt;

    for (std::size_t i = 0; i < footprints_->size(); ++i)
    {
        const auto& fp = (*footprints_)[i];
        if (fp.is_outfall) continue;

        const CA::Unsigned idx = footprintCellIdx_[i];

        const double z_ground = footprintGroundElev_[i];
#ifdef CAFSWMM_KERNEL_EXCHANGE
        double       wd       = static_cast<double>(wdScratch_[i]);
#else
        double       wd       = static_cast<double>(wdBuf[idx]);
#endif

        if (!std::isfinite(wd)) { ++nNonFinite_; continue; }

        // Pure geometry, so this may be hoisted out of the sub-step loop.
        // It is the ONLY thing that may: everything that depends on
        // accumulated state is re-evaluated at every sub-step below.
        const double An    = std::max(fp.manhole_area, 1.0e-6);
        const double Aeff  = (cellArea * An) / (cellArea + An);
        const double Aproj = std::max(fp.manhole_area, 1.0);

        // -- Head of the node across the window --
        //
        // The sewer model is advanced once per coupling period while the
        // exchange is evaluated at every surface step, so there can be a
        // few dozen surface steps between two updates of the head.
        // Reading the head of the last update holds it still while the
        // level on the surface moves, and the difference of head then
        // changes sign inside the window.
        //
        // The head is walked from the value at the start of the window
        // to the value at its end instead. This lags by one coupling
        // period. Extrapolating forward from the last gradient would
        // remove the lag but overshoots whenever the node is turning
        // over, which is when the coupling is least robust.
        //
        // With the sub-stepping on the head also ramps inside one
        // surface step, since each sub-step asks for the head at its own
        // position in the window.
        auto nodeHeadAt = [&](double tInWindow) -> double
        {
            if (interpolateNodeHead_ && headHistoryInit_ &&
                headInterpWindow_ > 0.0)
            {
                double f = tInWindow / headInterpWindow_;
                f = std::min(1.0, std::max(0.0, f));
                return nodeHeadPrev_[i]
                     + (nodeHeadCurr_[i] - nodeHeadPrev_[i]) * f;
            }
            return swmm_->nodeHead(fp.swmm_index);
        };

        // -- Number of sub-steps of this node --
        //
        // It is sized so that one sub-step moves at most the volume that
        // levels the two heads, which is the criterion that the limiter
        // further down applies:
        //
        //     V_eq = |dH| A_e        m = ceil( |Q| dt / (f_eq V_eq) )
        //
        // Taking the same factor as the limiter keeps the two
        // consistent, so with the sub-stepping on the limiter should
        // hardly ever act. The count of its clips is the check that m is
        // chosen correctly.
        //
        // m is evaluated from the state at the start of the step. The
        // difference of head only falls through the sub-steps, so the
        // discharge falls with it and the first sub-step is the one that
        // binds. The limiter is still applied at every sub-step, so a
        // value of m that is too small gives the behaviour of the
        // scheme without the sub-stepping and not an overshoot.
        int m = 1;

        if (exchangeSubstep_ && !legacyReturnMode_)
        {
            const double H1D0 = nodeHeadAt(drainWindowElapsed_)
                              + pendingExchangeVolume_[i] / Aproj;

            if (std::isfinite(H1D0))
            {
                const double dH0 = (z_ground + wd) - H1D0;

                if (std::fabs(dH0) >= exchangeDeadband_)
                {
                    const double Q0  = exchangeDischarge(fp, dH0, wd);
                    const double Veq = std::fabs(dH0) * Aeff;
                    const double fT  = (headEqFactor_ > 0.0)
                                     ? headEqFactor_ : 1.0;

                    if (Veq > 0.0 && Q0 != 0.0)
                    {
                        const double need = std::fabs(Q0) * dt / (fT * Veq);

                        if (need >= static_cast<double>(maxExchangeSubsteps_))
                        {
                            m = maxExchangeSubsteps_;
                            ++nSubStepCapHits_;
                        }
                        else if (need > 1.0)
                        {
                            m = static_cast<int>(std::ceil(need));
                        }
                    }
                }
            }
        }

        nSubStepsTaken_ += m;
        ++nSubStepNodeVisits_;
        if (m > maxSubStepsObserved_) maxSubStepsObserved_ = m;

        const double dtSub  = dt / static_cast<double>(m);
        double       netVol = 0.0;

        // ==================================================================
        // SUB-STEP LOOP
        //
        // Nothing is hoisted. dH, Q, the drain fraction, the return budget,
        // the network ledger and the head-equalisation bound are all
        // recomputed from the CURRENT depth and the CURRENT banked volume,
        // which is what lets them compose across m applications. A limiter
        // computed once above this loop and applied m times would authorise
        // m times the volume it was meant to bound.
        // ==================================================================
        for (int k = 0; k < m; ++k)
        {
            // Exact at the final sub-step so that m == 1 reproduces the
            // pre-substepping arithmetic bit for bit: (a - b) + b is not a
            // in floating point, and an A/B comparison that is only nearly
            // identical tells you nothing.
            const double tSub = (k == m - 1)
                              ? drainWindowElapsed_
                              : windowStart + static_cast<double>(k + 1) * dtSub;

            // Both sides as ABSOLUTE elevations (m AOD). nodeHead() is
            // already an elevation, so no re-referencing is needed.
            const double H2D = z_ground + wd;
            double       H1D = nodeHeadAt(tSub);

            // NaN/Inf guard. A non-finite head would otherwise fall through
            // to the surcharge branch and write NaN straight into WD.
            if (!std::isfinite(H1D) || !std::isfinite(wd))
            {
                ++nNonFinite_;
                break;
            }

            // The head of the node is corrected with the volume that
            // has been exchanged during this window and not yet given to
            // the sewer model, positive when it has raised the node.
            // Without the correction every step drains or returns
            // against the same head and the total of the window is
            // multiplied by the number of surface steps.
            //
            // It is also what makes the sub-steps converge. They see a
            // level that rises as they accumulate volume into it, so
            // they move towards the level that balances the cell and the
            // node instead of towards a level held still, which they
            // would pass by a factor of two.
            H1D += pendingExchangeVolume_[i] / Aproj;

            const double dH = H2D - H1D;

            if (std::fabs(dH) < exchangeDeadband_) break;

            double Q = 0.0;   // + = surface -> sewer, - = sewer -> surface

            if (dH > 0.0)
            {
                // ---- Drainage: surface -> sewer ----------------------
                if (wd <= 0.0) break;

                // A node that is flooding, or still owes the surface
                // returned flood volume, cannot accept inflow (legacy only).
                if (legacyReturnMode_ && blockDrainWhileFlooding_ &&
                    (overflowRate_[i] > 0.0 ||
                     pendingOverflowVolume_[i] > 1.0e-4))
                    break;

                Q = exchangeDischarge(fp, dH, wd);
                if (Q == 0.0) break;

                // Limiter: never remove more than a fraction of the cell.
                // Against dtSub, not dt -- evaluated per sub-step against
                // the current depth, so it remains a positivity guard under
                // composition.
                const double maxQ = (maxDrainFraction_ * wd * cellArea) / dtSub;
                Q = std::min(Q, maxQ);
            }
            else
            {
                // ---- Surcharge: sewer -> surface ---------------------
                // In legacy mode the return is handled by nodeOverflow, so
                // the head-driven branch must not also fire.
                if (legacyReturnMode_) break;

                Q = exchangeDischarge(fp, dH, wd);
                if (Q == 0.0) break;

                // The return is bounded by a volume that is spent as
                // it is used and not by a rate granted again at every
                // step.
                //
                // A junction of the sewer model holds no volume, so the
                // volume it reports is zero whatever its head and it
                // cannot be used as the bound. The model does not refuse
                // a withdrawal either: it books a negative lateral
                // inflow as an outflow and then holds the depth at zero,
                // so asking for more than is there leaves the model
                // reporting water that it never had.
                //
                // There are two bounds, both of them volumes, and both
                // are spent where the exchange is committed below.
                //
                //   budget  a fraction of the volume stored at the node,
                //           refreshed in step() whenever the sewer model
                //           has advanced.
                //
                //   ledger  the volume drained less the volume returned
                //           over the whole network. With no inflow of
                //           its own, the network cannot give back more
                //           than it has taken. It is taken over the
                //           network and not over one node because water
                //           that enters at one node travels down the
                //           pipe and is properly returned at another.
                const double ledger = cumDrainedVol_ - cumSurchargedVol_;

                double availableVol;
                if (fp.has_real_storage)
                {
                    availableVol = std::min(returnBudget_[i], ledger);
                }
                else
                {
                    availableVol = ledger;

                    if (!junctionCapWarned_)
                    {
                        junctionCapWarned_ = true;
                        std::cerr
                            << "[SewerManager] WARNING: coupled node "
                            << fp.node_id << " is not a [STORAGE] node, so "
                               "SWMM reports zero stored volume for it. The "
                               "return is bounded only by the cumulative "
                               "received-minus-returned ledger, which "
                               "conserves mass but does not represent what "
                               "the shaft actually holds. Make the coupled "
                               "nodes [STORAGE] with the manhole chamber/"
                               "shaft plan area.\n";
                    }
                }

                if (availableVol <= 0.0)
                {
                    Q = 0.0;
                }
                else
                {
                    const double maxQout = availableVol / dtSub;
                    if (-Q > maxQout) { Q = -maxQout; ++nReturnBudgetClipped_; }
                }
            }

            // ---- Head-equalisation limiter (both directions) ---------
            //
            // The weir/orifice laws say what the opening COULD pass; they
            // know nothing about how much water either side actually has.
            // With an explicit coupling that is unstable: a step that moves
            // more than the volume levelling the two heads makes dH flip
            // sign, the next step overshoots back, and the surface solver's
            // stability condition drives dt towards Min DT. Observed as node
            // levels chattering +-7 m while dt collapsed to 0.02 s.
            //
            // Moving V changes dH by -V * (1/A_cell + 1/A_node), so the
            // volume that exactly equalises them is dH times the SERIES
            // combination of the two free surfaces, A_e -- correct whichever
            // side is the smaller reservoir.
            //
            // With sub-stepping this is a GUARD rather than the control: m
            // was chosen so that the unlimited discharge already satisfies
            // it. If it still fires often, m is being capped.
            if (headEqFactor_ > 0.0)
            {
                const double Qeq = headEqFactor_ * std::fabs(dH) * Aeff / dtSub;

                if (std::fabs(Q) > Qeq)
                {
                    Q = (Q > 0.0 ? Qeq : -Qeq);
                    ++nHeadEqClipped_;
                }
            }

            if (Q == 0.0) break;

            double vol = Q * dtSub;                    // signed

            // ---- Depth-change cap (both directions) ------------------
            //
            // The limiter that decides what the coupling costs in run time.
            // The exchange reaches the adaptive step only through the depth
            // it leaves on the node cell, which becomes a gradient, then a
            // velocity, then a global reduction over the grid. Capping the
            // depth change caps the velocity it can induce.
            //
            // Applied to the TOTAL over the surface step, not per sub-step,
            // so m sub-steps cannot together move m times the cap.
            //
            // Nothing is banked: the head difference that drove the clipped
            // exchange is still there next step, so the volume moves then.
            // Mass is conserved with no extra state.
            if (maxExchangeDepthStep_ > 0.0)
            {
                const double capVol = maxExchangeDepthStep_ * cellArea;
                const double room   = capVol - std::fabs(netVol);

                if (room <= 1.0e-15) { ++nDepthStepClipped_; break; }

                if (std::fabs(vol) > room)
                {
                    vol = (vol > 0.0) ? room : -room;
                    ++nDepthStepClipped_;
                }
            }

            // --------------------------------------------------------------
            // Pollutant mass rides on the water, donor-cell.
            //
            // Evaluated BEFORE wd is updated, because the draining branch
            // takes a fraction of the cell's mass and that fraction is
            // vol / (wd * A) with wd as it stands at the start of this
            // SUB-step. The two are algebraically identical to
            // volume x concentration, since Md = C * wd * A, but the
            // fraction form stays finite as wd -> 0 and cannot remove more
            // than the cell holds, so positivity needs no separate clamp.
            //
            // The donor is whichever side gives up the water: the surface
            // cell when draining, the node when surcharging. Nothing is
            // mixed here -- the sewer model mixes what it receives at its
            // own node, and the surface transport kernels mix what is handed
            // back. Doing it any other way means one model's mixing
            // overwrites the other's.
            // --------------------------------------------------------------
#ifndef CAFSWMM_KERNEL_EXCHANGE
            // The mass of the pollutant is read through the pointer of
            // its buffer, so the exchange of mass is left out of the
            // kernel build. initQuality() refuses under that option and
            // qualityActive_ never becomes true, so nothing is lost
            // here that the run would otherwise have done.
            if (qualityActive_ && nPollut_ > 0)
            {
                const double volCell = wd * cellArea;   // water BEFORE

                for (int p = 0; p < nPollut_; ++p)
                {
                    CA::Real* mdp = static_cast<CA::Real*>(*mdBuf_[p]);
                    const double md = static_cast<double>(mdp[idx]);

                    double dM = 0.0;                    // + = surface -> sewer

                    if (vol > 0.0)
                    {
                        if (volCell > 1.0e-12 && md > 0.0)
                            dM = md * std::min(1.0, vol / volCell);
                    }
                    else
                    {
                        const double cNode =
                            swmm_->nodeQuality(fp.swmm_index, pollutIdx_[p])
                            * pollutFactor_[p];

                        if (std::isfinite(cNode) && cNode > 0.0)
                            dM = vol * cNode;           // negative: returned

                        // Network ledger, exactly as for volume.
                        const double available =
                            cumMassDrained_[p] - cumMassReturned_[p];

                        if (-dM > available)
                        {
                            dM = -std::max(0.0, available);
                            ++nMassLedgerClipped_;
                        }
                    }

                    if (dM == 0.0) continue;

                    mdp[idx] = static_cast<CA::Real>(md - dM);
                    pendingMass_[i * static_cast<std::size_t>(nPollut_) + p] += dM;

                    if (dM > 0.0) cumMassDrained_[p]  += dM;
                    else          cumMassReturned_[p] += -dM;
                }
            }
#endif  // CAFSWMM_KERNEL_EXCHANGE

            wd                        -= vol / cellArea;
            pendingExchangeVolume_[i] += vol;
            netVol                    += vol;

            // The ledgers are spent where the volume is committed. It
            // is what makes the bounds above hold: granted again at the
            // next step they would bound nothing, and with the
            // sub-stepping on they would be granted again m times
            // within one surface step.
            if (vol > 0.0)
            {
                stepDrainedVol_ += vol;
                cumDrainedVol_  += vol;
            }
            else
            {
                stepSurchargedVol_ += -vol;
                cumSurchargedVol_  += -vol;
                returnBudget_[i]    = std::max(0.0, returnBudget_[i] + vol);
            }
        }
        // ---- end sub-step loop -------------------------------------------

        if (netVol != 0.0)
        {
#ifdef CAFSWMM_KERNEL_EXCHANGE
            // netVol counts the drainage as positive, so the depth of
            // the cell moves against it.
            CA::Real delta = static_cast<CA::Real>(-netVol / cellArea);
            CA::Execute::function(fp.domain, ::applyExchange, *grid_, WD,
                                  delta);
#else
            wdBuf[idx] = static_cast<CA::Real>(wd);
#endif

            const double dwd = std::fabs(netVol) / cellArea;
            if (dwd > maxDepthStepSeen_) maxDepthStepSeen_ = dwd;

            // The direction is recorded on the net volume of the whole
            // surface step and not on each sub-step, so that the count
            // means the same with the sub-stepping on and off.
            const int sgn = (netVol > 0.0) ? 1 : -1;
            if (lastExchangeSign_[i] != 0 && lastExchangeSign_[i] != sgn)
                ++nReversals_;
            lastExchangeSign_[i] = sgn;
        }
    }

    // -------------------------//
    // Legacy return path       //
    // -------------------------//
    // The water is released after the loop of the drainage and not
    // before it. The order matters. A node that is flooding has its
    // head at the rim, so the difference of head is positive over the
    // water that has just been returned and the same step drains it
    // straight back into the node. The volume is still conserved but no
    // water ever appears on the surface and the node floods again at
    // the next window. This block stays last.
    if (legacyReturnMode_)
    {
        for (std::size_t i = 0; i < footprints_->size(); ++i)
        {
            const double pending = pendingOverflowVolume_[i];
            if (pending <= 0.0) continue;

            // The water is released at the rate at which the sewer
            // model is flooding and not spread evenly over the coupling
            // window. The volume is the same either way but the timing
            // is not: released at once it builds a deep pool over the
            // cell of the node which then drains back over many steps,
            // while spread out it keeps the depth low and less of it
            // returns.
            //
            // When the last rate of the sewer model is zero and there is
            // still volume owed, because an earlier routing step
            // flooded, it is spread over the window instead of being
            // left until the node floods again.
            const double relRate =
                (overflowRate_[i] > 0.0)
                    ? overflowRate_[i]
                    : pending / std::max(overflowReleaseWindow_, 1.0e-6);

            double vol = relRate * dt;
            if (vol > pending || pending < 1.0e-6) vol = pending;

            // Bound the depth added to the single cell of the node
            // per surface step. The remainder stays pending.
            if (maxReleaseDepthStep_ > 0.0)
                vol = std::min(vol, maxReleaseDepthStep_ * cellArea);

            if (vol <= 0.0)    continue;

            pendingOverflowVolume_[i] -= vol;
            stepSurchargedVol_        += vol;
            cumSurchargedVol_         += vol;

            // The direction is recorded here as well. The branch of the
            // surcharge returns early in this mode, so without it only
            // the drainage would reach the counter and the report would
            // give no change of direction however much the node moves.
            if (lastExchangeSign_[i] != 0 && lastExchangeSign_[i] != -1)
                ++nReversals_;
            lastExchangeSign_[i] = -1;

            const CA::Unsigned idx = footprintCellIdx_[i];
#ifdef CAFSWMM_KERNEL_EXCHANGE
            CA::Real delta = static_cast<CA::Real>(vol / cellArea);
            CA::Execute::function((*footprints_)[i].domain, ::applyExchange,
                                  *grid_, WD, delta);
#else
            wdBuf[idx] = static_cast<CA::Real>(
                static_cast<double>(wdBuf[idx]) + vol / cellArea);
#endif
        }
    }

    auto t1 = std::chrono::high_resolution_clock::now();
    tApplyExchange_ += std::chrono::duration<double>(t1 - t0).count();
    ++nExchangeCalls_;
}

// ---------------------------------------------------------------------------
// 2) SWMM routing
// ---------------------------------------------------------------------------

void SewerManager::step(double syncInterval,
                        const CA::CellBuffReal& WD,
                        const CA::CellBuffReal& ELV)
{
    swmmSteppedThisIteration_ = false;

    if (swmmFinished_ || syncInterval <= 0.0) return;

    auto t0 = std::chrono::high_resolution_clock::now();

    // The sewer model can already be ahead of the surface model,
    // because its routing step is coarser than the coupling period. The
    // lead is consumed instead of forcing another routing step.
    if (swmmTimeAccum_ >= syncInterval - 1e-9)
    {
        swmmTimeAccum_ -= syncInterval;

        // The drainage accumulated over this surface window still has to be
        // delivered, so keep it pending rather than discarding it; it will
        // be pushed on the next call that actually steps SWMM.
        ++nSwmmSkipped_;

        auto t1s = std::chrono::high_resolution_clock::now();
        tSwmmStep_ += std::chrono::duration<double>(t1s - t0).count();
        return;
    }

    // -------------------------//
    // Rate given to the sewer  //
    // -------------------------//
    // The rate is the volume accumulated over the time that the sewer
    // model is about to cover. The model generally runs past that time
    // by up to one routing step, so it receives the rate over the window
    // it has covered and not over the window that was asked for.
    //
    // What the model has received is therefore subtracted after the
    // loop and not before it. The remainder is carried into the next
    // window and may be negative, in which case the rate of the next
    // window is reduced until the two books meet. The volume given to
    // the sewer model then follows the volume drained from the surface
    // with a lag of at most one window.
    //
    // The divisor is the whole window and not the window less the lead
    // of the sewer model. The lead creeps up to just under the window
    // whenever the model runs past it by a fraction of a routing step,
    // so the reduced window tends to zero and the rate grows without
    // bound. The model then receives far more than is owed, the
    // remainder swings negative, the next window imposes a large
    // negative rate and the oscillation grows. With the whole window as
    // the divisor the window covered is within one routing step of it,
    // so what is given in excess or in deficit is a few percent and the
    // remainder corrects it at the next window.
    const double divisor = std::max(syncInterval, 1e-6);

    for (std::size_t i = 0; i < footprints_->size(); ++i)
    {
        // SIGNED: a negative rate withdraws from the node the water that
        // applyExchange() has already placed on the surface.
        double rate = pendingExchangeVolume_[i] / divisor;

        // Safety net: the imposed rate can never exceed what is needed to
        // move the whole pending volume within one window. This bounds the
        // feedback loop if the residual ever goes unstable again.
        const double rateCap = std::fabs(pendingExchangeVolume_[i]) / divisor;
        if (std::fabs(rate) > rateCap)
            rate = (rate > 0.0 ? rateCap : -rateCap);

        latFlowRate_[i] = rate;
    }

    // The pollutant load is derived from the banked mass over the SAME
    // window and reconciled the same way, so mass and volume cannot drift
    // apart by more than one window's worth. A load is signed for the same
    // reason a lateral inflow is: a negative load withdraws from the node
    // the mass that applyExchange() has already placed on the surface.
    if (qualityActive_ && nPollut_ > 0)
    {
        for (std::size_t k = 0; k < pendingMass_.size(); ++k)
            qualLoadRate_[k] = pendingMass_[k] / divisor;
    }

    drainWindowElapsed_ = 0.0;

    updateOutfallBC(WD, ELV);

    double windowCovered = 0.0;

    while (swmmTimeAccum_ + windowCovered + 1e-9 < syncInterval)
    {
        // The lateral inflow is imposed again before every routing
        // step. Whether it survives a routing step depends on the
        // version of the sewer model, and imposing it each time is
        // correct either way.
        for (std::size_t i = 0; i < footprints_->size(); ++i)
            swmm_->setNodeLateralInflow((*footprints_)[i].swmm_index,
                                        latFlowRate_[i]);

        // The load follows the same rule. The sewer model clears what
        // it has accumulated at a node at the start of every routing
        // step, so a load imposed once would only reach the first step
        // of the window.
        if (qualityActive_ && nPollut_ > 0)
        {
            for (std::size_t i = 0; i < footprints_->size(); ++i)
            {
                const int node = (*footprints_)[i].swmm_index;
                for (int p = 0; p < nPollut_; ++p)
                    swmm_->addNodeQualityLoad(
                        node, pollutIdx_[p],
                        qualLoadRate_[i * static_cast<std::size_t>(nPollut_) + p]);
            }
        }

        double daysAfter = 0.0;
        const int err = swmm_->step(&daysAfter);
        if (err != 0)
            throw std::runtime_error(
                "swmm_step failed with SWMM error code " + std::to_string(err));

        if (daysAfter <= 0.0)
        {
            swmmFinished_ = true;
            if (!swmmEndWarned_)
            {
                swmmEndWarned_ = true;
                std::cerr
                    << "[SewerManager] WARNING: SWMM reached the end of its own "
                       "simulation period (" << elapsedDays_ * 86400.0
                    << " s). From here on the surface runs UNCOUPLED. Set the "
                       "[OPTIONS] END_DATE/END_TIME in the .inp to at least the "
                       "surface simulation time.\n";
            }
            break;
        }

        const double stepSeconds = (daysAfter - elapsedDays_) * 86400.0;
        elapsedDays_   = daysAfter;
        windowCovered += stepSeconds;
        swmmSteppedThisIteration_ = true;

        for (std::size_t i = 0; i < footprints_->size(); ++i)
        {
            const auto& fp = (*footprints_)[i];
            if (fp.is_outfall) continue;

            double rate = swmm_->nodeOverflow(fp.swmm_index);
            if (!std::isfinite(rate)) { ++nNonFinite_; rate = 0.0; }
            rate = std::max(0.0, rate);

            const double vol = rate * stepSeconds;

            // The volume that the sewer model floods is not returned in
            // this mode. A node at its ceiling would shed it through the
            // flooding and have water withdrawn by the branch of the
            // surcharge at the same time, so the same water would be
            // returned twice.
            //
            // There is one return path per mode. The legacy path returns
            // what the sewer model sheds, and this one returns what the
            // difference of head drives and should not flood at all.
            // Flooding reported here means that the node needs a real
            // storage in the input file of the sewer model.
            if (legacyReturnMode_)
            {
                pendingOverflowVolume_[i] += vol;
                overflowRate_[i]           = rate;
                swmmFloodReturned_        += vol;
            }
            else
            {
                swmmFloodedAtCoupledNodes_ += vol;
            }
        }
    }

    // The budget of the return is refreshed from the volume that the
    // sewer model now holds. This is the only place where it may be
    // set, since it is the only place where the state of the sewer
    // model has moved. The exchange spends it and never adds to it.
    for (std::size_t i = 0; i < footprints_->size(); ++i)
    {
        const auto& fp = (*footprints_)[i];
        if (fp.is_outfall || !fp.has_real_storage) continue;

        const double stored = swmm_->nodeVolume(fp.swmm_index);
        returnBudget_[i] = maxSurchargeFraction_
                         * (std::isfinite(stored) ? std::max(0.0, stored) : 0.0);
    }

    // The two ends of the window that the exchange interpolates across
    // are recorded here. The head just read is the end of the window
    // that the sewer model has covered and the previous end becomes the
    // new start. On the first window the two are the same, so that
    // period runs on a head held still rather than ramping up from a
    // value that was never set.
    for (std::size_t i = 0; i < footprints_->size(); ++i)
    {
        const double h = swmm_->nodeHead((*footprints_)[i].swmm_index);
        nodeHeadPrev_[i] = headHistoryInit_ ? nodeHeadCurr_[i] : h;
        nodeHeadCurr_[i] = std::isfinite(h) ? h : nodeHeadPrev_[i];
    }
    headHistoryInit_  = true;
    headInterpWindow_ = syncInterval;

    // What the sewer model has run past the window is carried forward.
    swmmTimeAccum_ = std::max(0.0, swmmTimeAccum_ + windowCovered - syncInterval);

    overflowReleaseWindow_ = syncInterval;

    // Reconcile what the sewer model has received against what was
    // removed from the surface.
    for (std::size_t i = 0; i < footprints_->size(); ++i)
    {
        const double injected = latFlowRate_[i] * windowCovered;   // signed
        pendingExchangeVolume_[i] -= injected;
        cumInjectedVol_           += injected;

        // The mass is reconciled against the window that was covered,
        // as the volume is, so that running past the window or skipping
        // it moves both books by the same fraction and the
        // concentration they imply stays consistent.
        if (qualityActive_ && nPollut_ > 0)
        {
            for (int p = 0; p < nPollut_; ++p)
            {
                const std::size_t k =
                    i * static_cast<std::size_t>(nPollut_) + p;
                pendingMass_[k] -= qualLoadRate_[k] * windowCovered;
            }
        }

        // Runaway guard: a healthy residual is a fraction of one window's
        // exchange. If it grows without bound the coupling is oscillating.
        if (!residualWarned_ &&
            std::fabs(pendingExchangeVolume_[i]) > 1.0e4)
        {
            std::cerr
                << "[SewerManager] WARNING: exchange residual at node "
                << (*footprints_)[i].node_id << " has reached "
                << pendingExchangeVolume_[i]
                << " m3. The coupling is oscillating -- check the coupling "
                   "period against the SWMM routing step.\n";
            residualWarned_ = true;
        }
    }

    // Clear the imposed inflow so that a window without an exchange does
    // not silently keep injecting last window's rate.
    for (std::size_t i = 0; i < footprints_->size(); ++i)
        swmm_->setNodeLateralInflow((*footprints_)[i].swmm_index, 0.0);

    auto t1 = std::chrono::high_resolution_clock::now();
    tSwmmStep_ += std::chrono::duration<double>(t1 - t0).count();
    ++nSwmmCalls_;
}

// -------------------------//
// Stage of the outfalls    //
// -------------------------//
// ATTENTION, the sewer model writes the stage of an outfall from its
// own boundary condition unless the type of the outfall allows it to
// be imposed. A free or a normal outfall in the [OUTFALLS] section
// ignores what is set here.

void SewerManager::updateOutfallBC(const CA::CellBuffReal& WD,
                                   const CA::CellBuffReal& ELV)
{
    auto t0 = std::chrono::high_resolution_clock::now();

#ifdef CAFSWMM_KERNEL_EXCHANGE
    const_cast<CA::CellBuffReal&>(WD).retrievePoints(
        footprintPoints_, &wdScratch_[0],
        static_cast<CA::Unsigned>(wdScratch_.size()));
    if (!groundElevCached_)
        const_cast<CA::CellBuffReal&>(ELV).retrievePoints(
            footprintPoints_, &elvScratch_[0],
            static_cast<CA::Unsigned>(elvScratch_.size()));
#else
    const CA::Real* wdBuf  = static_cast<const CA::Real*>(WD);
    const CA::Real* elvBuf = static_cast<const CA::Real*>(ELV);
#endif

    for (std::size_t i = 0; i < footprints_->size(); ++i)
    {
        const auto& fp = (*footprints_)[i];
        if (!fp.is_outfall) continue;

        const CA::Unsigned idx = footprintCellIdx_[i];

#ifdef CAFSWMM_KERNEL_EXCHANGE
        const double wd  = static_cast<double>(wdScratch_[i]);
        const double elv = groundElevCached_
                         ? footprintGroundElev_[i]
                         : static_cast<double>(elvScratch_[i]);
#else
        const double wd  = static_cast<double>(wdBuf[idx]);
        const double elv = groundElevCached_
                         ? footprintGroundElev_[i]
                         : static_cast<double>(elvBuf[idx]);
#endif

        double depth = std::max((wd + elv) - fp.invert_elev, 0.0);

        // Flap gate: do not let a surface tailwater rise push the node up.
        if (fp.has_flap_gate)
            depth = std::min(depth, swmm_->nodeDepth(fp.swmm_index));

        swmm_->setNodeDepth(fp.swmm_index, depth);
    }

    auto t1 = std::chrono::high_resolution_clock::now();
    tOutfallBC_ += std::chrono::duration<double>(t1 - t0).count();
    ++nOutfallCalls_;
}

// ---------------------------------------------------------------------------

bool SewerManager::swmmSteppedThisIteration() const
{
    return swmmSteppedThisIteration_;
}

double SewerManager::pendingExchangeVolume() const
{
    return std::accumulate(pendingExchangeVolume_.begin(),
                           pendingExchangeVolume_.end(), 0.0);
}

void SewerManager::massBalanceReport() const
{
    const double residual = pendingExchangeVolume();

    // In SIGNED mode the return is carried by the lateral inflow (negative
    // rates), so what SWMM was given is drained - surcharged. In LEGACY mode
    // the return is SWMM's own flooding and SWMM only receives the drained
    // volume, so the closure check must compare against `drained` alone.
    const double net = legacyReturnMode_
                     ? cumDrainedVol_
                     : cumDrainedVol_ - cumSurchargedVol_;

    std::cout << "\n"
              << "=====================================\n"
              << "SewerManager Coupling Mass Balance\n"
              << "=====================================\n"
              << "Surface -> sewer (dH > 0)  : " << cumDrainedVol_    << " m3\n"
              << "Sewer -> surface (dH < 0)  : " << cumSurchargedVol_ << " m3\n"
              << "Net removed from surface   : "
              << (cumDrainedVol_ - cumSurchargedVol_)            << " m3\n"
              << "Net imposed on SWMM        : " << cumInjectedVol_   << " m3\n"
              << "  closure error            : "
              << (net - cumInjectedVol_ - residual) << " m3\n"
              << "Unreconciled residual      : " << residual          << " m3\n"
              << "SWMM lead over surface     : " << swmmTimeAccum_    << " s\n"
              << "Exchange sign reversals    : " << nReversals_       << "\n"
              << "Head-equalisation clips    : " << nHeadEqClipped_
              << (exchangeSubstep_ && nHeadEqClipped_ > nSubStepNodeVisits_ / 20
                  ? "   <-- still firing often under substepping: raise "
                    "Max Exchange Substeps"
                  : "")
              << "\n"
              << "Return-budget clips        : " << nReturnBudgetClipped_
              << (nReturnBudgetClipped_ == 0
                  ? "   <-- never bound: the return was governed by the "
                    "weir/orifice law alone"
                  : "")
              << "\n"
              << "Legacy return mode         : "
              << (legacyReturnMode_ ? "ON" : "off") << "\n"
              << "Exchange substepping       : "
              << (exchangeSubstep_ ? "ON" : "off")
              << (exchangeSubstep_ && legacyReturnMode_
                  ? "   <-- requested but IGNORED in LEGACY_OVERFLOW mode"
                  : "")
              << "\n"
              << "  mean substeps per node   : "
              << (nSubStepNodeVisits_ > 0
                  ? static_cast<double>(nSubStepsTaken_)
                    / static_cast<double>(nSubStepNodeVisits_)
                  : 0.0) << "\n"
              << "  max substeps observed    : " << maxSubStepsObserved_ << "\n"
              << "Max exchange depth step    : "
              << (maxExchangeDepthStep_ > 0.0 ? maxExchangeDepthStep_ : 0.0)
              << " m" << (maxExchangeDepthStep_ > 0.0 ? "" : "   (disabled)")
              << "\n"
              << "  largest applied          : " << maxDepthStepSeen_ << " m\n"
              << "  depth-step clips         : " << nDepthStepClipped_
              << (maxExchangeDepthStep_ > 0.0 && nDepthStepClipped_ == 0
                  ? "   <-- never bound: the cap is above anything the "
                    "exchange wanted, so it cost nothing and bought nothing"
                  : "")
              << "\n"
              << "  substep cap hits         : " << nSubStepCapHits_
              << (nSubStepCapHits_ > 0
                  ? "   <-- the limiter, not the substep count, bounded those"
                  : "")
              << "\n"
              << "SWMM flooding at coupled   : "
              << swmmFloodedAtCoupledNodes_ << " m3\n"
              << "SWMM flooding returned     : " << swmmFloodReturned_
              << " m3 (legacy return path)\n"
              << "  still pending on node    : "
              << std::accumulate(pendingOverflowVolume_.begin(),
                                 pendingOverflowVolume_.end(), 0.0) << " m3\n"
              << "Non-finite values skipped  : " << nNonFinite_ << "\n"
              << "Return / drainage ratio    : "
              << (cumDrainedVol_ > 0.0 ? cumSurchargedVol_ / cumDrainedVol_ : 0.0)
              << (cumSurchargedVol_ > cumDrainedVol_ * 1.05
                  ? "   <-- MORE CAME BACK THAN WENT IN: the coupling is creating water"
                  : "")
              << "\n"
              << "SWMM flow continuity error : " << swmmContinuity_ << " %"
              << (std::fabs(swmmContinuity_) > 5.0
                  ? "   <-- SWMM IS LOSING WATER: reduce ROUTING_STEP, raise MAX_TRIALS"
                  : "")
              << "\n"
              << "SWMM simulated time        : " << elapsedDays_ * 86400.0
              << " s" << (swmmFinished_ ? " (SWMM ENDED EARLY)" : "") << "\n";

    if (swmmFloodedAtCoupledNodes_ > 1e-6)
        std::cout << "WARNING: SWMM flooded coupled nodes ("
                  << swmmFloodedAtCoupledNodes_
                  << " m3) -- that volume was LOST. A junction holds nothing "
                     "(fullVolume == 0): make the coupled nodes [STORAGE] with "
                     "the ICM chamber/shaft plan area instead.\n";

    if (std::fabs(residual) > 1e-6)
        std::cout << "WARNING: exchange residual not reconciled at end of run.\n";

    // -- Pollutant mass, per species ---------------------------------------
    //
    // Reported with the same structure as the volume above, so the two can
    // be read side by side: what left the surface, what came back, what is
    // still banked, and whether the ledger ever bound. An implied
    // concentration is printed because it is the quickest sanity check --
    // if drained mass / drained volume is nowhere near the surface
    // concentrations you expect, the unit factor is wrong by a power of ten.
    if (qualityActive_ && nPollut_ > 0)
    {
        std::cout << "-------------------------------------\n"
                  << "Pollutant mass exchange (kg)\n";

        for (int p = 0; p < nPollut_; ++p)
        {
            double pending = 0.0;
            for (std::size_t i = 0; i < footprints_->size(); ++i)
                pending += pendingMass_[i * static_cast<std::size_t>(nPollut_) + p];

            const double net = cumMassDrained_[p] - cumMassReturned_[p];

            std::cout << "  " << swmm_->pollutantId(pollutIdx_[p]) << "\n"
                      << "    surface -> sewer       : " << cumMassDrained_[p]  << " kg\n"
                      << "    sewer -> surface       : " << cumMassReturned_[p] << " kg\n"
                      << "    net removed            : " << net << " kg\n"
                      << "    still banked at nodes  : " << pending << " kg\n";

            if (cumDrainedVol_ > 1e-9)
                std::cout << "    implied drained conc   : "
                          << (cumMassDrained_[p] / cumDrainedVol_)
                          << " kg m-3\n";
        }

        std::cout << "  ledger clips (return bound): " << nMassLedgerClipped_;
        if (nMassLedgerClipped_ > 0)
            std::cout << "   <-- the sewer tried to return more mass than it "
                         "was given; check the surface buildup/washoff source";
        std::cout << "\n";
    }
    else if (nPollut_ > 0)
    {
        std::cout << "Pollutant mass exchange    : INACTIVE (species resolved "
                     "but no surface mass buffers were supplied)\n";
    }

    std::cout << "=====================================\n";
}
