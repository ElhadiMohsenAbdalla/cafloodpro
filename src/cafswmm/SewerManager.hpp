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

#ifndef _SEWERMANAGER_HPP_
#define _SEWERMANAGER_HPP_


//! \file SewerManager.hpp
//! Contains the class that computes the exchange of water, and of
//! pollutant, between the surface model and the sewer model at the
//! footprint of each node.
//! \author Elhadi Abdalla, University of Exeter,
//! contact: a.s.chen [at] exeter.ac.uk
//! \date 2026-11


#include"ca2D.hpp"
#include"FootprintBuilder.hpp"
#include"ISwmmEngine.hpp"
#include<string>
#include<vector>
#include<memory>


//! Compute the exchange between the two models and keep the account of
//! the volume and of the mass that crosses it.
//!
//! The exchange is evaluated at every surface time step on the cell of
//! each node. The volume is accumulated per node and imposed on the
//! sewer model as a lateral inflow when the coupling window closes, so
//! the two models only have to meet once per window.
class SewerManager
{
public:

    explicit SewerManager(
        std::unique_ptr<ISwmmEngine> engine);

    ~SewerManager();

    //! Open the sewer model, resolve the nodes of the footprints and
    //! read the geometry of each node.
    void init(const std::string& swmmInpFile,
              std::vector<NodeFootprint>& footprints,
              CA::Grid& grid);

    //! Reset the volumes of the current surface step.
    void startStep();

    //! Exchange the water between the two models, evaluated at every
    //! surface step. The direction follows the sign of
    //!
    //!     dH = (water level on the surface) - (head in the sewer node)
    //!
    //! with dH > 0 the water drains from the surface into the sewer and
    //! with dH < 0 it is returned to the surface. It is one law and it
    //! is continuous through dH = 0. The net volume of each node is
    //! accumulated and imposed on the sewer model as a signed lateral
    //! inflow when the coupling window closes.
    void applyExchange(CA::CellBuffReal& WD,
                       const CA::CellBuffReal& ELV,
                       double dt,
                       double dx,
                       double dy);

    //! Advance the sewer model by at least syncInterval seconds, and
    //! carry whatever it has run beyond that into the next call.
    void step(double syncInterval,
              const CA::CellBuffReal& WD,
              const CA::CellBuffReal& ELV);

    //! Drive the stage of the outfalls from the water level on the
    //! surface.
    void updateOutfallBC(const CA::CellBuffReal& WD,
                         const CA::CellBuffReal& ELV);

    bool swmmSteppedThisIteration() const;

    bool isSwmmFinished() const { return swmmFinished_; }

    double totalDrainedThisStep()    const { return stepDrainedVol_; }
    double totalSurchargedThisStep() const { return stepSurchargedVol_; }

    // -------------------------//
    // Mass balance             //
    // -------------------------//

    double cumulativeDrained()    const { return cumDrainedVol_; }
    double cumulativeInjected()   const { return cumInjectedVol_; }
    double cumulativeSurcharged() const { return cumSurchargedVol_; }
    //! Net volume exchanged that has not been given to the sewer model yet.
    double pendingExchangeVolume()const;
    void   massBalanceReport()    const;

    //! Cells where the exchange happens. They are needed by the caller
    //! to force them into the computational domain when the domain is
    //! expanded during the simulation.
    const std::vector<CA::Unsigned>& exchangeCellIndices() const
    {
        return footprintCellIdx_;
    }

    // -------------------------//
    // Limiters                 //
    // -------------------------//

    //! Fraction of the water of a cell that one step may remove.
    void setMaxDrainFraction(double f) { maxDrainFraction_ = f; }

    //! Fraction of the volume stored at the node that one step may
    //! return to the surface.
    void setMaxSurchargeFraction(double f) { maxSurchargeFraction_ = f; }

    //! Difference of head in m below which no water is exchanged. It is
    //! applied in both directions so that the law stays continuous
    //! through dH = 0.
    void setExchangeDeadband(double m) { exchangeDeadband_ = m; }

    //! Fraction of the volume that levels the two heads that one step
    //! may move, in either direction.
    //!
    //! The weir and the orifice laws give what the opening could pass
    //! and know nothing of how much water either side holds. Moving
    //! more than the volume that levels the two heads makes dH change
    //! sign, the next step moves the water back, and the stability
    //! condition of the surface model drives the time step down. A
    //! factor of 0.5 can at most halve dH, so the exchange cannot cross
    //! zero. A factor of 0 removes the limiter.
    void setHeadEqFactor(double f) { headEqFactor_ = f; }

    //! Interpolate the head of the node across the coupling window
    //! instead of holding it at the value of the last update of the
    //! sewer model. A frozen head lets dH change sign inside a window,
    //! since the sewer model is advanced once per window while the
    //! exchange is evaluated at every surface step. The cost is a lag
    //! of one coupling period.
    void setInterpolateNodeHead(bool on) { interpolateNodeHead_ = on; }

    // -------------------------//
    // Local time stepping      //
    // -------------------------//

    //! Advance the exchange on its own sub-step inside one surface step.
    //!
    //! The exchange is a source: it adds or removes water at the cell of
    //! the node without moving water between neighbouring cells, so no
    //! state of a neighbour enters its evaluation. A source can be
    //! advanced on its own time step without any treatment of the faces
    //! of the cell and without an account of the flux across them.
    //!
    //! Within one surface step the exchange is evaluated m times with a
    //! sub-step dt/m. The difference of head, the discharge and both
    //! limiters are recomputed at every sub-step from the depth of the
    //! cell and from the volume accumulated so far, so that the limiters
    //! still hold when they are applied m times. A limiter evaluated
    //! once at the top of the step would let a cell release more water
    //! than it holds, which is why nothing is taken out of the loop.
    //!
    //! The number of sub-steps is chosen for each node so that one
    //! sub-step moves at most the volume that levels the two heads,
    //!
    //!     m = ceil( |Q| dt / (f_eq |dH| A_e) )
    //!
    //! which is the criterion that the head equalisation limiter
    //! applies. With the sub-stepping on, that limiter should then
    //! hardly ever act.
    //!
    //! With the sub-stepping off every node takes m = 1 and the
    //! arithmetic is the same as it is without the option.
    void setExchangeSubstepping(bool on) { exchangeSubstep_ = on; }

    //! Largest number of sub-steps that one node may take. When it is
    //! reached the head equalisation limiter bounds the exchange as it
    //! does without the sub-stepping.
    void setMaxExchangeSubsteps(int m)
    {
        maxExchangeSubsteps_ = (m < 1 ? 1 : m);
    }

    //! Largest change of depth in m that one surface step may impose on
    //! the cell of a node, in either direction. A value <= 0 removes it.
    //!
    //! The exchange does not enter the stability condition of the
    //! surface model directly. It reaches the time step through the
    //! depth it leaves on the cell, which becomes a gradient of the
    //! water level, which becomes a velocity, and the time step follows
    //! the largest velocity of the whole grid,
    //!
    //!     v = (1/n) h^(2/3) sqrt(dwd / dx)      dt = alpha dx / max(v)
    //!
    //! Bounding the change of depth bounds the gradient and so the
    //! velocity that the exchange can produce.
    //!
    //! Nothing is kept aside. The difference of head that drove the
    //! part of the exchange that was cut is still there at the next
    //! step, so the volume moves then and the mass is conserved without
    //! any further account. What it costs is a lag in the exchange
    //! rather than a collapse of the time step.
    //!
    //! The bound applies to the whole surface step and not to each
    //! sub-step, so it holds when the sub-stepping is on as well. The
    //! rate it implies is cap*A/dt, which grows as the time step falls,
    //! so it cannot act while the time step is already small.
    void setMaxExchangeDepthStep(double m) { maxExchangeDepthStep_ = m; }

    // -------------------------//
    // Legacy return path       //
    // -------------------------//
    // The water comes back to the surface from the flooding that the
    // sewer model reports and not from the head difference law, and the
    // dH < 0 branch is switched off. It is there to reproduce the
    // results of the earlier versions. It is not the configuration to
    // use for new work: the flooded volume is water that the sewer
    // model has already discarded, so the return follows the capping of
    // the node at its rim rather than any law of the exchange.
    //
    // A faithful run of that path also needs an inlet area of zero, a
    // drain fraction of one and a coupling period equal to the routing
    // step of the sewer model.

    void setLegacyReturnMode(bool on) { legacyReturnMode_ = on; }
    bool legacyReturnMode() const     { return legacyReturnMode_; }

    //! Legacy path only. Largest depth in m that one surface step may
    //! add to the cell of a node. The rate at which the sewer model
    //! floods can be of several m^3/s over a single cell, and releasing
    //! it at once builds a spike deep enough to collapse the adaptive
    //! time step. What cannot be released stays pending and is released
    //! over the following steps, so the volume is conserved. A value <= 0
    //! removes the bound.
    void setMaxReleaseDepthStep(double m) { maxReleaseDepthStep_ = m; }

    //! Legacy path only. A node that is flooding, or that still owes the
    //! surface the volume it has flooded, takes no drainage. Without it
    //! the weir takes back the water that has just been returned, since
    //! the head of a flooding node sits at the rim and dH is positive
    //! again at the next step.
    void setBlockDrainWhileFlooding(bool on) { blockDrainWhileFlooding_ = on; }

    // -------------------------//
    // Water quality            //
    // -------------------------//
    // The mass of pollutant follows the water of the exchange and takes
    // the concentration of the side that gives the water up. Both calls
    // below have to be made before the first exchange; leaving either
    // one out keeps the quality inactive and the water is exchanged as
    // it is without it.

    //! Match the species of the surface model against the pollutants of
    //! the sewer model by name and never by index, since the two models
    //! order their species on their own. False is returned, and the
    //! quality stays inactive, when the engine has no quality, when a
    //! name is not found, or when a species has no equivalent in mass.
    //! The reason is written.
    bool initQuality(const std::vector<std::string>& surfaceSpecies);

    //! Buffers that hold the mass on the surface, one per species in the
    //! order of the names given to initQuality(), each in kg per cell.
    void setQualityBuffers(const std::vector<CA::CellBuffReal*>& md);

    bool   qualityActive()              const { return qualityActive_; }
    double cumulativeMassDrained(int p)  const;
    double cumulativeMassReturned(int p) const;

private:

    //! Signed discharge of the weir and orifice laws alone, with no
    //! limiter applied, positive from the surface to the sewer. Zero is
    //! returned inside the deadband, for a closed flap gate and where
    //! there is no water to drain. It is kept apart so that the loop of
    //! the sub-steps and the count of the sub-steps use one expression
    //! of the law instead of two that can drift apart.
    double exchangeDischarge(const NodeFootprint& fp,
                             double dH,
                             double wd) const;

    std::unique_ptr<ISwmmEngine> swmm_;

    CA::Grid* grid_ = nullptr;
    std::vector<NodeFootprint>* footprints_ = nullptr;

    bool swmmSteppedThisIteration_ = false;

    //! Net volume exchanged at each node since the last window closed.
    //! It is positive when it is owed to the sewer model.
    std::vector<double> pendingExchangeVolume_;
    std::vector<double> latFlowRate_;   //!< Signed rate imposed on the sewer.

    // Legacy return path only.
    bool                legacyReturnMode_     = false;
    std::vector<double> pendingOverflowVolume_;
    std::vector<double> overflowRate_;   //!< Last rate of flooding in m^3/s.
    double              overflowReleaseWindow_ = 0.0;

    bool                residualWarned_ = false;

    double              maxReleaseDepthStep_      = 0.05;  //!< m per surface step.
    bool                blockDrainWhileFlooding_  = true;
    double              headEqFactor_             = 0.5;
    long long           nHeadEqClipped_           = 0;
    double              swmmFloodReturned_        = 0.0;  //!< m^3, legacy return.
    long long           nNonFinite_               = 0;    //!< Guard against NaN.
    bool                swmmEndWarned_            = false;
    bool                nodeTablePrinted_         = false;

    //! Seconds by which the sewer model leads the surface model. It is
    //! kept between the calls, since a routing step larger than the
    //! coupling period would otherwise make the sewer run ahead.
    double swmmTimeAccum_      = 0.0;

    double drainWindowElapsed_ = 0.0;
    double elapsedDays_        = 0.0;

    bool swmmFinished_ = false;

    double stepDrainedVol_    = 0.0;
    double stepSurchargedVol_ = 0.0;
    double cumDrainedVol_     = 0.0;
    double cumInjectedVol_    = 0.0;   //!< Volume given to the sewer model.
    double cumSurchargedVol_  = 0.0;

    double maxDrainFraction_     = 0.5;
    double maxSurchargeFraction_ = 0.5;
    double exchangeDeadband_     = 0.001;   //!< m
    double swmmContinuity_       = 0.0;     //!< Routing error of the sewer, %.

    //! The sewer model should never flood a coupled node once the law of
    //! the exchange releases the water. When it does, the surcharge
    //! depth of the node is too small and that volume is lost.
    double swmmFloodedAtCoupledNodes_ = 0.0;

    double tApplyExchange_ = 0.0;
    double tSwmmStep_      = 0.0;
    double tOutfallBC_     = 0.0;

    long long nExchangeCalls_ = 0;
    long long nSwmmCalls_     = 0;
    long long nOutfallCalls_  = 0;
    long long nSwmmSkipped_   = 0;
    long long nReversals_     = 0;   //!< Times the exchange changed direction.

    std::vector<int> lastExchangeSign_;

    std::vector<CA::Unsigned> footprintCellIdx_;

    //! The exchange cells as a list of points, and the room to hold
    //! their depth and their ground on the host. They are only used
    //! when the exchange goes through the CA function, where the
    //! buffers may live in the memory of a device and cannot be
    //! reached by their pointer.
    CA::PointList          footprintPoints_;
    std::vector<CA::Real>  wdScratch_;
    std::vector<CA::Real>  elvScratch_;
    std::vector<double>       footprintGroundElev_;
    bool                      groundElevCached_ = false;
    bool                      junctionCapWarned_ = false;

    //! Volume that each node may still return to the surface. It is
    //! refreshed in step() from the volume the sewer model reports and
    //! spent by the exchange. The second bound is the ledger of the
    //! whole network, the volume drained less the volume returned, which
    //! makes it impossible to give back more than has been taken when
    //! the network has no inflow of its own.
    std::vector<double> returnBudget_;
    long long           nReturnBudgetClipped_ = 0;

    // State of the sub-stepping of the exchange.
    bool      exchangeSubstep_     = false;
    int       maxExchangeSubsteps_ = 32;
    long long nSubStepsTaken_      = 0;   //!< Summed over the nodes and the calls.
    long long nSubStepNodeVisits_  = 0;   //!< Divisor of the mean.
    long long nSubStepCapHits_     = 0;   //!< Times the bound on m was reached.
    int       maxSubStepsObserved_ = 1;

    double    maxExchangeDepthStep_ = 0.0;  //!< m per surface step, 0 is off.
    long long nDepthStepClipped_    = 0;
    double    maxDepthStepSeen_     = 0.0;  //!< Largest change of depth applied.

    // State of the water quality. The arrays that hold one value per
    // node and per species are laid out as [node * nPollut_ + p].
    bool                qualityActive_ = false;
    int                 nPollut_       = 0;
    std::vector<int>    pollutIdx_;        //!< Species to index of the engine.
    std::vector<double> pollutFactor_;     //!< kg/m^3 per unit of the engine.
    std::vector<CA::CellBuffReal*> mdBuf_; //!< Mass on the surface in kg per cell.
    std::vector<double> pendingMass_;      //!< Not yet given to the sewer model.
    std::vector<double> qualLoadRate_;     //!< Load imposed in kg/s.
    std::vector<double> cumMassDrained_;   //!< Per species in kg.
    std::vector<double> cumMassReturned_;  //!< Per species in kg.
    long long           nMassLedgerClipped_ = 0;

    //! Head of each node at the two ends of the window that the surface
    //! model is marching through, used by the interpolation.
    std::vector<double> nodeHeadPrev_;
    std::vector<double> nodeHeadCurr_;
    double              headInterpWindow_    = 0.0;
    bool                headHistoryInit_     = false;
    bool                interpolateNodeHead_ = false;
};

#endif  // _SEWERMANAGER_HPP_
