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

#ifndef _CAFLOOD_HPP_
#define _CAFLOOD_HPP_


//! \file CAFlood.hpp
//! Contains the class that drives the surface model, the refactored
//! form of the CADDIES2D simulation loop. The state is hidden behind
//! an implementation structure so that the CA headers stay out of the
//! public interface.
//! \author Elhadi Abdalla, University of Exeter,
//! contact: a.s.chen [at] exeter.ac.uk
//! \date 2026-11


#include <memory>
#include <vector>

// Only the declaration, so that ca2D.hpp stays out of this header.
// The state of the CA is in CafloodBMI_Impl, in CAFlood.cpp.
struct CafloodBMI_Impl;

// Project types used in the public API (these headers do NOT pull in CA core).
#include "ArgsData.hpp"
#include "Setup.hpp"
#include "Rain.hpp"
#include "Inflow.hpp"
#include "WaterLevel.hpp"
#include "TimePlot.hpp"
#include "RasterGrid.hpp"
#include "SpatialTemporal.hpp"
#include "SpatialTemporalDense.hpp"

// CA::CellBuffReal / CA::State appear in the signature, so we DO need ca2D here.
#include "ca2D.hpp"

class CafloodBMI
{
public:
    CafloodBMI();
    ~CafloodBMI();

    CafloodBMI(const CafloodBMI&)            = delete;
    CafloodBMI& operator=(const CafloodBMI&) = delete;

    void initialize(
        const ArgsData& ad, Setup& setup, CA::AsciiGrid<CA::Real>& eg,
        const std::vector<SpatialTemporal>& sts,
        const std::vector<RainEvent>& res,
        const std::vector<WLEvent>& wles,
        const std::vector<IEvent>& ies,
        const std::vector<TimePlot>& tps,
        std::vector<RasterGrid>& rgs,
        CA::CellBuffReal** timeGrid,
        double& thresholdDepth,
        double& currentTime,
        CA::State& resultcode,
        bool& abortIt,
        SpatialTemporalDense& _std,
        bool preProcessing);

    bool isDone() const;
    void update();
    void finalizeStep();
    int  finalize();
    double getCurrentVelocityMax() const;
    void setStepVolumes(double drained, double surcharged);

    void enableRain();
    void disableRain();
    CA::CellBuffReal& accessWD();
    const CA::BoxList& getCompDomain() const;

    const CA::CellBuffReal& getWD() const;
    const CA::CellBuffReal& getELV() const;
    double getDt() const;
    double getDx() const;
    double getDy() const;
    CA::Grid& getGrid();

    // Current surface simulated time [s].
    double getCurrentTime() const;

    // Clip the next surface timestep so that (t + dt) does not overshoot
    // the given synchronisation instant. Must be called AFTER finalizeStep()
    // (which computes the natural adaptive dt) and BEFORE update() consumes
    // it. No-op if maxDt <= 0 or already smaller than the natural dt.
    void clipNextDt(double maxDt);

    //! The adaptive dt the model would have taken without clipping.
    //! Equals getDt() when the current step has not been clipped.
    double getNaturalDt() const;

private:
    std::unique_ptr<CafloodBMI_Impl> m_impl;
};

#endif  // _CAFLOOD_HPP_
