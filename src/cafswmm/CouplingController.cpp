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

//! \file CouplingController.cpp
//! contact: a.s.chen [at] exeter.ac.uk
//! \date 2026-11


#include"CouplingController.hpp"
#include<algorithm>
#include<cmath>
#include<chrono>
#include<iostream>
#include<stdexcept>


CouplingController::CouplingController(Setup& setup,
                                       CafloodBMI& model,
                                       SewerManager& sewer,
                                       double couplingPeriod)
    : setup_(setup),
      model_(model),
      sewer_(sewer),
      couplingPeriod_(couplingPeriod)
{
    if (couplingPeriod_ <= 0.0)
        throw std::invalid_argument("CouplingController: couplingPeriod must be > 0");
}


// Write the time spent in each part of the simulation.
CouplingController::~CouplingController()
{
    auto perCallUs = [](double t, long long n)
    {
        return n > 0 ? (t * 1.0e6) / static_cast<double>(n) : 0.0;
    };

    std::cout << "\n"
              << "=====================================\n"
              << "CouplingController Profiling\n"
              << "=====================================\n"
              << "model.update()      : " << tUpdate_ << " s ("
              << nUpdate_ << " calls, "
              << perCallUs(tUpdate_, nUpdate_) << " us/call)\n"
              << "coupling block      : " << tCoupling_ << " s ("
              << nCoupling_ << " calls, "
              << perCallUs(tCoupling_, nCoupling_) << " us/call)\n"
              << "model.finalizeStep(): " << tFinalize_ << " s ("
              << nFinalize_ << " calls, "
              << perCallUs(tFinalize_, nFinalize_) << " us/call)\n"
              << "sewer exchanges     : " << nSync_
              << " (period " << couplingPeriod_ << " s)\n";

    std::cout << "Average dt          : "
              << (nUpdate_ > 0 ? dtSum_ / static_cast<double>(nUpdate_) : 0.0)
              << " s\n"
              << "TOTAL               : "
              << (tUpdate_ + tCoupling_ + tFinalize_) << " s\n"
              << "=====================================\n";
}


// Advance the two models by one surface time step.
void CouplingController::step()
{
    using clock = std::chrono::high_resolution_clock;

    const bool coupled = setup_.include_swmm;

    // -------------------------//
    // Clip the surface step    //
    // -------------------------//
    if (coupled)
    {
        const double remaining = couplingPeriod_ - sinceSync_;

        // The surface step is clipped so that the window closes on the
        // coupling period, but not when what is left of the window is a
        // sliver. A clipped step of a fraction of a millisecond still
        // costs a sweep of the whole grid, and with a coupling period of
        // one second against a natural step of a third of a second a
        // large part of the steps are clipped.
        //
        // Letting the window overshoot a little instead does not change
        // the exchange, because step() below is given the window that
        // has elapsed and not the nominal period, so the rate imposed on
        // the sewer model is divided by the true interval either way.
        const double natural = model_.getNaturalDt();

        // The floor is the larger of the minimum step of the setup and a
        // small fraction of the natural step. The minimum step alone is
        // not enough when the natural step has collapsed, and the
        // fraction alone is not enough when it has not. clipNextDt() does
        // not apply the minimum step that computeDT() applies, so this is
        // the only place where it can be imposed.
        double floorDt = static_cast<double>(setup_.time_mindt);
        if (natural > 0.0)
            floorDt = std::max(floorDt, minClipFraction_ * natural);

        if (remaining > SYNC_EPS && remaining > floorDt)
            model_.clipNextDt(remaining);
    }

    auto t0 = clock::now();
    model_.update();
    auto t1 = clock::now();

    tUpdate_ += std::chrono::duration<double>(t1 - t0).count();
    ++nUpdate_;

    // getDt() still gives the step that has just been consumed, since
    // finalizeStep() has not recomputed the adaptive step yet.
    const double dtUsed = model_.getDt();
    dtSum_ += dtUsed;

    // -------------------------//
    // Exchange                 //
    // -------------------------//
    auto tc0 = clock::now();

    if (coupled)
    {
        sewer_.startStep();

        // One exchange per surface step. The sign of the difference
        // between the water level on the surface and the head in the
        // node gives the direction, so the drainage and the surcharge
        // are not computed in two separate stages.
        sewer_.applyExchange(
            model_.accessWD(),
            model_.getELV(),
            dtUsed,
            model_.getDx(),
            model_.getDy());

        sinceSync_ += dtUsed;

        if (sinceSync_ >= couplingPeriod_ - SYNC_EPS)
        {
            // The window that has elapsed is passed, not the period.
            sewer_.step(sinceSync_, model_.getWD(), model_.getELV());
            sinceSync_ = 0.0;
            ++nSync_;
        }

        model_.setStepVolumes(sewer_.totalDrainedThisStep(),
                              sewer_.totalSurchargedThisStep());
    }
    else
    {
        model_.setStepVolumes(0.0, 0.0);
    }

    auto tc1 = clock::now();
    tCoupling_ += std::chrono::duration<double>(tc1 - tc0).count();
    ++nCoupling_;

    // -------------------------//
    // Next adaptive step       //
    // -------------------------//
    auto tf0 = clock::now();
    model_.finalizeStep();
    auto tf1 = clock::now();

    tFinalize_ += std::chrono::duration<double>(tf1 - tf0).count();
    ++nFinalize_;
}
