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

#ifndef _COUPLINGCONTROLLER_HPP_
#define _COUPLINGCONTROLLER_HPP_


//! \file CouplingController.hpp
//! Contains the class that keeps the surface model and the sewer model
//! on the same clock. The surface model is advanced with its own
//! adaptive time step and the sewer model is advanced once per
//! coupling period, following Chen et al. (2007).
//! \author Elhadi Abdalla, University of Exeter,
//! contact: a.s.chen [at] exeter.ac.uk
//! \date 2026-11


#include"Setup.hpp"
#include"CAFlood.hpp"
#include"SewerManager.hpp"


//! Advance the surface model and the sewer model together.
//!
//! The surface time step is clipped so that the time accumulated since
//! the last exchange lands on the coupling period, and the sewer model
//! is advanced at those instants.
//!
//! The synchronisation counts the time that the surface model has
//! actually consumed rather than reading its absolute clock. The
//! surface model rounds its clock to the boundaries of the update
//! period, so the absolute time can leave the grid of the coupling,
//! and adding the period to a target time over and over accumulates
//! the error of the floating point addition over a long run.
class CouplingController
{
public:
    CouplingController(Setup& setup,
                       CafloodBMI& model,
                       SewerManager& sewer,
                       double couplingPeriod = 30.0);
    ~CouplingController();

    //! Advance both models by one surface time step and exchange the
    //! water when the coupling period has elapsed.
    void step();

    double couplingPeriod() const { return couplingPeriod_; }

private:
    Setup&        setup_;
    CafloodBMI&   model_;
    SewerManager& sewer_;

    double couplingPeriod_;

    //! Fraction of the natural time step below which the step is left
    //! unclipped. The window then overshoots by that much instead of
    //! taking a step too small to be useful.
    double minClipFraction_ = 0.05;

    double sinceSync_ = 0.0;   //!< Surface seconds since the last exchange.

    double tUpdate_   = 0.0;
    double tFinalize_ = 0.0;
    double tCoupling_ = 0.0;
    double dtSum_     = 0.0;

    long long nUpdate_   = 0;
    long long nFinalize_ = 0;
    long long nCoupling_ = 0;
    long long nSync_     = 0;

    //! Time below which the window is taken as closed. It has to stay
    //! well above the resolution of a single precision time step, which
    //! is around 6e-8 s near one second, otherwise the remainder left by
    //! a clipped step becomes a step of its own.
    static constexpr double SYNC_EPS = 1e-4;   // s
};

#endif  // _COUPLINGCONTROLLER_HPP_
