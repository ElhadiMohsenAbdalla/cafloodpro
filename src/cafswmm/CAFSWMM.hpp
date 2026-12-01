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

#ifndef _CAFSWMM_HPP_
#define _CAFSWMM_HPP_


//! \file CAFSWMM.hpp
//! Contains the entry point of a coupled run, which builds the
//! surface model, the sewer engine and the controller that keeps them
//! synchronised.
//! \author Elhadi Abdalla, University of Exeter,
//! contact: a.s.chen [at] exeter.ac.uk
//! \date 2026-11


#include "ArgsData.hpp"
#include "Setup.hpp"
#include "Rain.hpp"
#include "Inflow.hpp"
#include "WaterLevel.hpp"
#include "TimePlot.hpp"
#include "RasterGrid.hpp"
#include "SpatialTemporal.hpp"
#include "SpatialTemporalDense.hpp"
#include "ca2D.hpp"
#include "CAFlood.hpp"

int CAFSWMM(const ArgsData& ad, Setup& setup, CA::AsciiGrid<CA::Real>& eg,
              const std::vector<SpatialTemporal>& sts,
              const std::vector<RainEvent>& res, const std::vector<WLEvent>& wles,
              const std::vector<IEvent>& ies,
              const std::vector<TimePlot>& tps, std::vector<RasterGrid>& rgs,
              CA::CellBuffReal** timeGrid, double& thresholdDepth,
              double& currentTime, CA::State& resultcode,
              bool& abortIt,
              SpatialTemporalDense& _std,
              bool preProcessing);

#endif  // _CAFSWMM_HPP_
