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

#ifndef _SWMM6ENGINE_HPP_
#define _SWMM6ENGINE_HPP_


//! \file Swmm6Engine.hpp
//! Contains the implementation of ISwmmEngine that drives OpenSWMM 6.
//! \author Elhadi Abdalla, University of Exeter,
//! contact: a.s.chen [at] exeter.ac.uk
//! \date 2026-11


#include "ISwmmEngine.hpp"

#include <openswmm/engine/openswmm_engine.h>
#include <openswmm/engine/openswmm_nodes.h>

class Swmm6Engine : public ISwmmEngine
{
public:

    Swmm6Engine();

    ~Swmm6Engine();

    int open(
        const std::string& inp,
        const std::string& rpt,
        const std::string& out) override;

    int start(int saveFlag) override;

    int step(double* elapsedDays) override;

    void end() override;

    void report() override;

    void close() override;

    int nodeIndex(
        const char* id) override;

    int nodeType(
        int idx) override;

    bool isOutfall(
        int idx) override;

    double nodeInvertElev(
        int idx) override;

    double nodeMaxDepth(
        int idx) override;

    double nodeHead(
        int idx) override;

    double nodeDepth(
        int idx) override;

    double nodeOverflow(
        int idx) override;

    void setNodeDepth(
        int idx,
        double depth) override;

    void setNodeLateralInflow(
        int idx,
        double flow) override;

    double nodeInflow(
        int idx) override;

    double nodeVolume(
        int idx) override;

    // -- Water quality ---------------------------------------------------

    bool supportsQuality() const override;

    int pollutantCount() override;

    int pollutantIndex(
        const char* id) override;

    const char* pollutantId(
        int pollut) override;

    double qualityUnitFactor(
        int pollut) override;

    double nodeQuality(
        int node,
        int pollut) override;

    void addNodeQualityLoad(
        int node,
        int pollut,
        double kgPerSecond) override;

    void setNodeQuality(
        int node,
        int pollut,
        double conc) override;

private:

    SWMM_Engine engine_;
};

#endif  // _SWMM6ENGINE_HPP_
