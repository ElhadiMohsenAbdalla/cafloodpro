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

#ifndef _SWMM5ENGINE_HPP_
#define _SWMM5ENGINE_HPP_


//! \file Swmm5Engine.hpp
//! Contains the implementation of ISwmmEngine that drives EPA SWMM 5
//! through its toolkit.
//! \author Elhadi Abdalla, University of Exeter,
//! contact: a.s.chen [at] exeter.ac.uk
//! \date 2026-11


#include <string>
#include <vector>

#include "ISwmmEngine.hpp"

class Swmm5Engine : public ISwmmEngine
{
public:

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

    double flowContinuityError() override;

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

    /// Cache for pollutantId(): the interface returns a borrowed pointer,
    /// the toolkit fills a caller-owned buffer. Unused without the quality
    /// patch.
    std::vector<std::string> pollutIds_;
};

#endif  // _SWMM5ENGINE_HPP_
