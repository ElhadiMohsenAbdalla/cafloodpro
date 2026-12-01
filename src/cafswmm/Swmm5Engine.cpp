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

//! \file Swmm5Engine.cpp
//! \author Elhadi Abdalla, University of Exeter,
//! contact: a.s.chen [at] exeter.ac.uk
//! \date 2026-11

#include "Swmm5Engine.hpp"

#include <stdexcept>

#include "swmm5.h"

int Swmm5Engine::open(
    const std::string& inp,
    const std::string& rpt,
    const std::string& out)
{
    return swmm_open(
        inp.c_str(),
        rpt.c_str(),
        out.c_str());
}

int Swmm5Engine::start(int saveFlag)
{
    return swmm_start(saveFlag);
}

int Swmm5Engine::step(double* elapsedDays)
{
    return swmm_step(elapsedDays);
}

void Swmm5Engine::end()
{
    swmm_end();
}

void Swmm5Engine::report()
{
    swmm_report();
}

void Swmm5Engine::close()
{
    swmm_close();
}

int Swmm5Engine::nodeIndex(
    const char* id)
{
    return swmm_getIndex(
        swmm_NODE,
        id);
}

int Swmm5Engine::nodeType(
    int idx)
{
    return static_cast<int>(
        swmm_getValue(
            swmm_NODE_TYPE,
            idx));
}

bool Swmm5Engine::isOutfall(
    int idx)
{
    // SWMM 5 node enum: JUNCTION=0, OUTFALL=1, STORAGE=2, DIVIDER=3.
    return nodeType(idx) == 1;
}

double Swmm5Engine::nodeInvertElev(
    int idx)
{
    return swmm_getValue(
        swmm_NODE_ELEV,
        idx);
}

double Swmm5Engine::nodeMaxDepth(
    int idx)
{
    return swmm_getValue(
        swmm_NODE_MAXDEPTH,
        idx);
}

double Swmm5Engine::nodeHead(
    int idx)
{
    return swmm_getValue(
        swmm_NODE_HEAD,
        idx);
}

double Swmm5Engine::nodeDepth(
    int idx)
{
    return swmm_getValue(
        swmm_NODE_DEPTH,
        idx);
}

double Swmm5Engine::nodeOverflow(
    int idx)
{
    return swmm_getValue(
        swmm_NODE_OVERFLOW,
        idx);
}

void Swmm5Engine::setNodeDepth(
    int idx,
    double depth)
{
    swmm_setValue(
        swmm_NODE_DEPTH,
        idx,
        depth);
}

void Swmm5Engine::setNodeLateralInflow(
    int idx,
    double flow)
{
    swmm_setValue(
        swmm_NODE_LATFLOW,
        idx,
        flow);
}

double Swmm5Engine::nodeInflow(int idx)
{
    return swmm_getValue(swmm_NODE_INFLOW, idx);
}

double Swmm5Engine::nodeVolume(int idx)
{
    // Real only for [STORAGE] nodes; identically 0 for a junction because
    // node_getVolume() falls to fullVolume*(d/fullDepth) and fullVolume == 0.
    return swmm_getValue(swmm_NODE_VOLUME, idx);
}

double Swmm5Engine::flowContinuityError()
{
    float runoffErr = 0.0f, flowErr = 0.0f, qualErr = 0.0f;
    swmm_getMassBalErr(&runoffErr, &flowErr, &qualErr);
    return static_cast<double>(flowErr);
}

// -------------------------//
// Water quality            //
// -------------------------//
// EPA SWMM 5.2 exposes no water quality in its toolkit. The only
// symbol related to it in swmm5.h is the quality argument of
// swmm_getMassBalErr(), so there is no way to read or to write the
// pollutant of a node from outside the engine.
//
// The hook that is needed is there inside the engine and it is small.
// The model builds the pollutant inflow of a node as a load in
// Node[j].newQual[p], which is cleared at the start of every routing
// step, filled from the external inflows and from the links, and then
// divided by the inflow to give a concentration. Adding a load before
// the quality routing runs is the same as an entry in the [INFLOWS]
// section, and the model mixes it at the node as it does its own. The
// water side already works that way: the lateral inflow set through
// the toolkit is stored at the node and consumed by the routing.
//
// The patch that adds the same for the quality, an array on the node
// and five toolkit functions, is distributed with the model. Build the
// sewer model with CAFSWMM_SWMM5_QUALITY defined to use it. Without
// the patch this engine reports no quality support and a run with the
// water quality on does not start.
// -------------------------//

#ifdef CAFSWMM_SWMM5_QUALITY

// Declared by the patch of the sewer model.
extern "C" {
int    swmm_getPollutCount(void);
int    swmm_getPollutIndex(const char* id);
int    swmm_getPollutUnits(int p);          // 0 = MG/L, 1 = UG/L, 2 = COUNT/L
int    swmm_getPollutId(int p, char* buf, int len);
double swmm_getNodeQual(int node, int p);
int    swmm_addNodeQualLoad(int node, int p, double load);
}

bool Swmm5Engine::supportsQuality() const
{
    return true;
}

int Swmm5Engine::pollutantCount()
{
    return swmm_getPollutCount();
}

int Swmm5Engine::pollutantIndex(const char* id)
{
    return swmm_getPollutIndex(id);
}

const char* Swmm5Engine::pollutantId(int pollut)
{
    // Cached because the interface returns a borrowed pointer and the
    // toolkit fills a caller-owned buffer.
    if (pollut < 0) return "";

    if (static_cast<std::size_t>(pollut) >= pollutIds_.size())
        pollutIds_.resize(static_cast<std::size_t>(pollut) + 1);

    if (pollutIds_[pollut].empty())
    {
        char buf[128] = {0};
        if (swmm_getPollutId(pollut, buf, static_cast<int>(sizeof(buf))) == 0)
            pollutIds_[pollut] = buf;
    }
    return pollutIds_[pollut].c_str();
}

double Swmm5Engine::qualityUnitFactor(int pollut)
{
    switch (swmm_getPollutUnits(pollut))
    {
        case 0:  return 1.0e-3;   // MG/L    -> kg m-3
        case 1:  return 1.0e-6;   // UG/L    -> kg m-3
        default: return 0.0;      // COUNT/L -> no mass equivalent
    }
}

double Swmm5Engine::nodeQuality(int node, int pollut)
{
    return swmm_getNodeQual(node, pollut);
}

void Swmm5Engine::addNodeQualityLoad(int node, int pollut, double kgPerSecond)
{
    // The patch takes the load in (concentration units) x (project flow
    // units), matching how an [INFLOWS] CONCEN entry is assembled, and
    // divides by UCF(FLOW) internally. For MG/L and CMS that is grams per
    // second, so kg/s divided by the unit factor lands in the right place:
    //     kg/s / 1e-3 = g/s,   kg/s / 1e-6 = mg/s.
    const double f = qualityUnitFactor(pollut);
    if (f <= 0.0) return;                       // COUNT/L: nothing to carry
    swmm_addNodeQualLoad(node, pollut, kgPerSecond / f);
}

void Swmm5Engine::setNodeQuality(int node, int pollut, double conc)
{
    // Deliberately unsupported even with the patch. Overwriting a node's
    // concentration after qualrout_execute() has run discards the mixing
    // SWMM just did and breaks its quality mass balance. addNodeQualityLoad
    // is the correct entry point; this one exists only for engines that
    // offer no load hook.
    (void)node; (void)pollut; (void)conc;
    throw std::runtime_error(
        "Swmm5Engine::setNodeQuality: not supported; use addNodeQualityLoad, "
        "which contributes at SWMM's own inflow assembly point.");
}

#else   // ---------------- stock SWMM 5: no quality API at all --------------

namespace {

[[noreturn]] void swmm5NoQuality(const char* what)
{
    throw std::runtime_error(
        std::string("Swmm5Engine::") + what +
        ": EPA SWMM 5.2 exposes no water-quality API. Either rebuild SWMM "
        "with swmm5_quality_patch.md applied and -DCAFSWMM_SWMM5_QUALITY, "
        "or build with OpenSWMM 6 and set 'SWMM Version, SWMM6'. "
        "Otherwise set 'Include WQ, FALSE'.");
}

} // namespace

bool Swmm5Engine::supportsQuality() const       { return false; }
int  Swmm5Engine::pollutantCount()              { return 0; }
int  Swmm5Engine::pollutantIndex(const char*)   { return -1; }

const char* Swmm5Engine::pollutantId(int)       { swmm5NoQuality("pollutantId"); }
double Swmm5Engine::qualityUnitFactor(int)      { swmm5NoQuality("qualityUnitFactor"); }
double Swmm5Engine::nodeQuality(int, int)       { swmm5NoQuality("nodeQuality"); }

void Swmm5Engine::addNodeQualityLoad(int, int, double)
{
    swmm5NoQuality("addNodeQualityLoad");
}

void Swmm5Engine::setNodeQuality(int, int, double)
{
    swmm5NoQuality("setNodeQuality");
}

#endif  // CAFSWMM_SWMM5_QUALITY
