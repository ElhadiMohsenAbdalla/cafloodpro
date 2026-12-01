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

//! \file Swmm6Engine.cpp
//! \author Elhadi Abdalla, University of Exeter,
//! contact: a.s.chen [at] exeter.ac.uk
//! \date 2026-11

#include "Swmm6Engine.hpp"

#include <stdexcept>

Swmm6Engine::Swmm6Engine()
{
    engine_ = swmm_engine_create();

    if (!engine_)
    {
        throw std::runtime_error(
            "Failed to create OpenSWMM6 engine");
    }
}

Swmm6Engine::~Swmm6Engine()
{
    if (engine_)
    {
        swmm_engine_destroy(engine_);
        engine_ = nullptr;
    }
}

int Swmm6Engine::open(
    const std::string& inp,
    const std::string& rpt,
    const std::string& out)
{
    int err =
        swmm_engine_open(
            engine_,
            inp.c_str(),
            rpt.c_str(),
            out.c_str(),
            nullptr);

    if (err != SWMM_OK)
        return err;

    return swmm_engine_initialize(engine_);
}

int Swmm6Engine::start(
    int saveFlag)
{
    return swmm_engine_start(
        engine_,
        saveFlag);
}

int Swmm6Engine::step(
    double* elapsedDays)
{
    return swmm_engine_step(
        engine_,
        elapsedDays);
}

void Swmm6Engine::end()
{
    swmm_engine_end(engine_);
}

void Swmm6Engine::report()
{
    swmm_engine_report(engine_);
}

void Swmm6Engine::close()
{
    swmm_engine_close(engine_);
}

int Swmm6Engine::nodeIndex(
    const char* id)
{
    return swmm_node_index(
        engine_,
        id);
}

int Swmm6Engine::nodeType(
    int idx)
{
    int type = 0;

    swmm_node_get_type(
        engine_,
        idx,
        &type);

    return type;
}

bool Swmm6Engine::isOutfall(
    int idx)
{
    // TODO: confirm the OpenSWMM 6 node-type enum value for OUTFALL and
    // replace the literal below (or use a named constant from the header).
    return nodeType(idx) == 1;
}

double Swmm6Engine::nodeInvertElev(
    int idx)
{
    double elev = 0.0;

    swmm_node_get_invert_elev(
        engine_,
        idx,
        &elev);

    return elev;
}

double Swmm6Engine::nodeMaxDepth(
    int idx)
{
    double depth = 0.0;

    swmm_node_get_max_depth(
        engine_,
        idx,
        &depth);

    return depth;
}

double Swmm6Engine::nodeHead(
    int idx)
{
    double head = 0.0;

    swmm_node_get_head(
        engine_,
        idx,
        &head);

    return head;
}

double Swmm6Engine::nodeDepth(
    int idx)
{
    double depth = 0.0;

    swmm_node_get_depth(
        engine_,
        idx,
        &depth);

    return depth;
}

double Swmm6Engine::nodeOverflow(
    int idx)
{
    double overflow = 0.0;

    swmm_node_get_overflow(
        engine_,
        idx,
        &overflow);

    return overflow;
}

double Swmm6Engine::nodeInflow(int idx)
{
    double q = 0.0;
    swmm_node_get_inflow(engine_, idx, &q);   // TODO: confirm the name
    return q;
}

double Swmm6Engine::nodeVolume(int idx)
{
    double v = 0.0;
    swmm_node_get_volume(engine_, idx, &v);   // TODO: confirm the name
    return v;
}

void Swmm6Engine::setNodeDepth(
    int idx,
    double depth)
{
    swmm_node_set_depth(
        engine_,
        idx,
        depth);
}

void Swmm6Engine::setNodeLateralInflow(
    int idx,
    double flow)
{
    swmm_node_set_lateral_inflow(
        engine_,
        idx,
        flow);
}

// ---------------------------------------------------------------------------
// Water quality
//
// TODO (verify against the installed OpenSWMM 6 headers): the names below
// follow the swmm_node_* / swmm_pollutant_* convention used above, but the
// quality calls have not been compiled against the real headers yet. If a
// name does not resolve, the mapping that matters is:
//
//   addNodeQualityMass -> whatever writes nodes.qual_mass_in[node][pollut],
//                         the point where SWMM assembles a node's pollutant
//                         inflow before its own mixing runs. This is the
//                         one to get right; setNodeQuality is the fallback.
// ---------------------------------------------------------------------------

bool Swmm6Engine::supportsQuality() const
{
    return true;
}

int Swmm6Engine::pollutantCount()
{
    int n = 0;

    swmm_pollutant_count(
        engine_,
        &n);

    return n;
}

int Swmm6Engine::pollutantIndex(
    const char* id)
{
    return swmm_pollutant_index(
        engine_,
        id);
}

const char* Swmm6Engine::pollutantId(
    int pollut)
{
    const char* id = nullptr;

    swmm_pollutant_get_id(
        engine_,
        pollut,
        &id);

    return id;
}

double Swmm6Engine::qualityUnitFactor(
    int pollut)
{
    // TODO: confirm the OpenSWMM 6 accessor for a pollutant's concentration
    // units and its enum. The mapping that matters is MG/L -> 1e-3 and
    // UG/L -> 1e-6 (kg m-3 per engine unit); COUNT/L has no mass equivalent
    // and must return 0 so the coupling skips that species rather than
    // inventing a conversion.
    //
    // Until that is confirmed, assume MG/L, which is the SWMM default and
    // what [POLLUTANTS] uses unless told otherwise. Getting this wrong is a
    // silent factor of 1000 in every exchanged mass, so verify it before
    // reporting any quality result.
    (void)pollut;
    return 1.0e-3;
}

double Swmm6Engine::nodeQuality(
    int node,
    int pollut)
{
    double c = 0.0;

    swmm_node_get_quality(
        engine_,
        node,
        pollut,
        &c);

    return c;
}

void Swmm6Engine::addNodeQualityLoad(
    int node,
    int pollut,
    double kgPerSecond)
{
    // A LOAD RATE, re-imposed before every routing step, exactly as
    // setNodeLateralInflow() is. If the OpenSWMM 6 call below integrates a
    // one-off mass instead of accumulating a rate, this is wrong by a factor
    // of the routing step and must be changed -- confirm against the headers
    // before trusting any quality output.
    const double f = qualityUnitFactor(pollut);
    if (f <= 0.0) return;

    swmm_node_add_quality_mass(
        engine_,
        node,
        pollut,
        kgPerSecond / f);
}

void Swmm6Engine::setNodeQuality(
    int node,
    int pollut,
    double conc)
{
    swmm_node_set_quality(
        engine_,
        node,
        pollut,
        conc);
}
