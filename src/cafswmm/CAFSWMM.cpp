/*
    
Copyright (c) 2024 Centre for Water Systems,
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



//! \file CAFSWMM.cpp
//! contact: a.s.chen [at] exeter.ac.uk
//! \date 2026-11

Thin orchestrator of CAF-SWMM: CAFlood + SWMM coupling
*/

#include "CAFSWMM.hpp"
#include "CAFlood.hpp"
#include "SewerManager.hpp"
#include "FootprintBuilder.hpp"
#include "CouplingController.hpp"
#include "ISwmmEngine.hpp"
#include "Swmm5Engine.hpp"

#ifdef CAFLOODPRO_WITH_SWMM6
#include "Swmm6Engine.hpp"
#endif

#include <iostream>
#include <memory>
#include <stdexcept>


namespace {

//! Build the sewer engine named by the setup file.
std::unique_ptr<ISwmmEngine> makeSwmmEngine(const Setup& setup)
{
    switch (setup.swmm_version)
    {
    case SwmmVersion::SWMM6:
#ifdef CAFLOODPRO_WITH_SWMM6
        std::cout << "Sewer engine: OpenSWMM 6" << std::endl;
        return std::make_unique<Swmm6Engine>();
#else
        throw std::runtime_error(
            "Setup requests 'SWMM Version, SWMM6' but cafloodpro was built "
            "without OpenSWMM 6 support. Rebuild with "
            "-DCAFLOODPRO_WITH_SWMM6=ON, or use 'SWMM Version, SWMM5'.");
#endif

    case SwmmVersion::SWMM5:
    default:
        std::cout << "Sewer engine: EPA SWMM 5" << std::endl;
        return std::make_unique<Swmm5Engine>();
    }
}

//! Apply the per-node overrides from 'Node Coupling CSV' on top of the
//! global defaults. Nodes absent from the table keep the defaults.
void applyNodeCoupling(const Setup& setup,
                       std::vector<NodeFootprint>& footprints)
{
    for (NodeFootprint& fp : footprints)
    {
        fp.cd           = setup.cd_default;
        fp.co           = setup.co_default;
        fp.cd_up        = setup.cd_up_default;
        fp.co_up        = setup.co_up_default;
        fp.inlet_area   = setup.inlet_area_default;
        fp.outlet_area  = setup.outlet_area_default;
        fp.manhole_area = setup.manhole_area_default;
        fp.crest_length = setup.crest_length_default;
    }

    if (setup.node_coupling.empty()) return;

    std::size_t nApplied = 0, nUnmatched = 0;

    for (const NodeCouplingOverride& ov : setup.node_coupling)
    {
        bool matched = false;

        for (NodeFootprint& fp : footprints)
        {
            if (fp.node_id != ov.node_id) continue;
            matched = true;

            if (ov.cd           >= 0.0) fp.cd            = ov.cd;
            if (ov.co           >= 0.0) fp.co            = ov.co;
            if (ov.cd_up        >= 0.0) fp.cd_up         = ov.cd_up;
            if (ov.co_up        >= 0.0) fp.co_up         = ov.co_up;
            if (ov.manhole_area >= 0.0) fp.manhole_area  = ov.manhole_area;
            if (ov.crest_length >= 0.0) fp.crest_length  = ov.crest_length;
            if (ov.flap_gate    >= 0)   fp.has_flap_gate = (ov.flap_gate != 0);

            // <=0 is meaningful for the areas ("no orifice limit"), so the
            // "unset" sentinel for those is a large negative number.
            if (ov.inlet_area  > -9998.0) fp.inlet_area  = ov.inlet_area;
            if (ov.outlet_area > -9998.0) fp.outlet_area = ov.outlet_area;

            ++nApplied;
        }

        if (!matched)
        {
            std::cerr << "[Setup] WARNING: Node Coupling CSV names '"
                      << ov.node_id
                      << "', which is not a coupled node in the SWMM model.\n";
            ++nUnmatched;
        }
    }

    std::cout << "Node coupling overrides applied to " << nApplied << " node(s)";
    if (nUnmatched) std::cout << " (" << nUnmatched << " unmatched)";
    std::cout << std::endl;
}

} // namespace

int CAFSWMM(
    const ArgsData& ad,
    Setup& setup,
    CA::AsciiGrid<CA::Real>& eg,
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
    bool preProcessing)
{
    // ------------------------------------------------------------
    // 1. CAFlood model
    // ------------------------------------------------------------
    CafloodBMI model;

    model.initialize(
        ad, setup, eg,
        sts, res, wles, ies,
        tps, rgs,
        timeGrid, thresholdDepth,
        currentTime, resultcode,
        abortIt, _std, preProcessing
    );

    // ------------------------------------------------------------
    // 2. The sewer model, set up as the solver has always done it.
    // ------------------------------------------------------------
    auto engine = makeSwmmEngine(setup);

    // Capability check before the engine is handed over. supportsQuality()
    // is a property of the engine, not of the open model, so this can be
    // asked before open().
    if (setup.include_swmm && setup.include_wq && !engine->supportsQuality())
    {
        throw std::runtime_error(
            "Setup has 'Include WQ, TRUE' but the selected sewer engine has "
            "no water-quality interface. Use 'SWMM Version, SWMM6', or set "
            "'Include WQ, FALSE'.");
    }

    SewerManager sewer(std::move(engine));
    std::vector<NodeFootprint> footprints;

    // Set inside the include_swmm block below; unused when coupling is off.
    double couplingPeriod = 1.0;   // seconds

    if (setup.include_swmm)
    {
        std::string swmm_file = ad.working_dir + ad.sdir + setup.swmm_inp_file;

        // Single-cell exchange: the radius argument is retained only for
        // interface compatibility and no longer inflates the footprint box.
        footprints = buildFootprintsFromSwmm(
            swmm_file,
            model.getGrid(),
            0.0
        );

        // ------------------------------------------------------------
        // Coupling configuration, from the setup file.
        //
        // Scalars are bound in SetupSchema.hpp; per-node overrides come
        // from the optional 'Node Coupling CSV' table. Everything has a
        // default, so the setup file lists only what differs.
        //
        // With Exchange Law = SIGNED every coupled junction in
        // the .inp needs a large SURCHARGE DEPTH, otherwise SWMM caps the
        // node head at the rim and the return branch can never trigger.
        // ------------------------------------------------------------
        applyNodeCoupling(setup, footprints);

        std::cout << "Number of footprints = " << footprints.size() << std::endl;
        for (const NodeFootprint& fp : footprints)
            {
                const CA::Box& e = fp.domain.extent();
                std::cout
                    << "Footprint " << fp.node_id
                    << " extent: x=" << e.x()              
                    << " y=" << e.y()
                    << " w=" << e.w()
                    << " h=" << e.h()
                    << " | domain size = " << fp.domain.size()
                    << " | extent = " << fp.domain.extent().w()
                    << " x " << fp.domain.extent().h()
                    << std::endl;
            }

        sewer.init(
            swmm_file,
            footprints,
            model.getGrid()
        );

        sewer.setLegacyReturnMode(
            setup.exchange_law == ExchangeLaw::LEGACY_OVERFLOW);
        sewer.setMaxDrainFraction(setup.max_drain_frac);
        sewer.setMaxSurchargeFraction(setup.max_surcharge_frac);
        sewer.setExchangeDeadband(setup.exchange_deadband);
        sewer.setMaxReleaseDepthStep(setup.max_release_depth_step);
        sewer.setHeadEqFactor(setup.head_eq_factor);
        sewer.setBlockDrainWhileFlooding(setup.block_drain_flooding);
        sewer.setInterpolateNodeHead(setup.interpolate_node_head);
        sewer.setExchangeSubstepping(setup.exchange_substepping);
        sewer.setMaxExchangeSubsteps(
            static_cast<int>(setup.max_exchange_substeps));
        sewer.setMaxExchangeDepthStep(setup.max_exchange_depth_step);

        if (setup.include_wq)
        {
            std::cout << "Water quality: " << setup.wq_pollutants.size()
                      << " pollutant(s) configured; the mass is not "
                      << "exchanged yet." << std::endl;
        }

        couplingPeriod = setup.swmm_interval;
    }

    // ------------------------------------------------------------
// 3. Coupling controller
// ------------------------------------------------------------
    CouplingController controller(setup, model, sewer, couplingPeriod);

    // ------------------------------------------------------------
    // 4. MAIN LOOP
    // ------------------------------------------------------------
    while (!model.isDone())
    {
        controller.step();
    }

    // ------------------------------------------------------------
    // 4. FINALISE
    // ------------------------------------------------------------
    return model.finalize();
}