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

#ifndef _FOOTPRINTBUILDER_HPP_
#define _FOOTPRINTBUILDER_HPP_


//! \file FootprintBuilder.hpp
//! Contains the structure(s) and function(s) that describe where a
//! sewer node meets the surface and with which geometry the water is
//! exchanged there.
//! \author Elhadi Abdalla, University of Exeter,
//! contact: a.s.chen [at] exeter.ac.uk
//! \date 2026-11


#include"ca2D.hpp"
#include<memory>
#include<string>
#include<vector>


//! Structure with the position and the coupling geometry of one sewer
//! node. The coefficients and the areas are read from the setup file
//! before SewerManager::init() is called. The rest of the fields are
//! filled in from the sewer model by buildFootprintsFromSwmm() and by
//! SewerManager::init().
struct NodeFootprint
{
    // -------------------------//
    // Identity                 //
    // -------------------------//
    std::string  node_id;         //!< Node name in the sewer model.
    int          swmm_index = -1; //!< Index in the sewer model, resolved at init.

    // -------------------------//
    // Coupling geometry        //
    // -------------------------//
    // The direction of the exchange is given by the sign of
    //     dH = (surface water elevation) - (sewer node head)
    // The coefficients and the areas differ with the direction because
    // the water going down passes a gully grate while the water coming
    // up passes the opening of the manhole cover.

    double  cd            = 0.5;    //!< Weir coefficient, surface to sewer.
    double  co            = 0.6;    //!< Orifice coefficient, surface to sewer.
    //! Open area of the grate in m^2. A value <= 0 removes the orifice
    //! limit and leaves the weir law alone, see the note below.
    double  inlet_area    = 0.0491;

    double  cd_up         = 0.5;    //!< Weir coefficient, sewer to surface.
    double  co_up         = 0.6;    //!< Orifice coefficient, sewer to surface.
    //! Opening of the cover in m^2. A negative value removes the
    //! orifice limit, zero takes the plan area of the manhole.
    double  outlet_area   = 0.0;

    double  manhole_area  = 0.785;  //!< Plan area of the manhole in m^2.
    //! Length of the weir crest in m. A value <= 0 is derived from the
    //! plan area of the manhole at init.
    double  crest_length  = 0.0;
    bool    has_flap_gate = false;  //!< True stops any flow from sewer to surface.

    // -------------------------//
    // Node properties          //
    // -------------------------//
    // Read from the sewer model by SewerManager::init().

    double  invert_elev  = 0.0;   //!< Invert elevation of the node in m.
    double  full_depth   = 0.0;   //!< Depth of the node when full in m.
    double  full_volume  = 0.0;   //!< Volume of the node when full in m^3.
    bool    is_outfall   = false; //!< True if the node is an outfall.
    //! True if the node is a storage unit, so that the sewer model
    //! reports the volume it holds. A junction reports zero whatever
    //! its head, and the volume cannot be used to bound the return.
    bool    has_real_storage = false;

    // -------------------------//
    // Position on the grid     //
    // -------------------------//
    // The exchange happens in a single cell and the indices of that
    // cell are kept here. They include the border of the CA grid.

    int ix = -1;                //!< Column of the exchange cell.
    int iy = -1;                //!< Row of the exchange cell.

    CA::BoxList domain;         //!< One box of 1x1 cell at (ix, iy).

    //! Kept as a null pointer for the code that still refers to it.
    //! A multi cell footprint would need a mask, a single cell does not.
    std::unique_ptr<CA::CellBuffReal> mask;
};

// ATTENTION, a non positive inlet area removes the capacity of the
// grate from the computation and the drainage is then limited by the
// weir law alone. At half a metre of head over a grate of 0.25 m this
// passes about thirty times the flow that the opening can take, which
// loads the network far too much. The option is there to reproduce the
// results of the versions that had no orifice limit and should not be
// used otherwise.

//! Structure with the volume that the sewer model has flooded at one
//! node and that the coupling returns to the surface.
struct ReturnedOverflow
{
    const NodeFootprint* fp   = nullptr;
    double               flow = 0.0;   //!< Rate of the overflow in m^3/s.
};

//! Build one footprint for each node found in the [COORDINATES]
//! section of the sewer input file. The radius is kept in the
//! interface for the multi cell footprints and has no effect while
//! the exchange is computed on a single cell.
std::vector<NodeFootprint>
buildFootprintsFromSwmm(
    const std::string& swmmInpFile,
    CA::Grid& grid,
    double radius = 0.0
);

#endif  // _FOOTPRINTBUILDER_HPP_
