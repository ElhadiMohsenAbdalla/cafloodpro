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

//! \file FootprintBuilder.cpp
//! contact: a.s.chen [at] exeter.ac.uk
//! \date 2026-11


#include"FootprintBuilder.hpp"
#include"SwmmInpReader.hpp"
#include<cmath>
#include<iostream>
#include<stdexcept>


// Build one footprint for each node of the sewer model.
std::vector<NodeFootprint>
buildFootprintsFromSwmm(
    const std::string& swmmInpFile,
    CA::Grid& grid,
    double radius
)
{
    std::vector<NodeFootprint> fps;
    auto nodes = readSwmmCoordinates(swmmInpFile);

    if (nodes.empty())
        throw std::runtime_error(
            "No [COORDINATES] entries read from " + swmmInpFile);

    const double dx = grid.length();

    // Origin of the DEM, that is the origin of the grid without the
    // one cell border.
    const double dem_x0 = grid.xCoo() + dx;
    const double dem_y0 = grid.yCoo() + dx;

    const int ncols = static_cast<int>(grid.xNum()) - 2;
    const int nrows = static_cast<int>(grid.yNum()) - 2;

    std::size_t nRejected = 0;

    for (const auto& n : nodes)
    {
        // From the world coordinates of the node to the indices of the
        // DEM. ATTENTION, this takes the y coordinate of the grid as the
        // southern edge, so the row 0 of the DEM is the northern one.
        const int ix_dem = static_cast<int>(std::floor((n.x - dem_x0) / dx));
        const int iy_dem = nrows - 1
                         - static_cast<int>(std::floor((n.y - dem_y0) / dx));

        // A node outside the DEM is dropped here. Keeping it would give
        // an index out of range that the exchange would then use to
        // write into the buffers of the surface model.
        if (ix_dem < 0 || ix_dem >= ncols ||
            iy_dem < 0 || iy_dem >= nrows)
        {
            std::cerr
                << "[FootprintBuilder] WARNING: node '" << n.id
                << "' at (" << n.x << ", " << n.y
                << ") falls outside the DEM interior ("
                << ncols << " x " << nrows
                << " cells) -- skipped.\n";
            ++nRejected;
            continue;
        }

        NodeFootprint fp;
        fp.node_id = n.id;

        // From the indices of the DEM to the indices of the CA grid,
        // which has the one cell border.
        fp.ix = ix_dem + 1;
        fp.iy = iy_dem + 1;

        // One box of a single cell, placed on the cell of the node.
        fp.domain.add(CA::Box(fp.ix, fp.iy, 1, 1));

        fps.push_back(std::move(fp));
    }

    if (radius > 0.0)
    {
        std::cerr
            << "[FootprintBuilder] NOTE: swmm_footprint_radius = " << radius
            << " m is ignored; exchange is single-cell. Set it to 0 to "
               "silence this message.\n";
    }

    if (nRejected > 0)
    {
        std::cerr
            << "[FootprintBuilder] " << nRejected << " of " << nodes.size()
            << " nodes were outside the DEM. If this is unexpected, check "
               "the SWMM coordinate system against the DEM georeference.\n";
    }

    if (fps.empty())
        throw std::runtime_error(
            "No SWMM nodes fall inside the DEM -- check coordinate systems.");

    return fps;
}
