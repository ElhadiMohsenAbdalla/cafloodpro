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

#ifndef _SWMMINPREADER_HPP_
#define _SWMMINPREADER_HPP_


//! \file SwmmInpReader.hpp
//! Contains the function that reads the position of the nodes from the
//! input file of the sewer model. The engines expose the properties of
//! a node but not its coordinates, which are needed to place the node
//! on the surface grid.
//! \author Elhadi Abdalla, University of Exeter,
//! contact: a.s.chen [at] exeter.ac.uk
//! \date 2026-11


#include<string>
#include<vector>


//! Structure with the name and the position of one node.
struct SwmmNodeCoord
{
    std::string id;  //!< Name of the node.
    double x;        //!< Easting in the units of the input file.
    double y;        //!< Northing in the units of the input file.
};

//! Read the [COORDINATES] section of the input file. An empty list is
//! returned when the file cannot be opened or has no such section.
std::vector<SwmmNodeCoord>
readSwmmCoordinates(const std::string& inpFile);

#endif  // _SWMMINPREADER_HPP_
