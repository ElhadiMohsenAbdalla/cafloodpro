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

//! \file SwmmInpReader.cpp
//! contact: a.s.chen [at] exeter.ac.uk
//! \date 2026-11


#include"SwmmInpReader.hpp"
#include<algorithm>
#include<cctype>
#include<fstream>
#include<sstream>

namespace {

// Remove the comment that starts with a semicolon and the spaces at
// both ends, tabs and the carriage return of a file written on Windows
// included.
std::string cleanLine(std::string s)
{
    const auto semi = s.find(';');
    if (semi != std::string::npos) s.erase(semi);

    const auto notSpace = [](unsigned char c) { return !std::isspace(c); };

    s.erase(s.begin(),
            std::find_if(s.begin(), s.end(), notSpace));
    s.erase(std::find_if(s.rbegin(), s.rend(), notSpace).base(),
            s.end());

    return s;
}

std::string upper(std::string s)
{
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return std::toupper(c); });
    return s;
}

} // namespace


// Read the name and the position of every node of the sewer model.
std::vector<SwmmNodeCoord>
readSwmmCoordinates(const std::string& inpFile)
{
    std::ifstream in(inpFile);
    std::vector<SwmmNodeCoord> nodes;

    if (!in) return nodes;

    std::string raw;
    bool inCoords = false;

    while (std::getline(in, raw))
    {
        // The line is cleaned before the name of the section is tested,
        // so that a commented out section does not open it and a file
        // separated by tabs is read correctly.
        const std::string line = cleanLine(raw);

        if (line.empty()) continue;

        if (line.front() == '[')
        {
            inCoords = (upper(line).rfind("[COORDINATES]", 0) == 0);
            continue;
        }

        if (!inCoords) continue;

        std::istringstream iss(line);
        SwmmNodeCoord n;
        if (iss >> n.id >> n.x >> n.y)
            nodes.push_back(n);
    }

    return nodes;
}
