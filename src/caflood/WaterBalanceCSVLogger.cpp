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

//! \file WaterBalanceCSVLogger.cpp
//! contact: a.s.chen [at] exeter.ac.uk
//! \date 2026-11


#include"WaterBalanceCSVLogger.hpp"
#include<iomanip>


// Open the file and write the header.
WaterBalanceCSVLogger::WaterBalanceCSVLogger(const std::string& base)
{
    _filename = base + "_water_balance.csv";
    _file.open(_filename.c_str());

    _file.setf(std::ios::fixed, std::ios::floatfield);
    _file.precision(6);

    // The balance is written over the interval [t, t+dt]. The residual
    // is the volume that the change on the surface and the exchange
    // with the sewer do not account for.
    _file
        << "Time (s), "
        << "V_surface_start, "
        << "V_surface_end, "
        << "V_drain, "
        << "V_surcharge, "
        << "dV_obs, "
        << "dV_expected, "
        << "residual"
        << std::endl;
}


void WaterBalanceCSVLogger::log(
     double time,
     double V_surface_start,
     double V_surface_end,
     double V_drain,
     double V_surcharge,
     double dV_obs,
     double dV_exp,
     double residual
)
{
    _file
        << time << ", "
        << V_surface_start << ", "
        << V_surface_end << ", "
        << V_drain << ", "
        << V_surcharge << ", "
        << dV_obs << ", "
        << dV_exp << ", "
        << residual
        << std::endl;
}


void WaterBalanceCSVLogger::close()
{
    if (_file.is_open())
        _file.close();
}
