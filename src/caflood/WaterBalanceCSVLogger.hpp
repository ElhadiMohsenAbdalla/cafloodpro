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

#ifndef _WATERBALANCECSVLOGGER_HPP_
#define _WATERBALANCECSVLOGGER_HPP_


//! \file WaterBalanceCSVLogger.hpp
//! Contains the class that writes the water balance of the surface
//! model over each interval into a CSV file.
//! \author Elhadi Abdalla, University of Exeter,
//! contact: a.s.chen [at] exeter.ac.uk
//! \date 2026-11


#include<fstream>
#include<string>


//! Write one row per interval with the volume on the surface at the
//! two ends of the interval, the volume exchanged with the sewer and
//! the difference between the change that is observed and the change
//! that the exchange accounts for.
class WaterBalanceCSVLogger
{
public:
    //! The file is named after the base name of the run, the same one
    //! used by the time plots.
    explicit WaterBalanceCSVLogger(const std::string& base);

    void log(
        double time,
        double V_surface_start,
        double V_surface_end,
        double V_drain,
        double V_surcharge,
        double dV_obs,
        double dV_exp,
        double residual
    );

    void close();

private:
    std::string   _filename;
    std::ofstream _file;
};

#endif  // _WATERBALANCECSVLOGGER_HPP_
