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

#ifndef _ISWMMENGINE_HPP_
#define _ISWMMENGINE_HPP_


//! \file ISwmmEngine.hpp
//! Contains the interface that the sewer model has to implement to be
//! used by the coupling. Everything that the surface model needs from
//! the sewer is declared here, so a different engine can be plugged in
//! without touching SewerManager.
//! \author Elhadi Abdalla, University of Exeter,
//! contact: a.s.chen [at] exeter.ac.uk
//! \date 2026-11


#include<string>

//! Interface to a sewer model engine. The implementations are
//! Swmm5Engine (EPA SWMM 5) and Swmm6Engine (OpenSWMM 6).
//!
//! The units are the ones of the project file: elevations and heads in
//! metres above datum, flows in cubic metres per second, times in
//! days for the step counter. The only exception is the water quality
//! part, where the coupling works in kilograms and the engine converts.
class ISwmmEngine
{
public:

  virtual ~ISwmmEngine() = default;

  // -------------------------//
  // Simulation life cycle    //
  // -------------------------//

  //! Open the project and read the input file.
  virtual int open(const std::string& inp, const std::string& rpt,
		   const std::string& out) = 0;

  //! Start the simulation. saveFlag is non zero to write the results file.
  virtual int start(int saveFlag) = 0;

  //! Advance the sewer model by one routing step. The elapsed time
  //! since the start of the simulation is returned in days, and it is
  //! zero when the simulation has finished.
  virtual int step(double* elapsedDays) = 0;

  //! Close the simulation. Has to be called before report().
  virtual void end() = 0;

  //! Write the report file.
  virtual void report() = 0;

  //! Close the project and release the memory.
  virtual void close() = 0;

  // -------------------------//
  // Nodes                    //
  // -------------------------//

  //! Index of the node with the given name, or a negative value if
  //! the name is not in the project.
  virtual int nodeIndex(const char* id) = 0;

  //! Type of the node, using the enumeration of the engine.
  virtual int nodeType(int idx) = 0;

  //! True if the node is an outfall. An outfall takes no drainage and
  //! returns no surcharge, only its stage is driven from the surface.
  virtual bool isOutfall(int idx) = 0;

  //! Invert elevation of the node in metres above datum.
  virtual double nodeInvertElev(int idx) = 0;

  //! Depth of the node when it is full, in metres.
  virtual double nodeMaxDepth(int idx) = 0;

  //! Hydraulic head at the node in metres above datum.
  virtual double nodeHead(int idx) = 0;

  //! Water depth at the node in metres above its invert.
  virtual double nodeDepth(int idx) = 0;

  //! Rate at which the node is flooding in cubic metres per second.
  virtual double nodeOverflow(int idx) = 0;

  //! Total inflow to the node in cubic metres per second. This
  //! includes the lateral inflow imposed by the coupling, so it
  //! cannot be used to bound that inflow.
  virtual double nodeInflow(int idx) = 0;

  //! Volume stored at the node in cubic metres. A junction reports
  //! zero, only a storage unit reports a real volume.
  virtual double nodeVolume(int idx) = 0;

  //! Impose the water depth at the node.
  virtual void setNodeDepth(int idx, double depth) = 0;

  //! Impose the lateral inflow at the node in cubic metres per
  //! second. A negative rate is a withdrawal.
  virtual void setNodeLateralInflow(int idx, double flow) = 0;

  //! Flow continuity error of the sewer model as a percentage. The
  //! default is for an engine that does not report it.
  virtual double flowContinuityError() { return 0.0; }

  // -------------------------//
  // Water quality            //
  // -------------------------//

  //! True if the engine can exchange pollutant. An engine that
  //! returns false is used for the water only and the quality calls
  //! below are never made.
  virtual bool supportsQuality() const { return false; }

  //! Number of pollutants in the project.
  virtual int pollutantCount() = 0;

  //! Index of the pollutant with the given name, or a negative value
  //! if the name is not in the project.
  virtual int pollutantIndex(const char* id) = 0;

  //! Name of the pollutant. The pointer is owned by the engine.
  virtual const char* pollutantId(int pollut) = 0;

  //! Multiply a concentration of the engine by this value to obtain
  //! kg/m^3. A pollutant counted in organisms per litre has no mass
  //! equivalent and the factor is zero, so the coupling skips it.
  virtual double qualityUnitFactor(int pollut) = 0;

  //! Concentration of the pollutant at the node, in the units of the
  //! project.
  virtual double nodeQuality(int node, int pollut) = 0;

  //! Add a pollutant load to the inflow of the node in kg/s. This is
  //! a rate and not a mass, with the same meaning as the lateral
  //! inflow, so it has to be imposed again before every routing step.
  virtual void addNodeQualityLoad(int node, int pollut, double kgPerSecond) = 0;

  //! Impose the concentration of the pollutant at the node. Kept for
  //! the engines that cannot accumulate a load.
  virtual void setNodeQuality(int node, int pollut, double conc) = 0;
};

#endif  // _ISWMMENGINE_HPP_
