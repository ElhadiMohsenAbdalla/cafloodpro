# cafloodpro

A 2D surface flood model built on the CAAPI cellular automata framework,
with an optional coupling to a 1D sewer model.

The surface model is CAFlood. It solves the flow over a raster terrain
with a weighted cellular automaton and an adaptive time step. The
coupling is CAF-SWMM. It exchanges water, and optionally pollutant,
between the surface and a sewer model at the position of each manhole.

The coupling is off by default. Without it the program is the surface
model on its own and behaves as it did before the coupling was added.


## Building

The project is an application of the CAAPI framework and is configured
from the top level of that framework rather than from this directory.
CMake picks the implementation, which decides whether the CA functions
are compiled for the CPU with OpenMP or for a device with OpenCL.

The application is built as C++14, which is raised for this target
alone in its CMakeLists.txt. The framework sets C++11 for everything
else and nothing outside the application is affected.

Two options belong to this application.

    ENABLE_SWMM6        build the OpenSWMM 6 engine as well as SWMM 5.
                        Off by default, since the OpenSWMM 6 library is
                        only distributed for Windows.

    CAFSWMM_KERNEL_EXCHANGE
                        apply the exchange through a CA function
                        instead of writing the buffer directly. Needed
                        by the OpenCL implementation, see Devices.

    CAAPI_GDAL_OPTION   read and write raster formats through GDAL.

The SWMM 5 library is in extern and is linked on both Windows and
Linux. On Windows swmm5.dll and the Microsoft OpenMP runtime it was
built against are copied next to the executable after the build. On
Linux libswmm5.so is linked by its path, so the build tree finds it
without any further setting.

OpenSWMM 6 is distributed for Windows only. Asking for it elsewhere is
refused with a warning and the build goes on with SWMM 5.


## Running

The program takes a setup file in CSV form, one parameter per row. The
rows that the coupling adds are listed by the program itself, with a
short description of each, and they are all optional. A setup file with
none of them runs the surface model alone.

The coupling is switched on with

    Include SWMM     , true
    SWMM Version     , SWMM5
    SWMM inp file    , network.inp
    Coupling Period  , 1.0

The nodes are placed on the grid from the [COORDINATES] section of the
input file of the sewer model, so the two models have to share a
coordinate system. A node that falls outside the terrain is reported
and dropped.


## Source layout

    src/common      command line, setup file and simulation store
    src/caflood     surface model and its input and output managers
    src/cafswmm     coupling with a sewer model
    ca              CA functions of both models
    config          device configuration files
    extern          SWMM 5 and OpenSWMM 6 libraries

The CA functions are kept in one directory because the build resolves
them by name.


## How the coupling is put together

ISwmmEngine declares everything the surface model needs from a sewer
model and nothing more: the life cycle of a simulation, the properties
and the state of a node, and the pollutant. Two engines implement it.
Swmm5Engine drives EPA SWMM 5 through its toolkit and Swmm6Engine
drives OpenSWMM 6. A third sewer model can be added without touching
anything else.

FootprintBuilder reads the position of each node and finds the cell of
the surface grid that it sits on, together with the geometry of the
inlet and of the manhole.

SewerManager computes the exchange. The direction follows the sign of

    dH = (water level on the surface) - (head in the sewer node)

so the water drains into the sewer where the surface is higher and is
returned where the node is higher. It is one law and it is continuous
through dH = 0. The discharge is the smaller of a weir law and an
orifice law, and several limiters keep it stable: the exchange cannot
take more water than the cell holds, cannot return more than the node
holds or more than the network has been given, and cannot move more in
one step than the volume that would level the two heads.

CouplingController keeps the two models on the same clock. The surface
model runs with its own adaptive time step and the sewer model is
advanced once per coupling period. The volume exchanged at every
surface step is accumulated per node and imposed on the sewer model as
a lateral inflow when the window closes, so the two models only have to
meet once per window.

Everything the coupling moves is counted. At the end of a run it writes
the volume drained, the volume returned, what was given to the sewer
model, what is still owed, and the error of the closure between them.


## Water quality

The surface model carries a pollutant through buildup and wash-off,
advection and dispersion, and first order decay, in BuildupWashoff.ca,
pollutionTransport.ca and pollutantMassBalance.ca.

The exchange of mass between the two models is written and the account
of it is kept, but it is not connected yet. EPA SWMM 5 exposes no water
quality in its toolkit, so the engine needs a small patch to the sewer
model, and it is compiled only when CAFSWMM_SWMM5_QUALITY is defined.
Without it the engine reports no quality support.


## Devices

config/config_NVIDIA_GPU.csv and config/config_INTEL_CPU.csv give the
work group size of the CA functions that run every step. A function
that is not listed takes the default.

The exchange writes the water depth of the cell of a node, and it can
do that in two ways.

By default it writes through the pointer of the buffer. That is the
fastest way when the memory of the buffer is the memory of the host,
which is the case for the simple and the OpenMP implementations, and
it is what the coupling has always done.

With CAFSWMM_KERNEL_EXCHANGE on it goes through the applyExchange CA
function and reads the cells it needs through the point list of the
buffer. That is slower on the host, because it is a call of a CA
function over a single cell for each node, but it is the only way when
the buffers live in the memory of a device. The OpenCL implementation
has no conversion of a buffer to a pointer at all, so the option has to
be on to build against it.

    cmake -DCAFSWMM_KERNEL_EXCHANGE=ON ...

The two paths were compared on a small coupled case of two manholes.
They drain the same volume to within 0.03 %, which is the rounding of
the single precision buffer, and the exchange costs 0.22 us per call
through the pointer against 3.38 us through the CA function. The count
of the surface steps differs by a few per cent, since the time step is
adaptive and a difference of one ulp moves which cell binds it.

ATTENTION, the pollutant is not exchanged under that option. The mass
buffers of the surface are still read through their pointer, and
initQuality() refuses and says so.

The OpenCL implementation of the framework has an option for the
events of the command queue, and it is on by default. The code behind
it does not compile against the current headers, in this application
or in any other, so the build needs

    cmake -DCAAPI_OCL_EVENTS=disable ...

## Licence

GPL v3. See LICENSE.
