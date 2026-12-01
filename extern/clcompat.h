/*
   Compatibility shim for the OpenCL C++ bindings that CAAPI bundles in

       impls/square-cell/vn-neighbours/1-levels/opencl/extra/CL/cl.hpp

   That file is from the OpenCL 1.1 era and still spells its typedefs with
   the CL_EXT_SUFFIX__VERSION_1_1 family of macros. The OpenCL 2.x and 3.0
   headers removed them, so the typedef at cl.hpp:2166 fails to parse and
   everything that uses PFN_clCreateSubDevicesEXT after it fails with it.

   Force-include this ahead of everything else and the macros come back as
   empty, which is what they expanded to on the platforms CAAPI was written
   for. <CL/cl.h> is included first so that anything the current headers do
   define is already in place and is not redefined here.

       cmake .. -DCMAKE_CXX_FLAGS="-include /path/to/clcompat.h ..."
*/

#ifndef CAAPI_CL_COMPAT_H
#define CAAPI_CL_COMPAT_H

#include <CL/cl.h>

#ifndef CL_EXT_SUFFIX__VERSION_1_1
#define CL_EXT_SUFFIX__VERSION_1_1
#endif

#ifndef CL_EXT_SUFFIX__VERSION_1_1_DEPRECATED
#define CL_EXT_SUFFIX__VERSION_1_1_DEPRECATED
#endif

#ifndef CL_EXT_PREFIX__VERSION_1_1_DEPRECATED
#define CL_EXT_PREFIX__VERSION_1_1_DEPRECATED
#endif

#ifndef CL_EXT_SUFFIX__VERSION_1_2
#define CL_EXT_SUFFIX__VERSION_1_2
#endif

#ifndef CL_EXT_SUFFIX__VERSION_1_2_DEPRECATED
#define CL_EXT_SUFFIX__VERSION_1_2_DEPRECATED
#endif

#ifndef CL_EXT_PREFIX__VERSION_1_2_DEPRECATED
#define CL_EXT_PREFIX__VERSION_1_2_DEPRECATED
#endif

#endif /* CAAPI_CL_COMPAT_H */
