#find_package(ZeroMQ REQUIRED)
#find_library(ZEROMQ_LIB zeromq)
#if(NOT ZEROMQ_LIB)
#  message(FATAL_ERROR "zeromq library not found")
#endif()

# Find pybind11 library (if needed)
if(BUILD_SOLMOD_PYTHON)
    find_package (Python3 COMPONENTS Interpreter Development)
    find_package(pybind11 REQUIRED)
    if(NOT pybind11_FOUND)
        message(WARNING "Could not find pybind11 - the Python module `thermofun` will not be built.")
        set(BUILD_SOLMOD_PYTHON OFF)
    else()
        message(STATUS "Found pybind11 v${pybind11_VERSION}: ${pybind11_INCLUDE_DIRS}")
    endif()
endif()

# Eigen (header-only) is needed by the native solver's linear algebra.
# With Optima, Optima is found first and brings the Eigen it was built with.
if(USE_OPTIMA_SOLVER)
  find_package(Optima REQUIRED)
  # GEMS3K needs the modified Optima: its Trace.hpp header and the jumpahead option.
  include(CheckCXXSourceCompiles)
  set(CMAKE_REQUIRED_LIBRARIES Optima::Optima)
  # The check programs use the configuration of the Optima library (for example Release).
  # With MSVC, a Debug program does not link to a Release library.
  set(GEMS3K_SAVED_TRY_COMPILE_CONFIGURATION "${CMAKE_TRY_COMPILE_CONFIGURATION}")
  if(NOT CMAKE_TRY_COMPILE_CONFIGURATION)
    get_target_property(GEMS3K_OPTIMA_CONFIGS Optima::Optima IMPORTED_CONFIGURATIONS)
    if(GEMS3K_OPTIMA_CONFIGS)
      list(GET GEMS3K_OPTIMA_CONFIGS 0 CMAKE_TRY_COMPILE_CONFIGURATION)
    endif()
  endif()
  unset(GEMS3K_OPTIMA_IS_MODIFIED CACHE)   # checked again on every configure: Optima_DIR can change
  check_cxx_source_compiles("
    #include <Optima/Optima.hpp>
    #include <Optima/Trace.hpp>
    int main() { Optima::Options o; return o.jumpahead ? 1 : 0; }" GEMS3K_OPTIMA_IS_MODIFIED)
  # GEMS3K also needs the low-rank Newton solve (pa_OptimaLowRankSolve).
  unset(GEMS3K_OPTIMA_HAS_LOWRANK CACHE)
  check_cxx_source_compiles("
    #include <Optima/LinearSolverOptions.hpp>
    int main() {
      Optima::LowRankHessian& lr = Optima::lowRankHessian();
      Optima::LinearSolverMethod m = Optima::LinearSolverMethod::RangespaceLowRank;
      return lr.active && m == Optima::LinearSolverMethod::RangespaceLowRank ? 1 : 0; }" GEMS3K_OPTIMA_HAS_LOWRANK)
  unset(CMAKE_REQUIRED_LIBRARIES)
  if(GEMS3K_SAVED_TRY_COMPILE_CONFIGURATION)
    set(CMAKE_TRY_COMPILE_CONFIGURATION "${GEMS3K_SAVED_TRY_COMPILE_CONFIGURATION}")
  else()
    unset(CMAKE_TRY_COMPILE_CONFIGURATION)
  endif()
  if(NOT GEMS3K_OPTIMA_IS_MODIFIED)
    message(FATAL_ERROR "The Optima found in ${Optima_DIR} does not have Optima/Trace.hpp or Options::jumpahead. "
                        "Use the modified Optima of gemshub: https://github.com/gemshub/optima, branch optima_develop, commit e41cab6 or later.")
  endif()
  if(NOT GEMS3K_OPTIMA_HAS_LOWRANK)
    message(FATAL_ERROR "The Optima found in ${Optima_DIR} does not have the low-rank Newton solve "
                        "(Optima::lowRankHessian, LinearSolverMethod::RangespaceLowRank). "
                        "Use the modified Optima of gemshub: https://github.com/gemshub/optima, branch optima_develop, commit e41cab6 or later.")
  endif()
endif()
find_package(Eigen3 REQUIRED NO_MODULE)
if(Eigen3_VERSION VERSION_LESS 5)
  message(FATAL_ERROR "Eigen 5 or newer is required (found ${Eigen3_VERSION}). With USE_OPTIMA_SOLVER, Optima must also be built with Eigen 5.")
endif()
message(STATUS "Found Eigen3 v${Eigen3_VERSION}")

if(USE_THERMOFUN MATCHES ON)
  find_package(ThermoFun REQUIRED)
  if(NOT ThermoFun_FOUND)
    message(FATAL_ERROR "ThermoFun library not found")
  else()
    message(STATUS "Found ThermoFun v${ThermoFun_VERSION}")
    # ThermoFun before 0.7.0 keeps a reference to the pressure in the key of its property cache, so a later
    # pressure changes the old keys. A ThermoFun before 0.7.0 cannot switch that cache off after it is made.
    if(ThermoFun_VERSION VERSION_LESS 0.7.0)
      message(WARNING "ThermoFun ${ThermoFun_VERSION} has a property cache that can return values of an earlier pressure. Use ThermoFun 0.7.0 or newer (see environment.yml).")
    endif()
    # ThermoFun 2.0 changes the default gas properties, some method defaults and the volume unit.
    # thermofun_settings.h sets the GEMS behaviour for 0.x and 2.x. A later major version is not checked yet.
    if(NOT (ThermoFun_VERSION VERSION_LESS 1.0 OR (ThermoFun_VERSION VERSION_GREATER_EQUAL 2.0 AND ThermoFun_VERSION VERSION_LESS 3.0)))
      message(FATAL_ERROR "ThermoFun ${ThermoFun_VERSION} is not supported: this GEMS3K needs ThermoFun 0.7 or later 0.x, or 2.x.")
    endif()
    # ThermoFun 2.0 gives a wrong volume to a species defined by a reaction with a gas, and cannot read log K tables in T and P.
    if(ThermoFun_VERSION VERSION_GREATER_EQUAL 2.0 AND ThermoFun_VERSION VERSION_LESS 2.1)
      message(WARNING "ThermoFun ${ThermoFun_VERSION}: use ThermoFun 2.1.0 or a later 2.x. ThermoFun 2.0 gives wrong volumes to species defined by a reaction with a gas, and cannot read log K tables in T and P.")
    endif()
  endif()

  find_package(ChemicalFun REQUIRED)
  if(NOT ChemicalFun_FOUND)
    message(FATAL_ERROR "ChemicalFun library not found")
  else()
    message(STATUS "Found ChemicalFun v${ChemicalFun_VERSION}")
  endif()

# Find the autodiff library (header-only); fetch it if it is not installed (not needed with -DTFUN_USE_AUTODIFF=OFF)
#if(NOT TFUN_USE_AUTODIFF)
#    message(STATUS "Building without autodiff: the models use plain numbers, all derivatives are 0")
#else()
find_package(autodiff 1.1.1 CONFIG QUIET)
if(autodiff_FOUND)
    message(STATUS "Found autodiff: ${autodiff_DIR} (found version \"${autodiff_VERSION}\")")
else()
    message(STATUS "autodiff not found - fetching it from GitHub")
    include(FetchContent)
    set(AUTODIFF_BUILD_TESTS    OFF CACHE BOOL "" FORCE)
    set(AUTODIFF_BUILD_PYTHON   OFF CACHE BOOL "" FORCE)
    set(AUTODIFF_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
    set(AUTODIFF_BUILD_DOCS     OFF CACHE BOOL "" FORCE)
    FetchContent_Declare(autodiff
        GIT_REPOSITORY https://github.com/autodiff/autodiff.git
        # v1.1.2 plus the commit that makes Eigen optional (ThermoFun does not need it)
        GIT_TAG        b0a4feff5b2a61262e94305452ac53369fe35e75)
    FetchContent_MakeAvailable(autodiff)
endif()
#endif() # TFUN_USE_AUTODIFF
# autodiff defines AUTODIFF_EIGEN_FOUND when it finds Eigen. GEMS3K does not use the Eigen part of autodiff,
# and autodiff 1.1.2 does not compile with it and Eigen 5.
remove_definitions(-DAUTODIFF_EIGEN_FOUND)

  if(USE_SPDLOG_PRECOMPILED)
    if(NOT TARGET spdlog::spdlog)
       find_package(spdlog CONFIG REQUIRED)
       if(NOT spdlog_FOUND)
           message(FATAL_ERROR "spdlog library not found")
       else()
           message(STATUS "Found spdlog v${spdlog_VERSION}")
       endif()
   endif()
 endif()
endif()

