# The C++ core of ilike, built without R: every file of the engine in ../src and
# its C interface (ilike_c.h) as one shared library, which shows the interface
# alone, and programs that test them. The R package does not use this file: it is
# built by R, from ../src/Makevars.in.
#
#   cmake -S core -B <a folder outside the repository>
#   cmake --build <that folder> --parallel 4
#   ctest --test-dir <that folder> --output-on-failure
#
# Libraries wanted (add their prefixes to CMAKE_PREFIX_PATH if they are not
# found): Armadillo, Boost, Eigen and HighFive (headers only), HDF5, TBB, and a
# BLAS with LAPACK.

cmake_minimum_required(VERSION 3.20)
project(ilike_core LANGUAGES C CXX) # (C: FindHDF5 asks its compiler)

get_filename_component(ILIKE_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/.." REALPATH)
get_filename_component(ILIKE_BUILD "${CMAKE_BINARY_DIR}" REALPATH)
string(FIND "${ILIKE_BUILD}/" "${ILIKE_ROOT}/" ILIKE_INSIDE)
if(ILIKE_INSIDE EQUAL 0)
  message(FATAL_ERROR "Build outside the repository (cmake -S core -B <another folder>): what is built inside it would go into the R package. Delete CMakeCache.txt and CMakeFiles from ${CMAKE_BINARY_DIR}.")
endif()

# As the R package is compiled, unless the caller says otherwise
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
  set(CMAKE_CXX_FLAGS_RELEASE "-O2 -DNDEBUG" CACHE STRING "" FORCE)
endif()
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# The engine is every file of src/ but R's side of it, which is known by its
# name. So a new file of the engine needs no change here (as in R's build), and
# one that needs R fails to compile unless it is named r_*.cpp.
file(GLOB ILIKE_SOURCES CONFIGURE_DEPENDS "${ILIKE_ROOT}/src/*.cpp")
list(FILTER ILIKE_SOURCES EXCLUDE REGEX "/(r_[^/]*|recipe_from_r|RcppExports)\\.cpp$")
list(LENGTH ILIKE_SOURCES ILIKE_NUMBER_OF_SOURCES)
message(STATUS "Files of the engine: ${ILIKE_NUMBER_OF_SOURCES}")

find_path(ILIKE_ARMADILLO_INCLUDE armadillo REQUIRED)
find_path(ILIKE_BOOST_INCLUDE boost/random/normal_distribution.hpp REQUIRED)
find_path(ILIKE_EIGEN_INCLUDE Eigen/Sparse PATH_SUFFIXES eigen3 REQUIRED)
find_path(ILIKE_HIGHFIVE_INCLUDE highfive/highfive.hpp REQUIRED)
find_path(ILIKE_TBB_INCLUDE tbb/parallel_for.h REQUIRED)
find_library(ILIKE_TBB_LIBRARY tbb REQUIRED)
find_package(HDF5 REQUIRED COMPONENTS C)
find_package(LAPACK REQUIRED) # (with the BLAS it needs)
find_package(Threads REQUIRED)

# The engine, compiled once: for the library, and for the programs that test its C++,
# which the library does not show
add_library(ilike_engine OBJECT ${ILIKE_SOURCES})
set_target_properties(ilike_engine PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_include_directories(ilike_engine PUBLIC "${ILIKE_ROOT}/src" "${ILIKE_ROOT}/inst/include")
target_include_directories(ilike_engine SYSTEM PUBLIC
  ${ILIKE_ARMADILLO_INCLUDE} ${ILIKE_BOOST_INCLUDE} ${ILIKE_EIGEN_INCLUDE}
  ${ILIKE_HIGHFIVE_INCLUDE} ${ILIKE_TBB_INCLUDE} ${HDF5_C_INCLUDE_DIRS})
# PUBLIC: what is linked to the core must see the same types. The integers of
# Armadillo are of 32 bits, as in RcppArmadillo; its other settings keep it to
# BLAS and LAPACK, called directly, whatever its installed copy was set up for.
set(ILIKE_DEFINITIONS
  ILIKE_WITHOUT_R
  ARMA_32BIT_WORD ARMA_DONT_USE_WRAPPER ARMA_DONT_USE_ARPACK ARMA_DONT_USE_SUPERLU
  ARMA_DONT_USE_HDF5 ARMA_DONT_USE_OPENMP
  BOOST_DISABLE_ASSERTS HIGHFIVE_USE_EIGEN=0 HIGHFIVE_USE_BOOST=0)
target_compile_definitions(ilike_engine PUBLIC ${ILIKE_DEFINITIONS})
# The version, written with every result (the R package tells it when it is loaded)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${ILIKE_ROOT}/DESCRIPTION")
file(STRINGS "${ILIKE_ROOT}/DESCRIPTION" ILIKE_VERSION REGEX "^Version:")
string(REGEX REPLACE "^Version: *" "" ILIKE_VERSION "${ILIKE_VERSION}")
set_source_files_properties("${ILIKE_ROOT}/src/results_record.cpp" PROPERTIES COMPILE_DEFINITIONS "ILIKE_VERSION=\"${ILIKE_VERSION}\"")
target_link_libraries(ilike_engine PUBLIC
  ${ILIKE_TBB_LIBRARY} ${HDF5_C_LIBRARIES} LAPACK::LAPACK Threads::Threads ${CMAKE_DL_LIBS})

# The library that other languages load. Linking it shows that nothing it uses is
# missing (a static library may lack anything): on macOS a symbol that nothing defines
# is an error, on Linux only when asked. Its names are hidden but for the interface's,
# so that they cannot be taken for those of a model, or of another library in the
# same program.
add_library(ilike_core SHARED c_interface.cpp)
target_include_directories(ilike_core INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}")
target_link_libraries(ilike_core PRIVATE ilike_engine)
if(APPLE)
  file(WRITE "${CMAKE_BINARY_DIR}/shown_names.txt" "_ilike_*\n")
  target_link_options(ilike_core PRIVATE "LINKER:-exported_symbols_list,${CMAKE_BINARY_DIR}/shown_names.txt")
elseif(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  file(WRITE "${CMAKE_BINARY_DIR}/shown_names.txt" "{ global: ilike_*; local: *; };\n")
  target_link_options(ilike_core PRIVATE "LINKER:--version-script=${CMAKE_BINARY_DIR}/shown_names.txt" "LINKER:--no-undefined")
endif()

# How a model's C++ is compiled by a program that uses this build: model_compiler.txt, for
# read_compiler_settings() (../src/model_compiler.h). With the compiler, the settings and the
# headers of the core itself, since a model shares its types. A model asks nothing of the core's
# library; it calls LAPACK and BLAS. (-fno-gnu-unique: g++ would make the models in one process
# share the static variables of inline functions.)
include(CheckCXXCompilerFlag)
check_cxx_compiler_flag(-fno-gnu-unique ILIKE_NO_GNU_UNIQUE)
set(ILIKE_MODEL_FLAGS "flag -std=gnu++20\nflag -O2\nflag -fPIC\nflag -shared\n")
if(ILIKE_NO_GNU_UNIQUE AND NOT CMAKE_CXX_COMPILER_ID MATCHES "Clang")
  string(APPEND ILIKE_MODEL_FLAGS "flag -fno-gnu-unique\n")
endif()
if(CMAKE_OSX_SYSROOT)
  string(APPEND ILIKE_MODEL_FLAGS "flag -isysroot\nflag ${CMAKE_OSX_SYSROOT}\n")
endif()
foreach(ARCHITECTURE ${CMAKE_OSX_ARCHITECTURES})
  string(APPEND ILIKE_MODEL_FLAGS "flag -arch\nflag ${ARCHITECTURE}\n")
endforeach()
string(APPEND ILIKE_MODEL_FLAGS "flag -I${ILIKE_ROOT}/inst/include\n")
set(ILIKE_MODEL_FOLDERS ${ILIKE_ARMADILLO_INCLUDE} ${ILIKE_BOOST_INCLUDE})
list(REMOVE_DUPLICATES ILIKE_MODEL_FOLDERS)
foreach(FOLDER ${ILIKE_MODEL_FOLDERS})
  # (not a folder that the compiler searches by itself, as /usr/include on Linux: naming it puts it
  # before the folders of the C++ library, whose <cstdlib> then does not find <stdlib.h>. CMake
  # leaves these out of its own commands too.)
  if(NOT FOLDER IN_LIST CMAKE_CXX_IMPLICIT_INCLUDE_DIRECTORIES)
    string(APPEND ILIKE_MODEL_FLAGS "flag -isystem\nflag ${FOLDER}\n")
  endif()
endforeach()
foreach(DEFINITION ${ILIKE_DEFINITIONS})
  string(APPEND ILIKE_MODEL_FLAGS "flag -D${DEFINITION}\n")
endforeach()
foreach(LIBRARY ${LAPACK_LINKER_FLAGS} ${LAPACK_LIBRARIES})
  if(LIBRARY MATCHES "/([^/]+)\\.framework$") # (macOS's own)
    string(APPEND ILIKE_MODEL_FLAGS "library -framework\nlibrary ${CMAKE_MATCH_1}\n")
  else()
    string(APPEND ILIKE_MODEL_FLAGS "library ${LIBRARY}\n")
  endif()
endforeach()
file(WRITE "${CMAKE_BINARY_DIR}/model_compiler.txt" "# How ilike's models are compiled (written by CMake)\ncompiler ${CMAKE_CXX_COMPILER}\n${ILIKE_MODEL_FLAGS}headers ${ILIKE_ROOT}/inst/include\n")

add_executable(run_core run_core.cpp)
target_link_libraries(run_core PRIVATE ilike_engine)
add_executable(run_checks run_checks.cpp)
# (the library and its header, and Boost's reader of JSON: nothing else of ilike)
target_include_directories(run_checks SYSTEM PRIVATE ${ILIKE_BOOST_INCLUDE})
target_link_libraries(run_checks PRIVATE ilike_core)
add_executable(run_compiler run_compiler.cpp)
target_link_libraries(run_compiler PRIVATE ilike_engine)
# (C, with the header and the library and nothing else)
add_executable(check_interface check_interface.c)
set_target_properties(check_interface PROPERTIES C_STANDARD 99 C_STANDARD_REQUIRED ON C_EXTENSIONS OFF)
target_compile_options(check_interface PRIVATE -Wall -Wextra -pedantic -Werror)
target_link_libraries(check_interface PRIVATE ilike_core Threads::Threads)

enable_testing()
# (in a folder that is made anew: it makes folders of results, and looks at whether they are there)
add_test(NAME interface COMMAND sh -c "rm -rf interface_test && mkdir interface_test && ./check_interface model_compiler.txt interface_test")
set_tests_properties(interface PROPERTIES WORKING_DIRECTORY "${CMAKE_BINARY_DIR}")
set_tests_properties(interface PROPERTIES TIMEOUT 300)
add_test(NAME interface_names COMMAND sh "${CMAKE_CURRENT_SOURCE_DIR}/check_names.sh"
  "$<TARGET_FILE:ilike_core>" "$<TARGET_FILE:check_interface>" "${CMAKE_CURRENT_SOURCE_DIR}")
add_test(NAME runs_without_r COMMAND run_core "${CMAKE_BINARY_DIR}/results")
# Some of the checks stored as data: whole model files, compiled and run, one of each kind of run
set(ILIKE_CHECKS "${ILIKE_ROOT}/tests/testthat/checks")
add_test(NAME model_files COMMAND run_checks "${CMAKE_BINARY_DIR}/model_compiler.txt" "${CMAKE_BINARY_DIR}"
  ${ILIKE_CHECKS}/importance_sampling ${ILIKE_CHECKS}/importance_sampling_cpp ${ILIKE_CHECKS}/evaluate_matrix ${ILIKE_CHECKS}/gradient_vector
  ${ILIKE_CHECKS}/constant_at_run ${ILIKE_CHECKS}/kalman_filter ${ILIKE_CHECKS}/smc_with_mcmc ${ILIKE_CHECKS}/particle_filter ${ILIKE_CHECKS}/evaluate_imported_model ${ILIKE_CHECKS}/constant_new_compile)
# and some whose results are read back: chains, tables, pairs of chains, and an algorithm inside another
add_test(NAME stored_results COMMAND run_checks "${CMAKE_BINARY_DIR}/model_compiler.txt" "${CMAKE_BINARY_DIR}/stored_results"
  ${ILIKE_CHECKS}/mcmc_burn_in_and_thinning ${ILIKE_CHECKS}/mcmc_tables ${ILIKE_CHECKS}/unbiased_mcmc ${ILIKE_CHECKS}/particle_filter_inside_mcmc ${ILIKE_CHECKS}/forward_backward)
add_test(NAME compiler_driver COMMAND run_compiler "${CMAKE_BINARY_DIR}/model_compiler.txt" "${CMAKE_BINARY_DIR}/compiler_driver")
add_test(NAME nothing_of_r COMMAND sh "${CMAKE_CURRENT_SOURCE_DIR}/check_no_r.sh"
  "${CMAKE_BINARY_DIR}" "$<TARGET_FILE:ilike_core>" "$<TARGET_FILE:run_core>")
