cmake_minimum_required(VERSION 3.26...4.2)
project(geoseam LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

find_package(Python 3.12 REQUIRED COMPONENTS Interpreter Development.Module ${SKBUILD_SABI_COMPONENT})
find_package(Threads REQUIRED)
find_package(nanobind CONFIG REQUIRED)

# As R builds its copy: plain -O2, and nothing that depends on the machine, so that the same seed gives the same regions.
# (Visual Studio's own setting is the same.) NOMINSIZE, because nanobind would otherwise build for size.
if(NOT MSVC)
  set(CMAKE_CXX_FLAGS_RELEASE "-O2 -DNDEBUG")
endif()

# STABLE_ABI: one build serves every Python from 3.12 on.
nanobind_add_module(_core STABLE_ABI NB_STATIC NOMINSIZE src/geoseam/_core.cpp core/src/geoseam.cpp)
target_include_directories(_core PRIVATE core/src)
target_link_libraries(_core PRIVATE Threads::Threads)
install(TARGETS _core LIBRARY DESTINATION geoseam)
