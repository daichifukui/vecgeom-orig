#------------------------------- -*- cmake -*- -------------------------------#
# Copyright VecGeom contributors
# SPDX-License-Identifier: Apache-2.0
#-----------------------------------------------------------------------------#
# HIP relocatable device code across libraries (CudaRdcUtils): a "geometry" and a "transport" library with device
# code, and the ways experiments consume them. Each test checks the kernels, a device variable read back by the host,
# and that host code (with a global object that has a destructor) exists once per process.

# Libraries with relocatable device code
cuda_rdc_add_library(hiprdc_geo geo.cu)
cuda_rdc_target_include_directories(hiprdc_geo PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
cuda_rdc_target_link_libraries(hiprdc_geo PUBLIC hip::host)
cuda_rdc_add_library(hiprdc_transport transport.cu)
cuda_rdc_target_link_libraries(hiprdc_transport PUBLIC hiprdc_geo)

# Host-only library linking the transport through the helper, used by a host-only executable (Gaussino)
add_library(hiprdc_phys phys.cpp)
set_target_properties(hiprdc_phys PROPERTIES POSITION_INDEPENDENT_CODE ON)
cuda_rdc_target_link_libraries(hiprdc_phys PUBLIC hiprdc_transport)
add_executable(hiprdc_gaussino app.cpp)
target_compile_definitions(hiprdc_gaussino PRIVATE WHO="gaussino")
cuda_rdc_target_link_libraries(hiprdc_gaussino PRIVATE hiprdc_phys)

# Object library folded into a library with a dummy device source forcing the device link there (Athena)
add_library(hiprdc_physlists OBJECT phys.cpp)
set_target_properties(hiprdc_physlists PROPERTIES POSITION_INDEPENDENT_CODE ON)
cuda_rdc_target_link_libraries(hiprdc_physlists PUBLIC hiprdc_transport)
add_library(hiprdc_athena_lib SHARED dummy.cu $<TARGET_OBJECTS:hiprdc_physlists>)
cuda_rdc_target_link_libraries(hiprdc_athena_lib PUBLIC hiprdc_physlists)
add_executable(hiprdc_athena app.cpp)
target_compile_definitions(hiprdc_athena PRIVATE WHO="athena")
target_link_libraries(hiprdc_athena PRIVATE hiprdc_athena_lib)

# Plugin loaded by a framework that already uses the geometry on the host
add_library(hiprdc_plugin MODULE plugin.cpp phys.cpp)
cuda_rdc_target_link_libraries(hiprdc_plugin PRIVATE hiprdc_transport)
add_executable(hiprdc_framework app_plugin.cpp)
target_link_libraries(hiprdc_framework PRIVATE hiprdc_geo ${CMAKE_DL_LIBS})

# Executable with its own device code, and one whose device source is added after linking
add_executable(hiprdc_device device_app.cu phys.cpp)
cuda_rdc_target_link_libraries(hiprdc_device PRIVATE hiprdc_transport)
add_executable(hiprdc_late app_late.cpp phys.cpp)
cuda_rdc_target_link_libraries(hiprdc_late PRIVATE hiprdc_transport)
cuda_rdc_target_sources(hiprdc_late PRIVATE late.cu)

# Shared library linking a static one PRIVATE: the device links of its final library and of a consumer with device
# code still need the static archive, which does not propagate through the shared library
cuda_rdc_add_library(hiprdc_sgeo STATIC geo.cu)
cuda_rdc_target_include_directories(hiprdc_sgeo PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
cuda_rdc_target_link_libraries(hiprdc_sgeo PUBLIC hip::host)
cuda_rdc_add_library(hiprdc_ptransport SHARED transport.cu)
cuda_rdc_target_link_libraries(hiprdc_ptransport PRIVATE hiprdc_sgeo)
add_executable(hiprdc_private app.cpp phys.cpp)
target_compile_definitions(hiprdc_private PRIVATE WHO="private")
add_executable(hiprdc_private_device device_app.cu phys.cpp)
foreach(_app hiprdc_private hiprdc_private_device)
  target_include_directories(${_app} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  cuda_rdc_target_link_libraries(${_app} PRIVATE hiprdc_ptransport)
endforeach()

set(_tests hiprdc_gaussino hiprdc_athena hiprdc_device hiprdc_late hiprdc_private hiprdc_private_device)
foreach(_test ${_tests})
  add_test(NAME ${_test} COMMAND ${_test})
endforeach()
add_test(NAME hiprdc_plugin COMMAND hiprdc_framework $<TARGET_FILE:hiprdc_plugin>)
list(APPEND _tests hiprdc_plugin)

if(BUILD_SHARED_LIBS)
  # The installed libraries listed by name, without CMake targets (CMSSW SCRAM)
  add_executable(hiprdc_cmssw app.cpp phys.cpp)
  target_compile_definitions(hiprdc_cmssw PRIVATE WHO="cmssw")
  target_include_directories(hiprdc_cmssw PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  add_dependencies(hiprdc_cmssw hiprdc_transport_final)
  target_link_libraries(hiprdc_cmssw PRIVATE "-Wl,--no-as-needed" $<TARGET_FILE:hiprdc_transport_final>
    $<TARGET_FILE:hiprdc_transport> $<TARGET_FILE:hiprdc_geo> "-Wl,--as-needed")
  add_test(NAME hiprdc_cmssw COMMAND hiprdc_cmssw)
  list(APPEND _tests hiprdc_cmssw)
endif()
set_tests_properties(${_tests} PROPERTIES LABELS "hip;rdc")
