# Check that ShapeContractTest -gdml samples each case identically in collection
# and single-case mode, so printed single-case replay commands reproduce
# failures found in a collection run.
#
# Usage: cmake -DEXE=<ShapeContractTest> -DGDML=<file> -DCASES=<a;b> -P ShapeContractGdmlReplay.cmake

set(_args -gdml ${GDML} -tier medium -npoints 2000 -test_family contracts)

function(extract_fingerprint output case result)
  string(REGEX MATCH "'${case}' passed [^\n]* fingerprint=([0-9]+)" _match "${output}")
  if(NOT _match)
    message(FATAL_ERROR "No passing fingerprint for '${case}' in output:\n${output}")
  endif()
  set(${result} ${CMAKE_MATCH_1} PARENT_SCOPE)
endfunction()

execute_process(COMMAND ${EXE} ${_args} OUTPUT_VARIABLE _all ERROR_VARIABLE _all RESULT_VARIABLE _rc)
if(NOT _rc EQUAL 0)
  message(FATAL_ERROR "Collection run failed (${_rc}):\n${_all}")
endif()

foreach(_case ${CASES})
  execute_process(COMMAND ${EXE} ${_args} -case_name ${_case} OUTPUT_VARIABLE _one ERROR_VARIABLE _one
    RESULT_VARIABLE _rc)
  if(NOT _rc EQUAL 0)
    message(FATAL_ERROR "Single-case run of '${_case}' failed (${_rc}):\n${_one}")
  endif()
  extract_fingerprint("${_all}" ${_case} _fp_all)
  extract_fingerprint("${_one}" ${_case} _fp_one)
  if(NOT _fp_all STREQUAL _fp_one)
    message(FATAL_ERROR "'${_case}' samples differ: collection fingerprint ${_fp_all}, single-case ${_fp_one}")
  endif()
  message(STATUS "'${_case}' fingerprint ${_fp_one} matches")
endforeach()
