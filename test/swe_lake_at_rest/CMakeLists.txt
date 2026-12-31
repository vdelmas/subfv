# subfvswe: lake at rest over a warped bathymetry, wet and partly dry (well balanced)
if(SUBFV_ENABLE_CGNS)
  foreach(ETA 1.5 0.3)
    add_test(NAME swe_lake_at_rest_eta${ETA}
      COMMAND bash run.sh ${ETA}
      WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(swe_lake_at_rest_eta${ETA} PROPERTIES LABELS "quick_test;swe"
      PASS_REGULAR_EXPRESSION "PASSED")
    add_test(NAME swe_lake_at_rest_eta${ETA}_o2
      COMMAND bash run.sh ${ETA}
      WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(swe_lake_at_rest_eta${ETA}_o2 PROPERTIES LABELS "quick_test;swe"
      PASS_REGULAR_EXPRESSION "PASSED" ENVIRONMENT "O2=1")
  endforeach()
endif()
