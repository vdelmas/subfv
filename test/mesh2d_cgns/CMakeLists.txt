# Native 2D CGNS reading (needs the parallel CGNS reader)
if(SUBFV_ENABLE_CGNS)
  foreach(CASE island_tri island_quad bathy_tri)
    add_test(NAME mesh2d_cgns_${CASE}
      COMMAND bash run.sh ${CASE}
      WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(mesh2d_cgns_${CASE} PROPERTIES LABELS "quick_test;mesh2d"
      PASS_REGULAR_EXPRESSION "PASSED")
  endforeach()
endif()
