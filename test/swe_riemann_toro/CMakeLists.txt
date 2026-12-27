# subfvswe: Toro (2001) 1D Riemann tests 1-5 (+ 6-7: bore over a thin layer) vs the exact solution;
# tolerance on L1(h)/hmax ~ 1.5x the first-order error at nx = 500
if(SUBFV_ENABLE_CGNS)
  set(TOLS 4e-3 2e-2 6e-3 6e-3 2.5e-2 7e-3 7e-3)
  foreach(T RANGE 1 7)
    math(EXPR IDX "${T} - 1")
    list(GET TOLS ${IDX} TOL)
    foreach(MESH quad tri)
      add_test(NAME swe_toro_${T}_${MESH}
        COMMAND bash run.sh ${T} ${MESH} ${TOL}
        WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
      set_tests_properties(swe_toro_${T}_${MESH} PROPERTIES LABELS "quick_test;swe"
        PASS_REGULAR_EXPRESSION "PASSED")
      # second order (SSP-RK2, CFL 0.45), same tolerance
      add_test(NAME swe_toro_${T}_${MESH}_o2
        COMMAND bash run.sh ${T} ${MESH} ${TOL}
        WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
      set_tests_properties(swe_toro_${T}_${MESH}_o2 PROPERTIES LABELS "quick_test;swe"
        PASS_REGULAR_EXPRESSION "PASSED" ENVIRONMENT "O2=1")
    endforeach()
  endforeach()
endif()
