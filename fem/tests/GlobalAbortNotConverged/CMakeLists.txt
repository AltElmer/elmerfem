IF(HAVE_UMFPACK)
  INCLUDE(test_macros)
  INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

  file(COPY nonlinear.sif steady.sif enough.sif off.sif ELMERSOLVER_STARTINFO cell.grd DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

  ADD_ELMER_TEST(GlobalAbortNotConverged LABELS quick)
ENDIF()
