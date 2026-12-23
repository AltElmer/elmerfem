INCLUDE(test_macros)
EXECUTE_PROCESS(COMMAND ${ELMERGRID_BIN} 1 2 cell)
# The fault depended on what was in memory: about half of the runs failed
FOREACH(_i RANGE 1 10)
  RUN_ELMER_TEST()
ENDFOREACH()
