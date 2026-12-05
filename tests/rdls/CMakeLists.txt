# RDLS round-trip tests (need a POSIX shell and awk)
if(UNIX AND BUILD_CODEC)
  add_test(NAME rdls_roundtrip
    COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/rdls_roundtrip.sh ${EXECUTABLE_OUTPUT_PATH})
endif()
