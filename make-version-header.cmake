set(CRUX_VERSION_FULL "${CRUX_VERSION}")

# Add the git hash and last commit date when SOURCE_DIR is in a git checkout.
# Ask git rather than testing for .git/HEAD: in a git worktree .git is a file,
# and the version used to lose its hash and date there (#755). Builds without
# git, such as the source package, keep the plain version.
# Only use git if SOURCE_DIR is the top of the checkout: a source package
# unpacked inside some other repository must not take that repository's hash.
find_package(Git QUIET)
if (GIT_FOUND)
  execute_process(
    COMMAND "${GIT_EXECUTABLE}" -C "${SOURCE_DIR}" rev-parse --show-toplevel
    RESULT_VARIABLE GIT_TOP_RESULT
    OUTPUT_VARIABLE GIT_TOPLEVEL
    ERROR_QUIET
    OUTPUT_STRIP_TRAILING_WHITESPACE
  )
  get_filename_component(SOURCE_DIR_REAL "${SOURCE_DIR}" REALPATH)
  get_filename_component(GIT_TOPLEVEL_REAL "${GIT_TOPLEVEL}" REALPATH)
endif ()
if (GIT_FOUND AND GIT_TOP_RESULT EQUAL 0 AND GIT_TOPLEVEL_REAL STREQUAL SOURCE_DIR_REAL)
  execute_process(
    COMMAND "${GIT_EXECUTABLE}" -C "${SOURCE_DIR}" rev-parse --short HEAD
    RESULT_VARIABLE GIT_RESULT
    OUTPUT_VARIABLE PROJECT_SOURCE_VERSION
    ERROR_QUIET
    OUTPUT_STRIP_TRAILING_WHITESPACE
  )
  if (GIT_RESULT EQUAL 0 AND NOT PROJECT_SOURCE_VERSION STREQUAL "")
    execute_process(
      COMMAND "${GIT_EXECUTABLE}" -C "${SOURCE_DIR}" log -1 --format=%cd --date=short
      RESULT_VARIABLE GIT_DATE_RESULT
      OUTPUT_VARIABLE PROJECT_COMMIT_DATE
      ERROR_QUIET
      OUTPUT_STRIP_TRAILING_WHITESPACE
    )
    set(CRUX_VERSION_FULL "${CRUX_VERSION_FULL}-${PROJECT_SOURCE_VERSION}")
    if (GIT_DATE_RESULT EQUAL 0 AND NOT PROJECT_COMMIT_DATE STREQUAL "")
      set(CRUX_VERSION_FULL "${CRUX_VERSION_FULL}-${PROJECT_COMMIT_DATE}")
    endif ()
  endif ()
endif ()

file(WRITE crux_version.h.txt "#define CRUX_VERSION \"${CRUX_VERSION_FULL}\"\n")

# Copy the file to the final header if the version changed
execute_process(COMMAND ${CMAKE_COMMAND} -E copy_if_different crux_version.h.txt crux_version.h)
