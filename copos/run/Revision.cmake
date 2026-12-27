# Writes the revision of the sources for the banner:
#   cmake -DSOURCE=<sources> -DOUTPUT=<header> -P Revision.cmake
# The header changes only with the revision, so nothing else is compiled again.
execute_process(
  COMMAND git describe --always --dirty=+ --abbrev=12 --exclude=*
  WORKING_DIRECTORY ${SOURCE}
  OUTPUT_VARIABLE revision
  OUTPUT_STRIP_TRAILING_WHITESPACE
  ERROR_QUIET)
if (NOT revision)
  set(revision unknown)
endif()
set(text "/// @brief Revision of the sources. A plus sign means that they had changes.
constexpr const char* Revision = \"${revision}\";
")
set(old "")
if (EXISTS ${OUTPUT})
  file(READ ${OUTPUT} old)
endif()
if (NOT text STREQUAL old)
  file(WRITE ${OUTPUT} "${text}")
endif()
