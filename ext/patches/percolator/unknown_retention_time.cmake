# Write an unknown retention time as an empty field in Percolator's
# tab-delimited output, and leave it out of its pepXML, instead of "nan"
# (#716). Crux gives Percolator minutes, and pepXML defines
# retention_time_sec in seconds, so convert it there (#753). Run as the ExternalProject patch step:
#   cmake -DPERCOLATOR_SRC=<percolator>/src -P unknown_retention_time.cmake
# A second run changes nothing. If Percolator's code has changed so that the
# text to replace is gone, the build stops here.

function(patch_line file old new)
  set(path "${PERCOLATOR_SRC}/${file}")
  file(READ "${path}" text)
  string(FIND "${text}" "${new}" done)
  if (NOT done EQUAL -1)
    return()
  endif ()
  string(FIND "${text}" "${old}" found)
  if (found EQUAL -1)
    message(FATAL_ERROR "${path}: can't find the code to patch: ${old}")
  endif ()
  string(REPLACE "${old}" "${new}" text "${text}")
  file(WRITE "${path}" "${text}")
endfunction()

patch_line(ResultHolder.cpp
  [=[out << "\t" << obj.retentionTime;]=]
  [=[out << "\t"; if (obj.retentionTime == obj.retentionTime) out << obj.retentionTime; /* empty if NaN */]=])

patch_line(Scores.cpp
  [=[ << "\" retention_time_sec=\"" << fixed << setprecision(3) << pPSM->getRetentionTime() << "\" start_scan=\""]=]
  [=[ << "\"" << fixed << setprecision(3); if (RT == RT) os << " retention_time_sec=\"" << RT * 60 << "\""; /* left out if NaN */ os << " start_scan=\""]=])
