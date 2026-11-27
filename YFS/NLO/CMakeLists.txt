set(YFSNLO_SOURCES NLO_Base.C
                 NLO_Real.C
                 NLO_Virtual.C
                 NLO_RealVirtual.C
                 NLO_NextToSoftRV.C
                 NLO_RealReal.C
                 NLO_Kinematics.C
                 NLO_LoopHelicity.C
                 NLO_Beta02.C
                 NLO_Checks.C
                 NLO_CurrentAlignment.C
                 Photon_Counterterm.C
                 Massification.C
                 ME_Compare.C
                 Real_Correction.C
                 RealVirtual.C
                 Virtual.C
                 VirtualVirtual.C
                 NC_Weak.C)

set(YFSNLO_HEADERS  NLO_Base.H
                 ME_Compare.H
                 Massification.H
                 Photon_Counterterm.H
                 Real_Correction.H
                 RealVirtual.H
                 Virtual.H
                 VirtualVirtual.H
                 NC_Weak.H)


sherpa_create_git_info(YFSNLO ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_BINARY_DIR})
 
add_library(YFSNLO ${SHERPA_SUBLIB_TYPE} ${YFSNLO_SOURCES} ${CMAKE_CURRENT_BINARY_DIR}/Git_Info.C )
sherpa_handle_shared_library(YFSNLO YFSNLO)
add_dependencies(YFSNLO YFSNLO_Git_Info)
# the weak one-loop weight of electron-ion running (NC_Weak.C): the generated
# amplitude EqWeak.H is large, so its unit is compiled at -O1
if (SHERPA_ENABLE_YFS_WEAK)
  find_library(YFS_WEAK_LOOPTOOLS_LIBRARY ooptools HINTS ${YFS_WEAK_LOOPTOOLS_DIR}/lib ${YFS_WEAK_LOOPTOOLS_DIR}/lib64 NO_DEFAULT_PATH)
  find_path(YFS_WEAK_LOOPTOOLS_INCLUDE clooptools.h HINTS ${YFS_WEAK_LOOPTOOLS_DIR}/include NO_DEFAULT_PATH)
  if (NOT YFS_WEAK_LOOPTOOLS_LIBRARY OR NOT YFS_WEAK_LOOPTOOLS_INCLUDE)
    message(FATAL_ERROR "SHERPA: SHERPA_ENABLE_YFS_WEAK needs LoopTools in YFS_WEAK_LOOPTOOLS_DIR='${YFS_WEAK_LOOPTOOLS_DIR}'.")
  endif()
  message(STATUS "SHERPA: YFS weak weight with LoopTools ${YFS_WEAK_LOOPTOOLS_LIBRARY}")
  # EqWeak.H (the generated amplitude, ~1.4 MB) is not in the repository: it is downloaded from
  # YFS_WEAK_EQWEAK_URL, or placed in YFS/NLO/ by hand. Either way its sha256 must match.
  set(YFS_WEAK_EQWEAK_URL "" CACHE STRING "Download URL of YFS/NLO/EqWeak.H for SHERPA_ENABLE_YFS_WEAK")
  set(YFS_WEAK_EQWEAK_SHA256 "589aacf61a384a30998710a67bc51689308936fe3bb27983b6d06af31b97c7a1")
  set(YFS_WEAK_EQWEAK ${CMAKE_CURRENT_SOURCE_DIR}/EqWeak.H)
  if (NOT EXISTS ${YFS_WEAK_EQWEAK})
    if (YFS_WEAK_EQWEAK_URL STREQUAL "")
      message(FATAL_ERROR "SHERPA: SHERPA_ENABLE_YFS_WEAK needs YFS/NLO/EqWeak.H, which is not in the repository. "
                          "Put it there, or set YFS_WEAK_EQWEAK_URL to download it.")
    endif()
    message(STATUS "SHERPA: fetching EqWeak.H for the YFS weak weight")
    file(DOWNLOAD ${YFS_WEAK_EQWEAK_URL} ${YFS_WEAK_EQWEAK}
         TLS_VERIFY ON EXPECTED_HASH SHA256=${YFS_WEAK_EQWEAK_SHA256}
         STATUS download_status)
    list(GET download_status 0 download_result)
    if (NOT download_result EQUAL 0)
      file(REMOVE ${YFS_WEAK_EQWEAK})
      message(FATAL_ERROR "SHERPA: could not download EqWeak.H from ${YFS_WEAK_EQWEAK_URL} (${download_status}).")
    endif()
  endif()
  file(SHA256 ${YFS_WEAK_EQWEAK} eqweak_sha256)
  if (NOT eqweak_sha256 STREQUAL YFS_WEAK_EQWEAK_SHA256)
    message(FATAL_ERROR "SHERPA: YFS/NLO/EqWeak.H has sha256 ${eqweak_sha256}, expected ${YFS_WEAK_EQWEAK_SHA256}.")
  endif()
  set_source_files_properties(NC_Weak.C PROPERTIES COMPILE_DEFINITIONS YFS_WEAK_LOOPTOOLS
                              COMPILE_OPTIONS "-O1")
  target_include_directories(YFSNLO PRIVATE ${YFS_WEAK_LOOPTOOLS_INCLUDE})
  target_link_libraries(YFSNLO PRIVATE ${YFS_WEAK_LOOPTOOLS_LIBRARY})
  get_filename_component(YFS_WEAK_LOOPTOOLS_LIBDIR ${YFS_WEAK_LOOPTOOLS_LIBRARY} DIRECTORY)
  set_property(TARGET YFSNLO APPEND PROPERTY BUILD_RPATH ${YFS_WEAK_LOOPTOOLS_LIBDIR})
  set_property(TARGET YFSNLO APPEND PROPERTY INSTALL_RPATH ${YFS_WEAK_LOOPTOOLS_LIBDIR})
endif()
