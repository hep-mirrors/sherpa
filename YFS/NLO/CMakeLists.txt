set(YFSNLO_SOURCES NLO_Base.C
                 NLO_LoopHelicity.C
                 NLO_Checks.C
                 ME_Compare.C
                 Real.C
                 RealReal.C
                 RealVirtual.C
                 Virtual.C
                 VirtualVirtual.C)

set(YFSNLO_HEADERS  NLO_Base.H
                 ME_Compare.H
                 Real.H
                 RealReal.H
                 RealVirtual.H
                 Virtual.H
                 VirtualVirtual.H)


sherpa_create_git_info(YFSNLO ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_BINARY_DIR})
 
add_library(YFSNLO ${SHERPA_SUBLIB_TYPE} ${YFSNLO_SOURCES} ${CMAKE_CURRENT_BINARY_DIR}/Git_Info.C )
sherpa_handle_shared_library(YFSNLO YFSNLO)
add_dependencies(YFSNLO YFSNLO_Git_Info)
