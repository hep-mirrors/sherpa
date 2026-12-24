set(CSSCalculators_SOURCES CF_QCD.C
                        CF_QED.C
                        CF_EW_FFV.C
                        CF_Triangle.C
                        CF_HV.C
                        LF_SSV.C
                        LF_FFV.C
                        LF_VVV.C
                        LF_Triangle.C
                        LF_FF3S1_Quarkonia.C
                        LF_FF1S0_Quarkonia.C
                        LF_FF3P0_Quarkonia.C
                        LF_FF2Sp1P1_Quarkonia.C
                        LF_FF3P2_Quarkonia.C
                        LF_VV1S0_Quarkonia.C
                        LF_VV3P0_Quarkonia.C
                        LF_VV3P1_Quarkonia.C
                        LF_VV3P2_Quarkonia.C)

set(CSSCalculators_HEADERS CF_QCD.H
                            Quarkonia_Kinematics.H)

sherpa_create_git_info(CSSCalculators ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_BINARY_DIR})
 
add_library(CSCalculators ${SHERPA_SUBLIB_TYPE} ${CSSCalculators_SOURCES} ${CMAKE_CURRENT_BINARY_DIR}/Git_Info.C )
sherpa_handle_shared_library(CSCalculators CSCalculators)
add_dependencies(CSCalculators CSSCalculators_Git_Info)
