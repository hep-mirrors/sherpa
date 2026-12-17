set(SpindleFormation_SOURCES Parton_Translator.C
                      Singlet_Former.C
                      Singlet_Mass_Shifter.C
                      Gluon_Decayer.C
                      Recoil_Donors.C)

set(SpindleFormation_HEADERS Parton_Translator.H
                      Singlet_Former.H
                      Singlet_Mass_Shifter.H
                      Gluon_Decayer.H
                      Recoil_Donors.H)

sherpa_create_git_info(SpindleFormation ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_BINARY_DIR})
 
add_library(SpindleFormation SHARED ${SpindleFormation_SOURCES} ${CMAKE_CURRENT_BINARY_DIR}/Git_Info.C )
sherpa_handle_shared_library(SpindleFormation SpindleFormation)
add_dependencies(SpindleFormation SpindleFormation_Git_Info)
