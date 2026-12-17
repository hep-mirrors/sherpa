set(SpindleDecays_SOURCES Cluster_To_Hadron_Cluster.C
                          Cluster_Decays.C
                          Cluster_To_Hadrons.C
                          Decay_Draw.C)

set(SpindleDecays_HEADERS Cluster_To_Hadron_Cluster.H
                          Cluster_Decays.H
                          Cluster_To_Hadrons.H
                          Decay_Draw.H)

sherpa_create_git_info(SpindleDecays ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_BINARY_DIR})
 
add_library(SpindleDecays SHARED ${SpindleDecays_SOURCES} ${CMAKE_CURRENT_BINARY_DIR}/Git_Info.C )
sherpa_handle_shared_library(SpindleDecays SpindleDecays)
add_dependencies(SpindleDecays SpindleDecays_Git_Info)
