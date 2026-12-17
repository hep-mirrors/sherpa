set(SpindleMain_SOURCES  Spindle.C)

set(SpindleMain_HEADERS Spindle.H)

sherpa_create_git_info(SpindleMain ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_BINARY_DIR})
 
add_library(SpindleMain SHARED ${SpindleMain_SOURCES} ${CMAKE_CURRENT_BINARY_DIR}/Git_Info.C )
sherpa_handle_shared_library(SpindleMain SpindleMain)
add_dependencies(SpindleMain SpindleMain_Git_Info)
