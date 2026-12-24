sherpa_create_git_info(Two2One ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_BINARY_DIR})

add_library(ExtraXS2_1 ${SHERPA_SUBLIB_TYPE}
            XS_Quarkonia.C ${CMAKE_CURRENT_BINARY_DIR}/Git_Info.C)
sherpa_handle_shared_library(ExtraXS2_1 ExtraXS2_1)
add_dependencies(ExtraXS2_1 Two2One_Git_Info)
