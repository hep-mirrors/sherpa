set(YFSMain_SOURCES Beta0_2.C
                 Beta0_2_Boxes.C
                 Beta0_2_Vertex.C
                 Beta0_2_VPInsertion.C
                 Coulomb.C
                 Dyson_VP.C
                 Dipole.C
                 Dipole_EEX.C
                 DipoleSet.C
                 Debug.C
                 Define_Dipoles.C
                 FSR.C
                 ISR.C
                 Spacelike_ISR.C
                 Spacelike_FSR.C
                 YFS_Base.C
                 YFS_Form_Factor.C
                 YFS_Handler.C
                 YFS_Handler_LeptonHadron.C
                 YFS_Weight_Builder.C
                 YFS_Weight_Checks_LO.C
                 YFS_Run_Summary.C
                 YFS_Options.C)

set(YFSMain_HEADERS Beta0_2.H
                 Beta0_2_Boxes.H
                 Beta0_2_Boxes_Table.H
                 Beta0_2_Boxes_Bhabha_Table.H
                 Beta0_2_Boxes_MuE_Table.H
                 Beta0_2_Vertex.H
                 Beta0_2_Vertex_Table.H
                 Beta0_2_VPInsertion.H
                 Beta0_2_VP_Table.H
                 Beta0_2_VPBox_Table.H
                 Beta0_2_VPHad_Table.H
                 Beta0_2_VPHadBox_Table.H
                 Coulomb.H
                 Dyson_VP.H
                 Dipole.H
                 DipoleSet.H
                 Photon.H
                 Leg.H
                 Debug.H
                 Define_Dipoles.H
                 FSR.H
                 Spacelike_ISR.H
                 Spacelike_FSR.H
                 ISR.H
                 YFS_Base.H
                 YFS_Form_Factor.H
                 YFS_Handler.H
                 YFS_Weight_Builder.H
                 YFS_Options.H)


sherpa_create_git_info(YFSMain ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_BINARY_DIR})
 
add_library(YFSMain ${SHERPA_SUBLIB_TYPE} ${YFSMain_SOURCES} ${CMAKE_CURRENT_BINARY_DIR}/Git_Info.C )
sherpa_handle_shared_library(YFSMain YFSMain)
add_dependencies(YFSMain YFSMain_Git_Info)
