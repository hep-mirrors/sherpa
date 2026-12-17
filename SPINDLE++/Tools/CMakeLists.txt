set(SpindleTools_SOURCES Proto_Particle.C
			 Spin_State.C
			 Cluster.C
			 Constituents.C
			 Wave_Function.C
                         Multiplet_Table.C
			 Multiplet_Constructor.C
			 Flavour_Tools.C
			 Weighted_Draw.C
			 Single_Transitions.C
			 Double_Transitions.C
			 Hadronisation_Parameters.C
                         Formation_Time.C
                         Angular_Momentum.C
                         Spin_Coupling.C
			 Singlet_Tools.C
			 Spindle_Analysis.C
			 Mass_Shifter.C
			 Gluon_Splitting_Function.C
			 Splitting_Kinematics.C
			 Cluster_Emission.C
			 Split_Tools.C
			 Gluon_Splitter.C
			 Cluster_Spin.C
			 Isospin.C)
set(SpindleTools_HEADERS Proto_Particle.H
			 Flavour_Tools.H
			 Weighted_Draw.H
			 Emission_Polarisation.H
			 Spin_Transport.H
			 Pair_State.H
			 Spin_State.H
			 Pair_Spin.H
			 Spin_Density.H
			 Cluster.H
			 Constituents.H
			 Wave_Function.H
                         Multiplet_Table.H
			 Multiplet_Constructor.H
			 Single_Transitions.H
			 Double_Transitions.H
			 Hadronisation_Parameters.H
                         Formation_Time.H
                         Angular_Momentum.H
                         Spin_Coupling.H
			 Singlet_Tools.H
			 Spindle_Analysis.H
			 Mass_Shifter.H
			 Gluon_Splitting_Function.H
			 Splitting_Kinematics.H
			 Cluster_Emission.H
			 Split_Tools.H
			 Gluon_Splitter.H
			 Cluster_Spin.H
			 Isospin.H)
sherpa_create_git_info(SpindleTools ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_BINARY_DIR})
add_library(SpindleTools SHARED ${SpindleTools_SOURCES} ${CMAKE_CURRENT_BINARY_DIR}/Git_Info.C )
sherpa_handle_shared_library(SpindleTools SpindleTools)
add_dependencies(SpindleTools SpindleTools_Git_Info)
