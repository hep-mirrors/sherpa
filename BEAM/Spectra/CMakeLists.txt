set(Spectra_SOURCES Monochromatic.C
                    Gaussian.C
                    Laser_Backscattering.C
                    Interpolated.C
                    EPA.C
                    EPA_FF.C
                    Pomeron.C
                    Reggeon.C
                    DM_beam.C
                    Target_Matter.C)

set(Spectra_HEADERS Monochromatic.H
                    Gaussian.H
                    Laser_Backscattering.H
                    Interpolated.H
                    EPA.H
                    EPA_FF.H
                    Pomeron.H
                    Reggeon.H
                    DM_beam.H
                    Target_Matter.H)

if (SHERPA_ENABLE_NUFLUX)
  list(APPEND Spectra_SOURCES Nuflux_Neutrinos.C)
  list(APPEND Spectra_HEADERS Nuflux_Neutrinos.H)
endif()

sherpa_create_git_info(Spectra ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_BINARY_DIR})

add_library(BeamSpectra ${SHERPA_SUBLIB_TYPE} ${Spectra_SOURCES} ${CMAKE_CURRENT_BINARY_DIR}/Git_Info.C )
sherpa_handle_shared_library(BeamSpectra BeamSpectra)
add_dependencies(BeamSpectra Spectra_Git_Info)

if (SHERPA_ENABLE_NUFLUX)
  target_link_libraries(BeamSpectra PRIVATE Nuflux::Nuflux)
endif()
