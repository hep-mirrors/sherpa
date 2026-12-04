if (SHERPA_ENABLE_RIVET)
  list(APPEND STANDARDENVIRONMENT "RIVET_ANALYSIS_PATH=${RIVET_ANALYSIS_PATH};RIVET_DATA_PATH=${RIVET_DATA_PATH}")
  list(APPEND STANDARDENVIRONMENT "PYTHONPATH=${YODA_CONFIG_PYTHONPATH_STRING}:${RIVET_CONFIG_PYTHONPATH_STRING}:$ENV{PYTHONPATH}")
endif()
if (SHERPA_ENABLE_INTEGRATION_TESTS)
  set(test test-Amegic-LO_Z)
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test})
  add_test( NAME Main${test}part1 COMMAND Sherpa ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/LO_Z/Sherpa.yaml ME_GENERATORS:Amegic
                                WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
             )
  add_test( NAME Main${test}part2 COMMAND ${makelibsscript}
                                WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
             )

  add_test( NAME Main${test}part3 COMMAND Sherpa  ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/LO_Z/Sherpa.yaml ME_GENERATORS:Amegic
                                WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
             )

  SET_TESTS_PROPERTIES( Main${test}part1 PROPERTIES ENVIRONMENT "${STANDARDENVIRONMENT}")
  SET_TESTS_PROPERTIES( Main${test}part2 PROPERTIES ENVIRONMENT "${STANDARDENVIRONMENT}")
  SET_TESTS_PROPERTIES( Main${test}part3 PROPERTIES ENVIRONMENT "${STANDARDENVIRONMENT}")

  set_tests_properties( Main${test}part2 PROPERTIES DEPENDS Main${test}part1)
  set_tests_properties( Main${test}part3 PROPERTIES DEPENDS Main${test}part2)

  set(test test-MCatNLO_Z)
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test})
  add_test( NAME Main${test}part1 COMMAND Sherpa ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/MCatNLO_Z/Sherpa.yaml
                                WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
             )
  add_test( NAME Main${test}part2 COMMAND ${makelibsscript}
                                WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
             )

  add_test( NAME Main${test}part3 COMMAND Sherpa  ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/MCatNLO_Z/Sherpa.yaml
                                WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
             )

  SET_TESTS_PROPERTIES( Main${test}part1 PROPERTIES ENVIRONMENT "${STANDARDENVIRONMENT}")
  SET_TESTS_PROPERTIES( Main${test}part2 PROPERTIES ENVIRONMENT "${STANDARDENVIRONMENT}")
  SET_TESTS_PROPERTIES( Main${test}part3 PROPERTIES ENVIRONMENT "${STANDARDENVIRONMENT}")

  set_tests_properties( Main${test}part2 PROPERTIES DEPENDS Main${test}part1)
  set_tests_properties( Main${test}part3 PROPERTIES DEPENDS Main${test}part2)

  # Integrate the resolved-photon KP terms with and without AMEGIC's process
  # mapping, which must not change them (part4)
  set(test test-Amegic-KP_Photoproduction)
  foreach(mapping 1 0)
    set(dir ${CMAKE_CURRENT_BINARY_DIR}/${test}/mapping${mapping})
    file(MAKE_DIRECTORY ${dir})
    add_test( NAME Main${test}mapping${mapping}part1 COMMAND Sherpa ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/KP_Photoproduction/Sherpa.yaml
                                  "AMEGIC: {ALLOW_MAPPING: ${mapping}}"
                                  WORKING_DIRECTORY ${dir}
               )
    add_test( NAME Main${test}mapping${mapping}part2 COMMAND ${makelibsscript}
                                  WORKING_DIRECTORY ${dir}
               )
    add_test( NAME Main${test}mapping${mapping}part3 COMMAND Sherpa ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/KP_Photoproduction/Sherpa.yaml
                                  "AMEGIC: {ALLOW_MAPPING: ${mapping}}" "LOG_FILE: run.log"
                                  WORKING_DIRECTORY ${dir}
               )
    SET_TESTS_PROPERTIES( Main${test}mapping${mapping}part1 Main${test}mapping${mapping}part2 Main${test}mapping${mapping}part3
                          PROPERTIES ENVIRONMENT "${STANDARDENVIRONMENT}")
    set_tests_properties( Main${test}mapping${mapping}part2 PROPERTIES DEPENDS Main${test}mapping${mapping}part1)
    set_tests_properties( Main${test}mapping${mapping}part3 PROPERTIES DEPENDS Main${test}mapping${mapping}part2)
  endforeach()
  add_test( NAME Main${test}part4 COMMAND sh ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/KP_Photoproduction/compare.sh
                                mapping1/run.log mapping0/run.log
                                WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
             )
  set_tests_properties( Main${test}part4 PROPERTIES DEPENDS "Main${test}mapping1part3;Main${test}mapping0part3")

  # Integrate the RS part of direct photoproduction with AMEGIC (part1-3) and
  # Comix (part4); the gamma -> q qbar QED dipoles must give the same result (part5)
  set(test test-RS_Photoproduction)
  set(card ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/RS_Photoproduction/Sherpa.yaml)
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}/amegic)
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}/comix)
  add_test( NAME Main${test}part1 COMMAND Sherpa ${card} ME_GENERATORS:Amegic
                                WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}/amegic
             )
  add_test( NAME Main${test}part2 COMMAND ${makelibsscript}
                                WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}/amegic
             )
  add_test( NAME Main${test}part3 COMMAND Sherpa ${card} ME_GENERATORS:Amegic "LOG_FILE: run.log"
                                WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}/amegic
             )
  add_test( NAME Main${test}part4 COMMAND Sherpa ${card} ME_GENERATORS:Comix "LOG_FILE: run.log"
                                WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}/comix
             )
  SET_TESTS_PROPERTIES( Main${test}part1 Main${test}part2 Main${test}part3 Main${test}part4
                        PROPERTIES ENVIRONMENT "${STANDARDENVIRONMENT}")
  set_tests_properties( Main${test}part2 PROPERTIES DEPENDS Main${test}part1)
  set_tests_properties( Main${test}part3 PROPERTIES DEPENDS Main${test}part2)
  add_test( NAME Main${test}part5 COMMAND sh ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/KP_Photoproduction/compare.sh
                                amegic/run.log comix/run.log
                                WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
             )
  set_tests_properties( Main${test}part5 PROPERTIES DEPENDS "Main${test}part3;Main${test}part4")
  # METS must give the real emission the gamma -> q qbar dipole's scale also when
  # the shower has no QED emissions (part6), as with them (part7); compared in part8
  set(mets "SCALES: METS{MU_F2}{MU_R2}{MU_Q2}" "SHOWER_GENERATOR: CSS")
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}/mets)
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}/mets_ew)
  add_test( NAME Main${test}part6 COMMAND Sherpa ${card} ME_GENERATORS:Comix ${mets} "LOG_FILE: run.log"
                                WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}/mets
             )
  add_test( NAME Main${test}part7 COMMAND Sherpa ${card} ME_GENERATORS:Comix ${mets} "SHOWER: {EW_MODE: true}"
                                "LOG_FILE: run.log"
                                WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}/mets_ew
             )
  SET_TESTS_PROPERTIES( Main${test}part6 Main${test}part7 PROPERTIES ENVIRONMENT "${STANDARDENVIRONMENT}")
  add_test( NAME Main${test}part8 COMMAND sh ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/KP_Photoproduction/compare.sh
                                mets/run.log mets_ew/run.log
                                WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
             )
  set_tests_properties( Main${test}part8 PROPERTIES DEPENDS "Main${test}part6;Main${test}part7")

  # MC@NLO for direct photoproduction with the RS from AMEGIC (part1-3) and from
  # Comix (part4-6, the BVI from AMEGIC in both); the gamma -> q qbar QED dipoles
  # of the H-events must give the same result (part7)
  set(test test-MCatNLO_Photoproduction)
  set(card ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/MCatNLO_Photoproduction/Sherpa.yaml)
  foreach(gen Amegic Comix)
    string(TOLOWER ${gen} dir)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}/${dir})
    add_test( NAME Main${test}${dir}part1 COMMAND Sherpa ${card} "TAGS: {RSGEN: ${gen}}"
                                  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}/${dir}
               )
    add_test( NAME Main${test}${dir}part2 COMMAND ${makelibsscript}
                                  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}/${dir}
               )
    add_test( NAME Main${test}${dir}part3 COMMAND Sherpa ${card} "TAGS: {RSGEN: ${gen}}" "LOG_FILE: run.log"
                                  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}/${dir}
               )
    SET_TESTS_PROPERTIES( Main${test}${dir}part1 Main${test}${dir}part2 Main${test}${dir}part3
                          PROPERTIES ENVIRONMENT "${STANDARDENVIRONMENT}")
    set_tests_properties( Main${test}${dir}part2 PROPERTIES DEPENDS Main${test}${dir}part1)
    set_tests_properties( Main${test}${dir}part3 PROPERTIES DEPENDS Main${test}${dir}part2)
  endforeach()
  add_test( NAME Main${test}part7 COMMAND sh ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/KP_Photoproduction/compare.sh
                                amegic/run.log comix/run.log
                                WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
             )
  set_tests_properties( Main${test}part7 PROPERTIES DEPENDS "Main${test}amegicpart3;Main${test}comixpart3")

  # Integrate Drell-Yan with a cut on the electrons only, with and without
  # process mapping: the muon processes are mapped onto the electron ones but
  # must keep their own cuts (part4 for AMEGIC, part2 for Comix)
  set(card ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/Mapped_Lepton_Cuts/Sherpa.yaml)
  set(test test-Amegic-Mapped_Lepton_Cuts)
  foreach(mapping 1 0)
    set(dir ${CMAKE_CURRENT_BINARY_DIR}/${test}/mapping${mapping})
    file(MAKE_DIRECTORY ${dir})
    set(args "TAGS: {GEN: Amegic}" "AMEGIC: {ALLOW_MAPPING: ${mapping}}")
    add_test( NAME Main${test}mapping${mapping}part1 COMMAND Sherpa ${card} ${args}
                                  WORKING_DIRECTORY ${dir}
               )
    add_test( NAME Main${test}mapping${mapping}part2 COMMAND ${makelibsscript}
                                  WORKING_DIRECTORY ${dir}
               )
    add_test( NAME Main${test}mapping${mapping}part3 COMMAND Sherpa ${card} ${args} "LOG_FILE: run.log"
                                  WORKING_DIRECTORY ${dir}
               )
    SET_TESTS_PROPERTIES( Main${test}mapping${mapping}part1 Main${test}mapping${mapping}part2 Main${test}mapping${mapping}part3
                          PROPERTIES ENVIRONMENT "${STANDARDENVIRONMENT}")
    set_tests_properties( Main${test}mapping${mapping}part2 PROPERTIES DEPENDS Main${test}mapping${mapping}part1)
    set_tests_properties( Main${test}mapping${mapping}part3 PROPERTIES DEPENDS Main${test}mapping${mapping}part2)
  endforeach()
  add_test( NAME Main${test}part4 COMMAND sh ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/KP_Photoproduction/compare.sh
                                mapping1/run.log mapping0/run.log
                                WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
             )
  set_tests_properties( Main${test}part4 PROPERTIES DEPENDS "Main${test}mapping1part3;Main${test}mapping0part3")

  set(test test-Comix-Mapped_Lepton_Cuts)
  foreach(mapping true false)
    set(dir ${CMAKE_CURRENT_BINARY_DIR}/${test}/mapping${mapping})
    file(MAKE_DIRECTORY ${dir})
    add_test( NAME Main${test}mapping${mapping}part1 COMMAND Sherpa ${card}
                                  "KFACTOR_ALLOW_MAPPING: ${mapping}" "LOG_FILE: run.log"
                                  WORKING_DIRECTORY ${dir}
               )
    SET_TESTS_PROPERTIES( Main${test}mapping${mapping}part1 PROPERTIES ENVIRONMENT "${STANDARDENVIRONMENT}")
  endforeach()
  add_test( NAME Main${test}part2 COMMAND sh ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/KP_Photoproduction/compare.sh
                                mappingtrue/run.log mappingfalse/run.log
                                WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
             )
  set_tests_properties( Main${test}part2 PROPERTIES DEPENDS "Main${test}mappingtruepart1;Main${test}mappingfalsepart1")

  # Integrate Drell-Yan from d and from s quarks in separate process blocks,
  # with and without AMEGIC's process mapping: the s processes are mapped onto
  # the d ones but integrated on their own, outside a group (part4). A mapped
  # process without phase-space channels never passes the cuts, hence the
  # timeout.
  set(card ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/Mapped_Process_Blocks/Sherpa.yaml)
  set(test test-Amegic-Mapped_Process_Blocks)
  foreach(mapping 1 0)
    set(dir ${CMAKE_CURRENT_BINARY_DIR}/${test}/mapping${mapping})
    file(MAKE_DIRECTORY ${dir})
    set(args "AMEGIC: {ALLOW_MAPPING: ${mapping}}")
    add_test( NAME Main${test}mapping${mapping}part1 COMMAND Sherpa ${card} ${args}
                                  WORKING_DIRECTORY ${dir}
               )
    add_test( NAME Main${test}mapping${mapping}part2 COMMAND ${makelibsscript}
                                  WORKING_DIRECTORY ${dir}
               )
    add_test( NAME Main${test}mapping${mapping}part3 COMMAND Sherpa ${card} ${args} "LOG_FILE: run.log"
                                  WORKING_DIRECTORY ${dir}
               )
    SET_TESTS_PROPERTIES( Main${test}mapping${mapping}part1 Main${test}mapping${mapping}part2 Main${test}mapping${mapping}part3
                          PROPERTIES ENVIRONMENT "${STANDARDENVIRONMENT}")
    set_tests_properties( Main${test}mapping${mapping}part2 PROPERTIES DEPENDS Main${test}mapping${mapping}part1)
    set_tests_properties( Main${test}mapping${mapping}part3 PROPERTIES DEPENDS Main${test}mapping${mapping}part2
                                                                       TIMEOUT 600)
  endforeach()
  add_test( NAME Main${test}part4 COMMAND sh ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/KP_Photoproduction/compare.sh
                                mapping1/run.log mapping0/run.log
                                WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
             )
  set_tests_properties( Main${test}part4 PROPERTIES DEPENDS "Main${test}mapping1part3;Main${test}mapping0part3")


  set(test test-LO_Z)
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test})
  add_test( NAME Main${test}part1 COMMAND Sherpa ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/LO_Z/Sherpa.yaml
                                WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
             )
  SET_TESTS_PROPERTIES( Main${test}part1 PROPERTIES ENVIRONMENT "${STANDARDENVIRONMENT}")

  set(test test-LO_Z-FragmentationOff)
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test})
  add_test( NAME Main${test}part1 COMMAND Sherpa  "FRAGMENTATION: Off"  ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/LO_Z/Sherpa.yaml
                                  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
               )
  SET_TESTS_PROPERTIES( Main${test}part1 PROPERTIES ENVIRONMENT "${STANDARDENVIRONMENT}")

  if (SHERPA_ENABLE_HDF5)
    set(test test-HDF5-LO_mumu)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test})
    find_program(SHERPA_H5DUMP_EXECUTABLE h5dump HINTS ${HDF5_DIR}/bin)
    add_test(
      NAME Main${test}part1
      COMMAND Sherpa ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/HDF5/Sherpa.yaml
      WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
      )
    add_test(
      NAME Main${test}part2
      COMMAND ${CMAKE_COMMAND}
        -DOUTPUT_FILE=${CMAKE_CURRENT_BINARY_DIR}/${test}/events.hdf5
        -DH5DUMP=${SHERPA_H5DUMP_EXECUTABLE}
        -P ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/HDF5/check_output.cmake
      WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
      )
    # read the events back in
    add_test(
      NAME Main${test}part3
      COMMAND Sherpa ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/HDF5/ReadBack.yaml
      WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
      )
    set_tests_properties(Main${test}part1 Main${test}part2 Main${test}part3
      PROPERTIES ENVIRONMENT "${STANDARDENVIRONMENT}")
    set_tests_properties(Main${test}part2 PROPERTIES DEPENDS Main${test}part1)
    set_tests_properties(Main${test}part3 PROPERTIES DEPENDS Main${test}part1)
  endif()

  if (SHERPA_ENABLE_PYTHIA8)
    set(test test-LO_Z-Pythia8)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test})
    add_test( NAME Main${test}part1 COMMAND Sherpa  "FRAGMENTATION: Pythia8"  ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/LO_Z/Sherpa.yaml
                                  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
               )
    SET_TESTS_PROPERTIES( Main${test}part1 PROPERTIES ENVIRONMENT "${STANDARDENVIRONMENT};PYTHIA8DATA=${PYTHIA8_XMLDOC_DIR}")
  endif()

  # ==============================
  # Declare test "test-rivet-LO_Z"
  # ==============================
  #
  # Run a simple Z production set-up and compare its Rivet analysis results
  # against previously generated reference results.
  #
  if(SHERPA_ENABLE_RIVET)
    # create test directory within the build directory
    set(test test-rivet-LO_Z)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test})

    # run Sherpa (part 1/3)
    add_test(
      NAME Main${test}part1
      COMMAND Sherpa ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/LO_Z/Sherpa.yaml ANALYSIS=Rivet
      WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
      )
    set_tests_properties(Main${test}part1
      PROPERTIES ENVIRONMENT "${STANDARDENVIRONMENT}")

    # run rivet-mkhtml (part 2/3)
    add_test(
      NAME Main${test}part2
      COMMAND ${Python_EXECUTABLE} ${RIVET_MKHTML_EXE} ${RIVET_MKHTML_ARGS}
        ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/LO_Z/Reference.yoda.gz
        ${CMAKE_CURRENT_BINARY_DIR}/${test}/Analysis.yoda.gz
        PLOT:RatioPlotMode=deviation
      WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
      )
    set_tests_properties(Main${test}part2 PROPERTIES
      ENVIRONMENT "${STANDARDENVIRONMENT}"
      DEPENDS Main${test}part1)

    # plot and check deviations (part 3/3)
    add_test(
      NAME Main${test}part3
      COMMAND ${Python_EXECUTABLE}
        ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/plot_deviations
        ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/LO_Z/Reference.yoda.gz
        ${CMAKE_CURRENT_BINARY_DIR}/${test}/Analysis.yoda.gz
      WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
      )
    set_tests_properties(Main${test}part3 PROPERTIES
      ENVIRONMENT "${STANDARDENVIRONMENT}"
      DEPENDS Main${test}part2)
  endif()


  # ================================================
  # Declare tests "test-rivet-[LO|NLO]_Z_Variations"
  # ================================================
  #
  # Run a simple Z production set-up with on-the-fly variations and compare its
  # Rivet analysis results with runs that use explicit variations, both at LO and
  # at NLO.
  #
  if(SHERPA_ENABLE_RIVET)
    # macro that declares the tests, order is either LO or NLO
    macro(declare_variations_test order)

      # create test directory within the build directory
      set(test test-rivet-${order}_Z_Variations)
      file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test})

      # do initialization and integration run (part A)
      # doing this separately ensures that all runs below start with the same
      # Results.db and random state
      add_test(
        NAME Main${test}partA
        COMMAND Sherpa -e 0 ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/FO_Z_Variations/Base.yaml ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/FO_Z_Variations/${order}.yaml
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
        )

      # do on-the-fly run
      add_test(
        NAME Main${test}partB
        COMMAND Sherpa -A OTF ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/FO_Z_Variations/Base.yaml ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/FO_Z_Variations/${order}.yaml
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
        )
      set_tests_properties(Main${test}partA Main${test}partB
        PROPERTIES ENVIRONMENT "${STANDARDENVIRONMENT}")
      set_tests_properties(Main${test}partB PROPERTIES DEPENDS Main${test}partA)

      # now do explicit variation runs
      macro(run_var NN a b c d)
        add_test(
          NAME Main${test}partC${NN}
          COMMAND Sherpa SCALE_VARIATIONS:None RSF:=${a} FSF:=${b} -A Explicit__MUR=${c}__MUF=${d}__LHAPDF=93300
            ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/FO_Z_Variations/Base.yaml
            ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/FO_Z_Variations/${order}.yaml
          WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
        )
        set_tests_properties(Main${test}partC${NN} PROPERTIES DEPENDS Main${test}partA)
        set_tests_properties(Main${test}partC${NN} PROPERTIES ENVIRONMENT "${STANDARDENVIRONMENT}")
      endmacro()
      run_var(1 1.00 1.00 1   1)
      run_var(2 4.00 1.00 2   1)
      run_var(3 4.00 4.00 2   2)
      run_var(4 1.00 4.00 1   2)
      run_var(5 0.25 1.00 0.5 1)
      run_var(6 0.25 0.25 0.5 0.5)
      run_var(7 1.00 0.25 1   0.5)

      # finally, run python script to check for any diffs between the on-the-fly
      # and the explicit runs' analysis results
      add_test(
        NAME Main${test}partD
        COMMAND ${Python_EXECUTABLE} ${PROJECT_SOURCE_DIR}/Tests/End2End/CI/FO_Z_Variations/diff_variations.py
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test}
        )
      set_tests_properties(Main${test}partD PROPERTIES
        ENVIRONMENT "${STANDARDENVIRONMENT}"
        DEPENDS "Main${test}partB;Main${test}partC1;Main${test}partC2;Main${test}partC3;Main${test}partC4;Main${test}partC5;Main${test}partC6;Main${test}partC7")
    endmacro()
    declare_variations_test(LO)
    declare_variations_test(NLO)
  endif()
endif()


if(SHERPA_ENABLE_CATCH2)
  # Add unit tests
  add_subdirectory(Unit)
endif()

if(SHERPA_ENABLE_UFO)
  # Add UFO tests
  add_subdirectory(End2End/UFO)
endif()

if(SHERPA_ENABLE_COVERAGE)
    find_program(LCOV lcov)
    find_program(GENHTML genhtml)

    if(LCOV AND GENHTML)
        get_filename_component(BUILD_DIR_NAME ${CMAKE_BINARY_DIR} NAME)
        get_filename_component(INSTALL_DIR_NAME ${CMAKE_INSTALL_PREFIX} NAME)
        set(COVERAGE_EXCL '${BUILD_DIR_NAME}/*' '${INSTALL_DIR_NAME}/*' '*/Tests/*' '*/yaml-cpp/*')
        set(LCOV_FLAGS --quiet --ignore-errors inconsistent,inconsistent)
        if(CMAKE_SYSTEM_NAME MATCHES Darwin)
          set(LCOV_FLAGS ${LCOV_FLAGS},usage,gcov,gcov)
        else()
        endif()
        add_custom_target(coverage
            COMMENT "SHERPA: Running coverage analysis with gcov/lcov..."
            COMMAND ${LCOV} --directory ${CMAKE_SOURCE_DIR} --no-external --capture --output-file coverage.info ${LCOV_FLAGS}
            COMMAND ${LCOV} --remove coverage.info --output-file coverage.info ${LCOV_FLAGS} ${COVERAGE_EXCL} || true
            COMMAND ${GENHTML} coverage.info --output-directory html ${LCOV_FLAGS}
            COMMAND ${CMAKE_COMMAND} -E echo "SHERPA: Coverage report generated in Tests/html/index.html"
        )
        add_custom_target(cov-reset
            COMMENT "SHERPA: Resetting coverage data..."
            COMMAND find ${CMAKE_BINARY_DIR} -name "*.gcda" -delete
        )
    else()
        message(WARNING "lcov or genhtml not found, coverage target will be unavailable.")
    endif()
endif()
