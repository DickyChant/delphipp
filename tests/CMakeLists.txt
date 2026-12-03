# SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
# SPDX-License-Identifier: GPL-3.0-or-later

# Keep standard assert() active in all test executables even under RelWithDebInfo / Release.
if(MSVC)
  add_compile_options(/UNDEBUG)
else()
  add_compile_options(-UNDEBUG)
endif()

add_executable(test_zebra_store test_zebra_store.cpp)
target_link_libraries(test_zebra_store PRIVATE delphipp::core)
add_test(NAME zebra_store COMMAND test_zebra_store)

add_executable(test_hof test_hof.cpp)
target_link_libraries(test_hof PRIVATE delphipp::reco::hof)
add_test(NAME reco_hof COMMAND test_hof)

add_executable(test_condition_db test_condition_db.cpp)
target_link_libraries(test_condition_db PRIVATE delphipp::db)
add_test(NAME db_condition_db COMMAND test_condition_db)

add_executable(test_mus test_mus.cpp)
target_link_libraries(test_mus PRIVATE delphipp::reco::mus)
add_test(NAME reco_mus COMMAND test_mus)

add_executable(test_fz_exchange test_fz_exchange.cpp)
target_link_libraries(test_fz_exchange PRIVATE delphipp::io)
add_test(NAME io_fz_exchange COMMAND test_fz_exchange)

add_executable(test_muf test_muf.cpp)
target_link_libraries(test_muf PRIVATE delphipp::reco::muf)
add_test(NAME reco_muf COMMAND test_muf)

add_executable(test_tanagra_store test_tanagra_store.cpp)
target_link_libraries(test_tanagra_store PRIVATE delphipp::core)
add_test(NAME tanagra_store COMMAND test_tanagra_store)

add_executable(test_mub test_mub.cpp)
target_link_libraries(test_mub PRIVATE delphipp::reco::mub)
add_test(NAME reco_mub COMMAND test_mub)

add_executable(test_field_helix test_field_helix.cpp)
target_link_libraries(test_field_helix PRIVATE delphipp::core)
add_test(NAME core_field_helix COMMAND test_field_helix)

add_executable(test_tof test_tof.cpp)
target_link_libraries(test_tof PRIVATE delphipp::reco::tof)
add_test(NAME reco_tof COMMAND test_tof)

add_executable(test_kapack_reader test_kapack_reader.cpp)
target_link_libraries(test_kapack_reader PRIVATE delphipp::db)
add_test(NAME db_kapack_reader COMMAND test_kapack_reader)

add_executable(test_zebra_bank_io test_zebra_bank_io.cpp)
target_link_libraries(test_zebra_bank_io PRIVATE delphipp::io)
add_test(NAME io_zebra_bank COMMAND test_zebra_bank_io)

add_executable(test_ambiguity_solver test_ambiguity_solver.cpp)
target_link_libraries(test_ambiguity_solver PRIVATE delphipp::reco::tracking)
add_test(NAME reco_ambiguity_solver COMMAND test_ambiguity_solver)

add_executable(test_emf test_emf.cpp)
target_link_libraries(test_emf PRIVATE delphipp::reco::emf)
add_test(NAME reco_emf COMMAND test_emf)

add_executable(test_had test_had.cpp)
target_link_libraries(test_had PRIVATE delphipp::reco::had)
add_test(NAME reco_had COMMAND test_had)

add_executable(test_calorimeters_wave1 test_calorimeters_wave1.cpp)
target_link_libraries(test_calorimeters_wave1 PRIVATE delphipp::reco::hpc delphipp::reco::stc delphipp::reco::sat)
add_test(NAME reco_calorimeters_wave1 COMMAND test_calorimeters_wave1)

add_executable(test_trackers_wave2 test_trackers_wave2.cpp)
target_link_libraries(test_trackers_wave2 PRIVATE delphipp::reco::vd delphipp::reco::tpc delphipp::reco::id delphipp::reco::od delphipp::reco::fwd)
add_test(NAME reco_trackers_wave2 COMMAND test_trackers_wave2)

add_executable(test_rich_vertex_dst test_rich_vertex_dst.cpp)
target_link_libraries(test_rich_vertex_dst PRIVATE delphipp::dst delphipp::reco::rich delphipp::reco::tracking)
add_test(NAME reco_rich_vertex_dst COMMAND test_rich_vertex_dst)

add_executable(test_kalman_and_plumbing test_kalman_and_plumbing.cpp)
target_link_libraries(test_kalman_and_plumbing PRIVATE delphipp::core delphipp::db delphipp::io delphipp::reco::tracking)
add_test(NAME kalman_and_plumbing COMMAND test_kalman_and_plumbing)

add_executable(test_ufield_cargo_dst test_ufield_cargo_dst.cpp)
target_link_libraries(test_ufield_cargo_dst PRIVATE delphipp::core delphipp::db delphipp::dst)
add_test(NAME ufield_cargo_dst COMMAND test_ufield_cargo_dst)

add_executable(test_fz_scanner test_fz_scanner.cpp)
target_link_libraries(test_fz_scanner PRIVATE delphipp::io)
add_test(NAME io_fz_scanner COMMAND test_fz_scanner)

add_executable(test_fz_zebra_parser test_fz_zebra_parser.cpp)
target_link_libraries(test_fz_zebra_parser PRIVATE delphipp::io)
add_test(NAME io_fz_zebra_parser COMMAND test_fz_zebra_parser)

add_executable(test_reco_pipeline test_reco_pipeline.cpp)
target_link_libraries(test_reco_pipeline PRIVATE delphipp::pipeline)
add_test(NAME pipeline_event_reco COMMAND test_reco_pipeline)

add_executable(test_physics_dst test_physics_dst.cpp)
target_link_libraries(test_physics_dst PRIVATE delphipp::dst delphipp::reco::stw delphipp::reco::tracking)
add_test(NAME physics_dst COMMAND test_physics_dst)

add_executable(test_sim_core test_sim_core.cpp)
target_link_libraries(test_sim_core PRIVATE delphipp::sim delphipp::pipeline)
add_test(NAME sim_core COMMAND test_sim_core)

add_executable(test_sim_calo_pid test_sim_calo_pid.cpp)
target_link_libraries(test_sim_calo_pid PRIVATE delphipp::sim::calo_pid delphipp::pipeline)
add_test(NAME sim_calo_pid COMMAND test_sim_calo_pid)

add_executable(test_calibration_fixers test_calibration_fixers.cpp)
target_link_libraries(test_calibration_fixers PRIVATE delphipp::reco::calibration)
add_test(NAME calibration_fixers COMMAND test_calibration_fixers)

add_executable(test_pid_btag_trigger test_pid_btag_trigger.cpp)
target_link_libraries(test_pid_btag_trigger PRIVATE delphipp::reco::pid delphipp::reco::trigger)
add_test(NAME pid_btag_trigger COMMAND test_pid_btag_trigger)

add_executable(test_fastbus_bitfields test_fastbus_bitfields.cpp)
target_link_libraries(test_fastbus_bitfields
  PRIVATE
    delphipp::reco::vd
    delphipp::reco::id
    delphipp::reco::od
    delphipp::reco::hpc
    delphipp::reco::emf
    delphipp::reco::mub
    delphipp::reco::muf
    delphipp::reco::mus
    delphipp::reco::rich
    delphipp::reco::stc
    delphipp::reco::sat
)
add_test(NAME fastbus_bitfields COMMAND test_fastbus_bitfields)

add_executable(test_sim_cli_roundtrip test_sim_cli_roundtrip.cpp)
target_link_libraries(test_sim_cli_roundtrip
  PRIVATE
    delphipp::sim
    delphipp::sim::calo_pid
    delphipp::pipeline
    delphipp::io
)
target_compile_features(test_sim_cli_roundtrip PRIVATE cxx_std_20)
if(MSVC)
  target_compile_options(test_sim_cli_roundtrip PRIVATE /W4)
else()
  target_compile_options(test_sim_cli_roundtrip PRIVATE -Wall -Wextra -Wpedantic)
endif()
add_test(NAME sim_cli_roundtrip COMMAND test_sim_cli_roundtrip)

add_executable(test_pid_calo_ownership test_pid_calo_ownership.cpp)
target_link_libraries(test_pid_calo_ownership
  PRIVATE
    delphipp::pipeline
    delphipp::sim
    delphipp::dst
    delphipp::io
    delphipp::core
)
target_compile_features(test_pid_calo_ownership PRIVATE cxx_std_20)
if(MSVC)
  target_compile_options(test_pid_calo_ownership PRIVATE /W4 /UNDEBUG)
else()
  target_compile_options(test_pid_calo_ownership PRIVATE -Wall -Wextra -Wpedantic -UNDEBUG)
endif()
add_test(NAME pid_calo_ownership COMMAND test_pid_calo_ownership)

add_executable(test_assert_active_control test_assert_active_control.cpp)
add_test(NAME assert_active_control COMMAND test_assert_active_control)
set_tests_properties(assert_active_control PROPERTIES WILL_FAIL TRUE)

find_package(Python3 COMPONENTS Interpreter REQUIRED)
add_test(
  NAME cli_delphipp_reco
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_delphipp_reco_cli.py
          --reco $<TARGET_FILE:delphipp_reco>
          --sim $<TARGET_FILE:delphipp_sim_cli>
)
