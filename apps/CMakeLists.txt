# SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
# SPDX-License-Identifier: GPL-3.0-or-later

add_executable(delphipp_reco delphipp_reco.cpp)
target_link_libraries(delphipp_reco
  PRIVATE
    delphipp::pipeline
)
target_compile_features(delphipp_reco PRIVATE cxx_std_20)

if(MSVC)
  target_compile_options(delphipp_reco PRIVATE /W4)
else()
  target_compile_options(delphipp_reco PRIVATE -Wall -Wextra -Wpedantic)
endif()

add_executable(delphipp_fz_inspect delphipp_fz_inspect.cpp)
target_link_libraries(delphipp_fz_inspect PRIVATE delphipp::io)
target_compile_features(delphipp_fz_inspect PRIVATE cxx_std_20)
if(MSVC)
  target_compile_options(delphipp_fz_inspect PRIVATE /W4)
else()
  target_compile_options(delphipp_fz_inspect PRIVATE -Wall -Wextra -Wpedantic)
endif()

add_executable(delphipp_sim_cli delphipp_sim.cpp)
set_target_properties(delphipp_sim_cli PROPERTIES OUTPUT_NAME delphipp_sim)
target_link_libraries(delphipp_sim_cli
  PRIVATE
    delphipp::sim
    delphipp::sim::calo_pid
    delphipp::pipeline
    delphipp::core
    delphipp::io
    delphipp::dst
)
target_compile_features(delphipp_sim_cli PRIVATE cxx_std_20)
if(MSVC)
  target_compile_options(delphipp_sim_cli PRIVATE /W4)
else()
  target_compile_options(delphipp_sim_cli PRIVATE -Wall -Wextra -Wpedantic)
endif()

# Exact RAWD data-word dump for the independent CERNLIB reference comparison.
add_executable(delphipp_fz_words delphipp_fz_words.cpp)
target_link_libraries(delphipp_fz_words PRIVATE delphipp::io)
