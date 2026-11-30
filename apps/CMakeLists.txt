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

add_executable(delphipp_sim delphipp_sim.cpp)
target_link_libraries(delphipp_sim
  PRIVATE
    delphipp::sim
    delphipp::sim::calo_pid
    delphipp::pipeline
    delphipp::core
    delphipp::io
    delphipp::dst
)
target_compile_features(delphipp_sim PRIVATE cxx_std_20)
if(MSVC)
  target_compile_options(delphipp_sim PRIVATE /W4)
else()
  target_compile_options(delphipp_sim PRIVATE -Wall -Wextra -Wpedantic)
endif()
