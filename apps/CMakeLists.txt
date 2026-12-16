set(MolesimCommon_Sources
    Simulation.hpp
    Simulation.cpp
)

add_library(MolesimCommon ${MolesimCommon_Sources})
target_link_libraries(MolesimCommon chemfiles Agpu ${SDL2_LIBRARY})

set(MolesimVis_Sources
    MolesimVis.cpp
)

add_executable(MolesimVis ${MolesimVis_Sources})
target_link_libraries(MolesimVis MolesimCommon)

set(Molesim_Sources
    Molesim.cpp
)

add_executable(Molesim ${Molesim_Sources})
target_link_libraries(Molesim MolesimCommon)

set(MolesimBenchmark_Sources
    MolesimBenchmark.cpp
)

add_executable(MolesimBenchmark ${MolesimBenchmark_Sources})
target_link_libraries(MolesimBenchmark MolesimCommon)

set(MolesimRc_Sources
    MolesimRc.cpp
)

add_executable(MolesimRc ${MolesimRc_Sources})
target_link_libraries(MolesimRc MolesimCommon)

set(MolesimRcBenchmark_Sources
    MolesimRcBenchmark.cpp
)

add_executable(MolesimRcBenchmark ${MolesimRcBenchmark_Sources})
target_link_libraries(MolesimRcBenchmark MolesimCommon)

set(MolesimDsBenchmark_Sources
    MolesimDsBenchmark.cpp
)

add_executable(MolesimDsBenchmark ${MolesimDsBenchmark_Sources})
target_link_libraries(MolesimDsBenchmark MolesimCommon)