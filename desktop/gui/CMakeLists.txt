cmake_minimum_required(VERSION 3.22)

project(SpinSpecDesktop LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(Qt6 REQUIRED COMPONENTS Widgets Svg)

add_executable(SpinSpecDesktop
    main.cpp
    ../set_reader.c
    models.qrc
)
set_target_properties(SpinSpecDesktop PROPERTIES AUTORCC ON)

target_link_libraries(SpinSpecDesktop PRIVATE Qt6::Widgets Qt6::Svg)

# Isotope populations are combined outside the quantum-mechanical engine.
add_executable(SpinSpecIsotopeMix isotope_mix.cpp ../set_reader.c)
target_link_libraries(SpinSpecIsotopeMix PRIVATE Qt6::Widgets)
add_dependencies(SpinSpecDesktop SpinSpecIsotopeMix)
