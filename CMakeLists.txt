cmake_minimum_required(VERSION 3.16)

project(lspice LANGUAGES CXX)

include(CTest)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(LSPICE_WARNINGS_AS_ERRORS "Treat compiler warnings as errors" OFF)

function(lspice_apply_warnings target)
    target_compile_options(${target} PRIVATE
        $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall -Wextra -Wpedantic>
        $<$<CXX_COMPILER_ID:MSVC>:/W4>
    )
    if(LSPICE_WARNINGS_AS_ERRORS)
        target_compile_options(${target} PRIVATE
            $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Werror>
            $<$<CXX_COMPILER_ID:MSVC>:/WX>
        )
    endif()
endfunction()

add_library(lspice_device STATIC
    component/device/bjt_model.cpp
    component/device/diode_model.cpp
    component/device/mos1_model.cpp
)
target_include_directories(lspice_device PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/component/device
)
lspice_apply_warnings(lspice_device)

set(LSPICE_DC_CORE_SOURCES
    component/dc/src/parse.cpp
    component/dc/src/mna.cpp
    component/dc/src/lu.cpp
    component/dc/src/nonlinear_parse.cpp
    component/dc/src/nonlinear_mna.cpp
    component/dc/src/dc_convergence.cpp
    component/dc/src/homotopy.cpp
)

add_library(lspice_dc STATIC
    ${LSPICE_DC_CORE_SOURCES}
    component/dc/src/nonlinear_solver.cpp
)
target_include_directories(lspice_dc PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/component/dc/src
)
target_link_libraries(lspice_dc PUBLIC lspice_device)
lspice_apply_warnings(lspice_dc)

add_executable(lspice_linear_dc
    component/dc/src/linear_solver.cpp
)
target_link_libraries(lspice_linear_dc PRIVATE lspice_dc)
lspice_apply_warnings(lspice_linear_dc)

add_executable(lspice_nonlinear_dc
    ${LSPICE_DC_CORE_SOURCES}
    component/dc/src/nonlinear_solver.cpp
)
target_compile_definitions(lspice_nonlinear_dc PRIVATE NONLINEAR_SOLVER_MAIN)
target_include_directories(lspice_nonlinear_dc PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/component/dc/src
)
target_link_libraries(lspice_nonlinear_dc PRIVATE lspice_device)
lspice_apply_warnings(lspice_nonlinear_dc)

add_executable(lspice_device_smoke
    component/device/test_device.cpp
)
target_link_libraries(lspice_device_smoke PRIVATE lspice_device)
lspice_apply_warnings(lspice_device_smoke)

add_library(lspice_trans STATIC
    component/trans/src/transient_mna.cpp
    component/trans/src/transient_parse.cpp
    component/trans/src/transient_solver.cpp
    component/trans/src/transient_state.cpp
)
target_include_directories(lspice_trans PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/component/trans/src
)
target_link_libraries(lspice_trans PUBLIC lspice_dc)
lspice_apply_warnings(lspice_trans)

add_executable(lspice_transient
    component/trans/src/transient_runner.cpp
)
target_link_libraries(lspice_transient PRIVATE lspice_trans)
lspice_apply_warnings(lspice_transient)

if(BUILD_TESTING)
    add_executable(lspice_transient_test
        component/trans/tests/transient_integration_test.cpp
    )
    target_link_libraries(lspice_transient_test PRIVATE lspice_trans)
    lspice_apply_warnings(lspice_transient_test)
    add_test(NAME transient_integration COMMAND lspice_transient_test)
endif()
