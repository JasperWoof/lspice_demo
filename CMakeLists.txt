cmake_minimum_required(VERSION 3.16)

project(lspice LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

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

find_path(SUITESPARSE_INCLUDE_DIR klu.h
    PATH_SUFFIXES suitesparse
    REQUIRED
)
find_library(KLU_LIBRARY klu REQUIRED)
find_library(AMD_LIBRARY amd REQUIRED)
find_library(COLAMD_LIBRARY colamd REQUIRED)
find_library(BTF_LIBRARY btf REQUIRED)
find_library(SUITESPARSE_CONFIG_LIBRARY suitesparseconfig REQUIRED)

add_library(lspice_device STATIC
    component/device/src/bjt_model.cpp
    component/device/src/diode_model.cpp
    component/device/src/mos1_model.cpp
    component/device/src/mos2_model.cpp
)
target_include_directories(lspice_device PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/component/device/inc
)
lspice_apply_warnings(lspice_device)

add_library(lspice_parse STATIC
    component/parse/src/parse.cpp
    component/parse/src/argument_parse.cpp
)
target_include_directories(lspice_parse PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/component/parse/inc
    ${CMAKE_CURRENT_SOURCE_DIR}/component/device/inc
)
target_link_libraries(lspice_parse PUBLIC lspice_device)
lspice_apply_warnings(lspice_parse)

add_library(lspice_mna STATIC
    component/mna/src/mna.cpp
    component/mna/src/nonlinear_mna.cpp
    component/mna/src/transient_mna.cpp
    component/mna/src/transient_state.cpp
)
target_include_directories(lspice_mna PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/component/mna/inc
    ${CMAKE_CURRENT_SOURCE_DIR}/component/parse/inc
    ${CMAKE_CURRENT_SOURCE_DIR}/component/device/inc
)
target_link_libraries(lspice_mna PUBLIC lspice_parse lspice_device)
lspice_apply_warnings(lspice_mna)

add_library(lspice_sparse_lu STATIC
    component/SparseLU/sparse_lu.cpp
)
target_include_directories(lspice_sparse_lu PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/component/SparseLU
    ${CMAKE_CURRENT_SOURCE_DIR}/component/mna/inc
    ${SUITESPARSE_INCLUDE_DIR}
)
target_link_libraries(lspice_sparse_lu PUBLIC
    lspice_mna
    ${KLU_LIBRARY}
    ${AMD_LIBRARY}
    ${COLAMD_LIBRARY}
    ${BTF_LIBRARY}
    ${SUITESPARSE_CONFIG_LIBRARY}
)
lspice_apply_warnings(lspice_sparse_lu)

add_library(lspice_nr STATIC
    component/NR/newton.cpp
)
target_include_directories(lspice_nr PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/component/NR
)
target_link_libraries(lspice_nr PUBLIC lspice_sparse_lu)
lspice_apply_warnings(lspice_nr)

add_library(lspice_dc STATIC
    component/dc/src/CEPTA.cpp
    component/dc/src/dc_convergence.cpp
    component/dc/src/homotopy.cpp
    component/dc/src/nonlinear_solver.cpp
)
target_include_directories(lspice_dc PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/component/dc/inc
)
target_link_libraries(lspice_dc PUBLIC
    lspice_parse
    lspice_mna
    lspice_nr
)
lspice_apply_warnings(lspice_dc)

add_library(lspice_trans STATIC
    component/trans/src/transient_solver.cpp
)
target_include_directories(lspice_trans PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/component/trans/inc
)
target_link_libraries(lspice_trans PUBLIC
    lspice_parse
    lspice_mna
    lspice_nr
    lspice_dc
)
lspice_apply_warnings(lspice_trans)

add_executable(lspice_transient
    component/trans/src/transient_runner.cpp
)
target_link_libraries(lspice_transient PRIVATE lspice_trans)
lspice_apply_warnings(lspice_transient)

add_executable(lspice_nonlinear_dc
    component/dc/src/nonlinear_solver.cpp
)
target_compile_definitions(lspice_nonlinear_dc PRIVATE NONLINEAR_SOLVER_MAIN)
target_include_directories(lspice_nonlinear_dc PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/component/dc/inc
)
target_link_libraries(lspice_nonlinear_dc PRIVATE lspice_dc)
lspice_apply_warnings(lspice_nonlinear_dc)
