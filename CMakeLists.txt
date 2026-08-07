cmake_minimum_required(VERSION 3.24)
project(maskOpt)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# if(MSVC)
#     add_compile_options(/openmp:llvm)
# endif()

include(cmake/CPM.cmake)
CPMAddPackage("gh:viennatools/viennaps@4.6.2")

file(GLOB_RECURSE PROJECT_SOURCES CONFIGURE_DEPENDS "src/*.cpp" "src/*.hpp" "include/*.hpp")

set(BENCHMARKS
    "Baseline"
    "Separated"
    "Parallel"
    "Intervals"
    "Allocations"
    "Hoisting"
)

foreach(BENCHMARK ${BENCHMARKS})
    string(TOUPPER ${BENCHMARK} BENCHMARK_UPPER)
    set(TARGET_NAME "${PROJECT_NAME}_${BENCHMARK}")
    
    add_executable(${TARGET_NAME} ${PROJECT_SOURCES})
    
    target_compile_definitions(${TARGET_NAME} PRIVATE 
        PROJECT_ROOT_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
        BENCHMARK_${BENCHMARK_UPPER}
    )
    
    target_include_directories(${TARGET_NAME} PRIVATE include)
    
    target_link_libraries(${TARGET_NAME} PUBLIC ViennaTools::ViennaPS)
    
    source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR} FILES ${PROJECT_SOURCES})
endforeach()

add_executable(${PROJECT_NAME} 
    ${PROJECT_SOURCES}
)

target_compile_definitions(${PROJECT_NAME} PRIVATE 
    PROJECT_ROOT_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
)

target_include_directories(${PROJECT_NAME} PRIVATE include)

target_link_libraries(${PROJECT_NAME} PUBLIC ViennaTools::ViennaPS)

source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR} FILES ${PROJECT_SOURCES})