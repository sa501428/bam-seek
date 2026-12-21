cmake_minimum_required(VERSION 3.24)

project(igv_cpp VERSION 0.1.0 LANGUAGES CXX)

include(GNUInstallDirs)
include(CTest)
include(CMakePackageConfigHelpers)

option(IGVCPP_BUILD_TESTS "Build igv-cpp tests" ${BUILD_TESTING})
option(IGVCPP_BUILD_BENCHMARKS "Build the repeated-query benchmark" OFF)
option(IGVCPP_ENABLE_SANITIZERS "Enable AddressSanitizer and UndefinedBehaviorSanitizer" OFF)

find_package(PkgConfig REQUIRED)
pkg_check_modules(HTSLIB REQUIRED IMPORTED_TARGET htslib>=1.17)
find_package(ZLIB REQUIRED)

add_library(igv_cpp
    src/assembly.cpp
    src/big_binary_reader.cpp
    src/fasta_reader.cpp
    src/format.cpp
    src/hts_alignment_reader.cpp
    src/hts_variant_reader.cpp
    src/interaction_reader.cpp
    src/reader_factory.cpp
    src/text_feature_reader.cpp
    src/text_signal_reader.cpp
    src/twobit_reader.cpp
)
add_library(igv::igv ALIAS igv_cpp)

target_compile_features(igv_cpp PUBLIC cxx_std_20)
target_include_directories(igv_cpp
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
target_link_libraries(igv_cpp
    PRIVATE
        PkgConfig::HTSLIB
        ZLIB::ZLIB
)
target_compile_options(igv_cpp PRIVATE
    $<$<CXX_COMPILER_ID:AppleClang,Clang,GNU>:-Wall;-Wextra;-Wpedantic;-Wconversion;-Wsign-conversion>
)

if(IGVCPP_ENABLE_SANITIZERS AND CMAKE_CXX_COMPILER_ID MATCHES "AppleClang|Clang|GNU")
    target_compile_options(igv_cpp PUBLIC -fsanitize=address,undefined -fno-omit-frame-pointer)
    target_link_options(igv_cpp PUBLIC -fsanitize=address,undefined)
endif()

set_target_properties(igv_cpp PROPERTIES
    VERSION ${PROJECT_VERSION}
    SOVERSION ${PROJECT_VERSION_MAJOR}
    EXPORT_NAME igv
)

if(IGVCPP_BUILD_TESTS)
    add_subdirectory(tests)
endif()

if(IGVCPP_BUILD_BENCHMARKS)
    add_executable(igv_cpp_query_benchmark benchmarks/query_benchmark.cpp)
    target_link_libraries(igv_cpp_query_benchmark PRIVATE igv::igv)
    target_compile_features(igv_cpp_query_benchmark PRIVATE cxx_std_20)
endif()

install(TARGETS igv_cpp EXPORT igv-cpp-targets)
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(FILES LICENSE DESTINATION ${CMAKE_INSTALL_DATADIR}/licenses/igv-cpp)
install(EXPORT igv-cpp-targets
    FILE igv-cpp-targets.cmake
    NAMESPACE igv::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/igv-cpp
)

configure_package_config_file(
    cmake/igv-cpp-config.cmake.in
    "${CMAKE_CURRENT_BINARY_DIR}/igv-cpp-config.cmake"
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/igv-cpp
)
write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/igv-cpp-config-version.cmake"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion
)
install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/igv-cpp-config.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/igv-cpp-config-version.cmake"
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/igv-cpp
)
