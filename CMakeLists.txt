cmake_minimum_required(VERSION 3.24)

project(bam_seek VERSION 0.1.16 LANGUAGES CXX)

include(CTest)

option(BAM_SEEK_BUILD_GUI "Build the Qt desktop application" ON)
option(BAM_SEEK_ENABLE_SANITIZERS "Enable AddressSanitizer and UndefinedBehaviorSanitizer" OFF)
option(BAM_SEEK_ENABLE_PACKAGING "Generate install rules and native desktop packages" ON)
# igv-cpp is vendored in third_party/igv-cpp (see third_party/igv-cpp/VENDORED.md).
# Point IGVCPP_SOURCE_DIR at another checkout to build against it instead.
set(IGVCPP_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/third_party/igv-cpp" CACHE PATH
    "Path to the igv-cpp source tree")

if(NOT TARGET igv::igv)
    if(NOT EXISTS "${IGVCPP_SOURCE_DIR}/CMakeLists.txt")
        message(FATAL_ERROR "igv-cpp was not found. Set IGVCPP_SOURCE_DIR to its source directory.")
    endif()
    set(IGVCPP_BUILD_TESTS OFF CACHE BOOL "Build igv-cpp tests" FORCE)
    # BAM Seek links igv-cpp statically into the application. Excluding its
    # directory from the parent install keeps igv-cpp's SDK headers and CMake
    # package metadata out of the desktop installer.
    add_subdirectory("${IGVCPP_SOURCE_DIR}" "${CMAKE_BINARY_DIR}/igv-cpp" EXCLUDE_FROM_ALL)
endif()

add_library(bam_seek_core
    src/comparison.cpp
    src/disease_panel.cpp
    src/evidence_engine.cpp
    src/external_resources.cpp
    src/genome_tracks.cpp
    src/query_parser.cpp
)
add_library(bamseek::core ALIAS bam_seek_core)
target_compile_features(bam_seek_core PUBLIC cxx_std_20)
target_include_directories(bam_seek_core PUBLIC include)
target_link_libraries(bam_seek_core PUBLIC igv::igv)
target_compile_options(bam_seek_core PRIVATE
    $<$<CXX_COMPILER_ID:AppleClang,Clang,GNU>:-Wall;-Wextra;-Wpedantic;-Wconversion;-Wsign-conversion>
)
if(BAM_SEEK_ENABLE_SANITIZERS AND CMAKE_CXX_COMPILER_ID MATCHES "AppleClang|Clang|GNU")
    target_compile_options(bam_seek_core PUBLIC -fsanitize=address,undefined -fno-omit-frame-pointer)
    target_link_options(bam_seek_core PUBLIC -fsanitize=address,undefined)
endif()

# Generate binary BAMs and indexes in the build tree from checked-in fixtures.
if(BUILD_TESTING)
    find_program(SAMTOOLS_EXECUTABLE samtools)
    find_program(BAM_SEEK_SH_EXECUTABLE sh)
    if(SAMTOOLS_EXECUTABLE)
        foreach(fixture IN ITEMS qc_fail viewer_b panel_grch37 panel_grch38 alleles)
            set(fixture_bam "${CMAKE_CURRENT_BINARY_DIR}/generated/${fixture}.bam")
            add_custom_command(
                OUTPUT "${fixture_bam}" "${fixture_bam}.bai"
                COMMAND "${CMAKE_COMMAND}" -E make_directory "${CMAKE_CURRENT_BINARY_DIR}/generated"
                COMMAND "${SAMTOOLS_EXECUTABLE}" view -b -o "${fixture_bam}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/${fixture}.sam"
                COMMAND "${SAMTOOLS_EXECUTABLE}" index "${fixture_bam}"
                DEPENDS "tests/fixtures/${fixture}.sam"
            )
            add_custom_target(bam_seek_${fixture}_bam DEPENDS "${fixture_bam}" "${fixture_bam}.bai")
        endforeach()
    endif()
    if(SAMTOOLS_EXECUTABLE AND BAM_SEEK_SH_EXECUTABLE)
        set(BAM_SEEK_JAK2_DIR "${CMAKE_CURRENT_BINARY_DIR}/generated/jak2")
        set(bam_seek_jak2_files "")
        foreach(sample IN ITEMS jak2_negative_120x jak2_v617f_25pct_150x jak2_v617f_28pct_180x)
            list(APPEND bam_seek_jak2_files "${BAM_SEEK_JAK2_DIR}/${sample}.bam" "${BAM_SEEK_JAK2_DIR}/${sample}.bam.bai")
        endforeach()
        add_custom_command(
            OUTPUT ${bam_seek_jak2_files}
            COMMAND "${CMAKE_COMMAND}" -E env "SAMTOOLS=${SAMTOOLS_EXECUTABLE}"
                    "${BAM_SEEK_SH_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/generate_jak2_bams.sh" "${BAM_SEEK_JAK2_DIR}"
            DEPENDS tests/generate_jak2_bams.sh
        )
        add_custom_target(bam_seek_jak2_bams DEPENDS ${bam_seek_jak2_files})
    endif()
endif()

if(BAM_SEEK_BUILD_GUI)
    find_package(Qt6 6.5 REQUIRED COMPONENTS Concurrent Network Svg Widgets)
    qt_standard_project_setup()
    set(bam_seek_gui_sources
        src/igv_command_receiver.cpp
        src/main_window.cpp
        src/track_view.cpp
        src/variant_cards.cpp
        src/visualization_panel.cpp
        include/bamseek/igv_command_receiver.hpp
        include/bamseek/main_window.hpp
        include/bamseek/track_view.hpp
        include/bamseek/variant_cards.hpp
        include/bamseek/visualization_panel.hpp
    )
    qt_add_executable(bam-seek src/main.cpp ${bam_seek_gui_sources})
    set(bam_seek_gui_resources resources/arrow_dark.png resources/arrow_light.png resources/check.png)
    qt_add_resources(bam-seek bam_seek_resources
        PREFIX "/"
        FILES logo.svg ${bam_seek_gui_resources}
    )
    target_link_libraries(bam-seek PRIVATE
        bamseek::core
        Qt6::Concurrent
        Qt6::Network
        Qt6::Svg
        Qt6::Widgets
    )
    target_compile_definitions(bam-seek PRIVATE BAM_SEEK_VERSION="${PROJECT_VERSION}")
    set_target_properties(bam-seek PROPERTIES
        MACOSX_BUNDLE TRUE
        MACOSX_BUNDLE_BUNDLE_NAME "BAM Seek"
        MACOSX_BUNDLE_BUNDLE_VERSION "${PROJECT_VERSION}"
        MACOSX_BUNDLE_GUI_IDENTIFIER "org.bamseek.app"
        MACOSX_BUNDLE_SHORT_VERSION_STRING "${PROJECT_VERSION}"
        WIN32_EXECUTABLE TRUE
    )
    if(APPLE)
        set(bam_seek_macos_icon "${CMAKE_CURRENT_SOURCE_DIR}/packaging/icons/logo.icns")
        set_source_files_properties("${bam_seek_macos_icon}" PROPERTIES
            MACOSX_PACKAGE_LOCATION "Resources"
        )
        target_sources(bam-seek PRIVATE "${bam_seek_macos_icon}")
        set_target_properties(bam-seek PROPERTIES
            MACOSX_BUNDLE_ICON_FILE "logo.icns"
            OUTPUT_NAME "BAM Seek"
        )
    endif()

    if(WIN32)
        set(BAM_SEEK_WINDOWS_ICON
            "${CMAKE_CURRENT_SOURCE_DIR}/packaging/icons/logo.ico")
        configure_file(
            packaging/windows/bam-seek.rc.in
            "${CMAKE_CURRENT_BINARY_DIR}/bam-seek.rc"
            @ONLY
        )
        target_sources(bam-seek PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/bam-seek.rc")
    endif()

    if(BUILD_TESTING)
        if(SAMTOOLS_EXECUTABLE)
            add_executable(bam_seek_gui_regression_tests tests/test_gui_regressions.cpp ${bam_seek_gui_sources})
            qt_add_resources(bam_seek_gui_regression_tests bam_seek_gui_test_resources
                PREFIX "/" FILES ${bam_seek_gui_resources})
            add_dependencies(bam_seek_gui_regression_tests bam_seek_qc_fail_bam bam_seek_viewer_b_bam
                bam_seek_panel_grch37_bam bam_seek_panel_grch38_bam)
            target_compile_definitions(bam_seek_gui_regression_tests PRIVATE
                BAM_SEEK_QC_BAM="${CMAKE_CURRENT_BINARY_DIR}/generated/qc_fail.bam"
                BAM_SEEK_VIEWER_B_BAM="${CMAKE_CURRENT_BINARY_DIR}/generated/viewer_b.bam"
                BAM_SEEK_PANEL_GRCH37_BAM="${CMAKE_CURRENT_BINARY_DIR}/generated/panel_grch37.bam"
                BAM_SEEK_PANEL_GRCH38_BAM="${CMAKE_CURRENT_BINARY_DIR}/generated/panel_grch38.bam")
            target_link_libraries(bam_seek_gui_regression_tests PRIVATE
                bamseek::core Qt6::Concurrent Qt6::Network Qt6::Svg Qt6::Widgets)
            add_test(NAME bam_seek_gui_regression_tests COMMAND bam_seek_gui_regression_tests)
            set_tests_properties(bam_seek_gui_regression_tests PROPERTIES
                ENVIRONMENT "QT_QPA_PLATFORM=offscreen" TIMEOUT 30)
        endif()
        add_executable(bam_seek_receiver_tests
            tests/test_igv_command_receiver.cpp
            src/igv_command_receiver.cpp
            include/bamseek/igv_command_receiver.hpp
        )
        target_include_directories(bam_seek_receiver_tests PRIVATE include)
        target_link_libraries(bam_seek_receiver_tests PRIVATE Qt6::Core Qt6::Network)
        add_test(NAME bam_seek_receiver_tests COMMAND bam_seek_receiver_tests)

        if(TARGET bam_seek_jak2_bams)
            add_executable(bam_seek_pileup_tests
                tests/test_pileup_view.cpp
                src/pileup_view.cpp
                include/bamseek/pileup_view.hpp
            )
            add_dependencies(bam_seek_pileup_tests bam_seek_jak2_bams)
            target_compile_definitions(bam_seek_pileup_tests PRIVATE
                BAM_SEEK_JAK2_PILEUP_BAM="${BAM_SEEK_JAK2_DIR}/jak2_v617f_25pct_150x.bam")
            target_link_libraries(bam_seek_pileup_tests PRIVATE bamseek::core Qt6::Widgets)
            add_test(NAME bam_seek_pileup_tests COMMAND bam_seek_pileup_tests)
            set_tests_properties(bam_seek_pileup_tests PROPERTIES ENVIRONMENT "QT_QPA_PLATFORM=offscreen")
        endif()
    endif()

    if(BAM_SEEK_ENABLE_PACKAGING)
        include(cmake/Packaging.cmake)
    endif()
endif()

if(BUILD_TESTING)
    add_executable(bam_seek_external_resources_tests tests/test_external_resources.cpp)
    target_link_libraries(bam_seek_external_resources_tests PRIVATE bamseek::core)
    add_test(NAME bam_seek_external_resources_tests COMMAND bam_seek_external_resources_tests)

    add_executable(bam_seek_disease_panel_tests tests/test_disease_panel.cpp)
    target_link_libraries(bam_seek_disease_panel_tests PRIVATE bamseek::core)
    add_test(NAME bam_seek_disease_panel_tests COMMAND bam_seek_disease_panel_tests)

    add_executable(bam_seek_genome_tracks_tests tests/test_genome_tracks.cpp)
    target_link_libraries(bam_seek_genome_tracks_tests PRIVATE bamseek::core)
    add_test(NAME bam_seek_genome_tracks_tests COMMAND bam_seek_genome_tracks_tests)

    add_executable(bam_seek_comparison_tests tests/test_comparison.cpp)
    target_link_libraries(bam_seek_comparison_tests PRIVATE bamseek::core)
    add_test(NAME bam_seek_comparison_tests COMMAND bam_seek_comparison_tests)

    add_executable(bam_seek_tests tests/test_query_parser.cpp)
    target_link_libraries(bam_seek_tests PRIVATE bamseek::core)
    add_test(NAME bam_seek_tests COMMAND bam_seek_tests)

    if(SAMTOOLS_EXECUTABLE)
        set(BAM_SEEK_INDEL_BAM "${CMAKE_CURRENT_BINARY_DIR}/generated/indel_clips.bam")
        add_custom_command(
            OUTPUT "${BAM_SEEK_INDEL_BAM}" "${BAM_SEEK_INDEL_BAM}.bai"
            COMMAND "${CMAKE_COMMAND}" -E make_directory "${CMAKE_CURRENT_BINARY_DIR}/generated"
            COMMAND "${SAMTOOLS_EXECUTABLE}" sort -o "${BAM_SEEK_INDEL_BAM}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/indel_clips.sam"
            COMMAND "${SAMTOOLS_EXECUTABLE}" index -o "${BAM_SEEK_INDEL_BAM}.bai" "${BAM_SEEK_INDEL_BAM}"
            DEPENDS tests/data/indel_clips.sam
        )
        set(BAM_SEEK_NEIGHBOR_BAM "${CMAKE_CURRENT_BINARY_DIR}/generated/neighbor_indels.bam")
        add_custom_command(
            OUTPUT "${BAM_SEEK_NEIGHBOR_BAM}" "${BAM_SEEK_NEIGHBOR_BAM}.bai"
            COMMAND "${CMAKE_COMMAND}" -E make_directory "${CMAKE_CURRENT_BINARY_DIR}/generated"
            COMMAND "${SAMTOOLS_EXECUTABLE}" sort -o "${BAM_SEEK_NEIGHBOR_BAM}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/neighbor_indels.sam"
            COMMAND "${SAMTOOLS_EXECUTABLE}" index -o "${BAM_SEEK_NEIGHBOR_BAM}.bai" "${BAM_SEEK_NEIGHBOR_BAM}"
            DEPENDS tests/fixtures/neighbor_indels.sam
        )
        add_custom_target(bam_seek_indel_bam DEPENDS "${BAM_SEEK_INDEL_BAM}" "${BAM_SEEK_INDEL_BAM}.bai"
            "${BAM_SEEK_NEIGHBOR_BAM}" "${BAM_SEEK_NEIGHBOR_BAM}.bai")
        add_executable(bam_seek_indel_tests tests/test_indel_calling.cpp)
        add_dependencies(bam_seek_indel_tests bam_seek_indel_bam bam_seek_alleles_bam)
        target_compile_definitions(bam_seek_indel_tests PRIVATE BAM_SEEK_INDEL_BAM="${BAM_SEEK_INDEL_BAM}"
            BAM_SEEK_NEIGHBOR_BAM="${BAM_SEEK_NEIGHBOR_BAM}"
            BAM_SEEK_NEIGHBOR_CALLS="${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/neighbor_indels.tsv"
            BAM_SEEK_ALLELES_BAM="${CMAKE_CURRENT_BINARY_DIR}/generated/alleles.bam")
        target_link_libraries(bam_seek_indel_tests PRIVATE bamseek::core)
        add_test(NAME bam_seek_indel_tests COMMAND bam_seek_indel_tests)

        # The R scripts are tested too when Rscript is installed.
        find_package(Python3 3.10 COMPONENTS Interpreter)
        find_program(RSCRIPT_EXECUTABLE Rscript)
        if(Python3_Interpreter_FOUND)
            set(bam_seek_rscript "")
            if(RSCRIPT_EXECUTABLE)
                set(bam_seek_rscript "${RSCRIPT_EXECUTABLE}")
            else()
                message(STATUS "Rscript not found: only the Python scripts are tested (set RSCRIPT_EXECUTABLE to test the R scripts)")
            endif()
            add_test(NAME bam_seek_standalone_script_tests COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_standalone_scripts.py" "${BAM_SEEK_INDEL_BAM}" ${bam_seek_rscript})
        endif()
    endif()

    if(TARGET bam_seek_jak2_bams)
        set(BAM_SEEK_TEST_DATA "${CMAKE_CURRENT_BINARY_DIR}/generated")
        add_custom_command(
            OUTPUT "${BAM_SEEK_TEST_DATA}/reads.bam" "${BAM_SEEK_TEST_DATA}/reads.bam.bai"
                   "${BAM_SEEK_TEST_DATA}/reference.fa" "${BAM_SEEK_TEST_DATA}/reference.fa.fai"
                   "${BAM_SEEK_TEST_DATA}/evidence.bam" "${BAM_SEEK_TEST_DATA}/evidence.bam.bai"
                   "${BAM_SEEK_TEST_DATA}/evidence_reference.fa" "${BAM_SEEK_TEST_DATA}/evidence_reference.fa.fai"
            COMMAND "${CMAKE_COMMAND}" -E make_directory "${BAM_SEEK_TEST_DATA}"
            COMMAND "${SAMTOOLS_EXECUTABLE}" view -b -o "${BAM_SEEK_TEST_DATA}/reads.bam" "${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/reads.sam"
            COMMAND "${SAMTOOLS_EXECUTABLE}" index -o "${BAM_SEEK_TEST_DATA}/reads.bam.bai" "${BAM_SEEK_TEST_DATA}/reads.bam"
            COMMAND "${CMAKE_COMMAND}" -E copy "${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/reference.fa" "${BAM_SEEK_TEST_DATA}/reference.fa"
            COMMAND "${SAMTOOLS_EXECUTABLE}" faidx "${BAM_SEEK_TEST_DATA}/reference.fa"
            COMMAND "${SAMTOOLS_EXECUTABLE}" view -b -o "${BAM_SEEK_TEST_DATA}/evidence.bam" "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/evidence.sam"
            COMMAND "${SAMTOOLS_EXECUTABLE}" index -o "${BAM_SEEK_TEST_DATA}/evidence.bam.bai" "${BAM_SEEK_TEST_DATA}/evidence.bam"
            COMMAND "${CMAKE_COMMAND}" -E copy "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/evidence_reference.fa" "${BAM_SEEK_TEST_DATA}/evidence_reference.fa"
            COMMAND "${SAMTOOLS_EXECUTABLE}" faidx "${BAM_SEEK_TEST_DATA}/evidence_reference.fa"
            DEPENDS tests/fixtures/reads.sam tests/fixtures/reference.fa tests/data/evidence.sam tests/data/evidence_reference.fa
        )
        add_custom_target(bam_seek_test_bam DEPENDS
            "${BAM_SEEK_TEST_DATA}/reads.bam" "${BAM_SEEK_TEST_DATA}/reads.bam.bai"
            "${BAM_SEEK_TEST_DATA}/reference.fa" "${BAM_SEEK_TEST_DATA}/reference.fa.fai"
            "${BAM_SEEK_TEST_DATA}/evidence.bam" "${BAM_SEEK_TEST_DATA}/evidence.bam.bai"
            "${BAM_SEEK_TEST_DATA}/evidence_reference.fa" "${BAM_SEEK_TEST_DATA}/evidence_reference.fa.fai")
        add_executable(bam_seek_evidence_tests tests/test_evidence_engine.cpp)
        add_dependencies(bam_seek_evidence_tests bam_seek_test_bam bam_seek_jak2_bams bam_seek_qc_fail_bam)
        target_compile_definitions(bam_seek_evidence_tests PRIVATE
            BAM_SEEK_TEST_BAM="${BAM_SEEK_TEST_DATA}/reads.bam"
            BAM_SEEK_TEST_REFERENCE="${BAM_SEEK_TEST_DATA}/reference.fa"
            BAM_SEEK_QC_BAM="${BAM_SEEK_TEST_DATA}/qc_fail.bam"
            BAM_SEEK_EVIDENCE_BAM="${BAM_SEEK_TEST_DATA}/evidence.bam"
            BAM_SEEK_EVIDENCE_REFERENCE="${BAM_SEEK_TEST_DATA}/evidence_reference.fa"
            BAM_SEEK_JAK2_NEGATIVE_BAM="${BAM_SEEK_JAK2_DIR}/jak2_negative_120x.bam"
            BAM_SEEK_JAK2_25PCT_BAM="${BAM_SEEK_JAK2_DIR}/jak2_v617f_25pct_150x.bam"
            BAM_SEEK_JAK2_28PCT_BAM="${BAM_SEEK_JAK2_DIR}/jak2_v617f_28pct_180x.bam"
        )
        target_link_libraries(bam_seek_evidence_tests PRIVATE bamseek::core)
        add_test(NAME bam_seek_evidence_tests COMMAND bam_seek_evidence_tests)
    endif()
endif()
