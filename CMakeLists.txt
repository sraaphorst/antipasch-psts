cmake_minimum_required(VERSION 3.21)
project(APPSTSGenerate VERSION 1.0.0 LANGUAGES C)

include(GNUInstallDirs)

option(APPSTS_STATS "Collect generation statistics" ON)
option(APPSTS_STATIC_LEX "Precompute triple lookup tables" ON)
option(APPSTS_SANITIZERS "Enable address and undefined behavior sanitizers" OFF)

add_executable(antipasch_psts
    antipasch_psts.c backtrack.c canonicity.c design_output.c labeled_count.c lexicographic.c matrix.c mitres.c stats.c)
set_target_properties(antipasch_psts PROPERTIES
    C_STANDARD 23 C_STANDARD_REQUIRED YES C_EXTENSIONS NO)
target_compile_definitions(antipasch_psts PRIVATE
    $<$<BOOL:${APPSTS_STATS}>:STATS>
    $<$<BOOL:${APPSTS_STATIC_LEX}>:STATIC_LEX>
    $<$<CONFIG:Debug>:DEBUG;ASSERTIONS>)
# sqrt and fmax (APPSTS_PROBE) live in a separate libm on Linux; macOS and
# MSVC have no separate math library.
find_library(MATH_LIBRARY m)
if(MATH_LIBRARY)
    target_link_libraries(antipasch_psts PRIVATE ${MATH_LIBRARY})
endif()
if(MSVC)
    target_compile_options(antipasch_psts PRIVATE /W4)
else()
    target_compile_options(antipasch_psts PRIVATE -Wall -Wextra -Wpedantic -Wstrict-prototypes)
endif()
if(APPSTS_SANITIZERS)
    if(CMAKE_C_COMPILER_ID MATCHES "Clang|GNU")
        target_compile_options(antipasch_psts PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
        target_link_options(antipasch_psts PRIVATE -fsanitize=address,undefined)
    else()
        message(FATAL_ERROR "APPSTS_SANITIZERS requires Clang or GCC")
    endif()
endif()

# Dedicated search for maximal anti-Pasch PSTS(16); see leave-search/README.md.
add_executable(ap16 leave-search/ap16.c)
set_target_properties(ap16 PROPERTIES C_STANDARD 23 C_STANDARD_REQUIRED YES C_EXTENSIONS NO)
if(MSVC)
    target_compile_options(ap16 PRIVATE /W4)
else()
    target_compile_options(ap16 PRIVATE -Wall -Wextra -Wpedantic -Wstrict-prototypes)
endif()

# Dedicated search for maximal anti-Pasch PSTS(17); see leave-search/README.md.
add_executable(ap17 leave-search/ap17.c)
set_target_properties(ap17 PROPERTIES C_STANDARD 23 C_STANDARD_REQUIRED YES C_EXTENSIONS NO)
if(MSVC)
    target_compile_options(ap17 PRIVATE /W4)
else()
    target_compile_options(ap17 PRIVATE -Wall -Wextra -Wpedantic -Wstrict-prototypes)
endif()

# Dedicated search for maximal anti-Pasch PSTS(18); see leave-search/README.md.
add_executable(ap18 leave-search/ap18.c)
set_target_properties(ap18 PROPERTIES C_STANDARD 23 C_STANDARD_REQUIRED YES C_EXTENSIONS NO)
if(MSVC)
    target_compile_options(ap18 PRIVATE /W4)
else()
    target_compile_options(ap18 PRIVATE -Wall -Wextra -Wpedantic -Wstrict-prototypes)
endif()

# Builds and checks the v = 18 catalogue.
add_executable(catalogue18 leave-search/catalogue18.c)
set_target_properties(catalogue18 PROPERTIES C_STANDARD 23 C_STANDARD_REQUIRED YES C_EXTENSIONS NO)
if(MSVC)
    target_compile_options(catalogue18 PRIVATE /W4)
else()
    target_compile_options(catalogue18 PRIVATE -Wall -Wextra -Wpedantic -Wstrict-prototypes)
endif()

include(CTest)
if(BUILD_TESTING)
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_FOUND)
        add_test(NAME generator_regression
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_generator.py"
                    "$<TARGET_FILE:antipasch_psts>")
        # Independent check of the v = 16 catalogue (about 90 seconds).
        add_test(NAME leave_search_catalogue
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/leave-search/catalogue.py"
                    check "${CMAKE_CURRENT_SOURCE_DIR}/leave-search/ap16-catalogue.txt")
        # The same for v = 17 (a few seconds).
        add_test(NAME leave_search_catalogue_17
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/leave-search/catalogue17.py"
                    check "${CMAKE_CURRENT_SOURCE_DIR}/leave-search/ap17-catalogue.txt")
    else()
        message(STATUS "Python3 unavailable: CLI regression test disabled")
    endif()
    # Check of the 57 v = 18 designs of cases 1 and 2 (instant).
    add_test(NAME leave_search_catalogue_18
        COMMAND sh -c "\"$1\" check < \"$2\"" sh "$<TARGET_FILE:catalogue18>"
                "${CMAKE_CURRENT_SOURCE_DIR}/leave-search/ap18-small-cases.txt")
    add_executable(test_helpers tests/test_helpers.c design_output.c labeled_count.c lexicographic.c matrix.c mitres.c)
    target_include_directories(test_helpers PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
    set_target_properties(test_helpers PROPERTIES C_STANDARD 23 C_STANDARD_REQUIRED YES C_EXTENSIONS NO)
    target_compile_definitions(test_helpers PRIVATE $<$<BOOL:${APPSTS_STATIC_LEX}>:STATIC_LEX>)
    if(APPSTS_SANITIZERS)
        target_compile_options(test_helpers PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
        target_link_options(test_helpers PRIVATE -fsanitize=address,undefined)
    endif()
    add_test(NAME helpers COMMAND test_helpers)
endif()
install(TARGETS antipasch_psts RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")
install(FILES LICENSE DESTINATION "${CMAKE_INSTALL_DATADIR}/licenses/${PROJECT_NAME}")
