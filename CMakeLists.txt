cmake_minimum_required(VERSION 3.20)
project(alignment LANGUAGES CXX)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

include(FetchContent)

FetchContent_Declare(
    seqan3
    GIT_REPOSITORY https://github.com/seqan/seqan3.git
    GIT_TAG 3.4.2
    GIT_SHALLOW TRUE
)

FetchContent_MakeAvailable(seqan3)

add_executable(aligner PP1.cpp)
target_compile_features(aligner PRIVATE cxx_std_20)
target_link_libraries(aligner PRIVATE seqan3::seqan3)

add_executable(suboptimal PP2.cpp)
target_compile_features(suboptimal PRIVATE cxx_std_20)

add_executable(transcripts PP10.cpp)
target_compile_features(transcripts PRIVATE cxx_std_20)
target_link_libraries(transcripts PRIVATE seqan3::seqan3)

add_executable(debruijn PP8.cpp)
target_compile_features(debruijn PRIVATE cxx_std_20)