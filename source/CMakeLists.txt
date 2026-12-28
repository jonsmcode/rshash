add_executable (rshash main.cpp locate.cpp lookup.cpp build.cpp io.cpp)
target_compile_options(rshash PRIVATE -O3 -march=native -falign-loops=64 -Wno-interference-size)
target_include_directories(rshash PRIVATE ${CMAKE_SOURCE_DIR}/sux)
target_compile_definitions(rshash PRIVATE PARSEARCH)
# target_include_directories(rshash PRIVATE ${CMAKE_SOURCE_DIR}/lib/gtl)
include(FetchContent)
FetchContent_Declare(
    gtl
    GIT_REPOSITORY https://github.com/greg7mdp/gtl.git
    GIT_TAG        v1.2.0 # adjust tag/branch/commit as needed
)
FetchContent_MakeAvailable(gtl)
target_link_libraries(rshash PRIVATE seqan3::seqan3 sharg::sharg gtl)

option(RSHASH_VECTOR_LISTS "locate: unpack eight entries of a position list at once (see iterate_entries)" OFF)
if(RSHASH_VECTOR_LISTS)
    target_compile_definitions(rshash PRIVATE RSHASH_VECTOR_LISTS)
endif()
