cmake_minimum_required(VERSION 3.1)
project(AthenaSG)
set(PROJECT_NAME AthenaSG)

set(CMAKE_CXX_STANDARD 11)

add_executable(${PROJECT_NAME} "")

# options to tweak
set(TURN_ON_MPI ON)

include(src/dependencies.cmake)
include(src/CMakeLists.txt)

# add MacPorts gcc header path
if (APPLE)
    target_include_directories(${PROJECT_NAME} PUBLIC /opt/local/include/gcc7)
endif()
if (UNIX AND NOT APPLE)
    target_include_directories(${PROJECT_NAME} PUBLIC /usr/include)
    link_directories(/usr/lib/x86_64-linux-gnu /lib/x86_64-linux-gnu)
    target_link_libraries(${PROJECT_NAME} PUBLIC m)
endif()

set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -m64")

if (TURN_ON_MPI)
    target_compile_options(${PROJECT_NAME} PUBLIC -Wall -DMPI_PARALLEL -O3 -DNDEBUG)
else ()
    target_compile_options(${PROJECT_NAME} PUBLIC -Wall)# -O3 -DNDEBUG)
endif ()

# make compilation more verbose
set(CMAKE_VERBOSE_MAKEFILE ON)
message(STATUS "CMAKE_CXX_FLAGS contains: " ${CMAKE_CXX_FLAGS})