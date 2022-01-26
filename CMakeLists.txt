cmake_minimum_required(VERSION 3.1)
project(AthenaSG)
set(PROJECT_NAME AthenaSG)

set(CMAKE_CXX_STANDARD 11)

add_executable(${PROJECT_NAME} "")

# options to tweak
set(TURN_ON_MPI ON)

include(src/dependencies.cmake)
include(src/CMakeLists.txt)
message(STATUS "Assuming architecture: " ${CMAKE_HOST_SYSTEM_PROCESSOR})

# add MacPorts gcc header path
if (APPLE)
    #target_include_directories(${PROJECT_NAME} PUBLIC /opt/local/include/gcc)
    target_include_directories(${PROJECT_NAME} PUBLIC /opt/local/include)
endif()
if (UNIX AND NOT APPLE)
    target_include_directories(${PROJECT_NAME} PUBLIC /usr/include)
    link_directories(/usr/lib /usr/lib/${CMAKE_HOST_SYSTEM_PROCESSOR}-linux-gnu /lib/${CMAKE_HOST_SYSTEM_PROCESSOR}-linux-gnu)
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


get_property(inc_dirs TARGET ${PROJECT_NAME} PROPERTY INCLUDE_DIRECTORIES)
foreach(dir ${inc_dirs})
    message(STATUS "inc. dir.='${dir}'")
endforeach()