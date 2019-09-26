if (TURN_ON_MPI)

    #####################
    ## Add MPI support ##
    #####################

    if (APPLE)
        set(MPI_CXX_COMPILER /opt/local/bin/mpicxx-mpich-clang80)
        set(MPI_C_COMPILER /opt/local/bin/mpicc-mpich-clang80)
    endif()

    find_package(MPI REQUIRED)

    if (MPI_C_FOUND)
        set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${MPI_C_LINK_FLAGS} -DMPICH_SKIP_MPICXX -DOMPI_SKIP_MPICXX")
        target_include_directories(${PROJECT_NAME} PUBLIC ${MPI_C_INCLUDE_PATH})
        target_link_libraries(${PROJECT_NAME} PUBLIC ${MPI_C_LIBRARIES})
    endif()

    # Although the official document says MPI_CXX_SKIP_MPICXX "Add some definitions that will disable the MPI-2 C++ bindings.
    # Currently supported are MPICH, Open MPI, Platform MPI and derivatives thereof, for example MVAPICH or Intel MPI.",
    # it does not work at least for MPICH-3.2.1.
    # It seems to work for openmpi-3.0.0 but my program does not compile due to undefined MPI::XXXX symbols.
    #set(MPI_CXX_SKIP_MPICXX TRUE CACHE BOOL "disable mpicxx")

endif ()
