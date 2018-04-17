target_sources(${PROJECT_NAME}
        PUBLIC
        "${CMAKE_CURRENT_LIST_DIR}/ath_fft.c"
        "${CMAKE_CURRENT_LIST_DIR}/factor.c"
        "${CMAKE_CURRENT_LIST_DIR}/fft_2d.c"
        "${CMAKE_CURRENT_LIST_DIR}/fft_2d.h"
        "${CMAKE_CURRENT_LIST_DIR}/fft_3d.c"
        "${CMAKE_CURRENT_LIST_DIR}/fft_3d.h"
        "${CMAKE_CURRENT_LIST_DIR}/pack_2d.c"
        "${CMAKE_CURRENT_LIST_DIR}/pack_2d.h"
        "${CMAKE_CURRENT_LIST_DIR}/pack_3d.c"
        "${CMAKE_CURRENT_LIST_DIR}/pack_3d.h"
        "${CMAKE_CURRENT_LIST_DIR}/prototypes.h"
        "${CMAKE_CURRENT_LIST_DIR}/remap_2d.c"
        "${CMAKE_CURRENT_LIST_DIR}/remap_2d.h"
        "${CMAKE_CURRENT_LIST_DIR}/remap_3d.c"
        "${CMAKE_CURRENT_LIST_DIR}/remap_3d.h"
        )


# Add FFTW3 support
if (APPLE)
    target_include_directories(${PROJECT_NAME} PUBLIC /Users/rixin/Public/Program_Files/local/include)
    target_link_libraries(${PROJECT_NAME} PUBLIC /Users/rixin/Public/Program_Files/local/lib/libfftw3.dylib)
endif()
if (UNIX AND NOT APPLE)
    target_include_directories(${PROJECT_NAME} PUBLIC /usr/include)
    target_link_libraries(${PROJECT_NAME} PUBLIC /usr/lib/x86_64-linux-gnu/libfftw3.so)
endif()
set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -lfftw3")