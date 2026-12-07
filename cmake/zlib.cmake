cmake_minimum_required(VERSION 3.10)

# Nothing else in this build brings a deflate implementation along: the HDF5 we compile is
# configured without external I/O filters (its libhdf5.settings reports an empty filter list and
# libhdf5.a has no undefined zlib symbols), and CBFlib is not linked at all. So zlib is downloaded
# and built statically here, the same way as HDF5, which keeps the executables depending on nothing
# but the system C++ runtime.
function(DownloadZlibFor targetName)
    message(STATUS "zlib will be downloaded and compiled statically")
    set(ZLIB_PREFIX ${CMAKE_BINARY_DIR}/zlib)
    set(ZLIB_INSTALL_DIR ${ZLIB_PREFIX}/install)
    include(ExternalProject)

    # zlib's own CMake builds both a shared and a static target and installs both regardless of
    # BUILD_SHARED_LIBS; we simply pick the static one below and ignore the shared one.
    if (MSVC)
        if (CMAKE_BUILD_TYPE MATCHES Debug)
            set(lib_z_name zlibstaticd${CMAKE_STATIC_LIBRARY_SUFFIX})
        else ()
            set(lib_z_name zlibstatic${CMAKE_STATIC_LIBRARY_SUFFIX})
        endif ()
    else ()
        set(lib_z_name ${CMAKE_STATIC_LIBRARY_PREFIX}z${CMAKE_STATIC_LIBRARY_SUFFIX})
    endif ()
    set(lib_z_path ${ZLIB_INSTALL_DIR}/lib/${lib_z_name})

    ExternalProject_Add(
            download_zlib
            URL https://zlib.net/fossils/zlib-1.3.1.tar.gz
            URL_MD5 9855b6d802d7fe5b7bd5b196a2271655
            DOWNLOAD_EXTRACT_TIMESTAMP TRUE
            PREFIX ${ZLIB_PREFIX}
            CMAKE_ARGS
                "-DCMAKE_INSTALL_PREFIX=${ZLIB_INSTALL_DIR}"
                "-DCMAKE_INSTALL_LIBDIR=lib"
                "-DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}"
                "-DZLIB_BUILD_EXAMPLES=OFF"
                # zlib 1.3.1 still declares cmake_minimum_required(VERSION 3.5), which CMake 4
                # refuses outright. Same workaround as the one CBFlib needs.
                "-DCMAKE_POLICY_VERSION_MINIMUM=3.10"
                ${ARCH_CMAKE_ARG}
            # Named explicitly so Ninja knows this file is produced by the external build rather
            # than expected to exist up front.
            BUILD_BYPRODUCTS ${lib_z_path}
    )

    add_library(zlib_local STATIC IMPORTED GLOBAL)
    add_dependencies(zlib_local download_zlib)
    set_target_properties(zlib_local PROPERTIES IMPORTED_LOCATION ${lib_z_path})
    # The include directory only appears once zlib is installed, but CMake insists it exist at
    # configure time.
    file(MAKE_DIRECTORY ${ZLIB_INSTALL_DIR}/include)
    target_include_directories(zlib_local INTERFACE ${ZLIB_INSTALL_DIR}/include)

    add_dependencies(${targetName} download_zlib)
    target_include_directories(${targetName} PUBLIC ${ZLIB_INSTALL_DIR}/include)
    target_link_libraries(${targetName} zlib_local)
endfunction()
