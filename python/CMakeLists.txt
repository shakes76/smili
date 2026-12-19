#
# This file is part of SMILI.
#
set(PYTHON_BINDING_NAMESPACE "PySMILI")
set(PYTHON_EXTENSION_TARGET "_pysmili")

if(WIN32)
    find_package(Python3 REQUIRED COMPONENTS Interpreter Development)
else()
    find_package(Python3 REQUIRED COMPONENTS Interpreter Development.Module)
endif()

message(STATUS "PySMILI: Using Python ${Python3_EXECUTABLE} (${Python3_VERSION})")
message(STATUS "PySMILI: Python sitelib ${Python3_SITELIB}")

if(${PROJECT_NAME}_QT6)
    set(PYSIDE_MAJOR_VERSION "6")
else()
    message(FATAL_ERROR "SMILI Python bindings require Qt 6 and PySide6/Shiboken6.")
endif()

# Support pip/venv wheels on Windows & Linux while falling through cleanly to
# system CMake packages (e.g. /usr/lib/cmake/Shiboken6Tools on Arch Linux).
foreach(_pkg_cmake_dir
    "${Python3_SITELIB}/shiboken6_generator/lib/cmake"
    "${Python3_SITELIB}/shiboken6/lib/cmake"
    "${Python3_SITELIB}/PySide6/lib/cmake")
    if(EXISTS "${_pkg_cmake_dir}")
        list(APPEND CMAKE_PREFIX_PATH "${_pkg_cmake_dir}")
    endif()
endforeach()

set(Python_EXECUTABLE "${Python3_EXECUTABLE}") # Used by Shiboken6ToolsConfig.cmake
find_package(Shiboken6Tools CONFIG REQUIRED)

# Workaround for distro-packaged Shiboken6 (e.g. Arch Linux) built with CMAKE_BUILD_TYPE=None:
# Shiboken6ToolsMacros.cmake only checks IMPORTED_LOCATION_RELEASE / _DEBUG.
if(TARGET Shiboken6::shiboken6)
    get_target_property(_sb_rel Shiboken6::shiboken6 IMPORTED_LOCATION_RELEASE)
    get_target_property(_sb_dbg Shiboken6::shiboken6 IMPORTED_LOCATION_DEBUG)
    if(NOT _sb_rel AND NOT _sb_dbg)
        get_target_property(_sb_none Shiboken6::shiboken6 IMPORTED_LOCATION_NONE)
        if(_sb_none)
            set_target_properties(Shiboken6::shiboken6 PROPERTIES
                IMPORTED_LOCATION_RELEASE "${_sb_none}"
            )
        endif()
    endif()
endif()

# Install directly into <site-packages>/PySMILI (no duplicated pythonX.Y/ prefix).
file(TO_CMAKE_PATH "${Python3_SITELIB}/${PYTHON_BINDING_NAMESPACE}" _default_py_install_prefix)
if(NOT ${PROJECT_NAME}_PYTHON_BINDINGS_INSTALL_PREFIX)
    set(${PROJECT_NAME}_PYTHON_BINDINGS_INSTALL_PREFIX
        "${_default_py_install_prefix}"
        CACHE FILEPATH "Custom path to install Python bindings."
    )
endif()

# Preserve build-tree RPATH so importing from build/python resolves libmilx-Qt.so,
# and set relocatable install RPATHs.
set(CMAKE_SKIP_BUILD_RPATH FALSE)
set(CMAKE_BUILD_WITH_INSTALL_RPATH FALSE)
if(APPLE)
    set(CMAKE_INSTALL_RPATH "@loader_path;@loader_path/..")
elseif(UNIX)
    set(CMAKE_INSTALL_RPATH "$ORIGIN;$ORIGIN/..;${CMAKE_INSTALL_PREFIX}/lib")
endif()
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)

add_subdirectory(PySMILI)

if(BUILD_TESTS AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tests/CMakeLists.txt")
    add_subdirectory(tests)
endif()
