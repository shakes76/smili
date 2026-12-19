#
# This file is part of SMILI.
#
# Shiboken6 C++ extension (_pysmili) bundled inside the PySMILI Python package.
# Direct VTK data-class wrapping is intentionally dropped in favor of fast
# QByteArray/NumPy bridges and an optional pointer-address bridge for native vtkmodules.

# Generated .cpp wrapper files emitted by shiboken6 for package "_pysmili"
set(PySMILI_GENERATED_SRC
    ${CMAKE_CURRENT_BINARY_DIR}/${PYTHON_EXTENSION_TARGET}/qvtkopenglnativewidget_wrapper.cpp
    ${CMAKE_CURRENT_BINARY_DIR}/${PYTHON_EXTENSION_TARGET}/milxqtwindow_wrapper.cpp
    ${CMAKE_CURRENT_BINARY_DIR}/${PYTHON_EXTENSION_TARGET}/milxqtrenderwindow_wrapper.cpp
    ${CMAKE_CURRENT_BINARY_DIR}/${PYTHON_EXTENSION_TARGET}/milxqtmodel_wrapper.cpp
    ${CMAKE_CURRENT_BINARY_DIR}/${PYTHON_EXTENSION_TARGET}/milxqtimage_wrapper.cpp
    ${CMAKE_CURRENT_BINARY_DIR}/${PYTHON_EXTENSION_TARGET}/milxqtfile_wrapper.cpp
    ${CMAKE_CURRENT_BINARY_DIR}/${PYTHON_EXTENSION_TARGET}/milxqtplot_wrapper.cpp
    ${CMAKE_CURRENT_BINARY_DIR}/${PYTHON_EXTENSION_TARGET}/milxqtmain_wrapper.cpp
    ${CMAKE_CURRENT_BINARY_DIR}/${PYTHON_EXTENSION_TARGET}/${PYTHON_EXTENSION_TARGET}_module_wrapper.cpp
)

# Collect include directories needed by shiboken6's Clang parser.
set(_shiboken_include_dirs
    ${MILXQT_INCLUDE_DIRS}
    ${SMILI_INCLUDE_DIRS}
    ${ZLIB_INCLUDES}
    ${ITK_INCLUDE_DIRS}
    ${VTK_INCLUDE_DIRS}
    "${PROJECT_BINARY_DIR}/src/Qt"
)
# Also capture VTK install/build include dirs (VTK 9.7 uses FILE_SET HEADERS, so
# VTK_INCLUDE_DIRS may be empty on installed Linux packages).
if(VTK_PREFIX_PATH AND EXISTS "${VTK_PREFIX_PATH}/include/vtk")
    list(APPEND _shiboken_include_dirs "${VTK_PREFIX_PATH}/include/vtk")
endif()
if(USE_VTK)
    foreach(_vtk_tgt
        VTK::CommonCore
        VTK::CommonDataModel
        VTK::CommonExecutionModel
        VTK::CommonMath
        VTK::CommonTransforms
        VTK::RenderingCore
        VTK::RenderingOpenGL2
        VTK::RenderingAnnotation
        VTK::RenderingContextOpenGL2
        VTK::ChartsCore
        VTK::ViewsContext2D
        VTK::GUISupportQt
        VTK::InteractionStyle
        VTK::InteractionWidgets
        VTK::IOImage
        VTK::IOXML
        VTK::FiltersCore
        VTK::FiltersGeneral
        VTK::FiltersModeling
        VTK::ImagingCore)
        if(TARGET ${_vtk_tgt})
            get_target_property(_tgt_inc ${_vtk_tgt} INTERFACE_INCLUDE_DIRECTORIES)
            if(_tgt_inc)
                list(APPEND _shiboken_include_dirs ${_tgt_inc})
            endif()
        endif()
    endforeach()
endif()

# Deduplicate static paths and handle generator expressions cleanly.
# shiboken6 expects ':' on POSIX and ';' on Windows for --include-paths, with NO embedded quotes.
set(_shiboken_static_dirs "")
foreach(_dir IN LISTS _shiboken_include_dirs)
    if(NOT _dir MATCHES "\\$<" AND EXISTS "${_dir}")
        list(APPEND _shiboken_static_dirs "${_dir}")
    endif()
endforeach()
# Fallback: locate vtkVersionMacros.h directly if VTK build-tree uses per-module dirs.
if(USE_VTK)
    find_path(_SMILI_VTK_VER_INC vtkVersionMacros.h
        HINTS ${VTK_INCLUDE_DIRS} "${VTK_PREFIX_PATH}/include/vtk" "${VTK_DIR}/include/vtk"
        PATH_SUFFIXES vtk
    )
    if(_SMILI_VTK_VER_INC)
        list(APPEND _shiboken_static_dirs "${_SMILI_VTK_VER_INC}")
    endif()
endif()
list(REMOVE_DUPLICATES _shiboken_static_dirs)

if(WIN32)
    set(_shiboken_sep "\\;")
else()
    set(_shiboken_sep ":")
endif()

# Pass each static include directory as its own -I flag to avoid ';' list-splitting on Windows.
set(_shiboken_extra_opts "-std=c++17")
foreach(_dir IN LISTS _shiboken_static_dirs)
    list(APPEND _shiboken_extra_opts "-I${_dir}")
endforeach()

# Forward target-level VTK include dirs (supports Windows VTK 9.6 build trees with per-module dirs).
set(_vtk_shiboken_targets
    VTK::CommonCore
    VTK::CommonDataModel
    VTK::CommonExecutionModel
    VTK::CommonMath
    VTK::CommonTransforms
    VTK::RenderingCore
    VTK::RenderingOpenGL2
    VTK::RenderingAnnotation
    VTK::RenderingContextOpenGL2
    VTK::ChartsCore
    VTK::ViewsContext2D
    VTK::GUISupportQt
    VTK::InteractionStyle
    VTK::InteractionWidgets
    VTK::IOImage
    VTK::IOXML
    VTK::FiltersCore
    VTK::FiltersGeneral
    VTK::FiltersModeling
    VTK::ImagingCore
)
foreach(_vtk_tgt IN LISTS _vtk_shiboken_targets)
    if(TARGET ${_vtk_tgt})
        list(APPEND _shiboken_extra_opts
            "--include-paths=$<JOIN:$<REMOVE_DUPLICATES:$<TARGET_PROPERTY:${_vtk_tgt},INTERFACE_INCLUDE_DIRECTORIES>>,${_shiboken_sep}>"
        )
    endif()
endforeach()

if(TARGET Eigen3::Eigen)
    list(APPEND _shiboken_extra_opts
        "--include-paths=$<JOIN:$<REMOVE_DUPLICATES:$<TARGET_PROPERTY:Eigen3::Eigen,INTERFACE_INCLUDE_DIRECTORIES>>,${_shiboken_sep}>"
    )
elseif(USE_ITK)
    find_path(_SMILI_EIGEN3_INC Eigen/Eigenvalues
        HINTS /usr/include/eigen3 /usr/local/include/eigen3
        PATH_SUFFIXES eigen3
    )
    if(_SMILI_EIGEN3_INC)
        list(APPEND _shiboken_extra_opts "-I${_SMILI_EIGEN3_INC}")
    endif()
endif()
if(TARGET ITKCommon)
    list(APPEND _shiboken_extra_opts
        "--include-paths=$<JOIN:$<REMOVE_DUPLICATES:$<TARGET_PROPERTY:ITKCommon,INTERFACE_INCLUDE_DIRECTORIES>>,${_shiboken_sep}>"
    )
endif()

shiboken_generator_create_binding(
    EXTENSION_TARGET ${PYTHON_EXTENSION_TARGET}
    GENERATED_SOURCES ${PySMILI_GENERATED_SRC}
    HEADERS "${CMAKE_CURRENT_SOURCE_DIR}/smili_global.h"
    TYPESYSTEM_FILE "${CMAKE_CURRENT_SOURCE_DIR}/typesystem_pyside6_smili.xml"
    LIBRARY_TARGET milx-Qt
    QT_MODULES Core Gui Widgets OpenGL OpenGLWidgets WebEngineWidgets WebEngineCore
    SHIBOKEN_EXTRA_OPTIONS ${_shiboken_extra_opts}
)

# Ensure _pysmili compiles with the same include dirs and definitions as milx-Qt
# (milx-Qt exports PUBLIC include dirs and VTK_MAJOR_VERSION/ITK_VERSION_MAJOR/ITK_REVIEW).
# Override root CMAKE_LIBRARY_OUTPUT_DIRECTORY so _pysmili lands inside build/python/PySMILI/
# right alongside __init__.py.
set_target_properties(${PYTHON_EXTENSION_TARGET} PROPERTIES
    LIBRARY_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
)

# Handle multi-config generators (e.g. Visual Studio on Windows)
foreach(_cfg Debug Release RelWithDebInfo MinSizeRel)
    string(TOUPPER "${_cfg}" _cfg_upper)
    set_target_properties(${PYTHON_EXTENSION_TARGET} PROPERTIES
        LIBRARY_OUTPUT_DIRECTORY_${_cfg_upper} "${CMAKE_CURRENT_BINARY_DIR}"
        RUNTIME_OUTPUT_DIRECTORY_${_cfg_upper} "${CMAKE_CURRENT_BINARY_DIR}"
    )
endforeach()

# Configure package files into the build tree so PYTHONPATH=<build>/python works immediately.
configure_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/__init__.py.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/__init__.py"
    @ONLY
)

if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/numpy_bridge.py")
    configure_file(
        "${CMAKE_CURRENT_SOURCE_DIR}/numpy_bridge.py"
        "${CMAKE_CURRENT_BINARY_DIR}/numpy_bridge.py"
        COPYONLY
    )
endif()

# Install rules
message(STATUS "PySMILI install prefix: ${${PROJECT_NAME}_PYTHON_BINDINGS_INSTALL_PREFIX}")

install(
    FILES "${CMAKE_CURRENT_BINARY_DIR}/__init__.py"
    DESTINATION "${${PROJECT_NAME}_PYTHON_BINDINGS_INSTALL_PREFIX}"
)

if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/numpy_bridge.py")
    install(
        FILES "${CMAKE_CURRENT_BINARY_DIR}/numpy_bridge.py"
        DESTINATION "${${PROJECT_NAME}_PYTHON_BINDINGS_INSTALL_PREFIX}"
    )
endif()

install(
    TARGETS ${PYTHON_EXTENSION_TARGET}
    LIBRARY DESTINATION "${${PROJECT_NAME}_PYTHON_BINDINGS_INSTALL_PREFIX}"
    RUNTIME DESTINATION "${${PROJECT_NAME}_PYTHON_BINDINGS_INSTALL_PREFIX}"
)

if(WIN32)
    install(
        FILES
            $<TARGET_FILE:milx-SMILI>
            $<TARGET_FILE:milx-Qt>
            $<TARGET_FILE:vtk-ext>
        DESTINATION "${${PROJECT_NAME}_PYTHON_BINDINGS_INSTALL_PREFIX}"
    )
    if(MSVC)
        include(Windeployqt)
        windeployqt(${PYTHON_EXTENSION_TARGET} "${${PROJECT_NAME}_PYTHON_BINDINGS_INSTALL_PREFIX}")
    endif()
endif()
