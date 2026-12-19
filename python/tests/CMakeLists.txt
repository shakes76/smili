#
# CTest integration for PySMILI Python bindings.
#

# Helper to configure runtime environment safely across Windows/Linux/macOS
# without splitting ';' inside Windows PATH or emitting empty LD_LIBRARY_PATH entries.
function(_pysmili_set_test_env _test_name _use_offscreen _use_xvfb_gl)
    if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.22)
        set(_env_mods
            "PYTHONPATH=path_list_prepend:${PROJECT_BINARY_DIR}/python"
        )
        if(WIN32)
            list(APPEND _env_mods "PATH=path_list_prepend:$<TARGET_FILE_DIR:milx-Qt>")
        else()
            list(APPEND _env_mods "LD_LIBRARY_PATH=path_list_prepend:${PROJECT_BINARY_DIR}/lib")
        endif()
        if(_use_offscreen)
            list(APPEND _env_mods "QT_QPA_PLATFORM=set:offscreen")
        elseif(_use_xvfb_gl)
            list(APPEND _env_mods "QT_QPA_PLATFORM=set:xcb" "LIBGL_ALWAYS_SOFTWARE=set:1")
        endif()
        set_tests_properties(${_test_name} PROPERTIES ENVIRONMENT_MODIFICATION "${_env_mods}")
    else()
        set(_env_list "PYTHONPATH=${PROJECT_BINARY_DIR}/python")
        if(WIN32)
            string(REPLACE ";" "\\;" _escaped_path "$ENV{PATH}")
            list(APPEND _env_list "PATH=$<TARGET_FILE_DIR:milx-Qt>\\;${_escaped_path}")
        elseif(DEFINED ENV{LD_LIBRARY_PATH} AND NOT "$ENV{LD_LIBRARY_PATH}" STREQUAL "")
            list(APPEND _env_list "LD_LIBRARY_PATH=${PROJECT_BINARY_DIR}/lib:$ENV{LD_LIBRARY_PATH}")
        else()
            list(APPEND _env_list "LD_LIBRARY_PATH=${PROJECT_BINARY_DIR}/lib")
        endif()
        if(_use_offscreen)
            list(APPEND _env_list "QT_QPA_PLATFORM=offscreen")
        elseif(_use_xvfb_gl)
            list(APPEND _env_list "QT_QPA_PLATFORM=xcb" "LIBGL_ALWAYS_SOFTWARE=1")
        endif()
        set_tests_properties(${_test_name} PROPERTIES ENVIRONMENT "${_env_list}")
    endif()
endfunction()

# Zero-dependency import & ABI smoke test (always registered when PYTHON_BINDINGS & BUILD_TESTS)
add_test(
    NAME py_smili_smoke
    COMMAND "${Python3_EXECUTABLE}" -c
        "import PySMILI; from PySide6.QtWidgets import QWidget; assert issubclass(PySMILI.milxQtImage, QWidget); print('PySMILI smoke OK:', len(PySMILI.__all__), 'exports')"
)
_pysmili_set_test_env(py_smili_smoke TRUE FALSE)
set_tests_properties(py_smili_smoke PROPERTIES TIMEOUT 60 LABELS "python;smoke")

# Probe pytest availability for the full synthetic test suite
execute_process(
    COMMAND "${Python3_EXECUTABLE}" -c "import pytest, numpy"
    RESULT_VARIABLE _pysmili_pytest_rc
    OUTPUT_QUIET
    ERROR_QUIET
)

if(_pysmili_pytest_rc EQUAL 0)
    # Tier 1: Headless unit & bridge tests (run under QT_QPA_PLATFORM=offscreen everywhere)
    add_test(
        NAME py_smili_unit
        COMMAND "${Python3_EXECUTABLE}" -m pytest -v -m "not opengl" "${CMAKE_CURRENT_SOURCE_DIR}"
    )
    _pysmili_set_test_env(py_smili_unit TRUE FALSE)
    set_tests_properties(py_smili_unit PROPERTIES TIMEOUT 120 LABELS "python;unit")

    # Tier 2: OpenGL 3.2 Core / QVTKOpenGLNativeWidget GUI & MDI lifecycle tests
    if(UNIX AND NOT APPLE)
        find_program(_XVFB_RUN xvfb-run)
        if(_XVFB_RUN)
            add_test(
                NAME py_smili_gui_opengl
                COMMAND "${_XVFB_RUN}" -a -s "-screen 0 1280x1024x24"
                    "${Python3_EXECUTABLE}" -m pytest -v -m opengl "${CMAKE_CURRENT_SOURCE_DIR}"
            )
            _pysmili_set_test_env(py_smili_gui_opengl FALSE TRUE)
        else()
            message(STATUS "PySMILI: xvfb-run not found; registering py_smili_gui_opengl without virtual X server.")
            add_test(
                NAME py_smili_gui_opengl
                COMMAND "${Python3_EXECUTABLE}" -m pytest -v -m opengl "${CMAKE_CURRENT_SOURCE_DIR}"
            )
            _pysmili_set_test_env(py_smili_gui_opengl FALSE FALSE)
        endif()
    else()
        add_test(
            NAME py_smili_gui_opengl
            COMMAND "${Python3_EXECUTABLE}" -m pytest -v -m opengl "${CMAKE_CURRENT_SOURCE_DIR}"
        )
        _pysmili_set_test_env(py_smili_gui_opengl FALSE FALSE)
    endif()
    set_tests_properties(py_smili_gui_opengl PROPERTIES TIMEOUT 120 LABELS "python;opengl;gui")
else()
    message(STATUS "PySMILI: pytest or numpy not found for ${Python3_EXECUTABLE}; skipping pytest CTest targets.")
endif()
