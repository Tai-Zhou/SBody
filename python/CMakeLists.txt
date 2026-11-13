if(WITH_PYTHON)
    set(SBODY_PYTHON_EXECUTABLE "${PROJECT_SOURCE_DIR}/.venv/bin/python" CACHE FILEPATH
        "Python interpreter used to build the SBody Python bindings")
    if(NOT EXISTS "${SBODY_PYTHON_EXECUTABLE}")
        message(FATAL_ERROR "Python interpreter not found: ${SBODY_PYTHON_EXECUTABLE}")
    endif()
    set(Python3_EXECUTABLE "${SBODY_PYTHON_EXECUTABLE}")

    find_package(Python3 3.14...<4 REQUIRED COMPONENTS Interpreter Development)

    execute_process(
        COMMAND "${Python3_EXECUTABLE}" -m pybind11 --cmakedir
        OUTPUT_VARIABLE PYBIND11_CMAKE_DIR
        OUTPUT_STRIP_TRAILING_WHITESPACE
        RESULT_VARIABLE PYBIND11_CMAKE_DIR_RESULT
    )
    if(NOT PYBIND11_CMAKE_DIR_RESULT EQUAL 0)
        message(FATAL_ERROR "pybind11 is not installed in ${Python3_EXECUTABLE}")
    endif()

    set(pybind11_DIR "${PYBIND11_CMAKE_DIR}")
    find_package(pybind11 3.0 CONFIG REQUIRED)

    pybind11_add_module(sbopy MODULE sbopy.cpp disk.cpp hotspot.cpp shadow.cpp star.cpp trace.cpp)
    target_include_directories(sbopy PUBLIC ${PROJECT_SOURCE_DIR}/include ${indicators_SOURCE_DIR}/include ${Python3_INCLUDE_DIRS})
    target_link_libraries(sbopy PUBLIC sbody_static ${OPTIONAL_LIBS})
endif()
