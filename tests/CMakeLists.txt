add_custom_target(ViennaPS_Tests ALL)

if(WIN32)
  set(CMAKE_RUNTIME_OUTPUT_DIRECTORY $<1:${PROJECT_BINARY_DIR}/tests>)
  viennacore_setup_embree_env(ViennaPS_Tests ${CMAKE_RUNTIME_OUTPUT_DIRECTORY})
  viennacore_setup_vtk_env(ViennaPS_Tests ${CMAKE_RUNTIME_OUTPUT_DIRECTORY})
  viennacore_setup_tbb_env(ViennaPS_Tests ${CMAKE_RUNTIME_OUTPUT_DIRECTORY})

  # MFEM can be built with MPI (MFEM_USE_MPI), in which case its runtime needs
  # msmpi.dll. The vcpkg toolchain stages runtime DLLs (applocal), but a
  # prefix-path configure does not, and MFEM-linked tests then abort at load
  # with 0xc0000135 (STATUS_DLL_NOT_FOUND). Stage it explicitly when its
  # path is known, and say so loudly when it is missing.
  set(VIENNAPS_MSMPI_DLL "" CACHE FILEPATH
      "Path to msmpi.dll staged next to the test executables (optional)")
  if(NOT VIENNAPS_MSMPI_DLL)
    find_file(_viennaps_msmpi_dll
      NAMES msmpi.dll
      HINTS "C:/Program Files/Microsoft MPI/Bin"
            "C:/Program Files (x86)/Microsoft MPI/Bin"
            "${CMAKE_CURRENT_LIST_DIR}/../build/tests")
    if(_viennaps_msmpi_dll)
      set(VIENNAPS_MSMPI_DLL "${_viennaps_msmpi_dll}" CACHE FILEPATH
          "Path to msmpi.dll staged next to the test executables (optional)"
          FORCE)
    endif()
  endif()
  if(VIENNAPS_MSMPI_DLL AND EXISTS "${VIENNAPS_MSMPI_DLL}")
    message(STATUS "[ViennaPS] Staging msmpi.dll for the test executables")
    add_custom_command(
      TARGET ViennaPS_Tests
      POST_BUILD
      COMMAND ${CMAKE_COMMAND} -E copy_if_different "${VIENNAPS_MSMPI_DLL}"
              "${PROJECT_BINARY_DIR}/tests")
  elseif(MFEM_USE_MPI)
    message(
      WARNING
        "[ViennaPS] MFEM is MPI-enabled but msmpi.dll was not found; MFEM-linked tests will abort with 0xc0000135. Pass -DVIENNAPS_MSMPI_DLL=<path/to/msmpi.dll> to stage it.")
  endif()
endif()

viennacore_add_subdirs(${CMAKE_CURRENT_LIST_DIR})
