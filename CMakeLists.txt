cmake_minimum_required(VERSION 3.16)
project(HodoscopeRun16240 LANGUAGES CXX)
# Match the tested version. Library patches are documented separately.
find_package(Geant4 11.4.1 EXACT REQUIRED)
include(${Geant4_USE_FILE})
find_package(Python3 REQUIRED COMPONENTS Interpreter)

# Generate the same Run 16240 model used by the standalone source builder.
set(original "${CMAKE_CURRENT_SOURCE_DIR}/models/original")
set(generated "${CMAKE_CURRENT_BINARY_DIR}/run16240-src")
set(staging "${CMAKE_CURRENT_BINARY_DIR}/CMakeFiles/run16240-staging")
file(GLOB model_files CONFIGURE_DEPENDS RELATIVE "${original}"
     "${original}/include/*.hh" "${original}/src/*.cc")
foreach(path IN LISTS model_files)
  list(APPEND model_inputs "${original}/${path}")
  list(APPEND model_outputs "${generated}/models/original/${path}")
endforeach()
set(generator "${CMAKE_CURRENT_SOURCE_DIR}/scripts/build_run16240_source.py")
set(channel_map "${generated}/RUN16240_CHANNEL_MAP.json")
add_custom_command(
  OUTPUT "${channel_map}" ${model_outputs}
  BYPRODUCTS "${generated}/CMakeLists.txt" "${generated}/run16240.patch" "${generated}/SOURCE.json"
  COMMAND "${CMAKE_COMMAND}" -E remove_directory "${staging}"
  COMMAND "${Python3_EXECUTABLE}" "${generator}" --output "${staging}"
  COMMAND "${CMAKE_COMMAND}" -E copy_directory "${staging}" "${generated}"
  COMMAND "${CMAKE_COMMAND}" -E touch "${channel_map}" ${model_outputs}
  DEPENDS ${model_inputs} "${generator}" "${CMAKE_CURRENT_SOURCE_DIR}/scripts/verify_bundle.py"
          "${CMAKE_CURRENT_SOURCE_DIR}/PAYLOAD_SHA256.json"
  COMMENT "Generating the Run 16240 telescope with a G4_Galactic world"
  VERBATIM)
add_executable(hodoscope-run16240 ${model_outputs})
target_include_directories(hodoscope-run16240 PRIVATE "${generated}/models/original/include")
target_compile_features(hodoscope-run16240 PRIVATE cxx_std_17)
target_link_libraries(hodoscope-run16240 PRIVATE ${Geant4_LIBRARIES})

# The archived models remain available by explicit target name.
foreach(model IN ITEMS original light32)
  set(sources models/${model}/src/main.cc
              models/${model}/src/DetectorConstruction.cc
              models/${model}/src/ActionInitialization.cc
              models/${model}/src/V21GeometryTolerance.cc)
  if(model STREQUAL "light32")
    list(APPEND sources models/light32/src/StraightFibres.cc)
  endif()
  add_executable(hodoscope-${model} EXCLUDE_FROM_ALL ${sources})
  target_include_directories(hodoscope-${model} PRIVATE models/${model}/include)
  target_compile_features(hodoscope-${model} PRIVATE cxx_std_17)
  target_link_libraries(hodoscope-${model} PRIVATE ${Geant4_LIBRARIES})
endforeach()

enable_testing()
add_test(NAME portable_bundle_integrity
  COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/scripts/verify_bundle.py")
