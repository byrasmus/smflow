add_library(smkov_c SHARED src/c_api.cpp)
target_link_libraries(smkov_c PRIVATE smkov::runtime)
target_include_directories(smkov_c PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include>)
target_compile_definitions(smkov_c PRIVATE SMKOV_C_API_BUILD)
set_target_properties(smkov_c PROPERTIES
  CXX_VISIBILITY_PRESET hidden
  VISIBILITY_INLINES_HIDDEN ON
  RUNTIME_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}")
