add_library(smflow_c SHARED src/c_api.cpp)
target_link_libraries(smflow_c PRIVATE smflow::runtime)
target_include_directories(smflow_c PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include>)
target_compile_definitions(smflow_c PRIVATE SMFLOW_C_API_BUILD)
set_target_properties(smflow_c PROPERTIES
  CXX_VISIBILITY_PRESET hidden
  VISIBILITY_INLINES_HIDDEN ON
  RUNTIME_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}")
