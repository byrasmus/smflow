add_library(smflow_compiler INTERFACE)
add_library(smflow::compiler ALIAS smflow_compiler)
target_include_directories(smflow_compiler INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include>)
target_link_libraries(smflow_compiler INTERFACE smflow::numerics)
