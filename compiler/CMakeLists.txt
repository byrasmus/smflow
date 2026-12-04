add_library(smkov_compiler INTERFACE)
add_library(smkov::compiler ALIAS smkov_compiler)
target_include_directories(smkov_compiler INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include>)
target_link_libraries(smkov_compiler INTERFACE smkov::numerics)
