add_library(smflow_runtime INTERFACE)
add_library(smflow::runtime ALIAS smflow_runtime)
# Both public convenience targets expose the complete header-only C++ API.
add_library(smflow::core ALIAS smflow_runtime)
add_library(smflow::gpu ALIAS smflow_runtime)
target_include_directories(smflow_runtime INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include>)
target_link_libraries(smflow_runtime INTERFACE smflow::compiler)
if(CMAKE_DL_LIBS)
  target_link_libraries(smflow_runtime INTERFACE ${CMAKE_DL_LIBS})
endif()
