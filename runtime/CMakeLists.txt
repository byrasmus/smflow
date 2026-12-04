add_library(smkov_runtime INTERFACE)
add_library(smkov::runtime ALIAS smkov_runtime)
# Both public convenience targets expose the complete header-only C++ API.
add_library(smkov::core ALIAS smkov_runtime)
add_library(smkov::gpu ALIAS smkov_runtime)
target_include_directories(smkov_runtime INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include>)
target_link_libraries(smkov_runtime INTERFACE smkov::compiler)
if(CMAKE_DL_LIBS)
  target_link_libraries(smkov_runtime INTERFACE ${CMAKE_DL_LIBS})
endif()
