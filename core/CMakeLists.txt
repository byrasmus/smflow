# Consumers compile the numerical engine into their own translation units.
add_library(smflow_numerics INTERFACE)
add_library(smflow::numerics ALIAS smflow_numerics)
target_include_directories(smflow_numerics INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include>)
target_compile_features(smflow_numerics INTERFACE cxx_std_17)

find_package(OpenMP COMPONENTS CXX)
if(OpenMP_CXX_FOUND)
  target_link_libraries(smflow_numerics INTERFACE OpenMP::OpenMP_CXX)
else()
  set(THREADS_PREFER_PTHREAD_FLAG TRUE)
  find_package(Threads REQUIRED)
  target_link_libraries(smflow_numerics INTERFACE Threads::Threads)
endif()
