function(smflow_add_test name source library)
  add_executable(smflow_${name} "${source}")
  target_link_libraries(smflow_${name} PRIVATE ${library})
  add_test(NAME ${name} COMMAND smflow_${name})
endfunction()

smflow_add_test(fused_groups core/fused_groups.cpp smflow::numerics)
smflow_add_test(glm core/glm.cpp smflow::numerics)
smflow_add_test(portfolio_plan core/portfolio_plan.cpp smflow::numerics)
smflow_add_test(table core/table.cpp smflow::numerics)
smflow_add_test(cohort_topology compiler/cohort_topology.cpp smflow::compiler)
smflow_add_test(ir compiler/ir.cpp smflow::compiler)
smflow_add_test(random_programs compiler/random_programs.cpp smflow::compiler)
smflow_add_test(model runtime/model.cpp smflow::runtime)
smflow_add_test(planning integration/planning.cpp smflow::runtime)

if(MINGW AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  # Debug builds of this verification program exceed the default COFF section limit.
  target_compile_options(smflow_planning PRIVATE -Wa,-mbig-obj)
  # These two compare the machine code, which Windows builds leave out unless
  # the assembler emits unaligned 256-bit moves.
  if(CMAKE_SYSTEM_PROCESSOR MATCHES "AMD64|x86_64")
    foreach(test ir random_programs)
      target_compile_options(smflow_${test} PRIVATE
        -DSMFLOW_WIN_AVX2 -Wa,-muse-unaligned-vector-move -Wa,-mbig-obj)
    endforeach()
  endif()
endif()

if(TARGET smflow_c)
  smflow_add_test(c_api abi/c_api.c smflow_c)
  if(UNIX)
    target_link_libraries(smflow_c_api PRIVATE m)
  endif()
  set_target_properties(smflow_c_api PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}")
endif()

if(SMFLOW_BUILD_GPU_EXAMPLES)
  smflow_add_test(gpu_solve runtime/gpu_solve.cpp smflow::gpu)
endif()
