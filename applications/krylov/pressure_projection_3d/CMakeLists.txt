add_executable(pressure_projection_3d pressure_projection_3d.cpp)
target_link_libraries(pressure_projection_3d PRIVATE sw::mp_iterative)

if(MPITERATIVE_BUILD_TESTS)
	add_test(NAME pressure_projection_3d_outputs
		COMMAND ${CMAKE_COMMAND} -DAPP=$<TARGET_FILE:pressure_projection_3d> -DDIR=${CMAKE_CURRENT_BINARY_DIR}/test_outputs -DCOARSEST=2
			-P ${CMAKE_CURRENT_SOURCE_DIR}/../test_outputs.cmake)
endif()
