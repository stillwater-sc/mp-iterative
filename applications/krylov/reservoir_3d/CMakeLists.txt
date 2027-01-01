add_executable(reservoir_3d reservoir_3d.cpp)
target_link_libraries(reservoir_3d PRIVATE sw::mp_iterative)

if(MPITERATIVE_BUILD_TESTS)
	add_test(NAME reservoir_3d_outputs
		COMMAND ${CMAKE_COMMAND} -DAPP=$<TARGET_FILE:reservoir_3d> -DDIR=${CMAKE_CURRENT_BINARY_DIR}/test_outputs
			-P ${CMAKE_CURRENT_SOURCE_DIR}/../test_outputs.cmake)
endif()
