add_executable(heat_sink_2d heat_sink_2d.cpp)
target_link_libraries(heat_sink_2d PRIVATE sw::mp_iterative)

if(MPITERATIVE_BUILD_TESTS)
	add_test(NAME heat_sink_2d_outputs
		COMMAND ${CMAKE_COMMAND} -DAPP=$<TARGET_FILE:heat_sink_2d> -DDIR=${CMAKE_CURRENT_BINARY_DIR}/test_outputs
			-P ${CMAKE_CURRENT_SOURCE_DIR}/../test_outputs.cmake)
endif()
