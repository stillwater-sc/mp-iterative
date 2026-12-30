find_package(Threads REQUIRED)
add_executable(double_glazing_2d double_glazing_2d.cpp)
target_link_libraries(double_glazing_2d PRIVATE sw::mp_iterative Threads::Threads)

if(MPITERATIVE_BUILD_TESTS)
	add_test(NAME double_glazing_2d_outputs
		COMMAND ${CMAKE_COMMAND} -DAPP=$<TARGET_FILE:double_glazing_2d> -DDIR=${CMAKE_CURRENT_BINARY_DIR}/test_outputs
			-P ${CMAKE_CURRENT_SOURCE_DIR}/../test_outputs.cmake)
endif()
