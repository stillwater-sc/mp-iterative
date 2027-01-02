add_executable(elasticity_3d elasticity_3d.cpp)
target_link_libraries(elasticity_3d PRIVATE sw::mp_iterative)

if(MPITERATIVE_BUILD_TESTS)
	add_test(NAME elasticity_3d_outputs
		COMMAND ${CMAKE_COMMAND} -DAPP=$<TARGET_FILE:elasticity_3d> -DDIR=${CMAKE_CURRENT_BINARY_DIR}/test_outputs -DITERATIONS=100
			-P ${CMAKE_CURRENT_SOURCE_DIR}/../test_outputs.cmake)
endif()
