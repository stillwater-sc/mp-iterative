# Krylov application measurements (docs/applications/). Plain executables that
# write CSV on stdout; see each source for its arguments.
foreach(bench calibrate_arithmetic application_probe mixed_precision_probe application_snapshots application_convergence estimate_runtime)
	add_executable(${bench} ${bench}.cpp)
	target_link_libraries(${bench} PRIVATE sw::mp_iterative)
endforeach()
find_package(Threads REQUIRED)
target_link_libraries(application_convergence PRIVATE Threads::Threads)
