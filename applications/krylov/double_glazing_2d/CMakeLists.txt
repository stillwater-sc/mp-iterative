find_package(Threads REQUIRED)
add_executable(double_glazing_2d double_glazing_2d.cpp)
target_link_libraries(double_glazing_2d PRIVATE sw::mp_iterative Threads::Threads)
