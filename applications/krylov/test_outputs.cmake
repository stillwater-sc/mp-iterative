# cmake -DAPP=<application> -DDIR=<scratch directory> [-DITERATIONS=<enough for 4 cells per side>] [-DCOARSEST=<fewest cells per side, 1 or 2>] -P test_outputs.cmake
# One file for both outputs is refused, by any name. A refused command keeps an
# existing file. No iteration is written twice.
if(NOT ITERATIONS)
	set(ITERATIONS 40)
endif()
file(REMOVE_RECURSE "${DIR}")
file(MAKE_DIRECTORY "${DIR}")

function(expect_refusal what)
	execute_process(COMMAND "${APP}" --grid 4 --trace out.csv --iterates ./out.csv
		WORKING_DIRECTORY "${DIR}" RESULT_VARIABLE result OUTPUT_QUIET ERROR_VARIABLE message)
	if(NOT result EQUAL 2 OR NOT message MATCHES "need a file each")
		message(FATAL_ERROR "${what}: not refused (${result}): ${message}")
	endif()
endfunction()

expect_refusal("a new file")
file(WRITE "${DIR}/out.csv" "keep me")
expect_refusal("an existing file")
file(READ "${DIR}/out.csv" content)
if(NOT content STREQUAL "keep me")
	message(FATAL_ERROR "the refused command changed the existing file")
endif()
foreach(option --type --matvec)
	execute_process(COMMAND "${APP}" --grid 4 --trace out.csv ${option} typo
		WORKING_DIRECTORY "${DIR}" RESULT_VARIABLE result OUTPUT_QUIET ERROR_QUIET)
	file(READ "${DIR}/out.csv" content)
	if(NOT result EQUAL 2 OR NOT content STREQUAL "keep me")
		message(FATAL_ERROR "an unknown ${option}: result ${result}, and the file holds: ${content}")
	endif()
endforeach()

execute_process(COMMAND "${APP}" --grid 4 --max-iterations ${ITERATIONS} --trace trace.csv --iterates iterates.csv
	WORKING_DIRECTORY "${DIR}" RESULT_VARIABLE result OUTPUT_QUIET)
file(STRINGS "${DIR}/trace.csv" trace)
file(STRINGS "${DIR}/iterates.csv" iterates)
list(LENGTH trace t)
list(LENGTH iterates i)
# A header there, the reference solution here, then a row per iterate each.
if(NOT result EQUAL 0 OR NOT t EQUAL i OR t LESS 3)
	message(FATAL_ERROR "two files: result ${result}, ${t} and ${i} rows")
endif()

# On a coarse grid a solve can end long before --max-iterations.
if(NOT COARSEST)
	set(COARSEST 1)
endif()
foreach(grid RANGE ${COARSEST} 2)
	execute_process(COMMAND "${APP}" --grid ${grid} --max-iterations ${ITERATIONS} --iterates few.csv
		WORKING_DIRECTORY "${DIR}" RESULT_VARIABLE result OUTPUT_QUIET)
	file(STRINGS "${DIR}/few.csv" numbers REGEX "^-?[0-9]+,")
	list(TRANSFORM numbers REPLACE ",.*" "")
	set(unique ${numbers})
	list(REMOVE_DUPLICATES unique)
	if(NOT result EQUAL 0 OR NOT numbers STREQUAL unique)
		message(FATAL_ERROR "${grid} cells per side: result ${result}, iterations ${numbers}")
	endif()
endforeach()
