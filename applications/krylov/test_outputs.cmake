# cmake -DAPP=<application> -DDIR=<scratch directory> -P test_outputs.cmake
# One file for both outputs is refused, by any name, and an existing one is kept.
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

execute_process(COMMAND "${APP}" --grid 4 --max-iterations 40 --trace trace.csv --iterates iterates.csv
	WORKING_DIRECTORY "${DIR}" RESULT_VARIABLE result OUTPUT_QUIET)
file(STRINGS "${DIR}/trace.csv" trace)
file(STRINGS "${DIR}/iterates.csv" iterates)
list(LENGTH trace t)
list(LENGTH iterates i)
# A header there, the reference solution here, then a row per iterate each.
if(NOT result EQUAL 0 OR NOT t EQUAL i OR t LESS 3)
	message(FATAL_ERROR "two files: result ${result}, ${t} and ${i} rows")
endif()
