project(gdsReader LANGUAGES CXX)

add_executable(${PROJECT_NAME} "${PROJECT_NAME}.cpp")
target_link_libraries(${PROJECT_NAME} PRIVATE ViennaPS)

configure_file(${CMAKE_CURRENT_SOURCE_DIR}/../../examples/GDSReader/mask.gds
               ${CMAKE_CURRENT_BINARY_DIR}/mask.gds COPYONLY)

add_dependencies(ViennaPS_Tests ${PROJECT_NAME})
add_test(NAME ${PROJECT_NAME} COMMAND $<TARGET_FILE:${PROJECT_NAME}>)
