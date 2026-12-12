project(layoutDriven LANGUAGES CXX)

viennaps_add_example(${PROJECT_NAME} "${PROJECT_NAME}.cpp")

# The example reads "mask.gds" (or the path given as the first argument).
# Copy the shared GDS asset from the GDSReader example into this example's
# binary directory so the default input path resolves there.
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/../GDSReader/mask.gds
               ${CMAKE_CURRENT_BINARY_DIR}/mask.gds COPYONLY)
