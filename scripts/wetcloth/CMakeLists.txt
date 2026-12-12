cmake_minimum_required(VERSION 3.20)
project(wetcloth_trace LANGUAGES CXX C)

set(TBB_TEST OFF CACHE BOOL "" FORCE)
set(TBB_STRICT OFF CACHE BOOL "" FORCE)
set(TBBMALLOC_BUILD OFF CACHE BOOL "" FORCE)
add_subdirectory("${TBB_SOURCE}" tbb EXCLUDE_FROM_ALL)

# Preserve upstream Core and XML loader. Modify only the build-tree copy of
# the console app. The headless path has one unconditional GLUT include.
set(core "${WETCLOTH_SOURCE}/libWetCloth/Core")
set(app "${CMAKE_CURRENT_BINARY_DIR}/App")
file(COPY "${WETCLOTH_SOURCE}/libWetCloth/App" DESTINATION "${CMAKE_CURRENT_BINARY_DIR}")
file(READ "${app}/ParticleSimulation.h" header)
string(REPLACE "const LiquidInfo& getLiquidInfo();"
    "const TwoDScene& observedScene() const { return *m_core->getScene(); }\n  const LiquidInfo& getLiquidInfo();"
    header "${header}")
file(WRITE "${app}/ParticleSimulation.h" "${header}")
file(READ "${app}/RenderingUtilities.h" render_header)
string(REPLACE "#include <GL/glut.h>" "" render_header "${render_header}")
file(WRITE "${app}/RenderingUtilities.h" "${render_header}")
file(GLOB_RECURSE core_sources "${core}/*.cpp")
file(GLOB app_sources "${app}/*.cpp")
list(REMOVE_ITEM app_sources "${app}/Main.cpp")
add_executable(wetcloth_trace trace.cpp ${core_sources} ${app_sources})
target_include_directories(wetcloth_trace PRIVATE "${app}" "${core}"
    "${WETCLOTH_SOURCE}" "${WETCLOTH_SOURCE}/include" "${WETCLOTH_SOURCE}/include/eigen"
    "${WETCLOTH_SOURCE}/include/rapidxml")
set_target_properties(wetcloth_trace PROPERTIES CXX_STANDARD 14 CXX_EXTENSIONS OFF)
target_link_libraries(wetcloth_trace PRIVATE TBB::tbb)
target_compile_definitions(wetcloth_trace PRIVATE EIGEN_DONT_ALIGN EIGEN_DONT_ALIGN_STATICALLY)
if(MSVC)
    target_compile_options(wetcloth_trace PRIVATE /bigobj /utf-8 /wd4996)
    target_link_libraries(wetcloth_trace PRIVATE Psapi)
    add_custom_command(TARGET wetcloth_trace POST_BUILD COMMAND ${CMAKE_COMMAND} -E copy_if_different
        "$<TARGET_FILE:TBB::tbb>" "$<TARGET_FILE_DIR:wetcloth_trace>")
endif()
