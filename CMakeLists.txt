cmake_minimum_required(VERSION 3.5 FATAL_ERROR)

project(BUILD_simpRPC)
 
find_package(Geant4 REQUIRED ui_all vis_all)

include(${Geant4_USE_FILE})

file(GLOB sources ${PROJECT_SOURCE_DIR}/src/*.cc) 
#so wat GLOB sources does is that it tells cmake to tlook into the project source directory, and into the foler /src for all .cc files
#this is where we'll be storing our eventaction, detectorconstruction, actioninitialization, primarygeneratoraction.cc files -> where our main stuff is 

file(GLOB headers ${PROJECT_SOURCE_DIR}/include/*.hh)
#whereas the include folders will have headers in which classes, functions will be decalred that will be used 

file(GLOB MACRO_FILES "macros/*.mac")
file(COPY ${MACRO_FILES} DESTINATION ${CMAKE_CURRENT_BINARY_DIR})

add_executable(simpRPC simpRPC.cc ${sources})
target_link_libraries(simpRPC PRIVATE ${Geant4_LIBRARIES})
target_include_directories(simpRPC PRIVATE include)
#the role of these 2 is something i didnt understand

add_custom_target(Tutorial DEPENDS simRPC)

