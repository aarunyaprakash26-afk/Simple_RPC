
cmake_minimum_required(VERSION 3.16)

project(NeBEMCapacitor LANGUAGES CXX)

# C++ standard
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Find Garfield++
find_package(Garfield REQUIRED)

# Build executable
add_executable(main main.cc AvalancheGRIDRPC.cc)
add_executable(rpc_signal rpc_signal.cc AvalancheGRIDRPC.cc)

target_include_directories(main PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_include_directories(rpc_signal PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})

# Link Garfield++
target_link_libraries(main PRIVATE Garfield::Garfield)
target_link_libraries(rpc_signal PRIVATE Garfield::Garfield)

foreach(_file c2h2f4_ic4h10_sf6.gas TimingRPCGas.gas)
  configure_file(${_file} ${_file} COPYONLY)
endforeach()
