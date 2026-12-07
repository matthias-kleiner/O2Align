cmake_minimum_required(VERSION 3.16)

project(O2Align LANGUAGES CXX)

include(GNUInstallDirs)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

find_package(O2 REQUIRED)
find_package(OpenMP)
find_package(Mille CONFIG REQUIRED)

include(AddRootDictionary)

set(O2_ALIGN_PUBLIC_LIBRARIES
    O2::MathUtils
    O2::Steer
    O2::ITSBase
    O2::ITSMFTSimulation
    O2::ITS3Reconstruction
    O2::TRDBase
    O2::TOFBase
    O2::GPUTracking
    O2::TPCCalibration
    O2::SpacePoints
    O2::Framework
    O2::GlobalTrackingWorkflowReaders
    O2::GlobalTrackingWorkflowHelpers
    O2::DataFormatsGlobalTracking
    O2::DetectorsVertexing
    O2::GPUO2Interface
    nlohmann_json::nlohmann_json
    GBL::GBL
    Mille2)

add_library(O2Align SHARED
            src/DOFSet.cxx
            src/Volume.cxx
            src/Constraint.cxx
            src/Params.cxx
            src/AlignGeomUtils.cxx
            src/Detector.cxx
            src/DetectorPVT.cxx
            src/DetectorITS.cxx
            src/DetectorTPC.cxx
            src/DetectorTRD.cxx
            src/DetectorTOF.cxx
            src/SensorITS.cxx
            src/SensorTPC.cxx
            src/SensorTRD.cxx
            src/SensorTOF.cxx
            src/MisalignmentUtils.cxx # tmp?
            src/AlignmentTypes.cxx
            src/G4Eloss.cxx
            src/TimeSlotsSet.cxx
            src/WeakModes.cxx
            src/ProcessingStats.cxx
            src/TPCMap.cxx
            src/TPCClusterCorrections.cxx
            src/ResidualReader.cxx
            src/V0Input.cxx
            src/AlignmentSpec.cxx)
#add_library(O2::Align ALIAS O2Align)

set_property(TARGET O2Align PROPERTY EXPORT_NAME O2Align)
set_property(TARGET O2Align PROPERTY OUTPUT_NAME O2AlignRS)
set_property(TARGET O2Align PROPERTY POSITION_INDEPENDENT_CODE ON)

target_include_directories(O2Align
                           PUBLIC
                             $<BUILD_INTERFACE:${CMAKE_CURRENT_LIST_DIR}/include>
                             $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
                           PRIVATE
                             $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>
                             $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/src>)

target_link_libraries(O2Align PUBLIC ${O2_ALIGN_PUBLIC_LIBRARIES})

if(OpenMP_CXX_FOUND)
  target_compile_definitions(O2Align PRIVATE WITH_OPENMP)
  target_link_libraries(O2Align PRIVATE OpenMP::OpenMP_CXX)
endif()

# v0-ext input format: TrackV0Extended.h of O2 PR #16277, O2Align's copy and its dictionary only if the O2 built against lacks it; the
# outer class of its first version (V0WithClusters, O2Align/V0WithClusters.h, for the older files) always from O2Align
get_target_property(O2ALIGN_DFGT_INCLUDES O2::DataFormatsGlobalTracking INTERFACE_INCLUDE_DIRECTORIES)
find_file(O2ALIGN_O2_TRACKV0EXTENDED_H DataFormatsGlobalTracking/TrackV0Extended.h PATHS ${O2ALIGN_DFGT_INCLUDES} NO_DEFAULT_PATH NO_CACHE)
set(O2ALIGN_V0_DICT_HEADERS include/O2Align/V0WithClusters.h)
if(NOT O2ALIGN_O2_TRACKV0EXTENDED_H)
  message(STATUS "O2 has no DataFormatsGlobalTracking/TrackV0Extended.h: O2Align's copy and dictionary are used")
  target_compile_definitions(O2Align PUBLIC O2ALIGN_OWN_TRACKV0EXTENDED)
  set(O2ALIGN_V0_DICT_HEADERS include/O2Align/TrackV0Extended.h include/O2Align/V0WithClusters.h)
endif()

add_root_dictionary(O2Align
                    HEADERS include/O2Align/Params.h
                            include/O2Align/DOFSet.h
                            include/O2Align/Volume.h
                            include/O2Align/Constraint.h
                            include/O2Align/AlignmentTypes.h
                            include/O2Align/AlignmentDbg.h
                            include/O2Align/TimeSlotsSet.h
                            include/O2Align/ProcessingStats.h
                            include/O2Align/TPCMap.h
                            ${O2ALIGN_V0_DICT_HEADERS}
			    LINKDEF src/O2AlignLinkDef.h)

add_executable(O2exe-alignment-workflow src/alignment-workflow.cxx)
set_property(TARGET O2exe-alignment-workflow
             PROPERTY OUTPUT_NAME o2-dev-alignment-workflow)
target_include_directories(O2exe-alignment-workflow
                           PRIVATE ${CMAKE_CURRENT_LIST_DIR}/include)
target_link_libraries(O2exe-alignment-workflow
                      PUBLIC O2Align O2::TPCWorkflow ROOT::XMLIO)

if(TARGET O2::fpu_support)
  target_link_libraries(O2exe-alignment-workflow PUBLIC O2::fpu_support)
endif()

# stand-alone replay of Mille binaries with a pede solution (no O2/ROOT dependency), see doc/MilleReplay.md
find_package(Threads REQUIRED)
add_executable(O2exe-mille-replay src/milleReplay.cxx)
set_property(TARGET O2exe-mille-replay
             PROPERTY OUTPUT_NAME o2-dev-mille-replay)
target_compile_options(O2exe-mille-replay PRIVATE -O2)
target_link_libraries(O2exe-mille-replay PRIVATE Threads::Threads)

# target_compile_options(O2Align PRIVATE -O0 -g)
# target_compile_options(O2exe-alignment-workflow PRIVATE -O0 -g)
target_compile_options(O2Align PRIVATE -g -fno-omit-frame-pointer)
target_compile_options(O2exe-alignment-workflow PRIVATE -g -fno-omit-frame-pointer)

install(TARGETS O2Align
        EXPORT AlignTargets
        INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(TARGETS O2exe-alignment-workflow O2exe-mille-replay
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(DIRECTORY include/O2Align DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(DIRECTORY macro/ DESTINATION ${CMAKE_INSTALL_DATADIR}/macro USE_SOURCE_PERMISSIONS)

configure_file(
  ${CMAKE_CURRENT_SOURCE_DIR}/init.sh.in
  ${CMAKE_CURRENT_BINARY_DIR}/bin/init.sh
  @ONLY)

install(FILES ${CMAKE_CURRENT_BINARY_DIR}/bin/init.sh
        DESTINATION .
        PERMISSIONS OWNER_EXECUTE OWNER_WRITE OWNER_READ
                    GROUP_EXECUTE GROUP_READ
                    WORLD_EXECUTE WORLD_READ)
