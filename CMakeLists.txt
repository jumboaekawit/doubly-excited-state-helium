cmake_minimum_required(VERSION 3.9)
project(helium)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS ON)
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -march=native")
#set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE}  -O3 -fopt-info-vec-optimized -mavx")

set(SOURCE_FILES main.cpp SinSinSecTanPlusSinSinCscCot.cpp SinSinSecTanPlusSinSinCscCot.h Helium.cpp Helium.h integrate.h integrate.cpp MyFunction.cpp MyFunction.h QuantumAtomic.cpp QuantumAtomic.h EncodeInt.cpp EncodeInt.h Phi.cpp Phi.h PhiFar.cpp PhiFar.h)
add_executable(helium ${SOURCE_FILES})

target_link_libraries(helium gsl)

FIND_PACKAGE(OpenMP REQUIRED)
if(OPENMP_FOUND)
    message("OPENMP FOUND")
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_EXE_LINKER_FLAGS}")
endif()
#set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -static")

#set(CMAKE_MAKE_PROGRAM "${CMAKE_MAKE_PROGRAM} -j4")
#find_package( BLAS REQUIRED )

#to use BLAS and LAPACK directly see, https://gist.github.com/BERENZ/ff274ebbf00ee111c708
#you will need to link -lblas -llapack instead of -larmadillo