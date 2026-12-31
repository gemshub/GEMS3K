#!/bin/bash
# Installing dependencies needed to build thermofun on (k)ubuntu linux 20.04


# Check USE_THERMOFUN mode install dependecy


if [ "$(uname)" == "Darwin" ]; then

    # Do under Mac OS X platform
    #Needs Xcode and ArangoDB server locally installed
    brew upgrade
    brew install cmake
    EXTN=dylib

elif [ "$(expr substr $(uname -s) 1 5)" == "Linux" ]; then

    #Needs gcc v.5 or higher and ArangoDB server locally installed
    sudo apt-get update
    EXTN=so
fi


threads=3
git status
USING_THERMOFUN_MODE=$1
# The sources are built in a new temporary folder. Only this user can open it, and it stays until the script ends
BUILD_ROOT=$(mktemp -d /tmp/gems-build.XXXXXXXXXX) || exit 1
trap 'cd / && rm -rf "$BUILD_ROOT"' EXIT
BRANCH_TFUN=master


# Temporarily uncomment rows for packages that need to be re-installed
#sudo rm -rf /usr/local/include/nlohmann
#sudo rm -rf /usr/local/include/eigen3/Eigen/Eigen
#sudo rm -rf /usr/local/include/pybind11
#sudo rm -rf /usr/local/include/spdlog
#sudo rm -f  /usr/local/lib/libChemicalFun.$EXTN
#sudo rm -f  /usr/local/lib/libThermoFun.$EXTN

# spdlog
# if no spdlog installed in /usr/local/include/spdlog (copy only headers)
test -d /usr/local/include/spdlog || {

        # Building spdlog library
        mkdir -p "$BUILD_ROOT/src" && \
                cd "$BUILD_ROOT/src" && \
                git clone https://github.com/gabime/spdlog  && \
                cd spdlog/include && \
                sudo cp -r spdlog /usr/local/include

        # Removing generated build files
        cd ~ && \
                 rm -rf "$BUILD_ROOT/src"
}


# Eigen3 math library (GEMS3K always needs it, also without ThermoFun)
# if not installed in /usr/local/include/eigen3)
# Eigen 5 has the file Eigen/Version; older versions do not have it
test -f /usr/local/include/eigen3/Eigen/Version || {

        # Building eigen library
        mkdir -p "$BUILD_ROOT/src" && \
                cd "$BUILD_ROOT/src" && \
                git clone https://gitlab.com/libeigen/eigen.git -b 5.0.1 && \
                cd eigen && \
                mkdir -p build && \
                cd build && \
                cmake .. -DBUILD_TESTING=OFF -DEIGEN_BUILD_BLAS=OFF -DEIGEN_BUILD_LAPACK=OFF -DEIGEN_BUILD_DEMOS=OFF && \
                make && \
                sudo make install || exit 1

        # Removing generated build files
        cd ~ && \
                 rm -rf "$BUILD_ROOT/src"
}


if [ "$USING_THERMOFUN_MODE" == "NO_THERMOFUN" ];
  then
    echo "Using without ThermoFun calculations"

  else

# nlohmann/json
test -f /usr/local/include/nlohmann/json.hpp || {

	# Building yaml-cpp library
	mkdir -p "$BUILD_ROOT/src" && \
        cd "$BUILD_ROOT/src" && \
        git clone https://github.com/nlohmann/json.git && \
        cd json && \
        mkdir -p build && \
        cd build && \
        cmake .. -DCMAKE_BUILD_TYPE=Release -DJSON_BuildTests=OFF -DJSON_MultipleHeaders=ON && \
        make && \
        sudo make install

	# Removing generated build files
	cd ~ && \
        rm -rf "$BUILD_ROOT/src"
}

#Pybind11
test -d /usr/local/include/pybind11 || {

        # Building yaml-cpp library
        mkdir -p "$BUILD_ROOT/src" && \
        cd "$BUILD_ROOT/src" && \
        git clone https://github.com/pybind/pybind11.git && \
        cd pybind11 && \
        mkdir -p build && \
        cd build && \
        cmake .. -DPYBIND11_TEST=OFF && \
        make && \
        sudo make install

        # Removing generated build files
        cd ~ && \
        rm -rf "$BUILD_ROOT/src"
}

# ChemicalFun library
# if no ChemicalFun installed in /usr/local/lib/ (/usr/local/include/ChemicalFun)
test -f /usr/local/lib/libChemicalFun.$EXTN || {

        # Building thermofun library
        mkdir -p "$BUILD_ROOT/src" && \
        cd "$BUILD_ROOT/src" && \
        git clone https://github.com/thermohub/chemicalfun.git -b $BRANCH_TFUN  && \
        cd chemicalfun && \
        mkdir -p build && \
        cd build && \
        cmake .. -DCMAKE_CXX_FLAGS=-fPIC -DCMAKE_BUILD_TYPE=$BUILD_TYPE  && \
        make -j $threads && \
        sudo make install

        # Removing generated build files
        cd ~ && \
        rm -rf "$BUILD_ROOT/src"
}


# ThermoFun library 
# if no ThermoFun installed in /usr/local/lib/libThermoFun.a (/usr/local/include/ThermoFun)
test -f /usr/local/lib/libThermoFun.$EXTN || {

	# Building thermofun library
	mkdir -p "$BUILD_ROOT/src" && \
        cd "$BUILD_ROOT/src" && \
        git clone https://github.com/thermohub/thermofun.git -b $BRANCH_TFUN && \
        cd thermofun && \
        mkdir -p build && \
        cd build && \
        cmake .. -DCMAKE_CXX_FLAGS=-fPIC -DCMAKE_BUILD_TYPE=Release && \
        make -j $threads && \
        sudo make install

	# Removing generated build files
	cd ~ && \
        rm -rf "$BUILD_ROOT/src"
}

fi


if [ "$(expr substr $(uname -s) 1 5)" == "Linux" ]; then
   sudo ldconfig
fi

