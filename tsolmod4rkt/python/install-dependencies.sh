#!/bin/bash
# Installing python dependencies needed to build tsolmod4rkt python wraper on

#sudo rm -r /usr/local/include/pybind11

# The sources are built in a new temporary folder. Only this user can open it, and it stays until the script ends
BUILD_ROOT=$(mktemp -d /tmp/gems-build.XXXXXXXXXX) || exit 1
trap 'cd / && rm -rf "$BUILD_ROOT"' EXIT

# Installing pybind11
test -d /usr/local/include/pybind11 || {

	# Building velocypack library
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

sudo ldconfig
