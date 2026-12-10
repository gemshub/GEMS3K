# GEMS3K

Numerical kernel solver of the GEM-Selektor v.3 package for geochemical modelling. 
Just extended with an alternative Activity C++ API as the basis for a new Python API (based on Pybind11) on top of it, see xGEMS repository.

Main version use [ThermoFun](https://bitbucket.org/gems4/thermofun/src/master/) - a code for calculating the standard state thermodynamic properties of substances and reactions at a given temperature and pressure. 


**Choosing a solver and its settings:** see [Docs/SOLVER-OPTIONS-GUIDE.md](Docs/SOLVER-OPTIONS-GUIDE.md) — the two solvers (GEMS3K IPM and Optima), the six calculation modes, every `pa_` setting, and the known limitations. Suggested settings for batch runs, transport and grids: [Docs/SOLVER-ADVANCED-USAGE.md](Docs/SOLVER-ADVANCED-USAGE.md).

**What each mode does, step by step:** see [Docs/SOLVER-PATH-GRAPH.md](Docs/SOLVER-PATH-GRAPH.md) ([drawn version](Docs/SOLVER-PATH-GRAPH.html)). It shows the order of the solver steps, the retries and the rescue.

## Briefly about GEMS3K

The code Implements the improved GEM IPM-3 algorithm with excellent mass balance precision and fast convergence to Gibbs energy minimum even in very complex non-ideal chemical systems with two-sided metastability constraints (learn more on GEMS3K web page).

The code is written in C/C++. Using compiler directives, the GEMS3K code can be compiled as a standalone program e.g. 'gemcalc'; as a static or dynamic library for coupling with the mass transport simulator or another code; or as part of the GEM-Selektor v3 code together with GUI and databases.

Input: The standalone GEMS3K code needs to be initialized by reading a set of GEMS3K I/O files (since v.3.8.1, also a set of JSON documents) that can be exported from GEM-Selektor code for any chemical system (SysEq record) or from any GEM2MT task.

* Version: ![Conda Version](https://img.shields.io/conda/v/conda-forge/gems3k?label=gems3k)

### License

GEMS3K is free software: you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

GEMS3K is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public License for more details.

You should have received a copy of the GNU Lesser General Public License along with GEMS3K code. If not, see http://www.gnu.org/licenses/. 


### Installation using Conda

GEMS3K can be easily installed using [Conda](https://conda.io/docs/) package manager. If you have Conda installed, first add the conda-forge channel by executing 

```sh
#!bash
conda config --add channels conda-forge
```

install GEMS3K by executing the following command:

```sh
#!bash
conda install gems3k
```

Conda can be installed from [Miniconda](https://conda.io/miniconda.html).

### How to clone (download) GEMS3K source code

In your home directory, make a folder named e.g. ~/gitGEMS3 with a subfolder gitGEMS3/standalone.

Change into ~/gitGEMS3/standalone and clone this repository from https://bitbucket.org/gems4/gems3k.git using git, a preinstalled free git client SourceTree or SmartGit (the best way on Windows). 

Alternatively on Mac OS X or linux or Windows10, open a terminal and type in the command line (do not forget a period) to download the actual "trunk" branch:
```sh
git clone https://bitbucket.org/gems4/gems3k.git . 
```

To switch to another branch (e.g. devEJDB), use a git client or open a terminal, cd to ~/gitGEMS3/standalone, and type in the command line
```sh
git checkout -b branches/devEJDB --track origin/branches/devEJDB
git pull origin branches/devEJDB
```

To switch back to trunk, type
```sh
git checkout trunk
```

### Compiling the C++ library

* Install Dependencies by executing in ```~/standalone$``` (if not using Conda environment)

```sh
#!bash
sudo ./install-dependencies.sh
```

* If using conda environment (recommended) create and activate the gems3k environnement by executing in ```~/standalone$```:

```sh
conda devenv
conda activate GEMS3K
```

* Build GEMS3K library and examples
  The most common way to build GEMS3K on Linux or MacOS is using cmake ([https://cmake.org/](https://cmake.org/)). Please, make sure that you have cmake installed in your system. 

  To build GEMS3K and install it in your home directory or in the system directory (as in the example below), a typical sequence of commands can be executed in the terminal:
```sh
cd ~/gitGEMS3/standalone
mkdir build
cd build
cmake .. -DCMAKE_INSTALL_PREFIX=/usr/local
make
sudo make install
```

  The same will be done by executing the install.sh script instead (check that this file has executable status, if not, run a command "chmod +x ./install.sh"): 
```sh
cd ~/gitGEMS3/standalone
sudo ./install.sh
```

* Building and installing without ThermoFun library

```sh
cd ~/gitGEMS3/standalone
sudo ./install-dependencies.sh NO_THERMOFUN
sudo ./install_no_thermofun.sh
```

* For using qmake or QtCreator for building the GEMS3K chemical solver library and examples, please consult this web page: http://gems.web.psi.ch/GEMS3K/techinfo.htm


#### The options and cases for compiling the code

* USE_THERMOFUN (default ON) - Enable using the ThermoFun library for calculating the standard state thermodynamic properties of substances and reactions at a given temperature and pressure. Otherwise possible only load thermodynamic data from DATACH using Lagrangian Interpolator. This version works with ThermoFun 0.7 or a later 0.x version, and with ThermoFun 2.x. Use ThermoFun 2.1.0 or a later 2.x: ThermoFun 2.0 gives wrong volumes to species defined by a reaction with a gas. CMake warns with a ThermoFun before 0.7 and with ThermoFun 2.0.x, and stops with ThermoFun 1.x or 3.x and later.

* BUILD_SOLMOD  (default ON) - Enable building the [tsolmod4rkt library](tsolmod4rkt/README.md) of mixing and activity models into a separate library with C++ and Python APIs. 

* BUILD_GEM2MT  (default ON) - Enable building the standalone math-transport library.

* BUILD_TOOLS   (default ON) - Enable building the [kva2json utility](tools/README.md) to convert GEMS3K files formats. 

* USE_OPTIMA_SOLVER (default OFF) - Enable the Optima solver (modes AOP, SOP, HOP, SHP). Install Optima first; CMake finds it through CMAKE_PREFIX_PATH. GEMS3K then uses the Eigen version of the Optima build. GEMS3K supports Eigen 3.4 and Eigen 5. GEMS3K needs the modified Optima of gemshub with the low-rank Newton solve: build it from https://github.com/gemshub/optima, branch lowrank-newton-solve (pull request 9 into optima_develop; there is no conda package of it). CMake stops with a message if the Optima found does not have it. Without this option, the Optima modes run with the GEMS3K IPM solver, with a warning.

* GEMS3K_OPTIMA_SUBDIR (default empty) - A folder below the install prefix that holds an Optima of its own, for example `lib/gems3k-optima`. Programs that find GEMS3K then use this Optima first. Use it when a package carries Optima with GEMS3K.

* BUILD_NLOHMANNJSON (default OFF) - Enable using the [nlohmann JSON](https://github.com/nlohmann/json) to serialize/deserialize input files, otherwise, the simdjson library is used.


#### Attention: 

Since version 3.7.0, the GEMS3K "ipm.dat" files exported by earlier versions of GEM-Selektor may need a small modification: the "<ID_key> " needs to be entered at the beginning of an exported "ipm.dat file". This can be done using any plain-txt editor (TextEdit, nano, SublimeText, VScode).

Introducing the <ID_key> key was necessary to improve the GEMS3K I/O consistent use of the legacy key-value and JSON data formats. However, to ensure the readability of old GEMS3K file sets (exported from GEM-Selektor before version 3.7), we have made a workaround patch that skips the string after (missing) <ID_key>. This patch is available since the git commit "ffb5283" made on January 15, 2021. 
 
Examples of the beginning of "ipm.dat" file valid since v.3.7.0: 

* KeyValue format with comments:
~~~
#  GEMS3K v.3.8.1 c.0aa600e 
# Comments can be marked with # $ ; as the first character in the line
# IPM text input file for the internal GEM IPM-3 kernel data
# (should be read after the DCH file and before DBR files)

# ID key of the initial chemical system definition
<ID_key>  "Kaolinite G  pHtitrKaS   0    0       1       25      0   "

## (1) Flags that affect memory allocation
# PE: Flag for using electroneutrality condition in GEM IPM calculations (1 or 0)
<pa_PE>  1
# PV: Flag for the volume balance constraint (on Vol IC) for indifferent equilibria at P_Sat (0 or 1)
..........
~~~

* KeyValue format without comments:
~~~
<ID_key>  "Kaolinite G  pHtitrKaS   0    0       1       25      0   "
<pa_PE>  1
..........
~~~

* JSON format (available since version 3.8.1):
~~~
[
   {
      "set": "Kaolinite",
      "ipm": 
	  {
         "ID_key": "Kaolinite G  pHtitrKaS   0    0       1       25      0",
         "pa_PE": 1,
...........          
~~~

More on GEMS3K I/O API, latest KeyValue and JSON formats will be added here soon. 

####TBD

* Summary of set up
* Configuration
* Dependencies
* Database configuration
* How to run tests
* Deployment instructions

### Contribution guidelines ###

* Writing tests
* Code review
* Other guidelines
