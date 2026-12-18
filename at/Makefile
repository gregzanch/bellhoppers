#
# To install the Acoustics Toolbox:
#
# 1) Select your FORTRAN compiler by leaving exactly ONE of the 'include make.<compiler>' lines below
#    active (comment out the others). The options for each compiler are in its own file
#    (make.gfortran, make.ifort, make.flang, make.pgfortran); edit them there.

# 2) If you're using gfortran check the -mcpu switch (in make.gfortran) that selects the chip you're using.
#    Usually -mcpu=native works

# 3) From a command line shell, run:
#    % make clean
#    % make

# on some machines you need to say -mcmodel=medium (or large) to allow for variables larger than 2 gig

# *** Windows ***
# If you don't have a FORTRAN compiler, the MinGW ("Minimalist GNU for Windows") compiler suite
# is a good choice as it is much easier to install than Cygwin. See http://www.mingw.org/ for details.
# Not sure if this is still necessary, but we used to have to change the options -O3 to -O2 below when using gfortran

# *** Linux ***
# Most Linux distributions have gfortran already packaged and it can be installed with the respective 
# package manager (e.g. apt-get, dnf, yum). The packaged versions of the LAPACK library are generally
# compatible with Krakel. If you want statically linked executables, "-static" works with gfortran.

# *** Mac ***
# The option to create an executable that uses a static library has been a problem.
# The gcc community seems to feel that dynamic vs. static libraries is an issue of religious importance.
# I prefer static libraries because users have a lot fewer problems installing the code when they don't have
# to worry about getting the LD_LIBRARY_PATH set, or the fact that some programs (e.g. Matlab) may reset
# that path to an incompatible version.
# -static is supposed to work if gfortran has been compiled to enable that option.
# However, crt0.o comes up as misssing
# -Bstatic worked
# You may need to specify an architecture flag under gfortran:
# -mcpu=apple-m2 ( for M2 processor)
# -mcpu=ARMv8.6-A ( for generic ARM processor instruction sets)
# For further info, see https://oalib-acoustics.org/website_resources/AcousticsToolbox/AT_compile_mac_linux.html
# 11/27/2023:
# A user reported issues with security on the HPC binary files. Apparently some of the downloaded files were quarantined by the Mac OS
# and needed fixing using the xattr command
# Also a user noted that Xcode developer tools are not needed. Apparently the Command Line Tools are sufficient.
# A user reported that the warning messages produced when running the Makefile were confusing, but that the compiled code worked anyway.

# The make utility tends to get confused with modules because it does not necessarily update the *.mod file
# when it compiles the *.f90 file. (The *.mod file contains interface information that doesn't necessarily change
# even when the *.f90 file has changed.)
# As a result, you may find that make keeps compiling a module, that was already compiled.
# A 'make clean' will fix that
# ______________________________________________________________________________

# ______________________________________________________________________________

# *** Compiler selection: keep exactly ONE of these include lines active

include make.gfortran
# include make.ifort
# include make.flang
# include make.pgfortran

# Note: the notes on options that are specific to a compiler (ifort needs xiar instead of ar,
# -assume byterecl, static linking with gfortran, ...) are at the top of that compiler's file.

# ______________________________________________________________________________

export RM=rm
export CC=gcc
export CFLAGS=-g
#export FFLAGS+= -I../misc -I../tslib -I/Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/usr/include
export FFLAGS+= -I../misc -I../tslib

# KRAKEL is commented out below because it requires the LAPACK library.
# If you have the LAPACK library installed on your system, first edit the
# LAPACK_LIBS variable below to point to your installation, then you can
# uncomment the make commands below (uncomment both the "all" and "install"
# targets).

export LAPACK_LIBS = -llapack

all:
	(cd misc;	$(MAKE) -k all)
	(cd tslib;	$(MAKE) -k all)
	(cd Bellhop;	$(MAKE) -k all)
	(cd Kraken;	$(MAKE) -k all)
	(cd KrakenField;	$(MAKE) -k all)
	# (cd Krakel;	make -k all)
	(cd Scooter;	$(MAKE) -k all)
	@echo " "
	@echo "***********************************"
	@echo "***** Acoustics Toolbox built *****"
	@echo "***********************************"

install:
	(cd misc;	$(MAKE) -k all)
	(cd tslib;	$(MAKE) -k all)
	(cd Bellhop;	$(MAKE) -k install)
	(cd Kraken;	$(MAKE) -k install)
	(cd KrakenField;        $(MAKE) -k install)
	# (cd Krakel;	make -k install)
	(cd Scooter;	$(MAKE) -k install)
	@echo " "
	@echo "***************************************"
	@echo "***** Acoustics Toolbox installed *****"
	@echo "***************************************"

clean:
	-rm -f bin/*.exe
	find . -name '*.dSYM' -exec rm -r {} +
	find . -name '*.png'  -exec rm -r {} +
	find . -name '*.eps'  -exec rm -r {} +
	find . -name '*.mod'  -exec rm -r {} +
	find . -name '*.grn'  -exec rm -r {} +
	find . -name '*.shd'  -exec rm -r {} +
	find . -name '*.shd.mat'  -exec rm -r {} +
	find . -name '*.prt'  -exec rm -r {} +
	(cd misc;	$(MAKE) -k -i clean)
	(cd tslib;	$(MAKE) -k -i clean)
	(cd Bellhop;	$(MAKE) -k -i clean)
	(cd Kraken;	$(MAKE) -k -i clean)
	(cd KrakenField;	$(MAKE) -k -i clean)
	(cd Krakel;	$(MAKE) -k -i clean)
	(cd Scooter;	$(MAKE) -k -i clean)
	(cd tests;	$(MAKE) -k -i clean)

