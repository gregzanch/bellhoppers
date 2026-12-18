
AR = ar

# Intel compiler needed the following definition for the archiver:
#AR = xiar

ARFLAGS = r

RANLIB = ranlib

# include norm2.o below, if your compiler is missing that intrinsic
OBJECTS = FatalError.o PolyMod.o SortMod.o subtabulate.o beampattern.o MathConstants.o RefCoef.o SourceReceiverPositions.o  pchipMod.o AttenMod.o sspMod.o RWSHDFile.o interpolation.o MergeVectorsMod.o munk.o ReadEnvironmentMod.o  splinec.o calculateweights.o cross_products.o monotonicMod.o PekRoot.o RootFinderSecantMod.o

all: libmisc.a

install: all

clean:
	-rm -f *.a *.mod *.o *_genmod.f90

# Declare implicit rules (for make utilities with missing or broken build rules)

.SUFFIXES: .a .o .mod .f .f90

.f.o:
	$(FC) -c $(FFLAGS) $< 

.f90.o:
	$(FC) -c $(FFLAGS) $< 

.f90.mod:
	$(FC) -c $(FFLAGS) $< 


# Declare explicit dependencies (and explicit build rules as needed)

libmisc.a: $(OBJECTS)
	$(AR) $(ARFLAGS) $@ $(OBJECTS)
	$(RANLIB) $@
	@echo "Routines needed by SCOOTER\SPARC\BELLHOP\BOUNCE built"

subtabulate.o subtabulate.mod: subtabulate.f90
	$(FC) -c $(FFLAGS) $<

calculateweights.o calculateweights.mod: calculateweights.f90
	$(FC) -c $(FFLAGS) $<

RootFinderSecantMod.o rootfindersecantmod.mod: RootFinderSecantMod.f90
	$(FC) -c $(FFLAGS) $<

SourceReceiverPositions.o sourcereceiverpositions.mod: SourceReceiverPositions.f90 monotonicmod.mod sortmod.mod subtabulate.mod
	$(FC) -c $(FFLAGS) $<

PolyMod.o polymod.mod: PolyMod.f90
	$(FC) -c $(FFLAGS) $<

AttenMod.o attenmod.mod: AttenMod.f90 mathconstants.mod
	$(FC) -c $(FFLAGS) $<

beampattern.o beampattern.mod: beampattern.f90 fatalerror.mod monotonicmod.mod
	$(FC) -c $(FFLAGS) $<

interpolation.o interpolation.mod: interpolation.f90
	$(FC) -c $(FFLAGS) $<

MathConstants.o mathconstants.mod: MathConstants.f90
	$(FC) -c $(FFLAGS) $<

RefCoef.o refcoef.mod: RefCoef.f90 polymod.mod
	$(FC) -c $(FFLAGS) $<

sspMod.o sspmod.mod: sspMod.f90 pchipmod.mod attenmod.mod
	$(FC) -c $(FFLAGS) $<

pchipMod.o pchipmod.mod: pchipMod.f90
	$(FC) -c $(FFLAGS) $<

monotonicMod.o monotonicmod.mod: monotonicMod.f90
	$(FC) -c $(FFLAGS) $<

SortMod.o sortmod.mod: SortMod.f90
	$(FC) -c $(FFLAGS) $<

PekRoot.o pekroot.mod : PekRoot.f90

RWSHDFile.o: RWSHDFile.f90 sourcereceiverpositions.mod

FatalError.o fatalerror.mod: FatalError.f90

MergeVectorsMod.o: MergeVectorsMod.f90

munk.o: munk.f90

ReadEnvironmentMod.o readenvironmentmod.mod: ReadEnvironmentMod.f90 sspmod.mod

spliner.o: spliner.f90
splined.o: splined.f90
splinec.o: splinec.f90

cross_products.o cross_products.mod: cross_products.f90
	$(FC) -c $(FFLAGS) $< 

# Module dependencies (every .o depends on the .mod files of the same-directory modules it USEs)
# These are dependency-only lines (no recipe), so $< in the rules above is unaffected.
AttenMod.o: fatalerror.mod
ReadEnvironmentMod.o: attenmod.mod fatalerror.mod subtabulate.mod
RefCoef.o: fatalerror.mod mathconstants.mod
RWSHDFile.o: fatalerror.mod
SourceReceiverPositions.o: fatalerror.mod
sspMod.o: fatalerror.mod
