
EXECUTABLES = scooter.exe sparc.exe

# fields.f90 is being discontinued here in favor of the Matlab version mbp: 2020/10
# FIELDS_OBJECTS = fields.o TransformG.o pade.o ../misc/libmisc.a
# FIELDS_LIBS = -L../tslib -lts -L../misc -lmisc

SCOOTER_OBJECTS = factor_Mod.o backsub_Mod.o scooter.o ../misc/libmisc.a
SCOOTER_LIBS = -L../tslib -lts -L../misc -lmisc

SPARC_OBJECTS = factor_Mod.o backsub_Mod.o sparc.o ../tslib/sourceMod.o ../misc/libmisc.a
SPARC_LIBS = -L../tslib -lts -L../misc -lmisc

all: $(EXECUTABLES)
	@echo "Scooter and Sparc built"
	@echo "***********************"
	@echo " "

install: all
	for f in $(EXECUTABLES) ; do \
		echo "----- Installing $$f"; cp -p $$f ../bin; \
	done

clean:
	-rm -f *.o *.mod *.exe *_genmod.f90

# Declare implicit rules (for make utilities with missing or broken build rules)

.SUFFIXES: .a .o .mod .f .f90

.f.o:
	$(FC) -c $(FFLAGS) $< 

.f90.o:
	$(FC) -c $(FFLAGS) $< 

.f90.mod:
	$(FC) -c $(FFLAGS) $< 

# Declare explicit dependencies (and explicit build rules as needed)

#fields.exe: $(FIELDS_OBJECTS)
#	$(FC) -o $@ $(FFLAGS) $(FIELDS_OBJECTS) $(FIELDS_LIBS)

scooter.exe: $(SCOOTER_OBJECTS)
	$(FC) -o $@ $(FFLAGS) $(SCOOTER_OBJECTS) $(SCOOTER_LIBS)

sparc.exe: $(SPARC_OBJECTS)
	$(FC) -o $@ $(FFLAGS) $(SPARC_OBJECTS) $(SPARC_LIBS)

factor_Mod.o factor_mod.mod: factor_Mod.f90
	$(FC) -c $(FFLAGS) $< 

#fields.o: fields.f90
#TransformG.o: TransformG.f90
#pade.o: pade.f90

backsub_Mod.o backsub_mod.mod: backsub_Mod.f90
	$(FC) -c $(FFLAGS) $< 

scooter.o: scooter.f90 factor_mod.mod backsub_mod.mod
sparc.o:   sparc.f90 factor_mod.mod backsub_mod.mod ../tslib/sourceMod.o

# sourceMod belongs to tslib: build it there (its .o and .mod must land in ../tslib)
../tslib/sourceMod.o: ../tslib/sourceMod.f90
	(cd ../tslib; $(MAKE) sourceMod.o)

