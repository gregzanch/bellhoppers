
EXECUTABLES = bellhop.exe bellhop3d.exe

BELLHOP_OBJECTS   = bellhopMod.o angleMod.o ArrMod.o bdryMod.o   sspModBell.o ReflectMod.o WriteRay.o influence.o Step.o ReadEnvironmentBell.o bellhop.o ../misc/libmisc.a
BELLHOP_LIBS = -L../misc -lmisc

BELLHOP3D_OBJECTS = bellhopMod.o angleMod.o ArrMod.o bdry3DMod.o sspModBell.o Reflect2DMod.o Reflect3DMod.o Cone.o Parabot.o WriteRay.o RayNormals.o influence.o influence3D.o Step3DMod.o Step2DMod.o ReadEnvironmentBell.o bellhop3D.o ../misc/libmisc.a
BELLHOP3D_LIBS = -L../misc -lmisc

all: $(EXECUTABLES)
	@echo "Bellhop built"
	@echo "*************"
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

bellhop.exe: $(BELLHOP_OBJECTS)
	$(FC) -o $@ $(FFLAGS) $(BELLHOP_OBJECTS) $(BELLHOP_LIBS)

bellhop3d.exe: $(BELLHOP3D_OBJECTS)
	$(FC) -o $@ $(FFLAGS) $(BELLHOP3D_OBJECTS) $(BELLHOP3D_LIBS)

angleMod.o anglemod.mod: angleMod.f90
	$(FC) -c $(FFLAGS) $< 

ArrMod.o arrmod.mod: ArrMod.f90
	$(FC) -c $(FFLAGS) $< 

bdryMod.o bdrymod.mod: bdryMod.f90
	$(FC) -c $(FFLAGS) $< 

bdry3DMod.o bdry3dmod.mod: bdry3DMod.f90
	$(FC) -c $(FFLAGS) $< 

bellhopMod.o bellhopmod.mod: bellhopMod.f90
	$(FC) -c $(FFLAGS) $< 

Cone.o cone.mod: Cone.f90
	$(FC) -c $(FFLAGS) $<

Parabot.o parabot.mod: Parabot.f90
	$(FC) -c $(FFLAGS) $<

influence.o influence.mod: influence.f90
	$(FC) -c $(FFLAGS) $< 

influence3D.o influence3d.mod: influence3D.f90
	$(FC) -c $(FFLAGS) $< 

RayNormals.o raynormals.mod: RayNormals.f90
	$(FC) -c $(FFLAGS) $<

ReadEnvironmentBell.o readenvironmentbell.mod: ReadEnvironmentBell.f90
	$(FC) -c $(FFLAGS) $< 

ReflectMod.o   reflectmod.mod:   ReflectMod.f90
	$(FC) -c $(FFLAGS) $<

Reflect2DMod.o   reflect2dmod.mod:   Reflect2DMod.f90   Cone.o
	$(FC) -c $(FFLAGS) $<

Reflect3DMod.o reflect3dmod.mod: Reflect3DMod.f90 Cone.o
	$(FC) -c $(FFLAGS) $<

sspModBell.o sspmodbell.mod: sspModBell.f90
	$(FC) -c $(FFLAGS) $<

Step.o step.mod: Step.f90
	$(FC) -c $(FFLAGS) $<

Step3DMod.o step3dmod.mod: Step3DMod.f90
	$(FC) -c $(FFLAGS) $<

Step2DMod.o step2dmod.mod: Step2DMod.f90 Step3DMod.o
	$(FC) -c $(FFLAGS) $<

WriteRay.o writeray.mod: WriteRay.f90
	$(FC) -c $(FFLAGS) $<

bellhop.o:   arrmod.mod anglemod.mod bdrymod.mod   readenvironmentbell.mod bellhopmod.mod sspmodbell.mod reflectmod.mod                  writeray.mod raynormals.mod influence.mod   step.mod      bellhop.f90

bellhop3D.o: arrmod.mod anglemod.mod bdry3dmod.mod readenvironmentbell.mod bellhopmod.mod sspmodbell.mod reflect2dmod.mod reflect3dmod.mod writeray.mod raynormals.mod influence3d.mod step3dmod.mod bellhop3D.f90

# Module dependencies (every .o depends on the .mod files of the same-directory modules it USEs)
# These are dependency-only lines (no recipe), so $< in the rules above is unaffected.
ArrMod.o: bellhopmod.mod
bellhop3D.o: influence.mod step2dmod.mod
Cone.o: bellhopmod.mod
influence.o: arrmod.mod bellhopmod.mod sspmodbell.mod writeray.mod
influence3D.o: arrmod.mod bellhopmod.mod raynormals.mod sspmodbell.mod writeray.mod
Parabot.o: bellhopmod.mod
ReadEnvironmentBell.o: anglemod.mod bdrymod.mod bellhopmod.mod sspmodbell.mod
Reflect2DMod.o: bellhopmod.mod cone.mod sspmodbell.mod
Reflect3DMod.o: bellhopmod.mod raynormals.mod sspmodbell.mod
ReflectMod.o: bellhopmod.mod sspmodbell.mod
Step.o: bdrymod.mod bellhopmod.mod sspmodbell.mod
Step2DMod.o: bdry3dmod.mod bellhopmod.mod sspmodbell.mod step3dmod.mod
Step3DMod.o: bdry3dmod.mod bellhopmod.mod raynormals.mod sspmodbell.mod
WriteRay.o: bellhopmod.mod sspmodbell.mod
