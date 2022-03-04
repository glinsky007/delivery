# Here, usage of make needs a sensible 
# definition of the environment variable CSIRO_OSTYPE, e.g. I use
# % uname -smp | /usr/bin/tr ' ' '-' |  sed 's/\(.*\)-\([^-]*\)/\1-unknown/g'`
# yielding, say, Linux-x86_64-unknown
#
# This variable should reflect both the OS, and the JVM bit model. E.g. 
# on a 64bit linux machine running a 32 bit JVM, it should be Linux-i686-unknown 

include Makefile.${CSIRO_OSTYPE}

COMPILER = javac
JAVAOPTIONS = -g -O -deprecation -target 1.5
ROOT = ../../../..

CLASSPATH = ${ROOT}:${ROOT}/jars/colt.jar
ifeq (cygwin,$(CSIRO_OSTYPE))
	CLASSPATH = `cygpath -wp ${ROOT}:${ROOT}/jars/colt.jar`
endif

#HAVENSRC=false
#if exist "NativeCodes/src" HAVENSRC=true

COPTIONS = -g ${M32}

.SUFFIXES: .java .class 

CLASSES = ConjGradInterface.class DSP.class ExampleMRFDriver3D.class FaciesTrendInterface.class \
	FaciesTrend.class FaciesTrendInterfaceDemo.class InversionReceiverDemo.class \
	InversionReceiver.class IOErrorHandler.class LSQR.class MRFOptimiser.class \
	Optimiser.class Pair.class SeismicFaciesInverter.class \
	SeismicFaciesInverterDemo.class Stack.class SuUtil.class \
	TraceInversionInfo.class TraceProvider.class TraceProviderDemo.class \
	Util.class VersionNumber.class Zoeppritz.class MRFLibTester.class \
	InitialisationHeuristics.class LBBPTools.class 

all: $(CLASSES) MRFOptimiser 
	cd ${ROOT}; jar cf jars/SeismicFaciesInverter.jar `find au/csiro/JamesGunning/seismicfaciesinverter -name '*.class'`

MRFOptimiser: NATIVE_LIB MRFOptimiser.java
	javah -jni -classpath ${ROOT} au.csiro.JamesGunning.seismicfaciesinverter.MRFOptimiser
	if [ -d NativeCodes/src ]; \
	then ${CXX} ${MINGW_OPTS} ${COPTIONS} $(CFLAGS_UNIVERSAL) ${CSHAREDLIBFLAG} ${INCLUDEPATH} \
		-I./NativeCodes/src MRFOptimiserImp.c ./NativeCodes/lib/${CSIRO_OSTYPE}/libMRF_BK.a \
		-o ./NativeCodes/lib/${CSIRO_OSTYPE}/libMRFOptimiser.${DYLIBSUFFIX} ; fi;

NATIVE_LIB: 
	if [ -d NativeCodes/src ]; \
	then echo "Compiling native codes in " ./NativeCodes/src ;\
	cd ./NativeCodes/src/; make install; cd ../.. ;\
	fi;

# Remove all class files from the project directory. 
# -@cd means ignore complaint if dir doesn't exist; press on
clean: 
	-@cd ./NativeCodes/src && make clean
	rm *.class 

# Remove all native codes 
# -@cd means ignore complaint if dir doesn't exist; press on
cclean: 
	-@cd ./NativeCodes/src && make clean


# Implicit rules
.java.class:
	$(COMPILER) -classpath $(CLASSPATH) $(JAVAOPTIONS)  $?
