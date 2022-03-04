# Platform & compiler-specific things enter via this include....
# i.e. provide one such file for each desired OS
include Makefile.${CSIRO_OSTYPE}

CLASSES = CSEMkernel.class TwoDApproximateInverter.class
#JAVAOPTIONS = -target 1.5
JAVAOPTIONS = -Xlint:unchecked
all: $(CLASSES) TwoDApproximateInverter

TwoDApproximateInverter: CSEMkernel.c CSEMkernelImp.c
	javac -h -jni -classpath ${CLASSPATH} au.csiro.JamesGunning.CSEM.TwoDinversion.CSEMkernel
#	javah -jni -classpath ${CLASSPATH} au.csiro.JamesGunning.CSEM.TwoDinversion.CSEMkernel
	cc $(COPTIONS) ${CSHAREDLIBFLAG} ${INCLUDEPATH} -lm Filters.c CSEMkernel.c CSEMkernelImp.c -o ./${CSIRO_OSTYPE}/libCSEManisoKernel.${JNILIBSUFFIX}

.SUFFIXES: .java .class 

# Remove all class files from the project directory. 
clean: 
	rm *.class 

# Implicit rules
.java.class:
	javac -g -classpath $(CLASSPATH) $(JAVAOPTIONS)  $?
