# Platform dependent things in this include....
# i.e. provide one such file for each desired OS
include Makefile.${CSIRO_OSTYPE}

# CLASSSPATH locally defined
SEISMIC_INVERTER_HOME=../../../../..
CLASSPATH = $(SEISMIC_INVERTER_HOME):$(SEISMIC_INVERTER_HOME)/jars/colt.jar

#JAVAOPTIONS = -target 1.5
JAVAOPTIONS = -Xlint:unchecked

# CLASSSPATH locally defined
COPTIONS = -O2 

ATLASOPTS = -L${ATLAS_LDPATH} -lcblas -latlas

CLASSES = MutableInteger.class \
		PowDoubleFunction.class \
		SortableNumbers.class \
		SortUtils.class \
		Util.class \
		FileUtil.class \
		ArrayUtils.class \
		GeophysicsUtils.class \
		DebugPackageDumper.class \
		MathUtil.class \
		LineSplitter.class \
		JNIPathUtil.class \
		BlasLapackUtil.class \
		IntShortPair.class \
		DiffN.class 

all: $(CLASSES) MathUtil BlasLapackUtil

MathUtil: MathUtilImp.c
	javac -classpath $(CLASSPATH) $(JAVAOPTIONS) MathUtil.java
	# Note full package name!! for header
	javac -h -jni -classpath ${CLASSPATH} MathUtil.java
#	javah -jni -classpath ${CLASSPATH} au.csiro.JamesGunning.lib.util.MathUtil
	# Note here that having the .c files *first* is important for linking
	cc $(COPTIONS) ${CSHAREDLIBFLAG} ${INCLUDEPATH} MathUtilImp.c -o ./${CSIRO_OSTYPE}/libMathUtil.${DYLIBSUFFIX}

BlasLapackUtil: BlasLapackUtilImp.c
	javac -classpath $(CLASSPATH) $(JAVAOPTIONS) BlasLapackUtil.java
	# Note full package name!! for header
	javac -h -jni -classpath ${CLASSPATH}:.. BlasLapackUtil.java
#	javah -jni -classpath ${CLASSPATH}:.. au.csiro.JamesGunning.lib.util.BlasLapackUtil
	# Note here that having the .c files *first* is important for linking
	cc $(COPTIONS) ${ATLASOPTS} ${CSHAREDLIBFLAG} ${INCLUDEPATH} BlasLapackUtilImp.c -o ./${CSIRO_OSTYPE}/libBlasLapackUtil.${DYLIBSUFFIX}

.SUFFIXES: .java .class 

# Remove all class files from the project directory. 
clean: 
	rm *.class 

# Implicit rules
.java.class:
	javac -classpath $(CLASSPATH) $(JAVAOPTIONS)  $?


