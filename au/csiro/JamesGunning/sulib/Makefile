SEISMIC_INVERTER_HOME=../../../..
CLASSPATH = $(SEISMIC_INVERTER_HOME):$(SEISMIC_INVERTER_HOME)/jars/colt.jar

COMPILER = javac
#JAVAOPTIONS = -g -O -deprecation -target 1.5 
JAVAOPTIONS = -g -O -deprecation -Xlint:unchecked
 
CLASSES = CastUtils.class \
	SuSeismicConstants.class \
	SuErrorHandler.class \
	SuSegyFormat.class \
	SuRange.class \
	SuReader.class \
	SuWriter.class \
	TestSuReader.class \
    SuSlowWriteTester.class

.SUFFIXES: .java .class 

all: $(CLASSES) 


# Remove all class files from the project directory. 
clean: 
	rm *.class 


# Implicit rules
.java.class:
	$(COMPILER) -classpath $(CLASSPATH) $(JAVAOPTIONS)  $?

