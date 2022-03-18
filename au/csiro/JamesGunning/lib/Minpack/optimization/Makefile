SEISMIC_INVERTER_HOME=../../../../../..
CLASSPATH = $(SEISMIC_INVERTER_HOME):$(SEISMIC_INVERTER_HOME)/jars/colt.jar

COMPILER = javac
#JAVAOPTIONS = -g -O -deprecation -target 1.5  
JAVAOPTIONS = -g -O -deprecation -Xlint:unchecked

CLASSES = Fmin_methods.class \
	Fmin.class \
	Minpack_f77.class \
	Uncmin_f77.class \
	FminTest.class \
	Uncmin_methods.class \
	Lmder_fcn.class \
	UncminTest_f77.class \
	LmderTest_f77.class \
	Lmdif_fcn.class \
	LmdifTest_f77.class


.SUFFIXES: .java .class 

all: $(CLASSES) 


# Remove all class files from the project directory. 
clean: 
	rm *.class 

# Implicit rules
.java.class:
	javac -classpath $(CLASSPATH) $(JAVAOPTIONS)  $?
