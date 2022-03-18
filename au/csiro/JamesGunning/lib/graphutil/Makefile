# CLASSSPATH locally defined
SEISMIC_INVERTER_HOME=../../../../..
JARS=$(SEISMIC_INVERTER_HOME)/jars
CLASSPATH = $(SEISMIC_INVERTER_HOME):$(JARS)/colt.jar:$(JARS)/FreeHEP.jar


COMPILER = javac 
#JAVAOPTIONS = -g -O -deprecation -target 1.5  
JAVAOPTIONS = -g -O -deprecation -Xlint:unchecked

CLASSES =  CanvasPlotter.class  ZoomableCanvas.class TickMarks.class DataPlotter.class


.SUFFIXES: .java .class 

all: $(CLASSES) 


# Remove all class files from the project directory. 
clean: 
	rm *.class 

# Implicit rules
.java.class:
	$(COMPILER) -classpath $(CLASSPATH) $(JAVAOPTIONS)  $?
