# CLASSSPATH locally defined
COMPILER = javac
#JAVAOPTIONS = -g -O -deprecation -target 1.5  
JAVAOPTIONS = -g -O -deprecation -Xlint:unchecked

CLASSES = ErrorHandler.class \
		DeliveryLicense.class \
		OptionsParser.class \
		XmlUtils.class

.SUFFIXES: .java .class 

all: $(CLASSES) 


# Remove all class files from the project directory. 
clean: 
	rm *.class 

# Implicit rules
.java.class:
	javac -classpath $(CLASSPATH) $(JAVAOPTIONS)  $?

