SEISMIC_INVERTER_HOME=../../../..
CLASSPATH = $(SEISMIC_INVERTER_HOME):$(SEISMIC_INVERTER_HOME)/jars/colt.jar:$(SEISMIC_INVERTER_HOME)/jars/FreeHEP.jar

COMPILER = javac
#JAVAOPTIONS = -g -O -deprecation -target 1.5  
# JE FIELD removed 1.5 target to default at Java 13 3/3/2022
JAVAOPTIONS = -g -O -deprecation -Xlint:unchecked -encoding ISO-8859-1

CLASSES = FluidStates.class \
	EventDetector.class \
	FluidUnitsAndContacts.class \
	FundamentalScalingConstants.class \
	GeneticOptimalTimesFinder.class \
	IndependenceSampler.class \
	InversionAnalyser.class \
	LayerProperties.class \
	LocalMode.class \
	ModelDescriptionParser.class \
	ModelFormat.class \
	Model.class \
	ModelPriorDescriptions.class \
	ModelSampler.class \
	ModelMakerQND.class \
	ModelGluer.class \
	OneDSeismicConvolutionalModel.class \
	OptimalTimesFinder.class \
	RandomWalkSampler.class \
	RockandFluidData.class \
	RockandFluidDataParser.class \
	ScriptGenerator.class \
	SeismicInverter.class \
	SeismicModel.class \
	StackData.class \
	SuModelFormat.class \
	TimePinchMap.class \
	TraceFilter.class \
	VersionNumber.class \
	StackedModelInfo.class \
	SparseSpikeInverter.class		

.SUFFIXES: .java .class 

all: $(CLASSES) 

VersionNumber: VersionNumber.class VersionNumber.java
	javac -classpath $(CLASSPATH) $(JAVAOPTIONS) VersionNumber.java

# Remove all class files from the project directory. 
clean: 
	rm *.class 

# Implicit rules
.java.class:
	javac -classpath $(CLASSPATH) $(JAVAOPTIONS)  $?

