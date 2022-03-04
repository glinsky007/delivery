SEISMIC_INVERTER_HOME=../../../..
CLASSPATH = $(SEISMIC_INVERTER_HOME):$(SEISMIC_INVERTER_HOME)/jars/colt.jar:$(SEISMIC_INVERTER_HOME)/jars/FreeHEP.jar


COMPILER = javac
#JAVAOPTIONS = -g -O -deprecation -target 1.5  
JAVAOPTIONS = -g -O -deprecation -Xlint:unchecked -XDignore.symbol.file

CLASSES = \
 ASCIIfileReader.class \
 CheckshotAndMarkerData.class \
 CheckshotAndMarkerDefinitions.class \
 CheckshotReader.class \
 ConvolutionalModel.class \
 DataBootstrapper.class \
 ExtractionViewer.class \
 FundamentalConstants.class \
 GeneralWellInfo.class \
 GEOEASCheckshotReader.class \
 GEOEASMarkerReader.class \
 GEOEASWellLogReader.class \
 GEOEASWellSurveyReader.class \
 Geometry.class \
 KeyWords.class \
 LogData.class \
 LogPredictor.class \
 MarkerReader.class \
 MLgraphingData.class \
 ModeFinder.class \
 Model.class \
 ModelVariables.class \
 MultiModelSetUp.class \
 ParameterFileParser.class \
 Petrophysics.class \
 Property.class \
 SegmentedLogData.class \
 SeismicStackInfo.class \
 TimeToDepthMap.class \
 UTMConversionInfo.class \
 UTM.class \
 VersionNumber.class \
 WaveletExtractor.class \
 Wavelet.class \
 WaveletPrior.class \
 WellLogDefinitions.class \
 WellLogReader.class \
 WellSurveyDepthConverter.class \
 WellSurveyReader.class 





.SUFFIXES: .java .class 

all: $(CLASSES) 


# Remove all class files from the project directory. 
clean: 
	rm *.class 

# Implicit rules
.java.class:
	javac -classpath $(CLASSPATH) $(JAVAOPTIONS)  $?
