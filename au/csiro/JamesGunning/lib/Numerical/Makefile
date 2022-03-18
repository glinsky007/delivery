SEISMIC_INVERTER_HOME=../../../../..
CLASSPATH = $(SEISMIC_INVERTER_HOME):$(SEISMIC_INVERTER_HOME)/jars/colt.jar

COMPILER = javac
#JAVAOPTIONS = -g -O -deprecation -target 1.5  
JAVAOPTIONS = -g -O -deprecation -Xlint:unchecked

CLASSES =  BenchMarkLA.class \
	 CholeskyInverse.class \
	 CholeskyRightDecomposition.class \
	 DenseDoubleMatrix1D.class \
	 DenseDoubleMatrix2D.class \
	 DenseDoubleMatrix3D.class \
	 DenseFloatMatrix2D.class \
	 DenseIntMatrix2D.class \
	 FFT.class \
	 Hypercube.class \
	 IntervalBisectionEnumerator.class\
	 LinearInterpolation.class \
	 MachineConstants.class\
	 MatrixInterface2D.class \
	 MatrixInterface3D.class \
	 ModifiedCholeskyLeftDecomposition.class \
	 ModifiedCholeskyRightDecomposition.class \
	 NativeArraySpeedTest.class \
	 Partitions.class \
	 PropertyMapper.class \
	 SparseDoubleMatrix2D.class \
	 Spline.class \
     FunctionAndDerivative.class \
	 NewtonRaphsonRootFinder.class \



.SUFFIXES: .java .class 

all: $(CLASSES) 


# Remove all class files from the project directory. 
clean: 
	rm *.class 


# Implicit rules
.java.class:
	$(COMPILER) -classpath $(CLASSPATH) $(JAVAOPTIONS)  $?

