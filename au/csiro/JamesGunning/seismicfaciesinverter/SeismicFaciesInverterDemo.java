/*************************************************************************
This program module Copyright (C) 2010, Ikon Science AP Limited 
and is licensed under the following License.

Copyright (C) 2010, Ikon Science AP Limited. All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, to any parties other than legitimate licencees of this
software, is not permitted.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

*********************************************************************/
package au.csiro.JamesGunning.seismicfaciesinverter;
import java.io.*;
import java.util.*;
import java.util.Arrays.*;
import java.util.concurrent.*;
import static java.lang.Math.*;

import cern.colt.map.*;

import static au.csiro.JamesGunning.seismicfaciesinverter.SeismicFaciesInverter.InversionStyle.*;

public final class SeismicFaciesInverterDemo
{
  /** 
	  A sample driver of the SeismicFaciesInverter class using
	  external SU big-endian files for seismic and wavelets. 
	  The rock trends are read  from a simple flat ascii file
  */
  public static void main(String argv[])
  {
	SeismicFaciesInverter SFI;
	IOErrorHandler EH = new IOErrorHandler();  
	String classname,s;
	String stacks_str[],stacks_detail[];
	int i,verbosity=1;
	double betaxy=1.5;
	double betaz=0;
	double F0weight = 0.7;
	boolean doMT = false;
	boolean hybridPassOnly = false;
	boolean doZoeppritz =  false;
	boolean doFatti = false;
	boolean computeInitFaciesProbs = false;
	boolean useApproximateEMAtTraces = false;
	boolean doFullEM = false;
	SeismicFaciesInverter.InversionStyle style = BULAND_OMRE; //default

	// for hard data
	String  harddatafile = null;
	PointData[] harddata = null;
	

	// some info for commandline self-doc usage instructions
	classname = ((new Throwable()).getStackTrace())[0].getClassName();
	String usage = "Usage: java "+classname+
	  " stack1.su,wavelet1.su,theta1:stack2.su,wavelet2.su,theta2:.. "
	  +"header_word_x,header_word_y facies_trend_file.txt  [-h -b -f -Z -F -H -EM -E -MT -v -q -P -S]  [-d file]%n"
	  +"    -h       show help%n"
	  +"    -v       for version%n"
	  +"    -b       beta_xy,beta_z to change MRF parameters (default 1.5,0)%n"
	  +"    -f       weight to set facies_0 weight in initial hybrid prior (default 0.7)%n"
	  +"    -Z       for Zoeppritz%n"
	  +"    -F       for Fatti%n"
	  +"    -H       do hybrid inversion pass only (no MRF optimization)%n"
	  +"    -EM      to do full EM algorithm via loopy belief propagation%n"
	  +"    -E       to do *approximate* EM at traces (wrapped around non-linear inversion) before outer MRF step%n"
	  +"    -MT      to use multithreading%n"
	  +"    -q       for quiet running%n"
	  +"    -P       to compute initial-sweep facies probabilities for external use%n"
      +"    -S       to dump scatterplots etc (*very* noisy: use only on single trace data!)%n"
	  +"    -d file. Use point data in named file%n";


	// parse command line
	if (argv.length < 3)
	  {
		// version info, or self-doc
		for (i=0;i<argv.length; i++)
		  {
			if (argv[i].equals("-v")) 
			  {
				EH.println("SeismicFaciesInverter version "+VersionNumber.versionNumber);
			  } 
		  }
		EH.printf(usage);
		System.exit(0);
	  }
	if (argv.length >= 3)
	  {
		// list of *trailing* options
		for (i=3;i<argv.length; i++)
		  {
			if (argv[i].equals("-h"))  {EH.printf(usage);System.exit(0);}
			if (argv[i].equals("-MT")) {doMT = true;}
			if (argv[i].equals("-H"))  {hybridPassOnly = true;}
			if (argv[i].equals("-EM")) {doFullEM = true;}
			if (argv[i].equals("-E"))  {useApproximateEMAtTraces = true;}
			if (argv[i].equals("-Z"))  {doZoeppritz = true; doFatti=false;}
			if (argv[i].equals("-F"))  {doFatti = true; doZoeppritz = false;}
			if (argv[i].equals("-q"))  {verbosity=0;}
			if (argv[i].equals("-S"))  {verbosity=2;}
			if (argv[i].equals("-P"))  {computeInitFaciesProbs=true;}
			if (argv[i].equals("-v")) 
			  {
				EH.println("SeismicFaciesInverter version "+VersionNumber.versionNumber);
				EH.println(usage);
				System.exit(0);
			  } 
			if (argv[i].equals("-f") && (i+1 < argv.length)) 
			  {
				s=argv[i+1];
				try
				  {
					F0weight = Double.parseDouble(s);
				  }
				catch (NumberFormatException e)
				  {
					EH.die_err(s +" is not a number");
				  }
				if (F0weight <= 0 || F0weight>=1.0 ) EH.die_err("weight value must be 0<weight<1%n");
				i++;
			  } 
			if (argv[i].equals("-b") && (i+1 < argv.length)) 
			  {
				String[] sb = argv[i+1].split(",");
				if (sb.length!=2) EH.die_err(argv[i+1] +": argument for -b is not number,number%n");
				try
				  {
					betaxy = Double.parseDouble(sb[0]);
					betaz = Double.parseDouble(sb[1]);
				  }
				catch (NumberFormatException e)
				  {
					EH.die_err(argv[i+1] +" is not number,number%n");
				  }
				if (betaxy < 0 || betaz < 0) EH.die_err("beta values must be >=0%n");
				i++;
			  } 
			if (argv[i].equals("-d") && (i+1 < argv.length)) 
			  {
				harddatafile = argv[i+1];
				i++;
			  } 
		  }
	  }

	// (1) Parse to read in stacks wavelets,angles (seismic bit) & set up simple array stacks
	// split the bit that looks like:   " stack1.su,wavelet1.su,theta1:stack2.su,wavelet2.su,theta2:.. "
	stacks_str = argv[0].split(":");
	int nStacks = stacks_str.length;     // number of stacks
	// Create an array of stacks. 
	Stack[] stacks = new Stack[nStacks]; 
	for (i=0; i<nStacks; i++)
	  {
		// split the bits that look like "stack1.su,wavelet1.su,theta1"
		stacks_detail = stacks_str[i].split(",");  // split argument into: stack1.su wavelet.su angle
		if (stacks_detail.length != 3) 
		  {
			EH.warn("Stack argument is stack1.su,wavelet1.su,theta1. See usage%n");
			EH.die_err(usage);
		  }
		// get SU stack filename
		String stack_filename = stacks_detail[0];
		// get SU wavelet filename
		String wavelet_filename = stacks_detail[1];
		// get stack angle
		double angle_degrees = 0;
		try
		  {
			angle_degrees = Double.parseDouble(stacks_detail[2]);
		  }
		catch (NumberFormatException e)
		  {
			EH.die_err(stacks_detail[2] +" is unintelligible angle in command argument "+stacks_str[i]+"%n");
		  }
		if (angle_degrees<0 || angle_degrees>90)
		  {
			EH.die_err("angle not in[0,90] in command argument "+stacks_str[i]+"%n");
		  }
		stacks[i] = new Stack(stack_filename, wavelet_filename, angle_degrees);
	  }

	//(2) Parse for SU header words to use as x,y geometry cmp tracking
	String[] xywords = argv[1].split(",");
	if (xywords.length !=2) EH.die_err("xy header words not of form word_x,word_y%n");
	// String x_word = xywords[0];   // e.g. "ep"
	// String y_word = xywords[1];   // e.g. "cdp"

	// (3) Read & set up rock-physics trends. These must all end up in a 
	// FaciesTrendInterface implementation
	// Can be done directly from objects in memory, but here we
	// populate from a flat ascii file. This sets up the FaciesTrendInterface
	// For fancy cases where trends change with X,Y, provide a suitable implementation of the
	// method getNewTrends(int X,int Y) in FaciesTrendInterface.
	FaciesTrendInterfaceDemo FTdemo = new FaciesTrendInterfaceDemo();
	String trendsFilename = argv[2];
	if (!FTdemo.parseTrendsFiles(trendsFilename)) EH.die_err("Couldn't get trends from file%n");

	// (4) Set up wavelet stuff for each stack. For each stack, the critical thing is
	// to populate the fields
	// stacks[i].values[]    <- samples array, of ***minimal length***, i.e. chop off any zero precursor,coda etc!
	// stacks[i].n_precursor <- Number of -ve time samples in values[]
	// stack[i].noise_RMS    <- RMS noise amplitude of this stack to be used in inversion

	// Here, we use the builtin readAndSetUpWaveletFromSUFile() for parsing su files that contain wavelets. 
	// But you can populate
	// stacks[i].values[], stacks[i].n_precursor, stack[i].noise_RMS however you like.
	// NB these had all be sensible or you'll get rubbish!
	try
	  {
		for (i=0; i<stacks.length; i++)
		  {
		    stacks[i].readAndSetUpWaveletFromSUFile(stacks[i].wavelet_filename);
		  }
	  }
	catch (Exception e) {throw new RuntimeException("Failed getting wavelets!");}
	
	// (5) Set up some trace providers, which implement TraceProvider
	TraceProvider[] trProviders = new TraceProviderDemo[stacks.length];
	// Make su data readers accessing from disk
	try
	  {
		for (i=0;i<nStacks;i++)
		  {
			trProviders[i] = new TraceProviderDemo(stacks[i].stack_filename,xywords[0],xywords[1]);
		  }
	  }
	catch (Exception e) 
	  {
		throw new RuntimeException("Failed setting up trace providers!");
	  }


	// (6) Set up a class to accept (receive) the inversion results
	InversionReceiverDemo IR = new InversionReceiverDemo();

	// Make a new SeismicFaciesInvert object with this stuff we have set up
	SFI = new SeismicFaciesInverter(stacks,xywords[0],xywords[1],trProviders,FTdemo,IR);


	// Important controlling parameters
	// (A) set inversion style from commandline
	if (doZoeppritz)  style = ISO_ZOEPPRITZ;
	else if (doFatti) style = FATTI;
	else              style = BULAND_OMRE;

	// (B) facies weights in constructing initial hybrid (example only - give user access here...)
	int Nf = FTdemo.getNumberOfFacies();  // number of facies
	FTdemo.setInitialWeights(0, F0weight);            // e.g. if facies[0]=shale, 70% shale weight
	System.out.printf("Initial facies 0 weight = %3g%n",F0weight);
  
	for(i=1;i<Nf;i++) FTdemo.setInitialWeights(i, (1-F0weight)/(Nf-1));  // equal amounts of "others"
	
	// (C) MRF parameters beta* for controlling spatial continuity set by defaults or
	// commandline overrides.

	// (D) Heuristic parameters for controlling the relative spread of the initial Hybrid prior
	InitialisationHeuristics IH = new InitialisationHeuristics(1.0,1.0,1.0);
	IH.classifyOnZpOnlyAtInit = !false;  // see docs
	if (IH.classifyOnZpOnlyAtInit) System.out.printf("Warning! Operating on Z classification only!!%n");
  
	IH.useApproximateEMAtTraces = useApproximateEMAtTraces;  // see docs



	// (7) Read any hard data. Need here only a simple matrix int[Nd][4] of values {i,j,k,facies} of Nd hard data points
	if (harddatafile != null) 
	  {
		System.out.println("Reading: "+harddatafile);
		harddata = PointData.parsePointDataFiles(harddatafile);
	  }

	// Now we're set up. Do the inversion!
	// Don't use verbosity>1 on anything other than single traces! (for docs only)
	if (true)
	  {
		if (!SFI.invert(doMT,hybridPassOnly,doFullEM,computeInitFaciesProbs,
						verbosity,style,IH,betaxy,betaxy,betaz,harddata))
		  {
			EH.die_err("Inversion failed%n"); 
		  }
	  }
	else
	  {
		if (!SFI.invertRelaxed(doMT,computeInitFaciesProbs,
							   verbosity,style,IH,betaxy,betaxy,betaz,harddata))
		  {
			EH.die_err("Inversion failed%n"); 
		  }
	  }

	// Show some demo characteristic outputs
	((InversionReceiverDemo)SFI.IR).doDemoInversionDump("inversion_image.",SFI.Nf,computeInitFaciesProbs);
  }

}
