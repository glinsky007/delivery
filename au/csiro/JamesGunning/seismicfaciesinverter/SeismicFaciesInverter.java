/*************************************************************************
This program module Copyright (C) 2010, CSIRO and is licensed
under the following License.

Copyright (C) 2010, CSIRO. All rights reserved.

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

public final class SeismicFaciesInverter
{
  public static enum InversionStyle {FATTI,BULAND_OMRE, ISO_ZOEPPRITZ};

  public static int MAX_OUTER_ITS = 2000;  // FIXME What here?
  public static int MAX_ALPHA_CYCLES = 5;
  public static double EPS_BPP=1e-4;
  public static float LBBP_ORDERING_PENALTY = 1e-3f; // 0.01f

  boolean useDataLBBP = true;
 
  boolean debugDumpMemberships = false;      // to get "memberships*" debug files
  int verbosity=0;

  /**
	 fraction of total age of trace section for allowing age-mismatch
	 connectivity at edge of system. Just less than a full mean-delta-t
  */
  public static double T_AGE_EPS = 0.75;
  
  IOErrorHandler EH = new IOErrorHandler();  
  FaciesTrendInterface FTI=null;
  int nStacks=0;
  Stack[] stacks=null;   
  TraceProvider[] trProviders = null;
  int Ntr=0;    // number of trace-locations
  int Np=0;     // number of pixels
  int Nf=0;     // number of facies
  float chisq;  // overall optimisation
  ArrayList<TrGeom>trGeomList = null; // structure containing geometry
  int Isize,Jsize;

  // receiver for results
  InversionReceiver IR=null;

  // Information for trace-array geometry
  int imin,imax,jmin,jmax;
  int di,dj;
  int[][] p_top;
  // for MRFOptimiser
  int[] xnbrs = null;  // nbr indices
  int[] ynbrs = null;
  int[] znbrs = null;

  // for BPP
  boolean doBBP = false;
  boolean doGC_EM = false;

  int[][] nbrs=null;
  float[][] Bmf=null;
  boolean useConvMembershipTest = true;
  float[][] Bmf_old=null;  // allocated and used only if useConvMembershipTest

  // for relaxation
  RIInfo rIInfo = null;

  // working array of labels
  byte[] labels;

  // trace header words only needed for demo code
  String x_word,y_word;

  // multithreading info
  boolean MT=false;
  int NTHREAD;
  double chisqt;

  /**
	 SeismicFaciesInverter constructor. Setup is complicated, so see the main
	 discussion in <b>SeismicFaciesInversion.pdf</b>, plus the demonstration 
	 implementation code in SeismicFaciesInverterDemo.java
  */
  public SeismicFaciesInverter(Stack[] stacks,String x_word,String y_word,
							   TraceProvider[] tpi,
							   FaciesTrendInterface fti,
							   InversionReceiver ir)
  {
	NTHREAD = Runtime.getRuntime().availableProcessors();
  
	// assign stacks
	this.stacks = stacks;
	this.nStacks = stacks.length;
	// header words
	this.x_word = x_word;
	this.y_word = y_word;
	// trace providers
	trProviders = tpi;
	// trend interface
	this.FTI = fti;
	// receiver interface
	IR = ir;
  }
  
  
  /**
	 "Relaxed" SeismicFaciesInverter solver. Discrete parameters
	 relaxed to [0<= gamma <=1] indicators, with freezing outer loop
	 to force gammas to endpoints
  */
  public boolean invertRelaxed(boolean doMT,
							   final boolean computeFaciesProbs,
							   int verbosity, SeismicFaciesInverter.InversionStyle style,
							   InitialisationHeuristics IH,
							   double betax,double betay,double betaz,PointData[] harddata)
  {
	int i,j,k,l,i_tr,p,q,len,i_th;
	short drt;
	float chisq_old=Float.MAX_VALUE;
	double ep,chisqM,u;
	char code;
	long tTOT=0,tMRF=0,trCOUNT=0;
	double grad[];

	TrGeom TG,TGn;
	TraceProvider _trP;

	// verboseness
	this.verbosity = verbosity;
	// Multithreading?
	MT = doMT;

	// Mean-sq angle hack to approximate vs marginals
	IH.computeMSstackAngleHack(stacks);

	// Set up number of facies from already setup facies-trends array
	Nf = FTI.getNumberOfFacies();

	// Set up geometry from first stack (Npixels etc)
	_trP= trProviders[0];
	setUpGeometry(_trP,true);  // not BBP, but need full nbrs

	// setup handling for hard data
	setUpHardDataHandling(harddata);
	
	// set up ordering. Defaults to all--possible (zeros)
	final int[] impose_vert_ordering = new int[Nf];
	for(i=0;i<Nf;i++)
	  {
		impose_vert_ordering[i] = FTI.isFaciesOrderable(i) ? 1 : 0;
	  }
 	
	initialiseBBP();
	// initialise info for relaxed MRF optimization
	rIInfo = new RIInfo(Nf,Ntr);
	populateReducedB(rIInfo,betax,betay,betaz,impose_vert_ordering);


	// Now, major inversion loop 
	// (2) set up *unrolled* arrays of costs, cost for pixel p, label l
	final float[] p_costs = new float[Np * Nf];

	// space for large gradient. 3 props + plus (Nf-1) memberships per pixel
	grad = new double[(3+(Nf-1))*Np];

	// alloc space for "labels"
	labels = new byte[Np];

	// make a new optimiser set
	Thread[] threads = null;
	int nThreads = MT ? NTHREAD : 1;
	final Optimiser[] opt= new Optimiser[nThreads];
	for(i=0;i<nThreads;i++) opt[i] = new Optimiser(verbosity,style,stacks,Nf,IR,IH,Bmf);
	if (!MT) threads = new Thread[1]; 		


	for (int i_outer=0;i_outer<MAX_OUTER_ITS;i_outer++)
	  {
		// Gauss-Newton step for the "m" components.
		// Invert using current memberships to get rock properties
		EH.printf("Performing continuous model optimization (delta-m)...%n");
		// rewind trace-providers & find conditional ML impedances for each trace
		for (i=0;i<nStacks;i++) trProviders[i].rewind();
		
		chisqM=0.0;
		chisqt=0.0;
		final boolean init = (i_outer==0);
		for (boolean done = false;;)
		  {
			// parallel, possibly multithreaded optimiser for properties at each trace, given current
			// facies labels
			if (MT) 
			  {
				threads = new Thread[nThreads];
			  }
			for (i_th=0; i_th<nThreads; i_th++) 
			  {			
				// read in stacks
				// seismic reflectivity amplitudes S[i_thread][j_stack][k_sample]
				final float[][] S = new float[nStacks][]; 					
				final TraceInversionInfo tII = new TraceInversionInfo();
				final int kstart = _trP.getStartIndex();	
				len = _trP.getLength();
				for(j=0;j<nStacks;j++) 
				  {
					float[] _S = trProviders[j].getTrace();
					if (_S==null) break;
					S[j] = new float[len];
					System.arraycopy(_S,kstart,S[j],0,len);
				  }

				if (S[0]!=null) 
				  {
					// have data. set up & pass in info for inversion
					final byte[] t_labels = getCurrentTraceLabels(_trP);
					// time-start of current trace
					tII.k_start = _trP.getStartIndex();
					tII.iX = _trP.getX();
					tII.jY = _trP.getY();					
					tII.p_top = p_top[(tII.iX-imin)/di][(tII.jY-jmin)/dj]; 

					final int kMax = len;
					// indexing for pixel number at top of trace in p_costs array
					// final int pTop = Nf*tII.p_top; 
					final Optimiser _oi = opt[i_th];
					final int _iouter = i_outer;
					// update trends if need be 
					_oi.setCurrentTrends(FTI.getNewTrends(tII.iX,tII.jY));
					
					if (MT)
					  {
						threads[i_th] = new Thread(new Runnable() 
						  {
							public void run() 
							{
							  // properties are saved in IR within this call
							  _oi.solveAndComputeFaciesProbs(init,computeFaciesProbs,
															 _iouter,S,t_labels,tII,
															 kMax,p_costs);
							  addChisq(tII);
							}
						  });
					  }
					else
					  {
						// same-thread version
						long t=System.nanoTime();
						_oi.solveAndComputeFaciesProbs(init,computeFaciesProbs,
													   _iouter,S,t_labels,tII,kMax,p_costs);
						tTOT += System.nanoTime()-t; trCOUNT++;
						chisqM += tII.chisq;
					  }
				  }
				else 
				  {
					// seismic exhausted
					done=true; 
					if (MT) threads[i_th]=null;
				  }
			  }
			if (MT) 
			  {
				long t=System.nanoTime();
				startAndJoin(threads); // Do the work!
				tTOT += System.nanoTime()-t;
				trCOUNT += nThreads;
				chisqM = chisqt;
			  }
			if (done) break;
		  }
		
		// Gradient
		int ix,jx,iJ;	   
		int Nfm1 = Nf-1;
		Arrays.fill(grad,0);

		// (2) Gradient wrt memberships

		for(i_tr=0;i_tr<Ntr;i_tr++)  // i=from pixel, itr = trace counter
		  {
			TG = trGeomList.get(i_tr);
			ix = (TG.i-imin)/di; jx = (TG.j-jmin)/dj;
			imax = p_top[ix][jx]+TG.length;
			for (i=p_top[ix][jx]; i<imax; i++)  // pixel number of top pixel in this trace
			  {
				// (1) contributions from relaxed MRF bits (linear/quadratic gamma terms)
				int off_i = 3*Np + Nfm1*i; // start of gamma block in joint model vector
				// loop over neighbours...
				for(iJ=0;iJ<6;iJ++)
				  {
					k = nbrs[i][iJ];
					if (k < 0) continue;
					// here, node i with neighbour k
					int off_j = 3*Np + Nfm1*k;
					double[][] _B = rIInfo.Bmrf[iJ];
					float[] _gam = Bmf[k];
					for (p=0;p<Nfm1;p++) 
					  {
						for (q=0,u=0.0; q<Nfm1; q++) 
						  {
							u += _B[p][q] * _gam[q];
						  }
						grad[off_i+p] += 2*u + rIInfo.gI[iJ][p];
						grad[off_j+p] += rIInfo.gJ[iJ][p];
					  }
				  }
				// (2) contributions from mixed term with reweighted prior
				for (p=0;p<Nfm1;p++) 
				  {
					grad[off_i+p] += p_costs[i*Nf+p];
				  }
			  }
		  }
		
		// pass of current labels to receiving structure
		for(i_tr=0;i_tr<Ntr;i_tr++)
		  {
			TG = trGeomList.get(i_tr);
			i = (TG.i-imin)/di; j = (TG.j-jmin)/dj;
			k = p_top[i][j];                                // pixel number of top pixel in this trace
			byte[] _labels = new byte[TG.length];           // length of invertible sample set in trace 
			System.arraycopy(labels,k,_labels,0,TG.length); // make copy of these labels
			IR.takeLabels(TG.i,TG.j,_labels);
		  }


		// manage chisq somehow.....
		chisq_old = chisq;
	  } // i_outer


	// Possible dump of image
	// dumpImageRepresentation(labels,false,null);
	EH.printf("Mstep Optimisation time/trace (ms)= %2g , Total Mstep solve time(s)= %2g"+
			  " Total MRF or LBBP optimization time(s)= %2g%n", tTOT/(1e6*trCOUNT),(tTOT*1e-9),(tMRF*1e-9));
	
	
	// finish up trace providers (close any files etc)
	try
	  {
		for (i=0;i<nStacks;i++) trProviders[i].finish();  	  
	  }
	catch (Exception e) {return false;}
	return true;
  }




  /**
	 SeismicFaciesInverter solver. See the main
	 pdf writeup  plus the demonstration 
	 implementation code in SeismicFaciesInverterDemo.java
  */
  public boolean invert(boolean doMT, boolean hybridPassOnly,
						boolean doFullEM,
						final boolean computeFaciesProbs,
						int verbosity, SeismicFaciesInverter.InversionStyle style,
						InitialisationHeuristics IH,
						double betax,double betay,double betaz, PointData[] harddata)
  {
	int i,j,k,l,i_tr,i_th,len,p;
	short drt;
	float chisq_old=Float.MAX_VALUE;
	double w0,a0;        // effective abundance 0, true abundance state 0
	double ep,chisqM;
	char code;
	long tTOT=0,tMRF=0,trCOUNT=0;

	TrGeom TG,TGn;
	TraceProvider _trP;

	//au.csiro.JamesGunning.lib.util.Util.writeGDBJavaScript();
	//au.csiro.JamesGunning.lib.util.Util.getStdinUserPrompt();


	// First check native code is available
	if (!hybridPassOnly && !MRFOptimiser.haveNativeLibrary())
	  {
		EH.warn("Native MRF optimiser library not found ! Bailing early%n");
		return false;
	  }

	// Kmeans or EM?
	doBBP = doFullEM;  
	// verboseness
	this.verbosity = verbosity;
	// Multithreading?
	MT = doMT;

	// set up step-response optimal separation estimate from stack 0's wavelet
	IH.computeWaveletandLatticeSpacingCharacter(stacks[0].values);

	// Mean-sq angle hack to approximate vs marginals
	IH.computeMSstackAngleHack(stacks);

	// Approximate EM pass incompatible with Hybrid only: impose...
	//if (hybridPassOnly) IH.useApproximateEMAtTraces=false;

	// Set up number of facies from already setup facies-trends array
	Nf = FTI.getNumberOfFacies();

	// Set up geometry from first stack
	_trP= trProviders[0];
	setUpGeometry(_trP,doBBP);

	// set up proportions control
	LBBPTools Ltool = new LBBPTools(0,Nf,Isize!=1,Jsize!=1,true,EH);
	a0 = w0 = -1;

	// setup handling for hard data
	setUpHardDataHandling(harddata);
	
	// set up ordering. Defaults to all--possible (zeros)
	final int[] impose_vert_ordering = new int[Nf];
	for(i=0;i<Nf;i++)
	  {
		impose_vert_ordering[i] = FTI.isFaciesOrderable(i) ? 1 : 0;
	  }
 
	// Choose style

	if (doBBP || doGC_EM)
	  {
		initialiseBBP();
	  }

	// Now, major inversion loop 

	// (2) set up *unrolled* arrays of costs, cost for pixel p, label l
	final float[] p_costs = new float[Np * Nf];
	final float[] V_costs = null;
	float p_costs_min;
	float[] data_and_sm_cost = new float[2];

	// Major alternating EM-type algorithm outer loop 

	// alloc space for "labels"
	labels = new byte[Np];

	// make a new optimiser set

	Thread[] threads = null;
	int nThreads = MT ? NTHREAD : 1;
	final Optimiser[] opt= new Optimiser[nThreads];
	for(i=0;i<nThreads;i++) opt[i] = new Optimiser(verbosity,style,stacks,Nf,IR,IH,Bmf);
	if (!MT) threads = new Thread[1]; 		


	for (int i_outer=0;i_outer<MAX_OUTER_ITS;i_outer++)
	  {
		// M step. Invert using current labels to get rock properties
		EH.printf("Performing continuous model optimization (M-step)...%n");
		// rewind trace-providers & find conditional ML impedances for each trace
		for (i=0;i<nStacks;i++) trProviders[i].rewind();
		
		chisqM=0.0;
		chisqt=0.0;
		final boolean init = (i_outer==0);
		for (boolean done = false;;)
		  {
			// parallel, possibly multithreaded optimiser for properties at each trace, given current
			// facies labels
			if (MT) 
			  {
				threads = new Thread[nThreads];
			  }
			for (i_th=0; i_th<nThreads; i_th++) 
			  {			
				// read in stacks
				// seismic reflectivity amplitudes S[i_thread][j_stack][k_sample]
				final float[][] S = new float[nStacks][]; 					
				final TraceInversionInfo tII = new TraceInversionInfo();
				final int kstart = _trP.getStartIndex();	
				len = _trP.getLength();
				for(j=0;j<nStacks;j++) 
				  {
					float[] _S = trProviders[j].getTrace();
					if (_S==null) break;
					S[j] = new float[len];
					System.arraycopy(_S,kstart,S[j],0,len);
				  }

				if (S[0]!=null) 
				  {
					// have data. set up & pass in info for inversion
					final byte[] t_labels = getCurrentTraceLabels(_trP);
					// time-start of current trace
					tII.k_start = _trP.getStartIndex();
					tII.iX = _trP.getX();
					tII.jY = _trP.getY();					
					tII.p_top = p_top[(tII.iX-imin)/di][(tII.jY-jmin)/dj]; 

					final int kMax = len;
					// indexing for pixel number at top of trace in p_costs array
					// final int pTop = Nf*tII.p_top; 
					final Optimiser _oi = opt[i_th];
					final int _iouter = i_outer;

					// update trends if need be 
					FaciesTrend[] FT = FTI.getNewTrends(tII.iX,tII.jY);
					_oi.setCurrentTrends(FT);

					// readjust local proportions.
					if (FT[0].initialWeight != a0)
					  {
						a0 = FT[0].initialWeight;
						w0 = Ltool.setAbundance0ByFixedPoint(betax,betay,betaz,a0);
						if (w0 < 0) // phase transition
						  {
							// safe default
							w0 = 1.0/Nf;
							EH.warn("Proportions not settable: phase transition?%n");
						  }
						EH.warn("Proportion setting: w0=%5f%n",w0);
					  }
					tII.w0 = w0; // info passed down via tII...

					if (MT)
					  {
						threads[i_th] = new Thread(new Runnable() 
						  {
							public void run() 
							{
							  // properties are saved in IR within this call
							  _oi.solveAndComputeFaciesProbs(init,computeFaciesProbs,
															 _iouter,S,t_labels,tII,
															 kMax,p_costs);
							  addChisq(tII);
							}
						  });
					  }
					else
					  {
						// same-thread version
						long t=System.nanoTime();
						_oi.solveAndComputeFaciesProbs(init,computeFaciesProbs,
													   _iouter,S,t_labels,tII,kMax,p_costs);
						tTOT+=System.nanoTime()-t; trCOUNT++;
						chisqM += tII.chisq;
					  }
				  }
				else 
				  {
					// seismic exhausted
					done=true; 
					if (MT) threads[i_th]=null;
				  }
			  }
			if (MT) 
			  {
				long t=System.nanoTime();
				startAndJoin(threads); // Do the work!
				tTOT += System.nanoTime()-t;
				trCOUNT += nThreads;
				chisqM = chisqt;
			  }
			if (done) break;
		  }

		// penalties for hard data terms
		adjustCostsForHardData(p_costs,harddata);		


		// "E step". 

		// dumpImageRepresentation(labels,true,p_costs,Bmf);
		if (hybridPassOnly)
		  {
			// pass of flagged Nf labels to receiving structure
			for(i_tr=0;i_tr<Ntr;i_tr++)
			  {
				TG = trGeomList.get(i_tr);
				byte[] _labels = new byte[TG.length];           // length of invertible sample set in trace 
				Arrays.fill(_labels,(byte)Nf);
				IR.takeLabels(TG.i,TG.j,_labels);
			  }
			// convergence should break immediately
			break;
		  }
		if (!doBBP && !doGC_EM)
		  {
			// Standard full greedy graph-cut method
			// First ensure all costs are +ve, save offset required
			p_costs_min = makeCostsAllPositive(p_costs);

			// MRF optimiser!
			EH.printf("Performing MRF discrete optimization...%n");
			long t=System.nanoTime();
			code = MRFOptimiser.solveOptimisationProblem(1,MAX_ALPHA_CYCLES,Np,Nf,xnbrs,ynbrs,znbrs,
														 (float)betax,(float)betay,(float)betaz,
														 p_costs,(float[])null,impose_vert_ordering,
														 labels,data_and_sm_cost);
			tMRF += System.nanoTime()-t;

			EH.printf("Returned code=%d, Ed=%8g Es=%8g%n",(int)code,data_and_sm_cost[0],data_and_sm_cost[1]);
			//System.exit(0); // convergence
			// pass of current labels to receiving structure
			for(i_tr=0;i_tr<Ntr;i_tr++)
			  {
				TG = trGeomList.get(i_tr);
				i = (TG.i-imin)/di; j = (TG.j-jmin)/dj;
				k = p_top[i][j];                                // pixel number of top pixel in this trace
				byte[] _labels = new byte[TG.length];           // length of invertible sample set in trace 
				System.arraycopy(labels,k,_labels,0,TG.length); // make copy of these labels
				IR.takeLabels(TG.i,TG.j,_labels);
			  }
			// recover original cost
			chisq = data_and_sm_cost[0]; // data
			chisq += data_and_sm_cost[1] + (p_costs.length * p_costs_min);
			if (i_outer>0 && (abs(chisq_old-chisq) < 0.1)) break;			
			chisq_old = chisq;
		  }
		else if (doBBP)
		  {
			// Full EM method
			// get marginals by belief propagation
			EH.printf("Performing LBBP E-step...%n");
			long t=System.nanoTime();
			code = updateMarginalsByBBP(betax,betay,betaz,impose_vert_ordering,p_costs,i_outer);
			tMRF += System.nanoTime()-t;

			EH.printf("Bayesian (EM) sum-product LBP: Returned code=%d%n",(int)code);


			// pass of current labels to receiving structure
			float pM;
			for(i_tr=0;i_tr<Ntr;i_tr++)
			  {
				TG = trGeomList.get(i_tr);
				i = (TG.i-imin)/di; j = (TG.j-jmin)/dj;
				k = p_top[i][j];                                // pixel number of top pixel in this trace
				byte[] _labels = new byte[TG.length];           // length of invertible sample set in trace 
				
				// simple "maximum likelihood labelling"
				for (j=0,i=k; j<TG.length; i++,j++)
				  {
					float[] _gam = Bmf[i];
					for(p=0,pM=0.0f; p<Nf; p++) 
					  {
						if (_gam[p]>pM) { pM = _gam[p]; labels[i]=(byte)p;} 
					  }
				  }
				System.arraycopy(labels,k,_labels,0,TG.length); // make copy of these labels
				IR.takeLabels(TG.i,TG.j,_labels);
			  }

			// since the chisq is a *component* of the full chisq, it's not guaranteed to decrease. But
			// changes will shrink as the algorithm converges. Thus test |delta_chisq|/|chisq|		
			ep = (chisq_old!=0.0) ? abs((chisqM-chisq_old)/chisq_old) : -1.0;
			EH.printf("Bayes belief prop.: returned code=%d, E=%8g |dE/E|=%8g%n",(int)code,chisqM,ep);

			float dGamMax=0f;
			if (useConvMembershipTest)
			  {
				// optional check of converged memberships
				for(i=0;i<Np;i++)
				  {
					for (j=0;j<Nf;j++) dGamMax = max(dGamMax, abs(Bmf[i][j] - Bmf_old[i][j]));
				  }
				EH.printf("iter %d, max(delta_gamma) (maximum change of memberships) %5g%n",i_outer,dGamMax);
				for(i=0;i<Np;i++) System.arraycopy(Bmf[i],0,Bmf_old[i],0,Nf);
			  }

			// termination criteria based on stable memberships
			//if ((i_outer>0) && (chisq_old!=0.0) && (ep < EPS_BPP)) 
			if ((i_outer>0) && (chisq_old!=0.0) && (dGamMax < EPS_BPP)) 
			  {
				EH.printf("FIXME BPP EPS TERM\n");
				break; 
			  }
			chisq_old = (float)chisqM;
		  } // doBBP
		else 
		  {
			// doGC_EM = hybrid method:
			// Start at mongrel; use LBBP membership idea to weight means & precisions in OLS M step
			// Update memberships Bmf[] by lambda-damped steps in direction of labelling suggested by Graph-cut method :-)
			// (1) Damping parameter (use this fraction of graph-cut suggested label)
			float lambda = 0.2f;

			// First ensure all costs are +ve, save adjustment
			p_costs_min = makeCostsAllPositive(p_costs);

			// MRF optimiser!
			EH.printf("Performing damped hybrid EM discrete optimization...%n");
			long t=System.nanoTime();
			code = MRFOptimiser.solveOptimisationProblem(1,MAX_ALPHA_CYCLES,Np,Nf,xnbrs,ynbrs,znbrs,
														 (float)betax,(float)betay,(float)betaz,
														 p_costs,(float[])null,impose_vert_ordering,
														 labels,data_and_sm_cost);
			tMRF += System.nanoTime()-t;

			EH.printf("Returned code=%d, Ed=%8g Es=%8g%n",(int)code,data_and_sm_cost[0],data_and_sm_cost[1]);

			for(i_tr=0;i_tr<Ntr;i_tr++)
			  {
				TG = trGeomList.get(i_tr);
				i = (TG.i-imin)/di; j = (TG.j-jmin)/dj;
				k = p_top[i][j];                         // pixel number of top pixel in this trace

				// move memberships in direction of GC labelling, but damped
				for (j=0,i=k; j<TG.length; i++,j++)
				  {
					float[] _gam = Bmf[i];
					for(p=0; p<Nf; p++) 
					  {
						// weighted average of old membership and GC suggested value: kronecker_delta(p,labels[i])
						_gam[p] = (1.0f-lambda)*_gam[p] + lambda * ((labels[i]==(byte)p) ? 1 : 0); // membership state p, pixel i
					  }
					//EH.printf("MMM %d %g\n",j,_gam[0]);
				  }
				//EH.printf("MMM\n");
				byte[] _labels = new byte[TG.length];           // length of invertible sample set in trace 
				System.arraycopy(labels,k,_labels,0,TG.length); // make copy of these labels
				IR.takeLabels(TG.i,TG.j,_labels);
			  }
			// termination criteria 
			// since the chisq is a *component* of the full chisq, not guaranteed to decrease. But
			// changes will shrink as the algorithm converges. Thus test |delta_chisq|/|chisq|
			ep = (chisq_old!=0.0) ? abs((chisqM-chisq_old)/chisq_old) : -1.0;
			if ((i_outer>0) && (chisq_old!=0.0) && (ep < EPS_BPP)) 
			  {
				EH.printf("FIXME GC_EM EPS TERM");
				break; 
			  }
			chisq_old = (float)chisqM;
		  }
	  } // i_outer


	// Possible dump of image
	// dumpImageRepresentation(labels,false,null);
	EH.printf("Mstep Optimisation time/trace (ms)= %2g , Total Mstep solve time(s)= %2g"+
			  " Total MRF or LBBP optimization time(s)= %2g%n", tTOT/(1e6*trCOUNT),(tTOT*1e-9),(tMRF*1e-9));
	
	
	// finish up trace providers (close any files etc)
	try
	  {
		for (i=0;i<nStacks;i++) trProviders[i].finish();  	  
	  }
	catch (Exception e) {return false;}
	return true;
  }

  synchronized void addChisq(TraceInversionInfo tII)
  {
	chisqt += tII.chisq;
  }

  private float makeCostsAllPositive(float[] p_costs)
  {
	int k,len;	
	len = p_costs.length-1;
	float p_costs_min = p_costs[len];
	for(k=len; k>=0; k--) p_costs_min = min(p_costs_min,p_costs[k]);		  
	for(k=len; k>=0; k--) p_costs[k] -= p_costs_min;
	return p_costs_min;
  }

  /**
	 For usages which are interested in the overall optimum quality as a function of various
	 free parameters (e.g. initial labelling strategy, beta* etc), this returns the final
	 chisq after a successful invert() call
  */
  float getPostInversionChisq()
  {
	return chisq;
  }
  
  /**
	 This major routine involves a single pass over all traces to read
	 the geometry detail, count size of inversion volume, set up indexing to
	 neighbours in the MRF etc. No inversion work done, but lots of set-ups.
	 Geometry is settable up from traces in first "Stack" so this routine is called with
	 reference to first stack reader. It is rewound here.
  */
  void setUpGeometry(TraceProvider _trP,boolean setFullNbrs)
  {
	int i,j,k,kk,ks,l,p,pn,pp,ppN,ktop=0,i_tr,TGnl;
	boolean found=false;
	double t,tN,tNn=0,dt=0,tAge_eps=0;
	TrGeom TG,TGn;

	trGeomList = new ArrayList<TrGeom>();
	OpenIntIntHashMap imap = new OpenIntIntHashMap();
	OpenIntIntHashMap jmap = new OpenIntIntHashMap();
	imin=jmin=Integer.MAX_VALUE;
	imax=jmax=-Integer.MAX_VALUE;
	for(;;)
	  {
		// loop over first stack, construct geometry from it
		if (_trP.getTrace() == null) break;
		i = _trP.getX();
		j = _trP.getY();
		// ktop = _trP.getTopIndex();
		ks   = _trP.getStartIndex();
		l    = _trP.getLength();
		float[] age = new float[l];
		// save ages in zero--offset array age corresponding to samples ks to ks+l-1
		for(kk=0,k=ks; kk<l; kk++,k++) age[kk] = _trP.getAge(k);
		trGeomList.add(new TrGeom(i,j,ktop,age,ks,l));
		if (!imap.containsKey(i)) imap.put(i,i);
		if (!jmap.containsKey(j)) jmap.put(j,j);
		imax = max(imax,i);
		jmax = max(jmax,j);
		imin = min(imin,i);
		jmin = min(jmin,j);
	  }
	// restore trace reader to original position
	_trP.rewind();

	Isize = imap.size();
	Jsize = jmap.size();
	trGeomList.trimToSize();
	Ntr = trGeomList.size();

	// Sort geometry by x,words, y_words (inline/xline)
	Collections.sort(trGeomList);

	di = (Isize > 1) ? (imax-imin)/(Isize-1) : 1;
	dj = (Jsize > 1) ? (jmax-jmin)/(Jsize-1) : 1;

	// Assemble fast array of top_p; pixel index of uppermost pixel in trace stack in natural ordering
	// (i.e. i,j increasing, as per sort() above)
	p_top = new int[Isize][Jsize];
	// To do bookkeeping for lateral connectivity, we'll exploit 
	// knowledge of holes around edges etc marked by p_top[.][.]=-1
	// => initialize with -1
	for(i=0;i<Isize;i++) Arrays.fill(p_top[i],-1);

	// We also need a quick way to look up trace details for arbitrary i,j requests
	// We do this via indirection to the underlying trGeomList via TGlookup
	// (i.e. i,j increasing, as per sort() above)
	int[][] TGlookup = new int[Isize][Jsize];

	// Also, count number of pixels in entire volume
	k=0;
	Np=0;
	for(i_tr=0;i_tr<Ntr;i_tr++)
	  {
		TG = trGeomList.get(i_tr);
		i = (TG.i-imin)/di; j = (TG.j-jmin)/dj;
		TGlookup[i][j] = i_tr;  // for later use in neighbour finding
		p_top[i][j] = k;        // pixel number of top pixel in this trace
		k +=  TG.length;        // length of invertible sample set in trace 
		Np += TG.length;
	  }

	// Allocate lookups for and assemble connectivities in MRF
	if (setFullNbrs)
	  {
		nbrs = new int[Np][6];  // has to be bidirectional
		for(i=0;i<Np;i++) Arrays.fill(nbrs[i],-1);
	  }
	else
	  {
		xnbrs = new int[Np];
		ynbrs = new int[Np];
		znbrs = new int[Np];
		
		// fill all x,y,z slots with -1's for default, to be overwritten below
		Arrays.fill(xnbrs,-1);
		Arrays.fill(ynbrs,-1);
		Arrays.fill(znbrs,-1);
	  }

	// loop on traces to find neighbouring traces, then neighbours running down in time/z
	boolean useAge=true;
	if (setFullNbrs)
	  {
		// Belief prop requires full neighbour listings
		// stored in array nbrs[p][0...5] for the "pairs" 
		// (i+1,j,k) (i-1,j,k) (i,j+1,k) (i,j-1,k) (i,k,k+1) (i,j,k-1)
		int iO,iN,jN,oN;
		// Presume here we use Age, for simplicity
		for(i_tr=0; i_tr<Ntr; i_tr++)
		  {
			TG = trGeomList.get(i_tr);
			// here, eps ~= 0.75 * mean-age-increment
			tAge_eps = T_AGE_EPS * (TG.age[TG.length-1]-TG.age[0])/TG.length;
			i = (TG.i-imin)/di;
			j = (TG.j-jmin)/dj;
			if ((p = p_top[i][j]) >= 0) // trace present (Always true anyway)
			  {
				// horizontal connections of form {(i+1,j) (i,j+1) }
				for(iO=0,oN=0; iO<2; iO++,oN+=2)
				  {
					iN = i + (1-iO);
					jN = j + iO;
					if(iN>=Isize || jN>=Jsize) continue;
					if ((pn = p_top[iN][jN]) >= 0)
					  {
						TGn = trGeomList.get(TGlookup[iN][jN]); // neighbouring trace TrGeom
						
						// get connectivity by search
						TGnl=TGn.length-1;						
						for (pp=p,k=0,kk=0; k<TG.length; pp++,k++)
						  {
							t = TG.age[k];
							for(found=false; kk<TGnl; kk++)
							  {
								tN = TGn.age[kk];
								tNn = TGn.age[kk+1];
								if (abs(t-tNn) > (dt = abs(t-tN))) {found=true;break;}								
							  }
							if(!found) dt = abs(t-tNn); // last sample
							// nearest neighbour now at index kk in adjacent trace
							if (dt > tAge_eps) continue;  // Skip. Dip alignment goes off-edge of neighbouring trace
							ppN = pn + kk;         // pp= pixel index, centre trace, ppN=pixel index, neighbor trace
							nbrs[pp][oN] = ppN;   // neighbour 1 of pixel pp, at pixel ppN. Index oN is 0, 2
						  }	  
					  }
				  }
				// vertical connections
				// "k+1" neighbor
				for (pp=p,k=0; k<(TG.length-1); pp++,k++)
				  {	
					nbrs[pp][4] = pp+1;   // neighbour 5 of pixel pp, at pixel pp+1
				  }
			  }
		  }
		// fill in consistent reverse neighbour pairs (for (i-1,j), (i,j-1)  (k,k-1)
		for(p=0;p<Np;p++)
		  {
			if ((pn = nbrs[p][0]) >= 0) nbrs[pn][1] = p;   // x-nbr symmetry
			if ((pn = nbrs[p][2]) >= 0) nbrs[pn][3] = p;   // y-nbr symmetry
			if ((pn = nbrs[p][4]) >= 0) nbrs[pn][5] = p;   // z-nbr symmetry
		  }
	  }
	else
	  {
		for(i_tr=0; i_tr<Ntr; i_tr++)
		  {
			TG = trGeomList.get(i_tr);
			if (useAge)
			  {
				// here, eps ~= 0.75 * mean-age-increment
				tAge_eps = T_AGE_EPS * (TG.age[TG.length-1]-TG.age[0])/TG.length;
			  }
			i = (TG.i-imin)/di;
			j = (TG.j-jmin)/dj;
			if ((p = p_top[i][j]) >= 0) // trace present
			  {
				// look for  neighbours
				int off,ppNmax;
				// "i+1" neighbor
				if ((i<(Isize-1)) && (pn = p_top[i+1][j]) >= 0)
				  {
					TGn = trGeomList.get(TGlookup[i+1][j]); // neighbouring trace TrGeom
					if (!useAge)
					  {
						// compute offsets with respect to trace window and asserted dip implied by k_top
						off = (pn + (TGn.k_top - TGn.k_start)) - (p + (TG.k_top - TG.k_start));				     
						ppNmax = pn+TGn.length;
						for (pp=p,k=0; k<TG.length; pp++,k++)
						  {
							ppN = pp + off; // pp= pixel index, centre trace, ppN=pixel index, neighbor trace
							if (ppN<pn || ppN>=ppNmax) continue;  // Skip. Dip alignment goes off-edge of neighbouring trace
							xnbrs[pp] = ppN;                  // neighbour 2 of pixel pp, at pixel ppN
						  }
					  }
					else
					  {
						// get connectivity by search
						TGnl=TGn.length-1;						
						for (pp=p,k=0,kk=0; k<TG.length; pp++,k++)
						  {
							t = TG.age[k];
							for(found=false; kk<TGnl; kk++)
							  {
								tN = TGn.age[kk];
								tNn = TGn.age[kk+1];
								if (abs(t-tNn) > (dt = abs(t-tN))) {found=true;break;}								
							  }
							if(!found) dt = abs(t-tNn); // last sample
							// nearest neighbour now at index kk in adjacent trace
							if (dt > tAge_eps) continue;  // Skip. Dip alignment goes off-edge of neighbouring trace
							ppN = pn + kk;         // pp= pixel index, centre trace, ppN=pixel index, neighbor trace
							xnbrs[pp] = ppN;   // neighbour 1 of pixel pp, at pixel ppN
						  }
					  }
				  }
				// "j+1" neighbor
				if ((j<(Jsize-1)) && (pn = p_top[i][j+1]) >= 0)
				  {
					TGn = trGeomList.get(TGlookup[i][j+1]); // neighbouring trace TrGeom
					if (!useAge)
					  {
						// compute offsets with respect to trace window and asserted dip implied by k_top
						off = (pn + (TGn.k_top - TGn.k_start)) - (p + (TG.k_top - TG.k_start));				     
						ppNmax = pn+TGn.length;
						for (pp=p,k=0; k<TG.length; pp++,k++)
						  {
							ppN = pp + off; // pp= pixel index, centre trace, ppN=pixel index, neighbor trace
							if (ppN<pn || ppN>=ppNmax) continue;  // Skip. Dip alignment goes off-edge of neighbouring trace
							ynbrs[pp] = ppN;                  // neighbour 2 of pixel pp, at pixel ppN
						  }
					  }
					else
					  {
						// get connectivity by search
						TGnl=TGn.length-1;						
						for (pp=p,k=0,kk=0; k<TG.length; pp++,k++)
						  {
							t = TG.age[k];
							for(found=false; kk<TGnl; kk++)
							  {
								tN = TGn.age[kk];
								tNn = TGn.age[kk+1];
								if (abs(t-tNn) > (dt = abs(t-tN))) {found=true;break;}								
							  }
							if(!found) dt = abs(t-tNn); // last sample
							// nearest neighbour now at index kk in adjacent trace
							if (dt > tAge_eps) continue;  // Skip. Dip alignment goes off-edge of neighbouring trace
							ppN = pn + kk;         // pp= pixel index, centre trace, ppN=pixel index, neighbor trace
							ynbrs[pp] = ppN;   // neighbour 1 of pixel pp, at pixel ppN
						  }
					  }
				  }
				// vertical connections
				// "k+1" neighbor
				if (!useAge)
				  {
					for (pp=p,k=0; k<(TG.length-1); pp++,k++) znbrs[pp] = pp+1; // nbr above 
				  }
				else
				  {
					for (pp=p,k=0; k<(TG.length-1); pp++,k++)
					  {	
						t = TG.age[k];
						tN = TG.age[k+1];
						dt = abs(t-tN);
						// if (dt > tAge_eps) continue;  // Skip. Too far
						znbrs[pp] = pp+1;   // neighbour 1 of pixel pp, at pixel pp+1
					  }
				  }
			  }
		  }
	  }

	// free up age memory as we don't need this anymore
	for(i_tr=0;i_tr<Ntr;i_tr++) (trGeomList.get(i_tr)).age = null;
  } 

  // Cost penalties for hard data points
  void adjustCostsForHardData(float[] p_costs,PointData[] harddata)
  {
	int i,j,k,Nd;
	float PENALTY=1000.0f;
	
	if (harddata==null) return;

	Nd = harddata.length;

	for (i=0;i<Nd;i++)
	  {
		PointData P = harddata[i];

		// ignore wierd data specifications (off-grid points, or illegal facies label)
		if (P.i_p < 0) continue; 

		// a hard point
		k = P.i_p*Nf;
		for(j=0;j<Nf;j++)
		  {
			if (j!=P.F) p_costs[k + j] += PENALTY;
		  }
	  }
  }

  // compare function for merge-comparing harddata  points and pixel array
  // useful in scan over pairs of lists, both sorted into natural i,j,k order, finding
  // e.g. intersections of such lists
  final private int compareIJK(int i,int j,int k,int I,int J,int K)
  {
	return 	(i<I) ? -1 : ((i>I) ? 1 : ((j<J) ? -1 : ((j>J)? 1 : ( (k<K) ? -1 : ((k>K) ? 1 : 0)))));
  }

  void setUpHardDataHandling(PointData[] harddata)
  {
	int i,j,k,kk,i_tr,kmax,p,l,Nd,test;
	TrGeom TG;


	if (harddata==null) return;
	
	// First, ensure hard data is sorted into {IJK} natural ordering
	Nd = harddata.length;
	Arrays.sort(harddata);

	// each of these sets {trGeomList, harddata} now sorted over i,j,k
	p=l=0;
	PointData P = harddata[l];

	PIXEL_SCAN:
	for (i_tr=0; i_tr<Ntr; i_tr++)
	  {
		TG = trGeomList.get(i_tr);
		i = (TG.i-imin)/di; j = (TG.j-jmin)/dj;
		kmax = p_top[i][j]+TG.length;
		
		// loop over pixels in trace
		for (k=p_top[i][j],kk=TG.k_start; k<kmax; k++,kk++,p++)
		  {
			// {TG.i, TG.j, k} here are seismic coordinates of this pixel
			test  = compareIJK(TG.i,TG.j,kk, P.I,P.J,P.K);
			if (test < 0 ) continue;  // lattice point "before" datum
			else if (test==0) 
			  {
				// data point sits on seismic lattice 
				// ignore data points with illegal facies label
				if (P.F>=0 && P.F<Nf) P.i_p = p;
				// look at next data point
				l++;
				// if exhausted hard data, break
				if (l<Nd) P = harddata[l];
				else break PIXEL_SCAN;
			  }
			else
			  {
				// jumped over point. No match. Skip it, & rewind one in match scan.
				l++;
				k--;
				kk--;
				p--;
				// if exhausted hard data, break
				if (l<Nd) P = harddata[l];
				else break PIXEL_SCAN;
			  }
		  }
	  }
  }








  /**
	 BBP. Allocate and initialise marginals array Bmf[pixel][facies]
  */
  void initialiseBBP()
  {
	int i_tr,ix,jx,i,imax,q;
	FaciesTrend[] trends;
	TrGeom TG;

	// marginals
	Bmf = new float[Np][Nf];
	if (useConvMembershipTest) Bmf_old = new float[Np][Nf]; // FIXME testing

	// set initial guessed memberships
	
	for(i_tr=0; i_tr<Ntr; i_tr++)  // i=from pixel, itr = trace counter
	  {
		TG = trGeomList.get(i_tr);
		ix = (TG.i-imin)/di; jx = (TG.j-jmin)/dj;
		imax = p_top[ix][jx]+TG.length;
		trends = FTI.getNewTrends(TG.i,TG.j); // these are same as X,Y (integers)
		// loop over trace samples, setting initial facies membership probabilities
		for (i=p_top[ix][jx]; i<imax; i++)  // pixel number of top pixel in this trace
		  {
			for(q=0;q<Nf;q++) Bmf[i][q] = (float)trends[q].initialWeight;
		  }	
	  }
  }

  /** 
	  Sum-product belief propagation estimate of memberships for global EM algorithm.
	  Returns 0 if converged/success, 1 otherwise
  */
  private final char updateMarginalsByBBP(double betax,double betay,double betaz,int[] IVO,
											 float[] p_costs, int i_outer)
  {
	int i,iJ,j,k,iK,iKs,p,q,l,iter,i_tr;
	int ix,jx;
	long tStart=0;
	TrGeom TG;
	double ep=0;
	float nrm,r,s;
	float EPS_TERM=1e-4f;
	float Vx,Vy,Vz;
	float COST_MAX = Float.MAX_VALUE;
	float PCOST_MAX;

	float[] Bm = new float[Nf];
	int[] rev_nbr = {1,0,3,2,5,4};
	int[] Ks_lookup=new int[6];

	float[][] mess_cache = new float[Nf][6];
	float[] _tmp;

	Thread[] threads=null;
	LBBPWorker[] workers = null;
	LBBPWorker _worker=null;

	Vx = (float)exp(-betax);
	Vy = (float)exp(-betay);
	Vz = (float)exp(-betaz);

	// alloc and initialise messages
	float[][][] mess_N = new float[Np][6][Nf];
	float[][][] mess_O = new float[Np][6][Nf];
	for(i=0;i<Np;i++)
	  {
		for(iJ=0; iJ<6; iJ++) Arrays.fill(mess_O[i][iJ],1.0f);
	  }

	makeCostsAllPositive(p_costs);
	if (true)
	  {
		// tame extreme tails of costs...(say, flatten all below e^{-3}) ?
		COST_MAX = 10f; // 4.0f;
		PCOST_MAX = (float)exp(-COST_MAX);
	  }
	// convert costs to probabilities
	k = p_costs.length;
	for(i=0; i<k; i++)
	  {
		// cost is a kind of a negative-log probability. convert to absolute number
		s = p_costs[i];
		if (s < COST_MAX) p_costs[i] = (float)exp(-s);
		else p_costs[i] = PCOST_MAX;
	  }

	if (false)
	  {
		EH.println("Pre BBP marginals...");
		for(i=0,p=0;i<Np;i++)
		  {
			for(j=0,s=0f;j<Nf;j++) s+= p_costs[i*Nf+j];
			EH.printf("%5d ",i);
			for(j=0;j<Nf;j++) EH.printf("%10.4g ",p_costs[i*Nf+j]/s);
			EH.println("");
		  }
	  }

	if (MT)
	  {
		threads = new Thread[NTHREAD];
		workers = new LBBPWorker[NTHREAD];
		int Nstart=0,Nend;
		for(i=0;i<NTHREAD;i++)	
		  {
			Nend = (Ntr*(i+1))/NTHREAD;
			workers[i] = new LBBPWorker(Nstart,Nend,p_costs,mess_N,mess_O,Vx,Vy,Vz,IVO);
			Nstart = Nend;
		  }
		if (verbosity>0) EH.printf("BBP: using %d threads%n",NTHREAD);
	  }
	else
	  {
		_worker = new LBBPWorker(0,Ntr,p_costs,mess_N,mess_O,Vx,Vy,Vz,IVO);
	  }
	

	int Nmax = 100;
	if (verbosity>0) tStart = System.nanoTime();
	for(iter=0;iter<Nmax;iter++)
	  {
		ep=0.0;
		if (MT)
		  {
			// message pass phase
			for (i=0;i<NTHREAD;i++) 
			  {
				workers[i].doMP = true;
				threads[i] = new Thread(workers[i]);
				threads[i].start();
			  }
			try 
			  {
				for (i=0;i<NTHREAD;i++) if (threads[i]!=null) threads[i].join();
			  } 
			catch (InterruptedException ie) {throw new RuntimeException(ie);}			  

			// marginals pass
			for (i=0;i<NTHREAD;i++) 
			  {
				workers[i].doMP = false;
				threads[i] = new Thread(workers[i]);
				threads[i].start();
			  }
			try 
			  {
				for (i=0;i<NTHREAD;i++) if (threads[i]!=null) threads[i].join();
			  } 
			catch (InterruptedException ie) {throw new RuntimeException(ie);}
		  }
		else
		  {
			// messages
			_worker.doMP = true;
			_worker.run();
			// marginals pass
			_worker.doMP = false;
			_worker.run();			
		  } // single threaded version


		// update message set. test for converging messages
		for(i=0;i<Np;i++)
		  {
			float[][] mO = mess_O[i];
			float[][] mN = mess_N[i];
			for(iJ=0;iJ<6;iJ++)
			  {
				if (nbrs[i][iJ] < 0) continue;
				float[] mOj = mO[iJ];
				float[] mNj = mN[iJ];
			  	for (q=0;q<Nf;q++) 
				  {
					ep = max(ep,abs(mOj[q] - mNj[q]));
					mOj[q] = mNj[q];
				  }
			  }	  
		  }
		if (verbosity>0) EH.printf("EM BBP: max message eps= %6g%n",ep);
		if (ep<EPS_TERM) break;
	  }
	if (verbosity>0) 
	  {
		EH.printf("EM BBP convergence time %5g(ms)%n",1e-6*(System.nanoTime()-tStart));
	  }


	if (debugDumpMemberships) 
	  {
		debugDumpAsciiMembModel("memberships."+i_outer+".txt",i_outer);
	  }
	// dumpImageRepresentation(labels,false,p_costs,Bmf);
	//System.exit(0);
	if (ep<EPS_TERM)
	  {
		return 0; // true if converged
	  }
	else return 1; // failure for some reason
  }



  public void setTrendProvider(FaciesTrendInterface fti)
  {
	FTI = fti;
  }


  byte[] getCurrentTraceLabels(TraceProvider trP)
  {
	// extract current labels
	int i = (trP.getX()-imin)/di;
	int j = (trP.getY()-jmin)/dj;
	int len = trP.getLength();
	int p = p_top[i][j]; // pixel number of top of trace
	byte[] t_labels = new byte[len];
	System.arraycopy(labels,p,t_labels,0,len);  // take copy of current labels for this trace
	return t_labels;
  }
  
  private static void startAndJoin(Thread[] threads) 
  {
	for (Thread thread:threads)
      {
		if (thread!=null) thread.start();
	  }
    try 
	  {
		for (Thread thread:threads) if (thread!=null) thread.join();
	  } 
	catch (InterruptedException ie) 
	  {
		throw new RuntimeException(ie);
	  }
  }

  private int[] getKminKmax()
  {
	// first pass over geometry to determine bounding  box
	TrGeom TG;
	int kMin = Integer.MAX_VALUE;
	int kMax = -Integer.MAX_VALUE;
	for(int i=0;i<Ntr;i++)
	  {
		TG = trGeomList.get(i);
		kMin = min(kMin,TG.k_start);
		kMax = max(kMax,TG.k_start+TG.length-1);
	  }
	int[] a={kMin,kMax};
	return a;
  }

  /**
	 Print the full memberships from BBP to the file filename
  */
  void debugDumpAsciiMembModel(String filename,int i_outer)
  {
	int i,l;
	double s=0;
	float[] _gam=null;

	if (Bmf==null) return;
	try
	  {
		File f=new File(filename);
		System.out.println("Printing to : "+filename);
		PrintWriter out = new PrintWriter(new FileWriter(f));
		out.printf("#m=-%d%n",(i_outer+1));
		for (i=0;i<Np;i++) 
		  {						
			_gam = Bmf[i];
			for (l=0; l<Nf; l++) out.printf("%12.6g ",_gam[l]);
			out.printf("%n");
		  }
		out.close();
	  }
	catch (IOException e) 
	  {
		System.out.println("Couldn't open "+ filename);
	  }
  }


  // debugging code (not used)
  /*
	show an image representation of the labels, costs, or membership probabilities 
  */
  boolean dumpImageRepresentation(byte[] labels,boolean showCosts,float[] p_costs,float[][] Bmf)
  {
	// placeholder fragment to dump labels to a padded ascii representation, i.e.
	// fitting into a box, with -1 labels for padding pixels
	int i,j,k,f,ks,p,Nx=1,Nz=1;
	int[] kMinMax=null;
	float fpad=-1.0f;
	float[] S;
	TrGeom TG;
	TraceProvider _trP;
	PrintWriter fO;
	String fname=null;
	boolean showBBP = (Bmf!=null);

	// first pass over geometry to determine bounding  box
	kMinMax = getKminKmax();
	// image should now fit in "box" of samples kMinMax[0] <= k <= kMinMax[1]
	Nz = kMinMax[1]-kMinMax[0]+1;

	if (showBBP) fpad=-0.1f;
	for(f=0;f < (showBBP ? Nf : 1);f++)
	  {
		try
		  {
			fname = showBBP ? String.format("marginal.%d.txt",f) : "image.txt";
			fO = new PrintWriter(new BufferedWriter(new FileWriter(fname)));
		  }
		catch (IOException ioe) 
		  {
			throw new RuntimeException("couldn't open "+fname+" for output");
		  }
		
		Nx=0;
		// pass to write stuff, in same visiting order as traceProvider
		_trP= trProviders[0];
		_trP.rewind();   
		for(;;)
		  {
			// loop over first stack, construct geometry from it
			if ((S=_trP.getTrace()) == null) break;
			i = (_trP.getX()-imin)/di;
			j = (_trP.getY()-jmin)/dj;
			// EH.println("tr "+j);
			ks   = _trP.getStartIndex();
			int kEnd = ks + _trP.getLength();
			p = p_top[i][j]; // pixel number of top of trace
			// pre-padding
			for (k=kMinMax[0]; k<ks; k++) fO.printf("%f%n",fpad);
			// inverted pixels
			if (showBBP)
			  {
				for (k=ks; k<kEnd; k++,p++) fO.printf("%f%n",Bmf[p][f]);
			  }
			else
			  {
				if (!showCosts)
				  {	
					for (k=ks; k<kEnd; k++,p++) fO.printf("%d%n",(int)labels[p]);
				  }
				else
				  {
					p = Nf*p_top[i][j]; // facies 0 cost index, top of trace
					for (k=ks; k<kEnd; k++,p+=Nf) fO.printf("%f%n",p_costs[p]);	
				  }
			  }
			// post-padding
			for (; k<=kMinMax[1]; k++) fO.printf("%f%n",fpad);
			Nx++;
		  }
		fO.flush();
		fO.close();
		// Nx=Np/Nz; // guess only
		EH.printf("Wrote: %s %d %d\n",fname,Nx,Nz);
		EH.printf("Try: cat %s |a2b n1=1|ximage blockinterp=1 n1=%d n2=%d \n",fname,Nz,Nx);
	  }
	return true;
  }


  void populateReducedB(RIInfo rIInfo,double betax,double betay,double betaz,int[] IVO)
  {
	int i,j,p,q,iJ;
	double u,BNN;
	double B_ORDER_PENALTY = 1000.0;

	// weights
	double[] wt = new double[Nf];
	double[][][] B = new double[6][Nf][Nf];

	// simple spatially staionary version (FIXME for varying trends later!)
	FaciesTrend[] trends = FTI.getNewTrends(0,0); // FIXME these should be correct x,y's 
	for(q=0;q<Nf;q++) wt[q] = -log(trends[q].initialWeight);


	// Populate full "B" matrix
	for(iJ=0;iJ<6;iJ++)
	  {
		for(p=0;p<Nf;p++)
		  {
			for(q=0;q<Nf;q++)
			  {
				u = wt[p];			
				if(p!=q)
				  {
					switch (iJ)
					  {
					  case 0:
					  case 1:
						{
						  u += betax; // iJ=0,1: x-nbrs
						  break;
						}
					  case 2:
					  case 3:
						{
						  u += betay; // iJ=2,3: y-nbrs
						  break;
						}
					  default:        // iJ=4,5: z-nbrs
						{
						  u += betaz; 
						  // Next, if reqd, impose_vert_ordering[p]=1 => forbidden transition
						  if (IVO[p]==1 && IVO[q]==1)
							{
							  if (((iJ==4) && (q>p))    // q below p, q>p =>forbidden transition
								  || ((iJ==5) && (p>q)))   // p below q, p>q =>forbidden transition 
								{											  
								  u += B_ORDER_PENALTY;
								}
							}
						}
					  }
				  }
				// Here, set equivalent Nf-state matrix for relaxed MRF penalty
				B[iJ][p][q] = u;
			  }
		  }
	  }
	
	// now convert to Nf-1 state reduced equivalent penalty matrix form
	double[] _gJ,_gI;
	for(iJ=0;iJ<6;iJ++)
	  {	
		double[][] _Bmrf = rIInfo.Bmrf[iJ];
		double[][] _B = B[iJ];
		_gJ = rIInfo.gJ[iJ];
		_gI = rIInfo.gI[iJ];
		BNN = _B[Nf-1][Nf-1]; 
		for(i=0;i<Nf-1;i++) _gI[i] = _B[i][Nf-1] - BNN;
		for(i=0;i<Nf-1;i++) _gJ[i] = _B[Nf-1][i] - BNN;
		for(p=0;p<Nf-1;p++)
		  {
			for(q=0;q<Nf-1;q++)
			  {
				_Bmrf[p][q] = _B[p][q] - BNN - _gI[p] - _gJ[q];
			  }
		  }
	  }
	if (false)
	  {
		// test: seems OK :-)
		EH.printf("MRF B Matrix TEST%n");
		int[] gI = new int[Nf];
		int[] gJ = new int[Nf];
		iJ=5;
		{
		  BNN = B[iJ][Nf-1][Nf-1]; 
		  _gJ = rIInfo.gJ[iJ];
		  _gI = rIInfo.gI[iJ];
		  for(p=0;p<Nf;p++)
			{
			  gI[p]=1;
			  for(q=0;q<Nf;q++)
				{
				  gJ[q]=1;

				  u = gBg_product(Nf,gI,B[iJ],gJ);


				  double v = gBg_product(Nf-1,gI,rIInfo.Bmrf[iJ],gJ);
				  for(i=0;i<Nf-1;i++) v += _gI[i] * gI[i];
				  for(i=0;i<Nf-1;i++) v += _gJ[i] * gJ[i];
				  v+=BNN;

				  for(i=0;i<Nf;i++) EH.printf("%2d ",gI[i]);
				  for(i=0;i<Nf;i++) EH.printf("%2d ",gJ[i]);
				  EH.printf("%4g %4g %4f",u,v,u-v);
				  EH.printf("%n");

				  
				  gJ[q]=0;
				}
			  gI[p]=0;
			}
		}
		EH.printf("END TEST");
	  }
  }

  // needed only for test above
  private double gBg_product(int N, int[] gL,double[][] B,int[] gR)
  {
	int i,j;
	double u,v;
	double[] _Bi;

	v=0;
	for(i=0;i<N;i++)
	  {
		_Bi=B[i];
		for(j=0,u=0; j<N; j++) u += _Bi[j]*gR[j];
		v += gL[i] * u;
	  }
	return v;
  }


  // Subclass for multithreaded LBBP
  private class LBBPWorker implements Runnable
  {
	int Ntr_start,Ntr_end,Imin,Imax;
	final float[][][]	mess_N,mess_O;
	final float Vx,Vy,Vz;
	final int[] IVO;
	final float[] p_costs;
	final int[] rev_nbr = {1,0,3,2,5,4};
	final float[] Bm = new float[Nf];
	final int[][] _nbrs;
	boolean doMP = true;

	public LBBPWorker(int _Ntr_start, int _Ntr_end,
					  float[] _p_costs,float[][][] _mess_N, float[][][] _mess_O,float _Vx,float _Vy,float _Vz, int[] _IVO)
	{
	  Ntr_start = _Ntr_start;
	  Ntr_end = _Ntr_end;
	  mess_N = _mess_N;
	  mess_O = _mess_O;
	  Vx = _Vx;
	  Vy = _Vy;
	  Vz = _Vz;
	  IVO = _IVO;
	  p_costs = _p_costs;
	  _nbrs = nbrs;
	}

	public void run()
	{
	  int i,j,k,iJ,iK,iKs,l,i_tr,ix,jx,p,q,imax;	 
	  float[] _tmp;
	  float[][] mess_cache = new float[Nf][6];
	  int[] _nbrsi;
	  float nrm,r,s;

	  // EH.printf("TR RANGE %d %d%n",Ntr_start,Ntr_end);
	  if (doMP)
		{		  
		  // loop over subset of traces
		  for(i_tr=Ntr_start; i_tr<Ntr_end; i_tr++)  // i=from pixel, itr = trace counter
			{
			  setIminImax(i_tr);
			  for (i=Imin; i<Imax; i++)        // pixel numbers in this trace, i = from-pixel
				{
				  _nbrsi = _nbrs[i];
				  for(iJ=0;iJ<6;iJ++) // iJ= scanning to get j=to-pixel. For an i->j message
					{
					  j = _nbrsi[iJ];
					  if (j < 0) continue;
					  // set up lookups, count the l contributing nbrs
					  for(iK=0,l=0; iK<6; iK++) // iK runs over from-k pixels
						{
						  k = _nbrsi[iK];
						  if (k==j || (k<0)) continue;
						  // bookkeeping for incoming message from k->i about state p							
						  iKs = rev_nbr[iK];
						  _tmp = mess_O[k][iKs];
						  for(p=0;p<Nf;p++) mess_cache[p][l] = _tmp[p];
						  l++;					
						}
					  for(q=0,nrm=0;q<Nf;q++)
						{
						  // seek an i->j message, about state q
						  r=0;
						  for (p=0; p<Nf; p++)
							{
							  // neighbor product:
							  s = 1.0f;
							  // seek incoming message from k->i about state p		
							  _tmp = mess_cache[p];
							  for(iK=0; iK<l; iK++) s *= _tmp[iK]; // iK runs over from-k pixels
							  // transition potentials. s *= Vs[q][p];
							  if (q!=p)
								{
								  switch (iJ)
									{
									case 0:
									case 1:
									  {
										s *= Vx; // iJ=0,1: x-nbrs
										break;
									  }
									case 2:
									case 3:
									  {
										s *= Vy; // iJ=2,3: y-nbrs
										break;
									  }
									default:     // iJ=4,5: z-nbrs
									  {
										s *= Vz;  // iJ=4,5: z-nbrs
										// Next, if reqd, impose_vert_ordering[p]=1 => forbidden transition
										if (IVO[p]==1 && IVO[q]==1)
										  {
											if (((iJ==4) && (q>p))    // q below p, q>p =>forbidden transition
												|| ((iJ==5) && (p>q)))   // p below q, p>q =>forbidden transition 
											  {											  
												s*=LBBP_ORDERING_PENALTY;
											  }
										  }
									  }
									}
								}							  
							  // "data" potential
							  if (useDataLBBP) s *= p_costs[i*Nf+p];  // "data" potential is for pixel i, state p
							  r+=s;
							}
						  mess_N[i][iJ][q] = r;
						  nrm += r;
						}
					  if (nrm!=0) for(q=0;q<Nf;q++) mess_N[i][iJ][q]/=nrm; 
					}
				}
			} // message passing
		}
	  else
		{
		  // update marginals(must be normalised)
		  float lambda =  0.5f;
		  float one_m_lambda = 1.0f-lambda;
		  for(i_tr=Ntr_start; i_tr<Ntr_end; i_tr++)  // i=from pixel, itr = trace counter
			{
			  setIminImax(i_tr);
			  for (i=Imin; i<Imax; i++)        // pixel number in this trace
				{
				  _nbrsi = _nbrs[i];
				  for (q=0,r=0;q<Nf;q++) 
					{
					  // product over neighbours...
					  s=1.0f;
					  for(iJ=0;iJ<6;iJ++)
						{
						  k = _nbrsi[iJ];
						  if (k < 0) continue;
						  iKs = rev_nbr[iJ]; 
						  s *= mess_N[k][iKs][q];
						}
					  // data potential
					  if (useDataLBBP) s *= p_costs[i*Nf+q];  // "data" potential is for pixel i, state q
					  
					  Bm[q] = s;
					  r += s;
					}
				  // normalise
				  for (q=0;q<Nf;q++)  Bm[q]/=r;				  
				  // Save for next M step
				  // Damping of messages
				  _tmp = Bmf[i];
				  for (q=0;q<Nf;q++) 
					{
					  // Bmf[i][q] = Bm[q];                                    // full step
					  _tmp[q] = one_m_lambda*_tmp[q] + lambda * Bm[q]; // damped step
					}
				} // pixels i
			} // traces
		} // doMP or marginals
	}

	final void setIminImax(int i_tr)
	{
	  TrGeom TG = trGeomList.get(i_tr);
	  int ix = (TG.i-imin)/di; 
	  int jx = (TG.j-jmin)/dj;
	  Imin = p_top[ix][jx];
	  Imax = Imin +TG.length;
	}
  }


 /**
	 Utility class for joint relaxed inversion info
  */
  public static class RIInfo
  {
	double[][][] Bmrf;
	double[][] gI,gJ;

	/**
	   Constructor
	Nf = #facies
	Np = #pixels
	*/
	
	public RIInfo(int Nf,int Ntr) 
	{
	  Bmrf = new double[6][Nf-1][Nf-1];
	  gI = new double[6][Nf-1];
	  gJ = new double[6][Nf-1];
	}
	
	
  }


  /**
	 Utility class for keeping track of geometry
  */
  public static class TrGeom implements Comparable<TrGeom>
  {
	int i,j;
	int k_top;
	int k_start;
	int length;
	float[] age;

	// Constructor
	public TrGeom(int i,int j, int k_top, float[] age,int k_start,int length)
	{
	  this.i=i;
	  this.j=j;
	  this.k_top = k_top;
	  this.k_start = k_start;
	  this.age = age;
	  this.length = length;
	}
	/**
	   Comparator to sort by spatial location embedded in i,j
	*/
	public int compareTo(TrGeom n)
	{
	  int cmp = (i<n.i)? -1 : ((i>n.i)? 1 : ((j<n.j) ? -1 : ((j>n.j)? 1:0)));
	  return cmp;
	}
  }
}

