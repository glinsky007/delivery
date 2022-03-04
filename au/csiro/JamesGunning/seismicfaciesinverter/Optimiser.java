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

import static java.lang.Math.*;
import static au.csiro.JamesGunning.seismicfaciesinverter.SeismicFaciesInverter.InversionStyle.*;
import static au.csiro.JamesGunning.seismicfaciesinverter.Util.sqr;
import java.io.*;
import java.util.*;
import java.util.Arrays;
import java.util.Random;

import cern.colt.matrix.*;
import cern.colt.matrix.impl.*;
import cern.colt.matrix.linalg.*;

public class Optimiser implements ConjGradInterface
{
  // Important control variables
  int verbosity=0;
  /**
	 maximum number of outer iterations in Gauss-Newton method for M-step
  */
  public int N_OUTER_MAX = 30; 
  /**
	 Dump scatterplots, mhat3col files (-S option) in
	 Fatti form (i.e. 3 cols are log(Zp),log(Zs),log(rho)
  */
  public static boolean SCATS_AS_LOGZ = false;

  /**
	 Experimental idea: Do initial facies classification (form p_costs
	 array) using information from delta_Zp information [also]
	 Material using this experimental at present
  */
  public static boolean USE_D_ZP_AT_INIT = false;

  /**
	 Do approx EM inversion for some cycles before classifying
  */
  // public boolean USE_APPROX_EM = true;

  /** 
	  Here, the tau_f "number of sig. figures in f"
	  precision constant discussed by Gill, Murray & Wright, section 8.2.3.6
	  See also 8.2.3.2 U1,2,3 conditions
  */
  public static double GMW_TAU_F= 1e-5;
  public double GMW_TAU_F_PWR_ONETHIRD = pow(GMW_TAU_F,0.333333333);
  public static double DELTA_CHISQ_EPS = 0.01;


  
  /**
	 Style of {vp.vs.rho} inversion for fixed facies
  */
  SeismicFaciesInverter.InversionStyle style = BULAND_OMRE;
  /**
	 Inversion receiver reference (external object that will accept
	 inversions)
  */
  InversionReceiver _IR;

  /*
	Bunch of things that might be passed in as heuristic parameters
  */
  InitialisationHeuristics _IH;
  /*
	Bayes memberships
  */
  float[][] _Bmf=null;
  private boolean doFullEM = false;

  // working variables
  Stack[] stacks;
  FaciesTrend[] trends;

  private int nStacks;   // # stacks
  private int Nf;        // # labels/facies
  byte[] _labels;        // ref. to passed-in labels
  private int N,Nm,Nmm1; // Nm = # samples or blocks in model. Nmm1=Nm-1, N = 3*Nm
  private int Nd;        // Nd = nStacks*Nm;
  private double[] thR;

  // Fwd and adjoint wavelet operators
  WaveletOp[] W;
  WaveletOp[] WT;
   
  // Stack angle coefficients
  private double[] a;
  private double[] b;
  
  // and as used in special Fatti & Buland-Omre style...
  double[][] b_ref;
  double[][] c_ref; 
  
  // as used in Zoeppritz
  Zoeppritz[] ZC = null;

  double[] Cpi11e = null;
  double[] Cpi12e = null;
  double[] Cpi13e = null;
  double[] Cpi22e = null;
  double[] Cpi23e = null;
  double[] Cpi33e = null;
  // LT_prior[l] = cholesky factor L^T of prior precision matrix C_p^{-1}=L.L^T, facies l
  double[][][] LT_prior=null;  
  // LTinv_prior[l] = inverse of above
  double[][][] LTinv_prior=null;

  // logDet_invprior[l] = log(|Cp^{-1}|, for facies l
  double[] logDet_invprior=null;

  // Working variables
  double[] m;  // will contain final optimal properties, in 3 big blocks [vp,vs,rho]
  double[] y_wk;
  double[] m_wk;
  double[] conv_wk;
  double[][] nlp=null;
  // lookups used if _IH.classifyOnZpOnlyAtInit = true;
  double[][] Cpt=null;
  double[] varZptab=null;


  // Jacobian, sparse fom
  double[][] JpD;
  double[][] JpSD;
  double[][] JsD;
  double[][] JsSD;
  double[][] JrD;
  double[][] JrSD;

  // Approx EM workspace
  int EM_pass;
  double[][] zm=null;
  
  // DZP optimisation
  OneDZPoptimiser ODO=null;

  // DEBUGGING
  private boolean  debug = false;
  private boolean  doTiming = false;
  private cern.colt.matrix.impl.DenseDoubleMatrix2D Jdebug,Wdebug,Cpinv_debug;
  private cern.colt.matrix.impl.DenseDoubleMatrix1D y_debug, mbar_debug;
  private int i_debug=0;

  public Optimiser(int verbosity,SeismicFaciesInverter.InversionStyle style, Stack[] stacks,
				   int Nfacies,InversionReceiver IR,InitialisationHeuristics IH,float[][] Bmf)
  {
	this.verbosity = verbosity;
	this.stacks = stacks;
	// this.trends = trends;
	this.style = style;
	_IR = IR;
	_IH = IH;
	Nf = Nfacies;
	_Bmf = Bmf;
	doFullEM = (Bmf!=null);     // flag to do full EM algorithm using memberships in Bmf
	initialise();
  }

  

  void initialise()
  {
	int i,j,Nw,n,ng;
	nStacks = stacks.length;
	thR = new double[nStacks];

	// set up wavelet convolution and adjoint convolution operators
	W = new WaveletOp[nStacks];
	WT = new WaveletOp[nStacks];
	WaveletOp _W,_WT;
	for(i=0;i<nStacks;i++)
	  {
		Stack s = stacks[i];
		_W = W[i] = new WaveletOp();
		Nw = s.values.length;
		_W.f = new double[Nw];
		for(j=0;j<Nw; j++) _W.f[j] = (double)s.values[j];
		_W.n_precursor = s.n_precursor;
		// adjoint, transpose
		_WT = WT[i] = new WaveletOp();
		_WT.f = new double[Nw];
		// reverse order
		for(j=0;j<Nw; j++) _WT.f[j] = _W.f[Nw-1-j];
		_WT.n_precursor = Nw-1-s.n_precursor;
	  }

	// Stack angles
	for(i=0;i<nStacks;i++) thR[i] = toRadians(stacks[i].angle_degrees);
	

	// Fixed, useful constants, for each style
	if (style == FATTI || style == BULAND_OMRE)
	  {
		a = new double[nStacks];
		b = new double[nStacks];
		for(i=0;i<nStacks;i++)
		  {
			a[i] = (1+sqr(tan(thR[i])))/2.0;  //  (1+tan^2(theta))/2
			b[i] = -4*sqr(sin(thR[i]));       //  -4sin^2(theta)
		  }
	  }
	else if (style == ISO_ZOEPPRITZ)
	  {	
		ZC = new Zoeppritz[nStacks];
		for(i=0;i<nStacks;i++) ZC[i] = new Zoeppritz(thR[i]);
	  }
  }

  /*
	set trends to point at current updated trends
  */
  public void setCurrentTrends(FaciesTrend[] _trends)
  {
    trends = _trends;
  }

  public void set_globals(float[][] S,byte[] labels)
  {
	// set important globals
	Nm = S[0].length;  // num samples in window
	Nmm1 = Nm-1;
	Nd = nStacks*Nm;  // num data
	N = 3*Nm;          // vp, vs, rho
	m = new double[N];
	// set pointer to current labels
	_labels = labels;

	if (_IH.useApproximateEMAtTraces)
	  {
		zm = new double[Nm][Nf]; // memberships
	  }
  }

  public boolean solveAndComputeFaciesProbs(boolean init,boolean computeFaciesProbs,
											int i_outer,float[][] S,
											byte[] labels, TraceInversionInfo tII,
											int kMax,float[] p_costs
											)
  {
	boolean success=false;	
	int k,kk,kkk,l,k_trend,p;
	double rho,f;	
	float cost,cMin=Float.MAX_VALUE;
	FaciesTrend FT;
	float[] vp_ext,vs_ext,rho_ext;

	// set globals
	set_globals(S,labels);

	// property estimates to pass to external Inversion receiver
	vp_ext = new float[Nm];
	vs_ext = new float[Nm];
	rho_ext = new float[Nm];
	// neg-log-probabilities
	nlp = new double[Nm][Nf];

	// proportions
	double[] half_e_F = new double[Nf];
	// Same as half_e_F = e_F/2 in paper	
	half_e_F[0] = -log(tII.w0);
	if (Nf>=2)
	  {
		half_e_F[1] = -log((1-tII.w0)/(Nf-1));       // proportions of other facies
		for(l=2;l<Nf;l++) half_e_F[l] = half_e_F[1];
	  }

	// Embed tentative EM algorithm in multipass here
	int EM_MAX_ITS = 5; // 5 FIXME make available??
	for (EM_pass=0; EM_pass<EM_MAX_ITS; EM_pass++)
	  {
		// first the maximization/optimization step:
		success = solve(init,S,labels,tII);

		// Now the E-step: compute updated facies labels
		
		// store dZp (need be done only once
		if (_IH.classifyOnZpOnlyAtInit && EM_pass==0)
		  {
			setUpZpOnInit(init);
		  }		
		computeNegLogProbs(init,nlp,tII);

		// Add proportions term
		// (supplements nlps with proportions "control" terms e_F)
		for(k=0; k<Nm; k++) 
		  {		
			double[] _nlpk=nlp[k];
			for (l=0; l<Nf; l++) _nlpk[l] += half_e_F[l];
			//for (l=0; l<Nf; l++) _nlpk[l] = half_e_F[l];
		  }


		if (!success) break;

		// QC only! makes much noise...
		if (verbosity > 1) 
		  {
			String T = _IH.useApproximateEMAtTraces ? String.format(".EMpass_%d",EM_pass) : ""; 
			debugDumpAsciiModel("mhat3col."+i_outer+T+".txt",
								i_outer,nlp,SCATS_AS_LOGZ); i_debug++;
		  }

		// straight through if not using trace-based EM,
		// also skip on second pass
		if (!_IH.useApproximateEMAtTraces || !init) 
		  {
			break;
		  }
		else
		  {
			// convert nlps to memberships
			double[] pr=new double[Nf];
			for(k=0;k<Nm;k++)
			  {
				for(l=0,f=0;l<Nf;l++) f += (pr[l]=exp(-nlp[k][l]));
				for(l=0;l<Nf;l++) zm[k][l] = pr[l]/f ;// normalise
			  }
			boolean EXPERIMENTAL_EM_UPDOWN = true;
			boolean EM_verbose = !true;
			if (EXPERIMENTAL_EM_UPDOWN)
			  {
				// up
				int i,j;
				double A,B,a,b,c,d,amin,w1,xi;
				// Transition prob matrix.
				double[][] Tr=new double[Nf][Nf];
				if (Nf>1)
				  {
					w1= trends[0].initialWeight;
					amin = max(0,2-1/w1);
					xi = 0.7;  // variable in [0,1]					
					a = amin + xi*(1-amin);
					b = w1*(1.0-a)/(1-w1);
					c = (1.0-a)/(Nf-1.0);
					d = (1.0-w1*(2-a))/((1-w1)*(Nf-1));
					for(k=0;k<Nf;k++) Tr[0][k] = (k==0)? a : b;					
					if (EM_verbose) System.out.printf("a b c d = %6g %6g %6g %6g %n",a,b,c,d);
					for(j=1;j<Nf;j++)
					  for(k=0;k<Nf;k++) Tr[j][k] = (k==0)? c : d;
				  } else Tr[0][0]=1.0;
				

				double[] pI=new double[Nf];
				for(j=0;j<Nf;j++) pI[j]=trends[j].initialWeight;
				double[][] Pu,Pd;
				double[][][] Puj,Pdj;
				Pu = new double[Nm][Nf];
				Puj = new double[Nm][Nf][Nf];
				Pd = new double[Nm][Nf];
				Pdj = new double[Nm][Nf][Nf];

				// UP pass (ala Scott)
				for(j=0,A=0.0;j<Nf;j++) 
				  {
					Pu[Nm-1][j] = zm[Nm-1][j]*pI[j];
					A+=Pu[Nm-1][j];
 				  }
				for(j=0;j<Nf;j++) Pu[Nm-1][j] /= A;
				for(i=Nm-2;i>=0;i--)
				  {
					for(j=0,B=0.0;j<Nf;j++)
					  for (k=0;k<Nf;k++)
						{
						  Puj[i+1][j][k] = zm[i][k] * Tr[k][j] * Pu[i+1][j];
						  B += Puj[i+1][j][k];
						}
					for(j=0;j<Nf;j++)
					  for (k=0;k<Nf;k++) Puj[i+1][j][k] /= B;
					for(k=0;k<Nf;k++) 
					  {
						for(j=0,B=0.0;j<Nf;j++) B += Puj[i+1][j][k];
						Pu[i][k] = B;
					  }
				  }
				// DOWN pass
				for (k=0;k<Nf;k++) Pd[0][k] = Pu[0][k];
				for(i=1;i<Nm;i++)
				  {
					for(j=0;j<Nf;j++)
					  for (k=0;k<Nf;k++)
						{
						  Pdj[i][j][k] = Puj[i][j][k] / Pu[i-1][k];
						}
					for(j=0;j<Nf;j++) 
					  {
						for(k=0,B=0.0;k<Nf;k++) B += Pdj[i][j][k] * Pd[i-1][k];
						Pd[i][j] = B;
					  }
				  }	
				for(i=0;i<Nm;i++)
				  {					
					for(k=0;k<Nf;k++) zm[i][k] = Pd[i][k];
				  }
				if (EM_verbose)
				  {
					System.out.println("Probs...:");
					for(i=0;i<Nm;i++)
					  {					
						for(k=0;k<Nf;k++) System.out.printf("%-10.3g ",zm[i][k]);
					  }
					System.out.println("");		  
				  }
			  }
		  }
	  }


	if (p_costs!=null)
	  {
		// set final view of neg-log-probabilities into the costs array for the MRF
		p = Nf*tII.p_top;  // pixel-costs index at top of trace 
		for(k=0;k<Nm;k++)
		  {
			for(l=0;l<Nf;l++)
			  {
				// cost is a kind of a negative-log probability
				p_costs[p] = (float)nlp[k][l];
				p++;  // unrolling over facies down the trace
			  }
		  }

		if (USE_D_ZP_AT_INIT && _IH.classifyOnZpOnlyAtInit && init)
		  {
			// estimateLabelsByDZp();  // interlaced indep. MRFS
			estimateLabelsByFullDZp(); // full MRF
			// overwrite p_costs based on 1D Delta_Zp effort
			p = Nf*tII.p_top; // pixel-costs index at top of trace
			for(k=0;k<Nm;k++) // run down trace
			  {		
				for (l=0; l<Nf; l++,p++)
				  {
					p_costs[p] = (l==ODO.label_suggest[k]) ? 0f : 2f;
				  }
			  }
		  }
	  }

	// get external receiver to pick up current estimates
	// load properties for external receiving
	for(k=0,kk=Nm,kkk=2*Nm; k<Nm; k++,kk++,kkk++) // run down trace
	  {		
		// max-lik solutions are expected to be in-place in m[], in these locations
		// for external receiver
		vp_ext[k] = (float)m[k];
		vs_ext[k] = (float)m[kk];
		rho_ext[k] = (float)m[kkk];
	  }
	if (style==FATTI)
	  {	  
		// convert to normal variables before passing out
		for(k=0; k<Nm; k++) // run down trace
		  {		
			rho = exp(rho_ext[k]);                   // invert log(rho)
			rho_ext[k] = (float)rho;
			vp_ext[k] = (float)(exp(vp_ext[k])/rho); // invert log(vp rho)
			vs_ext[k] = (float)(exp(vs_ext[k])/rho); // invert log(vs rho)
		  }
	  }

	// feed result to receiver
	_IR.takeProperties(tII.iX,tII.jY,vp_ext,vs_ext,rho_ext,success);

	if (p_costs!=null)
	  {
		// Feed first--pass probabilities to receiver
		if (computeFaciesProbs && init)
		  {
			double[] pr = new double[Nf];
			float[][] probs = new float[Nm][Nf];
			p = Nf*tII.p_top;   // pixel-costs index at top of trace
			for(k=0; k<Nm; k++) // run down trace
			  {		
				for (l=0,f=0; l<Nf; l++,p++)
				  {
					pr[l] = exp(-p_costs[p]); // member probability, up to a constant
					f+=pr[l];                 // normalisation
				  }
				for (l=0; l<Nf; l++) probs[k][l] = (float)(pr[l]/f);
			  }
			_IR.takeProbabilities(tII.iX,tII.jY,probs,success);
			pr=null;
			probs=null;
		  }
	  }

	return true;
  }

  void computeNegLogProbs(boolean init,double[][] nlp,TraceInversionInfo tII)
  {
	int k,kk,kkk,l,k_trend;
	double vp,vs,rho,vpbar,vsbar,rhobar,Zp,Zpbar,f;
	FaciesTrend FT;
	double[] dm = new double[3];
	double[] dx = new double[3];

	if (verbosity > 1) 
	  {
		System.out.println("Using Z class="+_IH.classifyOnZpOnlyAtInit);
	  }

	for(k=0,kk=Nm,kkk=2*Nm; k<Nm; k++,kk++,kkk++) // run down trace
	  {		
		// max-lik solutions are expected to be in-place in m[], in these locations
		vp = m[k];
		vs = m[kk];
		rho = m[kkk];
		k_trend = k + tII.k_start;    // effective index for computing loading trend, wrt absolute "k"		
		for (l=0; l<Nf; l++)
		  {
			FT = trends[l];         
			// entries in mbar
			vpbar = FT.Ap + FT.Bp*k_trend;      // mean p-wave speed, this facies, this time-sample
			vsbar = FT.As + FT.Bs*vpbar;        // mean vs
			rhobar = FT.Arho + FT.Brho*vpbar;   // mean rho
			// Note, for FATTI, need to Xform to logZp,logZs,log_rho, and we'll apply the
			// classification probabilities in that space, for which the Cpi* elements are already
			// suitable
			if (!_IH.classifyOnZpOnlyAtInit)
			  {
				if (style==FATTI)
				  {
					// transform
					vpbar= log(rhobar * vpbar);  // log(Zp)
					vsbar= log(rhobar * vsbar);  // log(Zs)
					rhobar= log(rhobar);         // log(rho)				
				  }
			
				// Bayes prior prob of P(m|facies l) at this sample k
				// Mahalanobis distance
				dm[0] = vp - vpbar;
				dm[1] = vs  - vsbar;
				dm[2] = rho - rhobar;
				// FIXME - find a way to do vs marginalisation. For now, do:
				dm[1] *= _IH.mean_sq_angle_hack;
				// Compute entries in vector dx = CP^{-1}.dm
				dx[0] = Cpi11e[l] * dm[0] + Cpi12e[l] * dm[1] + Cpi13e[l] * dm[2];   // vp  block
				dx[1] = Cpi12e[l] * dm[0] + Cpi22e[l] * dm[1] + Cpi23e[l] * dm[2];   // vs  block
				dx[2] = Cpi13e[l] * dm[0] + Cpi23e[l] * dm[1] + Cpi33e[l] * dm[2];   // rho block
				// f = (1/2) ( dm^T.CP^{-1}.dm - log|C_p^{-1}|)
				f = (dm[0]*dx[0] + dm[1]*dx[1] + dm[2]*dx[2])/2.0; // straight Mahalanobis
				f -= logDet_invprior[l]/2.0;			  
			  }
			else
			  {
				// form costs only from Zp impedance classification
				double varZp;
				if (style != FATTI)
				  {
					//varZp = C_11 *sqr(rhobar) + 2*C_13*rhobar*vpbar + C_33*sqr(vpbar); from Jacobian formula
					varZp = Cpt[l][0] *sqr(rhobar) + 2*Cpt[l][1]*rhobar*vpbar + Cpt[l][2]*sqr(vpbar);
					Zp = rho*vp;
					Zpbar = rhobar*vpbar;
					dm[0] = Zp - Zpbar;
				  }
				else
				  {
					varZp = varZptab[l];
					Zpbar = log(rhobar * vpbar);  // <log(Zp)>
					Zp = vp;           // vp here is actually log(Zp)
					dm[0] = Zp - Zpbar;
				  }
				// Bayes prior prob of P(m|facies l) at this sample k
				// f = (1/2) ( dm^T.CP^{-1}.dm - log|C_p^{-1}|)
				f = (sqr(dm[0])/varZp - log(1.0/varZp))/2.0;
			   	if (USE_D_ZP_AT_INIT)
				  {
					if (l==0) ODO.Zpi[k].Zp = Zp;  // current Zp
					ODO.Zpi[k].Zpbar[l] = Zpbar;  // mean, facies l
					ODO.Zpi[k].varZp[l] = varZp;  // variance, facies l
				  }
			  }			
			// f= -log (Joint density), up to 2pi factors
			nlp[k][l]=f;
		  }
	  }
  }

  private void setUpZpOnInit(boolean init)
  {
	int k,l;
	double f;

	if (USE_D_ZP_AT_INIT && init)
	  {
		ODO = new OneDZPoptimiser(Nm,Nf);
	  }
	// Need stuff to form marginal prior distribution of 
	// (FATTI) log(Zp) = log(rho vp) 
	// (!FATTI)     Zp = rho vp
	double[][] P = new double[3][3];
	double[][] LTI = new double[3][3];
	if (style == FATTI)
	  {
		// NB! LT_prior is a broad hybrid at init! DONT USE
		// in FATTI, Cp is correct for the triple {log(Zp), log(Zs),log(rho)}
		// marginal prior variance of log(Zp) can be read off from Cp_11
		// compute this afresh
		varZptab = new double[Nf];
		for(l=0;l<Nf;l++)
		  {
			setPfromCprecision(P,l);     // stuffs Cpixx[Nf] -> P
			// compute L.L^T = P =Cp^{-1} and then LTI=L^{-1}
			getLTinvElements(P,LTI,false,logDet_invprior,l);
			for(k=0,f=0.0;k<3;k++) f += LTI[0][k]*LTI[0][k]; // marginal variance of log(Zp)
			varZptab[l] = f;
		  }	
	  }
	else
	  {
		Cpt = new double[Nf][3];  // useful elements of Cp: C_11, C_13, C_33, for each facies l
		for(l=0;l<Nf;l++)
		  {
			setPfromCprecision(P,l);     // stuffs Cpixx[l] -> P
			// compute L.L^T = P =Cp^{-1} and then LTI=L^{-1}
			getLTinvElements(P,LTI,false,logDet_invprior,l);
			// Now, for facies l, prior covariance is C_p = LTI.LTI^T ( = R.R^T form )
			// extract C_11 C_13 C_33 elements from Cp = LTI.LTI^T
			for(k=0,f=0;k<3;k++) f += LTI[0][k]*LTI[0][k];
			Cpt[l][0]=f; // C11
			for(k=0,f=0;k<3;k++) f += LTI[0][k]*LTI[2][k];
			Cpt[l][1]=f; // C13
			for(k=0,f=0;k<3;k++) f += LTI[2][k]*LTI[2][k];
			Cpt[l][2]=f; // C33
		  }	
	  }
	P=LTI=null;
  }


  public boolean solve(boolean init,float[][] S,byte[] labels,TraceInversionInfo tII)
  {
	int i,j,l,k,kk,kkk,i_outer;
	double u,chisq=0,chisqO=0;
	double infGradNorm,infDmNorm=0;
	boolean GMW_grad_test=false,GMW_df_test=false;
	boolean goodConv,lastZoeppUpdateCritical=false;
	long tStart=0;
	FaciesTrend FT;
	double[] rhs = null;
	double[] gradO=null;
	double[] m_bar,mO=null;

	// (1) assemble prior model
	setUpPrior(init,tII);

	// Main outer loop for continuous M-step optimisation.
	// Should require only one cycle if inversion is fully linearised
	rhs = new double[Nd+N];  

	m_bar = m.clone();  // need copy, since m will be overwritten
	if (style != FATTI)
	  {
		mO = new double[N];   // stores last point in backtracking routines
		gradO = new double[N];
	  }

	// main outer loop of continuous optimisation
	LSQR solver = new LSQR(false /*verbose*/,this);	// re-use LSQR routine in outer loop

	goodConv=false;
	for(i_outer=0; i_outer<N_OUTER_MAX; i_outer++)
	  {
		if (style != FATTI) 
		  {
			// copy of current point
			System.arraycopy(m,0,mO,0,N);
		  }
		// forward model plus Jacobian (only on first pass, as is performed at
		// test points in line search below on previous pass).
		if (i_outer == 0) 
		  {
			computeFwdAndJac(m,y_wk);
			if (style != FATTI)
			  {
				// A nonlinear model. Compute non-linear response from reflectivity in y_wk
				multByW(y_wk,y_wk);   // synthetic now in y_wk
			  } 
		  }


		// form RHS
		// first, fill first block of rhs = [C_D^{-1/2}.y, L^T.mbar]
		for (i=0,kk=0;i<nStacks;i++)
		  {
			float[] _Si = S[i];
			for(k=0; k<Nm; k++,kk++) rhs[kk] = (double)_Si[k];
		  }
		if (style != FATTI)
		  {
			chisqO = getChsq(S,y_wk,m,m_bar,tII);
			// "effective" data must be y-y(m_0)+X.m_0, so
			for(i=0;i<Nd;i++) rhs[i] -= y_wk[i];
			// form y_wk = X.m = W.J.m, and add
			multByX(m,y_wk); 
			for(i=0;i<Nd;i++) rhs[i] += y_wk[i];
			// now top chunk of rhs contains (y-y(m_0)+X.m_0)
		  }
		multBySqrtCdInv(rhs,rhs);
		// now top chunk of rhs contains Cd^{-1/2}.(y-y(m_0)+X.m_0)

		// then second chunk b_2 = L^T.mbar. At this point, first iteration, m = mbar.

		multByLT(m_bar,m_wk);                  // m_wk = L^T.mbar
		System.arraycopy(m_wk,0,rhs,Nd,N);     // bottom chunk of rhs

		// Fatti check:
		// doFattiCheck()
		
		if (debug)
		  {
			Util.printfileZO("mbar.txt",m,m.length);
			Util.printfileZO("m_wk.txt",m_wk,m_wk.length);
			Util.printfileZO("rhs.txt",rhs,rhs.length);	

			mbar_debug = new DenseDoubleMatrix1D(m); // mbar 
			y_debug = new DenseDoubleMatrix1D(Nd);   // y has C_D^{-1/2}.y
			for(i=0,kk=0;i<nStacks;i++)
			  {
				u =1.0/stacks[i].noise_RMS;
				float[] _Si = S[i];
				for(k=0; k<Nm; k++,kk++) y_debug.setQuick(kk,_Si[k] * u);
			  } 
			Util.debugPrintMatrixToFile("y.txt",y_debug);

			// prior Precision  
			Cpinv_debug = new DenseDoubleMatrix2D(N,N);
			for(k=0,kk=Nm,kkk=2*Nm; k<Nm; k++,kk++,kkk++)
			  {
				l = _labels[k];     
				Cpinv_debug.setQuick(k,k,Cpi11e[l]);
				Cpinv_debug.setQuick(k,kk,Cpi12e[l]);
				Cpinv_debug.setQuick(kk,k,Cpi12e[l]);
				Cpinv_debug.setQuick(k,kkk,Cpi13e[l]);
				Cpinv_debug.setQuick(kkk,k,Cpi13e[l]);
				Cpinv_debug.setQuick(kk,kk,Cpi22e[l]);
				Cpinv_debug.setQuick(kkk,kkk,Cpi33e[l]);
			  }
			
			debug_check(y_debug,Cpinv_debug,mbar_debug);
		  }

		if (false)
		  {
			// Assorted tests only..
			int testcase = 2;
			switch (testcase)
			  {
			  case 1:
				{
				  // OK, so far, single stack 
				  // 1 main ingedients of W.J.(L^T)^{-1}.v
				  for(i=0;i<y_wk.length;i++) y_wk[i] = ((i%3)*i - 1.5)/2000.0;
				  Util.printfileZO("v.txt",y_wk,y_wk.length);
				  multByLTinv(y_wk,m_wk);         // m_wk = (L^T)^{-1}.v
				  Util.printfileZO("Av.txt",m_wk,m_wk.length); // seems OK
				  multByX(m_wk,y_wk);          // y_wk = W.J.m_wk = W.J.(L^T)^{-1}.v
				  Util.printfileZO("Av2.txt",y_wk,y_wk.length);
				  multBySqrtCdInv(y_wk,y_wk);     // a = C_d^{-1/2}.W.J.(L^T)^{-1}.v
				  Util.printfileZO("ans.txt",y_wk,y_wk.length); // seems OK
				  break;
				}
			  case 2:
				{
				  // 1 main ingedients of L^{-1}.J^T.W^T.C_d^{-1/2}.v
				  for(i=0;i<y_wk.length;i++) y_wk[i] = ((i%3)/(double)(i+1) - 1.1)/2.0;
				  multBySqrtCdInv(y_wk,y_wk);     //C_d^{-1/2}.v
				  Util.printfileZO("Av.txt",y_wk,y_wk.length);
				  multByXT(y_wk,m_wk);        // m_wk = J^T.W^T.C_d^{-1/2}.v
				  Util.printfileZO("Av2.txt",m_wk,m_wk.length);
				  multByLinv(m_wk,m_wk);         // m_wk = L^{-1}.J^T.W^T.C_d^{-1/2}.v
				  Util.printfileZO("Av3.txt",m_wk,m_wk.length);
				  break;
				}
			  }
			//System.exit(0);
		  }
	
		// Here, use LSQR conjugate gradient method for inner problem Ax=b, in scaled form
		if (doTiming) tStart = System.nanoTime();
		solver.CG_solve(rhs,m);
		if (doTiming && (verbosity>0)) System.out.printf("CG Solve time %5g(ms)%n",1e-6*(System.nanoTime()-tStart));

		// answer m here is now in rescaled form xi = L^T.m
		// invert for true answer m = (L^T)^{-1}.xi
		multByLTinv(m,m); 

		// compute response of new point into y_wk
		if (style == FATTI)
		  {
			multByX(m,y_wk); 
		  }
		else if (style == BULAND_OMRE)
		  {
			// forward & gradient model
		  	computeBulandOmreFwdAndJac(false,m,y_wk); // need new Jacobian for gradient test
			multByW(y_wk,y_wk);   // synthetic now in y_wk
		  }
		else if (style == ISO_ZOEPPRITZ)
		  {
			// Backtracking apparatus & management of critical behaviour
			lastZoeppUpdateCritical = false;
			if (!computeZoeppritzFwdAndJac(false,m,y_wk)) // need new Jacobian for gradient test
			  {
				lastZoeppUpdateCritical = true;
				// solution critical. Backtrack
				for (double alphaBT=0.5; alphaBT>1e-5; alphaBT *= 0.5)
				  {
					if (verbosity>0)System.out.printf("Backtrack on criticality: alpha=%6g%n",alphaBT);
					for(i=0;i<N;i++) m[i] = mO[i]+0.5*(m[i]-mO[i]);
					if (computeZoeppritzFwdAndJac(false,m,y_wk)) break; // need new Jacobian for gradient test
				  }
			  }
			multByW(y_wk,y_wk);   // synthetic now unrolled in y_wk
		  }
		// convergence criterion
		if (style != FATTI)
		  {
			chisq = getChsq(S,y_wk,m,m_bar,tII);
			// Get gradient at new point, for termination tests			
			// (1) form scaled delta_seismic: rhs = C_D^{-1}.(y(m)-y)
			for (i=0,kk=0;i<nStacks;i++)
			  {
				float[] _Si = S[i];
				u = sqr(1.0/stacks[i].noise_RMS);
				for(k=0; k<Nm; k++,kk++) rhs[kk] = u*(y_wk[kk] - (double)_Si[k]);
			  }			  
			// now top chunk of rhs contains C_D^{-1}. (y-y(m_0))
			multByXT(rhs,m_wk);  // m_wk = J^T.W^T.C_D^{-1}(y-y(m))			  
			multByLinv(m_wk,rhs); // now rhs = L^{-1}.J^T.W^T.C_d^{-1}(y-y(m))
			
			//  if (init) Util.printfileZO("G."+i_outer+".txt",rhs,Nm);
			
			// (2) second chunk; L^T.(m-mbar).
			for(i=0;i<N;i++) m_wk[i] = m[i]-m_bar[i];
			multByLT(m_wk,m_wk);                 // m_wk = L^T.(m-mbar).
			// gradient is grad_xi = L^{-1}.J^T.W^T.C_d^{-1}(y(m)-y)   +  L^T.(m-m_bar)
			for(i=0;i<N;i++) rhs[i] += m_wk[i];  // rhs now has gradient wrt xi
			
			//if (init) Util.printfileZO("Gf."+i_outer+".txt",rhs,Nm);
			
			// get infinity norm of gradient
			for(i=0,infGradNorm=0;i<N;i++) infGradNorm = max(infGradNorm,rhs[i]);

			// show gradient
			//if (init) Util.printfileZO("Grad."+i_outer+".txt",rhs,N);

			// Termination criterion
			 
			// double eps_grad = N* GMW_TAU_F_PWR_ONETHIRD; 
			GMW_grad_test= (infGradNorm < (N* GMW_TAU_F_PWR_ONETHIRD));
			
			if (i_outer>0)
			  {
				// Test if some kind of FP error ends up pointing us uphill. Check u = grad.delta_xi
				// delta_m = m-m0
				for(i=0;i<N;i++) m_wk[i] = m[i]-mO[i];
				multByLT(m_wk,m_wk);   // m_wk = delta_xi = L^T.(m-m0).

				// get infinity norm of scaled step ?
				//for(i=0,infDmNorm=0;i<N;i++) infDmNorm = max(infGradNorm,m_wk[i]);

				// grad.delta_xi
				for(i=0,u=0;i<N;i++) u += gradO[i]*m_wk[i];
			  } else u=1e6;
			if (verbosity>0)
			  {
				System.out.printf("X=%d,Y=%d It=%d,  chisq = %15.8g chisqO = %15.8g, |grad|= %15.8g grad.dm=%15.6g |grad|<ep=%s%n",
								  tII.iX,tII.jY,i_outer,chisq,chisqO,infGradNorm,u,GMW_grad_test);
			  }
			if (chisq > chisqO)
			  {
				if (((chisq - chisqO) < 5*DELTA_CHISQ_EPS) && (u <0)) // don't backtrack on a slight rise
				  {
					// overall step is uphill, even tho' xi gradient is downhill. probably
					// FP error. give up
				  }
				else
				  {
					// Overshooting, but new gradient still too large. Backtrack
					for (double alpha=0.5; alpha>1e-5; alpha *= 0.5)
					  {						
						for(i=0;i<N;i++) m[i] = mO[i]+0.5*(m[i]-mO[i]);
						boolean canBreak=true;
						if (style == ISO_ZOEPPRITZ)
						  {
							if (computeZoeppritzFwdAndJac(false,m,y_wk)) // need new Jacobian for gradient test
							  {
								// point is valid. break if an improvement (Armijo)
								multByW(y_wk,y_wk);   // synthetic now in y_wk
								chisq = getChsq(S,y_wk,m,m_bar,tII);
							  }
							else 
							  {
								canBreak=false;
								if (verbosity>0)System.out.printf("X=%d,Y=%d It      %d,  Zoeppritz critical backtrack %8g%n",
																  tII.iX,tII.jY,i_outer,alpha);
							  }
						  }
						else
						  { 
							// BULAND_OMRE
							// need new Jacobian for gradient test
							computeBulandOmreFwdAndJac(false,m,y_wk);  // reflectivity in y_wk
							multByW(y_wk,y_wk);                       // synthetic now in y_wk
							chisq = getChsq(S,y_wk,m,m_bar,tII);
						  }
						if (verbosity>0)
						  System.out.printf("X=%d,Y=%d It (BT) %d,  chisq = %15.8g chisqO = %15.8g, alpha= %15.8g%n",
											tII.iX,tII.jY,i_outer,chisq,chisqO,alpha);
						if ((chisq < chisqO) && canBreak)	break;
						if (GMW_grad_test && (abs(chisq - chisqO) < DELTA_CHISQ_EPS)) break;
					  }
				  }		  
			  }
			GMW_df_test = (abs(chisq - chisqO) < DELTA_CHISQ_EPS); 
		  }
		else
		  {
			chisq = getChsq(S,y_wk,m,m_bar,tII);
			// comparable feedback
			if (verbosity>0)
			  {
				System.out.printf("X=%d,Y=%d It=%d%n",
								  tII.iX,tII.jY,i_outer);
			  }
		  }

		if (verbosity>1 && (i_outer==0) && (EM_pass==0))
		  {
			// Scatterplots & impedance contours
			// Guess, here need about a total of 3000 points
			int N_POINTS_SCAT_TOT = 3000;
			debugDumpAsciiFaciesSamples("priorSamples3col."+i_outer+".txt",tII.k_start,
										max(2,N_POINTS_SCAT_TOT/Nm), SCATS_AS_LOGZ); 
		  }
		// show synthetic best fits..
		// showSyntheticBestFit(m,S);

		// termination criteria. Fatti fully linearised, so 1 step is correct
		if (style == FATTI) {goodConv = true; break;}
		else 
		  {
		    if (GMW_grad_test && GMW_df_test) {goodConv = true; break;}
			// Use this if a gradient test alone is OK
			//if (GMW_grad_test) {goodConv = true; break;}
			// copy gradient for next use
			System.arraycopy(rhs,0,gradO,0,N);
		  }
	  }		  
	// emergency handling of Zoeppritz critical case
	if (style == ISO_ZOEPPRITZ && lastZoeppUpdateCritical && !goodConv)
	  {
		// here, logic is that Zoeppritz failed with critical state, didn't find an optimum.
		// Emergency : assign mean to model, flag failure.
		// copy of current point
		System.arraycopy(m_bar,0,m,0,N);
		return false;
	  }
	tII.chisq = chisq;
	return true;
  }


  private void setUpPrior(boolean init, TraceInversionInfo tII)
  {
	int i,j,k,kk,kkk,l,k_trend,Nf_comp;
	double Sp,Ss,Sr,vp=0,vs=0,rho=0,Ksp=1.0,u;
	boolean makeHybrid, makeEMworkingCovar;
	double [] wk=null,V=null;
	FaciesTrend FT;

	// adjusted Buland-Omre & Fatti style constants
	if (style == BULAND_OMRE || style == FATTI)
	  {
		b_ref = new double[Nm][nStacks];
		c_ref = new double[Nm][nStacks];
	  }

	// Matrices to represent sparse entries in symmetric CP^{-1}. There are 5 non-zero entries (6 for Fatti)

	// precompute possible entries in Cpi (lots of repetitions)
	makeHybrid = init && (EM_pass==0);
	makeEMworkingCovar = _IH.useApproximateEMAtTraces && makeHybrid;

	// Cholesky factors for each facies
	Nf_comp = Nf;
	if (makeHybrid) Nf_comp++;
	if (makeEMworkingCovar) Nf_comp++;


	// FIXME REMOVE NEXT CHUNK!!!!!!!!!!!
	if (false && init && _Bmf!=null)
	  {	
		// model for Simple3LayerContactsTestProblem , 4 classes
		System.out.printf("FIXME REMOVE ME HERE\n");
		float a=(tII.iX-1)/14.0f;  //a=[0..1]
		double t1=a*74+(1-a)*39;
		double t2=a*84+(1-a)*50;
		for(k=0; k<Nm; k++) 
		  {
			float[] _gam = _Bmf[tII.p_top+k];  
			boolean iG=(k<=53);
			boolean iO=(!iG && (k<=64));
			for(l=0; l<Nf;l++) 
			  {
				if ((k<t1) || (k>t2)) _gam[l] = (l==0?1:0);  //start-point tests as above, Nf=4 case
				else if (iG) _gam[l] = (l==3?1:0);  //start-point tests as above, Nf=4 case
				else if (iO) _gam[l] = (l==2?1:0);  //start-point tests as above, Nf=4 case
				else _gam[l] = (l==1?1:0);  //start-point tests as above, Nf=4 case
			  }
		  }
	  }
	
	if (EM_pass==0)
	  {
		Cpi11e = new double[Nf_comp];
		Cpi12e = new double[Nf_comp];
		Cpi13e = new double[Nf_comp];
		Cpi22e = new double[Nf_comp];
		Cpi23e = new double[Nf_comp];
		Cpi33e = new double[Nf_comp];

		// Allocation for Jacobian pieces. Diagonal & subdiagonal entries, each stack, each property	
		allocJacobian(nStacks,Nm);
	  
		// internal working space for block system of form
		// A = (A11 | I)^T,  b = (y, xi_bar)^T
		// as per writeup. b = augmented data: {Nd data + N variables prior info}
		y_wk = new double[Nd+N];    
		m_wk = new double[N];
		// DSP workspace
		conv_wk = new double[Nm];
	  

		// Fill Prior precision matrix entries
		if (style != FATTI)
		  {
			for(l=0;l<Nf;l++)
			  {
				FT = trends[l];
				Cpi33e[l] = 1.0/sqr(FT.sigrho);
				Cpi22e[l] = 1.0/sqr(FT.sigs);
				Cpi12e[l] = -FT.Bs/sqr(FT.sigs);
				Cpi13e[l] = -FT.Brho/sqr(FT.sigrho);
				Cpi11e[l] = sqr(1.0/FT.sigp) + sqr(FT.Bs/FT.sigs) + sqr(FT.Brho/FT.sigrho);
				// NB Cpi23 element is zero
			  }
			// hybrid covariance, labelled l=Nf
			if (init)
			  {
				// hybrid covariance hacked from cluster dispersion range
				k_trend = Nm/2 + tII.k_start;    // at middle of window
				double[] sigmas=new double[3];
				getEstimatedDispersionRange(k_trend,sigmas);
				// (1) general broad hybrid
				Sp = sqr(sigmas[0]); // sqr(FT.sigp);			
				Ss = sqr(sigmas[1]); // sqr(FT.sigs);
				Sr = sqr(sigmas[2]); // sqr(FT.sigrho);
				// Set variances, but with also SPREAD_FACTORS;
				Cpi11e[Nf] = 1.0/(Sp*sqr(_IH.spread_vp));
				Cpi22e[Nf] = 1.0/(Ss*sqr(_IH.spread_vs));
				Cpi33e[Nf] = 1.0/(Sr*sqr(_IH.spread_rho));
				if (_IH.useApproximateEMAtTraces)
				  {
					// Working EM hybrid covariance
					// spreads here a bit more compact than full hybrid
					Cpi11e[Nf+1] = 1.0/(sqr(sigmas[0]*_IH.spread_EM));
					Cpi22e[Nf+1] = 1.0/(sqr(sigmas[1]*_IH.spread_EM));
					Cpi33e[Nf+1] = 1.0/(sqr(sigmas[2]*_IH.spread_EM));
				  }
			  }
		  }
		else
		  {
			// FATTI, approximate form at middle of window
			// trends enter in {vp,vs,rho} form: here we transform to {log(Zp), log(Zs),log(rho)} form
			// Using C'^{-1} = Xi^T.C^{-1}.Xi,    Xi=X^{-1}, X the Jacobian of the change of variables function
			k_trend = Nm/2 + tII.k_start;    // at middle of window
			for(l=0; l<Nf; l++)
			  {
				FT = trends[l];         // trends for current facies at this sample
				// entries in m
				vp = FT.Ap + FT.Bp*k_trend;  // mean p-wave speed, this facies, this time-sample
				vs = FT.As + FT.Bs*vp;       // mean vs
				rho = FT.Arho + FT.Brho*vp;  // mean rho
				Sp = sqr(FT.sigp);
				Ss = sqr(FT.sigs);
				Sr = sqr(FT.sigrho);
				Cpi11e[l] = sqr(vp) * (1.0/Sp + sqr(FT.Brho)/Sr + sqr(FT.Bs)/Ss);
				Cpi12e[l] = -FT.Bs*vp*vs/Ss;
				Cpi13e[l] = vp*(FT.Bs*(vs-FT.Bs*vp)/Ss - vp/Sp - FT.Brho*(FT.Brho*vp+rho)/Sr);
				Cpi22e[l] = sqr(vs)/Ss;
				Cpi23e[l] = (FT.Bs*vp-vs)*vs/Ss;
				Cpi33e[l] = (sqr(rho) + 2*FT.Brho*rho*vp + sqr(FT.Brho*vp))/Sr 
				  + sqr(vp)/Sp + (sqr(FT.Bs*vp) - 2*FT.Bs*vp*vs + sqr(vs))/Ss;
			  }
			if (init)
			  {	
				// hybrid covariance for label Nf set roughly by cluster-suite span, but uncorrelated
				FT = trends[0];         // trends for current facies at this sample
				// entries in m
				vp = FT.Ap + FT.Bp*k_trend;  // mean p-wave speed, this facies, this time-sample
				vs = FT.As + FT.Bs*vp;       // mean vs
				rho = FT.Arho + FT.Brho*vp;  // mean rho
				double[] sigmas=new double[3];
				getEstimatedDispersionRange(k_trend,sigmas);
				// include spread factors (log-space);
				Sp = sqr(sigmas[0] * _IH.spread_vp); // sqr(FT.sigp);
				Ss = sqr(sigmas[1] * _IH.spread_vs); // sqr(FT.sigs);
				Sr = sqr(sigmas[2] * _IH.spread_rho); // sqr(FT.sigrho);
				Cpi11e[Nf] = sqr(vp)/(Sp);
				Cpi13e[Nf] = -Cpi11e[Nf];
				Cpi22e[Nf] = sqr(vs)/(Ss);
				Cpi23e[Nf] = -Cpi22e[Nf];
				Cpi33e[Nf] = (sqr(rho)/Sr + sqr(vp)/Sp + sqr(vs)/Ss);
				if (_IH.useApproximateEMAtTraces)
				  {
					// Working EM hybrid covariance
					// spreads here a bit more compact than full hybrid
					Sp = sqr(sigmas[0] * _IH.spread_EM); // sqr(FT.sigp);
					Ss = sqr(sigmas[1] * _IH.spread_EM); // sqr(FT.sigs);
					Sr = sqr(sigmas[2] * _IH.spread_EM); // sqr(FT.sigrho);
					Cpi11e[Nf+1] = sqr(vp)/(Sp);
					Cpi13e[Nf+1] = -Cpi11e[Nf+1];
					Cpi22e[Nf+1] = sqr(vs)/(Ss);
					Cpi23e[Nf+1] = -Cpi22e[Nf+1];
					Cpi33e[Nf+1] = (sqr(rho)/Sr + sqr(vp)/Sp + sqr(vs)/Ss);
				  }
			  }
		  }

		// precompute prior Cholesky factors. Lightweight for 
		// Kmeans algorithm, else per-sample assembly for fullEM
		precomputePriorPrecisionFactors(init,tII);
	  }

	// Set up facies-dependent prior-covariance matrix and mean.
	// At initialisation, a hybrid mean is used

	if (doFullEM) 
	  {
		wk = new double[3]; 
		V = new double[3];
	  }
	if (init) Arrays.fill(m,0);
	for(k=0,kk=Nm,kkk=2*Nm; k<Nm; k++,kk++,kkk++) 
	  {
		k_trend = k + tII.k_start;    // effective index for computing loading trend

		// set initial guess of m also at this current mean prior model, unless initialising
		if (doFullEM)
		  {
			// Set Ksp constant independent of memberships			  
			Ksp = get_Ksp_at(k_trend);

			float[] _gam = _Bmf[tII.p_top+k];  // _gam[l] = vector of "memberships", this trace
			if (init)
			  {
				//u = 0.95; double[] wTest={u,(1-u)/2.0,(1-u)/2.0}; // for start-point tests 
				for(l=0,m[k]=m[kk]=m[kkk]=0; l<Nf; l++)
				  {
					FT = trends[l];         // trends for current facies at this sample
					u= FT.initialWeight;  
					u = _gam[l];    // FIXME REMOVE!!!!!!!!!!y
					//u = wTest[l];  //start-point tests as above, Nf=4 case
					// entries in mbar
					vp = FT.Ap + FT.Bp*k_trend;      // mean p-wave speed, this facies, this time-sample
					m[k] += u * vp;                       // mean vp
					m[kk] += u * (FT.As + FT.Bs*vp);        // mean vs
					m[kkk] += u * (FT.Arho + FT.Brho*vp);   // mean rho
				  }				
				vp = m[k];        // For Fatti, this is actually <log(Zp)>, Zp = rho vp
				vs = m[kk];       // For Fatti, this is actually <log(Zs)>, Zs = rho vs
				rho= m[kkk];      // For Fatti, this is actually <log(rho)>
				if (style==FATTI)
				  {
					// transform
					m[k] = log(vp*rho);   // log(Zp)
					m[kk] = log(vs*rho);  // log(Zs)
					m[kkk] = log(rho);    // log(rho)				
				  } 
			  }
			else
			  {
				Arrays.fill(V,0);
				for(l=0;l<Nf;l++)
				  {
					FT = trends[l];         // trends for current facies at this sample
					// entries in mbar, this facies 
					wk[0] = vp = FT.Ap + FT.Bp*k_trend;    // vp, mean p-wave speed, this facies, this time-sample
					wk[1] = FT.As + FT.Bs*vp;              // mean vs
					wk[2] = FT.Arho + FT.Brho*vp;          // mean rho				
					if (style==FATTI)
					  {
						// transform
						wk[0]= log(wk[0] * wk[2]);  // log(Zp)
						wk[1]= log(wk[1] * wk[2]);  // log(Zs)
						wk[2]= log(wk[2]);          // log(rho)				
					  }
					accrueVfromCprecision(V,wk,(double)_gam[l],l);  // V(gamma) = sum_l gamma[l] C_p^{-1}_l mbar_l
				  }
				// now solve Cp^{-1}(gamma).mbar(gamma)=V(gamma) for mbar
				formCpV(V,k);
				// infill precision-membership weighted means...
				m[k] = vp = V[0];      // mean p-wave speed, this facies, this time-sample
				m[kk] = vs = V[1];     // mean vs
				m[kkk] = rho = V[2];   // mean rho
			  }
		  }
		else
		  {	  
			if (!init)
			  {
				l = _labels[k];         // current facies label
				FT = trends[l];         // trends for current facies at this sample
				// entries in mbar 
				m[k] = vp = FT.Ap + FT.Bp*k_trend;       // mean p-wave speed, this facies, this time-sample
				m[kk] = vs = FT.As + FT.Bs*vp;        // mean vs
				m[kkk] = rho = FT.Arho + FT.Brho*vp;  // mean rho
			  }
			else 
			  {
				if (EM_pass>0 && _IH.useApproximateEMAtTraces)
				  {
					// zm[][] is available & useful
					// EM weighted mean from memberships zm[k][l]
					for(l=0,m[k]=m[kk]=m[kkk]=0;l<Nf;l++)
					  {
						FT = trends[l];         // trends for current facies at this sample
						// entries in mbar
						vp = FT.Ap + FT.Bp*k_trend;      // mean p-wave speed, this facies, this time-sample
						m[k] += zm[k][l] * vp;                       // mean vp
						m[kk] += zm[k][l] * (FT.As + FT.Bs*vp);        // mean vs
						m[kkk] += zm[k][l] * (FT.Arho + FT.Brho*vp);   // mean rho
					  }
					vp = m[k];        // For Fatti, this is actually <log(Zp)>, Zp = rho vp
					vs = m[kk];       // For Fatti, this is actually <log(Zs)>, Zs = rho vs
					rho= m[kkk];      // For Fatti, this is actually <log(rho)>
					// Use labels[k] = l = Nf to flag "EM-evolving hybrid mean"
					// Placeholder: use customised covariance labelled Nf+1 on later passes.....
					l = _labels[k] = (byte)(Nf+1);
				  }
				else 
				  {
					// set Hybrid mean as arithmetic average by weights. Initialisation only
					// Same for EM method, but only at startup
					for(l=0,m[k]=m[kk]=m[kkk]=0; l<Nf; l++)
					  {
						FT = trends[l];         // trends for current facies at this sample
						// entries in mbar
						vp = FT.Ap + FT.Bp*k_trend;      // mean p-wave speed, this facies, this time-sample
						m[k] += FT.initialWeight * vp;                       // mean vp
						m[kk] += FT.initialWeight * (FT.As + FT.Bs*vp);        // mean vs
						m[kkk] += FT.initialWeight * (FT.Arho + FT.Brho*vp);   // mean rho
					  }
					vp = m[k];        // For Fatti, this is actually <log(Zp)>, Zp = rho vp
					vs = m[kk];       // For Fatti, this is actually <log(Zs)>, Zs = rho vs
					rho= m[kkk];      // For Fatti, this is actually <log(rho)>
					Ksp = sqr(vs/vp); 
					// Use labels[k] = l = Nf to flag "hybrid mean"
					_labels[k]=(byte)Nf;
					l = Nf;
				  }
			  }
			// Compute entries in vector CP^{-1}.mbar
			if (style==FATTI)
			  {
				m[k] = log(vp*rho);	
				m[kk] = log(vs*rho);	
				m[kkk] = log(rho);	
			  }
		  } // !doFullEM

		if (style == BULAND_OMRE || style==FATTI)
		  {	
			// Fatti & Buland-Omre style setting of AVO constant alpha/beta from facies-weighted mean vsbar/vpbar ratio
			// at this depth. Use same for approx EM algorithm
			if (!init)  // this might already be done above
			  {
				Ksp = get_Ksp_at(k_trend);
			  }
			switch (style)
			  {
			  case FATTI:
				for(i=0;i<nStacks;i++)
				  {
					b_ref[k][i] = -b[i]*Ksp;                      // = +4 Ksp sin^(theta).    Since b[i] = -4sin^2(theta)
					// c_ref_ki = -2 Ksp sin^(theta)+0.5 tan^2(theta). Since a[i] = 0.5(1+tan^2(theta))
					c_ref[k][i] = -0.5*b_ref[k][i] + a[i] - 0.5; 
				  }
				break;
			  case BULAND_OMRE:
				for(i=0;i<nStacks;i++)
				  {
					b_ref[k][i] = b[i]*Ksp;               // = -4 Ksp sin^2(theta).    Since b[i] = -4sin^2(theta)
					c_ref[k][i] = 0.5*(1.0+b_ref[k][i]);  // = 0.5(1-4 Ksp sin^2(theta)
				  }
				break;
			  }
		  }
	  }
  }

  private final double get_Ksp_at(int k_trend)
  {
	int l;
	double vp,vs,u;
	FaciesTrend FT;

	for(l=0,vp=0,vs=0; l<Nf; l++)
	  {
		FT = trends[l];         // trends for current facies at this sample
		// entries in mbar
		u = FT.Ap + FT.Bp*k_trend;  // <vp>, this depth
		vp += FT.initialWeight * u; // weighted mean p-wave speed, this facies, this time-sample
		vs += FT.initialWeight * (FT.As + FT.Bs*u); // weighted mean vs
	  }
	return sqr(vs/vp);          // Ksp = vs^2/vp^2 used and kept constant in Buland/Omre
  }


  private void getEstimatedDispersionRange(int k_trend,double[] sigmas)
  {
	int l;
	double vp,vs,rho;
	double vpmin=Double.MAX_VALUE, vsmin=Double.MAX_VALUE, rmin=Double.MAX_VALUE;
	double vpmax=-Double.MAX_VALUE, vsmax=-Double.MAX_VALUE, rmax=-Double.MAX_VALUE;
	FaciesTrend FT;

	for(l=0; l<Nf; l++)
	  {
		FT = trends[l];         // trends for current facies at this sample
		// entries in m
		vp = FT.Ap + FT.Bp*k_trend;  // mean p-wave speed, this facies, this time-sample
		vs = FT.As + FT.Bs*vp;       // mean vs
		rho = FT.Arho + FT.Brho*vp;  // mean rho
		vpmin = min(vp-FT.sigp,vpmin);
		vsmin = min(vs-FT.sigs,vsmin);
		rmin = min(rho-FT.sigrho,rmin);
		vpmax = max(vp+FT.sigp,vpmax);
		vsmax = max(vs+FT.sigs,vsmax);
		rmax = max(rho+FT.sigrho,rmax);
	  }
	sigmas[0] = vpmax -vpmin;
	sigmas[1] = vsmax -vsmin;
	sigmas[2] = rmax -rmin;
  }

  void doFattiCheck()
  {
	int i,j,k;
	double[][] P = new double[3][3];
	setPfromCprecision(P,Nf);
	System.out.println("mean");
	for(j=0,k=0;j<3;j++,k+=Nm) System.out.printf("%f ",m[k]);
	System.out.printf("\nPrecision\n");
	for (i=0;i<3;i++)
	  {
		for(j=0;j<3;j++) System.out.printf("%15.8g ",P[i][j]);
		System.out.printf("\n");
	  }
  }


  void showSyntheticBestFit(double[] m,float[][] S)
  {
	int i;
	float[] Ss=new float[Nm];
	switch (style)
	  {
	  case FATTI:
		multByX(m,y_wk); 
		break;
	  case BULAND_OMRE:
		computeBulandOmreFwdAndJac(true,m,y_wk);  // reflectivity in y_wk
		multByW(y_wk,y_wk);                       // synthetic now in y_wk
		break;
	  case ISO_ZOEPPRITZ:	  
		computeZoeppritzFwdAndJac(true,m,y_wk); // reflectivity in y_wk
		multByW(y_wk,y_wk);   // synthetic now in y_wk
		break;
	  }
	for (i=0;i<nStacks;i++) 
	  {
		Util.printfileZO("Strue."+i+".txt",S[i],Nm);
		for(int j=i*Nm,jj=0;jj<Nm;jj++,j++) Ss[jj]=(float)y_wk[j];
		Util.printfileZO("Ssynth."+i+".txt",Ss,Nm);
	  }
  }

  /**
	 Fill diagonal & subdiagonal entries of Jacobian pieces.
	 Jacobian treated as a 3-block matrix J=(Jp|Js|Jr), each block
	 is diagonal + 1 super-diagonal. The blocks correspond to the
	 vp, vs, rho chunks in the model vector m. Reflectivity is written, 
	 unrolled, into y[].
  */
  private void computeFwdAndJac(double[] m,double[] y)
  {
	switch (style)
	  {
	  case FATTI:
		computeFwdAndJacFatti(m);
		break;
	  case BULAND_OMRE:
		computeBulandOmreFwdAndJac(false,m,y);
		break;
	  case ISO_ZOEPPRITZ:
		computeZoeppritzFwdAndJac(false,m,y);
		break;
	  }
  }

  /**
	 Fatti style Jacobian
  */
  private void computeFwdAndJacFatti(double[] m)
  {	
	int i,k,kk,kkk;
	double av,diff,u;	

	// assemble Jacobian for current model in m[]
	// a[i] = 0.5(1+tan^2(theta))
	// b_ref[k][i] = 4 Ksp sin^(theta).
	// c_ref[k][i] = -2 Ksp sin^(theta)+0.5 tan^2(theta). 
	for(k=0,kk=Nm,kkk=2*Nm; k<Nmm1; k++,kk++,kkk++) 
	  {
		// log p-wave imp.
		for(i=0;i<nStacks;i++)
		  {
			u = -a[i];
			JpD[i][k] = u;     // diagonal
			JpSD[i][k] = -u;   // super-diagonal
		  }
		// log s-wave imp
		for(i=0;i<nStacks;i++)
		  {
			u = b_ref[k][i];
			JsD[i][k] = u;     // diagonal
			JsSD[i][k] = -u;   // super-diagonal
		  }
		// log rho - density
		for(i=0;i<nStacks;i++)
		  {
			u = c_ref[k][i];
			JrD[i][k] = u;     // diagonal
			JrSD[i][k] = -u;   // super-diagonal
		  }
	  }
  }

  /**
	 Buland-Omre style forward model & Jacobian
  */
  private void computeBulandOmreFwdAndJac(boolean fwdOnly, double[] m,double[] r)
  {
	int i,k,kk,kkk;
	double av,diff,u,D;	

	// assemble Jacobian for current model in m[]
	if (!fwdOnly)
	  {
		// Fwd model plus Jacobian
		for(k=0,kk=Nm,kkk=2*Nm; k<Nmm1; k++,kk++,kkk++) 
		  {
			// p-wave velocity
			av = (m[k]+m[k+1])/2.0;
			diff = (m[k+1]-m[k]);
			D = diff/av;
			for(i=0;i<nStacks;i++)
			  {
				u = -a[i]*(1.0+0.5*D)/av;             // a = 0.5(1+tan^2(theta))
				JpD[i][k] = u;     // diagonal
				JpSD[i][k] = -u;   // super-diagonal
				r[k+i*Nm] = a[i]*D;   // reflectivity p-piece
			  }
			// s-wave velocity
			av = (m[kk]+m[kk+1])/2.0;
			diff = (m[kk+1]-m[kk]);
			D = diff/av;
			for(i=0;i<nStacks;i++)
			  {
				u = -b_ref[k][i]*(1.0+0.5*D)/av;       // b_ref = - 4 Ksp sin^2(theta)
				JsD[i][k] = u;     // diagonal
				JsSD[i][k] = -u;   // super-diagonal
				r[k+i*Nm] += b_ref[k][i]*D;   // reflectivity s-piece
			  }
			// rho, density
			av = (m[kkk]+m[kkk+1])/2.0;
			diff = (m[kkk+1]-m[kkk]);
			D = diff/av;
			for(i=0;i<nStacks;i++)
			  {
				u = -c_ref[k][i]*(1.0+0.5*D)/av;     // c_ref = (1- 4 Ksp sin^2(theta))/2
				JrD[i][k] = u;     // diagonal
				JrSD[i][k] = -u;   // super-diagonal
				r[k+i*Nm] += c_ref[k][i]*D;   // reflectivity rho-piece
			  }
		  }
		// last reflectivity is zero
		for(i=0;i<nStacks;i++) 	r[Nmm1+i*Nm] =0;
		  
		// fragment to check above via finite diffs
		/*
		  if (false)
		  {
		  double EPS=1e-6;
		  double ope=(1.0+EPS);

		  // base model
		  computeBulandOmreFwdModel(m,r);
		  double[] rp=r.clone();
		  double[] mp=m.clone();

		  double[] _Jcmp=JrSD[0];
		  double[] Janal=_Jcmp.clone();


		  // vp
		  for(k=0; k<Nmm1; k+=2) mp[k]*=ope;
		  computeBulandOmreFwdModel(mp,rp);
		  for(i=0;i<nStacks;i++)
		  {
		  for(k=i*Nm; k<Nmm1; k+=2)
		  {
		  JpD[i][k] = (rp[k]-r[k])/(m[k]*EPS);
		  JpSD[i][k] = -JpD[i][k];
		  } 
		  }
		  System.arraycopy(m,0,mp,0,N);
		  for(k=1; k<Nmm1; k+=2) mp[k]*=ope;
		  computeBulandOmreFwdModel(mp,rp);
		  for(i=0;i<nStacks;i++)
		  {
		  for(k=i*Nm+1; k<Nmm1; k+=2)
		  {
		  JpD[i][k] = (rp[k]-r[k])/(m[k]*EPS);
		  JpSD[i][k] = -JpD[i][k];
		  } 
		  }
		  System.arraycopy(m,0,mp,0,N);
		  // vs
		  for(k=0,kk=Nm; k<Nmm1; k+=2,kk+=2) mp[kk]*=ope;
		  computeBulandOmreFwdModel(mp,rp);
		  for(i=0;i<nStacks;i++)
		  {
		  for(k=i*Nm,kk=Nm; k<Nmm1; k+=2,kk+=2)
		  {
		  JsD[i][k] = (rp[k]-r[k])/(m[kk]*EPS);
		  JsSD[i][k] = -JsD[i][k];
		  } 
		  }
		  System.arraycopy(m,0,mp,0,N);
		  for(k=1,kk=Nm+1; k<Nmm1; k+=2,kk+=2) mp[kk]*=ope;
		  computeBulandOmreFwdModel(mp,rp);
		  for(i=0;i<nStacks;i++)
		  {
		  for(k=i*Nm+1,kk=Nm+1; k<Nmm1; k+=2,kk+=2)
		  {
		  JsD[i][k] = (rp[k]-r[k])/(m[kk]*EPS);
		  JsSD[i][k] = -JsD[i][k];
		  } 
		  }
		  System.arraycopy(m,0,mp,0,N);

		  // rho
		  for(k=0,kk=2*Nm; k<Nmm1; k+=2,kk+=2) mp[kk]*=ope;
		  computeBulandOmreFwdModel(mp,rp);
		  for(i=0;i<nStacks;i++)
		  {
		  for(k=i*Nm,kk=2*Nm; k<Nmm1; k+=2,kk+=2)
		  {
		  JrD[i][k] = (rp[k]-r[k])/(m[kk]*EPS);
		  JrSD[i][k] = -JrD[i][k];
		  } 
		  }
		  System.arraycopy(m,0,mp,0,N);
		  for(k=1,kk=2*Nm+1; k<Nmm1; k+=2,kk+=2) mp[kk]*=ope;
		  computeBulandOmreFwdModel(mp,rp);
		  for(i=0;i<nStacks;i++)
		  {
		  for(k=i*Nm+1,kk=2*Nm+1; k<Nmm1; k+=2,kk+=2)
		  {
		  JrD[i][k] = (rp[k]-r[k])/(m[kk]*EPS);
		  JrSD[i][k] = -JrD[i][k];
		  } 
		  }
		  computeBulandOmreFwdModel(m,r);
		  {
		  double[] diffs=Janal.clone();
		  double mx=0;
		  for(k=0;k<diffs.length;k++)
		  {
		  double e = abs(Janal[k]);
		  diffs[k]=(Janal[k]-_Jcmp[k])/((e!=0)?e:1);
		  mx=max(mx,abs(diffs[k]));
		  }
		  Util.printfileZO("errs.txt",diffs,diffs.length);
		  System.out.println("MAX J err="+mx);
			  
		  }
		  }
		*/
		
	  }
	else
	  {
		// fwd only
		computeBulandOmreFwdModel(m,r);
	  }

	// debugging
	if (debug)
	  {
		int j;
		int N=3*Nm;
		Jdebug = new DenseDoubleMatrix2D(Nd,N);
		Wdebug = new DenseDoubleMatrix2D(Nd,Nd);

		// block-diagonal  W
		for(i=0;i<nStacks;i++)
		  {
			//u =1.0;                  // unscaled
			u= 1.0/stacks[i].noise_RMS; // prescaling by C_d^{-1/2}
			DenseDoubleMatrix2D Wd = (DenseDoubleMatrix2D)Wdebug.viewPart(i*Nm,i*Nm,Nm,Nm);
			WaveletOp _WO = W[i];
			double[] _w =_WO.f;
			int Nw = _w.length;
			for(j=0;j<Nm;j++)
			  {
				for(k=0;k<Nm;k++)
				  {
					kk = j-k +_WO.n_precursor;
					if(kk<0 || kk>=min(Nm,Nw)) continue;
					Wd.setQuick(j,k,_WO.f[kk] * u);  // set W -> C_D^{-1/2}.W
				  }
			  }
		  }
		// Jacobian
		for(i=0;i<nStacks;i++)
		  {
			DenseDoubleMatrix2D J;
			// p
			J = (DenseDoubleMatrix2D)Jdebug.viewPart(i*Nm,0,Nm,Nm);
			for(j=0;j<Nmm1;j++) J.setQuick(j,j,JpD[i][j]);
			for(j=0;j<Nmm1;j++) J.setQuick(j,j+1,JpSD[i][j]);
			// s
			J = (DenseDoubleMatrix2D)Jdebug.viewPart(i*Nm,Nm,Nm,Nm);
			for(j=0;j<Nmm1;j++) J.setQuick(j,j,JsD[i][j]);
			for(j=0;j<Nmm1;j++) J.setQuick(j,j+1,JsSD[i][j]);
			// rho
			J = (DenseDoubleMatrix2D)Jdebug.viewPart(i*Nm,2*Nm,Nm,Nm);
			for(j=0;j<Nmm1;j++) J.setQuick(j,j,JrD[i][j]);
			for(j=0;j<Nmm1;j++) J.setQuick(j,j+1,JrSD[i][j]);
		  }
	  }
  }

  void computeBulandOmreFwdModel(double[] m,double[] r)
  {
	int i,k,kk,kkk;
	double av,diff,u,D;	

	// fwd only
	for(k=0,kk=Nm,kkk=2*Nm; k<Nmm1; k++,kk++,kkk++) 
	  {
		// p-wave velocity
		av = (m[k]+m[k+1])/2.0;
		diff = (m[k+1]-m[k]);
		D = diff/av;
		for(i=0;i<nStacks;i++)
		  {
			// a = 0.5(1+tan^2(theta)
			r[k+i*Nm] = a[i]*D;   // reflectivity p-piece
		  }
		// s-wave velocity
		av = (m[kk]+m[kk+1])/2.0;
		diff = (m[kk+1]-m[kk]);
		D = diff/av;
		for(i=0;i<nStacks;i++)
		  {
			// b_ref = - 4 Ksp sin^2(theta)
			r[k+i*Nm] += b_ref[k][i]*D;   // reflectivity s-piece
		  }
		// rho - density
		av = (m[kkk]+m[kkk+1])/2.0;
		diff = (m[kkk+1]-m[kkk]);
		D = diff/av;
		for(i=0;i<nStacks;i++)
		  {
			// c_ref = (1- 4 Ksp sin^2(theta))/2
			r[k+i*Nm] += c_ref[k][i]*D;   // reflectivity rho-piece
		  }
	  }
	
	// last reflectivity is zero
	for(i=0;i<nStacks;i++) 	r[Nmm1+i*Nm] =0;
  }

  /**
	 Zoeppritz forward model and Jacobian. Model m[] has blocks m={vp
	 | vs | rho}, each of length Nm,  and we compute reflectivity into
	 R[], which is unrolled over stacks. Incident angles are fixed for each layer,
	 as per the Constructor for the Zoeppritz[] array.
	 Returns true if all OK, false if something went critical (in which case method bails early, leaving
	 partially completed R[], Jacobian
  */
  private final boolean computeZoeppritzFwdAndJac(boolean fwdOnly,double[] m,double[] R)
  {
	int i,j,k,kk,kkk;
	double EPS=1e-6;
	double ope=0;
	double mN,Rpp=0,RppD=0;
	double[] _JpD=null, _JpSD=null, _JsD=null, _JsSD=null, _JrD=null, _JrSD=null;

	if (!fwdOnly) ope=(1.0+EPS);
	for(i=0;i<nStacks;i++)
	  {
		Zoeppritz _ZC = ZC[i];
		if (fwdOnly) 
		  {
			// forward model only
			for(k=0,kk=Nm,kkk=2*Nm,j=i*Nm; k<Nmm1; k++,kk++,kkk++,j++) 
			  {
				Rpp = _ZC.zoeppritz_Rpp(m[k],m[k+1],m[kk],m[kk+1],m[kkk],m[kkk+1]);
				if (Rpp==-Double.MAX_VALUE) return false; // critical
				// store reflectivity in successive blocks of R[]
				R[j] = Rpp;
			  }
			R[j]=0; // last sample
		  }
		else
		  {
			// Acquire Jacobian by simple fwd diffs 
			_JpD  = JpD[i];
			_JpSD = JpSD[i];
			_JsD  = JsD[i];
			_JsSD = JsSD[i];
			_JrD  = JrD[i];
			_JrSD = JrSD[i];
			for(k=0,kk=Nm,kkk=2*Nm,j=i*Nm; k<Nmm1; k++,kk++,kkk++,j++) 
			  {
				Rpp = _ZC.zoeppritz_Rpp(m[k],m[k+1],m[kk],m[kk+1],m[kkk],m[kkk+1]);
				if (Rpp==-Double.MAX_VALUE) return false; // critical
				// store reflectivity in successive blocks of R[]
				R[j] = Rpp;

				// fwd diffs on all 6 properties
				// vp1
				RppD = _ZC.zoeppritz_Rpp(mN=m[k]*ope, m[k+1], m[kk], m[kk+1], m[kkk], m[kkk+1]);
				if (RppD == -Double.MAX_VALUE) return false; // critical
				_JpD[k] = (RppD-Rpp)/(mN-m[k]);     // diagonal
				// vp2
				RppD = _ZC.zoeppritz_Rpp(m[k], mN=ope*m[k+1], m[kk], m[kk+1], m[kkk], m[kkk+1]);
				if (RppD == -Double.MAX_VALUE) return false; // critical
				_JpSD[k] = (RppD-Rpp)/(mN-m[k+1]);   // superdiagonal
				// vs1
				RppD = _ZC.zoeppritz_Rpp(m[k], m[k+1], mN=ope*m[kk], m[kk+1], m[kkk], m[kkk+1]);
				if (RppD == -Double.MAX_VALUE) return false; // critical
				_JsD[k] = (RppD-Rpp)/(mN-m[kk]);     // diagonal
				// vs2
				RppD = _ZC.zoeppritz_Rpp(m[k], m[k+1], m[kk], mN=ope*m[kk+1], m[kkk], m[kkk+1]);
				if (RppD == -Double.MAX_VALUE) return false; // critical
				_JsSD[k] = (RppD-Rpp)/(mN-m[kk+1]);     // superdiagonal
				// rho1
				RppD = _ZC.zoeppritz_Rpp(m[k], m[k+1], m[kk], m[kk+1], mN=ope*m[kkk], m[kkk+1]);
				if (RppD == -Double.MAX_VALUE) return false; // critical
				_JrD[k] = (RppD-Rpp)/(mN-m[kkk]);     // diagonal
				// rho2
				RppD = _ZC.zoeppritz_Rpp(m[k], m[k+1], m[kk], m[kk+1], m[kkk], mN=ope*m[kkk+1]);
				if (RppD == -Double.MAX_VALUE) return false; // critical
				_JrSD[k] = (RppD-Rpp)/(mN-m[kkk+1]);     // superdiagonal
			  }
			R[j]=0; // last sample
		  }
	  }
	return true; // All OK. No criticality encountered
  }


  // Main CG Matrix-vector product routine
  // returns a = A.v or a=A^T.v 
  public void Av_product(boolean transp,double[] v,double[] a)
  {
	int i,k;
	if (!transp)
	  {
		multByLTinv(v,m_wk);         // m_wk = (L^T)^{-1}.v
		multByX(m_wk,y_wk);          // y_wk = W.J.m_wk = W.J.(L^T)^{-1}.v
		// Util.printfileZO("Av.txt",y_wk,y_wk.length);
		multBySqrtCdInv(y_wk,a);     // a = C_d^{-1/2}.W.J.(L^T)^{-1}.v
		// last block only needs to be multiplied by I, so copy it in...
		for(i=0,k=Nd; i<N; i++,k++) a[k] = v[i];
	  }
	else
	  {
		multBySqrtCdInv(v,y_wk);    // y_wk = C_d^{-1/2}.v
		multByXT(y_wk,m_wk);        // m_wk = J^T.W^T.y_wk = J^T.W^T.C_d^{-1/2}.v
		multByLinv(m_wk,a);         // a = L^{-1}.m_wk =  L^{-1}.J^T.W^T.C_d^{-1/2}.v = A11^T.v
		// add back in second block, as per A^T = (A11^T | I)
		for(i=0,k=Nd; i<N; i++,k++) a[i] += v[k];
	  }
  }

  /**
	 Perform ans = C_d^{-1/2}.v
	 sizes: expect ans[N],v[N] or longer
	 Can work in-situ.
  */
  void multBySqrtCdInv(double[] v,double[] ans)
  {
	int i,k,kk;
	double u;
	for(i=0,kk=0;i<nStacks;i++)
	  {
		u =1.0/stacks[i].noise_RMS;
		for(k=0; k<Nm; k++,kk++) ans[kk] = u*v[kk];
	  }
  }

  /**
	 Form (y-y_true).C_d^{-1}.(y-y_true)
  */
  final double getChisq(double[] y,double[] y_true)
  {
	int i,k,kk;
	double u,s;
	for(i=0,kk=0,s=0.0;i<nStacks;i++)
	  {
		u = 1.0/stacks[i].noise_RMS;
		for(k=0; k<Nm; k++,kk++) s += sqr(u*(y[kk]-y_true[kk]));
	  }
	return s;
  }

  /**
	 Form total chisq from unrolled response in y
  */
  final double getChsq(float[][] S, double[] y,double[] m, double[] mbar,TraceInversionInfo tII)
  {
	int k,kk,kkk,l,k_trend=0,lmin,lmax;
	double u,s,vp=0,vs=0,rho=0,chisq=0;
	float[] _gam=null;
	FaciesTrend FT;

	// data term
	for (l=0,kk=0,chisq=0;l<nStacks;l++)
	  {
		float[] _Sl = S[l];
		u = 1.0/stacks[l].noise_RMS;
		for(k=0; k<Nm; k++,kk++) chisq += sqr(u*((double)_Sl[k] - y[kk]));
	  }

	// prior term. (m-mbar)^T.Cp^{-1}.(m-mbar)
	double[] dm={0,0,0},dx={0,0,0};
	
	u=0.0;
	lmin=0;
	lmax=Nf-1;
	for(k=0,kk=Nm,kkk=2*Nm; k<Nm; k++,kk++,kkk++)
	  {
		if (!doFullEM) 
		  {
			lmin = lmax = _labels[k];  
			vp = mbar[k];
			vs = mbar[kk];
			rho = mbar[kkk];
		  }
		else 
		  {
			_gam = _Bmf[tII.p_top+k];  // _gam[l] = vector of "memberships", this trace
			k_trend = k + tII.k_start;
		  }
		for (l=lmin; l<=lmax; l++)
		  {
			if (doFullEM)
			  {
				FT = trends[l]; // trends for current facies at this sample
				// entries in mbar
				vp = FT.Ap + FT.Bp*k_trend;   // mean p-wave speed, this facies, this time-sample
				vs = FT.As + FT.Bs*vp;        // mean vs
				rho = FT.Arho + FT.Brho*vp;    // mean rho			  
				if (style == FATTI)
				  {
					vp = log(vp*rho);     // Xform to log(Zp),log(Zs),log(rho) space	
					vs = log(vs*rho);	
					rho = log(rho);
				  }
			  }
			dm[0] = m[k]   - vp;          // dvp
			dm[1] = m[kk]  - vs;          // dvs
			dm[2] = m[kkk] - rho;          // drho
			
			// Compute entries in vector dx = CP^{-1}.dm
			dx[0] = Cpi11e[l] * dm[0] + Cpi12e[l] * dm[1] + Cpi13e[l] * dm[2];   // vp  block
			dx[1] = Cpi12e[l] * dm[0] + Cpi22e[l] * dm[1] + Cpi23e[l] * dm[2];   // vs  block
			dx[2] = Cpi13e[l] * dm[0] + Cpi23e[l] * dm[1] + Cpi33e[l] * dm[2];   // rho block
			// sum is ||m-mbar_l||_{C_{p,l}^{-1}}   =  dm.dx
			s = dm[0]*dx[0] + dm[1]*dx[1] + dm[2]*dx[2];
			if (doFullEM) 
			  {
				// s -= logDet_invprior[l];
				s *= (double)_gam[l];
			  }
			u+=s;
		  }
	  }
	chisq += u;
	return chisq;
  }

  /**
	 Perform
	 ans = X.xi = (W.J).xi
  */
  void multByX(double[] xi,double[] ans)
  {
	int i,j,k,ka,k0,i_b;
	double[] _JD=null,_JSD=null;

	Arrays.fill(ans,0,N,0.0); // zero 0...N-1
	for(i=0;i<nStacks;i++)
	  {	
		k0 = i*Nm;
		for(i_b=0;i_b<3;i_b++)
		  {
			// i_b=0,1,2 = p-part, s-part, rho-part
			// Now multiply y by Jacobian
			switch (i_b)
			  {
			  case 0:	
				_JD = JpD[i];
				_JSD = JpSD[i];
				break;
			  case 1:	
				_JD = JsD[i];
				_JSD = JsSD[i];
				break;
			  case 2:	
				_JD = JrD[i];
				_JSD = JrSD[i];
				break;
			  }
			ka = i*Nm;  // start index of answer
			k = i_b*Nm; // start index of chunk of rhs y in multiply 
			// 1st.....2nd-last row 
			for (j=0;j<Nmm1;j++,k++,ka++) ans[ka] += _JD[j] * xi[k] + _JSD[j] * xi[k+1];
		  }
	  }

	// Now, diagonal blockwise convolution with wavelet
	double[] wk = new double[Nm];
	for(i=0;i<nStacks;i++)
	  {
		System.arraycopy(ans,ka = i*Nm,conv_wk,0,Nm);
		// form vector wk = W.ans, for this stack
		//Util.printfileZO("wkB."+i+".txt",wk,wk.length);
		DSP.convolve(W[i].f.length, -W[i].n_precursor, W[i].f, 
					 Nm,0,conv_wk, /* conv_wk has chunk of length Nm in ans starting at i*Nm */
					 Nm,0,wk);
		//Util.printfileZO("wkA."+i+".txt",wk,wk.length);
		// overwrite convolution into correct chunk of "ans"
		System.arraycopy(wk,0,ans,ka,Nm);
	  } 
  }

  /**
	 Convolve reflectivities to get 
	 ans = diag{W}.r
	 Expect ans[0..N-1], r[0...N-1],   N=3*Nm
	 Can operate in-situ (i.e. overwrite r with its convolved response)
  */
  void multByW(double[] r,double[] ans)
  {
	int i,ka;

	// Diagonal blockwise convolution with wavelet
	double[] wk = new double[Nm];
	for(i=0;i<nStacks;i++)
	  {
		// copy reflectivities for ith stack into conv_wk
		System.arraycopy(r,ka = i*Nm,conv_wk,0,Nm);
		// form vector wk = W.ans, for this stack
		DSP.convolve(W[i].f.length, -W[i].n_precursor, W[i].f, 
					 Nm,0,conv_wk, /* conv_wk has chunk of length Nm in ans starting at i*Nm */
					 Nm,0,wk);
		// overwrite convolution into correct chunk of "ans"
		System.arraycopy(wk,0,ans,ka,Nm);
	  } 
  }


  /**
	 Perform ans = (J^T.W^T).y
  */
  void multByXT(double[] y,double[] ans)
  {
	int i,j,k,kS,i_b;
	double[] _JD=null,_JSD=null;
	double[] wk = new double[Nm];
	Arrays.fill(ans,0,N,0.0); // zero elements 0....N-1
	for(i=0;i<nStacks;i++)
	  {
		System.arraycopy(y,i*Nm,conv_wk,0,Nm);
		// form vector wk = W^T.C_D^{-1}.y, for this stack
		DSP.convolve(WT[i].f.length, -WT[i].n_precursor, WT[i].f, 
					 Nm,0,conv_wk, /* use conv_wk: it has chunk of length Nm in y[] starting at i*Nm */
					 Nm,0,wk);
		// expect, here, wk =  tranp. convolution of WT[i] with block y_i
		for(i_b=0; i_b<3; i_b++)
		  {
			// i_b=0,1,2 = p-part, s-part, rho-part
			// Now multiply wk by transposed Jacobian
			switch (i_b)
			  {
			  case 0:	
				_JD = JpD[i];
				_JSD = JpSD[i];
				break;
			  case 1:	
				_JD = JsD[i];
				_JSD = JsSD[i];
				break;
			  case 2:	
				_JD = JrD[i];
				_JSD = JrSD[i];
				break;
			  }
			kS=i_b*Nm;
			// for(j=0,k=kS; j<Nm;j++,k++) ans[k] = wk[j]; // identity, for debugging. Comment out!
			for(j=0,k=kS; j<Nmm1;j++,k++) ans[k] += _JD[j] * wk[j];   // diagonal piece
			k = kS+1;
			for(j=0;j<Nmm1;j++,k++) ans[k] += _JSD[j] * wk[j];        // subdiagonal piece
		  }
	  }
  }

  // multiply xi[] by (L^T)^{-1}
  // can be called in-situ (i.e. ans=xi)
  private void multByLTinv(double[] xi,double[] ans)
  {
	multByU(LTinv_prior,xi,ans);
  }

  // multiply xi[] by L^T
  // can be called in-situ (i.e. ans=xi)
  private void multByLT(double[] xi,double[] ans)
  {
	multByU(LT_prior,xi,ans);
  }

  // Multiply xi[] by upper triangular matrix U of node label l
  // can be called in-situ (i.e. ans = xi)
  private void multByU(double[][][] Uf,double[] xi,double[] ans)
  {
	int k,kk,kkk,l;
	double[][] U;

	for(k=0,kk=Nm,kkk=2*Nm; k<Nm; k++,kk++,kkk++) 
	  {
		// use either hard-snap endmember Cholesky (Kmeans) or precision-weighted mean (EM)
		l = doFullEM ? k : _labels[k];           
		U = Uf[l];  // correct matrix U for facies at this block k
		ans[k] = U[0][0] * xi[k] + U[0][1] * xi[kk] + U[0][2] * xi[kkk];
		ans[kk] = U[1][1] * xi[kk] + U[1][2] * xi[kkk];
		ans[kkk] = U[2][2] * xi[kkk];
	  }
  }

  // multiply xi[] by L^{-1}. Is OK insitu
  void multByLinv(double[] xi,double[] ans)
  {
	int k,kk,kkk,l;
	double[][] LTI;

	for(k=0,kk=Nm,kkk=2*Nm; k<Nm; k++,kk++,kkk++) 
	  {
		l = doFullEM ? k : _labels[k];           
		LTI = LTinv_prior[l];  // (L^T)^{-1} for facies at this block k
		// multiply by L^{-1}, transpose of above
		ans[kkk] = LTI[0][2] * xi[k] + LTI[1][2] * xi[kk] + LTI[2][2] * xi[kkk];
		ans[kk] = LTI[0][1] * xi[k] +  LTI[1][1] * xi[kk];
		ans[k] = LTI[0][0] * xi[k];
	  }
  }

  

  private void precomputePriorPrecisionFactors(boolean init,TraceInversionInfo tII)
  {
	int i,j,l,Nf_comp;

	boolean makeHybrid = init;
	boolean makeEMworkingCovar = _IH.useApproximateEMAtTraces && makeHybrid;

	// Cholesky factors for each facies
	Nf_comp = Nf;
	if (makeHybrid) Nf_comp++;
	if (makeEMworkingCovar) Nf_comp++;

	if (!doFullEM)
	  {
		// All entries correspond to "pure mixture components". 
		// Simply compute these in sparse forms of LTinv_prior[l];
		LT_prior = new double[Nf_comp][3][3];
		LTinv_prior = new double[Nf_comp][3][3];
		logDet_invprior = new double[Nf];
		for(l=0;l<Nf_comp;l++)
		  {
			// Entries in CP^{-1} are, for lth facies
			// Cpi11e[l],Cpi12e[l],Cpi13e[l],Cpi12e[l],Cpi22e[l],Cpi13e[l],Cpi33e[l]
			double[][] P = LT_prior[l];  // fill upper triangle only
			setPfromCprecision(P,l);
			getLTinvElements(P,LTinv_prior[l],(l<Nf),logDet_invprior,l);	
		  }
	  } // ...!doFullEM
	else
	  {
		// doFullEM
		// membership-weighted precisions for full EM algorithm
		
		if (init)
		  {
			// Broad initial prior.........
			LT_prior = new double[Nm][][];
			LTinv_prior = new double[Nm][][];
			logDet_invprior = new double[Nm];
			l = Nf; // use mongrel at init
			LT_prior[0] = new double[3][3];
			LTinv_prior[0] = new double[3][3];
			double[][] P = LT_prior[0]; 
			setPfromCprecision(P,l);     // stuffs Cpixx[Nf] -> LT_prior[i]; 
			getLTinvElements(P,LTinv_prior[0],false,logDet_invprior,l);
			for(i=0,j=tII.p_top; i<Nm; i++,j++)
			  {
				LT_prior[i] =  LT_prior[0]; // fill upper triangle only
				LTinv_prior[i] = LTinv_prior[0];
			  }
		  }
		else
		  {
			LT_prior = new double[Nm][3][3];
			LTinv_prior = new double[Nm][3][3];
			logDet_invprior = new double[Nm];
			// membership labels in Bmf[i][l] start at j = tII.p_top; 
			for(i=0,j=tII.p_top; i<Nm; i++,j++)
			  {
				// form P = \sum_l \gamma_l Cp^{-1}_l as per membership weighted precision
				// reference to storage we are going to *fill* (not use)
				double[][] P = LT_prior[i];  // From above, initialised at 0. fill upper triangle only
				for(l=0;l<Nf;l++)
				  {
					// Entries in CP^{-1} are, for lth facies
					// Cpi11e[l],Cpi12e[l],Cpi13e[l],Cpi12e[l],Cpi22e[l],Cpi13e[l],Cpi33e[l]				
					accruePfromCprecision(P,(double)_Bmf[j][l],l);
				  }
				getLTinvElements(P,LTinv_prior[i],true,logDet_invprior,i);			
			  }
		  }
	  }
  }
  
  /*
	Get Cholesky factors, inverses etc of all the 3x3 matrices. Will be called with  
	P -> LT_prior[.],        upper triangle filled with weighted Cp^{-1}_eff
	Pinv -> LTinv_prior[.]
  */
  private static final void getLTinvElements(double[][] P, double[][] Pinv,
									  boolean computeLogDet,double[] logDet_invprior,int k)
  {
	int i,j;

	Util.CholeskyLtransp(P);
	// Precompute & save log(determinant) while we're here if requested
	// only used in classification, not LSQR part. Skip for hybrid
	if (computeLogDet) logDet_invprior[k] = log(sqr(P[0][0] * P[1][1] * P[2][2]));
	// copy upper tri: Pinv is typically LTinv_prior[i]
	// double[][] Pinv = LTinv_prior[i];
	for(i=0;i<3;i++)
	  for(j=i;j<3;j++) Pinv[i][j] = P[i][j];
	// get LT inverse
	Util.right_inverse(Pinv);
	// Pinv =  LTinv_prior[i] now has  (L^T)^{-1} as per writeup
  }

  /** 
	  Assign 3x3 matrix P from elements in Cpi** arrays, for mixture/facies component l
   */
  private final void setPfromCprecision(double[][] P, int l)
  {
	P[0][0] = Cpi11e[l];
	P[0][1] = Cpi12e[l]; 
	P[0][2] = Cpi13e[l]; 
	P[1][1] = Cpi22e[l];
	P[1][2] = Cpi23e[l];
	P[2][2] = Cpi33e[l];
  }

  /** 
	  Add weighted 3x3 matrix P from elements in Cpi** arrays, for mixture/facies component l
	  Upper triangle only.
  */
  private final void accruePfromCprecision(double[][] P, double a,int l)
  {
	P[0][0] += a* Cpi11e[l];
	P[0][1] += a* Cpi12e[l]; 
	P[0][2] += a* Cpi13e[l]; 
	P[1][1] += a* Cpi22e[l];
	P[1][2] += a* Cpi23e[l];
	P[2][2] += a* Cpi33e[l];
  }

  private final void accrueVfromCprecision(double[] V, double[] r, double a, int l)
  {
	// form V += a * Cp^{-1}_l r
	V[0] += a* (Cpi11e[l]*r[0] + Cpi12e[l]*r[1] + Cpi13e[l]*r[2]);
	V[1] += a* (Cpi12e[l]*r[0] + Cpi22e[l]*r[1] + Cpi23e[l]*r[2]); 
	V[2] += a* (Cpi13e[l]*r[0] + Cpi23e[l]*r[1] + Cpi33e[l]*r[2]);
  }

  // In-place formation of L^T{-1}.L^{-1}.V, where L^{-1} is transpose
  // of kth elements of LTinv_prior. All 3x3 matrices.
  private final void formCpV(double[] V,int k)
  {
	int i,j;
	double s;
	double[][] P = LTinv_prior[k];
	// form  V <- L^{-1}.V = (LTinv_prior)^T.V = P^T.V,  P is upper triangular
	for(i=2;i>=0;i--)
	  {
		for (j=0,s=0.0; j<=i; j++) s+=P[j][i]*V[j];
		V[i]=s;
	  }
	
	// now form L^T^{-1}.V, again, in-place
	for(i=0;i<3;i++)
	  {
		for (j=i,s=0.0; j<3; j++) s+=P[i][j]*V[j];
		V[i]=s;
	  }
  }


  /** 
	  Solve linear algebra problem directly as check:
	  mhat = (X^T.X+Cp^{-1})^{-1} . (X^T.y + Cpi.mb)
	  where X = Wdebug.Jdebug.
	  y and Wdebug have already Cd^{-1/2} factors absorbed in them
   */
  private void debug_check(DenseDoubleMatrix1D y,DenseDoubleMatrix2D Cpi,DenseDoubleMatrix1D mb)
  {
	int i,j,Np=3*Nm;
	DenseDoubleMatrix2D ans,X;
	DenseDoubleMatrix1D rhs;

	Blas blas = SeqBlas.seqBlas;


	Util.debugPrintMatrixToFile("Cpinv.txt",Cpi);
	Util.debugPrintMatrixToFile("W.txt",Wdebug);
	Util.debugPrintMatrixToFile("J.txt",Jdebug);
	// X = W.J
	X = new  DenseDoubleMatrix2D(Nd,Np);
	blas.dgemm(false,false,1.0,Wdebug,Jdebug,0,X);

	Util.debugPrintMatrixToFile("X.txt",X);
	Util.debugPrintMatrixToFile("mbar.txt",mb);


	// rhs <-  Cp^{-1}.mbar
	rhs=new DenseDoubleMatrix1D(Np);
	blas.dgemv(false,1.0,Cpi,mb,0,rhs);
	// rhs <- X^T Cd^{-1}.y + Cp^{-1}.mbar
	blas.dgemv(true,1.0,X,y,1,rhs);   // rhs += X^T Cd^{-1}

	// Cpi <- X^T.X +Cp^{-1}
	blas.dgemm(true,false,1.0,X,X,1.0,Cpi);

	// solve (X^T.X+Cp^{-1}) . b = rhs
	DenseDoubleMatrix2D b = new DenseDoubleMatrix2D(Np,1);
	for(i=0;i<Np;i++) b.setQuick(i,0,rhs.getQuick(i));
	CholeskyDecomposition chol = new CholeskyDecomposition(Cpi);
	System.out.println("Np="+Np);

	ans = (DenseDoubleMatrix2D)chol.solve(b); 
	Util.debugPrintMatrixToFile("mhat-direct.txt",ans);
  }

  private void allocJacobian(int Nr,int Nc)
  {
	JpD = new double[Nr][Nc];
	JpSD = new double[Nr][Nc];
	JsD = new double[Nr][Nc];
	JsSD = new double[Nr][Nc];
	JrD = new double[Nr][Nc];
	JrSD = new double[Nr][Nc];
  }
 
  /*
	Research fragment: 
	Dynamic programming state estimate using jumps in impedance over
	nearby increments: these resist drift in mean impedance
	A quick'n'dirty method using uncoupled, interaced 1D MRFs
	going down the trace.
  */
  void estimateLabelsByDZp()
  {
	int i,j,k,l,lp,Nv,dk;
	double f,u;
	double var,varp,svar,mn;


	// dk estimated from wavelet
	ODO.dk = _IH.dt_peak_sep;	
	dk = _IH.dt_peak_sep;
	Nv = Nm/dk+1;
    double[] D = new double[Nf];
	double[] logW = new double[Nf];
	for (l=0;l<Nf;l++)
	  {
		f = trends[l].initialWeight;
		logW[l]=-2.0*log(f);
		D[l]=logW[l];
	  }

	double[][][] V = new double[Nv][Nf][Nf];

	int[] lopt=new int[Nv];
	/// loop over interlaced MRFs
	for(i=0;i<dk;i++)        
	  {
		// set up data D and coupling V entries for this 1D MRF problem
		// V[j][l][lp] is penalty for transition from state l to lp at site j
		for(j=0,k=i; k<Nm-dk; k+=dk, j++)
		  {
			DZPInfo _dzp = ODO.Zpi[k];
			DZPInfo _dzpp = ODO.Zpi[k+dk];
			for (l=0;l<Nf;l++)
			  {
				for (lp=0;lp<Nf;lp++)
				  {
					var = _dzp.varZp[l];
					varp = _dzp.varZp[lp];
					svar=(var+varp);
					f = log(svar);
					// distribution of impedance diff 	_dzpp.Zp-_dzp.Zp
					u = sqr((_dzpp.Zp-_dzp.Zp) -(_dzpp.Zpbar[lp] - _dzp.Zpbar[l]))/svar;
					V[j][l][lp] = f+u;
				  }
			  }
		  }
		Nv=j+1; // size of this interlaced MRF

		// Now use dynamic programming method of Felzenszwalb and Rabih
		double[][] B = new double[Nv][Nf];
		for(j=0;j<Nv;j++)
		  {
			if(j>0)
			  {
				for(l=0;l<Nf;l++) 
				  {
					mn=Double.MAX_VALUE;
					for(lp=0;lp<Nf;lp++) 
					  {
						mn = min(mn, B[j-1][lp] + V[j-1][lp][l]);
					  }
				    B[j][l] = D[l] + mn;
				  }
			  }
			else
			  {
				for(l=0;l<Nf;l++) B[0][l]=D[l];
			  }
		  }
		// Backtrack to resonstruct optimal state
		// System is of size Nv
		for(j=Nv-1;j>=0;j--)
		  {
			if(j < (Nv-1))
			  {
				mn=Double.MAX_VALUE;
				for(l=0;l<Nf;l++) 
				  {
					u = B[j][l] + V[j][l][lopt[j+1]];
					if (u < mn)
					  {
						mn=u;
						lopt[j]=l;
					  }
				  }
			  }
			else
			  {
				mn=Double.MAX_VALUE;
				for(l=0;l<Nf;l++) 
				  {
					if (B[j][l] < mn)
					  {
						mn=B[j][l];
						lopt[j]=l;
					  }
				  }
			  }
		  }
		// infill interlaced answers
		for(j=0,k=i; k<Nm-dk; k+=dk, j++) 
		  {
			ODO.label_suggest[k] = (byte)lopt[j];
		  }
	  }
  }

  /*
	Make 1D full MRF model for graph-cut minimisation
  */
  void estimateLabelsByFullDZp()
  {
	int i,j,k,l,lp,Nv,dk;
	float mn;
	double f,u;
	double var,varp,svar;
	float[] costs=null;

	// dk estimated from wavelet
	ODO.dk = _IH.dt_peak_sep;	
	dk = _IH.dt_peak_sep;
	Nv = Nm-dk;

	// set up data D and coupling V entries for this 1D MRF problem
    float[] D = new float[Nf];
	for (l=0,mn=0;l<Nf;l++)
	  {
		f = trends[l].initialWeight;
		D[l] = (float)(-2.0*log(f));
		mn = min(mn,D[l]);
	  }
	for (l=0;l<Nf;l++) D[l]-=mn;

	float[][][] V = new float[Nv][Nf][Nf];
	// V[j][l][lp] is penalty for transition from state l to lp at site j
	for(j=0,mn=0;j<Nv; j++)
	  {
		DZPInfo _dzp = ODO.Zpi[j];
		DZPInfo _dzpp = ODO.Zpi[j+dk];
		//System.out.printf("DZ %d %g%n",j,_dzpp.Zp-_dzp.Zp);
		double DZ =_dzpp.Zp-_dzp.Zp;
		for (l=0;l<Nf;l++)
		  {
			for (lp=0;lp<Nf;lp++)
			  {
				var = _dzp.varZp[l];
				varp = _dzp.varZp[lp];
				svar=(var+varp);
				f = log(svar);
				// distribution of impedance diff 	_dzpp.Zp-_dzp.Zp
				u = sqr((DZ) -(_dzpp.Zpbar[lp] - _dzp.Zpbar[l]))/svar;
				u += f;
				V[j][l][lp] = (float)u;
				mn = min(mn,V[j][l][lp]);
			  }
		  }
	  }

	// Make a forward connected graph out of this & solve...
	// Allocate lookups  and connectivities for MRF
	int Np=Nm;
	int[] xnbrs = new int[Np];
	int[] ynbrs = new int[Np];
	int[] znbrs = new int[2*Np];     // doubly-coupled z-direction MRF
	// fill all x,y,z slots with -1's for default, to be overwritten below
	Arrays.fill(xnbrs,-1);
	Arrays.fill(ynbrs,-1);
	Arrays.fill(znbrs,-1);

	for(k=0;k<Nm-1;k++) znbrs[2*k]=k+1;    // next nbr. Costed with beta_z
	for(k=0;k<Nv;k++) znbrs[2*k+1]=k+dk;   // DZp nbr. Costed with V_costs. Some dangling -1s at end

	// self-costs: unrolled
	costs = new float[Nm*Nf];
	for (k=0,j=0;k<Nm;k++) 
	  {
		for(l=0;l<Nf;l++,j++) costs[j]=D[l];
	  }

	// offset z-nbr costs. Unroll tensor above to 1D
	float[] V_costs = new float[Nm * Nf * Nf];
	for(k=0,j=0;k<Nv;k++)
	  {
		for (l=0;l<Nf;l++)
		  {
			for (lp=0;lp<Nf;lp++,j++)
			  {
				V_costs[j] = V[k][l][lp] -mn;				
			  }
		  }
	  }
	byte[] zlabels = new byte[Np];
	int[] iVO = new int[Nf];    // forbidden transitions (use 0s: all allowed)
	char code;
	float[] d_sm_ans=new float[2];

	if (verbosity>0) System.out.printf("1D DZp MRF optimisation matching delta_Zp at spacings dk=%d:%n",dk);
	int MAX_ALPHA_CYCLES=5;
	code = MRFOptimiser.solveOptimisationProblem(1,MAX_ALPHA_CYCLES,Np,Nf,xnbrs,ynbrs,znbrs,0f,0f,0f,
												 costs,V_costs,iVO,zlabels,d_sm_ans);




	// infill suggested answers
	for(j=0; j<Np; j++) 
	  {
		ODO.label_suggest[j] = (byte)zlabels[j];
	  } 
  }




  /**
	Print the model at a current trace in 3 cols (vp,vs,rho) to the file filename
  */
  void debugDumpAsciiModel(String filename,int i_outer,double[][] nlp,boolean toFatti)
  {
	int i,ii,iii,k,l,l_opt=-1,p,n;
	int iSym;
	double vp,vs,r,min=0,s=0;
	double[] _gam=null;
	try
	  {
		iSym = i_outer+EM_pass;
		File f=new File(filename);
		System.out.println("Printing to : "+filename);
		PrintWriter out = new PrintWriter(new FileWriter(f));
		out.printf("#m=-%d,S=%d%n",4,6+iSym);
		//out.printf("#m=%d,S=0%n",1+iSym);
		for (i=0,ii=Nm,iii=2*Nm,p=0;i<Nm;i++,ii++,iii++) 
		  {
			// get expected label
			if (nlp!=null)
			  {
				_gam=nlp[i];
				for (l=l_opt=0,min=_gam[0]; l<Nf; l++,p++) 
				  {
					if (_gam[l]<min) {l_opt=l; min=_gam[l];}
				  }
			  }
			if (style==FATTI)
			  {
				vp= exp(m[i]-m[iii]);
				vs  =exp(m[ii]-m[iii]);
				r = exp(m[iii]);
				if (toFatti) out.printf("%12.6g %12.6g %12.6g %3d ",m[i],m[ii],m[iii],l_opt);
				else out.printf("%12.6g %12.6g %12.6g %3d ",vp,vs,r,l_opt);
			  }
			else 
			  {
				if (toFatti) out.printf("%12.6g %12.6g %12.6g %3d ",log(m[i]*m[iii]),log(m[ii]*m[iii]),log(m[iii]),l_opt);
				else out.printf("%12.6g %12.6g %12.6g %3d ",m[i],m[ii],m[iii],l_opt);
			  }
			out.printf("%n");
		  }
		out.close();
	  }
	catch (IOException e) 
	  {
		System.out.println("Couldn't open "+ filename);
	  }
  }

  /**
	Print the facies clusters model at a current trace in 3 cols (vp,vs,rho) to the file filename
  */
  void debugDumpAsciiFaciesSamples(String filename,int k_start,int Nsamp,
								   boolean transformToFattiVars)
  {
	int i,j,k,l;
	double vpbar,vsbar,rhobar,vp,vs,rho,u;
	double[] min=new double[3];
	double[] max=new double[3];
	Arrays.fill(min,Double.MAX_VALUE);
	Arrays.fill(max,-Double.MAX_VALUE);
	try
	  {
		File f=new File(filename);
		System.out.println("Printing to : "+filename);
		PrintWriter out = new PrintWriter(new FileWriter(f));
		// Append cluster centers
		Random RG = new Random();
		for (l=0; l<Nf; l++)
		  {
			FaciesTrend FT = trends[l];         
			out.printf("#m=-%d,S=17%n",l+1);
			for(k=0; k<Nm; k++) // run down trace
			  {		
				// entries in mbar
				int k_trend = k+k_start;            // expect, say, k + tII.k_start
				vpbar = FT.Ap + FT.Bp*k_trend;      // mean p-wave speed, this facies, this time-sample
				vsbar = FT.As + FT.Bs*vpbar;        // mean vs
				rhobar = FT.Arho + FT.Brho*vpbar;   // mean rho				
				if (!transformToFattiVars) 
				  out.printf("%12.6g %12.6g %12.6g%n",vpbar,vsbar,rhobar);
				else 
				  out.printf("%12.6g %12.6g %12.6g%n",log(vpbar*rhobar),log(vsbar*rhobar),log(rhobar));
				out.printf("#m=-%d,S=%d%n",l+1,1);
				// print Nsamp samples per pixel in trace
				for(j=0;j<Nsamp;j++)
				  {
					vp = vpbar + FT.sigp * RG.nextGaussian();
					vs = FT.As + FT.Bs*vp + FT.sigs * RG.nextGaussian();
					rho = FT.Arho + FT.Brho*vp + FT.sigrho * RG.nextGaussian();

					if (transformToFattiVars)
					  out.printf("%12.6g %12.6g %12.6g%n",log(vp*rho),log(vs*rho),log(rho));
					else
					  out.printf("%12.6g %12.6g %12.6g%n",vp,vs,rho);
				  
					min[0]=min(min[0],vp);
					min[1]=min(min[1],vs);
					min[2]=min(min[2],rho);
					max[0]=max(max[0],vp);
					max[1]=max(max[1],vs);
					max[2]=max(max[2],rho);
				  }
			  }
		  }
		out.close();
		if (true)
		  {
			// chunk to draw contours
			String fiso = filename+".Zcontours.txt";
			f=new File(fiso);
			System.out.println("Printing to : "+fiso);
			out = new PrintWriter(new FileWriter(f));
			// Append some smooth lines for constant Z surfaces
			int Ncont=20, NptsPerCont =50;
			double Zmin =min[0]*min[2];
			double Zmax =max[0]*max[2];
			double Z,dz=(Zmax-Zmin)/Ncont, dv=(max[0]-min[0])/NptsPerCont;
			double Zs, sR=(max[1]+min[1])/(max[0]+min[0]); // <Vs>/<Vp>
			double[][] d = new double[NptsPerCont+1][3];
			for (Z=Zmin;Z<=Zmax;Z+=dz)
			  {
				for(vp=min[0],j=0; vp<=max[0]; vp+=dv)
				  {
					rho = Z/vp;
					Zs = Z*sR;
					vs= Zs/rho;
					if (rho>=min[2] && rho<=max[2]) 
					  {
						if (!transformToFattiVars) 
						  {
							d[j][0] = vp; d[j][1] = vs; d[j][2] = rho;  
						  }
						else
						  {
							d[j][0] = log(Z); d[j][1] = log(Zs); d[j][2] = log(rho); 
						  }
						j++;
					  }
				  }
				if (j>1)
				  {
					out.printf("#m=4,S=0%n");
					for(i=0;i<j;i++) out.printf("%12.6g %12.6g %12.6g%n",d[i][0],d[i][1],d[i][2]); 
				  }
			  }
			out.close();
		  }
	  }
	catch (IOException e) 
	  {
		System.out.println("Couldn't open "+ filename);
	  }
  }

  // Convenience class
  public static class WaveletOp
  {
	double[] f; // array of filter coefficients for wavelet
	int n_precursor;
  }

  // Convenience classes
  public static class OneDZPoptimiser
  {
	int dk;
	DZPInfo[] Zpi=null;
	byte[] label_suggest;

	public OneDZPoptimiser(int Nm,int Nf)
	{
	  Zpi = new DZPInfo[Nm];
	  for (int k=0;k<Nm;k++) Zpi[k] = new DZPInfo(Nf);
	  label_suggest = new byte[Nm];
	}
  }
  
  public static class DZPInfo
  {
	double[] Zpbar;
	double[] varZp;
	double Zp;
	public DZPInfo(int Nl)
	{
	  Zpbar = new double[Nl];
	  varZp = new double[Nl];
	}
  }
}