/**********************************************************************
Copyright (C) 2010, CSIRO,  all rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are
met:

  * Redistributions of source code must retain the above copyright notice,
    this list of conditions and the following disclaimer.
  * Redistributions in binary form must reproduce the above copyright notice,
    this list of conditions and the following disclaimer in the
    documentation and/or other materials provided with the distribution.
  * Neither the name of CSIRO nor the names of its
    contributors may be used to endorse or promote products derived
    from this software without specific prior written permission.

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

*************************************************************************/

package au.csiro.JamesGunning.CSEM.TwoDinversion;
import java.io.*;
import java.nio.*;
import java.util.*;
import java.awt.*;
import java.awt.geom.*;
import java.awt.event.*;
import java.awt.geom.Point2D;
import static java.lang.Math.*;

import cern.colt.map.*;
import cern.colt.matrix.*;
import cern.colt.matrix.impl.*;  
import cern.colt.matrix.linalg.*;
import cern.colt.list.*; 
import cern.jet.math.*;

// kdtree
import edu.wlu.cs.levy.CG.KDTree;

// Classes to get eps output...
import org.freehep.graphics2d.VectorGraphics;
import org.freehep.graphicsio.ps.PSGraphics2D;  
 
import au.csiro.JamesGunning.lib.OptionsParser;
import au.csiro.JamesGunning.lib.*; 
import au.csiro.JamesGunning.lib.Numerical.DenseFloatMatrix2D;
import au.csiro.JamesGunning.lib.Numerical.*;
import au.csiro.JamesGunning.lib.cgeom.*;
import au.csiro.JamesGunning.lib.util.*;
import au.csiro.JamesGunning.lib.util.Util.*;
import au.csiro.JamesGunning.lib.Numerical.*;
import au.csiro.JamesGunning.lib.util.ArrayUtils.*;
import au.csiro.JamesGunning.lib.graphutil.*;

import au.csiro.JamesGunning.CSEM.OneDinversion.*;


import static au.csiro.JamesGunning.lib.util.MathUtil.*;

/**
   @author James.Gunning@csiro.au
   @version 1.0, 30/4/2010
*/

public class TwoDApproximateInverter extends ZoomableCanvas implements KeyListener
{
  ErrorHandler EH;
  boolean useAnisoKernel=false;
  float userAnisotropyRatio=1.0f;
  boolean plotUsedFields=false;
  boolean NewmanCooling=false;
  boolean showModel = false;
  double colMax=Double.MAX_VALUE;
  double colMin=Double.MAX_VALUE;

  int verbosity=3;
  float yT=0f;

  // DEFAULT TRANSVERSE CORRELATION LENGTHS
  double lambda_z=300;
  double lambda_y=5000;
  
  // DEFAULT model padding
  float modelMarginFrac = 0.1f;      // 10% padding of model either side of extreme-most T,R

  boolean useDummyModel = true;

  boolean processParallel = false;
  String machines=null;
  int[] machines_Nproc=null;

  int Nprocesses=0,NprocessesTot;
  SocketUtils[] SU=null;
  float[][] pm_gather;

  int nd;
  float[] d;
  float[] dm;


  double sea_depth,rho_sea=0.3;
  double base_depth;
  double[] depths;

  int nlayer,np;
  float[] pm;
  int[] iff_eff;
  float[] rho,thickf;
  DenseFloatMatrix2D dp;
  double sea_thick;

  float[] aniso_chisq,sigh;
  CSEMkernel AFM;
  boolean MT=true;

  cern.colt.matrix.impl.DenseDoubleMatrix2D Cpinv;

  String MARE2D_filename=null;
  String Gen2D_filename=null;
  String MAREModelFile=null;
  boolean runInGenMode=false;
  String triangle_filename=null;
  String grid_facies_filename=null;

  NewtonRaphsonRootFinder finder=null;

  // for MAREModelFile cases...
  boolean useFEmodel=false;
  Model M=null;
  float Ymin,Ymax;
  TriangleUtil TU=null;
  ArrayList<FELookup>[][] FElookups=null;



  GenFields Genfields=null;

  MARE2DFields MAREfields=null;
  boolean[][][] usableMAREfields=null;
  int[] lookupIndexMARE = null;
  int NusableMAREfields;
  SortableEMdata[] data_list;
  double[] lookupMARE_transY, lookupMARE_recY;

  static double MU0=4*PI*1e-7;
  public static double GMW_TAU_F= 5e-5;
  static double GMW_TAU_F_PWR_ONETHIRD = pow(GMW_TAU_F,0.333333333);


  // external facies model
  GridInfo GI=null;

  // for graphics
  static int DEFAULT_CANVAS_HEIGHT=700;
  public static int DEFAULT_N_Z_TICKS = 10;
  public static int DEFAULT_N_Y_TICKS = 10;
  TickMarks ticks,ticksCB;
  java.text.DecimalFormat dFormat,cbFormat;

  /* test disk model params */
  float yE=0f;

  // Barrier idea for lower bound
  boolean useLogBarrier=true;
  double alpha_Barrier=0.05;
  double mMin_Barrier=-0.2;

  public TwoDApproximateInverter()
  {
	// handle errors: can change how these are handled if desired
	EH = new ErrorHandler(); 
  }  

  public static void main(String argv[]) 
  {
	TwoDApproximateInverter TI = new TwoDApproximateInverter();
	ErrorHandler _EH = TI.EH;

	// Parse basic requirements and extra options
	OptionsParser options = new OptionsParser("Two2DApproximateInverter",TI.EH);
	options.addLicense(DeliveryLicense.license_text);
	// options.addVersion(VersionNumber.versionNumber);
	options.addSpielText("Two2DApproximateInverter blah...");

	options.addOption(null,"-e",1,"float","edge(m)","test-case edge of disk");
	options.addOption(null,"-f",1,"String","filename","model using supplied MARE2D *.csem data file");
	options.addOption(null,"-fg",1,"String","filename","model/invert using supplied \"General CSEM\" data file");
	options.addOption(null,"-M",1,"String",".mmt filename","create modelling elements from MARE2DModelMaker model file");
	options.addOption(null,"--rhosea",1,"float","resistivity","must supply sea resistivity for MARE2D *.csem case");
	options.addOption(null,"-SP",1,"String","filename","set prior covariance from supplied grid_facies_info file");
	options.addOption(null,"-t",1,"String","filename","compute model gleaned from supplied triangle file group with this name (.ele & .node files)");
	options.addOption(null,"-p",0,null,null,"Plot used fields from -f MARE2D file");
	options.addOption(null,"-r",0,null,null,"Newman-like cooling (but of correlation lengths in prior)");
	options.addOption(null,"-l",1,"String","lambda_z,lambda_y",
					  "set correlation lengths (default "+TI.lambda_z+","+TI.lambda_y+")");
	options.addOption(null,"-a",1,"float","ratio","set (fixed) anisotropy ratio R_v/R_h");


	options.addOption(null,"-T",1,"float","location(m)","test-case transmitter y coord (absolute y coord: default 0)");

	options.addOption(null,"-G",0,null,null,"show inversion evolution graphically");
	options.addOption(null,"--col",2,"float","min max","set min,max range of colors (log10(rho)) in graphics");
	options.addOption(null,"-P",1,"int","Nprocessors","Try parallel implementation. N=0 gets processors from system");
	options.addOption(null,"--PM",1,"String","machine1,machine2..","Try to also use named machines via ssh as parallel workers");
	options.addOption("--gdb-debug",null,0,null,null,"Wait for user prompt to continue (useful only for debugging)",0);

	// parse options
	options.parseOptions(argv,true);
	
	if (options.isOptionSet("--gdb-debug"))
	  {
		Util.writeGDBJavaScript();
		Util.getStdinUserPrompt();  // delay till user acknowledges (for debugging)
	  }

	if (options.isOptionSet("-e"))
	  {
		TI.yE = options.getOptionFloat("-e",0);
	  }
	if (options.isOptionSet("-T"))
	  {
		TI.yT = options.getOptionFloat("-T",0);
	  }

	
	if (options.isOptionSet("-f"))
	  {
		TI.MARE2D_filename= options.getOptionString("-f",0);
	  	if (!options.isOptionSet("--rhosea"))
		  TI.EH.die_err("Must supply --rhosea with -f option");
	  }
	else if (options.isOptionSet("-fg"))
	  {
		TI.Gen2D_filename= options.getOptionString("-fg",0);
	  }
	if (options.isOptionSet("-M"))
	  {
		TI.MAREModelFile = options.getOptionString("-M",0);
	  }
	if (options.isOptionSet("--rhosea"))
	  {
		TI.rho_sea = options.getOptionFloat("--rhosea",0);
	  }

	if (options.isOptionSet("-SP"))
	  {
		TI.grid_facies_filename= options.getOptionString("-SP",0);
	  }
	if (options.isOptionSet("-t"))
	  {
		TI.triangle_filename= options.getOptionString("-t",0);
	  }
	if (options.isOptionSet("-p"))
	  {
		TI.plotUsedFields = true; 
	  }
	if (options.isOptionSet("-r"))
	  {
		TI.NewmanCooling = true; 
	  }
	if (options.isOptionSet("-l"))
	  {
		String s  = options.getOptionString("-l",0);
		String[] lzy = s.split(",");
		if (lzy.length != 2) _EH.die_err("Argument "+s+" is not of form lambda_z,lambda_y");
		try
		  {
			TI.lambda_z = Double.parseDouble(lzy[0]); 
			TI.lambda_y = Double.parseDouble(lzy[1]); 
		  }
		catch (NumberFormatException e)
		  {
			_EH.die_err("Argument "+s+" should be numbers like lambda_z,lambda_y");
		  }
	  }
	if (options.isOptionSet("-a"))
	  {
		TI.useAnisoKernel = true;
		TI.userAnisotropyRatio = options.getOptionFloat("-a",0);
	  }

	if (options.isOptionSet("-G")) 	TI.showModel =true;
	if (options.isOptionSet("--col"))
	  {
		TI.colMin = options.getOptionFloat("--col",0);
		TI.colMax = options.getOptionFloat("--col",1);
	  }
	if (options.isOptionSet("-P")) 	
	  {
		TI.processParallel =true;
		TI.Nprocesses = options.getOptionInt("-P",0);
	  }
	if (options.isOptionSet("--PM")) 	
	  {
		TI.machines = options.getOptionString("--PM",0);
	  }
	// averaging model
	TI.runRasterModel();
 
	//TI.runRT();  // raytrace version
  }
    

  /* -------------- Raster model entities ------------------ */
  // Num transmitters, receivers, freqs
  int nT,nR;
  int nFreqs;
  float[] yTrans,yRec,freqs;
  boolean doPhase=false;

  boolean logarithmicAverage = false; // faster if true

  boolean uselog10EyDataType = false;

  // inversion grid
  int Ny,Nz;
  double max_depth,zMin,zMax,dYgrid,dZgrid;
  double[] yG,zG;
  double[] zSea;

  // internal usefuls for Scripps model
  int[] iff;
  DenseFloatMatrix2D J_trans_work;  // at CMP points, single offset: contiguous memory  version of float[][] J_trans_work, Jacobian
  int[] type_labels = new int[2];
  int typeMax=1;

  // Unrolled model:
  int Np;  // number of params (gridblocks)
  int Nd;  // num data
  // log10rho model. NzxNy gridded case, else unrolled 1xNp
  double[][] lr=null;
  // overall model vector, multi-indexed
  double[][][] Y;
  // model vector, unrolled
  double[] Yv;
  // data vector, unrolled
  double[] Yv_data;
  // error vector, unrolled
  double[] sigYv;

  // and Jacobian, multi-indexed
  // double[][][][][][] Jac;  could do this....

  // unrolled
  au.csiro.JamesGunning.lib.Numerical.DenseDoubleMatrix2D WJ_trans;
  cern.colt.matrix.DoubleMatrix2D Cp;  // prior covariance


  // wlateral lookup weights
  PQLookups[][] pqLookups2D;  // regular version
  PQLookups[] pqLookups;      // irregular version

  void runRasterModel()
  {
	int i,j,k,jL=0,jR=0,p,q,i_d,Nw,type;
	float y,z,yL,yR;
	double width,s;
	PQLookups _pq;

	if (MAREModelFile != null) useFEmodel = true;

	// set up mock acquisition
	float Ymax=15000,Ymin=-15000,dY=1000;     // receivers
	float YTmax=15000,YTmin=-15000,dYT=5000;  // transmitters

	nR = (int)round((Ymax-Ymin)/dY);
	yRec = new float[nR];	
	for(y = Ymin,j=0; j<nR; j++,y+=dY) yRec[j] = y;

	nT = (int)round((YTmax-YTmin)/dYT);
	yTrans = new float[nT];
	for(y = YTmin,j=0; j<nT; j++,y+=dYT) yTrans[j] = y;

	// mock grid. Must be a bounding box for all Tx Rx
	// spacing
	dYgrid=1500.0; // 1500
	dZgrid=100.0; // 100

	// operate over [Ymin...Ymax]   x [0 max_depth]
	max_depth=3000.0;

	sea_thick = 1000f;

	useDummyModel = (MARE2D_filename == null) && (Gen2D_filename==null);

	if (grid_facies_filename!=null && !useFEmodel)
	  {
		GI = new GridInfo();
		if (!GI.getGridInfo(grid_facies_filename))
		  {
			EH.die_err("Couldn't parse "+grid_facies_filename);
		  }
	  }
	else if (!useDummyModel) // (Gen2D_filename!=null || MARE2D_filename!=null)
	  {
		// construct grid roughly from span of data
		runInGenMode = true;
		if (Gen2D_filename!=null)
		  {
			readGenCSEMfile(Gen2D_filename);
		  }
		else
		  {
			readMAREfile(MARE2D_filename);
			makeGenDataFromMAREFields();	
		  }
		Genfields.setGenBathymetry();
		// set up gridding
		dYgrid = Genfields.maxS - Genfields.minS;
		Ymin = (float)(Genfields.minS-modelMarginFrac*dYgrid);  // left edge 10% to left of leftmost T,R
		Ymax = (float)(Genfields.maxS+modelMarginFrac*dYgrid);  // right edge 10% to left of rightmost T,R
		dYgrid=(Ymax-Ymin)/40;  // 40 grid blocks
	  }

	
	if (GI!=null && !useFEmodel)
	  {
		// make z-refined grid around "interesting pixels"
		GI.computeInterestRange(1);
		GI.zMinP -= sea_thick; // GI depths are subsea
		GI.zMaxP -= sea_thick; // GI depths are subsea
		j  = (int)round(GI.zMinP/dZgrid);
		Nz = j + (GI.kMaxP-GI.kMinP)+1;
		Nz += (int)round((max_depth-GI.zMaxP)/dZgrid);
		// and z (last is base depth)
		zG = new double[Nz+1];
		dZgrid = (GI.zMinP/j);
		for(i=0,z=0; i<=j; i++,z+=dZgrid) zG[i]=z;
		for(j=GI.kMinP; j<=GI.kMaxP; j++,i++) zG[i]=GI.z[j+1]-sea_thick;
		z = (float)zG[i-1];
		j = (int)round((max_depth-GI.zMaxP)/dZgrid);
		dZgrid = (max_depth - GI.zMaxP)/j;
		z+=dZgrid;
		for(; i<=Nz; i++,z+=dZgrid) zG[i]=z;
		for(i=0;i<Nz+1;i++) EH.printf("z-grid %d %g\n",i,zG[i]);
	  }
	else
	  {
		Nz = (int)round(max_depth/dZgrid);
		// and z (last is base depth)
		zG = new double[Nz+1];
		for(i=0,z=0;i<=Nz;i++,z+=dZgrid) zG[i]=z;
		dZgrid = max_depth/Nz;
	  }

	// Import gridding/triangulation from Modelling code ?
	if (useFEmodel)
	  {
		M = new Model();
		M.readMAREModel(new File(MAREModelFile));			
		setModellingGeom();
	  }
  
	Ny = (int)round((Ymax-Ymin)/dYgrid);


	if (GI==null)
	  {
		dYgrid = (Ymax-Ymin)/Ny;
		// coords of grid blocks in y
		yG = new double[Ny+1];
		for(i=0,y=Ymin;i<=Ny;i++,y+=dYgrid) yG[i]=y;
	  }
	else
	  {
		/* central refinement...*/
		y=Ymin;
		cern.colt.list.DoubleArrayList yLL = new DoubleArrayList();
		for(y=Ymin; y<-500; y+=dYgrid) yLL.add(y);
		for(; y<3600; y+=200) yLL.add(y);
		for(; y<=Ymax; y+=dYgrid) yLL.add(y);
		yLL.trimToSize();
		yG=yLL.elements();
		Ny=yG.length-1;
		Ymax = (float)yG[Ny];
	  }

	zSea= new double[Ny+1];
	Arrays.fill(zSea,sea_thick);    // simple default
	if (!useDummyModel && !useFEmodel) 
	  {
		// override zSea offset using Genfields
		for(i=0;i<=Ny;i++)
		  {
			zSea[i] = Genfields.getZsea(yG[i]); 
		  }
	  }

	// Box to define model
	if (useDummyModel) 
	  {
		zMin=Double.MAX_VALUE;
		zMax=-Double.MAX_VALUE;
		for(i=0;i<=Ny;i++)
		  {
			zMin = min(zMin,zG[0]+zSea[i]);
			zMax = max(zMax,zG[Nz]+zSea[i]);
		  }
	  }

	// Show facies map over model
	if (GI!=null) GI.getModelPlot(yG[0],yG[Ny],zMin,zMax);

	nlayer = Nz;
	np = nlayer;
	pm = new float[np];
	if (!useAnisoKernel)
	  {
		iff = new int[np];
	  }
	thickf = new float[nlayer+1];
	rho = new float[nlayer+1];
	// for anisotropy
	aniso_chisq = new float[nlayer+1];
	sigh = new float[nlayer+1];
	
	if (useAnisoKernel) AFM = new CSEMkernel();
	 
	thickf[0]=(float)sea_thick; // sea

	rho[0]=0.3f;     // default sea resistivity
	sigh[0]=1.0f/rho[0];
	for(k=0;k<Nz;k++) thickf[k+1] = (float)(zG[k+1]-zG[k]);
	
	if(!useFEmodel) for (i=0;i<np;i++) iff[i]=i+1;

	aniso_chisq[0]=1.0f; // sea
	for (i=1;i<=nlayer;i++) aniso_chisq[i]=userAnisotropyRatio; // Christensen anisotropy

	// start parallel machinery...
	initParallel();




	if (useDummyModel && !useFEmodel)
	  {
		// concoct a gridded dummy model
		nFreqs=3;
		freqs = new float[nFreqs];
		for (i=0;i<nFreqs;i++)
		  {
			freqs[i] = 0.25f+i*0.25f; // .25,.5,.75
		  }
		allocateModelBits();   // Possible once we know nFreq

		precomputeWeights();  // needs grid + data geometry

		make_dummy_model();
	
		// typical forward model, also derivative:
		EH.printf("N runs of formod: %d%n",nT*nR);
		long t = System.nanoTime();
		// Compute forward model of model in lr[][]:
		forwardModelWithJacobian(lr,Yv,true,false);
		// Forward model now in Y
		// Jacobian now in Jac
		EH.printf("Time per pq = %g ms%n",1e-6*(System.nanoTime()-t)/(nT*nR)); 
		
		// inject data
		makeFakeData();
		// start with neutral guess
		setModel(0.0);
	  }
	else
	  {
		// get a MARE2D data set or a "General CSEM" data set
		if (runInGenMode)
		  {
			// *dummy* freq array for allocating...
			nFreqs = 1; // just for now
			freqs = new float[]{1.0f};
			allocateModelBits();   // Possible once we know nFreq
			makeDataFromGenFields();
			if (MARE2D_filename!=null) 
			  {
				if(rho_sea<0) EH.die_err("Must supply rhosea for inversion from a MARE2D *.csem file!");
				// set also acquisition from MARE
				setAcquisitionFromMARE();
			  }
			else
			  {
				if (Genfields.rho_sea>0) 
				  {
					rho_sea = (double)Genfields.rho_sea;
				  }
			  }
			rho[0] = (float)rho_sea;
			sigh[0]=1.0f/rho[0];
			EH.printf("Set rho_sea=%8g%n",rho_sea);
		  }

		// make_dummy_model();   // stuffs in slab as initial guess
		if (!useFEmodel)
		  {
			precomputeWeights();  // needs grid + data geometry
		  }
		// else weights already done for FE model
	  }

	if (triangle_filename!=null)
	  {
		//readTriangleModelAndCompute();
		readTriangleModelAndComputeGen();	
	  }

	invert();

	
	if (!useAnisoKernel && !useFEmodel)
	  {
		writeMARE2DPolyfile();
		writeFDM3Dfiles();
	  }
	else 
	  {
		EH.println("Skipping MARE and FDM3D files (no anisotropy..)");
	  }
	
	// example I/0 of current state
	if (!runInGenMode)
	  {
		for(p=0;p<nT;p++)
		  {
			writeRasterResponse(p);
		  }
	  }
	// and final model
	dumpMAPmodel();	  
	// cleanUp parallel processes
	cleanUpForwardModelServers();

  }

  void invert()
  {
	int i,j,k,its,MAXITS=1000;
	double lam_scale,u,chisq,chisq0=0,chisqD=0,frac;
	cern.colt.matrix.linalg.Algebra alg;
	au.csiro.JamesGunning.lib.Numerical.DenseDoubleMatrix2D H,Hcpy;
	au.csiro.JamesGunning.lib.Numerical.DenseDoubleMatrix1D  m,negGradf,m_tmp,m_prior,delta_m,res,res0;
	boolean newPoint;
	// Marquardt
	boolean useLMstrategy;
	boolean useCpRegularizer;
	boolean pointLegal;
	double lambda_LM=1.00,nu=2.0;
	double lambda_max=1e20f;
	double tmp,eps_grad,delta_f, delta_fP,qd,ratio=1;
	boolean terminateLM, GMWtest = false,GMW_df_test;
	double norm, maxStep=1.0, EPS=1e-6;


	// working model vector
	m = new au.csiro.JamesGunning.lib.Numerical.DenseDoubleMatrix1D(Np);
	negGradf = new au.csiro.JamesGunning.lib.Numerical.DenseDoubleMatrix1D(Np);
	m_tmp = new au.csiro.JamesGunning.lib.Numerical.DenseDoubleMatrix1D(Np);
	delta_m = new au.csiro.JamesGunning.lib.Numerical.DenseDoubleMatrix1D(Np);
	// copy of forward model
	double[] Yv_tmp = new double[Nd];
	// prior
	m_prior = new au.csiro.JamesGunning.lib.Numerical.DenseDoubleMatrix1D(Np);

	m_prior.assign(0);

	// residuals
	res = new au.csiro.JamesGunning.lib.Numerical.DenseDoubleMatrix1D(Nd);
	res0 = new au.csiro.JamesGunning.lib.Numerical.DenseDoubleMatrix1D(Nd);

	// Prior inverse
	alg = new cern.colt.matrix.linalg.Algebra();
	// Hessian wkspace
	H = new au.csiro.JamesGunning.lib.Numerical.DenseDoubleMatrix2D(Np,Np);
	Hcpy = new au.csiro.JamesGunning.lib.Numerical.DenseDoubleMatrix2D(Np,Np);

	// set initial guess
	m.assign(0.0);	
	// readModel(m);  /// import starting model from lr[][]

	if (false) 
	  {
		// canonical dbug test - (actual true model) comment out !
		for (i=0,k=0;k<Nz;k++)
		{
		  for(j=0;j<Ny;j++,i++) 
			{
			  // lr[k][j] = _m.g(i);
			  if(zG[k]<1000) m.setQuick(i,0);
			  else if (zG[k]>1050) m.setQuick(i,0);
			  else m.setQuick(i,2.0);
			}
		}
	}
	setModel(m);
	if (showModel) 
	  {
		initialiseGraphics();
		addKeyListener(this);
		display("TwoDApproximateInverter");
	  }

	EH.println("Starting inversion...");

	useLMstrategy = true;
	useCpRegularizer = false;

	// Newman cooling schedule
	double NewA= 0.7; // A
	double NewB = 1000; //B
	double One_minus_eps=0.99;
	// B.A^n=1  => log(B)+n log(A)=0, n= rint(-log(B)/log(A))		
	lam_scale = NewmanCooling ? Math.pow(NewA,-Math.rint(-Math.log(NewB)/Math.log(NewA))) : 1.0;


	for (;lam_scale>One_minus_eps; lam_scale*=0.7)
	  {
		pointLegal=true;
		newPoint = true;
		if (lam_scale>One_minus_eps) 
		  {
			formPriorCovariance(lam_scale);
			EH.printf("Getting Cpinv...%d x %d%n",Np,Np);
			Cpinv = (cern.colt.matrix.impl.DenseDoubleMatrix2D)alg.inverse(Cp);
		  	lambda_LM = 1.0;
			nu = 2.0;
		  }
		for (its=0;its<MAXITS;its++)
		  {
			if (newPoint) 
			  {
				forwardModelWithJacobian(lr,Yv,true,true); // Prescale Jacobian. Sets WJ_trans, Yv[]
				// form residuals res = C_d^{-1/2}.(Y-F(m))
				chisqD = chisq(res,Yv);	
				chisq0 = chisqD + chisqPrior(m,m_prior);
				res0.assign(res);
			  }
			else
			  {
				// reinstate residuals. Jacobian WJ_trans should be intact
				chisqD = chisq(res,Yv);               //  sets res()
				chisq0 = chisqD + chisqPrior(m,m_prior);
			  }
			if (useLogBarrier) chisq0 += chisqBarrier(m);
			EH.printf("Chisq_data/N = %10.6g   Total chisq= %10.6g%n",chisqD/Nd,chisq0);

			// Linear algebraic matrix-vector multiplication; z = alpha * A * y + beta*z:
			// tmp = Cpinv.res = Cp^-1 
			m_tmp.assign(m_prior);
			m_tmp.assign(m, Functions.minus); 		// m_tmp = m_prior-m
			Cpinv.zMult(m_tmp,negGradf,1,0,false);  // negGradf <- Cp^{-1}.(m_prior-m)

			// negGradf = (WJ)^T.(Y-F(m)) + Cp^{-1}.(m_prior-m)  = -grad(chsq)
			WJ_trans.zMult(res,negGradf,1,1,false);

			// Form Hessian H = (WJ)^T.WJ
			WJ_trans.zMult(WJ_trans,H,1,0,false,true);
			// Add prior H = (WJ)^T.WJ + Cp^{-1}
			H.assign(Cpinv, Functions.plus);
			if (useLogBarrier)
			  {
				// negative gradient
				for(i=0;i<Np;i++) negGradf.s(i,negGradf.g(i) + alpha_Barrier/(m.g(i)-mMin_Barrier));
				// Hessian
				for(i=0;i<Np;i++) H.s(i,i, H.g(i,i) + alpha_Barrier/sqr(m.g(i)-mMin_Barrier));				
			  }
			if (useLMstrategy)
			  {
				if (its==0) lambda_LM = 0.01 * estimateMaxEigenvalue(H);
				if (!useCpRegularizer) 
				  {
					for(i=0;i<Np;i++) H.setQuick(i,i,H.getQuick(i,i) + lambda_LM);
				  }
				else 
				  {
					H.assign(Cpinv, PlusMult.plusMult(lambda_LM)); /// H <- H + lambda x Cpinv
				  }
				Hcpy.assign(H); // Cholesky below kills H. Take a copy
			  }
			// EH.println("new = "+newPoint+" H: \n"+H.viewPart(0,0,4,4)+"\nGrad=:"+negGradf.viewPart(0,6));
			// Solve for step
			ModifiedCholeskyLeftDecomposition chol = new ModifiedCholeskyLeftDecomposition(H);
			chol.solve(delta_m,negGradf);
			if (useLMstrategy)
			  {
				terminateLM = false;
				norm = SeqBlas.seqBlas.dnrm2(delta_m);
				// if (norm < EPS*(SeqBlas.seqBlas.dnrm2(m)+EPS)) terminateLM = true;

				EH.printf("NORM, NORM_GRAD: %10.5g %10.5g%n",norm,SeqBlas.seqBlas.dnrm2(negGradf));

				// Test if predicted improvement is about correct based on quadratic model, adjust
				// lambda using Madsen or Fletcher's strategy
				// Observed:
				for (i=0;i<Np;i++) m_tmp.s(i,m.g(i) + delta_m.g(i));
				setModel(m_tmp);                                 // sets lr[][]
				forwardModelWithJacobian(lr,Yv_tmp,false,true);  // sets Yv_tmp[]
				chisq = chisq(res,Yv_tmp) + chisqPrior(m_tmp,m_prior);
				pointLegal=true;
				if (useLogBarrier) 
				  {
					// simple 
					// for (i=0;i<Np;i++) if (m_tmp.g(i) < mMin_Barrier) {pointLegal=false;break;}
					if (true)
					  {
						for (i=0,maxStep=1.0;i<Np;i++) 
						  {
							if (m_tmp.g(i) < mMin_Barrier) maxStep = min(maxStep,(m.g(i)-mMin_Barrier)/(m.g(i)-m_tmp.g(i)));
						  }
						if (maxStep!=1.0) maxStep*=0.5; // go halfway to barrier
						EH.printf("logBarrier maxStep %g%n",maxStep);
						for (i=0;i<Np;i++) m_tmp.s(i,m.g(i) + maxStep*delta_m.g(i));
						setModel(m_tmp);                                 // sets lr[][]
						forwardModelWithJacobian(lr,Yv_tmp,false,true);  // sets Yv_tmp[]
						chisq = chisq(res,Yv_tmp) + chisqPrior(m_tmp,m_prior);
						pointLegal=true; 
					  }
					if (pointLegal) chisq += chisqBarrier(m_tmp);
				  }
				if (pointLegal)
				  {			
					delta_f = chisq - chisq0;

					// Predicted function change from quadratic model.
					delta_fP =0;
					// Hessian piece
					for (i=0;i<Np;i++)
					  {
						for (qd=0, j=0;j<Np;j++) qd += Hcpy.g(i,j) * delta_m.g(j);
						delta_fP += delta_m.g(i) * qd;
					  }
					delta_fP *= 0.5;
					// grad piece
					delta_fP -= SeqBlas.seqBlas.ddot(negGradf,delta_m);

					// But overall chisq lacks factor of 1/2 out the front, so
					delta_fP *= 2.0;

					// "gain" ratio of observed decrease to predicted, under quadratic model: 
					// same as rho in  Madsen's notes (e.g. 3.16)
					ratio = delta_f/((delta_fP!=0)?delta_fP:1.0);
			
					if (verbosity > 2)
					  {
						EH.println("LM: fN=%12.7g fO=%12.7g lambda=%12.7g df=%10.7g dfP=%10.7g, ratio = %12.7g,",
								   chisq,chisq0,lambda_LM,delta_f,delta_fP,ratio);
					  }
					// Magic constants below as as per Madsen's notes
					// Attempt to encode termination criteria of GMW at this point
					GMWtest = false;
					eps_grad = Nd * GMW_TAU_F_PWR_ONETHIRD; 
					GMW_df_test = (abs(delta_f) < GMW_TAU_F*(1.0f+abs(chisq)));
					GMWtest =  GMW_df_test && (getInfInactiveNormGrad(negGradf) < eps_grad);

					if (NewmanCooling && its==0) GMW_df_test=false; // don't exit on an iter 0 after re-scaling correlation lengths

					if (GMWtest)
					  {
						terminateLM = true;
						if (verbosity > 2) EH.println("Terminated on GMW test");
						//break;
					  }
				  }
				else 
				  {
					ratio=-1; // illegal point
					GMW_df_test = false;
					if (verbosity > 2) EH.println("Illegal point..lambda=%12.7g%n",lambda_LM);
				  }
				if (ratio >= 0)
				  {
					// fix new point
					m.assign(m_tmp);
					setModel(m); 
					newPoint=true;
					if (showModel) 
					  {
						updateModelPlot();
					  }
					if (chisq <= chisq0 && (maxStep>0.5))
					  {
						// readjust lambda, nu
						tmp = lambda_LM * max(0.33333333f, 1 - cube(2*ratio-1));
						if ((GMW_df_test && tmp>1))
						  {
							// An increase of lambda. Will only reduce delta_f
							terminateLM = true;
							if (verbosity > 2) EH.println("LM: emergency overflow termination 1");
							break;
						  }
						if ((tmp >1e-20)  // avoid underflow !
							&& (tmp < lambda_max)) // avoid overflow!
						  {
							// change lambda -- likely an improvement, but may increase...
							if (verbosity > 2) EH.printf( "Successful LM point at -2log_posterior_full= %12.8g%n",chisq);
							lambda_LM =tmp;
							nu=2.0f;
						  }
						else
						  {
							// desperation...
							EH.println("LM: over/underflow issues "+lambda_LM );
							terminateLM = true;
						  }
						// break only on improvement
						if (GMWtest)
						  {
							terminateLM = true;
							if (verbosity > 2) EH.println("Terminated on GMW test");
							//break;
						  }
					  }
					else
					  {
						// increase lambda
						if (verbosity > 2) EH.println( "Unsuccessful LM update: point is uphill!");						  
						if (GMW_df_test)
						  {
							// last step was close, but gradient not quite zero. Probably precision limited????
							terminateLM = true;
							if (verbosity > 2) EH.println("LM: emergency overflow termination 3");
								
							//break;
						  }

						if ((tmp = (lambda_LM * nu)) < lambda_max) // avoid overflow!
						  {
							lambda_LM = tmp;
							nu *= 2.0;
						  }
						else
						  {
							// desperation...
							if (verbosity > 2) EH.println("LM : BIG LAMBDA STAGNATION ISSUES");
							// FIXME LMinfo.restartLM=true;
						  }
					  }
				  } // ratio >= 0
				else
				  {
					// reinsert old model (no change)
					setModel(m);
					newPoint=false;
					if (GMW_df_test)
					  {
						// last step was close, but gradient not quite zero. Probably precision limited????
						terminateLM = true;
						if (verbosity > 2) EH.println("LM: emergency overflow termination 4");
						break;
					  }
					if ((tmp = (lambda_LM * nu)) < lambda_max) // avoid overflow!
					  {
						// increase lambda
						if (verbosity > 2) EH.println( "Unsuccessful LM update: point is uphill!: ");						  
						lambda_LM = tmp;
						nu *= 2.0;
					  }
					else
					  {		
						// desperation...
						if (verbosity > 2) EH.println("LM ISSUES: lambda overflow??");
						// LMinfo.restartLM=true;
					  }						  
				  }
				if (terminateLM) break;
			  }
			else
			  {
				// Try GN backtrack
				for (frac=1.0; frac>=1e-5; frac*=0.1)
				  {
					for (i=0;i<Np;i++) m_tmp.setQuick(i,m.g(i) + frac*delta_m.g(i));
					setModel(m_tmp);
					forwardModelWithJacobian(lr,Yv,false,true);
					chisq = chisq(res,Yv);
					EH.printf("Chisq/N = %10.5g%n",chisq/Nd);
					if (chisq<chisq0) 
					  {
						m.assign(m_tmp);
						setModel(m); 
						if (showModel) 
						  {
							updateModelPlot();
						  }
						// writeRasterImage(its);
						break;
					  }
				  }
				// FIXME need termination test for Gauss Newton....
			  }
			//if(its==0) break;
		  }
	  }
  }


  void allocateModelBits()
  {
	int i,k,type;
	// model stuff we can set up now
	pm = new float[Nz];
	nd = doPhase ? (2*nFreqs) : nFreqs;   // Amp + phase, each p,q,offset
	d = new float[nd];
	dm = new float[nd];
	dp = new DenseFloatMatrix2D(6,nd);   

	type_labels[0] = uselog10EyDataType ? 5 : 1;       // 5= erho log10 magnitude, 1 = |erho|
	type_labels[1] = 2;

	typeMax = doPhase ? 2 : 1;
	for (i=0,k=0; i<nFreqs; i++)
	  {
		for (type=0; type <typeMax; type++,k++)
		  {
			dp.setQuick(0,k,type_labels[type]);     // type 1=|E|, 2 =phase
			dp.setQuick(1,k,1000.0f);  // PLACEHOLDER range
			dp.setQuick(2,k,freqs[i]); // freq.
			dp.setQuick(5,k,30f);      // trans. height.
		  }
	  }
	// Working space
	J_trans_work = new DenseFloatMatrix2D(np,nd);

	// Overall unrolled model-accumulation
	int nTypes = doPhase ? 2 : 1;
	if (Genfields == null)
	  {
		Nd = nT*nR*nTypes*nFreqs;
		Y = new double[nT][nR][nTypes*nFreqs];
	  }
	else
	  {
		Nd = Genfields.data.size();
	  }
	Yv = new double[Nd];
	sigYv = new double[Nd];
	Yv_data = new double[Nd];

	// And Jacobian
	if (!useFEmodel)
	  {
		Np = Ny*Nz;
		// Jac = new double[nT][nR][nFreqs][nTypes][Nz][Ny];
		// model log10rho values;
		lr= new double[Nz][Ny];
	  }
	else
	  {
		// Np already computed in triangulation for MAREModelFile
		// model log10rho values, unrolled
		lr= new double[1][Np];
	  }
	// unrolled
	WJ_trans = new au.csiro.JamesGunning.lib.Numerical.DenseDoubleMatrix2D(Np,Nd);

	EH.warn("Inverse problem: Nd=%d, Np=%d, Npq(#rec-trans pairs)=%d, nFreqs=%d%n",Nd,Np,nT*nR,nFreqs);
	EH.warn("Remapping model: logarithmic averaging= "+logarithmicAverage);
 
  }

  void precomputeWeights()
  {
	if (!runInGenMode) precomputeWeights2D();
	else precomputeWeightsGen();
  }

  // weights calc for regular TR survey (special case, not used for general inversion)
  void precomputeWeights2D()
  {
	int p,q,i,j,k,jL=0,jR=0,Nw;
	double yL,yR,width,s;
	PQLookups _pq;

	// Precompute weights for transverse averaging
	pqLookups2D = new PQLookups[nT][nR];
	for(p=0;p<nT;p++)
	  {
		for(q=0;q<nR;q++)
		  {
			// Transmitter p, receiver q
			if (yTrans[p] < yRec[q])
			  {
				yL = yTrans[p];
				yR = yRec[q];
			  }
			else
			  {
				yR = yTrans[p];
				yL = yRec[q];	
			  }
			FOUND:
			for(j=0;j<=Ny; j++)
			  {
				if (yG[j]>yL)
				  {
					jL=j-1;
					// find right edge
					for(;j<=Ny;j++)
					  {
						if (yG[j]>yR)
						  {
							jR=j-1;
							break FOUND;		
						  }
					  }
				  }
			  }
			_pq =  new PQLookups();
			Nw = jR-jL+1;
			// j-index range of non-zero weights
			_pq.jL = jL;
			_pq.jR = jR;
			// and weights
			_pq.w = new double[Nw];
			for (j=jL,i=0,s=0.0; j<=jR; j++,i++)
			  {
				width = min(yG[j+1],yR) - max(yL,yG[j]);  // block width contribution
				_pq.w[i] = width;
				s+=width; // sum
			  }
			for(i=0;i<Nw;i++) _pq.w[i]/=s; // normalise
			if (Nw==1) _pq.w[0]=1.0;

			pqLookups2D[p][q] = _pq;
		  }
	  }
	// end lookups
  }


  void precomputeWeightsGen()
  {
	int iD,i,j,k,jL=0,jR=0,Nw,N;
	double yL,yR,width,s;
	PQLookups _pq;

	// Precompute weights for transverse averaging
	N = Genfields.data.size();
	pqLookups = new PQLookups[N];
	for(iD=0;iD<N;iD++)
	  {
		GenData D = Genfields.data.get(iD);
		// Transmitter p, receiver q
		// requires 
		if (D.Ts < D.Rs)
		  {
			yL = D.Ts;
			yR = D.Rs;
		  }
		else
		  {
			yR = D.Rs;
			yL = D.Ts;	
		  }
		FOUND:
		for(j=0;j<=Ny; j++)
		  {
			if (yG[j]>yL)
			  {
				jL=j-1;
				// find right edge
				for(;j<=Ny;j++)
				  {
					if (yG[j]>yR)
					  {
						jR=j-1;
						break FOUND;		
					  }
				  }
			  }
		  }
		_pq =  new PQLookups();
		Nw = jR-jL+1;
		// j-index range of non-zero weights
		_pq.jL = jL;
		_pq.jR = jR;
		// and weights
		_pq.w = new double[Nw];
		for (j=jL,i=0,s=0.0; j<=jR; j++,i++)
		  {
			width = min(yG[j+1],yR) - max(yL,yG[j]);  // block width contribution
			_pq.w[i] = width;
			s+=width; // sum
		  }
		for(i=0;i<Nw;i++) _pq.w[i]/=s; // normalise
		if (Nw==1) _pq.w[0]=1.0;
		
		pqLookups[iD] = _pq;	  
	  }
	// end lookups
  }


  void makeFakeData()
  {
	int p,q,i,type,k,i_d;
	int typeMax = doPhase ? 2 : 1;
	double e,EY_FLOOR,lf;

	EY_FLOOR=1e-15;
	lf = log10(EY_FLOOR);
	i_d=0;
	for (p=0;p<nT;p++)
	  {
		for(q=0;q<nR;q++)
		  {
			for (i=0,k=0; i<nFreqs; i++)
			  {
				for (type=0; type<typeMax; type++,k++) 
				  {
					// so data is indexed [p][q][i][type-1]					
					// data
					// Yv_data[i_d] = Y[p][q][k];
					Yv_data[i_d] = 	Yv[i_d];

					// error 10% amplitude, 20degress phase
					if (type==0)
					  {
						e = uselog10EyDataType ? ((Yv[i_d] < lf) ? 1 : 0.1) : max(EY_FLOOR,0.1*Yv[i_d]);
					  }
					else 
					  {
						// phase 
						e=20;
					  }
					sigYv[i_d] = e;
					i_d++;					  
				  }
			  }
		  }
	  }
  }
  
  double estimateMaxEigenvalue(cern.colt.matrix.impl.DenseDoubleMatrix2D A)
  {
	int i,j,N;
	double lMax = -Double.MAX_VALUE;

	N = A.rows();
	if (true)
	  {
		// Gershgorin bound (cheap)
		lMax = 0;
		for (i=0;i<N;i++) 
		  {
			for(j=0;j<=i;j++) lMax = max(lMax,abs(A.g(i,j)));
		  }
	  }
	else
	  {
		// Strictly get largest eigenvalue
		EigenvalueDecomposition eig = new EigenvalueDecomposition(A); 
		cern.colt.matrix.impl.DenseDoubleMatrix1D eR = (cern.colt.matrix.impl.DenseDoubleMatrix1D) eig.getRealEigenvalues();
		for (i=0;i<N;i++) lMax = max(lMax, abs(eR.g(i)));
		eig = null;
		eR=null;
	  }
	return lMax;
  }

  double getInfInactiveNormGrad(au.csiro.JamesGunning.lib.Numerical.DenseDoubleMatrix1D x) 
  {	
	int i;
	double normInf=0;

	for (i=0;i<Np;i++) normInf = max(normInf,abs(x.g(i)));
	return normInf;
  }


  // test function for dumping model images. Rectangular case only
  void writeRasterImage(int iteration)
  {
	int i,j,k;
	PrintWriter out;
	String filename;

	if (useFEmodel) return; // below makes no sense for FE models

	filename = "model_image."+iteration+".txt";
	try 
	  {
		out = new PrintWriter(new BufferedWriter(new FileWriter(filename)));
	  } 
	catch (IOException ioe) 
	  {
		throw new RuntimeException("couldn't open " + filename+" for output");
	  }
	// A2D format
	out.printf("#Y Z log10rho%n");
	for(k=0;k<Nz;k++)
	  {	
		for(j=0;j<Ny;j++)
		  {
			out.printf("%15.5g %15.5g %15.5g%n",yG[j],zG[k],lr[k][j]); 
		  }
	  }
	out.close();
	EH.printf("Wrote %s%n",filename);
  }


  double chisq(au.csiro.JamesGunning.lib.Numerical.DenseDoubleMatrix1D res, double[] Yv_m)
  {
	int i;
	double u,S;
	// form residuals
	for (i=0,S=0.0; i<Nd; i++)
	  {
		res.setQuick(i, u=((Yv_data[i] - Yv_m[i])/sigYv[i]));
		S += u*u;
	  }
	return S;
  }

  double chisqPrior(au.csiro.JamesGunning.lib.Numerical.DenseDoubleMatrix1D m,au.csiro.JamesGunning.lib.Numerical.DenseDoubleMatrix1D m_bar)
  {
	int i,j;
	double s,sum;

	double[] delta_m = new double[Np];
	for (j=0; j<Np; j++) delta_m[j] = m.g(j) - m_bar.g(j);

	for (i=0,sum=0.0;i<Np;i++) 
	  {
		for (s=0, j=0; j<Np; j++) s += Cpinv.g(i,j)*delta_m[j];
		sum +=  delta_m[i] *s;
	  }
	delta_m =null;
	return sum;
  }

  double chisqBarrier(au.csiro.JamesGunning.lib.Numerical.DenseDoubleMatrix1D m)
  {
	int i,N=m.size();
	double f=0;
	for (i=0;i<N;i++) f += Math.log(m.g(i)-mMin_Barrier);
	f = -2.0*alpha_Barrier*f;
	return f;
  }
  
  void setModel(double V)
  {
	int k,j;

	if(!useFEmodel)
	  {
		for (k=0;k<Nz;k++)
		  {
			for(j=0;j<Ny;j++) lr[k][j] = V;
		  }
	  }
	else
	  {
		double[] _lr0=lr[0];
		for (k=0;k<Np;k++) _lr0[k] = V;		  
	  }
  }

  void setModel(au.csiro.JamesGunning.lib.Numerical.DenseDoubleMatrix1D _m)
  {
	int k,j,i;

	if (!useFEmodel)
	  {
		for (i=0,k=0;k<Nz;k++)
		  {
			for(j=0;j<Ny;j++,i++) lr[k][j] = _m.g(i);
		  }
	  }
	else
	  {
		double[] _lr0=lr[0];
		for (k=0;k<Np;k++) _lr0[k] = _m.g(k);
	  }
  }

  void readModel(au.csiro.JamesGunning.lib.Numerical.DenseDoubleMatrix1D m)
  {
	int k,j,i;

	if(!useFEmodel)
	  {
		for (i=0,k=0;k<Nz;k++)
		  {
			for(j=0;j<Ny;j++,i++) m.setQuick(i,lr[k][j]);
		  }
	  }
	else
	  {
		double[] _lr0=lr[0];
		//for (k=0;k<Np;k++) m.setQuick(k,_lr0[k]);
		m.assign(_lr0);
	  }
  }

  // Fill response vector Yv_m and Jacobian WJ_trans at point defined by log10rho[][]
  void forwardModelWithJacobian(double[][] log10rho, double[] Yv_m, boolean getDerivative, boolean scaleJacobianByError)
  {
	if (!runInGenMode)
	  {
		forwardModelWithRegTRJacobian(log10rho,Yv_m,getDerivative,scaleJacobianByError);
	  }
	else
	  {
		forwardModelWithGenTRJacobian(log10rho,Yv_m,getDerivative,scaleJacobianByError);
	  }
  }

  void forwardModelWithRegTRJacobian(double[][] log10rho, double[] Yv_m, boolean getDerivative, boolean scaleJacobianByError)
  {
	int i_y,p,q,i,j,k,type,typeMax,i_d,i_s,i_p,i_pq;
	int i_pqg,i_pq_startgather=0,i_pq_endgather=0,N_pq;
	float[] _pm=null;                 // pointer
	double s,y,u;
	PQLookups _pq;

	typeMax = doPhase ? 2 : 1;

	long t = System.nanoTime();
	
	if (!processParallel) 
	  {
		ScrippsLegacyModelInterface.setSimpleModelPointersNative(np, nlayer, thickf,rho,iff);
		_pm = pm;  // for safety below
	  }

	N_pq = nT*nR;
	for (p=0,i_y=0,i_pq=0; p<nT; p++)
	  {
		for(q=0; q<nR; q++,i_pq++)
		  {
			// trans p, rec q
			// assemble midpoint model
			_pq = pqLookups2D[p][q];
			for (k=0;k<Nz;k++)
			  {
				// row k of blocks. Do transverse logarithmic average
				if (logarithmicAverage)
				  {
					for (j=_pq.jL,i=0,s=0; j<=_pq.jR; j++,i++) s += _pq.w[i] * log10rho[k][j];
					pm[k] = (float)s;
				  }
				else
				  {
					// transverse arithmetic average
					for (j=_pq.jL,i=0,s=0; j<=_pq.jR; j++,i++) s += _pq.w[i] * pow(10,log10rho[k][j]);
					pm[k] = (float)log10(s);
				  }
			  }
			// Set y = offset geometry
			y = max(1e-6,abs(yTrans[p]-yRec[q])); // offset must be >0
			for (i=0,k=0; i<nFreqs; i++)
			  {
				for (type=0; type<typeMax; type++,k++) dp.setQuick(1,k,(float)y); // sets range for all types and frequencies
			  }
			if (!processParallel)
			  {
				if (getDerivative)
				  {					
					ScrippsLegacyModelInterface.fordiv(np,nd,pm,dp.elements,dm,J_trans_work,d); // J_trans_work[np][nd] 					
				  }
				else
				  {
					ScrippsLegacyModelInterface.formod(np,nd,pm,dp.elements,dm,d);				  
				  }
				i_pq_startgather = i_pq_endgather = i_pq;
			  }
			else
			  { 
				// send work to a server elsewhere :-)
			    i_p = i_pq % Nprocesses;
				if (i_p==0) 
				  {
					// the range of pq pairs we will do in parallel, this gather
					i_pq_startgather = i_pq;
					i_pq_endgather = min(i_pq_startgather + Nprocesses, N_pq) -1;
				  }
				pm_gather[i_p] = pm;  // for safety in averages below

				// send to the i_p th socket  & => processor
				SU[i_p].sendWork(getDerivative,np,nd,true,thickf, rho, dp.elements, pm, d);
			  }
			// for non-parallel calcs the gather loop [i_pq_startgather <= i_pqg <= i_pq_endgather] is trivially just 1 long
			if (i_pq == i_pq_endgather)
			  {
				for (i_pqg=i_pq_startgather; i_pqg<= i_pq_endgather; i_pqg++)
				  {
					if (processParallel)
					  {
						// load answers from socket reads...
						try
						  {
							i_p = i_pqg % Nprocesses;
							SU[i_p].getResults(getDerivative, dm, J_trans_work.elements);
							// also adjust indexes for current weight calculations
							int _q = i_pqg % nR;
							int _p = (i_pqg - _q)/nR;
							_pq = pqLookups2D[_p][_q];
							_pm = pm_gather[i_p];
						  }
						catch (Exception e)
						  {
							System.err.println("IO exception reading forward models"); e.printStackTrace();
						  } 
					  }
					for (i=0,i_d=0; i<nFreqs; i++)
					  {
						for (type=0; type<typeMax; type++,i_d++) 
						  {
							// so data is indexed [p][q][i][type-1] 
					
							// unroll response into overall field response
							// Y[p][q][i_d] = dm[i_d];
							Yv_m[i_y] = dm[i_d];
				
							if (getDerivative)
							  {
								// inject derivative into right sub-block of full Jacobian
								for (k=0;k<Nz;k++)
								  {
									double W_ki = J_trans_work.getQuick(k,i_d); // J_trans_work is [np][nd] 
									for (j=_pq.jL,i_s=0; j<=_pq.jR; j++,i_s++)
									  {
										// sub-block of parameters influencing this datum [p][q][i][type-1]
										// is the gridblocks 0<=k<Nz, for  jL<=j <= jR
										// J_trans_work[k][i_d] has derivative wrt "effective" block k. Use chain rule.
										u = _pq.w[i_s] * W_ki;
										if (!logarithmicAverage)
										  {
											// extra factor from nonlinearity...
											u *= pow(10,log10rho[k][j] - _pm[k]);     /// pm[k] must be the one for the right pq! 
										  }
										if (scaleJacobianByError) u /= sigYv[i_y];    // So equations with diagonal Cd matrix types can now leave out the Cd bit
										// Fill actual Jacobians !
										// Jac[p][q][i][type][k][j] = u;
										// int param_indx = k*Ny+j;
										WJ_trans.setQuick(k*Ny+j, i_y, u);   // parameters ordered in [k][j] indexing
									  }
								  }
							  }
							i_y++; // data index
						  }
					  }
				  }			  
			  } // pq gather
		  }
	  }

	if (!processParallel) 
	  {
		ScrippsLegacyModelInterface.releaseSimpleModelPointersNative(thickf,rho,iff);
	  }

	if (getDerivative) 
	  {
		double dt =1e-6*(System.nanoTime()-t);
		System.out.printf("Fwd model plus derivative time = %g s,  time/data-point = %g ms%n",.001*dt,dt/(nFreqs*nT*nR)); 
	  }
  }

  void forwardModelWithGenTRJacobian(double[][] log10rho, double[] Yv_m, boolean getDerivative, boolean scaleJacobianByError)
  {
	int i_y,p,q,i,j,k,type,typeMax,i_d,i_s,i_p,i_pq;
	int Ng=0,N_pq,nd_old=nd;
	float[] _pm=null;                 // pointer
	double s,y,u;
	PQLookups _pq=null;
	GenData D,Dj=null;
	DenseFloatMatrix2D[] J_trans_work_proc=null;
	DenseFloatMatrix2D _J_trans_work=null;
	float[][] dm_proc=null,d_proc=null,thickf_proc=null;
	float[] _dm=null,_d=null;
	int[] i_pq_proc=null;
	boolean computeGather = true;
	Thread[] threads=null;

	double[] _log10rho0=null;

	typeMax = doPhase ? 2 : 1;

	long t = System.nanoTime();
	long tK=0;

	if (!processParallel) 
	  {
		if (!useAnisoKernel) ScrippsLegacyModelInterface.setSimpleModelPointersNative(np, nlayer, thickf,rho,iff);
		_pm = pm;  // for safety below
	  }
	else
	  {
		if (useAnisoKernel)
		  {
			threads = new Thread[Nprocesses];
			J_trans_work_proc = new	DenseFloatMatrix2D[Nprocesses];
			for(i=0;i<Nprocesses;i++) J_trans_work_proc[i] = new DenseFloatMatrix2D(np,nd);
			dm_proc = new float[Nprocesses][dm.length];
			thickf_proc = new float[Nprocesses][];
			for(i=0;i<Nprocesses;i++) thickf_proc[i] = (float[])thickf.clone();
			//d_proc = new float[Nprocesses][];
			i_pq_proc = new int[Nprocesses];
		  }
		else
		  {
			J_trans_work_proc = new	DenseFloatMatrix2D[Nprocesses];
			//_d = new float[Nprocesses][];
			dm_proc = new float[Nprocesses][];
			d_proc = new float[Nprocesses][];
			i_pq_proc = new int[Nprocesses];
		  }
	  }

	if (useFEmodel) _log10rho0 = log10rho[0];
	if (useAnisoKernel) nd=1;

	ArrayList<GenData> DA = Genfields.data;
	N_pq = DA.size();

	for(i_pq=0,i_p=0,i_y=0;i_pq<N_pq; i_pq+=nd)
	  {
		// a pq transmitter-receiver pair making a data point
		// Datum
		D = DA.get(i_pq);

		if (!useFEmodel)  _pq = pqLookups[i_pq];

		// assemble midpoint model
		formEffectiveMediaModel(i_pq,log10rho);

		// count # data we can model simultaneously, Scripps kernel
		if (!useAnisoKernel)
		  {
			for(j=i_pq+1;j<N_pq;j++)
			  {
				Dj = DA.get(j);
				if ((Dj.Ts != D.Ts) || (Dj.Rs != D.Rs) || (Dj.theight != D.theight)) break;
				// break; can force groups of size 1 with this
			  }
			nd = (j-i_pq); // nbr pts that can be computed in kernel
		  }

		if (nd != nd_old)
		  {
			if (!useAnisoKernel) 
			  {
				dp = new DenseFloatMatrix2D(6,nd);   
				J_trans_work = new DenseFloatMatrix2D(np,nd);
				d = new float[nd];
				dm = new float[nd];
			  }
			nd_old = nd;
		  }

		// Set y = offset geometry
		y = max(1e-6,abs(D.Ts-D.Rs)); // offset must be >0
		if (useAnisoKernel) 
		  {
			Dj = DA.get(i_pq);
		  }
		else
		  {
			for(k=0,j=i_pq; k<nd; k++,j++)
			  {
				Dj = DA.get(j);
				// 0,1,2,3,4,5 = Type range/period frq az rot theight 
				if (Dj.type==1 || Dj.type==5)
				  {
					dp.setQuick(0,k,uselog10EyDataType ? 5 : 1);       // 5= erho log10 magnitude, 1 = |erho|
				  }
				else
				  {
					EH.die_err("Non |Ey| data types not accepted yet!!");
				  }
				// does this work? is thickf pinned in JNI???
				thickf[0] = Dj.seathick_CMP;  // midpoint sea thickness
				dp.setQuick(1,k,(float)y);    // sets range for all types and frequencies
				dp.setQuick(2,k,Dj.f);        // freq.
				dp.setQuick(3,k,Dj.az);       // azimuth
				dp.setQuick(5,k,Dj.theight);  // trans. height.			
			  }
		  }

		if (!processParallel)
		  {
			thickf[0] = Dj.seathick_CMP;  // midpoint sea thickness
			if (getDerivative)
			  {
				if (useAnisoKernel)
				  {
					AFM.forwardModelPlusJac(1,                                      // 0 or 1 
											thickf,aniso_chisq,(float)rho_sea,pm,                   // model		   
											Dj.type,(float)y,Dj.f,Dj.theight,       // info for single datum
											dm,J_trans_work.elements);   
				  }
				else
				  {
					ScrippsLegacyModelInterface.fordiv(np,nd,pm,dp.elements,dm,J_trans_work,d); // J_trans_work[np][nd] 
				  }
			  }
			else
			  {
				if (useAnisoKernel)
				  {
					AFM.forwardModelPlusJac(0,                                      // 0 or 1 
											thickf,aniso_chisq,(float)rho_sea,pm,                  // model		   
											Dj.type,(float)y,Dj.f,Dj.theight,       // info for single datum
											dm,J_trans_work.elements);
				  }
				else
				  {
					ScrippsLegacyModelInterface.formod(np,nd,pm,dp.elements,dm,d);
				  }
			  }
		  }
		else
		  { 			
			// Parallel calc.
			computeGather=false;
			// nd = (j-i_pq);
			if ((i_pq+nd == N_pq) || (i_p==(Nprocesses-1)))
			  {
				computeGather = true;
				Ng=i_p;
			  }
			
			i_pq_proc[i_p] = i_pq;
			if (useAnisoKernel) 
			  {
				// Threaded version
				ArrayUtils.copy(pm,pm_gather[i_p]);  // for safety in averages below
				final int _type = Dj.type,  doJ = (getDerivative ? 1 : 0);
				final float _y = (float)y, _f=Dj.f,_theight=Dj.theight;
				final float[] pm_cpy = (float[])pm.clone();  // for safety in averages below
				final float[] _dm_proc = dm_proc[i_p];
				final float[] _thickf_proc = thickf_proc[i_p];
				_thickf_proc[0] = Dj.seathick_CMP;
				final float[] _J_trans_work_proc = J_trans_work_proc[i_p].elements;
				threads[i_p] = new Thread(new Runnable() 
				  {					
					public void run() 
					{
					  AFM.forwardModelPlusJac(doJ,                                   // 0 or 1 
											  _thickf_proc,aniso_chisq,(float)rho_sea,pm_cpy,     // model		   
											  _type,_y,_f,_theight,   // info for single datum
											  _dm_proc,_J_trans_work_proc);
					}
				  });
			  }
			else
			  {
				// Socket+server version
				pm_gather[i_p] = pm;  // for safety in averages below
				J_trans_work_proc[i_p]= J_trans_work;
				d_proc[i_p] = d;
				dm_proc[i_p] = dm;
				d_proc[i_p] = d;
				// send to the i_p th socket  & => processor
				SU[i_p].sendWork(getDerivative,np,nd,true,thickf, rho, dp.elements,pm, d);
			  }
		  }
		// for non-parallel calcs the gather loop  is trivially just 1 long (Ng=0)
		if (computeGather) 
		  {
			if (useAnisoKernel && processParallel)
			  {
				long dt1 = System.nanoTime();
				startAndJoin(threads,Ng); 
				// timing calcs...
				tK += (System.nanoTime()-dt1);
			  }
			for (i_p=0;i_p<=Ng; i_p++)
			  {
				if (!processParallel) 
				  {
					_J_trans_work = J_trans_work;
					_dm = dm;
				  }
				else
				  {					
					_J_trans_work = J_trans_work_proc[i_p];
					_dm = dm_proc[i_p];
					nd = _dm.length;
					// also adjust indexes for current weight calculations
					if (!useFEmodel) _pq = pqLookups[i_pq_proc[i_p]];
					_pm = pm_gather[i_p];
					if (!useAnisoKernel) 
					  {
						// load answers from socket reads...
						try
						  {
							SU[i_p].getResults(getDerivative, _dm, _J_trans_work.elements);						
						  }
						catch (Exception e)
						  {
							System.err.println("IO exception reading forward models"); e.printStackTrace();
						  }
					  }
				  } 

				for(i=0,i_d=0; i<nd; i++,i_d++)
				  {
					// data is indexed i_pq, (unrolled over all transmitters, receivers. freqs, types) 
					// unroll response into overall field response
					Yv_m[i_y] = _dm[i_d];
				
					if (getDerivative)
					  {
						// inject derivative into right sub-block of full Jacobian
						if (!useFEmodel)
						  {
							// rectangular form
							for (k=0;k<Nz;k++)
							  {
								double W_ki = _J_trans_work.getQuick(k,i_d); // J_trans_work is [np][nd] 
								for (j=_pq.jL,i_s=0; j<=_pq.jR; j++,i_s++)
								  {
									// The sub-block of parameters influencing this datum i_pq
									// are the gridblocks 0<=k<Nz, for  jL<=j <= jR
									// J_trans_work[k][i_d] has derivative wrt "effective" block k. Use chain rule.
									u = _pq.w[i_s] * W_ki;
									if (!logarithmicAverage)
									  {
										// extra factor from nonlinearity...
										u *= pow(10,log10rho[k][j] - _pm[k]);     /// pm[k] must be the one for the right pq! 
									  }
									if (scaleJacobianByError) u /= sigYv[i_y];    // So equations with diagonal Cd matrix types can now leave out the Cd bit
									// Fill actual Jacobians !
									// Jac[p][q][i][type][k][j] = u;
									// int param_indx = k*Ny+j;
									WJ_trans.setQuick(k*Ny+j, i_y, u);   // parameters ordered in [k][j] indexing
								  }
							  }
						  }
						else
						  {
							// FE (triangular) form
							ArrayList<FELookup>[] _FEp = FElookups[i_pq];

							for (k=0;k<Nz;k++)
							  {
								double W_ki = _J_trans_work.getQuick(k,i_d); // J_trans_work is [np][nd] 

								ArrayList<FELookup> _FEpk = _FEp[k];

								// The sub-block of parameters influencing this datum i_pq
								// are the FE elements indexed in _FEpk
								for (j=0; j<_FEpk.size(); j++)
								  {
									FELookup _FE = _FEpk.get(j);
									
									// J_trans_work[k][i_d] has derivative wrt "effective" block k. Use chain rule.
									u = _FE.wt * W_ki;
									if (!logarithmicAverage)
									  {
										// extra factor from nonlinearity...
										u *= pow(10,_log10rho0[_FE.i] - _pm[k]);     /// pm[k] must be the one for the right pq! 
									  }
									if (scaleJacobianByError) u /= sigYv[i_y];    // So equations with diagonal Cd matrix types can now leave out the Cd bit
									// Fill actual Jacobians !
									// Jac[p][q][i][type][k][j] = u;
									// int param_indx = _FE.i;
									WJ_trans.setQuick(_FE.i, i_y, u);   // parameters ordered by active-triangle indexing
								  }
							  }
						  }
					  }    // if Derivative
					i_y++; // data index				  
				  }
			  }
			i_p=0;
		  } // pq gather	  
		else
		  {
			i_p++;
		  }
	  }

	if (!processParallel && !useAnisoKernel)
	  {
		ScrippsLegacyModelInterface.releaseSimpleModelPointersNative(thickf,rho,iff);
	  }
	  

	if (true) 
	  {
		// timing calcs...
		double dt =1e-6*(System.nanoTime()-t);
		System.out.printf("Fwd_model%stime = %g s (%g s pure native),  time/data-point = %g ms%n",
						  (getDerivative?"(+J)":"_"),.001*dt,1e-9*tK,dt/N_pq); 
	  }
  }

  final void formEffectiveMediaModel(int i_pq,double[][] log10rho)
  {
	int i,j,k;
	double s;

	if (!useFEmodel)
	  {
		// Rectangular gridding form
		PQLookups _pq = pqLookups[i_pq];
		for (k=0;k<Nz;k++)
		  {
			// row k of blocks. Do transverse logarithmic average
			if (logarithmicAverage)
			  {
				for (j=_pq.jL,i=0,s=0; j<=_pq.jR; j++,i++) s += _pq.w[i] * log10rho[k][j];
				pm[k] = (float)s;
			  }
			else
			  {
				// transverse arithmetic average
				for (j=_pq.jL,i=0,s=0; j<=_pq.jR; j++,i++) s += _pq.w[i] * pow(10,log10rho[k][j]);
				pm[k] = (float)log10(s);
			  }
		  }
	  }
	else
	  {
		// FE Triangles form
		FELookup _FE;
		double[] _log10rho0 = log10rho[0];

		ArrayList<FELookup>[] _FEp = FElookups[i_pq];
		ArrayList<FELookup> _FEpk;
		for (k=0;k<Nz;k++)
		  {
			// row k of blocks. Do transverse logarithmic average
			_FEpk = _FEp[k];
			if (logarithmicAverage)
			  {
				for (j=0,s=0; j<_FEpk.size(); j++) 
				  {
					_FE = _FEpk.get(j);
					s += _FE.wt * _log10rho0[_FE.i]; 
				  }
				pm[k] = (float)s;
			  }
			else
			  {
				// transverse arithmetic average
				for (j=0,s=0; j<_FEpk.size(); j++) 
				  {
					_FE = _FEpk.get(j);
					s += _FE.wt * pow(10,_log10rho0[_FE.i]); 
				  }
				pm[k] = (float)log10(s);
			  }
		  }
	  }
  }


  // Dummy rectangular model. No sense for FE model
  void make_dummy_model()
  {
	int k,j,kSlab=0;
	double zc,d,m,zTarget;
	
	zTarget = 1050.0;
	// fill...
	m=Double.MAX_VALUE;
	for(k=0;k<Nz;k++)
	  {
		zc = (zG[k]+zG[k+1])/2.0;
		if ((d = abs(zc-zTarget)) < m) {kSlab=k; m=d;} 
	  }
	for (k=0;k<Nz;k++)
	  {
		for(j=0;j<Ny;j++)
		  {
			if (yG[j]<yE && k==kSlab) lr[k][j] = 2.0;
			// to show in data-plotter...| dataplotter - -c 1,2,3 -B
			//EH.printf("%g %g %g%n",yG[j],zG[k],lr[k][j]);
		  }
	  }
  }

  void formPriorCovariance(double lam_scale)
  {
	if (Cp==null || !(Cp.rows()==Np && Cp.columns()==Np))
	  Cp = new au.csiro.JamesGunning.lib.Numerical.DenseDoubleMatrix2D(Np,Np);

	if (!useFEmodel)
	  {
		formPriorCovarianceGrid(lam_scale);
	  }
	else
	  {
		formPriorCovarianceFE(lam_scale);
	  }
  }

  // Use 2D exponential prior, regular gridded model
  void formPriorCovarianceGrid(double lam_scale)
  {
	int j,k,jj,kk,m,n;
	double sigp;
	double dy,dz,y,z,s,var;
	boolean in1, in2;

	// trend pick...
	boolean tearAlongPick = false;
	double DMAX=0,sigB=1.0,M=0,d1,d2,c=0,dr;
	double Y1,Z1,Y2,Z2;
	boolean same,inRes;
	double _lambda_z,_lambda_y;

	// focus model
	boolean focusModel = false;
	double y1,y2,z1,z2,yFocusMin=0,yFocusMax=0,zFocusMin=0,zFocusMax=0;

	// external facies model
	int[][] rPoss=null;
	double sigH=0,sigNH=0;

	// prior std dev:
	sigp=1.0;

	// scale by Newman factor
	_lambda_z = lambda_z*lam_scale;
	_lambda_y = lambda_y*lam_scale;

	if (lam_scale>1) EH.printf("%nScaling correlation lengths by %4g:  %5g %5g%n",	lam_scale,_lambda_z,_lambda_y);
	else EH.printf("%nCorrelation lengths: %5g %5g%n",_lambda_z,_lambda_y);


	s = sqr(sigp);
	if (grid_facies_filename!=null)
	  {
		// preliminary upscaling/detection step
		rPoss=new int[Nz][Ny];
		int[] k_look = new int[GI.Nz];
		int[] j_look = new int[GI.Ny];
		for (j=0;j<GI.Ny;j++)
		  {
			y = (GI.y[j]+GI.y[j+1])/2.0;
			for(jj=0;jj<Ny;jj++) 
			  {
				if (y>=yG[jj] && y<yG[jj+1]) {j_look[j]=jj; break;}
			  }
		  }
		for (k=0;k<GI.Nz;k++)
		  {
			z = (GI.z[k]+GI.z[k+1])/2.0 - sea_thick; // GI depths are subsea 
			for(kk=0;kk<Nz;kk++) 
			  {
				if (z>=zG[kk] && z<zG[kk+1]) {k_look[k]=kk; break;}
			  }
		  }
		for(j=0;j<GI.Ny;j++)
		  {
			for(k=0;k<GI.Nz;k++)
			  {
				if (GI.facies[j][k]>1)
				  {
					// mark inversion gridblock containing this one
					y = (GI.y[j]+GI.y[j+1])/2.0;
					rPoss[k_look[k]][j_look[j]]=1;
				  }
			  }
		  }
	  }

	if (GI!=null)
	  {
		sigNH = 0.3;  // shale
		sigH = 1.0;   // resistor
	  }
	else if (tearAlongPick)
	  {
		// subsurface pick line for anomaly....
		Y1 = 2000.0; Z1=450.0;
		Y2=-50000.0; Z2=4050.0;
		DMAX = 110;
		sigB = sqr(0.1);
		M = (Z2-Z1)/(Y2-Y1);
		c = Z1-M*Y1;
	  }
	else if (focusModel)
	  {
		yFocusMin=-8700;
		yFocusMax=8700;
		zFocusMin=1000;
		zFocusMax=1200;
		sigB=sqr(0.1);
	  }

	for(k=0,m=0;k<Nz;k++)
	  {
		for(j=0;j<Ny;j++,m++)
		  {
			for(kk=0,n=0;kk<Nz;kk++)
			  {
				dz = abs(zG[k]-zG[kk])/_lambda_z;
				for(jj=0;jj<Ny;jj++,n++)
				  {
					dy = abs(yG[j]-yG[jj])/_lambda_y;
					if (GI!=null)
					  {
						in1 = (rPoss[k][j] > 0);
						in2 = (rPoss[kk][jj] > 0);
						inRes = in1 && in2;
						same = in1==in2;
						if (in1 && in2)
						  {
							yFocusMin=0;
						  }
						var = (in1 ? sigH : sigNH) * (in2 ? sigH : sigNH);
						Cp.setQuick(m,n,var*Math.exp(-(same ? hypot(dy,dz) : 20.0)));		
					  }
					else
					  {
						if (!focusModel && !tearAlongPick)
						  {
							Cp.setQuick(m,n,s*Math.exp(-hypot(dy,dz)));
						  }
						else if (focusModel)
						  {
							y1 = (yG[j]+yG[j+1])/2.0;
							y2 = (yG[jj]+yG[jj+1])/2.0;
							z1 = (zG[k]+zG[k+1])/2.0;
							z2 = (zG[kk]+zG[kk+1])/2.0;
							in1 = (y1>yFocusMin && y1<yFocusMax && z1>zFocusMin && z1<zFocusMax);
							in2 = (y2>yFocusMin && y2<yFocusMax && z2>zFocusMin && z2<zFocusMax);
							inRes = in1 && in2;
							var = (inRes ? s : sigB);
							same = in1==in2;
							Cp.setQuick(m,n,var*Math.exp(-(same ? hypot(dy,dz) : 20.0)));						
						  }
						else if (tearAlongPick)
						  {
							d1 = zG[k] - (M* yG[j]+c);
							d2 = zG[kk] - (M* yG[jj]+c);
							inRes = (abs(d1)<=DMAX) && (abs(d2)<=DMAX);  // close to pick line
							same =  ((d1<-DMAX && d2<-DMAX) || (d1>DMAX && d2>DMAX) || inRes ); // in "same region" (above,below,close-to-pick)
							dy = abs(yG[j]-yG[jj])/_lambda_y;
							Cp.setQuick(m,n,(inRes ? s: sigB)*Math.exp(-(same ? hypot(dy,dz) : 20.0)));
						  }
					  }
				  }
			  }
		  }
	  }
  }
  
  // Use 2D exponential prior, triangulated FE model
  void formPriorCovarianceFE(double lam_scale)
  {
	int i,j,m,n;
	double _lambda_z,_lambda_y;
	double sigp,s;
	double dy,dz,V1,V2;
	double[] xy1={0,0};
	double[] xy2={0,0};

	// prior std dev:
	sigp=1.0;

	// scale by Newman factor
	_lambda_z = lambda_z*lam_scale;
	_lambda_y = lambda_y*lam_scale;

	if (lam_scale>1) EH.printf("%nScaling correlation lengths by %4g:  %5g %5g%n",	lam_scale,_lambda_z,_lambda_y);
	else EH.printf("%nCorrelation lengths: %5g %5g%n",_lambda_z,_lambda_y);

	s = sqr(sigp);

	double[] _values = (double[]) TU.values;

	for(i=0,m=0;i<TU.Nt;i++)
	  {
		if ((V1=_values[i]) <= 0) continue; // air/water elements etc

		TU.getTriangleCenter(i,xy1);
		for(j=0,n=0; j<TU.Nt; j++)
		  {
			if ((V2=_values[j]) <= 0) continue; // air/water elements etc

			TU.getTriangleCenter(j,xy2);			
			dy = abs(xy2[0]-xy1[0])/_lambda_y;
			dz = abs(xy2[1]-xy1[1])/_lambda_z;
			// tear elements of prior by values
			if (V1==V2) Cp.setQuick(m,n,s*Math.exp(-hypot(dy,dz)));
			else Cp.setQuick(m,n,0.0);
			n++;
		  }
		m++;
	  }
  }


  void dumpMAPmodel()
  {	
	int j,k;
	PrintWriter out;
	String filename = "FinalModel.txt";
	try 
	  {
		out = new PrintWriter(new BufferedWriter(new FileWriter(filename)));
	  } 
	catch (IOException ioe) 
	  {
		throw new RuntimeException("couldn't open " + filename+" for output");
	  }

	// Main model grid
	if (!useFEmodel)
	  {
		out.printf("#Ny=%d Nz=%d%n",Ny,Nz);
		out.printf("#yGrid ");
		for (j=0;j<=Ny;j++)	out.printf("%15.8g ",yG[j]);
		out.printf("%n#zGrid ");
		for (k=0;k<=Nz;k++)	out.printf("%15.8g ",zG[k]);
		out.printf("%n#Model%n");
		for (j=0;j<Ny;j++)
		  {
			for(k=0;k<Nz;k++)
			  {
				out.printf("%d %d %15.8g%n",k,j,lr[k][j]);			
			  }			
		  }
	  }
	else
	  {
		// dump triangles, plus codes of original values
		out.printf("#Ntr=%d%n",Np);
		out.printf("%n#Model (i_triangle region_code value)%n");

		double code;
		double[] _lr0=lr[0];
		double[] _values = (double[]) TU.values;
		for (j=0,k=0;j<TU.Nt;j++) 
		  {
			if ((code=_values[j]) <= 0) continue;
			out.printf("%d %15.4g %15.8g%n",k,code,_lr0[k]);			
			k++;
		  }
	  }
	out.close();
	EH.printf("Wrote %s%n",filename);
  
  }

  void writeRasterResponse(int p)
  {
	int i,j,k,q,isAir = 0;	
	double f,Ey,phase;
	PrintWriter out;
	String filename;

	filename = "Approx2Dresponse.Ytrans="+yTrans[p]+".A2D";
	try 
	  {
		out = new PrintWriter(new BufferedWriter(new FileWriter(filename)));
	  } 
	catch (IOException ioe) 
	  {
		throw new RuntimeException("couldn't open " + filename+" for output");
	  }
	// A2D format
	out.printf("#Yrec Ytrans freq isAirwave Ey phase%n");
	for (i=0,k=0; i<nFreqs; i++,k+=(doPhase? 2:1))
	  {
		f = freqs[i];
		for(q=0;q<nR;q++)
		  {
			// Ey = Y[p][q][k];
			Ey = Yv[unrolledDataIndex(p,q,i,0)];
			if (uselog10EyDataType) Ey = pow(10.0,Ey);			
			phase= doPhase ? Yv[unrolledDataIndex(p,q,i,1)] : 0;

			out.printf("%15.5g %15.5g %15.5g %4d %15.5g %15.5g %15.5g %15.5g%n",yRec[q],yTrans[p],f,isAir,Ey,phase,0.0,0.0); 
		  }
	  }
	out.close();
	EH.printf("Wrote %s%n",filename);
  }

  // dump of gridded model to MARE2D input-file format, for post-facto verification that
  // 2D response matches approximate eff-media 1D response, for MAP model out of inversion
  // Not really working well in MARE2D (too fine & heterogeneous I think)
  void writeMARE2DPolyfile()
  {
	int i,j,k,q,i_s,i_back;	
	int Nregions,Nsegments,Nvertices;
	double AIR_TOP=-5e4;
	double LEFT_EDGE_Y=-1e5; 
	double RIGHT_EDGE_Y=1e5; 
	double Z_BASE=2e4;

	PrintWriter out;
	String filename;

	filename = "InversionModel.poly";
	try 
	  {
		out = new PrintWriter(new BufferedWriter(new FileWriter(filename)));
	  } 
	catch (IOException ioe) 
	  {
		throw new RuntimeException("couldn't open " + filename+" for output");
	  }
	// Background structure
	int Nvertices_back=8;

	Nvertices = (Ny+1)*(Nz+1) + Nvertices_back;
	// poly format
	out.printf("#0 <# of vertices> <dimension (must be 2)>  <# of attributes> <# of boundary markers (0 or 1)>%n");
	out.printf("%d 2 0 0%n",Nvertices);
	out.printf("#1 <vertex #> <x> <y>  [attributes] [boundary marker]%n");
	// Main model grid
	for(k=0,i=1;k<=Nz;k++)
	  {
		for (j=0;j<=Ny;j++,i++)
		  {
			out.printf("%d %15.8g %15.8g%n",i,yG[j],zG[k]+sea_thick);   // zG is relative to seafloor!
		  }
	  }
	// background (sea etc)
	i_back=i;
	out.printf("%d %15.8g %15.8g%n",i++,LEFT_EDGE_Y,AIR_TOP);
	out.printf("%d %15.8g %15.8g%n",i++,LEFT_EDGE_Y,Z_BASE);
	out.printf("%d %15.8g %15.8g%n",i++,RIGHT_EDGE_Y,Z_BASE);
	out.printf("%d %15.8g %15.8g%n",i++,RIGHT_EDGE_Y,AIR_TOP);
	out.printf("%d %15.8g %15.8g%n",i++,LEFT_EDGE_Y,0.0); // sea surface
	out.printf("%d %15.8g %15.8g%n",i++,RIGHT_EDGE_Y,0.0); // sea surface
	out.printf("%d %15.8g %15.8g%n",i++,LEFT_EDGE_Y,thickf[0]); // sea floor
	out.printf("%d %15.8g %15.8g%n",i++,RIGHT_EDGE_Y,thickf[0]); // sea floor


	out.printf("#2 <# of segments> <# of boundary markers (0 or 1)>%n");
	int Nsegments_back=10;

	Nsegments = Ny*(Nz+1) + Nz*(Ny+1);   // Segments inside inversion grid
	Nsegments += Nsegments_back;          // extras from MARE frame
	out.printf("%d 0%n",Nsegments);
	for (k=0,i=1,i_s=1; k<=Nz; k++)
	  {
		for (j=0; j<=Ny; j++,i++)
		  {
			if (j<Ny) out.printf("%d %d %d%n",i_s++,i,i+1);
			if (k<Nz) out.printf("%d %d %d%n",i_s++,i,i+(Ny+1));
		  }
	  }
	// bounding structures
	i=i_back;
	out.printf("%d %d %d%n",i_s++,i+2,i+1); // base
	out.printf("%d %d %d%n",i_s++,i+3,i);   // top
	out.printf("%d %d %d%n",i_s++,i+4,i);   // sides..
	out.printf("%d %d %d%n",i_s++,i+5,i+3);   // 
	out.printf("%d %d %d%n",i_s++,i+5,i+4);   // 
	out.printf("%d %d %d%n",i_s++,i+6,i+1);   // 
	out.printf("%d %d %d%n",i_s++,i+6,i+4);   // 
	out.printf("%d %d %d%n",i_s++,i+7,i+2); 
	out.printf("%d %d %d%n",i_s++,i+7,i+5); 
	out.printf("%d %d %d%n",i_s++,i+7,i+6); 


	out.printf("#4 <# of holes>%n");
	out.printf("0%n");
	out.printf("#5 <# of regional attributes and/or area constraints> used with -A switch%n");
	int Nregions_background=3;
	Nregions = Nz*Ny;                 // inside inversion grid
	Nregions += Nregions_background;   // from background
	out.printf("%d%n",Nregions);
	out.printf("#6 <region #> <x> <y>  <attribute> <maximum area>%n");
	for (k=0,i_s=1; k<Nz; k++)
	  {
		for (j=0; j<Ny; j++,i_s++)
		  {
			out.printf("%d %15.8g %15.8g %15.8g -1%n",i_s,(yG[j]+yG[j+1])/2.0, (zG[k]+zG[k+1])/2.0 + sea_thick, pow(10,lr[k][j]));
		  }
	  }

	// Add background
	out.printf("%d %15.8g %15.8g %15.8g -1%n",i_s++,LEFT_EDGE_Y+10.0, AIR_TOP+1.0, 1e12);       // air
	out.printf("%d %15.8g %15.8g %15.8g -1%n",i_s++,LEFT_EDGE_Y+10.0, Z_BASE-1.0, 1.0);         // token shale
	out.printf("%d %15.8g %15.8g %15.8g -1%n",i_s++,LEFT_EDGE_Y+10.0, thickf[0]-1.0, rho[0]);   // sea

	out.close();
	EH.printf("Wrote %s%n",filename);
	EH.printf("For MARE2D, suggest preparing model via:%n");
	EH.printf("triangle -IpACj %s; triangle -q27paACj %s%n",filename,filename);
  }

  /*
	Write files required to drive Chester Weiss' fdm3d f90 code for modelling
  */
 void writeFDM3Dfiles()
  {	
	int i,ii,j,jj,k,kk,NH,NV,jL,jR,kU,kL;
	double S,zC,yMin,yMax,xMin,xMax,ZMAX,ZMIN,A,Acell;
	double zTmax,zTmin,zSeaL,zSeaR,zt,yL=0,yR=0,zL=0,zR=0;

	double rho_pad=1.0;

	Spline Sp = null;
	PrintWriter out;
	String filename;

	filename = "fdm3d.mesh";
	try 
	  {
		out = new PrintWriter(new BufferedWriter(new FileWriter(filename)));
	  } 
	catch (IOException ioe) 
	  {
		throw new RuntimeException("couldn't open " + filename+" for output");
	  }

	// bury inversion model in middle of domain with 1/3 padding either side
	S=yG[Ny]-yG[0];
	yMin=yG[0]-S;
	yMax=yG[Ny]+S;
	xMin=yMin;
	xMax=yMax;

	NH = (int)(3.1*Ny); //6
	NV = (int)(3.1*Nz); //6

	double[] x = new double[NH];
	double[] y = new double[NH];
	double[] z = new double[NV];
	double[][][] sig = new double[NV-1][NH-1][NH-1]; // initialises to zero


	EH.printf("Remapping to FDM grid...%n");

	// Spline for seafloor, spanning modelling region
	Sp = new Spline(yG,zSea,yG.length,0,0,EH); // natural spline (zero curvature)	

	// Points for polygons used in area computations for regridding
	Point2D[] rBox = new Point2D[4];
	Point2D[] fBox = new Point2D[4];
	for(i=0;i<4;i++) {rBox[i] = new Point2D.Double(); fBox[i] = new Point2D.Double();}


	// set up Y grid: 1/3 padding either side of inverted model
	S=(yMax-yMin)/(NH-1);
	for(i=0;i<NH;i++) y[i]=yMin+i*S; 
	ArrayUtils.copy(y,x);

	// compute deepest bathymetry
	S = -Double.MAX_VALUE;
	for(i=0;i<Ny;i++) S=max(S,zSea[i]);

	// set up Z grid. At least 3km sea
	ZMIN=-3000;
	ZMAX = max(4000,S+zG[Nz]+1.0);
	for(i=0;i<NV;i++) z[i]=ZMIN+i*(ZMAX-ZMIN)/(NV-1); 

	// raster scan to fill sea cells, mudline-intersection cells, and boundary padding cells
	for(jj=0;jj<NH-1;jj++)
	  {
		// sea bottom depth zSeaL,zSeaR at edges of column jj of gridblocks
		if (y[jj] < yG[0]) zSeaL = zSea[0];
		else if (y[jj] > yG[Ny]) zSeaL = zSea[Ny];
		else zSeaL = Sp.splint(y[jj],true);
		if (y[jj+1] < yG[0]) zSeaR = zSea[0];
		else if (y[jj+1] > yG[Ny]) zSeaR = zSea[Ny];
		else zSeaR = Sp.splint(y[jj+1],true);
		// sequence of pure-seawater blocks
		for(kk=0;kk<NV-1;kk++)
		  {
			if(z[kk+1]>zSeaL || z[kk+1]>zSeaR) break; // gridblock intersects sea
			sig[kk][jj][0] = rho_sea;                 // a pure-sea block
		  }
		boolean overModel = (y[jj]>yG[0] && y[jj+1]<=yG[Ny]);
		if (!overModel)
		  {
			if (y[jj] < yG[0])
			  {
				yL=y[jj];
				zL=zSea[0];
			  }
			else
			  {
				yL=yG[Ny];
				zL=zSea[Ny];
			  }
			if (y[jj+1] > yG[Ny])
			  {
				yR = y[jj+1];
				zR = zSea[Ny];
			  }
			else
			  {
				yR = yG[0];
				zR=zSea[0];
			  }
		  }
		// sequence of gridblocks kk that overlap sea-bottom
		for(;kk<NV-1;kk++)
		  {
			if(z[kk]>zSeaL && z[kk]>zSeaR) break; // gridblock completely subsea. exit
			// (1) seawater contribution
			zt = min(min(zSeaL,zSeaR),z[kk]);
			// trapezoid from top of block down to mudline
			rBox[0].setLocation(y[jj],zt);
			rBox[1].setLocation(y[jj+1],zt);
			rBox[2].setLocation(y[jj+1],zSeaR);
			rBox[3].setLocation(y[jj],zSeaL);
			fBox[0].setLocation(y[jj],z[kk]);
			fBox[1].setLocation(y[jj+1],z[kk]);
			fBox[2].setLocation(y[jj+1],z[kk+1]);
			fBox[3].setLocation(y[jj],z[kk+1]);
			A = PolygonIntersect.intersectionArea(rBox,fBox);
			Acell = (y[jj+1]-y[jj])*(z[kk+1]-z[kk]);
			S = A/Acell;
			// resistivity average contribution from sea
			sig[kk][jj][0] += S*rho_sea;

			// (2) rock-padding contribution
			if (overModel) continue;
			// edges
			zt = max(max(zL,zR),z[kk+1]);
			// trapezoid from mudline to block-bottom
			rBox[0].setLocation(yL,zL);
			rBox[1].setLocation(yR,zR);
			rBox[2].setLocation(yR,zt);
			rBox[3].setLocation(yL,zt);
			A = PolygonIntersect.intersectionArea(rBox,fBox);
			S = A/Acell;
			// resistivity average contribution from sea
			sig[kk][jj][0] += S*rho_pad;
		  }

		// edge subsea padding cells
		// edge of inversion model intersections
		for(;kk<NV-1;kk++) 
		  {
			S=1.0;
			if (y[jj]<=yG[0] && y[jj+1]>yG[0]) S=(yG[0]-y[jj])/(y[jj+1]-y[jj]);
			else if (y[jj]<=yG[Ny] && y[jj+1]>yG[Ny]) S=(y[jj+1]-yG[Ny])/(y[jj+1]-y[jj]);
				
			sig[kk][jj][0] += S*rho_pad;
		  }
	  }
	// subsea cells that intersect inversion model
	for(j=0,jL=0;j<Ny;j++)
	  {
		// find bounding range of FD grid simulation columns: only blocks jL<=j<=jR can intersect
		for(;y[jL]<=yG[j];jL++){};
		jL--;
		for(jR=jL;y[jR]<yG[j+1];jR++){};
		jR--;
		for(k=0,kU=0;k<Nz;k++)
		  {
			// grid cell has bounds yG[j],yG[j+1]
			// and (shallowest) min(zG[k]+zSea[j],zG[k]+zSea[j+1])
			// (deepest) max((zG[k+1]+zSea[j],zG[k+1]+zSea[j+1])
			// parallelogram of inversion grid cell
			rBox[0].setLocation(yG[j],zG[k]+zSea[j]);
			rBox[1].setLocation(yG[j+1],zG[k]+zSea[j+1]);
			rBox[2].setLocation(yG[j+1],zG[k+1]+zSea[j+1]);
			rBox[3].setLocation(yG[j],zG[k+1]+zSea[j]);
			zTmin=min(zG[k]+zSea[j],zG[k]+zSea[j+1]);
			zTmax=max(zG[k+1]+zSea[j],zG[k+1]+zSea[j+1]);
			for(;z[kU]<=zTmin;kU++){};
			kU--;
			for(kL=kU;z[kL]<zTmax;kL++){};
			kL--;

			if (false)
			  {
				// Debugging Graphics dump: also if(j%5==0 && k%10==0)
				EH.printf("GG #m=1,S=0%n");
				EH.printf("GG %g %g%n",rBox[0].getX(),rBox[0].getY());
				EH.printf("GG %g %g%n",rBox[1].getX(),rBox[1].getY());
				EH.printf("GG %g %g%n",rBox[2].getX(),rBox[2].getY());
				EH.printf("GG %g %g%n",rBox[3].getX(),rBox[3].getY());
				EH.printf("GG %g %g%n",rBox[0].getX(),rBox[0].getY());
				EH.printf("GG #m=-2,S=1%n");
				for(jj=jL;jj<=jR+1;jj++)
				  {
					for(kk=kU;kk<=kL+1;kk++)
					  {
						EH.printf("GG %g %g%n",y[jj],z[kk]);
					  }
				  }
			  }
			// Polygon intersection area
			for(jj=jL;jj<=jR;jj++)
			  {
				for(kk=kU;kk<=kL;kk++)
				  {			
					Acell = (y[jj+1]-y[jj])*(z[kk+1]-z[kk]);
					fBox[0].setLocation(y[jj],z[kk]);
					fBox[1].setLocation(y[jj+1],z[kk]);
					fBox[2].setLocation(y[jj+1],z[kk+1]);
					fBox[3].setLocation(y[jj],z[kk+1]);
					A = PolygonIntersect.intersectionArea(rBox,fBox);
					S = A/Acell;
					double res = pow(10,lr[k][j]); 
					// fill first plane (resistivity average)
					sig[kk][jj][0] += S*res;
				  }
			  }
			// region *underneath* model with padding
			if (k==(Nz-1))
			  {
				for(jj=jL;jj<=jR;jj++)
				  {
					for(kk=kL+1;kk<NV-1;kk++) sig[kk][jj][0] = rho_pad;
				  }
			  }
		  }
	  }
	// infill all other planes, take res->sig
	for(kk=0;kk<NV-1;kk++)
	  {
		for(jj=0;jj<NH-1;jj++)
		  {
			double s = 1.0/sig[kk][jj][0];
			for (ii=1;ii<NH-1;ii++) sig[kk][jj][ii] = s;
			sig[kk][jj][0] = s;
		  }
	  }
	  
	if (false)
	  {
		//  Populate the cells of the grid with some conductivity value.
		//  Here, x direction will be strike, so variation is only in y,z
		for(k=0,kk=-Nz; k<NV-1; k++,kk++)
		  {
			zC = (z[k]+z[k+1])/2.0;
			//boolean inSea = (zC<1000 && zC>=0);	
			boolean inSea = (zC<0);	
			// boolean inAir = (zC<0);
			for(j=0,jj=-Ny; j<NH-1; j++,jj++)
			  {
				for(i=0,ii=-Ny; i<NH-1; i++,ii++)
				  {
					boolean inMod = ((kk>=0) && (kk<Nz) && (jj>=0) && (jj<Ny));
					if (inSea) 
					  {
						S = 1.0/rho_sea;
					  }
					else 
					  {
						S = inMod ? pow(10,-lr[kk][jj]) : 1.0; 
					  }
					sig[k][j][i] = S;
				  }
			  }
		  }
	  }

	//  Write it out
	out.printf("%d %d %d%n%n", x.length,y.length,z.length);
	for(i=0;i<x.length;i++) {out.printf("%12.4f ",x[i]);}
	out.printf("%n%n");
	for(i=0;i<y.length;i++) {out.printf("%12.4f ",y[i]);}
	out.printf("%n%n");
	for(i=0;i<z.length;i++) {out.printf("%12.4f ",z[i]);}
	out.printf("%n%n");
	for(k=0,ii=0;k<NV-1;k++)
	  {
		for(j=0;j<NH-1;j++)
		  {
			for(i=0;i<NH-1;i++,ii++)
			  {
				out.printf("%12.4f ",sig[k][j][i]);
			  }
			out.printf("%n");
		  }
	  }
	out.close();
	EH.printf("Wrote fdm3d mesh file %s%n",filename);

	// Write ascii cube for viewing
	filename = "fdm3d_prop_cube_only.txt";
	try 
	  {
		out = new PrintWriter(new BufferedWriter(new FileWriter(filename)));
	  } 
	catch (IOException ioe) 
	  {
		throw new RuntimeException("couldn't open " + filename+" for output");
	  }
	for(k=0,ii=0;k<NV-1;k++)
	  {
		for(j=0;j<NH-1;j++)
		  {
			for(i=0;i<NH-1;i++,ii++) out.printf("%12.4g%n",sig[k][j][i]);
		  }
	  }
	out.close();
	EH.printf("Wrote fdm3d prop_cube file %s: try:  cat %s | a2b n1=1| trip n1=%d n2=%d n3=%d%n",filename,filename,(NH-1),(NH-1),(NV-1));

	// Write ascii Xsection for viewing
	filename = "fdm3d_prop_Xsection_only.txt";
	try 
	  {
		out = new PrintWriter(new BufferedWriter(new FileWriter(filename)));
	  } 
	catch (IOException ioe) 
	  {
		throw new RuntimeException("couldn't open " + filename+" for output");
	  }
	for(k=0;k<NV-1;k++)
	  {
		for(j=0;j<NH-1;j++) out.printf("%d %d %12.4g%n",k,j,sig[k][j][0]);
	  }
	out.close();
	EH.printf("Wrote 3-col Xsection file %s%n",filename);

	// Write parameter file
	filename = "fdm3d.param";
	try 
	  {
		out = new PrintWriter(new BufferedWriter(new FileWriter(filename)));
	  } 
	catch (IOException ioe) 
	  {
		throw new RuntimeException("couldn't open " + filename+" for output");
	  }
	String s = String.format(
							 "2            Gaussian Quadrature Order%n"+
							 "2000         Maximum number of QMR iterations%n"+
							 "2.d-14       Target misfit reduction%n"+
							 "%f           Conductivity for UNIFORM reference model [S/m]%n"+
							 "N            Dump the complete solution for later post-processing (Y/N)%n"+
							 "JAC          QMR preconditioner: Low Induction number (LIN) or Jacobi (JAC)%n"+
							 "PCCG         Interative solver for LIN preconditioner: conjugate gradients (PCCG) or minres (MRES)%n"+
							 "1000          Maximum number of iterations in the LIN solver%n"+
							 "1.d-3        Target error reduction in the LIN solver%n"+
							 "1.d00        Conductivity threshold for AIR region [S/m]%n"+
							 "UNIFORM      Type of reference model (LAYERED/UNIFORM)%n"+
							 "CS           type of calculation (CS=controlled source or MT=magnetotelluric)%n"+
							 " < --- define input stack for 1D layered reference model  --- >%n"+
							 "%f  1000.d0    Conductivity, depth of water column [S/m] [m]%n"+
							 "2                  Number of Earth Layers, including terminal halfspace%n"+
							 "0.d0   1000.d0     log10 conductivity, basal depth for top layer [log10 S/m] [m]%n"+
							 "0.d0               log10 conductivity of terminal halfspace  [log10 S/m]%n"+
							 "KONG61              Methods for solving Hankel Transforms (CHAVE/KONG61/KONG121/KONG241)%n",
							 1.0/rho_sea,1.0/rho_sea);
	out.printf(s);
	out.close();
	EH.printf("Wrote %s%n",filename);
  
	// Write txrx (transmitter-receiver file(s)
	filename = "fdm3d.txrx";
	int NR=20;     // N recievers is 2NR+1
	double freq,yt,yr,theight;

	freq=0.75;
	yt=30000.0;
	theight=30;
	try 
	  {
		out = new PrintWriter(new BufferedWriter(new FileWriter(filename)));
	  } 
	catch (IOException ioe) 
	  {
		throw new RuntimeException("couldn't open " + filename+" for output");
	  }
	out.printf("1                         : Number of Forward Evaluations%n");
	out.printf("%10f                      : Frequency [Hz]%n",freq);
	out.printf("------------------------------------------------------------------------%n");
	out.printf("                                                Source Configuration   1%n");
	out.printf("------------------------------------------------------------------------%n");
	out.printf("1                               : Number of sources, ns%n");
	if (yt < yG[0]) zC = zSea[0];
	else if (yt > yG[Ny]) zC = zSea[Ny];
	else zC = Sp.splint(yt,false);
	zC -= theight;
	out.printf("00.0 %8f %8f 90.0 90.0  1 E : Source (x,y,z) [m], (theta,phi) [deg], moment, type(E/M)%n",yt,zC);
	out.printf("%n");
	out.printf("%d                          : Number of receivers, nr%n",2*NR+1);
	for(i=-NR;i<=NR;i++)
	  {
		yr = yt+i*1000.0;
		if (yr < yG[0]) zC = zSea[0];
		else if (yr > yG[Ny]) zC = zSea[Ny];
		else zC = Sp.splint(yr,false);
		zC -= 0.01; // just above "seafloor"
		out.printf("0 %10g %10g%n",yr,zC); //0 20000.0 -0.01
	  }
	out.close();
	EH.printf("Wrote %s%n",filename);
  }

  int unrolledDataIndex(int p,int q,int i_freq,int type)
  {
	  
	  /* as per
	   for (p=0,i_y=0; p<nT; p++)
	   {
	   for(q=0; q<nR; q++)
	   {
	   for (i=0,i_d=0; i<nFreqs; i++)
	   {
	   for (type=0; type<typeMax; type++,i_d++,i_y++) 
	   {
	   // so data is indexed [p][q][i][type] 
	   Yv[i_y] = ....
	*/
	  return type + (i_freq  + (q + p * nR ) * nFreqs ) * typeMax;
  }
	
 void updateModelPlot()
  {
	repaint();  
  }


  void setWaterDepth()
  {
	sea_depth = 1000;
  }

  /*
  void forwardModelExample(float[] pm)
  {
	int i,j,k,np_eff=0,iA,pass;
	boolean aboveAnom;
	double u=0,dY,th,sinth,offset=0,t_last;
	float dZ,dZbot;
	double[] subseathicknesses;
	float[] pm_eff=null, thickf_eff=null,rho_eff=null;
	float ANOM_THICK=50.0f;

	// random layers
	for(i=0;i<nlayer;i++)
	  { 
		pm[i] = 0f; //(float)(Math.random()*.1);
	  }
	// pm[5]=1.6f;
	//Util.writeGDBJavaScript();
	//Util.getStdinUserPrompt();  



	// pull out anomaly params
	float logRho_anom = pm[nlayer];
	float z_top_anom = pm[nlayer+1];
	float yR_anom = pm[nlayer+2];
	float yL_anom = pm[nlayer+3];


	// form effective model
	float z_bot_anom = ANOM_THICK + z_top_anom;
	for (pass=0,k=0;pass<2;pass++)
	  {
		// pass=0: counting # effective layers we need
		// pass=1: allocate & stuff
		if (pass==1)
		  {
			np_eff = k;
			pm_eff = new float[np_eff];  // model size for fwd calculation
			thickf_eff = new float[np_eff+1];
			rho_eff = new float[np_eff+1];
			thickf_eff[0]  = thickf[0]; //sea
			rho_eff[0] = (float)rho_sea;
		  }
		aboveAnom = true;
		for (i=0,k=0,dZ=0.0f; i<nlayer; i++) 
		  {
			dZbot = dZ+thickf[i+1];
			if (aboveAnom)
			  {
				if (pass==1)
				  {
					pm_eff[k]=pm[i];
					thickf_eff[k+1] = thickf[i+1];
					if (z_top_anom <= dZbot)
					  {
						// remember these for last layer before anomaly
						thickf_eff[k+1] = z_top_anom - dZ;
						t_last = thickf_eff[k+1];
						iA = k;
					  }
				  }
				k++;
			  }
			else if (z_bot_anom < dZbot)
			  {
				if (pass==1)
				  {
					pm_eff[k]=pm[i];
					thickf_eff[k+1] = (z_bot_anom < dZ) ? thickf[i+1] : (dZbot - z_bot_anom);
				  }
				k++;
			  }
			if (z_top_anom>dZ && z_top_anom<=dZbot)
			  {
				// add in anomaly layer
				if (pass==1) 
				  {
					pm_eff[k]=logRho_anom;
					thickf_eff[k+1] = ANOM_THICK;
				  }
				k++;
				aboveAnom = false;  // flag to mark 'seeking layers underneath..'
				if (z_bot_anom < dZbot)
				  {
					// add lower half of layer we're in
					if (pass==1) 
					  {
						pm_eff[k] = pm[i];
						thickf_eff[k+1] = dZbot - z_bot_anom;
					  }
					k++;
				  }
			  }
			dZ = dZbot;
		  }		
	  }

	int[] iff_eff = new int[np_eff];
	for (i=0;i<np_eff;i++) iff_eff[i]=i+1;


	if (//true)
	  {
		// plot layers & models to stdout
		// background
		for (i=0,dZ=0;i<nlayer;i++)
		  {
			EH.printf("0 %g%n1 %g%n%n",dZ,dZ);
			dZ+=thickf[i+1];
		  }
		// anom layer
		EH.printf("1 %g%n1.9 %g%n%n",z_top_anom,z_top_anom);
		EH.printf("1 %g%n1.9 %g%n%n",z_bot_anom,z_bot_anom);
		// comp model
		for (i=0,dZ=0;i<np_eff;i++)
		  {
			EH.printf("2 %g%n3 %g%n%n",dZ,dZ);
			dZ+=thickf_eff[i+1];
		  }
	  }



	// compute model!

	ScrippsLegacyModelInterface.setSimpleModelPointers(np_eff,np_eff, thickf_eff,rho,iff_eff);
	ScrippsLegacyModelInterface.formod(np_eff,nd,pm_eff,dp.elements,dm,d);
	ScrippsLegacyModelInterface.releaseSimpleModelPointers(thickf_eff,rho_eff,iff_eff);

	// ray trace for fields off the anomaly
	subseathicknesses = new double[np_eff];
	for(i=0;i<np_eff; i++) subseathicknesses[i] = (double)thickf_eff[i+1];

	// refractive indices of background model, relative to uppermost subsea layer
	double[] xi = new double[np_eff];
	for(i=0;i<np_eff; i++) xi[i] = pow(10,(-pm_eff[0]+pm_eff[i])/2.0);

	// survey shoot
	double yT,yL,yR;
	iA=3;     // FIXME from current model
	yL=0;     // FIXME from current model
	yR=1000;   // FIXME from current model
	t_last=0; // FIXME from current model

	for (i=0;i<nd;i++)
	  {
		SortableEMdata em = data_list[i];
		if (yL <= em.yT && em.yT <= yR)
		  {
			// transmitter over anom
			if (em.yR > yR) offset = em.yR-yR;
			else if (em.yR < yL) offset = yL-em.yR;
			else offset=0;
			u = solveRayTraceProblem(offset,subseathicknesses,xi,t_last,iA);
		  }
		else
		  {
			// Incomplete............
		  }
		// get intermediate points: shoot up from below
		for (j=0,dY=0,dZ=0; j<=iA; j++)
		  {
			EH.printf("%g %g%n",offset-dY,-dZ);
			sinth = xi[j]*u;
			th = (j<iA) ? subseathicknesses[j] : t_last;
			dY += th * sinth/sqrt(1-sqr(sinth));  // dZ * tan_th
			dZ += th;
		  }
		EH.printf("%g %g%n",offset-dY,-dZ);
		EH.printf("%n");
	  }
	



	plotResponse();

  }
*/

  /*
  void compute1Dcameo()
  {
	int i,j,k;
	float x; 
	int nFreqs=1;
	float Xmax=15000,Xmin=1000,dX=500;

	int nPerFreq = (int)((Xmax-Xmin)/dX+0.5);

	int nd = nFreqs*nPerFreq;

	float[] d = new float[nd];
	float[] dm = new float[nd];
	float[] freqs = new float[nd];
    dp = new DenseFloatMatrix2D(6,nd);   

	nlayer = 8;
	np = nlayer;
	float[] pm = new float[np];
	int[] iff = new int[np];

	float[] thickf = new float[nlayer+1];
	float[] rho = new float[nlayer+1];
	float[] ipen1 = new float[nlayer+1];
	float[] ipen2 = new float[nlayer+1];


	thickf[0]=1000; // sea
	for(i=1;i<=nlayer;i++) 
	  {
		thickf[i]=3000f/nlayer;
	  }

	for (i=0;i<np;i++) iff[i]=i+1;

	// sea water
	rho[0]=(float)rho_sea;

	for (i=0,k=0;i<nFreqs;i++)
	  {
		float f = 0.25f+i*0.5f;
		for(j=0;j<nPerFreq;j++,k++)
		  {
			x = Xmin+j*dX;
			dp.setQuick(0,k,2);     // type 1=|E|, 5=log10|Ey|, 2 =phase
			dp.setQuick(1,k,x);     // range
			dp.setQuick(2,k,f);     // freq.
			dp.setQuick(5,k,30.0f); // trans. height.
		  }
	  }

	// typical model
	//pm[0]=0;
	//pm[1]=2.0f;
	//pm[2]=0;

	// random layers
	for(i=0;i<nlayer;i++)
	  {
		pm[i] = (float)(Math.random()*.7+1);
	  }
	// ray trace skeleton
	double u,dY,dZ,th,sinth;
	double[] subseathicknesses = new double[nlayer];
	double[] xi = new double[nlayer];
	for(i=0;i<nlayer; i++) 
	  {
		subseathicknesses[i] = thickf[i+1];
	  }
	// refractive indices
	for(i=0;i<nlayer; i++) xi[i] = pow(10,(-pm[0]+pm[i])/2.0);

	double t_last = subseathicknesses[nlayer-1];
	int iA=nlayer-1;
	// survey shoot
	for (i=0;i<10000;i+=1000)
	  {
		double offset=i;
		u = solveRayTraceProblem(offset,subseathicknesses,xi,t_last,iA);
		// get intermediate points: shoot up from below
		for (j=0,dY=0,dZ=0; j<=iA; j++)
		  {
			EH.printf("%g %g%n",offset-dY,-dZ);
			sinth = xi[j]*u;
			th = (j<iA) ? subseathicknesses[j] : t_last;
			dY += th * sinth/sqrt(1-sqr(sinth));  // dZ * tan_th
			dZ += th;
		  }
		EH.printf("%g %g%n",offset-dY,-dZ);
		EH.printf("%n");
	  }
	return;

  }
*/

  // assemble effective 1D data set from 2D model
  void makeDataSet()
  {
	int i,j,k,c;
	double f,dy,Ey,phase;
	SortableEMdata em;


	nd = NusableMAREfields;

	d = new float[nd];
	dm = new float[nd];
	lookupMARE_recY = new double[nd];
	lookupMARE_transY = new double[nd];

	dp = new DenseFloatMatrix2D(6,nd);   

	// FIXME: ought to sort for common trans-receiver offset here (speed)
	data_list = new SortableEMdata[nd];


	for (i=0,c=0; i<MAREfields.Nf;i++)
	  {
		f = MAREfields.frequencies[i];
		for (j=0;j<MAREfields.Nt;j++)
		  {
			for (k=0;k<MAREfields.Nr;k++) 
			  {
				if (usableMAREfields[i][j][k]) 
				  {
					Ey = hypot(MAREfields.Ey_re[i][j][k],MAREfields.Ey_im[i][j][k]);
					phase = atan2(MAREfields.Ey_re[i][j][k],MAREfields.Ey_im[i][j][k]);
					phase *= 180.0/PI;
					dy  = abs((MAREfields.Yr[k] - MAREfields.Yt[j]));

					// form data set
					em = new SortableEMdata();
					em.f = f;
					em.Ey = (float)Ey;
					em.phase = (float)phase;
					em.i_f =i;
					em.i_T =j;
					em.i_R =k;
					em.dy = dy;
					em.yR = MAREfields.Yr[k];
					em.yT = MAREfields.Yt[j];
					data_list[c] = em;					
					c++;
				  }
			  }
		  }
	  }
	// sort by ranges
	Arrays.sort(data_list);
	// Now form seafloor friendly arrays
	for(c=0;c<nd;c++)
	  {
		em = data_list[c];
		// data
		// d[c] = em.phase;
		d[c] = em.Ey;
		lookupMARE_transY[c] = em.yT;
		lookupMARE_recY[c] = em.yR;
		
		// and accoutrements
		dp.setQuick(0,c,1);        // type 1=|E|, 2 =phase
		dp.setQuick(1,c,(float)em.dy);    // range
		dp.setQuick(2,c,(float)em.f);     // freq.
		dp.setQuick(5,c,30.0f);    // trans. height.	
	  }	
  }

  void readMAREfile(String filename)
  {
	MAREfields = new MARE2DFields();

	if (!MAREfields.readMARE2Dfile(filename,1))
	  {
		EH.die_err("Couldn't read MARE file "+filename);
	  }
  }

  void readGenCSEMfile(String filename)
  {
	int j;
	BufferedReader in=null;
	String s;
	String[] sa;
	
	try
	  {
		in = new BufferedReader(new FileReader(filename));
	  }
	catch (Exception e) 
	  {
		EH.die_err("Can't open file "+filename); 
	  }
	try
	  {
		Genfields = new GenFields();
		Genfields.minS = Float.MAX_VALUE;
		Genfields.maxS = -Float.MAX_VALUE;
		Genfields.data = new ArrayList<GenData>();

		j=0; // line 
		while ((s = in.readLine()) != null)
		  {
			j++;
			s = s.trim();
			if (s.startsWith("#")) 
			  {
				if (s.startsWith("#rho_sea"))
				  {
					sa = s.split("\\s+");     // split just at white space
					if (sa.length==2) Genfields.rho_sea = Float.parseFloat(sa[1]); 
				  } 
				continue;
			  }
			sa = s.split("\\s+");     // split just at white space
			if (sa.length == 16)
			  {
				GenData D = new GenData();
				try
				  {
					D.type = Integer.parseInt(sa[0]);
					D.V = Float.parseFloat(sa[1]);
					D.dV = Float.parseFloat(sa[2]);
					D.f = Float.parseFloat(sa[4]);
					D.az = Float.parseFloat(sa[5]);
					D.theight = Float.parseFloat(sa[7]);
					D.Ts = Float.parseFloat(sa[12]);
					D.Rs = Float.parseFloat(sa[13]);
					D.Tz = Float.parseFloat(sa[14]);
					D.Rz = Float.parseFloat(sa[15]);
					Genfields.minS = min(Genfields.minS,min(D.Ts,D.Rs));
					Genfields.maxS = max(Genfields.maxS,max(D.Ts,D.Rs));
				  }
				catch (NumberFormatException e)
				  {
					EH.die_err("Line "+j+" of file " + filename+": "+s+", has non-numbers");
				  }
				if (D.type==1 || D.type==5) Genfields.data.add(D);
			  }
			else 
			  {
				EH.die_err(filename+", line "+s+" not 14 numbers");
			  }
		  }
		in.close();
		if (verbosity > 0) EH.warn("read "+filename);
		Genfields.data.trimToSize();
	  }
	catch (Exception e) 
	  {
		EH.die_err("Can't close file "+filename);
	  }
	if (Genfields.data.size()==0) EH.die_err("No usable data in "+filename);
  }
  
  /*
	Take regular T-R data generated by MARE2D and assemble a GenFields inline data set
	usable by the c anisotropic kernel
  */
  void makeGenDataFromMAREFields()
  {
	int i,j,p,q;
	double zt,zf,zr,ampEy,u,ampFracErr,y,e,lf;
	double EY_FLOOR,FRAC_ERROR;

	Genfields = new GenFields();
	Genfields.minS = Float.MAX_VALUE;
	Genfields.maxS = -Float.MAX_VALUE;
	Genfields.data = new ArrayList<GenData>();

	// safe-extrapolated interpolation of seafloor from receivers
	LinearInterpolation LS = new LinearInterpolation(MAREfields.Yr,MAREfields.Zr,MAREfields.Nr,EH,true);

	EY_FLOOR=1e-15;
	lf = log10(EY_FLOOR);

	FRAC_ERROR = 0.1; // 10%. |Ey| errors set as FRAC_ERROR x |Ey|
	nFreqs = MAREfields.frequencies.length;
	nT = MAREfields.Nt;
	nR = MAREfields.Nr;
	for (i=0,j=0; i<nFreqs; i++)
	  {
		float f = (float)MAREfields.frequencies[i];
		for (p=0;p<nT;p++)
		  {
			// Tx depth
			zt = MAREfields.Zt[p];
			// seafloor depth at Tx
			zf = LS.interpolate(MAREfields.Yt[p],p!=0);
			if (zf<zt) EH.die_err("Transmitter below linearly interpolated seafloor????. FIXME bug!");
			for(q=0;q<nR;q++,j++)
			  {		
				//if (j%3!=0) continue;		// Cheapo way to decimate data
				// |Ey|
				ampEy = hypot(MAREfields.Ey_re[i][p][q],MAREfields.Ey_im[i][p][q]);
				if(ampEy <EY_FLOOR) continue;   // A lot of MARE2D data is numerical noise below EY_FLOOR

				// distance Tx-Rx
				y  = abs((MAREfields.Yr[q] - MAREfields.Yt[p]));
				u = uselog10EyDataType ? log10(ampEy) : ampEy;
				// error 10% amplitude, 20degress phase
				ampFracErr = (y>500) ? FRAC_ERROR : 2.0;   // near offsets usually quite wonky
				e = uselog10EyDataType ? ((u< lf) ? 1 : 0.2) : max(EY_FLOOR,ampFracErr*u);

				GenData D = new GenData();				
				D.type = uselog10EyDataType ? 5 : 1;
				D.V = (float)u;
				D.dV = (float)e;
				D.f = f;
				D.az = 90;
				D.theight = (float)(zf-zt);
				D.Ts = (float)MAREfields.Yt[p];
				D.Rs = (float)MAREfields.Yr[q];
				D.Tz = (float)zt;
				D.Rz = (float)MAREfields.Zr[q];
				Genfields.minS = min(Genfields.minS,min(D.Ts,D.Rs));
				Genfields.maxS = max(Genfields.maxS,max(D.Ts,D.Rs));
				if (D.type==1 || D.type==5) Genfields.data.add(D);
			  }
		  }
	  }
	Genfields.data.trimToSize();
	Nd = Genfields.data.size();
  }

  void setAcquisitionFromMARE()
  {
	int p,q;
	yTrans = new float[nT];
	for (p=0;p<nT;p++) yTrans[p] = (float)MAREfields.Yt[p];

	yRec = new float[nR];
	for (q=0;q<nR;q++) yRec[q] =  (float)MAREfields.Yr[q];
  }

  void makeDataFromMAREFields()
  {
	int p,q,i,type,k,i_d;
	int typeMax = doPhase ? 2 : 1;
	double e,ampEy,EY_FLOOR,FRAC_ERROR,lf, u,y,ampFracErr;
	
	setAcquisitionFromMARE();

	// FIXME should check all trans/rec inside y range

	EY_FLOOR=1e-15;
	lf = log10(EY_FLOOR);

	FRAC_ERROR = 0.05;   // 5%. |Ey| errors set as FRAC_ERROR x |Ey|

	if (doPhase) EH.die_err("FIXME ALLOCS FOR MARE WITH PHASE ETC");
	Random RG = new Random();
	for (i=0; i<nFreqs; i++)
	  {
		for (p=0;p<nT;p++)
		  {
			for(q=0;q<nR;q++)
			  {
				// |Ey|
				ampEy = hypot(MAREfields.Ey_re[i][p][q],MAREfields.Ey_im[i][p][q]);
				ampEy *= (1.0+FRAC_ERROR*RG.nextGaussian());
				// distance Tx-Rx
				y  = abs((MAREfields.Yr[q] - MAREfields.Yt[p]));

				// index for amplitude
				i_d = unrolledDataIndex(p,q,i,0);
				u = uselog10EyDataType ? log10(ampEy) : ampEy;
				Yv_data[i_d] =u; 

				// error 10% amplitude, 20degress phase
				ampFracErr = abs(y)>500 ? FRAC_ERROR : 2.0;   // near offsets usually quite wonky
				type=0;
				if (type==0)
				  {
					e = uselog10EyDataType ? ((u< lf) ? 1 : ampFracErr) : max(EY_FLOOR,ampFracErr*u);
				  }
				else 
				  {
					// phase 
					e=20;
				  }
				// e=1e50; // FIXME
				sigYv[i_d] = e;
			  }
		  }
	  }	
  }

  void makeDataFromGenFields()
  {
	int i,N;
	double ampEy,u,lf,ampFracErr,e;

	// FIXME clean up for general fields etc
	double EY_FLOOR=1e-15;
	lf = log10(EY_FLOOR);
	double FRAC_ERROR = 0.1;   // 10%. |Ey| errors set as FRAC_ERROR x |Ey|

	N = Genfields.data.size();
	EH.printf("General data size: %d%n",N);
	for(i=0;i<N;i++)
	  {
		GenData D = Genfields.data.get(i);		
		// |Ey|
		ampEy = D.V; 
		// distance Tx-Rx
		// y  = abs(D.Rs-D.Ts);
		u = uselog10EyDataType ? log10(ampEy) : ampEy;
		Yv_data[i] =u; 
		//ampFracErr = abs(D.dV/D.V);
		//e = uselog10EyDataType ? ((u < lf) ? 1 : ampFracErr) : max(EY_FLOOR,ampFracErr*u);

		sigYv[i] = D.dV;
	  }	
  }

  /**
	 Distort function to stretch for triangulation
	 makes bigger triangles deeper down etc. Requires
	 model depths in m (500m is a good scaling length)
	 This functions are a log stretch & its inverse, where 
	 z=1000m maps to 1000m
	 z=0 maps to 0

	 z' = Zdist(z,true) maps z to a depth z' where we conduct triangulation: deeper triangles are bigger
	 z = Zdist(z',false) recovers true depth of triangle corners after triangulation
 */
  final double Zdist(double z,boolean forward)
  {
	double Zscale=100;  // maps lateral <-> vertical to about same scale
	double A =2095.9, B = -5656.78;
	double zlength = 500;  // about seawater screening length
	// these functions are a log stretch & its inverse, where 
	// z=1000m maps to 1000m
	// z=0 maps to 0
	// before the Zscale stretch to space where corr. lengths are about isotropic
	if (forward) 
	  return Zscale*(A*log10(zlength+z)+B);
	else 
	  return pow(10,(z/Zscale -B)/A)-zlength;
  }


  void setModellingGeom()
  {
	// Here, get a new triangulation which suits Tx-Rx layout, plus
	// model elements in Model

	int iX,iY;
	double x1,x2,y1,y2,x=0,z=0,w,u,max_depth_tri;
	//float Ymin,Ymax;
	int i,j,k,k0,Ns,N,Nv;	
	int Nregions,Nsegments,Nvertices;
	
	Point2D.Double q;
	Point p1,p2;
	PrintWriter out;
	String pfilename;
	boolean noComments = true; // Needed by MARE2EM

	dYgrid = Genfields.maxS - Genfields.minS;
	Ymin = (float)(Genfields.minS-modelMarginFrac*dYgrid);  // left edge 10% to left of leftmost T,R
	Ymax = (float)(Genfields.maxS+modelMarginFrac*dYgrid);  // right edge 10% to left of rightmost T,R

	// finding deepest 1D model we'll encounter
	max_depth_tri = Zdist(max_depth,true);
	for (i=0; i<Nd; i++)
	  {
		GenData D = Genfields.data.get(i);
		max_depth_tri = max(max_depth_tri, Zdist(D.seathick_CMP + max_depth,true));
	  }


	String polyfilename_root="model";

	pfilename = polyfilename_root+".poly";
	try 
	  {
		out = new PrintWriter(new BufferedWriter(new FileWriter(pfilename)));
	  } 
	catch (IOException ioe) 
	  {
		throw new RuntimeException("couldn't open " + pfilename+" for output");
	  }

	Ns = M.shapes.size();
	Model.ShapeD[] ShL = new Model.ShapeD[Ns];

	float[] xy = new float[6];

	// bounding box for model clipping
	// bound by Ymin/max, padded 10% or so from Tx-Rx instrument array span. Also sealevel and max_depth
	Rectangle2D.Float BR = new Rectangle2D.Float(Ymin,0.0f,Ymax-Ymin,(float)max_depth_tri);

	// loop on shapes
	GeneralPath P = new GeneralPath();
	for (i=0,Nv=0;i<Ns;i++)
	  {
		// True model shapes
		Model.Shape s = M.shapes.get(i);
		if(s==null) continue;
		ArrayList<Point>_V = s.V;
		N = _V.size();
		if(N==0) continue;

		// clipped versions. Area() stuff slow, but low intensity here
		ShL[i] = new Model.ShapeD();
		Model.ShapeD _S = ShL[i];
		
		Area AB = new Area(BR);
		// Assemble Path P
		P.reset();
		for(j=0,k=0;j<N;j++)
		  {
			p1 = _V.get(j);
			p2 = _V.get((j+1)%N);

			iX = p1.x;
			iY = p1.y;


			x1=M.X(iX);

			if (iY == M.Zmax) y1=max_depth_tri;
			else y1 = Zdist(M.Z(iY),true);

			if (p2.y == M.Zmax) y2=max_depth_tri;
			else y2 = Zdist(M.Z(p2.y),true);

			// first pt.
			if (k==0) P.moveTo(x1,y1); 
			else P.lineTo(x1,y1); 
			k++;
			//EH.printf("%d %g %g\n",i,x1,y1);

			// check if on edge=> add 2 new vertices off at padded edge
			boolean I = false;
			if (p1.x==M.Ymin && p2.x==M.Ymin && x1>Ymin) {I=true; x=Ymin;}
			else if (p1.x==M.Ymax && p2.x==M.Ymax && x1<Ymax) {I=true; x=Ymax;}
			if (I)
			  {
				// successive pts on bndry insert 2 new ones b/w p1 & p2
				if (k==0) 
				  P.moveTo(x,y1); 
				else 
				  P.lineTo(x,y1);
				k++;
				//EH.printf("%d %g %g\n",i,x,y1);
				P.lineTo(x,y2); 
				k++;
				//EH.printf("%d %g %g\n",i,x,y2);
			  }
		  }
		P.closePath();
		// form clipped common area
		Area AP = new Area(P);
		AP.intersect(AB);

		// loop on clipped common area to form a writable set of vertices
		PathIterator PI = AP.getPathIterator(null);
		for(;!PI.isDone();PI.next()) 
		  {
			PI.currentSegment(xy);
			q = new Point2D.Double(xy[0],xy[1]);
			//EH.printf("%d %g %g\n",i,xy[0],xy[1]);
			_S.V.add(q);
			Nv++;
		  }		  
	  }


	// Background structure
	Nvertices = Nv;
	// poly format
	if (!noComments) out.printf("#0 <# of vertices> <dimension (must be 2)>  <# of attributes> <# of boundary markers (0 or 1)>%n");
	out.printf("%d 2 0 0%n",Nvertices);
	if (!noComments) out.printf("#1 <vertex #> <x> <y>  [attributes] [boundary marker]%n");
	// vertex sequence
	Nsegments=0;
	for (i=0,k=1;i<Ns;i++)
	  {
		Model.ShapeD _S = ShL[i];
		if (_S==null) continue;
		N = _S.V.size();

		Nsegments+=N;
		for(j=0;j<N;j++,k++)
		  {
			q = _S.V.get(j);
			out.printf("%d %15.8g %15.8g%n",k,q.x,q.y);
		  }
	  }

	if (!noComments) 	out.printf("#2 <# of segments> <# of boundary markers (0 or 1)>%n");

	//	Nsegments
	out.printf("%d 0%n",Nsegments);
	for (i=0,k=1;i<Ns;i++)
	  {
		Model.ShapeD _S = ShL[i];
		if (_S==null) continue;
		N = _S.V.size();
		k0=k;
		for(j=0;j<N;j++,k++)
		  {
			q = _S.V.get(j);
			out.printf("%d %d %d%n",k ,k0+j,k0+(j+1)%N);
		  }
	  }

	if (!noComments) 	out.printf("#4 <# of holes>%n");
	out.printf("0%n");

	if (!noComments) 	out.printf("#5 <# of regional attributes and/or area constraints> used with -A switch%n");
	Nregions = Ns;
	out.printf("%d%n",Nregions);

	// Here: mark air, water as -1 to exclude from inversion triangles later on
	if (!noComments) 	out.printf("#6 <region #> <x> <y>  <attribute> <maximum area>%n");
	for (i=0;i<Ns;i++)
	  {
		Model.Shape s = M.shapes.get(i);
		if (i<2) u = -1.0;
		else u=s.res;
		out.printf("%d %15.8g %15.8g %15.8g -1%n",i+1,M.X(s.x),Zdist(M.Z(s.y),true),u);
	  }
	out.close();
	EH.printf("Wrote %s%n",pfilename);

	// System call for model triangulation
	String pfilename1 = polyfilename_root+".1.poly";

	// AREA CONSTRAINT (make user choosable???)
	int areaT=20000000; // in distorted coords
	String cmd = String.format("triangle -pACja%d %s",areaT,pfilename);

	EH.println(cmd);
	try
	  {
		Runtime rtime = Runtime.getRuntime();
		Process p = rtime.exec(cmd);
		// wait till we finish
		p.waitFor();
	  }
	catch (InterruptedException ie) 
	  {
		throw new RuntimeException("External command "+cmd+" interrupted!");
	  }
	catch (IOException e) 
	  {
		EH.warn("System triangle commands failed!");
	  }

	// Read in triangulation
	TU = new TriangleUtil();
	if (!TU.readFromEleNodeFilenamePair(pfilename1,verbosity,EH)) 
	  {
		EH.printf("FAILED to read "+pfilename1);
		System.exit(0);
	  }

	// We could plot, in distorted form,  as
	// java au.csiro.JamesGunning.CSEM.plotting.PlotTriangle %s -N --clip 0 2 ",pfilename1
	// But we'll undo the distortion and plot it as below

	// First, rescale the triangles back to unstretched coords
	double[][] _xys = TU.xys;
	for (i=0;i<_xys.length;i++) _xys[i][1] = Zdist(_xys[i][1],false);

	if (showModel)
	  {
		au.csiro.JamesGunning.CSEM.plotting.PlotTriangle PT = new au.csiro.JamesGunning.CSEM.plotting.PlotTriangle();
		PT.setTU(TU);
		PT.normalVideo = true;
		PT.minClip=-2;
		PT.maxClip=6;
		PT.plot("Inversion model triangulation");
	  }

	// Now, read triangulated file & store in useful structure
	setUpTriangulationInfo(pfilename1);
  }

  // Read inversion triangulated model & precompute large arrays of weights etc
  void setUpTriangulationInfo(String pfilename1)
  {
	int i,j,k,p;
	int nUse;
	double yL,yR,zB,zT,y,y1,y2,y3,z1,z2,z3,A,sA,sum,Acell,v,thresh;
	double[][] _xys;
	double[] _p0=null,_p1=null,_p2=null;
	double[] _values;
	Point2D[] rBox = new Point2D[4];
	Point2D[] tri = new Point2D[3];
	int[] npi=null;
	
	_xys = TU.xys;
	_values = (double[]) TU.values;

	// Count & set dimension of model
	// Also, lookup table for indexes of active triangles
	//, plus max/min triangle depth
	zMin = Double.MAX_VALUE;
	zMax = -zMin;
	int[] trActive = new int[TU.Nt];
	for (i=0,nUse=0;i<TU.Nt;i++)
	  {
		if(_values[i]>0) 
		  {
			trActive[i] = nUse;
			nUse++;
			npi = TU.nodes[i];
			// depths of corners 
			z1 = _xys[npi[0]-1][1];
			z2 = _xys[npi[1]-1][1];
			z3 = _xys[npi[2]-1][1];
		  
			// compute these while we're here				
			zMin = min(zMin,min(min(z1,z2),z3));
			zMax = max(zMax,max(max(z1,z2),z3));
		  }
	  }
	Np = nUse;

	EH.println("Computing triangle-rectangle area lookups");

	// initialise Polygons for PolygonIntersect class
	for(i=0;i<4;i++) rBox[i] = new Point2D.Double();
	for(i=0;i<3;i++) tri[i] = new Point2D.Double();

	// quick skipFilter for triangle examination

	int[] useTri = new int[TU.Nt];

	thresh=1e5;

	// Loop over data
	
	FElookups = new ArrayList[Nd][Nz];

	for (p=0; p<Nd; p++)
	  {
		GenData D = Genfields.data.get(p);
		// Transmitter p, receiver q span
		yL = min(D.Ts,D.Rs);
		yR = max(D.Ts,D.Rs);
		// setup for 1D CSEM calculation at midpoint y
		// Set y = offset
		y = max(1e-6,abs(yR-yL)); // offset must be >0		

		// precompute list of possibly usable triangles
		for (i=0,nUse=0;i<TU.Nt;i++)
		  {
			npi = TU.nodes[i];
			_p0 = _xys[npi[0]-1];
			_p1 = _xys[npi[1]-1];
			_p2 = _xys[npi[2]-1];
			if (! (((_p0[0]) < yL) && ((_p1[0]) < yL) && (_p2[0] < yL)) // triangle left of gridblock
				&& 
				! ((_p0[0] > yR) && (_p1[0] > yR) && (_p2[0] > yR))    // triangle right of gridblock
				&& 
				((_p0[1] > 0) || (_p1[1] > 0) || (_p2[1]>0)))         // at least 1 z-coord under seasurface
			  {
				useTri[nUse++]=i;
			  }
		  }

		// Go through motions of assembling midpoint model

		sea_thick = D.seathick_CMP; 

		for (k=0;k<Nz;k++)
		  {
			// set gridbox rectangle. Note zG is relative to seafloor, triangles relative to sea surface
			rBox[0].setLocation(yL,zT=(zG[k]+sea_thick));
			rBox[1].setLocation(yR,zT);
			rBox[2].setLocation(yR,zB=(zG[k+1]+sea_thick));
			rBox[3].setLocation(yL,zB);
			Acell = (zG[k+1]-zG[k])*(yR-yL);
			
			FElookups[p][k] = new ArrayList<FELookup>();
			ArrayList<FELookup> _FEpk = FElookups[p][k];

			// Sum over all areas triangle intersections with this gridblock

			// Scan over pre-marked triangles (useTri) within gridblock y projection...
			for (j=0,sA=0.0; j<nUse;j++)  
			  {
				i = useTri[j];
				npi = TU.nodes[i];
				_p0 = _xys[npi[0]-1];
				_p1 = _xys[npi[1]-1];
				_p2 = _xys[npi[2]-1];
				// corners 
				y1 = _p0[0];
				z1 = _p0[1];
				y2 = _p1[0];
				z2 = _p1[1];
				y3 = _p2[0];
				z3 = _p2[1];
					
				

				// possible early bailouts
				if ((z1 < zT) && (z2 < zT) && (z3 < zT)) continue;  // triangle above block
				if ((z1 > zB) && (z2 > zB) && (z3 > zB)) continue;  // triangle below block
							 
				// triangle  corners (relative to sea surface) are {X[i],Y[i]}, {X1[i],Y1[i]}  {X2[i],Y2[i]} and colour is TU.values[i]
				tri[0].setLocation(y1,z1);
				tri[1].setLocation(y2,z2);
				tri[2].setLocation(y3,z3);
					
				// get intersection area...
				A = PolygonIntersect.intersectionArea(rBox,tri);
				// may have winding numbers wrong, so
				A = abs(A);
				v =_values[i];
				if (A>1e-6) 
				  {
					// air, water marked as -1
					if (v >= 0) 
					  {
						// sum += (A * v);
						// save lookup to this triangle, in terms of *active index*
						_FEpk.add(new FELookup(trActive[i],A/Acell));
						sA += A;
					  }
				  }
			  }
			_FEpk.trimToSize();

			// All areas should sum to unity....
			// some rectangles sticking out into water lose a little area. Back-allocate these :-)
			if (abs( (v=sA/Acell) - 1.0) > 1e-4) 
			  {
				v = abs(v);
				for(j=_FEpk.size()-1; j>=0; j--) 
				  {
					(_FEpk.get(j).wt) /= v;
				  }
				//for(j=_FEpk.size()-1,v=0; j>=0; j--) v += _FEpk.get(j).wt;				  
				//EH.printf("Acheck %d %f %f%n",k,sA/Acell,v);
			  }
		  } // 1D layer k
	  } // point p
  	//EH.printf("Zmin Zmax in model qq %g %g %n",zMin,zMax);
  }



  // Slowish way to compute 1D effective responses by mapping triangles onto 1D models using weighted area idea
  // Best for few-triangle models (could be souped up: presort of triangles eg.)
  void readTriangleModelAndCompute()
  {
	int i,j,k,p,q,i_d,i_y,type,typeMax;
	double yL,yR,zB,zT,y,y1,y2,y3,z1,z2,z3,A,sA,sum,Acell,v,thresh;
	double[][] _xys;
	double[] _values;
	double[] lo = new double[2];
	double[] hi = new double[2];
	TriangleUtil TU=null;
	Point2D[] rBox = new Point2D[4];
	Point2D[] tri = new Point2D[3];
	int[] npi=null;
	PrintWriter out=null,outD=null;
	String filename = "MARE2DresponseVs1D_UpscaledModelErrors.txt";
	boolean dumpErrorsFile = true;
	boolean debug,doLogarithmicAverage;
	TU = new TriangleUtil();
	if (!TU.readFromEleNodeFilenamePair(triangle_filename,verbosity,EH)) 
	  {
		return;
	  }

	// bits for debugging
	debug = false;
	int debug_p=5,debug_q=6,debug_k=10; // sample gridblock to check
	String Dfilename = "DebugTriangulationCheck.txt";

	if (dumpErrorsFile)
	  {
		try 
		  {
			out = new PrintWriter(new BufferedWriter(new FileWriter(filename)));
			out.printf("#Format: transmitter_y receiver_y offset freq type |Ey|_MARE |Ey|_1D_approx-|Ey|_MARE%n");
		  } 
		catch (IOException ioe) 
		  {
			EH.warn("couldn't open " + filename+" for output");
			return;
		  }
	  }
	if (debug)
	  {
		try 
		  {
			outD = new PrintWriter(new BufferedWriter(new FileWriter(Dfilename)));
		  } 
		catch (IOException ioe) 
		  {
			EH.warn("couldn't open " + Dfilename+" for output");
			return;
		  }		
	  }
	// initialise Polygons for PolygonIntersect class
	for(i=0;i<4;i++) rBox[i] = new Point2D.Double();
	for(i=0;i<3;i++) tri[i] = new Point2D.Double();

	// quick skipFilter for triangle examination
	int nUse=0;
	int[] useTri = new int[TU.Nt];

	typeMax = doPhase ? 2 : 1;

	ScrippsLegacyModelInterface.setSimpleModelPointersNative(np, nlayer, thickf,rho,iff);

	sea_thick = (double)thickf[0];

	_xys = TU.xys;
	_values = (double[]) TU.values.clone();

	// convert to log10rho if doing logarithmicAverage...
	doLogarithmicAverage = false;

	thresh=1e5;
	if (!doLogarithmicAverage) 
	  {
		ArrayUtils.copy(TU.values,_values);
	  }
	else
	  {
		for(i=0;i<TU.Nt;i++) _values[i] = pow(10,_values[i]);	   
	  }


	for (p=0,i_y=0;p<nT;p++)
	  {
		for(q=0;q<nR;q++)
		  {
			// Transmitter p, receiver q
			if (yTrans[p] < yRec[q])
			  {
				yL = yTrans[p];
				yR = yRec[q];
			  }
			else
			  {
				yR = yTrans[p];
				yL = yRec[q];	
			  }
			// setup for 1D CSEM calculation at midpoint y
			// Set y = offset
			y = max(1e-6,abs(yTrans[p]-yRec[q])); // offset must be >0
			for (i=0,k=0; i<nFreqs; i++)
			  {
				for (type=0; type<typeMax; type++,k++) dp.setQuick(1,k,(float)y); // sets range for all types and frequencies
			  }
			// precompute usable triangles
			for (i=0,nUse=0;i<TU.Nt;i++)
			  {
				npi = TU.nodes[i];
				if (! (((_xys[npi[0]-1][0]) < yL) && ((_xys[npi[1]-1][0]) < yL) && (_xys[npi[2]-1][0] < yL)) // triangle left of gridblock
					&& 
					! ((_xys[npi[0]-1][0] > yR) && (_xys[npi[1]-1][0] > yR) && (_xys[npi[2]-1][0] > yR)))    // triangle right of gridblock
				  {
					useTri[nUse++]=i;
				  }
			  }

			// assemble midpoint model
			for (k=0;k<Nz;k++)
			  {
				// set gridbox rectangle. Note zG is relative to seafloor, triangles relative to sea surface
				rBox[0].setLocation(yL,zT=(zG[k]+sea_thick));
				rBox[1].setLocation(yR,zT);
				rBox[2].setLocation(yR,zB=(zG[k+1]+sea_thick));
				rBox[3].setLocation(yL,zB);
				Acell = (zG[k+1]-zG[k])*(yR-yL);

				if (debug && p==debug_p && q==debug_q && k==debug_k) dumpRect(outD,3, yL,yR,zT,zB);
				  
				// Sum over all areas triangle intersections with this gridblock

				// Note gross inefficiency here: most triangles don't intersect and contribute 0
				// A better algorithm would be a search only over triangles which intersect gridblock...
				//				for(i=0,sA=0.0,sum=0;i<TU.Nt;i++)

				// Or this: scan over triangles within gridblock y projection...
				for (j=0,sA=0.0,sum=0.0; j<nUse;j++)  
				  {
					i = useTri[j];
					npi = TU.nodes[i];

					// corners
					y1 = _xys[npi[0]-1][0];
					z1 = _xys[npi[0]-1][1];
					y2 = _xys[npi[1]-1][0];
					z2 = _xys[npi[1]-1][1];
					y3 = _xys[npi[2]-1][0];
					z3 = _xys[npi[2]-1][1];
					
					// possible early bailouts
					if ((z1 < zT) && (z2 < zT) && (z3 < zT)) continue;  // triangle above block
					if ((z1 > zB) && (z2 > zB) && (z3 > zB)) continue;  // triangle below block
							 
					// triangle  corners (relative to sea surface) are {X[i],Y[i]}, {X1[i],Y1[i]}  {X2[i],Y2[i]} and colour is TU.values[i]
					tri[0].setLocation(y1,z1);
					tri[1].setLocation(y2,z2);
					tri[2].setLocation(y3,z3);
					
					// get intersection area...
					A = PolygonIntersect.intersectionArea(rBox,tri);
					// may have winding numbers wrong, so
					A = abs(A);

					if (debug && p==debug_p && q==debug_q && k==debug_k) dumpTri(outD, (A>1.0) ? 2 : 1, y1,z1,y2,z2,y3,z3);						 
					  
					// sum of log10(resistivities)
					if (A>1e-6) 
					  {
						v = _values[i];
						// protect against leakage of air values....(values rho <10^5 Ohm.m)
						if (v < thresh) sum += (A * v);
					  }
					sA += A;
				  }
				sum/= ((Acell>0)? Acell : 1.0);
				// check if sA ~ dZ * dY of box...
				//EH.printf("Sum-triangle-area-over-gridblock-area %g%n",sA/Acell);

				// stuff upscaled value into local 1D effective midpoint model...
				pm[k] = (float) (doLogarithmicAverage ? sum : log10(sum));

			  }
			if (false)
			  {
				// stdout graphics dump of image of triangulated model, Tx-Rx "goalposts", and pseudo profile from remapping. 
				// Debugging/testing. Choose p,q of interest
				if (p==25 && q==17)
				  {
					// triangles
					for(i=0;i<TU.Nt;i++)
					  {
						npi = TU.nodes[i];
						// triangle  corners (relative to sea surface) are {X[i],Y[i]}, {X1[i],Y1[i]}  {X2[i],Y2[i]} and colour is TU.values[i]
						EH.printf("#m=1,S=0%n");
						EH.printf("%g %g%n",_xys[npi[0]-1][0], _xys[npi[0]-1][1]);
						EH.printf("%g %g%n",_xys[npi[1]-1][0], _xys[npi[1]-1][1]);
						EH.printf("%g %g%n",_xys[npi[2]-1][0], _xys[npi[2]-1][1]);
						EH.printf("%g %g%n%n",_xys[npi[0]-1][0], _xys[npi[0]-1][1]);
					  }
					// pseudo profile: scale factor to make amplitude look OK
					A=1000;
					sum = (yTrans[p]+yRec[q])/2.0;
					EH.printf("#m=2,S=0%n");
					for(k=0;k<Nz;k++)
					  {
						EH.printf("%g %g%n",sum+A*pm[k],zG[k]+sea_thick);
						EH.printf("%g %g%n",sum+A*pm[k],zG[k+1]+sea_thick);						
						//EH.warn("#R_%d=%6g %n",k,pm[k]);
					  }

					// Tx-Rx goalposts
					EH.printf("%n#m=3,S=0%n");
					EH.printf("%g %g%n",yTrans[p],sea_thick);
					EH.printf("%g %g%n%n",yTrans[p],sea_thick+zG[Nz]);
					EH.printf("%n#m=3,S=0%n");
					EH.printf("%g %g%n",yRec[q],sea_thick);
					EH.printf("%g %g%n",yRec[q],sea_thick+zG[Nz]);					
				  }

			  }
			// Compute midpoint response
			ScrippsLegacyModelInterface.formod(np,nd,pm,dp.elements,dm,d);

			if (dumpErrorsFile)
			  {
				// out.printf("#Format: transmitter_y receiver_y offset freq type |Ey|_MARE |Ey|_1D_approx-|Ey|_MARE%n");
				for (i=0,i_d=0; i<nFreqs; i++)
				  {
					for (type=0; type<typeMax; type++,i_d++)  
					  {
						// response in unrolled form
						Yv[i_y] = dm[i_d];
						
						if (type==0) out.printf("%15.8g %15.8g %15.8g  %15.8g %4d %15.8g %15.8g%n",yTrans[p],yRec[q],y,
												MAREfields.frequencies[i],type_labels[type],
												Yv_data[i_y], Yv[i_y] - Yv_data[i_y]);
						i_y++;
					  }
				  }
			  }
		  }
	  }
	ScrippsLegacyModelInterface.releaseSimpleModelPointersNative(thickf,rho,iff);
	if (dumpErrorsFile)
	  {
		out.close();
		EH.warn("Wrote %s%n",filename);
	  }
	if (debug) 
	  {
		outD.close();
		EH.warn("Wrote %s%n",Dfilename);	
	  }
  }

  // same as above: loop over "GenData" though
  void readTriangleModelAndComputeGen()
  {
	int i,j,k,p,q,i_y,type,typeMax;
	double yL,yR,zB,zT,y,y1,y2,y3,z1,z2,z3,A,sA,sum,Acell,v,thresh;
	double[][] _xys;
	double[] _p0=null,_p1=null,_p2=null;
	double[] _values;
	double[] lo = new double[2];
	double[] hi = new double[2];
	TriangleUtil TU=null;
	Point2D[] rBox = new Point2D[4];
	Point2D[] tri = new Point2D[3];
	int[] npi=null;
	PrintWriter out=null,outD=null;
	String filename = "MARE2DresponseVs1D_UpscaledModelErrors.txt";
	boolean dumpErrorsFile = true;
	boolean debug,doLogarithmicAverage;
	boolean useKD = false;

	TU = new TriangleUtil();

	if (!TU.readFromEleNodeFilenamePair(triangle_filename,verbosity,EH)) 
	  {
		return;
	  }

	// bits for debugging
	debug = false;
	int debug_p=5,debug_q=6,debug_k=10; // sample gridblock to check
	String Dfilename = "DebugTriangulationCheck.txt";

	if (dumpErrorsFile)
	  {
		try 
		  {
			out = new PrintWriter(new BufferedWriter(new FileWriter(filename)));
			out.printf("#Format: transmitter_y receiver_y offset freq type |Ey|_MARE |Ey|_1D_approx-|Ey|_MARE%n");
		  } 
		catch (IOException ioe) 
		  {
			EH.warn("couldn't open " + filename+" for output");
			return;
		  }
	  }
	if (debug)
	  {
		try 
		  {
			outD = new PrintWriter(new BufferedWriter(new FileWriter(Dfilename)));
		  } 
		catch (IOException ioe) 
		  {
			EH.warn("couldn't open " + Dfilename+" for output");
			return;
		  }		
	  }
	// initialise Polygons for PolygonIntersect class
	for(i=0;i<4;i++) rBox[i] = new Point2D.Double();
	for(i=0;i<3;i++) tri[i] = new Point2D.Double();

	// quick skipFilter for triangle examination
	int nUse=0;
	int[] useTri = new int[TU.Nt];


	typeMax = doPhase ? 2 : 1;

	ScrippsLegacyModelInterface.setSimpleModelPointersNative(np, nlayer, thickf,rho,iff);

	sea_thick = (double)thickf[0];

	_xys = TU.xys;
	_values = (double[]) TU.values.clone();

	// convert to log10rho if doing logarithmicAverage...
	doLogarithmicAverage = false;

	thresh=1e5;
	if (!doLogarithmicAverage) 
	  {
		ArrayUtils.copy(TU.values,_values);
	  }
	else
	  {
		for(i=0;i<TU.Nt;i++) _values[i] = pow(10,_values[i]);	   
	  }
	// Set up kdtree in y direction of triangle extremes
	double[] klo = {0.0},khi = {0.0};
	java.util.List<Integer> nbrs=null;
	boolean[] used =null;
	cern.colt.map.OpenDoubleIntHashMap uniqy = null;
	KDTree<Integer> kd = null;
	if (useKD)
	  {
		used = new boolean[TU.Nt];
		uniqy = new cern.colt.map.OpenDoubleIntHashMap();
		kd = new KDTree<Integer>(1);
		try
		  {
			double[][] keys= new double[2*TU.Nt][1];
			for (i=0,j=0;i<TU.Nt;i++)
			  {
				npi = TU.nodes[i];
				y1= _xys[npi[0]-1][0];
				y2 = _xys[npi[1]-1][0];
				y3 = _xys[npi[2]-1][0];
				yL=min(min(y1,y2),y3);
				yR=max(max(y1,y2),y3);
				while (uniqy.containsKey(yL)) {if(yL==0.0) {yL+=1e-12;} else {yL*=(1.0+1e-14);}}
				uniqy.put(yL,i);
				while (uniqy.containsKey(yR)) {if(yR==0.0) {yR+=1e-12;} else {yR*=(1.0+1e-14);}}
				uniqy.put(yR,i);
				keys[j][0] = yL;
				kd.insert(keys[j++],2*i); 
				keys[j][0] = yR;
				kd.insert(keys[j++],2*i+1); 
			  }
		  } catch (Exception e) {EH.println("Error: "+e+" i="+i);}
		uniqy=null;
	  }

	type=1;
	for (p=0,i_y=0;p<Nd;p++)
	  {
		GenData D = Genfields.data.get(p);
		// Transmitter p, receiver q
		yL = min(D.Ts,D.Rs);
		yR = max(D.Ts,D.Rs);
		// setup for 1D CSEM calculation at midpoint y
		// Set y = offset
		y = max(1e-6,abs(yR-yL)); // offset must be >0		

		// scripps kernel bits
		thickf[0] = D.seathick_CMP; 
		dp.setQuick(1,0,(float)y); // sets range for all types and frequencies
		dp.setQuick(2,0,D.f); // freq.
		dp.setQuick(5,0,D.theight);      // trans. height.

		// precompute usable triangles
		if (!useKD)
		  {
			for (i=0,nUse=0;i<TU.Nt;i++)
			  {
				npi = TU.nodes[i];
				_p0 = _xys[npi[0]-1];
				_p1 = _xys[npi[1]-1];
				_p2 = _xys[npi[2]-1];
				if (! (((_p0[0]) < yL) && ((_p1[0]) < yL) && (_p2[0] < yL)) // triangle left of gridblock
					&& 
					! ((_p0[0] > yR) && (_p1[0] > yR) && (_p2[0] > yR))    // triangle right of gridblock
					&& 
					((_p0[1] > 0) || (_p1[1] > 0) || (_p2[1]>0)))         // at least 1 z-coord under seasurface
				  {
					useTri[nUse++]=i;
				  }
			  }
		  }
		else
		  {
			// get triangles form kdtree range search
			klo[0]=yL; khi[0]=yR;
			try 
			  {
				nbrs = kd.range(klo, khi);
			  }
			catch (Exception e) {EH.println("Error: "+e);}			

			for (i=0,nUse=0;i<nbrs.size();i++)
			  {
				k = nbrs.get(i).intValue()/2; // keys {2k,2k+1}/2 = k
				if (!used[k])
				  {
					useTri[nUse++] = k;
					used[k]=true;
				  }
				else used[k]=false;  // triangles will always appear twice. => Clean up as we go
			  }
		  }
		
		// assemble midpoint model
		for (k=0;k<Nz;k++)
		  {
			// set gridbox rectangle. Note zG is relative to seafloor, triangles relative to sea surface
			rBox[0].setLocation(yL,zT=(zG[k]+sea_thick));
			rBox[1].setLocation(yR,zT);
			rBox[2].setLocation(yR,zB=(zG[k+1]+sea_thick));
			rBox[3].setLocation(yL,zB);
			Acell = (zG[k+1]-zG[k])*(yR-yL);
			
			// Sum over all areas triangle intersections with this gridblock
			
			// Scan over pre-marked triangles (useTri) within gridblock y projection...
			for (j=0,sA=0.0,sum=0.0; j<nUse;j++)  
			  {
				i = useTri[j];
				npi = TU.nodes[i];
				_p0 = _xys[npi[0]-1];
				_p1 = _xys[npi[1]-1];
				_p2 = _xys[npi[2]-1];
				// corners 
				y1 = _p0[0];
				z1 = _p0[1];
				y2 = _p1[0];
				z2 = _p1[1];
				y3 = _p2[0];
				z3 = _p2[1];
					
				// possible early bailouts
				if ((z1 < zT) && (z2 < zT) && (z3 < zT)) continue;  // triangle above block
				if ((z1 > zB) && (z2 > zB) && (z3 > zB)) continue;  // triangle below block
							 
				// triangle  corners (relative to sea surface) are {X[i],Y[i]}, {X1[i],Y1[i]}  {X2[i],Y2[i]} and colour is TU.values[i]
				tri[0].setLocation(y1,z1);
				tri[1].setLocation(y2,z2);
				tri[2].setLocation(y3,z3);
					
				// get intersection area...
				A = PolygonIntersect.intersectionArea(rBox,tri);
				// may have winding numbers wrong, so
				A = abs(A);
				// sum of log10(resistivities)
				if (A>1e-6) 
				  {
					v = _values[i];
					// protect against leakage of air values....(values rho <10^5 Ohm.m)
					if (v < thresh) sum += (A * v);
				  }
				sA += A;
			  }
			sum/= ((Acell>0)? Acell : 1.0);
			// check if sA ~ dZ * dY of box...
			//EH.printf("Sum-triangle-area-over-gridblock-area %g%n",sA/Acell);

			// stuff upscaled value into local 1D effective midpoint model...
			pm[k] = (float) (doLogarithmicAverage ? sum : log10(sum));

		  } //k
		
		if (false)
		  {
			// stdout graphics dump of image of triangulated model, Tx-Rx "goalposts", and pseudo profile from remapping. 
			// Debugging/testing. Choose p,q of interest
			if (p==0)
			  {
				// triangles
				for(i=0;i<TU.Nt;i++)
				  {
					npi = TU.nodes[i];
					// triangle  corners (relative to sea surface) are {X[i],Y[i]}, {X1[i],Y1[i]}  {X2[i],Y2[i]} and colour is TU.values[i]
					EH.printf("#m=1,S=0%n");
					EH.printf("%g %g%n",_p0[0], _p0[1]);
					EH.printf("%g %g%n",_p1[0], _p1[1]);
					EH.printf("%g %g%n",_p2[0], _p2[1]);
					EH.printf("%g %g%n%n",_p0[0], _p0[1]);
				  }
				// pseudo profile: scale factor to make amplitude look OK
				A=1000;
				sum = (yL+yR)/2.0;
				EH.printf("#m=2,S=0%n");
				for(k=0;k<Nz;k++)
				  {
					EH.printf("%g %g%n",sum+A*pm[k],zG[k]+sea_thick);
					EH.printf("%g %g%n",sum+A*pm[k],zG[k+1]+sea_thick);						
					//EH.warn("#R_%d=%6g %n",k,pm[k]);
				  }
				
				// Tx-Rx goalposts
				EH.printf("%n#m=3,S=0%n");
				EH.printf("%g %g%n",yL,sea_thick);
				EH.printf("%g %g%n%n",yL,sea_thick+zG[Nz]);
				EH.printf("%n#m=3,S=0%n");
				EH.printf("%g %g%n",yR,sea_thick);
				EH.printf("%g %g%n",yR,sea_thick+zG[Nz]);					
			  }			
		  }

		// Compute midpoint response
		ScrippsLegacyModelInterface.formod(np,nd,pm,dp.elements,dm,d);
		
		if (dumpErrorsFile)
		  {
			// out.printf("#Format: transmitter_y receiver_y offset freq type |Ey|_MARE |Ey|_1D_approx-|Ey|_MARE%n");
			// response in unrolled form
			Yv[i_y] = dm[0];
			
			out.printf("%15.8g %15.8g %15.8g  %15.8g %4d %15.8g %15.8g%n",D.Ts,D.Rs,y,
					   D.f,1, D.V, Yv[i_y] - D.V);
			i_y++;
		  }
	  } // point p

	ScrippsLegacyModelInterface.releaseSimpleModelPointersNative(thickf,rho,iff);
	if (dumpErrorsFile)
	  {
		out.close();
		EH.warn("Wrote %s%n",filename);
	  }
	if (debug) 
	  {
		outD.close();
		EH.warn("Wrote %s%n",Dfilename);	
	  }
	System.exit(0);
  }

  void dumpRect(PrintWriter o,int col,double yL,double yR,double zT,double zB)
  {
	// Gridblock
	o.printf("%n#m=%d,S=0%n",col);
	o.printf("%g %g%n",yL,zT);
	o.printf("%g %g%n",yR,zT);
	o.printf("%g %g%n",yR,zB);
	o.printf("%g %g%n",yL,zB);
	o.printf("%g %g%n%n",yL,zT);
  }
  
  void dumpTri(PrintWriter o,int col, double y1, double z1, double y2, double z2, double y3, double z3)
  {
	// triangle
	o.printf("#m=%d,S=0%n",col);
	o.printf("%g %g%n",y1,z1);
	o.printf("%g %g%n",y2,z2);
	o.printf("%g %g%n",y3,z3);
	o.printf("%g %g%n%n",y1,z1);
  }

  // Parallelisation  bits............
  void initParallel()
  {
	if (processParallel) 
	  {
		if (Nprocesses<=0) Nprocesses = Runtime.getRuntime().availableProcessors();
		EH.printf("Using %d processes%n",Nprocesses);
	  }
	if (!processParallel) 
	  {
		// set up pm[][] gather structure anyway
		pm_gather = new float[1][np];
		return;
	  }

	// 1 fork processes & open connections
	if (!useAnisoKernel) makeForwardModelServers();

	pm_gather = new float[Nprocesses][np];
  }


  void makeForwardModelServers()
  {
	int i,j,k,nProcTot=0;
	String s,name;
	Runtime runt = Runtime.getRuntime();
	ArrayList<String> mN=null;

	BufferedReader bR;

	if (machines!=null)
	  {
		// Count procs available on other machines..
		mN = new ArrayList<String>();
		String[] sysCPUqueries = 
		  {
			"grep processor /proc/cpuinfo | wc -l", // Linux
			"system_profiler SPHardwareDataType | grep \"CPUs\\|Cores\" | awk -F: '{print $2}'"  // OSX
		  };
		try
		  {
			int nProc=0;
			String[] machine_name = machines.split(",");
			machines_Nproc = new int[machine_name.length];
			for(j=0;j<machine_name.length;j++)
			  {
				for (i=0;i<sysCPUqueries.length;i++)
				  {
					String cmd= "ssh "+machine_name[j]+" "+sysCPUqueries[i];
					EH.println(cmd);
					Process p = runt.exec(cmd);
					bR = new BufferedReader(new InputStreamReader(p.getInputStream()));
					while ((s = bR.readLine()) != null) 
					  {
						EH.println(s);
						if ((nProc = Integer.parseInt(s.trim())) >0)
						  {
							nProcTot+=nProc;
							machines_Nproc[j] = nProc;
							EH.println("Assigned %d procs to %s%n",nProc,machine_name[j]);
							for(k=0;k<nProc;k++) mN.add(machine_name[j]);
							break;
						  }
					  }
				  }
			  }
		  }
		catch (IOException e)
		  {
			System.err.println("I/O exception in makeForwardModelServers()");
		  }
	  }


	NprocessesTot = Nprocesses;
	if (machines!=null) NprocessesTot += nProcTot;


	EH.println("Using "+NprocessesTot+"processors");
	SU = new SocketUtils[NprocessesTot];


	// Very important! This must invoke the server class as a separate OS controlled java process
	// This method spawns off Nprocesses such "servlets"...
	// e.g. java au.csiro.JamesGunning.CSEM.TwoDinversion.ForwardModelServer
	name = "java "+ForwardModelServer.serverClassName();
	try
	  {
		for (i=0,j=0;i<NprocessesTot;i++)
		  {
			SU[i] = new SocketUtils();
			if (i>=Nprocesses && machines!=null)
			  {
				name = "ssh "+mN.get(j)+" java "+ForwardModelServer.serverClassName();
				SU[i].machinename= mN.get(j);
				j++;
				System.out.println("Trying : "+name);
				
			  }
			Process p = runt.exec(name);
			SU[i].process = p;
			bR = new BufferedReader(new InputStreamReader(p.getInputStream()));
			while ((s = bR.readLine()) != null) 
			  {
				if (s.startsWith("PORT="))
				  {
					SU[i].portNumber = Integer.parseInt(s.substring(5));
					EH.println("ports used = "+SU[i].portNumber);
					break;
				  }
			  }	
			// open connections
			SU[i].openConnection();	  
		  }
	  }
	catch (IOException e)
	  {
		System.err.println("I/O exception in makeForwardModelServers()");
	  }
  }

  void cleanUpForwardModelServers()
  {
	if (SU!=null)
	  {
		for(int i=0;i<SU.length;i++)
		  {
			try
			  {
				if (SU[i]!=null) SU[i].out.writeBoolean(false); // sends terminate
			  }
			catch(IOException e)
			  {
				e.printStackTrace();
			  }
			if (SU[i]!=null)
			  {
				Process p = SU[i].process;
				if (p!=null) p.destroy();
			  }
		  }
	  }
  }


  //..............................................OLD STUFF.......................///
  void detectUsableNonAirWaveFields()
  {
	double THRESH = 5.0;
	double MAGIC_AIR_WAVE_BOOST = 1.58;

	int i,j,k;
	double sea_skin,dy,f,fAir,atten,sig_sea,ampEy;

    sig_sea=(1.0/rho_sea);

	// Trim off air wave dominated parts
	usableMAREfields = new boolean[MAREfields.Nf][MAREfields.Nt][MAREfields.Nr];
	NusableMAREfields=0;

	for (i=0;i<MAREfields.Nf;i++)
	  {
		f= MAREfields.frequencies[i];
		sea_skin = sqrt(1.0/(PI * f * MU0 * sig_sea));
		// take rec and source close to seabed h ~ sea_depth + sea_depth
		atten = Math.exp(-2.0*sea_depth/sea_skin)/(2*PI*sig_sea);
		atten *= MAGIC_AIR_WAVE_BOOST; // std MAGIC FACTOR;
		for (j=0;j<MAREfields.Nt;j++)
		  {
			for (k=0;k<MAREfields.Nr;k++) 
			  {
				// |Ey|
				ampEy = hypot(MAREfields.Ey_re[i][j][k],MAREfields.Ey_im[i][j][k]);
				// distance Tx-Rx
				dy  = abs((MAREfields.Yr[k] - MAREfields.Yt[j]));
				// rough expected airwave field
				fAir = atten/(cube(dy));
				// accept fields above air wave
				if (ampEy > fAir *THRESH)
				  {
					// mark as usable
					usableMAREfields[i][j][k]=true;
					NusableMAREfields++;
				  }
			  }
		  }
	  }
  }

  // convenience method to show accepted fields
  void plotNonAirWaveFields()
  {
	int i,j,k,c,Nused;
	double[] ampEy;
	CanvasPlotter.TwoDPlot plot;

	// start & fire off plotter

	CanvasPlotter CP = new CanvasPlotter(true);
	ArrayList Pgroups = new ArrayList<CanvasPlotter.TwoDPlotGroup>(1);
	CanvasPlotter.TwoDPlotGroup pg = new CanvasPlotter.TwoDPlotGroup(CP);
	Pgroups.add(pg);
	pg.GG.logPlotY = true;

	for(i=0;i<MAREfields.Nf;i++)
	  {
		for (j=0;j<MAREfields.Nt;j++)
		  {
			// make a line plot, original data. Count number of non-air wave fields c
			plot = new CanvasPlotter.TwoDPlot();
			ampEy = new double[MAREfields.Nr];
			for (k=0,c=0;k<MAREfields.Nr;k++) 
			  {
				ampEy[k] = hypot(MAREfields.Ey_re[i][j][k],MAREfields.Ey_im[i][j][k]);
				if (usableMAREfields[i][j][k]) c++;
			  }
			Nused=c;
			plot.x = MAREfields.Yr;
			plot.y = ampEy;
			// colour by frequency
			Color color = CanvasPlotter.defaultColors[i% CanvasPlotter.defaultColors.length];
			plot.c = color;
			pg.plots.add(plot);
			// get everything in range
			pg.GG.computeRanges(plot.x,plot.y);


			// marked-square plot of usable data
			plot = new CanvasPlotter.TwoDPlot();
			ampEy = new double[Nused];
			double[] X = new double[Nused];
			for (k=0,c=0;k<MAREfields.Nr;k++) 
			  {
				if (usableMAREfields[i][j][k])
				  {
					ampEy[c] = hypot(MAREfields.Ey_re[i][j][k],MAREfields.Ey_im[i][j][k]);
					X[c] = MAREfields.Yr[k];
					c++;
				  }
			  }
			plot.x = X;
			plot.y = ampEy;
			// colour by frequency
			plot.c = color;
			plot.drawline=false;
			plot.symbol='r';
			pg.plots.add(plot);
			// get everything in range
			pg.GG.computeRanges(plot.x,plot.y);
		  }
	  }


	pg.GG.Xword = "y";
	pg.GG.Yword = "|Ey|";
	CP.windowTitle = "Non-airwave fields: "+MARE2D_filename;

	CP.run(Pgroups); 
  }


  // convenience method to show accepted fields
  void plotResponse()
  {
	int i,j,k,c;
	double[] ampEy;
	CanvasPlotter.TwoDPlot plot;

	// start & fire off plotter

	CanvasPlotter CP = new CanvasPlotter(true);
	ArrayList Pgroups = new ArrayList<CanvasPlotter.TwoDPlotGroup>(1);
	CanvasPlotter.TwoDPlotGroup pg = new CanvasPlotter.TwoDPlotGroup(CP);
	Pgroups.add(pg);
	pg.GG.logPlotY = true;


	int[][] Nused = new int[MAREfields.Nf][MAREfields.Nt];
	// original data
	for(i=0;i<MAREfields.Nf;i++)
	  {
		for (j=0;j<MAREfields.Nt;j++)
		  {
			// marked-square plot of usable data
			plot = new CanvasPlotter.TwoDPlot();
			// count
			for (k=0,c=0;k<MAREfields.Nr;k++) if (usableMAREfields[i][j][k]) c++;
			Nused[i][j] = c;
			ampEy = new double[Nused[i][j]];
			double[] X = new double[Nused[i][j]];
			for (k=0,c=0;k<MAREfields.Nr;k++) 
			  {
				if (usableMAREfields[i][j][k])
				  {
					ampEy[c] = hypot(MAREfields.Ey_re[i][j][k],MAREfields.Ey_im[i][j][k]);
					X[c] = MAREfields.Yr[k];
					c++;
				  }
			  }
			plot.x = X;
			plot.y = ampEy;
			// colour by frequency
			Color color = CanvasPlotter.defaultColors[i% CanvasPlotter.defaultColors.length];
			plot.c = color;
			plot.drawline=false;
			plot.symbol='r';
			pg.plots.add(plot);
			// get everything in range
			pg.GG.computeRanges(plot.x,plot.y);
		  }
	  }
	// modelled data
	int[][][] lookups = new int[MAREfields.Nf][MAREfields.Nt][MAREfields.Nr];
	for (c=0;c<nd;c++)
	  {
		SortableEMdata em = data_list[c];
		lookups[em.i_f][em.i_T][em.i_R] = c;
	  }
	// original data
	for(i=0;i<MAREfields.Nf;i++)
	  {
		for (j=0;j<MAREfields.Nt;j++)
		  {
			// marked-square plot of usable data
			plot = new CanvasPlotter.TwoDPlot();
			ampEy = new double[Nused[i][j]];
			double[] X = new double[Nused[i][j]];
			for (k=0,c=0;k<MAREfields.Nr;k++) 
			  {
				if (usableMAREfields[i][j][k])
				  {
					ampEy[c] = dm[lookups[i][j][k]];
					X[c] = MAREfields.Yr[k];
					c++;
				  }
			  }
			plot.x = X;
			plot.y = ampEy;
			// colour by frequency
			Color color = CanvasPlotter.defaultColors[i% CanvasPlotter.defaultColors.length];
			plot.c = color;
			plot.drawline = true;
			// plot.symbol='r';
			pg.plots.add(plot);
			// get everything in range
			pg.GG.computeRanges(plot.x,plot.y);
		  }
	  }

	pg.GG.Xword = "y";
	pg.GG.Yword = "|Ey|";
	CP.windowTitle = "Non-airwave fields: "+MARE2D_filename;

	CP.run(Pgroups); 
  }

  private static void startAndJoin(Thread[] thread,int Ng) 
  {
	int i;
	for (i=0;i<=Ng;i++)
      {		
		if (thread[i]!=null) thread[i].start();
	  }
    try 
	  {
		for (i=0;i<=Ng;i++)
		  {
			if (thread[i]!=null) thread[i].join();
		  } 
	  }
	catch (InterruptedException ie) 
	  {
		throw new RuntimeException(ie);
	  }
  }


  public class GridInfo
  {
	int Ny,Nz;
	double[] y,z;
	int[][] facies;

	int kMinP=0,kMaxP=0;
	double zMinP,zMaxP;
	// set zMinP, zMaxP to bracket pixels whose facies[j][k] > facies_thresh
	void computeInterestRange(int facies_thresh)
	{
	  int j,k;
	  
	  zMinP=Double.MAX_VALUE;
	  zMaxP=-zMinP;
	  for(j=0;j<Ny;j++)
		{
		  for (k=0;k<Nz;k++) 
			{
			  if (facies[j][k] > facies_thresh) 
				{
				  if (zMinP > z[k]) {zMinP=z[k]; kMinP=k;}
				  if (zMaxP < z[k]) {zMaxP=z[k]; kMaxP=k;}
				}
			}
		}
	}

	boolean getGridInfo(String filename)
	{
	  int i,j,k,iT,iF,Nmax=0;
	  String s;
	  BufferedReader in=null;
	  String[] sa;

	  try
		{
		  in = new BufferedReader(new FileReader(filename));
		}
	  catch (Exception e) 
		{
		  EH.warn(("Can't open file "+filename)); return false;
		}
	  try
		{
		  j=0; // line 
		  while ((s=in.readLine()) != null)
			{
			  j++;
			  s=s.trim();
			  if (s.startsWith("#")) continue;
			  sa = s.split("\\s+");     // split just at white space
			  if (s.startsWith("Ny="))
				{
				  if (sa.length>= 2)
					{
					  Ny = Integer.parseInt(sa[1]);
					}
				  else 
					{
					  EH.warn((filename+", line "+s+" not \"Ny= num\"")); return false;
					}
				}
			  else if (s.startsWith("Nz="))
				{
				  if (sa.length>= 2)
					{
					  Nz = Integer.parseInt(sa[1]);
					}
				  else 
					{
					  EH.warn((filename+", line "+s+" not \"Nz= num\"")); return false;
					}
				}
			  else if (s.startsWith("Ygrid"))
				{
				  if ((s=in.readLine()) != null)
					{
					  j++;
					  sa = s.trim().split("\\s+");
					  if (sa.length==(Ny+1))
						{
						  y= new double[Ny+1];
						  try
							{
							  for (k=0;k<=Ny;k++) y[k] = Double.parseDouble(sa[k]);
							}
						  catch (NumberFormatException e)
							{
							  EH.warn(("Line "+j+" of file " + filename+" has non-numbers")); return false;
							}
						}
					  else 
						{
						  EH.warn((filename+" line "+s+" hasn't "+(Ny+1)+" values")); return false;
						}
					}
				  else {EH.warn((filename+" missing (Ny+1) y values")); return false;}
				}
			  else if (s.startsWith("Zgrid"))
				{
				  if ((s=in.readLine()) != null)
					{
					  j++;
					  sa = s.trim().split("\\s+");
					  if (sa.length==(Nz+1))
						{
						  z= new double[Nz+1];
						  try
							{
							  for (k=0;k<=Nz;k++) z[k] = Double.parseDouble(sa[k]);
							}
						  catch (NumberFormatException e)
							{
							  EH.warn(("Line "+j+" of file " + filename+" has non-numbers")); return false;
							}
						}
					  else 
						{
						  EH.warn((filename+" line "+s+" hasn't "+(Nz+1)+" values")); return false;
						}
					}
				  else {EH.warn((filename+" missing (Nz+1) z values")); return false;}
				}
			  else if (s.startsWith("Facies"))
				{
				  facies = new int[Ny][Nz];
				  try
					{
					  for(i=0;i<Ny;i++)
						{
						  for (k=0;k<Nz;k++) 
						   {
							 j++;
							 if ((s=in.readLine()) != null) facies[i][k] = Integer.parseInt(s);
							 else
							   {
								 EH.warn((filename+" line "+j+". Can't get "+(Ny+1)*(Nz+1)+" facies values")); 
								 return false;
							   }
						   }
					   }
					}
				  catch (NumberFormatException e)
					{
					  EH.warn(("Line "+j+" of file " + filename+" has non-numbers")); return false;
					}
				}
			}		  
		  in.close();
		  if (verbosity > 0) EH.warn("read "+filename);
		}
	  catch (Exception e) 
		{
		  EH.warn(("Can't open, decipher or close file "+filename)); return false;
		}
	  return true;
	}



	CanvasPlotter getModelPlot(double yMin, double yMax, double zMin,double zMax)
	{
	  int i,j,k,Nv;
	  double[] _x,_y,x1,y1,col;
	  int[] gcol;

	  CanvasPlotter.TwoDPlotGroup pg = null;
	  CanvasPlotter.TwoDShapePlot plot = null;
	  CanvasPlotter CP;
	  ArrayList<CanvasPlotter.TwoDPlotGroup> Pgroups;
	  CP = new CanvasPlotter(true);
	  CP.reverseVideo = false; //!normalVideo;

	  Pgroups = new ArrayList<CanvasPlotter.TwoDPlotGroup>(1);
	  pg = new CanvasPlotter.TwoDPlotGroup(CP);
	  Pgroups.add(pg);
	  pg.GG.setTickNumbersEngStyle(false,false);

	  plot = new CanvasPlotter.TwoDShapePlot();
	  Nv = Nz*Ny;
	  _x = new double[Nv];
	  _y = new double[Nv];
	  x1 = new double[Nv];
	  y1 = new double[Nv];
	  col = new double[Nv];
	  gcol = new int[Nv];

	  for(j=0,i=0;j<Ny;j++)
		{
		  for(k=0;k<Nz;k++,i++)
			{
			  _x[i] = y[j];
			  x1[i] = y[j+1];
			  _y[i] = z[k];
			  y1[i] = z[k+1];
			  gcol[i] = -1;
			  col[i] = facies[j][k];
			}
		}
	  plot.x = _x;
	  plot.x1 = x1;
	  plot.y = _y;
	  plot.y1 = y1;
	  plot.col = col;
	  plot.gcol=gcol;


	  pg.GG.reverseY=true;
	  pg.GG.computeRanges(plot.x,plot.y);
	  pg.GG.computeRanges(plot.x1,plot.y1);

	  pg.GG.setXRange(yMax,yMin);
	  pg.GG.setYRange(zMax,zMin);

	  plot.normalize(); // rescales colors to [0-1]
	  plot.setColorScheme(Color.black,Color.white);

	  pg.plots.add(plot);
	  pg.GG.title = "facies";

	  pg.GG.Xword = "y";
	  pg.GG.Yword = "z";

	  CP.windowTitle = "Facies map";
	  CP.run(Pgroups); 

	  //_CP_plot = plot;
	  return CP;
	}
  }

  void initialiseGraphics()
  {
	canvasHeight = DEFAULT_CANVAS_HEIGHT;
	canvasWidth = (int)(1.3*DEFAULT_CANVAS_HEIGHT);
	// formatting for numbers
	dFormat = new java.text.DecimalFormat("###.##");
	dFormat.setMaximumFractionDigits(3);
	// colorbar
	cbFormat = new java.text.DecimalFormat("###.##");
	cbFormat.setMaximumFractionDigits(2);
	// tickmarks
	ticksCB = new TickMarks(EH);
	ticks = new TickMarks(EH);
  }

  public void paint(Graphics g) 
  {
	Graphics2D g2 = (Graphics2D) g;
 

	// save context Xform
	AffineTransform saveXform = g2.getTransform();
    // apply new one
	g2.setTransform(at);
	// then draw away....

	
	// here , the main graphs we want to see
	paintContent(g2);

	// paint Zoom & mouse 3 in old coords
	g2.setTransform(saveXform);

	// zoom box 
	super.paintZoomBox(g2);
  } 

  // Graphics painting engine
  private void paintContent(Graphics2D g2)
  {
	int i,j,Nx,c,N1,N2;
	float x,x1,ws,hs,w,h,ymin=0f,ymax=0f;
	float line_max;
	double z,y_z;
	//Geom g,gR,gL;
	String word;

	// Here, scale everything to canvasHeight, canvasWidth
	// top LH corner
	hs = 0.15f*canvasHeight; // down a bit to leave room for words...
	ws = 0.1f*canvasWidth;
	// image size
	h = 0.8f*canvasHeight;
	w = 0.8f*canvasWidth;

	// scale Fonts to size
	double sX,sY,scale;
	sX = canvasHeight/(double)DEFAULT_CANVAS_HEIGHT;
	sY = canvasWidth/(double)DEFAULT_CANVAS_HEIGHT;
	scale = Math.min(sY,sX);
	Font f = g2.getFont();
	g2.setFont(new Font(f.getName(),f.getStyle(),(int)Math.ceil(f.getSize()*(float)scale)));

	setBackground(Color.white);

	// outside box
	g2.drawRect(rint(ws),rint(hs),rint(w),rint(h));


	if (!useFEmodel)
	  line_max =(float)( yG[Ny]-yG[0]);
	else
	  line_max = (float)(Ymax-Ymin);  //correct from Trianulation construction

	float vMin=Float.MAX_VALUE;
	float vMax=-Float.MAX_VALUE;
	N1=lr.length;
	N2=lr[0].length;
	for(i=0;i<N1;i++)
	  {	
		for(j=0;j<N2;j++)
		  {
			vMin = (float)min(vMin,lr[i][j]);
			vMax = (float)max(vMax,lr[i][j]);
		  }
	  }

	// make scale at least [0,1]
	vMax=max(1.0f,vMax);
	vMin=min(0.0f,vMin);

	// Gridblocks or Triangles
	if (!useFEmodel)
	  {
		// Gridblocks

		float yL1,yL2,yR1,yR2;
		for (i=0;i<Ny;i++)
		  {
			x = (float)(ws + w * (yG[i]-yG[0])/line_max);
			x1 = (float)(ws + w * (yG[i+1]-yG[0])/line_max);			
		
			for(j=0;j<Nz;j++)
			  {
				yL1 = (float)(hs + h*(zG[j]+zSea[i] - zMin)/(zMax-zMin));
				yL2 = (float)( hs + h*(zG[j+1]+zSea[i] - zMin)/(zMax-zMin));
				yR1 = (float)(hs + h*(zG[j]+zSea[i+1] - zMin)/(zMax-zMin));
				yR2 = (float)( hs + h*(zG[j+1]+zSea[i+1] - zMin)/(zMax-zMin));
				// EH.printf("Z %g %g%n",);
				c =(int)( 254.9999f*((lr[j][i]-vMin)/(vMax-vMin)));
				g2.setPaint(new Color(c,c,c));
				GeneralPath p = new GeneralPath(GeneralPath.WIND_EVEN_ODD);
				p.moveTo(x,yL1);
				p.lineTo(x,yL2);
				p.lineTo(x1,yR2);
				p.lineTo(x1,yR1);
				p.lineTo(x,yL1);
				g2.fill(p);
				g2.setPaint(Color.black);
				g2.draw(new Line2D.Float(x,yL1,x,yL2));
				g2.draw(new Line2D.Float(x,yL2,x1,yR2));
				g2.draw(new Line2D.Float(x1,yR2,x1,yR1));
				g2.draw(new Line2D.Float(x1,yR1,x,yL1));
			  }
		  }
	  }
	else
	  {
		// FE triangles
		int Nt = TU.Nt;
		double[][] _xys = TU.xys;
		double[] _values = (double[]) TU.values;
		int[] npi=null;
		float y1,x2,y2,x3,y3;
		double[] _p0,_p1,_p2;
		for(i=0,j=0;i<Nt;i++)
		  {
			if (_values[i] <= 0) continue; // air/water elements etc

			npi = TU.nodes[i];
			// triangle  corners (relative to sea surface) are {X[i],Y[i]}, {X1[i],Y1[i]}  {X2[i],Y2[i]} and colour is TU.values[i]
			_p0 = _xys[npi[0]-1];
			_p1 = _xys[npi[1]-1];
			_p2 = _xys[npi[2]-1];
			
			// triangle colors
			c =(int)( 254.9999f*((lr[0][j]-vMin)/(vMax-vMin)));
			g2.setPaint(new Color(c,c,c));
			GeneralPath p = new GeneralPath(GeneralPath.WIND_EVEN_ODD);
			x1 = (float)(ws + w * (_p0[0]-Ymin)/(Ymax-Ymin));
			y1 = (float)(hs + h * (_p0[1]-zMin)/(zMax-zMin));
			p.moveTo(x1,y1);
			x2 = (float)(ws + w * (_p1[0]-Ymin)/(Ymax-Ymin));
			y2 = (float)(hs + h * (_p1[1]-zMin)/(zMax-zMin));
			p.lineTo(x2,y2);
			x3 = (float)(ws + w * (_p2[0]-Ymin)/(Ymax-Ymin));
			y3 = (float)(hs + h * (_p2[1]-zMin)/(zMax-zMin));
			p.lineTo(x3,y3);
			g2.fill(p);

			// triangle edges
			g2.setPaint(Color.black);
			g2.draw(new Line2D.Float(x1,y1,x2,y2));
			g2.draw(new Line2D.Float(x2,y2,x3,y3));
			g2.draw(new Line2D.Float(x3,y3,x1,y1));
			j++; // iterate on active triangles
		  }
	  }
	// inline "y" scale
	double tick_spacing = ticks.getTickSpacing(yG[0],yG[Ny],DEFAULT_N_Y_TICKS);
	//double range = ticks.getRange();
	int min_tick_count = ticks.getMinTickCount();
	int max_tick_count = ticks.getMaxTickCount();

	FontMetrics metrics = g2.getFontMetrics();
	double fHeight = metrics.getAscent()/2.0;
	double txtMargin = metrics.getAscent()/5.0;
	// black ticks & words
	g2.setPaint(Color.black);
	for (i=min_tick_count; i<=max_tick_count; i++) 
	  {
		x = (float)(tick_spacing * i);
		y_z =  ws + w*(x-yG[0])/line_max;
		if (y_z < ws|| y_z > (w+ws)) continue;
		g2.draw(new Line2D.Double(y_z,h+hs,y_z,h+hs+10));
		// words
		word = dFormat.format(x);
		g2.drawString(word,(int)(y_z-metrics.stringWidth(word)/2.0),(int)(h+hs+10+2.2*fHeight));
	  }

	// detail for external data (Genfields)
	if (Genfields!=null)
	  {
		// extremes of trans,rec footprint
		g2.setPaint(Color.red);
		for(i=0;i<2;i++)
		  {
			x = (i==0) ? Genfields.minS : Genfields.maxS;
			x = (float)(ws + w*(x-yG[0])/line_max);
			g2.draw(new Line2D.Double(x,hs,x,hs+h));
		  }
		Nx = Genfields.data.size();
		// Orange Transmitters
		g2.setPaint(Color.orange);
		for(i=0;i<Nx;i++)
		  {
			GenData D = Genfields.data.get(i);
			x = D.Ts;
			x = (float)(ws + w*(x-yG[0])/line_max);
			g2.draw(new Line2D.Double(x,0.75*hs,x,0.8*hs));
		  }
		// Cyan Receivers
		g2.setPaint(Color.cyan);
		for(i=0;i<Nx;i++)
		  {
			GenData D = Genfields.data.get(i);
			x = D.Rs;
			//z = Genfields.getZsea(x);
			//z = (float)(hs + h * (z-zMin)/(zMax-zMin));
			x = (float)(ws + w*(x-yG[0])/line_max);
			g2.draw(new Line2D.Double(x,0.85*hs,x,0.9*hs));
			//g2.draw(new Line2D.Double(x,z,x,z-10));
		  }
	  }

	// depth scale
	tick_spacing = ticks.getTickSpacing(zMin,zMax,DEFAULT_N_Z_TICKS);
	//range = ticks.getRange();
	min_tick_count = ticks.getMinTickCount();
	max_tick_count = ticks.getMaxTickCount();

	for (i=min_tick_count; i<=max_tick_count; i++) 
	  {
		z = tick_spacing * i;
		y_z =  hs + h*(z-zMin)/(zMax-zMin);
		if (y_z < hs|| y_z > (h+hs)) continue;
		// coloured time dashes
		g2.setPaint(Color.blue);
		g2.draw(new Line2D.Double(ws,y_z,ws+w,y_z));
		word = dFormat.format(z);
		// black words
		g2.setPaint(Color.black);
		g2.drawString(word,(int)(ws-metrics.stringWidth(word)-txtMargin),(int)(y_z+fHeight));
	  }


	// colorbar legend
	float cb_start,cb_height,cb_block_ht,cb_marg,xR,wordH;

	tick_spacing = ticksCB.getTickSpacing(vMin,vMax,15);
	min_tick_count = ticksCB.getMinTickCount();
	max_tick_count = ticksCB.getMaxTickCount();  

	xR = ws+w;
	cb_marg = 0.15f*(canvasWidth - xR);
	x = xR + cb_marg;
	x1 = canvasWidth - cb_marg;

	int Nzt = max_tick_count - min_tick_count+1;
	cb_start = canvasHeight/4.0f;
	cb_height = canvasHeight/2.0f;
	cb_block_ht = cb_height/Nzt;
	wordH = metrics.getHeight();
	float y=0;
	for (i=min_tick_count; i<=max_tick_count; i++) 
	  {
		z =  tick_spacing * i;
		y_z = (z-vMin)/(vMax-vMin);
		c =(int)(254.9999f * y_z);
		if (c<0 || c>255) continue;
		g2.setPaint(new Color(c,c,c));
		y = cb_height*(i-min_tick_count)/(float)Nzt + cb_start;
		g2.fill(new Rectangle2D.Float(x,y,x1-x,cb_block_ht));
		// word = cbFormat.format(Math.pow(10.0,z));
		word = cbFormat.format(z);
		//g2.setPaint((c<128) ? Color.white : Color.black);
		g2.setPaint(Color.red);
		g2.drawString(word,(int)((x+x1 - metrics.stringWidth(word))/2.0),
					  (int)(y+(wordH+cb_block_ht)/2.0));
		if (ymin<=0) ymin = y;
	  }
	ymax = y+cb_block_ht;

	// legend box
	g2.draw(new Line2D.Double(x,ymin,x,ymax));
	g2.draw(new Line2D.Double(x,ymax,x1,ymax));
	g2.draw(new Line2D.Double(x1,ymax,x1,ymin));
	g2.draw(new Line2D.Double(x1,ymin,x,ymin));
  }

  static final int rint(float x)
  {
	return (int)Math.rint((double)x);
  }

  public void keyTyped(KeyEvent e) 
  {
	char key = e.getKeyChar();
	if (key == 'q')
	  {
		cleanUpForwardModelServers();
		System.exit(0);
	  }
	else if (key == 'e')
	  {
		dumpEps();
	  }
  }
  public void keyReleased(KeyEvent e) {}
  public void keyPressed(KeyEvent e) {}
  

  /** 
	  Dump eps version of screen using HEP libraries, with default filename
  */
  public void dumpEps()
  {
	dumpEps(null);
  }
  /** 
	  Dump eps version of screen using HEP libraries, with supplied filename
  */
  public void dumpEps(String filename)
  {
	if (filename==null) filename = new String("EPSdump.ps");
	Properties p = new Properties();
	// p.setProperty("PageSize","A4");
	VectorGraphics g = null;
	try 
	  {
		g = new PSGraphics2D(new File(filename),this); 
	  } 
	catch (IOException ioe) 
	  {
		EH.warn("Couldn't open " + filename + " for eps output");
	  }
	// make sure text comes out as fonts
	p.setProperty(org.freehep.graphicsio.AbstractVectorGraphicsIO.TEXT_AS_SHAPES,"false");
	g.setProperties(p);

	g.startExport(); 
	this.print(g); 
	g.endExport();    
	EH.warn("Wrote EPS screen dump to "+filename);
  }

  

  public class SortableEMdata implements Comparable
  {
	int i_f,i_T,i_R; // indexes in original MARE data
	double f,dy,yT,yR;    // also original y coords
	float Ey,phase;

	/** sort modes by chisq, then fields */
	public int compareTo(Object o) 
	{ 
	  SortableEMdata d1 = this;
	  SortableEMdata d2 = (SortableEMdata)o;
	  if (d1.f != d2.f)
		{
		  // freq
		  return d1.f < d2.f ? -1 : 1;
		}
	  else if (d1.dy < d2.dy)
		{
		  return d1.dy < d2.dy ? -1 : 1;
		}
	  else 
		{
		  // don't care
		  return 1;
		}
	}
  }

  static class PQLookups
  {
	int jL,jR;
	double[] w; // weights
  }

  static class GenFields
  {
	int Ns;
	float minS,maxS;
	float rho_sea=-999.0f;
	ArrayList<GenData> data;
	Spline S;
	double[] s;
	double[] Zs;

	void setGenBathymetry()
	{
	  // set up Bathymetry
	  int i,j,N;
	  // spline on distinct receiver positions only as surrogates for seafloor
	  N = data.size();
	  float x=-Float.MAX_VALUE;
	  for(i=0,Ns=0;i<N;i++) 
		{
		  GenData D = data.get(i); 
		  if (D.Rs > x) 
			{
			  Ns++;
			  x=D.Rs;
			}
		}
	  // make splien from receiver coords
	  s=new double[Ns];
	  Zs=new double[Ns];
	  x=-Float.MAX_VALUE;
	  for(i=0,j=0; i<N; i++) 
		{
		  GenData D = data.get(i); 
		  if (D.Rs > x) 
			{
			  x=D.Rs;
			  s[j]=x; 
			  Zs[j]=D.Rz;
			  j++;
			}
		}
	  if (Ns>1) S = new Spline(s,Zs,Ns,0,0,new ErrorHandler()); // natural spline (zero curvature)	
	  // compute data sea_thicknesses
	  for(i=0; i<N; i++) 
		{
		  GenData D = data.get(i); 
		  x = (D.Ts+D.Rs)/2.0f; // midpoint
		  D.seathick_CMP = (float)getZsea(x);
		  //System.out.printf("CMP_DATA: %10g %10g %10g %10g %10g %10g %6g%n",D.V,D.dV,D.f,D.Ts,D.Rs,D.seathick_CMP,D.theight);
		}
	}

	double getZsea(double x)
	{
	  if (Ns==1) 
		{
		  return Zs[0];
		}
	  else
		{
		  if (x<=s[0]) return Zs[0];
		  else if (x>=s[s.length-1]) return Zs[Zs.length-1];
		  else return S.splint(x,false);
		}
	}

  }
  
  static class GenData
  {
	int type;
	float V;
	float dV;
	float r;
	float f;
	float az,rot,theight;
	float Tx,Ty,Rx,Ry,Ts,Rs,Tz,Rz;
	float seathick_CMP;
  }
  
  static class FELookup
  {
	int i; // model-triangle index
	double wt; // weight

	public FELookup(int i,double wt)
	{
	  this.i=i;
	  this.wt=wt;
	}
  }
} 