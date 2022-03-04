package au.csiro.JamesGunning.CSEM.TwoDinversion;

import java.io.*;
import java.nio.*;
import java.util.*;
import static java.lang.Math.*;

import cern.colt.map.*;
import cern.colt.matrix.*;
import cern.colt.matrix.impl.*;  
import cern.colt.matrix.linalg.*;
import cern.colt.list.*; 
import cern.jet.math.*;
 

import au.csiro.JamesGunning.lib.OptionsParser;
import au.csiro.JamesGunning.lib.*; 
import au.csiro.JamesGunning.lib.Numerical.DenseFloatMatrix2D;
import au.csiro.JamesGunning.lib.util.*;
import au.csiro.JamesGunning.lib.util.Util.*;
import au.csiro.JamesGunning.CSEM.OneDinversion.*;


import static au.csiro.JamesGunning.lib.util.MathUtil.*;


/** 
	Approximate 2D modeller for inline data base don mixed phase/eikeonal ideas
	@author James.Gunning@csiro.au
	@version 1.0, 10/2/2008
*/


public class Approx2DModeller
{
  au.csiro.JamesGunning.lib.ErrorHandler EH;
  Date date = new Date();
  String classname=null;
  float yE=100000f, yT=0f;

  // data
  int nd, ndp;
  float[] d, sd;         // size nd
  float[] dm_back;

  int Ninterp;
  float dm_array[][];  // [Ninterp+1][nd]
  float logRpeak; 

  // model
  int np;
  float[] pm;       // size np
  float[] dm;       // size nd
  DenseFloatMatrix2D dp;

  // 
  int nlayer;
  int[] iff;
  float[] rho,thickf;  

  static double MU0=4*PI*1e-7;

  /** 
	  main driver from command line
  */
  public static void main(String argv[]) 
  {
	Approx2DModeller AM = new Approx2DModeller();
	ErrorHandler _EH = AM.EH;

	// Parse basic requirements and extra options
	OptionsParser options = new OptionsParser("Approx2DModeller",AM.EH);
	options.addLicense(DeliveryLicense.license_text);
	options.addVersion(VersionNumber.versionNumber);
	options.addSpielText("Approx2DModeller blah...");

	options.addOption(null,"-e",1,"float","edge(m)","test-case edge of disk (absolute y coord)");
	options.addOption(null,"-T",1,"float","location(m)","test-case transmitter y coord (absolute y coord: default 0)");

	// parse options
	options.parseOptions(argv,true);
	if (options.isOptionSet("-e"))
	  {
		AM.yE = options.getOptionFloat("-e",0);
	  }
	if (options.isOptionSet("-T"))
	  {
		AM.yT = options.getOptionFloat("-T",0);
	  }
	AM.runRasterModel();
	//AM.run();
  }

  public Approx2DModeller()
  {
	// handle errors: can change how these are handled if desired
	EH = new au.csiro.JamesGunning.lib.ErrorHandler(); 
	classname = ((new Throwable()).getStackTrace())[0].getClassName();
  }


  void run()
  {
	int i,j,k;
	float x;
	int nFreqs=3;
	float Xmax=15000,Xmin=1000,dX=500;

	int nPerFreq = (int)((Xmax-Xmin)/dX+0.5);

	nd = nFreqs*nPerFreq * 2;  // Amp + phase

	d = new float[nd];
	dm = new float[nd];
	dm_back = (float[])d.clone();
	float[] freqs = new float[nd];
	dp = new DenseFloatMatrix2D(6,nd);   

	nlayer = 3;
	np = nlayer;
	pm = new float[np];
	iff = new int[np];

	thickf = new float[nlayer+1];
	rho = new float[nlayer+1];

	thickf[0]=1000;
	thickf[1]=1000;
	thickf[2]=100;
	thickf[3]=1000;


	for (i=0;i<np;i++) iff[i]=i+1;

	// sea water
	rho[0]=0.30f;

	for (i=0,k=0;i<nFreqs;i++)
	  {
		float f = 0.25f+i*0.25f; // .25,.5,.75
		for(j=0;j<nPerFreq;j++)
		  {
			x = Xmin+j*dX;
			for (int type=1;type<=2;type++,k++)
			  {
				dp.setQuick(0,k,type);     // type 1=|E|, 2 =phase
				dp.setQuick(1,k,x);        // range
				dp.setQuick(2,k,f);        // freq.
				dp.setQuick(5,k,30f);      // trans. height.
			  }
		  }
 	  }

	// typical model
	ScrippsLegacyModelInterface.setSimpleModelPointersNative(np, nlayer, thickf,rho,iff);

	// background
	pm[0]=0f;
	pm[1]=0f;
	pm[2]=0f;



	ScrippsLegacyModelInterface.formod(np,nd,pm,dp.elements,dm_back,d);
	// background response in dm_back[]

	// foreground (anomaly)
	pm[0]=0f;
	pm[1]=2f;
	pm[2]=0f;

	ScrippsLegacyModelInterface.formod(np,nd,pm,dp.elements,dm,d);
	// 1D anomaly response in dm[]

	// array of foreground models for interpolation
	Ninterp=20;
	dm_array=new float[Ninterp+1][nd];
	logRpeak=2.0f;
	for(i=0;i<=Ninterp;i++)
	  {
		pm[1]=logRpeak*i/(float)Ninterp;
		ScrippsLegacyModelInterface.formod(np,nd,pm,dp.elements,dm_array[i],d);
	  }
	ScrippsLegacyModelInterface.releaseSimpleModelPointersNative(thickf,rho,iff);

	writeResponse();
  }

  void writeResponse()
  {
	int i,j;	
	float f,y,y_rec=0f,zAnom,ph,phE=0f,phApp=0f,sig,S=0f,Eyback,Ey,yL,yR,wt,jf;
	double EyE=0;
	boolean found;
	PrintWriter out;
	String filename;

	filename = "Approx2Dresponse.A2D";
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

	zAnom=1000f;
	// yE=5000f;  // edge of slab!
	boolean CMPstyle=true, CMPaveraging=true;;
	double sig_sea=1.0/rho[0];
	sig = (float)pow(10,pm[0]);  // overburden 
	for (i=0;i<nd;i+=2)
	  {
		y = dp.getQuick(1,i); // range y
		f = dp.getQuick(2,i); // freq.	  
		Eyback = dm_back[i];
		Ey = dm[i];
		y_rec = yT+y;
		if (CMPstyle)
		  {
			double yMid;
			yMid = (y/2) + yT;

			if (CMPaveraging)
			  {
				wt = min(max((yE-yT),0),y)/y;          // spatial average
				double logRmean = logRpeak * wt + 0.0*(1-wt);
				jf = (float)(Ninterp*logRmean/logRpeak);
				j = (int)jf;
				wt = (float)(jf - j);            // interpolation lookup weight
				EyE = Math.exp((1-wt)*Math.log(dm_array[j][i]) + wt * ( (j<Ninterp) ? Math.log(dm_array[j+1][i]) : 0));
			    phE = phApp = (1-wt)*dm_array[j][i+1] + wt * ( (j<Ninterp) ? dm_array[j+1][i+1] : 0);
			  }
			else
			  {
				if (yMid > yE)
				  {
					// off-edge. Use background
					EyE = Eyback;
					phE = phApp = dm_back[i+1];
				  }
				else 
				  {
					// over resistor. Foreground
					EyE = Ey;
					phE = phApp = dm[i+1];
				  }
			  }
		  }		
		else
		  {
			// phase correction beyond resistor edge
			if (yE >= yT)
			  {
				// slab under transmitter
				if (y_rec > yE)
				  { 
					// background path diff
					S = (float)sqrt(sqr(zAnom)+sqr(y_rec-yE)) - zAnom;
					ph = (float)toDegrees(S * (float)sqrt(sig*PI*f*MU0));
					// find edge amplitude and phase, corresponding to receiver at offset yE
					// linear search backward: offsets ordered as increasing
					for (j=i,found=false;j>=0;j-=2)
					  {
						yL = dp.getQuick(1,j)+yT;
						if ((dp.getQuick(2,j) == f) && (yL <= yE))
						  {
							found=true;
							yR = dp.getQuick(1,j+2)+yT;
							wt = (yR-yE)/(yR-yL);
							// linearly interpolate phase
							phE = wt*dm[j+1]+(1-wt)*dm[j+3];
							// & log interpolate field
							EyE = Math.exp(wt*Math.log(dm[j])+(1-wt)*Math.log(dm[j+2]));
							break;
						  }
					  }
					if (!found) EH.die_err("Edge-finder error 1");
					phApp = phE+ph;
				  }
				else 
				  {
					// remember also last phase (will recall value at edge)
					phE = dm[i+1];
					phApp = dm[i+1];
					EyE = dm[i];
					S=0;
				  }
			  }
			while (phApp>180.0) phApp-=360;
		  }
	
		double sea_skin = sqrt(1.0/(PI * f * MU0 * sig_sea));
		// 1.58 here is magic boost from typical sea (rho=0.3) over 1 ohm-m half space
		// rest of expression is std air wave guy
		double Eyair = 1.58* Math.exp(-((2*thickf[0]-30.0))/sea_skin)/(2*PI*sig_sea*cube(y));
		// EH.printf("%g %g %g%n",y,dm[i],Eyair)
			
		// 2) Custom A2D format
		float AIR_THRESH = 2.0f;
		double Ey_approx = EyE * pow(zAnom/(zAnom+S),1.0)*Math.exp(-S/sqrt(1.0/(PI * f * MU0 * (1.0/rho[1]))));
		int isAir = (AIR_THRESH*Eyair > Ey_approx) ? 1 : 0;
		out.printf("%15.5g %15.5g %15.5g %4d %15.5g %15.5g %15.5g %15.5g%n",y_rec,yT,f,isAir,Ey_approx,phApp,Ey,Eyback); 
	  }
	out.close();
	EH.printf("Wrote %s%n",filename);
  }
}