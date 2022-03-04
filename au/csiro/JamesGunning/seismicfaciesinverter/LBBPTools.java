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

import java.util.*;
import java.util.Arrays.*;

import static java.lang.Math.*;

public final class LBBPTools
{
  int Nf,verbosity;
  IOErrorHandler EH;
  boolean useX,useY,useZ;
  double[][] mess_N,mess_O;
  double[] prop;

  /** 
	  A sample driver showing how equivalent pseudo-abundances are set
	  by computing marginals on a stationary system with matching
	  betax/y/z etc, then adjusting the pseudo-abundance to match the
	  target abundance by bisection.  The kernel idea is writing down
	  the LBBP update/fixed-point equations at a node in an infinite
	  system at equilibrium. This engine can compute for 1D, 2D or 3D
	  systems.
	  
	  Usage example: 
	   java au.csiro.JamesGunning.seismicfaciesinverter.LBBPTools 2 XYZ .5,0.2 0.7
  */
  public static void main(String argv[])
  {
	int Nf=2,X=0,Y=0,Z=0;
	IOErrorHandler EH = new IOErrorHandler();  
	String s;
	double w0;
	double betaxy=0,betaz=0,frac=0.5,w1D;
	boolean show1D=false;
	if (!(argv.length == 4 || (argv.length==5 && argv[4].equals("-s"))))
	  {
		EH.die_err("Usage: Nf XYZ betaxy,betaz frac [-s]%n");
	  }
	else if ((argv.length==5 && argv[4].equals("-s"))) show1D = true;

	s= argv[0];
	try
	  {
		Nf = Integer.parseInt(s);
	  }
	catch (NumberFormatException e)
	  {
		EH.die_err(s +" is not an integer%n");
	  }
	if (Nf<= 0) EH.die_err("Nf values must be >0%n");

	s = argv[1];
	if (s.contains("X")) X=1;
	if (s.contains("Y")) Y=1;
	if (s.contains("Z")) Z=1;
	if (X==0 && Y==0 && Z==0) 
	  {
		EH.die_err("Usage: LBBPTools Nf XYZ betaxy,betaz frac [-s]%n where XYZ must have at least one of XYZ");
	  }

	s = argv[2];
	String[] sb = s.split(",");
	if (sb.length!=2) EH.die_err(s+": argument is not number,number%n");
	try
	  {
		betaxy = Double.parseDouble(sb[0]);
		betaz = Double.parseDouble(sb[1]);
	  }
	catch (NumberFormatException e)
	  {
		EH.die_err(s+" is not number,number%n");
	  }
	if (betaxy < 0 || betaz < 0) EH.die_err("beta values must be >=0%n");

	s = argv[3];
	try
	  {
		frac = Double.parseDouble(s);
	  }
	catch (NumberFormatException e)
	  {
		EH.die_err(s+" is not number%n");
	  }
	if (frac>=1 || frac <= 0) EH.die_err("fracvalues must be 0<frac<1 %n");

	LBBPTools L = new LBBPTools(1,Nf,X!=0,Y!=0,Z!=0,EH);
	w0 = L.setAbundance0ByFixedPoint(betaxy,betaxy,betaz,frac);
	EH.println("#frac required_w0 "+(show1D ? " 1D_Ising_result" : ""));
	EH.printf("%7f %7f",frac,w0);

	if (show1D && Nf==2)
	  {
		if (w0>=0) 
		  {	   
			double f1D, B,sinhB=w0;
			B = 0.5*log(w0/(1-w0));
			sinhB=sinh(B);
			f1D = 0.5*(1+sinhB/sqrt(exp(-2*betaxy)+sinhB*sinhB));
			EH.printf(" %7f",f1D);
		  }
	  }
	EH.printf("%n");
	// 
	if (false)
	  {
	  L.verbosity=0;
	  long tStart = System.nanoTime();
	  int N=100;
	  for(int i=0;i<N;i++)
		{
		  w0 = L.setAbundance0ByFixedPoint(betaxy,betaxy,betaz,frac);
		}
	  EH.warn("Solve time %5g ms%n",1e-6*(System.nanoTime()-tStart)/N);
	}
 }


  public LBBPTools(int verbosity,int Nf,boolean useX,boolean useY,boolean useZ,IOErrorHandler EH)
  {
	this.verbosity=verbosity;
	this.Nf=Nf;
	this.EH = EH;
	this.useX = useX;
	this.useY = useY;
	this.useZ = useZ;

	mess_N = new double[3][Nf];
	mess_O = new double[3][Nf];
	prop = new double[Nf];	
  }

  // Return required pseudo-abundance w_0 of label 0 
  // required to achieve equivalent stationary proportion frac0,
  // given MRF parameters as supplied
  // Facies labels have a MRF distribution
  // P(F) = \prod_i g_i(F_i)\prod_{j\sim i}u_{ij}(F_i,F_j) 
  // where the g_i(\cF_i) = w_0,                  F=0
  //                      = (1-w_0)/(Nf-1)        otherwise
  // and the spatial coupling is
  //         u_{ij}(F_i,F_j) = 1,                 F_i=F_j
  //                         = exp(-beta??),      F_i != F_j
  // and ?? denotes betaz for a vertical neighbour, betaxy otherwise

  public double setAbundance0ByFixedPoint(double betax,double betay,double betaz,double frac0)
  {
	// Fixed-point LBBP equations for Nf facies, state 0 privileged with abundance w0
	int i;
	double Vx,Vy,Vz,fL,fR,f=0,w0=0,eps=1e-3;

	this.Nf=Nf;
	
	Vx = exp(-betax);
	Vy = exp(-betay);
	Vz = exp(-betaz);

	// bisection root finding to get required pseudo-abundance to generate actual
	// marginal target abundance.
	fL=0;
	fR=1;

	for(i=0;i<100;i++)
	  {
		w0=(fL+fR)/2.0;
		f = getAbundance0(w0,Vx,Vy,Vz);
		if (verbosity>0) EH.printf("Bisection: fL= %7f fR= %7f f= %7f%n",fL,fR,f);
		if (f<frac0) fL=w0;
		else if (f>=frac0) fR=w0;
		if (abs(f-frac0) < eps) break;
	  }
	if ( abs(f-frac0) > eps) w0 = -1; // signal phase transition failure
	return w0;
  }

  // Fixed-point LBBP equations for Nf facies, state 0 privileged with abundance w0
  // Other states are interchangeable with pseudo-abundance (1-w0)/(Nf-1) each
  private final double getAbundance0(double w0,double Vx,double Vy,double Vz)
  {

	int i,k,p,q,dir,iK,MAXITS=1000;
	double w1,r,s,u,nrm,ep,EPS_TERM=1e-4;
	

	double alpha=0.5;

	w1 = (1-w0)/(Nf-1);

	for(dir=0;dir<3;dir++) Arrays.fill(mess_O[dir],1.0);

	for(i=0;i<MAXITS;i++)
	  {
		for(dir=0;dir<3;dir++)
		  {
			if (dir==0 && !useX) continue;
			else if (dir==1 && !useY) continue;
			else if (dir==2 && !useZ) continue;
			for(q=0,nrm=0;q<Nf;q++)
			  {
				// seek an i->j message, about state q
				r=0;
				for (p=0; p<Nf; p++)
				  {
					// neighbor product:
					s = 1.0f;
					// seek incoming message from k->i about state p 
					for(iK=0; iK<3; iK++) 
					  {
						if (iK==0 && !useX) continue;
						else if (iK==1 && !useY) continue;
						else if (iK==2 && !useZ) continue;
						u = mess_O[iK][p];  // iK runs over from direction
						s *= u;
						if (iK!=dir) s*=u;
					  }
					// transition potentials. s *= Vs[q][p];	
					// Ignore forbidden transitions
					if (q!=p)
					  {
						switch (dir)
						  {
						  case 0:
							{
							  s *= Vx; // x-nbrs
							  break;
							}
						  case 1:
							{
							  s *= Vy; // y-nbrs
							  break;
							}
						  default:     // z-nbrs
							{
							  s *= Vz; 
							}
						  }
					  }
					// MRF self-potential
					s *= (p==0) ? w0 : w1;
					r+=s;
				  }
				mess_N[dir][q] = r;
				nrm += mess_N[dir][q];
			  }
			if (nrm!=0) for(q=0;q<Nf;q++) mess_N[dir][q]/=nrm; 
		  }

		// marginals(must be normalised)
		for(dir=0;dir<3;dir++)
		  {
			for (q=0,r=0;q<Nf;q++) 
			  {
				// product over neighbours...				
				for(iK=0,s=1.0f; iK<3; iK++) 
				  {
					if (iK==0 && !useX) continue;
					else if (iK==1 && !useY) continue;
					else if (iK==2 && !useZ) continue;
					u = mess_N[iK][q];
					s *= (u*u);
				  }
				// MRF self-potential
				s *= (q==0) ? w0 : w1;
				prop[q] = s;
				r += s;
			  }
			// normalise
			for (q=0;q<Nf;q++) prop[q]/=r;
		  }
		// update message set. test for converging messages
		ep=0;
		for(dir=0;dir<3;dir++)
		  {
			for (q=0,r=0;q<Nf;q++) 
			  {
				ep = max(ep,abs(mess_O[dir][q] - mess_N[dir][q]));
				mess_O[dir][q] = alpha*mess_N[dir][q] + (1-alpha)*mess_O[dir][q];
			  }
		  }	  		  
		//EH.printf("Proportion control: max message eps= %6g%n",ep);
		if (ep<EPS_TERM) break;
	  }
	return prop[0];
  }
}
