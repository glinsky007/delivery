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
import static au.csiro.JamesGunning.seismicfaciesinverter.Util.sqr;
/**
   Collection of parameters etc that will be passed down to the Optimiser
   at each trace, for use in the initialisation phase of the code
*/
public class InitialisationHeuristics
{
  /**
	 Classify in first sweep of EM algorithm on marginal 
	 distribution of Zp (vp*rho) only. (i.e project the triple {vp,vs,rho}
	 to Zp subspace for assembling Bayes membership probabilities
  */
  public boolean classifyOnZpOnlyAtInit = false;

  /**
	 Use a few cycles of the approximate outer-loop EM algorithm per trace
	 to refine model before assembling costs for MRF phase. See docs.
  */
  public boolean useApproximateEMAtTraces = false;

  // Spread factors
  double spread_vp=1.0;
  double spread_vs=1.0;
  double spread_rho=1.0;

  // general spread factor for EM method
  double spread_EM = 1.0;

  // lattice spacing for maximum separation of step response (to be initialised)
  int dt_peak_sep=1; 
  
  // hacky factor to approximate effect of vs marginalisation 
  double mean_sq_angle_hack=0; 
  
  public InitialisationHeuristics(){}

  /**
	 Set the Hybrid spread factors for the prior. Recall the 
	 prior covariance is isotropic, with 1 std deviation set for each of
	 q = {vp,vs,rho} by getEstimatedDispersionRange(), as
	 
	 sigma_q = max(<q>+sigma_q) - min(<q>-sigma_q)

	 This should cover all clusters easily.
	 It is "boosted" by the factors spread_* in this class.
  */
  public InitialisationHeuristics(double vp,double vs,double rho)
  {
	// don't allow zeros
	double eps=0.01;
	spread_vp = max(eps,vp);
	spread_vs = max(eps,vs);
	spread_rho = max(eps,rho);
  }
  /**
	 Return the spread factor for vp in the initial hybrid
  */
  public double get_spread_vp() {return spread_vp;}
  /**
	 Return the spread factor for vs in the initial hybrid
  */
  public double get_spread_vs() {return spread_vs;}
  /**
	 Return the spread factor for rho in the initial hybrid
  */
  public double get_spread_rho() {return spread_rho;}


  // Compute mean-square stack angle
  void computeMSstackAngleHack(Stack[] s)
  {
	double mst=0;
	for(int i=0;i<s.length;i++) 
	  {
		mst += sqr(toRadians(s[i].angle_degrees));
	  }
	mean_sq_angle_hack = mst/s.length;
  }

  // Compute Wavelet spacing character based on supplied wavelet
  void computeWaveletandLatticeSpacingCharacter(float[] w_samples)
  {
	int i,j,Nw,n,ng;
	double[] W_pad;
  
	// Take FFT of wavelet stack 1 to estimate best sampling rate
	Nw = w_samples.length;
	n=Nw;
	ng=0;
	while ((n >>= 1) > 0 ) ng++;
	// In general Nw not a power of 2, so find the right n = 2^ng  bigger than Nw
	if (Nw != (1<<ng)) n=(1<<(ng+1));
	else  n = Nw;
	W_pad = new double[n];
	for(j=0;j<Nw; j++) W_pad[j] = (double)w_samples[j];

	DSP.realftZO(W_pad,n,1);

	// set the peak frequency from the fft-weighted index (first moment)
	// this is the "mean" frequency. If the spectrum is hump shaped, this will be a good guess
	double num=0,D=0,spec,max=0.0;
	for (i=2,j=1;i<=n/2;i+=2,j++)
	  {
		spec = sqr(W_pad[i])+sqr(W_pad[i+1]);
		num+=spec*j;  // first moment
		D+=spec;    // normalisation
	  }
	// approx peak_freq index
	double i_peak = (num/D);
	dt_peak_sep=(int)max(1,rint(n/(4*i_peak)));

	//System.out.println("Peak step-separation at index-offset "+dt_peak_sep);
  }
}