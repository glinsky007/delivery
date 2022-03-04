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
import static java.lang.Math.*;



public final class Stack
{
  public String stack_filename;
  public double angle_degrees;

  /**
	 Wavelet data
  */
  /**
	 not necessarily required, except for say standalone demo code
  */
  public String wavelet_filename; 

  /**
	Important. Arrays of wavelet sample values. This should be of 
	minimal length, i.e. driving programs must cull any zero coda or precursor
	Will expect ns = values.length
  */
  float[] values=null;
  /**
	 Important. Number of precursor samples (number of wavelet samples with sample-time < 0)
  */
  int n_precursor=0;

  /**
	 Important RMS noise amplitude in inversion calculation
  */
  double noise_RMS;  

  /**
	 simple constructor
  */
  Stack(String stack_filename,String wavelet_filename,double angle_degrees)
  {
	this.stack_filename  =stack_filename;
	this.wavelet_filename = wavelet_filename;
	this.angle_degrees = angle_degrees;
	this.noise_RMS=1.0; // non-zero default
  }


  /**
	 A method useful as a demo in showing how to fill the values and precursor
	 fields from big-endian SU files.

	 Open up an SU bigendian file contain the wavelet, fill sample
	 values and set important wavelet-related class fields. These are:

	 values[]    <- samples array, of minimal length, i.e. chop off any zero coda etc!  
	 n_precursor <- Number of -ve time samples in values[]
	 noise_RMS   <- RMS noise amplitude of this stack to be used in inversion
  */
  boolean readAndSetUpWaveletFromSUFile(String filename)
  {
	float f1;
	int ns,j;
	short drt;
	RandomAccessFile w_in;
	
	IOErrorHandler EH = new IOErrorHandler();
	SuUtil.SuSegyFormat tr = new SuUtil.SuSegyFormat();

	try
	  {
		w_in = new RandomAccessFile(wavelet_filename,"r");
	  }
	catch (IOException e) 
	  {
		EH.warn("Couldn't open "+wavelet_filename+"%n"); 
		throw new RuntimeException("couldn't open " + wavelet_filename); 
	  }
	SuUtil.SuReader rdr = new SuUtil.SuReader(w_in);
	// read wavelet samples & set up important size & precursor length from trace (usually only one trace if sane!)
	if (rdr.fgettr(tr) != 0)
	  {
		if ((f1 = tr.get_float("f1")) !=0.0)
		  {
			// set precursor by f1
			f1 = f1;
		  }
		else if ((drt = tr.get_short("delrt")) != 0) // delrt in ms
		  {
			// set precursor by delrt
			f1 = drt/1000.0f;
		  }
		// load samples
		if ((ns = tr.get_short("ns")) != 0)
		  {
			// read data  from trace. Allocates array values[] of size ns
			values = tr.get_data_array();
			// scale noise suitably
			for(j=0,noise_RMS=0.0; j<ns; j++) noise_RMS = max(noise_RMS,(double)abs(values[j]));
			// expect <amplitude > ~ 0.1 * max(wavelet), so, guess, for 10:1 SNR,...
			noise_RMS *=0.1;     // typical amplitude
			double NSRATIO = .1; // 0.1
			noise_RMS *= NSRATIO;
			EH.printf("NOTE:! Noise rms set as %g (S/N ratio = %.2g)%n",noise_RMS,1.0/NSRATIO);
		  }
		else
		  {
			EH.warn("No samples in " + wavelet_filename); return false;
		  }
		// compute number of precursor samples
		double delta_t_true = ((double)tr.get_short("dt"))*1e-6;
		n_precursor = (int)rint(-f1/delta_t_true);
		
		// close file
		try { w_in.close();}
		catch  (IOException e)
		  { 
			EH.warn("couldn't close "+wavelet_filename+"%n"); return false;
		  }
	  }
	return true;
  }
}
