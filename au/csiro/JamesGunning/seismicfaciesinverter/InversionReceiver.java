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

public interface InversionReceiver
{
  /**
	 Receive the inverted property arrays vp, vs, rho (all the same
	 length) at the spatial location keyed by x,y (can be used to
	 locate indexes in a receiving array, for example) If the
	 inversion was a failure, success will be false (e.g. for critical
	 Zoeppritz cases).
  */
  void takeProperties(int x, int y,float[] vp,float[] vs,float[] rho,boolean success);
  /**
	 Receive the inversion facies-label estimates labels[] (same
	 length as vp,vs,rho in takeProperties()) at the spatial location
	 keyed by x,y.
  */
  void takeLabels(int x, int y,byte[] labels);
   /**
	 Receive the inversion facies-probability estimates (same
	 length as vp,vs,rho in takeProperties()) at the spatial location
	 keyed by x,y. The array probs will be probs[Nsamples][Nfacies]
	 This is the array computed at the first pass, from
	 Bayes membership probabilities based on the solution centered on
	 the initial hybrid mean.
 */
  void takeProbabilities(int x, int y,float[][] probs,boolean success);
}
