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

public interface FaciesTrendInterface
{
  /**
	 This method must return an array of regression constants for each
	 facies, as valid for the spatial location X,Y associated with the
	 header word locations returned by the getX() getY() methods of
	 the traceProvider class. Calls to this may be multithreaded, so
	 implementations shouldn't rely on shared underlying arrays if the
	 constants in the arrays need to vary with X & Y. If they do, a
	 suggested design is to allocate a new array for each X,Y and let
	 the grbage collector clean up.
  */
  public FaciesTrend[] getNewTrends(int X,int Y);
  /**
	 return the number of facies
  */
  public int getNumberOfFacies();

  /**
	 Set the weight of the i-th facies in the initial hybrid Gaussian prior 
	 used in the first inversion pass
  */
  public void setInitialWeights(int i,double weight);

  /**
	 Return whether facies i has "active" ordering. 
	 Any pair of active facies f1,f2 will occur in a vertical sequence
	 with very low probability with f2 below f1. 
  */
  public boolean isFaciesOrderable(int i);

}