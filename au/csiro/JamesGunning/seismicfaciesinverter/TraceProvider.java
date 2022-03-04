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

public interface TraceProvider
{
  /**
	 Return seismic amplitude (imaged constant angle reflectivity)
	 sample array
  */
  public float[] getTrace();
	
  /** 
	  return x position of current trace
  */
  public int getX();
  /** 
	  return y position of current trace
  */
  public int getY();

  /**
	 return length of sub-array of samples to invert 
  */
  public int getLength();
  /**
	 return start index of window to be inverted in array
	 from getTrace()
  */
  public int getStartIndex();
  /**
	 get the "geological" age of the k-th sample in
	 the current array y[] = getTrace()
	 The MRF setup will couple the k-th sample to sample k' on a
	 neighbouring trace whose getAge(k')
	 is the closest to getAge(k). See the writeup discussion.
  */
  public float getAge(int k);
  /** 
	  rewind the trace provider, so it starts feeding traces from the start again
  */
  public boolean rewind();
  /**
	 close any open files etc
  */
  public boolean finish();
}