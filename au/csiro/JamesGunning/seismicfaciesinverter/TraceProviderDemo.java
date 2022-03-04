/*************************************************************************
This program module Copyright (C) 2010, Ikon Science AP Limited 
and is licensed under the following License.

Copyright (C) 2010, Ikon Science AP Limited. All rights reserved.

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

/**
   Example implementation ofTraceProvider using disk SU files, and a
   token dip/age structure constructed from a pick embedded in the
   "mark" header word 
*/
public class TraceProviderDemo implements TraceProvider
{
  String x_word,y_word;
  int k_top,k_start,x,y,i_tr=0;
  float[] _values=null;

  SuUtil.SuReader RAFreader;
  RandomAccessFile RAF = null;
  SuUtil.SuSegyFormat tr = null;

  /** 
	  Make a trace provider from a random access file.
	  x_word, y_word are names of *int* su header words
  */
  public TraceProviderDemo(String filename,String x_word,String y_word) throws Exception
  {
	try
	  {
		RAF = new RandomAccessFile(filename,"r");
	  }
	catch (IOException e) 
	  {
		System.err.println("couldn't open " + filename);
		throw e;
	  }
	RAFreader = new SuUtil.SuReader(RAF);
	tr = new SuUtil.SuSegyFormat();
	this.x_word = x_word;
	this.y_word = y_word;
	// defaults
	k_top=0;
	k_start=0; 
  }
	
  public float[] getTrace()
  {
	if (RAFreader.fgettr(tr) != 0)
	  {
		float[] values = tr.get_data_array();
		x = tr.get_int(x_word);
		y = tr.get_int(y_word);
		// set k_top by mark header word
		k_top = tr.get_short("mark");

		_values = values;
		i_tr++;
		return values;
	  }
	return null;
  }
	
  public int getX() 
  {
	return x;
  }
  public int getY() 
  {
	return y;
  }
  public int getStartIndex()
  {
	return k_start;
  }

  public int getTopIndex()
  {
	return k_top;
  }

  /** 
	  An example "age" constructed by offsetting from k_top.
	  Remember, must be monotonic increasing in k 
   */
  public float getAge(int k)
  {
	// (1) Silly example for the Thebe cross section, imposing "parabolic"
	// looking continuity for demo purposes 
	// double dy=(y-1566.0)/(3006.0-1566.0); // scaled y variable 0<dy<1
	// Add a parabolic age offset to the sample index
	// return -400f*(float)Util.sqr(dy-0.5) +k
	
	// (2) Silly example for the Sty cross section, imposing "parabolic"
	// looking continuity for demo purposes 
	//double dy=(y-12435)/(12435-12515); // scaled y variable 0<dy<1
	// Add a parabolic age offset to the sample index
	//return -4000f*(float)Util.sqr(dy-0.5);
	// return k+k_top;

	// (3) more conventional case, using k_top as gleaned from the "mark" word
	return k-k_top;
  }

  /**
	 size of array of samples to invert 
  */
  public int getLength()
  {
	if (_values!=null)
	  {
		return _values.length;	
	  }
	else
	  {
		return -1;
	  }
  }


  /** 
	  rewind the trace provider, so it starts feeding traces from the start again
  */
  public boolean rewind()
  {
	try
	  {
		RAF.seek(0);
	  }
	catch (IOException e) 
	  {
		System.err.println("couldn't rewind file"); return false;
	  }
	i_tr=0;
	return true;
  }
  
  /**
	 close any open files etc
  */
  public boolean finish()
  {
	if (RAF!=null)
	  {
		try
		  {
			RAF.close();
		  }  
		catch (IOException e) {throw new RuntimeException("couldn't close file");}
	  }
	return true;
  }
}