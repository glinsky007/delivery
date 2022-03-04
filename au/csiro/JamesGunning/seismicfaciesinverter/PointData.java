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
import java.util.*;
import java.util.Arrays.*;
import java.util.concurrent.*;
import static java.lang.Math.*;

import cern.colt.map.*;

import static au.csiro.JamesGunning.seismicfaciesinverter.SeismicFaciesInverter.InversionStyle.*;

public final class PointData implements Comparable<PointData>
{  
  /**
	 location in volume
  */
  public int I,J,K;   
  /*
	facies label (0,1..Nf-1)
  */
  public int F;

  //pixel index of this point in natural ordering on seismic lattice (not set by user)

  int i_p=-1; 

  /**
	 Comparator to sort by spatial location embedded in I,J,K
	 in order I,J,K
  */
  public int compareTo(PointData n)
  {
	int cmp = (I<n.I) ? -1 : ((I>n.I) ? 1 : ((J<n.J) ? -1 : ((J>n.J)? 1 : ( (K<n.K) ? -1 : ((K>n.K) ? 1 : 0)))));
	return cmp;
  }


  static PointData[] parsePointDataFiles(String filename)
  {
	BufferedReader in;
	String s;
	ArrayList<PointData> DataList = null;
	boolean haveOrder=false;

	IOErrorHandler EH = new IOErrorHandler(); 
	try 
	  {
		in = new BufferedReader(new FileReader(filename));
	  }
	catch (Exception e)
	  {
		EH.warn("Can't open file "+filename+"%n"); return null;
	  }
	try
	  {
		DataList = new ArrayList<PointData>();
		while ((s = in.readLine()) != null) 
		  {
			if (s.startsWith("#")) continue; // comment
			// line formats 
			// #=comments
			// i j k facies_index
			// i,j, correspond to seismic inline, crossline indexing as per getX() getY() methods
			String[] st = s.trim().split("\\s+");
			if (st.length==1 && st[0].equals("")) continue; // blank line
			if ((st.length <4))   // expect 4 numbers
			  {
				EH.warn("Can't parse numbers in data file %s (not 4 numbers!%n",filename);
				EH.warn("Line: %s%n",s);
				return null;
			  }
			PointData pd = new PointData();
			try
			  {
				pd.I = Integer.parseInt(st[0]);
				pd.J = Integer.parseInt(st[1]);
				pd.K = Integer.parseInt(st[2]);
				pd.F = Integer.parseInt(st[3]);
			  }
			catch (NumberFormatException e)
			  {
				EH.warn("Line containing "+s+" has unintelligible integer in "+filename);
				return null;
			  }
			DataList.add(pd);
		  }	  
	  }
	catch (Exception e)
	  {
		EH.warn("Can't read file "+filename); return null;
	  }
	try
	  {
		in.close();
	  }
	catch (Exception e)
	  {
		EH.warn("Can't close file "+filename); return null;
	  }

	// finally, turn ArrayList into simple PointData[] array , in place in Demo implementation.
	PointData[] pointData = DataList.toArray(new PointData[DataList.size()]);

	return pointData;
  }
}