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

/* 
   Demo class to show how to provide trend constants. These are
   initially read from a simple flat ascii file. A very simple
   implementation of the required function to provide new trend
   arrays at different spatial locations is also furnished 
*/
public final class FaciesTrendInterfaceDemo implements FaciesTrendInterface
{
  public FaciesTrend[] FaciesTrends=null;
  /**
	 Simple spatially constant implementation, returning always a
	 constant structure read from a file. In general, here, we can
	 update all the regression constants (for each facies) at a new
	 x,y, allocate a new array etc, then pass it back. If so, make
	 sure the initial weight member is assigned so the sum of the
	 weights is 1, and they are consistent with previous values etc.	 
  */
  public FaciesTrend[] getNewTrends(int X,int Y)
  {
	return FaciesTrends;
  }
  /**
	 return number of facies
  */
  public int getNumberOfFacies()
  {
	return FaciesTrends.length;
  }

  /**
	 return whether facies ordering is "active" for this facies
	 Any pair of active facies f1,f2 will occur in a vertical sequence
	 with very low probability with f2 below f1. 
  */
  public boolean isFaciesOrderable(int i)
  {
	return FaciesTrends[i].makeOrderable;
  }

  /**
	 Set the weight of the i-th facies in the initial hybrid prior
	 used in the first pass of the optimiser. The weights
	 passed to this routine must sum to 1 over all the facies.
  */
  public void setInitialWeights(int i,double weight)
  {
	FaciesTrends[i].initialWeight = weight;
  }

  /** 
	  Parse simple ascii file which has list of facies with regression coefficients for
	  statistical coupling between vp, vs, and rho listed in each line, as per documentation.
	  Number of facies used will be the number of lines in this file. 
	  # Comments permitted
	  Formats, per facies/line is
	  Ap Bp As Bs Arho Brho	[order]  
  */
  boolean parseTrendsFiles(String filename)
  {
	BufferedReader in;
	String s;
	ArrayList<FaciesTrend> FaciesTrendsList = null;
	boolean haveOrder=false;

	IOErrorHandler EH = new IOErrorHandler(); 
	try 
	  {
		in = new BufferedReader(new FileReader(filename));
	  }
	catch (Exception e)
	  {
		EH.warn("Can't open file "+filename+"%n"); return false;
	  }
	try
	  {
		FaciesTrendsList = new ArrayList<FaciesTrend>();
		while ((s = in.readLine()) != null) 
		  {
			if (s.startsWith("#")) continue; // comment
			// line formats 
			// #=comments
			// Ap Bp sig_p As Bs sig_s Arho Brho sig_rho (coefficients in regressions as per docs)
			String[] st = s.trim().split("\\s+");
			if (st.length==1 && st[0].equals("")) continue; // blank line
			haveOrder = (st.length ==10);
			if ((st.length != 9) && !haveOrder)   // expect 9 numbers [+ flag]
			  {
				EH.warn("Can't parse numbers in trends file %s (not 9 numbers [+flag])!%n",filename);
				EH.warn("Line: %s%n",s);
				return false;
			  }
			FaciesTrend FT = new FaciesTrend();
			try
			  {
				FT.Ap =    Double.parseDouble(st[0]);
				FT.Bp =    Double.parseDouble(st[1]);
				FT.sigp =  Double.parseDouble(st[2]);
				FT.As =    Double.parseDouble(st[3]);
				FT.Bs =    Double.parseDouble(st[4]);
				FT.sigs =  Double.parseDouble(st[5]);
				FT.Arho =  Double.parseDouble(st[6]);
				FT.Brho =  Double.parseDouble(st[7]);
				FT.sigrho= Double.parseDouble(st[8]);
				if (haveOrder)
				  {
					// read ordering flag
					int ord= Integer.parseInt(st[9]);
					if (ord != 0) FT.makeOrderable = true;
				  }
			  }
			catch (NumberFormatException e)
			  {
				EH.warn("Line containing "+s+" has unintelligible number in "+filename);
				return false;
			  }
			FaciesTrendsList.add(FT);
		  }	  
	  }
	catch (Exception e)
	  {
		EH.warn("Can't read file "+filename); return false;
	  }
	try
	  {
		in.close();
	  }
	catch (Exception e)
	  {
		EH.warn("Can't close file "+filename); return false;
	  }

	// finally, turn ArrayList into simple Array, in place in Demo implementation.
	FaciesTrends = FaciesTrendsList.toArray(new FaciesTrend[0]);
	return true;
  }

}