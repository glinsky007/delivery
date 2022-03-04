/**********************************************************************
Copyright (C) 2010, CSIRO,  all rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are
met:

  * Redistributions of source code must retain the above copyright notice,
    this list of conditions and the following disclaimer.
  * Redistributions in binary form must reproduce the above copyright notice,
    this list of conditions and the following disclaimer in the
    documentation and/or other materials provided with the distribution.
  * Neither the name of CSIRO nor the names of its
    contributors may be used to endorse or promote products derived
    from this software without specific prior written permission.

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

*************************************************************************/

package au.csiro.JamesGunning.CSEM.TwoDinversion;

import java.io.*;
import au.csiro.JamesGunning.lib.*; 

/**
   Return object containing fields from MARE2D output file
   @author James.Gunning@csiro.au
   @version 1.0, 30/4/2010
*/

public class MARE2DFields 
{
  ErrorHandler EH;

  // Publicly usable fields
  String filename;
  // transmitters, frequencies, receivers
  public int Nt,Nf,Nr;

  // transmitter Y,Zs
  public double[] Yt=null,Zt=null;  /* size Nt */

  // receiver x,y,zs
  public double[] Xr=null,Yr=null,Zr=null;  /* size Nr */

  // fields double[Nf][Nt][Nr];
  public double[][][] Ey_re=null;
  public double[][][] Ey_im=null;
  public double[] frequencies=null;

  public MARE2DFields()
  {
	// handle errors: can change how these are handled if desired
	EH = new ErrorHandler(); 
  } 
  
  // parser to pull out Ey fields (only) for MARE2DCSEM_2.0 or 3.0 format .csem files
  public boolean readMARE2Dfile(String file_name,int verbosity)
  {
	int j,k,iT,iF,Nmax=0;
	String s,s1;
	BufferedReader in=null;
	String[] sa;
	boolean gotHeader;
	int vers=2; // MARE2D version

	filename = file_name;
	try
	  {
		filename = filename;
		in = new BufferedReader(new FileReader(filename));
	  }
	catch (Exception e) 
	  {
		EH.warn(("Can't open file "+filename)); return false;
	  }
	try
	  {
		j=0; // line num
		gotHeader = false;
		while ((s=in.readLine()) != null)
		  {
			j++;
			s=s.trim();
			if (s.startsWith("#")) continue;
			sa = s.split("\\s+");     // split just at white space
			if (!gotHeader)
			  {
				s1 = sa[0].toLowerCase();
				if (s1.equals("mare2dcsem_2.0")) vers=2;
				else if (s1.equals("mare2dcsem_3.0")) vers=3;			  
				else 
				  {
					EH.warn((filename+" is not MARE2DCSEM_2.0 or 3.0 format")); return false;
				  }
				gotHeader = true;
				while ((s=in.readLine()) != null)
				  {					
					j++;
					s1 = s.trim();
					if (s1.startsWith("#")) continue;
					sa = s1.split("\\s+");
					if (sa.length>=3)
					  {
						Nt = Integer.parseInt(sa[0]);
						Nr = Integer.parseInt(sa[1]);
						Nf = Integer.parseInt(sa[2]);
						Ey_re = new double[Nf][Nt][Nr];
						Ey_im = new double[Nf][Nt][Nr];
					  }
					else 
					  {
						EH.warn((filename+" second format line not \"Nt Nr Nf..\"")); return false;
					  }
					break;
				  }
				if (s==null)
				  {
					EH.warn((filename+" missing second format line")); return false;
				  }
			  }
			else if (s.startsWith("[xTx, yTx, zTx, azimuth, dip]"))
			  {
				// trans locations
				Yt = new double[Nt];
				Zt = new double[Nt];
				for (k=0;k<Nt;k++,j++)
				  {
					if ((s=in.readLine()) != null)
					  {
						j++;
						sa = s.trim().split("\\s+");
						if (sa.length == 5)
						  {
							try
							  {
								Yt[k] = Double.parseDouble(sa[1]);
								Zt[k] = Double.parseDouble(sa[2]);
							  }
							catch (NumberFormatException e)
							  {
								EH.warn(("Line "+j+" of file " + filename+" has non-numbers")); return false;
							  }	
						  }
						else 
						  {
							EH.warn((filename+" site lines haven't 5 columns: "+s)); return false;
						  }
					  }
					else 
					  {
						EH.warn((filename+" missing transmitter line , transmitter "+(k+1))); return false;
					  }
				  }
			  }
			else if (s.startsWith("[xsite, ysite, zsite, siteslope]"))
			  {
				// receiver locations
				Xr = new double[Nr];
				Yr = new double[Nr];
				Zr = new double[Nr];
				for (k=0;k<Nr;k++,j++)
				  {
					if ((s=in.readLine()) != null)
					  {
						j++;
						sa = s.trim().split("\\s+");
						if (sa.length == 4)
						  {
							try
							  {
								Xr[k] = Double.parseDouble(sa[0]);
								Yr[k] = Double.parseDouble(sa[1]);
								Zr[k] = Double.parseDouble(sa[2]);
							  }
							catch (NumberFormatException e)
							  {
								EH.warn(("Line "+j+" of file " + filename+" has non-numbers")); return false;
							  }	
						  }
						else 
						  {
							EH.warn((filename+" site lines haven't 4 columns: "+s)); return false;
						  }
					  }
					else 
					  {
						EH.warn((filename+" missing site line, receiver "+(k+1))); return false;
					  }
				  }
			  }
			else if (s.trim().startsWith("[frequencies]"))
			  {
				// transmitter locations
				frequencies = new double[Nf];
				for (k=0;k<Nf;k++,j++)
				  {
					if ((s=in.readLine()) != null)
					  {
						j++;
						sa = s.trim().split("\\s+");
						try
						  {
							frequencies[k] = Double.parseDouble(sa[0]);
						  }
						catch (NumberFormatException e)
						  {
							EH.warn(("Line "+j+" of file " + filename+" has non-numbers")); return false;
						  }	
					  }
					else 
					  {
						EH.warn(filename+" missing frequencies, line "+j); return false;
					  }
				  }
			  }
			else if (s.trim().startsWith("nfreq by nTx blocks of site responses"))
			  {
				for (iF=0; iF<Nf;iF++)
				  {
					for (iT=0; iT<Nt; iT++)
					  {
						if ((s=in.readLine()) != null)
						  {
							j++;
							if (!s.trim().startsWith("Frequency") )
							  {
								EH.warn(("File "+filename+": line "+j+", expected Frequency # "+(iF+1)+"  Transmitter # "+(iT+1))); return false;
							  }
							for (k=0;k<Nr;k++)
							  {
								if ((s=in.readLine()) != null)
								  {
									j++;
									sa = s.trim().split("\\s+");
									if (   (vers==2 && sa.length == 24)  // version 2: 6 fields, Re, Im, first 12 total, second 12 primary
										   || (vers==3 && sa.length == 12))  // version 2: 6 fields, Re, Im, total only 
									  {
										try
										  {
											Ey_re[iF][iT][k] = Double.parseDouble(sa[2]);
											Ey_im[iF][iT][k] = Double.parseDouble(sa[3]);
										  }
										catch (NumberFormatException e)
										  {
											EH.warn(("Line "+j+" of file " + filename+" has non-numbers")); return false;
										  }	
									  }
									else 
									  {
										EH.warn((filename+" response lines haven't 12 columns: "+s)); return false;
									  }
								  }
								else 
								  {
									EH.warn((filename+" missing response lines")); return false;
								  }
							  }
						  }
					  }
				  }
			  }
		  }
		in.close();
		if (verbosity > 0) EH.warn("read "+filename);
	  }
	catch (Exception e) 
	  {
		EH.warn(("Can't open, decipher or close file "+filename)); return false;
	  }
	return true;
  }
} 