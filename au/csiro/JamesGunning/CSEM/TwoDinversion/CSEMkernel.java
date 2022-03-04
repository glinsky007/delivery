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
import au.csiro.JamesGunning.lib.util.*;
import au.csiro.JamesGunning.lib.util.Util.*;

/**
   @author James.Gunning@csiro.au
   @version 1.0, 30/4/2010
*/

public class CSEMkernel
{
  public static native void forwardModelPlusJac(int doJac,                                        // 0 or 1 
												int Nl,float[] thicks,float[] chisq,float[] sigh, // model		   
												int type,float range,float freq,float tHeight,    // info for single datum
												float[] dm,float[] J_trans_work);                 // dm[nd],  J_trans_work[np][nd] (=NULL if not required)


  /**
	 Location of native library builds wrt root of java packages.
	 This location contains builds in the directories<p>

	 RelativeDir/Linux-i686-unknown/libCSEM1DanisoKernel.so,<p>

	 etc etc
  */
  public static final String RelativeDir = "au/csiro/JamesGunning/CSEM/TwoDinversion";
  /*
	name of library
  */
  public static final String libName = "libCSEManisoKernel";

  private static boolean haveNativeLibrary = true;

  /** Load JNI library, using explicit full path name for library */
  static 
  {
	String path;


	// Resolve absolute name to this class
	try
	  {
		ClassLoader loader = Thread.currentThread().getContextClassLoader();
		path = loader.getResource(RelativeDir).toURI().getPath();
	  }
	catch (Exception e) 
	  {
		System.err.println("ClassLoader-error: "+e);
		path="";
	  }

	path = path + File.separatorChar + JNIPathUtil.getJNILibraryPath(libName,null);


	try
	  {
		System.err.println("Trying to load: "+path);
		System.load(path);
	  }
	catch (SecurityException se) 
	  {
		haveNativeLibrary=false;
		System.err.println("Native c kernel not accessible");
		System.exit(1);
	  }
	catch (UnsatisfiedLinkError le) 
	  {
		haveNativeLibrary=false;
		System.err.println("\nError: "+le.toString()+"\n");
		System.err.println("\nNative c kernel interface not available. Try rebuilding.");
		System.exit(2);  
	  } 
  }
  
  public CSEMkernel()  {}
  
  final void forwardModelPlusJac(int doJac,                                        // 0 or 1 
								 float[] thicks,float[] chisq,float rho_sea,float[] pm,   // model		   
								 int type,float range,float freq,float tHeight,    // info for single datum
								 float[] dm,float[] J_trans_work)                // dm[nd],  J_trans_work[np][nd] (=NULL if not required)
  {
	// First, convert pm[i] = log10(rho) to sigh values, for subsea layers (sigh[1...Nl-1])
	int Nl = thicks.length;
	float[] sigh = new float[Nl];

	sigh[0]=1.0f/rho_sea;
	for(int i=1;i<Nl;i++) sigh[i] = (float)Math.pow(10.0,-pm[i-1]);      // sigh indexed including sea
	//for(int i=1;i<Nl;i++) 	System.out.printf("%d %g\n",i,sigh[i]);
	CSEMkernel.forwardModelPlusJac(doJac,Nl,thicks,chisq,sigh,   // model		   
								   type,range,freq,tHeight,      // info for single datum
								   dm,J_trans_work);
  }
}
