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



// Java demo code of how to drive MRF library only.
// Illustrates using MRF in 3D case - cleaning up a "noisy 3D image"
// Has nothing to do with seismic.

package au.csiro.JamesGunning.seismicfaciesinverter;
import java.io.*;
import static java.lang.Math.*;

// import au.csiro.JamesGunning.lib.util.Util; // for gdb

public final class ExampleMRFDriver3D
{
  int Nx = 30;
  int Ny = 20;
  int Nz = 20;
  int Nl = 4;
  boolean gdb=false;

  /** 
	  Sample driver from input streams etc
  */
  public static void main(String argv[])
  {
	ExampleMRFDriver3D e = new ExampleMRFDriver3D();
	e.work(argv);	
	System.out.printf("exiting\n"); 
  }

  int getPix(int i,int j,int k)
  {
	// pix indices scan along i,j,k; k fastest
	if (i<0 || (i>=Nx)) return -1;
	if (j<0 || (j>=Ny)) return -2;
	if (k<0 || (k>=Nz)) return -3;
	return k + j*Nz + i*Ny*Nz;
  }

   
  void work(String argv[])
  {
	float beta;
	int i,j,k,p,pp,iter,Np;
	int[] xnbrs,ynbrs,znbrs;
	float[] p_costs;
	float[] V_costs=null;

	// TD flag: illustrates how to add 
	// extra customized neighbour for z-coupling
	boolean TD = false;

	String usage="Usage: example3D [Nx>1]%n";
	int argc=argv.length+1;
	if (argc>1)
	  {
		if (argv[0].equals("-h")) 
		  {
			System.out.printf(usage);
			System.exit(0);
		  }
		else
		  {
			Ny=Integer.parseInt(argv[0]);
			if (Ny>0 && argc==2)
			  {
				Nz=Ny;
				Nx=2*Ny;   
			  }
			else
			  {
				System.out.printf(usage);
				System.exit(0);
			  }
		  }
	  }
	if (2l*(long)Nx*(long)Ny*(long)Nz > Integer.MAX_VALUE) {System.out.printf("Problem too big!\n");System.exit(1);}
	Np = Nx*Ny*Nz;  
	  
	// set up interface
	// (1) set up neighbour's indexing
	xnbrs = new int[Np];
	ynbrs = new int[Np];
	znbrs = new int[TD ? (2*Np) : Np];
	p=0;
	for(i=0;i<Nx;i++)
	  for(j=0;j<Ny;j++)
		for(k=0;k<Nz;k++,p++)
		  {
			// horizontal: i 
			pp = getPix(i+1,j,k);  xnbrs[p] = ((pp>=0) ? pp : -1);
			// j
			pp = getPix(i,j+1,k);  ynbrs[p] = ((pp>=0) ? pp : -1);
			// k
			pp = getPix(i,j,k+1);  
			if (!TD)
			  {
				znbrs[p] = ((pp>=0) ? pp : -1);
			  }
			else
			  {
				// pair of z-nbrs, distance 5 away
				znbrs[2*p] = ((pp>=0) ? pp : -1);
				int p_extra = getPix(i,j,k+5);  
				znbrs[2*p+1] = ((p_extra>=0) ? p_extra : -1);
			  }
		  }
	  
	// (2) set up *unrolled* arrays of costs, cost for pixel p, label l
	p_costs = new float[Np * Nl];
	double f,r,v;
	if (TD)
	  {
		// displaced neighbour costs
		// example showing induced periodic behavior
		V_costs = new float[Np * Nl * Nl];
		for(p=0,k=0;p<Np;p++)
		  {
			for(i=0;i<Nl;i++)
			  for(j=0;j<Nl;j++,k++) V_costs[k] = ((i-j)%4==0)? 0f: 2;
		  }
	  }
	// loop over big shoebox
	// inside we put "colour values" to represent 
	// 2 nested spheres and some slicing of the spheres
	// we add noise, and see if we can clean it up under the MRF
	pp=0;
	for(i=0;i<Nx;i++)
	  for(j=0;j<Ny;j++)
		for(k=0;k<Nz;k++)
		  {
			f = sqr(i-Nx/2.0)+sqr(j-Ny/2.0)+sqr(k-Nz/2.0);
			r = sqr(max(max(Nx,Ny),Nz)/4.0); // sqr of qtr box size
			for(int l=0;l<Nl;l++)
			  {
				if (f<r)  // big sphere
				  {
					if (f<r/4.0)  // small sphere
					  { 
						v = (l==2)? 0 : 1.0;   // slice small sphere in 2
					  }
					else
					  {
						// slice outer core for interest...
						if (j>Ny/2.0) v = (l==1)? 0 : 1.0; 
						else v = (l==3)? 0 : 1.0;
					  }
				  }
				else 
				  {
					v = (l==0)? 0 : 1.0; 
				  }
				// add noise
				//v += 0.0201*j; //
				v += 2.0*(Math.random()- 0.5);
				p_costs[pp]=(float)Math.abs(v);
				pp++;
			  }
		  }

	// needs weak smoothing
	beta=0.25f;
	// make room for "labels"
	byte[] labels = new byte[Np];
	// orderings flags
	final int[] impose_vert_ordering = new int[Nl];
	char code;
	
	/*
	  if (gdb)
	  {
		Util.writeGDBJavaScript();
		Util.getStdinUserPrompt();  // delay till user acknowledges (for debugging)
	  }
	*/

	float[] d_sm_ans=new float[2];
	int MAX_ALPHA_CYCLES=5;
	code = MRFOptimiser.solveOptimisationProblem(1,MAX_ALPHA_CYCLES,Np,Nl,xnbrs,ynbrs,znbrs,beta,beta,beta,
												 p_costs,V_costs,impose_vert_ordering,labels,d_sm_ans);
	System.out.printf("MRF optimiser returned (0=success) code=%d%n",(int)code);

	dump_binary(Nx,Ny,Nz,labels);
  }

  final double sqr(double x) 
  {
	return x*x;
  }

  // dump segmentation as binary floats
  void dump_binary(int Nx,int Ny,int Nz,byte labels[])
  {
	int i,j,k,kk;
	float x;
	byte[] bytes = new byte[4];
	BufferedOutputStream fO;

	try
	  {
		fO = new BufferedOutputStream(new FileOutputStream("image.bin"));
	  }
	catch (IOException ioe) 
	  {
		throw new RuntimeException("couldn't open image.bin for output");
	  }
	try
	  {
	
		for (i=0,kk=0;i<Nx;i++) 
		  {
			for (j=0;j<Ny;j++)  
			  {
				for (k=0;k<Nz;k++,kk++)
				  {
					int xint = Float.floatToIntBits((float)(int)labels[kk]);
					Util.typecastIntToBytes(xint,bytes,0);
					fO.write(bytes);
				  }
			  }
		  }
		fO.flush();
		fO.close();
	  }
	catch (IOException ioe) 
	  {
		throw new RuntimeException("couldn't write/close image.bin for output");
	  }
	System.out.printf("Wrote: image.bin %d %d %d\n",Nx,Ny,Nz);
	System.out.printf("This is an unrolled cube of Nx x Ny x Nz big-endian floats, Nz fastest.");
	System.out.printf("Try: (maybe with swapbytes) cat image.bin | trip sc=1 n1=%d n2=%d n3=%d\n",Nz,Ny,Nx);
  }
 
}
