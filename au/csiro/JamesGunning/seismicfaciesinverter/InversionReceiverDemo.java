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
import static java.lang.Math.*;
import java.awt.image.*;

/**
   An example implementation of the "receiver" class that implements
   InversionReceiver, i.e. accepts inversions for the properties vp,
   vs,rho and facies labels.  Remember these are fed out from the
   inversion engine, sometimes not in trace order (multithreading),
   and here you have the opportunity to capture and do something
   useful with them. 

   The critical methods are takeProperties() and takeLabels(),
   both of which are called with integer fields showing where in the
   inversion volume they belong.  They x and y correspond exactly to
   the x and y of the TraceProvider class, as returned by methods
   getX() and getY(). They will usually correspond to seismic header
   words with integer values like cdp, ep, tracl, or fldr.
   

   Here, in this example, we just store everything, allowing lookups
   to places via a double-keyed HashMap on the trace locations via
   String keys like "x_y".  This will be OK for small-medium size problems.
   If the system is large, here we might like
   to write things off to disk etc, to avoid heap bloating.

   The method doDemoInversionDump() is an example post-inversion
   process, showing something "useful" one might do with the inverted
   results; in this case, dump raster images of vp vs rho, and the
   labelling.

*/
public class InversionReceiverDemo implements InversionReceiver
{
  // TreeMap based collection of results. Ensures asynchronous inversion results
  // (from multithreaded inverter) end up in correct x_y order, as
  // dictated by String ordering from a hash key x_y
  Map<String,InvData> map;

  private int Nf=0;  // note number of facies when reading probabilities

  public InversionReceiverDemo()
  {
	// concurrent version of TreeMap
	map = new java.util.concurrent.ConcurrentSkipListMap<String,InvData>(new XYcomparator());
  }

  /**
	 Accept the properties vp,vs,rho (all of same length) at the
	 trace location keyed by x,y. Underlying arrays may evaporate, so
	 probably wise to clone or copy.
	 If inversion was a failure ( e.g. physics of Zoeppritz goes critical), 
	 success must be false. In this demo, we don't do anything useful with the failed
	 traces, or treat them in any special way. They will come in with placeholder
	 mean values from the rock-physics
   */
  public void takeProperties(int x, int y,float[] vp,float[] vs,float[] rho,boolean success)
  {
	InvData data=null;
	String s = String.format("%d_%d",x,y);  // use this to ensure sort order is increasing

	float[] _vp = vp.clone();
	float[] _vs = vs.clone();
	float[] _rho = rho.clone();

	if ((data = map.get(s))==null)
	  {
		data = new InvData(_vp,_vs,_rho,x,y);
		map.put(s,data);
	  }
	else
	  {
		data.vp = _vp;
		data.vs = _vs;
		data.rho = _rho;
		data.x=x;
		data.y=y;
	  }
  }

  /**
	 Accept the probabilities array p[Nm][Nf] at the trace location
	 keyed by x,y. This is the array computed at the first pass, from
	 Bayes membership probabilities based on the solution centered on
	 the initial hybrid mean.  Underlying arrays may evaporate, so
	 probably wise to clone or copy. The array probs will be
	 of form probs[Nsamples][Nfacies].
   */
  public void takeProbabilities(int x, int y,float[][] probs,boolean success)
  {
	InvData data=null;
	String s = String.format("%d_%d",x,y);  // use this to ensure sort order is increasing

	float[][] _pr = probs.clone();
	for(int i=0;i<probs.length;i++) _pr[i]=probs[i].clone();

	if ((data = map.get(s))==null)
	  {
		// should never happen
		System.err.println("Can't account probabilities in takeProperties()");
	  }
	else
	  {
		data.probs = _pr;
	  }
  }


  /**
	 Accept the facies labels (same length as vp,vs,rho) at the trace
	 location keyed by x,y. Can be expected to be called only after a
	 takeProperties() call has already occurred with the same x,y.
	 Underlying labels array may evaporate, so probably wise to clone or
	 copy.
   */
  public void takeLabels(int x, int y,byte[] labels) 
  {
	InvData data=null;
	String s = String.format("%d_%d",x,y);
	byte[] _labels = labels.clone();

	if ((data=map.get(s))==null)
	  {
		// this should never happen, but...
		data = new InvData(null,null,null,0,0);
		map.put(s,data);
	  }
	// should always go straight here
	data.labels = _labels;
  }

  /**
	 A very simple example of something to "do" with the inversions,
	 once everything is finished. Of course, you can "do" whatever you like!

	 Here, we do 2 things.

	 (1) "unroll" the inversion values and dump them to grayscale
	 pnm files.  This will look OK for a 2D line, (but a bit silly for
	 3D). Also, it flattens the top of the images along the surface of
	 k_start from the TraceProviders() Nf is number of labels possible
	 (labels will be in [0...Nf-1])

	 (2) dump them as raw big endian floats into a binary cube. if the
	 original data came from a regular rectangular parallelpiped, this can be easy
	 to visualize with some 3rd party app.
  */
  void doDemoInversionDump(String image_filename_prefix, int Nf,boolean haveProbs)
  {
	int p,j,k,l=0,Nxy=0,Nzmax=0,i_p,x_old,Nx=0,Ny=0,Nz;
	float v_max,v_min,s,U;
	float[] f=null;
	byte[] bytes=new byte[4];
	String suff;
	String[] suffix={"vp","vs","rho","label"};
	InvData data;
	BufferedOutputStream fp,fO;
	Iterator itr;
	Collection<InvData>coll = map.values();

	int Nimages = 4;
	if (haveProbs) Nimages+=Nf;
	for(i_p=0;i_p<Nimages;i_p++)
	  {
		// scan for size of image and data range of vp,vs,rho
		if (i_p!=3)
		  { // vp,vs,rho
			v_min=Float.MAX_VALUE;
			v_max=-v_min;
			Nzmax=0; // will be image height
			Nxy=0;   // will be image width
			itr = coll.iterator();		
			Nx=Ny=0;
			x_old = -Integer.MAX_VALUE;
			while(itr.hasNext())
			  {
				data = (InvData)itr.next();
				switch (i_p)
				  {
				  case 0:
					f = data.vp; 	
					break;
				  case 1:
					f = data.vs; break;
				  case 2:
					f = data.rho; break;
				  }
				Nz=f.length;				
				Nzmax = max(Nz,Nzmax);
				Nxy++;
					
				// Count Nx. x advances slowest, increasing also
				if (data.x>x_old) {Nx++; x_old = data.x;} 
				if (i_p<4)
				  {				
					for(k=0;k<Nz;k++)
					  {
						v_max = max(v_max,f[k]);
						v_min = min(v_min,f[k]);
					  }
				  }
				else
				  {
					v_max=1;  // probs
					v_min=0;
				  }
			  }
			if (v_max == v_min) v_max += 1e-15;
			Ny=Nxy/Nx;  // exact if a cube, otherwise, ???
		  }
		else 
		  { // label
			v_min=0;
			v_max=Nf-1;
		  }
		// (1) We'll write images to pnm filenames like "image.vp.pnm"
		l=i_p-4; // facies l=i_p-4
		suff = (i_p<4) ? suffix[i_p] : String.format("facies_%d_prob",l);
		String filename = image_filename_prefix+suff+".pnm";
		BufferedImage BI = new BufferedImage(Nxy,Nzmax,BufferedImage.TYPE_INT_RGB);

		// (2) Binary cubes to e.g. "image.vp.bin"

		String filenameb = image_filename_prefix+suff+".bin";
		try
		  {
			fO = new BufferedOutputStream(new FileOutputStream(filenameb));
		  }
		catch (IOException ioe) 
		  {
			throw new RuntimeException("couldn't open "+filenameb+" for output");
		  } 

		s = 254.999f/(v_max-v_min);  // protect against overflow
		itr = coll.iterator();		
		j=0;
		try
		  {
			while(itr.hasNext())
			  {
				data = (InvData)itr.next();
				if (i_p!=3)
				  {
					// dump vp,vs,rho, probabilities
					switch (i_p)
					  {
					  case 0:
						f = data.vp; break;
					  case 1:
						f = data.vs; break;
					  case 2:
						f = data.rho; break;
					  }
					Nz=f.length;
					if (i_p==4) f = new float[Nz]; 
					if (i_p>=4) for(k=0;k<Nz;k++) f[k] = data.probs[k][l]; 
					for(k=0;k<Nz;k++)
					  {				
						// image
						U = s*(f[k]-v_min);
						p = (int)Math.rint(U);  // pix value. should be in [0,255]
						BI.setRGB(j,k,0xFF000000 + (p << 16) + (p << 8) + p); 
						// binary cube
						Util.typecastFloatToBytes(f[k],bytes,0);
						fO.write(bytes);
					  }
				  }
				else
				  {
					// dump labels
					Nz = data.labels.length;
					for(k=0;k<Nz;k++)
					  {				
						// image
						U = s*(data.labels[k]-v_min);
						p = (int)Math.rint(U);  // pix value. should be in [0,255]
						BI.setRGB(j,k,0xFF000000 + (p << 16) + (p << 8) + p); 
						// binary cube
						Util.typecastFloatToBytes((float)(data.labels[k]),bytes,0);
						fO.write(bytes);
					  }	
				  }
				// pad with 0s
				for(k=Nz;k<Nzmax;k++) BI.setRGB(j,k,0);
				j++;
			  }	  		  
			// (2) write image
			try
			  {
				javax.imageio.ImageIO.write(BI, "png",new File(filename));
			  }
			catch(java.io.IOException e)
			  {			
				System.out.printf("Couldn't write: %s\n",filename);
			  }
			System.out.printf("Wrote: %s\n",filename);

			// (2) close binary cubes
			fO.flush();
			fO.close();
			System.out.printf("Wrote: %s. Fastest to slowest is: n1=%d n2=%d n3=%d%n",
							  filenameb, Nzmax, Ny, Nx);			
		  }
		catch (IOException ioe) 
		  {	
			throw new RuntimeException("couldn't write/close "+filenameb+" for output");
		  }
	  }
  }

  /**
	 Simple class to hold inverted vp,vs,rho,label values
	 at a trace
  */
  public static class InvData
  {
	float[] vp;
	float[] vs;
	float[] rho;
	byte[] labels;
	float[][] probs;
	int x,y;	

	public InvData(float[] vp,
				   float[] vs,
				   float[] rho,
				   int x,int y)
	{
	  this.vp=vp;
	  this.vs=vs;
	  this.rho=rho;
	  this.x=x;
	  this.y=y;
	}

	public void addProbabilities(float[][] _probs)
	{
	  this.probs = _probs;
	}
  } 

  /**
	 Numerical ordering comparator for strings of form "x_y"
  */
  public class XYcomparator implements Comparator<String> 
  {
	public int compare(String s1,String s2) 
	{
	  int x1,x2,y1,y2;
	  String[] xy1,xy2;
	  xy1 = s1.split("_");
	  xy2 = s2.split("_");
	  boolean xt,yt;
	  try 
		{
		  x1 = Integer.parseInt(xy1[0]);
		  x2 = Integer.parseInt(xy2[0]); 
		  y1 = Integer.parseInt(xy1[1]);
		  y2 = Integer.parseInt(xy2[1]);
		}
	  catch (NumberFormatException e) {return 0;}
	  if (x1!=x2) return (x1<x2) ? -1:1;
	  else if(y1!=y2) return (y1<y2) ? -1:1;
	  else return 0;
	}
  }

}