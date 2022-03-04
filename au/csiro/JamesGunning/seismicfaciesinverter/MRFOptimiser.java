/*************************************************************************
THIS program module Copyright (C) 2010, CSIRO and is licensed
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
import static java.lang.Math.*;
import java.util.*;

public final class MRFOptimiser
{
  private static boolean haveNativeLibrary = true;
  private static float VERT_ORDERING_PENALTY=100f;
  
  public static native char solveOptimisationProblemNative(int verbosity,int max_alpha_cycles, int Np,int Nl,
														   int xnbrs[],int ynbrs[],int znbrs[],
														   float beta_x,float beta_y,float beta_z,
														   float p_costs[],float V_costs[],
														   int impose_vert_ordering[],
														   byte answer[],
														   float data_and_sm_costs[]);

  public static native char solveOptimisationProblemNativeLBP(int verbosity,int Np,int Nl,
														   int xnbrs[],int ynbrs[],int znbrs[],
														   float beta_x,float beta_y,float beta_z,
														   float p_costs[],float V_costs[],
														   int impose_vert_ordering[],
														   byte answer[],
														   float data_and_sm_costs[]);

  /**
	 Static load of JNI library. Externally-driven. Driving context
	 expected to furnish arguments such as
	 -Djava.library.path=../NativeCodes/lib/Darwin-i386-unknown that
	 locate correct JNI library for this platform and bit-model JVM.
	 See examples.
  */
  static 
  {
	String OS,path,prefix; 
	
	// on linux, OSX, System.loadLibrary(NAME) loads from from libNAME.so or libNAME.jnilib. 
	// on 'doze, it's NAME.dll. Sigh
	OS = System.getProperty("os.name", "?").toLowerCase();   // Usually e.g. "linux" "mac os x", "windows"
	if (OS.startsWith("win")) prefix="lib";
	else prefix="";
	try
	  {
		//System.err.println("Trying: "+prefix+"MRFOptimiser"); 
		//System.err.println("java.library.path="+System.getProperty("java.library.path", "?")); 
		System.loadLibrary(prefix+"MRFOptimiser"); 
	  }
	catch (SecurityException se) 
	  {
		haveNativeLibrary=false;
	  }
 	catch (UnsatisfiedLinkError le) 
	  {
		haveNativeLibrary=false;
		System.err.println("UnsatisfiedLinkError: "+le);
	  }
  }

  /**
	 Main static routine for optimising an MRF labelling energy
	 problem on an undirected graph. The key reference is <i>"Fast
	 approximate energy minimization via graph cuts", Yuri Boykov,
	 Olga Veksler, Ramin Zabih, IEEE Transactions on pattern analysis
	 and machine intelligence, V. 23, No. 11, November 2001</i><p>

	 Here we
	 have an MRF on a general undirected graph with Np vertices or pixels.
	 Vertices can have Nl labels, l=0,1..Nl-1.  In 3D we
	 allow for each vertex to have 2 x-neighbours, 2 y-neighbours, and
	 4 z-neighbours (z is special in seismic applications).  A vertex
	 is specified by its pixel index p=0,1...Np-1. To use this class sensibly,
	 pixels are numbered with z fastest (going down).<p>

	 The neighbourhood
	 structure is passed in by the arrays xnbrs[], ynbrs[],
	 znbrs[]. Specifying xnbrs[i]=j makes j a neighbour of i. <i>We do not need
	 to specify xnbrs[j]=i, as this is automatic</i>. Neighbourhood arrays
	 are best set up with loops setting xnbrs[i]=j, with j>i.  If xnbrs[i]=-1,
	 this says pixel i has no x-neighbour (to its "right"). 
	 Ditto for ynbrs[] and znbrs[].  The *nbrs arrays are
	 expected to be of size<p> 
	 xnbrs[Np]<p> 
	 ynbrs[Np]<p>
	 znbrs[2*Np]<p>

	 For the <b>MRF smoothness energies</b>, the simplest default Potts model has energy penalties for
	 neighbours with <i>unequal labels</i>, of values beta_x, beta_y, or
	 beta_z depending if the neighbours are x,y or (first) z neighbours. This is the default
	 energy structure, obtained by passing in V_costs=null<p>

	 Special rules apply to z-neighbours (vertical). Firstly, we can
	 have up to 2 vertical neighbours, so the z-neighbours of pixel p
	 are found in locations znbrs[2*p] (<i>first neighbour</i>),
     and znbrs[2*p+1] (<i>second neighbour</i>). Setting
	 znbrs[2*p+1]=-1 reduces the neighbourhood to the usual simple
	 single neighbour-pair. Usually in applications, the first z neighbour is the nearest, and
	 since pixels are numbered with z fastest (going down), this means znbrs[2*p]=p+1 to
	 connect to the adjecent pixel immediately below. At the bottom of images or models
	 we'd typically set znbrs[2*p]=-1
	 <p>


	 Secondly, special transition rules in the z direction can be
	 imposed.  The array impose_vert_ordering[0...Nl-1] must have 0 or
	 1 entries. If two z-neighbours have labels l={l1,l2} for which
	 impose_vert_ordering[l]=1 <i>for both vertices</i>, the MRF adds
	 a high energy to the transition such that label l2 <i>cannot
	 occur below</i> label l1, when l2>l1 in the list of labels. To
	 make this work, the machinery assumes pixels are numbered in an
	 ordering with z fastest, and increasing downwards. I.e. pixel p=8
	 is physically below p=7. If impose_vert_ordering[l]=0 for all l,
	 no special rules apply.<p>

	 A fancier kind of smoothness cost originating from the <i>second</i>
	 z-neighbour (znbrs[2*p+1]) is specifiable by supplying an array 
	 V_costs[Np * Nl * Nl]. Typically this is large. This enables the method to solve
	 quite general MRF problems in the z-direction, rather like the
	 Viterbi algorithm. It corresponds to the smoothness cost incurred
	 by the <i>second</i> z-neighbour having label l2 when the current
	 pixel p has label l1, as available in a general array
	 Vz[p][l1][l2], except that V_costs is an <i>unrolled</i> view of
	 that 3D array (with p slowest). In code, if such an array Vz were
	 available, assigning V_costs[] might look like<p> 

     <pre>{@code 
     for(k=0,j=0;k<Np;k++)
       {
         for (l=0;l<Nl;l++)
           { 
              for (lp=0;lp<Nl;lp++,j++) V_costs[j] = Vz[k][l][lp];
           } 
        } 
     }</pre>
     <p>

	 For the <b>MRF data energies</b>, these must be fed in in the
	 array p_costs[], of size Np*Nl, which has the "data cost" of assigning label l
	 at pixel p located at p_costs[p*Nl+l].<p>
	 
	 The optimal labels are returned in the byte vector answer[0...Np-1]. Pass in a byte array of size Np.<p>
	 
	 Final data and smoothness energies are returned in the float vector data_and_sm_costs[0] and
	 data_and_sm_costs[1]; i.e. pass in a vector of length 2.<p>

	 
	 
	 Other parameters are:
	 @param verbosity sets the level of noise (stdout) generated by the algorithm. 0 or 1
	 highly recommended.<p>

	 @param max_alpha_cycles sets the number of <b>cycles</b> used in the
	 alpha expansion algorithm shown in Fig. 3 of the key
	 reference. Usually a modest number is enough (5-10).<p>

	 @param Np number of pixels/vertices in graph<p>
	 @param Nl number of labels (l=0,1...Nl-1)<p>
	 @param xnbrs[] array of x neighbours: see detail above<p>
	 @param ynbrs[] array of y neighbours: see detail above<p>
	 @param znbrs[] array of z neighbours: see detail above<p>
	 @param beta_x. Potts smoothness energy costs between x neighbours, different labels<p>
	 @param beta_y, Potts smoothness energy costs between y neighbours, different labels<p>
	 @param beta_z, Potts smoothness energy costs between <i>first</i>z neighbours, different labels<p>
	 @param p_costs[], Np x Nl unrolled data costs array: see description above.<p>
	 @param V_costs[], set null for simple Potts energy, or Np x Nl xNl unrolled smoothness costs array for second
	 z neighbours: see description above.<p>
	 @param impose_vert_ordering[], special vertical transitions array for indicated labels array: see description above<p>
	 @param answer[Np] returned optimal labelling<p>
	 @param data_and_sm_costs[2] returned data and smoothness costs at optimum<p>

	 @return 0 if a success<p>
	 1 if various error conditions occurred in the JNI implementation<p>
	 2 if the native JNI library doing all the work can't be found<p>

  */   
  public static final char solveOptimisationProblem(int verbosity,int max_alpha_cycles,int Np,int Nl,
													int xnbrs[],int ynbrs[],int znbrs[],
													float beta_x,float beta_y,float beta_z,
												  	float p_costs[],float V_costs[],
													int impose_vert_ordering[],
													byte answer[],
													float data_and_sm_costs[]) 
  {
	if (haveNativeLibrary)
	  {
		// JNI implementations
		if (true)
		  {
			// Graph-cut
			return solveOptimisationProblemNative(verbosity,max_alpha_cycles,Np,Nl,
												  xnbrs,ynbrs,znbrs,beta_x,beta_y,beta_z,
												  p_costs,V_costs,impose_vert_ordering, 
												  answer,
												  data_and_sm_costs);
		  } 
		else
		  {
			// Belief-propagation
			// Native singlethread max-product loopy BP solver (~2 x faster I think)
			System.out.println("Native max-product LBBP:");
			return solveOptimisationProblemNativeLBP(verbosity,Np,Nl,
													 xnbrs,ynbrs,znbrs,
													 beta_x,beta_y,beta_z,
													 p_costs,V_costs,
													 impose_vert_ordering,
													 answer,
													 data_and_sm_costs); 
		  }
	  }
	else if (false) 
	  {
		return '2';
	  } 
	else if (true)  
	  {
		// Belief-propagation
		// Parallel loopy max-product java BP solver
		System.out.println("Java MT max-product LBBP:");
		return solveOptimisationProblemLBP_MT(verbosity,Np,Nl,
											  xnbrs,ynbrs,znbrs,
											  beta_x,beta_y,beta_z,
											  p_costs,V_costs,
											  impose_vert_ordering,
											  answer,
											  data_and_sm_costs); 
	  }
	else 
	  {
		// NMPLP algorithm (probably not fully debugged yet...)
		// converges, but answers look noisy...
		return solveOptimisationProblemNMPLP(verbosity,Np,Nl,
										   xnbrs,ynbrs,znbrs,
										   beta_x,beta_y,beta_z,
										   p_costs,V_costs,
										   impose_vert_ordering,
										   answer,
										   data_and_sm_costs); 
	  }

	/*
	// Doesn't work ... try and solve by loopy EMPLP
	return solveOptimisationProblemEMPLP(verbosity,Np,Nl,
	xnbrs,ynbrs,znbrs,
	beta_x,beta_y,beta_z,
	p_costs,V_costs,
	impose_vert_ordering,
	answer,
	data_and_sm_costs); 
	*/

  }

  public static final boolean haveNativeLibrary()
  {
	return haveNativeLibrary;
  }

  /* 
   Cost of state p at site i, q at site j, j a nbr of i indexed by iJ=[0,1..5]
   iJ=4 means site j is *below* i, iJ=5 means j is above i
  */
  private static final float nbrCost(int p,int q,int iJ,float Vx,float Vy,float Vz, int[] impose_vert_ordering)
  {
	float r=0;

	if (p!=q)
	  {
		switch (iJ)
		  {
		  case 0:
		  case 1:
			{
			  r = Vx; // iJ=0,1: x-nbrs
			  break;
			}
		  case 2:
		  case 3:
			{
			  r = Vy; // iJ=2,3: y-nbrs
			  break;
			}
		  default:     
			{
			  r = Vz;  // iJ=4,5: z-nbrs			  
			  if (impose_vert_ordering[p]==1 && impose_vert_ordering[q]==1)
				{
				  if (((iJ==4) && (q>p))    // q below p, q>p =>forbidden transition
					  || ((iJ==5) && (p>q)))   // p below q, p>q =>forbidden transition 
					{
					  r = VERT_ORDERING_PENALTY;  
					}
				}			  
			}
		  }
	  }
	return r;
  }

  /* 
	 probability  of state p at site i, q at site j, j a nbr of i indexed by iJ=[0,1..5]
	 iJ=4 means site j is *below* i, iJ=5 means j is above i
	 Same as nbrCost(..) above, except as a multiplicative probability
  */
  private static final float nbrProb(int p,int q,int iJ,float Px,float Py,float Pz, int[] impose_vert_ordering)
  {
	float r=1.0f;

	if (p!=q)
	  {
		switch (iJ)
		  {
		  case 0:
		  case 1:
			{
			  r = Px; // iJ=0,1: x-nbrs
			  break;
			}
		  case 2:
		  case 3:
			{
			  r = Py; // iJ=2,3: y-nbrs
			  break;
			}
		  default:     
			{
			  r = Pz;  // iJ=4,5: z-nbrs			  
			  if (impose_vert_ordering[p]==1 && impose_vert_ordering[q]==1)
				{
				  if (((iJ==4) && (q>p))    // q below p, q>p =>forbidden transition
					  || ((iJ==5) && (p>q)))   // p below q, p>q =>forbidden transition 
					{
					  r = 1.0f/VERT_ORDERING_PENALTY;  
					}
				}			  
			}
		  }
	  }
	return r;
  }

 private static final float makeCostsAllPositive(float[] p_costs)
  {
	int k,len;	
	len = p_costs.length-1;
	float p_costs_min = p_costs[len];
	for(k=len; k>=0; k--) p_costs_min = min(p_costs_min,p_costs[k]);		  
	for(k=len; k>=0; k--) p_costs[k] -= p_costs_min;
	return p_costs_min;
  }

  private static final int[][] setUp2wayNbrs(int Np,int xnbrs[],int ynbrs[],int znbrs[],float V_costs[])
  {
	int i,j;
	int[][] nbrs = new int[Np][6];
	for(i=0;i<Np;i++) Arrays.fill(nbrs[i],-1);
	for(i=0;i<Np;i++)
	  {
		if ((j = xnbrs[i])>=0) 
		  {
			nbrs[i][0] = j;
			nbrs[j][1] = i;
		  }
		if ((j = ynbrs[i])>=0) 
		  {
			nbrs[i][2] = j;
			nbrs[j][3] = i;
		  }
		if (V_costs==null)
		  {
			if ((j = znbrs[i])>=0)  // since znbrs can have 2 neighbours
			  {
				nbrs[i][4] = j;     // nbr below
				nbrs[j][5] = i;
			  }
		  }
		// case for double znbrs unfinished....
	  }
	return nbrs;
  }

  /**
	 java implementation of loopy BP as a substitute for the graph-cut optimiser.
	 Uses max-product algorithm.
	 Multithreaded version
  */
  private static final char solveOptimisationProblemLBP_MT(int verbosity,int Np,int Nl,
														   int xnbrs[],int ynbrs[],int znbrs[],
														   float beta_x,float beta_y,float beta_z,
														   float p_costs[],float V_costs[],
														   int impose_vert_ordering[],
														   byte answer[],
														   float data_and_sm_costs[]) 
  {
	int i,iJ,j,k,iK,iKs,p,q,l,iter,i_tr;
	int ix,jx;
	double ep=0;
	float nrm,r,s,sm,s_max;
	float Vx,Vy,Vz;
	float EPS_TERM=1e-4f;
	int N_ITER_MAX = 200;

	if (V_costs!=null)
	  {
		System.err.println("LBPOptimiser doesn't handle double z neighbours yet!");
		return '5';
	  }

	float[] Bm = new float[Nl];
	final int[] rev_nbr = {1,0,3,2,5,4};

	float[][] mess_cache = new float[Nl][6];
	float[] _tmp;

	// neighbours fed in are "right pointing" only. Make a symmetric set
	int[][] nbrs = setUp2wayNbrs(Np,xnbrs,ynbrs,znbrs,V_costs);
	
	Vx = (float)exp(-beta_x);
	Vy = (float)exp(-beta_y);
	Vz = (float)exp(-beta_z);

	// alloc and initialise messages
	float[][][]	mess_N = new float[Np][6][Nl];
	float[][][] mess_O = new float[Np][6][Nl];
	for(i=0;i<Np;i++)
	  {
		for(iJ=0; iJ<6; iJ++) Arrays.fill(mess_O[i][iJ],1.0f);
	  }
	if (true)
	  {
		// tame extreme tails of costs...(say, flatten all below e^{-4}) ?
		float COST_MAX = 4.0f;
		float PCOST_MAX = (float)exp(-COST_MAX);

		makeCostsAllPositive(p_costs);
		for(i=p_costs.length-1; i>=0; i--)
		  {
			// cost is a kind of a negative-log probability. convert to absolute number
			s = p_costs[i];
			if (s > COST_MAX) p_costs[i] = PCOST_MAX;
			else p_costs[i] = (float)exp(-s);
		  }
	  }

	int NTHREAD = Runtime.getRuntime().availableProcessors();
	int i_th,nThreads;
	nThreads = NTHREAD;
	Thread[] threads = new Thread[nThreads];
	Worker[] wk = new Worker[nThreads];
	for(i=0;i<nThreads;i++) wk[i] = new Worker(Nl,nbrs,Vx,Vy,Vz,impose_vert_ordering,rev_nbr,mess_O,mess_N,p_costs); //.....

	int Npblock = max(Np/nThreads,1);

	int Nmax = N_ITER_MAX;
	for(iter=0;iter<Nmax;iter++)
	  {
		ep=0.0;
		// do main message passing in parallel....
		// for(i=0; i<Np; i++)  // i=from pixel, 	  
		for (i_th=0,i=0; i_th<nThreads; i_th++,i+=Npblock) 
		  {	
			final Worker  _wk = wk[i_th];
			final int i_start = i;
			final int i_end = (i_th==(nThreads-1)) ? Np : min(i+Npblock,Np);
			threads[i_th] = new Thread(new Runnable()			
			  {
				public void run() 
				{
				  _wk.do_chunk(i_start,i_end);
				}
			  });
		  }
		startAndJoin(threads);
		
		// update message set. test for converging messages
		float frac=0.5f;
		for(i=0;i<Np;i++)
		  {
			for(iJ=0;iJ<6;iJ++)
			  {
				j = nbrs[i][iJ];
				if (j < 0) continue;
			  	for (q=0;q<Nl;q++) 
				  {
					ep = max(ep,abs(mess_O[i][iJ][q] - mess_N[i][iJ][q]));
					//mess_O[i][iJ][q] = mess_N[i][iJ][q];
					mess_O[i][iJ][q] = frac*mess_N[i][iJ][q] + (1.0f-frac)*mess_O[i][iJ][q];
				  }
			  }	  
		  }
		System.out.printf("BBP: max message eps= %6g%n",ep);
		if (ep<EPS_TERM) break;
	  }
	
	// marginals(must be normalised). Under MP these are "indicators"
	for (i=0; i<Np; i++)  // pixel number of top pixel in this trace
	  {
		for (q=0,r=0;q<Nl;q++) 
		  {
			// product over neighbours...
			s=1.0f;
			for(iJ=0;iJ<6;iJ++)
			  {
				k = nbrs[i][iJ];
				if (k < 0) continue;
				iKs = rev_nbr[iJ]; 
				s *= mess_N[k][iKs][q];
			  }
			// MRF self-potential (in p_costs already)
			// data potential
			s *= p_costs[i*Nl+q];  // "data" potential is for pixel i, state q
			Bm[q] = s;
			r += s;
		  }
		// normalise
		for (q=0;q<Nl;q++) Bm[q]/=r;

		// Save "answer" as largest marginal label
		for (q=0,s=0;q<Nl;q++) if (Bm[q]>s) {answer[i]=(byte)q; s=Bm[q];};		  
	  }

	if (ep<EPS_TERM)
	  {
		return 0; // true if converged
	  }
	else return 3; // failure for some reason
  
  }

 
  /**
	 java implementation of loopy BP as a substitute for the graph-cut optimiser.
	 Uses max-product algorithm.
  */
  private static final char solveOptimisationProblemLBP(int verbosity,int Np,int Nl,
														int xnbrs[],int ynbrs[],int znbrs[],
														float beta_x,float beta_y,float beta_z,
														float p_costs[],float V_costs[],
														int impose_vert_ordering[],
														byte answer[],
														float data_and_sm_costs[]) 
  {
	int i,iJ,j,k,iK,iKs,p,q,l,iter,i_tr;
	int ix,jx;
	double ep=0;
	float nrm,r,s,sm,s_max;
	float Vx,Vy,Vz;
	float EPS_TERM=1e-4f;
	int N_ITER_MAX = 200;

	if (V_costs!=null)
	  {
		System.err.println("LBPOptimiser doesn't handle double z neighbours yet!");
		return '5';
	  }

	float[] Bm = new float[Nl];
	int[] rev_nbr = {1,0,3,2,5,4};

	float[][] mess_cache = new float[Nl][6];
	float[] _tmp;

	// neighbours fed in are "right pointing" only. Make a symmetric set
	int[][] nbrs = setUp2wayNbrs(Np,xnbrs,ynbrs,znbrs,V_costs);
	
	Vx = (float)exp(-beta_x);
	Vy = (float)exp(-beta_y);
	Vz = (float)exp(-beta_z);

	// alloc and initialise messages
	float[][][]	mess_N = new float[Np][6][Nl];
	float[][][] mess_O = new float[Np][6][Nl];
	for(i=0;i<Np;i++)
	  {
		for(iJ=0; iJ<6; iJ++) Arrays.fill(mess_O[i][iJ],1.0f);
	  }
	if (true)
	  {
		// tame extreme tails of costs...(say, flatten all below e^{-4}) ?
		float COST_MAX = 4.0f;
		float PCOST_MAX = (float)exp(-COST_MAX);

		makeCostsAllPositive(p_costs);
		for(i=p_costs.length-1; i>=0; i--)
		  {
			// cost is a kind of a negative-log probability. convert to absolute number
			s = p_costs[i];
			if (s > COST_MAX) p_costs[i] = PCOST_MAX;
			else p_costs[i] = (float)exp(-s);
		  }
	  }

	int Nmax = N_ITER_MAX;
	for(iter=0;iter<Nmax;iter++)
	  {
		ep=0.0;
		for(i=0; i<Np; i++)  // i=from pixel, 
		  {
			for(iJ=0;iJ<6;iJ++) // iJ= scanning to get j=to-pixel. For an i->j message
			  {
				j = nbrs[i][iJ];
				if (j < 0) continue;
				// set up lookups, count how many nbrs l we use...
				for(iK=0,l=0; iK<6; iK++) // iK runs over from-k pixels
				  {
					k = nbrs[i][iK];
					if (k==j || (k<0)) continue;
					// bookkeeping for incoming message from k->i about state p							
					iKs = rev_nbr[iK];
					_tmp = mess_O[k][iKs];
					for(p=0;p<Nl;p++) mess_cache[p][l] = _tmp[p];
					l++;					
				  }				
				for(q=0,nrm=0;q<Nl;q++)
				  {
					// seek an i->j message, about state q
					for (p=0,s_max=0; p<Nl; p++)
					  {
						// neighbor product:
						s = 1.0f;
						// seek incoming message from k->i about state p		
						_tmp = mess_cache[p];
						for(iK=0; iK<l; iK++) s *= _tmp[iK]; // iK runs over from-k pixels
						s *= nbrProb(p,q,iJ,Vx,Vy,Vz,impose_vert_ordering);
						// "data" potential
						s *= p_costs[i*Nl+p]; // "data" potential is for pixel i, state p
						if (s > s_max) s_max = s; // MP= max-product rule
					  }
					// mess_N[i][iJ][q] = r;    // SP
					mess_N[i][iJ][q] = s_max;   // MP
					nrm += mess_N[i][iJ][q];
				  }
				if (nrm!=0) for(q=0;q<Nl;q++) mess_N[i][iJ][q]/=nrm; 
			  }			
		  }

		// update message set. test for converging messages
		float frac=0.5f;
		for(i=0;i<Np;i++)
		  {
			for(iJ=0;iJ<6;iJ++)
			  {
				j = nbrs[i][iJ];
				if (j < 0) continue;
				for (q=0;q<Nl;q++) 
				  {
					ep = max(ep,abs(mess_O[i][iJ][q] - mess_N[i][iJ][q]));
					//mess_O[i][iJ][q] = mess_N[i][iJ][q];
					mess_O[i][iJ][q] = frac*mess_N[i][iJ][q] + (1.0f-frac)*mess_O[i][iJ][q];
				  }
			  }	  
		  }
		System.out.printf("BBP: max message eps= %6g%n",ep);
		if (ep<EPS_TERM) break;
	  }
	
	// marginals(must be normalised). Under MP these are "indicators"
	for (i=0; i<Np; i++)  // pixel number of top pixel in this trace
	  {
		for (q=0,r=0;q<Nl;q++) 
		  {
			// product over neighbours...
			s=1.0f;
			for(iJ=0;iJ<6;iJ++)
			  {
				k = nbrs[i][iJ];
				if (k < 0) continue;
				iKs = rev_nbr[iJ]; 
				s *= mess_N[k][iKs][q];
			  }
			// MRF self-potential (in p_costs already)
			// s *= pI[i_tr][q];
			// data potential
			s *= p_costs[i*Nl+q];  // "data" potential is for pixel i, state q
			Bm[q] = s;
			r += s;
		  }
		// normalise
		for (q=0;q<Nl;q++) Bm[q]/=r;

		// Save "answer" as largest marginal label
		for (q=0,s=0;q<Nl;q++) if (Bm[q]>s) {answer[i]=(byte)q; s=Bm[q];};		  
	  }
	if (ep<EPS_TERM)
	  {
		return 0; // true if converged
	  }
	else return 3; // failure for some reason
  
  }
  
 
  private static final char solveOptimisationProblemNMPLP(int verbosity,int Np,int Nl,
														  int xnbrs[],int ynbrs[],int znbrs[],
														  float beta_x,float beta_y,float beta_z,
														  float p_costs[],float V_costs[],
														  int impose_vert_ordering[],
														  byte answer[],
														  float data_and_sm_costs[]) 
  {
	int i,iJ,j,k,iK,iKs,p,q,l=0,iter;
	double ep=0;
	float nrm,r,s,m0,sm,s_max;
	float EPS_TERM=1e-4f;
	int N_ITER_MAX = 2000;

	if (V_costs!=null)
	  {
		System.err.println("NMPLPOptimiser doesn't handle double z neighbours yet!");
		return '5';
	  }

	float[] Bm = new float[Nl];
	int[] rev_nbr = {1,0,3,2,5,4};

	float[][] mess_cache = new float[Nl][6];
	float[] _tmp;

	// neighbours fed in are "right pointing" only. ( {xyz}nbrs[i][0,1] > i). Make a symmetric set
	int[][] nbrs = setUp2wayNbrs(Np,xnbrs,ynbrs,znbrs,V_costs);

	// alloc messages
	float[][][]	mess_N = new float[Np][6][Nl];
	float[][][] mess_O = new float[Np][6][Nl];
	
	if (true)
	  {
		// tame extreme tails of costs...(say, flatten all below e^{-4}) ?
		float COST_MAX = 4.0f;
		makeCostsAllPositive(p_costs);
		for(i=p_costs.length-1; i>=0; i--)
		  {
			// cost is a kind of a negative-log probability. convert to absolute number
			s = p_costs[i];
			if (s > COST_MAX) p_costs[i] = COST_MAX;
		  }
	  }
	// initialisation
	for(i=0;i<Np;i++)
	  {
		for(iJ=0; iJ<6; iJ++) 
		  {
			j = nbrs[i][iJ];
			if (j < 0) continue;
			for(p=0;p<Nl;p++)
			  {
				for(s=0,q=0;q<Nl;q++)
				  {
					// theta_ij(q,p)
					r = nbrCost(q,p,iJ,beta_x,beta_y,beta_z,impose_vert_ordering);
					r += p_costs[i*Nl+q];					
					// nbr sum
					for(iK=0,sm=0; iK<6; iK++) // iK runs over all i's nbrs
					  {
						k = nbrs[i][iK];
						if (k==j || k<0) continue;
						iKs = rev_nbr[iK];
						for(s_max=0,l=0;l<Nl;l++)
						  {
							s_max = max(s_max, nbrCost(l,q,iKs,beta_x,beta_y,beta_z,impose_vert_ordering) + p_costs[k*Nl+l]);
						  }
						sm += s_max;
					  }
					r += 0.5f*sm;
					s = max(s,r);
				  }
				mess_N[i][iJ][p] = s;
			  }
		  }
	  }

	boolean lookup=true;
	int Nmax = N_ITER_MAX;
	for(iter=0;iter<Nmax;iter++)
	  {
		ep=0.0;
		for(i=0; i<Np; i++)  // i=from pixel, 
		  {
			for(iJ=0;iJ<6;iJ++) // iJ= scanning to get j=to-pixel. For an i->j message
			  {
				j = nbrs[i][iJ];
				if (j < 0) continue;
				int iJs = rev_nbr[iJ];
				if (lookup)
				  {
					for(iK=0,l=0; iK<6; iK++) // iK runs over all i's nbrs
					  {
						k = nbrs[i][iK];
						if (k<0) continue;
						// bookkeeping for incoming message from k->i about state q							
						iKs = rev_nbr[iK];
						for(q=0;q<Nl;q++) mess_cache[q][l] = mess_O[k][iKs][q];
						l++;            // count |N(i)|
					  }
				  }
				for(p=0;p<Nl;p++)
				  {
					for(s=0,q=0;q<Nl;q++)  // max_q
					  {
						// theta_ij(q,p)
						r = nbrCost(q,p,iJ,beta_x,beta_y,beta_z,impose_vert_ordering);
						r += p_costs[i*Nl+q];
						// -gamma_{ji}(q)
						r -= mess_O[j][iJs][q];
						// nbr sum
						if (lookup)
						  {
							_tmp = mess_cache[q];
							for(sm=0,iK=0;iK<l;iK++) sm += _tmp[iK];
						  }
						else
						  {
							for(iK=0,l=0,sm=0; iK<6; iK++) // iK runs over all i's nbrs
							  {
								k = nbrs[i][iK];
								if (k<0) continue;
								// bookkeeping for incoming message from k->i about state q							
								iKs = rev_nbr[iK];
								sm += mess_O[k][iKs][q];
								l++;            // count |N(i)|
							  }
						  }
						r += 2.0*sm/(l+1.0);
						s = max(s,r);
					  }
					mess_N[i][iJ][p] = s;
					ep = max(ep,abs(mess_O[i][iJ][p] - mess_N[i][iJ][p]));
					mess_O[i][iJ][p] = mess_N[i][iJ][p];
				  } // state p
			  } // nbr j			  
		  } // node i
		System.out.printf("NMPLP: max message eps= %6g%n",ep);
		if (ep<EPS_TERM) break;
	  }

	// compute most-likely beliefs
	for(i=0; i<Np; i++)  // i=from pixel, 
	  {		
		// update beliefs: p=argmax_q{...}
		for (q=0,p=0,s=0;q<Nl;q++) 
		  {
			// nbr sum of beliefs about q
			for(iK=0,r=0; iK<6; iK++) // iK runs over all i's nbrs
			  {
				k = nbrs[i][iK];
				if (k<0) continue;
				// incoming message from k->i about state q
				r += mess_O[k][rev_nbr[iK]][q];
			  }
			if (r>s) {p=q; s=r;} // p =argmax
		  }
		// Save "answer" as state with largest sum of messages
		answer[i]=(byte)p;
	  }
	if (ep<EPS_TERM)
	  {
		return 0; // true if converged
	  }
	else return 3; // failure for some reason
  
  }

  // This doesn't work yet...
  private static final char solveOptimisationProblemEMPLP(int verbosity,int Np,int Nl,
														  int xnbrs[],int ynbrs[],int znbrs[],
														  float beta_x,float beta_y,float beta_z,
														  float p_costs[],float V_costs[],
														  int impose_vert_ordering[],
														  byte answer[],
														  float data_and_sm_costs[]) 
  {
	int i,iJ,j,k,iK,iKs,p,q,l,iter,I,J,pass;
	double ep=0;
	float nrm,r,s,m0,sm,s_max;
	float Vx,Vy,Vz;
	float EPS_TERM=1e-4f;
	int N_ITER_MAX = 200;

	if (V_costs!=null)
	  {
		System.err.println("EMPLPOptimiser doesn't handle double z neighbours yet!");
		return '5';
	  }

	float[] Bm = new float[Nl];
	int[] rev_nbr = {1,0,3,2,5,4};

	float[][] mess_cache = new float[Nl][6];
	float[] _tmp;

	// neighbours fed in are "right pointing" only. ( {xyz}nbrs[i][0,1] > i). Make a symmetric set
	int[][] nbrs = setUp2wayNbrs(Np,xnbrs,ynbrs,znbrs,V_costs);
	Vx = beta_x;
	Vy = beta_y;
	Vz = beta_z;

	// alloc and initialise messages
	float[][][]	mess_N = new float[Np][6][Nl];
	float[][][] mess_O = new float[Np][6][Nl];
	
	if (true)
	  {
		// tame extreme tails of costs...(say, flatten all below e^{-4}) ?
		float COST_MAX = 100.0f;
		makeCostsAllPositive(p_costs);
		for(i=p_costs.length-1; i>=0; i--)
		  {
			// cost is a kind of a negative-log probability. convert to absolute number
			s = p_costs[i];
			if (s > COST_MAX) p_costs[i] = COST_MAX;
		  }
	  }
	// initialisation
	for(i=0;i<Np;i++)
	  {
		for(iJ=0; iJ<6; iJ++) 
		  {
			j = nbrs[i][iJ];
			if (j < 0) continue;
			for(q=0;q<Nl;q++)
			  {
				for(r=0,s=0,p=0;p<Nl;p++)
				  {
					r = nbrCost(p,q,iJ,Vx,Vy,Vz,impose_vert_ordering);
					// theta_{i,iJ}(p,q) = p_costs[i*Nl+p]+r
					s = max(s, p_costs[i*Nl+p]+r);
					//System.out.println("UU "+(p_costs[i*Nl+p]+r));
				  }
				mess_O[i][iJ][q] = 0.5f*s;
			  }
		  }
	  }

	int Nmax = N_ITER_MAX;
	for(iter=0;iter<Nmax;iter++)
	  {
		for(i=0; i<Np; i++)  // i=from pixel, 
		  {
			for(iJ=0;iJ<6;iJ++) // iJ= scanning to get j=to-pixel. For an i->j message
			  {
				j = nbrs[i][iJ];
				if (j < 0) continue;
				// simultaneous ij and ji updating. Examine only pairs {i,j>i}
				if (j<i) continue;
				int iJs = rev_nbr[iJ];
				for (I=i,J=j,pass=0;pass<2;pass++)
				  {
					if (pass==1) {i=J; j=I;}  // flip ij -> ji

					for(iK=0,l=0; iK<6; iK++) // iK runs over from-k pixels
					  {
						k = nbrs[i][iK];
						if (k==j || (k<0)) continue;
						// bookkeeping for incoming message from k->i about state p							
						iKs = rev_nbr[iK];
						_tmp = mess_O[k][iKs];
						for(p=0;p<Nl;p++) mess_cache[p][l] = _tmp[p];  // mess_O[k][iKs][p]
						l++;					
					  }
					for(p=0;p<Nl;p++)
					  {
						for(iK=0,s=0; iK<6; iK++) // iK runs over from-k pixels
						  {
							k = nbrs[j][iK];
							if (k==i || (k<0)) continue;
							// bookkeeping for incoming message from k->j about state p							
							iKs = rev_nbr[iK];
							s += mess_O[k][iKs][p];
						  }
						m0 = -0.5f*s;

						for(s=0,q=0;q<Nl;q++)
						  {						
							// seek incoming message from k->i about state q		
							if (!false)
							  {
								_tmp = mess_cache[q];
								// iK runs over from-k pixels 						
								for(iK=0,r=0; iK<l; iK++) r += _tmp[iK]; // mess_cache[q][iK] = mess_O[k~i\j][iKs][q];  
							  }
							else
							  {
								for(iK=0,r=0; iK<6; iK++) // iK runs over from-k pixels
								  {
									k = nbrs[i][iK];
									if (k==j || (k<0)) continue;
									// bookkeeping for incoming message from k->j about state p							
									iKs = rev_nbr[iK];
									r += mess_O[k][iKs][q];
								  }
							  }
							r += nbrCost(p,q,iJs,Vx,Vy,Vz,impose_vert_ordering);
							s = max(s,r);
						  }
						s = 0.5f*( s + p_costs[j*Nl+p]);
						s += m0;
						mess_N[i][iJ][p] = s;
					  } // state p
				  } // ij , ji flip
				for(q=0;q<Nl;q++)
				  {
					// update ij message
					ep = max(ep,abs(mess_O[i][iJ][q] - mess_N[i][iJ][q]));
					mess_O[i][iJ][q] = mess_N[i][iJ][q];
					// update ji message
					ep = max(ep,abs(mess_O[j][iJs][q] - mess_N[j][iJs][q]));
					mess_O[j][iJs][q] = mess_N[j][iJs][q];
				  }
				i=I; continue;     // restores i, go to next (ij) pair
			  } // nbr j			  
		  } // node i
		// update message set. test for converging messages
		/*
		  ep=0.0;
		  for(i=0;i<Np;i++)
		  {
		  for(iJ=0;iJ<6;iJ++)
		  {
		  j = nbrs[i][iJ];
		  if (j < 0) continue;
		  for (q=0;q<Nl;q++) 
		  {
		  ep = max(ep,abs(mess_O[i][iJ][q] - mess_N[i][iJ][q]));
		  mess_O[i][iJ][q] = mess_N[i][iJ][q];
		  }
		  }	  
		  }
		*/
		System.out.printf("EMPLP: max message eps= %6g%n",ep);
		if (ep<EPS_TERM) break;
	  }
	
	if (ep<EPS_TERM)
	  {
		return 0; // true if converged
	  }
	else return 3; // failure for some reason	  
  }

 private static void startAndJoin(Thread[] threads) 
  {
	for (Thread thread:threads)
	  {
		if (thread!=null) thread.start();
	  }
	try 
	  {
		for (Thread thread:threads) if (thread!=null) thread.join();
	  } 
	catch (InterruptedException ie) 
	  {
		throw new RuntimeException(ie);
	  }
  }
  
  public static class Worker
  {
	// finals here help threads scale well
	final int Nl;
	final int[][] nbrs;
	final float Vx,Vy,Vz;
	final int[] impose_vert_ordering,rev_nbr;
	float[][][] mess_O,mess_N;
	final float[] p_costs;

	public Worker(int _Nl,int[][] _nbrs,float _Vx,float _Vy,float _Vz, int[] _impose_vert_ordering,int[] _rev_nbr,
				  float[][][] _mess_O,float[][][] _mess_N,float[] _p_costs)
	{
	  Nl=_Nl;
	  nbrs=_nbrs;
	  Vx=_Vx;
	  Vy=_Vy;
	  Vz=_Vz;
	  impose_vert_ordering=_impose_vert_ordering;
	  rev_nbr = _rev_nbr;
	  mess_O = _mess_O;	
	  mess_N = _mess_N;
	  p_costs=_p_costs;
	}
	
	// do message passing max-product over chunk of pixels i = i_start..(i_end-1) 
	void do_chunk(int i_start,int i_end)
	{	  
	  int i,iJ,j,k,iK,iKs,p,q,l,iter,i_tr;
	  float nrm,s,sm,s_max;
	  float[] _tmp,_messN;

	  float[][] mess_cache = new float[Nl][6];
	  for(i=i_start;i<i_end;i++)
		{
		  for(iJ=0;iJ<6;iJ++) // iJ= scanning to get j=to-pixel. For an i->j message
			{
			  j = nbrs[i][iJ];
			  if (j < 0) continue;
			  _messN = mess_N[i][iJ];
			  // set up lookups, count how many nbrs l we use...
			  for(iK=0,l=0; iK<6; iK++) // iK runs over from-k pixels
				{
				  k = nbrs[i][iK];
				  if (k==j || (k<0)) continue;
				  // bookkeeping for incoming message from k->i about state p							
				  iKs = rev_nbr[iK];
				  _tmp = mess_O[k][iKs];
				  for(p=0;p<Nl;p++) mess_cache[p][l] = _tmp[p];
				  l++;					
				}
			  for(q=0,nrm=0;q<Nl;q++)
				{
				  // seek an i->j message, about state q
				  // sum product rule
				  for (p=0,s_max=0; p<Nl; p++)
					{
					  // neighbor product:
					  s = 1.0f;
					  // seek incoming message from k->i about state p		
					  _tmp = mess_cache[p];
					  for(iK=0; iK<l; iK++) s *= _tmp[iK]; // iK runs over from-k pixels
					  // transition potentials. s *= Vs[q][p];
					  s *= nbrProb(p,q,iJ);
					  // "data" potential
					  s *= p_costs[i*Nl+p]; // "data" potential is for pixel i, state p
					  if (s > s_max) s_max = s; // MP= max-product rule
					}
				  _messN[q] = s_max;   // MP
				  nrm += _messN[q];
				}
			  if (nrm!=0) for(q=0;q<Nl;q++) _messN[q]/=nrm; 
			}		
		}
	}

   /* 
	 probability  of state p at site i, q at site j, j a nbr of i indexed by iJ=[0,1..5]
	 iJ=4 means site j is *below* i, iJ=5 means j is above i
	 Same as nbrCost(..) above, except as a multiplicative probability
  */
	private final float nbrProb(int p,int q,int iJ)
	{
	  float r=1.0f;
	  
	  if (p!=q)
		{
		  switch (iJ)
			{
			case 0:
			case 1:
			  {
				r = Vx; // iJ=0,1: x-nbrs
				break;
			  }
			case 2:
			case 3:
			  {
				r = Vy; // iJ=2,3: y-nbrs
				break;
			  }
			default:     
			  {
				r = Vz;  // iJ=4,5: z-nbrs			  
				if (impose_vert_ordering[p]==1 && impose_vert_ordering[q]==1)
				  {
					if (((iJ==4) && (q>p))    // q below p, q>p =>forbidden transition
						|| ((iJ==5) && (p>q)))   // p below q, p>q =>forbidden transition 
					  {						
						r = 1.0f/VERT_ORDERING_PENALTY;  
					  }
				  }			  
			  }
			}
		}
	  return r;
	}
  }
}

