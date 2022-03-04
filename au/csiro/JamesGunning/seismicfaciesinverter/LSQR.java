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

import static java.lang.Math.*;
import java.util.Arrays;
import java.io.*;

import cern.colt.matrix.impl.*;
import cern.colt.matrix.linalg.*;

import static au.csiro.JamesGunning.seismicfaciesinverter.Util.sqr;

/**
   Simplified java implementation of Paige & Saunders LSQR solution of:<p> x =
   argmin ||Ax-b||^2<p> in least-squares sense. See<p> 

   <i>C. C. Paige
   and M. A. Saunders, LSQR: An algorithm for sparse linear equations
   and sparse least squares, TOMS 8(1), 43--71 (1982).  C. C. Paige
   and M. A. Saunders, Algorithm 583; LSQR: Sparse linear equations
   and least-squares problems, TOMS 8(2), 195--209 (1982).</i><p>

   <b>N.B.</b> So far this class applies only the S2 termination criterion in these papers (seems
   to be sufficient for seismic problems)

   Operations v=A.x and v=A^T.x are supplied by the function
   Av_product(transp,x,v) required by <i>ConjGradInterface</i>, and these are usually (of course) 
   sparse operations. In typical usage, the calling class supplies/implements 
   the method Av_product() via <i>implements ConjGradInterface</i>.

   Typical usage: see LSQtest class below<p>

   <pre>{@code
   class LSQRTest implements ConjGradInterface
   {
     double[][] A;   // or, usually, some sparse matrix beast
   
     void example_routine()
     {
       // set up A[n][m], 
       // set up RHS b[n], 
       // allocate space x[m]

       LSQR solver = new LSQR(true,this);
       solver.CG_solve(b,x);
     }

     public void Av_product(boolean transp,double[] v,double[] a)
     {
       // form products a = A.v, or a = A^T.v here
     }
   }
   }</pre>
*/
public class LSQR
{
  /**
	 Control noisiness via this
  */
  boolean verbose = true;
  /**
	 Control S2 termination criterion via this
  */
  double eps_CG = 1e-6;
  
  ConjGradInterface CGI;

  /**
	 Standard constructor for solver, with reference to a class that
	 implements the interface methods in ConjGradInterface
	 @param verbose set level of noise. Suggest 0 or 1.
	@param CGI class that implements ConjGradInterface
  */
  public LSQR(boolean verbose,ConjGradInterface CGI)
  {
	this.CGI = CGI;
	this.verbose = verbose;
  }

  
  /**
	 Solve the ordinary least squares problem<p>
	 x = argmin ||Ax - b||^2<p>

	 The matrix A is implicitly represented by the interface function
	 referred to in ConjGradInterface<p>
	 @param x unknown vector of least squares system
	 @param b data or RHS vector of least squares system
	 @return solution is placed into x[]
 */
  public void CG_solve(double[] b,double[] x)
  {
	// CG method of Paige & Saunders (LSQR)
	// relies on calling class's Av_product() 
	// Unknown is of size N, rhs of size Nd
	int i,j,N,Nd;
	double[] _u,_v,_u_next,_v_next;
	double[] u,u_next,v,v_next,w,tmp;
	double[] beta={0},alpha={1};
	double[] beta_next={0},alpha_next={0};
	double s,phi,phibar,rho,rhobar,c,theta_next,rhobar_next,phibar_next,bbnorm;

	N = x.length;
	Nd = b.length;
	// actual memory
	_u = new double[Nd];
	_u_next = new double[Nd];
	_v = new double[N];
	_v_next = new double[N];
	w = new double[N];
	//	x = double[N], passed in
	// must initialise x
	// swapping pointers
	u=_u; 
	v=_v;
	u_next = _u_next;
	v_next = _v_next;

	// (1) Initialize
	System.arraycopy(b,0,u,0,Nd);
	normalize(u,beta);
	CGI.Av_product(true,u,v);
	normalize(v,alpha);
	System.arraycopy(v,0,w,0,N);
	Arrays.fill(x,0.0);
	phibar=beta[0];
	rhobar=alpha[0];
	// matrix norm
	bbnorm = 0.0;
	// iterates
	for(j=0;j<100*N;j++)
	  {
		// P & S step 3: bi-diagonalization
		CGI.Av_product(false,v,u_next);
		for(i=Nd-1,s=alpha[0]; i>=0; i--) u_next[i] -= s * u[i];
		normalize(u_next,beta_next);
		CGI.Av_product(true,u_next,v_next);
		for(i=N-1,s=beta_next[0]; i>=0; i--) v_next[i] -= s * v[i];
		normalize(v_next,alpha_next);

		// accumulate this quantity to estimate Frobenius norm of matrix A
		bbnorm += sqr(alpha_next[0])+ sqr(beta_next[0]);
		// next orth. transform.
		rho = hypot(rhobar,beta_next[0]);
		//rho = sqrt(sqr(rhobar)+sqr(beta_next[0]));
		c =  rhobar/rho;
		s = beta_next[0]/rho;
		theta_next = s*alpha_next[0];
		rhobar_next = -c*alpha_next[0];
		phi = c*phibar;
		phibar_next  = s* phibar;
	  
		// update x,w
		s = phi/rho;
		for(i=N-1; i>=0; i--) x[i] += s*w[i];
		s = theta_next/rho;
		for(i=N-1; i>=0; i--) w[i] = v_next[i] - s*w[i];

		// test for convergence...
		// ATr_norm = ||A^T r_i|| = eqn 5.4 P&S
		// here ||r| = phibar_next (5.2), P & S
		double ATr_norm = phibar_next*alpha_next[0]*abs(c);

		if (verbose && (j%100==0)) System.out.printf("j=%d, ||r||=%8g%n",j,phibar_next);
		// stopping criterion S2 ||A^T.r_k||/||A||||r_k|| < eps
		double S2 = ATr_norm/(sqrt(bbnorm)*phibar_next);
		if (S2< eps_CG) 
		  {
			if (verbose) System.out.printf("Broke at j=%d, ||S2||=%8g%n",j,S2);
			break;
		  }
		// reset variables to point at correct place 
		alpha[0] = alpha_next[0];
		rhobar = rhobar_next;
		phibar =  phibar_next;
		tmp = u_next; u_next = u; u = tmp;
		tmp = v_next; v_next = v; v = tmp;
	  }
  }

  private final void normalize(double[] u,double[] norm)
  {
	int i,n=u.length;
	double s=0.0;
	for (i=n-1; i>=0; i--) s += u[i]*u[i];
	norm[0] = s = sqrt(s);
	if (s>0) for(i=n-1; i>=0; i--) u[i]/=s;
  }

  /** 
	  Dummy testbed for method. Solve problem of size N
	  with inverse-smoothing-like LSQ characteristics. See source for
	  more detail. Run this main standalone as a demo if required.
  */
  public static void main(String[] args) 
  {
	int N=1;
	if (args.length==1) 
	  {
		N=Integer.parseInt(args[0]);
	  }
	else {System.err.println("usage: java LSQR N");System.exit(0);}

	LSQR.LSQRTest test = new LSQR.LSQRTest(N);
	test.do_CG_test();
  }

  public static class LSQRTest implements ConjGradInterface
  {
	int N;
	DenseDoubleMatrix2D Atest=null;
	int A_test_bw; 
	cern.colt.matrix.impl.RCDoubleMatrix2D Aelems;

	public LSQRTest(int n)
	{
	  N=n;
	}

	// Main CG A.x product routine
	// returns a = A.v or a=A^T.v 
	public void Av_product(boolean transp,double[] v,double[] a)
	{
	  if (true)
		{
		  // "Fast" sparse implementation
		  final double[] _v = v;
		  final double[] _a = a;
		  Arrays.fill(_a,0.0);
		  if (!transp)
			{
			  Aelems.forEachNonZero(new cern.colt.function.IntIntDoubleFunction() {
								  public double apply(int i, int j, double x) {
									_a[i] += x * _v[j];
									return x;}});
			}
		  else
			{
			 Aelems.forEachNonZero(new cern.colt.function.IntIntDoubleFunction() {
								  public double apply(int i, int j, double x) {
									_a[j] += x * _v[i];
									return x;}}); 
			}
		}
	  else
		{
		  // "Literal" implementation, for reference. Lots of 0 multiplications
		  int i,j,jmin,jmax,Nr;
		  double s;
		  Nr = Atest.rows();
		  if (!transp)
			{
			  for(i=0;i<Nr;i++)
				{
				  for(j=0,s=0.0;j<N;j++) s += Atest.getQuick(i,j)*v[j];
				  a[i]=s;
				}
			}
		  else
			{
			  for(i=0;i<N;i++)
				{
				  //jmin = max(0,i-A_test_bw);
				  //jmax = min(Nr-1,i+A_test_bw);
				  for(j=0,s=0.0;j<Nr;j++) s += Atest.getQuick(j,i)*v[j];
				  a[i]=s;
				}
			}
		}
	}
  
	// tests of correctness & speed of CG method. N=num unknowns
	// Quasi 2-stack setup
	void do_CG_test()
	{
	  int i,j,Nr;

	  Nr = 2*N;
	  double[] b = new double[Nr];
	  double[] x = new double[N];
	  Atest = new DenseDoubleMatrix2D(Nr,N);
	  A_test_bw = 10;
	  double eps = 0.1;
	  double c,g,w = 1.0/max(1.0,2.0*A_test_bw);
	  // top block - 1st stack
	  for(i=0;i<N;i++)
		{
		  for(j=max(0,i-A_test_bw); j<=min(N-1,i+A_test_bw);j++) 
			Atest.setQuick(i,j,w);
		  b[i] = 1.0+i/(double)N;
		}
	  // "2nd stack"
	  if (Nr==2*N)
		{
		  for(i=N;i<Nr;i++) b[i] = 2.0+1.0/(i+10.0); // data
		  DenseDoubleMatrix2D A21 = (DenseDoubleMatrix2D)Atest.viewPart(N,0,N,N);
		  A21.assign((DenseDoubleMatrix2D)Atest.viewPart(0,0,N,N));
		}
	  // stabilise top block
	  for(i=0;i<N;i++) Atest.setQuick(i,i,eps);

	  // Set up sparse RC matrix for Av_product demo
	  Aelems = new cern.colt.matrix.impl.RCDoubleMatrix2D(Nr,N);
	  for(i=0;i<Nr;i++)
		{
		  for (j=0;j<N;j++) if ((c = Atest.getQuick(i,j)) != 0) Aelems.setQuick(i,j,c);
		}

	  // timing test of CG method
	  System.out.printf("Running CG solver...%n");
	  LSQR solver = new LSQR(true,this);
	  int Ntry=2;
	  long t=System.currentTimeMillis();
	  for(i=0;i<Ntry;i++) solver.CG_solve(b,x);
	  System.out.printf("System size %d, CG time per solve (ms) = %g%n",
						N,(System.currentTimeMillis()-t)/(double)Ntry);

	  System.out.printf("Running direct solvers...%n");
	  // correctness test
	  Blas blas = SeqBlas.seqBlas;
	  DenseDoubleMatrix2D H = new  DenseDoubleMatrix2D(N,N);
	  blas.dgemm(true,false,1.0,Atest,Atest,0,H); // H=A^T.A
	
	  // solve
	  DenseDoubleMatrix2D rhs = new DenseDoubleMatrix2D(Nr,1);
	  DenseDoubleMatrix2D Atb = new DenseDoubleMatrix2D(N,1);
	  for(i=0;i<Nr;i++) rhs.setQuick(i,0,b[i]);

	  blas.dgemm(true,false,1.0,Atest,rhs,0,Atb); // Atb = A^T.b
	  t = System.currentTimeMillis();
	  CholeskyDecomposition chol = new CholeskyDecomposition(H);
	  DenseDoubleMatrix2D ans = (DenseDoubleMatrix2D)chol.solve(Atb); 
	  System.out.printf("Cholesky time per solve (ms) = %g%n",
						(double)(System.currentTimeMillis()-t));
	  // dump text 
	  try
		{
		  PrintWriter f = new PrintWriter(new BufferedWriter(new FileWriter("test_answers.txt")));
		  f.printf("#Cholesky-answer CG-answer difference fractional-error%n");
		  for(i=0;i<N;i++) 
			{
			  c=ans.getQuick(i,0); 
			  g=x[i];
			  f.printf("%15.8g %15.8g %15.8g %15.8g%n",c,g,abs(c-g),abs(c-g)/((c!=0.0) ? abs(c) : 1.0));
			}
		  f.close();
		  System.out.println("Wrote test_answers.txt");
		}
	  catch (IOException ioe) {};

	}	
  }
}
