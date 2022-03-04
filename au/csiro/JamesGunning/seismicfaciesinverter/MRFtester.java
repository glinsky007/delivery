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


/** 
	Testing framework for up/down recursion algorithms
	for 1D Markov chain
*/

public class MRFtester
{
  public static void main(String args[])
  {
	int i,l,Nm=10,Nf=2;
	double w1=0.5,xi=.5;
	boolean sample=false;

	MRFtester T= new MRFtester();

	String usage="usage: java MRFtester N(>0) Nstates(>0) abundance_state_0 (0<abun<1) xi (0<xi<1) [-s (to sample)] [-B 2d belief prop..]";
	if ((l = args.length)>=4) 
	  {
		Nm=Integer.parseInt(args[0]);
		Nf=Integer.parseInt(args[1]);
		w1=Double.parseDouble(args[2]);
		xi=Double.parseDouble(args[3]);	
		for(i=4;i<l;i++)
		  {
			if (args[i].equals("-s")) sample=true;
		  }
		if ((Nm<1) || (Nf<1) || w1<=0 || w1>=1
			|| xi<=0 || (xi>=1)) 
		  {
			System.err.println(usage);
			System.exit(0);
		  }
	  }
	else
	  {
		System.err.println(usage);
		System.exit(0);
	  }
	T.run(Nm,Nf,w1,xi,sample);
  }

  void run(int Nm,int Nf,double _w1,double xi,boolean sample)
  {
	int i,j,k,l,I,Ip=0;
	double A,B,a,b,c,d,amin,w1=_w1;
	double r,s;
	double[][] Pu,Pd;
	double[][][] Puj,Pdj;

	// likelihoods
	double[][] zm =new double[Nm][Nf];
	if (true)
	  {
		for(k=0;k<Nm;k++)
		  {
			for(l=0;l<Nf;l++) zm[k][l] = 1;
		  }
	  }


	// up
	double[] pI=new double[Nf];
	for(j=0;j<Nf;j++) 
	  {
		pI[j] = (j==0) ? w1 : ((1.0-w1)/(Nf-1.0));
	  }

	// Transition prob matrix.
	double[][] Tr=new double[Nf][Nf];
	if (Nf>1)
	  {
		amin = max(0,2-1/w1);
		// xi =  variable in [0,1]					
		// a = amin + xi*(1-amin); all possible models
		a = w1+xi*(1-w1);  // just +vely correlated models
		b = w1*(1.0-a)/(1-w1);
		c = (1.0-a)/(Nf-1.0);
		d = (1.0-w1*(2-a))/((1-w1)*(Nf-1));
		for(k=0;k<Nf;k++) Tr[0][k] = (k==0)? a : b;					
		System.err.printf("a b c d = %6g %6g %6g %6g %n",a,b,c,d);
		for(j=1;j<Nf;j++)
		  for(k=0;k<Nf;k++) Tr[j][k] = (k==0)? c : d;
	  } else Tr[0][0]=1.0;
				
	Pu = new double[Nm][Nf];
	Puj = new double[Nm][Nf][Nf];
	Pd = new double[Nm][Nf];
	Pdj = new double[Nm][Nf][Nf];

	

	// UP pass (ala Scott)
	for(j=0,A=0.0;j<Nf;j++) 
	  {
		Pu[Nm-1][j] = zm[Nm-1][j]*pI[j];
		A+=Pu[Nm-1][j];
	  }
	for(j=0;j<Nf;j++) Pu[Nm-1][j] /= A;
	for(i=Nm-2;i>=0;i--)
	  {
		for(j=0,B=0.0;j<Nf;j++)
		  for (k=0;k<Nf;k++)
			{
			  Puj[i+1][j][k] = zm[i][k] * Tr[k][j] * Pu[i+1][j];
			  B += Puj[i+1][j][k];
			}
		for(j=0;j<Nf;j++)
		  for (k=0;k<Nf;k++) Puj[i+1][j][k] /= B;
		for(k=0;k<Nf;k++) 
		  {
			for(j=0,B=0.0;j<Nf;j++) B += Puj[i+1][j][k];
			Pu[i][k] = B;
		  }
	  }
	// DOWN pass
	i=0;
	for (k=0;k<Nf;k++) Pd[0][k] = Pu[0][k];
	if (sample)
	  {
		r=random();
		for(I=0,s=0;I<Nf;I++) {s+=Pd[0][I]; if(s>r) {Ip=I;break;}}
		System.out.printf("%d %d%n%d %d%n",i,I,i+1,I);
	  }
	for(i=1;i<Nm;i++)
	  {
		for(j=0;j<Nf;j++)
		  for (k=0;k<Nf;k++)
			{
			  Pdj[i][j][k] = Puj[i][j][k] / Pu[i-1][k];
			}
		for(j=0;j<Nf;j++) 
		  {
			for(k=0,B=0.0;k<Nf;k++) B += Pdj[i][j][k] * Pd[i-1][k];
			Pd[i][j] = B;
		  }
	  if (sample)
		{
		  r=random();
		  for(I=0,s=0;I<Nf;I++) {s += Pdj[i][I][Ip]; if(s>r) {Ip=I; break;}} 
		  System.out.printf("%d %d%n%d %d%n",i,I,i+1,I);
		}
	  }	
	if (!sample)
	  {
		System.out.println("State marginal probabilities...");
		for(i=0;i<Nm;i++)
		  {
			
			for(k=0;k<Nf;k++)
			  {
				zm[i][k] = Pd[i][k];
				System.out.printf("%-10.3g ",zm[i][k]);
			  }
			System.out.println("");		  
		  }
	  }
	
	// Belief Propagation message passing approach
	double[][] messL_N = new double[Nm][Nf];
	double[][] messL_O = new double[Nm][Nf];
	double[][] messR_N = new double[Nm][Nf];
	double[][] messR_O = new double[Nm][Nf];
	double[] Bm = new double[Nf];

	fill(messL_O,1.0);
	fill(messL_N,1.0);
	fill(messR_O,1.0);
	fill(messR_N,1.0);

	double[][] _Vs=null;
	double[][] Vs= new double[Nf][Nf];
	for(i=0;i<Nf;i++)
	  {
		for(j=0;j<Nf;j++) Vs[i][j] = (i==j) ? 1: 0.15;
	  }

	_Vs=Vs;

	if (false)
	  {
		int jp,p,q,iter;
		double nrm;
		boolean doLeft = false;
		System.out.printf("Belief prop:%n");
		for(iter=0;iter<6;iter++)
		  {
			// right
			for(i=0;i<Nm;i++)
			  {
				for(q=0,nrm=0;q<Nf;q++)
				  {
					if (i>0)
					  {
						for (r=0,p=0;p<Nf;p++)
						  {
							// product over neighbours...
							s = messR_O[i-1][p];
							// s *=  _Vs[q][p]; // Tr[q][p];
							// s *= pI[p];
							s *= Tr[q][p];
							r+=s;
						  }
					  }
					else r=pI[q];  // r=1?
					messR_N[i][q] = r;
					nrm += messR_N[i][q];
				  }
				if(nrm!=0) for(q=0;q<Nf;q++) messR_N[i][q]/=nrm; 
			  }


			// left
			if (doLeft)
			  {
				for(i=Nm-1;i>=0;i--)
				  {
					for(q=0,nrm=0;q<Nf;q++)
					  {
						if (i!=(Nm-1))
						  {
							for (p=0,r=0;p<Nf;p++)
							  {
								// product over neighbours...
								s = messL_O[i+1][p];
								// s *=  _Vs[q][p]; 
								s *= Tr[q][p];
								r+=s;
							  }
						  }
						else r=pI[q];  // r=1?
						messL_N[i][q] = r;
						nrm += messL_N[i][q];
					  }
					if(nrm!=0) for(q=0;q<Nf;q++) messL_N[i][q]/=nrm;
				  }
			  }

			// marginals(must be normalised)
			for(i=0;i<Nm;i++)
			  {
				for (q=0,r=0;q<Nf;q++) 
				  {
					s = (i>0)? messR_N[i-1][q] : pI[q];
					if(doLeft) s *= (i<=(Nm-2)) ? messL_N[i+1][q] : pI[q];
					Bm[q]=s;
					r+=s;
				  }
				for (q=0;q<Nf;q++) 
				  {
					System.out.printf("%-10.3g ",Bm[q]/r);
				  }
				System.out.printf("%n");
			  }
			System.out.printf("%n");

			copy(messR_O,messR_N);
			copy(messL_O,messL_N);
		  }

		// Two-way model setting equil from point abundances

		System.out.printf("2-way Belief prop, point abundances:%n");
		for(i=0;i<Nf;i++)
		  {
			for(j=0;j<Nf;j++) Vs[i][j] = (i!=j) ? (xi/(Nf-1)) : (1.0-xi);
		  }
		_Vs=Vs;
		fill(messL_O,1.0);
		fill(messL_N,1.0);
		fill(messR_O,1.0);
		fill(messR_N,1.0);

		for(iter=0;iter<10;iter++)
		  {
			// right
			for(i=0;i<Nm;i++)
			  {
				for(q=0,nrm=0;q<Nf;q++)
				  {
					if (i>0)
					  {
						for (r=0,p=0;p<Nf;p++)
						  {
							// product over neighbours...
							s = messR_O[i-1][p];
							s *=  _Vs[q][p];
							s *= pI[p];
							r+=s;
						  }
					  }
					else 
					  {
						r=1;//pI[q];  // r=1?
					  }
					messR_N[i][q] = r;
					nrm += messR_N[i][q];
				  }
				if (nrm!=0) for(q=0;q<Nf;q++) messR_N[i][q]/=nrm; 
			  }

			// left-going
			for(i=Nm-1;i>=0;i--)
			  {
				for(q=0,nrm=0;q<Nf;q++)
				  {
					if (i!=(Nm-1))
					  {
						for (p=0,r=0;p<Nf;p++)
						  {
							// product over neighbours...
							s = messL_O[i+1][p];
							s *=  _Vs[q][p]; 
							s *= pI[p];
							r+=s;
						  }
					  }
					else r=1;//pI[q];  // r=1?
					messL_N[i][q] = r;
					nrm += messL_N[i][q];
				  }
				if(nrm!=0) for(q=0;q<Nf;q++) messL_N[i][q]/=nrm;
			  }

			// marginals(must be normalised)
			for(i=0;i<Nm;i++)
			  {
				for (q=0,r=0;q<Nf;q++) 
				  {
					s = (i>0)? messR_N[i-1][q] : 1;//pI[q];
					s *= (i<=(Nm-2)) ? messL_N[i+1][q] : 1;//pI[q];
					s *=pI[q];
					Bm[q]=s;
					r+=s;
				  }
				for (q=0;q<Nf;q++) 
				  {
					System.out.printf("%-10.3g ",Bm[q]/r);
				  }
				System.out.printf("%n");
			  }
			System.out.printf("%n");

			copy(messR_O,messR_N);
			copy(messL_O,messL_N);
		  }
	  }
  }


  final private int from_indx(int i, int k, int Nx, int Nz)
  {
	int iKs=-1;
	if (Nz==1)
	  {
		if (k==(i-1)) iKs = 0;
		else iKs = 2;
	  }
	else if (Nx==1)
	  {
		if (k==(i-1)) iKs = 3;
		else iKs=1;
	  }
	else
	  {
		if (k==(i+Nz)) iKs = 2;
		else if (k==(i-1)) iKs = 3;
		else if (k==(i-Nz)) iKs = 0;
		else iKs=1;
	  }
	return iKs;
  }

  public static void fill(double[][] f,double v)
  {
	int i,j,Nx,Ny;
	Nx=f.length;
	Ny=f[0].length;
	for(i=0;i<Nx;i++)
	  for(j=0;j<Ny;j++)
		f[i][j]=v;
  }

  public static void copy(double[][] to,double[][] from)
  {
	int i,j,k,Nx,Ny;
	Nx=to.length;
	Ny=to[0].length;
	for(i=0;i<Nx;i++)
	  for(j=0;j<Ny;j++)
		to[i][j] = from[i][j];
  }
}