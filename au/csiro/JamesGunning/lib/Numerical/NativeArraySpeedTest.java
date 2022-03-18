package au.csiro.JamesGunning.lib.Numerical;

import java.io.*;

/**
   Basic class to test native dgemm speeds.
   Recent compilers claim they can do things to improve matters
   here. This *very simple* class tests this claim. 
   Compare to the colt  BenchmarkMatrix class.

   @author james.gunning@dpr.csiro.au
   @version 1.0, 9/5/2003 
*/

public final class NativeArraySpeedTest
{
  public static void main(String[] args)
  {
	int i,j,k,l,ii;
	double[][] A,B;
	double[] At,Att,Bt;
	int[] sizes={5, 20, 50, 100, 300, 500};
	long time;
	double perf,nReps;

	for (ii=0;ii<sizes.length;ii++)
	  {
		l=sizes[ii];
		A = new double[l][l];
		B = new double[l][l];
		// fill
		for(j=0;j<l;j++) {
		  for(k=0;k<l;k++) {
			A[j][k]=Math.random();
		  }
		}
		// time
		time=System.currentTimeMillis();
		nReps=0;
		do 
		  {
			for(i=0;i<l;i++) {
			  Bt=B[i];
			  At=A[i];
			  for(j=0;j<l;j++) {
				Att=A[j];
				for(k=0;k<l;k++) {
				  // a clever JIT ought to be able to do good stuff here
				  // B = A . A^T
				  Bt[j] += At[k]*Att[k];
				}
			  }
			}
			nReps++;
		  }
		// at least 1 second per size 
		while ((System.currentTimeMillis()-time)<1000);
		perf = 1e-3*nReps*l*l*l/((double)(System.currentTimeMillis()-time));
		System.out.printf("DGEMM: Size=%4d, Mflops= %7.2f%n",l,perf);

		// time
		/*
		  time=System.currentTimeMillis();
		  nReps=0;
		  do 
		  {
		  for(i=0;i<l;i++) {
		  double[] Al=A[i];
		  double[] Bl=B[i];
		  for(j=0;j<l;j++) {
		  double[] Ar=A[j];
		  double s=0;
		  for(k=0;k<l;k++) {
		  // a clever JIT ought to be able to do good stuff here
		  // B = A . A^T
		  s += Al[k]*Ar[k];
		  }
		  Bl[j]=s;
		  }
		  }
		  nReps++;
		  }
		  // at least 1 second per size
		  while ((System.currentTimeMillis()-time)<1000);
		  perf = 1e-3*nReps*l*l*l/((double)(System.currentTimeMillis()-time));
		  System.out.println("DGEMM: Hard-coded Size="+l+" Mflops= "+perf);
		*/
	  }
  }
}
