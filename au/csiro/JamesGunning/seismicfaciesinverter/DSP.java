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
/*
  This file is property of the Colorado School of Mines.

  Copyright 2007, Colorado School of Mines,
  All rights reserved.


  Redistribution and use in source and binary forms, with or 
  without modification, are permitted provided that the following 
  conditions are met:

  *  Redistributions of source code must retain the above copyright 
  notice, this list of conditions and the following disclaimer.
  *  Redistributions in binary form must reproduce the above 
  copyright notice, this list of conditions and the following 
  disclaimer in the documentation and/or other materials provided 
  with the distribution.
  *  Neither the name of the Colorado School of Mines nor the names of
  its contributors may be used to endorse or promote products 
  derived from this software without specific prior written permission.

  Warranty Disclaimer:
  THIS SOFTWARE IS PROVIDED BY THE COLORADO SCHOOL OF MINES AND CONTRIBUTORS 
  "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT 
  LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS 
  FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE 
  COLORADO SCHOOL OF MINES OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
  INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, 
  BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; 
  LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER 
  CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, 
  STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING 
  IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE 
  POSSIBILITY OF SUCH DAMAGE.


  Export Restriction Disclaimer:
  We believe that CWP/SU: Seismic Un*x is a low technology product that does
  not appear on the Department of Commerce CCL list of restricted exports.
  Accordingly, we believe that our product meets the qualifications of
  an ECCN (export control classification number) of EAR99 and we believe
  it fits the qualifications of NRR (no restrictions required), and
  is thus not subject to export restrictions of any variety.

  Approved Reference Format:
  In publications, please refer to SU as per the following example:
  Cohen, J. K. and Stockwell, Jr. J. W., (200_), CWP/SU: Seismic Un*x 
  Release No. __: an open source software  package for seismic 
  research and processing, 
  Center for Wave Phenomena, Colorado School of Mines.

  Articles about SU in peer-reviewed journals:
  Saeki, T., (1999), A guide to Seismic Un*x (SU)(2)---examples of data processing (part 1), data input and preparation of headers, Butsuri-Tansa (Geophysical Exploration), vol. 52, no. 5, 465-477.
  Stockwell, Jr. J. W. (1999), The CWP/SU: Seismic Un*x Package, Computers and Geosciences, May 1999.
  Stockwell, Jr. J. W. (1997), Free Software in Education: A case study of CWP/SU: Seismic Un*x, The Leading Edge, July 1997.
  Templeton, M. E., Gough, C.A., (1998), Web Seismic Un*x: Making seismic reflection processing more accessible, Computers and Geosciences.

  Acknowledgements:
  SU stands for CWP/SU:Seismic Un*x, a processing line developed at Colorado 
  School of Mines, partially based on Stanford Exploration Project (SEP) 
  software.
*/

/**
   Routines for convolution, FFTs etc. For convolve, 
   original author, Dave Hale, Colorado
   School of Mines. 

   JG remarks: convolve performance is pretty close to fast
   FFTs for shortish filters (say up to precursor,coda=20) Is slower
   for filters rather longer, but these are unusual in wavelet decon
   problems 
*/

package au.csiro.JamesGunning.seismicfaciesinverter;

import static java.lang.Math.max;
import static java.lang.Math.min;
import java.util.Arrays;

/**
 * Computes the convolution (or cross-correlation) of two sequences.
 * <p>
 * Convolution of one-dimensional sequences x and y is defined generically 
 * by the following sum:
 * <pre><code>
 *   z[i] =  sum x[j]*y[i-j]
 *            j
 * </code></pre>
 * In practice, the sequences x, y, and z are non-zero for only finite 
 * ranges of sample indices i and j, and these ranges determine limits 
 * on the summation index j.
 * <p>
 * Specifically, the sequences x, y, and z are stored in arrays with 
 * zero-based indexing; e.g., x[0], x[1], x[2], ..., x[lx-1], where lx
 * denotes the length of the array x. Sequences are assumed to be zero
 * for indices outside the bounds of these arrays.
 * <p>
 * Note that an array index need not equal its corresponding sample index. 
 * For each sequence, we must specify the sample index of the first sample 
 * in the array of sample values; e.g., kx denotes the sample index of x[0]. 
 * With this distinction between sample and array indices in mind, in terms 
 * of arrays x, y, and z, the convolution sum may be rewritten as
 * <pre><code>
 *             jhi
 *   z[i-k] =  sum  x[j]*y[i-j] ; i = k, k+1, ..., k+lz-1
 *             j=jlo
 * </code></pre>
 * where k = kz-kx-ky, jlo = max(0,i-ly+1), and jhi = min(lx-1,i). The 
 * summation limits jlo and jhi ensure that array indices are always in 
 * bounds. The effect of the three first-sample indices is encoded in the 
 * single shift k.
 * <p>
 * For example, if sequence z is to be a weighted average of the nearest 
 * five samples of sequence y, one might use 
 * <pre><code>
 *   ...
 *   x[0] = x[1] = x[2] = x[3] = x[4] = 1.0/5.0;
 *   conv(5,-2,x,ly,0,y,ly,0,z);
 *   ...
 * </code></pre>
 * In this example, the sequence x is symmetric about the origin, with 
 * first-sample index kx = -2.
 * <p>
 * Cross-correlation is similar to convolution. (Indeed, cross-correlation
 * of x and y equals the convolution of x-reversed and y. The generic 
 * definition of cross-correlation is
 * <pre><code>
 *   z[i] =  sum x[j]*y[i+j]
 *            j
 * </code></pre>
 * Unlike convolution, cross-correlation is not commutative. In other words,
 * the cross-correlation of x and y does not equal the cross-correlation of 
 * y and x.

 */
public class DSP
{
  static void convolve(
    int lx, int kx, float[] x,
    int ly, int ky, float[] y,
    int lz, int kz, float[] z)
  {
    // If necessary, swap x and y so that x is the shorter sequence.
    // This simplifies the logic below.
    if (lx>ly) {
      int lt = lx;  lx = ly;  ly = lt;
      int kt = kx;  kx = ky;  ky = kt;
      float[] t = x;  x = y;  y = t;
    }

    // Bounds for index i.
    int imin = kz-kx-ky;
    int imax = imin+lz-1;

    // Variables that we expect to reside in registers.
    int i,ilo,ihi,j,jlo,jhi,iz;
    float sa,sb,xa,xb,ya,yb;

    // Off left: imin <= i <= -1
    ilo = imin;
    ihi = min(-1,imax);
    for (i=ilo,iz=i-imin; i<=ihi; ++i,++iz)
      z[iz] = 0.0f;

    // Rolling on: 0 <= i <= lx-2 and 0 <= j <= i
    ilo = max(0,imin);
    ihi = min(lx-2,imax);
    jlo = 0;
    jhi = ilo;
    for (i=ilo,iz=i-imin; i<ihi; i+=2,iz+=2,jhi+=2) {
      sa = 0.0f;
      sb = 0.0f;
      yb = y[i-jlo+1];
      for (j=jlo; j<jhi; j+=2) {
        xa = x[j];
        sb += xa*yb;
        ya = y[i-j];
        sa += xa*ya;
        xb = x[j+1];
        sb += xb*ya;
        yb = y[i-j-1];
        sa += xb*yb;
      }
      xa = x[j];
      sb += xa*yb;
      if (j==jhi) {
        ya = y[i-j];
        sa += xa*ya;
        xb = x[j+1];
        sb += xb*ya;
      }
      z[iz  ] = sa;
      z[iz+1] = sb;
    }
    if (i==ihi) {
      jlo = 0;
      jhi = i;
      sa = 0.0f;
      for (j=jlo; j<=jhi; ++j)
        sa += x[j]*y[i-j];
      z[iz] = sa;
    }

    // Middle: lx-1 <= i <= ly-1 and 0 <= j <= lx-1
    ilo = max(lx-1,imin);
    ihi = min(ly-1,imax);
    jlo = 0;
    jhi = lx-1;
    for (i=ilo,iz=i-imin; i<ihi; i+=2,iz+=2) {
      sa = 0.0f;
      sb = 0.0f;
      yb = y[i-jlo+1];
      for (j=jlo; j<jhi; j+=2) {
        xa = x[j];
        sb += xa*yb;
        ya = y[i-j];
        sa += xa*ya;
        xb = x[j+1];
        sb += xb*ya;
        yb = y[i-j-1];
        sa += xb*yb;
      }
      if (j==jhi) {
        xa = x[j];
        sb += xa*yb;
        ya = y[i-j];
        sa += xa*ya;
      }
      z[iz  ] = sa;
      z[iz+1] = sb;
    }
    if (i==ihi) {
      sa = 0.0f;
      for (j=jlo; j<=jhi; ++j)
        sa += x[j]*y[i-j];
      z[iz] = sa;
    }

    // Rolling off: ly <= i <= lx+ly-2 and i-ly+1 <= j <= lx-1
    ilo = max(ly,imin);
    ihi = min(lx+ly-2,imax);
    jlo = ihi-ly+1;
    jhi = lx-1;
    for (i=ihi,iz=i-imin; i>ilo; i-=2,iz-=2,jlo-=2) {
      sa = 0.0f;
      sb = 0.0f;
      yb = y[i-jhi-1];
      for (j=jhi; j>jlo; j-=2) {
        xa = x[j];
        sb += xa*yb;
        ya = y[i-j];
        sa += xa*ya;
        xb = x[j-1];
        sb += xb*ya;
        yb = y[i-j+1];
        sa += xb*yb;
      }
      xa = x[j];
      sb += xa*yb;
      if (j==jlo) {
        ya = y[i-j];
        sa += xa*ya;
        xb = x[j-1];
        sb += xb*ya;
      }
      z[iz  ] = sa;
      z[iz-1] = sb;
    }
    if (i==ilo) {
      jlo = i-ly+1;
      jhi = lx-1;
      sa = 0.0f;
      for (j=jhi; j>=jlo; --j)
    	sa += x[j]*y[i-j];
      z[iz] = sa;
    }
	
    // Off right: lx+ly-1 <= i <= imax
    ilo = max(lx+ly-1,imin);
    ihi = imax;
    for (i=ilo,iz=i-imin; i<=ihi; ++i,++iz)
      z[iz] = 0.0f;
  }
  
  /**
	 double[] version of above
  */
  static void convolve(
    int lx, int kx, double[] x,
    int ly, int ky, double[] y,
    int lz, int kz, double[] z)
  {
    // If necessary, swap x and y so that x is the shorter sequence.
    // This simplifies the logic below.
    if (lx>ly) {
      int lt = lx;  lx = ly;  ly = lt;
      int kt = kx;  kx = ky;  ky = kt;
      double[] t = x;  x = y;  y = t;
    }

    // Bounds for index i.
    int imin = kz-kx-ky;
    int imax = imin+lz-1;

    // Variables that we expect to reside in registers.
    int i,ilo,ihi,j,jlo,jhi,iz;
    double sa,sb,xa,xb,ya,yb;

    // Off left: imin <= i <= -1
    ilo = imin;
    ihi = min(-1,imax);
    for (i=ilo,iz=i-imin; i<=ihi; ++i,++iz)
      z[iz] = 0.0;

    // Rolling on: 0 <= i <= lx-2 and 0 <= j <= i
    ilo = max(0,imin);
    ihi = min(lx-2,imax);
    jlo = 0;
    jhi = ilo;
    for (i=ilo,iz=i-imin; i<ihi; i+=2,iz+=2,jhi+=2) {
      sa = 0.0;
      sb = 0.0;
      yb = y[i-jlo+1];
      for (j=jlo; j<jhi; j+=2) {
        xa = x[j];
        sb += xa*yb;
        ya = y[i-j];
        sa += xa*ya;
        xb = x[j+1];
        sb += xb*ya;
        yb = y[i-j-1];
        sa += xb*yb;
      }
      xa = x[j];
      sb += xa*yb;
      if (j==jhi) {
        ya = y[i-j];
        sa += xa*ya;
        xb = x[j+1];
        sb += xb*ya;
      }
      z[iz  ] = sa;
      z[iz+1] = sb;
    }
    if (i==ihi) {
      jlo = 0;
      jhi = i;
      sa = 0.0;
      for (j=jlo; j<=jhi; ++j)
        sa += x[j]*y[i-j];
      z[iz] = sa;
    }

    // Middle: lx-1 <= i <= ly-1 and 0 <= j <= lx-1
    ilo = max(lx-1,imin);
    ihi = min(ly-1,imax);
    jlo = 0;
    jhi = lx-1;
    for (i=ilo,iz=i-imin; i<ihi; i+=2,iz+=2) {
      sa = 0.0;
      sb = 0.0;
      yb = y[i-jlo+1];
      for (j=jlo; j<jhi; j+=2) {
        xa = x[j];
        sb += xa*yb;
        ya = y[i-j];
        sa += xa*ya;
        xb = x[j+1];
        sb += xb*ya;
        yb = y[i-j-1];
        sa += xb*yb;
      }
      if (j==jhi) {
        xa = x[j];
        sb += xa*yb;
        ya = y[i-j];
        sa += xa*ya;
      }
      z[iz  ] = sa;
      z[iz+1] = sb;
    }
    if (i==ihi) {
      sa = 0.0;
      for (j=jlo; j<=jhi; ++j)
        sa += x[j]*y[i-j];
      z[iz] = sa;
    }

    // Rolling off: ly <= i <= lx+ly-2 and i-ly+1 <= j <= lx-1
    ilo = max(ly,imin);
    ihi = min(lx+ly-2,imax);
    jlo = ihi-ly+1;
    jhi = lx-1;
    for (i=ihi,iz=i-imin; i>ilo; i-=2,iz-=2,jlo-=2) {
      sa = 0.0;
      sb = 0.0;
      yb = y[i-jhi-1];
      for (j=jhi; j>jlo; j-=2) {
        xa = x[j];
        sb += xa*yb;
        ya = y[i-j];
        sa += xa*ya;
        xb = x[j-1];
        sb += xb*ya;
        yb = y[i-j+1];
        sa += xb*yb;
      }
      xa = x[j];
      sb += xa*yb;
      if (j==jlo) {
        ya = y[i-j];
        sa += xa*ya;
        xb = x[j-1];
        sb += xb*ya;
      }
      z[iz  ] = sa;
      z[iz-1] = sb;
    }
    if (i==ilo) {
      jlo = i-ly+1;
      jhi = lx-1;
      sa = 0.0;
      for (j=jhi; j>=jlo; --j)
    	sa += x[j]*y[i-j];
      z[iz] = sa;
    }
	
    // Off right: lx+ly-1 <= i <= imax
    ilo = max(lx+ly-1,imin);
    ihi = imax;
    for (i=ilo,iz=i-imin; i<=ihi; ++i,++iz)
      z[iz] = 0.0;
  }

  /** 
	  Dummy testbed for method. Shows convolution of two impulses.
	  furnish also N lambda as commandline args (N=2^p) for variety, e.g.
	  java DSP 64 20 | graphing-program
  */
  public static void main(String[] args) 
  {
	  float[] a;
	  float[] b;
	  float[] ans;

	  int i,j,N=128;
	  float lambda=20.0f;


	  if (args.length>1) 
		{
		  N=Integer.parseInt(args[0]);
		  lambda=Float.parseFloat(args[1]);
		  if (lambda>=N) 
			{
			  System.err.println("usage: java DSP [N lambda]");
			  System.exit(0);
			}
		}
	  if (N<16) 
		{
		  System.err.println("usage: java DSP [N lambda],    n >= 16 ");
		  System.exit(0);
		}

	  int n=2*N;

	  a = new float[n];
	  b = new float[n];
	  ans = new float[n];
	  
	  // example wavelet
	  int lx,kx;
	  float spacing,ls,x;
	  spacing = (float)(lambda/(2.0*Math.PI));
	  ls = spacing*spacing;
	  lx = (int)min(5*spacing,N-1);
	  kx = lx;
	  //System.out.println("lx="+lx);
	  for (i=-kx;i<=lx;i++)
		{
		  float lam = (i>=0) ? ls: (0.8f*ls);
		  x=i*i;
		  b[i+kx]=(x=((1.0f-x/lam)*(float)Math.exp(-0.5*x/lam)));
		  //b[i+kx]=(i>=0)? (1.0f/(x+1)) : 0f;
		  if (i>=0) System.out.println(b[i+kx]);
		}
	  System.out.println("");

	  // impulses
	  a[0]=0.95f;
	  a[N/4]=1.0f;
	  a[N/2]=0.6666f;
	  a[(int)(0.45*N)]=1.5f;

	  if (!true)
		{
		  for (i=0;i<N;i++) System.out.println(a[i]); System.out.println("");
		  DSP.convolve(lx+kx,-kx,b,n,0,a,n,0,ans);
		  for (i=0;i<N;i++) System.out.println(ans[i]); System.out.println("");
		}
	  else
		{
		  // Demo to show that DSP has edge effects if we which to convolve only a sub-sequence
		  // of a with the response b
		  Arrays.fill(a,0,a.length,0f);
		  a[n/8]=0.9f;
		  a[n/4]=0.8f;
		  a[3*n/8]=0.7f;
		  a[n/2-1]=0.5f;  // <- edge effect we wish to not see. Bleeds into interval [n/2...n-1]
		  a[5*n/8]=-0.6f;
		  a[3*n/4]=-0.5f;
		  a[7*n/8]=-0.4f;
		  for (i=0;i<n;i++) System.out.println(a[i]); System.out.println("");
		  DSP.convolve(lx+kx,-kx,b,  n,-n/2,a, n,0,ans);  // convolve right half of sequence a
		  for (i=0;i<n;i++) System.out.println(ans[i]); System.out.println("");
		}  
	  // thrashing test...
	  int Ntry=100;
	  long t=System.currentTimeMillis();
	  for (i=0;i<Ntry;i++) DSP.convolve(lx+kx,-kx,b,n,0,a,n,0,ans);
	  System.err.println("Mean time per conv (us) = "+1e3*(System.currentTimeMillis()-t)/(double)Ntry);
  }


  /** 
	  Zero offset FFT <br>
	  Computes the DFT of a set of real data in data1[0..n-1], going forwards or
	  backwards according to isign=1 or -1 respectively. the inverse transform must be
	  multiplied by 2/n.<br>
	  n <b>MUST</b> be a power of 2.<br>
	  See NR section 12.3 for all the gory detail.
  */
  public static void realftZO(double data[], int n, int isign)
  {
	int i,i1,i2,i3,i4,np3;
	double c1=0.5,c2,h1r,h1i,h2r,h2i;
	double wr,wi,wpr,wpi,wtemp,theta;

	theta=Math.PI/(double) (n>>1);
	if (isign == 1) 
	  {
		c2 = -0.5;
		four1ZO(data,n>>1,1);
	  } 
	else 
	  {
		c2=0.5;
		theta = -theta;
	  }
	wtemp=Math.sin(0.5*theta);
	wpr = -2.0*wtemp*wtemp;
	wpi=Math.sin(theta);
	wr=1.0+wpr;
	wi=wpi;
	np3=n+3;
	for (i=2;i<=(n>>2);i++) 
	  {
		// unit-offset line... i4=1+(i3=np3-(i2=1+(i1=i+i-1)));
		i1=i+i-2;
		i2=i1+1;		
		i3=np3-i2-2;		
		i4=i3+1;
		h1r=c1*(data[i1]+data[i3]);
		h1i=c1*(data[i2]-data[i4]);
		h2r = -c2*(data[i2]+data[i4]);
		h2i=c2*(data[i1]-data[i3]);
		data[i1]=h1r+wr*h2r-wi*h2i;
		data[i2]=h1i+wr*h2i+wi*h2r;
		data[i3]=h1r-wr*h2r+wi*h2i;
		data[i4] = -h1i+wr*h2i+wi*h2r;
		wr=(wtemp=wr)*wpr-wi*wpi+wr;
		wi=wi*wpr+wtemp*wpi+wi;
	  }
	if (isign == 1) 
	  {
		data[0] = (h1r=data[0])+data[1];
		data[1] = h1r-data[1];
	  } 
	else 
	  {
		data[0]=c1*((h1r=data[0])+data[1]);
		data[1]=c1*(h1r-data[1]);
		four1ZO(data,n>>1,-1);
	  }
  }

  /** 
		Zero-offset FFT<br>.
		Replaces data[0..2*nn-1] by its DFT, if isign=1, otherwise
		replaces data[0..2*nn-1] by nn times its inverse DFT, if
		isign=-1. data[0..2*nn-1] is a complex array of length nn.  <br>
		nn <b>MUST</b> be a
        power of 2.<br>
  */
  public static void four1ZO(double data[], int nn, int isign)
  {
	int n,mmax,m,j,istep,i;
	double wtemp,wr,wpr,wpi,wi,theta;
	double tempr,tempi,swap,TWOPI=2.0*Math.PI;

	n=nn << 1;
	j=1;
	for (i=1;i<n;i+=2) 
	  {
		if (j > i) 
		  {
			swap=data[j-1];data[j-1]=data[i-1];data[i-1]=swap;
			swap=data[j];data[j]=data[i];data[i]=swap;
		  }
		m=n >> 1;
		while (m >= 2 && j > m) 
		  {
			j -= m;
			m >>= 1;
		  }
		j += m;
	  }
	mmax=2;
	while (n > mmax) 
	  {
		istep=mmax << 1;
		theta=isign*(TWOPI/mmax);
		wtemp=Math.sin(0.5*theta);
		wpr = -2.0*wtemp*wtemp;
		wpi=Math.sin(theta);
		wr=1.0;
		wi=0.0;
		for (m=1;m<mmax;m+=2) 
		  {
			for (i=m;i<=n;i+=istep) 
			  {
				j=i+mmax;
				tempr=wr*data[j-1]-wi*data[j];
				tempi=wr*data[j]+wi*data[j-1];
				data[j-1]=data[i-1]-tempr;
				data[j]=data[i]-tempi;
				data[i-1] += tempr;
			 	data[i] += tempi;
			  }
			wtemp=wr;
			wr=wtemp*wpr-wi*wpi+wr;
			wi=wi*wpr+wtemp*wpi+wi;
		  }
		mmax=istep;
	  }
  }
}