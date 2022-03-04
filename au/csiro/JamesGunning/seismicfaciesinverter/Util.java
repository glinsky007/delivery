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
import java.lang.*;
import java.io.*;

import static java.lang.Math.*;

import cern.colt.matrix.*;
import cern.colt.matrix.impl.*;
import cern.colt.matrix.linalg.*;


/**
   Utility functions
   Some math, also
   for casting byte arrays to int, shorts, floats.   
*/

public class Util
{
 /**
   * @param x
   * @return x^2
   */
  public static final double sqr(double x) 
  {
	return x*x;
  }


  /**
	 Returns left Cholesky matrix L^T of A=L.L^T *in place*. A must be
	 a square matrix A[0....n-1][0...n-1]. A need be supplied only as
	 upper triangle. I.e. if A = L.L^T, returns L^T, an upper
	 triangular matrix.
  */
  static final void CholeskyLtransp(double[][] a)
  {
	int i,j,k,n;
	double s;


	n= a[0].length;

	double[] p = new double[n];
	for (i=0;i<n;i++)
	  {
		for (j=i;j<n;j++)
		  {
			for (s=a[i][j],k=i-1;k>=0;k--) s -= a[i][k]*a[j][k];
			if (i == j) 
			  {
				if (s <= 0.0) 
				  {
					System.err.println("CholeskyL failed!");
				  }
				p[i]=sqrt(s);
			  } 
			else a[j][i]=s/p[i];
		}
	}
	// overwrite diagonals, zero upper part, transpose
	for (i=0;i<n;i++) 
	  {
		a[i][i] = p[i];
		for(j=i+1;j<n;j++) 
		  {
			a[i][j]=a[j][i];
			a[j][i]=0;
		  }
	  }
	p=null;

  }

  /**
	 Returns the inverse of the right trangular matrix R *in place*. R must
	 be a square upper triangular matrix R[0....n-1][0...n-1]. Inverse is also
	 an upper right triangular matrix.
  */
  static final void right_inverse(double[][] R)
  {
	int i,j,k,n;
	double s;
   
	// Main loop.
	n=R[0].length;
	for (j = n-1; j>=0; j--) 
	  {
		R[j][j] = 1.0/R[j][j];
		for (i = j-1; i >=0; i--) 
		  {
			s=0.0;
			for (k = i+1; k <= j ; k++) s-=R[i][k]*R[k][j];
			R[i][j] = s/R[i][i];
		  }
	  }
  }


 /**
   * Utility function to convert 2 bytes into an short.
   *
   * @param bytes[offset], bytes[offset+1]
   *        The bytes.
   * @return
   *        The equivalent short.
   */

  public static final short typecastToShort(byte[] bytes,int offset)
  {
	short value = 0;

	for (int i=offset; i < offset+2; ++i )
	  {
		value = (short) ( ( value << 8 ) | (bytes[i] & 0xFF)); 
	  }
	return value;
  }
  
  /**
   * Utility function to convert short into 2 bytes at marked offset.
   *
   * @param bytes[offset], bytes[offset+1]
   *        The bytes.
   * @param x, the value
   * @param offset, where in bytes array to stick it
   */
  public static final void typecastShortToBytes(short x, byte[] bytes,int offset)
  {
	bytes[offset]   = (byte) ((x & 0x0000ff00) >> 8);
	bytes[offset+1] = (byte) ((x & 0x000000ff));
  }

  /**
   * Utility function to convert 4 bytes into an int.
   *
   * @param bytes[offset], bytes[offset+1], bytes[offset+2], bytes[offset+3]
   *        The bytes.
   * @return
   *        The equivalent int.
   */
  public static int typecastToInt(byte[] bytes,int offset)
  {
	int value = 0;
	for (int i=offset; i < offset+4; ++i ) 
	  {
		value = ( value << 8 ) | ( bytes[i] & 0xFF ); 
	  }
	return value;
	// See http://java.sun.com/people/linden/faq_b2.html#I/O
  }

  /**
   * Utility function to convert int into 4 bytes at marked offset.
   *
   * @param bytes[offset], bytes[offset+1]
   *        The bytes.
   * @param x, the value
   * @param offset, where in bytes array to stick it
   *
   */
  public static void typecastIntToBytes(int x, byte[] bytes,int offset)
  {
	bytes[offset]  = (byte) ((x & 0xff000000) >> 24);
	bytes[offset+1]= (byte) ((x & 0x00ff0000) >> 16);
	bytes[offset+2]= (byte) ((x & 0x0000ff00) >> 8);
	bytes[offset+3]= (byte) ((x & 0x000000ff));
  }


  /**
   * Utility function to convert 4 bytes into an float.
   *
   * @param bytes[offset], bytes[offset+1], bytes[offset+2], bytes[offset+3]
   *        The bytes.
   * @return
   *        The equivalent float.
   */
  
  public static float typecastToFloat(byte[] bytes,int offset)
  {
	int value  = ( ( (bytes[offset] & 0xff) << 24) |
                   ( (bytes[offset+1] & 0xff) << 16) |
                   ( (bytes[offset+2] & 0xff) <<  8) |
                     (bytes[offset+3] & 0xff));

	return Float.intBitsToFloat(value);
  }
  
  /**
   * Utility function to convert float into 4 bytes at marked offset.
   *
   * @param bytes[offset], bytes[offset+1]
   *        The bytes.
   * @param x, the value
   * @param offset, where in bytes array to stick it
   *
   */
  public static void typecastFloatToBytes(float x,byte[] bytes,int offset)
  {
	int xint = Float.floatToIntBits(x);
	bytes[offset]  = (byte) ((xint & 0xff000000) >> 24);
	bytes[offset+1]= (byte) ((xint & 0x00ff0000) >> 16);
	bytes[offset+2]= (byte) ((xint & 0x0000ff00) >> 8);
	bytes[offset+3]= (byte) ((xint & 0x000000ff));
  }
  /**
   * Utility function to convert a byte into an unsigned byte.
   *
   * @param b
   *        The byte.
   * @return
   *        The unsigned byte.
   */
  protected static int toUByte(byte b)
  {
	return b < 0 ? b + 0x100 : b;
  }

  public static void debugPrintMatrixToFile(String filename,DoubleMatrix1D A)
  {
	int i,j,n;
	IOErrorHandler EH;

	try
	  {
		File f=new File(filename);
		FileOutputStream strm =  new FileOutputStream(f);
		EH = new IOErrorHandler(strm.getFD(),FileDescriptor.err);		
		IOErrorHandler EHstdout = new IOErrorHandler();
		EHstdout.println("Printing to : "+filename);

		n = A.size();

		for (i = 0;i<n;i++)
		  {
			EH.printf("%12.6g%n",A.getQuick(i));
		  }

		strm.close();
	  }
	catch (IOException e) {System.out.println("Couldn't open "+filename);};
  }


  public static void debugPrintMatrixToFile(String filename,DoubleMatrix2D A)
  {
	int i,j,n;
	IOErrorHandler EH;

	try
	  {
		File f=new File(filename);
		FileOutputStream strm =  new FileOutputStream(f);
		EH = new IOErrorHandler(strm.getFD(),FileDescriptor.err);
		IOErrorHandler EHstdout = new IOErrorHandler();
		EHstdout.println("Printing to : "+filename);
		n = A.rows();

		for (i = 0;i<n;i++)
		  {
			for (j = 0;j < A.columns();j++)
			  {			
				// EH.printf("%18.12g ",A.getQuick(i,j));
				EH.printf("%16g ",A.getQuick(i,j));
			  }
			EH.printf("%n");
		  }

		strm.close();
	  }
	catch (IOException e) {System.out.println("Couldn't open "+filename);};
  }

  /**
	Print the first n entries in data[] to the file filename
  */
  public static void printfileZO(String filename, double[] data, int n)
  {
	int i;
	if (data.length<n) 
	  {
		System.out.println("data has length " + data.length + " < " + n);
		return;
	  }
	else
	  {
		try
		  {
			File f=new File(filename);
			System.out.println("Printing to : "+filename);
			PrintWriter out = new PrintWriter(new FileWriter(f));
			for (i=0;i<n;i++) out.println(data[i]);
			out.close();
		  }
		catch (IOException e) 
		  {
			System.out.println("Couldn't open "+ filename);
		  }
	  }
  }
  
  /**
	Print the first n entries in data[] to the file filename
  */
  public static void printfileZO(String filename, float[] data, int n)
  {
	
	int i;
	if (data.length<n) 
	  {
		System.out.println("data has length " + data.length + " < " + n);
		return;
	  }
	else
	  {
		try
		  {
			File f=new File(filename);
			System.out.println("Printing to : "+filename);
			PrintWriter out = new PrintWriter(new FileWriter(f));
			for (i=0;i<n;i++) out.println(data[i]);
			out.close();
		  }
		catch (IOException e) 
		  {
			System.out.println("Couldn't open "+ filename);
		  }
	  }
  }

}


