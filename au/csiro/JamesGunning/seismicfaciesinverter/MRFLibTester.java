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
// Simple java test of whether we can load the native MRF JNI library

package au.csiro.JamesGunning.seismicfaciesinverter;
import java.io.*;

public final class MRFLibTester
{
  /** 
	  Environment and library-loading tester
  */
  public static void main(String argv[])
  {
	String OS,model,arch;
	OS = System.getProperty("os.name", "?").toLowerCase();   // Usually e.g. "linux" "mac os x", "windows"
	model = System.getProperty("sun.arch.data.model", "?");  // usually 32 or 64
	arch = System.getProperty("os.arch", "?").toLowerCase(); // e.g. "i386" or "ppc*"

	System.out.println("OS: "+OS); 
	System.out.println("OSarchitecture: "+arch); 
	System.out.println("JVM model: "+model); 
	System.out.println("Found native MRF library = "+MRFOptimiser.haveNativeLibrary());
  }
}