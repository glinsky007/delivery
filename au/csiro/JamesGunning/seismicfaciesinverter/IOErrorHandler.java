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
import java.io.*;
public final class IOErrorHandler
{
  private PrintWriter out_w,err_w;


  /**
	 ErrorHandler object with customised output and error streams
	 Autoflush on by default
  */	
  public IOErrorHandler(FileDescriptor fd_out,FileDescriptor fd_err)
  {
	out_w = new PrintWriter(new FileOutputStream(fd_out),true); 
	err_w = new PrintWriter(new FileOutputStream(fd_err),true); 
  }
  
  /**
	 IOErrorHandler object with default output and error streams
	 Autoflush switched on.
  */
	
  public IOErrorHandler()
  {
	out_w = new PrintWriter(new FileOutputStream(FileDescriptor.out),true);
	err_w = new PrintWriter(new FileOutputStream(FileDescriptor.err),true);
  }


  /**
	 General benign varargs message, for general usage
  */
  public void printf(String mesg, Object... args)
  {
	out_w.printf(mesg,args);
  }
  /**
	 General benign message with linefeed, for general usage
  */
  public void println(String mesg)
  {
	out_w.printf(mesg+"%n");
  }

  public void warn(String mesg, Object... args)
  {
	err_w.printf(mesg,args);
  }
  public void die_err(String mesg, Object... args)
  {
	err_w.printf(mesg,args);
	System.exit(0);
  }
}