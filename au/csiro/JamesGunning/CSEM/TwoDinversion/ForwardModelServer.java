/**********************************************************************
Copyright (C) 2010, CSIRO,  all rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are
met:

  * Redistributions of source code must retain the above copyright notice,
    this list of conditions and the following disclaimer.
  * Redistributions in binary form must reproduce the above copyright notice,
    this list of conditions and the following disclaimer in the
    documentation and/or other materials provided with the distribution.
  * Neither the name of CSIRO nor the names of its
    contributors may be used to endorse or promote products derived
    from this software without specific prior written permission.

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

*************************************************************************/

package au.csiro.JamesGunning.CSEM.TwoDinversion;

import java.io.*;
import java.net.*;
import java.nio.channels.*;

import au.csiro.JamesGunning.lib.Numerical.DenseFloatMatrix2D;
import au.csiro.JamesGunning.lib.util.*;
import au.csiro.JamesGunning.CSEM.OneDinversion.*;

public class ForwardModelServer 
{
  boolean getDerivative=false;
  int np=-1,nd=-1,nlayer=-1;
  float[] thickf=null;
  float[] rho=null;
  float[] pm;
  float[] dp_elements;
  DenseFloatMatrix2D J_trans_work=null;
  float[] dm;
  float[] d;
  int[] iff;

  // Socket based port info
  int portNum=2000;
  ServerSocket providerSocket;
  Socket connection = null;
  ObjectOutputStream out;
  ObjectInputStream in;
  String message;

  ForwardModelServer() {}
  
  public static void main(String args[])
  {
	ForwardModelServer server = new ForwardModelServer();

	server.run();

  }

  // Very important! This must yield the FQ class name
  public static String serverClassName()
  {
	String s;
	s = ((new Throwable()).getStackTrace())[0].getClassName();
	return s;
  }


  int readNo=0;
  PrintWriter outP=null;

  void openDebug()
  {
	try
	  {
		outP = new PrintWriter(new BufferedWriter(new FileWriter("ServerIn."+portNum+"."+readNo+".txt"))); 
		readNo++;
	  } 
	catch (IOException ioe) 
	  {
		System.err.println("couldn't open ServerIn* for output");

	  }	
  }


  boolean readModel()
  {
	boolean debug=false;
	PrintWriter outP=null;
	boolean doWork,newThick;
	float[] _Jtrans_elements;
	try
	  {
		if (debug) openDebug();

		doWork = in.readBoolean();
		// System.out.println("GOTWORK="+doWork);	
		if (!doWork) return false;

		getDerivative = in.readBoolean();
		np = in.readInt();
		nd = in.readInt(); 


		newThick = in.readBoolean(); 
		if (newThick)
		  { 
			thickf = (float[])in.readObject();
			rho = (float[])in.readObject();
		  }
		// System.out.println("TEST="+newThick); 

		dp_elements = (float[])in.readObject(); 
		pm = (float[])in.readObject();
		d = (float[])in.readObject();

		if ((J_trans_work == null) || (J_trans_work.rows()!=np) || (J_trans_work.columns()!= nd))
		  {
			J_trans_work = new DenseFloatMatrix2D(np,nd);			
		  }
		if (iff==null || np!=iff.length)
		  {
			// set as enduring defaults
			iff = new int[np];
			for (int i=0;i<np;i++) iff[i]=i+1;
			nlayer=np;
		  }
		if (dm==null || dm.length!=nd)
		  {
			dm = new float[nd];
		  } 
	  }
	catch (Exception e)
	  { 
		System.err.println("IO exception in readmodel()");
	  }

	if (debug) outP.close();

	return true;
  }

  void computeModel()
  {
	ScrippsLegacyModelInterface.setSimpleModelPointersNative(np, nlayer, thickf,rho,iff);

	//au.csiro.JamesGunning.lib.util.Util.printfileZO("dp.txt",dp_elements,dp_elements.length);


	if (getDerivative)
	  {
		ScrippsLegacyModelInterface.fordiv(np,nd,pm,dp_elements,dm,J_trans_work,d); // J_trans_work[np][nd] 
		// au.csiro.JamesGunning.lib.util.Util.debugPrintMatrixToFile("WJ_trans.txt",J_trans_work);	
	  }
	else
	  {
		ScrippsLegacyModelInterface.formod(np,nd,pm,dp_elements,dm,d);
	  }

	
	boolean debug=false;
	if (debug) 
	  {
		int i;
		openDebug();
		for(i=0;i<nd;i++) outP.printf("%g ",dm[i]);
		outP.printf("%n");
		outP.close();
	  }
	ScrippsLegacyModelInterface.releaseSimpleModelPointersNative(thickf,rho,iff); 
  }

  void sendAnswers()
  {
	try
	  {
		out.writeBoolean(true);
 
		if (false)
		  {	
			out.writeObject(dm);
			if (getDerivative) out.writeObject(J_trans_work.elements);
		  }
		else
		  {			
			cloneAndWriteFloatArray(dm);
			if (getDerivative) cloneAndWriteFloatArray(J_trans_work.elements);
		  }

		out.flush();
	  }
	catch(IOException e)
	  {
		e.printStackTrace();
	  }
  }

  void run()
  {
	boolean doWork;
	try
	  {
		// 1. creating a server socket
		// providerSocket = new ServerSocket(portNum, 10);
		if (true)
		  {
			// Old-fashioned slowish blocking  sockets
			providerSocket = new ServerSocket(0, 10);  // gets free port automatically
			portNum = providerSocket.getLocalPort();
		  }
		else
		  {
		   ServerSocketChannel ssc = ServerSocketChannel.open(); 
		   ssc.configureBlocking(false); 
		   providerSocket = ssc.socket();
		   providerSocket.bind(new InetSocketAddress(0));
		   portNum = providerSocket.getLocalPort();
		  }

		// 2. Wait for connection. Send port number
		System.out.println("PORT="+portNum);

		// System.out.println("Waiting for connection");
		connection = providerSocket.accept();
		System.out.println("Connection received from " + connection.getInetAddress().getHostName());
		//3. get Input and Output streams
		out = new ObjectOutputStream(connection.getOutputStream());
		out.flush();
		in = new ObjectInputStream(connection.getInputStream());
		// sendMessage("Connection successful");
		//4. The two parts communicate via the input and output streams
		for(;;)
		  {
			if (readModel())
			  {
				computeModel();
				sendAnswers();
			  }
			else
			  {
				break;
			  }
		  }
	  }
	catch(IOException ioException)
	  {
		ioException.printStackTrace();
	  }
	finally
	  {
		//4: Closing connection
		try
		  {
			in.close();
			out.close();
			providerSocket.close();
		  }
		catch(IOException ioException)
		  {
			ioException.printStackTrace();
		  }
	  }
  } 

  void cloneAndWriteFloatArray(float[] u) throws IOException
  {
	float[] _u = (float[])u.clone();
	System.arraycopy(u,0,_u,0,_u.length);
	out.writeObject(_u);
  }
  
 void sendMessage(String msg)
  {
	try{
	  out.writeObject(msg);
	  out.flush();
	  System.out.println("server>" + msg);
	}
	catch(IOException ioException){
	  ioException.printStackTrace();
	}
  }

}
