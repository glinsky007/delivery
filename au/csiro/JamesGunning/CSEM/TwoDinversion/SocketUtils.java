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


public  class SocketUtils
  {
	String machinename=null;
	Process process;
	int portNumber;
	Socket  requestSocket;
	ObjectOutputStream  out;
	ObjectInputStream  in;
	InetSocketAddress address;
	SocketChannel sc;
 
	void openConnection()
	{
	  //1. creating a socket to connect to the server
	  try
		{
		  System.err.println("Connected to localhost in port "+portNumber);
			
		  if (false)
			{
			  // NIO 
			  address = new InetSocketAddress(portNumber);
			  sc = SocketChannel.open(); 
			  sc.configureBlocking( false ); 
			  sc.connect(address);
			  while (!sc.finishConnect()) {} // Do something else } 
			  requestSocket = sc.socket(); 
			}
		  else
			{
			  // Slowish blocking  sockets
			  // WORKS
			  if (true)
				{
				  // TODO. Make work for non-localhost sites
				  if (machinename==null) requestSocket = new Socket((String)null,portNumber);
				  else 
					{
					  InetAddress machine = InetAddress.getByName(machinename);
					  System.err.println ("Host IP : " + machinename+": "+machine.getHostAddress());
					  requestSocket = new Socket(machine,portNumber);
					}
				}
			  else
				{
				  requestSocket = new Socket();
				  requestSocket.setPerformancePreferences(0,2,1);
				  address = new InetSocketAddress(portNumber);
				  requestSocket.connect(address);
				}
			}
			
		  //2. get Input and Output streams
		  out = new ObjectOutputStream(requestSocket.getOutputStream());
		  out.flush();
		  in = new ObjectInputStream(requestSocket.getInputStream());
		}
	  catch(UnknownHostException unknownHost)
		{
		  System.err.println("You are trying to connect to an unknown host!");
		}
	  catch(IOException ioException)
		{
		  ioException.printStackTrace();
		}
	}
  
	void closeConnection()
	{
	  //4: Closing connection
	  try
		{
		  in.close();
		  out.close();
		  requestSocket.close();
		}	  
	  catch (java.net.SocketException e)
		{
		  //OK: already closed by provider...
		}
	  catch(IOException ioException)
		{
		  ioException.printStackTrace();
		}
	}

	// protocol here must match readData in ForwardModelServer
	void getResults(boolean getDerivative, float[] dm, float[] J_trans_work_elements)
	{
	  try
		{
		  if (!in.readBoolean()) System.err.println("Not finished! Server hasn't sent data!"); 
		  System.arraycopy((float[]) in.readObject(),0, dm,0 ,dm.length);   // read & copy into dm[]
		  if (getDerivative)
			{
			  float[] _Je = (float[]) in.readObject();    // read J_trans
			  System.arraycopy(_Je,0, J_trans_work_elements,0, _Je.length);
			}
		}
	  catch (Exception e)
		{
		  System.err.println("IO exception reading forward models"); e.printStackTrace();
		} 
	}

	// protocol here must match readData in ForwardModelServer
	void sendWork(boolean getDerivative,int np,int nd,boolean new_thick,float[] thickf, float[] rho, float[] dp_elements, float[] pm, float[] d)
	{
	  try
		{
		  // Do work.
		  out.writeBoolean(true);  

		  // get deriv, np,nd
		  out.writeBoolean(getDerivative); 
		  out.writeInt(np);
		  out.writeInt(nd); 
	  

		  out.writeBoolean(new_thick); 
		  if (new_thick)
			{
			  out.writeObject(thickf); 
			  out.writeObject(rho);
			}

		  cloneAndWriteFloatArray(dp_elements);
		  cloneAndWriteFloatArray(pm);
		  cloneAndWriteFloatArray(d);

		  out.flush();

		}
 	  catch(IOException e)
		{
		  e.printStackTrace();
		}
	}

	void cloneAndWriteFloatArray(float[] u) throws IOException
	{
	  float[] _u = (float[])u.clone();
	  System.arraycopy(u,0,_u,0,_u.length);
	  out.writeObject(_u);
	}
}
