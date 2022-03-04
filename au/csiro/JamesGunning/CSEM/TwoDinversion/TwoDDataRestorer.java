/**********************************************************************
DELIVERY - a program for stochastic seismic inversion
This program module Copyright (C) 2006  BHP Billiton

This program is free software; you can redistribute it and/or modify
it under the terms of the GNU General Public License Version 2 as
published by the Free Software Foundation.

This program is distributed in the hope that it will be useful, but
WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program; if not, write to the Free Software
Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA
02110-1301, USA or visit the link http://www.gnu.org/licenses/gpl.txt.

PLEASE NOTE: One or more BHP Billiton patents or patent applications may
cover this software or its use. BHP Billiton hereby grants a limited,
personal, irrevocable, perpetual, royalty-free license under such
patents but only for things you are allowed to do under the terms of
the General Public License.  All other rights are expressly reserved.

To contact BHP Billiton about this software you can e-mail
James.Gunning@csiro.au or visit http://www.petroleum.csiro.au to learn
more.

*************************************************************************/
//------------------------- EOCOPYRIGHT --------------------------------- 
package au.csiro.JamesGunning.CSEM.TwoDinversion;

import java.io.*;
import java.util.*;
import static java.lang.Math.*;

import java.awt.*;
import java.awt.geom.*;
import java.awt.event.*;

import cern.colt.map.*;
import cern.colt.list.*;
import au.csiro.JamesGunning.lib.OptionsParser;
import au.csiro.JamesGunning.lib.*; 
import au.csiro.JamesGunning.lib.Numerical.Spline;


/**
   Class to restore transmitter-receiver data from CMP data files

   Supplied commandline file CMP.txt looks like, e.g.

CMP01       636350.29      4104460.55         3129.34
CMP02       635389.21      4106856.89         3233.40
CMP03       634573.47      4108808.22         3511.20
CMP04       633753.50      4110806.57         4575.51
CMP05       633114.29      4112423.09         4699.05
CMP06       632337.02      4114440.49         3559.32
CMP07       631657.72      4116250.92         3555.41
CMP08       630925.01      4118089.26         3832.56

   @author James.Gunning@csiro.au
   @version 1.0, 10/4/2011
*/

public class TwoDDataRestorer
{
  String geom_file;
  String datFilename = ".dat";
  boolean noRMS=false;
  ErrorHandler EH;
  ArrayList<Geom>geoms;
  float zMax,zMin,vMax,vMin;
  float line_max;

  int NREC = 8;  // 8 fields + create 4 new ones
  int NV = NREC+4;
  ArrayList<float[]>vL;

  public TwoDDataRestorer()
  {
	// handle errors: can change how these are handled if desired
	EH = new ErrorHandler(); 
  }
  
  /** 
	  Take collection of CMP directories & their associated 1D files
	  to "restore" original transmitter+receiver locations, plus measurements
  */
  public static void main(String argv[]) 
  {
	int i,j;
	String arg;
	double x;
	String[] st;


	TwoDDataRestorer TDDR = new TwoDDataRestorer();

	// Parse basic requirements and extra options
	OptionsParser options = new OptionsParser("TwoDDataRestorer",TDDR.EH);
	options.addSpielText("Restores trans-receiver data using 4-column master file CMP.txt to collect inversion info. "+
						 "CMP.txt is a simple ascii file comprising lines of"+
						 "%nDIR_1 X1 Y1 Z1 %nDIR_2 X2 Y2 Z2 %n..."+
						 "%nwhere Xi Yi are the (x,y) locations of the CMP data in DIR_i. "+
						 "Data files are expected to be DIR_i/DIR_i.dat."+
						 "Data .dat files are expected to be legacy-Scripps format");


   	options.addMandatoryArg(1,"CMP.txt","CMP geom file");	

	// parse options. Can be many files
	if (!options.parseOptions(argv,true)) options.Usage();

	TDDR.geom_file = (options.getAllMandatoryArgs())[0];

	TDDR.run();
  }

  void run()
  {
	readGeom();
	readData();
	outputRestoredData();
  }

  void outputRestoredData()
  {
	int i,j,sgn,Ncmp;
	int[] sortOrder={8,9,10,11,4,0};  // corresponds to Tx,Ty,Rx,Ry,freq,type
	float sT,sR,X0,Y0;
	double s,zT,zR;


	// sort data by sortOrder: {8,9,10,11,4,0} corresponds to Tx,Ty,Rx,Ry,freq,type
	Collections.sort(vL,new ArrayComparator(sortOrder));

	// reference point. Smallest "Tx" point, after sort.
	float[] v0 = vL.get(0);
	X0=v0[8];
	Y0=v0[9];

	// Assenble spline for sea surface. Compute also mean rho_sea
	Ncmp = geoms.size();
	double[] Xs = new double[Ncmp];
	double[] Ys = new double[Ncmp];
	float rho_sea=0.0f;
	for (i = 0; i< Ncmp; i++)
	  {
		Geom g = geoms.get(i);
		s = hypot(g.x-X0,g.y-Y0); // will be +ve projection
		//EH.printf ("%g %g\n",s,g.z);
		// spline point now {s,g.z}
		Xs[i]=s;
		Ys[i]=g.z;
		rho_sea += g.rho_sea;
	  }
	rho_sea/=Ncmp;

	Spline S = new Spline(Xs,Ys,Ncmp,0,0,EH); // natural spline (zero curvature)
  
	// Write "General CSEM" data file to stdout

	EH.printf("#Type Datum Error range/period frq az rot theight Tx Ty Rx Ry Ts Rs Zt Zr  (Smin_cmp=%-8g Smax_cmp=%-8g)%n",Xs[0],Xs[Ncmp-1]);
	EH.printf("#rho_sea %-8g%n",rho_sea);
	for(i=0; i<vL.size();i++)
	  {
		float[] v = vL.get(i);
		EH.printf("%-3d ",(int)v[0]);
		for(j=1;j<NV;j++) EH.printf("%-10.8g ",v[j]);
		sgn = (v[10]>=X0) ? 1:-1;
		sT = (float)hypot(v[8]-X0,v[9]-Y0);     // guaranteed v[8]>=X0
		sR = (float)hypot(v[10]-X0,v[11]-Y0);
		EH.printf("%-10.8g %-10.8g ",sT,sgn*sR);

		// Approximate splined bathymetry: flat outside range
		// trans
		if (sT < Xs[0]) zT = Ys[0];
		else if (sT > Xs[Ncmp-1]) zT = Ys[Ncmp-1];
		else zT = S.splint(sT,true);
		
		// rec
		if (sR < Xs[0]) zR = Ys[0];
		else if (sR > Xs[Ncmp-1]) zR = Ys[Ncmp-1];
		else zR = S.splint(sR,true);


		EH.printf("%-10.8g %-10.8g",zT,zR);
		EH.printf("%n");
	  }
  }

  void readGeom()
  {	
	int j,lineNo;
	String s,word,filename = geom_file;
	StringTokenizer st;
	float a=0;
	BufferedReader in = null;

	try
	  {
		in = new BufferedReader(new FileReader(filename));
	  }
	catch (Exception e) 
	  {
		EH.die_err("Can't open file "+filename);
	  }
	geoms = new ArrayList();
	lineNo=0;
	try
	  {
		while ((s=in.readLine()) != null)
		  {
			s = s.trim();
			if (s.startsWith("#")) continue;
			Geom g = new Geom();
			j=0;
			st = new StringTokenizer(s);
			while (st.hasMoreTokens()) 
			  {
				lineNo++;
				word = st.nextToken();
				if (j>0) 
				  {
					if (j>=4) throw new RuntimeException("Too many numbers, line "+lineNo+" of "+filename);
					try
					  {
						a = Float.parseFloat(word);						
					  }
					catch (NumberFormatException e)
					  {
						EH.die_err("Line "+lineNo+" of file " + filename+" has non-numbers");
					  }
				  }
				switch (j)
				  {
				  case 0:
					g.name = word; break;
				  case 1:
					g.x = a; break;
				  case 2:
					g.y = a; break;
				  case 3:
					g.z = a; break;
				  }
				j++;				
			  }
			geoms.add(g);
		  }
		in.close();
	  }
	catch (Exception e) 
	  {
		EH.die_err("Can't close "+filename);
	  }
	// sort into line order by x,y
	Collections.sort(geoms);
  }

  // Read Legacy-Scripps data files from directories, assemble
  void readData()
  {
	int i,j,col,lineNo,nGood,Ncmp;
	String s,word,filename;
	String[] st;
	Geom g,gN;
	BufferedReader in=null;
	col=1;
	float X0,Y0,a=0f,az,dx,dy,xT,yT,xR,yR,r;
	float[] v;

	boolean ADD_OFFSET = true;


	float offset_sign = ADD_OFFSET ? 1.0f: -1.0f; 
	float az_sign;
	vL = new ArrayList<float[]>();
	// loop over files
	Ncmp = geoms.size();
	for (i = 0; i< Ncmp; i++)
	  {
		g = geoms.get(i);
		// form unit vector {dx,dy} along line
		if (i<(Ncmp-1))
		  {
			// forward difference for distance step {dx,dy} between CMPs
			gN = geoms.get(i+1);
			dx = gN.x-g.x;
			dy = gN.y-g.y;
		  }
		else if (i>0)
		  {
			// backward difference for distance step {dx,dy} between CMPs
			gN = geoms.get(i-1);
			dx = -gN.x+g.x;
			dy = -gN.y+g.y;
		  }
		else {dx=1.0f; dy=0.0f;}  // only one CMP site. Silly
		r = (float)hypot(dx,dy);
		if (r>0) {dx/=r; dy/=r;}  // construct unit vector along line joining adjacent CMPs
		else {dx=1;dy=0;}

		// read data files to reconstruct T-R geometry
		filename = g.name+datFilename;
		EH.warn("Reading "+filename);
		try
		  {
			in = new BufferedReader(new FileReader(filename));

			lineNo=0;
			while ((s=in.readLine()) != null)
			  {
				if (lineNo>3)
				  {
					v = new float[NV];
					st = s.trim().split("\\s+");
					if (st.length!=NREC) throw new RuntimeException("Not "+NREC+" numbers, line "+lineNo+" of "+filename);
					try
					  {					
						for(j=0;j<NREC;j++) v[j] = Float.parseFloat(st[j]);
					  }
					catch (NumberFormatException e)
					  {
						EH.die_err("Line "+lineNo+" of file " + filename+" has non-numbers");
					  }

					// reconstruct original positions: +/- half-offset to receiver/trans.
					r = v[3]/2.0f;    // half -offset
					az = v[5];        // azimuth
					az = (float)toRadians(az);
					az_sign = (cos(az)>0)? 1.0f : -1.0f;
					xT = g.x - offset_sign * az_sign *dx*r;
					yT = g.y - offset_sign * az_sign *dy*r;
					xR = g.x + offset_sign * az_sign *dx*r;
					yR = g.y + offset_sign * az_sign *dy*r;
					//EH.printf("%g %g %g%n",xT,yT,v[7]);
					//EH.printf("#m=0,S=5%n%g %g%n",xT,yT);
					//EH.printf("#m=0,S=17%n%g %g%n",xR,yR);
					v[8]=xT;
					v[9]=yT;
					v[10]=xR;
					v[11]=yR;
					vL.add(v);					  
				  }
				lineNo++;
			  }
			in.close();
		  }
		catch (FileNotFoundException  e) 
		  {
			EH.warn("Can't open file "+filename);
		  }
		catch (Exception e) 
		  {
			EH.die_err("Exception: "+e);
		  }		

		// read model file to extract sea-resistivity
		filename = g.name+".mod";
		EH.warn("Reading "+filename);
		try
		  {
			in = new BufferedReader(new FileReader(filename));

			lineNo=0;
			while ((s=in.readLine()) != null)
			  {
				if (lineNo==4)
				  {
					st = s.trim().split("\\s+");
					if (st.length>2)
					  {
						try
						  {
							g.rho_sea = Float.parseFloat(st[1]);
							break;
						  }
						catch (NumberFormatException e)
						  {
							EH.die_err("Line "+lineNo+" of file " + filename+" has non-numbers");
						  }
					  }
					else 	EH.die_err("Line "+lineNo+" of file " + filename+" doesn't have thickness rho_sea etc");
				  }
				lineNo++;
			  }
			in.close();
		  }
		catch (FileNotFoundException  e) 
		  {
			EH.warn("Can't open file "+filename);
		  }
		catch (Exception e) 
		  {
			EH.die_err("Exception: "+e);
		  }		
	  }
	vL.trimToSize();
  }

  public static class Geom implements Comparable<Geom>
  {
	String name;
	float x,y,z;
	float rho_sea;

	/** sort by x, then y */
	public int compareTo(Geom o) 
	{ 
	  int i,l;
	
	  Geom g1 = this;
	  Geom g2 = o;
	
	  if (g1.x != g2.x)
		{
		  return (g1.x < g2.x) ? -1 : 1;
		}
	  else
		{
		  return (g1.y <= g2.y) ? -1 : 1;
		}
	}
  }

  /*
	convenience class to sort float arrays A[][] 
	by a sort order given at instantiation
  */
  public class ArrayComparator implements Comparator<float[]> 
  {
	int[] I;

	public ArrayComparator(int[] sortIndices)
	  {
		I = sortIndices;
	  }

	/**
	   Comparator to sort by set of indices set up in sortIndices[]
	*/
	public int compare(float[] v1, float[] v2) 
	{ 
	  int i,indx;
	  for (i=0;i<I.length;i++)
		{
		  indx=I[i];
		  if (v1[indx] != v2[indx])
			{
			  return (v1[indx] < v2[indx]) ? -1 : 1;
			}
		}
	  return 1; // don't care
	}
  }
  
}