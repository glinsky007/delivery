package au.csiro.JamesGunning.CSEM.TwoDinversion;

import java.io.*;
import java.util.*;
import java.awt.*;
import java.awt.geom.Point2D;


import static java.lang.Math.*;


/**
   @author James.Gunning@csiro.au
   @version 1.0, 30/4/2010
*/

public class Model
{
  int Zmax=-Integer.MAX_VALUE;
  int Ymin=Integer.MAX_VALUE;
  int Ymax=-Integer.MAX_VALUE;

  int sealevel,zRef,x1Ref,x2Ref;
  double zRefD,x1RefD,x2RefD;
  Shape SF=null;
  ArrayList<Shape>shapes=null;
  String filename=null;

  // SU geom info
  boolean haveSUXYcoords=false;
  double gx1,gy1,gx2,gy2;
  
  void saveModel(File F)
  {
	int i,j,N,Ns,Nv;
	PrintWriter out=null;
	Point q;

	Ns = shapes.size();
	try 
	  {
		out = new PrintWriter(new BufferedWriter(new FileWriter(F)));
	  } 
	catch (IOException ioe) 
	  {
		throw new RuntimeException("couldn't open " + F.getName()+" for output");
	  }
	out.printf("%s%n",filename);
	out.printf("#sealevel zRef x1Ref x2Ref%n");
	out.printf("%d %d %d %d%n", sealevel, zRef,x1Ref,x2Ref);
	out.printf("#zRefD x1RefD x2RefD%n");
   	out.printf("%g %g %g%n", zRefD,x1RefD,x2RefD);
	// seafloor array
	ArrayList<Point>_F = SF.V;      // seafloor list
	Nv=_F.size();
	out.printf("%d%n",Nv);
	for (i=0;i<Nv;i++)
	  {
		q = _F.get(i);
		out.printf("%d %d%n",q.x,q.y);
	  }
   	out.printf("#Nshapes%n");
   	out.printf("%d%n",Ns);
	for (i=0;i<Ns;i++)
	  {
		Shape s = shapes.get(i);
		if(s==null) continue;
		ArrayList<Point>_V = s.V;
		N = _V.size();
		out.printf("#Nvertices xres yres res%n");
		out.printf("%d %d %d %15.8g%n",N,s.x,s.y,s.res);    // N vertices, resistivity
		for(j=0;j<N;j++)
		  {
			q = _V.get(j);
			out.printf("%d %d%n",q.x,q.y);   // y,z of nodes
		  }
	  }

	out.close();
	System.out.printf("Wrote %s%n",F.getName());
  }

  // map graphics to actual
  double X(int x)
  {
	return ((x-x1Ref)*(x2RefD-x1RefD)/(x2Ref-x1Ref))+x1RefD;
  }
  
  double Z(int y)
  {
	return (zRefD*(y-sealevel))/(zRef-sealevel);
  }

  private final String nextNonCommentLine(BufferedReader in,String err)
  {
	String s=null;
	try 
	  {
		for(;;)
		  {
			if ((s = in.readLine())==null)  throw new IOException("Couldn't get next line: "+err);
			if (!s.startsWith("#")) break;
		  }
	  }
	catch (IOException e) {System.err.println("Error: "+e);}

	return s;
  }

 String readMAREModel(File F)
  {
	int i,j,N,Ns,Nv,I,J;
	BufferedReader in=null;
	Point q;
	String s,info=null;
	String[] sa;
	
	try 
	  {
		in = new BufferedReader(new FileReader(F));
	  } 
	catch (IOException ioe) 
	  {
		throw new RuntimeException("couldn't open file "+F.getName());
	  }
	try
	  {
		s = nextNonCommentLine(in,"Couldn't read image file");
		filename = s.trim(); 

		s = nextNonCommentLine(in,"Couldn't get 2nd line: sealevel etc");
		sa = s.split("\\s+");     // split just at white space
		if (sa.length != 4) throw new IOException("2nd line not 4 numbers");
		sealevel = Integer.parseInt(sa[0]);
		zRef = Integer.parseInt(sa[1]);
		x1Ref = Integer.parseInt(sa[2]);
		x2Ref = Integer.parseInt(sa[3]);

		s = nextNonCommentLine(in,"Couldn't get 3rd line: zRef etc");		  
		sa = s.split("\\s+");     // split just at white space
		if (sa.length != 3) throw new IOException("2nd line not 3 numbers");

		zRefD = Double.parseDouble(sa[0]);
		x1RefD= Double.parseDouble(sa[1]);
		x2RefD= Double.parseDouble(sa[2]);
		
		// seafloor array
		s = nextNonCommentLine(in,"Can't read seafloor size"); 
		Nv = Integer.parseInt(s);
		SF = new Shape();
		for (i=0;i<Nv;i++)
		  {
			s = nextNonCommentLine(in,"Can't read seafloor entry"); 
			sa = s.split("\\s+");
			if (sa.length != 2) throw new IOException("Can't read seafloor entry"); 
			I = Integer.parseInt(sa[0]);
			J = Integer.parseInt(sa[1]);
			SF.V.add(new Point(I,J));
		  }

		s = nextNonCommentLine(in,"Can't read number of  shapes"); 
		Ns = Integer.parseInt(s);
		shapes = new ArrayList<Shape>(3);
		for (i=0;i<Ns;i++)
		  {
			Shape S = new Shape();
			ArrayList<Point>_V = S.V;
			N = _V.size();
			s = nextNonCommentLine(in,"Can't read shape Nv, value");			  
			sa = s.split("\\s+");
			if (sa.length != 4) throw new IOException("Can't read shape Nv, value");
			Nv = Integer.parseInt(sa[0]);
			// resistivity label & position
			S.x = Integer.parseInt(sa[1]);
			S.y = Integer.parseInt(sa[2]);
			S.res = Double.parseDouble(sa[3]);
			//EH.println("Shape: r="+S.res);
			for(j=0;j<Nv;j++)
			  {
				s = nextNonCommentLine(in,"Can't read shape x y point"); 				
				sa = s.split("\\s+");
				if (sa.length != 2) throw new IOException("Can't read shape x y point"); 				
				I = Integer.parseInt(sa[0]);
				J = Integer.parseInt(sa[1]);
				Zmax = max(Zmax,J); // track global deepest value (int)
				Ymin = min(Ymin,I); // track global leftmost value (int)
				Ymax = max(Ymax,I); // track global rightmost value (int)
				_V.add(new Point(I,J));
			  }
			_V.trimToSize();
			shapes.add(S);
		  }
		in.close();
	  }
	catch (java.io.IOException e)
	  {
		System.out.printf("Couldn't parse %s%n",F.getName());
		info = "Couldn't parse "+F.getName();
		return info;
	  }
	catch (NumberFormatException nfe) 
	  {
		info = "Number parsing problem: "+nfe;
		return info;
	  }
	System.out.printf("Read %s%n",filename);

	return info;
  }

  public void sortShapes()
  {
	Collections.sort(shapes);
  }

  public static class Shape implements Comparable<Shape>
  {
	ArrayList<Point> V = new ArrayList<Point>(0);
	double res=-1;
	int x,y; // pick points


	private int getDepth()
	{
	  int i,z=0;
	  if (V.size()>0)
		{
		  if (V.get(0).x == 0) // a horizon
			{
			  for (i=0;i<V.size();i++) 
				{
				  Point P = V.get(i);
				  if (P.x==0) {z=P.y;}
				}
			}
		  else
			{
			  z = V.get(0).y;
			}
		}
	  return z;
	}


	// make sortable by horizons-first, then increasing depth
	public int compareTo(Shape s2) 
	{ 
	  Shape s1=this;
	  ArrayList<Point> V1 = s1.V;
	  ArrayList<Point> V2 = s2.V;

	  if (V1.size()>0 && V2.size()>0)
		{
		  int x1=V1.get(0).x;
		  int x2=V2.get(0).x;

		  
		  if (x1==0 && x2==0)
			{
			  // both horizons
			  return (getDepth() < s2.getDepth())? -1 : 1;
			}
		  else if (x1==0) return -1;
		  else if (x2==0) return 1;
		  else
			{
			  // both shapes. Go depth first
			  return (getDepth() < s2.getDepth())? -1 : 1;
			}
		}
	  else return 1; //don't care
	}
  }
  
  public static class ShapeD
  {
	ArrayList<Point2D.Double> V = new ArrayList<Point2D.Double>(0);
  }
}