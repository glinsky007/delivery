package au.csiro.JamesGunning.CSEM.TwoDinversion;

import java.io.*;
import java.util.*;
import static java.lang.Math.*;

import au.csiro.JamesGunning.lib.OptionsParser;
import au.csiro.JamesGunning.lib.*; 
import au.csiro.JamesGunning.sulib.*; 

import edu.wlu.cs.levy.CG.KDTree;

/**
   Utility code to extract SU files from 3D cubes by header word
*/
public class TransectGetter
{
  ErrorHandler EH = new ErrorHandler();
  boolean fromLE= false,showG=false;
  String filename,filenameL,filenameO;
  String Xword="gx",Yword="gy";
  int Xcol=0,Ycol=1;
  double spacing=30,Rthresh=70;


  public static void main(String argv[]) 
  {
	String s;
	String[] sa;
	TransectGetter TG = new TransectGetter();
	OptionsParser options = new OptionsParser("DataPlotter",TG.EH);
	options.addMandatoryArg(1,"filename.su","Big endian su file");
	options.addMandatoryArg(2,"line.txt","2-column ascii file with x y line points");
	options.addMandatoryArg(3,"out.su","destination .su file");


	options.addOption("-hw",null,1,"String","gx,gy","use named header words");
	options.addOption("-c",null,1,"String","col1,col2","column numbers for x,y in line.txt file");
	options.addOption("-S",null,1,"float","spacing","transect trace spacing (usually m)");
	options.addOption("-R",null,1,"float","radius","nearest-neighb our threshold radius (default 70m)");
	options.addOption("--LE",null,0,null,null,"Flip seismic from little endian when reading");
	options.addOption("-g",null,0,null,null,"Dump points as ascii to stdout for | graph");

	// parse options
	options.parseOptions(argv,true);

	TG.filename = options.getMandatoryArg(1);
	TG.filenameL = options.getMandatoryArg(2);
	TG.filenameO= options.getMandatoryArg(3);
	if (options.isOptionSet("-hw")) 
	  {
		s = options.getOptionString("--hw",0);
		sa = s.split(",");
		if(sa.length!=2) TG.EH.die_err("--hw needs wordX,wordY");
		TG.Xword=sa[0]; 
		TG.Yword=sa[1];
	  }
	if (options.isOptionSet("-c")) 
	  {
		s = options.getOptionString("-c",0);
		sa = s.split(",");
		if(sa.length!=2) TG.EH.die_err("-c needs col1,col2");
		TG.Xcol=Integer.parseInt(sa[0])-1; 
		TG.Ycol=Integer.parseInt(sa[1])-1;
	  }
	if (options.isOptionSet("-S")) 
	  {
		TG.spacing = abs(options.getOptionFloat("-S",0));
	  }
	if (options.isOptionSet("-R")) 
	  {
		TG.Rthresh = abs(options.getOptionFloat("-R",0));
	  }
	if (options.isOptionSet("--LE")) TG.fromLE = true;
	if (options.isOptionSet("-g")) TG.showG = true;
	TG.run();
  }
  
  void run()
  {
	int i,j,N,X,Y,ns=0,dt=2000;
	double scalco=1;
	SuReader sureader = new SuReader();
	SuSegyFormat tr = new SuSegyFormat();
	FileInputStream f=null;
	BufferedReader in=null;
	try
	  {
		f = (FileInputStream) new FileInputStream(filename);
	  }
	catch (IOException e) 
	  {
		throw new RuntimeException("couldn't open su file "+filename);
	  }
	KDTree<Integer> kd = new KDTree<Integer>(2);
	ArrayList<double[]> trxys = new ArrayList<double[]>();
	i=0;
	try
	  {
		while (sureader.fgettr(f,tr,fromLE) != 0)
		  {
			X=tr.get_int(Xword);
			Y=tr.get_int(Yword);
			if (i==0) 
			  {
				ns=tr.get_int("ns");
				dt = tr.get_short("dt");
				scalco = (double)tr.get_short("scalco");
				if (scalco<0) scalco = 1.0/abs(scalco);
				if (scalco==0.0) scalco = 1.0;
			  }
			double[] keys = new double[]{X*scalco,Y*scalco};
			kd.insert(keys,i);
			trxys.add(keys); 
			i++;
		  }
		f.close();
	  }
	catch (Exception e) 
	  {
		System.err.println(e);
	  }
 
	// read line of xys
	String s;
	String[] sa;
	try
	  {
		in = new BufferedReader(new FileReader(filenameL));
	  }
	catch (Exception e) 
	  {
		EH.die_err("Can't open file "+filenameL); 
	  }
	double[] xy,xyt;
	ArrayList<double[]> xys = new ArrayList<double[]>();
	try
	  {
		while ((s = in.readLine()) != null)
		  {
			s = s.trim();
			if(s.startsWith("#")) continue;
			sa = s.split("\\s+");     // split just at white space
			xy = new double[2];
			xy[0] = Double.parseDouble(sa[Xcol]);
			xy[1] = Double.parseDouble(sa[Ycol]);
			xys.add(xy);
		  }
	  }
	catch (Exception e) 
	  {
		EH.die_err("Can't read file  "+filenameL); 
	  }
	xys.trimToSize();

	// form line
	double x0=0,y0=0,x1=0,y1=0,dx,dy,R;
	double[] xytr;
	try
	  {
		xy = xys.get(0);
		x0=xy[0]; y0=xy[1];
		xy = xys.get(xys.size()-1);
		x1=xy[0]; y1=xy[1];
		// now get traces from equispaced points along line (x0,y0)-(x1,y1)
		R = hypot(x1-x0,y1-y0);

		N=(int)(R/spacing);
		dx = (x1-x0)/N;
		dy = (y1-y0)/N;

		
		
		int k,LUmax=4;
		// buffer array here as trace may be nearest to several pts on line
		int[][] lu = new int[trxys.size()][LUmax];
		for(i=0;i<lu.length;i++) Arrays.fill(lu[i],-1);
		double[] pt={x0,y0};
		if (showG)
		  {
			// show cube trace array
			EH.printf("#m=-1,S=1\n");
			for(i=0;i<trxys.size();i++)
			  {
				xytr = trxys.get(i); 
				EH.printf("%g %g\n",xytr[0],xytr[1]);
			  }
			// line equispaced pts
			EH.printf("#m=-2,S=1\n");
			for(i=0;i<N; pt[0]+=dx, pt[1]+=dy, i++)
			  {
				EH.printf("%g %g%n",pt[0],pt[1]);
			  }
			EH.printf("#m=-3,S=3\n");
		  }

		pt[0]=x0; pt[1]=y0;
		for(i=0;i<N; pt[0]+=dx, pt[1]+=dy, i++)
		  {			
			k=kd.nearest(pt);
			xytr = trxys.get(k);
			R = hypot(pt[0]-xytr[0],pt[1]-xytr[1]);
			if (R<Rthresh) 
			  {
				for (j=0;j<LUmax;j++)
				  {
					if (lu[k][j]==-1) 
					  {
						lu[k][j]=i;
						// snapped points
						if (showG) EH.printf("%g %g%n",xytr[0],xytr[1]);
						break;
					  }
				  }
			  }
		  }
		
		// rescan seismic, saving traces
		try
		  {
			f = (FileInputStream) new FileInputStream(filename);
		  }
		catch (IOException e) 
		  {
			throw new RuntimeException("couldn't open su file "+filename);
		  }

   		i=0;
		byte[][] hdrs = new byte[N][SuSeismicConstants.HDRBYTES];
		float[][] data = new float[N][];
		if (showG) EH.printf("#m=-3,S=2%nn");

		while (sureader.fgettr(f,tr,fromLE) != 0)
		  {
			for (j=0;j<LUmax;j++)
			  {
				if((k = lu[i][j])!=-1)
				  {
					tr.copyHeader(hdrs[k]);
					data[k] = tr.get_data_array();					
				  }			
			  }			
			i++;
		  }
		f.close();

		// write select traces (nearest to pts on line) out
		FileOutputStream out=null;
		out = new FileOutputStream(filenameO,false);
		SuWriter suwriter = new SuWriter();
		pt[0]=x0; pt[1]=y0;			
		EH.warn("scalco="+scalco);
		for(i=0;i<N;i++,pt[0]+=dx, pt[1]+=dy)
		  {
			tr.setHeader(hdrs[i]);
			if(data[i]!=null) tr.set_data_array(data[i]);
			else tr.zero_data_array();
			tr.set("ns",(short)ns);
			tr.set("dt",(short)dt);
			tr.set(Xword,(int)rint(pt[0]/scalco));
			tr.set(Yword,(int)rint(pt[1]/scalco));
			tr.set("scalco",(short)((scalco>=1)? scalco : -1.0/scalco));
			suwriter.fputtr(out,tr);
		  }
		suwriter.flush(out); // must do this!
		out.close();
	  }
	catch (Exception e) 
	  {
		System.err.println(e);
	  }
  }
}