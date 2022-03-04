package au.csiro.JamesGunning.CSEM.TwoDinversion;

import javax.imageio.*;
import java.awt.image.BufferedImage;
import java.awt.image.WritableRaster;
import java.awt.image.ColorModel;

import javax.swing.JMenuBar;
import javax.swing.JMenu;

import java.io.*;
import java.util.*;
import java.awt.*;
import java.awt.geom.*;
import java.awt.event.*;
import javax.swing.*;

import static java.lang.Math.*;

// Classes to get eps output...
import org.freehep.graphics2d.VectorGraphics;
import org.freehep.graphicsio.ps.PSGraphics2D;  
 
import edu.wlu.cs.levy.CG.KDTree;

import au.csiro.JamesGunning.lib.OptionsParser;
import au.csiro.JamesGunning.lib.*; 
import au.csiro.JamesGunning.sulib.*; 
import au.csiro.JamesGunning.lib.graphutil.*;
import au.csiro.JamesGunning.lib.Numerical.*;
import au.csiro.JamesGunning.CSEM.plotting.*;
/**
   @author James.Gunning@csiro.au
   @version 1.0, 9/11/2011
*/

public class MARE2DModelMaker  extends ZoomableCanvas implements MouseListener,MouseMotionListener,ActionListener
{
  ErrorHandler EH=new ErrorHandler();
  Model M;
  String filename=null;
  BufferedImage img=null;

  // default image size, reading from .su
  int Wdefault=1000;
  int Hdefault=800;
  int Amarg=20;   // air in pixels

  int W,H;        // width height
  JFrame f;
  // Menus
  JMenu menu;
  JMenuItem x1menuItem,x2menuItem,FmenuItem;
  // help/instructions
  JTextArea msg=null;
  File cwd =null; // current working dir for dialogs

  // for system calls
  Runtime rtime = Runtime.getRuntime();

  Model.Shape _s=null;  // current shape
  ArrayList<Model.Shape> shapes=new ArrayList<Model.Shape>(2);
  Model.Shape SF = new Model.Shape(); // seafloor
  boolean seaFloorSet=false;
  LinearInterpolation SL; // Lin interp of seafloor

  int sealevel=0;
  int zRef=1;
  double zRefD=1.0;
  int x1Ref=0,x2Ref=1;
  double x1RefD=0,x2RefD=1;

  // SU geom info
  boolean haveSUXYcoords=false;
  float gx1,gy1,gx2,gy2;

  // receivers/transmitters
  int NT,NR;
  double dXR = 1000.0;
  double dZT = 30.0;              // trans height over seafloor
  double[] freqs = {1.0}; //{.25,.75,1.2}; // frequencies
  double[] xR=null;
  double[] zR=null;

  int mode=0;
  boolean solidColor=false;

  Stroke dStroke = new BasicStroke(1.0f,BasicStroke.CAP_SQUARE, BasicStroke.JOIN_MITER, 10.0f,new float[]{5}, 0);

  String MODEL_ROOT = "Model_MARE2D";
  String rec_filename = "receiver_locations.sites";
  String wav_filename = "wavenumber";
  String inv_filename=null;

  public static void main(String argv[]) 
  {
	MARE2DModelMaker MM = new MARE2DModelMaker();
	try
	  {
		MM.cwd = new File(new File(".").getCanonicalPath()); 
	  }
	catch (IOException e){}
	
	if (argv.length > 0) MM.filename=argv[0];
	MM.run();
  }
  
  void run()
  {
	f = new JFrame("MARE2DModelMaker");
	//Create the menu bar.
	JMenuItem menuItem;
	JMenuBar menuBar = new JMenuBar();

	// Build the first menu.
	// menus are lightweight and canvas is heavyweight, so we need to toggle this...
	// (Not a good mix in general, but OK for this)
	JPopupMenu.setDefaultLightWeightPopupEnabled(false);
	menu = new JMenu("File");

	menuItem = new JMenuItem("Open model",KeyEvent.VK_O);
	menuItem.setAccelerator(KeyStroke.getKeyStroke('o'));
	menuItem.addActionListener(this);
	menu.add(menuItem);

	menuItem = new JMenuItem("Save model",KeyEvent.VK_S);
	menuItem.setAccelerator(KeyStroke.getKeyStroke('s'));
	menuItem.addActionListener(this);
	menu.add(menuItem);
	menuItem = new JMenuItem("Write MARE2D files",KeyEvent.VK_W);
	menuItem.setAccelerator(KeyStroke.getKeyStroke('w'));
	menuItem.addActionListener(this);
	menu.add(menuItem);

	menuItem = new JMenuItem("Write inversion grid triangle files, show triangulation",KeyEvent.VK_I);
	menuItem.setAccelerator(KeyStroke.getKeyStroke('i'));
	menuItem.addActionListener(this);
	menu.add(menuItem);


	menuItem = new JMenuItem("Quit",KeyEvent.VK_Q);
	menuItem.setAccelerator(KeyStroke.getKeyStroke('q'));
	menuItem.addActionListener(this);
	menu.add(menuItem);

	menuBar.add(menu);

	// Add action Menu 
	menu = new JMenu("Actions");

	menuItem = new JMenuItem("New shape",KeyEvent.VK_S);
	menuItem.setAccelerator(KeyStroke.getKeyStroke('n'));
	menuItem.addActionListener(this);
	menu.add(menuItem);

	menuItem = new JMenuItem("finish shape",KeyEvent.VK_F);
	menuItem.setAccelerator(KeyStroke.getKeyStroke('f'));
	menuItem.addActionListener(this);
	menu.add(menuItem);

	menuItem = new JMenuItem("horizon-ify picks",KeyEvent.VK_H);
	menuItem.setAccelerator(KeyStroke.getKeyStroke('h'));
	menuItem.addActionListener(this);
	menu.add(menuItem);

	menuItem = new JMenuItem("Delete shape",KeyEvent.VK_X);
	menuItem.setAccelerator(KeyStroke.getKeyStroke('x'));
	menuItem.addActionListener(this);
	menu.add(menuItem);
	

	menuItem = new JMenuItem("Toggle solid colouring",KeyEvent.VK_C);
	menuItem.setAccelerator(KeyStroke.getKeyStroke('c'));
	menuItem.addActionListener(this);
	menu.add(menuItem);

	menuItem = new JMenuItem("Set sealevel",KeyEvent.VK_A);
	menuItem.setAccelerator(KeyStroke.getKeyStroke('a'));
	menuItem.addActionListener(this);
	menu.add(menuItem);

	menuItem = new JMenuItem("Pick seafloor",KeyEvent.VK_B);
	menuItem.setAccelerator(KeyStroke.getKeyStroke('b'));
	menuItem.addActionListener(this);
	menu.add(menuItem);

	menuItem = new JMenuItem("Set reference z",KeyEvent.VK_Z);
	menuItem.setAccelerator(KeyStroke.getKeyStroke('z'));
	menuItem.addActionListener(this);
	menu.add(menuItem);

	menuItem = x1menuItem = new JMenuItem("Set reference x1");
	menuItem.addActionListener(this);
	menu.add(menuItem);

	menuItem = x2menuItem = new JMenuItem("Set reference x2");
	menuItem.addActionListener(this);
	menu.add(menuItem);

	menuItem = FmenuItem = new JMenuItem("Set frequencies",KeyEvent.VK_F);
	menuItem.addActionListener(this);
	menu.add(menuItem);


	menuItem = new JMenuItem("Export EPS image",KeyEvent.VK_E);
	menuItem.setAccelerator(KeyStroke.getKeyStroke('e'));
	menuItem.addActionListener(this);
	menu.add(menuItem);

	menuBar.add(menu);
	f.setJMenuBar(menuBar);

	msg = new JTextArea();
	msg.setEditable(false);
	f.add(msg, BorderLayout.SOUTH);

	// placeholder shapes air & sea
	shapes.add(new Model.Shape()); // air==0
	shapes.add(new Model.Shape()); // sea==1
	shapes.add(new Model.Shape()); // subsea==2

	// get file
	if (filename!=null)
	  {
		if (filename.endsWith(".mmt"))
		  {
			String mfilename = filename;
			M = new Model();
			String txt = M.readMAREModel(new File(filename));			
			msg.setText(txt);
			setModelRefs(M);
			setStuffFromModel();
			MODEL_ROOT = getFilePrefix(mfilename); 
		  }
		else if(filename.endsWith(".su"))
		  {
			loadSUfile();
			repaint();
		  }
		else
		  {
			readBitmap();
		  }
	  }

	// FIXME - access this from a menu etc...
	//readSurfaceXYZfile("WB_depth.dat");

	//addKeyListener(this);
	f.add(this);
	f.pack();
	f.setVisible(true);
  }

  void loadSUfile()
  {	
	readAndScaleSUFile();
	makeAirPolygon();
	setUpReceivers();
  }

  void setStuffFromModel()
  {
	// set up stuff
	if (filename.endsWith(".su"))
	  loadSUfile();
	else 
	  readBitmap();

	f.setSize(W,H);
	makeAirPolygon();
	makeSeaPolygon();
	makeSubseaPolygon();
	setUpReceivers();
	repaint();
  }

  void readSurfaceXYZfile(String name)
  {
	readZIMSfile(name);
  }

  boolean readZIMSfile(String name)
  {
	BufferedReader in=null;
	String s;
	String[] sa;
	int i,j,k,c=0,Nx=1,Ny=1;
	float x,y,u,BIG=1e30f;
	float Xmin=0,Xmax=0,Ymin=0,Ymax=0,dx=0,dy=0;
	float[][] f=null;
	//KDTree<Integer> kd=null;

	try
	  {
		in = new BufferedReader(new FileReader(name));
	  }
	catch (Exception e) 
	  {
		  EH.warn(("Can't open file "+name)); return false;
	  }
	try
	  {
		boolean haveHeader=false;

		while ((s=in.readLine()) != null)
		  {	
			s = s.trim();
			if (s.startsWith("!")) continue;
			if (!haveHeader)
			  {
				if (!s.startsWith("@242grid")) continue;
				if  ((s=in.readLine()) != null) 
				  {
					sa = s.trim().split("[,\\s]+"); 
					if (sa.length>2) BIG = Float.parseFloat(sa[1]);
				  }
				if  ((s=in.readLine()) != null) 
				  {
					sa = s.trim().split("[,\\s]+"); 
					if (sa.length>=6)
					  {
						Nx = Integer.parseInt(sa[0]);
						Ny = Integer.parseInt(sa[1]);
						Xmin = Float.parseFloat(sa[2]);
						Xmax = Float.parseFloat(sa[3]);
						Ymin = Float.parseFloat(sa[4]);
						Ymax = Float.parseFloat(sa[5]);
					  }
					else EH.warn("Can't read Nx,Ny in "+name);
				  }
				// parse last line
				in.readLine();
				s = in.readLine();
				if(s==null || !s.trim().startsWith("@"))
				  {
					EH.warn("Couldn't finish header parse "+name); 
					in.close();
					return false;
				  }
				haveHeader = true;
				// prepare data for interpolation etc
				f=new float[Nx][Ny];
				dx=(Xmax-Xmin)/Nx;
				dy=(Ymax-Ymin)/Ny;
			  	//kd = new KDTree<Integer>(2);
			  }
			else
			  {
				// read numbers, fill tree
				sa = s.split("\\s+"); 
				for(k=0;k<sa.length;k++,c++)
				  {
				    i=c%Nx; j=c/Nx;
					//j = c%Ny; i=c/Ny;
					x = Xmin+i*dx;
					y = Ymin+j*dy;
					u = Float.parseFloat(sa[k]);
					if ( u<BIG)
					  {
						EH.printf("SS %g %g %g\n",x,y,u);
						f[i][j] =u;
					  }
					//EH.printf("IJC %d %d %d\n",i,j,c);
				  }
			  }
		  }
		in.close();
	  }
	catch (NumberFormatException e)
	  {
		EH.warn("File " + name+" has non-numbers"); 
		return false;
	  } 
	catch (IOException e) 
	  {
		EH.warn(("Can't open, decipher or close file "+name)); 
		return false;
	  }
	System.exit(0);

	// now map to surface
	if (haveSUXYcoords)
	  {
		_s=null;
		startNewShape();
		for(c=0;c<W;c+=20)
		  {
			float v = c/(float)W;
			// utm coords
			x = gx1+v*(float)(gx2-gx1);
			y = gy1+v*(float)(gy2-gy1);
			// nearest pt indices in 2d array of surface
			i = (int)rint((x-Xmin)/dx);
			j = (int)rint((y-Ymin)/dy);
			//k=j; j=i; i=k;
			if(i>=0 && i<Nx && j>=0 && j<Ny)
			  {
				v = f[i][j];
				if (v!=0 && v<BIG)
				  {
					_s.V.add(new Point(c,Yg(v)));
				  }
			  }
		  }
		horizonifyShape();
		Collections.sort(shapes);
	  }

	return true;
  }


  // read graphics file
  void readBitmap()
  {
	/* Create an ARGB BufferedImage if file is not a .su file */
	if (filename==null || filename.endsWith(".su")) 
	  {
		return;
		//EH.die_err("Filename not supplied");
	  }
	try 
	  {
		EH.printf("Reading %s%n",filename);
		img = ImageIO.read(new File(filename));
		W = img.getWidth(null);
		H = img.getHeight(null);
	  } 
	catch (IOException e) 
	  {
		EH.die_err("Can't read filename");
	  }
  }

  void readAndScaleSUFile()
  {
	int i,j,k,jj,ns=0,n_traces=0,X0=0,Y0=0;
	float d1=0,fmin,fmax;
	float[] data;
	float[][] imdata;
	float u,s,dy,dz;
	double scalco=1.0;
	SuReader sureader = new SuReader();
	SuSegyFormat tr = new SuSegyFormat();

	FileInputStream f=null;
	try
	  {
		f = (FileInputStream) new FileInputStream(filename);
	  }
	catch (IOException e) 
	  {
		throw new RuntimeException("couldn't open su file "+filename);
	  }
	
	ArrayList<float[]>datal = new ArrayList<float[]>();

	String Xword="gx", Yword="gy";
	int X,Y;

	fmax=-Float.MAX_VALUE;
	fmin=Float.MAX_VALUE;

	while (sureader.fgettr(f,tr,false) != 0)
	  {
		if(n_traces==0)
		  {
			ns = tr.get_short("ns");
			scalco = (double)tr.get_short("scalco");
			if (scalco<0) scalco = 1.0/abs(scalco);
			if (scalco==0.0) scalco = 1.0;
			X=X0= tr.get_int(Xword);
			Y=Y0= tr.get_int(Yword);
			haveSUXYcoords = true;
			gx1 = (float)scalco*X;
			gy1 = (float)scalco*Y;
			d1 = tr.get_float("d1");
			if (d1<1e-20) d1=0;
			x1RefD = 0;// scalco*hypot(X,Y);
			if(tr.get_short("delrt")!=0 || (tr.get_float("f1")!=0))
			  {
				EH.die_err("Seismic in depth has f1, delrt !=0 - can't detect sealevel: fix seismic");
			  }
		  }
		else
		  {
			X=tr.get_int(Xword);
			Y=tr.get_int(Yword);
			gx2 = (float)scalco*X;
			gy2 = (float)scalco*Y;
			x2RefD = scalco*hypot(X-X0,Y-Y0);
		  }
		data = tr.get_data_array();
		datal.add(data);
		for(i=0;i<ns;i++)
		  {
			fmax=max(fmax,data[i]);
			fmin=min(fmin,data[i]);
		  }	
		n_traces++;
	  }
	s = (fmax==fmin) ? 1.0f : (255.0f/(fmax-fmin));

	// convert floats to an image
	// default size
	W=Wdefault;
	H=Hdefault;
	// margin in pixels to show air
	// Amarg=20;
	dy = n_traces/(float)W;
	dz = ns/(float)(H-Amarg);
	byte[] pixels = new byte[W*H];
	imdata = datal.toArray(new float[0][0]);
	for (j=0,k=0;j<H;j++) 
	  {
		//		jj = min(ns-1, (int)(j*dz+0.5));
		jj = min(ns-1, max(0,(int)((j-Amarg)*dz+0.5)));
		for(i=0;i<W;i++,k++)
		  {
			u = s*(imdata[min(n_traces-1, ((int)(i*dy+0.5)))][jj]-fmin);
			pixels[k] = (byte)(int)u;
		  }
	  }
    img = new BufferedImage(W,H,BufferedImage.TYPE_BYTE_GRAY);
    WritableRaster wr = img.getRaster();
	wr.setDataElements(0,0,W,H,pixels);

	// set refs
	sealevel=Amarg;

	x1Ref = 0;
	x2Ref = W;

	zRef = H;
	// set depth by user-supplied d1?
	if (d1==0) 
	  zRefD = 1e-3*(ns-1)*tr.get_short("dt");  
	else
	  zRefD = (ns-1)*d1;
	EH.printf("Taking largest depth = %5f\n",zRefD);
  }

  void checkShapeSequence()
  {
	int i, Ns = shapes.size();
	Model.ShapeD[] ShL = new Model.ShapeD[Ns];

	for (i=0;i<Ns;i++)
	  {
		Model.Shape s = shapes.get(i);
		if(s==null) continue;
	  }
  }

  // suitable MARE2D Poly file
  void writePolyfile()
  {
	int i,j,k,k0,Ns,N,Nv;	
	int Nregions,Nsegments,Nvertices;
	double AIR_PAD=5e4;// (DBG 100)
	double X_PAD=5e4;// (DBG 100) 
	double Z_BASE=2e4; //(DBG 950)
	double XL,XR,x=0,y1,y2;
	boolean I=false;
	Point2D.Double q;
	Point p1,p2;
	PrintWriter out;
	String filename;

	boolean noComments = true; // Needed by MARE2EM
	if (!seaFloorSet)
	  {
		EH.println("Can't write files! Set seafloor!");
		return;
	  }

	filename = MODEL_ROOT+".poly";
	try 
	  {
		out = new PrintWriter(new BufferedWriter(new FileWriter(filename)));
	  } 
	catch (IOException ioe) 
	  {
		throw new RuntimeException("couldn't open " + filename+" for output");
	  }
	// scale & augment shapes
	XL=X(0)-X_PAD;
	XR=X(W)+X_PAD;

	Ns = shapes.size();
	Model.ShapeD[] ShL = new Model.ShapeD[Ns];

	for (i=0,Nv=0;i<Ns;i++)
	  {
		Model.Shape s = shapes.get(i);
		if(s==null) continue;
		ArrayList<Point>_V = s.V;
		N = _V.size();
		ShL[i] = new Model.ShapeD();
		Model.ShapeD _S = ShL[i];
		for(j=0;j<N;j++)
		  {
			p1 = _V.get(j);
			p2 = _V.get((j+1)%N);
			// check if on top/bottom => add 2 new vertices to edges			

			if (p1.y==0) y1=-AIR_PAD;
			else if (p1.y==H) y1=Z_BASE;
			else y1=Z(p1.y);

			if (p2.y==0) y2=-AIR_PAD;
			else if (p2.y==H) y2=Z_BASE;
			else y2=Z(p2.y);

			q = new Point2D.Double(X(p1.x),y1);
			_S.V.add(q);
			Nv++;
			// check if on edge=> add 2 new vertices off at padded edge
			I = false;
			if (p1.x==0 && p2.x==0) {I=true; x=XL;}
			else if (p1.x==W && p2.x==W) {I=true; x=XR;}
			if (I)
			  {
				//EH.println("Adding edges shape of value res="+s.res);
				// successive pts on bndry insert 2 new ones b/w p1 & p2
				q = new Point2D.Double(x,y1);
				_S.V.add(q);
				q = new Point2D.Double(x,y2);
				_S.V.add(q);
				Nv+=2;
			  }
		  }
	  }

	// Background structure
	Nvertices = Nv;//
	// poly format
	if (!noComments) out.printf("#0 <# of vertices> <dimension (must be 2)>  <# of attributes> <# of boundary markers (0 or 1)>%n");
	out.printf("%d 2 0 0%n",Nvertices);
	if (!noComments) out.printf("#1 <vertex #> <x> <y>  [attributes] [boundary marker]%n");
	// vertex sequence
	Nsegments=0;
	for (i=0,k=1;i<Ns;i++)
	  {
		Model.ShapeD _S = ShL[i];
		N = _S.V.size();
		Nsegments+=N;
		for(j=0;j<N;j++,k++)
		  {
			q = _S.V.get(j);
			out.printf("%d %15.8g %15.8g%n",k,q.x,q.y);   // zG is relative to seafloor!
		  }
	  }


	if (!noComments) 	out.printf("#2 <# of segments> <# of boundary markers (0 or 1)>%n");

	//	Nsegments
	out.printf("%d 0%n",Nsegments);
	for (i=0,k=1;i<Ns;i++)
	  {
		Model.ShapeD _S = ShL[i];
		N = _S.V.size();
		k0=k;
		for(j=0;j<N;j++,k++)
		  {
			q = _S.V.get(j);
			out.printf("%d %d %d%n",k ,k0+j,k0+(j+1)%N);
		  }
	  }

	if (!noComments) 	out.printf("#4 <# of holes>%n");
	out.printf("0%n");

	if (!noComments) 	out.printf("#5 <# of regional attributes and/or area constraints> used with -A switch%n");
	Nregions = Ns;
	out.printf("%d%n",Nregions);
	if (!noComments) 	out.printf("#6 <region #> <x> <y>  <attribute> <maximum area>%n");
	for (i=0;i<Ns;i++)
	  {
		Model.Shape s = shapes.get(i);
		out.printf("%d %15.8g %15.8g %15.8g -1%n",i+1,X(s.x),Z(s.y),s.res);
	  }
	out.close();
	EH.printf("Wrote %s%n",filename);
	
	writeRECEIVERS();
	//writeWAVENUMBERS(); not needed anymore
	writeRUNFILE();

	EH.printf("For MARE2D, preparing model via:%n");
	EH.printf("triangle -IpACj %s%ntriangle -q27paACj %s%n",filename,filename);
	try
	  {
		String cmd = String.format("triangle -IpACj %s",filename);
		rtime.exec(cmd);
		cmd = String.format("triangle -q27paACj %s",filename);
		rtime.exec(cmd);
	  }
	catch (IOException e) 
	  {
		EH.warn("System triangle commands failed!");
	  }
	EH.println("You can now run MARE2DCSEM on working directory if desired");
	EH.println("Also, e.g. look at large-scale model trangularisation with:%n"+
			   "java au.csiro.JamesGunning.CSEM.plotting.PlotTriangle %s -N --clip 0 2",filename);
  }

  void showTriPlot()
  {
	if (inv_filename==null)
	  {
		msg.setText("You have to save inversion triangulation!");
		return;
	  }
	PlotTriangle PT = new PlotTriangle();
	PT.filename = inv_filename;
	PT.minClip = -1;
	PT.maxClip =2; 
	PT.logScale=true;
	PT.normalVideo = true;
	PT.run();
  }

  // suitable triangulation for inversion
  void writeInvPolyfile()
  {
	int i,j,k,k0,Ns,N,Nv;	
	int Nregions,Nsegments,Nvertices;
	double AIR_PAD=0;
	double X_PAD=3000;
	double Z_BASE=4000;
	double XL,XR,x=0,y1,y2,zbase;
	boolean I=false;
	Point2D.Double q;
	Point p1,p2;
	PrintWriter out;
	String filename;
	boolean noComments=true;// for MARE2EM

	if (!seaFloorSet)
	  {
		EH.println("Can't write files! Set seafloor!");
		return;
	  }

	filename = MODEL_ROOT+"_inv.poly";
	inv_filename = filename;
	try 
	  {
		out = new PrintWriter(new BufferedWriter(new FileWriter(filename)));
	  } 
	catch (IOException ioe) 
	  {
		throw new RuntimeException("couldn't open " + filename+" for output");
	  }
	// scale & augment shapes
	XL=X(0)-X_PAD;
	XR=X(W)+X_PAD;

	Ns = shapes.size();
	Model.ShapeD[] ShL = new Model.ShapeD[Ns];

	// get deepest depth in model at least Z_BASE
	zbase=Z_BASE;
	for (i=0;i<Ns;i++)
	  {
		Model.Shape s = shapes.get(i);
		if(s==null) continue;
		ArrayList<Point>_V = s.V;
		N = _V.size();
		for(j=0;j<N;j++)
		  {
			p1 = _V.get(j);
			zbase = max(zbase,p1.y);
		  }
	  }
	// assemble model with modest edge padding for inversion
	// skip air and sea
	int iStart=0;
	for (i=iStart,Nv=0;i<Ns;i++)
	  {
		Model.Shape s = shapes.get(i);
		if(s==null) continue;
		ArrayList<Point>_V = s.V;
		N = _V.size();
		ShL[i] = new Model.ShapeD();
		Model.ShapeD _S = ShL[i];
		for(j=0;j<N;j++)
		  {
			p1 = _V.get(j);
			p2 = _V.get((j+1)%N);
			// check if on top/bottom => add 2 new vertices to edges			

			if (p1.y==0) y1=-AIR_PAD;
			else if (p1.y==H) y1=zbase;
			else y1=Z(p1.y);

			if (p2.y==0) y2=-AIR_PAD;
			else if (p2.y==H) y2=zbase;
			else y2=Z(p2.y);

			q = new Point2D.Double(X(p1.x),y1);
			_S.V.add(q);
			Nv++;
			// check if on edge=> add 2 new vertices off at padded edge
			I = false;
			if (p1.x==0 && p2.x==0) {I=true; x=XL;}
			else if (p1.x==W && p2.x==W) {I=true; x=XR;}
			if (I)
			  {
				// successive pts on bndry insert 2 new ones b/w p1 & p2
				q = new Point2D.Double(x,y1);
				_S.V.add(q);
				q = new Point2D.Double(x,y2);
				_S.V.add(q);
				Nv+=2;
			  }
		  }
	  }

	// Background structure
	Nvertices = Nv;//
	// poly format
	if (!noComments) 	out.printf("#0 <# of vertices> <dimension (must be 2)>  <# of attributes> <# of boundary markers (0 or 1)>%n");
	out.printf("%d 2 0 0%n",Nvertices);
	if (!noComments) 	out.printf("#1 <vertex #> <x> <y>  [attributes] [boundary marker]%n");
	// vertex sequence
	Nsegments=0;
	for (i=iStart,k=1;i<Ns;i++)
	  {
		Model.ShapeD _S = ShL[i];
		N = _S.V.size();
		Nsegments+=N;
		for(j=0;j<N;j++,k++)
		  {
			q = _S.V.get(j);
			out.printf("%d %15.8g %15.8g%n",k,q.x,q.y);   // zG is relative to seafloor!
		  }
	  }
	if (!noComments) 	out.printf("#2 <# of segments> <# of boundary markers (0 or 1)>%n");

	//	Nsegments
	out.printf("%d 0%n",Nsegments);
	for (i=iStart,k=1;i<Ns;i++)
	  {
		Model.ShapeD _S = ShL[i];
		N = _S.V.size();
		k0=k;
		for(j=0;j<N;j++,k++)
		  {
			q = _S.V.get(j);
			out.printf("%d %d %d%n",k ,k0+j,k0+(j+1)%N);
		  }
	  }

	if (!noComments) 	out.printf("#4 <# of holes>%n");
	out.printf("0%n");

	if (!noComments) 	out.printf("#5 <# of regional attributes and/or area constraints> used with -A switch%n");
	Nregions = Ns;
	out.printf("%d%n",Nregions);
	if (!noComments) 	out.printf("#6 <region #> <x> <y>  <attribute> <maximum area>%n");
	for (i=0;i<Ns;i++)
	  {
		Model.Shape s = shapes.get(i);
		// mark sea and air specially (use -ve values)
		out.printf("%d %15.8g %15.8g %15.8g -1%n",i+1-iStart,X(s.x),Z(s.y), (i>=2) ? s.res : (-s.res));
	  }
	out.close();
	EH.printf("Wrote %s%n",filename);

	String cmd=null;
	try
	  {
		double A= (XR-XL)*zbase;
		int Amin = (int)(A/500.0);  // about 500 triangles in model
		cmd = String.format("triangle -pIACja%d %s",Amin,filename);
		EH.printf("Preparing model triangularisation via:%n%s%n",cmd);

		Runtime rtime = Runtime.getRuntime();
		Process p = rtime.exec(cmd);
		// wait till we finish
		p.waitFor();
	  }
	catch (InterruptedException ie) 
	  {
		throw new RuntimeException("External command "+cmd+" interrupted!");
	  }
	catch (IOException e) 
	  {
		EH.warn("System triangle commands failed!");
	  }
	  
	EH.println("Check model trangularisation with:%n"+
			   "java au.csiro.JamesGunning.CSEM.plotting.PlotTriangle %s -N --clip 0 2",filename);
  }

  void writeWAVENUMBERS()
  {
	int i;
	double r,w;
	PrintWriter out=null;
	
	// wavenumber parameters
	int NW=40;
	double wn0 = 1e-5;  // min wavenumber
	double wnM = 0.75;   // max wavenumber

	String filename = wav_filename;
	try 
	  {
		out = new PrintWriter(new BufferedWriter(new FileWriter(filename)));
	  } 
	catch (IOException ioe) 
	  {
		throw new RuntimeException("couldn't open " + filename+" for output");
	  }
	out.printf("%d%n",NW);

	//	wn0*r^(NW-1)=wnM;
	r = exp(log(wnM/wn0)/(NW-1));
	for(i=0,w=wn0; i<NW; i++,w*=r)
	  {
		out.printf("%12.8g%n",w);
	  }
	out.close();
  	EH.printf("Wrote %s%n",filename);
  }

  void writeRECEIVERS()
  {
	PrintWriter out=null;
	
	String filename = rec_filename;
	try 
	  {
		out = new PrintWriter(new BufferedWriter(new FileWriter(filename)));
	  } 
	catch (IOException ioe) 
	  {
		throw new RuntimeException("couldn't open " + filename+" for output");
	  }

	out.printf("Sites2D_1.0%n%d 1%n",NR);
	for(int i=0;i<NR;i++)
	  {
		out.printf("%12.8g %12.8g 0%n",xR[i],zR[i]-0.01);
	  }
	out.close();
  	EH.printf("Wrote %s%n",filename);
  }

  void writeRUNFILE()
  {
	int i;
	double x,xS,xM,z;
	double[] xT=null;
	PrintWriter out=null;

	if (!seaFloorSet)
	  {
		EH.println("Can't write files! Set seafloor!");
		return;
	  }
	String filename = "RUNFILE";
	try 
	  {
		out = new PrintWriter(new BufferedWriter(new FileWriter(filename)));
	  } 
	catch (IOException ioe) 
	  {
		throw new RuntimeException("couldn't open " + filename+" for output");
	  }
	String RECEIVER_FILE = "receiver_locations.1000.sites";
	out.printf("VERSION:          MARE2DEM_1.0%n");
	//			   out.printf("TRIANGLE CMD:     triangle -rpaq25Q%n"+
	out.printf("MODELROOT:        %s%n",MODEL_ROOT);
	//out.printf("STARTMOD#:        1%n");
	out.printf("SITEFILE:         %s%n",rec_filename);
	out.printf("TOLERANCE (%%):        1  ! adaptive refinement%n");

	//out.printf("WAVENUMFILE:      wavenumber%n");
	out.printf("CSEM WAVENUMBERS:   -6.0,-0.1,30 ! KKey's rec.%n");
	//out.printf("MAX # REFINEMENT: 30%n");
	//out.printf("PCT REFINE:       5%n");
	//out.printf("NWVNREFINE:       2%n");
	//out.printf("                  0.0001 0.001%n");

	x = xS = xR[0]-10000+dXR/2.0;       // left most transmitter 10km left of receiver
	xM=xR[NR-1]+10000-dXR/2.0;   // rightmost transmitter
	for(NT=0;x<=xM; x+=dXR,NT++) {}// xmitter points spaced b/w receivers
	xT=new double[NT];
	for(x=xS,i=0;i<NT; x+=dXR,i++) {xT[i]=x;} // xmitter points 

	out.printf("# CSEM TRANSMITTERS:   %d%n",NT);
	out.printf("X       Y        Z   AZIMUTH     DIP%n");
	// refine indep for each transmitter..
	for(i=0;i<NT;i++)
	  {
		z = SL.interpolate(xT[i],i!=0) - dZT;  // 30m or so over seafloor
		out.printf("0.0    %10.7g    %10.7g    90.0     0.0 %n",xT[i],z);
	  }
	out.printf("# CSEM FREQUENCIES:     %d%n",freqs.length);
	// use freq 1 for convergence stuff only
	for(i=0;i<freqs.length;i++) out.printf("%6g%n",freqs[i]);
	/*
	// 1d model is air and sea only
	out.printf("1D Model:%n"+
	"2%n"+
	"-100000 1d12%n"+
	"0 %6g%n",shapes.get(1).res);
	*/
	out.close();
	EH.printf("Wrote %s%n",filename);
  }
  
  void setUpReceivers()
  {
	int i,N;
	NR = max(1,(int)(abs((X(W)-X(0)))/dXR));
	xR = new double[NR];
	zR = new double[NR];
	xR[0]=X(0);
	for(i=1;i<NR;i++)
	  {
		xR[i] = xR[i-1]+dXR;
	  }
	ArrayList<Point>_F = SF.V;      // seafloor list
	N = _F.size();
	if (_F==null || N==0) return;
	double[] xS = new double[(N = _F.size())];
	double[] zS = new double[N];
	for(i=0;i<N;i++) 
	  {
		xS[i] = X(_F.get(i).x);
		zS[i] = Z(_F.get(i).y);
	  }
	SL = new LinearInterpolation(xS,zS,N,EH,true);
	for(i=0;i<NR;i++)
	  {
		zR[i] = SL.interpolate(xR[i],i!=0);
	  }
	seaFloorSet = true;
  }

  private void setFreqs()
  {
	String s = JOptionPane.showInputDialog(null,"enter comma separated freqencies(Hz)","f",
										   JOptionPane.QUESTION_MESSAGE);
	if(s!=null)
	  {
		String[] F=s.split(",");
		try
		  {
			for(int i=0;i<F.length;i++) Double.parseDouble(F[i]);
		  }
		catch (NumberFormatException en) 
		  {
			msg.setText("Arguments "+s+" should be comma separated numbers e.g. .5,1,");
			return;
		  }
		freqs=new double[F.length];
		for(int i=0;i<F.length;i++) freqs[i] = Double.parseDouble(F[i]);
		msg.setText("frequencies now set at "+s);
	  }
  }

  void assignModel(Model M)
  {
	// set model pointers
	M.sealevel = sealevel;
	M.zRef = zRef;
	M.x1Ref = x1Ref;
	M.x2Ref = x2Ref;
	M.zRefD = zRefD;
	M.x1RefD = x1RefD;
	M.x2RefD = x2RefD;
	M.shapes = shapes;
	M.SF = SF;
	M.filename = filename;
  }

  void setModelRefs(Model M)
  {
	// set model pointers
  	sealevel = M.sealevel;
	zRef = M.zRef;
	x1Ref = M.x1Ref;
	x2Ref = M.x2Ref;
	zRefD = M.zRefD;
	x1RefD = M.x1RefD;
	x2RefD = M.x2RefD;
	shapes = M.shapes;
	SF = M.SF;
	filename = M.filename;
  }


  // map graphics to actual
  private double X(int x)
  {
	return ((x-x1Ref)*(x2RefD-x1RefD)/(x2Ref-x1Ref))+x1RefD;
  }
  
  private double Z(int y)
  {
	return (zRefD*(y-sealevel))/(zRef-sealevel);
  }

  // actual to graphics
  private int Xg(double x)
  {
	// return ((x-x1Ref)*(x2RefD-x1RefD)/(x2Ref-x1Ref))+x1RefD;
	return (int)rint((x-x1RefD)*(x2Ref-x1Ref)/(x2RefD-x1RefD) + x1Ref);
  }
  
  private int Yg(double z)
  {
	// return (zRefD*(y-sealevel))/(zRef-sealevel);
	return (int)rint(z*(zRef-sealevel)/zRefD+sealevel);
  }

  private void paintContent(Graphics2D g2)
  {
	int i,j;
	g2.drawImage(img, 0, 0, null);	

	FontMetrics metrics = g2.getFontMetrics();
	
	// shapes
	Point P1,P2;
	for(i=0;i<shapes.size();i++)
	  {
		Model.Shape s = shapes.get(i);
		if(s==null) break;
		ArrayList<Point>_V = s.V;
		int N=_V.size();
		int c=0;
		if (s.res<0) 
		  {
			//g2.setPaint(new Color(150, 0,0)); // red as paint
			g2.setStroke(dStroke);
		  }
		else
		  {
			// scale between -1 & 3
			double m=-1.0,M=3.0;
			c = min(255,max(0,(int)( 255*(log10(s.res)-m)/(M-m))));
			//g2.setPaint(new Color(c, 0,0, 200)); // Transparent green as paint
			g2.setStroke(new BasicStroke(1));
		  }

		//GeneralPath p = new GeneralPath(GeneralPath.WIND_EVEN_ODD);
		Polygon p = new Polygon();

		if(N>0)
		  {
			for(j=0;j<=N;j++)
			  {			
				P1 = _V.get(j%N);
				p.addPoint(P1.x,P1.y);
			  }
			if (solidColor) 
			  {
				g2.setPaint(new Color(c, 0,0)); // Solid green as paint
				g2.fillPolygon(p);
			  }
			g2.setPaint(Color.red); // red outline
			g2.drawPolygon(p);
			if(s.res>-1)
			  {
				g2.setPaint(Color.white);
				g2.drawString(String.format("%-14.3g",s.res),s.x,s.y);
			  }
		  }
	  }

	// z references
	g2.setPaint(Color.blue);
	g2.draw(new Line2D.Double(0,zRef,W,zRef));
	g2.draw(new Line2D.Double(0,sealevel,W,sealevel));
	g2.drawString("0.0",10,sealevel);
	g2.drawString(String.format("%-14.3g",zRefD),10,zRef);
	// x refs
	g2.draw(new Line2D.Double(x1Ref,0,x1Ref,H));  
	g2.draw(new Line2D.Double(x2Ref,0,x2Ref,H));
	g2.drawString(String.format("%-14.3g",x1RefD),x1Ref,H-100);
	String s = String.format("%14.3g",x2RefD);
	i = metrics.stringWidth(s);
	g2.drawString(s,min(W-i,x2Ref),H-100);
	
	// receivers
	if(zR!=null)
	  {
		int k;
		g2.setPaint(Color.cyan);
		g2.setStroke(new BasicStroke(2));
		for(i=0;i<NR;i++)
		  {
			j = Xg(xR[i]);
			k = Yg(zR[i]);
			g2.draw(new Line2D.Double(j,k,j,k-5));
		  }
	  }
  }

  public void paint(Graphics g)
  {
	Graphics2D g2 = (Graphics2D) g;
	// save context Xform
	AffineTransform saveXform = g2.getTransform();
    // apply new one
	g2.setTransform(at);
	// then draw away....

	
	// here, the main content
	paintContent(g2);

	// paint Zoom & mouse 3 in old coords
	g2.setTransform(saveXform);

	// mouse 3 stuff
	//paintMouse3(g2);
	// zoom box 
	super.paintZoomBox(g2);
  }

  void editShapeValue(int x,int y)
  {
	// search from top down (air/sea/subsea bkground last)
	for(int i=shapes.size()-1;i>=0;i--)
	  {
		Model.Shape s = shapes.get(i);
		if(s==null) break;
		ArrayList<Point>_V = s.V;
		int N=_V.size();
		if(N>0)
		  {
			Polygon p = new Polygon();
			for(int j=0;j<N;j++)
			  {			
				Point P1 = _V.get(j);
				p.addPoint(P1.x,P1.y);
			  }
			if(p.contains(x,y))
			  {
				for(;;)
				  {
					String t = JOptionPane.showInputDialog(null,"Value(Ohm.m)","Enter resistivity",
														   JOptionPane.QUESTION_MESSAGE);
					if(t==null) break;

					try {s.res = Double.parseDouble(t);}
					catch (NumberFormatException en) {EH.warn("Argument should be a +ve number");}			
					if(s.res>0) // recall pointed place
					  {
						s.x=x; 
						s.y=y;
						break;
					  }					  
				  }
				break;
			  }
		  }
	  }
  }

  void deleteShape(int x,int y)
  {
	// search from top down (air/sea/subsea bkground not possible)
	for(int i=shapes.size()-1;i>=3;i--)
	  {
		Model.Shape s = shapes.get(i);
		if(s==null) break;
		ArrayList<Point>_V = s.V;
		int N=_V.size();
		if(N>0)
		  {
			Polygon p = new Polygon();
			for(int j=0;j<N;j++)
			  {			
				Point P1 = _V.get(j);
				p.addPoint(P1.x,P1.y);
			  }
			if(p.contains(x,y))
			  {
				shapes.remove(i);
				break;
			  }
		  }
	  }
  }


  static int PICK_EDGE_BUFFER=10;
  public void mousePressed(MouseEvent e) 
  {
	int modifiers = e.getModifiers();
	int x,y,X,Y;
	x =e.getX();
	y= e.getY();
	if ((modifiers & InputEvent.BUTTON1_MASK) == InputEvent.BUTTON1_MASK)
	  {
		switch (mode)
		  {
		  case 1:
			// shapes
			ArrayList _V=_s.V;
			X=x; Y=y;
			// snap picks near edge
			if (x<PICK_EDGE_BUFFER) X=0;
			else if (x>(W-PICK_EDGE_BUFFER)) X=W;
			if (H-y<PICK_EDGE_BUFFER) Y=H;
			_V.add(new Point(X,Y));
			break;
		  case 2:
			// sealevel
			sealevel=y;
			msg.setText("Got sealevel");
			makeAirPolygon();
			makeSeaPolygon();
			makeSubseaPolygon();
			setUpReceivers();
			Collections.sort(shapes);
			break;
		  case 3:
			String z = JOptionPane.showInputDialog(null,"enter reference z value(m)","Z",
												   JOptionPane.QUESTION_MESSAGE);
			if(z!=null)
			  {
				zRef = y; 
				try	{zRefD = Double.parseDouble(z);}
				catch (NumberFormatException en) {EH.warn("Argument should be a number");}			
				msg.setText("reference z now set");
				setUpReceivers();
			  }
			repaint();
			break;
		  case 4:
			String s = JOptionPane.showInputDialog(null,"enter reference left x value(m)","S",
												   JOptionPane.QUESTION_MESSAGE);
			if(s!=null)
			  {
				x1Ref = x; 
				try	{x1RefD = Double.parseDouble(s);}
				catch (NumberFormatException en) {EH.warn("Argument should be a number");}			
				msg.setText("left reference x1 now set");
			  }
			setUpReceivers();
			repaint();
			break;
		  case 5:
			s = JOptionPane.showInputDialog(null,"enter reference right x value(m)","S",
											JOptionPane.QUESTION_MESSAGE);
			if(s!=null)
			  {
				x2Ref = x; 
				try	{x2RefD = Double.parseDouble(s);}
				catch (NumberFormatException en) {EH.warn("Argument should be a number");}			
				msg.setText("right reference x2 now set");
			  }
			setUpReceivers();
			repaint();
			break;
		  case 6:
			// seafloor		
			SF.V.add(new Point(x,y));
			makeSeaPolygon();
			makeSubseaPolygon();
			setUpReceivers();
			repaint();
			break;
		  case 7:
			// delete
			deleteShape(x,y);
			Collections.sort(shapes);
			repaint();
			break;
		  }
	  }
	if ((modifiers & InputEvent.BUTTON2_MASK) == InputEvent.BUTTON2_MASK)
	  {
		editShapeValue(x,y);
		Collections.sort(shapes);
		checkShapeSequence();
		repaint();
	  }
	super.mousePressed(e);
  }

  public void mouseDragged(MouseEvent e) {super.mouseDragged(e);}
  public void mouseReleased(MouseEvent e)  {super.mouseReleased(e);}

  /** 
	  Dump eps version of screen using HEP libraries, with default filename
  */
  public void dumpEps()
  {
	dumpEps(null);
  }
  /** 
	  Dump eps version of screen using HEP libraries, with supplied filename
  */
  public void dumpEps(String filename)
  {
	if (filename==null) filename = new String("EPSdump.ps");
	Properties p = new Properties();
	// p.setProperty("PageSize","A4");
	VectorGraphics g = null;
	try 
	  {
		g = new PSGraphics2D(new File(filename),this); 
	  } 
	catch (IOException ioe) 
	  {
		EH.warn("Couldn't open " + filename + " for eps output");
	  }
	// make sure text comes out as fonts
	p.setProperty(org.freehep.graphicsio.AbstractVectorGraphicsIO.TEXT_AS_SHAPES,"false");
	g.setProperties(p);

	g.startExport(); 
	this.print(g); 
	g.endExport();    
	EH.warn("Wrote EPS screen dump to "+filename);
  }

  void makeAirPolygon()
  {
	if (shapes==null || shapes.size()<1) return;
	Model.Shape S = shapes.get(0);
	ArrayList _V = S.V; // air polygon
	_V.clear();
	_V.add(new Point(0,sealevel));
	_V.add(new Point(0,0));
	_V.add(new Point(W,0));
	_V.add(new Point(W,sealevel));
	S.res=1e12;
	S.x = W/2;
	S.y = (int)sealevel/2;
	mode=0;
	msg.setText("Air polygon now set");
	_s=null;
  }

  void makeSeaPolygon()
  {
	int i,N;
	if (shapes==null || shapes.size()<2) return;
	ArrayList _V = shapes.get(1).V; // sea polygon
	ArrayList<Point>_F = SF.V;      // seafloor list
	if(_F==null||_F.size()==0) return;
	N=_F.size();
	_V.clear();
	_V.add(new Point(0,_F.get(0).y));
	_V.add(new Point(0,sealevel));
	_V.add(new Point(W,sealevel));
	_V.add(new Point(W,_F.get(N-1).y));
	for(i=_F.size()-1; i>=0; i--) _V.add(_F.get(i));

	_s=null;
  }
  
  void makeSubseaPolygon()
  {
	int i,N;
	if (shapes==null || shapes.size()<3) return;
	ArrayList _V = shapes.get(2).V; // subsea polygon
	ArrayList<Point>_F = SF.V;      // seafloor list
	if(_F==null||_F.size()==0) return;
	N=_F.size();
	_V.clear();
	_V.add(new Point(0,H));
	_V.add(new Point(0,_F.get(0).y));
	_V.addAll(_F);
	_V.add(new Point(W,_F.get(N-1).y));
	_V.add(new Point(W,H));
	_s=null;
  }
 
  /*
	void makeFormationPolygon(ArrayList<Point> _F) // F formation list
	{
	int i,N;
	N=_F.size();
	_V.clear();
	_V.add(new Point(0,H));
	_V.add(new Point(0,_F.get(0).y));
	_V.addAll(_F);
	_V.add(new Point(W,_F.get(N-1).y));
	_V.add(new Point(W,H));
	}
  */

  void startNewShape()
  {
	Model.Shape s = new Model.Shape();
	shapes.add(s);
	_s=s;
  }

  void horizonifyShape()
  {
	ArrayList _V = _s.V; // current shape

	// Here, fixme, sort _V somehow by x's

	int yL = ((Point)_V.get(0)).y;
	int yR = ((Point)_V.get(_V.size()-1)).y;

	_V.add(0,new Point(0,H));
	_V.add(1,new Point(0,yL));

	_V.add(new Point(W,yR));
	_V.add(new Point(W,H));

	Collections.sort(shapes);
	//checkShapeSequence();
	_s=null;
  }

  // extract, e.g. "filename" from "filename.jpg"
  String getFilePrefix(String s)
  {
	int l = s.lastIndexOf('.');
	if (l>0) return s.substring(0,l);
	else return s;
  }

  // menu listener
  public void actionPerformed(ActionEvent e) 
  {
	//...Get information from the action event...
	// match it on the basis of the key accelerator
	JMenuItem jmi = (JMenuItem)e.getSource();
	KeyStroke str = jmi.getAccelerator();
	if (str!=null)
	  {		
		if (str.equals(KeyStroke.getKeyStroke('q'))) 
		  {
			System.exit(0);
		  }
		else if (str.equals(KeyStroke.getKeyStroke('n'))) 
		  {
			mode=1;
			msg.setText("Start new shape...(f to finish, click near edge of full image to make shape extrapolate)");
			startNewShape();
		  }	
		else if (str.equals(KeyStroke.getKeyStroke('f')))
		  {
			mode=0;
			msg.setText("Finished shape");
			_s=null;
			Collections.sort(shapes);
			//finishShape();
		  }
		else if (str.equals(KeyStroke.getKeyStroke('h')))
		  {
			horizonifyShape();
			repaint();
			msg.setText("Horizon-ified picks");
			_s=null;		
		  }
		else if (str.equals(KeyStroke.getKeyStroke('a')))
		  {
			mode=2;
			msg.setText("Click at sealevel");
		  }
		else if (str.equals(KeyStroke.getKeyStroke('z')))
		  {
			mode=3;
			msg.setText("Click at z reference");
		  }
		// modes 4,5 below (jmi)
		else if (str.equals(KeyStroke.getKeyStroke('b')))
		  {
			mode=6;
			SF.V.clear();
			msg.setText("Click along seafloor (f to finish)");
		  }
		else if (str.equals(KeyStroke.getKeyStroke('x')))
		  {
			mode=7;
			msg.setText("Click shape to delete");
		  }
		else if (str.equals(KeyStroke.getKeyStroke('e')))
		  {
			dumpEps();
		  }
		else if (str.equals(KeyStroke.getKeyStroke('o')))
		  {
			//Create a file chooser
			JFileChooser fc = new JFileChooser(cwd);
			// Set at the current directory
			//fc.setCurrentDirectory(cwd);
			  
			//In response to a button click:
			int returnVal = fc.showOpenDialog(f);
			if (returnVal == JFileChooser.APPROVE_OPTION)
			  {
				cwd = fc.getCurrentDirectory();
				M = new Model();
				File F = fc.getSelectedFile();
				String mfilename = F.getName();
				String txt = M.readMAREModel(F);
				msg.setText(txt);
				setModelRefs(M);
				setStuffFromModel();
				MODEL_ROOT = getFilePrefix(mfilename); 
			  }
		  }
		else if (str.equals(KeyStroke.getKeyStroke('s')))
		  {
			JFileChooser fc = new JFileChooser();
			// Set at the current directory
			fc.setCurrentDirectory(cwd);
			//In response to a button click:
			int returnVal = fc.showSaveDialog(f);
			if (returnVal == JFileChooser.APPROVE_OPTION)
			  {
				cwd = fc.getCurrentDirectory();
				if (M==null) 
				  {
					M = new Model();
					assignModel(M);
				  }
				File F = fc.getSelectedFile();
				M.saveModel(F);
				String mfilename = F.getName();
				// FIXME should enforce .mmt suffix for files here....
				MODEL_ROOT = getFilePrefix(mfilename); 
			  }
			
		  }
		else if (str.equals(KeyStroke.getKeyStroke('c')))
		  {
			solidColor = !solidColor;
			repaint();
		  }
		else if (str.equals(KeyStroke.getKeyStroke('w')))
		  {
			writePolyfile();			
		  }
		else if (str.equals(KeyStroke.getKeyStroke('i')))
		  {
			writeInvPolyfile();			
			showTriPlot();
		  }
	  }
	else if (jmi == x1menuItem)
	  {
		mode=4;
		msg.setText("Click at x1 (x1 < x2) reference");
	  }
	else if (jmi == x2menuItem)
	  {
		mode=5;
		msg.setText("Click at x2 (x1 < x2) reference");
	  }
	else if (jmi == FmenuItem)
	  {
		setFreqs();
	  }
  }

  public void keyReleased(KeyEvent e) {}
  public void keyPressed(KeyEvent e) {}

  // This method required by MouseListener.
  public void mouseMoved(MouseEvent e){}
  

  public Dimension getPreferredSize()
  {
	if (img == null) 
	  {
		W=H=500;
	  }
	return new Dimension(W,H);
  }

  
}