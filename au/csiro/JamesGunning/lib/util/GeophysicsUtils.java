package au.csiro.JamesGunning.lib.util;

import static java.lang.Math.*;

import au.csiro.JamesGunning.lib.ErrorHandler;
import au.csiro.JamesGunning.lib.OptionsParser;
import static  au.csiro.JamesGunning.lib.util.MathUtil.sqr;

/**
   Basic class for Geophysics function, such as Zoeppritz
   reflectivities

@author james.gunning@dpr.csiro.au
@version 1.0, 26/7/2008 */

public class GeophysicsUtils
{
  /**
	 Zoeppritz Rpp OR Rps of welded interface below 2 isotropic layers, incident wave in
	 1 impinging on layer 2, from Aki & Richards. See diagram etc
	 Mavko et al, Rock Physics Handbook, section 3.4.
	 Rock properties are in
	 vp1,vp2,vs1,vs2,rho1,rho2, 
	 with obvious meanings.
	 Incident wave has angle sin^2(theta_1) = sinsq_th1.

	 If doRps==false, returns Rpp, else returns Rps

	 Returns -Double.MAX_VALUE for a critical reflection, else the documented Rpp value.

	 Visually checked with Crewes applet on 26/7/2008
	 http://www.crewes.org/ResearchLinks/ExplorerPrograms/ZE/ZEcrewes.html

	 Other possible sources are in the public domain CREWES matlab files, e.g.
	 zoeppritz.m

*/
  public static final double zoeppritz_Rpp_Rps(boolean doRps,double sinsq_th1,double vp1,double vp2,double vs1,double vs2,double rho1,double rho2)
  {
	double sin_th1;
	double cos_th1,cos_th2;
	double sinsq_phi1;
	double sin_phi1;
	double sinsq_phi2;
	double sin_phi2;
	double cos_phi1;
	double cos_phi2;

	double a,b,c,d,D,E,F,G,H,p,R;
	double tmp1,tmp2,tmp3;

	sin_th1 = sqrt(sinsq_th1);
	cos_th1 = sqrt(1.0 - sinsq_th1);
	p = sin_th1 / vp1;
	sin_phi1 = vs1 * p; // expect sin_phi1 = (vs1/vp1) * sin_th1 \in [-1,1] by safety of vs1/vp1
	sin_phi2 = vs2 * p; // Not guaranteed here, but violation practically very unlikely
	if (abs(sin_phi2) > 1.0) 
	  {
		return -Double.MAX_VALUE; // critical
	  }
	cos_th2 =  vp2 * p; // at this point, is sin_th2
	if (abs(cos_th2) > 1.0) 
	  {
		return -Double.MAX_VALUE;  // critical
	  }
	cos_th2 = sqrt(1.0 - cos_th2*cos_th2);


	E = sin_phi1*sin_phi1;
	F = sin_phi2*sin_phi2;
	cos_phi1 = sqrt(1.0 - E);
	cos_phi2 = sqrt(1.0 - F);

	b = rho2*(1.0 - 2.0*F);
	c = rho1*(1.0 - 2.0*E);
	a = b - c;
	b += 2.0*rho1*E;
	c += 2.0*rho2*F;
	d = 2.0*(rho2*vs2*vs2 - rho1*vs1*vs1);

	tmp1 = b * cos_th1/vp1;
	tmp2 = c * cos_th2/vp2;
	E = tmp1 + tmp2;    // b * cos_th1/vp1 + c * cos_th2/vp2;
	F = b * cos_phi1/vs1 + c * cos_phi2/vs2;
	tmp3 = d * cos_th1 * cos_phi2/(vp1*vs2);
	G = a - tmp3;       // a - d * cos_th1 * cos_phi2/(vp1*vs2);
	H = a - d * cos_th2 * cos_phi1/(vp2*vs1);

	H *= (p*p);      // H <- H*p*p in two equations below

	D = E*F + G*H;  // E*F + G*H*p*p;

	if (doRps) 
	  {
		// Rps formula, Mavko p62
		R = (-2.0*(cos_th1/vp1)*( a*b + tmp2*d*cos_phi2/vs2)*p*vp1)/(vs1*D);
	  }
	else
	  {
		// Rpp formula, Mavko p62
		R = ((tmp1 - tmp2) * F - (a + tmp3) * H)/D;
	  }
	return R;
  }


  /** 
	Sample tester for Zoeppritz
  */
  public static void main(String argv[])
  {
	int i,testNo;
	double vp1=1,vp2=1,vs1=1,vs2=1,rho1=1,rho2=1;
	double rhoBar,vpBar ,vsBar ,delta_rho ,delta_vp ,delta_vs ,R_near , ratio;
	double th, th1,sinsq_th1,phiAv,tmp,p,thAv;
	double Rz,R;
	boolean showARPS=false;

	ErrorHandler EH = new ErrorHandler();
	OptionsParser options = new OptionsParser("GeophysicsUtils",EH);
	
	options.addOption("-c",null,1,"int","case","Do test case showing Zoeppritz vs approximations");
	options.addOption("-A",null,0,null,null,"Show Aki-Richards --like Rps");

	options.parseOptions(argv,true);

	testNo = 1;

	if (options.isOptionSet("-A")) showARPS=true;
	if (options.isOptionSet("-c")) 
	  {
		testNo = options.getOptionInt("-c",0);
	  }
	if (testNo==1)
	  {
		vp1=3300;
		vp2=4200;
		vs1=1700;
		vs2=2700;
		rho1=2.35;
		rho2=2.49;
	  }
	else if (testNo==2)
	  {
		vp1=3000;
		vp2=4000;
		vs1=1500;
		vs2=2000;
		rho1=2000;
		rho2=2200;	
	  }
	else if (testNo==3)
	  {
		vp1=2600;
		vp2=3000;
		vs1=1500;
		vs2=1700;
		rho1=2000;
		rho2=2200;	
	  }
	else
	  {
		EH.die_err("Illegal test case "+testNo);
	  }

	System.err.printf("Layer 1 props(vp vs rho): %10.5g %10.5g %10.5g%n",vp1,vs1,rho1);
	System.err.printf("Layer 2 props(vp vs rho): %10.5g %10.5g %10.5g%n",vp2,vs2,rho2);
	
	for(int pass=0;pass<2;pass++)
	  {
		// PP case, then PS
		boolean doPS = (pass==0);
		for (i=0;i<2;i++)
		  {
			// Zoeppritz, then approx...
			for (th=0; th<=65; th+=1.0)
			  {
				th1 = toRadians(th);  // = theta_1
				p = sin(th1)/vp1;
				sinsq_th1 = sqr(sin(th1));
				thAv = 0.5*(th1+asin(vp2*p));
				// (phi1+phi2)/2
				phiAv = (asin(vs1*p) + asin(vs2*p))/2.0;
				if (i==0)
				  {
					R = zoeppritz_Rpp_Rps(doPS,sinsq_th1,vp1,vp2,vs1,vs2,rho1,rho2);
				  }
				else
				  {
					rhoBar = 0.5*(rho2+rho1);
					vpBar = 0.5*(vp2+vp1);
					vsBar = 0.5*(vs2+vs1);
					delta_rho = rho2-rho1;
					delta_vp = vp2-vp1;
					delta_vs = vs2-vs1;
					double Dp = delta_vp/vpBar;
					double Ds = delta_vs/vsBar;
					double Dr = delta_rho/rhoBar;
					double lam = vsBar/vpBar;
					double ls=sqr(lam);
					if (!doPS)
					  {
						// PP case
						R_near = 0.5*(Dr + Dp);
						// Linearized Zoepritz equation
						ratio = Dp/2.0 - (2.0*ls*(Dr+2.0*Ds));
						R = R_near + th1*th1*ratio;
					  }
					else
					  {
						if (showARPS)
						  {
							double cc = lam*cos(thAv)*cos(phiAv);
							if (true)							  
							  {
								// everything in terms of averages..(CREWES)								
								tmp = sqr(sin(phiAv));
								R = -sin(thAv)/(2*cos(phiAv));
								R *= ((1 - 2*tmp + 2*cc)*Dr
									  -4*(tmp-cc)*Ds);
							  }
							else
							  {
								// Aki-Richards literally
								tmp = sqr(p*vsBar);
								R = -p*vpBar/(2*cos(phiAv));
								R *= ((1 - 2*tmp + 2*cc)*Dr
									  -4*(tmp-cc)*Ds);
							  }
						  }
						else
						  {
							// linear+cubic
						    tmp=Dr+2*Ds;
							R = th1*(-0.5*(Dr + 2.0*lam*tmp) 
									 + sqr(th1) * ((1.0 + lam*(8 + 9.0*lam))*Dr  +  lam*(16.0 + 24.0*lam)*Ds)/12.0);
							
						  }	
					  }				  
				  }
				System.out.printf("%8g %8g%n",th,(R>-10)?R:0);
			  }
			System.out.println("");
		  }
	  }
  }
}