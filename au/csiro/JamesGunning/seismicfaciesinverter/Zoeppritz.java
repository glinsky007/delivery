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

import static java.lang.Math.*;

public class Zoeppritz
{
  private final double sin_th1,cos_th1;

  public Zoeppritz(double th1)
  {
	sin_th1 = sin(th1);
	cos_th1 = cos(th1);
  }

 /** 
	  Zoeppritz Rpp reflection coefficient of welded interface below 2
	  isotropic layers, incident wave in 1 impinging on layer 2, from
	  Aki & Richards. Coded from Mavko et al, Rock Physics Handbook,
	  section 3.4.  Rock properties are in vp1,vp2,vs1,vs2,rho1,rho2,
	  with obvious meanings.  Incident wave has angle sin(theta_1) =
	  sin_th1.
	  Since angle th1 may be fixed in applications, users set up costh1,sinth1 in
	  constructor for speed.
  */
  public final double zoeppritz_Rpp(double vp1,double vp2,double vs1,double vs2,double rho1,double rho2)
  {
	double cos_th2;
	double sinsq_phi1;
	double sin_phi1;
	double sinsq_phi2;
	double sin_phi2;
	double cos_phi1;
	double cos_phi2;

	double a,b,c,d,D,E,F,G,H,p,Rpp;
	double tmp1,tmp2,tmp3;

	// sinsq_th1 = sqr(sin_th1);
	// cos_th1 = sqrt(1.0 - sinsq_th1);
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

	Rpp = ((tmp1 - tmp2) * F - (a + tmp3) * H)/D;

	return Rpp;
  }
}