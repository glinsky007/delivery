#include <stdio.h>
#include <stdlib.h>
#include <complex.h> 
#include <math.h>
#include <string.h>
#include <sys/time.h>
#include "filters.h"
#include "CSEMkernel.h"

/*
  C99 CSEM kernel. Forward model and Jacobian calculation for VTI
  anisotropic layered earth model, valid in point--dipole limit for
  receivers at base (z) of first layer, and dipole at
  z0<z. Computes Ex, Ey complex fields for supplied x,y, frequency
  data array, and (if requested) derivatives of these wrt
  horizontal conductivity sigma^{||} and anisotropy parameter
  chi^2, as per reference below. Thread--safe code.  Equation
  numbers in [] correspond to writeup. Round () equation numbers
  are my own notes - ignore them.  

  Reference:
  "A computational kernel for VTI anisotropic 1D CSEM inverse problems", 
  J Gunning, Oct 2010.

  Building: for standalone test binary; 
  very elementary (there are no 3rd party dependencies). Something like
  % gcc -ffast-math Filters.c CSEMkernel.c -lm -o TestCSEM

  Author, James Gunning, CSIRO, Oct, 2010, circa feast of beatification of Mary McKillop.
*/

#ifndef M_PI
#define M_PI 3.141592653589793
#endif
#define TWOPIMU0 7.895683520871487e-06    // 2 pi * (mu0 = 4 pi 1e-7)
#define ONEONTWOPI 0.15915494309189534561 // 1/2pi
#define LOG10 2.302585092994046           // log(10)
//#define THRESH 345                     // about 0.5log(DBL_MAX) for safety
#define THRESH 40                     // about 0.5log(10^16) for safety
#define DEBUG 0                       // only for debugging
 
CDOUBLE CSQR(CDOUBLE x) {return x*x;}  // would prefer this
//#define CSQR(x) ((x)*(x))             // but this compiles correctly on OSX. This works at least..
//#define CSQR(x) csq((x))

/* 
   Demo program showing how to get a forward model, also test derivatives by comparison
   to a raw forward difference method. Three demo problems shown
*/
int main(int argc, char *argv[])
{
  struct timeval tv;
  struct timezone tz;
  double told;
  double dt_timing=0;
  FINFO finfo;
  RESP resp;
  int Nl,Nf;
  MODEL_FLOAT_TYPE *thicks,*chisq,*sigh;
  int i,j,problem;
  void show_model(int Nl,MODEL_FLOAT_TYPE* thicks,MODEL_FLOAT_TYPE* sigh,MODEL_FLOAT_TYPE* an);

  // choose test problem
  problem = 2;   // (default). Choose 1,2,3
  if (argc>1)
	{
	  problem=atoi(argv[1]);
	  if ((problem<1) || (problem>3)) 
		{
		  printf("Usage: %s problem\n  where problem=1,2,3\n",argv[0]);
		  exit(1);
		}
	}
  switch (problem) 
	{
	case 1:
	  {
		// Constable Canonical-style model
		Nl=4; // # layers
		Nf=1;
		thicks = (MODEL_FLOAT_TYPE*)malloc(Nl*sizeof(MODEL_FLOAT_TYPE));
		chisq = (MODEL_FLOAT_TYPE*)malloc(Nl*sizeof(MODEL_FLOAT_TYPE)); // chi^2 in Christensen: chi_i^2 = sig_horizontal/sig_vertical  = resistivity_vertical/restivity_horizontal
		sigh = (MODEL_FLOAT_TYPE*)malloc(Nl*sizeof(MODEL_FLOAT_TYPE));  // sigma^{||} in Christensen. Horizontal conductivity, SI
	  
		thicks[0]=1000; // sea
		thicks[1]=1000.0; // water
		thicks[2]=100.0; // oil
		thicks[3]=10000; // underburden
	  
		sigh[0]=1.0/0.30; // sea
		chisq[0]=1.0;
	  
		chisq[1]=1.0;     // overburden
		sigh[1]=1.0;
	  
		chisq[2]=1.0;  // reservoir
		sigh[2]=0.01;  // 1 / 100Ohm.m
		//sigh[2]=1.0;
	  
		chisq[3]=1.0;  // underburden
		sigh[3]=1.0;

		// response points: set up acquisition and space for fields/Jacobian in resp structure 
		double Ymax,Ymin,dY;
		Ymax=12000;
		Ymin=1000;
		dY=1000;
		// allocate room for fields
		allocateResp(1+(Ymax-Ymin)/dY,Nl,&resp); // sets resp.nd = 1+(Ymax-Ymin)/dY;

		for(i=0;i<resp.nd;i++)
		  {
			double y = Ymin+dY*i; // inline offset
			resp.x[i]=0.0;        // x coordinate
			resp.y[i]=y;          // y coordinate
			resp.freq[i]=1.0;     // frequency (hz)
			resp.z0[i]=970;       // transmitter depth
		  }
		// dump picture of model
		show_model(Nl,thicks,sigh,chisq);
		break;
	  }
	case 2:
	  {
		// 3-layer model, oblique azimuth  (45degrees), to test both Ex & Ey fields
		Nl=3; // # layers
		Nf=1;
		thicks = (MODEL_FLOAT_TYPE*)malloc(Nl*sizeof(MODEL_FLOAT_TYPE));
		chisq = (MODEL_FLOAT_TYPE*)malloc(Nl*sizeof(MODEL_FLOAT_TYPE));
		sigh = (MODEL_FLOAT_TYPE*)malloc(Nl*sizeof(MODEL_FLOAT_TYPE));  // sigma^{||} in Niels
	  
		thicks[0]=1000; // sea
		thicks[1]=200.0; // rock1
		thicks[2]=200.0; // rock2

		sigh[0]=1.0/0.30; // sea
		//sigh[0]=1.0; // rock
		chisq[0]=1.0;
	  
		chisq[1]=1.0;     // rock1 
		sigh[1]=2.0;

		chisq[2]=1.0;     // rock2
		sigh[2]=1.0/1.5;  // log10(1.5)=0.17609126

		// response points 
		double Rmax,Rmin,dR;
		Rmax=12000;
		Rmin=1000;
		dR=1000;
		resp.nd = 1+(Rmax-Rmin)/dR;
		allocateResp(resp.nd,Nl,&resp);
		double az = M_PI/4.0;  // 45 degrees
		double cosaz=cos(az);
		double sinaz=sin(az);

		for(i=0;i<resp.nd;i++)
		  {
			double y = (Rmin+dR*i); // inline offset
			resp.x[i]=y*sinaz;
			resp.y[i]=y*cosaz;   
			resp.freq[i]=1.0;
			resp.z0[i]=970; // xmitter depth
		  }
		// dump picture of model
		show_model(Nl,thicks,sigh,chisq);
		break;
	  }
	case 3:
	  {
		// Complex model, about 30 layers
		// about 20ms / datum for this model (incl Jac.)...
		Nl=30; // # subsea layers
		Nf=1;  // perf. indep of # freqs
		thicks = (MODEL_FLOAT_TYPE*)malloc(Nl*sizeof(MODEL_FLOAT_TYPE));
		chisq = (MODEL_FLOAT_TYPE*)malloc(Nl*sizeof(MODEL_FLOAT_TYPE));
		sigh = (MODEL_FLOAT_TYPE*)malloc(Nl*sizeof(MODEL_FLOAT_TYPE));  // sigma^{||} in Niels
		thicks[0]=1000; // sea
		sigh[0]=1.0/0.30; // sea
		chisq[0]=1.0;
		for(i=1;i<Nl;i++)
		  {
			thicks[i]=100;
			chisq[i]=1.0;
			sigh[i]=1.0+0.01*i;
		  }
		double Ymax=20000;
		double Ymin=1000;
		// 30 resp points
		allocateResp(30,Nl,&resp);

		for(i=0;i<resp.nd;i++)
		  {
			double y = Ymin+i*(Ymax-Ymin)/(resp.nd-1); // inline offset
			resp.x[i]=0.0;
			resp.y[i]=y;   
			resp.freq[i]=1.0;
			resp.z0[i]=970; // xmitter depth
		  }
		show_model(Nl,thicks,sigh,chisq);
		break;
	  }
	}

  // Setup fast Hankel filters
  set_filt(&finfo,"kk_ht_201"); // fk_ht_241, kk_ht_201  
  
  // Show timing
  // (1) just forward
  j=1;
  gettimeofday(&tv,&tz);
  told=(tv.tv_sec*1e6 + tv.tv_usec);
  for(i=0;i<j;i++) compute(Nl,Nf,thicks,sigh,chisq,0,&finfo,&resp);
  gettimeofday(&tv,&tz);
  dt_timing = (double)((tv.tv_sec*1e6+tv.tv_usec) - told);  
  fprintf(stderr,"Fwd model, time per data pt = %g mS\n",1e-3*dt_timing/(resp.nd*j));  

  // (2) with Jacobian
  gettimeofday(&tv,&tz);
  told=(tv.tv_sec*1e6 + tv.tv_usec);
  for(i=0;i<j;i++) compute(Nl,Nf,thicks,sigh,chisq,1,&finfo,&resp);
  gettimeofday(&tv,&tz);
  dt_timing = (double)((tv.tv_sec*1e6+tv.tv_usec) - told);  
  fprintf(stderr,"Fwd model+Jac, time per data pt = %g mS\n",1e-3*dt_timing/(resp.nd*j));  

  // Show representative outputs
  printf("x y re(Ey) im(Ey) |Ey| Re(Ex) Im(Ex) |Ex|\n");
  for (i=0;i<resp.nd;i++)
	{
	  printf ("%15.8g %15.8g %15.8g %15.8g %15.8g %15.8g %15.8g %15.8g\n",resp.x[i], resp.y[i],
			  creal(resp.Ey[i]),cimag(resp.Ey[i]),cabs(resp.Ey[i]),
			  creal(resp.Ex[i]),cimag(resp.Ex[i]),cabs(resp.Ex[i]));
	}
  
  printf("x y re(Erho) im(Erho) |Erho| Re(Ephi) Im(Ephi) |Ephi|\n");
  for (i=0;i<resp.nd;i++)
	{
	  double sinaz,cosaz,az = atan2(resp.x[i],resp.y[i]);
	  sinaz=sin(az); cosaz=cos(az);
	  CDOUBLE Erho = resp.Ey[i]*cosaz + resp.Ex[i]*sinaz;
	  CDOUBLE Ephi = -resp.Ey[i]*sinaz + resp.Ex[i]*cosaz;
	  printf ("%15.8g %15.8g %15.8g %15.8g %15.8g %15.8g %15.8g %15.8g\n",resp.x[i], resp.y[i],
			  creal(Erho),cimag(Erho),cabs(Erho),
			  creal(Ephi),cimag(Ephi),cabs(Ephi));
	}

  // Test of Jacobean via explicit Finite diffs
  {
	FILE *fp;
	fprintf(stderr,"Starting finite differences derivative check...\n");
	fp = fopen("DerivativesTest_CSEMkernel.txt","w");

	// Take copy of response derivatives
	CDOUBLE *Ey_base = (CDOUBLE*)malloc(resp.nd*sizeof(CDOUBLE));
	CDOUBLE *Ex_base = (CDOUBLE*)malloc(resp.nd*sizeof(CDOUBLE));
	CDOUBLE** DEyDsigh = dcmatrix(resp.nd,Nl);
	CDOUBLE** DEyDan = dcmatrix(resp.nd,Nl);
	CDOUBLE** DExDsigh = dcmatrix(resp.nd,Nl);
	CDOUBLE** DExDan = dcmatrix(resp.nd,Nl);
	CDOUBLE Fy,Fx;
	for(i=0;i<resp.nd;i++) 
	  {
		Ey_base[i] = resp.Ey[i]; 
		Ex_base[i] = resp.Ex[i]; 
	  }
	for(j=0; j<resp.nd;j++)
	  {
		for(i=0;i<Nl;i++)
		  {
			DEyDsigh[j][i] = resp.DEyDsigh[j][i];
			DEyDan[j][i] = resp.DEyDan[j][i];
			DExDsigh[j][i] = resp.DExDsigh[j][i];
			DExDan[j][i] = resp.DExDan[j][i];
		  }
	  }

	// compare these to derivatives obtained using fwd differences
	double p_old,EPS=1e-5;
	// sigh elements
	fprintf(fp,"#sigma_h\n");
	fprintf(fp,"#j_data i_layer Re(DEyDsigh)_FD Re(DEyDsigh) Im(DEyDsigh)_FD Im(DEyDsigh) "
			"Re(DExDsigh)_FD Re(DExDsigh) Im(DExDsigh)_FD Im(DExDsigh)\n");
	for(i=0;i<Nl;i++)
	  {
		p_old = sigh[i];
		sigh[i] *= (1.0+EPS);
		// Fwd difference
		compute(Nl,Nf,thicks,sigh,chisq,0,&finfo,&resp);
		for(j=0; j<resp.nd;j++)
		  {
			Fy = (resp.Ey[j] - Ey_base[j])/(sigh[i]-p_old);
			Fx = (resp.Ex[j] - Ex_base[j])/(sigh[i]-p_old);
			fprintf (fp,"%d %d %15.8g %15.8g %15.8g %15.8g %15.8g %15.8g %15.8g %15.8g\n",
					 j,i,creal(Fy),creal(DEyDsigh[j][i]), cimag(Fy),cimag(DEyDsigh[j][i]),
					 creal(Fx),creal(DExDsigh[j][i]), cimag(Fx),cimag(DExDsigh[j][i]));
		  } 
		// restore
		sigh[i] = p_old;
	  }
	// anisotropy chisq[i] = chi_i^2 = sigh[i]/sigv[i]  
	fprintf(fp,"#anisotropy\n");
	fprintf(fp,"#j_data i_layer Re(DEyDsigh)_FD Re(DEyDsigh) Im(DEyDsigh)_FD Im(DEyDsigh) "
			"Re(DExDsigh)_FD Re(DExDsigh) Im(DExDsigh)_FD Im(DExDsigh)\n");
	for(i=0;i<Nl;i++)
	  {
		p_old = chisq[i];
		chisq[i] *= (1.0+EPS);
		// Fwd difference
		compute(Nl,Nf,thicks,sigh,chisq,0,&finfo,&resp);
		for(j=0; j<resp.nd;j++)
		  {
			Fy = (resp.Ey[j] - Ey_base[j])/(chisq[i]-p_old);
			Fx = (resp.Ex[j] - Ex_base[j])/(chisq[i]-p_old);
			fprintf(fp,"%d %d %15.8g %15.8g %15.8g %15.8g %15.8g %15.8g %15.8g %15.8g\n",
								  j,i,creal(Fy),creal(DEyDan[j][i]), cimag(Fy),cimag(DEyDan[j][i]),
								  creal(Fx),creal(DExDan[j][i]), cimag(Fx),cimag(DExDan[j][i]));
		  }
		// restore
		chisq[i] = p_old;
	  }
	fclose(fp);
	fprintf(stderr,"Wrote DerivativesTest_CSEMkernel.txt\n");
	free(Ey_base);
	free(Ex_base);
	free_dcmatrix(DEyDsigh);
	free_dcmatrix(DEyDan);
	free_dcmatrix(DExDsigh);
	free_dcmatrix(DExDan);
  } // Jacobian test

  // free memory associated with model & response  
  free(thicks); 
  free(chisq);
  free(sigh);
  freeResp(&resp);
  return 0;
}


/* 
   Main computational kernel as per writeup. See main() for example invocation
   Nl = # layers below air (z>0)
   Nf = # frequencies
   thicks[0...Nl-1] = thickness array
   sigh[0...Nl-1] = horizontal conductivity array
   chisq[0...Nl-1] = inverse anisotropy array chi_i^2 = sig_horizontal_i/sig_vertical_i
   getJac = 0,1:   compute Jacobian
   finfo = ptr to pre-setup Hankel transform filter arrays (use set_filt() to initialise to desired choice)
   resp = ptr to array to hold computed fields and Jacobian (if requested) 
          in acquisition contained therein. See main() for examples of setting up resp.
*/
void compute(int Nl,int Nf,MODEL_FLOAT_TYPE *thicks,MODEL_FLOAT_TYPE *sigh,MODEL_FLOAT_TYPE *chisq,int getJac,FINFO *finfo,RESP *resp)
{
  int i,j,k,i_d,size,i_last;
  int ndhtfc;
  double *base,*htj0,*htj1;
  CDOUBLE *alpha,*alphaT,*beta,*gamma,*theta,*psi,*exp2a,*exp2aT;
  CDOUBLE i_omega_mu0,tmp,tmp0,tmp1,tmp2,tmp3,tmpM,tmpM0,coeff,coeff2,sumEy1TE,sumEy2TE,fE,fMhat,EyTE,EyTM,ExTE,ExTM;
  CDOUBLE sumEy1TM,sumEy2TM;
  double lam,lamsq,rho,x,y,z,z0,f1,f2,f3,f4;

  // for derivatives
  CDOUBLE *sumEy1TE_D,*sumEy2TE_D,*sumEy1TM_D,*sumEy2TM_D,*sumEy1TM_Dan,*sumEy2TM_Dan;

  base = finfo->base;
  ndhtfc = finfo->ndhtfc;
  htj0 = finfo->htj0;
  htj1 = finfo->htj1;

  size = Nl*sizeof( CDOUBLE);
  alpha = (CDOUBLE*)malloc(size);
  alphaT = (CDOUBLE*)malloc(size);
  beta = (CDOUBLE*)malloc(size);
  theta = (CDOUBLE*)malloc(size);
  gamma = (CDOUBLE*)malloc(size);
  psi = (CDOUBLE*)malloc(size);
  exp2a = (CDOUBLE*)malloc(size);
  exp2aT = (CDOUBLE*)malloc(size);

  if (getJac)
	{
	  sumEy1TE_D = (CDOUBLE*)malloc(size);
	  sumEy2TE_D = (CDOUBLE*)malloc(size);
	  sumEy1TM_D = (CDOUBLE*)malloc(size);
	  sumEy2TM_D = (CDOUBLE*)malloc(size);
	  sumEy1TM_Dan = (CDOUBLE*)malloc(size);
	  sumEy2TM_Dan = (CDOUBLE*)malloc(size);
	}
  i_last=Nl-1; // zero-offset last index
  coeff2 = ONEONTWOPI; // 1.0/(2.0*M_PI);
  for (i_d=0; i_d < resp->nd; i_d++)
	{
	  i_omega_mu0 = I * TWOPIMU0 * resp->freq[i_d];
	  coeff = i_omega_mu0/(2.0*M_PI);
	  z = thicks[0]-0.01; // receiver pt base of sea-layer
	  z0 = resp->z0[i_d]; // transmitter depth
	  x = resp->x[i_d];
	  y = resp->y[i_d];
	  rho = sqrt(x*x+y*y);
	  f1 = y*y/(rho*rho);
	  f2 = (1.0 - 2.0*f1)/rho;
	  f3 = x*y/(rho*rho);
	  f4 = -2.0*f3/rho;
	  sumEy1TE = sumEy2TE = 0;
	  sumEy1TM = sumEy2TM = 0;
	  if (getJac)
		{
		  memset(sumEy1TE_D,0,size);
		  memset(sumEy2TE_D,0,size);
		  memset(sumEy1TM_D,0,size);
		  memset(sumEy2TM_D,0,size);
		  memset(sumEy1TM_Dan,0,size);
		  memset(sumEy2TM_Dan,0,size);
		}

	  for (j=0; j<ndhtfc; j++)
		{
		  lam = base[j]/rho; 
		  lamsq = lam*lam;   
		  // setups
		  for (i=i_last; i>=0; i--) 
			{
			  // TE
			  alpha[i] = csqrt(lamsq + i_omega_mu0*sigh[i]);
			  exp2a[i] = cexp_w(-2.0*alpha[i]*thicks[i]);
			  // TM
			  alphaT[i] = csqrt(lamsq * chisq[i] + i_omega_mu0*sigh[i]);
			  exp2aT[i] = cexp_w(-2.0*alphaT[i]*thicks[i]);
			}
		  // beta calculation
		  for (i=Nl-2;i>=0;i--) 
			{
			  theta[i+1] = (alpha[i]-alpha[i+1])/(alpha[i]+alpha[i+1]);
			}
		  theta[0] = -i_omega_mu0*sigh[0]/(CSQR(lam+alpha[0]));
		  beta[i_last]=0;
		  for (i=Nl-2;i>=0;i--)
			{
			  beta[i] = exp2a[i]*(beta[i+1]+theta[i+1])/(1.0+beta[i+1]*theta[i+1]);
			}
		  // gamma calculation
		  for (i=Nl-2;i>=0;i--)
			{
			  tmp = sigh[i+1]/sigh[i];
			  tmp0 = alphaT[i+1]/alphaT[i];
			  psi[i+1] = (tmp-tmp0)/(tmp+tmp0);
			}  // don't need psi[0]
		  gamma[i_last]=0.0;
		  for (i=Nl-2;i>=0;i--)
			{
			  gamma[i] = exp2aT[i]*(gamma[i+1] + psi[i+1])/(1.0 + gamma[i+1]*psi[i+1]);
			}

		  // now assemble HT:
		  if ((creall(alpha[0])*z) > 700) continue;

		  // TE part
		  tmp = cexp_w(alpha[0]*z);
		  tmp0 = cexp_w(alpha[0]*z0);
		  tmp1 = (tmp0-theta[0]/tmp0);
		  tmp2 = (beta[0]*tmp + 1.0/tmp);
		  tmp3 = (1.0+theta[0]*beta[0]);
		  fE = tmp2*tmp1/(alpha[0]*tmp3); // [11]
		  sumEy1TE += fE * lam * htj0[j];
		  sumEy2TE += fE * htj1[j];

#if DEBUG
		  if (isnan(creall(fE)))
			{
			  printf("NAN BUG 1! Fixme!\n");exit(0);
			}
#endif
		  // TM part 
		  tmpM = cexp_w(alphaT[0]*z);
		  tmpM0 = cexp_w(alphaT[0]*z0);
		  fMhat = (alphaT[0]/sigh[0])*(gamma[0]*tmpM-1.0/tmpM)*(tmpM0+1.0/tmpM0)/(1.0+gamma[0]);  // [6]
		  sumEy1TM += fMhat * lam * htj0[j];
		  sumEy2TM += fMhat * htj1[j];
#if DEBUG
		  if (isnan(fMhat))  
			{
			  printf("NAN BUG 2! Fixme!\n");exit(0);
			}
#endif

		  if (getJac)
			{
			  CDOUBLE tmp4,tmp5;
			  {
				// TE mode
				CDOUBLE dfEdalpha1, dfEdtheta1,dfEdbeta1;
				CDOUBLE dbeta1_dbetai, dbeta1_dbetaim1,dbetai_dalphai,dbetai_dthetaip1, dbetaim1_dthetai;
				CDOUBLE dalpha1_dsigi, dtheta1_dsigi, dbeta1_dsigi, dthetai_dalphai,dthetaip1_dalphai,dalphai_dsigi, dfEdsigi;
				
				dfEdalpha1 = -fE/alpha[0] + (z*(beta[0]*tmp-1.0/tmp)*tmp1+z0*tmp2*(tmp0+theta[0]/tmp0))/(alpha[0]*tmp3);
				dfEdtheta1 = (tmp2/alpha[0])*(-tmp3/tmp0 - beta[0]*tmp1)/(tmp3*tmp3);
				// dfEdbeta1 = (tmp1/alpha[0])*(tmp-theta[0]/tmp)/CSQR(tmp3);           // correct
				dfEdbeta1 = (1.0/alpha[0])*(tmp-theta[0]/tmp)/CSQR(tmp3);               // omitting factor of tmp1

				
				// These two fixed terms contribute only for (i==0)...(see below)!
				dalpha1_dsigi = 0.5*i_omega_mu0/alpha[0];                                // (6)-[18]
				dtheta1_dsigi = -i_omega_mu0*lam/(alpha[0]*CSQR(lam+alpha[0]));          // (7)-[19]


				dbeta1_dbetai = dbeta1_dbetaim1 = 1.0;
				for (i=0; i<Nl; i++)
				  {
					dbetai_dalphai = -2.0*thicks[i]*beta[i];                            // (11)-[23]
					if (i != i_last)
					  {
						tmp4 = 1.0+beta[i+1]*theta[i+1];
						dbetai_dthetaip1 = exp2a[i]*(1.0-CSQR(beta[i+1]))/CSQR(tmp4);    // (12)-[24]
						dthetaip1_dalphai = 2.0*alpha[i+1]/CSQR(alpha[i+1]+alpha[i]);   // (13)-[25]
					  }
					else 
					  {
						dbetai_dthetaip1 = dthetaip1_dalphai = 0;
					  }
					dalphai_dsigi = 0.5*i_omega_mu0/alpha[i];                           // (17)-[27]

					dbeta1_dsigi = (dbetai_dalphai + dthetaip1_dalphai * dbetai_dthetaip1)*dbeta1_dbetai;  // first 2 terms inside (8b)
					
					if (i!=0) 
					  {
						dthetai_dalphai = -2.0*alpha[i-1]/CSQR(alpha[i-1]+alpha[i]);    // (14)-[26]
						dbeta1_dsigi +=  dthetai_dalphai * dbetaim1_dthetai * dbeta1_dbetaim1; 
					  }
					dbeta1_dsigi *= dalphai_dsigi;                                       // finish off (8b)-[20]
				  
					dfEdsigi = dfEdbeta1 * dbeta1_dsigi;                                         // (2),-[14] last term
					dfEdsigi *= tmp1;                                                            // (2),-[14] restoring tmp1 factor from dfEdbeta1
					if (i==0) dfEdsigi += dfEdalpha1*dalpha1_dsigi + dfEdtheta1 * dtheta1_dsigi; // (2)-[14] terms 1 & 2
					// accumulate
					sumEy1TE_D[i] += dfEdsigi * lam * htj0[j];
					sumEy2TE_D[i] += dfEdsigi * htj1[j];

					
					// store last members in recursion
					dbeta1_dbetaim1 = dbeta1_dbetai;
					dbetaim1_dthetai = dbetai_dthetaip1;
					// recurse for dbeta1_dbetai
					if (i != i_last)
					  {
						dbeta1_dbetai *= (exp2a[i]-beta[i]*theta[i+1])/tmp4;            // recursion (10)-[22] & eqn (9)-[21] 
					  }
				  }
			  }
			  
			  // TM mode
			  {
				CDOUBLE dgamma1_dgammaim1, dgamma1_dgammai,S,Sp,A,Ap, dfMhat_dalpha1, dfMhat_dgamma1;
				CDOUBLE dgammaim1_dpsii, dgammai_dpsiip1,dpsiip1_dsigi,dpsiip1_dalphai,dpsii_dalphai,dpsii_dsigi;
				CDOUBLE dgammai_dalphai, dfMhat_dpsiip1, dfMhat_dpsii, dfMhat_dalphai, dfMhat_dchsqi, dfMhat_dsigi;

				// Equation (32), with factor tmpM0 = e^{alpha_1 z_0)} removed & restored later to manage overflow
				// dfMhat_dgamma1 = (alphaT[0]/sigh[0])*(tmpM0+1.0/tmpM0)*(tmpM+1.0/tmpM)/CSQR(1.0+gamma[0]);     // (32)-[45],
				if (z0*creal(alpha[0]) < THRESH)  // protects overflow in CSQR(tmpM0)
				  {
					dfMhat_dgamma1 = (alphaT[0]/sigh[0])*(1.0+1.0/CSQR(tmpM0))*(tmpM+1.0/tmpM)/CSQR(1.0+gamma[0]);  // (32)-[45], except for factor of tmpM0 
					// this contributes only for m=1 (divided by tmpM0 for anti-overflow)
					dfMhat_dalpha1 = fMhat/(alphaT[0]*tmpM0) + (alphaT[0]/(sigh[0]*(1.0+gamma[0]))) * 
					  (z0*(gamma[0]*tmpM-1.0/tmpM)*(1.0-1.0/CSQR(tmpM0)) + z*(gamma[0]*tmpM+1.0/tmpM)*(1.0+1.0/CSQR(tmpM0)));  // (20d)-[31], /tmpM0
				  }
				else
				  {
					dfMhat_dgamma1 = (alphaT[0]/sigh[0])*(tmpM+1.0/tmpM)/CSQR(1.0+gamma[0]); // (32)-[45], except for factor of tmpM0, avoids underflow 
					// this contributes only for m=1 (divided by tmpM0 for anti-overflow)
					dfMhat_dalpha1 = fMhat/(alphaT[0]*tmpM0) + (alphaT[0]/(sigh[0]*(1.0+gamma[0]))) * 
					  (z0*(gamma[0]*tmpM-1.0/tmpM) + z*(gamma[0]*tmpM+1.0/tmpM));            // (20d)-[31], /tmpM0
				  }

				dgamma1_dgammai = dgamma1_dgammaim1 = 1.0;
				dgammaim1_dpsii=0;                                                                           // delayed version of (26)-[39]
				for (i=0; i<Nl; i++)
				  {
					if (i != i_last)
					  {
						tmp4 = CSQR(1.0 + psi[i+1]*gamma[i+1]);
						dgammai_dpsiip1 = exp2aT[i]*(1.0-CSQR(gamma[i+1]))/tmp4;                            // (26)-[39]
						S = sigh[i+1]/sigh[i];            // S
						A = alphaT[i+1]/alphaT[i];        // A
						tmp5 = 2.0*A*S/CSQR(S+A);  
						dpsiip1_dalphai = tmp5/alphaT[i]; //   2.0*S*A/(alphaT[i]*(S+A)^2);                 // (27)-[40]
						dpsiip1_dsigi = -tmp5/sigh[i];    //   -2.0*S*A/(sigh[i]*(S+A)^2);                  // (28)-[41]
					  } 
					else
					  {
						dpsiip1_dalphai = dpsiip1_dsigi = 0;
					  }
					if (i!=0)
					  {
						tmp5 = 2.0/CSQR(Sp+Ap);           // 2.0/(Sp+Ap)^2
						dpsii_dalphai = -tmp5*Sp/alphaT[i-1];                                // (29)-[42]
						dpsii_dsigi = tmp5*Ap/sigh[i-1];                                     // (30)-[43]
					  }
					else 
					  {
						dpsii_dalphai = dpsii_dsigi = 0;
					  }
					dgammai_dalphai = -2.0*thicks[i]*gamma[i];                                // (31)-[44]

					// Accumulate
					dfMhat_dpsiip1 = dgammai_dpsiip1 * dgamma1_dgammai * dfMhat_dgamma1;      // (21)-[32]  /tmpM0
					// dfMhat_dpsiip1 *= tmpM0; // restore overflow factor
					dfMhat_dpsii = dgammaim1_dpsii * dgamma1_dgammaim1 * dfMhat_dgamma1;      // (22)-[33]  /tmpM0
					// dfMhat_dpsii *= tmpM0; // restore overflow factor
					dfMhat_dalphai = dfMhat_dgamma1 * (dgamma1_dgammaim1*dgammaim1_dpsii*dpsii_dalphai
													   + dgamma1_dgammai*(dgammai_dalphai + dgammai_dpsiip1 * dpsiip1_dalphai)); //(20)-[30]
					if (i==0) dfMhat_dalphai += dfMhat_dalpha1;                               // (20d)-[31] /tmpM0
					// dfMhat_dalphai *= tmpM0; // restore overflow factor
					dfMhat_dchsqi = (0.5*lamsq/alphaT[i]) * dfMhat_dalphai;                   // (19)-[28] & (23)-[34]
					dfMhat_dchsqi *= tmpM0; // restore overflow factor
					dfMhat_dsigi = dpsiip1_dsigi*dfMhat_dpsiip1 + dpsii_dsigi * dfMhat_dpsii + 
					  (0.5*i_omega_mu0/alphaT[i]) * dfMhat_dalphai;                 // (18)-[39] & (23b)-[35] 
					dfMhat_dsigi *= tmpM0; // restore overflow factor

					// account for extra sigma[0] in denominator of fMhat
					if (i==0) dfMhat_dsigi -= fMhat/sigh[0];                        // (18d)-[36]

					// sigma derivatives 
					sumEy1TM_D[i] += dfMhat_dsigi * lam * htj0[j];
					sumEy2TM_D[i] += dfMhat_dsigi * htj1[j];
					
					// anisotropy derivatives 
					sumEy1TM_Dan[i] += dfMhat_dchsqi * lam * htj0[j];
					sumEy2TM_Dan[i] += dfMhat_dchsqi * htj1[j];

					// store last members in recursion					
					Ap=A;
					Sp=S;
					dgamma1_dgammaim1 = dgamma1_dgammai;
					dgammaim1_dpsii = dgammai_dpsiip1;

					// do recursion
					if (i != i_last) dgamma1_dgammai *= exp2aT[i]*(1-CSQR(psi[i+1]))/tmp4; // (24)-[37] and (25)-[38]
				  }
			  } // TMmode
			} // getJac
		}
	  
	  // norm factors from definition of FHT
	  sumEy1TE/=rho;
	  sumEy2TE/=rho;
	  sumEy1TM/=rho;
	  sumEy2TM/=rho;

	  // Ex fields; shares same Hankel transforms as Ey
	  ExTE = coeff*(f3*sumEy1TE + f4*sumEy2TE);
	  ExTM = coeff2*(f3*sumEy1TM + f4*sumEy2TM);
	


	  // Ey fields
	  // sum TE
	  EyTE = coeff*((f1-1.0)*sumEy1TE + f2 * sumEy2TE);
	
	  // sum TM
	  EyTM = coeff2*(f1 * sumEy1TM + f2 * sumEy2TM);

	  // Now stuff into response
	  // All above is for half-dipole-length 1, so normalise by dipole length 2a=2:
	  //printf("11 EyTE =%Lg %Lg\n",creall(EyTE),cimagl(EyTE));

	  // Useful macros for separately debugging TE, TM modes
#define USETE 1
#define USETM 1
	  resp->Ey[i_d] = 0;
	  resp->Ex[i_d] =0;
#if USETE
	  resp->Ey[i_d] = EyTE;
	  resp->Ex[i_d] = ExTE;
#endif
#if USETM
	  resp->Ey[i_d] += EyTM;
	  resp->Ex[i_d] += ExTM; 
#endif
	  resp->Ey[i_d] *= 0.5;
	  resp->Ex[i_d] *= 0.5;
	  // resp->Ey[i_d] = 0.5*(EyTE + EyTM);

	  if (getJac)
		{
		  // stuff in derivatives. Absorb all above factors, plus rho for FHT
		  double dtmp = 0.5/rho;
		  for(k=0;k<Nl;k++)
			{
			  resp->DEyDsigh[i_d][k]=0;
			  resp->DEyDan[i_d][k]=0;
			  resp->DExDsigh[i_d][k]=0;
			  resp->DExDan[i_d][k]=0;
#if USETE
			  resp->DEyDsigh[i_d][k] = coeff*((f1-1.0)*sumEy1TE_D[k]+f2*sumEy2TE_D[k]);
			  resp->DExDsigh[i_d][k] = coeff*(f3*sumEy1TE_D[k]+f4*sumEy2TE_D[k]);
#endif
#if USETM
			  resp->DEyDsigh[i_d][k] +=	coeff2*(f1*sumEy1TM_D[k] + f2*sumEy2TM_D[k]);
			  resp->DEyDan[i_d][k] += coeff2*(f1*sumEy1TM_Dan[k] + f2*sumEy2TM_Dan[k]);
			  resp->DExDsigh[i_d][k] +=	coeff2*(f3*sumEy1TM_D[k] + f4*sumEy2TM_D[k]);
			  resp->DExDan[i_d][k] += coeff2*(f3*sumEy1TM_Dan[k] + f4*sumEy2TM_Dan[k]);
#endif
			  resp->DEyDsigh[i_d][k] *= dtmp;
			  resp->DEyDan[i_d][k] *= dtmp;
			  resp->DExDsigh[i_d][k] *= dtmp;
			  resp->DExDan[i_d][k] *= dtmp;
			}
		}
	}
#undef USETE
#undef USETM

  // clean up
  free(alpha); 
  free(alphaT);
  free(beta);
  free(theta);
  free(gamma);
  free(psi);
  free(exp2a);
  free(exp2aT);

  if (getJac)
	{
	  free(sumEy1TE_D);
	  free(sumEy2TE_D);
	  free(sumEy1TM_D);
	  free(sumEy2TM_D);
	  free(sumEy1TM_Dan);
	  free(sumEy2TM_Dan);
	}
}

// stderr print of model structure
void show_model(int Nl,MODEL_FLOAT_TYPE* thicks,MODEL_FLOAT_TYPE* sigh,MODEL_FLOAT_TYPE* chisq)
{
  int i;
  fprintf(stderr,"Effective Occam-like model file\n");   
  fprintf(stderr,"NUM LAYERS:       %d\n",Nl);
  fprintf(stderr,"THICKNESS  RESISTIVITY  ANISOTROPY PENALTY PREJUDICE PENALTY\n");
  for(i=0;i<Nl;i++)
	{
	  fprintf(stderr,"%-12.4g %-12.4g %-12.4g 0 0 0\n",thicks[i],1/sigh[i],chisq[i]);
	}
}

// Finite difference attempt at Jacobean matrix. Fwd model tested OK, no tests as yet for Jacobian
// Old, obsolete, not used
#define D_EPS 1e-5
#define OPEPS (1.0+D_EPS)
void computeFD(int Nl,int Nf,double *thicks,double *sigh,double *chisq,int getJac,FINFO *finfo,RESP *resp)
{
  int i,j,k,i_d,size;
  int ndhtfc;
  double *base,*htj0,*htj1;
  CDOUBLE *alpha,*alphaT,*beta,*gamma,*theta,*psi,*exp2a,*exp2aT;
  CDOUBLE i_omega_mu0,tmp,tmp0,coeff,coeff2,sumEy1TE,sumEy2TE,fE,fM,EyTE,EyTM;
  CDOUBLE sumEy1TM,sumEy2TM;
  double lam,lamsq,rho,x,y,z,z0,f1,f2;

  // for derivatives
  CDOUBLE *alpha_D,*alphaT_D,*beta_D,*gamma_D,*theta_D,*psi_D,*exp2a_D,*exp2aT_D;
  CDOUBLE *sumEy1TE_D,*sumEy2TE_D,*sumEy1TM_D,*sumEy2TM_D;
  CDOUBLE alpha_tmp,exp2a_tmp,exp2aT_tmp,fE_D,fM_D;
  double sigh_tmp;

  base = finfo->base;
  ndhtfc = finfo->ndhtfc;
  htj0 = finfo->htj0;
  htj1 = finfo->htj1;

  size = Nl*sizeof( CDOUBLE);
  alpha = (CDOUBLE*)malloc(size);
  alphaT = (CDOUBLE*)malloc(size);
  beta = (CDOUBLE*)malloc(size);
  theta = (CDOUBLE*)malloc(size);
  gamma = (CDOUBLE*)malloc(size);
  psi = (CDOUBLE*)malloc(size);
  exp2a = (CDOUBLE*)malloc(size);
  exp2aT = (CDOUBLE*)malloc(size);

  if (getJac)
	{
	  alpha_D = (CDOUBLE*)malloc(size);
	  alphaT_D = (CDOUBLE*)malloc(size);
	  beta_D = (CDOUBLE*)malloc(size);
	  theta_D = (CDOUBLE*)malloc(size);
	  gamma_D = (CDOUBLE*)malloc(size);
	  psi_D = (CDOUBLE*)malloc(size);
	  exp2a_D = (CDOUBLE*)malloc(size);
	  exp2aT_D = (CDOUBLE*)malloc(size);
	  sumEy1TE_D = (CDOUBLE*)malloc(size);
	  sumEy2TE_D = (CDOUBLE*)malloc(size);
	  sumEy1TM_D = (CDOUBLE*)malloc(size);
	  sumEy2TM_D = (CDOUBLE*)malloc(size);
	}

  for (i_d=0; i_d < resp->nd; i_d++)
	{
	  i_omega_mu0 = I * TWOPIMU0 * resp->freq[i_d];
	  coeff = i_omega_mu0/(2.0*M_PI);
	  coeff2 = 1.0/(2.0*M_PI*sigh[0]);
	  z = thicks[0]-0.01; // receiver pt base of sea-layer
	  z0 = resp->z0[i_d]; // transmitter depth
	  x = resp->x[i_d];
	  y = resp->y[i_d];
	  rho = sqrt(x*x+y*y);
	  f1 = y*y/(rho*rho);
	  f2 = (1.0 - 2.0*f1)/rho;
	  sumEy1TE = sumEy2TE = 0;
	  sumEy1TM = sumEy2TM = 0;
	  if (getJac)
		{
		  memset(sumEy1TE_D,0,size);
		  memset(sumEy2TE_D,0,size);
		  memset(sumEy1TM_D,0,size);
		  memset(sumEy2TM_D,0,size);
		}
	  for (j=0; j<ndhtfc; j++)
		{
		  lam = base[j]/rho; 
		  lamsq = lam*lam;   
		  // setups
		  for(i=Nl-1; i>=0; i--) 
			{
			  // TE
			  alpha[i] = csqrt(lamsq + i_omega_mu0*sigh[i]);
			  exp2a[i] = cexp_w(-2.0*alpha[i]*thicks[i]);
			  // TM
			  alphaT[i] = csqrt(lamsq * chisq[i] + i_omega_mu0*sigh[i]);
			  exp2aT[i] = cexp_w(-2.0*alphaT[i]*thicks[i]);
			}
		  // beta calculation
		  for(i=Nl-2;i>=0;i--) 
			{
			  theta[i+1] = (alpha[i]-alpha[i+1])/(alpha[i]+alpha[i+1]);
			}
		  theta[0] = -i_omega_mu0*sigh[0]/((lam+alpha[0])*(lam+alpha[0]));
		  beta[Nl-1]=0;
		  for (i=Nl-2;i>=0;i--)
			{
			  beta[i] = exp2a[i]*(beta[i+1]+theta[i+1])/(1.0+beta[i+1]*theta[i+1]);
			}
		  // gamma calculation
		  for(i=Nl-2;i>=0;i--)
			{
			  tmp = sigh[i+1]/sigh[i];
			  tmp0 = alphaT[i+1]/alphaT[i];
			  psi[i+1] = (tmp-tmp0)/(tmp+tmp0);
			}  // don't need psi[0]
		  gamma[Nl-1]=0.0;
		  for (i=Nl-2;i>=0;i--)
			{
			  gamma[i] = exp2aT[i]*(gamma[i+1] + psi[i+1])/(1.0 + gamma[i+1]*psi[i+1]);
			}
		  if (getJac)
			{
			  // setups
			  for(i=Nl-1; i>=0; i--) 
				{
				  sigh_tmp = sigh[i]*OPEPS;
				  // TE
				  alpha_D[i] = csqrt(lamsq + i_omega_mu0*sigh_tmp);
				  exp2a_D[i] = cexp_w(-2.0*alpha_D[i]*thicks[i]);
				  // TM
				  alphaT_D[i] = csqrt(lamsq * chisq[i] + i_omega_mu0*sigh_tmp);
				  exp2aT_D[i] = cexp_w(-2.0*alphaT_D[i]*thicks[i]);
				}
			}

		  // now assemble HT:
		  if ((creal(alpha[0])*z) > 700) continue;
		  // TE part
		  tmp = cexp_w(alpha[0]*z);
		  tmp0 = cexp_w(alpha[0]*z0);
		  fE = (beta[0]*tmp + 1.0/tmp)*(tmp0-theta[0]/tmp0)/(alpha[0]*(1.0+theta[0]*beta[0]));
		  sumEy1TE += fE * lam * htj0[j];
		  sumEy2TE += fE * htj1[j];

		  if (isnan(fE))
			{
			  printf("NAN BUG FIXME!\n");exit(0);
			}

		  // TM part 
		  tmp = cexp_w(alphaT[0]*z);
		  tmp0 = cexp_w(alphaT[0]*z0);
		  fM = alphaT[0]*(gamma[0]*tmp-1.0/tmp)*(tmp0+1.0/tmp0)/(1.0+gamma[0]);

		  sumEy1TM += fM * lam * htj0[j];
		  sumEy2TM += fM * htj1[j];
		  //printf("BITS %d %g %g\n",j,sumEy1TM,sumEy2TM);
		  //printf("CONTRIB: %g %g %g %g %g \n",y,sumEy1TE,sumEy2TE,sumEy1TM,sumEy2TM);

		  if (getJac)
			{
			  // finite difference loop over layers
			  for(k=0;k<Nl;k++)
				{
				  // stuff in delta-value
				  sigh_tmp = sigh[k] ; sigh[k]  = sigh[k] * OPEPS;
				  alpha_tmp = alpha[k] ; alpha[k] = alpha_D[k];
				  exp2a_tmp = exp2a[k] ; exp2a[k] = exp2a_D[k];
				  exp2aT_tmp = exp2aT[k] ; exp2aT[k] = exp2aT_D[k];

				  // beta calculation
				  for(i=Nl-2;i>=0;i--) 
					{
					  theta[i+1] = (alpha[i]-alpha[i+1])/(alpha[i]+alpha[i+1]);
					}
				  theta[0] = -i_omega_mu0*sigh[0]/((lam+alpha[0])*(lam+alpha[0]));
				  //beta[Nl-1]=0;
				  for (i=Nl-2;i>=0;i--)
					{
					  beta[i] = exp2a[i]*(beta[i+1]+theta[i+1])/(1.0+beta[i+1]*theta[i+1]);
					}
				  // gamma calculation
				  for(i=Nl-2;i>=0;i--)
					{
					  tmp = sigh[i+1]/sigh[i];
					  tmp0 = alphaT[i+1]/alphaT[i];
					  psi[i+1] = (tmp-tmp0)/(tmp+tmp0);
					}  // don't need psi[0]
				  //gamma[Nl-1]=0.0;
				  for (i=Nl-2;i>=0;i--)
					{
					  gamma[i] = exp2aT[i]*(gamma[i+1] + psi[i+1])/(1.0 + gamma[i+1]*psi[i+1]);
					}	
				  // TE part
				  tmp = cexp_w(alpha[0]*z);
				  tmp0 = cexp_w(alpha[0]*z0);
				  fE_D = (beta[0]*tmp + 1.0/tmp)*(tmp0-theta[0]/tmp0)/(alpha[0]*(1.0+theta[0]*beta[0]));
				  sumEy1TE_D[k] += (fE_D-fE) * lam * htj0[j];
				  sumEy2TE_D[k] += (fE_D-fE) * htj1[j];		 

				  // TM part 
				  tmp = cexp_w(alphaT[0]*z);
				  tmp0 = cexp_w(alphaT[0]*z0);
				  fM_D = alphaT[0]*(gamma[0]*tmp-1.0/tmp)*(tmp0+1.0/tmp0)/(1.0+gamma[0]);

				  sumEy1TM_D[k] += (fM_D-fM) * lam * htj0[j];
				  sumEy2TM_D[k] += (fM_D-fM) * htj1[j];

				  // restore values
				  sigh[k] = sigh_tmp;
				  alpha[k] = alpha_tmp;
				  exp2a[k] = exp2a_tmp;
				  exp2aT[k] = exp2aT_tmp; 
				}		
			}
		}
	  
	  // norm factors from definition of FHT
	  sumEy1TE/=rho;
	  sumEy2TE/=rho;
	  sumEy1TM/=rho;
	  sumEy2TM/=rho;

	  // sum TE

	  sumEy1TE *= (f1-1.0);
	  sumEy2TE *= f2;
	  EyTE = coeff*(sumEy1TE+sumEy2TE);
	
	  // sum TM
	  sumEy1TM *= f1;
	  sumEy2TM *= f2;
	  EyTM = coeff2*(sumEy1TM + sumEy2TM);

	  // stuff into response
	  //printf("y=%g Ey_TE= (%g,%g) Ey_TM= (%g,%g)\n",y, creal(EyTE),cimag(EyTE),creal(EyTM),cimag(EyTM));
	  // all above is for half-dipole-length 1, so normalise by dipole length 2a=2:
	  resp->Ey[i_d] = 0.5*(EyTE + EyTM);
	  if (getJac)
		{
		  // stuff in derivatives
		  for(k=0;k<Nl;k++)
			{
			  resp->DEyDsigh[i_d][k] = 0.5*(coeff*((f1-1.0)*sumEy1TE_D[k]+f2*sumEy2TE_D[k]) + 
											coeff2*(f1*sumEy1TM_D[k] + f2*sumEy2TM_D[k]))/(D_EPS*rho);
			}
		}
	}
  free(alpha); 
  free(alphaT);
  free(beta);
  free(gamma);
  free(psi);
  free(theta);
  free(exp2a);
  free(exp2aT);

  if (getJac)
	{
	  free(alpha_D);
	  free(alphaT_D);
	  free(beta_D);
	  free(theta_D);
	  free(gamma_D);
	  free(psi_D);
	  free(exp2a_D);
	  free(exp2aT_D);
	  free(sumEy1TE_D);
	  free(sumEy2TE_D);
	  free(sumEy1TM_D);
	  free(sumEy2TM_D);
	}
}



CDOUBLE **dcmatrix(long nrh, long nch)
/* allocate a CDOUBLE matrix with subscript range m[0..nrh][0..nch] */
{
  long i, nrow=nrh+1,ncol=nch+1;
  CDOUBLE **m;

  /* allocate pointers to rows */
  m=(CDOUBLE **) malloc((size_t)((nrow)*sizeof(CDOUBLE*)));
  if (!m) {fprintf(stderr,"allocation failure 1 in dcmatrix()"); return NULL;}

  /* allocate rows and set pointers to them */
  m[0]=(CDOUBLE *) malloc((size_t)((nrow*ncol)*sizeof(CDOUBLE)));
  if (!m[0]) {fprintf(stderr,"allocation failure 2 in dcmatrix()"); free(m); return NULL;}

  for(i=1;i<=nrh;i++) m[i]=m[i-1]+ncol;

  /* return pointer to array of pointers to rows */
  return m;
}

void free_dcmatrix(CDOUBLE **m)
/* free a float matrix allocated by dcmatrix() */
{
  free(m[0]);
  m[0]=NULL;
  free(m);
  m=NULL;
}

void allocateResp(int nd,int Nl,RESP *resp)
{
  resp->nd = nd;
  resp->freq=(double*)malloc(resp->nd*sizeof(double));
  resp->z0=(double*)malloc(resp->nd*sizeof(double));
  resp->x=(double*)malloc(resp->nd*sizeof(double));
  resp->y=(double*)malloc(resp->nd*sizeof(double));
  resp->Ey=(CDOUBLE*)malloc(resp->nd*sizeof(CDOUBLE));
  resp->Ex=(CDOUBLE*)malloc(resp->nd*sizeof(CDOUBLE));
  // Jacobian
  resp->DEyDsigh = dcmatrix(resp->nd,Nl);
  resp->DEyDan = dcmatrix(resp->nd,Nl);
  resp->DExDsigh = dcmatrix(resp->nd,Nl);
  resp->DExDan = dcmatrix(resp->nd,Nl);
}

void freeResp(RESP *resp)
{
  free(resp->freq); resp->freq=NULL;
  free(resp->z0);   resp->z0=NULL;
  free(resp->x);    resp->x=NULL;
  free(resp->y);    resp->y=NULL;
  free(resp->Ey);   resp->Ey=NULL;
  free(resp->Ex);   resp->Ex=NULL;
  // Jacobian
  free_dcmatrix(resp->DEyDsigh);
  free_dcmatrix(resp->DEyDan);
  free_dcmatrix(resp->DExDsigh);
  free_dcmatrix(resp->DExDan);
}

void set_filt(FINFO *finfo, char *HTmethod1D)
{
  // Initialize HT filter coefficients:
  
  init_HankelFilters(&(finfo->filts));
  if (!strcmp(HTmethod1D,"fk_ht_61"))
	{ 
	  finfo->ndhtfc = 61;
	  finfo->base= finfo->filts.fk_ht_base_61;
	  finfo->htj0= finfo->filts.fk_ht_j0_61;
	  finfo->htj1 = finfo->filts.fk_ht_j1_61;
	}
  else if (!strcmp(HTmethod1D,"fk_ht_241"))
	{ 
	  finfo->ndhtfc = 241;
	  finfo->base= finfo->filts.fk_ht_base_241;
	  finfo->htj0 = finfo->filts.fk_ht_j0_241;
	  finfo->htj1 = finfo->filts.fk_ht_j1_241  ;     
	}
  else if (!strcmp(HTmethod1D,"kk_ht_101")) 
	{
	  finfo->ndhtfc = 101;
	  finfo->base= finfo->filts.kk_ht_base_101;
	  finfo->htj0 = finfo->filts.kk_ht_j0_101;
	  finfo->htj1 = finfo->filts.kk_ht_j1_101;     
	}
  else if (!strcmp(HTmethod1D,"kk_ht_201")) 
	{
	  finfo->ndhtfc = 201;
	  finfo->base= finfo->filts.kk_ht_base_201;
	  finfo->htj0 = finfo->filts.kk_ht_j0_201;
	  finfo->htj1 = finfo->filts.kk_ht_j1_201;
	}   
  else
	{
	  // Use 201 as the default
	  printf("Default value: Using kk_ht_201 point filters\n");
	  finfo->ndhtfc = 201;
	  finfo->base = finfo->filts.kk_ht_base_201;
	  finfo->htj0 = finfo->filts.kk_ht_j0_201;
	  finfo->htj1= finfo->filts.kk_ht_j1_201  ; 
	}
}

// Example test function for how to compute Sommerfeld & use Hankel filters, like
// in Kong's paper
void computeSommerfeld(FINFO *finfo)
{
  int ndhtfc; 
  double *base, *htj0, *htj1;

  int i,j;
  double  rho,lam,dz,R;
  CDOUBLE sum,gamma,g2,beta,ans;

  base = finfo->base;
  htj0 = finfo->htj0;
  htj1 = finfo->htj1;

  // Sommerfeld Test integral 

  for(i=1;i<=20;i++)
	{
	  sum=0.0;
	  for(j=0;j<ndhtfc;j++)
		{
		  lam = base[j]/rho;         
		  beta = csqrt(lam*lam-g2);
		  sum += (lam/beta)*cexp_w(-beta*dz)*htj0[j];
		}
	  sum/=rho; 
	  ans = cexp_w(-gamma*R)/R;
	  printf("%15g %15.8g %15.8g %15.8g %15.8g\n",rho,creal(sum),cimag(sum),creal(ans),cimag(ans));
	}
}


/*
  Formod-Fordiv like substitute for Scripps fortran kernel. 
  Used for single datum-at-a-time contexts.
  Augmented for anisotropy
  remember thicks[0] = sea layer
*/
int forwardModelPlusJac(int doJac,                                           // 0 or 1 
						int Nl,
						MODEL_FLOAT_TYPE thicks[],
						MODEL_FLOAT_TYPE *chisq,MODEL_FLOAT_TYPE *sigh,    // model		   
						int type,float range,float freq,float tHeight,    // info for single datum
						float *dm,float *J_trans_work) // dm[nd],  J_trans_work[np][nd] // Jtrans=NULL if not required
{
  int i;
  double u;
  FINFO finfo;
  RESP resp;
 
  // 1 response point
  allocateResp(1,Nl,&resp);
  resp.x[0] = 0.0;
  resp.y[0] = range;
  resp.freq[0] = freq;
  resp.z0[0] = thicks[0]-tHeight; // xmitter depth, e.g. 1000m-30m

  // Setup fast Hankel filters
  set_filt(&finfo,"kk_ht_201"); // fk_ht_241, kk_ht_201  

  // fwd plus Jacobian
  //for(i=0;i<Nl;i++) printf("1 PARAMS=%g %g %g\n",thicks[i],sigh[i],chisq[i]);
  compute(Nl,1/*Nf=1*/,thicks,sigh,chisq,doJac,&finfo,&resp);

  switch (type)
	{
	case 1:  // |Erho|
	  {
		// special case where az=0 (Erho=Ey)
		dm[0] = cabs(resp.Ey[0]);
		
		if (doJac)
		  {
			for(i=1;i<Nl;i++)
			  {
				// sigh derivative. Here, we skip sea layer
				u = creal(resp.DEyDsigh[0][i]) * creal(resp.Ey[0]) + cimag(resp.DEyDsigh[0][i]) * cimag(resp.Ey[0]);
				u *= -LOG10*sigh[i]/dm[0];
				J_trans_work[i-1] = u; // J_trans_work[np][nd] , with nd=0, unrolls like this
			  }
		  }
		break;
	  }
	case 5:  // log10|Erho|
	  {
		// See all comments above too...
		double w = cabs(resp.Ey[0]);
		dm[0] = log10(w);
		w *= w;  // w=|Ey|^2
		if (doJac)
		  {
			for(i=1;i<Nl;i++)
			  {
				// sigh derivative. Here, we skip sea layer
				u = creal(resp.DEyDsigh[0][i]) * creal(resp.Ey[0]) + cimag(resp.DEyDsigh[0][i]) * cimag(resp.Ey[0]);
				// u *= -LOG10*sigh[i]/w;  ...hit also with *= 1.0/LOG10*w
				J_trans_work[i-1] = -u*sigh[i]/w; // J_trans_work[np][nd] , with nd=0, unrolls like this
			  }
		  }
		break;
	  }
	default:
	  {
		fprintf(stderr,"Only data type 1 supported at present!\n");
		exit(1);
	  }
	}

  // free memory associated with response  
  freeResp(&resp);
  return 0;
}
