#ifndef CSEMKERNEL_H
#define CSEMKERNEL_H

// double complex type. Use 1 for complex long double, else 0 for complex double
// At present, use long doubles to manage overflow issues. Costs factor of 2 in speed
// TODO: Rejigging gamma_1, beta_1 to have only decaying exponentials will fix this
#define USECOMPLEXLONGDOUBLE 1

// Here, this hack works to overcome overflow problems. Could gain an extra factor of 2 by
// using simple double precision and recoding fE, fMhat to avoid overflows
#if USECOMPLEXLONGDOUBLE
#define CDOUBLE complex long double
#else
#define CDOUBLE complex double
#endif

// define here type of model parameters float[] or doubles[]
// #define MODEL_FLOAT_TYPE double 
#define MODEL_FLOAT_TYPE float



// data type for use in gathering response and Jacobian
typedef struct
{
  int nd;
  double *freq;
  double *z0;
  double *x,*y;
  CDOUBLE *Ex,*Ey;  
  CDOUBLE **DEyDsigh;
  CDOUBLE **DExDsigh;  
  CDOUBLE **DEyDan;
  CDOUBLE **DExDan;  
} RESP;

typedef struct
{ 
  int ftype;
  FILTERS filts;
  int ndhtfc;
  double *base,	*htj0, *htj1;
} FINFO;



void set_filt(FINFO *finfo, char *HTmethod1D);
void compute(int Nl,int Nf,MODEL_FLOAT_TYPE *thicks,MODEL_FLOAT_TYPE *sigh,
			 MODEL_FLOAT_TYPE *an,int getJac,FINFO *finfo,RESP *resp);
//CDOUBLE cexp_w(CDOUBLE x);


// Experimental Safeguarded complex exponential
/*
#define MAX_CMPLX_EXP_ARG 300
#if USECOMPLEXLONGDOUBLE
  CDOUBLE cexp_w(CDOUBLE x)
  {
	//  if (creal(x)<-MAX_CMPLX_EXP_ARG) x = -MAX_CMPLX_EXP_ARG;
	//else if (creal(x)>MAX_CMPLX_EXP_ARG) x = MAX_CMPLX_EXP_ARG;

	return cexpl(x);
  }
#else
  CDOUBLE cexp_w(CDOUBLE x)
  {
	return cexp(x);
  }
#endif
#undef MAX_CMPLX_EXP_ARG
*/

#if USECOMPLEXLONGDOUBLE 
#define cexp_w cexpl
#else 
#define cexp_w cexp
#endif





CDOUBLE **dcmatrix(long nrh, long nch);
void allocateResp(int nd,int Nl,RESP *resp);
void freeResp(RESP *resp);
void free_dcmatrix(CDOUBLE **m);

int forwardModelPlusJac(int doJac,                                           // 0 or 1 
						int Nl,MODEL_FLOAT_TYPE thicks[],
						MODEL_FLOAT_TYPE *chisq,MODEL_FLOAT_TYPE *sigh,    // model		   
						int type,float range,float freq,float tHeight,    // info for single datum
						float *dm,float *J_trans_work);  // dm[nd],  J_trans_work[np][nd] // Jtrans=NULL if not required


#endif
