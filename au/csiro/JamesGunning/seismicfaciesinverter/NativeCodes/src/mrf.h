#ifndef __MRF_H__
#define __MRF_H__
#include <stdio.h>

class E_func;

class MRF
{
public:
    // Use this constructor for a general neighborhood system. Pixels are in the range      
    // 0,1,..nPixels-1, and labels are in the range 0,1,...,nLabels-1 
    // Input parameter eng specifies the data and smoothness parts of the energy
    // after this constructor you need to call set_nbrs() to specify the neighborhood system
    MRF(int nPixels, int nLabels, E_func *eng);

    virtual ~MRF() {}

    float E_total();      /* returns energy of current labeling */
    virtual float E_data() = 0;    /* returns the data part of the energy */
    virtual float E_smooth() = 0;  /* returns the smoothness part of the energy */

	// set neighbours for general graph. Call only with p2>p1                                 
    virtual void set_nbrs(int pix1, int pix2, float weight)= 0;
    virtual void set_nbrs_gen_V(int pix1, int pix2,int off)= 0;

	virtual bool wasInitClean()=0;

    void initialize();

    // Runs optimization for n_its. Input parameter time returns the time it took to
    // perform n_its of optimization
    void optimize(int n_its);
    virtual void run_optimiser(int n_its)=0;

    virtual int getLabel(int pixel)= 0;

    // sets all the labels to zero
    virtual void zeroLabels()  = 0;

protected:
    int  Np;          // number of pixels
    int  Nl;    // number of labels
    bool m_initialized;  // true if array m_V is allocated memory.  
    E_func *m_e;
    
    // *********** SET THE DATA COSTS 
    virtual void set_data_ptr(float* data)=0;   

    // set smoothness
    virtual void set_sm_E(float* V,float *Vgen,bool isTensor)=0;
    virtual void set_sm_ETr(int * Vtr)=0;
};

class D_Energy
{
friend class MRF;
public:
    D_Energy(float *cost){m_costArray = cost; };
private:
    float *m_costArray;
};

// smoothness costs class
class Sm_Energy
{
  friend class MRF;
 public:
  Sm_Energy(float *V,float *Vgen,int *Vtr,bool tensor)
	{
	  m_V = V; 
	  m_Vgen = Vgen; 
	  m_Vtr=Vtr; 
	  m_VisTensor=tensor;
	};
 private:
  float *m_V;
  float *m_Vgen;
  int *m_Vtr;
  bool m_VisTensor;
};


class E_func
{ 
public:

    E_func(D_Energy *dataCost,Sm_Energy *smoothCost)
        {m_dataCost = dataCost;m_smoothCost = smoothCost;};
    D_Energy *m_dataCost;
    Sm_Energy *m_smoothCost;

	~E_func() 
	  { 
		delete m_dataCost;
		delete m_smoothCost;
	  }
};

#endif /*  __MRF_H__ */

