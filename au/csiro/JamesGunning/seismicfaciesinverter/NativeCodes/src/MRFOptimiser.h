#ifndef __MRFOPTIMISER_H__
#define __MRFOPTIMISER_H__

#include <assert.h>
#include <vector>
#include "LBList.h"
#include "graph.h"
#include "energy.h"
#define d_cost(p,l)     (d_cost[p*Nl+l] )
#define s_cost(l1,l2)   (s_cost[l1+l2*Nl] )


// weight to forbid transition
#define W_FORBID 100.0
#define forbid_weight(i,j) ((Tr_cost[i*Nl+j] != 0))

using namespace std; 
 
// Static functions for JNI
// (1) Graphcut method
char solveOptimisationProblem(int verbosity,int max_alpha_cycles, int Np,int numLabels,
							  int *xnbrs,int *ynbrs,int *znbrs,float beta_x,float beta_y,float beta_z,
							  float *p_costs, float *Vcosts,
							  int *impose_vert_ordering,
							  char *answer,
							  float *data_and_sm_costs);

// (2) LBBP method & friends (c-style)
char solveOptimisationProblemLBP(int verbosity,int Np,int Nl,
								 int xnbrs[],int ynbrs[],int znbrs[],
								 float beta_x,float beta_y,float beta_z,
								 float p_costs[],float V_costs[],
								 int impose_vert_ordering[],
								 char answer[],
								 float data_and_sm_costs[]);
  
int** setUp2wayNbrs(int Np,int xnbrs[],int ynbrs[],int znbrs[],float V_costs[]);
inline float nbrProb(int p,int q,int iJ,float Px,float Py,float Pz, int impose_vert_ordering[]);
float **matrix(long nrh,long nch);
void free_matrix(float **);
int **imatrix(long nrh,long nch);
void free_imatrix(int**);
float ***f3tensor(long nrh, long nch, long ndh);
void free_f3tensor(float***);


class MRFOptimiser:public MRF
{
public:

  // constructor for a general graph, Np pixels, Nl labels
  MRFOptimiser(int num_pixels,int nLabels, E_func *eng);
  
  ~MRFOptimiser();


	bool wasInitClean(); 

    /* Returns current label assigned to input pixel p */
    inline int getLabel(int p) { return(labels[p]);};

    // Sets answer to zeros
    void zeroLabels();

    /* Makes p1 and p2 neighbors of each other. Can be called only 1 time for each         */
    /* unordered pair of pixels. Parameter weight can be used to set spacially varying terms       */
    /* If the desired penalty for neighboring pixels p1 and p2 is                          */
    /*  V(label1,label2) = weight*SmoothnessPenalty(label1,label2), then                           */
    /* member function setLabel should be called as: setLabel(p1,p2,weight)                */
    void set_nbrs(int p1, int p2, float weight);

    void set_nbrs_gen_V(int p1, int p2,int off);

    
    /* Returns Data Energy of current labeling */
    float E_data();

    /* Returns Smooth Energy of current labeling */
    float E_smooth();

protected:
    // data cost array
	void set_data_ptr(float *D_Energy);

	// array of label costs, indep of position. Cost V(l1,l2) of label l1,l2 is V[l1+num_label*l2]
	void set_sm_E(float* V,float* Vgen,bool isTensor);

	// matrix of forbidden vertical transitions
	void set_sm_ETr(int * Vtr);
	
	virtual void run_optimiser(int n_its) = 0;

    typedef struct NbrStruct
	{
	  int  to_node;
	  // offset to 1D smoothness array to start of Nl x Nl smoothness costs array. 
	  // Only used if isTensor==true 
	  int  off;     
	  float weight;
    } Nbr;
	
	bool initWasClean; 

    int *labels;
    float *d_cost;
    float *s_cost;
    float *s_cost_gen;
    int *Tr_cost;
	bool V_is_tensor;

	vector<LBList> m_neighbors;

    int *label_table;
    int *pix_lookup;
    
 
    /* Pointers to function for energy terms */
    void shuffle_labels();

	float dataEnergy();
	float sm_energy();
	void add_t_link(MRF_energy *e,MRF_energy::Var *variables,int size,int alpha);

    inline float s_costVO(int p1,int p2,int l1,int l2,float w);
    inline float s_costVOG(int p1,int p2,int l1,int l2,int Voff,float w);
	void initialize_memory();
    void term_err(bool error_condition,const char *message);
};

class Alpha_exp: public MRFOptimiser
{
public:
    Alpha_exp(int nPixels, int num_labels,E_func *eng): MRFOptimiser(nPixels,num_labels,eng){};

    /* Peforms expansion algorithm. Runs the number of iterations specified by max_its */
    /* Returns the total energy of labeling   */
    float expansion(int max_its);

    /* Peforms one iteration (one pass over all labels)  of expansion algorithm.*/
    float single_alpha_iter();

protected:
  void run_optimiser(int n_its);


private:
  void set_alpha_exp_graph(int size, int alpha,MRF_energy* e, MRF_energy::Var *variables);       
  void set_alpha_exp_graphVO(int size, int alpha,MRF_energy* e, MRF_energy::Var *variables);       
  void do_alpha_exp(int label);  

};




#endif

