/* energy.h */

#ifndef __MRF_ENERGY_H__
#define __MRF_ENERGY_H__

#include <assert.h>
#include "graph.h"

class MRF_energy : Graph
{
public:
    typedef node_id Var;

    /* interface functions */

    /* Constructor. Optional argument is the pointer to the
       function which will be called if an error occurs;
       an error message is passed to this function. If this
       argument is omitted, exit(1) will be called. */
    MRF_energy(void (*err_function)(char *) = NULL);

    /* Destructor */
    ~MRF_energy();

    /* Adds a new binary variable */
    void* add_variable();

    /* Adds a constant E to the energy function */
    void add_constant(captype E);

    /* Adds a new term E(x) of one binary variable
       to the energy function, where
           E(0) = E0, E(1) = E1
       E0 and E1 can be arbitrary */
    void add_term1(void* x,
                   captype E0, captype E1);

    /* Adds a new term E(x,y) of two binary variables
       to the energy function, where
           E(0,0) = E00, E(0,1) = E01
           E(1,0) = E10, E(1,1) = E11
       The term must be submodular, i.e. E00 + E11 <= E01 + E10 */
    void add_term2(void* x, void* y,
                   captype E00, captype E01,
                   captype E10, captype E11);

    /* After the energy function has been constructed,
       call this function to minimize it.
       Returns the minimum of the function */
    captype minimize();

    /* After 'minimize' has been called, this function
       can be used to determine the value of variable 'x'
       in the optimal solution.
       Returns either 0 or 1 */
    int get_var(void* x);

/***********************************************************************/
/***********************************************************************/
/***********************************************************************/

private:
    /* internal variables and functions */

    captype  Econst;
    void        (*error_function)(char *);  /* this function is called if a error occurs,
                                            with a corresponding error message
                                            (or exit(1) is called if it's NULL) */
};



/***********************************************************************/
/************************  Implementation ******************************/
/***********************************************************************/

inline MRF_energy::MRF_energy(void (*err_function)(char *)) : Graph(err_function)
{
    Econst = 0;
    error_function = err_function;
}

inline MRF_energy::~MRF_energy() {}

inline MRF_energy::Var MRF_energy::add_variable() { return add_node(); }

inline void MRF_energy::add_constant(captype A) { Econst += A; }

inline void MRF_energy::add_term1(Var x,
                              captype A, captype B)
{
    add_tweights(x, B, A);
}

inline void MRF_energy::add_term2(Var x, Var y,
                              captype A, captype B,
                              captype C, captype D)
{
   
 
  /*  $$$ Truncation code below to ensure regularity/submodularity */
  if ( A+D > C+B) 
	{
	  captype delta = A+D-C-B;
	  captype subtrA = delta/3.0;

	  A = A-subtrA;
	  C = C+subtrA;
	  B = B+(delta-subtrA*2);
    }    
    
    /* 
       E = A A  +  0   B-A
           D D     C-D 0
       Add edges for the first term
    */
    add_tweights(x, D, A);
    B -= A; C -= D;

    /* now need to represent
       0 B
       C 0
    */
	/* check regularity. Should be ensured by branch ($$$) above
	// Might fail from FP error, so suppress */
    //assert(B + C >= 0); 

    if (B < 0)
    {
        /* Write it as
           B B  +  -B 0  +  0   0
           0 0     -B 0     B+C 0
        */
        add_tweights(x, 0, B); /* first term */
        add_tweights(y, 0, -B); /* second term */
        add_edge(x, y, 0, B+C); /* third term */
    }
    else if (C < 0)
    {
        /* Write it as
           -C -C  +  C 0  +  0 B+C
            0  0     C 0     0 0
        */
        add_tweights(x, 0, -C); /* first term */
        add_tweights(y, 0, C); /* second term */
        add_edge(x, y, B+C, 0); /* third term */
    }
    else /* B >= 0, C >= 0 */
    {
        add_edge(x, y, B, C);
    }
}


inline MRF_energy::captype MRF_energy::minimize() { return Econst + maxflow(); }

inline int MRF_energy::get_var(Var x) { return (int)segment_of(x); }

#endif
