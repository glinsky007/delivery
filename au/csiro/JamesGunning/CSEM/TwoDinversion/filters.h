#ifndef FILTERS_H
#define FILTERS_H

typedef struct filters
{
  // Kong filters
  double *fk_ht_base_61, *fk_ht_j0_61,*fk_ht_j1_61;
  double *fk_ht_base_241,*fk_ht_j0_241, *fk_ht_j1_241;
  //
  // KKey filters (2007)
  //
  double *kk_ht_base_101,  *kk_ht_j0_101,  *kk_ht_j1_101;
  double *kk_ht_base_201,  *kk_ht_j0_201,  *kk_ht_j1_201; 
} FILTERS;

void init_HankelFilters(FILTERS *filters);

#endif
