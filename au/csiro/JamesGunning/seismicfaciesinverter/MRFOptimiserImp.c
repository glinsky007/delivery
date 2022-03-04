#include <jni.h>
#include "au_csiro_JamesGunning_seismicfaciesinverter_MRFOptimiser.h"
#include "NativeCodes/src/mrf.h"
#include "NativeCodes/src/MRFOptimiser.h"

#include <stdio.h>
#include <stdlib.h> 


/* use this to try to avoid data copies */
#define USE_GETPRIMITIVEARRAYCRITICAL 1

#define MEM_ERR_RETURN '2'

JNIEXPORT jchar JNICALL Java_au_csiro_JamesGunning_seismicfaciesinverter_MRFOptimiser_solveOptimisationProblemNative
(JNIEnv *env, jclass obj,
 jint verbosity, jint max_alpha_cycles, jint Np, jint numLabels,
   jintArray xnbrs,jintArray ynbrs,jintArray znbrs,
   jfloat beta_x, jfloat beta_y, jfloat beta_z,
   jfloatArray p_costs, jfloatArray V_costs,
   jintArray impose_vert_ordering,
   jbyteArray answer,
   jfloatArray data_and_sm_costs)
{
  jboolean isCopy=JNI_FALSE;

  // pointers we'll need to in-situ java memory
  jint *_xnbrs=NULL;
  jint *_ynbrs=NULL;
  jint *_znbrs=NULL;
  jfloat *_p_costs=NULL;
  jfloat *_V_costs=NULL;
  jint *_impose_vert_ordering=NULL;
  char *_answer=NULL;
  jfloat *_data_and_sm_costs=NULL;
  jchar code='0',mem_err=0;

  /* We need ptrs to the primitive arrays in the VM */
#if USE_GETPRIMITIVEARRAYCRITICAL
  _xnbrs = (jint*) (env->GetPrimitiveArrayCritical(xnbrs,&isCopy));
  if (_xnbrs == NULL) 
	{
	  fprintf(stderr,"FAILED GetPrimitiveArrayCritical() for xnbrs in solve,,,,,,,OptimisationProblemNative()\n");
	  mem_err=1;
	  goto CLEAN;
	}
#else
  _xnbrs = env->GetIntArrayElements(xnbrs, NULL);
  if (_xnbrs == NULL) {mem_err=1; goto CLEAN;}
#endif

#if USE_GETPRIMITIVEARRAYCRITICAL
  _ynbrs = (jint*) (env->GetPrimitiveArrayCritical(ynbrs,&isCopy));
  if (_ynbrs == NULL) 
	{
	  fprintf(stderr,"FAILED GetPrimitiveArrayCritical() for ynbrs in solveOptimisationProblemNative()\n");
	  mem_err=1; goto CLEAN; /* mem failure */
	}
#else
  _ynbrs = env->GetIntArrayElements(ynbrs, NULL);
  if (_ynbrs == NULL) {mem_err=1; goto CLEAN;} /* mem failure */
#endif

#if USE_GETPRIMITIVEARRAYCRITICAL
  _znbrs = (jint*) (env->GetPrimitiveArrayCritical(znbrs,&isCopy));
  if (_znbrs == NULL) 
	{
	  fprintf(stderr,"FAILED GetPrimitiveArrayCritical() for znbrs in solveOptimisationProblemNative()\n");
	  mem_err=1; goto CLEAN; /* mem failure */
	}
#else
  _znbrs = env->GetIntArrayElements(znbrs, NULL);
  if (_znbrs == NULL) {mem_err=1; goto CLEAN;} /* mem failure */
#endif

#if USE_GETPRIMITIVEARRAYCRITICAL
  _p_costs = (jfloat*) (env->GetPrimitiveArrayCritical(p_costs,&isCopy));
  if (_p_costs == NULL) 
	{
	  fprintf(stderr,"FAILED GetPrimitiveArrayCritical() for p_costs in solveOptimisationProblemNATIVE()\n");
	  mem_err=1; goto CLEAN; /* mem failure */
	}
#else
  _p_costs = env->GetFloatArrayElements(p_costs, NULL);
  if (_p_costs == NULL) {mem_err=1; goto CLEAN;} /* mem failure */
#endif

  if (V_costs!=NULL)
	{
#if USE_GETPRIMITIVEARRAYCRITICAL
	  _V_costs = (jfloat*) (env->GetPrimitiveArrayCritical(V_costs,&isCopy));
	  if (_V_costs == NULL) 
		{
		  fprintf(stderr,"FAILED GetPrimitiveArrayCritical() for V_costs in solveOptimisationProblemNATIVE()\n");
		  mem_err=1; goto CLEAN; /* mem failure */
		}
#else
	  _V_costs = env->GetFloatArrayElements(V_costs, NULL);
	  if (_V_costs == NULL) {mem_err=1; goto CLEAN;} /* mem failure */
#endif
	}

#if USE_GETPRIMITIVEARRAYCRITICAL
  _impose_vert_ordering = (jint*) (env->GetPrimitiveArrayCritical(impose_vert_ordering,&isCopy));
  if (_impose_vert_ordering == NULL) 
	{
	  fprintf(stderr,"FAILED GetPrimitiveArrayCritical() for impose_vert_ordering in solveOptimisationProblemNative()\n");
	  mem_err=1;
	  goto CLEAN;
	}
#else
  _impose_vert_ordering = env->GetIntArrayElements(impose_vert_ordering, NULL);
  if (_impose_vert_ordering == NULL) {mem_err=1; goto CLEAN;}
#endif



#if USE_GETPRIMITIVEARRAYCRITICAL
  _answer = (char*) (env->GetPrimitiveArrayCritical(answer,&isCopy));
  if (_answer == NULL) 
	{
	  fprintf(stderr,"FAILED GetPrimitiveArrayCritical() for answer in solveOptimisationProblemNative()\n");
	  mem_err=1; goto CLEAN; /* mem failure */
	}
#else
  _answer = (char*)env->GetByteArrayElements(answer, NULL);
  if (_answer == NULL) {mem_err=1; goto CLEAN;} /* mem failure */
#endif

#if USE_GETPRIMITIVEARRAYCRITICAL
  _data_and_sm_costs = (jfloat*) (env->GetPrimitiveArrayCritical(data_and_sm_costs,&isCopy));
  if (_data_and_sm_costs == NULL) 
	{
	  fprintf(stderr,"FAILED GetPrimitiveArrayCritical() for data_and_sm_costs in solveOptimisationProblemNATIVE()\n");
	  mem_err=1; goto CLEAN; /* mem failure */
	}
#else
  _data_and_sm_costs = env->GetFloatArrayElements(data_and_sm_costs, NULL);
  if (_data_and_sm_costs == NULL) {mem_err=1; goto CLEAN;} /* mem failure */
#endif

  // Here, finally, do the job...

  code = solveOptimisationProblem(verbosity,max_alpha_cycles,Np,numLabels,
								  (int*)_xnbrs,(int*)_ynbrs,(int*)_znbrs,
								  beta_x,beta_y,beta_z,
								  _p_costs,_V_costs,
								  (int*)_impose_vert_ordering,
								  _answer,_data_and_sm_costs);

  // clean up
 CLEAN:

#if USE_GETPRIMITIVEARRAYCRITICAL
  env->ReleasePrimitiveArrayCritical(answer,_answer,0);
  env->ReleasePrimitiveArrayCritical(p_costs,_p_costs,0);
  if (_V_costs!=NULL) env->ReleasePrimitiveArrayCritical(V_costs,_V_costs,0);
  env->ReleasePrimitiveArrayCritical(data_and_sm_costs,_data_and_sm_costs,0);
  env->ReleasePrimitiveArrayCritical(znbrs,_znbrs,0);
  env->ReleasePrimitiveArrayCritical(ynbrs,_ynbrs,0);
  env->ReleasePrimitiveArrayCritical(xnbrs,_xnbrs,0);
  env->ReleasePrimitiveArrayCritical(impose_vert_ordering,_impose_vert_ordering,0);
#else
  env->ReleaseByteArrayElements(answer,(jbyte*)_answer,0);
  env->ReleaseFloatArrayElements(p_costs,_p_costs,0);
  if (_V_costs!=NULL) env->ReleaseFloatArrayElements(V_costs,_V_costs,0);
  env->ReleaseFloatArrayElements(data_and_sm_costs,_data_and_sm_costs,0);
  env->ReleaseIntArrayElements(znbrs,_znbrs,0);
  env->ReleaseIntArrayElements(ynbrs,_ynbrs,0);
  env->ReleaseIntArrayElements(xnbrs,_xnbrs,0);
  env->ReleaseIntArrayElements(impose_vert_ordering,_impose_vert_ordering,0);
#endif


  if (mem_err) return MEM_ERR_RETURN; /* exception occurred */
  else return code;
}

JNIEXPORT jchar JNICALL Java_au_csiro_JamesGunning_seismicfaciesinverter_MRFOptimiser_solveOptimisationProblemNativeLBP
(JNIEnv *env, jclass obj,
 jint verbosity, jint Np, jint numLabels,
   jintArray xnbrs,jintArray ynbrs,jintArray znbrs,
   jfloat beta_x, jfloat beta_y, jfloat beta_z,
   jfloatArray p_costs, jfloatArray V_costs,
   jintArray impose_vert_ordering,
   jbyteArray answer,
   jfloatArray data_and_sm_costs)
{
  jboolean isCopy=JNI_FALSE;

  // pointers we'll need to in-situ java memory
  jint *_xnbrs=NULL;
  jint *_ynbrs=NULL;
  jint *_znbrs=NULL;
  jfloat *_p_costs=NULL;
  jfloat *_V_costs=NULL;
  jint *_impose_vert_ordering=NULL;
  char *_answer=NULL;
  jfloat *_data_and_sm_costs=NULL;
  jchar code='0',mem_err=0;

  /* We need ptrs to the primitive arrays in the VM */
#if USE_GETPRIMITIVEARRAYCRITICAL
  _xnbrs = (jint*) (env->GetPrimitiveArrayCritical(xnbrs,&isCopy));
  if (_xnbrs == NULL) 
	{
	  fprintf(stderr,"FAILED GetPrimitiveArrayCritical() for xnbrs in solve,,,,,,,OptimisationProblemNative()\n");
	  mem_err=1;
	  goto CLEAN;
	}
#else
  _xnbrs = env->GetIntArrayElements(xnbrs, NULL);
  if (_xnbrs == NULL) {mem_err=1; goto CLEAN;}
#endif

#if USE_GETPRIMITIVEARRAYCRITICAL
  _ynbrs = (jint*) (env->GetPrimitiveArrayCritical(ynbrs,&isCopy));
  if (_ynbrs == NULL) 
	{
	  fprintf(stderr,"FAILED GetPrimitiveArrayCritical() for ynbrs in solveOptimisationProblemNative()\n");
	  mem_err=1; goto CLEAN; /* mem failure */
	}
#else
  _ynbrs = env->GetIntArrayElements(ynbrs, NULL);
  if (_ynbrs == NULL) {mem_err=1; goto CLEAN;} /* mem failure */
#endif

#if USE_GETPRIMITIVEARRAYCRITICAL
  _znbrs = (jint*) (env->GetPrimitiveArrayCritical(znbrs,&isCopy));
  if (_znbrs == NULL) 
	{
	  fprintf(stderr,"FAILED GetPrimitiveArrayCritical() for znbrs in solveOptimisationProblemNative()\n");
	  mem_err=1; goto CLEAN; /* mem failure */
	}
#else
  _znbrs = env->GetIntArrayElements(znbrs, NULL);
  if (_znbrs == NULL) {mem_err=1; goto CLEAN;} /* mem failure */
#endif

#if USE_GETPRIMITIVEARRAYCRITICAL
  _p_costs = (jfloat*) (env->GetPrimitiveArrayCritical(p_costs,&isCopy));
  if (_p_costs == NULL) 
	{
	  fprintf(stderr,"FAILED GetPrimitiveArrayCritical() for p_costs in solveOptimisationProblemNATIVE()\n");
	  mem_err=1; goto CLEAN; /* mem failure */
	}
#else
  _p_costs = env->GetFloatArrayElements(p_costs, NULL);
  if (_p_costs == NULL) {mem_err=1; goto CLEAN;} /* mem failure */
#endif

  if (V_costs!=NULL)
	{
#if USE_GETPRIMITIVEARRAYCRITICAL
	  _V_costs = (jfloat*) (env->GetPrimitiveArrayCritical(V_costs,&isCopy));
	  if (_V_costs == NULL) 
		{
		  fprintf(stderr,"FAILED GetPrimitiveArrayCritical() for V_costs in solveOptimisationProblemNATIVE()\n");
		  mem_err=1; goto CLEAN; /* mem failure */
		}
#else
	  _V_costs = env->GetFloatArrayElements(V_costs, NULL);
	  if (_V_costs == NULL) {mem_err=1; goto CLEAN;} /* mem failure */
#endif
	}

#if USE_GETPRIMITIVEARRAYCRITICAL
  _impose_vert_ordering = (jint*) (env->GetPrimitiveArrayCritical(impose_vert_ordering,&isCopy));
  if (_impose_vert_ordering == NULL) 
	{
	  fprintf(stderr,"FAILED GetPrimitiveArrayCritical() for impose_vert_ordering in solveOptimisationProblemNative()\n");
	  mem_err=1;
	  goto CLEAN;
	}
#else
  _impose_vert_ordering = env->GetIntArrayElements(impose_vert_ordering, NULL);
  if (_impose_vert_ordering == NULL) {mem_err=1; goto CLEAN;}
#endif



#if USE_GETPRIMITIVEARRAYCRITICAL
  _answer = (char*) (env->GetPrimitiveArrayCritical(answer,&isCopy));
  if (_answer == NULL) 
	{
	  fprintf(stderr,"FAILED GetPrimitiveArrayCritical() for answer in solveOptimisationProblemNative()\n");
	  mem_err=1; goto CLEAN; /* mem failure */
	}
#else
  _answer = (char*)env->GetByteArrayElements(answer, NULL);
  if (_answer == NULL) {mem_err=1; goto CLEAN;} /* mem failure */
#endif

#if USE_GETPRIMITIVEARRAYCRITICAL
  _data_and_sm_costs = (jfloat*) (env->GetPrimitiveArrayCritical(data_and_sm_costs,&isCopy));
  if (_data_and_sm_costs == NULL) 
	{
	  fprintf(stderr,"FAILED GetPrimitiveArrayCritical() for data_and_sm_costs in solveOptimisationProblemNATIVE()\n");
	  mem_err=1; goto CLEAN; /* mem failure */
	}
#else
  _data_and_sm_costs = env->GetFloatArrayElements(data_and_sm_costs, NULL);
  if (_data_and_sm_costs == NULL) {mem_err=1; goto CLEAN;} /* mem failure */
#endif

  // Here, finally, do the job...

  code = solveOptimisationProblemLBP(verbosity,Np,numLabels,
								  (int*)_xnbrs,(int*)_ynbrs,(int*)_znbrs,
								  beta_x,beta_y,beta_z,
								  _p_costs,_V_costs,
								  (int*)_impose_vert_ordering,
								  _answer,_data_and_sm_costs);

  // clean up
 CLEAN:

#if USE_GETPRIMITIVEARRAYCRITICAL
  env->ReleasePrimitiveArrayCritical(answer,_answer,0);
  env->ReleasePrimitiveArrayCritical(p_costs,_p_costs,0);
  if (_V_costs!=NULL) env->ReleasePrimitiveArrayCritical(V_costs,_V_costs,0);
  env->ReleasePrimitiveArrayCritical(data_and_sm_costs,_data_and_sm_costs,0);
  env->ReleasePrimitiveArrayCritical(znbrs,_znbrs,0);
  env->ReleasePrimitiveArrayCritical(ynbrs,_ynbrs,0);
  env->ReleasePrimitiveArrayCritical(xnbrs,_xnbrs,0);
  env->ReleasePrimitiveArrayCritical(impose_vert_ordering,_impose_vert_ordering,0);
#else
  env->ReleaseByteArrayElements(answer,(jbyte*)_answer,0);
  env->ReleaseFloatArrayElements(p_costs,_p_costs,0);
  if (_V_costs!=NULL) env->ReleaseFloatArrayElements(V_costs,_V_costs,0);
  env->ReleaseFloatArrayElements(data_and_sm_costs,_data_and_sm_costs,0);
  env->ReleaseIntArrayElements(znbrs,_znbrs,0);
  env->ReleaseIntArrayElements(ynbrs,_ynbrs,0);
  env->ReleaseIntArrayElements(xnbrs,_xnbrs,0);
  env->ReleaseIntArrayElements(impose_vert_ordering,_impose_vert_ordering,0);
#endif


  if (mem_err) return MEM_ERR_RETURN; /* exception occurred */
  else return code;
}
