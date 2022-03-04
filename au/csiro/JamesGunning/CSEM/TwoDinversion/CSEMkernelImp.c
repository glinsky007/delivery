#include <stdio.h>
#include <stdlib.h>
#include <complex.h> 
#include <math.h>
#include <string.h>
#include <sys/time.h>
#include "filters.h"
#include "CSEMkernel.h"

// for JNI:
#include <jni.h>
#include "au_csiro_JamesGunning_CSEM_TwoDinversion_CSEMkernel.h"

#define USE_PRIMITIVE_ARRAY_CRITICAL 0

#if USE_PRIMITIVE_ARRAY_CRITICAL
  #define GET_FLOATS     GetPrimitiveArrayCritical
  #define RELEASE_FLOATS ReleasePrimitiveArrayCritical
#else
  #define GET_FLOATS     GetFloatArrayElements
  #define RELEASE_FLOATS ReleaseFloatArrayElements
#endif

JNIEXPORT void JNICALL Java_au_csiro_JamesGunning_CSEM_TwoDinversion_CSEMkernel_forwardModelPlusJac
  (JNIEnv *env, jclass C,
   jint doJac,                                                      // 0 or 1 
   jint Nl, 
   jfloatArray thicks, jfloatArray anis_chisq, jfloatArray sigh,    // model		   
   jint type, jfloat range, jfloat freq, jfloat tHeight,            // info for single datum
   jfloatArray dm, jfloatArray g)
{
  float *thicks_ptr, *anis_chisq_ptr, *sigh_ptr; // model in
  float *dm_ptr,*g_ptr;                        // model out & Jacobian                         
  jboolean isCopy=JNI_FALSE;
  
  thicks_ptr = (*env)->GET_FLOATS(env,thicks, &isCopy);
  anis_chisq_ptr = (*env)->GET_FLOATS(env,anis_chisq, &isCopy);
  sigh_ptr = (*env)->GET_FLOATS(env,sigh, &isCopy);
  dm_ptr = (*env)->GET_FLOATS(env,dm, &isCopy);
  if (doJac) g_ptr = (*env)->GET_FLOATS(env,g, &isCopy);

  forwardModelPlusJac(doJac,                                           // 0 or 1 
					 Nl,thicks_ptr,anis_chisq_ptr,sigh_ptr,    // model		   
					 type,range,freq,tHeight,    // info for single datum
					  dm_ptr,g_ptr);


  /* release pointers */
  (*env)->RELEASE_FLOATS(env,thicks,thicks_ptr,0);
  (*env)->RELEASE_FLOATS(env,anis_chisq,anis_chisq_ptr,0);
  (*env)->RELEASE_FLOATS(env,sigh,sigh_ptr,0);
  (*env)->RELEASE_FLOATS(env,dm,dm_ptr,0);
  if (doJac) (*env)->RELEASE_FLOATS(env,g,g_ptr,0);

}


