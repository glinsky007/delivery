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

public interface ConjGradInterface
{
  /**
	 Routine to implement matrix x vector product.
	 @param transp set true if we want A^T
	 @param a[] workspace vector to compute the answer in
	 @param v[] vector v to multiply by A or A^T.
	 @@returns, in-situ:
	 a = A.v, or a = A^T.v if transp==true
  */
  void Av_product(boolean transp,double[] v,double[] a);
}