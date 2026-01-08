/* The copyright in this software is being made available under the BSD
 * License, included below. This software may be subject to other third party
 * and contributor rights, including patent rights, and no such rights are
 * granted under this license.
 *
 * Copyright (c) 2010-2024, ITU/ISO/IEC
 * All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *
 *  * Redistributions of source code must retain the above copyright notice,
 *    this list of conditions and the following disclaimer.
 *  * Redistributions in binary form must reproduce the above copyright notice,
 *    this list of conditions and the following disclaimer in the documentation
 *    and/or other materials provided with the distribution.
 *  * Neither the name of the ITU/ISO/IEC nor the names of its contributors may
 *    be used to endorse or promote products derived from this software without
 *    specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS
 * BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
 * CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
 * SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
 * INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
 * CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
 * ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF
 * THE POSSIBILITY OF SUCH DAMAGE.
 */

/** \file     EncAdaptiveLoopFilter.cpp
 \brief    estimation part of adaptive loop filter class
 */
#include "EncAdaptiveLoopFilter.h"

#include "CommonLib/Picture.h"
#include "CommonLib/CodingStructure.h"

#define AlfCtx(c) SubCtx( Ctx::Alf, c)

#include <algorithm>

#if MAX_NUM_CC_ALF_FILTERS>1
struct FilterIdxCount
{
  uint64_t count;
  uint8_t filterIdx;
};

bool compareCounts(FilterIdxCount a, FilterIdxCount b) { return a.count > b.count; }
#endif
#if JVET_AK0065_TALF
struct ParamApsIdAndCount
{
  TAlfFilterParam param;
  int apsId;
  int count;
};

bool compareCountsTALF(ParamApsIdAndCount a, ParamApsIdAndCount b) { return a.count > b.count; }
#endif
inline double essentiallyEqual(double a, double b)
{
  constexpr double REL_EPSILON = 0x1p-20;   // 2^-20 or about 1e-6
  constexpr double ABS_EPSILON = 0x1p-30;   // 2^-30 or about 1e-9
  return std::abs(a - b) < std::max(ABS_EPSILON, REL_EPSILON * std::max(std::abs(a), std::abs(b)));
}

void AlfCovariance::getClipMax(const AlfFilterShape& alfShape, AlfClipIdx* clip_max) const
{
  for( int k = 0; k < numCoeff-1; ++k )
  {
    clip_max[k] = 0;

    bool inc = true;
    while (inc && clip_max[k] + 1 < numBins && essentiallyEqual(y(clip_max[k] + 1, k), y(clip_max[k], k)))
    {
      for( int l = 0; inc && l < numCoeff; ++l )
      {
        if (!essentiallyEqual(E(clip_max[k], 0, k, l), E(clip_max[k] + 1, 0, k, l)))
        {
          inc = false;
        }
      }
      if( inc )
      {
        ++clip_max[k];
      }
    }
  }
  clip_max[numCoeff-1] = 0;
}

void AlfCovariance::reduceClipCost(const AlfFilterShape& alfShape, AlfClipIdx* clip) const
{
  for( int k = 0; k < numCoeff-1; ++k )
  {
    bool dec = true;
    while (dec && clip[k] > 0 && essentiallyEqual(y(clip[k] - 1, k), y(clip[k], k)))
    {
      for( int l = 0; dec && l < numCoeff; ++l )
      {
        if (!essentiallyEqual(E(clip[k], clip[l], k, l), E(clip[k] - 1, clip[l], k, l)))
        {
          dec = false;
        }
      }
      if( dec )
      {
        --clip[k];
      }
    }
  }
}

#if JVET_AF0177_ALF_COV_FLOAT
#if JVET_AD0222_ALF_RESI_CLASS
double AlfCovariance::optimizeFilter(const AlfFilterShape& alfShape, AlfClipIdx* clip, Ty f, bool optimizeClip, bool enableLessClip) const
#else
double AlfCovariance::optimizeFilter(const AlfFilterShape& alfShape, AlfClipIdx* clip, Ty f, bool optimizeClip) const
#endif
#elif JVET_AD0222_ALF_RESI_CLASS
double AlfCovariance::optimizeFilter(const AlfFilterShape& alfShape, AlfClipIdx* clip, double* f, bool optimizeClip, bool enableLessClip) const
#else
double AlfCovariance::optimizeFilter(const AlfFilterShape& alfShape, AlfClipIdx* clip, double* f, bool optimizeClip) const
#endif
{
  const int size = alfShape.numCoeff;
#if JVET_AK0065_TALF && !JVET_AE0139_ALF_IMPROVED_FIXFILTER
  AlfClipIdx clip_max[NUM_TALF_COEFF + 1];
#else
  AlfClipIdx clip_max[MAX_NUM_ALF_LUMA_COEFF];
#endif

  double err_best, err_last;

  TE kE;
  Ty ky;

  if (optimizeClip)
  {
    // Start by looking for min clipping that has no impact => max_clipping
    getClipMax(alfShape, clip_max);
    for (int k=0; k<size; ++k)
    {
      clip[k] = std::max(clip_max[k], clip[k]);
      clip[k] = std::min(clip[k], AlfClipIdx(numBins - 1));
    }
  }

  setEyFromClip( clip, kE, ky, size );

  gnsSolveByChol( kE, ky, f, size );
  err_best = calculateError( clip, f, size );

  int step = optimizeClip ? (numBins + 1) / 2 : 0;

#if JVET_AD0222_ALF_RESI_CLASS
  int iter = 0;
  while( enableLessClip ? step > 0 && iter < 32 : step > 0 )
  {
    iter++;
#else
  while( step > 0 )
  {
#endif
    double err_min = err_best;
    int idx_min = -1;
    int inc_min = 0;

    for( int k = 0; k < size-1; ++k )
    {
      if( clip[k] - step >= clip_max[k] )
      {
        clip[k] -= step;
        ky[k] = y(clip[k], k);
        for( int l = 0; l < size; l++ )
        {
#if JVET_AF0177_ALF_COV_FLOAT
          const float val = E(clip[k], clip[l], k, l);
#else
          const double val = E(clip[k], clip[l], k, l);
#endif
          kE[k][l]         = val;
          kE[l][k]         = val;
        }

        gnsSolveByChol( kE, ky, f, size );
        err_last = calculateError( clip, f, size );

        if( err_last < err_min )
        {
          err_min = err_last;
          idx_min = k;
          inc_min = -step;
        }
        clip[k] += step;
      }
      if( clip[k] + step < numBins )
      {
        clip[k] += step;
        ky[k] = y(clip[k], k);
        for( int l = 0; l < size; l++ )
        {
#if JVET_AF0177_ALF_COV_FLOAT
          const float val = E(clip[k], clip[l], k, l);
#else
          const double val = E(clip[k], clip[l], k, l);
#endif
          kE[k][l]         = val;
          kE[l][k]         = val;
        }

        gnsSolveByChol( kE, ky, f, size );
        err_last = calculateError( clip, f, size );

        if( err_last < err_min )
        {
          err_min = err_last;
          idx_min = k;
          inc_min = step;
        }
        clip[k] -= step;

      }
      ky[k] = y(clip[k], k);
      for( int l = 0; l < size; l++ )
      {
#if JVET_AF0177_ALF_COV_FLOAT
        const float val = E(clip[k], clip[l], k, l);
#else
        const double val = E(clip[k], clip[l], k, l);
#endif
        kE[k][l]         = val;
        kE[l][k]         = val;
      }
    }

    if( idx_min >= 0 )
    {
      err_best = err_min;
      clip[idx_min] += inc_min;
      ky[idx_min] = y(clip[idx_min], idx_min);
      for( int l = 0; l < size; l++ )
      {
#if JVET_AF0177_ALF_COV_FLOAT
        const float val = E(clip[idx_min], clip[l], idx_min, l);
#else
        const double val = E(clip[idx_min], clip[l], idx_min, l);
#endif
        kE[idx_min][l]   = val;
        kE[l][idx_min]   = val;
      }
    }
    else
    {
      --step;
    }
  }

  if (optimizeClip)
  {
    // test all max
    for( int k = 0; k < size-1; ++k )
    {
      clip_max[k] = 0;
    }
    TE kE_max;
    Ty ky_max;
    setEyFromClip( clip_max, kE_max, ky_max, size );

    gnsSolveByChol( kE_max, ky_max, f, size );
    err_last = calculateError( clip_max, f, size );
    if( err_last < err_best )
    {
      err_best = err_last;
      for (int k=0; k<size; ++k)
      {
        clip[k] = clip_max[k];
      }
    }
    else
    {
      // update clip to reduce coding cost
      reduceClipCost(alfShape, clip);

      // update f with best solution
      gnsSolveByChol( kE, ky, f, size );
    }
  }

  return err_best;
}

void AlfCovariance::calcInitErrorForCoeffs(double *cAc, double *cA, double *bc,  const AlfClipIdx *clip, const AlfCoeff *coeff, const int numCoeff, const int fractionalBits ) const
{
  const double factor = 1.0 / (1 << fractionalBits);

  *cAc = 0;
  *bc = 0;

  for (ptrdiff_t i = 0; i < numCoeff; i++)   // diagonal
  {
    double sum = 0;
    for (ptrdiff_t j = 0; j < numCoeff; j++)
    {
      sum += E(clip[i],clip[j],i,j) * coeff[j];
    }
    (*cAc) += sum * coeff[i];
    cA[i] = 2*sum;
    *bc += 2*coeff[i] * y(clip[i],i);
  }

  *cAc *= factor * factor;
  for (ptrdiff_t i = 0; i < numCoeff; i++)   // diagonal
  {
    cA[i] *= factor;
  }

  *bc *= factor;
}
void AlfCovariance::updateErrorForCoeffsDelta(double *cAc, double *cA, double *bc,  const AlfClipIdx *clip, const AlfCoeff *coeff, const int numCoeff, double cDelta, int modInd  ) const
{
  *cAc = (*cAc) + cDelta * cA[modInd] + cDelta * cDelta * E( clip[modInd], clip[modInd], modInd, modInd);
  for (int i = 0; i < numCoeff; i++) {
    cA[i] += 2 * cDelta * E( clip[modInd], clip[i], modInd, i);
  }
  (*bc) = (*bc) + 2 * y(clip[modInd], modInd) * cDelta;
}
double AlfCovariance::calcErrorForCoeffsDelta(double cAc, double *cA, double bc,  const AlfClipIdx *clip, const AlfCoeff *coeff, const int numCoeff, double cDelta, int modInd ) const
{
  double error;
  error = cAc - bc;
  error += cDelta * cA[modInd];
  error += cDelta * cDelta * E(clip[modInd],clip[modInd],modInd,modInd);
  error -= 2 * y(clip[modInd],modInd) * cDelta;

  return(error);
}

double AlfCovariance::calcErrorForCoeffs(const AlfClipIdx* clip, const AlfCoeff* coeff, const int numCoeff, const int fractionalBits) const
{
  const double factor = 1 << fractionalBits;

  double error = 0;

  for( int i = 0; i < numCoeff; i++ )   //diagonal
  {
    double sum = 0;
    for( int j = i + 1; j < numCoeff; j++ )
    {
      // E[j][i] = E[i][j], sum will be multiplied by 2 later
      sum += E(clip[i], clip[j], i, j) * coeff[j];
    }
    error += ((E(clip[i], clip[i], i, i) * coeff[i] + sum * 2) / factor - 2 * y(clip[i], i)) * coeff[i];
  }

  return error / factor;
}

double AlfCovariance::calcErrorForCcAlfCoeffs(const int16_t *coeff, const int numCoeff, const int bitDepth) const
{
  double factor = 1 << (bitDepth - 1);
  double error = 0;

  for (int i = 0; i < numCoeff; i++)   // diagonal
  {
    double sum = 0;
    for (int j = i + 1; j < numCoeff; j++)
    {
      // E[j][i] = E[i][j], sum will be multiplied by 2 later
      sum += E(0, 0, i, j) * coeff[j];
    }
    error += ((E(0, 0, i, i) * coeff[i] + sum * 2) / factor - 2 * y(0, i)) * coeff[i];
  }

  return error / factor;
}

#if JVET_AF0177_ALF_COV_FLOAT
double AlfCovariance::calculateError(const AlfClipIdx* clip, const Ty coeff, const int numCoeff) const
#else
double AlfCovariance::calculateError(const AlfClipIdx* clip, const double* coeff, const int numCoeff) const
#endif
{
  double sum = 0;
  for( int i = 0; i < numCoeff; i++ )
  {
    sum += coeff[i] * y(clip[i], i);
  }

  return pixAcc - sum;
}

double AlfCovariance::calculateError(const AlfClipIdx* clip) const
{
  Ty c;

  return optimizeFilter( clip, c, numCoeff );
}
//********************************
// Cholesky decomposition
//********************************

#define ROUND(a)  (((a) < 0)? (int)((a) - 0.5) : (int)((a) + 0.5))
#if JVET_AF0177_ALF_COV_FLOAT
#define REG              (0.0001f)
#define REG_SQR          (0.0000001f)
#else
#define REG              0.0001
#define REG_SQR          0.0000001
#endif

//Find filter coeff related
#if !ENABLE_SIMD_OPT_ALF_CHOLESKY
int AlfCovariance::gnsCholeskyDec( TE inpMatr, TE outMatr, int numEq ) const
{
  Ty invDiag;  /* Vector of the inverse of diagonal entries of outMatr */

  for( int i = 0; i < numEq; i++ )
  {
    for( int j = i; j < numEq; j++ )
    {
      /* Compute the scaling factor */
#if JVET_AF0177_ALF_COV_FLOAT
      float scale = inpMatr[i][j];
#else
      double scale = inpMatr[i][j];
#endif
      if( i > 0 )
      {
#if JVET_AK0123_ALF_COEFF_RESTRICTION
        for( int k = 0; k < i; k++ )
#else
        for( int k = i - 1; k >= 0; k-- )
#endif
        {
          scale -= outMatr[k][j] * outMatr[k][i];
        }
      }

      /* Compute i'th row of outMatr */
      if( i == j )
      {
        if( scale <= REG_SQR ) // if(scale <= 0 )  /* If inpMatr is singular */
        {
          return 0;
        }
        else              /* Normal operation */
        {
#if JVET_AF0177_ALF_COV_FLOAT
          invDiag[i] = 1.0f / (outMatr[i][i] = sqrt(scale));
#else
          invDiag[i] = 1.0 / ( outMatr[i][i] = sqrt( scale ) );
#endif
        }
      }
      else
      {
        outMatr[i][j] = scale * invDiag[i]; /* Upper triangular part          */
        outMatr[j][i] = 0.0;              /* Lower triangular part set to 0 */
      }
    }
  }
  return 1; /* Signal that Cholesky factorization is successfully performed */
}
#endif

#if JVET_AF0177_ALF_COV_FLOAT
void AlfCovariance::gnsTransposeBacksubstitution( TE U, Ty rhs, Ty x, int order ) const
#else
void AlfCovariance::gnsTransposeBacksubstitution( TE U, double* rhs, double* x, int order ) const
#endif
{
  /* Backsubstitution starts */
  x[0] = rhs[0] / U[0][0];               /* First row of U'                   */
  for( int i = 1; i < order; i++ )
  {         /* For the rows 1..order-1           */
#if JVET_AF0177_ALF_COV_FLOAT
    float sum = 0; //Holds backsubstitution from already handled rows
#else
    double sum = 0; //Holds backsubstitution from already handled rows
#endif

    for( int j = 0; j < i; j++ ) /* Backsubst already solved unknowns */
    {
      sum += x[j] * U[j][i];
    }

    x[i] = ( rhs[i] - sum ) / U[i][i];       /* i'th component of solution vect.  */
  }
}

#if JVET_AF0177_ALF_COV_FLOAT
void AlfCovariance::gnsBacksubstitution( TE R, Ty z, int size, Ty A ) const
#else
void AlfCovariance::gnsBacksubstitution( TE R, double* z, int size, double* A ) const
#endif
{
  size--;
  A[size] = z[size] / R[size][size];

  for( int i = size - 1; i >= 0; i-- )
  {
#if JVET_AF0177_ALF_COV_FLOAT
    float sum = 0;
#else
    double sum = 0;
#endif

    for( int j = i + 1; j <= size; j++ )
    {
      sum += R[i][j] * A[j];
    }

    A[i] = ( z[i] - sum ) / R[i][i];
  }
}

#if JVET_AF0177_ALF_COV_FLOAT
int AlfCovariance::gnsSolveByChol(const AlfClipIdx* clip, Ty x, int numEq) const
#else
int AlfCovariance::gnsSolveByChol(const AlfClipIdx* clip, double* x, int numEq) const
#endif
{
  TE LHS;
  Ty rhs;

  setEyFromClip( clip, LHS, rhs, numEq );
  return gnsSolveByChol( LHS, rhs, x, numEq );
}

#if JVET_AF0177_ALF_COV_FLOAT
int AlfCovariance::gnsSolveByChol( TE LHS, Ty rhs, Ty x, int numEq ) const
#else
int AlfCovariance::gnsSolveByChol( TE LHS, double* rhs, double *x, int numEq ) const
#endif
{
  Ty aux;     /* Auxiliary vector */
  TE U;    /* Upper triangular Cholesky factor of LHS */

  int res = 1;  // Signal that Cholesky factorization is successfully performed

                /* The equation to be solved is LHSx = rhs */

                /* Compute upper triangular U such that U'*U = LHS */
#if ENABLE_SIMD_OPT_ALF_CHOLESKY
  if( AdaptiveLoopFilter::m_fastCholeskyDec( LHS, U, numEq ) ) /* If Cholesky decomposition has been successful */
#else
  if( gnsCholeskyDec( LHS, U, numEq ) ) /* If Cholesky decomposition has been successful */
#endif  
  {
    /* Now, the equation is  U'*U*x = rhs, where U is upper triangular
    * Solve U'*aux = rhs for aux
    */
    gnsTransposeBacksubstitution( U, rhs, aux, numEq );

    /* The equation is now U*x = aux, solve it for x (new motion coefficients) */
    gnsBacksubstitution( U, aux, numEq, x );

  }
  else /* LHS was singular */
  {
    res = 0;

    /* Regularize LHS */
    for( int i = 0; i < numEq; i++ )
    {
      LHS[i][i] += REG;
    }

    /* Compute upper triangular U such that U'*U = regularized LHS */
#if ENABLE_SIMD_OPT_ALF_CHOLESKY
    res = AdaptiveLoopFilter::m_fastCholeskyDec( LHS, U, numEq );
#else
    res = gnsCholeskyDec( LHS, U, numEq );
#endif

    if( !res )
    {
#if JVET_AF0177_ALF_COV_FLOAT
      std::memset( x, 0, sizeof(float) * numEq );
#else
      std::memset( x, 0, sizeof( double )*numEq );
#endif
      return 0;
    }

    /* Solve  U'*aux = rhs for aux */
    gnsTransposeBacksubstitution( U, rhs, aux, numEq );

    /* Solve U*x = aux for x */
    gnsBacksubstitution( U, aux, numEq, x );
  }
  return res;
}
//////////////////////////////////////////////////////////////////////////////////////////

EncAdaptiveLoopFilter::EncAdaptiveLoopFilter()
  : m_CABACEstimator( nullptr )
{
  for( int i = 0; i < MAX_NUM_COMPONENT; i++ )
  {
    m_alfCovariance[i] = nullptr;
  }
  m_alfCovarianceFrame.fill(nullptr);
  m_filterCoeffSet = nullptr;
  m_filterClippSet = nullptr;

  m_alfCovarianceCcAlf[0] = nullptr;
  m_alfCovarianceCcAlf[1] = nullptr;
  m_alfCovarianceFrameCcAlf[0] = nullptr;
  m_alfCovarianceFrameCcAlf[1] = nullptr;

#if JVET_AK0065_TALF
  for(int shapeIdx = 0; shapeIdx < MAX_TALF_FILTER_SHAPE; shapeIdx++)
  {
    for(int tAlfMode = 0; tAlfMode < to_underlying(TAlfMode::NUM_TALF_MODE); tAlfMode++)
    {
      m_alfCovarianceTALF[shapeIdx][tAlfMode] = nullptr;
    }
  }
#endif  
}

void EncAdaptiveLoopFilter::create(const EncCfg* encCfg, const int picWidth, const int picHeight, const ChromaFormat chromaFormatIdc, const int maxCUWidth, const int maxCUHeight, const int maxCUDepth, const BitDepths& inputBitDepth, const BitDepths& internalBitDepth
  , const SPS* sps
#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF || JVET_AD0222_ALF_RESI_CLASS || JVET_AJ0188_CODING_INFO_CLASSIFICATION
                                 , bool createEncData
#endif
)
{
#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF || JVET_AD0222_ALF_RESI_CLASS || JVET_AJ0188_CODING_INFO_CLASSIFICATION
  if (!createEncData)
  {
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
    AdaptiveLoopFilter::create(picWidth, picHeight, chromaFormatIdc, maxCUWidth, maxCUHeight, maxCUDepth, inputBitDepth, 
      sps ,
    encCfg->getALFAllowPredefinedFilters());
#else
    AdaptiveLoopFilter::create(picWidth, picHeight, chromaFormatIdc, maxCUWidth, maxCUHeight, maxCUDepth, inputBitDepth);
#endif
#if JVET_AK0121_LOOPFILTERS_OFFSET_REFINEMENT
    m_offsetRefine.destroy();
    m_offsetRefine.create( ChromaFormat::_400, Area(0, 0, picWidth, picHeight), maxCUWidth, MAX_ALF_PADDING_SIZE, 0, false);
#endif
    return;
  }
#else
  AdaptiveLoopFilter::create(picWidth, picHeight, chromaFormatIdc, maxCUWidth, maxCUHeight, maxCUDepth, inputBitDepth);
#endif
  CHECK( encCfg == nullptr, "encCfg must not be null" );
  m_encCfg = encCfg;

#if JVET_AD0222_ALF_RESI_CLASS
  m_enableLessClip = encCfg->getIntraPeriod() == 1 ? false : true;
#endif

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  if( encCfg->getALFAllowPredefinedFilters() )
  {
    m_filterTypeTest[ChannelType::LUMA][ALF_FILTER_13_FIX_DB] = true;
    m_filterTypeTest[ChannelType::LUMA][ALF_FILTER_7] = false;
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
    m_filterTypeTest[ChannelType::CHROMA][ALF_FILTER_9_FIX] = true;
    m_filterTypeTest[ChannelType::CHROMA][ALF_FILTER_5] = false;
#else
    m_filterTypeTest[ChannelType::CHROMA][ALF_FILTER_9_FIX] = false;
    m_filterTypeTest[ChannelType::CHROMA][ALF_FILTER_5] = true;
#endif
  }
  else
  {
    m_filterTypeTest[ChannelType::LUMA][ALF_FILTER_13_FIX_DB] = false;
    m_filterTypeTest[ChannelType::LUMA][ALF_FILTER_7] = true;
    m_filterTypeTest[ChannelType::CHROMA][ALF_FILTER_9_FIX] = false;
    m_filterTypeTest[ChannelType::CHROMA][ALF_FILTER_5] = true;
  }
#endif
  for (const auto chType: { ChannelType::LUMA, ChannelType::CHROMA })
  {
    const int numClasses = isLuma(chType) ? MAX_NUM_ALF_CLASSES : ALF_MAX_NUM_ALTERNATIVES_CHROMA;

    m_alfCovarianceFrame[chType] = new AlfCovariance *[m_filterShapes[chType].size()];
    for (int i = 0; i != m_filterShapes[chType].size(); i++)
    {
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
      if( m_filterTypeTest[chType][m_filterShapes[chType][i].filterType] == false )
      {
        m_alfCovarianceFrame[chType][i] = nullptr;
      }
#endif
      m_alfCovarianceFrame[chType][i] = new AlfCovariance[numClasses];
      for( int k = 0; k < numClasses; k++ )
      {
        m_alfCovarianceFrame[chType][i][k].create(m_filterShapes[chType][i].numCoeff, ALF_NUM_CLIP_VALS[chType]);
      }
    }
  }

  for( int compIdx = 0; compIdx < MAX_NUM_COMPONENT; compIdx++ )
  {
    ChannelType chType = toChannelType( ComponentID( compIdx ) );
    int numClasses = compIdx ? 1 : MAX_NUM_ALF_CLASSES;
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
    int numClassifier = 1;
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
    if( compIdx == 0 )
    {
      numClassifier = ALF_NUM_CLASSIFIER;
    }
#endif
    m_alfCovariance[compIdx] = new AlfCovariance ***[m_filterShapes[chType].size()];
    for (int i = 0; i != m_filterShapes[chType].size(); i++)
    {
      if( m_filterTypeTest[chType][m_filterShapes[chType][i].filterType] == false )
      {
        m_alfCovariance[compIdx][i] = nullptr;
        continue;
      }
      m_alfCovariance[compIdx][i] = new AlfCovariance**[m_numCTUsInPic];
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
      int numStorage = numFixedFilters( encCfg, m_filterShapes[chType][i].filterType) * numClassifier;
#else
      int numStorage = numClassifier;
#endif
      for( int j = 0; j < m_numCTUsInPic; j++ )
      {
        m_alfCovariance[compIdx][i][j] = new AlfCovariance*[numStorage];
        for( int storeIdx = 0; storeIdx < numStorage; storeIdx++ )
        {
          if(m_encCfg->getALFAllowPredefinedFilters() == false && storeIdx >= ALF_NUM_CLASSIFIER)
          {
            m_alfCovariance[compIdx][i][j][storeIdx] = nullptr;
            continue;
          }
          m_alfCovariance[compIdx][i][j][storeIdx] = new AlfCovariance[numClasses];
          for( int l = 0; l < numClasses; l++ )
          {
            m_alfCovariance[compIdx][i][j][storeIdx][l].create(m_filterShapes[chType][i].numCoeff, ALF_NUM_CLIP_VALS[chType]);
          }
        }
      }      
    }
#else
    m_alfCovariance[compIdx] = new AlfCovariance **[m_filterShapes[chType].size()];

    for (int i = 0; i != m_filterShapes[chType].size(); i++)
    {
      m_alfCovariance[compIdx][i] = new AlfCovariance*[m_numCTUsInPic];
      for( int j = 0; j < m_numCTUsInPic; j++ )
      {
        m_alfCovariance[compIdx][i][j] = new AlfCovariance[numClasses];
        for( int k = 0; k < numClasses; k++ )
        {
          m_alfCovariance[compIdx][i][j][k].create(m_filterShapes[chType][i].numCoeff, ALF_NUM_CLIP_VALS[chType]);
        }
      }
    }
#endif
  }

  for (int i = 0; i != m_filterShapes[ChannelType::LUMA].size(); i++)
  {
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
    if (m_filterTypeTest[ChannelType::LUMA][m_filterShapes[ChannelType::LUMA][i].filterType] == false)
    {
      continue;
    }
#endif
    for (int j = 0; j <= MAX_NUM_ALF_CLASSES + 1; j++)
    {
      m_alfCovarianceMerged[i][j].create(m_filterShapes[ChannelType::LUMA][i].numCoeff, ALF_NUM_CLIP_VALS[ChannelType::LUMA]);
    }
  }

#if ALF_IMPROVEMENT
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  const int filterCoeffSize = std::max(ALF_MAX_NUM_ALTERNATIVES_LUMA, NUM_ALF_PRECISOIN);
  m_filterCoeffSet = new AlfCoeff* [std::max(filterCoeffSize * MAX_NUM_ALF_CLASSES, ALF_MAX_NUM_ALTERNATIVES_CHROMA)];
  m_filterClippSet = new AlfClipIdx* [std::max(filterCoeffSize * MAX_NUM_ALF_CLASSES, ALF_MAX_NUM_ALTERNATIVES_CHROMA)];
#else
  m_filterCoeffSet = new AlfCoeff* [std::max(ALF_MAX_NUM_ALTERNATIVES_LUMA * MAX_NUM_ALF_CLASSES, ALF_MAX_NUM_ALTERNATIVES_CHROMA)];
  m_filterClippSet = new AlfClipIdx* [std::max(ALF_MAX_NUM_ALTERNATIVES_LUMA * MAX_NUM_ALF_CLASSES, ALF_MAX_NUM_ALTERNATIVES_CHROMA)];
#endif
#elif JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  m_filterCoeffSet = new AlfCoeff* [std::max(NUM_ALF_PRECISOIN * MAX_NUM_ALF_CLASSES, ALF_MAX_NUM_ALTERNATIVES_CHROMA)];
  m_filterClippSet = new AlfClipIdx* [std::max(NUM_ALF_PRECISOIN * MAX_NUM_ALF_CLASSES, ALF_MAX_NUM_ALTERNATIVES_CHROMA)];
#else
  m_filterCoeffSet  = new AlfCoeff*[std::max(MAX_NUM_ALF_CLASSES, ALF_MAX_NUM_ALTERNATIVES_CHROMA)];
  m_filterClippSet  = new AlfClipIdx*[std::max(MAX_NUM_ALF_CLASSES, ALF_MAX_NUM_ALTERNATIVES_CHROMA)];
#endif

  for( int i = 0; i < MAX_NUM_ALF_CLASSES; i++ )
  {
#if ALF_IMPROVEMENT
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    for (int j = 0; j < filterCoeffSize; j++)
    {
      m_filterCoeffSet[i * filterCoeffSize + j] = new AlfCoeff[MAX_NUM_ALF_LUMA_COEFF];
      m_filterClippSet[i * filterCoeffSize + j] = new AlfClipIdx[MAX_NUM_ALF_LUMA_COEFF];
    }
#else
    for (int j = 0; j < ALF_MAX_NUM_ALTERNATIVES_LUMA; j++)
    {
      m_filterCoeffSet[i * ALF_MAX_NUM_ALTERNATIVES_LUMA + j] = new AlfCoeff[MAX_NUM_ALF_LUMA_COEFF];
      m_filterClippSet[i * ALF_MAX_NUM_ALTERNATIVES_LUMA + j] = new AlfClipIdx[MAX_NUM_ALF_LUMA_COEFF];
    }
#endif
#elif JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    for (int j = 0; j < NUM_ALF_PRECISOIN; j++)
    {
      m_filterCoeffSet[i * NUM_ALF_PRECISOIN + j] = new AlfCoeff[MAX_NUM_ALF_LUMA_COEFF];
      m_filterClippSet[i * NUM_ALF_PRECISOIN + j] = new AlfClipIdx[MAX_NUM_ALF_LUMA_COEFF];
    }
#else
    m_filterCoeffSet[i]  = new AlfCoeff[MAX_NUM_ALF_LUMA_COEFF];
    m_filterClippSet[i]  = new AlfClipIdx[MAX_NUM_ALF_LUMA_COEFF];
#endif
  }

#if ALF_IMPROVEMENT
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  int numCand = numFixedFilters( encCfg );
  for (int i = 0; i < ALF_NUM_FIXED_FILTER_SETS; i++)
  {
    for(int j = 0; j < numCand; j++)
    {
      m_ctbDistortionFixedFilter[i][j] = new double[m_numCTUsInPic];
    }
  }

  for( int i = 0; i < ALF_CTB_MAX_NUM_APS; i++ )
  {
    for( int j = 0; j< ALF_MAX_NUM_ALTERNATIVES_LUMA; j++ )
    {
      for(int k = 0; k < numCand; k++)
      {
        m_distCtbApsLuma[i][j][k] = new double[m_numCTUsInPic];
      }
    }
  }

  for( int i = 0; i < ALF_MAX_NUM_ALTERNATIVES_LUMA; i++ )
  {
    for (int k = 0; k < numCand; k++)
    {
      m_distCtbLumaNewFilt[i][k] = new double[m_numCTUsInPic];
    }
  }
#else
  for (int i = 0; i < ALF_NUM_FIXED_FILTER_SETS; i++)
  {
    m_ctbDistortionFixedFilter[i] = new double[m_numCTUsInPic];
  }

  for( int i = 0; i < ALF_CTB_MAX_NUM_APS; i++ )
  {
    for( int j = 0; j< ALF_MAX_NUM_ALTERNATIVES_LUMA; j++ )
    {
      m_distCtbApsLuma[i][j] = new double[m_numCTUsInPic];
    }
  }

  for( int i = 0; i < ALF_MAX_NUM_ALTERNATIVES_LUMA; i++ )
  {
    m_distCtbLumaNewFilt[i] = new double[m_numCTUsInPic];
  }
#endif
#else

  m_ctbDistortionFixedFilter = new double[m_numCTUsInPic];
#endif
  for (int comp = 0; comp < MAX_NUM_COMPONENT; comp++)
  {
    m_ctbDistortionUnfilter[comp] = new double[m_numCTUsInPic];
    m_indexTmpVec[comp].resize(m_numCTUsInPic);
    m_indexTmp[comp] = m_indexTmpVec[comp].data();
  }
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
  m_indexTmp1 = new AlfMode[m_numCTUsInPic];
#endif
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
  m_isLowDelayConfig = encCfg->getIntraPeriod() == -1 ? true : false;
  m_reuseCondition = m_isLowDelayConfig ? (m_picWidth > 1280 && m_picHeight > 720) : true;
#endif
#if !JVET_AE0139_ALF_IMPROVED_FIXFILTER
  memset(m_clipDefaultEnc, 0, sizeof(m_clipDefaultEnc));
#endif
  m_apsIdCcAlfStart[0] = MAX_NUM_APS(ApsType::ALF);
  m_apsIdCcAlfStart[1] = MAX_NUM_APS(ApsType::ALF);
  for( int compIdx = 1; compIdx < MAX_NUM_COMPONENT; compIdx++ )
  {
    m_alfCovarianceCcAlf[compIdx - 1]      = new AlfCovariance*[m_filterShapesCcAlf[compIdx - 1].size()];
    m_alfCovarianceFrameCcAlf[compIdx - 1] = new AlfCovariance[m_filterShapesCcAlf[compIdx - 1].size()];
    for( int i = 0; i != m_filterShapesCcAlf[compIdx-1].size(); i++ )
    {
      m_alfCovarianceFrameCcAlf[compIdx - 1][i].create(m_filterShapesCcAlf[compIdx - 1][i].numCoeff, 1);

      m_alfCovarianceCcAlf[compIdx - 1][i] = new AlfCovariance[m_numCTUsInPic];
      for (int k = 0; k < m_numCTUsInPic; k++)
      {
        m_alfCovarianceCcAlf[compIdx - 1][i][k].create(m_filterShapesCcAlf[compIdx - 1][i].numCoeff, 1);
      }
    }
  }
  m_trainingCovControl   = new uint8_t[m_numCTUsInPic];
  for ( int i = 0; i < MAX_NUM_CC_ALF_FILTERS; i++ )
  {
    m_trainingDistortion[i] = new uint64_t[m_numCTUsInPic];
  }
  m_filterControl         = new uint8_t[m_numCTUsInPic];
  m_bestFilterControl     = new uint8_t[m_numCTUsInPic];
  m_bestFilterCount = 0;
  uint32_t area           = (picWidth >> getComponentScaleX(COMPONENT_Cb, chromaFormatIdc))
                  * (picHeight >> getComponentScaleY(COMPONENT_Cb, chromaFormatIdc));
  m_bufOrigin             = ( Pel* ) xMalloc( Pel, area );
  m_buf                   = new PelBuf(m_bufOrigin, picWidth >> getComponentScaleX(COMPONENT_Cb, chromaFormatIdc),
                                       picWidth >> getComponentScaleX(COMPONENT_Cb, chromaFormatIdc),
                                       picHeight >> getComponentScaleY(COMPONENT_Cb, chromaFormatIdc));
  m_lumaSwingGreaterThanThresholdCount = new uint64_t[m_numCTUsInPic];
  m_chromaSampleCountNearMidPoint = new uint64_t[m_numCTUsInPic];
#if JVET_AK0065_TALF
  m_sseCost = nullptr;

  if(m_encCfg->getUseTalf())
  {
    for (int j = 0; j < TALF_CTB_MAX_NUM_APS; j++)
    {
      for ( int i = 0; i < MAX_NUM_TALF_FILTERS; i++ )
      {
        m_talfDistortion[j][i] = new uint64_t[m_numCTUsInPic];
      }
    }
    const int numCoeff = NUM_TALF_COEFF + 1;
    for(int shapeIdx = 0; shapeIdx < MAX_TALF_FILTER_SHAPE; shapeIdx++)
    {
      for(int tAlfMode = 0; tAlfMode < to_underlying(TAlfMode::NUM_TALF_MODE); tAlfMode++)
      {
        m_alfCovarianceFrameTALF[shapeIdx][tAlfMode].create(numCoeff, ALF_NUM_CLIP_VALS[ChannelType::LUMA]);
        m_alfCovarianceTALF[shapeIdx][tAlfMode] = new AlfCovariance[m_numCTUsInPic];
        for (int j = 0; j < m_numCTUsInPic; j++)
        {
          m_alfCovarianceTALF[shapeIdx][tAlfMode][j].create(numCoeff, ALF_NUM_CLIP_VALS[ChannelType::LUMA]);
        }
      }
    }
    m_sseCost = new RdCost;
    for(int i = 0; i < 2; i++)
    {
      m_tempSaveTALF[i].destroy();
      m_tempSaveTALF[i].create(m_chromaFormat, Area(0, 0, picWidth, picHeight));
    }
  }
  else
  {
    for (int j = 0; j < TALF_CTB_MAX_NUM_APS; j++)
    {
      for (int i = 0; i < MAX_NUM_TALF_FILTERS; i++)
      {
        m_talfDistortion[j][i] = nullptr;
      }
    }
    for (int shapeIdx = 0; shapeIdx < MAX_TALF_FILTER_SHAPE; shapeIdx++)
    {
      for (int tAlfMode = 0; tAlfMode < to_underlying(TAlfMode::NUM_TALF_MODE); tAlfMode++)
      {
        m_alfCovarianceTALF[shapeIdx][tAlfMode] = nullptr;
      }
    }        
  }
#endif
}

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
void EncAdaptiveLoopFilter::destroy(bool destroyEncData)
#else
void EncAdaptiveLoopFilter::destroy()
#endif
{
  if (!m_created)
  {
    return;
  }
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  // !m_created guarantees common data, encoder data is guaranteed by create/destroy before/after ALFProcess
  if (!destroyEncData)
  {
    AdaptiveLoopFilter::destroy();
#if JVET_AK0121_LOOPFILTERS_OFFSET_REFINEMENT
    m_offsetRefine.destroy();
#endif
    return;
  }
#endif

  for (const auto chType: { ChannelType::LUMA, ChannelType::CHROMA })
  {
    if (m_alfCovarianceFrame[chType])
    {
      int numClasses = chType == ChannelType::CHROMA ? 1 : MAX_NUM_ALF_CLASSES;
      for (int i = 0; i != m_filterShapes[chType].size(); i++)
      {
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
        if (m_alfCovarianceFrame[chType][i] == nullptr)
        {
          continue;
        }
#endif
        for( int k = 0; k < numClasses; k++ )
        {
          m_alfCovarianceFrame[chType][i][k].destroy();
        }
        delete[] m_alfCovarianceFrame[chType][i];
        m_alfCovarianceFrame[chType][i] = nullptr;
      }
      delete[] m_alfCovarianceFrame[chType];
      m_alfCovarianceFrame[chType] = nullptr;
    }
  }

  for( int compIdx = 0; compIdx < MAX_NUM_COMPONENT; compIdx++ )
  {
    if( m_alfCovariance[compIdx] )
    {
      ChannelType chType = toChannelType( ComponentID( compIdx ) );
      int numClasses = compIdx ? 1 : MAX_NUM_ALF_CLASSES;
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
      int numClassifier = 1;
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
      if( compIdx == 0 )
      {
        numClassifier = ALF_NUM_CLASSIFIER;;
      }
#endif
      for (int i = 0; i != m_filterShapes[chType].size(); i++)
      {        
        if( m_alfCovariance[compIdx][i] )
        {
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
          int numStorage = numFixedFilters(m_encCfg, m_filterShapes[chType][i].filterType) * numClassifier;
#else
          int numStorage = numClassifier;
#endif
          for( int j = 0; j < m_numCTUsInPic; j++ )
          {
            for( int storeIdx = 0; storeIdx < numStorage; storeIdx++ )
            {
              if( m_alfCovariance[compIdx][i][j][storeIdx] )
              {
                for( int l = 0; l < numClasses; l++ )
                {
                  m_alfCovariance[compIdx][i][j][storeIdx][l].destroy();
                }
                delete[] m_alfCovariance[compIdx][i][j][storeIdx];
                m_alfCovariance[compIdx][i][j][storeIdx] = nullptr;
              }
            }
            delete[] m_alfCovariance[compIdx][i][j];
            m_alfCovariance[compIdx][i][j] = nullptr;
          }      
          delete[] m_alfCovariance[compIdx][i];
          m_alfCovariance[compIdx][i] = nullptr;
        }
      }
#else
      for (int i = 0; i != m_filterShapes[chType].size(); i++)
      {
        for( int j = 0; j < m_numCTUsInPic; j++ )
        {
          for( int k = 0; k < numClasses; k++ )
          {
            m_alfCovariance[compIdx][i][j][k].destroy();
          }
          delete[] m_alfCovariance[compIdx][i][j];
          m_alfCovariance[compIdx][i][j] = nullptr;

        }
        delete[] m_alfCovariance[compIdx][i];
        m_alfCovariance[compIdx][i] = nullptr;

      }
#endif
      delete[] m_alfCovariance[compIdx];
      m_alfCovariance[compIdx] = nullptr;
    }
  }

  for (int i = 0; i != m_filterShapes[ChannelType::LUMA].size(); i++)
  {
    for (int j = 0; j <= MAX_NUM_ALF_CLASSES + 1; j++)
    {
      m_alfCovarianceMerged[i][j].destroy();
    }
  }

  if( m_filterCoeffSet )
  {
#if ALF_IMPROVEMENT
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    const int filterCoeffSize = std::max(ALF_MAX_NUM_ALTERNATIVES_LUMA, NUM_ALF_PRECISOIN);
    for( int i = 0; i < MAX_NUM_ALF_CLASSES * filterCoeffSize; i++ )
#else
    for( int i = 0; i < MAX_NUM_ALF_CLASSES * ALF_MAX_NUM_ALTERNATIVES_LUMA; i++ )
#endif
#elif JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    for( int i = 0; i < MAX_NUM_ALF_CLASSES * NUM_ALF_PRECISOIN; i++ )
#else
    for( int i = 0; i < MAX_NUM_ALF_CLASSES; i++ )
#endif
    {
      delete[] m_filterCoeffSet[i];
      m_filterCoeffSet[i] = nullptr;
    }
    delete[] m_filterCoeffSet;
    m_filterCoeffSet = nullptr;
  }

  if( m_filterClippSet )
  {
#if ALF_IMPROVEMENT
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    const int filterCoeffSize = std::max(ALF_MAX_NUM_ALTERNATIVES_LUMA, NUM_ALF_PRECISOIN);
    for( int i = 0; i < MAX_NUM_ALF_CLASSES * filterCoeffSize; i++ )
#else
    for( int i = 0; i < MAX_NUM_ALF_CLASSES * ALF_MAX_NUM_ALTERNATIVES_LUMA; i++ )
#endif
#elif JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    for( int i = 0; i < MAX_NUM_ALF_CLASSES * NUM_ALF_PRECISOIN; i++ )
#else
    for( int i = 0; i < MAX_NUM_ALF_CLASSES; i++ )
#endif
    {
      delete[] m_filterClippSet[i];
      m_filterClippSet[i] = nullptr;
    }
    delete[] m_filterClippSet;
    m_filterClippSet = nullptr;
  }

#if ALF_IMPROVEMENT
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  int numCand = numFixedFilters(m_encCfg);
  for (int i = 0; i < ALF_NUM_FIXED_FILTER_SETS; i++)
  {
    for (int j = 0; j < numCand; j++)
    {
      if (m_ctbDistortionFixedFilter[i][j])
      {
        delete[] m_ctbDistortionFixedFilter[i][j];
        m_ctbDistortionFixedFilter[i][j] = nullptr;
      }
    }
  }

  for( int i = 0; i < ALF_CTB_MAX_NUM_APS; i++ )
  {
    for( int j = 0; j< ALF_MAX_NUM_ALTERNATIVES_LUMA; j++ )
    {
      for(int k = 0; k < numCand; k++)
      {
        delete[] m_distCtbApsLuma[i][j][k];
        m_distCtbApsLuma[i][j][k] = nullptr;
      }
    }
  }

  for( int i = 0; i < ALF_MAX_NUM_ALTERNATIVES_LUMA; i++ )
  {
    for (int k = 0; k < numCand; k++)
    {
      delete[] m_distCtbLumaNewFilt[i][k];
      m_distCtbLumaNewFilt[i][k] = nullptr;
    }
  }
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
  if( m_indexTmp1 )
  {
    delete[] m_indexTmp1;
    m_indexTmp1 = nullptr;
  }
#endif
#else
  for( int i = 0; i < ALF_CTB_MAX_NUM_APS; i++ )
  {
    for( int j = 0; j< ALF_MAX_NUM_ALTERNATIVES_LUMA; j++ )
    {
      if( m_distCtbApsLuma[i][j] )
      {
        delete[] m_distCtbApsLuma[i][j];
        m_distCtbApsLuma[i][j] = nullptr;
      }
    }
  }

  for( int i = 0; i < ALF_MAX_NUM_ALTERNATIVES_LUMA; i++ )
  {
    if( m_distCtbLumaNewFilt[i] )
    {
      delete[] m_distCtbLumaNewFilt[i];
      m_distCtbLumaNewFilt[i] = nullptr;
    }
  }

  for( int i = 0; i < ALF_NUM_FIXED_FILTER_SETS; i++ )
  {
    if( m_ctbDistortionFixedFilter[i] )
    {
      delete[] m_ctbDistortionFixedFilter[i];
      m_ctbDistortionFixedFilter[i] = nullptr;
    }
  }
#endif
#else

  delete[] m_ctbDistortionFixedFilter;
  m_ctbDistortionFixedFilter = nullptr;
#endif
  for (int comp = 0; comp < MAX_NUM_COMPONENT; comp++)
  {
    delete[] m_ctbDistortionUnfilter[comp];
    m_ctbDistortionUnfilter[comp] = nullptr;
  }

  for (int compIdx = 1; compIdx < MAX_NUM_COMPONENT; compIdx++)
  {
    if (m_alfCovarianceFrameCcAlf[compIdx - 1])
    {
      for (int i = 0; i != m_filterShapesCcAlf[compIdx - 1].size(); i++)
      {
        m_alfCovarianceFrameCcAlf[compIdx - 1][i].destroy();
      }
      delete[] m_alfCovarianceFrameCcAlf[compIdx - 1];
      m_alfCovarianceFrameCcAlf[compIdx - 1] = nullptr;
    }

    if (m_alfCovarianceCcAlf[compIdx - 1])
    {
      for (int i = 0; i != m_filterShapesCcAlf[compIdx - 1].size(); i++)
      {
        for (int k = 0; k < m_numCTUsInPic; k++)
        {
          m_alfCovarianceCcAlf[compIdx - 1][i][k].destroy();
        }
        delete[] m_alfCovarianceCcAlf[compIdx - 1][i];
      }
      delete[] m_alfCovarianceCcAlf[compIdx - 1];
      m_alfCovarianceCcAlf[compIdx - 1] = nullptr;
    }
  }

  if (m_trainingCovControl)
  {
    delete[] m_trainingCovControl;
    m_trainingCovControl = nullptr;
  }

  for ( int i = 0; i < MAX_NUM_CC_ALF_FILTERS; i++ )
  {
    if (m_trainingDistortion[i])
    {
      delete[] m_trainingDistortion[i];
      m_trainingDistortion[i] = nullptr;
    }
  }

  if (m_filterControl)
  {
    delete[] m_filterControl;
    m_filterControl = nullptr;
  }

  if (m_bestFilterControl)
  {
    delete[] m_bestFilterControl;
    m_bestFilterControl = nullptr;
  }

  if (m_bufOrigin)
  {
    xFree(m_bufOrigin);
    m_bufOrigin = nullptr;
  }

  if (m_buf)
  {
    delete m_buf;
    m_buf = nullptr;
  }

  if (m_lumaSwingGreaterThanThresholdCount)
  {
    delete[] m_lumaSwingGreaterThanThresholdCount;
    m_lumaSwingGreaterThanThresholdCount = nullptr;
  }
  if (m_chromaSampleCountNearMidPoint)
  {
    delete[] m_chromaSampleCountNearMidPoint;
    m_chromaSampleCountNearMidPoint = nullptr;
  }
#if JVET_AK0065_TALF
  for (int j = 0; j < TALF_CTB_MAX_NUM_APS; j++)
  {
    for ( int i = 0; i < MAX_NUM_TALF_FILTERS; i++ )
    {
      if ( m_talfDistortion[j][i] )
      {
        delete[] m_talfDistortion[j][i];
        m_talfDistortion[j][i] = nullptr;
      }
    }
  }
  for(int shapeIdx = 0; shapeIdx < MAX_TALF_FILTER_SHAPE; shapeIdx++)
  {
    for(int tAlfMode = 0; tAlfMode < to_underlying(TAlfMode::NUM_TALF_MODE); tAlfMode++)
    {
      m_alfCovarianceFrameTALF[shapeIdx][tAlfMode].destroy();
      if (m_alfCovarianceTALF[shapeIdx][tAlfMode])
      {
        for (int k = 0; k < m_numCTUsInPic; k++)
        {
          m_alfCovarianceTALF[shapeIdx][tAlfMode][k].destroy();
        }
        delete[] m_alfCovarianceTALF[shapeIdx][tAlfMode];
        m_alfCovarianceTALF[shapeIdx][tAlfMode] = nullptr;
      }
    }
  }
  if(m_sseCost)
  {
    delete m_sseCost;
    m_sseCost = nullptr;
  }
  for(int i = 0; i < 2; i++)
  {
    m_tempSaveTALF[i].destroy();
  }
#endif
#if !JVET_AE0139_ALF_IMPROVED_FIXFILTER
  AdaptiveLoopFilter::destroy();
#endif
}

void EncAdaptiveLoopFilter::initCABACEstimator(CABACEncoder *cabacEncoder, CtxPool *ctxPool, Slice *pcSlice, ParameterSetMap<APS> *apsMap
#if JVET_AK0065_TALF
  , ParameterSetMap<APS>* talfApsMap
#endif
)
{
#if JVET_AK0065_TALF
  m_talfApsMap = talfApsMap;
#endif
  m_apsMap = apsMap;
  m_CABACEstimator = cabacEncoder->getCABACEstimator( pcSlice->getSPS() );
  m_ctxPool        = ctxPool;
  m_CABACEstimator->initCtxModels( *pcSlice );
  m_CABACEstimator->resetBits();
}

void EncAdaptiveLoopFilter::xSetupCcAlfAPS( CodingStructure &cs )
{
  if (m_ccAlfFilterParam.ccAlfFilterEnabled[COMPONENT_Cb - 1])
  {
    int  ccAlfCbApsId = cs.slice->getCcAlfCbApsId();
    APS *aps          = m_apsMap->getPS(cs.slice->getCcAlfCbApsId());
    if (aps == nullptr)
    {
      aps = m_apsMap->allocatePS(ccAlfCbApsId);
      aps->setTemporalId(cs.slice->getTLayer());
    }
    aps->getCcAlfAPSParam().ccAlfFilterEnabled[COMPONENT_Cb - 1] = 1;
#if JVET_AH0057_CCALF_COEFF_PRECISION
    aps->getCcAlfAPSParam().ccAlfCoeffPrec[COMPONENT_Cb - 1] = m_ccAlfFilterParam.ccAlfCoeffPrec[COMPONENT_Cb - 1];
#endif
    aps->getCcAlfAPSParam().ccAlfFilterCount[COMPONENT_Cb - 1] = m_ccAlfFilterParam.ccAlfFilterCount[COMPONENT_Cb - 1];
    for ( int filterIdx = 0; filterIdx < MAX_NUM_CC_ALF_FILTERS; filterIdx++ )
    {
      aps->getCcAlfAPSParam().ccAlfFilterIdxEnabled[COMPONENT_Cb - 1][filterIdx] =
        m_ccAlfFilterParam.ccAlfFilterIdxEnabled[COMPONENT_Cb - 1][filterIdx];
      std::copy_n(m_ccAlfFilterParam.ccAlfCoeff[COMPONENT_Cb - 1][filterIdx], MAX_NUM_CC_ALF_CHROMA_COEFF,
                  aps->getCcAlfAPSParam().ccAlfCoeff[COMPONENT_Cb - 1][filterIdx]);
    }
    aps->setAPSId(ccAlfCbApsId);
    aps->setAPSType(ApsType::ALF);
    if (m_reuseApsId[COMPONENT_Cb - 1] < 0)
    {
      aps->getCcAlfAPSParam().newCcAlfFilter[COMPONENT_Cb - 1] = 1;
      m_apsMap->setChangedFlag(ccAlfCbApsId, true);
      aps->setTemporalId(cs.slice->getTLayer());
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
      if ((!cs.slice->getAlfEnabledFlag(COMPONENT_Cb) && !cs.slice->getAlfEnabledFlag(COMPONENT_Cr)) || cs.slice->getAlfApsIdChroma() != ccAlfCbApsId)
      {
        aps->getAlfAPSParam().newFilterFlag[ChannelType::CHROMA] = 0;
      }
#endif
    }
    cs.slice->setCcAlfCbEnabledFlag(true);
  }
  else
  {
    cs.slice->setCcAlfCbEnabledFlag(false);
  }
  if (m_ccAlfFilterParam.ccAlfFilterEnabled[COMPONENT_Cr - 1])
  {
    int  ccAlfCrApsId = cs.slice->getCcAlfCrApsId();
    APS *aps          = m_apsMap->getPS(cs.slice->getCcAlfCrApsId());
    if (aps == nullptr)
    {
      aps = m_apsMap->allocatePS(ccAlfCrApsId);
      aps->setTemporalId(cs.slice->getTLayer());
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
      if ((!cs.slice->getAlfEnabledFlag(COMPONENT_Cb) && !cs.slice->getAlfEnabledFlag(COMPONENT_Cr)) || cs.slice->getAlfApsIdChroma() != ccAlfCrApsId)
      {
        aps->getAlfAPSParam().newFilterFlag[ChannelType::CHROMA] = 0;
      }
#endif
    }
    aps->getCcAlfAPSParam().ccAlfFilterEnabled[COMPONENT_Cr - 1] = 1;
#if JVET_AH0057_CCALF_COEFF_PRECISION
    aps->getCcAlfAPSParam().ccAlfCoeffPrec[COMPONENT_Cr - 1] = m_ccAlfFilterParam.ccAlfCoeffPrec[COMPONENT_Cr - 1];
#endif
    aps->getCcAlfAPSParam().ccAlfFilterCount[COMPONENT_Cr - 1] = m_ccAlfFilterParam.ccAlfFilterCount[COMPONENT_Cr - 1];
    for ( int filterIdx = 0; filterIdx < MAX_NUM_CC_ALF_FILTERS; filterIdx++ )
    {
      aps->getCcAlfAPSParam().ccAlfFilterIdxEnabled[COMPONENT_Cr - 1][filterIdx] =
        m_ccAlfFilterParam.ccAlfFilterIdxEnabled[COMPONENT_Cr - 1][filterIdx];
      std::copy_n(m_ccAlfFilterParam.ccAlfCoeff[COMPONENT_Cr - 1][filterIdx], MAX_NUM_CC_ALF_CHROMA_COEFF,
                  aps->getCcAlfAPSParam().ccAlfCoeff[COMPONENT_Cr - 1][filterIdx]);
    }
    aps->setAPSId(ccAlfCrApsId);
    if (m_reuseApsId[COMPONENT_Cr - 1] < 0)
    {
      aps->getCcAlfAPSParam().newCcAlfFilter[COMPONENT_Cr - 1] = 1;
      m_apsMap->setChangedFlag(ccAlfCrApsId, true);
      aps->setTemporalId(cs.slice->getTLayer());
    }
    aps->setAPSType(ApsType::ALF);
    cs.slice->setCcAlfCrEnabledFlag(true);
  }
  else
  {
    cs.slice->setCcAlfCrEnabledFlag(false);
  }
}

void EncAdaptiveLoopFilter::ALFProcess(CodingStructure& cs, const double *lambdas
#if ENABLE_QPA
                                       , const double lambdaChromaWeight
#endif
                                       , Picture* pcPic, uint32_t numSliceSegments
                                      )
{
  // IRAP AU is assumed
  if( ( cs.slice->getPendingRasInit() || cs.slice->isIDRorBLA() || ( cs.slice->getNalUnitType() == NAL_UNIT_CODED_SLICE_CRA && m_encCfg->getCraAPSreset() ) ) )
  {
    memset(cs.slice->getAlfAPSs(), 0, sizeof(*cs.slice->getAlfAPSs())*ALF_CTB_MAX_NUM_APS);
    m_apsIdStart = m_encCfg->getALFAPSIDShift() + m_encCfg->getMaxNumALFAPS();

    m_apsMap->clearActive();
    for (int i = m_encCfg->getALFAPSIDShift(); i < m_encCfg->getALFAPSIDShift() + m_encCfg->getMaxNumALFAPS(); i++)
    {
      APS *alfAPS = m_apsMap->getPS(i);
      m_apsMap->clearChangedFlag(i);
      if (alfAPS)
      {
        alfAPS->getAlfAPSParam().reset();
        alfAPS->getCcAlfAPSParam().reset();
        alfAPS = nullptr;
      }
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
      g_pictureControlInfo[i].reset();
#endif
    }
#if JVET_AK0065_TALF
    if(cs.sps->getUseTAlf())
    {
      memset(cs.slice->getTAlfAPSs(), 0, sizeof(*cs.slice->getTAlfAPSs()) * TALF_CTB_MAX_NUM_APS);
      m_talfApsIdStart = m_encCfg->getTalfApsIdShift() + m_encCfg->getMaxNumTalfAps();

      for (int i = m_encCfg->getTalfApsIdShift(); i < m_encCfg->getTalfApsIdShift() + m_encCfg->getMaxNumTalfAps(); i++)
      {
        APS* talfAPS = m_talfApsMap->getPS(i);
        m_talfApsMap->clearChangedFlag(i);
        if (talfAPS)
        {
          talfAPS->getTAlfAPSParam().reset();
          talfAPS = nullptr;
        }
      }
    }  
#endif
  }
#if JVET_AI0084_ALF_RESIDUALS_SCALING
  resetAlfScalePrev( *cs.slice );
  cs.slice->setAlfScaleChroma( 1, 0 );
  cs.slice->setAlfScaleChroma( 2, 0 );
  setAlfScaleMode( cs.sps->getAlfScaleMode() );
  cs.slice->resetAlfScale();
#endif
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
  cs.slice->setAlfReuseFlag(COMPONENT_Cb, false);
  cs.slice->setAlfReuseFlag(COMPONENT_Cr, false);
  cs.slice->setCcalfReuseFlag(COMPONENT_Cb, false);
  cs.slice->setCcalfReuseFlag(COMPONENT_Cr, false);
#endif
  AlfParam alfParam;
  alfParam.reset();
  const TempCtx ctxStart(m_ctxPool, AlfCtx(m_CABACEstimator->getCtx()));

  const TempCtx ctxStartCcAlf(m_ctxPool, SubCtx(Ctx::CcAlfFilterControlFlag, m_CABACEstimator->getCtx()));
#if JVET_AK0065_TALF
  const TempCtx ctxStartTAlf(m_ctxPool, SubCtx(Ctx::TAlfFilterControlFlag, m_CABACEstimator->getCtx()));
#endif
  // set available filter shapes
  alfParam.filterShapes = &m_filterShapes;

  // set clipping range
  m_clpRngs = cs.slice->getClpRngs();

  // set CTU ALF enable flags, it was already reset before ALF process
  for( int compIdx = 0; compIdx < MAX_NUM_COMPONENT; compIdx++ )
  {
    m_modes[compIdx] = cs.picture->getAlfModes(compIdx);
  }

  // reset ALF parameters
  alfParam.reset();
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  cs.slice->setAlfFixedFilterSetIndex(COMPONENT_Y, -1);
  cs.slice->setAlfFixedFilterSetIndex(COMPONENT_Cb, -1);
  cs.slice->setAlfFixedFilterSetIndex(COMPONENT_Cr, -1);
#endif
  int shiftLuma          = 2 * DISTORTION_PRECISION_ADJUSTMENT(m_inputBitDepth[ChannelType::LUMA]);
  int shiftChroma        = 2 * DISTORTION_PRECISION_ADJUSTMENT(m_inputBitDepth[ChannelType::CHROMA]);
  m_lambda[COMPONENT_Y] = lambdas[COMPONENT_Y] * double(1 << shiftLuma);
  m_lambda[COMPONENT_Cb] = lambdas[COMPONENT_Cb] * double(1 << shiftChroma);
  m_lambda[COMPONENT_Cr] = lambdas[COMPONENT_Cr] * double(1 << shiftChroma);
#if JVET_AI0058_ALF_RELAXED_RDO_LUMA
  if (pcPic->temporalId > 0)
  {
    m_lambda[COMPONENT_Y] *= 0.75;
  }
#endif
#if JVET_AL0153_ALF_CCCM
  PelUnitBuf orgYuv = cs.slice->getLfCccmEnabledFlag() ? *m_newOrgBuf : (m_encCfg->getAlfTrueOrg() ? cs.getTrueOrgBuf() : cs.getOrgBuf());
#else
  PelUnitBuf orgYuv = m_encCfg->getAlfTrueOrg() ? cs.getTrueOrgBuf() : cs.getOrgBuf();
#endif

  m_tempBuf.copyFrom( cs.getRecoBuf() );
  PelUnitBuf recYuv = m_tempBuf.getBuf( cs.area );
#if JVET_X0071_LONGER_CCALF && !JVET_AE0139_ALF_IMPROVED_FIXFILTER
#if JVET_AA0095_ALF_MIRRORED_PADDING
  recYuv.mirrorBorderPel( MAX_ALF_PADDING_SIZE );
#else
  recYuv.extendBorderPel( MAX_ALF_PADDING_SIZE );
#endif
#else
#if JVET_AA0095_ALF_MIRRORED_PADDING
  recYuv.mirrorBorderPel( MAX_ALF_FILTER_LENGTH >> 1 );
#else
  recYuv.extendBorderPel( MAX_ALF_FILTER_LENGTH >> 1 );
#endif
#endif
#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF
  PelUnitBuf recYuvBeforeDb = m_tempBufBeforeDb.getBuf( cs.area );
#if JVET_AA0095_ALF_MIRRORED_PADDING
  recYuvBeforeDb.mirrorBorderPel( NUM_DB_PAD );
#else
  recYuvBeforeDb.extendBorderPel( NUM_DB_PAD );
#endif
  const CPelBuf& recYuvBeforeDbLuma = recYuvBeforeDb.get(COMPONENT_Y);
#endif
#if JVET_AD0222_ALF_RESI_CLASS || JVET_AJ0188_CODING_INFO_CLASSIFICATION || JVET_AF0197_CCALF_LUMA_RESI_INPUT \
  || JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
  PelUnitBuf resiYuv = m_tempBufResi.getBuf( UnitArea( ChromaFormat::_400, cs.area.blocks[COMPONENT_Y] ) );
#if JVET_AA0095_ALF_MIRRORED_PADDING
  resiYuv.mirrorBorderPel( MAX_ALF_FILTER_LENGTH >> 1 );
#else
  resiYuv.extendBorderPel( MAX_ALF_FILTER_LENGTH >> 1 );
#endif
#endif
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION || JVET_AK0091_LAPLACIAN_INFO_IN_ALF
  PelUnitBuf recYuvCodingInfo = m_tempBufCodingInfo.getBuf( cs.area );
#endif
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
  int scaleX = getChannelTypeScaleX(ChannelType::CHROMA, m_chromaFormat);
  int scaleY = getChannelTypeScaleY(ChannelType::CHROMA, m_chromaFormat);
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
  PelUnitBuf recYuvGauss = m_tempBufGaussFilter.getBuf( cs.area );
#endif

  // derive classification
  const CPelBuf& recLuma = recYuv.get( COMPONENT_Y );
  const PreCalcValues& pcv = *cs.pcv;
  bool clipTop = false, clipBottom = false, clipLeft = false, clipRight = false;
  int numHorVirBndry = 0, numVerVirBndry = 0;
  int horVirBndryPos[] = { 0, 0, 0 };
  int verVirBndryPos[] = { 0, 0, 0 };

  for( int yPos = 0; yPos < pcv.lumaHeight; yPos += pcv.maxCUHeight )
  {
    for( int xPos = 0; xPos < pcv.lumaWidth; xPos += pcv.maxCUWidth )
    {
      const int width = ( xPos + pcv.maxCUWidth > pcv.lumaWidth ) ? ( pcv.lumaWidth - xPos ) : pcv.maxCUWidth;
      const int height = ( yPos + pcv.maxCUHeight > pcv.lumaHeight ) ? ( pcv.lumaHeight - yPos ) : pcv.maxCUHeight;
      int rasterSliceAlfPad = 0;
      if (isCrossedByVirtualBoundaries( cs, xPos, yPos, width, height, clipTop, clipBottom, clipLeft, clipRight, numHorVirBndry, numVerVirBndry, horVirBndryPos, verVirBndryPos, rasterSliceAlfPad ) )
      {
        int yStart = yPos;
        for( int i = 0; i <= numHorVirBndry; i++ )
        {
          const int yEnd = i == numHorVirBndry ? yPos + height : horVirBndryPos[i];
          const int h = yEnd - yStart;
          const bool clipT = ( i == 0 && clipTop ) || ( i > 0 ) || ( yStart == 0 );
          const bool clipB = ( i == numHorVirBndry && clipBottom ) || ( i < numHorVirBndry ) || ( yEnd == pcv.lumaHeight );
          int xStart = xPos;
          for( int j = 0; j <= numVerVirBndry; j++ )
          {
            const int xEnd = j == numVerVirBndry ? xPos + width : verVirBndryPos[j];
            const int w = xEnd - xStart;
            const bool clipL = ( j == 0 && clipLeft ) || ( j > 0 ) || ( xStart == 0 );
            const bool clipR = ( j == numVerVirBndry && clipRight ) || ( j < numVerVirBndry ) || ( xEnd == pcv.lumaWidth );
            const int wBuf = w + (clipL ? 0 : MAX_ALF_PADDING_SIZE) + (clipR ? 0 : MAX_ALF_PADDING_SIZE);
            const int hBuf = h + (clipT ? 0 : MAX_ALF_PADDING_SIZE) + (clipB ? 0 : MAX_ALF_PADDING_SIZE);
            PelUnitBuf buf = m_tempBuf2.subBuf( UnitArea( cs.area.chromaFormat, Area( 0, 0, wBuf, hBuf ) ) );
            buf.copyFrom( recYuv.subBuf( UnitArea( cs.area.chromaFormat, Area( xStart - (clipL ? 0 : MAX_ALF_PADDING_SIZE), yStart - (clipT ? 0 : MAX_ALF_PADDING_SIZE), wBuf, hBuf ) ) ) );
            // pad top-left unavailable samples for raster slice
            if ( xStart == xPos && yStart == yPos && ( rasterSliceAlfPad & 1 ) )
            {
              buf.padBorderPel( MAX_ALF_PADDING_SIZE, 1 );
            }

            // pad bottom-right unavailable samples for raster slice
            if ( xEnd == xPos + width && yEnd == yPos + height && ( rasterSliceAlfPad & 2 ) )
            {
              buf.padBorderPel( MAX_ALF_PADDING_SIZE, 2 );
            }
#if JVET_AA0095_ALF_MIRRORED_PADDING
            buf.mirrorBorderPel( MAX_ALF_PADDING_SIZE );
#else
            buf.extendBorderPel( MAX_ALF_PADDING_SIZE );
#endif
            buf = buf.subBuf( UnitArea ( cs.area.chromaFormat, Area( clipL ? 0 : MAX_ALF_PADDING_SIZE, clipT ? 0 : MAX_ALF_PADDING_SIZE, w, h ) ) );

            const Area blkSrc( 0, 0, w, h );
            const Area blkDst( xStart, yStart, w, h );
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
            PaddingInfo paddingInfo( true, xStart, xPos, xEnd, yStart, yPos, yEnd, wBuf, hBuf, rasterSliceAlfPad, width, height, clipL, clipR, clipT, clipB ); 
            PelUnitBuf bufDb = padSubBuf(cs, m_tempBufBeforeDb, m_tempBufBeforeDb2, m_chromaFormat, paddingInfo, false);
#if JVET_AD0222_ALF_RESI_CLASS || JVET_AJ0188_CODING_INFO_CLASSIFICATION || JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
            PelUnitBuf bufResi = padSubBuf(cs, m_tempBufResi, m_tempBufResi2, ChromaFormat::_400, paddingInfo, false);
#endif
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION
            PelUnitBuf bufCodingInfo = padSubBuf(cs, m_tempBufCodingInfo, m_tempBufCodingInfo2, ChromaFormat::_400, paddingInfo, false);
            calcAlfLumaCodingInfoBlk(cs, m_classifierCodingInfo, blkDst, blkSrc, buf.get(COMPONENT_Y), 2, 2, m_inputBitDepth[ChannelType::LUMA], bufResi.get(COMPONENT_Y), m_laplacian[0], bufCodingInfo.get(COMPONENT_Y) );
#endif
            deriveClassification( m_classifier, 
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
            ALF_NUM_CLASSIFIER, 
#endif
            buf.get(COMPONENT_Y)
#if JVET_AD0222_ALF_RESI_CLASS
            , bufResi.get(COMPONENT_Y)
#endif
            , bufDb.get(COMPONENT_Y), 0, m_encCfg->getALFAllowPredefinedFilters(), cs, -1, blkDst, blkSrc);

#else
            deriveClassification( m_classifier, buf.get(COMPONENT_Y), blkDst, blkSrc );
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
            deriveGaussResults(cs, buf.get(COMPONENT_Y), bufDb.get(COMPONENT_Y), recYuvGauss.get(COMPONENT_Y), blkDst, blkSrc, m_clpRngs.comp[COMPONENT_Y], m_alfClippingValues[ChannelType::LUMA].data() );
#endif

            xStart = xEnd;
          }

          yStart = yEnd;
        }
      }
      else
      {
        Area blk( xPos, yPos, width, height );
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION
        calcAlfLumaCodingInfoBlk(cs, m_classifierCodingInfo, blk, blk, recYuv.get(COMPONENT_Y), 2, 2, m_inputBitDepth[ChannelType::LUMA], resiYuv.get(COMPONENT_Y), m_laplacian[0], recYuvCodingInfo.get(COMPONENT_Y) );
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
        deriveClassification( m_classifier, 
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
          ALF_NUM_CLASSIFIER, 
#endif          
          recLuma
#if JVET_AD0222_ALF_RESI_CLASS
          , resiYuv.get(COMPONENT_Y)
#endif
          , recYuvBeforeDb.get(COMPONENT_Y), 0, m_encCfg->getALFAllowPredefinedFilters(), cs, -1, blk, blk);
#else
        deriveClassification( m_classifier, recLuma, blk, blk );
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
        deriveGaussResults(cs, recYuv.get(COMPONENT_Y), recYuvBeforeDb.get(COMPONENT_Y), recYuvGauss.get(COMPONENT_Y), blk, blk, m_clpRngs.comp[COMPONENT_Y], m_alfClippingValues[ChannelType::LUMA].data() );
#endif
      }
    }
  }

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  if( m_encCfg->getALFAllowPredefinedFilters() )
  {
    for( int fixedFilterSetIdx = 0; fixedFilterSetIdx < NUM_FIX_CANDIDATES; fixedFilterSetIdx++ )
    {
#if JVET_AA0095_ALF_MIRRORED_PADDING
      m_fixedFilterPel[fixedFilterSetIdx].get(COMPONENT_Y).mirrorBorderPel(ALF_PADDING_SIZE_FIXED_RESULTS);
#else
      m_fixedFilterPel[fixedFilterSetIdx].get(COMPONENT_Y).extendBorderPel(ALF_PADDING_SIZE_FIXED_RESULTS);
#endif
    }
    for( int yPos = 0; yPos < pcv.lumaHeight; yPos += pcv.maxCUHeight )
    {
      for( int xPos = 0; xPos < pcv.lumaWidth; xPos += pcv.maxCUWidth )
      {
        const int width = ( xPos + pcv.maxCUWidth > pcv.lumaWidth ) ? ( pcv.lumaWidth - xPos ) : pcv.maxCUWidth;
        const int height = ( yPos + pcv.maxCUHeight > pcv.lumaHeight ) ? ( pcv.lumaHeight - yPos ) : pcv.maxCUHeight;
        int rasterSliceAlfPad = 0;
        if( isCrossedByVirtualBoundaries( cs, xPos, yPos, width, height, clipTop, clipBottom, clipLeft, clipRight, numHorVirBndry, numVerVirBndry, horVirBndryPos, verVirBndryPos, rasterSliceAlfPad ) )
        {
          int yStart = yPos;
          for( int i = 0; i <= numHorVirBndry; i++ )
          {
            const int yEnd = i == numHorVirBndry ? yPos + height : horVirBndryPos[i];
            const int h = yEnd - yStart;
            const bool clipT = ( i == 0 && clipTop ) || ( i > 0 ) || ( yStart == 0 );
            const bool clipB = ( i == numHorVirBndry && clipBottom ) || ( i < numHorVirBndry ) || ( yEnd == pcv.lumaHeight );
            int xStart = xPos;
            for( int j = 0; j <= numVerVirBndry; j++ )
            {
              const int xEnd = j == numVerVirBndry ? xPos + width : verVirBndryPos[j];
              const int w = xEnd - xStart;
              const bool clipL = ( j == 0 && clipLeft ) || ( j > 0 ) || ( xStart == 0 );
              const bool clipR = ( j == numVerVirBndry && clipRight ) || ( j < numVerVirBndry ) || ( xEnd == pcv.lumaWidth );
              const int wBuf = w + ( clipL ? 0 : MAX_ALF_PADDING_SIZE ) + ( clipR ? 0 : MAX_ALF_PADDING_SIZE );
              const int hBuf = h + ( clipT ? 0 : MAX_ALF_PADDING_SIZE ) + ( clipB ? 0 : MAX_ALF_PADDING_SIZE );
              const Area blkSrc( 0, 0, w, h );
              const Area blkDst( xStart, yStart, w, h );
              PaddingInfo paddingInfo( true, xStart, xPos, xEnd, yStart, yPos, yEnd, wBuf, hBuf, rasterSliceAlfPad, width, height, clipL, clipR, clipT, clipB ); 
              PelUnitBuf buf = padSubBuf(cs, m_tempBuf, m_tempBuf2, ChromaFormat::_400, paddingInfo, false);
              PelUnitBuf bufDb = padSubBuf(cs, m_tempBufBeforeDb, m_tempBufBeforeDb2, ChromaFormat::_400, paddingInfo, false);
              PelUnitBuf bufF0 = padSubBuf(cs, m_fixedFilterPel[0], m_tempBufFixedFilter[0], ChromaFormat::_400, paddingInfo, false);
              deriveFixedFilterResults( m_classifier, buf.get(COMPONENT_Y), bufDb.get(COMPONENT_Y), bufF0.get(COMPONENT_Y), blkDst, blkSrc, cs, 1, 0);
              bufF0 = padSubBuf(cs, m_fixedFilterPel[1], m_tempBufFixedFilter[1], ChromaFormat::_400, paddingInfo, false);
              deriveFixedFilterResults( m_classifier, buf.get(COMPONENT_Y), bufDb.get(COMPONENT_Y), bufF0.get(COMPONENT_Y), blkDst, blkSrc, cs, 1, 1);
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
              if (m_encCfg->getALFAllowPredefinedFilters())
              {
                const Area blkSrcChroma(0, 0, w >> scaleX, h >> scaleY);
                const Area blkDstChroma(xStart >> scaleX, yStart >> scaleY, w >> scaleX, h >> scaleY);
                deriveFixedFilterChroma(m_classifier, m_fixedFilterPel, recYuv, recYuvBeforeDb, blkDstChroma, blkSrcChroma, cs, MAX_NUM_COMPONENT);
              }
#endif
              xStart = xEnd;
            }
            yStart = yEnd;
          }
        }
        else
        {
          Area blk(xPos, yPos, width, height);
          deriveFixedFilterResults( m_classifier, recLuma, recYuvBeforeDbLuma, m_fixedFilterPel[0].get(COMPONENT_Y), blk, blk, cs, 1, 0);
          deriveFixedFilterResults( m_classifier, recLuma, recYuvBeforeDbLuma, m_fixedFilterPel[1].get(COMPONENT_Y), blk, blk, cs, 1, 1);
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
          if (m_encCfg->getALFAllowPredefinedFilters())
          {
            Area blkChroma(xPos >> scaleX, yPos >> scaleY, width >> scaleX, height >> scaleY);
            deriveFixedFilterChroma(m_classifier, m_fixedFilterPel, recYuv, recYuvBeforeDb, blkChroma, blkChroma, cs, MAX_NUM_COMPONENT);
          }
#endif
        }
      }
    }

    for( int fixedFilterSetIdx = NUM_FIX_CANDIDATES; fixedFilterSetIdx < NUM_FIX_SETS_STORAGE; fixedFilterSetIdx++ )
    {
#if JVET_AA0095_ALF_MIRRORED_PADDING
      m_fixedFilterPel[fixedFilterSetIdx].get(COMPONENT_Y).mirrorBorderPel(ALF_PADDING_SIZE_FIXED_RESULTS);
#else
      m_fixedFilterPel[fixedFilterSetIdx].get(COMPONENT_Y).extendBorderPel(ALF_PADDING_SIZE_FIXED_RESULTS);
#endif
    }

    for (int fixedFilterSetIdx = 0; fixedFilterSetIdx < NUM_FIX_CANDIDATES; fixedFilterSetIdx++)
    {
#if JVET_AA0095_ALF_MIRRORED_PADDING
      m_fixedFilterPel[fixedFilterSetIdx].get(COMPONENT_Cb).mirrorBorderPel(ALF_PADDING_SIZE_FIXED_RESULTS);
      m_fixedFilterPel[fixedFilterSetIdx].get(COMPONENT_Cr).mirrorBorderPel(ALF_PADDING_SIZE_FIXED_RESULTS);
#else
      m_fixedFilterPel[fixedFilterSetIdx].get(COMPONENT_Cb).extendBorderPel(ALF_PADDING_SIZE_FIXED_RESULTS);
      m_fixedFilterPel[fixedFilterSetIdx].get(COMPONENT_Cr).extendBorderPel(ALF_PADDING_SIZE_FIXED_RESULTS);
#endif
    }
  }
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  deriveBestFixedFilterIdx( orgYuv, cs );
#endif
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
#if JVET_AA0095_ALF_MIRRORED_PADDING
  recYuvGauss.get(COMPONENT_Y).mirrorBorderPel(ALF_PADDING_SIZE_GAUSS);
#else
  recYuvGauss.get(COMPONENT_Y).extendBorderPel(ALF_PADDING_SIZE_GAUSS);
#endif
#endif

  // get CTB stats for filtering
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  if( m_alfWSSD )
  {
    if( !cs.slice->isIntra() )
    {
      deriveStatsForFiltering<true, true>( orgYuv, recYuv, cs );
    }
    else
    {
      deriveStatsForFiltering<true, false>( orgYuv, recYuv, cs );
    }
  }
  else
  {
    if( !cs.slice->isIntra())
    {
      deriveStatsForFiltering<false, true>( orgYuv, recYuv, cs );
    }
    else
    {
      deriveStatsForFiltering<false, false>( orgYuv, recYuv, cs );
    }
  }
#else
  deriveStatsForFiltering( orgYuv, recYuv, cs );
#endif

  AlfMode *indexPtr = cs.slice->getPic()->getAlfModes(COMPONENT_Y);
  for (int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++)
  {
    indexPtr[ctbIdx] = AlfMode::LUMA0;
  }
  // consider using new filter (only)
  alfParam.newFilterFlag[ChannelType::LUMA]   = true;
  alfParam.newFilterFlag[ChannelType::CHROMA] = true;
  cs.slice->setNumAlfApsIdsLuma(1); // Only new filter for RD cost optimization
  // derive filter (luma)
  firstPass(cs, alfParam, orgYuv, recYuv, cs.getRecoBuf(), ChannelType::LUMA
#if ENABLE_QPA
            ,
            lambdaChromaWeight
#endif
  );

  // derive filter (chroma)
  if (!(m_encCfg->getMaxNumALFAPS() == 0) && isChromaEnabled(cs.pcv->chrFormat)) // Find ALF parameters for chroma if ALF APS is enabled
  {
    firstPass(cs, alfParam, orgYuv, recYuv, cs.getRecoBuf(), ChannelType::CHROMA
#if ENABLE_QPA
              ,
              lambdaChromaWeight
#endif
    );
  }

  // let alfEncoderCtb decide now
  alfParam.newFilterFlag.fill(false);
  cs.slice->setNumAlfApsIdsLuma(0);
  m_CABACEstimator->getCtx() = AlfCtx(ctxStart);
  alfEncoderCtb(cs, alfParam
#if ENABLE_QPA
    , lambdaChromaWeight
#endif
  );

  for (int s = 0; s < numSliceSegments; s++)
  {
    if (pcPic->slices[s]->isLossless())
    {
      for (uint32_t ctuIdx = 0; ctuIdx < pcPic->slices[s]->getNumCtuInSlice(); ctuIdx++)
      {
        uint32_t ctuRsAddr = pcPic->slices[s]->getCtuAddrInSlice(ctuIdx);
        m_modes[COMPONENT_Y][ctuRsAddr]  = AlfMode::OFF;
        m_modes[COMPONENT_Cb][ctuRsAddr] = AlfMode::OFF;
        m_modes[COMPONENT_Cr][ctuRsAddr] = AlfMode::OFF;
      }
    }
  }

  alfReconstructor(cs, recYuv);

#if JVET_AI0084_ALF_RESIDUALS_SCALING
  if( cs.sps->getAlfScaleMode() )
  {
    alfCorrection( cs, orgYuv, recYuv, true );
    alfCorrection( cs, orgYuv, recYuv );
  }
#endif

  // Do not transmit CC ALF if it is unchanged
  if (cs.slice->getAlfEnabledFlag(COMPONENT_Y))
  {
    for (int32_t lumaAlfApsId : cs.slice->getAlfApsIdsLuma())
    {
      APS *aps = (lumaAlfApsId >= 0) ? m_apsMap->getPS(lumaAlfApsId) : nullptr;
      if (aps && m_apsMap->getChangedFlag(lumaAlfApsId))
      {
        aps->getCcAlfAPSParam().newCcAlfFilter[0] = false;
          aps->getCcAlfAPSParam().newCcAlfFilter[1] = false;
      }
    }
  }
  int chromaAlfApsId = ( cs.slice->getAlfEnabledFlag(COMPONENT_Cb) || cs.slice->getAlfEnabledFlag(COMPONENT_Cr) ) ? cs.slice->getAlfApsIdChroma() : -1;
  APS *aps            = (chromaAlfApsId >= 0) ? m_apsMap->getPS(chromaAlfApsId) : nullptr;
  if (aps && m_apsMap->getChangedFlag(chromaAlfApsId))
  {
    aps->getCcAlfAPSParam().newCcAlfFilter[0] = false;
    aps->getCcAlfAPSParam().newCcAlfFilter[1] = false;
  }

  if (!cs.slice->getSPS()->getCCALFEnabledFlag())
  {
#if JVET_AI0084_ALF_RESIDUALS_SCALING
    if( cs.slice->getAlfResidualScaleEnabledFlag() )
    {
      storeAlfScalePrev( cs, *cs.slice );
    }
    alfCorrectionChroma( cs, recYuv );
#endif
    return;
  }
#if !JVET_AI0166_CCALF_CHROMA_SAO_INPUT && !JVET_AI0084_ALF_RESIDUALS_SCALING
  m_tempBuf.get(COMPONENT_Cb).copyFrom(cs.getRecoBuf().get(COMPONENT_Cb));
  m_tempBuf.get(COMPONENT_Cr).copyFrom(cs.getRecoBuf().get(COMPONENT_Cr));
#endif
  recYuv = m_tempBuf.getBuf(cs.area);
#if JVET_AA0095_ALF_MIRRORED_PADDING
  recYuv.mirrorBorderPel(MAX_ALF_FILTER_LENGTH >> 1);
#else
  recYuv.extendBorderPel(MAX_ALF_FILTER_LENGTH >> 1);
#endif

  deriveStatsForCcAlfFiltering(orgYuv, recYuv, COMPONENT_Cb, m_numCTUsInWidth, cs);
  deriveStatsForCcAlfFiltering(orgYuv, recYuv, COMPONENT_Cr, m_numCTUsInWidth, cs);
  initDistortionCcalf();

  m_CABACEstimator->getCtx() = SubCtx(Ctx::CcAlfFilterControlFlag, ctxStartCcAlf);
  deriveCcAlfFilter(cs, COMPONENT_Cb, orgYuv, recYuv, cs.getRecoBuf());
  m_CABACEstimator->getCtx() = SubCtx(Ctx::CcAlfFilterControlFlag, ctxStartCcAlf);
  deriveCcAlfFilter(cs, COMPONENT_Cr, orgYuv, recYuv, cs.getRecoBuf());

  xSetupCcAlfAPS(cs);

  for (int compIdx = 1; compIdx < getNumberValidComponents(cs.pcv->chrFormat); compIdx++)
  {
    ComponentID compID     = ComponentID(compIdx);
    if (m_ccAlfFilterParam.ccAlfFilterEnabled[compIdx - 1])
    {
      applyCcAlfFilter(cs, compID, cs.getRecoBuf().get(compID), recYuv, m_ccAlfFilterControl[compIdx - 1],
                       m_ccAlfFilterParam.ccAlfCoeff[compIdx - 1], -1
#if JVET_AH0057_CCALF_COEFF_PRECISION
                     , m_ccAlfFilterParam.ccAlfCoeffPrec[compIdx - 1]
#endif
                      );
    }
  }
#if JVET_AI0084_ALF_RESIDUALS_SCALING
  if( cs.slice->getAlfResidualScaleEnabledFlag() )
  {
    storeAlfScalePrev(cs, *cs.slice);
  }
  alfCorrectionChroma( cs, recYuv );
#endif
#if JVET_AK0065_TALF
  for(int i = 0; i < m_numCTUsInPic; i++)
  {
    m_tAlfCtbControl[i].reset();
  }
  TAlfControl talfControl;
  cs.slice->setTAlfControl(talfControl);
  if( cs.sps->getUseTAlf() && !cs.slice->isIntra() )
  {
    getRefPics(cs);
    const ComponentID compId = COMPONENT_Y;
    PelUnitBuf bestRec = m_tempSaveTALF[0].getBuf( cs.area );
    PelUnitBuf recTALF = m_tempSaveTALF[1].getBuf( cs.area );
    bestRec.get(compId).copyFrom(cs.getRecoBuf(compId));
    deriveStatsForTAlfFilter(cs, compId, orgYuv, recYuv);
    double bestCost = getRecoDist(orgYuv, bestRec, compId, cs);
    std::vector<CandTALF> talfCandList;
    CandTALF bestCand;
    m_CABACEstimator->getCtx() = SubCtx(Ctx::TAlfFilterControlFlag, ctxStartTAlf);
    deriveTAlfFilter(cs, compId, talfCandList);
    for (CandTALF cand: talfCandList)
    {
      recTALF.get(compId).copyFrom(cs.getRecoBuf(compId));
      applyTAlfFilter(cs, compId, recTALF, recYuv, cand.params, cand.talfCtbParam.data(), cand.talfControl);
      double cost = getRecoDist(orgYuv, recTALF, compId, cs) + cand.rate * m_lambda[compId];
      if (cost < bestCost)
      {
        bestCost = cost;
        bestCand = cand;
        bestRec.get(compId).copyFrom(recTALF.get(compId));
      }
    }
    setTAlfAPS( cs, bestCand );
    if(bestCand.talfControl.enabledFlag)
    {
      cs.getRecoBuf(compId).copyFrom(bestRec.get(compId));
    }
  }
#endif
}

double EncAdaptiveLoopFilter::deriveCtbAlfEnableFlags(CodingStructure &cs, const int shapeIdx, ChannelType channel,
#if ENABLE_QPA
                                                      const double chromaWeight,
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
                                                      int fixedFilterSetIdx, 
#endif
                                                      const int numClasses, const int numCoeff, double &distUnfilter)
{
  TempCtx           ctxTempStart(m_ctxPool);
  TempCtx           ctxTempBest(m_ctxPool);
  TempCtx           ctxTempAltStart(m_ctxPool);
  TempCtx           ctxTempAltBest(m_ctxPool);
  const ComponentID compIDFirst = isLuma( channel ) ? COMPONENT_Y : COMPONENT_Cb;
  const ComponentID compIDLast = isLuma( channel ) ? COMPONENT_Y : COMPONENT_Cr;
#if ALF_IMPROVEMENT
  const int numAlts = isLuma(channel) ? m_alfParamTemp.numAlternativesLuma : m_alfParamTemp.numAlternativesChroma;
#else
  const int numAlts = isLuma( channel ) ? 1 : m_alfParamTemp.numAlternativesChroma;
#endif

  double cost = 0;
  distUnfilter = 0;

  setSliceEnabledFlag(m_alfParamTemp, channel, true);
#if ENABLE_QPA
  CHECK ((chromaWeight > 0.0) && (cs.slice->getFirstCtuRsAddrInSlice() != 0), "incompatible start CTU address, must be 0");
#endif

  reconstructCoeff(m_alfParamTemp, channel, true, isLuma(channel));
  for (int altIdx = 0; altIdx < numAlts; altIdx++)
  {
    for (int classIdx = 0; classIdx < (isLuma(channel) ? MAX_NUM_ALF_CLASSES : 1); classIdx++)
    {
#if ALF_IMPROVEMENT
      int storeIdx = altIdx * numClasses + classIdx;
#endif
      for (int i = 0; i < (isLuma(channel) ? MAX_NUM_ALF_LUMA_COEFF : MAX_NUM_ALF_CHROMA_COEFF); i++)
      {
#if ALF_IMPROVEMENT
        m_filterCoeffSet[storeIdx][i] = isLuma(channel) ? m_coeffFinal[altIdx][classIdx * MAX_NUM_ALF_LUMA_COEFF + i] : m_chromaCoeffFinal[altIdx][i];
        m_filterClippSet[storeIdx][i] = isLuma(channel) ? m_clippFinal[altIdx][classIdx * MAX_NUM_ALF_LUMA_COEFF + i] : m_chromaClippFinal[altIdx][i];
#else
        m_filterCoeffSet[isLuma(channel) ? classIdx : altIdx][i] = isLuma(channel) ? m_coeffFinal[classIdx * MAX_NUM_ALF_LUMA_COEFF + i] : m_chromaCoeffFinal[altIdx][i];
        m_filterClippSet[isLuma(channel) ? classIdx : altIdx][i] = isLuma(channel) ? m_clippFinal[classIdx * MAX_NUM_ALF_LUMA_COEFF + i] : m_chromaClippFinal[altIdx][i];
#endif
      }
    }
  }

  for( int ctuIdx = 0; ctuIdx < m_numCTUsInPic; ctuIdx++ )
  {
    for( int compID = compIDFirst; compID <= compIDLast; compID++ )
    {
#if ENABLE_QPA
      const double ctuLambda = chromaWeight > 0.0 ? (isLuma (channel) ? cs.picture->m_uEnerHpCtu[ctuIdx] : cs.picture->m_uEnerHpCtu[ctuIdx] / chromaWeight) : m_lambda[compID];
#else
      const double ctuLambda = m_lambda[compID];
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
      double distUnfilterCtu = m_ctbDistortionUnfilter[compID][ctuIdx];
#else
      double distUnfilterCtu = getUnfilteredDistortion(m_alfCovariance[compID][shapeIdx][ctuIdx], numClasses);
#endif
      ctxTempStart = AlfCtx( m_CABACEstimator->getCtx() );
      m_CABACEstimator->resetBits();
      m_modes[compID][ctuIdx] = isLuma(channel) ? AlfMode::LUMA0 : AlfMode::CHROMA0;
      m_CABACEstimator->codeAlfCtuEnableFlag( cs, ctuIdx, compID, &m_alfParamTemp );
      if( isLuma( channel ) )
      {
        // Evaluate cost of signaling filter set index for convergence of filters enabled flag / filter derivation
        assert( cs.slice->getNumAlfApsIdsLuma() == 1 );
#if ALF_IMPROVEMENT
        m_CABACEstimator->codeAlfCtuFilterIndex(cs, ctuIdx, AlfMode::LUMA0);
#else
        m_CABACEstimator->codeAlfCtuFilterIndex(cs, ctuIdx, m_alfParamTemp.enabledFlag[COMPONENT_Y]);
#endif
      }
      double costOn = distUnfilterCtu + ctuLambda * FRAC_BITS_SCALE * m_CABACEstimator->getEstFracBits();

      ctxTempBest = AlfCtx( m_CABACEstimator->getCtx() );
#if !ALF_IMPROVEMENT
      if( isLuma( channel ) )
      {
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
        costOn += getFilteredDistortion(m_alfCovariance[compID][shapeIdx][ctuIdx], numClasses, m_alfParamTemp.numLumaFilters - 1, numCoeff, m_coeffBitsFinal);
#else
        costOn += getFilteredDistortion(m_alfCovariance[compID][shapeIdx][ctuIdx], numClasses, m_alfParamTemp.numLumaFilters - 1, numCoeff);
#endif
      }
      else
      {
#endif
        double bestAltCost = MAX_DOUBLE;
        int bestAltIdx = -1;
        ctxTempAltStart = AlfCtx( ctxTempBest );
        for( int altIdx = 0; altIdx < numAlts; ++altIdx )
        {
#if ALF_IMPROVEMENT && (JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS)
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
          int classifierIdx = isLuma(channel) ? m_classifierFinal[altIdx] : 0;
#else
          int classifierIdx = 0;
#endif
#endif
          if( altIdx )
          {
            m_CABACEstimator->getCtx() = AlfCtx( ctxTempAltStart );
          }
          m_CABACEstimator->resetBits();
#if ALF_IMPROVEMENT
          m_CABACEstimator->codeAlfCtuAlternative( cs, ctuIdx, compID, numAlts, altIdx );
#else
          m_modes[compID][ctuIdx] = AlfMode::CHROMA0 + altIdx;
          m_CABACEstimator->codeAlfCtuAlternative( cs, ctuIdx, compID, &m_alfParamTemp );
#endif
          double r_altCost = ctuLambda * FRAC_BITS_SCALE * m_CABACEstimator->getEstFracBits();
#if ALF_IMPROVEMENT
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
          double altDist = isLuma( channel ) ? getFilteredDistortion(m_alfCovariance[compID][shapeIdx][ctuIdx][fixedFilterSetIdx * ALF_NUM_CLASSIFIER + classifierIdx], numClasses, m_alfParamTemp.numLumaFilters[altIdx] - 1, numCoeff, altIdx, m_coeffBitsFinal[altIdx]) : m_alfCovariance[compID][shapeIdx][ctuIdx][fixedFilterSetIdx][0].calcErrorForCoeffs(m_filterClippSet[altIdx], m_filterCoeffSet[altIdx], numCoeff, COEFF_SCALE_BITS);
#else
          double altDist = isLuma( channel ) ? getFilteredDistortion(m_alfCovariance[compID][shapeIdx][ctuIdx][fixedFilterSetIdx * ALF_NUM_CLASSIFIER + classifierIdx], numClasses, m_alfParamTemp.numLumaFilters[altIdx] - 1, numCoeff, altIdx) : m_alfCovariance[compID][shapeIdx][ctuIdx][fixedFilterSetIdx][0].calcErrorForCoeffs(m_filterClippSet[altIdx], m_filterCoeffSet[altIdx], numCoeff, COEFF_SCALE_BITS);
#endif
#elif JVET_AG0158_ALF_LUMA_COEFF_PRECISION
          double altDist = isLuma( channel ) ? getFilteredDistortion(m_alfCovariance[compID][shapeIdx][ctuIdx], numClasses, m_alfParamTemp.numLumaFilters[altIdx] - 1, numCoeff, altIdx, m_coeffBitsFinal[altIdx]) : m_alfCovariance[compID][shapeIdx][ctuIdx][0].calcErrorForCoeffs(m_filterClippSet[altIdx], m_filterCoeffSet[altIdx], numCoeff, COEFF_SCALE_BITS);
#else
          double altDist = isLuma( channel ) ? getFilteredDistortion(m_alfCovariance[compID][shapeIdx][ctuIdx], numClasses, m_alfParamTemp.numLumaFilters[altIdx] - 1, numCoeff, altIdx) : m_alfCovariance[compID][shapeIdx][ctuIdx][0].calcErrorForCoeffs(m_filterClippSet[altIdx], m_filterCoeffSet[altIdx], numCoeff, COEFF_SCALE_BITS);
#endif
#else
          double altDist = m_alfCovariance[compID][shapeIdx][ctuIdx][0].calcErrorForCoeffs(m_filterClippSet[altIdx], m_filterCoeffSet[altIdx], numCoeff, COEFF_SCALE_BITS);
#endif

          double altCost = altDist + r_altCost;
          if( altCost < bestAltCost )
          {
            bestAltCost = altCost;
            bestAltIdx = altIdx;
            ctxTempBest = AlfCtx( m_CABACEstimator->getCtx() );
          }
        }
        costOn += bestAltCost;
#if ALF_IMPROVEMENT
        AlfMode bestIdxOn        = ( isLuma( channel ) ? AlfMode::LUMA0 :  AlfMode::CHROMA0 ) + bestAltIdx;
#else
        m_modes[compID][ctuIdx] = AlfMode::CHROMA0 + bestAltIdx;
      }
      AlfMode bestIdxOn          = m_modes[compID][ctuIdx];
#endif
      m_CABACEstimator->getCtx() = AlfCtx( ctxTempStart );
      m_CABACEstimator->resetBits();
      m_modes[compID][ctuIdx] = AlfMode::OFF;
      m_CABACEstimator->codeAlfCtuEnableFlag( cs, ctuIdx, compID, &m_alfParamTemp);
      double costOff = distUnfilterCtu + ctuLambda * FRAC_BITS_SCALE * m_CABACEstimator->getEstFracBits();

      if( costOn < costOff )
      {
        cost += costOn;
        m_CABACEstimator->getCtx() = AlfCtx( ctxTempBest );
        m_modes[compID][ctuIdx]    = bestIdxOn;
      }
      else
      {
        cost += costOff;
        distUnfilter += distUnfilterCtu;
      }
    }
  }

  if( isChroma( channel ) )
  {
    setSliceEnabledFlag(m_alfParamTemp, channel, m_modes);
  }

  return cost;
}

void EncAdaptiveLoopFilter::firstPass(CodingStructure &cs, AlfParam &alfParam, const PelUnitBuf &orgUnitBuf, const PelUnitBuf &recExtBuf, const PelUnitBuf &recBuf, const ChannelType channel
#if ENABLE_QPA
   , const double lambdaChromaWeight   // = 0.0
#endif
)
{
  const TempCtx ctxStart(m_ctxPool, AlfCtx(m_CABACEstimator->getCtx()));
  TempCtx       ctxBest(m_ctxPool);

  double costMin = MAX_DOUBLE;

  std::vector<AlfFilterShape> &alfFilterShape = (*alfParam.filterShapes)[channel];
  m_bitsNewFilter[channel]                    = 0;
  const int numClasses = isLuma( channel ) ? MAX_NUM_ALF_CLASSES : 1;
  int coeffBits = 0;
#if JVET_AK0123_ALF_COEFF_RESTRICTION
  int bestShapeIdx = -1, bestFixedFilterSetIdx = -1;
#if JVET_AK0123_ALF_COEFF_RESTRICTION_SA_DISABLE
  for (int withSA = 0; withSA < 1; withSA++)
#else
  for (int withSA = 0; withSA < 2; withSA++)
#endif
  {
    if (withSA && (bestShapeIdx < 0 || bestFixedFilterSetIdx < 0))
    {
      // ALF is disabled
      break;
    }
    int shapeIdxFrom = 0, shapeIdxTo = (int)alfFilterShape.size();
    if (withSA)
    {
      shapeIdxFrom = bestShapeIdx, shapeIdxTo = bestShapeIdx + 1;
    }
    for (int shapeIdx = shapeIdxFrom; shapeIdx < shapeIdxTo; shapeIdx++)
#else
  for (int shapeIdx = 0; shapeIdx < alfFilterShape.size(); shapeIdx++)
#endif
  {
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
    AlfFilterType filterType = alfFilterShape[shapeIdx].filterType;
    if (m_filterTypeTest[channel][filterType] == false)
    {
      continue;
    }
    int numFixedFilterSet = numFixedFilters(m_encCfg, filterType);
#endif
    m_alfParamTemp = alfParam;
    //1. get unfiltered distortion
    if( isChroma(channel) )
    {
      m_alfParamTemp.numAlternativesChroma = 1;
    }
#if ALF_IMPROVEMENT
    else
    {
      m_alfParamTemp.numAlternativesLuma = 1;
    }
    double cost = isLuma( channel ) ? m_unFiltDistCompnent[COMPONENT_Y] : m_unFiltDistCompnent[COMPONENT_Cb] + m_unFiltDistCompnent[COMPONENT_Cr];
#else
    double cost = getUnfilteredDistortion(m_alfCovarianceFrame[channel][shapeIdx], channel);
#endif
    cost /= 1.001; // slight preference for unfiltered choice

    if( cost < costMin )
    {
      costMin = cost;
      setSliceEnabledFlag(alfParam, channel, false);
      // no CABAC signalling
      ctxBest = AlfCtx( ctxStart );
      setCtuEnableFlag(m_indexTmp, channel, AlfMode::OFF);
    }
    // For chroma, nonlinear flag is checked for each alternative filter
#if !ALF_IMPROVEMENT
    const bool useNonlinearAlf =
      isLuma(channel) ? m_encCfg->getUseNonLinearAlfLuma() : m_encCfg->getUseNonLinearAlfChroma();
    for (bool nonLinearFlag: { false, true })
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
#if JVET_AK0123_ALF_COEFF_RESTRICTION
    int fixedFilterSetIdxFrom = 0, fixedFilterSetIdxTo = numFixedFilterSet;
    if( withSA )
    {
      fixedFilterSetIdxFrom = bestFixedFilterSetIdx, fixedFilterSetIdxTo = bestFixedFilterSetIdx + 1;
    }
    for( int fixedFilterSetIdx = fixedFilterSetIdxFrom; fixedFilterSetIdx < fixedFilterSetIdxTo; fixedFilterSetIdx++ )
#else
    for( int fixedFilterSetIdx = 0; fixedFilterSetIdx < numFixedFilterSet; fixedFilterSetIdx++ )
#endif
#endif
    {
#if ALF_IMPROVEMENT
#if JVET_AK0123_ALF_COEFF_RESTRICTION
      int numAlternativesFrom = 1, numAlternativesTo = (isLuma(channel) ? getMaxNumAlternativesLuma() : getMaxNumAlternativesChroma());
      if( withSA )
      {
        numAlternativesFrom = (isLuma(channel) ? alfParam.numAlternativesLuma : alfParam.numAlternativesChroma), numAlternativesTo = numAlternativesFrom;
      }
      for( int numAlternatives = numAlternativesFrom; numAlternatives <= numAlternativesTo; numAlternatives++ )
#else
      for( int numAlternatives = 1; numAlternatives <= (isLuma(channel) ? getMaxNumAlternativesLuma() : getMaxNumAlternativesChroma()); numAlternatives++ )
#endif
#else
      if (nonLinearFlag && !useNonlinearAlf)
      {
        continue;
      }

      for (int numAlternatives = isLuma(channel) ? 1 : getMaxNumAlternativesChroma(); numAlternatives > 0;
           numAlternatives--)
#endif
      {
        if (isChroma(channel))
        {
          m_alfParamTemp.numAlternativesChroma = numAlternatives;
        }
#if ALF_IMPROVEMENT
        else
        {
          m_alfParamTemp.numAlternativesLuma = numAlternatives;
        }
        m_alfParamTemp.filterType[channel] = filterType;
        bool update = false;
#else
        m_alfParamTemp.nonLinearFlag[channel] = nonLinearFlag;
#endif
        // 2. all CTUs are on
        setSliceEnabledFlag(m_alfParamTemp, channel, true);
        m_CABACEstimator->getCtx()            = AlfCtx(ctxStart);

        // all alternatives are on
#if JVET_AK0123_ALF_COEFF_RESTRICTION
        if (withSA)
        {
          copyIndices(m_modes, m_indexTmp, channel);
        }
        else
        {
#endif
        if (isChroma(channel))
        {
          initCtuAlternativeChroma(m_modes);
        }
        else
        {
#if ALF_IMPROVEMENT
          initCtuAlternativeLuma( m_modes );
#else
          setCtuEnableFlag(m_modes, channel, AlfMode::LUMA0);
#endif
        }
#if JVET_AK0123_ALF_COEFF_RESTRICTION
        }
#endif

        cost = getFilterCoeffAndCost(cs, 0, channel, true, shapeIdx, coeffBits
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
        , fixedFilterSetIdx
#endif
#if JVET_AK0123_ALF_COEFF_RESTRICTION
          , withSA
#endif
        );
        if (cost < costMin)
        {
          m_bitsNewFilter[channel] = coeffBits;
          costMin                  = cost;
          copyAlfParam(alfParam, m_alfParamTemp, channel);
          ctxBest = AlfCtx(m_CABACEstimator->getCtx());
          copyIndices(m_indexTmp, m_modes, channel);
#if JVET_AK0123_ALF_COEFF_RESTRICTION
          bestShapeIdx = shapeIdx;
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
          bestFixedFilterSetIdx = fixedFilterSetIdx;
#endif
#endif
        }

        // 3. CTU decision
        double    distUnfilter = 0;
#if ALF_IMPROVEMENT
        double    prevItCost = cost;
#else
        double    prevItCost   = MAX_DOUBLE;
#endif
        const int iterNum = isLuma(channel) ? (2 * 4 + 1) : (2 * (2 + m_alfParamTemp.numAlternativesChroma - 1) + 1);

        for (int iter = 0; iter < iterNum; iter++)
        {
          if (iter % 2 == 0)
          {
            m_CABACEstimator->getCtx() = AlfCtx(ctxStart);

            cost                       = m_lambda[isLuma(channel) ? COMPONENT_Y : COMPONENT_Cb] * coeffBits;
            cost += deriveCtbAlfEnableFlags(cs, shapeIdx, channel,
#if ENABLE_QPA
                                            lambdaChromaWeight,
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
                                            fixedFilterSetIdx, 
#endif
                                            numClasses, alfFilterShape[shapeIdx].numCoeff, distUnfilter);
            if (cost < costMin)
            {
#if ALF_IMPROVEMENT
              update = true;
#endif
              m_bitsNewFilter[channel] = coeffBits;
              costMin                  = cost;
              ctxBest                  = AlfCtx(m_CABACEstimator->getCtx());
              copyIndices(m_indexTmp, m_modes, channel);
              copyAlfParam(alfParam, m_alfParamTemp, channel);
#if JVET_AK0123_ALF_COEFF_RESTRICTION
              bestShapeIdx = shapeIdx;
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
              bestFixedFilterSetIdx = fixedFilterSetIdx;
#endif
#endif
            }
            else if (cost >= prevItCost)
            {
              // High probability that we have converged or we are diverging
              break;
            }
            prevItCost = cost;
          }
          else
          {
            // unfiltered distortion is added due to some CTBs may not use filter
            // no need to reset CABAC here, since coeffBits is not affected
            /*cost = */ getFilterCoeffAndCost(cs, distUnfilter, channel, true, shapeIdx, coeffBits
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
              , fixedFilterSetIdx
#endif
#if JVET_AK0123_ALF_COEFF_RESTRICTION
              , withSA
#endif
            );
          }
        }   // for iter
#if ALF_IMPROVEMENT
        if (update == false && numAlternatives > 1)
        {
          break;
        }
#endif
        // Decrease number of alternatives and reset ctu params and filters
      }
    }// for nonLineaFlag
  }//for shapeIdx
#if JVET_AK0123_ALF_COEFF_RESTRICTION
  }//for withSA
#endif
  m_CABACEstimator->getCtx() = AlfCtx( ctxBest );
  copyIndices(m_modes, m_indexTmp, channel);
}

void EncAdaptiveLoopFilter::copyAlfParam( AlfParam& alfParamDst, AlfParam& alfParamSrc, ChannelType channel )
{
  if( isLuma( channel ) )
  {
    alfParamDst = alfParamSrc;
  }
  else
  {
    alfParamDst.enabledFlag[COMPONENT_Cb] = alfParamSrc.enabledFlag[COMPONENT_Cb];
    alfParamDst.enabledFlag[COMPONENT_Cr] = alfParamSrc.enabledFlag[COMPONENT_Cr];
    alfParamDst.numAlternativesChroma = alfParamSrc.numAlternativesChroma;
#if ALF_IMPROVEMENT
    alfParamDst.filterType[ChannelType::CHROMA] = alfParamSrc.filterType[ChannelType::CHROMA];
    memcpy( alfParamDst.nonLinearFlag[ChannelType::CHROMA], alfParamSrc.nonLinearFlag[ChannelType::CHROMA], sizeof( bool ) * ALF_MAX_NUM_ALTERNATIVES_CHROMA);
#else
    alfParamDst.nonLinearFlag[ChannelType::CHROMA] = alfParamSrc.nonLinearFlag[ChannelType::CHROMA];
#endif
    memcpy( alfParamDst.chromaCoeff, alfParamSrc.chromaCoeff, sizeof( alfParamDst.chromaCoeff ) );
    memcpy( alfParamDst.chromaClipp, alfParamSrc.chromaClipp, sizeof( alfParamDst.chromaClipp ) );
  }
}

double EncAdaptiveLoopFilter::getFilterCoeffAndCost(CodingStructure &cs, double distUnfilter, ChannelType channel, bool bReCollectStat, int shapeIdx, int &coeffBits,
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
                                                    int fixedFilterSetIdx, 
#endif
#if JVET_AK0123_ALF_COEFF_RESTRICTION
                                                    bool tryImproveBySA,
#endif
                                                    bool onlyFilterCost)
{
#if !ALF_IMPROVEMENT
  //collect stat based on CTU decision
  if( bReCollectStat )
  {
    getFrameStats(channel, shapeIdx);
  }
#endif

  double dist = distUnfilter;
  coeffBits = 0;
  AlfFilterShape &alfFilterShape = (*m_alfParamTemp.filterShapes)[channel][shapeIdx];
  //get filter coeff
  if( isLuma( channel ) )
  {
#if ALF_IMPROVEMENT
    CHECKD(alfFilterShape.numCoeff != m_alfCovarianceFrame[channel][shapeIdx][0].numCoeff, "Wrong numCoeff");
    for (int altIdx = 0; altIdx < m_alfParamTemp.numAlternativesLuma; ++altIdx)
    {
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
      AlfParam bestSliceParam;
      double bestCost = MAX_DOUBLE;
      double bestDist = MAX_DOUBLE;
      int bestCoeffBits = 0;
      for( int classifierIdx = 0; classifierIdx < ALF_NUM_CLASSIFIER; classifierIdx++ )
      {
#if JVET_AD0222_ALF_RESI_CLASS
        if( classifierIdx == ALF_CLASSIFIER_INDEX_RESI  && cs.slice->isIntra() )
        {
          continue;
        }
#endif
#endif
      //collect stat based on CTU decision
      getFrameStats(channel, shapeIdx, altIdx
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
      , fixedFilterSetIdx
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
      , classifierIdx
#endif
      );

#if !JVET_X0071_ALF_BAND_CLASSIFIER && !JVET_AD0222_ALF_RESI_CLASS
      AlfParam bestSliceParam;
      double bestCost = MAX_DOUBLE;
      double bestDist = MAX_DOUBLE;
      int bestCoeffBits = 0;
#endif
      const bool useNonlinearAlf = m_encCfg->getUseNonLinearAlfLuma();
      for (bool nonLinearFlag: { false, true })
      {
        if (nonLinearFlag && !useNonlinearAlf)
        {
          continue;
        }
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
        m_alfParamTemp.lumaClassifierIdx[altIdx] = classifierIdx;
#endif
        m_alfParamTemp.nonLinearFlag[channel][altIdx] = nonLinearFlag;
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
        std::fill_n(m_alfClipMerged[shapeIdx][0][0][0], NUM_ALF_PRECISOIN * MAX_NUM_ALF_LUMA_COEFF * MAX_NUM_ALF_CLASSES * MAX_NUM_ALF_CLASSES, nonLinearFlag ? ALF_NUM_CLIP_VALS[ChannelType::LUMA] / 2 : 0);
#else
        std::fill_n(m_alfClipMerged[shapeIdx][0][0], MAX_NUM_ALF_LUMA_COEFF * MAX_NUM_ALF_CLASSES * MAX_NUM_ALF_CLASSES, nonLinearFlag ? ALF_NUM_CLIP_VALS[ChannelType::LUMA] / 2 : 0);
#endif
        // Reset Merge Tmp Cov
        m_alfCovarianceMerged[shapeIdx][MAX_NUM_ALF_CLASSES].reset();
        m_alfCovarianceMerged[shapeIdx][MAX_NUM_ALF_CLASSES + 1].reset();
        int curCoeffBits = 0;

        double curDist = mergeFiltersAndCost(m_alfParamTemp, alfFilterShape, m_alfCovarianceFrame[channel][shapeIdx], m_alfCovarianceMerged[shapeIdx], m_alfClipMerged[shapeIdx], curCoeffBits, altIdx
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
        , classifierIdx, m_alfParamTemp.numLumaFilters[altIdx]
#endif
#if JVET_AK0123_ALF_COEFF_RESTRICTION
        , tryImproveBySA
#endif
        );

        double cost = curDist + m_lambda[COMPONENT_Y] * curCoeffBits;
        if (cost < bestCost)
        {
          bestCost = cost;
          bestDist = curDist;
          bestCoeffBits = curCoeffBits;
          bestSliceParam = m_alfParamTemp;
        }
      } //nonLinearFlag
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
      }//for(int classifierIdx)
#endif
      coeffBits += bestCoeffBits;
      dist += bestDist;
      m_alfParamTemp = bestSliceParam;
    } //altIdx
    coeffBits += lengthUvlc(m_alfParamTemp.numAlternativesLuma - 1) + m_alfParamTemp.numAlternativesLuma; // non-linear flags 
#else
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    std::fill_n(m_alfClipMerged[shapeIdx][0][0][0], NUM_ALF_PRECISOIN * MAX_NUM_ALF_LUMA_COEFF * MAX_NUM_ALF_CLASSES * MAX_NUM_ALF_CLASSES, m_alfParamTemp.nonLinearFlag[channel] ? ALF_NUM_CLIP_VALS[channel] / 2 : 0);
#else
    std::fill_n(m_alfClipMerged[shapeIdx][0][0], MAX_NUM_ALF_LUMA_COEFF * MAX_NUM_ALF_CLASSES * MAX_NUM_ALF_CLASSES,
                m_alfParamTemp.nonLinearFlag[channel] ? ALF_NUM_CLIP_VALS[ChannelType::LUMA] / 2 : 0);
#endif
    // Reset Merge Tmp Cov
    m_alfCovarianceMerged[shapeIdx][MAX_NUM_ALF_CLASSES].reset(ALF_NUM_CLIP_VALS[channel]);
    m_alfCovarianceMerged[shapeIdx][MAX_NUM_ALF_CLASSES + 1].reset(ALF_NUM_CLIP_VALS[channel]);
    //distortion
    dist += mergeFiltersAndCost(m_alfParamTemp, alfFilterShape, m_alfCovarianceFrame[channel][shapeIdx], m_alfCovarianceMerged[shapeIdx], m_alfClipMerged[shapeIdx], coeffBits
#if JVET_AK0123_ALF_COEFF_RESTRICTION
      , tryImproveBySA
#endif
    );
#endif
  }
  else
  {
    //distortion
    for( int altIdx = 0; altIdx < m_alfParamTemp.numAlternativesChroma; ++altIdx )
    {
      assert(alfFilterShape.numCoeff == m_alfCovarianceFrame[channel][shapeIdx][altIdx].numCoeff);
#if ALF_IMPROVEMENT
      getFrameStats( channel, shapeIdx, altIdx 
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
      , fixedFilterSetIdx
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
      , 0
#endif
      );
#endif
      AlfParam bestSliceParam;
      double bestCost = MAX_DOUBLE;
      double bestDist = MAX_DOUBLE;
      int bestCoeffBits = 0;
      const int nonLinearFlagMax = m_encCfg->getUseNonLinearAlfChroma() ? 1 : 0;
      for (int nonLinearFlag = 0; nonLinearFlag <= nonLinearFlagMax; nonLinearFlag++)
      {
#if ALF_IMPROVEMENT
        m_alfParamTemp.nonLinearFlag[channel][altIdx] = nonLinearFlag;
#else
        const int currentNonLinearFlag = m_alfParamTemp.nonLinearFlag[channel] ? 1 : 0;
        if (nonLinearFlag != currentNonLinearFlag)
        {
          continue;
        }
#endif

        std::fill_n(m_filterClippSet[altIdx], MAX_NUM_ALF_CHROMA_COEFF, nonLinearFlag ? ALF_NUM_CLIP_VALS[ChannelType::CHROMA] / 2 : 0);
        double dist = m_alfCovarianceFrame[channel][shapeIdx][altIdx].pixAcc + deriveCoeffQuant(m_filterClippSet[altIdx], m_filterCoeffSet[altIdx], m_alfCovarianceFrame[channel][shapeIdx][altIdx], alfFilterShape, COEFF_SCALE_BITS, nonLinearFlag);
        for( int i = 0; i < MAX_NUM_ALF_CHROMA_COEFF; i++ )
        {
          m_alfParamTemp.chromaCoeff[altIdx][i] = m_filterCoeffSet[altIdx][i];
          m_alfParamTemp.chromaClipp[altIdx][i] = m_filterClippSet[altIdx][i];
        }
        int coeffBits = getChromaCoeffRate( m_alfParamTemp, altIdx );
        double cost      = dist + m_lambda[isLuma(channel) ? COMPONENT_Y : COMPONENT_Cb] * coeffBits;
#if JVET_AK0123_ALF_COEFF_RESTRICTION
        if( tryImproveBySA )
        {
          AlfCoeff   prevChromaCoeff[MAX_NUM_ALF_CHROMA_COEFF];
          AlfClipIdx prevChromaClipp[MAX_NUM_ALF_CHROMA_COEFF];
          std::copy_n(m_alfParamTemp.chromaCoeff[altIdx], MAX_NUM_ALF_CHROMA_COEFF, prevChromaCoeff);
          std::copy_n(m_alfParamTemp.chromaClipp[altIdx], MAX_NUM_ALF_CHROMA_COEFF, prevChromaClipp);

          double distSA = m_alfCovarianceFrame[channel][shapeIdx][altIdx].pixAcc + tryImproveCoeffQuant(m_filterClippSet[altIdx], m_filterCoeffSet[altIdx], m_alfCovarianceFrame[channel][shapeIdx][altIdx], alfFilterShape, COEFF_SCALE_BITS, nonLinearFlag, m_lambda[COMPONENT_Cb]);
          for (int i = 0; i < MAX_NUM_ALF_CHROMA_COEFF; i++)
          {
            m_alfParamTemp.chromaCoeff[altIdx][i] = m_filterCoeffSet[altIdx][i];
            m_alfParamTemp.chromaClipp[altIdx][i] = m_filterClippSet[altIdx][i];
          }
          int coeffBitsSA = getChromaCoeffRate(m_alfParamTemp, altIdx);
          double costSA = distSA + m_lambda[COMPONENT_Cb] * coeffBitsSA;

          if (costSA < cost)
          {
            cost = costSA;
            dist = distSA;
            coeffBits = coeffBitsSA;
          }
          else
          {
            std::copy_n(prevChromaCoeff, MAX_NUM_ALF_CHROMA_COEFF, m_alfParamTemp.chromaCoeff[altIdx]);
            std::copy_n(prevChromaClipp, MAX_NUM_ALF_CHROMA_COEFF, m_alfParamTemp.chromaClipp[altIdx]);
          }
        }
#endif
        if( cost < bestCost )
        {
          bestCost = cost;
          bestDist = dist;
          bestCoeffBits = coeffBits;
          bestSliceParam = m_alfParamTemp;
        }
      }
      coeffBits += bestCoeffBits;
      dist += bestDist;
      m_alfParamTemp = bestSliceParam;
    }
    coeffBits += lengthUvlc( m_alfParamTemp.numAlternativesChroma-1 );
#if ALF_IMPROVEMENT
    coeffBits += m_alfParamTemp.numAlternativesChroma; // non-linear flags
#else
    coeffBits++;
#endif
  }
  if (onlyFilterCost)
  {
    return dist + m_lambda[isLuma(channel) ? COMPONENT_Y : COMPONENT_Cb] * coeffBits;
  }
  double rate = coeffBits;
  m_CABACEstimator->resetBits();
  m_CABACEstimator->codeAlfCtuEnableFlags( cs, channel, &m_alfParamTemp);
  for( int ctuIdx = 0; ctuIdx < m_numCTUsInPic; ctuIdx++ )
  {
    if( isLuma( channel ) )
    {
      // Evaluate cost of signaling filter set index for convergence of filters enabled flag / filter derivation
#if ALF_IMPROVEMENT
      AlfMode m = cs.slice->getPic()->getAlfModes(COMPONENT_Y)[ctuIdx];
      assert(alfLumaApsIdx(m) == 0 || m == AlfMode::OFF);
#else
      assert(cs.slice->getPic()->getAlfModes(COMPONENT_Y)[ctuIdx] == AlfMode::LUMA0 || cs.slice->getPic()->getAlfModes(COMPONENT_Y)[ctuIdx] == AlfMode::OFF);
#endif
      assert( cs.slice->getNumAlfApsIdsLuma() == 1 );
#if ALF_IMPROVEMENT
      if( m != AlfMode::OFF )
      {
        m_CABACEstimator->codeAlfCtuFilterIndex(cs, ctuIdx, AlfMode::LUMA0);
        m_CABACEstimator->codeAlfCtuAlternative(cs, ctuIdx, COMPONENT_Y, m_alfParamTemp.numAlternativesLuma, alfLumaAltIdx(m));
      }
#else
      m_CABACEstimator->codeAlfCtuFilterIndex(cs, ctuIdx, m_alfParamTemp.enabledFlag[COMPONENT_Y]);
#endif
    }
  }
  m_CABACEstimator->codeAlfCtuAlternatives( cs, channel, &m_alfParamTemp );
  rate += FRAC_BITS_SCALE * m_CABACEstimator->getEstFracBits();
  return dist + m_lambda[isLuma(channel) ? COMPONENT_Y : COMPONENT_Cb] * rate;
}

int EncAdaptiveLoopFilter::getChromaCoeffRate( AlfParam& alfParam, int altIdx )
{
  int iBits = 0;
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  AlfFilterShape alfShape = m_filterShapes[ChannelType::CHROMA][m_filterTypeToStatIndex[ChannelType::CHROMA][alfParam.filterType[ChannelType::CHROMA]]];
  for( int orderIdx = 0; orderIdx < alfShape.numOrder; orderIdx++ )
  {
    iBits += getBestOrder(alfParam.chromaCoeff[altIdx], alfShape, orderIdx, 1, true);
  }
#else
  AlfFilterShape alfShape(5);

  // Filter coefficients
  for( int i = 0; i < alfShape.numCoeff - 1; i++ )
  {
    iBits += lengthUvlc( abs( alfParam.chromaCoeff[ altIdx ][ i ] ) );  // alf_coeff_chroma[altIdx][i]
    if( ( alfParam.chromaCoeff[ altIdx ][ i ] ) != 0 )
    {
      iBits += 1;
    }
  }
#endif
#if ALF_IMPROVEMENT
  if( m_alfParamTemp.nonLinearFlag[ChannelType::CHROMA][altIdx] )
#else
  if (m_alfParamTemp.nonLinearFlag[ChannelType::CHROMA])
#endif
  {
    for (int i = 0; i < alfShape.numCoeff - 1; i++)
    {
      if( !abs( alfParam.chromaCoeff[altIdx][i] ) )
      {
        alfParam.chromaClipp[altIdx][i] = 0;
      }
    }
    iBits += ((alfShape.numCoeff - 1) << 1);
  }
  return iBits;
}

double EncAdaptiveLoopFilter::getUnfilteredDistortion( AlfCovariance* cov, ChannelType channel )
{
  double dist = 0;
  if( isLuma( channel ) )
  {
    dist = getUnfilteredDistortion( cov, MAX_NUM_ALF_CLASSES );
  }
  else
  {
    dist = getUnfilteredDistortion( cov, 1 );
  }
  return dist;
}

double EncAdaptiveLoopFilter::getUnfilteredDistortion( AlfCovariance* cov, const int numClasses )
{
  double dist = 0;
  for( int classIdx = 0; classIdx < numClasses; classIdx++ )
  {
    dist += cov[classIdx].pixAcc;
  }
  return dist;
}

double EncAdaptiveLoopFilter::getFilteredDistortion( AlfCovariance* cov, const int numClasses, const int numFiltersMinus1, const int numCoeff
#if ALF_IMPROVEMENT
  , int altIdx
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  , int coeffBits
#endif
)
{
  double dist = 0;

  for( int classIdx = 0; classIdx < numClasses; classIdx++ )
  {
#if ALF_IMPROVEMENT
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    dist += cov[classIdx].calcErrorForCoeffs(m_filterClippSet[altIdx * numClasses + classIdx], m_filterCoeffSet[altIdx * numClasses + classIdx], numCoeff, coeffBits);
#else
    dist += cov[classIdx].calcErrorForCoeffs(m_filterClippSet[altIdx * numClasses + classIdx], m_filterCoeffSet[altIdx * numClasses + classIdx], numCoeff, COEFF_SCALE_BITS);
#endif
#elif JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    dist += cov[classIdx].calcErrorForCoeffs(m_filterClippSet[classIdx], m_filterCoeffSet[classIdx], numCoeff, coeffBits);
#else
    dist += cov[classIdx].calcErrorForCoeffs(m_filterClippSet[classIdx], m_filterCoeffSet[classIdx], numCoeff, COEFF_SCALE_BITS);
#endif
  }

  return dist;
}

double EncAdaptiveLoopFilter::mergeFiltersAndCost(AlfParam& alfParam, AlfFilterShape& alfShape, AlfCovariance* covFrame, AlfCovariance* covMerged, 
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
   AlfClipIdx clipMerged[NUM_ALF_PRECISOIN][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF],
#else
   AlfClipIdx clipMerged[MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF], 
#endif
   int& coeffBitsFinal
#if ALF_IMPROVEMENT
  , int altIdx
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  , int classifierIdx, int numFiltersLinear
#endif
#if JVET_AK0123_ALF_COEFF_RESTRICTION
  , bool tryImproveBySA
#endif
)
{
#if ALF_IMPROVEMENT
  bool nonLinearFlag = alfParam.nonLinearFlag[ChannelType::LUMA][altIdx];
#endif
#if JVET_AK0123_ALF_COEFF_RESTRICTION
  int bestNonCoeffBits = 0;
#endif
  int numFiltersBest = 0;
  int numFilters = MAX_NUM_ALF_CLASSES;
  bool   codedVarBins[MAX_NUM_ALF_CLASSES];
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  double errorForce0CoeffTab[NUM_ALF_PRECISOIN][MAX_NUM_ALF_CLASSES][2];
#else
  double errorForce0CoeffTab[MAX_NUM_ALF_CLASSES][2];
#endif

  double cost, cost0, dist, distForce0, costMin = MAX_DOUBLE;
  int coeffBits, coeffBitsForce0, nonFilterBits;
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  int maxNumFilters = nonLinearFlag ? std::min( numFiltersLinear + 3, numFilters ) : numFilters;
  AlfCoeff bestCoeff[MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF];
  AlfClipIdx bestClipp[MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF];
  double bestDist = 0;
  int bestBits = 0;
  bool   bestCodedVarBins[MAX_NUM_ALF_CLASSES] = { false };
  bool   bestAlfLumaCoeffDeltaFlag = false;
  static int mergedPair[MAX_NUM_ALF_CLASSES][2] = { { 0 } };
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  AlfCoeff mergedCoeff[NUM_ALF_PRECISOIN][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF] = { { { 0 } } };
  double mergedErr[NUM_ALF_PRECISOIN][MAX_NUM_ALF_CLASSES] = { { 0 } };
#else
  AlfCoeff mergedCoeff[MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF] = { { 0 } };
  double mergedErr[MAX_NUM_ALF_CLASSES] = { 0 };
#endif
  if( nonLinearFlag == false )
  {
    memset( mergedPair, 0, sizeof( mergedPair ) );
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    mergeClasses( alfShape, covFrame, covMerged, clipMerged[0], numFilters, m_filterIndices, nonLinearFlag, mergedPair );
#else
    mergeClasses( alfShape, covFrame, covMerged, clipMerged, numFilters, m_filterIndices, nonLinearFlag, mergedPair );
#endif
  }
  else
  {
    for (int i = 0; i <= MAX_NUM_ALF_CLASSES; i++)
    {
      covMerged[i].numBins = ALF_NUM_CLIP_VALS[ChannelType::LUMA];
    }
    for (int i = 0; i < numFilters; i++)
    {
      for (int j = 0; j < numFilters; j++)
      {
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
        for (int k = 0; k < NUM_ALF_PRECISOIN; k++)
        {
          std::fill_n(clipMerged[k][i][j], MAX_NUM_ALF_LUMA_COEFF, 2);
        }
#else
        std::fill_n(clipMerged[i][j], MAX_NUM_ALF_LUMA_COEFF, 2);
#endif
      }
    }
  }
  numFilters = maxNumFilters;
#elif JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  mergeClasses( alfShape, covFrame, covMerged, clipMerged[0], MAX_NUM_ALF_CLASSES, m_filterIndices
#if ALF_IMPROVEMENT
    , nonLinearFlag
#endif
  );
#else
  mergeClasses( alfShape, covFrame, covMerged, clipMerged, MAX_NUM_ALF_CLASSES, m_filterIndices
#if ALF_IMPROVEMENT
    , nonLinearFlag
#endif
  );
#endif

#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  char bestCoeffBits = COEFF_SCALE_BITS;
  char minCoeffBits = COEFF_SCALE_BITS, maxCoeffBits = COEFF_SCALE_BITS;
  if( m_encCfg->getUseAlfPrecision() )
  {
    minCoeffBits = MIN_ALF_PRECISOIN, maxCoeffBits = minCoeffBits + NUM_ALF_PRECISOIN - 1;
  }
#endif

  while( numFilters >= 1 )
  {
#if ALF_IMPROVEMENT
    dist = deriveFilterCoeffs(covFrame, covMerged, clipMerged, alfShape, m_filterIndices[numFilters - 1], numFilters, errorForce0CoeffTab, alfParam, nonLinearFlag
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
      , classifierIdx, numFilters == maxNumFilters ? true : false, mergedPair, mergedCoeff, mergedErr
#endif
    );
    // filter coeffs are stored in m_filterCoeffSet
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    for (char coeffBitDepth = minCoeffBits; coeffBitDepth <= maxCoeffBits; coeffBitDepth++)
    {
      int bitIdx = coeffBitDepth - MIN_ALF_PRECISOIN;
      dist = 0.0;
      for (int filtIdx = 0; filtIdx < numFilters; filtIdx++)
      {
        dist += errorForce0CoeffTab[bitIdx][filtIdx][1];
      }
      distForce0      = getDistForce0(alfShape, numFilters, errorForce0CoeffTab[bitIdx], codedVarBins, nonLinearFlag, bitIdx);
      nonFilterBits   = getNonFilterCoeffRate(alfParam, altIdx);
      coeffBits       = deriveFilterCoefficientsPredictionMode(alfShape, m_filterCoeffSet, numFilters, nonLinearFlag, bitIdx) + nonFilterBits;
      coeffBitsForce0 = getCostFilterCoeffForce0(alfShape, m_filterCoeffSet, numFilters, codedVarBins, nonLinearFlag, bitIdx) + nonFilterBits;
#else
    distForce0 = getDistForce0( alfShape, numFilters, errorForce0CoeffTab, codedVarBins, nonLinearFlag );
    nonFilterBits = getNonFilterCoeffRate(alfParam, altIdx);
    coeffBits       = deriveFilterCoefficientsPredictionMode(alfShape, m_filterCoeffSet, numFilters, nonLinearFlag) + nonFilterBits;
    coeffBitsForce0 = getCostFilterCoeffForce0( alfShape, m_filterCoeffSet, numFilters, codedVarBins, nonLinearFlag ) + nonFilterBits;
#endif
#else
    dist = deriveFilterCoeffs(covFrame, covMerged, clipMerged, alfShape, m_filterIndices[numFilters - 1], numFilters, errorForce0CoeffTab, alfParam);
    // filter coeffs are stored in m_filterCoeffSet
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    for (char coeffBitDepth = minCoeffBits; coeffBitDepth <= maxCoeffBits; coeffBitDepth++)
    {
      int bitIdx = coeffBitDepth - MIN_ALF_PRECISOIN;
      dist = 0.0;
      for (int filtIdx = 0; filtIdx < numFilters; filtIdx++)
      {
        dist += errorForce0CoeffTab[bitIdx][filtIdx][1];
      }
      distForce0 = getDistForce0(alfShape, numFilters, errorForce0CoeffTab[bitIdx], codedVarBins, bitIdx);
      nonFilterBits = getNonFilterCoeffRate(alfParam);
      coeffBits = deriveFilterCoefficientsPredictionMode(alfShape, m_filterCoeffSet, numFilters, bitIdx) + nonFilterBits;
      coeffBitsForce0 = getCostFilterCoeffForce0(alfShape, m_filterCoeffSet, numFilters, codedVarBins, bitIdx) + nonFilterBits;
#else
    distForce0 = getDistForce0( alfShape, numFilters, errorForce0CoeffTab, codedVarBins );
    nonFilterBits = getNonFilterCoeffRate(alfParam);
    coeffBits       = deriveFilterCoefficientsPredictionMode(alfShape, m_filterCoeffSet, numFilters) + nonFilterBits;
    coeffBitsForce0 = getCostFilterCoeffForce0( alfShape, m_filterCoeffSet, numFilters, codedVarBins ) + nonFilterBits;
#endif
#endif
    cost = dist + m_lambda[COMPONENT_Y] * coeffBits;
    cost0 = distForce0 + m_lambda[COMPONENT_Y] * coeffBitsForce0;
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
    bool cost0better = false;
#endif
    if( cost0 < cost )
    {
      cost = cost0;
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
      cost0better = true;
#endif
    }

    if( cost <= costMin )
    {
      costMin = cost;
      numFiltersBest = numFilters;
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
      bestCoeffBits = coeffBitDepth;
#endif
#if JVET_AK0123_ALF_COEFF_RESTRICTION
      bestNonCoeffBits = nonFilterBits;
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
      memcpy(bestCodedVarBins, codedVarBins, sizeof(codedVarBins));
      for (int varInd = 0; varInd < numFilters; varInd++)
      {
        if (cost0better && (!bestCodedVarBins[varInd]))
        {
          memset(bestCoeff[varInd], 0, sizeof(AlfCoeff)*MAX_NUM_ALF_LUMA_COEFF);
          memset(bestClipp[varInd], 0, sizeof(AlfClipIdx)*MAX_NUM_ALF_LUMA_COEFF);
        }
        else
        {
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
          memcpy(bestCoeff[varInd], m_filterCoeffSet[bitIdx * MAX_NUM_ALF_CLASSES + varInd], sizeof(AlfCoeff)* MAX_NUM_ALF_LUMA_COEFF);
          memcpy(bestClipp[varInd], m_filterClippSet[bitIdx * MAX_NUM_ALF_CLASSES + varInd], sizeof(AlfClipIdx)* MAX_NUM_ALF_LUMA_COEFF);
#else
          memcpy(bestCoeff[varInd], m_filterCoeffSet[varInd], sizeof(AlfCoeff)*MAX_NUM_ALF_LUMA_COEFF);
          memcpy(bestClipp[varInd], m_filterClippSet[varInd], sizeof(AlfClipIdx)*MAX_NUM_ALF_LUMA_COEFF);
#endif
        }
      }
      if (cost0better)
      {
        bestDist = distForce0;
        bestBits = coeffBitsForce0;
        bestAlfLumaCoeffDeltaFlag = 1;
      }
      else
      {
        bestDist = dist;
        bestBits = coeffBits;
        bestAlfLumaCoeffDeltaFlag = 0;
      }
#endif
    }
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    }
#endif
    numFilters--;
  }

#if JVET_AK0123_ALF_COEFF_RESTRICTION
  if (tryImproveBySA)
  {
    int bitIdx = bestCoeffBits - MIN_ALF_PRECISOIN;
    for (int filtIdx = 0; filtIdx < numFiltersBest; filtIdx++)
    {
      memcpy(m_filterCoeffSet[bitIdx * MAX_NUM_ALF_CLASSES + filtIdx], bestCoeff[filtIdx], sizeof(AlfCoeff  ) * MAX_NUM_ALF_LUMA_COEFF);
      memcpy(m_filterClippSet[bitIdx * MAX_NUM_ALF_CLASSES + filtIdx], bestClipp[filtIdx], sizeof(AlfClipIdx) * MAX_NUM_ALF_LUMA_COEFF);
    }
    dist = tryImproveFilterCoeffs(covFrame, covMerged, alfShape, m_filterIndices[numFiltersBest - 1], numFiltersBest, nonLinearFlag, bestCoeffBits, m_lambda[COMPONENT_Y]);
    coeffBits = deriveFilterCoefficientsPredictionMode(alfShape, m_filterCoeffSet, numFiltersBest, nonLinearFlag, bitIdx) + bestNonCoeffBits;
    cost = dist + m_lambda[COMPONENT_Y] * coeffBits;
    if (cost < costMin)
    {
      costMin = cost;
      for (int varInd = 0; varInd < numFiltersBest; varInd++)
      {
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
        int bitIdx = bestCoeffBits - MIN_ALF_PRECISOIN;
        memcpy(bestCoeff[varInd], m_filterCoeffSet[bitIdx * MAX_NUM_ALF_CLASSES + varInd], sizeof(AlfCoeff  ) * MAX_NUM_ALF_LUMA_COEFF);
        memcpy(bestClipp[varInd], m_filterClippSet[bitIdx * MAX_NUM_ALF_CLASSES + varInd], sizeof(AlfClipIdx) * MAX_NUM_ALF_LUMA_COEFF);
#else
        memcpy(bestCoeff[varInd], m_filterCoeffSet[varInd], sizeof(AlfCoeff  ) * MAX_NUM_ALF_LUMA_COEFF);
        memcpy(bestClipp[varInd], m_filterClippSet[varInd], sizeof(AlfClipIdx) * MAX_NUM_ALF_LUMA_COEFF);
#endif
      }
      bestDist = dist;
      bestBits = coeffBits;
      bestAlfLumaCoeffDeltaFlag = 0;
    }
  }
#endif

#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  double distReturn = bestDist;
  coeffBitsFinal = bestBits;
  alfParam.alfLumaCoeffDeltaFlag = bestAlfLumaCoeffDeltaFlag;
  memcpy( alfParam.alfLumaCoeffFlag, bestCodedVarBins, sizeof( bestCodedVarBins ) );
  alfParam.numLumaFilters[altIdx] = numFiltersBest;
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  alfParam.coeffBits[altIdx] = bestCoeffBits;
#endif
#else
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  int bitIdx = bestCoeffBits - MIN_ALF_PRECISOIN;
  dist = 0.0;
  for (int filtIdx = 0; filtIdx < numFilters; filtIdx++)
  {
    dist += errorForce0CoeffTab[bitIdx][filtIdx][1];
  }
#if ALF_IMPROVEMENT
  alfParam.coeffBits[altIdx] = bestCoeffBits;
  distForce0 = getDistForce0(alfShape, numFilters, errorForce0CoeffTab[bitIdx], codedVarBins, nonLinearFlag, bitIdx);
  nonFilterBits = getNonFilterCoeffRate(alfParam, altIdx);
  coeffBits = deriveFilterCoefficientsPredictionMode(alfShape, m_filterCoeffSet, numFilters, nonLinearFlag, bitIdx) + nonFilterBits;
  coeffBitsForce0 = getCostFilterCoeffForce0(alfShape, m_filterCoeffSet, numFilters, codedVarBins, nonLinearFlag, bitIdx) + nonFilterBits;
#else
  alfParam.coeffBits = bestCoeffBits;
  distForce0 = getDistForce0(alfShape, numFilters, errorForce0CoeffTab[bitIdx], codedVarBins, bitIdx);
  nonFilterBits = getNonFilterCoeffRate(alfParam);
  coeffBits = deriveFilterCoefficientsPredictionMode(alfShape, m_filterCoeffSet, numFilters, bitIdx) + nonFilterBits;
  coeffBitsForce0 = getCostFilterCoeffForce0(alfShape, m_filterCoeffSet, numFilters, codedVarBins, bitIdx) + nonFilterBits;
#endif
#else
#if ALF_IMPROVEMENT
  dist = deriveFilterCoeffs( covFrame, covMerged, clipMerged, alfShape, m_filterIndices[numFiltersBest - 1], numFiltersBest, errorForce0CoeffTab, alfParam, nonLinearFlag );
  coeffBits       = deriveFilterCoefficientsPredictionMode(alfShape, m_filterCoeffSet, numFiltersBest, nonLinearFlag);
  distForce0 = getDistForce0( alfShape, numFiltersBest, errorForce0CoeffTab, codedVarBins, nonLinearFlag );
  coeffBitsForce0 = getCostFilterCoeffForce0( alfShape, m_filterCoeffSet, numFiltersBest, codedVarBins, nonLinearFlag );
#else
  dist = deriveFilterCoeffs( covFrame, covMerged, clipMerged, alfShape, m_filterIndices[numFiltersBest - 1], numFiltersBest, errorForce0CoeffTab, alfParam );
  coeffBits       = deriveFilterCoefficientsPredictionMode(alfShape, m_filterCoeffSet, numFiltersBest);
  distForce0 = getDistForce0( alfShape, numFiltersBest, errorForce0CoeffTab, codedVarBins );
  coeffBitsForce0 = getCostFilterCoeffForce0( alfShape, m_filterCoeffSet, numFiltersBest, codedVarBins );
#endif
#endif

  cost = dist + m_lambda[COMPONENT_Y] * coeffBits;
  cost0 = distForce0 + m_lambda[COMPONENT_Y] * coeffBitsForce0;
#if ALF_IMPROVEMENT
  alfParam.numLumaFilters[altIdx] = numFiltersBest;
#else
  alfParam.numLumaFilters = numFiltersBest;
#endif
  double distReturn;
  if (cost <= cost0)
  {
    distReturn     = dist;
    coeffBitsFinal = coeffBits;

    alfParam.alfLumaCoeffDeltaFlag = 0;
  }
  else
  {
    distReturn     = distForce0;
    coeffBitsFinal = coeffBitsForce0;

    alfParam.alfLumaCoeffDeltaFlag = 1;
    memcpy( alfParam.alfLumaCoeffFlag, codedVarBins, sizeof( codedVarBins ) );

    for( int varInd = 0; varInd < numFiltersBest; varInd++ )
    {
      if( codedVarBins[varInd] == 0 )
      {
        std::fill_n(m_filterCoeffSet[varInd], MAX_NUM_ALF_LUMA_COEFF, 0);
        std::fill_n(m_filterClippSet[varInd], MAX_NUM_ALF_LUMA_COEFF, 0);
      }
    }
  }
#endif
#if ALF_IMPROVEMENT
  for( int ind = 0; ind < alfParam.numLumaFilters[altIdx]; ++ind )
  {
    for( int i = 0; i < alfShape.numCoeff; i++ )
    {
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
      alfParam.lumaCoeff[altIdx][ind * MAX_NUM_ALF_LUMA_COEFF + i] = bestCoeff[ind][i];
      alfParam.lumaClipp[altIdx][ind * MAX_NUM_ALF_LUMA_COEFF + i] = bestClipp[ind][i];
#else
      alfParam.lumaCoeff[altIdx][ind * MAX_NUM_ALF_LUMA_COEFF + i] = m_filterCoeffSet[ind][i];
      alfParam.lumaClipp[altIdx][ind * MAX_NUM_ALF_LUMA_COEFF + i] = m_filterClippSet[ind][i];
#endif
    }
  }

  memcpy(alfParam.filterCoeffDeltaIdx[altIdx], m_filterIndices[numFiltersBest - 1], sizeof(AlfBankIdx) * MAX_NUM_ALF_CLASSES);
#else
  for( int ind = 0; ind < alfParam.numLumaFilters; ++ind )
  {
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    int filtIdx = ind + bitIdx * MAX_NUM_ALF_CLASSES;
#endif
    for( int i = 0; i < alfShape.numCoeff; i++ )
    {
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
      alfParam.lumaCoeff[ind * MAX_NUM_ALF_LUMA_COEFF + i] = m_filterCoeffSet[filtIdx][i];
      alfParam.lumaClipp[ind * MAX_NUM_ALF_LUMA_COEFF + i] = m_filterClippSet[filtIdx][i];
#else
      alfParam.lumaCoeff[ind * MAX_NUM_ALF_LUMA_COEFF + i] = m_filterCoeffSet[ind][i];
      alfParam.lumaClipp[ind * MAX_NUM_ALF_LUMA_COEFF + i] = m_filterClippSet[ind][i];
#endif
    }
  }

  memcpy(alfParam.filterCoeffDeltaIdx, m_filterIndices[numFiltersBest - 1], sizeof(AlfBankIdx) * MAX_NUM_ALF_CLASSES);
  coeffBitsFinal += getNonFilterCoeffRate(alfParam);
#endif
  return distReturn;
}

#if ALF_IMPROVEMENT
int EncAdaptiveLoopFilter::getNonFilterCoeffRate( AlfParam& alfParam, int altIdx )
{
  int len = 0   // alf_coefficients_delta_flag
          + 2                                          // slice_alf_chroma_idc                     u(2)
          + lengthUvlc (alfParam.numLumaFilters[altIdx] - 1);  // alf_luma_num_filters_signalled_minus1   ue(v)

  if( alfParam.numLumaFilters[altIdx] > 1)
  {
    const int coeffLength = ceilLog2(alfParam.numLumaFilters[altIdx]);
    for( int i = 0; i < MAX_NUM_ALF_CLASSES; i++ )
    {
      len += coeffLength;                              // alf_luma_coeff_delta_idx   u(v)
    }
  }
#if JVET_X0071_ALF_BAND_CLASSIFIER + JVET_AD0222_ALF_RESI_CLASS == 2
  if( alfParam.lumaClassifierIdx[altIdx] == 1)
  {
    len++;
  }
  else
  {
    len += 2;
  }
#elif JVET_X0071_ALF_BAND_CLASSIFIER + JVET_AD0222_ALF_RESI_CLASS == 1
  len++;
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  len += 2; // alf_luma_bits
#endif
  return len;
}
#else
int EncAdaptiveLoopFilter::getNonFilterCoeffRate( AlfParam& alfParam )
{
  int len = 0   // alf_coefficients_delta_flag
          + 2                                          // slice_alf_chroma_idc                     u(2)
          + lengthUvlc (alfParam.numLumaFilters - 1);  // alf_luma_num_filters_signalled_minus1   ue(v)

  if( alfParam.numLumaFilters > 1 )
  {
    const int coeffLength = ceilLog2(alfParam.numLumaFilters);
    for( int i = 0; i < MAX_NUM_ALF_CLASSES; i++ )
    {
      len += coeffLength;                              // alf_luma_coeff_delta_idx   u(v)
    }
  }
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  len += 2; // alf_luma_bits
#endif
  return len;
}
#endif

int EncAdaptiveLoopFilter::getCostFilterCoeffForce0(AlfFilterShape& alfShape, AlfCoeff** pDiffQFilterCoeffIntPP, const int numFilters, bool* codedVarBins
#if ALF_IMPROVEMENT
, bool nonLinearFlag
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
, char bitIdx
#endif
)
{
  int len = 0;
  // Filter coefficients
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  for (int orderIdx = 0; orderIdx < alfShape.numOrder; orderIdx++)
  {
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    len += getCoeffBits(pDiffQFilterCoeffIntPP, alfShape, orderIdx, numFilters, bitIdx, codedVarBins, true);
#else
    len += getCoeffBits(pDiffQFilterCoeffIntPP, alfShape, orderIdx, numFilters, codedVarBins, true);
#endif
  }
#else
  for( int ind = 0; ind < numFilters; ++ind )
  {
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    int realFiltIdx = ind + bitIdx * MAX_NUM_ALF_CLASSES;
#endif
    if( codedVarBins[ind] )
    {
      for( int i = 0; i < alfShape.numCoeff - 1; i++ )
      {
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
        len += lengthUvlc( abs( pDiffQFilterCoeffIntPP[ realFiltIdx ][ i ] ) ); // alf_coeff_luma_delta[i][j]
        if( ( abs( pDiffQFilterCoeffIntPP[ realFiltIdx ][ i ] ) != 0 ) )
#else
        len += lengthUvlc( abs( pDiffQFilterCoeffIntPP[ ind ][ i ] ) ); // alf_coeff_luma_delta[i][j]
        if( ( abs( pDiffQFilterCoeffIntPP[ ind ][ i ] ) != 0 ) )
#endif
          len += 1;
      }
    }
    else
    {
      for (int i = 0; i < alfShape.numCoeff - 1; i++)
      {
        len += lengthUvlc( 0 ); // alf_coeff_luma_delta[i][j]
      }
    }
  }
#endif
#if ALF_IMPROVEMENT
  if (nonLinearFlag)
#else
  if (m_alfParamTemp.nonLinearFlag[ChannelType::LUMA])
#endif
  {
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    for (int ind = 0 + bitIdx * MAX_NUM_ALF_CLASSES; ind < numFilters + bitIdx * MAX_NUM_ALF_CLASSES; ++ind)
#else
    for (int ind = 0; ind < numFilters; ++ind)
#endif
    {
      for (int i = 0; i < alfShape.numCoeff - 1; i++)
      {
        if (!abs(pDiffQFilterCoeffIntPP[ind][i]))
        {
          m_filterClippSet[ind][i] = 0;
        }
        len += 2;
      }
    }
  }

  return len;
}

#if ALF_IMPROVEMENT
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
int EncAdaptiveLoopFilter::deriveFilterCoefficientsPredictionMode(AlfFilterShape& alfShape, AlfCoeff** filterSet, const int numFilters, bool nonLinearFlag, char bitIdx)
{
  return (nonLinearFlag ? getCostFilterClipp(alfShape, filterSet, numFilters, bitIdx) : 0) + getCostFilterCoeff(alfShape, filterSet, numFilters, bitIdx);
}
#else
int EncAdaptiveLoopFilter::deriveFilterCoefficientsPredictionMode(AlfFilterShape& alfShape, AlfCoeff** filterSet, const int numFilters, bool nonLinearFlag)
{
  return (nonLinearFlag ? getCostFilterClipp(alfShape, filterSet, numFilters) : 0) + getCostFilterCoeff(alfShape, filterSet, numFilters);
}
#endif
#elif JVET_AG0158_ALF_LUMA_COEFF_PRECISION
int EncAdaptiveLoopFilter::deriveFilterCoefficientsPredictionMode(AlfFilterShape& alfShape, AlfCoeff** filterSet, const int numFilters, char bitIdx)
{
  return (m_alfParamTemp.nonLinearFlag[ChannelType::LUMA] ? getCostFilterClipp(alfShape, filterSet, numFilters, bitIdx) : 0) + getCostFilterCoeff(alfShape, filterSet, numFilters, bitIdx);
}
#else
int EncAdaptiveLoopFilter::deriveFilterCoefficientsPredictionMode(AlfFilterShape& alfShape, AlfCoeff** filterSet, const int numFilters)
{
  return (m_alfParamTemp.nonLinearFlag[ChannelType::LUMA] ? getCostFilterClipp(alfShape, filterSet, numFilters) : 0) + getCostFilterCoeff(alfShape, filterSet, numFilters);
}
#endif

#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
int EncAdaptiveLoopFilter::getCostFilterCoeff(AlfFilterShape& alfShape, AlfCoeff** pDiffQFilterCoeffIntPP, const int numFilters, char bitIdx)
{
  return lengthFilterCoeffs( alfShape, numFilters, pDiffQFilterCoeffIntPP, bitIdx );  // alf_coeff_luma_delta[i][j];
}

int EncAdaptiveLoopFilter::getCostFilterClipp(AlfFilterShape& alfShape, AlfCoeff** pDiffQFilterCoeffIntPP, const int numFilters, char bitIdx)
{
  for (int filterIdx = 0 + bitIdx * MAX_NUM_ALF_CLASSES; filterIdx < numFilters + bitIdx * MAX_NUM_ALF_CLASSES; ++filterIdx)
  {
    for (int i = 0; i < alfShape.numCoeff - 1; i++)
    {
      if (!abs(pDiffQFilterCoeffIntPP[filterIdx][i]))
      {
        m_filterClippSet[filterIdx][i] = 0;
      }
    }
  }
  return (numFilters * (alfShape.numCoeff - 1)) << 1;
}

int EncAdaptiveLoopFilter::lengthFilterCoeffs(AlfFilterShape& alfShape, const int numFilters, AlfCoeff** FilterCoeff, char bitIdx)
{
  int bitCnt = 0;
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  for (int orderIdx = 0; orderIdx < alfShape.numOrder; orderIdx++)
  {
    bitCnt += getCoeffBits(FilterCoeff, alfShape, orderIdx, numFilters, bitIdx, nullptr, true);
  }
#else
  for( int filtIdx = 0 + bitIdx * MAX_NUM_ALF_CLASSES; filtIdx < numFilters + bitIdx * MAX_NUM_ALF_CLASSES; filtIdx++ )
  {
    for( int i = 0; i < alfShape.numCoeff - 1; i++ )
    {
      bitCnt += lengthUvlc( abs( FilterCoeff[ filtIdx ][ i ] ) );
      if( abs( FilterCoeff[ filtIdx ][ i ] ) != 0 )
      {
        bitCnt += 1;
      }
    }
  }
#endif
  return bitCnt;
}
#else
int EncAdaptiveLoopFilter::getCostFilterCoeff(AlfFilterShape& alfShape, AlfCoeff** pDiffQFilterCoeffIntPP, const int numFilters)
{
  return lengthFilterCoeffs( alfShape, numFilters, pDiffQFilterCoeffIntPP );  // alf_coeff_luma_delta[i][j];
}

int EncAdaptiveLoopFilter::getCostFilterClipp(AlfFilterShape& alfShape, AlfCoeff** pDiffQFilterCoeffIntPP, const int numFilters)
{
  for (int filterIdx = 0; filterIdx < numFilters; ++filterIdx)
  {
    for (int i = 0; i < alfShape.numCoeff - 1; i++)
    {
      if (!abs(pDiffQFilterCoeffIntPP[filterIdx][i]))
      {
        m_filterClippSet[filterIdx][i] = 0;
      }
    }
  }
  return (numFilters * (alfShape.numCoeff - 1)) << 1;
}

int EncAdaptiveLoopFilter::lengthFilterCoeffs(AlfFilterShape& alfShape, const int numFilters, AlfCoeff** FilterCoeff)
{
  int bitCnt = 0;
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  for (int orderIdx = 0; orderIdx < alfShape.numOrder; orderIdx++)
  {
    bitCnt += getCoeffBits(FilterCoeff, alfShape, orderIdx, numFilters, nullptr, true);
  }
#else
  for( int ind = 0; ind < numFilters; ++ind )
  {
    for( int i = 0; i < alfShape.numCoeff - 1; i++ )
    {
      bitCnt += lengthUvlc( abs( FilterCoeff[ ind ][ i ] ) );
      if( abs( FilterCoeff[ ind ][ i ] ) != 0 )
      {
        bitCnt += 1;
      }
    }
  }
#endif
  return bitCnt;
}
#endif

double EncAdaptiveLoopFilter::getDistForce0( AlfFilterShape& alfShape, const int numFilters, double errorTabForce0Coeff[MAX_NUM_ALF_CLASSES][2], bool* codedVarBins
#if ALF_IMPROVEMENT
 , bool nonLinearFlag
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  , char bitIdx
#endif
)
{
  int bitsVarBin[MAX_NUM_ALF_CLASSES];
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  int bestK[2] = { 0, 0 };
  for (int orderIdx = 0; orderIdx < alfShape.numOrder; orderIdx++)
  {
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    bestK[orderIdx] = getCoeffBits(m_filterCoeffSet, alfShape, orderIdx, numFilters, bitIdx, nullptr, false);
#else
    bestK[orderIdx] = getCoeffBits(m_filterCoeffSet, alfShape, orderIdx, numFilters, nullptr, false);
#endif
  }
#endif
  for( int ind = 0; ind < numFilters; ++ind )
  {
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    int filtIdx = ind + bitIdx * MAX_NUM_ALF_CLASSES;
#endif
    bitsVarBin[ind] = 0;
    for( int i = 0; i < alfShape.numCoeff - 1; i++ )
    {
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
      if (i < alfShape.indexSecOrder)
      {
        bitsVarBin[ind] += lengthGolomb( m_filterCoeffSet[filtIdx][i], bestK[0] );
      }
      else
      {
        bitsVarBin[ind] += lengthGolomb( m_filterCoeffSet[filtIdx][i], bestK[1] );
      }
#else
      if (i < alfShape.indexSecOrder)
      {
        bitsVarBin[ind] += lengthGolomb( m_filterCoeffSet[ind][i], bestK[0] );
      }
      else
      {
        bitsVarBin[ind] += lengthGolomb( m_filterCoeffSet[ind][i], bestK[1] );
      }
#endif 
#elif JVET_AG0158_ALF_LUMA_COEFF_PRECISION
      bitsVarBin[ ind ] += lengthUvlc( abs( m_filterCoeffSet[ filtIdx ][ i ] ) );
      if( abs( m_filterCoeffSet[ filtIdx ][ i ] ) != 0 )
      {
        bitsVarBin[ ind ] += 1;
      }
#else
      bitsVarBin[ ind ] += lengthUvlc( abs( m_filterCoeffSet[ ind ][ i ] ) );
      if( abs( m_filterCoeffSet[ ind ][ i ] ) != 0 )
      {
        bitsVarBin[ ind ] += 1;
      }
#endif
    }
  }
  int zeroBitsVarBin = 0;
  for (int i = 0; i < alfShape.numCoeff - 1; i++)
  {
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
    if (i < alfShape.indexSecOrder)
    {
      zeroBitsVarBin += lengthGolomb(0, bestK[0]);
    }
    else
    {
      zeroBitsVarBin += lengthGolomb(0, bestK[1]);
    }
#else
    zeroBitsVarBin += lengthUvlc( 0 );
#endif
  }
#if ALF_IMPROVEMENT
  if (nonLinearFlag)
#else
  if (m_alfParamTemp.nonLinearFlag[ChannelType::LUMA])
#endif
  {
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    for (int ind = 0 + bitIdx * MAX_NUM_ALF_CLASSES; ind < numFilters + bitIdx * MAX_NUM_ALF_CLASSES; ++ind)
#else
    for (int ind = 0; ind < numFilters; ++ind)
#endif
    {
      for (int i = 0; i < alfShape.numCoeff - 1; i++)
      {
        if (!abs(m_filterCoeffSet[ind][i]))
        {
          m_filterClippSet[ind][i] = 0;
        }
      }
    }
  }

  double distForce0 = getDistCoeffForce0( codedVarBins, errorTabForce0Coeff, bitsVarBin, zeroBitsVarBin, numFilters);

  return distForce0;
}

double EncAdaptiveLoopFilter::getDistCoeffForce0( bool* codedVarBins, double errorForce0CoeffTab[MAX_NUM_ALF_CLASSES][2], int* bitsVarBin, int zeroBitsVarBin, const int numFilters)
{
  double distForce0 = 0;
  std::memset( codedVarBins, 0, sizeof( *codedVarBins ) * MAX_NUM_ALF_CLASSES );

  for( int filtIdx = 0; filtIdx < numFilters; filtIdx++ )
  {
    double costDiff = (errorForce0CoeffTab[filtIdx][0] + m_lambda[COMPONENT_Y] * zeroBitsVarBin) - (errorForce0CoeffTab[filtIdx][1] + m_lambda[COMPONENT_Y] * bitsVarBin[filtIdx]);
    codedVarBins[filtIdx] = costDiff > 0 ? true : false;
    distForce0 += errorForce0CoeffTab[filtIdx][codedVarBins[filtIdx] ? 1 : 0];
  }

  return distForce0;
}

int EncAdaptiveLoopFilter::lengthUvlc(int code)
{
  CHECK(code < 0,        "Unsigned VLC cannot be negative");
  CHECK(code == MAX_INT, "Maximum supported UVLC code is MAX_INT-1");

  int length = 1;
  int temp = ++code;

  while (1 != temp)
  {
    temp >>= 1;
    length += 2;
  }
  // Take care of cases where length > 32
  return (length >> 1) + ((length + 1) >> 1);
}

double EncAdaptiveLoopFilter::deriveFilterCoeffs( AlfCovariance* cov, AlfCovariance* covMerged, 
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  AlfClipIdx clipMerged[NUM_ALF_PRECISOIN][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF],
#else
  AlfClipIdx clipMerged[MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF], 
#endif
  AlfFilterShape& alfShape, AlfBankIdx* filterIndices, int numFilters, 
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  double errorTabForce0Coeff[NUM_ALF_PRECISOIN][MAX_NUM_ALF_CLASSES][2],
#else
  double errorTabForce0Coeff[MAX_NUM_ALF_CLASSES][2], 
#endif
  AlfParam& alfParam
#if ALF_IMPROVEMENT
, bool nonLinearFlag
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
, int classifierIdx, bool isMaxNum, int mergedPair[MAX_NUM_ALF_CLASSES][2], 
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  AlfCoeff mergedCoeff[NUM_ALF_PRECISOIN][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF], double mergedErr[NUM_ALF_PRECISOIN][MAX_NUM_ALF_CLASSES]
#else
  AlfCoeff mergedCoeff[MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF], double mergedErr[MAX_NUM_ALF_CLASSES]
#endif
#endif
)
{
  double error = 0.0;
  AlfCovariance& tmpCov = covMerged[MAX_NUM_ALF_CLASSES];
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  int changedClass = -1;
  if( !isMaxNum )
  {
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    for( int i = 0;i < NUM_ALF_PRECISOIN; i++ )
    {
      memcpy( clipMerged[i][numFilters - 1], clipMerged[i][numFilters], sizeof( AlfClipIdx[MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF]) );
    }
#else
    memcpy( clipMerged[numFilters - 1], clipMerged[numFilters], sizeof( clipMerged[numFilters] ) );
#endif
  }
#endif
  for( int filtIdx = 0; filtIdx < numFilters; filtIdx++ )
  {
    tmpCov.reset();
    bool found_clip = false;
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
    bool changedFilter = isMaxNum;
#endif
    for( int classIdx = 0; classIdx < MAX_NUM_ALF_CLASSES; classIdx++ )
    {
      if( filterIndices[classIdx] == filtIdx )
      {
        tmpCov += cov[classIdx];
        if( !found_clip )
        {
          found_clip = true; // clip should be at the adress of shortest one
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
          if( changedFilter == false && mergedPair[numFilters][0] == classIdx )
          {
            changedFilter = true;
            if( nonLinearFlag )
            {
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
              for( int i = 0; i < NUM_ALF_PRECISOIN; i++ )
              {
                std::fill_n(clipMerged[i][numFilters - 1][classIdx], MAX_NUM_ALF_LUMA_COEFF, 2);
              }
#else
              std::fill_n(clipMerged[numFilters - 1][classIdx], MAX_NUM_ALF_LUMA_COEFF, 2);
#endif
            }
          }
          changedClass = classIdx;
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
          for( int i = 0;i < NUM_ALF_PRECISOIN; i++ )
          {
            memcpy( m_filterCoeffSet[filtIdx + i * MAX_NUM_ALF_CLASSES], mergedCoeff[i][classIdx], sizeof( AlfCoeff[MAX_NUM_ALF_LUMA_COEFF] ) );
            errorTabForce0Coeff[i][filtIdx][1] = mergedErr[i][classIdx];
          }
#else
          memcpy( m_filterCoeffSet[filtIdx], mergedCoeff[classIdx], sizeof( AlfCoeff[MAX_NUM_ALF_LUMA_COEFF] ) );
          errorTabForce0Coeff[filtIdx][1] = mergedErr[classIdx];
#endif
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
          for( int i = 0;i < NUM_ALF_PRECISOIN; i++ )
          {
            std::copy_n(clipMerged[i][numFilters - 1][classIdx], MAX_NUM_ALF_LUMA_COEFF, m_filterClippSet[filtIdx + i * MAX_NUM_ALF_CLASSES]);
          }
#else
          std::copy_n(clipMerged[numFilters - 1][classIdx], MAX_NUM_ALF_LUMA_COEFF, m_filterClippSet[filtIdx]);
#endif
        }
      }
    }

    // Find coeffcients
    assert(alfShape.numCoeff == tmpCov.numCoeff);
#if ALF_IMPROVEMENT
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
    if( changedFilter )
    {
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
      deriveCoeffQuantMultipleBitDepths( m_filterClippSet[filtIdx], tmpCov, alfShape, nonLinearFlag, filtIdx, errorTabForce0Coeff, m_lambda[COMPONENT_Y] );
      for( int i = 0; i < NUM_ALF_PRECISOIN; i++ )
      {
        if( i > 0 )
        {
          memcpy( m_filterClippSet[filtIdx + i * MAX_NUM_ALF_CLASSES], m_filterClippSet[filtIdx], sizeof( AlfClipIdx[MAX_NUM_ALF_LUMA_COEFF] ) );
        }
        if( nonLinearFlag )
        {
          memcpy( clipMerged[i][numFilters - 1][changedClass], m_filterClippSet[filtIdx + i * MAX_NUM_ALF_CLASSES], sizeof( AlfClipIdx[MAX_NUM_ALF_LUMA_COEFF] ) );
        }
        memcpy( mergedCoeff[i][changedClass], m_filterCoeffSet[filtIdx + i * MAX_NUM_ALF_CLASSES], sizeof( AlfCoeff[MAX_NUM_ALF_LUMA_COEFF] ) );
        mergedErr[i][changedClass] = errorTabForce0Coeff[i][filtIdx][1];
      }
#else
      errorTabForce0Coeff[filtIdx][1] = tmpCov.pixAcc + deriveCoeffQuant( m_filterClippSet[filtIdx], m_filterCoeffSet[filtIdx], tmpCov, alfShape, COEFF_SCALE_BITS, nonLinearFlag);
      if( nonLinearFlag )
      {
        memcpy( clipMerged[numFilters - 1][changedClass], m_filterClippSet[filtIdx], sizeof( AlfClipIdx[MAX_NUM_ALF_LUMA_COEFF] ) );
      }
      memcpy( mergedCoeff[changedClass], m_filterCoeffSet[filtIdx], sizeof( AlfCoeff[MAX_NUM_ALF_LUMA_COEFF] ) );
      mergedErr[changedClass] = errorTabForce0Coeff[filtIdx][1];
#endif
    }
#elif JVET_AG0158_ALF_LUMA_COEFF_PRECISION

#else
    errorTabForce0Coeff[filtIdx][1] = tmpCov.pixAcc + deriveCoeffQuant( m_filterClippSet[filtIdx], m_filterCoeffSet[filtIdx], tmpCov, alfShape, COEFF_SCALE_BITS, nonLinearFlag);
#endif
#elif JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    
#else
    errorTabForce0Coeff[filtIdx][1] = tmpCov.pixAcc + deriveCoeffQuant(m_filterClippSet[filtIdx], m_filterCoeffSet[filtIdx], tmpCov, alfShape, COEFF_SCALE_BITS, false);
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    for (int i = 0; i < NUM_ALF_PRECISOIN; i++)
    {
      errorTabForce0Coeff[i][filtIdx][0] = tmpCov.pixAcc;
    }
    error += errorTabForce0Coeff[0][filtIdx][1];
#else
    errorTabForce0Coeff[filtIdx][0] = tmpCov.pixAcc;
    error += errorTabForce0Coeff[filtIdx][1];
#endif
  }
  return error;
}

double EncAdaptiveLoopFilter::deriveCoeffQuant(AlfClipIdx* filterClipp, AlfCoeff* filterCoeffQuant, const AlfCovariance& cov, const AlfFilterShape& shape, const int fractionalBits, const bool optimizeClip)
{
  const AlfCoeff factor   = 1 << fractionalBits;
  const AlfCoeff maxValue = factor - 1;
  const AlfCoeff minValue = -factor + 1;

  const int numCoeff = shape.numCoeff;
#if JVET_AF0177_ALF_COV_FLOAT
#if JVET_AK0065_TALF && !JVET_AE0139_ALF_IMPROVED_FIXFILTER
  float     filterCoeff[NUM_TALF_COEFF + 1];
#else
  float     filterCoeff[MAX_NUM_ALF_LUMA_COEFF];
#endif
#elif JVET_AK0065_TALF && !JVET_AE0139_ALF_IMPROVED_FIXFILTER
  double     filterCoeff[NUM_TALF_COEFF + 1];
#else
  double    filterCoeff[MAX_NUM_ALF_LUMA_COEFF];
#endif
#if JVET_AK0065_TALF && !JVET_AE0139_ALF_IMPROVED_FIXFILTER
  double cAc, bc, coeffDelta, cA[NUM_TALF_COEFF + 1];
#else
  double cAc, bc, coeffDelta, cA[MAX_NUM_ALF_LUMA_COEFF];
#endif

#if JVET_AD0222_ALF_RESI_CLASS
  cov.optimizeFilter( shape, filterClipp, filterCoeff, optimizeClip, m_enableLessClip );
#else
  cov.optimizeFilter( shape, filterClipp, filterCoeff, optimizeClip );
#endif
  roundFiltCoeff( filterCoeffQuant, filterCoeff, numCoeff, factor );

  for ( int i = 0; i < numCoeff - 1; i++ )
  {
    filterCoeffQuant[i] = std::min(maxValue, std::max(minValue, filterCoeffQuant[i]));
  }
  filterCoeffQuant[numCoeff - 1] = 0;

  int modified=1;
  bool isLumaFilter = numCoeff > 7 ? 1 : 0;
  if ((isLumaFilter && m_encCfg->getALFStrengthLuma() != 1.0) || (!isLumaFilter && m_encCfg->getALFStrengthChroma() != 1.0))
  {
    modified = 0;
  }
  double errRef = cov.calcErrorForCoeffs(filterClipp, filterCoeffQuant, numCoeff, fractionalBits);
  cov.calcInitErrorForCoeffs(&cAc, cA, &bc, filterClipp, filterCoeffQuant, numCoeff, fractionalBits);
  while( modified )
  {
    modified=0;
    for( int sign: {1, -1} )
    {
      double errMin = MAX_DOUBLE;
      int minInd = -1;
      coeffDelta = ( double )-sign / ( double )factor;

      for( int k = 0; k < numCoeff-1; k++ )
      {
        if (filterCoeffQuant[k] - sign > maxValue || filterCoeffQuant[k] - sign < minValue)
        {
          continue;
        }

        filterCoeffQuant[k] -= sign;

        double error = cov.calcErrorForCoeffsDelta(cAc, cA, bc, filterClipp, filterCoeffQuant, numCoeff, coeffDelta, k);
        if( error < errMin )
        {
          errMin = error;
          minInd = k;
        }
        filterCoeffQuant[k] += sign;
      }
      if( errMin < errRef )
      {
        filterCoeffQuant[minInd] -= sign;
        modified++;
        errRef = errMin;
        cov.updateErrorForCoeffsDelta(&cAc, cA, &bc, filterClipp, filterCoeffQuant, numCoeff, coeffDelta, minInd);
      }
    }
  }
  errRef = cov.calcErrorForCoeffs(filterClipp, filterCoeffQuant, numCoeff, fractionalBits); // recalculate for computational stability
  return errRef;
}

#if JVET_AF0177_ALF_COV_FLOAT
void EncAdaptiveLoopFilter::roundFiltCoeff(AlfCoeff* filterCoeffQuant, float* filterCoeff, const int numCoeff, const int factor)
#else
void EncAdaptiveLoopFilter::roundFiltCoeff(AlfCoeff* filterCoeffQuant, double* filterCoeff, const int numCoeff, const AlfCoeff factor)
#endif
{
  bool isLumaFilter = numCoeff > 7 ? 1 : 0;
  double alfStrength = isLumaFilter ? m_encCfg->getALFStrengthLuma() : m_encCfg->getALFStrengthChroma();
  for( int i = 0; i < numCoeff; i++ )
  {
    const int sign      = sgn2(filterCoeff[i]);
    const double absVal    = filterCoeff[i] * alfStrength * sign;
    filterCoeffQuant[i]    = int(std::min(absVal, 2.0) * factor + 0.5) * sign;
  }
}

#if JVET_AF0177_ALF_COV_FLOAT
void EncAdaptiveLoopFilter::roundFiltCoeffCCALF(AlfCoeff* filterCoeffQuant, float* filterCoeff, const int numCoeff, const int factor)
#else
void EncAdaptiveLoopFilter::roundFiltCoeffCCALF(AlfCoeff* filterCoeffQuant, double* filterCoeff, const int numCoeff, const AlfCoeff factor)
#endif
{
  for (int i = 0; i < numCoeff; i++)
  {
    const int sign = sgn2(filterCoeff[i]);

    double bestErr   = factor * factor;
    int    bestIndex = 0;

    const double val = filterCoeff[i] * m_encCfg->getCCALFStrength() * sign * factor;

    for (int k = 0; k < CCALF_CANDS_COEFF_NR; k++)
    {
      const double diff = val - CCALF_SMALL_TAB[k];
      const double err  = diff * diff;

      if (err < bestErr)
      {
        bestErr   = err;
        bestIndex = k;
      }
    }

    filterCoeffQuant[i] = CCALF_SMALL_TAB[bestIndex] * sign;
  }
}

void EncAdaptiveLoopFilter::mergeClasses(
  const AlfFilterShape& alfShape, AlfCovariance* cov, AlfCovariance* covMerged, AlfClipIdx clipMerged[MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF], const int numClasses, AlfBankIdx filterIndices[MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_CLASSES]
#if ALF_IMPROVEMENT
  , bool nonLinearFlag
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  , int mergedPair[MAX_NUM_ALF_CLASSES][2] 
#endif
)
{
  AlfClipIdx tmpClip[MAX_NUM_ALF_LUMA_COEFF];
  AlfClipIdx bestMergeClip[MAX_NUM_ALF_LUMA_COEFF];
  double  err[MAX_NUM_ALF_CLASSES];
  double  bestMergeErr = std::numeric_limits<double>::max();
  bool    availableClass[MAX_NUM_ALF_CLASSES];
  uint8_t indexList[MAX_NUM_ALF_CLASSES];
  uint8_t indexListTemp[MAX_NUM_ALF_CLASSES];
  int numRemaining = numClasses;

  std::fill_n(filterIndices[0], MAX_NUM_ALF_CLASSES * MAX_NUM_ALF_CLASSES, 0);
#if ALF_IMPROVEMENT
  int curNumBins = nonLinearFlag ? ALF_NUM_CLIP_VALS[ChannelType::LUMA] : 1;
  AlfClipIdx initClipIdx = nonLinearFlag ? ALF_NUM_CLIP_VALS[ChannelType::LUMA] / 2 : 0;
#endif
  for( int i = 0; i < numClasses; i++ )
  {
    filterIndices[numRemaining - 1][i] = i;
    indexList[i] = i;
    availableClass[i] = true;
    covMerged[i] = cov[i];
#if ALF_IMPROVEMENT
    covMerged[i].numBins = curNumBins;
#else
    covMerged[i].numBins = m_alfParamTemp.nonLinearFlag[ChannelType::LUMA] ? ALF_NUM_CLIP_VALS[ChannelType::LUMA] : 1;
#endif
  }

  // Try merging different covariance matrices

  // temporal AlfCovariance structure is allocated as the last element in covMerged array, the size of covMerged is MAX_NUM_ALF_CLASSES + 1
  AlfCovariance& tmpCov = covMerged[MAX_NUM_ALF_CLASSES];
#if ALF_IMPROVEMENT
  tmpCov.numBins        = curNumBins;
  for( int i = 0; i < MAX_NUM_ALF_CLASSES; i++ )
  {
    for( int j = 0; j < MAX_NUM_ALF_CLASSES; j++ )
    {
      classChanged[i][j] = true;
      memset(clipHistory[i][j], 0, sizeof(AlfClipIdx) * MAX_NUM_ALF_LUMA_COEFF);
    }
  }
  memset(errorHistory, 0, sizeof(double) * MAX_NUM_ALF_CLASSES * MAX_NUM_ALF_CLASSES);
#else
  tmpCov.numBins        = m_alfParamTemp.nonLinearFlag[ChannelType::LUMA] ? ALF_NUM_CLIP_VALS[ChannelType::LUMA] : 1;
#endif

  // init Clip
  for( int i = 0; i < numClasses; i++ )
  {
    AlfClipIdx* clipIdxs = clipMerged[numRemaining - 1][i];
#if ALF_IMPROVEMENT
    std::fill_n(clipIdxs, MAX_NUM_ALF_LUMA_COEFF, initClipIdx);
    if (nonLinearFlag)
#else
    std::fill_n(clipIdxs, MAX_NUM_ALF_LUMA_COEFF, m_alfParamTemp.nonLinearFlag[ChannelType::LUMA] ? ALF_NUM_CLIP_VALS[ChannelType::LUMA] / 2 : 0);
    if (m_alfParamTemp.nonLinearFlag[ChannelType::LUMA])
#endif
    {
#if JVET_AD0222_ALF_RESI_CLASS
      err[i] = covMerged[i].optimizeFilterClip( alfShape, clipMerged[numRemaining - 1][i], m_enableLessClip );
#else
      err[i] = covMerged[i].optimizeFilterClip(alfShape, clipIdxs);
#endif
    }
    else
    {
      err[i] = covMerged[i].calculateError(clipIdxs);
    }
  }

  while( numRemaining >= 2 )
  {
    double errorMin = std::numeric_limits<double>::max();
    int bestToMergeIdx1 = 0, bestToMergeIdx2 = 1;

    for( int i = 0; i < numClasses - 1; i++ )
    {
      if( availableClass[i] )
      {
        for( int j = i + 1; j < numClasses; j++ )
        {
          if( availableClass[j] )
          {
            double error1 = err[i];
            double error2 = err[j];

            tmpCov.add( covMerged[i], covMerged[j] );
            for( int l = 0; l < MAX_NUM_ALF_LUMA_COEFF; ++l )
            {
              tmpClip[l] = (clipMerged[numRemaining-1][i][l] + clipMerged[numRemaining-1][j][l] + 1 ) >> 1;
            }
#if ALF_IMPROVEMENT
            double errorMerged = 0;
            if (classChanged[i][j])
            {
              errorMerged = tmpCov.calculateError(tmpClip);
              classChanged[i][j] = false;
              errorHistory[i][j] = errorMerged;
              memcpy(clipHistory[i][j], tmpClip, sizeof(tmpClip));
            }
            else
            {
              errorMerged = errorHistory[i][j];
              memcpy(tmpClip, clipHistory[i][j], sizeof(tmpClip));
            }
#else
            double errorMerged = m_alfParamTemp.nonLinearFlag[ChannelType::LUMA] ? tmpCov.optimizeFilterClip(alfShape, tmpClip) : tmpCov.calculateError(tmpClip);
#endif
            double error = errorMerged - error1 - error2;

            if( error < errorMin )
            {
              bestMergeErr = errorMerged;
              memcpy(bestMergeClip, tmpClip, sizeof(bestMergeClip));
              errorMin = error;
              bestToMergeIdx1 = i;
              bestToMergeIdx2 = j;
            }
          }
        }
      }
    }

    covMerged[bestToMergeIdx1] += covMerged[bestToMergeIdx2];
    std::copy_n(&clipMerged[numRemaining - 1][0][0], MAX_NUM_ALF_CLASSES * MAX_NUM_ALF_LUMA_COEFF, &clipMerged[numRemaining - 2][0][0]);
    std::copy_n(bestMergeClip, MAX_NUM_ALF_LUMA_COEFF, clipMerged[numRemaining - 2][bestToMergeIdx1]);
    err[bestToMergeIdx1] = bestMergeErr;
    availableClass[bestToMergeIdx2] = false;
#if ALF_IMPROVEMENT
    for (int i = 0; i < numClasses; i++)
    {
      classChanged[bestToMergeIdx1][i] = classChanged[i][bestToMergeIdx1] = true;
    }
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
    mergedPair[numRemaining - 1][0] = bestToMergeIdx1;
    mergedPair[numRemaining - 1][1] = bestToMergeIdx2;
    if( numRemaining == 2 )
    {
      int ind = 0;
      for (int i = 0; i < numClasses; i++)
      {
        if( availableClass[i] )
        {
          mergedPair[numRemaining - 2][ind] = i;
          ind++;
        }
      }
    }
#endif
    for( int i = 0; i < numClasses; i++ )
    {
      if( indexList[i] == bestToMergeIdx2 )
      {
        indexList[i] = bestToMergeIdx1;
      }
    }

    numRemaining--;
    if( numRemaining <= numClasses )
    {
      std::memcpy( indexListTemp, indexList, sizeof( uint8_t ) * numClasses );

      bool exist = false;
      int ind = 0;

      for( int j = 0; j < numClasses; j++ )
      {
        exist = false;
        for( int i = 0; i < numClasses; i++ )
        {
          if( indexListTemp[i] == j )
          {
            exist = true;
            break;
          }
        }

        if( exist )
        {
          for( int i = 0; i < numClasses; i++ )
          {
            if( indexListTemp[i] == j )
            {
              filterIndices[numRemaining - 1][i] = ind;
              indexListTemp[i] = -1;
            }
          }
          ind++;
        }
      }
    }
  }
}

#if ALF_IMPROVEMENT
void EncAdaptiveLoopFilter::getFrameStats(ChannelType channel, int shapeIdx, int altIdx
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  , int fixedFilterSetIdx
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  , int classifierIdx
#endif
)
{
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  int fIdx = 0, cIdx = 0;
  int numClassifier = 1;
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  numClassifier = isLuma(channel) ? ALF_NUM_CLASSIFIER : 1;
  cIdx = classifierIdx;
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  fIdx = fixedFilterSetIdx;
#endif
  fIdx = fIdx * numClassifier + cIdx;
#endif
  int numClasses = isLuma( channel ) ? MAX_NUM_ALF_CLASSES : 1;
  // When calling this function m_ctuEnableFlag shall be set to 0 for CTUs using alternative APS
  // Here we compute frame stats for building new alternative filters
  for( int i = 0; i < numClasses; i++ )
  {
    m_alfCovarianceFrame[channel][shapeIdx][i].reset(ALF_NUM_CLIP_VALS[channel]);
  }
    
  if( isLuma( channel ) )
  {
    getFrameStat(m_alfCovarianceFrame[ChannelType::LUMA][shapeIdx], m_alfCovariance[COMPONENT_Y][shapeIdx], m_modes[COMPONENT_Y], numClasses, altIdx
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
    , fIdx
#endif
    );
  }
  else
  {
    getFrameStat(m_alfCovarianceFrame[ChannelType::CHROMA][shapeIdx], m_alfCovariance[COMPONENT_Cb][shapeIdx], m_modes[COMPONENT_Cb], numClasses, altIdx
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
      , fIdx
#endif
    );
    getFrameStat(m_alfCovarianceFrame[ChannelType::CHROMA][shapeIdx], m_alfCovariance[COMPONENT_Cr][shapeIdx], m_modes[COMPONENT_Cr], numClasses, altIdx
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
      , fIdx
#endif
    );
  }
}
#else
void EncAdaptiveLoopFilter::getFrameStats(ChannelType channel, int shapeIdx)
{
  int numClasses = isLuma( channel ) ? MAX_NUM_ALF_CLASSES : 1;
  int numAlternatives = isLuma( channel ) ? 1 : m_alfParamTemp.numAlternativesChroma;
  // When calling this function m_ctuEnableFlag shall be set to 0 for CTUs using alternative APS
  // Here we compute frame stats for building new alternative filters
  for( int altIdx = 0; altIdx < numAlternatives; ++altIdx )
  {
    for( int i = 0; i < numClasses; i++ )
    {
      m_alfCovarianceFrame[channel][shapeIdx][isLuma(channel) ? i : altIdx].reset(ALF_NUM_CLIP_VALS[channel]);
    }
    if( isLuma( channel ) )
    {
      getFrameStat(m_alfCovarianceFrame[ChannelType::LUMA][shapeIdx], m_alfCovariance[COMPONENT_Y][shapeIdx],
                   m_modes[COMPONENT_Y], numClasses, altIdx);
    }
    else
    {
      getFrameStat(m_alfCovarianceFrame[ChannelType::CHROMA][shapeIdx], m_alfCovariance[COMPONENT_Cb][shapeIdx],
                   m_modes[COMPONENT_Cb], numClasses, altIdx);
      getFrameStat(m_alfCovarianceFrame[ChannelType::CHROMA][shapeIdx], m_alfCovariance[COMPONENT_Cr][shapeIdx],
                   m_modes[COMPONENT_Cr], numClasses, altIdx);
    }
  }
}
#endif

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
void EncAdaptiveLoopFilter::getFrameStat(AlfCovariance *frameCov, AlfCovariance ***ctbCov, AlfMode *ctbEnableFlags, const int numClasses, int altIdx, int fIdx)
#else
void EncAdaptiveLoopFilter::getFrameStat(AlfCovariance *frameCov, AlfCovariance **ctbCov, AlfMode *ctbEnableFlags, const int numClasses, int altIdx)
#endif
{
#if !ALF_IMPROVEMENT
  const ChannelType channel = numClasses > 1 ? ChannelType::LUMA : ChannelType::CHROMA;
#endif
  for( int ctuIdx = 0; ctuIdx < m_numCTUsInPic; ctuIdx++ )
  {
#if ALF_IMPROVEMENT
    AlfMode m = ctbEnableFlags[ctuIdx];
    if (m != AlfMode::OFF)
    {
      int ctbAltIdx = numClasses > 1  ? alfLumaAltIdx( m ) : m - AlfMode::CHROMA0;
      if (altIdx == ctbAltIdx)
      {
        for( int classIdx = 0; classIdx < numClasses; classIdx++ )
        {
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
          frameCov[numClasses > 1 ? classIdx : altIdx] += ctbCov[ctuIdx][fIdx][classIdx];
#else
          frameCov[numClasses > 1 ? classIdx : altIdx] += ctbCov[ctuIdx][classIdx];
#endif
        }
      }
#else
    if (ctbEnableFlags[ctuIdx] != AlfMode::OFF)
    {
      for( int classIdx = 0; classIdx < numClasses; classIdx++ )
      {
        if (isLuma(channel) || altIdx == ctbEnableFlags[ctuIdx] - AlfMode::CHROMA0)
        {
          frameCov[isLuma( channel ) ? classIdx : altIdx] += ctbCov[ctuIdx][classIdx];
        }
      }
#endif
    }
  }
}

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
template<bool alfWSSD, bool reuse>
#endif
void EncAdaptiveLoopFilter::deriveStatsForFiltering( PelUnitBuf& orgYuv, PelUnitBuf& recYuv, CodingStructure& cs )
{
  int ctuRsAddr = 0;
  const int numberOfComponents = getNumberValidComponents( m_chromaFormat );

  // init CTU stats buffers
  for( int compIdx = 0; compIdx < numberOfComponents; compIdx++ )
  {
    const ComponentID compID = ComponentID( compIdx );
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS || JVET_AE0139_ALF_IMPROVED_FIXFILTER
    int numFixedFilter = 1, numClassifier = 1;
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
    numClassifier = isLuma( compID )  ? ALF_NUM_CLASSIFIER : 1;
#endif
#endif
    const int numClasses = isLuma( compID ) ? MAX_NUM_ALF_CLASSES : 1;

    for (int shape = 0; shape != m_filterShapes[toChannelType(compID)].size(); shape++)
    {
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
      AlfFilterType filterType = m_filterShapes[toChannelType(compID)][shape].filterType;
      if( m_filterTypeTest[toChannelType(compID)][filterType] == false )
      {
        continue;
      }
      if( m_alfCovariance[compIdx][shape] )
      {
        numFixedFilter = numFixedFilters(m_encCfg, filterType);
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS || JVET_AE0139_ALF_IMPROVED_FIXFILTER
        for( int ctuIdx = 0; ctuIdx < m_numCTUsInPic; ctuIdx++ )
        {
          for( int s = 0; s < numClassifier * numFixedFilter; s++)
          {
#if JVET_AD0222_ALF_RESI_CLASS
            if( s % numClassifier == ALF_CLASSIFIER_INDEX_RESI && isLuma(compID) && cs.slice->isIntra() )
            {
              continue;
            }
#endif
            if( m_alfCovariance[compIdx][shape][ctuIdx][s] )
            {
              for( int classIdx = 0; classIdx < numClasses; classIdx++ )
              {
                m_alfCovariance[compIdx][shape][ctuIdx][s][classIdx].reset(ALF_NUM_CLIP_VALS[toChannelType(compID)]);   
              }
            }
          }
        }
      }
#else
      for( int classIdx = 0; classIdx < numClasses; classIdx++ )
      {
        for( int ctuIdx = 0; ctuIdx < m_numCTUsInPic; ctuIdx++ )
        {
          m_alfCovariance[compIdx][shape][ctuIdx][classIdx].reset(ALF_NUM_CLIP_VALS[toChannelType(compID)]);
        }
      }
#endif
    }
  }

  // init Frame stats buffers
  for (auto chType = ChannelType::LUMA; chType <= ::getLastChannel(m_chromaFormat); chType++)
  {
    const int numAlts    = isLuma(chType) ? 1 : ALF_MAX_NUM_ALTERNATIVES_CHROMA;
    const int numClasses = isLuma(chType) ? MAX_NUM_ALF_CLASSES : 1;

    for( int altIdx = 0; altIdx < numAlts; ++altIdx )
    {
      for (int shape = 0; shape != m_filterShapes[chType].size(); shape++)
      {
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
        if (m_alfCovarianceFrame[chType][shape] == nullptr)
        {
          continue;
        }
#endif
        for (int classIdx = 0; classIdx < numClasses; classIdx++)
        {
          m_alfCovarianceFrame[chType][shape][isLuma(chType) ? classIdx : altIdx].reset(ALF_NUM_CLIP_VALS[chType]);
        }
      }
    }
  }

#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF
  PelUnitBuf recYuvBeforeDb = m_tempBufBeforeDb.getBuf( cs.area );
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
  PelUnitBuf recYuvResi = m_tempBufResi.getBuf(cs.area);
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
  PelUnitBuf recYuvGauss = m_tempBufGaussFilter.getBuf( cs.area );
#endif
  const PreCalcValues& pcv = *cs.pcv;
  bool clipTop = false, clipBottom = false, clipLeft = false, clipRight = false;
  int numHorVirBndry = 0, numVerVirBndry = 0;
  int horVirBndryPos[] = { 0, 0, 0 };
  int verVirBndryPos[] = { 0, 0, 0 };

  for( int yPos = 0; yPos < m_picHeight; yPos += m_maxCUHeight )
  {
    for( int xPos = 0; xPos < m_picWidth; xPos += m_maxCUWidth )
    {
      const int width = ( xPos + m_maxCUWidth > m_picWidth ) ? ( m_picWidth - xPos ) : m_maxCUWidth;
      const int height = ( yPos + m_maxCUHeight > m_picHeight ) ? ( m_picHeight - yPos ) : m_maxCUHeight;
      int rasterSliceAlfPad = 0;
      if( isCrossedByVirtualBoundaries( cs, xPos, yPos, width, height, clipTop, clipBottom, clipLeft, clipRight, numHorVirBndry, numVerVirBndry, horVirBndryPos, verVirBndryPos, rasterSliceAlfPad ) )
      {
        int yStart = yPos;
        for( int i = 0; i <= numHorVirBndry; i++ )
        {
          const int yEnd = i == numHorVirBndry ? yPos + height : horVirBndryPos[i];
          const int h = yEnd - yStart;
          const bool clipT = ( i == 0 && clipTop ) || ( i > 0 ) || ( yStart == 0 );
          const bool clipB = ( i == numHorVirBndry && clipBottom ) || ( i < numHorVirBndry ) || ( yEnd == pcv.lumaHeight );
          int xStart = xPos;
          for( int j = 0; j <= numVerVirBndry; j++ )
          {
            const int xEnd = j == numVerVirBndry ? xPos + width : verVirBndryPos[j];
            const int w = xEnd - xStart;
            const bool clipL = ( j == 0 && clipLeft ) || ( j > 0 ) || ( xStart == 0 );
            const bool clipR = ( j == numVerVirBndry && clipRight ) || ( j < numVerVirBndry ) || ( xEnd == pcv.lumaWidth );
            const int wBuf = w + (clipL ? 0 : MAX_ALF_PADDING_SIZE) + (clipR ? 0 : MAX_ALF_PADDING_SIZE);
            const int hBuf = h + (clipT ? 0 : MAX_ALF_PADDING_SIZE) + (clipB ? 0 : MAX_ALF_PADDING_SIZE);
            PelUnitBuf recBuf = m_tempBuf2.subBuf( UnitArea( cs.area.chromaFormat, Area( 0, 0, wBuf, hBuf ) ) );
            recBuf.copyFrom( recYuv.subBuf( UnitArea( cs.area.chromaFormat, Area( xStart - (clipL ? 0 : MAX_ALF_PADDING_SIZE), yStart - (clipT ? 0 : MAX_ALF_PADDING_SIZE), wBuf, hBuf ) ) ) );
            // pad top-left unavailable samples for raster slice
            if ( xStart == xPos && yStart == yPos && ( rasterSliceAlfPad & 1 ) )
            {
              recBuf.padBorderPel( MAX_ALF_PADDING_SIZE, 1 );
            }

            // pad bottom-right unavailable samples for raster slice
            if ( xEnd == xPos + width && yEnd == yPos + height && ( rasterSliceAlfPad & 2 ) )
            {
              recBuf.padBorderPel( MAX_ALF_PADDING_SIZE, 2 );
            }
#if JVET_AA0095_ALF_MIRRORED_PADDING
            recBuf.mirrorBorderPel( MAX_ALF_PADDING_SIZE );
#else
            recBuf.extendBorderPel( MAX_ALF_PADDING_SIZE );
#endif
            recBuf = recBuf.subBuf( UnitArea ( cs.area.chromaFormat, Area( clipL ? 0 : MAX_ALF_PADDING_SIZE, clipT ? 0 : MAX_ALF_PADDING_SIZE, w, h ) ) );

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
            PaddingInfo p( true, xStart, xPos, xEnd, yStart, yPos, yEnd, wBuf, hBuf, rasterSliceAlfPad, width, height, clipL, clipR, clipT, clipB );
#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF
            PelUnitBuf bufBeforeDb = padSubBuf(cs, m_tempBufBeforeDb, m_tempBufBeforeDb2, ChromaFormat::_400, p, false);
#endif
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
            PelUnitBuf bufResi = padSubBuf(cs, m_tempBufResi, m_tempBufResi2, ChromaFormat::_400, p, false);
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
            PelUnitBuf bufGauss = padSubBuf(cs, m_tempBufGaussFilter, m_tempBufGaussFilter2, ChromaFormat::_400, p, false);
#endif
            const UnitArea area( m_chromaFormat, Area( 0, 0, w, h ) );
            const UnitArea areaDst( m_chromaFormat, Area( xStart, yStart, w, h ) );
            for( int compIdx = 0; compIdx < numberOfComponents; compIdx++ )
            {
              const ComponentID compID = ComponentID( compIdx );
              const CompArea& compArea = area.block( compID );

              ptrdiff_t recStride = recBuf.get(compID).stride;
              Pel* rec = recBuf.get( compID ).bufAt( compArea );

              ptrdiff_t orgStride = orgYuv.get(compID).stride;
              Pel* org = orgYuv.get(compID).bufAt(xStart >> ::getComponentScaleX(compID, m_chromaFormat), yStart >> ::getComponentScaleY(compID, m_chromaFormat));

              ptrdiff_t orgLumaStride = orgYuv.get(COMPONENT_Y).stride;
              Pel      *orgLuma       = orgYuv.get(COMPONENT_Y).bufAt(xStart, yStart);

#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF
              ptrdiff_t beforeDbStride = isLuma(compID) ? bufBeforeDb.get(compID).stride : 0;
              Pel* beforeDb = isLuma(compID) ? bufBeforeDb.get( compID ).bufAt( compArea ) : nullptr;
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
              ptrdiff_t resiStride = isLuma(compID) ? bufResi.get(compID).stride : 0;
              Pel*      resi       = isLuma(compID) ? bufResi.get(compID).bufAt(compArea) : nullptr;
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
              ptrdiff_t gaussStride = isLuma( compID ) ? bufGauss.get(compID).stride : 0;
              Pel* gaussPtr = isLuma( compID ) ? bufGauss.get(compID).bufAt( compArea ) : nullptr;
#endif

              ChannelType chType = toChannelType( compID );

              for (int shape = 0; shape != m_filterShapes[chType].size(); shape++)
              {
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
                AlfFilterType filterType = m_filterShapes[chType][shape].filterType;
                if (m_filterTypeTest[chType][filterType] == false)
                {
                  continue;
                }
                int numFixedFilterSet = numFixedFilters(m_encCfg, filterType);
                const CompArea &compAreaDst = areaDst.block(compID);
                for (int fixedFilterSetIdx = 0; fixedFilterSetIdx < numFixedFilterSet; fixedFilterSetIdx++)
                {
#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF
                  int realFixedFilterSetIdx = m_encCfg->getALFAllowPredefinedFiltersFast() ? m_bestFixedFilterIdx[compID] : fixedFilterSetIdx;
                  PelUnitBuf bufF0 = padSubBuf(cs, m_fixedFilterPel[realFixedFilterSetIdx], m_tempBufFixedFilter[0], ChromaFormat::_400, p, false);
                  PelUnitBuf bufF1 = padSubBuf(cs, m_fixedFilterPel[realFixedFilterSetIdx + NUM_FIX_CLASSIFIER], m_tempBufFixedFilter[1], ChromaFormat::_400, p, false);
                  ptrdiff_t bufF0Stride = bufF0.get(compID).stride;
                  Pel* f0 = bufF0.get(compID).bufAt( compArea );
                  ptrdiff_t bufF1Stride = bufF1.get(compID).stride;
                  Pel* f1 = bufF1.get(compID).bufAt( compArea );
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
                  getBlkStats<alfWSSD, reuse>(m_alfCovariance[compIdx][shape][ctuRsAddr], m_filterShapes[chType][shape], compIdx ? nullptr : m_classifier, org, orgStride, orgLuma, orgLumaStride, rec, recStride, beforeDb, beforeDbStride, f0, bufF0Stride, f1, bufF1Stride
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
                    , gaussPtr, gaussStride
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
                    , resi, resiStride
#endif
                    , compAreaDst, compArea, chType, fixedFilterSetIdx, cs.slice->isIntra());
#else
                  getBlkStats(m_alfCovariance[compIdx][shape][ctuRsAddr], m_filterShapes[chType][shape], compIdx ? nullptr : m_classifier, org, orgStride, orgLuma, orgLumaStride, rec, recStride, beforeDb, beforeDbStride, f0, bufF0Stride, f1, bufF1Stride
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
                    , gaussPtr, gaussStride
#endif
                    , compAreaDst, compArea, chType, fixedFilterSetIdx, cs.slice->isIntra());
#endif
                }
#else
                const CompArea &compAreaDst = areaDst.block(compID);
                getBlkStats(m_alfCovariance[compIdx][shape][ctuRsAddr], m_filterShapes[chType][shape],
                            compIdx ? nullptr : m_classifier, org, orgStride, orgLuma, orgLumaStride, rec, recStride,
                            compAreaDst, compArea, chType
#if !ALF_IMPROVEMENT
                  , ((compIdx == 0) ? m_alfVBLumaCTUHeight : m_alfVBChmaCTUHeight), (compIdx == 0) ? m_alfVBLumaPos : m_alfVBChmaPos
#endif
                );
#endif
              }
            }

            xStart = xEnd;
          }

          yStart = yEnd;
        }
#if !JVET_AE0139_ALF_IMPROVED_FIXFILTER
        for( int compIdx = 0; compIdx < numberOfComponents; compIdx++ )
        {
          const ComponentID compID = ComponentID( compIdx );

          ChannelType chType = toChannelType( compID );

          for (int shape = 0; shape != m_filterShapes[chType].size(); shape++)
          {
            const int numClasses = isLuma( compID ) ? MAX_NUM_ALF_CLASSES : 1;

            for( int classIdx = 0; classIdx < numClasses; classIdx++ )
            {
              m_alfCovarianceFrame[chType][shape][isLuma(compID) ? classIdx : 0] +=
                m_alfCovariance[compIdx][shape][ctuRsAddr][classIdx];
            }
          }
        }
#endif
      }
      else
      {
        const UnitArea area(m_chromaFormat, Area(xPos, yPos, width, height));

        for (int compIdx = 0; compIdx < numberOfComponents; compIdx++)
        {
          const ComponentID compID   = ComponentID(compIdx);
          const CompArea &  compArea = area.block(compID);

          ptrdiff_t recStride = recYuv.get(compID).stride;
          Pel *rec       = recYuv.get(compID).bufAt(compArea);

#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF
          ptrdiff_t beforeDbStride = isLuma(compID) ? recYuvBeforeDb.get(compID).stride : 0;
          Pel* beforeDb = isLuma(compID) ? recYuvBeforeDb.get( compID ).bufAt( compArea ) : nullptr;
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
          ptrdiff_t gaussStride = isLuma(compID) ? recYuvGauss.get(compID).stride : 0;
          Pel* gaussPtr = isLuma(compID) ? recYuvGauss.get(compID).bufAt( compArea ) : nullptr;
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
          ptrdiff_t resiStride = isLuma(compID) ? recYuvResi.get(compID).stride : 0;
          Pel*      resi       = isLuma(compID) ? recYuvResi.get(compID).bufAt(compArea) : nullptr;
#endif
          ptrdiff_t orgStride = orgYuv.get(compID).stride;
          Pel *org       = orgYuv.get(compID).bufAt(compArea);

          ptrdiff_t orgLumaStride = orgYuv.get(COMPONENT_Y).stride;
          Pel      *orgLuma       = orgYuv.get(COMPONENT_Y).bufAt(area.block(COMPONENT_Y));

          ChannelType chType = toChannelType(compID);

          for (int shape = 0; shape != m_filterShapes[chType].size(); shape++)
          {
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
            AlfFilterType filterType = m_filterShapes[chType][shape].filterType;
            if (m_filterTypeTest[chType][filterType] == false)
            {
              continue;
            }
            int numFixedFilterSet = numFixedFilters(m_encCfg, filterType);
            for (int fixedFilterSetIdx = 0; fixedFilterSetIdx < numFixedFilterSet; fixedFilterSetIdx++)
            {
              int realFixedFilterSetIdx = m_encCfg->getALFAllowPredefinedFiltersFast() ? m_bestFixedFilterIdx[compID] : fixedFilterSetIdx;
              ptrdiff_t bufF0Stride = m_fixedFilterPel[realFixedFilterSetIdx].get(compID).stride;
              Pel* f0 = m_fixedFilterPel[realFixedFilterSetIdx].get(compID).bufAt(compArea);

              ptrdiff_t bufF1Stride = m_fixedFilterPel[realFixedFilterSetIdx + NUM_FIX_CLASSIFIER].get(compID).stride;
              Pel* f1 = m_fixedFilterPel[realFixedFilterSetIdx + NUM_FIX_CLASSIFIER].get(compID).bufAt(compArea);
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
              getBlkStats<alfWSSD, reuse>(m_alfCovariance[compIdx][shape][ctuRsAddr], m_filterShapes[chType][shape], compIdx ? nullptr : m_classifier, org, orgStride, orgLuma, orgLumaStride, rec, recStride, beforeDb, beforeDbStride, f0, bufF0Stride, f1, bufF1Stride
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
                , gaussPtr, gaussStride
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
                , resi, resiStride
#endif
                , compArea, compArea, chType, fixedFilterSetIdx, cs.slice->isIntra());
#else
              getBlkStats(m_alfCovariance[compIdx][shape][ctuRsAddr], m_filterShapes[chType][shape], compIdx ? nullptr : m_classifier, org, orgStride, orgLuma, orgLumaStride, rec, recStride, beforeDb, beforeDbStride, f0, bufF0Stride, f1, bufF1Stride
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
                , gaussPtr, gaussStride
#endif
                , compArea, compArea, chType, fixedFilterSetIdx, cs.slice->isIntra());
#endif
            }
#else
            getBlkStats(m_alfCovariance[compIdx][shape][ctuRsAddr], m_filterShapes[chType][shape],
                        compIdx ? nullptr : m_classifier, org, orgStride, orgLuma, orgLumaStride, rec, recStride,
                        compArea, compArea, chType
#if !ALF_IMPROVEMENT
              , ((compIdx == 0) ? m_alfVBLumaCTUHeight : m_alfVBChmaCTUHeight), (compIdx == 0) ? m_alfVBLumaPos : m_alfVBChmaPos
#endif
            );

            const int numClasses = isLuma(compID) ? MAX_NUM_ALF_CLASSES : 1;
            for (int classIdx = 0; classIdx < numClasses; classIdx++)
            {
              m_alfCovarianceFrame[chType][shape][isLuma(compID) ? classIdx : 0] +=
                m_alfCovariance[compIdx][shape][ctuRsAddr][classIdx];
            }
#endif
          }
        }
      }
      ctuRsAddr++;
    }
  }
#if ALF_IMPROVEMENT
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  if( m_alfWSSD )
  {
    initDistortion<true>(cs);
  }
  else
  {
    initDistortion<false>(cs);
  }
#else
  initDistortion();
#endif
#endif
}

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
void EncAdaptiveLoopFilter::deriveBestFixedFilterIdx(PelUnitBuf& orgYuv, CodingStructure& cs)
{
  for (int compIdx = 0; compIdx < MAX_NUM_COMPONENT; compIdx++)
  {
    m_bestFixedFilterIdx[compIdx] = -1;
    if (!m_encCfg->getALFAllowPredefinedFilters() || !m_encCfg->getALFAllowPredefinedFiltersFast())
    {      
      continue;
    }
    ComponentID compID = (ComponentID)compIdx;
    int picHeight = isLuma(compID) ? m_picHeight : m_picHeightChroma;
    int picWidth = isLuma(compID) ? m_picWidth : m_picWidthChroma;
    int numFilter = isLuma(compID) ? NUM_FIX_CLASSIFIER : 1;
    uint64_t minDist = MAX_UINT64;
    const ptrdiff_t strideOrg = cs.getTrueOrgBuf().get(compID).stride;
    const ptrdiff_t strideRec = m_tempBuf.get(compID).stride;
    for (int fixFilterSetIdx = 0; fixFilterSetIdx < NUM_FIX_CANDIDATES; fixFilterSetIdx++)
    {
      uint64_t dist = 0;
      for (int filt = 0; filt < numFilter; filt++)
      {
        int filterSetIdx = filt * NUM_FIX_CANDIDATES + fixFilterSetIdx;
        int shift = 4;
        int offset = 1 << (shift - 1);
        uint64_t bestDistScaling = MAX_UINT64;
        const ptrdiff_t strideFix = m_fixedFilterPel[filterSetIdx].get(compID).stride;
        for (int scaling = 1; scaling <= 24; scaling++)
        {
          uint64_t distScaling = 0;
          const Pel* org = cs.getTrueOrgBuf().get(compID).buf;
          const Pel* rec = m_tempBuf.get(compID).buf;
          const Pel* fix = m_fixedFilterPel[filterSetIdx].get(compID).buf;
          for (int y = 0; y < picHeight; y++)
          {
            for (int x = 0; x < picWidth; x++)
            {              
              Pel off = fix[x] - rec[x];
              int sign = off < 0 ? -1 : +1;
              off = sign * ((abs(off) * scaling + offset) >> shift);
              Pel fixResult = ClipPel(rec[x] + off, m_clpRngs.comp[compIdx]);
              distScaling += (org[x] - fixResult) * (org[x] - fixResult);
            }
            org += strideOrg;
            rec += strideRec;
            fix += strideFix;
          }
          if (distScaling < bestDistScaling)
          {
            bestDistScaling = distScaling;
          }
        }
        dist += bestDistScaling;
      }
      if (dist < minDist)
      {
        m_bestFixedFilterIdx[compIdx] = fixFilterSetIdx;
        minDist = dist;
      }
    }
  }
}
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
template<bool m_alfWSSD, bool reuse>
#endif
void EncAdaptiveLoopFilter::getBlkStats(AlfCovariance **alfCovariance, const AlfFilterShape &shape, AlfClassifier ***classifier, Pel *org, const ptrdiff_t orgStride, const Pel *orgLuma, const ptrdiff_t orgLumaStride, Pel *rec, const ptrdiff_t recStride, Pel* beforeDb, const ptrdiff_t beforeDbStride, Pel *bufF0, const ptrdiff_t bufF0Stride, Pel *bufF1, const ptrdiff_t bufF1Stride
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
  , Pel* bufGauss, const ptrdiff_t bufGaussStride
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
  , const Pel* resi, const ptrdiff_t resiStride
#endif
  , const CompArea &areaDst, const CompArea &area, const ChannelType channel, int fixedFilterSetIdx, bool isIntra)
#else
void EncAdaptiveLoopFilter::getBlkStats(AlfCovariance *alfCovariance, const AlfFilterShape &shape, AlfClassifier **classifier, Pel *org, const ptrdiff_t orgStride, const Pel *orgLuma, const ptrdiff_t orgLumaStride, Pel *rec, const ptrdiff_t recStride, const CompArea &areaDst, const CompArea &area, const ChannelType channel
#if !ALF_IMPROVEMENT
  , int vbCTUHeight, int vbPos
#endif
)
#endif
{
  Pel ELocal[MAX_NUM_ALF_LUMA_COEFF][MAX_ALF_NUM_CLIP_VALS];

  const int numBins = ALF_NUM_CLIP_VALS[channel];
#if JVET_AF0177_ALF_COV_FLOAT
  const float strength =
    isLuma(channel) ? m_encCfg->getALFStrengthTargetLuma() : m_encCfg->getALFStrengthTargetChroma();
  const float invStrength = strength != 0.0f ? 1.0f / strength : 0.0f;
#else
  const double strength =
    isLuma(channel) ? m_encCfg->getALFStrengthTargetLuma() : m_encCfg->getALFStrengthTargetChroma();
  const double invStrength = strength != 0.0 ? 1.0 / strength : 0.0;
#endif

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  const int* transposePattern;
  int classIdx[ALF_NUM_CLASSIFIER] = {0};
  int transposeIdx[ALF_NUM_CLASSIFIER] = {0};
  int numClassifier = 1;
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  if (isLuma(channel))
  {
    numClassifier = ALF_NUM_CLASSIFIER;
  }
#endif
#endif

  for( int i = 0; i < area.height; i++ )
  {
#if !ALF_IMPROVEMENT
    const int vbDistance = ((areaDst.y + i) % vbCTUHeight) - vbPos;
#endif
    for( int j = 0; j < area.width; j++ )
    {
      std::fill_n(ELocal[0], MAX_NUM_ALF_LUMA_COEFF * MAX_ALF_NUM_CLIP_VALS, 0);
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
      for (int c = 0; c < numClassifier && classifier; c++)
      {
        classIdx[c] = classifier[c][areaDst.y + i][areaDst.x + j] >> 2;
        transposeIdx[c] = classifier[c][areaDst.y + i][areaDst.x + j] & 0x3;
      }
      calcCovariance(ELocal, rec + j, recStride, isLuma(channel) ? beforeDb + j : nullptr, beforeDbStride, bufF0 + j, bufF0Stride, bufF1 + j, bufF1Stride
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
      , bufGauss + j, bufGaussStride
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
      , resi + j, resiStride
#endif
      , shape, 0, channel);
#else
      int transposeIdx = 0;
      int classIdx     = 0;
      if( classifier )
      {
        AlfClassifier& cl = classifier[areaDst.y + i][areaDst.x + j];
        transposeIdx = cl.transposeIdx;
        classIdx = cl.classIdx;
      }

      calcCovariance(ELocal, rec + j, recStride, shape, transposeIdx, channel
#if !ALF_IMPROVEMENT
        , vbDistance
#endif
      );
#endif

      const ComponentID compID  = isLuma(channel) ? COMPONENT_Y : COMPONENT_Cb;
      const Pel        *lumaPtr = orgLuma + (i << ::getComponentScaleY(compID, m_chromaFormat)) * orgLumaStride + (j << ::getComponentScaleX(compID, m_chromaFormat));
#if JVET_AF0177_ALF_COV_FLOAT
      const float weight = m_alfWSSD ? (float)m_lumaLevelToWeightPLUT[*lumaPtr] : 1.0f;
      const float yLocal = (float)(org[j] - rec[j]);
      float e[MAX_ALF_NUM_CLIP_VALS][MAX_NUM_ALF_LUMA_COEFF];
#else
      const double weight = m_alfWSSD ? m_lumaLevelToWeightPLUT[*lumaPtr] : 1.0;
      const double yLocal = org[j] - rec[j];

      double e[MAX_ALF_NUM_CLIP_VALS][MAX_NUM_ALF_LUMA_COEFF];
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
      int c = 0;
      int curClassIdx = classIdx[c];
      int curTransposeIdx = transposeIdx[c];
      int storageIdx = c + fixedFilterSetIdx * numClassifier;
      int numCoeff = shape.numCoeff;
      float we;
      if (curTransposeIdx)
      {
        transposePattern = shape.transposePattern[curTransposeIdx].data();
        for (int k = 0; k < numCoeff; k++)
        {
          int transposeK = c == 0 ? transposePattern[k] : k;
          for (int b = 0; b < numBins; b++)
          {
            e[b][transposeK] = invStrength * ELocal[k][b];
          }
        }
      }
      else
      {
        for (int k = 0; k < numCoeff; k++)
        {
          for (int b = 0; b < numBins; b++)
          {
            e[b][k] = invStrength * ELocal[k][b];
          }
        }
      }
      float* oy = alfCovariance[storageIdx][curClassIdx].data.data();
      float* oe = oy + numBins * numCoeff;
      for (int b0 = 0; b0 < numBins; b0++)
      {
        for (int k = 0; k < numCoeff; k++)
        {
          for (int b1 = 0; b1 <= b0; b1++)
          {
            const int maxl = b0 == b1 ? k + 1 : numCoeff;
            for (int l = 0; l < maxl; l++)
            {
              if (m_alfWSSD)
              {
                we = weight * e[b0][k] * e[b1][l];
              }
              else
              {
                we = e[b0][k] * e[b1][l];
              }
              (*oe) += we;
              oe++;
            }
          }

          if (m_alfWSSD)
          {
            we = weight * e[b0][k] * yLocal;
          }
          else
          {
            we = e[b0][k] * yLocal;
          }
          (*oy) += we;
          oy++;
        }
      }

      if (m_alfWSSD)
      {
        we = weight * yLocal * yLocal;
      }
      else
      {
        we = yLocal * yLocal;
      }
      alfCovariance[storageIdx][curClassIdx].pixAcc += we;
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
      if (isChroma(channel))
      {
        continue;
      }

      if (curTransposeIdx)
      {
        for (int k = 0; k < numCoeff; k++)
        {
          for (int b = 0; b < numBins; b++)
          {
            e[b][k] = ELocal[k][b];
          }
        }
      }

      c = 1;
      curClassIdx = classIdx[c];
      storageIdx = c + fixedFilterSetIdx * numClassifier;
      oy = alfCovariance[storageIdx][curClassIdx].data.data();
      oe = oy + numBins * numCoeff;
#if JVET_X0071_ALF_BAND_CLASSIFIER && JVET_AD0222_ALF_RESI_CLASS
      int c1 = 2;
      int curClassIdx1 = classIdx[c1];
      int storageIdx1 = c1 + fixedFilterSetIdx * numClassifier;
      float *oy1, *oe1;
      if (reuse)
      {
        oy1 = alfCovariance[storageIdx1][curClassIdx1].data.data();
        oe1 = oy1 + numBins * numCoeff;
      }
#endif
      for (int b0 = 0; b0 < numBins; b0++)
      {
        for (int k = 0; k < numCoeff; k++)
        {
          for (int b1 = 0; b1 <= b0; b1++)
          {
            const int maxl = b0 == b1 ? k + 1 : numCoeff;
            for (int l = 0; l < maxl; l++)
            {
              if (m_alfWSSD)
              {
                we = weight * e[b0][k] * e[b1][l];
              }
              else
              {
                we = e[b0][k] * e[b1][l];
              }
              (*oe) += we;
              oe++;
#if JVET_X0071_ALF_BAND_CLASSIFIER && JVET_AD0222_ALF_RESI_CLASS
              if (reuse)
              {
                (*oe1) += we;
                oe1++;
              }
#endif
            }
          }

          if (m_alfWSSD)
          {
            we = weight * e[b0][k] * yLocal;
          }
          else
          {
            we = e[b0][k] * yLocal;
          }
          (*oy) += we;
          oy++;
#if JVET_X0071_ALF_BAND_CLASSIFIER && JVET_AD0222_ALF_RESI_CLASS
          if (reuse)
          {
            (*oy1) += we;
            oy1++;
          }
#endif
        }
      }

      if (m_alfWSSD)
      {
        we = weight * yLocal * yLocal;
      }
      else
      {
        we = yLocal * yLocal;
      }
      alfCovariance[storageIdx][curClassIdx].pixAcc += we;
#if JVET_X0071_ALF_BAND_CLASSIFIER && JVET_AD0222_ALF_RESI_CLASS
      if (reuse)
      {
        alfCovariance[storageIdx1][curClassIdx1].pixAcc += we;
      }
#endif
#endif
#else
      for (int b = 0; b < numBins; b++)
      {
        for (int k = 0; k < shape.numCoeff; k++)
        {
          e[b][k] = invStrength * ELocal[k][b];
        }
      }

      for (int b0 = 0; b0 < numBins; b0++)
      {
        for (int k = 0; k < shape.numCoeff; k++)
        {
#if JVET_AF0177_ALF_COV_FLOAT
          const float we = weight * e[b0][k];
#else
          const double we = weight * e[b0][k];
#endif

          for (int b1 = 0; b1 <= b0; b1++)
          {
            const int maxl = b0 == b1 ? k + 1 : shape.numCoeff;

            for (int l = 0; l < maxl; l++)
            {
              const ptrdiff_t oe = alfCovariance[classIdx].getOffsetEfast(b0, b1, k, l);
              alfCovariance[classIdx].data[oe] += we * e[b1][l];
            }
          }
          alfCovariance[classIdx].y(b0, k) += we * yLocal;
        }
      }
      alfCovariance[classIdx].pixAcc += weight * yLocal * yLocal;
#endif
    }
    org += orgStride;
    rec += recStride;
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
    if(isLuma(channel))
    {
      beforeDb += beforeDbStride;
    }
    bufF0 += bufF0Stride;
    bufF1 += bufF1Stride;
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
    if (isLuma(channel) && shape.filterType == ALF_FILTER_13_FIX_DB)
    {
      resi += resiStride;
    }
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
    if( isLuma(channel))
    {
      bufGauss += bufGaussStride;
    }
#endif
  }
}

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
void EncAdaptiveLoopFilter::calcCovariance(Pel ELocal[MAX_NUM_ALF_LUMA_COEFF][MAX_ALF_NUM_CLIP_VALS], const Pel *rec, const ptrdiff_t stride, const Pel *beforeDb, const ptrdiff_t beforeDbStride, const Pel *bufF0, const ptrdiff_t bufF0Stride, const Pel *bufF1, const ptrdiff_t bufF1Stride
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
  , Pel* bufGauss, const ptrdiff_t bufGaussStride
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
  , const Pel* resi, const ptrdiff_t resiStride
#endif
  , const AlfFilterShape &shape, const int transposeIdx, const ChannelType channel)
#else
void EncAdaptiveLoopFilter::calcCovariance(Pel ELocal[MAX_NUM_ALF_LUMA_COEFF][MAX_ALF_NUM_CLIP_VALS], const Pel *rec, const ptrdiff_t stride, const AlfFilterShape &shape, const int transposeIdx, const ChannelType channel
#if !ALF_IMPROVEMENT
  , int vbDistance
#endif
)
#endif
{
#if !ALF_IMPROVEMENT
  int clipTopRow = -4;
  int clipBotRow = 4;
  if (vbDistance >= -3 && vbDistance < 0)
  {
    clipBotRow = -vbDistance - 1;
    clipTopRow = -clipBotRow; // symmetric
  }
  else if (vbDistance >= 0 && vbDistance < 3)
  {
    clipTopRow = -vbDistance;
    clipBotRow = -clipTopRow; // symmetric
  }
#endif
  const int *filterPattern = shape.pattern.data();
  const int halfFilterLength = shape.filterLength >> 1;
  const Pel *clip             = m_alfClippingValues[channel].data();

  const int numBins = ALF_NUM_CLIP_VALS[channel];

  int k = 0;

  const Pel curr = rec[0];

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  if( shape.filterType == ALF_FILTER_13_FIX_DB )
  {
    const Pel *pImg0 = rec;
    const Pel *pImg1 = pImg0 + stride;
    const Pel *pImg2 = pImg0 - stride;
    const Pel *pImg3 = pImg1 + stride;
    const Pel *pImg4 = pImg2 - stride;
    const Pel *pImg5 = pImg3 + stride;
    const Pel *pImg6 = pImg4 - stride;
    const Pel *pImg7 = pImg5 + stride;
    const Pel *pImg8 = pImg6 - stride;

    clipALFEnc(ELocal[0], clip, numBins, curr, pImg7[+0], pImg8[-0]);
    clipALFEnc(ELocal[1], clip, numBins, curr, pImg5[+0], pImg6[-0]);
    clipALFEnc(ELocal[2], clip, numBins, curr, pImg3[+0], pImg4[-0]);
    clipALFEnc(ELocal[3], clip, numBins, curr, pImg1[+1], pImg2[-1]);
    clipALFEnc(ELocal[4], clip, numBins, curr, pImg1[+0], pImg2[-0]);
    clipALFEnc(ELocal[5], clip, numBins, curr, pImg1[-1], pImg2[+1]);
    clipALFEnc(ELocal[6], clip, numBins, curr, pImg0[+4], pImg0[-4]);
    clipALFEnc(ELocal[7], clip, numBins, curr, pImg0[+3], pImg0[-3]);
    clipALFEnc(ELocal[8], clip, numBins, curr, pImg0[+2], pImg0[-2]);
    clipALFEnc(ELocal[9], clip, numBins, curr, pImg0[+1], pImg0[-1]);
   
    const Pel *pImg0Fixed  = bufF1;
    const Pel *pImg1Fixed  = pImg0Fixed + bufF1Stride;
    const Pel *pImg2Fixed  = pImg0Fixed - bufF1Stride;
    const Pel *pImg3Fixed  = pImg1Fixed + bufF1Stride;
    const Pel *pImg4Fixed  = pImg2Fixed - bufF1Stride;
    const Pel *pImg5Fixed  = pImg3Fixed + bufF1Stride;
    const Pel *pImg6Fixed  = pImg4Fixed - bufF1Stride;
    const Pel *pImg7Fixed  = pImg5Fixed + bufF1Stride; 
    const Pel *pImg8Fixed  = pImg6Fixed - bufF1Stride;
    const Pel *pImg9Fixed  = pImg7Fixed + bufF1Stride;
    const Pel *pImg10Fixed = pImg8Fixed - bufF1Stride;
    const Pel *pImg11Fixed = pImg9Fixed + bufF1Stride;
    const Pel *pImg12Fixed = pImg10Fixed - bufF1Stride;
    const Pel *pImg0Fixed1 = bufF0;

    const Pel* pRecDbTmp0 = beforeDb;
    const Pel* pRecDbTmp1 = beforeDb + beforeDbStride;
    const Pel* pRecDbTmp2 = beforeDb - beforeDbStride;

#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
    const Pel* pRecGaussTmp0 = bufGauss;
    const Pel* pRecGaussTmp1 = pRecGaussTmp0 + bufGaussStride;
    const Pel* pRecGaussTmp2 = pRecGaussTmp0 - bufGaussStride;
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
    const Pel* pResiTmp0 = resi;
#endif

    clipALFEnc(ELocal[10], clip, numBins, curr, pImg12Fixed[+0], pImg11Fixed[-0]);
    clipALFEnc(ELocal[11], clip, numBins, curr, pImg10Fixed[+0], pImg9Fixed[-0]);
    clipALFEnc(ELocal[12], clip, numBins, curr, pImg8Fixed[+0], pImg7Fixed[-0]);
    clipALFEnc(ELocal[13], clip, numBins, curr, pImg6Fixed[+0], pImg5Fixed[-0]);
    clipALFEnc(ELocal[14], clip, numBins, curr, pImg4Fixed[-1], pImg3Fixed[+1]);
    clipALFEnc(ELocal[15], clip, numBins, curr, pImg4Fixed[-0], pImg3Fixed[+0]);
    clipALFEnc(ELocal[16], clip, numBins, curr, pImg4Fixed[+1], pImg3Fixed[-1]);
    clipALFEnc(ELocal[17], clip, numBins, curr, pImg2Fixed[-2], pImg1Fixed[+2]);
    clipALFEnc(ELocal[18], clip, numBins, curr, pImg2Fixed[-1], pImg1Fixed[+1]);
    clipALFEnc(ELocal[19], clip, numBins, curr, pImg2Fixed[-0], pImg1Fixed[+0]);
    clipALFEnc(ELocal[20], clip, numBins, curr, pImg2Fixed[+1], pImg1Fixed[-1]);
    clipALFEnc(ELocal[21], clip, numBins, curr, pImg2Fixed[+2], pImg1Fixed[-2]);
    clipALFEnc(ELocal[22], clip, numBins, curr, pImg0Fixed[+6], pImg0Fixed[-6]);
    clipALFEnc(ELocal[23], clip, numBins, curr, pImg0Fixed[+5], pImg0Fixed[-5]);
    clipALFEnc(ELocal[24], clip, numBins, curr, pImg0Fixed[+4], pImg0Fixed[-4]);
    clipALFEnc(ELocal[25], clip, numBins, curr, pImg0Fixed[+3], pImg0Fixed[-3]);
    clipALFEnc(ELocal[26], clip, numBins, curr, pImg0Fixed[+2], pImg0Fixed[-2]);
    clipALFEnc(ELocal[27], clip, numBins, curr, pImg0Fixed[+1], pImg0Fixed[-1]);

    clipALFEnc(ELocal[28], clip, numBins, curr, pRecDbTmp2[+0], pRecDbTmp1[+0]);
    clipALFEnc(ELocal[29], clip, numBins, curr, pRecDbTmp0[-1], pRecDbTmp0[+1]);

#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
    clipALFEnc(ELocal[30], clip, numBins, curr, pRecGaussTmp2[+0], pRecGaussTmp1[+0]);
    clipALFEnc(ELocal[31], clip, numBins, curr, pRecGaussTmp0[-1], pRecGaussTmp0[+1]);

    clipALFEnc(ELocal[32], clip, numBins, curr, pRecGaussTmp0[+0]);

    clipALFEnc(ELocal[33], clip, numBins, curr, pRecDbTmp0[+0]);
    clipALFEnc(ELocal[34], clip, numBins, curr, pImg0Fixed[+0]);
    clipALFEnc(ELocal[35], clip, numBins, curr, pImg0Fixed1[+0]);
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
    clipALFEnc(ELocal[36], clip, numBins, 0, pResiTmp0[+0]);
#endif
#else
    clipALFEnc(ELocal[30], clip, numBins, curr, pRecDbTmp0[+0]);
    clipALFEnc(ELocal[31], clip, numBins, curr, pImg0Fixed[+0]);
    clipALFEnc(ELocal[32], clip, numBins, curr, pImg0Fixed1[+0]);
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
    clipALFEnc(ELocal[33], clip, numBins, 0, pResiTmp0[+0]);
#endif
#endif
    for (int b = 0; b < numBins; b++)
    {
      ELocal[shape.numCoeff - 1][b] += curr;
    }
  }
  else if( shape.filterType == ALF_FILTER_9_FIX )
  {
    const Pel *pImg0 = rec;
    const Pel *pImg1 = pImg0 + stride;
    const Pel *pImg2 = pImg0 - stride;
    const Pel *pImg3 = pImg1 + stride;
    const Pel *pImg4 = pImg2 - stride;
    const Pel *pImg5 = pImg3 + stride;
    const Pel *pImg6 = pImg4 - stride;
    const Pel *pImg7 = pImg5 + stride;
    const Pel *pImg8 = pImg6 - stride;

    const Pel *pImg0Fixed  = bufF0;
    const Pel *pImg1Fixed  = pImg0Fixed + bufF0Stride;
    const Pel *pImg2Fixed  = pImg0Fixed - bufF0Stride;
    const Pel *pImg3Fixed  = pImg1Fixed + bufF0Stride;
    const Pel *pImg4Fixed  = pImg2Fixed - bufF0Stride;

    clipALFEnc(ELocal[0], clip, numBins, curr, pImg7[+0], pImg8[-0]);
    clipALFEnc(ELocal[1], clip, numBins, curr, pImg5[+1], pImg6[-1]);
    clipALFEnc(ELocal[2], clip, numBins, curr, pImg5[+0], pImg6[-0]);
    clipALFEnc(ELocal[3], clip, numBins, curr, pImg5[-1], pImg6[+1]);
    clipALFEnc(ELocal[4], clip, numBins, curr, pImg3[+2], pImg4[-2]);
    clipALFEnc(ELocal[5], clip, numBins, curr, pImg3[+1], pImg4[-1]);
    clipALFEnc(ELocal[6], clip, numBins, curr, pImg3[+0], pImg4[-0]);
    clipALFEnc(ELocal[7], clip, numBins, curr, pImg3[-1], pImg4[+1]);
    clipALFEnc(ELocal[8], clip, numBins, curr, pImg3[-2], pImg4[+2]);
    clipALFEnc(ELocal[9], clip, numBins, curr, pImg1[+3], pImg2[-3]);
    clipALFEnc(ELocal[10], clip, numBins, curr, pImg1[+2], pImg2[-2]);
    clipALFEnc(ELocal[11], clip, numBins, curr, pImg1[+1], pImg2[-1]);
    clipALFEnc(ELocal[12], clip, numBins, curr, pImg1[+0], pImg2[-0]);
    clipALFEnc(ELocal[13], clip, numBins, curr, pImg1[-1], pImg2[+1]);
    clipALFEnc(ELocal[14], clip, numBins, curr, pImg1[-2], pImg2[+2]);
    clipALFEnc(ELocal[15], clip, numBins, curr, pImg1[-3], pImg2[+3]);
    clipALFEnc(ELocal[16], clip, numBins, curr, pImg0[+4], pImg0[-4]);
    clipALFEnc(ELocal[17], clip, numBins, curr, pImg0[+3], pImg0[-3]);
    clipALFEnc(ELocal[18], clip, numBins, curr, pImg0[+2], pImg0[-2]);
    clipALFEnc(ELocal[19], clip, numBins, curr, pImg0[+1], pImg0[-1]);

    clipALFEnc(ELocal[20], clip, numBins, curr, pImg3Fixed[0], pImg4Fixed[0]);
    clipALFEnc(ELocal[21], clip, numBins, curr, pImg1Fixed[0], pImg2Fixed[0]);
    clipALFEnc(ELocal[22], clip, numBins, curr, pImg0Fixed[-2], pImg0Fixed[2]);
    clipALFEnc(ELocal[23], clip, numBins, curr, pImg0Fixed[-1], pImg0Fixed[1]);
    clipALFEnc(ELocal[24], clip, numBins, curr, pImg0Fixed[+0]);

    for (int b = 0; b < numBins; b++)
    {
      ELocal[shape.numCoeff - 1][b] += curr;
    }
  }
  else
  {
#endif
  if( transposeIdx == 0 )
  {
    for( int i = -halfFilterLength; i < 0; i++ )
    {
#if ALF_IMPROVEMENT
      const Pel* rec0 = rec + i * stride;
      const Pel* rec1 = rec - i * stride;
#else
      const Pel* rec0 = rec + std::max(i, clipTopRow) * stride;
      const Pel* rec1 = rec - std::max(i, -clipBotRow) * stride;
#endif
      for( int j = -halfFilterLength - i; j <= halfFilterLength + i; j++, k++ )
      {
        clipALFEnc(ELocal[filterPattern[k]], clip, numBins, curr, rec0[j], rec1[-j]);
      }
    }
    for( int j = -halfFilterLength; j < 0; j++, k++ )
    {
      clipALFEnc(ELocal[filterPattern[k]], clip, numBins, curr, rec[j], rec[-j]);
    }
  }
  else if( transposeIdx == 1 )
  {
    for( int j = -halfFilterLength; j < 0; j++ )
    {
      const Pel* rec0 = rec + j;
      const Pel* rec1 = rec - j;
      for (int i = -halfFilterLength - j; i <= halfFilterLength + j; i++, k++)
      {
#if ALF_IMPROVEMENT
        clipALFEnc(ELocal[filterPattern[k]], clip, numBins, curr, rec0[i * stride], rec1[-i * stride]);
#else
        clipALFEnc(ELocal[filterPattern[k]], clip, numBins, curr, rec0[std::max(i, clipTopRow) * stride], rec1[-std::max(i, -clipBotRow) * stride]);
#endif
      }
    }
    for (int i = -halfFilterLength; i < 0; i++, k++)
    {
#if ALF_IMPROVEMENT
      clipALFEnc(ELocal[filterPattern[k]], clip, numBins, curr, rec[i * stride], rec[-i * stride]);
#else
      clipALFEnc(ELocal[filterPattern[k]], clip, numBins, curr, rec[std::max(i, clipTopRow) * stride], rec[-std::max(i, -clipBotRow) * stride]);
#endif
    }
  }
  else if( transposeIdx == 2 )
  {
    for( int i = -halfFilterLength; i < 0; i++ )
    {
#if ALF_IMPROVEMENT
      const Pel* rec0 = rec + i * stride;
      const Pel* rec1 = rec - i * stride;
#else
      const Pel* rec0 = rec + std::max(i, clipTopRow) * stride;
      const Pel* rec1 = rec - std::max(i, -clipBotRow) * stride;
#endif

      for( int j = halfFilterLength + i; j >= -halfFilterLength - i; j--, k++ )
      {
        clipALFEnc(ELocal[filterPattern[k]], clip, numBins, curr, rec0[j], rec1[-j]);
      }
    }
    for( int j = -halfFilterLength; j < 0; j++, k++ )
    {
      clipALFEnc(ELocal[filterPattern[k]], clip, numBins, curr, rec[j], rec[-j]);
    }
  }
  else
  {
    for( int j = -halfFilterLength; j < 0; j++ )
    {
      const Pel* rec0 = rec + j;
      const Pel* rec1 = rec - j;
      for (int i = halfFilterLength + j; i >= -halfFilterLength - j; i--, k++)
      {
#if ALF_IMPROVEMENT
        clipALFEnc(ELocal[filterPattern[k]], clip, numBins, curr, rec0[i * stride], rec1[-i * stride]);
#else
        clipALFEnc(ELocal[filterPattern[k]], clip, numBins, curr, rec0[std::max(i, clipTopRow) * stride], rec1[-std::max(i, -clipBotRow) * stride]);
#endif
      }
    }
    for (int i = -halfFilterLength; i < 0; i++, k++)
    {
#if ALF_IMPROVEMENT
      clipALFEnc(ELocal[filterPattern[k]], clip, numBins, curr, rec[i * stride], rec[-i * stride]);
#else
      clipALFEnc(ELocal[filterPattern[k]], clip, numBins, curr, rec[std::max(i, clipTopRow) * stride], rec[-std::max(i, -clipBotRow) * stride]);
#endif
    }

  }
  for( int b = 0; b < numBins; b++ )
  {
    ELocal[filterPattern[k]][b] += curr;
  }
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  }
#endif
}

void EncAdaptiveLoopFilter::setSliceEnabledFlag(AlfParam &alfSlicePara, ChannelType channel, bool val)
{
  if (isLuma(channel))
  {
    alfSlicePara.enabledFlag[COMPONENT_Y] = val;
  }
  else
  {
    alfSlicePara.enabledFlag[COMPONENT_Cb] = val;
    alfSlicePara.enabledFlag[COMPONENT_Cr] = val;
  }
}

void EncAdaptiveLoopFilter::setSliceEnabledFlag(AlfParam &alfSlicePara, ChannelType channel,
                                                AlfMode *ctuFlags[MAX_NUM_COMPONENT])
{
  const ComponentID compIDFirst = isLuma( channel ) ? COMPONENT_Y : COMPONENT_Cb;
  const ComponentID compIDLast = isLuma( channel ) ? COMPONENT_Y : COMPONENT_Cr;
  for( int compId = compIDFirst; compId <= compIDLast; compId++ )
  {
    alfSlicePara.enabledFlag[compId] =
      std::any_of(ctuFlags[compId], ctuFlags[compId] + m_numCTUsInPic, [](AlfMode x) { return x != AlfMode::OFF; });
  }
}

void EncAdaptiveLoopFilter::copyIndices(AlfMode *ctuFlagsDst[MAX_NUM_COMPONENT], AlfMode *ctuFlagsSrc[MAX_NUM_COMPONENT], ChannelType channel)
{
  if( isLuma( channel ) )
  {
    std::copy_n(ctuFlagsSrc[COMPONENT_Y], m_numCTUsInPic, ctuFlagsDst[COMPONENT_Y]);
  }
  else
  {
    std::copy_n(ctuFlagsSrc[COMPONENT_Cb], m_numCTUsInPic, ctuFlagsDst[COMPONENT_Cb]);
    std::copy_n(ctuFlagsSrc[COMPONENT_Cr], m_numCTUsInPic, ctuFlagsDst[COMPONENT_Cr]);
  }
}

void EncAdaptiveLoopFilter::setCtuEnableFlag(AlfMode *ctuFlags[MAX_NUM_COMPONENT], ChannelType channel, AlfMode val)
{
  if( isLuma( channel ) )
  {
    std::fill_n(ctuFlags[COMPONENT_Y], m_numCTUsInPic, val);
  }
  else
  {
    std::fill_n(ctuFlags[COMPONENT_Cb], m_numCTUsInPic, val);
    std::fill_n(ctuFlags[COMPONENT_Cr], m_numCTUsInPic, val);
  }
}

int EncAdaptiveLoopFilter::getAvailableApsIdsLuma(CodingStructure &cs)
{
  APS** apss = cs.slice->getAlfAPSs();
  const int firstApsId = m_encCfg->getALFAPSIDShift();
  const int lastApsId  = firstApsId + m_encCfg->getMaxNumALFAPS();

  for (int i = firstApsId; i < lastApsId; i++)
  {
    apss[i] = m_apsMap->getPS(i);
  }

  AlfApsList result;

  int curApsId = m_apsIdStart;

  if (curApsId < lastApsId && !cs.slice->isIRAP() && !cs.slice->getPendingRasInit())
  {
    for (int i = 0; i < m_encCfg->getMaxNumALFAPS(); i++)
    {
      APS* curAPS = apss[curApsId];

      if (curAPS != nullptr && curAPS->getLayerId() == cs.slice->getPic()->layerId
          && curAPS->getTemporalId() <= cs.slice->getTLayer()
          && curAPS->getAlfAPSParam().newFilterFlag[ChannelType::LUMA])
      {
        result.push_back(curApsId);
      }
      if (++curApsId >= lastApsId)
      {
        curApsId = firstApsId;
      }
    }
  }

  cs.slice->setNumAlfApsIdsLuma((int)result.size());
  cs.slice->setAlfApsIdsLuma(result);

  int newApsId = m_apsIdStart - 1;
  if (newApsId < firstApsId)
  {
    newApsId = lastApsId - 1;
  }
  CHECK(newApsId >= lastApsId, "Wrong APS index assignment");

  return newApsId;
}

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
int EncAdaptiveLoopFilter::getCoeffBits(AlfCoeff** coeff, AlfFilterShape filterShape, int orderIdx, int numFilter, char bitIdx, bool* codedVarBins, bool returnBits)
#else
int EncAdaptiveLoopFilter::getCoeffBits(AlfCoeff** coeff, AlfFilterShape filterShape, int orderIdx, int numFilter, bool* codedVarBins, bool returnBits)
#endif
{
  int bestK = 0;
  int minBits = MAX_INT;
  int startIdx = orderIdx == 0 ? 0 : filterShape.indexSecOrder;
  int endIdx = orderIdx == 0 ? filterShape.indexSecOrder : filterShape.numCoeff - 1;
  int orderOffset = orderIdx == 0 ? filterShape.offset0 : ALF_ORDER;
  for (int k = 0; k < 4; k++)
  {
    int curBits = 0;
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    for (int filtIdx = 0 + bitIdx * MAX_NUM_ALF_CLASSES, ind = 0; filtIdx < numFilter + bitIdx * MAX_NUM_ALF_CLASSES; filtIdx++, ind++)
    {
      if (codedVarBins && codedVarBins[ind] == false)
#else
    for (int filtIdx = 0; filtIdx < numFilter; filtIdx++)
    {
      if (codedVarBins && codedVarBins[filtIdx] == false)
#endif
      {
        curBits += lengthGolomb(0, k + orderOffset) * (endIdx - startIdx + 1);
      }
      else
      {
        for (int coeffIdx = startIdx; coeffIdx < endIdx; coeffIdx++)
        {
          curBits += lengthGolomb(coeff[filtIdx][coeffIdx], k + orderOffset);
        }
      }     
    }
    if (curBits < minBits)
    {
      bestK = k;
      minBits = curBits;
    }
  }
  if(returnBits)
  {
    return minBits + 2;
  }
  else
  {
    return bestK;
  }
}

int EncAdaptiveLoopFilter::getBestOrder(AlfCoeff* coeff, AlfFilterShape filterShape, int orderIdx, int numFilter, bool returnBits)
{
  int bestK = 0;
  int minBits = MAX_INT;
  int startIdx = orderIdx == 0 ? 0 : filterShape.indexSecOrder;
  int endIdx = orderIdx == 0 ? filterShape.indexSecOrder : filterShape.numCoeff - 1;
  int orderOffset = orderIdx == 0 ? filterShape.offset0 : ALF_ORDER;
  for (int k = 0; k < 4; k++)
  {
    int curBits = 0;
    for (int filtIdx = 0; filtIdx < numFilter; filtIdx++)
    {
      for (int coeffIdx = startIdx; coeffIdx < endIdx; coeffIdx++)
      {
        curBits += lengthGolomb(coeff[filtIdx * MAX_NUM_ALF_LUMA_COEFF + coeffIdx], k + orderOffset);
      }
    }
    if (curBits < minBits)
    {
      bestK = k;
      minBits = curBits;
    }
  }

  if (returnBits)
  {
    return minBits + 2;
  }
  else
  {
    return bestK +  ( orderIdx == 0 ? filterShape.offset0 : ALF_ORDER );
  }
}

template<bool alfWSSD>
void  EncAdaptiveLoopFilter::initDistortion( CodingStructure& cs )
{
  for (int comp = 0; comp < MAX_NUM_COMPONENT; comp++)
  {
    m_unFiltDistCompnent[comp] = 0.0;
    ComponentID compID = (ComponentID)comp;
    ChannelType chan = toChannelType(compID);
    for (int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++)
    {
      for (int shapeIdx = 0; shapeIdx < m_filterShapes[chan].size(); shapeIdx++)
      {
        if (m_filterTypeTest[chan][m_filterShapes[chan][shapeIdx].filterType])
        {
          m_ctbDistortionUnfilter[comp][ctbIdx] = getUnfilteredDistortion(m_alfCovariance[comp][shapeIdx][ctbIdx][0], comp == 0 ? MAX_NUM_ALF_CLASSES : 1);
          m_unFiltDistCompnent[comp] += m_ctbDistortionUnfilter[comp][ctbIdx];
          break;
        }
      }
    }
  }

  if( m_encCfg->getALFAllowPredefinedFilters() )
  {
    PelUnitBuf orgYuv = m_encCfg->getAlfTrueOrg() ? cs.getTrueOrgBuf() : cs.getOrgBuf();
    const ptrdiff_t orgStride = orgYuv.get(COMPONENT_Y).stride;
    int ctbIdx = 0;
    int numCand = numFixedFilters(m_encCfg);
    for (int yPos = 0; yPos < m_picHeight; yPos += m_maxCUHeight)
    {
      for (int xPos = 0; xPos < m_picWidth; xPos += m_maxCUWidth)
      {
        const int width = (xPos + m_maxCUWidth > m_picWidth) ? (m_picWidth - xPos) : m_maxCUWidth;
        const int height = (yPos + m_maxCUHeight > m_picHeight) ? (m_picHeight - yPos) : m_maxCUHeight;
        const Area blk(xPos, yPos, width, height);
        for (int classifierIdx = 0; classifierIdx < NUM_FIX_CLASSIFIER; classifierIdx++)
        {
          for (int filterSetIdx = 0; filterSetIdx < numCand; filterSetIdx++)
          {
            m_ctbDistortionFixedFilter[classifierIdx][filterSetIdx][ctbIdx] = 0;
            const Pel *org = orgYuv.get(COMPONENT_Y).bufAt(blk);
            int fixedFilter = classifierIdx * NUM_FIX_CANDIDATES + (m_encCfg->getALFAllowPredefinedFiltersFast() ? m_bestFixedFilterIdx[COMPONENT_Y] : filterSetIdx);
            const Pel *fix = m_fixedFilterPel[fixedFilter].get(COMPONENT_Y).bufAt(blk);
            const ptrdiff_t fixStride = m_fixedFilterPel[fixedFilter].get(COMPONENT_Y).stride;
            for (int y = 0; y < height; y++)
            {
              for (int x = 0; x < width; x++)
              {
                if (alfWSSD)
                {
                  double weight = m_lumaLevelToWeightPLUT[org[x]];
                  m_ctbDistortionFixedFilter[classifierIdx][filterSetIdx][ctbIdx] += weight * (org[x] - fix[x]) * (org[x] - fix[x]);
                }
                else
                {
                  m_ctbDistortionFixedFilter[classifierIdx][filterSetIdx][ctbIdx] += (org[x] - fix[x]) * (org[x] - fix[x]);
                }
              }
              org += orgStride;
              fix += fixStride;
            }
          }
        }
        ctbIdx++;
      }
    }
  }
}
#else
void  EncAdaptiveLoopFilter::initDistortion()
{
  for (int comp = 0; comp < MAX_NUM_COMPONENT; comp++)
  {
#if ALF_IMPROVEMENT
    m_unFiltDistCompnent[comp] = 0.0;
#endif
    for (int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++)
    {
      m_ctbDistortionUnfilter[comp][ctbIdx] = getUnfilteredDistortion(m_alfCovariance[comp][0][ctbIdx], comp == 0 ? MAX_NUM_ALF_CLASSES : 1);
#if ALF_IMPROVEMENT
      m_unFiltDistCompnent[comp] += m_ctbDistortionUnfilter[comp][ctbIdx];
#endif
    }
  }

#if ALF_IMPROVEMENT
  for (int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++)
  {
    for(int fixedFilterSetIdx = 0; fixedFilterSetIdx < ALF_NUM_FIXED_FILTER_SETS; fixedFilterSetIdx++)
    {
      m_ctbDistortionFixedFilter[fixedFilterSetIdx][ctbIdx] = m_ctbDistortionUnfilter[COMPONENT_Y][ctbIdx];
      for (int classIdx = 0; classIdx < MAX_NUM_ALF_CLASSES; classIdx++)
      {
        int filterIdx = m_classToFilterMapping[fixedFilterSetIdx][classIdx];
        m_ctbDistortionFixedFilter[fixedFilterSetIdx][ctbIdx] += m_alfCovariance[COMPONENT_Y][0][ctbIdx][classIdx].calcErrorForCoeffs(m_clipDefaultEnc, m_fixedFilterSetCoeff[filterIdx], MAX_NUM_ALF_LUMA_COEFF, COEFF_SCALE_BITS);
      }
    }
  }
#endif
}
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_AK0065_TALF
int EncAdaptiveLoopFilter::lengthGolomb(int coeffVal, int k, bool signed_coeff)
{
  int numBins = 0;
  unsigned int symbol = abs(coeffVal);
  while (symbol >= (unsigned int)(1 << k))
  {
    numBins++;
    symbol -= 1 << k;
    k++;
  }
  numBins += (k + 1);
  if (signed_coeff && coeffVal != 0)
  {
    numBins++;
  }
  return numBins;
}
#endif
void  EncAdaptiveLoopFilter::initDistortionCcalf()
{
  for (int comp = 1; comp < MAX_NUM_COMPONENT; comp++)
  {
    for (int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++)
    {
      m_ctbDistortionUnfilter[comp][ctbIdx] = m_alfCovarianceCcAlf[comp - 1][0][ctbIdx].pixAcc;
    }
  }
}
#if ALF_IMPROVEMENT
void  EncAdaptiveLoopFilter::getDistNewFilter(AlfParam& alfParam)
{
  reconstructCoeff( alfParam, ChannelType::LUMA, true, true );
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  int numClassifier = 1, numFixedFilterSet = 1;
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  AlfFilterType filterTypeCtb = alfParam.filterType[ChannelType::LUMA];
  numFixedFilterSet = numFixedFilters(m_encCfg, filterTypeCtb);
  int shapeStoreIdx = m_filterTypeToStatIndex[ChannelType::LUMA][filterTypeCtb];
  int numCoeff = m_filterShapes[ChannelType::LUMA][shapeStoreIdx].numCoeff;
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  numClassifier = ALF_NUM_CLASSIFIER;
#endif
  for( int altIdx = 0; altIdx < alfParam.numAlternativesLuma; altIdx++ )
  {
#if JVET_X0071_ALF_BAND_CLASSIFIER
    int classifierIdx = m_classifierFinal[altIdx];
#else 
    int classifierIdx = 0;
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    char coeffBits = m_coeffBitsFinal[altIdx];
#endif
    for( int classIdx = 0; classIdx < MAX_NUM_ALF_CLASSES; classIdx++ )
    {
      for( int coeff = 0; coeff < MAX_NUM_ALF_LUMA_COEFF; coeff++ )
      {
        m_filterTmp[coeff] = m_coeffFinal[altIdx][classIdx * MAX_NUM_ALF_LUMA_COEFF + coeff];
        m_clipTmp[coeff]   = m_clippFinal[altIdx][classIdx * MAX_NUM_ALF_LUMA_COEFF + coeff];
      }
      for( int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++ )
      {
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
        for( int fixedFilterSetIdx = 0; fixedFilterSetIdx < numFixedFilterSet; fixedFilterSetIdx++ )
        {
          int storeIdx = fixedFilterSetIdx * numClassifier + classifierIdx;
          if (classIdx == 0)
          {
            m_distCtbLumaNewFilt[altIdx][fixedFilterSetIdx][ctbIdx] = m_ctbDistortionUnfilter[COMPONENT_Y][ctbIdx];
          }
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
          m_distCtbLumaNewFilt[altIdx][fixedFilterSetIdx][ctbIdx] += m_alfCovariance[COMPONENT_Y][shapeStoreIdx][ctbIdx][storeIdx][classIdx].calcErrorForCoeffs(m_clippFinal[altIdx] + classIdx * MAX_NUM_ALF_LUMA_COEFF, m_coeffFinal[altIdx] + classIdx * MAX_NUM_ALF_LUMA_COEFF, numCoeff, coeffBits);
#else
          m_distCtbLumaNewFilt[altIdx][fixedFilterSetIdx][ctbIdx] += m_alfCovariance[COMPONENT_Y][shapeStoreIdx][ctbIdx][storeIdx][classIdx].calcErrorForCoeffs(m_clippFinal[altIdx] + classIdx * MAX_NUM_ALF_LUMA_COEFF, m_coeffFinal[altIdx] + classIdx * MAX_NUM_ALF_LUMA_COEFF, numCoeff, COEFF_SCALE_BITS);
#endif
        }
#else
        if (classIdx == 0)
        {
          m_distCtbLumaNewFilt[altIdx][ctbIdx] = m_ctbDistortionUnfilter[COMPONENT_Y][ctbIdx];
        }
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
        m_distCtbLumaNewFilt[altIdx][ctbIdx] += m_alfCovariance[COMPONENT_Y][0][ctbIdx][classIdx].calcErrorForCoeffs(m_clipTmp, m_filterTmp, MAX_NUM_ALF_LUMA_COEFF, coeffBits);
#else
        m_distCtbLumaNewFilt[altIdx][ctbIdx] += m_alfCovariance[COMPONENT_Y][0][ctbIdx][classIdx].calcErrorForCoeffs(m_clipTmp, m_filterTmp, MAX_NUM_ALF_LUMA_COEFF, COEFF_SCALE_BITS);
#endif
#endif
      }
    }
  }
}

void  EncAdaptiveLoopFilter::getDistApsFilter( CodingStructure& cs, const AlfApsList& apsIds )
{
  APS** aps = cs.slice->getAlfAPSs();
  AlfParam alfParamTmp;
  APS* curAPS;

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  int numClassifier = 1, numFixedFilterSet = 1;
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  numClassifier = ALF_NUM_CLASSIFIER;
#endif

  for( int apsIdx = 0; apsIdx < apsIds.size(); apsIdx++ )
  {
    int apsId = apsIds[apsIdx];
    curAPS = aps[apsId];
    alfParamTmp = curAPS->getAlfAPSParam();
    reconstructCoeff( alfParamTmp, ChannelType::LUMA, true, true );
#if ALF_APS_ALL_COMBINATION
    m_numLumaAltAps[apsId] = alfParamTmp.numAlternativesLuma;
#else
    m_numLumaAltAps[apsIdx] = alfParamTmp.numAlternativesLuma;
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
    AlfFilterType filterTypeCtb = alfParamTmp.filterType[ChannelType::LUMA];
    numFixedFilterSet = numFixedFilters(m_encCfg, filterTypeCtb);
    int shapeStoreIdx = m_filterTypeToStatIndex[ChannelType::LUMA][filterTypeCtb];
    int numCoeff = m_filterShapes[ChannelType::LUMA][shapeStoreIdx].numCoeff;
#if ALF_APS_ALL_COMBINATION
    m_filterTypeApsLuma[apsId] = filterTypeCtb;
#else
    m_filterTypeApsLuma[apsIdx] = filterTypeCtb;
#endif
#endif
    for( int altIdx = 0; altIdx < alfParamTmp.numAlternativesLuma; altIdx++ )
    {
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
      int classifierIdx = m_classifierFinal[altIdx];
#if ALF_APS_ALL_COMBINATION
      m_classifierIdxApsLuma[apsId][altIdx] = classifierIdx;
#else
      m_classifierIdxApsLuma[apsIdx][altIdx] = classifierIdx;
#endif
#else
      int classifierIdx = 0;
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
      char coeffBits = m_coeffBitsFinal[altIdx];
#else
      char coeffBits = COEFF_SCALE_BITS;
#endif
      for( int classIdx = 0; classIdx < MAX_NUM_ALF_CLASSES; classIdx++ )
      {
        for ( int coeff = 0; coeff < MAX_NUM_ALF_LUMA_COEFF; coeff++ )
        {
          m_filterTmp[coeff] = m_coeffFinal[altIdx][classIdx * MAX_NUM_ALF_LUMA_COEFF + coeff];
          m_clipTmp[coeff]   = m_clippFinal[altIdx][classIdx * MAX_NUM_ALF_LUMA_COEFF + coeff];
        }
        for( int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++ )
        {
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
          for( int fixedFilterSetIdx = 0; fixedFilterSetIdx < numFixedFilterSet; fixedFilterSetIdx++ )
          {
            int storeIdx = fixedFilterSetIdx * numClassifier + classifierIdx;
            if( classIdx == 0 )
            {
#if ALF_APS_ALL_COMBINATION
              m_distCtbApsLuma[apsId][altIdx][fixedFilterSetIdx][ctbIdx] = m_ctbDistortionUnfilter[COMPONENT_Y][ctbIdx];
#else
              m_distCtbApsLuma[apsIdx][altIdx][fixedFilterSetIdx][ctbIdx] = m_ctbDistortionUnfilter[COMPONENT_Y][ctbIdx];
#endif
            }
#if ALF_APS_ALL_COMBINATION
            m_distCtbApsLuma[apsId][altIdx][fixedFilterSetIdx][ctbIdx] += m_alfCovariance[COMPONENT_Y][shapeStoreIdx][ctbIdx][storeIdx][classIdx].calcErrorForCoeffs(m_clippFinal[altIdx] + classIdx * MAX_NUM_ALF_LUMA_COEFF, m_coeffFinal[altIdx] + classIdx * MAX_NUM_ALF_LUMA_COEFF, numCoeff, coeffBits);
#else
            m_distCtbApsLuma[apsIdx][altIdx][fixedFilterSetIdx][ctbIdx] += m_alfCovariance[COMPONENT_Y][shapeStoreIdx][ctbIdx][storeIdx][classIdx].calcErrorForCoeffs(m_clippFinal[altIdx]+ classIdx * MAX_NUM_ALF_LUMA_COEFF, m_coeffFinal[altIdx]+ classIdx * MAX_NUM_ALF_LUMA_COEFF, numCoeff, coeffBits);
#endif
          }
#else
            if( classIdx == 0 )
            {
              m_distCtbApsLuma[apsIdx][altIdx][ctbIdx] = m_ctbDistortionUnfilter[COMPONENT_Y][ctbIdx];
            }
            m_distCtbApsLuma[apsIdx][altIdx][ctbIdx] += m_alfCovariance[COMPONENT_Y][0][ctbIdx][classIdx].calcErrorForCoeffs(m_clipTmp, m_filterTmp, MAX_NUM_ALF_LUMA_COEFF, coeffBits);
#endif
        }
      }
    }
  }
}
#endif

#if JVET_AK0065_TALF
std::vector<AlfApsList> getCombMap(int k, AlfApsList& apsIds)
{
  int n = (int)apsIds.size();
  std::string bitmask(k, 1);
  bitmask.resize(n, 0);
  std::vector<AlfApsList> combMap;

  do
  {
    AlfApsList comb;
    for (int i = 0; i < n; ++i)
    {
      if (bitmask[i])
      {
        comb.push_back(apsIds[i]);
      }
    }
    combMap.push_back(comb);
  } while (std::prev_permutation(bitmask.begin(), bitmask.end()));

  return combMap;
}
#endif

void  EncAdaptiveLoopFilter::alfEncoderCtb(CodingStructure& cs, AlfParam& alfParamNewFilters
#if ENABLE_QPA
  , const double lambdaChromaWeight
#endif
)
{
  TempCtx        ctxStart(m_ctxPool, AlfCtx(m_CABACEstimator->getCtx()));
  TempCtx        ctxBest(m_ctxPool);
  TempCtx        ctxTempStart(m_ctxPool);
  TempCtx        ctxTempBest(m_ctxPool);
  TempCtx        ctxTempAltStart(m_ctxPool);
  TempCtx        ctxTempAltBest(m_ctxPool);
  AlfParam  alfParamNewFiltersBest = alfParamNewFilters;
  
  APS **apss = cs.slice->getAlfAPSs();

  //luma
  m_alfParamTemp = alfParamNewFilters;
#if !ALF_IMPROVEMENT
  initDistortion();
  setCtuEnableFlag(m_modes, ChannelType::LUMA, AlfMode::LUMA0);
  getFrameStats(ChannelType::LUMA, 0);
#endif
  setCtuEnableFlag(m_modes, ChannelType::LUMA, AlfMode::OFF);
#if ALF_IMPROVEMENT
  double costOff = m_unFiltDistCompnent[COMPONENT_Y];
#else
  double costOff = getUnfilteredDistortion(m_alfCovarianceFrame[ChannelType::LUMA][0], ChannelType::LUMA);
#endif
  const int         newApsId = getAvailableApsIdsLuma(cs);
  const AlfApsList &apsIds   = cs.slice->getAlfApsIdsLuma();
  AlfApsList        bestApsIds;
  double costMin = MAX_DOUBLE;
  reconstructCoeffAPSs(cs, true, false, true);
#if ALF_IMPROVEMENT
  int numAlfLumaNewFilter = alfParamNewFilters.numAlternativesLuma;
  getDistApsFilter( cs, apsIds );
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  int bestFixedFilterSetIdx = -1;
#endif
  m_lumaNewAps = 0;
#if ALF_APS_ALL_COMBINATION
  AlfApsList emptyList;
  emptyList.clear();
#endif
#if JVET_AK0123_ALF_COEFF_RESTRICTION
  bool filterWasRederived = false;
#if JVET_AK0123_ALF_COEFF_RESTRICTION_SA_DISABLE
  for (int withSA = 0; withSA < 1; withSA++)
#else
  for (int withSA = 0; withSA < 2; withSA++)
#endif
  {
    if (withSA && !(alfParamNewFiltersBest.newFilterFlag[ChannelType::LUMA] && filterWasRederived))
    {
      break;
    }
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
#if JVET_AK0123_ALF_COEFF_RESTRICTION
    int fixedFilterSetIdxFrom = 0, fixedFilterSetIdxTo = numFixedFilters(m_encCfg);
    if (withSA)
    {
      fixedFilterSetIdxFrom = m_encCfg->getALFAllowPredefinedFiltersFast() ? 0 : bestFixedFilterSetIdx, fixedFilterSetIdxTo = fixedFilterSetIdxFrom + 1;
    }
    for (int fixedFilterSetIdx = fixedFilterSetIdxFrom; fixedFilterSetIdx < fixedFilterSetIdxTo; fixedFilterSetIdx++)
#else
  for (int fixedFilterSetIdx = 0; fixedFilterSetIdx < numFixedFilters(m_encCfg); fixedFilterSetIdx++)
#endif
  {
#endif
#if JVET_AK0123_ALF_COEFF_RESTRICTION
    int useNewFilterFrom = 0, useNewFilterTo = 2;
    if (withSA)
    {
      useNewFilterFrom = 1, useNewFilterTo = 2;
    }
    for (int useNewFilter = useNewFilterFrom; useNewFilter < useNewFilterTo; useNewFilter++)
#else
  for (bool useNewFilter: { false, true })
#endif
  {
    if (useNewFilter && !alfParamNewFilters.enabledFlag[COMPONENT_Y])
    {
      continue;
    }
    int bitsNewFilter = 0;
    if (useNewFilter)
    {
      bitsNewFilter = m_bitsNewFilter[ChannelType::LUMA];
      reconstructCoeff(alfParamNewFilters, ChannelType::LUMA, true, true);
#if ALF_IMPROVEMENT
      getDistNewFilter( alfParamNewFilters );
      numAlfLumaNewFilter = alfParamNewFilters.numAlternativesLuma;
#endif
    }
#if JVET_AK0123_ALF_COEFF_RESTRICTION
    std::unordered_set<int> triedBlocksUsingNewFilter;
    int numTemporalApsFrom = 0, numTemporalApsTo = (int)apsIds.size();
    if (withSA)
    {
      numTemporalApsFrom = (int)bestApsIds.size() - 1, numTemporalApsTo = (int)bestApsIds.size() - 1;
    }
    for (int numTemporalAps = numTemporalApsFrom; numTemporalAps <= numTemporalApsTo; numTemporalAps++)
#else
    for (int numTemporalAps = 0; numTemporalAps <= apsIds.size(); numTemporalAps++)
#endif
    {
      const int numApss = numTemporalAps + (useNewFilter ? 1 : 0);

      if (m_encCfg->getMaxNumALFAPS() == 0 && numApss > 0)
      {
        continue;
      }

      if (numApss > std::min(ALF_CTB_MAX_NUM_APS - 1, m_encCfg->getMaxNumALFAPS()))
      {
        continue;
      }
      cs.slice->setNumAlfApsIdsLuma(numApss);

      const int numFilterSet = ALF_NUM_FIXED_FILTER_SETS + numApss;

      if (numTemporalAps == apsIds.size() && numTemporalAps > 0 && useNewFilter && newApsId == apsIds.back())
      {
        // last temporalAPS is occupied by new filter set and this temporal APS becomes unavailable
        continue;
      }
#if ALF_APS_ALL_COMBINATION
      AlfApsList testingApsIds = apsIds;
      if (useNewFilter)
      {
        auto iter = std::find(testingApsIds.begin(), testingApsIds.end(), newApsId);
        if (iter != testingApsIds.end())
        {
          testingApsIds.erase(iter);
        }
        testingApsIds.insert(testingApsIds.begin(), newApsId);
      }
      std::vector<AlfApsList> combMap;
      if (numTemporalAps + useNewFilter == 0)
      {
        combMap.push_back(emptyList);
      }
      else
      {
        combMap = getCombMap(numTemporalAps + useNewFilter, testingApsIds);
      }
      for (int combId = 0; combId < combMap.size(); combId++)
      {
        AlfApsList curCombApsId = combMap[combId];
        if (useNewFilter && curCombApsId[0] != newApsId)
        {
          continue;
        }
#endif
      const int numIter = useNewFilter ? 2 : 1;
#if JVET_AK0123_ALF_COEFF_RESTRICTION
      int iterFrom = 0, iterTo = numIter;
      if (withSA)
      {
        iterFrom = 1, iterTo = 2;
        copyIndices(m_modes, m_indexTmp, ChannelType::LUMA);
      }
      for (int iter = iterFrom; iter < iterTo; iter++)
#else
      for (int iter = 0; iter < numIter; iter++)
#endif
      {
        m_alfParamTemp = alfParamNewFilters;
        m_alfParamTemp.enabledFlag[COMPONENT_Y] = true;

        double curCost = 3 * m_lambda[COMPONENT_Y];

        if (iter > 0)
        {
          // re-derive new filter-set
          double dDistOrgNewFilter = 0;
          int blocksUsingNewFilter = 0;
          for (int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++)
          {
#if ALF_APS_ALL_COMBINATION
            int ctuApsId = -1;
            if (m_modes[COMPONENT_Y][ctbIdx] >= AlfMode::LUMA0)
            {
              ctuApsId = curCombApsId[alfLumaApsIdx(m_modes[COMPONENT_Y][ctbIdx])];
            }           
            if (ctuApsId != newApsId)
            {
              m_modes[COMPONENT_Y][ctbIdx] = AlfMode::OFF;
            }
#else
#if ALF_IMPROVEMENT
            if (m_modes[COMPONENT_Y][ctbIdx] < AlfMode::LUMA0 || m_modes[COMPONENT_Y][ctbIdx] >= AlfMode::LUMA0 + ALF_MAX_NUM_ALTERNATIVES_LUMA)
#else
            if (m_modes[COMPONENT_Y][ctbIdx] != AlfMode::LUMA0)
#endif
            {
              m_modes[COMPONENT_Y][ctbIdx] = AlfMode::OFF;
            }
#endif            
            else
            {
              blocksUsingNewFilter++;
#if ALF_IMPROVEMENT
              int altIdx = alfLumaAltIdx(m_modes[COMPONENT_Y][ctbIdx]);
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
              dDistOrgNewFilter += m_distCtbLumaNewFilt[altIdx][fixedFilterSetIdx][ctbIdx];
#else
              dDistOrgNewFilter += m_distCtbLumaNewFilt[altIdx][ctbIdx];
#endif
#else
              dDistOrgNewFilter += m_ctbDistortionUnfilter[COMPONENT_Y][ctbIdx];
              for (int classIdx = 0; classIdx < MAX_NUM_ALF_CLASSES; classIdx++)
              {
                AlfCoeff* pCoeff   = m_coeffFinal;
                AlfClipIdx* pClipp   = m_clippFinal;
                for (int i = 0; i < MAX_NUM_ALF_LUMA_COEFF; i++)
                {
                  m_filterTmp[i] = pCoeff[classIdx * MAX_NUM_ALF_LUMA_COEFF + i];
                  m_clipTmp[i] = pClipp[classIdx * MAX_NUM_ALF_LUMA_COEFF + i];
                }
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
                dDistOrgNewFilter += m_alfCovariance[COMPONENT_Y][0][ctbIdx][classIdx].calcErrorForCoeffs(m_clipTmp, m_filterTmp, MAX_NUM_ALF_LUMA_COEFF, m_coeffBitsFinal);
#else
                dDistOrgNewFilter += m_alfCovariance[COMPONENT_Y][0][ctbIdx][classIdx].calcErrorForCoeffs(m_clipTmp, m_filterTmp, MAX_NUM_ALF_LUMA_COEFF, COEFF_SCALE_BITS);
#endif
              }
#endif
            }
          }

          if (blocksUsingNewFilter > 0 && blocksUsingNewFilter < m_numCTUsInPic
#if JVET_AK0123_ALF_COEFF_RESTRICTION
            && triedBlocksUsingNewFilter.count(blocksUsingNewFilter) == 0 /* re-derived filter this number of blocks was bad */
#endif
             )
          {
#if ALF_IMPROVEMENT
            int bitsNewFilterTempLuma = 0;
            double err = 0.0;
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
            double costNewFilter = MAX_DOUBLE;
#if JVET_AK0123_ALF_COEFF_RESTRICTION
            int shapeIdxFrom = 0, shapeIdxTo = (int)m_filterShapes[ChannelType::LUMA].size();
            if (withSA)
            {
              for (int shapeIdx = 0; shapeIdx < m_filterShapes[ChannelType::LUMA].size(); shapeIdx++)
              {
                if (m_filterShapes[ChannelType::LUMA][shapeIdx].filterType == alfParamNewFiltersBest.filterType[ChannelType::LUMA])
                {
                  shapeIdxFrom = shapeIdx, shapeIdxTo = shapeIdx + 1;
                  break;
                }
              }
            }
            for (int shapeIdx = shapeIdxFrom; shapeIdx < shapeIdxTo; shapeIdx++)
#else
            for (int shapeIdx = 0; shapeIdx < m_filterShapes[ChannelType::LUMA].size(); shapeIdx++)
#endif
            {
              AlfFilterType newFilterType = m_filterShapes[ChannelType::LUMA][shapeIdx].filterType;
              if( m_filterTypeTest[ChannelType::LUMA][newFilterType] == false )
              {
                continue;
              }
              m_alfParamTemp.filterType[ChannelType::LUMA] = newFilterType;
              err = getFilterCoeffAndCost(cs, 0, ChannelType::LUMA, true, shapeIdx, bitsNewFilterTempLuma, fixedFilterSetIdx, 
#if JVET_AK0123_ALF_COEFF_RESTRICTION
                withSA,
#endif
                true);
              if (err < costNewFilter)
              {
                costNewFilter = err;
                m_alfParamTempNL = m_alfParamTemp;
              }
            }
            err = costNewFilter;
            m_alfParamTemp = m_alfParamTempNL;
#else
            err = getFilterCoeffAndCost(cs, 0, ChannelType::LUMA, true, 0, bitsNewFilterTempLuma, true);
#endif
#else
            int bitNL[2] = { 0, 0 };
            double errNL[2] = { MAX_DOUBLE, MAX_DOUBLE };

            for (bool nonlinearFlag: { true, false })
            {
              if (nonlinearFlag && !m_encCfg->getUseNonLinearAlfLuma())
              {
                continue;
              }

              m_alfParamTemp.nonLinearFlag[ChannelType::LUMA] = nonlinearFlag;

              const int idx = nonlinearFlag ? 1 : 0;
              errNL[idx]    = getFilterCoeffAndCost(cs, 0, ChannelType::LUMA, true, 0, bitNL[idx], true);

              if (nonlinearFlag)
              {
                m_alfParamTempNL = m_alfParamTemp;
              }
            }

            const bool   useNonlinear          = errNL[1] < errNL[0];
            const int    bitsNewFilterTempLuma = bitNL[useNonlinear ? 1 : 0];
            const double err                   = errNL[useNonlinear ? 1 : 0];

            if (useNonlinear)
            {
              m_alfParamTemp = m_alfParamTempNL;
            }
#endif
#if JVET_AK0123_ALF_COEFF_RESTRICTION
            triedBlocksUsingNewFilter.insert(blocksUsingNewFilter);
#endif
            if (dDistOrgNewFilter + m_lambda[COMPONENT_Y] * m_bitsNewFilter[ChannelType::LUMA] < err)
            {
              // re-derived filter is not good, skip
              continue;
            }
#if JVET_AK0123_ALF_COEFF_RESTRICTION
            filterWasRederived = true;
#endif
#if ALF_IMPROVEMENT
            getDistNewFilter(m_alfParamTemp);
            numAlfLumaNewFilter = m_alfParamTemp.numAlternativesLuma;
#else
            reconstructCoeff(m_alfParamTemp, ChannelType::LUMA, true, true);
#endif
            bitsNewFilter = bitsNewFilterTempLuma;
          }
          else
          {
            // no block or all blocks using new filter, skip
            continue;
          }
        }

        m_CABACEstimator->getCtx() = ctxStart;
        for (int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++)
        {
          double distUnfilterCtb = m_ctbDistortionUnfilter[COMPONENT_Y][ctbIdx];
          // ctb on
          double         costOn = MAX_DOUBLE;
          ctxTempStart = AlfCtx(m_CABACEstimator->getCtx());
          int bestFilterSetIdx  = 0;
#if ALF_IMPROVEMENT
          int bestAltIdx = 0;
#endif
          const int firstFilterSetIdx = m_encCfg->getALFAllowPredefinedFilters() ? 0 : ALF_NUM_FIXED_FILTER_SETS;

          for (int filterSetIdx = firstFilterSetIdx; filterSetIdx < numFilterSet; filterSetIdx++)
          {
#if ALF_IMPROVEMENT
            int iterAltLuma = 1;
#if ALF_APS_ALL_COMBINATION
            int curApsId = -1;
#endif
            if (filterSetIdx >= ALF_NUM_FIXED_FILTER_SETS)
            {
#if ALF_APS_ALL_COMBINATION
              curApsId = curCombApsId[filterSetIdx - ALF_NUM_FIXED_FILTER_SETS];
              if (useNewFilter && curApsId == newApsId)
              {
                iterAltLuma = numAlfLumaNewFilter;
              }
              else
              {
                iterAltLuma = m_numLumaAltAps[curApsId];
              }
#else
              if (useNewFilter && filterSetIdx == ALF_NUM_FIXED_FILTER_SETS)
              {
                iterAltLuma = numAlfLumaNewFilter;
              }
              else if (useNewFilter)
              {
                iterAltLuma = m_numLumaAltAps[filterSetIdx - 1 - ALF_NUM_FIXED_FILTER_SETS];
              }
              else
              {
                iterAltLuma = m_numLumaAltAps[filterSetIdx - ALF_NUM_FIXED_FILTER_SETS];
              }
#endif
            }
            for (int altIdx = 0; altIdx < iterAltLuma; altIdx++)     // to select best filter set index inside one APS
            {
              AlfMode m = getAlfLumaMode(filterSetIdx, altIdx);
              m_CABACEstimator->getCtx() = AlfCtx(ctxTempStart);
              m_CABACEstimator->resetBits();
              m_CABACEstimator->codeAlfCtuEnableFlag(cs, ctbIdx, COMPONENT_Y, &m_alfParamTemp);
              m_CABACEstimator->codeAlfCtuFilterIndex( cs, ctbIdx, m );
              if (filterSetIdx >= ALF_NUM_FIXED_FILTER_SETS)
              {
                m_CABACEstimator->codeAlfCtuAlternative(cs, ctbIdx, COMPONENT_Y, iterAltLuma, altIdx);
              }

              double rateOn = FRAC_BITS_SCALE * m_CABACEstimator->getEstFracBits();

              //distortion
              double dist = 0.0;
              if (filterSetIdx < ALF_NUM_FIXED_FILTER_SETS)
              {
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
                dist = m_ctbDistortionFixedFilter[filterSetIdx][fixedFilterSetIdx][ctbIdx];
#else
                dist = m_ctbDistortionFixedFilter[filterSetIdx][ctbIdx];
#endif
              }
#if ALF_APS_ALL_COMBINATION
              else if (useNewFilter && curApsId == newApsId)
              {
                dist = m_distCtbLumaNewFilt[altIdx][fixedFilterSetIdx][ctbIdx];
              }
              else
              {
                dist = m_distCtbApsLuma[curApsId][altIdx][fixedFilterSetIdx][ctbIdx];
              }
#else
              else if (useNewFilter && filterSetIdx == ALF_NUM_FIXED_FILTER_SETS)
              {
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
                dist = m_distCtbLumaNewFilt[altIdx][fixedFilterSetIdx][ctbIdx];
#else
                dist = m_distCtbLumaNewFilt[altIdx][ctbIdx];
#endif
              }
              else
              {
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
                dist = m_distCtbApsLuma[filterSetIdx - ALF_NUM_FIXED_FILTER_SETS - useNewFilter][altIdx][fixedFilterSetIdx][ctbIdx];
#else
                dist = m_distCtbApsLuma[filterSetIdx - ALF_NUM_FIXED_FILTER_SETS - useNewFilter][altIdx][ctbIdx];
#endif
              }
#endif
#else
            m_modes[COMPONENT_Y][ctbIdx] = AlfMode::LUMA_FIXED0 + filterSetIdx;

            //rate
            m_CABACEstimator->getCtx() = AlfCtx(ctxTempStart);
            m_CABACEstimator->resetBits();
            m_CABACEstimator->codeAlfCtuEnableFlag(cs, ctbIdx, COMPONENT_Y, &m_alfParamTemp);
            m_CABACEstimator->codeAlfCtuFilterIndex(cs, ctbIdx, m_alfParamTemp.enabledFlag[COMPONENT_Y]);
            double rateOn = FRAC_BITS_SCALE * m_CABACEstimator->getEstFracBits();

            //distortion
            double dist = distUnfilterCtb;
            for (int classIdx = 0; classIdx < MAX_NUM_ALF_CLASSES; classIdx++)
            {
              if (filterSetIdx < ALF_NUM_FIXED_FILTER_SETS)
              {
                int filterIdx = m_classToFilterMapping[filterSetIdx][classIdx];
                dist += m_alfCovariance[COMPONENT_Y][0][ctbIdx][classIdx].calcErrorForCoeffs(m_clipDefaultEnc, m_fixedFilterSetCoeff[filterIdx], MAX_NUM_ALF_LUMA_COEFF, COEFF_SCALE_BITS);
              }
              else
              {
                AlfCoeff* pCoeff;
                AlfClipIdx* pClipp;
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
                char coeffBits = COEFF_SCALE_BITS;
#endif
                if (useNewFilter && filterSetIdx == ALF_NUM_FIXED_FILTER_SETS)
                {
                  pCoeff = m_coeffFinal;
                  pClipp = m_clippFinal;
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
                  coeffBits = m_coeffBitsFinal;
#endif
                }
                else
                {
                  pCoeff = m_coeffApsLuma[filterSetIdx - (useNewFilter ? 1 : 0) - ALF_NUM_FIXED_FILTER_SETS];
                  pClipp = m_clippApsLuma[filterSetIdx - (useNewFilter ? 1 : 0) - ALF_NUM_FIXED_FILTER_SETS];
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
                  coeffBits = m_coeffBitsApsLuma[filterSetIdx - (useNewFilter ? 1 : 0) - ALF_NUM_FIXED_FILTER_SETS];
#endif
                }

                for (int i = 0; i < MAX_NUM_ALF_LUMA_COEFF; i++)
                {
                  m_filterTmp[i] = pCoeff[classIdx * MAX_NUM_ALF_LUMA_COEFF + i];
                  m_clipTmp[i] = pClipp[classIdx * MAX_NUM_ALF_LUMA_COEFF + i];
                }
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
                dist += m_alfCovariance[COMPONENT_Y][0][ctbIdx][classIdx].calcErrorForCoeffs(m_clipTmp, m_filterTmp, MAX_NUM_ALF_LUMA_COEFF, coeffBits);
#else
                dist += m_alfCovariance[COMPONENT_Y][0][ctbIdx][classIdx].calcErrorForCoeffs(m_clipTmp, m_filterTmp, MAX_NUM_ALF_LUMA_COEFF, COEFF_SCALE_BITS);
#endif
              }
            }
#endif
            //cost
            double costOnTmp = dist + m_lambda[COMPONENT_Y] * rateOn;
            if (costOnTmp < costOn)
            {
              ctxTempBest = AlfCtx(m_CABACEstimator->getCtx());
              costOn = costOnTmp;
              bestFilterSetIdx = filterSetIdx;
#if ALF_IMPROVEMENT
              bestAltIdx = altIdx;
#endif
            }
#if ALF_IMPROVEMENT
            }//altIdx
#endif
          }
          //ctb off
          m_modes[COMPONENT_Y][ctbIdx] = AlfMode::OFF;
          //rate
          m_CABACEstimator->getCtx() = AlfCtx(ctxTempStart);
          m_CABACEstimator->resetBits();
          m_CABACEstimator->codeAlfCtuEnableFlag(cs, ctbIdx, COMPONENT_Y, &m_alfParamTemp);
          //cost
          double costOff = distUnfilterCtb + m_lambda[COMPONENT_Y] * FRAC_BITS_SCALE * m_CABACEstimator->getEstFracBits();
          if (costOn < costOff)
          {
            m_CABACEstimator->getCtx() = AlfCtx(ctxTempBest);
#if ALF_IMPROVEMENT
            m_modes[COMPONENT_Y][ctbIdx] = getAlfLumaMode(bestFilterSetIdx, bestAltIdx);
#else
            m_modes[COMPONENT_Y][ctbIdx] = AlfMode::LUMA_FIXED0 + bestFilterSetIdx;
#endif
            curCost += costOn;
          }
          else
          {
            curCost += costOff;
          }
        } //for(ctbIdx)

        int tmpBits = bitsNewFilter + 3 * (numFilterSet - ALF_NUM_FIXED_FILTER_SETS)
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
          + 1
#endif
          ;
        curCost += tmpBits * m_lambda[COMPONENT_Y];
        if (curCost < costMin)
        {
          costMin = curCost;
#if ALF_APS_ALL_COMBINATION
          bestApsIds = curCombApsId;
#else
          bestApsIds.resize(numFilterSet - ALF_NUM_FIXED_FILTER_SETS);
          for (int i = 0; i < bestApsIds.size(); i++)
          {
            if (i == 0 && useNewFilter)
            {
              bestApsIds[i] = newApsId;
            }
            else
            {
              bestApsIds[i] = apsIds[i - (useNewFilter ? 1 : 0)];
            }
          }
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
          bestFixedFilterSetIdx = m_encCfg->getALFAllowPredefinedFiltersFast() ? m_bestFixedFilterIdx[COMPONENT_Y] : fixedFilterSetIdx;
#endif
          alfParamNewFiltersBest = m_alfParamTemp;
          ctxBest = AlfCtx(m_CABACEstimator->getCtx());
          copyIndices(m_indexTmp, m_modes, ChannelType::LUMA);
          alfParamNewFiltersBest.newFilterFlag[ChannelType::LUMA] = useNewFilter;
        }
      }//for (int iter = 0; iter < numIter; iter++)
#if ALF_APS_ALL_COMBINATION
      }//for (int combId
#endif
    }// for (int numTemporalAps = 0; numTemporalAps < apsIds.size(); numTemporalAps++)
  }//for (int useNewFilter = 0; useNewFilter <= 1; useNewFilter++)
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  }//for(fixedFilterSetIdx)
#endif
#if JVET_AK0123_ALF_COEFF_RESTRICTION
  }//for(withSA)
#endif
  cs.slice->setCcAlfCbApsId(newApsId);
  cs.slice->setCcAlfCrApsId(newApsId);

  if (costOff <= costMin)
  {
    cs.slice->resetAlfEnabledFlag();
    cs.slice->setNumAlfApsIdsLuma(0);
    setCtuEnableFlag(m_modes, ChannelType::LUMA, AlfMode::OFF);
    setCtuEnableFlag(m_modes, ChannelType::CHROMA, AlfMode::OFF);
    return;
  }
  else
  {
    cs.slice->setAlfEnabledFlag(COMPONENT_Y, true);
    cs.slice->setNumAlfApsIdsLuma((int)bestApsIds.size());
    cs.slice->setAlfApsIdsLuma(bestApsIds);
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
    cs.slice->setAlfFixedFilterSetIndex( COMPONENT_Y, bestFixedFilterSetIdx );
#endif
    copyIndices(m_modes, m_indexTmp, ChannelType::LUMA);

    if (alfParamNewFiltersBest.newFilterFlag[ChannelType::LUMA])
    {
      if (cs.slice->getSliceType() != I_SLICE)
      {
        m_lumaNewAps = 1;
      }
      APS *newAPS = m_apsMap->getPS(newApsId);
      if (newAPS == nullptr)
      {
        newAPS = m_apsMap->allocatePS(newApsId);
        newAPS->setAPSId(newApsId);
        newAPS->setAPSType(ApsType::ALF);
      }
      newAPS->setAlfAPSParam(alfParamNewFiltersBest);
      newAPS->setTemporalId( cs.slice->getTLayer() );
      newAPS->getAlfAPSParam().newFilterFlag[ChannelType::CHROMA] = false;
      m_apsMap->setChangedFlag(newApsId);
      m_apsIdStart = newApsId;
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
      g_pictureControlInfo[newApsId].reset();
#endif
    }

    const AlfApsList &apsIds = cs.slice->getAlfApsIdsLuma();
    for (int i = 0; i < (int)cs.slice->getNumAlfApsIdsLuma(); i++)
    {
      apss[apsIds[i]] = m_apsMap->getPS(apsIds[i]);
    }
  }

  //chroma
  if (m_encCfg->getMaxNumALFAPS() != 0
      && isChromaEnabled(cs.pcv->chrFormat))   //  Find ALF parameters for chroma if ALF APS is enabled.
  {
    m_alfParamTemp = alfParamNewFiltersBest;
    if (m_alfParamTemp.numAlternativesChroma < 1)
    {
      m_alfParamTemp.numAlternativesChroma = 1;
    }
    setCtuEnableFlag(m_modes, ChannelType::CHROMA, AlfMode::CHROMA0);
#if ALF_IMPROVEMENT
    costOff = m_unFiltDistCompnent[COMPONENT_Cb] + m_unFiltDistCompnent[COMPONENT_Cr];
#else
    getFrameStats(ChannelType::CHROMA, 0);
    costOff = getUnfilteredDistortion(m_alfCovarianceFrame[ChannelType::CHROMA][0], ChannelType::CHROMA);
#endif
    costMin = MAX_DOUBLE;
    m_CABACEstimator->getCtx() = AlfCtx(ctxBest);
    ctxStart                   = AlfCtx(m_CABACEstimator->getCtx());
    int newApsIdChroma         = -1;
    if (alfParamNewFiltersBest.newFilterFlag[ChannelType::LUMA]
        && (alfParamNewFiltersBest.enabledFlag[COMPONENT_Cb] || alfParamNewFiltersBest.enabledFlag[COMPONENT_Cr]))
    {
      newApsIdChroma = newApsId;
    }
    else if (alfParamNewFiltersBest.enabledFlag[COMPONENT_Cb] || alfParamNewFiltersBest.enabledFlag[COMPONENT_Cr])
    {
      int curId = m_apsIdStart;
      // Do not assign ALF APS for chroma if any new APS ID is not avaiable

      int counter = m_encCfg->getMaxNumALFAPS();
      while ((newApsIdChroma < 0) && ((counter--)))
      {
        curId--;
        if (curId < m_encCfg->getALFAPSIDShift())
        {
          curId = m_encCfg->getALFAPSIDShift() + m_encCfg->getMaxNumALFAPS() - 1;
        }
        if (std::find(bestApsIds.begin(), bestApsIds.end(), curId) == bestApsIds.end())
        {
          newApsIdChroma = curId;
        }
      }
    }

    int chromaHisApsNums = 0;
    for (int curApsId = 0; curApsId < ALF_CTB_MAX_NUM_APS; curApsId++)
    {
      if ((cs.slice->getPendingRasInit() || cs.slice->isIRAP()) && curApsId != newApsIdChroma)
      {
        continue;
      }
      APS *curAPS = m_apsMap->getPS(curApsId);

      if (curApsId != newApsIdChroma && curAPS && curAPS->getTemporalId() <= cs.slice->getTLayer()
          && curAPS->getLayerId() == cs.slice->getPic()->layerId
          && curAPS->getAlfAPSParam().newFilterFlag[ChannelType::CHROMA])
      {
        chromaHisApsNums++;
      }
      else
      {
        continue;
      }
    }

    setLambdaFactor(cs, chromaHisApsNums, m_lumaNewAps);
    
    for (int curApsId = m_encCfg->getALFAPSIDShift(); curApsId < m_encCfg->getALFAPSIDShift() + m_encCfg->getMaxNumALFAPS(); curApsId++)
    {
      const bool reuseExistingAPS = curApsId != newApsIdChroma;

      if ((cs.slice->getPendingRasInit() || cs.slice->isIRAP()) && reuseExistingAPS)
      {
        continue;
      }
      APS *curAPS = m_apsMap->getPS(curApsId);
      double curCost = m_lambda[COMPONENT_Cb] * m_lambdaFactor * 3;
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
      bool bestReuseFlag[MAX_NUM_COMPONENT][NUM_FIX_CANDIDATES] = {false};
#else
      bool bestReuseFlag[MAX_NUM_COMPONENT] = { false };
#endif
      bool checkReuse = !cs.slice->isIntra();
#endif
      if (!reuseExistingAPS)
      {
        m_alfParamTemp = alfParamNewFilters;
        curCost += m_lambda[COMPONENT_Cb] * m_lambdaFactor * m_bitsNewFilter[ChannelType::CHROMA];
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
        checkReuse = false;
#endif
      }
      else if (curAPS && curAPS->getTemporalId() <= cs.slice->getTLayer() && curAPS->getLayerId() == cs.slice->getPic()->layerId && curAPS->getAlfAPSParam().newFilterFlag[ChannelType::CHROMA])
      {
        m_alfParamTemp = curAPS->getAlfAPSParam();
      }
      else
      {
        continue;
      }
      reconstructCoeff(m_alfParamTemp, ChannelType::CHROMA, true, true);
#if !JVET_AG0157_ALF_CHROMA_FIXED_FILTER
      m_CABACEstimator->getCtx() = AlfCtx(ctxStart);
#endif
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
      int bestFixedFilterSetIdx[MAX_NUM_COMPONENT] = {0};
      AlfFilterType filterTypeChroma = m_alfParamTemp.filterType[ChannelType::CHROMA];
      int shapeIdx = m_filterTypeToStatIndex[ChannelType::CHROMA][filterTypeChroma];
      int chromaCoeffNum =  m_filterShapes[ChannelType::CHROMA][shapeIdx].numCoeff;
#endif
      for (int compId = 1; compId < MAX_NUM_COMPONENT; compId++)
      {
        m_alfParamTemp.enabledFlag[compId] = true;
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
        double costFixedFilter[2] = {MAX_DOUBLE, MAX_DOUBLE};
        bestFixedFilterSetIdx[compId] = 1;
        for (int fixedFilterSetIdx = 0; fixedFilterSetIdx < numFixedFilters(m_encCfg); fixedFilterSetIdx++)
        {
          m_CABACEstimator->getCtx() = AlfCtx(ctxStart);
          costFixedFilter[fixedFilterSetIdx] = 0;
          if( fixedFilterSetIdx == 1 )
          {
            memcpy( m_indexTmp1, m_modes[compId], sizeof(AlfMode) * m_numCTUsInPic);
          }
#endif
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
          bool checkReuseComponent = checkReuse && g_pictureControlInfo[curApsId].alfTemporalLayer[compId] <= cs.slice->getTLayer();
          double costReuse[2] = { MAX_DOUBLE, MAX_DOUBLE };
          for (int reuse = checkReuseComponent ? 1 : 0; reuse >= 0; reuse--)
          {
            costReuse[reuse] = 0;
#else
#endif
        for (int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++)
        {
          // set to first mode for rate calculation of CTU enable flag
          m_modes[compId][ctbIdx] = AlfMode::CHROMA0;

          double distUnfilterCtu = m_ctbDistortionUnfilter[compId][ctbIdx];
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
          if (reuse)
          {
            costReuse[reuse] += distUnfilterCtu;
            if (g_pictureControlInfo[curApsId].bufAlfMode[compId][ctbIdx] != AlfMode::OFF)
            {
              int altIdx = g_pictureControlInfo[curApsId].bufAlfMode[compId][ctbIdx] - AlfMode::CHROMA0;
              costReuse[reuse] += m_alfCovariance[compId][shapeIdx][ctbIdx][fixedFilterSetIdx][0].calcErrorForCoeffs(m_chromaClippFinal[altIdx], m_chromaCoeffFinal[altIdx], chromaCoeffNum, COEFF_SCALE_BITS);
            }
            continue;
          }
#endif
          // cost on
          ctxTempStart = AlfCtx(m_CABACEstimator->getCtx());
          // rate
          m_CABACEstimator->getCtx() = AlfCtx(ctxTempStart);
          m_CABACEstimator->resetBits();
          // ctb flag
          m_CABACEstimator->codeAlfCtuEnableFlag(cs, ctbIdx, compId, &m_alfParamTemp);
          double rateOn = FRAC_BITS_SCALE * m_CABACEstimator->getEstFracBits();
#if ENABLE_QPA
          const double ctuLambda = lambdaChromaWeight > 0.0 ? cs.picture->m_uEnerHpCtu[ctbIdx] / lambdaChromaWeight : m_lambda[compId] * m_lambdaFactor;
#else
          const double ctuLambda = m_lambda[compId] * m_lambdaFactor;
#endif
          double dist        = MAX_DOUBLE;
          int    numAlts     = m_alfParamTemp.numAlternativesChroma;
          ctxTempBest        = AlfCtx(m_CABACEstimator->getCtx());
          double bestAltRate = 0;
          double bestAltCost = MAX_DOUBLE;
          int    bestAltIdx  = -1;
          ctxTempAltStart    = AlfCtx(ctxTempBest);
          for (int altIdx = 0; altIdx < numAlts; ++altIdx)
          {
            m_modes[compId][ctbIdx] = AlfMode::CHROMA0 + altIdx;

            if (altIdx)
            {
              m_CABACEstimator->getCtx() = AlfCtx(ctxTempAltStart);
            }
            m_CABACEstimator->resetBits();
#if ALF_IMPROVEMENT
            m_CABACEstimator->codeAlfCtuAlternative(cs, ctbIdx, compId, numAlts, altIdx);
#else
            m_CABACEstimator->codeAlfCtuAlternative(cs, ctbIdx, compId, &m_alfParamTemp);
#endif
            double altRate   = FRAC_BITS_SCALE * m_CABACEstimator->getEstFracBits();
            double r_altCost = ctuLambda * altRate;

            // distortion
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
            double altDist = m_alfCovariance[compId][shapeIdx][ctbIdx][fixedFilterSetIdx][0].calcErrorForCoeffs(m_chromaClippFinal[altIdx], m_chromaCoeffFinal[altIdx], chromaCoeffNum, COEFF_SCALE_BITS);
#else
            for (int i = 0; i < MAX_NUM_ALF_CHROMA_COEFF; i++)
            {
              m_filterTmp[i] = m_chromaCoeffFinal[altIdx][i];
              m_clipTmp[i]   = m_chromaClippFinal[altIdx][i];
            }
            double altDist = m_alfCovariance[compId][0][ctbIdx][0].calcErrorForCoeffs(m_clipTmp, m_filterTmp, MAX_NUM_ALF_CHROMA_COEFF, COEFF_SCALE_BITS);
#endif
            double altCost = altDist + r_altCost;
            if (altCost < bestAltCost)
            {
              bestAltCost = altCost;
              bestAltIdx  = altIdx;
              bestAltRate = altRate;
              ctxTempBest = AlfCtx(m_CABACEstimator->getCtx());
              dist        = altDist;
            }
          }
          rateOn += bestAltRate;
          dist += distUnfilterCtu;
          // cost
          double costOn = dist + ctuLambda * rateOn;

          // cost off
          m_modes[compId][ctbIdx] = AlfMode::OFF;
          // rate
          m_CABACEstimator->getCtx() = AlfCtx(ctxTempStart);
          m_CABACEstimator->resetBits();
          m_CABACEstimator->codeAlfCtuEnableFlag(cs, ctbIdx, compId, &m_alfParamTemp);
          // cost
          double costOff = distUnfilterCtu + m_lambda[compId] * m_lambdaFactor * FRAC_BITS_SCALE * m_CABACEstimator->getEstFracBits();

          if (costOn < costOff)
          {
            m_CABACEstimator->getCtx()      = AlfCtx(ctxTempBest);
            m_modes[compId][ctbIdx]         = AlfMode::CHROMA0 + bestAltIdx;
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
            costReuse[reuse] += costOn;
#elif JVET_AG0157_ALF_CHROMA_FIXED_FILTER
            costFixedFilter[fixedFilterSetIdx] += costOn;
#else
            curCost += costOn;
#endif
          }
          else
          {
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
            costReuse[reuse] += costOff;
#elif JVET_AG0157_ALF_CHROMA_FIXED_FILTER
            costFixedFilter[fixedFilterSetIdx] += costOff;
#else
            curCost += costOff;
#endif
          }
        }//for(ctb)
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU 
        } //for( int reuse)
        int bestReuse = 0;
        if ((costReuse[1] < costReuse[0]) && ((cs.picture->poc % 8) != 0 || m_reuseCondition))
        {
          bestReuse = 1;
          for (int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++)
          {
            m_modes[compId][ctbIdx] = g_pictureControlInfo[curApsId].bufAlfMode[compId][ctbIdx];
          }
        }
        costFixedFilter[fixedFilterSetIdx] += costReuse[bestReuse];
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
        bestReuseFlag[compId][fixedFilterSetIdx] = bestReuse;
#else
        bestReuseFlag[compId] = bestReuse;
#endif
#endif
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
        }
        if(costFixedFilter[0] < costFixedFilter[1])
        {
          bestFixedFilterSetIdx[compId] = 0;
          curCost += costFixedFilter[0];
          if (m_encCfg->getALFAllowPredefinedFilters() && !m_encCfg->getALFAllowPredefinedFiltersFast())
          {
            memcpy( m_modes[compId], m_indexTmp1, sizeof(AlfMode) * m_numCTUsInPic);
          }
        }
        else
        {
          bestFixedFilterSetIdx[compId] = 1;
          curCost += costFixedFilter[1];
        }

        if (m_encCfg->getALFAllowPredefinedFiltersFast())
        {
          bestFixedFilterSetIdx[compId] = m_bestFixedFilterIdx[compId];
        }
#endif
      }
      // chroma idc
      setSliceEnabledFlag(m_alfParamTemp, ChannelType::CHROMA, m_modes);

      if (curCost < costMin)
      {
        costMin = curCost;
        cs.slice->setAlfApsIdChroma(curApsId);
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
        cs.slice->setAlfFixedFilterSetIndex(COMPONENT_Cb, bestFixedFilterSetIdx[COMPONENT_Cb]);
        cs.slice->setAlfFixedFilterSetIndex(COMPONENT_Cr, bestFixedFilterSetIdx[COMPONENT_Cr]);
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
        cs.slice->setAlfReuseFlag(COMPONENT_Cb, bestReuseFlag[COMPONENT_Cb][bestFixedFilterSetIdx[COMPONENT_Cb]]);
        cs.slice->setAlfReuseFlag(COMPONENT_Cr, bestReuseFlag[COMPONENT_Cr][bestFixedFilterSetIdx[COMPONENT_Cr]]);
#endif
#else
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
        cs.slice->setAlfReuseFlag(COMPONENT_Cb, bestReuseFlag[COMPONENT_Cb]);
        cs.slice->setAlfReuseFlag(COMPONENT_Cr, bestReuseFlag[COMPONENT_Cr]);
#endif
#endif
        cs.slice->setAlfEnabledFlag(COMPONENT_Cb, m_alfParamTemp.enabledFlag[COMPONENT_Cb]);
        cs.slice->setAlfEnabledFlag(COMPONENT_Cr, m_alfParamTemp.enabledFlag[COMPONENT_Cr]);
        copyIndices(m_indexTmp, m_modes, ChannelType::CHROMA);
      }
    }

    if (newApsIdChroma >= 0)
    {
      cs.slice->setCcAlfCbApsId(newApsIdChroma);
      cs.slice->setCcAlfCrApsId(newApsIdChroma);
    }
    if (costOff < costMin)
    {
      cs.slice->setAlfEnabledFlag(COMPONENT_Cb, false);
      cs.slice->setAlfEnabledFlag(COMPONENT_Cr, false);
      setCtuEnableFlag(m_modes, ChannelType::CHROMA, AlfMode::OFF);
    }
    else
    {
      copyIndices(m_modes, m_indexTmp, ChannelType::CHROMA);
      if (cs.slice->getAlfApsIdChroma() == newApsIdChroma)   // new filter
      {
        APS *newAPS = m_apsMap->getPS(newApsIdChroma);
        if (newAPS == nullptr)
        {
          newAPS = m_apsMap->allocatePS(newApsIdChroma);
          newAPS->setAPSType(ApsType::ALF);
          newAPS->setAPSId(newApsIdChroma);
          newAPS->getAlfAPSParam().reset();
        }
        newAPS->getAlfAPSParam().newFilterFlag[ChannelType::CHROMA] = true;
        if (!alfParamNewFiltersBest.newFilterFlag[ChannelType::LUMA])
        {
          newAPS->getAlfAPSParam().newFilterFlag[ChannelType::LUMA] = false;
        }
        newAPS->getAlfAPSParam().numAlternativesChroma = alfParamNewFilters.numAlternativesChroma;
#if ALF_IMPROVEMENT
        std::memcpy( newAPS->getAlfAPSParam().nonLinearFlag[ChannelType::CHROMA], alfParamNewFilters.nonLinearFlag[ChannelType::CHROMA], sizeof( bool ) * ALF_MAX_NUM_ALTERNATIVES_CHROMA );
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
        newAPS->getAlfAPSParam().filterType[ChannelType::CHROMA] = alfParamNewFilters.filterType[ChannelType::CHROMA];
#endif
#else
        newAPS->getAlfAPSParam().nonLinearFlag[ChannelType::CHROMA] =
          alfParamNewFilters.nonLinearFlag[ChannelType::CHROMA];
#endif
        newAPS->setTemporalId(cs.slice->getTLayer());
        for (int altIdx = 0; altIdx < ALF_MAX_NUM_ALTERNATIVES_CHROMA; ++altIdx)
        {
          for (int i = 0; i < MAX_NUM_ALF_CHROMA_COEFF; i++)
          {
            newAPS->getAlfAPSParam().chromaCoeff[altIdx][i] = alfParamNewFilters.chromaCoeff[altIdx][i];
            newAPS->getAlfAPSParam().chromaClipp[altIdx][i] = alfParamNewFilters.chromaClipp[altIdx][i];
          }
        }
        m_apsMap->setChangedFlag(newApsIdChroma);
        m_apsIdStart = newApsIdChroma;
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
        g_pictureControlInfo[newApsIdChroma].reset();
#endif
      }
      apss[cs.slice->getAlfApsIdChroma()] = m_apsMap->getPS(cs.slice->getAlfApsIdChroma());
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
      auto apsIdxChroma = cs.slice->getAlfApsIdChroma();
      for (auto comp = 1; comp < 3; ++comp)
      {
        ComponentID compID = (ComponentID)comp;
        if (cs.slice->getAlfEnabledFlag(compID) && (!cs.slice->getAlfReuseFlag(compID)))
        {
          memcpy(g_pictureControlInfo[apsIdxChroma].bufAlfMode[compID].data(), m_modes[compID], sizeof(AlfMode) * m_numCTUsInPic);            
          g_pictureControlInfo[apsIdxChroma].alfTemporalLayer[compID] = cs.slice->getTLayer();
        }
      }
#endif
    }
  }
}

void EncAdaptiveLoopFilter::alfReconstructor(CodingStructure& cs, const PelUnitBuf& recExtBuf)
{
  if (!cs.slice->getAlfEnabledFlag(COMPONENT_Y))
  {
    return;
  }
  reconstructCoeffAPSs(cs, true, cs.slice->getAlfEnabledFlag(COMPONENT_Cb) || cs.slice->getAlfEnabledFlag(COMPONENT_Cr), false);
  PelUnitBuf& recBuf = cs.getRecoBufRef();
  const PreCalcValues& pcv = *cs.pcv;

  int ctuIdx = 0;
  bool clipTop = false, clipBottom = false, clipLeft = false, clipRight = false;
  int numHorVirBndry = 0, numVerVirBndry = 0;
  int horVirBndryPos[] = { 0, 0, 0 };
  int verVirBndryPos[] = { 0, 0, 0 };
  for (int yPos = 0; yPos < pcv.lumaHeight; yPos += pcv.maxCUHeight)
  {
    for (int xPos = 0; xPos < pcv.lumaWidth; xPos += pcv.maxCUWidth)
    {
      const int width = (xPos + pcv.maxCUWidth > pcv.lumaWidth) ? (pcv.lumaWidth - xPos) : pcv.maxCUWidth;
      const int height = (yPos + pcv.maxCUHeight > pcv.lumaHeight) ? (pcv.lumaHeight - yPos) : pcv.maxCUHeight;

      bool ctuEnableFlag = m_modes[COMPONENT_Y][ctuIdx] != AlfMode::OFF;
      for (int compIdx = 1; compIdx < MAX_NUM_COMPONENT; compIdx++)
      {
        ctuEnableFlag |= m_modes[compIdx][ctuIdx] != AlfMode::OFF;
      }
      int rasterSliceAlfPad = 0;
      if ( ctuEnableFlag && isCrossedByVirtualBoundaries( cs, xPos, yPos, width, height, clipTop, clipBottom, clipLeft, clipRight, numHorVirBndry, numVerVirBndry, horVirBndryPos, verVirBndryPos, rasterSliceAlfPad ) )
      {
        int yStart = yPos;
        for (int i = 0; i <= numHorVirBndry; i++)
        {
          const int yEnd = i == numHorVirBndry ? yPos + height : horVirBndryPos[i];
          const int h = yEnd - yStart;
          const bool clipT = (i == 0 && clipTop) || (i > 0) || (yStart == 0);
          const bool clipB = (i == numHorVirBndry && clipBottom) || (i < numHorVirBndry ) || (yEnd == pcv.lumaHeight);
          int xStart = xPos;
          for (int j = 0; j <= numVerVirBndry; j++)
          {
            const int xEnd = j == numVerVirBndry ? xPos + width : verVirBndryPos[j];
            const int w = xEnd - xStart;
            const bool clipL = (j == 0 && clipLeft) || (j > 0) || (xStart == 0);
            const bool clipR = (j == numVerVirBndry && clipRight) || (j < numVerVirBndry ) || (xEnd == pcv.lumaWidth);
            const int wBuf = w + (clipL ? 0 : MAX_ALF_PADDING_SIZE) + (clipR ? 0 : MAX_ALF_PADDING_SIZE);
            const int hBuf = h + (clipT ? 0 : MAX_ALF_PADDING_SIZE) + (clipB ? 0 : MAX_ALF_PADDING_SIZE);
            PelUnitBuf buf = m_tempBuf2.subBuf(UnitArea(cs.area.chromaFormat, Area(0, 0, wBuf, hBuf)));
            buf.copyFrom(recExtBuf.subBuf(UnitArea(cs.area.chromaFormat, Area(xStart - (clipL ? 0 : MAX_ALF_PADDING_SIZE), yStart - (clipT ? 0 : MAX_ALF_PADDING_SIZE), wBuf, hBuf))));
            // pad top-left unavailable samples for raster slice
            if ( xStart == xPos && yStart == yPos && ( rasterSliceAlfPad & 1 ) )
            {
              buf.padBorderPel( MAX_ALF_PADDING_SIZE, 1 );
            }

            // pad bottom-right unavailable samples for raster slice
            if ( xEnd == xPos + width && yEnd == yPos + height && ( rasterSliceAlfPad & 2 ) )
            {
              buf.padBorderPel( MAX_ALF_PADDING_SIZE, 2 );
            }
#if JVET_AA0095_ALF_MIRRORED_PADDING
            buf.mirrorBorderPel(MAX_ALF_PADDING_SIZE);
#else
            buf.extendBorderPel(MAX_ALF_PADDING_SIZE);
#endif
            buf = buf.subBuf(UnitArea(cs.area.chromaFormat, Area(clipL ? 0 : MAX_ALF_PADDING_SIZE, clipT ? 0 : MAX_ALF_PADDING_SIZE, w, h)));

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
            PaddingInfo p( true, xStart, xPos, xEnd, yStart, yPos, yEnd, wBuf, hBuf, rasterSliceAlfPad, width, height, clipL, clipR, clipT, clipB ); 
#endif
            if (m_modes[COMPONENT_Y][ctuIdx] != AlfMode::OFF)
            {
              const Area blkSrc(0, 0, w, h);
              const Area blkDst(xStart, yStart, w, h);

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER     
              alfReconLuma(cs, m_modes[COMPONENT_Y][ctuIdx], blkSrc, blkDst, buf, p, false);
#else
              const AlfMode m     = m_modes[COMPONENT_Y][ctuIdx];
              const AlfCoeff* coeff = getCoeffVals(m);
              const Pel*    clip  = getClipVals(m);
#if GREEN_METADATA_SEI_ENABLED
              cs.m_featureCounter.alfLumaType7+= (width * height / 16) ;
              cs.m_featureCounter.alfLumaPels += (width * height);
#endif
              m_filter7x7Blk(m_classifier, recBuf, buf, blkDst, blkSrc, COMPONENT_Y, coeff, clip, m_clpRngs.comp[COMPONENT_Y], cs
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
                , getCoeffPrecision(m)
#endif
#if JVET_AI0084_ALF_RESIDUALS_SCALING
                , isAlfLumaFixed(m) == false && cs.sps->getAlfScaleMode()
#endif
#if !ALF_IMPROVEMENT  
                , m_alfVBLumaCTUHeight, m_alfVBLumaPos
#endif
              );
#endif
            }

#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
            bool padDone = false;
#endif
            for (int compIdx = 1; compIdx < MAX_NUM_COMPONENT; compIdx++)
            {
              ComponentID compID = ComponentID(compIdx);
              const int chromaScaleX = getComponentScaleX(compID, recBuf.chromaFormat);
              const int chromaScaleY = getComponentScaleY(compID, recBuf.chromaFormat);
              if (m_modes[compIdx][ctuIdx] != AlfMode::OFF)
              {
                const Area blkSrc(0, 0, w >> chromaScaleX, h >> chromaScaleY);
                const Area blkDst(xStart >> chromaScaleX, yStart >> chromaScaleY, w >> chromaScaleX, h >> chromaScaleY);
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
                alfReconChroma(cs, compID, m_modes[compIdx][ctuIdx], blkSrc, blkDst, buf, p, padDone, false);
#else
                const int  altNum = m_modes[compID][ctuIdx] - AlfMode::CHROMA0;
                m_filter5x5Blk(m_classifier, recBuf, buf, blkDst, blkSrc, compID, m_chromaCoeffFinal[altNum], m_chromaClipValsFinal[altNum], m_clpRngs.comp[compIdx], cs
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
                  , COEFF_SCALE_BITS
#endif
#if JVET_AI0084_ALF_RESIDUALS_SCALING
                  , false
#endif
#if !ALF_IMPROVEMENT  
                  , m_alfVBChmaCTUHeight, m_alfVBChmaPos
#endif
                );
#if GREEN_METADATA_SEI_ENABLED
                cs.m_featureCounter.alfChromaType5+= ((width >> chromaScaleX) * (height >> chromaScaleY) / 16);
                cs.m_featureCounter.alfChromaPels += ((width >> chromaScaleX) * (height >> chromaScaleY)) ;
#endif
#endif
              }
            }

            xStart = xEnd;
          }

          yStart = yEnd;
        }
      }
      else
      {
        const UnitArea area(cs.area.chromaFormat, Area(xPos, yPos, width, height));
        if (m_modes[COMPONENT_Y][ctuIdx] != AlfMode::OFF)
        {
          Area   blk(xPos, yPos, width, height);
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER     
          alfReconLuma(cs, m_modes[COMPONENT_Y][ctuIdx], blk, blk, m_tempBuf, PaddingInfo(), false);
#else
          const AlfMode m     = m_modes[COMPONENT_Y][ctuIdx];
          const AlfCoeff* coeff = getCoeffVals(m);
          const Pel*    clip  = getClipVals(m);
          m_filter7x7Blk(m_classifier, recBuf, recExtBuf, blk, blk, COMPONENT_Y, coeff, clip, m_clpRngs.comp[COMPONENT_Y], cs
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
            , getCoeffPrecision(m)
#endif
#if JVET_AI0084_ALF_RESIDUALS_SCALING
            , isAlfLumaFixed(m) == false && cs.sps->getAlfScaleMode()
#endif
#if !ALF_IMPROVEMENT  
            , m_alfVBLumaCTUHeight, m_alfVBLumaPos
#endif
          );
#if GREEN_METADATA_SEI_ENABLED
          cs.m_featureCounter.alfLumaType7+= (width * height / 16) ;
          cs.m_featureCounter.alfLumaPels += (width * height);
#endif
#endif
        }

#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
        bool padDone = false;
#endif
        for (int compIdx = 1; compIdx < MAX_NUM_COMPONENT; compIdx++)
        {
          ComponentID compID       = ComponentID(compIdx);
          const int   chromaScaleX = getComponentScaleX(compID, recBuf.chromaFormat);
          const int   chromaScaleY = getComponentScaleY(compID, recBuf.chromaFormat);
          if (m_modes[compIdx][ctuIdx] != AlfMode::OFF)
          {
            Area      blk(xPos >> chromaScaleX, yPos >> chromaScaleY, width >> chromaScaleX, height >> chromaScaleY);
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
            alfReconChroma(cs, compID, m_modes[compIdx][ctuIdx], blk, blk, m_tempBuf, PaddingInfo(), padDone, true);
#else
            const int altNum = m_modes[compID][ctuIdx] - AlfMode::CHROMA0;
            m_filter5x5Blk(m_classifier, recBuf, recExtBuf, blk, blk, compID, m_chromaCoeffFinal[altNum], m_chromaClipValsFinal[altNum], m_clpRngs.comp[compIdx], cs
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
              , COEFF_SCALE_BITS
#endif
#if JVET_AI0084_ALF_RESIDUALS_SCALING
              , false
#endif
#if !ALF_IMPROVEMENT  
              , m_alfVBChmaCTUHeight, m_alfVBChmaPos
#endif
            );
#if GREEN_METADATA_SEI_ENABLED
            cs.m_featureCounter.alfChromaType5+= ((width >> chromaScaleX) * (height >> chromaScaleY) / 16) ;
            cs.m_featureCounter.alfChromaPels += ((width >> chromaScaleX) * (height >> chromaScaleY)) ;
#endif
#endif
          }
        }
      }
      ctuIdx++;
    }
  }
}

#if ALF_IMPROVEMENT
void EncAdaptiveLoopFilter::initCtuAlternativeLuma(AlfMode* ctuAlts[MAX_NUM_COMPONENT])
{
  uint8_t altIdx = 0;
  for (int ctuIdx = 0; ctuIdx < m_numCTUsInPic; ++ctuIdx)
  {
    ctuAlts[COMPONENT_Y][ctuIdx] = AlfMode::LUMA0 + altIdx;
    if ((ctuIdx + 1) * m_alfParamTemp.numAlternativesLuma >= (altIdx + 1)*m_numCTUsInPic)
      ++altIdx;
  }
}

int EncAdaptiveLoopFilter::getMaxNumAlternativesLuma( )
{
  return std::min<int>( m_numCTUsInPic, ALF_MAX_NUM_ALTERNATIVES_LUMA );
}
#endif

void EncAdaptiveLoopFilter::initCtuAlternativeChroma(AlfMode *ctuAlts[MAX_NUM_COMPONENT])
{
  int altIdx = 0;
  for( int ctuIdx = 0; ctuIdx < m_numCTUsInPic; ++ctuIdx )
  {
    ctuAlts[COMPONENT_Cb][ctuIdx] = AlfMode::CHROMA0 + altIdx;
    ctuAlts[COMPONENT_Cr][ctuIdx] = AlfMode::CHROMA0 + altIdx;
    if( (ctuIdx+1) * m_alfParamTemp.numAlternativesChroma >= (altIdx+1)*m_numCTUsInPic )
    {
      ++altIdx;
    }
  }
}

int EncAdaptiveLoopFilter::getMaxNumAlternativesChroma( )
{
  return std::min<int>( m_numCTUsInPic * 2, m_encCfg->getMaxNumAlfAlternativesChroma() );
}

int EncAdaptiveLoopFilter::getCoeffRateCcAlf(AlfCoeff chromaCoeff[MAX_NUM_CC_ALF_FILTERS][MAX_NUM_CC_ALF_CHROMA_COEFF],
                                             bool filterEnabled[MAX_NUM_CC_ALF_FILTERS], uint8_t filterCount,
                                             ComponentID compID)
{
  int bits = 0;

  if ( filterCount > 0 )
  {
    bits += lengthUvlc(filterCount - 1);
    int signaledFilterCount = 0;
    for ( int filterIdx=0; filterIdx<MAX_NUM_CC_ALF_FILTERS; filterIdx++ )
    {
      if (filterEnabled[filterIdx])
      {
        AlfFilterShape alfShape(size_CC_ALF);
        // Filter coefficients
        for (int i = 0; i < alfShape.numCoeff - 1; i++)
        {
          bits += CCALF_BITS_PER_COEFF_LEVEL + (chromaCoeff[filterIdx][i] == 0 ? 0 : 1);
        }

        signaledFilterCount++;
      }
    }
    CHECK(signaledFilterCount != filterCount, "Number of filter signaled not same as indicated");
  }

  return bits;
}

void EncAdaptiveLoopFilter::deriveCcAlfFilterCoeff(
  ComponentID compID, const PelUnitBuf& recYuv, const PelUnitBuf& recYuvExt,
  AlfCoeff filterCoeff[MAX_NUM_CC_ALF_FILTERS][MAX_NUM_CC_ALF_CHROMA_COEFF], const uint8_t filterIdx
#if JVET_AH0057_CCALF_COEFF_PRECISION
  , int coeffPrec
#endif
)
{
  int forward_tab[CCALF_CANDS_COEFF_NR * 2 - 1] = {0};
  for (int i = 0; i < CCALF_CANDS_COEFF_NR; i++)
  {
    forward_tab[CCALF_CANDS_COEFF_NR - 1 + i] = CCALF_SMALL_TAB[i];
    forward_tab[CCALF_CANDS_COEFF_NR - 1 - i] = (-1) * CCALF_SMALL_TAB[i];
  }
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT || JVET_AF0197_CCALF_LUMA_RESI_INPUT || JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
#if JVET_AF0177_ALF_COV_FLOAT
  using TE = float[MAX_NUM_COEFF_TRAIN_ALF_CCALF][MAX_NUM_COEFF_TRAIN_ALF_CCALF];
  using Ty = float[MAX_NUM_COEFF_TRAIN_ALF_CCALF];
#else
  using TE = double[MAX_NUM_COEFF_TRAIN_ALF_CCALF][MAX_NUM_COEFF_TRAIN_ALF_CCALF];
  using Ty = double[MAX_NUM_COEFF_TRAIN_ALF_CCALF];
#endif
#else
#if JVET_X0071_LONGER_CCALF
#if JVET_AF0177_ALF_COV_FLOAT
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  using TE = float[MAX_NUM_ALF_LUMA_COEFF][MAX_NUM_ALF_LUMA_COEFF];
  using Ty = float[MAX_NUM_ALF_LUMA_COEFF];
#else
  using TE = float[MAX_NUM_CC_ALF_CHROMA_COEFF][MAX_NUM_CC_ALF_CHROMA_COEFF];
  using Ty = float[MAX_NUM_CC_ALF_CHROMA_COEFF];
#endif
#else
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  using TE = double[MAX_NUM_ALF_LUMA_COEFF][MAX_NUM_ALF_LUMA_COEFF];
  using Ty = double[MAX_NUM_ALF_LUMA_COEFF];
#else
  using TE = double[MAX_NUM_CC_ALF_CHROMA_COEFF][MAX_NUM_CC_ALF_CHROMA_COEFF];
  using Ty = double[MAX_NUM_CC_ALF_CHROMA_COEFF];
#endif
#endif
#elif JVET_AF0177_ALF_COV_FLOAT
#if JVET_AK0065_TALF && !JVET_AE0139_ALF_IMPROVED_FIXFILTER
  using TE = float[NUM_TALF_COEFF + 1][NUM_TALF_COEFF + 1];
  using Ty = float[NUM_TALF_COEFF + 1];
#else
  using TE = float[MAX_NUM_ALF_LUMA_COEFF][MAX_NUM_ALF_LUMA_COEFF];
  using Ty = float[MAX_NUM_ALF_LUMA_COEFF];
#endif
#elif JVET_AK0065_TALF && !JVET_AE0139_ALF_IMPROVED_FIXFILTER
  using TE = double[NUM_TALF_COEFF + 1][NUM_TALF_COEFF + 1];
  using Ty = double[NUM_TALF_COEFF + 1];
#else
  using TE = double[MAX_NUM_ALF_LUMA_COEFF][MAX_NUM_ALF_LUMA_COEFF];
  using Ty = double[MAX_NUM_ALF_LUMA_COEFF];
#endif
#endif
#if JVET_AF0177_ALF_COV_FLOAT
  Ty filterCoeffDbl;
#else
  double filterCoeffDbl[MAX_NUM_CC_ALF_CHROMA_COEFF];
#endif
  int16_t filterCoeffInt[MAX_NUM_CC_ALF_CHROMA_COEFF];

  std::fill_n(filterCoeffInt, MAX_NUM_CC_ALF_CHROMA_COEFF, 0);

  TE        kE;
  Ty        ky;
  const int size = m_filterShapesCcAlf[compID - 1][0].numCoeff - 1;

  for (int k = 0; k < size; k++)
  {
    ky[k] = m_alfCovarianceFrameCcAlf[compID - 1][0].y(0, k);
    for (int l = 0; l < size; l++)
    {
      kE[k][l] = m_alfCovarianceFrameCcAlf[compID - 1][0].E(0, 0, k, l);
    }
  }

  m_alfCovarianceFrameCcAlf[compID - 1][0].gnsSolveByChol(kE, ky, filterCoeffDbl, size);
#if JVET_AH0057_CCALF_COEFF_PRECISION
  roundFiltCoeffCCALF(filterCoeffInt, filterCoeffDbl, size, (1 << coeffPrec));
#else
  roundFiltCoeffCCALF(filterCoeffInt, filterCoeffDbl, size, 1 << COEFF_SCALE_BITS);
#endif

  for (int k = 0; k < size; k++)
  {
    CHECK( filterCoeffInt[k] < -(1 << CCALF_DYNAMIC_RANGE), "this is not possible: filterCoeffInt[k] <  -(1 << CCALF_DYNAMIC_RANGE)");
    CHECK( filterCoeffInt[k] > (1 << CCALF_DYNAMIC_RANGE), "this is not possible: filterCoeffInt[k] >  (1 << CCALF_DYNAMIC_RANGE)");
  }

  // Refine quanitzation
  int modified       = 1;
  if (m_encCfg->getCCALFStrength() != 1.0)
  {
    modified = 0;
  }
#if JVET_AH0057_CCALF_COEFF_PRECISION
  double errRef =
    m_alfCovarianceFrameCcAlf[compID - 1][0].calcErrorForCcAlfCoeffs(filterCoeffInt, size, coeffPrec + 1);
#else
  double errRef =
    m_alfCovarianceFrameCcAlf[compID - 1][0].calcErrorForCcAlfCoeffs(filterCoeffInt, size, COEFF_SCALE_BITS + 1);
#endif
  while (modified)
  {
    modified = 0;
    for (int delta : { 1, -1 })
    {
      double errMin = MAX_DOUBLE;
      int    idxMin = -1;
      int minIndex = -1;

      for (int k = 0; k < size; k++)
      {
        int org_idx = -1;
        for (int i = 0; i < CCALF_CANDS_COEFF_NR * 2 - 1; i++)
        {
          if (forward_tab[i] == filterCoeffInt[k])
          {
            org_idx = i;
            break;
          }
        }
        CHECK( org_idx < 0, "this is wrong, does not find coeff from forward_tab");
        if ( (org_idx - delta < 0) || (org_idx - delta >= CCALF_CANDS_COEFF_NR * 2 - 1) )
        {
          continue;
        }

        filterCoeffInt[k] = forward_tab[org_idx - delta];
#if JVET_AH0057_CCALF_COEFF_PRECISION
        double error =
          m_alfCovarianceFrameCcAlf[compID - 1][0].calcErrorForCcAlfCoeffs(filterCoeffInt, size, coeffPrec + 1);
#else
        double error =
          m_alfCovarianceFrameCcAlf[compID - 1][0].calcErrorForCcAlfCoeffs(filterCoeffInt, size, COEFF_SCALE_BITS + 1);
#endif
        if( error < errMin )
        {
          errMin = error;
          idxMin = k;
          minIndex = org_idx;
        }
        filterCoeffInt[k] = forward_tab[org_idx];
      }
      if (errMin < errRef)
      {
        minIndex -= delta;
        CHECK( minIndex < 0, "this is wrong, index - delta < 0");
        CHECK( minIndex >= CCALF_CANDS_COEFF_NR * 2 - 1, "this is wrong, index - delta >= CCALF_CANDS_COEFF_NR * 2 - 1");
        filterCoeffInt[idxMin] = forward_tab[minIndex];
        modified++;
        errRef = errMin;
      }
    }
  }

  for (int k = 0; k < (size + 1); k++)
  {
    CHECK((filterCoeffInt[k] < -(1 << CCALF_DYNAMIC_RANGE)) || (filterCoeffInt[k] > (1 << CCALF_DYNAMIC_RANGE)), "Exceeded valid range for CC ALF coefficient");
    filterCoeff[filterIdx][k] = filterCoeffInt[k];
  }
}

void EncAdaptiveLoopFilter::determineControlIdcValues(CodingStructure &cs, const ComponentID compID, const PelBuf *buf,
                                                      const int ctuWidthC, const int ctuHeightC, const int picWidthC,
                                                      const int picHeightC, double **unfilteredDistortion,
                                                      uint64_t *trainingDistortion[MAX_NUM_CC_ALF_FILTERS],
                                                      uint64_t *lumaSwingGreaterThanThresholdCount,
                                                      uint64_t *chromaSampleCountNearMidPoint,
                                                      bool reuseTemporalFilterCoeff, uint8_t *trainingCovControl,
                                                      uint8_t *filterControl, uint64_t &curTotalDistortion,
                                                      double &curTotalRate, bool filterEnabled[MAX_NUM_CC_ALF_FILTERS],
                                                      uint8_t  mapFilterIdxToFilterIdc[MAX_NUM_CC_ALF_FILTERS + 1],
                                                      uint8_t &ccAlfFilterCount)
{
  bool curFilterEnabled[MAX_NUM_CC_ALF_FILTERS];
  std::fill_n(curFilterEnabled, MAX_NUM_CC_ALF_FILTERS, false);

#if MAX_NUM_CC_ALF_FILTERS>1
  FilterIdxCount filterIdxCount[MAX_NUM_CC_ALF_FILTERS];
  for (int i = 0; i < MAX_NUM_CC_ALF_FILTERS; i++)
  {
    filterIdxCount[i].count     = 0;
    filterIdxCount[i].filterIdx = i;
  }

  double prevRate = curTotalRate;
#endif

  TempCtx ctxInitial(m_ctxPool);
  TempCtx ctxBest(m_ctxPool);
  TempCtx ctxStart(m_ctxPool);
  ctxInitial = SubCtx(Ctx::CcAlfFilterControlFlag, m_CABACEstimator->getCtx());
  ctxBest    = SubCtx(Ctx::CcAlfFilterControlFlag, m_CABACEstimator->getCtx());

  int ctuIdx = 0;
  for (int yCtu = 0; yCtu < buf->height; yCtu += ctuHeightC)
  {
    for (int xCtu = 0; xCtu < buf->width; xCtu += ctuWidthC)
    {
      uint64_t ssd;
      double   rate;
      double   cost;

      uint64_t bestSSD       = MAX_UINT64;
      double   bestRate      = MAX_DOUBLE;
      double   bestCost      = MAX_DOUBLE;
      uint8_t  bestFilterIdc = 0;
      uint8_t  bestFilterIdx = 0;
      const uint32_t thresholdS = std::min<int>(buf->height - yCtu, ctuHeightC) << getComponentScaleY(COMPONENT_Cb, m_chromaFormat);
      const uint32_t numberOfChromaSamples = std::min<int>(buf->height - yCtu, ctuHeightC) * std::min<int>(buf->width - xCtu, ctuWidthC);
      const uint32_t thresholdC = (numberOfChromaSamples >> 2);

      m_CABACEstimator->getCtx() = ctxBest;
      ctxStart                   = SubCtx(Ctx::CcAlfFilterControlFlag, m_CABACEstimator->getCtx());

      for (int filterIdx = 0; filterIdx <= MAX_NUM_CC_ALF_FILTERS; filterIdx++)
      {
        uint8_t filterIdc = mapFilterIdxToFilterIdc[filterIdx];
        if (filterIdx < MAX_NUM_CC_ALF_FILTERS && !filterEnabled[filterIdx])
        {
          continue;
        }

        if (filterIdx == MAX_NUM_CC_ALF_FILTERS)
        {
          ssd = (uint64_t)unfilteredDistortion[compID][ctuIdx];   // restore saved distortion computation
        }
        else
        {
          ssd = trainingDistortion[filterIdx][ctuIdx];
        }
        m_CABACEstimator->getCtx() = ctxStart;
        m_CABACEstimator->resetBits();
        const Position lumaPos = Position({ xCtu << getComponentScaleX(compID, cs.pcv->chrFormat),
          yCtu << getComponentScaleY(compID, cs.pcv->chrFormat) });
        m_CABACEstimator->codeCcAlfFilterControlIdc(filterIdc, cs, compID, ctuIdx, filterControl, lumaPos,
                                                    ccAlfFilterCount);
        rate = FRAC_BITS_SCALE * m_CABACEstimator->getEstFracBits();
        cost = rate * m_lambda[compID] + ssd;

        bool limitationExceeded = false;
        if (m_limitCcAlf && filterIdx < MAX_NUM_CC_ALF_FILTERS)
        {
          limitationExceeded = limitationExceeded || (lumaSwingGreaterThanThresholdCount[ctuIdx] >= thresholdS);
          limitationExceeded = limitationExceeded || (chromaSampleCountNearMidPoint[ctuIdx] >= thresholdC);
        }
        if (cost < bestCost && !limitationExceeded)
        {
          bestCost      = cost;
          bestRate      = rate;
          bestSSD       = ssd;
          bestFilterIdc = filterIdc;
          bestFilterIdx = filterIdx;

          ctxBest = SubCtx(Ctx::CcAlfFilterControlFlag, m_CABACEstimator->getCtx());

          trainingCovControl[ctuIdx] = (filterIdx == MAX_NUM_CC_ALF_FILTERS) ? 0 : (filterIdx + 1);
          filterControl[ctuIdx]      = (filterIdx == MAX_NUM_CC_ALF_FILTERS) ? 0 : (filterIdx + 1);
        }
      }
      if (bestFilterIdc != 0)
      {
        curFilterEnabled[bestFilterIdx] = true;
#if MAX_NUM_CC_ALF_FILTERS>1
        filterIdxCount[bestFilterIdx].count++;
#endif
      }
      curTotalRate += bestRate;
      curTotalDistortion += bestSSD;
      ctuIdx++;
    }
  }

#if MAX_NUM_CC_ALF_FILTERS>1
  if (!reuseTemporalFilterCoeff)
  {
    std::copy_n(curFilterEnabled, MAX_NUM_CC_ALF_FILTERS, filterEnabled);

    std::stable_sort(filterIdxCount, filterIdxCount + MAX_NUM_CC_ALF_FILTERS, compareCounts);

    int filterIdc = 1;
    ccAlfFilterCount = 0;
    for ( FilterIdxCount &s : filterIdxCount )
    {
      const int filterIdx = s.filterIdx;
      if (filterEnabled[filterIdx])
      {
        mapFilterIdxToFilterIdc[filterIdx] = filterIdc;
        filterIdc++;
        ccAlfFilterCount++;
      }
    }

    curTotalRate = prevRate;
    m_CABACEstimator->getCtx() = ctxInitial;
    m_CABACEstimator->resetBits();
    int ctuIdx = 0;
    for (int y = 0; y < buf->height; y += ctuHeightC)
    {
      for (int x = 0; x < buf->width; x += ctuWidthC)
      {
        const int filterIdxPlus1 = filterControl[ctuIdx];

        const Position lumaPos = Position(
                                          { x << getComponentScaleX(compID, cs.pcv->chrFormat), y << getComponentScaleY(compID, cs.pcv->chrFormat) });

        m_CABACEstimator->codeCcAlfFilterControlIdc(filterIdxPlus1 == 0 ? 0
                                                    : mapFilterIdxToFilterIdc[filterIdxPlus1 - 1],
                                                    cs, compID, ctuIdx, filterControl, lumaPos, ccAlfFilterCount);

        ctuIdx++;
      }
    }
    curTotalRate += FRAC_BITS_SCALE*m_CABACEstimator->getEstFracBits();
  }
#endif

  // restore for next iteration
  m_CABACEstimator->getCtx() = ctxInitial;
}

std::vector<int> EncAdaptiveLoopFilter::getAvailableCcAlfApsIds(CodingStructure& cs, ComponentID compID)
{
  APS** apss = cs.slice->getAlfAPSs();
  for (int i = m_encCfg->getALFAPSIDShift(); i < m_encCfg->getALFAPSIDShift() + m_encCfg->getMaxNumALFAPS(); i++)
  {
    apss[i] = m_apsMap->getPS(i);
  }

  std::vector<int> result;
  int              numApsIdsChecked = 0, curApsId = m_apsIdStart;
  if (curApsId < m_encCfg->getALFAPSIDShift() + m_encCfg->getMaxNumALFAPS())
  {
    while ((numApsIdsChecked < m_encCfg->getMaxNumALFAPS()) && !cs.slice->isIRAP()
           && (result.size() < m_encCfg->getMaxNumALFAPS()) && !cs.slice->getPendingRasInit())
    {
      APS* curAPS = apss[curApsId];
      if (curAPS && curAPS->getLayerId() == cs.slice->getPic()->layerId
          && curAPS->getTemporalId() <= cs.slice->getTLayer() && curAPS->getCcAlfAPSParam().newCcAlfFilter[compID - 1])
      {
        result.push_back(curApsId);
      }
      numApsIdsChecked++;
      curApsId++;
      if (curApsId >= m_encCfg->getALFAPSIDShift() + m_encCfg->getMaxNumALFAPS())
      {
        curApsId = m_encCfg->getALFAPSIDShift();
      }
    }
  }
  return result;
}

void EncAdaptiveLoopFilter::getFrameStatsCcalf(ComponentID compIdx, const int filterIdc)
{
  int ctuRsAddr = 0;

  // init Frame stats buffers
  for (int shape = 0; shape != m_filterShapesCcAlf[compIdx - 1].size(); shape++)
  {
    m_alfCovarianceFrameCcAlf[compIdx - 1][shape].reset();
  }

  for (int yPos = 0; yPos < m_picHeight; yPos += m_maxCUHeight)
  {
    for (int xPos = 0; xPos < m_picWidth; xPos += m_maxCUWidth)
    {
      if (m_trainingCovControl[ctuRsAddr] == filterIdc)
      {
        for (int shape = 0; shape != m_filterShapesCcAlf[compIdx - 1].size(); shape++)
        {
          m_alfCovarianceFrameCcAlf[compIdx - 1][shape] += m_alfCovarianceCcAlf[compIdx - 1][shape][ctuRsAddr];
        }
      }
      ctuRsAddr++;
    }
  }
}

void EncAdaptiveLoopFilter::deriveCcAlfFilter( CodingStructure& cs, ComponentID compID, const PelUnitBuf& orgYuv, const PelUnitBuf& tempDecYuvBuf, const PelUnitBuf& dstYuv )
{
  if (!cs.slice->getAlfEnabledFlag(COMPONENT_Y))
  {
    m_ccAlfFilterParam.ccAlfFilterEnabled[compID - 1] = false;
    return;
  }

  m_limitCcAlf = m_encCfg->getBaseQP() >= m_encCfg->getCCALFQpThreshold();
  if (m_limitCcAlf && cs.slice->getSliceQp() <= m_encCfg->getBaseQP() + 1)
  {
    m_ccAlfFilterParam.ccAlfFilterEnabled[compID - 1] = false;
    return;
  }

  uint8_t bestMapFilterIdxToFilterIdc[MAX_NUM_CC_ALF_FILTERS+1];
  const int scaleX               = getComponentScaleX(compID, cs.pcv->chrFormat);
  const int scaleY               = getComponentScaleY(compID, cs.pcv->chrFormat);
  const int ctuWidthC            = cs.pcv->maxCUWidth >> scaleX;
  const int ctuHeightC           = cs.pcv->maxCUHeight >> scaleY;
  const int picWidthC            = cs.pcv->lumaWidth >> scaleX;
  const int picHeightC           = cs.pcv->lumaHeight >> scaleY;
  const int maxTrainingIterCount = 15;

  if (m_limitCcAlf)
  {
    countLumaSwingGreaterThanThreshold(dstYuv.get(COMPONENT_Y).bufAt(0, 0), dstYuv.get(COMPONENT_Y).stride, dstYuv.get(COMPONENT_Y).height, dstYuv.get(COMPONENT_Y).width, cs.pcv->maxCUWidthLog2, cs.pcv->maxCUHeightLog2, m_lumaSwingGreaterThanThresholdCount, m_numCTUsInWidth);
  }
  if (m_limitCcAlf)
  {
    countChromaSampleValueNearMidPoint(dstYuv.get(compID).bufAt(0, 0), dstYuv.get(compID).stride, dstYuv.get(compID).height, dstYuv.get(compID).width, cs.pcv->maxCUWidthLog2 - scaleX, cs.pcv->maxCUHeightLog2 - scaleY, m_chromaSampleCountNearMidPoint, m_numCTUsInWidth);
  }

  for ( int filterIdx = 0; filterIdx <= MAX_NUM_CC_ALF_FILTERS; filterIdx++ )
  {
    if ( filterIdx < MAX_NUM_CC_ALF_FILTERS)
    {
      memset( m_bestFilterCoeffSet[filterIdx], 0, sizeof(m_bestFilterCoeffSet[filterIdx]) );
      bestMapFilterIdxToFilterIdc[filterIdx] = filterIdx + 1;
    }
    else
    {
      bestMapFilterIdxToFilterIdc[filterIdx] = 0;
    }
  }
  memset(m_bestFilterControl, 0, sizeof(uint8_t) * m_numCTUsInPic);
  int ccalfReuseApsId      = -1;
  m_reuseApsId[compID - 1] = -1;

  const TempCtx ctxStartCcAlfFilterControlFlag(m_ctxPool,
                                               SubCtx(Ctx::CcAlfFilterControlFlag, m_CABACEstimator->getCtx()));

  // compute cost of not filtering
  uint64_t unfilteredDistortion = 0;
  for (int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++)
  {
    unfilteredDistortion += (uint64_t) m_alfCovarianceCcAlf[compID - 1][0][ctbIdx].pixAcc;
  }

  setLambdaFactor(cs, (int) (getAvailableCcAlfApsIds(cs, compID).size()), m_lumaNewAps);
  double bestUnfilteredTotalCost = 1 * m_lambda[compID] * m_lambdaFactor + unfilteredDistortion;   // 1 bit is for gating flag

  bool             ccAlfFilterIdxEnabled[MAX_NUM_CC_ALF_FILTERS];
  AlfCoeff         ccAlfFilterCoeff[MAX_NUM_CC_ALF_FILTERS][MAX_NUM_CC_ALF_CHROMA_COEFF];
  uint8_t          ccAlfFilterCount             = MAX_NUM_CC_ALF_FILTERS;
#if JVET_AH0057_CCALF_COEFF_PRECISION
  int              ccAlfCoeffPrec = MIN_CCALF_PREC;
  int              bestCoeffPrec = MIN_CCALF_PREC;
#endif
  double bestFilteredTotalCost        = MAX_DOUBLE;
  bool   bestreuseTemporalFilterCoeff = false;
  std::vector<int> apsIds             = getAvailableCcAlfApsIds(cs, compID);

#if JVET_X0071_LONGER_CCALF
  for (int testFilterIdx = 0; testFilterIdx < ( apsIds.size() + MAX_NUM_CC_ALF_FILTERS ); testFilterIdx++)
#else
  for (int testFilterIdx = 0; testFilterIdx < ( apsIds.size() + 1 ); testFilterIdx++ )
#endif
  {
    bool referencingExistingAps   = (testFilterIdx < apsIds.size()) ? true : false;
    int maxNumberOfFiltersBeingTested = MAX_NUM_CC_ALF_FILTERS - (testFilterIdx - static_cast<int>(apsIds.size()));

    if (maxNumberOfFiltersBeingTested < 0)
    {
      maxNumberOfFiltersBeingTested = 1;
    }

    {
      // Instead of rewriting the control buffer for every training iteration just keep a mapping from filterIdx to filterIdc
      uint8_t mapFilterIdxToFilterIdc[MAX_NUM_CC_ALF_FILTERS + 1];
      for (int filterIdx = 0; filterIdx <= MAX_NUM_CC_ALF_FILTERS; filterIdx++)
      {
        if (filterIdx == MAX_NUM_CC_ALF_FILTERS)
        {
          mapFilterIdxToFilterIdc[filterIdx] = 0;
        }
        else
        {
          mapFilterIdxToFilterIdc[filterIdx] = filterIdx + 1;
        }
      }

      // initialize filters
#if JVET_AH0057_CCALF_COEFF_PRECISION
      ccAlfCoeffPrec = MIN_CCALF_PREC;
#endif
      for ( int filterIdx = 0; filterIdx < MAX_NUM_CC_ALF_FILTERS; filterIdx++ )
      {
        ccAlfFilterIdxEnabled[filterIdx] = false;
        memset(ccAlfFilterCoeff[filterIdx], 0, sizeof(ccAlfFilterCoeff[filterIdx]));
      }
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
      bool checkReuse = false;
#endif
      if ( referencingExistingAps )
      {
        maxNumberOfFiltersBeingTested =
          m_apsMap->getPS(apsIds[testFilterIdx])->getCcAlfAPSParam().ccAlfFilterCount[compID - 1];
        ccAlfFilterCount = maxNumberOfFiltersBeingTested;
        for (int filterIdx = 0; filterIdx < maxNumberOfFiltersBeingTested; filterIdx++)
        {
          ccAlfFilterIdxEnabled[filterIdx] = true;
          memcpy(ccAlfFilterCoeff[filterIdx], m_ccAlfFilterParam.ccAlfCoeff[compID - 1][filterIdx],
                 sizeof(ccAlfFilterCoeff[filterIdx]));
        }
        memcpy(ccAlfFilterCoeff, m_apsMap->getPS(apsIds[testFilterIdx])->getCcAlfAPSParam().ccAlfCoeff[compID - 1],
               sizeof(ccAlfFilterCoeff));
#if JVET_AH0057_CCALF_COEFF_PRECISION
        ccAlfCoeffPrec = m_apsMap->getPS(apsIds[testFilterIdx])->getCcAlfAPSParam().ccAlfCoeffPrec[compID - 1];
#endif
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
        if (!cs.slice->isIntra() && g_pictureControlInfo[apsIds[testFilterIdx]].ccalfTemporalLayer[compID] <= cs.slice->getTLayer())
        {
          checkReuse = true;
        }
#endif
      }
      else
      {
        for (int i = 0; i < maxNumberOfFiltersBeingTested; i++)
        {
          ccAlfFilterIdxEnabled[i] = true;
        }
        ccAlfFilterCount = maxNumberOfFiltersBeingTested;
      }

      // initialize
      int controlIdx = 0;
      const int columnSize = ( m_buf->width / maxNumberOfFiltersBeingTested);
      for (int y = 0; y < m_buf->height; y += ctuHeightC)
      {
        for (int x = 0; x < m_buf->width; x += ctuWidthC)
        {
          m_trainingCovControl[controlIdx] = ( x / columnSize ) + 1;
          controlIdx++;
        }
      }

#if JVET_AH0057_CCALF_COEFF_PRECISION
      const int coeffPrecNum = (m_encCfg->getUseCCALFPrecision() && (!referencingExistingAps)) ? MAX_NUM_CCALF_PREC : 1;
      for (int coeffPrecTest = MIN_CCALF_PREC; coeffPrecTest < coeffPrecNum + MIN_CCALF_PREC; coeffPrecTest++)
      {
#endif
      // compute cost of filtering
      int    trainingIterCount = 0;
      bool   keepTraining      = true;
      bool   improvement       = false;
      double prevTotalCost     = MAX_DOUBLE;
#if JVET_AH0057_CCALF_COEFF_PRECISION
      int coeffPrec = referencingExistingAps ? ccAlfCoeffPrec : coeffPrecTest;
#endif
      while (keepTraining)
      {
        improvement = false;
        for (int filterIdx = 0; filterIdx < maxNumberOfFiltersBeingTested; filterIdx++)
        {
          if (ccAlfFilterIdxEnabled[filterIdx])
          {
            if (!referencingExistingAps)
            {
              getFrameStatsCcalf(compID, filterIdx + 1);
#if JVET_AH0057_CCALF_COEFF_PRECISION
              deriveCcAlfFilterCoeff(compID, dstYuv, tempDecYuvBuf, ccAlfFilterCoeff, filterIdx, coeffPrec);
#else
              deriveCcAlfFilterCoeff(compID, dstYuv, tempDecYuvBuf, ccAlfFilterCoeff, filterIdx);
#endif
            }
            const int numCoeff  = m_filterShapesCcAlf[compID - 1][0].numCoeff - 1;
            int log2BlockWidth  = cs.pcv->maxCUWidthLog2 - scaleX;
            int log2BlockHeight = cs.pcv->maxCUHeightLog2 - scaleY;
            for (int y = 0; y < m_buf->height; y += (1 << log2BlockHeight))
            {
              for (int x = 0; x < m_buf->width; x += (1 << log2BlockWidth))
              {
                int ctuIdx = (y >> log2BlockHeight) * m_numCTUsInWidth + (x >> log2BlockWidth);
                m_trainingDistortion[filterIdx][ctuIdx] =
                  int(m_ctbDistortionUnfilter[compID][ctuIdx]
                      + m_alfCovarianceCcAlf[compID - 1][0][ctuIdx].calcErrorForCcAlfCoeffs(
                        ccAlfFilterCoeff[filterIdx], numCoeff, COEFF_SCALE_BITS + 1));
              }
            }
          }
        }

        m_CABACEstimator->getCtx() = ctxStartCcAlfFilterControlFlag;

        uint64_t curTotalDistortion = 0;
        double curTotalRate = 0;
        determineControlIdcValues(cs, compID, m_buf, ctuWidthC, ctuHeightC, picWidthC, picHeightC,
                                  m_ctbDistortionUnfilter, m_trainingDistortion,
                                  m_lumaSwingGreaterThanThresholdCount,
                                  m_chromaSampleCountNearMidPoint,
                                  (referencingExistingAps == true),
                                  m_trainingCovControl, m_filterControl, curTotalDistortion, curTotalRate,
                                  ccAlfFilterIdxEnabled, mapFilterIdxToFilterIdc, ccAlfFilterCount);

        // compute coefficient coding bit cost
        if (ccAlfFilterCount > 0)
        {
          if (referencingExistingAps)
          {
            curTotalRate += 1 + 3; // +1 for enable flag, +3 APS ID in slice header
          }
          else
          {
            curTotalRate += getCoeffRateCcAlf(ccAlfFilterCoeff, ccAlfFilterIdxEnabled, ccAlfFilterCount, compID) + 1
            + 9
#if JVET_AH0057_CCALF_COEFF_PRECISION
            + 2  
#endif
              ;   // +1 for the enable flag, +9 3-bit for APS ID in slice header, 5-bit for APS ID in APS, a 1-bit
            // new filter flags (ignore shared cost such as other new-filter flags/NALU header/RBSP
            // terminating bit/byte alignment bits)
          }

          double curTotalCost = curTotalRate * m_lambda[compID] * m_lambdaFactor + curTotalDistortion;

          if (curTotalCost < prevTotalCost)
          {
            prevTotalCost = curTotalCost;
            improvement = true;
          }

          if (curTotalCost < bestFilteredTotalCost)
          {
#if JVET_AH0057_CCALF_COEFF_PRECISION
            bestCoeffPrec = coeffPrec;
#endif
            bestFilteredTotalCost = curTotalCost;
            memcpy(m_bestFilterIdxEnabled, ccAlfFilterIdxEnabled, sizeof(ccAlfFilterIdxEnabled));
            memcpy(m_bestFilterCoeffSet, ccAlfFilterCoeff, sizeof(ccAlfFilterCoeff));
            memcpy(m_bestFilterControl, m_filterControl, sizeof(uint8_t) * m_numCTUsInPic);
            m_bestFilterCount = ccAlfFilterCount;
            ccalfReuseApsId = referencingExistingAps ? apsIds[testFilterIdx] : -1;
            memcpy(bestMapFilterIdxToFilterIdc, mapFilterIdxToFilterIdc, sizeof(mapFilterIdxToFilterIdc));
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
            cs.slice->setCcalfReuseFlag(compID, false);
#endif
          }
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
          if (checkReuse)
          {
            double reuseCost = 4 * m_lambda[compID];
            for (int ctuIdx = 0; ctuIdx < m_numCTUsInPic; ctuIdx++)
            {
              int filterControl = g_pictureControlInfo[apsIds[testFilterIdx]].bufCcalfFilter[compID][ctuIdx];
              m_filterControl[ctuIdx] = filterControl;
              if (filterControl == 0)
              {
                reuseCost += m_ctbDistortionUnfilter[compID][ctuIdx];
              }
              else
              {
                reuseCost += m_trainingDistortion[filterControl - 1][ctuIdx];
              }
            }
            if (reuseCost < prevTotalCost)
            {
              prevTotalCost = reuseCost;
              improvement = true;
            }
            if (reuseCost < bestFilteredTotalCost && (cs.picture->poc % 8 != 0 || m_reuseCondition))
            {
              bestFilteredTotalCost = reuseCost;
#if JVET_AH0057_CCALF_COEFF_PRECISION
              bestCoeffPrec = coeffPrec;
#endif
              memcpy(m_bestFilterIdxEnabled, ccAlfFilterIdxEnabled, sizeof(ccAlfFilterIdxEnabled));
              memcpy(m_bestFilterCoeffSet, ccAlfFilterCoeff, sizeof(ccAlfFilterCoeff));
              memcpy(m_bestFilterControl, m_filterControl, sizeof(uint8_t) * m_numCTUsInPic);
              m_bestFilterCount = ccAlfFilterCount;
              ccalfReuseApsId = apsIds[testFilterIdx];
              memcpy(bestMapFilterIdxToFilterIdc, mapFilterIdxToFilterIdc, sizeof(mapFilterIdxToFilterIdc));
              cs.slice->setCcalfReuseFlag(compID, true);
            }
          }
#endif
        }

        trainingIterCount++;
        if (!improvement || trainingIterCount > maxTrainingIterCount || referencingExistingAps)
        {
          keepTraining = false;
        }
      }
#if JVET_AH0057_CCALF_COEFF_PRECISION
      }
#endif
    }
  }

  if (bestUnfilteredTotalCost < bestFilteredTotalCost)
  {
    memset(m_bestFilterControl, 0, sizeof(uint8_t) * m_numCTUsInPic);
  }

  // save best coeff and control
  bool atleastOneBlockUndergoesFitlering = false;
  for (int controlIdx = 0; m_bestFilterCount > 0 && controlIdx < m_numCTUsInPic; controlIdx++)
  {
    if (m_bestFilterControl[controlIdx])
    {
      atleastOneBlockUndergoesFitlering = true;
      break;
    }
  }
  m_ccAlfFilterParam.numberValidComponents          = getNumberValidComponents(m_chromaFormat);
  m_ccAlfFilterParam.ccAlfFilterEnabled[compID - 1] = atleastOneBlockUndergoesFitlering;
  if (atleastOneBlockUndergoesFitlering)
  {
    // update the filter control indicators
    if (bestreuseTemporalFilterCoeff!=1)
    {
      AlfCoeff storedBestFilterCoeffSet[MAX_NUM_CC_ALF_FILTERS][MAX_NUM_CC_ALF_CHROMA_COEFF];
      for (int filterIdx=0; filterIdx<MAX_NUM_CC_ALF_FILTERS; filterIdx++)
      {
        memcpy(storedBestFilterCoeffSet[filterIdx], m_bestFilterCoeffSet[filterIdx], sizeof(m_bestFilterCoeffSet[filterIdx]));
      }
      memcpy(m_filterControl, m_bestFilterControl, sizeof(uint8_t) * m_numCTUsInPic);

      int filterCount = 0;
      for ( int filterIdx = 0; filterIdx < MAX_NUM_CC_ALF_FILTERS; filterIdx++ )
      {
        uint8_t curFilterIdc = bestMapFilterIdxToFilterIdc[filterIdx];
        if (m_bestFilterIdxEnabled[filterIdx])
        {
          for (int controlIdx = 0; controlIdx < m_numCTUsInPic; controlIdx++)
          {
            if (m_filterControl[controlIdx] == (filterIdx+1) )
            {
              m_bestFilterControl[controlIdx] = curFilterIdc;
            }
          }
          memcpy( m_bestFilterCoeffSet[curFilterIdc-1], storedBestFilterCoeffSet[filterIdx], sizeof(storedBestFilterCoeffSet[filterIdx]) );
          filterCount++;
        }
        m_bestFilterIdxEnabled[filterIdx] = ( filterIdx < m_bestFilterCount ) ? true : false;
      }
      CHECK( filterCount != m_bestFilterCount, "Number of filters enabled did not match the filter count");
    }

    m_ccAlfFilterParam.ccAlfFilterCount[compID - 1] = m_bestFilterCount;
#if JVET_AH0057_CCALF_COEFF_PRECISION
    m_ccAlfFilterParam.ccAlfCoeffPrec[compID - 1] = bestCoeffPrec;
#endif
    // cleanup before copying
    memset(m_ccAlfFilterControl[compID - 1], 0, sizeof(uint8_t) * m_numCTUsInPic);
    for ( int filterIdx = 0; filterIdx < MAX_NUM_CC_ALF_FILTERS; filterIdx++ )
    {
      memset(m_ccAlfFilterParam.ccAlfCoeff[compID - 1][filterIdx], 0,
             sizeof(m_ccAlfFilterParam.ccAlfCoeff[compID - 1][filterIdx]));
    }
    memset(m_ccAlfFilterParam.ccAlfFilterIdxEnabled[compID - 1], false,
           sizeof(m_ccAlfFilterParam.ccAlfFilterIdxEnabled[compID - 1]));
    for ( int filterIdx = 0; filterIdx < m_bestFilterCount; filterIdx++ )
    {
      m_ccAlfFilterParam.ccAlfFilterIdxEnabled[compID - 1][filterIdx] = m_bestFilterIdxEnabled[filterIdx];
      memcpy(m_ccAlfFilterParam.ccAlfCoeff[compID - 1][filterIdx], m_bestFilterCoeffSet[filterIdx],
             sizeof(m_bestFilterCoeffSet[filterIdx]));
    }
    memcpy(m_ccAlfFilterControl[compID - 1], m_bestFilterControl, sizeof(uint8_t) * m_numCTUsInPic);

    if ( ccalfReuseApsId >= 0 )
    {
      m_reuseApsId[compID - 1] = ccalfReuseApsId;
      if (compID == COMPONENT_Cb)
      {
        cs.slice->setCcAlfCbApsId(ccalfReuseApsId);
      }
      else
      {
        cs.slice->setCcAlfCrApsId(ccalfReuseApsId);
      }
    }
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
    if (!cs.slice->getCcalfReuseFlag(compID))
    {
      int apsID = compID == COMPONENT_Cb ? cs.slice->getCcAlfCbApsId() : cs.slice->getCcAlfCrApsId();
      {
        memcpy(g_pictureControlInfo[apsID].bufCcalfFilter[compID].data(), m_ccAlfFilterControl[compID - 1], sizeof(uint8_t) * m_numCTUsInPic);
        g_pictureControlInfo[apsID].ccalfTemporalLayer[compID] = cs.slice->getTLayer();
      }
    }
#endif
  }
}

void EncAdaptiveLoopFilter::deriveStatsForCcAlfFiltering(const PelUnitBuf& orgYuv, const PelUnitBuf& recYuv,
                                                         const int compIdx, const int maskStride, CodingStructure& cs)
{
  // init CTU stats buffers
  for( int shape = 0; shape != m_filterShapesCcAlf[compIdx-1].size(); shape++ )
  {
    for (int ctuIdx = 0; ctuIdx < m_numCTUsInPic; ctuIdx++)
    {
      m_alfCovarianceCcAlf[compIdx - 1][shape][ctuIdx].reset();
    }
  }

  // init Frame stats buffers
  for (int shape = 0; shape != m_filterShapesCcAlf[compIdx - 1].size(); shape++)
  {
    m_alfCovarianceFrameCcAlf[compIdx - 1][shape].reset();
  }

#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
  PelUnitBuf recBeforeDbfYuv = m_tempBufBeforeDb.getBuf( cs.area );
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
  PelUnitBuf resiYuv = m_tempBufResi.getBuf( cs.area );
#endif

  int                  ctuRsAddr = 0;
  const PreCalcValues &pcv       = *cs.pcv;
  bool                 clipTop = false, clipBottom = false, clipLeft = false, clipRight = false;
  int                  numHorVirBndry = 0, numVerVirBndry = 0;
  int                  horVirBndryPos[] = { 0, 0, 0 };
  int                  verVirBndryPos[] = { 0, 0, 0 };

  for (int yPos = 0; yPos < m_picHeight; yPos += m_maxCUHeight)
  {
    for (int xPos = 0; xPos < m_picWidth; xPos += m_maxCUWidth)
    {
      const int width             = (xPos + m_maxCUWidth > m_picWidth) ? (m_picWidth - xPos) : m_maxCUWidth;
      const int height            = (yPos + m_maxCUHeight > m_picHeight) ? (m_picHeight - yPos) : m_maxCUHeight;
      int       rasterSliceAlfPad = 0;
      if (isCrossedByVirtualBoundaries(cs, xPos, yPos, width, height, clipTop, clipBottom, clipLeft, clipRight,
                                       numHorVirBndry, numVerVirBndry, horVirBndryPos, verVirBndryPos,
                                       rasterSliceAlfPad))
      {
        int yStart = yPos;
        for (int i = 0; i <= numHorVirBndry; i++)
        {
          const int  yEnd   = i == numHorVirBndry ? yPos + height : horVirBndryPos[i];
          const int  h      = yEnd - yStart;
          const bool clipT  = (i == 0 && clipTop) || (i > 0) || (yStart == 0);
          const bool clipB  = (i == numHorVirBndry && clipBottom) || (i < numHorVirBndry) || (yEnd == pcv.lumaHeight);
          int        xStart = xPos;
          for (int j = 0; j <= numVerVirBndry; j++)
          {
            const int  xEnd   = j == numVerVirBndry ? xPos + width : verVirBndryPos[j];
            const int  w      = xEnd - xStart;
            const bool clipL  = (j == 0 && clipLeft) || (j > 0) || (xStart == 0);
            const bool clipR  = (j == numVerVirBndry && clipRight) || (j < numVerVirBndry) || (xEnd == pcv.lumaWidth);
            const int  wBuf   = w + (clipL ? 0 : MAX_ALF_PADDING_SIZE) + (clipR ? 0 : MAX_ALF_PADDING_SIZE);
            const int  hBuf   = h + (clipT ? 0 : MAX_ALF_PADDING_SIZE) + (clipB ? 0 : MAX_ALF_PADDING_SIZE);
            PelUnitBuf recBuf = m_tempBuf2.subBuf(UnitArea(cs.area.chromaFormat, Area(0, 0, wBuf, hBuf)));
            recBuf.copyFrom(recYuv.subBuf(
              UnitArea(cs.area.chromaFormat, Area(xStart - (clipL ? 0 : MAX_ALF_PADDING_SIZE),
                                                  yStart - (clipT ? 0 : MAX_ALF_PADDING_SIZE), wBuf, hBuf))));
            // pad top-left unavailable samples for raster slice
            if (xStart == xPos && yStart == yPos && (rasterSliceAlfPad & 1))
            {
              recBuf.padBorderPel(MAX_ALF_PADDING_SIZE, 1);
            }

            // pad bottom-right unavailable samples for raster slice
            if (xEnd == xPos + width && yEnd == yPos + height && (rasterSliceAlfPad & 2))
            {
              recBuf.padBorderPel(MAX_ALF_PADDING_SIZE, 2);
            }
#if JVET_AA0095_ALF_MIRRORED_PADDING
            recBuf.mirrorBorderPel(MAX_ALF_PADDING_SIZE);
#else
            recBuf.extendBorderPel(MAX_ALF_PADDING_SIZE);
#endif
            recBuf = recBuf.subBuf(UnitArea(
              cs.area.chromaFormat, Area(clipL ? 0 : MAX_ALF_PADDING_SIZE, clipT ? 0 : MAX_ALF_PADDING_SIZE, w, h)));
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
            PaddingInfo pDbf( true, xStart, xPos, xEnd, yStart, yPos, yEnd, wBuf, hBuf, rasterSliceAlfPad, width, height, clipL, clipR, clipT, clipB );
            PelUnitBuf dbfBuf = padSubBuf(cs, m_tempBufBeforeDb, m_tempBufBeforeDb2, m_chromaFormat, pDbf, false);
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
            PaddingInfo pResi( true, xStart, xPos, xEnd, yStart, yPos, yEnd, wBuf, hBuf, rasterSliceAlfPad, width, height, clipL, clipR, clipT, clipB );
            PelUnitBuf resiBuf = padSubBuf(cs, m_tempBufResi, m_tempBufResi2, ChromaFormat::_400, pResi, false);
#endif

            const UnitArea area(m_chromaFormat, Area(0, 0, w, h));
            const UnitArea areaDst(m_chromaFormat, Area(xStart, yStart, w, h));

            const ComponentID compID = ComponentID(compIdx);

            for (int shape = 0; shape != m_filterShapesCcAlf[compIdx - 1].size(); shape++)
            {
              getBlkStatsCcAlf(m_alfCovarianceCcAlf[compIdx - 1][0][ctuRsAddr], m_filterShapesCcAlf[compIdx - 1][shape],
                               orgYuv, recBuf, areaDst, area, compID, yPos
#if JVET_AI0166_CCALF_CHROMA_SAO_INPUT || JVET_AI0084_ALF_RESIDUALS_SCALING
                              , cs.getRecoBuf()
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
                              , dbfBuf
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
                              , resiBuf
#endif
                              );
              m_alfCovarianceFrameCcAlf[compIdx - 1][shape] += m_alfCovarianceCcAlf[compIdx - 1][shape][ctuRsAddr];
            }

            xStart = xEnd;
          }

          yStart = yEnd;
        }
      }
      else
      {
        const UnitArea area(m_chromaFormat, Area(xPos, yPos, width, height));

        const ComponentID compID = ComponentID(compIdx);

        for (int shape = 0; shape != m_filterShapesCcAlf[compIdx - 1].size(); shape++)
        {
          getBlkStatsCcAlf(m_alfCovarianceCcAlf[compIdx - 1][0][ctuRsAddr], m_filterShapesCcAlf[compIdx - 1][shape],
                           orgYuv, recYuv, area, area, compID, yPos
#if JVET_AI0166_CCALF_CHROMA_SAO_INPUT || JVET_AI0084_ALF_RESIDUALS_SCALING
                           , cs.getRecoBuf()
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
                           , recBeforeDbfYuv
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
                           , resiYuv
#endif
                          );
          m_alfCovarianceFrameCcAlf[compIdx - 1][shape] += m_alfCovarianceCcAlf[compIdx - 1][shape][ctuRsAddr];
        }
      }
      ctuRsAddr++;
    }
  }
}

void EncAdaptiveLoopFilter::getBlkStatsCcAlf(AlfCovariance &alfCovariance, const AlfFilterShape &shape,
                                             const PelUnitBuf &orgYuv, const PelUnitBuf &recYuv,
                                             const UnitArea &areaDst, const UnitArea &area, const ComponentID compID,
                                             const int yPos
#if JVET_AI0166_CCALF_CHROMA_SAO_INPUT || JVET_AI0084_ALF_RESIDUALS_SCALING
                                             , const PelUnitBuf &recYuvAflterAlf
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
                                             , const PelUnitBuf& recCrossChroma
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
                                             , const PelUnitBuf& resiYuv
#endif
                                            )
{
  const int numberOfComponents = getNumberValidComponents( m_chromaFormat );
  const CompArea &compArea           = areaDst.block(compID);
  ptrdiff_t       recStride[MAX_NUM_COMPONENT];
  const Pel* rec[MAX_NUM_COMPONENT];
  for ( int cIdx = 0; cIdx < numberOfComponents; cIdx++ )
  {
    recStride[cIdx] = recYuv.get(ComponentID(cIdx)).stride;
    rec[cIdx] = recYuv.get(ComponentID(cIdx)).bufAt(isLuma(ComponentID(cIdx)) ? area.lumaPos() : area.chromaPos());
  }
#if JVET_AI0166_CCALF_CHROMA_SAO_INPUT || JVET_AI0084_ALF_RESIDUALS_SCALING
  const Pel* recAfterAlf       = recYuvAflterAlf.get(compID).bufAt(compArea);
  ptrdiff_t  recAfterAlfStride = recYuvAflterAlf.get(compID).stride;
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
  ComponentID crossChromaCompId = compID == COMPONENT_Cb ? COMPONENT_Cr : COMPONENT_Cb;
  ptrdiff_t crossChromaStride = recCrossChroma.get( crossChromaCompId ).stride;
  const Pel* crossChromaPtr = recCrossChroma.get( crossChromaCompId ).bufAt( compArea );
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
  const ptrdiff_t resiStride = resiYuv.get( COMPONENT_Y ).stride;
  const Pel* resiPtr = resiYuv.get( COMPONENT_Y ).bufAt( area.lumaPos() );
#endif

  ptrdiff_t  orgStride = orgYuv.get(compID).stride;
  const Pel *org       = orgYuv.get(compID).bufAt(compArea);

  const ptrdiff_t orgLumaStride = orgYuv.get(COMPONENT_Y).stride;
  const Pel      *orgLuma       = orgYuv.get(COMPONENT_Y).bufAt(areaDst.block(COMPONENT_Y));
#if !ALF_IMPROVEMENT
  int vbCTUHeight = m_alfVBLumaCTUHeight;
  int vbPos       = m_alfVBLumaPos;
  if ((yPos + m_maxCUHeight) >= m_picHeight)
  {
    vbPos = m_picHeight;
  }
#endif
  Pel ELocal[MAX_NUM_CC_ALF_CHROMA_COEFF][1];
#if JVET_AF0177_ALF_COV_FLOAT
  const float strength = m_encCfg->getCCALFStrengthTarget();
  const float invStrength = strength != 0.0f ? 1.0f / strength : 0.0f;
#else
  const double strength    = m_encCfg->getCCALFStrengthTarget();
  const double invStrength = strength != 0.0 ? 1.0 / strength : 0.0;
#endif

  for (int i = 0; i < compArea.height; i++)
  {
    const int iY = i << getComponentScaleY(compID, m_chromaFormat);
#if ALF_IMPROVEMENT
    for (int j = 0; j < compArea.width; j++)
#else
    const int  vbDistance  = (iY % vbCTUHeight) - vbPos;
    const bool skipThisRow = getComponentScaleY(compID, m_chromaFormat) == 0 && (vbDistance == 0 || vbDistance == 1);
    for (int j = 0; j < compArea.width && (!skipThisRow); j++)
#endif
    {
      const int jY = j << getComponentScaleX(compID, m_chromaFormat);

      std::memset(ELocal, 0, sizeof(ELocal));

      calcCovarianceCcAlf(ELocal, rec[COMPONENT_Y] + jY, recStride[COMPONENT_Y], shape
#if !ALF_IMPROVEMENT
        , vbDistance
#endif
#if JVET_AI0166_CCALF_CHROMA_SAO_INPUT || JVET_AI0084_ALF_RESIDUALS_SCALING
        , rec[compID] + j, recStride[compID]
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
        , crossChromaPtr + j, crossChromaStride
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
        , resiPtr + jY, resiStride
#endif
      );

      const Pel *lumaPtr = orgLuma + iY * orgLumaStride + jY;
#if JVET_AF0177_ALF_COV_FLOAT
      const float weight = m_alfWSSD ? (float)m_lumaLevelToWeightPLUT[*lumaPtr] : 1.0f;
      float e[MAX_NUM_CC_ALF_CHROMA_COEFF];
#else
      const double weight = m_alfWSSD ? m_lumaLevelToWeightPLUT[*lumaPtr] : 1.0;
      double e[MAX_NUM_CC_ALF_CHROMA_COEFF];
#endif
#if JVET_AI0166_CCALF_CHROMA_SAO_INPUT || JVET_AI0084_ALF_RESIDUALS_SCALING
#if JVET_AF0177_ALF_COV_FLOAT
      const float yLocal = (float)(org[j] - recAfterAlf[j]);
#else
      const double yLocal = org[j] - recAfterAlf[j];
#endif
#else
#if JVET_AF0177_ALF_COV_FLOAT
      const float yLocal = (float)(org[j] - rec[compID][j]);
#else
      const double yLocal = org[j] - rec[compID][j];
#endif
#endif      

      for (int k = 0; k < shape.numCoeff - 1; k++)
      {
        e[k] = invStrength * ELocal[k][0];
      }

      float* oy = alfCovariance.data.data();
      float* oe = oy + alfCovariance.numCoeff;      
      for (int k = 0; k < (shape.numCoeff - 1); k++)
      {
#if JVET_AF0177_ALF_COV_FLOAT
        const float we = weight * e[k];
#else
        const double we = weight * e[k];
#endif
        for (int l = 0; l <= k; l++)
        {
          (*oe) += we * e[l];
          oe++;
        }
        (*oy) += we * yLocal;
        oy++;
      }
      alfCovariance.pixAcc += weight * yLocal * yLocal;
    }
    org += orgStride;
#if JVET_AI0166_CCALF_CHROMA_SAO_INPUT || JVET_AI0084_ALF_RESIDUALS_SCALING
    recAfterAlf += recAfterAlfStride;
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
    crossChromaPtr += crossChromaStride;
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
    resiPtr += resiStride << getComponentScaleY( compID , m_chromaFormat );
#endif
    for (int srcCIdx = 0; srcCIdx < numberOfComponents; srcCIdx++)
    {
      ComponentID srcCompID = ComponentID(srcCIdx);
      if (toChannelType(srcCompID) == toChannelType(compID))
      {
        rec[srcCIdx] += recStride[srcCIdx];
      }
      else
      {
        if (isLuma(compID))
        {
          rec[srcCIdx] += (recStride[srcCIdx] >> getComponentScaleY(srcCompID, m_chromaFormat));
        }
        else
        {
          rec[srcCIdx] += (recStride[srcCIdx] << getComponentScaleY(compID, m_chromaFormat));
        }
      }
    }
  }
}

void EncAdaptiveLoopFilter::calcCovarianceCcAlf(Pel ELocal[MAX_NUM_CC_ALF_CHROMA_COEFF][1], const Pel *rec, const ptrdiff_t stride, const AlfFilterShape &shape
#if !ALF_IMPROVEMENT
  , int vbDistance
#endif
#if JVET_AI0166_CCALF_CHROMA_SAO_INPUT || JVET_AI0084_ALF_RESIDUALS_SCALING
  , const Pel* recSAO, ptrdiff_t saoStride
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
  , const Pel* crossChromaPtr, ptrdiff_t crossChromaStride
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
  , const Pel* resiPtr, ptrdiff_t resiStride
#endif
)
{
  CHECK(shape.filterType != CC_ALF, "Bad CC ALF shape");

  const Pel *recYM1 = rec - 1 * stride;
  const Pel *recY0  = rec;
  const Pel *recYP1 = rec + 1 * stride;
  const Pel *recYP2 = rec + 2 * stride;
#if JVET_X0071_LONGER_CCALF
  const Pel* recYM2 = rec - 2 * stride;
  const Pel* recYM3 = rec - 3 * stride;
  const Pel* recYP3 = rec + 3 * stride;
  const Pel* recYM4 = rec - 4 * stride;
  const Pel* recYP4 = rec + 4 * stride;
#endif
#if !ALF_IMPROVEMENT
  if (vbDistance == -2 || vbDistance == +1)
  {
    recYP2 = recYP1;
  }
  else if (vbDistance == -1 || vbDistance == 0)
  {
    recYM1 = recY0;
    recYP2 = recYP1 = recY0;
  }
#endif
  for (int b = 0; b < 1; b++)
  {
    const Pel centerValue = recY0[+0];
#if JVET_AI0166_CCALF_CHROMA_SAO_INPUT
    const Pel centerValueSAO = recSAO[+0];
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
    const Pel centerValueCrossChromaDou = crossChromaPtr[+0] << 1;
#endif
#if JVET_X0071_LONGER_CCALF
    ELocal[0][b] += recYM4[+0] - centerValue;
    ELocal[1][b] += recYM3[+0] - centerValue;
    ELocal[2][b] += recYM2[+0] - centerValue;
    ELocal[3][b] += recYM1[+0] - centerValue;

    ELocal[4][b] += recY0[-4] - centerValue;
    ELocal[5][b] += recY0[-3] - centerValue;
    ELocal[6][b] += recY0[-2] - centerValue;
    ELocal[7][b] += recY0[-1] - centerValue;
    ELocal[8][b] += recY0[+1] - centerValue;
    ELocal[9][b] += recY0[+2] - centerValue;
    ELocal[10][b] += recY0[+3] - centerValue;
    ELocal[11][b] += recY0[+4] - centerValue;

    ELocal[12][b] += recYP1[-4] - centerValue;
    ELocal[13][b] += recYP1[-3] - centerValue;
    ELocal[14][b] += recYP1[-2] - centerValue;
    ELocal[15][b] += recYP1[-1] - centerValue;
    ELocal[16][b] += recYP1[+0] - centerValue;
    ELocal[17][b] += recYP1[+1] - centerValue;
    ELocal[18][b] += recYP1[+2] - centerValue;
    ELocal[19][b] += recYP1[+3] - centerValue;
    ELocal[20][b] += recYP1[+4] - centerValue;

    ELocal[21][b] += recYP2[+0] - centerValue;
    ELocal[22][b] += recYP3[+0] - centerValue;
    ELocal[23][b] += recYP4[+0] - centerValue;

#if JVET_AI0166_CCALF_CHROMA_SAO_INPUT
    ELocal[24][b] += (recSAO[-1 * saoStride + 0] - centerValueSAO);
    ELocal[25][b] += (recSAO[+0 * saoStride - 1] - centerValueSAO);
    ELocal[26][b] += (recSAO[+0 * saoStride + 1] - centerValueSAO);
    ELocal[27][b] += (recSAO[+1 * saoStride + 0] - centerValueSAO);
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
    ELocal[28][b] += (crossChromaPtr[-2 * crossChromaStride + 0] + crossChromaPtr[+2 * crossChromaStride + 0] - centerValueCrossChromaDou );
    ELocal[29][b] += (crossChromaPtr[-1 * crossChromaStride + 0] + crossChromaPtr[+1 * crossChromaStride + 0] - centerValueCrossChromaDou );
    ELocal[30][b] += (crossChromaPtr[+0 * crossChromaStride - 2] + crossChromaPtr[+0 * crossChromaStride + 2] - centerValueCrossChromaDou );
    ELocal[31][b] += (crossChromaPtr[+0 * crossChromaStride - 1] + crossChromaPtr[+0 * crossChromaStride + 1] - centerValueCrossChromaDou );
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
    ELocal[32][b] += ( resiPtr[-1 * resiStride + 0] );
    ELocal[33][b] += ( resiPtr[+1 * resiStride + 0] );
    ELocal[34][b] += ( resiPtr[+0 * resiStride - 1] );
    ELocal[35][b] += ( resiPtr[+0 * resiStride + 1] );
#endif
#else
    ELocal[0][b] += recYM1[+0] - centerValue;
    ELocal[1][b] += recY0[-1] - centerValue;
    ELocal[2][b] += recY0[+1] - centerValue;
    ELocal[3][b] += recYP1[-1] - centerValue;
    ELocal[4][b] += recYP1[+0] - centerValue;
    ELocal[5][b] += recYP1[+1] - centerValue;
    ELocal[6][b] += recYP2[+0] - centerValue;
#endif
  }
}

void EncAdaptiveLoopFilter::countLumaSwingGreaterThanThreshold(const Pel *luma, ptrdiff_t lumaStride, int height,
                                                               int width, int log2BlockWidth, int log2BlockHeight,
                                                               uint64_t *lumaSwingGreaterThanThresholdCount,
                                                               int       lumaCountStride)
{
  const int lumaBitDepth = m_inputBitDepth[ChannelType::LUMA];
  const int threshold    = (1 << (m_inputBitDepth[ChannelType::LUMA] - 2)) - 1;

  // 3x4 Diamond
#if JVET_X0071_LONGER_CCALF
  int xSupport[] = {  0,  0,  0,  0, -4, -3, -2, -1, 0, +1, +2, +3, +4, -4, -3, -2, -1,  0, +1, +2, +3, +4,  0,  0,  0 };
  int ySupport[] = { -4, -3, -2, -1,  0,  0,  0,  0, 0,  0,  0,  0,  0, +1, +1, +1, +1, +1, +1, +1, +1, +1, +2, +3, +4 };
#else
  int xSupport[] = {  0, -1, 0, 1, -1, 0, 1, 0 };
  int ySupport[] = { -1,  0, 0, 0,  1, 1, 1, 2 };
#endif

  for (int y = 0; y < height; y += (1 << log2BlockHeight))
  {
    for (int x = 0; x < width; x += (1 << log2BlockWidth))
    {
      lumaSwingGreaterThanThresholdCount[(y >> log2BlockHeight) * lumaCountStride + (x >> log2BlockWidth)] = 0;

      for (int yOff = 0; yOff < (1 << log2BlockHeight); yOff++)
      {
        for (int xOff = 0; xOff < (1 << log2BlockWidth); xOff++)
        {
#if JVET_X0071_LONGER_CCALF
          if ((y + yOff) >= (height - 4) || (x + xOff) >= (width - 4) || (y + yOff) < 4 || (x + xOff) < 4) // only consider samples that are fully supported by picture
#else
          if ((y + yOff) >= (height - 2) || (x + xOff) >= (width - 1) || (y + yOff) < 1 || (x + xOff) < 1) // only consider samples that are fully supported by picture
#endif
          {
            continue;
          }

          int minVal = ((1 << lumaBitDepth) - 1);
          int maxVal = 0;
#if JVET_X0071_LONGER_CCALF
          for (int i = 0; i < 25; i++)
#else
          for (int i = 0; i < 8; i++)
#endif
          {
            Pel p = luma[(yOff + ySupport[i]) * lumaStride + x + xOff + xSupport[i]];

            if ( p < minVal )
            {
              minVal = p;
            }
            if ( p > maxVal )
            {
              maxVal = p;
            }
          }

          if ((maxVal - minVal) > threshold)
          {
            lumaSwingGreaterThanThresholdCount[(y >> log2BlockHeight) * lumaCountStride + (x >> log2BlockWidth)]++;
          }
        }
      }
    }
    luma += (lumaStride << log2BlockHeight);
  }
}

void EncAdaptiveLoopFilter::countChromaSampleValueNearMidPoint(const Pel *chroma, ptrdiff_t chromaStride, int height,
                                                               int width, int log2BlockWidth, int log2BlockHeight,
                                                               uint64_t *chromaSampleCountNearMidPoint,
                                                               int       chromaSampleCountNearMidPointStride)
{
  const int midPoint  = (1 << m_inputBitDepth[ChannelType::CHROMA]) >> 1;
  const int threshold = 16;

  for (int y = 0; y < height; y += (1 << log2BlockHeight))
  {
    for (int x = 0; x < width; x += (1 << log2BlockWidth))
    {
      chromaSampleCountNearMidPoint[(y >> log2BlockHeight)* chromaSampleCountNearMidPointStride + (x >> log2BlockWidth)] = 0;

      for (int yOff = 0; yOff < (1 << log2BlockHeight); yOff++)
      {
        for (int xOff = 0; xOff < (1 << log2BlockWidth); xOff++)
        {
          if ((y + yOff) >= height || (x + xOff) >= width)
          {
            continue;
          }

          int distanceToMidPoint = abs(chroma[yOff * chromaStride + x + xOff] - midPoint);
          if (distanceToMidPoint < threshold)
          {
            chromaSampleCountNearMidPoint[(y >> log2BlockHeight)* chromaSampleCountNearMidPointStride + (x >> log2BlockWidth)]++;
          }
        }
      }
    }
    chroma += (chromaStride << log2BlockHeight);
  }
}
#if JVET_AK0121_LOOPFILTERS_OFFSET_REFINEMENT
bool EncAdaptiveLoopFilter::calcOffsetRefinementOnOff(CodingStructure& cs, PelUnitBuf& src0, PelUnitBuf& src1, PelUnitBuf& src2, int& refineIdx )
{
  const PreCalcValues& pcv = *cs.pcv;

  PelUnitBuf org = cs.getTrueOrgBuf();

  double dist0 = 0.0, dist1 = 0.0, dist2 = 0.0;

  for (int yPos = 0; yPos < pcv.lumaHeight; yPos += pcv.maxCUHeight)
  {
    for (int xPos = 0; xPos < pcv.lumaWidth; xPos += pcv.maxCUWidth)
    {
      const int width = (xPos + pcv.maxCUWidth > pcv.lumaWidth) ? (pcv.lumaWidth - xPos) : pcv.maxCUWidth;
      const int height = (yPos + pcv.maxCUHeight > pcv.lumaHeight) ? (pcv.lumaHeight - yPos) : pcv.maxCUHeight;

      Area blk(xPos, yPos, width, height);

      const ptrdiff_t src0Stride = src0.get(COMPONENT_Y).stride;
      const ptrdiff_t src1Stride = src1.get(COMPONENT_Y).stride;
      const ptrdiff_t src2Stride = src2.get(COMPONENT_Y).stride;

      const ptrdiff_t orgStride = org.get(COMPONENT_Y).stride;

      Pel* src0Ptr = src0.get(COMPONENT_Y).buf + blk.y * src0Stride + blk.x;
      Pel* src1Ptr = src1.get(COMPONENT_Y).buf + blk.y * src1Stride + blk.x;
      Pel* src2Ptr = src2.get(COMPONENT_Y).buf + blk.y * src2Stride + blk.x;

      Pel* orgPtr = org.get(COMPONENT_Y).buf + blk.y * orgStride + blk.x;

      for(int y = 0; y < blk.height; y++)
      {
        for(int x = 0; x < blk.width; x++)
        {
          int diff0 = orgPtr[x] - src0Ptr[x];
          int diff1 = orgPtr[x] - src1Ptr[x];
          int diff2 = orgPtr[x] - src2Ptr[x];

          dist0 += diff0 * diff0;
          dist1 += diff1 * diff1;
          dist2 += diff2 * diff2;
        }
        src0Ptr += src0Stride;
        src1Ptr += src1Stride;
        src2Ptr += src2Stride;
        orgPtr += orgStride;
      }
    }
  }

  //src0 = disable, src1 = enable index 0, src2 = enable index 1

  double lambda = cs.slice->getLambdas()[COMPONENT_Y];
  dist0 += 1 * lambda;
  dist1 += 2 * lambda;
  dist2 += 2 * lambda;
  refineIdx = dist1 <= dist2 ? 0 : 1;
  double distMinEnable = refineIdx == 0 ? dist1 : dist2;
  bool enableOffsetRefinement = distMinEnable < dist0 ? true : false;

  return enableOffsetRefinement;
}
#endif
#if JVET_AI0084_ALF_RESIDUALS_SCALING
int getEstVlcRate( const SPS* sps, ScaleAlf& curScaleAlfParam, int nbCorrMax )
{
  int rate = 0;

  if ( !curScaleAlfParam.initDone ) 
  {
    // this aps is not used in this slice
    if ( sps->getAlfScalePrevEnabled() )
    {
      rate++;
    }
    else
    {
      rate++;  // groupShift = 0
      rate++;  // curScaleAlfParam.groupIdxCorr[0] = 0
    }
    return rate;
  }

  if ( sps->getAlfScalePrevEnabled() )
  {
    bool  usePrev = curScaleAlfParam.usePrev;
    rate++;
    if ( usePrev )
    {
      return rate;
    }
  }

  rate += curScaleAlfParam.groupShift + 1;  //  READ_UVLC(uiCode, "alf_scale_group_shift");

  int nbGroup = 1 << curScaleAlfParam.groupShift;

  for (int g = 0; g < nbGroup; g++)
  {
    rate += 1;  // READ_FLAG(uiCode, "alf_scale_group_idx_corr");

    if ( curScaleAlfParam.groupIdxCorr[g] && nbCorrMax > 2 ) 
    {
      rate += ceilLog2(nbCorrMax - 1);
    }
  }

  return rate;
}

int getEstVlcRate( Slice& slice )
{
  int rate = 0;
  const int nbCorrMax = nbCorrAlfScale[ slice.getSPS()->getAlfScaleMode() ];
  bool  bCodedUseAlfScale = false;

  const AlfApsList lumaApsIds = slice.getAlfApsIdsLuma();
  for (int i = 0; i < slice.getNumAlfApsIdsLuma(); i++)
  {
    if (i >= lumaApsIds.size()) continue;

    const int apsIdx = lumaApsIds[i];
#if ALF_IMPROVEMENT
    const AlfParam& alfParam = slice.getAlfAPSs()[apsIdx]->getAlfAPSParam();
    const int numAlts = alfParam.numAlternativesLuma;
#else
    const int numAlts = 1;
#endif

    for (int j = 0; j < numAlts; j++)
    {
      ScaleAlf& curScaleAlfParam = slice.getAlfScale(i, j);

      if ( !bCodedUseAlfScale ) 
      {
        rate++;
        bCodedUseAlfScale = true;
      }

      if ( !slice.getAlfResidualScaleEnabledFlag() ) 
      {
        continue;
      }

      curScaleAlfParam.apsIdx = apsIdx;
      rate += getEstVlcRate( slice.getSPS(), curScaleAlfParam, nbCorrMax );
    }
  }

  return rate;
}

void EncAdaptiveLoopFilter::alfCorrection( CodingStructure& cs, const PelUnitBuf& origBuf, const PelUnitBuf& recExtBuf, bool mode )
{
  const bool  bModeAnalysis = mode;

  if ( !cs.slice->getAlfEnabledFlag(COMPONENT_Y) || !cs.sps->getAlfScaleMode() )
  {
    cs.slice->setAlfResidualScaleEnabledFlag(false);
    return;
  }

  PelUnitBuf& recBuf = cs.getRecoBufRef();
  const PreCalcValues& pcv = *cs.pcv;
  const ClpRng& clpRng = m_clpRngs.comp[COMPONENT_Y];

  const int nbCorrMax = m_nbCorr;

  if ( bModeAnalysis )
  {
    cs.slice->resetAlfScale();
  }

  const int adjustOffCorr = (1 << (shiftCorr + shiftPrecis - 1));

  const int offsetN = adjustOffCorr;
  const int offsetP = offsetN - 1;

  int numAlfLumaEnabled[ALF_CTB_MAX_NUM_APS];
  memset( numAlfLumaEnabled, 0, sizeof(int) * ALF_CTB_MAX_NUM_APS );

  int ctuIdx = 0;

  for( int yPos = 0; yPos < pcv.lumaHeight; yPos += pcv.maxCUHeight )
  {
    for( int xPos = 0; xPos < pcv.lumaWidth; xPos += pcv.maxCUWidth )
    {

      AlfMode m = m_modes[COMPONENT_Y][ctuIdx];
      if( m != AlfMode::OFF && (!isAlfLumaFixed(m)) )
      {
        const int width = (xPos + pcv.maxCUWidth > pcv.lumaWidth) ? (pcv.lumaWidth - xPos) : pcv.maxCUWidth;
        const int height = (yPos + pcv.maxCUHeight > pcv.lumaHeight) ? (pcv.lumaHeight - yPos) : pcv.maxCUHeight;
        Area blk(xPos, yPos, width, height);

#if ALF_IMPROVEMENT
        int apsSetIdx = alfLumaApsIdx(m);
        const int alt_num = alfLumaAltIdx(m);
#else
        int apsSetIdx = m - AlfMode::LUMA0;
        const int alt_num = 0;
#endif
        if( bModeAnalysis ) 
        {
          numAlfLumaEnabled[apsSetIdx]++;
        }
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS || JVET_AE0139_ALF_IMPROVED_FIXFILTER
        int classifierIdx = m_classifierIdxApsLuma[apsSetIdx][alt_num];
#else
        int classifierIdx = 0;
#endif
        ScaleAlf& curScaleAlfParam        = cs.slice->getAlfScale( apsSetIdx, alt_num );
        ScaleAlfEnc& curScaleAlfEncParam  = getAlfScaleEnc( apsSetIdx, alt_num );

        if ( bModeAnalysis && !curScaleAlfParam.initDone ) 
        {
          curScaleAlfEncParam.reset();
          curScaleAlfParam.init(apsSetIdx, alt_num, classifierIdx, cs.slice->getSPS()->getBitDepth(ChannelType::LUMA));

          curScaleAlfParam.setMinMax( 0, ( 1 << curScaleAlfParam.bitDepth ) - 1);

          const int apsId = cs.slice->getAlfApsIdsLuma()[apsSetIdx];
          curScaleAlfParam.setApsIdx( apsId );
        }

        CHECK( curScaleAlfParam.classifierIdx != classifierIdx || curScaleAlfParam.filterSetIndex != apsSetIdx || curScaleAlfParam.alt_num != alt_num, "alfCorrection() failed.");
        const Pel currBase = 1 << (curScaleAlfParam.bitDepth - 1);

        if ( !bModeAnalysis )
        {
          CHECK( !curScaleAlfParam.initMinMaxDone, "initMinMaxDone should be true");
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS || JVET_AE0139_ALF_IMPROVED_FIXFILTER 
          alfAddCorrect( m_classifier[classifierIdx], recBuf, recExtBuf, blk, curScaleAlfParam.idxCorr.data() );
#else
          alfAddCorrect(m_classifier, recBuf, recExtBuf, blk, curScaleAlfParam.idxCorr.data());
#endif
        }
        else
        {
          const PelBuf& orgLuma = origBuf.get(COMPONENT_Y); // orig
          Pel* org = orgLuma.buf + blk.y * orgLuma.stride + blk.x;
          const PelBuf& recLuma = recExtBuf.get(COMPONENT_Y); // before alf correction
          Pel* rec = recLuma.buf + blk.y * recLuma.stride + blk.x;
          const PelBuf& dstLuma = recBuf.get(COMPONENT_Y); // after alf correction
          Pel* dst = dstLuma.buf + blk.y * dstLuma.stride + blk.x;

          for (int i = 0; i < blk.height; i++)
          {
            for (int j = 0; j < blk.width; j++)
            {
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS || JVET_AE0139_ALF_IMPROVED_FIXFILTER 
              int idxClass = m_classifier[classifierIdx][blk.y + i][blk.x + j] >> 2;
#else
              int idxClass = m_classifier[blk.y + i][blk.x + j].classIdx;
#endif
              Pel corr = dst[j] - currBase;
              for ( int idxCorr = 0; idxCorr < (bModeAnalysis ? nbCorrMax : 1); idxCorr++ )
              {
                int sCorr = bModeAnalysis ? getScaleCorrInt( idxCorr ) : getScaleCorrInt( curScaleAlfParam.idxCorr[idxClass] );

                Pel dstS = rec[j] + ((corr * sCorr + (corr > 0 ? offsetP : offsetN)) >> (shiftCorr + shiftPrecis));  // re-scaled alf correction

                dstS = ClipPel( dstS, clpRng );

                int diff = (dstS - org[j]);

                curScaleAlfEncParam.addMse( idxClass, idxCorr, diff );

              } //for idxCorr
            } // j

            org += orgLuma.stride;
            rec += recLuma.stride;
            dst += dstLuma.stride;
          } // i
        }
      } 
      ctuIdx++;
    } // xPos
  } // yPos

  if( !bModeAnalysis ) 
  {
    return;
  }

  int64_t   sumBestMseDiff = 0;
  cs.slice->setAlfResidualScaleEnabledFlag(false);
  double rateOff = (double)getEstVlcRate(*cs.slice);
  double estCostAllOff = m_lambda[COMPONENT_Y] * rateOff;

  cs.slice->setAlfResidualScaleEnabledFlag(true);
  const int maxGroupShift = ScaleAlf::maxGroupShift;
  const int maxCptAps = ALF_CTB_MAX_NUM_APS * ALF_MAX_NUM_ALTERNATIVES_LUMA;
  ScaleAlf* gScaleAlf[maxCptAps];

  for( int i = 0; i < maxCptAps; i++ ) 
  {
    gScaleAlf[i] = nullptr;
  }
  int cptAps = 0;

  for( int f = 0; f < cs.slice->getNumAlfApsIdsLuma(); f++ )
  {
    int apsIdx = cs.slice->getAlfApsIdsLuma()[f];
    APS* curAps = cs.slice->getAlfAPSs()[apsIdx];
    if ( !curAps )
    {
      continue;
    }
#if ALF_IMPROVEMENT
    const AlfParam& alfParam = curAps->getAlfAPSParam();
    const int numAlts = alfParam.numAlternativesLuma;
#else
    const int numAlts = 1;
#endif
    for( int a = 0; a < numAlts; a++ )
    {
      ScaleAlf& curScaleAlfParam = cs.slice->getAlfScale(f, a);
      ScaleAlfEnc& curScaleAlfEncParam = getAlfScaleEnc(f, a);
      curScaleAlfParam.usePrev = false;

      if( curScaleAlfParam.initDone )  // => it means that this APS-alt is actually used in this frame
      {
        gScaleAlf[cptAps] = cs.slice->getAlfScalePtr(f, a);

        int kMin = curScaleAlfParam.idxClassMin;
        int kMax = curScaleAlfParam.idxClassMax;

        // init best idxCorr as s=0 :
        std::vector<int>  bestGroupIdxCorr;
        bestGroupIdxCorr.resize(MAX_NUM_ALF_CLASSES, 0);
        int64_t   bestGroupMse = 0;

        uint64_t  sumBestMse0 = 0;
        for( int k = kMin; k <= kMax; k++ ) 
        {
          sumBestMse0 += curScaleAlfEncParam.mse[k][0];
        }

        // init best cost with 1 group and s=0 :
        curScaleAlfParam.setGroupSize(0);
        curScaleAlfParam.groupIdxCorr.resize(1, 0);
        curScaleAlfParam.fillIdxCorr();

        double estCostBestApsAlt = m_lambda[COMPONENT_Y] * (double)getEstVlcRate( cs.sps, curScaleAlfParam, nbCorrMax );

        ScaleAlf  tmpScaleAlfParam = curScaleAlfParam;

        double estCostCurApsAlt = 0;

        for( int groupShift = 0; groupShift <= maxGroupShift; groupShift++ )  // group the scaling values with consecutive classes
        {
          bool bCurGroupShiftIsBest = false;

          tmpScaleAlfParam = curScaleAlfParam;
          tmpScaleAlfParam.setGroupSize(groupShift);
          int groupSize = tmpScaleAlfParam.groupSize;
          int nbGroup = tmpScaleAlfParam.groupNum;

          if( groupSize == 0 )
          {
            continue;
          }

          bestGroupIdxCorr.resize(MAX_NUM_ALF_CLASSES, 0);
          memset(bestGroupIdxCorr.data(), 0, sizeof(int) * MAX_NUM_ALF_CLASSES);

          double estCostBestCurGroupShiftApsAlt = MAX_DOUBLE;

          double    sumBestCost = MAX_DOUBLE;
          uint64_t  sumBestMse = 0;
          sumBestMse0 = 0;
          for( int g = 0; g < nbGroup; g++ )
          {
            tmpScaleAlfParam.groupIdxCorr = bestGroupIdxCorr;

            int kMinG = kMin + g * groupSize;
            int kMaxG = (g == nbGroup - 1) ? (kMax + 1) : (kMin + (g + 1) * groupSize);

            int bestIdxCorr = 0;

            uint64_t  bestMse0 = 0;
            for( int k = kMinG; k < kMaxG; k++ ) 
            {
              bestMse0 += curScaleAlfEncParam.mse[k][0];
            }

            uint64_t  bestMse = bestMse0;
            for( int s = 0; s < nbCorrMax; s++ )
            {
              tmpScaleAlfParam.groupIdxCorr[g] = s;

              uint64_t  curMse = 0;
              for( int k = kMinG; k < kMaxG; k++ )
              {
                curMse += curScaleAlfEncParam.mse[k][s];
              }

              int64_t mseDiff = (int64_t)bestMse0 - (int64_t)curMse;
              int64_t mseSumDiff = (int64_t)sumBestMse - (int64_t)sumBestMse0 - mseDiff;

              double rate = (double)getEstVlcRate( cs.sps, tmpScaleAlfParam, nbCorrMax );

              double rateEstCur = m_lambda[COMPONENT_Y] * rate + (double)mseSumDiff;

              estCostCurApsAlt = rateEstCur;

              if( estCostCurApsAlt < sumBestCost ) 
              { // best for this groupShift
                sumBestCost = estCostCurApsAlt;
                bestMse = curMse;
                bestIdxCorr = s;
              }

              if( estCostCurApsAlt < estCostBestApsAlt ) 
              { // overall the best
                estCostBestApsAlt = estCostCurApsAlt;
                bestIdxCorr = s;
                bestMse = curMse;
                bCurGroupShiftIsBest = true;
                curScaleAlfParam = tmpScaleAlfParam;
              }

              if( estCostCurApsAlt < estCostBestCurGroupShiftApsAlt ) 
              {
                estCostBestCurGroupShiftApsAlt = estCostCurApsAlt;
              }
            } // s
            sumBestMse += bestMse;
            sumBestMse0 += bestMse0;
            bestGroupIdxCorr[g] = bestIdxCorr;
          } // g

          if( bCurGroupShiftIsBest ) 
          {
            bestGroupMse = sumBestMse - sumBestMse0;
          }
          curScaleAlfParam.fillIdxCorr();
        } // groupShift++

        if( cs.sps->getAlfScalePrevEnabled() )
        {
          tmpScaleAlfParam.usePrev = true;
          tmpScaleAlfParam.idxCorr = getAlfScalePrev( apsIdx, a );
          int64_t  mseSumDiff = 0;
          for( int k = 0; k < MAX_NUM_ALF_CLASSES; k++ )
          {
            const int s = tmpScaleAlfParam.idxCorr[k];
            mseSumDiff += curScaleAlfEncParam.mse[k][s] - curScaleAlfEncParam.mse[k][0];
          }
          double rate = (double)getEstVlcRate( cs.sps, tmpScaleAlfParam, nbCorrMax);
          estCostCurApsAlt = m_lambda[COMPONENT_Y] * rate + (double)mseSumDiff;
          if( estCostCurApsAlt < estCostBestApsAlt ) 
          { // overall the best
            estCostBestApsAlt = estCostCurApsAlt;
            curScaleAlfParam = tmpScaleAlfParam;
            bestGroupMse = mseSumDiff;
          }
        }
        sumBestMseDiff += bestGroupMse;
        if( !curScaleAlfParam.usePrev )
        {
          curScaleAlfParam.fillIdxCorr();
        }
        cptAps++;
      }
      else
      {
        if( cs.sps->getAlfScalePrevEnabled() )
        {
          curScaleAlfParam.usePrev = true;  // force lowest coding cost
          curScaleAlfParam.idxCorr = getAlfScalePrev( apsIdx, a );
        }
      }
    } // a - numAlts
  } // f - cs.slice->getTileGroupNumAps()

  double rate = (double)getEstVlcRate( *cs.slice );
  double cost = m_lambda[COMPONENT_Y] * rate + double(sumBestMseDiff);
  if( cost >= estCostAllOff )
  {
    cs.slice->setAlfResidualScaleEnabledFlag( false );
    for( int i = 0; i < cptAps; i++ ) 
    {
      memset( gScaleAlf[i]->groupIdxCorr.data(), 0, sizeof(int) * gScaleAlf[i]->groupIdxCorr.size() );
      memset( gScaleAlf[i]->idxCorr.data(), 0, sizeof(int) * gScaleAlf[i]->idxCorr.size() );
    }
  }

}

void EncAdaptiveLoopFilter::alfCorrectionChroma( CodingStructure& cs, PelUnitBuf& tmpYuvRecSAO )
{
  if( !cs.sps->getAlfScaleMode() )
  {
    return;
  }
  PelUnitBuf recYuvTmp = cs.getRecoBuf();
#if JVET_AL0153_ALF_CCCM
  PelUnitBuf orgYuvTmp = cs.slice->getLfCccmEnabledFlag() ? *m_newOrgBuf : (m_encCfg->getAlfTrueOrg() ? cs.getTrueOrgBuf() : cs.getOrgBuf());
#else
  PelUnitBuf orgYuvTmp = m_encCfg->getAlfTrueOrg() ? cs.getTrueOrgBuf() : cs.getOrgBuf();
#endif

  int ccAlfUsedFlag[3] = { false, false, false };
  if( cs.slice->getSPS()->getCCALFEnabledFlag() )
  {
    ccAlfUsedFlag[1] = cs.slice->getCcAlfCbEnabledFlag() ? 1 : 0;
    ccAlfUsedFlag[2] = cs.slice->getCcAlfCrEnabledFlag() ? 1 : 0;
  }

  int alfUsedFlag[3];
  alfUsedFlag[0] = cs.slice->getAlfEnabledFlag(COMPONENT_Y)  ? 1 : 0;
  alfUsedFlag[1] = cs.slice->getAlfEnabledFlag(COMPONENT_Cb) ? 1 : ccAlfUsedFlag[1];
  alfUsedFlag[2] = cs.slice->getAlfEnabledFlag(COMPONENT_Cr) ? 1 : ccAlfUsedFlag[2];

  const PreCalcValues& pcv = *cs.pcv;
  int offset = (1 << (shiftCorrChroma - 1));
  const int offsetN = offset;
  const int offsetP = offsetN - 1;
  int shiftCorr = shiftCorrChroma;
  int sBest[2] = { -1, -1 };

  for( int comp = 1; comp < MAX_NUM_COMPONENT; comp++)
  {
    cs.slice->setAlfScaleChroma( comp, 0 );
    std::vector<int64_t> ssdROA;
    ssdROA.resize( m_nbCorrChroma, 0 );
    if( alfUsedFlag[comp] )
    {
      ComponentID compID  = ComponentID(comp);
      PelBuf& saoPelBuf   = tmpYuvRecSAO.get(compID);
      PelBuf& recPelBuf   = recYuvTmp.get(compID);
      PelBuf& orgPelBuf   = orgYuvTmp.get(compID);
      const int chromaScaleX = getComponentScaleX(compID, cs.getRecoBuf().chromaFormat);
      const int chromaScaleY = getComponentScaleY(compID, cs.getRecoBuf().chromaFormat);
      const ClpRng& clpRng = m_clpRngs.comp[comp];

      int ctuIdx = 0;
      for( int yPos = 0; yPos < pcv.lumaHeight; yPos += pcv.maxCUHeight )
      {
        for( int xPos = 0; xPos < pcv.lumaWidth; xPos += pcv.maxCUWidth )
        {        
          bool ccalfEnalbed = ccAlfUsedFlag[comp] && m_ccAlfFilterControl[comp - 1][ctuIdx];
          if ( m_modes[compID][ctuIdx] == AlfMode::OFF && (!ccalfEnalbed) )
          {
            ctuIdx++;
            continue;
          }
          const int width = ((xPos + pcv.maxCUWidth > pcv.lumaWidth) ? (pcv.lumaWidth - xPos) : pcv.maxCUWidth) >> chromaScaleX;
          const int height = ((yPos + pcv.maxCUHeight > pcv.lumaHeight) ? (pcv.lumaHeight - yPos) : pcv.maxCUHeight) >> chromaScaleY;
          Area blk( xPos >> chromaScaleX, yPos >> chromaScaleY, width, height );
          Pel* org = orgPelBuf.buf + blk.y * orgPelBuf.stride + blk.x;
          Pel* sao = saoPelBuf.buf + blk.y * saoPelBuf.stride + blk.x;
          Pel* rec = recPelBuf.buf + blk.y * recPelBuf.stride + blk.x;

          for (int y = 0; y < height; y++)
          {
            for (int x = 0; x < width; x++)
            {
              int diffOrg   = rec[x] - org[x];
              int diffOrg2  = diffOrg * diffOrg;

              int corr = rec[x] - sao[x];

              for (int s = 1; s < m_nbCorrChroma; s++)
              {
                int sCorr = m_scaleCorrChroma[s];

                Pel dstS = sao[x] + ((corr * sCorr + (corr > 0 ? offsetP : offsetN)) >> shiftCorr);  // re-scaled alf correction

                dstS = ClipPel( dstS, clpRng );

                int diffScale = dstS - org[x];

                ssdROA[s] += int64_t( diffScale * diffScale - diffOrg2 );
              } // s
            } // x
            org += orgPelBuf.stride;
            rec += recPelBuf.stride;
            sao += saoPelBuf.stride;
          }  // y
          ctuIdx++;
        } // xPos
      } // yPos

      int64_t ssdBest    = 0;
      double estCostBest = m_lambda[comp] * 1 + (double)ssdBest;

      for ( int s = 1; s < m_nbCorrChroma; s++ )
      {
        int rate = 1;
        rate += s ? ceilLog2(m_nbCorrChroma - 1) : 0;

        double  estCost = m_lambda[comp] * rate + (double)ssdROA[s];

        if ( estCost < estCostBest ) 
        {
          estCostBest   = estCost;
          sBest[comp-1] = s;
          ssdBest     = ssdROA[s];
          cs.slice->setAlfScaleChroma( comp, s );
        }
      }
    } // alfUsedFlag[comp]
  } // comp


  if( sBest[0] > 0 || sBest[1] > 0 )
  {
    alfAddCorrectChroma( cs, tmpYuvRecSAO );
  }

}
#endif
#if JVET_AK0065_TALF
void EncAdaptiveLoopFilter::determineTalfCtuFlag(CodingStructure &cs, const ComponentID compId, double **unfilteredDistortion, uint64_t *trainingDistortion[MAX_NUM_TALF_FILTERS], std::vector<TAlfCtbParam>& filterControl, uint64_t &curTotalDist, double &curTotalRate, const int filterCount, uint8_t* trainingControl)
{
  TempCtx ctxInitial(m_ctxPool);
  TempCtx ctxBest(m_ctxPool);
  TempCtx ctxStart(m_ctxPool);
  ctxInitial = SubCtx(Ctx::TAlfFilterControlFlag, m_CABACEstimator->getCtx());
  ctxBest = SubCtx(Ctx::TAlfFilterControlFlag, m_CABACEstimator->getCtx());

  int ctbIdx = 0;
  for (int yCtu = 0; yCtu < m_picHeight; yCtu += m_maxCUHeight)
  {
    for (int xCtu = 0; xCtu < m_picWidth; xCtu += m_maxCUWidth)
    {
      uint64_t ctbDist      = MAX_UINT64;
      double   ctbRate      = MAX_DOUBLE;
      double   ctbCost      = MAX_DOUBLE;
      m_CABACEstimator->getCtx() = ctxBest;
      ctxStart                   = SubCtx(Ctx::TAlfFilterControlFlag, m_CABACEstimator->getCtx());
      for (int filterIdc = 0; filterIdc <= filterCount; filterIdc++)
      {
        TAlfCtbParam curControl;
        curControl.enabledFlag = (filterIdc != 0);
        curControl.filterIdx = curControl.enabledFlag ? (filterIdc - 1) : 0;
        uint64_t dist = curControl.enabledFlag ? uint64_t(trainingDistortion[curControl.filterIdx][ctbIdx]) : uint64_t(unfilteredDistortion[compId][ctbIdx]);
        m_CABACEstimator->getCtx() = ctxStart;
        m_CABACEstimator->resetBits();
        const Position lumaPos( xCtu, yCtu );
        m_CABACEstimator->codeTAlfFilterControlIdc(curControl, cs, compId, ctbIdx, filterControl.data(), lumaPos, filterCount, 1, true);
        double rate = FRAC_BITS_SCALE * m_CABACEstimator->getEstFracBits();
        double cost = rate * m_lambda[COMPONENT_Y] + dist;

        if ( cost < ctbCost )
        {
          ctbCost = cost;
          ctbRate = rate;
          ctbDist = dist;
          ctxBest = SubCtx(Ctx::TAlfFilterControlFlag, m_CABACEstimator->getCtx());
          filterControl[ctbIdx]   = curControl;
          trainingControl[ctbIdx] = filterIdc;
        }
      }
      curTotalDist += ctbDist;
      curTotalRate += ctbRate;
      ctbIdx++;
    } // ctu x address
  } // ctu y address

  m_CABACEstimator->getCtx() = ctxInitial;
}

bool EncAdaptiveLoopFilter::determineTalfCtuFlagReuse(CodingStructure &cs, const ComponentID compID, double **unfilteredDistortion, uint64_t *trainingDistortion[TALF_CTB_MAX_NUM_APS][MAX_NUM_TALF_FILTERS], TAlfCtbParam *filterControl, AlfApsList& apsIds, std::vector<TAlfFilterParam>& params, uint64_t &curTotalDistortion, double &curTotalRate)
{
  const int ctuWidth              = cs.pcv->maxCUWidth;
  const int ctuHeight             = cs.pcv->maxCUHeight;
  const int picWidth              = cs.pcv->lumaWidth;
  const int picHeight             = cs.pcv->lumaHeight;
  TempCtx ctxInitial(m_ctxPool);
  TempCtx ctxBest(m_ctxPool);
  TempCtx ctxStart(m_ctxPool);
  ctxInitial = SubCtx(Ctx::TAlfFilterControlFlag, m_CABACEstimator->getCtx());
  ctxBest    = SubCtx(Ctx::TAlfFilterControlFlag, m_CABACEstimator->getCtx());
  const int numSets = int(params.size());
  // estimate on/off on each CTB
  if (numSets > 1)
  {
    std::vector<ParamApsIdAndCount> paramApsIdAndCount;
    for(int setId = 0; setId < numSets; setId++)
    {
      ParamApsIdAndCount p;
      p.param = params[setId];
      p.apsId = apsIds[setId];
      p.count = 0;
      paramApsIdAndCount.push_back(p);
    }
    for (uint32_t ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++)
    {
      double   bestCost      = MAX_DOUBLE;
      uint32_t bestSetId     = MAX_UINT;
      for(uint32_t setId = 0; setId < numSets; setId++)
      {
        const int filterCount = params[setId].filterCount;
        const int apsId = apsIds[setId];
        for (int filterIdc =  1; filterIdc <= filterCount; filterIdc++)
        {
          int filterIdx = filterIdc - 1;
          double cost = std::min(filterIdc, filterCount - 1) * m_lambda[COMPONENT_Y] + double(trainingDistortion[apsId][filterIdx][ctbIdx]);
          if ( cost < bestCost )
          {
            bestCost = cost;
            bestSetId = setId;
          }
        }
      }
      paramApsIdAndCount[bestSetId].count++;
    }
    std::stable_sort(paramApsIdAndCount.begin(), paramApsIdAndCount.end(), compareCountsTALF);
    params.clear();
    apsIds.clear();
    for(auto p: paramApsIdAndCount)
    {
      if (p.count > 0)
      {
        params.push_back(p.param);
        apsIds.push_back(p.apsId);
      }
    }
  }

  // early termination because the combination is tested.
  if (int(params.size()) != numSets)
  {
    return false;
  }

  bool anyCtbOn = false;
  int ctbIdx = 0;
  for (int yCtu = 0; yCtu < picHeight; yCtu += ctuHeight)
  {
    for (int xCtu = 0; xCtu < picWidth; xCtu += ctuWidth)
    {
      double   bestRate = MAX_DOUBLE;
      uint64_t bestDist = MAX_UINT64;
      double   bestCost = MAX_DOUBLE;
      m_CABACEstimator->getCtx() = ctxBest;
      ctxStart                   = SubCtx(Ctx::TAlfFilterControlFlag, m_CABACEstimator->getCtx());
      for (int setId = 0; setId < numSets; setId++)
      {
        const TAlfFilterParam param = params[setId];
        const int       filterCount = param.filterCount;
        for (int filterIdc = 0; filterIdc <= filterCount; filterIdc++)
        {
          if (setId > 0 && filterIdc == 0)
          {
            continue;
          }
          m_CABACEstimator->getCtx() = ctxStart;
          m_CABACEstimator->resetBits();
          const Position lumaPos( xCtu, yCtu );
          TAlfCtbParam curControl;
          curControl.enabledFlag = (filterIdc != 0);
          curControl.filterIdx   = curControl.enabledFlag ? (filterIdc - 1) : 0;
          curControl.setIdx      = setId;
          m_CABACEstimator->codeTAlfFilterControlIdc(curControl, cs, compID, ctbIdx, filterControl, lumaPos, filterCount, numSets, false);
          double rate = FRAC_BITS_SCALE * m_CABACEstimator->getEstFracBits();
          uint64_t dist = curControl.enabledFlag ? uint64_t(trainingDistortion[apsIds[setId]][curControl.filterIdx][ctbIdx]) : uint64_t(unfilteredDistortion[compID][ctbIdx]);
          double cost = rate * m_lambda[COMPONENT_Y] + dist;
          if ( cost < bestCost )
          {
            bestCost = cost;
            bestDist = dist;
            bestRate = rate;
            ctxBest = SubCtx(Ctx::TAlfFilterControlFlag, m_CABACEstimator->getCtx());
            filterControl[ctbIdx] = curControl;
          }
        }
      }
      anyCtbOn |= filterControl[ctbIdx].enabledFlag;
      curTotalDistortion += bestDist;
      curTotalRate       += bestRate;
      ctbIdx++;
    }
  }
  m_CABACEstimator->getCtx() = ctxInitial;

  return anyCtbOn;
}

CandTALF EncAdaptiveLoopFilter::deriveTAlfNewFilter(CodingStructure &cs, ComponentID compId, const int mode, const int shapeIdx)
{
  const TempCtx ctxStartTAlfFilterControlFlag ( m_ctxPool, SubCtx( Ctx::TAlfFilterControlFlag, m_CABACEstimator->getCtx() ) );
  const int nonLinearFlagMax = m_encCfg->getUseNonLinearAlfLuma() ? 2 : 1;

  const int numCoeff         = NUM_TALF_COEFF + 1;
  AlfFilterShape alfFilterShape(size_TALF);
  int newApsId = -1;
  getAvailableTAlfApsIds(cs, newApsId);

  double   globalMinCost = MAX_DOUBLE;
  CandTALF bestTalfCand;

  TAlfFilterParam talfParam;
  talfParam.newFlag  = true;
  talfParam.shapeIdx = shapeIdx;
  std::vector<TAlfCtbParam> filtControl;
  filtControl.resize(m_numCTUsInPic);
  std::vector<TAlfCtbParam> tmpBestControl;
  tmpBestControl.resize(m_numCTUsInPic);
  std::vector<TAlfCtbParam> bestControl;
  bestControl.resize(m_numCTUsInPic);
  for (int filterCount = 1; filterCount <= MAX_NUM_TALF_FILTERS; filterCount++)
  {
    const int filterIdx = filterCount - 1;
    double bestCostCurFilter = MAX_DOUBLE;
    for( int nonLinearFlag = 0; nonLinearFlag < nonLinearFlagMax; nonLinearFlag++ )
    {
      for(int shift = TALF_SCALE_BIT; shift < TALF_SCALE_BIT + 4; shift++)
      {
        AlfCoeff   filterCoeff[NUM_TALF_COEFF + 1] = { 0 };
        AlfClipIdx filterClipIdx[NUM_TALF_COEFF + 1] = { 0 };
        // initialize training state.
        const int maxTrainingIters = 15;
        double prevIterCost = MAX_DOUBLE;
        for(int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++)
        {
          m_trainingCovControl[ctbIdx] = tmpBestControl[ctbIdx].enabledFlag ? (MAX_NUM_TALF_FILTERS + 1) : filterCount;
        }
        for(int iter = 0; iter < maxTrainingIters; iter++)
        {
          AlfCovariance* c  = m_alfCovarianceTALF[shapeIdx][mode];
          AlfCovariance& cf = m_alfCovarianceFrameTALF[shapeIdx][mode];
          getFrameStatsTAlf(filterCount, c, cf);
          deriveCoeffTAlf(compId, alfFilterShape, cf, filterCoeff, filterClipIdx, nonLinearFlag, shift );
          for (int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++)
          {
            m_talfDistortion[0][filterIdx][ctbIdx] = uint64_t(c[ctbIdx].pixAcc + c[ctbIdx].calcErrorForCoeffs(filterClipIdx, filterCoeff, numCoeff, shift));
          }
          m_CABACEstimator->getCtx() = ctxStartTAlfFilterControlFlag;
          uint64_t curTotalDistortion = 0;
          double   curTotalRate       = 0;
          double   curTotalCost       = 0;
          // rate for ctbs and distortions
          determineTalfCtuFlag(cs, compId, m_ctbDistortionUnfilter, m_talfDistortion[0], filtControl, curTotalDistortion, curTotalRate, filterCount, m_trainingCovControl);

          // rate for new filter coefficients
          curTotalRate += getSetTAlfRate(filterCount, talfParam.coeff, filterCoeff, talfParam.clipFlag, nonLinearFlag);
          // rate for slice level controls
          curTotalRate += 1             /* sh/ph enabledFlag */
                        + (isBiTalf((TAlfMode)mode) ? 2 : 3) /* bits for mode */
                        + 1             /* bit for newFilter Flag */
                        + 3;            /* sh/ph APS ID */
          curTotalRate += 5             /* APS ID set for APS */
                        + 3;            /* APS Type */

          curTotalCost = curTotalRate * m_lambda[compId] + curTotalDistortion;
          // update current filterIdx best.
          if (curTotalCost < bestCostCurFilter)
          {
            bestCostCurFilter             = curTotalCost;
            talfParam.filterCount         = filterCount;
            talfParam.clipFlag[filterIdx] = nonLinearFlag;
            talfParam.shift   [filterIdx] = shift;
            memcpy(talfParam.coeff[filterIdx], filterCoeff, sizeof(AlfCoeff) * (NUM_TALF_COEFF + 1));
            memcpy(talfParam.clipIdx[filterIdx], filterClipIdx, sizeof(AlfClipIdx) * (NUM_TALF_COEFF + 1));
            bestControl = filtControl;
          }
          // update overall best
          if (curTotalCost < globalMinCost)
          {
            CandTALF cand;
            cand.rate                    = curTotalRate;
            cand.talfControl.enabledFlag = true;
            cand.talfControl.newFilters  = true;
            cand.talfControl.mode        = (TAlfMode)mode;
            cand.talfControl.apsIds.push_back(newApsId);
            cand.talfCtbParam            = bestControl;
            cand.params.push_back(talfParam);
            globalMinCost = curTotalCost;
            bestTalfCand = cand;
          }
          if (curTotalCost < prevIterCost)
          {
            prevIterCost = curTotalCost;
          }
          else
          {
            break;
          }
        }
      }
    }
    // update training control and ctbFlags.
    tmpBestControl = bestControl;
    int numCtbOff = 0;
    for(int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++)
    {
      numCtbOff += tmpBestControl[ctbIdx].enabledFlag ? 0 : 1;
    }
    if (numCtbOff == 0)
    {
      break;
    }
    // update distortion for current best filterIdx
    AlfCovariance* c  = m_alfCovarianceTALF[shapeIdx][mode];
    for (int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++)
    {
      m_talfDistortion[0][filterIdx][ctbIdx] = uint64_t(c[ctbIdx].pixAcc + c[ctbIdx].calcErrorForCoeffs(talfParam.clipIdx[filterIdx], talfParam.coeff[filterIdx], numCoeff, talfParam.shift[filterIdx]));
    }
  }
  filtControl.clear();
  tmpBestControl.clear();
  bestControl.clear();

  m_CABACEstimator->getCtx() = ctxStartTAlfFilterControlFlag;

  bool validNewFilter = bestTalfCand.talfControl.enabledFlag;
  if (validNewFilter)
  {
    validNewFilter = false;
    int sizeCtbControlFlags = int(bestTalfCand.talfCtbParam.size());
    CHECK(sizeCtbControlFlags != m_numCTUsInPic, "sizeCtbControlFlags != m_numCTUsInPic");
    for (int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++)
    {
      validNewFilter |= bestTalfCand.talfCtbParam[ctbIdx].enabledFlag;
    }
  }
  bestTalfCand.talfControl.enabledFlag = validNewFilter;

  return bestTalfCand;
}

void EncAdaptiveLoopFilter::deriveTAlfReuseFilter(CodingStructure &cs, ComponentID compId, const int mode, static_vector<CandTALF, NUM_TALF_REUSE_CANDS>& reuseCandList)
{
  const int numCoeff = NUM_TALF_COEFF + 1;
  AlfFilterShape alfFilterShape(size_TALF);
  const TempCtx ctxStartTAlfFilterControlFlag  ( m_ctxPool, SubCtx( Ctx::TAlfFilterControlFlag, m_CABACEstimator->getCtx() ) );
  int newApsId = -1;
  AlfApsList apsIds = getAvailableTAlfApsIds(cs, newApsId);
  std::vector<TAlfCtbParam> filtCtbControl;
  filtCtbControl.resize(m_numCTUsInPic);
  static_vector<double, NUM_TALF_REUSE_CANDS> reuseCostList;

  if ( apsIds.size() > 0 )
  {
    for(int apsId : apsIds)
    {
      auto param = m_talfApsMap->getPS(apsId)->getTAlfAPSParam();
      int shapeIdx = param.shapeIdx;
      for (int filterIdx = 0; filterIdx < param.filterCount; filterIdx++)
      {
        AlfCovariance* c = m_alfCovarianceTALF[shapeIdx][mode];
        for (int ctuIdx = 0; ctuIdx < m_numCTUsInPic; ctuIdx++)
        {
          m_talfDistortion[apsId][filterIdx][ctuIdx] = uint64_t(c[ctuIdx].pixAcc + c[ctuIdx].calcErrorForCoeffs(param.clipIdx[filterIdx], param.coeff[filterIdx], numCoeff, param.shift[filterIdx]));
        }
      }
    }
    for ( int k = 1; k <= apsIds.size(); k++ )
    {
      std::vector<AlfApsList> combMap = getCombMap(k, apsIds);
      for( int combId = 0; combId < combMap.size(); combId++ )
      {
        // set the combination, distortion
        AlfApsList curApsIds = combMap[combId];
        std::vector<TAlfFilterParam> params;
        for( int apsId : curApsIds )
        {
          APS* aps = m_talfApsMap->getPS(apsId);
          CHECK(!aps, "empty aps, error");
          auto param = aps->getTAlfAPSParam();
          params.push_back(param);
        }

        uint64_t curTotalDistortion = 0;
        double   curTotalRate       = 0;
        double   curTotalCost       = 0;
        m_CABACEstimator->getCtx() = ctxStartTAlfFilterControlFlag;
        if(determineTalfCtuFlagReuse(cs, compId, m_ctbDistortionUnfilter, m_talfDistortion, filtCtbControl.data(), curApsIds, params, curTotalDistortion, curTotalRate))
        {
          curTotalRate += 1                                  /*sh/ph enabledFlag*/
                        + (isBiTalf(TAlfMode(mode)) ? 2 : 3)
                        + 1                                  /*newFilters flag*/
                        + lengthUvlc(int(params.size()) - 1) /*numApsMinus1*/
                        + int(params.size()) * 3;            /*apsIds*/
          curTotalCost = curTotalDistortion + m_lambda[compId] * curTotalRate;
          CandTALF cand;
          cand.rate   = curTotalRate;
          cand.talfCtbParam = filtCtbControl;
          cand.params = params;
          cand.talfControl.enabledFlag = true;
          cand.talfControl.newFilters  = false;
          cand.talfControl.apsIds      = curApsIds;
          cand.talfControl.mode        = (TAlfMode)mode;
          updateCandList(cand, curTotalCost, reuseCandList, reuseCostList, NUM_TALF_REUSE_CANDS);
        }
      }
    }
  }

  filtCtbControl.clear();
  m_CABACEstimator->getCtx() = ctxStartTAlfFilterControlFlag;
}

void EncAdaptiveLoopFilter::deriveTAlfFilter(CodingStructure &cs, ComponentID compId, std::vector<CandTALF>& talfCandList)
{
  bool modeOff[to_underlying(TAlfMode::NUM_TALF_MODE)] = { false, false, false, false, false, false };
  for(int mode = 0; mode < to_underlying(TAlfMode::NUM_TALF_MODE); mode++)
  {
    AlfCovariance& covarFrame0 = m_alfCovarianceFrameTALF[0][mode];
    modeOff[mode] = (covarFrame0.pixAcc == 0) ? true : false;
  }

  for(int mode = 0; mode < to_underlying(TAlfMode::NUM_TALF_MODE); mode++)
  {
    if (modeOff[mode])
    {
      continue;
    }
    for (int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++)
    {
      m_ctbDistortionUnfilter[compId][ctbIdx] = double(m_alfCovarianceTALF[0][mode][ctbIdx].pixAcc);
    }
    for(int shapeIdx = 0; shapeIdx < MAX_TALF_FILTER_SHAPE; shapeIdx++)
    {
      CandTALF newCand = deriveTAlfNewFilter(cs, compId, mode, shapeIdx);
      if(newCand.talfControl.enabledFlag)
      {
        talfCandList.push_back(newCand);
      }
    }
    static_vector<CandTALF, NUM_TALF_REUSE_CANDS> reuseCandList;
    deriveTAlfReuseFilter(cs, compId, mode, reuseCandList);
    for (size_t candIdx = 0; candIdx < reuseCandList.size(); candIdx++)
    {
      talfCandList.push_back(reuseCandList[candIdx]);
    }
  }
}

void EncAdaptiveLoopFilter::deriveStatsForTAlfFilter(CodingStructure &cs, ComponentID compId, const PelUnitBuf &orgYuv, const PelUnitBuf &recBeforeALF)
{
  for(int shapeIdx = 0; shapeIdx < MAX_TALF_FILTER_SHAPE; shapeIdx++)
  {
    for (int mode = 0; mode < to_underlying(TAlfMode::NUM_TALF_MODE); mode++)
    {
      AlfCovariance* covar = m_alfCovarianceTALF[shapeIdx][mode];
      AlfCovariance& covarFrame = m_alfCovarianceFrameTALF[shapeIdx][mode];
      covarFrame.reset(m_encCfg->getUseNonLinearAlfLuma() ? MAX_ALF_NUM_CLIP_VALS : 1);
      int ctuRsAddr = 0;
      for( ; ctuRsAddr < m_numCTUsInPic; ctuRsAddr++ )
      {
        covar[ctuRsAddr].reset(m_encCfg->getUseNonLinearAlfLuma() ? MAX_ALF_NUM_CLIP_VALS : 1);
      }
      ctuRsAddr = 0;
      for( int yPos = 0; yPos < m_picHeight; yPos += m_maxCUHeight )
      {
        for( int xPos = 0; xPos < m_picWidth; xPos += m_maxCUWidth )
        {
          UnitArea ctu(cs.pcv->chrFormat, Area(xPos, yPos, m_maxCUWidth, m_maxCUHeight));
          UnitArea clippedCtu = clipArea(ctu, *cs.slice->getPic());
          const CPelBuf org = orgYuv.get(compId);
          const CPelBuf orgLuma = orgYuv.get(compId);
          const CPelBuf rec = recBeforeALF.get(compId);
          if(m_alfWSSD)
          {
            getBlkStatsTAlf<true>(covar[ctuRsAddr], org, orgLuma, rec, cs, clippedCtu, compId, shapeIdx, (TAlfMode)mode);
          }
          else
          {
            getBlkStatsTAlf<false>(covar[ctuRsAddr], org, orgLuma, rec, cs, clippedCtu, compId, shapeIdx,(TAlfMode)mode);
          }
          covarFrame += covar[ctuRsAddr];
          ctuRsAddr++;
        }
      }
    }
  }
}

template<bool m_alfWSSD>
void EncAdaptiveLoopFilter::getBlkStatsTAlf(AlfCovariance &alfCovariance, const CPelBuf &orgYuv, const CPelBuf& orgLumaYuv, const CPelBuf &recBeforeALF, CodingStructure &cs, const UnitArea& clippedCtu, const ComponentID compId, const int shapeIdx, const TAlfMode mode)
{
  const CPelBuf recBuf = cs.getRecoBuf(compId);
  const ptrdiff_t orgLumaStride = orgLumaYuv.stride;
  const Pel* orgLuma = orgLumaYuv.buf;
  int yL, xL;
  const int numBins = alfCovariance.numBins;
  const int isBiFilter = isBiTalf(mode);
  const int numCoeff = NUM_TALF_COEFF + 1;
  MvField mvField[2];
  Pel inputBatch[4][NUM_TALF_COEFF + 1][TALF_SBB_SIZE][TALF_SBB_SIZE];
  Pel clipMax[4][NUM_TALF_COEFF + 1];
  Pel clipMin[4][NUM_TALF_COEFF + 1];
  for(int clipIdx = 0; clipIdx < ALF_NUM_CLIP_VALS[ChannelType::LUMA]; clipIdx++)
  {
    std::fill_n(clipMax[clipIdx], NUM_TALF_COEFF + 1,  m_alfClippingValues[toChannelType(compId)][clipIdx]);
    std::fill_n(clipMin[clipIdx], NUM_TALF_COEFF + 1, -m_alfClippingValues[toChannelType(compId)][clipIdx]);
  }
 
  int numSamples = 0;
  for(int y = clippedCtu.blocks[compId].y; y < (clippedCtu.blocks[compId].y + clippedCtu.blocks[compId].height); y += TALF_SBB_SIZE)
  {
    for (int x = clippedCtu.blocks[compId].x; x < (clippedCtu.blocks[compId].x + clippedCtu.blocks[compId].width); x += TALF_SBB_SIZE)
    {
      const Position sbbPos(x, y);
      if (getMotionOffset(cs, sbbPos, mvField, mode, shapeIdx))
      {
        m_setTAlfInput[isBiFilter](inputBatch, cs, compId, recBeforeALF, clipMax, clipMin, sbbPos, shapeIdx, m_picWidth, m_picHeight, mode, m_refCombs, mvField, ALF_NUM_CLIP_VALS[ChannelType::LUMA]
        );
        for (int ySbb = 0; ySbb < TALF_SBB_SIZE; ySbb++)
        {
          for (int xSbb = 0; xSbb < TALF_SBB_SIZE; xSbb++)
          {
            const Position pos(sbbPos.offset(xSbb, ySbb));
            Intermediate_Int yLocal = orgYuv.at(pos) - recBuf.at(pos);
            if (m_alfWSSD)
            {
              yL = (y + ySbb) << getComponentScaleY(compId, m_chromaFormat);
              xL = (x + xSbb) << getComponentScaleX(compId, m_chromaFormat);
              const Pel* lumaPtr = orgLuma + yL * orgLumaStride + xL;
              m_weight[numSamples] = (float)m_lumaLevelToWeightPLUT[*lumaPtr];
              alfCovariance.pixAcc += yLocal * (float)yLocal * m_weight[numSamples];
            }
            else
            {
              alfCovariance.pixAcc += yLocal * (float)yLocal;
            }
            for(int clipIdx = 0; clipIdx < ALF_NUM_CLIP_VALS[ChannelType::LUMA]; clipIdx++)
            {
              for(int idx = 0; idx < numCoeff; idx++)
              {
                m_ELocalStorage[clipIdx][idx][numSamples] = inputBatch[clipIdx][idx][ySbb][xSbb];
              }
            } 
            m_yLocalStorage[numSamples++] = yLocal;
          }
        }
      }
      
    }
  }
  if(numSamples == 0)
  {
    return;
  }

  for (ptrdiff_t b0 = 0; b0 < numBins; b0++)
  {
    for (ptrdiff_t k = 0; k < numCoeff; k++)
    {
      for (ptrdiff_t b1 = 0; b1 <= b0; b1++)
      {
        const ptrdiff_t maxl = b0 == b1 ? k + 1 : numCoeff;
        for (ptrdiff_t l = 0; l < maxl; l++)
        {
          const ptrdiff_t oe = alfCovariance.getOffsetEfast(b0, b1, k, l);
          float curE = 0;
          int batchNum = numSamples >> 4;
          int idx = 0;
          if (m_alfWSSD)
          {
            for (; idx < numSamples; idx++)
            {
              curE += m_ELocalStorage[b0][k][idx] * (float)m_ELocalStorage[b1][l][idx] * m_weight[idx];
            }
          }
          else
          {
            for(; idx < (batchNum << 4); idx += 16)
            {
              curE += (float)m_groupSumTAlf(&m_ELocalStorage[b0][k][idx], &m_ELocalStorage[b1][l][idx]);
            }
            for(; idx < numSamples; idx++)
            {
              curE += m_ELocalStorage[b0][k][idx] * (float)m_ELocalStorage[b1][l][idx];
            }
          }
          alfCovariance.data[oe] += curE;
        }
      }
    }
    for (ptrdiff_t k = 0; k < numCoeff; k++)
    {
      ptrdiff_t b = b0;
      const ptrdiff_t oy = alfCovariance.getOffsetY(b, k);
      float curY = 0;
      int batchNum = numSamples >> 4;
      int idx = 0;
      if (m_alfWSSD)
      {
        for (; idx < numSamples; idx++)
        {
          curY += m_ELocalStorage[b][k][idx] * (float)m_yLocalStorage[idx] * m_weight[idx];
        }
      }
      else
      {
        for(; idx < (batchNum << 4); idx += 16)
        {
          curY += (float)m_groupSumTAlf(&m_ELocalStorage[b][k][idx], &m_yLocalStorage[idx]);
        }
        for(; idx < numSamples; idx++)
        {
          curY += m_ELocalStorage[b][k][idx] * (float)m_yLocalStorage[idx];
        }
      }
      alfCovariance.data[oy] += curY;
    }
  }
}

void EncAdaptiveLoopFilter::getFrameStatsTAlf(const int filterIdc, AlfCovariance* covar, AlfCovariance& covarFrame)
{
  covarFrame.reset(m_encCfg->getUseNonLinearAlfLuma() ? ALF_NUM_CLIP_VALS[ChannelType::LUMA] : 1);
  for (int ctuIdx = 0; ctuIdx < m_numCTUsInPic; ctuIdx++)
  {
    if (m_trainingCovControl[ctuIdx] == filterIdc)
    {
      covarFrame += covar[ctuIdx];
    }
  }
}

void EncAdaptiveLoopFilter::deriveCoeffTAlf(const ComponentID compId, const AlfFilterShape& alfFilterShape, const AlfCovariance& covarFrame, AlfCoeff filterCoeffQuant[NUM_TALF_COEFF + 1], AlfClipIdx filterClipIdx[NUM_TALF_COEFF + 1], const int nonLinearFlag, const int bitDepth)
{
  std::fill_n( filterClipIdx, alfFilterShape.numCoeff, nonLinearFlag ? ALF_NUM_CLIP_VALS[toChannelType(compId)] / 2 : 0 );
  deriveCoeffQuant(filterClipIdx, filterCoeffQuant, covarFrame, alfFilterShape, bitDepth, nonLinearFlag);
}

double EncAdaptiveLoopFilter::getRecoDist(const PelUnitBuf &orgYuv, PelUnitBuf &recYuv, const ComponentID compId, const CodingStructure& cs)
{
  if (m_alfWSSD)
  {
    const Pel* org = orgYuv.get(compId).buf;
    const ptrdiff_t orgStride = orgYuv.get(compId).stride;
    const Pel* rec = recYuv.get(compId).buf;
    const ptrdiff_t recStride = recYuv.get(compId).stride;
    const Pel* orgLuma = orgYuv.get(COMPONENT_Y).buf;
    const ptrdiff_t orgLumaStride = orgYuv.get(COMPONENT_Y).stride;
    double dist = .0;
    for (int yPos = 0; yPos < (isLuma(compId) ? m_picHeight : m_picHeightChroma); yPos++)
    {
      for (int xPos = 0; xPos < (isLuma(compId) ? m_picWidth : m_picWidthChroma); xPos++)
      {
        const Pel* lumaPtr = orgLuma + (yPos << ::getComponentScaleY(compId, m_chromaFormat)) * orgLumaStride + (xPos << ::getComponentScaleX(compId, m_chromaFormat));
        double weight = m_lumaLevelToWeightPLUT[*lumaPtr];
        dist += weight* (rec[xPos] - org[xPos]) * (rec[xPos] - org[xPos]);
      }
      org += orgStride;
      rec += recStride;
    }
    return dist;
  }
  else
  {
    const int bd = cs.sps->getBitDepth(toChannelType(compId));
    return (double)m_sseCost->getDistPart(orgYuv.get(compId), recYuv.get(compId), bd, compId, DFunc::SSE);
  }
}

int EncAdaptiveLoopFilter::getOneTAlfRate(int nonLinearFlag, AlfCoeff coeff[NUM_TALF_COEFF + 1])
{
  const int numCoeff = NUM_TALF_COEFF;
  int bestCurBits = MAX_INT;
  for(int kCur = 0; kCur <= 1; kCur++)
  {
    int curBits = 0;
    curBits += 1; // 1-bit for alternative order-k
    curBits += ceilLog2(MAX_TALF_FILTER_SHAPE); // 1-bit shape index
    for (int cIdx = 0; cIdx < numCoeff; cIdx++)
    {
      curBits += lengthGolomb(coeff[cIdx], kCur);
      if (nonLinearFlag && coeff[cIdx])
      {
        curBits += 2;
      }
    }
    if(curBits < bestCurBits)
    {
      bestCurBits = curBits;
    }
  }

  return bestCurBits;
}

int EncAdaptiveLoopFilter::getSetTAlfRate(uint8_t filterCount, AlfCoeff bestCoeff[MAX_NUM_TALF_FILTERS][NUM_TALF_COEFF + 1], AlfCoeff coeff[NUM_TALF_COEFF + 1], int bestNonLinearFlag[MAX_NUM_TALF_FILTERS], int nonLinearFlag)
{
  int bits = 0;
  if ( filterCount > 0 )
  {
    int filterCountMinus1 = filterCount - 1;
    bits += lengthUvlc(filterCountMinus1);
    bits += ceilLog2(MAX_TALF_FILTER_SHAPE); // 1-bit shape index
    const int numCoeff = NUM_TALF_COEFF;
    for ( int fIdx = 0; fIdx <= filterCountMinus1; fIdx++ )
    {
      int bestCurBits = MAX_INT;
      AlfCoeff* c = (fIdx == filterCountMinus1) ? coeff : bestCoeff[fIdx];
      int nl = (fIdx == filterCountMinus1) ? nonLinearFlag : bestNonLinearFlag[fIdx];
      for(int kCur = 0; kCur <= 1; kCur++)
      {
        int curBits = 0;
        curBits += 1; // 1-bit for alternative order-k
        curBits += 2; // 2-bits for coefficient precision
        curBits += 1; // non-linear clip

        // bits for coefficients.
        for (int cIdx = 0; cIdx < numCoeff; cIdx++)
        {
          curBits += lengthGolomb(c[cIdx], kCur);
          if (nl && c[cIdx])
          {
            curBits += 2;
          }
        }
        if(curBits < bestCurBits)
        {
          bestCurBits = curBits;
        }
      }
      bits += bestCurBits;
    }
  }

  return bits;
}

void EncAdaptiveLoopFilter::setTAlfAPS( CodingStructure &cs, CandTALF& cand )
{
  auto talfSliceControl = cand.talfControl;
  cs.slice->setTAlfControl(talfSliceControl);
  if(!talfSliceControl.enabledFlag)
  {
    return;
  }
  if (talfSliceControl.newFilters)
  {
    CHECK(talfSliceControl.apsIds.size() < 1, "talfSliceControl.apsIds.size() < 1");
    int numAPS = int(talfSliceControl.apsIds.size());
    int newApsId = talfSliceControl.apsIds[numAPS - 1];
    APS* newAPS = m_talfApsMap->getPS(newApsId);
    if (newAPS == NULL)
    {
      newAPS = m_talfApsMap->allocatePS(newApsId);
      newAPS->setAPSId(newApsId);
      newAPS->setAPSType(ApsType::TALF);
    }
    CHECK(cand.params.size() != numAPS, "cand.params.size() != numAPS");
    CHECK(!cand.params[numAPS - 1].newFlag, "!cand.params[numAPS - 1].newFlag");
    newAPS->setTAlfAPSParam(cand.params[numAPS - 1]);
    newAPS->setTemporalId( cs.slice->getTLayer() );
    m_talfApsMap->setChangedFlag(newApsId);
    m_talfApsIdStart = newApsId; // --included
  }

  for(auto apsId : talfSliceControl.apsIds)
  {
    cs.slice->getTAlfAPSs()[apsId] = m_talfApsMap->getPS(apsId);
  }
  auto ctbControl = cand.talfCtbParam;
  for (int i = 0; i < m_numCTUsInPic; i++)
  {
    m_tAlfCtbControl[i] = ctbControl[i];
  }
}

AlfApsList EncAdaptiveLoopFilter::getAvailableTAlfApsIds(CodingStructure& cs, int& newApsId)
{
  APS** apss = cs.slice->getTAlfAPSs();
  for (int i = 0; i < TALF_CTB_MAX_NUM_APS; i++)
  {
    apss[i] = m_talfApsMap->getPS(i);
  }

  AlfApsList result;
  for(int curApsId = 0; curApsId < TALF_CTB_MAX_NUM_APS; curApsId++)
  {
    if (!cs.slice->isIntra() && !cs.slice->getPendingRasInit() && !cs.slice->isIDRorBLA())
    {
      APS* curAPS = cs.slice->getTAlfAPSs()[curApsId];
      if (curAPS && curAPS->getLayerId() == cs.slice->getPic()->layerId && curAPS->getTemporalId() <= cs.slice->getTLayer() && curAPS->getTAlfAPSParam().newFlag)
      {
        result.push_back(curApsId);
      }
    }
  }

  newApsId = m_talfApsIdStart - 1;
  if (newApsId < 0)
  {
    newApsId = TALF_CTB_MAX_NUM_APS - 1;
  }
  CHECK(newApsId >= TALF_CTB_MAX_NUM_APS, "Wrong APS index assignment in getAvailableTAlfAps");

  return result;
}
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
void EncAdaptiveLoopFilter::deriveCoeffQuantMultipleBitDepths(AlfClipIdx *filterClipp, const AlfCovariance& cov, const AlfFilterShape& shape, const bool optimizeClip, int filtIdx, double errorTabForce0Coeff[NUM_ALF_PRECISOIN][MAX_NUM_ALF_CLASSES][2], double lambda)
{
  const int numCoeff = shape.numCoeff;
  double cAc, bc, coeffDelta;
  static double cA[MAX_NUM_ALF_LUMA_COEFF];
#if JVET_AF0177_ALF_COV_FLOAT
  float     filterCoeff[MAX_NUM_ALF_LUMA_COEFF];
#else
  double    filterCoeff[MAX_NUM_ALF_LUMA_COEFF];
#endif

#if JVET_AD0222_ALF_RESI_CLASS
  cov.optimizeFilter( shape, filterClipp, filterCoeff, optimizeClip, m_enableLessClip );
#else
  cov.optimizeFilter( shape, filterClipp, filterCoeff, optimizeClip );
#endif

  char minCoeffBits = COEFF_SCALE_BITS, maxCoeffBits = COEFF_SCALE_BITS;
  if (m_encCfg->getUseAlfPrecision() == true)
  {
    minCoeffBits = MIN_ALF_PRECISOIN, maxCoeffBits = minCoeffBits + NUM_ALF_PRECISOIN - 1;
  }
 
  for (int bitDepth = minCoeffBits; bitDepth <= maxCoeffBits; bitDepth++)
  {
    int bitIdx = bitDepth - MIN_ALF_PRECISOIN;
    AlfCoeff factor = 1 << bitDepth;
    AlfCoeff maxValue = factor - 1;
    AlfCoeff minValue = -factor + 1;
    int filtIdxStore = filtIdx + bitIdx * MAX_NUM_ALF_CLASSES;
    roundFiltCoeff(m_filterCoeffSet[filtIdxStore], filterCoeff, numCoeff, factor);
    for (int i = 0; i < numCoeff - 1; i++)
    {
      m_filterCoeffSet[filtIdxStore][i] = std::min( maxValue, std::max( minValue, m_filterCoeffSet[filtIdxStore][i] ) );
    }
    m_filterCoeffSet[filtIdxStore][numCoeff - 1] = 0;

    int modified=1;
    double errRef = cov.calcErrorForCoeffs( filterClipp, m_filterCoeffSet[filtIdxStore], numCoeff, bitDepth );
    cov.calcInitErrorForCoeffs( &cAc, cA, &bc, filterClipp, m_filterCoeffSet[filtIdxStore], numCoeff, bitDepth );

    while( modified )
    {
      modified=0;
      for( int sign: {1, -1} )
      {
        double errMin = MAX_DOUBLE;
        int minInd = -1;
        coeffDelta = (double)-sign / (double)factor;

        for( int k = 0; k < numCoeff-1; k++ )
        {
          if(m_filterCoeffSet[filtIdxStore][k] - sign > maxValue || m_filterCoeffSet[filtIdxStore][k] - sign < minValue)
          {
            continue;
          }
          m_filterCoeffSet[filtIdxStore][k] -= sign;

          double error = cov.calcErrorForCoeffsDelta(cAc, cA, bc, filterClipp, m_filterCoeffSet[filtIdxStore], numCoeff, coeffDelta, k);
          if( error < errMin )
          {
            errMin = error;
            minInd = k;
          }
          m_filterCoeffSet[filtIdxStore][k] += sign;
        }
        if( errMin < errRef )
        {
          m_filterCoeffSet[filtIdxStore][minInd] -= sign;
          modified++;
          errRef = errMin;
          cov.updateErrorForCoeffsDelta(&cAc, cA, &bc, filterClipp, m_filterCoeffSet[filtIdxStore], numCoeff, coeffDelta, minInd);
        }
      }
    }
    errRef = cov.calcErrorForCoeffs(filterClipp, m_filterCoeffSet[filtIdxStore], numCoeff, bitDepth); 
    errorTabForce0Coeff[bitIdx][filtIdx][1] = errRef + cov.pixAcc;
  }
}
#endif
#if JVET_AK0123_ALF_COEFF_RESTRICTION
double EncAdaptiveLoopFilter::tryImproveCoeffQuant(AlfClipIdx* filterClipp, AlfCoeff* filterCoeffQuant, const AlfCovariance& cov, const AlfFilterShape& shape, const int bitDepth, const bool optimizeClip, double lambda)
{
  const int numCoeff = shape.numCoeff;
  double errRef = cov.calcErrorForCoeffs(filterClipp, filterCoeffQuant, numCoeff, bitDepth);
  int bitsRef = lengthFilterCoeffsOneFilter(shape, filterCoeffQuant);

  const int factor = 1 << bitDepth;
  const AlfCoeff maxValue = factor - 1;
  const AlfCoeff minValue = -factor + 1;

  double cAc, bc, coeffDelta = 0;
  static double cA[MAX_NUM_ALF_LUMA_COEFF];

  AlfCoeff tmpFilterCoef[MAX_NUM_ALF_LUMA_COEFF], curFilterCoef[MAX_NUM_ALF_LUMA_COEFF];

  std::vector<int> posIdx(numCoeff - 1);
  for (int i = 0; i < numCoeff - 1; i++)
  {
    posIdx[i] = i;
  }
  RandomGen gen;

  for (int saRun = 0; saRun < ALF_SA_RUNS_COUNT; saRun++)
  {
    for (int i = 0; i < numCoeff - 1; i++)
    {
      curFilterCoef[i] = filterCoeffQuant[i];
      tmpFilterCoef[i] = filterCoeffQuant[i];
    }
    curFilterCoef[numCoeff - 1] = 0;
    tmpFilterCoef[numCoeff - 1] = 0;
    double curError = cov.calcErrorForCoeffs(filterClipp, curFilterCoef, numCoeff, bitDepth);
    int curBits = lengthFilterCoeffsOneFilter(shape, curFilterCoef);
    cov.calcInitErrorForCoeffs(&cAc, cA, &bc, filterClipp, curFilterCoef, numCoeff, bitDepth);
    int iteration = 0, noChange = 0;
    while (noChange < numCoeff * ALF_SA_NON_IMPROVES_PER_PARAMETER_TO_STOP) {
      // move
      double error = curError;
      int posChanged = 0;
      std::copy_n(curFilterCoef, numCoeff, tmpFilterCoef);
      int curChangeCnt = ALF_SA_CHANGES_PER_ITERATION - (ALF_SA_CHANGES_PER_ITERATION > 1 ? (gen.nextRand() % 2) : 0);
      for (int j = 0; j < curChangeCnt; j++)
      {
        int idx = gen.nextRand() % (numCoeff - 1 - j);
        std::swap(posIdx[j], posIdx[j + idx]);
        int i = posIdx[j];
        int move = (gen.nextRand() % 2);
        move = move * 2 - 1;
        tmpFilterCoef[i] = curFilterCoef[i] + move;
        tmpFilterCoef[i] = std::max(tmpFilterCoef[i], minValue);
        tmpFilterCoef[i] = std::min(tmpFilterCoef[i], maxValue);
        if (tmpFilterCoef[i] != curFilterCoef[i])
        {
          posChanged++;
          coeffDelta = (double)(tmpFilterCoef[i] - curFilterCoef[i]) / (double)factor;
          error = cov.calcErrorForCoeffsDelta(cAc, cA, bc, filterClipp, tmpFilterCoef, numCoeff, coeffDelta, i);
          cov.updateErrorForCoeffsDelta(&cAc, cA, &bc, filterClipp, tmpFilterCoef, numCoeff, coeffDelta, i);
        }
      }
      if (posChanged == 0)
      {
        continue;
      }

      // decision
      double prob = 0;
      int bits = 0;
      if (lambda > 0)
      {
        bits = lengthFilterCoeffsOneFilter(shape, tmpFilterCoef);
        double curLambda = 2.0 / (1.0 + pow(iteration + 1, -0.5)) - 1;
        curLambda *= lambda;
        prob = (curError - error + curLambda * (curBits - bits));
      }
      else
      {
        prob = (curError - error);
      }
      prob = prob * pow(iteration + 1, 2);
      prob = exp(-prob);
      prob = 1.0 / (1.0 + prob);

      if (gen.nextBool(prob))
      {
        if (prob > 0.9)
        {
          noChange = 0;
        }
        curError = error;
        curBits = bits;
        std::copy_n(tmpFilterCoef, numCoeff, curFilterCoef);
      }
      else
      {
        for (int i = 0; i < numCoeff - 1; i++)
        {
          if (tmpFilterCoef[i] != curFilterCoef[i])
          {
            coeffDelta = (double)(-tmpFilterCoef[i] + curFilterCoef[i]) / (double)factor;
            tmpFilterCoef[i] = curFilterCoef[i];
            cov.updateErrorForCoeffsDelta(&cAc, cA, &bc, filterClipp, tmpFilterCoef, numCoeff, coeffDelta, i);
          }
        }
      }
      iteration++;
      noChange++;
    }

    curError = cov.calcErrorForCoeffs(filterClipp, tmpFilterCoef, numCoeff, bitDepth); // recalculate for computational stability

    if (curError + lambda * curBits < errRef + lambda * bitsRef)
    {
      errRef = curError;
      bitsRef = curBits;
      std::copy_n(curFilterCoef, numCoeff, filterCoeffQuant);
    }
  }

  return errRef;
}


double EncAdaptiveLoopFilter::tryImproveFilterCoeffs(AlfCovariance* cov, AlfCovariance* covMerged, AlfFilterShape& alfShape, AlfBankIdx* filterIndices, int numFilters, 
#if ALF_IMPROVEMENT
  bool nonLinear,
#endif
  int bitsNum, double lambda)
{
  double error = 0;
  AlfCovariance& tmpCov = covMerged[MAX_NUM_ALF_CLASSES];

  for (int filtIdx = 0; filtIdx < numFilters; filtIdx++)
  {
    tmpCov.reset();
    for (int classIdx = 0; classIdx < MAX_NUM_ALF_CLASSES; classIdx++)
    {
      if (filterIndices[classIdx] == filtIdx)
      {
        tmpCov += cov[classIdx];
      }
    }

    // Find coeffcients
    assert(alfShape.numCoeff == tmpCov.numCoeff);
    double curError = 0;
#if ALF_IMPROVEMENT
    curError = tmpCov.pixAcc + tryImproveCoeffQuant(m_filterClippSet[filtIdx + (bitsNum - MIN_ALF_PRECISOIN) * MAX_NUM_ALF_CLASSES], m_filterCoeffSet[filtIdx + (bitsNum - MIN_ALF_PRECISOIN) * MAX_NUM_ALF_CLASSES], tmpCov, alfShape, bitsNum, nonLinear, lambda);
#else
    curError = tmpCov.pixAcc + tryImproveCoeffQuant(m_filterClippSet[filtIdx + (bitsNum - MIN_ALF_PRECISOIN) * MAX_NUM_ALF_CLASSES], m_filterCoeffSet[filtIdx + (bitsNum - MIN_ALF_PRECISOIN) * MAX_NUM_ALF_CLASSES], tmpCov, alfShape, bitsNum, false, lambda);
#endif
    error += curError;
  }

  return error;
}

int EncAdaptiveLoopFilter::lengthFilterCoeffsOneFilter(const AlfFilterShape& alfShape, AlfCoeff* FilterCoeff)
{
  int iBits = 0;
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  for (int orderIdx = 0; orderIdx < alfShape.numOrder; orderIdx++)
  {
    iBits += getBestOrder(FilterCoeff, alfShape, orderIdx, 1, true);
  }
#else
  // Filter coefficients
  for (int i = 0; i < alfShape.numCoeff - 1; i++)
  {
    iBits += lengthUvlc(abs(FilterCoeff[i]));  // alf_coeff_chroma[altIdx][i]
    if (FilterCoeff[i] != 0)
    {
      iBits += 1;
    }
  }
#endif
  return iBits;
}
#endif
