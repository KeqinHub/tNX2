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

/** \file     EncAdaptiveLoopFilter.h
 \brief    estimation part of adaptive loop filter class (header)
 */

#ifndef __ENCADAPTIVELOOPFILTER__
#define __ENCADAPTIVELOOPFILTER__

#include "CommonLib/AdaptiveLoopFilter.h"
#include "CommonLib/ParameterSetManager.h"

#include "CABACWriter.h"
#include "EncCfg.h"
#if JVET_AK0065_TALF
#include "RdCost.h"

struct CandTALF
{
  double                       rate;
  TAlfControl                  talfControl;
  std::vector<TAlfCtbParam>    talfCtbParam;
  std::vector<TAlfFilterParam> params;
  
  CandTALF()
  {
    rate = 0;
    talfControl.reset();
    talfCtbParam.clear();
    params.clear();
  }
};
#endif

#if JVET_AK0123_ALF_COEFF_RESTRICTION
#include <inttypes.h>
#include <unordered_set>
// Parameters for Simulated Annealing (SA)
static const int ALF_SA_SOLUTION_POOL_SIZE_MIN = 3; // the number of (best known) solutions used as starting points
static const int ALF_SA_SOLUTION_POOL_SIZE_MAX = 8;
static const int ALF_SA_RUNS_COUNT = 100; // how many times the full SA-process (from a start point until it converges) is tried
static const int ALF_SA_NON_IMPROVES_PER_PARAMETER_TO_STOP = 8; // ALF_SA_NON_IMPROVES_PER_PARAMETER_TO_STOP * parametersNumber is the number of non-improving iterations that has to happen before SA run is stopped
static const int ALF_SA_CHANGES_PER_ITERATION = 3; // the maximal number of changed parameters in one iteration

/*
* Presudo-random number generator based on XoShiRo.
*/
class RandomGen
{
private:
  uint64_t state[4];

public:
  RandomGen()
  {
    {
      state[0] = 3780342784249958894ull;
      state[1] = 6804200696383934958ull;
      state[2] = 7225962928618213870ull;
      state[3] = 7542320113583526382ull;
    }
  }

  uint64_t cyclicShiftLeft(const uint64_t x, int k)
  {
    return (x << k) | (x >> (64 - k));
  }

  uint64_t nextRand()
  {
    uint64_t result = cyclicShiftLeft(state[0] + state[3], 23) + state[0];
    uint64_t tempState = state[1] << 17;
    state[2] ^= state[0];
    state[3] ^= state[1];
    state[1] ^= state[2];
    state[0] ^= state[3];
    state[2] ^= tempState;
    state[3] = cyclicShiftLeft(state[3], 45);
    return result;
  }

  bool nextBool(double trueProbability)
  {
    uint64_t coin = nextRand() >> 32;
    uint64_t bound = uint64_t(trueProbability * (1ull << 32));
    return coin < bound;
  }
};
#endif

struct AlfCovariance
{
  static constexpr int MAX_ALF_NUM_CLIP_VALS = AdaptiveLoopFilter::MAX_ALF_NUM_CLIP_VALS;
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
  std::vector<float> data;
#else
  std::vector<double> data;
#endif
  ptrdiff_t offsetE;
  ptrdiff_t stridey;

  int numCoeff;
  int    numBins;
#if JVET_AF0177_ALF_COV_FLOAT
  float pixAcc;
#else
  double pixAcc;
#endif

  size_t sizeY() const { return offsetE; }
  size_t sizeE() const { return data.size() - offsetE; }

  ptrdiff_t getOffsetY(ptrdiff_t i, ptrdiff_t j) const { return stridey * i + j; }

  ptrdiff_t getOffsetEfast(ptrdiff_t i, ptrdiff_t j, ptrdiff_t k, ptrdiff_t l) const
  {
    const ptrdiff_t v0 = getOffsetY(i, k);
    const ptrdiff_t v1 = getOffsetY(j, l);

    assert(v1 <= v0);

    return offsetE + (v0 * (v0 + 1) >> 1) + v1;
  }

  ptrdiff_t getOffsetE(ptrdiff_t i, ptrdiff_t j, ptrdiff_t k, ptrdiff_t l) const
  {
    const ptrdiff_t v0 = getOffsetY(i, k);
    const ptrdiff_t v1 = getOffsetY(j, l);

    return offsetE + (v1 <= v0 ? (v0 * (v0 + 1) >> 1) + v1 : (v1 * (v1 + 1) >> 1) + v0);
  }

#if JVET_AF0177_ALF_COV_FLOAT
  float       &y(ptrdiff_t i, ptrdiff_t j) { return data[getOffsetY(i, j)]; }
  const float &y(ptrdiff_t i, ptrdiff_t j) const { return data[getOffsetY(i, j)]; }

  float       &E(ptrdiff_t i, ptrdiff_t j, ptrdiff_t k, ptrdiff_t l) { return data[getOffsetE(i, j, k, l)]; }
  const float &E(ptrdiff_t i, ptrdiff_t j, ptrdiff_t k, ptrdiff_t l) const { return data[getOffsetE(i, j, k, l)]; }
#else
  double&       y(ptrdiff_t i, ptrdiff_t j) { return data[getOffsetY(i, j)]; }
  const double& y(ptrdiff_t i, ptrdiff_t j) const { return data[getOffsetY(i, j)]; }

  double&       E(ptrdiff_t i, ptrdiff_t j, ptrdiff_t k, ptrdiff_t l) { return data[getOffsetE(i, j, k, l)]; }
  const double& E(ptrdiff_t i, ptrdiff_t j, ptrdiff_t k, ptrdiff_t l) const { return data[getOffsetE(i, j, k, l)]; }
#endif

  AlfCovariance() {}
  ~AlfCovariance() {}

  void create(int size, int _numBins)
  {
    numCoeff = size;
    numBins  = _numBins;
    const int numCols = numCoeff * numBins;
    stridey           = numCoeff;
    offsetE           = stridey * numBins;
    data.resize(offsetE + (numCols * (numCols + 1) >> 1));
#if JVET_AF0177_ALF_COV_FLOAT
    std::fill(data.begin(), data.end(), 0.0f);
#else
    std::fill(data.begin(), data.end(), 0.0);
#endif
  }
  void destroy()
  {
  }

  void reset()
  {
    pixAcc = 0;
#if JVET_AF0177_ALF_COV_FLOAT
    std::fill(data.begin(), data.end(), 0.0f);
#else
    std::fill(data.begin(), data.end(), 0.0);
#endif
  }

  void reset(int _numBins)
  {
    numBins = _numBins;
    reset();
  }

  const AlfCovariance& operator=( const AlfCovariance& src )
  {
    numCoeff = src.numCoeff;
    numBins  = src.numBins;
    data     = src.data;
    stridey  = src.stridey;
    offsetE  = src.offsetE;
    pixAcc   = src.pixAcc;

    return *this;
  }

  bool sameSizeAs(const AlfCovariance& x) { return x.numCoeff == numCoeff && x.numBins == numBins; }

  void add( const AlfCovariance& lhs, const AlfCovariance& rhs )
  {
    numCoeff = lhs.numCoeff;
    numBins = lhs.numBins;
    CHECK(!sameSizeAs(lhs), "AlfCovariance size mismatch");
    CHECK(!sameSizeAs(rhs), "AlfCovariance size mismatch");

    for (ptrdiff_t i = 0; i < data.size(); i++)
    {
      data[i] = lhs.data[i] + rhs.data[i];
    }
    pixAcc = lhs.pixAcc + rhs.pixAcc;
  }

  const AlfCovariance& operator+= ( const AlfCovariance& src )
  {
    CHECK(src.numCoeff != numCoeff, "AlfCovariance size mismatch");
    // There may be a case where we accumulate only bin #0
    CHECK(src.numBins != numBins && numBins != 1, "AlfCovariance size mismatch");

    for (ptrdiff_t i = 0; i < sizeY(); i++)
    {
      data[i] += src.data[i];
    }

    if (src.numBins != numBins)
    {
      // numBins == 1 (see CHECK above)
      for (ptrdiff_t i = 0; i < numCoeff; i++)
      {
        for (ptrdiff_t j = 0; j <= i; j++)
        {
          data[getOffsetEfast(0, 0, i, j)] += src.data[src.getOffsetEfast(0, 0, i, j)];
        }
      }
    }
    else
    {
      for (ptrdiff_t i = 0; i < sizeE(); i++)
      {
        data[offsetE + i] += src.data[src.offsetE + i];
      }
    }

    pixAcc += src.pixAcc;

    return *this;
  }

  const AlfCovariance& operator-= ( const AlfCovariance& src )
  {
    CHECK(src.numCoeff != numCoeff, "AlfCovariance size mismatch");
    // There may be a case where we accumulate only bin #0
    CHECK(src.numBins != numBins && numBins != 1, "AlfCovariance size mismatch");

    for (ptrdiff_t i = 0; i < sizeY(); i++)
    {
      data[i] -= src.data[i];
    }
    if (src.numBins != numBins)
    {
      // numBins == 1 (see CHECK above)
      for (ptrdiff_t i = 0; i < numCoeff; i++)
      {
        for (ptrdiff_t j = 0; j <= i; j++)
        {
          data[getOffsetEfast(0, 0, i, j)] -= src.data[src.getOffsetEfast(0, 0, i, j)];
        }
      }
    }
    else
    {
      for (ptrdiff_t i = 0; i < sizeE(); i++)
      {
        data[offsetE + i] -= src.data[src.offsetE + i];
      }
    }

    pixAcc -= src.pixAcc;

    return *this;
  }

  void setEyFromClip(const AlfClipIdx* clip, TE _E, Ty _y, int size) const
  {
    CHECK(size != numCoeff, "AlfCovariance size mismatch");

    for (ptrdiff_t k = 0; k < size; k++)
    {
      _y[k] = y(clip[k], k);
      // Upper triangular
      for (ptrdiff_t l = k; l < size; l++)
      {
        _E[k][l] = E(clip[k], clip[l], k, l);
      }
    }
  }
#if JVET_AF0177_ALF_COV_FLOAT
  double optimizeFilter(const AlfClipIdx* clip, Ty f, int size) const
#else
  double optimizeFilter(const AlfClipIdx* clip, double* f, int size) const
#endif
  {
    gnsSolveByChol( clip, f, size );
    return calculateError( clip, f );
  }
#if JVET_AF0177_ALF_COV_FLOAT
  double optimizeFilter(const AlfFilterShape& alfShape, AlfClipIdx* clip, Ty f, bool optimize_clip
#if JVET_AD0222_ALF_RESI_CLASS
    , bool enableLessClip
#endif
  ) const;
#else
  double optimizeFilter(const AlfFilterShape& alfShape, AlfClipIdx* clip, double* f, bool optimizeClip
#if JVET_AD0222_ALF_RESI_CLASS
    , bool enableLessClip
#endif
  ) const;
#endif
  double optimizeFilterClip(const AlfFilterShape& alfShape, AlfClipIdx* clip
#if JVET_AD0222_ALF_RESI_CLASS
    , bool enableLessClip
#endif
  ) const
  {
    Ty f;
    return optimizeFilter(alfShape, clip, f, true
#if JVET_AD0222_ALF_RESI_CLASS
    , enableLessClip
#endif
    );
  }

  double calculateError(const AlfClipIdx* clip) const;
#if JVET_AF0177_ALF_COV_FLOAT
  double calculateError(const AlfClipIdx* clip, const Ty coeff) const
#else
  double calculateError(const AlfClipIdx* clip, const double* coeff) const
#endif
  {
    return calculateError(clip, coeff, numCoeff);
  }

  void calcInitErrorForCoeffs(double *cAc, double *cA, double *bc, const AlfClipIdx *clip, const AlfCoeff *coeff, const int numCoeff, const int fractionalBits) const;
  void updateErrorForCoeffsDelta(double *cAc, double *cA, double *bc, const AlfClipIdx *clip, const AlfCoeff *coeff, const int numCoeff, double delta, int modInd) const;
  double calcErrorForCoeffsDelta(double cAc, double *cA, double bc, const AlfClipIdx *clip, const AlfCoeff *coeff, const int numCoeff, double delta, int modInd) const;
#if JVET_AF0177_ALF_COV_FLOAT
  double calculateError(const AlfClipIdx* clip, const Ty coeff, const int numCoeff) const;
#else
  double calculateError(const AlfClipIdx* clip, const double* coeff, const int numCoeff) const;
#endif
  double calcErrorForCoeffs(const AlfClipIdx* clip, const AlfCoeff* coeff, const int numCoeff,
                            const int fractionalBits) const;
  double calcErrorForCcAlfCoeffs(const int16_t *coeff, const int numCoeff, const int bitDepth) const;

  void getClipMax(const AlfFilterShape& alfShape, AlfClipIdx* clip_max) const;
  void reduceClipCost(const AlfFilterShape& alfShape, AlfClipIdx* clip) const;
#if JVET_AF0177_ALF_COV_FLOAT
  int  gnsSolveByChol( TE LHS, Ty rhs, Ty x, int numEq ) const;
#else
  int  gnsSolveByChol( TE LHS, double* rhs, double *x, int numEq ) const;
#endif

private:
  // Cholesky decomposition
#if JVET_AF0177_ALF_COV_FLOAT
  int  gnsSolveByChol( const AlfClipIdx* clip, Ty x, int numEq ) const;
  void gnsBacksubstitution( TE R, Ty z, int size, Ty A ) const;
  void gnsTransposeBacksubstitution(TE U, Ty rhs, Ty x, int order) const;
#else
  int  gnsSolveByChol(const AlfClipIdx* clip, double* x, int numEq) const;
  void gnsBacksubstitution( TE R, double* z, int size, double* A ) const;
  void gnsTransposeBacksubstitution( TE U, double* rhs, double* x, int order ) const;
#endif
  int  gnsCholeskyDec( TE inpMatr, TE outMatr, int numEq ) const;
};

class EncAdaptiveLoopFilter : public AdaptiveLoopFilter
{
public:
  void setAlfWSSD(bool alfWSSD) { m_alfWSSD = alfWSSD; }
  void setLumaLevelWeightTable(const std::vector<double> &weightTable) { m_lumaLevelToWeightPLUT = weightTable; }

private:
  bool                m_alfWSSD{ false };
  std::vector<double> m_lumaLevelToWeightPLUT;

  const EncCfg*          m_encCfg;

  static inline void clipALFEnc(Pel ELocal[MAX_ALF_NUM_CLIP_VALS], const Pel* clipVal, int numBins, const Pel ref, Pel val0, Pel val1)
  {
    val0 = val0 - ref;
    val1 = val1 - ref;

    ELocal[0] += val0 + val1;
    for (int i = 1;i < numBins; i++)
    {
      ELocal[i] += Clip3<Pel>(-clipVal[i], +clipVal[i], val0) + Clip3<Pel>(-clipVal[i], +clipVal[i], val1);
    }
  }
  static inline void clipALFEnc(Pel ELocal[MAX_ALF_NUM_CLIP_VALS], const Pel* clipVal, int numBins, const Pel ref, Pel val)
  {
    val = val - ref;

    ELocal[0] = val;
    for (int i = 1;i < numBins; i++)
    {
      ELocal[i] = Clip3<Pel>(-clipVal[i], +clipVal[i], val);
    }
  }
#if ALF_IMPROVEMENT
  double                 m_unFiltDistCompnent[MAX_NUM_COMPONENT];
  bool classChanged[MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_CLASSES];
  AlfClipIdx clipHistory[MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF];
  double errorHistory[MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_CLASSES];
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  int                    m_bestFixedFilterIdx[MAX_NUM_COMPONENT] = { -1, -1, -1 };
  double                 *m_distCtbApsLuma[ALF_CTB_MAX_NUM_APS][ALF_MAX_NUM_ALTERNATIVES_LUMA][NUM_FIX_CANDIDATES];
  double                 *m_distCtbLumaNewFilt[ALF_MAX_NUM_ALTERNATIVES_LUMA][NUM_FIX_CANDIDATES];
  double                 *m_ctbDistortionFixedFilter[ALF_NUM_FIXED_FILTER_SETS][NUM_FIX_CANDIDATES];
  int                    numFixedFilters(const EncCfg* encCfg, AlfFilterType filterType)
  {
    return (encCfg->getALFAllowPredefinedFilters() && !encCfg->getALFAllowPredefinedFiltersFast()) ? AdaptiveLoopFilter::numFixedFilters(filterType) : 1;
  }
  int                    numFixedFilters(const EncCfg* encCfg)
  {
    return (encCfg->getALFAllowPredefinedFilters() && !encCfg->getALFAllowPredefinedFiltersFast()) ? NUM_FIX_CANDIDATES : 1;
  }
#else
  double                 *m_distCtbApsLuma[ALF_CTB_MAX_NUM_APS][ALF_MAX_NUM_ALTERNATIVES_LUMA];
  double                 *m_distCtbLumaNewFilt[ALF_MAX_NUM_ALTERNATIVES_LUMA];
  double                 *m_ctbDistortionFixedFilter[ALF_NUM_FIXED_FILTER_SETS];
#endif
#else
  double                 *m_ctbDistortionFixedFilter;
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  AlfCovariance****       m_alfCovariance[MAX_NUM_COMPONENT];          // [compIdx][shapeIdx][ctbAddr][fixedFilterSetIdx * ALF_NUM_CLASSIFIER + classifierIdx][classIdx]
#else
  AlfCovariance***       m_alfCovariance[MAX_NUM_COMPONENT];          // [compIdx][shapeIdx][ctbAddr][classIdx]
#endif
  EnumArray<AlfCovariance **, ChannelType> m_alfCovarianceFrame;   // [CHANNEL][shapeIdx][lumaClassIdx/chromaAltIdx]
  AlfCovariance**                          m_alfCovarianceCcAlf[2];        // [compIdx-1][shapeIdx][ctbAddr]
  AlfCovariance*                           m_alfCovarianceFrameCcAlf[2];   // [compIdx-1][shapeIdx]

  //for RDO
  AlfParam               m_alfParamTemp;
#if JVET_AK0065_TALF
  ParameterSetMap<APS>*  m_talfApsMap;
#endif
  ParameterSetMap<APS>*  m_apsMap;
  AlfCovariance          m_alfCovarianceMerged[ALF_NUM_OF_FILTER_TYPES][MAX_NUM_ALF_CLASSES + 2];
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  AlfClipIdx m_alfClipMerged[ALF_NUM_OF_FILTER_TYPES][NUM_ALF_PRECISOIN][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF];
#else
  AlfClipIdx m_alfClipMerged[ALF_NUM_OF_FILTER_TYPES][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF];
#endif
  CABACWriter*           m_CABACEstimator;
  CtxPool               *m_ctxPool;
  double                 m_lambda[MAX_NUM_COMPONENT];

  AlfCoeff**             m_filterCoeffSet;   // [lumaClassIdx/chromaAltIdx][coeffIdx]
  AlfClipIdx**           m_filterClippSet;   // [lumaClassIdx/chromaAltIdx][coeffIdx]
  AlfBankIdx             m_filterIndices[MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_CLASSES];

  EnumArray<unsigned, ChannelType> m_bitsNewFilter;

  int                    m_apsIdStart;
#if JVET_AK0065_TALF
  int                    m_talfApsIdStart;
#endif
  double                 *m_ctbDistortionUnfilter[MAX_NUM_COMPONENT];
  std::vector<AlfMode>    m_indexTmpVec[MAX_NUM_COMPONENT];
  AlfMode                *m_indexTmp[MAX_NUM_COMPONENT];
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
  AlfMode                *m_indexTmp1;
#endif
  AlfParam               m_alfParamTempNL;
#if !JVET_AE0139_ALF_IMPROVED_FIXFILTER
  AlfClipIdx              m_clipDefaultEnc[MAX_NUM_ALF_LUMA_COEFF];
#endif
  AlfCoeff                m_filterTmp[MAX_NUM_ALF_LUMA_COEFF];
  AlfClipIdx              m_clipTmp[MAX_NUM_ALF_LUMA_COEFF];

  int m_apsIdCcAlfStart[2];

  AlfCoeff               m_bestFilterCoeffSet[MAX_NUM_CC_ALF_FILTERS][MAX_NUM_CC_ALF_CHROMA_COEFF];
  bool                   m_bestFilterIdxEnabled[MAX_NUM_CC_ALF_FILTERS];
  uint8_t                m_bestFilterCount;
  uint8_t*               m_trainingCovControl;
  Pel*                   m_bufOrigin;
  PelBuf*                m_buf;
  uint64_t*              m_trainingDistortion[MAX_NUM_CC_ALF_FILTERS];    // for current block size
  uint64_t*              m_lumaSwingGreaterThanThresholdCount;
  uint64_t*              m_chromaSampleCountNearMidPoint;
  uint8_t*               m_filterControl;         // current iterations filter control
  uint8_t*               m_bestFilterControl;     // best saved filter control
  int                    m_reuseApsId[2];
  bool                   m_limitCcAlf;
#if JVET_AD0222_ALF_RESI_CLASS
  bool                   m_enableLessClip;
#endif
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
  bool                   m_isLowDelayConfig;
  bool                   m_reuseCondition;
#endif
#if JVET_AK0121_LOOPFILTERS_OFFSET_REFINEMENT
  PelStorage             m_offsetRefine;
#endif
#if JVET_AI0084_ALF_RESIDUALS_SCALING
  ScaleAlfEnc            m_scaleAlfEncParam[ALF_CTB_MAX_NUM_APS][ALF_MAX_NUM_ALTERNATIVES_LUMA];
#endif
public:
  EncAdaptiveLoopFilter();
  virtual ~EncAdaptiveLoopFilter() {}
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_AK0065_TALF
  static int lengthGolomb(int coeffVal, int k, bool signed_coeff = true);
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  static int getBestOrder(AlfCoeff* coeff, AlfFilterShape filterShape, int orderIdx, int numFilter, bool returnBits = false);
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  int getCoeffBits(AlfCoeff** coeff, AlfFilterShape filterShape, int orderIdx, int numFilter, char bitIdx, bool* codedVarBins, bool returnBits);
#else
  int getCoeffBits(AlfCoeff** coeff, AlfFilterShape filterShape, int orderIdx, int numFilter, bool* codedVarBins, bool returnBits);
#endif
  template<bool alfWSSD>
  void  initDistortion( CodingStructure& cs );
#else
  void  initDistortion();
#endif
#if JVET_AK0121_LOOPFILTERS_OFFSET_REFINEMENT
  PelUnitBuf callOffsetRefineBuf() { return m_offsetRefine; }
  bool calcOffsetRefinementOnOff( CodingStructure& cs, PelUnitBuf& src0, PelUnitBuf& src1, PelUnitBuf& src2, int& refineIdx );
#endif
  int   getAvailableApsIdsLuma(CodingStructure &cs);
  void  alfEncoderCtb(CodingStructure& cs, AlfParam& alfParamNewFilters
#if ENABLE_QPA
    , const double lambdaChromaWeight
#endif
  );
#if JVET_AI0084_ALF_RESIDUALS_SCALING
  ScaleAlfEnc* getAlfScaleEncPtr( const int apsId, const int altNum ) { return &m_scaleAlfEncParam[apsId][altNum]; }
  ScaleAlfEnc& getAlfScaleEnc( const int apsId, const int altNum ) { return m_scaleAlfEncParam[apsId][altNum]; }
  void         alfCorrection( CodingStructure& cs, const PelUnitBuf& origBuf, const PelUnitBuf& recExtBuf, bool mode=false );
  void         alfCorrectionChroma( CodingStructure& cs, PelUnitBuf& recYuvSao );
#endif
#if JVET_AL0153_ALF_CCCM
  PelUnitBuf*  m_newOrgBuf;
  void         setNewOrgBuf(PelUnitBuf* newOrgBuf) { m_newOrgBuf = newOrgBuf; }
#endif
  void   alfReconstructor(CodingStructure& cs, const PelUnitBuf& recExtBuf);
  void ALFProcess(CodingStructure& cs, const double *lambdas
#if ENABLE_QPA
    , const double lambdaChromaWeight
#endif
    , Picture* pcPic, uint32_t numSliceSegments
  );
  int getNewCcAlfApsId(CodingStructure &cs, int cIdx);
  void initCABACEstimator(CABACEncoder *cabacEncoder, CtxPool *ctxPool, Slice *pcSlice, ParameterSetMap<APS> *apsMap
#if JVET_AK0065_TALF
  , ParameterSetMap<APS>* talfApsMap
#endif
);
  void create(const EncCfg* encCfg, const int picWidth, const int picHeight, const ChromaFormat chromaFormatIdc,
              const int maxCUWidth, const int maxCUHeight, const int maxCUDepth, const BitDepths& inputBitDepth,
              const BitDepths& internalBitDepth
              , const SPS* sps
#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF || JVET_AD0222_ALF_RESI_CLASS || JVET_AJ0188_CODING_INFO_CLASSIFICATION
             , bool createEncData
#endif
  );
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  void destroy(bool destroyEncData = false);
#else
  void destroy();
#endif
  void setApsIdStart( int i) { m_apsIdStart = i; }
#if JVET_AK0065_TALF
  void setTalfApsIdStart(int i) { m_talfApsIdStart = i; }
#endif
  bool m_lumaNewAps;
  double m_lambdaFactor;
  void setLambdaFactor( CodingStructure &cs, const int chromaHisApsNums, const bool m_lumaNewAps){ m_lambdaFactor = (cs.sps->getALFOptEnabledFlag() && chromaHisApsNums < ALF_HISAPSNUM_LIMITED && cs.slice->getSliceType() != I_SLICE && m_lumaNewAps == 1) ? ALF_CHROMA_LAMBDA_SCALE_LOW : 1.0 ;};

private:
  void firstPass(CodingStructure &cs, AlfParam &alfParam, const PelUnitBuf &orgUnitBuf, const PelUnitBuf &recExtBuf,
                 const PelUnitBuf &recBuf, const ChannelType channel
#if ENABLE_QPA
                 ,
                 const double lambdaChromaWeight = 0.0
#endif
  );

  void   copyAlfParam( AlfParam& alfParamDst, AlfParam& alfParamSrc, ChannelType channel );
#if ALF_IMPROVEMENT
  void   getDistApsFilter( CodingStructure& cs, const AlfApsList& apsIds );
  void   getDistNewFilter( AlfParam& alfParam );
  void   getFrameStats(ChannelType channel, int shapeIdx, int altIdx
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
    , int fixedFilterSetIdx
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
    , int classifierIdx
#endif
  );
  double mergeFiltersAndCost(AlfParam& alfParam, AlfFilterShape& alfShape, AlfCovariance* covFrame, AlfCovariance* covMerged, 
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
     AlfClipIdx clipMerged[NUM_ALF_PRECISOIN][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF],
#else
     AlfClipIdx clipMerged[MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF], 
#endif
      int& coeffBitsFinal, int altIdx
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
    , int classifierIdx, int numFiltersLinear
#endif
#if JVET_AK0123_ALF_COEFF_RESTRICTION
    , bool tryImproveBySA
#endif
  );
#else
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  double mergeFiltersAndCost(AlfParam& alfParam, AlfFilterShape& alfShape, AlfCovariance* covFrame, AlfCovariance* covMerged, AlfClipIdx clipMerged[NUM_ALF_PRECISOIN][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF], int& coeffBitsFinal);
#else
  double mergeFiltersAndCost(AlfParam& alfParam, AlfFilterShape& alfShape, AlfCovariance* covFrame, AlfCovariance* covMerged, AlfClipIdx clipMerged[MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF], int& coeffBitsFinal);
#endif
  void   getFrameStats(ChannelType channel, int shapeIdx);
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  void   getFrameStat(AlfCovariance *frameCov, AlfCovariance ***ctbCov, AlfMode *ctbEnableFlags, const int numClasses, int altIdx, int fIdx);
#else
  void   getFrameStat(AlfCovariance *frameCov, AlfCovariance **ctbCov, AlfMode *ctbEnableFlags, const int numClasses, int altIdx);
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  template<bool alfWSSD, bool reuse>
#endif
  void   deriveStatsForFiltering( PelUnitBuf& orgYuv, PelUnitBuf& recYuv, CodingStructure& cs );
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  void   deriveBestFixedFilterIdx( PelUnitBuf& orgYuv, CodingStructure& cs );
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER || JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  template<bool m_alfWSSD, bool reuse>
#endif
  void   getBlkStats(AlfCovariance **alfCovariace, const AlfFilterShape &shape, AlfClassifier ***classifier, Pel *org, const ptrdiff_t orgStride, const Pel *orgLuma, const ptrdiff_t orgLumaStride, Pel *rec, const ptrdiff_t recStride, Pel *beforeDb, const ptrdiff_t beforeDbStride, Pel *bufF0, const ptrdiff_t bufF0Stride, Pel *bufF1, const ptrdiff_t bufF1Stride
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
    , Pel* bufGauss, const ptrdiff_t bufGaussStride
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
    , const Pel* resi, const ptrdiff_t resiStride
#endif
    , const CompArea &areaDst, const CompArea &area, const ChannelType channel, int fixedFilterSetIdx, bool isIntra);
  void calcCovariance(Pel ELocal[MAX_NUM_ALF_LUMA_COEFF][MAX_ALF_NUM_CLIP_VALS], const Pel *rec, const ptrdiff_t stride, const Pel *beforeDb, const ptrdiff_t beforeDbStride, const Pel *bufF0, const ptrdiff_t bufF0Stride, const Pel *bufF1, const ptrdiff_t bufF1Stride
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
    , Pel* bufGauss, const ptrdiff_t bufGaussStride
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
    , const Pel* resi, const ptrdiff_t resiStride
#endif
    , const AlfFilterShape &shape, const int transposeIdx, const ChannelType channel);
#else
  void   getBlkStats(AlfCovariance *alfCovariace, const AlfFilterShape &shape, AlfClassifier **classifier, Pel *org,
                     const ptrdiff_t orgStride, const Pel *orgLuma, const ptrdiff_t orgLumaStride, Pel *rec,
                     const ptrdiff_t recStride, const CompArea &areaDst, const CompArea &area, const ChannelType channel
#if !ALF_IMPROVEMENT
    , int vbCTUHeight, int vbPos
#endif
  );
  void calcCovariance(Pel ELocal[MAX_NUM_ALF_LUMA_COEFF][MAX_ALF_NUM_CLIP_VALS], const Pel *rec, const ptrdiff_t stride, const AlfFilterShape &shape, const int transposeIdx, const ChannelType channel
#if! ALF_IMPROVEMENT
    , int vbDistance
#endif
  );
#endif
  void   deriveStatsForCcAlfFiltering(const PelUnitBuf& orgYuv, const PelUnitBuf& recYuv, const int compIdx,
                                      const int maskStride, CodingStructure& cs);
  void   getBlkStatsCcAlf(AlfCovariance &alfCovariance, const AlfFilterShape &shape, const PelUnitBuf &orgYuv,
                          const PelUnitBuf &recYuv, const UnitArea &areaDst, const UnitArea &area,
                          const ComponentID compID, const int yPos
#if JVET_AI0166_CCALF_CHROMA_SAO_INPUT || JVET_AI0084_ALF_RESIDUALS_SCALING
                          , const PelUnitBuf &recYuvAflterAlf
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
                          , const PelUnitBuf& srcCrossChroma
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
                          , const PelUnitBuf& resiYuv
#endif
                         );
  void   calcCovarianceCcAlf(Pel ELocal[MAX_NUM_CC_ALF_CHROMA_COEFF][1], const Pel *rec, const ptrdiff_t stride,
                             const AlfFilterShape &shape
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
                            );
  void   mergeClasses(const AlfFilterShape& alfShape, AlfCovariance* cov, AlfCovariance* covMerged, AlfClipIdx clipMerged[MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF], const int numClasses, AlfBankIdx filterIndices[MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_CLASSES]
#if ALF_IMPROVEMENT
    , bool nonLinearFlag
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
    , int mergedPair[MAX_NUM_ALF_CLASSES][2] 
#endif
  );

  double getFilterCoeffAndCost(CodingStructure &cs, double distUnfilter, ChannelType channel, bool bReCollectStat, int shapeIdx, int &coeffBits, 
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
    int fixedFilterSetIdx, 
#endif
#if JVET_AK0123_ALF_COEFF_RESTRICTION
    bool tryImproveBySA,
#endif
    bool onlyFilterCost = false);
#if ALF_IMPROVEMENT
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  double deriveFilterCoeffs(AlfCovariance* cov, AlfCovariance* covMerged, AlfClipIdx clipMerged[NUM_ALF_PRECISOIN][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF], AlfFilterShape& alfShape, AlfBankIdx* filterIndices, int numFilters, double errorTabForce0Coeff[NUM_ALF_PRECISOIN][MAX_NUM_ALF_CLASSES][2], AlfParam& alfParam, bool nonLinearFlag
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
    , int classifierIdx, bool isMaxNum, int mergedPair[MAX_NUM_ALF_CLASSES][2], AlfCoeff mergedCoeff[NUM_ALF_PRECISOIN][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF], double mergedErr[NUM_ALF_PRECISOIN][MAX_NUM_ALF_CLASSES]
#endif
  );
  void deriveCoeffQuantMultipleBitDepths(AlfClipIdx* filterClipp, const AlfCovariance& cov, const AlfFilterShape& shape, const bool optimizeClip, int filtIdx, double errorTabForce0Coeff[NUM_ALF_PRECISOIN][MAX_NUM_ALF_CLASSES][2], double lambda);
  int    deriveFilterCoefficientsPredictionMode(AlfFilterShape& alfShape, AlfCoeff** filterSet, const int numFilters, bool nonLinearFlag, char bitIdx);
  double getDistForce0(AlfFilterShape& alfShape, const int numFilters, double errorTabForce0Coeff[MAX_NUM_ALF_CLASSES][2], bool* codedVarBins, bool nonLinearFlag, char bitIdx);
  int getCostFilterCoeffForce0(AlfFilterShape& alfShape, AlfCoeff** pDiffQFilterCoeffIntPP, const int numFilters, bool* codedVarBins, bool nonLinearFlag, char bitIdx);
#else
  double deriveFilterCoeffs(AlfCovariance* cov, AlfCovariance* covMerged, AlfClipIdx clipMerged[MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF], AlfFilterShape& alfShape, AlfBankIdx* filterIndices, int numFilters, double errorTabForce0Coeff[MAX_NUM_ALF_CLASSES][2], AlfParam& alfParam, bool nonLinearFlag
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
    , int classifierIdx, bool isMaxNum, int mergedPair[MAX_NUM_ALF_CLASSES][2], AlfCoeff mergedCoeff[MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF], double mergedErr[MAX_NUM_ALF_CLASSES]
#endif
  );
  int    deriveFilterCoefficientsPredictionMode(AlfFilterShape& alfShape, AlfCoeff** filterSet, const int numFilters, bool nonLinearFlag);
  double getDistForce0( AlfFilterShape& alfShape, const int numFilters, double errorTabForce0Coeff[MAX_NUM_ALF_CLASSES][2], bool* codedVarBins, bool nonLinearFlag );
  int getCostFilterCoeffForce0(AlfFilterShape& alfShape, AlfCoeff** pDiffQFilterCoeffIntPP, const int numFilters, bool* codedVarBins, bool nonLinearFlag);
#endif
  int    getNonFilterCoeffRate( AlfParam& alfParam, int altIdx );
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  double getFilteredDistortion( AlfCovariance* cov, const int numClasses, const int numFiltersMinus1, const int numCoeff, int altIdx, int coeffBits );
#else
  double getFilteredDistortion( AlfCovariance* cov, const int numClasses, const int numFiltersMinus1, const int numCoeff, int altIdx );
#endif
#elif JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  double deriveFilterCoeffs( AlfCovariance* cov, AlfCovariance* covMerged, AlfClipIdx clipMerged[NUM_ALF_PRECISOIN][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF], AlfFilterShape& alfShape, AlfBankIdx* filterIndices, int numFilters, double errorTabForce0Coeff[NUM_ALF_PRECISOIN][MAX_NUM_ALF_CLASSES][2], AlfParam& alfParam );
  void deriveCoeffQuantMultipleBitDepths( AlfClipIdx* filterClipp, const AlfCovariance& cov, const AlfFilterShape& shape, const bool optimizeClip, int filtIdx, double errorTabForce0Coeff[NUM_ALF_PRECISOIN][MAX_NUM_ALF_CLASSES][2], double lambda );
  int    deriveFilterCoefficientsPredictionMode( AlfFilterShape& alfShape, AlfCoeff** filterSet, const int numFilters, char bitIdx );
  double getDistForce0( AlfFilterShape& alfShape, const int numFilters, double errorTabForce0Coeff[MAX_NUM_ALF_CLASSES][2], bool* codedVarBins, char bitIdx );
  int getCostFilterCoeffForce0( AlfFilterShape& alfShape, AlfCoeff** pDiffQFilterCoeffIntPP, const int numFilters, bool* codedVarBins, char bitIdx );
  int    getNonFilterCoeffRate( AlfParam& alfParam );
  double getFilteredDistortion( AlfCovariance* cov, const int numClasses, const int numFiltersMinus1, const int numCoeff, int coeffBits );
#else
  double deriveFilterCoeffs(AlfCovariance* cov, AlfCovariance* covMerged, AlfClipIdx clipMerged[MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_CLASSES][MAX_NUM_ALF_LUMA_COEFF], AlfFilterShape& alfShape, AlfBankIdx* filterIndices, int numFilters, double errorTabForce0Coeff[MAX_NUM_ALF_CLASSES][2], AlfParam& alfParam);
  int    deriveFilterCoefficientsPredictionMode(AlfFilterShape& alfShape, AlfCoeff** filterSet, const int numFilters);
  double getDistForce0( AlfFilterShape& alfShape, const int numFilters, double errorTabForce0Coeff[MAX_NUM_ALF_CLASSES][2], bool* codedVarBins );
  int getCostFilterCoeffForce0(AlfFilterShape& alfShape, AlfCoeff** pDiffQFilterCoeffIntPP, const int numFilters, bool* codedVarBins);
  int    getNonFilterCoeffRate( AlfParam& alfParam );
  double getFilteredDistortion( AlfCovariance* cov, const int numClasses, const int numFiltersMinus1, const int numCoeff );
#endif
#if JVET_AK0123_ALF_COEFF_RESTRICTION
  int    lengthFilterCoeffsOneFilter(const AlfFilterShape& alfShape, AlfCoeff* FilterCoeff);
  double tryImproveFilterCoeffs(AlfCovariance* cov, AlfCovariance* covMerged, AlfFilterShape& alfShape, AlfBankIdx* filterIndices, int numFilters, 
#if ALF_IMPROVEMENT
         bool nonLinear, 
#endif
         int bitsNum, double lambda);
  double tryImproveCoeffQuant(AlfClipIdx* filterClipp, AlfCoeff* filterCoeffQuant, const AlfCovariance& cov, const AlfFilterShape& shape, const int bitDepth, const bool optimizeClip, double lambda);
#endif
  double deriveCoeffQuant(AlfClipIdx* filterClipp, AlfCoeff* filterCoeffQuant, const AlfCovariance& cov, const AlfFilterShape& shape, const int fractionalBits, const bool optimizeClip);
  double deriveCtbAlfEnableFlags(CodingStructure &cs, const int shapeIdx, ChannelType channel,
#if ENABLE_QPA
                                 const double chromaWeight,
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
                                 int fixedFilterSetIdx, 
#endif
                                 const int numClasses, const int numCoeff, double &distUnfilter);
#if JVET_AF0177_ALF_COV_FLOAT
  void roundFiltCoeff(AlfCoeff* filterCoeffQuant, float* filterCoeff, const int numCoeff, const int factor);
  void roundFiltCoeffCCALF(AlfCoeff* filterCoeffQuant, float* filterCoeff, const int numCoeff, const int factor);
#else
  void roundFiltCoeff(AlfCoeff* filterCoeffQuant, double* filterCoeff, const int numCoeff, const AlfCoeff factor);
  void roundFiltCoeffCCALF(AlfCoeff* filterCoeffQuant, double* filterCoeff, const int numCoeff, AlfCoeff factor);
#endif

  double getDistCoeffForce0( bool* codedVarBins, double errorForce0CoeffTab[MAX_NUM_ALF_CLASSES][2], int* bitsVarBin, int zeroBitsVarBin, const int numFilters);
  int    lengthUvlc( int uiCode );
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  int getCostFilterCoeff(AlfFilterShape& alfShape, AlfCoeff** pDiffQFilterCoeffIntPP, const int numFilters, char bitIdx);
  int getCostFilterClipp(AlfFilterShape& alfShape, AlfCoeff** pDiffQFilterCoeffIntPP, const int numFilters, char bitIdx);
  int lengthFilterCoeffs(AlfFilterShape& alfShape, const int numFilters, AlfCoeff** FilterCoeff, char bitIdx);
#else
  int getCostFilterCoeff(AlfFilterShape& alfShape, AlfCoeff** pDiffQFilterCoeffIntPP, const int numFilters);
  int getCostFilterClipp(AlfFilterShape& alfShape, AlfCoeff** pDiffQFilterCoeffIntPP, const int numFilters);
  int lengthFilterCoeffs(AlfFilterShape& alfShape, const int numFilters, AlfCoeff** FilterCoeff);
#endif
  int    getChromaCoeffRate( AlfParam& alfParam, int altIdx );

  double getUnfilteredDistortion( AlfCovariance* cov, ChannelType channel );
  double getUnfilteredDistortion( AlfCovariance* cov, const int numClasses );

  void setSliceEnabledFlag(AlfParam &alfSlicePara, ChannelType channel, bool val);
  void setSliceEnabledFlag(AlfParam &alfSlicePara, ChannelType channel, AlfMode *ctuFlags[MAX_NUM_COMPONENT]);
  void setCtuEnableFlag(AlfMode *ctuFlags[MAX_NUM_COMPONENT], ChannelType channel, AlfMode val);
  void copyIndices(AlfMode *ctuFlagsDst[MAX_NUM_COMPONENT], AlfMode *ctuFlagsSrc[MAX_NUM_COMPONENT],
                   ChannelType channel);
#if ALF_IMPROVEMENT
  void initCtuAlternativeLuma( AlfMode *ctuAlts[MAX_NUM_COMPONENT] );
  int getMaxNumAlternativesLuma( );
#endif
  void initCtuAlternativeChroma(AlfMode *ctuAlts[MAX_NUM_COMPONENT]);
  int getMaxNumAlternativesChroma( );
  int  getCoeffRateCcAlf(AlfCoeff chromaCoeff[MAX_NUM_CC_ALF_FILTERS][MAX_NUM_CC_ALF_CHROMA_COEFF],
                         bool filterEnabled[MAX_NUM_CC_ALF_FILTERS], uint8_t filterCount, ComponentID compID);
  void deriveCcAlfFilterCoeff(ComponentID compID, const PelUnitBuf& recYuv, const PelUnitBuf& recYuvExt,
                              AlfCoeff      filterCoeff[MAX_NUM_CC_ALF_FILTERS][MAX_NUM_CC_ALF_CHROMA_COEFF],
                              const uint8_t filterIdx
#if JVET_AH0057_CCALF_COEFF_PRECISION
                              , int coeffPrec
#endif
                              );
  void determineControlIdcValues(CodingStructure &cs, const ComponentID compID, const PelBuf *buf, const int ctuWidthC,
                                 const int ctuHeightC, const int picWidthC, const int picHeightC,
                                 double **unfilteredDistortion, uint64_t *trainingDistortion[MAX_NUM_CC_ALF_FILTERS],
                                 uint64_t *lumaSwingGreaterThanThresholdCount,
                                 uint64_t *chromaSampleCountNearMidPoint,
                                 bool reuseFilterCoeff, uint8_t *trainingCovControl, uint8_t *filterControl,
                                 uint64_t &curTotalDistortion, double &curTotalRate,
                                 bool     filterEnabled[MAX_NUM_CC_ALF_FILTERS],
                                 uint8_t  mapFilterIdxToFilterIdc[MAX_NUM_CC_ALF_FILTERS + 1],
                                 uint8_t &ccAlfFilterCount);
  void deriveCcAlfFilter( CodingStructure& cs, ComponentID compID, const PelUnitBuf& orgYuv, const PelUnitBuf& tempDecYuvBuf, const PelUnitBuf& dstYuv );
  std::vector<int> getAvailableCcAlfApsIds(CodingStructure& cs, ComponentID compID);
  void xSetupCcAlfAPS( CodingStructure& cs );
  void             countLumaSwingGreaterThanThreshold(const Pel *luma, ptrdiff_t lumaStride, int height, int width,
                                                      int log2BlockWidth, int log2BlockHeight,
                                                      uint64_t *lumaSwingGreaterThanThresholdCount, int lumaCountStride);
  void             countChromaSampleValueNearMidPoint(const Pel *chroma, ptrdiff_t chromaStride, int height, int width,
                                                      int log2BlockWidth, int log2BlockHeight,
                                                      uint64_t *chromaSampleCountNearMidPoint,
                                                      int       chromaSampleCountNearMidPointStride);
  void getFrameStatsCcalf(ComponentID compIdx, int filterIdc);
  void initDistortionCcalf();

#if JVET_AK0065_TALF
  AlfCovariance* m_alfCovarianceTALF[MAX_TALF_FILTER_SHAPE][to_underlying(TAlfMode::NUM_TALF_MODE)];           // [ctbAddr]
  AlfCovariance  m_alfCovarianceFrameTALF[MAX_TALF_FILTER_SHAPE][to_underlying(TAlfMode::NUM_TALF_MODE)];
  Pel            m_ELocalStorage[4][NUM_TALF_COEFF + 1][MAX_CU_SIZE * MAX_CU_SIZE];
  Pel            m_yLocalStorage[MAX_CU_SIZE * MAX_CU_SIZE];
  float          m_weight[MAX_CU_SIZE * MAX_CU_SIZE];
  RdCost*        m_sseCost;
  uint64_t*      m_talfDistortion[TALF_CTB_MAX_NUM_APS][MAX_NUM_TALF_FILTERS];   // for current block size
  PelStorage     m_tempSaveTALF[2];

  void determineTalfCtuFlag(CodingStructure &cs, const ComponentID compId, double **unfilteredDistortion, uint64_t *trainingDistortion[MAX_NUM_TALF_FILTERS], std::vector<TAlfCtbParam>& filterControl, uint64_t &curTotalDistortion, double &curTotalRate, const int filterCount, uint8_t* trainingControl);
  bool determineTalfCtuFlagReuse(CodingStructure &cs, const ComponentID compID, double **unfilteredDistortion, uint64_t *trainingDistortion[TALF_CTB_MAX_NUM_APS][MAX_NUM_TALF_FILTERS], TAlfCtbParam *filterControl, AlfApsList& apsIds, std::vector<TAlfFilterParam>& params, uint64_t &curTotalDistortion, double &curTotalRate);
  CandTALF deriveTAlfNewFilter(CodingStructure &cs, ComponentID compId, const int mode, const int shapeIdx);
  void deriveTAlfReuseFilter(CodingStructure &cs, ComponentID compId, const int mode, static_vector<CandTALF, NUM_TALF_REUSE_CANDS>& reuseCandList);
  void deriveTAlfFilter(CodingStructure &cs, ComponentID compId, std::vector<CandTALF>& talfCandList);
  void deriveStatsForTAlfFilter(CodingStructure &cs, ComponentID compID, const PelUnitBuf &orgYuv, const PelUnitBuf &recBeforeALF);
  template<bool m_alfWSSD>
  void getBlkStatsTAlf(AlfCovariance &alfCovariance, const CPelBuf &orgYuv, const CPelBuf& orgLumaYuv, const CPelBuf &recBeforeALF, CodingStructure &cs, const UnitArea& clippedCtu, const ComponentID compId, const int shapeIdx, const TAlfMode mode);
  void getFrameStatsTAlf(const int filterIdc, AlfCovariance* covar, AlfCovariance& covarFrame);
  void deriveCoeffTAlf(const ComponentID compId, const AlfFilterShape& alfFilterShape, const AlfCovariance& covarFrame, AlfCoeff filterCoeffQuant[NUM_TALF_COEFF + 1], AlfClipIdx filterClipIdx[NUM_TALF_COEFF + 1], const int nonLinearFlag, const int bitDepth);
  double getRecoDist(const PelUnitBuf &orgYuv, PelUnitBuf &recYuv, const ComponentID compId, const CodingStructure& cs);
  int  getOneTAlfRate(int nonLinearFlag, AlfCoeff coeff[NUM_TALF_COEFF + 1]);
  int  getSetTAlfRate(uint8_t filterCount, AlfCoeff bestCoeff[MAX_NUM_TALF_FILTERS][NUM_TALF_COEFF + 1], AlfCoeff coeff[NUM_TALF_COEFF + 1], int bestNonLinearFlag[MAX_NUM_TALF_FILTERS], int nonLinearFlag);
  void setTAlfAPS(CodingStructure& cs, CandTALF& cand);
  AlfApsList getAvailableTAlfApsIds(CodingStructure &cs, int& newApsId);
#endif
};



#endif
