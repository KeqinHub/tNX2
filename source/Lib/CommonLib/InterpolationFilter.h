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

/**
 * \file
 * \brief Declaration of InterpolationFilter class
 */

#ifndef __INTERPOLATIONFILTER__
#define __INTERPOLATIONFILTER__

#include "CommonDef.h"
#include "CacheModel.h"

//! \ingroup CommonLib
//! \{

static constexpr int IF_INTERNAL_PREC = 14;                         ///< Number of bits for internal precision
#if IF_12TAP
#define IF_FILTER_PREC    8 ///< Log2 of sum of filter taps
#else
#define IF_FILTER_PREC    6 ///< Log2 of sum of filter taps
#endif
static constexpr int IF_INTERNAL_OFFS = (1<<(IF_INTERNAL_PREC-1));  ///< Offset used internally
#if JVET_AJ0237_INTERNAL_12BIT
static inline int IF_INTERNAL_PREC_BILINEAR(const int bd) { return std::min(IF_INTERNAL_PREC, bd); }
#else
static constexpr int IF_INTERNAL_PREC_BILINEAR = 10;                ///< Number of bits for internal precision
#endif
static constexpr int IF_FILTER_PREC_BILINEAR   = 4;                 ///< Bilinear filter coeff precision so that intermediate value will not exceed 16 bit for SIMD - bit exact
static inline int IF_INTERNAL_FRAC_BITS(const int bd) { return std::max(2, IF_INTERNAL_PREC - bd); }
/**
 * \brief Interpolation filter class
 */
class InterpolationFilter
{
public:
#if IF_12TAP
#if AFFINE_MC_ENHANCEMENT
  static const TFilterCoeff m_lumaFilter64[LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS * 4][12];
#endif
  static const TFilterCoeff m_affineLumaFilter[LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][NTAPS_LUMA_12TAP];
#else
  static const TFilterCoeff m_affineLumaFilter[LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][NTAPS_LUMA];
#endif

public:
#if IF_12TAP
  static const TFilterCoeff m_lumaFilter12tap[LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS + 1][NTAPS_LUMA_12TAP];     ///< Luma filter taps //+1 added by //kolya
  static const TFilterCoeff m_lumaFilter[LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][NTAPS_LUMA]; ///< Luma filter taps, for affine 
  static const TFilterCoeff m_chromaFilter6tap[CHROMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][NTAPS_CHROMA_6TAP]; ///< Chroma filter taps
  static const TFilterCoeff m_chromaFilter[CHROMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][NTAPS_CHROMA]; ///< Chroma filter taps
#if INTRA_EXT_TAP
  static const TFilterCoeff m_lumaIntraFilter[CHROMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][6]; ///< Chroma filter 6 taps
  static const TFilterCoeff m_weak4TapFilter[CHROMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][NTAPS_CHROMA]; ///< Weak filter 4 taps
  static const TFilterCoeff m_lumaIntra8tapNonSmoothingFilter[CHROMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][8];
#if TIMD
  static const TFilterCoeff m_lumaIntraFilterExt[CHROMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS << 1][6]; ///< Chroma filter 6 taps
  static const TFilterCoeff m_lumaIntra8tapNonSmoothingFilterExt[CHROMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS << 1][8];
#endif
#endif
  static const TFilterCoeff m_lumaFilterRPR1[LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS + 1][NTAPS_LUMA_12TAP]; ///< Luma filter taps 1.5x
  static const TFilterCoeff m_lumaFilterRPR2[LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS + 1][NTAPS_LUMA_12TAP]; ///< Luma filter taps 2x
  static const TFilterCoeff m_chromaFilterRPR1[CHROMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][NTAPS_CHROMA_6TAP]; ///< Chroma filter taps 1.5x
  static const TFilterCoeff m_chromaFilterRPR2[CHROMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][NTAPS_CHROMA_6TAP]; ///< Chroma filter taps 2x

  // In the current code, the 10-tap affine RPR filters are not be used,
  // they were originally designed to consider complexity to not use 12-tap, but at this stage, we just use the normal 12-tap RPR filters
  static const TFilterCoeff m_affineLumaFilterUpRPR[LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS + 1][NTAPS_LUMA_12TAP];
  static const TFilterCoeff m_affineLumaFilterRPR1[LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS + 1][NTAPS_LUMA_12TAP]; ///< Luma filter taps 1.5x
  static const TFilterCoeff m_affineLumaFilterRPR2[LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS + 1][NTAPS_LUMA_12TAP]; ///< Luma filter taps 2x

#if JVET_AE0150_SMALL_SCALE_RPR_FILTERS
  // note here we use "RPR3" to represent 1.35x
  static const TFilterCoeff m_lumaFilterRPR3[LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS + 1][NTAPS_LUMA_12TAP]; ///< Luma filter taps 1.35x
  static const TFilterCoeff m_affineLumaFilterRPR3[LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS + 1][NTAPS_LUMA_12TAP]; ///< Luma filter taps 1.35x
  static const TFilterCoeff m_chromaFilterRPR3[CHROMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][NTAPS_CHROMA_6TAP]; ///< Chroma filter taps 1.35x
#endif

private:
  static const TFilterCoeff m_lumaAltHpelIFilter[8]; ///< Luma filter taps
#else
  static const TFilterCoeff m_lumaFilter[LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][NTAPS_LUMA]; ///< Luma filter taps
  static const TFilterCoeff m_chromaFilter[CHROMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][NTAPS_CHROMA]; ///< Chroma filter taps
#if INTRA_EXT_TAP
  static const TFilterCoeff m_lumaIntraFilter[CHROMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][6]; ///< Chroma filter 6 taps
  static const TFilterCoeff m_weak4TapFilter[CHROMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][NTAPS_CHROMA]; ///< Weak filter 4 taps
  static const TFilterCoeff m_lumaIntra8tapNonSmoothingFilter[CHROMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][8];
#if TIMD
  static const TFilterCoeff m_lumaIntraFilterExt[CHROMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS << 1][6]; ///< Chroma filter 6 taps
  static const TFilterCoeff m_lumaIntra8tapNonSmoothingFilterExt[CHROMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS << 1][8];
#endif
#endif
  static const TFilterCoeff m_lumaFilterRPR1[LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][NTAPS_LUMA]; ///< Luma filter taps 1.5x
  static const TFilterCoeff m_lumaFilterRPR2[LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][NTAPS_LUMA]; ///< Luma filter taps 2x
  static const TFilterCoeff m_chromaFilterRPR1[CHROMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][NTAPS_CHROMA]; ///< Chroma filter taps 1.5x
  static const TFilterCoeff m_chromaFilterRPR2[CHROMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][NTAPS_CHROMA]; ///< Chroma filter taps 2x
  static const TFilterCoeff m_affineLumaFilterRPR1[LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][NTAPS_LUMA]; ///< Luma filter taps 1.5x
  static const TFilterCoeff m_affineLumaFilterRPR2[LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][NTAPS_LUMA]; ///< Luma filter taps 2x
private:
  static const TFilterCoeff m_lumaAltHpelIFilter[NTAPS_LUMA]; ///< Luma filter taps
#endif
  static const TFilterCoeff m_bilinearFilterPrec4[LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][NTAPS_BILINEAR]; ///< bilinear filter taps
#if ENABLE_BILINEAR_IF || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
public:
  static const TFilterCoeff m_bilinearFilter[LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][NTAPS_BILINEAR]; ///< bilinear filter taps
  static const TFilterCoeff m_bilinearFilterChroma[CHROMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS][NTAPS_BILINEAR]; ///< bilinear filter taps for chroma
#endif
#if TIMD || SGPM || JVET_AH0136_CHROMA_REORDERING
  static const TFilterCoeff g_aiExtIntraCubicFilter[CHROMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS<<1][NTAPS_CHROMA]; ///< Chroma filter taps
  static const TFilterCoeff g_aiExtIntraGaussFilter[CHROMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS<<1][NTAPS_CHROMA]; ///< Chroma filter taps
#endif
public:
  template<bool isFirst, bool isLast>
  static void filterCopy(const ClpRng &clpRng, const Pel *src, ptrdiff_t srcStride, Pel *dst, ptrdiff_t dstStride,
                         int width, int height, bool biMCForDMVR);

#if JVET_AC0104_IBC_BVD_PREDICTION
  static void filterCopyWithNoClipping(const ClpRng& clpRng, const Pel* src, ptrdiff_t srcStride, Pel* dst, ptrdiff_t dstStride, int width, int height);

  template<bool isVer>
  static void filterReverseCopy(const ClpRng& clpRng, const Pel* src, ptrdiff_t srcStride, Pel* dst, ptrdiff_t dstStride, int width, int height);
#endif

  template<int N, bool isVertical, bool isFirst, bool isLast, bool biMCForDMVR>
  static void filter(const ClpRng &clpRng, Pel const *src, ptrdiff_t srcStride, Pel *dst, ptrdiff_t dstStride,
                     int width, int height, TFilterCoeff const *coeff);
#if IF_12TAP_SIMD
  void filter4x4(const ClpRng& clpRng, Pel const *src, ptrdiff_t srcStride, Pel *dst, ptrdiff_t dstStride, int xFrac, int yFrac, bool isLast);
#endif
  
  template<int N, bool biMCForDMVR>
  void filterHor(const ClpRng &clpRng, Pel const *src, ptrdiff_t srcStride, Pel *dst, ptrdiff_t dstStride, int width,
                 int height, bool isLast, TFilterCoeff const *coeff);

  template<int N, bool biMCForDMVR>
  void filterVer(const ClpRng &clpRng, Pel const *src, ptrdiff_t srcStride, Pel *dst, ptrdiff_t dstStride, int width,
                 int height, bool isFirst, bool isLast, TFilterCoeff const *coeff);

  static void xWeightedGeoBlk(const PredictionUnit &pu, const uint32_t width, const uint32_t height, const ComponentID compIdx, const uint8_t splitDir, PelUnitBuf& predDst, PelUnitBuf& predSrc0, PelUnitBuf& predSrc1
                           , const bool rounded
#if GPM_EXTENSION
                           , const int8_t bldIdx
#endif
                             );
  void weightedGeoBlk(const PredictionUnit &pu, const uint32_t width, const uint32_t height, const ComponentID compIdx, const uint8_t splitDir, PelUnitBuf& predDst, PelUnitBuf& predSrc0, PelUnitBuf& predSrc1
                      ,const bool rounded
#if GPM_EXTENSION
                      ,const int8_t bldIdx
#endif
                     );
#if OBMC_BLOCK_DIFF_CODE_OPT
  static bool xPixelDiffObmcCond(const Pel* dst, const Pel* src, const ptrdiff_t dstStride, const ptrdiff_t srcStride, const int width, const int height, const int th);
#endif
#if ENABLE_OBMC
  static void xWeightObmcBoundary(Pel* dst, Pel* src, ptrdiff_t dstStride, ptrdiff_t srcStride, const int width, const int height, const int dir, const ComponentID compID, const int blendMode, const bool subMotion);
  static void xWeightObmcInnerBoundary(const ComponentID comp, Pel* pOrgDst, Pel* pOrgSrc1, Pel* pOrgSrc2, Pel* pOrgSrc3, Pel* pOrgSrc4, ptrdiff_t dstStride, ptrdiff_t srcStride, const int width, const int height, bool isAboveAvail, bool isLeftAvail, bool isBelowAvail, bool isRightAvail);
#endif
#if AFFINE_MC_ENHANCEMENT && IF_12TAP
public:
#else
protected:
#endif
#if JVET_J0090_MEMORY_BANDWITH_MEASURE
  static CacheModel* m_cacheModel;
#endif
  enum
  {
    _8_TAPS,
    _4_TAPS,
    _2_TAPS_DMVR,
    _6_TAPS,
#if ENABLE_BILINEAR_IF || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    _2_TAPS,
#endif
#if IF_12TAP
    _12_TAPS,
#endif
    NUM_TAP_MODES
  };
public:
  static constexpr int tapToIdx(const int N, const bool biMCForDMVR)
  {
    return biMCForDMVR ? (N == 2 ? _2_TAPS_DMVR : NUM_TAP_MODES)
#if IF_12TAP
         : N == 12     ? _12_TAPS
#endif
#if ENABLE_BILINEAR_IF || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
         : N == 2      ? _2_TAPS
#endif
                       : (N == 8 ? _8_TAPS : (N == 4 ? _4_TAPS : (N == 6 ? _6_TAPS : NUM_TAP_MODES)));
  }


  enum class Filter
  {
    DEFAULT = 0,
#if ENABLE_BILINEAR_IF || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    BILINEAR,
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    IBC,
#endif
    DMVR,
    AFFINE,
    RPR1,
    RPR2,
    AFFINE_RPR1,
    AFFINE_RPR2,
    HALFPEL_ALT
#if IF_12TAP
  , DEFAULT_12TAP
#endif
#if JVET_AE0150_SMALL_SCALE_RPR_FILTERS
  , RPR3
  , AFFINE_RPR3
#endif
  };

  InterpolationFilter();
  ~InterpolationFilter() {}
#if IF_12TAP_SIMD
  void(*m_filter4x4[2])(const int16_t* src, ptrdiff_t srcStride, int16_t *dst, ptrdiff_t dstStride, int shiftH, int offsetH, int shiftV, int offsetV, int16_t const *coeffH, int16_t const *coeffV, int ibdimin, int ibdimax); //kolya
#endif
  void (*m_filterHor[NUM_TAP_MODES][2][2])(const ClpRng &clpRng, Pel const *src, ptrdiff_t srcStride, Pel *dst,
                                           ptrdiff_t dstStride, int width, int height, TFilterCoeff const *coeff);
  void (*m_filterVer[NUM_TAP_MODES][2][2])(const ClpRng &clpRng, Pel const *src, ptrdiff_t srcStride, Pel *dst,
                                           ptrdiff_t dstStride, int width, int height, TFilterCoeff const *coeff);
  void (*m_filterCopy[2][2])(const ClpRng &clpRng, Pel const *src, ptrdiff_t srcStride, Pel *dst, ptrdiff_t dstStride,
                             int width, int height, bool biMCForDMVR);
#if JVET_AC0104_IBC_BVD_PREDICTION
  void (*m_filterCopyWithNoClipping)(const ClpRng& clpRng, const Pel* src, ptrdiff_t srcStride, Pel* dst, ptrdiff_t dstStride, int width, int height);
  void (*m_filterReverseCopy[2])(const ClpRng& clpRng, const Pel* src, ptrdiff_t srcStride, Pel* dst, ptrdiff_t dstStride, int width, int height);
#endif
  void( *m_weightedGeoBlk )(const PredictionUnit &pu, const uint32_t width, const uint32_t height, const ComponentID compIdx, const uint8_t splitDir, PelUnitBuf& predDst, PelUnitBuf& predSrc0, PelUnitBuf& predSrc1
                          , const bool rounded
#if GPM_EXTENSION
                          , const int8_t bldIdx
#endif
                           );
#if RSGPM
  void (*m_weightedBlendBlk)(const PredictionUnit& pu, const uint32_t width, const uint32_t height, const ComponentID compIdx, PelUnitBuf& predDst, PelUnitBuf& predSrc0, PelUnitBuf& predSrc1, WeightBuf& weightBuf, const int log2WeightBase, const bool roundOutputBD);
  void (*m_weightAffineBlk)(const PredictionUnit& pu, WeightBuf& weightBuf, const int log2WeightBase, AffineBlendingModel& blendModel);
#endif
#if SGPM
  void (*m_weightedSgpm)(const PredictionUnit& pu, const uint32_t width, const uint32_t height, const ComponentID compIdx, const uint8_t splitDir, PelBuf& predDst, PelBuf& predSrc0, PelBuf& predSrc1);
  int (*m_sadTM)(const PredictionUnit& pu, const int width, const int height, const int templateWidth, const int templateHeight, const ComponentID compIdx, PelBuf& predBuf, PelBuf& recBuf, PelBuf& adBuf);
  int (*m_sgpmSadTM)(const PredictionUnit& pu, const int width, const int height, const int templateWidth, const int templateHeight, const ComponentID compIdx, const uint8_t splitDir, PelBuf& adBuf);
#endif
#if OBMC_BLOCK_DIFF_CODE_OPT
  bool (*m_pixelDiffObmcCond)(const Pel* dst, const Pel* src, const ptrdiff_t dstStride, const ptrdiff_t srcStride, const int width, const int height, const int th);
#endif
#if ENABLE_OBMC
  void (*m_weightObmcBoundary)(Pel* dst, Pel* src, ptrdiff_t dstStride, ptrdiff_t srcStride, const int width, const int height, const int dir, const ComponentID compID, const int blendMode, const bool subMotion);
  void (*m_weightObmcInnerBoundary)(const ComponentID comp, Pel* pOrgDst, Pel* pOrgSrc1, Pel* pOrgSrc2, Pel* pOrgSrc3, Pel* pOrgSrc4, ptrdiff_t dstStride, ptrdiff_t srcStride, const int width, const int height, bool isAboveAvail, bool isLeftAvail, bool isBelowAvail, bool isRightAvail);
#endif

  void initInterpolationFilter( bool enable );
#ifdef TARGET_SIMD_X86
  void initInterpolationFilterX86();
  template <X86_VEXT vext>
  void _initInterpolationFilterX86();
#endif
  void filterHor(const ComponentID compID, Pel const *src, ptrdiff_t srcStride, Pel *dst, ptrdiff_t dstStride,
                 int width, int height, int frac, bool isLast, const ClpRng &clpRng, Filter nFilterIdx
#if JVET_AC0104_IBC_BVD_PREDICTION
               , const bool useCopyWithNoClipping = false
#endif
  );
  void filterVer(const ComponentID compID, Pel const *src, ptrdiff_t srcStride, Pel *dst, ptrdiff_t dstStride,
                 int width, int height, int frac, bool isFirst, bool isLast, const ClpRng &clpRng, Filter nFilterIdx);
#if JVET_J0090_MEMORY_BANDWITH_MEASURE
  void cacheAssign( CacheModel *cache ) { m_cacheModel = cache; }
#endif

  static TFilterCoeff const * const getChromaFilterTable(const int deltaFract) { return m_chromaFilter[deltaFract]; };
#if INTRA_EXT_TAP
  static TFilterCoeff const * const getIntraLumaFilterTable(const int deltaFract) { return m_lumaIntraFilter[deltaFract]; };
  static TFilterCoeff const * const getWeak4TapFilterTable(const int deltaFract) { return m_weak4TapFilter[deltaFract]; };
  static TFilterCoeff const * const getIntra8tapCubicFilter(const int deltaFract) { return m_lumaIntra8tapNonSmoothingFilter[deltaFract]; };
#if TIMD
  static TFilterCoeff const * const getIntraLumaFilterTableExt(const int deltaFract) { return m_lumaIntraFilterExt[deltaFract]; };
  static TFilterCoeff const * const getExtIntra8tapCubicFilter(const int deltaFract) { return m_lumaIntra8tapNonSmoothingFilterExt[deltaFract]; };
#endif
#endif
#if TIMD || SGPM || JVET_AH0136_CHROMA_REORDERING
  static TFilterCoeff const * const getExtIntraCubicFilter(const int deltaFract) { return g_aiExtIntraCubicFilter[deltaFract]; };
  static TFilterCoeff const * const getExtIntraGaussFilter(const int deltaFract) { return g_aiExtIntraGaussFilter[deltaFract]; };
#endif
#if RSGPM
  static void xWeightedBlendBlk(const PredictionUnit& pu, const uint32_t width, const uint32_t height, const ComponentID compIdx, PelUnitBuf& predDst, PelUnitBuf& predSrc0, PelUnitBuf& predSrc1, WeightBuf& weightBuf, const int log2WeightBase, const bool roundOutputBD);
  void weightedBlendBlk(const PredictionUnit& pu, const uint32_t width, const uint32_t height, const ComponentID compIdx, PelUnitBuf& predDst, PelUnitBuf& predSrc0, PelUnitBuf& predSrc1, WeightBuf& weightBuf, const int log2WeightBase, const bool roundOutputBD);
  static void xWeightAffineBlk(const PredictionUnit& pu, WeightBuf& bufWeight, const int log2WeightBase, AffineBlendingModel& blendModel);
  void weightAffineBlk(const PredictionUnit& pu, WeightBuf& bufWeight, const int log2WeightBase, AffineBlendingModel& blendModel);
#endif
#if SGPM
  static void xWeightedSgpm(const PredictionUnit& pu, const uint32_t width, const uint32_t height, const ComponentID compIdx, const uint8_t splitDir, PelBuf& predDst, PelBuf& predSrc0, PelBuf& predSrc1);
  static int xSadTM(const PredictionUnit& pu, const int width, const int height, const int templateWidth, const int templateHeight, const ComponentID compIdx, PelBuf& predBuf, PelBuf& recBuf, PelBuf& adBuf);
  static int xSgpmSadTM(const PredictionUnit& pu, const int width, const int height, const int templateWidth, const int templateHeight, const ComponentID compIdx, const uint8_t splitDir, PelBuf& adBuf);
#endif
};

//! \}

#endif
