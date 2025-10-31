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

/** \file     AdaptiveLoopFilter.h
    \brief    adaptive loop filter class (header)
*/

#ifndef __ADAPTIVELOOPFILTER__
#define __ADAPTIVELOOPFILTER__

#include "CommonDef.h"

#include "Unit.h"
#include "UnitTools.h"

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
typedef       short           AlfClassifier;
struct PaddingInfo
{
  PaddingInfo(){
    padding = clipL = clipR = clipT = clipB = false;
    xStart = xPos = xEnd = yStart = yPos = yEnd = wBuf = hBuf = rasterSliceAlfPad = width = height = 0;
  }
  PaddingInfo( const int _xStart, const int _xPos, const int _xEnd, const int _yStart, const int _yPos, const int _yEnd, const int _wBuf, const int _hBuf, const int _rasterSliceAlfPad, const int _width, const int _height, const bool _padding, const bool _clipL, const bool _clipR, const bool _clipT, const bool _clipB )
    : xStart( _xStart ), xPos( _xPos ), xEnd( _xEnd ), yStart( _yStart ), yPos( _yPos ), yEnd( _yEnd ), wBuf( _wBuf ), hBuf( _hBuf ), rasterSliceAlfPad( _rasterSliceAlfPad ), width( _width ), height( _height ), padding(_padding), clipL( _clipL ), clipR( _clipR ), clipT( _clipT ), clipB( _clipB )
  {
  }

  int xStart, xPos, xEnd, yStart, yPos, yEnd, wBuf, hBuf, rasterSliceAlfPad, width, height;
  bool padding, clipL, clipR, clipT, clipB;
};
#else
struct AlfClassifier
{
  AlfClassifier() {}
  AlfClassifier( uint8_t cIdx, uint8_t tIdx )
    : classIdx( cIdx ), transposeIdx( tIdx )
  {
  }

  uint8_t classIdx;
  uint8_t transposeIdx;
};
#endif

enum Direction
{
  HOR,
  VER,
  DIAG0,
  DIAG1,
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  VARIANCE,
#endif
  NUM_DIRECTIONS
};

class AdaptiveLoopFilter
{
public:
  static constexpr int COEFF_SCALE_BITS = 7;   // 8-bit signed values

  static inline Pel clipALF(const Pel clip, const Pel ref, const Pel val0, const Pel val1)
  {
    return Clip3<Pel>(-clip, +clip, val0-ref) + Clip3<Pel>(-clip, +clip, val1-ref);
  }
#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF || JVET_AE0139_ALF_IMPROVED_FIXFILTER
  static inline Pel clipALF(const int clip, const short ref, const short val)
  {
    return Clip3<Pel>(-clip, +clip, val - ref);
  }
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
  void copyDbData(CodingStructure& cs) { m_tempBufBeforeDb.copyFrom(cs.getRecoBuf()); }
#else
  void copyDbData(CodingStructure& cs) { m_tempBufBeforeDb.bufs[COMPONENT_Y].copyFrom(cs.getRecoBuf().bufs[COMPONENT_Y]); }
#endif
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  static inline int numFixedFilters(AlfFilterType filterType)
  {
    return ( filterType >= ALF_FILTER_13_FIX_DB ) ? NUM_FIX_CANDIDATES : 1;
  }
#endif
  static const EnumArray<int, ChannelType> ALF_NUM_CLIP_VALS;
  static constexpr int MAX_ALF_NUM_CLIP_VALS                   = 4;

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  static constexpr int   m_NUM_BITS_FIXED_FILTER   = 12;
  static constexpr int   m_CLASSIFICATION_BLK_SIZE = 256;  //non-normative, local buffer size
#else
  static constexpr int   m_CLASSIFICATION_BLK_SIZE = 32;   // non-normative, local buffer size
#endif
#if JVET_AD0222_ALF_RESI_CLASS || JVET_AJ0188_CODING_INFO_CLASSIFICATION || JVET_AF0197_CCALF_LUMA_RESI_INPUT \
  || JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
  void copyResiData(CodingStructure& cs) { m_tempBufResi.bufs[COMPONENT_Y].copyFrom(cs.getResiBuf().bufs[COMPONENT_Y]); }
#endif
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION || JVET_AK0121_LOOPFILTERS_OFFSET_REFINEMENT
  PelUnitBuf callCodingInfoBuf(CodingStructure& cs) { return m_tempBufCodingInfo; }
#endif
#if JVET_AK0121_LOOPFILTERS_OFFSET_REFINEMENT
  PelUnitBuf callRecoBeforeAlfBuf() { return m_tempBuf; }
  PelUnitBuf callRecoBeforeDbfBuf() { return m_tempBufBeforeDb; }

  void calcOffsetRefinement(CodingStructure& cs, PelUnitBuf& src0, PelUnitBuf& src1, PelUnitBuf& dst, int stageIdx, int refineIdx);
  void copyOffsetRefinement(CodingStructure& cs, PelUnitBuf& src, PelUnitBuf& dst );
  void copyOffsetRefinementBlk(CodingStructure& cs, PelUnitBuf& src, PelUnitBuf& dst, const Area& blk );

  static void calcOffsetRefinementBlk(CodingStructure& cs, PelUnitBuf& src0, PelUnitBuf& src1, PelUnitBuf& dst, PelUnitBuf& srcCodingInfo, int stageIdx, const Area& blk, int refineIdx );
#endif

  AdaptiveLoopFilter();
  virtual ~AdaptiveLoopFilter() {}
  void reconstructCoeffAPSs(CodingStructure& cs, bool luma, bool chroma, bool isRdo);
  void reconstructCoeff(AlfParam& alfParam, ChannelType channel, const bool isRdo, const bool isRedo = false);
  void ALFProcess(CodingStructure& cs);
  void        create(const int picWidth, const int picHeight, const ChromaFormat format, const int maxCUWidth,
                     const int maxCUHeight, const int maxCUDepth, const BitDepths &inputBitDepth
    , const SPS* sps
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
    , bool useFixedFilter = true
#endif
  );
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION || JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF || JVET_AD0222_ALF_RESI_CLASS \
  || JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
  PelUnitBuf padSubBuf(CodingStructure& cs, PelStorage& srcBuf, PelStorage& dstBuf, const ChromaFormat format, PaddingInfo &paddingInfo, bool padDone);
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
  void paddingGaussResultsPic(PelStorage gaussPic);
  void deriveGaussResultsBlk(CodingStructure& cs, const CPelBuf& srcLuma, const CPelBuf& srcLumaBeforeDb, PelBuf& recGauss, const Area& blkDst, const Area& blk, const ClpRng& clpRng, const Pel clippingValues[4] );
  void deriveGaussResults(CodingStructure& cs, const CPelBuf& srcLuma, const CPelBuf& srcLumaBeforeDb, PelBuf& recGauss, const Area& blkDst, const Area& blk, const ClpRng& clpRng, const Pel clippingValues[4] );
  void deriveGaussResultsCtuBoundary(CodingStructure& cs, PelBuf& recGauss, const CPelBuf& srcLuma, const CPelBuf& srcLumaBeforeDb, const Area& blkDst, const ClpRng& clpRng, const Pel clippingValues[4], AlfMode* mode, PaddingInfo p );

  static void gaussFilterBlk(CodingStructure& cs, const CPelBuf& src, const Area& curBlk, const Area& blkDst, const CPelBuf& srcBeforeDb, PelBuf& recGauss, const ClpRng& clpRng, const Pel clippingValues[4]);
  void( *m_gaussFilterBlk ) (CodingStructure& cs, const CPelBuf& src, const Area& curBlk, const Area& blkDst, const CPelBuf& srcBeforeDb, PelBuf& recGauss, const ClpRng& clpRng, const Pel clippingValues[4]);
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  void copyFromFixedFilter(CodingStructure& cs, const Area& blkDst, ComponentID compID, int filterIdx);
  void alfReconLuma(CodingStructure &cs, AlfMode m, const Area& blkSrc, const Area& blkDst, PelUnitBuf& bufSrc, PaddingInfo paddingInfo, bool decoder);
  void alfFiltering(AlfClassifier** classifier, const PelUnitBuf& recDst, const PelUnitBuf& recBeforeDb, const CPelUnitBuf& recSrc, const Area& blkDst, const Area& blk, const ComponentID compId, const AlfCoeff* filterSet, const Pel* fClipSet, const ClpRng& clpRng, CodingStructure& cs
#if JVET_AI0084_ALF_RESIDUALS_SCALING
    , bool applyScaling
#endif
    , AlfFilterType filterType, const PelUnitBuf& recF0, const PelUnitBuf& recF1
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
    , const PelUnitBuf& recGauss
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
    , const PelUnitBuf& resi
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    , char coeffBits
#endif
  );

  void (*m_filter13x13BlkFixDb)(AlfClassifier** classifier, const PelUnitBuf& recDst, const PelUnitBuf& recBeforeDb, const CPelUnitBuf& recSrc, const Area& blkDst, const Area& blk, const ComponentID compId, const AlfCoeff* filterSet, const Pel* fClipSet, const ClpRng& clpRng, CodingStructure& cs 
#if JVET_AI0084_ALF_RESIDUALS_SCALING
    , bool applyScaling
#endif
    , const PelUnitBuf& recF0, const PelUnitBuf& recF1
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
    , const PelUnitBuf& recGauss
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
    , const PelUnitBuf& resi
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    , char coeffBits
#endif
    );

  void (*m_filter9x9BlkFix)(AlfClassifier** classifier, const PelUnitBuf& recDst, const PelUnitBuf& recBeforeDb, const CPelUnitBuf& recSrc, const Area& blkDst, const Area& blk, const ComponentID compId, const AlfCoeff* filterSet, const Pel* fClipSet, const ClpRng& clpRng, CodingStructure& cs 
#if JVET_AI0084_ALF_RESIDUALS_SCALING
    , bool applyScaling
#endif
    , const PelUnitBuf& recF0, const PelUnitBuf& recF1
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
    , const PelUnitBuf& recGauss
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
    , const PelUnitBuf& resi
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    , char coeffBits
#endif
    );
  void paddingFixedFilterResultsPic(PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], const int fixedFilterSetIdx, ComponentID compID);
  void deriveFixedFilterResultsBlk(AlfClassifier*** classifier, const CPelBuf& srcLuma, const CPelBuf& srcLumaBeforeDb, const CPelBuf& srcF0, const Area& blkDst, const Area& blk, const int bits, CodingStructure& cs, const ClpRng& clpRng, const Pel clippingValues[4], int qp, int winIdx, int fixedFilterSetIdx);
  void deriveFixedFilterResults(AlfClassifier*** classifier, const CPelBuf& srcLuma, const CPelBuf& srcLumaBeforeDb, const CPelBuf& srcF0, const Area& blkDst, const Area& blk, CodingStructure& cs, int winIdx, int fixedFilterSetIdx);
  static void calcClass0Var(AlfClassifier** classifier, const Area& blkDst, const Area& cu, int dirWindSize, int classDir, int noDir, int noAct, int bitDepth, int subBlkSize, int mappingDir[NUM_DIR_FIX][NUM_DIR_FIX], uint32_t** laplacian[NUM_DIRECTIONS]);
  static void deriveVariance(const CPelBuf& srcLuma, const Area& blkDst, const Area& blk, uint32_t*** laplacian, int bd, int64_t*** tempData);
  void deriveFixedFilterResultsCtuBoundary(AlfClassifier*** classifier, PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], const CPelBuf& srcLuma, const CPelBuf& srcLumaBeforeDb, const CPelBuf& srcF0, const Area& blkDst, const int bits, CodingStructure& cs, const ClpRng& clpRng, const Pel clippingValues[4], int qp, int fixedFilterSetIdx, int mappingDir[NUM_DIR_FIX][NUM_DIR_FIX], uint32_t** laplacian[NUM_DIRECTIONS], AlfMode* mode, int classifierIdx, PaddingInfo p, int64_t ***tempData);
  void deriveFixedFilterResultsPerBlk(AlfClassifier*** classifier, PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], const CPelBuf& srcLuma, const CPelBuf& srcLumaBeforeDb, const CPelBuf& srcF0, const Area& blkCur, const int bits, CodingStructure& cs, const ClpRng& clpRng, const Pel clippingValues[4], int qp, int fixedFilterSetIdx, int mappingDir[NUM_DIR_FIX][NUM_DIR_FIX], uint32_t** laplacian[NUM_DIRECTIONS], const int classifierIdx, int64_t ***tempData);
  void(*m_deriveVariance)(const CPelBuf& srcLuma, const Area& blkDst, const Area& blk, uint32_t*** variance, int bd, int64_t*** tempData);
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
  void alfReconChroma(CodingStructure &cs, ComponentID compID, AlfMode m, const Area& blkSrc, const Area& blkDst, PelUnitBuf& bufSrc, PaddingInfo paddingInfo, bool &padDone, bool decoder);
  void deriveFixedFilterResultsCtuBoundaryChroma(AlfClassifier*** classifier, PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], const CPelBuf& src, const CPelBuf& srcBeforeDb, const Area& blkDst, const int bits, CodingStructure& cs, const ClpRng& clpRng, const Pel clippingValues[4], int qp, int fixedFilterSetIdx, int mappingDir[NUM_DIR_FIX][NUM_DIR_FIX], uint32_t** laplacian[NUM_DIRECTIONS], AlfMode* modes, ComponentID compID, PaddingInfo p, int64_t ***tempData);
  void deriveFixedFilterResultsPerBlkChroma(AlfClassifier*** classifier, PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], const CPelBuf& src, const CPelBuf& srcBeforeDb, const Area& blk, const int bits, CodingStructure& cs, const ClpRng& clpRng, const Pel clippingValues[4], int qp, int fixedFilterSetIdx, int mappingDir[NUM_DIR_FIX][NUM_DIR_FIX], uint32_t** laplacian[NUM_DIRECTIONS], ComponentID compID, int64_t ***tempData);
  void deriveFixFilterResultsBlkChroma(AlfClassifier*** classifier, PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], const CPelBuf& src, const CPelBuf& srcBeforeDb, const Area& blkDst, const Area& blk, const int bits, CodingStructure& cs, const ClpRng& clpRng, const Pel clippingValues[4], int qp, int fixedFilterSetIdx, int mappingDir[NUM_DIR_FIX][NUM_DIR_FIX], uint32_t** laplacian[NUM_DIRECTIONS], ComponentID compID, int64_t ***tempData);
  void deriveFixedFilterChroma(AlfClassifier*** classifier, PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], const PelUnitBuf& src, const PelUnitBuf& srcBeforeDb, const Area& blkDst, const Area& blk, CodingStructure& cs, ComponentID compID);
#endif
  void alfFixedFilterBlkNonSimd(AlfClassifier** classifier, const CPelBuf& src, const Area& curBlk, const Area& blkDst, const CPelBuf& srcBeforeDb, const CPelBuf& srcF0, PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], int fixedFiltInd, int picWidth, int fixedFiltQpInd, int dirWindSize, const ClpRng& clpRng, const Pel clippingValues[4], ComponentID compID);
  void alfFixedFilterBlk(AlfClassifier** classifier, const CPelBuf& src, const Area& curBlk, const Area& blkDst, const CPelBuf& srcBeforeDb, const CPelBuf& srcF0, PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], int fixedFiltInd, int picWidth, int fixedFiltQpInd, int dirWindSize, const ClpRng& clpRng, const Pel clippingValues[4], ComponentID compID);
    template<AlfFixedFilterType filtType>
  static void fixedFilterBlk(AlfClassifier** classifier, const CPelBuf& src, const Area& curBlk, const Area& blkDst, const CPelBuf& srcBeforeDb, const CPelBuf& srcF0, PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], int fixedFiltInd, int picWidth, const short classIndFixed[NUM_CLASSES_FIX], int fixedFiltQpInd, int dirWindSize, const ClpRng& clpRng, const Pel clippingValues[4], ComponentID compID);
  void(*m_fixFilter13x13Db9Blk)(AlfClassifier** classifier, const CPelBuf& src, const Area& curBlk, const Area& blkDst, const CPelBuf& srcBeforeDb, const CPelBuf& srcF0, PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], int fixedFiltInd, int picWidth, const short classIndFixed[NUM_CLASSES_FIX], int fixedFiltQpInd, int dirWindSize, const ClpRng& clpRng, const Pel clippingValues[4], ComponentID compID);
  void(*m_fixFilter9x9Db9Blk)(AlfClassifier** classifier, const CPelBuf& src, const Area& curBlk, const Area& blkDst, const CPelBuf& srcBeforeDb, const CPelBuf& srcF0, PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], int fixedFiltInd, int picWidth, const short classIndFixed[NUM_CLASSES_FIX], int fixedFiltQpInd, int dirWindSize, const ClpRng& clpRng, const Pel clippingValues[4], ComponentID compID);
  void(*m_deriveClassificationLaplacianBig)(const Area& curBlk, uint32_t** laplacian[NUM_DIRECTIONS]);
  void(*m_deriveClassificationLaplacian)(const CPelBuf& srcLuma, const Area& blkDst, const Area& blk, uint32_t** laplacian[NUM_DIRECTIONS], const int side);
  int assignAct(int avg_varPrec, int shift, int noAct);
  static void calcClass(AlfClassifier** classifier, const Area& blkDst, const Area& cu, int dirWindSize, int classDir, int noDir, int noAct, int bitDepth, int subBlkSize, int mappingDir[NUM_DIR_FIX][NUM_DIR_FIX], uint32_t** laplacian[NUM_DIRECTIONS]);
  static void deriveClassificationLaplacianBig(const Area& curBlk, uint32_t** laplacian[NUM_DIRECTIONS]);
  static void deriveClassificationLaplacian(const CPelBuf& srcLuma, const Area& blkDst, const Area& blk, uint32_t** laplacian[NUM_DIRECTIONS], const int side);
  void deriveClassificationAndFixFilterResultsBlk(AlfClassifier*** classifier, PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], bool useFixedFilter, const CPelBuf& srcLuma
#if JVET_AD0222_ALF_RESI_CLASS
    , const CPelBuf& srcResiLuma
#endif
    , const CPelBuf& srcLumaBeforeDb, const uint8_t ctuPadFlag, const Area& blkDst, const Area& blk, const int bits, CodingStructure& cs, const ClpRng& clpRng, const Pel clippingValues[4], int qp, int fixedFilterSetIdx, int mappingDir[NUM_DIR_FIX][NUM_DIR_FIX], uint32_t** laplacian[NUM_DIRECTIONS], const int classifierIdx, 
#if JVET_AD0222_ALF_RESI_CLASS || JVET_X0071_ALF_BAND_CLASSIFIER
     const int multipleClassifierIdx, 
#endif
     int64_t ***tempData);
  void(*m_calcClass0)(AlfClassifier** classifier, const Area& blkDst, const Area& cu, int dirWindSize, int classDir, int noDir, int noAct, int bitDepth, int subBlkSize, int mappingDir[NUM_DIR_FIX][NUM_DIR_FIX], uint32_t** laplacian[NUM_DIRECTIONS]);
  void(*m_calcClass1)(AlfClassifier** classifier, const Area& blkDst, const Area& cu, int dirWindSize, int classDir, int noDir, int noAct, int bitDepth, int subBlkSize, int mappingDir[NUM_DIR_FIX][NUM_DIR_FIX], uint32_t** laplacian[NUM_DIRECTIONS]);
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  void(*m_calcClass2)(AlfClassifier** classifier, const Area& blkDst, const Area& cu, const CPelBuf& srcLuma, int subBlkSize, AlfClassifier** classifier0, int classifierIdx, int bitDepth 
#if JVET_AD0222_ALF_RESI_CLASS
    , const CPelBuf& srcLumaResi, uint32_t** buffer
#endif
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION
    , AlfClassifier** classifierCodingInfo
#endif
    );
  static void calcClassNew(AlfClassifier** classifier, const Area& blkDst, const Area& cu, const CPelBuf& srcLuma, int subBlkSize, AlfClassifier** classifier0, int classifierIdx, int bitDepth
#if JVET_AD0222_ALF_RESI_CLASS
    , const CPelBuf& srcResiLuma, uint32_t** buffer
#endif
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION
    , AlfClassifier** classifierCodingInfo
#endif
  );
#endif
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION
  static void textureClassMapping(AlfClassifier** classifier, const Area& blk, int classifierIdx, int subBlkSize, AlfClassifier** classifierCodingInfo);
  void(*m_textureClassMapping) (AlfClassifier** classifier, const Area& blk, int classifierIdx, int subBlkSize, AlfClassifier** classifierCodingInfo);

  static void calcAlfLumaCodingInfoBlk(CodingStructure& cs, AlfClassifier** classifier, const Area& blkDst, const Area& blkSrc, const CPelBuf& srcLuma, int subBlkSize, int classifierIdx, int bitDepth, const CPelBuf& srcLumaResi, uint32_t** buffer, const CPelBuf& srcCodingInfo);
  void(*m_calcAlfLumaCodingInfoBlk)(CodingStructure& cs, AlfClassifier** classifier, const Area& blkDst, const Area& blkSrc, const CPelBuf& srcLuma, int subBlkSize, int classifierIdx, int bitDepth, const CPelBuf& srcLumaResi, uint32_t** buffer, const CPelBuf& srcCodingInfo);
#endif
  void destroy();
#if !JVET_AE0139_ALF_IMPROVED_FIXFILTER
  static void deriveClassificationBlk(
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
    AlfClassifier** classifier,
#else
    AlfClassifier **classifier, 
#endif
    int **laplacian[NUM_DIRECTIONS], const CPelBuf &srcLuma, 
#if JVET_AD0222_ALF_RESI_CLASS
    const CPelBuf& srcResiLuma,
#endif
    const Area &blkDst, const Area &blk, const int shift
#if !ALF_IMPROVEMENT
                                    , const int vbCTUHeight, int vbPos
#endif
                                     );
#endif
  void deriveClassification( 
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS || JVET_AE0139_ALF_IMPROVED_FIXFILTER
    AlfClassifier*** classifier, 
#else
    AlfClassifier** classifier, 
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
    const int multipleClassifierIdx,
#endif
    const CPelBuf& srcLuma, 
#if JVET_AD0222_ALF_RESI_CLASS
    const CPelBuf& srcResiLuma,
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
    const CPelBuf& srcLumaBeforeDb, const uint8_t ctuPadFlag, bool useFixedFilter, CodingStructure& cs, const int fixedFilterclassifierIdx,
#endif
    const Area& blkDst, const Area& blk );
  template<AlfFilterType filtTypeCcAlf>
  static void filterBlkCcAlf(const PelBuf& dstBuf, const CPelUnitBuf& recSrc, const Area& blkDst, const Area& blkSrc,
                             const ComponentID compId, const AlfCoeff* filterCoeff, const ClpRngs& clpRngs,
                             CodingStructure& cs
#if !ALF_IMPROVEMENT
                            , int vbCTUHeight, int vbPos
#endif
#if JVET_AH0057_CCALF_COEFF_PRECISION
                            , const int coeffPrec
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
                            , const CPelUnitBuf& srcCrossChroma
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
                            , const CPelUnitBuf& srcResi
#endif
                            );

  template<AlfFilterType filtType> static void filterBlk(AlfClassifier** classifier, const PelUnitBuf& recDst,
#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF
                                                         const PelUnitBuf& recBeforeDb,
#endif
                                                         const CPelUnitBuf& recSrc, const Area& blkDst, const Area& blk,
                                                         const ComponentID compId, const AlfCoeff* filterSet,
                                                         const Pel* fClipSet, const ClpRng& clpRng, CodingStructure& cs
#if JVET_AI0084_ALF_RESIDUALS_SCALING
                                                         , bool applyScaling
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
                                                         , const PelUnitBuf& recF0, const PelUnitBuf& recF1
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
                                                         , const PelUnitBuf& recGauss
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
                                                         , const PelUnitBuf& resi
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
                                                         , char coeffBits
#endif
#if !ALF_IMPROVEMENT
                   , const int vbCTUHeight, int vbPos
#endif
                                                        );
#if !JVET_AE0139_ALF_IMPROVED_FIXFILTER                                           
  void (*m_deriveClassificationBlk)(AlfClassifier **classifier, int **laplacian[NUM_DIRECTIONS], const CPelBuf &srcLuma, const Area &blkDst, const Area &blk, const int shift
#if !ALF_IMPROVEMENT
                                  , const int vbCTUHeight, int vbPos
#endif
                                   );
#endif
  void (*m_filterCcAlf)(const PelBuf& dstBuf, const CPelUnitBuf& recSrc, const Area& blkDst, const Area& blkSrc, const ComponentID compId, const AlfCoeff* filterCoeff, const ClpRngs& clpRngs, CodingStructure& cs
#if !ALF_IMPROVEMENT
                        , int vbCTUHeight, int vbPos
#endif
#if JVET_AH0057_CCALF_COEFF_PRECISION
                        , const int coeffPrec
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
                        , const CPelUnitBuf& srcCrossChroma
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
                        , const CPelUnitBuf& srcResi
#endif
                       );
  void applyCcAlfFilter(CodingStructure& cs, ComponentID compID, const PelBuf& dstBuf, const PelUnitBuf& recYuvExt, uint8_t* filterControl, const AlfCoeff filterSet[MAX_NUM_CC_ALF_FILTERS][MAX_NUM_CC_ALF_CHROMA_COEFF],
                        const int      selectedFilterIdx
#if JVET_AH0057_CCALF_COEFF_PRECISION
                      , const int coeffPrec
#endif
                        );
  CcAlfFilterParam &getCcAlfFilterParam() { return m_ccAlfFilterParam; }
  uint8_t* getCcAlfControlIdc(const ComponentID compID)   { return m_ccAlfFilterControl[compID-1]; }
  void (*m_filter5x5Blk)(AlfClassifier** classifier, const PelUnitBuf& recDst, 
#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF
                         const PelUnitBuf& recBeforeDb,
#endif
                         const CPelUnitBuf& recSrc, const Area& blkDst, const Area& blk, const ComponentID compId, const AlfCoeff* filterSet, const Pel* fClipSet, const ClpRng& clpRng, CodingStructure& cs
#if JVET_AI0084_ALF_RESIDUALS_SCALING
                          , bool applyScaling
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
                         , const PelUnitBuf& recF0, const PelUnitBuf& recF1
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
                         , const PelUnitBuf& recGauss
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
                         , const PelUnitBuf& resi
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
                         , char coeffBits
#endif
#if !ALF_IMPROVEMENT
                        , const int vbCTUHeight, int vbPos
#endif
                        );
  void (*m_filter7x7Blk)(AlfClassifier** classifier, const PelUnitBuf& recDst, 
#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF
                         const PelUnitBuf& recBeforeDb,
#endif
                         const CPelUnitBuf& recSrc, const Area& blkDst, const Area& blk, const ComponentID compId, const AlfCoeff* filterSet, const Pel* fClipSet, const ClpRng& clpRng, CodingStructure& cs
#if JVET_AI0084_ALF_RESIDUALS_SCALING
                         , bool applyScaling
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
                         , const PelUnitBuf& recF0, const PelUnitBuf& recF1
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
                         , const PelUnitBuf& recGauss
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
                         , const PelUnitBuf& resi
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
                         , char coeffBits
#endif
#if !ALF_IMPROVEMENT
                        , const int vbCTUHeight, int vbPos
#endif
                        );
#if JVET_AI0084_ALF_RESIDUALS_SCALING
  void    alfAddCorrect(AlfClassifier** classifier, const PelUnitBuf& recDst, const CPelUnitBuf& recSrc, const Area& blkDst, int* idxCorr);
  void    alfAddCorrectChroma(CodingStructure& cs, PelUnitBuf& tmpYuvRecSAO);
  void    setAlfScaleMode(const int mode);
  int     getScaleCorrInt(const int s);
  double  getScaleCorrDouble(const int s);
  void    storeAlfScalePrev(CodingStructure& cs, Slice& slice);
  void    backupAlfScalePrev(std::vector<int>(&alfScalePrevBckup)[ALF_CTB_MAX_NUM_APS][ALF_MAX_NUM_ALTERNATIVES_LUMA]) const;
  void    restoreAlfScalePrev(const std::vector<int>(&alfScalePrevBckup)[ALF_CTB_MAX_NUM_APS][ALF_MAX_NUM_ALTERNATIVES_LUMA]);
  void    getAlfScalePrev(CodingStructure& cs, Slice& slice);
  std::vector<int>& getAlfScalePrev(const int apsIdx, const int alt) { return m_idxCorrPrev[apsIdx][alt]; }
  void    resetAlfScalePrev(Slice& slice);
#endif
#ifdef TARGET_SIMD_X86
  void initAdaptiveLoopFilterX86();
  template <X86_VEXT vext>
  void _initAdaptiveLoopFilterX86();
#endif
#if JVET_AK0065_TALF
  void TAlfProcess(CodingStructure& cs);
  TAlfCtbParam* m_tAlfCtbControl;
  std::vector<refComb> m_refCombs;
  TAlfCtbParam* getTAlfCtbControl() { return m_tAlfCtbControl; }
  void getRefPics(const CodingStructure& cs);
  bool getMotionOffset(const CodingStructure& cs, const Position pos, MvField* mvField, const TAlfMode mode, const int shapeIdx);
  static void setBiInput(Pel input[4][NUM_TALF_COEFF + 1][TALF_SBB_SIZE][TALF_SBB_SIZE], const CodingStructure& cs, const ComponentID compId, const CPelBuf& recBuf, const Pel clipMax[4][NUM_TALF_COEFF + 1], const Pel clipMin[4][NUM_TALF_COEFF + 1], const Position curPos, const int shapeIdx, const int picWidth, const int picHeight, const TAlfMode mode, std::vector<refComb>& refCombs, MvField* mvField, const int numOfClips
  );
  static void setUniInput(Pel input[4][NUM_TALF_COEFF + 1][TALF_SBB_SIZE][TALF_SBB_SIZE], const CodingStructure& cs, const ComponentID compId, const CPelBuf& recBuf, const Pel clipMax[4][NUM_TALF_COEFF + 1], const Pel clipMin[4][NUM_TALF_COEFF + 1], const Position curPos, const int shapeIdx, const int picWidth, const int picHeight, const TAlfMode mode, std::vector<refComb>& refCombs, MvField* mvField, const int numOfClips
  );
  static void filterBatchTAlf(Pel inputBatch[NUM_TALF_COEFF + 1][TALF_SBB_SIZE][TALF_SBB_SIZE], const AlfCoeff* filterCoeff, const Position pos, PelBuf& dstBuf, PelBuf& recBuf, const int numCoeff, const int offset, const int shift, const ClpRng& clpRng);
  static int groupSumTAlf(Pel* a, Pel* b);
  void filterBlkTAlf(CodingStructure& cs, const ComponentID compId, PelBuf& recBuf0, PelBuf& recBuf1, const UnitArea& ctu, TAlfCtbParam& ctbControl, std::vector<TAlfFilterParam>& params, const TAlfControl talfControl);
  void applyTAlfFilter(CodingStructure& cs, const ComponentID compId, PelUnitBuf& recAfterALF, PelUnitBuf& recBeforeALF, std::vector<TAlfFilterParam>& params, TAlfCtbParam* tAlfControl, const TAlfControl talfControl);
  void (*m_setTAlfInput[2])(Pel input[4][NUM_TALF_COEFF + 1][TALF_SBB_SIZE][TALF_SBB_SIZE], const CodingStructure& cs, const ComponentID compId, const CPelBuf& recBuf, const Pel clipMax[4][NUM_TALF_COEFF + 1], const Pel clipMin[4][NUM_TALF_COEFF + 1], const Position curPos, const int shapeIdx, const int picWidth, const int picHeight, const TAlfMode mode, std::vector<refComb>& refCombs, MvField* mvField, const int numOfClips
  );
  int  (*m_groupSumTAlf)(Pel* a, Pel* b);
  void (*m_filterBatchTAlf)(Pel inputBatch[NUM_TALF_COEFF + 1][TALF_SBB_SIZE][TALF_SBB_SIZE], const AlfCoeff* filterCoeff, const Position pos, PelBuf& dstBuf, PelBuf& recBuf, const int numCoeff, const int offset, const int shift, const ClpRng& clpRng);
#endif

protected:
  bool isCrossedByVirtualBoundaries( const CodingStructure& cs, const int xPos, const int yPos, const int width, const int height, bool& clipTop, bool& clipBottom, bool& clipLeft, bool& clipRight, int& numHorVirBndry, int& numVerVirBndry, int horVirBndryPos[], int verVirBndryPos[], int& rasterSliceAlfPad );

  CcAlfFilterParam       m_ccAlfFilterParam;
  uint8_t*               m_ccAlfFilterControl[2] = { nullptr };
#if !JVET_AE0139_ALF_IMPROVED_FIXFILTER
  static const int             m_classToFilterMapping[ALF_NUM_FIXED_FILTER_SETS][MAX_NUM_ALF_CLASSES];
  static const AlfCoeff        m_fixedFilterSetCoeff[ALF_FIXED_FILTER_NUM][MAX_NUM_ALF_LUMA_COEFF];
  AlfCoeff m_fixedFilterSetCoeffDec[ALF_NUM_FIXED_FILTER_SETS][MAX_NUM_ALF_CLASSES * MAX_NUM_ALF_LUMA_COEFF];
#endif
#if ALF_IMPROVEMENT
  int                          m_numLumaAltAps[ALF_CTB_MAX_NUM_APS];
  AlfCoeff                     m_coeffApsLuma[ALF_CTB_MAX_NUM_APS][ALF_MAX_NUM_ALTERNATIVES_LUMA][MAX_NUM_ALF_LUMA_COEFF * MAX_NUM_ALF_CLASSES];
  AlfClipIdx                   m_clippApsLuma[ALF_CTB_MAX_NUM_APS][ALF_MAX_NUM_ALTERNATIVES_LUMA][MAX_NUM_ALF_LUMA_COEFF * MAX_NUM_ALF_CLASSES];
  Pel                          m_clipValsApsLuma[ALF_CTB_MAX_NUM_APS][ALF_MAX_NUM_ALTERNATIVES_LUMA][MAX_NUM_ALF_LUMA_COEFF * MAX_NUM_ALF_CLASSES];
#else
  AlfCoeff m_coeffApsLuma[ALF_CTB_MAX_NUM_APS][MAX_NUM_ALF_LUMA_COEFF * MAX_NUM_ALF_CLASSES];
  AlfClipIdx m_clippApsLuma[ALF_CTB_MAX_NUM_APS][MAX_NUM_ALF_LUMA_COEFF * MAX_NUM_ALF_CLASSES];
  Pel                          m_clipValsApsLuma[ALF_CTB_MAX_NUM_APS][MAX_NUM_ALF_LUMA_COEFF * MAX_NUM_ALF_CLASSES];
#endif
#if !JVET_AE0139_ALF_IMPROVED_FIXFILTER
  Pel                          m_clipDefault[MAX_NUM_ALF_CLASSES * MAX_NUM_ALF_LUMA_COEFF];
#endif
  bool                         m_created = false;
  AlfParam*                    m_alfParamChroma;
  EnumArray<std::array<Pel, MAX_ALF_NUM_CLIP_VALS>, ChannelType> m_alfClippingValues;
  std::vector<AlfFilterShape>  m_filterShapesCcAlf[2];
  EnumArray<std::vector<AlfFilterShape>, ChannelType>            m_filterShapes;
#if ALF_IMPROVEMENT
  AlfFilterType                m_filterTypeApsLuma[ALF_CTB_MAX_NUM_APS];
  AlfFilterType                m_filterTypeApsChroma;
  EnumArray<std::vector<bool>, ChannelType> m_filterTypeTest;
  EnumArray<std::vector<int>,  ChannelType> m_filterTypeToStatIndex;
  AlfCoeff                     m_coeffFinal[ALF_MAX_NUM_ALTERNATIVES_LUMA][MAX_NUM_ALF_CLASSES * MAX_NUM_ALF_LUMA_COEFF];
  AlfClipIdx                   m_clippFinal[ALF_MAX_NUM_ALTERNATIVES_LUMA][MAX_NUM_ALF_CLASSES * MAX_NUM_ALF_LUMA_COEFF];
  Pel                          m_clipValsFinal[ALF_MAX_NUM_ALTERNATIVES_LUMA][MAX_NUM_ALF_CLASSES * MAX_NUM_ALF_LUMA_COEFF];
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  char                         m_coeffBitsApsLuma[ALF_CTB_MAX_NUM_APS][ALF_MAX_NUM_ALTERNATIVES_LUMA];
  char                         m_coeffBitsFinal[ALF_MAX_NUM_ALTERNATIVES_LUMA];
#endif
#else
  AlfCoeff                     m_coeffFinal[MAX_NUM_ALF_CLASSES * MAX_NUM_ALF_LUMA_COEFF];
  AlfClipIdx                   m_clippFinal[MAX_NUM_ALF_CLASSES * MAX_NUM_ALF_LUMA_COEFF];
  Pel                          m_clipValsFinal[MAX_NUM_ALF_CLASSES * MAX_NUM_ALF_LUMA_COEFF];
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  char                         m_coeffBitsApsLuma[ALF_CTB_MAX_NUM_APS];
  char                         m_coeffBitsFinal;
#endif
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS || JVET_AE0139_ALF_IMPROVED_FIXFILTER
  char                         m_classifierIdxApsLuma[ALF_CTB_MAX_NUM_APS][ALF_MAX_NUM_ALTERNATIVES_LUMA];
  char                         m_classifierFinal[ALF_MAX_NUM_ALTERNATIVES_LUMA];
  AlfClassifier**              m_classifier[ALF_NUM_CLASSIFIER_STORAGE];
#else
  AlfClassifier**              m_classifier;
#endif
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION
  AlfClassifier**              m_classifierCodingInfo;
#endif
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION || JVET_AK0121_LOOPFILTERS_OFFSET_REFINEMENT
  PelStorage                   m_tempBufCodingInfo;
  PelStorage                   m_tempBufCodingInfo2;
#endif
  AlfCoeff                     m_chromaCoeffFinal[ALF_MAX_NUM_ALTERNATIVES_CHROMA][MAX_NUM_ALF_CHROMA_COEFF];
  AlfClipIdx                   m_chromaClippFinal[ALF_MAX_NUM_ALTERNATIVES_CHROMA][MAX_NUM_ALF_CHROMA_COEFF];
  Pel                          m_chromaClipValsFinal[ALF_MAX_NUM_ALTERNATIVES_CHROMA][MAX_NUM_ALF_CHROMA_COEFF];
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  uint8_t*                     m_ctuPadFlag;
  PelStorage                   m_fixedFilterPel[NUM_FIX_SETS_STORAGE];
  PelStorage                   m_tempBufFixedFilter[NUM_FIX_CLASSIFIER];
  const int                    usedWindowIdx[NUM_FIX_CLASSIFIER] = { 1, 5 };
  int                          m_mappingDir[NUM_DIR_FIX][NUM_DIR_FIX];
  uint32_t**                   m_laplacian[NUM_DIRECTIONS];
  uint32_t*                    m_laplacianPtr[NUM_DIRECTIONS][(m_CLASSIFICATION_BLK_SIZE + 10) >> 1];
  uint32_t                     m_laplacianData[NUM_DIRECTIONS][(m_CLASSIFICATION_BLK_SIZE + 10) >> 1][((m_CLASSIFICATION_BLK_SIZE + 16) >> 1) + 8];
  int64_t**                    m_tempData[4];
  int64_t*                     m_tempDataPtr[4][(m_CLASSIFICATION_BLK_SIZE + 10) >> 1];
  int64_t                      m_tempDataData[4][(m_CLASSIFICATION_BLK_SIZE + 10) >> 1][((m_CLASSIFICATION_BLK_SIZE + 16) >> 1) + 8];
#else
  int**                        m_laplacian[NUM_DIRECTIONS];
  int *                        m_laplacianPtr[NUM_DIRECTIONS][m_CLASSIFICATION_BLK_SIZE + 5];
  int m_laplacianData[NUM_DIRECTIONS][m_CLASSIFICATION_BLK_SIZE + 5][m_CLASSIFICATION_BLK_SIZE + 5];
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
  PelStorage                   m_tempBufGaussFilter;
  PelStorage                   m_tempBufGaussFilter2;
#endif

  AlfMode *m_modes[MAX_NUM_COMPONENT];

  PelStorage                   m_tempBuf;
  PelStorage                   m_tempBuf2;
#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF
  PelStorage                   m_tempBufBeforeDb;
  PelStorage                   m_tempBufBeforeDb2;
#endif
#if JVET_AD0222_ALF_RESI_CLASS || JVET_AJ0188_CODING_INFO_CLASSIFICATION || JVET_AF0197_CCALF_LUMA_RESI_INPUT \
  || JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
  PelStorage                   m_tempBufResi;
  PelStorage                   m_tempBufResi2;
#endif
  BitDepths                    m_inputBitDepth;
  int                          m_picWidth;
  int                          m_picHeight;
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER || JVET_AK0065_TALF
  int                          m_picWidthChroma;
  int                          m_picHeightChroma;
#endif
  int                          m_maxCUWidth;
  int                          m_maxCUHeight;
  int                          m_maxCUDepth;
  int                          m_numCTUsInWidth;
  int                          m_numCTUsInHeight;
  int                          m_numCTUsInPic;
#if !ALF_IMPROVEMENT
  int                          m_alfVBLumaPos;
  int                          m_alfVBChmaPos;
  int                          m_alfVBLumaCTUHeight;
  int                          m_alfVBChmaCTUHeight;
#endif
  ChromaFormat                 m_chromaFormat;
  ClpRngs                      m_clpRngs;

#if JVET_AI0084_ALF_RESIDUALS_SCALING
  int                          m_nbCorr;
  std::vector<int>             m_scaleCorr;
  int                          m_nbCorrChroma;
  std::vector<int>             m_scaleCorrChroma;
  std::vector<int>             m_idxCorrPrev[ALF_CTB_MAX_NUM_APS][ALF_MAX_NUM_ALTERNATIVES_LUMA];
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  const char getCoeffPrecision(AlfMode m) const
  {
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
    return m_coeffBitsApsLuma[alfLumaApsIdx(m)][alfLumaAltIdx(m)];
#elif ALF_IMPROVEMENT
    return isAlfLumaFixed(m) ? COEFF_SCALE_BITS : m_coeffBitsApsLuma[alfLumaApsIdx(m)][alfLumaAltIdx(m)];
#else
    return isAlfLumaFixed(m) ? COEFF_SCALE_BITS : m_coeffBitsApsLuma[m - AlfMode::LUMA0];
#endif
  }
#endif
  const AlfCoeff* getCoeffVals(AlfMode m) const
  {
#if ALF_IMPROVEMENT
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
    return m_coeffApsLuma[alfLumaApsIdx(m)][alfLumaAltIdx(m)];
#else
    return isAlfLumaFixed(m) ? m_fixedFilterSetCoeffDec[m - AlfMode::LUMA_FIXED0] : m_coeffApsLuma[alfLumaApsIdx(m)][alfLumaAltIdx(m)];
#endif
#else
    return isAlfLumaFixed(m) ? m_fixedFilterSetCoeffDec[m - AlfMode::LUMA_FIXED0] : m_coeffApsLuma[m - AlfMode::LUMA0];
#endif
  }
  const Pel* getClipVals(AlfMode m) const
  {
#if ALF_IMPROVEMENT
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
    return m_clipValsApsLuma[alfLumaApsIdx(m)][alfLumaAltIdx(m)];
#else
    return isAlfLumaFixed(m) ? m_clipDefault : m_clipValsApsLuma[alfLumaApsIdx(m)][alfLumaAltIdx(m)];
#endif
#else
    return isAlfLumaFixed(m) ? m_clipDefault : m_clipValsApsLuma[m - AlfMode::LUMA0];
#endif
  }

#if ENABLE_SIMD_OPT_ALF_CHOLESKY
  public:
#if JVET_AF0177_ALF_COV_FLOAT
    using cholesky_float_t = float;
#else
    using cholesky_float_t = double;
#endif
    using cholesky_matrix = cholesky_float_t[MAX_NUM_ALF_LUMA_COEFF][MAX_NUM_ALF_LUMA_COEFF];
    static constexpr cholesky_float_t cholesky_reg_sqr = cholesky_float_t(0.0000001);
    static int(*m_fastCholeskyDec)(cholesky_matrix inpMatr, cholesky_matrix outMatr, int numEq);
    static int fastCholeskyDec(cholesky_matrix inpMatr, cholesky_matrix outMatr, int numEq);
#endif
};
#endif
