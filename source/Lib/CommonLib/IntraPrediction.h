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

/** \file     IntraPrediction.h
    \brief    prediction class (header)
*/

#ifndef __INTRAPREDICTION__
#define __INTRAPREDICTION__


// Include files
#include "Unit.h"
#include "Buffer.h"
#include "Picture.h"
#if TIMD || SGPM || JVET_AH0136_CHROMA_REORDERING
#include "RdCost.h"
#endif
#include "CommonLib/InterpolationFilter.h"
#if JVET_AJ0249_NEURAL_NETWORK_BASED  
#include "IntraPredictionNN.h"
#endif
#include "MatrixIntraPrediction.h"
#if JVET_AK0118_BF_FOR_INTRA_PRED
#include "CommonLib/BilateralFilter.h"
#include "CommonLib/Reshape.h"
#endif

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS || TMRL_CHROMA
#include "CommonLib/InterPrediction.h"
class InterPrediction;
#endif
//! \ingroup CommonLib
//! \{

// ====================================================================================================================
// Class definition
// ====================================================================================================================

/// prediction class
enum PredBuf
{
  PRED_BUF_UNFILTERED = 0,
  PRED_BUF_FILTERED   = 1,
  NUM_PRED_BUF        = 2
};

static constexpr uint32_t MAX_INTRA_FILTER_DEPTHS=8;
#if INTRA_TMP
class TempLibFast
{
public:
  int   m_pX;           //offset X
  int   m_pY;           //offset Y
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  Mv    m_windTL;       // TL offset of refine window
  Mv    m_windBR;       // BR offset of refine window
  bool m_isTransferredLeft;
  bool m_isTransferredTop;
#endif
  short m_pId;          //frame id
#if JVET_AD0086_ENHANCED_INTRA_TMP
  int   m_rId;
#endif

  TempLibFast();
  ~TempLibFast();
#if JVET_AD0086_ENHANCED_INTRA_TMP
  TempLibFast(const int pX, const int pY
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
    , const Mv windTL, const Mv windBR, const bool isTransferredLeft, const bool isTransferredTop
#endif
    , const int rId)
  {
    m_pX = pX;
    m_pY = pY;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
    m_windTL = windTL;
    m_windBR = windBR;
    m_isTransferredLeft = isTransferredLeft;
    m_isTransferredTop = isTransferredTop;
#endif
    m_rId = rId;
  };
#endif

  void  initTemplateDiff              ( unsigned int uiPatchWidth, unsigned int uiPatchHeight, unsigned int uiBlkWidth, unsigned int uiBlkHeight, int bitDepth );

  int   getX                          ()       { return m_pX;      }
  int   getY                          ()       { return m_pY;      }
};

#if JVET_AD0086_ENHANCED_INTRA_TMP
#if JVET_AH0200_INTRA_TMP_BV_REORDER
class TempLibFracFast
{
public:
  int   m_subpel;
  int   m_fracDir;

  TempLibFracFast();
  ~TempLibFracFast();
  TempLibFracFast(const int pPrec, const int pDirt)
  {
    m_subpel = pPrec, m_fracDir = pDirt;
  };
};
#endif
#endif

typedef short TrainDataType;
#endif
#if CONVO_CROSS_COMP_MODEL
typedef int64_t TCccmCoeff;
#if JVET_AJ0237_INTERNAL_12BIT
#define FIXED_MULT(x, y, round, bits) TCccmCoeff((int64_t(x)*(y) + round) >> bits )
#else
#define FIXED_MULT(x, y) TCccmCoeff((int64_t(x)*(y) + CCCM_DECIM_ROUND) >> CCCM_DECIM_BITS )
#endif

struct CccmModel
{
  CccmModel( int num, int bitdepth )
  {
    bd = bitdepth;
    midVal = ( 1 << ( bitdepth - 1 ) );
    params.resize( num );
#if JVET_AJ0237_INTERNAL_12BIT
    decimBits = DECIM_BITS(bd);
    decimRound = (1 << (decimBits - 1));
#endif
  }

  ~CccmModel() {}

  std::vector<TCccmCoeff> params;
  int        bd;
  int        midVal;
#if JVET_AJ0237_INTERNAL_12BIT
  int        decimRound;
  int        decimBits;
#endif

  const int getNumParams() const
  {
    return (int)params.size();
  }

  void clearModel()
  {
    const int numParams = (int)params.size();

    std::fill( params.begin(), params.end(), 0 );
#if JVET_AJ0237_INTERNAL_12BIT
    params[numParams - 1] = (TCccmCoeff)1 << decimBits; // Default bias to 1
#else
    params[numParams - 1] = 1 << CCCM_DECIM_BITS; // Default bias to 1
#endif
  }

  Pel convolve(Pel* vector)
  {
    TCccmCoeff sum = 0;

    for( int i = 0; i < params.size(); i++)
    {
      sum += params[i] * vector[i];
    }

#if JVET_AJ0237_INTERNAL_12BIT
    return Pel( (sum + decimRound) >> decimBits);
#else
    return Pel( (sum + CCCM_DECIM_ROUND ) >> CCCM_DECIM_BITS );
#endif
  }

  Pel nonlinear(const Pel val) const { return (val * val + midVal) >> bd; }
  Pel bias     ()              const { return midVal; }
#if JVET_AL0153_ALF_CCCM
  CccmModel() {}
  bool valid()
  {
#if JVET_AJ0237_INTERNAL_12BIT
    for (std::vector<TCccmCoeff>::iterator it = params.begin(); it < params.end(); it++)
    {
      if (abs(*it) > (4 << decimBits))
      {
        return false;
      }
    }
    return true;
#else
    return std::none_of(params.begin(), params.end(), [](TCccmCoeff x) {return abs(x) > (4 << CCCM_DECIM_BITS);});
#endif
  }
#endif
#if INTER_CCCM
  void setBd(const int bitdepth)
  {
    bd = bitdepth;
    midVal = (1 << (bitdepth - 1));
  }
#endif
};

struct CccmCovariance
{
  CccmCovariance() {}
  ~CccmCovariance() {}

  void solve1                      ( const Pel A[CCCM_NUM_PARAMS_MAX][CCCM_REF_SAMPLES_MAX], const Pel* C, const int sampleNum, const int chromaOffset, CccmModel& model );
  void solve2                      ( const Pel A[CCCM_NUM_PARAMS_MAX][CCCM_REF_SAMPLES_MAX], const Pel* Cb, const Pel* Cr, const int sampleNum, const int chromaOffsetCb, const int chromaOffsetCr, CccmModel& modelCb, CccmModel& modelCr
#if INTER_CCCM
    , const bool interCccmMode = false
#endif
  );
#if JVET_AL0153_ALF_CCCM
  void solve3                      ( TCccmCoeff ATA[CCCM_NUM_PARAMS_MAX][CCCM_NUM_PARAMS_MAX], TCccmCoeff ATCb[CCCM_NUM_PARAMS_MAX], TCccmCoeff ATCr[CCCM_NUM_PARAMS_MAX], const int sampleNum, const int chromaOffsetCb, const int chromaOffsetCr, CccmModel& modelCb, CccmModel& modelCr, const bool interCccmMode );
#else
private:
#endif
#if EIP
  void solveEip                    ( const TCccmCoeff* A, const TCccmCoeff* Y, const int sampleNum, const int lumaOffset, CccmModel& model, bool bMm = false);
#endif
  TCccmCoeff ATA[CCCM_NUM_PARAMS_MAX][CCCM_NUM_PARAMS_MAX];
  TCccmCoeff ATCb[CCCM_NUM_PARAMS_MAX];
  TCccmCoeff ATCr[CCCM_NUM_PARAMS_MAX];
  TCccmCoeff C[CCCM_NUM_PARAMS_MAX][CCCM_NUM_PARAMS_MAX + 2];
#if JVET_AL0153_ALF_CCCM
private:
#endif
#if JVET_AJ0237_INTERNAL_12BIT
  void gaussBacksubstitution       ( TCccmCoeff* x, int numEq, int col, int round, int bits);
#else
  void gaussBacksubstitution       ( TCccmCoeff* x, int numEq, int col );
#endif
  void gaussElimination            ( TCccmCoeff A[CCCM_NUM_PARAMS_MAX][CCCM_NUM_PARAMS_MAX], TCccmCoeff* y0, TCccmCoeff* x0, TCccmCoeff* y1, TCccmCoeff* x1, int numEq, int numFilters, int bd
#if JVET_AL0153_ALF_CCCM || INTER_CCCM
    , const bool interCccmMode = false
#endif
);
};
#endif

class IntraPrediction
{
public:
#if MMLM
  bool m_encPreRDRun;
#endif
#if CONVO_CROSS_COMP_MODEL
  CccmCovariance m_cccmSolver;
  Pel m_samples[CCCM_NUM_PARAMS_MAX];
  Pel m_a[CCCM_NUM_PARAMS_MAX][CCCM_REF_SAMPLES_MAX];
  Pel m_cb[CCCM_REF_SAMPLES_MAX];
  Pel m_cr[CCCM_REF_SAMPLES_MAX];

  Pel* m_cccmLumaBuf[CCCM_NUM_PRED_FILTER];
#endif
#if PDP
  Pel  m_ref[ MAX_PDP_SIZE * 6 ];
  Pel  m_refShort[ MAX_PDP_SIZE * 6 ];
  bool m_refAvailable;
#if PDP
  Pel m_leftRef[256]      = { 0 };
  Pel m_leftRefShort[256] = { 0 };
#endif
#endif
#if INTRA_OBMC
  int  m_intraOBMCNeighState;
  bool m_refSampleForOBMC;
  Pel  m_refSampleForOBMCBuf[MAX_INTRA_SIZE + 3];
  Pel  m_refSampleForOBMCBufFiltered[MAX_INTRA_SIZE + 3];
#endif
#if SECONDARY_MPM
  uint8_t m_intraMPM[NUM_MOST_PROBABLE_MODES];
  uint8_t m_intraNonMPM[NUM_NON_MPM_MODES];
#endif
#if PDP_STORAGE
  Pel* m_pdpIntraPredBufIP[NUM_LUMA_MODE];
  bool m_pdpIntraPredReady[NUM_LUMA_MODE];
#endif
#if PDP
  bool m_mpmIncludedPdpMode[NUM_LUMA_MODE] = { false };
#endif
protected:
#if TIMD
  Pel      m_refBuffer[MAX_NUM_COMPONENT][NUM_PRED_BUF][((MAX_CU_SIZE << 3) + 1 + MAX_REF_LINE_IDX) * 2];
#else
  Pel      m_refBuffer[MAX_NUM_COMPONENT][NUM_PRED_BUF][(MAX_CU_SIZE * 2 + 1 + MAX_REF_LINE_IDX) * 2];
#endif
  uint32_t m_refBufferStride[MAX_NUM_COMPONENT];

  static const int angTable[32];
  static const int invAngTable[32];
#if TIMD
  static const int extAngTable[32 << 1];
  static const int extInvAngTable[32 << 1];
#endif
#if SGPM || JVET_AD0086_ENHANCED_INTRA_TMP
#if RSGPM
  std::vector <int16_t> m_blendBuf;
#endif
  InterpolationFilter m_if;
#endif
#if JVET_AB0157_INTRA_FUSION
  Pel m_refBuffer2nd[MAX_NUM_COMPONENT][(MAX_CU_SIZE * 2 + 1 + MAX_REF_LINE_IDX) * 2];
#endif
#if EIP
  Pel        m_eipBuffer[(MAX_EIP_SIZE * 2 + MAX_EIP_REF_SIZE) * (MAX_EIP_SIZE * 2 + MAX_EIP_REF_SIZE)];
  Pel        m_eipYBuffer[NUM_EIP_BASE_RECOTYPE][MAX_EIP_SIZE * MAX_EIP_SIZE * 2];
  Pel        m_eipPredTpl[2][MAX_EIP_SIZE * EIP_TPL_SIZE];
  TCccmCoeff ATABuf[NUM_EIP_COMB][((EIP_FILTER_TAP + 1) * EIP_FILTER_TAP) >> 1];
  TCccmCoeff ATYBuf[NUM_EIP_COMB][EIP_FILTER_TAP];
  bool       bSrcBufFilled[NUM_EIP_SHAPE * NUM_EIP_BASE_RECOTYPE];
  bool       bDstBufFilled[NUM_EIP_BASE_RECOTYPE];
  int        numSamplesBuf[NUM_EIP_BASE_RECOTYPE];
  Pel        m_eipBias;
  int        m_eipClipMin;
  int        m_eipClipMax;
  Pel        m_mmEipInputs[2][CCCM_NUM_PARAMS_MAX][CCCM_REF_SAMPLES_MAX];
  Pel        m_eipAvg;
  TCccmCoeff mmEipATABuf[2][NUM_EIP_COMB][((EIP_FILTER_TAP + 1) * EIP_FILTER_TAP) >> 1];
  TCccmCoeff mmEipATYBuf[2][NUM_EIP_COMB][EIP_FILTER_TAP];
  Pel        m_mmEipYBuffer[(NUM_EIP_SHAPE * NUM_EIP_BASE_RECOTYPE) << 1][MAX_EIP_SIZE * MAX_EIP_SIZE * 2];
  int        numMmSamplesBuf[2][NUM_EIP_SHAPE * NUM_EIP_BASE_RECOTYPE];
  int        m_numSigEip;
#endif

private:
#if EIP
  RdCost *m_eipSadCost;
#endif
#if CONVO_CROSS_COMP_MODEL
  Area m_cccmBlkArea;
  Area m_cccmRefArea;
  int  m_cccmLumaOffset;
#endif

  Pel* m_yuvExt2[MAX_NUM_COMPONENT][4];
#if CIIP_EXTENSION
  Pel* m_yuvExt2PDPC[MAX_NUM_COMPONENT][4];
#endif 
  int  m_yuvExtSize2;

  static const uint8_t m_aucIntraFilter[MAX_INTRA_FILTER_DEPTHS];
#if LMS_LINEAR_MODEL
  unsigned m_auShiftLM[32]; // Table for substituting division operation by multiplication
#endif
#if JVET_AD0086_ENHANCED_INTRA_TMP
  Area m_tmpRefArea[MTMP_NUM];
  Pel* m_tmpRefBuf[MTMP_NUM];
#endif
#if TIMD
  static const uint8_t m_aucIntraFilterExt[MAX_INTRA_FILTER_DEPTHS];
#endif
#if TIMD || SGPM || JVET_AH0136_CHROMA_REORDERING
  RdCost* m_timdSatdCost;
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  RdCost* m_itmpSatdCost;
#endif

  struct IntraPredParam //parameters of Intra Prediction
  {
    bool refFilterFlag;
    bool applyPDPC;
#if GRAD_PDPC
    bool useGradPDPC;
#endif
    bool isModeVer;
    int  multiRefIndex;
    int  intraPredAngle;
    int  absInvAngle;
    bool interpolationFlag;
    int  angularScale;
#if JVET_AB0157_INTRA_FUSION
    bool fetchRef2nd;
    bool applyFusion;
#endif
    // clang-format off
    IntraPredParam()
      : refFilterFlag(false)
      , applyPDPC(false)
#if GRAD_PDPC
      , useGradPDPC(false)
#endif
      , isModeVer(false)
      , multiRefIndex(-1)
      , intraPredAngle(std::numeric_limits<int>::max())
      , absInvAngle(std::numeric_limits<int>::max())
      , interpolationFlag(false)
      , angularScale(-1)
#if JVET_AB0157_INTRA_FUSION
      , fetchRef2nd(false)
      , applyFusion(false)
#endif
    // clang-format on
    {
    }
  };

  IntraPredParam m_ipaParam;

#if JVET_AD0120_LBCCP
  Pel* m_pLbccpTemp;
#endif
  Pel* m_piTemp;
  Pel* m_pMdlmTemp; // for MDLM mode
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  Pel* m_decoderDerivedCcpProbeTemplateT[2];
  Pel* m_decoderDerivedCcpProbeTemplateL[2];
  Pel* m_ddCCPFusionTempCb[MAX_DDCCP_CAND_LIST_SIZE];
  Pel* m_ddCCPFusionTempCr[MAX_DDCCP_CAND_LIST_SIZE];
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  Pel* m_ccpFusionTempCb[ MAX_CCP_CAND_LIST_INIT_SIZE ];
  Pel* m_ccpFusionTempCr[ MAX_CCP_CAND_LIST_INIT_SIZE ];
#else
  Pel* m_ccpFusionTempCb[MAX_CCP_CAND_LIST_SIZE];
  Pel* m_ccpFusionTempCr[MAX_CCP_CAND_LIST_SIZE];
#endif
#endif
#if JVET_AA0126_GLM
  Pel* m_glmTemp[NUM_GLM_IDC];
  Area m_glmRefArea;
  Pel* m_glmGradBuf[NUM_GLM_IDC];
  int  m_glmLumaOffset;
#endif
  MatrixIntraPrediction m_matrixIntraPred;
#if JVET_AG0136_INTRA_TMP_LIC
  std::array<std::array<std::array<int, 7>, MTMP_NUM>, 4> m_memLicParams;
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED  
  IntraPredictionNN        m_intraPredNN;
#endif
#if DIMD_FOR_TRANSFORM || DIMD
  inline static bool use2x2EdgeOperator(const Size& sz) { return sz.area() <= DIMD_SMALL_BLOCK_THR ? true : false; };
  static void  buildHistogram(const Pel *pReco, ptrdiff_t iStride, uint32_t uiHeight, uint32_t uiWidth, int* piHistogram, int direction
#if JVET_AK0217_INTRA_MTSS
    , const bool subsampling = false
#endif
    , const int filterSizeIdx = 0// 0 - default, 1 - small
  );
  static void buildHistogramAdaptive(const Pel *pReco, ptrdiff_t iStride, uint32_t uiHeight, uint32_t uiWidth, uint32_t* uiSizeExt, int *piHistogram, int direction,
                  const int cuHeight, const int cuWidth, int maxTemplateSize, bool* isExtraAvailable, uint64_t maxAmp
                  , const int filterSizeIdx = 0// 0 - default, 1 - small
);
#endif
#if DIMD || TIMD
  void(*m_twoPredBlending)       ( Pel* pDst, ptrdiff_t strideDst, Pel* pSrc, ptrdiff_t strideSrc, int8_t w0, int8_t w1, int width, int height, int shift );
  void(*m_threePredBlending)     ( Pel* pDst, ptrdiff_t strideDst, Pel* pSrc0, ptrdiff_t strideSrc0, Pel* pSrc1, ptrdiff_t strideSrc1, int8_t w0, int8_t w1, int8_t w2, int width, int height, int shift);
  void(*m_multPredBlending)      ( Pel* pDst, ptrdiff_t strideDst, Pel** pSrc, ptrdiff_t* strideSrc, int8_t* w, const int blendNum, int width, int height, int shift);
public:
  static void twoPredBlending    ( Pel* pDst, ptrdiff_t strideDst, Pel* pSrc, ptrdiff_t strideSrc, int8_t w0, int8_t w1, int width, int height, int shift );
  static void threePredBlending  ( Pel* pDst, ptrdiff_t strideDst, Pel* pSrc0, ptrdiff_t strideSrc0, Pel* pSrc1, ptrdiff_t strideSrc1, int8_t w0, int8_t w1, int8_t w2, int width, int height, int shift );
  static void multPredBlending   ( Pel* pDst, ptrdiff_t strideDst, Pel** pSrc, ptrdiff_t* strideSrc, int8_t* w, const int blendNum, int width, int height, int shift);
private:
#endif
protected:
  ChromaFormat  m_currChromaFormat;
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  int8_t                    m_evalIdx;
#endif
  int m_topRefLength;
  int m_leftRefLength;
  ScanElement* m_scanOrder;
  bool         m_bestScanRotationMode;
#if DIMD || TIMD || SGPM || TMRL || INTRA_TMP || JVET_AH0136_CHROMA_REORDERING || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  std::vector<PelStorage> m_tempBuffer;
#endif
#if INTRA_TMP
  int          m_uiPartLibSize;
#if JVET_AD0086_ENHANCED_INTRA_TMP
  static_vector<TempLibFast, MTMP_NUM> m_mtmpCandList;
  static_vector<uint64_t, MTMP_NUM>    m_mtmpCostList;
#if JVET_AH0200_INTRA_TMP_BV_REORDER
  static_vector<TempLibFracFast, TMP_BV_REORDER_MAX> m_mtmpFracCandList[MTMP_NUM];
  static_vector<uint64_t, TMP_BV_REORDER_MAX>    m_mtmpFracCostList[MTMP_NUM];
  int m_log2SizeTop;
  int m_log2SizeLeft;
  int m_sizeTopLeft;
  int m_topMeanTar;
  int m_leftMeanTar;
#endif
#endif
#if JVET_AG0136_INTRA_TMP_LIC
  static_vector<TempLibFast, MTMP_NUM> m_mtmpCandListUseMR;
  static_vector<uint64_t, MTMP_NUM>    m_mtmpCostListUseMR;
#endif
#if JVET_AG0136_INTRA_TMP_LIC
  IntraTMPFusionInfo m_tmpFusionInfoUseMR[TMP_GROUP_IDX << 1];
#endif
  Pel*         m_refPicUsed;
  Picture*     m_refPicBuf;
  ptrdiff_t m_uiPicStride;
  unsigned int m_uiVaildCandiNum;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  Pel* m_pppTarPatch;
#else
  Pel***       m_pppTarPatch;
#endif
#if JVET_AD0086_ENHANCED_INTRA_TMP
  int                m_tmpXdisp[MTMP_NUM];
  int                m_tmpYdisp[MTMP_NUM];
#if JVET_AG0136_INTRA_TMP_LIC
  int                m_tmpXdispUseMR[MTMP_NUM];
  int                m_tmpYdispUseMR[MTMP_NUM];
#endif
  IntraTMPFusionInfo m_tmpFusionInfo[TMP_GROUP_IDX << 1];
#else
  int            m_tmpXdisp;
  int            m_tmpYdisp;
#endif
  int            m_tmpNumCand;
#if JVET_AG0136_INTRA_TMP_LIC
  int            m_tmpNumCandUseMR;
#endif
#if JVET_AG0136_INTRA_TMP_LIC
  Pel m_memOffsetsFusionUseMR[3][TMP_FUSION_NUM];
#endif
#endif
  // prediction
  void xPredIntraPlanar           ( const CPelBuf &pSrc, PelBuf &pDst 
#if JVET_AC0105_DIRECTIONAL_PLANAR
    , PlanarMode plidx = PlanarMode::PLANAR
#endif
  );
  void xPredIntraDc               ( const CPelBuf &pSrc, PelBuf &pDst, const ChannelType channelType, const bool enableBoundaryFilter = true );
#if TIMD
  void xPredIntraAng              ( const CPelBuf &pSrc, PelBuf &pDst, const ChannelType channelType, const ClpRng& clpRng,
#if JVET_AK0118_BF_FOR_INTRA_PRED
    bool applyBf, CodingStructure& cs, int blkQp, const PredictionUnit& pu,
#endif
#if JVET_AB0157_INTRA_FUSION
    const CPelBuf& pSrc2nd,
    int weightMode = 4,
#endif
#if JVET_AK0118_BF_FOR_INTRA_PRED
    const bool bExtIntraDir = false 
#endif

  );
#else
  void xPredIntraAng              ( const CPelBuf &pSrc, PelBuf &pDst, const ChannelType channelType, const ClpRng& clpRng );
#endif


public:
  void        (*m_predIntraAngLuma)(Pel *dst, ptrdiff_t dstStride,
                                    const Pel *ref,
                                    SizeType width, SizeType height,
                                    const bool useCubicFilter,
                                    const int intraPredAngle, const bool bExtIntraDir,
                                    const int multiRefIdx, const ClpRng& clpRng);
  static void xPredIntraAngLumaCore(Pel *dst, ptrdiff_t dstStride,
                                    const Pel *ref,
                                    SizeType width, SizeType height,
                                    const bool useCubicFilter,
                                    const int intraPredAngle, const bool bExtIntraDir,
                                    const int multiRefIdx, const ClpRng& clpRng);
#if INTRA_EXT_TAP
  void        (*m_predIntraAngLuma8Tap)(Pel *dst, ptrdiff_t dstStride,
                                        const Pel *ref,
                                        SizeType width, SizeType height,
                                        const int intraPredAngle, const bool bExtIntraDir,
                                        const int multiRefIdx, const ClpRng& clpRng);
  static void xPredIntraAngLuma8TapCore(Pel *dst, ptrdiff_t dstStride,
                                        const Pel *ref,
                                        SizeType width, SizeType height,
                                        const int intraPredAngle, const bool bExtIntraDir,
                                        const int multiRefIdx, const ClpRng& clpRng);
#endif
protected:

#if DIMD || TIMD || SGPM
  void xIntraPredPlanarDcPdpc     (const CPelBuf &pSrc, Pel *pDst, ptrdiff_t iDstStride, int width, int height
#if CIIP_EXTENSION
    , bool ciipPDPC
#endif
  );
#endif
#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_GPM
public:
#endif
#if SGPM
  void initPredIntraParams        (const PredictionUnit& pu, const CompArea compArea, const SPS& sps, const int partIdx = 0);
#else
  void initPredIntraParams        (const PredictionUnit& pu, const CompArea compArea, const SPS& sps);
#endif
#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_GPM
protected:
#endif
  static bool isIntegerSlope(const int absAng) { return (0 == (absAng & 0x1F)); }
#if TIMD || SGPM || JVET_AH0136_CHROMA_REORDERING
  static bool isIntegerSlopeExt   (const int absAng) { return (0 == (absAng & 0x3F)); }
#endif

  void xPredIntraBDPCM(const CPelBuf &pSrc, PelBuf &pDst, BdpcmMode dirMode, const ClpRng &clpRng);
  Pel  xGetPredValDc              ( const CPelBuf &pSrc, const Size &dstSize );
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  void xPredIntraPnn               (const CPelBuf& recoBuf, PelBuf& pDst, const CPelBuf& srcBuf, CodingUnit& cu, const ComponentID compID
#if JVET_AK0118_BF_FOR_INTRA_PRED
  , bool applyBf
#endif
  );
#endif
  void xFillReferenceSamples      ( const CPelBuf &recoBuf,      Pel* refBufUnfiltered, const CompArea &area, const CodingUnit &cu
#if JVET_AJ0249_NEURAL_NETWORK_BASED
    , const bool forceDeac0 = false, const bool forceDeac1 = false
#endif
  );
#if PDP
  void xFillReferenceSamples2      (const CPelBuf &recoBuf, const CompArea &area, const CodingUnit &cu);
#endif
  void xFilterReferenceSamples(const Pel *refBufUnfiltered, Pel *refBufFiltered, const CompArea &area, const SPS &sps,
                               int multiRefIdx
  );
#if INTRA_OBMC
  void xFillReferenceSamplesOBMC(const CPelBuf &recoBuf, Pel* refBufUnfiltered, const CompArea &area, const CodingUnit &cu);
#endif

  static int getModifiedWideAngle         ( int width, int height, int predMode );
#if TIMD || SGPM || JVET_AH0136_CHROMA_REORDERING
#if SGPM
  static int getWideAngleExt       (int width, int height, int predMode, bool bSgpm = false);
#else
  static int getWideAngleExt       (int width, int height, int predMode);
#endif
  static int getTimdWideAngleExt   ( int width, int height, int predMode );
  static int getTimdRegularAngleExt( int width, int height, int predMode );
  static int getTimdWideAngle      ( int width, int height, int predMode );
#endif
  void setReferenceArrayLengths   ( const CompArea &area );
#if (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
  public:
  std::vector<Mv> m_bvBasedMergeCandidates;
#if JVET_AH0200_INTRA_TMP_BV_REORDER
  std::vector<Mv> m_sgpmMvBasedMergeCandidates;
#endif
#endif
  void destroy                    ();
#if LMS_LINEAR_MODEL
  void xPadMdlmTemplateSample(Pel*pSrc, Pel*pCur, int cWidth, int cHeight, int existSampNum, int targetSampNum);
#if MMLM
#if JVET_Z0050_CCLM_SLOPE
  void xGetLMParameters_LMS(const PredictionUnit &pu, const ComponentID compID, const CompArea& chromaArea, int &midLuma, int &midLuma2, int& a, int& b, int& iShift, int &a2, int &b2, int &iShift2, int &yThres);
#else
  void xGetLMParameters_LMS(const PredictionUnit &pu, const ComponentID compID, const CompArea& chromaArea, int& a, int& b, int& iShift, int &a2, int &b2, int &iShift2, int &yThres);
#endif
#else
#if JVET_Z0050_CCLM_SLOPE
  void xGetLMParameters_LMS(const PredictionUnit &pu, const ComponentID compID, const CompArea& chromaArea, int &midLuma, int& a, int& b, int& iShift);
#else
  void xGetLMParameters_LMS(const PredictionUnit &pu, const ComponentID compID, const CompArea& chromaArea, int& a, int& b, int& iShift);
#endif
#endif
#else
#if MMLM
  void xGetLMParameters(const PredictionUnit &pu, const ComponentID compID, const CompArea& chromaArea, int& a, int& b, int& iShift, int &a2, int &b2, int &iShift2, int &yThres);
#else
  void xGetLMParameters(const PredictionUnit &pu, const ComponentID compID, const CompArea &chromaArea, int &a, int &b,
                        int &shift);
#endif
#endif
#if LMS_LINEAR_MODEL && MMLM
  struct MMLM_parameter
  {
    int a;
    int b;
    int shift;
  };
#if JVET_AJ0237_INTERNAL_12BIT
  int xCalcLMParametersGeneralized(int64_t x, int64_t y, int64_t xx, int64_t xy, int count, int bitDepth, int& a, int& b, int& iShift);
#else
  int xCalcLMParametersGeneralized(int x, int y, int xx, int xy, int count, int bitDepth, int &a, int &b, int &iShift);
#endif
  int xLMSampleClassifiedTraining(int count, int mean, int meanC, int LumaSamples[], int ChrmSamples[], int bitDepth, MMLM_parameter parameters[]);
#endif
#if JVET_AG0136_INTRA_TMP_LIC
  public:
  std::array<int, 7>& getMemLicParams(const int licIdc, const int idx) { return m_memLicParams[licIdc][idx]; }
  protected:
#endif
#if PDP
  bool (*m_xPredIntraOpt)  (PelBuf &pDst, const PredictionUnit &pu, const uint32_t modeIdx, const ClpRng& clpRng, Pel* refF, Pel* refS);
  static bool xPredIntraOpt(PelBuf &pDst, const PredictionUnit &pu, const uint32_t modeIdx, const ClpRng& clpRng, Pel* refF, Pel* refS);
#endif
#if JVET_Z0050_CCLM_SLOPE
  void xUpdateCclmModel(int &a, int &b, int &iShift, int midLuma, int delta);
#endif
public:
  IntraPrediction();
  virtual ~IntraPrediction();

  void init(ChromaFormat chromaFormatIdc, const unsigned bitDepthY
#if JVET_AJ0249_NEURAL_NETWORK_BASED
    , const int nnipMode
#endif
#if JVET_AK0118_BF_FOR_INTRA_PRED
  , Reshape* reshape, BilateralFilter* bilateralFilter
#endif
  );
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  void resetCuData                () { m_intraPredNN.resetCuData(); }
  bool getIsContextCollectionNeeded(const CompArea& area) { return m_intraPredNN.isContextCollectionNeeded(area); }
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  void setEvalIdx                    (const int8_t evalIdx) { m_evalIdx = evalIdx; }
#endif
#if INTRA_CHROMA_CCCM || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  void   predIntraCCCM            (const PredictionUnit& pu, PelBuf &predCb, PelBuf &predCr, int intraDir);
  void   xCccmCalcModels          (const PredictionUnit& pu, CccmModel& cccmModelCb, CccmModel& cccmModelCr, int modelId, int modelThr
#if JVET_AD0120_LBCCP
                                   , int trainingRange = -1
#endif
  );
  void   xCccmApplyModel          (const PredictionUnit& pu, const ComponentID compId, CccmModel& cccmModel, int modelId, int modelThr, PelBuf &piPred);
  void   xCccmCreateLumaRef       (const PredictionUnit& pu, CompArea chromaArea);
  void   xCccmCreateLumaNoSubRef  ( const PredictionUnit& pu, CompArea chromaArea );
  PelBuf xCccmGetLumaRefBuf       (const PredictionUnit& pu, int &areaWidth, int &areaHeight, int &refSizeX, int &refSizeY, int &refPosPicX, int &refPosPicY, int numBuffer = 0, PelBuf* refLuma1 = NULL, PelBuf* refLuma3 = NULL, PelBuf* refLuma2 = NULL) const;
  PelBuf xCccmGetLumaPuBuf        (const PredictionUnit& pu, CPelBuf* refLuma1 = NULL, CPelBuf* refLuma3 = NULL, CPelBuf* refLuma2 = NULL) const;
  Pel    xCccmGetLumaVal          (const PredictionUnit& pu, const CPelBuf pi, const int x, const int y, int downsFilterIdx = 0) const;
  int    xCccmCalcRefAver         (const PredictionUnit& pu
#if JVET_AD0120_LBCCP
                                   , int trainingRange = -1
#endif
  ) const;
  void   xCccmCalcRefArea         (const PredictionUnit& pu, CompArea chromaArea);
  void   xCccmSetLumaRefValue     (const PredictionUnit& pu);
#endif
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  void filterPredInsideProbeLine          (const ComponentID compID, const PredictionUnit &pu, bool above); // training stage
  void predDecoderDerivedIntraCCCMFusions (PredictionUnit& pu, PelBuf &predCb, PelBuf &predCr, std::vector<DecoderDerivedCcpCandidate> &decoderDerivedCcpList);
  int  ddccpFusionTemplateCost            (const PredictionUnit& pu, const ComponentID compID, const CompArea& chromaArea, int candIdx0, int candIdx1, int cost0, int cost1);
  int  decoderDerivedCccmCost             (const PredictionUnit &pu, int currIdx, const ComponentID compID, int intraDir, const CompArea &chromaArea, CccmModel cccmModel[2], int modelThr); // training stage
  int  decoderDerivedCclmCost             (const PredictionUnit &pu, int currIdx, const ComponentID compID, int intraDir, const CompArea  &chromaArea, const CclmModel &cclmModel);
  int  tmCostDecoderDerivedCcp            (PredictionUnit& pu, int currIdx, int intraDir, bool isCcpMerge = false); // training stage 
  int  decoderDerivedCcp                  (PredictionUnit& pu, std::vector<DecoderDerivedCcpCandidate> &decoderDerivedCcpList); // training stage
  void predDecoderDerivedCcpMergeFusion   (PredictionUnit& pu, PelBuf &predCb, PelBuf &predCr, CcpModelCandidate decoderDerivedCcp1, CcpModelCandidate decoderDerivedCcp2);
#endif
#if JVET_AA0126_GLM
  void xGetLumaRecPixelsGlmAll(const PredictionUnit &pu, CompArea chromaArea);
  Pel xGlmGetLumaVal(const int s[6], const int c[6], const int glmIdx, const Pel val) const;
  void   xGlmCalcModel(const PredictionUnit& pu, const ComponentID compId, const CompArea& chromaArea, CccmModel& glmModel);
  void   xGlmApplyModel(const PredictionUnit& pu, const ComponentID compId, const CompArea& chromaArea, CccmModel& glmModel, PelBuf &piPred);
  void   xGlmCreateGradRef(const PredictionUnit& pu, CompArea chromaArea);
  PelBuf xGlmGetGradRefBuf(const PredictionUnit& pu, CompArea chromaArea, int &areaWidth, int &areaHeight, int &refSizeX, int &refSizeY, int &refPosPicX, int &refPosPicY, int glmIdx) const;
  PelBuf xGlmGetGradPuBuf(const PredictionUnit& pu, CompArea chromaArea, int glmIdx) const;
  Pel    xGlmGetGradVal(const PredictionUnit& pu, const int glmIdx, const CPelBuf pi, const int x, const int y) const;
  void   xGlmCalcRefArea(const PredictionUnit& pu, CompArea chromaArea);
  void   xGlmSetLumaRefValue(const PredictionUnit& pu, CompArea chromaArea);
#endif
#if JVET_AD0188_CCP_MERGE || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  void reorderCcpCandidates       ( PredictionUnit &pu, CcpModelCandidate candList[], int reorderlistSize, int* fusionList );
  int  xGetOneCcpCandCost         ( PredictionUnit &pu, CcpModelCandidate &ccpCand, const int candIdx = 0 );
#else
  void reorderCcpCandidates       ( PredictionUnit &pu, CcpModelCandidate candList[], int reorderlistSize );
  int  xGetOneCcpCandCost         ( PredictionUnit &pu, CcpModelCandidate &ccpCand );
#endif
  void predCcpCandidate           ( const PredictionUnit &pu, PelBuf &predCb, PelBuf &predCr);

  void xCclmApplyModel            (const PredictionUnit &pu, const ComponentID compId, CccmModel& cccmModel, int modelId, int modelThr, PelBuf &piPred);
  void xCccmApplyModelOffset      (const PredictionUnit& pu, const ComponentID compId, CccmModel& cccmModel, int modelId, int modelThr, PelBuf& piPred, int lumaOffset, int chromaOffset[2], int type, int refSizeX = 0, int refSizeY = 0 );
  void xGlmApplyModelOffset       (const PredictionUnit& pu, const ComponentID compId, const CompArea& chromaArea, CccmModel& glmModel, int glmIdc, PelBuf& piPred, int lumaOffset, int chromaOffset);

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  int xGetCostCCPFusion           (const PredictionUnit& pu, const ComponentID compID, const CompArea& chromaArea, int candIdx0, int candIdx1);
  template <const bool updateOffsets>
  int xUpdateOffsetsAndGetCostCCLM(const PredictionUnit &pu, const ComponentID compID, const CompArea &chromaArea, CclmModel &cclmModel, int modelNum, int glmIdc, int candIdx = 0);

  template <const bool updateOffsets>
  int xUpdateOffsetsAndGetCostCCCM(const PredictionUnit &pu, const ComponentID compID, const CompArea &chromaArea, CccmModel cccmModel[2], int modelThr, int lumaOffset, int chromaOffset[2], int type, int candIdx = 0, int refSizeX = 0, int refSizeY = 0, const int cccmMultiFilterIdx = -1);

  template <const bool updateOffsets>
  int xUpdateOffsetsAndGetCostGLM (const PredictionUnit& pu, const ComponentID compID, const CompArea& chromaArea, CccmModel& glmModel, int glmIdc, int lumaOffset, int& chromaOffset, int candIdx = 0);
#else
  template <const bool updateOffsets>
  int xUpdateOffsetsAndGetCostCCLM(const PredictionUnit &pu, const ComponentID compID, const CompArea &chromaArea, CclmModel &cclmModel, int modelNum, int glmIdc);

  template <const bool updateOffsets>
  int xUpdateOffsetsAndGetCostCCCM(const PredictionUnit &pu, const ComponentID compID, const CompArea &chromaArea, CccmModel cccmModel[2], int modelThr, int lumaOffset, int chromaOffset[2], int type, int refSizeX = 0, int refSizeY = 0, const int cccmMultiFilterIdx = -1 );

  template <const bool updateOffsets>
  int xUpdateOffsetsAndGetCostGLM (const PredictionUnit& pu, const ComponentID compID, const CompArea& chromaArea, CccmModel& glmModel, int glmIdc, int lumaOffset, int& chromaOffset);
#endif
#endif
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  int  xGetCostCCCM               ( const PredictionUnit& pu, const ComponentID compID, const CompArea& chromaArea, CccmModel cccmModel[2], int modelThr, int lumaOffset, int chromaOffset[2], bool aboveAvailable, bool leftAvailable, PelBuf chromaReco, int type, int refSizeX = 0, int refSizeY = 0, const int cccmMultiFilterIdx = -1, int modelIdx = 0, int* cand0 = nullptr, int* cand1 = nullptr );
  int  xGetOneCcpCandCost         ( PredictionUnit& pu, CcpModelCandidate& ccpCand, CompArea chromaArea, CccmModel cccmModel[], bool aboveAvailable, bool leftAvailable, PelBuf chromaReco, const int candIdx = 0, int compMode = 0, int modelIdx = 0, int* cand0 = nullptr, int* cand1 = nullptr );
  bool deriveCcpMergeAdjustCands  ( PredictionUnit& pu, CompArea chromaArea, CcpModelCandidate candList[], int& modelNum );
  void adjustCcpCandidates        ( PredictionUnit& pu, CcpModelCandidate candList[], int maxCandNum, int candIdx = -1 );
#endif
#if JVET_AL0153_ALF_CCCM
  int64_t(*m_calcAeipGroupSum)     (const Pel* src1, const Pel* src2, const int numSamples);
  static int64_t calcAeipGroupSum(const Pel* src1, const Pel* src2, const int numSamples);
#endif
  // Angular Intra
  void predIntraAng               ( const ComponentID compId, PelBuf &piPred, const PredictionUnit &pu
#if JVET_AK0118_BF_FOR_INTRA_PRED
  , const bool forceBfOff = false
#endif
#if JVET_AB0157_INTRA_FUSION
  , const bool applyFusion = true
#endif
#if PDP
 , const bool applyPDPFilter = true
#endif
  );
  Pel *getPredictorPtr(const ComponentID compId)
  {
    return m_refBuffer[compId][m_ipaParam.refFilterFlag ? PRED_BUF_FILTERED : PRED_BUF_UNFILTERED];
  }

  // Cross-component Chroma
  void predIntraChromaLM(const ComponentID compID, PelBuf &piPred, const PredictionUnit &pu, const CompArea& chromaArea, int intraDir);
  void xGetLumaRecPixels(const PredictionUnit &pu, CompArea chromaArea);
  /// set parameters from CU data for accessing intra data
  void initIntraPatternChType(const CodingUnit& cu, const CompArea& area, const bool forceRefFilterFlag = false
#if SGPM
    , const int partIdx = 0
#endif
#if JVET_AB0157_INTRA_FUSION
    , bool applyFusion = true
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
    , const bool forceDeac0 = false, const bool forceDeac1 = false
#endif
  ); // use forceRefFilterFlag to get both filtered and unfiltered buffers
#if INTRA_OBMC
  void initIntraPatternChTypeOBMC(const CodingUnit &cu, const CompArea &area);
#endif
#if TIMD || SGPM || JVET_AH0136_CHROMA_REORDERING
  void xIntraPredTimdHorVerPdpc   (Pel* pDsty,const ptrdiff_t dstStride, Pel* refSide, const int width, const int height, int xOffset, int yOffset, int scale, const Pel* refMain, const ClpRng& clpRng);
  void xPredTimdIntraPlanar       (const CPelBuf &pSrc, Pel* pDst, ptrdiff_t iDstStride, int width, int height, TemplateType eTempType, int iTemplateWidth , int iTemplateHeight);
  void xPredTimdIntraDc           ( const PredictionUnit &pu, const CPelBuf &pSrc, Pel* pDst, ptrdiff_t iDstStride, int iWidth, int iHeight, TemplateType eTempType, int iTemplateWidth , int iTemplateHeight);
  void xPredTimdIntraAng          ( const CPelBuf &pSrc, const ClpRng& clpRng, Pel* pTrueDst, ptrdiff_t iDstStride, int iWidth, int iHeight, TemplateType eTempType, int iTemplateWidth , int iTemplateHeight, uint32_t dirMode
#if JVET_AH0136_CHROMA_REORDERING
    , const ChannelType channelType
#endif
  );
#if (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
  void predTimdIbcItmp(const ComponentID compId, const PredictionUnit& pu, Mv Bv, Pel* pPred, ptrdiff_t uiStride, uint32_t iWidth, uint32_t iHeight, TemplateType eTempType, int32_t iTemplateWidth, int32_t iTemplateHeight, Pel* piOrg, ptrdiff_t orgStride);
  void predUsingBv(Pel* piPred, ptrdiff_t uiStride, Mv Bv, CodingUnit cu
#if JVET_AH0200_INTRA_TMP_BV_REORDER
    , bool isIntBv = true
#endif  
  );
#endif
  void xIntraPredTimdAngLuma      (Pel* pDstBuf, const ptrdiff_t dstStride, Pel* refMain, int width, int height, int deltaPos, int intraPredAngle, const ClpRng& clpRng, int xOffset, int yOffset);
#if JVET_AH0136_CHROMA_REORDERING
  void xIntraPredTimdAngChroma(Pel* pDstBuf, const ptrdiff_t dstStride, Pel* refMain, int width, int height, int deltaPos, int intraPredAngle, const ClpRng& clpRng, int xOffset, int yOffset);
#endif
  void xIntraPredTimdPlanarDcPdpc (const CPelBuf &pSrc, Pel* pDst, ptrdiff_t iDstStride, int width, int height, TemplateType eTempType, int iTemplateWidth , int iTemplateHeight);
  void xIntraPredTimdAngPdpc      (Pel* pDsty,const ptrdiff_t dstStride,Pel* refSide,const int width,const int height, int xOffset, int yOffset, int scale, int invAngle);
  void xFillTimdReferenceSamples  ( const CPelBuf &recoBuf, Pel* refBufUnfiltered, const CompArea &area, const CodingUnit &cu, int iTemplateWidth, int iTemplateHeight );
  Pel  xGetPredTimdValDc          ( const CPelBuf &pSrc, const Size &dstSize, TemplateType eTempType, int iTempHeight, int iTempWidth );
#if SGPM
  void initPredTimdIntraParams    (const PredictionUnit& pu, const CompArea area, int dirMode, bool bSgpm = false, bool checkWideAngle = true);
#else
  void initPredTimdIntraParams    (const PredictionUnit& pu, const CompArea area, int dirMode, bool checkWideAngle = true);
#endif
  void predTimdIntraAng           ( const ComponentID compId, const PredictionUnit &pu, uint32_t uiDirMode, Pel* pPred, ptrdiff_t uiStride, uint32_t iWidth, uint32_t iHeight, TemplateType eTempType, int32_t iTemplateWidth, int32_t iTemplateHeight);
  void initTimdIntraPatternLuma(const CodingUnit &cu, const CompArea &area, int iTemplateWidth, int iTemplateHeight, uint32_t uiRefWidth, uint32_t uiRefHeight);
#if GRAD_PDPC
  void xIntraPredTimdAngGradPdpc(Pel* pDsty, const ptrdiff_t dstStride, Pel* refMain, Pel* refSide, const int width, const int height, int xOffset, int yOffset, int scale, int deltaPos, int intraPredAngle, const ClpRng& clpRng
#if JVET_AH0136_CHROMA_REORDERING
                               , const bool bExtIntraDir = true
#endif
  );
#endif
#endif
#if PDP
  bool determinePDPEnable(const ComponentID compId, const PredictionUnit& pu, const uint32_t uiDirMode);
  void xFillPDPTempReferenceSamples2(const CPelBuf& recoBuf, const CompArea& area, const CodingUnit& cu);
#endif
  #if JVET_AD0085_MPM_SORTING
  void deriveMPMSorted(
#if JVET_AL0125_IMPROVEMENT_ON_MPM
    bool planarDisable,
#endif
    const PredictionUnit& pu, uint8_t* mpm, int& sortedSize, int iStartIdx
#if PDP
                     , const bool& pdpRefAvailable = false, const bool& allPDPMode = false
#endif
  );
#endif

#if TIMD || SGPM
#if SGPM
  int  deriveTimdMode             (const CPelBuf& recoBuf, const CompArea& area, CodingUnit& cu, bool bFull = true, bool bHorVer = false);
#else
  int  deriveTimdMode             (const CPelBuf& recoBuf, const CompArea& area, CodingUnit& cu);
#endif
#endif
#if TIMD
  void deriveTimdMergeModes       ( const CPelBuf &recoBuf, const CompArea &area, CodingUnit &cu);
  void searchTimdMrgCus           ( const CodingUnit &cu, static_vector<const CodingUnit*, NUM_TIMD_MERGE_CUS> &cuNeighbours );
  void genTimdMrgList             ( const CodingUnit &cu, const static_vector<const CodingUnit*, NUM_TIMD_MERGE_CUS> &cuNeighbours, static_vector<TimdInfo, NUM_TIMD_MERGE_CUS> &timdMrgList );
  template<typename T, size_t N>
  void calcTimdMrgCandCosts       ( const CodingUnit &cu, static_vector<TimdInfo, NUM_TIMD_MERGE_CUS> &timdMrgList, static_vector<T, N>& uiModeList, static_vector<uint64_t, N>& candCostList );
#endif
#if SGPM
  void deriveSgpmModeOrdered      (const CPelBuf& recoBuf, const CompArea& area, CodingUnit& cu);
#if RSGPM
  int  deriveSgpmBlending         (PredictionUnit& pu, PelBuf& predBuf0, PelBuf& predBuf1, PelBuf& recBuf, PelBuf& adBuf, AffineBlendingModel& blendModel);
#endif
#endif
#if JVET_AG0136_INTRA_TMP_LIC
  void setBvMvFromMemory(const CodingUnit& cu, const int idx, const bool useMR);
#endif
#if JVET_AD0086_ENHANCED_INTRA_TMP
  int64_t           m_tmpFlmParams[TMP_FLM_PARAMS][MTMP_NUM];
#endif
#if JVET_AK0118_BF_FOR_INTRA_PRED
  Reshape*          m_pcReshape;
  BilateralFilter*  m_pcBilateralFilter;

  bool checkBfLmcsApplication ( CodingStructure &cs, Reshape* reshape, ChannelType channelType );
  bool checkBfApplication( int blkQp, int blkWidth, int blkHeight );
  bool checkBfModeApplication( int modeIdx );
  void bilateralFilterPredDiamond5x5Clip(CodingStructure& cs, ChannelType channelType, PelBuf& predBuf, int blkWidth, int blkHeight, int blkQp, const ClpRng& clpRng, bool isIntraMode, CodingUnit &currCu );
  int calcRefSampleTexture(const int16_t* block, ptrdiff_t stride, int width, int height, int whlog2);
  bool getApplyBfToPred( CodingStructure& cs, int blkWidth, int blkHeight, ChannelType channel, int blkQp, bool isIntra );
#endif

#if TMRL
  struct TmrlInfo
  {
    uint32_t uiTemplateAbove;
    uint32_t uiTemplateLeft;
    uint32_t uiWidth;
    uint32_t uiHeight;
    uint32_t uiRefWidth;
    uint32_t uiRefHeight;

  };
  struct TmrlMode
  {
    int8_t  multiRefIdx;
    uint8_t intraDir;
    TmrlMode() : multiRefIdx(0), intraDir(0) {}
    TmrlMode(int8_t _multiRefIdx, uint8_t _intraDir) :
      multiRefIdx(_multiRefIdx), intraDir(_intraDir) {}
  };

  TmrlInfo tmrlInfo;
  TmrlMode m_tmrlList[MRL_LIST_SIZE];
  void xPredTmrlIntraDc          (const CPelBuf& pSrc, Pel* pDst, ptrdiff_t iDstStride);
  void xPredTmrlIntraAng         (const CPelBuf& pSrc, const ClpRng& clpRng, Pel* pTrueDst, ptrdiff_t iDstStride);
  void predTmrlIntraAng          (const PredictionUnit& pu, Pel* pPred, ptrdiff_t uiStride);
  void initTmrlIntraParams       (const PredictionUnit& pu, const CompArea area, const SPS& sps);
  void getTmrlSearchRange        (const PredictionUnit& pu, int8_t* tmrlRefList, uint8_t* tmrlIntraList, uint8_t& sizeRef, uint8_t& sizeMode);
  void getTmrlList               (CodingUnit& cu);
#if TMRL_CHROMA
  TmrlMode m_chromaTmrlList[CHROMA_TMRL_LIST_SIZE];
  void getChromaTmrlSearchRange  (const PredictionUnit& pu, int8_t* tmrlRefList, uint8_t* tmrlIntraList, uint8_t& sizeRef, uint8_t& sizeMode);
  void predChromaTmrlIntraAng    (PredictionUnit& pu, const ComponentID compID, Pel* pPred, ptrdiff_t uiStride);
  void getChromaTmrlList         (const CPelBuf& recoBufY, const CPelBuf& recoBufCb, const CPelBuf& recoBufCr, const CompArea& areaY, const CompArea& areaCb, const CompArea& areaCr, CodingUnit& cu, PredictionUnit& pu, InterPrediction* pcInterPred);
#endif
#endif
#if EIP
  void initEipParams(const PredictionUnit& pu, const ComponentID compId);
  void eipPred(const PredictionUnit& pu, PelBuf& piPred, const ComponentID compId = COMPONENT_Y);
  void getCurEipCands(const PredictionUnit& pu, static_vector<EipModelCandidate, NUM_DERIVED_EIP>& candList, const ComponentID compId = COMPONENT_Y, const bool fastTest = true);

  void getNeiEipCands(const PredictionUnit &pu, static_vector<EipModelCandidate, MAX_MERGE_EIP> &candList, const ComponentID compId = COMPONENT_Y);
  void reorderEipCands(const PredictionUnit &pu, static_vector<EipModelCandidate, MAX_MERGE_EIP> &candList, const ComponentID compId = COMPONENT_Y);
  void setInputsVec(Pel *inputs, PelBuf &reco, int w, int h, int filterShape);
  inline Pel getEipInputsAvg(Pel *inputs, int filterShape)
  {
    if (filterShape == 0)
    {
      return (inputs[0] + inputs[3] + 1) >> 1;
    }
    else
    {
      return inputs[1];
    }
  }
#endif
#if JVET_AH0136_CHROMA_REORDERING || TMRL_CHROMA
  void xFillReferenceSamplesForCoLuma(const CPelBuf &recoBuf, Pel* refBufUnfiltered, const CompArea &area, const CodingUnit &cu);
  void predCoLuma(const CompArea &area, const CPelBuf &recoBuf, PredictionUnit &pu, uint8_t predMode, PelBuf predBuf, CodingUnit &chromaCu, InterPrediction *pcInterPred);
#endif
#if JVET_AH0136_CHROMA_REORDERING
  void deriveNonCcpChromaModes(const CPelBuf &recoBufY, const CPelBuf &recoBufCb, const CPelBuf &recoBufCr, const CompArea &areaY, const CompArea &areaCb, const CompArea &areaCr, CodingUnit &cu, PredictionUnit &pu, InterPrediction *pcInterPred);
  void buildChromaModeList(const CompArea &area, CodingUnit &cu, PredictionUnit &pu, uint8_t chromaList[NUM_CHROMA_LIST_MODE], int &existNum, bool &hasDBV);
  void predChromaTM(const CompArea &areaCb, const CompArea &areaCr, PredictionUnit &pu, uint8_t predMode, PelBuf predCb, PelBuf predCr, TemplateType eTplType, InterPrediction *pcInterPred);
#endif

  // Matrix-based intra prediction
  void initIntraMip               (const PredictionUnit &pu, const CompArea &area);
  void predIntraMip               (const ComponentID compId, PelBuf &piPred, const PredictionUnit &pu);

#if JVET_AD0120_LBCCP
  uint32_t xCalculateCCCMcost     (const PredictionUnit &pu, const ComponentID compID, int intraDir, const CompArea &chromaArea, CccmModel cccmModel[2], int modelThr);
  uint32_t xCalculateCCLMcost     (const PredictionUnit &pu, const ComponentID compID, int intraDir, const CompArea  &chromaArea, const CclmModel &cclmModel);
  void     applyChromaLM          (const ComponentID compID, PelBuf &piPred, const PredictionUnit &pu, const CompArea &chromaArea, int intraDir, const CclmModel &cclmModel);
#endif
#if JVET_AD0120_LBCCP
  void     lbccpFilterPred       (const ComponentID compID, PelBuf &piPred, const PredictionUnit &pu);
#endif
  void geneWeightedPred(PelBuf &pred, const PredictionUnit &pu, const Pel *srcBuf
#if CIIP_EXTENSION
                      , ChannelType chType
#endif
  );
#if CIIP_EXTENSION
  Pel* getPredictorPtr2           (const ComponentID compID, uint32_t idx, bool ciipPDPC) { return ciipPDPC ? m_yuvExt2PDPC[compID][idx] : m_yuvExt2[compID][idx]; }
#else
  Pel* getPredictorPtr2           (const ComponentID compID, uint32_t idx) { return m_yuvExt2[compID][idx]; }
#endif
  void switchBuffer               (const PredictionUnit &pu, ComponentID compID, PelBuf srcBuff, Pel *dst);
#if JVET_AG0146_DIMD_ITMP_IBC
  int getBestNonAnglularMode(const CPelBuf& recoBuf, const CompArea& area, CodingUnit& cu, std::vector<Mv> BVs);
#endif
  void geneIntrainterPred         (const CodingUnit &cu);
#if JVET_AC0112_IBC_CIIP
  void geneWeightedPred           ( const ComponentID compId, PelBuf& pred, const PredictionUnit &pu, const PelBuf& ibcPred, const Pel *srcBuf, ptrdiff_t srcStride);
  void(*m_ibcCiipBlending)        ( Pel *pDst, ptrdiff_t strideDst, const Pel *pSrc0, ptrdiff_t strideSrc0, const Pel *pSrc1, ptrdiff_t strideSrc1, int w0, int w1, int shift, int width, int height );
  static void ibcCiipBlending     ( Pel *pDst, ptrdiff_t strideDst, const Pel *pSrc0, ptrdiff_t strideSrc0, const Pel *pSrc1, ptrdiff_t strideSrc1, int w0, int w1, int shift, int width, int height );
#endif
  void reorderPLT                 (CodingStructure& cs, Partitioner& partitioner, ComponentID compBegin, uint32_t numComp);

#if JVET_AK0059_MDIP
  void deriveMdipMode             (const CPelBuf &recoBuf, const CompArea &area, CodingUnit &cu, bool useExcludingMode = true);
  void deriveMdipSorted           (const PredictionUnit& pu, int* list, int& sortedSize, int iStartIdx);
#endif

#if DIMD
#if JVET_AK0059_MDIP
  static void deriveDimdMode      (const CPelBuf &recoBuf, const CompArea &area, CodingUnit &cu, bool useExcludingMode = false);
#else
  static void deriveDimdMode      (const CPelBuf &recoBuf, const CompArea &area, CodingUnit &cu);
#endif
  static void deriveDimdModeAdaptive      (const CPelBuf &recoBuf, const CompArea &area, CodingUnit &cu
#if JVET_AK0059_MDIP
    , bool useExcludingMode = false
#endif
  );
  static void deriveDimdChromaMode(const CPelBuf &recoBufY, const CPelBuf &recoBufCb, const CPelBuf &recoBufCr, const CompArea &areaY, const CompArea &areaCb, const CompArea &areaCr, CodingUnit &cu);
  void geneChromaFusionPred       (const ComponentID compId, PelBuf &piPred, const PredictionUnit &pu);
  static void deriveObicMode      (CodingUnit &cu);
#endif

#if INTRA_OBMC
  const IntraPredParam* getIpaParam() { return &m_ipaParam; };
  bool getGradForOBMC(const PredictionUnit pu, const CPelBuf &recoBuf, const CompArea &area, CodingUnit &cu, const bool isAbove, const int blkSize, uint32_t* modeBuf);
  void calcGradForOBMC(const PredictionUnit pu, const Pel* pReco, const ptrdiff_t iStride, const int totalUnits, const int templateSize, const int blkSize, uint32_t* modeBuf, const int isAbove, const bool isExistFirst, const bool isExistLast);
#endif

#if DERIVE_VIPM
  static int deriveIpmForTransform (const CodingUnit& cu, const CPelBuf& piPred, const bool enableAlignedDesign = false);
#if DERIVE_2ND_VIPM
  static int deriveIpmForTransform (const CodingUnit& cu, const CPelBuf& piPred, int& secondMode, const bool enableAlignedDesign = false);
#endif
#if JVET_AK0064_CCP_LFNST_NSPT
  static int deriveChromaIpmForTransform(CPelBuf predBufCb, CPelBuf predBufCr, CodingUnit& cu);
#endif
#if JVET_AK0217_INTRA_MTSS
  static void deriveDimdModeList (const CPelBuf& recoBuf, const CompArea& area, CodingUnit& cu, static_vector<int, MTSS_LIST_SIZE>& candModeList, static_vector<int, MTSS_LIST_SIZE>& candCostList);
#endif
#endif
#if INTRA_TMP
#if JVET_AD0086_ENHANCED_INTRA_TMP
#if JVET_AG0136_INTRA_TMP_LIC
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  void(*m_calcTemplateDiffJointSadMrsad) (const Pel* const ref, ptrdiff_t uiStride, Pel* tarPatch, ptrdiff_t tarStride, const unsigned int uiPatchWidth, const unsigned int uiPatchHeight, int* diffSad, int* diffMrsad, int* iMaxSad, int* iMaxMrsad, const RefTemplateType tempType, const int log2SizeTop, const int log2SizeLeft, const int sizeTopLeft, const int topTargetMean, const int leftTargetMean, const int licShift);
  void(*m_calcTargetMean)           (Pel* tarPatch, ptrdiff_t tarStride, const unsigned int uiPatchWidth, const unsigned int uiPatchHeight, const RefTemplateType tempType, const int requiredTemplate, const int log2SizeTop, const int log2SizeLeft, const int sizeTopLeft, int& topTargetMean, int& leftTargetMean);
  static void calcTemplateDiffJointSadMrsad(const Pel* const ref, ptrdiff_t uiStride, Pel* tarPatch, ptrdiff_t tarStride, const unsigned int uiPatchWidth, const unsigned int uiPatchHeight, int* diffSad, int* diffMrsad, int* iMaxSad, int* iMaxMrsad, const RefTemplateType tempType, const int log2SizeTop, const int log2SizeLeft, const int sizeTopLeft, const int topTargetMean, const int leftTargetMean, const int licShift);
  static void calcTargetMean(Pel* tarPatch, ptrdiff_t tarStride, const unsigned int uiPatchWidth, const unsigned int uiPatchHeight, const RefTemplateType tempType, const int requiredTemplate, const int log2SizeTop, const int log2SizeLeft, const int sizeTopLeft, int& topTargetMean, int& leftTargetMean);
#else
  void (*m_calcTemplateDiffJointSadMrsad) (const Pel* const ref, ptrdiff_t uiStride, Pel** tarPatch, const unsigned int uiPatchWidth, const unsigned int uiPatchHeight, int* diffSad, int* diffMrsad, int* iMaxSad, int* iMaxMrsad, const RefTemplateType tempType, const int log2SizeTop, const int log2SizeLeft, const int sizeTopLeft, const int topTargetMean, const int leftTargetMean);
  void(*m_calcTargetMean)           (Pel** tarPatch, const unsigned int uiPatchWidth, const unsigned int uiPatchHeight, const RefTemplateType tempType, const int requiredTemplate, const int log2SizeTop, const int log2SizeLeft, const int sizeTopLeft, int& topTargetMean, int& leftTargetMean);
  static void calcTemplateDiffJointSadMrsad(const Pel* const ref, ptrdiff_t uiStride, Pel** tarPatch, const unsigned int uiPatchWidth, const unsigned int uiPatchHeight, int* diffSad, int* diffMrsad, int* iMaxSad, int* iMaxMrsad, const RefTemplateType tempType, const int log2SizeTop, const int log2SizeLeft, const int sizeTopLeft, const int topTargetMean, const int leftTargetMean);
  static void calcTargetMean(Pel** tarPatch, const unsigned int uiPatchWidth, const unsigned int uiPatchHeight, const RefTemplateType tempType, const int requiredTemplate, const int log2SizeTop, const int log2SizeLeft, const int sizeTopLeft, int& topTargetMean, int& leftTargetMean);
#endif
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  void(*m_calcTemplateDiff)      (Pel* ref, ptrdiff_t uiStride, Pel* tarPatch, ptrdiff_t tarStride, unsigned int uiPatchWidth, unsigned int uiPatchHeight, int* diff, int* iMax, RefTemplateType TempType, int requiredTemplate
#else
  void(*m_calcTemplateDiff)      (Pel* ref, ptrdiff_t uiStride, Pel** tarPatch, unsigned int uiPatchWidth, unsigned int uiPatchHeight, int *diff, int *iMax, RefTemplateType TempType, int requiredTemplate
#endif
#if JVET_AG0136_INTRA_TMP_LIC
                                  , const bool isMrSad, const int log2SizeTop, const int log2SizeLeft, const int sizeTopLeft, const int topTargetMean, const int leftTargetMean
#endif
    );
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  static void calcTemplateDiff(Pel* ref, ptrdiff_t uiStride, Pel* tarPatch, ptrdiff_t tarStride, unsigned int uiPatchWidth, unsigned int uiPatchHeight, int* diff, int* iMax, RefTemplateType TempType, int requiredTemplate
#if JVET_AG0136_INTRA_TMP_LIC
    , const bool isMrSad, const int log2SizeTop, const int log2SizeLeft, const int sizeTopLeft, const int topTargetMean, const int leftTargetMean
#endif
  );
#else
  static void calcTemplateDiff(Pel *ref, ptrdiff_t uiStride, Pel **tarPatch, unsigned int uiPatchWidth,
                               unsigned int uiPatchHeight, int *diff, int *iMax, RefTemplateType TempType,
                               int requiredTemplate
#if JVET_AG0136_INTRA_TMP_LIC
                               , const bool isMrSad, const int log2SizeTop, const int log2SizeLeft, const int sizeTopLeft, const int topTargetMean, const int leftTargetMean
#endif
  );
#endif
#else
  int( *m_calcTemplateDiff )      ( Pel* ref, ptrdiff_t uiStride, Pel** tarPatch, unsigned int uiPatchWidth, unsigned int uiPatchHeight, int iMax, RefTemplateType TempType );
  static int calcTemplateDiff     ( Pel* ref, ptrdiff_t uiStride, Pel** tarPatch, unsigned int uiPatchWidth, unsigned int uiPatchHeight, int iMax, RefTemplateType TempType );
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  Pel* getTargetPatch() { return m_pppTarPatch; }
#else
  Pel** getTargetPatch            ( unsigned int uiDepth )      { return m_pppTarPatch[uiDepth]; }
#endif
  Pel* getRefPicUsed              ()                            { return m_refPicUsed;           }
  void setRefPicUsed              ( Pel* ref )                  { m_refPicUsed = ref;            }
  ptrdiff_t getStride          ()                            { return m_uiPicStride;          }
  void         setStride          ( ptrdiff_t uiPicStride )  { m_uiPicStride = uiPicStride;   }

  InterPrediction *m_pcInterPred;
  void setInterPrediction(InterPrediction *inter);

  RefTemplateType getRefTemplateType ( CodingUnit& cu, CompArea& area );
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  void searchCandidateFromOnePicIntra(CodingUnit* pcCU, Pel* tarPatch, unsigned int uiPatchWidth, unsigned int uiPatchHeight, RefTemplateType tempType
#else
  void searchCandidateFromOnePicIntra( CodingUnit* pcCU, Pel** tarPatch, unsigned int uiPatchWidth, unsigned int uiPatchHeight, RefTemplateType tempType 
#endif
#if JVET_AG0136_INTRA_TMP_LIC
                                      , const bool useMR
#endif
  #if JVET_AG0136_INTRA_TMP_LIC || (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
                                      , const bool bJointCalc
#endif
  );
  void candidateSearchIntra          ( CodingUnit* pcCU, unsigned int uiBlkWidth, unsigned int uiBlkHeight, RefTemplateType tempType 
#if JVET_AG0136_INTRA_TMP_LIC || (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
                                      , const bool bJointCalc
#endif
  );
#if JVET_AH0200_INTRA_TMP_BV_REORDER
  void xPadForFracSearchInterpolation(CodingUnit* pcCU, RefTemplateType tempType);
  void xTmpFracSearchIF(PredictionUnit& pu, Pel* padbf0, ptrdiff_t padStride, Pel* preTmpbf0, ptrdiff_t predTempStride, Pel* tmp0, ptrdiff_t tmpStride, int extUiWidth, int extUiHeight, int fracPrec, int fracDir);
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  void searchFracCandidate(CodingUnit* pcCU, Pel* tarPatch, RefTemplateType tempType);
#else
  void searchFracCandidate(CodingUnit* pcCU, Pel** tarPatch, RefTemplateType tempType);
#endif
#endif
#if JVET_AD0086_ENHANCED_INTRA_TMP
  void convertDiff2Weight            (int *pDiff, int *weights, const int start, const int foundCandiNum);
  int  xCalTMPFusionNumber           (const int maxNum, const int numIdx
#if JVET_AG0136_INTRA_TMP_LIC
                                      , const bool useMR
#endif
  );
  void xTMPBuildFusionCandidate      (CodingUnit &cu, RefTemplateType tempType
#if JVET_AG0136_INTRA_TMP_LIC
                                      , const bool useMR
#endif
  );

  void xCalcTmpFlmRefArea            (CodingUnit* pcCU, unsigned int uiBlkWidth, unsigned int uiBlkHeight, RefTemplateType tempType, bool& leftPadding, bool& rightPadding, bool& abovePadding, bool& belowPadding);
  void xGetTmpFlmRefBuf              (CodingUnit* pcCU, unsigned int uiBlkWidth, unsigned int uiBlkHeight, RefTemplateType tempType);
  void xCalTmpFlmParam               (CodingUnit* pcCU, unsigned int uiBlkWidth, unsigned int uiBlkHeight, RefTemplateType tempType);
  void xGenerateTmpFlmPred           (PelBuf& piPred, unsigned int uiBlkWidth, unsigned int uiBlkHeight, RefTemplateType tempType, CodingUnit* pcCU, bool bDeriveDimdMode = true);

  void xTMPFusionCalcParams          (CodingUnit* cu, CompArea area, CccmModel& tmpFusionModel, int foundCandiNum, RefTemplateType tempType, Pel* curPointTemplate, Pel* refPointTemplate[]
#if JVET_AG0136_INTRA_TMP_LIC
                                      , const bool useMR, const int* const ptrLicParamsFusion[TMP_BEST_CANDIDATES]
#endif
  );
  void xTMPFusionCalcModels          (CodingUnit* cu, unsigned int uiBlkWidth, unsigned int uiBlkHeight, RefTemplateType tempType
#if JVET_AG0136_INTRA_TMP_LIC
                                      , const bool useMR
#endif
  );
  void xTMPFusionApplyModel          (PelBuf& piPred, unsigned int uiBlkWidth, unsigned int uiBlkHeight, RefTemplateType tempType, CodingUnit* pcCU
#if JVET_AG0136_INTRA_TMP_LIC
                                      , const bool useMR
#endif
    , bool bDeriveDimdMode = true);

  void xPadForInterpolation          (CodingUnit* pcCU);
#endif

#if JVET_AD0086_ENHANCED_INTRA_TMP
  bool generateTMPrediction          (Pel* piPred, ptrdiff_t uiStride, int& foundCandiNum, PredictionUnit& pu
#if JVET_AG0136_INTRA_TMP_LIC
                                      , const bool useMR
#endif
    , bool bDeriveDimdMode = true);
#else
  bool generateTMPrediction          (Pel* piPred, ptrdiff_t uiStride, CompArea area, int& foundCandiNum, CodingUnit* cu);
  bool generateTMPrediction          (Pel* piPred, ptrdiff_t uiStride, int& foundCandiNum, PredictionUnit& pu);
#endif
#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST 
  bool generateTmDcPrediction        (Pel* piPred, ptrdiff_t uiStride, unsigned int uiBlkWidth, unsigned int uiBlkHeight, int DC_Val, CodingUnit* cu);
#else
  bool generateTmDcPrediction        ( Pel* piPred, ptrdiff_t uiStride, unsigned int uiBlkWidth, unsigned int uiBlkHeight, int DC_Val );
#endif
  void getTargetTemplate             ( CodingUnit* pcCU, unsigned int uiBlkWidth, unsigned int uiBlkHeight, RefTemplateType tempType );
#if JVET_AD0086_ENHANCED_INTRA_TMP
  void initTmpDisp()
  {
    for (int i = 0; i < MTMP_NUM; i++)
    {
      m_tmpXdisp[i] = 0;
      m_tmpYdisp[i] = 0;
#if JVET_AG0136_INTRA_TMP_LIC
      m_tmpXdispUseMR[i] = 0;
      m_tmpYdispUseMR[i] = 0;
#endif
    }
#if (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
    m_bvBasedMergeCandidates.clear();
#endif
#if JVET_AH0200_INTRA_TMP_BV_REORDER
    m_sgpmMvBasedMergeCandidates.clear();
#endif
  }
  void initTmpFlmParams()
  {
    for (int j = 0; j < MTMP_NUM; j++)
    {
      for (int i = 0; i < TMP_FLM_PARAMS; i++)
      {
        m_tmpFlmParams[i][j] = -1;
      }
    }
  }
  void initTmpFusionInfo()
  {
    for (int i = 0; i < TMP_GROUP_IDX << 1; i++)
    {
      m_tmpFusionInfo[i] = IntraTMPFusionInfo{ false, false, 0, 1 };
#if JVET_AG0136_INTRA_TMP_LIC
      m_tmpFusionInfoUseMR[i] = IntraTMPFusionInfo{ false, false, 0, 1 };
#endif
    }
  }
#else
    m_tmpXdisp = 0;
    m_tmpYdisp = 0;
#endif
#if JVET_AG0136_INTRA_TMP_LIC
    int getTmpNumCand() const { return m_tmpNumCand; }
    int getTmpNumCandUseMR() const { return m_tmpNumCandUseMR; }
#else
    int getTmpNumCand() { return m_tmpNumCand; }
#endif
#if INTRA_OBMC
    void setIntraTmpBvInfo(PredictionUnit& pu);
#endif
#endif
#ifdef TARGET_SIMD_X86
  void    initIntraX86();
  template <X86_VEXT vext>
  void    _initIntraX86();
#endif
};

//! \}

#endif // __INTRAPREDICTION__
