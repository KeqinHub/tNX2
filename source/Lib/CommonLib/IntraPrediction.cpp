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

/** \file     Prediction.cpp
    \brief    prediction class
*/

#include "IntraPrediction.h"

#include "Unit.h"
#include "UnitTools.h"
#include "Buffer.h"

#include "dtrace_next.h"
#include "Rom.h"

#include <memory.h>

#include "CommonLib/InterpolationFilter.h"

//! \ingroup CommonLib
//! \{

// ====================================================================================================================
// Tables
// ====================================================================================================================

const uint8_t IntraPrediction::m_aucIntraFilter[MAX_INTRA_FILTER_DEPTHS] =
{
  24, //   1xn
  24, //   2xn
  24, //   4xn
  14, //   8xn
  2,  //  16xn
  0,  //  32xn
  0,  //  64xn
  0   // 128xn
};

#if TIMD
const uint8_t IntraPrediction::m_aucIntraFilterExt[MAX_INTRA_FILTER_DEPTHS] =
{
  48, //   1xn
  48, //   2xn
  48, //   4xn
  28, //   8xn
  4,  //  16xn
  0,  //  32xn
  0,  //  64xn
  0   // 128xn
};
#endif

// ====================================================================================================================
// Constructor / destructor / initialize
// ====================================================================================================================

IntraPrediction::IntraPrediction() : m_currChromaFormat(ChromaFormat::UNDEFINED)
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  , m_evalIdx(-1)
#endif

{
  for (uint32_t ch = 0; ch < MAX_NUM_COMPONENT; ch++)
  {
    for (uint32_t buf = 0; buf < 4; buf++)
    {
      m_yuvExt2[ch][buf] = nullptr;
    }
  }
#if CIIP_EXTENSION
  for (uint32_t ch = 0; ch < MAX_NUM_COMPONENT; ch++)
  {
    for (uint32_t buf = 0; buf < 4; buf++)
    {
      m_yuvExt2PDPC[ch][buf] = nullptr;
    }
  }
#endif
  m_piTemp = nullptr;
  m_pMdlmTemp = nullptr;
#if MMLM
  m_encPreRDRun = false;
#endif
#if INTRA_TMP
  m_pppTarPatch = NULL;
#if JVET_AD0086_ENHANCED_INTRA_TMP
  for (int j = 0; j < MTMP_NUM; j++)
  {
    m_tmpRefBuf[j] = nullptr;
  }
#endif
#endif
#if PDP
  std::memset( m_ref, 0, sizeof( m_ref ) );
  std::memset( m_refShort, 0, sizeof( m_refShort ) );
  m_refAvailable = false;
#endif
#if INTRA_OBMC
  m_intraOBMCNeighState = INTRA_OBMC_BOTH_NEIGH_AVAIL;
  m_refSampleForOBMC = false;
  std::memset(m_refSampleForOBMCBuf, -1, sizeof(Pel) * (MAX_INTRA_SIZE + 3));
  std::memset(m_refSampleForOBMCBufFiltered, -1, sizeof(Pel) * (MAX_INTRA_SIZE + 3));
#endif
#if TIMD
  m_timdSatdCost = nullptr;
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  m_itmpSatdCost = nullptr;
#endif
#if JVET_AK0118_BF_FOR_INTRA_PRED
  m_pcReshape = nullptr;
  m_pcBilateralFilter = nullptr;
#endif
#if JVET_AD0120_LBCCP
  m_pLbccpTemp = nullptr;
#endif
#if CONVO_CROSS_COMP_MODEL
  for (int i = 0; i < CCCM_NUM_PRED_FILTER; i++)
  {
    m_cccmLumaBuf[i] = nullptr;
  }
#endif
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  for (int i = 0; i < 2; i++)
  {
    m_decoderDerivedCcpProbeTemplateT[i] = nullptr;
    m_decoderDerivedCcpProbeTemplateL[i] = nullptr;
  }
  for (int i = 0; i < MAX_DDCCP_CAND_LIST_SIZE; i++)
  {
    m_ddCCPFusionTempCb[i] = nullptr;
    m_ddCCPFusionTempCr[i] = nullptr;
  }

#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  for( int i = 0; i < MAX_CCP_CAND_LIST_INIT_SIZE; i++ )
#else
  for (int i = 0; i < MAX_CCP_CAND_LIST_SIZE; i++)
#endif
  {
    m_ccpFusionTempCb[i] = nullptr;
    m_ccpFusionTempCr[i] = nullptr;
  }
#endif
#if JVET_AA0126_GLM
  for (int i = 0; i < NUM_GLM_IDC; i++)
  {
    m_glmTemp[i] = nullptr;
    m_glmGradBuf[i] = nullptr;
  }
#endif
#if EIP
  m_eipSadCost = nullptr;
#endif
#if PDP_STORAGE
  for( int i = 0; i < NUM_LUMA_MODE; i++ )
  {
    m_pdpIntraPredBufIP[ i ] = nullptr;
  }
  std::memset( m_pdpIntraPredReady, 0, sizeof( m_pdpIntraPredReady ) );
#endif
}

IntraPrediction::~IntraPrediction()
{
  destroy();
}

void IntraPrediction::destroy()
{
  for (uint32_t ch = 0; ch < MAX_NUM_COMPONENT; ch++)
  {
    for (uint32_t buf = 0; buf < 4; buf++)
    {
      delete[] m_yuvExt2[ch][buf];
      m_yuvExt2[ch][buf] = nullptr;
    }
  }
#if CIIP_EXTENSION
  for (uint32_t ch = 0; ch < MAX_NUM_COMPONENT; ch++)
  {
    for (uint32_t buf = 0; buf < 4; buf++)
    {
      delete[] m_yuvExt2PDPC[ch][buf];
      m_yuvExt2PDPC[ch][buf] = nullptr;
    }
  }
#endif
#if JVET_AD0120_LBCCP
  delete[] m_pLbccpTemp;
  m_pLbccpTemp = nullptr;
#endif
  delete[] m_piTemp;
  m_piTemp = nullptr;
  delete[] m_pMdlmTemp;
  m_pMdlmTemp = nullptr;
#if TIMD
  delete m_timdSatdCost;
  m_timdSatdCost = nullptr;
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  delete m_itmpSatdCost;
  m_itmpSatdCost = nullptr;
#endif
#if JVET_AK0118_BF_FOR_INTRA_PRED
  m_pcReshape = nullptr;
  m_pcBilateralFilter = nullptr;
#endif

#if DIMD || TIMD || SGPM || INTRA_TMP || JVET_AH0136_CHROMA_REORDERING || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  for( auto &buffer : m_tempBuffer )
  {
    buffer.destroy();
  }
  m_tempBuffer.clear();
#endif

#if INTRA_TMP
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  if( m_pppTarPatch != NULL )
  {
    for( unsigned int uiDepth = 0; uiDepth < USE_MORE_BLOCKSIZE_DEPTH_MAX; uiDepth++ )
    {
      unsigned int blkSize = g_uiDepth2Width[uiDepth];

      unsigned int patchSize = blkSize + TMP_TEMPLATE_SIZE;
      for( unsigned int uiRow = 0; uiRow < patchSize; uiRow++ )
      {
        if( m_pppTarPatch[uiDepth][uiRow] != NULL )
        {
          delete[]m_pppTarPatch[uiDepth][uiRow]; m_pppTarPatch[uiDepth][uiRow] = NULL;
        }
      }
      if( m_pppTarPatch[uiDepth] != NULL )
      {
        delete[]m_pppTarPatch[uiDepth]; m_pppTarPatch[uiDepth] = NULL;
      }
    }
    delete[] m_pppTarPatch;
    m_pppTarPatch = NULL;
  }
#endif
#if JVET_AD0086_ENHANCED_INTRA_TMP
  for (int j = 0; j < MTMP_NUM; j++)
  {
    delete[] m_tmpRefBuf[j];
    m_tmpRefBuf[j] = nullptr;
  }
#endif
#endif

#if CONVO_CROSS_COMP_MODEL
  for (int i = 0; i < CCCM_NUM_PRED_FILTER; i++)
  {
    delete[] m_cccmLumaBuf[i];
    m_cccmLumaBuf[i] = nullptr;
  }
#endif
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  for (int i = 0; i < 2; i++)
  {
    delete[] m_decoderDerivedCcpProbeTemplateT[i];
    m_decoderDerivedCcpProbeTemplateT[i] = nullptr;
    delete[] m_decoderDerivedCcpProbeTemplateL[i];
    m_decoderDerivedCcpProbeTemplateL[i] = nullptr;
  }
  for (int i = 0; i < MAX_DDCCP_CAND_LIST_SIZE; i++)
  {
    delete[] m_ddCCPFusionTempCb[i];
    m_ddCCPFusionTempCb[i] = nullptr;
    delete[] m_ddCCPFusionTempCr[i];
    m_ddCCPFusionTempCr[i] = nullptr;
  }

#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  for( int i = 0; i < MAX_CCP_CAND_LIST_INIT_SIZE; i++ )
#else
  for (int i = 0; i < MAX_CCP_CAND_LIST_SIZE; i++)
#endif
  {
    delete[] m_ccpFusionTempCb[i];
    m_ccpFusionTempCb[i] = nullptr;
    delete[] m_ccpFusionTempCr[i];
    m_ccpFusionTempCr[i] = nullptr;
  }
#endif
#if JVET_AA0126_GLM
  for (int i = 0; i < NUM_GLM_IDC; i++)
  {
    delete[] m_glmTemp[i]; m_glmTemp[i] = nullptr;
    delete[] m_glmGradBuf[i]; m_glmGradBuf[i] = nullptr;
  }
#endif
#if EIP
  delete m_eipSadCost;
#endif
}

void IntraPrediction::init(ChromaFormat chromaFormatIdc, const unsigned bitDepthY
#if JVET_AJ0249_NEURAL_NETWORK_BASED
, const int nnipMode
#endif
#if JVET_AK0118_BF_FOR_INTRA_PRED
 , Reshape* reshape, BilateralFilter* bilateralFilter
#endif
)
{
  if (m_yuvExt2[COMPONENT_Y][0] != nullptr && m_currChromaFormat != chromaFormatIdc)
  {
    destroy();
  }

  m_currChromaFormat = chromaFormatIdc;
#if SGPM
  m_if.initInterpolationFilter(true);
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  if (nnipMode > 0)
  {
    m_intraPredNN.init(bitDepthY);
  }
  else
  {
    m_intraPredNN.setEnable(false);
  }
#endif
#if LMS_LINEAR_MODEL
  int shift = bitDepthY + 4;
  for (int i = 32; i < 64; i++)
  {
    m_auShiftLM[i - 32] = ((1 << shift) + i / 2) / i;
  }
#endif

  if (m_yuvExt2[COMPONENT_Y][0] == nullptr) // check if first is null (in which case, nothing initialised yet)
  {
    m_yuvExtSize2 = (MAX_CU_SIZE) * (MAX_CU_SIZE);

    for (uint32_t ch = 0; ch < MAX_NUM_COMPONENT; ch++)
    {
      for (uint32_t buf = 0; buf < 4; buf++)
      {
        m_yuvExt2[ch][buf] = new Pel[m_yuvExtSize2];
      }
    }
  }
#if CIIP_EXTENSION
  if (m_yuvExt2PDPC[COMPONENT_Y][0] == nullptr) // check if first is null (in which case, nothing initialised yet)
  {
    m_yuvExtSize2 = (MAX_CU_SIZE) * (MAX_CU_SIZE);

    for (uint32_t ch = 0; ch < MAX_NUM_COMPONENT; ch++)
    {
      for (uint32_t buf = 0; buf < 4; buf++)
      {
        m_yuvExt2PDPC[ch][buf] = new Pel[m_yuvExtSize2];
      }
    }
  }
#endif
#if JVET_AD0120_LBCCP
  if (m_pLbccpTemp == nullptr)
  {
    m_pLbccpTemp = new Pel[(MAX_CU_SIZE + 2) * (MAX_CU_SIZE + 2)];
  }
#endif
  if (m_piTemp == nullptr)
  {
    m_piTemp = new Pel[(MAX_CU_SIZE + 1) * (MAX_CU_SIZE + 1)];
  }
  if (m_pMdlmTemp == nullptr)
  {
    m_pMdlmTemp = new Pel[(2 * MAX_CU_SIZE + 1)*(2 * MAX_CU_SIZE + 1)];//MDLM will use top-above and left-below samples.
  }

  m_predIntraAngLuma = xPredIntraAngLumaCore;
#if INTRA_EXT_TAP
  m_predIntraAngLuma8Tap = xPredIntraAngLuma8TapCore;
#endif

#if PDP
  m_xPredIntraOpt = xPredIntraOpt;
#endif
#if JVET_AL0153_ALF_CCCM || EIP
  m_calcAeipGroupSum = calcAeipGroupSum;
#endif
#ifdef TARGET_SIMD_X86
  initIntraX86();
#endif
#if TIMD
  if (m_timdSatdCost == nullptr)
  {
    m_timdSatdCost = new RdCost;
  }
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  if (m_itmpSatdCost == nullptr)
  {
    m_itmpSatdCost = new RdCost;
  }
#endif

#if DIMD || TIMD || SGPM || INTRA_TMP || JVET_AH0136_CHROMA_REORDERING || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  for( auto &buffer : m_tempBuffer )
  {
    buffer.destroy();
  }

  // the number of total temporal buffers can be adjusted by chaning the number here
  const SizeType size = MAX_CU_SIZE 
 #if TIMD  
   + DIMD_MAX_TEMP_SIZE
#endif
    ;
  int tempBufferSize = 0;
#if JVET_AH0136_CHROMA_REORDERING
  tempBufferSize = 1;
#endif
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  tempBufferSize = 2;
#endif
#if DIMD
  tempBufferSize = std::max(tempBufferSize, DIMD_FUSION_NUM - 1);
#endif
#if TIMD || INTRA_TMP || SGPM
  tempBufferSize = std::max(tempBufferSize, 2);
#endif
#if SGPM && RSGPM
  tempBufferSize = std::max(tempBufferSize, NUM_PRIMARY_MOST_PROBABLE_MODES
#if JVET_AG0152_SGPM_ITMP_IBC
    + SGPM_NUM_BVS 
#endif
    + 1);
#endif
  m_tempBuffer.resize(tempBufferSize);
  for( auto &buffer : m_tempBuffer )
  {
    buffer.create( chromaFormatIdc, Area( 0, 0, size, size ) );
  }
#endif
#if PDP_STORAGE
  for (int i = 0; i < NUM_LUMA_MODE; i++)
  {
    if( i>2 && i%2 )
    {
      continue;
    }
    m_pdpIntraPredBufIP[i] = new Pel[ MAX_PDP_SIZE * MAX_PDP_SIZE ]; //MAX_PDP_SIZE where pdp is applied.
  }
#endif
#if DIMD || TIMD
  m_twoPredBlending = twoPredBlending;
  m_threePredBlending = threePredBlending;
  m_multPredBlending = multPredBlending;
#endif
#if JVET_AK0118_BF_FOR_INTRA_PRED
  m_pcReshape = reshape;
  m_pcBilateralFilter = bilateralFilter;
#endif
#if JVET_AC0112_IBC_CIIP
  m_ibcCiipBlending = ibcCiipBlending;
#endif

#if INTRA_TMP
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  unsigned int blkSize;
  if( m_pppTarPatch == NULL )
  {
    m_pppTarPatch = new Pel * *[USE_MORE_BLOCKSIZE_DEPTH_MAX];
    for( unsigned int uiDepth = 0; uiDepth < USE_MORE_BLOCKSIZE_DEPTH_MAX; uiDepth++ )
    {
      blkSize = g_uiDepth2Width[uiDepth];

      unsigned int patchSize = blkSize + TMP_TEMPLATE_SIZE;
      m_pppTarPatch[uiDepth] = new Pel *[patchSize];
      for( unsigned int uiRow = 0; uiRow < patchSize; uiRow++ )
      {
        m_pppTarPatch[uiDepth][uiRow] = new Pel[patchSize];
      }
    }
  }
#endif

  m_calcTemplateDiff = calcTemplateDiff;
#if JVET_AG0136_INTRA_TMP_LIC
  m_calcTemplateDiffJointSadMrsad = calcTemplateDiffJointSadMrsad;
  m_calcTargetMean = calcTargetMean;
#endif
#if JVET_AD0086_ENHANCED_INTRA_TMP
  for (int j = 0; j < MTMP_NUM; j++)
  {
    if (m_tmpRefBuf[j] == nullptr)
    {
      m_tmpRefBuf[j] = new Pel[(2 * MAX_CU_SIZE + TMP_TEMPLATE_SIZE + 2 * TMP_FILTER_PADDING)
                               * (2 * MAX_CU_SIZE + TMP_TEMPLATE_SIZE + 2 * TMP_FILTER_PADDING)];
    }
  }
#endif
#endif

#if CONVO_CROSS_COMP_MODEL
  if (m_cccmLumaBuf[0] == nullptr)
  {
    const int chromaScaleX = getChannelTypeScaleX(ChannelType::CHROMA, chromaFormatIdc);
    const int chromaScaleY = getChannelTypeScaleY(ChannelType::CHROMA, chromaFormatIdc);

    m_cccmLumaBuf[0] = new Pel[(2 * MAX_CU_SIZE + CCCM_WINDOW_SIZE + (CCCM_FILTER_PADDING << chromaScaleX) + (CCCM_FILTER_PADDING << chromaScaleY)) * (2 * MAX_CU_SIZE + CCCM_WINDOW_SIZE + (CCCM_FILTER_PADDING << chromaScaleX) + (CCCM_FILTER_PADDING << chromaScaleY))];
  }

  for (int i = 1; i < CCCM_NUM_PRED_FILTER; i++)
  {
    if (m_cccmLumaBuf[i] == nullptr)
    {
      m_cccmLumaBuf[i] = new Pel[(2 * MAX_CU_SIZE + CCCM_WINDOW_SIZE + 2 * CCCM_FILTER_PADDING) * (2 * MAX_CU_SIZE + CCCM_WINDOW_SIZE + 2 * CCCM_FILTER_PADDING)];
    }
  }
#endif
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  for (int i = 0; i < 2; i++)
  {
    if (m_decoderDerivedCcpProbeTemplateT[i] == nullptr)
    {
      m_decoderDerivedCcpProbeTemplateT[i] = new Pel[(MAX_CU_SIZE + 2) * 3];
    }
    if (m_decoderDerivedCcpProbeTemplateL[i] == nullptr)
    {
      m_decoderDerivedCcpProbeTemplateL[i] = new Pel[3 * (MAX_CU_SIZE + 2)];
    }
  }
  for (int i = 0; i < MAX_DDCCP_CAND_LIST_SIZE; i++)
  {
    if (m_ddCCPFusionTempCb[i] == nullptr)
    {
      m_ddCCPFusionTempCb[i] = new Pel[2 * MAX_CU_SIZE];
    }
    if (m_ddCCPFusionTempCr[i] == nullptr)
    {
      m_ddCCPFusionTempCr[i] = new Pel[2 * MAX_CU_SIZE];
    }
  }

#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  for( int i = 0; i < MAX_CCP_CAND_LIST_INIT_SIZE; i++ )
#else
  for (int i = 0; i < MAX_CCP_CAND_LIST_SIZE; i++)
#endif
  {
    if (m_ccpFusionTempCb[i] == nullptr)
    {
      m_ccpFusionTempCb[i] = new Pel[2 * MAX_CU_SIZE];
    }
    if (m_ccpFusionTempCr[i] == nullptr)
    {
      m_ccpFusionTempCr[i] = new Pel[2 * MAX_CU_SIZE];
    }
  }
#endif
#if JVET_AA0126_GLM
  for (int i = 0; i < NUM_GLM_IDC; i++)
  {
    if (m_glmTemp[i] == nullptr)
    {
      m_glmTemp[i] = new Pel[(2 * MAX_CU_SIZE + 1)*(2 * MAX_CU_SIZE + 1)];
    }
    if (m_glmGradBuf[i] == nullptr)
    {
      m_glmGradBuf[i] = new Pel[(2 * MAX_CU_SIZE + CCCM_WINDOW_SIZE) * (2 * MAX_CU_SIZE + CCCM_WINDOW_SIZE)];
    }
  }
#endif

#if EIP
  if (m_eipSadCost == nullptr)
  {
    m_eipSadCost = new RdCost;
  }
#endif

#ifdef TARGET_SIMD_X86
  initIntraX86();
#endif
}

// ====================================================================================================================
// Public member functions
// ====================================================================================================================

#if TIMD || SGPM || JVET_AH0136_CHROMA_REORDERING
void IntraPrediction::xIntraPredTimdAngPdpc(Pel* pDsty,const ptrdiff_t dstStride,Pel* refSide,const int width,const int height, int xOffset, int yOffset, int scale,int invAngle)
{
  int xlim = std::min(3 << scale, width);
  for (int y = yOffset; y<height; y++)
  {
    int invAngleSum = 256;
    if (width < 4)
    {
      for (int x = xOffset; x < 2; x++)
      {
        invAngleSum += invAngle;
        int wL   = 32 >> (2 * x >> scale);
        Pel left = refSide[y + (invAngleSum >> 9) + 1];
        pDsty[x] = pDsty[x] + ((wL * (left - pDsty[x]) + 32) >> 6);
      }
    }
    else
    {
      for (int x = xOffset; x < xlim; x++)
      {
        invAngleSum += invAngle;
        int wL   = 32 >> (2 * x >> scale);
        Pel left = refSide[y + (invAngleSum >> 9) + 1];
        pDsty[x] = pDsty[x] + ((wL * (left - pDsty[x]) + 32) >> 6);
      }
    }
    pDsty += dstStride;
  }
}

#if GRAD_PDPC
void IntraPrediction::xIntraPredTimdAngGradPdpc(Pel* pDsty, const ptrdiff_t dstStride, Pel* refMain, Pel* refSide, const int width, const int height, int xOffset, int yOffset, int scale, int deltaPos, int intraPredAngle, const ClpRng& clpRng
#if JVET_AH0136_CHROMA_REORDERING
  , const bool bExtIntraDir
#endif
)
{
#if JVET_AH0136_CHROMA_REORDERING
  if (!bExtIntraDir)
  {
    for (int y = yOffset; y < height; y++)
    {
      const int deltaInt = deltaPos >> 5;
      const int deltaFract = deltaPos & 31;
      const Pel left = refSide[1 + y];
      const Pel topLeft = refMain[deltaInt] + ((deltaFract * (refMain[deltaInt + 1] - refMain[deltaInt]) + 16) >> 5);
      for (int x = xOffset; x < std::min(3 << scale, width); x++)
      {
        int wL = 32 >> (2 * (x - xOffset) >> scale);
        pDsty[x] = ClipPel(pDsty[x] + ((wL * (left - topLeft) + 32) >> 6), clpRng);
      }
      pDsty += dstStride;
      deltaPos += intraPredAngle;
    }
  }
  else
  {
#endif
    for (int y = yOffset; y < height; y++)
    {
      const int deltaInt = deltaPos >> 6;
      const int deltaFract = deltaPos & 63;
      const Pel left = refSide[1 + y];
      const Pel topLeft = refMain[deltaInt] + ((deltaFract * (refMain[deltaInt + 1] - refMain[deltaInt]) + 32) >> 6);
      for (int x = xOffset; x < std::min(3 << scale, width); x++)
      {
        int wL = 32 >> (2 * (x - xOffset) >> scale);
        pDsty[x] = ClipPel(pDsty[x] + ((wL * (left - topLeft) + 32) >> 6), clpRng);
      }
      pDsty += dstStride;
      deltaPos += intraPredAngle;
    }
#if JVET_AH0136_CHROMA_REORDERING
  }
#endif
}
#endif

void IntraPrediction::xIntraPredTimdHorVerPdpc(Pel* pDsty,const ptrdiff_t dstStride,Pel* refSide,const int width,const int height, int xOffset, int yOffset, int scale,const Pel* refMain, const ClpRng& clpRng)
{
  const Pel topLeft = refMain[0];

  for( int y = yOffset; y < height; y++ )
  {
    memcpy(pDsty,&refMain[1],width*sizeof(Pel));
    const Pel left    = refSide[1 + y];
    for (int x = xOffset; x < std::min(3 << scale, width); x++)
    {
      const int wL  = 32 >> (2 * x >> scale);
      const Pel val = pDsty[x];
      pDsty[x]      = ClipPel(val + ((wL * (left - topLeft) + 32) >> 6), clpRng);
    }
    pDsty += dstStride;
  }
}

void IntraPrediction::xIntraPredTimdPlanarDcPdpc(const CPelBuf &pSrc, Pel* pDst, ptrdiff_t iDstStride, int width, int height, TemplateType eTempType, int iTemplateWidth, int iTemplateHeight)
{
  if (eTempType == TemplateType::LEFT_ABOVE_NEIGHBOR)
  {
    int xOffset = 0;
    int yOffset = 0;
    // PDPC for above template
    {
      const int iWidth  = width;
      const int iHeight = iTemplateHeight;
      xOffset = iTemplateWidth;
      const int scale = ((floorLog2(width) - 2 + floorLog2(height) - 2 + 2) >> 2);
      for (int y = 0; y < iHeight; y++)
      {
        const int wT   = 32 >> std::min(31, ((y << 1) >> scale));
        const Pel left = pSrc.at(y + 1, 1);
        for (int x = xOffset; x < iWidth; x++)
        {
          const int wL    = 32 >> std::min(31, ((x << 1) >> scale));
          const Pel top   = pSrc.at(x + 1, 0);
          const Pel val   = pDst[y * iDstStride + x];
          pDst[y * iDstStride + x] = val + ((wL * (left - val) + wT * (top - val) + 32) >> 6);
        }
      }
    }

    // PDPC for left template
    {
      const int iWidth  = iTemplateWidth;
      const int iHeight = height;
      yOffset = iTemplateHeight;
      const int scale = ((floorLog2(width) - 2 + floorLog2(height) - 2 + 2) >> 2);
      for (int y = yOffset; y < iHeight; y++)
      {
        const int wT   = 32 >> std::min(31, ((y << 1) >> scale));
        const Pel left = pSrc.at(y + 1, 1);
        for (int x = 0; x < iWidth; x++)
        {
          const int wL    = 32 >> std::min(31, ((x << 1) >> scale));
          const Pel top   = pSrc.at(x + 1, 0);
          const Pel val   = pDst[y * iDstStride + x];
          pDst[y * iDstStride + x] = val + ((wL * (left - val) + wT * (top - val) + 32) >> 6);
        }
      }
    }
  }
  else if (eTempType == TemplateType::LEFT_NEIGHBOR)
  {
    const int iHeight = height;
    const int scale = ((floorLog2(width) - 2 + floorLog2(height) - 2 + 2) >> 2);
    for (int y = 0; y < iHeight; y++)
    {
      const int wT   = 32 >> std::min(31, ((y << 1) >> scale));
      const Pel left = pSrc.at(y + 1, 1);
      for (int x = 0; x < iTemplateWidth; x++)
      {
        const int wL    = 32 >> std::min(31, ((x << 1) >> scale));
        const Pel top   = pSrc.at(x + 1, 0);
        const Pel val   = pDst[y * iDstStride + x];
        pDst[y * iDstStride + x] = val + ((wL * (left - val) + wT * (top - val) + 32) >> 6);
      }
    }
  }
  else // eTempType == ABOVE_NEIGHBOR
  {
    const int iWidth  = width;
    const int scale = ((floorLog2(width) - 2 + floorLog2(height) - 2 + 2) >> 2);
    for (int y = 0; y < iTemplateHeight; y++)
    {
      const int wT   = 32 >> std::min(31, ((y << 1) >> scale));
      const Pel left = pSrc.at(y + 1, 1);
      for (int x = 0; x < iWidth; x++)
      {
        const int wL    = 32 >> std::min(31, ((x << 1) >> scale));
        const Pel top   = pSrc.at(x + 1, 0);
        const Pel val   = pDst[y * iDstStride + x];
        pDst[y * iDstStride + x] = val + ((wL * (left - val) + wT * (top - val) + 32) >> 6);
      }
    }
  }
}

void IntraPrediction::xIntraPredTimdAngLuma(Pel* pDstBuf, const ptrdiff_t dstStride, Pel* refMain, int width, int height, int deltaPos, int intraPredAngle, const ClpRng& clpRng, int xOffset, int yOffset)
{
  for (int y = yOffset; y<height; y++ )
  {
    const int deltaInt   = deltaPos >> 6;
    const int deltaFract = deltaPos & 63;
    const TFilterCoeff* const f = InterpolationFilter::getExtIntraCubicFilter(deltaFract);
    int refMainIndex = deltaInt + 1 + xOffset;
    for( int x = xOffset; x < width; x++, refMainIndex++ )
    {
      pDstBuf[y*dstStride + x] = (f[0] * refMain[refMainIndex - 1] + f[1] * refMain[refMainIndex] + f[2] * refMain[refMainIndex + 1] + f[3] * refMain[refMainIndex + 2] + 128) >> 8;
      pDstBuf[y*dstStride + x] = ClipPel( pDstBuf[y*dstStride + x], clpRng ); // always clip even though not always needed
    }
    deltaPos += intraPredAngle;
  }
}

#if JVET_AH0136_CHROMA_REORDERING
void IntraPrediction::xIntraPredTimdAngChroma(Pel* pDstBuf, const ptrdiff_t dstStride, Pel* refMain, int width, int height, int deltaPos, int intraPredAngle, const ClpRng& clpRng, int xOffset, int yOffset)
{
  for (int y = yOffset; y < height; y++)
  {
    const int deltaInt = deltaPos >> 5;
    const int deltaFract = deltaPos & 31;
    int refMainIndex = deltaInt + 1 + xOffset;
    for (int x = xOffset; x < width; x++, refMainIndex++)
    {
      pDstBuf[y * dstStride + x] = refMain[refMainIndex] + ((deltaFract * (refMain[refMainIndex + 1] - refMain[refMainIndex]) + 16) >> 5);
    }
    deltaPos += intraPredAngle;
  }
}
#endif
#endif

// Function for calculating DC value of the reference samples used in Intra prediction
//NOTE: Bit-Limit - 25-bit source
Pel IntraPrediction::xGetPredValDc( const CPelBuf &pSrc, const Size &dstSize )
{
  CHECK( dstSize.width == 0 || dstSize.height == 0, "Empty area provided" );

  int idx, sum = 0;
  Pel dcVal;
  const int width  = dstSize.width;
  const int height = dstSize.height;
  const auto denom     = (width == height) ? (width << 1) : std::max(width,height);
  const auto divShift  = floorLog2(denom);
  const auto divOffset = (denom >> 1);

  if ( width >= height )
  {
    for( idx = 0; idx < width; idx++ )
    {
      sum += pSrc.at(m_ipaParam.multiRefIndex + 1 + idx, 0);
    }
  }
  if ( width <= height )
  {
    for( idx = 0; idx < height; idx++ )
    {
      sum += pSrc.at(m_ipaParam.multiRefIndex + 1 + idx, 1);
    }
  }

  dcVal = (sum + divOffset) >> divShift;
  return dcVal;
}

int IntraPrediction::getModifiedWideAngle( int width, int height, int predMode )
{
  //The function returns a 'modified' wide angle index, given that it is not necessary
  //in this software implementation to reserve the values 0 and 1 for Planar and DC to generate the prediction signal.
  //It should only be used to obtain the intraPredAngle parameter.
  //To simply obtain the wide angle index, the function PU::getWideAngle should be used instead.
  if ( predMode > DC_IDX && predMode <= VDIA_IDX )
  {
    int modeShift[] = { 0, 6, 10, 12, 14, 15 };
    int deltaSize = abs(floorLog2(width) - floorLog2(height));
    if (width > height && predMode < 2 + modeShift[deltaSize])
    {
      predMode += (VDIA_IDX - 1);
    }
    else if (height > width && predMode > VDIA_IDX - modeShift[deltaSize])
    {
      predMode -= (VDIA_IDX - 1);
    }
  }
  return predMode;
}

#if TIMD || SGPM || JVET_AH0136_CHROMA_REORDERING
int IntraPrediction::getTimdWideAngle(int width, int height, int predMode)
{
  int modeShift[] = { 0, 6, 10, 12, 14, 15 };
  int deltaSize   = abs(floorLog2(width) - floorLog2(height));
  int maxIndex    = modeShift[std::min(deltaSize + 2, 5)];
  // Case 1: using a regular mode removed due to WAIP
  if (width > height && predMode < DC_IDX + 1 + maxIndex)
  {
    predMode = (predMode == VDIA_IDX ? DC_IDX + 1 : predMode + 1);
  }
  else if (height > width && predMode > VDIA_IDX - maxIndex)
  {
    predMode = (predMode == DC_IDX + 1 ? VDIA_IDX : predMode - 1);
  }
  // Case 2: using a mode not usually allowed on this block size
  else if (predMode > VDIA_IDX)
  {
    predMode -= (VDIA_IDX - 2);
  }
  else if (predMode < VDIA_IDX)
  {
    predMode += (VDIA_IDX - 2);
  }
  return predMode;
}

#if SGPM
int IntraPrediction::getWideAngleExt(int width, int height, int predMode, bool bSgpm)
#else
int IntraPrediction::getWideAngleExt(int width, int height, int predMode)
#endif
{
  if ( predMode > DC_IDX && predMode <= EXT_VDIA_IDX )
  {
    int modeShift[] = { 0, 11, 19, 23, 27, 29 };
    int deltaSize = abs(floorLog2(width) - floorLog2(height));
    if (width > height && predMode < 2 + modeShift[deltaSize])
    {
#if SGPM
      if (bSgpm)
      {
        predMode += EXT_VDIA_IDX;
      }
      else
      {
        predMode += (EXT_VDIA_IDX - 1);
      }
#else
      predMode += (EXT_VDIA_IDX - 1);
#endif
    }
    else if (height > width && predMode > EXT_VDIA_IDX - modeShift[deltaSize])
    {
#if SGPM
      if (bSgpm)
      {
        predMode -= EXT_VDIA_IDX;
      }
      else
      {
        predMode -= (EXT_VDIA_IDX - 1);
      }
#else
      predMode -= (EXT_VDIA_IDX - 1);
#endif
    }
  }
  return predMode;
}

int IntraPrediction::getTimdWideAngleExt(int width, int height, int predMode)
{
  int modeShift[] = { 0, 11, 19, 23, 27, 29 };
  int deltaSize   = abs(floorLog2(width) - floorLog2(height));
  int maxIndex    = modeShift[std::min(deltaSize, 5)];
  // Case 1: using a regular mode removed due to WAIP
  if (width > height && predMode < DC_IDX + 1 + maxIndex)
  {
    predMode = (predMode == EXT_VDIA_IDX ? DC_IDX + 1 : predMode + 1);
  }
  else if (height > width && predMode > EXT_VDIA_IDX - maxIndex)
  {
    predMode = (predMode == DC_IDX + 1 ? EXT_VDIA_IDX : predMode - 1);
  }
  // Case 2: using a mode not usually allowed on this block size
  else if (predMode > EXT_DIA_IDX)
  {
    predMode -= (EXT_VDIA_IDX - 2);
  }
  else if (predMode < EXT_DIA_IDX)
  {
    predMode += (EXT_VDIA_IDX - 2);
  }
  return predMode;
}

int IntraPrediction::getTimdRegularAngleExt(int width, int height, int predMode)
{
  int modeShift[] = { 0, 11, 19, 23, 27, 29 };
  int deltaSize   = abs(floorLog2(width) - floorLog2(height));
  int maxIndex    = modeShift[std::min(deltaSize + 2, 5)];
  // Treat edge cases for first and last angular IPMs, 2 and EXT_VDIA_IDX
  if (predMode == EXT_VDIA_IDX)
  {
    return DC_IDX + 1;
  }
  if (predMode == DC_IDX + 1)
  {
    return EXT_VDIA_IDX;
  }
  // Case 1: using a regular mode removed due to WAIP
  if (width > height && predMode <= DC_IDX + 1 + maxIndex && predMode > DC_IDX)
  {
    predMode = predMode - 1;
  }
  else if (height > width && predMode >= EXT_VDIA_IDX - maxIndex && predMode <= EXT_VDIA_IDX)
  {
    predMode = predMode + 1;
  }
  // Case 2: using a mode not usually allowed on this block size
  else if (predMode > EXT_VER_IDX)
  {
    predMode -= (EXT_VDIA_IDX - 2);
  }
  else if (predMode < EXT_HOR_IDX)
  {
    predMode += (EXT_VDIA_IDX - 2);
  }
  CHECK(predMode < DC_IDX + 1 || predMode > EXT_VDIA_IDX, "luma mode out of range");
  return predMode;
}
#endif

void IntraPrediction::setReferenceArrayLengths( const CompArea &area )
{
  // set Top and Left reference samples length
  const int  width    = area.width;
  const int  height   = area.height;

#if TIMD
  m_leftRefLength = height << 3;
  m_topRefLength  = width << 3;
#else
  m_leftRefLength     = (height << 1);
  m_topRefLength      = (width << 1);
#endif
}

void IntraPrediction::predIntraAng( const ComponentID compId, PelBuf &piPred, const PredictionUnit &pu
#if JVET_AK0118_BF_FOR_INTRA_PRED
, const bool forceBfOff
#endif
#if JVET_AB0157_INTRA_FUSION
 , const bool applyFusion
#endif
#if PDP
, const bool applyPDPFilter
#endif

)
{
#if CIIP_EXTENSION
  CHECK((pu.ciipFlag == false && pu.ciipPDPC == true),"ciip_PDPC can not be true for an non CIIP PU");
#endif
  const ComponentID    compID       = MAP_CHROMA( compId );
  const ChannelType    channelType  = toChannelType( compID );
  const int            width        = piPred.width;
  const int            height       = piPred.height;
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  CHECK(width == 2, "Width of 2 is not supported");
#endif
  CHECK(PU::isMIP(pu, toChannelType(compId)), "We should not get here for MIP.");
  const uint32_t dirMode =
    pu.cu->getBdpcmMode(compID) != BdpcmMode::NONE ? BDPCM_IDX : PU::getFinalIntraMode(pu, channelType);
#if TIMD || TMRL
  bool bExtIntraDir = false;
#endif
#if TIMD
  bExtIntraDir |= pu.cu->timdFlag && isLuma(compId);
#endif
#if TMRL
  bExtIntraDir |= pu.cu->tmrlFlag && isLuma(compId);
#endif
#if JVET_AK0118_BF_FOR_INTRA_PRED
  const int blkQp = pu.cu->qp;
  bool applyBf = false;
  CodingStructure& cs = *pu.cu->cs;
  const bool intraPredBfEnabled = cs.sps->getUseIntraPredBf();
  const bool isIntraSlice = cs.slice->isIntra() ? true : false;
#endif

#if JVET_AG0152_SGPM_ITMP_IBC
  bool isBvPredicted = 0;
  if (pu.cu->sgpmFlag && pu.cu->sgpmList[pu.cu->sgpmIdx].mode0 >= SGPM_BV_START_IDX && isLuma(compId))
  {
    isBvPredicted = 1;
    Mv bv = pu.cu->sgpmList[pu.cu->sgpmIdx].sgpmBv0;
#if JVET_AH0200_INTRA_TMP_BV_REORDER
    predUsingBv(piPred.buf, piPred.stride, bv, *pu.cu, false);
#else
    predUsingBv(piPred.buf, piPred.stride, bv, *pu.cu);
#endif
  }
#endif
  CHECK(floorLog2(width) < 2 && pu.cs->pcv->noChroma2x2, "Size not allowed");
  CHECK(floorLog2(width) > MAX_CU_DEPTH, "Size not allowed");

  const int srcStride  = m_refBufferStride[compID];
  const int srcHStride = 2;

  const CPelBuf & srcBuf = CPelBuf(getPredictorPtr(compID), srcStride, srcHStride);
  const ClpRng& clpRng(pu.cu->cs->slice->clpRng(compID));
#if JVET_AB0157_INTRA_FUSION
  const CPelBuf& srcBuf2nd = CPelBuf(m_refBuffer2nd[compID], srcStride + 1, srcHStride);
#endif
#if JVET_AG0152_SGPM_ITMP_IBC
  if (!isBvPredicted)
  {
#endif
#if PDP
  bool pdpWasApplied = false;
#if CIIP_EXTENSION
  if (!pu.ciipPDPC)
  {
#endif

  const int sizeIdx = getPdpSizeIdx( pu.lumaSize() );

  if (isLuma(compId) && sizeIdx >= 0 && applyPDPFilter && m_refAvailable && dirMode != BDPCM_IDX
    && pu.cu->cs->sps->getUsePDP() && !pu.multiRefIdx
#if JVET_AC0105_DIRECTIONAL_PLANAR
    && pu.cu->plIdx == PlanarMode::PLANAR
#endif
#if TIMD
    && !pu.cu->timdFlag
#endif
#if SGPM
    && !pu.cu->sgpmFlag
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
    && !(dirMode == PNN_IDX)
#endif
    )
  {
#if PDP
      if ((pu.cu->mipFlag ? ( pu.mipTransposedFlag ? g_pdpFiltersMip[dirMode+16][sizeIdx] : g_pdpFiltersMip[dirMode][sizeIdx]) : g_pdpFilters[dirMode][sizeIdx]) && ( pu.cu->mipFlag || !(dirMode > 1 && (dirMode % 2))) )
#else
      if (g_pdpFilters[dirMode][sizeIdx] && !(dirMode > 1 && (dirMode % 2)))
#endif
      {
#if PDP_STORAGE      
        if (pu.cu->cs->pcv->isEncoder && m_pdpIntraPredReady[dirMode]){
          CHECK(m_pdpIntraPredBufIP[dirMode] == nullptr, "PDP predictor unavailable");
          PelBuf predBuf(m_pdpIntraPredBufIP[dirMode], pu.Y());
          piPred.copyFrom(predBuf);
          pdpWasApplied = true;
        }
        else {
#endif
        pdpWasApplied = m_xPredIntraOpt(piPred, pu, dirMode, clpRng, m_ref, m_refShort);
#if PDP_STORAGE
        }
#endif
      }
  }
#if CIIP_EXTENSION
  }
#endif
  if( !pdpWasApplied )
  {
#endif
  switch (dirMode)
  {
#if JVET_AC0105_DIRECTIONAL_PLANAR
    case(PLANAR_IDX): xPredIntraPlanar(srcBuf, piPred, isLuma(compID) ? pu.cu->plIdx : PlanarMode::PLANAR); break;
#else
    case(PLANAR_IDX): xPredIntraPlanar(srcBuf, piPred); break;
#endif
    case(DC_IDX):     xPredIntraDc(srcBuf, piPred, channelType, false); break;
    case BDPCM_IDX:
      xPredIntraBDPCM(srcBuf, piPred, pu.cu->getBdpcmMode(compID), clpRng);
      break;
#if JVET_AJ0249_NEURAL_NETWORK_BASED
    case(PNN_IDX):
#if JVET_AK0118_BF_FOR_INTRA_PRED
      applyBf = !(!isIntraSlice || !intraPredBfEnabled);
      if( applyBf )
      {
        applyBf = checkBfApplication(blkQp, piPred.width, piPred.height);
      }
#endif
      xPredIntraPnn(pu.cs->picture->getRecoBuf(pu.cu->block(compID)), piPred, srcBuf, *pu.cu, compID
#if JVET_AK0118_BF_FOR_INTRA_PRED
      , applyBf
#endif
      );
      break;
#endif
    default:
#if JVET_AB0157_INTRA_FUSION
#if !SGPM
      int weightMode = ((pu.cu->timd && pu.cu->timdIsBlended) || !applyFusion) ? 4 : 3;
#else
#if TIMD
      int weightMode =
        ((pu.cu->timdFlag && pu.cu->timdInfo.isBlended) || !applyFusion || (PU::isSgpm(pu, ChannelType::LUMA))) ? 4 : 3;
      if (pu.cu->timdFlag && pu.cu->timdMrg && isLuma(compID))
      {
        weightMode = ((pu.cu->timdFlag && pu.cu->timdMrgList[pu.cu->timdMrg - 1].isBlended) || !applyFusion
                      || (PU::isSgpm(pu, ChannelType::LUMA)))
                       ? 4
                       : 3;
      }
#endif
#endif
#if JVET_AC0112_IBC_CIIP
      if (pu.ibcCiipFlag)
      {
        weightMode = 4;
      }
#endif
#if JVET_AC0112_IBC_GPM
      if (pu.ibcGpmFlag)
      {
        weightMode = 4;
      }
#endif
#endif
#if JVET_AK0118_BF_FOR_INTRA_PRED
      applyBf = !(forceBfOff || !isIntraSlice || !intraPredBfEnabled
#if TIMD
             || pu.cu->timdFlag
#endif
#if DIMD
             || pu.cu->dimdFlag
             || pu.cu->obicFlag
#endif
#if SGPM
             || (isLuma(compID) && PU::isSgpm(pu))
#endif
      );
      if( applyBf )
      {
        applyBf = checkBfApplication(blkQp, piPred.width, piPred.height);
#if TIMD
        const int intraMode = bExtIntraDir ? MAP131TO67(dirMode) : dirMode;
#else
        const int intraMode = dirMode;
#endif
        applyBf &= checkBfModeApplication( intraMode );
      }
#endif

      xPredIntraAng(srcBuf, piPred, channelType, clpRng
#if JVET_AK0118_BF_FOR_INTRA_PRED
      , applyBf, cs, blkQp, pu
#endif
#if JVET_AB0157_INTRA_FUSION
                    ,
                    srcBuf2nd, weightMode
#endif
#if TIMD || TMRL
      , bExtIntraDir
#endif
      ); break;
  }
#if PDP
  }
#endif
#if TIMD
#if PDP
  if (!pdpWasApplied &&
#if CIIP_EXTENSION
   (m_ipaParam.applyPDPC  || pu.ciipPDPC)
#else
    m_ipaParam.applyPDPC 
#endif
    
    && (dirMode == PLANAR_IDX || dirMode == DC_IDX))
#else
  if (m_ipaParam.applyPDPC && (dirMode == PLANAR_IDX || dirMode == DC_IDX))
#endif
  {
    xIntraPredPlanarDcPdpc(srcBuf, piPred.buf, piPred.stride, width, height
#if CIIP_EXTENSION
      ,pu.ciipPDPC
#endif
    );
  }
#endif
#if JVET_AK0118_BF_FOR_INTRA_PRED
  if( !pdpWasApplied && ( dirMode == PLANAR_IDX || dirMode == DC_IDX ) )
  {
#if SGPM
    applyBf = ( pu.cu->timdFlag || pu.cu->obicFlag || pu.cu->dimdFlag || pu.cu->sgpmFlag || forceBfOff || !isIntraSlice || !intraPredBfEnabled ) ? false : true;
#else
    applyBf = ( pu.cu->timdFlag || pu.cu->obicFlag || pu.cu->dimdFlag || forceBfOff || !isIntraSlice || !intraPredBfEnabled ) ? false : true;
#endif
    if( applyBf )
    {
      applyBf = checkBfApplication(blkQp, piPred.width, piPred.height);
    }

    if( applyBf )
    {
      int blkWidth = piPred.width;
      int blkHeight = piPred.height;
      bilateralFilterPredDiamond5x5Clip(cs, toChannelType(compID), piPred, blkWidth, blkHeight, blkQp, clpRng, true, *pu.cu );
    }
  }
#endif
#if JVET_AG0152_SGPM_ITMP_IBC
  }
#endif
#if DIMD
  if (pu.cu->dimdFlag && pu.cu->dimdInfo.dimdIsBlend && isLuma(compID) && !pu.cu->obicFlag)
  {
    int width = piPred.width;
    int height = piPred.height;
    const UnitArea localUnitArea( pu.chromaFormat, Area( 0, 0, width, height ) );
    const bool applyPdpc = m_ipaParam.applyPDPC;
    PelBuf dimdBuffer[DIMD_FUSION_NUM - 1];
    
    for (int i = 0; i < DIMD_FUSION_NUM - 1; i++)
    {
      if (pu.cu->dimdInfo.dimdModes[i + 1] >= 0 && pu.cu->dimdInfo.dimdFusionWeight[i + 1] > 0)
      {
        dimdBuffer[i]                     = m_tempBuffer[i].getBuf(localUnitArea.Y());
        PredictionUnit puTmp              = pu;
        puTmp.intraDir[ChannelType::LUMA] = pu.cu->dimdInfo.dimdModes[i + 1];
        initPredIntraParams(puTmp, pu.Y(), *(pu.cs->sps));
        puTmp.intraDir[ChannelType::LUMA] = pu.cu->dimdInfo.dimdModes[0];

#if PDP
        const int sizeIdx = getPdpSizeIdx( pu.lumaSize() );
        bool dimdPDPapplied = false;
        if (m_refAvailable && g_pdpFilters[pu.cu->dimdInfo.dimdModes[i + 1]][sizeIdx] && !(pu.cu->dimdInfo.dimdModes[i + 1] > 1 && (pu.cu->dimdInfo.dimdModes[i + 1] % 2)))
        {
#if PDP_STORAGE
          if (pu.cu->cs->pcv->isEncoder && m_pdpIntraPredReady[pu.cu->dimdInfo.dimdModes[i + 1]])
          {
            CHECK(m_pdpIntraPredBufIP[pu.cu->dimdInfo.dimdModes[i + 1]] == nullptr, "PDP predictor unavailable");
            PelBuf predBuf(m_pdpIntraPredBufIP[pu.cu->dimdInfo.dimdModes[i + 1]], pu.Y());
            dimdBuffer[i].copyFrom(predBuf);
            dimdPDPapplied = true;
          }else{
#endif
          dimdPDPapplied = m_xPredIntraOpt(dimdBuffer[i], pu, pu.cu->dimdInfo.dimdModes[i + 1], clpRng, m_ref, m_refShort);
#if PDP_STORAGE
            }
#endif
        }
        if (!dimdPDPapplied)
        {
#endif
        switch (pu.cu->dimdInfo.dimdModes[i + 1])
        {
#if JVET_AG0146_DIMD_ITMP_IBC
        case (PLANAR_IDX): pu.cu->isBvDimd ? predUsingBv(dimdBuffer[i].buf, dimdBuffer[i].stride, pu.cu->bvDimd, *pu.cu) : xPredIntraPlanar( srcBuf, dimdBuffer[i] ); break;
#else
        case (PLANAR_IDX): xPredIntraPlanar( srcBuf, dimdBuffer[i] ); break;
#endif
        default:
#if JVET_AK0118_BF_FOR_INTRA_PRED
          applyBf = false;
#endif
          xPredIntraAng(srcBuf, dimdBuffer[i], channelType, clpRng
#if JVET_AK0118_BF_FOR_INTRA_PRED
            , applyBf, cs, blkQp, pu
#endif
#if JVET_AB0157_INTRA_FUSION
            , srcBuf2nd
#endif
          ); break;
        }
        if (
#if CIIP_EXTENSION
          ( m_ipaParam.applyPDPC || pu.ciipPDPC)
#else
          m_ipaParam.applyPDPC 
#endif
          && pu.cu->dimdInfo.dimdModes[i + 1] == PLANAR_IDX
#if JVET_AG0146_DIMD_ITMP_IBC
          && !pu.cu->isBvDimd
#endif
          )
        {
          xIntraPredPlanarDcPdpc(srcBuf, dimdBuffer[i].buf, dimdBuffer[i].stride, width, height
#if CIIP_EXTENSION
            ,pu.ciipPDPC
#endif
          );
        }
        }
      }
#if PDP
    }
#endif
    m_ipaParam.applyPDPC = applyPdpc;

    // do blending
    const int log2WeightSum = 6;
    Pel*      pelPred       = piPred.buf;
    Pel*      pelPredFusion[DIMD_FUSION_NUM];
    pelPredFusion[0] = pelPred;
    ptrdiff_t strideFusion[DIMD_FUSION_NUM];
    strideFusion[0]      = piPred.stride;
    int cntBlendingModes = 1;
    for (int i = 0; i < DIMD_FUSION_NUM - 1; i++)
    {
      if (pu.cu->dimdInfo.dimdFusionWeight[i + 1] > 0)
      {
        cntBlendingModes++;
        pelPredFusion[i + 1] = dimdBuffer[i].buf;
        strideFusion[i + 1]  = dimdBuffer[i].stride;
      }
    }

    if (cntBlendingModes > 6)
    {
      multPredBlending(pelPred, piPred.stride, pelPredFusion, strideFusion, pu.cu->dimdInfo.dimdFusionWeight,
                        cntBlendingModes, width, height, log2WeightSum);
    }
    else
    {
      m_multPredBlending(pelPred, piPred.stride, pelPredFusion, strideFusion, pu.cu->dimdInfo.dimdFusionWeight,
                         cntBlendingModes, width, height, log2WeightSum);
    }
#if JVET_AK0118_BF_FOR_INTRA_PRED
    applyBf = ( !isIntraSlice || !intraPredBfEnabled ) ? false : true;
    if( applyBf )
    {
      applyBf = checkBfApplication(blkQp, piPred.width, piPred.height);
    }

    if( applyBf )
    {
      int blkWidth = piPred.width;
      int blkHeight = piPred.height;
      bilateralFilterPredDiamond5x5Clip(cs, ChannelType::LUMA, piPred, blkWidth, blkHeight, blkQp, clpRng, true, *pu.cu );
    }
#endif
    return;
  }

  if (pu.cu->obicFlag && pu.cu->obicInfo.obicIsBlend && isLuma(compID))
  {
    int width = piPred.width;
    int height = piPred.height;
    const UnitArea localUnitArea( pu.chromaFormat, Area( 0, 0, width, height ) );
    const bool applyPdpc = m_ipaParam.applyPDPC;
    PelBuf obicBuffer[OBIC_FUSION_NUM - 1];
    
    for (int i = 0; i < OBIC_FUSION_NUM - 1; i++)
    {
      if (pu.cu->obicInfo.obicModes[i + 1] >= 0 && pu.cu->obicInfo.obicFusionWeight[i + 1] > 0)
      {
        obicBuffer[i]                     = m_tempBuffer[i].getBuf(localUnitArea.Y());
        PredictionUnit puTmp              = pu;
        puTmp.intraDir[ChannelType::LUMA] = pu.cu->obicInfo.obicModes[i + 1];
        initPredIntraParams(puTmp, pu.Y(), *(pu.cs->sps));
        puTmp.intraDir[ChannelType::LUMA] = pu.cu->obicInfo.obicModes[0];

#if PDP
        const int sizeIdx = getPdpSizeIdx( pu.lumaSize() );
        bool obicPDPapplied = false;
        if (m_refAvailable && g_pdpFilters[pu.cu->obicInfo.obicModes[i + 1]][sizeIdx] && !(pu.cu->obicInfo.obicModes[i + 1] > 1 && (pu.cu->obicInfo.obicModes[i + 1] % 2)))
        {
          obicPDPapplied = m_xPredIntraOpt(obicBuffer[i], pu, pu.cu->obicInfo.obicModes[i + 1], clpRng, m_ref, m_refShort);   
        }

        if (!obicPDPapplied)
        {
#endif
          switch (pu.cu->obicInfo.obicModes[i + 1])
          {
#if JVET_AG0146_DIMD_ITMP_IBC
          case (PLANAR_IDX): pu.cu->isBvDimd ? predUsingBv(obicBuffer[i].buf, obicBuffer[i].stride, pu.cu->bvDimd, *pu.cu) : xPredIntraPlanar(srcBuf, obicBuffer[i]); break;
#else
          case (PLANAR_IDX): xPredIntraPlanar(srcBuf, obicBuffer[i]); break;
#endif
          case(DC_IDX):     xPredIntraDc(srcBuf, obicBuffer[i], channelType, false); break;
          default:
#if JVET_AK0118_BF_FOR_INTRA_PRED
            applyBf = false;
#endif
            xPredIntraAng(srcBuf, obicBuffer[i], channelType, clpRng
#if JVET_AK0118_BF_FOR_INTRA_PRED
              , applyBf, cs, blkQp, pu
#endif
#if JVET_AB0157_INTRA_FUSION
              , srcBuf2nd, 4, false
#endif 

            ); break;
          }
          if(
#if CIIP_EXTENSION
           (m_ipaParam.applyPDPC || pu.ciipPDPC)
#else
            m_ipaParam.applyPDPC
#endif
            && (pu.cu->obicInfo.obicModes[i + 1] == PLANAR_IDX || pu.cu->obicInfo.obicModes[i + 1] == DC_IDX))
          {
#if JVET_AG0146_DIMD_ITMP_IBC
            if (pu.cu->obicInfo.obicModes[i + 1] == PLANAR_IDX && pu.cu->isBvDimd)
            {
              continue;
            }
#endif
            xIntraPredPlanarDcPdpc(srcBuf, obicBuffer[i].buf, obicBuffer[i].stride, width, height
#if CIIP_EXTENSION
              , pu.ciipPDPC
#endif
            );
          }
#if PDP
        }
#endif
      }
    }
    m_ipaParam.applyPDPC = applyPdpc;

    // do blending
    const int log2WeightSum = 6;
    Pel *pelPred = piPred.buf;
    Pel*      pelPredFusion[OBIC_FUSION_NUM];
    pelPredFusion[0] = pelPred;
    ptrdiff_t strideFusion[OBIC_FUSION_NUM];
    strideFusion[0] = piPred.stride;
    int cntBlendingModes = 1;
    for (int i = 0; i < OBIC_FUSION_NUM - 1; i++)
    {
      if (pu.cu->obicInfo.obicFusionWeight[i + 1] > 0)
      {
        cntBlendingModes++;
        pelPredFusion[i+1] = obicBuffer[i].buf;
        strideFusion[i + 1] = obicBuffer[i].stride;
      }
    }
     
    m_multPredBlending(pelPred, piPred.stride, pelPredFusion, strideFusion, pu.cu->obicInfo.obicFusionWeight,
                     cntBlendingModes, width, height, log2WeightSum);
#if JVET_AK0118_BF_FOR_INTRA_PRED
    applyBf = ( !isIntraSlice || !intraPredBfEnabled ) ? false : true;
    if( applyBf )
    {
      applyBf = checkBfApplication(blkQp, piPred.width, piPred.height);
    }

    if( applyBf )
    {
      int blkWidth = piPred.width;
      int blkHeight = piPred.height;
      bilateralFilterPredDiamond5x5Clip(cs, ChannelType::LUMA, piPred, blkWidth, blkHeight, blkQp, clpRng, true, *pu.cu );
    }
#endif
    return;
  }
#endif

#if TIMD
  if (((pu.cu->timdFlag && !pu.cu->timdMrg && pu.cu->timdInfo.isBlended) || (pu.cu->timdMrg && pu.cu->timdMrgList[pu.cu->timdMrg - 1].isBlended)) && isLuma(compID))
  {
    int width = piPred.width;
    int height = piPred.height;
    const UnitArea localUnitArea( pu.chromaFormat, Area( 0, 0, width, height ) );
    CPelBuf srcBuf3rd;
    PelBuf predNonAng = m_tempBuffer[0].getBuf( localUnitArea.Y() );
    const int nonAngFusionWeight = pu.cu->timdMrg ? pu.cu->timdMrgList[pu.cu->timdMrg - 1].weights[2] : pu.cu->timdInfo.weights[2];
    if (nonAngFusionWeight > 0)
    {
      PredictionUnit pu3 = pu;
      const int timdModeNonAng = pu.cu->timdMrg ? pu.cu->timdMrgList[pu.cu->timdMrg - 1].modes[2] : pu.cu->timdInfo.modes[2];
      pu3.intraDir[ChannelType::LUMA] = timdModeNonAng;
      int tmpTimdMode = pu3.cu->timdInfo.modes[0];
      pu3.cu->timdInfo.modes[0] = INVALID_TIMD_IDX;
      initPredIntraParams(pu3, pu.Y(), *(pu.cs->sps));
      srcBuf3rd = CPelBuf(getPredictorPtr(compID), srcStride, srcHStride);
      pu3.cu->timdInfo.modes[0] = tmpTimdMode;
      switch (timdModeNonAng)
      {
      case (PLANAR_IDX): xPredIntraPlanar(srcBuf3rd, predNonAng); break;
      case (DC_IDX):     xPredIntraDc(srcBuf3rd, predNonAng, channelType, false); break;
      default:           THROW("Wrong timdModeNonAng: " << timdModeNonAng); break;
      }
#if CIIP_EXTENSION
      if( (m_ipaParam.applyPDPC || pu.ciipPDPC))
      {
        xIntraPredPlanarDcPdpc(srcBuf3rd, predNonAng.buf, predNonAng.stride, width, height, pu.ciipPDPC );
      }
#else
      if(m_ipaParam.applyPDPC)
      {
        xIntraPredPlanarDcPdpc(srcBuf3rd, predNonAng.buf, predNonAng.stride, width, height);
      }
#endif
    }

    PelBuf predSecondary = m_tempBuffer[1].getBuf( localUnitArea.Y() );

    const bool applyPdpc = m_ipaParam.applyPDPC;
    PredictionUnit pu2 = pu;
    const int timdModeSecondary = pu.cu->timdMrg ? pu.cu->timdMrgList[pu.cu->timdMrg - 1].modes[1] : pu.cu->timdInfo.modes[1];
    pu2.intraDir[ChannelType::LUMA] = timdModeSecondary;
    int tmpTimdMode  = pu2.cu->timdInfo.modes[0];
    pu2.cu->timdInfo.modes[0] = INVALID_TIMD_IDX;
    initPredIntraParams(pu2, pu.Y(), *(pu.cs->sps));
    pu2.cu->timdInfo.modes[0] = tmpTimdMode;
    srcBuf3rd = CPelBuf(getPredictorPtr(compID), srcStride, srcHStride);
    switch (timdModeSecondary)
    {
      case (PLANAR_IDX): xPredIntraPlanar(srcBuf3rd, predSecondary); break;
      case (DC_IDX):     xPredIntraDc(srcBuf3rd, predSecondary, channelType, false); break;
      default:
#if JVET_AK0118_BF_FOR_INTRA_PRED
        applyBf = false;
#endif
        xPredIntraAng(srcBuf3rd, predSecondary, channelType, clpRng
#if JVET_AK0118_BF_FOR_INTRA_PRED
        , applyBf, cs, blkQp, pu
#endif
#if JVET_AB0157_INTRA_FUSION
                      ,
                      srcBuf2nd, 0
#endif
        , bExtIntraDir

        ); break;
    }
    if (
#if CIIP_EXTENSION
    ( m_ipaParam.applyPDPC  || pu.ciipPDPC)
#else
      m_ipaParam.applyPDPC 
#endif
      && (timdModeSecondary == PLANAR_IDX || timdModeSecondary == DC_IDX))
    {
      xIntraPredPlanarDcPdpc(srcBuf3rd, predSecondary.buf, predSecondary.stride, width, height
#if CIIP_EXTENSION
        ,pu.ciipPDPC
#endif
      );
    }

    m_ipaParam.applyPDPC = applyPdpc;

    // do blending
    Pel *pelPred          = piPred.buf;
    Pel *pelPredSecondary = predSecondary.buf;
    Pel *pelPredNonAng    = predNonAng.buf;
    const auto& w         = pu.cu->timdMrg ? pu.cu->timdMrgList[pu.cu->timdMrg - 1].weights : pu.cu->timdInfo.weights;
    if (w[2] == 0)
    {
      m_twoPredBlending(pelPred, piPred.stride,
                        pelPredSecondary, predSecondary.stride,
                        w[0], w[1],
                        width, height, 6);
    }
    else
    {
      m_threePredBlending(pelPred, piPred.stride,
                          pelPredSecondary, predSecondary.stride,
                          pelPredNonAng, predNonAng.stride,
                          w[0], w[1], w[2],
                          width, height, 6);
    }
#if JVET_AK0118_BF_FOR_INTRA_PRED
    applyBf = ( !isIntraSlice || !intraPredBfEnabled ) ? false : true;
    if( applyBf )
    {
      applyBf = checkBfApplication(blkQp, piPred.width, piPred.height);
    }

    if( applyBf )
    {
      int blkWidth = piPred.width;
      int blkHeight = piPred.height;
      bilateralFilterPredDiamond5x5Clip(cs, ChannelType::LUMA, piPred, blkWidth, blkHeight, blkQp, clpRng, true, *pu.cu );
    }
#endif
  }
#else
#if PDP
#if CIIP_EXTENSION
  if (!pdpWasApplied && (m_ipaParam.applyPDPC || pu.ciipPDPC)
#else
  if (!pdpWasApplied && m_ipaParam.applyPDPC)
#endif
#else
#if CIIP_EXTENSION
  if (m_ipaParam.applyPDPC || pu.ciipPDPC)
#else
  if (m_ipaParam.applyPDPC)
#endif
#endif
  {
    PelBuf dstBuf = piPred;
    const int scale = ((floorLog2(width) - 2 + floorLog2(height) - 2 + 2) >> 2);
    CHECK(scale < 0 || scale > 31, "PDPC scale " << scale << " not in [0..31]");

    if (dirMode == PLANAR_IDX || dirMode == DC_IDX)
    {
      const Pel* srcLeft = srcBuf.bufAt(1, 1);
      Pel* dst = dstBuf.buf;
#if CIIP_EXTENSION
      if (pu.ciipPDPC)
      {
        for (int y = 0; y < height; y++)
        {
          const int wT = 32 >> std::min(31, ((y << 1) >> scale));
          const Pel left = *srcLeft;
          const Pel* srcTop = srcBuf.buf + 1;
          for (int x = 0; x < width; x++)
          {
            const int wL = 32 >> std::min(31, ((x << 1) >> scale));
            const Pel top = *srcTop;
            dst[x] = ((wL * left + wT * top + 32) >> 6);

            srcTop++;
          }
          srcLeft++;
          dst += dstBuf.stride;
        }
      }
      else
      {
#endif

        for (int y = 0; y < height; y++)
        {
          const int wT = 32 >> std::min(31, ((y << 1) >> scale));
          const Pel left = *srcLeft;
          const Pel* srcTop = srcBuf.buf + 1;

          for (int x = 0; x < width; x++)
          {
            const int wL = 32 >> std::min(31, ((x << 1) >> scale));
            const Pel top = *srcTop;
            const Pel val = dst[x];

            dst[x] = val + ((wL * (left - val) + wT * (top - val) + 32) >> 6);
            srcTop++;
          }

          srcLeft++;
          dst += dstBuf.stride;
        }
#if CIIP_EXTENSION
      }
#endif
    }
  }
#endif

#if SGPM
  if (PU::isSgpm(pu, channelType))
  {
    int            width = piPred.width;
    int            height = piPred.height;
    const UnitArea localUnitArea(pu.chromaFormat, Area(0, 0, width, height));
    PelBuf predFusion = m_tempBuffer[1].getBuf(localUnitArea.Y());
    IntraPredParam m_ipaParam2 = m_ipaParam;
    CompArea compArea = (compID == COMPONENT_Y) ? pu.Y()
      : (compID == COMPONENT_Cb) ? pu.Cb() : pu.Cr();
#if JVET_AG0152_SGPM_ITMP_IBC
    bool isBvPredicted = 0;
    if (pu.cu->sgpmList[pu.cu->sgpmIdx].mode1 >= SGPM_BV_START_IDX)
    {
      isBvPredicted = 1;
      Mv bv = pu.cu->sgpmList[pu.cu->sgpmIdx].sgpmBv1;
#if JVET_AH0200_INTRA_TMP_BV_REORDER
      predUsingBv(predFusion.buf, predFusion.stride, bv, *pu.cu, false);
#else
      predUsingBv(predFusion.buf, predFusion.stride, bv, *pu.cu);
#endif
    }
    if (!isBvPredicted)
    {
#endif
#if RSGPM
    initIntraPatternChType(*pu.cu, pu.Y(), true, 0, false);
#endif
    initIntraPatternChType(*pu.cu, compArea, false, 1);
    const uint32_t uiDirMode2 = PU::getFinalIntraMode(pu, channelType, 1);
    const CPelBuf& srcBuf2 = CPelBuf(getPredictorPtr(compID), srcStride, srcHStride);
    switch (uiDirMode2)
    {
    case (PLANAR_IDX): xPredIntraPlanar(srcBuf2, predFusion); break;
    case (DC_IDX): xPredIntraDc(srcBuf2, predFusion, channelType, false); break;
    default: 
      xPredIntraAng(srcBuf2, predFusion, channelType, clpRng
#if JVET_AK0118_BF_FOR_INTRA_PRED
      , applyBf, cs, blkQp, pu
#endif
#if JVET_AB0157_INTRA_FUSION
                    ,
                    srcBuf2nd, 4, bExtIntraDir
#endif
    ); break;
    }

#if CIIP_EXTENSION
    if ((m_ipaParam.applyPDPC || pu.ciipPDPC) && (uiDirMode2 == PLANAR_IDX || uiDirMode2 == DC_IDX))
#else
    if (m_ipaParam.applyPDPC && (uiDirMode2 == PLANAR_IDX || uiDirMode2 == DC_IDX))
#endif
    {
      xIntraPredPlanarDcPdpc(srcBuf2, predFusion.buf, predFusion.stride, width, height
#if CIIP_EXTENSION
        , pu.ciipPDPC
#endif
      );
    }
#if JVET_AG0152_SGPM_ITMP_IBC
  }
#endif

    m_ipaParam = m_ipaParam2;
#if RSGPM
    if (PU::isRegressionSgpm(pu))
    {
      PelUnitBuf pred = PelUnitBuf(pu.chromaFormat, piPred);
      PelUnitBuf predTemp = PelUnitBuf(pu.chromaFormat, predFusion);
      m_blendBuf.resize(pu.lwidth() * pu.lheight());
      int16_t* blendBuf = m_blendBuf.data();
      WeightBuf bufWeight = WeightBuf(blendBuf, pu.lumaSize());
      const int geoBlendingLog2WeightBase = 5;
      m_if.m_weightAffineBlk(pu, bufWeight, geoBlendingLog2WeightBase, pu.cu->sgpmList[pu.cu->sgpmIdx].blendModel);
      m_if.weightedBlendBlk(pu, pu.lumaSize().width, pu.lumaSize().height, COMPONENT_Y, pred, pred, predTemp, bufWeight, geoBlendingLog2WeightBase, false);
    }
    else
#endif
#if JVET_AJ0107_GPM_SHAPE_ADAPT
      m_if.m_weightedSgpm(pu, width, height, compID, g_sgpmSplitDir[pu.cu->sgpmList[pu.cu->sgpmIdx].splitDir], piPred, piPred, predFusion);
#else
      m_if.m_weightedSgpm(pu, width, height, compID, pu.cu->sgpmList[pu.cu->sgpmIdx].splitDir, piPred, piPred, predFusion);
#endif
#if DERIVE_VIPM
#if JVET_AK0217_INTRA_MTSS
    bool deriveIpm = true;
#else
    bool deriveIpm = false;
#if RSGPM
    deriveIpm |= PU::isRegressionSgpm(pu);
#endif
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
    deriveIpm |= pu.cs->sps->getImplicitMtsIntraEnabled();
#endif
#endif
    if (deriveIpm)
    {
      pu.cu->sgpmDimdMode = deriveIpmForTransform(*pu.cu, piPred
#if JVET_AK0217_INTRA_MTSS || JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
        , pu.cu->dimdDerivedIntraDir2nd
#endif
      );
    }
#endif
  }
#endif
}
#if JVET_Z0050_CCLM_SLOPE
void IntraPrediction::xUpdateCclmModel(int &a, int &b, int &iShift, int midLuma, int delta)
{
  if (delta)
  {
    const int dShift = 3; // For 1/8 sample value adjustment

    delta = a > 0 ? -delta : delta;

    // Make final shift at least the size of the precision of the update
    if (iShift < dShift)
    {
      a <<= (dShift - iShift);
      iShift = dShift;
    }
    else if (iShift > dShift)
    {
      // Final shift is larger than the precision of the update: scale the update up to the final precision
      delta <<= (iShift - dShift);
    }

    a += delta;
    b -= (delta * midLuma) >> iShift;
  }
}
#endif


void IntraPrediction::predIntraChromaLM(const ComponentID compID, PelBuf &piPred, const PredictionUnit &pu, const CompArea& chromaArea, int intraDir)
{
#if JVET_AA0126_GLM
  if (pu.glmIdc > NUM_GLM_PATTERN)
  {
    CccmModel glmModel(GLM_NUM_PARAMS, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA));
    xGlmCalcModel(pu, compID, chromaArea, glmModel);
    xGlmApplyModel(pu, compID, chromaArea, glmModel, piPred);
#if JVET_AD0188_CCP_MERGE
   const_cast<PredictionUnit &>(pu).curCand.type   = CCP_TYPE_GLM4567;
   const_cast<PredictionUnit &>(pu).curCand.glmIdc = pu.glmIdc;
   PU::glmModelToCcpParams(compID, const_cast<PredictionUnit&>(pu).curCand, glmModel, m_glmLumaOffset);
#endif
    return;
  }
#endif

  int    lumaStride = 0;
  PelBuf temp;

#if JVET_AA0126_GLM
  if (pu.glmIdc)
  {
    int glmIdc = pu.glmIdc;
    Pel* glmTemp = m_glmTemp[glmIdc];
    lumaStride = 2 * MAX_CU_SIZE + 1;
    temp = PelBuf(glmTemp + lumaStride + 1, lumaStride, Size(chromaArea));
  }
  else
  {
#endif
#if MMLM
    if ((intraDir == MDLM_L_IDX) || (intraDir == MDLM_T_IDX) || (intraDir == MMLM_L_IDX) || (intraDir == MMLM_T_IDX) || (m_encPreRDRun && intraDir == MMLM_CHROMA_IDX))
#else
    if (intraDir == MDLM_L_IDX || intraDir == MDLM_T_IDX)
#endif
    {
      lumaStride = 2 * MAX_CU_SIZE + 1;
      temp = PelBuf(m_pMdlmTemp + lumaStride + 1, lumaStride, Size(chromaArea));
    }
    else
    {
      lumaStride = MAX_CU_SIZE + 1;
      temp = PelBuf(m_piTemp + lumaStride + 1, lumaStride, Size(chromaArea));
    }
#if JVET_AA0126_GLM
  }
#endif

  int a, b, shift;
#if JVET_Z0050_CCLM_SLOPE
  int midLuma;
#if MMLM
  int midLuma2;
#endif
#endif
#if MMLM
  int a2, b2, shift2, yThres;
#if LMS_LINEAR_MODEL
#if JVET_Z0050_CCLM_SLOPE
  xGetLMParameters_LMS(pu, compID, chromaArea, midLuma, midLuma2, a, b, shift, a2, b2, shift2, yThres);
#else
  xGetLMParameters_LMS(pu, compID, chromaArea, a, b, shift, a2, b2, shift2, yThres);
#endif
#else
  xGetLMParameters(pu, compID, chromaArea, a, b, shift, a2, b2, shift2, yThres);
#endif
#else
#if LMS_LINEAR_MODEL
#if JVET_Z0050_CCLM_SLOPE
  xGetLMParameters_LMS(pu, compID, chromaArea, midLuma, a, b, shift);
#else
  xGetLMParameters_LMS(pu, compID, chromaArea, a, b, shift);
#endif
#else
  xGetLMParameters(pu, compID, chromaArea, a, b, shift);
#endif
#endif

#if JVET_Z0050_CCLM_SLOPE
  xUpdateCclmModel(a, b, shift, midLuma, compID == COMPONENT_Cb ? pu.cclmOffsets.cb0 : pu.cclmOffsets.cr0);
#if MMLM
  xUpdateCclmModel(a2, b2, shift2, midLuma2, compID == COMPONENT_Cb ? pu.cclmOffsets.cb1 : pu.cclmOffsets.cr1);
#endif
#endif

#if JVET_AD0188_CCP_MERGE
  CclmModel cclmModel;
  cclmModel.setFirstModel( a, b, shift );
  cclmModel.setSecondModel( a2, b2, shift2, yThres);

  int glmIdc = pu.glmIdc;
  const_cast<PredictionUnit &>(pu).curCand.type = (glmIdc > 0) ? CCP_TYPE_GLM0123 : CCP_TYPE_CCLM;

  if (PU::isMultiModeLM(pu.intraDir[ChannelType::CHROMA]))
  {
    const_cast<PredictionUnit &>(pu).curCand.type |= CCP_TYPE_MMLM;
  }

  const_cast<PredictionUnit &>(pu).curCand.glmIdc = glmIdc;
  PU::cclmModelToCcpParams(compID, const_cast<PredictionUnit &>(pu).curCand, cclmModel);
#endif

  // final prediction
  piPred.copyFrom(temp);
#if MMLM
  if (PU::isMultiModeLM(pu.intraDir[ChannelType::CHROMA]))
  {
    Pel*  pPred = piPred.bufAt(0, 0);
    Pel  *pLuma = temp.bufAt(0, 0);
    ptrdiff_t uiPredStride = piPred.stride;
    int uiCWidth = chromaArea.width;
    int uiCHeight = chromaArea.height;

    for (int i = 0; i < uiCHeight; i++)
    {
      for (int j = 0; j < uiCWidth; j++)
      {
        if (pLuma[j] <= yThres)
        {
          pPred[j] = (Pel)ClipPel(((a * pLuma[j]) >> shift) + b, pu.cs->slice->clpRng(compID));
        }
        else
        {
          pPred[j] = (Pel)ClipPel(((a2 * pLuma[j]) >> shift2) + b2, pu.cs->slice->clpRng(compID));
        }
      }
      pPred += uiPredStride;
      pLuma += lumaStride;
    }
  }
  else
#endif
  piPred.linearTransform(a, shift, b, true, pu.cs->slice->clpRng(compID));
#if JVET_AD0120_LBCCP
  if (pu.lbccpFlag)
  {
    lbccpFilterPred(compID, piPred, pu);
  }
#endif
}
#if PDP
bool IntraPrediction::xPredIntraOpt(PelBuf &pDst, const PredictionUnit &pu, const uint32_t modeIdx, const ClpRng& clpRng, Pel* refF, Pel* refS)
{
  uint32_t width  = pu.lumaSize().width;
  uint32_t height = pu.lumaSize().height;

  const int sizeIdx = getPdpSizeIdx( pu.lumaSize() );
  
  if( sizeIdx < 0 )
  {
    return false;
  }  
  
#if PDP
  if( !pu.cu->mipFlag && (sizeIdx < 0 || (sizeIdx > 12 && modeIdx > 1 && (modeIdx % 4 != 2))) )
#else
  if( sizeIdx < 0 || (sizeIdx > 12 && modeIdx > 1 && (modeIdx % 4 != 2)) )
#endif
  {
    return false;
  }

  const ptrdiff_t stride = pDst.stride;
  Pel*           pred = pDst.buf;
  const int xShift = g_sizeData[sizeIdx][8], yShift = g_sizeData[sizeIdx][9];
  bool shortLen = modeIdx < PDP_SHORT_TH[0] || (modeIdx >= PDP_SHORT_TH[1] && modeIdx <= PDP_SHORT_TH[2]);
  const int refLen = shortLen ? g_sizeData[sizeIdx][10] : g_sizeData[sizeIdx][7];
  auto ref = shortLen ? refS : refF;
#if PDP
  int16_t*** filter = pu.cu->mipFlag ? (pu.mipTransposedFlag ? g_pdpFiltersMip[modeIdx+16][sizeIdx] : g_pdpFiltersMip[modeIdx][sizeIdx]) : g_pdpFilters[modeIdx][sizeIdx];
  width  = std::max(pDst.width, static_cast<SizeType>(2));
  height = ((height == 32) && !pu.cu->mipFlag) ? pu.lumaSize().height : pDst.height;
#else
  int16_t*** filter = g_pdpFilters[modeIdx][sizeIdx];
#endif

  const int addShift = 1 << 13;

  for (int y = 0; y < height; y++, pred += stride)
  {
    for (int x = 0; x < width; x++)
    {
      int sum = 0;

      const int16_t* f = filter[y >> yShift][(x >> xShift)>>2];
      for (int i = 0; i < refLen; ++i)
      {
        auto xs = x>>xShift;
        sum += ref[i] * f[(i / 8) * 32 + (xs % 4) * 8 + ( i % 8 )];
      }
      pred[x] = (Pel)Clip3(clpRng.min, clpRng.max, (std::max(0, sum) + addShift) >> 14);
    }
  }

#if PDP
  if (sizeIdx > 12 && !pu.cu->mipFlag)
  {
    int numMRLLeft = g_sizeData[sizeIdx][5];
    int numMRLTop = g_sizeData[sizeIdx][6];
    int sampFacHor = pu.lumaSize().width / 16;
    int sampFacVer = pu.lumaSize().height / 16;
    int strideDst = (pu.lumaSize().width << 1) + numMRLLeft;   // fetching from g_ref always.
#else
  if (sizeIdx > 12)
  {
    int numMRLLeft = g_sizeData[sizeIdx][5];
    int numMRLTop = g_sizeData[sizeIdx][6];
    int sampFacHor = pDst.width / 16;
    int sampFacVer = pDst.height / 16;
    int strideDst = (pDst.width << 1) + numMRLLeft;
#endif

    Pel* ptrSrc = refF + ( strideDst * numMRLTop ) + numMRLLeft - 1;
    Pel* ref2 = refF + ( strideDst*( numMRLTop - 1 ) ) + numMRLLeft;

    pred = pDst.buf;
    for( int y = 0; y < pDst.height; y++ )
    {
      if( 0 != ( sampFacHor - 1 ) && ( y%sampFacVer == ( sampFacVer - 1 ) ) )
      {
        pred[0] = ( ptrSrc[0] + pred[1] + 1 ) >> 1;
      }

      for( int x = 1; x < pDst.width; x++ )
      {
        if( ( x%sampFacHor != ( sampFacHor - 1 ) ) && ( y%sampFacVer == ( sampFacVer - 1 ) ) )
        {
          pred[x] = ( pred[x - 1] + pred[x + 1] + 1 ) >> 1;
        }
      }

      pred += stride;
      ptrSrc += numMRLLeft;
    }

    pred = pDst.buf;
    Pel* pred1 = pred + stride;
    if( 0 != ( sampFacVer - 1 ) )
    {
      for( int x = 0; x < pDst.width; x++ )
      {
        pred[x] = ( ref2[x] + pred1[x] + 1 ) >> 1;
      }
    }

    pred += stride;
    Pel* pred0 = pred - stride;
    pred1 = pred + stride;

    for( int y = 1; y < pDst.height; y++ )
    {
      if( ( y%sampFacVer != ( sampFacVer - 1 ) ) )
      {
        for( int x = 0; x < pDst.width; x++ )
        {
          pred[x] = ( pred0[x] + pred1[x] + 1 ) >> 1;
        }
      }
      pred += stride;
      pred0 += stride;
      pred1 += stride;
    }
  }
  return true;
}
#endif
/** Function for deriving planar intra prediction. This function derives the prediction samples for planar mode (intra coding).
 */

// NOTE: Bit-Limit - 24-bit source
void IntraPrediction::xPredIntraPlanar( const CPelBuf &pSrc, PelBuf &pDst 
#if JVET_AC0105_DIRECTIONAL_PLANAR
  , PlanarMode plidx
#endif
)
{
  const uint32_t width  = pDst.width;
  const uint32_t height = pDst.height;

  const uint32_t log2W = floorLog2( width );
  const uint32_t log2H = floorLog2( height );

  int leftColumn[MAX_CU_SIZE + 1], topRow[MAX_CU_SIZE + 1], bottomRow[MAX_CU_SIZE], rightColumn[MAX_CU_SIZE];
  const uint32_t offset = 1 << (log2W + log2H);

  // Get left and above reference column and row
  CHECK(width > MAX_CU_SIZE, "width greater than limit");
  for( int k = 0; k < width + 1; k++ )
  {
    topRow[k] = pSrc.at( k + 1, 0 );
  }

  CHECK(height > MAX_CU_SIZE, "height greater than limit");
  for( int k = 0; k < height + 1; k++ )
  {
    leftColumn[k] = pSrc.at(k + 1, 1);
  }
#if JVET_AC0105_DIRECTIONAL_PLANAR
  if (plidx == PlanarMode::PLANAR)   // original planar
  {
    // Prepare intermediate variables used in interpolation
    int bottomLeft = leftColumn[height];
    int topRight = topRow[width];

    for (int k = 0; k < width; k++)
    {
      bottomRow[k] = bottomLeft - topRow[k];
      topRow[k] = topRow[k] << log2H;
    }

    for (int k = 0; k < height; k++)
    {
      rightColumn[k] = topRight - leftColumn[k];
      leftColumn[k] = leftColumn[k] << log2W;
    }

    const int finalShift = 1 + log2W + log2H;
    const ptrdiff_t  stride = pDst.stride;
    Pel *          pred = pDst.buf;
    for (int y = 0; y < height; y++, pred += stride)
    {
      int horPred = leftColumn[y];

      for (int x = 0; x < width; x++)
      {
        horPred += rightColumn[y];
        topRow[x] += bottomRow[x];

        int vertPred = topRow[x];
        pred[x] = ((horPred << log2H) + (vertPred << log2W) + offset) >> finalShift;
      }
    }
  }
  else if (plidx == PlanarMode::PLANAR_HOR)   // planar hor
  {
    // Prepare intermediate variables used in interpolation
    int topRight = topRow[width];
    for (int k = 0; k < height; k++)
    {
      rightColumn[k] = topRight - leftColumn[k];
      leftColumn[k] = leftColumn[k] << log2W;
    }

    const ptrdiff_t stride = pDst.stride;
    Pel *          pred = pDst.buf;
    int            horPred;
    for (int y = 0; y < height; y++, pred += stride)
    {
      horPred = leftColumn[y];
      for (int x = 0; x < width; x++)
      {
        horPred += rightColumn[y];
        pred[x] = (horPred + (1 << (log2W - 1))) >> log2W;
      }
    }
  }
  else   // planar ver
  {
    // Prepare intermediate variables used in interpolation
    int bottomLeft = leftColumn[height];
    for (int k = 0; k < width; k++)
    {
      bottomRow[k] = bottomLeft - topRow[k];
      topRow[k] = topRow[k] << log2H;
    }

    const ptrdiff_t  stride = pDst.stride;
    Pel *          pred = pDst.buf;
    int            vertPred;
    for (int y = 0; y < height; y++, pred += stride)
    {
      for (int x = 0; x < width; x++)
      {
        topRow[x] += bottomRow[x];
        vertPred = topRow[x];
        pred[x] = (vertPred + (1 << (log2H - 1))) >> log2H;
      }
    }
  }
#else
  // Prepare intermediate variables used in interpolation
  int bottomLeft = leftColumn[height];
  int topRight = topRow[width];

  for( int k = 0; k < width; k++ )
  {
    bottomRow[k] = bottomLeft - topRow[k];
    topRow[k]    = topRow[k] << log2H;
  }

  for( int k = 0; k < height; k++ )
  {
    rightColumn[k] = topRight - leftColumn[k];
    leftColumn[k]  = leftColumn[k] << log2W;
  }

  const int finalShift = 1 + log2W + log2H;

  Pel            *pred   = pDst.buf;
  const ptrdiff_t stride = pDst.stride;

  for (int y = 0; y < height; y++)
  {
    int horPred = leftColumn[y];

    for( int x = 0; x < width; x++ )
    {
      horPred += rightColumn[y];
      topRow[x] += bottomRow[x];

      const int vertPred = topRow[x];

      pred[y * stride + x] = ((horPred << log2H) + (vertPred << log2W) + offset) >> finalShift;
    }
  }
#endif
}

void IntraPrediction::xPredIntraDc( const CPelBuf &pSrc, PelBuf &pDst, const ChannelType channelType, const bool enableBoundaryFilter )
{
  const Pel dcval = xGetPredValDc( pSrc, pDst );
  pDst.fill( dcval );
}

#if DIMD || TIMD || SGPM
void IntraPrediction::xIntraPredPlanarDcPdpc(const CPelBuf &pSrc, Pel *pDst, ptrdiff_t iDstStride, int width, int height
#if CIIP_EXTENSION
  , bool ciipPDPC
#endif
)
{
  const int iWidth  = width;
  const int iHeight = height;
  const int scale  = ((floorLog2(iWidth) - 2 + floorLog2(iHeight) - 2 + 2) >> 2);
  CHECK(scale < 0 || scale > 31, "PDPC: scale < 0 || scale > 31");
  const Pel *srcLeft = pSrc.bufAt(1, 1);
#if CIIP_EXTENSION
  if (ciipPDPC)
  {
    for (int y = 0; y < iHeight; y++)
    {
      const int  wT     = 32 >> std::min(31, ((y << 1) >> scale));
      const Pel  left    = *srcLeft;
      const Pel *srcTop = pSrc.buf + 1;
      for (int x = 0; x < iWidth; x++)
      {
        const int wL  = 32 >> std::min(31, ((x << 1) >> scale));
        const Pel top = *srcTop;
        pDst[x]        = ((wL * left + wT * top + 32) >> 6);

        srcTop++;
      }
      srcLeft++;
      pDst += iDstStride;
    }
  }
  else
  {
#endif
  for (int y = 0; y < iHeight; y++)
  {
    const int  wT     = 32 >> std::min(31, ((y << 1) >> scale));
    const Pel  left   = *srcLeft;
    const Pel *srcTop = pSrc.buf + 1;

    for (int x = 0; x < iWidth; x++)
    {
      const int wL  = 32 >> std::min(31, ((x << 1) >> scale));
      const Pel top = *srcTop;
      const Pel val = pDst[x];

      pDst[x] = val + ((wL * (left - val) + wT * (top - val) + 32) >> 6);
      srcTop++;
    }

    srcLeft++;
    pDst += iDstStride;
  }
#if CIIP_EXTENSION
  }
#endif
}
#endif

const int IntraPrediction::angTable[32]    = { 0,  1,  2,  3,  4,  6,  8,  10, 12, 14,  16,  18,  20,  23,  26,  29,
                                               32, 35, 39, 45, 51, 57, 64, 73, 86, 102, 128, 171, 256, 341, 512, 1024 };
const int IntraPrediction::invAngTable[32] = {
  0,   16384, 8192, 5461, 4096, 2731, 2048, 1638, 1365, 1170, 1024, 910, 819, 712, 630, 565,
  512, 468,   420,  364,  321,  287,  256,  224,  191,  161,  128,  96,  64,  48,  32,  16
};   // (512 * 32) / Angle
#if TIMD
const int IntraPrediction::extAngTable[64]    = { 0, 1, 2, 3, 4, 5, 6,7, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 43, 46, 49, 52, 55, 58, 61, 64, 67, 70, 74, 78, 84, 90, 96, 102, 108, 114, 121, 128, 137, 146, 159, 172, 188, 204, 230, 256, 299, 342, 427, 512, 597, 682, 853, 1024, 1536, 2048, 3072 };
const int IntraPrediction::extInvAngTable[64] = {
    0, 32768, 16384, 10923, 8192, 6554, 5461, 4681, 4096, 3277, 2731, 2341, 2048, 1820, 1638, 1489, 1365, 1260, 1170, 1092, 1024, 964, 910, 862, 819, 762, 712, 669, 630, 596, 565, 537, 512, 489, 468, 443, 420, 390, 364, 341, 321, 303, 287, 271, 256, 239, 224, 206, 191, 174, 161, 142, 128, 110, 96, 77, 64, 55, 48, 38, 32, 21, 16, 11
};   // (512 * 64) / Angle
#endif

// Function for initialization of intra prediction parameters
#if SGPM
void IntraPrediction::initPredIntraParams(const PredictionUnit& pu, const CompArea area, const SPS& sps, const int partIdx)
#else
void IntraPrediction::initPredIntraParams(const PredictionUnit& pu, const CompArea area, const SPS& sps)
#endif
{
  const ComponentID compId = area.compID;
  const ChannelType chType = toChannelType(compId);
#if TIMD || TMRL
  bool bExtIntraDir = false;
#endif
#if TIMD
  bExtIntraDir |= pu.cu->timdFlag && isLuma(chType);
#endif
#if TMRL
  bExtIntraDir |= pu.cu->tmrlFlag && isLuma(chType);
#endif

  const Size  puSize    = Size(area.width, area.height);
  const Size& blockSize = puSize;
#if SGPM
  const int   dirMode = PU::getFinalIntraMode(pu, chType, partIdx);
#else
  const int   dirMode = PU::getFinalIntraMode(pu, chType);
#endif

#if TIMD
  if (bExtIntraDir)
  {
    if (pu.cu->timdMrg)
    {
      CHECKD(!(dirMode == pu.cu->timdMrgList[pu.cu->timdMrg - 1].modes[0]
            || dirMode == pu.cu->timdMrgList[pu.cu->timdMrg - 1].modes[1]
            || dirMode == pu.cu->timdMrgList[pu.cu->timdMrg - 1].modes[2]),
         "Expected dirMode to be a TIMD mode for TIMD CU, found " << dirMode);
    }
    else
#if TMRL
    if (!pu.cu->tmrlFlag)
#endif
    {
      CHECKD(!(dirMode == pu.cu->timdInfo.modes[0]
            || dirMode == pu.cu->timdInfo.modes[1]
            || dirMode == pu.cu->timdInfo.modes[2]),
         "Expected dirMode to be a TIMD mode for TIMD CU, found " << dirMode);
    }
  }

  bool checkWideAngle = !bExtIntraDir ? true : (pu.cu->timdInfo.modes[0] != INVALID_TIMD_IDX ? pu.cu->timdInfo.checkWA[0] : pu.cu->timdInfo.checkWA[1]);
  if (pu.cu->timdFlag && pu.cu->timdMrg)
  {
    checkWideAngle = !bExtIntraDir ? true : (pu.cu->timdInfo.modes[0] != INVALID_TIMD_IDX ? pu.cu->timdMrgList[pu.cu->timdMrg - 1].checkWA[0] : pu.cu->timdMrgList[pu.cu->timdMrg - 1].checkWA[1]);
  }
#if TMRL
  if (pu.cu->tmrlFlag)
  {
    checkWideAngle = true;
  }
#endif
  const int predMode = checkWideAngle ? (bExtIntraDir ? getWideAngleExt(blockSize.width, blockSize.height, dirMode) : getModifiedWideAngle(blockSize.width, blockSize.height, dirMode))
                         : (bExtIntraDir ? getTimdWideAngleExt(blockSize.width, blockSize.height, dirMode) : getTimdWideAngle(blockSize.width, blockSize.height, dirMode));
#else
  const int   predMode  = getModifiedWideAngle( blockSize.width, blockSize.height, dirMode );
#endif

#if TIMD
  m_ipaParam.isModeVer         = bExtIntraDir ? (predMode >= EXT_DIA_IDX) : (predMode >= DIA_IDX);
#else
  m_ipaParam.isModeVer         = predMode >= DIA_IDX;
#endif
#if TMRL_CHROMA
  m_ipaParam.multiRefIndex     = isLuma(chType) ? pu.multiRefIdx : pu.chromaMrlIdx;
#else
  m_ipaParam.multiRefIndex     = isLuma(chType) ? pu.multiRefIdx : 0;
#endif
  m_ipaParam.refFilterFlag     = false;
  m_ipaParam.interpolationFlag = false;
  m_ipaParam.applyPDPC =
    (puSize.width >= MIN_TB_SIZEY && puSize.height >= MIN_TB_SIZEY) && m_ipaParam.multiRefIndex == 0;

#if TIMD
  const int intraPredAngleMode = (m_ipaParam.isModeVer) ? (predMode - (bExtIntraDir? EXT_VER_IDX : VER_IDX)) : (-(predMode - (bExtIntraDir ? EXT_HOR_IDX : HOR_IDX)));
#else
  const int intraPredAngleMode = (m_ipaParam.isModeVer) ? predMode - VER_IDX : -(predMode - HOR_IDX);
#endif

  int absAng = 0;
#if TIMD
  if (dirMode > DC_IDX && dirMode < (bExtIntraDir ? EXT_VDIA_IDX + 1 : NUM_LUMA_MODE)) // intraPredAngle for directional modes
#else
  if (dirMode > DC_IDX && dirMode < NUM_LUMA_MODE) // intraPredAngle for directional modes
#endif
  {
    const int absAngMode = abs(intraPredAngleMode);
    const int signAng    = intraPredAngleMode < 0 ? -1 : 1;
#if TIMD
                  absAng             = bExtIntraDir ? extAngTable[absAngMode] : angTable[absAngMode];
    m_ipaParam.absInvAngle           = bExtIntraDir ? extInvAngTable[absAngMode] : invAngTable[absAngMode];
#else
                  absAng             = angTable  [absAngMode];

    m_ipaParam.absInvAngle           = invAngTable[absAngMode];
#endif
    m_ipaParam.intraPredAngle = signAng * absAng;

    if (intraPredAngleMode < 0)
    {
      m_ipaParam.applyPDPC = false;
    }
    else if (intraPredAngleMode > 0)
    {
      const int sideSize = m_ipaParam.isModeVer ? puSize.height : puSize.width;
      const int maxScale = 2;
#if GRAD_PDPC
        m_ipaParam.useGradPDPC = false;
#endif

      m_ipaParam.angularScale = std::min(maxScale, floorLog2(sideSize) - (floorLog2(3 * m_ipaParam.absInvAngle - 2) - 8));
#if GRAD_PDPC
        if( ( m_ipaParam.angularScale < 0 ) && ( isLuma( compId ) ) )
        {
          m_ipaParam.angularScale = ( floorLog2( puSize.width ) + floorLog2( puSize.height ) - 2 ) >> 2;
          m_ipaParam.useGradPDPC = true;
        }
#endif
      m_ipaParam.applyPDPC &= m_ipaParam.angularScale >= 0;
    }
  }

#if INTRA_OBMC
  if (pu.cu->isobmcMC)
  {
    m_ipaParam.applyPDPC &= (m_intraOBMCNeighState == INTRA_OBMC_BOTH_NEIGH_AVAIL);
    m_ipaParam.useGradPDPC &= (m_intraOBMCNeighState == INTRA_OBMC_BOTH_NEIGH_AVAIL);
  }
#endif

  // high level conditions and DC intra prediction
  if (isLuma(chType)
    && !PU::isMIP(pu, chType) && m_ipaParam.multiRefIndex == 0 && DC_IDX != dirMode
    && pu.cu->bdpcmMode == BdpcmMode::NONE
#if INTRA_TMP
    && !PU::isTmp(pu, chType)
#endif
    )
  {
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  if (dirMode == PNN_IDX)
  {
    m_ipaParam.refFilterFlag = false;
  }else
#endif
    if (dirMode == PLANAR_IDX)   // Planar intra prediction
    {
      m_ipaParam.refFilterFlag = puSize.width * puSize.height > 32;
    }
    else
    {
#if TIMD
      const int diff = std::min<int>( abs( predMode - (bExtIntraDir ? EXT_HOR_IDX : HOR_IDX) ), abs( predMode - (bExtIntraDir ? EXT_VER_IDX : VER_IDX) ) );
#else
      const int diff = std::min<int>( abs( predMode - HOR_IDX ), abs( predMode - VER_IDX ) );
#endif
      const int log2Size = (floorLog2(puSize.width) + floorLog2(puSize.height)) >> 1;
      CHECK(log2Size >= MAX_INTRA_FILTER_DEPTHS, "Size not supported");
#if TIMD
      bool filterFlag = (diff > (bExtIntraDir ? m_aucIntraFilterExt[log2Size] : m_aucIntraFilter[log2Size]));
      filterFlag = filterFlag && (puSize.width * puSize.height > 32);
#else
      bool filterFlag = (diff > m_aucIntraFilter[log2Size]);
#endif

#if INTRA_OBMC
      if (pu.cu->isobmcMC)
      {
        filterFlag = false;
      }
#endif

      // Selelection of either ([1 2 1] / 4 ) refrence filter OR Gaussian 4-tap interpolation filter
      if (filterFlag)
      {
#if TIMD
      const bool isRefFilter       =  bExtIntraDir ? isIntegerSlopeExt(absAng) : isIntegerSlope(absAng);
#else
      const bool isRefFilter       =  isIntegerSlope(absAng);
#endif
        CHECK(puSize.width * puSize.height <= 32, "DCT-IF interpolation filter is always used for 4x4, 4x8, and 8x4 luma CB");
        m_ipaParam.refFilterFlag     = isRefFilter;
        m_ipaParam.interpolationFlag = !isRefFilter;
#if TIMD
        m_ipaParam.interpolationFlag &= !pu.cu->timdFlag;
#endif
#if TIMD
        m_ipaParam.refFilterFlag &= !pu.cu->timdFlag;
#endif
      }
    }
  }
#if JVET_AB0157_INTRA_FUSION
#if TIMD
  if (pu.cu->timdFlag && pu.cu->timdInfo.isBlended && !pu.cu->timdMrg)
  {
    if (pu.cu->timdInfo.modes[0] != INVALID_TIMD_IDX)
    {
      m_ipaParam.fetchRef2nd = false;
      m_ipaParam.applyFusion = false;
      const int predMode2 = getWideAngleExt(blockSize.width, blockSize.height, dirMode);

      if ((pu.cu->timdInfo.modes[0] > DC_IDX && pu.cu->timdInfo.modes[1] > DC_IDX
             && !(abs(predMode - predMode2) > (puSize.width * puSize.height > 128 ? 8 : 4)
                  || (predMode - EXT_HOR_IDX) * (predMode2 - EXT_HOR_IDX) < 0
                  || (predMode - EXT_VER_IDX) * (predMode2 - EXT_VER_IDX) < 0))
            || ((pu.cu->timdInfo.modes[0] == pu.cu->timdInfo.modes[1]) && (pu.cu->timdInfo.modes[0] > DC_IDX)))
      {
        m_ipaParam.fetchRef2nd = true;
        m_ipaParam.applyFusion = true;
      }
    }
  }
  else if (pu.cu->timdFlag && pu.cu->timdMrg)
  {
    m_ipaParam.applyFusion = false;
    if (pu.cu->timdInfo.modes[0] != INVALID_TIMD_IDX && pu.cu->timdMrgList[pu.cu->timdMrg - 1].isBlended)
    {
      m_ipaParam.fetchRef2nd = true;
      m_ipaParam.applyFusion = true;
    }
    else if (m_ipaParam.fetchRef2nd)
    {
      bool isAngularMode = !(dirMode == PLANAR_IDX || dirMode == DC_IDX);
      const bool isIntSlope = bExtIntraDir ? isIntegerSlopeExt(absAng) : isIntegerSlope(absAng);
      m_ipaParam.applyFusion = isAngularMode && !isIntSlope;
    }
  }
  else
  {
#endif
    m_ipaParam.applyFusion = false;
    if (m_ipaParam.fetchRef2nd)
    {
      bool isAngularMode = !(dirMode == PLANAR_IDX || dirMode == DC_IDX);
      const bool isIntSlope = bExtIntraDir ? isIntegerSlopeExt(absAng) : isIntegerSlope(absAng);
      m_ipaParam.applyFusion = isAngularMode && !isIntSlope;
    }
#if TIMD
  }
#endif
#endif

}


/** Function for deriving the simplified angular intra predictions.
*
* This function derives the prediction samples for the angular mode based on the prediction direction indicated by
* the prediction mode index. The prediction direction is given by the displacement of the bottom row of the block and
* the reference row above the block in the case of vertical prediction or displacement of the rightmost column
* of the block and reference column left from the block in the case of the horizontal prediction. The displacement
* is signalled at 1/32 pixel accuracy. When projection of the predicted pixel falls inbetween reference samples,
* the predicted value for the pixel is linearly interpolated from the reference samples. All reference samples are taken
* from the extended main reference.
*/
//NOTE: Bit-Limit - 25-bit source

void IntraPrediction::xPredIntraAng( const CPelBuf &pSrc, PelBuf &pDst, const ChannelType channelType, const ClpRng& clpRng
#if JVET_AK0118_BF_FOR_INTRA_PRED
, bool applyBf, CodingStructure& cs, int blkQp, const PredictionUnit& pu
#endif
#if JVET_AB0157_INTRA_FUSION
, const CPelBuf& pSrc2nd, int weightMode
#endif
#if TIMD
, const bool bExtIntraDir
#endif
)
{
  int width  = int(pDst.width);
  int height = int(pDst.height);

  const bool isModeVer      = m_ipaParam.isModeVer;
  const int  multiRefIdx    = m_ipaParam.multiRefIndex;
#if JVET_AB0157_INTRA_FUSION
  const int multiRefIdx2nd = multiRefIdx + 1;
#endif
  const int  intraPredAngle = m_ipaParam.intraPredAngle;
  const int  absInvAngle    = m_ipaParam.absInvAngle;

#if JVET_AK0118_BF_FOR_INTRA_PRED
  bool isRefSampleMadSkipBf = false;

  if( applyBf )
  {
    if( multiRefIdx == 0 )
    {
      const ptrdiff_t refSampleStride = pSrc.stride;
      const Pel* refSamplePrt   = pSrc.buf;
      int topLengthLog2   = floorLog2( m_topRefLength  + 1 );
      int leftLengthLog2  = floorLog2( m_leftRefLength + 1 );
      int topLength  = 1 << topLengthLog2;
      int leftLength = 1 << leftLengthLog2;

      int topMad  = calcRefSampleTexture(refSamplePrt +               0, refSampleStride, topLength,          1, topLengthLog2  );
      int leftMad = calcRefSampleTexture(refSamplePrt + refSampleStride, refSampleStride, leftLength,         1, leftLengthLog2 );//Left Still Store by One Line

      int avgMad = ( topMad + leftMad + 1 ) >> 1;

      int refSampleMad = std::min(avgMad >> 4, 15);

      isRefSampleMadSkipBf = refSampleMad > 10 ? true : false;
    }

    if( multiRefIdx != 0 || isRefSampleMadSkipBf )
    {
      applyBf = false;
    }
  }
#endif

#if TIMD || INTRA_EXT_TAP
  constexpr size_t main = MAX_CU_SIZE << 3;
#else
  constexpr size_t main = 2 * MAX_CU_SIZE;
#endif
#if INTRA_EXT_TAP
  constexpr size_t extra = 7;
#else
  constexpr size_t extra = 3;
#endif
 #if JVET_AB0157_INTRA_FUSION
  weightMode = m_ipaParam.applyFusion ? weightMode : 4;

  bool bRefL1Only = weightMode == 0;
  bool bRefL0Only = weightMode == 4;
  //printf("weight mode:%d\n", weightMode);
  Pel* refMain = 0;
  Pel* refSide = 0;
#else
  Pel *refMain;
  Pel *refSide;
#endif
  Pel refAbove[main + extra + 33 * MAX_REF_LINE_IDX];
  Pel refLeft[main + extra + 33 * MAX_REF_LINE_IDX];
#if JVET_AB0157_INTRA_FUSION
  if( !bRefL1Only)
  {
#endif
  // initializing for safeguard.
  ::memset(refAbove, 0, sizeof(refAbove));
  ::memset(refLeft, 0, sizeof(refLeft));
#if JVET_AB0157_INTRA_FUSION
  }

  Pel *refMain2nd = 0;
  Pel *refSide2nd = 0;
  Pel  refAbove2nd[main + extra + 5 + 33 * (MAX_REF_LINE_IDX + 1)];
  Pel  refLeft2nd[main + extra + 5 + 33 * (MAX_REF_LINE_IDX + 1)];
#endif

  // Initialize the Main and Left reference array.
  if (intraPredAngle < 0)
  {
#if INTRA_EXT_TAP
    // x, y range increase by 1 (right extend)
    const Pel *src = pSrc.buf;
    Pel *dst = refAbove + height + 2;
    ::memcpy(dst, src, sizeof(Pel) * (width + 3 + multiRefIdx + 1));

    src = pSrc.buf + pSrc.stride;
    dst = refLeft + width + 2;
    ::memcpy(dst, src, sizeof(Pel) * (height + 3 + multiRefIdx + 1));

    refMain = isModeVer ? refAbove + height + 2 : refLeft + width + 2;
    refSide = isModeVer ? refLeft + width + 2: refAbove + height + 2;

    // Extend the Main reference to the left.
    int sizeSide = isModeVer ? height : width;
#if INTRA_OBMC
    if (m_refSampleForOBMC && (m_intraOBMCNeighState == INTRA_OBMC_ONLY_LEFT_AVAIL && intraPredAngle == -32))
    {
      for (int k = 1; k <= width + 2; k++)
      {
        int val = m_refSampleForOBMCBufFiltered[k];
        refMain[k] = (Pel)ClipPel(val, clpRng);
      }
    }
#endif
    // left extend by 1
    for (int k = -(sizeSide + 2); k <= -1; k++)
    {
#if INTRA_OBMC
      if (m_refSampleForOBMC && !(m_intraOBMCNeighState == INTRA_OBMC_ONLY_LEFT_AVAIL && intraPredAngle == -32))
      {
        if ((m_intraOBMCNeighState == INTRA_OBMC_ONLY_ABOVE_AVAIL && isModeVer == true) || (m_intraOBMCNeighState == INTRA_OBMC_ONLY_LEFT_AVAIL && isModeVer == false))
        {
          int val = m_refSampleForOBMCBufFiltered[abs(k)];
          refMain[k] = (Pel)ClipPel(val, clpRng);
        }
        continue;
      }
#endif
      int frac32precision = (-k * absInvAngle + 8) >> 4;
      int intpel = frac32precision >> 5;
      int fracpel = frac32precision & 31;
      //std::cout << " fracPel: " << fracpel << std::endl;
      int left_minus1 = refSide[Clip3(0, sizeSide + 2 + multiRefIdx, intpel - 1)];
      int left        = refSide[Clip3(0, sizeSide + 2 + multiRefIdx, intpel)];
      int right       = refSide[Clip3(0, sizeSide + 2 + multiRefIdx, intpel + 1)];
      int right_plus1 = refSide[Clip3(0, sizeSide + 2 + multiRefIdx, intpel + 2)];

      const TFilterCoeff* f = InterpolationFilter::getWeak4TapFilterTable(fracpel);
      int val = ((int)f[0] * left_minus1 + (int)f[1] * left + (int)f[2] * right + f[3] * (int)right_plus1 + 32) >> 6;
      refMain[k] = (Pel)ClipPel(val, clpRng);
    }
#else
    for (int x = 0; x <= width + 1 + multiRefIdx; x++)
    {
      refAbove[x + height] = pSrc.at(x, 0);
    }
    for (int y = 0; y <= height + 1 + multiRefIdx; y++)
    {
      refLeft[y + width] = pSrc.at(y, 1);
    }
    refMain = isModeVer ? refAbove + height : refLeft + width;
    refSide = isModeVer ? refLeft + width : refAbove + height;

    // Extend the Main reference to the left.
    int sizeSide = isModeVer ? height : width;
    for (int k = -sizeSide; k <= -1; k++)
    {
      refMain[k] = refSide[std::min((-k * absInvAngle + 256) >> 9, sizeSide)];
    }
#endif
  }
  else
  {
#if INTRA_EXT_TAP
    const Pel *src = pSrc.buf;
    Pel *dst = refAbove + 2;
    ::memcpy(dst, src, sizeof(Pel) * (m_topRefLength + multiRefIdx + 2));

    src = pSrc.buf + pSrc.stride;
    dst = refLeft + 2;
    ::memcpy(dst, src, sizeof(Pel) * (m_leftRefLength + multiRefIdx + 2));

    // left extended by 1
    refAbove[1] = refAbove[2];
    refLeft[1] = refLeft[2];
    refAbove[0] = refAbove[1];
    refLeft[0] = refLeft[1];

    refMain = isModeVer ? refAbove + 2 : refLeft + 2;
    refSide = isModeVer ? refLeft + 2 : refAbove + 2;

    // Extend main reference to right using replication
    const int log2Ratio = floorLog2(width) - floorLog2(height);
    const int s = std::max<int>(0, isModeVer ? log2Ratio : -log2Ratio);
#if TIMD
    const int maxIndex  = (multiRefIdx << s) + 6;
#else
    const int maxIndex = (multiRefIdx << s) + 2;
#endif
    const int refLength = isModeVer ? m_topRefLength : m_leftRefLength;
    const Pel val = refMain[refLength + multiRefIdx];
    // right extended by 1 (z range)
    for (int z = 1; z <= (maxIndex + 2); z++)
    {
      refMain[refLength + multiRefIdx + z] = val;
    }
#else
    for (int x = 0; x <= m_topRefLength + multiRefIdx; x++)
    {
      refAbove[x] = pSrc.at(x, 0);
    }
    for (int y = 0; y <= m_leftRefLength + multiRefIdx; y++)
    {
      refLeft[y] = pSrc.at(y, 1);
    }

    refMain = isModeVer ? refAbove : refLeft;
    refSide = isModeVer ? refLeft : refAbove;

    // Extend main reference to right using replication
    const int log2Ratio = floorLog2(width) - floorLog2(height);
    const int s         = std::max<int>(0, isModeVer ? log2Ratio : -log2Ratio);
#if TIMD
    const int maxIndex  = (multiRefIdx << s) + 6;
#else
    const int maxIndex = (multiRefIdx << s) + 2;
#endif
    const int refLength = isModeVer ? m_topRefLength : m_leftRefLength;
    const Pel val       = refMain[refLength + multiRefIdx];
    for (int z = 1; z <= maxIndex; z++)
    {
      refMain[refLength + multiRefIdx + z] = val;
    }
#endif
  }
#if JVET_AB0157_INTRA_FUSION
  if (!bRefL0Only)
  {
    // initializing for safeguard.
    ::memset(refAbove2nd, 0, sizeof(refAbove2nd));
    ::memset(refLeft2nd, 0, sizeof(refAbove2nd));
    // Initialize the Main and Left reference array.
    if (intraPredAngle < 0)
    {
#if INTRA_EXT_TAP
      const Pel* src = pSrc2nd.buf;
      Pel*       dst = refAbove2nd + height + 3;
      ::memcpy(dst, src, sizeof(Pel) * (m_topRefLength + 2 + multiRefIdx2nd));

      src = pSrc2nd.buf + pSrc2nd.stride;
      dst = refLeft2nd + width + 3;
      ::memcpy(dst, src, sizeof(Pel) * (m_leftRefLength + 2 + multiRefIdx2nd));

      refMain2nd = isModeVer ? refAbove2nd + height + 3 : refLeft2nd + width + 3;
      refSide2nd = isModeVer ? refLeft2nd + width + 3 : refAbove2nd + height + 3;
#else
      // x, y range increase by 1 (right extend)
      const Pel* src = pSrc2nd.buf;
      Pel*       dst = refAbove2nd + height + 2;
      ::memcpy(dst, src, sizeof(Pel) * (m_topRefLength + 1 + multiRefIdx2nd));

      src = pSrc2nd.buf + pSrc2nd.stride;
      dst = refLeft2nd + width + 2;
      ::memcpy(dst, src, sizeof(Pel) * (m_leftRefLength + 1 + multiRefIdx2nd));

      refMain2nd = isModeVer ? refAbove2nd + height + 2 : refLeft2nd + width + 2;
      refSide2nd = isModeVer ? refLeft2nd + width + 2 : refAbove2nd + height + 2;
#endif

      // Extend the Main reference to the left.
      int sizeSide      = isModeVer ? height : width;
      int sizeSideRange = isModeVer ? m_leftRefLength + multiRefIdx2nd : m_topRefLength + multiRefIdx2nd;
#if INTRA_EXT_TAP
      for (int k = -(sizeSide + 3); k <= -1; k++)
#else
      // left extend by 1
      for (int k = -(sizeSide + 2); k <= -1; k++)
#endif
      {
        int frac32precision = (-k * absInvAngle + 8) >> 4;
        int intpel          = frac32precision >> 5;
        int fracpel         = frac32precision & 31;

        // std::cout << " fracPel: " << fracpel << std::endl;
        int left  = refSide2nd[Clip3(0, sizeSideRange, intpel)];
        int right = refSide2nd[Clip3(0, sizeSideRange, intpel + 1)];
#if JVET_AJ0057_HL_INTRA_METHOD_CONTROL
        if (pu.cu->cs->sps->getDisableRefFilter())
        {
          refMain2nd[k] = (Pel) (fracpel > 15 ? right : left);
        }
        else
        {
#endif
          int                 leftMinus1 = refSide2nd[Clip3(0, sizeSideRange, intpel - 1)];
          int                 rightPlus1 = refSide2nd[Clip3(0, sizeSideRange, intpel + 2)];
          const TFilterCoeff* f          = InterpolationFilter::getWeak4TapFilterTable(fracpel);
          int                 val =
            ((int) f[0] * leftMinus1 + (int) f[1] * left + (int) f[2] * right + f[3] * (int) rightPlus1 + 32) >> 6;
          refMain2nd[k] = (Pel) ClipPel(val, clpRng);
#if JVET_AJ0057_HL_INTRA_METHOD_CONTROL
        }
#endif
      }
    }
    else
    {
#if INTRA_EXT_TAP
      const Pel* src = pSrc2nd.buf;
      Pel*       dst = refAbove2nd + 2;
      ::memcpy(dst, src, sizeof(Pel) * (m_topRefLength + multiRefIdx2nd + 2));

      src = pSrc2nd.buf + pSrc2nd.stride;
      dst = refLeft2nd + 2;
      ::memcpy(dst, src, sizeof(Pel) * (m_leftRefLength + multiRefIdx2nd + 2));

      refAbove2nd[1] = refAbove2nd[2];
      refAbove2nd[0] = refAbove2nd[1];
      refLeft2nd[1]  = refLeft2nd[2];
      refLeft2nd[0]  = refLeft2nd[1];
      refMain2nd     = isModeVer ? refAbove2nd + 2 : refLeft2nd + 2;
      refSide2nd     = isModeVer ? refLeft2nd + 2 : refAbove2nd + 2;

      const int log2Ratio = floorLog2(width) - floorLog2(height);
      const int s         = std::max<int>(0, isModeVer ? log2Ratio : -log2Ratio);

#if TIMD
      const int maxIndex = (multiRefIdx2nd << s) + 6 + 4;
#else
      const int maxIndex = (multiRefIdx2nd << s) + 2;
#endif
      const int refLength = isModeVer ? m_topRefLength : m_leftRefLength;
      const Pel val       = refMain2nd[refLength + multiRefIdx2nd];
      for (int z = 1; z <= (maxIndex + 2); z++)
      {
        refMain2nd[refLength + multiRefIdx2nd + z] = val;
      }
#else
      const Pel* src = pSrc2nd.buf;
      Pel*       dst = refAbove2nd + 1;
      ::memcpy(dst, src, sizeof(Pel) * (m_topRefLength + multiRefIdx2nd + 1));

      src = pSrc2nd.buf + pSrc2nd.stride;
      dst = refLeft2nd + 1;
      ::memcpy(dst, src, sizeof(Pel) * (m_leftRefLength + multiRefIdx2nd + 1));

      // left extended by 1
      refAbove2nd[0] = refAbove2nd[1];
      refLeft2nd[0]  = refLeft2nd[1];
      refMain2nd     = bIsModeVer ? refAbove2nd + 1 : refLeft2nd + 1;
      refSide2nd     = bIsModeVer ? refLeft2nd + 1 : refAbove2nd + 1;

      const int log2Ratio = floorLog2(width) - floorLog2(height);
      const int s         = std::max<int>(0, bIsModeVer ? log2Ratio : -log2Ratio);

      // Extend main reference to right using replication
#if TIMD
      const int maxIndex = (multiRefIdx2nd << s) + 6 + 4;
#else
      const int maxIndex = (multiRefIdx2nd << s) + 2;
#endif
      const int refLength = bIsModeVer ? m_topRefLength : m_leftRefLength;
      const Pel val       = refMain2nd[refLength + multiRefIdx2nd];
      // right extended by 1 (z range)
      for (int z = 1; z <= (maxIndex + 1); z++)
      {
        refMain2nd[refLength + multiRefIdx2nd + z] = val;
      }
#endif
    }

    refMain2nd += multiRefIdx2nd;
    refSide2nd += multiRefIdx2nd;
  }

#endif
  // swap width/height if we are doing a horizontal mode:
  if (!isModeVer)
  {
    std::swap(width, height);
  }
  Pel       tempArray[MAX_CU_SIZE * MAX_CU_SIZE];
  const ptrdiff_t dstStride = isModeVer ? pDst.stride : width;
  Pel *     pDstBuf   = isModeVer ? pDst.buf : tempArray;

  // compensate for line offset in reference line buffers
  refMain += multiRefIdx;
  refSide += multiRefIdx;

  Pel *pDsty = pDstBuf;

  if( intraPredAngle == 0 )  // pure vertical or pure horizontal
  {
    for( int y = 0; y < height; y++ )
    {
      memcpy(pDsty, refMain + 1, width * sizeof(Pel));

      if (m_ipaParam.applyPDPC)
      {
        const int scale   = (floorLog2(width) + floorLog2(height) - 2) >> 2;
        const Pel topLeft = refMain[0];
        const Pel left    = refSide[1 + y];
        for (int x = 0; x < std::min(3 << scale, width); x++)
        {
          const int wL  = 32 >> (2 * x >> scale);
          const Pel val = pDsty[x];
          pDsty[x]      = ClipPel(val + ((wL * (left - topLeft) + 32) >> 6), clpRng);
        }
      }

      pDsty += dstStride;
    }
  }
  else
  {
#if TIMD
    const bool bIntSlope = bExtIntraDir ? isIntegerSlopeExt(abs(intraPredAngle)) : isIntegerSlope(abs(intraPredAngle));
#else
    const bool bIntSlope = isIntegerSlope(abs(intraPredAngle));
#endif
    if (!bIntSlope)
    {
      if(isLuma(channelType))
      {
        const bool useCubicFilter = !m_ipaParam.interpolationFlag;
#if INTRA_EXT_TAP
        const int  log2Size       = (floorLog2(width) + floorLog2(height)) >> 1;
        const int  diffH          = abs(intraPredAngle - (bExtIntraDir ? EXT_HOR_IDX : HOR_IDX));
        const int  diffV          = abs(intraPredAngle - (bExtIntraDir ? EXT_VER_IDX : VER_IDX));
        const int  diff           = std::min(diffH, diffV);
        const bool isDiag         = diff > (bExtIntraDir ? log2Size : log2Size / 2);
        const bool isSmall        = log2Size < (bExtIntraDir ? 6 : 4);
#if TIMD
        const bool use8TapFilter = useCubicFilter && ( bExtIntraDir || ( isDiag && isSmall ) );
#else
        const bool use8TapFilter  = useCubicFilter && isDiag && isSmall;
#endif
#endif

#if INTRA_EXT_TAP
        if (use8TapFilter)
        {
#if JVET_AB0157_INTRA_FUSION
          if (weightMode == 4)
          {
#endif
            m_predIntraAngLuma8Tap(pDsty, dstStride, refMain, width, height, intraPredAngle, bExtIntraDir, multiRefIdx,
                                   clpRng);
#if JVET_AB0157_INTRA_FUSION
          }
          else if (weightMode == 0) {
            m_predIntraAngLuma8Tap(pDsty, dstStride, refMain2nd, width, height, intraPredAngle, bExtIntraDir, multiRefIdx2nd,
                                   clpRng);
          }else{
            std::vector<Pel> dst2;
            dst2.resize(width*height);
            Pel*pDsty2=dst2.data();
            int  w0     = weightMode, w1;
            w1          = 4 - weightMode;
            m_predIntraAngLuma8Tap(pDsty, dstStride, refMain, width, height, intraPredAngle, bExtIntraDir, multiRefIdx,
                                   clpRng);

            m_predIntraAngLuma8Tap(pDsty2, width, refMain2nd, width, height, intraPredAngle, bExtIntraDir, multiRefIdx2nd,
                                   clpRng);
            pDsty = pDstBuf;
            pDsty2 = dst2.data();
            for(int y = 0; y < height;++y){
              for(int x = 0; x < width; ++x){
                pDsty[x] = ClipPel((pDsty[x] * w0 + pDsty2[x] * w1) >> 2, clpRng);
              }
              pDsty += dstStride;
              pDsty2 += width;
            }
          }
#endif
        }
        else
#endif
        {
#if JVET_AB0157_INTRA_FUSION
          if (weightMode == 4)
          {
#endif
          m_predIntraAngLuma(pDsty, dstStride,
                             refMain,
                             width, height,
                             useCubicFilter,
#if TIMD
                             intraPredAngle, bExtIntraDir,
#else
                             intraPredAngle, 0,
#endif
                             multiRefIdx, clpRng);
#if JVET_AB0157_INTRA_FUSION
          }
          else if (weightMode == 0)
          {
            m_predIntraAngLuma(pDsty, dstStride, refMain2nd, width, height, useCubicFilter, 
              
              
 #if TIMD
                             intraPredAngle, bExtIntraDir,
#else
                             intraPredAngle, 0,
#endif
                               multiRefIdx2nd,
                                   clpRng);
          }
          else
          {
            std::vector<Pel> dst2;
            dst2.resize(width * height);
            Pel* pDsty2 = dst2.data();
            int  w0     = weightMode, w1;
            w1          = 4 - weightMode;
            m_predIntraAngLuma(pDsty, dstStride, refMain, width, height, useCubicFilter,
#if TIMD
                               intraPredAngle, bExtIntraDir,
#else
                               intraPredAngle, 0,
#endif
                               multiRefIdx,
                                   clpRng);

            m_predIntraAngLuma(pDsty2, width, refMain2nd, width, height, useCubicFilter,
#if TIMD
                             intraPredAngle, bExtIntraDir,
#else
                             intraPredAngle, 0,
#endif
                                   multiRefIdx2nd, clpRng);
            pDsty  = pDstBuf;
            pDsty2 = dst2.data();
            for (int y = 0; y < height; ++y)
            {
              for (int x = 0; x < width; ++x)
              {
                pDsty[x] = ClipPel((pDsty[x] * w0 + pDsty2[x] * w1) >> 2, clpRng);
              }
              pDsty += dstStride;
              pDsty2 += width;
            }
          }
#endif
        }
      }
      else
      {
        for (int y = 0, deltaPos = intraPredAngle * (1 + multiRefIdx); y < height; y++, deltaPos += intraPredAngle, pDsty += dstStride)
        {
#if TIMD
          const int deltaInt   = bExtIntraDir ? deltaPos >> 6 : deltaPos >> 5;
          const int deltaFract = bExtIntraDir ? deltaPos & 63 : deltaPos & 31;
#else
          const int deltaInt   = deltaPos >> 5;
          const int deltaFract = deltaPos & 31;
#endif
          // Do linear filtering
          for (int x = 0; x < width; x++)
          {
            Pel *p = refMain + deltaInt + x + 1;

            pDsty[x] = p[0] + ((deltaFract * (p[1] - p[0]) + 16) >> 5);
          }
        }
      }
    }
    else
    {
      // Just copy the integer samples
      for (int y = 0, deltaPos = intraPredAngle * (1 + multiRefIdx); y < height; y++, deltaPos += intraPredAngle, pDsty += dstStride)
      {
#if TIMD
        const int deltaInt   = bExtIntraDir ? deltaPos >> 6 : deltaPos >> 5;
#else
        const int deltaInt   = deltaPos >> 5;
#endif

        memcpy(pDsty, refMain + deltaInt + 1, width * sizeof(Pel));
      }
    }

    pDsty = pDstBuf;
#if GRAD_PDPC
#if JVET_AB0157_INTRA_FUSION
    if (m_ipaParam.applyPDPC && m_ipaParam.useGradPDPC && !bRefL1Only)
#else
    if (m_ipaParam.applyPDPC && m_ipaParam.useGradPDPC)
#endif
    {
      // @TODO: Add special case if bIntSlope is true, as that implies deltaFract will always be 0
      for (int y = 0, deltaPos = intraPredAngle * (1 + multiRefIdx); y < height; y++, deltaPos += intraPredAngle, pDsty += dstStride)
      {
#if TIMD
        const int deltaInt   = bExtIntraDir ? deltaPos >> 6 : deltaPos >> 5;
        const int deltaFract = bExtIntraDir ? deltaPos & 63 : deltaPos & 31;
#else
        const int deltaInt   = deltaPos >> 5;
        const int deltaFract = deltaPos & 31;
#endif
        const int scale = m_ipaParam.angularScale;
        const Pel left = refSide[1 + y];
#if TIMD
        int gradOffset = 16;
        int gradShift = 5;
        if (bExtIntraDir)
        {
          gradOffset = 32;
          gradShift = 6;
        }
        const Pel topLeft = refMain[deltaInt] + ((deltaFract * (refMain[deltaInt + 1] - refMain[deltaInt]) + gradOffset) >> gradShift);
#else
        const Pel topLeft = refMain[deltaInt] + ((deltaFract * (refMain[deltaInt + 1] - refMain[deltaInt]) + 16) >> 5);
#endif

        for (int x = 0; x < std::min(3 << scale, width); x++)
        {
          int wL = 32 >> (2 * x >> scale);
          const Pel val = pDsty[x];
          pDsty[x] = ClipPel(val + ((wL * (left - topLeft) + 32) >> 6), clpRng);
        }
      }
    }
    else
#endif
#if JVET_AB0157_INTRA_FUSION
      if (m_ipaParam.applyPDPC && !bRefL1Only)
#else
    if (m_ipaParam.applyPDPC)
#endif
    {
      for (int y = 0, deltaPos = intraPredAngle * (1 + multiRefIdx); y<height; y++, deltaPos += intraPredAngle, pDsty += dstStride)
      {
        const int scale       = m_ipaParam.angularScale;
        int       invAngleSum = 256;

        for (int x = 0; x < std::min(3 << scale, width); x++)
        {
          invAngleSum += absInvAngle;

          int wL   = 32 >> (2 * x >> scale);
          Pel left = refSide[y + (invAngleSum >> 9) + 1];
          pDsty[x] = pDsty[x] + ((wL * (left - pDsty[x]) + 32) >> 6);
        }
      }
    }
  }

  // Flip the block if this is the horizontal mode
  if (!isModeVer)
  {
    for( int y = 0; y < height; y++ )
    {
      for( int x = 0; x < width; x++ )
      {
        pDst.at( y, x ) = pDstBuf[x];
      }
      pDstBuf += dstStride;
    }
  }

#if JVET_AK0118_BF_FOR_INTRA_PRED
  if( applyBf )
  {
    int blkWidth   = pDst.width;
    int blkHeight  = pDst.height;
    bilateralFilterPredDiamond5x5Clip(cs, channelType, pDst, blkWidth, blkHeight, blkQp, clpRng, true, *pu.cu );
  }
#endif
}

void IntraPrediction::xPredIntraAngLumaCore(Pel *dst, ptrdiff_t dstStride,
                                            const Pel *ref,
                                            SizeType width, SizeType height,
                                            const bool useCubicFilter,
                                            const int intraPredAngle, const bool bExtIntraDir,
                                            const int multiRefIdx, const ClpRng& clpRng)
{
#if INTRA_EXT_TAP
  const int offset = 128;
  const int shift = 8;
#else
  int offset = 32;
  int shift = 6;
#if TIMD
#if !IF_12TAP
  if (bExtIntraDir)
#endif
  {
    offset = 128;
    shift = 8;
  }
#endif
#endif
  for (int y = 0, deltaPos = intraPredAngle * (1 + multiRefIdx); y < height; y++, deltaPos += intraPredAngle, dst += dstStride)
  {
#if TIMD
    const int deltaInt   = bExtIntraDir ? deltaPos >> 6 : deltaPos >> 5;
    const int deltaFract = bExtIntraDir ? deltaPos & 63 : deltaPos & 31;
#else
    const int deltaInt   = deltaPos >> 5;
    const int deltaFract = deltaPos & 31;
#endif

#if INTRA_EXT_TAP
    const TFilterCoeff intraSmoothingFilter[6]     = { TFilterCoeff(0),                        TFilterCoeff(64 - (deltaFract << 1)),
                                                       TFilterCoeff(128 - (deltaFract << 1)),  TFilterCoeff(64 + (deltaFract << 1)),
                                                       TFilterCoeff(deltaFract << 1),          TFilterCoeff(0) };

    const TFilterCoeff intraSmoothingFilter2[6]    = { TFilterCoeff(16 - (deltaFract >> 1)),   TFilterCoeff(64 - 3*(deltaFract >> 1)),
                                                       TFilterCoeff(96 - (deltaFract)),        TFilterCoeff(64 + (deltaFract)),
                                                       TFilterCoeff(16 + 3*(deltaFract >> 1)), TFilterCoeff((deltaFract >> 1)) };
#if TIMD
    const TFilterCoeff intraSmoothingFilterExt[6]  = { TFilterCoeff(0),                        TFilterCoeff(64 - (deltaFract)),
                                                       TFilterCoeff(128 - (deltaFract)),       TFilterCoeff(64 + (deltaFract)),
                                                       TFilterCoeff(deltaFract),               TFilterCoeff(0) };

    const TFilterCoeff intraSmoothingFilter2Ext[6] = { TFilterCoeff(16 - (deltaFract >> 2)),   TFilterCoeff(64 - 3*(deltaFract >> 2)),
                                                       TFilterCoeff(96 - (deltaFract >> 1)),   TFilterCoeff(64 + (deltaFract >> 1)),
                                                       TFilterCoeff(16 + 3*(deltaFract >> 2)), TFilterCoeff((deltaFract >> 2)) };

    const TFilterCoeff* const f = (useCubicFilter) ? (bExtIntraDir ? InterpolationFilter::getIntraLumaFilterTableExt(deltaFract)
                                                                   : InterpolationFilter::getIntraLumaFilterTable(deltaFract))
                                                   : (width >= 32 && height >= 32) ? (bExtIntraDir ? intraSmoothingFilter2Ext : intraSmoothingFilter2)
                                                                                   : (bExtIntraDir ? intraSmoothingFilterExt  : intraSmoothingFilter);
#else
    const TFilterCoeff* const f = (useCubicFilter) ? InterpolationFilter::getIntraLumaFilterTable(deltaFract)
                                                   : (width >= 32 && height >= 32) ? intraSmoothingFilter2 : intraSmoothingFilter;
#endif
#else
#if IF_12TAP
    const TFilterCoeff        intraSmoothingFilter[4] = { TFilterCoeff(64 - (deltaFract << 1)), TFilterCoeff(128 - (deltaFract << 1)),
                                                          TFilterCoeff(64 + (deltaFract << 1)), TFilterCoeff(deltaFract << 1) };
#else
    const TFilterCoeff        intraSmoothingFilter[4] = { TFilterCoeff(16 - (deltaFract >> 1)), TFilterCoeff(32 - (deltaFract >> 1)),
                                                          TFilterCoeff(16 + (deltaFract >> 1)), TFilterCoeff(deltaFract >> 1) };
#endif
#if TIMD
    const TFilterCoeff* const f                       = (useCubicFilter) ? (bExtIntraDir ? InterpolationFilter::getExtIntraCubicFilter(deltaFract)
                                                                                         : InterpolationFilter::getChromaFilterTable(deltaFract))
                                                                         : (bExtIntraDir ? InterpolationFilter::getExtIntraGaussFilter(deltaFract)
                                                                                         : intraSmoothingFilter);
#else
    const TFilterCoeff* const f                       = (useCubicFilter) ? InterpolationFilter::getChromaFilterTable(deltaFract)
                                                                         : intraSmoothingFilter;
#endif
#endif

    for (int x = 0; x < width; x++)
    {
#if INTRA_EXT_TAP
      const Pel *p = ref + deltaInt + x - 1;
      // Note val is an int, not Pel.
      // Intermediate result may be larger than can be stored in an i16.
      const int val = (f[0] * p[0] + f[1] * p[1]
                     + f[2] * p[2] + f[3] * p[3]
                     + f[4] * p[4] + f[5] * p[5]
                     + offset) >> shift;
#else
      const Pel *p = ref + deltaInt + x;
      const Pel val = (f[0] * p[0] + f[1] * p[1]
                     + f[2] * p[2] + f[3] * p[3]
                     + offset) >> shift;
#endif
      dst[x] = ClipPel(val, clpRng);   // always clip even though not always needed
    }
  }
}

#if INTRA_EXT_TAP
void IntraPrediction::xPredIntraAngLuma8TapCore(Pel *dst, ptrdiff_t dstStride,
                                                const Pel *ref,
                                                SizeType width, SizeType height,
                                                const int intraPredAngle, const bool bExtIntraDir,
                                                const int multiRefIdx, const ClpRng& clpRng)
{
  const int      offset = 128;
  const int      shift  = 8;

  for (int y = 0, deltaPos = intraPredAngle * (1 + multiRefIdx); y < height; y++, deltaPos += intraPredAngle, dst += dstStride)
  {
#if TIMD
    const int deltaInt   = bExtIntraDir ? deltaPos >> 6 : deltaPos >> 5;
    const int deltaFract = bExtIntraDir ? deltaPos & 63 : deltaPos & 31;
#else
    const int deltaInt   = deltaPos >> 5;
    const int deltaFract = deltaPos & 31;
#endif

    const TFilterCoeff* const f = bExtIntraDir ? InterpolationFilter::getExtIntra8tapCubicFilter(deltaFract)
                                               : InterpolationFilter::getIntra8tapCubicFilter(deltaFract);

    for (int x = 0; x < width; x++)
    {
      const Pel *p = ref + deltaInt + x - 2;
      // Note val is an int, not Pel.
      // Intermediate result may be larger than can be stored in an i16.
      const int val = (f[0] * p[0] + f[1] * p[1]
                     + f[2] * p[2] + f[3] * p[3]
                     + f[4] * p[4] + f[5] * p[5]
                     + f[6] * p[6] + f[7] * p[7]
                     + offset) >> shift;
      dst[x] = ClipPel(val, clpRng);   // always clip even though not always needed
    }
  }
}
#endif

void IntraPrediction::xPredIntraBDPCM(const CPelBuf &pSrc, PelBuf &pDst, const BdpcmMode dirMode, const ClpRng &clpRng)
{
  const int wdt = pDst.width;
  const int hgt = pDst.height;

  const ptrdiff_t strideP = pDst.stride;
  const ptrdiff_t strideS = pSrc.stride;

  CHECK(dirMode != BdpcmMode::HOR && dirMode != BdpcmMode::VER, "Incorrect BDPCM mode parameter.");

  Pel* pred = &pDst.buf[0];
  if (dirMode == BdpcmMode::HOR)
  {
    Pel  val;
    for( int y = 0; y < hgt; y++ )
    {
      val = pSrc.buf[(y + 1) + strideS];
      for( int x = 0; x < wdt; x++ )
      {
        pred[x] = val;
      }
      pred += strideP;
    }
  }
  else
  {
    for( int y = 0; y < hgt; y++ )
    {
      for( int x = 0; x < wdt; x++ )
      {
        pred[x] = pSrc.buf[x + 1];
      }
      pred += strideP;
    }
  }
}

void IntraPrediction::geneWeightedPred(PelBuf &pred, const PredictionUnit &pu, const Pel *srcBuf
#if CIIP_EXTENSION
  , ChannelType chType
#endif
)
{
  const int width  = pred.width;
  const int height = pred.height;
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  CHECK(width == 2, "Width of 2 is not supported");
#endif

  const ptrdiff_t srcStride = width;
  const ptrdiff_t dstStride = pred.stride;

  Pel *dstBuf = pred.buf;

  const Position posBL = pu.Y().bottomLeft();
  const Position posTR = pu.Y().topRight();

  const PredictionUnit *neigh0 = pu.cs->getPURestricted(posBL.offset(-1, 0), pu, ChannelType::LUMA);
  const PredictionUnit *neigh1 = pu.cs->getPURestricted(posTR.offset(0, -1), pu, ChannelType::LUMA);

  const bool isNeigh0Intra = neigh0 != nullptr && (CU::isIntra(*neigh0->cu));
  const bool isNeigh1Intra = neigh1 != nullptr && (CU::isIntra(*neigh1->cu));
#if CIIP_EXTENSION
  if (!pu.ciipPDPC)
  {
#endif
    const int wIntra = 1 + (isNeigh0Intra ? 1 : 0) + (isNeigh1Intra ? 1 : 0);
#if CIIP_EXTENSION && TIMD
#if JVET_AG0135_AFFINE_CIIP
    if (!pu.ciipAffine)
    {
#endif
      int dirMode = PU::getFinalIntraMode(pu, chType);
      if (dirMode == PLANAR_IDX || dirMode == DC_IDX || width < 4 || height < 4)
      {
        for (int y = 0; y < height; y++)
        {
          for (int x = 0; x < width; x++)
          {
            dstBuf[y * dstStride + x] += (wIntra * (srcBuf[y * srcStride + x] - dstBuf[y * dstStride + x]) + 2) >> 2;
          }
        }
      }
      else if (dirMode < DIA_IDX)
      {
        int interval = (width >> 2);
        for (int y = 0; y < height; y++)
        {
          for (int x = 0; x < width; x++)
          {
            if (x < interval)
            {
              dstBuf[y * dstStride + x] += (6 * (srcBuf[y * srcStride + x] - dstBuf[y * dstStride + x]) + 4) >> 3;
            }
            else if (x >= interval && x < (2 * interval))
            {
              dstBuf[y * dstStride + x] += (5 * (srcBuf[y * srcStride + x] - dstBuf[y * dstStride + x]) + 4) >> 3;
            }
            else if (x >= (interval * 2) && x < (3 * interval))
            {
              dstBuf[y * dstStride + x] += (3 * (srcBuf[y * srcStride + x] - dstBuf[y * dstStride + x]) + 4) >> 3;
            }
            else
            {
              dstBuf[y * dstStride + x] += (2 * (srcBuf[y * srcStride + x] - dstBuf[y * dstStride + x]) + 4) >> 3;
            }
          }
        }
      }
      else
      {
        int interval = (height >> 2);
        for (int y = 0; y < height; y++)
        {
          for (int x = 0; x < width; x++)
          {
            if (y < interval)
            {
              dstBuf[y * dstStride + x] += (6 * (srcBuf[y * srcStride + x] - dstBuf[y * dstStride + x]) + 4) >> 3;
            }
            else if (y >= interval && y < (2 * interval))
            {
              dstBuf[y * dstStride + x] += (5 * (srcBuf[y * srcStride + x] - dstBuf[y * dstStride + x]) + 4) >> 3;
            }
            else if (y >= (interval * 2) && y < (3 * interval))
            {
              dstBuf[y * dstStride + x] += (3 * (srcBuf[y * srcStride + x] - dstBuf[y * dstStride + x]) + 4) >> 3;
            }
            else
            {
              dstBuf[y * dstStride + x] += (2 * (srcBuf[y * srcStride + x] - dstBuf[y * dstStride + x]) + 4) >> 3;
            }
          }
        }
      }
#if JVET_AG0135_AFFINE_CIIP
    }
    else
    {
      for (int y = 0; y < height; y++)
      {
        for (int x = 0; x < width; x++)
        {
          dstBuf[y * dstStride + x] += (wIntra * (srcBuf[y * srcStride + x] - dstBuf[y * dstStride + x]) + 2) >> 2;
        }
      }
    }
#endif
#else
    for (int y = 0; y < height; y++)
    {
      for (int x = 0; x < width; x++)
      {
        dstBuf[y * dstStride + x] += (wIntra * (srcBuf[y * srcStride + x] - dstBuf[y * dstStride + x]) + 2) >> 2;
      }
    }
#endif
#if CIIP_EXTENSION
  }
  else
  {
  
    const int  channelBitDepth = pu.cu->cs->sps->getBitDepth(chType);
    const int scale = ((floorLog2(width) - 2 + floorLog2(height) - 2 + 2) >> 2);
    for (int y = 0; y < height; y++)
    {
      const int wT = 32 >> std::min(31, ((y << 1) >> scale));
      for (int x = 0; x < width; x++)
      {
        const int wL = 32 >> std::min(31, ((x << 1) >> scale));
        dstBuf[y * dstStride + x] = ClipBD((((int( srcBuf[y * srcStride + x] ) << 6 ) + ( 64 - wT - wL ) * dstBuf[y * dstStride + x] + 32) >> 6), channelBitDepth);
      }
    }
  }
#endif
}

void IntraPrediction::switchBuffer(const PredictionUnit &pu, ComponentID compID, PelBuf srcBuff, Pel *dst)
{
  Pel *src = srcBuff.bufAt(0, 0);

  int compWidth = compID == COMPONENT_Y ? pu.Y().width : pu.Cb().width;
  int compHeight = compID == COMPONENT_Y ? pu.Y().height : pu.Cb().height;

  for (int i = 0; i < compHeight; i++)
  {
    std::copy_n(src, compWidth, dst);
    src += srcBuff.stride;
    dst += compWidth;
  }
}

#if JVET_AC0112_IBC_CIIP
void IntraPrediction::geneWeightedPred( const ComponentID compId, PelBuf& pred, const PredictionUnit &pu, const PelBuf& ibcPred, const Pel *srcBuf, ptrdiff_t srcStride)
{
  const int            width = pred.width;
  const int            height = pred.height;
  const Pel*           ibcPredBuf = ibcPred.buf;
  const ptrdiff_t      ibcPredStride = ibcPred.stride;
  const ptrdiff_t      dstStride = pred.stride;
  Pel*                 dstBuf = pred.buf;
  int wMerge = 13;
  int wIntra = 3;
  int shift = 4;
  if (!pu.mergeFlag)
  {
    wMerge = 1;
    wIntra = 1;
    shift = 1;
  }
  if (width < 4)
  {
    ibcCiipBlending(dstBuf, dstStride, ibcPredBuf, ibcPredStride, srcBuf, srcStride, wMerge, wIntra, shift, width, height);
  }
  else
  {
    m_ibcCiipBlending(dstBuf, dstStride, ibcPredBuf, ibcPredStride, srcBuf, srcStride, wMerge, wIntra, shift, width, height);
  }
}
#endif

void IntraPrediction::geneIntrainterPred(const CodingUnit &cu)
{
#if JVET_AC0112_IBC_CIIP
  if (!cu.firstPU->ciipFlag && !cu.firstPU->ibcCiipFlag)
#else
  if (!cu.firstPU->ciipFlag)
#endif
  {
#if CIIP_EXTENSION
    CHECK(cu.firstPU->ciipPDPC, "ciipPDPC should be false");
#endif
    return;
  }

  const PredictionUnit* pu = cu.firstPU;

  initIntraPatternChType(cu, pu->Y());
  predIntraAng(COMPONENT_Y, cu.cs->getPredBuf(*pu).Y(), *pu);
  int maxCompID = 1;
  if (isChromaEnabled(pu->chromaFormat)
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS && JVET_AC0112_IBC_CIIP
    && cu.Cb().valid()
#endif
  )
  {
    maxCompID = MAX_NUM_COMPONENT;
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if (pu->chromaSize().width > 2)
#endif
    {
      initIntraPatternChType(cu, pu->Cb());
      predIntraAng(COMPONENT_Cb, cu.cs->getPredBuf(*pu).Cb(), *pu);

      initIntraPatternChType(cu, pu->Cr());
      predIntraAng(COMPONENT_Cr, cu.cs->getPredBuf(*pu).Cr(), *pu);
    }
  }
  for (int currCompID = 0; currCompID < maxCompID; currCompID++)
  {
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if (currCompID > 0 && pu->chromaSize().width <= 2)
    {
      continue;
    }
#endif
    ComponentID currCompID2 = (ComponentID)currCompID;
    PelBuf tmpBuf = currCompID == 0 ? cu.cs->getPredBuf(*pu).Y() : (currCompID == 1 ? cu.cs->getPredBuf(*pu).Cb() : cu.cs->getPredBuf(*pu).Cr());
    switchBuffer(*pu, currCompID2, tmpBuf, getPredictorPtr2(currCompID2, 0
#if CIIP_EXTENSION
      , pu->ciipPDPC
#endif
    ));
  }
}

#if JVET_AD0120_LBCCP
inline bool isPosAvailable(const CodingUnit &cu, const ChannelType &chType, const Position &refPos);
#endif
inline bool isAboveLeftAvailable  ( const CodingUnit &cu, const ChannelType &chType, const Position &posLT );
inline int  isAboveAvailable(const CodingUnit &cu, const ChannelType &chType, const Position &posLT,
                             const uint32_t numUnitsInPu, const uint32_t unitWidth, bool *validFlags);
inline int  isLeftAvailable(const CodingUnit &cu, const ChannelType &chType, const Position &posLT,
                            const uint32_t numUnitsInPu, const uint32_t unitWidth, bool *validFlags);
inline int  isAboveRightAvailable(const CodingUnit &cu, const ChannelType &chType, const Position &posRT,
                                  const uint32_t numUnitsInPu, const uint32_t unitHeight, bool *validFlags);
inline int  isBelowLeftAvailable(const CodingUnit &cu, const ChannelType &chType, const Position &posLB,
                                 const uint32_t numUnitsInPu, const uint32_t unitHeight, bool *validFlags);
#if INTRA_OBMC
inline int  isAboveAvailableOBMC(const CodingUnit &cu, const ChannelType &chType, const Position &posLT, const uint32_t uiNumUnitsInPU, const uint32_t unitWidth, bool *validFlags, const int obmcNeighState);
inline int  isLeftAvailableOBMC(const CodingUnit &cu, const ChannelType &chType, const Position &posLT, const uint32_t uiNumUnitsInPU, const uint32_t unitWidth, bool *validFlags, const int obmcNeighState);
inline int  isAboveRightAvailableOBMC(const CodingUnit &cu, const ChannelType &chType, const Position &posRT, const uint32_t uiNumUnitsInPU, const uint32_t unitHeight, bool *validFlags, const int obmcNeighState);
inline int  isBelowLeftAvailableOBMC(const CodingUnit &cu, const ChannelType &chType, const Position &posLB, const uint32_t uiNumUnitsInPU, const uint32_t unitHeight, bool *validFlags, const int obmcNeighState);
#endif

void IntraPrediction::initIntraPatternChType(const CodingUnit &cu, const CompArea &area, const bool forceRefFilterFlag
#if SGPM
                                             , const int partIdx
#endif
#if JVET_AB0157_INTRA_FUSION
                                             ,
                                             bool applyFusion
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
                                             , const bool forceDeac0, const bool forceDeac1
#endif
)
{
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  CHECK(area.width == 2, "Width of 2 is not supported");
#endif
  const CodingStructure& cs   = *cu.cs;
#if JVET_AB0157_INTRA_FUSION
  auto mrlIndex2D        = cu.firstPU->multiRefIdx;
  m_ipaParam.fetchRef2nd = area.compID == COMPONENT_Y;
  m_ipaParam.fetchRef2nd &= area.width * area.height >= SIZE_CONSTRAINT;
  m_ipaParam.fetchRef2nd &=
    !((cu.dimdFlag && !cu.obicFlag && cu.dimdInfo.dimdIsBlend) || (cu.dimdFlag && cu.obicFlag && cu.obicInfo.obicIsBlend));

#if JVET_AH0065_RELAX_LINE_BUFFER
  m_ipaParam.fetchRef2nd &= !(mrlIndex2D == MULTI_REF_LINE_IDX[MRL_NUM_REF_LINES - 1]
                              && (cu.block(COMPONENT_Y).y <= MULTI_REF_LINE_IDX[MRL_NUM_REF_LINES - 1]));
#else
  m_ipaParam.fetchRef2nd &=
    !(mrlIndex2D == MULTI_REF_LINE_IDX[MRL_NUM_REF_LINES - 1]
      && ((cu.block(COMPONENT_Y).y) % ((cu.cs->sps)->getMaxCUWidth()) <= MULTI_REF_LINE_IDX[MRL_NUM_REF_LINES - 1]));
#endif
  m_ipaParam.fetchRef2nd &= !(mrlIndex2D == 0 && ((cu.block(COMPONENT_Y).y) % ((cu.cs->sps)->getMaxCUWidth()) == 0));
#if JVET_AC0112_IBC_CIIP
  m_ipaParam.fetchRef2nd &= !cu.firstPU->ibcCiipFlag;
#endif
#if JVET_AC0112_IBC_GPM
  m_ipaParam.fetchRef2nd &= !cu.firstPU->ibcGpmFlag;
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  m_ipaParam.fetchRef2nd &=
    (!cu.sgpmFlag && !cu.mipFlag && cu.firstPU->intraDir[toChannelType(area.compID)] != PNN_IDX);
#endif
#endif
  if (!forceRefFilterFlag)
  {
#if SGPM
    initPredIntraParams(*cu.firstPU, area, *cs.sps, partIdx);
#else
    initPredIntraParams(*cu.firstPU, area, *cs.sps);
#endif
  }

  Pel *refBufUnfiltered = m_refBuffer[area.compID][PRED_BUF_UNFILTERED];
  Pel *refBufFiltered   = m_refBuffer[area.compID][PRED_BUF_FILTERED];

  setReferenceArrayLengths( area );
#if PDP
  m_refAvailable = false;
#endif
#if SGPM
  if (!partIdx)
  {
#endif
  // ----- Step 1: unfiltered reference samples -----
  xFillReferenceSamples( cs.picture->getRecoBuf( area ), refBufUnfiltered, area, cu 
#if JVET_AJ0249_NEURAL_NETWORK_BASED
    , forceDeac0, forceDeac1
#endif
  );
#if SGPM
  }
#endif

#if JVET_AB0157_INTRA_FUSION
#if SGPM
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  if (m_ipaParam.fetchRef2nd && applyFusion && !partIdx
      && !(forceDeac1
#if PDP
      && m_refAvailable
#endif
           ))
#else
  if (m_ipaParam.fetchRef2nd && applyFusion && !partIdx)
#endif
#else
  if (m_ipaParam.fetchRef2nd && applyFusion)
#endif
  {
    cu.firstPU->multiRefIdx  = mrlIndex2D + 1;
    Pel* refBufUnfiltered2nd = m_refBuffer2nd[area.compID];
    auto backup              = m_refBufferStride[area.compID];
    memset(m_refBuffer2nd, 0, sizeof(Pel) * (MAX_CU_SIZE * 2 + 1 + MAX_REF_LINE_IDX) * 2);
    xFillReferenceSamples(cs.picture->getRecoBuf(area), refBufUnfiltered2nd, area, cu);
    cu.firstPU->multiRefIdx        = mrlIndex2D;
    m_refBufferStride[area.compID] = backup;
  }
#endif
  // ----- Step 2: filtered reference samples -----
  if( m_ipaParam.refFilterFlag || forceRefFilterFlag
#if TIMD
  || cu.timdFlag
#endif
  )
  {
    xFilterReferenceSamples( refBufUnfiltered, refBufFiltered, area, *cs.sps, cu.firstPU->multiRefIdx );
  }
}

#if INTRA_OBMC
void IntraPrediction::initIntraPatternChTypeOBMC(const CodingUnit &cu, const CompArea &area)
{
  const CodingStructure& cs = *cu.cs;

  initPredIntraParams(*cu.firstPU, area, *cs.sps);

  Pel *refBufUnfiltered = m_refBuffer[area.compID][PRED_BUF_UNFILTERED];
  Pel *refBufFiltered = m_refBuffer[area.compID][PRED_BUF_FILTERED];

  setReferenceArrayLengths(area);
#if PDP
  m_refAvailable = false;
#endif
  // ----- Step 1: unfiltered reference samples -----
  xFillReferenceSamplesOBMC(cs.picture->getRecoBuf(area), refBufUnfiltered, area, cu);

  // ----- Step 2: filtered reference samples -----
  if (m_ipaParam.refFilterFlag)
  {
    xFilterReferenceSamples(refBufUnfiltered, refBufFiltered, area, *cs.sps, cu.firstPU->multiRefIdx);
  }
}
#endif

#if INTRA_TMP
RefTemplateType IntraPrediction::getRefTemplateType(CodingUnit& cu, CompArea& area)
{
  const ChannelType      chType = toChannelType(area.compID);
  const CodingStructure& cs = *cu.cs;
  const SPS& sps = *cs.sps;
  const PreCalcValues& pcv = *cs.pcv;
  setReferenceArrayLengths( area );

  const int  tuWidth = area.width;
  const int  tuHeight = area.height;
  const int  predSize = m_topRefLength;
  const int  predHSize = m_leftRefLength;

  const int  unitWidth = pcv.minCUWidth >> getComponentScaleX(area.compID, sps.getChromaFormatIdc());
  const int  unitHeight = pcv.minCUHeight >> getComponentScaleY(area.compID, sps.getChromaFormatIdc());

  const int  totalAboveUnits = (predSize + (unitWidth - 1)) / unitWidth;
  const int  totalLeftUnits = (predHSize + (unitHeight - 1)) / unitHeight;
  const int  totalUnits = totalAboveUnits + totalLeftUnits + 1; //+1 for top-left
  const int  numAboveUnits = std::max<int>(tuWidth / unitWidth, 1);
  const int  numLeftUnits = std::max<int>(tuHeight / unitHeight, 1);
  const int  numAboveRightUnits = totalAboveUnits - numAboveUnits;
  const int  numLeftBelowUnits = totalLeftUnits - numLeftUnits;

  if( numAboveUnits <= 0 || numLeftUnits <= 0 || numAboveRightUnits <= 0 || numLeftBelowUnits <= 0 )
  {
    return RefTemplateType::NO_TEMPLATE;
  }

  // ----- Step 1: analyze neighborhood -----
  const Position posLT = area;

  bool  neighborFlags[4 * MAX_NUM_PART_IDXS_IN_CTU_WIDTH + 1];

  memset(neighborFlags, 0, totalUnits);

  if (isAboveLeftAvailable(cu, chType, posLT) && isAboveAvailable(cu, chType, posLT, numAboveUnits, unitWidth, (neighborFlags + totalLeftUnits + 1)) && isLeftAvailable(cu, chType, posLT, numLeftUnits, unitHeight, (neighborFlags + totalLeftUnits - 1)))
  {
    return RefTemplateType::L_SHAPE_TEMPLATE;
  }
  else if (isLeftAvailable(cu, chType, posLT, numLeftUnits, unitHeight, (neighborFlags + totalLeftUnits - 1)))
  {
    return RefTemplateType::LEFT_TEMPLATE;
  }
  else if (isAboveAvailable(cu, chType, posLT, numAboveUnits, unitWidth, (neighborFlags + totalLeftUnits + 1)))
  {
    return RefTemplateType::ABOVE_TEMPLATE;
  }
  else
  {
    return RefTemplateType::NO_TEMPLATE;
  }
  CHECK(1, "un defined template type");
}
#endif

void IntraPrediction::xFillReferenceSamples( const CPelBuf &recoBuf, Pel* refBufUnfiltered, const CompArea &area, const CodingUnit &cu
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  , const bool forceDeac0, const bool forceDeac1
#endif
)
{
#if PDP
  if (isLuma(area.compID) && (cu.cs)->sps->getUsePDP() && !cu.firstPU->multiRefIdx
#if JVET_AJ0249_NEURAL_NETWORK_BASED  
    && !forceDeac0 && (cu.firstPU)->intraDir[ChannelType::LUMA] != PNN_IDX
#endif
#if TIMD
    && !cu.timdFlag
#endif
#if SGPM
    && !cu.sgpmFlag
#endif
#if !PDP
    && !cu.mipFlag
#endif
#if INTRA_OBMC
    && m_intraOBMCNeighState == INTRA_OBMC_BOTH_NEIGH_AVAIL && !cu.isobmcMC
#endif
#if JVET_AC0105_DIRECTIONAL_PLANAR
    && cu.plIdx == PlanarMode::PLANAR
#endif
    )
  {
    xFillReferenceSamples2(recoBuf, area, cu);
#if JVET_AJ0249_NEURAL_NETWORK_BASED
    if ((cu.cs)->pcv->isEncoder && m_evalIdx == -1 && !cu.geoFlag && !(cu.firstPU)->ciipFlag
#if ENABLE_OBMC
        && !cu.isobmcMC
#endif
    )
    {
      m_evalIdx = m_refAvailable ? 1 : 0;
    }
#endif
  }
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED 
  if (forceDeac1 && m_refAvailable)
  {
    return;
  }
#endif
  const ChannelType      chType = toChannelType( area.compID );
  const CodingStructure &cs     = *cu.cs;
  const SPS             &sps    = *cs.sps;
  const PreCalcValues   &pcv    = *cs.pcv;

#if TMRL_CHROMA
  const int multiRefIdx = (area.compID == COMPONENT_Y) ? cu.firstPU->multiRefIdx : cu.firstPU->chromaMrlIdx;
#else
  const int multiRefIdx = (area.compID == COMPONENT_Y) ? cu.firstPU->multiRefIdx : 0;
#endif

  const int tuWidth    = area.width;
  const int tuHeight   = area.height;
  const int predSize   = m_topRefLength;
  const int predHSize  = m_leftRefLength;
  const int predStride = predSize + 1 + multiRefIdx;

  m_refBufferStride[area.compID] = predStride;
  const bool noShift   = pcv.noChroma2x2 && area.width == 4;   // don't shift on the lowest level (chroma not-split)
  const int  unitWidth = 
    pcv.minCUWidth >> (noShift ? 0 : getComponentScaleX(area.compID, sps.getChromaFormatIdc()));
  const int  unitHeight =
    pcv.minCUHeight >> (noShift ? 0 : getComponentScaleY(area.compID, sps.getChromaFormatIdc()));
#if JVET_Y0116_EXTENDED_MRL_LIST
  int leftMrlUnitNum  = multiRefIdx / unitHeight;
  int aboveMrlUnitNum = multiRefIdx / unitWidth;
#endif
  const int  totalAboveUnits    = (predSize + (unitWidth - 1)) / unitWidth;
  const int  totalLeftUnits     = (predHSize + (unitHeight - 1)) / unitHeight;
  

  const int  numAboveUnits      = std::max<int>( tuWidth / unitWidth, 1 );
  const int  numLeftUnits       = std::max<int>( tuHeight / unitHeight, 1 );
  const int  numAboveRightUnits = totalAboveUnits - numAboveUnits;
  const int  numLeftBelowUnits  = totalLeftUnits - numLeftUnits;
#if JVET_Y0116_EXTENDED_MRL_LIST
  const int totalUnits = totalAboveUnits + totalLeftUnits + 1 + leftMrlUnitNum + aboveMrlUnitNum;   //+1 for top-left
#else
  const int totalUnits = totalAboveUnits + totalLeftUnits + 1;   //+1 for top-left
#endif
  CHECK( numAboveUnits <= 0 || numLeftUnits <= 0 || numAboveRightUnits <= 0 || numLeftBelowUnits <= 0, "Size not supported" );

  // ----- Step 1: analyze neighborhood -----
  const Position posLT = area;
  const Position posRT = area.topRight();
  const Position posLB = area.bottomLeft();

#if TIMD
  bool neighborFlags[4 * (MAX_NUM_PART_IDXS_IN_CTU_WIDTH << 2) + MAX_REF_LINE_IDX + 1];
#else
  bool neighborFlags[4 * MAX_NUM_PART_IDXS_IN_CTU_WIDTH + 1];
#endif
  int  numIntraNeighbor = 0;

  std::fill_n(neighborFlags, totalUnits, false);
#if JVET_Y0116_EXTENDED_MRL_LIST
  neighborFlags[totalLeftUnits+leftMrlUnitNum] = isAboveLeftAvailable( cu, chType, posLT.offset(-multiRefIdx, -multiRefIdx) );
  numIntraNeighbor += neighborFlags[totalLeftUnits+leftMrlUnitNum] ? 1 : 0;
  numIntraNeighbor += isAboveAvailable     ( cu, chType, posLT.offset(-aboveMrlUnitNum*unitWidth, -multiRefIdx), aboveMrlUnitNum,      unitWidth,  (neighborFlags + totalLeftUnits + 1 + leftMrlUnitNum) );
  numIntraNeighbor += isLeftAvailable      ( cu, chType, posLT.offset(-multiRefIdx, -leftMrlUnitNum*unitHeight), leftMrlUnitNum,       unitHeight, (neighborFlags + totalLeftUnits - 1 + leftMrlUnitNum) );
  numIntraNeighbor += isAboveAvailable     ( cu, chType, posLT.offset(0, -multiRefIdx), numAboveUnits,      unitWidth,  (neighborFlags + totalLeftUnits + 1 + leftMrlUnitNum + aboveMrlUnitNum) );
  numIntraNeighbor += isAboveRightAvailable( cu, chType, posRT.offset(0, -multiRefIdx), numAboveRightUnits, unitWidth,  (neighborFlags + totalLeftUnits + 1 + leftMrlUnitNum + aboveMrlUnitNum + numAboveUnits) );
  numIntraNeighbor += isLeftAvailable      ( cu, chType, posLT.offset(-multiRefIdx, 0), numLeftUnits,       unitHeight, (neighborFlags + totalLeftUnits - 1) );
  numIntraNeighbor += isBelowLeftAvailable ( cu, chType, posLB.offset(-multiRefIdx, 0), numLeftBelowUnits,  unitHeight, (neighborFlags + totalLeftUnits - 1 - numLeftUnits) );
#else
  neighborFlags[totalLeftUnits] = isAboveLeftAvailable( cu, chType, posLT ); 
  numIntraNeighbor += neighborFlags[totalLeftUnits] ? 1 : 0;
  numIntraNeighbor += isAboveAvailable     ( cu, chType, posLT, numAboveUnits,      unitWidth,  (neighborFlags + totalLeftUnits + 1) );
  numIntraNeighbor += isAboveRightAvailable( cu, chType, posRT, numAboveRightUnits, unitWidth,  (neighborFlags + totalLeftUnits + 1 + numAboveUnits) );
  numIntraNeighbor += isLeftAvailable      ( cu, chType, posLT, numLeftUnits,       unitHeight, (neighborFlags + totalLeftUnits - 1) );
  numIntraNeighbor += isBelowLeftAvailable ( cu, chType, posLB, numLeftBelowUnits,  unitHeight, (neighborFlags + totalLeftUnits - 1 - numLeftUnits) );
#endif
  // ----- Step 2: fill reference samples (depending on neighborhood) -----

  const Pel*  srcBuf    = recoBuf.buf;
  const ptrdiff_t srcStride = recoBuf.stride;
  Pel            *ptrDst    = refBufUnfiltered;
  const Pel*  ptrSrc;
  const Pel   valueDC   = 1 << (sps.getBitDepth( chType ) - 1);

  if( numIntraNeighbor == 0 )
  {
    // Fill border with DC value
    for (int j = 0; j <= predSize + multiRefIdx; j++)
    {
      ptrDst[j] = valueDC;
    }
    for (int i = 0; i <= predHSize + multiRefIdx; i++)
    {
      ptrDst[i + predStride] = valueDC;
    }
  }
  else if( numIntraNeighbor == totalUnits )
  {
    // Fill top-left border and top and top right with rec. samples
    ptrSrc = srcBuf - (1 + multiRefIdx) * srcStride - (1 + multiRefIdx);
    for (int j = 0; j <= predSize + multiRefIdx; j++)
    {
      ptrDst[j] = ptrSrc[j];
    }
    for (int i = 0; i <= predHSize + multiRefIdx; i++)
    {
      ptrDst[i + predStride] = ptrSrc[i * srcStride];
    }
  }
  else // reference samples are partially available
  {
    // Fill top-left sample(s) if available
    ptrSrc = srcBuf - (1 + multiRefIdx) * srcStride - (1 + multiRefIdx);
    ptrDst = refBufUnfiltered;
#if JVET_Y0116_EXTENDED_MRL_LIST
    if (neighborFlags[totalLeftUnits + leftMrlUnitNum])
#else
    if (neighborFlags[totalLeftUnits])
#endif
    {
      ptrDst[0] = ptrSrc[0];
      ptrDst[predStride] = ptrSrc[0];
#if JVET_Y0116_EXTENDED_MRL_LIST
      for (int i = 1; i <= multiRefIdx - leftMrlUnitNum * unitHeight; i++)
#else
      for (int i = 1; i <= multiRefIdx; i++)
#endif
      {
        ptrDst[i] = ptrSrc[i];
        ptrDst[i + predStride] = ptrSrc[i * srcStride];
      }
    }

    // Fill left & below-left samples if available (downwards)
#if JVET_Y0116_EXTENDED_MRL_LIST
    ptrSrc += (1 + multiRefIdx - leftMrlUnitNum * unitHeight) * srcStride;
    ptrDst += (1 + multiRefIdx - leftMrlUnitNum * unitHeight) + predStride;
#else
    ptrSrc += (1 + multiRefIdx) * srcStride;
    ptrDst += (1 + multiRefIdx) + predStride;
#endif
#if JVET_Y0116_EXTENDED_MRL_LIST
    for (int unitIdx = totalLeftUnits + leftMrlUnitNum - 1; unitIdx > 0; unitIdx--)
#else
    for (int unitIdx = totalLeftUnits - 1; unitIdx > 0; unitIdx--)
#endif
    {
      if (neighborFlags[unitIdx])
      {
        for (int i = 0; i < unitHeight; i++)
        {
          ptrDst[i] = ptrSrc[i * srcStride];
        }
      }
      ptrSrc += unitHeight * srcStride;
      ptrDst += unitHeight;
    }
    // Fill last below-left sample(s)
    if (neighborFlags[0])
    {
      int lastSample = (predHSize % unitHeight == 0) ? unitHeight : predHSize % unitHeight;
      for (int i = 0; i < lastSample; i++)
      {
        ptrDst[i] = ptrSrc[i * srcStride];
      }
    }

    // Fill above & above-right samples if available (left-to-right)
#if JVET_Y0116_EXTENDED_MRL_LIST
    ptrSrc = srcBuf - srcStride * (1 + multiRefIdx) - aboveMrlUnitNum * unitWidth;
    ptrDst = refBufUnfiltered + 1 + multiRefIdx - aboveMrlUnitNum * unitWidth;
#else
    ptrSrc = srcBuf - srcStride * (1 + multiRefIdx);
    ptrDst = refBufUnfiltered + 1 + multiRefIdx;
#endif
#if JVET_Y0116_EXTENDED_MRL_LIST
    for (int unitIdx = totalLeftUnits + leftMrlUnitNum + 1; unitIdx < totalUnits - 1; unitIdx++)
#else
    for (int unitIdx = totalLeftUnits + 1; unitIdx < totalUnits - 1; unitIdx++)
#endif
    {
      if (neighborFlags[unitIdx])
      {
        for (int j = 0; j < unitWidth; j++)
        {
          ptrDst[j] = ptrSrc[j];
        }
      }
      ptrSrc += unitWidth;
      ptrDst += unitWidth;
    }
    // Fill last above-right sample(s)
    if (neighborFlags[totalUnits - 1])
    {
      int lastSample = (predSize % unitWidth == 0) ? unitWidth : predSize % unitWidth;
      for (int j = 0; j < lastSample; j++)
      {
        ptrDst[j] = ptrSrc[j];
      }
    }

    // pad from first available down to the last below-left
    ptrDst = refBufUnfiltered;
    int lastAvailUnit = 0;
    if (!neighborFlags[0])
    {
      int firstAvailUnit = 1;
      while (firstAvailUnit < totalUnits && !neighborFlags[firstAvailUnit])
      {
        firstAvailUnit++;
      }

      // first available sample
      int firstAvailRow = -1;
      int firstAvailCol = 0;
#if JVET_Y0116_EXTENDED_MRL_LIST
      if (firstAvailUnit < totalLeftUnits + leftMrlUnitNum)
      {
        firstAvailRow =
          (totalLeftUnits + leftMrlUnitNum - firstAvailUnit) * unitHeight + multiRefIdx - leftMrlUnitNum * unitHeight;
      }
      else if (firstAvailUnit == totalLeftUnits + leftMrlUnitNum)
      {
        firstAvailRow = multiRefIdx - leftMrlUnitNum * unitHeight;
      }
      else
      {
        firstAvailCol = (firstAvailUnit - totalLeftUnits - leftMrlUnitNum - 1) * unitWidth + 1 + multiRefIdx
                        - aboveMrlUnitNum * unitWidth;
      }
#else
      if (firstAvailUnit < totalLeftUnits)
      {
        firstAvailRow = (totalLeftUnits - firstAvailUnit) * unitHeight + multiRefIdx;
      }
      else if (firstAvailUnit == totalLeftUnits)
      {
        firstAvailRow = multiRefIdx;
      }
      else
      {
        firstAvailCol = (firstAvailUnit - totalLeftUnits - 1) * unitWidth + 1 + multiRefIdx;
      }
#endif
      const Pel firstAvailSample = ptrDst[firstAvailRow < 0 ? firstAvailCol : firstAvailRow + predStride];

      // last sample below-left (n.a.)
      int lastRow = predHSize + multiRefIdx;

      // fill left column
      for (int i = lastRow; i > firstAvailRow; i--)
      {
        ptrDst[i + predStride] = firstAvailSample;
      }
      // fill top row
      if (firstAvailCol > 0)
      {
        for (int j = 0; j < firstAvailCol; j++)
        {
          ptrDst[j] = firstAvailSample;
        }
      }
      lastAvailUnit = firstAvailUnit;
    }

    // pad all other reference samples.
    int currUnit = lastAvailUnit + 1;
    while (currUnit < totalUnits)
    {
      if (!neighborFlags[currUnit]) // samples not available
      {
        // last available sample
        int lastAvailRow = -1;
        int lastAvailCol = 0;
#if JVET_Y0116_EXTENDED_MRL_LIST
        if (lastAvailUnit < totalLeftUnits + leftMrlUnitNum)
        {
          lastAvailRow = (totalLeftUnits + leftMrlUnitNum - lastAvailUnit - 1) * unitHeight + multiRefIdx
                         - leftMrlUnitNum * unitHeight + 1;
        }
        else if (lastAvailUnit == totalLeftUnits + leftMrlUnitNum)
        {
          lastAvailCol = multiRefIdx - leftMrlUnitNum * unitHeight;
        }
        else
        {
          lastAvailCol =
            (lastAvailUnit - totalLeftUnits - leftMrlUnitNum) * unitWidth + multiRefIdx - aboveMrlUnitNum * unitWidth;
        }
#else
        if (lastAvailUnit < totalLeftUnits)
        {
          lastAvailRow = (totalLeftUnits - lastAvailUnit - 1) * unitHeight + multiRefIdx + 1;
        }
        else if (lastAvailUnit == totalLeftUnits)
        {
          lastAvailCol = multiRefIdx;
        }
        else
        {
          lastAvailCol = (lastAvailUnit - totalLeftUnits) * unitWidth + multiRefIdx;
        }
#endif
        const Pel lastAvailSample = ptrDst[lastAvailRow < 0 ? lastAvailCol : lastAvailRow + predStride];

        // fill current unit with last available sample
#if JVET_Y0116_EXTENDED_MRL_LIST
        if (currUnit < totalLeftUnits + leftMrlUnitNum)
        {
          for (int i = lastAvailRow - 1; i >= lastAvailRow - unitHeight; i--)
          {
            ptrDst[i + predStride] = lastAvailSample;
          }
        }
        else if (currUnit == totalLeftUnits + leftMrlUnitNum)
        {
          for (int i = 0; i < multiRefIdx - leftMrlUnitNum * unitHeight + 1; i++)
          {
            ptrDst[i + predStride] = lastAvailSample;
          }
          for (int j = 0; j < multiRefIdx - aboveMrlUnitNum * unitWidth + 1; j++)
          {
            ptrDst[j] = lastAvailSample;
          }
        }
        else
        {
          int numSamplesInUnit =
            (currUnit == totalUnits - 1) ? ((predSize % unitWidth == 0) ? unitWidth : predSize % unitWidth) : unitWidth;
          for (int j = lastAvailCol + 1; j <= lastAvailCol + numSamplesInUnit; j++)
          {
            ptrDst[j] = lastAvailSample;
          }
        }
#else
        if (currUnit < totalLeftUnits)
        {
          for (int i = lastAvailRow - 1; i >= lastAvailRow - unitHeight; i--)
          {
            ptrDst[i + predStride] = lastAvailSample;
          }
        }
        else if (currUnit == totalLeftUnits)
        {
          for (int i = 0; i < multiRefIdx + 1; i++)
          {
            ptrDst[i + predStride] = lastAvailSample;
          }
          for (int j = 0; j < multiRefIdx + 1; j++)
          {
            ptrDst[j] = lastAvailSample;
          }
        }
        else
        {
          int numSamplesInUnit = (currUnit == totalUnits - 1) ? ((predSize % unitWidth == 0) ? unitWidth : predSize % unitWidth) : unitWidth;
          for (int j = lastAvailCol + 1; j <= lastAvailCol + numSamplesInUnit; j++)
          {
            ptrDst[j] = lastAvailSample;
          }
        }
#endif
      }
      lastAvailUnit = currUnit;
      currUnit++;
    }
  }
}
#if INTRA_OBMC
void IntraPrediction::xFillReferenceSamplesOBMC(const CPelBuf &recoBuf, Pel* refBufUnfiltered, const CompArea &area, const CodingUnit &cu)
{
#if PDP
  m_refAvailable = false;
#endif

  const ChannelType      chType = toChannelType(area.compID);
  const CodingStructure &cs = *cu.cs;
  const SPS             &sps = *cs.sps;
  const PreCalcValues   &pcv = *cs.pcv;

  const int multiRefIdx = (area.compID == COMPONENT_Y) ? cu.firstPU->multiRefIdx : 0;

  const int  tuWidth = area.width;
  const int  tuHeight = area.height;
  const int  predSize = m_topRefLength;
  const int  predHSize = m_leftRefLength;
  const int predStride = predSize + 1 + multiRefIdx;
  m_refBufferStride[area.compID] = predStride;

  const bool noShift = pcv.noChroma2x2 && area.width == 4; // don't shift on the lowest level (chroma not-split)
  const int  unitWidth = tuWidth <= 2 && isLuma(area.compID) ? tuWidth : pcv.minCUWidth >> (noShift ? 0 : getComponentScaleX(area.compID, sps.getChromaFormatIdc()));
  const int  unitHeight = tuHeight <= 2 && isLuma(area.compID) ? tuHeight : pcv.minCUHeight >> (noShift ? 0 : getComponentScaleY(area.compID, sps.getChromaFormatIdc()));

#if JVET_Y0116_EXTENDED_MRL_LIST
  int leftMrlUnitNum = multiRefIdx / unitHeight;
  int aboveMrlUnitNum = multiRefIdx / unitWidth;
#endif

  const int  totalAboveUnits = (predSize + (unitWidth - 1)) / unitWidth;
  const int  totalLeftUnits = (predHSize + (unitHeight - 1)) / unitHeight;
#if JVET_Y0116_EXTENDED_MRL_LIST
  const int  totalUnits = totalAboveUnits + totalLeftUnits + 1 + leftMrlUnitNum + aboveMrlUnitNum; //+1 for top-left
#else
  const int  totalUnits = totalAboveUnits + totalLeftUnits + 1; //+1 for top-left
#endif
  const int  numAboveUnits = std::max<int>(tuWidth / unitWidth, 1);
  const int  numLeftUnits = std::max<int>(tuHeight / unitHeight, 1);
  const int  numAboveRightUnits = totalAboveUnits - numAboveUnits;
  const int  numLeftBelowUnits = totalLeftUnits - numLeftUnits;

  CHECK(numAboveUnits <= 0 || numLeftUnits <= 0 || numAboveRightUnits <= 0 || numLeftBelowUnits <= 0, "Size not supported");

  // ----- Step 1: analyze neighborhood -----
  const Position posLT = area;
  const Position posRT = area.topRight();
  const Position posLB = area.bottomLeft();

#if JVET_Y0116_EXTENDED_MRL_LIST
  bool  neighborFlags[4 * MAX_NUM_PART_IDXS_IN_CTU_WIDTH + MAX_REF_LINE_IDX + 1];
#else
  bool  neighborFlags[4 * MAX_NUM_PART_IDXS_IN_CTU_WIDTH + 1];
#endif

  memset(neighborFlags, 0, totalUnits);

  neighborFlags[totalLeftUnits + leftMrlUnitNum] = isAboveLeftAvailable(cu, chType, posLT.offset(-multiRefIdx, -multiRefIdx));
  isAboveAvailableOBMC(cu, chType, posLT.offset(-aboveMrlUnitNum * unitWidth, -multiRefIdx), aboveMrlUnitNum, unitWidth, (neighborFlags + totalLeftUnits + 1 + leftMrlUnitNum), m_intraOBMCNeighState);
  isLeftAvailableOBMC(cu, chType, posLT.offset(-multiRefIdx, -leftMrlUnitNum * unitHeight), leftMrlUnitNum, unitHeight, (neighborFlags + totalLeftUnits - 1 + leftMrlUnitNum), m_intraOBMCNeighState);
  isAboveAvailableOBMC(cu, chType, posLT.offset(0, -multiRefIdx), numAboveUnits, unitWidth, (neighborFlags + totalLeftUnits + 1 + leftMrlUnitNum + aboveMrlUnitNum), m_intraOBMCNeighState);
  isAboveRightAvailableOBMC(cu, chType, posRT.offset(0, -multiRefIdx), numAboveRightUnits, unitWidth, (neighborFlags + totalLeftUnits + 1 + leftMrlUnitNum + aboveMrlUnitNum + numAboveUnits), m_intraOBMCNeighState);
  isLeftAvailableOBMC(cu, chType, posLT.offset(-multiRefIdx, 0), numLeftUnits, unitHeight, (neighborFlags + totalLeftUnits - 1), m_intraOBMCNeighState);
  isBelowLeftAvailableOBMC(cu, chType, posLB.offset(-multiRefIdx, 0), numLeftBelowUnits, unitHeight, (neighborFlags + totalLeftUnits - 1 - numLeftUnits), m_intraOBMCNeighState);

  // ----- Step 2: fill reference samples (depending on neighborhood) -----

  const Pel*  srcBuf = recoBuf.buf;
  const ptrdiff_t srcStride = recoBuf.stride;
  Pel*  ptrDst = refBufUnfiltered;
  const Pel*  ptrSrc;

  // Fill top-left sample(s) if available
  ptrSrc = srcBuf - (1 + multiRefIdx) * srcStride - (1 + multiRefIdx);
  ptrDst = refBufUnfiltered;
#if JVET_Y0116_EXTENDED_MRL_LIST
  if (neighborFlags[totalLeftUnits + leftMrlUnitNum])
#else
  if (neighborFlags[totalLeftUnits])
#endif
  {
    ptrDst[0] = ptrSrc[0];
    ptrDst[predStride] = ptrSrc[0];
#if JVET_Y0116_EXTENDED_MRL_LIST
    for (int i = 1; i <= multiRefIdx - leftMrlUnitNum * unitHeight; i++)
#else
    for (int i = 1; i <= multiRefIdx; i++)
#endif
    {
      ptrDst[i] = ptrSrc[i];
      ptrDst[i + predStride] = ptrSrc[i * srcStride];
    }
  }


  if (m_intraOBMCNeighState == INTRA_OBMC_ONLY_LEFT_AVAIL)
  {
    // Fill left & below-left samples if available (downwards)
#if JVET_Y0116_EXTENDED_MRL_LIST
    ptrSrc += (1 + multiRefIdx - leftMrlUnitNum * unitHeight) * srcStride;
    ptrDst += (1 + multiRefIdx - leftMrlUnitNum * unitHeight) + predStride;
#else
    ptrSrc += (1 + multiRefIdx) * srcStride;
    ptrDst += (1 + multiRefIdx) + predStride;
#endif
#if JVET_Y0116_EXTENDED_MRL_LIST
    for (int unitIdx = totalLeftUnits + leftMrlUnitNum - 1; unitIdx > 0; unitIdx--)
#else
    for (int unitIdx = totalLeftUnits - 1; unitIdx > 0; unitIdx--)
#endif
    {
      if (neighborFlags[unitIdx])
      {
        for (int i = 0; i < unitHeight; i++)
        {
          ptrDst[i] = ptrSrc[i * srcStride];
        }
      }
      ptrSrc += unitHeight * srcStride;
      ptrDst += unitHeight;
    }
    // Fill last below-left sample(s)
    if (neighborFlags[0])
    {
      int lastSample = (predHSize % unitHeight == 0) ? unitHeight : predHSize % unitHeight;
      for (int i = 0; i < lastSample; i++)
      {
        ptrDst[i] = ptrSrc[i * srcStride];
      }
    }
  }

  if (m_intraOBMCNeighState == INTRA_OBMC_ONLY_ABOVE_AVAIL)
  {
    // Fill above & above-right samples if available (left-to-right)
#if JVET_Y0116_EXTENDED_MRL_LIST
    ptrSrc = srcBuf - srcStride * (1 + multiRefIdx) - aboveMrlUnitNum * unitWidth;
    ptrDst = refBufUnfiltered + 1 + multiRefIdx - aboveMrlUnitNum * unitWidth;
#else
    ptrSrc = srcBuf - srcStride * (1 + multiRefIdx);
    ptrDst = refBufUnfiltered + 1 + multiRefIdx;
#endif
#if JVET_Y0116_EXTENDED_MRL_LIST
    for (int unitIdx = totalLeftUnits + leftMrlUnitNum + 1; unitIdx < totalUnits - 1; unitIdx++)
#else
    for (int unitIdx = totalLeftUnits + 1; unitIdx < totalUnits - 1; unitIdx++)
#endif
    {
      if (neighborFlags[unitIdx])
      {
        for (int j = 0; j < unitWidth; j++)
        {
          ptrDst[j] = ptrSrc[j];
        }
      }
      ptrSrc += unitWidth;
      ptrDst += unitWidth;
    }
    // Fill last above-right sample(s)
    if (neighborFlags[totalUnits - 1])
    {
      int lastSample = (predSize % unitWidth == 0) ? unitWidth : predSize % unitWidth;
      for (int j = 0; j < lastSample; j++)
      {
        ptrDst[j] = ptrSrc[j];
      }
    }
  }

  // pad from first available down to the last below-left
  ptrDst = refBufUnfiltered;
  int lastAvailUnit = 0;
  if (!neighborFlags[0])
  {
    int firstAvailUnit = 1;
    while (firstAvailUnit < totalUnits && !neighborFlags[firstAvailUnit])
    {
      firstAvailUnit++;
    }

    // first available sample
    int firstAvailRow = -1;
    int firstAvailCol = 0;

#if JVET_Y0116_EXTENDED_MRL_LIST
    if (firstAvailUnit < totalLeftUnits + leftMrlUnitNum)
    {
      firstAvailRow = (totalLeftUnits + leftMrlUnitNum - firstAvailUnit) * unitHeight + multiRefIdx - leftMrlUnitNum * unitHeight;
    }
    else if (firstAvailUnit == totalLeftUnits + leftMrlUnitNum)
    {
      firstAvailRow = multiRefIdx - leftMrlUnitNum * unitHeight;
    }
    else
    {
      firstAvailCol = (firstAvailUnit - totalLeftUnits - leftMrlUnitNum - 1) * unitWidth + 1 + multiRefIdx - aboveMrlUnitNum * unitWidth;
    }
#else
    if (firstAvailUnit < totalLeftUnits)
    {
      firstAvailRow = (totalLeftUnits - firstAvailUnit) * unitHeight + multiRefIdx;
    }
    else if (firstAvailUnit == totalLeftUnits)
    {
      firstAvailRow = multiRefIdx;
    }
    else
    {
      firstAvailCol = (firstAvailUnit - totalLeftUnits - 1) * unitWidth + 1 + multiRefIdx;
    }
#endif
    const Pel firstAvailSample = ptrDst[firstAvailRow < 0 ? firstAvailCol : firstAvailRow + predStride];

    // last sample below-left (n.a.)
    int lastRow = predHSize + multiRefIdx;

    if (m_intraOBMCNeighState == INTRA_OBMC_ONLY_ABOVE_AVAIL)
    {
      lastRow = std::min(lastRow, 1);
    }
    else
    {
      firstAvailCol = std::min(firstAvailCol, 1);
    }

    // fill left column
    for (int i = lastRow; i > firstAvailRow; i--)
    {
      ptrDst[i + predStride] = firstAvailSample;
    }
    // fill top row
    if (firstAvailCol > 0)
    {
      for (int j = 0; j < firstAvailCol; j++)
      {
        ptrDst[j] = firstAvailSample;
      }
    }
    lastAvailUnit = firstAvailUnit;
  }

  // pad all other reference samples.
  int currUnit = lastAvailUnit + 1;

  if (m_intraOBMCNeighState == INTRA_OBMC_ONLY_ABOVE_AVAIL)
  {
    currUnit = std::max(totalLeftUnits + leftMrlUnitNum + 1, currUnit);
  }

  while (currUnit < totalUnits)
  {
    if (m_intraOBMCNeighState == INTRA_OBMC_ONLY_LEFT_AVAIL && (totalLeftUnits + leftMrlUnitNum + 1 < currUnit))
    {
      break;
    }

    if (!neighborFlags[currUnit]) // samples not available
    {
      // last available sample
      int lastAvailRow = -1;
      int lastAvailCol = 0;
#if JVET_Y0116_EXTENDED_MRL_LIST
      if (lastAvailUnit < totalLeftUnits + leftMrlUnitNum)
      {
        lastAvailRow = (totalLeftUnits + leftMrlUnitNum - lastAvailUnit - 1) * unitHeight + multiRefIdx - leftMrlUnitNum * unitHeight + 1;
      }
      else if (lastAvailUnit == totalLeftUnits + leftMrlUnitNum)
      {
        lastAvailCol = multiRefIdx - leftMrlUnitNum * unitHeight;
      }
      else
      {
        lastAvailCol = (lastAvailUnit - totalLeftUnits - leftMrlUnitNum) * unitWidth + multiRefIdx - aboveMrlUnitNum * unitWidth;
      }
#else
      if (lastAvailUnit < totalLeftUnits)
      {
        lastAvailRow = (totalLeftUnits - lastAvailUnit - 1) * unitHeight + multiRefIdx + 1;
      }
      else if (lastAvailUnit == totalLeftUnits)
      {
        lastAvailCol = multiRefIdx;
      }
      else
      {
        lastAvailCol = (lastAvailUnit - totalLeftUnits) * unitWidth + multiRefIdx;
      }
#endif
      const Pel lastAvailSample = ptrDst[lastAvailRow < 0 ? lastAvailCol : lastAvailRow + predStride];

      // fill current unit with last available sample
#if JVET_Y0116_EXTENDED_MRL_LIST
      if (currUnit < totalLeftUnits + leftMrlUnitNum)
      {
        if (m_intraOBMCNeighState == INTRA_OBMC_ONLY_ABOVE_AVAIL)
        {
          for (int i = lastAvailRow - 1; i >= lastAvailRow - unitHeight; i--)
          {
            ptrDst[i + predStride] = lastAvailSample;
          }
        }
      }
      else if (currUnit == totalLeftUnits + leftMrlUnitNum)
      {
        if (m_intraOBMCNeighState == INTRA_OBMC_ONLY_ABOVE_AVAIL)
        {
          for (int i = 0; i < multiRefIdx - leftMrlUnitNum * unitHeight + 1; i++)
          {
            ptrDst[i + predStride] = lastAvailSample;
          }
        }
        if (m_intraOBMCNeighState == INTRA_OBMC_ONLY_LEFT_AVAIL)
        {
          for (int j = 0; j < multiRefIdx - aboveMrlUnitNum * unitWidth + 1; j++)
          {
            ptrDst[j] = lastAvailSample;
          }
        }
      }
      else
      {
        int numSamplesInUnit = (currUnit == totalUnits - 1) ? ((predSize % unitWidth == 0) ? unitWidth : predSize % unitWidth) : unitWidth;
        for (int j = lastAvailCol + 1; j <= lastAvailCol + numSamplesInUnit; j++)
        {
          ptrDst[j] = lastAvailSample;
        }
      }
#else
      if (currUnit < totalLeftUnits)
      {
        for (int i = lastAvailRow - 1; i >= lastAvailRow - unitHeight; i--)
        {
          ptrDst[i + predStride] = lastAvailSample;
        }
      }
      else if (currUnit == totalLeftUnits)
      {
        for (int i = 0; i < multiRefIdx + 1; i++)
        {
          ptrDst[i + predStride] = lastAvailSample;
        }
        for (int j = 0; j < multiRefIdx + 1; j++)
        {
          ptrDst[j] = lastAvailSample;
        }
      }
      else
      {
        int numSamplesInUnit = (currUnit == totalUnits - 1) ? ((predSize % unitWidth == 0) ? unitWidth : predSize % unitWidth) : unitWidth;
        for (int j = lastAvailCol + 1; j <= lastAvailCol + numSamplesInUnit; j++)
        {
          ptrDst[j] = lastAvailSample;
        }
      }
#endif
    }
    lastAvailUnit = currUnit;
    currUnit++;
  }
}
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
void IntraPrediction::xPredIntraPnn(const CPelBuf& recoBuf, PelBuf& pDst, const CPelBuf& srcBuf, CodingUnit& cu, const ComponentID compID
#if JVET_AK0118_BF_FOR_INTRA_PRED
 , bool applyBf
#endif
  )
{
  const CompArea& area = cu.block(compID);
  const ChannelType chType = toChannelType(compID);
  const CodingStructure& cs = *cu.cs;
  const SPS& sps = *cs.sps;
  m_intraPredNN.collectContextWidthHeightMasksInPixels(area, recoBuf.buf, recoBuf.stride, sps.getBitDepth(chType), cu, compID);
  bool isPredictionRun = false;
  m_intraPredNN.predictPnn(pDst, srcBuf, sps.getBitDepth(chType), area, isPredictionRun);
#if JVET_AK0118_BF_FOR_INTRA_PRED
  PelBuf predictedBuf( m_intraPredNN.getNnIntraPredPtr(), pDst.width, pDst.height);
  if( applyBf && isPredictionRun )
  {
    int blkWidth = pDst.width;
    int blkHeight = pDst.height;
    int blkQp = cu.qp;
    CodingStructure &cs = *cu.cs;
    const ClpRng& clpRng(cs.slice->clpRng(compID));

    bilateralFilterPredDiamond5x5Clip(cs, toChannelType(compID), predictedBuf, blkWidth, blkHeight, blkQp, clpRng, true, cu );
  }
#endif
#if JVET_AK0118_BF_FOR_INTRA_PRED
  pDst.copyFrom(predictedBuf);
#endif
  if (isPredictionRun)
  {
    int secondDimdIntraDir;
    const int pnnDimdMode = deriveIpmForTransform(cu, pDst, secondDimdIntraDir);
    secondDimdIntraDir = secondDimdIntraDir == PLANAR_IDX ? DC_IDX : secondDimdIntraDir;
    m_intraPredNN.setEquivalentIntraDir(compID, pnnDimdMode, secondDimdIntraDir);
  }
  cu.indicesRepresentationPnn[compID] = m_intraPredNN.getEquivalentIntraDir(compID);
}
#endif
#if PDP
bool xFillReferenceSamplesL(const CPelBuf &refBuf, Pel *ref, int numTemplateLines, int w, int h, int pw, int ph)
{
  int numMRLLeft = numTemplateLines;
  int numMRLTop = numTemplateLines;

  // buffer for top neighbors ( corner included )
  int buf1W = numMRLLeft + w;
  int buf1H = numMRLTop;

  int bs1 = buf1W * buf1H;

  // buffer for left neighbors
  int buf2W = numMRLLeft;
  int buf2H = h;

  CPelBuf refBuf1 = refBuf.subBuf(Position(0, 0), Size(buf1W, buf1H));
  CPelBuf refBuf2 = refBuf.subBuf(Position(0, numMRLTop), Size(buf2W, buf2H));

  PelBuf  targetBuf1 = PelBuf(ref, buf1W, Size(buf1W, buf1H));
  PelBuf  targetBuf2 = PelBuf(ref + bs1, buf2W, Size(buf2W, buf2H));

  targetBuf1.padCopyFrom(refBuf1, buf1W, buf1H, pw, 0);
  targetBuf2.padCopyFrom(refBuf2, buf2W, buf2H, 0, ph);

  return true;
}

void IntraPrediction::xFillReferenceSamples2(const CPelBuf &recoBuf, const CompArea &area, const CodingUnit &cu)
{
  const int sizeIdx = getPdpSizeIdx( cu.lumaSize() );

  if ( sizeIdx < 0 || sizeIdx == 6 || sizeIdx == 7 || sizeIdx == 11 || sizeIdx == 12 )
  {
    m_refAvailable = false;
    return;
  }

#if PDP
  const bool sizeAvailable = g_validSize[ sizeIdx ] || g_validSizeMip[ sizeIdx ];
#else
  const bool sizeAvailable = g_validSize[ sizeIdx ];
#endif

  const ChannelType      chType = toChannelType(area.compID);
  const CodingStructure &cs = *cu.cs;
  const SPS             &sps = *cs.sps;
  const PreCalcValues   &pcv = *cs.pcv;

#if !JVET_AJ0249_NEURAL_NETWORK_BASED
  const int multiRefIdx = (area.compID == COMPONENT_Y) ? cu.firstPU->multiRefIdx : 0;
#endif

#if JVET_AJ0249_NEURAL_NETWORK_BASED
  if (sizeAvailable)
#else
  if( area.compID == COMPONENT_Y
    && sizeAvailable
#if !PDP
    && !cu.mipFlag
#endif
#if JVET_AC0105_DIRECTIONAL_PLANAR
    && cu.plIdx == PlanarMode::PLANAR
#endif
    && multiRefIdx == 0 )
#endif
  {
    const int  tuWidth = area.width;
    const int  tuHeight = area.height;
    const int  predSize = tuWidth << 1;
    const int  predHSize = tuHeight << 1;

    const bool noShift = pcv.noChroma2x2 && area.width == 4; // don't shift on the lowest level (chroma not-split)
    const int  unitWidth = tuWidth <= 2 && isLuma( area.compID ) ? tuWidth : pcv.minCUWidth >> ( noShift ? 0 : getComponentScaleX( area.compID, sps.getChromaFormatIdc() ) );
    const int  unitHeight = tuHeight <= 2 && isLuma( area.compID ) ? tuHeight : pcv.minCUHeight >> ( noShift ? 0 : getComponentScaleY( area.compID, sps.getChromaFormatIdc() ) );

    const int  totalAboveUnits = ( predSize + ( unitWidth - 1 ) ) / unitWidth;
    const int  totalLeftUnits = ( predHSize + ( unitHeight - 1 ) ) / unitHeight;
    const int  totalUnits = totalAboveUnits + totalLeftUnits + 1; //+1 for top-left
    const int  numAboveUnits = std::max<int>( tuWidth / unitWidth, 1 );
    const int  numLeftUnits = std::max<int>( tuHeight / unitHeight, 1 );
    const int  numAboveRightUnits = totalAboveUnits - numAboveUnits;
    const int  numLeftBelowUnits = totalLeftUnits - numLeftUnits;

    CHECK( numAboveUnits <= 0 || numLeftUnits <= 0 || numAboveRightUnits <= 0 || numLeftBelowUnits <= 0, "Size not supported" );

    // ----- Step 1: analyze neighborhood -----
    const Position posLT = area;
    const Position posRT = area.topRight();
    const Position posLB = area.bottomLeft();

    bool neighborFlags[4 * MAX_NUM_PART_IDXS_IN_CTU_WIDTH + 1] = { false };
    int numIntraNeighbor = 0;

    neighborFlags[ totalLeftUnits ] = isAboveLeftAvailable( cu, chType, posLT );
    numIntraNeighbor += neighborFlags[ totalLeftUnits ] ? 1 : 0;
    numIntraNeighbor += isAboveAvailable( cu, chType, posLT, numAboveUnits, unitWidth, ( neighborFlags + totalLeftUnits + 1 ) );
    numIntraNeighbor += isAboveRightAvailable( cu, chType, posRT, numAboveRightUnits, unitWidth, ( neighborFlags + totalLeftUnits + 1 + numAboveUnits ) );
    numIntraNeighbor += isLeftAvailable( cu, chType, posLT, numLeftUnits, unitHeight, ( neighborFlags + totalLeftUnits - 1 ) );
    numIntraNeighbor += isBelowLeftAvailable( cu, chType, posLB, numLeftBelowUnits, unitHeight, ( neighborFlags + totalLeftUnits - 1 - numLeftUnits ) );

    const ptrdiff_t srcStride = recoBuf.stride;

    if( numIntraNeighbor > ( numAboveUnits + numLeftUnits ) )
    {
      m_refAvailable = true;

      for( int i = numLeftUnits; i <= ( totalLeftUnits + numAboveUnits ); ++i )
      {
        if( !neighborFlags[ i ] )
        {
          m_refAvailable = false;
          return;
        }
      }

      int endUnit = totalLeftUnits + 1 + numAboveUnits;
      while( neighborFlags[ endUnit ] && endUnit != totalUnits )
      {
        ++endUnit;
      }

      int startUnit = 0;
      while( !neighborFlags[ startUnit ] )
      {
        ++startUnit;
      }

      const int numMRLLeft = g_sizeData[ sizeIdx ][ 5 ];
      const int numMRLTop = g_sizeData[ sizeIdx ][ 6 ];

      if( m_refAvailable )
      {
        Position refPos = posLT.offset( -numMRLLeft, -numMRLTop );
        if( !( cs.isDecomp( refPos, chType ) && cs.getCURestricted( refPos, cu, chType ) ) )
        {
          m_refAvailable = false;
          return;
        }
      }

      if( m_refAvailable )
      {
        int padW = ( totalUnits - endUnit ) * 4;
        int padH = startUnit * 4;
        int sizeW = tuWidth << 1;
        int sizeH = tuHeight << 1;

        CPelBuf refBuf = CPelBuf( recoBuf.buf - numMRLTop * srcStride - numMRLLeft, recoBuf.stride, Size( sizeW + numMRLLeft, sizeH + numMRLTop ) );
        xFillReferenceSamplesL( refBuf, m_ref, numMRLTop, sizeW, sizeH, padW, padH );
        xFillReferenceSamplesL( refBuf, m_refShort, numMRLTop, tuWidth, tuHeight, 0, 0 );
      }
    }
  }
}
#endif
void IntraPrediction::xFilterReferenceSamples(const Pel *refBufUnfiltered, Pel *refBufFiltered, const CompArea &area,
                                              const SPS &sps, int multiRefIdx)
{
  if (area.compID != COMPONENT_Y)
  {
    multiRefIdx = 0;
  }
  const int predSize = m_topRefLength + multiRefIdx;
  const int predHSize = m_leftRefLength + multiRefIdx;

  const ptrdiff_t predStride = m_refBufferStride[area.compID];

  const Pel topLeft =
    (refBufUnfiltered[0] + refBufUnfiltered[1] + refBufUnfiltered[predStride] + refBufUnfiltered[predStride + 1] + 2)
    >> 2;

  refBufFiltered[0] = topLeft;


#if INTRA_OBMC
  if (!(m_intraOBMCNeighState == INTRA_OBMC_ONLY_LEFT_AVAIL && m_refSampleForOBMC))
  {
#endif
    for (int i = 1; i < predSize; i++)
    {
      refBufFiltered[i] = (refBufUnfiltered[i - 1] + 2 * refBufUnfiltered[i] + refBufUnfiltered[i + 1] + 2) >> 2;
    }
#if INTRA_OBMC
  }
#endif
  refBufFiltered[predSize] = refBufUnfiltered[predSize];

  refBufFiltered += predStride;
  refBufUnfiltered += predStride;

  refBufFiltered[0] = topLeft;

#if INTRA_OBMC
  if (!(m_intraOBMCNeighState == INTRA_OBMC_ONLY_ABOVE_AVAIL && m_refSampleForOBMC))
  {
#endif
    for (int i = 1; i < predHSize; i++)
    {
      refBufFiltered[i] = (refBufUnfiltered[i - 1] + 2 * refBufUnfiltered[i] + refBufUnfiltered[i + 1] + 2) >> 2;
    }
#if INTRA_OBMC
  }
#endif
  refBufFiltered[predHSize] = refBufUnfiltered[predHSize];
}

#if TIMD || SGPM || JVET_AH0136_CHROMA_REORDERING
Pel IntraPrediction::xGetPredTimdValDc( const CPelBuf &pSrc, const Size &dstSize, TemplateType eTempType, int iTempHeight, int iTempWidth )
{
  int idx, sum = 0;
  Pel dcVal;
  const int width  = dstSize.width;
  const int height = dstSize.height;
  auto denom     = (width == height) ? (width << 1) : std::max(width,height);
  auto divShift  = floorLog2(denom);
  auto divOffset = (denom >> 1);

  if (eTempType == TemplateType::LEFT_NEIGHBOR)
  {
    denom = height;
    divShift = floorLog2(denom);
    divOffset = (denom >> 1);
    for(idx = 0; idx < height; idx++)
      sum += pSrc.at(1 + idx, 1);
    dcVal = (sum + divOffset) >> divShift;
    return dcVal;
  }
  else if (eTempType == TemplateType::ABOVE_NEIGHBOR)
  {
    denom = width;
    divShift = floorLog2(denom);
    divOffset = (denom >> 1);
    for(idx = 0; idx < width; idx++)
      sum += pSrc.at( 1 + idx, 0);
    dcVal = (sum + divOffset) >> divShift;
    return dcVal;
  }

  if ( width >= height )
  {
    for( idx = 0; idx < width; idx++ )
    {
      sum += pSrc.at(iTempWidth + 1 + idx, 0);
    }
  }
  if ( width <= height )
  {
    for( idx = 0; idx < height; idx++ )
    {
      sum += pSrc.at(iTempHeight + 1 + idx, 1);
    }
  }
  dcVal = (sum + divOffset) >> divShift;
  return dcVal;
}

#if (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
void IntraPrediction::predUsingBv(Pel* piPred, ptrdiff_t uiStride, Mv Bv, CodingUnit cu
#if JVET_AH0200_INTRA_TMP_BV_REORDER
  , bool isIntBv
#endif
)
{
#if JVET_AH0200_INTRA_TMP_BV_REORDER
  bool isFracMv = !isIntBv && Bv.isFracMv();
  if (isFracMv)
  {
    PelUnitBuf tempPUBuf(cu.firstPU->chromaFormat, PelBuf(piPred, uiStride, cu.lwidth(), cu.lheight()));
    m_pcInterPred->getPredIBCBlk(*cu.firstPU, COMPONENT_Y, cu.cs->picture, Bv, tempPUBuf, false, true);
    return;
  }
  if (!isIntBv)
  {
    Bv.set(Bv.hor >> MV_FRACTIONAL_BITS_INTERNAL, Bv.ver >> MV_FRACTIONAL_BITS_INTERNAL);
  }
#else
  if (!PU::validItmpBv(*cu.firstPU, Bv.hor, Bv.ver)) {
    std::cout << ",";
  }
  else if (Bv.hor == 0 && Bv.ver == 0) {
    std::cout << "22";

  }
  //CHECK(!PU::validItmpBv(*cu.firstPU, Bv.hor, Bv.ver), "wrong bv");
#endif
  const int uiHeight = cu.lheight();
  const int uiWidth = cu.lwidth();
  const Pel* ref = cu.cs->picture->getRecoBuf(cu.Y()).buf;
  const ptrdiff_t  picStride = cu.cs->picture->getRecoBuf(cu.Y()).stride;

  const int iOffsetY = Bv.ver;
  const int iOffsetX = Bv.hor;
  const Pel* refTarget = ref + iOffsetY * picStride + iOffsetX;   // refTarget
  for (unsigned int uiY = 0; uiY < uiHeight; uiY++)
  {
    memcpy(piPred, refTarget, uiWidth * sizeof(Pel));
    refTarget += picStride;
    piPred += uiStride;
  }
}

void IntraPrediction::predTimdIbcItmp(const ComponentID compId, const PredictionUnit& pu, Mv Bv, Pel* pPred, ptrdiff_t uiStride, uint32_t iWidth, uint32_t iHeight, TemplateType eTempType, int32_t iTemplateWidth, int32_t iTemplateHeight, Pel* piOrg, ptrdiff_t picStride)
{

#if JVET_AH0200_INTRA_TMP_BV_REORDER
  piOrg += Bv.hor + Bv.ver * picStride;
#endif
  for (int y = 0; y < iHeight; y++, pPred += uiStride, piOrg += picStride)
  {
    Pel* org = piOrg;
    Pel* prd = pPred;
    for (int x = 0; x < iWidth; x++)
    {
      if (x >= iTemplateWidth && y >= iTemplateHeight)
      {
        org++;
        prd++;
#if JVET_AH0200_INTRA_TMP_BV_REORDER        
        break;
#endif
        continue;
      }
      // speed up
      if (x < iTemplateWidth && y < iTemplateHeight)
      {
        org++;
        prd++;
        continue; // keeping only up and left
      }

#if JVET_AH0200_INTRA_TMP_BV_REORDER
      *prd = *org;
#else
      int bvx = Bv.hor;
      int bvy = Bv.ver;
      *prd = org[bvx + bvy * picStride];
#endif
      org++;
      prd++;
    }
  }

}
#endif

void IntraPrediction::predTimdIntraAng( const ComponentID compId, const PredictionUnit &pu, uint32_t uiDirMode, Pel* pPred, ptrdiff_t uiStride, uint32_t iWidth, uint32_t iHeight, TemplateType eTempType, int32_t iTemplateWidth, int32_t iTemplateHeight)
{
  const ComponentID compID       = MAP_CHROMA( compId );

  const int srcStride  = m_refBufferStride[compID];
  const int srcHStride = 2;

  const CPelBuf & srcBuf = CPelBuf(getPredictorPtr(compID), srcStride, srcHStride);
  const ClpRng& clpRng(pu.cu->cs->slice->clpRng(compID));

  switch (uiDirMode)
  {
    case(PLANAR_IDX): xPredTimdIntraPlanar(srcBuf, pPred, uiStride, iWidth, iHeight, eTempType, iTemplateWidth, iTemplateHeight); break;
    case(DC_IDX):     xPredTimdIntraDc(pu, srcBuf, pPred, uiStride, iWidth, iHeight, eTempType, iTemplateWidth, iTemplateHeight); break;
#if JVET_AH0136_CHROMA_REORDERING
    default:          xPredTimdIntraAng(srcBuf, clpRng, pPred, uiStride, iWidth, iHeight, eTempType, iTemplateWidth, iTemplateHeight, uiDirMode, toChannelType(compID)); break;
#else
    default:          xPredTimdIntraAng(srcBuf, clpRng, pPred, uiStride, iWidth, iHeight, eTempType, iTemplateWidth, iTemplateHeight, uiDirMode); break;
#endif
  }

  if (m_ipaParam.applyPDPC && (uiDirMode == PLANAR_IDX || uiDirMode == DC_IDX))
  {
    xIntraPredTimdPlanarDcPdpc(srcBuf, pPred, uiStride, iWidth, iHeight, eTempType, iTemplateWidth, iTemplateHeight);
  }
}

void IntraPrediction::xPredTimdIntraPlanar( const CPelBuf &pSrc, Pel* rpDst, ptrdiff_t iDstStride, int width, int height, TemplateType eTempType, int iTemplateWidth, int iTemplateHeight )
{
  static int leftColumn[MAX_CU_SIZE+DIMD_MAX_TEMP_SIZE+1] = {0}, topRow[MAX_CU_SIZE+DIMD_MAX_TEMP_SIZE+1] ={0}, bottomRow[MAX_CU_SIZE+DIMD_MAX_TEMP_SIZE] = {0}, rightColumn[MAX_CU_SIZE+DIMD_MAX_TEMP_SIZE]={0};
  if(eTempType == TemplateType::LEFT_ABOVE_NEIGHBOR)
  {
    //predict above template
    {
      uint32_t w = width - iTemplateWidth;
      const uint32_t log2W = floorLog2( w );
      const uint32_t log2H = floorLog2( iTemplateHeight );
      const uint32_t offset = 1 << (log2W + log2H);
      for(int k = 0; k < w + 1; k++)
      {
        topRow[k] = pSrc.at( k + iTemplateWidth + 1, 0 );
      }
      for (int k=0; k < iTemplateHeight + 1; k++)
      {
        leftColumn[k] = pSrc.at( k + 1, 1 );
      }

      int bottomLeft = leftColumn[iTemplateHeight];
      int topRight = topRow[w];
      for(int k = 0; k < w; k++)
      {
        bottomRow[k]  = bottomLeft - topRow[k];
        topRow[k]     = topRow[k] << log2H;
      }
      for(int k = 0; k < iTemplateHeight; k++)
      {
        rightColumn[k]  = topRight - leftColumn[k];
        leftColumn[k]   = leftColumn[k] << log2W;
      }

      const uint32_t finalShift = 1 + log2W + log2H;
      for (int y = 0; y < iTemplateHeight; y++)
      {
        int horPred = leftColumn[y];
        for (int x = 0; x < w; x++)
        {
          horPred   += rightColumn[y];
          topRow[x] += bottomRow[x];
          int vertPred = topRow[x];
          rpDst[y*iDstStride+x + iTemplateWidth] = ( ( horPred << log2H ) + ( vertPred << log2W ) + offset ) >> finalShift;
        }
      }
    }

    //predict left template
    {
      uint32_t h = height - iTemplateHeight;
      const uint32_t log2W = floorLog2( iTemplateWidth );
      const uint32_t log2H = floorLog2( h );
      const uint32_t offset = 1 << (log2W + log2H);
      for (int k = 0; k < h + 1; k++)
      {
        leftColumn[k] = pSrc.at( k + iTemplateHeight + 1, 1 );
      }
      for(int k = 0; k < iTemplateWidth + 1; k++)
      {
        topRow[k] = pSrc.at( k + 1, 0 );
      }
      int bottomLeft = leftColumn[h];
      int topRight = topRow[iTemplateWidth];
      for(int k = 0; k < iTemplateWidth; k++)
      {
        bottomRow[k]  = bottomLeft - topRow[k];
        topRow[k]     = topRow[k] << log2H;
      }
      for(int k = 0; k < h; k++)
      {
        rightColumn[k]  = topRight - leftColumn[k];
        leftColumn[k]   = leftColumn[k] << log2W;
      }
      const uint32_t finalShift = 1 + log2W + log2H;
      for (int y = 0; y < height; y++)
      {
        int horPred = leftColumn[y];
        for (int x = 0; x < iTemplateWidth; x++)
        {
          horPred   += rightColumn[y];
          topRow[x] += bottomRow[x];
          int vertPred = topRow[x];
          rpDst[(y + iTemplateHeight)*iDstStride+x] = ( ( horPred << log2H ) + ( vertPred << log2W ) + offset ) >> finalShift;
        }
      }
    }
  }
  else if(eTempType == TemplateType::LEFT_NEIGHBOR)
  {
    const uint32_t log2W = floorLog2( iTemplateWidth );
    const uint32_t log2H = floorLog2( height );
    const uint32_t offset = 1 << (log2W + log2H);
    for (int k = 0; k < height + 1; k++)
    {
      leftColumn[k] = pSrc.at( k + iTemplateHeight + 1, 1 );
    }
    for(int k = 0; k < iTemplateWidth + 1; k++)
    {
      topRow[k] = pSrc.at( k + 1, 0 );
    }

    int bottomLeft = leftColumn[height];
    int topRight = topRow[iTemplateWidth];
    for(int k = 0; k < iTemplateWidth; k++)
    {
      bottomRow[k]  = bottomLeft - topRow[k];
      topRow[k]     = topRow[k] << log2H;
    }
    for(int k = 0; k < height; k++)
    {
      rightColumn[k]  = topRight - leftColumn[k];
      leftColumn[k]   = leftColumn[k] << log2W;
    }

    const uint32_t finalShift = 1 + log2W + log2H;
    for (int y = 0; y < height; y++)
    {
      int horPred = leftColumn[y];
      for (int x = 0; x < iTemplateWidth; x++)
      {
        horPred   += rightColumn[y];
        topRow[x] += bottomRow[x];
        int vertPred = topRow[x];
        rpDst[y*iDstStride+x] = ( ( horPred << log2H ) + ( vertPred << log2W ) + offset ) >> finalShift;
      }
    }
  }
  else if(eTempType == TemplateType::ABOVE_NEIGHBOR)
  {
    const uint32_t log2W = floorLog2( width );
    const uint32_t log2H = floorLog2( iTemplateHeight );
    const uint32_t offset = 1 << (log2W + log2H);
    for(int k = 0; k < width + 1; k++)
    {
      topRow[k] = pSrc.at( k + iTemplateWidth + 1, 0 );
    }
    for (int k=0; k < iTemplateHeight + 1; k++)
    {
      leftColumn[k] = pSrc.at( k + 1, 1 );
    }

    int bottomLeft = leftColumn[iTemplateHeight];
    int topRight = topRow[width];
    for(int k=0;k<width;k++)
    {
      bottomRow[k]  = bottomLeft - topRow[k];
      topRow[k]     = topRow[k] << log2H;
    }
    for(int k = 0; k < iTemplateHeight; k++)
    {
      rightColumn[k]  = topRight - leftColumn[k];
      leftColumn[k]   = leftColumn[k] << log2W;
    }

    const uint32_t finalShift = 1 + log2W + log2H;
    for (int y = 0; y < iTemplateHeight; y++)
    {
      int horPred = leftColumn[y];
      for (int x = 0; x < width; x++)
      {
        horPred   += rightColumn[y];
        topRow[x] += bottomRow[x];
        int vertPred = topRow[x];
        rpDst[y*iDstStride+x] = ( ( horPred << log2H ) + ( vertPred << log2W ) + offset ) >> finalShift;
      }
    }
  }
  else
  {
    CHECK(true, "wrong case");
  }
}

void IntraPrediction::xPredTimdIntraDc( const PredictionUnit &pu, const CPelBuf &pSrc, Pel* pDst, ptrdiff_t iDstStride, int iWidth, int iHeight, TemplateType eTempType, int iTemplateWidth, int iTemplateHeight )
{
#if JVET_AH0136_CHROMA_REORDERING
  const Size& dstSize = Size(iWidth - iTemplateWidth, iHeight - iTemplateHeight);
#else
  const Size &dstSize = Size(pu.lwidth(), pu.lheight());
#endif
  const Pel dcval = xGetPredTimdValDc( pSrc, dstSize, eTempType, iTemplateHeight, iTemplateWidth );
  if(eTempType == TemplateType::LEFT_ABOVE_NEIGHBOR)
  {
    for (int y = 0; y < iHeight; y++,pDst += iDstStride)
    {
      if(y < iTemplateHeight)
      {
        for (int x = iTemplateWidth; x < iWidth; x++)
        {
          pDst[x] = dcval;
        }
      }
      else
      {
        for (int x = 0; x < iTemplateWidth; x++)
        {
          pDst[x] = dcval;
        }
      }
    }
  }
  else if(eTempType == TemplateType::LEFT_NEIGHBOR)
  {
    for (int y = 0; y < iHeight; y++, pDst += iDstStride)
    {
      for (int x = 0; x < iTemplateWidth; x++)
      {
        pDst[x] = dcval;
      }
    }
  }
  else if(eTempType == TemplateType::ABOVE_NEIGHBOR)
  {
    for (int y = 0; y < iTemplateHeight; y++, pDst+=iDstStride)
    {
      for (int x = 0; x < iWidth; x++)
      {
        pDst[x] = dcval;
      }
    }
  }
  else
  {
    CHECK( true, "wrong case" );
  }
}

#if SGPM
void IntraPrediction::initPredTimdIntraParams(const PredictionUnit& pu, const CompArea area, int dirMode, bool bSgpm, bool checkWideAngle)
#else
void IntraPrediction::initPredTimdIntraParams(const PredictionUnit& pu, const CompArea area, int dirMode, bool checkWideAngle)
#endif
{
  const Size   puSize    = Size( area.width, area.height );
  const Size&  blockSize = puSize;
#if SGPM
  const int     predMode = checkWideAngle ? getWideAngleExt(blockSize.width, blockSize.height, dirMode, bSgpm)
#else
  const int     predMode = checkWideAngle ? getWideAngleExt(blockSize.width, blockSize.height, dirMode)
#endif
                                          : getTimdWideAngleExt(blockSize.width, blockSize.height, dirMode);;
  m_ipaParam.isModeVer            = predMode >= EXT_DIA_IDX;
  m_ipaParam.refFilterFlag        = false;
  m_ipaParam.interpolationFlag    = false;
  m_ipaParam.applyPDPC            = puSize.width >= MIN_TB_SIZEY && puSize.height >= MIN_TB_SIZEY;
  const int    intraPredAngleMode = (m_ipaParam.isModeVer) ? predMode - EXT_VER_IDX : -(predMode - EXT_HOR_IDX);

  int absAng = 0;
  static const int extAngTable[64]    = { 0, 1, 2, 3, 4, 5, 6,7, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 43, 46, 49, 52, 55, 58, 61, 64, 67, 70, 74, 78, 84, 90, 96, 102, 108, 114, 121, 128, 137, 146, 159, 172, 188, 204, 230, 256, 299, 342, 427, 512, 597, 682, 853, 1024, 1536, 2048, 3072 };
  static const int extInvAngTable[64] = { 0, 32768, 16384, 10923, 8192, 6554, 5461, 4681, 4096, 3277, 2731, 2341, 2048, 1820, 1638, 1489, 1365, 1260, 1170, 1092, 1024, 964, 910, 862, 819, 762, 712, 669, 630, 596, 565, 537, 512, 489, 468, 443, 420, 390, 364, 341, 321, 303, 287, 271, 256, 239, 224, 206, 191, 174, 161, 142, 128, 110, 96, 77, 64, 55, 48, 38, 32, 21, 16, 11 }; // (512 * 64) / Angle

  const int     absAngMode         = abs(intraPredAngleMode);
  const int     signAng            = intraPredAngleMode < 0 ? -1 : 1;
                absAng             = extAngTable  [absAngMode];

  m_ipaParam.absInvAngle              = extInvAngTable[absAngMode];
  m_ipaParam.intraPredAngle        = signAng * absAng;

  if (dirMode > 1)
  {
    if (intraPredAngleMode < 0)
    {
      m_ipaParam.applyPDPC = false;
    }
    else if (intraPredAngleMode > 0)
    {
      const int sideSize = m_ipaParam.isModeVer ? puSize.height : puSize.width;
      const int maxScale = 2;
#if GRAD_PDPC
      m_ipaParam.useGradPDPC = false;
#endif
      m_ipaParam.angularScale = std::min(maxScale, floorLog2(sideSize) - (floorLog2(3 * m_ipaParam.absInvAngle - 2) - 8));
#if GRAD_PDPC
      if (m_ipaParam.angularScale < 0)
      {
        m_ipaParam.angularScale = (floorLog2(puSize.width) + floorLog2(puSize.height) - 2) >> 2;
        m_ipaParam.useGradPDPC = true;
      }
#endif
      m_ipaParam.applyPDPC &= m_ipaParam.angularScale >= 0;
    }
  }
}

void IntraPrediction::xPredTimdIntraAng( const CPelBuf &pSrc, const ClpRng& clpRng, Pel* pTrueDst, ptrdiff_t iDstStride, int iWidth, int iHeight, TemplateType eTempType, int iTemplateWidth , int iTemplateHeight, uint32_t dirMode
#if JVET_AH0136_CHROMA_REORDERING
  , const ChannelType channelType
#endif
)
{
  int width = iWidth;
  int height = iHeight;
  const bool bIsModeVer     = m_ipaParam.isModeVer;
  const int  intraPredAngle = m_ipaParam.intraPredAngle;
  const int  invAngle       = m_ipaParam.absInvAngle;

  constexpr size_t main = MAX_CU_SIZE << 3;
#if INTRA_EXT_TAP
  constexpr size_t extra = 5;
#else
  constexpr size_t extra = 3;
#endif
  Pel* refMain;
  Pel* refSide;
  Pel refAbove[main + extra + 33 * MAX_REF_LINE_IDX];
  Pel refLeft[main + extra + 33 * MAX_REF_LINE_IDX];

  // Initialize the Main and Left reference array.
  if (intraPredAngle < 0)
  {
    for (int x = 0; x <= width + 1; x++)
    {
      refAbove[x + height] = pSrc.at(x, 0);
    }
    for (int y = 0; y <= height + 1; y++)
    {
      refLeft[y + width] = pSrc.at(y, 1);
    }
    refMain = bIsModeVer ? refAbove + height : refLeft + width;
    refSide = bIsModeVer ? refLeft + width : refAbove + height;
    // Extend the Main reference to the left.
    int sizeSide = bIsModeVer ? height : width;
    for (int k = -sizeSide; k <= -1; k++)
    {
      refMain[k] = refSide[std::min((-k * invAngle + 256) >> 9, sizeSide)];
    }
  }
  else
  {
    for (int x = 0; x <= m_topRefLength; x++)
    {
      refAbove[x] = pSrc.at(x, 0);
    }
    for (int y = 0; y <= m_leftRefLength; y++)
    {
      refLeft[y] = pSrc.at(y, 1);
    }
    refMain = bIsModeVer ? refAbove : refLeft;
    refSide = bIsModeVer ? refLeft : refAbove;
    // Extend main reference to right using replication
    const int log2Ratio = floorLog2(width - iTemplateWidth) - floorLog2(height - iTemplateHeight);
    const int s         = std::max<int>(0, bIsModeVer ? log2Ratio : -log2Ratio);
    const int maxIndex  = (std::max(iTemplateWidth, iTemplateHeight) << s) + 2 + std::max(iTemplateWidth, iTemplateHeight);
    const int refLength = bIsModeVer ? m_topRefLength : m_leftRefLength;
    const Pel val       = refMain[refLength];
    for (int z = 1; z <= maxIndex; z++)
    {
      refMain[refLength + z] = val;
    }
  }

  // swap width/height if we are doing a horizontal mode:
  static Pel tempArray[(MAX_CU_SIZE+DIMD_MAX_TEMP_SIZE)*(MAX_CU_SIZE+DIMD_MAX_TEMP_SIZE)];  ///< buffer size may not be big enough
  const ptrdiff_t dstStride = bIsModeVer ? iDstStride : (MAX_CU_SIZE+DIMD_MAX_TEMP_SIZE);
  Pel *pDst = bIsModeVer ? pTrueDst : tempArray;
  if (!bIsModeVer)
  {
    std::swap(width, height);
    std::swap(iTemplateWidth, iTemplateHeight);
  }

  if( intraPredAngle == 0 )  // pure vertical or pure horizontal
  {
    if(eTempType == TemplateType::LEFT_ABOVE_NEIGHBOR)
    {
      if (m_ipaParam.applyPDPC)
      {
        int scale = (floorLog2(width) + floorLog2(height) - 2) >> 2;
        xIntraPredTimdHorVerPdpc(pDst, dstStride, refSide, width, iTemplateHeight, iTemplateWidth, 0, scale, refMain, clpRng);
        xIntraPredTimdHorVerPdpc(pDst+iTemplateHeight*dstStride, dstStride, refSide, iTemplateWidth, height, 0, iTemplateHeight, scale, refMain, clpRng);
      }
      else
      {
        for (int y = 0; y < iTemplateHeight; y++)
        {
          memcpy(pDst + y * dstStride + iTemplateWidth, &refMain[iTemplateWidth + 1], (width - iTemplateWidth) * sizeof(Pel));
        }
        for (int y = iTemplateHeight; y < height; y++)
        {
          memcpy(pDst + y * dstStride, &refMain[1], iTemplateWidth * sizeof(Pel));
        }
      }
    }
    else if(eTempType == TemplateType::LEFT_NEIGHBOR || eTempType == TemplateType::ABOVE_NEIGHBOR)
    {
      if((eTempType == TemplateType::LEFT_NEIGHBOR && bIsModeVer)||(eTempType == TemplateType::ABOVE_NEIGHBOR && !bIsModeVer))
      {
        if (m_ipaParam.applyPDPC)
        {
          const int scale   = (floorLog2(width) + floorLog2(height) - 2) >> 2;
          xIntraPredTimdHorVerPdpc(pDst, dstStride, refSide, iTemplateWidth, height, 0, 0, scale, refMain, clpRng);
        }
        else
        {
          for (int y = 0; y < height; y++)
          {
            for (int x = 0; x < iTemplateWidth; x++)
            {
              pDst[y * dstStride+x] = refMain[x + 1];
            }
          }
        }
      }
      else
      {
        if (m_ipaParam.applyPDPC)
        {
          const int scale   = (floorLog2(width) + floorLog2(height) - 2) >> 2;
          xIntraPredTimdHorVerPdpc(pDst, dstStride, refSide, width, iTemplateHeight, 0, 0, scale, refMain, clpRng);
        }
        else
        {
          for (int y = 0; y < iTemplateHeight; y++)
          {
            memcpy(pDst + y * dstStride, &refMain[1], width * sizeof(Pel));
          }
        }
      }
    }
    else
    {
      CHECK( true, "wrong case" );
    }
  }
  else
  {
    Pel *pDsty=pDst;
#if JVET_AH0136_CHROMA_REORDERING
#if GRAD_PDPC
    bool bExtIntraDir = isLuma(channelType);
#endif
    bool bIntSlope = isLuma(channelType) ? isIntegerSlopeExt(abs(intraPredAngle)) : isIntegerSlope(abs(intraPredAngle));
    if (!bIntSlope)
#else
    if (!isIntegerSlopeExt(abs(intraPredAngle)))
#endif
    {
      int deltaPos = intraPredAngle;
      if (eTempType == TemplateType::LEFT_ABOVE_NEIGHBOR)
      {
        Pel *pDsty=pDst;
#if JVET_AH0136_CHROMA_REORDERING
        if (isLuma(channelType))
        {
#endif
          // Above template
          xIntraPredTimdAngLuma(pDsty, dstStride, refMain, width, iTemplateHeight, deltaPos, intraPredAngle, clpRng, iTemplateWidth, 0);
          // Left template
          for (int y = 0; y < iTemplateHeight; y++)
          {
            deltaPos += intraPredAngle;
          }
          xIntraPredTimdAngLuma(pDsty, dstStride, refMain, iTemplateWidth, height, deltaPos, intraPredAngle, clpRng, 0, iTemplateHeight);
#if JVET_AH0136_CHROMA_REORDERING
        }
        else
        {
          // Above template
          xIntraPredTimdAngChroma(pDsty, dstStride, refMain, width, iTemplateHeight, deltaPos, intraPredAngle, clpRng, iTemplateWidth, 0);
          // Left template
          for (int y = 0; y < iTemplateHeight; y++)
          {
            deltaPos += intraPredAngle;
          }
          xIntraPredTimdAngChroma(pDsty, dstStride, refMain, iTemplateWidth, height, deltaPos, intraPredAngle, clpRng, 0, iTemplateHeight);
        }
#endif
#if GRAD_PDPC
        if (m_ipaParam.applyPDPC && m_ipaParam.useGradPDPC)
        {
          int deltaPos2 = intraPredAngle;
          const int scale = m_ipaParam.angularScale;
          xIntraPredTimdAngGradPdpc(pDst, dstStride, refMain, refSide, width, iTemplateHeight, iTemplateWidth, 0, scale, deltaPos2, intraPredAngle, clpRng
#if JVET_AH0136_CHROMA_REORDERING
            , bExtIntraDir
#endif
          );
          for (int y = 0; y < iTemplateHeight; y++)
            deltaPos2 += intraPredAngle;
          xIntraPredTimdAngGradPdpc(pDst+iTemplateHeight*dstStride, dstStride, refMain, refSide, iTemplateWidth, height, 0, iTemplateHeight, scale, deltaPos2, intraPredAngle, clpRng
#if JVET_AH0136_CHROMA_REORDERING
            , bExtIntraDir
#endif
          );
        }
        else
#endif
        if (m_ipaParam.applyPDPC)
        {
          const int scale = m_ipaParam.angularScale;
          xIntraPredTimdAngPdpc(pDst, dstStride, refSide, width, iTemplateHeight, iTemplateWidth, 0, scale, invAngle);
          xIntraPredTimdAngPdpc(pDst+iTemplateHeight*dstStride, dstStride, refSide, iTemplateWidth, height, 0, iTemplateHeight, scale, invAngle);
        }
      }
      else if (eTempType == TemplateType::LEFT_NEIGHBOR || eTempType == TemplateType::ABOVE_NEIGHBOR)
      {
        int iRegionWidth, iRegionHeight;
        if((eTempType == TemplateType::LEFT_NEIGHBOR && bIsModeVer)||(eTempType == TemplateType::ABOVE_NEIGHBOR && !bIsModeVer))
        {
          iRegionWidth  = iTemplateWidth;
          iRegionHeight = height;
        }
        else
        {
          iRegionWidth  = width;
          iRegionHeight = iTemplateHeight;
        }
#if JVET_AH0136_CHROMA_REORDERING
        if (isLuma(channelType))
        {
#endif
          xIntraPredTimdAngLuma(pDsty, dstStride, refMain, iRegionWidth, iRegionHeight, deltaPos, intraPredAngle, clpRng, 0, 0);
#if JVET_AH0136_CHROMA_REORDERING
        }
        else
        {
          xIntraPredTimdAngChroma(pDsty, dstStride, refMain, iRegionWidth, iRegionHeight, deltaPos, intraPredAngle, clpRng, 0, 0);
        }
#endif
#if GRAD_PDPC
        if (m_ipaParam.applyPDPC && m_ipaParam.useGradPDPC)
        {
          int deltaPos2 = intraPredAngle;
          const int scale = m_ipaParam.angularScale;
          xIntraPredTimdAngGradPdpc(pDst, dstStride, refMain, refSide, iRegionWidth, iRegionHeight, 0, 0, scale, deltaPos2, intraPredAngle, clpRng
#if JVET_AH0136_CHROMA_REORDERING
            , bExtIntraDir
#endif
          );
        }
        else
#endif
        if (m_ipaParam.applyPDPC)
        {
          const int scale = m_ipaParam.angularScale;
          xIntraPredTimdAngPdpc(pDst, dstStride, refSide, iRegionWidth, iRegionHeight, 0, 0, scale, invAngle);
        }
      }
    }
    else
    {
      if(eTempType == TemplateType::LEFT_ABOVE_NEIGHBOR)
      {
        Pel *pDsty=pDst;
        for (int y = 0, deltaPos = intraPredAngle; y<height; y++, deltaPos += intraPredAngle, pDsty += dstStride)
        {
#if JVET_AH0136_CHROMA_REORDERING
          const int deltaInt = isLuma(channelType) ? deltaPos >> 6 : deltaPos >> 5;
#else
          const int deltaInt = deltaPos >> 6;
#endif
          int iStartIdx, iEndIdx;
          if(y < iTemplateHeight)
          {
            iStartIdx = iTemplateWidth;
            iEndIdx   = width - 1;
          }
          else
          {
            iStartIdx = 0;
            iEndIdx   = iTemplateWidth - 1;
          }
          memcpy(pDsty + iStartIdx, &refMain[iStartIdx + deltaInt + 1], (iEndIdx - iStartIdx + 1) * sizeof(Pel));
        }
#if GRAD_PDPC
        if (m_ipaParam.applyPDPC && m_ipaParam.useGradPDPC)
        {
          int deltaPos2 = intraPredAngle;
          const int scale = m_ipaParam.angularScale;
          xIntraPredTimdAngGradPdpc(pDst, dstStride, refMain, refSide, width, iTemplateHeight, iTemplateWidth, 0, scale, deltaPos2, intraPredAngle, clpRng
#if JVET_AH0136_CHROMA_REORDERING
            , bExtIntraDir
#endif
          );
          for (int y = 0; y < iTemplateHeight; y++)
            deltaPos2 += intraPredAngle;
          xIntraPredTimdAngGradPdpc(pDst+iTemplateHeight*dstStride, dstStride, refMain, refSide, iTemplateWidth, height, 0, iTemplateHeight, scale, deltaPos2, intraPredAngle, clpRng
#if JVET_AH0136_CHROMA_REORDERING
            , bExtIntraDir
#endif
          );
        }
        else
#endif
        if (m_ipaParam.applyPDPC)
        {
          const int scale = m_ipaParam.angularScale;
          xIntraPredTimdAngPdpc(pDst, dstStride, refSide, width, iTemplateHeight, iTemplateWidth, 0, scale, invAngle);
          xIntraPredTimdAngPdpc(pDst+iTemplateHeight*dstStride, dstStride, refSide, iTemplateWidth, height, 0, iTemplateHeight, scale, invAngle);
        }
      }
      else // if (eTempType == LEFT_NEIGHBOR || eTempType == ABOVE_NEIGHBOR)
      {
        Pel *pDsty=pDst;
        CHECK(eTempType != TemplateType::LEFT_NEIGHBOR && eTempType != TemplateType::ABOVE_NEIGHBOR, "Wrong template type");
        int iRegionWidth, iRegionHeight;
        if((eTempType == TemplateType::LEFT_NEIGHBOR && bIsModeVer)||(eTempType == TemplateType::ABOVE_NEIGHBOR && !bIsModeVer))
        {
          iRegionWidth  = iTemplateWidth;
          iRegionHeight = height;
        }
        else
        {
          iRegionWidth  = width;
          iRegionHeight = iTemplateHeight;
        }
        for (int y = 0, deltaPos = intraPredAngle; y<iRegionHeight; y++, deltaPos += intraPredAngle, pDsty += dstStride)
        {
#if JVET_AH0136_CHROMA_REORDERING
          const int deltaInt = isLuma(channelType) ? deltaPos >> 6 : deltaPos >> 5;
#else
          const int deltaInt = deltaPos >> 6;
#endif
          memcpy(pDsty, &refMain[deltaInt + 1], iRegionWidth * sizeof(Pel));
        }
        if (m_ipaParam.applyPDPC)
        {
          const int scale   = m_ipaParam.angularScale;
          xIntraPredTimdAngPdpc(pDst, dstStride, refSide, iRegionWidth, iRegionHeight, 0, 0, scale, invAngle);
        }
      }
    }
  }

  // Flip the block if this is the horizontal mode
  if (!bIsModeVer)
  {
    if(eTempType == TemplateType::LEFT_ABOVE_NEIGHBOR)
    {
      for (int y = 0; y < height; y++)
      {
        int iStartIdx, iEndIdx;
        if(y < iTemplateHeight)
        {
          iStartIdx = iTemplateWidth;
          iEndIdx   = width - 1;
        }
        else
        {
          iStartIdx = 0;
          iEndIdx   = iTemplateWidth - 1;
        }
        for (int x = iStartIdx; x <= iEndIdx; x++)
        {
          pTrueDst[x*iDstStride+y] = pDst[y*dstStride+x];
        }
      }
    }
    else if(eTempType == TemplateType::LEFT_NEIGHBOR)
    {
      for (int y = 0; y < iTemplateHeight; y++)
      {
        for (int x = 0; x < width; x++)
        {
          pTrueDst[x*iDstStride+y] = pDst[y*dstStride+x];
        }
      }
    }
    else if(eTempType == TemplateType::ABOVE_NEIGHBOR)
    {
      for (int y = 0; y < height; y++)
      {
        for (int x = 0; x < iTemplateWidth; x++)
        {
          pTrueDst[x*iDstStride+y] = pDst[y*dstStride+x];
        }
      }
    }
    else
    {
      CHECK( true, "wrong case" );
    }
  }
}

void IntraPrediction::initTimdIntraPatternLuma(const CodingUnit &cu, const CompArea &area, int iTemplateWidth, int iTemplateHeight, uint32_t uiRefWidth, uint32_t uiRefHeight)
{
  const CodingStructure& cs   = *cu.cs;
  Pel *refBufUnfiltered = m_refBuffer[area.compID][PRED_BUF_UNFILTERED];
  bool bLeftAbove = iTemplateHeight > 0 && iTemplateWidth > 0;
  m_leftRefLength = bLeftAbove ? (uiRefHeight << 3) : ((uiRefHeight + iTemplateHeight) << 3);
  m_topRefLength  = bLeftAbove ? (uiRefWidth << 3) : ((uiRefWidth + iTemplateWidth) << 3);
  xFillTimdReferenceSamples(cs.picture->getRecoBuf(area), refBufUnfiltered, area, cu, iTemplateWidth, iTemplateHeight);
}

void IntraPrediction::xFillTimdReferenceSamples(const CPelBuf &recoBuf, Pel* refBufUnfiltered, const CompArea &area, const CodingUnit &cu, int iTemplateWidth, int iTemplateHeight)
{
  const ChannelType      chType = toChannelType( area.compID );
  const CodingStructure &cs     = *cu.cs;
  const SPS             &sps    = *cs.sps;
  const PreCalcValues   &pcv    = *cs.pcv;

  const int  tuWidth            = area.width;
  const int  tuHeight           = area.height;
  const int  predSize           = m_topRefLength;
  const int  predHSize          = m_leftRefLength;
  const int predStride = predSize + 1;
  m_refBufferStride[area.compID] = predStride;

  const bool noShift            = pcv.noChroma2x2 && area.width == 4; // don't shift on the lowest level (chroma not-split)
  const int  unitWidth          = tuWidth  <= 2 && isLuma(area.compID) ? tuWidth  : pcv.minCUWidth  >> (noShift ? 0 : getComponentScaleX(area.compID, sps.getChromaFormatIdc()));
  const int  unitHeight         = tuHeight <= 2 && isLuma(area.compID) ? tuHeight : pcv.minCUHeight >> (noShift ? 0 : getComponentScaleY(area.compID, sps.getChromaFormatIdc()));
  int leftTempUnitNum = 0;
  int aboveTempUnitNum = 0;
  if (iTemplateHeight >= 4)
  {
    leftTempUnitNum = iTemplateHeight / unitHeight;
  }
  if (iTemplateWidth >= 4)
  {
    aboveTempUnitNum = iTemplateWidth / unitWidth;
  }

  const int  totalAboveUnits = (predSize + (unitWidth - 1)) / unitWidth - aboveTempUnitNum;
  const int  totalLeftUnits = (predHSize + (unitHeight - 1)) / unitHeight - leftTempUnitNum;
  const int  totalUnits = totalAboveUnits + totalLeftUnits + 1 + aboveTempUnitNum + leftTempUnitNum; //+1 for top-left
  const int  numAboveUnits      = std::max<int>( tuWidth / unitWidth, 1 );
  const int  numLeftUnits       = std::max<int>( tuHeight / unitHeight, 1 );
  const int  numAboveRightUnits = totalAboveUnits - numAboveUnits;
  const int  numLeftBelowUnits  = totalLeftUnits - numLeftUnits;

  // ----- Step 1: analyze neighborhood -----
  const Position posLT          = area;
  const Position posRT          = area.topRight();
  const Position posLB          = area.bottomLeft();

  bool  neighborFlags[4 * (MAX_NUM_PART_IDXS_IN_CTU_WIDTH << 2) + 1];
  int   numIntraNeighbor = 0;

  memset( neighborFlags, 0, totalUnits );

  neighborFlags[totalLeftUnits] = isAboveLeftAvailable( cu, chType, posLT.offset(-iTemplateWidth, -iTemplateHeight) );
  neighborFlags[totalLeftUnits + leftTempUnitNum] = neighborFlags[totalLeftUnits];
  neighborFlags[totalLeftUnits + leftTempUnitNum + aboveTempUnitNum] = neighborFlags[totalLeftUnits];
  numIntraNeighbor += neighborFlags[totalLeftUnits] ? 1 : 0;
  numIntraNeighbor += leftTempUnitNum > 0 && neighborFlags[totalLeftUnits] ? 1 : 0;
  numIntraNeighbor += aboveTempUnitNum > 0 && neighborFlags[totalLeftUnits] ? 1 : 0;
  numIntraNeighbor += isAboveAvailable     ( cu, chType, posLT.offset(0, -iTemplateHeight), numAboveUnits,      unitWidth,  (neighborFlags + totalLeftUnits + 1 + leftTempUnitNum + aboveTempUnitNum) );
  numIntraNeighbor += isAboveRightAvailable( cu, chType, posRT.offset(0, -iTemplateHeight), numAboveRightUnits, unitWidth,  (neighborFlags + totalLeftUnits + 1 + leftTempUnitNum + aboveTempUnitNum + numAboveUnits) );
  numIntraNeighbor += isLeftAvailable      ( cu, chType, posLT.offset(-iTemplateWidth, 0), numLeftUnits,       unitHeight, (neighborFlags + totalLeftUnits - 1) );
  numIntraNeighbor += isBelowLeftAvailable ( cu, chType, posLB.offset(-iTemplateWidth, 0), numLeftBelowUnits,  unitHeight, (neighborFlags + totalLeftUnits - 1 - numLeftUnits) );

  // ----- Step 2: fill reference samples (depending on neighborhood) -----

  const Pel*      srcBuf    = recoBuf.buf;
  const ptrdiff_t srcStride = recoBuf.stride;
        Pel*      ptrDst    = refBufUnfiltered;
  const Pel*      ptrSrc;
  const Pel       valueDC   = 1 << (sps.getBitDepth( chType ) - 1);


  if( numIntraNeighbor == 0 )
  {
    // Fill border with DC value
    for (int j = 0; j <= predSize; j++)
    {
      ptrDst[j] = valueDC;
    }
    for (int i = 0; i <= predHSize; i++)
    {
      ptrDst[i + predStride] = valueDC;
    }
  }
  else if( numIntraNeighbor == totalUnits )
  {
    // Fill top-left border and top and top right with rec. samples
    ptrSrc = srcBuf - (1 + iTemplateHeight) * srcStride - (1 + iTemplateWidth);
    for (int j = 0; j <= predSize; j++)
    {
      ptrDst[j] = ptrSrc[j];
    }
    for (int i = 0; i <= predHSize; i++)
    {
      ptrDst[i + predStride] = ptrSrc[i * srcStride];
    }
  }
  else // reference samples are partially available
  {
    // Fill top-left sample(s) if available
    ptrSrc = srcBuf - (1 + iTemplateHeight) * srcStride - (1 + iTemplateWidth);
    ptrDst = refBufUnfiltered;
    if (neighborFlags[totalLeftUnits])
    {
      for (int i = 0; i <= iTemplateWidth; i++)
      {
        ptrDst[i] = ptrSrc[i];
      }
      for (int i = 0; i <= iTemplateHeight; i++)
      {
        ptrDst[i + predStride] = ptrSrc[i * srcStride];
      }
    }

    // Fill left & below-left samples if available (downwards)
    ptrSrc += (1 + iTemplateHeight) * srcStride;
    ptrDst += (1 + iTemplateHeight) + predStride;
    for (int unitIdx = totalLeftUnits - 1; unitIdx > 0; unitIdx--)
    {
      if (neighborFlags[unitIdx])
      {
        for (int i = 0; i < unitHeight; i++)
        {
          ptrDst[i] = ptrSrc[i * srcStride];
        }
      }
      ptrSrc += unitHeight * srcStride;
      ptrDst += unitHeight;
    }
    // Fill last below-left sample(s)
    if (neighborFlags[0])
    {
      int lastSample = ((predHSize - iTemplateHeight) % unitHeight == 0) ? unitHeight : (predHSize - iTemplateHeight) % unitHeight;
      for (int i = 0; i < lastSample; i++)
      {
        ptrDst[i] = ptrSrc[i * srcStride];
      }
    }

    // Fill above & above-right samples if available (left-to-right)
    ptrSrc = srcBuf - srcStride * (1 + iTemplateHeight);
    ptrDst = refBufUnfiltered + 1 + iTemplateWidth;
    for (int unitIdx = totalLeftUnits + 1 + leftTempUnitNum + aboveTempUnitNum; unitIdx < totalUnits - 1; unitIdx++)
    {
      if (neighborFlags[unitIdx])
      {
        for (int j = 0; j < unitWidth; j++)
        {
          ptrDst[j] = ptrSrc[j];
        }
      }
      ptrSrc += unitWidth;
      ptrDst += unitWidth;
    }
    // Fill last above-right sample(s)
    if (neighborFlags[totalUnits - 1])
    {
      int lastSample = ((predSize - iTemplateWidth) % unitWidth == 0) ? unitWidth : (predSize - iTemplateWidth) % unitWidth;
      for (int j = 0; j < lastSample; j++)
      {
        ptrDst[j] = ptrSrc[j];
      }
    }

    // pad from first available down to the last below-left
    ptrDst = refBufUnfiltered;
    int lastAvailUnit = 0;
    if (!neighborFlags[0])
    {
      int firstAvailUnit = 1;
      while (firstAvailUnit < totalUnits && !neighborFlags[firstAvailUnit])
      {
        firstAvailUnit++;
      }

      // first available sample
      int firstAvailRow = -1;
      int firstAvailCol = 0;
      if (firstAvailUnit < totalLeftUnits)
      {
        firstAvailRow = (totalLeftUnits - firstAvailUnit) * unitHeight + iTemplateHeight;
      }
      else if (firstAvailUnit == totalLeftUnits)
      {
        firstAvailRow = iTemplateHeight;
      }
      else
      {
        firstAvailCol = (firstAvailUnit - (totalLeftUnits + leftTempUnitNum + aboveTempUnitNum) - 1) * unitWidth + 1 + iTemplateWidth;
      }
      const Pel firstAvailSample = ptrDst[firstAvailRow < 0 ? firstAvailCol : firstAvailRow + predStride];

      // last sample below-left (n.a.)
      int lastRow = predHSize;

      // fill left column
      for (int i = lastRow; i > firstAvailRow; i--)
      {
        ptrDst[i + predStride] = firstAvailSample;
      }
      // fill top row
      if (firstAvailCol > 0)
      {
        for (int j = 0; j < firstAvailCol; j++)
        {
          ptrDst[j] = firstAvailSample;
        }
      }
      lastAvailUnit = firstAvailUnit;
    }

    // pad all other reference samples.
    int currUnit = lastAvailUnit + 1;
    while (currUnit < totalUnits)
    {
      if (!neighborFlags[currUnit]) // samples not available
      {
        // last available sample
        int lastAvailRow = -1;
        int lastAvailCol = 0;
        if (lastAvailUnit < totalLeftUnits)
        {
          lastAvailRow = (totalLeftUnits - lastAvailUnit - 1) * unitHeight + iTemplateHeight + 1;
        }
        else if (lastAvailUnit == totalLeftUnits)
        {
          lastAvailCol = iTemplateWidth;
        }
        else
        {
          lastAvailCol = (lastAvailUnit - (totalLeftUnits + leftTempUnitNum + aboveTempUnitNum)) * unitWidth + iTemplateWidth;
        }
        const Pel lastAvailSample = ptrDst[lastAvailRow < 0 ? lastAvailCol : lastAvailRow + predStride];

        // fill current unit with last available sample
        if (currUnit < totalLeftUnits)
        {
          for (int i = lastAvailRow - 1; i >= lastAvailRow - unitHeight; i--)
          {
            ptrDst[i + predStride] = lastAvailSample;
          }
        }
        else if (currUnit == totalLeftUnits)
        {
          for (int i = 0; i < iTemplateHeight + 1; i++)
          {
            ptrDst[i + predStride] = lastAvailSample;
          }
          for (int j = 0; j < iTemplateWidth + 1; j++)
          {
            ptrDst[j] = lastAvailSample;
          }
        }
        else
        {
          int numSamplesInUnit = (currUnit == totalUnits - 1) ? (((predSize - iTemplateWidth) % unitWidth == 0) ? unitWidth : (predSize - iTemplateWidth) % unitWidth) : unitWidth;
          for (int j = lastAvailCol + 1; j <= lastAvailCol + numSamplesInUnit; j++)
          {
            ptrDst[j] = lastAvailSample;
          }
        }
      }
      lastAvailUnit = currUnit;
      currUnit++;
    }
  }
}
#endif

#if PDP
bool IntraPrediction::determinePDPEnable(const ComponentID compId, const PredictionUnit& pu, const uint32_t uiDirMode)
{
  if (!m_refAvailable)
  {
    return false;
  }
  const int sizeIdx = getPdpSizeIdx( pu.lumaSize() );

  if (uiDirMode != BDPCM_IDX && pu.cu->cs->sps->getUsePDP() && g_pdpFilters[uiDirMode][sizeIdx])
  {
    return true;
  }

  return false;
}

void IntraPrediction::xFillPDPTempReferenceSamples2(const CPelBuf& recoBuf, const CompArea& area, const CodingUnit& cu)
{
  m_refAvailable                    = true;
  const CodingStructure& cs         = *cu.cs;
  const PreCalcValues&   pcv        = *cs.pcv;
  const int              unitWidth  = pcv.minCUWidth;
  const int              unitHeight = pcv.minCUHeight;

  const int sizeIdx    = getPdpSizeIdx( cu.lumaSize() );
  int       numMRLLeft = g_sizeData[sizeIdx][5];
  int       numMRLTop  = g_sizeData[sizeIdx][6];
  int       len        = g_sizeData[sizeIdx][7];
  ::memset(m_ref, 0, sizeof(Pel) * len);
  ::memset(m_leftRef, 0, sizeof(Pel) * len);
  len = g_sizeData[sizeIdx][10];
  ::memset(m_refShort, 0, sizeof(Pel) * len);
  ::memset(m_leftRefShort, 0, sizeof(Pel) * len);

  // Top

  int sizeW = area.width * 2;
  int sizeH = area.height * 2;

  int      padW  = sizeW - area.width;
  Position posRT = cu.Y().topRight().offset(0, -MPM_SORT_TEMPLATE_SIZE);
  for (int x = 0; x < area.width; x += unitWidth)
  {
    Position refPos = posRT.offset(x + unitWidth, -1);
    if (!(cs.isDecomp(refPos, ChannelType::LUMA) && cs.getCURestricted(refPos, cu, ChannelType::LUMA)))
    {
      break;
    }
    padW -= unitWidth;
  }
  int      padH  = sizeH - area.height;
  Position posLB = cu.Y().bottomLeft().offset(0, -MPM_SORT_TEMPLATE_SIZE);
  for (int y = 0; y < area.height; y += unitHeight)
  {
    Position refPos = posLB.offset(-1, y + unitHeight);
    if (!(cs.isDecomp(refPos, ChannelType::LUMA) && cs.getCURestricted(refPos, cu, ChannelType::LUMA)))
    {
      break;
    }
    padH -= unitHeight;
  }

  const ptrdiff_t srcStride = recoBuf.stride;

  CPelBuf refBuf = CPelBuf(recoBuf.buf - (numMRLTop + MPM_SORT_TEMPLATE_SIZE) * srcStride - numMRLLeft, srcStride,
                           Size(sizeW + numMRLLeft, sizeH + numMRLTop));
  xFillReferenceSamplesL(refBuf, m_ref, numMRLTop, sizeW, sizeH, padW, padH);
  xFillReferenceSamplesL(refBuf, m_refShort, numMRLTop, area.width, area.height, 0, 0);

  // Left

  padW  = sizeW - area.width;
  posRT = cu.Y().topRight().offset(-MPM_SORT_TEMPLATE_SIZE, 0);
  for (int x = 0; x < area.width; x += unitWidth)
  {
    Position refPos = posRT.offset(x + unitWidth, -1);
    if (!(cs.isDecomp(refPos, ChannelType::LUMA) && cs.getCURestricted(refPos, cu, ChannelType::LUMA)))
    {
      break;
    }
    padW -= unitWidth;
  }

  padH  = sizeH - area.height;
  posLB = cu.Y().bottomLeft().offset(-MPM_SORT_TEMPLATE_SIZE, 0);
  for (int y = 0; y < area.height; y += unitHeight)
  {
    Position refPos = posLB.offset(-1, y + unitHeight);
    if (!(cs.isDecomp(refPos, ChannelType::LUMA) && cs.getCURestricted(refPos, cu, ChannelType::LUMA)))
    {
      break;
    }
    padH -= unitHeight;
  }

  refBuf = CPelBuf(recoBuf.buf - numMRLTop * srcStride - (numMRLLeft + MPM_SORT_TEMPLATE_SIZE), srcStride,
                   Size(sizeW + numMRLLeft, sizeH + numMRLTop));
  xFillReferenceSamplesL(refBuf, m_leftRef, numMRLTop, sizeW, sizeH, padW, padH);
  xFillReferenceSamplesL(refBuf, m_leftRefShort, numMRLTop, area.width, area.height, 0, 0);
}
#endif

#if JVET_AD0085_MPM_SORTING
void IntraPrediction::deriveMPMSorted(
#if JVET_AL0125_IMPROVEMENT_ON_MPM
     bool  planarDisable,
#endif
     const PredictionUnit& pu, uint8_t* mpm, int& sortedSize, int iStartIdx
#if PDP
   , const bool& pdpRefAvailable, const bool& allPDPMode
#endif
)
{
  SizeType       uiWidth         = pu.lwidth();
  SizeType       uiHeight        = pu.lheight();
  const CompArea area            = pu.Y();
  int            channelBitDepth = pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA);

  int      iCurX = pu.lx();
  int      iCurY = pu.ly();
  int      iRefX = -1, iRefY = -1;
  uint32_t uiRefWidth = 0, uiRefHeight = 0;
  int      iTempWidth = 1, iTempHeight = 1;

  static_vector<uint8_t, NUM_MOST_PROBABLE_MODES>  uiModeList;
  static_vector<uint64_t, NUM_MOST_PROBABLE_MODES> uiCostList;

#if JVET_AL0125_IMPROVEMENT_ON_MPM
#if PDP
  int iBestN = std::min(planarDisable||pdpRefAvailable ? NUM_PRIMARY_MOST_PROBABLE_MODES : (NUM_PRIMARY_MOST_PROBABLE_MODES - 1), sortedSize);
#else
  int iBestN = std::min(planarDisable ? NUM_PRIMARY_MOST_PROBABLE_MODES : (NUM_PRIMARY_MOST_PROBABLE_MODES - 1), sortedSize);
#endif
#else
#if PDP
  int iBestN = std::min(pdpRefAvailable ? NUM_PRIMARY_MOST_PROBABLE_MODES : (NUM_PRIMARY_MOST_PROBABLE_MODES - 1), sortedSize);
#else
  int iBestN = std::min(NUM_PRIMARY_MOST_PROBABLE_MODES - 1, sortedSize);
#endif
#endif
  if (!pu.cs->pcv->isEncoder && pu.mpmFlag && pu.intraPredIdx < iBestN)
  {
#if PDP
#if JVET_AL0125_IMPROVEMENT_ON_MPM
    if ( pdpRefAvailable || planarDisable )
#else
    if (pdpRefAvailable)
#endif
    {
      iBestN = pu.intraPredIdx + 1;
    }
    else
    {
      iBestN = pu.intraPredIdx;
    }
#else
    iBestN = pu.intraPredIdx;
#endif
  }

  TemplateType eTempType = CU::deriveTimdRefType(iCurX, iCurY, uiWidth, uiHeight, iTempWidth, iTempHeight, iRefX, iRefY,
                                                 uiRefWidth, uiRefHeight);

  uint32_t       uiRealW2 = uiRefWidth + (eTempType == TemplateType::LEFT_NEIGHBOR ? iTempWidth : 0);
  uint32_t       uiRealH2 = uiRefHeight + (eTempType == TemplateType::ABOVE_NEIGHBOR ? iTempHeight : 0);
  const UnitArea localUnitArea(pu.chromaFormat, Area(0, 0, uiRealW2, uiRealH2));
  ptrdiff_t       uiPredStride = m_tempBuffer[0].getBuf(localUnitArea.Y()).stride;
  Pel*           piPred       = m_tempBuffer[0].getBuf(localUnitArea.Y()).buf;

  if (eTempType == TemplateType::NO_NEIGHBOR)
  {
    return;
  }

  const CodingStructure& cs = *pu.cs;
  m_ipaParam.multiRefIndex  = iTempWidth;
  Pel* piOrg                = cs.picture->getRecoBuf(area).buf;
  ptrdiff_t  iOrgStride           = cs.picture->getRecoBuf(area).stride;
  piOrg += (iRefY - iCurY) * iOrgStride + (iRefX - iCurX);
  DistParam distParamSad[2];   // above, left
  distParamSad[0].applyWeight = false;
  distParamSad[0].useMR       = false;
  distParamSad[1].applyWeight = false;
  distParamSad[1].useMR       = false;
  constexpr bool useSatd = false;
  if (eTempType == TemplateType::LEFT_ABOVE_NEIGHBOR)
  {
    m_timdSatdCost->setTimdDistParam(distParamSad[0], piOrg + iTempWidth, piPred + iTempWidth, iOrgStride, uiPredStride, channelBitDepth, COMPONENT_Y, uiWidth, iTempHeight, 0, 1, useSatd);
    m_timdSatdCost->setTimdDistParam(distParamSad[1], piOrg + iTempHeight * iOrgStride, piPred + iTempHeight * uiPredStride, iOrgStride, uiPredStride, channelBitDepth, COMPONENT_Y, iTempWidth, uiHeight, 0, 1, useSatd);
  }
  else if (eTempType == TemplateType::LEFT_NEIGHBOR)
  {
    m_timdSatdCost->setTimdDistParam(distParamSad[1], piOrg, piPred, iOrgStride, uiPredStride, channelBitDepth, COMPONENT_Y, iTempWidth, uiHeight, 0, 1, useSatd);
  }
  else if (eTempType == TemplateType::ABOVE_NEIGHBOR)
  {
    m_timdSatdCost->setTimdDistParam(distParamSad[0], piOrg, piPred, iOrgStride, uiPredStride, channelBitDepth, COMPONENT_Y, uiWidth, iTempHeight, 0, 1, useSatd);
  }
#if PDP
  if (!(pdpRefAvailable && allPDPMode))
  {
#endif
    initTimdIntraPatternLuma(*pu.cu, area, eTempType != TemplateType::ABOVE_NEIGHBOR ? iTempWidth : 0,
                             eTempType != TemplateType::LEFT_NEIGHBOR ? iTempHeight : 0, uiRefWidth, uiRefHeight);
#if PDP
  }
#endif
  uint32_t uiRealW = uiRefWidth + (eTempType == TemplateType::LEFT_NEIGHBOR ? iTempWidth : 0);
  uint32_t uiRealH = uiRefHeight + (eTempType == TemplateType::ABOVE_NEIGHBOR ? iTempHeight : 0);

#if PDP
  const ClpRng&  clpRng(pu.cu->cs->slice->clpRng(COMPONENT_Y));
  const UnitArea localTopPDPUnitArea(pu.chromaFormat, Area(iTempWidth, 0, uiWidth, iTempHeight));
  const UnitArea localLeftPDPUnitArea(pu.chromaFormat, Area(0, iTempHeight, iTempWidth, uiHeight));
  m_refAvailable = false;
  if (pdpRefAvailable)
  {
    xFillPDPTempReferenceSamples2(cs.picture->getRecoBuf(area), area, *pu.cu);
  }
  auto backupMode = pu.cu->mipFlag;
  pu.cu->mipFlag  = false;
#endif  
  for (int i = iStartIdx; i < sortedSize; i++)
  {
    uint64_t uiCost = 0;
    int      iMode  = mpm[i];
#if PDP
    if (eTempType == TemplateType::LEFT_ABOVE_NEIGHBOR && determinePDPEnable(COMPONENT_Y, pu, iMode))
    {
      const uint32_t uiDirMode        = iMode;
      PelBuf         tmrlPDPIntraPred = m_tempBuffer[0].getBuf(localTopPDPUnitArea.Y());

      m_xPredIntraOpt(tmrlPDPIntraPred, pu, uiDirMode, clpRng, m_ref, m_refShort);

      uiCost += distParamSad[0].distFunc(distParamSad[0]);
      if (uiCostList.size() >= iBestN)
      {
        uint64_t uiCostMax = uiCostList[iBestN - 1];
        if (uiCost > uiCostMax)
        {
          continue;
        }
      }
      tmrlPDPIntraPred = m_tempBuffer[0].getBuf(localLeftPDPUnitArea.Y());
      m_xPredIntraOpt(tmrlPDPIntraPred, pu, uiDirMode, clpRng, m_leftRef, m_leftRefShort);
      uiCost += distParamSad[1].distFunc(distParamSad[1]);
    }
    else
    {
#endif
      if (iMode > DC_IDX)
      {
        iMode = MAP67TO131(iMode);
      }

      initPredTimdIntraParams(pu, area, iMode);
      predTimdIntraAng(COMPONENT_Y, pu, iMode, piPred, uiPredStride, uiRealW, uiRealH, eTempType,
                        (eTempType == TemplateType::ABOVE_NEIGHBOR) ? 0 : iTempWidth,
                        (eTempType == TemplateType::LEFT_NEIGHBOR) ? 0 : iTempHeight);
      if (eTempType == TemplateType::LEFT_ABOVE_NEIGHBOR)
      {
        uiCost += distParamSad[0].distFunc(distParamSad[0]);
        if (uiCostList.size() >= iBestN)
        {
          uint64_t uiCostMax = uiCostList[iBestN - 1];
          if (uiCost > uiCostMax)
          {
            continue;
          }
        }
        uiCost += distParamSad[1].distFunc(distParamSad[1]);
      }
      else if (eTempType == TemplateType::LEFT_NEIGHBOR)
      {
        uiCost = distParamSad[1].distFunc(distParamSad[1]);
      }
      else if (eTempType == TemplateType::ABOVE_NEIGHBOR)
      {
        uiCost += distParamSad[0].distFunc(distParamSad[0]);
      }
      else
      {
        CHECK(true, "wrong case");
      }
#if PDP
    }
#endif
#if TIMD && !PDP
    g_timdMrgCost[iMode] = uiCost;
#endif
    if (uiCostList.size() < iBestN || (uiCostList.size() >= iBestN && uiCost < uiCostList.back()))
    {
      updateCandList(mpm[i], uiCost, uiModeList, uiCostList, iBestN);
    }
  }
#if PDP
  pu.cu->mipFlag = backupMode;
#endif
  sortedSize = int(uiModeList.size()) + iStartIdx;
  for (int i = 0; i < uiModeList.size(); i++)
  {
    mpm[i + iStartIdx] = uiModeList[i];
  }
}
#endif

#if TIMD || SGPM
int IntraPrediction::deriveTimdMode( const CPelBuf &recoBuf, const CompArea &area, CodingUnit &cu 
#if SGPM
                                    , bool bFull, bool bHorVer
#endif
)
{
  int channelBitDepth = cu.slice->getSPS()->getBitDepth(ChannelType::LUMA);
  SizeType uiWidth = cu.lwidth();
  SizeType uiHeight = cu.lheight();

  int  iCurX  = cu.lx();
  int  iCurY  = cu.ly();
  int  iRefX  = -1, iRefY = -1;
  uint32_t uiRefWidth = 0, uiRefHeight = 0;

  int iTempWidth = 4, iTempHeight = 4;
  if(uiWidth <= 8)
  {
    iTempWidth = 2;
  }
  if(uiHeight <= 8)
  {
    iTempHeight = 2;
  }

  TemplateType templateAvail = CU::deriveTimdRefType(iCurX, iCurY, uiWidth, uiHeight, iTempWidth, iTempHeight, iRefX, iRefY, uiRefWidth, uiRefHeight);

  const PredictionUnit& pu = *cu.firstPU;
  uint32_t uiRealW = uiRefWidth + (templateAvail == TemplateType::LEFT_NEIGHBOR ? iTempWidth : 0);
  uint32_t uiRealH = uiRefHeight + (templateAvail == TemplateType::ABOVE_NEIGHBOR ? iTempHeight : 0);
  const UnitArea localUnitArea(pu.chromaFormat, Area(0, 0, uiRealW, uiRealH));
  PelBuf tempBuffer = m_tempBuffer[0].getBuf(localUnitArea.Y());
  ptrdiff_t uiPredStride = tempBuffer.stride;
  Pel *piPred = tempBuffer.buf;

  if (templateAvail == TemplateType::NO_NEIGHBOR)
  {
    cu.timdInfo.checkWA[0] = true;
    cu.timdInfo.checkWA[1] = true;
    cu.timdInfo.modes[0]   = PLANAR_IDX;
    cu.timdInfo.isBlended  = false;

#if SGPM
    if (bHorVer)
    {
      cu.timdInfo.mHorVer[0] = PLANAR_IDX;
      cu.timdInfo.mHorVer[1] = PLANAR_IDX;
    }
#endif

    return PLANAR_IDX;
  }

  const CodingStructure& cs   = *cu.cs;
  m_ipaParam.multiRefIndex        = iTempWidth;
  Pel* piOrg = cs.picture->getRecoBuf( area ).buf;
  ptrdiff_t iOrgStride = cs.picture->getRecoBuf( area ).stride;
  piOrg += (iRefY - iCurY) * iOrgStride + (iRefX - iCurX);
  EnumArray<DistParam, Template> distParamSad;
  distParamSad[Template::ABOVE].applyWeight = distParamSad[Template::LEFT].applyWeight = false;
  distParamSad[Template::ABOVE].useMR = distParamSad[Template::LEFT].useMR = false;
  constexpr bool useSatd = true;
  if (templateAvail == TemplateType::LEFT_ABOVE_NEIGHBOR)
  {
    m_timdSatdCost->setTimdDistParam(distParamSad[Template::ABOVE], piOrg + iTempWidth, piPred + iTempWidth, iOrgStride, uiPredStride, channelBitDepth, COMPONENT_Y, uiWidth, iTempHeight, 0, 1, useSatd); // Use HAD (SATD) cost
    m_timdSatdCost->setTimdDistParam(distParamSad[Template::LEFT], piOrg + iTempHeight * iOrgStride, piPred + iTempHeight * uiPredStride, iOrgStride, uiPredStride, channelBitDepth, COMPONENT_Y, iTempWidth, uiHeight, 0, 1, useSatd); // Use HAD (SATD) cost
  }
  else if (templateAvail == TemplateType::LEFT_NEIGHBOR)
  {
    m_timdSatdCost->setTimdDistParam(distParamSad[Template::LEFT], piOrg, piPred, iOrgStride, uiPredStride, channelBitDepth, COMPONENT_Y, iTempWidth, uiHeight, 0, 1, useSatd);
  }
  else if (templateAvail == TemplateType::ABOVE_NEIGHBOR)
  {
    m_timdSatdCost->setTimdDistParam(distParamSad[Template::ABOVE], piOrg, piPred, iOrgStride, uiPredStride, channelBitDepth, COMPONENT_Y, uiWidth, iTempHeight, 0, 1, useSatd);
  }
  initTimdIntraPatternLuma(cu, area, templateAvail.has(Template::LEFT) ? iTempWidth : 0, templateAvail.has(Template::ABOVE) ? iTempHeight : 0, uiRefWidth, uiRefHeight);

  const auto getTemplateCost = [&]() -> uint64_t
  {
    return (templateAvail.has(Template::ABOVE) ? distParamSad[Template::ABOVE].distFunc(distParamSad[Template::ABOVE]) : 0)
         + (templateAvail.has(Template::LEFT) ? distParamSad[Template::LEFT].distFunc(distParamSad[Template::LEFT]) : 0);
  };
#if SGPM
  const auto getAboveTemplateCost = [&]() -> uint64_t
  {
    return (templateAvail.has(Template::ABOVE) ? distParamSad[Template::ABOVE].distFunc(distParamSad[Template::ABOVE]) : 0);
  };
  const auto getLeftTemplateCost = [&]() -> uint64_t
  {
    return (templateAvail.has(Template::LEFT) ? distParamSad[Template::LEFT].distFunc(distParamSad[Template::LEFT]) : 0);
  };
#endif

  uint64_t maxCost = (uint64_t)(iTempWidth * cu.lheight() + iTempHeight * cu.lwidth());

  uint64_t       uiBestCost            = MAX_UINT64;
  int            iBestMode             = PLANAR_IDX;
  uint64_t       uiSecondaryCost       = MAX_UINT64;
  int            iSecondaryMode        = PLANAR_IDX;
  bool           bBestModeCheckWA      = true;
  bool           bSecondaryModeCheckWA = true;
  uint64_t       uiNonAngCost          = MAX_UINT64;
  int            iNonAngMode           = PLANAR_IDX;
#if SGPM
  uint64_t       uiBestCostHor = MAX_UINT64;
  uint64_t       uiBestCostVer = MAX_UINT64;
  int            iBestModeHor = PLANAR_IDX;
  int            iBestModeVer = PLANAR_IDX;
#endif

  for (int iMode = 0; iMode <= 1; iMode++)
  {
#if SGPM
    if (!bFull)
    {
      break;
    }
#endif
    initPredTimdIntraParams(pu, area, iMode);
    predTimdIntraAng(COMPONENT_Y, pu, iMode, piPred, uiPredStride, uiRealW, uiRealH, templateAvail,
                      (templateAvail == TemplateType::ABOVE_NEIGHBOR) ? 0 : iTempWidth,
                      (templateAvail == TemplateType::LEFT_NEIGHBOR) ? 0 : iTempHeight);

    const uint64_t uiCost = getTemplateCost();

    if (uiCost < uiBestCost)
    {
      uiSecondaryCost = uiBestCost;
      iSecondaryMode  = iBestMode;
      uiBestCost      = uiCost;
      iBestMode       = iMode;
      uiNonAngCost    = uiCost;
      iNonAngMode     = iMode;
    }
    else if(uiCost < uiSecondaryCost)
    {
      uiSecondaryCost = uiCost;
      iSecondaryMode  = iMode;
    }
  }
#if SECONDARY_MPM
  uint8_t mpmList[NUM_MOST_PROBABLE_MODES];

#if JVET_AK0059_MDIP
  uint8_t nonMpmList[ NUM_LUMA_MODE - NUM_MOST_PROBABLE_MODES ];
  cu.isModeExcluded = false;

  PU::getIntraMPMs(pu, mpmList, nonMpmList
#if PDP
                   , false
                   , false
#endif
  );
  cu.isModeExcluded = true;
#else
  uint8_t nonMpmList[ NUM_NON_MPM_MODES ];

  PU::getIntraMPMs(pu, mpmList, nonMpmList
#if PDP
                   , false
                   , false
#endif
  );
#endif
#else
  unsigned mpmList[NUM_MOST_PROBABLE_MODES];
  PU::getIntraMPMs(pu, mpmList);
#endif
  unsigned mpmExtraList[NUM_MOST_PROBABLE_MODES + 3]; // +DC/VER/HOR
  int maxModeNum = NUM_MOST_PROBABLE_MODES;
  unsigned modeCandList[3] = {DC_IDX, HOR_IDX, VER_IDX};
  bool bNotExist[3] = {true, true, true};

  for (int i = 0; i < NUM_MOST_PROBABLE_MODES; i++)
  {
    mpmExtraList[i] = mpmList[i];
    if (bNotExist[0] && mpmList[i] == DC_IDX)
    {
      bNotExist[0] = false;
    }
    if (bNotExist[1] && mpmList[i] == HOR_IDX)
    {
      bNotExist[1] = false;
    }
    if (bNotExist[2] && mpmList[i] == VER_IDX)
    {
      bNotExist[2] = false;
    }
  }
  for (int i = 0; i < 3; i++)
  {
    if (bNotExist[i])
    {
      mpmExtraList[maxModeNum++] = modeCandList[i];
    }
  }
#if SGPM
  bool updateFull = true;
#endif
  for(int i = 0; i < maxModeNum; i ++)
  {
    int iMode = mpmExtraList[i];
    if (iMode > DC_IDX)
    {
      iMode = MAP67TO131(iMode);
    }
    else
    {
      continue;
    }
    initPredTimdIntraParams(pu, area, iMode);
    predTimdIntraAng(COMPONENT_Y, pu, iMode, piPred, uiPredStride, uiRealW, uiRealH, templateAvail, (templateAvail == TemplateType::ABOVE_NEIGHBOR)? 0: iTempWidth, (templateAvail == TemplateType::LEFT_NEIGHBOR)? 0: iTempHeight);

#if SGPM
    uint64_t uiCostAbove = UINT64_MAX;
    uint64_t uiCostLeft = UINT64_MAX;
    uint64_t uiCost = UINT64_MAX;
    if (templateAvail == TemplateType::LEFT_ABOVE_NEIGHBOR)
    {
      if (bFull && updateFull)
      {
        uiCostAbove = getAboveTemplateCost();
        uiCostLeft = getLeftTemplateCost();
      }
      else
      {
        if (iMode > EXT_DIA_IDX)
        {
          uiCostAbove = getAboveTemplateCost();
        }
        else
        {
          uiCostLeft = getLeftTemplateCost();
        }
      }
    }
    else if (templateAvail == TemplateType::ABOVE_NEIGHBOR)
    {
      uiCostAbove = getAboveTemplateCost();
    }
    else if (templateAvail == TemplateType::LEFT_NEIGHBOR)
    {
      uiCostLeft = getLeftTemplateCost();
    }
    else
    {
      CHECK(true, "Invalid case for template cost calculation from deriveTimdMode func.");
    }

    if (bFull && updateFull)
    {
      uiCost = uiCostAbove + uiCostLeft;

      if (uiCost < uiBestCost)
      {
        uiSecondaryCost = uiBestCost;
        iSecondaryMode = iBestMode;
        uiBestCost = uiCost;
        iBestMode = iMode;
      }
      else if (uiCost < uiSecondaryCost)
      {
        uiSecondaryCost = uiCost;
        iSecondaryMode = iMode;
      }
      if (uiSecondaryCost <= maxCost)
      {
        updateFull = false;
        if (!bHorVer)
        {
          break;
        }
      }
    }

    uint64_t uiCostVer = UINT64_MAX;
    uint64_t uiCostHor = UINT64_MAX;
    if (bHorVer && iMode > DC_IDX)
    {
      if (templateAvail == TemplateType::LEFT_ABOVE_NEIGHBOR)
      {
        if (iMode > EXT_DIA_IDX)
        {
          uiCostVer = uiCostAbove;
        }
        else
        {
          uiCostHor = uiCostLeft;
        }
      }
      else if (templateAvail == TemplateType::LEFT_NEIGHBOR)
      {
        uiCostHor = uiCostLeft;
      }
      else if (templateAvail == TemplateType::ABOVE_NEIGHBOR)
      {
        uiCostVer = uiCostAbove;
      }
      if (uiCostHor < uiBestCostHor)
      {
        uiBestCostHor = uiCostHor;
        iBestModeHor = iMode;
      }
      if (uiCostVer < uiBestCostVer)
      {
        uiBestCostVer = uiCostVer;
        iBestModeVer = iMode;
      }
    }
#else
    const uint64_t uiCost = getTemplateCost();

    if( uiCost < uiBestCost )
    {
      uiSecondaryCost = uiBestCost;
      iSecondaryMode  = iBestMode;
      uiBestCost  = uiCost;
      iBestMode = iMode;
    }
    else if (uiCost < uiSecondaryCost)
    {
      uiSecondaryCost = uiCost;
      iSecondaryMode  = iMode;
    }
    if (uiSecondaryCost <= maxCost)
    {
      break;
    }
#endif
  }

  // Check modes removed due to WAIP
  const Position        posRTx           = pu.Y().topRight();
  const Position        posLBx           = pu.Y().bottomLeft();
  const PredictionUnit *puLeftx          = cs.getPURestricted(posLBx.offset(     -1,        0), pu, pu.chType);
  const PredictionUnit *puLeftBottomFarx = cs.getPURestricted(posLBx.offset(     -1, uiHeight), pu, pu.chType);
  const PredictionUnit *puAbovex         = cs.getPURestricted(posRTx.offset(      0,       -1), pu, pu.chType);
  const PredictionUnit *puAboveRightFarx = cs.getPURestricted(posRTx.offset(uiWidth,       -1), pu, pu.chType);
  const bool            decreaseMinClose = puLeftx          != nullptr;
  const bool            decreaseMinFar   = puLeftBottomFarx != nullptr;
  const bool            increaseMaxClose = puAbovex         != nullptr;
  const bool            increaseMaxFar   = puAboveRightFarx != nullptr;

  int modeShiftExt[] = { 0, 11, 19, 23, 27, 29 };
  int deltaSize      = abs(floorLog2(uiWidth) - floorLog2(uiHeight));

  // Compute max allowed mode and min allowed mode to not exceed ref
  int maxModeOrig = uiWidth >= uiHeight ? EXT_VDIA_IDX + modeShiftExt[deltaSize] : EXT_VDIA_IDX - modeShiftExt[deltaSize];
  int minModeOrig = uiWidth >= uiHeight ? DC_IDX + 1 + modeShiftExt[deltaSize] : DC_IDX + 1 - modeShiftExt[deltaSize];
  int newMinMode = minModeOrig;
  int newMaxMode = maxModeOrig;

  if (uiWidth >= uiHeight)
  {
    if (increaseMaxFar)
    {
      newMaxMode += modeShiftExt[std::min(deltaSize + 2, 5)] - modeShiftExt[deltaSize];
    }
    else if (increaseMaxClose)
    {
      newMaxMode += modeShiftExt[std::min(deltaSize + 1, 5)] - modeShiftExt[deltaSize];
    }
  }

  if (uiWidth <= uiHeight)
  {
    if (decreaseMinFar)
    {
      newMinMode -= modeShiftExt[std::min(deltaSize + 2, 5)] - modeShiftExt[deltaSize];
    }
    else if (decreaseMinClose)
    {
      newMinMode -= modeShiftExt[std::min(deltaSize + 1, 5)] - modeShiftExt[deltaSize];
    }
  }

  int previous = deltaSize;
  int extRef   = (decreaseMinFar || increaseMaxFar) ? 2 : (decreaseMinClose || increaseMaxClose) ? 1 : 0;

  for (int d = 1; d <= extRef; d++)
  {
    if (uiWidth > uiHeight)
    {
      newMinMode -= abs(modeShiftExt[abs(previous)] - modeShiftExt[std::min(abs(deltaSize - d), 5)]);
    }
    if (uiWidth < uiHeight)
    {
      newMaxMode += abs(modeShiftExt[abs(previous)] - modeShiftExt[std::min(abs(deltaSize - d), 5)]);
    }
    previous = deltaSize - d;
  }

  for (int i = newMinMode + 1; i < newMaxMode; i += 5)
  {
    // Mode is a regular mode (already tested)
    if (i >= minModeOrig && i <= maxModeOrig)
    {
      i = maxModeOrig - 1;
      continue;
    }
    int      iMode  = i;
    iMode           = getTimdRegularAngleExt(uiWidth, uiHeight, iMode);
#if SGPM
    initPredTimdIntraParams(pu, area, iMode, false, false);
#else
    initPredTimdIntraParams(pu, area, iMode, false);
#endif
    iMode = getTimdWideAngleExt(uiWidth, uiHeight, iMode);
    predTimdIntraAng(COMPONENT_Y, pu, iMode, piPred, uiPredStride, uiRealW, uiRealH, templateAvail,
                      (templateAvail == TemplateType::ABOVE_NEIGHBOR) ? 0 : iTempWidth,
                      (templateAvail == TemplateType::LEFT_NEIGHBOR) ? 0 : iTempHeight);

    const uint64_t uiCost = getTemplateCost();

    if (uiCost < uiBestCost)
    {
      uiSecondaryCost = uiBestCost;
      iSecondaryMode  = iBestMode;
      uiBestCost      = uiCost;
      iBestMode             = iMode;
      bSecondaryModeCheckWA = bBestModeCheckWA;
      bBestModeCheckWA      = false;
    }
    else if (uiCost < uiSecondaryCost)
    {
      uiSecondaryCost = uiCost;
      iSecondaryMode        = iMode;
      bSecondaryModeCheckWA = false;
    }
    if (uiSecondaryCost <= maxCost)
    {
      break;
    }
  }

  int midMode = iBestMode;
  bool checkWideAngle = bBestModeCheckWA;
  if ((midMode > DC_IDX && uiBestCost > maxCost && checkWideAngle) || (uiBestCost > maxCost && !checkWideAngle))
  {
    for (int i = -1; i <= 1; i+=2)
    {
      int iMode = midMode + i;
      if (checkWideAngle && (iMode <= DC_IDX || iMode > EXT_VDIA_IDX))
      {
        continue;
      }
      if (!checkWideAngle)
      {
        if (iMode >= minModeOrig && iMode <= maxModeOrig)
        {
          continue;
        }
        iMode = getTimdRegularAngleExt(uiWidth, uiHeight, iMode);
      }
#if SGPM
      initPredTimdIntraParams(pu, area, iMode, false, checkWideAngle);
#else
      initPredTimdIntraParams(pu, area, iMode, checkWideAngle);
#endif
      if (!checkWideAngle)
      {
        iMode = getTimdWideAngleExt(uiWidth, uiHeight, iMode);
      }
      predTimdIntraAng(COMPONENT_Y, pu, iMode, piPred, uiPredStride, uiRealW, uiRealH, templateAvail, (templateAvail == TemplateType::ABOVE_NEIGHBOR)? 0: iTempWidth, (templateAvail == TemplateType::LEFT_NEIGHBOR)? 0: iTempHeight);

      const uint64_t uiCost = getTemplateCost();

      if(uiCost < uiBestCost)
      {
        uiBestCost  = uiCost;
        iBestMode = iMode;
      }
      if(uiBestCost <= maxCost)
      {
        break;
      }
    }
  }

  midMode = iSecondaryMode;
  checkWideAngle = bSecondaryModeCheckWA;
  if ((midMode > DC_IDX && uiBestCost > maxCost && checkWideAngle) || (uiBestCost > maxCost && !checkWideAngle))
  {
    for (int i = -1; i <= 1; i+=2)
    {
      int iMode = midMode + i;
      if (checkWideAngle && (iMode <= DC_IDX || iMode > EXT_VDIA_IDX))
      {
        continue;
      }
      if (!checkWideAngle)
      {
        if (iMode >= minModeOrig && iMode <= maxModeOrig)
        {
          continue;
        }
        iMode = getTimdRegularAngleExt(uiWidth, uiHeight, iMode);
      }
#if SGPM
      initPredTimdIntraParams(pu, area, iMode, false, checkWideAngle);
#else
      initPredTimdIntraParams(pu, area, iMode, checkWideAngle);
#endif
      if (!checkWideAngle)
      {
        iMode = getTimdWideAngleExt(uiWidth, uiHeight, iMode);
      }
      predTimdIntraAng(COMPONENT_Y, pu, iMode, piPred, uiPredStride, uiRealW, uiRealH, templateAvail, (templateAvail == TemplateType::ABOVE_NEIGHBOR)? 0: iTempWidth, (templateAvail == TemplateType::LEFT_NEIGHBOR)? 0: iTempHeight);

      const uint64_t uiCost = getTemplateCost();

      if(uiCost < uiSecondaryCost)
      {
        uiSecondaryCost  = uiCost;
        iSecondaryMode = iMode;
      }
      if(uiSecondaryCost <= maxCost)
      {
        break;
      }
    }
  }

  if (!bBestModeCheckWA)
  {
    iBestMode = getTimdRegularAngleExt(uiWidth, uiHeight, iBestMode);
  }
  if (!bSecondaryModeCheckWA)
  {
    iSecondaryMode = getTimdRegularAngleExt(uiWidth, uiHeight, iSecondaryMode);
  }

  if (uiSecondaryCost < uiBestCost)
  {
    std::swap(uiSecondaryCost, uiBestCost);
    std::swap(iSecondaryMode, iBestMode);
    std::swap(bSecondaryModeCheckWA, bBestModeCheckWA);
  }
  // if( uiSecondaryCost < 2 * uiBestCost ), 2 * uiBestCost can overflow uint64_t
  if( !( (uiSecondaryCost < uiBestCost || (uiSecondaryCost - uiBestCost < uiBestCost)) ) && (iBestMode > DC_IDX) )
  {
    uiSecondaryCost = uiBestCost;
    iSecondaryMode  = iBestMode;
    bSecondaryModeCheckWA = bBestModeCheckWA;
  }
  if( uiSecondaryCost < uiBestCost || (uiSecondaryCost - uiBestCost < uiBestCost) )
  {
    cu.timdInfo.modes[0]   = iBestMode;
    cu.timdInfo.isBlended  = true;
    cu.timdInfo.modes[1]   = iSecondaryMode;
    cu.timdInfo.checkWA[0] = bBestModeCheckWA;
    cu.timdInfo.checkWA[1] = bSecondaryModeCheckWA;

    const int log2SumWeight = 6;
    int       sumWeight     = 1 << log2SumWeight;

    if ( ((iBestMode != iNonAngMode) && (iSecondaryMode != iNonAngMode)) && ( (uiNonAngCost < uiBestCost) || (uiNonAngCost - uiBestCost < (uiBestCost>>1)) ) )
    {
      cu.timdInfo.modes[2] = iNonAngMode;

      const uint64_t costs[3] = { uiBestCost, uiSecondaryCost, uiNonAngCost };
      const auto satAdd = [](const uint64_t a, const uint64_t b) -> uint64_t
      {
        return MAX_UINT64 - a < b ? MAX_UINT64 : a + b;
      };
      const uint64_t s1 = satAdd(costs[0], satAdd(costs[1], costs[2]));
      int      x  = floorLog2Uint64(s1);
      CHECK(x < 0, "floor log2 value should be no negative");
      int normS1  = int(s1 << 4 >> x) & 15;
      int v       = g_gradDivTable[normS1] | 8;
      x           = x + (normS1 != 0);
      int shift   = x + 3;
      int add     = (1 << (shift - 1));
      int iRatio[2];
      for (int i = 0; i < 2; i++)
      {
        iRatio[i] = static_cast<int>((costs[i] * v * sumWeight + add) >> shift);
        if (costs[i] == 0)
        {
          iRatio[i] = 0;
        }
        if( iRatio[i] > sumWeight )
        {
          iRatio[i] = sumWeight;
        }
        CHECK( iRatio[i] > sumWeight, "Wrong TIMD ratio" );
      }

      cu.timdInfo.weights[0] = iRatio[0];
      cu.timdInfo.weights[1] = iRatio[1];
      cu.timdInfo.weights[2] = sumWeight - iRatio[0] - iRatio[1];
    }
    else
    {
      uint64_t s0 = uiSecondaryCost;
      // uiBestCost + uiSecondaryCost can overflow uint64_t
      uint64_t s1 = (MAX_UINT64 - uiSecondaryCost < uiBestCost) ? MAX_UINT64 : (uiBestCost + uiSecondaryCost);
      int      x  = floorLog2Uint64(s1);
      CHECK(x < 0, "floor log2 value should be no negative");
      int normS1  = int(s1 << 4 >> x) & 15;
      int v       = g_gradDivTable[normS1] | 8;
      x           = x + (normS1 != 0);
      int shift   = x + 3;
      int add     = (1 << (shift - 1));
      int iRatio  = static_cast<int>((s0 * v * sumWeight + add) >> shift);

      if (iRatio > sumWeight)
      {
        iRatio = sumWeight;
      }

      CHECK(iRatio > sumWeight, "Wrong TIMD ratio");
      cu.timdInfo.weights[0] = iRatio;
      cu.timdInfo.weights[1] = sumWeight - iRatio;
      cu.timdInfo.weights[2] = 0;
    }
  }
  else
  {
    cu.timdInfo.checkWA[0] = bBestModeCheckWA;
    cu.timdInfo.checkWA[1] = true;
    cu.timdInfo.modes[0]   = iBestMode;
    cu.timdInfo.isBlended  = false;
  }
#if SGPM
  if (bHorVer)
  {
    cu.timdInfo.mHorVer[0] = iBestModeHor;
    cu.timdInfo.mHorVer[1] = iBestModeVer;
  }
#endif

  return iBestMode;
}
#endif

#if TIMD
void IntraPrediction::searchTimdMrgCus(const CodingUnit &cu, static_vector<const CodingUnit*, NUM_TIMD_MERGE_CUS> &cuNeighbours)
{
  /* -----------------------------------------------------------------
   ----------- Collect adjacent neighbour cands ----------------------
   ----------------------------------------------------------------- */
  const int numCUs = NUM_TIMD_MERGE_CUS;
  const int step = 4;
  const CodingUnit *cuLeft = NULL;
  for (int i = 0; i <= cu.lheight(); i += step)
  {
    cuLeft = cu.cs->getCURestricted(cu.lumaPos().offset(-1, i), cu, ChannelType::LUMA);
    if (cuLeft && CU::isIntra(*cuLeft) && cuLeft->timdFlag && cuNeighbours.size() < numCUs - 1)
    {
      cuNeighbours.push_back(cuLeft);
    }
  }
  const CodingUnit *cuTop = NULL;
  for (int i = 0; i <= cu.lwidth(); i += step)
  {
    cuTop = cu.cs->getCURestricted(cu.lumaPos().offset(i, -1), cu, ChannelType::LUMA);
    if (cuTop && CU::isIntra(*cuTop) && cuTop->timdFlag && cuNeighbours.size() < numCUs - 1)
    {
      cuNeighbours.push_back(cuTop);
    }
  }
  const CodingUnit* cuNeighbour = cu.cs->getCURestricted(cu.lumaPos().offset(-1, -1), cu, ChannelType::LUMA);
  if (cuNeighbour && CU::isIntra(*cuNeighbour) && cuNeighbour->timdFlag && cuNeighbours.size() < numCUs - 1)
  {
    cuNeighbours.push_back(cuNeighbour);
  }
  const CodingUnit *cuLeft2 = cuLeft ? cu.cs->getCURestricted(cuLeft->lumaPos().offset(cuLeft->lwidth() - 1, cuLeft->lheight()), cu, ChannelType::LUMA) : NULL;
  const CodingUnit *cuTop2 = cuTop ? cu.cs->getCURestricted(cuTop->lumaPos().offset(cuTop->lwidth(), cuTop->lheight() - 1), cu, ChannelType::LUMA) : NULL;
  cuNeighbour = cuLeft2;
  if (cuNeighbour && CU::isIntra(*cuNeighbour) && cuNeighbour->timdFlag && cuNeighbours.size() < numCUs - 1)
  {
    cuNeighbours.push_back(cuNeighbour);
  }
  cuNeighbour = cuTop2;
  if (cuNeighbour && CU::isIntra(*cuNeighbour) && cuNeighbour->timdFlag && cuNeighbours.size() < numCUs - 1)
  {
    cuNeighbours.push_back(cuNeighbour);
  }
  cuNeighbour = cuLeft2 ? cu.cs->getCURestricted(cuLeft2->lumaPos().offset(cuLeft2->lwidth() - 1, cuLeft2->lheight()), cu, ChannelType::LUMA) : NULL;
  if (cuNeighbour && CU::isIntra(*cuNeighbour) && cuNeighbour->timdFlag && cuNeighbours.size() < numCUs - 1)
  {
    cuNeighbours.push_back(cuNeighbour);
  }
  cuNeighbour = cuTop2 ? cu.cs->getCURestricted(cuTop2->lumaPos().offset(cuTop2->lwidth(), cuTop2->lheight() - 1), cu, ChannelType::LUMA) : NULL;
  if (cuNeighbour && CU::isIntra(*cuNeighbour) && cuNeighbour->timdFlag && cuNeighbours.size() < numCUs - 1)
  {
    cuNeighbours.push_back(cuNeighbour);
  }

  /* -----------------------------------------------------------------
   ---------- Collect non-adjacent neighbour cands-------------
   ----------------------------------------------------------------- */
  for (const CodingUnit *nonAdjacentNeighbour : CU::nonAdjacentNeighbours(cu))
  {
    if (nonAdjacentNeighbour && CU::isIntra(*nonAdjacentNeighbour) && nonAdjacentNeighbour->timdFlag && cuNeighbours.size() < numCUs)
    {
      cuNeighbours.push_back(nonAdjacentNeighbour);
    }
  }

  // Deduplicate candidates
  static_vector<const CodingUnit *, numCUs> cuNeighboursFiltered;
  for (int i = 0; i < cuNeighbours.size(); i++)
  {
    bool useNeighbour = true;
    for (int j = i-1; j >= 0; j--)
    {
      if (cuNeighbours[i]->lx() == cuNeighbours[j]->lx() && cuNeighbours[i]->ly() == cuNeighbours[j]->ly())
      {
        useNeighbour = false;
        break;
      }
    }
    if (useNeighbour)
    {
      cuNeighboursFiltered.push_back(cuNeighbours[i]);
    }
  }
  cuNeighbours = std::move(cuNeighboursFiltered);

  /* -----------------------------------------------------------------
  ---------------- Sort neighbours by distance -----------------------
  ----------------------------------------------------------------- */
  size_t limitMaxNeigh = 5;
  static_vector<size_t, numCUs> neighboursInDistOrder;
  // Calculate the distance to each neighbour and store in dists.
  static_vector<int, numCUs> dists;
  for (size_t i = 0; i < cuNeighbours.size(); i++)
  {
    const int dx = abs((int)(cu.lx()) - (int)(cuNeighbours[i]->lx()));
    const int dy = abs((int)(cu.ly()) - (int)(cuNeighbours[i]->ly()));
    const int d = dx + dy;
    dists.push_back(d);
  }
  
  // Sort neighbours in ascending order of distance.
  auto neighbourComp = [&](size_t a, size_t b)
  {
    return dists[a] < dists[b] || (dists[a] == dists[b] && a < b);
  };
  for (size_t i = 0; i < cuNeighbours.size(); i++)
  {
    neighboursInDistOrder.push_back(i);
  }
  std::sort(neighboursInDistOrder.begin(), neighboursInDistOrder.end(), neighbourComp);
  CHECK(cuNeighbours.size() != neighboursInDistOrder.size(),
        "cuNeighbours and neighboursInDistOrder not correctly associated");

  // Discard all but the nearest limitMaxNeigh neighbours.
  cuNeighboursFiltered.clear();
  const size_t numToMix = std::min(cuNeighbours.size(), limitMaxNeigh);
  for (int i = 0; i < cuNeighbours.size() && cuNeighboursFiltered.size() < numToMix; i++)
  {
    for (int j = 0; j < numToMix; j++)
    {
      if (neighboursInDistOrder[j] == i)
      {
        cuNeighboursFiltered.push_back(cuNeighbours[i]);
      }
    }
  }
  cuNeighbours = std::move(cuNeighboursFiltered);
  
  return;
}

template<typename T, size_t N>
void IntraPrediction::calcTimdMrgCandCosts(
    const CodingUnit &cu,
    static_vector<TimdInfo, NUM_TIMD_MERGE_CUS> &timdMrgList,
    static_vector<T, N>& uiModeList,
    static_vector<uint64_t, N>& candCostList)
{
  const CompArea &area = cu.Y();
  SizeType uiWidth         = cu.lwidth();
  SizeType uiHeight        = cu.lheight();
  int      iCurX = cu.lx();
  int      iCurY = cu.ly();
  int      iRefX = -1, iRefY = -1;
  uint32_t uiRefWidth = 0, uiRefHeight = 0;
  int      iTempWidth = 1, iTempHeight = 1;
  TemplateType eTempType = CU::deriveTimdRefType(iCurX, iCurY, uiWidth, uiHeight, iTempWidth, iTempHeight, iRefX,
                                                 iRefY, uiRefWidth, uiRefHeight);
  
  int      channelBitDepth = cu.slice->getSPS()->getBitDepth(ChannelType::LUMA);
  auto &   pu      = *cu.firstPU;
  uint32_t uiRealW = uiRefWidth + (eTempType == TemplateType::LEFT_NEIGHBOR ? iTempWidth : 0);
  uint32_t uiRealH = uiRefHeight + (eTempType == TemplateType::ABOVE_NEIGHBOR ? iTempHeight : 0);
  uint32_t      uiRealW2   = uiRefWidth + (eTempType == TemplateType::LEFT_NEIGHBOR ? iTempWidth : 0);
  uint32_t      uiRealH2   = uiRefHeight + (eTempType == TemplateType::ABOVE_NEIGHBOR ? iTempHeight : 0);
  const UnitArea localUnitArea(pu.chromaFormat, Area(0, 0, uiRealW2, uiRealH2));
  ptrdiff_t uiPredStride = m_tempBuffer[0].getBuf(localUnitArea.Y()).stride;
  Pel *piPred = m_tempBuffer[0].getBuf(localUnitArea.Y()).buf;
  const CodingStructure &cs = *cu.cs;
  m_ipaParam.multiRefIndex  = iTempWidth;
  Pel *piOrg                = cs.picture->getRecoBuf(area).buf;
  ptrdiff_t iOrgStride      = cs.picture->getRecoBuf(area).stride;
  piOrg += (iRefY - iCurY) * iOrgStride + (iRefX - iCurX);
  DistParam distParamSad[2];   // above, left
  distParamSad[0].applyWeight = false;
  distParamSad[0].useMR       = false;
  distParamSad[1].applyWeight = false;
  distParamSad[1].useMR       = false;
  constexpr bool useSatd = false;
  if (eTempType == TemplateType::LEFT_ABOVE_NEIGHBOR)
  {
    m_timdSatdCost->setTimdDistParam(distParamSad[0], piOrg + iTempWidth, piPred + iTempWidth, iOrgStride, uiPredStride, channelBitDepth, COMPONENT_Y, uiWidth, iTempHeight, 0, 1, useSatd);
    m_timdSatdCost->setTimdDistParam(distParamSad[1], piOrg + iTempHeight * iOrgStride, piPred + iTempHeight * uiPredStride, iOrgStride, uiPredStride, channelBitDepth, COMPONENT_Y, iTempWidth, uiHeight, 0, 1, useSatd);
  }
  else if (eTempType == TemplateType::LEFT_NEIGHBOR)
  {
    m_timdSatdCost->setTimdDistParam(distParamSad[1], piOrg, piPred, iOrgStride, uiPredStride, channelBitDepth, COMPONENT_Y, iTempWidth, uiHeight, 0, 1, useSatd);
  }
  else if (eTempType == TemplateType::ABOVE_NEIGHBOR)
  {
    m_timdSatdCost->setTimdDistParam(distParamSad[0], piOrg, piPred, iOrgStride, uiPredStride, channelBitDepth, COMPONENT_Y, uiWidth, iTempHeight, 0, 1, useSatd);
  }
  initTimdIntraPatternLuma(cu, area, eTempType != TemplateType::ABOVE_NEIGHBOR ? iTempWidth : 0,
                           eTempType != TemplateType::LEFT_NEIGHBOR ? iTempHeight : 0, uiRefWidth, uiRefHeight);
  
  int iNum = (int)timdMrgList.size();

  // create and store all predictions
  std::array<bool, EXT_VDIA_IDX + 1> predDone;
  predDone.fill(false);
  std::array<uint64_t, EXT_VDIA_IDX + 1> predCost;
  predCost.fill(MAX_UINT64);

  auto calculateCost = [&](int mode)
  {
    uint64_t uiCostTmp;
    initPredTimdIntraParams(pu, area, mode);
    predTimdIntraAng(COMPONENT_Y, pu, mode, piPred, uiPredStride, uiRealW, uiRealH, eTempType,
                     (eTempType == TemplateType::ABOVE_NEIGHBOR) ? 0 : iTempWidth,
                     (eTempType == TemplateType::LEFT_NEIGHBOR) ? 0 : iTempHeight);
    if (eTempType == TemplateType::LEFT_ABOVE_NEIGHBOR)
    {
      uiCostTmp = distParamSad[0].distFunc(distParamSad[0])
                + distParamSad[1].distFunc(distParamSad[1]);
    }
    else if (eTempType == TemplateType::LEFT_NEIGHBOR)
    {
      uiCostTmp = distParamSad[1].distFunc(distParamSad[1]);
    }
    else if (eTempType == TemplateType::ABOVE_NEIGHBOR)
    {
      uiCostTmp = distParamSad[0].distFunc(distParamSad[0]);
    }
    else
    {
      CHECK(true, "At least one template side must be available.");
    }
    return uiCostTmp;
  };

  const bool isEncoder = cu.cs->pcv->isEncoder;
  auto getCost = [&](int mode)
  {
    uint64_t cost;
    if (isEncoder && g_timdMrgCost[mode] != MAX_UINT64)
    {
      cost = g_timdMrgCost[mode];
    }
    else
    {
      cost = calculateCost(mode);
    }

    predCost[mode] = cost;
    predDone[mode] = true;
  };

  for (int iMode = 0; iMode < iNum; iMode++)
  {
    const auto& modes = timdMrgList[iMode].modes;
    if (!predDone[modes[0]])
    {
      getCost(modes[0]);
    }
  }

  /* -----------------------------------------------------------------
   ----------- Sort neighbour cands by weighted sum -----------
   ------------- of their individual modes' template cost -------------
   ----------------------------------------------------------------- */
  for (int iMode = 0; iMode < iNum; iMode++)
  {
    int mode1 = timdMrgList[iMode].modes[0];
    const uint64_t uiCost = predCost[mode1];
    updateCandList(iMode, uiCost, uiModeList, candCostList, NUM_TIMD_MERGE_MODES + 1);
  }
  if (uiModeList.size() > 1 && candCostList.size() > 1 && uiModeList[0] >= 0 && uiModeList[1] >= 0 && candCostList[1] < 1.1 * candCostList[0])
  {
    std::swap(uiModeList[0], uiModeList[1]);
    std::swap(candCostList[0], candCostList[1]);
  }
  return;
}
void IntraPrediction::genTimdMrgList(
    const CodingUnit &cu,
    const static_vector<const CodingUnit*, NUM_TIMD_MERGE_CUS> &cuNeighbours,
    static_vector<TimdInfo, NUM_TIMD_MERGE_CUS> &timdMrgList)
{
  /* -----------------------------------------------------------------
   ------------------- Build Timd-Merge list     ------------------
   --------------------- from remaining neighbours --------------------
   ----------------------------------------------------------------- */
  for (int i = 0; i < cuNeighbours.size(); i++)
  {
    if (cuNeighbours[i]->timdMrg)
    {
      for (int k = 0; k < NUM_TIMD_MERGE_MODES; k++)
      {
        bool isThere = false;
        for (int idx = 0; idx < timdMrgList.size(); idx++)
        {
          if (timdMrgList[idx].modes[0] == cuNeighbours[i]->timdMrgList[k].modes[0] && timdMrgList[idx].modes[1] == cuNeighbours[i]->timdMrgList[k].modes[1])
          {
            isThere = true;
            break;
          }
        }
        if (!isThere && cuNeighbours[i]->timdMrgList[k].modes[0] != INVALID_TIMD_IDX)
        {
          TimdInfo m = cuNeighbours[i]->timdMrgList[k];
          m.checkWA.fill(true);
          if (!CS::isDualITree(*cu.cs))
          {
            m.trType.fill(TransType::DCT2);
          }
          timdMrgList.push_back(m);
        }
      }
    }
    else
    {
      bool isThere = false;
      for (int idx = 0; idx < timdMrgList.size(); idx++)
      {
        if (timdMrgList[idx].modes[0] == cuNeighbours[i]->timdInfo.modes[0] && timdMrgList[idx].modes[1] == cuNeighbours[i]->timdInfo.modes[1])
        {
          isThere = true;
          break;
        }
      }
      if (!isThere)
      {
        TimdInfo m = cuNeighbours[i]->timdInfo;
        m.checkWA.fill(true);
        if (!CS::isDualITree(*cu.cs))
        {
          m.trType.fill(TransType::DCT2);
        }
        timdMrgList.push_back(m);
      }
    }
  }
  return;
}
void IntraPrediction::deriveTimdMergeModes(const CPelBuf &recoBuf, const CompArea &area, CodingUnit &cu)
{
  /* -----------------------------------------------------------------------------------
  Step 1: Collect adjacent neighbour cands
  Step 2: Collect non-adjacent neighbour cands
  Step 3: Sort neighbours by distance
  Step 4: Build Timd-Merge list from remaining neighbours
  Step 5: Compute template cost of individual modes in the merge list
  Step 6: Sort neighbour cands by weighted sum of their individual modes' template cost
  Step 7: Store best neighbour cands in CU
  ------------------------------------------------------------------------------------ */
  cu.timdMrgCand = 0;
  for (int i = 0; i < NUM_TIMD_MERGE_MODES; i++)
  {
    cu.timdMrgList[i] = TimdInfo();
  }
  if (!cu.slice->getSPS()->getUseTimd())
  {
    return;
  }
  
  SizeType uiWidth         = cu.lwidth();
  SizeType uiHeight        = cu.lheight();
  int      iCurX = cu.lx();
  int      iCurY = cu.ly();
  int      iRefX = -1, iRefY = -1;
  uint32_t uiRefWidth = 0, uiRefHeight = 0;
  int      iTempWidth = 1, iTempHeight = 1;
  TemplateType eTempType = CU::deriveTimdRefType(iCurX, iCurY, uiWidth, uiHeight, iTempWidth, iTempHeight, iRefX,
                                                                 iRefY, uiRefWidth, uiRefHeight);
  if (eTempType == TemplateType::NO_NEIGHBOR)
  {
    return;
  }
  static_vector<const CodingUnit*, NUM_TIMD_MERGE_CUS> cuNeighbours;
  static_vector<TimdInfo, NUM_TIMD_MERGE_CUS> timdMrgList;
  searchTimdMrgCus(cu, cuNeighbours);
  cu.timdMrgCand = (int)cuNeighbours.size();
  genTimdMrgList(cu, cuNeighbours, timdMrgList);

  if (!timdMrgList.size())
  {
    return;
  }
  if (timdMrgList.size() == 1)
  {
    cu.timdMrgList[0] = timdMrgList[0];
    return;
  }
  /* -----------------------------------------------------------------
  ------------------- Compute template cost  -----------------
  ----------------- individual modes in the merge list ---------------
  ----------------------------------------------------------------- */
  static_vector<int, NUM_TIMD_MERGE_MODES + 1> uiModeList;
  static_vector<uint64_t, NUM_TIMD_MERGE_MODES + 1> uiCostList;
  calcTimdMrgCandCosts(cu, timdMrgList, uiModeList, uiCostList);

  /* -----------------------------------------------------------------
  -------------- Store best neighbour cands in CU ------------
  ----------------------------------------------------------------- */
  for (int i = 0; i < NUM_TIMD_MERGE_MODES; i++)
  {
    if (uiModeList[i] < 0)
    {
      break;
    }
    cu.timdMrgList[i] = timdMrgList[uiModeList[i]];
  }
}
#endif

#if SGPM
void IntraPrediction::deriveSgpmModeOrdered(const CPelBuf& recoBuf, const CompArea& area, CodingUnit& cu)
{
  static_vector<SgpmInfo, SGPM_NUM> candModeList;
  static_vector<double, SGPM_NUM>   candCostList;

  SizeType uiWidth = cu.lwidth();
  SizeType uiHeight = cu.lheight();

  int      iCurX = cu.lx();
  int      iCurY = cu.ly();
  int      iRefX = -1, iRefY = -1;
  uint32_t uiRefWidth = 0, uiRefHeight = 0;

  const int iTempWidth = SGPM_TEMPLATE_SIZE, iTempHeight = SGPM_TEMPLATE_SIZE;

  TemplateType eTempType = CU::deriveTimdRefType(iCurX, iCurY, uiWidth, uiHeight, iTempWidth, iTempHeight, iRefX,
    iRefY, uiRefWidth, uiRefHeight);
  auto& pu = *cu.firstPU;
  uint32_t      uiRealW = uiRefWidth + (eTempType == TemplateType::LEFT_NEIGHBOR ? iTempWidth : 0);
  uint32_t      uiRealH = uiRefHeight + (eTempType == TemplateType::ABOVE_NEIGHBOR ? iTempHeight : 0);

  const UnitArea localUnitArea(pu.chromaFormat, Area(0, 0, uiRealW, uiRealH));
  ptrdiff_t      uiPredStride = m_tempBuffer[0].getBuf(localUnitArea.Y()).stride;
  CHECK(eTempType != TemplateType::LEFT_ABOVE_NEIGHBOR, "left and above both should exist");

  const CodingStructure& cs = *cu.cs;
  m_ipaParam.multiRefIndex = iTempWidth;

  initTimdIntraPatternLuma(cu, area, eTempType != TemplateType::ABOVE_NEIGHBOR ? iTempWidth : 0,
    eTempType != TemplateType::LEFT_NEIGHBOR ? iTempHeight : 0, uiRefWidth, uiRefHeight);

#if JVET_AG0152_SGPM_ITMP_IBC
  Distortion sadWholeTM[NUM_LUMA_MODE + SGPM_NUM_BVS];
#if JVET_AJ0107_GPM_SHAPE_ADAPT
  Distortion sadPartsTM[NUM_LUMA_MODE + SGPM_NUM_BVS][SGPM_TOTAL_NUM_PARTITIONS];
#else
  Distortion sadPartsTM[NUM_LUMA_MODE + SGPM_NUM_BVS][GEO_NUM_PARTITION_MODE];
#endif
  uint8_t    ipmList[GEO_NUM_PARTITION_MODE][2][SGPM_NUM_MPM + SGPM_NUM_BVS];
#if JVET_AJ0107_GPM_SHAPE_ADAPT
  bool       sadPartsNeeded[NUM_LUMA_MODE + SGPM_NUM_BVS][SGPM_TOTAL_NUM_PARTITIONS] = {};
#else
  bool       sadPartsNeeded[NUM_LUMA_MODE + SGPM_NUM_BVS][GEO_NUM_PARTITION_MODE] = {};
#endif
  bool       ipmNeeded[NUM_LUMA_MODE + SGPM_NUM_BVS] = {};

#if JVET_AH0200_INTRA_TMP_BV_REORDER
  int numBVs = (int)m_sgpmMvBasedMergeCandidates.size();
#else
  int numBVs = (int)m_bvBasedMergeCandidates.size();
#endif
  int numItmpIbc = std::min(numBVs, SGPM_NUM_BVS);

  std::vector<std::pair<Mv, Distortion>> BVCostVec(numBVs);
#if JVET_AH0200_INTRA_TMP_BV_REORDER
  PelUnitBuf tempPUTopBuf(pu.chromaFormat, PelBuf(m_tempBuffer[0].getBuf(localUnitArea.Y()).buf + iTempWidth, uiPredStride, uiRealW - iTempWidth, iTempHeight));
  PelUnitBuf tempPULeftBuf(pu.chromaFormat, PelBuf(m_tempBuffer[0].getBuf(localUnitArea.Y()).buf + iTempHeight * uiPredStride, uiPredStride, iTempWidth, uiRealH - iTempHeight));
#endif
  for (int i = 0; i < numBVs; i++)
  {
#if JVET_AH0200_INTRA_TMP_BV_REORDER
    Mv curBv = m_sgpmMvBasedMergeCandidates[i];
#else
    Mv curBv = m_bvBasedMergeCandidates[i];

    Pel* tempPred = m_sgpmBuffer[0].getBuf(localUnitArea.Y()).buf;
    Pel* piOrg = cs.picture->getRecoBuf(area).buf;
    int  iOrgStride = cs.picture->getRecoBuf(area).stride;
    piOrg += (iRefY - iCurY) * iOrgStride + (iRefX - iCurX);
#endif
    PelBuf predBuf = m_tempBuffer[0].getBuf(localUnitArea.Y());
    PelBuf recBuf = cs.picture->getRecoBuf(area);
    PelBuf adBuf = m_tempBuffer[0].getBuf(localUnitArea.Y());

#if JVET_AH0200_INTRA_TMP_BV_REORDER
    Mv tempMv(curBv);
    Mv mvTop(0, -iTempHeight);
    mvTop.changePrecision(MvPrecision::ONE, MvPrecision::INTERNAL);
    mvTop += tempMv;
    m_pcInterPred->getPredIBCBlk(pu, COMPONENT_Y, pu.cs->picture, mvTop, tempPUTopBuf, true, true);

    Mv mvLeft(-iTempWidth, 0);
    mvLeft.changePrecision(MvPrecision::ONE, MvPrecision::INTERNAL);
    mvLeft += tempMv;
    m_pcInterPred->getPredIBCBlk(pu, COMPONENT_Y, pu.cs->picture, mvLeft, tempPULeftBuf, true, true);
#else
    predTimdIbcItmp(COMPONENT_Y, pu, curBv, tempPred, uiPredStride, uiRealW, uiRealH, eTempType, iTempWidth, iTempHeight, piOrg, iOrgStride);
#endif
    Distortion uiCurCost = m_if.m_sadTM(pu, uiWidth, uiHeight, iTempWidth, iTempHeight, COMPONENT_Y, predBuf, recBuf, adBuf);
    BVCostVec[i] = { curBv, uiCurCost };
  }
  std::stable_sort(BVCostVec.begin(), BVCostVec.end(), [](const std::pair<Mv, Distortion>& l, const std::pair<Mv, Distortion>& r) {return l.second < r.second; });
#else
  Distortion sadWholeTM[NUM_LUMA_MODE];
#if JVET_AJ0107_GPM_SHAPE_ADAPT
  Distortion sadPartsTM[NUM_LUMA_MODE][SGPM_TOTAL_NUM_PARTITIONS];
#else
  Distortion sadPartsTM[NUM_LUMA_MODE][GEO_NUM_PARTITION_MODE];
#endif
  uint8_t    ipmList[GEO_NUM_PARTITION_MODE][2][SGPM_NUM_MPM];
#if JVET_AJ0107_GPM_SHAPE_ADAPT
  bool       sadPartsNeeded[NUM_LUMA_MODE][SGPM_TOTAL_NUM_PARTITIONS] = {};
#else
  bool       sadPartsNeeded[NUM_LUMA_MODE][GEO_NUM_PARTITION_MODE] = {};
#endif
  bool       ipmNeeded[NUM_LUMA_MODE] = {};
#endif
#if RSGPM 
#if JVET_AG0152_SGPM_ITMP_IBC
  bool       ipmNeededforRsgpm[NUM_LUMA_MODE + SGPM_NUM_BVS] = {};
#else
  bool       ipmNeededforRsgpm[NUM_LUMA_MODE] = {};
#endif

  int        ipmIdxInList[NUM_LUMA_MODE];
  memset(ipmIdxInList, 0, NUM_LUMA_MODE * sizeof(int));
#endif

#if JVET_AJ0107_GPM_SHAPE_ADAPT
  for (int splitDir = 0; splitDir < SGPM_TOTAL_NUM_PARTITIONS; splitDir++)
#else
  for (int splitDir = 0; splitDir < GEO_NUM_PARTITION_MODE; splitDir++)
#endif
  {
#if RSGPM
    if (!pu.cs->pcv->isEncoder && PU::isRegressionSgpm(pu))
    {
      break;
    }
#endif
#if JVET_AJ0107_GPM_SHAPE_ADAPT
    const int mapSplitDir = g_sgpmSplitDir[splitDir];
    int16_t angle = g_geoParams[mapSplitDir].angleIdx;
#else
    if (!g_sgpmSplitDir[splitDir])
    {
      continue;
    }

    int16_t angle = g_geoParams[splitDir].angleIdx;
#endif
    for (int partIdx = 0; partIdx < 2; partIdx++)
    {
#if JVET_AJ0107_GPM_SHAPE_ADAPT
      PU::getSgpmIntraMPMs(pu, ipmList[splitDir][partIdx], mapSplitDir, g_geoTmShape[partIdx][angle]);
#else
      PU::getSgpmIntraMPMs(pu, ipmList[splitDir][partIdx], splitDir, g_geoTmShape[partIdx][angle]);
#endif
      for (int modeIdx = 0; modeIdx < SGPM_NUM_MPM; modeIdx++)
      {
        int ipmIdx = ipmList[splitDir][partIdx][modeIdx];
        ipmNeeded[ipmIdx] = true;
        sadPartsNeeded[ipmIdx][splitDir] = true;
      }
#if JVET_AG0152_SGPM_ITMP_IBC
      for (int modeIdx = 0; modeIdx < numItmpIbc; modeIdx++)
      {
        int ipmIdx = SGPM_BV_START_IDX + modeIdx;
#if JVET_AJ0107_GPM_SHAPE_ADAPT
        ipmList[splitDir][partIdx][modeIdx + SGPM_NUM_MPM] = ipmIdx;
#else
        ipmList[splitDir][partIdx][modeIdx + SGPM_NUM_MPM] = ipmIdx;
#endif
        ipmNeeded[ipmIdx] = true;
#if JVET_AJ0107_GPM_SHAPE_ADAPT
        sadPartsNeeded[ipmIdx][splitDir] = true;
#else
        sadPartsNeeded[ipmIdx][splitDir] = true;
#endif
      }
#endif
    }

  }

#if RSGPM
  const int numRegularMode = NUM_PRIMARY_MOST_PROBABLE_MODES;
#if SECONDARY_MPM
  uint8_t mpmList[NUM_MOST_PROBABLE_MODES];
#else
  unsigned mpmList[NUM_MOST_PROBABLE_MODES];
#endif
  if (PU::isRegressionSgpmAllow(pu) && (pu.cs->pcv->isEncoder || PU::isRegressionSgpm(pu)))
  {
#if JVET_AK0059_MDIP
    cu.isModeExcluded = false;
#endif
    int numCand        = 0;
    mpmList[numCand++] = PLANAR_IDX;
#if TMRL
    numCand += getSpatialIpm(
#if JVET_AL0125_IMPROVEMENT_ON_MPM
      false,
#endif
      pu, mpmList + 1, numRegularMode - 1
                             , false
 #if PDP
                             , false
                             , false
#endif

    );
    fillMPMList(
#if JVET_AL0125_IMPROVEMENT_ON_MPM      
      false,     
      false,
#endif      
      pu, mpmList, numRegularMode, numCand, false
#if PDP
    , false
#endif
    );
#endif
#if JVET_AK0059_MDIP
    cu.isModeExcluded = true;
#endif

    for (int modeIdx = 0; modeIdx < numRegularMode; modeIdx++)
    {
      ipmNeededforRsgpm[mpmList[modeIdx]] = true;
      ipmIdxInList[mpmList[modeIdx]] = modeIdx + 1;
    }
#if JVET_AG0152_SGPM_ITMP_IBC
    for (int modeIdx = 0; modeIdx < numItmpIbc; modeIdx++)
    {
      ipmNeededforRsgpm[SGPM_BV_START_IDX + modeIdx] = true;
    }
#endif
  }
#endif

  for (int ipmIdx = 0; ipmIdx < NUM_LUMA_MODE; ipmIdx++)
  {
#if RSGPM
    if (ipmNeeded[ipmIdx] || ipmNeededforRsgpm[ipmIdx])
#else
    if (ipmNeeded[ipmIdx])
#endif
    {
      int iMode = MAP67TO131(ipmIdx);
      initPredTimdIntraParams(pu, area, iMode, true);
#if RSGPM
      Pel* tempPred = m_tempBuffer[ipmIdxInList[ipmIdx]].getBuf(localUnitArea.Y()).buf;
#else
      Pel* tempPred = m_tempBuffer[0].getBuf(localUnitArea.Y()).buf;
#endif
      predTimdIntraAng(COMPONENT_Y, pu, iMode, tempPred, uiPredStride, uiRealW, uiRealH, eTempType,
        (eTempType == TemplateType::ABOVE_NEIGHBOR) ? 0 : iTempWidth, (eTempType == TemplateType::LEFT_NEIGHBOR) ? 0 : iTempHeight);

#if RSGPM
      if (!ipmNeeded[ipmIdx])
      {
        continue;
      }
      PelBuf predBuf = m_tempBuffer[ipmIdxInList[ipmIdx]].getBuf(localUnitArea.Y());
#else
      PelBuf predBuf = m_tempBuffer[0].getBuf(localUnitArea.Y());
#endif
      PelBuf recBuf = cs.picture->getRecoBuf(area);
      PelBuf adBuf = m_tempBuffer[0].getBuf(localUnitArea.Y());

      sadWholeTM[ipmIdx] =
        m_if.m_sadTM(pu, uiWidth, uiHeight, iTempWidth, iTempHeight, COMPONENT_Y, predBuf, recBuf, adBuf);

#if JVET_AJ0107_GPM_SHAPE_ADAPT
      for (int splitDir = 0; splitDir < SGPM_TOTAL_NUM_PARTITIONS; splitDir++)
#else
      for (int splitDir = 0; splitDir < GEO_NUM_PARTITION_MODE; splitDir++)
#endif
      {
        if (sadPartsNeeded[ipmIdx][splitDir])
        {
          sadPartsTM[ipmIdx][splitDir] =
#if JVET_AJ0107_GPM_SHAPE_ADAPT
            m_if.m_sgpmSadTM(pu, uiWidth, uiHeight, iTempWidth, iTempHeight, COMPONENT_Y, g_sgpmSplitDir[splitDir], adBuf);
#else
            m_if.m_sgpmSadTM(pu, uiWidth, uiHeight, iTempWidth, iTempHeight, COMPONENT_Y, splitDir, adBuf);
#endif
        }
      }
    }
  }
#if JVET_AG0152_SGPM_ITMP_IBC
  for (int i = 0; i < numItmpIbc; i++)
  { 
    int ipmIdx = SGPM_BV_START_IDX + i;
#if RSGPM
    if (ipmNeeded[ipmIdx] || ipmNeededforRsgpm[ipmIdx])
#else
    if (ipmNeeded[ipmIdx])
#endif
    {
#if JVET_AH0200_INTRA_TMP_BV_REORDER
#if RSGPM
      PelUnitBuf tempPUTopBufWithIdx(pu.chromaFormat, PelBuf(m_tempBuffer[NUM_PRIMARY_MOST_PROBABLE_MODES + 1 + i].getBuf(localUnitArea.Y()).buf + iTempWidth, uiPredStride, uiRealW - iTempWidth, iTempHeight));
      PelUnitBuf tempPULeftBufWithIdx(pu.chromaFormat, PelBuf(m_tempBuffer[NUM_PRIMARY_MOST_PROBABLE_MODES + 1 + i].getBuf(localUnitArea.Y()).buf + iTempHeight * uiPredStride, uiPredStride, iTempWidth, uiRealH - iTempHeight));
#endif
      Mv tempMv(BVCostVec[i].first);
      Mv mvTop(0, -iTempHeight);
      mvTop.changePrecision(MvPrecision::ONE, MvPrecision::INTERNAL);
      mvTop += tempMv;
#if RSGPM
      m_pcInterPred->getPredIBCBlk(pu, COMPONENT_Y, pu.cs->picture, mvTop, tempPUTopBufWithIdx, true, true);
#else
      m_pcInterPred->getPredIBCBlk(pu, COMPONENT_Y, pu.cs->picture, mvTop, tempPUTopBuf, true, true);
#endif

      Mv mvLeft(-iTempWidth, 0);

      mvLeft.changePrecision(MvPrecision::ONE, MvPrecision::INTERNAL);
      mvLeft += tempMv;
#if RSGPM
      m_pcInterPred->getPredIBCBlk(pu, COMPONENT_Y, pu.cs->picture, mvLeft, tempPULeftBufWithIdx, true, true);
#else
      m_pcInterPred->getPredIBCBlk(pu, COMPONENT_Y, pu.cs->picture, mvLeft, tempPULeftBuf, true,true);
#endif
#else
#if RSGPM
      Pel* tempPred = m_sgpmBuffer[NUM_PRIMARY_MOST_PROBABLE_MODES + 1 + i].getBuf(localUnitArea.Y()).buf;
#else
      Pel* tempPred = m_sgpmBuffer[0].getBuf(localUnitArea.Y()).buf;
#endif
      Pel* piOrg = cs.picture->getRecoBuf(area).buf;
      int  iOrgStride = cs.picture->getRecoBuf(area).stride;
      piOrg += (iRefY - iCurY) * iOrgStride + (iRefX - iCurX);
      predTimdIbcItmp(COMPONENT_Y, pu, bVCostVec[i].first, tempPred, uiPredStride, uiRealW, uiRealH, eTempType, iTempWidth, iTempHeight, piOrg, iOrgStride);
#endif
#if RSGPM
      if (!ipmNeeded[ipmIdx])
      {
        continue;
      }
      PelBuf predBuf = m_tempBuffer[NUM_PRIMARY_MOST_PROBABLE_MODES + 1 + i].getBuf(localUnitArea.Y());
#else
      PelBuf predBuf = m_tempBuffer[0].getBuf(localUnitArea.Y());
#endif
      PelBuf recBuf = cs.picture->getRecoBuf(area);
      PelBuf adBuf = m_tempBuffer[0].getBuf(localUnitArea.Y());

      sadWholeTM[ipmIdx] =
        m_if.m_sadTM(pu, uiWidth, uiHeight, iTempWidth, iTempHeight, COMPONENT_Y, predBuf, recBuf, adBuf);

#if JVET_AJ0107_GPM_SHAPE_ADAPT
      for (int splitDirIdx = 0; splitDirIdx < SGPM_TOTAL_NUM_PARTITIONS; splitDirIdx++)
      {
        int splitDir = g_sgpmSplitDir[splitDirIdx];
#else
      for (int splitDir = 0; splitDir < GEO_NUM_PARTITION_MODE; splitDir++)
      {
#endif
#if JVET_AJ0107_GPM_SHAPE_ADAPT
        if (sadPartsNeeded[ipmIdx][splitDirIdx])
        {
          sadPartsTM[ipmIdx][splitDirIdx] =
#else
        if (sadPartsNeeded[ipmIdx][splitDir])
        {
          sadPartsTM[ipmIdx][splitDir] =
#endif
            m_if.m_sgpmSadTM(pu, uiWidth, uiHeight, iTempWidth, iTempHeight, COMPONENT_Y, splitDir, adBuf);
        }
      }
    }
  }
#endif
  // check every possible combination
  uint32_t cntComb = 0;
#if RSGPM
  static_vector<SgpmInfo, SGPM_CAND_NUM> tmpModeList;
  static_vector<double, SGPM_CAND_NUM> tmpCostList;
  const int bcwBlendingLog2WeightBase = 5;  // BCW is 3, GEO is 5
  int min = 1;
  int max = (1 << bcwBlendingLog2WeightBase) - 1;
  AffineBlendingModel blendModel;
  blendModel = AffineBlendingModel(bcwBlendingLog2WeightBase, min, max); // only positive weights
  bool skipRsgpm = (!PU::isRegressionSgpmAllow(pu) || (!pu.cs->pcv->isEncoder && !PU::isRegressionSgpm(pu)));
  if (!skipRsgpm)
  {
#if JVET_AG0152_SGPM_ITMP_IBC
    for (int mode0Idx = 0; mode0Idx < numRegularMode + numItmpIbc - 1; mode0Idx++)
    {
      for (int mode1Idx = mode0Idx + 1; mode1Idx < numRegularMode + numItmpIbc; mode1Idx++)
      {
#else
    for (int mode0Idx = 0; mode0Idx < numRegularMode - 1; mode0Idx++)
    {
      for (int mode1Idx = mode0Idx + 1; mode1Idx < numRegularMode; mode1Idx++)
      {
#endif
        if (mode0Idx == mode1Idx)
        {
          continue;
        }

        int ipm0Idx = 0;
        int ipm1Idx = 0;
#if JVET_AG0152_SGPM_ITMP_IBC
        Mv sgpmBv0 = Mv(0, 0);
        Mv sgpmBv1 = Mv(0, 0);
#endif
        PelBuf tempPred0;
        PelBuf tempPred1;
#if JVET_AG0152_SGPM_ITMP_IBC
        if (mode0Idx < numRegularMode)
        {
          ipm0Idx = mpmList[mode0Idx];
          tempPred0 = m_tempBuffer[mode0Idx + 1].getBuf(localUnitArea.Y());
        }
        else
        {
          ipm0Idx = SGPM_BV_START_IDX + mode0Idx - numRegularMode;
          sgpmBv0 = BVCostVec[ipm0Idx - SGPM_BV_START_IDX].first;
          tempPred0 = m_tempBuffer[mode0Idx + 1].getBuf(localUnitArea.Y());
        }
        if (mode1Idx < numRegularMode)
        {
          ipm1Idx = mpmList[mode1Idx];
          tempPred1 = m_tempBuffer[mode1Idx + 1].getBuf(localUnitArea.Y());
        }
        else
        {
          ipm1Idx = SGPM_BV_START_IDX + mode1Idx - numRegularMode;
          sgpmBv1 = BVCostVec[ipm1Idx - SGPM_BV_START_IDX].first;
          tempPred1 = m_tempBuffer[mode1Idx + 1].getBuf(localUnitArea.Y());
        }
#else
        ipm0Idx = mpmList[mode0Idx];
        tempPred0 = m_tempBuffer[mode0Idx + 1].getBuf(localUnitArea.Y());

        ipm1Idx = mpmList[mode1Idx];
        tempPred1 = m_tempBuffer[mode1Idx + 1].getBuf(localUnitArea.Y());
#endif
        PelBuf recBuf = cs.picture->getRecoBuf(area);
        PelBuf adBuf = m_tempBuffer[0].getBuf(localUnitArea.Y());

        // derive weights
        blendModel = AffineBlendingModel(bcwBlendingLog2WeightBase, min, max); // only positive weights
        double cost = (double)deriveSgpmBlending(pu, tempPred0, tempPred1, recBuf, adBuf, blendModel);

        cntComb++;

        if ((cntComb > RSGPM_CAND_NUM && cost < candCostList[RSGPM_CAND_NUM - 1]) || cntComb <= RSGPM_CAND_NUM)
        {
          updateCandList(SgpmInfo(0, ipm0Idx, ipm1Idx,
#if JVET_AG0152_SGPM_ITMP_IBC 
              sgpmBv0, sgpmBv1,
#endif  
            true, blendModel), cost, candModeList, candCostList, RSGPM_CAND_NUM);
        }
      }
    }
    cntComb = 0;
  }
#endif
#if JVET_AJ0107_GPM_SHAPE_ADAPT
  for (int splitDir = 0; splitDir < SGPM_TOTAL_NUM_PARTITIONS; splitDir++)
#else
  for (int splitDir = 0; splitDir < GEO_NUM_PARTITION_MODE; splitDir++)
#endif
  {
#if RSGPM
    if (!pu.cs->pcv->isEncoder && PU::isRegressionSgpm(pu))
    {
      break;
    }
#endif
#if !JVET_AJ0107_GPM_SHAPE_ADAPT
    if (!g_sgpmSplitDir[splitDir])
    {
      continue;
    }
#endif

#if JVET_AG0152_SGPM_ITMP_IBC
    for (int mode0Idx = 0; mode0Idx < SGPM_NUM_MPM + numItmpIbc; mode0Idx++)
    {
      for (int mode1Idx = 0; mode1Idx < SGPM_NUM_MPM + numItmpIbc; mode1Idx++)
#else
    for (int mode0Idx = 0; mode0Idx < SGPM_NUM_MPM; mode0Idx++)
    {
      for (int mode1Idx = 0; mode1Idx < SGPM_NUM_MPM; mode1Idx++)
#endif
      {
        int ipm0Idx = ipmList[splitDir][0][mode0Idx];
        int ipm1Idx = ipmList[splitDir][1][mode1Idx];
        if (ipm0Idx == ipm1Idx)
        {
          continue;
        }
#if JVET_AG0152_SGPM_ITMP_IBC 
#if JVET_AL0188_SGPM_FLIPAWARE_BV
        BvInfo sgpmBv0 = BvInfo(Mv(0, 0), 0);
        BvInfo sgpmBv1 = BvInfo(Mv(0, 0), 0);
#else
        Mv sgpmBv0 = Mv(0, 0);
        Mv sgpmBv1 = Mv(0, 0);
#endif
        if (ipm0Idx >= SGPM_BV_START_IDX)
        {
          sgpmBv0 = BVCostVec[ipm0Idx - SGPM_BV_START_IDX].first;
        }
        if (ipm1Idx >= SGPM_BV_START_IDX)
        {
          sgpmBv1 = BVCostVec[ipm1Idx - SGPM_BV_START_IDX].first;
        }
#endif
        double cost = static_cast<double>(sadPartsTM[ipm0Idx][splitDir]) + static_cast<double>(sadWholeTM[ipm1Idx])
          - static_cast<double>(sadPartsTM[ipm1Idx][splitDir]);

        cntComb++;

#if RSGPM
        if (!PU::isRegressionSgpmAllow(pu))
        {
          if ((cntComb > SGPM_NUM && cost < candCostList[SGPM_NUM - 1]) || cntComb <= SGPM_NUM)
          {
            updateCandList(SgpmInfo(splitDir, ipm0Idx, ipm1Idx,
#if JVET_AG0152_SGPM_ITMP_IBC 
              sgpmBv0, sgpmBv1,
#endif  
              false, blendModel), cost, candModeList, candCostList, SGPM_NUM);
          }
        }
        else
        {
          if ((cntComb > SGPM_CAND_NUM && cost < tmpCostList[SGPM_CAND_NUM - 1]) || cntComb <= SGPM_CAND_NUM)
          {
            updateCandList(SgpmInfo(splitDir, ipm0Idx, ipm1Idx,
#if JVET_AG0152_SGPM_ITMP_IBC 
              sgpmBv0, sgpmBv1,
#endif
              false, blendModel), cost, tmpModeList, tmpCostList, SGPM_CAND_NUM);
          }
        }
#else
        if ((cntComb > SGPM_NUM && cost < candCostList[SGPM_NUM - 1]) || cntComb <= SGPM_NUM)
        {
          updateCandList(SgpmInfo(splitDir, ipm0Idx, ipm1Idx
#if JVET_AG0152_SGPM_ITMP_IBC 
            , sgpmBv0, sgpmBv1
#endif
          ), cost, candModeList, candCostList, SGPM_NUM);
        }
#endif
      }
    }
  }

#if RSGPM
  if (PU::isRegressionSgpmAllow(pu))
  {
    SgpmInfo sgpmInfo = SgpmInfo();
    if (!pu.cs->pcv->isEncoder && !PU::isRegressionSgpm(pu))
    {
      for (int i = 0; i < RSGPM_CAND_NUM; i++)
      {
        candModeList.push_back(sgpmInfo);
        candCostList.push_back(0);
      }
    }
    if (pu.cs->pcv->isEncoder || !PU::isRegressionSgpm(pu))
    {
      for (int i = 0; i < SGPM_CAND_NUM; i++)
      {
        candModeList.push_back(tmpModeList[i]);
        candCostList.push_back(tmpCostList[i]);
      }
    }
  }
#endif
  for (int i = 0; i < (int)candModeList.size(); i++)
  {
    cu.sgpmList[i] = candModeList[i];
  }
}
#if RSGPM
int IntraPrediction::deriveSgpmBlending(PredictionUnit& pu, PelBuf& predBuf0, PelBuf& predBuf1, PelBuf& recBuf, PelBuf& adBuf, AffineBlendingModel& blendModel)
{
  int width = pu.lumaSize().width;
  int height = pu.lumaSize().height;
  const int channelBitDepth = pu.cs->sps->getBitDepth(ChannelType::LUMA);

  Pel(*A)[CCCM_REF_SAMPLES_MAX] = m_a;
  static const int RSGPM_MAX_REF_SAMPLES = (MAX_CU_SIZE * 1 * 2);
  static Pel Y[RSGPM_MAX_REF_SAMPLES];

  int sampleNum = 0;
  const int iTempWidth = SGPM_TEMPLATE_SIZE, iTempHeight = SGPM_TEMPLATE_SIZE;

  // top template
  Pel* piPred0 = predBuf0.buf + iTempWidth;
  Pel* piPred1 = predBuf1.buf + iTempWidth;
  Pel* piRec = recBuf.buf - iTempHeight * recBuf.stride;

  for (int y = 0; y < iTempHeight; y++)
  {
    for (int x = 0; x < width; x++)
    {
      int posX = x;
      int posY = y - iTempHeight;
      A[0][sampleNum] = ((piPred1[x + y * predBuf1.stride] - piPred0[x + y * predBuf0.stride]) * posX);
      A[1][sampleNum] = ((piPred1[x + y * predBuf1.stride] - piPred0[x + y * predBuf0.stride]) * posY);
      A[2][sampleNum] = (piPred1[x + y * predBuf1.stride] - piPred0[x + y * predBuf0.stride]);
      Y[sampleNum++] = (piRec[x + y * recBuf.stride] - piPred0[x + y * predBuf0.stride]);
    }
  }

  // left template
  piPred0 = predBuf0.buf + iTempHeight * predBuf0.stride;
  piPred1 = predBuf1.buf + iTempHeight * predBuf1.stride;
  piRec = recBuf.buf - iTempWidth;

  for (int y = 0; y < height; y++)
  {
    for (int x = 0; x < iTempWidth; x++)
    {
      int posX = x - iTempWidth;
      int posY = y;
      A[0][sampleNum] = ((piPred1[x + y * predBuf1.stride] - piPred0[x + y * predBuf0.stride]) * posX);
      A[1][sampleNum] = ((piPred1[x + y * predBuf1.stride] - piPred0[x + y * predBuf0.stride]) * posY);
      A[2][sampleNum] = (piPred1[x + y * predBuf1.stride] - piPred0[x + y * predBuf0.stride]);
      Y[sampleNum++] = (piRec[x + y * recBuf.stride] - piPred0[x + y * predBuf0.stride]);
    }
  }
  CccmModel       bcwModel(3, channelBitDepth);
  CccmCovariance  bcwSolver;

  if (!sampleNum) // should never happen
  {
    bcwModel.clearModel();
  }
  else
  {
    bcwSolver.solve1(A, Y, sampleNum, 0, bcwModel);
  }

  const int bcwBlendingLog2WeightBase = 5;

  uint64_t  maxParam = blendModel.params[0] > blendModel.params[1] ? blendModel.params[0] : blendModel.params[1];
  maxParam = blendModel.params[2] > maxParam ? blendModel.params[2] : maxParam;
  int shiftA = floorLog2Uint64(maxParam) - 31;
  shiftA = shiftA < 0 ? 0 : shiftA;

  int offsetA = shiftA ? 1 << (shiftA - 1) : 0;
  blendModel.params[0] = (int)((bcwModel.params[0] + offsetA) >> shiftA);
  blendModel.params[1] = (int)((bcwModel.params[1] + offsetA) >> shiftA);
  blendModel.params[2] = (int)((bcwModel.params[2] + offsetA) >> shiftA);

#if JVET_AJ0237_INTERNAL_12BIT
  blendModel.shift = bcwModel.decimBits - shiftA - bcwBlendingLog2WeightBase;
#else
  blendModel.shift = CCCM_DECIM_BITS - shiftA - bcwBlendingLog2WeightBase;
#endif
  blendModel.offset = blendModel.shift ? (1 << (blendModel.shift - 1)) : 0;
  if (blendModel.shift < 0)
  {
    printf("deriveRegressionSgpmBlending() failed.\n");
    exit(0);
  }

  blendModel.valid = true;

  const int shiftBlend = bcwBlendingLog2WeightBase;
  const int iOne = 1 << shiftBlend;
  const int offBlend = 1 << (shiftBlend - 1);

  // check validity :
  int cornerWeight[4];
  cornerWeight[0] = blendModel.compute(0, 0);
  cornerWeight[1] = blendModel.compute(width - 1, 0);
  cornerWeight[2] = blendModel.compute(0, height - 1);
  cornerWeight[3] = blendModel.compute(width - 1, height - 1);
  int minWeight = cornerWeight[0];
  int maxWeight = cornerWeight[0];
  for (int i = 0; i < 4; i++)
  {
    minWeight = std::min(minWeight, cornerWeight[i]);
    maxWeight = std::max(maxWeight, cornerWeight[i]);
  }
  bool unvalid = abs(minWeight - maxWeight) <= 4;
  if (unvalid)
  {
    blendModel.params[0] = (int)(0);
    blendModel.params[1] = (int)(0);
    blendModel.params[2] = (int)(16);
    blendModel.shift = 0;
    blendModel.offset = 0;
  }

  // calculate SAD
  // top template
  piPred0 = predBuf0.buf + iTempWidth;
  piPred1 = predBuf1.buf + iTempWidth;
  piRec = recBuf.buf - iTempHeight * recBuf.stride;
  Pel* piFinal = adBuf.buf + iTempWidth;

  int sad = 0;

  for (int y = 0; y < iTempHeight; y++)
  {
    for (int x = 0; x < width; x++)
    {
      int posX = x;
      int posY = y - iTempHeight;
      int iWeight = blendModel.compute(posX, posY);
      piFinal[x + y * adBuf.stride] = ((iOne - iWeight) * piPred0[x + y * predBuf0.stride] + iWeight * piPred1[x + y * predBuf1.stride] + offBlend) >> shiftBlend;
      sad += abs(piFinal[x + y * adBuf.stride] - piRec[x + y * recBuf.stride]);
    }
  }

  // left template
  piPred0 = predBuf0.buf + iTempHeight * predBuf0.stride;
  piPred1 = predBuf1.buf + iTempHeight * predBuf1.stride;
  piRec = recBuf.buf - iTempWidth;
  piFinal = adBuf.buf + iTempHeight * adBuf.stride;

  for (int y = 0; y < height; y++)
  {
    for (int x = 0; x < iTempWidth; x++)
    {
      int posX = x - iTempWidth;
      int posY = y;
      int iWeight = blendModel.compute(posX, posY);
      piFinal[x + y * adBuf.stride] = ((iOne - iWeight) * piPred0[x + y * predBuf0.stride] + iWeight * piPred1[x + y * predBuf1.stride] + offBlend) >> shiftBlend;
      sad += abs(piFinal[x + y * adBuf.stride] - piRec[x + y * recBuf.stride]);
    }
  }

  return sad;
}
#endif
#endif

#if JVET_AG0146_DIMD_ITMP_IBC 
int IntraPrediction::getBestNonAnglularMode(const CPelBuf& recoBuf, const CompArea& area, CodingUnit& cu, std::vector<Mv> BVs)
{
  cu.isBvDimd = 0;
  if (BVs.empty())
  {
    return 0;
  }
  int      channelBitDepth = cu.slice->getSPS()->getBitDepth(ChannelType::LUMA);
  SizeType uiWidth = cu.lwidth();
  SizeType uiHeight = cu.lheight();

  static Pel predLuma[(MAX_CU_SIZE + DIMD_MAX_TEMP_SIZE) * (MAX_CU_SIZE + DIMD_MAX_TEMP_SIZE)];
  memset(predLuma, 0, (MAX_CU_SIZE + DIMD_MAX_TEMP_SIZE) * (MAX_CU_SIZE + DIMD_MAX_TEMP_SIZE) * sizeof(Pel));
  Pel* piPred = predLuma;
  uint32_t uiPredStride = MAX_CU_SIZE + DIMD_MAX_TEMP_SIZE;

  int      iCurX = cu.lx();
  int      iCurY = cu.ly();
  int      iRefX = -1, iRefY = -1;
  uint32_t uiRefWidth = 0, uiRefHeight = 0;

  int iTempWidth = 4, iTempHeight = 4;
  if (uiWidth <= 8)
  {
    iTempWidth = 2;
  }
  if (uiHeight <= 8)
  {
    iTempHeight = 2;
  }

  TemplateType eTempType = CU::deriveTimdRefType(iCurX, iCurY, uiWidth, uiHeight, iTempWidth, iTempHeight, iRefX,
    iRefY, uiRefWidth, uiRefHeight);

  if (eTempType == TemplateType::LEFT_ABOVE_NEIGHBOR)
  {
    const CodingStructure& cs = *cu.cs;
    m_ipaParam.multiRefIndex = iTempWidth;
    Pel* piOrg = cs.picture->getRecoBuf(area).buf;
    ptrdiff_t  iOrgStride = cs.picture->getRecoBuf(area).stride;
    piOrg += (iRefY - iCurY) * iOrgStride + (iRefX - iCurX);
    DistParam distParamSad[2];   // above, left
    distParamSad[0].applyWeight = false;
    distParamSad[0].useMR = false;
    distParamSad[1].applyWeight = false;
    distParamSad[1].useMR = false;
    if (eTempType == TemplateType::LEFT_ABOVE_NEIGHBOR)
    {
      m_timdSatdCost->setTimdDistParam(distParamSad[0], piOrg + iTempWidth, piPred + iTempWidth, iOrgStride,
        uiPredStride, channelBitDepth, COMPONENT_Y, uiWidth, iTempHeight, 0, 1,
        true);   // Use HAD (SATD) cost
      m_timdSatdCost->setTimdDistParam(distParamSad[1], piOrg + iTempHeight * iOrgStride,
        piPred + iTempHeight * uiPredStride, iOrgStride, uiPredStride, channelBitDepth,
        COMPONENT_Y, iTempWidth, uiHeight, 0, 1, true);   // Use HAD (SATD) cost
    }
    else if (eTempType == TemplateType::LEFT_NEIGHBOR)
    {
      m_timdSatdCost->setTimdDistParam(distParamSad[1], piOrg, piPred, iOrgStride, uiPredStride, channelBitDepth,
        COMPONENT_Y, iTempWidth, uiHeight, 0, 1, true);
    }
    else if (eTempType == TemplateType::ABOVE_NEIGHBOR)
    {
      m_timdSatdCost->setTimdDistParam(distParamSad[0], piOrg, piPred, iOrgStride, uiPredStride, channelBitDepth,
        COMPONENT_Y, uiWidth, iTempHeight, 0, 1, true);
    }
    initTimdIntraPatternLuma(cu, area, eTempType != TemplateType::ABOVE_NEIGHBOR ? iTempWidth : 0,
      eTempType != TemplateType::LEFT_NEIGHBOR ? iTempHeight : 0, uiRefWidth, uiRefHeight);


    bool     includedMode[EXT_VDIA_IDX + 1];
    memset(includedMode, false, (EXT_VDIA_IDX + 1) * sizeof(bool));
    auto& pu = *cu.firstPU;
    uint32_t uiRealW = uiRefWidth + (eTempType == TemplateType::LEFT_NEIGHBOR ? iTempWidth : 0);
    uint32_t uiRealH = uiRefHeight + (eTempType == TemplateType::ABOVE_NEIGHBOR ? iTempHeight : 0);

    uint64_t uiBestCost = MAX_UINT64;
    int      iBestMode = PLANAR_IDX;


    const int maxModes = (int)BVs.size() + 1;

    for (int i = 0; i < maxModes; i++)
    {
      uint64_t uiCost = 0;
      uint64_t tmpCost0 = 0;
      uint64_t tmpCost1 = 0;

      if (i == 0)
      {
        initPredTimdIntraParams(pu, area, i);
        predTimdIntraAng(COMPONENT_Y, pu, i, piPred, uiPredStride, uiRealW, uiRealH, eTempType,
          (eTempType == TemplateType::ABOVE_NEIGHBOR) ? 0 : iTempWidth, (eTempType == TemplateType::LEFT_NEIGHBOR) ? 0 : iTempHeight);
      }
      else
      {
        predTimdIbcItmp(COMPONENT_Y, pu, BVs[i - 1], piPred, uiPredStride, uiRealW, uiRealH, eTempType,
          (eTempType == TemplateType::ABOVE_NEIGHBOR) ? 0 : iTempWidth, (eTempType == TemplateType::LEFT_NEIGHBOR) ? 0 : iTempHeight, piOrg, iOrgStride);
      }

      tmpCost0 = distParamSad[0].distFunc(distParamSad[0]);
      tmpCost1 = distParamSad[1].distFunc(distParamSad[1]);



      uiCost = tmpCost0 + tmpCost1;
      if (uiCost < uiBestCost)
      {
        uiBestCost = uiCost;
        iBestMode = i;
      }
    }
    if (iBestMode > 0)
    {
      cu.isBvDimd = 1;
      cu.bvDimd = BVs[iBestMode - 1];
    }
    else
    {
      cu.isBvDimd = 0;
    }
  }
  return 0;
}
#endif

#if JVET_AD0120_LBCCP
bool isPosAvailable(const CodingUnit &cu, const ChannelType &chType, const Position &refPos)
{
  const CodingStructure& cs = *cu.cs;

  if (!cs.isDecomp(refPos, chType))
  {
    return false;
  }

  return (cs.getCURestricted(refPos, cu, chType) != NULL);
}
#endif

bool isAboveLeftAvailable(const CodingUnit &cu, const ChannelType &chType, const Position &posLT)
{
  const CodingStructure& cs = *cu.cs;
  const Position refPos = posLT.offset(-1, -1);

  if (!cs.isDecomp(refPos, chType))
  {
    return false;
  }

  return (cs.getCURestricted(refPos, cu, chType) != nullptr);
}

int isAboveAvailable(const CodingUnit &cu, const ChannelType &chType, const Position &posLT,
                     const uint32_t numUnitsInPu, const uint32_t unitWidth, bool *validFlags)
{
  const CodingStructure& cs = *cu.cs;

  int       numIntra   = 0;
  const int maxDx      = numUnitsInPu * unitWidth;

  for (int dx = 0; dx < maxDx; dx += unitWidth)
  {
    const Position refPos = posLT.offset(dx, -1);

    if (!cs.isDecomp(refPos, chType))
    {
      break;
    }

    const bool valid = (cs.getCURestricted(refPos, cu, chType) != nullptr);
    numIntra += valid ? 1 : 0;
    *validFlags = valid;

    validFlags++;
  }

  return numIntra;
}

#if INTRA_OBMC
int isAboveAvailableOBMC(const CodingUnit &cu, const ChannelType &chType, const Position &posLT, const uint32_t uiNumUnitsInPU, const uint32_t unitWidth, bool *bValidFlags, const int obmcNeighState)
{
  if (obmcNeighState == INTRA_OBMC_ONLY_LEFT_AVAIL)
  {
    return 0;
  }

  const CodingStructure& cs = *cu.cs;

  bool *    validFlags = bValidFlags;
  int       numIntra = 0;
  const int maxDx = uiNumUnitsInPU * unitWidth;

  for (int dx = 0; dx < maxDx; dx += unitWidth)
  {
    const Position refPos = posLT.offset(dx, -1);

    if (!cs.isDecomp(refPos, chType))
    {
      break;
    }

    const bool valid = (cs.getCURestricted(refPos, cu, chType) != NULL);
    numIntra += valid ? 1 : 0;
    *validFlags = valid;

    validFlags++;
  }

  return numIntra;
}

int isLeftAvailableOBMC(const CodingUnit &cu, const ChannelType &chType, const Position &posLT, const uint32_t uiNumUnitsInPU, const uint32_t unitHeight, bool *bValidFlags, const int obmcNeighState)
{
  if (obmcNeighState == INTRA_OBMC_ONLY_ABOVE_AVAIL)
  {
    return 0;
  }

  const CodingStructure& cs = *cu.cs;

  bool *    validFlags = bValidFlags;
  int       numIntra = 0;
  const int maxDy = uiNumUnitsInPU * unitHeight;

  for (int dy = 0; dy < maxDy; dy += unitHeight)
  {
    const Position refPos = posLT.offset(-1, dy);

    if (!cs.isDecomp(refPos, chType))
    {
      break;
    }

    const bool valid = (cs.getCURestricted(refPos, cu, chType) != NULL);
    numIntra += valid ? 1 : 0;
    *validFlags = valid;

    validFlags--;
  }

  return numIntra;
}

int isAboveRightAvailableOBMC(const CodingUnit &cu, const ChannelType &chType, const Position &posRT, const uint32_t uiNumUnitsInPU, const uint32_t unitWidth, bool *bValidFlags, const int obmcNeighState)
{
  if (obmcNeighState == INTRA_OBMC_ONLY_LEFT_AVAIL)
  {
    return 0;
  }

  const CodingStructure& cs = *cu.cs;

  bool *    validFlags = bValidFlags;
  int       numIntra = 0;
  const int maxDx = uiNumUnitsInPU * unitWidth;

  for (int dx = 0; dx < maxDx; dx += unitWidth)
  {
    const Position refPos = posRT.offset(unitWidth + dx, -1);

    if (!cs.isDecomp(refPos, chType))
    {
      break;
    }

    const bool valid = (cs.getCURestricted(refPos, cu, chType) != NULL);
    numIntra += valid ? 1 : 0;
    *validFlags = valid;

    validFlags++;
  }

  return numIntra;
}

int isBelowLeftAvailableOBMC(const CodingUnit &cu, const ChannelType &chType, const Position &posLB, const uint32_t uiNumUnitsInPU, const uint32_t unitHeight, bool *bValidFlags, const int obmcNeighState)
{
  if (obmcNeighState == INTRA_OBMC_ONLY_ABOVE_AVAIL)
  {
    return 0;
  }

  const CodingStructure& cs = *cu.cs;

  bool *    validFlags = bValidFlags;
  int       numIntra = 0;
  const int maxDy = uiNumUnitsInPU * unitHeight;

  for (int dy = 0; dy < maxDy; dy += unitHeight)
  {
    const Position refPos = posLB.offset(-1, unitHeight + dy);

    if (!cs.isDecomp(refPos, chType))
    {
      break;
    }

    const bool valid = (cs.getCURestricted(refPos, cu, chType) != NULL);
    numIntra += valid ? 1 : 0;
    *validFlags = valid;

    validFlags--;
  }

  return numIntra;
}
#endif

#if JVET_AA0126_GLM
Pel IntraPrediction::xGlmGetLumaVal(const int s[6], const int c[6], const int glmIdx, const Pel val) const
{
  Pel grad = c[0] * s[0] + c[1] * s[1] + c[2] * s[2]
    + c[3] * s[3] + c[4] * s[4] + c[5] * s[5];
  return grad;
}

void IntraPrediction::xGetLumaRecPixelsGlmAll(const PredictionUnit &pu, CompArea chromaArea)
{
  const CPelBuf recoLuma = pu.cs->picture->getRecoBuf(COMPONENT_Y);
  const int  maxPosPicX = pu.cs->picture->chromaSize().width - 1;
  const int  maxPosPicY = pu.cs->picture->chromaSize().height - 1;

  xGlmCalcRefArea(pu, chromaArea); // Find the reference area

  int areaWidth, areaHeight, refSizeX, refSizeY, refPosPicX, refPosPicY;

  PelBuf refGrad[NUM_GLM_IDC];
  for (int i = 0; i < NUM_GLM_IDC; i++)
  {
    refGrad[i] = xGlmGetGradRefBuf(pu, chromaArea, areaWidth, areaHeight, refSizeX, refSizeY, refPosPicX, refPosPicY, i);
  }

  int puBorderX = refSizeX + chromaArea.width;
  int puBorderY = refSizeY + chromaArea.height;

  // Generate down-sampled luma and luma gradients
  for (int y = 0; y < areaHeight; y++)
  {
    for (int x = 0; x < areaWidth; x++)
    {
      if ((x >= puBorderX && y >= refSizeY) || (y >= puBorderY && x >= refSizeX))
      {
        continue;
      }

      int chromaPosPicX = refPosPicX + x;
      int chromaPosPicY = refPosPicY + y;

      chromaPosPicX = chromaPosPicX < 0 ? 0 : chromaPosPicX > maxPosPicX ? maxPosPicX : chromaPosPicX;
      chromaPosPicY = chromaPosPicY < 0 ? 0 : chromaPosPicY > maxPosPicY ? maxPosPicY : chromaPosPicY;

      for (int i = 0; i < NUM_GLM_IDC; i++)
      {
        refGrad[i].at(x, y) = xGlmGetGradVal(pu, i, recoLuma, chromaPosPicX, chromaPosPicY);
      }
    }
  }
  int c[6] = { 0 };

  int iDstStride = 2 * MAX_CU_SIZE + 1;
  Pel* pDst0[NUM_GLM_IDC];

  for (int k = 0; k < NUM_GLM_IDC; k++)
  {
    pDst0[k] = m_glmTemp[k] + iDstStride + 1;
  }

  //assert 420 chroma subsampling
  CompArea lumaArea = CompArea(COMPONENT_Y, pu.chromaFormat, chromaArea.lumaPos(), recalcSize(pu.chromaFormat, ChannelType::CHROMA, ChannelType::LUMA, chromaArea.size()));//needed for correct pos/size (4x4 Tus)

  CHECK(lumaArea.width == chromaArea.width && ChromaFormat::_444 != pu.chromaFormat, "");
  CHECK(lumaArea.height == chromaArea.height && ChromaFormat::_444 != pu.chromaFormat && ChromaFormat::_422 != pu.chromaFormat, "");

  const SizeType uiCWidth = chromaArea.width;
  const SizeType uiCHeight = chromaArea.height;

  const CPelBuf Src = pu.cs->picture->getRecoBuf(lumaArea);
  Pel const* pRecSrc0 = Src.bufAt(0, 0);
  const ptrdiff_t iRecStride = Src.stride;
  int logSubWidthC = getChannelTypeScaleX(ChannelType::CHROMA, pu.chromaFormat);
  int logSubHeightC = getChannelTypeScaleY(ChannelType::CHROMA, pu.chromaFormat);

  ptrdiff_t iRecStride2 = iRecStride << logSubHeightC;

  const CodingUnit& lumaCU = isChroma(pu.chType) ? *pu.cs->picture->cs->getCU(lumaArea.pos(), ChannelType::LUMA) : *pu.cu;
  const CodingUnit&     cu = *pu.cu;

  const CompArea& area = isChroma(pu.chType) ? chromaArea : lumaArea;

  const uint32_t uiTuWidth = area.width;
  const uint32_t uiTuHeight = area.height;

  int iBaseUnitSize = (1 << MIN_CU_LOG2);

  const int  iUnitWidth = iBaseUnitSize >> getComponentScaleX(area.compID, area.chromaFormat);
  const int  iUnitHeight = iBaseUnitSize >> getComponentScaleY(area.compID, area.chromaFormat);

  const int  iTUWidthInUnits = uiTuWidth / iUnitWidth;
  const int  iTUHeightInUnits = uiTuHeight / iUnitHeight;
  const int  iAboveUnits = iTUWidthInUnits;
  const int  iLeftUnits = iTUHeightInUnits;
  const int  chromaUnitWidth = iBaseUnitSize >> getComponentScaleX(COMPONENT_Cb, area.chromaFormat);
  const int  chromaUnitHeight = iBaseUnitSize >> getComponentScaleY(COMPONENT_Cb, area.chromaFormat);
  const int  topTemplateSampNum = 2 * uiCWidth; // for MDLM, the number of template samples is 2W or 2H.
  const int  leftTemplateSampNum = 2 * uiCHeight;

  CHECK(m_topRefLength < topTemplateSampNum, "Wrong top template length");
  CHECK(m_leftRefLength < leftTemplateSampNum, "Wrong left template length");

  const int  totalAboveUnits = (topTemplateSampNum + (chromaUnitWidth - 1)) / chromaUnitWidth;
  const int  totalLeftUnits = (leftTemplateSampNum + (chromaUnitHeight - 1)) / chromaUnitHeight;
  const int  totalUnits = totalLeftUnits + totalAboveUnits + 1;
  const int  aboveRightUnits = totalAboveUnits - iAboveUnits;
  const int  leftBelowUnits = totalLeftUnits - iLeftUnits;

  int avaiAboveRightUnits = 0;
  int avaiLeftBelowUnits = 0;
  bool  bNeighborFlags[4 * MAX_NUM_PART_IDXS_IN_CTU_WIDTH + 1];
  memset(bNeighborFlags, 0, totalUnits);
  bool aboveIsAvailable, leftIsAvailable;

  int availlableUnit = isLeftAvailable(isChroma(pu.chType) ? cu : lumaCU, toChannelType(area.compID), area.pos(),
    iLeftUnits, iUnitHeight, (bNeighborFlags + iLeftUnits + leftBelowUnits - 1));

  leftIsAvailable = availlableUnit == iTUHeightInUnits;

  availlableUnit = isAboveAvailable(isChroma(pu.chType) ? cu : lumaCU, toChannelType(area.compID), area.pos(),
    iAboveUnits, iUnitWidth, (bNeighborFlags + iLeftUnits + leftBelowUnits + 1));

  aboveIsAvailable = availlableUnit == iTUWidthInUnits;

  if (leftIsAvailable)   // if left is not available, then the below left is not available
  {
    avaiLeftBelowUnits = isBelowLeftAvailable(isChroma(pu.chType) ? cu : lumaCU, toChannelType(area.compID), area.bottomLeftComp(area.compID), leftBelowUnits, iUnitHeight, (bNeighborFlags + leftBelowUnits - 1));
  }

  if (aboveIsAvailable)   // if above is not available, then  the above right is not available.
  {
    avaiAboveRightUnits = isAboveRightAvailable(isChroma(pu.chType) ? cu : lumaCU, toChannelType(area.compID), area.topRightComp(area.compID), aboveRightUnits, iUnitWidth, (bNeighborFlags + iLeftUnits + leftBelowUnits + iAboveUnits + 1));
  }

  Pel*       pDst[NUM_GLM_IDC];
  Pel const* piSrc = nullptr;

  if (aboveIsAvailable)
  {
    for (int k = 0; k < NUM_GLM_IDC; k++)
    {
      pDst[k] = pDst0[k] - iDstStride;
    }

    int addedAboveRight = avaiAboveRightUnits * chromaUnitWidth;

    for (int i = 0; i < uiCWidth + addedAboveRight; i++)
    {
      const int l = (i == 0 && !leftIsAvailable) ? 0 : 1;
      {
        piSrc = pRecSrc0 - iRecStride2;
        int s[6] = { piSrc[2 * i - l], piSrc[2 * i], piSrc[2 * i + 1],
                     piSrc[2 * i + iRecStride - l], piSrc[2 * i + iRecStride], piSrc[2 * i + iRecStride + 1] };
        int val = (1 * s[0] + 2 * s[1] + 1 * s[2]
          + 1 * s[3] + 2 * s[4] + 1 * s[5] + 4) >> 3;
        pDst[0][i] = val;

        for (int k = 1; k < NUM_GLM_IDC; k++)
        {
          int p = k - 1;
          c[0] = g_glmPattern[p][0], c[1] = g_glmPattern[p][1], c[2] = g_glmPattern[p][2];
          c[3] = g_glmPattern[p][3], c[4] = g_glmPattern[p][4], c[5] = g_glmPattern[p][5];
          int grad = c[0] * s[0] + c[1] * s[1] + c[2] * s[2]
            + c[3] * s[3] + c[4] * s[4] + c[5] * s[5];
          pDst[k][i] = grad;
        }
      }
    }
  }

  if (leftIsAvailable)
  {
    for (int k = 0; k < NUM_GLM_IDC; k++)
    {
      pDst[k] = pDst0[k] - 1;
    }
    piSrc = pRecSrc0 - 1 - logSubWidthC;

    int addedLeftBelow = avaiLeftBelowUnits * chromaUnitHeight;

    for (int j = 0; j < uiCHeight + addedLeftBelow; j++)
    {
      {
        int s[6] = { piSrc[-1], piSrc[0], piSrc[1],
                     piSrc[iRecStride - 1], piSrc[iRecStride], piSrc[iRecStride + 1] };
        int val = (1 * s[0] + 2 * s[1] + 1 * s[2]
          + 1 * s[3] + 2 * s[4] + 1 * s[5] + 4) >> 3;
        pDst[0][0] = val;

        for (int k = 1; k < NUM_GLM_IDC; k++)
        {
          int p = k - 1;
          c[0] = g_glmPattern[p][0], c[1] = g_glmPattern[p][1], c[2] = g_glmPattern[p][2];
          c[3] = g_glmPattern[p][3], c[4] = g_glmPattern[p][4], c[5] = g_glmPattern[p][5];
          int grad = c[0] * s[0] + c[1] * s[1] + c[2] * s[2]
            + c[3] * s[3] + c[4] * s[4] + c[5] * s[5];
          pDst[k][0] = grad;
        }
      }

      piSrc += iRecStride2;
      for (int k = 0; k < NUM_GLM_IDC; k++)
      {
        pDst[k] += iDstStride;
      }
    }
  }

  // inner part from reconstructed picture buffer
  for (int j = 0; j < uiCHeight; j++)
  {
    for (int i = 0; i < uiCWidth; i++)
    {
      const int l = (i == 0 && !leftIsAvailable) ? 0 : 1;
      {
        int s[6] = { pRecSrc0[2 * i - l], pRecSrc0[2 * i], pRecSrc0[2 * i + 1],
                     pRecSrc0[2 * i + iRecStride - l], pRecSrc0[2 * i + iRecStride], pRecSrc0[2 * i + iRecStride + 1] };
        int val = (1 * s[0] + 2 * s[1] + 1 * s[2]
          + 1 * s[3] + 2 * s[4] + 1 * s[5] + 4) >> 3;
        pDst0[0][i] = val;

        for (int k = 1; k < NUM_GLM_IDC; k++)
        {
          int p = k - 1;
          c[0] = g_glmPattern[p][0], c[1] = g_glmPattern[p][1], c[2] = g_glmPattern[p][2];
          c[3] = g_glmPattern[p][3], c[4] = g_glmPattern[p][4], c[5] = g_glmPattern[p][5];
          int grad = c[0] * s[0] + c[1] * s[1] + c[2] * s[2]
            + c[3] * s[3] + c[4] * s[4] + c[5] * s[5];
          pDst0[k][i] = grad;
        }
      }
    }

    for (int k = 0; k < NUM_GLM_IDC; k++)
    {
      pDst0[k] += iDstStride;
    }
    pRecSrc0 += iRecStride2;
  }
}
#endif

int isLeftAvailable(const CodingUnit &cu, const ChannelType &chType, const Position &posLT, const uint32_t numUnitsInPu,
                    const uint32_t unitHeight, bool *validFlags)
{
  const CodingStructure& cs = *cu.cs;

  int       numIntra = 0;
  const int maxDy    = numUnitsInPu * unitHeight;

  for (int dy = 0; dy < maxDy; dy += unitHeight)
  {
    const Position refPos = posLT.offset(-1, dy);

    if (!cs.isDecomp(refPos, chType))
    {
      break;
    }

    const bool valid = (cs.getCURestricted(refPos, cu, chType) != nullptr);
    numIntra += valid ? 1 : 0;
    *validFlags = valid;

    validFlags--;
  }

  return numIntra;
}

int isAboveRightAvailable(const CodingUnit &cu, const ChannelType &chType, const Position &posRT,
                          const uint32_t numUnitsInPu, const uint32_t unitWidth, bool *validFlags)
{
  const CodingStructure& cs = *cu.cs;

  int       numIntra = 0;
  const int maxDx    = numUnitsInPu * unitWidth;

  for (int dx = 0; dx < maxDx; dx += unitWidth)
  {
    const Position refPos = posRT.offset(unitWidth + dx, -1);

    if (!cs.isDecomp(refPos, chType))
    {
      break;
    }

    const bool valid = (cs.getCURestricted(refPos, cu, chType) != nullptr);
    numIntra += valid ? 1 : 0;
    *validFlags = valid;

    validFlags++;
  }

  return numIntra;
}

int isBelowLeftAvailable(const CodingUnit &cu, const ChannelType &chType, const Position &posLB,
                         const uint32_t numUnitsInPu, const uint32_t unitHeight, bool *validFlags)
{
  const CodingStructure& cs = *cu.cs;

  int       numIntra = 0;
  const int maxDy    = numUnitsInPu * unitHeight;

  for (int dy = 0; dy < maxDy; dy += unitHeight)
  {
    const Position refPos = posLB.offset(-1, unitHeight + dy);

    if (!cs.isDecomp(refPos, chType))
    {
      break;
    }

    const bool valid = (cs.getCURestricted(refPos, cu, chType) != nullptr);
    numIntra += valid ? 1 : 0;
    *validFlags = valid;

    validFlags--;
  }

  return numIntra;
}

// LumaRecPixels
void IntraPrediction::xGetLumaRecPixels(const PredictionUnit &pu, CompArea chromaArea)
{
#if INTRA_CHROMA_CCCM || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  if ( pu.cccmFlag )
  {
    if( pu.cccmNoSubFlag )
    {
      xCccmCreateLumaNoSubRef( pu, chromaArea );
      return;
    }
    xCccmCreateLumaRef(pu, chromaArea);
    return;
  }
#endif

#if JVET_AA0126_GLM
  if (pu.glmIdc > NUM_GLM_PATTERN)
  {
    xGlmCreateGradRef(pu, chromaArea);
    return;
  }
  int glmIdc = pu.glmIdc;
  int c[6] = { 0 };
  CHECK(glmIdc < 0 || glmIdc >= NUM_GLM_IDC, "glmIdc out of range");

  if (glmIdc != 0)
  {
    int glmIdx = glmIdc - 1;
    int p = glmIdx >= NUM_GLM_PATTERN ? glmIdx - NUM_GLM_PATTERN : glmIdx;
    CHECK(p < 0 || p >= NUM_GLM_PATTERN, "glmPattern out of range");
    c[0] = g_glmPattern[p][0], c[1] = g_glmPattern[p][1], c[2] = g_glmPattern[p][2];
    c[3] = g_glmPattern[p][3], c[4] = g_glmPattern[p][4], c[5] = g_glmPattern[p][5];
  }
#endif

  int  dstStride = 0;
  Pel *pDst0     = nullptr;

  const int curChromaMode = pu.intraDir[ChannelType::CHROMA];
#if JVET_AA0126_GLM
  if (pu.glmIdc)
  {
    dstStride = 2 * MAX_CU_SIZE + 1;
    Pel* glmTemp = m_glmTemp[glmIdc];
    pDst0 = glmTemp + dstStride + 1;
  }
  else
  {
#endif
#if MMLM
    if ((curChromaMode == MDLM_L_IDX) || (curChromaMode == MDLM_T_IDX) || (curChromaMode == MMLM_L_IDX) || (curChromaMode == MMLM_T_IDX))
#else
    if ((curChromaMode == MDLM_L_IDX) || (curChromaMode == MDLM_T_IDX))
#endif
    {
      dstStride = 2 * MAX_CU_SIZE + 1;
      pDst0 = m_pMdlmTemp + dstStride + 1;
    }
    else
    {
      dstStride = MAX_CU_SIZE + 1;
      pDst0 = m_piTemp + dstStride + 1;   // MMLM_SAMPLE_NEIGHBOR_LINES;
    }
#if JVET_AA0126_GLM
  }
#endif
  //assert 420 chroma subsampling
  CompArea lumaArea = CompArea(COMPONENT_Y, pu.chromaFormat, chromaArea.lumaPos(),
                               recalcSize(pu.chromaFormat, ChannelType::CHROMA, ChannelType::LUMA,
                                          chromaArea.size()));   // needed for correct pos/size (4x4 Tus)

  CHECK(lumaArea.width == chromaArea.width && ChromaFormat::_444 != pu.chromaFormat, "");
  CHECK(lumaArea.height == chromaArea.height && ChromaFormat::_444 != pu.chromaFormat
          && ChromaFormat::_422 != pu.chromaFormat,
        "");

  const SizeType chromaWidth  = chromaArea.width;
  const SizeType chromaHeight = chromaArea.height;

  const CPelBuf srcBuf    = pu.cs->picture->getRecoBuf(lumaArea);
  Pel const *   pRecSrc0  = srcBuf.bufAt(0, 0);
  ptrdiff_t     recStride = srcBuf.stride;

  int logSubWidthC  = getChannelTypeScaleX(ChannelType::CHROMA, pu.chromaFormat);
  int logSubHeightC = getChannelTypeScaleY(ChannelType::CHROMA, pu.chromaFormat);

  const ptrdiff_t recStride2 = recStride << logSubHeightC;

  const CodingUnit &lumaCU =
    isChroma(pu.chType) ? *pu.cs->picture->cs->getCU(lumaArea.pos(), ChannelType::LUMA) : *pu.cu;
  const CodingUnit&     cu = *pu.cu;

  const CompArea& area = isChroma( pu.chType ) ? chromaArea : lumaArea;

  const uint32_t tuWidth  = area.width;
  const uint32_t tuHeight = area.height;

  const int baseUnitSize = 1 << MIN_CU_LOG2;

  const int unitWidth  = baseUnitSize >> getComponentScaleX(area.compID, area.chromaFormat);
  const int unitHeight = baseUnitSize >> getComponentScaleY(area.compID, area.chromaFormat);

  const int tuWidthInUnits      = tuWidth / unitWidth;
  const int tuHeightInUnits     = tuHeight / unitHeight;
  const int aboveUnits          = tuWidthInUnits;
  const int leftUnits           = tuHeightInUnits;
  const int chromaUnitWidth     = baseUnitSize >> getComponentScaleX(COMPONENT_Cb, area.chromaFormat);
  const int chromaUnitHeight    = baseUnitSize >> getComponentScaleY(COMPONENT_Cb, area.chromaFormat);
  const int topTemplateSampNum  = 2 * chromaWidth;   // for MDLM, the number of template samples is 2W or 2H.
  const int leftTemplateSampNum = 2 * chromaHeight;
  assert(m_topRefLength >= topTemplateSampNum);
  assert(m_leftRefLength >= leftTemplateSampNum);

  const int totalAboveUnits = (topTemplateSampNum + (chromaUnitWidth - 1)) / chromaUnitWidth;
  const int totalLeftUnits  = (leftTemplateSampNum + (chromaUnitHeight - 1)) / chromaUnitHeight;
  const int totalUnits      = totalLeftUnits + totalAboveUnits + 1;
  const int aboveRightUnits = totalAboveUnits - aboveUnits;
  const int leftBelowUnits  = totalLeftUnits - leftUnits;

  int avaiAboveRightUnits = 0;
  int avaiLeftBelowUnits = 0;
  bool neighborFlags[4 * MAX_NUM_PART_IDXS_IN_CTU_WIDTH + 1];
  std::fill_n(neighborFlags, totalUnits, false);
  bool aboveIsAvailable, leftIsAvailable;

  int availableUnit = isLeftAvailable(isChroma(pu.chType) ? cu : lumaCU, toChannelType(area.compID), area.pos(),
                                      leftUnits, unitHeight, (neighborFlags + leftUnits + leftBelowUnits - 1));

  leftIsAvailable = availableUnit == tuHeightInUnits;

  availableUnit = isAboveAvailable(isChroma(pu.chType) ? cu : lumaCU, toChannelType(area.compID), area.pos(),
                                   aboveUnits, unitWidth, (neighborFlags + leftUnits + leftBelowUnits + 1));

  aboveIsAvailable = availableUnit == tuWidthInUnits;

  if (leftIsAvailable)   // if left is not available, then the below left is not available
  {
    avaiLeftBelowUnits = isBelowLeftAvailable(isChroma(pu.chType) ? cu : lumaCU, toChannelType(area.compID),
                                              area.bottomLeftComp(area.compID), leftBelowUnits, unitHeight,
                                              (neighborFlags + leftBelowUnits - 1));
  }

  if (aboveIsAvailable)   // if above is not available, then  the above right is not available.
  {
    avaiAboveRightUnits = isAboveRightAvailable(isChroma(pu.chType) ? cu : lumaCU, toChannelType(area.compID),
                                                area.topRightComp(area.compID), aboveRightUnits, unitWidth,
                                                (neighborFlags + leftUnits + leftBelowUnits + aboveUnits + 1));
  }

  Pel*       pDst  = nullptr;
  Pel const *src   = nullptr;

  bool isFirstRowOfCtu = (lumaArea.y & ((pu.cs->sps)->getCTUSize() - 1)) == 0;

  if (aboveIsAvailable)
  {
    pDst = pDst0 - dstStride;

    int addedAboveRight = 0;
#if MMLM
    if ((curChromaMode == MDLM_L_IDX) || (curChromaMode == MDLM_T_IDX) || (curChromaMode == MMLM_L_IDX) || (curChromaMode == MMLM_T_IDX))
#else
    if (curChromaMode == MDLM_L_IDX || curChromaMode == MDLM_T_IDX)
#endif
    {
      addedAboveRight = avaiAboveRightUnits*chromaUnitWidth;
    }
    for (int i = 0; i < chromaWidth + addedAboveRight; i++)
    {
      const bool leftPadding = i == 0 && !leftIsAvailable;
      if (pu.chromaFormat == ChromaFormat::_444)
      {
        src     = pRecSrc0 - recStride;
        pDst[i] = src[i];
      }
      else if (isFirstRowOfCtu)
      {
        src     = pRecSrc0 - recStride;
        pDst[i] = (src[2 * i] * 2 + src[2 * i - (leftPadding ? 0 : 1)] + src[2 * i + 1] + 2) >> 2;
      }
      else if (pu.chromaFormat == ChromaFormat::_422)
      {
        src = pRecSrc0 - recStride2;

        int s = 2;
        s += src[2 * i] * 2;
        s += src[2 * i - (leftPadding ? 0 : 1)];
        s += src[2 * i + 1];
        pDst[i] = s >> 2;
      }
      else if (pu.cs->sps->getCclmCollocatedChromaFlag())
      {
        src = pRecSrc0 - recStride2;

        int s = 4;
        s += src[2 * i - recStride];
        s += src[2 * i] * 4;
        s += src[2 * i - (leftPadding ? 0 : 1)];
        s += src[2 * i + 1];
        s += src[2 * i + recStride];
        pDst[i] = s >> 3;
      }
      else
      {
        src   = pRecSrc0 - recStride2;
        int s = 4;
        s += src[2 * i] * 2;
        s += src[2 * i + 1];
        s += src[2 * i - (leftPadding ? 0 : 1)];
        s += src[2 * i + recStride] * 2;
        s += src[2 * i + 1 + recStride];
        s += src[2 * i + recStride - (leftPadding ? 0 : 1)];
        pDst[i] = s >> 3;
      }
#if JVET_AA0126_GLM
      if (glmIdc != 0)
      {
        src = pRecSrc0 - recStride2;
        int l = leftPadding ? 0 : 1;
        int s[6] = { src[2 * i - l], src[2 * i], src[2 * i + 1],
                     src[2 * i + recStride - l], src[2 * i + recStride], src[2 * i + recStride + 1] };
        pDst[i] = xGlmGetLumaVal(s, c, glmIdc - 1, pDst[i]);
      }
#endif
    }
  }

  if (leftIsAvailable)
  {
    pDst  = pDst0    - 1;
    src   = pRecSrc0 - 1 - logSubWidthC;

    int addedLeftBelow = 0;
#if MMLM
    if ((curChromaMode == MDLM_L_IDX) || (curChromaMode == MDLM_T_IDX) || (curChromaMode == MMLM_L_IDX) || (curChromaMode == MMLM_T_IDX))
#else
    if ((curChromaMode == MDLM_L_IDX) || (curChromaMode == MDLM_T_IDX))
#endif
    {
      addedLeftBelow = avaiLeftBelowUnits*chromaUnitHeight;
    }

    for (int j = 0; j < chromaHeight + addedLeftBelow; j++)
    {
      if (pu.chromaFormat == ChromaFormat::_444)
      {
        pDst[0] = src[0];
      }
      else if (pu.chromaFormat == ChromaFormat::_422)
      {
        int s = 2;
        s += src[0] * 2;
        s += src[-1];
        s += src[1];
        pDst[0] = s >> 2;
      }
      else if (pu.cs->sps->getCclmCollocatedChromaFlag())
      {
        const bool abovePadding = j == 0 && !aboveIsAvailable;

        int s = 4;
        s += src[-(abovePadding ? 0 : recStride)];
        s += src[0] * 4;
        s += src[-1];
        s += src[1];
        s += src[recStride];
        pDst[0] = s >> 3;
      }
      else
      {
        int s = 4;
        s += src[0] * 2;
        s += src[1];
        s += src[-1];
        s += src[recStride] * 2;
        s += src[recStride + 1];
        s += src[recStride - 1];
        pDst[0] = s >> 3;
      }
#if JVET_AA0126_GLM
      if (glmIdc != 0)
      {
        int s[6] = { src[-1], src[0], src[1],
                     src[recStride - 1], src[recStride], src[recStride + 1] };
        pDst[0] = xGlmGetLumaVal(s, c, glmIdc - 1, pDst[0]);
      }
#endif
      src += recStride2;
      pDst += dstStride;
    }
  }

  // inner part from reconstructed picture buffer
  for (int j = 0; j < chromaHeight; j++)
  {
    for (int i = 0; i < chromaWidth; i++)
    {
      if (pu.chromaFormat == ChromaFormat::_444)
      {
        pDst0[i] = pRecSrc0[i];
      }
      else if (pu.chromaFormat == ChromaFormat::_422)
      {
        const bool leftPadding  = i == 0 && !leftIsAvailable;

        int s = 2;
        s += pRecSrc0[2 * i] * 2;
        s += pRecSrc0[2 * i - (leftPadding ? 0 : 1)];
        s += pRecSrc0[2 * i + 1];
        pDst0[i] = s >> 2;
      }
      else if (pu.cs->sps->getCclmCollocatedChromaFlag())
      {
        const bool leftPadding  = i == 0 && !leftIsAvailable;
        const bool abovePadding = j == 0 && !aboveIsAvailable;

        int s = 4;
        s += pRecSrc0[2 * i - (abovePadding ? 0 : recStride)];
        s += pRecSrc0[2 * i] * 4;
        s += pRecSrc0[2 * i - (leftPadding ? 0 : 1)];
        s += pRecSrc0[2 * i + 1];
        s += pRecSrc0[2 * i + recStride];
        pDst0[i] = s >> 3;
      }
      else
      {
        CHECK(pu.chromaFormat != ChromaFormat::_420, "Chroma format must be 4:2:0 for vertical filtering");
        const bool leftPadding = i == 0 && !leftIsAvailable;

        int s = 4;
        s += pRecSrc0[2 * i] * 2;
        s += pRecSrc0[2 * i + 1];
        s += pRecSrc0[2 * i - (leftPadding ? 0 : 1)];
        s += pRecSrc0[2 * i + recStride] * 2;
        s += pRecSrc0[2 * i + 1 + recStride];
        s += pRecSrc0[2 * i + recStride - (leftPadding ? 0 : 1)];
        pDst0[i] = s >> 3;
      }
#if JVET_AA0126_GLM
      if (glmIdc != 0)
      {
        const bool leftPadding = i == 0 && !leftIsAvailable;
        int l = leftPadding ? 0 : 1;
        int s[6] = { pRecSrc0[2 * i - l], pRecSrc0[2 * i], pRecSrc0[2 * i + 1],
                     pRecSrc0[2 * i + recStride - l], pRecSrc0[2 * i + recStride], pRecSrc0[2 * i + recStride + 1] };
        pDst0[i] = xGlmGetLumaVal(s, c, glmIdc - 1, pDst0[i]);
      }
#endif
    }

    pDst0 += dstStride;
    pRecSrc0 += recStride2;
  }
}

#if !LMS_LINEAR_MODEL
void IntraPrediction::xGetLMParameters(const PredictionUnit &pu, const ComponentID compID, const CompArea &chromaArea,
#if MMLM
  int &a, int &b, int &shift,
  int &a2, int &b2, int &shift2, int &yThres
#else
                                       int &a, int &b, int &shift
#endif
  )
{
  CHECK(compID == COMPONENT_Y, "");

  const SizeType cWidth  = chromaArea.width;
  const SizeType cHeight = chromaArea.height;

  const Position posLT = chromaArea;

  CodingStructure & cs = *(pu.cs);
  const CodingUnit &cu = *(pu.cu);

  const SPS &        sps           = *cs.sps;
  const uint32_t     tuWidth     = chromaArea.width;
  const uint32_t     tuHeight    = chromaArea.height;
  const ChromaFormat nChromaFormat = sps.getChromaFormatIdc();

  const int baseUnitSize = 1 << MIN_CU_LOG2;
  const int unitWidth    = baseUnitSize >> getComponentScaleX(chromaArea.compID, nChromaFormat);
  const int unitHeight   = baseUnitSize >> getComponentScaleY(chromaArea.compID, nChromaFormat);

  const int tuWidthInUnits  = tuWidth / unitWidth;
  const int tuHeightInUnits = tuHeight / unitHeight;
  const int aboveUnits      = tuWidthInUnits;
  const int leftUnits       = tuHeightInUnits;
  int topTemplateSampNum = 2 * cWidth; // for MDLM, the template sample number is 2W or 2H;
  int leftTemplateSampNum = 2 * cHeight;
  assert(m_topRefLength >= topTemplateSampNum);
  assert(m_leftRefLength >= leftTemplateSampNum);
  int totalAboveUnits = (topTemplateSampNum + (unitWidth - 1)) / unitWidth;
  int totalLeftUnits = (leftTemplateSampNum + (unitHeight - 1)) / unitHeight;
  int totalUnits = totalLeftUnits + totalAboveUnits + 1;
  int aboveRightUnits = totalAboveUnits - aboveUnits;
  int leftBelowUnits = totalLeftUnits - leftUnits;
  int avaiAboveRightUnits = 0;
  int avaiLeftBelowUnits = 0;
  int avaiAboveUnits = 0;
  int avaiLeftUnits = 0;

  const int curChromaMode = pu.intraDir[ChannelType::CHROMA];
  bool neighborFlags[4 * MAX_NUM_PART_IDXS_IN_CTU_WIDTH + 1];
  std::fill_n(neighborFlags, totalUnits, false);

  bool aboveAvailable, leftAvailable;

  int availableUnit = isAboveAvailable(cu, ChannelType::CHROMA, posLT, aboveUnits, unitWidth,
                                       (neighborFlags + leftUnits + leftBelowUnits + 1));
  aboveAvailable = availableUnit == tuWidthInUnits;

  availableUnit = isLeftAvailable(cu, ChannelType::CHROMA, posLT, leftUnits, unitHeight,
                                  (neighborFlags + leftUnits + leftBelowUnits - 1));
  leftAvailable = availableUnit == tuHeightInUnits;
  if (leftAvailable) // if left is not available, then the below left is not available
  {
    avaiLeftUnits = tuHeightInUnits;
    avaiLeftBelowUnits = isBelowLeftAvailable(cu, ChannelType::CHROMA, chromaArea.bottomLeftComp(chromaArea.compID),
                                              leftBelowUnits, unitHeight, (neighborFlags + leftBelowUnits - 1));
  }
  if (aboveAvailable) // if above is not available, then  the above right is not available.
  {
    avaiAboveUnits = tuWidthInUnits;
    avaiAboveRightUnits =
      isAboveRightAvailable(cu, ChannelType::CHROMA, chromaArea.topRightComp(chromaArea.compID), aboveRightUnits,
                            unitWidth, (neighborFlags + leftUnits + leftBelowUnits + aboveUnits + 1));
  }
  Pel *srcColor0, *curChroma0;
  int srcStride;

  PelBuf temp;
#if MMLM
  if ((curChromaMode == MDLM_L_IDX) || (curChromaMode == MDLM_T_IDX) || (curChromaMode == MMLM_L_IDX) || (curChromaMode == MMLM_T_IDX)
    || (m_encPreRDRun && curChromaMode == MMLM_CHROMA_IDX))
#else
  if (curChromaMode == MDLM_L_IDX || curChromaMode == MDLM_T_IDX)
#endif
  {
    srcStride = 2 * MAX_CU_SIZE + 1;
    temp = PelBuf(m_pMdlmTemp + srcStride + 1, srcStride, Size(chromaArea));
  }
  else
  {
    srcStride = MAX_CU_SIZE + 1;
    temp      = PelBuf(m_piTemp + srcStride + 1, srcStride, Size(chromaArea));
  }
  srcColor0 = temp.bufAt(0, 0);
  curChroma0 = getPredictorPtr(compID);

  const int internalBitDepth = sps.getBitDepth(ChannelType::CHROMA);

  int minLuma[2] = {  MAX_INT, 0 };
  int maxLuma[2] = { -MAX_INT, 0 };
#if MMLM
  int minLuma2[2][2] = { { MAX_INT, 0 },{ MAX_INT, 0 } };
  int maxLuma2[2][2] = { { -MAX_INT, 0 },{ -MAX_INT, 0 } };
  int minDim = 1;
#endif

  Pel *src = srcColor0 - srcStride;
  int actualTopTemplateSampNum = 0;
  int actualLeftTemplateSampNum = 0;
#if MMLM
  if (curChromaMode == MDLM_T_IDX || curChromaMode == MMLM_T_IDX)
#else
  if (curChromaMode == MDLM_T_IDX)
#endif
  {
    leftAvailable = 0;
    avaiAboveRightUnits = avaiAboveRightUnits > (cHeight/unitWidth) ?  cHeight/unitWidth : avaiAboveRightUnits;
    actualTopTemplateSampNum = unitWidth*(avaiAboveUnits + avaiAboveRightUnits);
#if MMLM
    minDim = actualTopTemplateSampNum;
#endif
  }
#if MMLM
  else if (curChromaMode == MDLM_L_IDX || curChromaMode == MMLM_L_IDX)
#else
  else if (curChromaMode == MDLM_L_IDX)
#endif
  {
    aboveAvailable = 0;
    avaiLeftBelowUnits = avaiLeftBelowUnits > (cWidth/unitHeight) ? cWidth/unitHeight : avaiLeftBelowUnits;
    actualLeftTemplateSampNum = unitHeight*(avaiLeftUnits + avaiLeftBelowUnits);
#if MMLM
    minDim = actualLeftTemplateSampNum;
#endif
  }
#if MMLM
  else if (curChromaMode == LM_CHROMA_IDX || curChromaMode == MMLM_CHROMA_IDX)
#else
  else if (curChromaMode == LM_CHROMA_IDX)
#endif
  {
    actualTopTemplateSampNum = cWidth;
    actualLeftTemplateSampNum = cHeight;
#if MMLM
    minDim = leftAvailable && aboveAvailable ? 1 << g_aucPrevLog2[std::min(actualLeftTemplateSampNum, actualTopTemplateSampNum)]
      : 1 << g_aucPrevLog2[leftAvailable ? actualLeftTemplateSampNum : actualTopTemplateSampNum];
#endif
  }
#if MMLM
  int numSteps = minDim;
  int yAvg = 0;
  int avgCnt = 0;
#endif
  int startPos[2]; //0:Above, 1: Left
  int pickStep[2];

  int aboveIs4 = leftAvailable  ? 0 : 1;
  int leftIs4 =  aboveAvailable ? 0 : 1;

  startPos[0] = actualTopTemplateSampNum >> (2 + aboveIs4);
  pickStep[0] = std::max(1, actualTopTemplateSampNum >> (1 + aboveIs4));

  startPos[1] = actualLeftTemplateSampNum >> (2 + leftIs4);
  pickStep[1] = std::max(1, actualLeftTemplateSampNum >> (1 + leftIs4));

  Pel selectLumaPix[4] = { 0, 0, 0, 0 };
  Pel selectChromaPix[4] = { 0, 0, 0, 0 };

  int cntT = 0;
  int cntL = 0;
  int cnt  = 0;
  if (aboveAvailable)
  {
    cntT = std::min(actualTopTemplateSampNum, (1 + aboveIs4) << 1);
    src = srcColor0 - srcStride;
    const Pel *cur = curChroma0 + 1;
    for (int pos = startPos[0]; cnt < cntT; pos += pickStep[0], cnt++)
    {
      selectLumaPix[cnt] = src[pos];
      selectChromaPix[cnt] = cur[pos];
    }
#if MMLM
    for (int j = 0; j < numSteps; j++)
    {
      int idx = (j * actualTopTemplateSampNum) / minDim;

      if (minLuma2[0][0] > src[idx])
      {
        minLuma2[0][0] = src[idx];
        minLuma2[0][1] = cur[idx];
      }
      if (maxLuma2[1][0] < src[idx])
      {
        maxLuma2[1][0] = src[idx];
        maxLuma2[1][1] = cur[idx];
      }

      yAvg += src[idx];
      avgCnt++;
    }
#endif
  }

  if (leftAvailable)
  {
    cntL = std::min(actualLeftTemplateSampNum, ( 1 + leftIs4 ) << 1 );
    src = srcColor0 - 1;
    const Pel *cur = curChroma0 + m_refBufferStride[compID] + 1;
    for (int pos = startPos[1], cnt = 0; cnt < cntL; pos += pickStep[1], cnt++)
    {
      selectLumaPix[cnt + cntT] = src[pos * srcStride];
      selectChromaPix[cnt + cntT] = cur[pos];
    }
#if MMLM
    for (int i = 0; i < numSteps; i++)
    {
      int idx = (i * actualLeftTemplateSampNum) / minDim;


      if (minLuma2[0][0] > src[srcStride * idx])
      {
        minLuma2[0][0] = src[srcStride * idx];
        minLuma2[0][1] = cur[idx];
      }
      if (maxLuma2[1][0] < src[srcStride * idx])
      {
        maxLuma2[1][0] = src[srcStride * idx];
        maxLuma2[1][1] = cur[idx];
      }

      yAvg += src[srcStride * idx];
      avgCnt++;
    }
#endif
  }
  cnt = cntL + cntT;

  if (cnt == 2)
  {
    selectLumaPix[3] = selectLumaPix[0]; selectChromaPix[3] = selectChromaPix[0];
    selectLumaPix[2] = selectLumaPix[1]; selectChromaPix[2] = selectChromaPix[1];
    selectLumaPix[0] = selectLumaPix[1]; selectChromaPix[0] = selectChromaPix[1];
    selectLumaPix[1] = selectLumaPix[3]; selectChromaPix[1] = selectChromaPix[3];
  }

  int minGrpIdx[2] = { 0, 2 };
  int maxGrpIdx[2] = { 1, 3 };
  int *tmpMinGrp = minGrpIdx;
  int *tmpMaxGrp = maxGrpIdx;
  if (selectLumaPix[tmpMinGrp[0]] > selectLumaPix[tmpMinGrp[1]])
  {
    std::swap(tmpMinGrp[0], tmpMinGrp[1]);
  }
  if (selectLumaPix[tmpMaxGrp[0]] > selectLumaPix[tmpMaxGrp[1]])
  {
    std::swap(tmpMaxGrp[0], tmpMaxGrp[1]);
  }
  if (selectLumaPix[tmpMinGrp[0]] > selectLumaPix[tmpMaxGrp[1]])
  {
    std::swap(tmpMinGrp, tmpMaxGrp);
  }
  if (selectLumaPix[tmpMinGrp[1]] > selectLumaPix[tmpMaxGrp[0]])
  {
    std::swap(tmpMinGrp[1], tmpMaxGrp[0]);
  }

  minLuma[0] = (selectLumaPix[tmpMinGrp[0]] + selectLumaPix[tmpMinGrp[1]] + 1 )>>1;
  minLuma[1] = (selectChromaPix[tmpMinGrp[0]] + selectChromaPix[tmpMinGrp[1]] + 1) >> 1;
  maxLuma[0] = (selectLumaPix[tmpMaxGrp[0]] + selectLumaPix[tmpMaxGrp[1]] + 1 )>>1;
  maxLuma[1] = (selectChromaPix[tmpMaxGrp[0]] + selectChromaPix[tmpMaxGrp[1]] + 1) >> 1;
#if MMLM
  if (avgCnt)
  {
    int x = floorLog2(avgCnt);
    static const uint8_t DivSigTable[1 << 4] = {
      // 4bit significands - 8 ( MSB is omitted )
      0,  7,  6,  5,  5,  4,  4,  3,  3,  2,  2,  1,  1,  1,  1,  0
    };
    int normDiff = (avgCnt << 4 >> x) & 15;
    int v = DivSigTable[normDiff] | 8;
    x += normDiff != 0;

    yAvg = (yAvg * v) >> (x + 3);

  }
  int cntMMLM[2] = { 0,0 };

  //minLuma2[0][0] = minLuma[0]; minLuma2[0][1] = minLuma[1];
  //maxLuma2[1][0] = maxLuma[0]; maxLuma2[1][1] = maxLuma[1];
  src = srcColor0 - srcStride;

  const Pel *curMMLM = curChroma0 + 1;
  if (aboveAvailable)
  {
    for (int j = 0; j < numSteps; j++)
    {
      int idx = (j * actualTopTemplateSampNum) / minDim;
      if (src[idx] >= yAvg)
      {
        if (minLuma2[1][0] > src[idx])
        {
          minLuma2[1][0] = src[idx];
          minLuma2[1][1] = curMMLM[idx];
        }
        cntMMLM[1]++;
      }
      else
      {
        if (maxLuma2[0][0] < src[idx])
        {
          maxLuma2[0][0] = src[idx];
          maxLuma2[0][1] = curMMLM[idx];
        }
        cntMMLM[0]++;
      }
    }
  }

  if (leftAvailable)
  {
    src = srcColor0 - 1;
    //curMMLM = curChroma0 - 1; // should check here -1 or not
    const Pel *curMMLM = curChroma0 + m_refBufferStride[compID] + 1;
    for (int i = 0; i < numSteps; i++)
    {
      int idx = (i * actualLeftTemplateSampNum) / minDim;

      if (src[srcStride * idx] >= yAvg)
      {
        if (minLuma2[1][0] > src[srcStride * idx])
        {
          minLuma2[1][0] = src[srcStride * idx];
          minLuma2[1][1] = curMMLM[idx];
        }
        cntMMLM[1]++;
      }
      else
      {
        if (maxLuma2[0][0] < src[srcStride * idx])
        {
          maxLuma2[0][0] = src[srcStride * idx];
          maxLuma2[0][1] = curMMLM[idx];
        }
        cntMMLM[0]++;
      }
    }
  }

  if (PU::isMultiModeLM(curChromaMode))
  {
    CHECK(cntMMLM[0] && minLuma2[0][0] > maxLuma2[0][0], "Invalid class");
    CHECK(cntMMLM[1] && minLuma2[1][0] > maxLuma2[1][0], "Invalid class");
    CHECK(cntMMLM[0] && cntMMLM[1] && maxLuma2[0][0] > minLuma2[1][0], "Invalid boundary");

    for (int i = 0; i < 2; i++)
    {
      int ax = 0, bx = 0, iShiftx = 0;
      if (cntMMLM[i])
      {
        int diff = maxLuma2[i][0] - minLuma2[i][0];
        if (diff > 0)
        {
          int diffC = maxLuma2[i][1] - minLuma2[i][1];
          int x = floorLog2(diff);
          static const uint8_t DivSigTable[1 << 4] = {
            // 4bit significands - 8 ( MSB is omitted )
            0,  7,  6,  5,  5,  4,  4,  3,  3,  2,  2,  1,  1,  1,  1,  0
          };
          int normDiff = (diff << 4 >> x) & 15;
          int v = DivSigTable[normDiff] | 8;
          x += normDiff != 0;

          int y = floorLog2(abs(diffC)) + 1;
          int add = 1 << y >> 1;
          ax = (diffC * v + add) >> y;
          iShiftx = 3 + x - y;
          if (iShiftx < 1) {
            iShiftx = 1;
            ax = ((ax == 0) ? 0 : (ax < 0) ? -15 : 15);   // a=Sign(a)*15
          }
          bx = minLuma2[i][1] - ((ax * minLuma2[i][0]) >> iShiftx);
        }
        else
        {
          ax = 0;
          bx = minLuma2[i][1];
          iShiftx = 0;
        }
      }
      else
      {
        ax = 0; bx = 1 << (internalBitDepth - 1); iShiftx = 0;
      }
      if (i == 0) { a = ax; b = bx; shift = iShiftx; }
      else { a2 = ax; b2 = bx; shift2 = iShiftx; }
    }
    yThres = yAvg;
  }
  else
  {
#endif // Non MMLM mode
  if (leftAvailable || aboveAvailable)
  {
    int diff = maxLuma[0] - minLuma[0];
    if (diff > 0)
    {
      int diffC = maxLuma[1] - minLuma[1];
      int x = floorLog2( diff );
      static const uint8_t DivSigTable[1 << 4] = {
        // 4bit significands - 8 ( MSB is omitted )
        0,  7,  6,  5,  5,  4,  4,  3,  3,  2,  2,  1,  1,  1,  1,  0
      };
      int normDiff = (diff << 4 >> x) & 15;
      int v = DivSigTable[normDiff] | 8;
      x += normDiff != 0;

      int y = floorLog2( abs( diffC ) ) + 1;
      int add = 1 << y >> 1;
      a = (diffC * v + add) >> y;
      shift   = 3 + x - y;
      if (shift < 1)
      {
        shift = 1;
        a = ( (a == 0)? 0: (a < 0)? -15 : 15 );   // a=Sign(a)*15
      }
      b = minLuma[1] - ((a * minLuma[0]) >> shift);
    }
    else
    {
      a = 0;
      b = minLuma[1];
      shift = 0;
    }
  }
  else
  {
    a = 0;

    b = 1 << (internalBitDepth - 1);

    shift = 0;
  }
#if MMLM
  }
#endif
}
#endif

void IntraPrediction::initIntraMip( const PredictionUnit &pu, const CompArea &area )
{
  CHECK( area.width > MIP_MAX_WIDTH || area.height > MIP_MAX_HEIGHT, "Error: block size not supported for MIP" );

  // prepare input (boundary) data for prediction
  CHECK( m_ipaParam.refFilterFlag, "ERROR: unfiltered refs expected for MIP" );
  Pel       *ptrSrc     = getPredictorPtr(area.compID);
  const int  srcStride  = m_refBufferStride[area.compID];
  const int  srcHStride = 2;

  m_matrixIntraPred.prepareInputForPred(CPelBuf(ptrSrc, srcStride, srcHStride), area,
                                        pu.cu->slice->getSPS()->getBitDepth(toChannelType(area.compID)), area.compID);
}

void IntraPrediction::predIntraMip( const ComponentID compId, PelBuf &piPred, const PredictionUnit &pu )
{
  CHECK( piPred.width > MIP_MAX_WIDTH || piPred.height > MIP_MAX_HEIGHT, "Error: block size not supported for MIP" );
  CHECK(!isPowerOf2(piPred.width) || !isPowerOf2(piPred.height), "Error: expecting blocks of size 2^M x 2^N");

#if JVET_AK0118_BF_FOR_INTRA_PRED
  CodingStructure &cs = *pu.cu->cs;
  int blkQp = pu.cu->qp;
  int blkWidth = piPred.width;
  int blkHeight = piPred.height;
  bool applyBf = checkBfApplication(blkQp, blkWidth, blkHeight) ? true : false;
  applyBf &= cs.sps->getUseIntraPredBf() && cs.slice->isIntra();
#endif
  // generate mode-specific prediction
  uint32_t modeIdx       = MAX_NUM_MIP_MODE;
  bool     transposeFlag = false;
  if (compId == COMPONENT_Y)
  {
    modeIdx       = pu.intraDir[ChannelType::LUMA];
    transposeFlag = pu.mipTransposedFlag;
#if PDP
    const int sizeIdx = getPdpSizeIdx( pu.lumaSize() );
    const ClpRng& clpRng(pu.cu->cs->slice->clpRng(compId));

    if (m_refAvailable && pu.cu->cs->sps->getUsePDP() && (pu.multiRefIdx == 0))
    {
      if ((pu.mipTransposedFlag ? g_pdpFiltersMip[modeIdx+16][sizeIdx] : g_pdpFiltersMip[modeIdx][sizeIdx]) && m_xPredIntraOpt(piPred, pu, modeIdx, clpRng, m_ref, m_refShort))
      {
        return;
      }
    }
#endif
  }
  else
  {
    const PredictionUnit &coLocatedLumaPU = PU::getCoLocatedLumaPU(pu);

    CHECK(pu.intraDir[ChannelType::CHROMA] != DM_CHROMA_IDX, "Error: MIP is only supported for chroma with DM_CHROMA.");
    CHECK(!coLocatedLumaPU.cu->mipFlag, "Error: Co-located luma CU should use MIP.");

    modeIdx       = coLocatedLumaPU.intraDir[ChannelType::LUMA];
    transposeFlag = coLocatedLumaPU.mipTransposedFlag;
  }
  const int bitDepth = pu.cu->slice->getSPS()->getBitDepth(toChannelType(compId));

  CHECK(modeIdx >= MatrixIntraPrediction::getNumModesMip(piPred), "Error: Wrong MIP mode index");

  static_vector<Pel, MIP_MAX_WIDTH * MIP_MAX_HEIGHT> predMip(piPred.width * piPred.height);

  m_matrixIntraPred.predBlock(predMip.data(), modeIdx, transposeFlag, bitDepth, compId);

  for( int y = 0; y < piPred.height; y++ )
  {
    for( int x = 0; x < piPred.width; x++ )
    {
      piPred.at( x, y ) = Pel(predMip[y * piPred.width + x]);
    }
  }
#if JVET_AK0118_BF_FOR_INTRA_PRED
  if( applyBf )
  {
    bilateralFilterPredDiamond5x5Clip(cs, toChannelType(compId), piPred, blkWidth, blkHeight, blkQp, cs.slice->clpRng(compId), true, *pu.cu );
  }
#endif
}

void IntraPrediction::reorderPLT(CodingStructure& cs, Partitioner& partitioner, ComponentID compBegin, uint32_t numComp)
{
  CodingUnit &cu = *cs.getCU(partitioner.chType);

  uint8_t reusePLTSizetmp = 0;
  uint8_t pltSizetmp      = 0;
  Pel     curPLTtmp[MAX_NUM_COMPONENT][MAXPLTSIZE];
  bool    curPLTpred[MAXPLTPREDSIZE];

  for (int idx = 0; idx < MAXPLTPREDSIZE; idx++)
  {
    curPLTpred[idx] = false;
    cu.reuseflag[compBegin][idx] = false;
  }
  for (int idx = 0; idx < MAXPLTSIZE; idx++)
  {
    curPLTpred[idx] = false;
  }

  for (int predidx = 0; predidx < cs.prevPLT.curPLTSize[compBegin]; predidx++)
  {
    bool match = false;
    int curidx = 0;

    for (curidx = 0; curidx < cu.curPLTSize[compBegin]; curidx++)
    {
      if( curPLTpred[curidx] )
      {
        continue;
      }
      bool matchTmp = true;
      for (int comp = compBegin; comp < (compBegin + numComp); comp++)
      {
        matchTmp = matchTmp && (cu.curPLT[comp][curidx] == cs.prevPLT.curPLT[comp][predidx]);
      }
      if (matchTmp)
      {
        match = true;
        break;
      }
    }

    if (match)
    {
      cu.reuseflag[compBegin][predidx] = true;
      curPLTpred[curidx] = true;
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      if (CS::isDualITree(*cu.cs))
#else
      if( cu.isLocalSepTree() )
#endif
      {
        cu.reuseflag[COMPONENT_Y][predidx] = true;
        for( int comp = COMPONENT_Y; comp < MAX_NUM_COMPONENT; comp++ )
        {
          curPLTtmp[comp][reusePLTSizetmp] = cs.prevPLT.curPLT[comp][predidx];
        }
      }
      else
      {
        for (int comp = compBegin; comp < (compBegin + numComp); comp++)
        {
          curPLTtmp[comp][reusePLTSizetmp] = cs.prevPLT.curPLT[comp][predidx];
        }
      }
      reusePLTSizetmp++;
      pltSizetmp++;
    }
  }
  cu.reusePLTSize[compBegin] = reusePLTSizetmp;
  for (int curidx = 0; curidx < cu.curPLTSize[compBegin]; curidx++)
  {
    if (!curPLTpred[curidx])
    {
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      if (CS::isDualITree(*cu.cs))
#else
      if( cu.isLocalSepTree() )
#endif
      {
        for( int comp = compBegin; comp < (compBegin + numComp); comp++ )
        {
          curPLTtmp[comp][pltSizetmp] = cu.curPLT[comp][curidx];
        }
        if( isLuma(partitioner.chType) )
        {
          curPLTtmp[COMPONENT_Cb][pltSizetmp] = 1 << (cs.sps->getBitDepth(ChannelType::CHROMA) - 1);
          curPLTtmp[COMPONENT_Cr][pltSizetmp] = 1 << (cs.sps->getBitDepth(ChannelType::CHROMA) - 1);
        }
        else
        {
          curPLTtmp[COMPONENT_Y][pltSizetmp] = 1 << (cs.sps->getBitDepth(ChannelType::LUMA) - 1);
        }
      }
      else
      {
        for (int comp = compBegin; comp < (compBegin + numComp); comp++)
        {
          curPLTtmp[comp][pltSizetmp] = cu.curPLT[comp][curidx];
        }
      }
      pltSizetmp++;
    }
  }
  assert(pltSizetmp == cu.curPLTSize[compBegin]);
  for (int curidx = 0; curidx < cu.curPLTSize[compBegin]; curidx++)
  {
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if (CS::isDualITree(*cu.cs))
#else
    if( cu.isLocalSepTree() )
#endif
    {
      for( int comp = COMPONENT_Y; comp < MAX_NUM_COMPONENT; comp++ )
      {
        cu.curPLT[comp][curidx] = curPLTtmp[comp][curidx];
      }
    }
    else
    {
      for (int comp = compBegin; comp < (compBegin + numComp); comp++)
      {
        cu.curPLT[comp][curidx] = curPLTtmp[comp][curidx];
      }
    }
  }
}

#if MMLM && LMS_LINEAR_MODEL
#if JVET_AJ0237_INTERNAL_12BIT
int IntraPrediction::xCalcLMParametersGeneralized(int64_t x, int64_t y, int64_t xx, int64_t xy, int count, int bitDepth, int& a, int& b, int& iShift)
#else
int IntraPrediction::xCalcLMParametersGeneralized(int x, int y, int xx, int xy, int count, int bitDepth, int &a, int &b, int &iShift)
#endif
{

  uint32_t uiInternalBitDepth = bitDepth;
  if (count == 0)
  {
    a = 0;
    b = 1 << (uiInternalBitDepth - 1);
    iShift = 0;
    return -1;
  }
  CHECK(count > 512, "");


  int iCountShift = g_aucLog2[count];

#if JVET_AJ0237_INTERNAL_12BIT
  int iTempShift = uiInternalBitDepth + iCountShift - ((uiInternalBitDepth > 10) ? 31 : 15);
#else
  int iTempShift = uiInternalBitDepth + iCountShift - 15;
#endif  
  if (iTempShift > 0)
  {
#if JVET_AJ0237_INTERNAL_12BIT
    x = (x + ((int64_t)1 << (iTempShift - 1))) >> iTempShift;
    y = (y + ((int64_t)1 << (iTempShift - 1))) >> iTempShift;
    xx = (xx + ((int64_t)1 << (iTempShift - 1))) >> iTempShift;
    xy = (xy + ((int64_t)1 << (iTempShift - 1))) >> iTempShift;
#else
    x = (x + (1 << (iTempShift - 1))) >> iTempShift;
    y = (y + (1 << (iTempShift - 1))) >> iTempShift;
    xx = (xx + (1 << (iTempShift - 1))) >> iTempShift;
    xy = (xy + (1 << (iTempShift - 1))) >> iTempShift;
#endif    
    iCountShift -= iTempShift;
  }
  /////// xCalcLMParameters
#if JVET_AJ0237_INTERNAL_12BIT
  int64_t avgX = x >> iCountShift;
  int64_t avgY = y >> iCountShift;

  int64_t RErrX = x & ((1 << iCountShift) - 1);
  int64_t RErrY = y & ((1 << iCountShift) - 1);
#else
  int avgX = x >> iCountShift;
  int avgY = y >> iCountShift;

  int RErrX = x & ((1 << iCountShift) - 1);
  int RErrY = y & ((1 << iCountShift) - 1);
#endif
  int iB = 7;
  iShift = 13 - iB;

  if (iCountShift == 0)
  {
    a = 0;
    b = 1 << (uiInternalBitDepth - 1);
    iShift = 0;
  }
  else
  {
#if JVET_AJ0237_INTERNAL_12BIT
    int64_t a1 = xy - (avgX * avgY << iCountShift) - avgX * RErrY - avgY * RErrX;
    int64_t a2 = xx - (avgX * avgX << iCountShift) - 2 * avgX * RErrX;
#else
    int a1 = xy - (avgX * avgY << iCountShift) - avgX * RErrY - avgY * RErrX;
    int a2 = xx - (avgX * avgX << iCountShift) - 2 * avgX * RErrX;
#endif    
    const int iShiftA1 = uiInternalBitDepth - 2;
    const int iShiftA2 = 5;
    const int iAccuracyShift = uiInternalBitDepth + 4;

    int iScaleShiftA2 = 0;
    int iScaleShiftA1 = 0;
#if JVET_AJ0237_INTERNAL_12BIT
    int64_t a1s = a1;
    int64_t a2s = a2;

    iScaleShiftA1 = a1 == 0 ? 0 : floorLog2Uint64(abs(a1)) - iShiftA1;
    iScaleShiftA2 = a2 == 0 ? 0 : floorLog2Uint64(abs(a2)) - iShiftA2;
#else
    int a1s = a1;
    int a2s = a2;

    iScaleShiftA1 = a1 == 0 ? 0 : floorLog2(abs(a1)) - iShiftA1;
    iScaleShiftA2 = a2 == 0 ? 0 : floorLog2(abs(a2)) - iShiftA2;
#endif    
    if (iScaleShiftA1 < 0)
    {
      iScaleShiftA1 = 0;
    }

    if (iScaleShiftA2 < 0)
    {
      iScaleShiftA2 = 0;
    }

    int iScaleShiftA = iScaleShiftA2 + iAccuracyShift - iShift - iScaleShiftA1;

    a2s = a2 >> iScaleShiftA2;

    a1s = a1 >> iScaleShiftA1;

    if (a2s >= 32)
    {
      uint32_t a2t = m_auShiftLM[a2s - 32];
#if JVET_AJ0237_INTERNAL_12BIT
      a = int(a1s * a2t);
#else
      a = a1s * a2t;
#endif
    }
    else
    {
      a = 0;
    }

    if (iScaleShiftA < 0)
    {
      a = a << -iScaleShiftA;
    }
    else
    {
      a = a >> iScaleShiftA;
    }
    a = Clip3(-(1 << (15 - iB)), (1 << (15 - iB)) - 1, a);
    a = a << iB;

    int16_t n = 0;
    if (a != 0)
    {
      n = floorLog2(abs(a) + ((a < 0 ? -1 : 1) - 1) / 2) - 5;
    }

    iShift = (iShift + iB) - n;
    a = a >> n;
#if JVET_AJ0237_INTERNAL_12BIT
    b = int(avgY - ((a * avgX) >> iShift));
#else
    b = avgY - ((a * avgX) >> iShift);
#endif
  }
  return 0;
}

int IntraPrediction::xLMSampleClassifiedTraining(int count, int mean, int meanC, int LumaSamples[], int ChrmSamples[], int bitDepth, MMLM_parameter parameters[])
{

  //Initialize

  for (int i = 0; i < 2; i++)
  {
    parameters[i].a = 0;
    parameters[i].b = 1 << (bitDepth - 1);
    parameters[i].shift = 0;
  }

  if (count < 4)//
  {
    return -1;
  }
  int GroupCount[2] = { 0, 0 };

  CHECK(count > 512, "");

  int meanDiff = meanC - mean;
  mean = std::max(1, mean);

  int LumaPower2[2][128];
  int ChromaPower2[2][128];
  //int GroupCount[2] = { 0, 0 };
  for (int i = 0; i < count; i++)
  {
    if (LumaSamples[i] <= mean)
    {
      LumaPower2[0][GroupCount[0]] = LumaSamples[i];
      ChromaPower2[0][GroupCount[0]] = ChrmSamples[i];
      GroupCount[0]++;
    }
    else
    {
      LumaPower2[1][GroupCount[1]] = LumaSamples[i];
      ChromaPower2[1][GroupCount[1]] = ChrmSamples[i];
      GroupCount[1]++;
    }
  }

  // Take power of two
  for (int group = 0; group < 2; group++)
  {
    int existSampNum = GroupCount[group];
    if (existSampNum < 2)
    {
      continue;
    }

    int upperPower2 = 1 << (g_aucLog2[existSampNum - 1] + 1);
    int lowerPower2 = 1 << (g_aucLog2[existSampNum]);

    if (upperPower2 != lowerPower2)
    {
      int numPaddedSamples = std::min(existSampNum, upperPower2 - existSampNum);
      GroupCount[group] = upperPower2;
      int step = (int)(existSampNum / numPaddedSamples);
      for (int i = 0; i < numPaddedSamples; i++)
      {
        LumaPower2[group][existSampNum + i] = LumaPower2[group][i * step];
        ChromaPower2[group][existSampNum + i] = ChromaPower2[group][i * step];

      }
    }
  }

#if JVET_AJ0237_INTERNAL_12BIT
  int64_t x[2], y[2], xy[2], xx[2];
#else
  int x[2], y[2], xy[2], xx[2];
#endif
  for (int group = 0; group < 2; group++)
  {
    x[group] = y[group] = xy[group] = xx[group] = 0;
  }

  for (int group = 0; group < 2; group++)
  {

    for (int i = 0; i < GroupCount[group]; i++)
    {
      x[group] += LumaPower2[group][i];
      y[group] += ChromaPower2[group][i];
      xx[group] += LumaPower2[group][i] * LumaPower2[group][i];
      xy[group] += LumaPower2[group][i] * ChromaPower2[group][i];
    }
  }
  for (int group = 0; group < 2; group++)
  {
    int a, b, iShift;
    if (GroupCount[group] > 1)
    {
      xCalcLMParametersGeneralized(x[group], y[group], xx[group], xy[group], GroupCount[group], bitDepth, a, b, iShift);

      parameters[group].a = a;
      parameters[group].b = b;
      parameters[group].shift = iShift;
    }
    else
    {
      parameters[group].a = 0;
      parameters[group].b = meanDiff;
      parameters[group].shift = 0;
    }
  }
  return 0;
}
#endif
#if LMS_LINEAR_MODEL
void IntraPrediction::xPadMdlmTemplateSample(Pel*pSrc, Pel*pCur, int cWidth, int cHeight, int existSampNum, int targetSampNum)
{
  int sampNumToBeAdd = targetSampNum - existSampNum;
  Pel*pTempSrc = pSrc + existSampNum;
  Pel*pTempCur = pCur + existSampNum;

  int step = (int)(existSampNum / sampNumToBeAdd);

  for (int i = 0; i < sampNumToBeAdd; i++)
  {
    pTempSrc[i] = pSrc[i * step];
    pTempCur[i] = pCur[i * step];
  }
}
void IntraPrediction::xGetLMParameters_LMS(const PredictionUnit &pu, const ComponentID compID, const CompArea& chromaArea,
#if MMLM
#if JVET_Z0050_CCLM_SLOPE
  int &midLuma,
  int &midLuma2,
#endif
  int &a, int &b, int &iShift,
  int &a2, int &b2, int &iShift2, int &yThres)
#else
#if JVET_Z0050_CCLM_SLOPE
int &midLuma,
#endif
int &a, int &b, int &iShift)
#endif
{
  CHECK(compID == COMPONENT_Y, "");
  const SizeType cWidth = chromaArea.width;
  const SizeType cHeight = chromaArea.height;

  const Position posLT = chromaArea;

  CodingStructure & cs = *(pu.cs);
  const CodingUnit &cu = *(pu.cu);

  const SPS &        sps = *cs.sps;
  const uint32_t     tuWidth = chromaArea.width;
  const uint32_t     tuHeight = chromaArea.height;
  const ChromaFormat nChromaFormat = sps.getChromaFormatIdc();

  const int baseUnitSize = 1 << MIN_CU_LOG2;
  const int unitWidth = baseUnitSize >> getComponentScaleX(chromaArea.compID, nChromaFormat);
  const int unitHeight = baseUnitSize >> getComponentScaleY(chromaArea.compID, nChromaFormat);

  const int tuWidthInUnits = tuWidth / unitWidth;
  const int tuHeightInUnits = tuHeight / unitHeight;
  const int aboveUnits = tuWidthInUnits;
  const int leftUnits = tuHeightInUnits;
  int topTemplateSampNum = 2 * cWidth; // for MDLM, the template sample number is 2W or 2H;
  int leftTemplateSampNum = 2 * cHeight;
  assert(m_topRefLength >= topTemplateSampNum);
  assert(m_leftRefLength >= leftTemplateSampNum);
  int totalAboveUnits = (topTemplateSampNum + (unitWidth - 1)) / unitWidth;
  int totalLeftUnits = (leftTemplateSampNum + (unitHeight - 1)) / unitHeight;
  int totalUnits = totalLeftUnits + totalAboveUnits + 1;
  int aboveRightUnits = totalAboveUnits - aboveUnits;
  int leftBelowUnits = totalLeftUnits - leftUnits;
  int avaiAboveRightUnits = 0;
  int avaiLeftBelowUnits = 0;
  int avaiAboveUnits = 0;
  int avaiLeftUnits = 0;

  int curChromaMode = pu.intraDir[ChannelType::CHROMA];
  bool neighborFlags[4 * MAX_NUM_PART_IDXS_IN_CTU_WIDTH + 1];
  memset(neighborFlags, 0, totalUnits);

  bool aboveAvailable, leftAvailable;

  int availableUnit =
    isAboveAvailable(cu, ChannelType::CHROMA, posLT, aboveUnits, unitWidth,
      (neighborFlags + leftUnits + leftBelowUnits + 1));
  aboveAvailable = availableUnit == tuWidthInUnits;

  availableUnit =
    isLeftAvailable(cu, ChannelType::CHROMA, posLT, leftUnits, unitHeight,
      (neighborFlags + leftUnits + leftBelowUnits - 1));
  leftAvailable = availableUnit == tuHeightInUnits;
  if (leftAvailable) // if left is not available, then the below left is not available
  {
    avaiLeftUnits = tuHeightInUnits;
    avaiLeftBelowUnits = isBelowLeftAvailable(cu, ChannelType::CHROMA, chromaArea.bottomLeftComp(chromaArea.compID), leftBelowUnits, unitHeight, (neighborFlags + leftBelowUnits - 1));
  }
  if (aboveAvailable) // if above is not available, then  the above right is not available.
  {
    avaiAboveUnits = tuWidthInUnits;
    avaiAboveRightUnits = isAboveRightAvailable(cu, ChannelType::CHROMA, chromaArea.topRightComp(chromaArea.compID), aboveRightUnits, unitWidth, (neighborFlags + leftUnits + leftBelowUnits + aboveUnits + 1));
  }
  Pel *srcColor0, *curChroma0;
  int srcStride;

  PelBuf temp;
#if JVET_AA0126_GLM
  if (pu.glmIdc)
  {
    int glmIdc = pu.glmIdc;
    Pel* glmTemp = m_glmTemp[glmIdc];
    srcStride = 2 * MAX_CU_SIZE + 1;
    temp = PelBuf(glmTemp + srcStride + 1, srcStride, Size(chromaArea));
  }
  else
  {
#endif
#if MMLM
    if ((curChromaMode == MDLM_L_IDX) || (curChromaMode == MDLM_T_IDX) || (curChromaMode == MMLM_L_IDX) || (curChromaMode == MMLM_T_IDX)
      || (m_encPreRDRun && curChromaMode == MMLM_CHROMA_IDX))
#else
    if ((curChromaMode == MDLM_L_IDX) || (curChromaMode == MDLM_T_IDX))
#endif
    {
      srcStride = 2 * MAX_CU_SIZE + 1;
      temp = PelBuf(m_pMdlmTemp + srcStride + 1, srcStride, Size(chromaArea));
    }
    else
    {
      srcStride = MAX_CU_SIZE + 1;
      temp = PelBuf(m_piTemp + srcStride + 1, srcStride, Size(chromaArea));
    }
#if JVET_AA0126_GLM
  }
#endif
  srcColor0 = temp.bufAt(0, 0);
  curChroma0 = getPredictorPtr(compID);

#if JVET_AJ0237_INTERNAL_12BIT
  int64_t x = 0, y = 0, xx = 0, xy = 0;
#else
  int x = 0, y = 0, xx = 0, xy = 0;
#endif
  int iCountShift = 0;
  unsigned uiInternalBitDepth = sps.getBitDepth(ChannelType::CHROMA);

  Pel *src = srcColor0 - srcStride;
  int actualTopTemplateSampNum = 0;
  int actualLeftTemplateSampNum = 0;

  //get the temp buffer to store the downsampled luma and chroma
  Pel pTempBufferSrc[2 * MAX_CU_SIZE]; // for MDLM, use tempalte size 2W or 2H,
  Pel pTempBufferCur[2 * MAX_CU_SIZE];
  int minDim = 1;
  int cntT = 0; int cntL = 0;

#if MMLM
  if (curChromaMode == MDLM_T_IDX || curChromaMode == MMLM_T_IDX)
#else
  if (curChromaMode == MDLM_T_IDX)
#endif
  {
    leftAvailable = 0;
#if !LMS_LINEAR_MODEL
    avaiAboveRightUnits = avaiAboveRightUnits > (cHeight / unitWidth) ? cHeight / unitWidth : avaiAboveRightUnits;
#endif
    actualTopTemplateSampNum = unitWidth * (avaiAboveUnits + avaiAboveRightUnits);
    minDim = actualTopTemplateSampNum;
  }
#if MMLM
  else if (curChromaMode == MDLM_L_IDX || curChromaMode == MMLM_L_IDX)
#else
  else if (curChromaMode == MDLM_L_IDX)
#endif
  {
    aboveAvailable = 0;
#if !LMS_LINEAR_MODEL
    avaiLeftBelowUnits = avaiLeftBelowUnits > (cWidth / unitHeight) ? cWidth / unitHeight : avaiLeftBelowUnits;
#endif
    actualLeftTemplateSampNum = unitHeight * (avaiLeftUnits + avaiLeftBelowUnits);
    minDim = actualLeftTemplateSampNum;
  }
#if MMLM
  else if (curChromaMode == LM_CHROMA_IDX || curChromaMode == MMLM_CHROMA_IDX)
#else
  else if (curChromaMode == LM_CHROMA_IDX)
#endif
  {
    actualTopTemplateSampNum = cWidth;
    actualLeftTemplateSampNum = cHeight;
    minDim = leftAvailable && aboveAvailable ? 1 << g_aucPrevLog2[std::min(actualLeftTemplateSampNum, actualTopTemplateSampNum)]
      : 1 << g_aucPrevLog2[leftAvailable ? actualLeftTemplateSampNum : actualTopTemplateSampNum];
  }
  int numSteps = minDim;
#if JVET_Z0050_CCLM_SLOPE
  int sumLuma = 0;
  int numPels = aboveAvailable && leftAvailable ? 2 * numSteps : aboveAvailable || leftAvailable ? numSteps : 0;
#endif
  if (aboveAvailable)
  {
    cntT = numSteps;
    src = srcColor0 - srcStride;
    const Pel *cur = curChroma0 + 1;

    for (int j = 0; j < numSteps; j++)
    {
      int idx = (j * actualTopTemplateSampNum) / minDim;

      pTempBufferSrc[j] = src[idx];
      pTempBufferCur[j] = cur[idx];
#if JVET_Z0050_CCLM_SLOPE
      sumLuma += src[idx];
#endif
    }

  }

  if (leftAvailable)
  {
    cntL = numSteps;
    src = srcColor0 - 1;
    const Pel *cur = curChroma0 + m_refBufferStride[compID] + 1;

    for (int i = 0; i < numSteps; i++)
    {
      int idx = (i * actualLeftTemplateSampNum) / minDim;

      pTempBufferSrc[i + cntT] = src[srcStride * idx];
      pTempBufferCur[i + cntT] = cur[idx];
#if JVET_Z0050_CCLM_SLOPE
      sumLuma += src[srcStride * idx];
#endif
    }
  }
#if JVET_Z0050_CCLM_SLOPE
  midLuma = numPels ? (sumLuma + numPels / 2) / numPels : 1 << (uiInternalBitDepth - 1);
#endif
  if ((curChromaMode == MDLM_L_IDX) || (curChromaMode == MDLM_T_IDX))
  {
    //pad the temple sample to targetSampNum.
    int orgNumSample = (curChromaMode == MDLM_T_IDX) ? (avaiAboveUnits*unitWidth) : (avaiLeftUnits*unitHeight);
    int existSampNum = (curChromaMode == MDLM_T_IDX) ? actualTopTemplateSampNum : actualLeftTemplateSampNum;

    if( !orgNumSample || !existSampNum )
    {
      a = 0;
      b = 1 << (uiInternalBitDepth - 1);
      iShift = 0;
      return;
    }

    int targetSampNum = 1 << ( floorLog2( existSampNum - 1 ) + 1 );

    if (targetSampNum != existSampNum)//if existSampNum not a value of power of 2
    {
      xPadMdlmTemplateSample(pTempBufferSrc, pTempBufferCur, cWidth, cHeight, existSampNum, targetSampNum);
    }
    for (int j = 0; j < targetSampNum; j++)
    {
      x += pTempBufferSrc[j];
      y += pTempBufferCur[j];
      xx += pTempBufferSrc[j] * pTempBufferSrc[j];
      xy += pTempBufferSrc[j] * pTempBufferCur[j];
    }
    iCountShift = g_aucLog2[targetSampNum];

  }
  else if (curChromaMode == LM_CHROMA_IDX)
  {
    int       minStep = 1;
    //int       numSteps = minDim;

    if( aboveAvailable )
    {
      iCountShift = g_aucLog2[minDim / minStep];
    }

    if( leftAvailable )
    {
      iCountShift += aboveAvailable ? 1 : g_aucLog2[minDim / minStep];
    }

    for (int i = 0; i < (cntT + cntL); i++)
    {
      x += pTempBufferSrc[i];
      y += pTempBufferCur[i];
      xx += pTempBufferSrc[i] * pTempBufferSrc[i];
      xy += pTempBufferSrc[i] * pTempBufferCur[i];
    }
  }
#if MMLM
  if (PU::isMultiModeLM(pu.intraDir[ChannelType::CHROMA]))
  {
    // Classify and training
    MMLM_parameter parameters[2];
    int LumaSamples[512];
    int ChrmSamples[512];
    int meanC = 0; int mean = 0;
    int avgCnt = cntT + cntL;

    for (int i = 0; i < avgCnt; i++)
    {
      mean += pTempBufferSrc[i];
      meanC += pTempBufferCur[i];
      LumaSamples[i] = pTempBufferSrc[i];
      ChrmSamples[i] = pTempBufferCur[i];
    }

    if (avgCnt)
    {
      int x = floorLog2(avgCnt);
      static const uint8_t DivSigTable[1 << 4] = {
        // 4bit significands - 8 ( MSB is omitted )
        0,  7,  6,  5,  5,  4,  4,  3,  3,  2,  2,  1,  1,  1,  1,  0
      };
      int normDiff = (avgCnt << 4 >> x) & 15;
      int v = DivSigTable[normDiff] | 8;
      x += normDiff != 0;

      mean = (mean * v) >> (x + 3);
      meanC = (meanC * v) >> (x + 3);
    }

    xLMSampleClassifiedTraining(avgCnt, mean, meanC, LumaSamples, ChrmSamples, uiInternalBitDepth, parameters);
    a = parameters[0].a; b = parameters[0].b; iShift = parameters[0].shift;
    a2 = parameters[1].a; b2 = parameters[1].b; iShift2 = parameters[1].shift;
    yThres = mean;
#if JVET_Z0050_CCLM_SLOPE
    // Middle luma values for the two models
    int sumLuma0 = 0;
    int sumLuma1 = 0;
    int numPels0 = 0;
    int numPels1 = 0;

    for (int i = 0; i < avgCnt; i++)
    {
      if (LumaSamples[i] <= mean)
      {
        sumLuma0 += LumaSamples[i];
        numPels0 += 1;
      }
      else
      {
        sumLuma1 += LumaSamples[i];
        numPels1 += 1;
      }
    }
    midLuma = numPels0 ? (sumLuma0 + numPels0 / 2) / numPels0 : mean;
    midLuma2 = numPels1 ? (sumLuma1 + numPels1 / 2) / numPels1 : mean;
#endif
    return;
  }
#endif

  if ((curChromaMode == MDLM_L_IDX) || (curChromaMode == MDLM_T_IDX))
  {
    if ((curChromaMode == MDLM_L_IDX) ? (!leftAvailable) : (!aboveAvailable))
    {
      a = 0;
      b = 1 << (uiInternalBitDepth - 1);
      iShift = 0;
      return;
    }
  }
  else
  {
    if (!leftAvailable && !aboveAvailable)
    {
      a = 0;
      b = 1 << (uiInternalBitDepth - 1);
      iShift = 0;
      return;
    }
  }
#if JVET_AJ0237_INTERNAL_12BIT
  int iTempShift = uiInternalBitDepth + iCountShift - ((uiInternalBitDepth > 10) ? 31 : 15);
#else
  int iTempShift = uiInternalBitDepth + iCountShift - 15;
#endif
  if (iTempShift > 0)
  {
#if JVET_AJ0237_INTERNAL_12BIT
    x = (x + ((int64_t)1 << (iTempShift - 1))) >> iTempShift;
    y = (y + ((int64_t)1 << (iTempShift - 1))) >> iTempShift;
    xx = (xx + ((int64_t)1 << (iTempShift - 1))) >> iTempShift;
    xy = (xy + ((int64_t)1 << (iTempShift - 1))) >> iTempShift;
#else
    x = (x + (1 << (iTempShift - 1))) >> iTempShift;
    y = (y + (1 << (iTempShift - 1))) >> iTempShift;
    xx = (xx + (1 << (iTempShift - 1))) >> iTempShift;
    xy = (xy + (1 << (iTempShift - 1))) >> iTempShift;
#endif
    iCountShift -= iTempShift;
  }

  /////// xCalcLMParameters
#if JVET_AJ0237_INTERNAL_12BIT
  int64_t avgX = x >> iCountShift;
  int64_t avgY = y >> iCountShift;

  int64_t RErrX = x & ((1 << iCountShift) - 1);
  int64_t RErrY = y & ((1 << iCountShift) - 1);
#else
  int avgX = x >> iCountShift;
  int avgY = y >> iCountShift;

  int RErrX = x & ((1 << iCountShift) - 1);
  int RErrY = y & ((1 << iCountShift) - 1);
#endif
  int iB = 7;
  iShift = 13 - iB;

  if (iCountShift == 0)
  {
    a = 0;
    b = 1 << (uiInternalBitDepth - 1);
    iShift = 0;
  }
  else
  {
#if JVET_AJ0237_INTERNAL_12BIT
    int64_t a1 = xy - (avgX * avgY << iCountShift) - avgX * RErrY - avgY * RErrX;
    int64_t a2 = xx - (avgX * avgX << iCountShift) - 2 * avgX * RErrX;
#else
    int a1 = xy - (avgX * avgY << iCountShift) - avgX * RErrY - avgY * RErrX;
    int a2 = xx - (avgX * avgX << iCountShift) - 2 * avgX * RErrX;
#endif
    const int iShiftA1 = uiInternalBitDepth - 2;
    const int iShiftA2 = 5;
    const int iAccuracyShift = uiInternalBitDepth + 4;

    int iScaleShiftA2 = 0;
    int iScaleShiftA1 = 0;
#if JVET_AJ0237_INTERNAL_12BIT
    int64_t a1s = a1;
    int64_t a2s = a2;

    iScaleShiftA1 = a1 == 0 ? 0 : floorLog2Uint64(abs(a1)) - iShiftA1;
    iScaleShiftA2 = a2 == 0 ? 0 : floorLog2Uint64(abs(a2)) - iShiftA2;
#else
    int a1s = a1;
    int a2s = a2;

    iScaleShiftA1 = a1 == 0 ? 0 : floorLog2(abs(a1)) - iShiftA1;
    iScaleShiftA2 = a2 == 0 ? 0 : floorLog2(abs(a2)) - iShiftA2;
#endif    
    if (iScaleShiftA1 < 0)
    {
      iScaleShiftA1 = 0;
    }

    if (iScaleShiftA2 < 0)
    {
      iScaleShiftA2 = 0;
    }

    int iScaleShiftA = iScaleShiftA2 + iAccuracyShift - iShift - iScaleShiftA1;

    a2s = a2 >> iScaleShiftA2;

    a1s = a1 >> iScaleShiftA1;

    if (a2s >= 32)
    {
      uint32_t a2t = m_auShiftLM[a2s - 32];
#if JVET_AJ0237_INTERNAL_12BIT
      a = int(a1s * a2t);
#else
      a = a1s * a2t;
#endif
    }
    else
    {
      a = 0;
    }

    if (iScaleShiftA < 0)
    {
      a = a << -iScaleShiftA;
    }
    else
    {
      a = a >> iScaleShiftA;
    }
    a = Clip3(-(1 << (15 - iB)), (1 << (15 - iB)) - 1, a);
    a = a << iB;

    int16_t n = 0;
    if (a != 0)
    {
      n = floorLog2(abs(a) + ((a < 0 ? -1 : 1) - 1) / 2) - 5;
    }

    iShift = (iShift + iB) - n;
    a = a >> n;
#if JVET_AJ0237_INTERNAL_12BIT
    b = int(avgY - ((a * avgX) >> iShift));
#else
    b = avgY - ((a * avgX) >> iShift);
#endif
  }
}
#endif


#if JVET_AK0059_MDIP
void IntraPrediction::deriveMdipSorted(const PredictionUnit& pu, int* list, int& sortedSize, int iStartIdx)
{
  SizeType uiWidth = pu.lwidth();
  SizeType uiHeight = pu.lheight();
  const CompArea area = pu.Y();
  int channelBitDepth = pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA);

  int      iCurX = pu.lx();
  int      iCurY = pu.ly();
  int      iRefX = -1, iRefY = -1;
  uint32_t uiRefWidth = 0, uiRefHeight = 0;
  int      iTempWidth = 1, iTempHeight = 1;

  TemplateType eTempType = CU::deriveTimdRefType(iCurX, iCurY, uiWidth, uiHeight, iTempWidth, iTempHeight, iRefX,
    iRefY, uiRefWidth, uiRefHeight);

  uint32_t      uiRealW2   = uiRefWidth + (eTempType == TemplateType::LEFT_NEIGHBOR ? iTempWidth : 0);
  uint32_t      uiRealH2   = uiRefHeight + (eTempType == TemplateType::ABOVE_NEIGHBOR ? iTempHeight : 0);
  const UnitArea localUnitArea(pu.chromaFormat, Area(0, 0, uiRealW2, uiRealH2));

  PelBuf tempBuffer = m_tempBuffer[0].getBuf(localUnitArea.Y());
  ptrdiff_t uiPredStride = tempBuffer.stride;
  Pel *piPred = tempBuffer.buf;

  if (eTempType == TemplateType::NO_NEIGHBOR)
  {
    return;
  }

  const CodingStructure& cs = *pu.cs;
  m_ipaParam.multiRefIndex = iTempWidth;

  Pel* piOrg = cs.picture->getRecoBuf( area ).buf;
  ptrdiff_t iOrgStride = cs.picture->getRecoBuf( area ).stride;
  piOrg += (iRefY - iCurY) * iOrgStride + (iRefX - iCurX);

  DistParam distParamSad[2];   // above, left
  distParamSad[0].applyWeight = false;
  distParamSad[0].useMR = false;
  distParamSad[1].applyWeight = false;
  distParamSad[1].useMR = false;

  if (eTempType == TemplateType::LEFT_ABOVE_NEIGHBOR)
  {
    m_timdSatdCost->setTimdDistParam(distParamSad[0], piOrg + iTempWidth, piPred + iTempWidth, iOrgStride,
                                     uiPredStride, channelBitDepth, COMPONENT_Y, uiWidth, iTempHeight, 0, 1,
                                     false);   // Use HAD (SATD) cost
    m_timdSatdCost->setTimdDistParam(distParamSad[1], piOrg + iTempHeight * iOrgStride,
                                     piPred + iTempHeight * uiPredStride, iOrgStride, uiPredStride, channelBitDepth,
                                     COMPONENT_Y, iTempWidth, uiHeight, 0, 1, false);   // Use HAD (SATD) cost
  }
  else if (eTempType == TemplateType::LEFT_NEIGHBOR)
  {
    m_timdSatdCost->setTimdDistParam(distParamSad[1], piOrg, piPred, iOrgStride, uiPredStride, channelBitDepth,
                                     COMPONENT_Y, iTempWidth, uiHeight, 0, 1, false);
  }
  else if (eTempType == TemplateType::ABOVE_NEIGHBOR)
  {
    m_timdSatdCost->setTimdDistParam(distParamSad[0], piOrg, piPred, iOrgStride, uiPredStride, channelBitDepth,
                                     COMPONENT_Y, uiWidth, iTempHeight, 0, 1, false);
  }
  initTimdIntraPatternLuma(*pu.cu, area, eTempType != TemplateType::ABOVE_NEIGHBOR ? iTempWidth : 0,
    eTempType != TemplateType::LEFT_NEIGHBOR ? iTempHeight : 0, uiRefWidth, uiRefHeight);

  uint32_t uiRealW = uiRefWidth + (eTempType == TemplateType::LEFT_NEIGHBOR ? iTempWidth : 0);
  uint32_t uiRealH = uiRefHeight + (eTempType == TemplateType::ABOVE_NEIGHBOR ? iTempHeight : 0);

  uint64_t uiBestCost = MAX_UINT64;
  int      iBestMode = list[0];

  for (int i = iStartIdx; i < sortedSize; i++)
  {
    uint64_t uiCost = 0;
    int      iMode = list[i];

    if (eTempType == TemplateType::LEFT_NEIGHBOR && iMode > 34)
    {
      continue;
    }
    else if (eTempType == TemplateType::ABOVE_NEIGHBOR && iMode < 34)
    {
      continue;
    }

    if (iMode > DC_IDX)
    {
      iMode = MAP67TO131(iMode);
    }
    initPredTimdIntraParams(pu, area, iMode);
    predTimdIntraAng(COMPONENT_Y, pu, iMode, piPred, uiPredStride, uiRealW, uiRealH, eTempType,
      (eTempType == TemplateType::ABOVE_NEIGHBOR) ? 0 : iTempWidth,
      (eTempType == TemplateType::LEFT_NEIGHBOR) ? 0 : iTempHeight);

    if (eTempType == TemplateType::LEFT_ABOVE_NEIGHBOR)
    {
      uiCost += distParamSad[0].distFunc(distParamSad[0]);
      uiCost += distParamSad[1].distFunc(distParamSad[1]);
    }
    else if (eTempType == TemplateType::LEFT_NEIGHBOR)
    {
      uiCost = distParamSad[1].distFunc(distParamSad[1]);
    }
    else if (eTempType == TemplateType::ABOVE_NEIGHBOR)
    {
      uiCost += distParamSad[0].distFunc(distParamSad[0]);
    }
    else
    {
      CHECK((eTempType <= TemplateType::NO_NEIGHBOR) || (eTempType > TemplateType::LEFT_ABOVE_NEIGHBOR),"Wrong template type" );
    }


    if (uiCost < uiBestCost)
    {
      iBestMode = list[i];
      uiBestCost = uiCost;

      if(uiBestCost == 0)
      {
        break;
      }
    }
  }
  list[0] = iBestMode;
}

void IntraPrediction::deriveMdipMode(const CPelBuf &recoBuf, const CompArea &area, CodingUnit &cu, bool useExcludingMode)
{
  cu.mdipMode = -1;

  const CodingStructure  &cs = *cu.cs;
  const SPS             &sps = *cs.sps;
  const PreCalcValues   &pcv = *cs.pcv;
  const ChannelType   chType = toChannelType(area.compID);

  const Pel *pReco = recoBuf.buf;
  const uint32_t uiWidth = area.width;
  const uint32_t uiHeight = area.height;
  const ptrdiff_t iStride = recoBuf.stride;
  const int predSize = (uiWidth << 1);
  const int predHSize = (uiHeight << 1);

  const bool noShift = pcv.noChroma2x2 && uiWidth == 4; // don't shift on the lowest level (chroma not-split)
  const int  unitWidth = pcv.minCUWidth >> (noShift ? 0 : getComponentScaleX(area.compID, sps.getChromaFormatIdc()));
  const int  unitHeight = pcv.minCUHeight >> (noShift ? 0 : getComponentScaleY(area.compID, sps.getChromaFormatIdc()));

  const int  totalAboveUnits = (predSize + (unitWidth - 1)) / unitWidth;
  const int  totalLeftUnits = (predHSize + (unitHeight - 1)) / unitHeight;
  const int  totalUnits = totalAboveUnits + totalLeftUnits + 1; //+1 for top-left
  const int  numAboveUnits = std::max<int>(uiWidth / unitWidth, 1);
  const int  numLeftUnits = std::max<int>(uiHeight / unitHeight, 1);
  const int  numAboveRightUnits = totalAboveUnits - numAboveUnits;
  const int  numLeftBelowUnits = totalLeftUnits - numLeftUnits;

  CHECK(numAboveUnits <= 0 || numLeftUnits <= 0 || numAboveRightUnits <= 0 || numLeftBelowUnits <= 0, "Size not supported");

  // ----- Step 1: analyze neighborhood -----
  const Position posLT = area;

  bool  neighborFlags[4 * MAX_NUM_PART_IDXS_IN_CTU_WIDTH + 1];
  memset(neighborFlags, 0, totalUnits);

  int numIntraAbove = isAboveAvailable(cu, chType, posLT, numAboveUnits, unitWidth, (neighborFlags + totalLeftUnits + 1));
  int numIntraLeft = isLeftAvailable(cu, chType, posLT, numLeftUnits, unitHeight, (neighborFlags + totalLeftUnits - 1));
  int numIntraAboveRight = isAboveRightAvailable(cu, chType, area.topRight(), numAboveRightUnits, unitWidth, neighborFlags + totalLeftUnits + 1 + numAboveUnits);
  int numIntraBottomLeft = isBelowLeftAvailable(cu, chType, area.bottomLeft(), numLeftBelowUnits, unitHeight, neighborFlags + totalLeftUnits - 1 - numLeftUnits);

  // ----- Step 2: build histogram of gradients -----
  int histogram[NUM_LUMA_MODE] = { 0 };
  int histogramTop[NUM_LUMA_MODE] = { 0 };
  int histogramLeft[NUM_LUMA_MODE] = { 0 };
  int histogramTopLeft[NUM_LUMA_MODE] = { 0 };

  const int edgeOperatorSizeIdx = static_cast<int>(use2x2EdgeOperator(area));
  const int recoLineOffset      = edgeOperatorSizeIdx == 1 ? 0 : 1;

  if(uiWidth * uiHeight <= 128)
  {
    if (numIntraLeft)
    {
      const uint32_t uiHeightLeft = (numIntraLeft + numIntraBottomLeft) * unitHeight - recoLineOffset - (!numIntraAbove ? 1 : 0);
      const Pel *pRecoLeft = pReco - 1 - recoLineOffset + iStride * (!numIntraAbove ? 1 : 0);
      buildHistogram(pRecoLeft, iStride, uiHeightLeft, 1, histogramLeft, 1
#if JVET_AK0217_INTRA_MTSS
        , false
#endif
        , edgeOperatorSizeIdx);
    }
    if (numIntraAbove)
    {
      const uint32_t uiWidthAbove = (numIntraAbove + numIntraAboveRight) * unitWidth - recoLineOffset - (!numIntraLeft ? 1 : 0);
      const Pel *pRecoAbove = pReco - iStride * (1 + recoLineOffset) + (!numIntraLeft ? 1 : 0);
      buildHistogram(pRecoAbove, iStride, 1, uiWidthAbove, histogramTop, 2
#if JVET_AK0217_INTRA_MTSS
        , false
#endif
        , edgeOperatorSizeIdx);
    }
    if (numIntraLeft && numIntraAbove)
    {
      const Pel* pRecoAboveLeft = pReco - 1 - recoLineOffset - iStride * (1 + recoLineOffset);
      if (edgeOperatorSizeIdx == 1)
      {
        buildHistogram(pRecoAboveLeft, iStride, 1, 1, histogramTopLeft, 0
#if JVET_AK0217_INTRA_MTSS
          , false
#endif
          , edgeOperatorSizeIdx);
      }
      else
      {
        buildHistogram(pRecoAboveLeft, iStride, 2, 2, histogramTopLeft, 3
#if JVET_AK0217_INTRA_MTSS
          , false
#endif
          , edgeOperatorSizeIdx);
      }
    }
  }
  else
  {
    if (numIntraLeft)
    {
      const uint32_t uiHeightLeft = (numIntraLeft + numIntraBottomLeft) * unitHeight - recoLineOffset - (!numIntraAbove ? 1 : 0);
      const Pel *pRecoLeft = pReco - 2 - recoLineOffset + iStride * (!numIntraAbove ? 1 : 0);
      buildHistogram(pRecoLeft, iStride, uiHeightLeft, 2, histogramLeft, 1
#if JVET_AK0217_INTRA_MTSS
        , false
#endif
        , edgeOperatorSizeIdx);
    }
    if (numIntraAbove)
    {
      const uint32_t uiWidthAbove = (numIntraAbove + numIntraAboveRight) * unitWidth - recoLineOffset - (!numIntraLeft ? 1 : 0);
      const Pel *pRecoAbove = pReco - iStride * (2 + recoLineOffset) + (!numIntraLeft ? 1 : 0);
      buildHistogram(pRecoAbove, iStride, 2, uiWidthAbove, histogramTop, 2
#if JVET_AK0217_INTRA_MTSS
        , false
#endif
        , edgeOperatorSizeIdx);
    }
    if (numIntraLeft && numIntraAbove)
    {
      const Pel* pRecoAboveLeft = pReco - 2 - recoLineOffset - iStride * (2 + recoLineOffset);
      if (edgeOperatorSizeIdx == 1)
      {
        buildHistogram(pRecoAboveLeft, iStride, 2, 2, histogramTopLeft, 0
#if JVET_AK0217_INTRA_MTSS
          , false
#endif
          , edgeOperatorSizeIdx);
      }
      else
      {
        buildHistogram(pRecoAboveLeft, iStride, 3, 3, histogramTopLeft, 3
#if JVET_AK0217_INTRA_MTSS
          , false
#endif
          , edgeOperatorSizeIdx);
      }
    }
  }

  for (int i = 0; i < NUM_LUMA_MODE; i++)
  {
    histogram[i] = histogramTop[i] + histogramLeft[i] + histogramTopLeft[i];
    histogramTop[i] = histogramTop[i] + histogramTopLeft[i];
    histogramLeft[i] = histogramLeft[i] + histogramTopLeft[i];
  }

  int curAmp = 0, curMode = 0;
  bool includedMode[NUM_LUMA_MODE]{ false };

  int mdipAmp[4] = {0};
  int mdipMode[4] = {0};

  for (int i = 0; i < NUM_LUMA_MODE; i++)
  {
    curAmp = histogram[i];
    curMode = i;
    if (curAmp > mdipAmp[0])
    {
      mdipAmp[3]     = mdipAmp[2];
      mdipMode[3]    = mdipMode[2];
      mdipAmp[2]     = mdipAmp[1];
      mdipMode[2]    = mdipMode[1];
      mdipAmp[1]     = mdipAmp[0];
      mdipMode[1]    = mdipMode[0];
      mdipAmp[0]     = curAmp;
      mdipMode[0]    = curMode;
    }
    else if (curAmp > mdipAmp[1])
    {
      mdipAmp[3]   = mdipAmp[2];
      mdipMode[3]  = mdipMode[2];
      mdipAmp[2]   = mdipAmp[1];
      mdipMode[2]  = mdipMode[1];
      mdipAmp[1]   = curAmp;
      mdipMode[1]  = curMode;
    }
    else if (curAmp > mdipAmp[2])
    {
      mdipAmp[3]   = mdipAmp[2];
      mdipMode[3]  = mdipMode[2];
      mdipAmp[2]   = curAmp;
      mdipMode[2]  = curMode;
    }
    else if (curAmp > mdipAmp[3])
    {
      mdipAmp[3]  = curAmp;
      mdipMode[3] = curMode;
    }
  }

  // Left mode
  int mdipAmpLeft[2] = {0};
  int mdipModeLeft[2] = {0};
  for (int i = 0; i < NUM_LUMA_MODE; i++)
  {
    curAmp = histogramLeft[i];
    curMode = i;
    if (curAmp > mdipAmpLeft[0])
    {
      mdipAmpLeft[1]   = mdipAmpLeft[0];
      mdipModeLeft[1]  = mdipModeLeft[0];
      mdipAmpLeft[0]   = curAmp;
      mdipModeLeft[0]  = curMode;
    }
    else if (curAmp > mdipAmpLeft[1])
    {
      mdipAmpLeft[1]   = curAmp;
      mdipAmpLeft[1]   = curMode;
    }
  }

  // Top mode
  int mdipAmpTop[2] = {0};
  int mdipModeTop[2] = {0};
  for (int i = 0; i < NUM_LUMA_MODE; i++)
  {
    curAmp = histogramTop[i];
    curMode = i;
    if (curAmp > mdipAmpTop[0])
    {
      mdipAmpTop[1]   = mdipAmpTop[0];
      mdipModeTop[1]  = mdipModeTop[0];
      mdipAmpTop[0]   = curAmp;
      mdipModeTop[0]  = curMode;
    }
    else if (curAmp > mdipAmpTop[1])
    {
      mdipAmpTop[1]   = curAmp;
      mdipModeTop[1]  = curMode;
    }
  }

  int mdiplist[8] {0};
  int maxCand = 8;
  int numCand = 0;

  for(int i = 0; i < 4; i++)
  {
    if(mdipMode[i] != 0 && numCand < maxCand)
    {
      mdiplist[numCand] = mdipMode[i];
      includedMode[mdiplist[numCand++]] = true;
    }
  }
  for(int i = 0; i < 2; i++)
  {
    if(mdipModeTop[i] != 0 && !includedMode[mdipModeTop[i]] && numCand < maxCand)
    {
      mdiplist[numCand] = mdipModeTop[i];
      includedMode[mdiplist[numCand++]] = true;
    }
  }
  for(int i = 0; i < 2; i++)
  {
    if(mdipModeLeft[i] != 0 && !includedMode[mdipModeLeft[i]] && numCand < maxCand)
    {
      mdiplist[numCand] = mdipModeLeft[i];
      includedMode[mdiplist[numCand++]] = true;
    }
  }

  const int currNumCands = numCand;
  const int offset = NUM_LUMA_MODE - 6;
  const int mod = offset + 3;
  for (int i = 0; i < currNumCands; i++)
  {
    if (mdiplist[i] <= DC_IDX)
    {
      continue;
    }
    for (int deltaAngular = 0; deltaAngular < 2; deltaAngular++)
    {
      if (numCand < maxCand)
      {
        auto mode = ((mdiplist[i] + offset - deltaAngular) % mod) + 2;
        if (!includedMode[mode])
        {
          includedMode[mode] = true;
          mdiplist[numCand++] = mode;
        }
      }

      if (numCand < maxCand)
      {
        auto mode = ((mdiplist[i] - 1 + deltaAngular) % mod) + 2;
        if (!includedMode[mode])
        {
          includedMode[mode] = true;
          mdiplist[numCand++] = mode;
        }
      }
    }
  }

  if(numCand == 0)
  {
    mdiplist[0] = DC_IDX;
    includedMode[DC_IDX] = true;
    numCand++;
  }

  if(numCand >= 2 && uiWidth * uiHeight <= 256)
  {
    deriveMdipSorted(*cu.firstPU, mdiplist, numCand, 0);
  }
  cu.mdipMode = mdiplist[0];

  if(useExcludingMode)
  {
    buildExcludingMode(cu, histogram, includedMode);
  }
}
#endif

#if DIMD
#if JVET_AK0059_MDIP
void IntraPrediction::deriveDimdMode(const CPelBuf& recoBuf, const CompArea& area, CodingUnit& cu, bool useExcludingMode)
#else
void IntraPrediction::deriveDimdMode(const CPelBuf& recoBuf, const CompArea& area, CodingUnit& cu)
#endif
{
  if (!cu.slice->getSPS()->getUseDimd())
  {
    return;
  }

  cu.dimdInfo.dimdIsBlend = false;
  for (int i = 0; i < DIMD_FUSION_NUM; i++)
  {
    cu.dimdInfo.dimdModes[i] = -1;
    cu.dimdInfo.dimdFusionWeight[i] = 0;
  }

  bool useAdaptive = ((cu.cs->slice->getSliceType() != I_SLICE) || (cu.lwidth() * cu.lheight()) >= 128) ? true : false;
  if (useAdaptive)
  {
#if JVET_AK0059_MDIP
    deriveDimdModeAdaptive(recoBuf, area, cu, useExcludingMode);
#else
    deriveDimdModeAdaptive(recoBuf, area, cu);
#endif
    return;
  }

  const CodingStructure& cs     = *cu.cs;
  const SPS&             sps    = *cs.sps;
  const PreCalcValues&   pcv    = *cs.pcv;
  const ChannelType      chType = toChannelType(area.compID);

  const Pel*      pReco     = recoBuf.buf;
  const uint32_t  uiWidth   = area.width;
  const uint32_t  uiHeight  = area.height;
  const ptrdiff_t iStride   = recoBuf.stride;
  const int       predSize  = (uiWidth << 1);
  const int       predHSize = (uiHeight << 1);

  const bool noShift    = pcv.noChroma2x2 && uiWidth == 4;   // don't shift on the lowest level (chroma not-split)
  const int  unitWidth  = pcv.minCUWidth >> (noShift ? 0 : getComponentScaleX(area.compID, sps.getChromaFormatIdc()));
  const int  unitHeight = pcv.minCUHeight >> (noShift ? 0 : getComponentScaleY(area.compID, sps.getChromaFormatIdc()));

  const int totalAboveUnits    = (predSize + (unitWidth - 1)) / unitWidth;
  const int totalLeftUnits     = (predHSize + (unitHeight - 1)) / unitHeight;
  const int totalUnits         = totalAboveUnits + totalLeftUnits + 1;   //+1 for top-left
  const int numAboveUnits      = std::max<int>(uiWidth / unitWidth, 1);
  const int numLeftUnits       = std::max<int>(uiHeight / unitHeight, 1);
  const int numAboveRightUnits = totalAboveUnits - numAboveUnits;
  const int numLeftBelowUnits  = totalLeftUnits - numLeftUnits;

  CHECK(numAboveUnits <= 0 || numLeftUnits <= 0 || numAboveRightUnits <= 0 || numLeftBelowUnits <= 0,
        "Size not supported");

  // ----- Step 1: analyze neighborhood -----
  const Position posLT = area;

  bool neighborFlags[4 * MAX_NUM_PART_IDXS_IN_CTU_WIDTH + 1];
  memset(neighborFlags, 0, totalUnits);

  int numIntraAbove =
    isAboveAvailable(cu, chType, posLT, numAboveUnits, unitWidth, (neighborFlags + totalLeftUnits + 1));
  int numIntraLeft = isLeftAvailable(cu, chType, posLT, numLeftUnits, unitHeight, (neighborFlags + totalLeftUnits - 1));

  // ----- Step 2: build histogram of gradients -----
  int histogram[NUM_LUMA_MODE] = { 0 };

  const int edgeOperatorSizeIdx = static_cast<int>(use2x2EdgeOperator(area));
  const int recoLineOffset      = edgeOperatorSizeIdx == 1 ? 0 : 1;

  if (numIntraLeft)
  {
    const uint32_t uiHeightLeft = numIntraLeft * unitHeight - recoLineOffset - (!numIntraAbove ? 1 : 0);
    const Pel *pRecoLeft = pReco - 1 - recoLineOffset + iStride * (!numIntraAbove ? 1 : 0);
    buildHistogram(pRecoLeft, iStride, uiHeightLeft, 1, histogram, 1
#if JVET_AK0217_INTRA_MTSS
      , false
#endif
      , edgeOperatorSizeIdx);
  }

  if (numIntraAbove)
  {
    const uint32_t uiWidthAbove = numIntraAbove * unitWidth - recoLineOffset - (!numIntraLeft ? 1 : 0);
    const Pel *pRecoAbove = pReco - iStride * (1 + recoLineOffset) + (!numIntraLeft ? 1 : 0);
    buildHistogram(pRecoAbove, iStride, 1, uiWidthAbove, histogram, 2
#if JVET_AK0217_INTRA_MTSS
      , false
#endif
      , edgeOperatorSizeIdx);
  }

  if (numIntraLeft && numIntraAbove)
  {
    const Pel* pRecoAboveLeft = pReco - 1 - recoLineOffset - iStride * (1 + recoLineOffset);
    if (edgeOperatorSizeIdx == 1)
    {
      buildHistogram(pRecoAboveLeft, iStride, 1, 1, histogram, 0
#if JVET_AK0217_INTRA_MTSS
        , false
#endif
        , edgeOperatorSizeIdx);
    }
    else
    {
      buildHistogram(pRecoAboveLeft, iStride, 2, 2, histogram, 3
#if JVET_AK0217_INTRA_MTSS
        , false
#endif
        , edgeOperatorSizeIdx);
    }
  }

#if JVET_AK0059_MDIP
  if(useExcludingMode && !CU::allowMdip(cu))
  {
    bool includedMode[NUM_LUMA_MODE]{ false };
    buildExcludingMode(cu, histogram, includedMode);
  }
#endif

  int amps[DIMD_FUSION_NUM-1] = { 0 };
  int curAmp = 0;
  int modes[DIMD_FUSION_NUM-1] = { 0 };
  int curMode = 0;
  int numPred = (((cu.lwidth() * cu.lheight()) >= 128) ? DIMD_FUSION_NUM : DIMD_FUSION_NUM_SMALL);
  for (int i = 0; i < NUM_LUMA_MODE; i++)
  {
    curAmp = histogram[i];
    curMode = i;
    for (int j = 0; j < numPred - 1; j++)
    {
      if (curAmp > amps[j])
      {
        for (int k = numPred - 2; k > j; k--)
        {
          amps[k] = amps[k - 1];
          modes[k] = modes[k - 1];
        }
        amps[j] = curAmp;
        modes[j] = curMode;
        break;
      }
    }
  }
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
  cu.candModeListForTransform[0] = modes[0];
  cu.candModeListForTransform[1] = modes[1];
#endif
  // ----- Step 3: derive best mode from histogram of gradients -----
  if (modes[0] > DC_IDX && modes[1] <= DC_IDX)
  {
    cu.dimdInfo.dimdModes[0] = modes[0];
    cu.dimdInfo.dimdModes[1] = PLANAR_IDX;
    cu.dimdInfo.dimdFusionWeight[0] = 64 - 21;
    cu.dimdInfo.dimdFusionWeight[1] = 21;
    cu.dimdInfo.dimdIsBlend = true;
    return;
  }
  cu.dimdInfo.dimdModes[0] = modes[0];
  cu.dimdInfo.dimdIsBlend = true;
  cu.dimdInfo.dimdIsBlend &= amps[1] > 0;
  cu.dimdInfo.dimdIsBlend &= modes[1] > DC_IDX;
  cu.dimdInfo.dimdIsBlend &= modes[0] > DC_IDX;
  
  int countBlendMode = 2;

  if( cu.dimdInfo.dimdIsBlend )
  {
    for (int i = 1; i < DIMD_FUSION_NUM - 1; i++)
    {
      if (modes[i] <= DC_IDX)
      {
        continue;
      }
      cu.dimdInfo.dimdModes[i] = modes[i];
      if (cu.dimdInfo.dimdModes[i] != PLANAR_IDX)
      {
        countBlendMode++;
      }
    }
  }
  
  int log2BlendWeight = 6;
  int dimdPlanarWeight = 64/4;
  int sumWeight = (1 << log2BlendWeight);
  if (cu.dimdInfo.dimdIsBlend)
  {
    sumWeight = sumWeight - dimdPlanarWeight;
    int s1 = 0;
    for (int i = 0; i < DIMD_FUSION_NUM - 1; i++)
    {
      s1 = s1 + amps[i];
    }
    int x = floorLog2(s1);
    CHECK(x < 0, "floor log2 value should be no negative");
    int normS1 = (s1 << 4 >> x) & 15;
    int v = g_gradDivTable[normS1] | 8;
    x += (normS1 != 0);
    int shift = x + 3;
    int add = (1 << (shift - 1));
    int iRatio[DIMD_FUSION_NUM - 1] = { 0 };
    for (int i = 0; i < DIMD_FUSION_NUM - 1; i++)
    {
      iRatio[i] = (amps[i] * v * sumWeight + add) >> shift;
      if (amps[i] == 0)
      {
        iRatio[i] = 0;
      }
      if( iRatio[i] > sumWeight )
      {
        iRatio[i] = sumWeight;
      }
      CHECK( iRatio[i] > sumWeight, "Wrong DIMD ratio" );
    }
    
    for (int i = 0; i < countBlendMode - 1; i++)
    {
      cu.dimdInfo.dimdFusionWeight[i] = iRatio[i];
    }
    cu.dimdInfo.dimdModes[countBlendMode - 1] = PLANAR_IDX; // last position is planar
    cu.dimdInfo.dimdFusionWeight[countBlendMode - 1] = dimdPlanarWeight; // last position is planar weight
    
    int sum = 0;
    for (int i = 0; i < DIMD_FUSION_NUM; i++)
    {
      if (cu.dimdInfo.dimdModes[i] != PLANAR_IDX)
      {
        sum += cu.dimdInfo.dimdFusionWeight[i];
      }
    }

    if (sum != sumWeight)
    {
      int d = sum - sumWeight;
      if (d > 0)
      {
        for (int i = DIMD_FUSION_NUM - 1; i >= 0; i--)
        {
          if (cu.dimdInfo.dimdModes[i] <= PLANAR_IDX || d == 0)
          {
            continue;
          }
          int diff = d;
          for (int k = 0; k < diff; k++)
          {
            if (cu.dimdInfo.dimdFusionWeight[i] > 0)
            {
              cu.dimdInfo.dimdFusionWeight[i] -= 1;
              d -= 1;
            }
          }
        }
      }
      else
      {
        for (int i = 0; i < DIMD_FUSION_NUM; i++)
        {
          if (cu.dimdInfo.dimdModes[i] == PLANAR_IDX || d == 0)
          {
            continue;
          }
          int diff = d;
          if (cu.dimdInfo.dimdFusionWeight[i] > 0 && (cu.dimdInfo.dimdFusionWeight[i] + d) < sumWeight)
          {
            for (int k = 0; k < abs(diff); k++)
            {
              if (d == 0)
              {
                break;
              }
              if (cu.dimdInfo.dimdFusionWeight[i] > 0)
              {
                cu.dimdInfo.dimdFusionWeight[i] += 1;
                d += 1;
              }
            }
          }
        }
      }
    }
    sum = 0;
    bool passed = false;
    for (int i = 0; i < countBlendMode; i++)
    {
      if (cu.dimdInfo.dimdFusionWeight[i] == 0 && !passed) {
        passed = true;
        cu.dimdInfo.dimdModes[i] = cu.dimdInfo.dimdModes[countBlendMode - 1];
        cu.dimdInfo.dimdFusionWeight[i] = cu.dimdInfo.dimdFusionWeight[countBlendMode - 1];
        cu.dimdInfo.dimdModes[countBlendMode - 1] = -1;
        cu.dimdInfo.dimdFusionWeight[countBlendMode - 1] = 0;
      }
      if (cu.dimdInfo.dimdModes[i] != PLANAR_IDX)
      {
        sum += cu.dimdInfo.dimdFusionWeight[i];
      }
    }
    CHECK(sum != sumWeight, "Wrong DIMD weights!");
  }
  else
  {
    cu.dimdInfo.dimdFusionWeight[0] = sumWeight;
    for (int i = 1; i < DIMD_FUSION_NUM; i++)
    {
      cu.dimdInfo.dimdFusionWeight[i] = 0;
    }
  }
}

void IntraPrediction::deriveDimdModeAdaptive(const CPelBuf &recoBuf, const CompArea &area, CodingUnit &cu
#if JVET_AK0059_MDIP
  , bool useExcludingMode
#endif
)
{
  if( !cu.slice->getSPS()->getUseDimd() )
  {
    return;
  }

  const CodingStructure  &cs = *cu.cs;
  const SPS             &sps = *cs.sps;
  const PreCalcValues   &pcv = *cs.pcv;
  const ChannelType   chType = toChannelType(area.compID);

  const Pel *pReco = recoBuf.buf;
  const uint32_t uiWidth = area.width;
  const uint32_t uiHeight = area.height;
  const ptrdiff_t iStride = recoBuf.stride;
  const int predSize = uiWidth + 1;
  const int predHSize = uiHeight + 1;

  const bool noShift = pcv.noChroma2x2 && uiWidth == 4; // don't shift on the lowest level (chroma not-split)
  const int  unitWidth = pcv.minCUWidth >> (noShift ? 0 : getComponentScaleX(area.compID, sps.getChromaFormatIdc()));
  const int  unitHeight = pcv.minCUHeight >> (noShift ? 0 : getComponentScaleY(area.compID, sps.getChromaFormatIdc()));

  const int  totalAboveUnits = (predSize + (unitWidth - 1)) / unitWidth;
  const int  totalLeftUnits = (predHSize + (unitHeight - 1)) / unitHeight;
  const int  totalUnits = totalAboveUnits + totalLeftUnits + 1; //+1 for top-left
  const int  numAboveUnits = std::max<int>(uiWidth / unitWidth, 1);
  const int  numLeftUnits = std::max<int>(uiHeight / unitHeight, 1);
  const int  numAboveRightUnits = totalAboveUnits - numAboveUnits;
  const int  numLeftBelowUnits = totalLeftUnits - numLeftUnits;

  CHECK(numAboveUnits <= 0 || numLeftUnits <= 0 || numAboveRightUnits <= 0 || numLeftBelowUnits <= 0, "Size not supported");

  // ----- Step 1: analyze neighborhood -----
  const Position posLT = area;

  bool  neighborFlags[4 * MAX_NUM_PART_IDXS_IN_CTU_WIDTH + 1];
  memset(neighborFlags, 0, totalUnits);
  const int edgeOperatorSizeIdx = static_cast<int>(use2x2EdgeOperator(area));

  int numIntraAbove = isAboveAvailable(cu, chType, posLT, numAboveUnits, unitWidth, (neighborFlags + totalLeftUnits + 1));
  int numIntraLeft = isLeftAvailable(cu, chType, posLT, numLeftUnits, unitHeight, (neighborFlags + totalLeftUnits - 1));
  const int numIntraAboveRight = isAboveRightAvailable(cu, chType, area.topRight(), numAboveRightUnits, unitWidth, neighborFlags + totalLeftUnits + 1 + numAboveUnits);
  const int numIntraBottomLeft = isBelowLeftAvailable(cu, chType, area.bottomLeft(), numLeftBelowUnits, unitHeight, neighborFlags + totalLeftUnits - 1 - numLeftUnits);

  int templateSizeLeft  = numIntraLeft  ? ((numIntraLeft  + numIntraBottomLeft) * unitHeight - 1 - (!numIntraAbove ? 1 : 0)) : 0;
  int templateSizeAbove = numIntraAbove ? ((numIntraAbove + numIntraAboveRight) * unitWidth  - 1 - (!numIntraLeft  ? 1 : 0)) : 0;
  int numIntraAboveExt[MAX_DIMD_TEMPLATE_SIZE >> 2];
  int numIntraLeftExt[MAX_DIMD_TEMPLATE_SIZE >> 2];

  int numIntraAboveRightExt[MAX_DIMD_TEMPLATE_SIZE >> 2];
  int numIntraBottomLeftExt[MAX_DIMD_TEMPLATE_SIZE >> 2];

  bool isAboveLeft[MAX_DIMD_TEMPLATE_SIZE >> 2];
  bool isLeftAbove[MAX_DIMD_TEMPLATE_SIZE >> 2];
  for (int i = 0; i < MAX_DIMD_TEMPLATE_SIZE >> 2; i++)
  {
    numIntraAboveExt[i] = isAboveAvailable(cu, chType, posLT.offset(0, -4*(i)), numAboveUnits, unitWidth, (neighborFlags + totalLeftUnits + 1));
    numIntraLeftExt[i] = isLeftAvailable(cu, chType, posLT.offset(-4*(i), 0), numLeftUnits, unitHeight, (neighborFlags + totalLeftUnits - 1));

    numIntraAboveRightExt[i] = (i > 0 ? 0 : isAboveRightAvailable(cu, chType, area.topRight().offset(0, -4*(i)), numAboveRightUnits, unitWidth, neighborFlags + totalLeftUnits + 1 + numAboveUnits));
    numIntraBottomLeftExt[i] = (i > 0 ? 0 : isBelowLeftAvailable(cu, chType, area.bottomLeft().offset(-4*(i), 0), numLeftBelowUnits, unitHeight, neighborFlags + totalLeftUnits - 1 - numLeftUnits));

    isAboveLeft[i] = isAboveAvailable(cu, chType, posLT.offset(-4*(i) - 1, 0), 1, unitWidth, (neighborFlags + totalLeftUnits + 1));
    isLeftAbove[i] = isLeftAvailable(cu, chType, posLT.offset(0, -4*(i) - 1), 1, unitHeight, (neighborFlags + totalLeftUnits - 1));
  }

  int numIntraAboveLarger = isAboveAvailable(cu, chType, posLT.offset(0, -4), numAboveUnits, unitWidth, (neighborFlags + totalLeftUnits + 1));
  int numIntraLeftLarger = isLeftAvailable(cu, chType, posLT.offset(-4, 0), numLeftUnits, unitHeight, (neighborFlags + totalLeftUnits - 1));
  bool isAboveLeftAvailLargerABV = isAboveLeftAvailable(cu, chType, posLT.offset(0, -4));
  bool isAboveLeftAvailLargerLFT = isAboveLeftAvailable(cu, chType, posLT.offset(-4, 0));
  bool isAboveLeftAvailLargerAL = isAboveLeftAvailable(cu, chType, posLT.offset(-4, -4));
  bool useLargerTmp = cu.lwidth() * cu.lheight() >= 512;

  // ----- Step 2: build histogram of gradients -----
  int histogramTop[NUM_LUMA_MODE] = { 0 };
  int histogramLeft[NUM_LUMA_MODE] = { 0 };

  int histogramTopLeft[NUM_LUMA_MODE] = { 0 };
  int histogram[NUM_LUMA_MODE] = { 0 };
  if (numIntraLeft)
  {
    bool* isExtraAvailable = isAboveLeft;
    uint32_t uiHeightLeftExt[MAX_DIMD_TEMPLATE_SIZE >> 2] = {0};
    int maxLeftTemplate = 0;
    int maxHeightLeft = 0;
    for (int i = 0; i < MAX_DIMD_TEMPLATE_SIZE >> 2; i++)
    {
      if (numIntraLeftExt[i] != 0)
      {
        uiHeightLeftExt[i] = (numIntraLeftExt[i] + numIntraBottomLeftExt[i]) * unitHeight;
        if (uiHeightLeftExt[i] > maxHeightLeft)
        {
          maxHeightLeft = uiHeightLeftExt[i];
        }
        maxLeftTemplate += 4;
      }
      else
      {
        break;
      }
    }
    uint64_t maxAmp = templateSizeLeft * DIMD_MAX_AMP;
    const CodingUnit* cuNeigh = cu.cs->getCURestricted(cu.lumaPos().offset(-1, 0), cu, ChannelType::LUMA);
    if (cuNeigh->lheight() >= cu.lheight() && cuNeigh->lwidth() > 8)
    {
      maxAmp  = maxAmp + (templateSizeLeft * 500);
    }
    const Pel *pRecoLeft = pReco - maxLeftTemplate;
    buildHistogramAdaptive(pRecoLeft, iStride, maxHeightLeft, maxLeftTemplate, uiHeightLeftExt, histogramLeft, 1,  cu.lheight(),cu.lwidth(), templateSizeLeft, isExtraAvailable, maxAmp, edgeOperatorSizeIdx);
  }

  if (numIntraAbove)
  {
    bool* isExtraAvailable = isLeftAbove;
    uint32_t uiWidthAboveExt[MAX_DIMD_TEMPLATE_SIZE >> 2] = {0};
    int maxAboveTemplate = 0;
    int maxWidthAbove = 0;
    for (int i = 0; i < MAX_DIMD_TEMPLATE_SIZE >> 2; i++)
    {
      if (numIntraAboveExt[i] != 0)
      {
        uiWidthAboveExt[i] = (numIntraAboveExt[i] + numIntraAboveRightExt[i]) * unitWidth;
        if (uiWidthAboveExt[i] > maxWidthAbove)
        {
          maxWidthAbove = uiWidthAboveExt[i];
        }
        maxAboveTemplate += 4;
      }
      else
      {
        break;
      }
    }
    uint64_t maxAmp = templateSizeAbove * DIMD_MAX_AMP;
    const CodingUnit* cuNeigh = cu.cs->getCURestricted(cu.lumaPos().offset(0, -1), cu, ChannelType::LUMA);
    if (cuNeigh->lwidth() >= cu.lwidth() && cuNeigh->lheight() > 8)
    {
      maxAmp  = maxAmp + (templateSizeAbove * 500);
    }
    const Pel *pRecoAbove = pReco - iStride * (maxAboveTemplate);
    buildHistogramAdaptive(pRecoAbove, iStride, maxAboveTemplate, maxWidthAbove ,uiWidthAboveExt, histogramTop, 2,  cu.lheight(),cu.lwidth(), templateSizeAbove, isExtraAvailable, maxAmp, edgeOperatorSizeIdx);
  }

  bool useAL = (numIntraLeft && numIntraAbove);
  if (useLargerTmp)
  {
    useAL = (isAboveLeftAvailLargerABV && isAboveLeftAvailLargerLFT && isAboveLeftAvailLargerAL && numIntraAboveLarger && numIntraLeftLarger);
  }
  if (useAL)
  {
    const int offst = useLargerTmp ? 3 : 1;
    const Pel *pRecoAboveLeft = pReco - 1 - offst - iStride * (1 + offst);
    buildHistogram(pRecoAboveLeft, iStride, (1 + offst), (1 + offst), histogramTopLeft, 3);
  }
  for (int i = 0; i < NUM_LUMA_MODE; i++)
  {
    histogram[i] = histogramTop[i] + histogramLeft[i] + histogramTopLeft[i];
  }

#if JVET_AK0059_MDIP
  if(useExcludingMode && !CU::allowMdip(cu) && cu.cs->sps->getUseMdip())
  {
    bool includedMode[NUM_LUMA_MODE]{ false };
    buildExcludingMode(cu, histogram, includedMode);
  }
#endif

  int amp[DIMD_FUSION_NUM-1] = { 0 };
  int curAmp         = 0;
  int mode[DIMD_FUSION_NUM-1] = { 0 };
  int curMode         = 0;
  int numPred = (((cu.lwidth() * cu.lheight()) >= 128) ? DIMD_FUSION_NUM : DIMD_FUSION_NUM_SMALL);
  for (int i = 0; i < NUM_LUMA_MODE; i++)
  {
    curAmp = histogram[i];
    curMode = i;
    for (int j = 0; j < numPred - 1; j++)
    {
      if (curAmp > amp[j])
      {
        for (int k = numPred - 2; k > j; k--)
        {
          amp[k] = amp[k - 1];
          mode[k] = mode[k - 1];
        }
        amp[j] = curAmp;
        mode[j] = curMode;
        break;
      }
    }
  }

#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
  cu.candModeListForTransform[0] = mode[0];
  cu.candModeListForTransform[1] = mode[1];
#endif
  cu.dimdInfo.dimdModes[0] = mode[0];

  cu.dimdInfo.dimdIsBlend = true;
  cu.dimdInfo.dimdIsBlend &= amp[1] > 0;
  cu.dimdInfo.dimdIsBlend &= mode[1] > DC_IDX;
  cu.dimdInfo.dimdIsBlend &= mode[0] > DC_IDX;

  int countBlendMode = 2;

  if( cu.dimdInfo.dimdIsBlend )
  {
    for (int i = 1; i < DIMD_FUSION_NUM - 1; i++)
    {
      if (mode[i] <= DC_IDX)
      {
        continue;
      }
      cu.dimdInfo.dimdModes[i] = mode[i];
      if (cu.dimdInfo.dimdModes[i] != PLANAR_IDX)
      {
        countBlendMode++;
      }
    }
  }

  int log2BlendWeight = 6;
  int dimdPlanarWeight = 64/4;
  int sumWeight = (1 << log2BlendWeight);

  if (cu.dimdInfo.dimdIsBlend)
  {
    int g_gradDivTable[16] = { 0, 7, 6, 5, 5, 4, 4, 3, 3, 2, 2, 1, 1, 1, 1, 0 };
    if (mode[1] == 0)
    {
      cu.dimdInfo.dimdFusionWeight[0] = sumWeight - 21;
      cu.dimdInfo.dimdFusionWeight[1] = 21;
      cu.dimdInfo.dimdFusionWeight[2] = 0;
      cu.dimdInfo.dimdFusionWeight[3] = 0;
      cu.dimdInfo.dimdFusionWeight[4] = 0;
      cu.dimdInfo.dimdFusionWeight[5] = 0;
    }
    else
    {
    sumWeight = sumWeight - dimdPlanarWeight;
    int s1 = 0;
    for (int i = 0; i < DIMD_FUSION_NUM - 1; i++)
    {
      s1 = s1 + amp[i];
    }
    int x = floorLog2(s1);
    CHECK(x < 0, "floor log2 value should be no negative");
    int normS1 = (s1 << 4 >> x) & 15;
    int v = g_gradDivTable[normS1] | 8;
    x += (normS1 != 0);
    int shift = x + 3;
    int add = (1 << (shift - 1));
    int iRatio[DIMD_FUSION_NUM - 1] = { 0 };
    for (int i = 0; i < DIMD_FUSION_NUM - 1; i++)
    {
      iRatio[i] = (amp[i] * v * sumWeight + add) >> shift;
      if (amp[i] == 0)
      {
        iRatio[i] = 0;
      }
      if( iRatio[i] > sumWeight )
      {
        iRatio[i] = sumWeight;
      }
      CHECK( iRatio[i] > sumWeight, "Wrong DIMD ratio" );
    }
    cu.dimdInfo.dimdFusionWeight[0] = iRatio[0];
    int sumWeightReal = iRatio[0];
    int countBlendModeNew = countBlendMode;
    uint32_t lastFilled = 0;
    for (int i = 1; i < countBlendMode - 2; i++)
    {
      cu.dimdInfo.dimdFusionWeight[i] = iRatio[i];
      sumWeightReal += iRatio[i];
      if (iRatio[i] == 0)
      {
        countBlendModeNew--;
      }
      if(sumWeightReal > sumWeight)
      {
        lastFilled = i;
        break;
      }
    }
    if(sumWeightReal > sumWeight)
    {
      for (int i = lastFilled + 1; i <= countBlendMode - 2; i++)
      {
        iRatio[i] = 0;
        cu.dimdInfo.dimdFusionWeight[i] = 0;
        cu.dimdInfo.dimdModes[i] = 0;
        countBlendModeNew--;
      }
    }
    countBlendMode = countBlendModeNew;
    if (sumWeightReal > sumWeight)
    {
      int diff = sumWeightReal - sumWeight;
      for (int j = 0; j < sumWeight; j++)
      {
        for (uint32_t i = lastFilled; i >= 1; i--)
        {
          CHECK( i < 0, "Wrong index" );
          CHECK( i >= DIMD_FUSION_NUM - 1, "Wrong index" );

          iRatio[i] -=1;
          cu.dimdInfo.dimdFusionWeight[i] = iRatio[i];

          if (cu.dimdInfo.dimdFusionWeight[i] == 0)
          {
            CHECK( i < 1, "Wrong index" );
            cu.dimdInfo.dimdModes[i] = 0;
            countBlendMode--;
          }
          diff--;
          if(diff == 0)
          {
            break;
          }
        }
        if(diff == 0)
        {
          break;
        }
      }
    }
    else
    {
      cu.dimdInfo.dimdFusionWeight[countBlendMode - 2] = sumWeight;
      for (int i = 0; i < countBlendMode - 2; i++)
      {
        cu.dimdInfo.dimdFusionWeight[countBlendMode - 2] = cu.dimdInfo.dimdFusionWeight[countBlendMode - 2] - iRatio[i];
        if (cu.dimdInfo.dimdFusionWeight[countBlendMode - 2] == 0)
        {
          countBlendMode--;
        }
      }
    }
    cu.dimdInfo.dimdModes[countBlendMode - 1] = PLANAR_IDX; // last position is planar
    cu.dimdInfo.dimdFusionWeight[countBlendMode - 1] = dimdPlanarWeight; // last position is planar weight
    }
  }
  else
  {
    cu.dimdInfo.dimdFusionWeight[0] = sumWeight;
    for (int i = 1; i < DIMD_FUSION_NUM; i++)
    {
      cu.dimdInfo.dimdFusionWeight[i] = 0;
    }
  }
}

void IntraPrediction::deriveDimdChromaMode(const CPelBuf &recoBufY, const CPelBuf &recoBufCb, const CPelBuf &recoBufCr, const CompArea &areaY, const CompArea &areaCb, const CompArea &areaCr, CodingUnit &cu)
{
  if (!cu.slice->getSPS()->getUseDimd())
  {
    return;
  }

  const CodingStructure  &cs = *cu.cs;
  const SPS             &sps = *cs.sps;
  const PreCalcValues   &pcv = *cs.pcv;

  const Pel *pRecoY = recoBufY.buf;
  const ptrdiff_t iStrideY = recoBufY.stride;

  const Pel *pRecoCb = recoBufCb.buf;
  const uint32_t uiWidthCb = areaCb.width;
  const uint32_t uiHeightCb = areaCb.height;
  const ptrdiff_t iStrideCb = recoBufCb.stride;

  const Pel *pRecoCr = recoBufCr.buf;
  const ptrdiff_t iStrideCr = recoBufCr.stride;

  // get the availability of the neighboring chroma samples
  const int predSize = (uiWidthCb << 1);
  const int predHSize = (uiHeightCb << 1);

  const bool noShift = pcv.noChroma2x2 && uiWidthCb == 4; // don't shift on the lowest level (chroma not-split)
  const int  unitWidth = pcv.minCUWidth >> (noShift ? 0 : getComponentScaleX(areaCb.compID, sps.getChromaFormatIdc()));
  const int  unitHeight = pcv.minCUHeight >> (noShift ? 0 : getComponentScaleY(areaCb.compID, sps.getChromaFormatIdc()));

  const int  totalAboveUnits = (predSize + (unitWidth - 1)) / unitWidth;
  const int  totalLeftUnits = (predHSize + (unitHeight - 1)) / unitHeight;
  const int  totalUnits = totalAboveUnits + totalLeftUnits + 1; //+1 for top-left
  const int  numAboveUnits = std::max<int>(uiWidthCb / unitWidth, 1);
  const int  numLeftUnits = std::max<int>(uiHeightCb / unitHeight, 1);
  const int  numAboveRightUnits = totalAboveUnits - numAboveUnits;
  const int  numLeftBelowUnits = totalLeftUnits - numLeftUnits;

  CHECK(numAboveUnits <= 0 || numLeftUnits <= 0 || numAboveRightUnits <= 0 || numLeftBelowUnits <= 0, "Size not supported");

  const Position posLT = areaCb;

  bool  neighborFlags[4 * MAX_NUM_PART_IDXS_IN_CTU_WIDTH + 1];
  memset(neighborFlags, 0, totalUnits);

  Position pos = posLT.offset(0, -2); // get the availability of the third neighboring row
  int numIntraAbove = isAboveAvailable(cu, ChannelType::CHROMA, pos, numAboveUnits, unitWidth, (neighborFlags + totalLeftUnits + 1));
  pos = posLT.offset(-2, 0); // get the availability of the third neighboring column
  int numIntraLeft = isLeftAvailable(cu, ChannelType::CHROMA, pos, numLeftUnits, unitHeight, (neighborFlags + totalLeftUnits - 1));

  int piHistogram[NUM_LUMA_MODE] = { 0 };

  if (numIntraLeft)
  {
    uint32_t uiHeightLeftY = ((numIntraLeft * unitHeight) << getChannelTypeScaleY(ChannelType::CHROMA, sps.getChromaFormatIdc())) - 1 - (!numIntraAbove ? 1 : 0);
    uint32_t uiHeightLeftC = numIntraLeft * unitHeight - 1 - (!numIntraAbove ? 1 : 0);
    const Pel *pRecoLeftY = pRecoY - 2 + iStrideY * (!numIntraAbove ? 1 : 0);
    const Pel *pRecoLeftCb = pRecoCb - 2 + iStrideCb * (!numIntraAbove ? 1 : 0);
    const Pel *pRecoLeftCr = pRecoCr - 2 + iStrideCr * (!numIntraAbove ? 1 : 0);
    buildHistogram(pRecoLeftY, iStrideY, uiHeightLeftY, 1, piHistogram, 1);
    buildHistogram(pRecoLeftCb, iStrideCb, uiHeightLeftC, 1, piHistogram, 1);
    buildHistogram(pRecoLeftCr, iStrideCr, uiHeightLeftC, 1, piHistogram, 1);
  }
  if (numIntraAbove)
  {
    uint32_t uiWidthAboveY = ((numIntraAbove * unitWidth) << getChannelTypeScaleX(ChannelType::CHROMA, sps.getChromaFormatIdc())) - 1 - (!numIntraLeft ? 1 : 0);  
    uint32_t uiWidthAboveC = numIntraAbove * unitWidth - 1 - (!numIntraLeft ? 1 : 0);
    const Pel *pRecoAboveY = pRecoY - iStrideY * 2 + (!numIntraLeft ? 1 : 0);
    const Pel *pRecoAboveCb = pRecoCb - iStrideCb * 2 + (!numIntraLeft ? 1 : 0);
    const Pel *pRecoAboveCr = pRecoCr - iStrideCr * 2 + (!numIntraLeft ? 1 : 0);
    buildHistogram(pRecoAboveY, iStrideY, 1, uiWidthAboveY, piHistogram, 2);
    buildHistogram(pRecoAboveCb, iStrideCb, 1, uiWidthAboveC, piHistogram, 2);
    buildHistogram(pRecoAboveCr, iStrideCr, 1, uiWidthAboveC, piHistogram, 2);
  }
  if (numIntraLeft && numIntraAbove)
  {
    const Pel *pRecoAboveLeftY = pRecoY - 2 - iStrideY * 2;
    const Pel *pRecoAboveLeftCb = pRecoCb - 2 - iStrideCb * 2;
    const Pel *pRecoAboveLeftCr = pRecoCr - 2 - iStrideCr * 2;
    buildHistogram(pRecoAboveLeftY, iStrideY, 2, 2, piHistogram, 3);
    buildHistogram(pRecoAboveLeftCb, iStrideCb, 2, 2, piHistogram, 3);
    buildHistogram(pRecoAboveLeftCr, iStrideCr, 2, 2, piHistogram, 3);
  }

  int firstAmp = 0, secondAmp = 0, curAmp = 0;
  int firstMode = 0, secondMode = 0, curMode = 0;

  for (int i = 0; i < NUM_LUMA_MODE; i++)
  {
    curAmp = piHistogram[i];
    curMode = i;
    if (curAmp > firstAmp)
    {
      secondAmp = firstAmp;
      secondMode = firstMode;
      firstAmp = curAmp;
      firstMode = curMode;
    }
    else
    {
      if (curAmp > secondAmp)
      {
        secondAmp = curAmp;
        secondMode = curMode;
      }
    }
  }

  cu.dimdChromaMode = firstMode;
  int dmMode = PU::getCoLocatedIntraLumaMode(*cu.firstPU);
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  if (dmMode == PNN_IDX)
  {
    dmMode = PU::getCoLocatedIdxRepresentationPnn(*cu.firstPU);
  }
#endif
  if (dmMode == firstMode)
  {
    cu.dimdChromaMode = secondMode;
    if (firstMode == secondMode)
    {
      cu.dimdChromaMode = DC_IDX;
    }
  }

#if JVET_AH0136_CHROMA_REORDERING
  if (cu.cs->sps->getUseChromaReordering() && CS::isDualITree(*cu.cs) && cu.slice->isIntra())
  {
    int amp[DIMD_FUSION_NUM - 1] = { 0 };
    curAmp = 0;
    int mode[DIMD_FUSION_NUM - 1] = { 0 };
    curMode = 0;
    for (int i = 0; i < NUM_LUMA_MODE; i++)
    {
      curAmp = piHistogram[i];
      curMode = i;
      for (int j = 0; j < DIMD_FUSION_NUM - 1; j++)
      {
        if (curAmp > amp[j])
        {
          for (int k = DIMD_FUSION_NUM - 2; k > j; k--)
          {
            amp[k] = amp[k - 1];
            mode[k] = mode[k - 1];
          }
          amp[j] = curAmp;
          mode[j] = curMode;
          break;
        }
      }
    }

    for (int i = 0; i < DIMD_FUSION_NUM - 1; i++)
    {
      cu.dimdChromaModes[i] = mode[i];
    }
  }
#endif
}

void IntraPrediction::geneChromaFusionPred(const ComponentID compId, PelBuf &piPred, const PredictionUnit &pu)
{
  int width = piPred.width;
  int height = piPred.height;
  const UnitArea localUnitArea(pu.chromaFormat, Area(0, 0, width, height));

  PelBuf predLmBuffer = m_tempBuffer[0].getBuf(localUnitArea.Y());
  PredictionUnit pu2 = pu;

#if MMLM
  pu2.intraDir[ChannelType::CHROMA] = MMLM_CHROMA_IDX;
#else
  pu2.intraDir[ChannelType::CHROMA] = LM_CHROMA_IDX;
#endif

  const CompArea &area = pu2.blocks[compId];

#if CCCM_CHROMA_FUSION
  if (pu.cs->slice->isIntra())
  {
    const int  bitDepth = pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA);
    static int                        modelThr       = 0;
    static CccmModel cccmModelCb[2] = { CccmModel( CCCM_NUM_PARAMS, bitDepth), CccmModel( CCCM_NUM_PARAMS, bitDepth) };
    static CccmModel cccmModelCr[2] = { CccmModel( CCCM_NUM_PARAMS, bitDepth), CccmModel( CCCM_NUM_PARAMS, bitDepth) };

    if (compId == COMPONENT_Cb)
    {
      pu2.cccmFlag = 1;
      xGetLumaRecPixels(pu2, area);
      modelThr = xCccmCalcRefAver(pu2);
      xCccmCalcModels(pu2, cccmModelCb[0], cccmModelCr[0], 1, modelThr);
      xCccmCalcModels(pu2, cccmModelCb[1], cccmModelCr[1], 2, modelThr);
    }

    xCccmApplyModel(pu2, compId, compId == COMPONENT_Cb ? cccmModelCb[0] : cccmModelCr[0], 1, modelThr, predLmBuffer);
    xCccmApplyModel(pu2, compId, compId == COMPONENT_Cb ? cccmModelCb[1] : cccmModelCr[1], 2, modelThr, predLmBuffer);
  }
  else
  {
#endif
  xGetLumaRecPixels(pu2, area);
  predIntraChromaLM(compId, predLmBuffer, pu2, area, pu2.intraDir[ChannelType::CHROMA]);
#if CCCM_CHROMA_FUSION
  }
#endif

#if JVET_AD0188_CCP_MERGE
  const_cast<PredictionUnit&>(pu).curCand = pu2.curCand;
  const_cast<PredictionUnit &>(pu).curCand.type = CCP_TYPE_CCLM;
  if (PU::isMultiModeLM(pu2.intraDir[ChannelType::CHROMA]))
  {
    const_cast<PredictionUnit&>(pu).curCand.type |= CCP_TYPE_MMLM;
  }
#endif


  Pel *pelPred = piPred.buf;
  Pel *pelLm = predLmBuffer.buf;
  int  w0 = 2;
  int  w1 = 2;
  int  shift = 2;

  if (pu.cs->slice->isIntra())
  {
    const Position posBL = pu.Cb().bottomLeft();
    const Position posTR = pu.Cb().topRight();
    const PredictionUnit *neigh0 = pu.cs->getPURestricted(posBL.offset(-1, 0), pu, ChannelType::CHROMA);
    const PredictionUnit *neigh1 = pu.cs->getPURestricted(posTR.offset(0, -1), pu, ChannelType::CHROMA);
    bool isNeigh0LM = neigh0 && PU::isLMCMode(neigh0->intraDir[ChannelType::CHROMA]);
    bool isNeigh1LM = neigh1 && PU::isLMCMode(neigh1->intraDir[ChannelType::CHROMA]);

    if (isNeigh0LM && isNeigh1LM)
    {
      w0 = 1; w1 = 3;
    }
    else if (!isNeigh0LM && !isNeigh1LM)
    {
      w0 = 3; w1 = 1;
    }
  }

  m_twoPredBlending(pelPred, piPred.stride, pelLm, predLmBuffer.stride, w0, w1, width, height, shift);
}

  void IntraPrediction::deriveObicMode( CodingUnit &cu )
  {
/* -------------------------------------------------------------------
    Step 1: Collect adjacent neighbour cands
    Step 2: Collect non-adjacent neighbour cands
    Step 3: Sort neighbours by distance
    Step 4: Build Histogram of oCcurrence (HoC) from remaining neighbours
    Step 5: Get top 6 amplitudes from the HoC
    Step 6: Compute the fusion weights from amplitudes and store in CU
    ---------------------------------------------------------------------- */
    cu.obicInfo.obicIsBlend = false;
    for (int i = 0; i < OBIC_FUSION_NUM; i++)
    {
      cu.obicInfo.obicModes[i] = -1;
      cu.obicInfo.obicFusionWeight[i] = 0;
    }
    
    int histogram[NUM_LUMA_MODE];
    for (int i = 0; i < NUM_LUMA_MODE; i++)
    {
      histogram[i] = 0;
    }
    const int step = 4;
    static_vector<const CodingUnit*, MAX_CU_MAP> cuNeighbours;
    /* -----------------------------------------------------------------
    ----------- Step 1: Collect adjacent neighbour cands ---------------
    ----------------------------------------------------------------- */
    const CodingUnit *cuLeft = nullptr;
    const CodingUnit *cuTop = nullptr;
    for (int i = 0; i <= cu.lheight() && cu.lx(); i += step)
    {
      cuLeft = cu.cs->getCURestricted(cu.lumaPos().offset(-1, i), cu, ChannelType::LUMA);
      CU::checkObicEligiblity(cuLeft, cuNeighbours);
    }

    for (int i = 0; i <= cu.lwidth() && cu.ly(); i += step)
    {
      cuTop = cu.cs->getCURestricted(cu.lumaPos().offset(i, -1), cu, ChannelType::LUMA);
      CU::checkObicEligiblity(cuTop, cuNeighbours);
    }

    const CodingUnit* cuNeighbour = cu.cs->getCURestricted(cu.lumaPos().offset(-1, -1), cu, ChannelType::LUMA);
    CU::checkObicEligiblity(cuNeighbour, cuNeighbours);

    const CodingUnit *cuLeft2 = cuLeft ? cu.cs->getCURestricted(cuLeft->lumaPos().offset(cuLeft->lwidth() - 1, cuLeft->lheight()), cu, ChannelType::LUMA) : NULL;
    const CodingUnit *cuTop2 = cuTop ? cu.cs->getCURestricted(cuTop->lumaPos().offset(cuTop->lwidth(), cuTop->lheight() - 1), cu, ChannelType::LUMA) : NULL;
    cuNeighbour = cuLeft2;
    CU::checkObicEligiblity(cuNeighbour, cuNeighbours);

    cuNeighbour = cuTop2;
    CU::checkObicEligiblity(cuNeighbour, cuNeighbours);
      
    cuNeighbour = cuLeft2 ? cu.cs->getCURestricted(cuLeft2->lumaPos().offset(cuLeft2->lwidth() - 1, cuLeft2->lheight()), cu, ChannelType::LUMA) : NULL;
    CU::checkObicEligiblity(cuNeighbour, cuNeighbours);
    
    cuNeighbour = cuTop2 ? cu.cs->getCURestricted(cuTop2->lumaPos().offset(cuTop2->lwidth(), cuTop2->lheight() - 1), cu, ChannelType::LUMA) : NULL;
    CU::checkObicEligiblity(cuNeighbour, cuNeighbours);
    
    /* -----------------------------------------------------------------
    ---------- Step 2: Collect non-adjacent neighbour cands-------------
    ----------------------------------------------------------------- */
    for (const CodingUnit *nonAdjacentNeighbour : CU::nonAdjacentNeighbours(cu))
    {
      CU::checkObicEligiblity(nonAdjacentNeighbour, cuNeighbours);
    }

    size_t numNeighbors = cuNeighbours.size();
    if (!numNeighbors)
    {
      return;
    }
    /* -----------------------------------------------------------------
    ---------------- Step 3: Sort neighbours by distance ---------------
    ----------------------------------------------------------------- */

    int limitMaxNeigh = 20;
    bool useNeighbour[MAX_CU_MAP];
    int  neighboursInDistOrder[MAX_CU_MAP];
    int  dists[MAX_CU_MAP];
    for (int i = 0; i < MAX_CU_MAP; i++)
    {
      useNeighbour[i] = false;
      neighboursInDistOrder[i] = 0;
      dists[i] = 0;
    }
    for (int i = 0; i < numNeighbors; i++)
    {
      dists[i] = MAX_INT;
    }
    int numToMix = 0;
    for (int i = 0; i < numNeighbors; i++)
    {
      useNeighbour[i] = (cuNeighbours[i] != nullptr);
      if (useNeighbour[i])
      {
        for (int j = i-1; j >= 0; j--)
        {
          if (!useNeighbour[j])
          {
            continue;
          }
          useNeighbour[i] &= (cuNeighbours[i]->lx() != cuNeighbours[j]->lx() || cuNeighbours[i]->ly() != cuNeighbours[j]->ly());
        }
      }
      int curNeigh = i;
      int curDist = (useNeighbour[i] ? abs( (int)(cu.lx()) - (int)(cuNeighbours[i]->lx())) + abs( (int)(cu.ly()) - (int)(cuNeighbours[i]->ly())) : 0);
      
      for (int j = 0; j < MAX_CU_MAP; j++)
      {
        if (curDist < dists[j])
        {
          for (int k = MAX_CU_MAP - 1; k > j; k--)
          {
            dists[k] = dists[k - 1];
            neighboursInDistOrder[k] = neighboursInDistOrder[k - 1];
          }
          dists[j] = curDist;
          neighboursInDistOrder[j] = curNeigh;
          break;
        }
      }
    }
    for (int i = 0; i < numNeighbors; i++)
    {
      int j = neighboursInDistOrder[i];
      if (limitMaxNeigh > 0 && numToMix >= limitMaxNeigh)
      {
        useNeighbour[j] = false;
        continue;
      }
      if (useNeighbour[j])
      {
        numToMix ++;
      }
    }
    
     /* -----------------------------------------------------------------
     --------------------------- Step 4: --------------------------------
     ---------------- Build Histogram of oCcurrence (HoC) ---------------
     --------------------- from remaining neighbours --------------------
     ----------------------------------------------------------------- */


    for (int i = 0; i < MAX_CU_MAP; i++)
    {
      if (!useNeighbour[i])
      {
        continue;
      }
      int numSamples = cuNeighbours[i]->lumaSize().width * cuNeighbours[i]->lumaSize().height;

      if (cuNeighbours[i]->dimdFlag && !cuNeighbours[i]->obicFlag)
      {
        for (int idx = 0; idx < DIMD_FUSION_NUM; idx++)
        {
          int m = cuNeighbours[i]->dimdInfo.dimdModes[idx];
          if (m >= 0 && m < NUM_LUMA_MODE && cuNeighbours[i]->dimdInfo.dimdFusionWeight[idx] > 0)
          {
            histogram[m] += numSamples;
          }
        }
      }
      else if (cuNeighbours[i]->dimdFlag && cuNeighbours[i]->obicFlag)
      {
        for (int idx = 0; idx < OBIC_FUSION_NUM; idx++)
        {
          int m = cuNeighbours[i]->obicInfo.obicModes[idx];
          if (m >= 0 && cuNeighbours[i]->obicInfo.obicFusionWeight[idx] > 0)
          {
            histogram[m] += numSamples;
          }
        }
      }
#if TIMD
      else if (cuNeighbours[i]->timdFlag && !cuNeighbours[i]->timdMrg)
      {
        for (int idx = 0; idx < TIMD_FUSION_NUM; idx++)
        {
          int m = MAP131TO67(cuNeighbours[i]->timdInfo.modes[idx]);
          if (m >= 0 && cuNeighbours[i]->timdInfo.weights[idx] > 0)
          {
            histogram[m] += numSamples;
          }
        }
      }
      else if (cuNeighbours[i]->timdFlag && cuNeighbours[i]->timdMrg)
      {
        for (int idx = 0; idx < TIMD_FUSION_NUM; idx++)
        {
          int m = MAP131TO67(cuNeighbours[i]->timdMrgList[cuNeighbours[i]->timdMrg - 1].modes[idx]);
          if (m >= 0 && cuNeighbours[i]->timdMrgList[cuNeighbours[i]->timdMrg - 1].weights[idx] > 0)
          {
            histogram[m] += numSamples;
          }
        }
      }
#endif
#if SGPM
      else if (cuNeighbours[i]->sgpmFlag)
      {
#if JVET_AG0152_SGPM_ITMP_IBC
        int m1 = cuNeighbours[i]->sgpmList[cuNeighbours[i]->sgpmIdx].mode0>SGPM_BV_START_IDX ? PLANAR_IDX : cuNeighbours[i]->sgpmList[cuNeighbours[i]->sgpmIdx].mode0;
        int m2 = cuNeighbours[i]->sgpmList[cuNeighbours[i]->sgpmIdx].mode1>SGPM_BV_START_IDX ? PLANAR_IDX : cuNeighbours[i]->sgpmList[cuNeighbours[i]->sgpmIdx].mode1;
#else
        int m1 = cuNeighbours[i]->sgpmList[cuNeighbours[i]->sgpmIdx].mode0;
        int m2 = cuNeighbours[i]->sgpmList[cuNeighbours[i]->sgpmIdx].mode1;
#endif
        if (m1 >= 0 && m1 < NUM_LUMA_MODE)
        {
          histogram[m1] += numSamples;
        }
        if (m2 >= 0 && m2 < NUM_LUMA_MODE)
        {
          histogram[m2] += numSamples;
        }
      }
#endif
#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST
      else if (cuNeighbours[i]->tmpFlag && cu.slice->getSliceType() != I_SLICE)
      {
        int m = cuNeighbours[i]->intraTmpDimdMode;
#if JVET_AK0056_WEIGHTED_OBIC
        histoLocDep[m][0] += numSamples;
#else
        histogram[m] += numSamples;
#endif
      }
#endif
#if TMRL
      else if (cuNeighbours[i]->tmrlFlag)
      {
        const int m = MAP131TO67(cuNeighbours[i]->firstPU->intraDir[ChannelType::LUMA]);
        histogram[m] += numSamples;
      }
#endif
#if EIP
      else if (cuNeighbours[i]->eipFlag && cu.slice->getSliceType() != I_SLICE)
      {
        int m = cuNeighbours[i]->eipModel.eipDimdMode;
        histogram[m] += numSamples;
      }
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
      else if (cuNeighbours[i]->firstPU->intraDir[ChannelType::LUMA] == PNN_IDX)
      {
        const int m = cuNeighbours[i]->indicesRepresentationPnn[COMPONENT_Y][0];
#if JVET_AK0056_WEIGHTED_OBIC
        histoLocDep[m][0] += numSamples;
#else
        histogram[m] += numSamples;
#endif
      }
#endif
      else if (CU::isIntra(*cuNeighbours[i]) && !cuNeighbours[i]->mipFlag && !CU::isIBC(*cuNeighbours[i]) && !CU::isPLT(*cuNeighbours[i])
#if INTRA_TMP
        && !cuNeighbours[i]->tmpFlag
#endif
#if EIP
        && !cuNeighbours[i]->eipFlag
#endif
        )
      {
        int m = cuNeighbours[i]->firstPU->intraDir[ChannelType::LUMA];
        histogram[m] += numSamples;
      }
    }

    // Penalize Dimd modes to impose diversity between OBIC and DIMD
    if (cu.dimdInfo.dimdModes[0] >= 0 && cu.dimdInfo.dimdModes[0] < NUM_LUMA_MODE)
    {
      histogram[cu.dimdInfo.dimdModes[0]] >>= 1;
    }
    if (cu.dimdInfo.dimdIsBlend && cu.dimdInfo.dimdModes[1] >= 0 && cu.dimdInfo.dimdModes[1] < NUM_LUMA_MODE && cu.dimdInfo.dimdFusionWeight[1] > 0)
    {
      histogram[cu.dimdInfo.dimdModes[1]] >>= 1;
    }
    
  /* -----------------------------------------------------------------
  ------------------- Step 5: Get top 6 amplitudes -------------------
  -------------------------- from the HoC ----------------------------
  ----------------------------------------------------------------- */
    static_vector<int, OBIC_FUSION_NUM - 1> uiModeList;
    static_vector<int, OBIC_FUSION_NUM - 1> uiHocList;

    for (int i = 0; i < NUM_LUMA_MODE; i++)
    {
      int curMode = i;
      int curAmp = histogram[curMode];
      if (curMode == PLANAR_IDX || curAmp == 0)
      {
        continue;
      }
      updateCandList(curMode, curAmp, uiModeList, uiHocList, OBIC_FUSION_NUM - 1, nullptr, false);
    }
    
    int iCount = (int)uiModeList.size();
    if (!iCount)
    {
      return;
    }
    if (iCount == 1)
    {
      cu.obicInfo.obicModes[0] = uiModeList[0];
      cu.obicInfo.obicModes[1] = PLANAR_IDX;
      cu.obicInfo.obicIsBlend = true;
      cu.obicInfo.obicFusionWeight[0] = 64 - 21;
      cu.obicInfo.obicFusionWeight[1] = 21;
      return;
    }

    /* -----------------------------------------------------------------
    -------------- Step 6: Compute the fusion weights ------------------
    ---------------- from amplitudes and store in CU -------------------
    ----------------------------------------------------------------- */
    cu.obicInfo.obicModes[0] = uiModeList[0];
    cu.obicInfo.obicIsBlend = true;
    cu.obicInfo.obicIsBlend &= iCount > 1 && uiHocList[1] > 0;
    cu.obicInfo.obicIsBlend &= iCount > 1 && uiModeList[1] >= DC_IDX;
    cu.obicInfo.obicIsBlend &= uiModeList[0] >= DC_IDX;
  
    int countBlendMode = 2;

    if( cu.obicInfo.obicIsBlend )
    {
      countBlendMode += (iCount - 1);
      CHECK(countBlendMode > OBIC_FUSION_NUM, "This shouldn't happen!");
      CHECK(countBlendMode != iCount + 1, "This shouldn't happen!");
      for (int i = 0; i < uiModeList.size(); i++)
      {
        cu.obicInfo.obicModes[i] = uiModeList[i];
      }
    }
  
    int log2BlendWeight = 6;
    int obicPlanarWeight = 64/4;
    int sumWeight = (1 << log2BlendWeight);
    if (cu.obicInfo.obicIsBlend)
    {
      sumWeight = sumWeight - obicPlanarWeight;
      int s1 = 0;
      for (int i = 0; i < iCount; i++)
      {
        s1 = s1 + uiHocList[i];
      }
      int x = floorLog2(s1);
      CHECK(x < 0, "floor log2 value should be no negative");
      int normS1 = (s1 << 4 >> x) & 15;
      int v = g_gradDivTable[normS1] | 8;
      x += (normS1 != 0);
      int shift = x + 3;
      int add = (1 << (shift - 1));
      int iRatio[OBIC_FUSION_NUM - 1] = { 0 };
      for (int i = 0; i < OBIC_FUSION_NUM - 1; i++)
      {
        iRatio[i] = 0;
        if (i >= iCount)
        {
          break;
        }
        iRatio[i] = (uiHocList[i] * v * sumWeight + add) >> shift;
        if (uiHocList[i] == 0)
        {
          iRatio[i] = 0;
        }
        if( iRatio[i] > sumWeight )
        {
          iRatio[i] = sumWeight;
        }
        CHECK( iRatio[i] > sumWeight, "Wrong OBIC ratio" );
      }
    
      for (int i = 0; i < OBIC_FUSION_NUM - 1; i++)
      {
        cu.obicInfo.obicFusionWeight[i] = iRatio[i];
      }

      cu.obicInfo.obicModes[countBlendMode - 1] = PLANAR_IDX; // last position is planar
      cu.obicInfo.obicFusionWeight[countBlendMode - 1] = obicPlanarWeight; // last position is planar weight
    
      int sum = 0;
      for (int i = 0; i < OBIC_FUSION_NUM; i++)
      {
        if (cu.obicInfo.obicModes[i] != PLANAR_IDX)
        {
          sum += cu.obicInfo.obicFusionWeight[i];
        }
      }

      if (sum != sumWeight)
      {
        int d = sum - sumWeight;
        if (d > 0)
        {
          for (int i = OBIC_FUSION_NUM - 1; i >= 0; i--)
          {
            if (cu.obicInfo.obicModes[i] <= PLANAR_IDX || d == 0)
            {
              continue;
            }
            int diff = d;
            for (int k = 0; k < diff; k++)
            {
              if (cu.obicInfo.obicFusionWeight[i] > 0)
              {
                cu.obicInfo.obicFusionWeight[i] -= 1;
                d -= 1;
              }
            }
          }
        }
        else
        {
          for (int i = 0; i < OBIC_FUSION_NUM; i++)
          {
            if (cu.obicInfo.obicModes[i] == PLANAR_IDX || d == 0)
            {
              continue;
            }
            int diff = d;
            if (cu.obicInfo.obicFusionWeight[i] > 0 && (cu.obicInfo.obicFusionWeight[i] + d) < sumWeight)
            {
              for (int k = 0; k < abs(diff); k++)
              {
                if (d == 0)
                {
                  break;
                }
                if (cu.obicInfo.obicFusionWeight[i] > 0)
                {
                  cu.obicInfo.obicFusionWeight[i] += 1;
                  d += 1;
                }
              }
            }
          }
        }
      }
      sum = 0;
      bool passed = false;
      for (int i = 0; i < countBlendMode; i++)
      {
        if (cu.obicInfo.obicFusionWeight[i] == 0 && !passed)
        {
          passed = true;
          cu.obicInfo.obicModes[i] = cu.obicInfo.obicModes[countBlendMode - 1];
          cu.obicInfo.obicFusionWeight[i] = cu.obicInfo.obicFusionWeight[countBlendMode - 1];
          cu.obicInfo.obicModes[countBlendMode - 1] = -1;
          cu.obicInfo.obicFusionWeight[countBlendMode - 1] = 0;
        }
        if (cu.obicInfo.obicModes[i] != PLANAR_IDX)
        {
          sum += cu.obicInfo.obicFusionWeight[i];
        }
      }
      CHECK(sum != sumWeight, "Wrong OBIC weights!");
    }
    else
    {
      cu.obicInfo.obicFusionWeight[0] = sumWeight;
      for (int i = 1; i < OBIC_FUSION_NUM; i++)
      {
        cu.obicInfo.obicFusionWeight[i] = 0;
      }
    }
  }
#endif

#if DERIVE_2ND_VIPM
int IntraPrediction::deriveIpmForTransform(const CodingUnit& cu, const CPelBuf& piPred, const bool enableAlignedDesign)
{
  int secondMode = PLANAR_IDX; // dummy
  return deriveIpmForTransform(cu, piPred, secondMode, enableAlignedDesign);
}
#endif
#if DERIVE_VIPM
int IntraPrediction::deriveIpmForTransform(const CodingUnit& cu, const CPelBuf& piPred
#if DERIVE_2ND_VIPM
  , int &secondMode
#endif
  , const bool enableAlignedDesign
)
{
  int width = piPred.width;
  int height = piPred.height;
#if DERIVE_2ND_VIPM
  secondMode = PLANAR_IDX;
#endif
#if DIMD_FOR_TRANSFORM
  if (!cu.slice->getSPS()->getUseDimd())
  {
    return PLANAR_IDX;
  }

  const Pel*      pPred   = piPred.buf;
  const ptrdiff_t iStride = piPred.stride;

  int histogram[NUM_LUMA_MODE] = { 0 };

  pPred = pPred + iStride + 1;
  const int edgeOperatorSizeIdx = static_cast<int>(enableAlignedDesign ? use2x2EdgeOperator(piPred) : false);
  buildHistogram(pPred, iStride, height - 2, width - 2, histogram, 0
#if JVET_AK0217_INTRA_MTSS
    , true
#endif
    , edgeOperatorSizeIdx);

  int firstAmp = 0, curAmp = 0;
  int firstMode = 0, curMode = 0;
#if DERIVE_2ND_VIPM
  int secondAmp = 0;
#endif
  for (int i = 0; i < NUM_LUMA_MODE; i++)
  {
    curAmp = histogram[i];
    curMode = i;
    if (curAmp > firstAmp)
    {
#if DERIVE_2ND_VIPM
      secondAmp = firstAmp;
      secondMode = firstMode;
#endif
      firstAmp = curAmp;
      firstMode = curMode;
    }
#if DERIVE_2ND_VIPM
    else if (curAmp > secondAmp)
    {
      secondAmp = curAmp;
      secondMode = curMode;
    }
#endif
  }
  return firstMode;
#else
  return PLANAR_IDX;
#endif
}

#if JVET_AK0064_CCP_LFNST_NSPT
int IntraPrediction::deriveChromaIpmForTransform(CPelBuf predBufCb, CPelBuf predBufCr, CodingUnit& cu)
{
#if DIMD_FOR_TRANSFORM
  if (!cu.slice->getSPS()->getUseDimd())
  {
    return PLANAR_IDX;
  }

  const Pel*      pPredCb = predBufCb.buf;
  const Pel*      pPredCr = predBufCr.buf;
  const ptrdiff_t iStride = predBufCb.stride;
  const SizeType  width   = predBufCb.width;
  const SizeType  height  = predBufCb.height;

  int histogram[NUM_LUMA_MODE]   = { 0 };
  int histogramCb[NUM_LUMA_MODE] = { 0 };
  int histogramCr[NUM_LUMA_MODE] = { 0 };
  int firstAmp = 0, curAmp = 0;
  int firstMode = 0, curMode = 0;
  if (!cu.firstPU->cs->pcv->isEncoder && cu.firstTU->jointCbCr == 1)
  {
    pPredCb = pPredCb + iStride + 1;
    buildHistogram(pPredCb, iStride, height - 2, width - 2, histogramCb, 0);
    for (int i = 0; i < NUM_LUMA_MODE; i++)
    {
      curAmp  = histogramCb[i];
      curMode = i;
      if (curAmp > firstAmp)
      {
        firstAmp  = curAmp;
        firstMode = curMode;
      }
    }
    cu.ccpChromaDimdMode[1] = firstMode;
  }
  else if (!cu.firstPU->cs->pcv->isEncoder && cu.firstTU->jointCbCr == 2)
  {
    // Cr
    pPredCr = pPredCr + iStride + 1;
    buildHistogram(pPredCr, iStride, height - 2, width - 2, histogramCr, 0);
    firstAmp  = 0;
    curAmp    = 0;
    firstMode = 0;
    curMode   = 0;
    for (int i = 0; i < NUM_LUMA_MODE; i++)
    {
      curAmp  = histogramCr[i];
      curMode = i;
      if (curAmp > firstAmp)
      {
        firstAmp  = curAmp;
        firstMode = curMode;
      }
    }
    cu.ccpChromaDimdMode[2] = firstMode;
  }
  else if (!cu.firstPU->cs->pcv->isEncoder)
  {
    pPredCb = pPredCb + iStride + 1;
    buildHistogram(pPredCb, iStride, height - 2, width - 2, histogram, 0);
    pPredCr = pPredCr + iStride + 1;
    buildHistogram(pPredCr, iStride, height - 2, width - 2, histogram, 0);

    int firstAmp = 0, curAmp = 0;
    int firstMode = 0, curMode = 0;
    for (int i = 0; i < NUM_LUMA_MODE; i++)
    {
      curAmp  = histogram[i];
      curMode = i;
      if (curAmp > firstAmp)
      {
        firstAmp  = curAmp;
        firstMode = curMode;
      }
    }
    cu.ccpChromaDimdMode[0] = cu.ccpChromaDimdMode[3] = firstMode;
  }
  else
  {
    pPredCb = pPredCb + iStride + 1;
    buildHistogram(pPredCb, iStride, height - 2, width - 2, histogramCb, 0);
    for (int i = 0; i < NUM_LUMA_MODE; i++)
    {
      curAmp  = histogramCb[i];
      curMode = i;
      if (curAmp > firstAmp)
      {
        firstAmp  = curAmp;
        firstMode = curMode;
      }
    }
    cu.ccpChromaDimdMode[1] = firstMode;

    pPredCr = pPredCr + iStride + 1;
    buildHistogram(pPredCr, iStride, height - 2, width - 2, histogramCr, 0);

    firstAmp  = 0;
    curAmp    = 0;
    firstMode = 0;
    curMode   = 0;
    for (int i = 0; i < NUM_LUMA_MODE; i++)
    {
      curAmp  = histogramCr[i];
      curMode = i;
      if (curAmp > firstAmp)
      {
        firstAmp  = curAmp;
        firstMode = curMode;
      }
    }
    cu.ccpChromaDimdMode[2] = firstMode;

    firstAmp  = 0;
    curAmp    = 0;
    firstMode = 0;
    curMode   = 0;
    for (int i = 0; i < NUM_LUMA_MODE; i++)
    {
      curAmp  = histogramCb[i] + histogramCr[i];
      curMode = i;
      if (curAmp > firstAmp)
      {
        firstAmp  = curAmp;
        firstMode = curMode;
      }
    }
    cu.ccpChromaDimdMode[0] = cu.ccpChromaDimdMode[3] = firstMode;
  }
  return firstMode;
#else
  if (!cu.firstPU->cs->pcv->isEncoder && cu.firstTU->jointCbCr == 1)
  {
    cu.ccpChromaDimdMode[1] = PLANAR_IDX;
  }
  else if (!cu.firstPU->cs->pcv->isEncoder && cu.firstTU->jointCbCr == 2)
  {
    cu.ccpChromaDimdMode[2] = PLANAR_IDX;
  }
  else if (!cu.firstPU->cs->pcv->isEncoder)
  {
    cu.ccpChromaDimdMode[0] = cu.ccpChromaDimdMode[3] = PLANAR_IDX;
  }
  else
  {
    cu.ccpChromaDimdMode[0] = cu.ccpChromaDimdMode[1] = cu.ccpChromaDimdMode[2] = cu.ccpChromaDimdMode[3] = PLANAR_IDX;
  }
  return PLANAR_IDX;
#endif
}
#endif
#if JVET_AK0217_INTRA_MTSS
void IntraPrediction::deriveDimdModeList(const CPelBuf& recoBuf, const CompArea& area, CodingUnit& cu, static_vector<int, MTSS_LIST_SIZE>& candModeList, static_vector<int, MTSS_LIST_SIZE>& candCostList)
{
  static const std::vector<int> stuffingModes = { PLANAR_IDX, HOR_IDX, VER_IDX };
  candModeList.clear();
  candCostList.clear();
#if DIMD_FOR_TRANSFORM
  if (!cu.slice->getSPS()->getUseDimd())
  {
    candModeList.insert(candModeList.end(), stuffingModes.begin(), stuffingModes.end());
    candCostList.insert(candCostList.end(), stuffingModes.size(), 0);
    return;
  }

  const CodingStructure& cs     = *cu.cs;
  const SPS&             sps    = *cs.sps;
  const PreCalcValues&   pcv    = *cs.pcv;
  const ChannelType      chType = toChannelType(area.compID);

  const Pel*      pReco     = recoBuf.buf;
  const SizeType  uiWidth   = area.width;
  const SizeType  uiHeight  = area.height;
  const ptrdiff_t iStride   = recoBuf.stride;
  const SizeType  predWSize = (uiWidth << 1);
  const SizeType  predHSize = (uiHeight << 1);

  const bool noShift    = pcv.noChroma2x2 && uiWidth == 4;   // don't shift on the lowest level (chroma not-split)
  const int  unitWidth  = pcv.minCUWidth >> (noShift ? 0 : getComponentScaleX(area.compID, sps.getChromaFormatIdc()));
  const int  unitHeight = pcv.minCUHeight >> (noShift ? 0 : getComponentScaleY(area.compID, sps.getChromaFormatIdc()));

  const int totalAboveUnits = (predWSize + (unitWidth - 1)) / unitWidth; // kept for case of JVET_AC0094_REF_SAMPLES_OPT || JVET_AC0098_LOC_DEP_DIMD
  const int totalLeftUnits  = (predHSize + (unitHeight - 1)) / unitHeight;
  const int totalUnits      = totalAboveUnits + totalLeftUnits + 1;   //+1 for top-left
  const int numAboveUnits   = std::max<int>(uiWidth / unitWidth, 1);
  const int numLeftUnits    = std::max<int>(uiHeight / unitHeight, 1);

  // ----- Step 1: analyze neighborhood -----
  const Position posLT = area;

  bool  neighborFlags[4 * MAX_NUM_PART_IDXS_IN_CTU_WIDTH + 1]; // kept for case of JVET_AC0094_REF_SAMPLES_OPT || JVET_AC0098_LOC_DEP_DIMD
  memset(neighborFlags, 0, totalUnits);

  int numIntraAbove = isAboveAvailable(cu, chType, posLT, numAboveUnits, unitWidth, (neighborFlags + totalLeftUnits + 1));
  int numIntraLeft  = isLeftAvailable(cu, chType, posLT, numLeftUnits, unitHeight, (neighborFlags + totalLeftUnits - 1));
  bool hasIntraAboveLeft = isAboveLeftAvailable(cu, chType, posLT);

  // ----- Step 2: build histogram of gradients -----
  int histogram[NUM_LUMA_MODE] = {};

  if (numIntraLeft)
  {
    uint32_t uiHeightLeft = numIntraLeft * unitHeight - 1 - (!numIntraAbove ? 1 : 0);
    const Pel* pRecoLeft = pReco - 2 + iStride * (!numIntraAbove ? 1 : 0);
    buildHistogram(pRecoLeft, iStride, uiHeightLeft, 1, histogram, 1);
  }

  if (numIntraAbove)
  {
    uint32_t uiWidthAbove = numIntraAbove * unitWidth - 1 - (!numIntraLeft ? 1 : 0);
    const Pel* pRecoAbove = pReco - iStride * 2 + (!numIntraLeft ? 1 : 0);
    buildHistogram(pRecoAbove, iStride, 1, uiWidthAbove, histogram, 2);
  }

  if (hasIntraAboveLeft)
  {
    const Pel* pRecoAboveLeft = pReco - 2 - iStride * 2;
    buildHistogram(pRecoAboveLeft, iStride, 2, 2, histogram, 3);
  }
  for (int i = 0; i < NUM_LUMA_MODE; i++)
  {
    updateCandList(i, histogram[i], candModeList, candCostList, MTSS_LIST_SIZE, nullptr, false);
  }
#else
  candModeList.insert(candModeList.end(), stuffingModes.begin(), stuffingModes.end());
  candCostList.insert(candCostList.end(), stuffingModes.size(), 0);
#endif
}
#endif
#endif
#if DIMD_FOR_TRANSFORM || DIMD
void IntraPrediction::buildHistogram(const Pel *pReco, ptrdiff_t iStride, uint32_t uiHeight, uint32_t uiWidth, int* piHistogram, int direction
#if JVET_AK0217_INTRA_MTSS
  , const bool subsampling
#endif
  , const int filterSizeIdx
)
{
#if JVET_AK0217_INTRA_MTSS
  const int wStep = (subsampling && ((uiHeight*uiWidth)>= MIN_MTSS_SIZE)) ? 2 : 1;
  const int hStep = (subsampling && ((uiHeight*uiWidth)>= MIN_MTSS_SIZE)) ? 2 : 1;
#else
  static const int wStep = 1, hStep = 1;
#endif
  static const int angTable[17] = { 0, 2048, 4096, 6144, 8192, 12288, 16384, 20480, 24576, 28672, 32768, 36864, 40960, 47104, 53248, 59392, 65536 };
  static const int offsets[4] = { HOR_IDX, HOR_IDX, VER_IDX, VER_IDX };
  static const int dirs[4] = { -1, 1, -1, 1 };
  static const int mapXgrY1[2][2] = { { 1, 0 }, { 0, 1 } };
  static const int mapXgrY0[2][2] = { { 2, 3 }, { 3, 2 } };

  for (uint32_t y = 0; y < uiHeight; y += hStep)
  {
    for (uint32_t x = 0; x < uiWidth; x += wStep)
    {
      if (filterSizeIdx == 2 && (direction == 3) && x != 0 && y != 0)
      {
        continue;
      }
      if ((direction == 3) && x == (uiWidth - 1) && y == (uiHeight - 1))
      {
        continue;
      }

      const Pel *pRec = pReco + y * iStride + x;

      int iDy = 0;
      int iDx = 0;
      if (filterSizeIdx == 1)
      {
        // 2x2
        iDy = pRec[-iStride - 1] + 1 * pRec[-1] - pRec[-iStride] - 1 * pRec[0];
        iDx = pRec[-1] + 1 * pRec[0] - pRec[-iStride - 1] - 1 * pRec[-iStride];
      }

      if (filterSizeIdx == 0)
      {
        iDy = pRec[-iStride - 1] + 2 * pRec[-1] + pRec[iStride - 1] - pRec[-iStride + 1] - 2 * pRec[+1] - pRec[iStride + 1];
        iDx = pRec[iStride - 1] + 2 * pRec[iStride] + pRec[iStride + 1] - pRec[-iStride - 1] - 2 * pRec[-iStride] - pRec[-iStride + 1];
      }

      if (iDy == 0 && iDx == 0)
      {
        continue;
      }

      int iAmp = (int)(abs(iDx) + abs(iDy));
      int iAngUneven = -1;
      // for determining region
      if (iDx != 0 && iDy != 0) // pure angles are not concerned
      {
        // get the region
        int signx  = iDx < 0 ? 1 : 0;
        int signy  = iDy < 0 ? 1 : 0;
        int absx   = iDx < 0 ? -iDx : iDx;
        int absy   = iDy < 0 ? -iDy : iDy;
        int gtY    = absx > absy ? 1 : 0;
        int region = gtY ? mapXgrY1[signy][signx] : mapXgrY0[signy][signx];
        // region = (region == 1 ? 2 : (region == 2 ? 1 : (region == 3 ? 4 : 3)));
        int s0   = gtY ? absy : absx;
        int s1   = gtY ? absx : absy;
        int x    = floorLog2(s1);
        int norm = (s1 << 4 >> x) & 15;
        int v    = g_gradDivTable[norm] | 8;
        x += (norm != 0);
        int shift = 13 - x;
        int ratio;
        if (shift < 0)
        {
          shift   = -shift;
          int add = (1 << (shift - 1));
          ratio   = (s0 * v + add) >> shift;
        }
        else
        {
          ratio = (s0 * v) << shift;
        }

        // iRatio after integerization can go beyond 2^16
        // get ang_idx
        int idx = 16;
        for (int i = 1; i < 17; i++)
        {
          if (ratio <= angTable[i])
          {
            idx = ratio - angTable[i - 1] < angTable[i] - ratio ? i - 1 : i;
            break;
          }
        }

        iAngUneven = offsets[region] + dirs[region] * idx;
      }
      else
      {
        iAngUneven = iDx == 0 ? VER_IDX : HOR_IDX;
      }

      CHECK(iAngUneven < 0, "Wrong mode in DIMD histogram");
      CHECK(iAngUneven >= NUM_LUMA_MODE, "Wrong mode in DIMD histogram");

      piHistogram[iAngUneven] += iAmp;
    }
  }
}

void IntraPrediction::buildHistogramAdaptive(const Pel *pReco, ptrdiff_t iStride, uint32_t uiHeight, uint32_t uiWidth, uint32_t* uiSizeExt, int *piHistogram, int direction,
                  const int cuHeight, const int cuWidth, int maxTemplateSize, bool* isExtraAvailable, uint64_t maxAmp, const int filterSizeIdx
)
{
  const int dimdLutSize = 64;
  const int bitShift2 = 3;
  const int offset2 = ((bitShift2 > 0) ? (1 << (bitShift2 - 1)) : 0);
  const int bitShift = (3 + bitShift2);
  const int dimdLut[dimdLutSize] = {  16, 15, 14, 14, 13, 12, 11, 11, 10, 9, 9, 8, 8, 7, 7, 6, 6, 6, 5, 5, 5, 5, 4, 4, 4, 4, 3, 3, 3, 3, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
  int       offsets[4]     = { HOR_IDX, HOR_IDX, VER_IDX, VER_IDX };
  int       dirs[4]        = { -1, 1, -1, 1 };
  int       mapXgrY1[2][2] = { { 1, 0 }, { 0, 1 } };
  int       mapXgrY0[2][2] = { { 2, 3 }, { 3, 2 } };
  uint64_t totAmp = 0;
  const int maxWeightShift = 2;
  const int maxWeightOffset = 2;
  const int weightTable[MAX_DIMD_TEMPLATE_SIZE] = {4, 4, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1};
  int weight = 4;
  int otherRegion;
  int iDx, iDy;
  int region = 0;
  const int sides = (filterSizeIdx == 0 ? 2 : 1);
  const int sideOffset = (sides >> 1);

  if (direction == 1)
  {
    const int maxTemplate= (cuWidth <= 8 ? (MAX_DIMD_TEMPLATE_SIZE_SMALL - sides) :( MAX_DIMD_TEMPLATE_SIZE - sides));
    const int maxX= std::min((int)(uiWidth - sides), maxTemplate);
    for (int x = 0; x < maxX; x++)
    {
      weight = weightTable[x];
      int currX = uiWidth - 1 - x - sideOffset;
      int i = (x >> 2);
      int maxY = (uiSizeExt[i] - sideOffset);
      int minY = (!isExtraAvailable[i]) ? 1 : 0;
      if (x > 0 && (x % 4) == 0)
      {
        int im1 = ((x - 1) >> 2);
        maxY = std::max((uiSizeExt[im1] - sideOffset),(uiSizeExt[i] - sideOffset));
        minY = (minY || !isExtraAvailable[im1]) ? 1 : 0;
      }
      else if ((x % 4) == 3)
      {
        int ip1 =  ((x + 1) >> 2);
        maxY = std::max((uiSizeExt[ip1] - sideOffset),(uiSizeExt[i] - sideOffset));
        minY = (minY || !isExtraAvailable[ip1]) ? 1 : 0;
      }
      for (int currY = minY; currY < maxY; currY++)
      {
        const Pel *pRec = pReco + currY * iStride + currX;
        if (filterSizeIdx == 1)
        {
          iDy = pRec[-iStride - 1] + 1 * pRec[-1] - pRec[-iStride] - 1 * pRec[0];
          iDx = pRec[-1] + 1 * pRec[0] - pRec[-iStride - 1] - 1 * pRec[-iStride];
        }
        else
        {
        iDy = pRec[-iStride - 1] + 2 * pRec[-1] + pRec[iStride - 1] - pRec[-iStride + 1] - 2 * pRec[+1] - pRec[iStride + 1];
        iDx = pRec[iStride - 1] + 2 * pRec[iStride] + pRec[iStride + 1] - pRec[-iStride - 1] - 2 * pRec[-iStride] - pRec[-iStride + 1];
        }
        if (iDy == 0 && iDx == 0)
        {
          continue;
        }
        int iAmp       = (int) (abs(iDx) + abs(iDy));
        int iAngUneven = -1;
        if (iDx != 0 && iDy != 0)
        {
          int signx  = iDx < 0 ? 1 : 0;
          int signy  = iDy < 0 ? 1 : 0;
          int absx   = iDx < 0 ? -iDx : iDx;
          int absy   = iDy < 0 ? -iDy : iDy;
          int gtY    = absx > absy ? 1 : 0;
          region = gtY ? mapXgrY1[signy][signx] : mapXgrY0[signy][signx];
          int s0  = gtY ? absy : absx;
          int s1  = gtY ? absx : absy;
          int bs1 = floorLog2(s1);
          int bs0 = floorLog2(s0);
          int offset1 = (bs1 > 0) ? (1 << (bs1 - 1)) : 0;
          int offset0 = (bs0 > 0) ? (1 << (bs0 - 1)) : 0;
          int ls1     = (bs1 << bitShift) + (((s1 << bitShift) + offset1) >> bs1);
          int ls0     = (bs0 << bitShift) + (((s0 << bitShift) + offset0) >> bs0);
          int idx1 = (ls1 - ls0 + offset2) >> bitShift2;
          if (idx1 > dimdLutSize - 1)
          {
            idx1 = dimdLutSize - 1;
          }
          int idx = dimdLut[idx1];
          iAngUneven = offsets[region] + dirs[region] * idx;
        }
        else
        {
          iAngUneven = (iDx == 0 ? VER_IDX : HOR_IDX);
        }
        if (currY > cuHeight && iAngUneven > HOR_IDX  && iAngUneven < VER_IDX )
        {
          iAmp = 0;
        }
        else
        {
          iAmp = (iAmp*weight + maxWeightOffset) >> maxWeightShift;
        }
        if (x == 0 && iAmp != 0 && cuHeight >= 64)
        {
          const Pel *pRec = pReco + currY * iStride + (currX - 1);
          if (filterSizeIdx == 1)
          {
            iDy = pRec[-iStride - 1] + 1 * pRec[-1] - pRec[-iStride] - 1 * pRec[0];
            iDx = pRec[-1] + 1 * pRec[0] - pRec[-iStride - 1] - 1 * pRec[-iStride];
          }
          else
          {
          iDy = pRec[-iStride - 1] + 2 * pRec[-1] + pRec[iStride - 1] - pRec[-iStride + 1] - 2 * pRec[+1] - pRec[iStride + 1];
          iDx = pRec[iStride - 1] + 2 * pRec[iStride] + pRec[iStride + 1] - pRec[-iStride - 1] - 2 * pRec[-iStride] - pRec[-iStride + 1];
          }
          otherRegion = region;
          int iAngUnevenWeight = -1;
          if (iDx != 0 && iDy != 0)
          {
            int signx  = iDx < 0 ? 1 : 0;
            int signy  = iDy < 0 ? 1 : 0;
            int absx   = iDx < 0 ? -iDx : iDx;
            int absy   = iDy < 0 ? -iDy : iDy;
            int gtY    = absx > absy ? 1 : 0;
            region = gtY ? mapXgrY1[signy][signx] : mapXgrY0[signy][signx];
            if (!(otherRegion != -1 && region != otherRegion))
            {
              int s0  = gtY ? absy : absx;
              int s1  = gtY ? absx : absy;
              int bs1 = floorLog2(s1);
              int bs0 = floorLog2(s0);
              int offset1 = (bs1 > 0) ? (1 << (bs1 - 1)) : 0;
              int offset0 = (bs0 > 0) ? (1 << (bs0 - 1)) : 0;
              int ls1     = (bs1 << bitShift) + (((s1 << bitShift) + offset1) >> bs1);
              int ls0     = (bs0 << bitShift) + (((s0 << bitShift) + offset0) >> bs0);
              int idx1 = (ls1 - ls0 + offset2) >> bitShift2;
              if (idx1 > dimdLutSize - 1)
                idx1 = dimdLutSize - 1;
              int idx = dimdLut[idx1];
              iAngUnevenWeight = offsets[region] + dirs[region] * idx;
            }
          }
          else
          {
            iAngUnevenWeight = (iDx == 0 ? VER_IDX : HOR_IDX);
          }
          if (abs(iAngUneven - iAngUnevenWeight) <= 1)
          {
            iAmp = iAmp + (iAmp >> 3);
          }
        }
        piHistogram[iAngUneven] += iAmp;
        totAmp += iAmp;
        if (totAmp >= maxAmp)
        {
          return;
        }
      }
    }
  }
  else if (direction == 2)
  {
    const int maxTemplate= (cuHeight <= 8 ? (MAX_DIMD_TEMPLATE_SIZE_SMALL - sides) :( MAX_DIMD_TEMPLATE_SIZE - sides));
    const int maxY= std::min((int)(uiHeight - sides), maxTemplate);
    for (int y = 0; y < maxY; y++)
    {
      weight = weightTable[y];
      int currY = uiHeight - 1 - y - sideOffset;
      int i = (y >> 2);
      int maxX = (uiSizeExt[i] - sideOffset);
      int minX = (!isExtraAvailable[i]) ? 1 : 0;
      if (y > 0 && (y % 4) == 0)
      {
        int im1 = ((y - 1) >> 2);
        maxX = std::max((uiSizeExt[im1] - sideOffset),(uiSizeExt[i] - sideOffset));
        minX = (minX|| !isExtraAvailable[im1]) ? 1 : 0;
      }
      else if ((y % 4) == 3)
      {
        int ip1 =  ((y + 1) >> 2);
        maxX = std::max((uiSizeExt[ip1] - sideOffset),(uiSizeExt[i] - sideOffset));
        minX = (minX || !isExtraAvailable[ip1]) ? 1 : 0;
      }
      for (int currX = minX; currX < maxX; currX++)
      {
        const Pel *pRec = pReco + currY * iStride + currX;
        if (filterSizeIdx == 1)
        {
          iDy = pRec[-iStride - 1] + 1 * pRec[-1] - pRec[-iStride] - 1 * pRec[0];
          iDx = pRec[-1] + 1 * pRec[0] - pRec[-iStride - 1] - 1 * pRec[-iStride];
        }
        else
        {
        iDy = pRec[-iStride - 1] + 2 * pRec[-1] + pRec[iStride - 1] - pRec[-iStride + 1] - 2 * pRec[+1] - pRec[iStride + 1];
        iDx = pRec[iStride - 1] + 2 * pRec[iStride] + pRec[iStride + 1] - pRec[-iStride - 1] - 2 * pRec[-iStride] - pRec[-iStride + 1];
        }
        if (iDy == 0 && iDx == 0)
        {
          continue;
        }

        int iAmp       = (int) (abs(iDx) + abs(iDy));
        int iAngUneven = -1;
        if (iDx != 0 && iDy != 0)
        {
          int signx  = iDx < 0 ? 1 : 0;
          int signy  = iDy < 0 ? 1 : 0;
          int absx   = iDx < 0 ? -iDx : iDx;
          int absy   = iDy < 0 ? -iDy : iDy;
          int gtY    = absx > absy ? 1 : 0;
          region = gtY ? mapXgrY1[signy][signx] : mapXgrY0[signy][signx];
          int s0  = gtY ? absy : absx;
          int s1  = gtY ? absx : absy;
          int bs1 = floorLog2(s1);
          int bs0 = floorLog2(s0);
          int offset1 = (bs1 > 0) ? (1 << (bs1 - 1)) : 0;
          int offset0 = (bs0 > 0) ? (1 << (bs0 - 1)) : 0;
          int ls1     = (bs1 << bitShift) + (((s1 << bitShift) + offset1) >> bs1);
          int ls0     = (bs0 << bitShift) + (((s0 << bitShift) + offset0) >> bs0);
          int idx1 = (ls1 - ls0 + offset2) >> bitShift2;
          if (idx1 > dimdLutSize - 1)
          {
            idx1 = dimdLutSize - 1;
          }
          int idx = dimdLut[idx1];
          iAngUneven = offsets[region] + dirs[region] * idx;
        }
        else
        {
          iAngUneven = (iDx == 0 ? VER_IDX : HOR_IDX);
        }
        if (currX > cuWidth && iAngUneven > HOR_IDX  && iAngUneven < VER_IDX )
        {
          iAmp = 0;
        }
        else
        {
          iAmp = (iAmp*weight + maxWeightOffset) >> maxWeightShift;
        }
        if (y == 0 && iAmp != 0 && cuWidth >= 64)
        {
          const Pel *pRec = pReco + (currY - 1) * iStride + currX;
          if (filterSizeIdx == 1)
          {
            iDy = pRec[-iStride - 1] + 1 * pRec[-1] - pRec[-iStride] - 1 * pRec[0];
            iDx = pRec[-1] + 1 * pRec[0] - pRec[-iStride - 1] - 1 * pRec[-iStride];
          }
          else
          {
            iDy = pRec[-iStride - 1] + 2 * pRec[-1] + pRec[iStride - 1] - pRec[-iStride + 1] - 2 * pRec[+1] - pRec[iStride + 1];
            iDx = pRec[iStride - 1] + 2 * pRec[iStride] + pRec[iStride + 1] - pRec[-iStride - 1] - 2 * pRec[-iStride] - pRec[-iStride + 1];
          }
          otherRegion = region;
          int iAngUnevenWeight = -1;
          if (iDx != 0 && iDy != 0)
          {
            int signx  = iDx < 0 ? 1 : 0;
            int signy  = iDy < 0 ? 1 : 0;
            int absx   = iDx < 0 ? -iDx : iDx;
            int absy   = iDy < 0 ? -iDy : iDy;
            int gtY    = absx > absy ? 1 : 0;
            region = gtY ? mapXgrY1[signy][signx] : mapXgrY0[signy][signx];
            if (!(otherRegion != -1 && region != otherRegion))
            {
              int s0  = gtY ? absy : absx;
              int s1  = gtY ? absx : absy;
              int bs1 = floorLog2(s1);
              int bs0 = floorLog2(s0);
              int offset1 = (bs1 > 0) ? (1 << (bs1 - 1)) : 0;
              int offset0 = (bs0 > 0) ? (1 << (bs0 - 1)) : 0;
              int ls1     = (bs1 << bitShift) + (((s1 << bitShift) + offset1) >> bs1);
              int ls0     = (bs0 << bitShift) + (((s0 << bitShift) + offset0) >> bs0);
              int idx1 = (ls1 - ls0 + offset2) >> bitShift2;
              if (idx1 > dimdLutSize - 1)
              {
                idx1 = dimdLutSize - 1;
              }
              int idx = dimdLut[idx1];
              iAngUnevenWeight = offsets[region] + dirs[region] * idx;
            }
          }
          else
          {
            iAngUnevenWeight = (iDx == 0 ? VER_IDX : HOR_IDX);
          }
          if (abs(iAngUneven - iAngUnevenWeight) <= 1)
          {
            iAmp = iAmp + (iAmp >> 3);
          }
        }
        piHistogram[iAngUneven] += iAmp;
        totAmp += iAmp;
        if (totAmp >= maxAmp)
        {
          return;
        }
      }
    }
  }
  return;
}
#endif
#if DIMD || TIMD
void IntraPrediction::twoPredBlending(Pel *pDst, ptrdiff_t strideDst, Pel *pSrc, ptrdiff_t strideSrc, int8_t w0, int8_t w1, int width, int height, int shift)
{
  Pel *pelPred = pDst;
  Pel *pelPredFusion = pSrc;

  for (int y = 0; y < height; y++)
  {
    for (int x = 0; x < width; x++)
    {
      int blend = pelPred[x] * w0;
      blend += pelPredFusion[x] * w1;
      pelPred[x] = (Pel)(blend >> shift);
    }

    pelPred += strideDst;
    pelPredFusion += strideSrc;
  }
}

void IntraPrediction::threePredBlending(Pel *pDst, ptrdiff_t strideDst,
                                        Pel *pSrc0, ptrdiff_t strideSrc0,
                                        Pel *pSrc1, ptrdiff_t strideSrc1,
                                        int8_t w0, int8_t w1, int8_t w2,
                                        int width, int height,
                                        int shift)
{
  Pel *pelPred = pDst;
  Pel *pelPlanar = pSrc0;
  Pel *pelPredAng = pSrc1;

  for (int y = 0; y < height; y++)
  {
    for (int x = 0; x < width; x++)
    {
      int blend = pelPred[x] * w0;
      blend += pelPlanar[x] * w1;
      blend += pelPredAng[x] * w2;
      pelPred[x] = (Pel)(blend >> shift);
    }

    pelPred += strideDst;
    pelPlanar += strideSrc0;
    pelPredAng += strideSrc1;
  }
}

void IntraPrediction::multPredBlending(Pel *pDst, ptrdiff_t strideDst,
                                       Pel**pSrc, ptrdiff_t* strideSrc,
                                       int8_t* w,
                                       const int blendNum,
                                       int width, int height,
                                       int shift)
{
  for(int i = 0; i < height; i++)
  {
    for(int j = 0; j < width; j++)
    {
      int blend = pSrc[0][j] * w[0];
      for (int k = 1; k < blendNum; k++)
      {
        blend += pSrc[k][j] * w[k];
      }
      pDst[j] = Pel(blend >> shift);
    }
    pDst += strideDst;
    for (int k = 0; k < blendNum; k++)
    {
      pSrc[k] += strideSrc[k];
    }
  }
}
#endif
#if INTRA_TMP
void insertNode( int diff, int& iXOffset, int& iYOffset, int& pDiff, int& pX, int& pY )
{
  pDiff = diff;
  pX = iXOffset;
  pY = iYOffset;
}
#if JVET_AE0077_EXT_INTRATMP 
void clipMvIntraConstraint( CodingUnit* pcCU, int regionId, int& iHorMin, int& iHorMax, int& iVerMin, int& iVerMax, unsigned int uiTemplateSize, unsigned int uiBlkWidth, unsigned int uiBlkHeight, int iCurrY, int iCurrX, int offsetLCUY, int offsetLCUX, RefTemplateType tempType )
{
#if JVET_AD0086_ENHANCED_INTRA_TMP
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  const int searchRangeWidth = std::max((uiBlkWidth == 64 ? TMP_SEARCH_RANGE_MULT_FACTOR - 1 : TMP_SEARCH_RANGE_MULT_FACTOR) * static_cast<int>(uiBlkWidth), TMP_MINSR);
  const int searchRangeHeight = std::max((uiBlkHeight == 64 ? TMP_SEARCH_RANGE_MULT_FACTOR - 1 : TMP_SEARCH_RANGE_MULT_FACTOR) * static_cast<int>(uiBlkHeight), TMP_MINSR);
#else
  int searchRangeWidth  = std::max(TMP_SEARCH_RANGE_MULT_FACTOR * (int) uiBlkWidth, TMP_MINSR);
  int searchRangeHeight = std::max(TMP_SEARCH_RANGE_MULT_FACTOR * (int) uiBlkHeight, TMP_MINSR);
#endif
#else  
  int searchRangeWidth = TMP_SEARCH_RANGE_MULT_FACTOR * uiBlkWidth;
  int searchRangeHeight = TMP_SEARCH_RANGE_MULT_FACTOR * uiBlkHeight;
#endif   
  int iMvShift = 0;
  int iTemplateSize = uiTemplateSize;
  int iBlkWidth = uiBlkWidth;
  int iBlkHeight = uiBlkHeight;
  int iCTUsize = pcCU->cs->sps->getCTUSize();

  iHorMin = iVerMin = 0;
  iHorMax = iVerMax = INT_MAX;

  if (regionId == 0) // Above outside CTU
  {
    iVerMax = (iCurrY - offsetLCUY - iBlkHeight) << iMvShift;
  }
  else if (regionId == 1) // Left outside and top-left within CTU
  {
#if JVET_AD0086_ENHANCED_INTRA_TMP
    iHorMax = (iCurrX - iBlkWidth) << iMvShift;
#if JVET_AE0077_EXT_INTRATMP
    iVerMin = (iCurrY - offsetLCUY - iBlkHeight + 1) << iMvShift;
#else
    iVerMin = (iCurrY - offsetLCUY - iBlkHeight) << iMvShift;
#endif
    iVerMax = (iCurrY) << iMvShift;
#else
    iHorMax = (iCurrX - offsetLCUX - iBlkWidth) << iMvShift;
    iVerMin = (iCurrY - offsetLCUY - iBlkHeight) << iMvShift;
    iVerMax = (iCurrY) << iMvShift;
#endif
  }
  else if (regionId == 2) // Left-bottom outside CTU
  {
    iHorMax = (iCurrX - offsetLCUX - iBlkWidth) << iMvShift;
    iVerMin = (iCurrY + 1) << iMvShift;
    iVerMax = (iCurrY - offsetLCUY + iCTUsize - iBlkHeight) << iMvShift;
  }
  else if (regionId == 3)   // Top within CTU
  {
    iVerMin = (iCurrY - offsetLCUY - iBlkHeight + 1) << iMvShift;
    iVerMax = (iCurrY - iBlkHeight) << iMvShift;
#if JVET_AD0086_ENHANCED_INTRA_TMP
    iHorMin = (iCurrX - iBlkWidth + 1) << iMvShift;
    iHorMax = (iCurrX) << iMvShift;
#else
    iHorMin = (iCurrX - offsetLCUX - iBlkWidth + 1) << iMvShift;
    iHorMax = (iCurrX - iBlkWidth) << iMvShift;
#endif
  }
#if JVET_AE0077_EXT_INTRATMP
  else if (regionId == 4)   // Bottom-Left within CTU
  {
    iHorMin = (iCurrX - offsetLCUX - iBlkWidth + 1) << iMvShift;
    iHorMax = (iCurrX - iBlkWidth) << iMvShift;
    iVerMin = (iCurrY + 1) << iMvShift;
    iVerMax = (iCurrY - offsetLCUY + iCTUsize - iBlkHeight) << iMvShift;
  }
  else if (regionId == 5)   // Top-right within CTU
  {
    iHorMin = (iCurrX + 1) << iMvShift;
    iHorMax = (iCurrX - offsetLCUX + iCTUsize - iBlkWidth) << iMvShift;
    iVerMin = (iCurrY - offsetLCUY - iBlkHeight + 1) << iMvShift;
    iVerMax = (iCurrY - iBlkHeight) << iMvShift;
  }
#endif

  // Clipping by frame boundaries
  iVerMin = std::max(iVerMin, (tempType != RefTemplateType::LEFT_TEMPLATE) ? iTemplateSize << iMvShift : 0);
  iVerMax = std::min(iVerMax, ((int)pcCU->cs->pps->getPicHeightInLumaSamples() - iBlkHeight) << iMvShift);
  iHorMin = std::max(iHorMin, (tempType != RefTemplateType::ABOVE_TEMPLATE) ? iTemplateSize << iMvShift : 0);
  iHorMax = std::min(iHorMax, ((int)pcCU->cs->pps->getPicWidthInLumaSamples() - iBlkWidth) << iMvShift);

  // Clipping by search range
#if !JVET_AE0077_EXT_INTRATMP
  if (regionId == 0)
  {
#endif
  iVerMin = std::max(iVerMin, (iCurrY - searchRangeHeight) << iMvShift);
  iVerMax = std::min(iVerMax, (iCurrY + searchRangeHeight) << iMvShift);
#if !JVET_AE0077_EXT_INTRATMP
  }
  if (regionId != 3)
  {
#endif
  iHorMin = std::max(iHorMin, (iCurrX - searchRangeWidth) << iMvShift);
  iHorMax = std::min(iHorMax, (iCurrX + searchRangeWidth) << iMvShift);
#if !JVET_AE0077_EXT_INTRATMP
  }
#endif

  iHorMin = iHorMin - iCurrX;
  iHorMax = iHorMax - iCurrX;
  iVerMax = iVerMax - iCurrY;
  iVerMin = iVerMin - iCurrY;
}
#else
void clipMvIntraConstraint( CodingUnit* pcCU, int regionId, int& iHorMin, int& iHorMax, int& iVerMin, int& iVerMax, unsigned int uiTemplateSize, unsigned int uiBlkWidth, unsigned int uiBlkHeight, int iCurrY, int iCurrX, int offsetLCUY, int offsetLCUX, RefTemplateType tempType )
{
#if JVET_AD0086_ENHANCED_INTRA_TMP
  int searchRangeWidth  = std::max(TMP_SEARCH_RANGE_MULT_FACTOR * (int) uiBlkWidth, TMP_MINSR);
  int searchRangeHeight = std::max(TMP_SEARCH_RANGE_MULT_FACTOR * (int) uiBlkHeight, TMP_MINSR);
#else  
  int searchRangeWidth = TMP_SEARCH_RANGE_MULT_FACTOR * uiBlkWidth;
  int searchRangeHeight = TMP_SEARCH_RANGE_MULT_FACTOR * uiBlkHeight;
#endif   
  int iMvShift = 0;
  int iTemplateSize = uiTemplateSize;
  int iBlkWidth = uiBlkWidth;
  int iBlkHeight = uiBlkHeight;
  if( regionId == 0 ) //above outside LCU
  {
    iHorMax = std::min( (iCurrX + searchRangeWidth) << iMvShift, ( int ) ((pcCU->cs->pps->getPicWidthInLumaSamples() - iBlkWidth) << iMvShift) );
    iHorMin = std::max( (tempType != RefTemplateType::ABOVE_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrX - searchRangeWidth) << iMvShift );

    iVerMax = (iCurrY - iBlkHeight - offsetLCUY) << iMvShift;
    iVerMin = std::max( (tempType != RefTemplateType::LEFT_TEMPLATE) ? iTemplateSize << iMvShift : 0, ((iCurrY - searchRangeHeight) << iMvShift) );

    iHorMin = iHorMin - iCurrX;
    iHorMax = iHorMax - iCurrX;
    iVerMax = iVerMax - iCurrY;
    iVerMin = iVerMin - iCurrY;
  }
  else if( regionId == 1 ) //left outside LCU
  {
#if JVET_AD0086_ENHANCED_INTRA_TMP
    iHorMax = (iCurrX - iBlkWidth) << iMvShift;
    iHorMin = std::max( (tempType != RefTemplateType::ABOVE_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrX - searchRangeWidth) << iMvShift );

    iVerMin = std::max( (tempType != RefTemplateType::LEFT_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrY - iBlkHeight - offsetLCUY) << iMvShift );
    iVerMax = (iCurrY) << iMvShift;
#else
    iHorMax = (iCurrX - offsetLCUX - iBlkWidth) << iMvShift;
    iHorMin = std::max( (tempType != RefTemplateType::ABOVE_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrX - searchRangeWidth) << iMvShift );

    iVerMin = std::max( (tempType != RefTemplateType::LEFT_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrY - iBlkHeight - offsetLCUY) << iMvShift );
    iVerMax = (iCurrY) << iMvShift;
#endif

    iHorMin = iHorMin - iCurrX;
    iHorMax = iHorMax - iCurrX;
    iVerMax = iVerMax - iCurrY;
    iVerMin = iVerMin - iCurrY;
  }
  else if( regionId == 2 ) //left outside LCU (can reach the bottom row of LCU)
  {
    iHorMin = std::max( (tempType != RefTemplateType::ABOVE_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrX - searchRangeWidth) << iMvShift );
    iHorMax = (iCurrX - offsetLCUX - iBlkWidth) << iMvShift;
    iVerMin = (iCurrY + 1) << iMvShift;
    iVerMax = std::min( pcCU->cs->pps->getPicHeightInLumaSamples() - iBlkHeight, (iCurrY - offsetLCUY + pcCU->cs->sps->getCTUSize() - iBlkHeight) << iMvShift );

    iHorMin = iHorMin - iCurrX;
    iHorMax = iHorMax - iCurrX;
    iVerMax = iVerMax - iCurrY;
    iVerMin = iVerMin - iCurrY;
  }
#if JVET_AD0086_ENHANCED_INTRA_TMP
  else if (regionId == 3)   // within CTU
  {
    iVerMin = std::max( (tempType != RefTemplateType::LEFT_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrY - offsetLCUY - iBlkHeight + 1) << iMvShift );
    iVerMax = (iCurrY - iBlkHeight) << iMvShift;
    iHorMin = std::max( (tempType != RefTemplateType::ABOVE_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrX - iBlkWidth + 1) << iMvShift );
    iHorMax = (iCurrX);

    iHorMin = iHorMin - iCurrX;
    iHorMax = iHorMax - iCurrX;
    iVerMax = iVerMax - iCurrY;
    iVerMin = iVerMin - iCurrY;
  }
#endif
}
#endif
#if JVET_AE0077_EXT_INTRATMP
void clipMvIntraConstraintRefine(int& iHorMin, int& iHorMax, int& iVerMin, int& iVerMax,int pX, int pY, int refinementRange
#if JVET_AG0136_INTRA_TMP_LIC
                                 , const int tmpSampling
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  , const bool isTransferredLeft, const bool isTransferredTop, const int bestRegionId, const bool isExtLeft, const bool isExtTop, const bool isExceptionAllowed
#endif
)
{
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  if (isTransferredLeft)
  {
    iHorMin = isExceptionAllowed && (bestRegionId == 3 || bestRegionId == 5) && isExtLeft ? pX : std::max(iHorMin, pX);
    iHorMax = isExceptionAllowed && bestRegionId == 3 ? pX + tmpSampling - 1 : std::min(iHorMax, pX + tmpSampling - 1);
  }
  else
  {
#endif
#if JVET_AD0086_ENHANCED_INTRA_TMP
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
    iHorMin = isExceptionAllowed && (bestRegionId == 3 || bestRegionId == 5) && isExtLeft ? pX - refinementRange : std::max(iHorMin, pX - refinementRange);
#else
  iHorMin = std::max(iHorMin, pX - refinementRange + (
#if JVET_AG0136_INTRA_TMP_LIC
                                                      tmpSampling
#else
                                                      TMP_SAMPLING
#endif
                                                      % 2 ? 0 : 1));
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  iHorMax = isExceptionAllowed && bestRegionId == 3 ? pX + refinementRange - (
#if JVET_AG0136_INTRA_TMP_LIC
    tmpSampling
#else
    TMP_SAMPLING
#endif
    % 2 ? 0 : 1)
    : std::min(iHorMax, pX + refinementRange - (
#if JVET_AG0136_INTRA_TMP_LIC
      tmpSampling
#else
      TMP_SAMPLING
#endif
      % 2 ? 0 : 1));
#else
  iHorMax = std::min(iHorMax, pX + refinementRange);
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  }
  if (isTransferredTop)
  {
    iVerMin = isExceptionAllowed && bestRegionId == 4 && isExtTop ? pY : std::max(iVerMin, pY);
    iVerMax = isExceptionAllowed && bestRegionId == 1 ? pY + tmpSampling - 1 : std::min(iVerMax, pY + tmpSampling - 1);
}
  else
  {
    iVerMin = isExceptionAllowed && bestRegionId == 4 && isExtTop ? pY - refinementRange : std::max(iVerMin, pY - refinementRange);
#else
  iVerMin = std::max(iVerMin, pY - refinementRange + (
#if JVET_AG0136_INTRA_TMP_LIC
                                                      tmpSampling
#else
                                                      TMP_SAMPLING
#endif
                                                      % 2 ? 0 : 1));
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  iVerMax = isExceptionAllowed && bestRegionId == 1 ? pY + refinementRange - (
#if JVET_AG0136_INTRA_TMP_LIC
    tmpSampling
#else
    TMP_SAMPLING
#endif
    % 2 ? 0 : 1)
    : std::min(iVerMax, pY + refinementRange - (
#if JVET_AG0136_INTRA_TMP_LIC
      tmpSampling
#else
      TMP_SAMPLING
#endif
      % 2 ? 0 : 1));
#else
  iVerMax = std::min(iVerMax, pY + refinementRange);
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  }
#endif
#else
  iHorMin = std::max(iHorMin, pX - refinementRange);
  iHorMax = std::min(iHorMax, pX + refinementRange);
  iVerMin = std::max(iVerMin, pY - refinementRange);
  iVerMax = std::min(iVerMax, pY + refinementRange);
#endif
}
#else
void clipMvIntraConstraintRefine(CodingUnit* pcCU, int regionId, int& iHorMin, int& iHorMax, int& iVerMin, int& iVerMax, unsigned int uiTemplateSize, unsigned int uiBlkWidth, unsigned int uiBlkHeight, int iCurrY, int iCurrX, int offsetLCUY, int offsetLCUX, int pX, int pY, int refinementRange, RefTemplateType tempType)
{
#if JVET_AD0086_ENHANCED_INTRA_TMP
  int searchRangeWidth  = std::max(TMP_SEARCH_RANGE_MULT_FACTOR * (int) uiBlkWidth, TMP_MINSR);
  int searchRangeHeight = std::max(TMP_SEARCH_RANGE_MULT_FACTOR * (int) uiBlkHeight, TMP_MINSR);
#else   
  int searchRangeWidth = TMP_SEARCH_RANGE_MULT_FACTOR * uiBlkWidth;
  int searchRangeHeight = TMP_SEARCH_RANGE_MULT_FACTOR * uiBlkHeight;
#endif  
  int iMvShift = 0;
  int iTemplateSize = uiTemplateSize;
  int iBlkWidth = uiBlkWidth;
  int iBlkHeight = uiBlkHeight;
  if (regionId == 0) //above outside LCU
  {
    iHorMax = std::min((iCurrX + searchRangeWidth) << iMvShift, (int)((pcCU->cs->pps->getPicWidthInLumaSamples() - iBlkWidth) << iMvShift));
    iHorMin = std::max((tempType != RefTemplateType::ABOVE_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrX - searchRangeWidth) << iMvShift);
    iVerMax = (iCurrY - iBlkHeight - offsetLCUY) << iMvShift;
    iVerMin = std::max((tempType != RefTemplateType::LEFT_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrY - searchRangeHeight) << iMvShift);
#if !JVET_AD0086_ENHANCED_INTRA_TMP
    int bestPosX = iCurrX + pX;
    int bestPosY = iCurrY + pY;
    iHorMin = std::max(iHorMin, bestPosX - refinementRange);
    iHorMax = std::min(iHorMax, bestPosX + refinementRange);
    iVerMin = std::max(iVerMin, bestPosY - refinementRange);
    iVerMax = std::min(iVerMax, bestPosY + refinementRange);
    iHorMin = iHorMin - iCurrX;
    iHorMax = iHorMax - iCurrX;
    iVerMax = iVerMax - iCurrY;
    iVerMin = iVerMin - iCurrY;
#endif
  }
  else if (regionId == 1) //left outside LCU
  {
#if JVET_AD0086_ENHANCED_INTRA_TMP
    iHorMax = (iCurrX - iBlkWidth) << iMvShift;
    iHorMin = std::max((tempType != RefTemplateType::ABOVE_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrX - searchRangeWidth) << iMvShift);
    iVerMin = std::max((tempType != RefTemplateType::LEFT_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrY - iBlkHeight - offsetLCUY) << iMvShift);
    iVerMax = (iCurrY) << iMvShift;
#else
    iHorMax = (iCurrX - offsetLCUX - iBlkWidth) << iMvShift;
    iHorMin = std::max((tempType != RefTemplateType::ABOVE_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrX - searchRangeWidth) << iMvShift);
    iVerMin = std::max((tempType != RefTemplateType::LEFT_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrY - iBlkHeight - offsetLCUY) << iMvShift);
    iVerMax = (iCurrY) << iMvShift;
    int bestPosX = iCurrX + pX;
    int bestPosY = iCurrY + pY;
    iHorMin = std::max(iHorMin, bestPosX - refinementRange);
    iHorMax = std::min(iHorMax, bestPosX + refinementRange);
    iVerMin = std::max(iVerMin, bestPosY - refinementRange);
    iVerMax = std::min(iVerMax, bestPosY + refinementRange);
    iHorMin = iHorMin - iCurrX;
    iHorMax = iHorMax - iCurrX;
    iVerMax = iVerMax - iCurrY;
    iVerMin = iVerMin - iCurrY;
#endif
  }
  else if (regionId == 2) //left outside LCU (can reach the bottom row of LCU)
  {
    iHorMin = std::max((tempType != RefTemplateType::ABOVE_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrX - searchRangeWidth) << iMvShift);
    iHorMax = (iCurrX - offsetLCUX - iBlkWidth) << iMvShift;
    iVerMin = (iCurrY + 1) << iMvShift;
    iVerMax = std::min(pcCU->cs->pps->getPicHeightInLumaSamples() - iBlkHeight, (iCurrY - offsetLCUY + pcCU->cs->sps->getCTUSize() - iBlkHeight) << iMvShift);
#if !JVET_AD0086_ENHANCED_INTRA_TMP
    int bestPosX = iCurrX + pX;
    int bestPosY = iCurrY + pY;
    iHorMin = std::max(iHorMin, bestPosX - refinementRange);
    iHorMax = std::min(iHorMax, bestPosX + refinementRange);
    iVerMin = std::max(iVerMin, bestPosY - refinementRange);
    iVerMax = std::min(iVerMax, bestPosY + refinementRange);
    iHorMin = iHorMin - iCurrX;
    iHorMax = iHorMax - iCurrX;
    iVerMax = iVerMax - iCurrY;
    iVerMin = iVerMin - iCurrY;
#endif
  }
  else if (regionId == 3) // within CTU
  {
    iVerMin = std::max((tempType != RefTemplateType::LEFT_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrY - offsetLCUY - iBlkHeight + 1) << iMvShift);
    iVerMax = (iCurrY - iBlkHeight) << iMvShift;
#if JVET_AD0086_ENHANCED_INTRA_TMP
    iHorMin = std::max((tempType != RefTemplateType::ABOVE_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrX - iBlkWidth + 1) << iMvShift);
    iHorMax = (iCurrX) << iMvShift;
#else
    iHorMin = std::max((tempType != RefTemplateType::ABOVE_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrX - offsetLCUX - iBlkWidth + 1) << iMvShift);
    iHorMax = (iCurrX - iBlkWidth) << iMvShift;
    int bestPosX = iCurrX + pX;
    int bestPosY = iCurrY + pY;
    iHorMin = std::max(iHorMin, bestPosX - refinementRange);
    iHorMax = std::min(iHorMax, bestPosX + refinementRange);
    iVerMin = std::max(iVerMin, bestPosY - refinementRange);
    iVerMax = std::min(iVerMax, bestPosY + refinementRange);
    iHorMin = iHorMin - iCurrX;
    iHorMax = iHorMax - iCurrX;
    iVerMin = iVerMin - iCurrY;
    iVerMax = iVerMax - iCurrY;
#endif
  }
#if JVET_AD0086_ENHANCED_INTRA_TMP
  int bestPosX = iCurrX + pX;
  int bestPosY = iCurrY + pY;
  iHorMin      = std::max(iHorMin, bestPosX - refinementRange + (TMP_SAMPLING % 2 ? 0 : 1));
  iHorMax      = std::min(iHorMax, bestPosX + refinementRange);
  iVerMin      = std::max(iVerMin, bestPosY - refinementRange + (TMP_SAMPLING % 2 ? 0 : 1));
  iVerMax      = std::min(iVerMax, bestPosY + refinementRange);
  iHorMin      = iHorMin - iCurrX;
  iHorMax      = iHorMax - iCurrX;
  iVerMin      = iVerMin - iCurrY;
  iVerMax      = iVerMax - iCurrY;
#endif
}
#endif
TempLibFast::TempLibFast()
{
}

TempLibFast::~TempLibFast()
{
}
#if !JVET_AE0077_EXT_INTRATMP && JVET_AD0086_ENHANCED_INTRA_TMP
void TempLibFast::initTemplateDiff( unsigned int uiPatchWidth, unsigned int uiPatchHeight, unsigned int uiBlkWidth, unsigned int uiBlkHeight, int bitDepth )
{
  int maxValue = ((1 << bitDepth) >> (INIT_THRESHOULD_SHIFTBITS)) * (uiPatchHeight * uiPatchWidth - uiBlkHeight * uiBlkWidth);
  m_diffMax = maxValue;
  {
    m_pDiff = maxValue;
  }
}
#endif
void IntraPrediction::getTargetTemplate( CodingUnit* pcCU, unsigned int uiBlkWidth, unsigned int uiBlkHeight, RefTemplateType tempType )
{
  const ComponentID compID = COMPONENT_Y;
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  unsigned int uiPatchWidth = uiBlkWidth + TMP_TEMPLATE_SIZE;
  unsigned int uiPatchHeight = uiBlkHeight + TMP_TEMPLATE_SIZE;
  unsigned int uiTarDepth = floorLog2( std::max( uiBlkHeight, uiBlkWidth ) ) - 2;
  Pel** tarPatch = m_pppTarPatch[uiTarDepth];
#endif
  CompArea area = pcCU->blocks[compID];
  Pel* pCurrStart = pcCU->cs->picture->getRecoBuf( area ).buf;
  ptrdiff_t  uiPicStride = pcCU->cs->picture->getRecoBuf( compID ).stride;
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  unsigned int uiY, uiX;
#endif

  //fill template
  //up-left & up 
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  Pel* tarTemp;
#endif
  if( tempType == RefTemplateType::L_SHAPE_TEMPLATE )
  {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
    m_pppTarPatch = pCurrStart - TMP_TEMPLATE_SIZE * uiPicStride - TMP_TEMPLATE_SIZE;
#else
    Pel* pCurrTemp = pCurrStart - TMP_TEMPLATE_SIZE * uiPicStride - TMP_TEMPLATE_SIZE;
    for( uiY = 0; uiY < TMP_TEMPLATE_SIZE; uiY++ )
    {
      tarTemp = tarPatch[uiY];
      for( uiX = 0; uiX < uiPatchWidth; uiX++ )
      {
        tarTemp[uiX] = pCurrTemp[uiX];
      }
      pCurrTemp += uiPicStride;
    }
    //left
    for( uiY = TMP_TEMPLATE_SIZE; uiY < uiPatchHeight; uiY++ )
    {
      tarTemp = tarPatch[uiY];
      for( uiX = 0; uiX < TMP_TEMPLATE_SIZE; uiX++ )
      {
        tarTemp[uiX] = pCurrTemp[uiX];
      }
      pCurrTemp += uiPicStride;
    }
#endif
  }
  else if( tempType == RefTemplateType::ABOVE_TEMPLATE )
  {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
    m_pppTarPatch = pCurrStart - TMP_TEMPLATE_SIZE * uiPicStride;
#else
    Pel* pCurrTemp = pCurrStart - TMP_TEMPLATE_SIZE * uiPicStride;
    for( uiY = 0; uiY < TMP_TEMPLATE_SIZE; uiY++ )
    {
      tarTemp = tarPatch[uiY];
      for( uiX = 0; uiX < uiBlkWidth; uiX++ )
      {
        tarTemp[uiX] = pCurrTemp[uiX];
      }
      pCurrTemp += uiPicStride;
    }
#endif
  }
  else if( tempType == RefTemplateType::LEFT_TEMPLATE )
  {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
    m_pppTarPatch = pCurrStart - TMP_TEMPLATE_SIZE;
#else
    Pel* pCurrTemp = pCurrStart - TMP_TEMPLATE_SIZE;
    for( uiY = TMP_TEMPLATE_SIZE; uiY < uiPatchHeight; uiY++ )
    {
      tarTemp = tarPatch[uiY];
      for( uiX = 0; uiX < TMP_TEMPLATE_SIZE; uiX++ )
      {
        tarTemp[uiX] = pCurrTemp[uiX];
      }
      pCurrTemp += uiPicStride;
    }
#endif
  }
}

void IntraPrediction::candidateSearchIntra( CodingUnit* pcCU, unsigned int uiBlkWidth, unsigned int uiBlkHeight, RefTemplateType tempType
#if JVET_AG0136_INTRA_TMP_LIC || (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
                                           , const bool bJointCalc
#endif
)
{
  unsigned int uiPatchWidth = uiBlkWidth + TMP_TEMPLATE_SIZE;
  unsigned int uiPatchHeight = uiBlkHeight + TMP_TEMPLATE_SIZE;
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  unsigned int uiTarDepth = floorLog2( std::max( uiBlkWidth, uiBlkHeight ) ) - 2;
#endif

#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  Pel* tarPatch = getTargetPatch();
#else
  Pel** tarPatch = getTargetPatch( uiTarDepth );
#endif
  //Initialize the library for saving the best candidates
#if !JVET_AD0086_ENHANCED_INTRA_TMP
  const ComponentID compID = COMPONENT_Y;
  const int channelBitDepth = pcCU->cs->sps->getBitDepth(toChannelType(compID));
  m_tempLibFast.initTemplateDiff( uiPatchWidth, uiPatchHeight, uiBlkWidth, uiBlkHeight, channelBitDepth );
#endif
  searchCandidateFromOnePicIntra( pcCU, tarPatch, uiPatchWidth, uiPatchHeight, tempType
#if JVET_AG0136_INTRA_TMP_LIC
                                 , bJointCalc ? false : pcCU->tmpLicFlag
#endif
#if JVET_AG0136_INTRA_TMP_LIC || (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
                                 , bJointCalc
#endif
  );
#if !JVET_AD0086_ENHANCED_INTRA_TMP
  //count collected candidate number
  int pDiff = m_tempLibFast.getDiff();
  int maxDiff = m_tempLibFast.getDiffMax();


  if( pDiff < maxDiff )
  {
    m_uiVaildCandiNum = 1;
  }
  else
  {
    m_uiVaildCandiNum = 0;
  }
  pcCU->tmpNumCand = m_uiVaildCandiNum;
#endif
}

#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
void IntraPrediction::searchCandidateFromOnePicIntra(CodingUnit* pcCU, Pel* tarPatch, unsigned int uiPatchWidth, unsigned int uiPatchHeight, RefTemplateType tempType
#else
void IntraPrediction::searchCandidateFromOnePicIntra( CodingUnit* pcCU, Pel** tarPatch, unsigned int uiPatchWidth, unsigned int uiPatchHeight, RefTemplateType tempType 
#endif
#if JVET_AG0136_INTRA_TMP_LIC
                                                     , const bool useMR
#endif
#if JVET_AG0136_INTRA_TMP_LIC || (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
                                                     , const bool bJointCalc
#endif
)
{
#if JVET_AD0086_ENHANCED_INTRA_TMP
#if JVET_AG0136_INTRA_TMP_LIC
  if (bJointCalc)
  {
    m_mtmpCandListUseMR.clear();
    m_mtmpCostListUseMR.clear();
    m_mtmpCandList.clear();
    m_mtmpCostList.clear();
  }
  else
  {
    if (useMR)
    {
      m_mtmpCandListUseMR.clear();
      m_mtmpCostListUseMR.clear();
    }
    else
    {
      m_mtmpCandList.clear();
      m_mtmpCostList.clear();
    }
  }
#else
  m_mtmpCandList.clear();
  m_mtmpCostList.clear();
#endif
  static_vector<TempLibFast, MTMP_NUM_SPARSE> sparseMtmpCandList[3];
  static_vector<uint64_t, MTMP_NUM_SPARSE>    sparseMtmpCostList[3];
#if JVET_AG0136_INTRA_TMP_LIC
  static const int TMP_SAMPLING = pcCU->slice->getSPS()->getItmpLicMode() ? TMP_SAMPLING_LIC_MODE_1 : TMP_SAMPLING_LIC_MODE_0;
  static_vector<TempLibFast, MTMP_NUM_SPARSE> sparseMtmpCandListSupp[3];
  static_vector<uint64_t, MTMP_NUM_SPARSE> sparseMtmpCostListSupp[3];
  int mtmpNumSparse[3];
  int mtmpNumSparseForLic[3] = { pcCU->slice->getSPS()->getItmpLicMode() ? MTMP_NUM_SPARSE : MTMP_NUM_SPARSE_FOR_LIC, pcCU->slice->getSPS()->getItmpLicMode() ? TL_NUM_SPARSE : TL_NUM_SPARSE_FOR_LIC, pcCU->slice->getSPS()->getItmpLicMode() ? TL_NUM_SPARSE : TL_NUM_SPARSE_FOR_LIC };
  if ((!pcCU->cs->pcv->isEncoder || !bJointCalc) && pcCU->tmpFlag && (pcCU->tmpLicFlag || pcCU->ibcLicFlag))
  {
    mtmpNumSparse[0] = mtmpNumSparseForLic[0];
    mtmpNumSparse[1] = mtmpNumSparseForLic[1];
    mtmpNumSparse[2] = mtmpNumSparseForLic[2];
  }
  else
  {
    mtmpNumSparse[0] = MTMP_NUM_SPARSE;
    mtmpNumSparse[1] = TL_NUM_SPARSE;
    mtmpNumSparse[2] = TL_NUM_SPARSE;
  }
#else
  int                                         mtmpNumSparse[3] = { MTMP_NUM_SPARSE, TL_NUM_SPARSE, TL_NUM_SPARSE };
#endif
#endif

  const ComponentID compID      = COMPONENT_Y;
  unsigned int      uiBlkWidth  = uiPatchWidth - TMP_TEMPLATE_SIZE;
  unsigned int      uiBlkHeight = uiPatchHeight - TMP_TEMPLATE_SIZE;

#if !JVET_AD0086_ENHANCED_INTRA_TMP
  int      pX        = m_tempLibFast.getX();
  int      pY        = m_tempLibFast.getY();
  int      pDiff     = m_tempLibFast.getDiff();
#endif
  CompArea area      = pcCU->blocks[compID];
  ptrdiff_t      refStride = pcCU->cs->picture->getRecoBuf(compID).stride;

  Pel* ref = pcCU->cs->picture->getRecoBuf( area ).buf;

  setRefPicUsed( ref ); //facilitate the access of each candidate point 
  setStride( refStride );

#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  const int iCurrY = area.pos().y;
  const int iCurrX = area.pos().x;
#else
  Mv cTmpMvPred;
  cTmpMvPred.setZero();

  unsigned int uiCUPelY = area.pos().y;
  unsigned int uiCUPelX = area.pos().x;
  int          blkX     = 0;
  int          blkY     = 0;
  int          iCurrY   = uiCUPelY + blkY;
  int          iCurrX   = uiCUPelX + blkX;
#endif

  Position ctuRsAddr  = CU::getCtuXYAddr(*pcCU);
  int      offsetLCUY = iCurrY - ctuRsAddr.y;
  int      offsetLCUX = iCurrX - ctuRsAddr.x;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  const int offset = TMP_SAMPLING >> 1;
#endif

  int iYOffset, iXOffset;
#if JVET_AD0086_ENHANCED_INTRA_TMP
  int numPixTopLeft = uiPatchWidth * TMP_TEMPLATE_SIZE + TMP_TEMPLATE_SIZE * uiBlkHeight;
  int numPixTop     = uiBlkWidth * TMP_TEMPLATE_SIZE;
  int numPixLeft    = TMP_TEMPLATE_SIZE * uiBlkHeight;
  const int channelBitDepth = pcCU->cs->sps->getBitDepth(toChannelType(compID));
  int       diff[3];
#if JVET_AG0136_INTRA_TMP_LIC
  const int factorInitSupp = (1 << channelBitDepth) >> INIT_THRESHOLD_SHIFTBITS_SUPP;
  const int factorInitBase = !bJointCalc && useMR ? factorInitSupp : (1 << channelBitDepth) >> INIT_THRESHOULD_SHIFTBITS;
  int pDiff[3] = { factorInitBase * numPixTopLeft, factorInitBase * numPixTop, factorInitBase * numPixLeft };
  int pDiffSupp[3] = { factorInitSupp * numPixTopLeft, factorInitSupp * numPixTop, factorInitSupp * numPixLeft };
  int diffSupp[3];
#else
  int       pDiff[3];
  pDiff[0] = ((1 << channelBitDepth) >> (INIT_THRESHOULD_SHIFTBITS)) * numPixTopLeft;
  pDiff[1] = ((1 << channelBitDepth) >> (INIT_THRESHOULD_SHIFTBITS)) * numPixTop;
  pDiff[2] = ((1 << channelBitDepth) >> (INIT_THRESHOULD_SHIFTBITS)) * numPixLeft;
#endif
#else
  int diff;
#endif
  Pel* refCurr;

#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  const int iRefine = 1;
  const int iRefineRange = TMP_SAMPLING >> 1;
  const int tmpMrgRefWind = 5;
  const Mv  bvOffSparseTL = Mv(iRefineRange, iRefineRange);
  const Mv  bvOffSparseBR = Mv(iRefineRange, iRefineRange);
  const Mv  bvOffMerge = Mv(tmpMrgRefWind, tmpMrgRefWind);
  const Mv  bvOffArbvp = Mv(EBVP_RANGE, EBVP_RANGE);
  Mv        regTL, regBR, bvMrg;
  Mv        iMrgWindTL, iMrgWindBR;
  bool      bRegOverlap = false;
#endif
#if JVET_AD0086_ENHANCED_INTRA_TMP
#if JVET_AE0077_EXT_INTRATMP
  const int regionNum = 6;
#else
  const int regionNum = 4;
#endif
#else
  const int regionNum = 3;
#endif
#if !JVET_AD0086_ENHANCED_INTRA_TMP
  int mvYMins[regionNum + 1];
  int mvYMaxs[regionNum + 1];
  int mvXMins[regionNum + 1];
  int mvXMaxs[regionNum + 1];
#else
  int mvYMins[regionNum];
  int mvYMaxs[regionNum];
  int mvXMins[regionNum];
  int mvXMaxs[regionNum];
#endif
  int regionId = 0;
#if JVET_AE0077_EXT_INTRATMP
  int bestRegionId = regionNum;
#else
  int bestRegionId = 4;
#endif
#if JVET_AD0086_ENHANCED_INTRA_TMP
  bool needTopLeft =
    pcCU->cs->pcv->isEncoder
      ? true
      : (pcCU->tmpFusionFlag ? (((pcCU->tmpIdx % TMP_GROUP_IDX) + 1) * TMP_FUSION_NUM) : pcCU->tmpIdx + 1) > (MTMP_NUM - TL_NUM * 2) ? true : false;
#if JVET_AG0136_INTRA_TMP_LIC 
  int log2SizeTop = 0;
  int log2SizeLeft = 0;
  int sizeTopLeft = 0;
  int topTargetMean = 0;
  int leftTargetMean = 0;
  if (useMR || bJointCalc)
  {
    log2SizeTop = floorLog2(TMP_TEMPLATE_SIZE * uiBlkWidth);
    log2SizeLeft = floorLog2(uiBlkHeight * TMP_TEMPLATE_SIZE);
    sizeTopLeft = (uiBlkHeight + uiPatchWidth) * TMP_TEMPLATE_SIZE;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
    m_calcTargetMean(tarPatch, m_uiPicStride, uiPatchWidth, uiPatchHeight, tempType, needTopLeft ? 3 : 0, log2SizeTop, log2SizeLeft, sizeTopLeft, topTargetMean, leftTargetMean);
#else
    m_calcTargetMean(tarPatch, uiPatchWidth, uiPatchHeight, tempType, needTopLeft ? 3 : 0, log2SizeTop, log2SizeLeft, sizeTopLeft, topTargetMean, leftTargetMean);
#endif
#if JVET_AH0200_INTRA_TMP_BV_REORDER
    m_log2SizeTop = log2SizeTop;
    m_log2SizeLeft = log2SizeLeft;
    m_sizeTopLeft = sizeTopLeft;
    m_topMeanTar = topTargetMean;
    m_leftMeanTar = leftTargetMean;
#endif
  }
#endif
  for (regionId = 0; regionId < regionNum; regionId++)
  {
    clipMvIntraConstraint(pcCU, regionId, mvXMins[regionId], mvXMaxs[regionId], mvYMins[regionId], mvYMaxs[regionId],
                          TMP_TEMPLATE_SIZE, uiBlkWidth, uiBlkHeight, iCurrY, iCurrX, offsetLCUY, offsetLCUX, tempType);
  }
#if JVET_AG0151_INTRA_TMP_MERGE_MODE
  if (!bJointCalc && pcCU->cs->pcv->isEncoder)
  {
    m_bvBasedMergeCandidates.clear();
#if JVET_AH0200_INTRA_TMP_BV_REORDER
    m_sgpmMvBasedMergeCandidates.clear();
#endif
    PU::getItmpMergeCandidate(*pcCU->firstPU, m_bvBasedMergeCandidates
#if JVET_AH0200_INTRA_TMP_BV_REORDER
      , m_sgpmMvBasedMergeCandidates
#endif
    );
  }
  std::vector<int> bvRegionIdList(m_bvBasedMergeCandidates.size(), regionNum);
#endif
  for (int checkIdx = 0; checkIdx < regionNum; checkIdx++)
  {
    regionId = (checkIdx + 3) % regionNum;   // 3->0->1->2

    int mvYMin = mvYMins[regionId];
    int mvYMax = mvYMaxs[regionId];
    int mvXMin = mvXMins[regionId];
    int mvXMax = mvXMaxs[regionId];
    if (mvYMax < mvYMin || mvXMax < mvXMin)
    {
      continue;
    }
#if JVET_AG0151_INTRA_TMP_MERGE_MODE
    for (int mergeCandIdx = 0; mergeCandIdx < m_bvBasedMergeCandidates.size(); mergeCandIdx++)
    {
      Mv mergeCand = m_bvBasedMergeCandidates[mergeCandIdx];
      if (mergeCand.getHor() >= mvXMin && mergeCand.getHor() <= mvXMax && mergeCand.getVer() >= mvYMin && mergeCand.getVer() <= mvYMax) // merge candidate is inside itmp region
      {
        bvRegionIdList[mergeCandIdx] = regionId;
      }
    }
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
    const int numInitMrg = static_cast<int>(m_bvBasedMergeCandidates.size());
    if (uiBlkWidth <= 8 && uiBlkHeight <= 8)
    {
      regTL = Mv(mvXMins[regionId], mvYMins[regionId]);
      regBR = Mv(mvXMaxs[regionId], mvYMaxs[regionId]);
      bRegOverlap = false;
      for (int mrgIdx = 0; mrgIdx < numInitMrg; mrgIdx++)
      {
        bvMrg = m_bvBasedMergeCandidates[mrgIdx];
        iMrgWindTL = bvMrg - bvOffMerge;
        iMrgWindBR = bvMrg + bvOffMerge;

        if ((regTL.hor >= iMrgWindTL.hor) && (regTL.ver >= iMrgWindTL.ver) && (regBR.hor <= iMrgWindBR.hor) && (regBR.ver <= iMrgWindBR.ver))
        {
          bRegOverlap = true;
          break;
        }
      }
      if (bRegOverlap)
      {
        continue;
      }
    }
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
    int shiftX = 0;
    for (iYOffset = mvYMax; iYOffset >= mvYMin; iYOffset -= TMP_SAMPLING)
    {
      shiftX = (mvXMax != mvXMin) ? (shiftX % TMP_SAMPLING) : 0;
      bool isAvailablePairFound{ false };
      for (iXOffset = mvXMax - shiftX++; iXOffset >= mvXMin; iXOffset -= TMP_SAMPLING)
      {
        int iXOffsetMetric = iXOffset + offset;
        int iYOffsetMetric = iYOffset + offset;
        bool isTransferredLeft = false;
        bool isTransferredTop = false;
        if (iXOffsetMetric > mvXMax)
        {
          iXOffsetMetric = iXOffset;
          isTransferredLeft = true;
        }
        if (iYOffsetMetric > mvYMax)
        {
          iYOffsetMetric = iYOffset;
          isTransferredTop = true;
        }
#else
    for (iYOffset = mvYMax; iYOffset >= mvYMin; iYOffset -= TMP_SAMPLING)
    {
      for (iXOffset = mvXMax; iXOffset >= mvXMin; iXOffset -= TMP_SAMPLING)
      {
#endif
#if JVET_AE0077_EXT_INTRATMP
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        if ((regionId == 4 || regionId == 5) && !isAvailablePairFound)
#else
        if (regionId == 4 || regionId == 5)
#endif
        {
          Position bottomRight(iCurrX + iXOffset + uiBlkWidth - 1, iCurrY + iYOffset + uiBlkHeight - 1);
          if (!pcCU->cs->isDecomp(bottomRight, ChannelType::LUMA))
          {
            continue;
          }
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
          else
          {
            if (bJointCalc || useMR)
            {
              if (!pcCU->cs->isDecomp(Position(iCurrX + iXOffsetMetric + uiBlkWidth - 1, iCurrY + iYOffsetMetric + uiBlkHeight - 1), ChannelType::LUMA))
              {
                iXOffsetMetric = iXOffset;
                iYOffsetMetric = iYOffset;
                isTransferredLeft = true;
                isTransferredTop = true;
              }
              else
              {
                isAvailablePairFound = true;
              }
            }
            else
            {
              isAvailablePairFound = true;
            }
          }
#endif
        }
#endif
        refCurr = ref + iYOffset * refStride + iXOffset;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        int licShift = 0;
        if (!isTransferredLeft)
        {
          licShift += offset;
        }
        if (!isTransferredTop)
        {
          licShift += offset * int(m_uiPicStride);
        }
#endif

#if JVET_AG0136_INTRA_TMP_LIC
        if (bJointCalc)
        {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
          m_calcTemplateDiffJointSadMrsad(refCurr, refStride, tarPatch, m_uiPicStride, uiPatchWidth, uiPatchHeight, diff, diffSupp, pDiff, pDiffSupp, tempType, log2SizeTop, log2SizeLeft, sizeTopLeft, topTargetMean, leftTargetMean, licShift);
#else
          m_calcTemplateDiffJointSadMrsad(refCurr, refStride, tarPatch, uiPatchWidth, uiPatchHeight, diff, diffSupp, pDiff, pDiffSupp, tempType, log2SizeTop, log2SizeLeft, sizeTopLeft, topTargetMean, leftTargetMean);
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
          for (int temIdx = 0; temIdx < (needTopLeft ? 3 : 1); temIdx++)
#else
          for (int temIdx = 0; temIdx < 3; temIdx++)
#endif
          {
            if (diffSupp[temIdx] < pDiffSupp[temIdx])
            {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
              updateCandListTmp(TempLibFast(iXOffsetMetric, iYOffsetMetric, Mv(iXOffsetMetric, iYOffsetMetric) - bvOffSparseTL, Mv(iXOffsetMetric, iYOffsetMetric) + bvOffSparseBR, isTransferredLeft, isTransferredTop, regionId), diffSupp[temIdx], sparseMtmpCandListSupp[temIdx], sparseMtmpCostListSupp[temIdx], mtmpNumSparseForLic[temIdx]);
#else
              updateCandListTmp(TempLibFast(iXOffset, iYOffset, regionId), diffSupp[temIdx], sparseMtmpCandListSupp[temIdx], sparseMtmpCostListSupp[temIdx], mtmpNumSparseForLic[temIdx]);
#endif
              if (sparseMtmpCandListSupp[temIdx].size() == mtmpNumSparseForLic[temIdx])
              {
                pDiffSupp[temIdx] = std::min((int) sparseMtmpCostListSupp[temIdx][mtmpNumSparseForLic[temIdx] - 1], pDiffSupp[temIdx]);
              }
            }
          }
        }
        else
        {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
          m_calcTemplateDiff(pcCU->tmpLicFlag ? refCurr + licShift : refCurr, refStride, tarPatch, m_uiPicStride, uiPatchWidth, uiPatchHeight, diff, pDiff, tempType, needTopLeft ? 3 : 0, useMR, log2SizeTop, log2SizeLeft, sizeTopLeft, topTargetMean, leftTargetMean);
#else
          m_calcTemplateDiff(refCurr, refStride, tarPatch, uiPatchWidth, uiPatchHeight, diff, pDiff, tempType, needTopLeft ? 3 : 0, useMR, log2SizeTop, log2SizeLeft, sizeTopLeft, topTargetMean, leftTargetMean);
#endif
        }
#else
        m_calcTemplateDiff(refCurr, refStride, tarPatch, uiPatchWidth, uiPatchHeight, diff, pDiff, tempType, needTopLeft ? 3 : 0);
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        for (int temIdx = 0; temIdx < (needTopLeft ? 3 : 1); temIdx++)
#else
        for (int temIdx = 0; temIdx < 3; temIdx++)
#endif
        {
          if (diff[temIdx] < pDiff[temIdx])
          {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
            int curXoffset = (!bJointCalc && (useMR)) ? iXOffsetMetric : iXOffset;
            int curYoffset = (!bJointCalc && (useMR)) ? iYOffsetMetric : iYOffset;
            updateCandListTmp(TempLibFast(curXoffset, curYoffset, Mv(curXoffset, curYoffset) - bvOffSparseTL, Mv(curXoffset, curYoffset) + bvOffSparseBR, !bJointCalc && (useMR) ? isTransferredLeft : false, !bJointCalc && (useMR) ? isTransferredTop : false, regionId), diff[temIdx], sparseMtmpCandList[temIdx], sparseMtmpCostList[temIdx], mtmpNumSparse[temIdx]);
#else
            updateCandListTmp(TempLibFast(iXOffset, iYOffset, regionId), diff[temIdx],
                           sparseMtmpCandList[temIdx], sparseMtmpCostList[temIdx], mtmpNumSparse[temIdx]);
#endif
            if (sparseMtmpCandList[temIdx].size() == mtmpNumSparse[temIdx])
            {
              pDiff[temIdx] = std::min((int) sparseMtmpCostList[temIdx][mtmpNumSparse[temIdx] - 1], pDiff[temIdx]);
            }
          }
        }
      }
    }
  }
#else
  //1. check the near pixels within LCU
  //above pixels in LCU
  int iTemplateSize = TMP_TEMPLATE_SIZE;
  int iBlkWidth = uiBlkWidth;
  int iBlkHeight = uiBlkHeight;

  //check within CTU pixels
  for( regionId = regionNum; regionId < regionNum+1; regionId++ )
  {
    clipMvIntraConstraint(pcCU, regionId, mvXMins[regionId], mvXMaxs[regionId], mvYMins[regionId], mvYMaxs[regionId],
      TMP_TEMPLATE_SIZE, uiBlkWidth, uiBlkHeight, iCurrY, iCurrX, offsetLCUY, offsetLCUX, tempType);

    int mvYMin = mvYMins[regionId];
    int mvYMax = mvYMaxs[regionId];
    int mvXMin = mvXMins[regionId];
    int mvXMax = mvXMaxs[regionId];
    if( mvYMax < mvYMin || mvXMax < mvXMin )
    {
      continue;
    }
    for (iYOffset = mvYMax; iYOffset >= mvYMin; iYOffset -= TMP_SAMPLING)
    {
      for (iXOffset = mvXMax; iXOffset >= mvXMin; iXOffset -= TMP_SAMPLING)
      {
        refCurr = ref + iYOffset * refStride + iXOffset;
        diff = m_calcTemplateDiff( refCurr, refStride, tarPatch, uiPatchWidth, uiPatchHeight, pDiff, tempType );
        if( diff < (pDiff) )
        {
          insertNode( diff, iXOffset, iYOffset, pDiff, pX, pY );
          bestRegionId = regionId;
        }
        if( pDiff == 0 )
        {
          regionId++;
        }
      }
    }
  }

  //2. check the pixels outside CTU
  for( regionId = 0; regionId < regionNum; regionId++ )
  {
    // this function fills in the range the template matching for pixels outside the current CTU
    clipMvIntraConstraint(pcCU, regionId, mvXMins[regionId], mvXMaxs[regionId], mvYMins[regionId], mvYMaxs[regionId],
                          TMP_TEMPLATE_SIZE, uiBlkWidth, uiBlkHeight, iCurrY, iCurrX, offsetLCUY, offsetLCUX, tempType);
  }

  for( regionId = 0; regionId < regionNum; regionId++ )
  {
    int mvYMin = mvYMins[regionId];
    int mvYMax = mvYMaxs[regionId];
    int mvXMin = mvXMins[regionId];
    int mvXMax = mvXMaxs[regionId];
    if( mvYMax < mvYMin || mvXMax < mvXMin )
    {
      continue;
    }
    for (iYOffset = mvYMax; iYOffset >= mvYMin; iYOffset -= TMP_SAMPLING)
    {
      for (iXOffset = mvXMax; iXOffset >= mvXMin; iXOffset -= TMP_SAMPLING)
      {
        refCurr = ref + iYOffset * refStride + iXOffset;
        diff = m_calcTemplateDiff( refCurr, refStride, tarPatch, uiPatchWidth, uiPatchHeight, pDiff, tempType );

        if( diff < (pDiff) )
        {
          insertNode( diff, iXOffset, iYOffset, pDiff, pX, pY );
          bestRegionId = regionId;
        }

        if( pDiff == 0 )
        {
          regionId = regionNum;
        }
      }
    }
  }
#endif 
#if JVET_AG0151_INTRA_TMP_MERGE_MODE
  std::vector<Mv> bvBasedMergeCandidatesITMP;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  bvBasedMergeCandidatesITMP = m_bvBasedMergeCandidates;
  std::vector<Mv> bvBasedMergeCandidatesOut;
  std::vector<Mv> bvBasedMergeCandidatesIn;
  for (int iBv = 0; iBv < bvRegionIdList.size(); iBv++)
  {
    if (bvRegionIdList[iBv] == TMP_MRG_REG_ID)
    {
      bvBasedMergeCandidatesOut.push_back(m_bvBasedMergeCandidates[iBv]);
    }
    else
    {
      bvBasedMergeCandidatesIn.push_back(m_bvBasedMergeCandidates[iBv]);
    }
  }
  bvBasedMergeCandidatesOut.insert(bvBasedMergeCandidatesOut.end(), bvBasedMergeCandidatesIn.begin(), bvBasedMergeCandidatesIn.end());
  bvBasedMergeCandidatesITMP = bvBasedMergeCandidatesOut;
#else
  if (m_bvBasedMergeCandidates.size() > TMP_NUM_MERGE_CANDS)
  {
    std::vector<Mv> bvBasedMergeCandidatesOut;
    std::vector<Mv> bvBasedMergeCandidatesIn;
    for (int iBv = 0; iBv < bvRegionIdList.size(); iBv++)
    {
      if (bvRegionIdList[iBv] == regionNum)
      {
        bvBasedMergeCandidatesOut.push_back(m_bvBasedMergeCandidates[iBv]);
      }
      else
      {
        bvBasedMergeCandidatesIn.push_back(m_bvBasedMergeCandidates[iBv]);
      }
    }

    if (bvBasedMergeCandidatesOut.size() < TMP_NUM_MERGE_CANDS)
    {
      bvBasedMergeCandidatesOut.insert(bvBasedMergeCandidatesOut.end(), bvBasedMergeCandidatesIn.begin(), bvBasedMergeCandidatesIn.end());
      if (bvBasedMergeCandidatesOut.size() > TMP_NUM_MERGE_CANDS)
      {
        bvBasedMergeCandidatesOut.resize(TMP_NUM_MERGE_CANDS);
      }
    }
    else
    {
      bvBasedMergeCandidatesOut.resize(TMP_NUM_MERGE_CANDS);
    }

    bvBasedMergeCandidatesITMP = bvBasedMergeCandidatesOut;
  }
  else
  {
    bvBasedMergeCandidatesITMP = m_bvBasedMergeCandidates;
  }
#endif
#if JVET_AH0055_INTRA_TMP_ARBVP
  const int numNeighborMerge = (int)bvBasedMergeCandidatesITMP.size();
  const int totalNum = numNeighborMerge + NUM_TMP_ARBVP;
  const CodingStructure& cs = *pcCU->cs;
  const PredictionUnit& pu = *cs.getPU(area.pos(), ChannelType::LUMA);
  Position posCand[5] = { pu.Y().center(), pu.Y().topLeft(), pu.Y().topRight(), pu.Y().bottomLeft(), pu.Y().bottomRight() };
  int        offsetX = 0, offsetY = 0, start = 0, end = 0;
  Mv         cMv;

  do
  {
    start = end;
    end = (int)bvBasedMergeCandidatesITMP.size();
    for (int mergeIndex = start; mergeIndex < end && bvBasedMergeCandidatesITMP.size() < totalNum; mergeIndex++)
    {
      cMv = bvBasedMergeCandidatesITMP[mergeIndex];
      offsetX = cMv.getHor();
      offsetY = cMv.getVer();
      for (int n = 0; n < 5 && bvBasedMergeCandidatesITMP.size() < totalNum; n++)
      {
        const PredictionUnit* puCascaded = pu.cs->getPURestricted(posCand[n].offset(offsetX, offsetY), pu, pu.chType);

        if (!puCascaded || ((puCascaded->cu->predMode != MODE_IBC) && (!puCascaded->cu->tmpFlag)))
        {
          continue;
        }

        Mv arbv = cMv + puCascaded->bv;
        if (PU::validItmpBv(pu, arbv.hor, arbv.ver))
        {
          if (!PU::CheckBvAvailable(bvBasedMergeCandidatesITMP, arbv))
          {
            bvBasedMergeCandidatesITMP.push_back(arbv);

            if (bvBasedMergeCandidatesITMP.size() >= totalNum)
            {
              break;
            }
          }
        }
        if (PU::validItmpBv(pu, puCascaded->bv.hor, puCascaded->bv.ver))
        {
          if (!PU::CheckBvAvailable(bvBasedMergeCandidatesITMP, puCascaded->bv))
          {
            bvBasedMergeCandidatesITMP.push_back(puCascaded->bv);

            if (bvBasedMergeCandidatesITMP.size() >= totalNum)
            {
              break;
            }
          }
        }
        if ((puCascaded->cu->predMode == MODE_IBC && puCascaded->interDir == 3) || (puCascaded->cu->tmpFlag && puCascaded->cu->tmpIdx > 0
#if JVET_AG0136_INTRA_TMP_LIC
          && !puCascaded->cu->tmpLicFlag
#endif
          ))
        {
          Mv bv;
          if (puCascaded->cu->predMode == MODE_IBC)
          {
            bv = puCascaded->mv[REF_PIC_LIST_1];
            bv.changePrecision(MvPrecision::INTERNAL, MvPrecision::ONE);
          }
          else
          {
            bv = Mv(puCascaded->cu->tmpXdisp, puCascaded->cu->tmpYdisp);
          }
          Mv arbv2 = cMv + bv;
          if (PU::validItmpBv(pu, arbv2.hor, arbv2.ver))
          {
            if (!PU::CheckBvAvailable(bvBasedMergeCandidatesITMP, arbv2))
            {
              bvBasedMergeCandidatesITMP.push_back(arbv2);

              if (bvBasedMergeCandidatesITMP.size() >= totalNum)
              {
                break;
              }
            }
          }
          if (PU::validItmpBv(pu, bv.hor, bv.ver))
          {
            if (!PU::CheckBvAvailable(bvBasedMergeCandidatesITMP, bv))
            {
              bvBasedMergeCandidatesITMP.push_back(bv);

              if (bvBasedMergeCandidatesITMP.size() >= totalNum)
              {
                break;
              }
            }
          }
        }
      }
    }
  } while (bvBasedMergeCandidatesITMP.size() > end && bvBasedMergeCandidatesITMP.size() < totalNum);
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  // Add ARBVPs based on sparse candidates
  std::vector<Mv> bvBasedMergeCandidatesITMPSupp;
  bvBasedMergeCandidatesITMPSupp = bvBasedMergeCandidatesITMP;

  PU::getSparseArBvMergeCandidate(pu, bvBasedMergeCandidatesITMP, sparseMtmpCandList[0]);
  if (bJointCalc)
  {
    PU::getSparseArBvMergeCandidate(pu, bvBasedMergeCandidatesITMPSupp, sparseMtmpCandListSupp[0]);
  }

  // Clustering of the Merge and ARBVP candidates based on refinement window
  bool clustMrgReg[3] = { false, false, false };
  bool clustMrgSupp[3] = { false, false, false };
  Mv   iMergeWindTL, iMergeWindBR;
  Mv   iSparseWindTL, iSparseWindBR;
  Mv   mergeCand, sparseCand;
  bool bOverlap = false;

  for (int iM = 0; iM < bvBasedMergeCandidatesITMP.size(); iM++)
  {
    mergeCand = bvBasedMergeCandidatesITMP[iM];
    iMergeWindTL = (iM < numNeighborMerge) ? mergeCand - bvOffMerge : mergeCand - bvOffArbvp;
    iMergeWindBR = (iM < numNeighborMerge) ? mergeCand + bvOffMerge : mergeCand + bvOffArbvp;
    regionId = (iM < numNeighborMerge) ? TMP_MRG_REG_ID : TMP_MRG_REG_ID + 1;
    refCurr = ref + mergeCand.ver * refStride + mergeCand.hor;

    for (int temIdx = 0; temIdx < (needTopLeft ? 3 : 1); temIdx++)
    {
      m_calcTemplateDiff(refCurr, refStride, tarPatch, m_uiPicStride, uiPatchWidth, uiPatchHeight, diff, pDiff, tempType, needTopLeft ? 3 : 0, useMR, log2SizeTop, log2SizeLeft, sizeTopLeft, topTargetMean, leftTargetMean);
      bOverlap = false;
      for (int i = 0; i < sparseMtmpCandList[temIdx].size(); i++)
      {
        sparseCand = Mv(sparseMtmpCandList[temIdx][i].m_pX, sparseMtmpCandList[temIdx][i].m_pY);
        if (mergeCand == sparseCand)
        {
          clustMrgReg[temIdx] = true;
          bOverlap = true;
          break;
        }

        iSparseWindTL = sparseMtmpCandList[temIdx][i].m_windTL;
        iSparseWindBR = sparseMtmpCandList[temIdx][i].m_windBR;
        if (!((iMergeWindBR.hor < iSparseWindTL.hor) || (iMergeWindTL.hor > iSparseWindBR.hor))
          && !((iMergeWindBR.ver < iSparseWindTL.ver) || (iMergeWindTL.ver > iSparseWindBR.ver)))
        {
          iSparseWindTL =
            Mv(std::min(iSparseWindTL.hor, iMergeWindTL.hor), std::min(iSparseWindTL.ver, iMergeWindTL.ver));
          iSparseWindBR =
            Mv(std::max(iSparseWindBR.hor, iMergeWindBR.hor), std::max(iSparseWindBR.ver, iMergeWindBR.ver));

          if (diff[temIdx] < sparseMtmpCostList[temIdx][i])
          {
            sparseMtmpCandList[temIdx].erase(sparseMtmpCandList[temIdx].begin() + i);
            sparseMtmpCostList[temIdx].erase(sparseMtmpCostList[temIdx].begin() + i);
            updateCandListTmp(TempLibFast(mergeCand.hor, mergeCand.ver, iSparseWindTL, iSparseWindBR, false, false, regionId),
              diff[temIdx], sparseMtmpCandList[temIdx], sparseMtmpCostList[temIdx], mtmpNumSparse[temIdx]);
            if (sparseMtmpCandList[temIdx].size() == mtmpNumSparse[temIdx])
            {
              pDiff[temIdx] = std::min(static_cast<int>(sparseMtmpCostList[temIdx][mtmpNumSparse[temIdx] - 1]), pDiff[temIdx]);
            }
          }
          else
          {
            sparseMtmpCandList[temIdx][i].m_windTL = iSparseWindTL;
            sparseMtmpCandList[temIdx][i].m_windBR = iSparseWindBR;
            sparseMtmpCandList[temIdx][i].m_rId = regionId;
          }
          clustMrgReg[temIdx] = true;
          bOverlap = true;
          break;
        }
      }
      if (!bOverlap)
      {
        if (diff[temIdx] < pDiff[temIdx])
        {
          updateCandListTmp(TempLibFast(mergeCand.hor, mergeCand.ver, iMergeWindTL, iMergeWindBR, false, false, regionId), diff[temIdx],
            sparseMtmpCandList[temIdx], sparseMtmpCostList[temIdx], mtmpNumSparse[temIdx]);
          if (sparseMtmpCandList[temIdx].size() == mtmpNumSparse[temIdx])
          {
            pDiff[temIdx] = std::min(static_cast<int>(sparseMtmpCostList[temIdx][mtmpNumSparse[temIdx] - 1]), pDiff[temIdx]);
          }
          clustMrgReg[temIdx] = true;
        }
      }
    }
  }

  if (bJointCalc)
  {
    for (int iM = 0; iM < bvBasedMergeCandidatesITMPSupp.size(); iM++)
    {
      mergeCand = bvBasedMergeCandidatesITMPSupp[iM];
      iMergeWindTL = (iM < numNeighborMerge) ? mergeCand - bvOffMerge : mergeCand - bvOffArbvp;
      iMergeWindBR = (iM < numNeighborMerge) ? mergeCand + bvOffMerge : mergeCand + bvOffArbvp;
      regionId = (iM < numNeighborMerge) ? TMP_MRG_REG_ID : TMP_MRG_REG_ID + 1;
      refCurr = ref + mergeCand.ver * refStride + mergeCand.hor;

      for (int temIdx = 0; temIdx < (needTopLeft ? 3 : 1); temIdx++)
      {
        m_calcTemplateDiff(refCurr, refStride, tarPatch, m_uiPicStride, uiPatchWidth, uiPatchHeight, diffSupp, pDiffSupp, tempType, needTopLeft ? 3 : 0, true, log2SizeTop, log2SizeLeft, sizeTopLeft, topTargetMean, leftTargetMean);
        bOverlap = false;
        for (int i = 0; i < sparseMtmpCandListSupp[temIdx].size(); i++)
        {
          sparseCand = Mv(sparseMtmpCandListSupp[temIdx][i].m_pX, sparseMtmpCandListSupp[temIdx][i].m_pY);
          if (mergeCand == sparseCand)
          {
            clustMrgSupp[temIdx] = true;
            bOverlap = true;
            break;
          }

          iSparseWindTL = sparseMtmpCandListSupp[temIdx][i].m_windTL;
          iSparseWindBR = sparseMtmpCandListSupp[temIdx][i].m_windBR;
          if (!((iMergeWindBR.hor < iSparseWindTL.hor) || (iMergeWindTL.hor > iSparseWindBR.hor)) && !((iMergeWindBR.ver < iSparseWindTL.ver) || (iMergeWindTL.ver > iSparseWindBR.ver)))
          {
            iSparseWindTL = Mv(std::min(iSparseWindTL.hor, iMergeWindTL.hor), std::min(iSparseWindTL.ver, iMergeWindTL.ver));
            iSparseWindBR = Mv(std::max(iSparseWindBR.hor, iMergeWindBR.hor), std::max(iSparseWindBR.ver, iMergeWindBR.ver));

            if (diffSupp[temIdx] < sparseMtmpCostListSupp[temIdx][i])
            {
              sparseMtmpCandListSupp[temIdx].erase(sparseMtmpCandListSupp[temIdx].begin() + i);
              sparseMtmpCostListSupp[temIdx].erase(sparseMtmpCostListSupp[temIdx].begin() + i);
              updateCandListTmp(TempLibFast(mergeCand.hor, mergeCand.ver, iSparseWindTL, iSparseWindBR, false, false, regionId), diffSupp[temIdx], sparseMtmpCandListSupp[temIdx], sparseMtmpCostListSupp[temIdx], mtmpNumSparseForLic[temIdx]);
              if (sparseMtmpCandListSupp[temIdx].size() == mtmpNumSparseForLic[temIdx])
              {
                pDiffSupp[temIdx] = std::min(static_cast<int>(sparseMtmpCostListSupp[temIdx][mtmpNumSparseForLic[temIdx] - 1]), pDiffSupp[temIdx]);
              }
            }
            else
            {
              sparseMtmpCandListSupp[temIdx][i].m_windTL = iSparseWindTL;
              sparseMtmpCandListSupp[temIdx][i].m_windBR = iSparseWindBR;
              sparseMtmpCandListSupp[temIdx][i].m_rId = regionId;
            }
            bOverlap = true;
            clustMrgSupp[temIdx] = true;
            break;
          }
        }
        if (!bOverlap)
        {
          if (diffSupp[temIdx] < pDiffSupp[temIdx])
          {
            updateCandListTmp(TempLibFast(mergeCand.hor, mergeCand.ver, iMergeWindTL, iMergeWindBR, false, false, regionId),
              diffSupp[temIdx], sparseMtmpCandListSupp[temIdx], sparseMtmpCostListSupp[temIdx], mtmpNumSparseForLic[temIdx]);
            if (sparseMtmpCandListSupp[temIdx].size() == mtmpNumSparseForLic[temIdx])
            {
              pDiffSupp[temIdx] = std::min(static_cast<int>(sparseMtmpCostListSupp[temIdx][mtmpNumSparseForLic[temIdx] - 1]), pDiffSupp[temIdx]);
            }
            clustMrgSupp[temIdx] = true;
          }
        }
      }
    }
  }
#else
#if JVET_AG0136_INTRA_TMP_LIC
  bool isBvAddedReg = false;
  bool isBvAddedSupp = false;
#endif
  for (int iM = 0; iM < bvBasedMergeCandidatesITMP.size(); iM++)
  {
#if JVET_AH0055_INTRA_TMP_ARBVP
    regionId = iM < numNeighborMerge ? regionNum : regionNum + 1;
#else
    regionId = regionNum;
#endif
    iYOffset = bvBasedMergeCandidatesITMP[iM].ver;
    iXOffset = bvBasedMergeCandidatesITMP[iM].hor;
    refCurr = ref + iYOffset * refStride + iXOffset;
#if JVET_AG0136_INTRA_TMP_LIC
    if (bJointCalc)
    {
      m_calcTemplateDiffJointSadMrsad(refCurr, refStride, tarPatch, uiPatchWidth, uiPatchHeight, diff, diffSupp, pDiff, pDiffSupp, tempType, log2SizeTop, log2SizeLeft, sizeTopLeft, topTargetMean, leftTargetMean);
      for (int temIdx = 0; temIdx < 3; temIdx++)
      {
        bool bRedundant = false;
        for (int i = 0; i < sparseMtmpCandListSupp[temIdx].size(); i++)
        {
          if (iYOffset == sparseMtmpCandListSupp[temIdx][i].m_pY && iXOffset == sparseMtmpCandListSupp[temIdx][i].m_pX)
          {
            bRedundant = true;
            break;
          }
        }
        if (bRedundant)
        {
          continue;
        }
        if (diffSupp[temIdx] < pDiffSupp[temIdx])
        {
          updateCandListTmp(TempLibFast(iXOffset, iYOffset, regionId), diffSupp[temIdx], sparseMtmpCandListSupp[temIdx], sparseMtmpCostListSupp[temIdx], mtmpNumSparseForLic[temIdx]);
          if (sparseMtmpCandListSupp[temIdx].size() == mtmpNumSparseForLic[temIdx])
          {
            pDiffSupp[temIdx] = std::min((int)sparseMtmpCostListSupp[temIdx][mtmpNumSparseForLic[temIdx] - 1], pDiffSupp[temIdx]);
          }
          isBvAddedSupp = true;
        }
      }
    }
    else
    {
      m_calcTemplateDiff(refCurr, refStride, tarPatch, uiPatchWidth, uiPatchHeight, diff, pDiff, tempType, needTopLeft ? 3 : 0, useMR, log2SizeTop, log2SizeLeft, sizeTopLeft, topTargetMean, leftTargetMean);
    }
#else
    m_calcTemplateDiff(refCurr, refStride, tarPatch, uiPatchWidth, uiPatchHeight, diff, pDiff, tempType, needTopLeft ? 3 : 0);
#endif
    for (int temIdx = 0; temIdx < 3; temIdx++)
    {
      // check for redundancy
      bool bRedundant = false;
      for (int i = 0; i < sparseMtmpCandList[temIdx].size(); i++)
      {
        if (iYOffset == sparseMtmpCandList[temIdx][i].m_pY && iXOffset == sparseMtmpCandList[temIdx][i].m_pX)
        {
          bRedundant = true;
          break;
        }
      }
      if (bRedundant)
      {
        continue;
      }
      if (diff[temIdx] < pDiff[temIdx])
      {
        updateCandListTmp(TempLibFast(iXOffset, iYOffset, regionId), diff[temIdx],
          sparseMtmpCandList[temIdx], sparseMtmpCostList[temIdx], mtmpNumSparse[temIdx]);
        if (sparseMtmpCandList[temIdx].size() == mtmpNumSparse[temIdx])
        {
          pDiff[temIdx] = std::min((int)sparseMtmpCostList[temIdx][mtmpNumSparse[temIdx] - 1], pDiff[temIdx]);
        }
#if JVET_AG0136_INTRA_TMP_LIC
        isBvAddedReg = true;
#endif
      }
    }
  }
#endif
#endif
#if JVET_AD0086_ENHANCED_INTRA_TMP
  static_vector<TempLibFast, MTMP_NUM> refineMtmpCandList[3];
  static_vector<uint64_t, MTMP_NUM>    refineMtmpCostList[3];
  int                                  mtmpNumRefine[3] = { MTMP_NUM, TL_NUM, TL_NUM };
  if (!needTopLeft)
  {
    mtmpNumRefine[0] = pcCU->tmpFusionFlag ? (((pcCU->tmpIdx % TMP_GROUP_IDX) + 1) * TMP_FUSION_NUM) : (pcCU->tmpIdx + 1); 
  }
  int pDiffSparse[3];
  for (int i = 0; i < 3; i++)
  {
    pDiffSparse[i] = pDiff[i]+(sparseMtmpCandList[i].size() < mtmpNumSparse[i] ? 0 : 1);
  }
  for (int temIdx = 0; temIdx < 3; temIdx++)
  {
    if ((tempType != RefTemplateType::L_SHAPE_TEMPLATE || !needTopLeft) && temIdx > 0)
    {
      continue;
    }
    for (int i = 0; i < 3; i++)
    {
      if (temIdx == i)
      {
        pDiff[i] = pDiffSparse[i];
      }
      else
      {
        pDiff[i] = 0;
      }
    }
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
    bool bRedundant = false;
    Mv refineWindTL, refineWindBR;
    int mvYMin = 0;
    int mvYMax = 0;
    int mvXMin = 0;
    int mvXMax = 0;
#endif
    for (int candIdx = 0; candIdx < sparseMtmpCandList[temIdx].size(); candIdx++)
    {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      refineWindTL = sparseMtmpCandList[temIdx][candIdx].m_windTL;
      refineWindBR = sparseMtmpCandList[temIdx][candIdx].m_windBR;
#else
      int iRefine      = 1;
      int iRefineRange = TMP_SAMPLING >> 1;
#endif
      bestRegionId     = sparseMtmpCandList[temIdx][candIdx].m_rId;
#if JVET_AG0151_INTRA_TMP_MERGE_MODE
#if JVET_AG0136_INTRA_TMP_LIC && !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      const int RefineSizeForLic = pcCU->slice->getSPS()->getItmpLicMode() ? 5 : 2;
#endif
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      int mvYMin = 0;
      int mvYMax = 0;
      int mvXMin = 0;
      int mvXMax = 0;
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      if (bestRegionId > 5)
#else
      if (bestRegionId == 6)
#endif
      {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        mvYMin = refineWindTL.ver;
        mvYMax = refineWindBR.ver;
        mvXMin = refineWindTL.hor;
        mvXMax = refineWindBR.hor;
#else
#if JVET_AG0136_INTRA_TMP_LIC
        if ((!pcCU->cs->pcv->isEncoder || !bJointCalc) && pcCU->tmpFlag && (pcCU->tmpLicFlag || pcCU->ibcLicFlag))
        {
          mvYMin = sparseMtmpCandList[temIdx][candIdx].m_pY - RefineSizeForLic;
          mvYMax = sparseMtmpCandList[temIdx][candIdx].m_pY + RefineSizeForLic;
          mvXMin = sparseMtmpCandList[temIdx][candIdx].m_pX - RefineSizeForLic;
          mvXMax = sparseMtmpCandList[temIdx][candIdx].m_pX + RefineSizeForLic;
        }
        else
        {
          mvYMin = sparseMtmpCandList[temIdx][candIdx].m_pY - 5;
          mvYMax = sparseMtmpCandList[temIdx][candIdx].m_pY + 5;
          mvXMin = sparseMtmpCandList[temIdx][candIdx].m_pX - 5;
          mvXMax = sparseMtmpCandList[temIdx][candIdx].m_pX + 5;
        }
#else
        mvYMin = sparseMtmpCandList[temIdx][candIdx].m_pY - 5;
        mvYMax = sparseMtmpCandList[temIdx][candIdx].m_pY + 5;
        mvXMin = sparseMtmpCandList[temIdx][candIdx].m_pX - 5;
        mvXMax = sparseMtmpCandList[temIdx][candIdx].m_pX + 5;
#endif
#endif
      }
#if JVET_AH0055_INTRA_TMP_ARBVP && !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      else if (bestRegionId == 7)
      {
        mvYMin = sparseMtmpCandList[temIdx][candIdx].m_pY - EBVP_RANGE;
        mvYMax = sparseMtmpCandList[temIdx][candIdx].m_pY + EBVP_RANGE;
        mvXMin = sparseMtmpCandList[temIdx][candIdx].m_pX - EBVP_RANGE;
        mvXMax = sparseMtmpCandList[temIdx][candIdx].m_pX + EBVP_RANGE;
      }
#endif 
      else
      {
        mvYMin = mvYMins[bestRegionId];
        mvYMax = mvYMaxs[bestRegionId];
        mvXMin = mvXMins[bestRegionId];
        mvXMax = mvXMaxs[bestRegionId];
        clipMvIntraConstraintRefine(mvXMin, mvXMax, mvYMin, mvYMax, sparseMtmpCandList[temIdx][candIdx].m_pX, sparseMtmpCandList[temIdx][candIdx].m_pY, iRefineRange
#if JVET_AG0136_INTRA_TMP_LIC
                                    , TMP_SAMPLING
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
          , sparseMtmpCandList[temIdx][candIdx].m_isTransferredLeft, sparseMtmpCandList[temIdx][candIdx].m_isTransferredTop, bestRegionId, iCurrX + mvXMin >= TMP_TEMPLATE_SIZE + iRefineRange, iCurrY + mvYMin >= TMP_TEMPLATE_SIZE + iRefineRange, !pcCU->slice->getSPS()->getItmpLicMode()
#endif
                                    );
      }
#else
      int mvYMin       = mvYMins[bestRegionId];
      int mvYMax       = mvYMaxs[bestRegionId];
      int mvXMin       = mvXMins[bestRegionId];
      int mvXMax       = mvXMaxs[bestRegionId];
      clipMvIntraConstraintRefine(mvXMin, mvXMax, mvYMin, mvYMax, sparseMtmpCandList[temIdx][candIdx].m_pX, sparseMtmpCandList[temIdx][candIdx].m_pY, iRefineRange
#if JVET_AG0136_INTRA_TMP_LIC
                                  , TMP_SAMPLING
#endif
      );
#endif

#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      if (!(mvYMax < mvYMin || mvXMax < mvXMin))
      {
#endif
        for (iYOffset = mvYMax; iYOffset >= mvYMin; iYOffset -= iRefine)
        {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
          bool isAvailablePairFound{ false };
#endif
          for (iXOffset = mvXMax; iXOffset >= mvXMin; iXOffset -= iRefine)
          {
#if JVET_AE0077_EXT_INTRATMP
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
            if ((bestRegionId == 4 || bestRegionId == 5 || (!pcCU->slice->getSPS()->getItmpLicMode() && ((bestRegionId == 3 && iXOffset > 0) || (bestRegionId == 1 && iYOffset > 0)))) && !isAvailablePairFound)
#else
            if (bestRegionId == 4 || bestRegionId == 5)
#endif
            {
              Position bottomRight(iCurrX + iXOffset + uiBlkWidth - 1, iCurrY + iYOffset + uiBlkHeight - 1);
              if (!pcCU->cs->isDecomp(bottomRight, ChannelType::LUMA))
              {
                continue;
              }
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
              else
              {
                isAvailablePairFound = true;
              }
#endif
            }
#endif
#if JVET_AG0151_INTRA_TMP_MERGE_MODE
#if JVET_AG0136_INTRA_TMP_LIC
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
            if (clustMrgReg[temIdx])
#else
            if (isBvAddedReg)
#endif
            {
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
              bRedundant = false;
#else
              bool bRedundant = false;
#endif
              for (int i = 0; i < refineMtmpCandList[temIdx].size(); i++)
              {
                if (iYOffset == refineMtmpCandList[temIdx][i].m_pY && iXOffset == refineMtmpCandList[temIdx][i].m_pX)
                {
                  bRedundant = true;
                  break;
                }
              }
              if (bRedundant)
              {
                continue;
              }
#if JVET_AG0136_INTRA_TMP_LIC
            }
#endif
#if JVET_AH0055_INTRA_TMP_ARBVP
            if (bestRegionId == regionNum || bestRegionId == (regionNum + 1))
#else 
            if (bestRegionId == regionNum)
#endif
            {
              if (!PU::validItmpBv(*pcCU->firstPU, iXOffset, iYOffset))
              {
                continue;
              }
            }
#endif
            if (iXOffset == sparseMtmpCandList[temIdx][candIdx].m_pX
                && iYOffset == sparseMtmpCandList[temIdx][candIdx].m_pY)
            {
              diff[temIdx] = (int) sparseMtmpCostList[temIdx][candIdx];
            }
            else
            {
              refCurr = ref + iYOffset * refStride + iXOffset;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
              m_calcTemplateDiff(refCurr, refStride, tarPatch, m_uiPicStride, uiPatchWidth, uiPatchHeight, diff, pDiff, tempType, temIdx
#else
              m_calcTemplateDiff(refCurr, refStride, tarPatch, uiPatchWidth, uiPatchHeight, diff, pDiff, tempType,
                                 temIdx
#endif
#if JVET_AG0136_INTRA_TMP_LIC
                                 , useMR, log2SizeTop, log2SizeLeft, sizeTopLeft, topTargetMean, leftTargetMean
#endif  
              );
            }
            if (diff[temIdx] < pDiff[temIdx])
            {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
              updateCandListTmp(TempLibFast(iXOffset, iYOffset, refineWindTL, refineWindBR, false, false, bestRegionId), diff[temIdx], refineMtmpCandList[temIdx], refineMtmpCostList[temIdx], mtmpNumRefine[temIdx]);
#else
              updateCandListTmp(TempLibFast(iXOffset, iYOffset, bestRegionId), diff[temIdx],
                             refineMtmpCandList[temIdx], refineMtmpCostList[temIdx], mtmpNumRefine[temIdx]);
#endif
              if (refineMtmpCandList[temIdx].size() == mtmpNumRefine[temIdx])
              {
                pDiff[temIdx] = std::min((int) refineMtmpCostList[temIdx][mtmpNumRefine[temIdx] - 1], pDiff[temIdx]);
              }
            }
          }
        }
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      }
#endif
    }
  }

#if JVET_AG0136_INTRA_TMP_LIC
  if (useMR)
  {
    m_mtmpCandListUseMR = refineMtmpCandList[0];
    m_mtmpCostListUseMR = refineMtmpCostList[0];
  }
  else
  {
    m_mtmpCandList = refineMtmpCandList[0];
    m_mtmpCostList = refineMtmpCostList[0];
  }
  static_vector<TempLibFast, MTMP_NUM>& refMtmpCandListTemp = useMR ? m_mtmpCandListUseMR : m_mtmpCandList;
  static_vector<uint64_t, MTMP_NUM>&    refMtmpCostListTemp = useMR ? m_mtmpCostListUseMR : m_mtmpCostList;
#else
  m_mtmpCandList = refineMtmpCandList[0];
  m_mtmpCostList = refineMtmpCostList[0];
#endif

  if (tempType == RefTemplateType::L_SHAPE_TEMPLATE && needTopLeft)
  {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
    // If the list size is less than INIT_TL_POS the Only-TL candidates are skip
    if (refMtmpCandListTemp.size() >= INIT_TL_POS)
    {
      int  cnt = 0;
      bool bRedundant = false;
      int  mvXCur, mvYCur, pos;
#endif
    for (int temIdx = 2; temIdx >0; temIdx--)
    {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      for (int candIdx = 0; candIdx < refineMtmpCandList[temIdx].size(); candIdx++)
      {
        bRedundant = false;
        mvXCur = refineMtmpCandList[temIdx][candIdx].m_pX;
        mvYCur = refineMtmpCandList[temIdx][candIdx].m_pY;
#else
      int cnt = 0;
      for (int candIdx = 0; candIdx < refineMtmpCostList[temIdx].size() && cnt < TL_NUM; candIdx++)
      {
        // check redundancy
        bool bRedundant = false;

        int  mvXCur     = refineMtmpCandList[temIdx][candIdx].m_pX;
        int  mvYCur     = refineMtmpCandList[temIdx][candIdx].m_pY;
#endif
#if JVET_AG0136_INTRA_TMP_LIC
        for (int crIdx = 0; crIdx < refMtmpCandListTemp.size(); crIdx++)
        {
          if (mvXCur == refMtmpCandListTemp[crIdx].m_pX && mvYCur == refMtmpCandListTemp[crIdx].m_pY)
#else
        for (int crIdx = 0; crIdx < m_mtmpCandList.size(); crIdx++)
        {
          if (mvXCur == m_mtmpCandList[crIdx].m_pX && mvYCur == m_mtmpCandList[crIdx].m_pY)
#endif

          {
            bRedundant = true;
#if JVET_AG0136_INTRA_TMP_LIC
            break;
#endif
          }
        }

        if (!bRedundant)
        {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
          pos = (MTMP_NUM - static_cast<int>(refineMtmpCandList[1].size()) - static_cast<int>(refineMtmpCandList[2].size())) + cnt++;
#else
          cnt++;
          int pos = MTMP_NUM - 1 - TL_NUM * temIdx + cnt;
#endif
#if JVET_AG0136_INTRA_TMP_LIC
          if (pos < refMtmpCandListTemp.size())
          {
            for (int updatePos = (int)refMtmpCandListTemp.size() - 1; updatePos > pos; updatePos--)
            {
              refMtmpCandListTemp[updatePos] = refMtmpCandListTemp[updatePos - 1];
              refMtmpCostListTemp[updatePos] = refMtmpCostListTemp[updatePos - 1];
            }
            refMtmpCandListTemp[pos] = refineMtmpCandList[temIdx][candIdx];
            refMtmpCostListTemp[pos] = refineMtmpCostList[temIdx][candIdx];
#else
          if (pos < m_mtmpCandList.size())
          {
            for (int updatePos = (int) m_mtmpCandList.size() - 1; updatePos > pos; updatePos--)
            {
              m_mtmpCandList[updatePos] = m_mtmpCandList[updatePos - 1];
            }
            m_mtmpCandList[pos] = refineMtmpCandList[temIdx][candIdx];
#endif
          }
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
          else
          {
            // TL candidates are appended sequentially if the list size is less than MTMP_NUM
            refMtmpCandListTemp.push_back(refineMtmpCandList[temIdx][candIdx]);
            refMtmpCostListTemp.push_back(refineMtmpCostList[temIdx][candIdx]);
          }
#endif
        }
      }
    }
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      }
#endif
  }
#else
  // now perform refinment with horizontal and vertical flips
  if (bestRegionId < 4)
  {
    for (int iRefineLog2 = LOG2_TMP_SAMPLING - 1; iRefineLog2 >= 0; iRefineLog2--)
    {
      int iRefine = 1 << iRefineLog2;
      int tmpRefineRange = std::min(uiBlkHeight, uiBlkHeight) / 2;
      int mvYMin = mvYMins[bestRegionId];
      int mvYMax = mvYMaxs[bestRegionId];
      int mvXMin = mvXMins[bestRegionId];
      int mvXMax = mvXMaxs[bestRegionId];
      clipMvIntraConstraintRefine(mvXMin, mvXMax, mvYMin, mvYMax, pX, pY, iRefine* tmpRefineRange);
      if (!(mvYMax < mvYMin || mvXMax < mvXMin))
      {
        for (iYOffset = mvYMax; iYOffset >= mvYMin; iYOffset -= iRefine)
        {
          for (iXOffset = mvXMax; iXOffset >= mvXMin; iXOffset -= iRefine)
          {
            refCurr = ref + iYOffset * refStride + iXOffset;
            diff = m_calcTemplateDiff(refCurr, refStride, tarPatch, uiPatchWidth, uiPatchHeight, pDiff, tempType);
            if (diff < (pDiff))
            {
              insertNode(diff, iXOffset, iYOffset, pDiff, pX, pY);
            }
          }
        }
      }
    }
  }
  m_tempLibFast.m_pX    = pX;
  m_tempLibFast.m_pY    = pY;
  m_tempLibFast.m_pDiff = pDiff;
#endif
#if JVET_AD0086_ENHANCED_INTRA_TMP
#if JVET_AG0136_INTRA_TMP_LIC
  if (useMR)
  {
    m_tmpNumCandUseMR = static_cast<int>(m_mtmpCandListUseMR.size());
    m_tmpNumCandUseMR = static_cast<int>(refMtmpCandListTemp.size());
    CHECKD(m_tmpNumCandUseMR != m_mtmpCostListUseMR.size(), "MR Cand and Cost have different sizes");
  }
  else
  {
    m_tmpNumCand = (int)m_mtmpCandList.size();
    CHECKD(m_tmpNumCand != m_mtmpCostList.size(), "Cand and Cost have different sizes");
  }
  if (useMR)
  {
    for (int i = 0; i < refMtmpCandListTemp.size(); i++)
    {
      m_tmpXdispUseMR[i] = refMtmpCandListTemp[i].m_pX;
      m_tmpYdispUseMR[i] = refMtmpCandListTemp[i].m_pY;
    }
    if (refMtmpCandListTemp.size() != 0)
    {
      for (int i = static_cast<int>(refMtmpCandListTemp.size()); i < MTMP_NUM; i++)
      {
        m_tmpXdispUseMR[i] = m_tmpXdispUseMR[i - refMtmpCandListTemp.size()];
        m_tmpYdispUseMR[i] = m_tmpYdispUseMR[i - refMtmpCandListTemp.size()];
        m_mtmpCostListUseMR.push_back(m_mtmpCostListUseMR[i - refMtmpCandListTemp.size()]);
      }
    }
  }
  else
  {
    for (int i = 0; i < m_tmpNumCand; i++)
    {
      m_tmpXdisp[i] = m_mtmpCandList[i].m_pX;
      m_tmpYdisp[i] = m_mtmpCandList[i].m_pY;
    }
    if (m_tmpNumCand != 0)
    {
      for (int i = m_tmpNumCand; i < MTMP_NUM; i++)
      {
        m_tmpXdisp[i] = m_tmpXdisp[i - m_tmpNumCand];
        m_tmpYdisp[i] = m_tmpYdisp[i - m_tmpNumCand];
        m_mtmpCostList.push_back(m_mtmpCostList[i - m_tmpNumCand]);
      }
#if (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
      pcCU->tmpXdisp = m_tmpXdisp[0];
      pcCU->tmpYdisp = m_tmpYdisp[0];
#endif
    }
  }
#else
  m_tmpNumCand = (int) m_mtmpCandList.size();
  for (int i = 0; i < m_tmpNumCand; i++)
  {
    m_tmpXdisp[i] = m_mtmpCandList[i].m_pX;
    m_tmpYdisp[i] = m_mtmpCandList[i].m_pY;
  }

  if (m_tmpNumCand == 0)
  {
    return;
  }

  for (int i = m_tmpNumCand; i < MTMP_NUM; i++)
  {
    m_tmpXdisp[i] = m_tmpXdisp[i - m_tmpNumCand];
    m_tmpYdisp[i] = m_tmpYdisp[i - m_tmpNumCand];
    m_mtmpCostList.push_back(m_mtmpCostList[i - m_tmpNumCand]);
  }
#if (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
  pcCU->tmpXdisp = m_tmpXdisp[0];
  pcCU->tmpYdisp = m_tmpYdisp[0];
#endif
#endif
#else 
  m_tmpXdisp = pX;
  m_tmpYdisp = pY;
#endif
#if JVET_AG0136_INTRA_TMP_LIC
  if (bJointCalc)
  {
    for (int i = 0; i < 3; i++)
    {
      refineMtmpCandList[i].clear();
      refineMtmpCostList[i].clear();
    }
    for (int i = 0; i < 3; i++)
    {
      pDiffSparse[i] = pDiffSupp[i] + (sparseMtmpCandListSupp[i].size() < mtmpNumSparseForLic[i] ? 0 : 1);
    }

#if JVET_AG0151_INTRA_TMP_MERGE_MODE && !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
    const int RefineSizeForLic = pcCU->slice->getSPS()->getItmpLicMode() ? 5 : 2;
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
    bool bRedundant = false;
    Mv refineWindTL, refineWindBR;
    int mvYMin = 0;
    int mvYMax = 0;
    int mvXMin = 0;
    int mvXMax = 0;
#endif
    for (int temIdx = 0; temIdx < 3; temIdx++)
    {
      if ((tempType != RefTemplateType::L_SHAPE_TEMPLATE || !needTopLeft) && temIdx > 0)
      {
        continue;
      }
      for (int i = 0; i < 3; i++)
      {
        if (temIdx == i)
        {
          pDiffSupp[i] = pDiffSparse[i];
        }
        else
        {
          pDiffSupp[i] = 0;
        }
      }
      for (int candIdx = 0; candIdx < sparseMtmpCandListSupp[temIdx].size(); candIdx++)
      {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        refineWindTL = sparseMtmpCandListSupp[temIdx][candIdx].m_windTL;
        refineWindBR = sparseMtmpCandListSupp[temIdx][candIdx].m_windBR;
#endif
        bestRegionId = sparseMtmpCandListSupp[temIdx][candIdx].m_rId;
#if JVET_AG0151_INTRA_TMP_MERGE_MODE
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        int mvYMin = 0;
        int mvYMax = 0;
        int mvXMin = 0;
        int mvXMax = 0;
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        if (bestRegionId >= TMP_MRG_REG_ID)
        {
          mvYMin = refineWindTL.ver;
          mvYMax = refineWindBR.ver;
          mvXMin = refineWindTL.hor;
          mvXMax = refineWindBR.hor;
        }
#else
        if (bestRegionId == 6)
        {
          mvYMin = sparseMtmpCandListSupp[temIdx][candIdx].m_pY - RefineSizeForLic;
          mvYMax = sparseMtmpCandListSupp[temIdx][candIdx].m_pY + RefineSizeForLic;
          mvXMin = sparseMtmpCandListSupp[temIdx][candIdx].m_pX - RefineSizeForLic;
          mvXMax = sparseMtmpCandListSupp[temIdx][candIdx].m_pX + RefineSizeForLic;
        }
#if JVET_AH0055_INTRA_TMP_ARBVP
        else if (bestRegionId == 7)
        {
          mvYMin = sparseMtmpCandListSupp[temIdx][candIdx].m_pY - EBVP_RANGE;
          mvYMax = sparseMtmpCandListSupp[temIdx][candIdx].m_pY + EBVP_RANGE;
          mvXMin = sparseMtmpCandListSupp[temIdx][candIdx].m_pX - EBVP_RANGE;
          mvXMax = sparseMtmpCandListSupp[temIdx][candIdx].m_pX + EBVP_RANGE;
        }
#endif 
#endif
        else
        {
          mvYMin = mvYMins[bestRegionId];
          mvYMax = mvYMaxs[bestRegionId];
          mvXMin = mvXMins[bestRegionId];
          mvXMax = mvXMaxs[bestRegionId];
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
          clipMvIntraConstraintRefine(mvXMin, mvXMax, mvYMin, mvYMax, sparseMtmpCandListSupp[temIdx][candIdx].m_pX, sparseMtmpCandListSupp[temIdx][candIdx].m_pY, TMP_SAMPLING >> 1, TMP_SAMPLING, sparseMtmpCandListSupp[temIdx][candIdx].m_isTransferredLeft, sparseMtmpCandListSupp[temIdx][candIdx].m_isTransferredTop, bestRegionId, iCurrX + mvXMin >= TMP_TEMPLATE_SIZE + (TMP_SAMPLING >> 1), iCurrY + mvYMin >= TMP_TEMPLATE_SIZE + (TMP_SAMPLING >> 1), !pcCU->slice->getSPS()->getItmpLicMode());
#else
          clipMvIntraConstraintRefine(mvXMin, mvXMax, mvYMin, mvYMax, sparseMtmpCandListSupp[temIdx][candIdx].m_pX, sparseMtmpCandListSupp[temIdx][candIdx].m_pY, TMP_SAMPLING >> 1, TMP_SAMPLING);
#endif
        }
#else
        int mvYMin       = mvYMins[bestRegionId];
        int mvYMax       = mvYMaxs[bestRegionId];
        int mvXMin       = mvXMins[bestRegionId];
        int mvXMax       = mvXMaxs[bestRegionId];
        clipMvIntraConstraintRefine(mvXMin, mvXMax, mvYMin, mvYMax, sparseMtmpCandListSupp[temIdx][candIdx].m_pX, sparseMtmpCandListSupp[temIdx][candIdx].m_pY, TMP_SAMPLING >> 1
#if JVET_AG0136_INTRA_TMP_LIC
                                    , TMP_SAMPLING
#endif
        );
#endif
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT  
        if (!(mvYMax < mvYMin || mvXMax < mvXMin))
        {
#endif
          for (iYOffset = mvYMax; iYOffset >= mvYMin; iYOffset -= 1)
          {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
            bool isAvailablePairFound{ false };
#endif
            for (iXOffset = mvXMax; iXOffset >= mvXMin; iXOffset -= 1)
            {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
              if ((bestRegionId == 4 || bestRegionId == 5 || (!pcCU->slice->getSPS()->getItmpLicMode() && ((bestRegionId == 3 && iXOffset > 0) || (bestRegionId == 1 && iYOffset > 0)))) && !isAvailablePairFound)
#else
              if (bestRegionId == 4 || bestRegionId == 5)
#endif
              {
                Position bottomRight(iCurrX + iXOffset + uiBlkWidth - 1, iCurrY + iYOffset + uiBlkHeight - 1);
                if (!pcCU->cs->isDecomp(bottomRight, ChannelType::LUMA))
                {
                  continue;
                }
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
                else
                {
                  isAvailablePairFound = true;
                }
#endif
              }

#if JVET_AG0151_INTRA_TMP_MERGE_MODE
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
              if (clustMrgSupp[temIdx])
#else
              if (isBvAddedSupp)
#endif
              {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
                bRedundant = false;
#else
                bool bRedundant = false;
#endif
                for (int i = 0; i < refineMtmpCandList[temIdx].size(); i++)
                {
                  if (iYOffset == refineMtmpCandList[temIdx][i].m_pY && iXOffset == refineMtmpCandList[temIdx][i].m_pX)
                  {
                    bRedundant = true;
                    break;
                  }
                }
                if (bRedundant)
                {
                  continue;
                }
              }
#if JVET_AH0055_INTRA_TMP_ARBVP
              if (bestRegionId == regionNum || bestRegionId == (regionNum + 1))
#else
              if (bestRegionId == regionNum)
#endif
              {
                if (!PU::validItmpBv(*pcCU->firstPU, iXOffset, iYOffset))
                {
                  continue;
                }
              }
#endif
              if (iXOffset == sparseMtmpCandListSupp[temIdx][candIdx].m_pX && iYOffset == sparseMtmpCandListSupp[temIdx][candIdx].m_pY)
              {
                diffSupp[temIdx] = (int) sparseMtmpCostListSupp[temIdx][candIdx];
              }
              else
              {
                refCurr = ref + iYOffset * refStride + iXOffset;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
                m_calcTemplateDiff(refCurr, refStride, tarPatch, m_uiPicStride, uiPatchWidth, uiPatchHeight, diffSupp, pDiffSupp, tempType, temIdx, true, log2SizeTop, log2SizeLeft, sizeTopLeft, topTargetMean, leftTargetMean);
#else
                m_calcTemplateDiff(refCurr, refStride, tarPatch, uiPatchWidth, uiPatchHeight, diffSupp, pDiffSupp, tempType, temIdx, true, log2SizeTop, log2SizeLeft, sizeTopLeft, topTargetMean, leftTargetMean);
#endif
              }
              if (diffSupp[temIdx] < pDiffSupp[temIdx])
              {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
                updateCandListTmp(TempLibFast(iXOffset, iYOffset, refineWindTL, refineWindBR, false, false, bestRegionId), diffSupp[temIdx], refineMtmpCandList[temIdx], refineMtmpCostList[temIdx], mtmpNumRefine[temIdx]);
#else
                updateCandListTmp(TempLibFast(iXOffset, iYOffset, bestRegionId), diffSupp[temIdx], refineMtmpCandList[temIdx], refineMtmpCostList[temIdx], mtmpNumRefine[temIdx]);
#endif
                if (refineMtmpCandList[temIdx].size() == mtmpNumRefine[temIdx])
                {
                  pDiffSupp[temIdx] = std::min((int) refineMtmpCostList[temIdx][mtmpNumRefine[temIdx] - 1], pDiffSupp[temIdx]);
                }
              }
            }
          }
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT  
        }
#endif
      }
    }

    m_mtmpCandListUseMR = refineMtmpCandList[0];
    m_mtmpCostListUseMR = refineMtmpCostList[0];
    static_vector<TempLibFast, MTMP_NUM>& refMtmpCandListTemp = m_mtmpCandListUseMR;
    static_vector<uint64_t, MTMP_NUM>&    refMtmpCostListTemp = m_mtmpCostListUseMR;
    if (tempType == RefTemplateType::L_SHAPE_TEMPLATE && needTopLeft)
    {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      // If the list size is less than INIT_TL_POS the Only-TL candidates are skip
      if (refMtmpCandListTemp.size() >= INIT_TL_POS)
      {
        int  cnt = 0;
        bool bRedundant = false;
        int  mvXCur, mvYCur, pos;
#endif
      for (int temIdx = 2; temIdx > 0; temIdx--)
      {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        for (int candIdx = 0; candIdx < refineMtmpCostList[temIdx].size(); candIdx++)
        {
          bRedundant = false;
          mvXCur = refineMtmpCandList[temIdx][candIdx].m_pX;
          mvYCur = refineMtmpCandList[temIdx][candIdx].m_pY;
#else
        int cnt = 0;
        for (int candIdx = 0; candIdx < refineMtmpCostList[temIdx].size() && cnt < TL_NUM; candIdx++)
        {
          bool bRedundant = false;
          const int mvXCur = refineMtmpCandList[temIdx][candIdx].m_pX;
          const int mvYCur = refineMtmpCandList[temIdx][candIdx].m_pY;
#endif
          for (int crIdx = 0; crIdx < refMtmpCandListTemp.size(); crIdx++)
          {
            if (mvXCur == refMtmpCandListTemp[crIdx].m_pX && mvYCur == refMtmpCandListTemp[crIdx].m_pY)
            {
              bRedundant = true;
              break;
            }
          }
          if (!bRedundant)
          {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
            pos = (MTMP_NUM - static_cast<int>(refineMtmpCandList[1].size()) - static_cast<int>(refineMtmpCandList[2].size())) + cnt++;
#else
            cnt++;
            int pos = MTMP_NUM - 1 - TL_NUM * temIdx + cnt;
#endif
            if (pos < refMtmpCandListTemp.size())
            {
              for (int updatePos = (int) refMtmpCandListTemp.size() - 1; updatePos > pos; updatePos--)
              {
                refMtmpCandListTemp[updatePos] = refMtmpCandListTemp[updatePos - 1];
                refMtmpCostListTemp[updatePos] = refMtmpCostListTemp[updatePos - 1];
              }
              refMtmpCandListTemp[pos] = refineMtmpCandList[temIdx][candIdx];
              refMtmpCostListTemp[pos] = refineMtmpCostList[temIdx][candIdx];
            }
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
            else
            {
              // TL candidates are appended sequentially if the list size is less than MTMP_NUM
              refMtmpCandListTemp.push_back(refineMtmpCandList[temIdx][candIdx]);
              refMtmpCostListTemp.push_back(refineMtmpCostList[temIdx][candIdx]);
            }
#endif
          }
        }
      }
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      }
#endif
    }
    m_tmpNumCandUseMR = static_cast<int>(m_mtmpCandListUseMR.size());
    for (int i = 0; i < refMtmpCandListTemp.size(); i++)
    {
      m_tmpXdispUseMR[i] = refMtmpCandListTemp[i].m_pX;
      m_tmpYdispUseMR[i] = refMtmpCandListTemp[i].m_pY;
    }
    if (refMtmpCandListTemp.size() != 0)
    {
      for (int i = static_cast<int>(refMtmpCandListTemp.size()); i < MTMP_NUM; i++)
      {
        m_tmpXdispUseMR[i] = m_tmpXdispUseMR[i - refMtmpCandListTemp.size()];
        m_tmpYdispUseMR[i] = m_tmpYdispUseMR[i - refMtmpCandListTemp.size()];
        m_mtmpCostListUseMR.push_back(m_mtmpCostListUseMR[i - refMtmpCandListTemp.size()]);
      }
    }
  }
#endif
}

#if JVET_AD0086_ENHANCED_INTRA_TMP
int IntraPrediction::xCalTMPFusionNumber(const int maxNum, const int numIdx
#if JVET_AG0136_INTRA_TMP_LIC
                                         , const bool useMR
#endif
)
{
  int tmpFusionNum = 1;
  int offset       = maxNum * numIdx;
#if JVET_AG0136_INTRA_TMP_LIC
  const static_vector<uint64_t, MTMP_NUM>& mtmpCostList = useMR ? m_mtmpCostListUseMR : m_mtmpCostList;
  const int threshold = numIdx ? int(mtmpCostList[offset] * 1.2) : int(mtmpCostList[offset] * 2);
#else
  int threshold    = numIdx ? int(m_mtmpCostList[offset] * 1.2) : int(m_mtmpCostList[offset] * 2);
#endif
  for (int i = 1; i < maxNum; i++)
  {
#if JVET_AG0136_INTRA_TMP_LIC
    if (mtmpCostList[offset + i] > threshold)
#else
    if (m_mtmpCostList[offset + i] > threshold)
#endif
    {
      break;
    }
    tmpFusionNum++;
  }
  return tmpFusionNum;
}

void IntraPrediction::convertDiff2Weight(int *pDiff, int *weights, const int start, const int foundCandiNum)
{
  if (foundCandiNum <= 1)
  {
    weights[0] = 64;
    return;
  }
  int end = foundCandiNum + start - 1;

  const int blendSumWeight = 6;
  int       sumWeight      = 1 << blendSumWeight;   // 64
  int       sumW           = 0;
  int       w[FUSION_IDX_NUM];

  for (int i = start; i <= end; i++)
  {
    if (!pDiff[i])
    {
      pDiff[i]++;
    }
    sumW += pDiff[i];
  }
  for (int i = start; i <= end; i++)
  {
    pDiff[i] = sumW - pDiff[i];
  }

  int sumDiff = (foundCandiNum - 1) * sumW;
  int x       = floorLog2(sumDiff);

  int norm = (sumDiff << 4 >> x) & 15;
  int v    = g_gradDivTable[norm] | 8;
  x += (norm != 0);
  int shift = x + 3;
  int add   = (1 << (shift - 1));

  sumW = 0;
  for (int j = start; j <= end; j++)
  {
    w[j] = (pDiff[j] * v * sumWeight + add) >> shift;
    sumW += w[j];
  }
  while (sumW > sumWeight)
  {
    for (int j = end; j >= start && sumW > sumWeight; j--)
    {
      if (w[j])
      {
        w[j]--;
        sumW--;
      }
    }
  }
  while (sumW < sumWeight)
  {
    for (int j = start; j <= end && sumW < sumWeight; j++)
    {
      w[j]++;
      sumW++;
    }
  }
  for (int i = start; i <= end; i++)
  {
    weights[i - start] = w[i];
  }
}

void IntraPrediction::xTMPBuildFusionCandidate(CodingUnit &cu, RefTemplateType tempType
#if JVET_AG0136_INTRA_TMP_LIC
                                               , const bool useMR
#endif
)
{
#if JVET_AG0136_INTRA_TMP_LIC
  if (!(useMR ? m_tmpNumCandUseMR : m_tmpNumCand))
#else
  if (!m_tmpNumCand)
#endif
  {
    return;
  }

#if JVET_AG0136_INTRA_TMP_LIC
  IntraTMPFusionInfo* const ptrTmpFusionInfo = useMR ? m_tmpFusionInfoUseMR : m_tmpFusionInfo;
  ptrTmpFusionInfo[0] = IntraTMPFusionInfo{ true, false, 0, TMP_FUSION_NUM };
  ptrTmpFusionInfo[1] = IntraTMPFusionInfo{ true, false, TMP_FUSION_NUM, TMP_FUSION_NUM };
  ptrTmpFusionInfo[2] = IntraTMPFusionInfo{ true, false, TMP_FUSION_NUM << 1, TMP_FUSION_NUM };
  ptrTmpFusionInfo[3] = IntraTMPFusionInfo{ true, true, 0, TMP_FUSION_NUM };
  ptrTmpFusionInfo[4] = IntraTMPFusionInfo{ true, true, TMP_FUSION_NUM, TMP_FUSION_NUM };
  ptrTmpFusionInfo[5] = IntraTMPFusionInfo{ true, true, TMP_FUSION_NUM << 1, TMP_FUSION_NUM };
#else
  m_tmpFusionInfo[0] = IntraTMPFusionInfo{ true, false, 0, TMP_FUSION_NUM };
  m_tmpFusionInfo[1] = IntraTMPFusionInfo{ true, false, TMP_FUSION_NUM, TMP_FUSION_NUM };
  m_tmpFusionInfo[2] = IntraTMPFusionInfo{ true, false, TMP_FUSION_NUM << 1, TMP_FUSION_NUM };
  m_tmpFusionInfo[3] = IntraTMPFusionInfo{ true, true, 0, TMP_FUSION_NUM };
  m_tmpFusionInfo[4] = IntraTMPFusionInfo{ true, true, TMP_FUSION_NUM, TMP_FUSION_NUM };
  m_tmpFusionInfo[5] = IntraTMPFusionInfo{ true, true, TMP_FUSION_NUM << 1, TMP_FUSION_NUM };
#endif
  int tmpIdx = cu.tmpIdx;
  int idx0   = cu.cs->pcv->isEncoder ? 0 : cu.tmpIdx;
  int idx1   = cu.cs->pcv->isEncoder ? TMP_GROUP_IDX << 1 : cu.tmpIdx + 1;

  for (int i = idx0; i < idx1; i++)
  {
    cu.tmpIdx                           = i;
#if JVET_AG0136_INTRA_TMP_LIC
    ptrTmpFusionInfo[i].tmpFusionNumber = xCalTMPFusionNumber(ptrTmpFusionInfo[i].tmpMaxNum, 0, useMR);
    if (ptrTmpFusionInfo[i].bFilter)
#else
    m_tmpFusionInfo[i].tmpFusionNumber = xCalTMPFusionNumber(m_tmpFusionInfo[i].tmpMaxNum, 0);

    if (m_tmpFusionInfo[i].bFilter)
#endif
    {
      xTMPFusionCalcModels(&cu, cu.lwidth(), cu.lheight(), tempType
#if JVET_AG0136_INTRA_TMP_LIC
                           , useMR
#endif 
      );
    }
    else
    {
      static int iDiff[TMP_FUSION_NUM];
#if JVET_AG0136_INTRA_TMP_LIC
      const int  offset       = ptrTmpFusionInfo[i].tmpFusionIdx;
      const int  foundCandNum = ptrTmpFusionInfo[i].tmpFusionNumber;
      const static_vector<uint64_t, MTMP_NUM>& mtmpCostList = useMR ? m_mtmpCostListUseMR : m_mtmpCostList;
#else
      const int  offset       = m_tmpFusionInfo[i].tmpFusionIdx;
      const int  foundCandNum = m_tmpFusionInfo[i].tmpFusionNumber;
#endif
      for (int i = 0; i < foundCandNum; i++)
      {
#if JVET_AG0136_INTRA_TMP_LIC
        iDiff[i] = (int) mtmpCostList[offset + i];
#else
        iDiff[i] = (int) m_mtmpCostList[offset + i];
#endif
      }
      convertDiff2Weight(iDiff, 
        
#if JVET_AG0136_INTRA_TMP_LIC
                         ptrTmpFusionInfo[i].tmpFusionWeight,
#else
                         m_tmpFusionInfo[i].tmpFusionWeight,
#endif        
        0, foundCandNum);
    }
  }
  cu.tmpIdx = tmpIdx;
  return;
}

void IntraPrediction::xTMPFusionCalcParams(CodingUnit *cu, CompArea area, CccmModel& tmpFusionModel,
                                           int foundCandiNum, RefTemplateType tempType, Pel *curPointTemplate,
                                           Pel *refPointTemplate[]
#if JVET_AG0136_INTRA_TMP_LIC
                                           , const bool useMR, const int* const ptrLicParamsFusion[TMP_BEST_CANDIDATES]
#endif
)
{
  int sampleNum = 0;

  int uiHeight = area.height;
  int uiWidth  = area.width;

  ptrdiff_t picStride = cu->cs->picture->getRecoBuf(area).stride;   // refTemplate and curTemplate

  int areaWidth  = uiWidth + TMP_TEMPLATE_SIZE;
  int areaHeight = uiHeight + TMP_TEMPLATE_SIZE;
  int refSizeX   = TMP_TEMPLATE_SIZE;
  int refSizeY   = TMP_TEMPLATE_SIZE;

  if (tempType == RefTemplateType::L_SHAPE_TEMPLATE)
  {
    refSizeX   = TMP_TEMPLATE_SIZE;
    refSizeY   = TMP_TEMPLATE_SIZE;
    areaWidth  = uiWidth + TMP_TEMPLATE_SIZE;
    areaHeight = uiHeight + TMP_TEMPLATE_SIZE;
  }
  else if (tempType == RefTemplateType::ABOVE_TEMPLATE)
  {
    refSizeX   = 0;
    refSizeY   = TMP_TEMPLATE_SIZE;
    areaWidth  = uiWidth;
    areaHeight = uiHeight + TMP_TEMPLATE_SIZE;
  }
  else if (tempType == RefTemplateType::LEFT_TEMPLATE)
  {
    refSizeX   = TMP_TEMPLATE_SIZE;
    refSizeY   = 0;
    areaWidth  = uiWidth + TMP_TEMPLATE_SIZE;
    areaHeight = uiHeight;
  }

  int curTemplatelumaOffset = 1 << (cu->slice->getSPS()->getBitDepth(ChannelType::LUMA) - 1);
  int refPosX               = 0;
  int refPosY               = 0;
  if (refSizeX || refSizeY)
  {
    refPosX               = refSizeX > 0 ? refSizeX - 1 : 0;
    refPosY               = refSizeY > 0 ? refSizeY - 1 : 0;
    curTemplatelumaOffset = curPointTemplate[refPosY * picStride + refPosX];
  }
#if JVET_AG0136_INTRA_TMP_LIC
  if (useMR)
  {
    Pel* const ptrOffsetsFusionUseMR = m_memOffsetsFusionUseMR[cu->tmpIdx - 3];
    for (int i = 0; i < foundCandiNum; i++)
    {
      const int* const ptrLicInd = ptrLicParamsFusion[i];
      ptrOffsetsFusionUseMR[i] = ClipPel(rightShift(ptrLicInd[1] * refPointTemplate[i][refPosY * picStride + refPosX], ptrLicInd[0]) + ptrLicInd[2], cu->cs->slice->clpRng(COMPONENT_Y));
    }
  }
  Pel arrayTemp[TMP_FUSION_NUM][(MAX_CU_SIZE + TMP_TEMPLATE_SIZE) * (MAX_CU_SIZE + TMP_TEMPLATE_SIZE)];
  if (useMR)
  {
    for (int i = 0; i < foundCandiNum; i++)
    {
      Pel* ptrTemp = &arrayTemp[i][0];
      const Pel* ptrRefPointCurr = refPointTemplate[i];
      if (refSizeY)
      {
        for (int j = 0; j < refSizeY; j++)
        {
          memcpy(ptrTemp, ptrRefPointCurr, areaWidth * sizeof(Pel));
          ptrTemp += areaWidth;
          ptrRefPointCurr += picStride;
        }
      }
      if (refSizeX)
      {
        for (int j = 0; j < uiHeight; j++)
        {
          memcpy(ptrTemp, ptrRefPointCurr, refSizeX * sizeof(Pel));
          ptrTemp += areaWidth;
          ptrRefPointCurr += picStride;
        }
      }
    }
    const Pel* const ptrOffsetsFusionUseMR = m_memOffsetsFusionUseMR[cu->tmpIdx - 3];
    for (int i = 0; i < foundCandiNum; i++)
    {
      const int* const ptrLicInd = ptrLicParamsFusion[i];
      if (refSizeY)
      {
        PelBuf bufferTemp(arrayTemp[i], areaWidth, areaWidth, refSizeY);
        bufferTemp.linearTransform(ptrLicInd[1], ptrLicInd[0], ptrLicInd[2], true, (cu->cs)->slice->clpRng(COMPONENT_Y));
        bufferTemp.subtract(ptrOffsetsFusionUseMR[i]);
      }
      if (refSizeX)
      {
        PelBuf bufferTemp(arrayTemp[i] + refSizeY * areaWidth, areaWidth, refSizeX, uiHeight);
        bufferTemp.linearTransform(ptrLicInd[1], ptrLicInd[0], ptrLicInd[2], true, (cu->cs)->slice->clpRng(COMPONENT_Y));
        bufferTemp.subtract(ptrOffsetsFusionUseMR[i]);
      }
    }
  }
#endif
  for (int y = 0; y < areaHeight; y++)
  {
    for (int x = 0; x < areaWidth; x++)
    {
      if (x >= refSizeX && y >= refSizeY)
      {
        continue;
      }

      int i;
#if JVET_AG0136_INTRA_TMP_LIC
      if (useMR)
      {
        for (i = 0; i < foundCandiNum; i++)
        {
          m_a[i][sampleNum] = arrayTemp[i][y * areaWidth + x];
        }
      }
      else
      {
#endif
      for (i = 0; i < foundCandiNum; i++)
      {
        m_a[i][sampleNum] = refPointTemplate[i][y * picStride + x] - refPointTemplate[i][refPosY * picStride + refPosX];
      }
#if JVET_AG0136_INTRA_TMP_LIC
      }
#endif
      for (; i < TMP_FUSION_PARAMS - 1; i++)
      {
        m_a[i][sampleNum] = 0;
      }

      m_a[i++][sampleNum] = tmpFusionModel.bias();

      m_cb[sampleNum++] = curPointTemplate[y * picStride + x];
    }
  }
  if (!sampleNum)   // Number of samples can go to zero in the multimode case
  {
    tmpFusionModel.clearModel();
  }
  else
  {
    m_cccmSolver.solve1(m_a, m_cb, sampleNum, curTemplatelumaOffset, tmpFusionModel);
  }
}

void IntraPrediction::xTMPFusionCalcModels(CodingUnit *cu, unsigned int uiBlkWidth, unsigned int uiBlkHeight,
                                           RefTemplateType tempType
#if JVET_AG0136_INTRA_TMP_LIC
                                           , const bool useMR
#endif
)
{
#if JVET_AG0136_INTRA_TMP_LIC
  IntraTMPFusionInfo& tmpFusionInfo = (useMR ? m_tmpFusionInfoUseMR : m_tmpFusionInfo)[cu->tmpIdx];
  const int foundCandiNum = tmpFusionInfo.tmpFusionNumber;
#else
  int foundCandiNum = m_tmpFusionInfo[cu->tmpIdx].tmpFusionNumber;
#endif
  if (foundCandiNum < 1)
  {
    return;
  }
  int      iOffsetY, iOffsetX;
  CompArea area      = cu->Y();
  Pel *    ref       = cu->cs->picture->getRecoBuf(area).buf;
  ptrdiff_t      picStride = cu->cs->picture->getRecoBuf(area).stride;

  Pel *refPointTemplate[TMP_BEST_CANDIDATES] = { NULL };
  Pel *curPointTemplate                      = nullptr;
#if JVET_AG0136_INTRA_TMP_LIC
  int* ptrLicParamsFusion[TMP_BEST_CANDIDATES] = { NULL };
#endif
  for (int i = 0; i < foundCandiNum; i++)
  {
#if JVET_AG0136_INTRA_TMP_LIC
    iOffsetX = (useMR ? m_tmpXdispUseMR : m_tmpXdisp)[i + tmpFusionInfo.tmpFusionIdx];
    iOffsetY = (useMR ? m_tmpYdispUseMR : m_tmpYdisp)[i + tmpFusionInfo.tmpFusionIdx];
    if (useMR)
    {
      ptrLicParamsFusion[i] = &getMemLicParams(0, i + tmpFusionInfo.tmpFusionIdx)[0];
    }
#else
    iOffsetX = m_tmpXdisp[i + m_tmpFusionInfo[cu->tmpIdx].tmpFusionIdx];
    iOffsetY = m_tmpYdisp[i + m_tmpFusionInfo[cu->tmpIdx].tmpFusionIdx];
#endif

    if (tempType == RefTemplateType::L_SHAPE_TEMPLATE)
    {
      refPointTemplate[i] = (ref + iOffsetY * picStride + iOffsetX) - picStride * TMP_TEMPLATE_SIZE - TMP_TEMPLATE_SIZE;
      curPointTemplate    = ref - TMP_TEMPLATE_SIZE * picStride - TMP_TEMPLATE_SIZE;
    }
    else if (tempType == RefTemplateType::ABOVE_TEMPLATE)
    {
      refPointTemplate[i] = (ref + iOffsetY * picStride + iOffsetX) - picStride * TMP_TEMPLATE_SIZE;
      curPointTemplate    = ref - TMP_TEMPLATE_SIZE * picStride;
    }
    else if (tempType == RefTemplateType::LEFT_TEMPLATE)
    {
      refPointTemplate[i] = (ref + iOffsetY * picStride + iOffsetX) - TMP_TEMPLATE_SIZE;
      curPointTemplate    = ref - TMP_TEMPLATE_SIZE;
    }
  }
  CccmModel tmpFusionModel( TMP_FUSION_PARAMS, cu->slice->getSPS()->getBitDepth(ChannelType::LUMA) );

  xTMPFusionCalcParams(cu, area, tmpFusionModel, foundCandiNum, tempType, curPointTemplate, refPointTemplate
#if JVET_AG0136_INTRA_TMP_LIC
                       , useMR, ptrLicParamsFusion
#endif
  );

  for (int i = 0; i < TMP_FUSION_PARAMS; i++)
  {
#if JVET_AG0136_INTRA_TMP_LIC
    tmpFusionInfo.tmpFushionParams[i] = tmpFusionModel.params[i];
#else
    m_tmpFusionInfo[cu->tmpIdx].tmpFushionParams[i] = tmpFusionModel.params[i];
#endif
  }
}

void IntraPrediction::xCalTmpFlmParam(CodingUnit *cu, unsigned int uiBlkWidth, unsigned int uiBlkHeight,
                                      RefTemplateType tempType)
{
  int foundCandiNum = m_tmpNumCand;

  if (foundCandiNum < 1)
  {
    return;
  }

  CompArea area = cu->Y();

  xGetTmpFlmRefBuf(cu, uiBlkWidth, uiBlkHeight, tempType);

  int areaWidth, areaHeight, refSizeX, refSizeY;

  refSizeX         = m_tmpRefArea[cu->tmpIdx].x;
  refSizeY         = m_tmpRefArea[cu->tmpIdx].y;
  areaWidth        = m_tmpRefArea[cu->tmpIdx].width;
  areaHeight       = m_tmpRefArea[cu->tmpIdx].height;
  int    refStride = areaWidth + 2 * TMP_FILTER_PADDING;   // Including paddings required for the 2D filter
  int    refOrigin = refStride * TMP_FILTER_PADDING + TMP_FILTER_PADDING;
  PelBuf tmpRefBuf = PelBuf(m_tmpRefBuf[cu->tmpIdx] + refOrigin, refStride, areaWidth, areaHeight);

  int sampleNum = 0;

  Pel *ref       = cu->cs->picture->getRecoBuf(area).buf;   // cur Template
  ptrdiff_t  picStride = cu->cs->picture->getRecoBuf(area).stride;

  ref = ref - refSizeY * picStride - refSizeX;
  int offset = 1 << (cu->slice->getSPS()->getBitDepth(ChannelType::LUMA) - 1);
  if (refSizeX || refSizeY)
  {
    int  refPosX   = refSizeX > 0 ? refSizeX - 1 : 0;
    int  refPosY   = refSizeY > 0 ? refSizeY - 1 : 0;
    Pel *refOffset = ref + refPosY * picStride + refPosX;
    offset         = refOffset[0];
  }

  // Collect reference data to input matrix A and target vector Y
  Pel* Y = m_cb;

  CccmModel tmpModel( TMP_FLM_PARAMS, cu->cs->sps->getBitDepth( ChannelType::LUMA ) );

  for (int y = 0; y < areaHeight; y++)
  {
    for (int x = 0; x < areaWidth; x++)
    {
      if (x >= refSizeX && y >= refSizeY)
      {
        continue;
      }

      m_a[0][sampleNum] = tmpRefBuf.at(x, y);       // C
      m_a[1][sampleNum] = tmpRefBuf.at(x, y - 1);   // N
      m_a[2][sampleNum] = tmpRefBuf.at(x, y + 1);   // S
      m_a[3][sampleNum] = tmpRefBuf.at(x - 1, y);   // W
      m_a[4][sampleNum] = tmpRefBuf.at(x + 1, y);   // E
      m_a[5][sampleNum] = tmpModel.bias();

      Y[sampleNum++] = ref[x];
    }
    ref += picStride;
  }

  if (!sampleNum)   // Number of samples can go to zero in the multimode case
  {
    tmpModel.clearModel();
  }
  else
  {
    m_cccmSolver.solve1(m_a, Y, sampleNum, offset, tmpModel);
  }

  for (int i = 0; i < TMP_FLM_PARAMS; i++)
  {
    m_tmpFlmParams[i][cu->tmpIdx] = tmpModel.params[i];
  }
}
#if JVET_AE0077_EXT_INTRATMP
void IntraPrediction::xCalcTmpFlmRefArea(CodingUnit *cu, unsigned int uiBlkWidth, unsigned int uiBlkHeight,
                                         RefTemplateType tempType, bool &leftPadding, bool &rightPadding,
                                         bool &abovePadding, bool &belowPadding)
{
  int regionId      = m_mtmpCandList[cu->tmpIdx].m_rId;
#if JVET_AG0151_INTRA_TMP_MERGE_MODE
#if JVET_AH0055_INTRA_TMP_ARBVP
  if (regionId == 6 || regionId == 7)
#else
  if (regionId == 6)
#endif
  {
    leftPadding = 1;
    rightPadding = 1;
    abovePadding = 1;
    belowPadding = 1;
    return;
  }
#endif
  int      iHorMax = 0, iHorMin = 0, iVerMax = 0, iVerMin = 0;
  CompArea area       = cu->blocks[COMPONENT_Y];
  int      iCurrY     = area.pos().y;
  int      iCurrX     = area.pos().x;
  Position ctuRsAddr  = CU::getCtuXYAddr(*cu);
  int      offsetLCUY = iCurrY - ctuRsAddr.y;
  int      offsetLCUX = iCurrX - ctuRsAddr.x;

  int pX = m_tmpXdisp[cu->tmpIdx];
  int pY = m_tmpYdisp[cu->tmpIdx];

  CHECK(regionId < 0 || regionId > 5, "region Id error\n");
  clipMvIntraConstraint(cu, regionId, iHorMin, iHorMax, iVerMin, iVerMax,
    TMP_TEMPLATE_SIZE, uiBlkWidth, uiBlkHeight, iCurrY, iCurrX, offsetLCUY, offsetLCUX, tempType);

  leftPadding  = !(pX > iHorMin);
  rightPadding = !(pX < iHorMax);
  abovePadding = !(pY > iVerMin);
  belowPadding = !(pY < iVerMax);
#if JVET_AE0077_EXT_INTRATMP
  int iBlkWidth = uiBlkWidth;
  int iBlkHeight = uiBlkHeight;
  int bestPosX = iCurrX + pX;
  int bestPosY = iCurrY + pY;
  if (regionId == 4 || regionId == 5
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
    || regionId == 1 || regionId == 3
#endif
    )
  {
    if (!cu->cs->isDecomp(Position(bestPosX + iBlkWidth - 1, bestPosY + iBlkHeight), ChannelType::LUMA))
    {
      belowPadding = true;
    }
    if (!cu->cs->isDecomp(Position(bestPosX + iBlkWidth, bestPosY + iBlkHeight - 1), ChannelType::LUMA))
    {
      rightPadding = true;
    }
  }
#endif
}
#else
void IntraPrediction::xCalcTmpFlmRefArea(CodingUnit *cu, unsigned int uiBlkWidth, unsigned int uiBlkHeight,
                                         RefTemplateType tempType, bool &leftPadding, bool &rightPadding,
                                         bool &abovePadding, bool &belowPadding)
{
  int searchRangeWidth  = std::max(TMP_SEARCH_RANGE_MULT_FACTOR * (int) uiBlkWidth, TMP_MINSR);
  int searchRangeHeight = std::max(TMP_SEARCH_RANGE_MULT_FACTOR * (int) uiBlkHeight, TMP_MINSR);

  int iMvShift      = 0;
  int iTemplateSize = TMP_TEMPLATE_SIZE;
  int iBlkWidth     = uiBlkWidth;
  int iBlkHeight    = uiBlkHeight;
  int regionId      = m_mtmpCandList[cu->tmpIdx].m_rId;

  int      iHorMax = 0, iHorMin = 0, iVerMax = 0, iVerMin = 0;
  CompArea area       = cu->blocks[COMPONENT_Y];
  int      iCurrY     = area.pos().y;
  int      iCurrX     = area.pos().x;
  Position ctuRsAddr  = CU::getCtuXYAddr(*cu);
  int      offsetLCUY = iCurrY - ctuRsAddr.y;
  int      offsetLCUX = iCurrX - ctuRsAddr.x;

  int pX = cu->tmpXdisp[cu->tmpIdx];
  int pY = cu->tmpYdisp[cu->tmpIdx];

  int bestPosX = iCurrX + pX;
  int bestPosY = iCurrY + pY;
  CHECK(regionId < 0 || regionId > 5, "region Id error\n");
  if (regionId == 0)   // above outside LCU
  {
    iHorMax = std::min((iCurrX + searchRangeWidth) << iMvShift,(int)((cu->cs->pps->getPicWidthInLumaSamples() - iBlkWidth) << iMvShift));
    iHorMin = std::max((tempType != RefTemplateType::ABOVE_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrX - searchRangeWidth) << iMvShift);

    iVerMax = (iCurrY - iBlkHeight - offsetLCUY) << iMvShift;
    iVerMin = std::max((tempType != RefTemplateType::LEFT_TEMPLATE) ? iTemplateSize << iMvShift : 0, ((iCurrY - searchRangeHeight) << iMvShift));
  }
  else if (regionId == 1)   // left outside LCU
  {
    iHorMax = (iCurrX - iBlkWidth) << iMvShift;
    iHorMin = std::max((tempType != RefTemplateType::ABOVE_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrX - searchRangeWidth) << iMvShift);
    iVerMin = std::max((tempType != RefTemplateType::LEFT_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrY - iBlkHeight - offsetLCUY) << iMvShift);
    iVerMax = (iCurrY) << iMvShift;
  }
  else if (regionId == 2)   // left outside LCU (can reach the bottom row of LCU)
  {
    iHorMin = std::max((tempType != RefTemplateType::ABOVE_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrX - searchRangeWidth) << iMvShift);
    iHorMax = (iCurrX - offsetLCUX - iBlkWidth) << iMvShift;

    iVerMin = (iCurrY + 1) << iMvShift;
    iVerMax = std::min(cu->cs->pps->getPicHeightInLumaSamples() - iBlkHeight,
                       (iCurrY - offsetLCUY + cu->cs->sps->getCTUSize() - iBlkHeight) << iMvShift);
  }
  else if (regionId == 3)   // within CTU
  {
    iVerMin = std::max((tempType != RefTemplateType::LEFT_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrY - offsetLCUY - iBlkHeight + 1) << iMvShift);
    iVerMax = (iCurrY - iBlkHeight) << iMvShift;
    iHorMin = std::max((tempType != RefTemplateType::ABOVE_TEMPLATE) ? iTemplateSize << iMvShift : 0, (iCurrX - iBlkWidth + 1) << iMvShift);
    iHorMax = (iCurrX);
  }

  leftPadding  = !(bestPosX > iHorMin);
  rightPadding = !(bestPosX < iHorMax);
  abovePadding = !(bestPosY > iVerMin);
  belowPadding = !(bestPosY < iVerMax);
}
#endif
void IntraPrediction::xGetTmpFlmRefBuf(CodingUnit *cu, unsigned int uiBlkWidth, unsigned int uiBlkHeight,
                                       RefTemplateType tempType)
{
  int pX = m_tmpXdisp[cu->tmpIdx];
  int pY = m_tmpYdisp[cu->tmpIdx];

  int      iOffsetY, iOffsetX;
  Pel *    refTarget;
  CompArea area     = cu->Y();
  int      uiHeight = area.height;
  int      uiWidth  = area.width;

  Pel *ref       = cu->cs->picture->getRecoBuf(area).buf;
  ptrdiff_t  picStride = cu->cs->picture->getRecoBuf(area).stride;

  iOffsetY       = pY;
  iOffsetX       = pX;
  refTarget      = ref + iOffsetY * picStride + iOffsetX;   // refTarget
  int areaWidth  = uiWidth + TMP_TEMPLATE_SIZE;
  int areaHeight = uiHeight + TMP_TEMPLATE_SIZE;
  int refSizeX   = TMP_TEMPLATE_SIZE;
  int refSizeY   = TMP_TEMPLATE_SIZE;

  Pel *refTemp    = nullptr;
  bool paddingTop = false, paddingLeft = false, paddingRight = false, paddingBottom = false;
  xCalcTmpFlmRefArea(cu, uiBlkWidth, uiBlkHeight, tempType, paddingLeft, paddingRight, paddingTop, paddingBottom);

  if (tempType == RefTemplateType::L_SHAPE_TEMPLATE)
  {
    refSizeX   = TMP_TEMPLATE_SIZE;
    refSizeY   = TMP_TEMPLATE_SIZE;
    areaWidth  = uiWidth + TMP_TEMPLATE_SIZE;
    areaHeight = uiHeight + TMP_TEMPLATE_SIZE;
    refTemp    = refTarget - TMP_TEMPLATE_SIZE * picStride - TMP_TEMPLATE_SIZE;
  }
  else if (tempType == RefTemplateType::ABOVE_TEMPLATE)
  {
    refSizeX   = 0;
    refSizeY   = TMP_TEMPLATE_SIZE;
    areaWidth  = uiWidth;
    areaHeight = uiHeight + TMP_TEMPLATE_SIZE;
    refTemp    = refTarget - TMP_TEMPLATE_SIZE * picStride;
  }
  else if (tempType == RefTemplateType::LEFT_TEMPLATE)
  {
    refSizeX   = TMP_TEMPLATE_SIZE;
    refSizeY   = 0;
    areaWidth  = uiWidth + TMP_TEMPLATE_SIZE;
    areaHeight = uiHeight;
    refTemp    = refTarget - TMP_TEMPLATE_SIZE;
  }
  m_tmpRefArea[cu->tmpIdx] = Area(refSizeX, refSizeY, areaWidth, areaHeight);

  int refStride = areaWidth + 2 * TMP_FILTER_PADDING;   // Including paddings required for the 2D filter
  int refOrigin = refStride * TMP_FILTER_PADDING + TMP_FILTER_PADDING;

  PelBuf tmpRefBuf = PelBuf(m_tmpRefBuf[cu->tmpIdx] + refOrigin, refStride, areaWidth, areaHeight);
  PelBuf srcRefBuf = PelBuf(refTemp, picStride, areaWidth, areaHeight);
  int offset = 1 << (cu->slice->getSPS()->getBitDepth(ChannelType::LUMA) - 1);
  if (refSizeX || refSizeY)
  {
    int refPosX = refSizeX > 0 ? refSizeX - 1 : 0;
    int refPosY = refSizeY > 0 ? refSizeY - 1 : 0;
    offset      = srcRefBuf.at(refPosX, refPosY);
  }

  for (int y = (paddingTop ? 0 : -1); y < (paddingBottom ? areaHeight : areaHeight + 1); y++)
  {
    for (int x = (paddingLeft ? 0 : -1); x < (paddingRight ? areaWidth : areaWidth + 1); x++)
    {
      tmpRefBuf.at(x, y) = srcRefBuf.at(x, y) - offset;
    }
  }

  // Pad top area
  if (paddingTop)
  {
    for (int x = (paddingLeft ? 0 : -1); x < (paddingRight ? areaWidth : areaWidth + 1); x++)
    {
      tmpRefBuf.at(x, -1) = tmpRefBuf.at(x, 0);
    }
  }
  // Pad bottom area
  if (paddingBottom)
  {
    for (int x = (paddingLeft ? 0 : -1); x < (paddingRight ? areaWidth : areaWidth + 1); x++)
    {
      tmpRefBuf.at(x, areaHeight) = tmpRefBuf.at(x, areaHeight - 1);
    }
  }

  // Pad right area
  if (paddingRight)
  {
    for (int y = -1; y <= areaHeight; y++)
    {
      tmpRefBuf.at(areaWidth, y) = tmpRefBuf.at(areaWidth - 1, y);
    }
  }
  // Pad left area
  if (paddingLeft)
  {
    for (int y = -1; y <= areaHeight; y++)
    {
      tmpRefBuf.at(-1, y) = tmpRefBuf.at(0, y);
    }
  }
}
void IntraPrediction::xTMPFusionApplyModel(PelBuf &piPred, unsigned int uiBlkWidth, unsigned int uiBlkHeight,
                                           RefTemplateType tempType, CodingUnit *cu
#if JVET_AG0136_INTRA_TMP_LIC
                                           , const bool useMR
#endif
  , bool bDeriveDimdMode)
{
#if JVET_AG0136_INTRA_TMP_LIC
  const IntraTMPFusionInfo& tmpFusionInfo = (useMR ? m_tmpFusionInfoUseMR : m_tmpFusionInfo)[cu->tmpIdx];
  const bool bTmpFusion = cu->tmpFusionFlag && tmpFusionInfo.bValid;
  if (!bTmpFusion || !tmpFusionInfo.bFilter)
#else
  bool bTmpFusion = cu->tmpFusionFlag && m_tmpFusionInfo[cu->tmpIdx].bValid;
  if (!bTmpFusion || !m_tmpFusionInfo[cu->tmpIdx].bFilter)
#endif
  {
    return;
  }
#if JVET_AG0136_INTRA_TMP_LIC
  const int foundCandiNum = tmpFusionInfo.tmpFusionNumber;
#else
  int foundCandiNum = m_tmpFusionInfo[cu->tmpIdx].tmpFusionNumber;
#endif
  if (foundCandiNum < 1)
  {
    return;
  }

  CccmModel tmpFusionModel( TMP_FUSION_PARAMS, cu->slice->getSPS()->getBitDepth(ChannelType::LUMA));
  for (int i = 0; i < TMP_FUSION_PARAMS; i++)
  {
#if JVET_AG0136_INTRA_TMP_LIC
    tmpFusionModel.params[i] = tmpFusionInfo.tmpFushionParams[i];
#else
    tmpFusionModel.params[i] = m_tmpFusionInfo[cu->tmpIdx].tmpFushionParams[i];
#endif
  }
  CompArea      area      = cu->Y();
  Pel *         ref       = cu->cs->picture->getRecoBuf(area).buf;
  ptrdiff_t           picStride = cu->cs->picture->getRecoBuf(area).stride;
  const ClpRng &clpRng(cu->cs->slice->clpRng(COMPONENT_Y));
#if !JVET_AG0136_INTRA_TMP_LIC
  int           iOffsetY, iOffsetX;
#endif
  Pel*          samples = m_samples;
  Pel *         refPointPatch[TMP_BEST_CANDIDATES] = { NULL };

  memset( samples, 0, sizeof( Pel ) * TMP_FUSION_PARAMS);

#if JVET_AG0136_INTRA_TMP_LIC
  Pel arrayTemp[TMP_FUSION_NUM][MAX_CU_SIZE * MAX_CU_SIZE];
  if (useMR)
  {
    const Pel* const ptrOffsetsFusionUseMR = m_memOffsetsFusionUseMR[cu->tmpIdx - 3];
    for (int i = 0; i < foundCandiNum; i++)
    {
      Pel* ptrTemp = &arrayTemp[i][0];
      const Pel* ptrRefPointCurr = ref + m_tmpYdispUseMR[i + tmpFusionInfo.tmpFusionIdx] * picStride + m_tmpXdispUseMR[i + tmpFusionInfo.tmpFusionIdx];
      for (int j = 0; j < uiBlkHeight; j++)
      {
        memcpy(ptrTemp, ptrRefPointCurr, uiBlkWidth * sizeof(Pel));
        ptrTemp += uiBlkWidth;
        ptrRefPointCurr += picStride;
      }
      PelBuf bufferTemp(arrayTemp[i], uiBlkWidth, uiBlkWidth, uiBlkHeight);
      const int* const ptrLicInd = &getMemLicParams(0, i + tmpFusionInfo.tmpFusionIdx)[0];
      bufferTemp.linearTransform(ptrLicInd[1], ptrLicInd[0], ptrLicInd[2], true, (cu->cs)->slice->clpRng(COMPONENT_Y));
      bufferTemp.subtract(ptrOffsetsFusionUseMR[i]);
    }
  }
  else
  {
    for (int i = 0; i < foundCandiNum; i++)
    {
      refPointPatch[i] = ref + m_tmpYdisp[i + tmpFusionInfo.tmpFusionIdx] * picStride + m_tmpXdisp[i + tmpFusionInfo.tmpFusionIdx];
    }
  }
#else
  for (int i = 0; i < foundCandiNum; i++)
  {
    iOffsetY         = m_tmpYdisp[i + m_tmpFusionInfo[cu->tmpIdx].tmpFusionIdx];
    iOffsetX         = m_tmpXdisp[i + m_tmpFusionInfo[cu->tmpIdx].tmpFusionIdx];
    refPointPatch[i] = ref + iOffsetY * picStride + iOffsetX;
  }
#endif
  Pel *pPred    = piPred.buf;
  ptrdiff_t  uiStride = piPred.stride;
  for (int y = 0; y < uiBlkHeight; y++)
  {
    for (int x = 0; x < uiBlkWidth; x++)
    {
      int i = 0;
#if JVET_AG0136_INTRA_TMP_LIC
      if (useMR)
      {
        for (i = 0; i < foundCandiNum; i++)
        {
          samples[i] = arrayTemp[i][y * uiBlkWidth + x];
        }
      }
      else
      {      
#endif
      if (tempType == RefTemplateType::L_SHAPE_TEMPLATE)
      {
        for (i = 0; i < foundCandiNum; i++)
        {
          samples[i] = refPointPatch[i][y * picStride + x] - refPointPatch[i][-picStride - 1];
        }
      }
      else if (tempType == RefTemplateType::ABOVE_TEMPLATE)
      {
        for (i = 0; i < foundCandiNum; i++)
        {
          samples[i] = refPointPatch[i][y * picStride + x] - refPointPatch[i][-picStride];
        }
      }
      else if (tempType == RefTemplateType::LEFT_TEMPLATE)
      {
        for (i = 0; i < foundCandiNum; i++)
        {
          samples[i] = refPointPatch[i][y * picStride + x] - refPointPatch[i][-1];
        }
      }
#if JVET_AG0136_INTRA_TMP_LIC
      }
#endif
      for (; i < TMP_FUSION_PARAMS - 1; i++)
      {
        samples[i] = 0;
      }
      samples[i++]            = tmpFusionModel.bias();
      pPred[y * uiStride + x] = ClipPel<Pel>(tmpFusionModel.convolve(samples), clpRng);
    }
  }
#if JVET_AG0136_INTRA_TMP_LIC
  const int pX = (useMR ? m_tmpXdispUseMR : m_tmpXdisp)[tmpFusionInfo.tmpFusionIdx];
  const int pY = (useMR ? m_tmpYdispUseMR : m_tmpYdisp)[tmpFusionInfo.tmpFusionIdx];
#else
  int pX = m_tmpXdisp[m_tmpFusionInfo[cu->tmpIdx].tmpFusionIdx];
  int pY = m_tmpYdisp[m_tmpFusionInfo[cu->tmpIdx].tmpFusionIdx];
#endif

  cu->firstPU->interDir               = 1;
  cu->firstPU->refIdx[REF_PIC_LIST_0] = IBC_REF_IDX;
  cu->firstPU->mv->set(pX << MV_FRACTIONAL_BITS_INTERNAL, pY << MV_FRACTIONAL_BITS_INTERNAL);
  cu->firstPU->bv.set(pX, pY);

#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST && !INTRA_OBMC
  if (bDeriveDimdMode)
  {
    PelBuf predBuf      = piPred;
    cu->intraTmpDimdMode = deriveIpmForTransform(*cu,predBuf
#if JVET_AK0217_INTRA_MTSS || JVET_AI0050_INTER_MTSS
      , cu->dimdDerivedIntraDir2nd
#endif
    );
  }
#endif
  return;
}

void IntraPrediction::xGenerateTmpFlmPred(PelBuf &piPred, unsigned int uiBlkWidth, unsigned int uiBlkHeight,
                                          RefTemplateType tempType, CodingUnit *cu, bool bDeriveDimdMode)
{
  if (!cu->tmpFlmFlag)
  {
    return;
  }
  const ClpRng &            clpRng(cu->cs->slice->clpRng(COMPONENT_Y));
  Pel* samples = m_samples;
  CccmModel tmpModel( TMP_FLM_PARAMS, cu->cs->sps->getBitDepth(ChannelType::LUMA));

  for (int i = 0; i < TMP_FLM_PARAMS; i++)
  {
    tmpModel.params[i] = m_tmpFlmParams[i][cu->tmpIdx];
  }

  int refStride = m_tmpRefArea[cu->tmpIdx].width + 2 * TMP_FILTER_PADDING;   // Including paddings required for the 2D filter
  int refOrigin = refStride * (m_tmpRefArea[cu->tmpIdx].y + TMP_FILTER_PADDING) + m_tmpRefArea[cu->tmpIdx].x + TMP_FILTER_PADDING;
  PelBuf tmpRefBuf = PelBuf(m_tmpRefBuf[cu->tmpIdx] + refOrigin, refStride, uiBlkWidth, uiBlkHeight);

  for (int y = 0; y < tmpRefBuf.height; y++)
  {
    for (int x = 0; x < tmpRefBuf.width; x++)
    {
      samples[0] = tmpRefBuf.at(x, y);       // C
      samples[1] = tmpRefBuf.at(x, y - 1);   // N
      samples[2] = tmpRefBuf.at(x, y + 1);   // S
      samples[3] = tmpRefBuf.at(x - 1, y);   // W
      samples[4] = tmpRefBuf.at(x + 1, y);   // E
      samples[5] = tmpModel.bias();

      piPred.at(x, y) = ClipPel<Pel>(tmpModel.convolve(samples), clpRng);
    }
  }
  int pX = m_tmpXdisp[cu->tmpIdx];
  int pY = m_tmpYdisp[cu->tmpIdx];

  cu->firstPU->interDir               = 1;
  cu->firstPU->refIdx[REF_PIC_LIST_0] = IBC_REF_IDX;
  cu->firstPU->mv->set(pX << MV_FRACTIONAL_BITS_INTERNAL, pY << MV_FRACTIONAL_BITS_INTERNAL);
  cu->firstPU->bv.set(pX, pY);

#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST && !INTRA_OBMC
  if (bDeriveDimdMode)
  {
    PelBuf predBuf      = piPred;
    cu->intraTmpDimdMode = deriveIpmForTransform(*cu,predBuf
#if JVET_AK0217_INTRA_MTSS || JVET_AI0050_INTER_MTSS
      , cu->dimdDerivedIntraDir2nd
#endif
    );
  }
#endif
  return;
}

void IntraPrediction::xPadForInterpolation(CodingUnit *cu)
{
  CodingStructure &cs       = *cu->cs;
  int              uiWidth  = cu->lwidth();
  int              uiHeight = cu->lheight();

  Position pos = cu->Y().offset(m_tmpXdisp[cu->tmpIdx], m_tmpYdisp[cu->tmpIdx]);

  const UnitArea localUnitArea(cu->firstPU->chromaFormat,
                               Area(0, 0, uiWidth + 2 * TMP_SUBPEL_PAD_NUM, uiHeight + 2 * TMP_SUBPEL_PAD_NUM));
  PelBuf         dstBuffer = m_tempBuffer[0].getBuf(localUnitArea.Y());
  ptrdiff_t            dstStride = dstBuffer.stride;
  Pel *          dst0      = dstBuffer.buf + TMP_SUBPEL_PAD_NUM + TMP_SUBPEL_PAD_NUM * dstStride;
  Pel *          dst       = dst0;

  ptrdiff_t  srcStride = cu->cs->picture->getRecoBuf(cu->firstPU->Y()).stride;
  Pel *src0 =
    cu->cs->picture->getRecoBuf(cu->firstPU->Y()).buf + m_tmpXdisp[cu->tmpIdx] + m_tmpYdisp[cu->tmpIdx] * srcStride;
  Pel *src = src0;

  // block
  for (int j = 0; j < uiHeight; j++)
  {
    for (int i = 0; i < uiWidth; i++)
    {
      dst[i + j * dstStride] = src[i + j * srcStride];
    }
  }

  // above
  for (int j = -1; j >= -TMP_SUBPEL_PAD_NUM; j--)
  {
    for (int i = 0; i < uiWidth; i++)
    {
      dst[i + j * dstStride] =
        cs.isDecomp(pos.offset(i, j), ChannelType::LUMA) ? src[i + j * srcStride] : dst[i + (j + 1) * dstStride];
    }
  }

  // bottom
  for (int j = uiHeight; j < uiHeight + TMP_SUBPEL_PAD_NUM; j++)
  {
    for (int i = 0; i < uiWidth; i++)
    {
      dst[i + j * dstStride] =
        cs.isDecomp(pos.offset(i, j), ChannelType::LUMA) ? src[i + j * srcStride] : dst[i + (j - 1) * dstStride];
    }
  }

  // left
  for (int j = 0; j < uiHeight; j++)
  {
    for (int i = -1; i >= -TMP_SUBPEL_PAD_NUM; i--)
    {
      dst[i + j * dstStride] =
        cs.isDecomp(pos.offset(i, j), ChannelType::LUMA) ? src[i + j * srcStride] : dst[i + 1 + j * dstStride];
    }
  }

  // right
  for (int j = 0; j < uiHeight; j++)
  {
    for (int i = uiWidth; i < uiWidth + TMP_SUBPEL_PAD_NUM; i++)
    {
      dst[i + j * dstStride] =
        cs.isDecomp(pos.offset(i, j), ChannelType::LUMA) ? src[i + j * srcStride] : dst[i - 1 + j * dstStride];
    }
  }

  // aboveleft
  for (int j = -1; j >= -TMP_SUBPEL_PAD_NUM; j--)
  {
    for (int i = -1; i >= -TMP_SUBPEL_PAD_NUM; i--)
    {
      dst[i + j * dstStride] =
        cs.isDecomp(pos.offset(i, j), ChannelType::LUMA) ? src[i + j * srcStride] : dst[i + 1 + j * dstStride];
    }
  }

  // aboveright
  for (int j = -1; j >= -TMP_SUBPEL_PAD_NUM; j--)
  {
    for (int i = uiWidth; i < uiWidth + TMP_SUBPEL_PAD_NUM; i++)
    {
      dst[i + j * dstStride] =
        cs.isDecomp(pos.offset(i, j), ChannelType::LUMA) ? src[i + j * srcStride] : dst[i - 1 + j * dstStride];
    }
  }

  // bottomleft
  for (int j = uiHeight; j < uiHeight + TMP_SUBPEL_PAD_NUM; j++)
  {
    for (int i = -1; i >= -TMP_SUBPEL_PAD_NUM; i--)
    {
      dst[i + j * dstStride] =
        cs.isDecomp(pos.offset(i, j), ChannelType::LUMA) ? src[i + j * srcStride] : dst[i + 1 + j * dstStride];
    }
  }

  // bottomright
  for (int j = uiHeight; j < uiHeight + TMP_SUBPEL_PAD_NUM; j++)
  {
    for (int i = uiWidth; i < uiWidth + TMP_SUBPEL_PAD_NUM; i++)
    {
      dst[i + j * dstStride] =
        cs.isDecomp(pos.offset(i, j), ChannelType::LUMA) ? src[i + j * srcStride] : dst[i - 1 + j * dstStride];
    }
  }
}
#endif
#if JVET_AG0136_INTRA_TMP_LIC
template <int SIZE>
void tmpFusionBlending(int16_t* __restrict  refTarget[] , const int* const __restrict pDiff, int16_t* __restrict piPred, const int height, const int width, const int log2WeightSum, ptrdiff_t strideUsed, ptrdiff_t uiStride)
{
  const int shift = 1 << (log2WeightSum - 1);
  for (int uiY = 0; uiY < height; uiY++)
  {
    for (int uiX = 0; uiX < width; uiX++)
    {
      int blend = shift;
      for (int i = 0; i < SIZE; i++)
      {
        blend += (pDiff[i] * refTarget[i][uiX + uiY*strideUsed]);
      }
      piPred[uiX + uiY*uiStride] = static_cast<int16_t>(blend >> log2WeightSum);
    }
  }
}
#endif
#if !JVET_AD0086_ENHANCED_INTRA_TMP 
bool IntraPrediction::generateTMPrediction(Pel* piPred, ptrdiff_t uiStride, CompArea area, int& foundCandiNum, CodingUnit* cu)
{
  bool bSucceedFlag = true;

  foundCandiNum = cu->tmpNumCand;
  if( foundCandiNum < 1 )
  {
    return false;
  }

#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST
  Pel* pPred = piPred;
#endif

  int pX = cu->tmpXdisp;
  int pY = cu->tmpYdisp;
  int iOffsetY, iOffsetX;
  Pel* refTarget;
  int uiHeight = area.height;
  int uiWidth = area.width;
  Pel* ref = cu->cs->picture->getRecoBuf(area).buf;
  ptrdiff_t picStride = cu->cs->picture->getRecoBuf(area).stride;
  iOffsetY  = pY;
  iOffsetX  = pX;
  refTarget = ref + iOffsetY * picStride + iOffsetX;
  for (unsigned int uiY = 0; uiY < uiHeight; uiY++)
  {
    for (unsigned int uiX = 0; uiX < uiWidth; uiX++)
    {
      piPred[uiX] = refTarget[uiX];
    }
    refTarget += picStride;
    piPred += uiStride;
  }

#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST
  CPelBuf predBuf(pPred, uiStride, uiWidth, uiHeight);
  cu->intraTmpDimdMode = deriveIpmForTransform(*cu, predBuf
#if JVET_AK0217_INTRA_MTSS || JVET_AI0050_INTER_MTSS
    , cu->dimdDerivedIntraDir2nd
#endif
  );
#endif
  return bSucceedFlag;
}
#endif

 
#if JVET_AD0086_ENHANCED_INTRA_TMP
#if JVET_AD0086_ENHANCED_INTRA_TMP
bool IntraPrediction::generateTMPrediction(Pel *piPred, ptrdiff_t uiStride, int &foundCandiNum, PredictionUnit &pu
#if JVET_AG0136_INTRA_TMP_LIC
                                           , const bool useMR
#endif
  , bool bDeriveDimdMode)
#else
bool IntraPrediction::generateTMPrediction(Pel *piPred, unsigned int uiStride, int &foundCandiNum, PredictionUnit &pu)
#endif
{
  bool         bSucceedFlag  = true;

#if JVET_AG0136_INTRA_TMP_LIC
  foundCandiNum = useMR ? m_tmpNumCandUseMR : m_tmpNumCand;
#else
  foundCandiNum = m_tmpNumCand;
#endif
  if (foundCandiNum < 1)
  {
    return false;
  }

#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST && !INTRA_OBMC
  Pel* pPred = piPred;
#endif
#if JVET_AD0086_ENHANCED_INTRA_TMP
  CodingUnit *cu         = pu.cu;
  CompArea    area       = pu.Y();
  int         uiHeight   = area.height;
  int         uiWidth    = area.width;
  Pel *       ref        = cu->cs->picture->getRecoBuf(area).buf;
  ptrdiff_t         picStride  = cu->cs->picture->getRecoBuf(area).stride;
#if JVET_AG0136_INTRA_TMP_LIC
  int pX = (useMR ? m_tmpXdispUseMR : m_tmpXdisp)[0];
  int pY = (useMR ? m_tmpYdispUseMR : m_tmpYdisp)[0];
#else
  int         pX         = m_tmpXdisp[0];
  int         pY         = m_tmpYdisp[0];
#endif

  bool bTmpFusion   = cu->tmpFusionFlag;
  int  tmpFusionNum = 0;
  int  tmpFusionIdx = 0;
  if (bTmpFusion)
  {
#if JVET_AG0136_INTRA_TMP_LIC
    const IntraTMPFusionInfo& tmpFusionInfo = (useMR ? m_tmpFusionInfoUseMR : m_tmpFusionInfo)[cu->tmpIdx];
    const bool bFilter = tmpFusionInfo.bFilter;
    tmpFusionNum = tmpFusionInfo.tmpFusionNumber;
#else
    bool bFilter      = m_tmpFusionInfo[cu->tmpIdx].bFilter;
    tmpFusionNum      = m_tmpFusionInfo[cu->tmpIdx].tmpFusionNumber;
#endif
    if (tmpFusionNum < 1 || bFilter)
    {
      return bSucceedFlag;
    }
#if JVET_AG0136_INTRA_TMP_LIC
    tmpFusionIdx  = tmpFusionInfo.tmpFusionIdx;
    pX         = (useMR ? m_tmpXdispUseMR : m_tmpXdisp)[tmpFusionIdx];
    pY         = (useMR ? m_tmpYdispUseMR : m_tmpYdisp)[tmpFusionIdx];
#else
    tmpFusionIdx      = m_tmpFusionInfo[cu->tmpIdx].tmpFusionIdx;
    pX         = m_tmpXdisp[tmpFusionIdx];
    pY         = m_tmpYdisp[tmpFusionIdx];
#endif
  }

  if (bTmpFusion)
  {
    const int log2WeightSum = 6;
#if JVET_AG0136_INTRA_TMP_LIC
    const int* const pDiff = (useMR ? m_tmpFusionInfoUseMR : m_tmpFusionInfo)[cu->tmpIdx].tmpFusionWeight;
#else
    int *pDiff = m_tmpFusionInfo[cu->tmpIdx].tmpFusionWeight;
#endif
    Pel *refTarget[TMP_FUSION_NUM];
#if JVET_AG0136_INTRA_TMP_LIC
    Pel arrayTemp[TMP_FUSION_NUM][MAX_CU_SIZE * MAX_CU_SIZE];
    if (useMR)
    {
      for (int i = 0; i < tmpFusionNum; i++)
      {
        Pel* ptrTemp = &arrayTemp[i][0];
        const Pel* ptrTarCurr = ref + m_tmpYdispUseMR[i + tmpFusionIdx] * picStride + m_tmpXdispUseMR[i + tmpFusionIdx];
        for (int j = 0; j < uiHeight; j++)
        {
          memcpy(ptrTemp, ptrTarCurr, uiWidth * sizeof(Pel));
          ptrTemp += uiWidth;
          ptrTarCurr += picStride;
        }
        PelBuf bufferTemp(arrayTemp[i], uiWidth, uiWidth, uiHeight);
        const int* const ptrLicInd = &getMemLicParams(0, i + tmpFusionIdx)[0];
        bufferTemp.linearTransform(ptrLicInd[1], ptrLicInd[0], ptrLicInd[2], true, (cu->cs)->slice->clpRng(COMPONENT_Y));
        refTarget[i] = &arrayTemp[i][0];
      }
    }
    else
    {
      for (int i = 0; i < tmpFusionNum; i++)
      {
        refTarget[i] = ref + m_tmpYdisp[i + tmpFusionIdx] * picStride + m_tmpXdisp[i + tmpFusionIdx];
      }
    }
    ptrdiff_t strideUsed = useMR ? uiWidth : picStride;
    switch (tmpFusionNum)
    {
      case 1:
        tmpFusionBlending<1>(refTarget, pDiff, piPred, uiHeight, uiWidth, log2WeightSum, strideUsed, uiStride);
        break;
      case 2:
        tmpFusionBlending<2>(refTarget, pDiff, piPred, uiHeight, uiWidth, log2WeightSum, strideUsed, uiStride);
        break;
      case 3:
        tmpFusionBlending<3>(refTarget, pDiff, piPred, uiHeight, uiWidth, log2WeightSum, strideUsed, uiStride);
        break;
      case 4:
        tmpFusionBlending<4>(refTarget, pDiff, piPred, uiHeight, uiWidth, log2WeightSum, strideUsed, uiStride);
        break;
      case 5:
        tmpFusionBlending<5>(refTarget, pDiff, piPred, uiHeight, uiWidth, log2WeightSum, strideUsed, uiStride);
        break;
      default:
        CHECK(true, "`tmpFusionNum` does not belong to [|1, 5|].");
        break;
    }
#else
    for (int i = 0; i < tmpFusionNum; i++)
    {
      refTarget[i] = ref + m_tmpYdisp[i + tmpFusionIdx] * picStride + m_tmpXdisp[i + tmpFusionIdx];
    }
    const int shift = 1 << (log2WeightSum - 1);
    for (unsigned int uiY = 0; uiY < uiHeight; uiY++)
    {
      for (unsigned int uiX = 0; uiX < uiWidth; uiX++)
      {
        int blend = shift;

        for (int i = 0; i < tmpFusionNum; i++)
        {
          blend += (pDiff[i] * refTarget[i][uiX]);
        }
        piPred[uiX] = (Pel)(blend >> log2WeightSum);
      }
      for (int i = 0; i < tmpFusionNum; i++)
      {
        refTarget[i] += picStride;
      }
      piPred += uiStride;
    }
#endif
  }
  else
  {
#if JVET_AG0136_INTRA_TMP_LIC
    pX = (useMR ? m_tmpXdispUseMR : m_tmpXdisp)[cu->tmpIdx];
    pY = (useMR ? m_tmpYdispUseMR : m_tmpYdisp)[cu->tmpIdx];
#else
    pX                            = m_tmpXdisp[cu->tmpIdx];
    pY                            = m_tmpYdisp[cu->tmpIdx];
#endif
    Pel *            refTarget    = ref + pY * picStride + pX;
    int              tmpIsSubPel  = cu->tmpIsSubPel;
    int              tmpSubPelIdx = cu->tmpSubPelIdx;
#if !JVET_AH0200_INTRA_TMP_BV_REORDER
    TmpSubPelDirType tmpSubPelDir = tmpIsSubPel ? (TmpSubPelDirType) tmpSubPelIdx : TmpSubPelDirType::LEFT_POS;

    const UnitArea localUnitArea(cu->firstPU->chromaFormat,
                                 Area(0, 0, uiWidth + 2 * TMP_SUBPEL_PAD_NUM, uiHeight + 2 * TMP_SUBPEL_PAD_NUM));
    PelBuf         predBuffer = m_tempBuffer[0].getBuf(localUnitArea.Y());
    ptrdiff_t            dstStride  = predBuffer.stride;
    Pel *          dst0       = predBuffer.buf + TMP_SUBPEL_PAD_NUM + TMP_SUBPEL_PAD_NUM * dstStride;
    Pel *          dst        = dst0;
    const ClpRng & clpRng(cu->cs->slice->clpRng(COMPONENT_Y));

    const TFilterCoeff *const f0 = InterpolationFilter::getChromaFilterTable(16);   // 1/2
    const TFilterCoeff *const f1 = InterpolationFilter::getChromaFilterTable(8);    // 1/4
    const TFilterCoeff *const f2 = InterpolationFilter::getChromaFilterTable(24);   // 3/4
#endif

    if (tmpIsSubPel == 0) // int-pel
    {
      for (unsigned int uiY = 0; uiY < uiHeight; uiY++)
      {
        memcpy(piPred, refTarget, uiWidth * sizeof(Pel));
        refTarget += picStride;
        piPred += uiStride;
      }
    }
#if !JVET_AH0200_INTRA_TMP_BV_REORDER
    else if (tmpSubPelDir < TmpSubPelDirType::ABOVE_LEFT_POS)
    {
      const TFilterCoeff *p = f0;
      if (tmpSubPelDir == TmpSubPelDirType::LEFT_POS || tmpSubPelDir == TmpSubPelDirType::ABOVE_POS)
      {
        p = (tmpIsSubPel == 1) ? f0 : ((tmpIsSubPel == 2) ? f2 : f1);
      }
      else
      {
        p = (tmpIsSubPel == 1) ? f0 : ((tmpIsSubPel == 2) ? f1 : f2);
      }

      if (tmpSubPelDir == TmpSubPelDirType::LEFT_POS) // left
      {
        m_if.m_filterHor[InterpolationFilter::tapToIdx(NTAPS_CHROMA, false)][1][true](clpRng, dst - 1, dstStride, piPred, uiStride, uiWidth, uiHeight, p);
      }
      else if (tmpSubPelDir == TmpSubPelDirType::RIGHT_POS) // right
      {
        m_if.m_filterHor[InterpolationFilter::tapToIdx(NTAPS_CHROMA, false)][1][true](clpRng, dst, dstStride, piPred, uiStride, uiWidth, uiHeight, p);
      }
      else if (tmpSubPelDir == TmpSubPelDirType::ABOVE_POS) // top
      {
        m_if.m_filterVer[InterpolationFilter::tapToIdx(NTAPS_CHROMA, false)][true][true](clpRng, dst - dstStride, dstStride, piPred, uiStride, uiWidth, uiHeight, p);
      }
      else // bottom
      {
        m_if.m_filterVer[InterpolationFilter::tapToIdx(NTAPS_CHROMA, false)][true][true](clpRng, dst, dstStride, piPred, uiStride, uiWidth, uiHeight, p);
      }
    }
    else
    {
      PelBuf tmpBuffer = m_tempBuffer[1].getBuf(localUnitArea.Y());
      ptrdiff_t    tmpStride = tmpBuffer.stride;
      Pel *  tmp0      = tmpBuffer.buf + TMP_SUBPEL_PAD_NUM + TMP_SUBPEL_PAD_NUM * tmpStride;
      Pel *  tmp       = tmp0 - TMP_SUBPEL_PAD_NUM * tmpStride;
      dst              = dst0 - TMP_SUBPEL_PAD_NUM * dstStride;

      const TFilterCoeff *p = f0;
      // hor
      if (tmpSubPelDir == TmpSubPelDirType::ABOVE_LEFT_POS || tmpSubPelDir == TmpSubPelDirType::LEFT_BOTTOM_POS) // left
      {
        p = (tmpIsSubPel == 1) ? f0 : ((tmpIsSubPel == 2) ? f2 : f1);
        m_if.m_filterHor[InterpolationFilter::tapToIdx(NTAPS_CHROMA, false)][1][true](clpRng, dst - 1, dstStride, tmp, tmpStride, uiWidth, uiHeight + 2 * TMP_SUBPEL_PAD_NUM, p);
      }
      else // right
      {
        p = (tmpIsSubPel == 1) ? f0 : ((tmpIsSubPel == 2) ? f1 : f2);
        m_if.m_filterHor[InterpolationFilter::tapToIdx(NTAPS_CHROMA, false)][1][true](clpRng, dst, dstStride, tmp, tmpStride, uiWidth, uiHeight + 2 * TMP_SUBPEL_PAD_NUM, p);
      }

      // ver
      tmp = tmp0;
      if (tmpSubPelDir == TmpSubPelDirType::ABOVE_LEFT_POS || tmpSubPelDir == TmpSubPelDirType::ABOVE_RIGHT_POS) // top
      {
        p = (tmpIsSubPel == 1) ? f0 : ((tmpIsSubPel == 2) ? f2 : f1);
        m_if.m_filterVer[InterpolationFilter::tapToIdx(NTAPS_CHROMA, false)][true][true](clpRng, tmp - tmpStride, tmpStride, piPred, uiStride, uiWidth, uiHeight, p);
      }
      else // bottom
      {
        p = (tmpIsSubPel == 1) ? f0 : ((tmpIsSubPel == 2) ? f1 : f2);
        m_if.m_filterVer[InterpolationFilter::tapToIdx(NTAPS_CHROMA, false)][true][true](clpRng, tmp, tmpStride, piPred, uiStride, uiWidth, uiHeight, p);
      }
    }
#endif
    if (tmpIsSubPel != 0)   
    {
      int absDistance = (tmpIsSubPel == 1) ? 8 : (tmpIsSubPel == 2) ? 4 : 12;
      int xDistance = 0, yDistance = 0;
      if ((tmpSubPelIdx == to_underlying(TmpSubPelDirType::LEFT_POS)) || (tmpSubPelIdx == to_underlying(TmpSubPelDirType::ABOVE_LEFT_POS)) || (tmpSubPelIdx == to_underlying(TmpSubPelDirType::LEFT_BOTTOM_POS)))
      {
        xDistance = -absDistance;
      }
      if ((tmpSubPelIdx == to_underlying(TmpSubPelDirType::RIGHT_POS)) || (tmpSubPelIdx == to_underlying(TmpSubPelDirType::ABOVE_RIGHT_POS)) || (tmpSubPelIdx == to_underlying(TmpSubPelDirType::RIGHT_BOTTOM_POS)))
      {
        xDistance = absDistance;
      }
      if ((tmpSubPelIdx == to_underlying(TmpSubPelDirType::ABOVE_POS)) || (tmpSubPelIdx == to_underlying(TmpSubPelDirType::ABOVE_LEFT_POS)) || (tmpSubPelIdx == to_underlying(TmpSubPelDirType::ABOVE_RIGHT_POS)))
      {
        yDistance = -absDistance;
      }
      if ((tmpSubPelIdx == to_underlying(TmpSubPelDirType::BOTTOM_POS)) || (tmpSubPelIdx == to_underlying(TmpSubPelDirType::LEFT_BOTTOM_POS)) || (tmpSubPelIdx == to_underlying(TmpSubPelDirType::RIGHT_BOTTOM_POS)))
      {
        yDistance = absDistance;
      }
      const int iHor = (pX << MV_FRACTIONAL_BITS_INTERNAL) + xDistance;
      const int iVer = (pY << MV_FRACTIONAL_BITS_INTERNAL) + yDistance;
      pu.mv[0].set(iHor, iVer);

      pu.bv.set(pX, pY);
#if JVET_AH0200_INTRA_TMP_BV_REORDER
      PelUnitBuf tempPUBuf(pu.chromaFormat, PelBuf(piPred, uiStride, uiWidth, uiHeight));
      m_pcInterPred->getPredIBCBlk(pu, COMPONENT_Y, cu->cs->picture, pu.mv[0], tempPUBuf, false, true);
#endif
    }
  }
#else
  int pX = pu.cu->tmpXdisp;
  int pY = pu.cu->tmpYdisp;
  Pel *        ref;
  int          iOffsetY, iOffsetX;
  Pel *        refTarget;
  CompArea area = pu.Y();
  int uiHeight = area.height;
  int uiWidth = area.width;
  ref = pu.cu->cs->picture->getRecoBuf(area).buf;
  int picStride = pu.cu->cs->picture->getRecoBuf(area).stride;
  iOffsetY  = pY;
  iOffsetX  = pX;
  refTarget = ref + iOffsetY * picStride + iOffsetX;
  for (unsigned int uiY = 0; uiY < uiHeight; uiY++)
  {
    for (unsigned int uiX = 0; uiX < uiWidth; uiX++)
    {
      piPred[uiX] = refTarget[uiX];
    }
    refTarget += picStride;
    piPred += uiStride;
  }
#endif

  pu.interDir               = 1;
  pu.refIdx[REF_PIC_LIST_0] = IBC_REF_IDX;
  if ((cu->tmpIsSubPel == 0) || (cu->tmpIsSubPel == -1))
  {
    pu.mv[0].set(pX << MV_FRACTIONAL_BITS_INTERNAL, pY << MV_FRACTIONAL_BITS_INTERNAL);
    pu.bv.set(pX, pY);
  }
#endif

#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST && !INTRA_OBMC
#if JVET_AD0086_ENHANCED_INTRA_TMP
  if (bDeriveDimdMode)
  {
#endif
    PelBuf predBuf(pPred, uiStride, uiWidth, uiHeight);
    pu.cu->intraTmpDimdMode = deriveIpmForTransform(*pu.cu, predBuf
#if JVET_AK0217_INTRA_MTSS || JVET_AI0050_INTER_MTSS
      , pu.cu->dimdDerivedIntraDir2nd
#endif
    );
#if JVET_AD0086_ENHANCED_INTRA_TMP
  }
#endif
#endif

  return bSucceedFlag;
}

#if JVET_AH0200_INTRA_TMP_BV_REORDER
void IntraPrediction::xPadForFracSearchInterpolation(CodingUnit *cu, RefTemplateType tempType)
{
  CodingStructure &cs = *cu->cs;
  int              extW = (tempType != RefTemplateType::ABOVE_TEMPLATE) ? TMP_TEMPLATE_SIZE : 0;
  int              extH = (tempType != RefTemplateType::LEFT_TEMPLATE) ? TMP_TEMPLATE_SIZE : 0;

  if (tempType == RefTemplateType::NO_TEMPLATE)
  {
    CHECK(1, "tempType == NO_TEMPLATE");
  }

  Position pos = cu->Y().offset(m_tmpXdisp[cu->tmpIdx] - extW, m_tmpYdisp[cu->tmpIdx] - extH);
  if (cu->tmpLicFlag)
  {
    pos = cu->Y().offset(m_tmpXdispUseMR[cu->tmpIdx] - extW, m_tmpYdispUseMR[cu->tmpIdx] - extH);
  }
  CHECK(pos.x < 0, "pos.x < 0");
  CHECK(pos.y < 0, "pos.y < 0");
  int            extUiWidth = cu->lwidth() + extW;

  int            extUiHeight = cu->lheight() + extH;
  const UnitArea localUnitArea(cu->firstPU->chromaFormat,
    Area(0, 0, extUiWidth + 2 * TMP_SUBPEL_PAD_NUM, extUiHeight + 2 * TMP_SUBPEL_PAD_NUM));
  PelBuf         dstBuffer = m_tempBuffer[0].getBuf(localUnitArea.Y());
  ptrdiff_t            dstStride = dstBuffer.stride;
  Pel *          dst0 = dstBuffer.buf + TMP_SUBPEL_PAD_NUM + TMP_SUBPEL_PAD_NUM * dstStride;
  Pel *          dst = dst0;

  ptrdiff_t  srcStride = cu->cs->picture->getRecoBuf(cu->firstPU->Y()).stride;
  Pel *src0 =
    cu->cs->picture->getRecoBuf(cu->firstPU->Y()).buf + m_tmpXdisp[cu->tmpIdx] - extW + (m_tmpYdisp[cu->tmpIdx] - extH) * srcStride;
  if (cu->tmpLicFlag)
  {
    src0 = cu->cs->picture->getRecoBuf(cu->firstPU->Y()).buf + m_tmpXdispUseMR[cu->tmpIdx] - extW + (m_tmpYdispUseMR[cu->tmpIdx] - extH) * srcStride;
  }
  Pel *src = src0;

  Pel * curDst = dstBuffer.buf;
  Pel * curSrc = src - TMP_SUBPEL_PAD_NUM - TMP_SUBPEL_PAD_NUM * srcStride;
  int copyWidth = ((extUiWidth + 3) >> 2) << 2;
  CHECK(extUiWidth != copyWidth, "extUiWidth != copyWidth");
  copyWidth += TMP_SUBPEL_PAD_NUM + TMP_SUBPEL_PAD_NUM;
  int copyHeight = TMP_TEMPLATE_SIZE + TMP_SUBPEL_PAD_NUM + TMP_SUBPEL_PAD_NUM;
  if (tempType != RefTemplateType::LEFT_TEMPLATE)
  {
    m_if.m_filterCopy[true][true](cu->cs->slice->clpRng(COMPONENT_Y), curSrc, srcStride, curDst, dstStride, copyWidth, copyHeight, false);
    if (tempType == RefTemplateType::L_SHAPE_TEMPLATE)
    {
      curSrc = src - TMP_SUBPEL_PAD_NUM + (TMP_TEMPLATE_SIZE + TMP_SUBPEL_PAD_NUM) * srcStride;
      curDst = dstBuffer.buf + (TMP_TEMPLATE_SIZE + TMP_SUBPEL_PAD_NUM + TMP_SUBPEL_PAD_NUM) * dstStride;
      copyWidth = TMP_TEMPLATE_SIZE + TMP_SUBPEL_PAD_NUM + TMP_SUBPEL_PAD_NUM;
      copyHeight = cu->lheight();
      m_if.m_filterCopy[true][true](cu->cs->slice->clpRng(COMPONENT_Y), curSrc, srcStride, curDst, dstStride, copyWidth, copyHeight, false);
    }
  }
  else
  {
    copyWidth = TMP_TEMPLATE_SIZE + TMP_SUBPEL_PAD_NUM + TMP_SUBPEL_PAD_NUM;
    copyHeight = extUiHeight + TMP_SUBPEL_PAD_NUM + TMP_SUBPEL_PAD_NUM;
    m_if.m_filterCopy[true][true](cu->cs->slice->clpRng(COMPONENT_Y), curSrc, srcStride, curDst, dstStride, copyWidth, copyHeight, false);
  }

  int paddingWidth = extUiWidth;
  if (tempType == RefTemplateType::LEFT_TEMPLATE)
  {
    paddingWidth = TMP_TEMPLATE_SIZE + TMP_SUBPEL_PAD_NUM;
  }
  for (int j = -1; j >= -TMP_SUBPEL_PAD_NUM; j--)
  {
    if (!cs.isDecomp(pos.offset(0, j), ChannelType::LUMA))
    {
      curDst = dst + j * dstStride;
      curSrc = dst + (j + 1) * dstStride;
      memcpy(curDst, curSrc, paddingWidth * sizeof(Pel));
    }
  }

  if (tempType != RefTemplateType::ABOVE_TEMPLATE)
  {
    paddingWidth = TMP_TEMPLATE_SIZE + TMP_SUBPEL_PAD_NUM;
    for (int j = extUiHeight; j < extUiHeight + TMP_SUBPEL_PAD_NUM; j++)
    {
      for (int i = 0; i < paddingWidth; i++)
      {
        if (!cs.isDecomp(pos.offset(i, j), ChannelType::LUMA))
        {
          curDst = dst + j * dstStride + i;
          curSrc = dst + (j - 1) * dstStride + i;
          memcpy(curDst, curSrc, (paddingWidth - i) * sizeof(Pel));
          break;
        }
      }
    }
  }

  int paddingHeight = extUiHeight;
  if (tempType == RefTemplateType::ABOVE_TEMPLATE)
  {
    paddingHeight = TMP_TEMPLATE_SIZE + TMP_SUBPEL_PAD_NUM;
  }
  for (int i = -1; i >= -TMP_SUBPEL_PAD_NUM; i--)
  {
    curDst = dst - dstStride;
    if (!cs.isDecomp(pos.offset(i, 0), ChannelType::LUMA))
    {
      for (int j = 0; j < paddingHeight; j++)
      {
        curDst += dstStride;
        for (int idx = i; idx >= -TMP_SUBPEL_PAD_NUM; idx--)
        {
          curDst[idx] = curDst[idx + 1];
        }
      }
      break;
    }
  }

  curDst = dst - (TMP_SUBPEL_PAD_NUM + 1) * dstStride;
  if (tempType == RefTemplateType::ABOVE_TEMPLATE)
  {
    paddingHeight = -TMP_SUBPEL_PAD_NUM;
  }
  for (int j = -TMP_SUBPEL_PAD_NUM; j < paddingHeight + TMP_SUBPEL_PAD_NUM; j++)
  {
    curDst += dstStride;
    for (int i = -1; i >= -TMP_SUBPEL_PAD_NUM; i--)
    {
      if (j > -1 && j < extUiHeight)
      {
        break;
      }

      if (!cs.isDecomp(pos.offset(i, j), ChannelType::LUMA))
      {
        for (int idx = i; idx >= -TMP_SUBPEL_PAD_NUM; idx--)
        {
          curDst[idx] = curDst[idx + 1];
        }
        break;
      }
    }
  }
  if (tempType != RefTemplateType::LEFT_TEMPLATE)
  {
    curDst = dst - (TMP_SUBPEL_PAD_NUM + 1) * dstStride;
    for (int j = -TMP_SUBPEL_PAD_NUM; j < TMP_TEMPLATE_SIZE + TMP_SUBPEL_PAD_NUM; j++)
    {
      curDst += dstStride;
      for (int i = extUiWidth; i < extUiWidth + TMP_SUBPEL_PAD_NUM; i++)
      {
        if (!cs.isDecomp(pos.offset(i, j), ChannelType::LUMA))
        {
          for (int idx = i; idx < extUiWidth + TMP_SUBPEL_PAD_NUM; idx++)
          {
            curDst[idx] = curDst[idx - 1];
          }
          break;
        }
      }
    }
  }
}

void IntraPrediction::xTmpFracSearchIF(PredictionUnit& pu, Pel* padbf0, ptrdiff_t padStride, Pel* preTmpbf0, ptrdiff_t predTempStride,
  Pel* tmp0, ptrdiff_t tmpStride, int extUiWidth, int extUiHeight, int fracPrec, int fracDir)
{
  CodingUnit *cu = pu.cu;
  const ClpRng & clpRng(cu->cs->slice->clpRng(COMPONENT_Y));
  const TFilterCoeff *const f0 = InterpolationFilter::getExtIntraCubicFilter(32);
  const TFilterCoeff *const f1 = InterpolationFilter::getExtIntraCubicFilter(16);
  const TFilterCoeff *const f2 = InterpolationFilter::getExtIntraCubicFilter(48);
  const TFilterCoeff *p = f0;
  Pel *padBf = padbf0;
  Pel *preTmpbf = preTmpbf0;
  Pel *tmp = tmp0;

  if (fracPrec == 0)
  {
    for (unsigned int uiY = 0; uiY < extUiHeight; uiY++)
    {
      memcpy(preTmpbf, padBf, extUiWidth * sizeof(Pel));
      padBf += padStride;
      preTmpbf += predTempStride;
    }
  }
  else if (fracDir < to_underlying(TmpSubPelDirType::ABOVE_LEFT_POS))
  {
    if (fracDir == to_underlying(TmpSubPelDirType::LEFT_POS) || fracDir == to_underlying(TmpSubPelDirType::ABOVE_POS))
    {
      p = (fracPrec == 1) ? f0 : ((fracPrec == 2) ? f2 : f1);
    }
    else
    {
      p = (fracPrec == 1) ? f0 : ((fracPrec == 2) ? f1 : f2);
    }

    if (fracDir == to_underlying(TmpSubPelDirType::LEFT_POS)) // left
    {
      m_if.m_filterHor[InterpolationFilter::tapToIdx(NTAPS_CHROMA, false)][1][true](clpRng, padBf - 1, padStride, preTmpbf, predTempStride, extUiWidth, extUiHeight, p);
    }
    else if (fracDir == to_underlying(TmpSubPelDirType::RIGHT_POS)) // right
    {
      m_if.m_filterHor[InterpolationFilter::tapToIdx(NTAPS_CHROMA, false)][1][true](clpRng, padBf, padStride, preTmpbf, predTempStride, extUiWidth, extUiHeight, p);
    }
    else if (fracDir == to_underlying(TmpSubPelDirType::ABOVE_POS)) // top
    {
      m_if.m_filterVer[InterpolationFilter::tapToIdx(NTAPS_CHROMA, false)][true][true](clpRng, padBf - padStride, padStride, preTmpbf, predTempStride, extUiWidth, extUiHeight, p);
    }
    else // bottom
    {
      m_if.m_filterVer[InterpolationFilter::tapToIdx(NTAPS_CHROMA, false)][true][true](clpRng, padBf, padStride, preTmpbf, predTempStride, extUiWidth, extUiHeight, p);
    }
  }
  else
  {
    tmp = tmp0 - TMP_SUBPEL_PAD_NUM * tmpStride;
    padBf = padbf0 - TMP_SUBPEL_PAD_NUM * padStride;
    // hor
    if (fracDir == to_underlying(TmpSubPelDirType::ABOVE_LEFT_POS) || fracDir == to_underlying(TmpSubPelDirType::LEFT_BOTTOM_POS)) // left
    {
      p = (fracPrec == 1) ? f0 : ((fracPrec == 2) ? f2 : f1);
      m_if.m_filterHor[InterpolationFilter::tapToIdx(NTAPS_CHROMA, false)][1][true](clpRng, padBf - 1, padStride, tmp, tmpStride, extUiWidth, extUiHeight + 2 * TMP_SUBPEL_PAD_NUM, p);
    }
    else // right
    {
      p = (fracPrec == 1) ? f0 : ((fracPrec == 2) ? f1 : f2);
      m_if.m_filterHor[InterpolationFilter::tapToIdx(NTAPS_CHROMA, false)][1][true](clpRng, padBf, padStride, tmp, tmpStride, extUiWidth, extUiHeight + 2 * TMP_SUBPEL_PAD_NUM, p);
    }

    // ver
    tmp = tmp0;
    if (fracDir == to_underlying(TmpSubPelDirType::ABOVE_LEFT_POS) || fracDir == to_underlying(TmpSubPelDirType::ABOVE_RIGHT_POS)) // top
    {
      p = (fracPrec == 1) ? f0 : ((fracPrec == 2) ? f2 : f1);
      m_if.m_filterVer[InterpolationFilter::tapToIdx(NTAPS_CHROMA, false)][true][true](clpRng, tmp - tmpStride, tmpStride, preTmpbf, predTempStride, extUiWidth, extUiHeight, p);
    }
    else // bottom
    {
      p = (fracPrec == 1) ? f0 : ((fracPrec == 2) ? f1 : f2);
      m_if.m_filterVer[InterpolationFilter::tapToIdx(NTAPS_CHROMA, false)][true][true](clpRng, tmp, tmpStride, preTmpbf, predTempStride, extUiWidth, extUiHeight, p);
    }
  }
}

TempLibFracFast::TempLibFracFast()
{
}

TempLibFracFast::~TempLibFracFast()
{
}

#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
void IntraPrediction::searchFracCandidate(CodingUnit* pcCU, Pel* tarPatch, RefTemplateType tempType)
#else
void IntraPrediction::searchFracCandidate(CodingUnit* pcCU, Pel** tarPatch, RefTemplateType tempType)
#endif
{
  const int tmpIdx = pcCU->tmpIdx;
  m_mtmpFracCandList[tmpIdx].clear();
  m_mtmpFracCostList[tmpIdx].clear();
  int      fracmtmpNum[3] = { TMP_BV_REORDER_MAX, TMP_BV_REORDER_MAX, TMP_BV_REORDER_MAX };
  int         diff[3] = { MAX_INT, MAX_INT, MAX_INT };
  int         pDiff[3] = { MAX_INT, MAX_INT, MAX_INT };
  int         extW = (tempType != RefTemplateType::ABOVE_TEMPLATE) ? TMP_TEMPLATE_SIZE : 0;
  int         extH = (tempType != RefTemplateType::LEFT_TEMPLATE) ? TMP_TEMPLATE_SIZE : 0;
  int         extUiWidth = pcCU->lwidth() + extW;
  int         extUiHeight = pcCU->lheight() + extH;

  const UnitArea localUnitArea(pcCU->firstPU->chromaFormat,
    Area(0, 0, extUiWidth + 2 * TMP_SUBPEL_PAD_NUM, extUiHeight + 2 * TMP_SUBPEL_PAD_NUM));

  PelBuf         padBuffer = m_tempBuffer[0].getBuf(localUnitArea.Y());
  ptrdiff_t      padStride = padBuffer.stride;
  Pel *          padbf0 = padBuffer.buf + TMP_SUBPEL_PAD_NUM + TMP_SUBPEL_PAD_NUM * padStride;

  PelBuf         predTempBuffer = m_tempBuffer[2].getBuf(localUnitArea.Y());
  ptrdiff_t      predTempStride = predTempBuffer.stride;
  Pel *          preTmpbf0 = predTempBuffer.buf + TMP_SUBPEL_PAD_NUM + TMP_SUBPEL_PAD_NUM * predTempStride;
  Pel *          refCurr = preTmpbf0 + extW + extH * predTempStride;

  PelBuf tmpBuffer = m_tempBuffer[1].getBuf(localUnitArea.Y());
  ptrdiff_t    tmpStride = tmpBuffer.stride;
  Pel *  tmp0 = tmpBuffer.buf + TMP_SUBPEL_PAD_NUM + TMP_SUBPEL_PAD_NUM * tmpStride;

  Pel* padbfPart1 = padbf0;
  Pel* padbfPart2 = padbf0 + TMP_TEMPLATE_SIZE * padStride;
  Pel* preTmpbfPart1 = preTmpbf0;
  Pel* preTmpbfPart2 = preTmpbf0 + TMP_TEMPLATE_SIZE * predTempStride;
  Pel* tmpbfPart1 = tmp0;
  Pel* tmpbfPart2 = tmp0 + TMP_TEMPLATE_SIZE * tmpStride;;
  int  tmpPart1IFWidth = extUiWidth;
  int  tmpPart1IFHeight = TMP_TEMPLATE_SIZE;
  int  tmpPart2IFWidth = TMP_TEMPLATE_SIZE;
  int  tmpPart2IFHeight = pcCU->lheight();
  if (tempType == RefTemplateType::LEFT_TEMPLATE)
  {
    tmpPart1IFWidth = TMP_TEMPLATE_SIZE;
    tmpPart1IFHeight = pcCU->lheight();
  }

  xPadForFracSearchInterpolation(pcCU, tempType);
  pDiff[0] = MAX_INT;

  xTmpFracSearchIF(*pcCU->firstPU, padbfPart1, padStride, preTmpbfPart1, predTempStride, tmpbfPart1, tmpStride, tmpPart1IFWidth, tmpPart1IFHeight, 0, -1);
  if (tempType == RefTemplateType::L_SHAPE_TEMPLATE)
  {
    xTmpFracSearchIF(*pcCU->firstPU, padbfPart2, padStride, preTmpbfPart2, predTempStride, tmpbfPart2, tmpStride, tmpPart2IFWidth, tmpPart2IFHeight, 0, -1);
  }

  if (pcCU->tmpLicFlag)
  {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
    m_calcTemplateDiff(refCurr, predTempStride, tarPatch, m_uiPicStride, pcCU->lwidth() + TMP_TEMPLATE_SIZE, pcCU->lheight() + TMP_TEMPLATE_SIZE, diff, pDiff, tempType, 0, true
#else
    m_calcTemplateDiff(refCurr, predTempStride, tarPatch, pcCU->lwidth() + TMP_TEMPLATE_SIZE, pcCU->lheight() + TMP_TEMPLATE_SIZE, diff, pDiff, tempType, 0, true
#endif
      , m_log2SizeTop
      , m_log2SizeLeft
      , m_sizeTopLeft
      , m_topMeanTar
      , m_leftMeanTar);
  }
  else
  {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
    m_calcTemplateDiff(refCurr, predTempStride, tarPatch, m_uiPicStride, pcCU->lwidth() + TMP_TEMPLATE_SIZE, pcCU->lheight() + TMP_TEMPLATE_SIZE, diff, pDiff, tempType, 0, false, 0, 0, 0, 0, 0);
#else
    m_calcTemplateDiff(refCurr, predTempStride, tarPatch, pcCU->lwidth() + TMP_TEMPLATE_SIZE, pcCU->lheight() + TMP_TEMPLATE_SIZE, diff, pDiff, tempType, 0, false, 0, 0, 0, 0, 0);
#endif
  }

  diff[0] = (int)(diff[0] * TMP_INT_BV_COST_SCALE);
  updateCandListTmp(TempLibFracFast(0, 0), diff[0], m_mtmpFracCandList[tmpIdx], m_mtmpFracCostList[tmpIdx], fracmtmpNum[0]);


  if (m_mtmpFracCandList[tmpIdx].size() >= fracmtmpNum[0])
  {
    pDiff[0] = std::min((int)m_mtmpFracCostList[tmpIdx][fracmtmpNum[0] - 1], pDiff[0]);
  }

  for (int fracPrec = 1; fracPrec < 3; fracPrec++)
  {
    for (int fracDir = 0; fracDir < 8; fracDir++)
    {
      if (!fracPrec && fracDir > 0)
      {
        break;
      }

      xTmpFracSearchIF(*pcCU->firstPU, padbfPart1, padStride, preTmpbfPart1, predTempStride, tmpbfPart1, tmpStride, tmpPart1IFWidth, tmpPart1IFHeight, fracPrec, fracDir);
      if (tempType == RefTemplateType::L_SHAPE_TEMPLATE)
      {
        xTmpFracSearchIF(*pcCU->firstPU, padbfPart2, padStride, preTmpbfPart2, predTempStride, tmpbfPart2, tmpStride, tmpPart2IFWidth, tmpPart2IFHeight, fracPrec, fracDir);
      }
      if (pcCU->tmpLicFlag)
      {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        m_calcTemplateDiff(refCurr, predTempStride, tarPatch, m_uiPicStride, pcCU->lwidth() + TMP_TEMPLATE_SIZE, pcCU->lheight() + TMP_TEMPLATE_SIZE, diff, pDiff, tempType, 0, true
#else
        m_calcTemplateDiff(refCurr, predTempStride, tarPatch, pcCU->lwidth() + TMP_TEMPLATE_SIZE, pcCU->lheight() + TMP_TEMPLATE_SIZE, diff, pDiff, tempType, 0, true
#endif
          , m_log2SizeTop
          , m_log2SizeLeft
          , m_sizeTopLeft
          , m_topMeanTar
          , m_leftMeanTar);
      }
      else
      {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        m_calcTemplateDiff(refCurr, predTempStride, tarPatch, m_uiPicStride, pcCU->lwidth() + TMP_TEMPLATE_SIZE, pcCU->lheight() + TMP_TEMPLATE_SIZE, diff, pDiff, tempType, 0, false, 0, 0, 0, 0, 0);
#else
        m_calcTemplateDiff(refCurr, predTempStride, tarPatch, pcCU->lwidth() + TMP_TEMPLATE_SIZE, pcCU->lheight() + TMP_TEMPLATE_SIZE, diff, pDiff, tempType, 0, false, 0, 0, 0, 0, 0);
#endif
      }

      if (diff[0] < pDiff[0])
      {
        updateCandListTmp(TempLibFracFast(fracPrec, fracDir), diff[0],
          m_mtmpFracCandList[tmpIdx], m_mtmpFracCostList[tmpIdx], fracmtmpNum[0]);
        if (m_mtmpFracCandList[tmpIdx].size() >= fracmtmpNum[0])
        {
          pDiff[0] = std::min((int)m_mtmpFracCostList[tmpIdx][fracmtmpNum[0] - 1], pDiff[0]);
        }
      }
    }
  }
  if (!pcCU->cs->pcv->isEncoder && pcCU->tmpFracIdx >= 0)
  {
    pcCU->tmpIsSubPel = m_mtmpFracCandList[pcCU->tmpIdx][pcCU->tmpFracIdx].m_subpel;
    pcCU->tmpSubPelIdx = m_mtmpFracCandList[pcCU->tmpIdx][pcCU->tmpFracIdx].m_fracDir;
  }
}

void IntraPrediction::setInterPrediction(InterPrediction* inter)
{
  m_pcInterPred = inter;
}
#endif
#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST 
bool IntraPrediction::generateTmDcPrediction(Pel* piPred, ptrdiff_t uiStride, unsigned int uiBlkWidth, unsigned int uiBlkHeight, int DC_Val, CodingUnit* cu)
#else
bool IntraPrediction::generateTmDcPrediction( Pel* piPred, ptrdiff_t uiStride, unsigned int uiBlkWidth, unsigned int uiBlkHeight, int DC_Val )
#endif
{
#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST && !INTRA_OBMC
  Pel* pPred = piPred;
#endif
  bool bSucceedFlag = true;
  {
    for( unsigned int uiY = 0; uiY < uiBlkHeight; uiY++ )
    {
      for( unsigned int uiX = 0; uiX < uiBlkWidth; uiX++ )
      {
        piPred[uiX] = DC_Val;
      }
      piPred += uiStride;
    }
  }
#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST && !INTRA_OBMC
  PelBuf predBuf(pPred, uiStride, uiBlkWidth, uiBlkHeight);
  cu->intraTmpDimdMode = deriveIpmForTransform(*cu, predBuf
#if JVET_AK0217_INTRA_MTSS || JVET_AI0050_INTER_MTSS
    , cu->dimdDerivedIntraDir2nd
#endif
  );
#endif
  return bSucceedFlag;
}
#if INTRA_OBMC
void IntraPrediction::setIntraTmpBvInfo(PredictionUnit& pu)
{
  RefTemplateType tempType = getRefTemplateType(*(pu.cu), pu.cu->blocks[COMPONENT_Y]);
  if (tempType != RefTemplateType::NO_TEMPLATE)
  {
    pu.interDir = 1;              // use list 0 for IBC mode
    pu.refIdx[REF_PIC_LIST_0] = IBC_REF_IDX;   // last idx in the list
    CodingUnit *cu = pu.cu;
    int         pX, pY;
    if (pu.cu->tmpLicFlag)
    {
      int tmpIdx = cu->tmpFusionFlag ? m_tmpFusionInfoUseMR[cu->tmpIdx].tmpFusionIdx : cu->tmpIdx;
      pX = m_tmpXdispUseMR[tmpIdx];
      pY = m_tmpYdispUseMR[tmpIdx];
    }
    else
    {
      int tmpIdx = cu->tmpFusionFlag ? m_tmpFusionInfo[cu->tmpIdx].tmpFusionIdx : cu->tmpIdx;
      pX = m_tmpXdisp[tmpIdx];
      pY = m_tmpYdisp[tmpIdx];
    }
    int tmpIsSubPel = cu->tmpIsSubPel;
    int tmpSubPelIdx = cu->tmpSubPelIdx;
    if (tmpIsSubPel != 0)
    {
      int absDistance = (tmpIsSubPel == 1) ? 8 : (tmpIsSubPel == 2) ? 4 : 12;
      int xDistance = 0, yDistance = 0;
      if ((tmpSubPelIdx == to_underlying(TmpSubPelDirType::LEFT_POS)) || (tmpSubPelIdx == to_underlying(TmpSubPelDirType::ABOVE_LEFT_POS)) || (tmpSubPelIdx == to_underlying(TmpSubPelDirType::LEFT_BOTTOM_POS)))
      {
        xDistance = -absDistance;
      }
      if ((tmpSubPelIdx == to_underlying(TmpSubPelDirType::RIGHT_POS)) || (tmpSubPelIdx == to_underlying(TmpSubPelDirType::ABOVE_RIGHT_POS)) || (tmpSubPelIdx == to_underlying(TmpSubPelDirType::RIGHT_BOTTOM_POS)))
      {
        xDistance = absDistance;
      }
      if ((tmpSubPelIdx == to_underlying(TmpSubPelDirType::ABOVE_POS)) || (tmpSubPelIdx == to_underlying(TmpSubPelDirType::ABOVE_LEFT_POS)) || (tmpSubPelIdx == to_underlying(TmpSubPelDirType::ABOVE_RIGHT_POS)))
      {
        yDistance = -absDistance;
      }
      if ((tmpSubPelIdx == to_underlying(TmpSubPelDirType::BOTTOM_POS)) || (tmpSubPelIdx == to_underlying(TmpSubPelDirType::LEFT_BOTTOM_POS)) || (tmpSubPelIdx == to_underlying(TmpSubPelDirType::RIGHT_BOTTOM_POS)))
      {
        yDistance = absDistance;
      }
      const int iHor = (pX << MV_FRACTIONAL_BITS_INTERNAL) + xDistance;
      const int iVer = (pY << MV_FRACTIONAL_BITS_INTERNAL) + yDistance;
      pu.mv[0].set(iHor, iVer);
    }
    else
    {
      pu.mv->set(pX << MV_FRACTIONAL_BITS_INTERNAL, pY << MV_FRACTIONAL_BITS_INTERNAL);
    }
    pu.bv.set(pX, pY);
  }
  else
  {
    pu.interDir = 1;             // use list 0 for IBC mode
    pu.refIdx[REF_PIC_LIST_0] = IBC_REF_IDX;   // last idx in the list
    pu.mv->set(0, 0);
    pu.bv.set(0, 0);
  }
}
#endif
#if JVET_AG0136_INTRA_TMP_LIC 
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
void IntraPrediction::calcTargetMean(Pel* tarPatch, ptrdiff_t tarStride, const unsigned int uiPatchWidth, const unsigned int uiPatchHeight, const RefTemplateType tempType, const int requiredTemplate, const int log2SizeTop, const int log2SizeLeft, const int sizeTopLeft, int& topTargetMean, int& leftTargetMean)
#else
void IntraPrediction::calcTargetMean(Pel** tarPatch, const unsigned int uiPatchWidth, const unsigned int uiPatchHeight, const RefTemplateType tempType, const int requiredTemplate, const int log2SizeTop, const int log2SizeLeft, const int sizeTopLeft, int& topTargetMean, int& leftTargetMean)
#endif
{
  topTargetMean = 0;
  leftTargetMean = 0;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  const Pel* tarPatchRow = tarPatch;
#else
  const Pel* tarPatchRow = nullptr;
#endif
  if (tempType == RefTemplateType::L_SHAPE_TEMPLATE)
  {
    if (requiredTemplate == 3 || requiredTemplate == 0 || requiredTemplate == 1)
    {
      for (int iY = 0; iY < TMP_TEMPLATE_SIZE; iY++)
      {
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        tarPatchRow = tarPatch[iY];
#endif
        for (int iX = TMP_TEMPLATE_SIZE; iX < uiPatchWidth; iX++)
        {
          topTargetMean += tarPatchRow[iX];
        }
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        tarPatchRow += tarStride;
#endif
      }
      topTargetMean >>= log2SizeTop;
    }
    if (requiredTemplate == 3 || requiredTemplate == 0 || requiredTemplate == 2)
    {
      for (int iY = TMP_TEMPLATE_SIZE; iY < uiPatchHeight; iY++)
      {
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        tarPatchRow = tarPatch[iY];
#endif
        for (int iX = 0; iX < TMP_TEMPLATE_SIZE; iX++)
        {
          leftTargetMean += tarPatchRow[iX];
        }
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        tarPatchRow += tarStride;
#endif
      }
      leftTargetMean >>= log2SizeLeft;
    }
  }
  else if (tempType == RefTemplateType::ABOVE_TEMPLATE)
  {
    for (int iY = 0; iY < TMP_TEMPLATE_SIZE; iY++)
    {
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      tarPatchRow = tarPatch[iY];
#endif
      for (int iX = 0; iX < uiPatchWidth - TMP_TEMPLATE_SIZE; iX++)
      {
        topTargetMean += tarPatchRow[iX];
      }
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      tarPatchRow += tarStride;
#endif
    }
    topTargetMean >>= log2SizeTop;
  }
  else if (tempType == RefTemplateType::LEFT_TEMPLATE)
  {
    for (int iY = TMP_TEMPLATE_SIZE; iY < uiPatchHeight; iY++)
    {
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      tarPatchRow = tarPatch[iY];
#endif
      for (int iX = 0; iX < TMP_TEMPLATE_SIZE; iX++)
      {
        leftTargetMean += tarPatchRow[iX];
      }
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      tarPatchRow += tarStride;
#endif
    }
    leftTargetMean >>= log2SizeLeft;
  }
}

#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
void IntraPrediction::calcTemplateDiffJointSadMrsad(const Pel* const ref, ptrdiff_t uiStride, Pel* tarPatch, ptrdiff_t tarStride, const unsigned int uiPatchWidth, const unsigned int uiPatchHeight, int* diffSad, int* diffMrsad, int* iMaxSad, int* iMaxMrsad, const RefTemplateType tempType, const int log2SizeTop, const int log2SizeLeft, const int sizeTopLeft, const int topTargetMean, const int leftTargetMean, const int licShift)
#else
void IntraPrediction::calcTemplateDiffJointSadMrsad(const Pel* const ref, ptrdiff_t uiStride, Pel** tarPatch, const unsigned int uiPatchWidth, const unsigned int uiPatchHeight, int* diffSad, int* diffMrsad, int* iMaxSad, int* iMaxMrsad, const RefTemplateType tempType, const int log2SizeTop, const int log2SizeLeft, const int sizeTopLeft, const int topTargetMean, const int leftTargetMean)
#endif
{
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  Pel intermediate = 0;
#endif
  int diffSumSad = 0;
  int diffSumMrsad = 0;
  int topDiffSad = MAX_INT;
  int topDiffMrsad = MAX_INT;
  int leftDiffSad = MAX_INT;
  int leftDiffMrsad = MAX_INT;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  const Pel* const refLic = ref + licShift;
  const Pel* tarPatchRow = tarPatch;
#else
  const Pel* tarPatchRow = nullptr;
#endif
  const Pel* refPatchRow = tempType == RefTemplateType::L_SHAPE_TEMPLATE ? ref - TMP_TEMPLATE_SIZE * uiStride - TMP_TEMPLATE_SIZE : (tempType == RefTemplateType::ABOVE_TEMPLATE ? ref - TMP_TEMPLATE_SIZE * uiStride : ref - TMP_TEMPLATE_SIZE);
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  const Pel* refPatchRowLic = tempType == RefTemplateType::L_SHAPE_TEMPLATE ? refLic - TMP_TEMPLATE_SIZE * uiStride - TMP_TEMPLATE_SIZE : (tempType == RefTemplateType::ABOVE_TEMPLATE ? refLic - TMP_TEMPLATE_SIZE * uiStride : refLic - TMP_TEMPLATE_SIZE);
#endif
  int topMeanRef = 0;
  int leftMeanRef = 0;
  if (tempType == RefTemplateType::L_SHAPE_TEMPLATE)
  {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
    const Pel* refPatchRowTemp = refPatchRowLic;
#else
    const Pel* refPatchRowTemp = refPatchRow;
#endif
    for (int iY = 0; iY < TMP_TEMPLATE_SIZE; iY++, refPatchRowTemp += uiStride)
    {
      for (int iX = TMP_TEMPLATE_SIZE; iX < uiPatchWidth; iX++)
      {
        topMeanRef += refPatchRowTemp[iX];
      }
    }
    topMeanRef >>= log2SizeTop;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
    refPatchRowTemp = refLic - TMP_TEMPLATE_SIZE;
#else
    refPatchRowTemp = ref - TMP_TEMPLATE_SIZE;
#endif
    for (int iY = TMP_TEMPLATE_SIZE; iY < uiPatchHeight; iY++, refPatchRowTemp += uiStride)
    {
      for (int iX = 0; iX < TMP_TEMPLATE_SIZE; iX++)
      {
        leftMeanRef += refPatchRowTemp[iX];
      }
    }
    leftMeanRef >>= log2SizeLeft;
  }
  else if (tempType == RefTemplateType::ABOVE_TEMPLATE)
  {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
    const Pel* refPatchRowTemp = refPatchRowLic;
#else
    const Pel* refPatchRowTemp = refPatchRow;
#endif
    for (int iY = 0; iY < TMP_TEMPLATE_SIZE; iY++, refPatchRowTemp += uiStride)
    {
      for (int iX = 0; iX < uiPatchWidth - TMP_TEMPLATE_SIZE; iX++)
      {
        topMeanRef += refPatchRowTemp[iX];
      }
    }
    topMeanRef >>= log2SizeTop;
  }
  else if (tempType == RefTemplateType::LEFT_TEMPLATE)
  {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
    const Pel* refPatchRowTemp = refPatchRowLic;
#else
    const Pel* refPatchRowTemp = refPatchRow;
#endif
    for (int iY = TMP_TEMPLATE_SIZE; iY < uiPatchHeight; iY++, refPatchRowTemp += uiStride)
    {
      for (int iX = 0; iX < TMP_TEMPLATE_SIZE; iX++)
      {
        leftMeanRef += refPatchRowTemp[iX];
      }
    }
    leftMeanRef >>= log2SizeLeft;
  }
  const int topMeanDiff = tempType == RefTemplateType::L_SHAPE_TEMPLATE || tempType == RefTemplateType::ABOVE_TEMPLATE ? topMeanRef - topTargetMean : 0;
  const int leftMeanDiff = tempType == RefTemplateType::L_SHAPE_TEMPLATE || tempType == RefTemplateType::LEFT_TEMPLATE ? leftMeanRef - leftTargetMean : 0;
#if JVET_AH0200_INTRA_TMP_BV_REORDER
  int tempDiff1 = 0;
  int tempDiff2 = 0;
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  int tempDiff3 = 0;
  int tempDiff4 = 0;
#endif
#endif
  if (tempType == RefTemplateType::L_SHAPE_TEMPLATE)
  {
    int iSumSad = 0;
    int iSumMrsad = 0;
    topDiffSad = 0;
    topDiffMrsad = 0;
    leftDiffSad = 0;
    leftDiffMrsad = 0;
    for (int iY = 0; iY < TMP_TEMPLATE_SIZE; iY++, refPatchRow += uiStride
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      , refPatchRowLic += uiStride
#endif
      )
    {
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      tarPatchRow = tarPatch[iY];
#endif
#if JVET_AH0200_INTRA_TMP_BV_REORDER
      tempDiff1 = 0;
      tempDiff2 = 0;
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      tempDiff3 = 0;
      tempDiff4 = 0;
#endif
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      for (int iX = 0; iX < TMP_TEMPLATE_SIZE; iX++)
      {
        diffSumSad += abs(refPatchRow[iX] - tarPatchRow[iX]);
        diffSumMrsad += abs(refPatchRowLic[iX] - tarPatchRow[iX] - topMeanDiff);
      }
      for (int iX = TMP_TEMPLATE_SIZE; iX < uiPatchWidth; iX++)
#else
      for (int iX = 0; iX < uiPatchWidth; iX++)
#endif
      {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        iSumSad = abs(refPatchRow[iX] - tarPatchRow[iX]);
        iSumMrsad = abs(refPatchRowLic[iX] - tarPatchRow[iX] - topMeanDiff);
#else
        intermediate = refPatchRow[iX] - tarPatchRow[iX];
        iSumSad = abs(intermediate);
        iSumMrsad = abs(intermediate - topMeanDiff);
#endif
#if JVET_AH0200_INTRA_TMP_BV_REORDER
        tempDiff1 += iSumSad;
        tempDiff2 += iSumMrsad;
#else
        diffSumSad += iSumSad;
        diffSumMrsad += iSumMrsad;
#endif
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        if (iX >= TMP_TEMPLATE_SIZE)
        {
#if JVET_AH0200_INTRA_TMP_BV_REORDER
          tempDiff3 += iSumSad;
          tempDiff4 += iSumMrsad;
#else
          topDiffSad += iSumSad;
          topDiffMrsad += iSumMrsad;
#endif
        }
#endif
      }
#if JVET_AH0200_INTRA_TMP_BV_REORDER
      if (iY == (TMP_TEMPLATE_SIZE - 1))
      {
        tempDiff1 <<= TMP_TEMPLATE_COST_SHIFT;
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        tempDiff3 <<= TMP_TEMPLATE_COST_SHIFT;
#endif
        tempDiff2 <<= TMP_TEMPLATE_COST_SHIFT;
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        tempDiff4 <<= TMP_TEMPLATE_COST_SHIFT;
#endif
      }

      diffSumSad += tempDiff1;
      diffSumMrsad += tempDiff2;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      topDiffSad += tempDiff1;
      topDiffMrsad += tempDiff2;
#else
      topDiffSad += tempDiff3;
      topDiffMrsad += tempDiff4;
#endif
#endif
      if (diffSumSad > iMaxSad[0] && topDiffSad > iMaxSad[1] && diffSumMrsad > iMaxMrsad[0] && topDiffMrsad > iMaxMrsad[1])
      {
        break;
      }
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      tarPatchRow += tarStride;
#endif
    }
    refPatchRow = ref - TMP_TEMPLATE_SIZE;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
    refPatchRowLic = refLic - TMP_TEMPLATE_SIZE;
    tarPatchRow = tarPatch + TMP_TEMPLATE_SIZE * tarStride;
    for (int iY = TMP_TEMPLATE_SIZE; iY < uiPatchHeight; iY++, refPatchRow += uiStride, refPatchRowLic += uiStride)
#else
    for (int iY = TMP_TEMPLATE_SIZE; iY < uiPatchHeight; iY++, refPatchRow += uiStride)
#endif
    {
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      tarPatchRow = tarPatch[iY];
#endif
      for (int iX = 0; iX < TMP_TEMPLATE_SIZE; iX++)
      {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        iSumSad = abs(refPatchRow[iX] - tarPatchRow[iX]);
        iSumMrsad = abs(refPatchRowLic[iX] - tarPatchRow[iX] - leftMeanDiff);
#else
        intermediate = refPatchRow[iX] - tarPatchRow[iX];
        iSumSad = abs(intermediate);
        iSumMrsad = abs(intermediate - leftMeanDiff);
#endif
        diffSumSad += iSumSad;
        diffSumMrsad += iSumMrsad;
        leftDiffSad += iSumSad;
        leftDiffMrsad += iSumMrsad;
      }
#if JVET_AH0200_INTRA_TMP_BV_REORDER
      tempDiff1 = (abs(refPatchRow[TMP_TEMPLATE_SIZE - 1] - tarPatchRow[TMP_TEMPLATE_SIZE - 1]))*((1 << TMP_TEMPLATE_COST_SHIFT) - 1);
      diffSumSad += tempDiff1;
      leftDiffSad += tempDiff1;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      tempDiff1 = (abs(refPatchRowLic[TMP_TEMPLATE_SIZE - 1] - tarPatchRow[TMP_TEMPLATE_SIZE - 1] - leftMeanDiff))*((1 << TMP_TEMPLATE_COST_SHIFT) - 1);
#else
      tempDiff1 = (abs(refPatchRow[TMP_TEMPLATE_SIZE - 1] - tarPatchRow[TMP_TEMPLATE_SIZE - 1] - leftMeanDiff))*((1 << TMP_TEMPLATE_COST_SHIFT) - 1);
#endif
      diffSumMrsad += tempDiff1;
      leftDiffMrsad += tempDiff1;
#endif
      if (diffSumSad > iMaxSad[0] && leftDiffSad > iMaxSad[2] && diffSumMrsad > iMaxMrsad[0] && leftDiffMrsad > iMaxMrsad[2])
      {
        break;
      }
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      tarPatchRow += tarStride;
#endif
    }
  }
  else if (tempType == RefTemplateType::ABOVE_TEMPLATE)
  {
    for (int iY = 0; iY < TMP_TEMPLATE_SIZE; iY++, refPatchRow += uiStride
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      , refPatchRowLic += uiStride
#endif
      )
    {
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      tarPatchRow = tarPatch[iY];
#endif
#if JVET_AH0200_INTRA_TMP_BV_REORDER
      tempDiff1 = 0;
      tempDiff2 = 0;
#endif
      for (int iX = 0; iX < uiPatchWidth - TMP_TEMPLATE_SIZE; iX++)
      {
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        intermediate = refPatchRow[iX] - tarPatchRow[iX];
#endif
#if JVET_AH0200_INTRA_TMP_BV_REORDER
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        tempDiff1 += abs(refPatchRow[iX] - tarPatchRow[iX]);
        tempDiff2 += abs(refPatchRowLic[iX] - tarPatchRow[iX] - topMeanDiff);
#else
        tempDiff1 += abs(intermediate);
        tempDiff2 += abs(intermediate - topMeanDiff);
#endif
#else
        diffSumSad += abs(intermediate);
        diffSumMrsad += abs(intermediate - topMeanDiff);
#endif
      }
#if JVET_AH0200_INTRA_TMP_BV_REORDER
      if (iY == (TMP_TEMPLATE_SIZE - 1))
      {
        tempDiff1 <<= TMP_TEMPLATE_COST_SHIFT;
        tempDiff2 <<= TMP_TEMPLATE_COST_SHIFT;
      }
      diffSumSad += tempDiff1;
      diffSumMrsad += tempDiff2;
#endif
      if (diffSumSad > iMaxSad[0] && diffSumMrsad > iMaxMrsad[0])
      {
        break;
      }
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      tarPatchRow += tarStride;
#endif
    }
  }
  else if (tempType == RefTemplateType::LEFT_TEMPLATE)
  {
    for (int iY = TMP_TEMPLATE_SIZE; iY < uiPatchHeight; iY++, refPatchRow += uiStride
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      , refPatchRowLic += uiStride
#endif
      )
    {
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      tarPatchRow = tarPatch[iY];
#endif
      for (int iX = 0; iX < TMP_TEMPLATE_SIZE; iX++)
      {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        diffSumSad += abs(refPatchRow[iX] - tarPatchRow[iX]);
        diffSumMrsad += abs(refPatchRowLic[iX] - tarPatchRow[iX] - leftMeanDiff);
#else
        intermediate = refPatchRow[iX] - tarPatchRow[iX];
        diffSumSad += abs(intermediate);
        diffSumMrsad += abs(intermediate - leftMeanDiff);
#endif
      }
#if JVET_AH0200_INTRA_TMP_BV_REORDER
      tempDiff1 = (abs(refPatchRow[TMP_TEMPLATE_SIZE - 1] - tarPatchRow[TMP_TEMPLATE_SIZE - 1]))*((1 << TMP_TEMPLATE_COST_SHIFT) - 1);
      diffSumSad += tempDiff1;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      tempDiff1 = (abs(refPatchRowLic[TMP_TEMPLATE_SIZE - 1] - tarPatchRow[TMP_TEMPLATE_SIZE - 1] - leftMeanDiff))*((1 << TMP_TEMPLATE_COST_SHIFT) - 1);
#else
      tempDiff1 = (abs(refPatchRow[TMP_TEMPLATE_SIZE - 1] - tarPatchRow[TMP_TEMPLATE_SIZE - 1] - leftMeanDiff))*((1 << TMP_TEMPLATE_COST_SHIFT) - 1);
#endif
      diffSumMrsad += tempDiff1;
#endif
      if (diffSumSad > iMaxSad[0] && diffSumMrsad > iMaxMrsad[0])
      {
        break;
      }
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      tarPatchRow += tarStride;
#endif
    }
  }
  diffSad[0] = diffSumSad;
  diffSad[1] = topDiffSad;
  diffSad[2] = leftDiffSad;
  diffMrsad[0] = diffSumMrsad;
  diffMrsad[1] = topDiffMrsad;
  diffMrsad[2] = leftDiffMrsad;
}
#endif
#if JVET_AD0086_ENHANCED_INTRA_TMP
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
void IntraPrediction::calcTemplateDiff(Pel* ref, ptrdiff_t uiStride, Pel* tarPatch, ptrdiff_t tarStride, unsigned int uiPatchWidth,
  unsigned int uiPatchHeight, int* diff, int* iMax, RefTemplateType tempType, int requiredTemplate
#if JVET_AG0136_INTRA_TMP_LIC
  , const bool isMrSad, const int log2SizeTop, const int log2SizeLeft, const int sizeTopLeft, const int topTargetMean, const int leftTargetMean
#endif
)
#else
void IntraPrediction::calcTemplateDiff(Pel *ref, ptrdiff_t uiStride, Pel **tarPatch, unsigned int uiPatchWidth,
                                       unsigned int uiPatchHeight, int *diff, int *iMax, RefTemplateType tempType, int requiredTemplate
#if JVET_AG0136_INTRA_TMP_LIC
                                       , const bool isMrSad, const int log2SizeTop, const int log2SizeLeft, const int sizeTopLeft, const int topTargetMean, const int leftTargetMean
#endif
)
#endif
{
  int diffSum = 0;
  int topDiff  = MAX_INT;
  int leftDiff = MAX_INT;
  Pel *refPatchRow;
  if (tempType == RefTemplateType::L_SHAPE_TEMPLATE)
  {
    refPatchRow = ref - TMP_TEMPLATE_SIZE * uiStride - TMP_TEMPLATE_SIZE;
  }
  else if (tempType == RefTemplateType::LEFT_TEMPLATE)
  {
    refPatchRow = ref - TMP_TEMPLATE_SIZE;
  }
  else if (tempType == RefTemplateType::ABOVE_TEMPLATE)
  {
    refPatchRow = ref - TMP_TEMPLATE_SIZE * uiStride;
  }
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  const Pel* tarPatchRow = tarPatch;
#else
  Pel *tarPatchRow;
#endif
#if JVET_AG0136_INTRA_TMP_LIC
  int topMeanDiff = 0;
  int leftMeanDiff = 0;
  if (isMrSad)
  {
    int topMeanRef = 0;
    int leftMeanRef = 0;
    if (tempType == RefTemplateType::L_SHAPE_TEMPLATE)
    {
      if (requiredTemplate == 3 || requiredTemplate == 0 || requiredTemplate == 1)
      {
        const Pel* refPatchRowTemp = refPatchRow;
        for (int iY = 0; iY < TMP_TEMPLATE_SIZE; iY++, refPatchRowTemp += uiStride)
        {
          for (int iX = TMP_TEMPLATE_SIZE; iX < uiPatchWidth; iX++)
          {
            topMeanRef += refPatchRowTemp[iX];
          }
        }
        topMeanRef >>= log2SizeTop;
      }
      if (requiredTemplate == 3 || requiredTemplate == 0 || requiredTemplate == 2)
      {
        const Pel* refPatchRowTemp = ref - TMP_TEMPLATE_SIZE;
        for (int iY = TMP_TEMPLATE_SIZE; iY < uiPatchHeight; iY++, refPatchRowTemp += uiStride)
        {
          for (int iX = 0; iX < TMP_TEMPLATE_SIZE; iX++)
          {
            leftMeanRef += refPatchRowTemp[iX];
          }
        }
        leftMeanRef >>= log2SizeLeft;
      }
    }
    else if (tempType == RefTemplateType::ABOVE_TEMPLATE)
    {
      const Pel* refPatchRowTemp = refPatchRow;
      for (int iY = 0; iY < TMP_TEMPLATE_SIZE; iY++, refPatchRowTemp += uiStride)
      {
        for (int iX = 0; iX < uiPatchWidth - TMP_TEMPLATE_SIZE; iX++)
        {
          topMeanRef += refPatchRowTemp[iX];
        }
      }
      topMeanRef >>= log2SizeTop;
    }
    else if (tempType == RefTemplateType::LEFT_TEMPLATE)
    {
      const Pel* refPatchRowTemp = refPatchRow;
      for (int iY = TMP_TEMPLATE_SIZE; iY < uiPatchHeight; iY++, refPatchRowTemp += uiStride)
      {
        for (int iX = 0; iX < TMP_TEMPLATE_SIZE; iX++)
        {
          leftMeanRef += refPatchRowTemp[iX];
        }
      }
      leftMeanRef >>= log2SizeLeft;
    }
    if ((tempType == RefTemplateType::L_SHAPE_TEMPLATE && requiredTemplate != 2) || tempType == RefTemplateType::ABOVE_TEMPLATE)
    {
      topMeanDiff = topMeanRef - topTargetMean;
    }
    if ((tempType == RefTemplateType::L_SHAPE_TEMPLATE && requiredTemplate != 1) || tempType == RefTemplateType::LEFT_TEMPLATE)
    {
      leftMeanDiff = leftMeanRef - leftTargetMean;
    }
  }
#endif
#if JVET_AH0200_INTRA_TMP_BV_REORDER
  int tempDiff1 = 0;
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  int tempDiff2 = 0;
#endif
#endif
  if (tempType == RefTemplateType::L_SHAPE_TEMPLATE)
  {

    topDiff  = 0;
    leftDiff = 0;

    // horizontal difference
    if(requiredTemplate == 3)//all
    {
      for (int iY = 0; iY < TMP_TEMPLATE_SIZE; iY++)
      {
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        tarPatchRow = tarPatch[iY];
#endif
#if JVET_AH0200_INTRA_TMP_BV_REORDER
        tempDiff1 = 0;
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        tempDiff2 = 0;
#endif
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        for (int iX = 0; iX < TMP_TEMPLATE_SIZE; iX++)
        {
          diffSum += abs(refPatchRow[iX] - tarPatchRow[iX]
#if JVET_AG0136_INTRA_TMP_LIC
            - topMeanDiff
#endif
          );
        }
        for (int iX = TMP_TEMPLATE_SIZE; iX < uiPatchWidth; iX++)
#else
        for (int iX = 0; iX < uiPatchWidth; iX++)
#endif
        {
#if JVET_AH0200_INTRA_TMP_BV_REORDER
          tempDiff1 += abs(refPatchRow[iX] - tarPatchRow[iX]
#else
          diffSum += abs(refPatchRow[iX] - tarPatchRow[iX]
#endif
 #if JVET_AG0136_INTRA_TMP_LIC
                         - topMeanDiff
#endif
          
          );

#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
          if (iX >= TMP_TEMPLATE_SIZE)
          {
#if JVET_AH0200_INTRA_TMP_BV_REORDER
            tempDiff2 += abs(refPatchRow[iX] - tarPatchRow[iX]
#else
            topDiff += abs(refPatchRow[iX] - tarPatchRow[iX]
#endif
#if JVET_AG0136_INTRA_TMP_LIC
                         - topMeanDiff
#endif
            );
          }
#endif
        }
#if JVET_AH0200_INTRA_TMP_BV_REORDER
        if (iY == (TMP_TEMPLATE_SIZE - 1))
        {
          tempDiff1 <<= TMP_TEMPLATE_COST_SHIFT;
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
          tempDiff2 <<= TMP_TEMPLATE_COST_SHIFT;
#endif
        }
        diffSum += tempDiff1;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        topDiff += tempDiff1;
#else
        topDiff += tempDiff2;
#endif
#endif

        if (diffSum > iMax[0] && topDiff > iMax[1])
        {
          break;
        }

        refPatchRow += uiStride;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        tarPatchRow += tarStride;
#endif
      }

      refPatchRow = ref - TMP_TEMPLATE_SIZE;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      tarPatchRow = tarPatch + TMP_TEMPLATE_SIZE * tarStride;
#endif

      // vertical difference
      for (int iY = TMP_TEMPLATE_SIZE; iY < uiPatchHeight; iY++)
      {
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        tarPatchRow = tarPatch[iY];
#endif
        for (int iX = 0; iX < TMP_TEMPLATE_SIZE; iX++)
        {
          diffSum += abs(refPatchRow[iX] - tarPatchRow[iX]
#if JVET_AG0136_INTRA_TMP_LIC
                         - leftMeanDiff
#endif
          );
          leftDiff += abs(refPatchRow[iX] - tarPatchRow[iX]
#if JVET_AG0136_INTRA_TMP_LIC
                         - leftMeanDiff
#endif     
          );
        }
#if JVET_AH0200_INTRA_TMP_BV_REORDER
        tempDiff1 = (abs(refPatchRow[TMP_TEMPLATE_SIZE - 1] - tarPatchRow[TMP_TEMPLATE_SIZE - 1]
#if JVET_AG0136_INTRA_TMP_LIC
          - leftMeanDiff
#endif        
        ))*((1 << TMP_TEMPLATE_COST_SHIFT) - 1);
        diffSum += tempDiff1;
        leftDiff += tempDiff1;
#endif

        if (diffSum > iMax[0] && leftDiff > iMax[2])
        {
          break;
        }

        refPatchRow += uiStride;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        tarPatchRow += tarStride;
#endif
      }
    }
    else if (requiredTemplate == 0)//TL
    {
      for (int iY = 0; iY < TMP_TEMPLATE_SIZE; iY++)
      {
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        tarPatchRow = tarPatch[iY];
#endif
#if JVET_AH0200_INTRA_TMP_BV_REORDER
        tempDiff1 = 0;
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        for (int iX = 0; iX < TMP_TEMPLATE_SIZE; iX++)
        {
          diffSum += abs(refPatchRow[iX] - tarPatchRow[iX]
#if JVET_AG0136_INTRA_TMP_LIC
            - topMeanDiff
#endif
          );
        }
        for (int iX = TMP_TEMPLATE_SIZE; iX < uiPatchWidth; iX++)
#else
        for (int iX = 0; iX < uiPatchWidth; iX++)
#endif
        {
#if JVET_AH0200_INTRA_TMP_BV_REORDER
          tempDiff1 += abs(refPatchRow[iX] - tarPatchRow[iX]
#else
          diffSum += abs(refPatchRow[iX] - tarPatchRow[iX]
#endif
#if JVET_AG0136_INTRA_TMP_LIC
                         - topMeanDiff
#endif
          );
        }
#if JVET_AH0200_INTRA_TMP_BV_REORDER
        if (iY == (TMP_TEMPLATE_SIZE - 1))
        {
          tempDiff1 <<= TMP_TEMPLATE_COST_SHIFT;
        }
        diffSum += tempDiff1;
#endif

        if (diffSum > iMax[0])
        {
          break;
        }

        refPatchRow += uiStride;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        tarPatchRow += tarStride;
#endif
      }

      refPatchRow = ref - TMP_TEMPLATE_SIZE;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      tarPatchRow = tarPatch + TMP_TEMPLATE_SIZE * tarStride;
#endif

      // vertical difference
      for (int iY = TMP_TEMPLATE_SIZE; iY < uiPatchHeight; iY++)
      {
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        tarPatchRow = tarPatch[iY];
#endif
        for (int iX = 0; iX < TMP_TEMPLATE_SIZE; iX++)
        {
          diffSum += abs(refPatchRow[iX] - tarPatchRow[iX]
#if JVET_AG0136_INTRA_TMP_LIC
                         - leftMeanDiff
#endif
          );
        }
#if JVET_AH0200_INTRA_TMP_BV_REORDER
        tempDiff1 = (abs(refPatchRow[TMP_TEMPLATE_SIZE - 1] - tarPatchRow[TMP_TEMPLATE_SIZE - 1]
#if JVET_AG0136_INTRA_TMP_LIC
          - leftMeanDiff
#endif        
        ))*((1 << TMP_TEMPLATE_COST_SHIFT) - 1);
        diffSum += tempDiff1;
#endif

        if (diffSum > iMax[0])
        {
          break;
        }

        refPatchRow += uiStride;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        tarPatchRow += tarStride;
#endif
      }
    }
    else if(requiredTemplate == 1) //T  
    {
      for (int iY = 0; iY < TMP_TEMPLATE_SIZE; iY++)
      {
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        tarPatchRow = tarPatch[iY];
#endif
#if JVET_AH0200_INTRA_TMP_BV_REORDER
        tempDiff1 = 0;
#endif
        for (int iX = TMP_TEMPLATE_SIZE; iX < uiPatchWidth; iX++)
        {
#if JVET_AH0200_INTRA_TMP_BV_REORDER
          tempDiff1 += abs(refPatchRow[iX] - tarPatchRow[iX]
#else
          topDiff += abs(refPatchRow[iX] - tarPatchRow[iX]
#endif
#if JVET_AG0136_INTRA_TMP_LIC
                         - topMeanDiff
#endif
          );
        }
#if JVET_AH0200_INTRA_TMP_BV_REORDER
        if (iY == (TMP_TEMPLATE_SIZE - 1))
        {
          tempDiff1 <<= TMP_TEMPLATE_COST_SHIFT;
        }
        topDiff += tempDiff1;
#endif

        if (topDiff > iMax[1])
        {
          break;
        }

        refPatchRow += uiStride;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        tarPatchRow += tarStride;
#endif
      }
    }
    else // L
    {
      refPatchRow = ref - TMP_TEMPLATE_SIZE;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      tarPatchRow = tarPatch + TMP_TEMPLATE_SIZE * tarStride;
#endif

      // vertical difference
      for (int iY = TMP_TEMPLATE_SIZE; iY < uiPatchHeight; iY++)
      {
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        tarPatchRow = tarPatch[iY];
#endif
        for (int iX = 0; iX < TMP_TEMPLATE_SIZE; iX++)
        {
          leftDiff += abs(refPatchRow[iX] - tarPatchRow[iX]
#if JVET_AG0136_INTRA_TMP_LIC
                          - leftMeanDiff
#endif
          );
        }
#if JVET_AH0200_INTRA_TMP_BV_REORDER
        tempDiff1 = (abs(refPatchRow[TMP_TEMPLATE_SIZE - 1] - tarPatchRow[TMP_TEMPLATE_SIZE - 1]
#if JVET_AG0136_INTRA_TMP_LIC
          - leftMeanDiff
#endif        
        ))*((1 << TMP_TEMPLATE_COST_SHIFT) - 1);
        leftDiff += tempDiff1;
#endif

        if (leftDiff > iMax[2])
        {
          break;
        }

        refPatchRow += uiStride;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
        tarPatchRow += tarStride;
#endif
      }
    }
  }
  else if (tempType == RefTemplateType::ABOVE_TEMPLATE)
  {
    // top  template difference
    for (int iY = 0; iY < TMP_TEMPLATE_SIZE; iY++)
    {
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      tarPatchRow = tarPatch[iY];
#endif
#if JVET_AH0200_INTRA_TMP_BV_REORDER
      tempDiff1 = 0;
#endif
      for (int iX = 0; iX < uiPatchWidth - TMP_TEMPLATE_SIZE; iX++)
      {
#if JVET_AH0200_INTRA_TMP_BV_REORDER
        tempDiff1 += abs(refPatchRow[iX] - tarPatchRow[iX]
#else
        diffSum += abs(refPatchRow[iX] - tarPatchRow[iX]
#endif
#if JVET_AG0136_INTRA_TMP_LIC
                       - topMeanDiff
#endif
        );
      }
#if JVET_AH0200_INTRA_TMP_BV_REORDER
      if (iY == (TMP_TEMPLATE_SIZE - 1))
      {
        tempDiff1 <<= TMP_TEMPLATE_COST_SHIFT;
      }
      diffSum += tempDiff1;
#endif
      if (diffSum > iMax[0])   // for speeding up
      {
        break;
      }
      refPatchRow += uiStride;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      tarPatchRow += tarStride;
#endif
    }
  }
  else if (tempType == RefTemplateType::LEFT_TEMPLATE)
  {
    // left template difference
    for (int iY = TMP_TEMPLATE_SIZE; iY < uiPatchHeight; iY++)
    {
#if !JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      tarPatchRow = tarPatch[iY];
#endif
      for (int iX = 0; iX < TMP_TEMPLATE_SIZE; iX++)
      {
        diffSum += abs(refPatchRow[iX] - tarPatchRow[iX]
#if JVET_AG0136_INTRA_TMP_LIC
                       - leftMeanDiff
#endif
        );
      }
#if JVET_AH0200_INTRA_TMP_BV_REORDER
      tempDiff1 = (abs(refPatchRow[TMP_TEMPLATE_SIZE - 1] - tarPatchRow[TMP_TEMPLATE_SIZE - 1]
#if JVET_AG0136_INTRA_TMP_LIC
        - leftMeanDiff
#endif        
      ))*((1 << TMP_TEMPLATE_COST_SHIFT) - 1);
      diffSum += tempDiff1;
#endif
      if (diffSum > iMax[0])   // for speeding up
      {
        break;
      }
      refPatchRow += uiStride;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      tarPatchRow += tarStride;
#endif
    }
  }

  diff[0] = diffSum;
  diff[1] = topDiff;
  diff[2] = leftDiff;
}
#else
int IntraPrediction::calcTemplateDiff( Pel* ref, ptrdiff_t uiStride, Pel** tarPatch, unsigned int uiPatchWidth, unsigned int uiPatchHeight, int iMax, RefTemplateType tempType )
{
  int diffSum = 0;
  Pel* refPatchRow;
  if( tempType == RefTemplateType::L_SHAPE_TEMPLATE )
  {
    refPatchRow = ref - TMP_TEMPLATE_SIZE * uiStride - TMP_TEMPLATE_SIZE;
  }
  else if( tempType == RefTemplateType::LEFT_TEMPLATE )
  {
    refPatchRow = ref - TMP_TEMPLATE_SIZE;
  }
  else if( tempType == RefTemplateType::ABOVE_TEMPLATE )
  {
    refPatchRow = ref - TMP_TEMPLATE_SIZE * uiStride;
  }
  Pel* tarPatchRow;

  if( tempType == RefTemplateType::L_SHAPE_TEMPLATE )
  {
    // horizontal difference
    for( int iY = 0; iY < TMP_TEMPLATE_SIZE; iY++ )
    {
      tarPatchRow = tarPatch[iY];
      for( int iX = 0; iX < uiPatchWidth; iX++ )
      {
        diffSum += abs( refPatchRow[iX] - tarPatchRow[iX] );
      }
      if( diffSum > iMax ) //for speeding up
      {
        return diffSum;
      }
      refPatchRow += uiStride;
    }

    // vertical difference
    for( int iY = TMP_TEMPLATE_SIZE; iY < uiPatchHeight; iY++ )
    {
      tarPatchRow = tarPatch[iY];
      for( int iX = 0; iX < TMP_TEMPLATE_SIZE; iX++ )
      {
        diffSum += abs( refPatchRow[iX] - tarPatchRow[iX] );
      }
      if( diffSum > iMax ) //for speeding up
      {
        return diffSum;
      }
      refPatchRow += uiStride;
    }
  }
  else if( tempType == RefTemplateType::ABOVE_TEMPLATE )
  {
    // top  template difference
    for( int iY = 0; iY < TMP_TEMPLATE_SIZE; iY++ )
    {
      tarPatchRow = tarPatch[iY];
      for( int iX = 0; iX < uiPatchWidth - TMP_TEMPLATE_SIZE; iX++ )
      {
        diffSum += abs( refPatchRow[iX] - tarPatchRow[iX] );
      }
      if( diffSum > iMax ) //for speeding up
      {
        return diffSum;
      }
      refPatchRow += uiStride;
    }
  }
  else if( tempType == RefTemplateType::LEFT_TEMPLATE )
  {
    // left template difference
    for( int iY = TMP_TEMPLATE_SIZE; iY < uiPatchHeight; iY++ )
    {
      tarPatchRow = tarPatch[iY];
      for( int iX = 0; iX < TMP_TEMPLATE_SIZE; iX++ )
      {
        diffSum += abs( refPatchRow[iX] - tarPatchRow[iX] );
      }
      if( diffSum > iMax ) //for speeding up
      {
        return diffSum;
      }
      refPatchRow += uiStride;
    }
  }

  return diffSum;
}
#endif
#endif

#if INTRA_OBMC
bool IntraPrediction::getGradForOBMC(const PredictionUnit pu, const CPelBuf &recoBuf, const CompArea &area, CodingUnit &cu, const bool isAbove, const int blkSize, uint32_t* modeBuf)
{
  if (!cu.slice->getSPS()->getUseDimd())
  {
    return false;
  }

  const int templateSize = 1;

  const CodingStructure  &cs = *cu.cs;

  const Pel *pReco = recoBuf.buf;
  const uint32_t uiWidth = area.width;
  const uint32_t uiHeight = area.height;
  const ptrdiff_t iStride = recoBuf.stride;

  int totalUnits;
  if (isAbove)
  {
    const Position posNeighbor(pu.lumaPos().offset(1, -1));

    PredictionUnit* tmpPu = pu.cs->getPU(posNeighbor, pu.chType);
    if (tmpPu == nullptr)
    {
      return false;
    }

    totalUnits = uiWidth / blkSize;
  }
  else
  {
    const Position posNeighbor(pu.lumaPos().offset(-1, 1));

    PredictionUnit* tmpPu = pu.cs->getPU(posNeighbor, pu.chType);
    if (tmpPu == nullptr)
    {
      return false;
    }

    totalUnits = uiHeight / blkSize;
  }
  memset(modeBuf, -1, sizeof(int) * totalUnits);

  const Position posLT = cu.Y().topLeft().offset(-1, -1);
  const Position posLB = cu.Y().bottomLeft().offset(-1, 1);
  const Position posRT = cu.Y().topRight().offset(1, -1);

  if (isAbove)
  {
    const bool isExistFirst = (cs.getCURestricted(posLT, cu, cu.chType) != nullptr);
    const bool isExistLast = (cs.getCURestricted(posRT, cu, cu.chType) != nullptr);
    const Pel *pRecoAbove = pReco - 2 * iStride;

    calcGradForOBMC(pu, pRecoAbove, iStride, totalUnits, templateSize, blkSize, modeBuf, isAbove, isExistFirst, isExistLast);
  }
  else
  {
    const bool isExistFirst = (cs.getCURestricted(posLT, cu, cu.chType) != nullptr);
    const bool isExistLast = (cs.getCURestricted(posLB, cu, cu.chType) != nullptr);
    const Pel *pRecoLeft = pReco - 2;

    calcGradForOBMC(pu, pRecoLeft, iStride, totalUnits, templateSize, blkSize, modeBuf, isAbove, isExistFirst, isExistLast);
  }

  return true;
}
void IntraPrediction::calcGradForOBMC(const PredictionUnit pu, const Pel *pReco, const ptrdiff_t iStride, const int totalUnits, const int templateSize, const int blkSize, uint32_t *modeBuf, const int isAbove, const bool isExistFirst, const bool isExistLast)
{
  int       angTable[17] = { 0, 2048, 4096, 6144, 8192, 12288, 16384, 20480, 24576, 28672, 32768, 36864, 40960, 47104, 53248, 59392, 65536 };
  int       offsets[4] = { HOR_IDX, HOR_IDX, VER_IDX, VER_IDX };
  int       dirs[4] = { -1, 1, -1, 1 };
  int       mapXgrY1[2][2] = { { 1, 0 }, { 0, 1 } };
  int       mapXgrY0[2][2] = { { 2, 3 }, { 3, 2 } };

  int toSaveAmp[NUM_LUMA_MODE];
  const Position startPos = pu.Y().topLeft().offset(isAbove ? 0 : -1, isAbove ? -1 : 0);
  PredictionUnit* tmpPu = nullptr;
  MotionInfo mi;

  const int extraPosNum = 2;
  bool prevSaved = false;
  int savedPrevAmp[extraPosNum << 1];
  int savedPrevAng[extraPosNum << 1];

  for (int i = 0; i < (extraPosNum << 1); i++)
  {
    savedPrevAmp[i] = -1;
    savedPrevAng[i] = -1;
  }

  int i = 0;

  while (i < totalUnits)
  {
    const int off = i * blkSize;
    const Position  posSubBlock(startPos.offset(isAbove ? off : 0, isAbove ? 0 : off));
    tmpPu = pu.cs->getPU(posSubBlock, pu.chType);
    mi = tmpPu->getMotionInfo(posSubBlock);

    if (mi.isInter)
    {
#if GPM_EXTENSION
      if (tmpPu->gpmIntraFlag)
      {
        i++;
      }
      else
#endif
      {
        int forNext;
        if (isAbove)
        {
          forNext = tmpPu->Y().bottomRight().x - posSubBlock.x;
          forNext /= blkSize;
        }
        else
        {
          forNext = tmpPu->Y().bottomRight().y - posSubBlock.y;
          forNext /= blkSize;
        }
        forNext++;
        i += forNext;
      }

      prevSaved = false;
      continue;
    }

    int numIntraBlock = 1;
    if (!CU::isPLT(*tmpPu->cu))
    {
      while ((i + numIntraBlock) < totalUnits)
      {
        const Position  posNextBlock(posSubBlock.offset(isAbove ? numIntraBlock * blkSize : 0, isAbove ? 0 : numIntraBlock * blkSize));
        PredictionUnit* nextPu = pu.cs->getPU(posNextBlock, pu.chType);
        const MotionInfo& nextMi = nextPu->getMotionInfo(posNextBlock);
        if (nextMi.isInter || CU::isPLT(*nextPu->cu))
        {
          break;
        }
        if (!(tmpPu->cu->lx() == nextPu->cu->lx() && tmpPu->cu->ly() == nextPu->cu->ly()))
        {
          break;
        }
        numIntraBlock++;
      }
    }

    memset(toSaveAmp, 0, sizeof(int) * NUM_LUMA_MODE);
    int bestMode = PLANAR_IDX;

    const int obmcSize = numIntraBlock * blkSize;
    for (int j = -extraPosNum; j < obmcSize + extraPosNum; j++)
    {
      if ((!isExistFirst && (i == 0) && (j < 0)) || (!isExistLast && ((i + numIntraBlock) >= totalUnits) && (j >= blkSize - 1)))
      {
        continue;
      }

      int iAmp = 0, iAngUneven = -1;
      if (j < extraPosNum && prevSaved)
      {
        iAmp = savedPrevAmp[j + extraPosNum];
        iAngUneven = savedPrevAng[j + extraPosNum];
        toSaveAmp[iAngUneven] += iAmp;
      }
      else
      {
        const Pel *pRec = &(pReco[isAbove ? (i * blkSize + j) : ((i * blkSize + j) * iStride)]);

        int iDy = pRec[0] + pRec[iStride] - pRec[+1] - pRec[iStride + 1];
        int iDx = -pRec[0] + pRec[iStride] - pRec[+1] + pRec[iStride + 1];

        if (iDy == 0 && iDx == 0)
        {
          if (j >= obmcSize - extraPosNum)
          {
            savedPrevAmp[j - (obmcSize - extraPosNum)] = 0;
            savedPrevAng[j - (obmcSize - extraPosNum)] = 0;
          }
          continue;
        }

        iAmp = (int)(abs(iDx) + abs(iDy));
        if (iDx != 0 && iDy != 0)
        {
          int signx = iDx < 0 ? 1 : 0;
          int signy = iDy < 0 ? 1 : 0;
          int absx = iDx < 0 ? -iDx : iDx;
          int absy = iDy < 0 ? -iDy : iDy;
          int gtY = absx > absy ? 1 : 0;
          int region = gtY ? mapXgrY1[signy][signx] : mapXgrY0[signy][signx];
          int s0 = gtY ? absy : absx;
          int s1 = gtY ? absx : absy;
          int x = floorLog2(s1);
          int norm = (s1 << 4 >> x) & 15;
          int v = g_gradDivTable[norm] | 8;
          x += (norm != 0);
          int shift = 13 - x;
          int ratio;
          if (shift < 0)
          {
            shift = -shift;
            int add = (1 << (shift - 1));
            ratio = (s0 * v + add) >> shift;
          }
          else
          {
            ratio = (s0 * v) << shift;
          }

          int idx = 16;
          for (int i = 1; i < 17; i++)
          {
            if (ratio <= angTable[i])
            {
              idx = ratio - angTable[i - 1] < angTable[i] - ratio ? i - 1 : i;
              break;
            }
          }

          iAngUneven = offsets[region] + dirs[region] * idx;
        }
        else
        {
          iAngUneven = iDx == 0 ? VER_IDX : HOR_IDX;
        }

        CHECK(iAngUneven < 0, "Wrong mode in DIMD histogram");
        CHECK(iAngUneven >= NUM_LUMA_MODE, "Wrong mode in DIMD histogram");

        toSaveAmp[iAngUneven] += iAmp;

        if (j >= obmcSize - extraPosNum)
        {
          savedPrevAmp[j - (obmcSize - extraPosNum)] = iAmp;
          savedPrevAng[j - (obmcSize - extraPosNum)] = iAngUneven;
        }
      }
      if (toSaveAmp[iAngUneven] > toSaveAmp[bestMode])
      {
        bestMode = iAngUneven;
      }
    }

    prevSaved = true;
    for (int j = i; j < i + numIntraBlock; j++)
    {
      modeBuf[j] = bestMode;
    }
    i += numIntraBlock;
  }
}
#endif

#if CONVO_CROSS_COMP_MODEL
#define DIV_PREC_BITS       14
#define DIV_PREC_BITS_POW2  8
#define DIV_SLOT_BITS       3
#define DIV_INTR_BITS      (DIV_PREC_BITS - DIV_SLOT_BITS)
#define DIV_INTR_ROUND     (1 << DIV_INTR_BITS >> 1)
#if JVET_AG0136_INTRA_TMP_LIC
void IntraPrediction::setBvMvFromMemory(const CodingUnit& cu, const int idx, const bool useMR)
{
  const int pX = (useMR ? m_tmpXdispUseMR : m_tmpXdisp)[idx];
  const int pY = (useMR ? m_tmpYdispUseMR : m_tmpYdisp)[idx];
  (cu.firstPU)->mv->set(pX << MV_FRACTIONAL_BITS_INTERNAL, pY << MV_FRACTIONAL_BITS_INTERNAL);
  (cu.firstPU)->bv.set(pX, pY);
}
#endif
#if JVET_AJ0237_INTERNAL_12BIT
int64_t xDivide(int64_t num, int64_t denom, int decimBits) // Note: assumes positive denominator
#else
int64_t xDivide(int64_t num, int64_t denom) // Note: assumes positive denominator
#endif
{
  static const int pow2W[8] = {   214,   153,   113,    86,    67,    53,    43,    35  }; // DIV_PREC_BITS_POW2
  static const int pow2O[8] = {  4822,  5952,  6624,  6792,  6408,  5424,  3792,  1466  }; // DIV_PREC_BITS
  static const int pow2B[8] = { 12784, 12054, 11670, 11583, 11764, 12195, 12870, 13782  }; // DIV_PREC_BITS

  int shift     = floorLog2Uint64(denom);
  int round     = 1 << shift >> 1;
  int normDiff  = (((denom << DIV_PREC_BITS) + round) >> shift) & ((1 << DIV_PREC_BITS) - 1);
  int diffFull  = normDiff >> DIV_INTR_BITS;
  int normDiff2 = normDiff - pow2O[diffFull];

  int scale     = ((pow2W[diffFull] * ((normDiff2 * normDiff2) >> DIV_PREC_BITS)) >> DIV_PREC_BITS_POW2) - (normDiff2 >> 1) + pow2B[diffFull];

#if JVET_AJ0237_INTERNAL_12BIT
  return ((num << (decimBits - DIV_PREC_BITS)) * scale + round) >> shift;
#else
  return ( (num << (CCCM_DECIM_BITS - DIV_PREC_BITS)) * scale + round) >> shift;
#endif
}

#if JVET_AJ0237_INTERNAL_12BIT
void xGetDivScaleRoundShift(int64_t denom, int decimBits, int& scale, int& round, int& shift) // Note: assumes positive denominator
#else
void xGetDivScaleRoundShift(int64_t denom, int &scale, int &round, int &shift) // Note: assumes positive denominator
#endif
{
  static const int pow2W[8] = {   214,   153,   113,    86,    67,    53,    43,    35  }; // DIV_PREC_BITS_POW2
  static const int pow2O[8] = {  4822,  5952,  6624,  6792,  6408,  5424,  3792,  1466  }; // DIV_PREC_BITS
  static const int pow2B[8] = { 12784, 12054, 11670, 11583, 11764, 12195, 12870, 13782  }; // DIV_PREC_BITS

  shift         = floorLog2Uint64(denom);
  round         = 1 << shift >> 1;
  int normDiff  = (((denom << DIV_PREC_BITS) + round) >> shift) & ((1 << DIV_PREC_BITS) - 1);
  int diffFull  = normDiff >> DIV_INTR_BITS;
  int normDiff2 = normDiff - pow2O[diffFull];

  scale         = ((pow2W[diffFull] * ((normDiff2 * normDiff2) >> DIV_PREC_BITS)) >> DIV_PREC_BITS_POW2) - (normDiff2 >> 1) + pow2B[diffFull];
#if JVET_AJ0237_INTERNAL_12BIT
  scale       <<= decimBits - DIV_PREC_BITS;
#else
  scale       <<= CCCM_DECIM_BITS - DIV_PREC_BITS;
#endif
}

#undef DIV_PREC_BITS
#undef DIV_PREC_BITS_POW2
#undef DIV_SLOT_BITS
#undef DIV_INTR_BITS
#undef DIV_INTR_ROUND
#if JVET_AJ0237_INTERNAL_12BIT
int xCccmDivideLowPrec(int64_t num, int64_t denom, int decimBits)
#else
int xCccmDivideLowPrec(int64_t num, int64_t denom)
#endif
{
#if JVET_AJ0237_INTERNAL_12BIT
  if( num < 0 )
  {
    return -int(xDivide(-num, denom, decimBits) >> decimBits);
  }
  else
  {
    return int(xDivide(num, denom, decimBits) >> decimBits);
  }
#else
  if ( num < 0 )
  {
    return -int(xDivide(-num, denom) >> CCCM_DECIM_BITS);
  }
  else
  {
    return int(xDivide(num, denom) >> CCCM_DECIM_BITS);
  }
#endif
}

#if JVET_AJ0237_INTERNAL_12BIT
int64_t xCccmDivide(int64_t num, int64_t denom, int decimBits) // Note: assumes positive denominator
{
  return xDivide(num, denom, decimBits);
}
#else
int64_t xCccmDivide(int64_t num, int64_t denom) // Note: assumes positive denominator
{
  return xDivide(num, denom);
}
#endif
#endif

#if JVET_AD0188_CCP_MERGE || JVET_AG0154_DECODER_DERIVED_CCP_FUSION

void IntraPrediction::xGlmApplyModelOffset(const PredictionUnit &pu, const ComponentID compId,
                                           const CompArea &chromaArea, CccmModel& glmModel, int glmIdc,
                                           PelBuf &piPred, int lumaOffset, int chromaOffset)
{
  const ClpRng &clpRng(pu.cu->cs->slice->clpRng(compId));
  Pel* samples = m_samples;

  CPelBuf refLumaBlk = xGlmGetGradPuBuf(pu, chromaArea, 0);
  CPelBuf refGradBlk = xGlmGetGradPuBuf(pu, chromaArea, glmIdc);

  for (int y = 0; y < refLumaBlk.height; y++)
  {
    for (int x = 0; x < refLumaBlk.width; x++)
    {
      samples[0] = refGradBlk.at(x, y);                // luma gradient
      samples[1] = refLumaBlk.at(x, y) + lumaOffset;   // luma value
      samples[2] = glmModel.bias();

      piPred.at(x, y) = ClipPel<Pel>(glmModel.convolve(samples) + chromaOffset, clpRng);
    }
  }
}

void IntraPrediction::xCccmApplyModelOffset(const PredictionUnit &pu, const ComponentID compId,
                                            CccmModel& cccmModel, int modelId, int modelThr,
                                            PelBuf &piPred, int lumaOffset, int chromaOffset[2], int type, int refSizeX, int refSizeY)
{
  const ClpRng &clpRng(pu.cu->cs->slice->clpRng(compId));
  Pel* samples = m_samples;

  int stepX = 1;
  int stepY = 1;
  int chromaScaleX = 0;
  int chromaScaleY = 0;

  if( pu.cccmNoSubFlag )
  {
    chromaScaleX = getChannelTypeScaleX( ChannelType::CHROMA, pu.cu->slice->getSPS()->getChromaFormatIdc() );
    chromaScaleY = getChannelTypeScaleY( ChannelType::CHROMA, pu.cu->slice->getSPS()->getChromaFormatIdc() );

    stepX = 1 << chromaScaleX;
    stepY = 1 << chromaScaleY;
  }

  CPelBuf refLumaBlk;
  CPelBuf refLumaBlk1, refLumaBlk2, refLumaBlk3;

  if( ( type & CCP_TYPE_MDFCCCM ) && pu.curCand.cccmMultiFilterIdx == 1 )
  {
    refLumaBlk = xCccmGetLumaPuBuf( pu, &refLumaBlk1, &refLumaBlk3, &refLumaBlk2 );
  }
  else if( ( type & CCP_TYPE_MDFCCCM ) && pu.curCand.cccmMultiFilterIdx > 1 )
  {
    refLumaBlk = xCccmGetLumaPuBuf( pu, pu.cccmMultiFilterIdx == 2 ? &refLumaBlk1 : &refLumaBlk3 );
  }
  else
  {
    refLumaBlk = xCccmGetLumaPuBuf( pu );
  }

  int offset = modelId == 2 ? chromaOffset[1] : chromaOffset[0];

  if (type & CCP_TYPE_CCCM)
  {
    for (int y = 0; y < refLumaBlk.height; y += stepY )
    {
      for (int x = 0; x < refLumaBlk.width; x += stepX )
      {
        if (modelId == 1 && (refLumaBlk.at(x, y) + lumaOffset) > modelThr)   // Model 1: Include only samples below or equal to the threshold
        {
          continue;
        }
        if (modelId == 2 && (refLumaBlk.at(x, y) + lumaOffset) <= modelThr)   // Model 2: Include only samples above the threshold
        {
          continue;
        }

        // 7-tap cross
        samples[0] = refLumaBlk.at(x, y) + lumaOffset;       // C
        samples[1] = refLumaBlk.at(x, y - 1) + lumaOffset;   // N
        samples[2] = refLumaBlk.at(x, y + 1) + lumaOffset;   // S
        samples[3] = refLumaBlk.at(x - 1, y) + lumaOffset;   // W
        samples[4] = refLumaBlk.at(x + 1, y) + lumaOffset;   // E
        samples[5] = cccmModel.nonlinear(refLumaBlk.at(x, y) + lumaOffset);
        samples[6] = cccmModel.bias();

        piPred.at( x >> chromaScaleX, y >> chromaScaleY ) = ClipPel<Pel>(cccmModel.convolve(samples) + offset, clpRng);
      }
    }
  }
  else if( ( type & CCP_TYPE_NSCCCM ) && pu.cccmNoSubFlag )
  {
    for( int y = 0; y < refLumaBlk.height; y += stepY )
    {
      for( int x = 0; x < refLumaBlk.width; x += stepX )
      {
        const Pel *src0 = refLumaBlk.bufAt( x, y );
        const Pel *src1 = refLumaBlk.bufAt( x, y + 1 );

        if( modelId == 1 && ( src0[0] + lumaOffset ) > modelThr )   // Model 1: Include only samples below or equal to the threshold
        {
          continue;
        }
        if( modelId == 2 && ( src0[0] + lumaOffset ) <= modelThr )   // Model 2: Include only samples above the threshold
        {
          continue;
        }

        samples[0] = src0[0] + lumaOffset;
        samples[1] = src0[-1] + lumaOffset;
        samples[2] = src0[1] + lumaOffset;
        samples[3] = src1[0] + lumaOffset;
        samples[4] = src1[-1] + lumaOffset;
        samples[5] = src1[1] + lumaOffset;
        samples[6] = cccmModel.nonlinear( src0[0] + lumaOffset );
        samples[7] = cccmModel.nonlinear( src1[0] + lumaOffset );
        samples[8] = cccmModel.nonlinear( src0[1] + lumaOffset );
        samples[9] = cccmModel.nonlinear( src0[-1] + lumaOffset );
        samples[10] = cccmModel.bias();

        piPred.at( x >> chromaScaleX, y >> chromaScaleY ) = ClipPel<Pel>( cccmModel.convolve( samples ) + offset, clpRng );
      }
    }
  }
  else  if( ( type & CCP_TYPE_MDFCCCM ) && pu.curCand.cccmMultiFilterIdx == 1 )
  {
    for( int y = 0; y < refLumaBlk.height; y += stepY )
    {
      for( int x = 0; x < refLumaBlk.width; x += stepX )
      {
        if( modelId == 1 && ( refLumaBlk.at( x, y ) + lumaOffset ) > modelThr )   // Model 1: Include only samples below or equal to the threshold
        {
          continue;
        }
        if( modelId == 2 && ( refLumaBlk.at( x, y ) + lumaOffset ) <= modelThr )   // Model 2: Include only samples above the threshold
        {
          continue;
        }

        // 7-tap cross
        samples[0] = refLumaBlk.at( x, y ) + lumaOffset; // C
        samples[1] = refLumaBlk1.at( x, y ) + lumaOffset; // W
        samples[2] = refLumaBlk2.at( x, y ) + lumaOffset; // E
        samples[3] = refLumaBlk3.at( x, y ) + lumaOffset;
        samples[4] = cccmModel.nonlinear( refLumaBlk.at( x, y ) + lumaOffset );
        samples[5] = cccmModel.nonlinear( refLumaBlk1.at( x, y ) + lumaOffset );
        samples[6] = cccmModel.nonlinear( refLumaBlk2.at( x, y ) + lumaOffset );
        samples[7] = ( y + refSizeY + CCCM_LOC_OFFSET ) << CCCM_LOC_SHIFT; // Y coordinate
        samples[8] = ( x + refSizeX + CCCM_LOC_OFFSET ) << CCCM_LOC_SHIFT; // X coordinate
        samples[9] = cccmModel.bias();

        piPred.at( x >> chromaScaleX, y >> chromaScaleY ) = ClipPel<Pel>( cccmModel.convolve( samples ) + offset, clpRng );
      }
    }
  }
  else if( ( type & CCP_TYPE_MDFCCCM ) && pu.curCand.cccmMultiFilterIdx == 2 )
  {
    for( int y = 0; y < refLumaBlk.height; y += stepY )
    {
      for( int x = 0; x < refLumaBlk.width; x += stepX )
      {
        if( modelId == 1 && ( refLumaBlk.at( x, y ) + lumaOffset ) > modelThr )   // Model 1: Include only samples below or equal to the threshold
        {
          continue;
        }
        if( modelId == 2 && ( refLumaBlk.at( x, y ) + lumaOffset ) <= modelThr )   // Model 2: Include only samples above the threshold
        {
          continue;
        }

        // 7-tap cross
        samples[0] = refLumaBlk.at( x, y ) + lumaOffset; // C
        samples[1] = refLumaBlk.at( x - 1, y ) + lumaOffset; // W
        samples[2] = refLumaBlk.at( x + 1, y ) + lumaOffset; // E
        samples[3] = refLumaBlk1.at( x, y ) + lumaOffset; // C
        samples[4] = refLumaBlk1.at( x - 1, y ) + lumaOffset; // W
        samples[5] = refLumaBlk1.at( x + 1, y ) + lumaOffset; // E
        samples[6] = cccmModel.nonlinear( refLumaBlk.at( x, y ) + lumaOffset );
        samples[7] = cccmModel.nonlinear( refLumaBlk.at( x - 1, y ) + lumaOffset );
        samples[8] = cccmModel.nonlinear( refLumaBlk.at( x + 1, y ) + lumaOffset );
        samples[9] = ( x + refSizeX + CCCM_LOC_OFFSET ) << CCCM_LOC_SHIFT; // X coordinate
        samples[10] = cccmModel.bias();

        piPred.at( x >> chromaScaleX, y >> chromaScaleY ) = ClipPel<Pel>( cccmModel.convolve( samples ) + offset, clpRng );
      }
    }
  }
  else if( ( type & CCP_TYPE_MDFCCCM ) && pu.curCand.cccmMultiFilterIdx == 3 )
  {
    for( int y = 0; y < refLumaBlk.height; y += stepY )
    {
      for( int x = 0; x < refLumaBlk.width; x += stepX )
      {
        if( modelId == 1 && ( refLumaBlk.at( x, y ) + lumaOffset ) > modelThr )   // Model 1: Include only samples below or equal to the threshold
        {
          continue;
        }
        if( modelId == 2 && ( refLumaBlk.at( x, y ) + lumaOffset ) <= modelThr )   // Model 2: Include only samples above the threshold
        {
          continue;
        }

        // 7-tap cross
        samples[0] = refLumaBlk.at( x, y ) + lumaOffset; // C
        samples[1] = refLumaBlk.at( x + 1, y - 1 ) + lumaOffset; // EN
        samples[2] = refLumaBlk.at( x - 1, y + 1 ) + lumaOffset; // WS
        samples[3] = refLumaBlk3.at( x, y ) + lumaOffset; // C
        samples[4] = refLumaBlk3.at( x + 1, y - 1 ) + lumaOffset; // EN
        samples[5] = refLumaBlk3.at( x - 1, y + 1 ) + lumaOffset; // WS
        samples[6] = cccmModel.nonlinear( refLumaBlk.at( x, y ) + lumaOffset );
        samples[7] = cccmModel.nonlinear( refLumaBlk.at( x + 1, y - 1 ) + lumaOffset );
        samples[8] = cccmModel.nonlinear( refLumaBlk.at( x - 1, y + 1 ) + lumaOffset );
        samples[9] = ( y + refSizeY + CCCM_LOC_OFFSET ) << CCCM_LOC_SHIFT; // Y coordinate
        samples[10] = cccmModel.bias();

        piPred.at( x >> chromaScaleX, y >> chromaScaleY ) = ClipPel<Pel>( cccmModel.convolve( samples ) + offset, clpRng );
      }
    }
  }
  else
  {
    THROW("Invalid type");
  }
}

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
int IntraPrediction::xGetCostCCPFusion(const PredictionUnit& pu, const ComponentID compID, const CompArea& chromaArea, int candIdx0, int candIdx1)
{
  const SizeType cWidth = chromaArea.width;
  const SizeType cHeight = chromaArea.height;

  CodingStructure  &cs = *(pu.cs);
  const CodingUnit &cu = *(pu.cu);

  const bool aboveAvailable = cu.cs->getCU(cu.blocks[compID].pos().offset(0, -1), toChannelType(compID)) ? true : false;
  const bool leftAvailable = cu.cs->getCU(cu.blocks[compID].pos().offset(-1, 0), toChannelType(compID)) ? true : false;

  Pel *curChroma0;

  PelBuf chromaReco = cs.picture->getRecoBuf(chromaArea);
  int maxSize = std::max(cWidth, cHeight);
  PelBuf predBuf0(compID == COMPONENT_Cb ? m_ccpFusionTempCb[candIdx0] : m_ccpFusionTempCr[candIdx0], maxSize, Size(maxSize, 2));
  PelBuf predBuf1(compID == COMPONENT_Cb ? m_ccpFusionTempCb[candIdx1] : m_ccpFusionTempCr[candIdx1], maxSize, Size(maxSize, 2));

  Pel      *curChromaBuf = chromaReco.buf;
  const ptrdiff_t curStride = chromaReco.stride;

  int sad = 0;
  if (aboveAvailable)
  {
    curChroma0 = curChromaBuf - curStride;
    for (int pos = 0; pos < cWidth; pos++)
    {
      Pel predChroma = (predBuf0.at(pos, 0) + predBuf1.at(pos, 0) + 1) >> 1;
      sad += abs(curChroma0[pos] - predChroma);
    }
  }

  if (leftAvailable)
  {
    curChroma0 = curChromaBuf - 1;
    for (int pos = 0; pos < cHeight; pos++)
    {
      Pel predChroma = (predBuf0.at(pos, 1) + predBuf1.at(pos, 1) + 1) >> 1;
      sad += abs(curChroma0[pos * curStride] - predChroma);
    }
  }

  return sad;
}
#endif

template <const bool updateOffsets>
int  IntraPrediction::xUpdateOffsetsAndGetCostCCLM(const PredictionUnit &pu, const ComponentID compID, const CompArea &chromaArea,CclmModel &cclmModel, int modelNum, int glmIdc
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  , int candIdx
#endif
)
{
  int    srcStride = 0;
  PelBuf temp;

  if (glmIdc > 0)
  {
    Pel *glmTemp = m_glmTemp[glmIdc];
    srcStride    = 2 * MAX_CU_SIZE + 1;
    temp         = PelBuf(glmTemp + srcStride + 1, srcStride, Size(chromaArea));
  }
  else
  {
    srcStride = MAX_CU_SIZE + 1;
    temp      = PelBuf(m_piTemp + srcStride + 1, srcStride, Size(chromaArea));
  }

  const SizeType cWidth  = chromaArea.width;
  const SizeType cHeight = chromaArea.height;

  CodingStructure  &cs = *(pu.cs);
  const CodingUnit &cu = *(pu.cu);

  const bool aboveAvailable = cu.cs->getCU(cu.blocks[compID].pos().offset(0, -1), toChannelType(compID)) ? true : false;
  const bool leftAvailable  = cu.cs->getCU(cu.blocks[compID].pos().offset(-1, 0), toChannelType(compID)) ? true : false;

  Pel *srcColor0, *curChroma0;

  srcColor0 = temp.bufAt(0, 0);

  PelBuf chromaReco = cs.picture->getRecoBuf(chromaArea);
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  int maxSize = std::max(cWidth, cHeight);
  PelBuf predBuf(compID == COMPONENT_Cb ? m_ccpFusionTempCb[candIdx] : m_ccpFusionTempCr[candIdx], maxSize, Size(maxSize, 2));
#endif

  Pel      *curChromaBuf = chromaReco.buf;
  const int curStride    = (int)chromaReco.stride;

  int sad = 0;
  int totalOffset[2] = { 0, 0 };
  int count[2] = { 0, 0 };

  if( aboveAvailable )
  {
    curChroma0 = curChromaBuf - curStride;
    Pel *src = srcColor0 - srcStride;
    Pel predChroma;
    for( int pos = 0; pos < cWidth; pos++ )
    {
      if( modelNum == 2 && src[pos] > cclmModel.yThres )
      {
        predChroma = rightShift( cclmModel.a2 * src[pos], cclmModel.shift2 ) + cclmModel.b2;
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        predBuf.at(pos, 0) = predChroma;
#endif

        if( updateOffsets )
        {
          totalOffset[1] += curChroma0[pos] - predChroma;
          count[1]++;
        }
      }
      else
      {
        predChroma = rightShift( cclmModel.a * src[pos], cclmModel.shift ) + cclmModel.b;
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        predBuf.at(pos, 0) = predChroma;
#endif

        if( updateOffsets )
        {
          totalOffset[0] += curChroma0[pos] - predChroma;
          count[0]++;
        }
      }
      sad += abs( curChroma0[pos] - predChroma );
    }
  }

  if( leftAvailable )
  {
    curChroma0 = curChromaBuf - 1;
    Pel *src = srcColor0 - 1;

    Pel predChroma;
    for( int pos = 0; pos < cHeight; pos++ )
    {
      if( modelNum == 2 && src[pos * srcStride] > cclmModel.yThres )
      {
        predChroma = rightShift( cclmModel.a2 * src[pos * srcStride], cclmModel.shift2 ) + cclmModel.b2;
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        predBuf.at(pos, 1) = predChroma;
#endif

        if( updateOffsets )
        {
          totalOffset[1] += curChroma0[pos * curStride] - predChroma;
          count[1]++;
        }
      }
      else
      {
        predChroma = rightShift( cclmModel.a * src[pos * srcStride], cclmModel.shift ) + cclmModel.b;
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        predBuf.at(pos, 1) = predChroma;
#endif

        if( updateOffsets )
        {
          totalOffset[0] += curChroma0[pos * curStride] - predChroma;
          count[0]++;
        }
      }
      sad += abs( curChroma0[pos * curStride] - predChroma );
    }
  }

  if( updateOffsets )
  {
    if( count[0] )
    {
      cclmModel.b += PU::getMeanValue( totalOffset[0], count[0] );   // totalOffset[0] / count[0];
    }

    if( modelNum == 2 && count[1] )
    {
      cclmModel.b2 += PU::getMeanValue( totalOffset[1], count[1] );   //totalOffset[1] / count[1];
    }
  }

  return sad;
}

template <const bool updateOffsets>
int IntraPrediction::xUpdateOffsetsAndGetCostCCCM(const PredictionUnit &pu, const ComponentID compID,
                                  const CompArea &chromaArea, CccmModel cccmModel[2],
                                  int modelThr, int lumaOffset, int chromaOffset[2], int type
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  , int candIdx
#endif
                                , int refSizeX, int refSizeY, const int cccmMultiFilterIdx)
{
  const ClpRng &clpRng(pu.cu->cs->slice->clpRng(compID));

  CHECK(compID != chromaArea.compID, "Invalid component ID");

  Pel* samples = m_samples;

  CPelBuf refLumaBlk;
  CPelBuf refLumaBlk1, refLumaBlk2, refLumaBlk3;

  if( pu.cccmMultiFilterIdx == 1 )
  {
    refLumaBlk = xCccmGetLumaPuBuf( pu, &refLumaBlk1, &refLumaBlk3, &refLumaBlk2 );
  }
  else if( pu.cccmMultiFilterIdx > 1 )
  {
    refLumaBlk = xCccmGetLumaPuBuf( pu, pu.cccmMultiFilterIdx == 2 ? &refLumaBlk1 : &refLumaBlk3 );
  }
  else{
    refLumaBlk = xCccmGetLumaPuBuf(pu);
  }

  const SizeType cWidth  = chromaArea.width;
  const SizeType cHeight = chromaArea.height;

  CodingStructure  &cs = *(pu.cs);
  const CodingUnit &cu = *(pu.cu);

  const bool aboveAvailable = cu.cs->getCU(cu.blocks[compID].pos().offset(0, -1), toChannelType(compID)) ? true : false;
  const bool leftAvailable  = cu.cs->getCU(cu.blocks[compID].pos().offset(-1, 0), toChannelType(compID)) ? true : false;

  PelBuf chromaReco = cs.picture->getRecoBuf(chromaArea);
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  int maxSize = std::max(cWidth, cHeight);
  PelBuf predBuf(compID == COMPONENT_Cb ? m_ccpFusionTempCb[candIdx] : m_ccpFusionTempCr[candIdx], maxSize, Size(maxSize, 2));
#endif

  const Pel *curChromaBuf[2] = { nullptr, }, *srcBuf[2] = { nullptr, };
  int curStrideBuf[2] = { 0, }, srcStrideBuf[2] = { 0, };
  int sad = 0, start = 0, end = 0, posEnd[2] = { 0, }, step[2] = { 0, };
  const int srcStride = (int)refLumaBlk.stride;

  int totalOffset[2] = { 0, 0 };
  int count[2] = { 0, 0 };

  const int chromaScaleX = getChannelTypeScaleX( ChannelType::CHROMA, pu.cu->slice->getSPS()->getChromaFormatIdc() );
  const int chromaScaleY = getChannelTypeScaleY( ChannelType::CHROMA, pu.cu->slice->getSPS()->getChromaFormatIdc() );
  const int stepX = 1 << chromaScaleX;
  const int stepY = 1 << chromaScaleY;

  Pel predChroma;

  if( aboveAvailable )
  {
    curChromaBuf[0] = chromaReco.bufAt( 0, -1 );
    srcBuf[0] = refLumaBlk.bufAt( 0, -1 );
    curStrideBuf[0] = 1;
    srcStrideBuf[0] = 1;
    posEnd[0] = cWidth;
    step[0] = stepX;
    start = 0;
    end = 1;
  }

  if( leftAvailable )
  {
    curChromaBuf[1] = chromaReco.bufAt( -1, 0 );
    srcBuf[1] = refLumaBlk.bufAt( -1, 0 );
    curStrideBuf[1] = (int)chromaReco.stride;
    srcStrideBuf[1] = srcStride;
    posEnd[1] = cHeight;
    step[1] = stepY;
    start += !aboveAvailable;
    end = 2;
  }

  for( int i = start; i < end; i++ )
  {
    const Pel* curChroma0 = curChromaBuf[i];
    const Pel* src = srcBuf[i];
    const int curStride = curStrideBuf[i];

    if( type & CCP_TYPE_CCCM )
    {
      for( int pos = 0; pos < posEnd[i]; pos++, src += srcStrideBuf[i] )
      {
        samples[0] = *src + lumaOffset;                 // C
        samples[1] = *( src - srcStride ) + lumaOffset;   // N
        samples[2] = *( src + srcStride ) + lumaOffset;   // S
        samples[3] = *( src - 1 ) + lumaOffset;           // W
        samples[4] = *( src + 1 ) + lumaOffset;           // E
        samples[5] = cccmModel[0].nonlinear( *src + lumaOffset );
        samples[6] = cccmModel[0].bias();

#if MMLM
        if( ( type & CCP_TYPE_MMLM ) && *src + lumaOffset > modelThr )
        {
          if( updateOffsets )
          {
            predChroma = cccmModel[1].convolve( samples );
            totalOffset[1] += curChroma0[pos * curStride] - predChroma;
            count[1]++;
          }
          else
          {
            predChroma = cccmModel[1].convolve( samples ) + chromaOffset[1];
          }
        }
        else
#endif
        {
          if( updateOffsets )
          {
            predChroma = cccmModel[0].convolve( samples );
            totalOffset[0] += curChroma0[pos * curStride] - predChroma;
            count[0]++;
          }
          else
          {
            predChroma = cccmModel[0].convolve( samples ) + chromaOffset[0];
          }
        }

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        predBuf.at(pos, i) = ClipPel<Pel>(predChroma, clpRng);
        sad += abs(curChroma0[pos * curStride] - predBuf.at(pos, i));
#else
        predChroma = ClipPel<Pel>( predChroma, clpRng );
        sad += abs( curChroma0[pos * curStride] - predChroma );
#endif
      }
    }
    else if( type & CCP_TYPE_NSCCCM )
    {
      const int stride = step[i] * srcStrideBuf[i];
      const Pel *src0 = i ? refLumaBlk.bufAt( -stepX, 0 ) : refLumaBlk.bufAt( 0, -stepY );
      const Pel *src1 = i ? refLumaBlk.bufAt( -stepX, 1 ) : refLumaBlk.bufAt( 0, -stepY + 1 );

      for( int pos = 0; pos < posEnd[i]; pos++ )
      {
        samples[0] = src0[0] + lumaOffset;
        samples[1] = src0[-1] + lumaOffset;
        samples[2] = src0[1] + lumaOffset;
        samples[3] = src1[0] + lumaOffset;
        samples[4] = src1[-1] + lumaOffset;
        samples[5] = src1[1] + lumaOffset;
        samples[6] = cccmModel[0].nonlinear( src0[0] + lumaOffset );
        samples[7] = cccmModel[0].nonlinear( src1[0] + lumaOffset );
        samples[8] = cccmModel[0].nonlinear( src0[1] + lumaOffset );
        samples[9] = cccmModel[0].nonlinear( src0[-1] + lumaOffset );
        samples[10] = cccmModel[0].bias();

#if MMLM
        if( ( type & CCP_TYPE_MMLM ) && src0[0] + lumaOffset > modelThr )
        {
          if( updateOffsets )
          {
            predChroma = cccmModel[1].convolve( samples );
            totalOffset[1] += curChroma0[pos * curStride] - predChroma;
            count[1]++;
          }
          else
          {
            predChroma = cccmModel[1].convolve( samples ) + chromaOffset[1];
          }
        }
        else
#endif
        {
          if( updateOffsets )
          {
            predChroma = cccmModel[0].convolve( samples );
            totalOffset[0] += curChroma0[pos * curStride] - predChroma;
            count[0]++;
          }
          else
          {
            predChroma = cccmModel[0].convolve( samples ) + chromaOffset[0];
          }
        }

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        predBuf.at(pos, i) = ClipPel<Pel>(predChroma, clpRng);
        sad += abs(curChroma0[pos * curStride] - predBuf.at(pos, i));
#else
        predChroma = ClipPel<Pel>( predChroma, clpRng );
        sad += abs( curChroma0[pos * curStride] - predChroma );
#endif

        src0 += stride;
        src1 += stride;
      }
    }
    else if( ( type & CCP_TYPE_MDFCCCM ) && cccmMultiFilterIdx == 1 )
    {
      for( int pos = 0; pos < posEnd[i]; pos++ )
      {
        Position p = Position( ( i ? -1 : pos ), ( i ? pos : -1 ) );

        samples[0] = refLumaBlk.at( p ) + lumaOffset; // C
        samples[1] = refLumaBlk1.at( p ) + lumaOffset; // W
        samples[2] = refLumaBlk2.at( p ) + lumaOffset; // E
        samples[3] = refLumaBlk3.at( p ) + lumaOffset;
        samples[4] = cccmModel[0].nonlinear( refLumaBlk.at( p ) + lumaOffset );
        samples[5] = cccmModel[0].nonlinear( refLumaBlk1.at( p ) + lumaOffset );
        samples[6] = cccmModel[0].nonlinear( refLumaBlk2.at( p ) + lumaOffset );
        samples[7] = ( p.y + refSizeY + CCCM_LOC_OFFSET ) << CCCM_LOC_SHIFT; // Y coordinate
        samples[8] = ( p.x + refSizeX + CCCM_LOC_OFFSET ) << CCCM_LOC_SHIFT; // X coordinate
        samples[9] = cccmModel[0].bias();

#if MMLM
        if( ( type & CCP_TYPE_MMLM ) && refLumaBlk.at( p ) + lumaOffset > modelThr )
        {
          if( updateOffsets )
          {
            predChroma = cccmModel[1].convolve( samples );
            totalOffset[1] += curChroma0[pos * curStride] - predChroma;
            count[1]++;
          }
          else
          {
            predChroma = cccmModel[1].convolve( samples ) + chromaOffset[1];
          }
        }
        else
#endif
        {
          if( updateOffsets )
          {
            predChroma = cccmModel[0].convolve( samples );
            totalOffset[0] += curChroma0[pos * curStride] - predChroma;
            count[0]++;
          }
          else
          {
            predChroma = cccmModel[0].convolve( samples ) + chromaOffset[0];
          }
        }

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        predBuf.at(pos, i) = ClipPel<Pel>(predChroma, clpRng);
        sad += abs(curChroma0[pos * curStride] - predBuf.at(pos, i));
#else
        predChroma = ClipPel<Pel>( predChroma, clpRng );
        sad += abs( curChroma0[pos * curStride] - predChroma );
#endif
      }
    }
    else if( ( type & CCP_TYPE_MDFCCCM ) && cccmMultiFilterIdx == 2 )
    {
      const Pel* src0 = i ? refLumaBlk.bufAt( 0, 0 ) : refLumaBlk.bufAt( 1, -1 );
      const Pel* src1 = i ? refLumaBlk1.bufAt( 0, 0 ) : refLumaBlk1.bufAt( 1, -1 );

      const int stride0 = srcStrideBuf[i];
      const int stride1 = i ? (int)refLumaBlk1.stride : 1;

      for( int pos = 0; pos < posEnd[i]; pos++ )
      {
        samples[0] = src0[-1] + lumaOffset; // C
        samples[1] = src0[-2] + lumaOffset; // W
        samples[2] = src0[0] + lumaOffset; // E
        samples[3] = src1[-1] + lumaOffset; // C
        samples[4] = src1[-2] + lumaOffset; // W
        samples[5] = src1[0] + lumaOffset; // E
        samples[6] = cccmModel[0].nonlinear( src0[-1] + lumaOffset );
        samples[7] = cccmModel[0].nonlinear( src0[-2] + lumaOffset );
        samples[8] = cccmModel[0].nonlinear( src0[0] + lumaOffset );
        samples[9] = ( ( i ? -1 : pos ) + refSizeX + CCCM_LOC_OFFSET ) << CCCM_LOC_SHIFT; // X coordinate
        samples[10] = cccmModel[0].bias();

#if MMLM
        if( ( type & CCP_TYPE_MMLM ) && src0[-1] + lumaOffset > modelThr )
        {
          if( updateOffsets )
          {
            predChroma = cccmModel[1].convolve( samples );
            totalOffset[1] += curChroma0[pos * curStride] - predChroma;
            count[1]++;
          }
          else
          {
            predChroma = cccmModel[1].convolve( samples ) + chromaOffset[1];
          }
        }
        else
#endif
        {
          if( updateOffsets )
          {
            predChroma = cccmModel[0].convolve( samples );
            totalOffset[0] += curChroma0[pos * curStride] - predChroma;
            count[0]++;
          }
          else
          {
            predChroma = cccmModel[0].convolve( samples ) + chromaOffset[0];
          }
        }

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        predBuf.at(pos, i) = ClipPel<Pel>(predChroma, clpRng);
        sad += abs(curChroma0[pos * curStride] - predBuf.at(pos, i));
#else
        predChroma = ClipPel<Pel>( predChroma, clpRng );
        sad += abs( curChroma0[pos * curStride] - predChroma );
#endif

        src0 += stride0;
        src1 += stride1;
      }
    }
    else if( ( type & CCP_TYPE_MDFCCCM ) && cccmMultiFilterIdx == 3 )
    {
      const Pel* src0[3] = { i ?  refLumaBlk.bufAt( -1, 0 ) :  refLumaBlk.bufAt( 0, -1 ), i ?  refLumaBlk.bufAt( 0, -1 ) :  refLumaBlk.bufAt( 1, -2 ), i ?  refLumaBlk.bufAt( -2, 1 ) :  refLumaBlk.bufAt( -1, 0 ) };
      const Pel* src1[3] = { i ? refLumaBlk3.bufAt( -1, 0 ) : refLumaBlk3.bufAt( 0, -1 ), i ? refLumaBlk3.bufAt( 0, -1 ) : refLumaBlk3.bufAt( 1, -2 ), i ? refLumaBlk3.bufAt( -2, 1 ) : refLumaBlk3.bufAt( -1, 0 ) };

      const int stride0 = srcStrideBuf[i];
      const int stride1 = i ? (int)refLumaBlk3.stride : 1;

      for( int pos = 0; pos < posEnd[i]; pos++ )
      {
        samples[0] = *src0[0] + lumaOffset; // C
        samples[1] = *src0[1] + lumaOffset; // EN
        samples[2] = *src0[2] + lumaOffset; // WS
        samples[3] = *src1[0] + lumaOffset; // C
        samples[4] = *src1[1] + lumaOffset; // EN
        samples[5] = *src1[2] + lumaOffset; // WS
        samples[6] = cccmModel[0].nonlinear( *src0[0] + lumaOffset );
        samples[7] = cccmModel[0].nonlinear( *src0[1] + lumaOffset );
        samples[8] = cccmModel[0].nonlinear( *src0[2] + lumaOffset );
        samples[9] = ( ( i ? pos : -1 ) + refSizeY + CCCM_LOC_OFFSET ) << CCCM_LOC_SHIFT; // Y coordinate
        samples[10] = cccmModel[0].bias();

#if MMLM
        if( ( type & CCP_TYPE_MMLM ) && *src0[0] + lumaOffset > modelThr )
        {
          if( updateOffsets )
          {
            predChroma = cccmModel[1].convolve( samples );
            totalOffset[1] += curChroma0[pos * curStride] - predChroma;
            count[1]++;
          }
          else
          {
            predChroma = cccmModel[1].convolve( samples ) + chromaOffset[1];
          }
        }
        else
#endif
        {
          if( updateOffsets )
          {
            predChroma = cccmModel[0].convolve( samples );
            totalOffset[0] += curChroma0[pos * curStride] - predChroma;
            count[0]++;
          }
          else
          {
            predChroma = cccmModel[0].convolve( samples ) + chromaOffset[0];
          }
        }

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        predBuf.at(pos, i) = ClipPel<Pel>(predChroma, clpRng);
        sad += abs(curChroma0[pos * curStride] - predBuf.at(pos, i));
#else
        predChroma = ClipPel<Pel>( predChroma, clpRng );
        sad += abs( curChroma0[pos * curStride] - predChroma );
#endif

        src0[0] += stride0;
        src0[1] += stride0;
        src0[2] += stride0;
        src1[0] += stride1;
        src1[1] += stride1;
        src1[2] += stride1;
      }
    }
    else
    {
      THROW( "Invalid type" );
    }
  }

  if( updateOffsets )
  {
    chromaOffset[0] = chromaOffset[1] = 0;

    if( count[0] )
    {
      chromaOffset[0] = PU::getMeanValue( totalOffset[0], count[0] );   // totalOffset[0] / count[0];
    }
    if( ( type & CCP_TYPE_MMLM ) && count[1] )
    {
      chromaOffset[1] = PU::getMeanValue( totalOffset[1], count[1] );   // totalOffset[1] / count[1];
    }
  }

  return sad;
}

template <const bool updateOffsets>
int IntraPrediction::xUpdateOffsetsAndGetCostGLM(const PredictionUnit &pu, const ComponentID compID, const CompArea &chromaArea,
                                                 CccmModel& glmModel, int glmIdc, int lumaOffset, int &chromaOffset
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  , int candIdx
#endif
)
{
  const ClpRng &clpRng(pu.cu->cs->slice->clpRng(compID));
  CHECK(compID != chromaArea.compID, "Invalid component ID");

  Pel* samples = m_samples;

  CPelBuf refLumaBlk = xGlmGetGradPuBuf(pu, chromaArea, 0);
  CPelBuf refGradBlk = xGlmGetGradPuBuf(pu, chromaArea, glmIdc);

  const SizeType cWidth  = chromaArea.width;
  const SizeType cHeight = chromaArea.height;

  CodingStructure  &cs = *(pu.cs);
  const CodingUnit &cu = *(pu.cu);

  const bool aboveAvailable = cu.cs->getCU(cu.blocks[compID].pos().offset(0, -1), toChannelType(compID)) ? true : false;
  const bool leftAvailable  = cu.cs->getCU(cu.blocks[compID].pos().offset(-1, 0), toChannelType(compID)) ? true : false;

  const Pel *srcColor0, *srcColor1, *curChroma0;

  srcColor0      = refGradBlk.bufAt(0, 0);
  int srcStride0 = (int)refGradBlk.stride;
  srcColor1      = refLumaBlk.bufAt(0, 0);
  int srcStride1 = (int)refLumaBlk.stride;

  PelBuf chromaReco = cs.picture->getRecoBuf(chromaArea);
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  int maxSize = std::max(cWidth, cHeight);
  PelBuf predBuf(compID == COMPONENT_Cb ? m_ccpFusionTempCb[candIdx] : m_ccpFusionTempCr[candIdx], maxSize, Size(maxSize, 2));
#endif

  Pel      *curChromaBuf = chromaReco.buf;
  const int curStride    = (int)chromaReco.stride;

  int sad = 0;
  int totalOffset = 0;
  int count = 0;

  if (aboveAvailable)
  {
    curChroma0      = curChromaBuf - curStride;
    const Pel *src0 = srcColor0 - srcStride0;
    const Pel *src1 = srcColor1 - srcStride1;

    for( int pos = 0; pos < cWidth; pos++, src0++, src1++ )
    {
      samples[0] = *src0;                // luma gradient
      samples[1] = *src1 + lumaOffset;   // luma value
      samples[2] = glmModel.bias();

      if( updateOffsets )
      {
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        predBuf.at(pos, 0) = glmModel.convolve(samples);
        totalOffset += curChroma0[pos] - predBuf.at(pos, 0);
#else
        Pel predChroma = glmModel.convolve( samples );
        totalOffset += curChroma0[pos] - predChroma;
#endif
        count++;
      }
      else
      {
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        predBuf.at(pos, 0) = glmModel.convolve(samples) + chromaOffset;
        predBuf.at(pos, 0) = ClipPel<Pel>(predBuf.at(pos, 0), clpRng);
        sad += abs(curChroma0[pos] - predBuf.at(pos, 0));
#else
        Pel predChroma = glmModel.convolve( samples ) + chromaOffset;
        predChroma = ClipPel<Pel>( predChroma, clpRng );
        sad += abs( curChroma0[pos] - predChroma );
#endif
      }
    }
  }

  if (leftAvailable)
  {
    curChroma0 = curChromaBuf - 1;

    const Pel *src0 = srcColor0 - 1;
    const Pel *src1 = srcColor1 - 1;

    for (int pos = 0; pos < cHeight; pos++, src0 += srcStride0, src1 += srcStride1)
    {
      samples[0] = *src0;                // luma gradient
      samples[1] = *src1 + lumaOffset;   // luma value
      samples[2] = glmModel.bias();

      if( updateOffsets )
      {
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        predBuf.at(pos, 1) = glmModel.convolve(samples);
        totalOffset += curChroma0[pos * curStride] - predBuf.at(pos, 1);
#else
        Pel predChroma = glmModel.convolve( samples );
        totalOffset += curChroma0[pos * curStride] - predChroma;
#endif
        count++;
      }
      else
      {
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        predBuf.at(pos, 1) = glmModel.convolve(samples) + chromaOffset;
        predBuf.at(pos, 1) = ClipPel<Pel>(predBuf.at(pos, 1), clpRng);
        sad += abs(curChroma0[pos * curStride] - predBuf.at(pos, 1));
#else
        Pel predChroma = glmModel.convolve( samples ) + chromaOffset;
        predChroma = ClipPel<Pel>( predChroma, clpRng );
        sad += abs( curChroma0[pos * curStride] - predChroma );
#endif
      }
    }
  }

  if( updateOffsets )
  {
    chromaOffset = 0;

    if( count )
    {
      chromaOffset = PU::getMeanValue( totalOffset, count );   // totalOffset / count;
    }
  }

  return sad;
}
void IntraPrediction::xCclmApplyModel(const PredictionUnit &pu, const ComponentID compId,
                                      CccmModel& cccmModel, int modelId, int modelThr,
                                      PelBuf &piPred)
{
  const ClpRng &clpRng(pu.cu->cs->slice->clpRng(compId));
  Pel* samples = m_samples;

  CPelBuf refLumaBlk = xCccmGetLumaPuBuf(pu);

  for (int y = 0; y < refLumaBlk.height; y++)
  {
    for (int x = 0; x < refLumaBlk.width; x++)
    {
      if (modelId == 1 && refLumaBlk.at(x, y) > modelThr)   // Model 1: Include only samples below or equal to the threshold
      {
        continue;
      }
      if (modelId == 2 && refLumaBlk.at(x, y) <= modelThr)   // Model 2: Include only samples above the threshold
      {
        continue;
      }
      samples[0] = refLumaBlk.at(x, y);   // C
      samples[1] = cccmModel.bias();

#if JVET_AJ0237_INTERNAL_12BIT
      piPred.at(x, y) = ClipPel<Pel>(Pel((cccmModel.params[0] * samples[0] + cccmModel.params[1] * samples[1] + cccmModel.decimRound) >> cccmModel.decimBits), clpRng);
#else
      piPred.at(x, y) = ClipPel<Pel>(Pel((cccmModel.params[0] * samples[0] + cccmModel.params[1] * samples[1] + CCCM_DECIM_ROUND) >> CCCM_DECIM_BITS), clpRng);
#endif
    }
  }
}

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
void IntraPrediction::reorderCcpCandidates(PredictionUnit &pu, CcpModelCandidate candList[], int reorderlistSize, int* fusionList)
#else
void IntraPrediction::reorderCcpCandidates(PredictionUnit &pu, CcpModelCandidate candList[], int reorderlistSize)
#endif
{
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  int candCost[MAX_CCP_CAND_LIST_INIT_SIZE];
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  int ccpCandIndex[ MAX_CCP_CAND_LIST_INIT_SIZE ];
#endif
#else
  int candCost[MAX_CCP_CAND_LIST_SIZE];
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  int ccpCandIndex[MAX_CCP_CAND_LIST_SIZE];
#endif
#endif

  for (int i = 0; i < reorderlistSize; i++)
  {
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
    candCost[i] = xGetOneCcpCandCost(pu, candList[i], i);
    ccpCandIndex[i] = i;
#else
    candCost[i] = xGetOneCcpCandCost(pu, candList[i]);
#endif
  }

  //Inserting sorting
  for (int i = 1; i < reorderlistSize; i++)
  {
    for (int j = 0; j < i; j++)
    {
      if (candCost[i] < candCost[j])
      {
        CcpModelCandidate tmpCand = candList[i];
        int tmpCost = candCost[i];
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        int tempIndex = ccpCandIndex[i];
#endif
        for (int k = i; k > j; k--)
        {
          candList[k] = candList[k - 1];
          candCost[k] = candCost[k - 1];
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
          ccpCandIndex[k] = ccpCandIndex[k - 1];
#endif
        }
        candList[j] = tmpCand;
        candCost[j] = tmpCost;
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        ccpCandIndex[j] = tempIndex;
#endif
        break;
      }
    }
  }

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  if( ( pu.cs->pcv->isEncoder || pu.decoderDerivedNonLocalCCPFusion > 0 ) && !pu.ccpMergeAdjustFlag )
#else
  if (pu.cs->pcv->isEncoder || pu.decoderDerivedNonLocalCCPFusion > 0 )
#endif
  {
    int fusionCandCost[MAX_DDCCP_FUSION_NUM] = { MAX_INT };
    const int maxCandIdxForCcpFusion = std::min(reorderlistSize, 9);

    for (int i = 0; i < maxCandIdxForCcpFusion - 1; i++)
    {
      for (int j = i + 1; j < maxCandIdxForCcpFusion; j++)
      {
        const int sad = xGetCostCCPFusion( pu, COMPONENT_Cb, pu.Cb(), ccpCandIndex[ i ], ccpCandIndex[ j ] )
                      + xGetCostCCPFusion( pu, COMPONENT_Cr, pu.Cr(), ccpCandIndex[ i ], ccpCandIndex[ j ] );

        for (int m = 0; m < MAX_DDCCP_FUSION_NUM; m++)
        {
          if (sad < fusionCandCost[m])
          {
            for (int n = MAX_DDCCP_FUSION_NUM - 2; n >= m; n--)
            {
              const int nextIdx = n + 1;
              fusionCandCost[nextIdx] = fusionCandCost[n];
              fusionList[2 * nextIdx] = fusionList[2 * n];
              fusionList[2 * nextIdx + 1] = fusionList[2 * n + 1];
            }

            fusionCandCost[m] = sad;
            fusionList[2 * m] = i;
            fusionList[2 * m + 1] = j;

            break;
          }
        }
      }
    }
  }
#endif
}

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
int IntraPrediction::xGetOneCcpCandCost( PredictionUnit &pu, CcpModelCandidate &ccpCand, const int candIdx )
#else
int IntraPrediction::xGetOneCcpCandCost( PredictionUnit &pu, CcpModelCandidate &ccpCand )
#endif
{
  CompArea chromaArea = pu.Cb();
  int cost = 0;
  const int bitDepth = pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA);
  int offsetCb[2] = { 0, 0 };
  int offsetCr[2] = { 0, 0 };

  CHECK(ccpCand.type == CCP_TYPE_NONE, "CCP model with no type")
  {
    if (ccpCand.type & CCP_TYPE_CCCM)
    {
      int lumaOffset = m_cccmLumaOffset - ccpCand.lumaOffset;
      int refSizeX = ccpCand.corOffX;
      int refSizeY = ccpCand.corOffY;

      CccmModel cccmModelCb[2] = { CccmModel( CCCM_NUM_PARAMS, bitDepth ), CccmModel( CCCM_NUM_PARAMS, bitDepth ) };
      CccmModel cccmModelCr[2] = { CccmModel( CCCM_NUM_PARAMS, bitDepth ), CccmModel( CCCM_NUM_PARAMS, bitDepth ) };

      PU::ccpParamsToCccmModel(ccpCand, cccmModelCb, cccmModelCr);

      cost += xUpdateOffsetsAndGetCostCCCM<false>(pu, COMPONENT_Cb, pu.Cb(), cccmModelCb, ccpCand.yThres, lumaOffset, offsetCb, ccpCand.type
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        , candIdx
#endif
        , refSizeX, refSizeY);
      cost += xUpdateOffsetsAndGetCostCCCM<false>(pu, COMPONENT_Cr, pu.Cr(), cccmModelCr, ccpCand.yThres, lumaOffset, offsetCr, ccpCand.type
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        , candIdx
#endif
        , refSizeX, refSizeY);
    }
    else if (ccpCand.type & (CCP_TYPE_MDFCCCM))
    {
      pu.cccmMultiFilterIdx = ccpCand.cccmMultiFilterIdx;
      int lumaOffset = m_cccmLumaOffset - ccpCand.lumaOffset;
      int refSizeX = ccpCand.corOffX;
      int refSizeY = ccpCand.corOffY;

      if (ccpCand.cccmMultiFilterIdx == 1)
      {
        CccmModel cccmModelCb[2] = { CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS, bitDepth ), CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS, bitDepth) };
        CccmModel cccmModelCr[2] = { CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS, bitDepth ), CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS, bitDepth) };

        PU::ccpParamsToCccmModel(ccpCand, cccmModelCb, cccmModelCr);

        cost += xUpdateOffsetsAndGetCostCCCM<false>(pu, COMPONENT_Cb, pu.Cb(), cccmModelCb, ccpCand.yThres, lumaOffset, offsetCb, ccpCand.type
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
          , candIdx
#endif
          , refSizeX, refSizeY, ccpCand.cccmMultiFilterIdx );
        cost += xUpdateOffsetsAndGetCostCCCM<false>(pu, COMPONENT_Cr, pu.Cr(), cccmModelCr, ccpCand.yThres, lumaOffset, offsetCr, ccpCand.type
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
          , candIdx
#endif
          , refSizeX, refSizeY, ccpCand.cccmMultiFilterIdx );
      }
      else
      {
        CHECK(ccpCand.cccmMultiFilterIdx != 2 && ccpCand.cccmMultiFilterIdx != 3, "Unexpected cccmMultiFilterIdx");

        CccmModel cccmModelCb[2] = { CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS2, bitDepth), CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS2, bitDepth) };
        CccmModel cccmModelCr[2] = { CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS2, bitDepth), CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS2, bitDepth) };

        PU::ccpParamsToCccmModel(ccpCand, cccmModelCb, cccmModelCr);

        cost += xUpdateOffsetsAndGetCostCCCM<false>(pu, COMPONENT_Cb, pu.Cb(), cccmModelCb, ccpCand.yThres, lumaOffset, offsetCb, ccpCand.type
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
          , candIdx
#endif
          , refSizeX, refSizeY, ccpCand.cccmMultiFilterIdx );
        cost += xUpdateOffsetsAndGetCostCCCM<false>(pu, COMPONENT_Cr, pu.Cr(), cccmModelCr, ccpCand.yThres, lumaOffset, offsetCr, ccpCand.type
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
          , candIdx
#endif
          , refSizeX, refSizeY, ccpCand.cccmMultiFilterIdx );
      }

      pu.cccmMultiFilterIdx = 0;
    }
    else if (ccpCand.type & CCP_TYPE_NSCCCM)
    {
      int lumaOffset = m_cccmLumaOffset - ccpCand.lumaOffset;
      pu.cccmNoSubFlag = 1;

      CccmModel cccmModelCb[2] = { CccmModel( CCCM_NO_SUB_NUM_PARAMS, bitDepth ), CccmModel( CCCM_NO_SUB_NUM_PARAMS, bitDepth ) };
      CccmModel cccmModelCr[2] = { CccmModel( CCCM_NO_SUB_NUM_PARAMS, bitDepth ), CccmModel( CCCM_NO_SUB_NUM_PARAMS, bitDepth ) };

      PU::ccpParamsToCccmModel(ccpCand, cccmModelCb, cccmModelCr);

      cost += xUpdateOffsetsAndGetCostCCCM<false>(pu, COMPONENT_Cb, pu.Cb(), cccmModelCb, ccpCand.yThres, lumaOffset, offsetCb, ccpCand.type
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        , candIdx
#endif
        );
      cost += xUpdateOffsetsAndGetCostCCCM<false>(pu, COMPONENT_Cr, pu.Cr(), cccmModelCr, ccpCand.yThres, lumaOffset, offsetCr, ccpCand.type
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        , candIdx
#endif
        );

      pu.cccmNoSubFlag = 0;
    }
    else if (ccpCand.type & (CCP_TYPE_CCLM | CCP_TYPE_GLM0123))
    {
      CPelBuf temp;
      int     lumaStride;

      if (ccpCand.type & CCP_TYPE_GLM0123)
      {
        Pel *glmTemp = m_glmTemp[ccpCand.glmIdc];
        lumaStride   = 2 * MAX_CU_SIZE + 1;
        temp         = PelBuf(glmTemp + lumaStride + 1, lumaStride, Size(chromaArea));
      }
      else
      {
        lumaStride = MAX_CU_SIZE + 1;
        temp       = PelBuf(m_piTemp + lumaStride + 1, lumaStride, Size(chromaArea));
      }

      CclmModel cclmModels;
      PU::ccpParamsToCclmModel(COMPONENT_Cb, ccpCand, cclmModels);
      cost += xUpdateOffsetsAndGetCostCCLM<false>(pu, COMPONENT_Cb, pu.Cb(), cclmModels, 1, ccpCand.glmIdc
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        , candIdx
#endif
        );
      PU::ccpParamsToCclmModel(COMPONENT_Cr, ccpCand, cclmModels);
      cost += xUpdateOffsetsAndGetCostCCLM<false>(pu, COMPONENT_Cr, pu.Cr(), cclmModels, 1, ccpCand.glmIdc
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        , candIdx
#endif
        );
    }
    else if (ccpCand.type & CCP_TYPE_GLM4567)
    {
      int glmIdc       = ccpCand.glmIdc;
      int chromaOffset = 0;
      int lumaOffset = m_glmLumaOffset - ccpCand.lumaOffset;
      CccmModel glmModel( GLM_NUM_PARAMS, bitDepth );
      PU::ccpParamsToGlmModel(COMPONENT_Cb, ccpCand, glmModel);
      cost += xUpdateOffsetsAndGetCostGLM<false>(pu, COMPONENT_Cb, pu.Cb(), glmModel, glmIdc, lumaOffset, chromaOffset
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        , candIdx
#endif
        );
      PU::ccpParamsToGlmModel(COMPONENT_Cr, ccpCand, glmModel);
      cost += xUpdateOffsetsAndGetCostGLM<false>(pu, COMPONENT_Cr, pu.Cr(), glmModel, glmIdc, lumaOffset, chromaOffset
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        , candIdx
#endif
        );
    }
    else
    {
      THROW("Invalid type!");
    }
  }
  return cost;
}

void IntraPrediction::predCcpCandidate( const PredictionUnit& pu, PelBuf& predCb, PelBuf& predCr )
{
  const int bitDepth = pu.cu->slice->getSPS()->getBitDepth( ChannelType::LUMA );
  if( pu.idxIntraCcpMerge )
  {
    CompArea                   chromaArea = pu.Cb();
    int                        cWidth = chromaArea.width;
    int                        cHeight = chromaArea.height;
    CccmModel cccmModelCb[ 2 ] = { CccmModel( CCCM_NUM_PARAMS, bitDepth ), CccmModel( CCCM_NUM_PARAMS, bitDepth ) };
    CccmModel cccmModelCr[ 2 ] = { CccmModel( CCCM_NUM_PARAMS, bitDepth ), CccmModel( CCCM_NUM_PARAMS, bitDepth ) };

    CHECK( pu.curCand.type == CCP_TYPE_NONE, "CCP model with no type" )
    if( pu.curCand.type & CCP_TYPE_CCCM )
    {
      int lumaOffset = m_cccmLumaOffset - pu.curCand.lumaOffset;
      int refSizeX = pu.curCand.corOffX;
      int refSizeY = pu.curCand.corOffY;
      int offsetCb[ 2 ] = { 0, 0 };
      int offsetCr[ 2 ] = { 0, 0 };

      PU::ccpParamsToCccmModel( pu.curCand, cccmModelCb, cccmModelCr );

      if( !( pu.curCand.type & CCP_TYPE_MMLM ) )
      {
        xCccmApplyModelOffset( pu, COMPONENT_Cb, cccmModelCb[ 0 ], 0, 0, predCb, lumaOffset, offsetCb, pu.curCand.type, refSizeX, refSizeY );
        xCccmApplyModelOffset( pu, COMPONENT_Cr, cccmModelCr[ 0 ], 0, 0, predCr, lumaOffset, offsetCr, pu.curCand.type, refSizeX, refSizeY );
      }
      else
      {
        // Multimode case
        int modelThr = pu.curCand.yThres;
        xCccmApplyModelOffset( pu, COMPONENT_Cb, cccmModelCb[ 0 ], 1, modelThr, predCb, lumaOffset, offsetCb, pu.curCand.type, refSizeX, refSizeY );
        xCccmApplyModelOffset( pu, COMPONENT_Cr, cccmModelCr[ 0 ], 1, modelThr, predCr, lumaOffset, offsetCr, pu.curCand.type, refSizeX, refSizeY );

        xCccmApplyModelOffset( pu, COMPONENT_Cb, cccmModelCb[ 1 ], 2, modelThr, predCb, lumaOffset, offsetCb, pu.curCand.type, refSizeX, refSizeY );
        xCccmApplyModelOffset( pu, COMPONENT_Cr, cccmModelCr[ 1 ], 2, modelThr, predCr, lumaOffset, offsetCr, pu.curCand.type, refSizeX, refSizeY );
      }
    }
    else if( pu.curCand.type & CCP_TYPE_NSCCCM )
    {
      CccmModel nscccmModelCb[ 2 ] = { CccmModel( CCCM_NO_SUB_NUM_PARAMS, bitDepth ), CccmModel( CCCM_NO_SUB_NUM_PARAMS, bitDepth ) };
      CccmModel nscccmModelCr[ 2 ] = { CccmModel( CCCM_NO_SUB_NUM_PARAMS, bitDepth ), CccmModel( CCCM_NO_SUB_NUM_PARAMS, bitDepth ) };
      int lumaOffset = m_cccmLumaOffset - pu.curCand.lumaOffset;
      const_cast< PredictionUnit& >( pu ).cccmNoSubFlag = 1;
      int offsetCb[ 2 ] = { 0, 0 };
      int offsetCr[ 2 ] = { 0, 0 };

      PU::ccpParamsToCccmModel( pu.curCand, nscccmModelCb, nscccmModelCr );

      if( !( pu.curCand.type & CCP_TYPE_MMLM ) )
      {
        xCccmApplyModelOffset( pu, COMPONENT_Cb, nscccmModelCb[ 0 ], 0, 0, predCb, lumaOffset, offsetCb, pu.curCand.type );
        xCccmApplyModelOffset( pu, COMPONENT_Cr, nscccmModelCr[ 0 ], 0, 0, predCr, lumaOffset, offsetCr, pu.curCand.type );
      }
      else
      {
        // Multimode case
        int modelThr = pu.curCand.yThres;
        xCccmApplyModelOffset( pu, COMPONENT_Cb, nscccmModelCb[ 0 ], 1, modelThr, predCb, lumaOffset, offsetCb, pu.curCand.type );
        xCccmApplyModelOffset( pu, COMPONENT_Cr, nscccmModelCr[ 0 ], 1, modelThr, predCr, lumaOffset, offsetCr, pu.curCand.type );

        xCccmApplyModelOffset( pu, COMPONENT_Cb, nscccmModelCb[ 1 ], 2, modelThr, predCb, lumaOffset, offsetCb, pu.curCand.type );
        xCccmApplyModelOffset( pu, COMPONENT_Cr, nscccmModelCr[ 1 ], 2, modelThr, predCr, lumaOffset, offsetCr, pu.curCand.type );
      }

      const_cast< PredictionUnit& >( pu ).cccmNoSubFlag = 0;
    }
    else if( pu.curCand.type & CCP_TYPE_MDFCCCM )
    {
      const_cast< PredictionUnit& >( pu ).cccmMultiFilterIdx = pu.curCand.cccmMultiFilterIdx;
      int lumaOffset = m_cccmLumaOffset - pu.curCand.lumaOffset;
      int offsetCb[ 2 ] = { 0, 0 };
      int offsetCr[ 2 ] = { 0, 0 };

      if( pu.curCand.cccmMultiFilterIdx == 1 )
      {
        CccmModel mfcccmModelCb[ 2 ] = { CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS, bitDepth ), CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS, bitDepth ) };
        CccmModel mfcccmModelCr[ 2 ] = { CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS, bitDepth ), CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS, bitDepth ) };

        PU::ccpParamsToCccmModel( pu.curCand, mfcccmModelCb, mfcccmModelCr );

        if( !( pu.curCand.type & CCP_TYPE_MMLM ) )
        {
          xCccmApplyModelOffset( pu, COMPONENT_Cb, mfcccmModelCb[ 0 ], 0, 0, predCb, lumaOffset, offsetCb, pu.curCand.type, m_cccmBlkArea.x - m_cccmRefArea.x, m_cccmBlkArea.y - m_cccmRefArea.y );
          xCccmApplyModelOffset( pu, COMPONENT_Cr, mfcccmModelCr[ 0 ], 0, 0, predCr, lumaOffset, offsetCr, pu.curCand.type, m_cccmBlkArea.x - m_cccmRefArea.x, m_cccmBlkArea.y - m_cccmRefArea.y );
        }
        else
        {
          // Multimode case
          int modelThr = pu.curCand.yThres;
          xCccmApplyModelOffset( pu, COMPONENT_Cb, mfcccmModelCb[ 0 ], 1, modelThr, predCb, lumaOffset, offsetCb, pu.curCand.type, m_cccmBlkArea.x - m_cccmRefArea.x, m_cccmBlkArea.y - m_cccmRefArea.y );
          xCccmApplyModelOffset( pu, COMPONENT_Cr, mfcccmModelCr[ 0 ], 1, modelThr, predCr, lumaOffset, offsetCr, pu.curCand.type, m_cccmBlkArea.x - m_cccmRefArea.x, m_cccmBlkArea.y - m_cccmRefArea.y );

          xCccmApplyModelOffset( pu, COMPONENT_Cb, mfcccmModelCb[ 1 ], 2, modelThr, predCb, lumaOffset, offsetCb, pu.curCand.type, m_cccmBlkArea.x - m_cccmRefArea.x, m_cccmBlkArea.y - m_cccmRefArea.y );
          xCccmApplyModelOffset( pu, COMPONENT_Cr, mfcccmModelCr[ 1 ], 2, modelThr, predCr, lumaOffset, offsetCr, pu.curCand.type, m_cccmBlkArea.x - m_cccmRefArea.x, m_cccmBlkArea.y - m_cccmRefArea.y );
        }
      }
      else // if (pu.curCand.cccmMultiFilterIdx == 2 || pu.curCand.cccmMultiFilterIdx == 3)
      {
        CccmModel mfcccmModelCb[ 2 ] = { CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS2, bitDepth ), CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS2, bitDepth ) };
        CccmModel mfcccmModelCr[ 2 ] = { CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS2, bitDepth ), CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS2, bitDepth ) };

        PU::ccpParamsToCccmModel( pu.curCand, mfcccmModelCb, mfcccmModelCr );

        if( !( pu.curCand.type & CCP_TYPE_MMLM ) )
        {
          xCccmApplyModelOffset( pu, COMPONENT_Cb, mfcccmModelCb[ 0 ], 0, 0, predCb, lumaOffset, offsetCb, pu.curCand.type, m_cccmBlkArea.x - m_cccmRefArea.x, m_cccmBlkArea.y - m_cccmRefArea.y );
          xCccmApplyModelOffset( pu, COMPONENT_Cr, mfcccmModelCr[ 0 ], 0, 0, predCr, lumaOffset, offsetCr, pu.curCand.type, m_cccmBlkArea.x - m_cccmRefArea.x, m_cccmBlkArea.y - m_cccmRefArea.y );
        }
        else
        {
          // Multimode case
          int modelThr = pu.curCand.yThres;
          xCccmApplyModelOffset( pu, COMPONENT_Cb, mfcccmModelCb[ 0 ], 1, modelThr, predCb, lumaOffset, offsetCb, pu.curCand.type, m_cccmBlkArea.x - m_cccmRefArea.x, m_cccmBlkArea.y - m_cccmRefArea.y );
          xCccmApplyModelOffset( pu, COMPONENT_Cr, mfcccmModelCr[ 0 ], 1, modelThr, predCr, lumaOffset, offsetCr, pu.curCand.type, m_cccmBlkArea.x - m_cccmRefArea.x, m_cccmBlkArea.y - m_cccmRefArea.y );

          xCccmApplyModelOffset( pu, COMPONENT_Cb, mfcccmModelCb[ 1 ], 2, modelThr, predCb, lumaOffset, offsetCb, pu.curCand.type, m_cccmBlkArea.x - m_cccmRefArea.x, m_cccmBlkArea.y - m_cccmRefArea.y );
          xCccmApplyModelOffset( pu, COMPONENT_Cr, mfcccmModelCr[ 1 ], 2, modelThr, predCr, lumaOffset, offsetCr, pu.curCand.type, m_cccmBlkArea.x - m_cccmRefArea.x, m_cccmBlkArea.y - m_cccmRefArea.y );
        }
      }

      const_cast< PredictionUnit& >( pu ).cccmMultiFilterIdx = 0;
    }
    else if( pu.curCand.type & ( CCP_TYPE_CCLM | CCP_TYPE_GLM0123 ) )
    {
      CPelBuf temp;
      int     lumaStride;

      if( pu.curCand.type & CCP_TYPE_GLM0123 )
      {
        Pel* glmTemp = m_glmTemp[ pu.curCand.glmIdc ];
        lumaStride = 2 * MAX_CU_SIZE + 1;
        temp = PelBuf( glmTemp + lumaStride + 1, lumaStride, Size( chromaArea ) );
      }
      else
      {
        lumaStride = MAX_CU_SIZE + 1;
        temp = PelBuf( m_piTemp + lumaStride + 1, lumaStride, Size( chromaArea ) );
      }

      CclmModel modelsCb, modelsCr;
      PU::ccpParamsToCclmModel( COMPONENT_Cb, pu.curCand, modelsCb );
      PU::ccpParamsToCclmModel( COMPONENT_Cr, pu.curCand, modelsCr );

      if( !( pu.curCand.type & CCP_TYPE_MMLM ) )
      {
        predCb.copyFrom( temp );
        predCr.copyFrom( temp );

        predCb.linearTransform( modelsCb.a, modelsCb.shift, modelsCb.b, true, pu.cs->slice->clpRng( COMPONENT_Cb ) );
        predCr.linearTransform( modelsCr.a, modelsCr.shift, modelsCr.b, true, pu.cs->slice->clpRng( COMPONENT_Cb ) );
      }
      else
      {
        auto applyMMCM = [&]( PelBuf& predBuf, const CclmModel& cclmModel )
        {
          Pel* chromaPred = predBuf.bufAt( 0, 0 );
          const Pel* lumaReco = temp.bufAt( 0, 0 );
          int        chromaStride = ( int ) predBuf.stride;

          for( int i = 0; i < cHeight; i++ )
          {
            for( int j = 0; j < cWidth; j++ )
            {
              if( lumaReco[ j ] <= cclmModel.yThres )
              {
                chromaPred[ j ] = ( Pel ) ClipPel( ( ( cclmModel.a * lumaReco[ j ] ) >> cclmModel.shift ) + cclmModel.b, pu.cs->slice->clpRng( COMPONENT_Cb ) );
              }
              else
              {
                chromaPred[ j ] = ( Pel ) ClipPel( ( ( cclmModel.a2 * lumaReco[ j ] ) >> cclmModel.shift2 ) + cclmModel.b2, pu.cs->slice->clpRng( COMPONENT_Cb ) );
              }
            }
            chromaPred += chromaStride;
            lumaReco += lumaStride;
          }
        };
        applyMMCM( predCb, modelsCb );
        applyMMCM( predCr, modelsCr );
      }
      PU::cclmModelToCcpParams( COMPONENT_Cb, const_cast< PredictionUnit& >( pu ).curCand, modelsCb );
      PU::cclmModelToCcpParams( COMPONENT_Cr, const_cast< PredictionUnit& >( pu ).curCand, modelsCr );
    }
    else if( pu.curCand.type & CCP_TYPE_GLM4567 )
    {
      int lumaOffset = m_glmLumaOffset - pu.curCand.lumaOffset;
      int glmIdc = pu.curCand.glmIdc;
      int chromaOffset = 0;
      CccmModel glmModel( GLM_NUM_PARAMS, bitDepth );

      PU::ccpParamsToGlmModel( COMPONENT_Cb, pu.curCand, glmModel );
      xGlmApplyModelOffset( pu, COMPONENT_Cb, pu.Cb(), glmModel, glmIdc, predCb, lumaOffset, chromaOffset );

      PU::ccpParamsToGlmModel( COMPONENT_Cr, pu.curCand, glmModel );
      xGlmApplyModelOffset( pu, COMPONENT_Cr, pu.Cr(), glmModel, glmIdc, predCr, lumaOffset, chromaOffset );
    }
    else
    {
      THROW( "Invalid Type" );
    }
  }
}
#endif

#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
int IntraPrediction::xGetCostCCCM( const PredictionUnit& pu, const ComponentID compID, const CompArea& chromaArea, CccmModel cccmModel[2],
  int modelThr, int lumaOffset, int chromaOffset[2], bool aboveAvailable, bool leftAvailable, PelBuf chromaReco, int type,
  int refSizeX, int refSizeY, const int cccmMultiFilterIdx, int modelIdx, int* cand0, int* cand1 )
{
  const ClpRng& clpRng( pu.cu->cs->slice->clpRng( compID ) );

  Pel* samples = m_samples;

  bool onlyFirstModel = ( type & CCP_TYPE_MMLM ) && modelIdx == 1;
  bool onlySecondModel = ( type & CCP_TYPE_MMLM ) && modelIdx == 2;
  *cand0 = 0; *cand1 = 0;

  CPelBuf refLumaBlk;
  CPelBuf refLumaBlk1, refLumaBlk2, refLumaBlk3;

  if( cccmMultiFilterIdx == 1 )
  {
    refLumaBlk = xCccmGetLumaPuBuf( pu, &refLumaBlk1, &refLumaBlk3, &refLumaBlk2 );
  }
  else if( cccmMultiFilterIdx > 1 )
  {
    refLumaBlk = xCccmGetLumaPuBuf( pu, pu.cccmMultiFilterIdx == 2 ? &refLumaBlk1 : &refLumaBlk3 );
  }
  else
  {
    refLumaBlk = xCccmGetLumaPuBuf( pu );
  }

  const SizeType cWidth = chromaArea.width;
  const SizeType cHeight = chromaArea.height;

  const Pel* curChromaBuf[2] = { nullptr, }, * srcBuf[2] = { nullptr, };
  ptrdiff_t curStrideBuf[2] = { 0, }, srcStrideBuf[2] = { 0, };
  int sad = 0, start = 0, end = 0, posEnd[2] = { 0, }, step[2] = { 0, };
  const ptrdiff_t srcStride = refLumaBlk.stride;

  const int chromaScaleX = getChannelTypeScaleX( ChannelType::CHROMA, pu.cu->slice->getSPS()->getChromaFormatIdc() );
  const int chromaScaleY = getChannelTypeScaleY( ChannelType::CHROMA, pu.cu->slice->getSPS()->getChromaFormatIdc() );
  const int stepX = 1 << chromaScaleX;
  const int stepY = 1 << chromaScaleY;

  Pel predChroma;

  if( aboveAvailable )
  {
    curChromaBuf[0] = chromaReco.bufAt( 0, -1 );
    srcBuf[0] = refLumaBlk.bufAt( 0, -1 );
    curStrideBuf[0] = 1;
    srcStrideBuf[0] = 1;
    posEnd[0] = cWidth;
    step[0] = stepX;
    start = 0;
    end = 1;
  }

  if( leftAvailable )
  {
    curChromaBuf[1] = chromaReco.bufAt( -1, 0 );
    srcBuf[1] = refLumaBlk.bufAt( -1, 0 );
    curStrideBuf[1] = chromaReco.stride;
    srcStrideBuf[1] = srcStride;
    posEnd[1] = cHeight;
    step[1] = stepY;
    start += !aboveAvailable;
    end = 2;
  }

  for( int i = start; i < end; i++ )
  {
    const Pel* curChroma0 = curChromaBuf[i];
    const Pel* src = srcBuf[i];
    const ptrdiff_t curStride = curStrideBuf[i];

    if( type & CCP_TYPE_CCCM )
    {
      for( int pos = 0; pos < posEnd[i]; pos++, src += srcStrideBuf[i] )
      {
        if( ( type & CCP_TYPE_MMLM ) && *src + lumaOffset > modelThr )
        {
          *cand1 = *cand1 + 1;
          if( onlyFirstModel )
          {
            continue;
          }
        }
        else
        {
          *cand0 = *cand0 + 1;
          if( onlySecondModel )
          {
            continue;
          }
        }
        samples[0] = *src + lumaOffset;                 // C
        samples[1] = *( src - srcStride ) + lumaOffset;   // N
        samples[2] = *( src + srcStride ) + lumaOffset;   // S
        samples[3] = *( src - 1 ) + lumaOffset;           // W
        samples[4] = *( src + 1 ) + lumaOffset;           // E
        samples[5] = cccmModel[0].nonlinear( *src + lumaOffset );
        samples[6] = cccmModel[0].bias();

#if MMLM
        if( ( type & CCP_TYPE_MMLM ) && *src + lumaOffset > modelThr )
        {
          predChroma = cccmModel[1].convolve( samples ) + chromaOffset[1];
        }
        else
#endif
        {
          predChroma = cccmModel[0].convolve( samples ) + chromaOffset[0];
        }

        predChroma = ClipPel<Pel>( predChroma, clpRng );
        sad += abs( curChroma0[pos * curStride] - predChroma );
      }
    }
    else if( type & CCP_TYPE_NSCCCM )
    {
      const ptrdiff_t stride = step[i] * srcStrideBuf[i];
      const Pel* src0 = i ? refLumaBlk.bufAt( -stepX, 0 ) : refLumaBlk.bufAt( 0, -stepY );
      const Pel* src1 = i ? refLumaBlk.bufAt( -stepX, 1 ) : refLumaBlk.bufAt( 0, -stepY + 1 );

      for( int pos = 0; pos < posEnd[i]; pos++ )
      {
        if( ( type & CCP_TYPE_MMLM ) && src0[0] + lumaOffset > modelThr )
        {
          *cand1 = *cand1 + 1;
          if( onlyFirstModel )
          {
            src0 += stride;
            src1 += stride;
            continue;
          }
        }
        else
        {
          *cand0 = *cand0 + 1;
          if( onlySecondModel )
          {
            src0 += stride;
            src1 += stride;
            continue;
          }
        }
        samples[0] = src0[0] + lumaOffset;
        samples[1] = src0[-1] + lumaOffset;
        samples[2] = src0[1] + lumaOffset;
        samples[3] = src1[0] + lumaOffset;
        samples[4] = src1[-1] + lumaOffset;
        samples[5] = src1[1] + lumaOffset;
        samples[6] = cccmModel[0].nonlinear( src0[0] + lumaOffset );
        samples[7] = cccmModel[0].nonlinear( src1[0] + lumaOffset );
        samples[8] = cccmModel[0].nonlinear( src0[1] + lumaOffset );
        samples[9] = cccmModel[0].nonlinear( src0[-1] + lumaOffset );
        samples[10] = cccmModel[0].bias();

#if MMLM
        if( ( type & CCP_TYPE_MMLM ) && src0[0] + lumaOffset > modelThr )
        {
          predChroma = cccmModel[1].convolve( samples ) + chromaOffset[1];
        }
        else
#endif
        {
          predChroma = cccmModel[0].convolve( samples ) + chromaOffset[0];
        }

        predChroma = ClipPel<Pel>( predChroma, clpRng );
        sad += abs( curChroma0[pos * curStride] - predChroma );

        src0 += stride;
        src1 += stride;
      }
    }
    else if( ( type & CCP_TYPE_MDFCCCM ) && cccmMultiFilterIdx == 1 )
    {
      for( int pos = 0; pos < posEnd[i]; pos++ )
      {
        Position p = Position( ( i ? -1 : pos ), ( i ? pos : -1 ) );
        if( ( type & CCP_TYPE_MMLM ) && refLumaBlk.at( p ) + lumaOffset > modelThr )
        {
          *cand1 = *cand1 + 1;
          if( onlyFirstModel )
          {
            continue;
          }
        }
        else
        {
          *cand0 = *cand0 + 1;
          if( onlySecondModel )
          {
            continue;
          }
        }

        samples[0] = refLumaBlk.at( p ) + lumaOffset; // C
        samples[1] = refLumaBlk1.at( p ) + lumaOffset; // W
        samples[2] = refLumaBlk2.at( p ) + lumaOffset; // E
        samples[3] = refLumaBlk3.at( p ) + lumaOffset;
        samples[4] = cccmModel[0].nonlinear( refLumaBlk.at( p ) + lumaOffset );
        samples[5] = cccmModel[0].nonlinear( refLumaBlk1.at( p ) + lumaOffset );
        samples[6] = cccmModel[0].nonlinear( refLumaBlk2.at( p ) + lumaOffset );
        samples[7] = ( p.y + refSizeY + CCCM_LOC_OFFSET ) << CCCM_LOC_SHIFT; // Y coordinate
        samples[8] = ( p.x + refSizeX + CCCM_LOC_OFFSET ) << CCCM_LOC_SHIFT; // X coordinate
        samples[9] = cccmModel[0].bias();

#if MMLM
        if( ( type & CCP_TYPE_MMLM ) && refLumaBlk.at( p ) + lumaOffset > modelThr )
        {
          predChroma = cccmModel[1].convolve( samples ) + chromaOffset[1];
        }
        else
#endif
        {
          predChroma = cccmModel[0].convolve( samples ) + chromaOffset[0];
        }

        predChroma = ClipPel<Pel>( predChroma, clpRng );
        sad += abs( curChroma0[pos * curStride] - predChroma );
      }
    }
    else if( ( type & CCP_TYPE_MDFCCCM ) && cccmMultiFilterIdx == 2 )
    {
      const Pel* src0 = i ? refLumaBlk.bufAt( 0, 0 ) : refLumaBlk.bufAt( 1, -1 );
      const Pel* src1 = i ? refLumaBlk1.bufAt( 0, 0 ) : refLumaBlk1.bufAt( 1, -1 );

      const ptrdiff_t stride0 = srcStrideBuf[i];
      const ptrdiff_t stride1 = i ? refLumaBlk1.stride : 1;

      for( int pos = 0; pos < posEnd[i]; pos++ )
      {
        if( ( type & CCP_TYPE_MMLM ) && src0[-1] + lumaOffset > modelThr )
        {
          *cand1 = *cand1 + 1;
          if( onlyFirstModel )
          {
            src0 += stride0;
            src1 += stride1;
            continue;
          }
        }
        else
        {
          *cand0 = *cand0 + 1;
          if( onlySecondModel )
          {
            src0 += stride0;
            src1 += stride1;
            continue;
          }
        }

        samples[0] = src0[-1] + lumaOffset; // C
        samples[1] = src0[-2] + lumaOffset; // W
        samples[2] = src0[0] + lumaOffset; // E
        samples[3] = src1[-1] + lumaOffset; // C
        samples[4] = src1[-2] + lumaOffset; // W
        samples[5] = src1[0] + lumaOffset; // E
        samples[6] = cccmModel[0].nonlinear( src0[-1] + lumaOffset );
        samples[7] = cccmModel[0].nonlinear( src0[-2] + lumaOffset );
        samples[8] = cccmModel[0].nonlinear( src0[0] + lumaOffset );
        samples[9] = ( ( i ? -1 : pos ) + refSizeX + CCCM_LOC_OFFSET ) << CCCM_LOC_SHIFT; // X coordinate
        samples[10] = cccmModel[0].bias();

#if MMLM
        if( ( type & CCP_TYPE_MMLM ) && src0[-1] + lumaOffset > modelThr )
        {
          predChroma = cccmModel[1].convolve( samples ) + chromaOffset[1];
        }
        else
#endif
        {
          predChroma = cccmModel[0].convolve( samples ) + chromaOffset[0];
        }

        predChroma = ClipPel<Pel>( predChroma, clpRng );
        sad += abs( curChroma0[pos * curStride] - predChroma );

        src0 += stride0;
        src1 += stride1;
      }
    }
    else if( ( type & CCP_TYPE_MDFCCCM ) && cccmMultiFilterIdx == 3 )
    {
      const Pel* src0[3] = { i ? refLumaBlk.bufAt( -1, 0 ) : refLumaBlk.bufAt( 0, -1 ), i ? refLumaBlk.bufAt( 0, -1 ) : refLumaBlk.bufAt( 1, -2 ), i ? refLumaBlk.bufAt( -2, 1 ) : refLumaBlk.bufAt( -1, 0 ) };
      const Pel* src1[3] = { i ? refLumaBlk3.bufAt( -1, 0 ) : refLumaBlk3.bufAt( 0, -1 ), i ? refLumaBlk3.bufAt( 0, -1 ) : refLumaBlk3.bufAt( 1, -2 ), i ? refLumaBlk3.bufAt( -2, 1 ) : refLumaBlk3.bufAt( -1, 0 ) };

      const ptrdiff_t stride0 = srcStrideBuf[i];
      const ptrdiff_t stride1 = i ? refLumaBlk3.stride : 1;

      for( int pos = 0; pos < posEnd[i]; pos++ )
      {
        if( ( type & CCP_TYPE_MMLM ) && *src0[0] + lumaOffset > modelThr )
        {
          *cand1 = *cand1 + 1;
          if( onlyFirstModel )
          {
            src0[0] += stride0;
            src0[1] += stride0;
            src0[2] += stride0;
            src1[0] += stride1;
            src1[1] += stride1;
            src1[2] += stride1;
            continue;
          }
        }
        else
        {
          *cand0 = *cand0 + 1;
          if( onlySecondModel )
          {
            src0[0] += stride0;
            src0[1] += stride0;
            src0[2] += stride0;
            src1[0] += stride1;
            src1[1] += stride1;
            src1[2] += stride1;
            continue;
          }
        }
        samples[0] = *src0[0] + lumaOffset; // C
        samples[1] = *src0[1] + lumaOffset; // EN
        samples[2] = *src0[2] + lumaOffset; // WS
        samples[3] = *src1[0] + lumaOffset; // C
        samples[4] = *src1[1] + lumaOffset; // EN
        samples[5] = *src1[2] + lumaOffset; // WS
        samples[6] = cccmModel[0].nonlinear( *src0[0] + lumaOffset );
        samples[7] = cccmModel[0].nonlinear( *src0[1] + lumaOffset );
        samples[8] = cccmModel[0].nonlinear( *src0[2] + lumaOffset );
        samples[9] = ( ( i ? pos : -1 ) + refSizeY + CCCM_LOC_OFFSET ) << CCCM_LOC_SHIFT; // Y coordinate
        samples[10] = cccmModel[0].bias();

#if MMLM
        if( ( type & CCP_TYPE_MMLM ) && *src0[0] + lumaOffset > modelThr )
        {
          predChroma = cccmModel[1].convolve( samples ) + chromaOffset[1];
        }
        else
#endif
        {
          predChroma = cccmModel[0].convolve( samples ) + chromaOffset[0];
        }

        predChroma = ClipPel<Pel>( predChroma, clpRng );
        sad += abs( curChroma0[pos * curStride] - predChroma );

        src0[0] += stride0;
        src0[1] += stride0;
        src0[2] += stride0;
        src1[0] += stride1;
        src1[1] += stride1;
        src1[2] += stride1;
      }
    }
    else
    {
      THROW( "Invalid type" );
    }
  }
  return sad;
}

int IntraPrediction::xGetOneCcpCandCost( PredictionUnit& pu, CcpModelCandidate& ccpCand, CompArea chromaArea, CccmModel cccmModel[], bool aboveAvailable, bool leftAvailable, PelBuf chromaReco, const int candIdx, int compMode, int modelIdx, int* cand0, int* cand1 )
{
  int cost = 0;
  int offsetCb[2] = { 0, 0 };
  int offsetCr[2] = { 0, 0 };

  if( ccpCand.type & CCP_TYPE_CCCM )
  {
    int lumaOffset = m_cccmLumaOffset - ccpCand.lumaOffset;
    int refSizeX = ccpCand.corOffX;
    int refSizeY = ccpCand.corOffY;

    if( compMode == 1 )
    {
      cost += xGetCostCCCM( pu, COMPONENT_Cb, pu.Cb(), cccmModel, ccpCand.yThres, lumaOffset, offsetCb, aboveAvailable, leftAvailable, chromaReco, ccpCand.type, refSizeX, refSizeY, -1, modelIdx, cand0, cand1 );
    }
    else if( compMode == 2 )
    {
      cost += xGetCostCCCM( pu, COMPONENT_Cr, pu.Cr(), cccmModel, ccpCand.yThres, lumaOffset, offsetCr, aboveAvailable, leftAvailable, chromaReco, ccpCand.type, refSizeX, refSizeY, -1, modelIdx, cand0, cand1 );
    }
  }
  else if( ccpCand.type & ( CCP_TYPE_MDFCCCM ) )
  {
    pu.cccmMultiFilterIdx = ccpCand.cccmMultiFilterIdx;
    int lumaOffset = m_cccmLumaOffset - ccpCand.lumaOffset;
    int refSizeX = ccpCand.corOffX;
    int refSizeY = ccpCand.corOffY;

    if( ccpCand.cccmMultiFilterIdx == 1 )
    {
      if( compMode == 1 )
      {
        cost += xGetCostCCCM( pu, COMPONENT_Cb, pu.Cb(), cccmModel, ccpCand.yThres, lumaOffset, offsetCb, aboveAvailable, leftAvailable, chromaReco, ccpCand.type, refSizeX, refSizeY, ccpCand.cccmMultiFilterIdx, modelIdx, cand0, cand1 );
      }
      else if( compMode == 2 )
      {
        cost += xGetCostCCCM( pu, COMPONENT_Cr, pu.Cr(), cccmModel, ccpCand.yThres, lumaOffset, offsetCr, aboveAvailable, leftAvailable, chromaReco, ccpCand.type, refSizeX, refSizeY, ccpCand.cccmMultiFilterIdx, modelIdx, cand0, cand1 );
      }
    }
    else
    {
      if( compMode == 1 )
      {
        cost += xGetCostCCCM( pu, COMPONENT_Cb, pu.Cb(), cccmModel, ccpCand.yThres, lumaOffset, offsetCb, aboveAvailable, leftAvailable, chromaReco, ccpCand.type, refSizeX, refSizeY, ccpCand.cccmMultiFilterIdx, modelIdx, cand0, cand1 );
      }
      else if( compMode == 2 )
      {
        cost += xGetCostCCCM( pu, COMPONENT_Cr, pu.Cr(), cccmModel, ccpCand.yThres, lumaOffset, offsetCr, aboveAvailable, leftAvailable, chromaReco, ccpCand.type, refSizeX, refSizeY, ccpCand.cccmMultiFilterIdx, modelIdx, cand0, cand1 );
      }
    }
    pu.cccmMultiFilterIdx = 0;
  }
  else if( ccpCand.type & CCP_TYPE_NSCCCM )
  {
    int lumaOffset = m_cccmLumaOffset - ccpCand.lumaOffset;
    pu.cccmNoSubFlag = 1;

    if( compMode == 1 )
    {
      cost += xGetCostCCCM( pu, COMPONENT_Cb, pu.Cb(), cccmModel, ccpCand.yThres, lumaOffset, offsetCb, aboveAvailable, leftAvailable, chromaReco, ccpCand.type, 0, 0, -1, modelIdx, cand0, cand1 );
    }
    else if( compMode == 2 )
    {
      cost += xGetCostCCCM( pu, COMPONENT_Cr, pu.Cr(), cccmModel, ccpCand.yThres, lumaOffset, offsetCr, aboveAvailable, leftAvailable, chromaReco, ccpCand.type, 0, 0, -1, modelIdx, cand0, cand1 );
    }
    pu.cccmNoSubFlag = 0;
  }
  else
  {
    THROW( "Invalid type!" );
  }
  return cost;
}

bool IntraPrediction::deriveCcpMergeAdjustCands( PredictionUnit& pu, CompArea chromaArea, CcpModelCandidate candList[], int& modelNum )
{
  if( !pu.ccpMergeAdjustFlag )
  {
    return false;
  }
  bool isValid = false;
  modelNum = 0;
  m_leftRefLength = chromaArea.height << 3;
  m_topRefLength = chromaArea.width << 3;
  pu.cccmFlag = 1;
  if( pu.chromaPos().y == 0 )
  {
    pu.cccmFlag = 2;
  }
  else if( pu.chromaPos().x == 0 )
  {
    pu.cccmFlag = 3;
  }

  xCccmCreateLumaRef( pu, chromaArea );
  const int bitDepth = pu.cu->slice->getSPS()->getBitDepth( ChannelType::LUMA );
  CccmModel cccmModelCb[2] = { CccmModel( CCCM_NUM_PARAMS, bitDepth ), CccmModel( CCCM_NUM_PARAMS, bitDepth ) };
  CccmModel cccmModelCr[2] = { CccmModel( CCCM_NUM_PARAMS, bitDepth ), CccmModel( CCCM_NUM_PARAMS, bitDepth ) };
  const int modelThr = xCccmCalcRefAver( pu );

  for( int idx = 0; idx < MAX_NUM_DERIVED_CCP_ADJUST_CAND; idx++ )
  {
    bool isMmlm = false;
    isValid = false;
    switch( idx )
    {
    case 3:
      xCccmCalcModels( pu, cccmModelCb[0], cccmModelCr[0], 0, 0 );
      break;
    case 1:
      xCccmCalcModels( pu, cccmModelCb[0], cccmModelCr[0], 0, 0 );
      break;
    case 2:
      xCccmCalcModels( pu, cccmModelCb[0], cccmModelCr[0], 0, 0 );
      break;
    case 0:
      xCccmCalcModels( pu, cccmModelCb[0], cccmModelCr[0], 1, modelThr );
      xCccmCalcModels( pu, cccmModelCb[1], cccmModelCr[1], 2, modelThr );
      isMmlm = true;
      break;
    case 4:
      xCccmCalcModels( pu, cccmModelCb[0], cccmModelCr[0], 1, modelThr );
      xCccmCalcModels( pu, cccmModelCb[1], cccmModelCr[1], 2, modelThr );
      isMmlm = true;
      break;
    case 5:
      xCccmCalcModels( pu, cccmModelCb[0], cccmModelCr[0], 1, modelThr );
      xCccmCalcModels( pu, cccmModelCb[1], cccmModelCr[1], 2, modelThr );
      isMmlm = true;
      break;
    default:
      break;
    }
    for( int i = 0; i < ( CCCM_NUM_PARAMS - 1 ); i++ )
    {
      if( cccmModelCb[0].params[i] != 0 || cccmModelCr[0].params[i] != 0 )
      {
        isValid = true;
        break;
      }
      else if( isMmlm && ( cccmModelCb[1].params[i] != 0 || cccmModelCr[1].params[i] != 0 ) )
      {
        isValid = true;
        break;
      }
    }
    if( isValid )
    {
      candList[modelNum].type = CCP_TYPE_CCCM;
      if( isMmlm )
      {
        candList[modelNum].type = ( CCP_TYPE_CCCM | CCP_TYPE_MMLM );
      }
      candList[modelNum].corOffX = m_cccmBlkArea.x - m_cccmRefArea.x;
      candList[modelNum].corOffY = m_cccmBlkArea.y - m_cccmRefArea.y;
      PU::cccmModelToCcpParams( candList[modelNum], cccmModelCb, cccmModelCr, isMmlm ? modelThr : 0, m_cccmLumaOffset );
      modelNum++;
    }
  }
  pu.cccmFlag = 0;
  return modelNum > 0;
}

void IntraPrediction::adjustCcpCandidates( PredictionUnit& pu, CcpModelCandidate candList[], int maxCandNum, int candIdx )
{
  int bestCost = 0;
  int tmpCost = 0;
  int bestDelta = 0;
  CcpModelCandidate candTmp;

  CodingStructure& cs = *( pu.cs );
  const CodingUnit& cu = *( pu.cu );
  const bool aboveAvailable = cu.cs->getCU( cu.blocks[COMPONENT_Cb].pos().offset( 0, -1 ), toChannelType( COMPONENT_Cb ) ) ? true : false;
  const bool leftAvailable = cu.cs->getCU( cu.blocks[COMPONENT_Cb].pos().offset( -1, 0 ), toChannelType( COMPONENT_Cb ) ) ? true : false;
  CompArea chromaArea = pu.Cb();
  PelBuf chromaRecoCb = cs.picture->getRecoBuf( pu.Cb() );
  PelBuf chromaRecoCr = cs.picture->getRecoBuf( pu.Cr() );
  const int bitDepth = pu.cu->slice->getSPS()->getBitDepth( ChannelType::LUMA );
  static CccmModel cccmModel[2][5][2] = {
            { { CccmModel( CCCM_NUM_PARAMS, bitDepth ), CccmModel( CCCM_NUM_PARAMS, bitDepth ) },
              { CccmModel( INTER_CCCM_NUM_PARAMS, bitDepth ), CccmModel( INTER_CCCM_NUM_PARAMS, bitDepth ) },
              { CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS, bitDepth ), CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS, bitDepth ) },
              { CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS2, bitDepth ), CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS2, bitDepth ) },
              { CccmModel( CCCM_NO_SUB_NUM_PARAMS, bitDepth ), CccmModel( CCCM_NO_SUB_NUM_PARAMS, bitDepth ) }},// 0: base(cccm, glcccm); 1: interCCCM; 2: mdf1; 3: mdf23; 4: nscccm
            { { CccmModel( CCCM_NUM_PARAMS, bitDepth ), CccmModel( CCCM_NUM_PARAMS, bitDepth ) },
              { CccmModel( INTER_CCCM_NUM_PARAMS, bitDepth ), CccmModel( INTER_CCCM_NUM_PARAMS, bitDepth ) },
              { CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS, bitDepth ), CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS, bitDepth ) },
              { CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS2, bitDepth ), CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS2, bitDepth ) },
              { CccmModel( CCCM_NO_SUB_NUM_PARAMS, bitDepth ), CccmModel( CCCM_NO_SUB_NUM_PARAMS, bitDepth ) }} };

  const int decimBits = DECIM_BITS( bitDepth );
  const int maxNum = 8;
  const int deltaSet1[8] = { 1, -1, 3, -3, 5, -5, 7, -7 };
  const int deltaSet2[8] = { 1, -1, 2, -2, 3, -3, 4, -4 };
  const int shift = 5;
  const int* deltaSet = nullptr;
  deltaSet = pu.ccpMergeAdjustFlag == 1 ? deltaSet1 : deltaSet2;
  int bestOddCost = MAX_INT;
  int bestEvenCost = MAX_INT;
  bool skipEven = false;
  bool skipOdd = false;
  for( int i = 0; i < maxCandNum; i++ )
  {
    if( candIdx != -1 && candIdx != i )
    {
      continue;
    }

    int cccmModelIdx = 0;
    if( candList[i].type & CCP_TYPE_CCCM )
    {
      cccmModelIdx = 0;
    }
    else if( candList[i].type & ( CCP_TYPE_MDFCCCM ) )
    {
      cccmModelIdx = candList[i].cccmMultiFilterIdx == 1 ? 2 : 3;
    }
    else if( candList[i].type & CCP_TYPE_NSCCCM )
    {
      cccmModelIdx = 4;
    }
    PU::ccpParamsToCccmModel( candList[i], cccmModel[0][cccmModelIdx], cccmModel[1][cccmModelIdx] );
    bool mmlmModel = candList[i].type & CCP_TYPE_MMLM;
    int cand0[1], cand1[1];

    candTmp = candList[i];
    int pMinIdx = pu.ccpMergeAdjustFlag == 2 ? 1 : 0, pMaxIdx = 1;
    if( pu.ccpMergeAdjustFlag == 2 )
    {
      if( candTmp.type & CCP_TYPE_CCCM )
      {
        pMaxIdx = 5;
      }
      else if( candTmp.type & CCP_TYPE_NSCCCM )
      {
        pMaxIdx = 6;
      }
      else if( candTmp.type & CCP_TYPE_MDFCCCM )
      {
        pMaxIdx = candTmp.cccmMultiFilterIdx == 1 ? 4 : 3;
      }
      else
      {
        pMaxIdx = 2;
      }
    }

    for( int mmIdx = 0; mmIdx < ( mmlmModel ? 2 : 1 ); mmIdx++ )
    {
      for( int compId = 0; compId < 2; compId++ ) // Cb:0 Cr:1
      {
        bestOddCost = MAX_INT;
        bestEvenCost = MAX_INT;
        skipEven = false;
        skipOdd = false;
        bestCost = MAX_INT;
        for( int idx = 0; idx < maxNum; idx++ )
        {
          if( ( skipOdd && ( idx & 0x01 ) ) || ( skipEven && !( idx & 0x01 ) ) )
          {
            continue;
          }

          int delta = deltaSet[idx];
          if( mmIdx == 0 )
          {
            for( int pIdx = pMinIdx; pIdx < pMaxIdx; pIdx++ )
            {
              int delta1 = candList[i].params[compId][pIdx] > 0 ? -delta : delta;
              delta1 <<= ( decimBits - shift );
              candTmp.params[compId][pIdx] = candList[i].params[compId][pIdx] + delta1;
              cccmModel[compId][cccmModelIdx][0].params[pIdx] = candList[i].params[compId][pIdx] + delta1;
            }
          }
          else
          {
            for( int pIdx = pMinIdx; pIdx < pMaxIdx; pIdx++ )
            {
              int delta1 = candList[i].params2[compId][pIdx] > 0 ? -delta : delta;
              delta1 <<= ( decimBits - shift );
              candTmp.params2[compId][pIdx] = candList[i].params2[compId][pIdx] + delta1;
              cccmModel[compId][cccmModelIdx][1].params[pIdx] = candList[i].params2[compId][pIdx] + delta1;
            }
          }

          tmpCost = xGetOneCcpCandCost( pu, candTmp, chromaArea, cccmModel[compId][cccmModelIdx], aboveAvailable, leftAvailable, compId == 0 ? chromaRecoCb : chromaRecoCr, i, compId == 0 ? 1 : 2, mmlmModel ? mmIdx + 1 : 0, cand0, cand1 );
          if( ( mmIdx == 0 && mmlmModel && *cand0 == 0 ) || ( mmIdx == 1 && mmlmModel && *cand1 == 0 ) )
          {
            bestDelta = deltaSet[maxNum - 1];
            break;
          }

          if( !skipOdd && !skipEven )
          {
            if( idx == 0 )
            {
              bestOddCost = tmpCost;
            }
            else if( idx == 1 )
            {
              bestEvenCost = tmpCost;
              if( bestOddCost < bestEvenCost )
              {
                skipOdd = true;
              }
              else if( bestEvenCost < bestOddCost )
              {
                skipEven = true;
              }
            }
            else if( idx == 2 )
            {
              bestOddCost = tmpCost;
            }
            else if( idx == 3 )
            {
              bestEvenCost = tmpCost;
              if( bestOddCost < bestEvenCost )
              {
                skipOdd = true;
              }
              else if( bestEvenCost < bestOddCost )
              {
                skipEven = true;
              }
            }
          }
          else if( skipOdd )
          {
            if( tmpCost > bestOddCost )
            {
              break;
            }
          }
          else if( skipEven )
          {
            if( tmpCost > bestEvenCost )
            {
              break;
            }
          }
          if( tmpCost <= bestCost )
          {
            bestCost = tmpCost;
            bestDelta = delta;
          }
        }
        if( mmIdx == 0 )
        {
          for( int pIdx = pMinIdx; pIdx < pMaxIdx; pIdx++ )
          {
            int delta1 = candList[i].params[compId][pIdx] > 0 ? -bestDelta : bestDelta;
            delta1 <<= ( decimBits - shift );
            candList[i].params[compId][pIdx] = candList[i].params[compId][pIdx] + delta1;
            cccmModel[compId][cccmModelIdx][0].params[pIdx] = candList[i].params[compId][pIdx] + delta1;
          }
        }
        else
        {
          for( int pIdx = pMinIdx; pIdx < pMaxIdx; pIdx++ )
          {
            int delta1 = candList[i].params2[compId][pIdx] > 0 ? -bestDelta : bestDelta;
            delta1 <<= ( decimBits - shift );
            candList[i].params2[compId][pIdx] = candList[i].params2[compId][pIdx] + delta1;
          }
        }
      }
      candTmp = candList[i];
    }
  }
}
#endif

#if INTRA_CHROMA_CCCM || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
void IntraPrediction::predIntraCCCM( const PredictionUnit &pu, PelBuf &predCb, PelBuf &predCr, int intraDir )
{
  if( pu.cccmNoSubFlag )
  {
#if JVET_AD0188_CCP_MERGE
    CccmModel cccmModelCb[2] = { CccmModel(CCCM_NO_SUB_NUM_PARAMS, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA)),
                                                         CccmModel(CCCM_NO_SUB_NUM_PARAMS, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA)) };
    CccmModel cccmModelCr[2] = { CccmModel(CCCM_NO_SUB_NUM_PARAMS, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA)),
                                                         CccmModel(CCCM_NO_SUB_NUM_PARAMS, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA)) };
#else
    CccmModel cccmModelCb( CCCM_NO_SUB_NUM_PARAMS, pu.cu->slice->getSPS()->getBitDepth( ChannelType::LUMA ) );
    CccmModel cccmModelCr( CCCM_NO_SUB_NUM_PARAMS, pu.cu->slice->getSPS()->getBitDepth( ChannelType::LUMA ) );
#endif

    if( intraDir == LM_CHROMA_IDX || intraDir == MDLM_L_IDX || intraDir == MDLM_T_IDX )
    {
#if JVET_AD0188_CCP_MERGE
      xCccmCalcModels(pu, cccmModelCb[0], cccmModelCr[0], 0, 0);
      xCccmApplyModel(pu, COMPONENT_Cb, cccmModelCb[0], 0, 0, predCb);
      xCccmApplyModel(pu, COMPONENT_Cr, cccmModelCr[0], 0, 0, predCr);

      const_cast<PredictionUnit &>(pu).curCand.type = CCP_TYPE_NSCCCM;
      PU::cccmModelToCcpParams(const_cast<PredictionUnit&>(pu).curCand, cccmModelCb, cccmModelCr, 0, m_cccmLumaOffset);
#else
      xCccmCalcModels( pu, cccmModelCb, cccmModelCr, 0, 0 );
      xCccmApplyModel( pu, COMPONENT_Cb, cccmModelCb, 0, 0, predCb );
      xCccmApplyModel( pu, COMPONENT_Cr, cccmModelCr, 0, 0, predCr );
#endif
    }
    else
    {
      // Multimode case
      int modelThr = xCccmCalcRefAver( pu );
#if JVET_AD0188_CCP_MERGE
      xCccmCalcModels( pu, cccmModelCb[0], cccmModelCr[0], 1, modelThr );
      xCccmApplyModel( pu, COMPONENT_Cb, cccmModelCb[0], 1, modelThr, predCb );
      xCccmApplyModel( pu, COMPONENT_Cr, cccmModelCr[0], 1, modelThr, predCr );

      xCccmCalcModels( pu, cccmModelCb[1], cccmModelCr[1], 2, modelThr );
      xCccmApplyModel( pu, COMPONENT_Cb, cccmModelCb[1], 2, modelThr, predCb );
      xCccmApplyModel( pu, COMPONENT_Cr, cccmModelCr[1], 2, modelThr, predCr );

      const_cast<PredictionUnit &>(pu).curCand.type = (CCP_TYPE_NSCCCM | CCP_TYPE_MMLM);
      PU::cccmModelToCcpParams(const_cast<PredictionUnit&>(pu).curCand, cccmModelCb, cccmModelCr, modelThr, m_cccmLumaOffset);
#else
      xCccmCalcModels( pu, cccmModelCb, cccmModelCr, 1, modelThr );
      xCccmApplyModel( pu, COMPONENT_Cb, cccmModelCb, 1, modelThr, predCb );
      xCccmApplyModel( pu, COMPONENT_Cr, cccmModelCr, 1, modelThr, predCr );

      xCccmCalcModels( pu, cccmModelCb, cccmModelCr, 2, modelThr );
      xCccmApplyModel( pu, COMPONENT_Cb, cccmModelCb, 2, modelThr, predCb );
      xCccmApplyModel( pu, COMPONENT_Cr, cccmModelCr, 2, modelThr, predCr );
#endif
    }
  }
  else if (pu.cccmMultiFilterIdx == 1)
  {
#if JVET_AD0188_CCP_MERGE
    CccmModel cccmModelCb[2] = { CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA)), CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA)) };
    CccmModel cccmModelCr[2] = { CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA)), CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA)) };
#else

    CccmModel cccmModelCb( CCCM_MULTI_PRED_FILTER_NUM_PARAMS, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA));
    CccmModel cccmModelCr( CCCM_MULTI_PRED_FILTER_NUM_PARAMS, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA));
#endif

    if( intraDir == LM_CHROMA_IDX || intraDir == MDLM_L_IDX || intraDir == MDLM_T_IDX )
    {
#if JVET_AD0188_CCP_MERGE
      xCccmCalcModels(pu, cccmModelCb[0], cccmModelCr[0], 0, 0);
      xCccmApplyModel(pu, COMPONENT_Cb,   cccmModelCb[0], 0, 0, predCb);
      xCccmApplyModel(pu, COMPONENT_Cr,   cccmModelCr[0], 0, 0, predCr);

      const_cast<PredictionUnit &>(pu).curCand.type = CCP_TYPE_MDFCCCM;
      const_cast<PredictionUnit &>(pu).curCand.cccmMultiFilterIdx = pu.cccmMultiFilterIdx;
      const_cast<PredictionUnit &>(pu).curCand.corOffX = m_cccmBlkArea.x - m_cccmRefArea.x;
      const_cast<PredictionUnit &>(pu).curCand.corOffY = m_cccmBlkArea.y - m_cccmRefArea.y;

      PU::cccmModelToCcpParams(const_cast<PredictionUnit&>(pu).curCand, cccmModelCb, cccmModelCr, 0, m_cccmLumaOffset);
#else
      xCccmCalcModels(pu, cccmModelCb, cccmModelCr, 0, 0);
      xCccmApplyModel(pu, COMPONENT_Cb, cccmModelCb, 0, 0, predCb);
      xCccmApplyModel(pu, COMPONENT_Cr, cccmModelCr, 0, 0, predCr);
#endif
    }
    else
    {
      // Multimode case
      int modelThr = xCccmCalcRefAver(pu);
#if JVET_AD0188_CCP_MERGE
      xCccmCalcModels(pu, cccmModelCb[0], cccmModelCr[0], 1, modelThr);
      xCccmApplyModel(pu, COMPONENT_Cb,   cccmModelCb[0], 1, modelThr, predCb);
      xCccmApplyModel(pu, COMPONENT_Cr,   cccmModelCr[0], 1, modelThr, predCr);

      xCccmCalcModels(pu, cccmModelCb[1], cccmModelCr[1], 2, modelThr);
      xCccmApplyModel(pu, COMPONENT_Cb,   cccmModelCb[1], 2, modelThr, predCb);
      xCccmApplyModel(pu, COMPONENT_Cr,   cccmModelCr[1], 2, modelThr, predCr);

      const_cast<PredictionUnit &>(pu).curCand.type = CCP_TYPE_MDFCCCM | CCP_TYPE_MMLM;
      const_cast<PredictionUnit &>(pu).curCand.cccmMultiFilterIdx = pu.cccmMultiFilterIdx;
      const_cast<PredictionUnit &>(pu).curCand.corOffX = m_cccmBlkArea.x - m_cccmRefArea.x;
      const_cast<PredictionUnit &>(pu).curCand.corOffY = m_cccmBlkArea.y - m_cccmRefArea.y;

      PU::cccmModelToCcpParams(const_cast<PredictionUnit &>(pu).curCand, cccmModelCb, cccmModelCr, modelThr, m_cccmLumaOffset);
#else
      xCccmCalcModels(pu, cccmModelCb, cccmModelCr, 1, modelThr);
      xCccmApplyModel(pu, COMPONENT_Cb, cccmModelCb, 1, modelThr, predCb);
      xCccmApplyModel(pu, COMPONENT_Cr, cccmModelCr, 1, modelThr, predCr);

      xCccmCalcModels(pu, cccmModelCb, cccmModelCr, 2, modelThr);
      xCccmApplyModel(pu, COMPONENT_Cb, cccmModelCb, 2, modelThr, predCb);
      xCccmApplyModel(pu, COMPONENT_Cr, cccmModelCr, 2, modelThr, predCr);
#endif
    }
  }
  else if (pu.cccmMultiFilterIdx > 1)
  {
#if JVET_AD0188_CCP_MERGE
    CccmModel cccmModelCb[2] = { CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS2, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA)), CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS2, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA)) };
    CccmModel cccmModelCr[2] = { CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS2, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA)), CccmModel( CCCM_MULTI_PRED_FILTER_NUM_PARAMS2, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA)) };
#else
    CccmModel cccmModelCb(CCCM_MULTI_PRED_FILTER_NUM_PARAMS2, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA));
    CccmModel cccmModelCr(CCCM_MULTI_PRED_FILTER_NUM_PARAMS2, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA));
#endif

    if( intraDir == LM_CHROMA_IDX || intraDir == MDLM_L_IDX || intraDir == MDLM_T_IDX )
    {
#if JVET_AD0188_CCP_MERGE
      xCccmCalcModels(pu, cccmModelCb[0], cccmModelCr[0], 0, 0);
      xCccmApplyModel(pu, COMPONENT_Cb,   cccmModelCb[0], 0, 0, predCb);
      xCccmApplyModel(pu, COMPONENT_Cr,   cccmModelCr[0], 0, 0, predCr);

      const_cast<PredictionUnit &>(pu).curCand.type = CCP_TYPE_MDFCCCM;
      const_cast<PredictionUnit &>(pu).curCand.cccmMultiFilterIdx = pu.cccmMultiFilterIdx;
      const_cast<PredictionUnit &>(pu).curCand.corOffX = m_cccmBlkArea.x - m_cccmRefArea.x;
      const_cast<PredictionUnit &>(pu).curCand.corOffY = m_cccmBlkArea.y - m_cccmRefArea.y;

      PU::cccmModelToCcpParams(const_cast<PredictionUnit &>(pu).curCand, cccmModelCb, cccmModelCr, 0, m_cccmLumaOffset);
#else
      xCccmCalcModels(pu, cccmModelCb, cccmModelCr, 0, 0);
      xCccmApplyModel(pu, COMPONENT_Cb, cccmModelCb, 0, 0, predCb);
      xCccmApplyModel(pu, COMPONENT_Cr, cccmModelCr, 0, 0, predCr);
#endif
    }
    else
    {
      // Multimode case
      int modelThr = xCccmCalcRefAver(pu);
#if JVET_AD0188_CCP_MERGE
      xCccmCalcModels(pu, cccmModelCb[0], cccmModelCr[0], 1, modelThr);
      xCccmApplyModel(pu, COMPONENT_Cb,   cccmModelCb[0], 1, modelThr, predCb);
      xCccmApplyModel(pu, COMPONENT_Cr,   cccmModelCr[0], 1, modelThr, predCr);

      xCccmCalcModels(pu, cccmModelCb[1], cccmModelCr[1], 2, modelThr);
      xCccmApplyModel(pu, COMPONENT_Cb,   cccmModelCb[1], 2, modelThr, predCb);
      xCccmApplyModel(pu, COMPONENT_Cr,   cccmModelCr[1], 2, modelThr, predCr);

      const_cast<PredictionUnit &>(pu).curCand.type = CCP_TYPE_MDFCCCM | CCP_TYPE_MMLM;
      const_cast<PredictionUnit &>(pu).curCand.cccmMultiFilterIdx = pu.cccmMultiFilterIdx;
      const_cast<PredictionUnit &>(pu).curCand.corOffX = m_cccmBlkArea.x - m_cccmRefArea.x;
      const_cast<PredictionUnit &>(pu).curCand.corOffY = m_cccmBlkArea.y - m_cccmRefArea.y;
      PU::cccmModelToCcpParams(const_cast<PredictionUnit &>(pu).curCand, cccmModelCb, cccmModelCr, modelThr, m_cccmLumaOffset);
#else
      xCccmCalcModels(pu, cccmModelCb, cccmModelCr, 1, modelThr);
      xCccmApplyModel(pu, COMPONENT_Cb, cccmModelCb, 1, modelThr, predCb);
      xCccmApplyModel(pu, COMPONENT_Cr, cccmModelCr, 1, modelThr, predCr);

      xCccmCalcModels(pu, cccmModelCb, cccmModelCr, 2, modelThr);
      xCccmApplyModel(pu, COMPONENT_Cb, cccmModelCb, 2, modelThr, predCb);
      xCccmApplyModel(pu, COMPONENT_Cr, cccmModelCr, 2, modelThr, predCr);
#endif
    }
  }
  else
#if JVET_AD0120_LBCCP
  if (pu.cs->slice->isIntra() && pu.cccmFlag && !pu.cccmNoSubFlag)
  {
    const int                  bitDepth       = pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA);
    CccmModel cccmModelCb[4] = { CccmModel( CCCM_NUM_PARAMS, bitDepth), CccmModel( CCCM_NUM_PARAMS, bitDepth), CccmModel( CCCM_NUM_PARAMS, bitDepth), CccmModel( CCCM_NUM_PARAMS, bitDepth) };
    CccmModel cccmModelCr[4] = { CccmModel( CCCM_NUM_PARAMS, bitDepth), CccmModel( CCCM_NUM_PARAMS, bitDepth), CccmModel( CCCM_NUM_PARAMS, bitDepth), CccmModel( CCCM_NUM_PARAMS, bitDepth) };

    if (intraDir == LM_CHROMA_IDX || intraDir == MDLM_L_IDX || intraDir == MDLM_T_IDX)
    {
      xCccmCalcModels(pu,cccmModelCb[0], cccmModelCr[0], 0, 0);

      int cccmSAD = xCalculateCCCMcost(pu, COMPONENT_Cb, intraDir, pu.blocks[COMPONENT_Cb], &cccmModelCb[0], 0);
      cccmSAD += xCalculateCCCMcost(pu, COMPONENT_Cr, intraDir, pu.blocks[COMPONENT_Cr], &cccmModelCr[0], 0);

      xCccmCalcModels(pu, cccmModelCb[2], cccmModelCr[2], 0, 0, 2);
      int cccmSADtmp = xCalculateCCCMcost(pu, COMPONENT_Cb, intraDir, pu.blocks[COMPONENT_Cb], &cccmModelCb[2], 0);
      cccmSADtmp += xCalculateCCCMcost(pu, COMPONENT_Cr, intraDir, pu.blocks[COMPONENT_Cr], &cccmModelCr[2], 0);
#if JVET_AD0188_CCP_MERGE
      const_cast<PredictionUnit &>(pu).curCand.type = CCP_TYPE_CCCM;
#endif
      if (cccmSADtmp < cccmSAD)
      {
        xCccmApplyModel(pu, COMPONENT_Cb, cccmModelCb[2], 0, 0, predCb);
        xCccmApplyModel(pu, COMPONENT_Cr, cccmModelCr[2], 0, 0, predCr);
#if JVET_AD0188_CCP_MERGE
        PU::cccmModelToCcpParams(const_cast<PredictionUnit &>(pu).curCand, &cccmModelCb[2], &cccmModelCr[2], 0, m_cccmLumaOffset);
#endif
      }
      else
      {
        xCccmApplyModel(pu, COMPONENT_Cb, cccmModelCb[0], 0, 0, predCb);
        xCccmApplyModel(pu, COMPONENT_Cr, cccmModelCr[0], 0, 0, predCr);
#if JVET_AD0188_CCP_MERGE
        PU::cccmModelToCcpParams(const_cast<PredictionUnit &>(pu).curCand, &cccmModelCb[0], &cccmModelCr[0], 0, m_cccmLumaOffset);
#endif
      }
    }
    else
    {
      // Multimode case
      int modelThr = 0, modelThrTmp = 0;
      int cccmSAD = MAX_INT, cccmSADtmp = MAX_INT;

      modelThr = xCccmCalcRefAver(pu);
      xCccmCalcModels(pu, cccmModelCb[0], cccmModelCr[0], 1, modelThr);
      xCccmCalcModels(pu, cccmModelCb[1], cccmModelCr[1], 2, modelThr);
      cccmSAD = xCalculateCCCMcost(pu, COMPONENT_Cb, pu.intraDir[ChannelType::CHROMA], pu.blocks[COMPONENT_Cb], &cccmModelCb[0], modelThr);
      cccmSAD += xCalculateCCCMcost(pu, COMPONENT_Cr, pu.intraDir[ChannelType::CHROMA], pu.blocks[COMPONENT_Cr], &cccmModelCr[0], modelThr);

      modelThrTmp = xCccmCalcRefAver(pu, 2);
      xCccmCalcModels(pu, cccmModelCb[2], cccmModelCr[2], 1, modelThrTmp);
      xCccmCalcModels(pu, cccmModelCb[3], cccmModelCr[3], 2, modelThrTmp);
      cccmSADtmp = xCalculateCCCMcost(pu, COMPONENT_Cb, pu.intraDir[ChannelType::CHROMA], pu.blocks[COMPONENT_Cb], &cccmModelCb[2], modelThrTmp);
      cccmSADtmp += xCalculateCCCMcost(pu, COMPONENT_Cr, pu.intraDir[ChannelType::CHROMA], pu.blocks[COMPONENT_Cr], &cccmModelCr[2], modelThrTmp);
#if JVET_AD0188_CCP_MERGE
      const_cast<PredictionUnit &>(pu).curCand.type = (CCP_TYPE_CCCM | CCP_TYPE_MMLM);
#endif
      if (cccmSADtmp < cccmSAD)
      {
        xCccmApplyModel(pu, COMPONENT_Cb, cccmModelCb[2], 1, modelThrTmp, predCb);
        xCccmApplyModel(pu, COMPONENT_Cb, cccmModelCb[3], 2, modelThrTmp, predCb);

        xCccmApplyModel(pu, COMPONENT_Cr, cccmModelCr[2], 1, modelThrTmp, predCr);
        xCccmApplyModel(pu, COMPONENT_Cr, cccmModelCr[3], 2, modelThrTmp, predCr);
#if JVET_AD0188_CCP_MERGE
        PU::cccmModelToCcpParams(const_cast<PredictionUnit &>(pu).curCand, &cccmModelCb[2], &cccmModelCr[2], modelThrTmp, m_cccmLumaOffset);
#endif
      }
      else
      {
        xCccmApplyModel(pu, COMPONENT_Cb, cccmModelCb[0], 1, modelThr, predCb);
        xCccmApplyModel(pu, COMPONENT_Cb, cccmModelCb[1], 2, modelThr, predCb);

        xCccmApplyModel(pu, COMPONENT_Cr, cccmModelCr[0], 1, modelThr, predCr);
        xCccmApplyModel(pu, COMPONENT_Cr, cccmModelCr[1], 2, modelThr, predCr);
#if JVET_AD0188_CCP_MERGE
        PU::cccmModelToCcpParams(const_cast<PredictionUnit &>(pu).curCand, &cccmModelCb[0], &cccmModelCr[0], modelThr, m_cccmLumaOffset);
#endif
      }
    }
  }
  else
#endif
    if ( pu.cccmFlag )
  {
#if JVET_AD0188_CCP_MERGE
    CccmModel cccmModelCb[2] = { CccmModel(CCCM_NUM_PARAMS, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA)),
                                                  CccmModel(CCCM_NUM_PARAMS, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA)) };
    CccmModel cccmModelCr[2] = { CccmModel(CCCM_NUM_PARAMS, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA)),
                                                  CccmModel(CCCM_NUM_PARAMS, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA)) };
#else
    CccmModel cccmModelCb( CCCM_NUM_PARAMS, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA) );
    CccmModel cccmModelCr( CCCM_NUM_PARAMS, pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA) );
#endif

    if( intraDir == LM_CHROMA_IDX || intraDir == MDLM_L_IDX || intraDir == MDLM_T_IDX )
    {
#if JVET_AD0188_CCP_MERGE
      xCccmCalcModels(pu, cccmModelCb[0], cccmModelCr[0], 0, 0);
      xCccmApplyModel(pu, COMPONENT_Cb, cccmModelCb[0], 0, 0, predCb);
      xCccmApplyModel(pu, COMPONENT_Cr, cccmModelCr[0], 0, 0, predCr);
      const_cast<PredictionUnit&>(pu).curCand.type = CCP_TYPE_CCCM;
      const_cast<PredictionUnit&>(pu).curCand.corOffX = m_cccmBlkArea.x - m_cccmRefArea.x;
      const_cast<PredictionUnit&>(pu).curCand.corOffY = m_cccmBlkArea.y - m_cccmRefArea.y;
      PU::cccmModelToCcpParams(const_cast<PredictionUnit&>(pu).curCand, cccmModelCb, cccmModelCr, 0, m_cccmLumaOffset);
#else
      xCccmCalcModels(pu, cccmModelCb,  cccmModelCr, 0, 0);
      xCccmApplyModel(pu, COMPONENT_Cb, cccmModelCb, 0, 0, predCb);
      xCccmApplyModel(pu, COMPONENT_Cr, cccmModelCr, 0, 0, predCr);
#endif
    }
    else
    {
      // Multimode case
      int modelThr = xCccmCalcRefAver(pu);
#if JVET_AD0188_CCP_MERGE
      xCccmCalcModels(pu, cccmModelCb[0], cccmModelCr[0], 1, modelThr);
      xCccmApplyModel(pu, COMPONENT_Cb, cccmModelCb[0], 1, modelThr, predCb);
      xCccmApplyModel(pu, COMPONENT_Cr, cccmModelCr[0], 1, modelThr, predCr);

      xCccmCalcModels(pu, cccmModelCb[1], cccmModelCr[1], 2, modelThr);
      xCccmApplyModel(pu, COMPONENT_Cb, cccmModelCb[1], 2, modelThr, predCb);
      xCccmApplyModel(pu, COMPONENT_Cr, cccmModelCr[1], 2, modelThr, predCr);
      const_cast<PredictionUnit&>(pu).curCand.type = (CCP_TYPE_CCCM | CCP_TYPE_MMLM);
      const_cast<PredictionUnit&>(pu).curCand.corOffX = m_cccmBlkArea.x - m_cccmRefArea.x;
      const_cast<PredictionUnit&>(pu).curCand.corOffY = m_cccmBlkArea.y - m_cccmRefArea.y;
      PU::cccmModelToCcpParams(const_cast<PredictionUnit&>(pu).curCand, cccmModelCb, cccmModelCr, modelThr, m_cccmLumaOffset);
#else
      xCccmCalcModels(pu, cccmModelCb,  cccmModelCr, 1, modelThr);
      xCccmApplyModel(pu, COMPONENT_Cb, cccmModelCb, 1, modelThr, predCb);
      xCccmApplyModel(pu, COMPONENT_Cr, cccmModelCr, 1, modelThr, predCr);

      xCccmCalcModels(pu, cccmModelCb,  cccmModelCr, 2, modelThr);
      xCccmApplyModel(pu, COMPONENT_Cb, cccmModelCb, 2, modelThr, predCb);
      xCccmApplyModel(pu, COMPONENT_Cr, cccmModelCr, 2, modelThr, predCr);
#endif
    }
  }
#if JVET_AD0120_LBCCP
  if (pu.lbccpFlag)
  {
    lbccpFilterPred(COMPONENT_Cb, predCb, pu);
    lbccpFilterPred(COMPONENT_Cr, predCr, pu);
  }
#endif
}

void IntraPrediction::xCccmApplyModel(const PredictionUnit& pu, const ComponentID compId, CccmModel& cccmModel, int modelId, int modelThr, PelBuf &piPred)
{
  const  ClpRng& clpRng(pu.cu->cs->slice->clpRng(compId));
  Pel* samples = m_samples;

  int stepX = 1;
  int stepY = 1;
  int chromaScaleX = 0;
  int chromaScaleY = 0;

  if( pu.cccmNoSubFlag )
  {
    chromaScaleX = getChannelTypeScaleX( ChannelType::CHROMA, pu.cu->slice->getSPS()->getChromaFormatIdc() );
    chromaScaleY = getChannelTypeScaleY( ChannelType::CHROMA, pu.cu->slice->getSPS()->getChromaFormatIdc() );

    stepX = 1 << chromaScaleX;
    stepY = 1 << chromaScaleY;
  }

  int refSizeX   = m_cccmBlkArea.x - m_cccmRefArea.x; // Reference lines available left and above
  int refSizeY   = m_cccmBlkArea.y - m_cccmRefArea.y;

  CPelBuf refLumaBlk;
  CPelBuf refLumaBlk1, refLumaBlk2, refLumaBlk3;

  if( pu.cccmMultiFilterIdx == 1 )
  {
    refLumaBlk = xCccmGetLumaPuBuf( pu, &refLumaBlk1, &refLumaBlk3, &refLumaBlk2 );
  }
  else if( pu.cccmMultiFilterIdx > 1 )
  {
    refLumaBlk = xCccmGetLumaPuBuf( pu, pu.cccmMultiFilterIdx == 2 ? &refLumaBlk1 : &refLumaBlk3 );
  }
  else
  {
    refLumaBlk = xCccmGetLumaPuBuf( pu );
  }

  for (int y = 0; y < refLumaBlk.height; y += stepY )
  {
    for (int x = 0; x < refLumaBlk.width; x += stepX )
    {
      const Pel* src0 = refLumaBlk.bufAt( x, y );

      if ( modelId == 1 && src0[0] > modelThr ) // Model 1: Include only samples below or equal to the threshold
      {
        continue;
      }
      if ( modelId == 2 && src0[0] <= modelThr) // Model 2: Include only samples above the threshold
      {
        continue;
      }

      const Pel* src1 = refLumaBlk.bufAt( x, y + 1 );
      const Pel* src2 = refLumaBlk.bufAt( x, y - 1 );
       
      if( pu.cccmMultiFilterIdx == 1 )
      {
        // 7-tap cross
        samples[0] = src0[0]; // C
        samples[1] = refLumaBlk1.at( x, y ); // W
        samples[2] = refLumaBlk2.at( x, y ); // E
        samples[3] = refLumaBlk3.at( x, y );
        samples[4] = cccmModel.nonlinear( src0[0] );
        samples[5] = cccmModel.nonlinear( refLumaBlk1.at( x, y ) );
        samples[6] = cccmModel.nonlinear( refLumaBlk2.at( x, y ) );
        samples[7] = ( ( y + refSizeY + CCCM_LOC_OFFSET ) << CCCM_LOC_SHIFT ); // Y coordinate
        samples[8] = ( ( x + refSizeX + CCCM_LOC_OFFSET ) << CCCM_LOC_SHIFT ); // X coordinate
        samples[9] = cccmModel.bias();
      }
      else if( pu.cccmMultiFilterIdx == 2 )
      {
        samples[0] = src0[0]; // C
        samples[1] = src0[-1]; // W
        samples[2] = src0[1]; // E
        samples[3] = refLumaBlk1.at( x, y ); // C
        samples[4] = refLumaBlk1.at( x - 1, y ); // W
        samples[5] = refLumaBlk1.at( x + 1, y ); // E
        samples[6] = cccmModel.nonlinear( src0[0] );
        samples[7] = cccmModel.nonlinear( src0[-1] );
        samples[8] = cccmModel.nonlinear( src0[1] );
        samples[9] = ( ( x + refSizeX + CCCM_LOC_OFFSET ) << CCCM_LOC_SHIFT ); // X coordinate
        samples[10] = cccmModel.bias();
      }
      else if( pu.cccmMultiFilterIdx == 3 )
      {
        samples[0] = src0[0]; // C
        samples[1] = src2[1]; // EN
        samples[2] = src1[-1]; // WS
        samples[3] = refLumaBlk3.at( x, y ); // C
        samples[4] = refLumaBlk3.at( x + 1, y - 1 ); // EN
        samples[5] = refLumaBlk3.at( x - 1, y + 1 ); // WS
        samples[6] = cccmModel.nonlinear( src0[0] );
        samples[7] = cccmModel.nonlinear( src2[1] );
        samples[8] = cccmModel.nonlinear( src1[-1] );
        samples[9] = ( ( y + refSizeY + CCCM_LOC_OFFSET ) << CCCM_LOC_SHIFT ); // Y coordinate
        samples[10] = cccmModel.bias();
      }
      else if( pu.cccmNoSubFlag )
      {
        samples[0] = src0[0];
        samples[1] = src0[-1];
        samples[2] = src0[1];
        samples[3] = src1[0];
        samples[4] = src1[-1];
        samples[5] = src1[1];
        samples[6] = cccmModel.nonlinear( src0[0] );
        samples[7] = cccmModel.nonlinear( src1[0] );
        samples[8] = cccmModel.nonlinear( src0[1] );
        samples[9] = cccmModel.nonlinear( src0[-1] );
        samples[10] = cccmModel.bias();
      }
      else // 7-tap cross
      {
        samples[0] = src0[0]; // C
        samples[1] = src2[0]; // N
        samples[2] = src1[0]; // S
        samples[3] = src0[-1]; // W
        samples[4] = src0[1]; // E
        samples[5] = cccmModel.nonlinear( refLumaBlk.at( x, y ) );
        samples[6] = cccmModel.bias();
      }

      piPred.at( x >> chromaScaleX, y >> chromaScaleY ) = ClipPel<Pel>( cccmModel.convolve( samples ), clpRng );
    }
  }
}

void IntraPrediction::xCccmCalcModels(const PredictionUnit& pu, CccmModel& cccmModelCb, CccmModel& cccmModelCr, int modelId, int modelThr
#if JVET_AD0120_LBCCP
                                      , int trainingRange
#endif
)
{
  int areaWidth, areaHeight, refSizeX, refSizeY, refPosPicX, refPosPicY;

  const CPelBuf recoCb  = pu.cs->picture->getRecoBuf(COMPONENT_Cb);
  const CPelBuf recoCr  = pu.cs->picture->getRecoBuf(COMPONENT_Cr);
  PelBuf        refLuma;
  PelBuf        refLuma1, refLuma2, refLuma3;

  if( pu.cccmMultiFilterIdx == 1 )
  {
    refLuma = xCccmGetLumaRefBuf( pu, areaWidth, areaHeight, refSizeX, refSizeY, refPosPicX, refPosPicY, 3, &refLuma1, &refLuma3, &refLuma2 );
  }
  else if( pu.cccmMultiFilterIdx > 1 )
  {
    refLuma = xCccmGetLumaRefBuf( pu, areaWidth, areaHeight, refSizeX, refSizeY, refPosPicX, refPosPicY, 1, pu.cccmMultiFilterIdx == 2 ? &refLuma1 : &refLuma3 );
  }
  else
  {
    refLuma = xCccmGetLumaRefBuf( pu, areaWidth, areaHeight, refSizeX, refSizeY, refPosPicX, refPosPicY );
  }

  int sampleNum = 0;
  int stepX = 1;
  int stepY = 1;
  int chromaScaleX = 0;
  int chromaScaleY = 0;

  if( pu.cccmNoSubFlag )
  {
    chromaScaleX = getChannelTypeScaleX( ChannelType::CHROMA, pu.cu->slice->getSPS()->getChromaFormatIdc() );
    chromaScaleY = getChannelTypeScaleY( ChannelType::CHROMA, pu.cu->slice->getSPS()->getChromaFormatIdc() );

    stepX = 1 << chromaScaleX;
    stepY = 1 << chromaScaleY;
  }

  int chromaOffsetCb = 1 << ( pu.cu->slice->getSPS()->getBitDepth(ChannelType::CHROMA) - 1 );
  int chromaOffsetCr = 1 << ( pu.cu->slice->getSPS()->getBitDepth(ChannelType::CHROMA) - 1 );

  if ( refSizeX || refSizeY )
  {
    int refPosX = refSizeX > 0 ? refSizeX - 1 : 0;
    int refPosY = refSizeY > 0 ? refSizeY - 1 : 0;

    refPosX = ( refPosX + refPosPicX ) >> chromaScaleX;
    refPosY = ( refPosY + refPosPicY ) >> chromaScaleY;

    chromaOffsetCb = recoCb.at( refPosX, refPosY );
    chromaOffsetCr = recoCr.at( refPosX, refPosY );
  }

  int yStart = pu.cccmFlag == 2 ? refSizeY : 0;
  int yEnd = pu.cccmFlag == 3 ? refSizeY : areaHeight;
  int xStart = pu.cccmFlag == 3 ? refSizeX : 0;
  int xEnd = pu.cccmFlag == 2 ? refSizeX : areaWidth;
#if JVET_AD0120_LBCCP
  if( trainingRange != -1 )
  {
    if( pu.cccmFlag != 2 && ( refSizeY > trainingRange ) )
    {
      yStart = refSizeY - trainingRange;
    }
    if( pu.cccmFlag != 3 && ( refSizeX > trainingRange ) )
    {
      xStart = refSizeX - trainingRange;
    }
  }
#endif

  for (int y = yStart; y < yEnd; y += stepY )
  {
    for (int x = xStart; x < xEnd; x += stepX )
    {
      if ( x >= refSizeX && y >= refSizeY )
      {
        continue;
      }

      const Pel* src0 = refLuma.bufAt( x, y );

      if( modelId == 1 && src0[0] > modelThr )   // Model 1: Include only samples below or equal to the threshold
      {
        continue;
      }
      if( modelId == 2 && src0[0] <= modelThr )   // Model 2: Include only samples above the threshold
      {
        continue;
      }

      const Pel* src1 = refLuma.bufAt( x, y + 1 );
      const Pel* src2 = refLuma.bufAt( x, y - 1 );

      if( pu.cccmMultiFilterIdx == 1 )
      {
        // 7-tap cross
        m_a[0][sampleNum] = src0[0];
        m_a[1][sampleNum] = refLuma1.at( x, y );
        m_a[2][sampleNum] = refLuma2.at( x, y );
        m_a[3][sampleNum] = refLuma3.at( x, y );
        m_a[4][sampleNum] = cccmModelCb.nonlinear( src0[0] );
        m_a[5][sampleNum] = cccmModelCb.nonlinear( refLuma1.at( x, y ) );
        m_a[6][sampleNum] = cccmModelCb.nonlinear( refLuma2.at( x, y ) );
        m_a[7][sampleNum] = ( y + CCCM_LOC_OFFSET ) << CCCM_LOC_SHIFT; // Y coordinate
        m_a[8][sampleNum] = ( x + CCCM_LOC_OFFSET ) << CCCM_LOC_SHIFT; // X coordinate
        m_a[9][sampleNum] = cccmModelCb.bias();
      }
      else if( pu.cccmMultiFilterIdx == 2 )
      {
        m_a[0][sampleNum] = src0[0]; // C
        m_a[1][sampleNum] = src0[-1]; // W
        m_a[2][sampleNum] = src0[1]; // E
        m_a[3][sampleNum] = refLuma1.at( x, y ); // C
        m_a[4][sampleNum] = refLuma1.at( x - 1, y ); // W
        m_a[5][sampleNum] = refLuma1.at( x + 1, y ); // E
        m_a[6][sampleNum] = cccmModelCb.nonlinear( src0[0] );
        m_a[7][sampleNum] = cccmModelCb.nonlinear( src0[-1] );
        m_a[8][sampleNum] = cccmModelCb.nonlinear( src0[1] );
        m_a[9][sampleNum] = ( x + CCCM_LOC_OFFSET ) << CCCM_LOC_SHIFT; // X coordinate
        m_a[10][sampleNum] = cccmModelCb.bias();
      }
      else if( pu.cccmMultiFilterIdx == 3 )
      {
        m_a[0][sampleNum] = src0[0]; // C
        m_a[1][sampleNum] = src2[1]; // EN
        m_a[2][sampleNum] = src1[-1]; // WS
        m_a[3][sampleNum] = refLuma3.at( x, y ); // C
        m_a[4][sampleNum] = refLuma3.at( x + 1, y - 1 ); // EN
        m_a[5][sampleNum] = refLuma3.at( x - 1, y + 1 ); // WS
        m_a[6][sampleNum] = cccmModelCb.nonlinear( src0[0] );
        m_a[7][sampleNum] = cccmModelCb.nonlinear( src2[1] );
        m_a[8][sampleNum] = cccmModelCb.nonlinear( src1[-1] );
        m_a[9][sampleNum] = ( y + CCCM_LOC_OFFSET ) << CCCM_LOC_SHIFT; // Y coordinate
        m_a[10][sampleNum] = cccmModelCb.bias();
      }
      else if( pu.cccmNoSubFlag )
      {
        m_a[0][sampleNum] = src0[0];
        m_a[1][sampleNum] = src0[-1];
        m_a[2][sampleNum] = src0[1];
        m_a[3][sampleNum] = src1[0];
        m_a[4][sampleNum] = src1[-1];
        m_a[5][sampleNum] = src1[1];
        m_a[6][sampleNum] = cccmModelCb.nonlinear( src0[0] );
        m_a[7][sampleNum] = cccmModelCb.nonlinear( src1[0] );
        m_a[8][sampleNum] = cccmModelCb.nonlinear( src0[1] );
        m_a[9][sampleNum] = cccmModelCb.nonlinear( src0[-1] );
        m_a[10][sampleNum] = cccmModelCb.bias();
      }
      else // 7-tap cross
      {
        m_a[0][sampleNum] = src0[0]; // C
        m_a[1][sampleNum] = src2[0]; // N
        m_a[2][sampleNum] = src1[0]; // S
        m_a[3][sampleNum] = src0[-1]; // W
        m_a[4][sampleNum] = src0[1]; // E
        m_a[5][sampleNum] = cccmModelCb.nonlinear( src0[0] );
        m_a[6][sampleNum] = cccmModelCb.bias();
      }

      const int refPosX = ( refPosPicX + x ) >> chromaScaleX;
      const int refPosY = ( refPosPicY + y ) >> chromaScaleY;

      m_cb[sampleNum] = recoCb.at( refPosX, refPosY );
      m_cr[sampleNum++] = recoCr.at( refPosX, refPosY );
    }
  }

  if( !sampleNum ) // Number of samples can go to zero in the multimode case
  {
    cccmModelCb.clearModel();
    cccmModelCr.clearModel();
  }
  else
  {
    m_cccmSolver.solve2( m_a, m_cb, m_cr, sampleNum, chromaOffsetCb, chromaOffsetCr, cccmModelCb, cccmModelCr );
  }
}

// Using the same availability checking as in IntraPrediction::xFillReferenceSamples
void IntraPrediction::xCccmCalcRefArea(const PredictionUnit& pu, CompArea chromaArea)
{
  const ChannelType     chType  = ChannelType::CHROMA;
  const CodingUnit&     cu      = *pu.cu;
  const CodingStructure &cs     = *cu.cs;
  const SPS             &sps    = *cs.sps;
  const PreCalcValues   &pcv    = *cs.pcv;

  const int tuWidth      = chromaArea.width;
  const int tuHeight     = chromaArea.height;

  const bool noShift     = pcv.noChroma2x2 && chromaArea.width == 4;   // don't shift on the lowest level (chroma not-split)
  const int  compScaleX  = getComponentScaleX(chromaArea.compID, sps.getChromaFormatIdc());
  const int  compScaleY  = getComponentScaleY(chromaArea.compID, sps.getChromaFormatIdc());
  const int  unitWidth   = pcv.minCUWidth  >> (noShift ? 0 : compScaleX);
  const int  unitHeight  = pcv.minCUHeight >> (noShift ? 0 : compScaleY);

  const int  totalAboveUnits    = (2 * tuWidth + (unitWidth - 1)) / unitWidth;
  const int  totalLeftUnits     = (2 * tuHeight + (unitHeight - 1)) / unitHeight;
  const int  numAboveUnits      = std::max<int>( tuWidth / unitWidth, 1 );
  const int  numLeftUnits       = std::max<int>( tuHeight / unitHeight, 1 );
  const int  numAboveRightUnits = totalAboveUnits - numAboveUnits;
  const int  numLeftBelowUnits  = totalLeftUnits - numLeftUnits;

  static bool neighborFlags[4 * MAX_NUM_PART_IDXS_IN_CTU_WIDTH + 1] = { false }; // Just a dummy array here, content not used

  int avaiAboveRightUnits = isAboveRightAvailable( cu, chType, chromaArea.topRight(),   numAboveRightUnits, unitWidth,  (neighborFlags + totalLeftUnits + 1 + numAboveUnits) );
  int avaiLeftBelowUnits  = isBelowLeftAvailable ( cu, chType, chromaArea.bottomLeft(), numLeftBelowUnits,  unitHeight, (neighborFlags + totalLeftUnits - 1 - numLeftUnits) );

  int refSizeX, refSizeY;

  PU::getCccmRefLineNum(pu, chromaArea, refSizeX, refSizeY); // Reference lines available left and above

  int refWidth  = chromaArea.width  + refSizeX;              // Reference buffer size excluding paddings
  int refHeight = chromaArea.height + refSizeY;

  int extWidth  = avaiAboveRightUnits * unitWidth;
  int extHeight = avaiLeftBelowUnits  * unitHeight;

  refWidth  += refSizeY ? extWidth  : 0; // Add above right if above is available
  refHeight += refSizeX ? extHeight : 0; // Add below left if left is available

  m_cccmBlkArea = chromaArea;
  m_cccmRefArea = Area(chromaArea.x - refSizeX, chromaArea.y - refSizeY, refWidth, refHeight);
}

// Return downsampled luma buffer that contains PU and the reference areas above and left of the PU
PelBuf IntraPrediction::xCccmGetLumaRefBuf(const PredictionUnit& pu, int &areaWidth, int &areaHeight, int &refSizeX, int &refSizeY, int &refPosPicX, int &refPosPicY, int numBuffer, PelBuf* refLuma1, PelBuf* refLuma3, PelBuf* refLuma2) const
{
  if( pu.cccmNoSubFlag )
  {
    const int chromaScaleX = getChannelTypeScaleX( ChannelType::CHROMA, pu.cu->slice->getSPS()->getChromaFormatIdc() );
    const int chromaScaleY = getChannelTypeScaleY( ChannelType::CHROMA, pu.cu->slice->getSPS()->getChromaFormatIdc() );

    refPosPicX = m_cccmRefArea.x << chromaScaleX;                          // Position of the reference area in picture coordinates
    refPosPicY = m_cccmRefArea.y << chromaScaleY;
    refSizeX   = ((m_cccmBlkArea.x - m_cccmRefArea.x) << chromaScaleX);    // Reference lines available left and above
    refSizeY   = ((m_cccmBlkArea.y - m_cccmRefArea.y) << chromaScaleY);
    areaWidth  = m_cccmRefArea.width << chromaScaleX;                      // Reference buffer size excluding paddings
    areaHeight = m_cccmRefArea.height << chromaScaleY;

    int refStride = areaWidth + 2 * (CCCM_FILTER_PADDING << chromaScaleX); // Including paddings required for the 2D filter
    int refOrigin = refStride * (CCCM_FILTER_PADDING << chromaScaleY) + (CCCM_FILTER_PADDING << chromaScaleX);
    return PelBuf(m_cccmLumaBuf[0] + refOrigin, refStride, areaWidth, areaHeight); // Points to the top-left corner of the reference area 
  }

  refSizeX   = m_cccmBlkArea.x - m_cccmRefArea.x; // Reference lines available left and above
  refSizeY   = m_cccmBlkArea.y - m_cccmRefArea.y;
  areaWidth  = m_cccmRefArea.width;               // Reference buffer size excluding paddings
  areaHeight = m_cccmRefArea.height;
  refPosPicX = m_cccmRefArea.x;                   // Position of the reference area in picture coordinates
  refPosPicY = m_cccmRefArea.y;

  int refStride = areaWidth + 2 * CCCM_FILTER_PADDING; // Including paddings required for the 2D filter
  int refOrigin = refStride * CCCM_FILTER_PADDING + CCCM_FILTER_PADDING;

  if (numBuffer == 0)
  {
    return PelBuf(m_cccmLumaBuf[1] + refOrigin, refStride, areaWidth, areaHeight); // Points to the top-left corner of the reference area
  }
  else if (numBuffer == 1)
  {
    if (pu.cccmMultiFilterIdx == 2)
    {
      *refLuma1 = PelBuf(m_cccmLumaBuf[2] + refOrigin, refStride, areaWidth, areaHeight);
    }
    else
    {
      *refLuma1 = PelBuf(m_cccmLumaBuf[4] + refOrigin, refStride, areaWidth, areaHeight);
    }
    return PelBuf(m_cccmLumaBuf[1] + refOrigin, refStride, areaWidth, areaHeight); // Points to the top-left corner of the reference area
  }
  else
  {
    *refLuma1 = PelBuf(m_cccmLumaBuf[2] + refOrigin, refStride, areaWidth, areaHeight);
    *refLuma2 = PelBuf(m_cccmLumaBuf[3] + refOrigin, refStride, areaWidth, areaHeight);
    *refLuma3 = PelBuf(m_cccmLumaBuf[4] + refOrigin, refStride, areaWidth, areaHeight);
    return PelBuf(m_cccmLumaBuf[1] + refOrigin, refStride, areaWidth, areaHeight); // Points to the top-left corner of the reference area
  }
}

// Return downsampled luma buffer for a PU
PelBuf IntraPrediction::xCccmGetLumaPuBuf(const PredictionUnit& pu, CPelBuf* refLuma1, CPelBuf* refLuma3, CPelBuf* refLuma2) const
{
  if( pu.cccmNoSubFlag )
  {
    const int chromaScaleX = getChannelTypeScaleX( ChannelType::CHROMA, pu.cu->slice->getSPS()->getChromaFormatIdc() );
    const int chromaScaleY = getChannelTypeScaleY( ChannelType::CHROMA, pu.cu->slice->getSPS()->getChromaFormatIdc() );

    int refSizeX = ((m_cccmBlkArea.x - m_cccmRefArea.x) << chromaScaleX); // Reference lines available left and above
    int refSizeY = ((m_cccmBlkArea.y - m_cccmRefArea.y) << chromaScaleY);
    int tuWidth  = m_cccmBlkArea.width << chromaScaleX;
    int tuHeight = m_cccmBlkArea.height << chromaScaleY;

    int refStride = (m_cccmRefArea.width + 2 * CCCM_FILTER_PADDING) << chromaScaleX; // Including paddings required for the 2D filter
    int refOrigin = refStride * (refSizeY + (CCCM_FILTER_PADDING << chromaScaleY)) + refSizeX + (CCCM_FILTER_PADDING << chromaScaleX);
    return PelBuf(m_cccmLumaBuf[0] + refOrigin, refStride, tuWidth, tuHeight);  // Points to the top-left corner of the block
  }

  int refSizeX  = m_cccmBlkArea.x - m_cccmRefArea.x; // Reference lines available left and above
  int refSizeY  = m_cccmBlkArea.y - m_cccmRefArea.y;
  int tuWidth   = m_cccmBlkArea.width;
  int tuHeight  = m_cccmBlkArea.height;
  int refStride = m_cccmRefArea.width + 2 * CCCM_FILTER_PADDING; // Including paddings required for the 2D filter
  int refOrigin = refStride * (refSizeY + CCCM_FILTER_PADDING) + refSizeX + CCCM_FILTER_PADDING;

  if (pu.cccmMultiFilterIdx == 0)
  {
    return PelBuf(m_cccmLumaBuf[1] + refOrigin, refStride, tuWidth, tuHeight);  // Points to the top-left corner of the block
  }
  else if (pu.cccmMultiFilterIdx > 1)
  {
    if (pu.cccmMultiFilterIdx == 2)
    {
      *refLuma1 = PelBuf(m_cccmLumaBuf[2] + refOrigin, refStride, tuWidth, tuHeight);
    }
    else
    {
      *refLuma1 = PelBuf(m_cccmLumaBuf[4] + refOrigin, refStride, tuWidth, tuHeight);
    }
    return PelBuf(m_cccmLumaBuf[1] + refOrigin, refStride, tuWidth, tuHeight);  // Points to the top-left corner of the block
  }
  else
  {
    *refLuma1 = PelBuf(m_cccmLumaBuf[2] + refOrigin, refStride, tuWidth, tuHeight);
    *refLuma2 = PelBuf(m_cccmLumaBuf[3] + refOrigin, refStride, tuWidth, tuHeight);
    *refLuma3 = PelBuf(m_cccmLumaBuf[4] + refOrigin, refStride, tuWidth, tuHeight);
    return PelBuf(m_cccmLumaBuf[1] + refOrigin, refStride, tuWidth, tuHeight);  // Points to the top-left corner of the block
  }
}

// Calculate a single downsampled luma reference value (copied from IntraPrediction::xGetLumaRecPixels)
Pel IntraPrediction::xCccmGetLumaVal(const PredictionUnit& pu, const CPelBuf pi, const int x, const int y, int downsFilterIdx) const
{
  const Pel* piSrc = pi.buf;
  const ptrdiff_t iRecStride = pi.stride;
  Pel ypval = 0;
  if (pu.cccmNoSubFlag || pu.chromaFormat == ChromaFormat::_444)
  {
    ypval = piSrc[x + iRecStride * y];
  }
  else if (pu.chromaFormat == ChromaFormat::_422)
  {
    int s = 2;
    int offLeft = x > 0 ? -1 : 0;
    s += piSrc[2 * x + iRecStride * y] * 2;
    s += piSrc[2 * x + offLeft + iRecStride * y];
    s += piSrc[2 * x + 1 + iRecStride * y];
    ypval = s >> 2;
  }
  else if (pu.cs->sps->getCclmCollocatedChromaFlag())
  {
    int s = 4;
    int offLeft = x > 0 ? -1 : 0;
    int offAbove = y > 0 ? -1 : 0;
    s += piSrc[2 * x + iRecStride * 2 * y] * 4;
    s += piSrc[2 * x + offLeft + iRecStride * 2 * y];
    s += piSrc[2 * x + 1 + iRecStride * 2 * y];
    s += piSrc[2 * x + iRecStride * (2 * y + 1)];
    s += piSrc[2 * x + iRecStride * (2 * y + offAbove)];
    ypval = s >> 3;
  }
  else
  {
    const int lumaPosPicX1 = 2 * x;
    const int lumaPosPicY1 = 2 * y;
    int lumaPosPicX0 = lumaPosPicX1 - 1; lumaPosPicX0 = lumaPosPicX0 < 0 ? 0 : lumaPosPicX0;
    const int lumaPosPicX2 = lumaPosPicX1 + 1;
    const int lumaPosPicY2 = lumaPosPicY1 + 1;
    const ptrdiff_t shift0 = iRecStride * lumaPosPicY1;
    const ptrdiff_t shift1 = iRecStride * lumaPosPicY2;

    if (downsFilterIdx == 0)
    {
      int s = 4;

      s += piSrc[lumaPosPicX1 + shift0] * 2;
      s += piSrc[lumaPosPicX0 + shift0];
      s += piSrc[lumaPosPicX2 + shift0];
      s += piSrc[lumaPosPicX1 + shift1] * 2;
      s += piSrc[lumaPosPicX0 + shift1];
      s += piSrc[lumaPosPicX2 + shift1];
      ypval = s >> 3;
    }
    else if (downsFilterIdx == 1)
    {
      int s = 0;

      s += piSrc[lumaPosPicX0 + shift0];
      s -= piSrc[lumaPosPicX2 + shift0];
      s += piSrc[lumaPosPicX0 + shift1];
      s -= piSrc[lumaPosPicX2 + shift1];

      ypval = s < 0 ? 0 : s;
    }
    else if (downsFilterIdx == 2)
    {
      int s = 0;

      s += piSrc[lumaPosPicX0 + shift0];
      s += piSrc[lumaPosPicX1 + shift0] * 2;
      s += piSrc[lumaPosPicX2 + shift0];
      s -= piSrc[lumaPosPicX0 + shift1];
      s -= piSrc[lumaPosPicX1 + shift1] * 2;
      s -= piSrc[lumaPosPicX2 + shift1];

      ypval = s < 0 ? 0 : s;
    }
    else
    {
      int s = 0;

      s -= piSrc[lumaPosPicX0 + shift0];
      s += piSrc[lumaPosPicX1 + shift0];
      s += piSrc[lumaPosPicX2 + shift0] * 2;
      s -= piSrc[lumaPosPicX0 + shift1] * 2;
      s -= piSrc[lumaPosPicX1 + shift1];
      s += piSrc[lumaPosPicX2 + shift1];

      ypval = s < 0 ? 0 : s;
    }
  }

  return ypval - m_cccmLumaOffset; // Note: this could have also been included in the rounding offset s to avoid the extra sample based operation
}

int IntraPrediction::xCccmCalcRefAver(const PredictionUnit& pu
#if JVET_AD0120_LBCCP
                                      ,int trainingRange
#endif
) const
{
  int areaWidth, areaHeight, refSizeX, refSizeY, refPosPicX, refPosPicY;

  PelBuf refLuma = xCccmGetLumaRefBuf(pu, areaWidth, areaHeight, refSizeX, refSizeY, refPosPicX, refPosPicY);

  int numSamples = 0;
  int sumSamples = 0;

#if JVET_AD0120_LBCCP
  if (trainingRange != -1)
  {
    CPelBuf refLumaBlk = xCccmGetLumaPuBuf(pu);
    const auto divShift = floorLog2(refLumaBlk.height) + floorLog2(refLumaBlk.width);
    const auto offset   = 1 << (divShift - 1);
    for (int y = 0; y < refLumaBlk.height; y++)
    {
      for (int x = 0; x < refLumaBlk.width; x++)
      {
        sumSamples += refLumaBlk.at(x, y);
      }
    }
    return (sumSamples + offset) >> divShift;
  }
#endif
  if( pu.cccmFlag == 1 || pu.cccmFlag == 3 )
  {
    // above samples
    for( int y = 0; y < refSizeY; y++ )
    {
      for( int x = (pu.cccmFlag == 3 ? refSizeX : 0); x < areaWidth; x++ )
      {
        sumSamples += refLuma.at( x, y );
        numSamples++;
      }
    }
  }

  if( pu.cccmFlag == 1 || pu.cccmFlag == 2 )
  {
    // left samples
    for (int y = refSizeY; y < areaHeight; y++)
    {
      for (int x = 0; x < refSizeX; x++)
      {
        sumSamples += refLuma.at(x, y);
        numSamples++;
      }
    }
  }  

#if JVET_AJ0237_INTERNAL_12BIT
  const int bd = pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA);
  return numSamples == 0 ? (1 << (bd - 1)) : xCccmDivideLowPrec(sumSamples, numSamples, DECIM_BITS(bd));
#else
  return numSamples == 0 ? 512 : xCccmDivideLowPrec(sumSamples, numSamples);
#endif
}

void IntraPrediction::xCccmCreateLumaRef(const PredictionUnit& pu, CompArea chromaArea)
{
  const CPelBuf recoLuma = pu.cs->picture->getRecoBuf(COMPONENT_Y);
  const int  maxPosPicX  = pu.cs->picture->chromaSize().width  - 1;
  const int  maxPosPicY  = pu.cs->picture->chromaSize().height - 1;

  xCccmCalcRefArea(pu, chromaArea); // Find the reference area

  int areaWidth, areaHeight, refSizeX, refSizeY, refPosPicX, refPosPicY;

  PelBuf refLuma;
  PelBuf refLuma1, refLuma2, refLuma3;

  if( pu.cccmMultiFilterIdx == 1 )
  {
    refLuma = xCccmGetLumaRefBuf( pu, areaWidth, areaHeight, refSizeX, refSizeY, refPosPicX, refPosPicY, 3, &refLuma1, &refLuma3, &refLuma2 );
  }
  else if( pu.cccmMultiFilterIdx > 1 )
  {
    refLuma = xCccmGetLumaRefBuf( pu, areaWidth, areaHeight, refSizeX, refSizeY, refPosPicX, refPosPicY, 1, pu.cccmMultiFilterIdx == 2 ? &refLuma1 : &refLuma3 );
  }
  else
  {
    refLuma = xCccmGetLumaRefBuf( pu, areaWidth, areaHeight, refSizeX, refSizeY, refPosPicX, refPosPicY );
  }

  int puBorderX = refSizeX + m_cccmBlkArea.width;
  int puBorderY = refSizeY + m_cccmBlkArea.height;

  xCccmSetLumaRefValue( pu );

  // Generate down-sampled luma for the area covering both the PU and the top/left reference areas (+ top and left paddings)
  for (int y = -CCCM_FILTER_PADDING; y < areaHeight; y++)
  {
    for (int x = -CCCM_FILTER_PADDING; x < areaWidth; x++)
    {
      if (( x >= puBorderX && y >= refSizeY ) ||
        ( y >= puBorderY && x >= refSizeX ))
      {
        continue;
      }

      int chromaPosPicX = refPosPicX + x;
      int chromaPosPicY = refPosPicY + y;

      chromaPosPicX = chromaPosPicX < 0 ? 0 : chromaPosPicX > maxPosPicX ? maxPosPicX : chromaPosPicX;
      chromaPosPicY = chromaPosPicY < 0 ? 0 : chromaPosPicY > maxPosPicY ? maxPosPicY : chromaPosPicY;

      refLuma.at( x, y ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, chromaPosPicY);
      if (pu.cccmMultiFilterIdx == 1)
      {
        refLuma1.at( x, y ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, chromaPosPicY, 1);
        refLuma2.at( x, y ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, chromaPosPicY, 2);
        refLuma3.at( x, y ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, chromaPosPicY, 3);
      }
      else if (pu.cccmMultiFilterIdx == 2)
      {
        refLuma1.at( x, y ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, chromaPosPicY, 1);
      }
      else if (pu.cccmMultiFilterIdx == 3)
      {
        refLuma3.at( x, y ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, chromaPosPicY, 3);
      }
    }
  }

  CHECK( CCCM_FILTER_PADDING != 1, "Only padding with one sample implemented" );

  // Pad right of top reference area
  for (int y = -1; y < refSizeY; y++)
  {
    const int shift = areaWidth - 1;
    refLuma.at( areaWidth, y ) = refLuma.at( shift, y );
    if (pu.cccmMultiFilterIdx == 1)
    {
      refLuma1.at( areaWidth, y ) = refLuma1.at( shift, y );
      refLuma2.at( areaWidth, y ) = refLuma2.at( shift, y );
      refLuma3.at( areaWidth, y ) = refLuma3.at( shift, y );
    }
    else if (pu.cccmMultiFilterIdx == 2)
    {
      refLuma1.at( areaWidth, y ) = refLuma1.at( shift, y );
    }
    else if (pu.cccmMultiFilterIdx == 3)
    {
      refLuma3.at( areaWidth, y ) = refLuma3.at( shift, y );
    }
  }

  // Pad right of PU
  for (int y = refSizeY; y < puBorderY; y++)
  {
    const int shift = puBorderX - 1;
    refLuma.at( puBorderX, y ) = refLuma.at( shift, y );
    if (pu.cccmMultiFilterIdx == 1)
    {
      refLuma1.at( puBorderX, y ) = refLuma1.at( shift, y );
      refLuma2.at( puBorderX, y ) = refLuma2.at( shift, y );
      refLuma3.at( puBorderX, y ) = refLuma3.at( shift, y );
    }
    else if (pu.cccmMultiFilterIdx == 2)
    {
      refLuma1.at( puBorderX, y ) = refLuma1.at( shift, y );
    }
    else if (pu.cccmMultiFilterIdx == 3)
    {
      refLuma3.at( puBorderX, y ) = refLuma3.at( shift, y );
    }
  }

  // Pad right of left reference area
  for (int y = puBorderY; y < areaHeight; y++)
  {
    const int shift = refSizeX - 1;
    refLuma.at( refSizeX, y ) = refLuma.at( shift, y );
    if (pu.cccmMultiFilterIdx == 1)
    {
      refLuma1.at( refSizeX, y ) = refLuma1.at( shift, y );
      refLuma2.at( refSizeX, y ) = refLuma2.at( shift, y );
      refLuma3.at( refSizeX, y ) = refLuma3.at( shift, y );
    }
    else if (pu.cccmMultiFilterIdx == 2)
    {
      refLuma1.at( refSizeX, y ) = refLuma1.at( shift, y );
    }
    else if (pu.cccmMultiFilterIdx == 3)
    {
      refLuma3.at( refSizeX, y ) = refLuma3.at( shift, y );
    }
  }

  // Pad below left reference area
  for (int x = -1; x < refSizeX + 1; x++)
  {
    const int shift = areaHeight - 1;
    refLuma.at( x, areaHeight ) = refLuma.at( x, shift );
    if (pu.cccmMultiFilterIdx == 1)
    {
      refLuma1.at( x, areaHeight ) = refLuma1.at( x, shift );
      refLuma2.at( x, areaHeight ) = refLuma2.at( x, shift );
      refLuma3.at( x, areaHeight ) = refLuma3.at( x, shift );
    }
    else if (pu.cccmMultiFilterIdx == 2)
    {
      refLuma1.at( x, areaHeight ) = refLuma1.at( x, shift );
    }
    else if (pu.cccmMultiFilterIdx == 3)
    {
      refLuma3.at( x, areaHeight ) = refLuma3.at( x, shift );
    }
  }

  // Pad below PU
  for (int x = refSizeX; x < puBorderX + 1; x++)
  {
    const int shift = puBorderY - 1;
    refLuma.at( x, puBorderY ) = refLuma.at( x, shift );
    if (pu.cccmMultiFilterIdx == 1)
    {
      refLuma1.at( x, puBorderY ) = refLuma1.at( x, shift );
      refLuma2.at( x, puBorderY ) = refLuma2.at( x, shift );
      refLuma3.at( x, puBorderY ) = refLuma3.at( x, shift );
    }
    else if (pu.cccmMultiFilterIdx == 2)
    {
      refLuma1.at( x, puBorderY ) = refLuma1.at( x, shift );
    }
    else if (pu.cccmMultiFilterIdx == 3)
    {
      refLuma3.at( x, puBorderY ) = refLuma3.at( x, shift );
    }
  }

  // Pad below right reference area
  for (int x = puBorderX + 1; x < areaWidth + 1; x++)
  {
    const int shift = refSizeY - 1;
    refLuma.at( x, refSizeY ) = refLuma.at( x, shift );
    if (pu.cccmMultiFilterIdx == 1)
    {
      refLuma1.at( x, refSizeY ) = refLuma1.at( x, shift );
      refLuma2.at( x, refSizeY ) = refLuma2.at( x, shift );
      refLuma3.at( x, refSizeY ) = refLuma3.at( x, shift );
    }
    else if (pu.cccmMultiFilterIdx == 2)
    {
      refLuma1.at( x, refSizeY ) = refLuma1.at( x, shift );
    }
    else if (pu.cccmMultiFilterIdx == 3)
    {
      refLuma3.at( x, refSizeY ) = refLuma3.at( x, shift );
    }
  }

  // In dualtree we can also use luma from the right and below (if not on CTU/picture boundary)
  if ( CS::isDualITree( *pu.cs ) )
  {
    int ctuWidth  = pu.cs->sps->getMaxCUWidth()  >> getComponentScaleX(COMPONENT_Cb, pu.chromaFormat);
    int ctuHeight = pu.cs->sps->getMaxCUHeight() >> getComponentScaleY(COMPONENT_Cb, pu.chromaFormat);

    // Samples right of top reference area
    int padPosPicX = refPosPicX + areaWidth;

    if ( padPosPicX <= maxPosPicX && (padPosPicX % ctuWidth) )
    {
      for (int y = -1; y < refSizeY; y++)
      {
        int chromaPosPicY = refPosPicY + y;
        chromaPosPicY     = chromaPosPicY < 0 ? 0 : chromaPosPicY > maxPosPicY ? maxPosPicY : chromaPosPicY;

        refLuma.at( areaWidth, y ) = xCccmGetLumaVal(pu, recoLuma, padPosPicX, chromaPosPicY);
        if (pu.cccmMultiFilterIdx == 1)
        {
          refLuma1.at( areaWidth, y ) = xCccmGetLumaVal(pu, recoLuma, padPosPicX, chromaPosPicY, 1);
          refLuma2.at( areaWidth, y ) = xCccmGetLumaVal(pu, recoLuma, padPosPicX, chromaPosPicY, 2);
          refLuma3.at( areaWidth, y ) = xCccmGetLumaVal(pu, recoLuma, padPosPicX, chromaPosPicY, 3);
        }
        else if (pu.cccmMultiFilterIdx == 2)
        {
          refLuma1.at( areaWidth, y ) = xCccmGetLumaVal(pu, recoLuma, padPosPicX, chromaPosPicY, 1);
        }
        else if (pu.cccmMultiFilterIdx == 3)
        {
          refLuma3.at( areaWidth, y ) = xCccmGetLumaVal(pu, recoLuma, padPosPicX, chromaPosPicY, 3);
        }
      }
    }

    // Samples right of PU
    padPosPicX = refPosPicX + puBorderX;

    if ( padPosPicX <= maxPosPicX && (padPosPicX % ctuWidth) )
    {
      for (int y = refSizeY; y < puBorderY; y++)
      {
        int chromaPosPicY = refPosPicY + y;
        chromaPosPicY     = chromaPosPicY < 0 ? 0 : chromaPosPicY > maxPosPicY ? maxPosPicY : chromaPosPicY;

        refLuma.at( puBorderX, y ) = xCccmGetLumaVal(pu, recoLuma, padPosPicX, chromaPosPicY);
        if (pu.cccmMultiFilterIdx == 1)
        {
          refLuma1.at( puBorderX, y ) = xCccmGetLumaVal(pu, recoLuma, padPosPicX, chromaPosPicY, 1);
          refLuma2.at( puBorderX, y ) = xCccmGetLumaVal(pu, recoLuma, padPosPicX, chromaPosPicY, 2);
          refLuma3.at( puBorderX, y ) = xCccmGetLumaVal(pu, recoLuma, padPosPicX, chromaPosPicY, 3);
        }
        else if (pu.cccmMultiFilterIdx == 2)
        {
          refLuma1.at( puBorderX, y ) = xCccmGetLumaVal(pu, recoLuma, padPosPicX, chromaPosPicY, 1);
        }
        else if (pu.cccmMultiFilterIdx == 3)
        {
          refLuma3.at( puBorderX, y ) = xCccmGetLumaVal(pu, recoLuma, padPosPicX, chromaPosPicY, 3);
        }
      }
    }

    // Samples right of left reference area
    padPosPicX = refPosPicX + refSizeX;

    if ( padPosPicX <= maxPosPicX )
    {
      for (int y = puBorderY; y < areaHeight; y++)
      {
        int chromaPosPicY = refPosPicY + y;
        chromaPosPicY     = chromaPosPicY < 0 ? 0 : chromaPosPicY > maxPosPicY ? maxPosPicY : chromaPosPicY;

        refLuma.at( refSizeX, y ) = xCccmGetLumaVal(pu, recoLuma, padPosPicX, chromaPosPicY);
        if (pu.cccmMultiFilterIdx == 1)
        {
          refLuma1.at( refSizeX, y ) = xCccmGetLumaVal(pu, recoLuma, padPosPicX, chromaPosPicY, 1);
          refLuma2.at( refSizeX, y ) = xCccmGetLumaVal(pu, recoLuma, padPosPicX, chromaPosPicY, 2);
          refLuma3.at( refSizeX, y ) = xCccmGetLumaVal(pu, recoLuma, padPosPicX, chromaPosPicY, 3);
        }
        else if (pu.cccmMultiFilterIdx == 2)
        {
          refLuma1.at( refSizeX, y ) = xCccmGetLumaVal(pu, recoLuma, padPosPicX, chromaPosPicY, 1);
        }
        else if (pu.cccmMultiFilterIdx == 3)
        {
          refLuma3.at( refSizeX, y ) = xCccmGetLumaVal(pu, recoLuma, padPosPicX, chromaPosPicY, 3);
        }
      }
    }

    // Samples below left reference area
    int padPosPicY = refPosPicY + areaHeight;

    if ( padPosPicY <= maxPosPicY && (padPosPicY % ctuHeight) )
    {
      for (int x = -1; x < refSizeX + 1; x++)
      {
        int chromaPosPicX = refPosPicX + x;
        chromaPosPicX     = chromaPosPicX < 0 ? 0 : chromaPosPicX > maxPosPicX ? maxPosPicX : chromaPosPicX;

        refLuma.at( x, areaHeight ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, padPosPicY);
        if (pu.cccmMultiFilterIdx == 1)
        {
          refLuma1.at( x, areaHeight ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, padPosPicY, 1);
          refLuma2.at( x, areaHeight ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, padPosPicY, 2);
          refLuma3.at( x, areaHeight ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, padPosPicY, 3);
        }
        else if (pu.cccmMultiFilterIdx == 2)
        {
          refLuma1.at( x, areaHeight ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, padPosPicY, 1);
        }
        else if (pu.cccmMultiFilterIdx == 3)
        {
          refLuma3.at( x, areaHeight ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, padPosPicY, 3);
        }
      }
    }

    // Samples below PU
    padPosPicY = refPosPicY + puBorderY;

    if ( padPosPicY <= maxPosPicY && (padPosPicY % ctuHeight) )
    {
      for (int x = refSizeX; x < puBorderX; x++) // Just go to PU border as the next sample may be out of CTU (and not needed anyways)
      {
        int chromaPosPicX = refPosPicX + x;
        chromaPosPicX     = chromaPosPicX < 0 ? 0 : chromaPosPicX > maxPosPicX ? maxPosPicX : chromaPosPicX;

        refLuma.at( x, puBorderY ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, padPosPicY);
        if (pu.cccmMultiFilterIdx == 1)
        {
          refLuma1.at( x, puBorderY ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, padPosPicY, 1);
          refLuma2.at( x, puBorderY ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, padPosPicY, 2);
          refLuma3.at( x, puBorderY ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, padPosPicY, 3);
        }
        else if (pu.cccmMultiFilterIdx == 2)
        {
          refLuma1.at( x, puBorderY ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, padPosPicY, 1);
        }
        else if (pu.cccmMultiFilterIdx == 3)
        {
          refLuma3.at( x, puBorderY ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, padPosPicY, 3);
        }
      }
    }

    // Samples below right reference area
    padPosPicY = refPosPicY + refSizeY;

    if ( padPosPicY <= maxPosPicY )
    {
      // Avoid going outside of right CTU border where these samples are not yet available
      int puPosPicX        = m_cccmBlkArea.x;
      int ctuRightEdgeDist = ctuWidth - (puPosPicX % ctuWidth) + refSizeX;
      int lastPosX         = ctuRightEdgeDist < areaWidth ? ctuRightEdgeDist : areaWidth;

      for (int x = puBorderX + 1; x < lastPosX; x++) // Just go to ref area border as the next sample may be out of CTU (and not needed anyways)
      {
        int chromaPosPicX = refPosPicX + x;
        chromaPosPicX     = chromaPosPicX < 0 ? 0 : chromaPosPicX > maxPosPicX ? maxPosPicX : chromaPosPicX;

        refLuma.at( x, refSizeY ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, padPosPicY);
        if (pu.cccmMultiFilterIdx == 1)
        {
          refLuma1.at( x, refSizeY ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, padPosPicY, 1);
          refLuma2.at( x, refSizeY ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, padPosPicY, 2);
          refLuma3.at( x, refSizeY ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, padPosPicY, 3);
        }
        else if (pu.cccmMultiFilterIdx == 2)
        {
          refLuma1.at( x, refSizeY ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, padPosPicY, 1);
        }
        else if (pu.cccmMultiFilterIdx == 3)
        {
          refLuma3.at( x, refSizeY ) = xCccmGetLumaVal(pu, recoLuma, chromaPosPicX, padPosPicY, 3);
        }
      }
    }
  }
}

void IntraPrediction::xCccmCreateLumaNoSubRef( const PredictionUnit& pu, CompArea chromaArea )
{
  const CPelBuf recoLuma = pu.cs->picture->getRecoBuf( COMPONENT_Y );
  const int  maxPosPicX = pu.cs->picture->lumaSize().width - 1;
  const int  maxPosPicY = pu.cs->picture->lumaSize().height - 1;

  xCccmCalcRefArea( pu, chromaArea ); // Find the reference area

  int areaWidth, areaHeight, refSizeX, refSizeY, refPosPicX, refPosPicY;

  CHECK( !pu.cccmNoSubFlag, "cccmNoSubFlag shall be enabled" );

  PelBuf refLuma = xCccmGetLumaRefBuf( pu, areaWidth, areaHeight, refSizeX, refSizeY, refPosPicX, refPosPicY );

  const int chromaScaleX = getChannelTypeScaleX( ChannelType::CHROMA, pu.cu->slice->getSPS()->getChromaFormatIdc() );
  const int chromaScaleY = getChannelTypeScaleY( ChannelType::CHROMA, pu.cu->slice->getSPS()->getChromaFormatIdc() );

  int puBorderX = refSizeX + (m_cccmBlkArea.width << chromaScaleX);
  int puBorderY = refSizeY + (m_cccmBlkArea.height << chromaScaleY);

  xCccmSetLumaRefValue( pu );

  const int filterPaddingX = CCCM_FILTER_PADDING << chromaScaleX;
  const int filterPaddingY = CCCM_FILTER_PADDING << chromaScaleY;

  // luma for the area covering both the PU and the top/left reference areas (+ top and left paddings)
  for( int y = -filterPaddingY; y < areaHeight; y++ )
  {
    for( int x = -filterPaddingX; x < areaWidth; x++ )
    {
      if( (x >= puBorderX && y >= refSizeY) || (y >= puBorderY && x >= refSizeX) )
      {
        continue;
      }

      int chromaPosPicX = refPosPicX + x;
      int chromaPosPicY = refPosPicY + y;

      chromaPosPicX = chromaPosPicX < 0 ? 0 : chromaPosPicX > maxPosPicX ? maxPosPicX : chromaPosPicX;
      chromaPosPicY = chromaPosPicY < 0 ? 0 : chromaPosPicY > maxPosPicY ? maxPosPicY : chromaPosPicY;

      refLuma.at( x, y ) = xCccmGetLumaVal( pu, recoLuma, chromaPosPicX, chromaPosPicY );
    }
  }

  // Pad right of top reference area
  for( int x = 0; x < filterPaddingX; x++ )
  {
    for( int y = -filterPaddingY; y < refSizeY; y++ )
    {
      refLuma.at( areaWidth + x, y ) = refLuma.at( areaWidth - 1, y );
    }

    // Pad right of PU
    for( int y = refSizeY; y < puBorderY; y++ )
    {
      refLuma.at( puBorderX + x, y ) = refLuma.at( puBorderX - 1, y );
    }

    // Pad right of left reference area
    for( int y = puBorderY; y < areaHeight; y++ )
    {
      refLuma.at( refSizeX + x, y ) = refLuma.at( refSizeX - 1, y );
    }
  }

  for( int y = 0; y < filterPaddingY; y++ )
  {
    // Pad below left reference area
    for( int x = -filterPaddingX; x < refSizeX + filterPaddingX; x++ )
    {
      refLuma.at( x, areaHeight + y ) = refLuma.at( x, areaHeight - 1 );
    }

    // Pad below PU
    for( int x = refSizeX; x < puBorderX + filterPaddingX; x++ )
    {
      refLuma.at( x, puBorderY + y ) = refLuma.at( x, puBorderY - 1 );
    }

    // Pad below right reference area
    for( int x = puBorderX + filterPaddingX; x < areaWidth + filterPaddingX; x++ )
    {
      refLuma.at( x, refSizeY + y ) = refLuma.at( x, refSizeY - 1 );
    }
  }

  // In dualtree we can also use luma from the right and below (if not on CTU/picture boundary)
  if( CS::isDualITree( *pu.cs ) )
  {
    int ctuWidth = pu.cs->sps->getMaxCUWidth() >> getComponentScaleX( COMPONENT_Cb, pu.chromaFormat );
    int ctuHeight = pu.cs->sps->getMaxCUHeight() >> getComponentScaleY( COMPONENT_Cb, pu.chromaFormat );

    // Samples right of top reference area
    int padPosPicX = refPosPicX + areaWidth;

    if( padPosPicX <= maxPosPicX && (padPosPicX % ctuWidth) )
    {
      for( int y = -filterPaddingY; y < refSizeY; y++ )
      {
        int chromaPosPicY = refPosPicY + y;
        chromaPosPicY = chromaPosPicY < 0 ? 0 : chromaPosPicY > maxPosPicY ? maxPosPicY : chromaPosPicY;

        for( int x = 0; x < filterPaddingX; x++ )
        {
          refLuma.at( areaWidth + x, y ) = xCccmGetLumaVal( pu, recoLuma, padPosPicX, chromaPosPicY );
        }
      }
    }

    // Samples right of PU
    padPosPicX = refPosPicX + puBorderX;

    if( padPosPicX <= maxPosPicX && (padPosPicX % ctuWidth) )
    {
      for( int y = refSizeY; y < puBorderY; y++ )
      {
        int chromaPosPicY = refPosPicY + y;
        chromaPosPicY = chromaPosPicY < 0 ? 0 : chromaPosPicY > maxPosPicY ? maxPosPicY : chromaPosPicY;

        for( int x = 0; x < filterPaddingX; x++ )
        {
          refLuma.at( puBorderX + x, y ) = xCccmGetLumaVal( pu, recoLuma, padPosPicX, chromaPosPicY );
        }
      }
    }

    // Samples right of left reference area
    padPosPicX = refPosPicX + refSizeX;

    if( padPosPicX <= maxPosPicX )
    {
      for( int y = puBorderY; y < areaHeight; y++ )
      {
        int chromaPosPicY = refPosPicY + y;
        chromaPosPicY = chromaPosPicY < 0 ? 0 : chromaPosPicY > maxPosPicY ? maxPosPicY : chromaPosPicY;

        for( int x = 0; x < filterPaddingX; x++ )
        {
          refLuma.at( refSizeX + x, y ) = xCccmGetLumaVal( pu, recoLuma, padPosPicX, chromaPosPicY );
        }
      }
    }

    // Samples below left reference area
    int padPosPicY = refPosPicY + areaHeight;

    if( padPosPicY <= maxPosPicY && (padPosPicY % ctuHeight) )
    {
      for( int x = -filterPaddingX; x < refSizeX + filterPaddingX; x++ )
      {
        int chromaPosPicX = refPosPicX + x;
        chromaPosPicX = chromaPosPicX < 0 ? 0 : chromaPosPicX > maxPosPicX ? maxPosPicX : chromaPosPicX;

        for( int y = 0; y < filterPaddingY; y++ )
        {
          refLuma.at( x, areaHeight + y ) = xCccmGetLumaVal( pu, recoLuma, chromaPosPicX, padPosPicY );
        }
      }
    }

    // Samples below PU
    padPosPicY = refPosPicY + puBorderY;

    if( padPosPicY <= maxPosPicY && (padPosPicY % ctuHeight) )
    {
      for( int x = refSizeX; x < puBorderX; x++ ) // Just go to PU border as the next sample may be out of CTU (and not needed anyways)
      {
        int chromaPosPicX = refPosPicX + x;
        chromaPosPicX = chromaPosPicX < 0 ? 0 : chromaPosPicX > maxPosPicX ? maxPosPicX : chromaPosPicX;

        for( int y = 0; y < filterPaddingY; y++ )
        {
          refLuma.at( x, puBorderY + y ) = xCccmGetLumaVal( pu, recoLuma, chromaPosPicX, padPosPicY );
        }
      }
    }

    // Samples below right reference area
    padPosPicY = refPosPicY + refSizeY;

    if( padPosPicY <= maxPosPicY )
    {
      // Avoid going outside of right CTU border where these samples are not yet available
      int puPosPicX = pu.blocks[COMPONENT_Cb].x;
      int ctuRightEdgeDist = ctuWidth - (puPosPicX % ctuWidth) + refSizeX;
      int lastPosX = ctuRightEdgeDist < areaWidth ? ctuRightEdgeDist : areaWidth;

      for( int x = puBorderX + 1; x < lastPosX; x++ ) // Just go to ref area border as the next sample may be out of CTU (and not needed anyways)
      {
        int chromaPosPicX = refPosPicX + x;
        chromaPosPicX = chromaPosPicX < 0 ? 0 : chromaPosPicX > maxPosPicX ? maxPosPicX : chromaPosPicX;

        for( int y = 0; y < filterPaddingY; y++ )
        {
          refLuma.at( x, refSizeY + y ) = xCccmGetLumaVal( pu, recoLuma, chromaPosPicX, padPosPicY );
        }
      }
    }
  }
}

#if JVET_AD0120_LBCCP
uint32_t IntraPrediction::xCalculateCCLMcost(const PredictionUnit &pu, const ComponentID compID, int intraDir, const CompArea &chromaArea, const CclmModel &cclmModel)
{
  int    srcStride = 0;
  PelBuf temp;

#if MMLM
  if ((intraDir == MDLM_L_IDX) || (intraDir == MDLM_T_IDX) || (intraDir == MMLM_L_IDX) || (intraDir == MMLM_T_IDX) || (m_encPreRDRun && intraDir == MMLM_CHROMA_IDX))
#else
  if ((intraDir == MDLM_L_IDX) || (intraDir == MDLM_T_IDX))
#endif
  {
    srcStride = 2 * MAX_CU_SIZE + 1;
    temp      = PelBuf(m_pMdlmTemp + srcStride + 1, srcStride, Size(chromaArea));
  }
  else
  {
    srcStride = MAX_CU_SIZE + 1;
    temp      = PelBuf(m_piTemp + srcStride + 1, srcStride, Size(chromaArea));
  }
  uint32_t totalSAD = 0;

  const SizeType cWidth  = chromaArea.width;
  const SizeType cHeight = chromaArea.height;
  CodingStructure  &cs = *(pu.cs);
  const CodingUnit &cu = *(pu.cu);

  const bool aboveAvailable = cu.cs->getCU(cu.blocks[compID].pos().offset(0, -1), toChannelType(compID)) ? true : false;
  const bool leftAvailable  = cu.cs->getCU(cu.blocks[compID].pos().offset(-1, 0), toChannelType(compID)) ? true : false;

  Pel *srcColor0, *curChroma0;

  srcColor0 = temp.bufAt(0, 0);

  PelBuf chromaReco = cs.picture->getRecoBuf(chromaArea);

  Pel      *curChromaBuf = chromaReco.buf;
  ptrdiff_t curStride    = chromaReco.stride;

  if (aboveAvailable)
  {
    curChroma0 = curChromaBuf - curStride;
    Pel *src   = srcColor0 - srcStride;
#if MMLM
    if (PU::isMultiModeLM(pu.intraDir[ChannelType::CHROMA]))
    {
      Pel predChroma;
      for (int pos = 0; pos < cWidth; pos++)
      {
        if (src[pos] <= cclmModel.yThres)
        {
          predChroma = ClipPel(rightShift(cclmModel.a * src[pos], cclmModel.shift) + cclmModel.b, pu.cs->slice->clpRng(compID));
        }
        else
        {
          predChroma = ClipPel(rightShift(cclmModel.a2 * src[pos], cclmModel.shift2) + cclmModel.b2, pu.cs->slice->clpRng(compID));
        }
        totalSAD += abs(predChroma - curChroma0[pos]);
      }
    }
    else
#endif
    {
      for (int pos = 0; pos < cWidth; pos++)
      {
        Pel predChroma = ClipPel(rightShift(cclmModel.a * src[pos], cclmModel.shift) + cclmModel.b, pu.cs->slice->clpRng(compID));
        totalSAD += abs(predChroma - curChroma0[pos]);
      }
    }
  }

  if (leftAvailable)
  {
    curChroma0 = curChromaBuf - 1;

    Pel *src = srcColor0 - 1;

#if MMLM
    if (PU::isMultiModeLM(pu.intraDir[ChannelType::CHROMA]))
    {
      Pel predChroma;
      for (int pos = 0; pos < cHeight; pos++)
      {
        if (src[pos * srcStride] <= cclmModel.yThres)
        {
          predChroma = ClipPel(rightShift(cclmModel.a * src[pos * srcStride], cclmModel.shift) + cclmModel.b, pu.cs->slice->clpRng(compID));
        }
        else
        {
          predChroma = ClipPel(rightShift(cclmModel.a2 * src[pos * srcStride], cclmModel.shift2) + cclmModel.b2, pu.cs->slice->clpRng(compID));
        }
        totalSAD += abs(predChroma - curChroma0[pos * curStride]);
      }
    }
    else
#endif
    {
      for (int pos = 0; pos < cHeight; pos++)
      {
        Pel predChroma = ClipPel(rightShift(cclmModel.a * src[pos * srcStride], cclmModel.shift) + cclmModel.b, pu.cs->slice->clpRng(compID));
        totalSAD += abs(predChroma - curChroma0[pos * curStride]);
      }
    }
  }

  return totalSAD;
}

void IntraPrediction::applyChromaLM(const ComponentID compID, PelBuf &piPred, const PredictionUnit &pu, const CompArea &chromaArea, int intraDir, const CclmModel &cclmModel)
{
  int    iLumaStride = 0;
  PelBuf temp;

#if MMLM
  if ((intraDir == MDLM_L_IDX) || (intraDir == MDLM_T_IDX) || (intraDir == MMLM_L_IDX) || (intraDir == MMLM_T_IDX) || (m_encPreRDRun && intraDir == MMLM_CHROMA_IDX))
#else
  if ((intraDir == MDLM_L_IDX) || (intraDir == MDLM_T_IDX))
#endif
  {
    iLumaStride = 2 * MAX_CU_SIZE + 1;
    temp        = PelBuf(m_pMdlmTemp + iLumaStride + 1, iLumaStride, Size(chromaArea));
  }
  else
  {
    iLumaStride = MAX_CU_SIZE + 1;
    temp        = PelBuf(m_piTemp + iLumaStride + 1, iLumaStride, Size(chromaArea));
  }

  piPred.copyFrom(temp);
#if MMLM
  if (PU::isMultiModeLM(pu.intraDir[ChannelType::CHROMA]))
  {
    Pel *pPred        = piPred.bufAt(0, 0);
    Pel *pLuma        = temp.bufAt(0, 0);
    ptrdiff_t  uiPredStride = piPred.stride;
    int  uiCWidth     = chromaArea.width;
    int  uiCHeight    = chromaArea.height;

    for (int i = 0; i < uiCHeight; i++)
    {
      for (int j = 0; j < uiCWidth; j++)
      {
        if (pLuma[j] <= cclmModel.yThres)
        {
          pPred[j] = (Pel) ClipPel(((cclmModel.a * pLuma[j]) >> cclmModel.shift) + cclmModel.b, pu.cs->slice->clpRng(compID));
        }
        else
        {
          pPred[j] = (Pel) ClipPel(((cclmModel.a2 * pLuma[j]) >> cclmModel.shift2) + cclmModel.b2, pu.cs->slice->clpRng(compID));
        }
      }
      pPred += uiPredStride;
      pLuma += iLumaStride;
    }
  }
  else
  {
#endif
    piPred.linearTransform(cclmModel.a, cclmModel.shift, cclmModel.b, true, pu.cs->slice->clpRng(compID));
#if MMLM
  }
#endif
}

uint32_t IntraPrediction::xCalculateCCCMcost(const PredictionUnit &pu, const ComponentID compID, int intraDir, const CompArea &chromaArea, CccmModel cccmModel[2], int modelThr)
{
  ptrdiff_t    srcStride = 0;

  CHECK( compID != chromaArea.compID, "Invalid component ID");

  const ClpRng &clpRng(pu.cu->cs->slice->clpRng(compID));
  Pel* samples = m_samples;

  CPelBuf temp = xCccmGetLumaPuBuf(pu);

  uint32_t totalSAD = 0;

  const SizeType cWidth  = chromaArea.width;
  const SizeType cHeight = chromaArea.height;

  CodingStructure  &cs = *(pu.cs);
  const CodingUnit &cu = *(pu.cu);

  const bool aboveAvailable = cu.cs->getCU(cu.blocks[compID].pos().offset(0, -1), toChannelType(compID)) ? true : false;
  const bool leftAvailable  = cu.cs->getCU(cu.blocks[compID].pos().offset(-1, 0), toChannelType(compID)) ? true : false;
  const bool checkAbove = aboveAvailable && (pu.cccmFlag != 2);
  const bool checkLeft  = leftAvailable && (pu.cccmFlag != 3);

  const Pel *srcColor0, *curChroma0;

  srcColor0 = temp.bufAt(0, 0);
  srcStride = temp.stride;

  PelBuf chromaReco = cs.picture->getRecoBuf(chromaArea);

  Pel      *curChromaBuf = chromaReco.buf;
  ptrdiff_t curStride    = chromaReco.stride;

  if (checkAbove)
  {
    curChroma0     = curChromaBuf - curStride;
    const Pel *src = srcColor0 - srcStride;

    Pel predChroma;
    for (int pos = 0; pos < cWidth; pos++, src++)
    {
      samples[0] = *src;                 // C
      samples[1] = *(src - srcStride);   // N
      samples[2] = *(src + srcStride);   // S
      samples[3] = *(src - 1);           // W
      samples[4] = *(src + 1);           // E
      samples[5] = cccmModel[0].nonlinear(*src);
      samples[6] = cccmModel[0].bias();

#if MMLM
      if (PU::isMultiModeLM(pu.intraDir[ChannelType::CHROMA]))
      {
        if (*src <= modelThr)
        {
          predChroma = ClipPel<Pel>(cccmModel[0].convolve(samples), clpRng);
        }
        else
        {
          predChroma = ClipPel<Pel>(cccmModel[1].convolve(samples), clpRng);
        }
      }
      else
#endif
        predChroma = ClipPel<Pel>(cccmModel[0].convolve(samples), clpRng);

      totalSAD += abs(predChroma - curChroma0[pos]);
    }
  }

  if (checkLeft)
  {
    curChroma0 = curChromaBuf - 1;

    const Pel *src = srcColor0 - 1;

    Pel predChroma;
    for (int pos = 0; pos < cHeight; pos++, src += srcStride)
    {
      samples[0] = *src;                 // C
      samples[1] = *(src - srcStride);   // N
      samples[2] = *(src + srcStride);   // S
      samples[3] = *(src - 1);           // W
      samples[4] = *(src + 1);           // E
      samples[5] = cccmModel[0].nonlinear(*src);
      samples[6] = cccmModel[0].bias();

#if MMLM
      if (PU::isMultiModeLM(pu.intraDir[ChannelType::CHROMA]))
      {
        if (*src <= modelThr)
        {
          predChroma = ClipPel<Pel>(cccmModel[0].convolve(samples), clpRng);
        }
        else
        {
          predChroma = ClipPel<Pel>(cccmModel[1].convolve(samples), clpRng);
        }
      }
      else
#endif
        predChroma = ClipPel<Pel>(cccmModel[0].convolve(samples), clpRng);
      totalSAD += abs(predChroma - curChroma0[pos * curStride]);
    }
  }

  return totalSAD;
}
#endif

#if JVET_AD0120_LBCCP
void IntraPrediction::lbccpFilterPred(const ComponentID compID, PelBuf &piPred, const PredictionUnit &pu)
{
  CodingUnit   &cu          = *pu.cu;
  ChannelType   channelType = toChannelType(compID);
  int           W           = pu.blocks[compID].width;
  int           H           = pu.blocks[compID].height;
  const CPelBuf recoBuf     = pu.cs->picture->getRecoBuf(compID);

  ptrdiff_t  recStride = recoBuf.stride;
  const Pel *pRec      = &recoBuf.buf[pu.blocks[compID].y * recStride + pu.blocks[compID].x];
  ptrdiff_t  tmpStride = MAX_CU_SIZE + 2;
  Pel       *pTmp      = m_pLbccpTemp;
  ptrdiff_t  preStride = piPred.stride;
  Pel       *pPre      = piPred.buf;

  const bool aboveAvailable      = isPosAvailable(cu, channelType, cu.blocks[compID].pos().offset(0, -1)) ? true : false;
  const bool leftAvailable       = isPosAvailable(cu, channelType, cu.blocks[compID].pos().offset(-1, 0)) ? true : false;
  const bool leftAboveAvailable  = isPosAvailable(cu, channelType, cu.blocks[compID].pos().offset(-1, -1)) ? true : false;
  const bool aboveRightAvailable = isPosAvailable(cu, channelType, cu.blocks[compID].pos().offset(W, -1)) ? true : false;
  const bool leftBelowAvailable  = isPosAvailable(cu, channelType, cu.blocks[compID].pos().offset(-1, H)) ? true : false;

  for (int y = 0; y < H; y++)
  {
    memcpy(&pTmp[1 + (y + 1) * tmpStride], &pPre[y * preStride], sizeof(Pel) * W);
    pTmp[(y + 1) * tmpStride + 1 + W] = pTmp[(y + 1) * tmpStride + W];
  }
  memcpy(&pTmp[1 + (H + 1) * tmpStride], &pTmp[1 + H * tmpStride], sizeof(Pel) * (W + 1));

  if (aboveAvailable)
  {
    memcpy(&pTmp[1], &pRec[-1 * recStride], sizeof(Pel) * W);
  }
  else
  {
    memcpy(&pTmp[1], &pTmp[1 + tmpStride], sizeof(Pel) * W);
  }

  if (leftAvailable)
  {
    for (int y = 0; y < H; y++)
    {
      pTmp[(y + 1) * tmpStride] = pRec[y * recStride - 1];
    }
  }
  else
  {
    for (int y = 0; y < H; y++)
    {
      pTmp[(y + 1) * tmpStride] = pTmp[(y + 1) * tmpStride + 1];
    }
  }

  if (leftAboveAvailable)
  {
    pTmp[0] = pRec[-recStride - 1];
  }
  else
  {
    pTmp[0] = (pTmp[1] + pTmp[tmpStride] + 1) >> 1;
  }

  if (aboveRightAvailable)
  {
    pTmp[W + 1] = pRec[-recStride + W];
  }
  else
  {
    pTmp[W + 1] = pTmp[W];
  }

  if (leftBelowAvailable)
  {
    pTmp[(H + 1) * tmpStride] = pRec[-1 + H * recStride];
  }
  else
  {
    pTmp[(H + 1) * tmpStride] = pTmp[H * tmpStride];
  }

  pTmp = &m_pLbccpTemp[1 + tmpStride];


  for (int y = 0; y < H; y++)
  {
    for (int x = 0; x < W; x++)
    {
      int sum                 = pTmp[(y -1)* tmpStride + x-1  ] +  pTmp[(y -1)* tmpStride + x]  +  pTmp[(y -1)* tmpStride + x + 1] + pTmp[y * tmpStride + x - 1]  + 8 * pTmp[y * tmpStride + x] + pTmp[y * tmpStride + x + 1] + pTmp[(y + 1) * tmpStride + x - 1] + pTmp[(y + 1) * tmpStride + x] + pTmp[(y + 1) * tmpStride + x + 1];
      pPre[y * preStride + x] = (sum + 8) >> 4;
    }
  }
}
#endif

void IntraPrediction::xCccmSetLumaRefValue(const PredictionUnit& pu)
{
  int lumaPosX = m_cccmBlkArea.x << getComponentScaleX(COMPONENT_Cb, pu.cu->chromaFormat);
  int lumaPosY = m_cccmBlkArea.y << getComponentScaleY(COMPONENT_Cb, pu.cu->chromaFormat);

  if (lumaPosX || lumaPosY)
  {
    lumaPosX = lumaPosX ? lumaPosX - 1 : 0;
    lumaPosY = lumaPosY ? lumaPosY - 1 : 0;

    m_cccmLumaOffset = pu.cs->picture->getRecoBuf(COMPONENT_Y).at(lumaPosX, lumaPosY);
  }
  else
  {
    m_cccmLumaOffset = 1 << (pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA) - 1);
  }
}
#endif

#if CONVO_CROSS_COMP_MODEL
#if JVET_AJ0237_INTERNAL_12BIT
void CccmCovariance::gaussBacksubstitution( TCccmCoeff* x, int numEq, int col, int round, int bits)
#else
void CccmCovariance::gaussBacksubstitution( TCccmCoeff* x, int numEq, int col )
#endif
{
  x[numEq-1] = C[numEq-1][col];

  for( int i = numEq-2; i >= 0; i-- )
  {
    x[i] = C[i][col];

    for( int j = i+1; j < numEq; j++ )
    {
#if JVET_AJ0237_INTERNAL_12BIT
      x[i] -= FIXED_MULT(C[i][j], x[j], round, bits);
#else
      x[i] -= FIXED_MULT(C[i][j], x[j]);
#endif
    }
  }
}

void CccmCovariance::gaussElimination( TCccmCoeff A[CCCM_NUM_PARAMS_MAX][CCCM_NUM_PARAMS_MAX], TCccmCoeff* y0, TCccmCoeff* x0, TCccmCoeff* y1, TCccmCoeff* x1, int numEq, int numFilters, int bd
#if INTER_CCCM || JVET_AL0153_ALF_CCCM
  , const bool interCccmMode
#endif
)
{ 
  int colChr0 = numEq;
  int colChr1 = numEq + 1;
#if INTER_CCCM || JVET_AL0153_ALF_CCCM
  int reg = interCccmMode ? 1 : 2 << (bd - 8);
#else
  int reg = 2 << (bd - 8);
#endif
#if JVET_AJ0237_INTERNAL_12BIT
  const int decimBits = DECIM_BITS(bd);
  const int decimRound = (1 << (decimBits - 1));
#endif

  // Create an [M][M+2] matrix system (could have been done already when calculating auto/cross-correlations)
  for( int i = 0; i < numEq; i++ )
  {
    for( int j = 0; j < numEq; j++ )
    {
      C[i][j] = j >= i ? A[i][j] : A[j][i];
    }

    C[i][i]      += reg; // Regularization
    C[i][colChr0] = y0[i];
    C[i][colChr1] = numFilters == 2 ? y1[i] : 0; // Only applicable if solving for 2 filters at the same time
  }

  for( int i = 0; i < numEq; i++ )
  {
    TCccmCoeff *src = C[i];
    TCccmCoeff diag = src[i] < 1 ? 1 : src[i];

    int scale, round, shift;
#if JVET_AJ0237_INTERNAL_12BIT
    xGetDivScaleRoundShift(diag, decimBits, scale, round, shift);
#else
    xGetDivScaleRoundShift(diag, scale, round, shift);
#endif    

    for( int j = i+1; j < numEq+numFilters; j++ )
    {
      src[j] = ( int64_t(src[j]) * scale + round ) >> shift;
    }

    for( int j = i + 1; j < numEq; j++ )
    {
      TCccmCoeff *dst  = C[j];
      TCccmCoeff scale = dst[i];

      // On row j all elements with k < i+1 are now zero (not zeroing those here as backsubstitution does not need them)
      for( int k = i + 1; k < numEq+numFilters; k++ )
      {
#if JVET_AJ0237_INTERNAL_12BIT
        dst[k] -= FIXED_MULT(scale, src[k], decimRound, decimBits);
#else
        dst[k] -= FIXED_MULT(scale, src[k]);
#endif
      }
    }
  }

  // Solve with backsubstitution
  if ( numFilters == 2 )
  {
#if JVET_AJ0237_INTERNAL_12BIT
    gaussBacksubstitution(x0, numEq, colChr0, decimRound, decimBits);
    gaussBacksubstitution(x1, numEq, colChr1, decimRound, decimBits);
#else
    gaussBacksubstitution(x0, numEq, colChr0);
    gaussBacksubstitution(x1, numEq, colChr1);
#endif
  }
  else
  {
#if JVET_AJ0237_INTERNAL_12BIT
    gaussBacksubstitution(x0, numEq, colChr0, decimRound, decimBits);
#else
    gaussBacksubstitution(x0, numEq, colChr0);
#endif
  }
}

void CccmCovariance::solve1( const Pel A[CCCM_NUM_PARAMS_MAX][CCCM_REF_SAMPLES_MAX], const Pel* C, const int sampleNum, const int chromaOffset, CccmModel& model )
{
  const int numParams = model.getNumParams();

  CHECK( CCCM_REF_SAMPLES_MAX < sampleNum, "Insufficient buffer size" );
  CHECK( CCCM_NUM_PARAMS_MAX < numParams, "Insufficient buffer size" );

  for( int i = 0; i < numParams; i++ )
  {
    memset( ATA[i], 0x00, sizeof( TCccmCoeff ) * numParams );
  }
  memset( ATCb, 0x00, sizeof( TCccmCoeff ) * numParams );

  for( int coli0 = 0; coli0 < numParams; coli0++ )
  {
    for( int coli1 = coli0; coli1 < numParams; coli1++ )
    {
      const Pel *col0 = A[coli0];
      const Pel *col1 = A[coli1];

      for( int rowi = 0; rowi < sampleNum; rowi++ )
      {
        ATA[coli0][coli1] += col0[rowi] * col1[rowi];
      }
    }
  }

  for( int coli = 0; coli < numParams; coli++ )
  {
    const Pel *col = A[coli];

    for( int rowi = 0; rowi < sampleNum; rowi++ )
    {
      ATCb[coli] += col[rowi] * C[rowi];
    }
  }

  // Remove chromaOffset from stats to update cross-correlation
  for( int coli = 0; coli < numParams; coli++ )
  {
    ATCb[coli] = ATCb[coli] - ((ATA[coli][numParams - 1] * chromaOffset) >> (model.bd - 1));
  }

  // Scale the matrix and vector to selected dynamic range
#if JVET_AJ0237_INTERNAL_12BIT
  int matrixShift = ((model.bd > 10) ? CCCM_MATRIX_BITS_HBD : ( CCCM_MATRIX_BITS)) - 2 * model.bd - ceilLog2(sampleNum);
#else
  int matrixShift = CCCM_MATRIX_BITS - 2 * modelCb.bd - ceilLog2( sampleNum );
#endif

  if( matrixShift > 0 )
  {
    for( int coli0 = 0; coli0 < numParams; coli0++ )
    {
      for( int coli1 = coli0; coli1 < numParams; coli1++ )
      {
        ATA[coli0][coli1] <<= matrixShift;
      }
    }

    for( int coli = 0; coli < numParams; coli++ )
    {
      ATCb[coli] <<= matrixShift;
    }
  }
  else if( matrixShift < 0 )
  {
    matrixShift = -matrixShift;

    for( int coli0 = 0; coli0 < numParams; coli0++ )
    {
      for( int coli1 = coli0; coli1 < numParams; coli1++ )
      {
        ATA[coli0][coli1] >>= matrixShift;
      }
    }

    for( int coli = 0; coli < numParams; coli++ )
    {
      ATCb[coli] >>= matrixShift;
    }
  }

  // Solve the filter coefficients
  gaussElimination(ATA, ATCb, model.params.data(), nullptr, nullptr, numParams, 1, model.bd);

  // Add the chroma offset to bias term (after shifting up by CCCM_DECIM_BITS and down by cccmModelCb.bd - 1)
#if JVET_AJ0237_INTERNAL_12BIT
  model.params[numParams - 1] += chromaOffset << (model.decimBits - (model.bd - 1));
#else
  model.params[numParams - 1] += chromaOffset << (CCCM_DECIM_BITS - (model.bd - 1));
#endif
}

void CccmCovariance::solve2( const Pel A[CCCM_NUM_PARAMS_MAX][CCCM_REF_SAMPLES_MAX], const Pel* Cb, const Pel* Cr, const int sampleNum, const int chromaOffsetCb, const int chromaOffsetCr, CccmModel& modelCb, CccmModel& modelCr
#if INTER_CCCM
  , const bool interCccmMode
#endif
)
{
  const int numParams = modelCb.getNumParams();

  CHECK( modelCr.getNumParams() != numParams, "Chroma number of parameters don't match" );
  CHECK( CCCM_REF_SAMPLES_MAX < sampleNum, "Insufficient buffer size" );
  CHECK( CCCM_NUM_PARAMS_MAX < numParams, "Insufficient buffer size" );

  // Calculate autocorrelation matrix and cross-correlation vector
  for( int i = 0; i < numParams; i++ )
  {
    memset( ATA[i], 0x00, sizeof( TCccmCoeff ) * numParams );
  }
  memset( ATCb, 0x00, sizeof( TCccmCoeff ) * numParams );
  memset( ATCr, 0x00, sizeof( TCccmCoeff ) * numParams );

  for( int coli0 = 0; coli0 < numParams; coli0++ )
  {
    for( int coli1 = coli0; coli1 < numParams; coli1++ )
    {
      const Pel *col0 = A[coli0];
      const Pel *col1 = A[coli1];

      for( int rowi = 0; rowi < sampleNum; rowi++ )
      {
        ATA[coli0][coli1] += col0[rowi] * col1[rowi];
      }
    }
  }

  for( int coli = 0; coli < numParams; coli++ )
  {
    const Pel *col = A[coli];

    for( int rowi = 0; rowi < sampleNum; rowi++ )
    {
      ATCb[coli] += col[rowi] * Cb[rowi];
      ATCr[coli] += col[rowi] * Cr[rowi];
    }
  }

  // Remove chromaOffset from stats to update cross-correlation
  for( int coli = 0; coli < numParams; coli++ )
  {
    ATCb[coli] = ATCb[coli] - ((ATA[coli][numParams - 1] * chromaOffsetCb) >> (modelCb.bd - 1));
    ATCr[coli] = ATCr[coli] - ((ATA[coli][numParams - 1] * chromaOffsetCr) >> (modelCr.bd - 1));
  }

  // Scale the matrix and vector to selected dynamic range
  CHECK( modelCb.bd != modelCr.bd, "Bitdepth of Cb and Cr is different" );
#if INTER_CCCM
#if JVET_AJ0237_INTERNAL_12BIT
  int matrixShift = ((modelCb.bd > 10) ? CCCM_MATRIX_BITS_HBD : (interCccmMode ? 28 : CCCM_MATRIX_BITS)) - 2 * modelCb.bd - ceilLog2(sampleNum);
#else
  int matrixShift = (interCccmMode ? 28 : CCCM_MATRIX_BITS) - 2 * modelCb.bd - ceilLog2( sampleNum );
#endif
#else
  int matrixShift = CCCM_MATRIX_BITS - 2 * modelCb.bd - ceilLog2( sampleNum );
#endif

  if( matrixShift > 0 )
  {
    for( int coli0 = 0; coli0 < numParams; coli0++ )
    {
      for( int coli1 = coli0; coli1 < numParams; coli1++ )
      {
        ATA[coli0][coli1] <<= matrixShift;
      }
    }

    for( int coli = 0; coli < numParams; coli++ )
    {
      ATCb[coli] <<= matrixShift;
    }

    for( int coli = 0; coli < numParams; coli++ )
    {
      ATCr[coli] <<= matrixShift;
    }
  }
  else if( matrixShift < 0 )
  {
    matrixShift = -matrixShift;

    for( int coli0 = 0; coli0 < numParams; coli0++ )
    {
      for( int coli1 = coli0; coli1 < numParams; coli1++ )
      {
        ATA[coli0][coli1] >>= matrixShift;
      }
    }

    for( int coli = 0; coli < numParams; coli++ )
    {
      ATCb[coli] >>= matrixShift;
    }

    for( int coli = 0; coli < numParams; coli++ )
    {
      ATCr[coli] >>= matrixShift;
    }
  }

  // Solve the filter coefficients
  gaussElimination(ATA, ATCb, modelCb.params.data(), ATCr, modelCr.params.data(), numParams, 2, modelCb.bd
#if INTER_CCCM
    , interCccmMode
#endif
  );

  // Add the chroma offset to bias term (after shifting up by CCCM_DECIM_BITS and down by cccmModelCb.bd - 1)
#if JVET_AJ0237_INTERNAL_12BIT
  modelCb.params[numParams - 1] += chromaOffsetCb << (modelCb.decimBits - (modelCb.bd - 1));
  modelCr.params[numParams - 1] += chromaOffsetCr << (modelCr.decimBits - (modelCr.bd - 1));
#else
  modelCb.params[numParams - 1] += chromaOffsetCb << (CCCM_DECIM_BITS - (modelCb.bd - 1));
  modelCr.params[numParams - 1] += chromaOffsetCr << (CCCM_DECIM_BITS - (modelCr.bd - 1));
#endif
}
#endif

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
void IntraPrediction::filterPredInsideProbeLine(const ComponentID compID, const PredictionUnit &pu, bool isAbove)
{
  if (!pu.lbccpFlag)
  {
    return;
  }

  CodingUnit   &cu = *pu.cu;
  int           W = pu.blocks[compID].width;
  int           H = pu.blocks[compID].height;

  const CPelBuf recoBuf = pu.cs->picture->getRecoBuf(compID);
  const ptrdiff_t  recStride = recoBuf.stride;
  const Pel *pRec = &recoBuf.buf[pu.blocks[compID].y * recStride + pu.blocks[compID].x];

  Pel       *pTmp = m_pLbccpTemp;
  const int  tmpStride = MAX_CU_SIZE + 2;

  if (isAbove)
  {
    Pel       *pTopProbeTemplate = m_decoderDerivedCcpProbeTemplateT[compID - 1];
    const int  topTmpStride = MAX_CU_SIZE + 2;

    bool isAvailable = cu.cs->getCU(cu.blocks[compID].pos().offset(0, -3), toChannelType(compID)) ? true : false;
    if (!isAvailable)
    {
      memcpy(&pTmp[1], &pTopProbeTemplate[1 + topTmpStride], sizeof(Pel) * W);
    }
    else
    {
      memcpy(&pTmp[1], &pTopProbeTemplate[1], sizeof(Pel) * W);
    }
    pTmp[1 + W] = pTmp[W]; // pad right    
    for (int y = 1; y < 3; y++)
    {
      memcpy(&pTmp[1 + y * tmpStride], &pTopProbeTemplate[1 + y * topTmpStride], sizeof(Pel) * W);
      pTmp[1 + y * tmpStride + W] = pTmp[y * tmpStride + W]; // pad right     
    }

    for (int y = 0; y < 3; y++)
    {
      isAvailable = cu.cs->getCU(cu.blocks[compID].pos().offset(-1, y - 2), toChannelType(compID)) ? true : false;
      if (isAvailable) // pad left
      {
        pTmp[y * tmpStride] = pRec[(y - 2) * recStride - 1];
      }
      else
      {
        pTmp[y * tmpStride] = pTmp[y * tmpStride + 1];
      }
    }

    pTmp = &m_pLbccpTemp[1 + tmpStride];
    pTopProbeTemplate = &m_decoderDerivedCcpProbeTemplateT[compID - 1][1 + topTmpStride];
    for (int x = 0; x < W; x++)
    {
      int sum = *(pTmp + x - tmpStride - 1) + *(pTmp + x - tmpStride) + *(pTmp + x - tmpStride + 1) + *(pTmp + x - 1) + 8 * (*(pTmp + x)) + *(pTmp + x + 1)
      + *(pTmp + x + tmpStride - 1) + *(pTmp + x + tmpStride) + *(pTmp + x + tmpStride + 1);
      pTopProbeTemplate[x] = (sum + 8) >> 4;
    }
  }
  else
  {
    Pel       *pLeftProbeTemplate = m_decoderDerivedCcpProbeTemplateL[compID - 1];
    const int  leftTmpStride = 3;

    bool isAvailable = cu.cs->getCU(cu.blocks[compID].pos().offset(-3, 0), toChannelType(compID)) ? true : false;
    for (int y = 0; y < H; y++)
    {
      if (!isAvailable)
      {
        pTmp[(y + 1) * tmpStride] = pLeftProbeTemplate[(y + 1) * leftTmpStride + 1];
      }
      else
      {
        pTmp[(y + 1) * tmpStride] = pLeftProbeTemplate[(y + 1) * leftTmpStride];
      }
      pTmp[(y + 1) * tmpStride + 1] = pLeftProbeTemplate[(y + 1) * leftTmpStride + 1];
      pTmp[(y + 1) * tmpStride + 2] = pLeftProbeTemplate[(y + 1) * leftTmpStride + 2];
    }
    memcpy(&pTmp[(H + 1) * tmpStride], &pTmp[H * tmpStride], sizeof(Pel) * 3);

    for (int x = -2; x < 1; x++)
    {
      isAvailable = cu.cs->getCU(cu.blocks[compID].pos().offset(x, -1), toChannelType(compID)) ? true : false;
      if (isAvailable)
      {
        pTmp[x + 2] = pRec[-recStride + x];
      }
      else
      {
        pTmp[x + 2] = pTmp[x + 2 + tmpStride];
      }
    }

    pTmp = &m_pLbccpTemp[1 + tmpStride];
    pLeftProbeTemplate = &m_decoderDerivedCcpProbeTemplateL[compID - 1][1 + leftTmpStride];
    for (int y = 0; y < H; y++)
    {
      int sum = *(pTmp + (y - 1) * tmpStride - 1) + *(pTmp + (y - 1) * tmpStride) + *(pTmp + (y - 1) * tmpStride + 1) + *(pTmp + y * tmpStride - 1) + 8 * (*(pTmp + y * tmpStride))
      + *(pTmp + y * tmpStride + 1) + *(pTmp + (y + 1) * tmpStride - 1) + *(pTmp + (y + 1) * tmpStride) + *(pTmp + (y + 1) * tmpStride + 1);
      pLeftProbeTemplate[y * leftTmpStride] = (sum + 8) >> 4;
    }
  }
}

void IntraPrediction::predDecoderDerivedIntraCCCMFusions(PredictionUnit& pu, PelBuf &predCb, PelBuf &predCr, std::vector<DecoderDerivedCcpCandidate> &decoderDerivedCcpList)
{
  if (!decoderDerivedCcpList[0].isFusion)
  {
    return;
  }

  int width = predCb.width;
  int height = predCb.height;
  const UnitArea localUnitArea(pu.chromaFormat, Area(0, 0, width, height));
  PelBuf predLmBufferCb = m_tempBuffer[0].getBuf(localUnitArea.Y());
  PelBuf predLmBufferCr = m_tempBuffer[1].getBuf(localUnitArea.Y());

#if DDCCP_CCP_MODEL_STORAGE_FIX
  PredictionUnit pu2 = pu;

  pu2.intraDir[ChannelType::CHROMA] = decoderDerivedCcpList[1].lmIndex;
  pu2.cccmFlag = decoderDerivedCcpList[1].isCccm;
  pu2.lbccpFlag = decoderDerivedCcpList[1].isLbccp;
  if (!pu2.cccmFlag)
  {
    predIntraChromaLM(COMPONENT_Cb, predLmBufferCb, pu2, pu2.Cb(), pu2.intraDir[ChannelType::CHROMA]);
    predIntraChromaLM(COMPONENT_Cr, predLmBufferCr, pu2, pu2.Cr(), pu2.intraDir[ChannelType::CHROMA]);
  }
  else
  {
    predIntraCCCM(pu2, predLmBufferCb, predLmBufferCr, pu2.intraDir[ChannelType::CHROMA]);
  }
#else
  pu.intraDir[ChannelType::CHROMA] = decoderDerivedCcpList[1].lmIndex;
  pu.cccmFlag = decoderDerivedCcpList[1].isCccm;
  pu.lbccpFlag = decoderDerivedCcpList[1].isLbccp;
  if (!pu.cccmFlag)
  {
    predIntraChromaLM(COMPONENT_Cb, predLmBufferCb, pu, pu.Cb(), pu.intraDir[ChannelType::CHROMA]);
    predIntraChromaLM(COMPONENT_Cr, predLmBufferCr, pu, pu.Cr(), pu.intraDir[ChannelType::CHROMA]);
  }
  else
  {
    predIntraCCCM(pu, predLmBufferCb, predLmBufferCr, pu.intraDir[ChannelType::CHROMA]);
  }
#endif

  Pel *pelPredCb = predCb.buf;
  Pel *pelLmCb = predLmBufferCb.buf;
  Pel *pelPredCr = predCr.buf;
  Pel *pelLmCr = predLmBufferCr.buf;

  int  w0 = 3;
  int  w1 = 1;
  int  shift = 2;

  for (int y = 0; y < height; y++)
  {
    for (int x = 0; x < width; x++)
    {
      int blend = pelPredCb[x] * w0;
      blend += pelLmCb[x] * w1;
      blend += 2;
      pelPredCb[x] = (Pel)(blend >> shift);

      blend = pelPredCr[x] * w0;
      blend += pelLmCr[x] * w1;
      blend += 2;
      pelPredCr[x] = (Pel)(blend >> shift);
    }
    pelPredCb += predCb.stride;
    pelLmCb += predLmBufferCb.stride;
    pelPredCr += predCr.stride;
    pelLmCr += predLmBufferCr.stride;
  }
}

int IntraPrediction::ddccpFusionTemplateCost(const PredictionUnit& pu, const ComponentID compID, const CompArea& chromaArea, int candIdx0, int candIdx1, int cost0, int cost1)
{
  const SizeType cWidth = chromaArea.width;
  const SizeType cHeight = chromaArea.height;

  CodingStructure  &cs = *(pu.cs);
  const CodingUnit &cu = *(pu.cu);

  const bool aboveAvailable = cu.cs->getCU(cu.blocks[compID].pos().offset(0, -1), toChannelType(compID)) ? true : false;
  const bool leftAvailable = cu.cs->getCU(cu.blocks[compID].pos().offset(-1, 0), toChannelType(compID)) ? true : false;

  int maxSize = std::max(cWidth, cHeight);
  PelBuf predBuf0(compID == COMPONENT_Cb ? m_ddCCPFusionTempCb[candIdx0] : m_ddCCPFusionTempCr[candIdx0], maxSize, Size(maxSize, 2));
  PelBuf predBuf1(compID == COMPONENT_Cb ? m_ddCCPFusionTempCb[candIdx1] : m_ddCCPFusionTempCr[candIdx1], maxSize, Size(maxSize, 2));

  Pel *curChroma0;
  PelBuf chromaReco = cs.picture->getRecoBuf(chromaArea);
  Pel *curChromaBuf = chromaReco.buf;
  const ptrdiff_t curStride = chromaReco.stride;

  int sad = 0;

  if (aboveAvailable)
  {
    curChroma0 = curChromaBuf - curStride;

    if (cost1 < cost0)
    {
      for (int pos = 0; pos < cWidth; pos++)
      {
        Pel predChroma = (3 * predBuf1.at(pos, 0) + predBuf0.at(pos, 0) + 2) >> 2;
        sad += abs(curChroma0[pos] - predChroma);
      }
    }
    else
    {
      for (int pos = 0; pos < cWidth; pos++)
      {
        Pel predChroma = (3 * predBuf0.at(pos, 0) + predBuf1.at(pos, 0) + 2) >> 2;
        sad += abs(curChroma0[pos] - predChroma);
      }
    }
  }

  if (leftAvailable)
  {
    curChroma0 = curChromaBuf - 1;

    if (cost1 < cost0)
    {
      for (int pos = 0; pos < cHeight; pos++, curChroma0 += curStride)
      {
        Pel predChroma = (3 * predBuf1.at(pos, 1) + predBuf0.at(pos, 1) + 2) >> 2;
        sad += abs(*curChroma0 - predChroma);
      }
    }
    else
    {
      for (int pos = 0; pos < cHeight; pos++, curChroma0 += curStride)
      {
        Pel predChroma = (3 * predBuf0.at(pos, 1) + predBuf1.at(pos, 1) + 2) >> 2;
        sad += abs(*curChroma0 - predChroma);
      }
    }
  }

  return sad;
}

int IntraPrediction::decoderDerivedCccmCost(const PredictionUnit &pu, int currIdx, const ComponentID compID, int intraDir, const CompArea &chromaArea, CccmModel cccmModel[2], int modelThr)
{
  CHECK(compID != chromaArea.compID, "Invalid component ID");

  const ClpRng &clpRng(pu.cu->cs->slice->clpRng(compID));
  Pel* samples = m_samples;

  CPelBuf refLumaBlk = xCccmGetLumaPuBuf(pu);

  const SizeType cWidth = refLumaBlk.width;
  const SizeType cHeight = refLumaBlk.height;

  CodingStructure  &cs = *(pu.cs);
  const CodingUnit &cu = *(pu.cu);

  const bool checkAbove = cu.cs->getCU(cu.blocks[compID].pos().offset(0, -1), toChannelType(compID)) ? true : false;
  const bool checkLeft = cu.cs->getCU(cu.blocks[compID].pos().offset(-1, 0), toChannelType(compID)) ? true : false;

  const Pel *srcColor0 = refLumaBlk.bufAt(0, 0);
  ptrdiff_t srcStride = refLumaBlk.stride;

  int maxSize = std::max(cWidth, cHeight);
  PelBuf predBuf(compID == COMPONENT_Cb ? m_ddCCPFusionTempCb[currIdx] : m_ddCCPFusionTempCr[currIdx], maxSize, Size(maxSize, 2));

  const Pel *curChroma0;
  PelBuf chromaReco = cs.picture->getRecoBuf(chromaArea);
  Pel *curChromaBuf = chromaReco.buf;
  const ptrdiff_t curStride = chromaReco.stride;

  int totalSAD = 0;
  if (checkAbove)
  {
    Pel       *pTopProbeTemplate = m_decoderDerivedCcpProbeTemplateT[compID - 1];
    const int  topTmpStride = MAX_CU_SIZE + 2;

    for (int i = 0; i < 3; i++)
    {
      if (!pu.lbccpFlag)
      {
        if (i != 1)
        {
          continue;
        }
      }
      else
      {
        if (i == 1)
        {
          continue;
        }
      }
      if (pu.lbccpFlag && i == 2)
      {
        const bool isAvailable = cu.cs->getCU(cu.blocks[compID].pos().offset(0, -3), toChannelType(compID)) ? true : false;
        if (!isAvailable)
        {
          continue;
        }
      }

      const Pel *src = srcColor0 - (srcStride * i); // luma position
      Pel *pred = pTopProbeTemplate + topTmpStride * (2 - i) + 1;

      for (int pos = 0; pos < cWidth; pos++, src++)
      {
        samples[0] = *src;                 // C
        samples[1] = *(src - srcStride);   // N
        samples[2] = *(src + srcStride);   // S
        samples[3] = *(src - 1);           // W
        samples[4] = *(src + 1);           // E
        samples[5] = cccmModel[0].nonlinear(*src);
        samples[6] = cccmModel[0].bias();

#if MMLM
        if (PU::isMultiModeLM(pu.intraDir[ChannelType::CHROMA]))
        {
          if (*src <= modelThr)
          {
            pred[pos] = ClipPel<Pel>(cccmModel[0].convolve(samples), clpRng);
          }
          else
          {
            pred[pos] = ClipPel<Pel>(cccmModel[1].convolve(samples), clpRng);
          }
        }
        else
#endif
          pred[pos] = ClipPel<Pel>(cccmModel[0].convolve(samples), clpRng);
      }
    }

    filterPredInsideProbeLine(compID, pu, true);
    {
      int tuWidth = m_cccmBlkArea.width;
      curChroma0 = curChromaBuf - curStride;
      Pel *pred = pTopProbeTemplate + topTmpStride + 1;
      for (int pos = 0; pos < tuWidth; pos++)
      {
        predBuf.at(pos, 0) = pred[pos];
        totalSAD += abs(pred[pos] - curChroma0[pos]);
      }
    }
  }

  if (checkLeft)
  {
    Pel       *pLeftProbeTemplate = m_decoderDerivedCcpProbeTemplateL[compID - 1];
    const int  leftTmpStride = 3;

    for (int i = 0; i < 3; i++)
    {
      if (!pu.lbccpFlag)
      {
        if (i != 1)
        {
          continue;
        }
      }
      else
      {
        if (i == 1)
        {
          continue;
        }
      }
      if (pu.lbccpFlag && i == 2)
      {
        const bool isAvailable = cu.cs->getCU(cu.blocks[compID].pos().offset(-3, 0), toChannelType(compID)) ? true : false;
        if (!isAvailable)
        {
          continue;
        }
      }

      const Pel *src = srcColor0 - i; // luma position
      Pel *pred = pLeftProbeTemplate + leftTmpStride + 2 - i; // seems not correct for LPF

      for (int pos = 0; pos < cHeight; pos++, src += srcStride, pred += leftTmpStride)
      {
        samples[0] = *src;                 // C
        samples[1] = *(src - srcStride);   // N
        samples[2] = *(src + srcStride);   // S
        samples[3] = *(src - 1);           // W
        samples[4] = *(src + 1);           // E
        samples[5] = cccmModel[0].nonlinear(*src);
        samples[6] = cccmModel[0].bias();

#if MMLM
        if (PU::isMultiModeLM(pu.intraDir[ChannelType::CHROMA]))
        {
          if (*src <= modelThr)
          {
            *pred = ClipPel<Pel>(cccmModel[0].convolve(samples), clpRng);
          }
          else
          {
            *pred = ClipPel<Pel>(cccmModel[1].convolve(samples), clpRng);
          }
        }
        else
#endif
          *pred = ClipPel<Pel>(cccmModel[0].convolve(samples), clpRng);
      }
    }

    filterPredInsideProbeLine(compID, pu, false);
    {
      int tuHeight = m_cccmBlkArea.height;
      curChroma0 = curChromaBuf - 1;
      Pel *pred = pLeftProbeTemplate + leftTmpStride + 1;
      for (int pos = 0; pos < tuHeight; pos++, curChroma0 += curStride, pred += leftTmpStride)
      {
        predBuf.at(pos, 1) = *pred;
        totalSAD += abs(*pred - *curChroma0);
      }
    }
  }

  return totalSAD;
}

int IntraPrediction::decoderDerivedCclmCost(const PredictionUnit &pu, int currIdx, const ComponentID compID, int intraDir, const CompArea  &chromaArea, const CclmModel &cclmModel)
{
  int srcStride = MAX_CU_SIZE + 1;
  PelBuf temp = PelBuf(m_piTemp + srcStride + 1, srcStride, Size(chromaArea));

  const SizeType cWidth = chromaArea.width;
  const SizeType cHeight = chromaArea.height;

  CodingStructure  &cs = *(pu.cs);
  const CodingUnit &cu = *(pu.cu);

  const bool aboveAvailable = cu.cs->getCU(cu.blocks[compID].pos().offset(0, -1), toChannelType(compID)) ? true : false;
  const bool leftAvailable = cu.cs->getCU(cu.blocks[compID].pos().offset(-1, 0), toChannelType(compID)) ? true : false;

  int maxSize = std::max(cWidth, cHeight);
  PelBuf predBuf(compID == COMPONENT_Cb ? m_ddCCPFusionTempCb[currIdx] : m_ddCCPFusionTempCr[currIdx], maxSize, Size(maxSize, 2));

  Pel *srcColor0, *curChroma0;
  srcColor0 = temp.bufAt(0, 0);

  PelBuf chromaReco = cs.picture->getRecoBuf(chromaArea);
  Pel      *curChromaBuf = chromaReco.buf;
  const ptrdiff_t curStride = chromaReco.stride;

  int totalSAD = 0;

  if (aboveAvailable)
  {
    curChroma0 = curChromaBuf - curStride;
    Pel *src = srcColor0 - srcStride;
    for (int pos = 0; pos < cWidth; pos++)
    {
      predBuf.at(pos, 0) = ClipPel(rightShift(cclmModel.a * src[pos], cclmModel.shift) + cclmModel.b, pu.cs->slice->clpRng(compID));
      totalSAD += abs(predBuf.at(pos, 0) - curChroma0[pos]);
    }
  }

  if (leftAvailable)
  {
    curChroma0 = curChromaBuf - 1;
    Pel *src = srcColor0 - 1;
    for (int pos = 0; pos < cHeight; pos++)
    {
      predBuf.at(pos, 1) = ClipPel(rightShift(cclmModel.a * src[pos * srcStride], cclmModel.shift) + cclmModel.b, pu.cs->slice->clpRng(compID));
      totalSAD += abs(predBuf.at(pos, 1) - curChroma0[pos * curStride]);
    }
  }

  return totalSAD;
}

int IntraPrediction::tmCostDecoderDerivedCcp(PredictionUnit& pu, int currIdx, int intraDir, bool isCcpMerge)
{
  if (pu.cccmFlag)
  {
    {
      const int                  bitDepth = pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA);
      CccmModel cccmModelCb[2] = { CccmModel(CCCM_NUM_PARAMS, bitDepth), CccmModel(CCCM_NUM_PARAMS, bitDepth) };
      CccmModel cccmModelCr[2] = { CccmModel(CCCM_NUM_PARAMS, bitDepth), CccmModel(CCCM_NUM_PARAMS, bitDepth) };

      if (intraDir == LM_CHROMA_IDX)
      {
          xCccmCalcModels(pu, cccmModelCb[0], cccmModelCr[0], 0, 0);
          int cccmSADtmp = decoderDerivedCccmCost(pu, currIdx, COMPONENT_Cb, intraDir, pu.blocks[COMPONENT_Cb], &cccmModelCb[0], 0);
          cccmSADtmp += decoderDerivedCccmCost(pu, currIdx, COMPONENT_Cr, intraDir, pu.blocks[COMPONENT_Cr], &cccmModelCr[0], 0);

          pu.curCand.type = CCP_TYPE_CCCM;
          pu.curCand.corOffX = m_cccmBlkArea.x - m_cccmRefArea.x;
          pu.curCand.corOffY = m_cccmBlkArea.y - m_cccmRefArea.y;

          PU::cccmModelToCcpParams(pu.curCand, &cccmModelCb[0], &cccmModelCr[0], 0, m_cccmLumaOffset);

          return cccmSADtmp;
      }
      else
      {
        // Multimode case
        int modelThrTmp = xCccmCalcRefAver(pu);
        xCccmCalcModels(pu, cccmModelCb[0], cccmModelCr[0], 1, modelThrTmp);
        xCccmCalcModels(pu, cccmModelCb[1], cccmModelCr[1], 2, modelThrTmp);
        int cccmSADtmp = decoderDerivedCccmCost(pu, currIdx, COMPONENT_Cb, pu.intraDir[ChannelType::CHROMA], pu.blocks[COMPONENT_Cb], &cccmModelCb[0], modelThrTmp);
        cccmSADtmp += decoderDerivedCccmCost(pu, currIdx, COMPONENT_Cr, pu.intraDir[ChannelType::CHROMA], pu.blocks[COMPONENT_Cr], &cccmModelCr[0], modelThrTmp);

        pu.curCand.type = (CCP_TYPE_CCCM | CCP_TYPE_MMLM);
        pu.curCand.corOffX = m_cccmBlkArea.x - m_cccmRefArea.x;
        pu.curCand.corOffY = m_cccmBlkArea.y - m_cccmRefArea.y;

        PU::cccmModelToCcpParams(pu.curCand, &cccmModelCb[0], &cccmModelCr[0], modelThrTmp, m_cccmLumaOffset);

        return cccmSADtmp;
      }
    }
  }
  else
  {
    const CompArea &areaCb = pu.blocks[COMPONENT_Cb];
    const CompArea &areaCr = pu.blocks[COMPONENT_Cr];

    int a, b, shift;
#if MMLM
    int a2, b2, shift2, yThres;
#endif
#if JVET_Z0050_CCLM_SLOPE
    int midLuma;
#if MMLM
    int midLuma2;
#endif
#endif
    CclmModel cclmModelCb, cclmModelCr;

    initIntraPatternChType(*pu.cu, areaCb);
#if MMLM
#if JVET_Z0050_CCLM_SLOPE
    xGetLMParameters_LMS(pu, COMPONENT_Cb, areaCb, midLuma, midLuma2, a, b, shift, a2, b2, shift2, yThres);
#else
    xGetLMParameters_LMS(pu, COMPONENT_Cb, areaCb, a, b, shift, a2, b2, shift2, yThres);
#endif
    cclmModelCb.setFirstModel ( a, b, shift );
    cclmModelCb.setSecondModel( a2, b2, shift2, yThres );
#else
#if JVET_Z0050_CCLM_SLOPE
    xGetLMParameters_LMS(pu, COMPONENT_Cb, areaCb, midLuma, a, b, shift);
#else
    xGetLMParameters_LMS(pu, COMPONENT_Cb, areaCb, a, b, shift);
#endif
    cclmModelCb.setFirstModel ( a, b, shift );
#endif
    initIntraPatternChType(*pu.cu, areaCr);
#if MMLM
#if JVET_Z0050_CCLM_SLOPE
    xGetLMParameters_LMS(pu, COMPONENT_Cr, areaCr, midLuma, midLuma2, a, b, shift, a2, b2, shift2, yThres);
#else
    xGetLMParameters_LMS(pu, COMPONENT_Cr, areaCr, a, b, shift, a2, b2, shift2, yThres);
#endif
    cclmModelCr.setFirstModel ( a, b, shift );
    cclmModelCr.setSecondModel( a2, b2, shift2, yThres );
#else
#if JVET_Z0050_CCLM_SLOPE
    xGetLMParameters_LMS(pu, COMPONENT_Cr, areaCr, midLuma, a, b, shift);
#else
    xGetLMParameters_LMS(pu, COMPONENT_Cr, areaCr, a, b, shift);
#endif
    cclmModelCr.setFirstModel ( a, b, shift );
#endif

    pu.curCand.type = CCP_TYPE_CCLM;
    PU::cclmModelToCcpParams(COMPONENT_Cb, pu.curCand, cclmModelCb);
    PU::cclmModelToCcpParams(COMPONENT_Cr, pu.curCand, cclmModelCr);

    int cclmSAD = decoderDerivedCclmCost(pu, currIdx, COMPONENT_Cb, pu.intraDir[ChannelType::CHROMA], areaCb, cclmModelCb);
    cclmSAD += decoderDerivedCclmCost(pu, currIdx, COMPONENT_Cr, pu.intraDir[ChannelType::CHROMA], areaCr, cclmModelCr);

    return cclmSAD;
  }

  return MAX_INT;
}

int IntraPrediction::decoderDerivedCcp(PredictionUnit& pu, std::vector<DecoderDerivedCcpCandidate> &decoderDerivedCcpList)
{
  int numDdccpModes = 0;
  int cost = 0;
  int bestNoFusionCost = MAX_INT;
  int bestNoFusionIndex = 0;

  if (pu.cs->sps->getUseLMChroma())
  {
    pu.intraDir[ChannelType::CHROMA] = LM_CHROMA_IDX;
    pu.cccmFlag = 0;
    cost = tmCostDecoderDerivedCcp(pu, numDdccpModes, pu.intraDir[ChannelType::CHROMA]);
    decoderDerivedCcpList.push_back({ pu.curCand, cost, pu.intraDir[ChannelType::CHROMA], pu.cccmFlag, 0 });
    if (cost < bestNoFusionCost)
    {
      bestNoFusionCost = cost;
      bestNoFusionIndex = numDdccpModes;
    }
    numDdccpModes++;
  }

  pu.intraDir[ChannelType::CHROMA] = LM_CHROMA_IDX;
  pu.cccmFlag = 1;
  for (int i = 0; i < 2; i++)
  {
    pu.lbccpFlag = i;
    cost = tmCostDecoderDerivedCcp(pu, numDdccpModes, pu.intraDir[ChannelType::CHROMA]);
    decoderDerivedCcpList.push_back({ pu.curCand, cost, pu.intraDir[ChannelType::CHROMA], pu.cccmFlag, pu.lbccpFlag });
    if (cost < bestNoFusionCost)
    {
      bestNoFusionCost = cost;
      bestNoFusionIndex = numDdccpModes;
    }
    numDdccpModes++;
  }
  pu.lbccpFlag = 0;

  pu.intraDir[ChannelType::CHROMA] = MMLM_CHROMA_IDX;
  pu.cccmFlag = 1;
  for (int i = 0; i < 2; i++)
  {
    pu.lbccpFlag = i;
    cost = tmCostDecoderDerivedCcp(pu, numDdccpModes, pu.intraDir[ChannelType::CHROMA]);
    decoderDerivedCcpList.push_back({ pu.curCand, cost, pu.intraDir[ChannelType::CHROMA], pu.cccmFlag, pu.lbccpFlag });
    if (cost < bestNoFusionCost)
    {
      bestNoFusionCost = cost;
      bestNoFusionIndex = numDdccpModes;
    }
    numDdccpModes++;
  }
  pu.lbccpFlag = 0;

  const int W = pu.blocks[COMPONENT_Cb].width;
  const int H = pu.blocks[COMPONENT_Cb].height;
  const SizeType baseSize = (W + H) >> 1;
  if (bestNoFusionCost <= baseSize || numDdccpModes <= 1)
  {
    if (bestNoFusionIndex != 0)
    {
      decoderDerivedCcpList[0] = decoderDerivedCcpList[bestNoFusionIndex];
    }
    decoderDerivedCcpList[0].isFusion = false;
  }
  else
  {
    int bestIdx1 = 0;
    int bestIdx2 = 1;
    int bestFusionCost = MAX_INT;

    for (int i = 0; i < numDdccpModes - 1; i++)
    {
      for (int j = i + 1; j < numDdccpModes; j++)
      {
        cost = ddccpFusionTemplateCost(pu, COMPONENT_Cb, pu.Cb(), i, j, decoderDerivedCcpList[i].cost, decoderDerivedCcpList[j].cost);
        cost += ddccpFusionTemplateCost(pu, COMPONENT_Cr, pu.Cr(), i, j, decoderDerivedCcpList[i].cost, decoderDerivedCcpList[j].cost);

        if (cost < bestFusionCost)
        {
          bestIdx1 = i;
          bestIdx2 = j;
          bestFusionCost = cost;
        }
      }
    }

    if (bestNoFusionCost <= bestFusionCost)
    {
      if (bestNoFusionIndex != 0)
      {
        decoderDerivedCcpList[0] = decoderDerivedCcpList[bestNoFusionIndex];
      }
      decoderDerivedCcpList[0].isFusion = false;
    }
    else
    {
      DecoderDerivedCcpCandidate bestDdccp1 = decoderDerivedCcpList[bestIdx1];
      DecoderDerivedCcpCandidate bestDdccp2 = decoderDerivedCcpList[bestIdx2];

      if (bestDdccp2.cost < bestDdccp1.cost)
      {
        decoderDerivedCcpList[0] = bestDdccp2;
        decoderDerivedCcpList[1] = bestDdccp1;
      }
      else
      {
        decoderDerivedCcpList[0] = bestDdccp1;
        decoderDerivedCcpList[1] = bestDdccp2;
      }
      decoderDerivedCcpList[0].isFusion = true;
    }
  }

  return numDdccpModes;
}

void IntraPrediction::predDecoderDerivedCcpMergeFusion(PredictionUnit& pu, PelBuf &predCb, PelBuf &predCr, CcpModelCandidate decoderDerivedCcp1, CcpModelCandidate decoderDerivedCcp2)
{
  int width = predCb.width;
  int height = predCb.height;
  const UnitArea localUnitArea(pu.chromaFormat, Area(0, 0, width, height));
  PelBuf predLmBufferCb = m_tempBuffer[0].getBuf(localUnitArea.Y());
  PelBuf predLmBufferCr = m_tempBuffer[1].getBuf(localUnitArea.Y());

  pu.curCand = decoderDerivedCcp2;
  predCcpCandidate(pu, predLmBufferCb, predLmBufferCr);

  pu.curCand = decoderDerivedCcp1;
  predCcpCandidate(pu, predCb, predCr);

  for (int y = 0; y < height; y++)
  {
    for (int x = 0; x < width; x++)
    {
      predCb.at(x, y) = (predCb.at(x, y) + predLmBufferCb.at(x, y) + 1) >> 1;
      predCr.at(x, y) = (predCr.at(x, y) + predLmBufferCr.at(x, y) + 1) >> 1;
    }
  }
}
#endif

#if JVET_AA0126_GLM
void IntraPrediction::xGlmApplyModel(const PredictionUnit& pu, const ComponentID compId, const CompArea& chromaArea, CccmModel& glmModel, PelBuf &piPred)
{
  const  ClpRng& clpRng(pu.cu->cs->slice->clpRng(compId));
  Pel* samples = m_samples;

  CPelBuf refLumaBlk = xGlmGetGradPuBuf(pu, chromaArea, 0);
  CPelBuf refGradBlk = xGlmGetGradPuBuf(pu, chromaArea, pu.glmIdc);

  for (int y = 0; y < refLumaBlk.height; y++)
  {
    for (int x = 0; x < refLumaBlk.width; x++)
    {
      samples[0] = refGradBlk.at(x, y); // luma gradient
      samples[1] = refLumaBlk.at(x, y); // luma value
      samples[2] = glmModel.bias();

      piPred.at(x, y) = ClipPel<Pel>(glmModel.convolve(samples), clpRng);
    }
  }
}

void IntraPrediction::xGlmCalcModel(const PredictionUnit& pu, const ComponentID compID, const CompArea& chromaArea, CccmModel& glmModel)
{
  int areaWidth, areaHeight, refSizeX, refSizeY, refPosPicX, refPosPicY;

  const CPelBuf reco = pu.cs->picture->getRecoBuf(compID);
  PelBuf        refLuma = xGlmGetGradRefBuf(pu, chromaArea, areaWidth, areaHeight, refSizeX, refSizeY, refPosPicX, refPosPicY, 0);
  PelBuf        refGrad = xGlmGetGradRefBuf(pu, chromaArea, areaWidth, areaHeight, refSizeX, refSizeY, refPosPicX, refPosPicY, pu.glmIdc);

  int sampleNum = 0;

  int chromaOffset = 1 << (pu.cu->slice->getSPS()->getBitDepth(ChannelType::CHROMA) - 1);

  if (refSizeX || refSizeY)
  {
    int refPosX = refSizeX > 0 ? refSizeX - 1 : 0;
    int refPosY = refSizeY > 0 ? refSizeY - 1 : 0;

    chromaOffset = reco.at(refPosPicX + refPosX, refPosPicY + refPosY);
  }

  int sizeX = refSizeX + chromaArea.width;
  int sizeY = refSizeY + chromaArea.height;

  for (int y = 0; y < areaHeight; y++)
  {
    for (int x = 0; x < areaWidth; x++)
    {
      if (x >= refSizeX && y >= refSizeY)
      {
        continue;
      }
      if (pu.intraDir[ChannelType::CHROMA] == MDLM_L_IDX)
      {
        if (y < refSizeY)
        {
          continue;
        }
      }
      else if (pu.intraDir[ChannelType::CHROMA] == MDLM_T_IDX)
      {
        if (x < refSizeX)
        {
          continue;
        }
      }
      else
      {
        if (x >= sizeX || y >= sizeY)
        {
          continue;
        }
      }

      // 7-tap cross
      m_a[0][sampleNum] = refGrad.at(x, y); // luma gradient
      m_a[1][sampleNum] = refLuma.at(x, y); // luma value
      m_a[2][sampleNum] = glmModel.bias();

      m_cb[sampleNum] = reco.at(refPosPicX + x, refPosPicY + y);
      sampleNum++;
    }
  }

  if (!sampleNum) // Number of sample can go to zero in the multimode case
  {
    glmModel.clearModel();
  }
  else
  {
    m_cccmSolver.solve1(m_a, m_cb, sampleNum, chromaOffset, glmModel);
  }
}

Pel IntraPrediction::xGlmGetGradVal(const PredictionUnit& pu, const int glmIdx, const CPelBuf pi, const int x, const int y) const
{
  const Pel* piSrc = pi.buf;
  const ptrdiff_t iRecStride = pi.stride;
  Pel ypval = 0;
  if (glmIdx == 0)
  {
    if (pu.chromaFormat == ChromaFormat::_444)
    {
      ypval = piSrc[x + iRecStride * y];
    }
    else if (pu.chromaFormat == ChromaFormat::_422)
    {
      int s = 2;
      int offLeft = x > 0 ? -1 : 0;
      s += piSrc[2 * x + iRecStride * y] * 2;
      s += piSrc[2 * x + offLeft + iRecStride * y];
      s += piSrc[2 * x + 1 + iRecStride * y];
      ypval = s >> 2;
    }
    else if (pu.cs->sps->getCclmCollocatedChromaFlag())
    {
      int s = 4;
      int offLeft = x > 0 ? -1 : 0;
      int offAbove = y > 0 ? -1 : 0;
      s += piSrc[2 * x + iRecStride * 2 * y] * 4;
      s += piSrc[2 * x + offLeft + iRecStride * 2 * y];
      s += piSrc[2 * x + 1 + iRecStride * 2 * y];
      s += piSrc[2 * x + iRecStride * (2 * y + 1)];
      s += piSrc[2 * x + iRecStride * (2 * y + offAbove)];
      ypval = s >> 3;
    }
    else
    {
      int s = 4;
      int offLeft = x > 0 ? -1 : 0;
      s += piSrc[2 * x + iRecStride * y * 2] * 2;
      s += piSrc[2 * x + offLeft + iRecStride * y * 2];
      s += piSrc[2 * x + 1 + iRecStride * y * 2];
      s += piSrc[2 * x + iRecStride * (y * 2 + 1)] * 2;
      s += piSrc[2 * x + offLeft + iRecStride * (y * 2 + 1)];
      s += piSrc[2 * x + 1 + iRecStride * (y * 2 + 1)];
      ypval = s >> 3;
    }
    ypval -= m_glmLumaOffset;
  }
  else
  {
    int p = glmIdx > NUM_GLM_PATTERN ? glmIdx - NUM_GLM_PATTERN - 1 : glmIdx - 1;
    int c[6] = { 0 };
    c[0] = g_glmPattern[p][0], c[1] = g_glmPattern[p][1], c[2] = g_glmPattern[p][2];
    c[3] = g_glmPattern[p][3], c[4] = g_glmPattern[p][4], c[5] = g_glmPattern[p][5];

    int offLeft = x > 0 ? -1 : 0;
    int s[6] = { piSrc[2 * x + offLeft + iRecStride * y * 2], piSrc[2 * x + iRecStride * y * 2], piSrc[2 * x + 1 + iRecStride * y * 2],
                 piSrc[2 * x + offLeft + iRecStride * (y * 2 + 1)], piSrc[2 * x + iRecStride * (y * 2 + 1)], piSrc[2 * x + 1 + iRecStride * (y * 2 + 1)] };

    ypval = xGlmGetLumaVal(s, c, p + 1, 0);
  }

  return ypval;
}

void IntraPrediction::xGlmCalcRefArea(const PredictionUnit& pu, CompArea chromaArea)
{
  const ChannelType     chType = ChannelType::CHROMA;
  const CodingUnit&     cu = *pu.cu;
  const CodingStructure &cs = *cu.cs;
  const SPS             &sps = *cs.sps;
  const PreCalcValues   &pcv = *cs.pcv;

  const int tuWidth = chromaArea.width;
  const int tuHeight = chromaArea.height;

  const bool noShift = pcv.noChroma2x2 && chromaArea.width == 4;   // don't shift on the lowest level (chroma not-split)
  const int  compScaleX = getComponentScaleX(chromaArea.compID, sps.getChromaFormatIdc());
  const int  compScaleY = getComponentScaleY(chromaArea.compID, sps.getChromaFormatIdc());
  const int  unitWidth = pcv.minCUWidth >> (noShift ? 0 : compScaleX);
  const int  unitHeight = pcv.minCUHeight >> (noShift ? 0 : compScaleY);

  const int  totalAboveUnits = (2 * tuWidth + (unitWidth - 1)) / unitWidth;
  const int  totalLeftUnits = (2 * tuHeight + (unitHeight - 1)) / unitHeight;
  const int  numAboveUnits = std::max<int>(tuWidth / unitWidth, 1);
  const int  numLeftUnits = std::max<int>(tuHeight / unitHeight, 1);
  const int  numAboveRightUnits = totalAboveUnits - numAboveUnits;
  const int  numLeftBelowUnits = totalLeftUnits - numLeftUnits;

  static bool neighborFlags[4 * MAX_NUM_PART_IDXS_IN_CTU_WIDTH + 1] = { false }; // Just a dummy array here, content not used

  int avaiAboveRightUnits = isAboveRightAvailable(cu, chType, chromaArea.topRight(), numAboveRightUnits, unitWidth, (neighborFlags + totalLeftUnits + 1 + numAboveUnits));
  int avaiLeftBelowUnits = isBelowLeftAvailable(cu, chType, chromaArea.bottomLeft(), numLeftBelowUnits, unitHeight, (neighborFlags + totalLeftUnits - 1 - numLeftUnits));

  int refSizeX, refSizeY;

  PU::getCccmRefLineNum(pu, chromaArea, refSizeX, refSizeY); // Reference lines available left and above

  int refWidth = chromaArea.width + refSizeX;              // Reference buffer size excluding paddings
  int refHeight = chromaArea.height + refSizeY;

  int extWidth = avaiAboveRightUnits * unitWidth;
  int extHeight = avaiLeftBelowUnits * unitHeight;

  refWidth += refSizeY ? extWidth : 0; // Add above right if above is available
  refHeight += refSizeX ? extHeight : 0; // Add below left if left is available

  m_glmRefArea = Area(chromaArea.x - refSizeX, chromaArea.y - refSizeY, refWidth, refHeight); // Position with respect to the PU
}

PelBuf IntraPrediction::xGlmGetGradRefBuf(const PredictionUnit& pu, CompArea chromaArea, int &areaWidth, int &areaHeight, int &refSizeX, int &refSizeY, int &refPosPicX, int &refPosPicY, int glmIdx) const
{
  refSizeX = chromaArea.x - m_glmRefArea.x;                        // Reference lines available left and above
  refSizeY = chromaArea.y - m_glmRefArea.y;
  areaWidth = m_glmRefArea.width;                    // Reference buffer size excluding paddings
  areaHeight = m_glmRefArea.height;
  refPosPicX = m_glmRefArea.x; // Position of the reference area in picture coordinates
  refPosPicY = m_glmRefArea.y;

  int refStride = areaWidth;

  int idx = glmIdx > NUM_GLM_PATTERN ? glmIdx - NUM_GLM_PATTERN : glmIdx;
  return PelBuf(m_glmGradBuf[idx], refStride, areaWidth, areaHeight);
}

PelBuf IntraPrediction::xGlmGetGradPuBuf(const PredictionUnit& pu, CompArea chromaArea, int glmIdx) const
{
  int refSizeX = chromaArea.x - m_glmRefArea.x; // Reference lines available left and above
  int refSizeY = chromaArea.y - m_glmRefArea.y;
  int tuWidth = chromaArea.width;
  int tuHeight = chromaArea.height;
  int refStride = m_glmRefArea.width;
  int refOrigin = refStride * refSizeY + refSizeX;

  int idx = glmIdx > NUM_GLM_PATTERN ? glmIdx - NUM_GLM_PATTERN : glmIdx;
  return PelBuf(m_glmGradBuf[idx] + refOrigin, refStride, tuWidth, tuHeight);
}

void IntraPrediction::xGlmCreateGradRef(const PredictionUnit& pu, CompArea chromaArea)
{
  const CPelBuf recoLuma = pu.cs->picture->getRecoBuf(COMPONENT_Y);
  const int  maxPosPicX = pu.cs->picture->chromaSize().width - 1;
  const int  maxPosPicY = pu.cs->picture->chromaSize().height - 1;

  xGlmCalcRefArea(pu, chromaArea); // Find the reference area

  int areaWidth, areaHeight, refSizeX, refSizeY, refPosPicX, refPosPicY;

  PelBuf refLuma = xGlmGetGradRefBuf(pu, chromaArea, areaWidth, areaHeight, refSizeX, refSizeY, refPosPicX, refPosPicY, 0);
  PelBuf refGrad = xGlmGetGradRefBuf(pu, chromaArea, areaWidth, areaHeight, refSizeX, refSizeY, refPosPicX, refPosPicY, pu.glmIdc);

  int puBorderX = refSizeX + chromaArea.width;
  int puBorderY = refSizeY + chromaArea.height;

  xGlmSetLumaRefValue(pu, chromaArea);

  for (int y = 0; y < areaHeight; y++)
  {
    for (int x = 0; x < areaWidth; x++)
    {
      if ((x >= puBorderX && y >= refSizeY) || (y >= puBorderY && x >= refSizeX))
      {
        continue;
      }

      int chromaPosPicX = refPosPicX + x;
      int chromaPosPicY = refPosPicY + y;

      chromaPosPicX = chromaPosPicX < 0 ? 0 : chromaPosPicX > maxPosPicX ? maxPosPicX : chromaPosPicX;
      chromaPosPicY = chromaPosPicY < 0 ? 0 : chromaPosPicY > maxPosPicY ? maxPosPicY : chromaPosPicY;

      refLuma.at(x, y) = xGlmGetGradVal(pu, 0, recoLuma, chromaPosPicX, chromaPosPicY);
      refGrad.at(x, y) = xGlmGetGradVal(pu, pu.glmIdc, recoLuma, chromaPosPicX, chromaPosPicY);
    }
  }
}

void IntraPrediction::xGlmSetLumaRefValue(const PredictionUnit& pu, CompArea chromaArea)
{
  int lumaPosX = chromaArea.x << getComponentScaleX(chromaArea.compID, pu.cu->chromaFormat);
  int lumaPosY = chromaArea.y << getComponentScaleY(chromaArea.compID, pu.cu->chromaFormat);

  if (lumaPosX || lumaPosY)
  {
    lumaPosX = lumaPosX ? lumaPosX - 1 : 0;
    lumaPosY = lumaPosY ? lumaPosY - 1 : 0;

    m_glmLumaOffset = pu.cs->picture->getRecoBuf(COMPONENT_Y).at(lumaPosX, lumaPosY);
  }
  else
  {
    m_glmLumaOffset = 1 << (pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA) - 1);
  }
}
#endif

#if JVET_AL0153_ALF_CCCM || EIP
int64_t IntraPrediction::calcAeipGroupSum(const Pel* src1, const Pel* src2, const int numSamples)
{
  int64_t sum = 0;
  for (int i = 0; i < numSamples; i++)
  {
    sum += src1[i] * src2[i];
  }

  return sum;
}

void CccmCovariance::solve3(TCccmCoeff ATA[CCCM_NUM_PARAMS_MAX][CCCM_NUM_PARAMS_MAX], TCccmCoeff ATCb[CCCM_NUM_PARAMS_MAX], TCccmCoeff ATCr[CCCM_NUM_PARAMS_MAX], const int sampleNum, const int chromaOffsetCb, const int chromaOffsetCr, CccmModel& modelCb, CccmModel& modelCr, const bool interCccmMode)
{
  const int numParams = modelCb.getNumParams();

  CHECK(modelCr.getNumParams() != numParams, "Chroma number of parameters don't match");
  CHECK(CCCM_REF_SAMPLES_MAX < sampleNum, "Insufficient buffer size");
  CHECK(CCCM_NUM_PARAMS_MAX < numParams, "Insufficient buffer size");

  // Remove chromaOffset from stats to update cross-correlation
  for (int coli = 0; coli < numParams; coli++)
  {
    ATCb[coli] = ATCb[coli] - ((ATA[coli][numParams - 1] * chromaOffsetCb) >> (modelCb.bd - 1));
    ATCr[coli] = ATCr[coli] - ((ATA[coli][numParams - 1] * chromaOffsetCr) >> (modelCr.bd - 1));
  }

  // Scale the matrix and vector to selected dynamic range
  CHECK(modelCb.bd != modelCr.bd, "Bitdepth of Cb and Cr is different");
#if JVET_AJ0237_INTERNAL_12BIT
  int matrixShift = ((modelCb.bd > 10) ? CCCM_MATRIX_BITS_HBD : (interCccmMode ? 28 : CCCM_MATRIX_BITS)) - 2 * modelCb.bd - ceilLog2(sampleNum);
#else
  int matrixShift = ((modelCb.bd > 10) ? CCCM_MATRIX_BITS_HBD : CCCM_MATRIX_BITS) - 2 * modelCb.bd - ceilLog2(sampleNum);
#endif

  if (matrixShift > 0)
  {
    for (int coli0 = 0; coli0 < numParams; coli0++)
    {
      for (int coli1 = coli0; coli1 < numParams; coli1++)
      {
        ATA[coli0][coli1] <<= matrixShift;
      }
    }

    for (int coli = 0; coli < numParams; coli++)
    {
      ATCb[coli] <<= matrixShift;
    }

    for (int coli = 0; coli < numParams; coli++)
    {
      ATCr[coli] <<= matrixShift;
    }
  }
  else if (matrixShift < 0)
  {
    matrixShift = -matrixShift;

    for (int coli0 = 0; coli0 < numParams; coli0++)
    {
      for (int coli1 = coli0; coli1 < numParams; coli1++)
      {
        ATA[coli0][coli1] >>= matrixShift;
      }
    }

    for (int coli = 0; coli < numParams; coli++)
    {
      ATCb[coli] >>= matrixShift;
    }

    for (int coli = 0; coli < numParams; coli++)
    {
      ATCr[coli] >>= matrixShift;
    }
  }

  // Solve the filter coefficients
  gaussElimination(ATA, ATCb, modelCb.params.data(), ATCr, modelCr.params.data(), numParams, 2, modelCb.bd, interCccmMode);
  // Add the chroma offset to bias term (after shifting up by CCCM_DECIM_BITS and down by cccmModelCb.bd - 1)
#if JVET_AJ0237_INTERNAL_12BIT
  modelCb.params[numParams - 1] += chromaOffsetCb << (modelCb.decimBits - (modelCb.bd - 1));
  modelCr.params[numParams - 1] += chromaOffsetCr << (modelCr.decimBits - (modelCr.bd - 1));
#else
  modelCb.params[numParams - 1] += chromaOffsetCb << (modelCb.decimBits - (modelCb.bd - 1));
  modelCr.params[numParams - 1] += chromaOffsetCr << (modelCr.decimBits - (modelCr.bd - 1));
#endif
}
#endif

#if TMRL
void IntraPrediction::xPredTmrlIntraDc(const CPelBuf& pSrc, Pel* pDst, ptrdiff_t iDstStride)
{
  const Pel dcval = xGetPredValDc(pSrc, Size(tmrlInfo.uiWidth, tmrlInfo.uiHeight));
  for (int y = 0; y < tmrlInfo.uiRefHeight; y++, pDst += iDstStride)
  {
    if (y < tmrlInfo.uiTemplateAbove)
    {
      for (int x = tmrlInfo.uiTemplateLeft; x < tmrlInfo.uiRefWidth; x++)
      {
        pDst[x] = dcval;
      }
    }
    else // y >= tmrlInfo.uiTemplateAbove
    {
      for (int x = 0; x < tmrlInfo.uiTemplateLeft; x++)
      {
        pDst[x] = dcval;
      }
    }
  }
}

Pel tmrlFiltering(Pel* pSrc, const int deltaFrac)
{
  const TFilterCoeff* const f = InterpolationFilter::getExtIntraCubicFilter(deltaFrac);
  int val = 0;
  for (int i = 0; i < 4; i++)
  {
    val += pSrc[i] * f[i];
  }
  val = (val + 128) >> 8;
  return val;
}

void IntraPrediction::xPredTmrlIntraAng(const CPelBuf& pSrc, const ClpRng& clpRng, Pel* pTrueDst, ptrdiff_t iDstStride)
{
  uint32_t uiWidth = tmrlInfo.uiWidth;
  uint32_t uiHeight = tmrlInfo.uiHeight;
  uint32_t uiTemplateAbove = tmrlInfo.uiTemplateAbove;
  uint32_t uiTemplateLeft = tmrlInfo.uiTemplateLeft;
  uint32_t uiRefWidth = tmrlInfo.uiRefWidth;
  uint32_t uiRefHeight = tmrlInfo.uiRefHeight;

  const bool bIsModeVer = m_ipaParam.isModeVer;
  int  multiRefIdx = m_ipaParam.multiRefIndex;
  const int  lineOffset = multiRefIdx - TMRL_TPL_SIZE;
  const int  intraPredAngle = m_ipaParam.intraPredAngle;
  const int  absInvAngle = m_ipaParam.absInvAngle;

#if TIMD
  constexpr size_t main = MAX_CU_SIZE << 3;
#else
  constexpr size_t main = 2 * MAX_CU_SIZE;
#endif
#if INTRA_EXT_TAP
  constexpr size_t extra = 5;
#else
  constexpr size_t extra = 3;
#endif
  Pel *refMain;
  Pel *refSide;
  Pel refAbove[main + extra + 33 * MAX_REF_LINE_IDX];
  Pel refLeft[main + extra + 33 * MAX_REF_LINE_IDX];

  // Initialize the Main and Left reference array.
  if (intraPredAngle < 0)
  {
    for (int x = 0; x <= uiWidth + 1 + multiRefIdx; x++)
    {
      refAbove[x + uiRefHeight] = pSrc.at(x, 0);
    }
    for (int y = 0; y <= uiHeight + 1 + multiRefIdx; y++)
    {
      refLeft[y + uiRefWidth] = pSrc.at(y, 1);
    }
    refMain = bIsModeVer ? refAbove + uiRefHeight : refLeft + uiRefWidth;
    refSide = bIsModeVer ? refLeft + uiRefWidth : refAbove + uiRefHeight;
    // Extend the Main reference to the left.
    int sizeSide = bIsModeVer ? uiRefHeight : uiRefWidth;
    for (int k = -sizeSide; k <= -1; k++)
    {
      refMain[k] = refSide[std::min((-k * absInvAngle + 256) >> 9, sizeSide)];
    }
  }
  else
  {
    for (int x = 0; x <= m_topRefLength + multiRefIdx; x++)
    {
      refAbove[x] = pSrc.at(x, 0);
    }
    for (int y = 0; y <= m_leftRefLength + multiRefIdx; y++)
    {
      refLeft[y] = pSrc.at(y, 1);
    }

    refMain = bIsModeVer ? refAbove : refLeft;
    refSide = bIsModeVer ? refLeft : refAbove;

    // Extend main reference to right using replication
    const int log2Ratio = floorLog2(uiWidth) - floorLog2(uiHeight);
    const int s = std::max<int>(0, bIsModeVer ? log2Ratio : -log2Ratio);
    const int maxIndex = (multiRefIdx << s) + 2;
    const int refLength = bIsModeVer ? m_topRefLength : m_leftRefLength;
    const Pel val = refMain[refLength + multiRefIdx];
    for (int z = 1; z <= maxIndex; z++)
    {
      refMain[refLength + multiRefIdx + z] = val;
    }
  }

  if (!bIsModeVer)
  {
    std::swap(uiHeight, uiWidth);
    std::swap(uiRefHeight, uiRefWidth);
    std::swap(uiTemplateAbove, uiTemplateLeft);
  }
  const int iAreaSize = MAX_CU_SIZE + TMRL_TPL_SIZE;
  static Pel tempArray[iAreaSize * iAreaSize];
  const ptrdiff_t dstStride = iDstStride;
  Pel* pDstBuf = bIsModeVer ? pTrueDst : tempArray;

  // compensate for relative line offset in reference line buffers
  refMain += lineOffset;
  refSide += lineOffset;

  Pel* pDsty = pDstBuf;

  if (intraPredAngle == 0)  // pure vertical or pure horizontal
  {
    for (auto y = 0; y < uiTemplateAbove; y++)
    {
      memcpy(pDsty + y * dstStride + uiTemplateLeft, &refMain[1 + uiTemplateLeft], uiWidth * sizeof(Pel));
    }
    for (auto y = uiTemplateAbove; y < uiRefHeight; y++)
    {
      memcpy(pDsty + y * dstStride, &refMain[1], uiTemplateLeft * sizeof(Pel));
    }
  }
  else
  {
    for (int y = 0, deltaPos = intraPredAngle * (1 + lineOffset); y < uiRefHeight; y++, deltaPos += intraPredAngle, pDsty += dstStride)
    {
      int iStartIdx, iEndIdx;
      if (y < uiTemplateAbove)
      {
        iStartIdx = uiTemplateLeft;
        iEndIdx = uiRefWidth;
      }
      else
      {
        iStartIdx = 0;
        iEndIdx = uiTemplateLeft;
      }
      const int deltaInt = deltaPos >> 6;
      const int deltaFract = deltaPos & 63;
      if (!isIntegerSlopeExt(abs(intraPredAngle)))
      {
        CHECK(deltaInt + iStartIdx + lineOffset < -int(uiRefHeight), "over the prepared reference buffer.");
        for (int x = iStartIdx; x < iEndIdx; x++)
        {
          Pel val = tmrlFiltering(&refMain[deltaInt + x], deltaFract);
          pDsty[x] = ClipPel(val, clpRng);   // always clip even though not always needed
        }
      }

      else
      {
        // Just copy the integer samples
        ::memcpy(pDsty + iStartIdx, refMain + deltaInt + 1 + iStartIdx, (iEndIdx - iStartIdx) * sizeof(Pel));
      }
    }
  }

  // Flip the block if this is the horizontal mode
  if (!bIsModeVer)
  {
    for (int y = 0; y < uiRefHeight; y++)
    {
      int iStartIdx, iEndIdx;
      if (y < uiTemplateAbove)
      {
        iStartIdx = uiTemplateLeft;
        iEndIdx = uiRefWidth;
      }
      else
      {
        iStartIdx = 0;
        iEndIdx = uiTemplateLeft;
      }

      for (int x = iStartIdx; x < iEndIdx; x++)
      {
        pTrueDst[x * iDstStride + y] = pDstBuf[y * dstStride + x];
      }
    }
  }
}

void IntraPrediction::predTmrlIntraAng(const PredictionUnit& pu, Pel* pPred, ptrdiff_t uiStride)
{
  const CPelBuf& srcBuf = CPelBuf(m_refBuffer[COMPONENT_Y][0], m_refBufferStride[COMPONENT_Y], 2);
  const ClpRng& clpRng(pu.cu->cs->slice->clpRng(COMPONENT_Y));

  switch (pu.intraDir[ChannelType::LUMA])
  {
  case(DC_IDX):     xPredTmrlIntraDc(srcBuf, pPred, uiStride); break;
  default:          xPredTmrlIntraAng(srcBuf, clpRng, pPred, uiStride); break;
  }
}

void IntraPrediction::initTmrlIntraParams(const PredictionUnit& pu, const CompArea area, const SPS& sps)
{
  const ComponentID compId = area.compID;
  const ChannelType chType = toChannelType(compId);
  const Size& blockSize = Size(pu.cu->blocks[compId].width, pu.cu->blocks[compId].height);
  const int      dirMode = PU::getFinalIntraMode(pu, chType);
  const int     predMode = getWideAngleExt(blockSize.width, blockSize.height, dirMode);
  m_ipaParam.isModeVer = predMode >= EXT_DIA_IDX;
  m_ipaParam.multiRefIndex = pu.multiRefIdx;
  m_ipaParam.refFilterFlag = false;
  m_ipaParam.applyPDPC = false;
  const int    intraPredAngleMode = (m_ipaParam.isModeVer) ? predMode - EXT_VER_IDX : -(predMode - EXT_HOR_IDX);
  if (dirMode > DC_IDX)
  {
    int absAng = 0;
    static const int extAngTable[64] = { 0, 1, 2, 3, 4, 5, 6,7, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 43, 46, 49, 52, 55, 58, 61, 64, 67, 70, 74, 78, 84, 90, 96, 102, 108, 114, 121, 128, 137, 146, 159, 172, 188, 204, 230, 256, 299, 342, 427, 512, 597, 682, 853, 1024, 1536, 2048, 3072 };
    static const int extInvAngTable[64] = { 0, 32768, 16384, 10923, 8192, 6554, 5461, 4681, 4096, 3277, 2731, 2341, 2048, 1820, 1638, 1489, 1365, 1260, 1170, 1092, 1024, 964, 910, 862, 819, 762, 712, 669, 630, 596, 565, 537, 512, 489, 468, 443, 420, 390, 364, 341, 321, 303, 287, 271, 256, 239, 224, 206, 191, 174, 161, 142, 128, 110, 96, 77, 64, 55, 48, 38, 32, 21, 16, 11 }; // (512 * 64) / Angle

    const int     absAngMode = abs(intraPredAngleMode);
    const int     signAng = intraPredAngleMode < 0 ? -1 : 1;
    absAng = extAngTable[absAngMode];

    m_ipaParam.absInvAngle = extInvAngTable[absAngMode];
    m_ipaParam.intraPredAngle = signAng * absAng;
  }
}

void IntraPrediction::getTmrlSearchRange(const PredictionUnit& pu, int8_t* tmrlRefList, uint8_t* tmrlIntraList, uint8_t& sizeRef, uint8_t& sizeMode)
{
  CodingUnit& cu = *pu.cu;
#if JVET_AH0065_RELAX_LINE_BUFFER
  int aboveLines = cu.block(COMPONENT_Y).y;
#else
  int aboveLines = (cu.block(COMPONENT_Y).y) % ((cu.cs->sps)->getMaxCUWidth());
#endif
  sizeRef = 0;

  for (; sizeRef < 5; sizeRef++)
  {
    tmrlRefList[sizeRef] = EXT_REF_LINE_IDX[sizeRef];
    if (EXT_REF_LINE_IDX[sizeRef] >= aboveLines)
    {
      break;
    }
  }
  sizeMode = TMRL_MPM_SIZE;
#if JVET_AK0059_MDIP
  cu.isModeExcluded = false;
#endif
  int numCand = getSpatialIpm(
#if JVET_AL0125_IMPROVEMENT_ON_MPM
    false,
#endif
    pu, tmrlIntraList, sizeMode
    ,true
#if PDP
    , false
    , false
#endif
  );
  fillMPMList(
#if JVET_AL0125_IMPROVEMENT_ON_MPM  
  false,
  false,
#endif
    pu, tmrlIntraList, sizeMode, numCand, true
#if PDP
  , false
#endif
  );
#if JVET_AK0059_MDIP
  cu.isModeExcluded = true;
#endif
}

void IntraPrediction::getTmrlList(CodingUnit& cu)
{
  // step-1. prepare buffers, cost functions, initialize size.
  const CompArea& area = cu.Y();
  PredictionUnit& pu = *cu.firstPU;
  int channelBitDepth = cu.slice->getSPS()->getBitDepth(ChannelType::LUMA);
  SizeType uiWidth = cu.lwidth();
  SizeType uiHeight = cu.lheight();
  tmrlInfo.uiWidth = uiWidth;
  tmrlInfo.uiHeight = uiHeight;
  tmrlInfo.uiTemplateAbove = TMRL_TPL_SIZE;
  tmrlInfo.uiTemplateLeft = TMRL_TPL_SIZE;
  tmrlInfo.uiRefWidth = uiWidth + TMRL_TPL_SIZE;
  tmrlInfo.uiRefHeight = uiHeight + TMRL_TPL_SIZE;
  uint32_t      uiRealW   = tmrlInfo.uiRefWidth + TMRL_TPL_SIZE;
  uint32_t      uiRealH   = tmrlInfo.uiRefHeight + TMRL_TPL_SIZE;
  const UnitArea localUnitArea(pu.chromaFormat, Area(0, 0, uiRealW, uiRealH));
  ptrdiff_t      uiPredStride = m_tempBuffer[0].getBuf(localUnitArea.Y()).stride;
  Pel *piPred = m_tempBuffer[0].getBuf(localUnitArea.Y()).buf;
  const CodingStructure& cs = *cu.cs;
  Pel* piOrg = cs.picture->getRecoBuf(area).buf;
  ptrdiff_t iOrgStride = cs.picture->getRecoBuf(area).stride;
  piOrg -= (tmrlInfo.uiTemplateAbove * iOrgStride + tmrlInfo.uiTemplateLeft);

  DistParam distParamSad[2]; // above, left
  distParamSad[0].applyWeight = false;
  distParamSad[0].useMR = false;
  distParamSad[1].applyWeight = false;
  distParamSad[1].useMR = false;
  constexpr bool useSatd = false;

  m_timdSatdCost->setTimdDistParam(distParamSad[0], piOrg + tmrlInfo.uiTemplateLeft, piPred + tmrlInfo.uiTemplateLeft, iOrgStride, uiPredStride, channelBitDepth, COMPONENT_Y, uiWidth, tmrlInfo.uiTemplateAbove, 0, 1, useSatd);
  if (cu.lx())
  {
    m_timdSatdCost->setTimdDistParam(distParamSad[1], piOrg + tmrlInfo.uiTemplateAbove * iOrgStride, piPred + tmrlInfo.uiTemplateAbove * uiPredStride, iOrgStride, uiPredStride, channelBitDepth, COMPONENT_Y, tmrlInfo.uiTemplateLeft, uiHeight, 0, 1, useSatd);
  }

  // step-2. define search range.
  int8_t tmrlRefList[MRL_NUM_REF_LINES]{ 0 };
  uint8_t tmrlIntraModeList[NUM_LUMA_MODE]{ 0 };
  uint8_t sizeRef, sizeMode;
  getTmrlSearchRange(pu, tmrlRefList, tmrlIntraModeList, sizeRef, sizeMode);

  // step-3. search and sort
  static_vector<TmrlMode, MRL_LIST_SIZE> uiModeList;
  static_vector<uint64_t, MRL_LIST_SIZE> uiCostList;

  int iBestN = MRL_LIST_SIZE;
  if (!pu.cs->pcv->isEncoder)
  {
    iBestN = pu.cu->tmrlListIdx + 1;
  }

  for (uint8_t refIdx = 0; refIdx < sizeRef; refIdx++)
  {
    setReferenceArrayLengths(area);
    pu.multiRefIdx = tmrlRefList[refIdx];
    CHECK(!pu.multiRefIdx, "mrl idx shall not be 0.");
#if PDP
    m_refAvailable = false;
#endif
    xFillReferenceSamples(cs.picture->getRecoBuf(area), m_refBuffer[COMPONENT_Y][0], area, cu);

    for (uint8_t modeIdx = 0; modeIdx < sizeMode; modeIdx++)
    {
      pu.intraDir[ChannelType::LUMA] = tmrlIntraModeList[modeIdx];
      initTmrlIntraParams(pu, pu.Y(), *(pu.cs->sps));
      predTmrlIntraAng(pu, piPred, uiPredStride);

      uint64_t uiCost = 0;
      uiCost += distParamSad[0].distFunc(distParamSad[0]);

      if (uiCostList.size() >= iBestN)
      {
        uint64_t uiCostMax = uiCostList[iBestN - 1];
        if (uiCost > uiCostMax)
        {
          continue;
        }
      }

      if (cu.lx())
      {
        uiCost += distParamSad[1].distFunc(distParamSad[1]);
      }
      updateCandList(TmrlMode(pu.multiRefIdx, pu.intraDir[ChannelType::LUMA]), uiCost, uiModeList, uiCostList, iBestN);
    }
  }

  // step-4. fill the list
  for (auto i = 0; i < uiModeList.size(); i++)
  {
    m_tmrlList[i] = uiModeList[i];
  }
}
#endif

#if TMRL_CHROMA
void IntraPrediction::getChromaTmrlSearchRange(const PredictionUnit& pu, int8_t* tmrlRefList, uint8_t* tmrlIntraList, uint8_t& sizeRef, uint8_t& sizeMode)
{
  const CodingStructure& cs   = *pu.cs;
  const CompArea&        area = pu.Cb();
  CodingUnit&            cu   = *pu.cu;
  int aboveLines = cu.block(COMPONENT_Cb).y;

  for (sizeRef = 0; sizeRef < MAX_CHROMA_MRL_IDX; sizeRef++)
  {
    tmrlRefList[sizeRef] = CHROMA_MULTI_REF_LINE_IDX[sizeRef];
    if (CHROMA_MULTI_REF_LINE_IDX[sizeRef] >= aboveLines)
    {
      break;
    }
  }

  sizeMode = CHROMA_TMRL_MPM_SIZE;
  uint8_t chromaDirMode;
  int validNum = 0;
  bool hasMode[67] = { false };
  hasMode[PLANAR_IDX] = true;
  chromaDirMode = PU::getCoLocatedIntraLumaMode(pu);
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  if (chromaDirMode == PNN_IDX)
  {
    chromaDirMode = PLANAR_IDX;
  }
#endif
  if (hasMode[chromaDirMode] == false)
  {
    hasMode[chromaDirMode] = true;
    tmrlIntraList[validNum] = chromaDirMode;
    validNum++;
  }
  chromaDirMode = cu.dimdChromaMode;
  if (hasMode[chromaDirMode] == false)
  {
    hasMode[chromaDirMode] = true;
    tmrlIntraList[validNum] = chromaDirMode;
    validNum++;
  }
  chromaDirMode = DC_IDX;
  if (hasMode[chromaDirMode] == false)
  {
    hasMode[chromaDirMode] = true;
    tmrlIntraList[validNum] = chromaDirMode;
    validNum++;
  }
  // get co-located modes
  CompArea lumaArea = CompArea(COMPONENT_Y, pu.chromaFormat, pu.Cb().lumaPos(), recalcSize(pu.chromaFormat, ChannelType::CHROMA, ChannelType::LUMA, pu.Cb().size()));
  lumaArea = clipArea(lumaArea, pu.cs->picture->block(COMPONENT_Y));

  Position posList[5] = { lumaArea.center(), lumaArea.topLeft(), lumaArea.topRight(), lumaArea.bottomLeft(), lumaArea.bottomRight() };
  for (int n = 0; n < 5; n++)
  {
    if (validNum < sizeMode)
    {
      const PredictionUnit* lumaPU = pu.cs->picture->cs->getPU(posList[n], ChannelType::LUMA);
      chromaDirMode = PU::getIntraDirLuma(*lumaPU);
      if (hasMode[chromaDirMode] == false)
      {
        hasMode[chromaDirMode] = true;
        tmrlIntraList[validNum] = chromaDirMode;
        validNum++;
      }
    }
  }

  // get neighboring modes
  const Position posCand[5] =
  {
    pu.chromaPos().offset(-1,             area.height - 1),
    pu.chromaPos().offset(area.width - 1, -1),
    pu.chromaPos().offset(-1,             area.height),
    pu.chromaPos().offset(area.width,     -1),
    pu.chromaPos().offset(-1,             -1)
  };

  for (const Position& pos : posCand)
  {
    if (validNum < sizeMode)
    {
      if (cs.isDecomp(pos, ChannelType::CHROMA))
      {
        const PredictionUnit* puRef = cs.getPURestricted(pos, pu, ChannelType::CHROMA);
        if (puRef != nullptr && CU::isIntra(*puRef->cu) && !PU::isLMCMode(puRef->intraDir[ChannelType::CHROMA]))
        {
          chromaDirMode = PU::getFinalIntraMode(*puRef, ChannelType::CHROMA);
          if (hasMode[chromaDirMode] == false)
          {
            hasMode[chromaDirMode] = true;
            tmrlIntraList[validNum] = chromaDirMode;
            validNum++;
          }
        }
      }
    }
  }

#if JVET_AK0059_MDIP
  cu.isModeExcluded = false;
#endif
  fillMPMList(
#if JVET_AL0125_IMPROVEMENT_ON_MPM
    false,
    false,
#endif
    pu, tmrlIntraList, sizeMode, validNum, false
#if PDP
  , false
#endif
  );
#if JVET_AK0059_MDIP
  cu.isModeExcluded = true;
#endif
}

void IntraPrediction::predChromaTmrlIntraAng(PredictionUnit& pu, const ComponentID compID, Pel* pPred, ptrdiff_t uiStride)
{
  const CPelBuf& srcBuf = CPelBuf(m_refBuffer[compID][0], m_refBufferStride[compID], 2);
  const ClpRng& clpRng(pu.cu->cs->slice->clpRng(compID));

  switch (pu.intraDir[ChannelType::CHROMA])
  {
    case(DC_IDX):     xPredTmrlIntraDc(srcBuf, pPred, uiStride); break;
    default:          xPredTmrlIntraAng(srcBuf, clpRng, pPred, uiStride); break;
  }
}

void IntraPrediction::getChromaTmrlList(const CPelBuf& recoBufY, const CPelBuf& recoBufCb, const CPelBuf& recoBufCr, const CompArea& areaY, const CompArea& areaCb, const CompArea& areaCr, CodingUnit& cu, PredictionUnit& pu
  , InterPrediction* pcInterPred)
{
  if (!CS::isDualITree(*pu.cs) || !pu.cs->sps->getUseTmrl())
  {
    return;
  }

  // step-1. prepare buffers, cost functions, initialize size.
  UnitArea area(ChromaFormat::_420, areaY);
  CodingUnit lumaCU(area);
  PredictionUnit lumaPU(area);
  lumaPU.cu = &lumaCU;
  lumaCU.firstPU = &lumaPU;
  lumaCU.cs = cu.cs;
  lumaPU.cs = pu.cs;
  lumaCU.slice = cu.slice;
  int width = areaY.width;
  int height = areaY.height;
  const UnitArea localUnitArea(ChromaFormat::_420, Area(0, 0, width, height));
  PelBuf predY = m_tempBuffer[0].getBuf(localUnitArea.Y());
  DistParam cDistParamSatd;
  m_timdSatdCost->setDistParam(cDistParamSatd, recoBufY, predY, pu.cs->sps->getBitDepth(ChannelType::LUMA), COMPONENT_Y, true);
  cDistParamSatd.applyWeight = false;
  cDistParamSatd.useMR = false;

  int intraDir = pu.intraDir[ChannelType::CHROMA];
  tmrlInfo.uiWidth = areaCb.width;
  tmrlInfo.uiHeight = areaCb.height;
  tmrlInfo.uiTemplateAbove = TMRL_TPL_SIZE;
  tmrlInfo.uiTemplateLeft = TMRL_TPL_SIZE;
  tmrlInfo.uiRefWidth = areaCb.width + TMRL_TPL_SIZE;
  tmrlInfo.uiRefHeight = areaCb.height + TMRL_TPL_SIZE;
  int line = TMRL_TPL_SIZE;
  const UnitArea localUnitArea2(ChromaFormat::_420, Area(0, 0, (areaCb.width + line) * 2, (areaCb.height + line) * 2));
  PelBuf predCb = m_tempBuffer[0].getBuf(localUnitArea2.Cb());
  PelBuf predCr = m_tempBuffer[0].getBuf(localUnitArea2.Cr());
  int iRefX = 0;
  int iRefY = 0;
  uint32_t uiRefWidth = 0;
  uint32_t uiRefHeight = 0;
  TemplateType eTplType = CU::deriveTimdRefType(areaCb.x, areaCb.y, areaCb.width, areaCb.height, line, line, iRefX,
    iRefY, uiRefWidth, uiRefHeight);
  const Pel* piCb = recoBufCb.buf;
  ptrdiff_t iCbStride = recoBufCb.stride;
  piCb += (iRefY - areaCb.y) * iCbStride + (iRefX - areaCb.x);
  const Pel* piCr = recoBufCr.buf;
  ptrdiff_t iCrStride = recoBufCr.stride;
  piCr += (iRefY - areaCr.y) * iCrStride + (iRefX - areaCr.x);

  DistParam distParamSatd[2][2];   // above, left
  distParamSatd[0][0].applyWeight = false;
  distParamSatd[0][0].useMR = false;
  distParamSatd[0][1].applyWeight = false;
  distParamSatd[0][1].useMR = false;
  distParamSatd[1][0].applyWeight = false;
  distParamSatd[1][0].useMR = false;
  distParamSatd[1][1].applyWeight = false;
  distParamSatd[1][1].useMR = false;
  if (eTplType == TemplateType::LEFT_ABOVE_NEIGHBOR)
  {
    m_timdSatdCost->setTimdDistParam(distParamSatd[0][0], piCb + line, predCb.buf + line, iCbStride, predCb.stride, pu.cs->sps->getBitDepth(ChannelType::CHROMA), COMPONENT_Cb, areaCb.width, line, 0, 1, false);
    m_timdSatdCost->setTimdDistParam(distParamSatd[0][1], piCb + line * iCbStride, predCb.buf + line * predCb.stride, iCbStride, predCb.stride, pu.cs->sps->getBitDepth(ChannelType::CHROMA), COMPONENT_Cb, line, areaCb.height, 0, 1, false);
    m_timdSatdCost->setTimdDistParam(distParamSatd[1][0], piCr + line, predCr.buf + line, iCrStride, predCr.stride, pu.cs->sps->getBitDepth(ChannelType::CHROMA), COMPONENT_Cr, areaCr.width, line, 0, 1, false);
    m_timdSatdCost->setTimdDistParam(distParamSatd[1][1], piCr + line * iCrStride, predCr.buf + line * predCr.stride, iCrStride, predCr.stride, pu.cs->sps->getBitDepth(ChannelType::CHROMA), COMPONENT_Cr, line, areaCr.height, 0, 1, false);
  }
  else if (eTplType == TemplateType::LEFT_NEIGHBOR)
  {
    m_timdSatdCost->setTimdDistParam(distParamSatd[0][1], piCb, predCb.buf + line * predCb.stride, iCbStride, predCb.stride, pu.cs->sps->getBitDepth(ChannelType::CHROMA), COMPONENT_Cb, line, areaCb.height, 0, 1, false);
    m_timdSatdCost->setTimdDistParam(distParamSatd[1][1], piCr, predCr.buf + line * predCr.stride, iCrStride, predCr.stride, pu.cs->sps->getBitDepth(ChannelType::CHROMA), COMPONENT_Cr, line, areaCr.height, 0, 1, false);
  }
  else if (eTplType == TemplateType::ABOVE_NEIGHBOR)
  {
    m_timdSatdCost->setTimdDistParam(distParamSatd[0][0], piCb, predCb.buf + line, iCbStride, predCb.stride, pu.cs->sps->getBitDepth(ChannelType::CHROMA), COMPONENT_Cb, areaCb.width, line, 0, 1, false);
    m_timdSatdCost->setTimdDistParam(distParamSatd[1][0], piCr, predCr.buf + line, iCrStride, predCr.stride, pu.cs->sps->getBitDepth(ChannelType::CHROMA), COMPONENT_Cr, areaCr.width, line, 0, 1, false);
  }

  int logW = floorLog2(areaCb.width);
  int logH = floorLog2(areaCb.height);
  int logN = floorLog2(line);

  // step-2. define search range.
  int8_t tmrlRefList[MAX_CHROMA_MRL_IDX]{ 0 };
  uint8_t tmrlIntraModeList[NUM_LUMA_MODE]{ 0 };
  uint8_t sizeRef, sizeMode;
  getChromaTmrlSearchRange(pu, tmrlRefList, tmrlIntraModeList, sizeRef, sizeMode);

  // step-3. search and sort
  static_vector<TmrlMode, MRL_LIST_SIZE> uiModeList;
  static_vector<uint64_t, MRL_LIST_SIZE> uiCostList;

  int iBestN = CHROMA_TMRL_LIST_SIZE;

  if (!pu.cs->pcv->isEncoder)
  {
    iBestN = pu.chromaTmrlIdx + 1;
  }

  for (uint8_t refIdx = 0; refIdx < sizeRef; refIdx++)
  {
    lumaPU.multiRefIdx = tmrlRefList[refIdx] << 1;
    m_topRefLength = (areaCb.width + line) << 1;
    m_leftRefLength = (areaCb.height + line) << 1;
    pu.chromaMrlIdx = tmrlRefList[refIdx];
    xFillReferenceSamples(recoBufCb, m_refBuffer[COMPONENT_Cb][PRED_BUF_UNFILTERED], areaCb, *pu.cu);
    xFillReferenceSamples(recoBufCr, m_refBuffer[COMPONENT_Cr][PRED_BUF_UNFILTERED], areaCr, *pu.cu);
    for (uint8_t modeIdx = 0; modeIdx < sizeMode; modeIdx++)
    {
      Distortion uiCost = 0;
      lumaPU.intraDir[ChannelType::LUMA] = tmrlIntraModeList[modeIdx];
      // pred co-located luma area
      predCoLuma(areaY, recoBufY, lumaPU, lumaPU.intraDir[ChannelType::LUMA], predY, cu, pcInterPred);
      uiCost += cDistParamSatd.distFunc(cDistParamSatd);

      // chroma
      m_topRefLength = (areaCb.width + line) << 1;
      m_leftRefLength = (areaCb.height + line) << 1;
      pu.intraDir[ChannelType::CHROMA] = tmrlIntraModeList[modeIdx];
      if (eTplType != TemplateType::NO_NEIGHBOR)
      {
        Distortion costCbA = 0;
        Distortion costCbL = 0;
        Distortion costCrA = 0;
        Distortion costCrL = 0;
        initPredIntraParams(pu, areaCb, *(pu.cs->sps));
        predChromaTmrlIntraAng(pu, COMPONENT_Cb, predCb.buf, predCb.stride);
        initPredIntraParams(pu, areaCr, *(pu.cs->sps));
        predChromaTmrlIntraAng(pu, COMPONENT_Cr, predCr.buf, predCr.stride);

        if (eTplType == TemplateType::LEFT_ABOVE_NEIGHBOR)
        {
          costCbA += distParamSatd[0][0].distFunc(distParamSatd[0][0]);
          costCbL += distParamSatd[0][1].distFunc(distParamSatd[0][1]);

          costCrA += distParamSatd[1][0].distFunc(distParamSatd[1][0]);
          costCrL += distParamSatd[1][1].distFunc(distParamSatd[1][1]);
          uiCost += 8 * uiCost + ((costCbA + costCrA) << (logH + 2 - logN)) + ((costCbL + costCrL) << (logW + 2 - logN));
        }
        else if (eTplType == TemplateType::LEFT_NEIGHBOR)
        {
          costCbL += distParamSatd[0][1].distFunc(distParamSatd[0][1]);
          costCrL += distParamSatd[1][1].distFunc(distParamSatd[1][1]);
          uiCost += 8 * uiCost + ((costCbL + costCrL) << (logW + 2 - logN));
        }
        else if (eTplType == TemplateType::ABOVE_NEIGHBOR)
        {
          costCbA += distParamSatd[0][0].distFunc(distParamSatd[0][0]);
          costCrA += distParamSatd[1][0].distFunc(distParamSatd[1][0]);
          uiCost += 8 * uiCost + ((costCbA + costCrA) << (logH + 2 - logN));
        }
        else
        {
          CHECK(true, "wrong template type!");
        }
      }

      if (uiCostList.size() >= iBestN)
      {
        uint64_t uiCostMax = uiCostList[iBestN - 1];
        if (uiCost > uiCostMax)
        {
          continue;
        }
      }
      updateCandList(TmrlMode(tmrlRefList[refIdx], tmrlIntraModeList[modeIdx]), uiCost, uiModeList, uiCostList, iBestN);
    }
  }

  // step-4. fill the list
  for (auto i = 0; i < uiModeList.size(); i++)
  {
    m_chromaTmrlList[i] = uiModeList[i];
  }
  pu.chromaMrlIdx = 0;
  pu.intraDir[ChannelType::CHROMA] = intraDir;
}
#endif

#if JVET_AH0136_CHROMA_REORDERING || TMRL_CHROMA
void IntraPrediction::xFillReferenceSamplesForCoLuma(const CPelBuf &recoBuf, Pel* refBufUnfiltered, const CompArea &area, const CodingUnit &cu)
{
  const ChannelType      chType = toChannelType(area.compID);
  const CodingStructure &cs = *cu.cs;
  const SPS             &sps = *cs.sps;
  const PPS             &pps = *cs.pps;
  const PreCalcValues   &pcv = *cs.pcv;

#if TMRL_CHROMA
  const int multiRefIdx = cu.firstPU->multiRefIdx;
#else
  const int multiRefIdx = 0;
#endif

  const int  tuWidth = area.width;
  const int  tuHeight = area.height;
  const int  predSize = m_topRefLength;
  const int  predHSize = m_leftRefLength;
  const int predStride = predSize + 1 + multiRefIdx;
  m_refBufferStride[area.compID] = predStride;

  const bool noShift = pcv.noChroma2x2 && area.width == 4; // don't shift on the lowest level (chroma not-split)
  const int  unitWidth = pcv.minCUWidth >> (noShift ? 0 : getComponentScaleX(area.compID, sps.getChromaFormatIdc()));
  const int  unitHeight = pcv.minCUHeight >> (noShift ? 0 : getComponentScaleY(area.compID, sps.getChromaFormatIdc()));

#if TMRL_CHROMA
  int leftMrlUnitNum = multiRefIdx / unitHeight;
  int aboveMrlUnitNum = multiRefIdx / unitWidth;
#endif

  const int  totalAboveUnits = (predSize + (unitWidth - 1)) / unitWidth;
  const int  totalLeftUnits = (predHSize + (unitHeight - 1)) / unitHeight;
#if TMRL_CHROMA
  const int  totalUnits = totalAboveUnits + totalLeftUnits + 1 + leftMrlUnitNum + aboveMrlUnitNum; // for top-left and mrl
#else
  const int  totalUnits = totalAboveUnits + totalLeftUnits + 1; //+1 for top-left
#endif

  const int  numAboveUnits = std::max<int>(tuWidth / unitWidth, 1);
  const int  numLeftUnits = std::max<int>(tuHeight / unitHeight, 1);
  const int  numAboveRightUnits = totalAboveUnits - numAboveUnits;
  const int  numLeftBelowUnits = totalLeftUnits - numLeftUnits;

  CHECK(numAboveUnits <= 0 || numLeftUnits <= 0 || numAboveRightUnits <= 0 || numLeftBelowUnits <= 0, "Size not supported");

  // ----- Step 1: analyze neighborhood -----
#if TMRL_CHROMA
  bool  neighborFlags[4 * MAX_NUM_PART_IDXS_IN_CTU_WIDTH + MAX_REF_LINE_IDX + 1];
#else
  bool  neighborFlags[4 * MAX_NUM_PART_IDXS_IN_CTU_WIDTH + 1];
#endif
  int   numIntraNeighbor = 0;

  memset(neighborFlags, 0, totalUnits);

#if TMRL_CHROMA
  //top-left
  neighborFlags[totalLeftUnits + leftMrlUnitNum] = (area.x - multiRefIdx) > 0 && (area.y - multiRefIdx) > 0;
  numIntraNeighbor += neighborFlags[totalLeftUnits + leftMrlUnitNum] ? 1 : 0;
  //mrl above
  numIntraNeighbor += ((area.x - aboveMrlUnitNum * unitWidth) > 0 && (area.y - multiRefIdx) > 0) ? aboveMrlUnitNum : 0;
  for (int i = totalLeftUnits + leftMrlUnitNum + 1; i < totalLeftUnits + leftMrlUnitNum + 1 + aboveMrlUnitNum; i++)
  {
    neighborFlags[i] = ((area.x - aboveMrlUnitNum * unitWidth) > 0 && (area.y - multiRefIdx) > 0) ? true : false;
  }
  //above
  numIntraNeighbor += (area.y - multiRefIdx) > 0 ? numAboveUnits : 0;
  for (int i = totalLeftUnits + leftMrlUnitNum + 1 + aboveMrlUnitNum; i < totalLeftUnits + leftMrlUnitNum + 1 + aboveMrlUnitNum + numAboveUnits; i++)
  {
    neighborFlags[i] = (area.y - multiRefIdx) > 0 ? true : false;
  }
  //above right
  int picWidth = sps.getMaxPicWidthInLumaSamples();
  int ctuWidth = sps.getCTUSize();
  int ctuWidthInNum = area.x / ctuWidth;
  int wUnit = std::min((picWidth - area.x - tuWidth) / unitWidth, ((ctuWidthInNum + 1) * ctuWidth - area.x - tuWidth) / unitWidth);
  numIntraNeighbor += (area.y - multiRefIdx) > 0 ? std::min(numAboveRightUnits, wUnit) : 0;
  for (int i = totalLeftUnits + leftMrlUnitNum + 1 + aboveMrlUnitNum + numAboveUnits; i < totalLeftUnits + leftMrlUnitNum + 1 + aboveMrlUnitNum + numAboveUnits + numAboveRightUnits; i++)
  {
    neighborFlags[i] = (area.y - multiRefIdx) > 0 ? (i - (totalLeftUnits + 1 + numAboveUnits) < wUnit ? true : false) : false;
  }
  //mrl left
  numIntraNeighbor += ((area.x - multiRefIdx) > 0 && (area.y - leftMrlUnitNum * unitHeight) > 0) ? leftMrlUnitNum : 0;
  for (int i = totalLeftUnits + leftMrlUnitNum - 1; i > totalLeftUnits - 1; i--)
  {
    neighborFlags[i] = ((area.x - multiRefIdx) > 0 && (area.y - leftMrlUnitNum * unitHeight) > 0) ? true : false;
  }
  //left
  numIntraNeighbor += (area.x - multiRefIdx) > 0 ? numLeftUnits : 0;
  for (int i = totalLeftUnits - 1; i > totalLeftUnits - 1 - numLeftUnits; i--)
  {
    neighborFlags[i] = (area.x - multiRefIdx) > 0 ? true : false;
  }
  //left below
  int picHeight = sps.getMaxPicHeightInLumaSamples();
  int ctuHeight = sps.getCTUSize();
  int ctuHeightInNum = area.y / ctuHeight;
  int hUnit = std::min((picHeight - area.y - tuHeight) / unitHeight, ((ctuHeightInNum + 1) * ctuHeight - area.y - tuHeight) / unitHeight);
  numIntraNeighbor += (area.x - multiRefIdx) > 0 ? std::min(numLeftBelowUnits, hUnit) : 0;
  int y = 0;
  for (int i = totalLeftUnits - 1 - numLeftUnits; i > totalLeftUnits - 1 - numLeftUnits - numLeftBelowUnits; i--)
  {
    neighborFlags[i] = (area.x - multiRefIdx) > 0 ? (y < hUnit ? true : false) : false;
    y++;
  }
#else
  neighborFlags[totalLeftUnits] = area.x > 0 && area.y > 0;
  numIntraNeighbor += neighborFlags[totalLeftUnits] ? 1 : 0;
  numIntraNeighbor += area.y > 0 ? numAboveUnits : 0;
  for (int i = totalLeftUnits + 1; i < totalLeftUnits + 1 + numAboveUnits; i++)
  {
    neighborFlags[i] = area.y > 0 ? true : false;
  }
  int picWidth = pps.getPicWidthInLumaSamples();
  int ctuWidth = sps.getCTUSize();
  int ctuWidthInNum = area.x / ctuWidth;
  int wUnit = std::min((picWidth - area.x - tuWidth) / unitWidth, ((ctuWidthInNum + 1) * ctuWidth - area.x - tuWidth) / unitWidth);
  numIntraNeighbor += area.y > 0 ? std::min(numAboveRightUnits, wUnit) : 0;
  for (int i = totalLeftUnits + 1 + numAboveUnits; i < totalLeftUnits + 1 + numAboveUnits + numAboveRightUnits; i++)
  {
    neighborFlags[i] = area.y > 0 ? (i - (totalLeftUnits + 1 + numAboveUnits) < wUnit ? true : false) : false;
  }
  numIntraNeighbor += area.x > 0 ? numLeftUnits : 0;
  for (int i = totalLeftUnits - 1; i > totalLeftUnits - 1 - numLeftUnits; i--)
  {
    neighborFlags[i] = area.x > 0 ? true : false;
  }
  int picHeight = pps.getPicHeightInLumaSamples();
  int ctuHeight = sps.getCTUSize();
  int ctuHeightInNum = area.y / ctuHeight;
  int hUnit = std::min((picHeight - area.y - tuHeight) / unitHeight, ((ctuHeightInNum + 1) * ctuHeight - area.y - tuHeight) / unitHeight);
  numIntraNeighbor += area.x > 0 ? std::min(numLeftBelowUnits, hUnit) : 0;
  int y = 0;
  for (int i = totalLeftUnits - 1 - numLeftUnits; i > totalLeftUnits - 1 - numLeftUnits - numLeftBelowUnits; i--)
  {
    neighborFlags[i] = area.x > 0 ? (y < hUnit ? true : false) : false;
    y++;
  }
#endif

  // ----- Step 2: fill reference samples (depending on neighborhood) -----

  const Pel*      srcBuf = recoBuf.buf;
  const ptrdiff_t srcStride = recoBuf.stride;
  Pel*            ptrDst = refBufUnfiltered;
  const Pel*  ptrSrc;
  const Pel   valueDC = 1 << (sps.getBitDepth(chType) - 1);

  if (numIntraNeighbor == 0)
  {
    // Fill border with DC value
    for (int j = 0; j <= predSize + multiRefIdx; j++)
    {
      ptrDst[j] = valueDC;
    }
    for (int i = 0; i <= predHSize + multiRefIdx; i++)
    {
      ptrDst[i + predStride] = valueDC;
    }
  }
  else if (numIntraNeighbor == totalUnits)
  {
    // Fill top-left border and top and top right with rec. samples
    ptrSrc = srcBuf - (1 + multiRefIdx) * srcStride - (1 + multiRefIdx);

    std::memcpy(ptrDst, ptrSrc, sizeof(*ptrDst) * (predSize + multiRefIdx + 1));

    for (int i = 0; i <= predHSize + multiRefIdx; i++)
    {
      ptrDst[i + predStride] = ptrSrc[i * srcStride];
    }
  }
  else // reference samples are partially available
  {
    // Fill top-left sample(s) if available
    ptrSrc = srcBuf - (1 + multiRefIdx) * srcStride - (1 + multiRefIdx);
    ptrDst = refBufUnfiltered;
    if (neighborFlags[totalLeftUnits])
    {
      ptrDst[0] = ptrSrc[0];
      ptrDst[predStride] = ptrSrc[0];
      for (int i = 1; i <= multiRefIdx; i++)
      {
        ptrDst[i] = ptrSrc[i];
        ptrDst[i + predStride] = ptrSrc[i * srcStride];
      }
    }

    // Fill left & below-left samples if available (downwards)
#if TMRL_CHROMA
    ptrSrc += (1 + multiRefIdx - leftMrlUnitNum * unitHeight) * srcStride;
    ptrDst += (1 + multiRefIdx - leftMrlUnitNum * unitHeight) + predStride;
    for (int unitIdx = totalLeftUnits + leftMrlUnitNum - 1; unitIdx > 0; unitIdx--)
#else
    ptrSrc += (1 + multiRefIdx) * srcStride;
    ptrDst += (1 + multiRefIdx) + predStride;
    for (int unitIdx = totalLeftUnits - 1; unitIdx > 0; unitIdx--)
#endif
    {
      if (neighborFlags[unitIdx])
      {
        for (int i = 0; i < unitHeight; i++)
        {
          ptrDst[i] = ptrSrc[i * srcStride];
        }
      }
      ptrSrc += unitHeight * srcStride;
      ptrDst += unitHeight;
    }
    // Fill last below-left sample(s)
    if (neighborFlags[0])
    {
      int lastSample = (predHSize % unitHeight == 0) ? unitHeight : predHSize % unitHeight;
      for (int i = 0; i < lastSample; i++)
      {
        ptrDst[i] = ptrSrc[i * srcStride];
      }
    }

    // Fill above & above-right samples if available (left-to-right)
#if TMRL_CHROMA
    ptrSrc = srcBuf - srcStride * (1 + multiRefIdx) - aboveMrlUnitNum * unitWidth;
    ptrDst = refBufUnfiltered + 1 + multiRefIdx - aboveMrlUnitNum * unitWidth;
    for (int unitIdx = totalLeftUnits + leftMrlUnitNum + 1; unitIdx < totalUnits - 1; unitIdx++)
#else
    ptrSrc = srcBuf - srcStride * (1 + multiRefIdx);
    ptrDst = refBufUnfiltered + 1 + multiRefIdx;
    for (int unitIdx = totalLeftUnits + 1; unitIdx < totalUnits - 1; unitIdx++)
#endif
    {
      if (neighborFlags[unitIdx])
      {
        for (int j = 0; j < unitWidth; j++)
        {
          ptrDst[j] = ptrSrc[j];
        }
      }
      ptrSrc += unitWidth;
      ptrDst += unitWidth;
    }
    // Fill last above-right sample(s)
    if (neighborFlags[totalUnits - 1])
    {
      int lastSample = (predSize % unitWidth == 0) ? unitWidth : predSize % unitWidth;
      for (int j = 0; j < lastSample; j++)
      {
        ptrDst[j] = ptrSrc[j];
      }
    }

    // pad from first available down to the last below-left
    ptrDst = refBufUnfiltered;
    int lastAvailUnit = 0;
    if (!neighborFlags[0])
    {
      int firstAvailUnit = 1;
      while (firstAvailUnit < totalUnits && !neighborFlags[firstAvailUnit])
      {
        firstAvailUnit++;
      }

      // first available sample
      int firstAvailRow = -1;
      int firstAvailCol = 0;

#if TMRL_CHROMA
      if (firstAvailUnit < totalLeftUnits + leftMrlUnitNum)
      {
        firstAvailRow = (totalLeftUnits + leftMrlUnitNum - firstAvailUnit) * unitHeight + multiRefIdx - leftMrlUnitNum * unitHeight;
      }
      else if (firstAvailUnit == totalLeftUnits + leftMrlUnitNum)
      {
        firstAvailRow = multiRefIdx - leftMrlUnitNum * unitHeight;
      }
      else
      {
        firstAvailCol = (firstAvailUnit - totalLeftUnits - leftMrlUnitNum - 1) * unitWidth + 1 + multiRefIdx - aboveMrlUnitNum * unitWidth;
      }
#else
      if (firstAvailUnit < totalLeftUnits)
      {
        firstAvailRow = (totalLeftUnits - firstAvailUnit) * unitHeight + multiRefIdx;
      }
      else if (firstAvailUnit == totalLeftUnits)
      {
        firstAvailRow = multiRefIdx;
      }
      else
      {
        firstAvailCol = (firstAvailUnit - totalLeftUnits - 1) * unitWidth + 1 + multiRefIdx;
      }
#endif

      const Pel firstAvailSample = ptrDst[firstAvailRow < 0 ? firstAvailCol : firstAvailRow + predStride];

      // last sample below-left (n.a.)
      int lastRow = predHSize + multiRefIdx;

      // fill left column
      for (int i = lastRow; i > firstAvailRow; i--)
      {
        ptrDst[i + predStride] = firstAvailSample;
      }
      // fill top row
      if (firstAvailCol > 0)
      {
        for (int j = 0; j < firstAvailCol; j++)
        {
          ptrDst[j] = firstAvailSample;
        }
      }
      lastAvailUnit = firstAvailUnit;
    }

    // pad all other reference samples.
    int currUnit = lastAvailUnit + 1;
    while (currUnit < totalUnits)
    {
      if (!neighborFlags[currUnit]) // samples not available
      {
        // last available sample
        int lastAvailRow = -1;
        int lastAvailCol = 0;
#if TMRL_CHROMA
        if (lastAvailUnit < totalLeftUnits + leftMrlUnitNum)
        {
          lastAvailRow = (totalLeftUnits + leftMrlUnitNum - lastAvailUnit - 1) * unitHeight + multiRefIdx - leftMrlUnitNum * unitHeight + 1;
        }
        else if (lastAvailUnit == totalLeftUnits + leftMrlUnitNum)
        {
          lastAvailCol = multiRefIdx - leftMrlUnitNum * unitHeight;
        }
        else
        {
          lastAvailCol = (lastAvailUnit - totalLeftUnits - leftMrlUnitNum) * unitWidth + multiRefIdx - aboveMrlUnitNum * unitWidth;
        }
#else
        if (lastAvailUnit < totalLeftUnits)
        {
          lastAvailRow = (totalLeftUnits - lastAvailUnit - 1) * unitHeight + multiRefIdx + 1;
        }
        else if (lastAvailUnit == totalLeftUnits)
        {
          lastAvailCol = multiRefIdx;
        }
        else
        {
          lastAvailCol = (lastAvailUnit - totalLeftUnits) * unitWidth + multiRefIdx;
        }
#endif
        const Pel lastAvailSample = ptrDst[lastAvailRow < 0 ? lastAvailCol : lastAvailRow + predStride];

        // fill current unit with last available sample
#if TMRL_CHROMA
        if (currUnit < totalLeftUnits + leftMrlUnitNum)
        {
          for (int i = lastAvailRow - 1; i >= lastAvailRow - unitHeight; i--)
          {
            ptrDst[i + predStride] = lastAvailSample;
          }
        }
        else if (currUnit == totalLeftUnits + leftMrlUnitNum)
        {
          for (int i = 0; i < multiRefIdx - leftMrlUnitNum * unitHeight + 1; i++)
          {
            ptrDst[i + predStride] = lastAvailSample;
          }
          for (int j = 0; j < multiRefIdx - aboveMrlUnitNum * unitWidth + 1; j++)
          {
            ptrDst[j] = lastAvailSample;
          }
        }
        else
        {
          int numSamplesInUnit = (currUnit == totalUnits - 1) ? ((predSize % unitWidth == 0) ? unitWidth : predSize % unitWidth) : unitWidth;
          for (int j = lastAvailCol + 1; j <= lastAvailCol + numSamplesInUnit; j++)
          {
            ptrDst[j] = lastAvailSample;
          }
        }
#else
        if (currUnit < totalLeftUnits)
        {
          for (int i = lastAvailRow - 1; i >= lastAvailRow - unitHeight; i--)
          {
            ptrDst[i + predStride] = lastAvailSample;
          }
        }
        else if (currUnit == totalLeftUnits)
        {
          for (int i = 0; i < multiRefIdx + 1; i++)
          {
            ptrDst[i + predStride] = lastAvailSample;
          }
          for (int j = 0; j < multiRefIdx + 1; j++)
          {
            ptrDst[j] = lastAvailSample;
          }
        }
        else
        {
          int numSamplesInUnit = (currUnit == totalUnits - 1) ? ((predSize % unitWidth == 0) ? unitWidth : predSize % unitWidth) : unitWidth;
          for (int j = lastAvailCol + 1; j <= lastAvailCol + numSamplesInUnit; j++)
          {
            ptrDst[j] = lastAvailSample;
          }
        }
#endif
      }
      lastAvailUnit = currUnit;
      currUnit++;
    }
  }
}

void IntraPrediction::predCoLuma(const CompArea &area, const CPelBuf &recoBuf, PredictionUnit &pu, uint8_t predMode, PelBuf predBuf, CodingUnit &chromaCu, InterPrediction *pcInterPred)
{
  pu.intraDir[ChannelType::LUMA] = predMode;

  {
    initPredIntraParams(pu, area, *pu.cs->sps);
    m_leftRefLength = (area.height << 1);
    m_topRefLength = (area.width << 1);
    Pel *refBufUnfiltered = m_refBuffer[area.compID][PRED_BUF_UNFILTERED];
    Pel *refBufFiltered = m_refBuffer[area.compID][PRED_BUF_FILTERED];
    xFillReferenceSamplesForCoLuma(recoBuf, refBufUnfiltered, area, *pu.cu);
    if (m_ipaParam.refFilterFlag)
    {
      xFilterReferenceSamples(refBufUnfiltered, refBufFiltered, area, *pu.cs->sps, 0);
    }
#if PDP
#if JVET_AK0118_BF_FOR_INTRA_PRED
    predIntraAng(COMPONENT_Y, predBuf, pu, true, 
#if JVET_AB0157_INTRA_FUSION
      false,
#endif    
      
      false);
#else
    predIntraAng(COMPONENT_Y, predBuf, pu, false);
#endif
#else
    predIntraAng(COMPONENT_Y, predBuf, pu);
#endif
  }
}
#endif

#if EIP
void CccmCovariance::solveEip(const TCccmCoeff* A, const TCccmCoeff* Y, const int sampleNum, const int lumaOffset, CccmModel& model, bool bMm)
{
  const int numParams = model.getNumParams();
  CHECK( CCCM_REF_SAMPLES_MAX < sampleNum, "Insufficient buffer size" );
  CHECK( CCCM_NUM_PARAMS_MAX < numParams, "Insufficient buffer size" );

  int i = 0;
  for (int coli0 = 0; coli0 < numParams; coli0++)
  {
    for (int coli1 = coli0; coli1 < numParams; coli1++)
    {
      ATA[coli0][coli1] = A[i];
      i++;
    }
  }
  // Regularization parameter: L2 multiplier * number of parameters
  int regularizationParam;
  if (bMm)
  {
    if (sampleNum <= L2_MM_SAMPLE_THR[0])
    {
      regularizationParam = L2_MM_EIP_REG[0] * numParams;
    }
    else if (sampleNum <= L2_MM_SAMPLE_THR[1])
    {
      regularizationParam = L2_MM_EIP_REG[1] * numParams;
    }
    else if (sampleNum <= L2_MM_SAMPLE_THR[2])
    {
      regularizationParam = L2_MM_EIP_REG[2] * numParams;
    }
    else if (sampleNum <= L2_MM_SAMPLE_THR[3])
    {
      regularizationParam = L2_MM_EIP_REG[3] * numParams;
    }
    else if (sampleNum <= L2_MM_SAMPLE_THR[4])
    {
      regularizationParam = L2_MM_EIP_REG[4] * numParams;
    }
    else
    {
      regularizationParam = L2_MM_EIP_REG[5] * numParams;
    }
  }
  else
  {
    regularizationParam = (sampleNum <= REGULARIZED_EIP_L2_SAMPLE_THRESHOLD) ? REGULARIZED_EIP_L2_SMALL * numParams : REGULARIZED_EIP_L2_LARGE * numParams;
  }
#if JVET_AJ0237_INTERNAL_12BIT
  regularizationParam <<= 2 * std::max(0, model.bd - 10);
#endif

  for (int coli0 = 0; coli0 < numParams - 1; coli0++) // The last term (bias) is not regularized.
  {
    ATA[coli0][coli0] += regularizationParam;
  }

  for (int coli = 0; coli < numParams; coli++)
  {
    ATCb[coli] = Y[coli];
  }

  // Remove chromaOffset from stats to update cross-correlation
  for( int coli = 0; coli < numParams; coli++ )
  {
    ATCb[coli] = ATCb[coli] - ((ATA[coli][numParams - 1] * lumaOffset) >> (model.bd - 1));
  }
  // Scale the matrix and vector to selected dynamic range
  int matrixShift = 28 - 2 * model.bd - ceilLog2(sampleNum);

  if (matrixShift > 0)
  {
    for (int coli0 = 0; coli0 < numParams; coli0++)
    {
      for (int coli1 = coli0; coli1 < numParams; coli1++)
      {
        ATA[coli0][coli1] <<= matrixShift;
      }
    }

    for (int coli = 0; coli < numParams; coli++)
    {
      ATCb[coli] <<= matrixShift;
    }
  }
  else if (matrixShift < 0)
  {
    matrixShift = -matrixShift;

    for (int coli0 = 0; coli0 < numParams; coli0++)
    {
      for (int coli1 = coli0; coli1 < numParams; coli1++)
      {
        ATA[coli0][coli1] >>= matrixShift;
      }
    }

    for (int coli = 0; coli < numParams; coli++)
    {
      ATCb[coli] >>= matrixShift;
    }
  }
  // Solve the filter coefficients
  gaussElimination(ATA, ATCb, model.params.data(), nullptr, nullptr, numParams, 1, model.bd);

  // Add the chroma offset to bias term (after shifting up by CCCM_DECIM_BITS and down by cccmModelCb.bd - 1)
#if JVET_AJ0237_INTERNAL_12BIT
  model.params[numParams - 1] += lumaOffset << (model.decimBits - (model.bd - 1));
#else
  model.params[numParams - 1] += lumaOffset << (CCCM_DECIM_BITS - (model.bd - 1));
#endif
}

void IntraPrediction::initEipParams(const PredictionUnit& pu, const ComponentID compId)
{
  const ChannelType chType = toChannelType(compId);
  const CodingUnit& cu = *pu.cu;
  const CodingStructure& cs = *cu.cs;
  const SPS& sps = *cs.sps;
  const PreCalcValues& pcv = *cs.pcv;
  const auto& area = pu.blocks[compId];
  const int height = area.height;
  const int width = area.width;
  const bool noShift = pcv.noChroma2x2 && width == 4;   // don't shift on the lowest level (chroma not-split)
  const int  compScaleX = getComponentScaleX(compId, sps.getChromaFormatIdc());
  const int  compScaleY = getComponentScaleY(compId, sps.getChromaFormatIdc());
  const int  unitWidth = pcv.minCUWidth >> (noShift ? 0 : compScaleX);
  const int  unitHeight = pcv.minCUHeight >> (noShift ? 0 : compScaleY);

  const int  totalAboveUnits = (2 * width + (unitWidth - 1)) / unitWidth;
  const int  totalLeftUnits = (2 * height + (unitHeight - 1)) / unitHeight;
  const int  numAboveUnits = std::max<int>(width / unitWidth, 1);
  const int  numLeftUnits = std::max<int>(height / unitHeight, 1);
  const int  numAboveRightUnits = totalAboveUnits - numAboveUnits;
  const int  numLeftBelowUnits = totalLeftUnits - numLeftUnits;

  static bool neighborFlags[4 * MAX_NUM_PART_IDXS_IN_CTU_WIDTH + 1] = { false }; // Just a dummy array here, content not used
  int avaiAboveRightUnits = isAboveRightAvailable(cu, chType, area.topRight(), numAboveRightUnits, unitWidth, (neighborFlags + totalLeftUnits + 1 + numAboveUnits));
  int avaiLeftBelowUnits = isBelowLeftAvailable(cu, chType, area.bottomLeft(), numLeftBelowUnits, unitHeight, (neighborFlags + totalLeftUnits - 1 - numLeftUnits));

  const Position tplSize = getRecoLinesEIP(cu, compId);
  m_cccmBlkArea.x = tplSize.x + EIP_FILTER_SIZE;
  m_cccmBlkArea.y = tplSize.y + EIP_FILTER_SIZE;
  m_cccmBlkArea.width = width + m_cccmBlkArea.x + avaiAboveRightUnits * unitWidth;
  m_cccmBlkArea.height = height + m_cccmBlkArea.y + avaiLeftBelowUnits  * unitHeight;
  m_cccmLumaOffset = pu.cs->picture->getRecoBuf(pu.blocks[compId]).at(-1, -1);

  // fill reconstruction buffer
  const int refSizeY = m_cccmBlkArea.y;
  const int refSizeX = m_cccmBlkArea.x;
  const int refHeight = m_cccmBlkArea.height;
  const int refWidth = m_cccmBlkArea.width;
  const int refPosPicX = pu.blocks[compId].x - refSizeX;
  const int refPosPicY = pu.blocks[compId].y - refSizeY;
  const Pel* piReco = cs.picture->getRecoBuf(compId).buf;
  const ptrdiff_t picStride = cs.picture->getRecoBuf(compId).stride;
  CPelBuf recoTopAndTopLeft(piReco + refPosPicX + refPosPicY * picStride, picStride, refWidth, refSizeY);
  PelBuf refTopAndTopLeft(m_eipBuffer, refWidth, refWidth, refSizeY);
  refTopAndTopLeft.copyFrom(recoTopAndTopLeft);
  CPelBuf recoLeft(piReco + refPosPicX + (refPosPicY + refSizeY) * picStride, picStride, refSizeX, refHeight - refSizeY);
  PelBuf refLeft(m_eipBuffer + refWidth * refSizeY, refWidth, refSizeX, refHeight - refSizeY);
  refLeft.copyFrom(recoLeft);

  int min = MAX_INT;
  int max = 0;
  int startY = refPosPicY < 0 ? -refPosPicY : 0;
  const int startX = refPosPicX < 0 ? -refPosPicX : 0;
  double sum = 0;
  int samplesNum = 0;

  for(int y = startY; y < refTopAndTopLeft.height; y++)
  {
    for(int x = startX; x < refTopAndTopLeft.width; x++)
    {
      int sample = refTopAndTopLeft.at(x,y);
      min = sample < min ? sample : min;
      max = sample > max ? sample : max;
      if(y >= (refTopAndTopLeft.height >> 1) && x >= (refSizeX >> 1))
      {
        sum += sample;
        samplesNum++;
      }
    }
  }
  startY = (refPosPicY + refSizeY) < 0 ? -(refPosPicY + refSizeY) : 0;
  for(int y = startY; y < refLeft.height; y++)
  {
    for(int x = startX; x < refLeft.width; x++)
    {
      int sample = refLeft.at(x,y);
      min = sample < min ? sample : min;
      max = sample > max ? sample : max;
      if(x >= (refLeft.width >> 1))
      {
        sum += sample;
        samplesNum++;
      }
    }
  }
  m_eipClipMin = min;
  m_eipClipMax = max;
  m_eipBias    = 1 << (pu.cu->slice->getSPS()->getBitDepth(chType) - 1);
  m_eipAvg = Pel( sum / samplesNum);
}

void IntraPrediction::setInputsVec(Pel *inputs, PelBuf &reco, int w, int h, int filterShape)
{
  inputs[EIP_FILTER_TAP - 1] = m_eipBias;
  for(int idx = 0; idx < EIP_FILTER_TAP - 1; idx++)
  {
    inputs[idx] = reco.at(w + g_eipFilter[filterShape][idx].x, h + g_eipFilter[filterShape][idx].y);
  }
}

void IntraPrediction::getCurEipCands(const PredictionUnit& pu, static_vector<EipModelCandidate, NUM_DERIVED_EIP>& candList, const ComponentID compId, const bool fastTest)
{
  if(!getAllowedEip(*pu.cu, compId))
  {
    return;
  }

  const Position tplSize = getRecoLinesEIP(*pu.cu, compId);
  const int refSizeY = m_cccmBlkArea.y;
  const int refSizeX = m_cccmBlkArea.x;
  const int refHeight = m_cccmBlkArea.height;
  const int refWidth = m_cccmBlkArea.width;
  PelBuf refBuf(m_eipBuffer, refWidth, refHeight);
  const int bd = pu.cu->slice->getSPS()->getBitDepth(ChannelType::LUMA);
  const int log2BatchSize = 10;
  const int batchSize = (1 << log2BatchSize);
  const int sizeAtaBuf = ((EIP_FILTER_TAP + 1) * EIP_FILTER_TAP) >> 1;
  const int numInputs = EIP_FILTER_TAP;
  static_vector<EIPInfo, NUM_DERIVED_EIP> eipInfoList;
  if (pu.cs->pcv->isEncoder)
  {
    m_numSigEip = getAllowedCurEip(*pu.cu, compId, eipInfoList, false);
    getAllowedCurEip(*pu.cu, compId, eipInfoList, true);
  }
  else
  {
    getAllowedCurEip(*pu.cu, compId, eipInfoList, pu.cu->eipMmFlag);
  }
  memset(mmEipATABuf, 0, sizeof(TCccmCoeff) * 2 * NUM_EIP_COMB * sizeAtaBuf);
  memset(mmEipATYBuf, 0, sizeof(TCccmCoeff) * 2 * NUM_EIP_COMB * EIP_FILTER_TAP);
  memset(ATABuf[0], 0, sizeof(TCccmCoeff) * NUM_EIP_COMB * sizeAtaBuf);
  memset(ATYBuf[0], 0, sizeof(TCccmCoeff) * NUM_EIP_COMB * EIP_FILTER_TAP);
  for (int i = 0; i < NUM_EIP_SHAPE * NUM_EIP_BASE_RECOTYPE; i++)
  {
    bSrcBufFilled[i] = false;
  }
  for (int i = 0; i < NUM_EIP_BASE_RECOTYPE; i++)
  {
    bDstBufFilled[i] = false;
    numSamplesBuf[i] = 0;
  }
  if (!pu.cs->pcv->isEncoder) // decoder derives one set of coefficients.
  {
    const auto eipInfoBackup = eipInfoList[pu.intraDir[ChannelType::LUMA]];
    eipInfoList.clear();
    eipInfoList.push_back(eipInfoBackup);
  }
  static_vector<int, NUM_EIP_BASE_RECOTYPE> refIdxList;
  bool bMmMode = pu.cs->pcv->isEncoder || pu.cu->eipMmFlag;
  int thrd = m_eipAvg;
  for(int i = 0; i < eipInfoList.size(); i++)
  {
    EIPInfo mode = eipInfoList[i];
    EipModelCandidate cand;
    cand.bMm = pu.cs->pcv->isEncoder ? (i >= m_numSigEip): pu.cu->eipMmFlag;
    int recoType = mode.recoType, filterShape = mode.filterShape;
    CccmModel model(EIP_FILTER_TAP, bd);
    TCccmCoeff ATA[sizeAtaBuf]{ 0 };
    TCccmCoeff ATY[EIP_FILTER_TAP]{ 0 };
    int totalSamples = 0;
    CccmModel model1(EIP_FILTER_TAP, bd);
    TCccmCoeff ATA1[sizeAtaBuf]{ 0 };
    TCccmCoeff ATY1[EIP_FILTER_TAP]{ 0 };
    int totalSamples1 = 0;
    // push needed refIdx for current mode.
    refIdxList.clear();
    if (recoType == EIP_AL || recoType == EIP_AL_A || recoType == EIP_AL_L || recoType == EIP_AL_A_L)
    {
      refIdxList.push_back(EIP_AL);
    }
    if (recoType == EIP_A || recoType == EIP_AL_A || recoType == EIP_AL_A_L)
    {
      refIdxList.push_back(EIP_A);
    }
    if (recoType == EIP_L || recoType == EIP_AL_L || recoType == EIP_AL_A_L)
    {
      refIdxList.push_back(EIP_L);
    }
    for (auto refIdx: refIdxList)
    {
      const int srcBufIdx = filterShape + refIdx * NUM_EIP_BASE_RECOTYPE;
      const int mmIdx0    = srcBufIdx << 1;
      const int mmIdx1    = mmIdx0 + 1;

      // fill src buffer
      if (!bSrcBufFilled[srcBufIdx])
      {
        bSrcBufFilled[srcBufIdx] = true;

        int startX, startY, endX, endY;

        if (refIdx == EIP_AL)
        {
          startX = refSizeX - tplSize.x;
          startY = refSizeY - tplSize.y;
          endX   = refSizeX;
          endY   = refSizeY;
        }
        else if (refIdx == EIP_A)
        {
          startX = refSizeX;
          startY = refSizeY - tplSize.y;
          endX   = refWidth;
          endY   = refSizeY;
        }
        else   // EIP_L
        {
          startX = refSizeX - tplSize.x;
          startY = refSizeY;
          endX   = refSizeX;
          endY   = refHeight;
        }

        if (bMmMode)
        {
          int numMmSamples[2] = {};

          for (int y = startY; y < endY; y++)
          {
            for (int x = startX; x < endX; x++)
            {
              m_mmEipInputs[0][numInputs - 1][numMmSamples[0]] =  m_mmEipInputs[1][numInputs - 1][numMmSamples[1]] = m_eipBias;

              for (int inputIdx = 0; inputIdx < numInputs - 1; inputIdx++)
              {
                m_mmEipInputs[0][inputIdx][numMmSamples[0]] =  m_mmEipInputs[1][inputIdx][numMmSamples[1]] =
                    refBuf.at(x + g_eipFilter[filterShape][inputIdx].x, y + g_eipFilter[filterShape][inputIdx].y);
              }

              m_mmEipYBuffer[mmIdx0][numMmSamples[0]] = m_mmEipYBuffer[mmIdx1][numMmSamples[1]] = refBuf.at(x, y);

              const int ref =  filterShape == 0 ? ((m_mmEipInputs[0][0][numMmSamples[0]] + m_mmEipInputs[0][3][numMmSamples[0]] + 1) >> 1): m_mmEipInputs[0][1][numMmSamples[0]];

              numMmSamples[0] += ref <= thrd ? 1: 0;
              numMmSamples[1] += ref > thrd ? 1: 0;
            }
          }

          for (int part = 0; part < 2; part++)
          {
            const int numSamples                      = numMmSamples[part];
            numMmSamplesBuf[part][srcBufIdx]          = numSamples;
            const int samplesInBatches                = (numSamples >> log2BatchSize) << log2BatchSize;
            int       i                               = 0;
            for (int coli0 = 0; coli0 < numInputs; coli0++)
            {
              for (int coli1 = coli0; coli1 < numInputs; coli1++)
              {
                for (int offset = 0; offset < samplesInBatches; offset += batchSize)
                {
                  mmEipATABuf[part][srcBufIdx][i] +=
                    m_calcAeipGroupSum(&m_mmEipInputs[part][coli0][offset],
                                        &m_mmEipInputs[part][coli1][offset], batchSize);
                }
                mmEipATABuf[part][srcBufIdx][i] += m_calcAeipGroupSum(
                  &m_mmEipInputs[part][coli0][samplesInBatches],
                  &m_mmEipInputs[part][coli1][samplesInBatches], numSamples - samplesInBatches);

                i++;
              }
            }

            for (int coli = 0; coli < numInputs; coli++)
            {
              for (int offset = 0; offset < samplesInBatches; offset += batchSize)
              {
                mmEipATYBuf[part][srcBufIdx][coli] +=
                  m_calcAeipGroupSum(&m_mmEipInputs[part][coli][offset],
                                      &m_mmEipYBuffer[mmIdx0 + part][offset], batchSize);
              }
              mmEipATYBuf[part][srcBufIdx][coli] += m_calcAeipGroupSum(
                &m_mmEipInputs[part][coli][samplesInBatches],
                &m_mmEipYBuffer[mmIdx0 + part][samplesInBatches], numSamples - samplesInBatches);
            }
          }
        }
        else
        {
          int numSamples = 0;
          for (int y = startY; y < endY; y++)
          {
            for (int x = startX; x < endX; x++)
            {
              m_a[numInputs - 1][numSamples] = m_eipBias;

              for (int inputIdx = 0; inputIdx < numInputs - 1; inputIdx++)
              {
                m_a[inputIdx][numSamples] = refBuf.at(x + g_eipFilter[filterShape][inputIdx].x, y + g_eipFilter[filterShape][inputIdx].y);
              }
              numSamples++;
            }
          }
          numSamplesBuf[refIdx] = numSamples;

          if (!bDstBufFilled[refIdx])
          {
            bDstBufFilled[refIdx] = true;
            numSamples            = 0;
            for (int y = startY; y < endY; y++)
            {
              for (int x = startX; x < endX; x++)
              {
                m_eipYBuffer[refIdx][numSamples++] = refBuf.at(x, y);
              }
            }
          }

          const int samplesInBatches = (numSamples >> log2BatchSize) << log2BatchSize;
          int       i                = 0;
          for (int coli0 = 0; coli0 < numInputs; coli0++)
          {
            for (int coli1 = coli0; coli1 < numInputs; coli1++)
            {
              for (int offset = 0; offset < samplesInBatches; offset += batchSize)
              {
                ATABuf[srcBufIdx][i] += m_calcAeipGroupSum(&m_a[coli0][offset], &m_a[coli1][offset], batchSize);
              }
              ATABuf[srcBufIdx][i] += m_calcAeipGroupSum(&m_a[coli0][samplesInBatches], &m_a[coli1][samplesInBatches],
                                                          numSamples - samplesInBatches);
              i++;
            }
          }

          for (int coli = 0; coli < numInputs; coli++)
          {
            for (int offset = 0; offset < samplesInBatches; offset += batchSize)
            {
              ATYBuf[srcBufIdx][coli] +=
                m_calcAeipGroupSum(&m_a[coli][offset], &m_eipYBuffer[refIdx][offset], batchSize);
            }
            ATYBuf[srcBufIdx][coli] += m_calcAeipGroupSum(
              &m_a[coli][samplesInBatches], &m_eipYBuffer[refIdx][samplesInBatches], numSamples - samplesInBatches);
          }
        }
      }
      if (cand.bMm)
      {
        for (int i = 0; i < sizeAtaBuf; i++)
        {
          ATA[i] += mmEipATABuf[0][srcBufIdx][i];
          ATA1[i] += mmEipATABuf[1][srcBufIdx][i];
        }

        for (int coli = 0; coli < numInputs; coli++)
        {
          ATY[coli] += mmEipATYBuf[0][srcBufIdx][coli];
          ATY1[coli] += mmEipATYBuf[1][srcBufIdx][coli];
        }
        totalSamples += numMmSamplesBuf[0][srcBufIdx];
        totalSamples1 += numMmSamplesBuf[1][srcBufIdx];
      }
      else if(pu.cs->pcv->isEncoder)
      {
        for (int i = 0; i < sizeAtaBuf; i++)
        {
          ATA[i] += (mmEipATABuf[0][srcBufIdx][i] + mmEipATABuf[1][srcBufIdx][i]);
        }

        for (int coli = 0; coli < numInputs; coli++)
        {
          ATY[coli] += (mmEipATYBuf[0][srcBufIdx][coli] + mmEipATYBuf[1][srcBufIdx][coli]);
        }
        totalSamples += (numMmSamplesBuf[0][srcBufIdx] + numMmSamplesBuf[1][srcBufIdx]);
      }
      else
      {
        for (int i = 0; i < sizeAtaBuf; i++)
        {
          ATA[i] += ATABuf[srcBufIdx][i];
        }

        for (int coli = 0; coli < numInputs; coli++)
        {
          ATY[coli] += ATYBuf[srcBufIdx][coli];
        }
        totalSamples += numSamplesBuf[refIdx];
      }
    }
    m_cccmSolver.solveEip(ATA, ATY, totalSamples, m_cccmLumaOffset, model, cand.bMm);
    cand.filterShape = filterShape;
    memcpy(cand.params, model.params.data(), sizeof(cand.params));

    if(cand.bMm)
    {
      cand.eipMmThrd = thrd;
      m_cccmSolver.solveEip(ATA1, ATY1, totalSamples1, m_cccmLumaOffset, model1, true);
      memcpy(cand.params1, model1.params.data(), sizeof(cand.params1));
    }

    candList.push_back(cand);
  }
}

void IntraPrediction::eipPred(const PredictionUnit& pu, PelBuf& piPred, const ComponentID compId)
{
  EipModelCandidate model = pu.cu->eipModel;
  CccmModel cand(EIP_FILTER_TAP, pu.cu->slice->getSPS()->getBitDepth(toChannelType(compId)));
  memcpy(cand.params.data(), model.params, sizeof(model.params));

  const int refSizeY = m_cccmBlkArea.y;
  const int refSizeX = m_cccmBlkArea.x;
  const int stride = m_cccmBlkArea.width;
  const int blockHeight = piPred.height;
  const int blockWidth = piPred.width;

  PelBuf predBuf(m_eipBuffer + refSizeY * stride + refSizeX, stride, blockWidth, blockHeight);
  const ScanElement* scan = g_scanOrder[SCAN_UNGROUPED][CoeffScanType::DIAG][gp_sizeIdxInfo->idxFrom(blockWidth)][gp_sizeIdxInfo->idxFrom(blockHeight)];
  const int num = blockWidth * blockHeight;
  Pel inputs[EIP_FILTER_TAP];
  ClpRng clipRng = pu.cu->slice->clpRngs().comp[compId];
  clipRng.min = std::max( clipRng.min, m_eipClipMin);
  clipRng.max = std::min( clipRng.max, m_eipClipMax);

  if(model.bMm)
  {
    CccmModel cand1(EIP_FILTER_TAP, pu.cu->slice->getSPS()->getBitDepth(toChannelType(compId)));
    memcpy(cand1.params.data(), model.params1, sizeof(model.params1));
    const int thrd = model.eipMmThrd;
    for (int scanIdx = 0; scanIdx < num; scanIdx++)
    {
      setInputsVec(inputs, predBuf, scan[scanIdx].x, scan[scanIdx].y, model.filterShape);

      if (getEipInputsAvg(inputs, model.filterShape) <= thrd)
      {
        predBuf.at(scan[scanIdx].x, scan[scanIdx].y) = ClipPel(cand.convolve(inputs), clipRng);
      }
      else
      {
        predBuf.at(scan[scanIdx].x, scan[scanIdx].y) = ClipPel(cand1.convolve(inputs), clipRng);
      }
    }
  }
  else
  {
    for (int scanIdx = 0; scanIdx < num; scanIdx++)
    {
      setInputsVec(inputs, predBuf, scan[scanIdx].x, scan[scanIdx].y, model.filterShape);
      predBuf.at(scan[scanIdx].x, scan[scanIdx].y) = ClipPel(cand.convolve(inputs), clipRng);
    }
  }

  piPred.copyFrom(predBuf);
}

void IntraPrediction::getNeiEipCands(const PredictionUnit& pu, static_vector<EipModelCandidate, MAX_MERGE_EIP>& candList, const ComponentID compId)
{
  if(!getAllowedEipMerge(*pu.cu, compId))
  {
    return;
  }

  const CompArea& area = pu.blocks[compId];
  const ChannelType channelType = toChannelType(compId);
  int numCand = 0;
  const int maxCands = MAX_MERGE_EIP;
  const CodingStructure &cs = *pu.cs;
  const Position topLeft = area.topLeft();
  const Position posCand[5] = {
    topLeft.offset(-1, area.height - 1),
    topLeft.offset(area.width - 1, -1),
    topLeft.offset(-1, -1),
    topLeft.offset(area.width, -1),
    topLeft.offset(-1, area.height),
  };

  auto getEipModel = [&](Position pos) -> void
  {
    const PredictionUnit* neighborPu = cs.getPURestricted(pos, pu, channelType); // PU::getPUFromPos(pu, channelType, pos);
    if (neighborPu && neighborPu->cu->eipFlag)
    {
      EipModelCandidate cand = neighborPu->cu->eipModel;
      bool bIncludedModel = false;
      for (auto i = 0; i < candList.size(); i++)
      {
        if(cand.isTheSameParams(candList[i]))
        {
          bIncludedModel = true;
          break;
        }
      }
      if(!bIncludedModel)
      {
        candList.push_back(cand);
        numCand++;
      }
    }
    if (numCand >= maxCands)
    {
      return;
    }
  };

  for (int posIdx = 0; posIdx < 5; posIdx++)
  {
    getEipModel(posCand[posIdx]);
  }

  auto tryToAddOneModel = [&](const EipModelCandidate& cand)
  {
    bool bIncludedModel = false;
    for (auto i = 0; i < candList.size(); i++)
    {
      if(cand.isTheSameParams(candList[i]))
      {
        bIncludedModel = true;
        break;
      }
    }
    if(!bIncludedModel)
    {
      candList.push_back(cand);
      numCand++;
    }
    if (numCand >= maxCands)
    {
      return;
    }
  };
  const Slice &slice = *pu.cs->slice;
  if (!slice.isIntra() && compId == COMPONENT_Y)
  {
    const Picture* const pColPic = slice.getRefPic(RefPicList(slice.isInterB() ? 1 - slice.getColFromL0Flag() : 0), slice.getColRefIdx());
    bool isRefScaled = pColPic->isRefScaled(slice.getSPS(), slice.getPPS());
    if (pColPic && !isRefScaled)
    {
      const PreCalcValues& pcv = *cs.pcv;
      bool c0Avail;
      bool c1Avail;
      bool boundaryCond;
      const SubPic& curSubPic = pu.cs->slice->getPPS()->getSubPicFromPos(pu.lumaPos());
      int lumaScaleX = getChannelTypeScaleX( channelType, pu.chromaFormat );
      int lumaScaleY = getChannelTypeScaleY( channelType, pu.chromaFormat );
      Position posRB = pu.blocks[compId].bottomRight().offset(-1, -1);
      Position posCenter = pu.blocks[compId].center();
      Position posC0;
      Position posC1;

      int offsetX0 = 0, offsetX1 = 0, offsetX2 = 0, offsetX3 = pu.blocks[compId].width >> 1;
      int offsetY0 = 0, offsetY1 = 0, offsetY2 = 0, offsetY3 = pu.blocks[compId].height >> 1;

      const int numNACandidate[5] = { 2, 2, 2, 2, 2 };
      const int idxMap[5][2] = { { 0, 1 },{ 0, 2 },{ 0, 2 },{ 0, 2 },{ 0, 2 } };

      for (int iDistanceIndex = 0; iDistanceIndex < 5 && numCand < maxCands; iDistanceIndex++)
      {
        const int iNADistanceHor = pu.blocks[compId].width  * iDistanceIndex;
        const int iNADistanceVer = pu.blocks[compId].height * iDistanceIndex;

        for (int naspIdx = 0; naspIdx < numNACandidate[iDistanceIndex] && numCand < maxCands; naspIdx++)
        {
          switch (idxMap[iDistanceIndex][naspIdx])
          {
          case 0: offsetX0 = offsetX2 = 2 + iNADistanceHor; offsetY0 = offsetY2 = 2 + iNADistanceVer; offsetX1 = iNADistanceHor; offsetY1 = iNADistanceVer; break;
          case 1: offsetX0 = 2; offsetY0 = 0; offsetX1 = 0; offsetY1 = 2; break;
          case 2: offsetX0 = offsetX2; offsetY0 = 2 - offsetY3; offsetX1 = 2 - offsetX3; offsetY1 = offsetY2; break;
          default: THROW("error!"); break;
          }

          c0Avail = false;
          if (curSubPic.getTreatedAsPicFlag())
          {
            boundaryCond = ((posRB.x + offsetX0) <= (curSubPic.getSubPicRight() >> lumaScaleX)) && ((posRB.y + offsetY0) <= (curSubPic.getSubPicBottom() >> lumaScaleY));
          }
          else
          {
            boundaryCond = ((posRB.x + offsetX0) < (pcv.lumaWidth >> lumaScaleX)) && ((posRB.y + offsetY0) < (pcv.lumaHeight >> lumaScaleY));
          }
          if (boundaryCond)
          {
            posC0 = posRB.offset(offsetX0, offsetY0);
            c0Avail = true;
          }

          if (idxMap[iDistanceIndex][naspIdx] == 0)
          {
            c1Avail = false;
            if (curSubPic.getTreatedAsPicFlag())
            {
              boundaryCond = ((posCenter.x + offsetX1) <= (curSubPic.getSubPicRight() >> lumaScaleX) && (posCenter.y + offsetY1) <= (curSubPic.getSubPicBottom() >> lumaScaleY));
            }
            else
            {
              boundaryCond = ((posCenter.x + offsetX1) < (pcv.lumaWidth >> lumaScaleX)) && ((posCenter.y + offsetY1) < (pcv.lumaHeight >> lumaScaleY));
            }
            if (boundaryCond)
            {
              posC1 = posCenter.offset(offsetX1, offsetY1);
              c1Avail = true;
            }
          }
          else
          {
            c1Avail = false;
            if (curSubPic.getTreatedAsPicFlag())
            {
              boundaryCond = ((posRB.x + offsetX1) <= (curSubPic.getSubPicRight() >> lumaScaleX) && (posRB.y + offsetY1) <= (curSubPic.getSubPicBottom() >> lumaScaleY));
            }
            else
            {
              boundaryCond = ((posRB.x + offsetX1) < (pcv.lumaWidth >> lumaScaleX)) && ((posRB.y + offsetY1) < (pcv.lumaHeight >> lumaScaleY));
            }
            if (boundaryCond)
            {
              posC1 = posRB.offset(offsetX1, offsetY1);
              c1Avail = true;
            }
          }

          if (c0Avail || c1Avail)
          {
            int modelIdx = c0Avail? pColPic->cs->getEipIdxInfo(posC0)
                            : pColPic->cs->getEipIdxInfo(posC1);
            if (modelIdx > 0)
            {
              const EipModelCandidate currEipModel = pColPic->cs->m_eipModelLUT[modelIdx-1];
              tryToAddOneModel(currEipModel);
            }
          }
        }
      }
    }
  }

  // Non-adjacent candidates round 1
  int offsetX = 0;  int offsetY = 0;
  int offsetX0 = 0; int offsetX1 = 0; int offsetX2 = pu.blocks[compId].width >> 1;
  int offsetY0 = 0; int offsetY1 = 0; int offsetY2 = pu.blocks[compId].height >> 1;

  const int horNAInterval = std::max((int)(pu.blocks[compId].width * 2) >> 1, 4);
  const int verNAInterval = std::max((int)(pu.blocks[compId].height * 2) >> 1, 4);
  const int numNACandidate[7] = { 5, 9, 9, 9, 9, 9, 9 };
  const int idxMap[7][9] = {
    { 0, 1, 2, 3, 4 },
    { 0, 1, 2, 3, 4, 5, 6, 7, 8 },
    { 0, 1, 2, 3, 4, 5, 6, 7, 8 },
    { 0, 1, 2, 3, 4, 5, 6, 7, 8 },
    { 0, 1, 2, 3, 4, 5, 6, 7, 8 },
    { 0, 1, 2, 3, 4, 5, 6, 7, 8 },
    { 0, 1, 2, 3, 4, 5, 6, 7, 8 }
  };

  for (int iDistanceIndex = 0; iDistanceIndex < 7 && numCand < maxCands; iDistanceIndex++)
  {
    const int iNADistanceHor = horNAInterval * (iDistanceIndex + 1);
    const int iNADistanceVer = verNAInterval * (iDistanceIndex + 1);

    for (int naspIdx = 0; naspIdx < numNACandidate[iDistanceIndex] && numCand < maxCands; naspIdx++)
    {
      switch (idxMap[iDistanceIndex][naspIdx])
      {
      case 0: offsetX = offsetX0 = -iNADistanceHor - 1;                  offsetY = offsetY0 = verNAInterval + iNADistanceVer - 1;  break;
      case 1: offsetX = offsetX1 = horNAInterval + iNADistanceHor - 1;  offsetY = offsetY1 = -iNADistanceVer - 1;                  break;
      case 2: offsetX = offsetX2;       offsetY = offsetY1;       break;
      case 3: offsetX = offsetX0;       offsetY = offsetY2;       break;
      case 4: offsetX = offsetX0;       offsetY = offsetY1;       break;
      case 5: offsetX = -1;             offsetY = offsetY0;       break;
      case 6: offsetX = offsetX1;       offsetY = -1;             break;
      case 7: offsetX = offsetX0 >> 1;  offsetY = offsetY0;       break;
      case 8: offsetX = offsetX1;       offsetY = offsetY1 >> 1;  break;
      default: THROW("error!"); break;
      }

      getEipModel(topLeft.offset(offsetX, offsetY));
    }
  }

  // Non-adjacent candidates round 2
  const int numNACandidate2[7] = { 4, 4, 4, 4, 4, 4, 4 };
  const int idxMap2[7][5]        = { { 0, 1, 2, 3 }, { 0, 1, 2, 3 }, { 0, 1, 2, 3 }, { 0, 1, 2, 3 },
                                     { 0, 1, 2, 3 }, { 0, 1, 2, 3 }, { 0, 1, 2, 3 } };

  for (int iDistanceIndex = 0; iDistanceIndex < 7 && numCand < maxCands; iDistanceIndex++)
  {
    const int horNADistance = horNAInterval * (iDistanceIndex + 1);
    const int verNADistance = verNAInterval * (iDistanceIndex + 1);

    for (int naspIdx = 0; naspIdx < numNACandidate2[iDistanceIndex] && numCand < maxCands; naspIdx++)
    {
      switch (idxMap2[iDistanceIndex][naspIdx])
      {
      case 0: offsetX = offsetX0 = -horNADistance - 1;          offsetY = offsetY2 + ((verNAInterval + verNADistance - 1 - offsetY2) >> 1); break;
      case 1: offsetX = offsetX2 + ((horNAInterval + horNADistance - 1 - offsetX2) >> 1); offsetY = offsetY0 = -verNADistance - 1; break;
      case 2: offsetX = offsetX0;                                offsetY = offsetY0 + ((offsetY2 - offsetY0) >> 1); break;
      case 3: offsetX = offsetX0 + ((offsetX2 - offsetX0) >> 1); offsetY = offsetY0; break;
      default: THROW("error!"); break;
      }

      getEipModel(topLeft.offset(offsetX, offsetY));
    }
  }

  // Shifted temporal eip models
  if (!slice.isIntra() && compId == COMPONENT_Y)
  {
    const Picture* const pColPic = slice.getRefPic(RefPicList(slice.isInterB() ? 1 - slice.getColFromL0Flag() : 0), slice.getColRefIdx());
    bool isRefScaled = pColPic->isRefScaled(slice.getSPS(), slice.getPPS());
    if (pColPic && !isRefScaled)
    {
      const PreCalcValues& pcv = *cs.pcv;

      bool c0Avail;
      bool c1Avail;
      bool boundaryCond;
      const SubPic& curSubPic = pu.cs->slice->getPPS()->getSubPicFromPos(pu.lumaPos());
      int lumaScaleX = getChannelTypeScaleX( channelType, pu.chromaFormat );
      int lumaScaleY = getChannelTypeScaleY( channelType, pu.chromaFormat );
      Position posRB = pu.blocks[compId].bottomRight().offset(-1, -1);
      Position posCenter = pu.blocks[compId].center();

      Position posC0;
      Position posC1;

      int offsetX0 = 0, offsetX1 = 0, offsetX2 = 0, offsetX3 = pu.blocks[compId].width >> 1;
      int offsetY0 = 0, offsetY1 = 0, offsetY2 = 0, offsetY3 = pu.blocks[compId].height >> 1;

      const int numNACandidate[5] = { 2, 2, 2, 2, 2 };
      const int idxMap[5][2] = { { 0, 1 },{ 0, 2 },{ 0, 2 },{ 0, 2 },{ 0, 2 } };

      const unsigned plevel = pu.cs->sps->getLog2ParallelMergeLevelMinus2() + 2;

      MotionInfo miNeigh;
      bool foundNeighMV = false;
      bool useL0;
      const int colPOC     = pColPic->getPOC();

      for (int posIdx = 0; posIdx < 5 && foundNeighMV == false; posIdx++)
      {
        const PredictionUnit *puRef = cs.getPURestricted(posCand[posIdx], pu, pu.chType);
        bool isAvailableNeigh = puRef &&
                                PU::isDiffMER(pu.lumaPos(), posCand[posIdx], plevel) &&
                                pu.cu != puRef->cu &&
                                CU::isInter(*puRef->cu);

        if (isAvailableNeigh)
        {
          miNeigh = puRef->getMotionInfo(posCand[posIdx]);
          for (int i = 0; i < 2 && foundNeighMV == false; i++)
          {
            int refIdx = miNeigh.refIdx[i];
            if (refIdx != -1)
            {
              const int currRefPOC = slice.getRefPic(RefPicList(i), refIdx)->getPOC();
              if (currRefPOC == colPOC)
              {
                foundNeighMV = true;
                useL0 = i == 0 ? 1 : 0;
              }
            }
          }
        }
      }

      Mv   shiftMv;
      if (foundNeighMV)
      {
        shiftMv = useL0 ? miNeigh.mv[0] : miNeigh.mv[1];
        shiftMv.changePrecision(MvPrecision::INTERNAL, MvPrecision::ONE);
        shiftMv.hor = shiftMv.hor >> lumaScaleX;
        shiftMv.ver = shiftMv.ver >> lumaScaleY;
      }
      else
      {
        shiftMv.set(0,0);
      }

      for (int iDistanceIndex = 0; iDistanceIndex < 5 && numCand < maxCands; iDistanceIndex++)
      {
        const int iNADistanceHor = pu.blocks[compId].width  * iDistanceIndex;
        const int iNADistanceVer = pu.blocks[compId].height * iDistanceIndex;

        for (int naspIdx = 0; naspIdx < numNACandidate[iDistanceIndex] && numCand < maxCands; naspIdx++)
        {
          switch (idxMap[iDistanceIndex][naspIdx])
          {
          case 0: offsetX0 = offsetX2 = 2 + iNADistanceHor; offsetY0 = offsetY2 = 2 + iNADistanceVer; offsetX1 = iNADistanceHor; offsetY1 = iNADistanceVer; break;
          case 1: offsetX0 = 2; offsetY0 = 0; offsetX1 = 0; offsetY1 = 2; break;
          case 2: offsetX0 = offsetX2; offsetY0 = 2 - offsetY3; offsetX1 = 2 - offsetX3; offsetY1 = offsetY2; break;
          default: THROW("error!"); break;
          }

          c0Avail = false;
          if (curSubPic.getTreatedAsPicFlag())
          {
            boundaryCond = ((posRB.x + shiftMv.hor + offsetX0) <= (curSubPic.getSubPicRight() >> lumaScaleX)) && ((posRB.y + shiftMv.ver + offsetY0) <= (curSubPic.getSubPicBottom() >> lumaScaleY));
          }
          else
          {
            boundaryCond = ((posRB.x + shiftMv.hor + offsetX0) < (pcv.lumaWidth >> lumaScaleX)) && ((posRB.y + shiftMv.ver + offsetY0) < (pcv.lumaHeight >> lumaScaleY));
          }
          if (boundaryCond)
          {
            posC0 = posRB.offset(shiftMv.hor + offsetX0, shiftMv.ver + offsetY0);
            c0Avail = true;
          }

          if (idxMap[iDistanceIndex][naspIdx] == 0)
          {
            c1Avail = false;
            if (curSubPic.getTreatedAsPicFlag())
            {
              boundaryCond = ((posCenter.x + shiftMv.hor + offsetX1) <= (curSubPic.getSubPicRight() >> lumaScaleX) && (posCenter.y + shiftMv.ver + offsetY1) <= (curSubPic.getSubPicBottom() >> lumaScaleY));
            }
            else
            {
              boundaryCond = ((posCenter.x + shiftMv.hor + offsetX1) < (pcv.lumaWidth >> lumaScaleX)) && ((posCenter.y + shiftMv.ver + offsetY1) < (pcv.lumaHeight >> lumaScaleY));
            }
            if (boundaryCond)
            {
              posC1 = posCenter.offset(shiftMv.hor + offsetX1, shiftMv.ver + offsetY1);
              c1Avail = true;
            }
          }
          else
          {
            c1Avail = false;
            if (curSubPic.getTreatedAsPicFlag())
            {
              boundaryCond = ((posRB.x + shiftMv.hor + offsetX1) <= (curSubPic.getSubPicRight() >> lumaScaleX) && (posRB.y + shiftMv.ver + offsetY1) <= (curSubPic.getSubPicBottom() >> lumaScaleY));
            }
            else
            {
              boundaryCond = ((posRB.x + shiftMv.hor + offsetX1) < (pcv.lumaWidth >> lumaScaleX)) && ((posRB.y + shiftMv.ver + offsetY1) < (pcv.lumaHeight >> lumaScaleY));
            }
            if (boundaryCond)
            {
              posC1 = posRB.offset(shiftMv.hor + offsetX1, shiftMv.ver + offsetY1);
              c1Avail = true;
            }
          }
          if (c0Avail || c1Avail)
          {
            int modelIdx = c0Avail? pColPic->cs->getEipIdxInfo(posC0)
                            : pColPic->cs->getEipIdxInfo(posC1);
            if (modelIdx > 0)
            {
              const EipModelCandidate currEipModel = pColPic->cs->m_eipModelLUT[modelIdx-1];
              tryToAddOneModel(currEipModel);
            }
          }
        }
      }
    }
  }

#if GDR_ENABLED
  auto tryHistEip = [&](const static_vector<EipModelCandidate, MAX_NUM_HEIP_CANDS>& lut)-> void
#else
  auto tryHistEip = [&](const LutEIP& eipLut)-> void
#endif
  {
#if GDR_ENABLED
    for (int idx = 0; idx < lut.size() && numCand < maxCands; idx++)
    {
      EipModelCandidate cand;
      pu.cs->getOneModelFromEipLut(lut, cand, idx);
#else
    for (int idx = 0; idx < eipLut.lutEip.size() && numCand < maxCands; idx++)
    {
      EipModelCandidate cand;
      pu.cs->getOneModelFromEipLut(eipLut.lutEip, cand, idx);
#endif
      bool duplication = false;
      for (int j = 0; j < candList.size(); j++)
      {
        if (cand.isTheSameParams(candList[j]))
        {
          duplication = true;
          break;
        }
      }
      if (!duplication)
      {
        candList.push_back(cand);
        numCand++;
      }
      if(numCand >= maxCands)
      {
        return;
      }
    }
  };

#if GDR_ENABLED
  if (pu.cs->sps->getGDREnabledFlag() && pu.cs->isClean(pu.Y().topRight(), ChannelType::LUMA))
  {
    tryHistEip(pu.cs->eipLut.lutEip1);
  }
  else
  {
    tryHistEip(pu.cs->eipLut.lutEip0);
  }
#else
  tryHistEip(pu.cs->eipLut.lutEip);
#endif
}

void IntraPrediction::reorderEipCands(const PredictionUnit& pu, static_vector<EipModelCandidate, MAX_MERGE_EIP>& candList, const ComponentID compId)
{
  if (candList.size() <= 1)
  {
    return;
  }

  CHECK(candList.size() > MAX_MERGE_EIP, "candlist size is error.");
  const int refSizeY = m_cccmBlkArea.y;
  const int refSizeX = m_cccmBlkArea.x;
  const int stride = m_cccmBlkArea.width;
  const int blockHeight = pu.blocks[compId].height;
  const int blockWidth = pu.blocks[compId].width;
  const int topOffset = stride * (refSizeY - EIP_TPL_SIZE) + refSizeX;
  const int leftOffset = stride * refSizeY + refSizeX - EIP_TPL_SIZE;
  PelBuf recoTop(m_eipBuffer + topOffset, stride, blockWidth, EIP_TPL_SIZE);
  PelBuf recoLeft(m_eipBuffer + leftOffset, stride, EIP_TPL_SIZE, blockHeight);
  PelBuf predTop(m_eipPredTpl[0], blockWidth, EIP_TPL_SIZE);
  PelBuf predLeft(m_eipPredTpl[1], EIP_TPL_SIZE, blockHeight);

  DistParam cDistParam;
  cDistParam.applyWeight = false;
  Distortion uiCost;
  static_vector<Distortion, MAX_MERGE_EIP> candCostList;
  static_vector<EipModelCandidate, MAX_MERGE_EIP> tmpCandList;
  Pel inputs[EIP_FILTER_TAP];
  const ChannelType chType = toChannelType(compId);
  ClpRng clipRng = pu.cu->slice->clpRngs().comp[compId];
  clipRng.min = std::max( clipRng.min, m_eipClipMin);
  clipRng.max = std::min( clipRng.max, m_eipClipMax);
  constexpr bool useSatd = false;

  for(auto model: candList)
  {
    CccmModel cand(EIP_FILTER_TAP, pu.cu->slice->getSPS()->getBitDepth(toChannelType(compId)));
    memcpy(cand.params.data(), model.params, sizeof(model.params));
    CccmModel cand1(EIP_FILTER_TAP, pu.cu->slice->getSPS()->getBitDepth(toChannelType(compId)));
    Pel thrd = model.eipMmThrd;
    memcpy(cand1.params.data(), model.params1, sizeof(model.params1));
    uiCost = 0;
    for (int h = 0; h < EIP_TPL_SIZE; h++)
    {
      for (int w = 0; w < blockWidth; w++)
      {
        setInputsVec(inputs, recoTop, w, h, model.filterShape);
        if (model.bMm && getEipInputsAvg(inputs, model.filterShape) > thrd)
        {
          predTop.at(w, h) = ClipPel(cand1.convolve(inputs), clipRng);
        }
        else
        {
          predTop.at(w, h) = ClipPel(cand.convolve(inputs), clipRng);
        }
      }
    }
    m_eipSadCost->setDistParam(cDistParam, predTop, recoTop, pu.cs->sps->getBitDepth(chType), compId, useSatd);
    uiCost += cDistParam.distFunc(cDistParam);

    for (int h = 0; h < blockHeight; h++)
    {
      for (int w = 0; w < EIP_TPL_SIZE; w++)
      {
        setInputsVec(inputs, recoLeft, w, h, model.filterShape);
        if (model.bMm && getEipInputsAvg(inputs, model.filterShape) > thrd)
        {
          predLeft.at(w, h) = ClipPel(cand1.convolve(inputs), clipRng);
        }
        else
        {
          predLeft.at(w, h) = ClipPel(cand.convolve(inputs), clipRng);
        }
      }
    }
    m_eipSadCost->setDistParam(cDistParam, predLeft, recoLeft, pu.cs->sps->getBitDepth(chType), compId, useSatd);
    uiCost += cDistParam.distFunc(cDistParam);

    updateCandList(model, uiCost, tmpCandList, candCostList, NUM_EIP_MERGE_SIGNAL);
  }
  candList.clear();
  for(auto model: tmpCandList)
  {
    candList.push_back(model);
  }
}
#endif

#if JVET_AH0136_CHROMA_REORDERING
void IntraPrediction::deriveNonCcpChromaModes(const CPelBuf &recoBufY, const CPelBuf &recoBufCb, const CPelBuf &recoBufCr, const CompArea &areaY, const CompArea &areaCb, const CompArea &areaCr, CodingUnit &cu, PredictionUnit &pu, InterPrediction *pcInterPred)
{
  if (!CS::isDualITree(*pu.cs) || !pu.cs->sps->getUseChromaReordering() || !pu.cs->slice->isIntra())
  {
    return;
  }

  // save original info
  int intraDir = pu.intraDir[ChannelType::CHROMA];

  // construct collocated luma area
  UnitArea area(ChromaFormat::_420, areaY);
  CodingUnit lumaCU(area);
  PredictionUnit lumaPU(area);
  lumaPU.cu = &lumaCU;
  lumaCU.firstPU = &lumaPU;
  lumaCU.cs = cu.cs;
  lumaPU.cs = pu.cs;
  lumaCU.slice = cu.slice;

  // build input list
  static_vector<uint8_t, NUM_CHROMA_LIST_MODE> uiModeList;
  static_vector<Distortion, NUM_CHROMA_LIST_MODE> uiCostList;
  uint8_t chromaList[NUM_CHROMA_LIST_MODE];
  int existNum = 0;
  bool hasDBV = false;

  buildChromaModeList(areaCb, cu, pu, chromaList, existNum, hasDBV);

  // prepare luma pred indfo
  int width = areaY.width;
  int height = areaY.height;
  const UnitArea localUnitAreaLuma(ChromaFormat::_420, Area(0, 0, width, height));
  PelBuf predY = m_tempBuffer[0].getBuf(localUnitAreaLuma.Y());
  DistParam cDistParamSatd;
  m_timdSatdCost->setDistParam(cDistParamSatd, recoBufY, predY, pu.cs->sps->getBitDepth(ChannelType::LUMA), COMPONENT_Y, true);
  cDistParamSatd.applyWeight = false;
  cDistParamSatd.useMR = false;

  // prepare chroma pred info
  int line = NUM_CHROMA_TM_LINES_IN_REORDERING;
  const UnitArea localUnitAreaChroma(ChromaFormat::_420, Area(0, 0, width + line * 2, height + line * 2));
  PelBuf predCb = m_tempBuffer[0].getBuf(localUnitAreaChroma.Cb());
  PelBuf predCr = m_tempBuffer[0].getBuf(localUnitAreaChroma.Cr());
  int iRefX = 0;
  int iRefY = 0;
  uint32_t uiRefWidth = 0;
  uint32_t uiRefHeight = 0;
  TemplateType eTplType = CU::deriveTimdRefType(areaCb.x, areaCb.y, areaCb.width, areaCb.height, line, line, iRefX, iRefY, uiRefWidth, uiRefHeight);
  const Pel* piCb = recoBufCb.buf;
  int  iCbStride = (int)recoBufCb.stride;
  piCb += (iRefY - areaCb.y) * iCbStride + (iRefX - areaCb.x);
  const Pel* piCr = recoBufCr.buf;
  int  iCrStride = (int)recoBufCr.stride;
  piCr += (iRefY - areaCr.y) * iCrStride + (iRefX - areaCr.x);
  const int channelBitDepth = pu.cu->cs->sps->getBitDepth(toChannelType(COMPONENT_Cb));
  DistParam distParamSatd[2][2];   // above, left
  distParamSatd[0][0].applyWeight = false;
  distParamSatd[0][0].useMR = false;
  distParamSatd[0][1].applyWeight = false;
  distParamSatd[0][1].useMR = false;
  distParamSatd[1][0].applyWeight = false;
  distParamSatd[1][0].useMR = false;
  distParamSatd[1][1].applyWeight = false;
  distParamSatd[1][1].useMR = false;
  if (eTplType == TemplateType::LEFT_ABOVE_NEIGHBOR)
  {
    m_timdSatdCost->setTimdDistParam(distParamSatd[0][0], piCb + line, predCb.buf + line, iCbStride, predCb.stride, channelBitDepth, COMPONENT_Cb, areaCb.width, line, 0, 1, false);
    m_timdSatdCost->setTimdDistParam(distParamSatd[0][1], piCb + line * iCbStride, predCb.buf + line * predCb.stride, iCbStride, predCb.stride, channelBitDepth, COMPONENT_Cb, line, areaCb.height, 0, 1, false);
    m_timdSatdCost->setTimdDistParam(distParamSatd[1][0], piCr + line, predCr.buf + line, iCrStride, predCr.stride, channelBitDepth, COMPONENT_Cr, areaCr.width, line, 0, 1, false);
    m_timdSatdCost->setTimdDistParam(distParamSatd[1][1], piCr + line * iCrStride, predCr.buf + line * predCr.stride, iCrStride, predCr.stride, channelBitDepth, COMPONENT_Cr, line, areaCr.height, 0, 1, false);
  }
  else if (eTplType == TemplateType::LEFT_NEIGHBOR)
  {
    m_timdSatdCost->setTimdDistParam(distParamSatd[0][1], piCb, predCb.buf, iCbStride, predCb.stride, channelBitDepth, COMPONENT_Cb, line, areaCb.height, 0, 1, false);
    m_timdSatdCost->setTimdDistParam(distParamSatd[1][1], piCr, predCr.buf, iCrStride, predCr.stride, channelBitDepth, COMPONENT_Cr, line, areaCr.height, 0, 1, false);
  }
  else if (eTplType == TemplateType::ABOVE_NEIGHBOR)
  {
    m_timdSatdCost->setTimdDistParam(distParamSatd[0][0], piCb, predCb.buf, iCbStride, predCb.stride, channelBitDepth, COMPONENT_Cb, areaCb.width, line, 0, 1, false);
    m_timdSatdCost->setTimdDistParam(distParamSatd[1][0], piCr, predCr.buf, iCrStride, predCr.stride, channelBitDepth, COMPONENT_Cr, areaCr.width, line, 0, 1, false);
  }

  // early termination based on the first two costs
  Distortion costPre[2] = { 0 };
  int modePre[2] = { PLANAR_IDX };
  int logW = floorLog2(areaCb.width);
  int logH = floorLog2(areaCb.height);
  int logN = floorLog2(NUM_CHROMA_TM_LINES_IN_REORDERING);

  for (int i = 0; i < 2; i++)
  {
    int x = i;

    Distortion cost = 0;
    Distortion costL = 0;
    Distortion costCbA = 0;
    Distortion costCbL = 0;
    Distortion costCrA = 0;
    Distortion costCrL = 0;

    // pred co-located luma area
    predCoLuma(areaY, recoBufY, lumaPU, chromaList[x], predY, cu, pcInterPred);

    costL += cDistParamSatd.distFunc(cDistParamSatd);

    pu.intraDir[ChannelType::CHROMA] = chromaList[x];

    if (eTplType != TemplateType::NO_NEIGHBOR)
    {
      // pred chroma TM
      predChromaTM(areaCb, areaCr, pu, chromaList[x], predCb, predCr, eTplType, pcInterPred);

      if (eTplType == TemplateType::LEFT_ABOVE_NEIGHBOR)
      {
        costCbA += distParamSatd[0][0].distFunc(distParamSatd[0][0]);
        costCbL += distParamSatd[0][1].distFunc(distParamSatd[0][1]);
        costCrA += distParamSatd[1][0].distFunc(distParamSatd[1][0]);
        costCrL += distParamSatd[1][1].distFunc(distParamSatd[1][1]);

        cost = 8 * costL + ((costCbA + costCrA) << (logH + 2 - logN)) + ((costCbL + costCrL) << (logW + 2 - logN));
      }
      else if (eTplType == TemplateType::LEFT_NEIGHBOR)
      {
        costCbL += distParamSatd[0][1].distFunc(distParamSatd[0][1]);
        costCrL += distParamSatd[1][1].distFunc(distParamSatd[1][1]);
        cost = 8 * costL + ((costCbL + costCrL) << (logW + 2 - logN));
      }
      else if (eTplType == TemplateType::ABOVE_NEIGHBOR)
      {
        costCbA += distParamSatd[0][0].distFunc(distParamSatd[0][0]);
        costCrA += distParamSatd[1][0].distFunc(distParamSatd[1][0]);
        cost = 8 * costL + ((costCbA + costCrA) << (logH + 2 - logN));
      }
      else
      {
        CHECK(true, "wrong case");
      }
    }
    else
    {
      cost = costL;
    }

    pu.intraDir[ChannelType::CHROMA] = intraDir;

    costPre[i] = cost;
    modePre[i] = chromaList[x];
  }
  if (costPre[0] < costPre[1])
  {
    for (uint32_t i = 0; i < existNum; i++)
    {
      cu.chromaList[i] = chromaList[i];
    }

    return;
  }

  for (int x = 0; x < NUM_CHROMA_LIST_MODE; x++)
  {
    if (chromaList[x] > DM_CHROMA_IDX)
    {
      continue;
    }
    if (chromaList[x] == modePre[0] || chromaList[x] == modePre[1])
    {
      updateCandList(chromaList[x], chromaList[x] == modePre[0] ? costPre[0] : costPre[1], uiModeList, uiCostList, existNum);
      continue;
    }

    Distortion cost = 0;
    Distortion costL = 0;
    Distortion costCbA = 0;
    Distortion costCbL = 0;
    Distortion costCrA = 0;
    Distortion costCrL = 0;

    // pred co-located luma area
    predCoLuma(areaY, recoBufY, lumaPU, chromaList[x], predY, cu, pcInterPred);

    costL += cDistParamSatd.distFunc(cDistParamSatd);

    pu.intraDir[ChannelType::CHROMA] = chromaList[x];
    if (eTplType != TemplateType::NO_NEIGHBOR)
    {
      // pred chroma TM
      predChromaTM(areaCb, areaCr, pu, chromaList[x], predCb, predCr, eTplType, pcInterPred);

      if (eTplType == TemplateType::LEFT_ABOVE_NEIGHBOR)
      {
        costCbA += distParamSatd[0][0].distFunc(distParamSatd[0][0]);
        costCbL += distParamSatd[0][1].distFunc(distParamSatd[0][1]);

        costCrA += distParamSatd[1][0].distFunc(distParamSatd[1][0]);
        costCrL += distParamSatd[1][1].distFunc(distParamSatd[1][1]);
        cost = 8 * costL + ((costCbA + costCrA) << (logH + 2 - logN)) + ((costCbL + costCrL) << (logW + 2 - logN));
      }
      else if (eTplType == TemplateType::LEFT_NEIGHBOR)
      {
        costCbL += distParamSatd[0][1].distFunc(distParamSatd[0][1]);
        costCrL += distParamSatd[1][1].distFunc(distParamSatd[1][1]);
        cost = 8 * costL + ((costCbL + costCrL) << (logW + 2 - logN));
      }
      else if (eTplType == TemplateType::ABOVE_NEIGHBOR)
      {
        costCbA += distParamSatd[0][0].distFunc(distParamSatd[0][0]);
        costCrA += distParamSatd[1][0].distFunc(distParamSatd[1][0]);
        cost = 8 * costL + ((costCbA + costCrA) << (logH + 2 - logN));
      }
      else
      {
        CHECK(true, "wrong case");
      }
    }
    else
    {
      cost = costL;
    }

    pu.intraDir[ChannelType::CHROMA] = intraDir;
    updateCandList(chromaList[x], cost, uiModeList, uiCostList, existNum);
  }

  for (uint32_t i = 0; i < existNum; i++)
  {
    cu.chromaList[i] = uiModeList[i];
  }

  // reste chroma mode
  pu.intraDir[ChannelType::CHROMA] = intraDir;
}

void IntraPrediction::buildChromaModeList(const CompArea &area, CodingUnit &cu, PredictionUnit &pu, uint8_t chromaList[NUM_CHROMA_LIST_MODE], int &existNum, bool &hasDBV)
{
  // initialization
  for (int i = 0; i < NUM_CHROMA_LIST_MODE; i++)
  {
    chromaList[i] = 255;
  }

  // get the orginal chroma mode list
  int dmMode = PU::getCoLocatedIntraLumaMode(pu);
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  if (dmMode == PNN_IDX)
  {
    dmMode = PU::getCoLocatedIdxRepresentationPnn(pu);
  }
#endif
  int startNum = 0;
#if DIMD
  if (cu.slice->getSPS()->getUseDimd())
  {
    int dimdMode = cu.dimdChromaMode;
    if (cu.dimdChromaMode == dmMode || cu.dimdChromaMode == HOR_IDX || cu.dimdChromaMode == VER_IDX)
    {
      int i = 1;
      for (; i < 5; i++)
      {
        if (cu.dimdChromaModes[i] == dmMode || cu.dimdChromaModes[i] == HOR_IDX || cu.dimdChromaModes[i] == VER_IDX)
        {
          continue;
        }
        break;
      }
      dimdMode = (i == 5) ? DC_IDX : cu.dimdChromaModes[i];
    }
    chromaList[0] = dmMode;
    chromaList[1] = dimdMode;
    chromaList[2] = PLANAR_IDX;
    chromaList[3] = DC_IDX;
    chromaList[4] = HOR_IDX;
    chromaList[5] = VER_IDX;
    existNum = 6;
    startNum = 2;
  }
  else
#endif
  {
    chromaList[0] = dmMode;
    chromaList[1] = PLANAR_IDX;
    chromaList[2] = DC_IDX;
    chromaList[3] = HOR_IDX;
    chromaList[4] = VER_IDX;
    existNum = 5;
    startNum = 1;
  }
  bool hasMode[NUM_LUMA_MODE] = { false };
  for (int i = startNum; i < existNum; i++)
  {
    if (chromaList[i] == dmMode)
    {
      chromaList[i] = VDIA_IDX;
    }
  }
  for (int i = 0; i < existNum; i++)
  {
    hasMode[chromaList[i]] = true;
  }

  int addNum = 0;
  // get co-located luma modes
  CompArea lumaArea = CompArea(COMPONENT_Y, pu.chromaFormat, pu.Cb().lumaPos(), recalcSize(pu.chromaFormat, ChannelType::CHROMA, ChannelType::LUMA, pu.Cb().size()));
  lumaArea = clipArea(lumaArea, pu.cs->picture->block(COMPONENT_Y));

  Position posList[5] = { lumaArea.center(), lumaArea.topLeft(), lumaArea.topRight(), lumaArea.bottomLeft(), lumaArea.bottomRight() };
  for (int n = 0; n < 5; n++)
  {
    const PredictionUnit *lumaPU = 
#if JVET_AI0136_ADAPTIVE_DUAL_TREE
                                   CS::isDualITree(*pu.cs)  || (pu.cu->isSST && pu.cu->separateTree) ?
                                   pu.cs->getLumaPU(posList[n], ChannelType::LUMA) :
#endif
                                   pu.cs->picture->cs->getPU(posList[n], ChannelType::LUMA);
    int mode = PU::getIntraDirLuma(*lumaPU
#if SGPM
                                  , 0
#endif
#if TIMD || TMRL
                                  , false
#endif
                                  , true);
    if (hasMode[mode] == false)
    {
      chromaList[6 + addNum] = mode;
      hasMode[mode] = true;
      addNum++;
    }
  }

  // get neighboring modes
  const Position posCand[5] =
  {
    pu.chromaPos().offset(-1, area.height - 1),
    pu.chromaPos().offset(area.width - 1, -1),
    pu.chromaPos().offset(-1, area.height),
    pu.chromaPos().offset(area.width, -1),
    pu.chromaPos().offset(-1, -1)
  };

  for (const Position &posLT : posCand)
  {
    const PredictionUnit* puRef = PU::getPUFromPos(pu, ChannelType::CHROMA, posLT);
    if (puRef != nullptr && CU::isIntra(*puRef->cu)
        && !PU::isLMCMode(puRef->intraDir[ChannelType::CHROMA])
#if JVET_AI0136_ADAPTIVE_DUAL_TREE
        && (puRef->intraDir[ChannelType::CHROMA]!=DM_CHROMA_IDX   || puRef->cu->slice->isIntra())
        && (puRef->intraDir[ChannelType::CHROMA]!=DIMD_CHROMA_IDX || puRef->cu->slice->isIntra())
#else
        && puRef->cu->slice->isIntra()
#endif
    )
    {
      CHECK(puRef->intraDir[ChannelType::CHROMA] >= NUM_LUMA_MODE, "buildChromaList: puRef->intraDir[1] has to be strictly lower than NUM_LUMA_MODE=67");
      int mode;
      mode = puRef->intraDir[ChannelType::CHROMA];
      if (hasMode[mode] == false)
      {
        chromaList[6 + addNum] = mode;
        hasMode[mode] = true;
        addNum++;
      }
    }
  }

}

void IntraPrediction::predChromaTM(const CompArea &areaCb, const CompArea &areaCr, PredictionUnit &pu, uint8_t predMode, PelBuf predCb, PelBuf predCr, TemplateType eTplType, InterPrediction *pcInterPred)
{
  pu.intraDir[ChannelType::CHROMA] = predMode;
  int line = NUM_CHROMA_TM_LINES_IN_REORDERING;
  {
    m_topRefLength = (areaCb.width + line) << 1;
    m_leftRefLength = (areaCb.height + line) << 1;
    xFillTimdReferenceSamples(pu.cs->picture->getRecoBuf(areaCb), m_refBuffer[COMPONENT_Cb][PRED_BUF_UNFILTERED], areaCb, *pu.cu, line, line);
    initPredIntraParams(pu, areaCb, *(pu.cs->sps));
    predTimdIntraAng(COMPONENT_Cb, pu, predMode, predCb.buf, predCb.stride, areaCb.width + line, areaCb.height + line, eTplType, line, line);

    xFillTimdReferenceSamples(pu.cs->picture->getRecoBuf(areaCr), m_refBuffer[COMPONENT_Cr][PRED_BUF_UNFILTERED], areaCr, *pu.cu, line, line);
    initPredIntraParams(pu, areaCr, *(pu.cs->sps));
    predTimdIntraAng(COMPONENT_Cr, pu, predMode, predCr.buf, predCr.stride, areaCr.width + line, areaCr.height + line, eTplType, line, line);
  }
}
#endif

#if JVET_AK0118_BF_FOR_INTRA_PRED
bool IntraPrediction::checkBfLmcsApplication ( CodingStructure &cs, Reshape* reshape, ChannelType channelType )
{
  bool applyInverseLmcs = false;
  if( isLuma( channelType ) )
  {
    bool spsLmcsEnable = cs.sps->getUseLmcs();
    bool phLmcsEnable = cs.picHeader->getLmcsEnabledFlag();
    bool sliceLmcsEnable = reshape->getSliceReshaperInfo().getUseSliceReshaper();
    bool ctuLmcsEnable = cs.slice->getSliceType() == I_SLICE ? sliceLmcsEnable : reshape->getCTUFlag();
    applyInverseLmcs = spsLmcsEnable && phLmcsEnable && sliceLmcsEnable && ctuLmcsEnable;
  }
  return applyInverseLmcs;
}

bool IntraPrediction::checkBfApplication( int blkQp, int blkWidth, int blkHeight )
{
  bool applyBf = false;
  bool widthValid = false, heightValid = false;
  if( blkQp > 17 && blkWidth <= 128 && blkHeight <= 128 )
  {
    if( blkWidth == 4 || blkWidth == 8 || blkWidth == 16 || blkWidth == 32 || blkWidth == 64 || blkWidth == 128 )
    {
      widthValid = true;
    }
    if( blkHeight == 4 || blkHeight == 8 || blkHeight == 16 || blkHeight == 32 || blkHeight == 64 || blkHeight == 128 )
    {
      heightValid = true;
    }
    applyBf = widthValid && heightValid;
  }

  if( applyBf )
  {
    int totalSample = blkWidth * blkHeight;
    applyBf &= ( totalSample ) > 16 ? true : false;
    applyBf &= ( totalSample ) < 1024 ? true : false;

    int widthLog2 = floorLog2(blkWidth);
    int heightLog2 = floorLog2(blkHeight);

    applyBf &= ( blkWidth > blkHeight ) && ( widthLog2 - heightLog2 > 2 ) ? false : true;
    applyBf &= ( blkHeight > blkWidth ) && ( heightLog2 - widthLog2 > 2 ) ? false : true;
  }
  return applyBf;
}

bool IntraPrediction::checkBfModeApplication( int modeIdx )
{
  bool applyBf = true;

  if( (modeIdx >= 2 && modeIdx <= 3) || ( modeIdx >= 17 && modeIdx <= 19 ) || ( modeIdx >= 33 && modeIdx <= 35 ) || ( modeIdx >= 49 && modeIdx <= 51 ) || ( modeIdx >= 65 && modeIdx <= 66 ) )
  {
    applyBf = false;
  }
  return  applyBf;
}

void IntraPrediction::bilateralFilterPredDiamond5x5Clip(CodingStructure& cs, ChannelType channelType, PelBuf& predBuf, int blkWidth, int blkHeight, int blkQp, const ClpRng& clpRng, bool isIntraMode, CodingUnit& currCu )
{

  if( isChroma( channelType ) || !cs.sps->getUseIntraPredBf() )
  {
    return;
  }

  bool applyBfToPred = getApplyBfToPred(cs, blkWidth, blkHeight, channelType, blkQp, isIntraMode );
  if( !applyBfToPred )
  {
    return;
  }

  int uiWidth = blkWidth;
  int uiHeight = blkHeight;

  const int padSize = NUMBER_PADDED_SAMPLES;
  const int padSizeDou = padSize << 1;

  ptrdiff_t uiPredStride = predBuf.stride;
  Pel *piPred = predBuf.buf;

  const uint32_t uiWidthExt = uiWidth + padSizeDou;
  const uint32_t uiHeightExt = uiHeight + padSizeDou;

  int iWidthExtSIMD = uiWidthExt | 0x04;
  if( uiWidth < 8 )
  {
    iWidthExtSIMD = 8 + padSizeDou;
  }

  bool applyLmcs = checkBfLmcsApplication(cs, m_pcReshape, channelType);
  if( isLuma( channelType ) && applyLmcs )
  {
    //Do Inverse Mapping
    for(int y = 0; y < uiHeight; y++)
    {
      Pel* predTmp = piPred + y * uiPredStride;
      for(int x = 0; x < uiWidth; x++)
      {
        Pel curr = predTmp[x];
        predTmp[x] = m_pcReshape->getInvLUT()[curr];
      }
    }
  }

  //Define Filtering Params
  int madValue = 0;
  bool isLowMadValue = true;
  int lowMadTh = 10;
  int bfac = 1;
  const int bifRoundAdd = BIF_ROUND_ADD >> 1;
  const int bifRoundShift = BIF_ROUND_SHIFT - 1;
  const int bifQpOffset = 0;
  const int cutBitsNum = isLuma( channelType ) ? 3 : 2;
  const char* lutRowPtr = nullptr;
  if( isLuma( channelType ) )
  {
    lutRowPtr = m_pcBilateralFilter->getFilterLutParameters(piPred, uiPredStride, uiWidth, uiHeight, isIntraMode ? MODE_INTRA : MODE_INTER, blkQp + bifQpOffset, bfac, madValue );
  }
  else
  {
    CHECK( isChroma(channelType), "IntraPredBf Can Not Apply to Chroma");
  }
  isLowMadValue = madValue < lowMadTh ? true : false;

  if( !isLowMadValue )
  {
    if( isLuma( channelType ) && applyLmcs )
    {
      //Do Forward Mapping
      for(int y = 0; y < uiHeight; y++)
      {
        Pel* predTmp = piPred + y * uiPredStride;
        for(int x = 0; x < uiWidth; x++)
        {
          Pel curr = predTmp[x];
          predTmp[x] = m_pcReshape->getFwdLUT()[curr];
        }
      }
    }
    //Skip BF for Blocks with High MAD
    return;
  }

  //Reuse Loop-Filter Bf Buffer
  Pel* bfTempBlock = m_pcBilateralFilter->tempblock;
  Pel* bfTempBlockFiltered = m_pcBilateralFilter->tempblockFiltered;

  //Move block to temporary block
  for (int y = 0; y < uiHeight; y++)
  {
    Pel* predTmp = piPred + y * uiPredStride;
    Pel* bfTmp   = bfTempBlock + (y + padSize) * iWidthExtSIMD + padSize;
    memcpy(bfTmp, predTmp, sizeof(Pel) * uiWidth );
  }
  //Reset Ptr
  piPred = predBuf.buf;

  //Perform Mirrored Padding
  //Left and Right
  for( int y = 0; y < uiHeight; y++ )
  {
    int yPos = y + padSize;
    bfTempBlock[yPos * iWidthExtSIMD + 0] = bfTempBlock[yPos * iWidthExtSIMD + 3];
    bfTempBlock[yPos * iWidthExtSIMD + 1] = bfTempBlock[yPos * iWidthExtSIMD + 2];
    bfTempBlock[yPos * iWidthExtSIMD + uiWidthExt - 1 - 0] = bfTempBlock[yPos * iWidthExtSIMD + uiWidthExt - 1 - 3];
    bfTempBlock[yPos * iWidthExtSIMD + uiWidthExt - 1 - 1] = bfTempBlock[yPos * iWidthExtSIMD + uiWidthExt - 1 - 2];
  }
  //Top and Bottom
  int64_t copySize = sizeof(Pel) * iWidthExtSIMD;
  memcpy( bfTempBlock + 0 * iWidthExtSIMD, bfTempBlock + 3 * iWidthExtSIMD, copySize );
  memcpy( bfTempBlock + 1 * iWidthExtSIMD, bfTempBlock + 2 * iWidthExtSIMD, copySize );
  memcpy( bfTempBlock + (uiHeightExt - 1 - 0) * iWidthExtSIMD, bfTempBlock + (uiHeightExt - 1 - 3) * iWidthExtSIMD, copySize );
  memcpy( bfTempBlock + (uiHeightExt - 1 - 1) * iWidthExtSIMD, bfTempBlock + (uiHeightExt - 1 - 2) * iWidthExtSIMD, copySize );

  //Cover Positions that Padded
  if( isLuma( channelType ) )
  {
    const SPS             &sps = *cs.sps;
    const PreCalcValues   &pcv = *cs.pcv;
    const CompArea        &area = currCu.blocks[COMPONENT_Y];
    const ChannelType     chType = toChannelType(area.compID);

    const PelBuf recoBuf        = cs.picture->getRecoBuf(area);

    const int  tuWidth = area.width;
    const int  tuHeight = area.height;
    const int  predSize = tuWidth << 0;
    const int  predHSize = tuHeight << 0;

    const int scaleX = getChannelTypeScaleX( channelType, sps.getChromaFormatIdc() );
    const int scaleY = getChannelTypeScaleY( channelType, sps.getChromaFormatIdc() );

    const bool noShift = pcv.noChroma2x2 && area.width == 4; // don't shift on the lowest level (chroma not-split)
    const int  unitWidth = pcv.minCUWidth >> (noShift ? 0 : scaleX );
    const int  unitHeight = pcv.minCUHeight >> (noShift ? 0 : scaleY );

    const int  totalAboveUnits = ( predSize + ( unitWidth - 1 ) ) / unitWidth;
    const int  totalLeftUnits = ( predHSize + ( unitHeight - 1 ) ) / unitHeight;
    const int  totalUnits = totalAboveUnits + totalLeftUnits + 1; //+1 for top-left
    const int  numAboveUnits = std::max<int>( tuWidth / unitWidth, 1 );
    const int  numLeftUnits = std::max<int>( tuHeight / unitHeight, 1 );
//    const int  numAboveRightUnits = totalAboveUnits - numAboveUnits;
//    const int  numLeftBelowUnits = totalLeftUnits - numLeftUnits;

//    CHECK( numAboveUnits <= 0 || numLeftUnits <= 0 || numAboveRightUnits <= 0 || numLeftBelowUnits <= 0, "Size not supported" );

    CHECK( numAboveUnits <= 0 || numLeftUnits <= 0 , "Size not supported" );

    // ----- Step 1: analyze neighborhood -----
    const Position posLT = area;
//    const Position posRT = area.topRight();
//    const Position posLB = area.bottomLeft();

    bool neighborFlags[4 * MAX_NUM_PART_IDXS_IN_CTU_WIDTH + 1] = { false };
    int numIntraNeighbor = 0;

    neighborFlags[ totalLeftUnits ] = isAboveLeftAvailable( currCu, chType, posLT );
    numIntraNeighbor += neighborFlags[ totalLeftUnits ] ? 1 : 0;
    numIntraNeighbor += isAboveAvailable( currCu, chType, posLT, numAboveUnits, unitWidth, ( neighborFlags + totalLeftUnits + 1 ) );
//    numIntraNeighbor += isAboveRightAvailable( currCu, chType, posRT, numAboveRightUnits, unitWidth, ( neighborFlags + totalLeftUnits + 1 + numAboveUnits ) );
    numIntraNeighbor += isLeftAvailable( currCu, chType, posLT, numLeftUnits, unitHeight, ( neighborFlags + totalLeftUnits - 1 ) );
//    numIntraNeighbor += isBelowLeftAvailable( currCu, chType, posLB, numLeftBelowUnits, unitHeight, ( neighborFlags + totalLeftUnits - 1 - numLeftUnits ) );

    ptrdiff_t recoStride = recoBuf.stride;
    Pel* recoPtr   = recoBuf.buf;

    Pel *bfTmp, *recoTmp;

    if( numIntraNeighbor == 0 )
    {
      //None Avai
      //Do Nothing
    }
    else if( numIntraNeighbor == totalUnits )
    {
      //Fully Avai

      //Top-Left
      bfTmp = bfTempBlock + ( 0 ) * iWidthExtSIMD + 0;
      recoTmp = recoPtr + ( 0 - padSize ) * recoStride - padSize;
      bfTmp[0] = applyLmcs ? m_pcReshape->getInvLUT()[ recoTmp[0] ] : recoTmp[0];
      bfTmp[1] = applyLmcs ? m_pcReshape->getInvLUT()[ recoTmp[1] ] : recoTmp[1];

      bfTmp[iWidthExtSIMD + 0] = applyLmcs ? m_pcReshape->getInvLUT()[ recoTmp[recoStride + 0] ] : recoTmp[recoStride + 0];
      bfTmp[iWidthExtSIMD + 1] = applyLmcs ? m_pcReshape->getInvLUT()[ recoTmp[recoStride + 1] ] : recoTmp[recoStride + 1];
      //Left
      for( int hh = 0; hh < uiHeight; hh++)
      {
        bfTmp = bfTempBlock + ( padSize + hh ) * iWidthExtSIMD + 0;
        recoTmp = recoPtr + ( hh ) * recoStride - padSize;
        bfTmp[0] = applyLmcs ? m_pcReshape->getInvLUT()[ recoTmp[0] ] : recoTmp[0];
        bfTmp[1] = applyLmcs ? m_pcReshape->getInvLUT()[ recoTmp[1] ] : recoTmp[1];
      }
      //Top
      for(int ww = 0; ww < uiWidth; ww++)
      {
        bfTmp = bfTempBlock + ( 0 ) * iWidthExtSIMD + padSize + ww;
        recoTmp = recoPtr + ( 0 - padSize ) * recoStride - 0 + ww;
        bfTmp[0] = applyLmcs ? m_pcReshape->getInvLUT()[ recoTmp[0] ] : recoTmp[0];
        bfTmp[iWidthExtSIMD] = applyLmcs ? m_pcReshape->getInvLUT()[ recoTmp[recoStride] ] : recoTmp[recoStride];
      }
    }
    else
    {
      //Partialy Avai

      //Top-Left
      if( neighborFlags[ totalLeftUnits ] )
      {
        bfTmp = bfTempBlock + ( 0 ) * iWidthExtSIMD + 0;
        recoTmp = recoPtr + ( 0 - padSize ) * recoStride - padSize;
        bfTmp[0] = applyLmcs ? m_pcReshape->getInvLUT()[ recoTmp[0] ] : recoTmp[0];
        bfTmp[1] = applyLmcs ? m_pcReshape->getInvLUT()[ recoTmp[1] ] : recoTmp[1];

        bfTmp[iWidthExtSIMD + 0] = applyLmcs ? m_pcReshape->getInvLUT()[ recoTmp[recoStride + 0] ] : recoTmp[recoStride + 0];
        bfTmp[iWidthExtSIMD + 1] = applyLmcs ? m_pcReshape->getInvLUT()[ recoTmp[recoStride + 1] ] : recoTmp[recoStride + 1];
      }
      //Left
      int unitCheckedLeft = 0;
      for(int unitIdx = totalLeftUnits - 1; unitIdx > 0; unitIdx-- )
      {
        if( neighborFlags[unitIdx] )
        {
          for(int hh = 0; hh < unitHeight; hh++)
          {
            bfTmp = bfTempBlock + ( padSize + ( unitCheckedLeft ) * unitHeight + hh ) * iWidthExtSIMD + 0;
            recoTmp = recoPtr + ( ( unitCheckedLeft ) * unitHeight + hh ) * recoStride - padSize;
            bfTmp[0] = applyLmcs ? m_pcReshape->getInvLUT()[ recoTmp[0] ] : recoTmp[0];
            bfTmp[1] = applyLmcs ? m_pcReshape->getInvLUT()[ recoTmp[1] ] : recoTmp[1];
          }
        }
        unitCheckedLeft ++;
      }
      //Top
      int unitCheckedTop = 0;
      for(int unitIdx = totalLeftUnits + 1; unitIdx < totalUnits - 1; unitIdx++)
      {
        if( neighborFlags[unitIdx] )
        {
          for(int ww = 0; ww < unitWidth; ww++)
          {
            bfTmp = bfTempBlock + ( 0 ) * iWidthExtSIMD + padSize + ( unitCheckedTop ) * unitWidth + ww;
            recoTmp = recoPtr + ( 0 - padSize ) * recoStride + ( unitCheckedTop ) * unitWidth + ww;
            bfTmp[0            ] = applyLmcs ? m_pcReshape->getInvLUT()[ recoTmp[0         ] ] : recoTmp[0         ];
            bfTmp[iWidthExtSIMD] = applyLmcs ? m_pcReshape->getInvLUT()[ recoTmp[recoStride] ] : recoTmp[recoStride];
          }
        }
        unitCheckedTop ++;
      }

    }//Replace Padding
  }//is Luma

  //Only Perform BF when MAD is Lower than TH
  if( isLowMadValue )
  {
    //Perform BF and Store Offset into Filtered Buff

    //Perform Clip Here
    bool noClip = false;
    //Consider Higher Input Bit Depth Here
    int bitDepthShift = std::max(0, m_pcBilateralFilter->getInternalBitDepth() - 10);
    bool isRdo = false;
    bool isIntraPredBf = true;

    m_pcBilateralFilter->m_bilateralFilterDiamond5x5(uiWidth, uiHeight, bfTempBlock, bfTempBlockFiltered, clpRng, piPred, uiPredStride, iWidthExtSIMD, bfac, bifRoundAdd, bifRoundShift, isRdo, lutRowPtr, noClip, cutBitsNum, bitDepthShift, isIntraPredBf );

    //Copy Back to Pred
    piPred = predBuf.buf;
    for(int yy = 0; yy < uiHeight; yy++)
    {
      Pel* predTmp = piPred + yy * uiPredStride;
      Pel* bfTmp   = bfTempBlockFiltered + (padSize + yy) * iWidthExtSIMD + padSize;
      if( !noClip )
      {
        memcpy(predTmp, bfTmp, sizeof(Pel) * uiWidth );
      }
      else
      {
        for(int xx = 0; xx < uiWidth; xx++)
        {
          predTmp[xx] = ClipPel(predTmp[xx] + bfTmp[xx], clpRng);
        }
      }
    }
  }

  if( isLuma( channelType ) && applyLmcs )
  {
    //Do Forward Mapping
    for(int y = 0; y < uiHeight; y++)
    {
      Pel* predTmp = piPred + y * uiPredStride;
      for(int x = 0; x < uiWidth; x++)
      {
        Pel curr = predTmp[x];
        predTmp[x] = m_pcReshape->getFwdLUT()[curr];
      }
    }
  }
}

int IntraPrediction::calcRefSampleTexture(const int16_t* block, ptrdiff_t stride, int width, int height, int whlog2)
{
  int average = 0;
  for (int i = 0; i < height; i++)
  {
    for (int j = 0; j < width; j++)
    {
      average += block[j];
    }
    block += stride;
  }
  block -= stride * height;
  average = (average + (1 << (whlog2 - 1))) >> whlog2;
  int mad = 0;
  for (int i = 0; i < height; i++)
  {
    for (int j = 0; j < width; j++)
    {
      mad += std::abs(block[j] - average);
    }
    block += stride;
  }
  mad = (mad + (1 << (whlog2 - 1))) >> whlog2;

  return mad;
}

bool IntraPrediction::getApplyBfToPred( CodingStructure& cs, int blkWidth, int blkHeight, ChannelType channel, int blkQp, bool isIntra )
{
  bool applyBfToPred =  blkQp > 17 ? true : false;
  if (applyBfToPred )
  {
    int w = blkWidth, h = blkHeight;
    char(*factor)[64] = nullptr;

    if (isLuma(channel))
    {
      factor = m_pcBilateralFilter->m_tuSizeFactor;

      w = floorLog2(w), h = floorLog2(h);
      w = std::min(w, 7), h = std::min(h, 7);
      applyBfToPred = factor[!isIntra][w * 8 + h] != 0 ? true : false;
    }
    else
    {
      applyBfToPred = false;
    }
  }

  return applyBfToPred;
}
#endif

#if JVET_AC0112_IBC_CIIP
void IntraPrediction::ibcCiipBlending(Pel *pDst, ptrdiff_t strideDst, const Pel *pSrc0, ptrdiff_t strideSrc0, const Pel *pSrc1, ptrdiff_t strideSrc1, int w0, int w1, int shift, int width, int height)
{
  Pel *pelPred = pDst;
  const Pel *pelPlanar = pSrc0;
  const Pel *pelPredAng = pSrc1;
  int offset = 1 << (shift - 1);
  for (int y = 0; y < height; y++)
  {
    for (int x = 0; x < width; x++)
    {
      int blend = pelPlanar[x] * w0;
      blend += pelPredAng[x] * w1;
      pelPred[x] = (Pel)((blend + offset) >> shift);
    }
    pelPred += strideDst;
    pelPlanar += strideSrc0;
    pelPredAng += strideSrc1;
  }
}
#endif
//! \}
