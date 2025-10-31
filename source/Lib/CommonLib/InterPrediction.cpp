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

#include "InterPrediction.h"

#include "Buffer.h"
#include "UnitTools.h"
#include "MCTS.h"

#include <memory.h>
#include <algorithm>
#if INTER_LIC || ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
#include "Reshape.h"
#endif

#if INTRA_TMP
#include "CommonDefX86.h"
#endif
//! \ingroup CommonLib
//! \{

const std::array<Mv, DMVR_AREA> InterPrediction::m_dmvrSearchOffsets = {
  Mv(-2, -2), Mv(-1, -2), Mv(0, -2), Mv(1, -2), Mv(2, -2), Mv(-2, -1), Mv(-1, -1), Mv(0, -1), Mv(1, -1),
  Mv(2, -1),  Mv(-2, 0),  Mv(-1, 0), Mv(0, 0),  Mv(1, 0),  Mv(2, 0),   Mv(-2, 1),  Mv(-1, 1), Mv(0, 1),
  Mv(1, 1),   Mv(2, 1),   Mv(-2, 2), Mv(-1, 2), Mv(0, 2),  Mv(1, 2),   Mv(2, 2)
};

// ====================================================================================================================
// Constructor / destructor / initialize
// ====================================================================================================================

InterPrediction::InterPrediction()
  :
#if INTER_LIC || (JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && JVET_AC0112_IBC_LIC)
    m_storeBeforeLIC(false),
    m_isAddHypMC(false),
    m_encMhpMrgHasLic(false),
#endif
#if INTER_LIC || (JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && JVET_AC0112_IBC_LIC) || ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
    m_pcReshape(nullptr),
#endif
#if INTER_LIC || JVET_AC0112_IBC_LIC
#if !INTER_LIC
    m_pcLICRefLeftTemplate(nullptr),
    m_pcLICRefAboveTemplate(nullptr),
    m_pcLICRecLeftTemplate(nullptr),
    m_pcLICRecAboveTemplate(nullptr),
#endif
#endif
    m_currChromaFormat(ChromaFormat::UNDEFINED)
  , m_maxCompIDToPred(MAX_NUM_COMPONENT)
  , m_pcRdCost(nullptr)
  , m_storedMv(nullptr)
  , m_gradX0(nullptr)
  , m_gradY0(nullptr)
  , m_gradX1(nullptr)
  , m_gradY1(nullptr)
#if MULTI_PASS_DMVR
  , m_absGx(nullptr)
  , m_absGy(nullptr)
  , m_dIx(nullptr)
  , m_dIy(nullptr)
  , m_dI(nullptr)
  , m_signGxGy(nullptr)
  , m_tmpxSample32bit(nullptr)
  , m_tmpySample32bit(nullptr)
  , m_sumAbsGxSample32bit(nullptr)
  , m_sumAbsGySample32bit(nullptr)
  , m_sumDIXSample32bit(nullptr)
  , m_sumDIYSample32bit(nullptr)
  , m_sumSignGyGxSample32bit(nullptr)
#endif
#if MULTI_PASS_DMVR_EXTENSION
  , m_piDotProduct1(nullptr)
  , m_piDotProduct2(nullptr)
  , m_piDotProduct3(nullptr)
  , m_piDotProduct5(nullptr)
  , m_piDotProduct6(nullptr)
  , m_Gx(nullptr)
  , m_Gy(nullptr)
#endif
#if INTER_LIC
  , m_useHighPrecMv(false)
#endif
  , m_IBCBufferWidth(0)
#if MULTI_PASS_DMVR_EXTENSION
  , m_doAffineSubPuBdof(false)
#endif
{
  dmvrEnableEncoderCheck = false;
  for( uint32_t ch = 0; ch < MAX_NUM_COMPONENT; ch++ )
  {
    for( uint32_t refList = 0; refList < NUM_REF_PIC_LIST_01; refList++ )
    {
      m_acYuvPred[refList][ch] = nullptr;
    }
  }

  for( uint32_t c = 0; c < MAX_NUM_COMPONENT; c++ )
  {
    for( uint32_t i = 0; i < LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS_SIGNAL; i++ )
    {
      for( uint32_t j = 0; j < LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS_SIGNAL; j++ )
      {
        m_filteredBlock[i][j][c] = nullptr;
      }

      m_filteredBlockTmp[i][c] = nullptr;
    }
  }

  for (const auto l: { REF_PIC_LIST_0, REF_PIC_LIST_1 })
  {
    m_yuvPredTempDmvr[l] = nullptr;
    for (uint32_t ch = 0; ch < MAX_NUM_COMPONENT; ch++)
    {
      m_refSamplesDmvr[l][ch] = nullptr;
    }
  }

#if JVET_AJ0237_INTERNAL_12BIT
  m_dmvrCostLambda = 1;
#endif
#if GPM_EXTENSION
  m_lumaBdofReady = false;
#endif

#if ENABLE_OBMC
  m_geoOBMC = false;
  m_obmcSLmode = 0;
  m_nbIsSCC = false;
  m_neighbSccChecked = false;
#endif

#if GPM_MMVD_SAD_USE_SHORT_TAP
  m_encEvalGpmMmvd = false;
#endif

#if INTRA_OBMC
  m_dimdForOBMCFilled = false;
  m_modeGetCheck[0] = false;
  m_modeGetCheck[1] = false;
  for (int i = 0; i < MAX_CU_SIZE >> MIN_CU_LOG2; i++)
  {
    m_modeBuf[0][i] = -1;
    m_modeBuf[1][i] = -1;
  }
  m_obmcLoadIntraPred = false;
#endif

#if INTER_LIC || JVET_AC0112_IBC_LIC
  m_licMultApprox[0] = 0;
  for (int k = 1; k < 64; k++)
  {
    m_licMultApprox[k] = ((1 << 15) + (k >> 1)) / k;
  }
#endif

#if MULTI_PASS_DMVR
  int mvSearchIdx_bilMrg = 0;
  uint16_t currtPrio = 0, currIdx = 0;
  ::memset(m_pSearchEnlargeOffsetNum, 0, sizeof(m_pSearchEnlargeOffsetNum));
  for (int y = -BDMVR_INTME_RANGE; y <= BDMVR_INTME_RANGE; y++)
  {
    for (int x = -BDMVR_INTME_RANGE; x <= BDMVR_INTME_RANGE; x++)
    {
      if ((abs(x) + abs(y)) == 0)
      {
        currtPrio = 0;
        currIdx = m_pSearchEnlargeOffsetNum[currtPrio];
        m_pSearchEnlargeOffsetToIdx[currtPrio][currIdx] = mvSearchIdx_bilMrg;
        costShift_1_bilMrg[mvSearchIdx_bilMrg]    = 63;
        costShift_2_bilMrg[mvSearchIdx_bilMrg++]  = 63;
      }
      else if ((abs(x) + abs(y)) < 4)
      {
        currtPrio = 1;
        currIdx = m_pSearchEnlargeOffsetNum[currtPrio];
        m_pSearchEnlargeOffsetToIdx[currtPrio][currIdx] = mvSearchIdx_bilMrg;
        costShift_1_bilMrg[mvSearchIdx_bilMrg]    = 63;
        costShift_2_bilMrg[mvSearchIdx_bilMrg++]  = 63;
      }
      else if ((abs(x) + abs(y)) < 7)
      {
        currtPrio = 2;
        currIdx = m_pSearchEnlargeOffsetNum[currtPrio];
        m_pSearchEnlargeOffsetToIdx[currtPrio][currIdx] = mvSearchIdx_bilMrg;
        costShift_1_bilMrg[mvSearchIdx_bilMrg]    = 2;
        costShift_2_bilMrg[mvSearchIdx_bilMrg++]  = 63;
      }
      else if ((abs(x) + abs(y)) < 11)
      {
        currtPrio = 3;
        currIdx = m_pSearchEnlargeOffsetNum[currtPrio];
        m_pSearchEnlargeOffsetToIdx[currtPrio][currIdx] = mvSearchIdx_bilMrg;
        costShift_1_bilMrg[mvSearchIdx_bilMrg]    = 1;
        costShift_2_bilMrg[mvSearchIdx_bilMrg++]  = 63;
      }
      else
      {
        currtPrio = 4;
        currIdx = m_pSearchEnlargeOffsetNum[currtPrio];
        m_pSearchEnlargeOffsetToIdx[currtPrio][currIdx] = mvSearchIdx_bilMrg;
        costShift_1_bilMrg[mvSearchIdx_bilMrg]    = 1;
        costShift_2_bilMrg[mvSearchIdx_bilMrg++]  = 2;
      }
      m_pSearchEnlargeOffset_bilMrg[currtPrio][currIdx] = Mv(x, y);
      m_pSearchEnlargeOffsetNum[currtPrio]++;
    }
  }
  CHECK(mvSearchIdx_bilMrg != (2 * BDMVR_INTME_RANGE + 1) * (2 * BDMVR_INTME_RANGE + 1),
    "this is wrong, mvSearchIdx_bilMrg != (2 * BDMVR_INTME_RANGE + 1) * (2 * BDMVR_INTME_RANGE + 1)");
#endif
#if INTER_LIC
  for (int i = 0; i < MAX_NUM_COMPONENT; i++)
  {
    m_pcLICRefLeftTemplate[0][i] = m_pcLICRefLeftTemplate[1][i] = nullptr;
    m_pcLICRefAboveTemplate[0][i] = m_pcLICRefAboveTemplate[1][i] = nullptr;
    m_pcLICRecLeftTemplate[i] = nullptr;
    m_pcLICRecAboveTemplate[i] = nullptr;
#if JVET_AC0112_IBC_LIC
    m_pcIBCLICRecLeftTemplate[i] = nullptr;
    m_pcIBCLICRecAboveTemplate[i] = nullptr;
#endif
    m_curLICRefLeftTemplate[0][i] = m_curLICRefLeftTemplate[1][i] = nullptr;
    m_curLICRefAboveTemplate[0][i] = m_curLICRefAboveTemplate[1][i] = nullptr;
    m_curLICRecLeftTemplate[i] = nullptr;
    m_curLICRecAboveTemplate[i] = nullptr;

    m_numTemplate[i][0] = m_numTemplate[i][1] = 0;
  }
  m_encMotionEstimation = false;
  for (int i = 0; i < MAX_NUM_COMPONENT; i++)
  {
    m_fillLicTpl[i] = false;
  }
#endif

#if IBC_ARMC_TM || JVET_AA0061_IBC_MBVD
  for (uint32_t tmplt = 0; tmplt < 2; tmplt++)
  {
    m_acYuvCurARMCTemplate[tmplt] = nullptr;
    m_acYuvRefAboveTemplate[tmplt] = nullptr;
    m_acYuvRefLeftTemplate[tmplt] = nullptr;
    m_acYuvRefARMCTemplate[tmplt] = nullptr;
  }
#endif
#if ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
  for (int i = (sizeof(m_pcTplBuffers) / sizeof(Pel*)) - 1; i >= 0; --i)
  {
    m_pcTplBuffers[i] = nullptr;
  }
#endif

#if INTER_CCCM
  m_pcIntraPred     = nullptr;
#endif
#if JVET_AG0276_NLIC
  m_skipDoLic = false;
#endif
}

InterPrediction::~InterPrediction()
{
  destroy();
}
#if JVET_Z0136_OOB
bool InterPrediction::isMvOOB(const Mv& rcMv, const struct Position pos, const struct Size size, const SPS* sps,
                              const PPS* pps, bool* mcMask, bool* mcMaskChroma, bool lumaOnly)
{
  return g_pelBufOP.isMvOOB(rcMv, pos, size, sps, pps, mcMask, mcMaskChroma, lumaOnly, m_currChromaFormat);
}
bool InterPrediction::isMvOOBSubBlk(const Mv& rcMv, const struct Position pos, const struct Size size, const SPS* sps,
                                    const PPS* pps, bool* mcMask, ptrdiff_t mcStride, bool* mcMaskChroma,
                                    ptrdiff_t mcCStride,
                                    bool lumaOnly)
{
  return g_pelBufOP.isMvOOBSubBlk(rcMv, pos, size, sps, pps, mcMask, mcStride, mcMaskChroma, mcCStride, lumaOnly,
                                  m_currChromaFormat);
}
#endif
void InterPrediction::destroy()
{
  for( uint32_t i = 0; i < NUM_REF_PIC_LIST_01; i++ )
  {
    for( uint32_t c = 0; c < MAX_NUM_COMPONENT; c++ )
    {
      xFree( m_acYuvPred[i][c] );
      m_acYuvPred[i][c] = nullptr;
    }
  }

  for( uint32_t c = 0; c < MAX_NUM_COMPONENT; c++ )
  {
    for( uint32_t i = 0; i < LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS_SIGNAL; i++ )
    {
      for( uint32_t j = 0; j < LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS_SIGNAL; j++ )
      {
        xFree( m_filteredBlock[i][j][c] );
        m_filteredBlock[i][j][c] = nullptr;
      }

      xFree( m_filteredBlockTmp[i][c] );
      m_filteredBlockTmp[i][c] = nullptr;
    }
  }

  m_geoPartBuf[0].destroy();
  m_geoPartBuf[1].destroy();
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  m_ibcInterpolationBuf.destroy();
#endif
  m_colorTransResiBuf[0].destroy();
  m_colorTransResiBuf[1].destroy();
  m_colorTransResiBuf[2].destroy();

  if (m_storedMv != nullptr)
  {
    delete[]m_storedMv;
    m_storedMv = nullptr;
  }

  xFree(m_gradX0);   m_gradX0 = nullptr;
  xFree(m_gradY0);   m_gradY0 = nullptr;
  xFree(m_gradX1);   m_gradX1 = nullptr;
  xFree(m_gradY1);   m_gradY1 = nullptr;
#if MULTI_PASS_DMVR
  xFree(m_absGx);    m_absGx = nullptr;
  xFree(m_absGy);    m_absGy = nullptr;
  xFree(m_dIx);      m_dIx = nullptr;
  xFree(m_dIy);      m_dIy = nullptr;
  xFree(m_dI);       m_dI = nullptr;
  xFree(m_signGxGy); m_signGxGy = nullptr;
  xFree(m_tmpxSample32bit);         m_tmpxSample32bit = nullptr;
  xFree(m_tmpySample32bit);         m_tmpySample32bit = nullptr;
  xFree(m_sumAbsGxSample32bit);     m_sumAbsGxSample32bit = nullptr;
  xFree(m_sumAbsGySample32bit);     m_sumAbsGySample32bit = nullptr;
  xFree(m_sumDIXSample32bit);       m_sumDIXSample32bit = nullptr;
  xFree(m_sumDIYSample32bit);       m_sumDIYSample32bit = nullptr;
  xFree(m_sumSignGyGxSample32bit);  m_sumSignGyGxSample32bit = nullptr;
#endif
#if MULTI_PASS_DMVR_EXTENSION
  xFree(m_piDotProduct1);    m_piDotProduct1 = nullptr;
  xFree(m_piDotProduct2);    m_piDotProduct2 = nullptr;
  xFree(m_piDotProduct3);    m_piDotProduct3 = nullptr;
  xFree(m_piDotProduct5);    m_piDotProduct5 = nullptr;
  xFree(m_piDotProduct6);    m_piDotProduct6 = nullptr;
  xFree(m_Gx);    m_Gx = nullptr;
  xFree(m_Gy);    m_Gy = nullptr;
#endif

  xFree(m_filteredBlockTmpRPR);
  m_filteredBlockTmpRPR = nullptr;

  for (const auto l: { REF_PIC_LIST_0, REF_PIC_LIST_1 })
  {
    xFree(m_yuvPredTempDmvr[l]);
    m_yuvPredTempDmvr[l] = nullptr;

    for (uint32_t ch = 0; ch < MAX_NUM_COMPONENT; ch++)
    {
      xFree(m_refSamplesDmvr[l][ch]);
      m_refSamplesDmvr[l][ch] = nullptr;
    }
  }
  m_IBCBuffer.destroy();

#if ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
  for (int i = (sizeof(m_pcTplBuffers) / sizeof(Pel*)) - 1; i >= 0; --i)
  {
    xFree(m_pcTplBuffers[i]); m_pcTplBuffers[i] = nullptr;
  }
#endif

#if MULTI_HYP_PRED
  m_additionalHypothesisStorage.destroy();
#endif

#if ENABLE_OBMC
  m_obmcPelStorage.destroy();
  m_tmpObmcBufL0.destroy();
  m_tmpObmcBufT0.destroy();
  m_tmpSubObmcBuf.destroy();
  m_tmpNbObmcBufA.destroy();
  m_tmpNbObmcBufL.destroy();
#if INTRA_OBMC
  m_tmpNbIntraObmcBufA.destroy();
  m_tmpNbIntraObmcBufL.destroy();
  m_beforeOBMCBuf.destroy();
#endif
#endif
#if INTER_LIC
  for (int i = 0; i < MAX_NUM_COMPONENT; i++)
  {
    xFree(m_pcLICRefLeftTemplate[0][i]);  m_pcLICRefLeftTemplate[0][i] = nullptr;
    xFree(m_pcLICRefLeftTemplate[1][i]);  m_pcLICRefLeftTemplate[1][i] = nullptr;
    xFree(m_pcLICRefAboveTemplate[0][i]); m_pcLICRefAboveTemplate[0][i] = nullptr;
    xFree(m_pcLICRefAboveTemplate[1][i]); m_pcLICRefAboveTemplate[1][i] = nullptr;
    xFree(m_pcLICRecLeftTemplate[i]);     m_pcLICRecLeftTemplate[i] = nullptr;
    xFree(m_pcLICRecAboveTemplate[i]);    m_pcLICRecAboveTemplate[i] = nullptr;
#if JVET_AC0112_IBC_LIC
    xFree(m_pcIBCLICRecLeftTemplate[i]);     m_pcIBCLICRecLeftTemplate[i] = nullptr;
    xFree(m_pcIBCLICRecAboveTemplate[i]);    m_pcIBCLICRecAboveTemplate[i] = nullptr;
#endif
    xFree(m_curLICRefLeftTemplate[0][i]);  m_curLICRefLeftTemplate[0][i] = nullptr;
    xFree(m_curLICRefLeftTemplate[1][i]);  m_curLICRefLeftTemplate[1][i] = nullptr;
    xFree(m_curLICRefAboveTemplate[0][i]); m_curLICRefAboveTemplate[0][i] = nullptr;
    xFree(m_curLICRefAboveTemplate[1][i]); m_curLICRefAboveTemplate[1][i] = nullptr;
    xFree(m_curLICRecLeftTemplate[i]);     m_curLICRecLeftTemplate[i] = nullptr;
    xFree(m_curLICRecAboveTemplate[i]);    m_curLICRecAboveTemplate[i] = nullptr;
  }
#endif
#if INTER_LIC
  m_acPredBeforeLICBuffer[0].destroy();
  m_acPredBeforeLICBuffer[1].destroy();
#endif
#if JVET_AC0112_IBC_LIC && !INTER_LIC
  xFree(m_pcLICRefLeftTemplate);  m_pcLICRefLeftTemplate = nullptr;
  xFree(m_pcLICRefAboveTemplate); m_pcLICRefAboveTemplate = nullptr;
  xFree(m_pcLICRecLeftTemplate);  m_pcLICRecLeftTemplate = nullptr;
  xFree(m_pcLICRecAboveTemplate); m_pcLICRecAboveTemplate = nullptr;
#endif

#if IBC_ARMC_TM || JVET_AA0061_IBC_MBVD
  for (uint32_t tmplt = 0; tmplt < 2; tmplt++)
  {
    xFree(m_acYuvCurARMCTemplate[tmplt]);
    xFree(m_acYuvRefAboveTemplate[tmplt]);
    xFree(m_acYuvRefLeftTemplate[tmplt]);
    xFree(m_acYuvRefARMCTemplate[tmplt]);
    m_acYuvCurARMCTemplate[tmplt] = nullptr;
    m_acYuvRefAboveTemplate[tmplt] = nullptr;
    m_acYuvRefLeftTemplate[tmplt] = nullptr;
    m_acYuvRefARMCTemplate[tmplt] = nullptr;
  }
#endif
#if INTER_CCCM
  m_pcIntraPred     = nullptr;
#endif

}

void InterPrediction::init(RdCost* pcRdCost, ChromaFormat chromaFormatIdc, const int ctuSize
#if JVET_AJ0237_INTERNAL_12BIT
                         , const int bitDepth
#endif
#if INTER_LIC || (JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && JVET_AC0112_IBC_LIC) || ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
                         , Reshape* reshape
#endif
#if JVET_Z0153_IBC_EXT_REF
                         , const int picWidth
#endif
#if JVET_AJ0172_IBC_ITMP_ALIGN_REF_AREA
                         , const int picHeight
#endif
)
{
  m_pcRdCost = pcRdCost;
#if INTER_LIC || (JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && JVET_AC0112_IBC_LIC) || ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
  m_pcReshape = reshape;
#endif

  // if it has been initialised before, but the chroma format has changed, release the memory and start again.
  if (m_acYuvPred[REF_PIC_LIST_0][COMPONENT_Y] != nullptr && m_currChromaFormat != chromaFormatIdc)
  {
    destroy();
  }

  m_currChromaFormat = chromaFormatIdc;
#if JVET_AJ0237_INTERNAL_12BIT
  m_dmvrCostLambda = 1 << std::max(0, std::min(14, bitDepth) - 10); // 14 is the maximum possible DMVR internal precision value, 10 is the baseline
#endif

  if( m_acYuvPred[REF_PIC_LIST_0][COMPONENT_Y] == nullptr ) // check if first is null (in which case, nothing initialised yet)
  {
#if IF_12TAP || MULTI_PASS_DMVR
#if MULTI_PASS_DMVR
      int extendSize = std::max(2 * BIO_EXTEND_SIZE + 2, 2 * BDMVR_INTME_RANGE);
#else
      int extendSize = std::max(2 * BIO_EXTEND_SIZE + 2, 2 * DMVR_RANGE);
#endif
#if IF_12TAP
      int extWidth   = MAX_CU_SIZE + extendSize + 32;
#else
      int extWidth   = MAX_CU_SIZE + extendSize + 16;
#endif
      int extHeight  = MAX_CU_SIZE + extendSize + 1;
#else
      int extWidth  = MAX_CU_SIZE + std::max(2 * BIO_EXTEND_SIZE + 18, DMVR_SPAN + 15);
      int extHeight = MAX_CU_SIZE + std::max(2 * BIO_EXTEND_SIZE + 3, DMVR_SPAN);
#endif
    for( uint32_t c = 0; c < MAX_NUM_COMPONENT; c++ )
    {
      for( uint32_t i = 0; i < LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS_SIGNAL; i++ )
      {
#if IF_12TAP
        m_filteredBlockTmp[i][c] = (Pel*)xMalloc(Pel, (extWidth + 4) * (extHeight + 7 + 4 + 8));
#else
        m_filteredBlockTmp[i][c] = ( Pel* ) xMalloc( Pel, ( extWidth + 4 ) * ( extHeight + 7 + 4 ) );
#endif
        for( uint32_t j = 0; j < LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS_SIGNAL; j++ )
        {
          m_filteredBlock[i][j][c] = ( Pel* ) xMalloc( Pel, extWidth * extHeight );
        }
      }

      // new structure
      for( uint32_t i = 0; i < NUM_REF_PIC_LIST_01; i++ )
      {
        m_acYuvPred[i][c] = ( Pel* ) xMalloc( Pel, MAX_CU_SIZE * MAX_CU_SIZE );
      }
    }

    m_geoPartBuf[0].create(UnitArea(chromaFormatIdc, Area(0, 0, MAX_CU_SIZE, MAX_CU_SIZE)));
    m_geoPartBuf[1].create(UnitArea(chromaFormatIdc, Area(0, 0, MAX_CU_SIZE, MAX_CU_SIZE)));
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    m_ibcInterpolationBuf.create(UnitArea(chromaFormatIdc, Area(0, 0, ((IBC_MAX_CU_SIZE + NTAPS_LUMA_IBC + 15) >> 4) << 4, ((IBC_MAX_CU_SIZE + NTAPS_LUMA_IBC + 15) >> 4) << 4))); // 16-bit alignment
#endif
    m_colorTransResiBuf[0].create(UnitArea(chromaFormatIdc, Area(0, 0, MAX_CU_SIZE, MAX_CU_SIZE)));
    m_colorTransResiBuf[1].create(UnitArea(chromaFormatIdc, Area(0, 0, MAX_CU_SIZE, MAX_CU_SIZE)));
    m_colorTransResiBuf[2].create(UnitArea(chromaFormatIdc, Area(0, 0, MAX_CU_SIZE, MAX_CU_SIZE)));
#if MULTI_HYP_PRED
    m_additionalHypothesisStorage.create(UnitArea(chromaFormatIdc, Area(0, 0, MAX_CU_SIZE, MAX_CU_SIZE)));
#endif
#if ENABLE_OBMC
    m_obmcPelStorage.create(UnitArea(chromaFormatIdc, Area(0, 0, MAX_CU_SIZE, MAX_CU_SIZE)));
#endif
    m_gradX0 = (Pel*)xMalloc(Pel, BIO_TEMP_BUFFER_SIZE);
    m_gradY0 = (Pel*)xMalloc(Pel, BIO_TEMP_BUFFER_SIZE);
    m_gradX1 = (Pel*)xMalloc(Pel, BIO_TEMP_BUFFER_SIZE);
    m_gradY1 = (Pel*)xMalloc(Pel, BIO_TEMP_BUFFER_SIZE);
#if MULTI_PASS_DMVR
    m_absGx    = (Pel*)xMalloc(Pel, BIO_TEMP_BUFFER_SIZE);
    m_absGy    = (Pel*)xMalloc(Pel, BIO_TEMP_BUFFER_SIZE);
    m_dIx      = (Pel*)xMalloc(Pel, BIO_TEMP_BUFFER_SIZE);
    m_dIy      = (Pel*)xMalloc(Pel, BIO_TEMP_BUFFER_SIZE);
    m_dI       = (Pel*)xMalloc(Pel, BIO_TEMP_BUFFER_SIZE);
    m_signGxGy = (Pel*)xMalloc(Pel, BIO_TEMP_BUFFER_SIZE);
#if MULTI_PASS_DMVR_EXTENSION
    m_tmpxSample32bit = (int*)xMalloc(int, BDOF_SUBPU_SIZE << 4);
    m_tmpySample32bit = (int*)xMalloc(int, BDOF_SUBPU_SIZE << 4);
    m_sumAbsGxSample32bit = (int*)xMalloc(int, BDOF_SUBPU_SIZE << 4);
    m_sumAbsGySample32bit = (int*)xMalloc(int, BDOF_SUBPU_SIZE << 4);
    m_sumDIXSample32bit = (int*)xMalloc(int, BDOF_SUBPU_SIZE << 4);
    m_sumDIYSample32bit = (int*)xMalloc(int, BDOF_SUBPU_SIZE << 4);
    m_sumSignGyGxSample32bit = (int*)xMalloc(int, BDOF_SUBPU_SIZE << 4);
#else
    m_tmpxSample32bit        = (int*)xMalloc(int, BDOF_SUBPU_SIZE);
    m_tmpySample32bit        = (int*)xMalloc(int, BDOF_SUBPU_SIZE);
    m_sumAbsGxSample32bit    = (int*)xMalloc(int, BDOF_SUBPU_SIZE);
    m_sumAbsGySample32bit    = (int*)xMalloc(int, BDOF_SUBPU_SIZE);
    m_sumDIXSample32bit      = (int*)xMalloc(int, BDOF_SUBPU_SIZE);
    m_sumDIYSample32bit      = (int*)xMalloc(int, BDOF_SUBPU_SIZE);
    m_sumSignGyGxSample32bit = (int*)xMalloc(int, BDOF_SUBPU_SIZE);
#endif
#if MULTI_PASS_DMVR_EXTENSION
    m_piDotProduct1 = (int32_t*)xMalloc(int32_t, BIO_TEMP_BUFFER_SIZE);
    m_piDotProduct2 = (int32_t*)xMalloc(int32_t, BIO_TEMP_BUFFER_SIZE);
    m_piDotProduct3 = (int32_t*)xMalloc(int32_t, BIO_TEMP_BUFFER_SIZE);
    m_piDotProduct5 = (int32_t*)xMalloc(int32_t, BIO_TEMP_BUFFER_SIZE);
    m_piDotProduct6 = (int32_t*)xMalloc(int32_t, BIO_TEMP_BUFFER_SIZE);
    m_Gx = (Pel*)xMalloc(Pel, BIO_TEMP_BUFFER_SIZE);
    m_Gy = (Pel*)xMalloc(Pel, BIO_TEMP_BUFFER_SIZE);
#endif
#endif
#if ENABLE_OBMC
    m_tmpObmcBufL0.create(UnitArea(chromaFormatIdc, Area(0, 0, 4, MAX_CU_SIZE)));
    m_tmpObmcBufT0.create(UnitArea(chromaFormatIdc, Area(0, 0, MAX_CU_SIZE, 4)));
    m_tmpSubObmcBuf.create(UnitArea(chromaFormatIdc, Area(0, 0, 20, 4)));
    m_tmpNbObmcBufL.create(UnitArea(chromaFormatIdc, Area(0, 0, 4, MAX_CU_SIZE)));
    m_tmpNbObmcBufA.create(UnitArea(chromaFormatIdc, Area(0, 0, MAX_CU_SIZE, 4)));

    m_tmpNbObmcBufA.bufs[0].memset(0);
    m_tmpNbObmcBufL.bufs[0].memset(0);

    if (chromaFormatIdc != ChromaFormat::_400)
    {
      m_tmpNbObmcBufA.bufs[1].memset(0);
      m_tmpNbObmcBufA.bufs[2].memset(0);

      m_tmpNbObmcBufL.bufs[1].memset(0);
      m_tmpNbObmcBufL.bufs[2].memset(0);
    }
#if INTRA_OBMC
    m_tmpNbIntraObmcBufL.create(UnitArea(chromaFormatIdc, Area(0, 0, 4, MAX_CU_SIZE)));
    m_tmpNbIntraObmcBufA.create(UnitArea(chromaFormatIdc, Area(0, 0, MAX_CU_SIZE, 4)));
    m_beforeOBMCBuf.create(UnitArea(chromaFormatIdc, Area(0, 0, MAX_CU_SIZE, MAX_CU_SIZE)));

    m_tmpNbIntraObmcBufA.bufs[0].memset(0);
    m_tmpNbIntraObmcBufL.bufs[0].memset(0);
    m_beforeOBMCBuf.bufs[0].memset(0);

    if (chromaFormatIdc != ChromaFormat::_400)
    {
      m_tmpNbIntraObmcBufA.bufs[1].memset(0);
      m_tmpNbIntraObmcBufA.bufs[2].memset(0);

      m_tmpNbIntraObmcBufL.bufs[1].memset(0);
      m_tmpNbIntraObmcBufL.bufs[2].memset(0);

      m_beforeOBMCBuf.bufs[1].memset(0);
      m_beforeOBMCBuf.bufs[2].memset(0);
    }
#endif
    m_tmpSubObmcBuf.bufs[0].memset(0);
    if(chromaFormatIdc != ChromaFormat::_400)
    {
      m_tmpSubObmcBuf.bufs[1].memset(0);
      m_tmpSubObmcBuf.bufs[2].memset(0);
    }
#endif
#if IF_12TAP
    m_filteredBlockTmpRPR = (Pel *) xMalloc(Pel, (extWidth + 4 + 16) * ((extHeight + 7 + 4 + 8) * MAX_SCALING_RATIO + 16));
#else
    m_filteredBlockTmpRPR = (Pel *) xMalloc(Pel, (extWidth + 4 + 16) * ((extHeight + 7 + 4) * MAX_SCALING_RATIO + 16));
#endif
  }

  if (m_yuvPredTempDmvr[REF_PIC_LIST_0] == nullptr)
  {
#if AFFINE_DMVR
    constexpr size_t w0 = MAX_CU_SIZE + DMVR_SPAN - 1;
    constexpr size_t h0 = MAX_CU_SIZE + DMVR_SPAN - 1;
#if IF_12TAP
    constexpr size_t w1 = MAX_CU_SIZE + DMVR_SPAN - 1 + NTAPS_LUMA_12TAP;
    constexpr size_t h1 = MAX_CU_SIZE + DMVR_SPAN - 1 + NTAPS_LUMA_12TAP;
#else
    constexpr size_t w1 = MAX_CU_SIZE + DMVR_SPAN - 1 + NTAPS_LUMA;
    constexpr size_t h1 = MAX_CU_SIZE + DMVR_SPAN - 1 + NTAPS_LUMA;
#endif
#else
    constexpr size_t w0 = DMVR_SUBCU_WIDTH + DMVR_SPAN - 1;
    constexpr size_t h0 = DMVR_SUBCU_HEIGHT + DMVR_SPAN - 1;
#if IF_12TAP
    constexpr size_t w1 = DMVR_SUBCU_WIDTH + DMVR_SPAN - 1 + NTAPS_LUMA_12TAP;
    constexpr size_t h1 = DMVR_SUBCU_HEIGHT + DMVR_SPAN - 1 + NTAPS_LUMA_12TAP;
#else
    constexpr size_t w1 = DMVR_SUBCU_WIDTH + DMVR_SPAN - 1 + NTAPS_LUMA;
    constexpr size_t h1 = DMVR_SUBCU_HEIGHT + DMVR_SPAN - 1 + NTAPS_LUMA;
#endif
#endif
    for (const auto l: { REF_PIC_LIST_0, REF_PIC_LIST_1 })
    {
      m_yuvPredTempDmvr[l] = (Pel *) xMalloc(Pel, w0 * h0);

      for (uint32_t ch = 0; ch < MAX_NUM_COMPONENT; ch++)
      {
        m_refSamplesDmvr[l][ch] = (Pel *) xMalloc(Pel, w1 * h1);
      }
    }
  }
#if !JVET_J0090_MEMORY_BANDWITH_MEASURE
  m_if.initInterpolationFilter( true );
#endif
#if ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
  if (m_pcTplBuffers[0] == nullptr)
  {
    for (int i = (sizeof(m_pcTplBuffers) / sizeof(Pel*)) - 1; i >= 0; --i)
    {
      m_pcTplBuffers[i] = (Pel*)xMalloc(Pel, TM_TPL_MAX_SIZE * MAX_CU_SIZE);
    }
  }
#endif
#if INTER_LIC
  if (m_pcLICRefLeftTemplate[0][0] == nullptr)
  {
    for (int i = 0; i < MAX_NUM_COMPONENT; i++)
    {
      m_pcLICRefLeftTemplate[0][i] = (Pel*)xMalloc(Pel, MAX_CU_SIZE);
      m_pcLICRefLeftTemplate[1][i] = (Pel*)xMalloc(Pel, MAX_CU_SIZE);
      m_pcLICRefAboveTemplate[0][i] = (Pel*)xMalloc(Pel, MAX_CU_SIZE);
      m_pcLICRefAboveTemplate[1][i] = (Pel*)xMalloc(Pel, MAX_CU_SIZE);
      m_pcLICRecLeftTemplate[i] = (Pel*)xMalloc(Pel, MAX_CU_SIZE);
      m_pcLICRecAboveTemplate[i] = (Pel*)xMalloc(Pel, MAX_CU_SIZE);
#if JVET_AC0112_IBC_LIC
      m_pcIBCLICRecLeftTemplate[i] = (Pel*)xMalloc(Pel, MAX_CU_SIZE);
      m_pcIBCLICRecAboveTemplate[i] = (Pel*)xMalloc(Pel, MAX_CU_SIZE);
#endif
      m_curLICRefLeftTemplate[0][i] = (Pel*)xMalloc(Pel, MAX_CU_SIZE);
      m_curLICRefLeftTemplate[1][i] = (Pel*)xMalloc(Pel, MAX_CU_SIZE);
      m_curLICRefAboveTemplate[0][i] = (Pel*)xMalloc(Pel, MAX_CU_SIZE);
      m_curLICRefAboveTemplate[1][i] = (Pel*)xMalloc(Pel, MAX_CU_SIZE);
      m_curLICRecLeftTemplate[i] = (Pel*)xMalloc(Pel, MAX_CU_SIZE);
      m_curLICRecAboveTemplate[i] = (Pel*)xMalloc(Pel, MAX_CU_SIZE);
    }
  }
  m_iRefListIdx = -1;
#endif
#if INTER_LIC
  if (m_acPredBeforeLICBuffer[0].bufs.empty())
  {
    m_acPredBeforeLICBuffer[0].create(chromaFormatIdc, Area(0, 0, MAX_CU_SIZE, MAX_CU_SIZE));
    m_acPredBeforeLICBuffer[1].create(chromaFormatIdc, Area(0, 0, MAX_CU_SIZE, MAX_CU_SIZE));
  }
#endif
#if JVET_AC0112_IBC_LIC && !INTER_LIC
  m_pcLICRefLeftTemplate = (Pel*)xMalloc(Pel, MAX_CU_SIZE);
  m_pcLICRefAboveTemplate = (Pel*)xMalloc(Pel, MAX_CU_SIZE);
  m_pcLICRecLeftTemplate = (Pel*)xMalloc(Pel, MAX_CU_SIZE);
  m_pcLICRecAboveTemplate = (Pel*)xMalloc(Pel, MAX_CU_SIZE);
#endif

#if IBC_ARMC_TM || JVET_AA0061_IBC_MBVD
  for (uint32_t tmplt = 0; tmplt < 2; tmplt++)
  {
    if( m_acYuvCurARMCTemplate[tmplt] == nullptr )
    {
      m_acYuvCurARMCTemplate[tmplt]   = ( Pel* ) xMalloc( Pel, MAX_CU_SIZE );
      m_acYuvRefAboveTemplate[tmplt] = ( Pel* ) xMalloc( Pel, MAX_CU_SIZE );
      m_acYuvRefLeftTemplate[tmplt]  = ( Pel* ) xMalloc( Pel, MAX_CU_SIZE );
      m_acYuvRefARMCTemplate[tmplt]   = ( Pel* ) xMalloc( Pel, MAX_CU_SIZE );
    }
  }
#endif

  if (m_storedMv == nullptr)
  {
    m_storedMv = new Mv[MVBUFFER_SIZE*MVBUFFER_SIZE];
  }
#if JVET_Z0153_IBC_EXT_REF
  const int ibcBufferWidth  = (picWidth + ctuSize - 1) / ctuSize * ctuSize;
#if JVET_AJ0172_IBC_ITMP_ALIGN_REF_AREA
  const int ibcBufferHeight = (picHeight + ctuSize - 1) / ctuSize * ctuSize;
#else
  const int ibcBufferHeight = ctuSize < 256 ? 3 * ctuSize : 2 * ctuSize;
#endif
#endif
#if JVET_Z0153_IBC_EXT_REF
  if (m_IBCBufferWidth != ibcBufferWidth)
#else
  if (m_IBCBufferWidth != IBC_BUFFER_SIZE / ctuSize)
#endif
  {
    m_IBCBuffer.destroy();
  }
  if (m_IBCBuffer.bufs.empty())
  {
#if JVET_Z0153_IBC_EXT_REF
    m_IBCBufferWidth  = ibcBufferWidth;
    m_ibcBufferHeight = ibcBufferHeight;
    m_IBCBuffer.create(UnitArea(chromaFormatIdc, Area(0, 0, ibcBufferWidth, ibcBufferHeight)));
#else
    m_IBCBufferWidth = IBC_BUFFER_SIZE / ctuSize;
    m_IBCBuffer.create(UnitArea(chromaFormatIdc, Area(0, 0, m_IBCBufferWidth, ctuSize)));
#endif
  }
#if ENABLE_OBMC
  m_geoOBMC = false;
  m_obmcSLmode = 0;
  m_nbIsSCC = false;
  m_neighbSccChecked = false;
#endif
#if GPM_MMVD_SAD_USE_SHORT_TAP
  m_encEvalGpmMmvd = false;
#endif
#if INTRA_OBMC
  m_dimdForOBMCFilled = false;
  m_modeGetCheck[0] = false;
  m_modeGetCheck[1] = false;
  for (int i = 0; i < MAX_CU_SIZE >> MIN_CU_LOG2; i++)
  {
    m_modeBuf[0][i] = -1;
    m_modeBuf[1][i] = -1;
  }
  m_obmcLoadIntraPred = false;
#endif
}

// ====================================================================================================================
// Public member functions
// ====================================================================================================================

bool InterPrediction::xCheckIdenticalMotion( const PredictionUnit &pu )
{
  const Slice &slice = *pu.cs->slice;

  if( (slice.isInterB() && !pu.cs->pps->getWPBiPred()) 
#if JVET_AE0169_BIPREDICTIVE_IBC
    || slice.getBiPredictionIBCFlag()
#endif
    )
  {
    if( pu.refIdx[0] >= 0 && pu.refIdx[1] >= 0 )
    {
#if JVET_AE0169_BIPREDICTIVE_IBC
      int refPicL0 = CU::isIBC(*pu.cu) ? slice.getPOC() : slice.getRefPic(REF_PIC_LIST_0, pu.refIdx[0])->getPOC();
      int refPicL1 = CU::isIBC(*pu.cu) ? slice.getPOC() : slice.getRefPic(REF_PIC_LIST_1, pu.refIdx[1])->getPOC();
#else
      const Picture *refPicL0 = slice.getRefPic(REF_PIC_LIST_0, pu.refIdx[0]);
      const Picture *refPicL1 = slice.getRefPic(REF_PIC_LIST_1, pu.refIdx[1]);
#endif

      if (refPicL0 == refPicL1)
      {
        if( !pu.cu->affine )
        {
          if( pu.mv[0] == pu.mv[1] )
          {
            return true;
          }
        }
        else
        {
          if (pu.mvAffi[0][0] == pu.mvAffi[1][0] && pu.mvAffi[0][1] == pu.mvAffi[1][1]
              && (pu.cu->affineType == AffineModel::_4_PARAMS || pu.mvAffi[0][2] == pu.mvAffi[1][2]))
          {
            return true;
          }
        }
      }
    }
  }

  return false;
}

void InterPrediction::xSubPuMC(PredictionUnit &pu, PelUnitBuf &predBuf, const RefPicList &eRefPicList, const bool luma,
                               const bool chroma)
{
#if MULTI_HYP_PRED
  CHECK(pu.numAddHyps != 0, "Multi Hyp: !pu.addHypData.empty()");
#endif
#if MULTI_PASS_DMVR_EXTENSION
  memset(m_sbtmvpSubPuDerived, 0, sizeof(uint8_t) * AFFINE_SUBPU_MAX_NUM);
  if (pu.cs->sps->getBDOFEnabledFlag() && !pu.cs->picHeader->getBdofDisabledFlag())
  {
#if JVET_AG0098_AMVP_WITH_SBTMVP
  if (pu.mergeType == MergeType::SUBPU_ATMVP || pu.amvpSbTmvpFlag)
#else
  if (pu.mergeType == MergeType::SUBPU_ATMVP)
#endif
  {
    int bioSubPuIdx = 0;
    const int bioSubPuStrideIncr = AFFINE_SUBPU_STRIDE - (int)(pu.lumaSize().width >> AFFINE_SUBPU_DIM_LOG2);
    for (int yy = 0; yy < pu.lumaSize().height; yy += AFFINE_SUBPU_DIM)
    {
      for (int xx = 0; xx < pu.lumaSize().width; xx += AFFINE_SUBPU_DIM)
      {
        bioSubPuIdx = (xx >> AFFINE_SUBPU_DIM_LOG2) + (yy >> AFFINE_SUBPU_DIM_LOG2) * AFFINE_SUBPU_STRIDE;
        m_bdofSubPuMvBuf[bioSubPuIdx].setZero();
        bioSubPuIdx++;
      }
      bioSubPuIdx += bioSubPuStrideIncr;
    }
  }
  }
#endif

  // compute the location of the current PU
  Position puPos    = pu.lumaPos();
  Size puSize       = pu.lumaSize();

  int numPartLine, numPartCol, puHeight, puWidth;
  {
    numPartLine = std::max(puSize.width >> ATMVP_SUB_BLOCK_SIZE, 1u);
    numPartCol = std::max(puSize.height >> ATMVP_SUB_BLOCK_SIZE, 1u);
    puHeight = numPartCol == 1 ? puSize.height : 1 << ATMVP_SUB_BLOCK_SIZE;
    puWidth = numPartLine == 1 ? puSize.width : 1 << ATMVP_SUB_BLOCK_SIZE;
  }

  PredictionUnit subPu;

  subPu.cs        = pu.cs;
  subPu.cu        = pu.cu;
  subPu.mergeType = MergeType::DEFAULT_N;
#if JVET_AG0098_AMVP_WITH_SBTMVP
  subPu.amvpSbTmvpFlag = false;
#endif

  bool isAffine = pu.cu->affine;
  subPu.cu->affine = false;
#if MULTI_HYP_PRED
  subPu.numAddHyps = 0;
#endif
#if MULTI_PASS_DMVR_EXTENSION
  if (pu.cs->sps->getBDOFEnabledFlag() && !pu.cs->picHeader->getBdofDisabledFlag())
  {
#if JVET_AG0098_AMVP_WITH_SBTMVP
  if (!pu.amvpSbTmvpFlag || pu.availableBdofRefinedMv != AFFINE_SUBPU_BDOF_NOT_APPLY)
  {
#endif
  subPu.mmvdEncOptMode = 0;
  subPu.bdmvrRefine = true;
  Position subPuStartPos = pu.lumaPos();
  while (xGetSubPuGroupArea2D(pu, subPu, m_sbtmvpSubPuDerived, subPuStartPos))
  {
    int sbtmvpSubPuDerivedIdx = ((subPu.lumaPos().x - pu.lumaPos().x) >> AFFINE_SUBPU_DIM_LOG2) + ((subPu.lumaPos().y - pu.lumaPos().y) >> AFFINE_SUBPU_DIM_LOG2) * AFFINE_SUBPU_STRIDE;
    const int sbtmvpSubPuDerivedIncrColumn = AFFINE_SUBPU_STRIDE - (subPu.lwidth() >> AFFINE_SUBPU_DIM_LOG2);
    m_doAffineSubPuBdof = true;
    PelUnitBuf subPredBuf = predBuf.subBuf(UnitAreaRelative(pu, subPu));
#if MULTI_PASS_DMVR
    m_bdofMvRefined = false;
    xPredInterBi(subPu, subPredBuf, luma, chroma, nullptr, true);
    if (m_bdofMvRefined)
    {
      xPredInterBiSubPuBDOF(subPu, subPredBuf, luma, chroma, true);  // do not change the predBufWOBIO
      m_bdofMvRefined = false;
    }
#else
    xPredInterBi( subPu, subPredBuf, luma, chroma, nullptr, true );
#endif
    if (pu.availableBdofRefinedMv == AFFINE_SUBPU_BDOF_APPLY_AND_STORE_MV)
    {
      for (int yy = 0; yy < subPu.lheight(); yy += AFFINE_SUBPU_DIM)
      {
        for (int xx = 0; xx < subPu.lwidth(); xx += AFFINE_SUBPU_DIM)
        {
          m_sbtmvpSubPuDerived[sbtmvpSubPuDerivedIdx] = 1/*first refine stage*/;
          int bdofDeltaMvSubPuIdx = (xx >> BDOF_SUBPU_DIM_LOG2) + (yy >> BDOF_SUBPU_DIM_LOG2) * BDOF_SUBPU_STRIDE;
          m_bdofSubPuMvBuf[sbtmvpSubPuDerivedIdx] = m_bdofSubPuMvOffset[bdofDeltaMvSubPuIdx];
          sbtmvpSubPuDerivedIdx++;
        }
        sbtmvpSubPuDerivedIdx += sbtmvpSubPuDerivedIncrColumn;
      }
    }
    else
    {
      for (int yy = 0; yy < subPu.lheight(); yy += AFFINE_SUBPU_DIM)
      {
        for (int xx = 0; xx < subPu.lwidth(); xx += AFFINE_SUBPU_DIM)
        {
          m_sbtmvpSubPuDerived[sbtmvpSubPuDerivedIdx] = 1/*first refine stage*/;
          sbtmvpSubPuDerivedIdx++;
        }
        sbtmvpSubPuDerivedIdx += sbtmvpSubPuDerivedIncrColumn;
      }
    }
  }
  subPu.bdmvrRefine = false;
  pu.availableBdofRefinedMv = AFFINE_SUBPU_BDOF_NOT_APPLY;
#if JVET_AG0098_AMVP_WITH_SBTMVP
  if (pu.mergeType != MergeType::SUBPU_ATMVP && !pu.amvpSbTmvpFlag)
#else
  if (pu.mergeType != MergeType::SUBPU_ATMVP)
#endif
  {
    pu.cu->affine = isAffine;
    CHECK(m_doAffineSubPuBdof == false, "this is not possible");
#if INTER_LIC && JVET_AG0276_NLIC
    if (pu.cu->altLMFlag)
    {
      for (int comp = 0; comp < MAX_NUM_COMPONENT; comp++)
      {
        ComponentID compID = (ComponentID)comp;
        if (!luma && isLuma(compID))
        {
          continue;
        }
        if (!chroma && isChroma(compID))
        {
          continue;
        }

        int scale = pu.cu->altLMParaUnit.scale[comp];
        int shift = 5;
        int offset = pu.cu->altLMParaUnit.offset[comp];
        predBuf.bufs[comp].linearTransform(scale, shift, offset, true, pu.cu->slice->clpRng(compID));
      }
    }
#endif
    return;
  }
#if JVET_AG0098_AMVP_WITH_SBTMVP
  }
#endif
  }
#endif
  // join sub-pus containing the same motion
  bool verMC = puSize.height > puSize.width;
  int  fstStart = (!verMC ? puPos.y : puPos.x);
  int  secStart = (!verMC ? puPos.x : puPos.y);
  int  fstEnd = (!verMC ? puPos.y + puSize.height : puPos.x + puSize.width);
  int  secEnd = (!verMC ? puPos.x + puSize.width : puPos.y + puSize.height);
  int  fstStep = (!verMC ? puHeight : puWidth);
  int  secStep = (!verMC ? puWidth : puHeight);

  bool scaled = pu.cu->slice->getRefPic( REF_PIC_LIST_0, 0 )->isRefScaled( pu.cs->sps, pu.cs->pps ) || ( pu.cs->slice->getSliceType() == B_SLICE ? pu.cu->slice->getRefPic( REF_PIC_LIST_1, 0 )->isRefScaled( pu.cs->sps, pu.cs->pps ) : false );

#if MULTI_PASS_DMVR_EXTENSION
  int sbtmvpSubPuDerivedIdx = 0;
  const int sbtmvpSubPuDerivedInc1 = (verMC ? (puHeight >> AFFINE_SUBPU_DIM_LOG2) * AFFINE_SUBPU_STRIDE : (puWidth >> AFFINE_SUBPU_DIM_LOG2));
  const int sbtmvpSubPuDerivedInc2 = (verMC ? (puWidth >> AFFINE_SUBPU_DIM_LOG2) - (puSize.height >> AFFINE_SUBPU_DIM_LOG2) * AFFINE_SUBPU_STRIDE : AFFINE_SUBPU_STRIDE - (puSize.width >> AFFINE_SUBPU_DIM_LOG2));
#endif
  for (int fstDim = fstStart; fstDim < fstEnd; fstDim += fstStep)
  {
    for (int secDim = secStart; secDim < secEnd; secDim += secStep)
    {
      int x = !verMC ? secDim : fstDim;
      int y = !verMC ? fstDim : secDim;
      const MotionInfo &curMi = pu.getMotionInfo(Position{ x, y });

      int length = secStep;
      int later  = secDim + secStep;

#if MULTI_PASS_DMVR_EXTENSION
      if (m_sbtmvpSubPuDerived[sbtmvpSubPuDerivedIdx] == 1)
      {
        sbtmvpSubPuDerivedIdx += sbtmvpSubPuDerivedInc1;
        continue;
      }
      sbtmvpSubPuDerivedIdx += sbtmvpSubPuDerivedInc1;
#endif
      while (later < secEnd)
      {
#if MULTI_PASS_DMVR_EXTENSION
        if (m_sbtmvpSubPuDerived[sbtmvpSubPuDerivedIdx] == 1)
        {
          break;
        }
#endif
        const MotionInfo &laterMi = !verMC ? pu.getMotionInfo(Position{ later, fstDim }) : pu.getMotionInfo(Position{ fstDim, later });
        if (!scaled && laterMi == curMi)
        {
          length += secStep;
        }
        else
        {
          break;
        }
        later += secStep;
#if MULTI_PASS_DMVR_EXTENSION
        sbtmvpSubPuDerivedIdx += sbtmvpSubPuDerivedInc1;
#endif
      }
      int dx = !verMC ? length : puWidth;
      int dy = !verMC ? puHeight : length;

      subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(x, y, dx, dy)));
      subPu = curMi;
      PelUnitBuf subPredBuf = predBuf.subBuf(UnitAreaRelative(pu, subPu));
      subPu.mmvdEncOptMode  = 0;
      motionCompensation(subPu, subPredBuf, eRefPicList, luma, chroma, nullptr, true);
      secDim = later - secStep;
    }
#if MULTI_PASS_DMVR_EXTENSION
    sbtmvpSubPuDerivedIdx += sbtmvpSubPuDerivedInc2;
#endif
  }

  pu.cu->affine = isAffine;
}


#if MULTI_PASS_DMVR_EXTENSION
bool InterPrediction::xGetSubPuGroupArea2D(PredictionUnit& pu, PredictionUnit& subPu, uint8_t* sbtmvpSubPuDerivedPtr, Position& subPuStartPos)
{
  if (xGetSubPuGroupAreaStartPos(pu, subPuStartPos, sbtmvpSubPuDerivedPtr) == false)
  {
    return false;
  }
  Position incRightDirPos, incBottomDirPos;
  SizeType subPuWidth = AFFINE_SUBPU_DIM, subPuHeight = AFFINE_SUBPU_DIM, preWidth = 0, preHeight = 0;
  const MotionInfo &wwMi = pu.getMotionInfo(subPuStartPos);
  const int maxSubPuWidth = pu.lwidth() - (subPuStartPos.x - pu.lumaPos().x);
  const int maxSubPuHeight = pu.lheight() - (subPuStartPos.y - pu.lumaPos().y);
  const int subPuDerivedStartIdx = ((subPuStartPos.x - pu.lumaPos().x) >> AFFINE_SUBPU_DIM_LOG2) + ((subPuStartPos.y - pu.lumaPos().y) >> AFFINE_SUBPU_DIM_LOG2) * AFFINE_SUBPU_STRIDE;
  bool incrR = true, incrB = true, incrBR = true;
  int subPuDerivedRightDirIdx = -1;

  while ((subPuWidth > preWidth) || (subPuHeight > preHeight))
  {
    preWidth = subPuWidth;
    preHeight = subPuHeight;

    // test increase right dir
    if( incrR )
    {
      if (subPuWidth == maxSubPuWidth)
      {
        incrR = false;
      }
      else
      {
        subPuDerivedRightDirIdx = subPuDerivedStartIdx + (subPuWidth >> AFFINE_SUBPU_DIM_LOG2);
        incRightDirPos          = subPuStartPos.offset(subPuWidth, 0);
        for (int posOffsetY = 0; posOffsetY < subPuHeight; posOffsetY += AFFINE_SUBPU_DIM)
        {
          if (m_sbtmvpSubPuDerived[subPuDerivedRightDirIdx] > 0)
          {
            incrR = false;
            break;
          }
#if JVET_AG0098_AMVP_WITH_SBTMVP
          if (xCheckIdenticalMotionInfo(wwMi, pu.getMotionInfo(incRightDirPos.offset(0, posOffsetY)), pu.amvpSbTmvpFlag ? MergeType::SUBPU_ATMVP : pu.mergeType) == false)
#else
          if (xCheckIdenticalMotionInfo(wwMi, pu.getMotionInfo(incRightDirPos.offset(0, posOffsetY)), pu.mergeType) == false)
#endif
          {
            incrR = false;
            break;
          }
          subPuDerivedRightDirIdx += AFFINE_SUBPU_STRIDE;
        }
      }
    }

    // test increase bottom dir
    if( incrB )
    {
      if (subPuHeight == maxSubPuHeight)
      {
        incrB = false;
      }
      else
      {
        int subPuDerivedBottomDirIdx = subPuDerivedStartIdx + (subPuHeight >> AFFINE_SUBPU_DIM_LOG2) * AFFINE_SUBPU_STRIDE;
        incBottomDirPos          = subPuStartPos.offset(0, subPuHeight);
        for (int posOffsetX = 0; posOffsetX < subPuWidth; posOffsetX += AFFINE_SUBPU_DIM)
        {
          if (m_sbtmvpSubPuDerived[subPuDerivedBottomDirIdx] > 0)
          {
            incrB = false;
            break;
          }
#if JVET_AG0098_AMVP_WITH_SBTMVP
          if (xCheckIdenticalMotionInfo(wwMi, pu.getMotionInfo(incBottomDirPos.offset(posOffsetX, 0)), pu.amvpSbTmvpFlag ? MergeType::SUBPU_ATMVP : pu.mergeType) == false)
#else
          if (xCheckIdenticalMotionInfo(wwMi, pu.getMotionInfo(incBottomDirPos.offset(posOffsetX, 0)), pu.mergeType) == false)
#endif
          {
            incrB = false;
            break;
          }
          subPuDerivedBottomDirIdx += 1;
        }
      }
    }

    // test increase bottom-right dir
    if( incrBR )
    {
      if( !incrR || !incrB )
      {
        incrBR = false;
      }
      else
      {
        CHECK( subPuDerivedRightDirIdx < 0, "Incorrect index" );

        if (m_sbtmvpSubPuDerived[subPuDerivedRightDirIdx] > 0)
        {
          incrBR = false;
        }
        else
        {
#if JVET_AG0098_AMVP_WITH_SBTMVP
          incrBR = xCheckIdenticalMotionInfo(wwMi, pu.getMotionInfo(subPuStartPos.offset(subPuWidth, subPuHeight)), pu.amvpSbTmvpFlag ? MergeType::SUBPU_ATMVP : pu.mergeType);
#else
          incrBR = xCheckIdenticalMotionInfo(wwMi, pu.getMotionInfo(subPuStartPos.offset(subPuWidth, subPuHeight)), pu.mergeType);
#endif
        }
      }
    }

    if( incrR && incrB && incrBR )
    {
      subPuWidth += AFFINE_SUBPU_DIM;
      subPuHeight += AFFINE_SUBPU_DIM;
    }
    else
    {
      if (pu.lheight() > pu.lwidth())
      {
        if( incrB )
        {
          subPuHeight += AFFINE_SUBPU_DIM;
        }
        else if( incrR )
        {
          subPuWidth += AFFINE_SUBPU_DIM;
        }
      }
      else
      {
        if( incrR )
        {
          subPuWidth += AFFINE_SUBPU_DIM;
        }
        else if( incrB )
        {
          subPuHeight += AFFINE_SUBPU_DIM;
        }
      }
    }
  }
  if (BDOF_SUBPU_DIM > AFFINE_SUBPU_DIM)
  {
    if (subPuWidth > BDOF_SUBPU_DIM)
    {
      subPuWidth >>= BDOF_SUBPU_DIM_LOG2;
      subPuWidth <<= BDOF_SUBPU_DIM_LOG2;
    }
    if (subPuHeight > BDOF_SUBPU_DIM)
    {
      subPuHeight >>= BDOF_SUBPU_DIM_LOG2;
      subPuHeight <<= BDOF_SUBPU_DIM_LOG2;
    }
  }
#if INTER_RM_SIZE_CONSTRAINTS && MULTI_PASS_DMVR_EXTENSION
  if (subPuWidth > 8)
  {
    subPuWidth >>= 3;
    subPuWidth <<= 3;
  }
  if (subPuHeight > 8)
  {
    subPuHeight >>= 3;
    subPuHeight <<= 3;
  }
#endif
  subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(subPuStartPos, Size(subPuWidth, subPuHeight))));
  subPu = wwMi;
  return true;
}
bool InterPrediction::xGetSubPuGroupAreaStartPos(PredictionUnit& pu, Position& subPuStartPos, uint8_t* sbtmvpSubPuDerivedPtr)
{
  if (pu.lheight() > pu.lwidth())
  {
    const int subPuDerivedIdxIncr1 = AFFINE_SUBPU_STRIDE;
    const int subPuDerivedIdxIncr2 = 1 - (pu.lheight() >> AFFINE_SUBPU_DIM_LOG2) * AFFINE_SUBPU_STRIDE;
    const int xStartIdx = subPuStartPos.x - pu.lumaPos().x;
    int subPuDerivedIdx = (xStartIdx >> AFFINE_SUBPU_DIM_LOG2);
    for (int curX = xStartIdx; curX < pu.lwidth(); curX += AFFINE_SUBPU_DIM)
    {
      for (int curY = 0; curY < pu.lheight(); curY += AFFINE_SUBPU_DIM)
      {
        if (m_sbtmvpSubPuDerived[subPuDerivedIdx] > 0 )
        {
          subPuDerivedIdx += subPuDerivedIdxIncr1;
          continue;
        }
        subPuStartPos = pu.lumaPos().offset(curX, curY);
#if JVET_AG0098_AMVP_WITH_SBTMVP
        if (pu.mergeType == MergeType::SUBPU_ATMVP || pu.amvpSbTmvpFlag)
#else
        if (pu.mergeType == MergeType::SUBPU_ATMVP)
#endif
        {
          const MotionInfo &tmpMi = pu.getMotionInfo(subPuStartPos);
          const WPScalingParam *wp0 = pu.cu->slice->getWpScaling( REF_PIC_LIST_0, tmpMi.refIdx[0] );
          const WPScalingParam *wp1 = pu.cu->slice->getWpScaling( REF_PIC_LIST_1, tmpMi.refIdx[1] );
          const bool isResamplingPossible = pu.cs->sps->getRprEnabledFlag();
          const bool ref0IsScaled = tmpMi.refIdx[0] < 0 || tmpMi.refIdx[0] >= MAX_NUM_REF
            ? false
            : isResamplingPossible && pu.cu->slice->getRefPic( REF_PIC_LIST_0, tmpMi.refIdx[0] )->isRefScaled( pu.cs->sps, pu.cs->pps );
          const bool ref1IsScaled = tmpMi.refIdx[1] < 0 || tmpMi.refIdx[1] >= MAX_NUM_REF
            ? false
            : isResamplingPossible && pu.cu->slice->getRefPic( REF_PIC_LIST_1, tmpMi.refIdx[1] )->isRefScaled( pu.cs->sps, pu.cs->pps );
#if JVET_AJ0097_BDOF_LDB
          bool bioLDB = PU::isBiPredFromSameDirUnEqDistPoc(pu, false, tmpMi.refIdx[0], tmpMi.refIdx[1]) && !pu.cu->geoFlag;
#endif
          if (tmpMi.isInter && tmpMi.interDir == 3 && tmpMi.refIdx[0] >= 0 && tmpMi.refIdx[1] >= 0
#if JVET_AJ0097_BDOF_LDB
              && (pu.cu->slice->getPairEqualPocDist(tmpMi.refIdx[0], tmpMi.refIdx[1]) || bioLDB)
#else
              && pu.cu->slice->getPairEqualPocDist(tmpMi.refIdx[0], tmpMi.refIdx[1])
#endif
              && !WPScalingParam::isWeighted( wp0 ) && !WPScalingParam::isWeighted( wp1 ) && !ref0IsScaled && !ref1IsScaled)
          {
            return true;
          }
        }
        else
        {
          return true;
        }
        m_sbtmvpSubPuDerived[subPuDerivedIdx] = 99; // this is to mark the subblock not meet the BDOF condition
        subPuDerivedIdx += subPuDerivedIdxIncr1;
      }
      subPuDerivedIdx += subPuDerivedIdxIncr2;
    }
  }
  else
  {
    const int subPuDerivedIdxIncr1 = 1;
    const int subPuDerivedIdxIncr2 = AFFINE_SUBPU_STRIDE - (pu.lwidth() >> AFFINE_SUBPU_DIM_LOG2);
    const int yStartIdx = subPuStartPos.y - pu.lumaPos().y;
    int subPuDerivedIdx = (yStartIdx >> AFFINE_SUBPU_DIM_LOG2) * AFFINE_SUBPU_STRIDE;
    for (int curY = yStartIdx; curY < pu.lheight(); curY += AFFINE_SUBPU_DIM)
    {
      for (int curX = 0; curX < pu.lwidth(); curX += AFFINE_SUBPU_DIM)
      {
        if (m_sbtmvpSubPuDerived[subPuDerivedIdx] > 0)
        {
          subPuDerivedIdx += subPuDerivedIdxIncr1;
          continue;
        }
        subPuStartPos = pu.lumaPos().offset(curX, curY);
#if JVET_AG0098_AMVP_WITH_SBTMVP
        if (pu.mergeType == MergeType::SUBPU_ATMVP || pu.amvpSbTmvpFlag)
#else
        if (pu.mergeType == MergeType::SUBPU_ATMVP)
#endif
        {
          const MotionInfo &tmpMi = pu.getMotionInfo(subPuStartPos);
          const WPScalingParam *wp0 = pu.cu->slice->getWpScaling( REF_PIC_LIST_0, tmpMi.refIdx[0] );
          const WPScalingParam *wp1 = pu.cu->slice->getWpScaling( REF_PIC_LIST_1, tmpMi.refIdx[1] );
          const bool isResamplingPossible = pu.cs->sps->getRprEnabledFlag();
          const bool ref0IsScaled = tmpMi.refIdx[0] < 0 || tmpMi.refIdx[0] >= MAX_NUM_REF
            ? false
            : isResamplingPossible && pu.cu->slice->getRefPic( REF_PIC_LIST_0, tmpMi.refIdx[0] )->isRefScaled( pu.cs->sps, pu.cs->pps );
          const bool ref1IsScaled = tmpMi.refIdx[1] < 0 || tmpMi.refIdx[1] >= MAX_NUM_REF
            ? false
            : isResamplingPossible && pu.cu->slice->getRefPic( REF_PIC_LIST_1, tmpMi.refIdx[1] )->isRefScaled( pu.cs->sps, pu.cs->pps );
#if JVET_AJ0097_BDOF_LDB
          bool bioLDB = PU::isBiPredFromSameDirUnEqDistPoc(pu, false, tmpMi.refIdx[0], tmpMi.refIdx[1]) && !pu.cu->geoFlag;
#endif
          if (tmpMi.isInter && tmpMi.interDir == 3 && tmpMi.refIdx[0] >= 0 && tmpMi.refIdx[1] >= 0
#if JVET_AJ0097_BDOF_LDB
              && (pu.cu->slice->getPairEqualPocDist(tmpMi.refIdx[0], tmpMi.refIdx[1]) || bioLDB)
#else
              && pu.cu->slice->getPairEqualPocDist(tmpMi.refIdx[0], tmpMi.refIdx[1])
#endif
              && !WPScalingParam::isWeighted( wp0 ) && !WPScalingParam::isWeighted( wp1 ) && !ref0IsScaled && !ref1IsScaled)
          {
            return true;
          }
        }
        else
        {
          return true;
        }
        m_sbtmvpSubPuDerived[subPuDerivedIdx] = 99; // this is to mark the subblock not meet the BDOF condition
        subPuDerivedIdx += subPuDerivedIdxIncr1;
      }
      subPuDerivedIdx += subPuDerivedIdxIncr2;
    }
  }
  return false;
}
bool InterPrediction::xCheckIdenticalMotionInfo(MotionInfo orgMotionInfo, MotionInfo targetMotionInfo, MergeType puMergeType)
{
  if (puMergeType == MergeType::SUBPU_ATMVP)
  {
    if (targetMotionInfo.interDir != 3)
    {
      return false;
    }
    if (orgMotionInfo.refIdx[0] != targetMotionInfo.refIdx[0] ||
        orgMotionInfo.refIdx[1] != targetMotionInfo.refIdx[1])
    {
      return false;
    }
  }
  if (orgMotionInfo.mv[0] != targetMotionInfo.mv[0] ||
      orgMotionInfo.mv[1] != targetMotionInfo.mv[1])
  {
    return false;
  }
  return true;
}
#endif

#if !MULTI_PASS_DMVR_EXTENSION
void InterPrediction::xSubPuBio(PredictionUnit &pu, PelUnitBuf &predBuf, const RefPicList &eRefPicList,
                                PelUnitBuf *yuvDstTmp)
{
  // compute the location of the current PU
  Position puPos = pu.lumaPos();
  Size puSize = pu.lumaSize();

#if JVET_J0090_MEMORY_BANDWITH_MEASURE
  JVET_J0090_SET_CACHE_ENABLE(true);
  int mvShift = (MV_FRACTIONAL_BITS_INTERNAL);
  for (int k = 0; k < NUM_REF_PIC_LIST_01; k++)
  {
    RefPicList refId = (RefPicList)k;
    const Picture* refPic = pu.cu->slice->getRefPic(refId, pu.refIdx[refId]);
    for (int compID = 0; compID < MAX_NUM_COMPONENT; compID++)
    {
      Mv cMv = pu.mv[refId];
      int mvshiftTemp = mvShift + getComponentScaleX((ComponentID)compID, pu.chromaFormat);
#if IF_12TAP
      int filtersize = (compID == (COMPONENT_Y)) ? (pu.cu->imv == IMV_HPEL ? NTAPS_LUMA : NTAPS_LUMA_12TAP) : NTAPS_CHROMA_6TAP;
#else
      int filtersize = (compID == (COMPONENT_Y)) ? NTAPS_LUMA : NTAPS_CHROMA;
#endif
      cMv += Mv(-(((filtersize >> 1) - 1) << mvshiftTemp), -(((filtersize >> 1) - 1) << mvshiftTemp));
      bool wrapRef = false;
      if ( pu.cu->slice->getRefPic(refId, pu.refIdx[refId])->isWrapAroundEnabled(pu.cs->sps, pu.cs->pps ) )
      {
        wrapRef = wrapClipMv(cMv, pu.blocks[0].pos(), pu.blocks[0].size(), pu.cs->sps, pu.cs->pps);
      }
      else
      {
        clipMv(cMv, pu.lumaPos(), pu.lumaSize(), *pu.cs->sps, *pu.cs->pps);
      }

      int width = predBuf.bufs[compID].width + (filtersize - 1);
      int height = predBuf.bufs[compID].height + (filtersize - 1);

      CPelBuf refBuf;
      Position recOffset = pu.blocks[compID].pos().offset(cMv.getHor() >> mvshiftTemp, cMv.getVer() >> mvshiftTemp);
      refBuf = refPic->getRecoBuf(CompArea((ComponentID)compID, pu.chromaFormat, recOffset, pu.blocks[compID].size()), wrapRef);

      JVET_J0090_SET_REF_PICTURE(refPic, (ComponentID)compID);
      for (int row = 0; row < height; row++)
      {
        for (int col = 0; col < width; col++)
        {
          JVET_J0090_CACHE_ACCESS(((Pel *)refBuf.buf) + row * refBuf.stride + col, __FILE__, __LINE__);
        }
      }
    }
  }
  JVET_J0090_SET_CACHE_ENABLE(false);
#endif
  PredictionUnit subPu;

  subPu.cs             = pu.cs;
  subPu.cu             = pu.cu;
  subPu.mergeType      = pu.mergeType;
  subPu.mmvdMergeFlag  = pu.mmvdMergeFlag;
  subPu.mmvdEncOptMode = pu.mmvdEncOptMode;
  subPu.mergeFlag      = pu.mergeFlag;
  subPu.ciipFlag       = pu.ciipFlag;
  subPu.refIdx[0]      = pu.refIdx[0];
  subPu.refIdx[1]      = pu.refIdx[1];
#if MULTI_HYP_PRED
  subPu.numAddHyps = 0;
#endif
#if JVET_AG0098_AMVP_WITH_SBTMVP
  subPu.amvpSbTmvpFlag = pu.amvpSbTmvpFlag;
#endif
#if INTER_LIC
  subPu.mergeOppositeLic = pu.mergeOppositeLic;
#endif
  int  fstStart = puPos.y;
  int  secStart = puPos.x;
  int  fstEnd = puPos.y + puSize.height;
  int  secEnd = puPos.x + puSize.width;
  int  fstStep = std::min((int)MAX_BDOF_APPLICATION_REGION, (int)puSize.height);
  int  secStep = std::min((int)MAX_BDOF_APPLICATION_REGION, (int)puSize.width);
  for (int fstDim = fstStart; fstDim < fstEnd; fstDim += fstStep)
  {
    for (int secDim = secStart; secDim < secEnd; secDim += secStep)
    {
      int x = secDim;
      int y = fstDim;
      int dx = secStep;
      int dy = fstStep;

      const MotionInfo &curMi = pu.getMotionInfo(Position{ x, y });

      subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(x, y, dx, dy)));
      subPu = curMi;
      PelUnitBuf subPredBuf = predBuf.subBuf(UnitAreaRelative(pu, subPu));

      if (yuvDstTmp)
      {
        PelUnitBuf subPredBufTmp = yuvDstTmp->subBuf(UnitAreaRelative(pu, subPu));
        motionCompensation(subPu, subPredBuf, eRefPicList, true, true, &subPredBufTmp, false);
      }
      else
      {
        motionCompensation(subPu, subPredBuf, eRefPicList);
      }
    }
  }
  JVET_J0090_SET_CACHE_ENABLE(true);
}
#endif

#if MULTI_PASS_DMVR
void InterPrediction::xPredInterUni(const PredictionUnit& pu, const RefPicList& eRefPicList, PelUnitBuf& pcYuvPred,
                                    const bool bi, const bool bioApplied, const bool luma, const bool chroma,
#if SPEEDUP_BDOF_BILINEAR_MC
                                    const bool isBdofMvRefine, const bool useSmallFilter)
#else
                                    const bool isBdofMvRefine)
#endif
#else
void InterPrediction::xPredInterUni(const PredictionUnit &pu, const RefPicList &eRefPicList, PelUnitBuf &pcYuvPred,
                                    const bool bi, const bool bioApplied, const bool luma, const bool chroma)
#endif
{
  const SPS &sps = *pu.cs->sps;

  int  refIdx = pu.refIdx[eRefPicList];
  Mv mv[3];
  bool isIBC = false;


#if !INTER_RM_SIZE_CONSTRAINTS
#if !ENABLE_OBMC && !MULTI_PASS_DMVR_EXTENSION && !JVET_AA0096_MC_BOUNDARY_PADDING
  CHECK( !CU::isIBC( *pu.cu ) && pu.lwidth() == 4 && pu.lheight() == 4, "invalid 4x4 inter blocks" );
#endif
#endif

  if (CU::isIBC(*pu.cu))
  {
    isIBC = true;
  }
  if( pu.cu->affine )
  {
    CHECK(refIdx < 0, "refIdx incorrect.");

    mv[0] = pu.mvAffi[eRefPicList][0];
    mv[1] = pu.mvAffi[eRefPicList][1];
    mv[2] = pu.mvAffi[eRefPicList][2];
  }
  else
  {
    mv[0] = pu.mv[eRefPicList];
  }

  if( !pu.cu->affine )
  {
    if (!isIBC && pu.cu->slice->getRefPic(eRefPicList, refIdx)->isRefScaled(pu.cs->sps, pu.cs->pps) == false)
    {
      if( !pu.cs->pps->getWrapAroundEnabledFlag() )
      {
#if JVET_AA0096_MC_BOUNDARY_PADDING
        if (bioApplied)
        {
          clipMv(mv[0], pu.lumaPos().offset(-(BIO_EXTEND_SIZE + 1), -(BIO_EXTEND_SIZE + 1)), pu.lumaSize(), sps,
                 *pu.cs->pps);
        }
        else
        {
          clipMv(mv[0], pu.lumaPos(), pu.lumaSize(), sps, *pu.cs->pps);
        }
#else
        clipMv( mv[0], pu.cu->lumaPos(), pu.cu->lumaSize(), sps, *pu.cs->pps );
#endif
      }
    }
  }

  for( uint32_t comp = COMPONENT_Y; comp < pcYuvPred.bufs.size() && comp <= m_maxCompIDToPred; comp++ )
  {
    const ComponentID compID = ComponentID( comp );
    if (compID == COMPONENT_Y && !luma)
    {
      if ( pu.cu->affine )
      {
        CHECK(bioApplied, "BIO is not allowed with affine");
#if INTER_LIC
        m_iRefListIdx = eRefPicList;
#endif
        bool genChromaMv = (pu.interDir == 3);
#if JVET_Z0136_OOB
        xPredAffineBlk(compID, pu, pu.cu->slice->getRefPic(eRefPicList, refIdx)->unscaledPic, mv, pcYuvPred, bi, pu.cu->slice->clpRng(compID), eRefPicList, genChromaMv, pu.cu->slice->getScalingRatio(eRefPicList, refIdx));
#else
        xPredAffineBlk(compID, pu, pu.cu->slice->getRefPic(eRefPicList, refIdx)->unscaledPic, mv, pcYuvPred, bi,

                       pu.cu->slice->clpRng(compID), genChromaMv, pu.cu->slice->getScalingRatio(eRefPicList, refIdx));
#endif
      }
      continue;
    }
    if (compID != COMPONENT_Y && !chroma)
    {
      continue;
    }
#if MULTI_PASS_DMVR
#if INTER_LIC
    if (compID != COMPONENT_Y && bioApplied && isBdofMvRefine && pu.cu->licFlag == false)
#else
    if (compID != COMPONENT_Y && bioApplied && isBdofMvRefine)
#endif
    {
      continue;
    }
#endif
    if ( pu.cu->affine )
    {
      CHECK(bioApplied, "BIO is not allowed with affine");
#if INTER_LIC
      m_iRefListIdx = eRefPicList;
#endif
      bool genChromaMv = (!luma && chroma && compID == COMPONENT_Cb && ((pu.interDir != 3)));
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG && GPM_EXTENSION
      if (pu.cu->licInheritPara)
      {
        CHECK(!pu.cu->licFlag, "LIC flag should be true");
        pu.cu->licFlag = false;
      }
#endif
#if JVET_Z0136_OOB
      xPredAffineBlk(compID, pu, pu.cu->slice->getRefPic(eRefPicList, refIdx)->unscaledPic, mv, pcYuvPred, bi, pu.cu->slice->clpRng(compID), eRefPicList, genChromaMv, pu.cu->slice->getScalingRatio(eRefPicList, refIdx));
#else
      xPredAffineBlk(compID, pu, pu.cu->slice->getRefPic(eRefPicList, refIdx)->unscaledPic, mv, pcYuvPred, bi,

                     pu.cu->slice->clpRng(compID), genChromaMv, pu.cu->slice->getScalingRatio(eRefPicList, refIdx));
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG && GPM_EXTENSION
      if (pu.cu->licInheritPara)
      {
        const ClpRng& clpRng = pu.cu->slice->clpRng(compID);
        bool nonTrivialModel = pu.cu->licFlag && (pu.cu->licScale[m_iRefListIdx][compID] != 32 || pu.cu->licOffset[m_iRefListIdx][compID] != 0);
        if (nonTrivialModel && !(pu.cs->sps->getRprEnabledFlag() && pu.cu->slice->getRefPic(eRefPicList, refIdx)->isRefScaled(pu.cs->sps, pu.cs->pps) )&& !m_isAddHypMC)
        {
          if (bi)
          {
            const int biShift = IF_INTERNAL_PREC - clpRng.bd;
            const Pel biOffset = -IF_INTERNAL_OFFS;
            pcYuvPred.bufs[compID].toLast(clpRng);
            pcYuvPred.bufs[compID].linearTransform(pu.cu->licScale[m_iRefListIdx][compID], m_licShift, pu.cu->licOffset[m_iRefListIdx][compID], true, clpRng);
            pcYuvPred.bufs[compID].linearTransform(1, -biShift, biOffset, false, clpRng);
          }
          else
          {
            pcYuvPred.bufs[compID].linearTransform(pu.cu->licScale[m_iRefListIdx][compID], m_licShift, pu.cu->licOffset[m_iRefListIdx][compID], true, clpRng);
          }
        }
        pu.cu->licFlag = true;
      }
#endif
    }
    else
    {
#if INTER_LIC || (INTRA_OBMC && JVET_AC0112_IBC_LIC)
      m_iRefListIdx = eRefPicList;
#endif
      if (isIBC)
      {
        xPredInterBlk(compID, pu, pu.cu->slice->getPic(), mv[0], pcYuvPred, bi, pu.cu->slice->clpRng(compID),
                      bioApplied, isIBC, eRefPicList);
      }
      else
      {
        xPredInterBlk(compID, pu, pu.cu->slice->getRefPic(eRefPicList, refIdx)->unscaledPic, mv[0], pcYuvPred, bi,
                      pu.cu->slice->clpRng(compID), bioApplied, isIBC,
                      pu.cu->slice->getScalingRatio(eRefPicList, refIdx), false, nullptr, 0,
#if SPEEDUP_BDOF_BILINEAR_MC && MULTI_PASS_DMVR
                      isLuma(compID) && bioApplied ? m_filteredBlockTmp[2 + eRefPicList][compID] : nullptr
                     , (comp == COMPONENT_Y && useSmallFilter && bioApplied));
#else
                      isLuma(compID) && bioApplied ? m_filteredBlockTmp[2 + eRefPicList][compID] : nullptr);
#endif
      }
    }
  }
}

#if MULTI_PASS_DMVR
#if MULTI_PASS_DMVR_EXTENSION
void InterPrediction::xPredInterBiSubPuBDOF(PredictionUnit& pu, PelUnitBuf& pcYuvPred, const bool luma, const bool chroma, const bool isSubPu)
#else
void InterPrediction::xPredInterBiSubPuBDOF(PredictionUnit& pu, PelUnitBuf& pcYuvPred, const bool luma, const bool chroma)
#endif
{
  const Slice& slice = *pu.cs->slice;
  bool bioApplied = true;
  // common variable for all subPu
  const bool lumaOnly = (luma && !chroma), chromaOnly = (!luma && chroma);
#if MULTI_PASS_DMVR_EXTENSION
  int scaleBDOF = 2;
  if (pu.lumaSize().width * pu.lumaSize().height < BDOF_SUBPU_AREA_THRESHOLD1)
  {
    scaleBDOF = 1;
  }
  if (isSubPu)
  {
    scaleBDOF = 2;
  }
  const int bioDy = std::min<int>(pu.lumaSize().height, BDOF_SUBPU_DIM * scaleBDOF);
  const int bioDx = std::min<int>(pu.lumaSize().width,  BDOF_SUBPU_DIM * scaleBDOF);
#else
  const int bioDy = std::min<int>(pu.lumaSize().height, BDOF_SUBPU_DIM);
  const int bioDx = std::min<int>(pu.lumaSize().width, BDOF_SUBPU_DIM);
#endif
  CPelUnitBuf srcPred0 = (pu.chromaFormat == ChromaFormat::_400 ?
    CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[0][0], pcYuvPred.Y())) :
    CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[0][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[0][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[0][2], pcYuvPred.Cr())));
  CPelUnitBuf srcPred1 = (pu.chromaFormat == ChromaFormat::_400 ?
    CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[1][0], pcYuvPred.Y())) :
    CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[1][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[1][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[1][2], pcYuvPred.Cr())));
  Position puPos = pu.lumaPos();
  PredictionUnit subPu = pu;
  CHECK(subPu.refIdx[0] < 0, "this is not possible for BDOF");
  CHECK(subPu.refIdx[1] < 0, "this is not possible for BDOF");
  int bioSubPuIdx = 0;
  const int bioSubPuStrideIncr = BDOF_SUBPU_STRIDE - std::max(1, (int)(pu.lumaSize().width >> BDOF_SUBPU_DIM_LOG2));
#if MULTI_PASS_DMVR_EXTENSION
  int bioDx2 = bioDx;
  int bioDy2 = bioDy;
#endif
#if MULTI_PASS_DMVR_EXTENSION
  for (int y = puPos.y, yStart = 0; y < (puPos.y + pu.lumaSize().height); y = y + bioDy2, yStart = yStart + bioDy2)
#else
  for (int y = puPos.y, yStart = 0; y < (puPos.y + pu.lumaSize().height); y = y + bioDy, yStart = yStart + bioDy)
#endif
  {
#if MULTI_PASS_DMVR_EXTENSION
    for (int x = puPos.x, xStart = 0; x < (puPos.x + pu.lumaSize().width); x = x + bioDx2, xStart = xStart + bioDx2)
#else
    for (int x = puPos.x, xStart = 0; x < (puPos.x + pu.lumaSize().width); x = x + bioDx, xStart = xStart + bioDx)
#endif
    {
      Mv bioMv = m_bdofSubPuMvOffset[bioSubPuIdx];
#if MULTI_PASS_DMVR_EXTENSION
      if (isSubPu)
      {
        bioDx2 = bioDx;
        bioDy2 = bioDy;
        while (((x + bioDx2) < (puPos.x + pu.lumaSize().width)) && (m_bdofSubPuMvOffset[bioSubPuIdx] == m_bdofSubPuMvOffset[bioSubPuIdx + (bioDx2 >> BDOF_SUBPU_DIM_LOG2)]))
        {
          bioDx2 += bioDx;
        }
      }
      else
#if INTER_LIC
      if (pu.bdmvrRefine == true && pu.cu->licFlag == false)
#else
      if (pu.bdmvrRefine)
#endif
      {
        bioDx2 = bioDx;
        bioDy2 = bioDy;
        int bdmvrSubPuIdxtemp = (yStart >> DMVR_SUBCU_HEIGHT_LOG2) * DMVR_SUBPU_STRIDE;
        while (((x + bioDx2) <  (puPos.x + pu.lumaSize().width)) &&
               (m_bdofSubPuMvOffse2[bioSubPuIdx] == m_bdofSubPuMvOffse2[bioSubPuIdx + bioDx2/BDOF_SUBPU_DIM]) &&
               (m_bdofSubPuMvOffset[bioSubPuIdx] == m_bdofSubPuMvOffset[bioSubPuIdx + (bioDx2 >> BDOF_SUBPU_DIM_LOG2)])   
              && (!pu.bdmvrRefine || ((xStart >> DMVR_SUBCU_WIDTH_LOG2) == ((xStart + bioDx2) >> DMVR_SUBCU_WIDTH_LOG2))
                || ((m_bdmvrSubPuMvBuf[0][bdmvrSubPuIdxtemp + (xStart >> DMVR_SUBCU_WIDTH_LOG2)] == m_bdmvrSubPuMvBuf[0][bdmvrSubPuIdxtemp + ((xStart + bioDx2) >> DMVR_SUBCU_WIDTH_LOG2)]) 
                  && (m_bdmvrSubPuMvBuf[1][bdmvrSubPuIdxtemp + (xStart >> DMVR_SUBCU_WIDTH_LOG2)] == m_bdmvrSubPuMvBuf[1][bdmvrSubPuIdxtemp + ((xStart + bioDx2) >> DMVR_SUBCU_WIDTH_LOG2)]))
                ))
                
            

        {
          bioDx2 += bioDx;
        }
      }
      else
      {
        bioDx2 = pu.lumaSize().width;
        bioDy2 = pu.lumaSize().height;
      }
      bioDx2 = bioDx;
      bioDy2 = bioDy;
      subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(x, y, bioDx2, bioDy2)));
#else
      subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(x, y, bioDx, bioDy)));
#endif
#if MULTI_PASS_DMVR_EXTENSION
      if (isSubPu)
      {
        subPu.mv[0] = pu.mv[0] + bioMv;
        subPu.mv[1] = pu.mv[1] - bioMv;
      }
      else
#endif
#if INTER_LIC
      if (pu.bdmvrRefine == true && pu.cu->licFlag == false)
#else
      if (pu.bdmvrRefine)
#endif
      {
        const int bdmvrSubPuIdx = (yStart >> DMVR_SUBCU_HEIGHT_LOG2) * DMVR_SUBPU_STRIDE + (xStart >> DMVR_SUBCU_WIDTH_LOG2);
        subPu.mv[0] = m_bdmvrSubPuMvBuf[0][bdmvrSubPuIdx] + bioMv;
        subPu.mv[1] = m_bdmvrSubPuMvBuf[1][bdmvrSubPuIdx] - bioMv;
      }
      else
      {
        subPu.mv[0] = pu.mv[0] + bioMv;
        subPu.mv[1] = pu.mv[1] - bioMv;
      }

      // inter pred to generate buf data
      for (uint32_t refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
      {
        if (subPu.refIdx[refList] < 0)
        {
          continue;
        }
        RefPicList eRefPicList = (refList ? REF_PIC_LIST_1 : REF_PIC_LIST_0);

        CHECK(CU::isIBC(*subPu.cu) && eRefPicList != REF_PIC_LIST_0, "Invalid interdir for ibc mode");
        CHECK(CU::isIBC(*subPu.cu) && subPu.refIdx[refList] != IBC_REF_IDX, "Invalid reference index for ibc mode");
        CHECK((CU::isInter(*subPu.cu) && subPu.refIdx[refList] >= slice.getNumRefIdx(eRefPicList)), "Invalid reference index");

        PelUnitBuf pcMbBuf = (subPu.chromaFormat == ChromaFormat::_400 ?
          PelUnitBuf(subPu.chromaFormat, PelBuf(m_acYuvPred[refList][0], pcYuvPred.Y())) :
          PelUnitBuf(subPu.chromaFormat, PelBuf(m_acYuvPred[refList][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[refList][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[refList][2], pcYuvPred.Cr())));
        pcMbBuf = pcMbBuf.subBuf(UnitAreaRelative(pu, subPu));
#if MULTI_PASS_DMVR_EXTENSION
        bool skipLuma = !pu.bdmvrRefine || ( m_bdofSubPuMvOffse2[bioSubPuIdx].hor == 0 &&  m_bdofSubPuMvOffse2[bioSubPuIdx].ver == 0);
        if (isSubPu)
        {
          skipLuma = bioMv.hor == 0 && bioMv.ver == 0;
        }
        
        if (skipLuma)
#else
        if (bioMv.hor == 0 && bioMv.ver == 0)
#endif
        {
          // only chroma MC
          if (!lumaOnly)
            xPredInterUni(subPu, eRefPicList, pcMbBuf, true, bioApplied, false, chroma, false);
        }
        else
        {
          xPredInterUni(subPu, eRefPicList, pcMbBuf, true, bioApplied, luma, chroma, false);
        }
      }
      // prepare dst sub buf
      PelUnitBuf subYuvPredBuf = pcYuvPred.subBuf(UnitAreaRelative(pu, subPu));
      CPelUnitBuf srcSubPred0 = srcPred0.subBuf(UnitAreaRelative(pu, subPu));
      CPelUnitBuf srcSubPred1 = srcPred1.subBuf(UnitAreaRelative(pu, subPu));
      // generate the dst buf
      {
#if MULTI_PASS_DMVR_EXTENSION
        bool skipLuma = !pu.bdmvrRefine || ( m_bdofSubPuMvOffse2[bioSubPuIdx].hor == 0 &&  m_bdofSubPuMvOffse2[bioSubPuIdx].ver == 0);
        if (isSubPu)
        {
          skipLuma = bioMv.hor == 0 && bioMv.ver == 0;
        }
        if (skipLuma)
#else
        if (bioMv.hor == 0 && bioMv.ver == 0)
#endif
        {
          // only derive chroma prediction
#if JVET_Z0136_OOB
          if (!lumaOnly)
          {
            bool isOOB[2] = { false, false };
            if (pu.interDir == 3)
            {
                isOOB[0] = isMvOOB(subPu.mv[0], subPu.Y().topLeft(), subPu.lumaSize(), subPu.cu->slice->getSPS(),
                                   subPu.cu->slice->getPPS(), pu.cs->mcMask[0], pu.cs->mcMaskChroma[0]);
                isOOB[1] = isMvOOB(subPu.mv[1], subPu.Y().topLeft(), subPu.lumaSize(), subPu.cu->slice->getSPS(),
                                   subPu.cu->slice->getPPS(), pu.cs->mcMask[1], pu.cs->mcMaskChroma[1]);
              xWeightedAverage(false /*isBdofMvRefine*/, 0 /*bdofBlockOffset*/, subPu, srcSubPred0, srcSubPred1,
                               subYuvPredBuf, slice.getSPS()->getBitDepths(), slice.clpRngs(), false, lumaOnly, true,
                               NULL, pu.cs->mcMask, subYuvPredBuf.Y().width, pu.cs->mcMaskChroma,
                               pu.chromaFormat == ChromaFormat::_400 ? 0 : subYuvPredBuf.Cb().width, isOOB);
            }
            else
            {
              xWeightedAverage(false /*isBdofMvRefine*/, 0 /*bdofBlockOffset*/, subPu, srcSubPred0, srcSubPred1,
                               subYuvPredBuf, slice.getSPS()->getBitDepths(), slice.clpRngs(), false, lumaOnly, true,
                               NULL, pu.cs->mcMask, subYuvPredBuf.Y().width, pu.cs->mcMaskChroma,
                               pu.chromaFormat == ChromaFormat::_400 ? 0 : subYuvPredBuf.Cb().width, isOOB);
            }
          }
#else
          if (!lumaOnly)
            xWeightedAverage(false/*isBdofMvRefine*/, 0/*bdofBlockOffset*/, subPu, srcSubPred0, srcSubPred1, subYuvPredBuf, slice.getSPS()->getBitDepths(), slice.clpRngs(), false/*bioApplied*/, lumaOnly, true/*chromaOnly*/, NULL/*yuvPredTmp*/);
#endif
        }
        else
        {
#if JVET_Z0136_OOB
          bool isOOB[2] = { false, false };
          if (pu.interDir == 3)
          {
              isOOB[0] = isMvOOB(subPu.mv[0], subPu.Y().topLeft(), subPu.lumaSize(), subPu.cu->slice->getSPS(),
                                 subPu.cu->slice->getPPS(), pu.cs->mcMask[0], pu.cs->mcMaskChroma[0]);
              isOOB[1] = isMvOOB(subPu.mv[1], subPu.Y().topLeft(), subPu.lumaSize(), subPu.cu->slice->getSPS(),
                                 subPu.cu->slice->getPPS(), pu.cs->mcMask[1], pu.cs->mcMaskChroma[1]);
            xWeightedAverage(false /*isBdofMvRefine*/, 0 /*bdofBlockOffset*/, subPu, srcSubPred0, srcSubPred1,
                             subYuvPredBuf, slice.getSPS()->getBitDepths(), slice.clpRngs(), bioApplied, lumaOnly,
                             chromaOnly, NULL, pu.cs->mcMask, subYuvPredBuf.Y().width, pu.cs->mcMaskChroma,
                             pu.chromaFormat == ChromaFormat::_400 ? 0 : subYuvPredBuf.Cb().width, isOOB
#if MULTI_PASS_DMVR_EXTENSION//
                 ,isSubPu
#endif
            );
          }
          else
          {
            xWeightedAverage(false /*isBdofMvRefine*/, 0 /*bdofBlockOffset*/, subPu, srcSubPred0, srcSubPred1,
                             subYuvPredBuf, slice.getSPS()->getBitDepths(), slice.clpRngs(), bioApplied, lumaOnly,
                             chromaOnly, NULL, pu.cs->mcMask, subYuvPredBuf.Y().width, pu.cs->mcMaskChroma,
                             pu.chromaFormat == ChromaFormat::_400 ? 0 : subYuvPredBuf.Cb().width, isOOB
#if MULTI_PASS_DMVR_EXTENSION//
                 ,isSubPu
#endif
            );
          }
#else
          xWeightedAverage(false/*isBdofMvRefine*/, 0/*bdofBlockOffset*/, subPu, srcSubPred0, srcSubPred1, subYuvPredBuf, slice.getSPS()->getBitDepths(), slice.clpRngs(), bioApplied, lumaOnly, chromaOnly, NULL/*yuvPredTmp*/
#if MULTI_PASS_DMVR_EXTENSION//
                 ,isSubPu
#endif
                 );
#endif
        }
      }
#if MULTI_PASS_DMVR_EXTENSION
      bioSubPuIdx += std::max(1, (bioDx2 >> BDOF_SUBPU_DIM_LOG2));
#else
      bioSubPuIdx += 1;
#endif
    }
    bioSubPuIdx += bioSubPuStrideIncr;
#if MULTI_PASS_DMVR_EXTENSION
    bioSubPuIdx += (std::max (1, bioDy >> BDOF_SUBPU_DIM_LOG2) - 1)  * BDOF_SUBPU_STRIDE;
#endif
  }
}

void InterPrediction::xPredInterBiBDMVR(PredictionUnit& pu, PelUnitBuf& pcYuvPred, const bool luma, const bool chroma, PelUnitBuf* yuvPredTmp /*= NULL*/, const bool isSubPu)
{
  const PPS& pps = *pu.cs->pps;
  const Slice& slice = *pu.cs->slice;
#if !INTER_RM_SIZE_CONSTRAINTS
#if ENABLE_OBMC
  if (pu.cu->isobmcMC == false)
#endif
  CHECK(!pu.cu->affine && pu.refIdx[0] >= 0 && pu.refIdx[1] >= 0 && (pu.lwidth() + pu.lheight() == 12), "invalid 4x8/8x4 bi-predicted blocks");
#endif

  int refIdx0 = pu.refIdx[REF_PIC_LIST_0];
  int refIdx1 = pu.refIdx[REF_PIC_LIST_1];

  const WPScalingParam* wp0 = pu.cs->slice->getWpScaling(REF_PIC_LIST_0, refIdx0);
  const WPScalingParam* wp1 = pu.cs->slice->getWpScaling(REF_PIC_LIST_1, refIdx1);

  bool bioApplied = false;
  if (pu.cs->sps->getBDOFEnabledFlag() && (!pu.cs->picHeader->getBdofDisabledFlag()))
  {
#if MULTI_PASS_DMVR_EXTENSION
    if (pu.cu->affine
#if ENABLE_OBMC
      || pu.cu->isobmcMC
#endif
      )
#else
    if (pu.cu->affine || isSubPu
#if ENABLE_OBMC
      || pu.cu->isobmcMC
#endif
      )
#endif
    {
      bioApplied = false;
    }
    else
    {
      const bool biocheck0 =
        !((WPScalingParam::isWeighted(wp0) || WPScalingParam::isWeighted(wp1)) && slice.getSliceType() == B_SLICE);
      const bool biocheck1 = !(pps.getUseWP() && slice.getSliceType() == P_SLICE);
#if JVET_AJ0097_BDOF_LDB
      bool bioLDB = false;
      if (isSubPu)
      {
        bioLDB = PU::isBiPredFromSameDirUnEqDistPoc(pu, false, pu.refIdx[0], pu.refIdx[1]) && !pu.cu->geoFlag;
      }
      else
      {
        bioLDB = PU::isBiPredFromSameDirUnEqDistPoc(pu) && !pu.cu->geoFlag;
      }
#endif
      if (biocheck0
        && biocheck1
#if JVET_AJ0097_BDOF_LDB
        && (PU::isSimpleSymmetricBiPred(pu) || bioLDB)
#else
        && PU::isSimpleSymmetricBiPred(pu)
#endif
#if !MULTI_PASS_DMVR_EXTENSION
        && (pu.Y().height >= 8)
        && (pu.Y().width >= 8)
        && ((pu.Y().height * pu.Y().width) >= 128)
#endif
        )
      {
        bioApplied = true;
      }
    }
#if JVET_AG0276_NLIC
    if (bioApplied && pu.cu->altLMFlag)
    {
#if INTER_LIC
      if (isSubPu)
      {
        bioApplied = true;
      }
      else
      {
#endif
        bioApplied = false;
#if INTER_LIC
      }
#endif
    }
#endif
    if (bioApplied && pu.ciipFlag)
    {
      bioApplied = false;
    }

    if (bioApplied && pu.cu->smvdMode)
    {
      bioApplied = false;
    }

    if (pu.cu->cs->sps->getUseBcw() && bioApplied && pu.cu->bcwIdx != BCW_DEFAULT)
    {
      bioApplied = false;
    }
  }
  if (pu.mmvdEncOptMode == 2 && pu.mmvdMergeFlag)
  {
    bioApplied = false;
  }
#if ENABLE_OBMC
  if (pu.cu->isobmcMC)
  {
    bioApplied = false;
  }
#endif
#if JVET_AL0081_BDOF_LDB_MV_REFINE
  if (bioApplied && PU::isBiPredFromSameDirUnEqDistPoc(pu) && pu.bdmvrRefine && !isSubPu)
  {
    int bdofIdx = 0, bdofIdxIncr = BDOF_SUBPU_STRIDE - (pu.lwidth() >> BDOF_SUBPU_DIM_LOG2);
    for (int i = 0; i <  pu.lheight(); i += BDOF_SUBPU_DIM)
    {
      for (int j = 0; j < pu.lwidth(); j += BDOF_SUBPU_DIM)
      {
        m_bdofSubPuMvOffset[bdofIdx].setZero();
        m_bdofSubPuMvOffse2[bdofIdx].setZero();
        bdofIdx++;
      }
      bdofIdx += bdofIdxIncr;
    }
    m_bdofMvRefined = true;
    return;
  }
  if (!bioApplied && PU::isBiPredFromSameDirUnEqDistPoc(pu) && pu.bdmvrRefine && !isSubPu)
  {
    int bdofIdx = 0, bdofIdxIncr = BDOF_SUBPU_STRIDE - (pu.lwidth() >> BDOF_SUBPU_DIM_LOG2);
    for (int i = 0; i <  pu.lheight(); i += BDOF_SUBPU_DIM)
    {
      for (int j = 0; j < pu.lwidth(); j += BDOF_SUBPU_DIM)
      {
        m_bdofSubPuMvOffset[bdofIdx].setZero();
        m_bdofSubPuMvOffse2[bdofIdx].setZero();
        bdofIdx++;
      }
      bdofIdx += bdofIdxIncr;
    }
  }
#endif
#if MULTI_PASS_DMVR_EXTENSION
  bool isFirst = true;
  if (isSubPu)
  {
    isFirst = false;
  }
  if (isFirst)
  {
   // Slice* slice = pu.cu->slice;
    bool alwCond = false;
    bool dontGo =  (pu.cu->bcwIdx != BCW_DEFAULT && (yuvPredTmp || (!pu.ciipFlag || alwCond)));
    if ( bioApplied && !dontGo && (pu.refIdx[0] >=0) && (pu.refIdx[1]>=0) && ((pu.lwidth() * pu.lheight() < BDOF_SUBPU_AREA_THRESHOLD16) || pu.lwidth() == 4 || pu.lheight() == 4))
    {
      m_bdofMvRefined = true;
#if GPM_EXTENSION
     if (!m_lumaBdofReady)
     {
#endif
        int bdofIdx = 0, bdofIdxIncr = BDOF_SUBPU_STRIDE - (pu.lwidth() >> BDOF_SUBPU_DIM_LOG2);
        for (int i = 0; i <  pu.lheight(); i += BDOF_SUBPU_DIM)
        {
          for (int j = 0; j < pu.lwidth(); j += BDOF_SUBPU_DIM)
          {
            m_bdofSubPuMvOffset[bdofIdx].setZero();
            m_bdofSubPuMvOffse2[bdofIdx].setZero();
            bdofIdx++;
          }
          bdofIdx += bdofIdxIncr;
        }
#if GPM_EXTENSION
      }
#endif
      return;
    }
  }
#endif
  // common variable for all subPu
  const bool lumaOnly = (luma && !chroma), chromaOnly = (!luma && chroma);
  const int dy = std::min<int>(pu.lumaSize().height, DMVR_SUBCU_HEIGHT);
  const int dx = std::min<int>(pu.lumaSize().width, DMVR_SUBCU_WIDTH);
  CPelUnitBuf srcPred0 = (pu.chromaFormat == ChromaFormat::_400 ?
    CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[0][0], pcYuvPred.Y())) :
    CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[0][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[0][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[0][2], pcYuvPred.Cr())));
  CPelUnitBuf srcPred1 = (pu.chromaFormat == ChromaFormat::_400 ?
    CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[1][0], pcYuvPred.Y())) :
    CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[1][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[1][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[1][2], pcYuvPred.Cr())));
  Position puPos = pu.lumaPos();
  PredictionUnit subPu = pu;

  int subPuIdx = 0;
  const int dmvrSubPuStrideIncr = DMVR_SUBPU_STRIDE - std::max(1, (int)(pu.lumaSize().width >> DMVR_SUBCU_WIDTH_LOG2));
  int length = 0, later = 0;
  int width = pu.lwidth(), height = pu.lheight();
  int subPuIdxColumn = 0;
#if MULTI_PASS_DMVR_EXTENSION
  if (isSubPu)
  {
    subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(puPos.x, puPos.y, width, height)));
    // inter pred to generate buf data
    for (uint32_t refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
    {
      RefPicList eRefPicList = (refList ? REF_PIC_LIST_1 : REF_PIC_LIST_0);
      PelUnitBuf pcMbBuf = (subPu.chromaFormat == ChromaFormat::_400 ?
        PelUnitBuf(subPu.chromaFormat, PelBuf(m_acYuvPred[refList][0], pcYuvPred.Y())) :
        PelUnitBuf(subPu.chromaFormat, PelBuf(m_acYuvPred[refList][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[refList][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[refList][2], pcYuvPred.Cr())));
      pcMbBuf = pcMbBuf.subBuf(UnitAreaRelative(pu, subPu));
      bool isBdofMvRefineSkipChromaMC = (yuvPredTmp == NULL);
      xPredInterUni(subPu, eRefPicList, pcMbBuf, true
#if SPEEDUP_BDOF_BILINEAR_MC
          , bioApplied, luma, chroma, isBdofMvRefineSkipChromaMC, true/*useSmallFilter*/);
#else
          , bioApplied, luma, chroma, isBdofMvRefineSkipChromaMC);
#endif
    }
    PelUnitBuf subYuvPredBuf = pcYuvPred.subBuf(UnitAreaRelative(pu, subPu));
    CPelUnitBuf srcSubPred0 = srcPred0.subBuf(UnitAreaRelative(pu, subPu));
    CPelUnitBuf srcSubPred1 = srcPred1.subBuf(UnitAreaRelative(pu, subPu));
    // generate the dst buf
    const int bioSubPuOffset = 0;
#if JVET_Z0136_OOB  //double check
    bool isOOB[2] = { false, false };
    if (pu.interDir == 3)
    {
        isOOB[0] = isMvOOB(subPu.mv[0], subPu.Y().topLeft(), subPu.lumaSize(), subPu.cu->slice->getSPS(),
#if SPEEDUP_OOB_IN_BDOF
                           subPu.cu->slice->getPPS(), pu.cs->mcMask[0], pu.cs->mcMaskChroma[0], true/*lumaOnly*/);
#else
                           subPu.cu->slice->getPPS(), pu.cs->mcMask[0], pu.cs->mcMaskChroma[0]);
#endif

        isOOB[1] = isMvOOB(subPu.mv[1], subPu.Y().topLeft(), subPu.lumaSize(), subPu.cu->slice->getSPS(),
#if SPEEDUP_OOB_IN_BDOF
                           subPu.cu->slice->getPPS(), pu.cs->mcMask[1], pu.cs->mcMaskChroma[1], true/*lumaOnly*/);
#else
                           subPu.cu->slice->getPPS(), pu.cs->mcMask[1], pu.cs->mcMaskChroma[1]);
#endif
      xWeightedAverage(true /*isBdofMvRefine*/, bioSubPuOffset /*bdofBlockOffset*/, subPu, srcSubPred0, srcSubPred1,
                       subYuvPredBuf, slice.getSPS()->getBitDepths(), slice.clpRngs(), bioApplied, lumaOnly, chromaOnly,
                       yuvPredTmp, pu.cs->mcMask, subYuvPredBuf.Y().width, pu.cs->mcMaskChroma,
                       pu.chromaFormat == ChromaFormat::_400 ? 0 : subYuvPredBuf.Cb().width, isOOB
                     , isSubPu
      );
    }
    else
    {
      xWeightedAverage(true /*isBdofMvRefine*/, bioSubPuOffset /*bdofBlockOffset*/, subPu, srcSubPred0, srcSubPred1,
                       subYuvPredBuf, slice.getSPS()->getBitDepths(), slice.clpRngs(), bioApplied, lumaOnly, chromaOnly,
                       yuvPredTmp, pu.cs->mcMask, subYuvPredBuf.Y().width, pu.cs->mcMaskChroma,
                       pu.chromaFormat == ChromaFormat::_400 ? 0 : subYuvPredBuf.Cb().width, isOOB
                     , isSubPu
      );
    }
#else
    xWeightedAverage(true/*isBdofMvRefine*/, bioSubPuOffset/*bdofBlockOffset*/, subPu, srcSubPred0, srcSubPred1, subYuvPredBuf,
        slice.getSPS()->getBitDepths(), slice.clpRngs(), bioApplied, lumaOnly, chromaOnly, yuvPredTmp
                     , isSubPu
                     );
#endif
  }
  else
#endif
  if (height > width)
  {
    for (int x = puPos.x, xStart = 0; x < (puPos.x + pu.lumaSize().width); x = x + dx, xStart = xStart + dx)
    {
      subPuIdx = subPuIdxColumn;
      for (int y = puPos.y, yStart = 0; y < (puPos.y + pu.lumaSize().height); y = y + dy, yStart = yStart + dy)
      {
        subPu.mv[0] = m_bdmvrSubPuMvBuf[0][subPuIdx];
        subPu.mv[1] = m_bdmvrSubPuMvBuf[1][subPuIdx];
        length = dy;
        later = yStart + dy;
        subPuIdx += DMVR_SUBPU_STRIDE;
        while (later < height)
        {
          Mv nextMv[2] = { m_bdmvrSubPuMvBuf[0][subPuIdx] , m_bdmvrSubPuMvBuf[1][subPuIdx] };
          if (nextMv[0] == subPu.mv[0] && nextMv[1] == subPu.mv[1])
          {
            length += dy;
          }
          else
          {
            break;
          }

          later += dy;
          subPuIdx += DMVR_SUBPU_STRIDE;
        }
        subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(x, y, dx, length)));

        // inter pred to generate buf data
        for (uint32_t refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
        {
          if (subPu.refIdx[refList] < 0)
          {
            continue;
          }

          RefPicList eRefPicList = (refList ? REF_PIC_LIST_1 : REF_PIC_LIST_0);

          CHECK(CU::isIBC(*subPu.cu) && eRefPicList != REF_PIC_LIST_0, "Invalid interdir for ibc mode");
          CHECK(CU::isIBC(*subPu.cu) && subPu.refIdx[refList] != IBC_REF_IDX, "Invalid reference index for ibc mode");
          CHECK((CU::isInter(*subPu.cu) && subPu.refIdx[refList] >= slice.getNumRefIdx(eRefPicList)), "Invalid reference index");

          PelUnitBuf pcMbBuf = (subPu.chromaFormat == ChromaFormat::_400 ?
            PelUnitBuf(subPu.chromaFormat, PelBuf(m_acYuvPred[refList][0], pcYuvPred.Y())) :
            PelUnitBuf(subPu.chromaFormat, PelBuf(m_acYuvPred[refList][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[refList][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[refList][2], pcYuvPred.Cr())));
          pcMbBuf = pcMbBuf.subBuf(UnitAreaRelative(pu, subPu));
          if (subPu.refIdx[0] >= 0 && subPu.refIdx[1] >= 0)
          {
            bool isBdofMvRefineSkipChromaMC = (yuvPredTmp == NULL);
            xPredInterUni(subPu, eRefPicList, pcMbBuf, true
#if SPEEDUP_BDOF_BILINEAR_MC
              , bioApplied, luma, chroma, isBdofMvRefineSkipChromaMC, true/*useSmallFilter*/);
#else
              , bioApplied, luma, chroma, isBdofMvRefineSkipChromaMC);
#endif
          }
          else
          {
            if (((pps.getUseWP() && slice.getSliceType() == P_SLICE) || (pps.getWPBiPred() && slice.getSliceType() == B_SLICE))
#if INTER_LIC
              && !subPu.cu->licFlag
#endif
              )
            {
              xPredInterUni(subPu, eRefPicList, pcMbBuf, true
                , bioApplied
                , luma, chroma
              );
            }
            else
            {
              xPredInterUni(subPu, eRefPicList, pcMbBuf, subPu.cu->geoFlag
                , bioApplied
                , luma, chroma
              );
            }
          }
        }
        // prepare dst sub buf
        PelUnitBuf subYuvPredBuf = pcYuvPred.subBuf(UnitAreaRelative(pu, subPu));
        CPelUnitBuf srcSubPred0 = srcPred0.subBuf(UnitAreaRelative(pu, subPu));
        CPelUnitBuf srcSubPred1 = srcPred1.subBuf(UnitAreaRelative(pu, subPu));
        // generate the dst buf
        {
          const int bioSubPuOffset = (xStart >> BDOF_SUBPU_DIM_LOG2) + (yStart >> BDOF_SUBPU_DIM_LOG2) * BDOF_SUBPU_STRIDE;
          
#if JVET_Z0136_OOB
          bool isOOB[2] = { false, false };
          if (pu.interDir == 3)
          {
              isOOB[0] = isMvOOB(subPu.mv[0], subPu.Y().topLeft(), subPu.lumaSize(), subPu.cu->slice->getSPS(),
#if SPEEDUP_OOB_IN_BDOF
                                 subPu.cu->slice->getPPS(), pu.cs->mcMask[0], pu.cs->mcMaskChroma[0], bioApplied/*lumaOnly*/);
#else
                                 subPu.cu->slice->getPPS(), pu.cs->mcMask[0], pu.cs->mcMaskChroma[0]);
#endif

              isOOB[1] = isMvOOB(subPu.mv[1], subPu.Y().topLeft(), subPu.lumaSize(), subPu.cu->slice->getSPS(),
#if SPEEDUP_OOB_IN_BDOF
                                 subPu.cu->slice->getPPS(), pu.cs->mcMask[1], pu.cs->mcMaskChroma[1], bioApplied/*lumaOnly*/);
#else
                                 subPu.cu->slice->getPPS(), pu.cs->mcMask[1], pu.cs->mcMaskChroma[1]);
#endif
            xWeightedAverage(true /*isBdofMvRefine*/, bioSubPuOffset /*bdofBlockOffset*/, subPu, srcSubPred0,
                             srcSubPred1, subYuvPredBuf, slice.getSPS()->getBitDepths(), slice.clpRngs(), bioApplied,
                             lumaOnly, chromaOnly, yuvPredTmp, pu.cs->mcMask, subYuvPredBuf.Y().width,
                             pu.cs->mcMaskChroma, pu.chromaFormat == ChromaFormat::_400 ? 0 : subYuvPredBuf.Cb().width,
                             isOOB
#if MULTI_PASS_DMVR_EXTENSION
                           ,isSubPu
#endif
#if MULTI_PASS_DMVR_EXTENSION
                   , width, height
#endif
            );
          }
          else
          {
            xWeightedAverage(true /*isBdofMvRefine*/, bioSubPuOffset /*bdofBlockOffset*/, subPu, srcSubPred0,
                             srcSubPred1, subYuvPredBuf, slice.getSPS()->getBitDepths(), slice.clpRngs(), bioApplied,
                             lumaOnly, chromaOnly, yuvPredTmp, pu.cs->mcMask, subYuvPredBuf.Y().width,
                             pu.cs->mcMaskChroma, pu.chromaFormat == ChromaFormat::_400 ? 0 : subYuvPredBuf.Cb().width, isOOB
#if MULTI_PASS_DMVR_EXTENSION//
                           ,isSubPu
#endif
#if MULTI_PASS_DMVR_EXTENSION
                   , width, height
#endif
            );
          }
#else
          xWeightedAverage(true/*isBdofMvRefine*/, bioSubPuOffset/*bdofBlockOffset*/, subPu, srcSubPred0, srcSubPred1, subYuvPredBuf,
            slice.getSPS()->getBitDepths(), slice.clpRngs(), bioApplied, lumaOnly, chromaOnly, yuvPredTmp
#if MULTI_PASS_DMVR_EXTENSION//
                           ,isSubPu
#endif
#if MULTI_PASS_DMVR_EXTENSION
                   , width, height
#endif
                           );
#endif
        }

        yStart = later - dy;
        y = puPos.y + yStart;
      }
      subPuIdxColumn++;
    }
  }
  else
  {
    for (int y = puPos.y, yStart = 0; y < (puPos.y + pu.lumaSize().height); y = y + dy, yStart = yStart + dy)
    {
      for (int x = puPos.x, xStart = 0; x < (puPos.x + pu.lumaSize().width); x = x + dx, xStart = xStart + dx)
      {
        subPu.mv[0] = m_bdmvrSubPuMvBuf[0][subPuIdx];
        subPu.mv[1] = m_bdmvrSubPuMvBuf[1][subPuIdx];
        length = dx;
        later = xStart + dx;
        subPuIdx++;
        while (later < width)
        {
          Mv nextMv[2] = { m_bdmvrSubPuMvBuf[0][subPuIdx] , m_bdmvrSubPuMvBuf[1][subPuIdx] };
          if (nextMv[0] == subPu.mv[0] && nextMv[1] == subPu.mv[1])
          {
            length += dx;
          }
          else
          {
            break;
          }

          later += dx;
          subPuIdx++;
        }
        subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(x, y, length, dy)));
        // inter pred to generate buf data
        for (uint32_t refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
        {
          if (subPu.refIdx[refList] < 0)
          {
            continue;
          }

          RefPicList eRefPicList = (refList ? REF_PIC_LIST_1 : REF_PIC_LIST_0);

          CHECK(CU::isIBC(*subPu.cu) && eRefPicList != REF_PIC_LIST_0, "Invalid interdir for ibc mode");
          CHECK(CU::isIBC(*subPu.cu) && subPu.refIdx[refList] != IBC_REF_IDX, "Invalid reference index for ibc mode");
          CHECK((CU::isInter(*subPu.cu) && subPu.refIdx[refList] >= slice.getNumRefIdx(eRefPicList)), "Invalid reference index");

          PelUnitBuf pcMbBuf = (subPu.chromaFormat == ChromaFormat::_400 ?
            PelUnitBuf(subPu.chromaFormat, PelBuf(m_acYuvPred[refList][0], pcYuvPred.Y())) :
            PelUnitBuf(subPu.chromaFormat, PelBuf(m_acYuvPred[refList][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[refList][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[refList][2], pcYuvPred.Cr())));
          pcMbBuf = pcMbBuf.subBuf(UnitAreaRelative(pu, subPu));
          if (subPu.refIdx[0] >= 0 && subPu.refIdx[1] >= 0)
          {
            bool isBdofMvRefineSkipChromaMC = (yuvPredTmp == NULL);
            xPredInterUni(subPu, eRefPicList, pcMbBuf, true
#if SPEEDUP_BDOF_BILINEAR_MC
              , bioApplied, luma, chroma, isBdofMvRefineSkipChromaMC, true/*useSmallFilter*/);
#else
              , bioApplied, luma, chroma, isBdofMvRefineSkipChromaMC);
#endif
          }
          else
          {
            if (((pps.getUseWP() && slice.getSliceType() == P_SLICE) || (pps.getWPBiPred() && slice.getSliceType() == B_SLICE))
#if INTER_LIC
              && !subPu.cu->licFlag
#endif
              )
            {
              xPredInterUni(subPu, eRefPicList, pcMbBuf, true
                , bioApplied
                , luma, chroma
              );
            }
            else
            {
              xPredInterUni(subPu, eRefPicList, pcMbBuf, subPu.cu->geoFlag
                , bioApplied
                , luma, chroma
              );
            }
          }
        }
        // prepare dst sub buf
        PelUnitBuf subYuvPredBuf = pcYuvPred.subBuf(UnitAreaRelative(pu, subPu));
        CPelUnitBuf srcSubPred0 = srcPred0.subBuf(UnitAreaRelative(pu, subPu));
        CPelUnitBuf srcSubPred1 = srcPred1.subBuf(UnitAreaRelative(pu, subPu));
        // generate the dst buf
        {
          const int bioSubPuOffset = (xStart >> BDOF_SUBPU_DIM_LOG2) + (yStart >> BDOF_SUBPU_DIM_LOG2) * BDOF_SUBPU_STRIDE;
#if JVET_Z0136_OOB
          bool isOOB[2] = { false, false };
          if (pu.interDir == 3)
          {
            isOOB[0] = isMvOOB(subPu.mv[0], subPu.Y().topLeft(), subPu.lumaSize(), subPu.cu->slice->getSPS(),
#if SPEEDUP_OOB_IN_BDOF
                               subPu.cu->slice->getPPS(), pu.cs->mcMask[0], pu.cs->mcMaskChroma[0], bioApplied/*lumaOnly*/);
#else
                               subPu.cu->slice->getPPS(), pu.cs->mcMask[0], pu.cs->mcMaskChroma[0]);
#endif

            isOOB[1] = isMvOOB(subPu.mv[1], subPu.Y().topLeft(), subPu.lumaSize(), subPu.cu->slice->getSPS(),
#if SPEEDUP_OOB_IN_BDOF
                               subPu.cu->slice->getPPS(), pu.cs->mcMask[1], pu.cs->mcMaskChroma[1], bioApplied/*lumaOnly*/);
#else
                               subPu.cu->slice->getPPS(), pu.cs->mcMask[1], pu.cs->mcMaskChroma[1]);
#endif
            xWeightedAverage(true /*isBdofMvRefine*/, bioSubPuOffset /*bdofBlockOffset*/, subPu, srcSubPred0,
                             srcSubPred1, subYuvPredBuf, slice.getSPS()->getBitDepths(), slice.clpRngs(), bioApplied,
                             lumaOnly, chromaOnly, yuvPredTmp, pu.cs->mcMask, subYuvPredBuf.Y().width,
                             pu.cs->mcMaskChroma, pu.chromaFormat == ChromaFormat::_400 ? 0 : subYuvPredBuf.Cb().width,
                             isOOB
#if MULTI_PASS_DMVR_EXTENSION//
                           ,isSubPu
#endif
#if MULTI_PASS_DMVR_EXTENSION
                   , width, height
#endif
            );
          }
          else
          {
            xWeightedAverage(true /*isBdofMvRefine*/, bioSubPuOffset /*bdofBlockOffset*/, subPu, srcSubPred0,
                             srcSubPred1, subYuvPredBuf, slice.getSPS()->getBitDepths(), slice.clpRngs(), bioApplied,
                             lumaOnly, chromaOnly, yuvPredTmp, pu.cs->mcMask, subYuvPredBuf.Y().width,
                             pu.cs->mcMaskChroma, pu.chromaFormat == ChromaFormat::_400 ? 0 : subYuvPredBuf.Cb().width,
                             isOOB
#if MULTI_PASS_DMVR_EXTENSION//
                           ,isSubPu
#endif
#if MULTI_PASS_DMVR_EXTENSION
                   , width, height
#endif
            );
          }
#else
          xWeightedAverage(true/*isBdofMvRefine*/, bioSubPuOffset/*bdofBlockOffset*/, subPu, srcSubPred0, srcSubPred1, subYuvPredBuf,
            slice.getSPS()->getBitDepths(), slice.clpRngs(), bioApplied, lumaOnly, chromaOnly, yuvPredTmp
#if MULTI_PASS_DMVR_EXTENSION//
                           ,isSubPu
#endif
#if MULTI_PASS_DMVR_EXTENSION
                   , width, height
#endif
                           );
#endif

        }

        xStart = later - dx;
        x = puPos.x + xStart;
      }
      subPuIdx += dmvrSubPuStrideIncr;
    }
  }
}
#endif

#if MULTI_PASS_DMVR_EXTENSION
void InterPrediction::xPredInterBiBDMVR2(PredictionUnit &pu, PelUnitBuf &pcYuvPred, const bool luma, const bool chroma, PelUnitBuf *yuvPredTmp /*= NULL*/, const bool isSubPu, int iter)
{
  const PPS   &pps   = *pu.cs->pps;
  const Slice &slice = *pu.cs->slice;
#if !INTER_RM_SIZE_CONSTRAINTS
    CHECK( !pu.cu->affine && pu.refIdx[0] >= 0 && pu.refIdx[1] >= 0 && ( pu.lwidth() + pu.lheight() == 12 ), "invalid 4x8/8x4 bi-predicted blocks" );
#endif
  
  int refIdx0 = pu.refIdx[REF_PIC_LIST_0];
  int refIdx1 = pu.refIdx[REF_PIC_LIST_1];
  
  const WPScalingParam *wp0 = pu.cs->slice->getWpScaling(REF_PIC_LIST_0, refIdx0);
  const WPScalingParam *wp1 = pu.cs->slice->getWpScaling(REF_PIC_LIST_1, refIdx1);
  
  bool bioApplied = false;
  if (pu.cs->sps->getBDOFEnabledFlag() && (!pu.cs->picHeader->getBdofDisabledFlag()))
  {
      if (pu.cu->affine || isSubPu)
      {
        bioApplied = false;
      }
      else
      {
        const bool biocheck0 =
        !((WPScalingParam::isWeighted(wp0) || WPScalingParam::isWeighted(wp1)) && slice.getSliceType() == B_SLICE);
        const bool biocheck1 = !(pps.getUseWP() && slice.getSliceType() == P_SLICE);
#if JVET_AJ0097_BDOF_LDB
        const bool bioLDB = PU::isBiPredFromSameDirUnEqDistPoc(pu) && !pu.cu->geoFlag;
#endif

        if (biocheck0
            && biocheck1
#if JVET_AJ0097_BDOF_LDB
            && (PU::isSimpleSymmetricBiPred(pu) || bioLDB)
#else
          && PU::isSimpleSymmetricBiPred(pu)
#endif
            )
        {
          bioApplied = true;
        }
      }
#if JVET_AG0276_NLIC
      if (bioApplied && pu.cu->altLMFlag)
      {
#if INTER_LIC
        if (isSubPu)
        {
          bioApplied = true;
        }
        else
        {
#endif
          bioApplied = false;
#if INTER_LIC
        }
#endif
      }
#endif
    if (bioApplied && pu.ciipFlag)
    {
      bioApplied = false;
    }
    
    if (bioApplied && pu.cu->smvdMode)
    {
      bioApplied = false;
    }
    
    if (pu.cu->cs->sps->getUseBcw() && bioApplied && pu.cu->bcwIdx != BCW_DEFAULT)
    {
      bioApplied = false;
    }
  }
  if (pu.mmvdEncOptMode == 2 && pu.mmvdMergeFlag)
  {
    bioApplied = false;
  }
  // common variable for all subPu
  const bool lumaOnly = (luma && !chroma), chromaOnly = (!luma && chroma);
  int scaleBDOF = 2;
  int bdofSubPuAreaThre = (isSubPu == true) ? BDOF_SUBPU_AREA_THRESHOLDAFFINE0 : BDOF_SUBPU_AREA_THRESHOLD0;
  if (pu.lumaSize().width * pu.lumaSize().height < bdofSubPuAreaThre)
  {
    scaleBDOF = 1;
  }
  if (iter == 1 && !isSubPu)
  {
    scaleBDOF = 4;
  }
  const int dy = std::min<int>(pu.lumaSize().height, BDOF_SUBPU_DIM * scaleBDOF);
  const int dx = std::min<int>(pu.lumaSize().width,  BDOF_SUBPU_DIM * scaleBDOF);
  
#if !MULTI_PASS_DMVR
  const int scaleX = getComponentScaleX(COMPONENT_Cb, pu.chromaFormat);
  const int scaleY = getComponentScaleY(COMPONENT_Cb, pu.chromaFormat);
#endif
  CPelUnitBuf srcPred0 = ( pu.chromaFormat == ChromaFormat::_400 ?
                          CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[0][0], pcYuvPred.Y())) :
                          CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[0][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[0][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[0][2], pcYuvPred.Cr())) );
  CPelUnitBuf srcPred1 = ( pu.chromaFormat == ChromaFormat::_400 ?
                          CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[1][0], pcYuvPred.Y())) :
                          CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[1][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[1][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[1][2], pcYuvPred.Cr())) );
  Position puPos = pu.lumaPos();
  PredictionUnit subPu = pu;
  
  int bioSubPuIdx = 0;
  const int bioSubPuStrideIncr = BDOF_SUBPU_STRIDE - std::max(1, (int)(pu.lumaSize().width >> BDOF_SUBPU_DIM_LOG2));
  int width = pu.lwidth(), height = pu.lheight();
  int dx2 = dx;
  for (int y = puPos.y, yStart = 0; y < (puPos.y + pu.lumaSize().height); y = y + dy, yStart = yStart + dy)
  {
    for (int x = puPos.x, xStart = 0; x < (puPos.x + pu.lumaSize().width); x = x + dx2, xStart = xStart + dx2)
    {
      dx2 = dx;
      int bdmvrSubPuIdxtemp = (yStart >> DMVR_SUBCU_HEIGHT_LOG2) * DMVR_SUBPU_STRIDE;
      while (((x + dx2) <  (puPos.x + pu.lumaSize().width)) &&
             (m_bdofSubPuMvOffset[bioSubPuIdx] == m_bdofSubPuMvOffset[bioSubPuIdx + (dx2 >> BDOF_SUBPU_DIM_LOG2)])
             && (m_bdofSubPuMvOffse2[bioSubPuIdx] == m_bdofSubPuMvOffse2[bioSubPuIdx + (dx2 >> BDOF_SUBPU_DIM_LOG2)])
             && ( ((xStart >> DMVR_SUBCU_WIDTH_LOG2) == ((xStart + dx2) >> DMVR_SUBCU_WIDTH_LOG2)) || ((m_bdmvrSubPuMvBuf[0][bdmvrSubPuIdxtemp + (xStart >> DMVR_SUBCU_WIDTH_LOG2)] == m_bdmvrSubPuMvBuf[0][bdmvrSubPuIdxtemp + ((xStart + dx2) >> DMVR_SUBCU_WIDTH_LOG2)]) && (m_bdmvrSubPuMvBuf[1][bdmvrSubPuIdxtemp + (xStart >> DMVR_SUBCU_WIDTH_LOG2)] == m_bdmvrSubPuMvBuf[1][bdmvrSubPuIdxtemp + ((xStart + dx2) >> DMVR_SUBCU_WIDTH_LOG2)])))
             )
      {
        dx2 += dx;
      }
      
      dx2 = (dx2 == 4) ? 4 : (dx2 >> 3) << 3;
      Mv bioMv = m_bdofSubPuMvOffset[bioSubPuIdx];

      if (((iter == BDOF_DMVR_MAX_ITER - 1) || isSubPu) && m_bdofSubPuMvOffse2[bioSubPuIdx].hor == 0 && m_bdofSubPuMvOffse2[bioSubPuIdx].ver == 0)
      {
        bioSubPuIdx += std::max(1, (dx2 >> BDOF_SUBPU_DIM_LOG2));
        continue;
      }
      subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(x, y, dx2, dy)));
      
#if INTER_LIC
      if (pu.bdmvrRefine == true && pu.cu->licFlag == false)
#else
      if (pu.bdmvrRefine)
#endif
      {
        const int bdmvrSubPuIdx = (yStart >> DMVR_SUBCU_HEIGHT_LOG2) * DMVR_SUBPU_STRIDE + (xStart >> DMVR_SUBCU_WIDTH_LOG2);
        subPu.mv[0] = m_bdmvrSubPuMvBuf[0][bdmvrSubPuIdx] + bioMv;
        subPu.mv[1] = m_bdmvrSubPuMvBuf[1][bdmvrSubPuIdx] - bioMv;
      }
      else
      {
        subPu.mv[0] = pu.mv[0] + bioMv;
        subPu.mv[1] = pu.mv[1] - bioMv;
      }
      
      // inter pred to generate buf data
      for (uint32_t refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
      {
        if (subPu.refIdx[refList] < 0)
        {
          continue;
        }
        
        RefPicList eRefPicList = (refList ? REF_PIC_LIST_1 : REF_PIC_LIST_0);
        
        CHECK(CU::isIBC(*subPu.cu) && eRefPicList != REF_PIC_LIST_0, "Invalid interdir for ibc mode");
        CHECK(CU::isIBC(*subPu.cu) && subPu.refIdx[refList] != IBC_REF_IDX, "Invalid reference index for ibc mode");
        CHECK((CU::isInter(*subPu.cu) && subPu.refIdx[refList] >= slice.getNumRefIdx(eRefPicList)), "Invalid reference index");
     //   m_iRefListIdx = refList;
        
        PelUnitBuf pcMbBuf = (subPu.chromaFormat == ChromaFormat::_400 ?
                              PelUnitBuf(subPu.chromaFormat, PelBuf(m_acYuvPred[refList][0], pcYuvPred.Y())) :
                              PelUnitBuf(subPu.chromaFormat, PelBuf(m_acYuvPred[refList][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[refList][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[refList][2], pcYuvPred.Cr())));
        pcMbBuf = pcMbBuf.subBuf(UnitAreaRelative(pu, subPu));
        if (subPu.refIdx[0] >= 0 && subPu.refIdx[1] >= 0)
        {
          bool isBdofMvRefineSkipChromaMC = (yuvPredTmp == NULL);
          xPredInterUni(subPu, eRefPicList, pcMbBuf, true
#if SPEEDUP_BDOF_BILINEAR_MC
                        , bioApplied, luma, chroma, isBdofMvRefineSkipChromaMC, true/*useSmallFilter*/);
#else
                        , bioApplied, luma, chroma, isBdofMvRefineSkipChromaMC);
#endif
        }
        else
        {
          if (((pps.getUseWP() && slice.getSliceType() == P_SLICE) || (pps.getWPBiPred() && slice.getSliceType() == B_SLICE))
#if INTER_LIC
              && !subPu.cu->licFlag
#endif
              )
          {
            xPredInterUni(subPu, eRefPicList, pcMbBuf, true
                          , bioApplied
                          , luma, chroma
                          );
          }
          else
          {
            xPredInterUni(subPu, eRefPicList, pcMbBuf, subPu.cu->geoFlag
                          , bioApplied
                          , luma, chroma
                          );
          }
        }
      }
      // prepare dst sub buf
      PelUnitBuf subYuvPredBuf = pcYuvPred.subBuf(UnitAreaRelative(pu, subPu));
#if MULTI_PASS_DMVR
      CPelUnitBuf srcSubPred0 = srcPred0.subBuf(UnitAreaRelative(pu, subPu));
      CPelUnitBuf srcSubPred1 = srcPred1.subBuf(UnitAreaRelative(pu, subPu));
#else
    ptrdiff_t dstStride[MAX_NUM_COMPONENT] = { pcYuvPred.bufs[COMPONENT_Y].stride,
        isChromaEnabled(pu.chromaFormat) ? pcYuvPred.bufs[COMPONENT_Cb].stride : 0,
        isChromaEnabled(pu.chromaFormat) ? pcYuvPred.bufs[COMPONENT_Cr].stride : 0 };
      subYuvPredBuf.bufs[COMPONENT_Y].buf = pcYuvPred.bufs[COMPONENT_Y].buf + xStart + yStart * dstStride[COMPONENT_Y];
      if (isChromaEnabled(pu.chromaFormat))
      {
        subYuvPredBuf.bufs[COMPONENT_Cb].buf = pcYuvPred.bufs[COMPONENT_Cb].buf + (xStart >> scaleX) + ((yStart >> scaleY) * dstStride[COMPONENT_Cb]);
        subYuvPredBuf.bufs[COMPONENT_Cr].buf = pcYuvPred.bufs[COMPONENT_Cr].buf + (xStart >> scaleX) + ((yStart >> scaleY) * dstStride[COMPONENT_Cr]);
      }
      // prepare src sub buf
    ptrdiff_t srcStride[MAX_NUM_COMPONENT] = { srcPred0.bufs[COMPONENT_Y].stride,
        isChromaEnabled(pu.chromaFormat) ? srcPred0.bufs[COMPONENT_Cb].stride : 0,
        isChromaEnabled(pu.chromaFormat) ? srcPred0.bufs[COMPONENT_Cr].stride : 0 };
      CPelUnitBuf srcSubPred0 = srcPred0.subBuf(UnitAreaRelative(pu, subPu));
      CPelUnitBuf srcSubPred1 = srcPred1.subBuf(UnitAreaRelative(pu, subPu));
      srcSubPred0.bufs[COMPONENT_Y].buf = srcPred0.bufs[COMPONENT_Y].buf + xStart + yStart * srcStride[COMPONENT_Y];
      if (isChromaEnabled(pu.chromaFormat))
      {
        srcSubPred0.bufs[COMPONENT_Cb].buf = srcPred0.bufs[COMPONENT_Cb].buf + (xStart >> scaleX) + ((yStart >> scaleY) * srcStride[COMPONENT_Cb]);
        srcSubPred0.bufs[COMPONENT_Cr].buf = srcPred0.bufs[COMPONENT_Cr].buf + (xStart >> scaleX) + ((yStart >> scaleY) * srcStride[COMPONENT_Cr]);
      }
      srcSubPred1.bufs[COMPONENT_Y].buf = srcPred1.bufs[COMPONENT_Y].buf + xStart + yStart * srcStride[COMPONENT_Y];
      if (isChromaEnabled(pu.chromaFormat))
      {
        srcSubPred1.bufs[COMPONENT_Cb].buf = srcPred1.bufs[COMPONENT_Cb].buf + (xStart >> scaleX) + ((yStart >> scaleY) * srcStride[COMPONENT_Cb]);
        srcSubPred1.bufs[COMPONENT_Cr].buf = srcPred1.bufs[COMPONENT_Cr].buf + (xStart >> scaleX) + ((yStart >> scaleY) * srcStride[COMPONENT_Cr]);
      }
#endif
      // generate the dst buf

#if JVET_Z0136_OOB
      bool isOOB[2] = { false,false };
      if (pu.interDir == 3)
      {
#if SPEEDUP_OOB_IN_BDOF
          isOOB[0] = isMvOOB(subPu.mv[0], subPu.Y().topLeft(), subPu.lumaSize(), subPu.cu->slice->getSPS(), subPu.cu->slice->getPPS(), pu.cs->mcMask[0], pu.cs->mcMaskChroma[0], true/*lumaOnly*/);
          isOOB[1] = isMvOOB(subPu.mv[1], subPu.Y().topLeft(), subPu.lumaSize(), subPu.cu->slice->getSPS(), subPu.cu->slice->getPPS(), pu.cs->mcMask[1], pu.cs->mcMaskChroma[1], true/*lumaOnly*/);
#else
          isOOB[0] = isMvOOB(subPu.mv[0], subPu.Y().topLeft(), subPu.lumaSize(), subPu.cu->slice->getSPS(), subPu.cu->slice->getPPS(), pu.cs->mcMask[0], pu.cs->mcMaskChroma[0]);
          isOOB[1] = isMvOOB(subPu.mv[1], subPu.Y().topLeft(), subPu.lumaSize(), subPu.cu->slice->getSPS(), subPu.cu->slice->getPPS(), pu.cs->mcMask[1], pu.cs->mcMaskChroma[1]);
#endif
        xWeightedAverage(true/*isBdofMvRefine*/, bioSubPuIdx/*bdofBlockOffset*/, subPu, srcSubPred0, srcSubPred1, subYuvPredBuf, slice.getSPS()->getBitDepths(), slice.clpRngs(), bioApplied, lumaOnly, chromaOnly, yuvPredTmp, pu.cs->mcMask, subYuvPredBuf.Y().width, pu.cs->mcMaskChroma, pu.chromaFormat == ChromaFormat::_400 ? 0 : subYuvPredBuf.Cb().width, isOOB
                           ,isSubPu
                         , width, height
                         , iter
                         );
      }
      else
      {
        xWeightedAverage(true/*isBdofMvRefine*/, bioSubPuIdx/*bdofBlockOffset*/, subPu, srcSubPred0, srcSubPred1, subYuvPredBuf, slice.getSPS()->getBitDepths(), slice.clpRngs(), bioApplied, lumaOnly, chromaOnly, yuvPredTmp, pu.cs->mcMask, subYuvPredBuf.Y().width, pu.cs->mcMaskChroma, pu.chromaFormat == ChromaFormat::_400 ? 0 : subYuvPredBuf.Cb().width, isOOB
                           ,isSubPu
                         , width, height
                         , iter
                         );
      }

#else
      xWeightedAverage(true/*isBdofMvRefine*/, bioSubPuIdx/*bdofBlockOffset*/, subPu, srcSubPred0, srcSubPred1, subYuvPredBuf,
                       slice.getSPS()->getBitDepths(), slice.clpRngs(), bioApplied, lumaOnly, chromaOnly, yuvPredTmp
                           ,isSubPu
                       , width, height
                       , iter);
#endif

      bioSubPuIdx += std::max(1, (dx2 >> BDOF_SUBPU_DIM_LOG2));
    }
    bioSubPuIdx += bioSubPuStrideIncr;
    bioSubPuIdx += (std::max (1, dy >> BDOF_SUBPU_DIM_LOG2) - 1)  * BDOF_SUBPU_STRIDE;
  }
}
#endif

void InterPrediction::xPredInterBi(PredictionUnit &pu, PelUnitBuf &pcYuvPred, const bool luma, const bool chroma,
                                   PelUnitBuf *yuvPredTmp, const bool isSubPu)
{
  const PPS   &pps   = *pu.cs->pps;
  const Slice &slice = *pu.cs->slice;
#if MULTI_PASS_DMVR
#if INTER_LIC
  if (pu.bdmvrRefine && pu.cu->licFlag == false)
#else
  if (pu.bdmvrRefine)
#endif
  {
    if (yuvPredTmp && (pu.lwidth() > DMVR_SUBCU_WIDTH || pu.lheight() > DMVR_SUBCU_HEIGHT)) // pre-do MC for yuvPredTmp to avoid MC for yuvPredTmp within the subblock loop
    {
      for (uint32_t refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
      {
        CHECK(pu.refIdx[refList] == NOT_VALID, "pu.refIdx[refList] shouldn't be NOT_VALID.")
          RefPicList eRefPicList = (refList ? REF_PIC_LIST_1 : REF_PIC_LIST_0);

        PelUnitBuf pcMbBuf = (pu.chromaFormat == ChromaFormat::_400 ?
          PelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[refList][0], pcYuvPred.Y())) :
          PelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[refList][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[refList][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[refList][2], pcYuvPred.Cr())));

        xPredInterUni(pu, eRefPicList, pcMbBuf, true, false, luma, chroma);
      }
      CPelUnitBuf srcPred0 = (pu.chromaFormat == ChromaFormat::_400 ?
        CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[0][0], pcYuvPred.Y())) :
        CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[0][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[0][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[0][2], pcYuvPred.Cr())));
      CPelUnitBuf srcPred1 = (pu.chromaFormat == ChromaFormat::_400 ?
        CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[1][0], pcYuvPred.Y())) :
        CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[1][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[1][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[1][2], pcYuvPred.Cr())));
      const bool lumaOnly = luma && !chroma;
      const bool chromaOnly = !luma && chroma;
      if (pps.getWPBiPred() && slice.getSliceType() == B_SLICE && pu.cu->bcwIdx == BCW_DEFAULT)
      {
        xWeightedPredictionBi(pu, srcPred0, srcPred1, *yuvPredTmp, m_maxCompIDToPred, lumaOnly, chromaOnly);
      }
      else if (pps.getUseWP() && slice.getSliceType() == P_SLICE)
      {
        xWeightedPredictionUni(pu, srcPred0, REF_PIC_LIST_0, *yuvPredTmp, -1, m_maxCompIDToPred, lumaOnly, chromaOnly);
      }
      else
      {
#if JVET_Z0136_OOB
        bool isOOB[2] = { false, false };
        if (pu.interDir == 3)
        {

            isOOB[0] = isMvOOB(pu.mv[0], pu.Y().topLeft(), pu.lumaSize(), pu.cu->slice->getSPS(),
                               pu.cu->slice->getPPS(), pu.cs->mcMask[0], pu.cs->mcMaskChroma[0]);

            isOOB[1] = isMvOOB(pu.mv[1], pu.Y().topLeft(), pu.lumaSize(), pu.cu->slice->getSPS(),
                               pu.cu->slice->getPPS(), pu.cs->mcMask[1], pu.cs->mcMaskChroma[1]);
          xWeightedAverage(false /*isBdofMvRefine*/, 0 /*bioSubPuOffset*/, pu, srcPred0, srcPred1, *yuvPredTmp,
                           slice.getSPS()->getBitDepths(), slice.clpRngs(), false, lumaOnly, chromaOnly, NULL,
                           pu.cs->mcMask, yuvPredTmp->Y().width, pu.cs->mcMaskChroma,
                           pu.chromaFormat == ChromaFormat::_400 ? 0 : yuvPredTmp->Cb().width, isOOB);
        }
        else
        {
          xWeightedAverage(false /*isBdofMvRefine*/, 0 /*bioSubPuOffset*/, pu, srcPred0, srcPred1, *yuvPredTmp,
                           slice.getSPS()->getBitDepths(), slice.clpRngs(), false, lumaOnly, chromaOnly, NULL,
                           pu.cs->mcMask, yuvPredTmp->Y().width, pu.cs->mcMaskChroma,
                           pu.chromaFormat == ChromaFormat::_400 ? 0 : yuvPredTmp->Cb().width, isOOB);
        }
#else
        xWeightedAverage(false/*isBdofMvRefine*/, 0/*bioSubPuOffset*/, pu, srcPred0, srcPred1, *yuvPredTmp,
          slice.getSPS()->getBitDepths(), slice.clpRngs(), false, lumaOnly, chromaOnly);
      
#endif
      }

      yuvPredTmp = nullptr;
    }
    xPredInterBiBDMVR(pu, pcYuvPred, luma, chroma, yuvPredTmp, isSubPu);
#if MULTI_PASS_DMVR_EXTENSION
    for(int i = 1; i < BDOF_DMVR_MAX_ITER; i++)
    {
      if (isSubPu && (i > 0))
      {
        continue;
      }
      if (m_bdofMvRefined)
      {
        yuvPredTmp = nullptr;
        xPredInterBiBDMVR2(pu, pcYuvPred, luma, chroma, yuvPredTmp, isSubPu, i);
      }
    }
#endif
    return;
  }
#endif

#if INTER_LIC && MULTI_PASS_DMVR
  if (pu.bdmvrRefine == true)
  {
#if AMVP_MERGE_MODE
    if (pu.amvpMergeModeFlag[0] == false && pu.amvpMergeModeFlag[1] == false)
#endif
    {
      pu.mv[0] = m_bdmvrSubPuMvBuf[REF_PIC_LIST_0][0];
      pu.mv[1] = m_bdmvrSubPuMvBuf[REF_PIC_LIST_1][0];
    }
  }
#endif
  const int refIdx0 = pu.refIdx[REF_PIC_LIST_0];
  const int refIdx1 = pu.refIdx[REF_PIC_LIST_1];
#if !INTER_RM_SIZE_CONSTRAINTS
#if ENABLE_OBMC
  if (pu.cu->isobmcMC == false)
#endif
  CHECK(!pu.cu->affine && refIdx0 >= 0 && refIdx1 >= 0 && pu.lwidth() + pu.lheight() == 12,
      "invalid 4x8/8x4 bi-predicted blocks");
#endif
  bool bioApplied = false;
  if (pu.cs->sps->getBDOFEnabledFlag() && !pu.cs->picHeader->getBdofDisabledFlag())
  {
    if (pu.cu->affine || isSubPu)
    {
      bioApplied = false;
    }
    else
    {
#if JVET_AJ0097_BDOF_LDB
      const bool bioLDB = PU::isBiPredFromSameDirUnEqDistPoc(pu) && !pu.cu->geoFlag
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
                          && PU::isMergeIndexBDOFCondition(pu)
#endif
                          ;
      bioApplied = (PU::isSimpleSymmetricBiPred(pu) || bioLDB) && PU::dmvrBdofSizeCheck(pu) && !pu.ciipFlag && !pu.cu->smvdMode;
#else
      bioApplied = PU::isSimpleSymmetricBiPred(pu) && PU::dmvrBdofSizeCheck(pu) && !pu.ciipFlag && !pu.cu->smvdMode;
#endif
    }
  }
#if JVET_AG0276_NLIC && !INTER_LIC
  if (bioApplied && pu.cu->altLMFlag)
  {
    bioApplied = false;
  }
#endif
  if (pu.mmvdEncOptMode == 2 && pu.mmvdMergeFlag)
  {
    bioApplied = false;
  }
#if ENABLE_OBMC
  if (pu.cu->isobmcMC)
  {
    bioApplied = false;
  }
#endif
  if (!luma)
  {
    bioApplied = false;
  }
#if MULTI_PASS_DMVR_EXTENSION
  if (pu.cu->cs->sps->getUseBcw() && bioApplied && pu.cu->bcwIdx != BCW_DEFAULT)
  {
    bioApplied = false;
  }
#endif

  bool dmvrApplied = !isSubPu && PU::checkDMVRCondition(pu);

  bool refIsScaled = pu.cs->sps->getRprEnabledFlag()
#if JVET_AE0169_BIPREDICTIVE_IBC
                  && !CU::isIBC(*pu.cu)
#endif
                  && ( ( refIdx0 < 0 ? false : pu.cu->slice->getRefPic( REF_PIC_LIST_0, refIdx0 )->isRefScaled( pu.cs->sps, pu.cs->pps ) ) ||
                       ( refIdx1 < 0 ? false : pu.cu->slice->getRefPic( REF_PIC_LIST_1, refIdx1 )->isRefScaled( pu.cs->sps, pu.cs->pps ) ) );
#if JVET_AL0081_BDOF_LDB_MV_REFINE
  if (!bioApplied && PU::isBiPredFromSameDirUnEqDistPoc(pu) && pu.bdmvrRefine)
  {
    int bdofIdx = 0, bdofIdxIncr = BDOF_SUBPU_STRIDE - (pu.lwidth() >> BDOF_SUBPU_DIM_LOG2);
    for (int i = 0; i <  pu.lheight(); i += BDOF_SUBPU_DIM)
    {
      for (int j = 0; j < pu.lwidth(); j += BDOF_SUBPU_DIM)
      {
        m_bdofSubPuMvOffset[bdofIdx].setZero();
        m_bdofSubPuMvOffse2[bdofIdx].setZero();
        bdofIdx++;
      }
      bdofIdx += bdofIdxIncr;
    }
  }
#endif

#if MULTI_PASS_DMVR
  if (yuvPredTmp && bioApplied && (pu.lwidth() > BDOF_SUBPU_DIM || pu.lheight() > BDOF_SUBPU_DIM)) // pre-do MC for yuvPredTmp to avoid MC for yuvPredTmp within the subblock loop
  {
    for (uint32_t refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
    {
      CHECK(pu.refIdx[refList] == NOT_VALID, "pu.refIdx[refList] shouldn't be NOT_VALID.")
        RefPicList eRefPicList = (refList ? REF_PIC_LIST_1 : REF_PIC_LIST_0);

      PelUnitBuf pcMbBuf = (pu.chromaFormat == ChromaFormat::_400 ?
        PelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[refList][0], pcYuvPred.Y())) :
        PelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[refList][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[refList][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[refList][2], pcYuvPred.Cr())));

      xPredInterUni(pu, eRefPicList, pcMbBuf, true, false, luma, chroma);
    }
    CPelUnitBuf srcPred0 = (pu.chromaFormat == ChromaFormat::_400 ?
      CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[0][0], pcYuvPred.Y())) :
      CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[0][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[0][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[0][2], pcYuvPred.Cr())));
    CPelUnitBuf srcPred1 = (pu.chromaFormat == ChromaFormat::_400 ?
      CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[1][0], pcYuvPred.Y())) :
      CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[1][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[1][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[1][2], pcYuvPred.Cr())));
    const bool lumaOnly = luma && !chroma;
    const bool chromaOnly = !luma && chroma;
    if (pps.getWPBiPred() && slice.getSliceType() == B_SLICE && pu.cu->bcwIdx == BCW_DEFAULT)
    {
      xWeightedPredictionBi(pu, srcPred0, srcPred1, *yuvPredTmp, m_maxCompIDToPred, lumaOnly, chromaOnly);
    }
    else if (pps.getUseWP() && slice.getSliceType() == P_SLICE)
    {
      xWeightedPredictionUni(pu, srcPred0, REF_PIC_LIST_0, *yuvPredTmp, -1, m_maxCompIDToPred, lumaOnly, chromaOnly);
    }
    else
    {
#if JVET_Z0136_OOB
      bool isOOB[2] = { false, false };
      if (pu.interDir == 3)
      {
#if JVET_AA0146_WRAP_AROUND_FIX
        if (pu.cu->slice->getRefPic(REF_PIC_LIST_0, pu.refIdx[0])->isWrapAroundEnabled(pu.cs->pps))
        {
          isOOB[0] = false;
        }
        else
#endif
          isOOB[0] = isMvOOB(pu.mv[0], pu.Y().topLeft(), pu.lumaSize(), pu.cu->slice->getSPS(), pu.cu->slice->getPPS(),
                             pu.cs->mcMask[0], pu.cs->mcMaskChroma[0]);
#if JVET_AA0146_WRAP_AROUND_FIX
        if (pu.cu->slice->getRefPic(REF_PIC_LIST_1, pu.refIdx[1])->isWrapAroundEnabled(pu.cs->pps))
        {
          isOOB[1] = false;
        }
        else
#endif
          isOOB[1] = isMvOOB(pu.mv[1], pu.Y().topLeft(), pu.lumaSize(), pu.cu->slice->getSPS(), pu.cu->slice->getPPS(),
                             pu.cs->mcMask[1], pu.cs->mcMaskChroma[1]);
        xWeightedAverage(false /*isBdofMvRefine*/, 0 /*bioSubPuOffset*/, pu, srcPred0, srcPred1, *yuvPredTmp,
                         slice.getSPS()->getBitDepths(), slice.clpRngs(), false, lumaOnly, chromaOnly, NULL,
                         pu.cs->mcMask, yuvPredTmp->Y().width, pu.cs->mcMaskChroma,
                         pu.chromaFormat == ChromaFormat::_400 ? 0 : yuvPredTmp->Cb().width, isOOB);
      }
      else
      {
        xWeightedAverage(false /*isBdofMvRefine*/, 0 /*bioSubPuOffset*/, pu, srcPred0, srcPred1, *yuvPredTmp,
                         slice.getSPS()->getBitDepths(), slice.clpRngs(), false, lumaOnly, chromaOnly, NULL,
                         pu.cs->mcMask, yuvPredTmp->Y().width, pu.cs->mcMaskChroma,
                         pu.chromaFormat == ChromaFormat::_400 ? 0 : yuvPredTmp->Cb().width, isOOB);
      }
#else
      xWeightedAverage(false, 0/*bioSubPuOffset*/, pu, srcPred0, srcPred1, *yuvPredTmp, slice.getSPS()->getBitDepths(), slice.clpRngs(), false, lumaOnly, chromaOnly);
#endif
    }

    yuvPredTmp = nullptr;
  }
#endif

#if INTER_LIC
  if (pu.cu->licFlag && pu.refIdx[0] >= 0 && pu.refIdx[1] >= 0)
  {
    m_numTemplate[0][0] = m_numTemplate[0][1] = 0;
    m_numTemplate[1][0] = m_numTemplate[1][1] = 0;
    m_numTemplate[2][0] = m_numTemplate[2][1] = 0;
  }
#endif
  for (uint32_t refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
  {
    if( pu.refIdx[refList] < 0)
    {
      continue;
    }

    RefPicList eRefPicList = (refList ? REF_PIC_LIST_1 : REF_PIC_LIST_0);

#if !JVET_AE0169_BIPREDICTIVE_IBC
    CHECK(CU::isIBC(*pu.cu) && eRefPicList != REF_PIC_LIST_0, "Invalid interdir for ibc mode");
#endif
    CHECK(CU::isIBC(*pu.cu) && pu.refIdx[refList] != IBC_REF_IDX, "Invalid reference index for ibc mode");
    CHECK((CU::isInter(*pu.cu) && pu.refIdx[refList] >= slice.getNumRefIdx(eRefPicList)), "Invalid reference index");

    PelUnitBuf pcMbBuf =
      (!isChromaEnabled(pu.chromaFormat) ? PelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[refList][0], pcYuvPred.Y()))
                                         : PelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[refList][0], pcYuvPred.Y()),
                                                      PelBuf(m_acYuvPred[refList][1], pcYuvPred.Cb()),
                                                      PelBuf(m_acYuvPred[refList][2], pcYuvPred.Cr())));

    if (pu.refIdx[0] >= 0 && pu.refIdx[1] >= 0)
    {
      if (dmvrApplied)
      {
        if (yuvPredTmp)
        {
          xPredInterUni(pu, eRefPicList, pcMbBuf, true, false, luma, chroma);
        }
#if !JVET_Z0136_OOB
        continue;
#endif
      }
#if MULTI_PASS_DMVR
      bool isBdofMvRefineSkipChromaMC = (yuvPredTmp == NULL);
      xPredInterUni(pu, eRefPicList, pcMbBuf, true, bioApplied, luma, chroma, isBdofMvRefineSkipChromaMC);
#else
      xPredInterUni(pu, eRefPicList, pcMbBuf, true, bioApplied, luma, chroma);
#endif
    }
    else
    {
      if( ( (pps.getUseWP() && slice.getSliceType() == P_SLICE) || (pps.getWPBiPred() && slice.getSliceType() == B_SLICE) ) 
#if INTER_LIC
        && !pu.cu->licFlag
#endif
        )
      {
        xPredInterUni(pu, eRefPicList, pcMbBuf, true, bioApplied, luma, chroma);
      }
      else
      {
#if ENABLE_OBMC
        xPredInterUni(pu, eRefPicList, pcMbBuf, false, bioApplied, luma, chroma);
#else
        xPredInterUni(pu, eRefPicList, pcMbBuf, pu.cu->geoFlag, bioApplied, luma, chroma);
#endif
      }
    }
  }
  CPelUnitBuf srcPred0 =
    (!isChromaEnabled(pu.chromaFormat)
       ? CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[0][0], pcYuvPred.Y()))
       : CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[0][0], pcYuvPred.Y()),
                     PelBuf(m_acYuvPred[0][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[0][2], pcYuvPred.Cr())));
  CPelUnitBuf srcPred1 =
    (!isChromaEnabled(pu.chromaFormat)
       ? CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[1][0], pcYuvPred.Y()))
       : CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[1][0], pcYuvPred.Y()),
                     PelBuf(m_acYuvPred[1][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[1][2], pcYuvPred.Cr())));
  const bool lumaOnly   = luma && !chroma;
  const bool chromaOnly = !luma && chroma;
#if INTER_LIC
  if (bioApplied == true && pu.cu->licFlag == true)
  {
    xLicCompAdjBdof(pu, pcYuvPred, lumaOnly, chromaOnly, refIsScaled);
  }
  else
  {
    xLicCompAdj(pu, pcYuvPred, lumaOnly, chromaOnly, refIsScaled);
  }
#endif
  if (!pu.cu->geoFlag && (!dmvrApplied) && (!bioApplied) && pps.getWPBiPred() && slice.getSliceType() == B_SLICE
      && pu.cu->bcwIdx == BCW_DEFAULT)
  {
    xWeightedPredictionBi( pu, srcPred0, srcPred1, pcYuvPred, m_maxCompIDToPred, lumaOnly, chromaOnly );
    if (yuvPredTmp)
    {
      yuvPredTmp->copyFrom(pcYuvPred);
    }
  }
  else if( !pu.cu->geoFlag && pps.getUseWP() && slice.getSliceType() == P_SLICE )
  {
    xWeightedPredictionUni( pu, srcPred0, REF_PIC_LIST_0, pcYuvPred, -1, m_maxCompIDToPred, lumaOnly, chromaOnly );
    if (yuvPredTmp)
    {
      yuvPredTmp->copyFrom(pcYuvPred);
    }
  }
  else
  {
    if (dmvrApplied)
    {
      if (yuvPredTmp)
      {
#if JVET_Z0136_OOB
        bool isOOB[2] = { false, false };
        if (pu.interDir == 3)
        {
          isOOB[0] = isMvOOB(pu.mv[0], pu.Y().topLeft(), pu.lumaSize(), pu.cu->slice->getSPS(), pu.cu->slice->getPPS(),
                             pu.cs->mcMask[0], pu.cs->mcMaskChroma[0]);
          isOOB[1] = isMvOOB(pu.mv[1], pu.Y().topLeft(), pu.lumaSize(), pu.cu->slice->getSPS(), pu.cu->slice->getPPS(),
                             pu.cs->mcMask[1], pu.cs->mcMaskChroma[1]);
        } // need to be double checked
#if MULTI_PASS_DMVR
        xWeightedAverage(true /*isBdofMvRefine*/, 0 /*bioSubPuOffset*/, pu, srcPred0, srcPred1, pcYuvPred,
                         slice.getSPS()->getBitDepths(), slice.clpRngs(), bioApplied,
                         lumaOnly, chromaOnly, yuvPredTmp, pu.cs->mcMask, pcYuvPred.Y().width, pu.cs->mcMaskChroma,
                         pu.chromaFormat == ChromaFormat::_400 ? 0 : pcYuvPred.Cb().width, isOOB);
#else
        xWeightedAverage(pu, srcPred0, srcPred1, pcYuvPred,
                         slice.getSPS()->getBitDepths(), slice.clpRngs(), bioApplied, lumaOnly, chromaOnly, yuvPredTmp,
                         pu.cs->mcMask, pcYuvPred.Y().width, pu.cs->mcMaskChroma,
                         pu.chromaFormat == ChromaFormat::_400 ? 0 : pcYuvPred.Cb().width, isOOB);
#endif

#else

        yuvPredTmp->addAvg(srcPred0, srcPred1, slice.clpRngs(), false);
#endif
      }
      xProcessDMVR(pu, pcYuvPred, slice.clpRngs(), bioApplied);
    }
    else
    {
#if JVET_Z0136_OOB   // need to apply to LIC when it is ready
      bool isOOB[2] = { false, false };
      if (pu.interDir == 3
#if JVET_AE0169_BIPREDICTIVE_IBC
          && !CU::isIBC(*pu.cu)
#endif
      )
      {
        if (pu.cu->affine && pu.mergeType != MergeType::SUBPU_ATMVP)   // affine
        {
          bool* pMcMask0 = pu.cs->mcMask[0];
          bool* pMcMask1 = pu.cs->mcMask[1];
          for (int h = 0; h < (int) pu.lumaSize().height && (!isOOB[0] || !isOOB[1]); h++)
          {
            for (int w = 0; w < (int) pu.lumaSize().width && (!isOOB[0] || !isOOB[1]); w++)
            {
              isOOB[0] |= pMcMask0[w];
              isOOB[1] |= pMcMask1[w];
            }
            pMcMask0 += (int) pu.lumaSize().width;
            pMcMask1 += (int) pu.lumaSize().width;
          }
        }
        else
        {
          isOOB[0] = isMvOOB(pu.mv[0], pu.Y().topLeft(), pu.lumaSize(), pu.cu->slice->getSPS(), pu.cu->slice->getPPS(),
                             pu.cs->mcMask[0], pu.cs->mcMaskChroma[0]);
          isOOB[1] = isMvOOB(pu.mv[1], pu.Y().topLeft(), pu.lumaSize(), pu.cu->slice->getSPS(), pu.cu->slice->getPPS(),
                             pu.cs->mcMask[1], pu.cs->mcMaskChroma[1]);




        }
#if MULTI_PASS_DMVR
        xWeightedAverage(true /*isBdofMvRefine*/, 0 /*bioSubPuOffset*/, pu, srcPred0, srcPred1, pcYuvPred,
                         slice.getSPS()->getBitDepths(), slice.clpRngs(), bioApplied, lumaOnly, chromaOnly, yuvPredTmp,
                         pu.cs->mcMask, pcYuvPred.Y().width, pu.cs->mcMaskChroma,
                         pu.chromaFormat == ChromaFormat::_400 ? 0 : pcYuvPred.Cb().width, isOOB
#if MULTI_PASS_DMVR_EXTENSION
                           ,isSubPu
#endif
        );
#else
        xWeightedAverage(pu, srcPred0, srcPred1, pcYuvPred,
                         slice.getSPS()->getBitDepths(), slice.clpRngs(),
                           bioApplied, lumaOnly, chromaOnly, yuvPredTmp, pu.cs->mcMask, pcYuvPred.Y().width,
                           pu.cs->mcMaskChroma, pu.chromaFormat == ChromaFormat::_400 ? 0 : pcYuvPred.Cb().width,
                           isOOB
#if MULTI_PASS_DMVR_EXTENSION
                           ,isSubPu
#endif
        );
#endif
      }
      else
      {
#if MULTI_PASS_DMVR
            xWeightedAverage(true /*isBdofMvRefine*/, 0 /*bioSubPuOffset*/, pu, srcPred0, srcPred1, pcYuvPred,
                             slice.getSPS()->getBitDepths(), slice.clpRngs(), bioApplied, lumaOnly, chromaOnly,
                             yuvPredTmp, pu.cs->mcMask, pcYuvPred.Y().width, pu.cs->mcMaskChroma,
                             pu.chromaFormat == ChromaFormat::_400 ? 0 : pcYuvPred.Cb().width, isOOB
#if MULTI_PASS_DMVR_EXTENSION//
                           ,isSubPu
#endif
            );
#else
            xWeightedAverage(pu, srcPred0, srcPred1, pcYuvPred,
                             slice.getSPS()->getBitDepths(), slice.clpRngs(), bioApplied,
                         lumaOnly, chromaOnly, yuvPredTmp, pu.cs->mcMask, pcYuvPred.Y().width, pu.cs->mcMaskChroma,
                         pu.chromaFormat == ChromaFormat::_400 ? 0 : pcYuvPred.Cb().width, isOOB
#if MULTI_PASS_DMVR_EXTENSION//
                           ,isSubPu
#endif
            );
#endif      
      }
#else
#if MULTI_PASS_DMVR
      xWeightedAverage(true /*isBdofMvRefine*/, 0 /*bioSubPuOffset*/, pu, srcPred0, srcPred1, pcYuvPred,
                       slice.getSPS()->getBitDepths(), slice.clpRngs(), bioApplied, lumaOnly, chromaOnly, yuvPredTmp
#if MULTI_PASS_DMVR_EXTENSION//
                           ,isSubPu
#endif
      );
#else
      xWeightedAverage(pu, srcPred0, srcPred1, pcYuvPred, slice.getSPS()->getBitDepths(), slice.clpRngs(), bioApplied,
                       lumaOnly, chromaOnly, yuvPredTmp
#if MULTI_PASS_DMVR_EXTENSION//
                           ,isSubPu
#endif
      );
#endif
#endif
#if JVET_AG0276_NLIC
#if INTER_LIC
      if (pu.cu->altLMFlag && !bioApplied)
#else
      if (pu.cu->altLMFlag)
#endif
      {
        for (int comp = 0; comp < MAX_NUM_COMPONENT; comp++)
        {
          ComponentID compID = (ComponentID)comp;
          if (!luma && isLuma(compID))
          {
            continue;
          }
          if (!chroma && isChroma(compID))
          {
            continue;
          }

          int scale = pu.cu->altLMParaUnit.scale[comp];
          int shift = 5;
          int offset = pu.cu->altLMParaUnit.offset[comp];
          pcYuvPred.bufs[comp].linearTransform(scale, shift, offset, true, pu.cu->slice->clpRng(compID));
        }
      }
#endif
#if INTER_LIC
      if (m_storeBeforeLIC && !m_isAddHypMC)
      {
        UnitArea localUnitArea(pu.chromaFormat, Area(0, 0, pu.lumaSize().width, pu.lumaSize().height));
        if (pu.interDir == 3)
        {
          CHECK(pu.refIdx[0] < 0 || pu.refIdx[1] < 0, "invaid refIdx values for bi-pred");
          PelUnitBuf predBeforeLICBuffer0 = m_acPredBeforeLICBuffer[REF_PIC_LIST_0].getBuf(localUnitArea);
          PelUnitBuf predBeforeLICBuffer1 = m_acPredBeforeLICBuffer[REF_PIC_LIST_1].getBuf(localUnitArea);
          if (pu.cu->bcwIdx != BCW_DEFAULT)
          {
            if (pu.mergeFlag)
            {
              if (((slice.getPOC() - slice.getRefPOC(REF_PIC_LIST_0, 0)) == 1) && slice.getCheckLDC())
              {
                m_predictionBeforeLIC.copyFrom(pcYuvPred, lumaOnly, chromaOnly);
              }
              else
              {
#if JVET_Z0136_OOB
                m_predictionBeforeLIC.addAvg(predBeforeLICBuffer0, predBeforeLICBuffer1, slice.clpRngs(), chromaOnly, lumaOnly, pu.cs->mcMask, pcYuvPred.Y().width, pu.cs->mcMaskChroma, pcYuvPred.Cb().width, isOOB);
#else
                m_predictionBeforeLIC.addAvg(predBeforeLICBuffer0, predBeforeLICBuffer1, slice.clpRngs(), chromaOnly, lumaOnly);
#endif
              }
            }
            else
            {
#if JVET_Z0136_OOB
              m_predictionBeforeLIC.addWeightedAvg(predBeforeLICBuffer0, predBeforeLICBuffer1, slice.clpRngs(), pu.cu->bcwIdx, chromaOnly, lumaOnly, pu.cs->mcMask, pcYuvPred.Y().width, pu.cs->mcMaskChroma, pcYuvPred.Cb().width, isOOB);
#else
              m_predictionBeforeLIC.addWeightedAvg(predBeforeLICBuffer0, predBeforeLICBuffer1, slice.clpRngs(), pu.cu->bcwIdx, chromaOnly, lumaOnly);
#endif
            }
          }
          else
          {
#if JVET_Z0136_OOB
            m_predictionBeforeLIC.addAvg(predBeforeLICBuffer0, predBeforeLICBuffer1, slice.clpRngs(), chromaOnly, lumaOnly, pu.cs->mcMask, pcYuvPred.Y().width, pu.cs->mcMaskChroma, pcYuvPred.Cb().width, isOOB);
#else
            m_predictionBeforeLIC.addAvg(predBeforeLICBuffer0, predBeforeLICBuffer1, slice.clpRngs(), chromaOnly, lumaOnly);
#endif
          }
        }
        else if (pu.interDir == 1)
        {
          CHECK(pu.refIdx[0] < 0, "invalid refIdx value for L0 uni-pred")
          PelUnitBuf predBeforeLICBuffer = m_acPredBeforeLICBuffer[REF_PIC_LIST_0].getBuf(localUnitArea);
          m_predictionBeforeLIC.copyFrom(predBeforeLICBuffer, lumaOnly, chromaOnly);
        }
        else if (pu.interDir == 2)
        {
          CHECK(pu.refIdx[1] < 0, "invalid refIdx value for L1 uni-pred");
          PelUnitBuf predBeforeLICBuffer = m_acPredBeforeLICBuffer[REF_PIC_LIST_1].getBuf(localUnitArea);
          m_predictionBeforeLIC.copyFrom(predBeforeLICBuffer, lumaOnly, chromaOnly);
        }
      }
#endif
    }
  }
}
#if JVET_AG0276_NLIC
#if INTER_LIC
// explicit instantiation
template void InterPrediction::xDevSecLicPara<true>(CodingUnit& cu, PelUnitBuf& predBuf, PelUnitBuf& dstBuf);
template void InterPrediction::xDevSecLicPara<false>(CodingUnit& cu, PelUnitBuf& predBuf, PelUnitBuf& dstBuf);

template <bool isBRcand>
#endif
void InterPrediction::xDevSecLicPara(CodingUnit& cu, PelUnitBuf& predBuf, PelUnitBuf& dstBuf)
{
  for (int comp = 0; comp < MAX_NUM_COMPONENT; comp++)
  {
    ComponentID compID = ComponentID(comp);
    Pel* pred = predBuf.get(compID).buf;
    ptrdiff_t  predStride = predBuf.get(compID).stride;
    Pel* rec = dstBuf.get(compID).buf;
    ptrdiff_t  recStride = dstBuf.get(compID).stride;

    const int cuWidth = cu.blocks[compID].width;
    const int cuHeight = cu.blocks[compID].height;

    const int bitDepth = cu.cs->sps->getBitDepth(toChannelType(compID));
    const int precShift = std::max(0, bitDepth - 12);
#if INTER_LIC
    const int maxNumMinus1 = isBRcand ? (30 - 2 * std::min(bitDepth, 12) - 1) : (30 - 2 * std::min(bitDepth, 12));
#else
    const int maxNumMinus1 = 30 - 2 * std::min(bitDepth, 12);
#endif
    const int minDimBit = floorLog2(std::min(cuHeight, cuWidth));
    const int minDim = 1 << minDimBit;
    int       minStepBit = minDim > 8 ? 1 : 0;
#if INTER_LIC
    while (isBRcand ? (minDimBit > minStepBit + maxNumMinus1) : (((minDimBit - minStepBit) << 1) > maxNumMinus1))
#else
    while (((minDimBit - minStepBit) << 1) > maxNumMinus1)
#endif
    {
      minStepBit++;
    } //make sure 2*log2(minDim/tmpStep) + 2*min(bitDepth,12) <= 30
    const int numSteps = minDim >> minStepBit;
    const int dimShift = minDimBit - minStepBit;

    //----- get correlation data -----
    int x = 0, y = 0, xx = 0, xy = 0;
#if INTER_LIC
    int cntShift = 0;
    if (isBRcand)
    {
      Pel* refBottom = pred + (cuHeight - 1) * predStride;
      Pel* recBottom = rec + (cuHeight - 1) * recStride;
      for (int k = 0; k < numSteps; k++)
      {
        int idx = (k * cuWidth) >> dimShift;
        int refVal = refBottom[idx];
        int recVal = recBottom[idx];
        x += refVal;
        y += recVal;
        xx += refVal * refVal;
        xy += refVal * recVal;
      }
      cntShift = dimShift;

      Pel* refRight = pred + cuWidth - 1;
      Pel* recRight = rec + cuWidth - 1;
      for (int k = 0; k < numSteps; k++)
      {
        int idx = (k * cuHeight) >> dimShift;
        int refVal = refRight[idx * predStride];
        int recVal = recRight[idx * recStride];
        x += refVal;
        y += recVal;
        xx += refVal * refVal;
        xy += refVal * recVal;
      }
      cntShift += (cntShift ? 1 : dimShift);
    }
    else
#endif
    {
      for (int h = 0; h < numSteps; h++)
      {
        int vDim = ((h * cuHeight) >> dimShift);

        for (int w = 0; w < numSteps; w++)
        {
          int hDim = ((w * cuWidth) >> dimShift);

          int predVal = pred[vDim * predStride + hDim] >> precShift;
          int recVal = rec[vDim * recStride + hDim] >> precShift;

          x += predVal;
          y += recVal;
          xx += predVal * predVal;
          xy += predVal * recVal;
        }
      }
    }

    int  shift = m_licShift;
#if INTER_LIC
    int& scale = isBRcand ? cu.altLMBRParaUnit.scale[compID] : cu.altLMParaUnit.scale[compID];
    int& offset = isBRcand ? cu.altLMBRParaUnit.offset[compID] : cu.altLMParaUnit.offset[compID];
    if (!isBRcand)
    {
      cntShift = (dimShift << 1);
      CHECK(!cntShift, "cntShift == 0");
    }
#else
    int& scale = cu.altLMParaUnit.scale[compID];
    int& offset = cu.altLMParaUnit.offset[compID];
    int cntShift = (dimShift << 1); CHECK(!cntShift, "cntShift == 0");
#endif
    const int cropShift = std::max(0, bitDepth - precShift + cntShift - 15);
    const int xzOffset = (xx >> m_licRegShift);
    const int sumX = (x << precShift);
    const int sumY = (y << precShift);
    const int sumXX = ((xx + xzOffset) >> (cropShift << 1)) << cntShift;
    const int sumXY = ((xy + xzOffset) >> (cropShift << 1)) << cntShift;
    const int sumXsumX = (x >> cropShift) * (x >> cropShift);
    const int sumXsumY = (x >> cropShift) * (y >> cropShift);
    int       a1 = sumXY - sumXsumY;
    int       a2 = sumXX - sumXsumX;
    int       scaleShiftA2 = getMSB(abs(a2)) - 6;
    int       scaleShiftA1 = scaleShiftA2 - m_licShiftDiff;
    scaleShiftA2 = std::max(0, scaleShiftA2);
    scaleShiftA1 = std::max(0, scaleShiftA1);
    const int scaleShiftA = scaleShiftA2 + 15 - shift - scaleShiftA1;
    a1 = a1 >> scaleShiftA1;
    a2 = Clip3(0, 63, a2 >> scaleShiftA2);
    scale = int((int64_t(a1) * int64_t(m_licMultApprox[a2])) >> scaleShiftA);
    scale = Clip3(0, 1 << (shift + 2), scale);
    const int maxOffset = (1 << (bitDepth - 1)) - 1;
    const int minOffset = -1 - maxOffset;
    offset = (sumY - ((scale * sumX) >> shift) + ((1 << (cntShift)) >> 1)) >> cntShift;
    offset = Clip3(minOffset, maxOffset, offset);
  }
}

void InterPrediction::xPredWoRefinement(PredictionUnit& pu, PelUnitBuf &pcYuvPred, const bool luma, const bool chroma)
{
  if (xCheckIdenticalMotion(pu))
  {
    xPredInterUni(pu, REF_PIC_LIST_0, pcYuvPred, false, false, luma, chroma);
    return;
  }

  const PPS   &pps = *pu.cs->pps;
  const Slice &slice = *pu.cs->slice;
  for (uint32_t refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
  {
    if (pu.refIdx[refList] < 0)
    {
      continue;
    }

    RefPicList eRefPicList = (refList ? REF_PIC_LIST_1 : REF_PIC_LIST_0);
    m_iRefListIdx = refList;

    PelUnitBuf pcMbBuf = (pu.chromaFormat == ChromaFormat::_400 ?
      PelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[refList][0], pcYuvPred.Y())) :
      PelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[refList][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[refList][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[refList][2], pcYuvPred.Cr())));

    if (pu.refIdx[0] >= 0 && pu.refIdx[1] >= 0)
    {
      xPredInterUni(pu, eRefPicList, pcMbBuf, true, false, luma, chroma);
    }
    else
    {
      if (((pps.getUseWP() && slice.getSliceType() == P_SLICE) || (pps.getWPBiPred() && slice.getSliceType() == B_SLICE)))
      {
        xPredInterUni(pu, eRefPicList, pcMbBuf, true, false, luma, chroma);
      }
      else
      {
        xPredInterUni(pu, eRefPicList, pcMbBuf, false, false, luma, chroma);
      }
    }
  }
  CPelUnitBuf srcPred0 = (pu.chromaFormat == ChromaFormat::_400 ?
    CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[0][0], pcYuvPred.Y())) :
    CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[0][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[0][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[0][2], pcYuvPred.Cr())));
  CPelUnitBuf srcPred1 = (pu.chromaFormat == ChromaFormat::_400 ?
    CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[1][0], pcYuvPred.Y())) :
    CPelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[1][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[1][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[1][2], pcYuvPred.Cr())));
  const bool lumaOnly = luma && !chroma;
  const bool chromaOnly = !luma && chroma;
  if (pps.getWPBiPred() && slice.getSliceType() == B_SLICE && pu.cu->bcwIdx == BCW_DEFAULT)
  {
    xWeightedPredictionBi(pu, srcPred0, srcPred1, pcYuvPred, m_maxCompIDToPred, lumaOnly, chromaOnly);
  }
  else if (pps.getUseWP() && slice.getSliceType() == P_SLICE)
  {
    xWeightedPredictionUni(pu, srcPred0, REF_PIC_LIST_0, pcYuvPred, -1, m_maxCompIDToPred, lumaOnly, chromaOnly);
  }
  else
  {
#if JVET_Z0136_OOB
    bool isOOB[2] = { false,false };
    if (pu.interDir == 3)
    {
      if (pu.cu->affine && pu.mergeType != MergeType::SUBPU_ATMVP)  // affine
      {
        bool *pMcMask0 = pu.cs->mcMask[0];
        bool *pMcMask1 = pu.cs->mcMask[1];
        for (int h = 0; h < (int)pu.lumaSize().height && (!isOOB[0] || !isOOB[1]); h++)
        {
          for (int w = 0; w < (int)pu.lumaSize().width && (!isOOB[0] || !isOOB[1]); w++)
          {
            isOOB[0] |= pMcMask0[w];
            isOOB[1] |= pMcMask1[w];
          }
          pMcMask0 += (int)pu.lumaSize().width;
          pMcMask1 += (int)pu.lumaSize().width;
        }
      }
      else
      {
        isOOB[0] = isMvOOB(pu.mv[0], pu.Y().topLeft(), pu.lumaSize(), pu.cu->slice->getSPS(), pu.cu->slice->getPPS(), pu.cs->mcMask[0], pu.cs->mcMaskChroma[0]);
        isOOB[1] = isMvOOB(pu.mv[1], pu.Y().topLeft(), pu.lumaSize(), pu.cu->slice->getSPS(), pu.cu->slice->getPPS(), pu.cs->mcMask[1], pu.cs->mcMaskChroma[1]);
      }
      xWeightedAverage(false/*isBdofMvRefine*/, 0/*bioSubPuOffset*/, pu, srcPred0, srcPred1, pcYuvPred, slice.getSPS()->getBitDepths(), slice.clpRngs(), false, lumaOnly, chromaOnly, NULL, pu.cs->mcMask, pcYuvPred.Y().width, pu.cs->mcMaskChroma, pu.chromaFormat == ChromaFormat::_400 ? 0 : pcYuvPred.Cb().width, isOOB);
    }
    else
    {
      xWeightedAverage(false/*isBdofMvRefine*/, 0/*bioSubPuOffset*/, pu, srcPred0, srcPred1, pcYuvPred, slice.getSPS()->getBitDepths(), slice.clpRngs(), false, lumaOnly, chromaOnly, NULL, pu.cs->mcMask, pcYuvPred.Y().width, pu.cs->mcMaskChroma, pu.chromaFormat == ChromaFormat::_400 ? 0 : pcYuvPred.Cb().width, isOOB);
    }
#else
#if MULTI_PASS_DMVR
    xWeightedAverage(false/*isBdofMvRefine*/, 0/*bioSubPuOffset*/, pu, srcPred0, srcPred1, pcYuvPred, slice.getSPS()->getBitDepths(), slice.clpRngs(), false, lumaOnly, chromaOnly);
#else
    xWeightedAverage(pu, srcPred0, srcPred1, pcYuvPred, slice.getSPS()->getBitDepths(), slice.clpRngs(), false, lumaOnly, chromaOnly, NULL);
#endif
#endif
  }
}
#endif
void InterPrediction::xPredInterBlk(const ComponentID compID, const PredictionUnit &pu, const Picture *refPic,
                                    const Mv &_mv, PelUnitBuf &dstPic, const bool bi, const ClpRng &clpRng,
                                    const bool bioApplied, bool isIBC, const ScalingRatio scalingRatio,
                                    bool bilinearMC, Pel *srcPadBuf, ptrdiff_t srcPadStride, Pel *bdofDstBuf
#if SPEEDUP_BDOF_BILINEAR_MC
                                    , const bool useSmallFilter
#endif
)
{
#if INTER_LIC
  if (bioApplied == true && pu.cu->licFlag == true && isIBC == false && bilinearMC == false
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    && compID == COMPONENT_Y
#endif
    )
  {
#if IF_12TAP
    auto filterIdx = InterpolationFilter::Filter::DEFAULT_12TAP;
#else
    auto filterIdx = InterpolationFilter::Filter::DEFAULT;
#endif

    const int mvShift = MV_FRACTIONAL_BITS_INTERNAL;
    JVET_J0090_SET_REF_PICTURE(refPic, compID);
    const ChromaFormat  chFmt = pu.chromaFormat;
    const bool          rndRes = !bi;
    int shiftHor = mvShift + ::getComponentScaleX(compID, chFmt);
    int shiftVer = mvShift + ::getComponentScaleY(compID, chFmt);

    bool  wrapRef = false;
    Mv    mv(_mv);
    if (!isIBC && refPic->isWrapAroundEnabled(pu.cs->sps, pu.cs->pps))
    {
      wrapRef = wrapClipMv(mv, pu.blocks[0].pos(), pu.blocks[0].size(), pu.cs->sps, pu.cs->pps);
    }
#if IF_12TAP_SIMD
    bool useAltHpelIf = pu.cu->imv == IMV_HPEL;
#endif
    int xFrac = mv.hor & ((1 << shiftHor) - 1);
    int yFrac = mv.ver & ((1 << shiftVer) - 1);

    PelBuf & dstBuf = dstPic.bufs[compID];
    unsigned width = dstBuf.width;
    unsigned height = dstBuf.height;
    CPelBuf refBuf;
    Position offset = pu.blocks[compID].pos().offset(mv.getHor() >> shiftHor, mv.getVer() >> shiftVer);
    int refBufExtendSize = 0;
    if (bioApplied && compID == COMPONENT_Y)
    {
      refBufExtendSize = ((BIO_EXTEND_SIZE + 1) << 1);  // trick to use SIMD filter
      offset.x -= (BIO_EXTEND_SIZE + 1);
      offset.y -= (BIO_EXTEND_SIZE + 1);
    }

    refBuf = refPic->getRecoBuf(CompArea(compID, chFmt, offset, Size(pu.blocks[compID].width + refBufExtendSize, pu.blocks[compID].height + refBufExtendSize)), wrapRef);

    int  backupWidth = width;
    int  backupHeight = height;
    Pel *backupDstBufPtr = dstBuf.buf;
    ptrdiff_t  backupDstBufStride = dstBuf.stride;

    if (bioApplied && compID == COMPONENT_Y)
    {
      backupWidth += ((BIO_EXTEND_SIZE + 1) << 1);
      backupHeight += ((BIO_EXTEND_SIZE + 1) << 1);
      dstBuf.stride = backupWidth;
      dstBuf.buf = m_filteredBlockTmp[2 + m_iRefListIdx][compID];
    }
    if (refPic->isRefScaled(pu.cs->sps, pu.cs->pps))
    {
      CHECK(isLuma(compID) == false, "this is not possible");
      xPredInterBlkRPR(scalingRatio, *pu.cs->sps, *pu.cs->pps,
          CompArea(compID, chFmt, pu.lumaPos().offset(-(BIO_EXTEND_SIZE + 1), -(BIO_EXTEND_SIZE + 1)), Size(backupWidth, backupHeight)),
          refPic, mv, dstBuf.buf, dstBuf.stride, bi, wrapRef, clpRng,
#if IF_12TAP
          InterpolationFilter::Filter::DEFAULT_12TAP,
#else
          InterpolationFilter::Filter::DEFAULT,
#endif
          useAltHpelIf);
    }
    else
    {
    if (yFrac == 0)
    {
      m_if.filterHor(compID, refBuf.buf, refBuf.stride, dstBuf.buf, dstBuf.stride, backupWidth, backupHeight, xFrac, rndRes, clpRng,
        filterIdx);
    }
    else if (xFrac == 0)
    {
      m_if.filterVer(compID, refBuf.buf, refBuf.stride, dstBuf.buf, dstBuf.stride, backupWidth, backupHeight, yFrac, true, rndRes,
        clpRng, filterIdx);
    }
    else
    {
#if IF_12TAP_SIMD
      if (compID == COMPONENT_Y
        && backupWidth == 4
        && backupHeight == 4
        && !((xFrac == 8 || yFrac == 8) && useAltHpelIf)
        )
      {
        m_if.filter4x4(clpRng, (Pel*)refBuf.buf, refBuf.stride, dstBuf.buf, dstBuf.stride, xFrac, yFrac, rndRes);
      }
      else
#endif
      {
        PelBuf tmpBuf = PelBuf(m_filteredBlockTmp[0][compID], dstBuf.stride, pu.blocks[compID]);
#if MULTI_PASS_DMVR
        if (bioApplied && compID == COMPONENT_Y)
        {
          tmpBuf = PelBuf(m_filteredBlockTmp[0][compID], Size(backupWidth, backupWidth));
          tmpBuf.stride = dstBuf.stride;
        }
#endif

#if IF_12TAP
        int vFilterSize = isLuma(compID) ? NTAPS_LUMA_12TAP : NTAPS_CHROMA_6TAP;
#else
        int vFilterSize = isLuma(compID) ? NTAPS_LUMA : NTAPS_CHROMA;
#endif
        if (isLuma(compID) && filterIdx == InterpolationFilter::Filter::BILINEAR)
        {
          vFilterSize = NTAPS_BILINEAR;
        }
        const int margin = (vFilterSize >> 1) - 1;

        m_if.filterHor(compID, refBuf.bufAt(0, -margin), refBuf.stride, tmpBuf.buf, tmpBuf.stride, backupWidth,
          backupHeight + vFilterSize - 1, xFrac, false, clpRng, filterIdx);
        JVET_J0090_SET_CACHE_ENABLE(false);
        m_if.filterVer(compID, tmpBuf.bufAt(0, margin), tmpBuf.stride, dstBuf.buf, dstBuf.stride, backupWidth, backupHeight, yFrac,
          false, rndRes, clpRng, filterIdx);
      }
    }
    }
    JVET_J0090_SET_CACHE_ENABLE((srcPadStride == 0) && (bioApplied == false));

    if (bioApplied && compID == COMPONENT_Y)
    {
      dstBuf.buf = backupDstBufPtr;
      dstBuf.stride = backupDstBufStride;
    }
    if (m_storeBeforeLIC && !m_isAddHypMC)
    {
      UnitArea localUnitArea(chFmt, Area(0, 0, pu.lumaSize().width, pu.lumaSize().height));
      PelUnitBuf predBeforeLICBuffer = m_acPredBeforeLICBuffer[m_iRefListIdx].getBuf(localUnitArea);
#if MULTI_PASS_DMVR
      if (compID != COMPONENT_Y)
#endif
      predBeforeLICBuffer.bufs[compID].copyFrom(dstBuf);
      if (compID == COMPONENT_Y)
      {
        const int realSrcBufStride = pu.lwidth() + ((BIO_EXTEND_SIZE + 1) << 1);
        const int realSrcBufStart = (BIO_EXTEND_SIZE + 1) * (realSrcBufStride + 1);
        for (int y = 0; y < predBeforeLICBuffer.bufs[compID].height; y++)
        {
          for (int x = 0; x < predBeforeLICBuffer.bufs[compID].width; x++)
          {
            const ptrdiff_t curSrcIdx = x + y * predBeforeLICBuffer.bufs[compID].stride;
            const int realSrcIdx = x + y * realSrcBufStride + realSrcBufStart;
            *(predBeforeLICBuffer.bufs[compID].buf + curSrcIdx) = *(m_filteredBlockTmp[2 + m_iRefListIdx][compID] + realSrcIdx);
          }
        }
      }
    }

    xGetSublkTemplateAndRef(*pu.cu, compID, *refPic, _mv, pu.blocks[compID].width, pu.blocks[compID].height, 0, 0, m_numTemplate[compID], m_pcLICRefLeftTemplate[m_iRefListIdx][compID], m_pcLICRefAboveTemplate[m_iRefListIdx][compID], m_pcLICRecLeftTemplate[compID], m_pcLICRecAboveTemplate[compID], (m_iRefListIdx == 0 ? true : false), true
      , &scalingRatio
    );

    if (m_iRefListIdx == 0)
    {
      m_fillLicTpl[compID] = true;
    }
    return;
  }
#endif
#if ENABLE_BILINEAR_IF || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
#if IF_12TAP
  auto filterIdx = InterpolationFilter::Filter::DEFAULT_12TAP;
#else
  auto filterIdx = InterpolationFilter::Filter::DEFAULT;
#endif
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
#if IF_12TAP
  filterIdx = InterpolationFilter::Filter::DEFAULT_12TAP;
#else
  filterIdx = InterpolationFilter::Filter::DEFAULT;
#endif
  if (bilinearMC)
  {
    filterIdx = InterpolationFilter::Filter::BILINEAR;
  }
  bilinearMC &= !isIBC;
#endif

  JVET_J0090_SET_REF_PICTURE( refPic, compID );
  const ChromaFormat  chFmt = pu.chromaFormat;
  const bool          rndRes = !bi;

  int shiftHor = MV_FRACTIONAL_BITS_INTERNAL + ::getComponentScaleX(compID, chFmt);
  int shiftVer = MV_FRACTIONAL_BITS_INTERNAL + ::getComponentScaleY(compID, chFmt);

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
#if JVET_AH0200_INTRA_TMP_BV_REORDER
  bool fracBvEnabled = pu.cs->sps->getIBCFracFlag() || pu.cs->sps->getUseIntraTMP();
#else
  bool fracBvEnabled = pu.cs->sps->getIBCFracFlag();
#endif
#endif
  bool  wrapRef = false;
  Mv    mv(_mv);
  if( !isIBC && refPic->isWrapAroundEnabled(pu.cs->sps, pu.cs->pps ) )
  {
    wrapRef = wrapClipMv( mv, pu.blocks[0].pos(), pu.blocks[0].size(), pu.cs->sps, pu.cs->pps );
  }

  bool useAltHpelIf = pu.cu->imv == IMV_HPEL;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if (isIBC && fracBvEnabled)
  {
    CHECKD(useAltHpelIf, "IBC does not support IMV_HPEL");
  }
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  const unsigned origWidth = dstPic.bufs[compID].width;
  const unsigned origHeight = dstPic.bufs[compID].height;
  int  backupWidth = dstPic.bufs[compID].width;
  int  backupHeight = dstPic.bufs[compID].height;
  Pel *backupDstBufPtr = dstPic.bufs[compID].buf;
  ptrdiff_t  backupDstBufStride = dstPic.bufs[compID].stride;
#endif
  if (bioApplied && compID == COMPONENT_Y && refPic->isRefScaled(pu.cs->sps, pu.cs->pps))
  {
    PelBuf & dstBuf = dstPic.bufs[compID];
    const unsigned width  = dstBuf.width;
    const unsigned height = dstBuf.height;
    // backup data
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
#if MULTI_PASS_DMVR
    backupWidth = width;
    backupHeight = height;
#endif
    backupDstBufPtr = dstBuf.buf;
    backupDstBufStride = dstBuf.stride;
#else
#if MULTI_PASS_DMVR
    int  backupWidth        = width;
    int  backupHeight       = height;
#endif
    Pel *backupDstBufPtr    = dstBuf.buf;
    ptrdiff_t backupDstBufStride = dstBuf.stride;
#endif
    Position puOffsetPos = isLuma(compID) ? pu.lumaPos() : pu.chromaPos();
    if (nullptr != bdofDstBuf)
    {
#if MULTI_PASS_DMVR
      backupWidth += ( (BIO_EXTEND_SIZE + 1) << 1 );
      backupHeight += ( (BIO_EXTEND_SIZE + 1) << 1 );
      dstBuf.stride = width + ( (BIO_EXTEND_SIZE + 1) << 1 );
      dstBuf.buf    = bdofDstBuf;
#else
      // change MC output
      dstBuf.stride = width + 2 * BIO_EXTEND_SIZE + 2;
      dstBuf.buf    = bdofDstBuf + 2 * dstBuf.stride + 2;
#endif
      puOffsetPos = pu.lumaPos().offset(-(BIO_EXTEND_SIZE + 1), -(BIO_EXTEND_SIZE + 1));
      CHECK(isLuma(compID) == false, "this is not possible");
    }
    else
    {
      CHECK(isLuma(compID), "this is not possible");
    }
    CHECK(bilinearMC, "this is not possible");
    xPredInterBlkRPR(scalingRatio, *pu.cs->sps, *pu.cs->pps,
        CompArea(compID, chFmt, puOffsetPos, Size(backupWidth, backupHeight)),
        refPic, mv, dstBuf.buf, dstBuf.stride, bi, wrapRef, clpRng,
#if IF_12TAP
        InterpolationFilter::Filter::DEFAULT_12TAP,
#else
        InterpolationFilter::Filter::DEFAULT,
#endif
        useAltHpelIf);
  }
  else
  if (!isIBC
      && xPredInterBlkRPR(scalingRatio, *pu.cs->sps, *pu.cs->pps, CompArea(compID, chFmt, pu.blocks[compID], dstPic.bufs[compID]),
                          refPic, mv, dstPic.bufs[compID].buf, dstPic.bufs[compID].stride, bi, wrapRef, clpRng,
#if IF_12TAP
                          InterpolationFilter::Filter::DEFAULT_12TAP,
#else
                          InterpolationFilter::Filter::DEFAULT,
#endif
                           useAltHpelIf))
  {
    CHECK( bilinearMC, "DMVR should be disabled with RPR" );
  }
  else
  {
    int xFrac, yFrac;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    uint32_t bvValidType = IBC_BV_INVALID;
#endif
    if (isIBC)
    {
      xFrac = yFrac = 0;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
      if (fracBvEnabled)
      {
        xFrac = mv.hor & ((1 << shiftHor) - 1);
        yFrac = mv.ver & ((1 << shiftVer) - 1);
#if JVET_AJ0158_SUBBLOCK_INTER_EXTENSION
        if( compID != COMPONENT_Y && frac64 )
        {
          xFrac >>= 2;
          yFrac >>= 2;
        }
#endif
      	if (xFrac != 0 || yFrac != 0)
        {
          bvValidType = PU::checkValidBv(pu, compID, dstPic.bufs[compID].width, dstPic.bufs[compID].height, mv, false, (int)filterIdx, true);
        }
      }
#endif
      JVET_J0090_SET_CACHE_ENABLE(false);
    }
    else if (isLuma(compID))
    {
      xFrac = mv.hor & 15;
      yFrac = mv.ver & 15;
    }
    else
    {
      xFrac = mv.hor * (1 << (1 - ::getComponentScaleX(compID, chFmt))) & 31;
      yFrac = mv.ver * (1 << (1 - ::getComponentScaleY(compID, chFmt))) & 31;
    }

    useAltHpelIf &= (xFrac == 8 || yFrac == 8);
    PelBuf & dstBuf = dstPic.bufs[compID];
    const unsigned width  = dstBuf.width;
    const unsigned height = dstBuf.height;

    CPelBuf refBuf;
    {
      Position offset = pu.blocks[compID].pos().offset(mv.getHor() >> shiftHor, mv.getVer() >> shiftVer);
#if MULTI_PASS_DMVR
      int refBufExtendSize = 0;
      if (bioApplied && compID == COMPONENT_Y)
      {
        refBufExtendSize = (BIO_EXTEND_SIZE + 1) << 1;  // trick to use SIMD filter
        offset.x        -= (BIO_EXTEND_SIZE + 1);
        offset.y        -= (BIO_EXTEND_SIZE + 1);
      }
      refBuf          = refPic->getRecoBuf(CompArea(compID, chFmt, offset, Size(pu.blocks[compID].width + refBufExtendSize, pu.blocks[compID].height + refBufExtendSize)), wrapRef);
#else
      refBuf          = refPic->getRecoBuf(CompArea(compID, chFmt, offset, pu.blocks[compID].size()), wrapRef);
#endif
    }

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    if( isIBC && fracBvEnabled && bvValidType == IBC_INT_BV_VALID )
    {
      Position offset = pu.blocks[compID].pos().offset(mv.getHor() >> shiftHor, mv.getVer() >> shiftVer);
      xPredIBCBlkPadding( pu, compID, refPic, clpRng
                        , refBuf, offset, xFrac, yFrac
                        , (int)width, (int)height
                        , (int)filterIdx );
    }
#endif

#if MULTI_PASS_DMVR
    if (NULL != srcPadBuf && bioApplied == false)
#else
    if (nullptr != srcPadBuf)
#endif
    {
      refBuf.buf    = srcPadBuf;
      refBuf.stride = srcPadStride;
    }
    // backup data
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
#if MULTI_PASS_DMVR
    backupWidth = width;
    backupHeight = height;
#endif
    backupDstBufPtr = dstBuf.buf;
    backupDstBufStride = dstBuf.stride;
#else
#if MULTI_PASS_DMVR
    int  backupWidth        = width;
    int  backupHeight       = height;
#endif     
    Pel *backupDstBufPtr    = dstBuf.buf;
    ptrdiff_t backupDstBufStride = dstBuf.stride;
#endif

    if (nullptr != bdofDstBuf)
    {
#if MULTI_PASS_DMVR
      backupWidth += 4;
      backupHeight += 4;


      dstBuf.stride = width + ( (BIO_EXTEND_SIZE + 1) << 1 );
      dstBuf.buf    = bdofDstBuf;
      dstBuf.buf += 2 * (dstBuf.stride + 1);
      refBuf.buf += 2 * (refBuf.stride + 1);
#else
      // change MC output
      dstBuf.stride = width + 2 * BIO_EXTEND_SIZE + 2;
      dstBuf.buf    = bdofDstBuf + 2 * dstBuf.stride + 2;
#endif
    }

#if ENABLE_BILINEAR_IF || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    filterIdx = bilinearMC   ? InterpolationFilter::Filter::DMVR
             : (useAltHpelIf ? InterpolationFilter::Filter::HALFPEL_ALT : filterIdx);
#else
    const auto filterIdx =
      bilinearMC ? InterpolationFilter::Filter::DMVR
#if IF_12TAP
                 : (useAltHpelIf ? InterpolationFilter::Filter::HALFPEL_ALT : InterpolationFilter::Filter::DEFAULT_12TAP);
#else
                 : (useAltHpelIf ? InterpolationFilter::Filter::HALFPEL_ALT : InterpolationFilter::Filter::DEFAULT);
#endif
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
#if IF_12TAP
    filterIdx = isIBC && fracBvEnabled && filterIdx == InterpolationFilter::Filter::DEFAULT_12TAP
              ? (isLuma(compID) ? InterpolationFilter::Filter::IBC : InterpolationFilter::Filter::DEFAULT_12TAP)
#else
    filterIdx = isIBC && fracBvEnabled && filterIdx == InterpolationFilter::Filter::DEFAULT
              ? (isLuma(compID) ? InterpolationFilter::Filter::IBC : InterpolationFilter::Filter::DEFAULT)
#endif
              : filterIdx;
#endif

#if SPEEDUP_BDOF_BILINEAR_MC
    if (useSmallFilter)
    {
      filterIdx = InterpolationFilter::Filter::BILINEAR;
    }
#endif

#if GPM_MMVD_SAD_USE_SHORT_TAP
    if (m_encEvalGpmMmvd)
    {
      filterIdx = InterpolationFilter::Filter::DEFAULT;
    }
#endif
    if (yFrac == 0)
    {
#if MULTI_PASS_DMVR
      m_if.filterHor(compID, refBuf.buf, refBuf.stride, dstBuf.buf, dstBuf.stride, backupWidth, backupHeight, xFrac, rndRes, clpRng,
                     filterIdx);
#else
      m_if.filterHor(compID, refBuf.buf, refBuf.stride, dstBuf.buf, dstBuf.stride, width, height, xFrac, rndRes, clpRng,
                     filterIdx);
#endif
    }
    else if (xFrac == 0)
    {
#if MULTI_PASS_DMVR
      m_if.filterVer(compID, refBuf.buf, refBuf.stride, dstBuf.buf, dstBuf.stride, backupWidth, backupHeight, yFrac, true, rndRes,
                     clpRng, filterIdx);
#else
      m_if.filterVer(compID, refBuf.buf, refBuf.stride, dstBuf.buf, dstBuf.stride, width, height, yFrac, true, rndRes,
                     clpRng, filterIdx);
#endif
    }
    else
    {
#if IF_12TAP_SIMD
      //use 4x4 if possible
      if (compID == COMPONENT_Y
#if MULTI_PASS_DMVR||MULTI_PASS_DMVR_EXTENSION
        && backupWidth == 4
        && backupHeight == 4
#else
        && width == 4
        && height == 4
#endif
        && !((xFrac == 8 || yFrac == 8) && useAltHpelIf) //to avoid (8,12 or 12,8 passes)
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
          && !(isIBC && fracBvEnabled && (filterIdx == InterpolationFilter::Filter::BILINEAR || filterIdx == InterpolationFilter::Filter::IBC)) // IBC could use non-12-tap filter
#endif
        )
      {
        m_if.filter4x4(clpRng, (Pel*)refBuf.buf, refBuf.stride, dstBuf.buf, dstBuf.stride, xFrac, yFrac, rndRes);
      }
      else 
      {
#endif
      PelBuf tmpBuf = PelBuf(m_filteredBlockTmp[0][compID], dstBuf.stride, pu.blocks[compID]);
#if MULTI_PASS_DMVR
      if (bioApplied && compID == COMPONENT_Y)
      {
        tmpBuf        = PelBuf( m_filteredBlockTmp[0][compID], Size(backupWidth, backupWidth) );
        tmpBuf.stride = dstBuf.stride;
      }
#endif
      const int filterSize = 
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
#if IF_12TAP
                             filterIdx == InterpolationFilter::Filter::IBC ? (isLuma(compID) ? NTAPS_LUMA_IBC : NTAPS_CHROMA_6TAP) :
#else
                             filterIdx == InterpolationFilter::Filter::IBC ? (isLuma(compID) ? NTAPS_LUMA_IBC : NTAPS_CHROMA) :
#endif
#endif
#if ENABLE_BILINEAR_IF || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                             filterIdx == InterpolationFilter::Filter::BILINEAR ||
#endif
#if IF_12TAP
                             bilinearMC ? NTAPS_BILINEAR : (isLuma(compID) ? (filterIdx == InterpolationFilter::Filter::DEFAULT_12TAP ? NTAPS_LUMA_12TAP : NTAPS_LUMA) : NTAPS_CHROMA_6TAP);
#else
                             bilinearMC ? NTAPS_BILINEAR : (isLuma(compID) ? NTAPS_LUMA : NTAPS_CHROMA);
#endif

      const int margin     = (filterSize >> 1) - 1;

#if MULTI_PASS_DMVR
      m_if.filterHor(compID, refBuf.bufAt(0, -margin), refBuf.stride, tmpBuf.buf, tmpBuf.stride, backupWidth,
                     backupHeight + filterSize - 1, xFrac, false, clpRng, filterIdx);
#else
      m_if.filterHor(compID, refBuf.bufAt(0, -margin), refBuf.stride, tmpBuf.buf, tmpBuf.stride, width,
                     height + filterSize - 1, xFrac, false, clpRng, filterIdx);
#endif
      JVET_J0090_SET_CACHE_ENABLE(false);
#if MULTI_PASS_DMVR
      m_if.filterVer(compID, tmpBuf.bufAt(0, margin), tmpBuf.stride, dstBuf.buf, dstBuf.stride, backupWidth, backupHeight, yFrac,
                     false, rndRes, clpRng, filterIdx);
#else
      m_if.filterVer(compID, tmpBuf.bufAt(0, margin), tmpBuf.stride, dstBuf.buf, dstBuf.stride, width, height, yFrac,
                     false, rndRes, clpRng, filterIdx);
#endif
#if IF_12TAP_SIMD
      }
#endif
    }
    // Enabled only in non-DMVR-non-BDOF process, In DMVR process, srcPadStride is always non-zero
    JVET_J0090_SET_CACHE_ENABLE(srcPadStride == 0 && !bioApplied);

    if (bioApplied && compID == COMPONENT_Y)
    {
#if !MULTI_PASS_DMVR
      const int shift = IF_INTERNAL_FRAC_BITS(clpRng.bd);
      int        xOffset = (xFrac < 8) ? 1 : 0;
      int        yOffset = (yFrac < 8) ? 1 : 0;
      const Pel *refPel  = refBuf.buf - yOffset * refBuf.stride - xOffset;
      Pel       *dstPel  = bdofDstBuf + dstBuf.stride + 1;
      for (int w = 0; w < width + 2; w++)
      {
        Pel val   = leftShift_round(refPel[w], shift);
        dstPel[w] = val - (Pel) IF_INTERNAL_OFFS;
      }

      refPel = refBuf.buf + (1 - yOffset) * refBuf.stride - xOffset;
      dstPel = bdofDstBuf + 2 * dstBuf.stride + 1;
      for (int h = 0; h < height; h++)
      {
        const ptrdiff_t idxLeft  = 0;
        const ptrdiff_t idxRight = width + 2 * BIO_EXTEND_SIZE - 1;

        dstPel[idxLeft]  = leftShift_round(refPel[idxLeft], shift) - (Pel) IF_INTERNAL_OFFS;
        dstPel[idxRight] = leftShift_round(refPel[idxRight], shift) - (Pel) IF_INTERNAL_OFFS;

        refPel += refBuf.stride;
        dstPel += dstBuf.stride;
      }

      refPel = refBuf.buf + (height + 1 - yOffset) * refBuf.stride - xOffset;
      dstPel = bdofDstBuf + (height + 2) * dstBuf.stride + 1;
      for (int w = 0; w < width + 2; w++)
      {
        Pel val   = leftShift_round(refPel[w], shift);
        dstPel[w] = val - (Pel) IF_INTERNAL_OFFS;
      }
#endif

#if MULTI_PASS_DMVR
      const int incrOne = backupWidth - 1;
      const int incrTwo = (int)dstBuf.stride - incrOne; //FIXFIXTORUN
      for (int yy = 0; yy < backupHeight; yy++)
      {
        *(dstBuf.buf - 1) = *dstBuf.buf;
        dstBuf.buf += incrOne;
        *(dstBuf.buf + 1) = *dstBuf.buf;
        dstBuf.buf += incrTwo;
      }
      dstBuf.buf -= 2;
      std::memcpy(dstBuf.buf, dstBuf.buf - dstBuf.stride, sizeof(Pel) * dstBuf.stride);
      dstBuf.buf -= backupHeight * dstBuf.stride;
      std::memcpy(dstBuf.buf - dstBuf.stride, dstBuf.buf, sizeof(Pel) * dstBuf.stride);
#endif
      // restore data
      dstBuf.buf    = backupDstBufPtr;
      dstBuf.stride = backupDstBufStride;
    }
  }
#if INTER_LIC || JVET_AC0112_IBC_LIC
  PelBuf& dstBuf = dstPic.bufs[compID];
#endif

#if JVET_AC0112_IBC_LIC
  if (isIBC)
  {
    bool applyIBCLic = pu.cu->ibcLicFlag
#if JVET_AC0112_IBC_CIIP
                    && !pu.ibcCiipFlag
#endif
#if JVET_AC0112_IBC_GPM
                    && !pu.ibcGpmFlag
#endif
    ;
#if INTRA_OBMC
    if (pu.cu->isobmcMC)
    {
      CHECK(m_storeBeforeLIC, "m_storeBeforeLIC");
#if JVET_AC0112_IBC_CIIP
      CHECK(pu.ibcCiipFlag, "pu.ibcCiip");
#endif
      if (applyIBCLic && !bi)
      {
        dstBuf.linearTransform(pu.cu->licScale[m_iRefListIdx][compID], m_licShift, pu.cu->licOffset[m_iRefListIdx][compID], true, clpRng);
      }
      return;
    }
#endif
    if (m_storeBeforeLIC && !m_isAddHypMC)
    {
      m_predictionBeforeLIC.bufs[compID].copyFrom(dstBuf);
    }
    if (applyIBCLic)
    {
      xLocalIlluComp(pu, compID
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                   , mv
#else
                   , pu.bv
#endif
                   , dstBuf
#if JVET_AG0136_INTRA_TMP_LIC
                   , true
#endif
        );
    }
    return;
  }
#endif

#if INTER_LIC
#if INTER_LIC && ENABLE_OBMC
  if (pu.cu->isobmcMC)
  {
    CHECK(m_storeBeforeLIC || pu.ciipFlag, "m_storeBeforeLIC || pu.ciip");
    if (pu.cu->licFlag && !bi)
    {
      dstBuf.linearTransform(pu.cu->licScale[m_iRefListIdx][compID], m_licShift, pu.cu->licOffset[m_iRefListIdx][compID], true, clpRng);
    }
    return;
  }
#endif
  if (m_storeBeforeLIC && !m_isAddHypMC)
  {
    UnitArea localUnitArea(chFmt, Area(0, 0, pu.lumaSize().width, pu.lumaSize().height));
    PelUnitBuf predBeforeLICBuffer = m_acPredBeforeLICBuffer[m_iRefListIdx].getBuf(localUnitArea);
    predBeforeLICBuffer.bufs[compID].copyFrom(dstBuf);
  }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  if (pu.cu->geoFlag)
  {
    bool nonTrivialModel = pu.cu->licFlag && (pu.cu->licScale[m_iRefListIdx][compID] != 32 || pu.cu->licOffset[m_iRefListIdx][compID] != 0);
    if (nonTrivialModel
        && !m_isAddHypMC)
    {
      if (bi)
      {
        const int biShift = IF_INTERNAL_PREC - clpRng.bd;
        const Pel biOffset = -IF_INTERNAL_OFFS;
        if (bioApplied && compID == COMPONENT_Y)
        {
#if MULTI_PASS_DMVR_EXTENSION
          dstBuf.stride = origWidth + ((BIO_EXTEND_SIZE + 1) << 1);
          dstBuf.buf = m_filteredBlockTmp[2 + m_iRefListIdx][compID];
          dstBuf.buf += 2 * (dstBuf.stride + 1);
#else
          dstBuf.stride = backupWidth;
          dstBuf.buf = m_filteredBlockTmp[2 + m_iRefListIdx][compID];
#endif
          dstBuf.width = backupWidth;
          dstBuf.height = backupHeight;
        }

        dstBuf.toLast(clpRng);
        dstBuf.linearTransform(pu.cu->licScale[m_iRefListIdx][compID], m_licShift, pu.cu->licOffset[m_iRefListIdx][compID], true, clpRng);
        dstBuf.linearTransform(1, -biShift, biOffset, false, clpRng);
        if (bioApplied && compID == COMPONENT_Y)
        {
          dstBuf.buf = backupDstBufPtr;
          dstBuf.stride = backupDstBufStride;
          dstBuf.width = origWidth;
          dstBuf.height = origHeight;
        }
      }
      else
      {
        dstBuf.linearTransform(pu.cu->licScale[m_iRefListIdx][compID], m_licShift, pu.cu->licOffset[m_iRefListIdx][compID], true, clpRng);
      }
    }
    if (!m_isAddHypMC)
    {
      m_scale[m_iRefListIdx][compID] = pu.cu->licScale[m_iRefListIdx][compID];
      m_offset[m_iRefListIdx][compID] = pu.cu->licOffset[m_iRefListIdx][compID];
      m_shift[m_iRefListIdx][compID] = m_licShift;
    }
    return;
  }
#endif
  bool disCond = InterPrediction::disallowInterCiipLIC(*pu.cu, pu.ciipFlag);
  if (pu.cu->licFlag && !disCond)
  {
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    if (pu.cu->licInheritPara
      && !pu.ciipFlag
      && !m_isAddHypMC
      )
    {
      //CHECK(pu.ciipFlag, "pu.ciipFlag && pu.cu->licInheritPara");
      if (bi)
      {
        const int biShift = IF_INTERNAL_PREC - clpRng.bd;
        const Pel biOffset = -IF_INTERNAL_OFFS;
        dstBuf.toLast(clpRng);
        dstBuf.linearTransform(pu.cu->licScale[m_iRefListIdx][compID], m_licShift, pu.cu->licOffset[m_iRefListIdx][compID], true, clpRng);
        dstBuf.linearTransform(1, -biShift, biOffset, false, clpRng);
      }
      else
      {
        dstBuf.linearTransform(pu.cu->licScale[m_iRefListIdx][compID], m_licShift, pu.cu->licOffset[m_iRefListIdx][compID], true, clpRng);
      }
      m_scale[m_iRefListIdx][compID] = pu.cu->licScale[m_iRefListIdx][compID];
      m_offset[m_iRefListIdx][compID] = pu.cu->licOffset[m_iRefListIdx][compID];
      m_shift[m_iRefListIdx][compID] = m_licShift;
      return;
    }
#endif
    CHECK(pu.cu->geoFlag, "Geometric mode is not used with LIC");
#if !JVET_AC0112_IBC_LIC
    CHECK(CU::isIBC(*pu.cu), "IBC mode is not used with LIC");
#endif
#if !INTER_LIC
    CHECK(pu.interDir == 3, "Bi-prediction is not used with LIC");
#endif
#if !INTER_LIC
    CHECK(pu.ciipFlag, "CIIP mode is not used with LIC");
#endif
#if INTER_LIC
    if (bi)
    {
      xGetSublkTemplateAndRef(*pu.cu, compID, *refPic, _mv, pu.blocks[compID].width, pu.blocks[compID].height, 0, 0, m_numTemplate[compID], m_pcLICRefLeftTemplate[m_iRefListIdx][compID], m_pcLICRefAboveTemplate[m_iRefListIdx][compID], m_pcLICRecLeftTemplate[compID], m_pcLICRecAboveTemplate[compID], (m_iRefListIdx == 0 ? true : false), true
        , &scalingRatio
      );
      if (m_iRefListIdx == 0)
      {
        m_fillLicTpl[compID] = true;
      }
    }
    else
    {
#endif
      xLocalIlluComp(pu, compID, *refPic, _mv, bi, dstBuf
        , &scalingRatio
      );
#if INTER_LIC
    }
#endif
  }
#endif
}

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
void InterPrediction::xPredIBCBlkPadding(const PredictionUnit& pu, ComponentID compID, const Picture* refPic, const ClpRng& clpRng
                                       , CPelBuf& refBufBeforePadding, const Position& refOffsetByIntBv, int xFrac, int yFrac
                                       , int width, int height, int filterIdx)
{
  Position         offset = refOffsetByIntBv;
#if JVET_AH0200_INTRA_TMP_BV_REORDER
  int              deltaX = 0;
  int              deltaY = 0;
  if(pu.cu->tmpFlag && pu.cu->tmpIsSubPel != 0 && compID == COMPONENT_Y)
  {
    deltaX = ((pu.mv[0].hor >> MV_FRACTIONAL_BITS_INTERNAL) < pu.bv.hor) ? 1 : 0;
    deltaY = ((pu.mv[0].ver >> MV_FRACTIONAL_BITS_INTERNAL) < pu.bv.ver) ? 1 : 0;
    offset = offset.offset(deltaX, deltaY);
  }
#endif
  CPelBuf&         refBuf = refBufBeforePadding;
  const CodingStructure& cs     = *pu.cs;

  const bool        wrapRef    = false;
  const ChannelType chType     = toChannelType(compID);
  const UnitScale&  unitSzLog2 = pu.cs->unitScale[getFirstComponentOfChannel(chType)];
  const UnitScale   unitSz(1 << unitSzLog2.posx, 1 << unitSzLog2.posy);

  // Get required reference sample area
  int xFilterTap = 0, yFilterTap = 0;
  if (isLuma(compID))
  {
    int filterTap = filterIdx == (int)InterpolationFilter::Filter::BILINEAR ? NTAPS_BILINEAR : NTAPS_LUMA_IBC;
    xFilterTap    = filterTap;
    yFilterTap    = filterTap;
  }
  else
  {
#if IF_12TAP
    int filterTap = filterIdx == (int)InterpolationFilter::Filter::BILINEAR ? NTAPS_BILINEAR : NTAPS_CHROMA_6TAP;
#else
    int filterTap = filterIdx == (int)InterpolationFilter::Filter::BILINEAR ? NTAPS_BILINEAR : NTAPS_CHROMA;
#endif
    xFilterTap    = filterTap;
    yFilterTap    = filterTap;
  }

  int ibcRefWidth  = width  + (xFilterTap - 1);
  int ibcRefHeight = height + (yFilterTap - 1);
  int copyWidth    = ibcRefWidth;
  // Non-normative optimizations
  xFilterTap   = xFrac == 0 ? 0 : xFilterTap;
  yFilterTap   = yFrac == 0 ? 0 : yFilterTap;
  ibcRefWidth  = width  + (xFilterTap == 0 ? 0 : xFilterTap - 1);
  ibcRefHeight = height + (yFilterTap == 0 ? 0 : yFilterTap - 1);
  copyWidth    = ((ibcRefWidth + 3) >> 2) << 2; // Note: make it be a multiple of 4, just for enabling SIMD non-normatively

  // Load reference samples to local buffer
#if JVET_AH0200_INTRA_TMP_BV_REORDER
  Position addedOffsetTL(xFilterTap == 0 ? 0 : (1 - deltaX - (xFilterTap >> 1))
                       , yFilterTap == 0 ? 0 : (1 - deltaY - (yFilterTap >> 1)));
  Position addedOffsetBR(xFilterTap == 0 ? 0 : ((xFilterTap >> 1) - deltaX)
                       , yFilterTap == 0 ? 0 : ((yFilterTap >> 1) - deltaY));
#else
  Position addedOffsetTL(xFilterTap == 0 ? 0 : (1 - (xFilterTap >> 1))
                       , yFilterTap == 0 ? 0 : (1 - (yFilterTap >> 1)));
  Position addedOffsetBR(xFilterTap == 0 ? 0 : (xFilterTap >> 1)
                       , yFilterTap == 0 ? 0 : (yFilterTap >> 1));
#endif
  Position ibcRefOffset = offset.offset(addedOffsetTL);
  CPelBuf ibcRefBuf;
  ibcRefBuf = refPic->getRecoBuf(CompArea(compID, pu.chromaFormat, ibcRefOffset, Size(ibcRefWidth, ibcRefHeight)), wrapRef);

  PelBuf localRefBuf(m_ibcInterpolationBuf.get(compID).buf, copyWidth, ibcRefWidth, ibcRefHeight);
  m_if.filterHor(compID, (Pel*)ibcRefBuf.buf, ibcRefBuf.stride, localRefBuf.buf, localRefBuf.stride, copyWidth, ibcRefHeight, 0, true, clpRng, InterpolationFilter::Filter::DEFAULT); // just copy integer samples, so it does not matter what filter is used

  refBuf.buf    = localRefBuf.bufAt(-addedOffsetTL.getX(), -addedOffsetTL.getY());
  refBuf.stride = localRefBuf.stride;

  auto getNumSamplesInUnitFirst = [](int firstSamplePos, int unitSz    ) { return unitSz - (firstSamplePos & (unitSz - 1));     };
  auto getNumSamplesInUnitLast  = [](int lastSamplePos,  int unitSz    ) { return (lastSamplePos & (unitSz - 1)) + 1;           };
  auto sameUnit                 = [](int pos1, int pos2, int unitSzLog2) { return (pos1 >> unitSzLog2) == (pos2 >> unitSzLog2); };
  auto notLastUnit              = [](int curSamplePos, int lastSamplePos, int unitSzLog2) { return ((curSamplePos >> unitSzLog2) << unitSzLog2) + (1 << unitSzLog2) <= lastSamplePos; };
  auto notLastUnitReverse       = [](int curSamplePos, int lastSamplePos, int unitSzLog2) { return ((curSamplePos >> unitSzLog2) << unitSzLog2) - 1                 >= lastSamplePos; };

  // Horizontal padding
  if(xFilterTap > 0)
  {
    bool only1UnitY        = sameUnit(offset.getY(), offset.getY() + height - 1, unitSzLog2.posy);
    int  numRowsIn1stUnit  = getNumSamplesInUnitFirst(offset.getY(), unitSz.posy);
    int  numRowsInLastUnit = getNumSamplesInUnitLast(offset.getY() + height - 1, unitSz.posy);

    // Padding toward left
    if (addedOffsetTL.getX() != 0)
    {
      int  num1stUnitY  = only1UnitY ? height : numRowsIn1stUnit;
      int  numLastUnitY = numRowsInLastUnit;
      int  startUnitX   = ((offset.getX() >> unitSzLog2.posx) << unitSzLog2.posx) - offset.getX() - 1;
      int  startUnitY   = numRowsIn1stUnit - unitSz.posy;

      Pel*     p = (Pel*)refBuf.buf;
      Position pPos(offset.getX(), offset.getY());
      for (int unitY = startUnitY; unitY < height; unitY += unitSz.posy)
      {
        bool padded = false;
        int  numYs  = unitY == startUnitY ? num1stUnitY : ((unitY + unitSz.posy) < height ? unitSz.posy : numLastUnitY);
        for (int unitX = startUnitX; unitX >= addedOffsetTL.getX(); unitX -= unitSz.posx)
        {
          if (!cs.isDecomp(pPos.offset(unitX, unitY), chType))
          {
            for (int y = 0; y < numYs; ++y, p += refBuf.stride)
            {
              Pel val = p[unitX + 1];
              for (int x = unitX; x >= addedOffsetTL.getX(); --x)
              {
                p[x] = val;
              }
            }
            padded = true;
            break;
          }
        }
        p += (padded ? 0 : (numYs * refBuf.stride));
      }
    }

    // Padding toward right
    if (addedOffsetBR.getX() != 0)
    {
      int  num1stUnitY  = only1UnitY ? height : numRowsIn1stUnit;
      int  numLastUnitY = numRowsInLastUnit;
      int  startUnitX   = (((offset.getX() + width - 1) >> unitSzLog2.posx) << unitSzLog2.posx) - (offset.getX() + width - 1) + unitSz.posx;
      int  startUnitY   = numRowsIn1stUnit - unitSz.posy;

      Pel*     p = (Pel*)refBuf.buf + width - 1;
      Position pPos(offset.getX() + width - 1, offset.getY());
      for (int unitY = startUnitY; unitY < height; unitY += unitSz.posy)
      {
        bool padded = false;
        int  numYs  = unitY == startUnitY ? num1stUnitY : ((unitY + unitSz.posy) < height ? unitSz.posy : numLastUnitY);
        for (int unitX = startUnitX; unitX <= addedOffsetBR.getX(); unitX += unitSz.posx)
        {
          if (!cs.isDecomp(pPos.offset(unitX, unitY), chType))
          {
            for (int y = 0; y < numYs; ++y, p += refBuf.stride)
            {
              Pel val = p[unitX - 1];
              for (int x = unitX; x <= addedOffsetBR.getX(); ++x)
              {
                p[x] = val;
              }
            }
            padded = true;
            break;
          }
        }
        p += (padded ? 0 : (numYs * refBuf.stride));
      }
    }
  }

  // Vertical padding
  if (yFilterTap > 0)
  {
    bool only1UnitX        = sameUnit(offset.getX() + addedOffsetTL.getX(), offset.getX() + addedOffsetTL.getX() + ibcRefWidth - 1, unitSzLog2.posx);
    int  numColsIn1stUnit  = getNumSamplesInUnitFirst(offset.getX() + addedOffsetTL.getX(),                   unitSz.posx);
    int  numColsInLastUnit = getNumSamplesInUnitLast (offset.getX() + addedOffsetTL.getX() + ibcRefWidth - 1, unitSz.posx);

    // Padding toward above
    if (addedOffsetTL.getY() != 0)
    {
      int  num1stUnitX  = only1UnitX ? ibcRefWidth : numColsIn1stUnit;
      int  numLastUnitX = numColsInLastUnit;
      bool only1UnitY   = sameUnit(offset.getY() - 1, offset.getY() + addedOffsetTL.getY(), unitSzLog2.posy);
      int  num1stUnitY  = only1UnitY ? -addedOffsetTL.getY() : getNumSamplesInUnitLast(offset.getY() - 1, unitSz.posy); // Note: scan upward
      int  numLastUnitY = only1UnitY ? num1stUnitY           : getNumSamplesInUnitFirst(offset.getY() + addedOffsetTL.getY(), unitSz.posy);
      int  startUnitX   = numColsIn1stUnit - unitSz.posx;
      int  startUnitY   = only1UnitY ? -1 : (unitSz.posy - 1) - num1stUnitY;

      Pel*     p = (Pel*)refBuf.buf + addedOffsetTL.getX();
      Position pPos(offset.getX() + addedOffsetTL.getX(), offset.getY());
      for (int unitY = startUnitY; unitY >= addedOffsetTL.getY(); unitY -= unitSz.posy)
      {
        Pel* pPrev = p;
        int numYs = unitY == startUnitY ? num1stUnitY : (notLastUnitReverse(pPos.getY() + unitY, pPos.getY() + addedOffsetTL.getY(), unitSzLog2.posy) ? unitSz.posy : numLastUnitY);
        for (int unitX = startUnitX; unitX < ibcRefWidth; unitX += unitSz.posx)
        {
          int numXs = unitX == startUnitX ? num1stUnitX : (notLastUnit(pPos.getX() + unitX, pPos.getX() + ibcRefWidth - 1, unitSzLog2.posx) ? unitSz.posx : numLastUnitX);
          if (!cs.isDecomp(pPos.offset(unitX, unitY), chType))
          {
            unitX += unitSz.posx;
            for (; unitX < ibcRefWidth; unitX += unitSz.posx)
            {
              if (cs.isDecomp(pPos.offset(unitX, unitY), chType))
              {
                break;
              }
              numXs += (notLastUnit(pPos.getX() + unitX, pPos.getX() + ibcRefWidth - 1, unitSzLog2.posx) ? unitSz.posx : numLastUnitX);
            }

            Pel* pCur = pPrev - refBuf.stride;
            const int memSz = numXs * sizeof(Pel);
            for (int y = 0; y < numYs; ++y, pCur -= refBuf.stride)
            {
              memcpy(pCur, pPrev, memSz);
            }

            numXs += unitSz.posx; // Note: unitX already iterates to next unit, and thus numXs should be adjusted to make pPrev align with unitX
          }
          pPrev += numXs;
        }
        p -= (numYs * refBuf.stride);
      }
    }

    // Padding toward bottom
    if (addedOffsetBR.getY() != 0)
    {
      int  num1stUnitX  = only1UnitX ? ibcRefWidth : numColsIn1stUnit;
      int  numLastUnitX = numColsInLastUnit;
      bool only1UnitY   = sameUnit(offset.getY() + height, offset.getY() + height - 1  + addedOffsetBR.getY(), unitSzLog2.posy);
      int  num1stUnitY  = only1UnitY ? addedOffsetBR.getY() : getNumSamplesInUnitFirst(offset.getY() + height, unitSz.posy);
      int  numLastUnitY = only1UnitY ? num1stUnitY          : getNumSamplesInUnitLast(offset.getY() + height - 1  + addedOffsetBR.getY(), unitSz.posy);
      int  startUnitX   = numColsIn1stUnit - unitSz.posx;
      int  startUnitY   = only1UnitY ? 1 : num1stUnitY - (unitSz.posy - 1);
      
      Pel*     p = (Pel*)refBuf.buf + addedOffsetTL.getX() + (height - 1) * refBuf.stride;
      Position pPos(offset.getX() + addedOffsetTL.getX(), offset.getY() + height - 1);
      for (int unitY = startUnitY; unitY <= addedOffsetBR.getY(); unitY += unitSz.posy)
      {
        Pel* pPrev = p;
        int numYs = unitY == startUnitY ? num1stUnitY : (notLastUnit(pPos.getY() + unitY, pPos.getY() + addedOffsetBR.getY(), unitSzLog2.posy) ? unitSz.posy : numLastUnitY);
        for (int unitX = startUnitX; unitX < ibcRefWidth; unitX += unitSz.posx)
        {
          int numXs = unitX == startUnitX ? num1stUnitX : (notLastUnit(pPos.getX() + unitX, pPos.getX() + ibcRefWidth - 1, unitSzLog2.posx) ? unitSz.posx : numLastUnitX);
          if (!cs.isDecomp(pPos.offset(unitX, unitY), chType))
          {
            unitX += unitSz.posx;
            for (; unitX < ibcRefWidth; unitX += unitSz.posx)
            {
              if (cs.isDecomp(pPos.offset(unitX, unitY), chType))
              {
                break;
              }
              numXs += (notLastUnit(pPos.getX() + unitX, pPos.getX() + ibcRefWidth - 1, unitSzLog2.posx) ? unitSz.posx : numLastUnitX);
            }

            Pel* pCur = pPrev + refBuf.stride;
            const int memSz = numXs * sizeof(Pel);
            for (int y = 0; y < numYs; ++y, pCur += refBuf.stride)
            {
              memcpy(pCur, pPrev, memSz);
            }

            numXs += unitSz.posx; // Note: unitX already iterates to next unit, and thus numXs should be adjusted to make pPrev align with unitX
          }
          pPrev += numXs;
        }
        p += (numYs * refBuf.stride);
      }
    }
  }
#if JVET_AH0200_INTRA_TMP_BV_REORDER
  deltaX = xFilterTap == 0 ? 0 : deltaX;
  deltaY = yFilterTap == 0 ? 0 : deltaY;
  refBuf.buf    = localRefBuf.bufAt(-addedOffsetTL.getX() - deltaX, -addedOffsetTL.getY() - deltaY);
#endif
}
#endif

bool InterPrediction::isSubblockVectorSpreadOverLimit( int a, int b, int c, int d, int predType )
{
#if AFFINE_RM_CONSTRAIN
  return false;
#endif
  int s4 = ( 4 << 11 );
  int filterTap = 6;

  if ( predType == 3 )
  {
    int refBlkWidth  = std::max( std::max( 0, 4 * a + s4 ), std::max( 4 * c, 4 * a + 4 * c + s4 ) ) - std::min( std::min( 0, 4 * a + s4 ), std::min( 4 * c, 4 * a + 4 * c + s4 ) );
    int refBlkHeight = std::max( std::max( 0, 4 * b ), std::max( 4 * d + s4, 4 * b + 4 * d + s4 ) ) - std::min( std::min( 0, 4 * b ), std::min( 4 * d + s4, 4 * b + 4 * d + s4 ) );
    refBlkWidth  = ( refBlkWidth >> 11 ) + filterTap + 3;
    refBlkHeight = ( refBlkHeight >> 11 ) + filterTap + 3;

    if ( refBlkWidth * refBlkHeight > ( filterTap + 9 ) * ( filterTap + 9 ) )
    {
      return true;
    }
  }
  else
  {
    int refBlkWidth  = std::max( 0, 4 * a + s4 ) - std::min( 0, 4 * a + s4 );
    int refBlkHeight = std::max( 0, 4 * b ) - std::min( 0, 4 * b );
    refBlkWidth  = ( refBlkWidth >> 11 ) + filterTap + 3;
    refBlkHeight = ( refBlkHeight >> 11 ) + filterTap + 3;
    if ( refBlkWidth * refBlkHeight > ( filterTap + 9 ) * ( filterTap + 5 ) )
    {
      return true;
    }

    refBlkWidth  = std::max( 0, 4 * c ) - std::min( 0, 4 * c );
    refBlkHeight = std::max( 0, 4 * d + s4 ) - std::min( 0, 4 * d + s4 );
    refBlkWidth  = ( refBlkWidth >> 11 ) + filterTap + 3;
    refBlkHeight = ( refBlkHeight >> 11 ) + filterTap + 3;
    if ( refBlkWidth * refBlkHeight > ( filterTap + 5 ) * ( filterTap + 9 ) )
    {
      return true;
    }
  }
  return false;
}

#if GDR_ENABLED
#if JVET_Z0136_OOB
bool InterPrediction::xPredAffineBlk(const ComponentID& compID, const PredictionUnit& pu, const Picture* refPic,
                                     const Mv* _mv, PelUnitBuf& dstPic, const bool& bi, const ClpRng& clpRng,
                                     RefPicList eRefPicList, bool genChromaMv, const ScalingRatio scalingRatio)
#else
bool InterPrediction::xPredAffineBlk(const ComponentID &compID, const PredictionUnit &pu, const Picture *refPic,
                                     const Mv *_mv, PelUnitBuf &dstPic, const bool bi, const ClpRng &clpRng,
                                     bool genChromaMv, const ScalingRatio scalingRatio)
#endif
#else
#if JVET_Z0136_OOB
void InterPrediction::xPredAffineBlk(const ComponentID& compID, const PredictionUnit& pu, const Picture* refPic,
                                     const Mv* _mv, PelUnitBuf& dstPic, const bool& bi, const ClpRng& clpRng,
                                     RefPicList eRefPicList, bool genChromaMv, const ScalingRatio scalingRatio)
#else
void InterPrediction::xPredAffineBlk(const ComponentID &compID, const PredictionUnit &pu, const Picture *refPic,
                                     const Mv *_mv, PelUnitBuf &dstPic, const bool bi, const ClpRng &clpRng,
                                     bool genChromaMv, const ScalingRatio scalingRatio)
#endif
#endif
{
  JVET_J0090_SET_REF_PICTURE(refPic, compID);

  const ChromaFormat &chFmt = pu.chromaFormat;

  const CodingStructure &cs  = *pu.cs;
  const SPS &            sps = *cs.sps;
  const PPS &            pps = *cs.pps;
  const PicHeader &      ph  = *cs.picHeader;

#if GDR_ENABLED
  bool allOk = true;
  const bool isEncodeGdrClean = sps.getGDREnabledFlag() && cs.pcv->isEncoder
                                && ((cs.picture->gdrParam.inGdrInterval && cs.isClean(pu.Y().topRight(), ChannelType::LUMA))
                                    || cs.picture->gdrParam.verBoundary == -1);
  const int pux = pu.lx();
  const int puy = pu.ly();
#endif
#if INTER_LIC
  Pel* refLeftTemplate = m_pcLICRefLeftTemplate[m_iRefListIdx][compID];
  Pel* refAboveTemplate = m_pcLICRefAboveTemplate[m_iRefListIdx][compID];
  Pel* recLeftTemplate = m_pcLICRecLeftTemplate[compID];
  Pel* recAboveTemplate = m_pcLICRecAboveTemplate[compID];
  int numTemplate[2] = { 0 , 0 }; // 0:Above, 1:Left
#endif
  const int widthLuma  = pu.Y().width;
  const int heightLuma = pu.Y().height;

#if AFFINE_MMVD_FAST_MC || AFFINE_MC_ENHANCEMENT
  int sbWidth = AFFINE_SUBBLOCK_SIZE;
  int sbHeight = AFFINE_SUBBLOCK_SIZE;
#else
  const int sbWidth  = AFFINE_SUBBLOCK_SIZE;
  const int sbHeight = AFFINE_SUBBLOCK_SIZE;
#endif

  const bool isRefScaled = refPic->isRefScaled(&sps, &pps);

  const int dstExtW = (sbWidth + PROF_BORDER_EXT_W * 2 + 7) & ~7;
  const int dstExtH = sbHeight + PROF_BORDER_EXT_H * 2;
  PelBuf    dstExtBuf(m_filteredBlockTmp[1][compID], dstExtW, dstExtH);
#if IF_12TAP
  const int refExtH = dstExtH + NTAPS_LUMA_12TAP - 1;
#else
  const int refExtH = dstExtH + MAX_FILTER_SIZE - 1;
#endif
  PelBuf    tmpBuf  = PelBuf(m_filteredBlockTmp[0][compID], dstExtW, refExtH);

  PelBuf &dstBuf = dstPic.bufs[compID];

  const bool wrapAroundEnabled = refPic->isWrapAroundEnabled(&sps, &pps);

  int dmvHorX = 0;
  int dmvHorY = 0;
  int dmvVerX = 0;
  int dmvVerY = 0;

  constexpr int PREC = MAX_CU_DEPTH;

  bool enableProfTmp = compID == COMPONENT_Y && !ph.getProfDisabledFlag() && !isRefScaled && !m_skipProf;

#if AFFINE_MC_ENHANCEMENT
  const int scaleX = ::getComponentScaleX(compID, chFmt);
  const int scaleY = ::getComponentScaleY(compID, chFmt);
  const int width  = widthLuma >> scaleX;
  const int height = heightLuma >> scaleY;
  bool enable1x1 = !m_encOnly;
#if IF_12TAP
  bool highPrec64MC = false;
#endif
#if AFFINE_MMVD
#if SPEEDUP_PIXEL_AFFINE_MC
  enable1x1 &= !(pu.cu->geoFlag == false
      && pu.afMmvdFlag == true
#if INTER_LIC
      && pu.affineOppositeLic == false
#endif
      );
#else
  if (compID == COMPONENT_Y)
  {
    enable1x1 &= ((pu.mmvdEncOptMode & 3) != 3);
  }
#endif
#endif
#if ENABLE_OBMC && !JVET_AL0079_AFFINE_MC_OBMC_CONDITION
  if (compID == COMPONENT_Y && pu.cu->cs->sps->getUseOBMC() == true && pu.cu->obmcFlag == true)
  {
    if (pu.mergeFlag)
    {
      if (!m_neighbSccChecked)
      {
        m_nbIsSCC = isSCC(pu);
        m_neighbSccChecked = true;
      }
      if (m_nbIsSCC == false)
      {
        enable1x1 = false;
      }
      else
      {
        pu.cu->obmcFlag = false;
      }
    }
    else
    {
      enable1x1 = false;
    }
  }
#endif
  if (enable1x1)
  {
    int maxSbWidth  = std::min(AFFINE_SUBBLOCK_SIZE, width); //width;
    int maxSbHeight = std::min(AFFINE_SUBBLOCK_SIZE, height); //height;
    int enable1x1Th = 1 << (PREC - 1); // Half pel
    dmvHorX = (_mv[1] - _mv[0]).getHor() * (1 << (PREC - floorLog2(width)));
    dmvHorY = (_mv[1] - _mv[0]).getVer() * (1 << (PREC - floorLog2(width)));
    if (pu.cu->affineType == AffineModel::_6_PARAMS)
    {
      dmvVerX = (_mv[2] - _mv[0]).getHor() * (1 << (PREC - floorLog2(height)));
      dmvVerY = (_mv[2] - _mv[0]).getVer() * (1 << (PREC - floorLog2(height)));
    }
    else
    {
      dmvVerX = -dmvHorY;
      dmvVerY = dmvHorX;
    }
    if (dmvHorX == 0 && dmvHorY == 0)
    {
      sbWidth = maxSbWidth;
    }
    else
    {
      sbWidth = 1;
      int maxDmv = std::max(abs(dmvHorX), abs(dmvHorY)) * sbWidth;
      while (maxDmv < enable1x1Th && sbWidth < maxSbWidth)
      {
        sbWidth <<= 1;
        maxDmv <<= 1;
      }
    }
    if (dmvVerX == 0 && dmvVerY == 0)
    {
      sbHeight = maxSbHeight;
    }
    else
    {
      sbHeight = 1;
      int maxDmv = std::max(abs(dmvVerX), abs(dmvVerY)) * sbHeight;
      while (maxDmv < enable1x1Th && sbHeight < maxSbHeight)
      {
        sbHeight <<= 1;
        maxDmv <<= 1;
      }
    }
    enable1x1 = enable1x1 && (sbWidth < AFFINE_SUBBLOCK_SIZE || sbHeight < AFFINE_SUBBLOCK_SIZE);
  }
  enableProfTmp &= !enable1x1;
  if (enable1x1)
  {
    // prepare pixel base MV
    int iMvScaleHor = _mv[0].getHor() << PREC;
    int iMvScaleVer = _mv[0].getVer() << PREC;
    int mvScaleHorLine = iMvScaleHor + ((dmvHorX * sbWidth + dmvVerX * sbHeight) >> 1);
    int mvScaleVerLine = iMvScaleVer + ((dmvHorY * sbWidth + dmvVerY * sbHeight) >> 1);
    int mvScaleHorBlk = mvScaleHorLine;
    int mvScaleVerBlk = mvScaleVerLine;
    int deltaMvHorXBlk = dmvHorX * sbWidth;
    int deltaMvHorYBlk = dmvHorY * sbWidth;
    int deltaMvVerXBlk = dmvVerX * sbHeight;
    int deltaMvVerYBlk = dmvVerY * sbHeight;
    int shift = PREC - 4 + MV_FRACTIONAL_BITS_INTERNAL;
    if (compID != COMPONENT_Cr)
    {
      for (int h = 0; h < height; h += sbHeight)
      {
        mvScaleHorBlk = mvScaleHorLine;
        mvScaleVerBlk = mvScaleVerLine;
        for (int w = 0; w < width; w += sbWidth)
        {
          m_pixelAffineMotionBuf[w][h].hor = mvScaleHorBlk;
          m_pixelAffineMotionBuf[w][h].ver = mvScaleVerBlk;
          m_pixelAffineMotionBuf[w][h] >>= shift;
          m_pixelAffineMotionBuf[w][h].clipToStorageBitDepth();
#if IF_12TAP
          if (compID == COMPONENT_Y)
          {
            highPrec64MC = true;
            m_pixelAffineMotion64Buf[w][h].hor = mvScaleHorBlk;
            m_pixelAffineMotion64Buf[w][h].ver = mvScaleVerBlk;
            m_pixelAffineMotion64Buf[w][h] >>= (shift - 2);
            m_pixelAffineMotion64Buf[w][h].clipToStorageBitDepth();
          }
#endif
          m_wrapRefBuf[w][h] = false;
          // clip and scale
          if (wrapAroundEnabled)
          {
            m_wrapRefBuf[w][h] = wrapClipMv(m_pixelAffineMotionBuf[w][h], Position(pu.Y().x + w, pu.Y().y + h), Size(sbWidth, sbHeight), &sps, pu.cs->pps);
          }
          else if (!isRefScaled)
          {
            clipMv(m_pixelAffineMotionBuf[w][h], Position(pu.Y().x + w, pu.Y().y + h), Size(sbWidth, sbHeight), *pu.cs->sps, *pu.cs->pps);
          }
#if GDR_ENABLED
          if (isEncodeGdrClean)
          {
            const Position subPuPos = Position(pux + (w + sbWidth), puy + (h + sbHeight));

            const bool puClean = cs.isClean(subPuPos, m_pixelAffineMotionBuf[w][h], refPic);

            allOk = allOk && puClean;
          }
#endif
          mvScaleHorBlk += deltaMvHorXBlk;
          mvScaleVerBlk += deltaMvHorYBlk;
        }
        mvScaleHorLine += deltaMvVerXBlk;
        mvScaleVerLine += deltaMvVerYBlk;
      }
    }
#if INTER_LIC
    if (pu.cu->licFlag && !(genChromaMv && compID == COMPONENT_Y))
    {
      int sbW = std::max(sbWidth, AFFINE_SUBBLOCK_SIZE);
      int sbH = std::max(sbHeight, AFFINE_SUBBLOCK_SIZE);
      if (bi)
      {
        for (int h = 0; h < height; h += sbH)
        {
          xGetSublkTemplateAndRef(*pu.cu, compID, *refPic, m_pixelAffineMotionBuf[0][h], sbW, sbH, 0, h, m_numTemplate[compID], refLeftTemplate, refAboveTemplate, recLeftTemplate, recAboveTemplate, (m_iRefListIdx == 0 ? true : false), true
            , &scalingRatio
          );
        }
        for (int w = sbW; w < width; w += sbW)
        {
          xGetSublkTemplateAndRef(*pu.cu, compID, *refPic, m_pixelAffineMotionBuf[w][0], sbW, sbH, w, 0, m_numTemplate[compID], refLeftTemplate, refAboveTemplate, recLeftTemplate, recAboveTemplate, (m_iRefListIdx == 0 ? true : false), true
            , &scalingRatio
          );
        }
      }
      else
      {
        for (int h = 0; h < height; h += sbH)
        {
          xGetSublkTemplate(*pu.cu, compID, *refPic, m_pixelAffineMotionBuf[0][h], sbW, sbH, 0, h, numTemplate, refLeftTemplate, refAboveTemplate, recLeftTemplate, recAboveTemplate
            , &scalingRatio
          );
        }
        for (int w = sbW; w < width; w += sbW)
        {
          xGetSublkTemplate(*pu.cu, compID, *refPic, m_pixelAffineMotionBuf[w][0], sbW, sbH, w, 0, numTemplate, refLeftTemplate, refAboveTemplate, recLeftTemplate, recAboveTemplate
            , &scalingRatio
          );
        }
      }
    }
#endif
  }
  else
#endif
  if (compID == COMPONENT_Y || genChromaMv || chFmt == ChromaFormat::_444)
  {
    const Mv &mvLT = _mv[0];
    const Mv &mvRT = _mv[1];
    const Mv &mvLB = _mv[2];

    dmvHorX = (mvRT - mvLT).getHor() * (1 << (PREC - floorLog2(widthLuma)));
    dmvHorY = (mvRT - mvLT).getVer() * (1 << (PREC - floorLog2(widthLuma)));
    if (pu.cu->affineType == AffineModel::_6_PARAMS)
    {
      dmvVerX = (mvLB - mvLT).getHor() * (1 << (PREC - floorLog2(heightLuma)));
      dmvVerY = (mvLB - mvLT).getVer() * (1 << (PREC - floorLog2(heightLuma)));
    }
    else
    {
      dmvVerX = -dmvHorY;
      dmvVerY = dmvHorX;
    }

    if (dmvHorX == 0 && dmvHorY == 0 && dmvVerX == 0 && dmvVerY == 0)
    {
      enableProfTmp = false;
    }

    const bool largeMvGradient = isSubblockVectorSpreadOverLimit(dmvHorX, dmvHorY, dmvVerX, dmvVerY, pu.interDir);
    if (largeMvGradient)
    {
      enableProfTmp = false;
    }

    const int baseHor = mvLT.getHor() * (1 << PREC);
    const int baseVer = mvLT.getVer() * (1 << PREC);

#if AFFINE_MMVD_FAST_MC
    bool useFastMC = compID == COMPONENT_Y && m_useFastAffineMC && !largeMvGradient;
    if (useFastMC)
    {
      // derive subblock width and height;
      const int maxWidth4MC = widthLuma;
      const int maxHeight4MC = heightLuma;

      int TH = 1 << (PREC - 1);
      if (dmvHorX == 0 && dmvHorY == 0)
      {
        sbWidth = maxWidth4MC;
      }
      else
      {
        int maxDmv = std::max(abs(dmvHorX), abs(dmvHorY)) * sbWidth;
        while (maxDmv < TH && sbWidth < maxWidth4MC)
        {
          sbWidth <<= 1;
          maxDmv <<= 1;
        }
      }

      if (dmvVerX == 0 && dmvVerY == 0)
      {
        sbHeight = maxHeight4MC;
      }
      else
      {
        int maxDmv = std::max(abs(dmvVerX), abs(dmvVerY)) * sbHeight;
        while (maxDmv < TH && sbHeight < maxHeight4MC)
        {
          sbHeight <<= 1;
          maxDmv <<= 1;
        }
      }

#if IF_12TAP
      const int filterSize = isLuma(compID) ? NTAPS_LUMA_12TAP : NTAPS_CHROMA_6TAP;
      const int rowsAbove = (filterSize - 1) >> 1;
#else
      const int filterSize = isLuma(compID) ? NTAPS_LUMA_AFFINE : NTAPS_CHROMA_AFFINE;
      const int rowsAbove = (filterSize - 1) >> 1;
#endif
      const ptrdiff_t dstStride = dstBuf.stride;
      const bool isLast = !bi;
      Mv curMv;
      for (int h = 0; h < heightLuma; h += sbHeight)
      {
        for (int w = 0; w < widthLuma; w += sbWidth)
        {
          const int weightHor = (sbWidth >> 1) + w;
          const int weightVer = (sbHeight >> 1) + h;

          curMv.hor = baseHor + dmvHorX * weightHor + dmvVerX * weightVer;
          curMv.ver = baseVer + dmvHorY * weightHor + dmvVerY * weightVer;

          curMv >>= PREC - 4 + MV_FRACTIONAL_BITS_INTERNAL;
          curMv.clipToStorageBitDepth();

          bool wrapRef = false;

          if (wrapAroundEnabled)
          {
            wrapRef = wrapClipMv(curMv, Position(pu.Y().x + w, pu.Y().y + h),
              Size(sbWidth, sbHeight), &sps, &pps);
          }
          else if (!isRefScaled)
          {
            clipMv(curMv, pu.lumaPos(), pu.lumaSize(), sps, pps);
          }
#if JVET_Z0136_OOB
          if (compID == COMPONENT_Y && pu.interDir == 3)
          {
            bool* pMcMask = pu.cs->mcMask[int(eRefPicList)] + w + h * widthLuma;

            isMvOOBSubBlk(curMv, Position(pu.Y().x + w, pu.Y().y + h), Size(sbWidth, sbHeight),
              pu.cu->slice->getSPS(), pu.cu->slice->getPPS(), pMcMask, widthLuma, nullptr, 0, true);
          }
#endif
#if GDR_ENABLED
          if (isEncodeGdrClean)
          {
            const Position subPuPos = Position(pux + (w + sbWidth), puy + (h + sbHeight));

            const bool puClean = cs.isClean(subPuPos, curMv, refPic);

            allOk = allOk && puClean;
          }
#endif
#if IF_12TAP
          const auto filterIdx = InterpolationFilter::Filter::DEFAULT_12TAP;
#else
          const auto filterIdx = InterpolationFilter::Filter::AFFINE;
#endif
          if (isRefScaled)
          {
            xPredInterBlkRPR(scalingRatio, sps, pps,
              CompArea(compID, chFmt, pu.blocks[compID].offset(w, h), Size(sbWidth, sbHeight)), refPic,
              curMv, dstBuf.buf + w + h * dstBuf.stride, dstBuf.stride, bi, wrapRef, clpRng, filterIdx);
          }
          else
          {
            // get the MV in high precision
            int xFrac, yFrac, xInt, yInt;

            xInt = curMv.getHor() >> MV_FRAC_BITS_LUMA;
            xFrac = curMv.getHor() & MV_FRAC_MASK_LUMA;
            yInt = curMv.getVer() >> MV_FRAC_BITS_LUMA;
            yFrac = curMv.getVer() & MV_FRAC_MASK_LUMA;


            const CPelBuf refBuf = refPic->getRecoBuf(
              CompArea(compID, chFmt, pu.blocks[compID].offset(xInt + w, yInt + h), pu.blocks[compID]), wrapRef);

            const Pel* ref = refBuf.buf;
            const ptrdiff_t refStride = refBuf.stride;

            Pel* dst = dstBuf.buf + w + h * dstBuf.stride;

            if (yFrac == 0)
            {
              m_if.filterHor(compID, ref, refStride, dst, dstStride, sbWidth, sbHeight, xFrac, isLast, clpRng, filterIdx);
            }
            else if (xFrac == 0)
            {
              m_if.filterVer(compID, ref, refStride, dst, dstStride, sbWidth, sbHeight, yFrac, true, isLast, clpRng,
                filterIdx);
            }
            else
            {
#if IF_12TAP_SIMD
              if (compID == COMPONENT_Y && sbWidth == 4 && sbHeight == 4)
              {
                m_if.filter4x4(clpRng, (Pel*)ref, refStride, dst, dstStride, xFrac, yFrac, isLast);
              }
              else
              {
#endif
                m_if.filterHor(compID, ref - rowsAbove * refStride, refStride, tmpBuf.buf, tmpBuf.stride, sbWidth,
                  sbHeight + filterSize - 1, xFrac, false, clpRng, filterIdx);
                JVET_J0090_SET_CACHE_ENABLE(false);
                m_if.filterVer(compID, tmpBuf.buf + rowsAbove * tmpBuf.stride, tmpBuf.stride, dst, dstStride, sbWidth,
                  sbHeight, yFrac, false, isLast, clpRng, filterIdx);
                JVET_J0090_SET_CACHE_ENABLE(true);
#if IF_12TAP_SIMD
              }
#endif
            }
          }
        }
      }
#if GDR_ENABLED
      return allOk;
#else
      return;
#endif
    }
#endif
    for (int h = 0; h < heightLuma; h += sbHeight)
    {
      for (int w = 0; w < widthLuma; w += sbWidth)
      {
        const int weightHor = largeMvGradient ? widthLuma >> 1 : (sbWidth >> 1) + w;
        const int weightVer = largeMvGradient ? heightLuma >> 1 : (sbHeight >> 1) + h;

        Mv tmpMv;

        tmpMv.hor = baseHor + dmvHorX * weightHor + dmvVerX * weightVer;
        tmpMv.ver = baseVer + dmvHorY * weightHor + dmvVerY * weightVer;
#if AFFINE_MC_ENHANCEMENT && IF_12TAP
        if (compID == COMPONENT_Y)
        {
          highPrec64MC = true;
          m_pixelAffineMotion64Buf[w][h].hor = tmpMv.hor;
          m_pixelAffineMotion64Buf[w][h].ver = tmpMv.ver;
          m_pixelAffineMotion64Buf[w][h] >>= (PREC - 4 + MV_FRACTIONAL_BITS_INTERNAL - 2);
          m_pixelAffineMotion64Buf[w][h].clipToStorageBitDepth();
        }
#endif

        tmpMv >>= PREC - 4 + MV_FRACTIONAL_BITS_INTERNAL;
        tmpMv.clipToStorageBitDepth();

        m_storedMv[h / AFFINE_SUBBLOCK_SIZE * MVBUFFER_SIZE + w / AFFINE_SUBBLOCK_SIZE] = tmpMv;
      }
    }

    if (enableProfTmp && m_skipProfCond)
    {
      const int profThres = (m_biPredSearchAffine ? 2 : 1) << PREC;

      if (abs(dmvHorX) <= profThres && abs(dmvHorY) <= profThres && abs(dmvVerX) <= profThres
          && abs(dmvVerY) <= profThres)
      {
        // Skip PROF during search when the adjustment is expected to be small
        enableProfTmp = false;
      }
    }
  }

#if AFFINE_MMVD
  enableProfTmp &= ((pu.mmvdEncOptMode & 3) != 3); // encoder-only
#endif
  enableProfTmp &= !genChromaMv;
  const bool enableProf = enableProfTmp;
  const bool isLast     = !enableProf && !bi;

  int dMvScaleHor[AFFINE_SUBBLOCK_SIZE * AFFINE_SUBBLOCK_SIZE];
  int dMvScaleVer[AFFINE_SUBBLOCK_SIZE * AFFINE_SUBBLOCK_SIZE];

  if (enableProf)
  {
    for (int y = 0; y < sbHeight; y++)
    {
      for (int x = 0; x < sbWidth; x++)
      {
        const int wx = 2 * x - (sbWidth - 1);
        const int wy = 2 * y - (sbHeight - 1);

        dMvScaleHor[y * sbWidth + x] = wx * dmvHorX + wy * dmvVerX;
        dMvScaleVer[y * sbWidth + x] = wx * dmvHorY + wy * dmvVerY;
      }
    }

#if CTU_256
    const int mvShift = MAX_CU_DEPTH;
    const int dmvLimit = (1 << 5) - 1; // this means the maximum magnitude of dmv is half pel. The target MV precision is 1/64, thus the bit shift is 5
#else
    // NOTE: the shift value is 7 and not 8 as in section 8.5.5.9 of the spec because
    // the values dMvScaleHor/dMvScaleVer are half of diffMvLX (which are always even
    // in equations 876 and 877)
    const int mvShift  = 7;
    const int dmvLimit = (1 << 5) - 1;
#endif

    const int sz = sbWidth * sbHeight;

    if (!g_pelBufOP.roundIntVector)
    {
      for (int idx = 0; idx < sz; idx++)
      {
        Mv tmpMv(dMvScaleHor[idx], dMvScaleVer[idx]);
#if CTU_256
        tmpMv >>= mvShift;
#else
        tmpMv >>= 7;
#endif
        dMvScaleHor[idx] = Clip3(-dmvLimit, dmvLimit, tmpMv.getHor());
        dMvScaleVer[idx] = Clip3(-dmvLimit, dmvLimit, tmpMv.getVer());
      }
    }
    else
    {
      g_pelBufOP.roundIntVector(dMvScaleHor, sz, mvShift, dmvLimit);
      g_pelBufOP.roundIntVector(dMvScaleVer, sz, mvShift, dmvLimit);
    }
  }

  // get prediction block by block
#if !AFFINE_MC_ENHANCEMENT
  const int scaleX = ::getComponentScaleX(compID, chFmt);
  const int scaleY = ::getComponentScaleY(compID, chFmt);

  const int width  = widthLuma >> scaleX;
  const int height = heightLuma >> scaleY;
#endif

#if !JVET_AJ0085_SUBBLOCK_MERGE_MODE_EXTENSION
  CHECK(sbWidth > width, "Subblock width > block width");
  CHECK(sbHeight > height, "Subblock height > block height");
#endif
#if JVET_Z0136_OOB
  if (compID == COMPONENT_Y && pu.interDir == 3)
  {
    bool* pMcMask = pu.cs->mcMask[int(eRefPicList)];
    memset(pMcMask, false, width * height);
    bool* pMcMaskChroma  = pu.cs->mcMaskChroma[int(eRefPicList)];
    int   chromaScale    = getComponentScaleX(COMPONENT_Cb, m_currChromaFormat);
    int   cxWidthChroma  = width >> chromaScale;
    int   cxHeightChroma = height >> chromaScale;
    memset(pMcMaskChroma, false, cxWidthChroma * cxHeightChroma);
  }
#endif
#if JVET_AJ0085_SUBBLOCK_MERGE_MODE_EXTENSION
  const int offsetChromaX = (width  >= AFFINE_SUBBLOCK_SIZE) ? scaleX : 0;
  const int offsetChromaY = (height >= AFFINE_SUBBLOCK_SIZE) ? scaleY : 0;

  sbWidth  = std::min(width,  sbWidth);
  sbHeight = std::min(height, sbHeight);
#else
  const int offsetChromaX = scaleX;
  const int offsetChromaY = scaleY;
#endif
  for (int h = 0; h < height; h += sbHeight)
  {
    for (int w = 0; w < width; w += sbWidth)
    {
      Mv curMv;
#if INTER_LIC
      Mv curMvHighPrec;
#endif

      const int hLuma = h << scaleY;
      const int wLuma = w << scaleX;

      const ptrdiff_t idx = hLuma / AFFINE_SUBBLOCK_SIZE * MVBUFFER_SIZE + wLuma / AFFINE_SUBBLOCK_SIZE;

#if AFFINE_MC_ENHANCEMENT
      if (enable1x1)
      {
        curMv = m_pixelAffineMotionBuf[w][h];
      }
      else
#endif
      if (compID == COMPONENT_Y || chFmt == ChromaFormat::_444)
      {
        curMv = m_storedMv[idx];
      }
      else
      {
        curMv = m_storedMv[idx] + m_storedMv[idx + offsetChromaY * MVBUFFER_SIZE + offsetChromaX];
        curMv >>= 1;
      }

      bool wrapRef = false;

      if (wrapAroundEnabled)
      {
#if AFFINE_MC_ENHANCEMENT
        if (enable1x1)
        {
          wrapRef = m_wrapRefBuf[w][h];
        }
        else
#endif
        wrapRef = wrapClipMv(curMv, Position(pu.Y().x + wLuma, pu.Y().y + hLuma),
                             Size(sbWidth << scaleX, sbHeight << scaleY), &sps, &pps);
      }
      else if (!isRefScaled)
      {
        clipMv(curMv, pu.lumaPos(), pu.lumaSize(), sps, pps);
      }
#if JVET_Z0136_OOB
      if (compID == COMPONENT_Y && pu.interDir == 3)
      {
        int   chromaScale = getComponentScaleX(COMPONENT_Cb, m_currChromaFormat);
        bool* pMcMask     = pu.cs->mcMask[int(eRefPicList)] + w + h * width;
        bool* pMcMaskChroma =
          pu.cs->mcMaskChroma[int(eRefPicList)] + (w >> chromaScale) + (h >> chromaScale) * (width >> chromaScale);
        ptrdiff_t cxWidthChroma = (width >> chromaScale);

          isMvOOBSubBlk(curMv, Position(pu.Y().x + w, pu.Y().y + h), Size(sbWidth, sbHeight),
                        pu.cu->slice->getSPS(), pu.cu->slice->getPPS(), pMcMask, width, pMcMaskChroma, cxWidthChroma);
      }
#endif
#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        const Position subPuPos = Position(pux + ((w + sbWidth) << scaleX), puy + ((h + sbHeight) << scaleY));

        const bool puClean = cs.isClean(subPuPos, curMv, refPic);

        allOk = allOk && puClean;
      }
#endif
      if (genChromaMv && compID == COMPONENT_Y)
      {
        continue;
      }
#if IF_12TAP
      const auto filterIdx = InterpolationFilter::Filter::DEFAULT_12TAP;
#else
      const auto filterIdx = InterpolationFilter::Filter::AFFINE;
#endif
#if INTER_LIC
#if AFFINE_MC_ENHANCEMENT
      if (enable1x1)
      {
        // LIC model already derived
      }
      else
#endif
      if (pu.cu->licFlag && (w == 0 || h == 0))
      {
        if (bi)
        {
          if (compID == COMPONENT_Y)
          {
            m_useHighPrecMv = true;
            curMvHighPrec.hor = curMv.hor << 2;
            curMvHighPrec.ver = curMv.ver << 2;
            xGetSublkTemplateAndRef(*pu.cu, compID, *refPic, curMvHighPrec, sbWidth, sbHeight, w, h, m_numTemplate[compID], refLeftTemplate, refAboveTemplate, recLeftTemplate, recAboveTemplate, (m_iRefListIdx == 0 ? true : false), true
              , &scalingRatio
            );
            m_useHighPrecMv = false;
          }
          else
          {
            xGetSublkTemplateAndRef(*pu.cu, compID, *refPic, curMv, sbWidth, sbHeight, w, h, m_numTemplate[compID], refLeftTemplate, refAboveTemplate, recLeftTemplate, recAboveTemplate, (m_iRefListIdx == 0 ? true : false), true
              , &scalingRatio
            );
          }
        }
        else
        {
          if (compID == COMPONENT_Y)
          {
            m_useHighPrecMv = true;
            curMvHighPrec.hor = curMv.hor << 2;
            curMvHighPrec.ver = curMv.ver << 2;
            xGetSublkTemplate(*pu.cu, compID, *refPic, curMvHighPrec, sbWidth, sbHeight, w, h, numTemplate, refLeftTemplate, refAboveTemplate, recLeftTemplate, recAboveTemplate
              , &scalingRatio
            );
            m_useHighPrecMv = false;
          }
          else
            xGetSublkTemplate(*pu.cu, compID, *refPic, curMv, sbWidth, sbHeight, w, h, numTemplate, refLeftTemplate, refAboveTemplate, recLeftTemplate, recAboveTemplate
            , &scalingRatio
          );
        }
      }
#endif
      if( isRefScaled )
      {
        CHECK(enableProf, "PROF should be disabled with RPR");
        xPredInterBlkRPR(scalingRatio, sps, pps,
                         CompArea(compID, chFmt, pu.blocks[compID].offset(w, h), Size(sbWidth, sbHeight)), refPic,
                         curMv, dstBuf.buf + w + h * dstBuf.stride, dstBuf.stride, bi, wrapRef, clpRng, filterIdx);
      }
      else
      {
        // get the MV in high precision
        int xFrac, yFrac, xInt, yInt;

        if (isLuma(compID))
        {
          xInt  = curMv.getHor() >> MV_FRAC_BITS_LUMA;
          xFrac = curMv.getHor() & MV_FRAC_MASK_LUMA;
          yInt  = curMv.getVer() >> MV_FRAC_BITS_LUMA;
          yFrac = curMv.getVer() & MV_FRAC_MASK_LUMA;
        }
        else
        {
          xInt  = curMv.getHor() * (1 << (1 - scaleX)) >> MV_FRAC_BITS_CHROMA;
          xFrac = curMv.getHor() * (1 << (1 - scaleX)) & MV_FRAC_MASK_CHROMA;
          yInt  = curMv.getVer() * (1 << (1 - scaleY)) >> MV_FRAC_BITS_CHROMA;
          yFrac = curMv.getVer() * (1 << (1 - scaleY)) & MV_FRAC_MASK_CHROMA;
        }

        const CPelBuf refBuf = refPic->getRecoBuf(
          CompArea(compID, chFmt, pu.blocks[compID].offset(xInt + w, yInt + h), pu.blocks[compID]), wrapRef);

        const Pel *ref       = refBuf.buf;
        const ptrdiff_t refStride = refBuf.stride;

        Pel *dst =
          enableProf ? dstExtBuf.bufAt(PROF_BORDER_EXT_W, PROF_BORDER_EXT_H) : dstBuf.buf + w + h * dstBuf.stride;
        const ptrdiff_t dstStride = enableProf ? dstExtBuf.stride : dstBuf.stride;

#if AFFINE_MC_ENHANCEMENT && IF_12TAP
        int highPrecMcIntX = m_pixelAffineMotion64Buf[w][h].hor >> 6;
        int highPrecMcIntY = m_pixelAffineMotion64Buf[w][h].ver >> 6;
        if (highPrec64MC == true && highPrecMcIntX == xInt && highPrecMcIntY == yInt)
        {
          int highPrecMcFracX = m_pixelAffineMotion64Buf[w][h].hor & 63;
          int highPrecMcFracY = m_pixelAffineMotion64Buf[w][h].ver & 63;
          if (highPrecMcFracX == 0 && highPrecMcFracY == 0)
          {
            m_if.m_filterCopy[1/*isFirst*/][isLast](clpRng, ref, refStride, dst, dstStride, sbWidth, sbHeight, false);
          }
          else if (highPrecMcFracY == 0)
          {
            m_if.m_filterHor[InterpolationFilter::_12_TAPS/*12-tap*/][1/*isFirst*/][isLast](clpRng, ref, refStride, dst, dstStride, sbWidth, sbHeight, InterpolationFilter::m_lumaFilter64[highPrecMcFracX]);
          }
          else if (highPrecMcFracX == 0)
          {
            m_if.m_filterVer[InterpolationFilter::_12_TAPS/*12-tap*/][1/*isFirst*/][isLast](clpRng, ref, refStride, dst, dstStride, sbWidth, sbHeight, InterpolationFilter::m_lumaFilter64[highPrecMcFracY]);
          }
          else
          {
            const int filterSize = NTAPS_LUMA_12TAP;
            const int rowsAbove = (filterSize - 1) >> 1;
            m_if.m_filterHor[InterpolationFilter::_12_TAPS/*12-tap*/][1/*isFirst*/][false](clpRng, ref - rowsAbove * refStride, refStride, tmpBuf.buf, tmpBuf.stride,
                                                               sbWidth, sbHeight + filterSize - 1, InterpolationFilter::m_lumaFilter64[highPrecMcFracX]);
            JVET_J0090_SET_CACHE_ENABLE(false);
            m_if.m_filterVer[InterpolationFilter::_12_TAPS/*12-tap*/][0/*isFirst*/][isLast](clpRng, tmpBuf.buf + rowsAbove * tmpBuf.stride, tmpBuf.stride, dst, dstStride,
                                                                sbWidth, sbHeight, InterpolationFilter::m_lumaFilter64[highPrecMcFracY]);
            JVET_J0090_SET_CACHE_ENABLE(true);
          }
        }
        else
#endif
        if (yFrac == 0)
        {
          m_if.filterHor(compID, ref, refStride, dst, dstStride, sbWidth, sbHeight, xFrac, isLast, clpRng, filterIdx);
        }
        else if (xFrac == 0)
        {
          m_if.filterVer(compID, ref, refStride, dst, dstStride, sbWidth, sbHeight, yFrac, true, isLast, clpRng,
                         filterIdx);
        }
        else
        {
#if IF_12TAP
          const int filterSize = isLuma(compID) ? NTAPS_LUMA_12TAP : NTAPS_CHROMA_6TAP;
          const int rowsAbove = (filterSize - 1) >> 1;
#else
          const int filterSize = isLuma(compID) ? NTAPS_LUMA_AFFINE : NTAPS_CHROMA_AFFINE;
          const int rowsAbove  = (filterSize - 1) >> 1;
#endif
#if IF_12TAP_SIMD
          if (compID == COMPONENT_Y && sbWidth == 4 && sbHeight == 4)
          {
            m_if.filter4x4(clpRng, (Pel*)ref, refStride, dst, dstStride, xFrac, yFrac, isLast);
          }
          else 
          {
#endif
            m_if.filterHor(compID, ref - rowsAbove * refStride, refStride, tmpBuf.buf, tmpBuf.stride, sbWidth,
                           sbHeight + filterSize - 1, xFrac, false, clpRng, filterIdx);
            JVET_J0090_SET_CACHE_ENABLE(false);
            m_if.filterVer(compID, tmpBuf.buf + rowsAbove * tmpBuf.stride, tmpBuf.stride, dst, dstStride, sbWidth,
                           sbHeight, yFrac, false, isLast, clpRng, filterIdx);
            JVET_J0090_SET_CACHE_ENABLE(true);
#if IF_12TAP_SIMD
          }
#endif
        }

        if (enableProf)
        {
          const int shift = IF_INTERNAL_FRAC_BITS(clpRng.bd);
          CHECKD(shift < 0, "shift must be positive");
          const int xOffset = xFrac >> (MV_FRAC_BITS_LUMA - 1);
          const int yOffset = yFrac >> (MV_FRAC_BITS_LUMA - 1);

          // NOTE: corners don't need to be padded
          const Pel *refPel = ref + yOffset * refStride + xOffset;
          Pel *      dstPel = dst;

          for (ptrdiff_t x = 0; x < sbWidth; x++)
          {
            const ptrdiff_t refOffset = sbHeight * refStride;
            const ptrdiff_t dstOffset = sbHeight * dstStride;

            dstPel[x - dstStride] = (refPel[x - refStride] << shift) - IF_INTERNAL_OFFS;
            dstPel[x + dstOffset] = (refPel[x + refOffset] << shift) - IF_INTERNAL_OFFS;
          }

          for (int y = 0; y < sbHeight; y++, refPel += refStride, dstPel += dstStride)
          {
            dstPel[-1]      = (refPel[-1] << shift) - IF_INTERNAL_OFFS;
            dstPel[sbWidth] = (refPel[sbWidth] << shift) - IF_INTERNAL_OFFS;
          }

          const ptrdiff_t strideGrad = AFFINE_SUBBLOCK_WIDTH_EXT;

          g_pelBufOP.profGradFilter(dstExtBuf.buf, dstExtBuf.stride, AFFINE_SUBBLOCK_WIDTH_EXT,
                                    AFFINE_SUBBLOCK_HEIGHT_EXT, strideGrad, m_gradBuf[0], m_gradBuf[1], clpRng.bd);

          const Pel offset = (1 << shift >> 1) + IF_INTERNAL_OFFS;

          Pel *src  = dst;
          Pel *gX   = m_gradBuf[0] + PROF_BORDER_EXT_H * strideGrad + PROF_BORDER_EXT_W;
          Pel *gY   = m_gradBuf[1] + PROF_BORDER_EXT_H * strideGrad + PROF_BORDER_EXT_W;
          Pel *dstY = dstBuf.bufAt(w, h);

          g_pelBufOP.applyPROF(dstY, dstBuf.stride, src, dstExtBuf.stride, sbWidth, sbHeight, gX, gY, strideGrad,
                               dMvScaleHor, dMvScaleVer, sbWidth, bi, shift, offset, clpRng);
        }
      }
    }
  }
  if (genChromaMv && compID == COMPONENT_Y)
  {
#if GDR_ENABLED
    return allOk;
#else
    return;
#endif
  }
#if INTER_LIC
  if (pu.cu->licFlag)
  {
    if (bi)
    {
      if (m_iRefListIdx == 0)
      {
        m_fillLicTpl[compID] = true;
      }
    }
    else
    {
      m_fillLicTpl[compID] = true;
    }
  }
  if (m_storeBeforeLIC && !m_isAddHypMC)
  {
    UnitArea localUnitArea(chFmt, Area(0, 0, pu.lumaSize().width, pu.lumaSize().height));
    PelUnitBuf predBeforeLICBuffer = m_acPredBeforeLICBuffer[m_iRefListIdx].getBuf(localUnitArea);
    predBeforeLICBuffer.bufs[compID].copyFrom(dstBuf);
  }

  if (pu.cu->licFlag)
  {
    PelBuf &dstBuf = dstPic.bufs[compID];
    int licShift = 0, scale = 0, offset = 0;
    if (!bi)
    {
      xGetLICParamGeneral(*pu.cu, compID, numTemplate, refLeftTemplate, refAboveTemplate, recLeftTemplate, recAboveTemplate, licShift, scale, offset);
      if (!m_isAddHypMC)
      {
        m_scale[m_iRefListIdx][compID] = scale;
        m_offset[m_iRefListIdx][compID] = offset;
      }
      const ClpRng& clpRng = pu.cu->cs->slice->clpRng(compID);
      dstBuf.linearTransform(scale, licShift, offset, true, clpRng);
    }
  }
#endif
#if GDR_ENABLED
  return allOk;
#else
  return;
#endif
}

#if JVET_Z0136_OOB && SPEEDUP_OOB_IN_BDOF
bool InterPrediction::checkEntireOOB(bool* mcMaskLuma[2], bool* isOOB, int width, int height, int maskTR, int maskBL)
{
  if (width + height == 8)
  {
    return false;
  }
  return check4x4EntireOOB(mcMaskLuma, isOOB, maskTR, maskBL);
}
bool InterPrediction::check4x4EntireOOB(bool* mcMaskLuma[2], bool* isOOB, int maskTR, int maskBL)
{
  if (isOOB[0] == false && isOOB[1] == false)
  {
    return false;
  }
  bool entireSubblockOob = true;
  if (isOOB[0] == false)
  {
    entireSubblockOob &= mcMaskLuma[1][0];
    entireSubblockOob &= mcMaskLuma[1][maskTR];
    entireSubblockOob &= mcMaskLuma[1][maskBL];
    entireSubblockOob &= mcMaskLuma[1][maskBL + maskTR];
  }
  else if (isOOB[1] == false)
  {
    entireSubblockOob &= mcMaskLuma[0][0];
    entireSubblockOob &= mcMaskLuma[0][maskTR];
    entireSubblockOob &= mcMaskLuma[0][maskBL];
    entireSubblockOob &= mcMaskLuma[0][maskBL + maskTR];
  }
  else
  {
    entireSubblockOob &= ((mcMaskLuma[0][0] && !mcMaskLuma[1][0]) || (!mcMaskLuma[0][0] && mcMaskLuma[1][0]));
    entireSubblockOob &= ((mcMaskLuma[0][maskTR] && !mcMaskLuma[1][maskTR]) || (!mcMaskLuma[0][maskTR] && mcMaskLuma[1][maskTR]));
    entireSubblockOob &= ((mcMaskLuma[0][maskBL] && !mcMaskLuma[1][maskBL]) || (!mcMaskLuma[0][maskBL] && mcMaskLuma[1][maskBL]));
    entireSubblockOob &= ((mcMaskLuma[0][maskBL + maskTR] && !mcMaskLuma[1][maskBL + maskTR]) || (!mcMaskLuma[0][maskBL + maskTR] && mcMaskLuma[1][maskBL + maskTR]));
  }
  return entireSubblockOob;
}
void InterPrediction::checkPartialOOB(bool* mcMaskLuma[2], bool* isOrgOOB, bool* isOOB, int maskTR, int maskBL)
{
  for (int dir = 0; dir < 2; dir++)
  {
    if (isOrgOOB[dir] == false)
    {
      continue;
    }
    isOOB[dir] |= mcMaskLuma[dir][0];
    isOOB[dir] |= mcMaskLuma[dir][maskTR];
    isOOB[dir] |= mcMaskLuma[dir][maskBL];
  }
}
#endif

#if SPEEDUP_BDOF_BILINEAR_MC
void InterPrediction::xPadFinalPredBuf(Pel* srcFinalY, int bioDx, int bioDy, ptrdiff_t stridePredMC)
{
  // pad 1 line 1 column
  for (int yy = 0; yy < bioDy; yy++)
  {
    *(srcFinalY - 1) = *srcFinalY;
    *(srcFinalY + bioDx) = *(srcFinalY + bioDx - 1);
    srcFinalY += stridePredMC;
  }
  srcFinalY--;
  std::memcpy(srcFinalY, srcFinalY - stridePredMC, sizeof(Pel) * (bioDx + 2));
  srcFinalY -= (bioDy * stridePredMC);
  std::memcpy(srcFinalY - stridePredMC, srcFinalY, sizeof(Pel) * (bioDx + 2));
}
#endif

#if MULTI_PASS_DMVR
#if JVET_Z0136_OOB
void InterPrediction::applyBiOptFlow(const bool isBdofMvRefine, const int bdofBlockOffset, const PredictionUnit& pu,
                                     const CPelUnitBuf& yuvSrc0, const CPelUnitBuf& yuvSrc1, const int& refIdx0,
                                     const int& refIdx1, PelUnitBuf& yuvDst, const BitDepths& clipBitDepths,
                                     bool* mcMask[2], bool* mcMaskChroma[2], bool* isOOB
#if MULTI_PASS_DMVR_EXTENSION//
                                     , bool isSubPu
                                     , int ww, int hh
                                     ,int iter
#endif
)

#else
void InterPrediction::applyBiOptFlow(const bool isBdofMvRefine, const int bdofBlockOffset, const PredictionUnit &pu, const CPelUnitBuf &yuvSrc0, const CPelUnitBuf &yuvSrc1, const int &refIdx0, const int &refIdx1, PelUnitBuf &yuvDst, const BitDepths &clipBitDepths
#if MULTI_PASS_DMVR_EXTENSION//
                                     , bool isSubPu
                                     , int ww, int hh
                                     ,int iter
#endif
)
#endif
#else
#if JVET_Z0136_OOB
void InterPrediction::applyBiOptFlow(const PredictionUnit& pu, const CPelUnitBuf& yuvSrc0, const CPelUnitBuf& yuvSrc1,
                                     const int& refIdx0, const int& refIdx1, PelUnitBuf& yuvDst,
                                     const BitDepths& clipBitDepths, bool* mcMask[2], bool* mcMaskChroma[2],
                                     bool* isOOB
#if MULTI_PASS_DMVR_EXTENSION//
                                     , bool isSubPu
                                     , int ww, int hh
                                     ,int iter
#endif
)
#else
void InterPrediction::applyBiOptFlow(const PredictionUnit &pu, const CPelUnitBuf &yuvSrc0, const CPelUnitBuf &yuvSrc1, const int &refIdx0, const int &refIdx1, PelUnitBuf &yuvDst, const BitDepths &clipBitDepths
#if MULTI_PASS_DMVR_EXTENSION//
                                     , bool isSubPu
                                     , int ww, int hh
                                     ,int iter
#endif
)
#endif
#endif
{
#if GPM_EXTENSION && MULTI_PASS_DMVR
  if (m_lumaBdofReady)
  {
    if (isBdofMvRefine)
    {
      m_bdofMvRefined = true;
    }
    return;
  }
#endif
  const int     height = yuvDst.Y().height;
  const int     width = yuvDst.Y().width;
  int           heightG = height + 2 * BIO_EXTEND_SIZE;
  int           widthG = width + 2 * BIO_EXTEND_SIZE;
  int           offsetPos = widthG*BIO_EXTEND_SIZE + BIO_EXTEND_SIZE;

  Pel*          gradX0 = m_gradX0;
  Pel*          gradX1 = m_gradX1;
  Pel*          gradY0 = m_gradY0;
  Pel*          gradY1 = m_gradY1;

  const ptrdiff_t stridePredMC = widthG + 2;

  const Pel *srcY0 = m_filteredBlockTmp[2][COMPONENT_Y] + stridePredMC + 1;
  const Pel *srcY1 = m_filteredBlockTmp[3][COMPONENT_Y] + stridePredMC + 1;

  const ptrdiff_t src0Stride = stridePredMC;
  const ptrdiff_t src1Stride = stridePredMC;

  Pel*          dstY = yuvDst.Y().buf;
  const ptrdiff_t dstStride = yuvDst.Y().stride;
  const Pel*    srcY0Temp = srcY0;
  const Pel*    srcY1Temp = srcY1;

  for (int refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
  {
    Pel* dstTempPtr = m_filteredBlockTmp[2 + refList][COMPONENT_Y] + stridePredMC + 1;
    Pel* gradY = (refList == 0) ? m_gradY0 : m_gradY1;
    Pel* gradX = (refList == 0) ? m_gradX0 : m_gradX1;

    xBioGradFilter(dstTempPtr, stridePredMC, widthG, heightG, widthG, gradX, gradY,
                   clipBitDepths[toChannelType(COMPONENT_Y)]);
#if !MULTI_PASS_DMVR
    Pel* padStr = m_filteredBlockTmp[2 + refList][COMPONENT_Y] + 2 * stridePredMC + 2;
    for (int y = 0; y< height; y++)
    {
      padStr[-1] = padStr[0];
      padStr[width] = padStr[width - 1];
      padStr += stridePredMC;
    }

    padStr = m_filteredBlockTmp[2 + refList][COMPONENT_Y] + 2 * stridePredMC + 1;
    ::memcpy(padStr - stridePredMC, padStr, sizeof(Pel)*(widthG));
    ::memcpy(padStr + height*stridePredMC, padStr + (height - 1)*stridePredMC, sizeof(Pel)*(widthG));
#endif
  }

  const ClpRng& clpRng = pu.cu->cs->slice->clpRng(COMPONENT_Y);
  const int     bitDepth = clipBitDepths[toChannelType(COMPONENT_Y)];
  const int   shiftNum = IF_INTERNAL_FRAC_BITS(bitDepth) + 1;
  const int   offset = (1 << (shiftNum - 1)) + 2 * IF_INTERNAL_OFFS;
#if MULTI_PASS_DMVR_EXTENSION
  const int   limit = ( 1 << 5 ) - 1;
#else
  const int   limit = ( 1 << 4 ) - 1;
#endif
#if MULTI_PASS_DMVR
  ptrdiff_t srcBlockOffset = (stridePredMC + 1) * BIO_EXTEND_SIZE;
  int bioBlockParamOffset = (widthG + 1);
  ptrdiff_t dstBlockOffset = 0;
#if MULTI_PASS_DMVR_EXTENSION
  int scaleBDOF = 2;
  int scaleBDOFLog2 = 1;
  int iteIdx = 0;
  if (true)
  {
    iteIdx = 1;
  }
#if INTER_LIC
  if (pu.cu->licFlag)
  {
    iteIdx = 0;
  }
#endif
  int bdofSubPuAreaThre = (iter == iteIdx) ? ((false == true) ? BDOF_SUBPU_AREA_THRESHOLDAFFINE0 : BDOF_SUBPU_AREA_THRESHOLD0) : ((false == true) ? BDOF_SUBPU_AREA_THRESHOLD1 : BDOF_SUBPU_AREA_THRESHOLD1);
#if INTER_LIC
  if ((isBdofMvRefine && pu.bdmvrRefine && pu.cu->licFlag == false && (ww*hh < bdofSubPuAreaThre)) || (!isBdofMvRefine && ((width % 8 == 4) && (width != 4))))
#else
  if ((isBdofMvRefine && pu.bdmvrRefine && (ww*hh < bdofSubPuAreaThre)) || (!isBdofMvRefine && ((width % 8 == 4) && (width != 4))))
#endif
  {
    scaleBDOF = 1;
    scaleBDOFLog2 = 0;
  }
  if (iter == 0 && isBdofMvRefine
#if INTER_LIC
    && !pu.cu->licFlag
#endif
    )
  {
    scaleBDOF = 4;
    scaleBDOFLog2 = 2;
  }
  if (isSubPu)
  {
    scaleBDOF = 2;
    scaleBDOFLog2 = 1;
  }
  const int bioDx = (width < BDOF_SUBPU_DIM*scaleBDOF) ? width : BDOF_SUBPU_DIM*scaleBDOF;
  const int bioDy = (height < BDOF_SUBPU_DIM*scaleBDOF) ? height : BDOF_SUBPU_DIM*scaleBDOF;
  const ptrdiff_t srcBlockOffsetIncrementY = (stridePredMC << (BDOF_SUBPU_DIM_LOG2 + scaleBDOFLog2)) - width;
  const ptrdiff_t dstBlockOffsetIncrementY = (dstStride << (BDOF_SUBPU_DIM_LOG2 + scaleBDOFLog2)) - width;
  const int bioBlockParamOffsetIncrementY = (widthG << (BDOF_SUBPU_DIM_LOG2 + scaleBDOFLog2)) - width;
#else
  const int bioDx = (width  < BDOF_SUBPU_DIM) ? width : BDOF_SUBPU_DIM;
  const int bioDy = (height < BDOF_SUBPU_DIM) ? height : BDOF_SUBPU_DIM;
  const ptrdiff_t srcBlockOffsetIncrementY = (stridePredMC << BDOF_SUBPU_DIM_LOG2) - width;
  const ptrdiff_t dstBlockOffsetIncrementY = (dstStride << BDOF_SUBPU_DIM_LOG2) - width;
  const int bioBlockParamOffsetIncrementY = (widthG << BDOF_SUBPU_DIM_LOG2) - width;
#endif
#if MULTI_PASS_DMVR || SPEEDUP_BDOF_BILINEAR_MC
  const int subPuBdofIdxIncr = BDOF_SUBPU_STRIDE - std::max (1, (bioDx >> BDOF_SUBPU_DIM_LOG2));
#endif

#if JVET_Z0136_OOB && SPEEDUP_OOB_IN_BDOF
  int oobSrcIncr = 0, oobDstIncr = 0, oobMaskIncr = 0, oobBioBlockParamIncr = 0;
  int oobOrgMaskTR = 0, oobOrgMaskBL = 0, oobMaskBL = 0;
  if (isOOB[0] || isOOB[1])
  {
    oobSrcIncr = 4 * (int)src0Stride - bioDx;
    oobDstIncr = 4 * (int)dstStride - bioDx;
    oobMaskIncr = 4 * width - bioDx;
    oobBioBlockParamIncr = 4 * widthG - bioDx;

    oobOrgMaskTR = bioDx - 1;
    oobOrgMaskBL = (bioDy - 1) * width;
    oobMaskBL = 3 * width;
  }
#endif

#if MULTI_PASS_DMVR
  if (isBdofMvRefine)
  {
#if SPEEDUP_BDOF_BILINEAR_MC
    bool needRedoMc[2] = { ((pu.mv[0].hor & 15) != 0 || (pu.mv[0].ver & 15) != 0), ((pu.mv[1].hor & 15) != 0 || (pu.mv[1].ver & 15) != 0) };
    bool needToInterpolation = needRedoMc[0] || needRedoMc[1];
#if INTER_LIC
    needToInterpolation &= (pu.cu->licFlag == false);
#endif
    Pel *srcFinalY[2] = { m_filteredBlock[3][REF_PIC_LIST_0][COMPONENT_Y] + stridePredMC + 1, m_filteredBlock[3][REF_PIC_LIST_1][COMPONENT_Y] + stridePredMC + 1 };
    PelUnitBuf srcMbBuf[2] = { PelUnitBuf(ChromaFormat::_400, PelBuf(srcFinalY[0], stridePredMC, Size(bioDx, bioDy))), PelUnitBuf(ChromaFormat::_400, PelBuf(srcFinalY[1], stridePredMC, Size(bioDx, bioDy))) };
    PredictionUnit srcSubPu = pu;
    srcSubPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(pu.lumaPos().x, pu.lumaPos().y, bioDx, bioDy)));
#endif
#if MULTI_PASS_DMVR_EXTENSION
    bool simBIOParameter = true;
    if (true)
    {
      g_pelBufOP.calcBIOParameterHighPrecision(srcY0, srcY1, gradX0, gradX1, gradY0, gradY1, widthG, heightG, src0Stride, src1Stride, widthG,
                                               bitDepth, m_piDotProduct1, m_piDotProduct2, m_piDotProduct3, m_piDotProduct5, m_piDotProduct6, m_dI
                                               ,m_Gx, m_Gy
                                               );
    }
    else
    {
      g_pelBufOP.calcBIOParameter(srcY0, srcY1, gradX0, gradX1, gradY0, gradY1, widthG, heightG, src0Stride, src1Stride, widthG,
                                  bitDepth, m_absGx, m_absGy, m_dIx, m_dIy, m_signGxGy, m_dI);
      simBIOParameter = true;
    }
#else
    g_pelBufOP.calcBIOParameter(srcY0, srcY1, gradX0, gradX1, gradY0, gradY1, widthG, heightG, src0Stride, src1Stride, widthG,
                                bitDepth, m_absGx, m_absGy, m_dIx, m_dIy, m_signGxGy, m_dI);
#endif
#if INTER_LIC
    m_bdofMvRefined = (pu.cu->licFlag == false);
#else
    m_bdofMvRefined = true;
#endif
    int                 bioSubPuMvIndex = 0;
    const int bioSubPuMvIndexIncrementY = BDOF_SUBPU_STRIDE - std::max(1, (width >> BDOF_SUBPU_DIM_LOG2));
#if MULTI_PASS_DMVR_EXTENSION
#if SPEEDUP_BDOF_INCREASED_DIST_THR
    const int shift = 3;
#else
    const int shift = 2;
#endif
#if INTER_LIC
    int   bioBlockDistTh = ((iter == 2) || pu.cu->licFlag) ? ((bioDx * bioDy) << (shift)) : ((bioDx * bioDy) << (shift + ((pu.cu->slice->getPPS()->getPicInitQPMinus26() + 26) >> 5)));
#else
    int   bioBlockDistTh = ( (iter == 2) ) ? ((bioDx * bioDy) << (6 - 4)) : ((bioDx * bioDy) << (6 - 4 + ((pu.cu->slice->getPPS()->getPicInitQPMinus26() + 26) >> 5)));
#endif
    if (isSubPu)
    {
      bioBlockDistTh          = (bioDx * bioDy) << (shift - 1);
    }
#else
    const int   bioBlockDistTh          = (bioDx * bioDy) << (5 - 4); //4 is to compensate the shift4 of dI in calcBIOParameter
#endif
    Pel* dI                             = m_dI + 2 + 2 * widthG;
    for (int yBlock = 0; yBlock < height; yBlock += bioDy)
    {
      for (int xBlock = 0; xBlock < width; xBlock += bioDx)
      {
        srcY0Temp = srcY0 + srcBlockOffset;
        srcY1Temp = srcY1 + srcBlockOffset;

#if SPEEDUP_BDOF_BILINEAR_MC
#if INTER_LIC
        if (!pu.bdmvrRefine || pu.cu->licFlag == true)
#else
        if (!pu.bdmvrRefine)
#endif
        {
#endif
        int costSubblockSAD = 0;
        Pel* tmp = dI + bioBlockParamOffset;
        g_pelBufOP.calAbsSum(tmp, widthG, bioDx, bioDy, &costSubblockSAD);

        if (costSubblockSAD < bioBlockDistTh)
        {
#if JVET_Z0136_OOB
          int   maskOffset    = yBlock * width + xBlock;
          bool* pSubMcMask[2] = { pu.cs->mcMask[0] + maskOffset, pu.cs->mcMask[1] + maskOffset };
          bool  isOOBTmp[2]   = { false, false };

#if SPEEDUP_OOB_IN_BDOF
          checkPartialOOB(pSubMcMask, isOOB, isOOBTmp, oobOrgMaskTR, oobOrgMaskBL);
#else
          if (isOOB[0] || isOOB[1])
          {
            for (int dir = 0; dir < 2; dir++)
            {
              bool* pMcMask = (dir == 0) ? pSubMcMask[0] : pSubMcMask[1];
              for (int y = 0; y < bioDy && !isOOBTmp[dir]; y++)
              {
                for (int x = 0; x < bioDx && !isOOBTmp[dir]; x++)
                {
                  isOOBTmp[dir] |= pMcMask[x];
                }
                pMcMask += width;
              }
            }
          }
#endif
#if MULTI_PASS_DMVR_EXTENSION
          if (iter == 0)
          {
#if MULTI_PASS_DMVR
            int subPuBdofIdx = bdofBlockOffset + bioSubPuMvIndex;
            for (int i = 0; i <  bioDy; i += BDOF_SUBPU_DIM)
            {
              for (int j = 0; j < bioDx; j += BDOF_SUBPU_DIM)
              {
                m_bdofSubPuMvOffset[subPuBdofIdx].setZero();
                m_bdofSubPuMvOffse2[subPuBdofIdx].setZero();
                subPuBdofIdx++;
              }
              subPuBdofIdx += subPuBdofIdxIncr;
            }
#else
            for (int i = 0; i < std::max (1, bioDy >> BDOF_SUBPU_DIM_LOG2); i++)
            {
              for (int j = 0; j < std::max (1, bioDx >> BDOF_SUBPU_DIM_LOG2); j++)
              {
                m_bdofSubPuMvOffset[bdofBlockOffset + bioSubPuMvIndex + i * BDOF_SUBPU_STRIDE + j].setZero();
                m_bdofSubPuMvOffse2[bdofBlockOffset + bioSubPuMvIndex + i * BDOF_SUBPU_STRIDE + j].setZero();
              }
            }
#endif
          }
          else
          {
#if MULTI_PASS_DMVR
            int subPuBdofIdx = bdofBlockOffset + bioSubPuMvIndex;
            for (int i = 0; i <  bioDy; i += BDOF_SUBPU_DIM)
            {
              for (int j = 0; j < bioDx; j += BDOF_SUBPU_DIM)
              {
                m_bdofSubPuMvOffse2[subPuBdofIdx].setZero();
                subPuBdofIdx++;
              }
              subPuBdofIdx += subPuBdofIdxIncr;
            }
#else
            for (int i = 0; i < std::max (1, bioDy >> BDOF_SUBPU_DIM_LOG2); i++)
            {
              for (int j = 0; j < std::max (1, bioDx >> BDOF_SUBPU_DIM_LOG2); j++)
              {
                m_bdofSubPuMvOffse2[bdofBlockOffset + bioSubPuMvIndex + i * BDOF_SUBPU_STRIDE + j].setZero();
              }
            }
#endif
          }
#else
          m_bdofSubPuMvOffset[bdofBlockOffset + bioSubPuMvIndex].setZero();
#endif
#if MULTI_PASS_DMVR_EXTENSION
          if ((iter != 0) || !pu.bdmvrRefine
              || isSubPu
#if INTER_LIC
              || pu.cu->licFlag
#endif
            )
          {
#endif
#if SPEEDUP_OOB_IN_BDOF
          if ((isOOBTmp[0] || isOOBTmp[1]) && (bioDx + bioDy) > 8)
          {
            int oobSrcOffset = 0, oobDstOffset = (int)dstBlockOffset, oobMaskOffset = maskOffset;
            for (int oobY = 0; oobY < bioDy; oobY += 4)
            {
              for (int oobX = 0; oobX < bioDx; oobX += 4)
              {
                bool* subOobMcMask[2] = { pu.cs->mcMask[0] + oobMaskOffset, pu.cs->mcMask[1] + oobMaskOffset };
                bool  subOobTmp[2]   = { false, false };
                checkPartialOOB(subOobMcMask, isOOBTmp, subOobTmp, 3, oobMaskBL);
                g_pelBufOP.addAvg4(srcY0Temp + oobSrcOffset, src0Stride, srcY1Temp + oobSrcOffset, src1Stride, dstY + oobDstOffset, dstStride,
                                   4/*bioDx*/, 4/*bioDy*/, shiftNum, offset, clpRng, subOobMcMask, width, subOobTmp);
                oobSrcOffset += 4;
                oobDstOffset += 4;
                oobMaskOffset += 4;
              }
              oobSrcOffset += oobSrcIncr;
              oobDstOffset += oobDstIncr;
              oobMaskOffset += oobMaskIncr;
            }
          }
          else
#endif
          if (bioDx == 4)
          {
            g_pelBufOP.addAvg4(srcY0Temp, src0Stride, srcY1Temp, src1Stride, dstY + dstBlockOffset, dstStride, bioDx,
                               bioDy, shiftNum, offset, clpRng, pSubMcMask, width, isOOBTmp);
          }
          else
          {
            g_pelBufOP.addAvg8(srcY0Temp, src0Stride, srcY1Temp, src1Stride, dstY + dstBlockOffset, dstStride, bioDx,
                               bioDy, shiftNum, offset, clpRng, pSubMcMask, width, isOOBTmp);
          }
#if MULTI_PASS_DMVR_EXTENSION
          }
#endif
#else
#if MULTI_PASS_DMVR_EXTENSION
          if (iter == 0)
          {
            for (int i = 0; i < std::max (1, bioDy >> BDOF_SUBPU_DIM_LOG2); i++)
            {
              for (int j = 0; j < std::max (1, bioDx >> BDOF_SUBPU_DIM_LOG2); j++)
              {
                m_bdofSubPuMvOffset[bdofBlockOffset + bioSubPuMvIndex + i * BDOF_SUBPU_STRIDE + j].setZero();
                m_bdofSubPuMvOffse2[bdofBlockOffset + bioSubPuMvIndex + i * BDOF_SUBPU_STRIDE + j].setZero();
              }
            }
          }
          else
          {
#if MULTI_PASS_DMVR
            int subPuBdofIdx = bdofBlockOffset + bioSubPuMvIndex;
            for (int i = 0; i <  bioDy; i += BDOF_SUBPU_DIM)
            {
              for (int j = 0; j < bioDx; j += BDOF_SUBPU_DIM)
              {
                m_bdofSubPuMvOffse2[subPuBdofIdx].setZero();
                subPuBdofIdx++;
              }
              subPuBdofIdx += subPuBdofIdxIncr;
            }
#else
            for (int i = 0; i < std::max (1, bioDy >> BDOF_SUBPU_DIM_LOG2); i++)
            {
              for (int j = 0; j < std::max (1, bioDx >> BDOF_SUBPU_DIM_LOG2); j++)
              {
                m_bdofSubPuMvOffse2[bdofBlockOffset + bioSubPuMvIndex + i * BDOF_SUBPU_STRIDE + j].setZero();
              }
            }
#endif
          }
#elif MULTI_PASS_DMVR_EXTENSION
          for (int i = 0; i < std::max (1, bioDy >> BDOF_SUBPU_DIM_LOG2); i++)
          {
            for (int j = 0; j < std::max (1, bioDx >> BDOF_SUBPU_DIM_LOG2); j++)
            {
              m_bdofSubPuMvOffset[bdofBlockOffset + bioSubPuMvIndex + i * BDOF_SUBPU_STRIDE + j].setZero();
            }
          }
#else
          m_bdofSubPuMvOffset[bdofBlockOffset + bioSubPuMvIndex].setZero();
#endif
#if MULTI_PASS_DMVR_EXTENSION
          if ((iter != 0) || !pu.bdmvrRefine
              || isSubPu
            )
          {
#endif
          if (bioDx == 4)
          {
            g_pelBufOP.addAvg4(srcY0Temp, src0Stride, srcY1Temp, src1Stride, dstY + dstBlockOffset, dstStride, bioDx,
                               bioDy, shiftNum, offset, clpRng);
          }
          else
          {
            g_pelBufOP.addAvg8(srcY0Temp, src0Stride, srcY1Temp, src1Stride, dstY + dstBlockOffset, dstStride, bioDx,
                               bioDy, shiftNum, offset, clpRng);

          }
#if MULTI_PASS_DMVR_EXTENSION
          }
#endif
#endif
          srcBlockOffset      += bioDx;
          dstBlockOffset      += bioDx;
          bioBlockParamOffset += bioDx;
          bioSubPuMvIndex     += 1;
#if MULTI_PASS_DMVR_EXTENSION
          bioSubPuMvIndex += std::max (1, bioDx >> BDOF_SUBPU_DIM_LOG2) - 1;
#endif
          continue;
        }
#if !SPEEDUP_BDOF_BILINEAR_MC
#if INTER_LIC
        if (!pu.bdmvrRefine || pu.cu->licFlag == true)
#else
        if (!pu.bdmvrRefine)
#endif
        {
#endif
#if MULTI_PASS_DMVR_EXTENSION
          if (iter == 0)
          {
#if MULTI_PASS_DMVR
            int subPuBdofIdx = bdofBlockOffset + bioSubPuMvIndex;
            for (int i = 0; i <  bioDy; i += BDOF_SUBPU_DIM)
            {
              for (int j = 0; j < bioDx; j += BDOF_SUBPU_DIM)
              {
                m_bdofSubPuMvOffset[subPuBdofIdx].setZero();
                m_bdofSubPuMvOffse2[subPuBdofIdx].setZero();
                subPuBdofIdx++;
              }
              subPuBdofIdx += subPuBdofIdxIncr;
            }
#else
            for (int i = 0; i < std::max (1, bioDy >> BDOF_SUBPU_DIM_LOG2); i++)
            {
              for (int j = 0; j < std::max (1, bioDx >> BDOF_SUBPU_DIM_LOG2); j++)
              {
                m_bdofSubPuMvOffset[bdofBlockOffset + bioSubPuMvIndex + i * BDOF_SUBPU_STRIDE + j].setZero();
                m_bdofSubPuMvOffse2[bdofBlockOffset + bioSubPuMvIndex + i * BDOF_SUBPU_STRIDE + j].setZero();
              }
            }
#endif
          }
          else
          {
#if MULTI_PASS_DMVR
            int subPuBdofIdx = bdofBlockOffset + bioSubPuMvIndex;
            for (int i = 0; i <  bioDy; i += BDOF_SUBPU_DIM)
            {
              for (int j = 0; j < bioDx; j += BDOF_SUBPU_DIM)
              {
                m_bdofSubPuMvOffse2[subPuBdofIdx].setZero();
                subPuBdofIdx++;
              }
              subPuBdofIdx += subPuBdofIdxIncr;
            }
#else
            for (int i = 0; i < std::max (1, bioDy >> BDOF_SUBPU_DIM_LOG2); i++)
            {
              for (int j = 0; j < std::max (1, bioDx >> BDOF_SUBPU_DIM_LOG2); j++)
              {
                m_bdofSubPuMvOffse2[bdofBlockOffset + bioSubPuMvIndex + i * BDOF_SUBPU_STRIDE + j].setZero();
              }
            }
#endif
          }
#else
          m_bdofSubPuMvOffset[bdofBlockOffset + bioSubPuMvIndex].setZero();
#endif
#if JVET_Z0136_OOB
          int   maskOffset    = yBlock * width + xBlock;
          bool* pSubMcMask[2] = { pu.cs->mcMask[0] + maskOffset, pu.cs->mcMask[1] + maskOffset };
          bool  isOOBTmp[2]   = { false, false };
#if SPEEDUP_OOB_IN_BDOF
          checkPartialOOB(pSubMcMask, isOOB, isOOBTmp, oobOrgMaskTR, oobOrgMaskBL);
          if (checkEntireOOB(pSubMcMask, isOOBTmp, bioDx, bioDy, oobOrgMaskTR, oobOrgMaskBL) == true)
          {
            if (bioDx == 4)
            {
              g_pelBufOP.addAvg4(srcY0Temp, src0Stride, srcY1Temp, src1Stride, dstY + dstBlockOffset, dstStride, bioDx,
                                 bioDy, shiftNum, offset, clpRng, pSubMcMask, width, isOOBTmp);
            }
            else
            {
              g_pelBufOP.addAvg8(srcY0Temp, src0Stride, srcY1Temp, src1Stride, dstY + dstBlockOffset, dstStride, bioDx,
                                 bioDy, shiftNum, offset, clpRng, pSubMcMask, width, isOOBTmp);
            }
          }
          else if ((isOOBTmp[0] || isOOBTmp[1]) && (bioDx + bioDy) > 8)
          {
            int oobMaskOffset = maskOffset, oobSrcOffset = 0, oobDstOffset = (int)dstBlockOffset, oobBioBlockParamOffset = bioBlockParamOffset;
            for (int oobY = 0; oobY < bioDy; oobY += 4)
            {
              for (int oobX = 0; oobX < bioDx; oobX += 4)
              {
                bool* subOobMcMask[2] = { pu.cs->mcMask[0] + oobMaskOffset, pu.cs->mcMask[1] + oobMaskOffset };
                bool  subOobTmp[2]   = { false, false };
                checkPartialOOB(subOobMcMask, isOOBTmp, subOobTmp, 3, oobMaskBL);
                if (subOobTmp[0] || subOobTmp[1])
                {
                  g_pelBufOP.addAvg4(srcY0Temp + oobSrcOffset, src0Stride, srcY1Temp + oobSrcOffset, src1Stride, dstY + oobDstOffset, dstStride,
                                     4/*bioDx*/, 4/*bioDy*/, shiftNum, offset, clpRng, subOobMcMask, width, subOobTmp);
                }
                else
                {
                  subBlockBiOptFlow(dstY + oobDstOffset, dstStride, srcY0Temp + oobSrcOffset, src0Stride, srcY1Temp + oobSrcOffset, src1Stride,
                                    oobBioBlockParamOffset, widthG, 4/*bioDx*/, 4/*bioDy*/, clpRng, shiftNum, offset, limit, subOobMcMask, width, subOobTmp);

                }
                oobMaskOffset += 4;
                oobSrcOffset += 4;
                oobDstOffset += 4;
                oobBioBlockParamOffset += 4;
              }
              oobMaskOffset += oobMaskIncr;
              oobSrcOffset += oobSrcIncr;
              oobDstOffset += oobDstIncr;
              oobBioBlockParamOffset += oobBioBlockParamIncr;
            }
          }
          else if (isOOBTmp[0] || isOOBTmp[1])
          {
            g_pelBufOP.addAvg4(srcY0Temp, src0Stride, srcY1Temp, src1Stride, dstY + dstBlockOffset, dstStride,
                               4/*bioDx*/, 4/*bioDy*/, shiftNum, offset, clpRng, pSubMcMask, width, isOOBTmp);
          }
          else
          {
            subBlockBiOptFlow(dstY + dstBlockOffset, dstStride, srcY0Temp, src0Stride, srcY1Temp, src1Stride,
                              bioBlockParamOffset, widthG, bioDx, bioDy, clpRng, shiftNum, offset, limit, pSubMcMask, width, isOOBTmp);
          }
#else
          if (isOOB[0] || isOOB[1])
          {
            for (int dir = 0; dir < 2; dir++)
            {
              bool* pMcMask = (dir == 0) ? pSubMcMask[0] : pSubMcMask[1];
              for (int y = 0; y < bioDy && !isOOBTmp[dir]; y++)
              {
                for (int x = 0; x < bioDx && !isOOBTmp[dir]; x++)
                {
                  isOOBTmp[dir] |= pMcMask[x];
                }
                pMcMask += width;
              }
            }
          }
          subBlockBiOptFlow(dstY + dstBlockOffset, dstStride, srcY0Temp, src0Stride, srcY1Temp, src1Stride,
                            bioBlockParamOffset, widthG, bioDx, bioDy, clpRng, shiftNum, offset, limit, pSubMcMask,
                            width, isOOBTmp);
#endif
#else
          subBlockBiOptFlow(dstY + dstBlockOffset, dstStride, srcY0Temp, src0Stride, srcY1Temp, src1Stride,
                            bioBlockParamOffset, widthG, bioDx, bioDy, clpRng, shiftNum, offset, limit);
#endif
          srcBlockOffset      += bioDx;
          dstBlockOffset      += bioDx;
          bioBlockParamOffset += bioDx;
          bioSubPuMvIndex     += 1;
#if MULTI_PASS_DMVR_EXTENSION
          bioSubPuMvIndex += std::max (1, bioDx >> BDOF_SUBPU_DIM_LOG2) - 1;
#endif
          continue;
        }

#if SPEEDUP_BDOF_BILINEAR_MC
        else
        {
          int costSubblockSAD = 0;
          Pel* tmp = dI + bioBlockParamOffset;
          g_pelBufOP.calAbsSum(tmp, widthG, bioDx, bioDy, &costSubblockSAD);
          if (costSubblockSAD < bioBlockDistTh)
          {
            int subPuBdofIdx = bdofBlockOffset + bioSubPuMvIndex;
            if (iter == 0)
            {
              for (int i = 0; i <  bioDy; i += BDOF_SUBPU_DIM)
              {
                for (int j = 0; j < bioDx; j += BDOF_SUBPU_DIM)
                {
                  m_bdofSubPuMvOffset[subPuBdofIdx].setZero();
                  m_bdofSubPuMvOffse2[subPuBdofIdx].setZero();
                  subPuBdofIdx++;
                }
                subPuBdofIdx += subPuBdofIdxIncr;
              }
            }
            else
            {
              for (int i = 0; i <  bioDy; i += BDOF_SUBPU_DIM)
              {
                for (int j = 0; j < bioDx; j += BDOF_SUBPU_DIM)
                {
                  m_bdofSubPuMvOffse2[subPuBdofIdx].setZero();
                  subPuBdofIdx++;
                }
                subPuBdofIdx += subPuBdofIdxIncr;
              }
            }
            if ((iter != 0)
#if MULTI_PASS_DMVR_EXTENSION//
                || isSubPu
#endif
              )
            {
              if (needToInterpolation)
              {
                srcSubPu.blocks[0].pos().repositionTo(pu.lumaPos().offset(xBlock, yBlock));
                for (uint32_t refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
                {
                  if (needRedoMc[refList])
                  {
                    xPredInterUni(srcSubPu, RefPicList(refList), srcMbBuf[refList], true/*bi*/, false/*bioApplied*/, true/*luma*/, false/*chroma*/, false, false);
                    ((refList == 0) ? srcY0Temp : srcY1Temp) = srcFinalY[refList];
                  }
                }
              }
              int   maskOffset    = yBlock * width + xBlock;
              bool* pSubMcMask[2] = { pu.cs->mcMask[0] + maskOffset, pu.cs->mcMask[1] + maskOffset };
              bool  isOOBTmp[2]   = { false, false };
#if SPEEDUP_OOB_IN_BDOF
              checkPartialOOB(pSubMcMask, isOOB, isOOBTmp, oobOrgMaskTR, oobOrgMaskBL);
              if ((isOOBTmp[0] || isOOBTmp[1]) && (bioDx + bioDy) > 8)
              {
                int oobSrcOffset = 0, oobDstOffset = (int)dstBlockOffset, oobMaskOffset = maskOffset;
                for (int oobY = 0; oobY < bioDy; oobY += 4)
                {
                  for (int oobX = 0; oobX < bioDx; oobX += 4)
                  {
                    bool* subOobMcMask[2] = { pu.cs->mcMask[0] + oobMaskOffset, pu.cs->mcMask[1] + oobMaskOffset };
                    bool  subOobTmp[2]   = { false, false };
                    checkPartialOOB(subOobMcMask, isOOBTmp, subOobTmp, 3, oobMaskBL);
                    g_pelBufOP.addAvg4(srcY0Temp + oobSrcOffset, src0Stride, srcY1Temp + oobSrcOffset, src1Stride, dstY + oobDstOffset, dstStride,
                                       4/*bioDx*/, 4/*bioDy*/, shiftNum, offset, clpRng, subOobMcMask, width, subOobTmp);
                    oobSrcOffset += 4;
                    oobDstOffset += 4;
                    oobMaskOffset += 4;
                  }
                  oobSrcOffset += oobSrcIncr;
                  oobDstOffset += oobDstIncr;
                  oobMaskOffset += oobMaskIncr;
                }
              }
              else
#else
              if (isOOB[0] || isOOB[1])
              {
                for (int dir = 0; dir < 2; dir++)
                {
                  bool* pMcMask = (dir == 0) ? pSubMcMask[0] : pSubMcMask[1];
                  for (int y = 0; y < bioDy && !isOOBTmp[dir]; y++)
                  {
                    for (int x = 0; x < bioDx && !isOOBTmp[dir]; x++)
                    {
                      isOOBTmp[dir] |= pMcMask[x];
                    }
                    pMcMask += width;
                  }
                }
              }
#endif
              if (bioDx == 4)
              {
                g_pelBufOP.addAvg4(srcY0Temp, src0Stride, srcY1Temp, src1Stride, dstY + dstBlockOffset, dstStride, bioDx,
                                   bioDy, shiftNum, offset, clpRng, pSubMcMask, width, isOOBTmp);
              }
              else
              {
                g_pelBufOP.addAvg8(srcY0Temp, src0Stride, srcY1Temp, src1Stride, dstY + dstBlockOffset, dstStride, bioDx,
                                   bioDy, shiftNum, offset, clpRng, pSubMcMask, width, isOOBTmp);
              }
            }
            srcBlockOffset      += bioDx;
            dstBlockOffset      += bioDx;
            bioBlockParamOffset += bioDx;
            bioSubPuMvIndex     += 1;
#if MULTI_PASS_DMVR_EXTENSION
            bioSubPuMvIndex += std::max (1, bioDx >> BDOF_SUBPU_DIM_LOG2) - 1;
#endif
            continue;
          }
        }
#endif

#if INTER_LIC && JVET_AG0276_NLIC
        Mv bioMv;
#if MULTI_PASS_DMVR_EXTENSION
        if (isSubPu && pu.cu->altLMFlag)
#else
        if (pu.cu->altLMFlag)
#endif
        {
          bioMv.hor = 0;
          bioMv.ver = 0;
        }
        else
        {
#endif
#if MULTI_PASS_DMVR_EXTENSION
        int32_t sumS1 = 0, sumS2 = 0,  sumS3 = 0, sumS5 = 0, sumS6 = 0;
        if( bioDx == 4 )
        {
          g_pelBufOP.calcBIOParamSum4HighPrecision4( m_piDotProduct1 + bioBlockParamOffset, m_piDotProduct2 + bioBlockParamOffset, m_piDotProduct3 + bioBlockParamOffset, m_piDotProduct5 + bioBlockParamOffset, m_piDotProduct6 + bioBlockParamOffset, bioDx + 4, bioDy + 4, widthG, &sumS1, &sumS2, &sumS3, &sumS5, &sumS6, m_dI + bioBlockParamOffset, m_Gx + bioBlockParamOffset, m_Gy + bioBlockParamOffset, pu.cu->geoFlag
                                                    , isSubPu
                                                    );
        }
        else if( bioDx == 8 )
        {
          g_pelBufOP.calcBIOParamSum4HighPrecision8( m_piDotProduct1 + bioBlockParamOffset, m_piDotProduct2 + bioBlockParamOffset, m_piDotProduct3 + bioBlockParamOffset, m_piDotProduct5 + bioBlockParamOffset, m_piDotProduct6 + bioBlockParamOffset, bioDx + 4, bioDy + 4, widthG, &sumS1, &sumS2, &sumS3, &sumS5, &sumS6, m_dI + bioBlockParamOffset, m_Gx + bioBlockParamOffset, m_Gy + bioBlockParamOffset, pu.cu->geoFlag
                                                    , isSubPu
                                                    );
        }
        else
        {
          g_pelBufOP.calcBIOParamSum4HighPrecision16( m_piDotProduct1 + bioBlockParamOffset, m_piDotProduct2 + bioBlockParamOffset, m_piDotProduct3 + bioBlockParamOffset, m_piDotProduct5 + bioBlockParamOffset, m_piDotProduct6 + bioBlockParamOffset, bioDx + 4, bioDy + 4, widthG, &sumS1, &sumS2, &sumS3, &sumS5, &sumS6, m_dI + bioBlockParamOffset, m_Gx + bioBlockParamOffset, m_Gy + bioBlockParamOffset, pu.cu->geoFlag
                                                     , isSubPu
                                                     );
        }
        int regVxVy = (1 << 10);
        regVxVy <<= 1;
        if (bioDx == 4)
        {
          regVxVy >>= 1;
        }
        if (bioDy == 4)
        {
          regVxVy >>= 1;
        }
        if ((bioDx == 16) || (bioDy == 16))
        {
          regVxVy <<= 1;
        }
        sumS1 += regVxVy;
        sumS5 += regVxVy;
        int64_t dD = (int64_t)sumS1 * sumS5 - (int64_t)sumS2 * sumS2;
        int64_t xD = (int64_t)sumS3 * sumS5 - (int64_t)sumS6 * sumS2;
        int64_t yD = (int64_t)sumS1 * sumS6 - (int64_t)sumS3 * sumS2;
        xD <<= 4;
        yD <<= 4;
        // int tmpXblock = (int)(abs(D) < 10 ? 0 : Dx/D);
        // int tmpYblock = (int)(abs(D) < 10 ? 0 : Dy/D);
        int tmpx_block = 0;
        int tmpy_block = 0;
        int divTable[16] = { 0, 7, 6, 5, 5, 4, 4, 3, 3, 2, 2, 1, 1, 1, 1, 0 };
        int signD = dD > 0 ? 1 : -1;
        dD = abs(dD);
        if (dD > 9)
        {
          int log2D  = floorLog2Uint64(dD);
          int msbD = int((dD << 4) >> log2D) & 15;
          int invD = divTable[msbD] | 8;
          log2D += (msbD != 0);
          int shiftD  = log2D + 3;
          int offsetD = (1 << (shiftD - 1));
          tmpx_block = int((signD * xD * invD + offsetD) >> shiftD);
          tmpy_block = int((signD * yD * invD + offsetD) >> shiftD);
        }
#else
        int sumAbsGX_block = 0, sumAbsGY_block = 0, sumDIX_block = 0, sumDIY_block = 0, sumSignGY_GX_block = 0;
        g_pelBufOP.calcBIOParamSum4(m_absGx + bioBlockParamOffset, m_absGy + bioBlockParamOffset, m_dIx + bioBlockParamOffset,
                                    m_dIy + bioBlockParamOffset, m_signGxGy + bioBlockParamOffset, bioDx + 4, bioDy + 4, widthG,
                                    &sumAbsGX_block, &sumAbsGY_block, &sumDIX_block, &sumDIY_block, &sumSignGY_GX_block);

        int tmpx_block    = (sumAbsGX_block == 0 ? 0 : rightShiftMSB(sumDIX_block << 3, sumAbsGX_block));
        int tmpData_block = ((tmpx_block * sumSignGY_GX_block) >> 1);
        int tmpy_block    = (sumAbsGY_block == 0 ? 0 : rightShiftMSB(((sumDIY_block << 3) - tmpData_block), sumAbsGY_block));
#endif
        tmpx_block = Clip3(-256, 256, tmpx_block);
        tmpy_block = Clip3(-256, 256, tmpy_block);
#if !(INTER_LIC && JVET_AG0276_NLIC)
        Mv bioMv;
#endif
#if MULTI_PASS_DMVR_EXTENSION
        if (tmpx_block >= 0)
        {
          bioMv.hor = ((tmpx_block + 2) >> 2);
        }
        else
        {
          bioMv.hor = (-1) * ((((-1) * tmpx_block) + 2) >> 2);
        }
        if (tmpy_block >= 0)
        {
          bioMv.ver = ((tmpy_block + 2) >> 2);
        }
        else
        {
          bioMv.ver = (-1) * ((((-1) * tmpy_block) + 2) >> 2);
        }
#else
        if (tmpx_block >= 0)
        {
          bioMv.hor = ((tmpx_block + 4) >> 3);
        }
        else
        {
          bioMv.hor = (-1) * ((((-1) * tmpx_block) + 4) >> 3);
        }
        if (tmpy_block >= 0)
        {
          bioMv.ver = ((tmpy_block + 4) >> 3);
        }
        else
        {
          bioMv.ver = (-1) * ((((-1) * tmpy_block) + 4) >> 3);
        }
#endif
#if INTER_LIC && JVET_AG0276_NLIC
        }
#endif
#if MULTI_PASS_DMVR_EXTENSION
          if (iter == 0)
          {
           // if (!m_subPuMC || (ww*hh >= BDOF_SUBPU_AREA_THRESHOLD2))
            if (!isSubPu)
            bioMv >>= 1;
#if MULTI_PASS_DMVR
            int subPuBdofIdx = bdofBlockOffset + bioSubPuMvIndex;
            for (int i = 0; i <  bioDy; i += BDOF_SUBPU_DIM)
            {
              for (int j = 0; j < bioDx; j += BDOF_SUBPU_DIM)
              {
                m_bdofSubPuMvOffset[subPuBdofIdx] = bioMv;
                m_bdofSubPuMvOffse2[subPuBdofIdx] = bioMv;
                subPuBdofIdx++;
              }
              subPuBdofIdx += subPuBdofIdxIncr;
            }
#else
            for (int i = 0; i < std::max (1, bioDy >> BDOF_SUBPU_DIM_LOG2); i++)
            {
              for (int j = 0; j < std::max (1, bioDx >> BDOF_SUBPU_DIM_LOG2); j++)
              {
                m_bdofSubPuMvOffset[bdofBlockOffset + bioSubPuMvIndex + i * BDOF_SUBPU_STRIDE + j] = bioMv;
                m_bdofSubPuMvOffse2[bdofBlockOffset + bioSubPuMvIndex + i * BDOF_SUBPU_STRIDE + j] = bioMv;
              }
            }
#endif
          }
          else
          {
            if (iter == 1
                && !isSubPu
                && ((ww*hh >= BDOF_SUBPU_AREA_THRESHOLD1) || (ww*hh < BDOF_SUBPU_AREA_THRESHOLD0)))
            {
              bioMv >>= 1;
            }
#if MULTI_PASS_DMVR
            int subPuBdofIdx = bdofBlockOffset + bioSubPuMvIndex;
            for (int i = 0; i <  bioDy; i += BDOF_SUBPU_DIM)
            {
              for (int j = 0; j < bioDx; j += BDOF_SUBPU_DIM)
              {
                m_bdofSubPuMvOffset[subPuBdofIdx] += bioMv;
                m_bdofSubPuMvOffse2[subPuBdofIdx]  = bioMv;
                subPuBdofIdx++;
              }
              subPuBdofIdx += subPuBdofIdxIncr;
            }
#else
            for (int i = 0; i < std::max (1, bioDy >> BDOF_SUBPU_DIM_LOG2); i++)
            {
              for (int j = 0; j < std::max (1, bioDx >> BDOF_SUBPU_DIM_LOG2); j++)
              {
                m_bdofSubPuMvOffset[bdofBlockOffset + bioSubPuMvIndex + i * BDOF_SUBPU_STRIDE + j] += bioMv;
                m_bdofSubPuMvOffse2[bdofBlockOffset + bioSubPuMvIndex + i * BDOF_SUBPU_STRIDE + j]  = bioMv;
              }
            }
#endif
          }
#else
        m_bdofSubPuMvOffset[bdofBlockOffset + bioSubPuMvIndex] = bioMv;
#endif
        if (bioMv.hor == 0 && bioMv.ver == 0)
        {
#if MULTI_PASS_DMVR_EXTENSION
          if (iter != 0
              || isSubPu
              )
          {
          if (!simBIOParameter)
          {
            g_pelBufOP.calcBIOParameter(srcY0, srcY1, gradX0, gradX1, gradY0, gradY1, widthG, heightG, src0Stride, src1Stride, widthG,
                                        bitDepth, m_absGx, m_absGy, m_dIx, m_dIy, m_signGxGy, nullptr);
            simBIOParameter = true;
          }
#endif

          // by doing this, we do not need to do second LUMA MC
#if SPEEDUP_BDOF_BILINEAR_MC
          if (needToInterpolation)
          {
            srcSubPu.blocks[0].pos().repositionTo(pu.lumaPos().offset(xBlock, yBlock));
            for (uint32_t refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
            {
              if (needRedoMc[refList])
              {
                xPredInterUni(srcSubPu, RefPicList(refList), srcMbBuf[refList], true/*bi*/, false/*bioApplied*/, true/*luma*/, false/*chroma*/, false, false);
                xPadFinalPredBuf(srcFinalY[refList], bioDx, bioDy, stridePredMC);
                ((refList == 0) ? srcY0Temp : srcY1Temp) = srcFinalY[refList];
              }
            }
          }
#endif
#if JVET_Z0136_OOB
          int   maskOffset    = yBlock * width + xBlock;
          bool* pSubMcMask[2] = { pu.cs->mcMask[0] + maskOffset, pu.cs->mcMask[1] + maskOffset };
          bool  isOOBTmp[2]   = { false, false };
#if SPEEDUP_OOB_IN_BDOF
          checkPartialOOB(pSubMcMask, isOOB, isOOBTmp, oobOrgMaskTR, oobOrgMaskBL);
          if (checkEntireOOB(pSubMcMask, isOOBTmp, bioDx, bioDy, oobOrgMaskTR, oobOrgMaskBL) == true)
          {
            if (bioDx == 4)
            {
              g_pelBufOP.addAvg4(srcY0Temp, src0Stride, srcY1Temp, src1Stride, dstY + dstBlockOffset, dstStride, bioDx,
                                 bioDy, shiftNum, offset, clpRng, pSubMcMask, width, isOOBTmp);
            }
            else
            {
              g_pelBufOP.addAvg8(srcY0Temp, src0Stride, srcY1Temp, src1Stride, dstY + dstBlockOffset, dstStride, bioDx,
                                 bioDy, shiftNum, offset, clpRng, pSubMcMask, width, isOOBTmp);
            }
          }
          else if ((isOOBTmp[0] || isOOBTmp[1]) && (bioDx + bioDy) > 8)
          {
            int oobMaskOffset = maskOffset, oobSrcOffset = 0, oobDstOffset = (int)dstBlockOffset, oobBioBlockParamOffset = bioBlockParamOffset;
            for (int oobY = 0; oobY < bioDy; oobY += 4)
            {
              for (int oobX = 0; oobX < bioDx; oobX += 4)
              {
                bool* subOobMcMask[2] = { pu.cs->mcMask[0] + oobMaskOffset, pu.cs->mcMask[1] + oobMaskOffset };
                bool  subOobTmp[2]   = { false, false };
                checkPartialOOB(subOobMcMask, isOOBTmp, subOobTmp, 3, oobMaskBL);
                if (subOobTmp[0] || subOobTmp[1])
                {
                  g_pelBufOP.addAvg4(srcY0Temp + oobSrcOffset, src0Stride, srcY1Temp + oobSrcOffset, src1Stride, dstY + oobDstOffset, dstStride,
                                     4/*bioDx*/, 4/*bioDy*/, shiftNum, offset, clpRng, subOobMcMask, width, subOobTmp);
                }
                else
                {
                  subBlockBiOptFlow(dstY + oobDstOffset, dstStride, srcY0Temp + oobSrcOffset, src0Stride, srcY1Temp + oobSrcOffset, src1Stride,
                                    oobBioBlockParamOffset, widthG, 4/*bioDx*/, 4/*bioDy*/, clpRng, shiftNum, offset, limit, subOobMcMask, width, subOobTmp);
                }
                oobMaskOffset += 4;
                oobSrcOffset += 4;
                oobDstOffset += 4;
                oobBioBlockParamOffset += 4;
              }
              oobMaskOffset += oobMaskIncr;
              oobSrcOffset += oobSrcIncr;
              oobDstOffset += oobDstIncr;
              oobBioBlockParamOffset += oobBioBlockParamIncr;
            }
          }
          else if (isOOBTmp[0] || isOOBTmp[1])
          {
            g_pelBufOP.addAvg4(srcY0Temp, src0Stride, srcY1Temp, src1Stride, dstY + dstBlockOffset, dstStride,
                               4/*bioDx*/, 4/*bioDy*/, shiftNum, offset, clpRng, pSubMcMask, width, isOOBTmp);
          }
          else
          {
            subBlockBiOptFlow(dstY + dstBlockOffset, dstStride, srcY0Temp, src0Stride, srcY1Temp, src1Stride,
                              bioBlockParamOffset, widthG, bioDx, bioDy, clpRng, shiftNum, offset, limit, pSubMcMask, width, isOOBTmp);
          }
#else
          if (isOOB[0] || isOOB[1])
          {
            for (int dir = 0; dir < 2; dir++)
            {
              bool* pMcMask = (dir == 0) ? pSubMcMask[0] : pSubMcMask[1];
              for (int y = 0; y < bioDy && !isOOBTmp[dir]; y++)
              {
                for (int x = 0; x < bioDx && !isOOBTmp[dir]; x++)
                {
                  isOOBTmp[dir] |= pMcMask[x];
                }
                pMcMask += width;
              }
            }
          }
          subBlockBiOptFlow(dstY + dstBlockOffset, dstStride, srcY0Temp, src0Stride, srcY1Temp, src1Stride,
                            bioBlockParamOffset, widthG, bioDx, bioDy, clpRng, shiftNum, offset, limit, pSubMcMask,
                            width, isOOBTmp);
#endif
#else
          subBlockBiOptFlow(dstY + dstBlockOffset, dstStride, srcY0Temp, src0Stride, srcY1Temp, src1Stride,
                            bioBlockParamOffset, widthG, bioDx, bioDy, clpRng, shiftNum, offset, limit);
#endif
#if MULTI_PASS_DMVR_EXTENSION
          }
#endif
        }
        srcBlockOffset      += bioDx;
        dstBlockOffset      += bioDx;
        bioBlockParamOffset += bioDx;
        bioSubPuMvIndex     += 1;
#if MULTI_PASS_DMVR_EXTENSION
        bioSubPuMvIndex += std::max (1, bioDx >> BDOF_SUBPU_DIM_LOG2) - 1;
#endif
      }
      srcBlockOffset      += srcBlockOffsetIncrementY;
      dstBlockOffset      += dstBlockOffsetIncrementY;
      bioBlockParamOffset += bioBlockParamOffsetIncrementY;
      bioSubPuMvIndex     += bioSubPuMvIndexIncrementY;
#if MULTI_PASS_DMVR_EXTENSION
      bioSubPuMvIndex += (std::max (1, bioDy >> BDOF_SUBPU_DIM_LOG2) - 1)  * BDOF_SUBPU_STRIDE;
#endif
    }
    return;
  }
#endif

#if MULTI_PASS_DMVR_EXTENSION
  g_pelBufOP.calcBIOParameterHighPrecision(srcY0, srcY1, gradX0, gradX1, gradY0, gradY1, widthG, heightG, src0Stride, src1Stride, widthG, bitDepth, m_piDotProduct1, m_piDotProduct2, m_piDotProduct3, m_piDotProduct5, m_piDotProduct6, m_dI
    , m_Gx, m_Gy
  );
#else
  g_pelBufOP.calcBIOParameter(srcY0, srcY1, gradX0, gradX1, gradY0, gradY1, widthG, heightG, src0Stride, src1Stride, widthG,
                              bitDepth, m_absGx, m_absGy, m_dIx, m_dIy, m_signGxGy, nullptr);
#endif
  for (int yBlock = 0; yBlock < height; yBlock += bioDy)
  {
    for (int xBlock = 0; xBlock < width; xBlock += bioDx)
    {
      srcY0Temp = srcY0 + srcBlockOffset;
      srcY1Temp = srcY1 + srcBlockOffset;
#if JVET_Z0136_OOB
      int   maskOffset    = yBlock * width + xBlock;
      bool* pSubMcMask[2] = { pu.cs->mcMask[0] + maskOffset, pu.cs->mcMask[1] + maskOffset };
      bool  isOOBTmp[2]   = { false, false };
#if SPEEDUP_OOB_IN_BDOF
      checkPartialOOB(pSubMcMask, isOOB, isOOBTmp, oobOrgMaskTR, oobOrgMaskBL);
      if (checkEntireOOB(pSubMcMask, isOOBTmp, bioDx, bioDy, oobOrgMaskTR, oobOrgMaskBL) == true)
      {
        if (bioDx == 4)
        {
          g_pelBufOP.addAvg4(srcY0Temp, src0Stride, srcY1Temp, src1Stride, dstY + dstBlockOffset, dstStride, bioDx,
                             bioDy, shiftNum, offset, clpRng, pSubMcMask, width, isOOBTmp);
        }
        else
        {
          g_pelBufOP.addAvg8(srcY0Temp, src0Stride, srcY1Temp, src1Stride, dstY + dstBlockOffset, dstStride, bioDx,
                             bioDy, shiftNum, offset, clpRng, pSubMcMask, width, isOOBTmp);
        }
      }
      else if ((isOOBTmp[0] || isOOBTmp[1]) && (bioDx + bioDy) > 8)
      {
        int oobMaskOffset = maskOffset, oobSrcOffset = 0, oobDstOffset = (int)dstBlockOffset, oobBioBlockParamOffset = bioBlockParamOffset;
        for (int oobY = 0; oobY < bioDy; oobY += 4)
        {
          for (int oobX = 0; oobX < bioDx; oobX += 4)
          {
            bool* subOobMcMask[2] = { pu.cs->mcMask[0] + oobMaskOffset, pu.cs->mcMask[1] + oobMaskOffset };
            bool  subOobTmp[2]   = { false, false };
            checkPartialOOB(subOobMcMask, isOOBTmp, subOobTmp, 3, oobMaskBL);
            if (subOobTmp[0] || subOobTmp[1])
            {
              g_pelBufOP.addAvg4(srcY0Temp + oobSrcOffset, src0Stride, srcY1Temp + oobSrcOffset, src1Stride, dstY + oobDstOffset, dstStride,
                                 4/*bioDx*/, 4/*bioDy*/, shiftNum, offset, clpRng, subOobMcMask, width, subOobTmp);
            }
            else
            {
              subBlockBiOptFlow(dstY + oobDstOffset, dstStride, srcY0Temp + oobSrcOffset, src0Stride, srcY1Temp + oobSrcOffset, src1Stride,
                                oobBioBlockParamOffset, widthG, 4/*bioDx*/, 4/*bioDy*/, clpRng, shiftNum, offset, limit, subOobMcMask, width, subOobTmp);
            }
            oobMaskOffset += 4;
            oobSrcOffset += 4;
            oobDstOffset += 4;
            oobBioBlockParamOffset += 4;
          }
          oobMaskOffset += oobMaskIncr;
          oobSrcOffset += oobSrcIncr;
          oobDstOffset += oobDstIncr;
          oobBioBlockParamOffset += oobBioBlockParamIncr;
        }
      }
      else if (isOOBTmp[0] || isOOBTmp[1])
      {
        g_pelBufOP.addAvg4(srcY0Temp, src0Stride, srcY1Temp, src1Stride, dstY + dstBlockOffset, dstStride,
                           4/*bioDx*/, 4/*bioDy*/, shiftNum, offset, clpRng, pSubMcMask, width, isOOBTmp);
      }
      else
      {
        subBlockBiOptFlow(dstY + dstBlockOffset, dstStride, srcY0Temp, src0Stride, srcY1Temp, src1Stride,
                          bioBlockParamOffset, widthG, bioDx, bioDy, clpRng, shiftNum, offset, limit, pSubMcMask, width, isOOBTmp);
      }
#else
      if (isOOB[0] || isOOB[1])
      {
        for (int dir = 0; dir < 2; dir++)
        {
          bool* pMcMask = (dir == 0) ? pSubMcMask[0] : pSubMcMask[1];
          for (int y = 0; y < bioDy && !isOOBTmp[dir]; y++)
          {
            for (int x = 0; x < bioDx && !isOOBTmp[dir]; x++)
            {
              isOOBTmp[dir] |= pMcMask[x];
            }
            pMcMask += width;
          }
        }
      }
      subBlockBiOptFlow(dstY + dstBlockOffset, dstStride, srcY0Temp, src0Stride, srcY1Temp, src1Stride,
                        bioBlockParamOffset, widthG, bioDx, bioDy, clpRng, shiftNum, offset, limit, pSubMcMask, width,
                        isOOBTmp);
#endif
#else
      subBlockBiOptFlow(dstY + dstBlockOffset, dstStride, srcY0Temp, src0Stride, srcY1Temp, src1Stride,
                        bioBlockParamOffset, widthG, bioDx, bioDy, clpRng, shiftNum, offset, limit);
#endif
      srcBlockOffset += bioDx;
      dstBlockOffset += bioDx;
      bioBlockParamOffset += bioDx;
    }
    srcBlockOffset += srcBlockOffsetIncrementY;
    dstBlockOffset += dstBlockOffsetIncrementY;
    bioBlockParamOffset += bioBlockParamOffsetIncrementY;
  }
  return;
#endif

  int xUnit = (width >> 2);
  int yUnit = (height >> 2);

  Pel *dstY0 = dstY;
  gradX0 = m_gradX0; gradX1 = m_gradX1;
  gradY0 = m_gradY0; gradY1 = m_gradY1;

  for (int yu = 0; yu < yUnit; yu++)
  {
    for (int xu = 0; xu < xUnit; xu++)
    {
      int tmpx = 0, tmpy = 0;
      int sumAbsGX = 0, sumAbsGY = 0, sumDIX = 0, sumDIY = 0;
      int sumSignGY_GX = 0;

      Pel* pGradX0Tmp = m_gradX0 + (xu << 2) + (yu << 2) * widthG;
      Pel* pGradX1Tmp = m_gradX1 + (xu << 2) + (yu << 2) * widthG;
      Pel* pGradY0Tmp = m_gradY0 + (xu << 2) + (yu << 2) * widthG;
      Pel* pGradY1Tmp = m_gradY1 + (xu << 2) + (yu << 2) * widthG;
      const Pel* SrcY1Tmp = srcY1 + (xu << 2) + (yu << 2) * src1Stride;
      const Pel* SrcY0Tmp = srcY0 + (xu << 2) + (yu << 2) * src0Stride;

      g_pelBufOP.calcBIOSums(SrcY0Tmp, SrcY1Tmp, pGradX0Tmp, pGradX1Tmp, pGradY0Tmp, pGradY1Tmp, xu, yu, src0Stride, src1Stride, widthG, bitDepth, &sumAbsGX, &sumAbsGY, &sumDIX, &sumDIY, &sumSignGY_GX);
      tmpx = (sumAbsGX == 0 ? 0 : rightShiftMSB(4 * sumDIX, sumAbsGX));
      tmpx = Clip3(-limit, limit, tmpx);

      const int tmpData = sumSignGY_GX * tmpx >> 1;

      tmpy = (sumAbsGY == 0 ? 0 : rightShiftMSB((4 * sumDIY - tmpData), sumAbsGY));
      tmpy = Clip3(-limit, limit, tmpy);

      srcY0Temp = srcY0 + (stridePredMC + 1) + ((yu*src0Stride + xu) << 2);
      srcY1Temp = srcY1 + (stridePredMC + 1) + ((yu*src0Stride + xu) << 2);
      gradX0 = m_gradX0 + offsetPos + ((yu*widthG + xu) << 2);
      gradX1 = m_gradX1 + offsetPos + ((yu*widthG + xu) << 2);
      gradY0 = m_gradY0 + offsetPos + ((yu*widthG + xu) << 2);
      gradY1 = m_gradY1 + offsetPos + ((yu*widthG + xu) << 2);

      dstY0 = dstY + ((yu*dstStride + xu) << 2);
      xAddBIOAvg4(srcY0Temp, src0Stride, srcY1Temp, src1Stride, dstY0, dstStride, gradX0, gradX1, gradY0, gradY1, widthG, (1 << 2), (1 << 2), (int)tmpx, (int)tmpy, shiftNum, offset, clpRng);
    }  // xu
  }  // yu
}

#if MULTI_PASS_DMVR
#if JVET_Z0136_OOB
void InterPrediction::subBlockBiOptFlow(Pel* dstY, const ptrdiff_t dstStride, const Pel* src0,
                                        const ptrdiff_t src0Stride, const Pel* src1, const ptrdiff_t src1Stride,
                                        int bioParamOffset,
                                        const int bioParamStride, int width, int height, const ClpRng& clpRng,
                                        const int shiftNum, const int offset, const int limit, bool* mcMask[2], ptrdiff_t mcStride, bool* isOOB) 
#else
void InterPrediction::subBlockBiOptFlow(Pel* dstY, const ptrdiff_t dstStride, const Pel* src0, const ptrdiff_t src0Stride, const Pel* src1, const ptrdiff_t src1Stride, int bioParamOffset, const int bioParamStride, int width, int height, const ClpRng& clpRng, const int shiftNum, const int offset, const int limit)
#endif
{

#if MULTI_PASS_DMVR_EXTENSION
  if (width == 4)
  {
    g_pelBufOP.calcBIOParamSum5NOSIM4(m_piDotProduct1 + bioParamOffset, m_piDotProduct5 + bioParamOffset, m_piDotProduct3 + bioParamOffset, m_piDotProduct6 + bioParamOffset, m_piDotProduct2 + bioParamOffset, bioParamStride, width, height, m_sumAbsGxSample32bit, m_sumAbsGySample32bit, m_sumDIXSample32bit, m_sumDIYSample32bit, m_sumSignGyGxSample32bit, m_dI + bioParamOffset
      , m_Gx + bioParamOffset, m_Gy + bioParamOffset
      );
  }
  else
  {
    g_pelBufOP.calcBIOParamSum5NOSIM8(m_piDotProduct1 + bioParamOffset, m_piDotProduct5 + bioParamOffset, m_piDotProduct3 + bioParamOffset, m_piDotProduct6 + bioParamOffset, m_piDotProduct2 + bioParamOffset, bioParamStride, width, height, m_sumAbsGxSample32bit, m_sumAbsGySample32bit, m_sumDIXSample32bit, m_sumDIYSample32bit, m_sumSignGyGxSample32bit, m_dI + bioParamOffset
      , m_Gx + bioParamOffset, m_Gy + bioParamOffset
    );
  }
  int* sumDIXSample32bit      = m_sumDIXSample32bit;
  int* sumAbsGxSample32bit    = m_sumAbsGxSample32bit;
  int* sumDIYSample32bit      = m_sumDIYSample32bit;
  int* sumAbsGySample32bit    = m_sumAbsGySample32bit;
  int* sumSignGyGxSample32bit = m_sumSignGyGxSample32bit;
  int* tmpxSample32bit        = m_tmpxSample32bit;
  int* tmpySample32bit        = m_tmpySample32bit;
  const int bioSubblockSize = width * height;
  int divTable[32] = { 32, 31, 30, 29, 28, 28, 27, 26, 26, 25, 24, 24, 23, 23, 22, 22, 21, 21, 20, 20, 20, 19, 19, 19, 18, 18, 18, 17, 17, 17, 17, 16 };
  int log2D = 0, msbD = 0, invD = 0, shiftD = 0, offsetD = 0;
  for (int idx = 0; idx < bioSubblockSize; idx++)
  {
    *tmpxSample32bit = 0;
    *tmpySample32bit = 0;
    if (*sumAbsGxSample32bit > 0)
    {
      log2D  = floorLog2(*sumAbsGxSample32bit);
      msbD = int((*sumAbsGxSample32bit << 5) >> log2D) & 31;
      invD = divTable[msbD];
      shiftD  = log2D + 5;
      offsetD = (1 << (shiftD - 1));
      *tmpxSample32bit = Clip3(-limit, limit, int(((*sumDIXSample32bit << 3) * invD + offsetD) >> shiftD));
    }
    if (*sumAbsGySample32bit > 0)
    {
      log2D  = floorLog2(*sumAbsGySample32bit);
      msbD = int((*sumAbsGySample32bit << 5) >> log2D) & 31;
      invD = divTable[msbD];
      shiftD  = log2D + 5;
      offsetD = (1 << (shiftD - 1));
      *tmpySample32bit = Clip3(-limit, limit, int((((*sumDIYSample32bit << 3) - ((*tmpxSample32bit)*(*sumSignGyGxSample32bit)>>1)) * invD + offsetD) >> shiftD));
    }
    sumDIXSample32bit++;
    sumAbsGxSample32bit++;
    sumDIYSample32bit++;
    sumAbsGySample32bit++;
    sumSignGyGxSample32bit++;
    tmpxSample32bit++;
    tmpySample32bit++;
  }
  bioParamOffset += ((bioParamStride + 1) << 1);
#else
#if MULTI_PASS_DMVR
  g_pelBufOP.calcBIOParamSum5(m_absGx + bioParamOffset, m_absGy + bioParamOffset, m_dIx + bioParamOffset,
                              m_dIy + bioParamOffset, m_signGxGy + bioParamOffset, bioParamStride, width, height,
                              m_sumAbsGxSample32bit, m_sumAbsGySample32bit, m_sumDIXSample32bit, m_sumDIYSample32bit, m_sumSignGyGxSample32bit);
  // sumDIX and sumDIY left shift by 2 is calculated in previous step
  const int bioSubblockSize = width * height;
  for (int sampleIndex = 0; sampleIndex < bioSubblockSize; sampleIndex++)
  {
    if (m_sumAbsGxSample32bit[sampleIndex] == 0)
    {
      m_sumDIXSample32bit[sampleIndex] = 0;
      m_sumAbsGxSample32bit[sampleIndex] = 32;
    }
    else
    {
      m_sumAbsGxSample32bit[sampleIndex] = floorLog2(m_sumAbsGxSample32bit[sampleIndex]);
    }
    if (m_sumAbsGySample32bit[sampleIndex] == 0)
    {
      m_sumDIYSample32bit[sampleIndex] = 0;
      m_sumSignGyGxSample32bit[sampleIndex] = 0;
      m_sumAbsGySample32bit[sampleIndex] = 32;
    }
    else
    {
      m_sumAbsGySample32bit[sampleIndex] = floorLog2(m_sumAbsGySample32bit[sampleIndex]);
    }
  }
  g_pelBufOP.calcBIOClippedVxVy(m_sumDIXSample32bit, m_sumAbsGxSample32bit, m_sumDIYSample32bit, m_sumAbsGySample32bit, m_sumSignGyGxSample32bit, limit, bioSubblockSize, m_tmpxSample32bit, m_tmpySample32bit);
  bioParamOffset += ((bioParamStride + 1) << 1);
#else
  bioParamOffset += ((bioParamStride + 1) << 1);
  int unitSize = 4, extendSize = 1; // unitSize = 1, extendSize = 2 gives same results as per-pixel BDOF
  for (int yUnit = 0; yUnit < height; yUnit += unitSize)
  {
    for (int xUnit = 0; xUnit < width; xUnit += unitSize)
    {
      int subTmpx = 0, subTmpy = 0;
      int subSumGx = 0, subSumGy = 0, subSumDIX = 0, subSumDIY = 0, subSumSignGyGx = 0;
      int subBioParamOffset = bioParamOffset + (yUnit - extendSize) * bioParamStride + xUnit;
      for (int ySub = -extendSize; ySub < (extendSize + unitSize); ySub++)
      {
        for (int xSub = -extendSize; xSub < (extendSize + unitSize); xSub++)
        {
          subSumGx += m_absGx[subBioParamOffset + xSub];
          subSumGy += m_absGy[subBioParamOffset + xSub];
          subSumDIX += m_dIx[subBioParamOffset + xSub];
          subSumDIY += m_dIy[subBioParamOffset + xSub];
          subSumSignGyGx += m_signGxGy[subBioParamOffset + xSub];
        }
        subBioParamOffset += bioParamStride;
      }
      subTmpx = (subSumGx == 0 ? 0 : rightShiftMSB(subSumDIX << 2, subSumGx));
      subTmpx = Clip3(-limit, limit, subTmpx);

      int mainsGxGy = subSumSignGyGx >> 12;
      int secsGxGy = subSumSignGyGx & ((1 << 12) - 1);
      int tmpData = subTmpx * mainsGxGy;
      tmpData = ((tmpData << 12) + subTmpx * secsGxGy) >> 1;
      subTmpy = (subSumGy == 0 ? 0 : rightShiftMSB(((subSumDIY << 2) - tmpData), subSumGy));
      subTmpy = Clip3(-limit, limit, subTmpy);
      int curSubIdx = yUnit * width + xUnit;
      for (int ySub = 0; ySub < unitSize; ySub++)
      {
        for (int xSub = 0; xSub < unitSize; xSub++)
        {
          m_tmpxSample32bit[curSubIdx + xSub] = subTmpx;
          m_tmpySample32bit[curSubIdx + xSub] = subTmpy;
        }
        curSubIdx += width;
      }
    }
  }
#endif
#endif
#if JVET_Z0136_OOB
  g_pelBufOP.addBIOAvgN(src0, src0Stride, src1, src1Stride, dstY, dstStride, m_gradX0 + bioParamOffset,
                        m_gradX1 + bioParamOffset, m_gradY0 + bioParamOffset, m_gradY1 + bioParamOffset, bioParamStride,
                        width, height, m_tmpxSample32bit, m_tmpySample32bit, shiftNum, offset, clpRng, mcMask, mcStride,
                        isOOB);
#else
  g_pelBufOP.addBIOAvgN(src0, src0Stride, src1, src1Stride, dstY, dstStride, m_gradX0 + bioParamOffset, m_gradX1 + bioParamOffset, m_gradY0 + bioParamOffset, m_gradY1 + bioParamOffset, bioParamStride, width, height, m_tmpxSample32bit, m_tmpySample32bit, shiftNum, offset, clpRng);
#endif
}
#endif
void InterPrediction::xAddBIOAvg4(const Pel *src0, ptrdiff_t src0Stride, const Pel *src1, ptrdiff_t src1Stride,
                                  Pel *dst, ptrdiff_t dstStride, const Pel *gradX0, const Pel *gradX1,
                                  const Pel *gradY0, const Pel *gradY1, ptrdiff_t gradStride, int width, int height,
                                  int tmpx, int tmpy, int shift, int offset, const ClpRng &clpRng)
{
  g_pelBufOP.addBIOAvg4(src0, src0Stride, src1, src1Stride, dst, dstStride, gradX0, gradX1, gradY0, gradY1, gradStride, width, height, tmpx, tmpy, shift, offset, clpRng);
}

void InterPrediction::xBioGradFilter(Pel *pSrc, ptrdiff_t srcStride, int width, int height, ptrdiff_t gradStride,
                                     Pel *gradX, Pel *gradY, int bitDepth)
{
  g_pelBufOP.bioGradFilter(pSrc, srcStride, width, height, gradStride, gradX, gradY, bitDepth);
}

void InterPrediction::xCalcBIOPar(const Pel* srcY0Temp, const Pel* srcY1Temp, const Pel* gradX0, const Pel* gradX1, const Pel* gradY0, const Pel* gradY1, int* dotProductTemp1, int* dotProductTemp2, int* dotProductTemp3, int* dotProductTemp5, int* dotProductTemp6, const int src0Stride, const int src1Stride, const int gradStride, const int widthG, const int heightG, int bitDepth)
{
  g_pelBufOP.calcBIOPar(srcY0Temp, srcY1Temp, gradX0, gradX1, gradY0, gradY1, dotProductTemp1, dotProductTemp2, dotProductTemp3, dotProductTemp5, dotProductTemp6, src0Stride, src1Stride, gradStride, widthG, heightG, bitDepth);
}

void InterPrediction::xCalcBlkGradient(int sx, int sy, int    *arraysGx2, int     *arraysGxGy, int     *arraysGxdI, int     *arraysGy2, int     *arraysGydI, int     &sGx2, int     &sGy2, int     &sGxGy, int     &sGxdI, int     &sGydI, int width, int height, int unitSize)
{
  g_pelBufOP.calcBlkGradient(sx, sy, arraysGx2, arraysGxGy, arraysGxdI, arraysGy2, arraysGydI, sGx2, sGy2, sGxGy, sGxdI, sGydI, width, height, unitSize);
}

#if MULTI_PASS_DMVR
#if JVET_Z0136_OOB
void InterPrediction::xWeightedAverage(const bool isBdofMvRefine, const int bdofBlockOffset, const PredictionUnit& pu,
                      const CPelUnitBuf& pcYuvSrc0, const CPelUnitBuf& pcYuvSrc1, PelUnitBuf& pcYuvDst,
                      const BitDepths& clipBitDepths, const ClpRngs& clpRngs, bool bioApplied, bool lumaOnly,
                      const bool chromaOnly, PelUnitBuf* yuvDstTmp, bool* mcMask[2],
                      ptrdiff_t mcStride, bool* mcMaskChroma[2], int mcCStride, bool* isOOB
#if MULTI_PASS_DMVR_EXTENSION
                      , bool isSubPu
                      , int ww, int hh
                      , int iter
#endif
)
#else
void InterPrediction::xWeightedAverage(const bool isBdofMvRefine, const int bdofBlockOffset, const PredictionUnit& pu,
                      const CPelUnitBuf& pcYuvSrc0, const CPelUnitBuf& pcYuvSrc1, PelUnitBuf& pcYuvDst,
                      const BitDepths& clipBitDepths, const ClpRngs& clpRngs, bool bioApplied, bool lumaOnly,
                      const bool chromaOnly, PelUnitBuf* yuvDstTmp
#if MULTI_PASS_DMVR_EXTENSION
                      , bool isSubPu
                      , int ww, int hh
                      , int iter
#endif
)
#endif
#else
#if JVET_Z0136_OOB
void InterPrediction::xWeightedAverage(const PredictionUnit& pu, const CPelUnitBuf& pcYuvSrc0,
                                       const CPelUnitBuf& pcYuvSrc1,
                      PelUnitBuf& pcYuvDst, const BitDepths& clipBitDepths, const ClpRngs& clpRngs,
                      const bool& bioApplied, const bool lumaOnly, const bool chromaOnly,
                      PelUnitBuf* yuvDstTmp, bool* mcMask[2], ptrdiff_t mcStride,
                      bool* mcMaskChroma[2], int mcCStride , bool* isOOB
#if MULTI_PASS_DMVR_EXTENSION
                      , bool isSubPu
                      , int ww, int hh
                      , int iter
#endif
)
#else
void InterPrediction::xWeightedAverage(const PredictionUnit& pu, const CPelUnitBuf& pcYuvSrc0,
                                       const CPelUnitBuf& pcYuvSrc1,
                      PelUnitBuf& pcYuvDst, const BitDepths& clipBitDepths, const ClpRngs& clpRngs, bool bioApplied,
                      bool lumaOnly, bool chromaOnly, PelUnitBuf* yuvDstTmp
#if MULTI_PASS_DMVR_EXTENSION
                      , bool isSubPu
                      , int ww, int hh
                      , int iter
#endif
)
#endif
#endif
{
  CHECK( (chromaOnly && lumaOnly), "should not happen" );

  const int refIdx0 = pu.refIdx[0];
  const int refIdx1 = pu.refIdx[1];

  if (refIdx0 >= 0 && refIdx1 >= 0)
  {
#if JVET_AG0135_AFFINE_CIIP
#if INTER_LIC
    Slice* slice = pu.cu->slice;
    bool alwCond = pu.ciipFlag && pu.cu->licFlag && (((slice->getPOC() - slice->getRefPOC(REF_PIC_LIST_0, 0)) == 1) && slice->getCheckLDC());
    if (pu.cu->bcwIdx != BCW_DEFAULT && (yuvDstTmp || (!pu.ciipFlag || alwCond) || (pu.ciipAffine && !pu.cu->licFlag)))
#else
    if (pu.cu->bcwIdx != BCW_DEFAULT && (yuvDstTmp || !pu.ciipFlag || pu.ciipAffine))
#endif
#else
#if INTER_LIC
    Slice* slice = pu.cu->slice;
    bool alwCond = pu.ciipFlag && pu.cu->licFlag && (((slice->getPOC() - slice->getRefPOC(REF_PIC_LIST_0, 0)) == 1) && slice->getCheckLDC());
    if (pu.cu->bcwIdx != BCW_DEFAULT && (yuvDstTmp || (!pu.ciipFlag || alwCond)))
#else
    if (pu.cu->bcwIdx != BCW_DEFAULT && (yuvDstTmp || !pu.ciipFlag))
#endif
#endif
    {
      CHECK(bioApplied, "Bcw is disallowed with BIO");
#if JVET_Z0136_OOB
      pcYuvDst.addWeightedAvg(pcYuvSrc0, pcYuvSrc1, clpRngs, pu.cu->bcwIdx, chromaOnly, lumaOnly, mcMask, mcStride,
                              mcMaskChroma, mcCStride, isOOB);
#else
      pcYuvDst.addWeightedAvg(pcYuvSrc0, pcYuvSrc1, clpRngs, pu.cu->bcwIdx, chromaOnly, lumaOnly);
#endif
#if JVET_Z0136_OOB
      if (yuvDstTmp)
      {
        yuvDstTmp->addWeightedAvg(pcYuvSrc0, pcYuvSrc1, clpRngs, BCW_DEFAULT, chromaOnly, lumaOnly, mcMask, mcStride,
                                  mcMaskChroma, mcCStride, isOOB);
      }
#else
      if (yuvDstTmp)
        yuvDstTmp->addAvg(pcYuvSrc0, pcYuvSrc1, clpRngs, chromaOnly, lumaOnly);
#endif
      return;
    }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    if (bioApplied && (pu.cu->geoFlag && chromaOnly))
    {
#if INTER_LIC
      m_bdofMvRefined = (pu.cu->licFlag == false);
#else
      m_bdofMvRefined = true;
#endif
    }
#endif
    if (bioApplied
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
      && !(pu.cu->geoFlag && chromaOnly)
#endif
      )
    {
#if !JVET_Z0136_OOB
      const int  src0Stride = pu.lwidth() + 2 * BIO_EXTEND_SIZE + 2;
      const int  src1Stride = pu.lwidth() + 2 * BIO_EXTEND_SIZE + 2;
#if MULTI_PASS_DMVR
      const Pel* pSrcY0 = m_filteredBlockTmp[2][COMPONENT_Y] + (1 + BIO_EXTEND_SIZE) * (src0Stride + 1);
      const Pel* pSrcY1 = m_filteredBlockTmp[3][COMPONENT_Y] + (1 + BIO_EXTEND_SIZE) * (src1Stride + 1);
#else
      const Pel* pSrcY0 = m_filteredBlockTmp[2][COMPONENT_Y] + 2 * src0Stride + 2;
      const Pel* pSrcY1 = m_filteredBlockTmp[3][COMPONENT_Y] + 2 * src1Stride + 2;
#endif
#endif
      bool bioEnabled = true;
      if (bioEnabled)
      {
#if MULTI_PASS_DMVR
#if JVET_Z0136_OOB
        applyBiOptFlow(isBdofMvRefine, bdofBlockOffset, pu, pcYuvSrc0, pcYuvSrc1, refIdx0, refIdx1, pcYuvDst,
                       clipBitDepths, mcMask, mcMaskChroma, isOOB
#if MULTI_PASS_DMVR_EXTENSION
                       , isSubPu
                       , ww, hh
                       , iter
#endif
        );

#else
        applyBiOptFlow(isBdofMvRefine, bdofBlockOffset, pu, pcYuvSrc0, pcYuvSrc1, refIdx0, refIdx1, pcYuvDst, clipBitDepths
#if MULTI_PASS_DMVR_EXTENSION
                       , isSubPu
                       , ww, hh
                       , iter
#endif
        );
#endif
#else
#if JVET_Z0136_OOB
        applyBiOptFlow(pu, pcYuvSrc0, pcYuvSrc1, refIdx0, refIdx1, pcYuvDst, clipBitDepths
#if MULTI_PASS_DMVR_EXTENSION
                       , isSubPu
                       , ww, hh
                       , iter
#endif
        );
#else
        applyBiOptFlow(pu, pcYuvSrc0, pcYuvSrc1, refIdx0, refIdx1, pcYuvDst, clipBitDepths
#if MULTI_PASS_DMVR_EXTENSION
                       , isSubPu
                       , ww, hh
                       , iter
#endif
        );
#endif
#endif
#if JVET_Z0136_OOB
        if (yuvDstTmp)
        {
          yuvDstTmp->addWeightedAvg(pcYuvSrc0, pcYuvSrc1, clpRngs, pu.cu->bcwIdx, false, true, mcMask, mcStride,
                                    mcMaskChroma, mcCStride, isOOB);
        }
#else
        if (yuvDstTmp)
          yuvDstTmp->bufs[0].addAvg(CPelBuf(pSrcY0, src0Stride, pu.lumaSize()), CPelBuf(pSrcY1, src1Stride, pu.lumaSize()), clpRngs.comp[0]);
#endif
      }
      else
      {
#if JVET_Z0136_OOB
        pcYuvDst.addWeightedAvg(pcYuvSrc0, pcYuvSrc1, clpRngs, BCW_DEFAULT, chromaOnly, lumaOnly, mcMask, mcStride,
                                mcMaskChroma, mcCStride, isOOB);
        if (yuvDstTmp)
        {
          yuvDstTmp->bufs[0].copyFrom(pcYuvDst.bufs[0]);
        }
#else
        pcYuvDst.bufs[0].addAvg(CPelBuf(pSrcY0, src0Stride, pu.lumaSize()), CPelBuf(pSrcY1, src1Stride, pu.lumaSize()), clpRngs.comp[0]);
        if (yuvDstTmp)
          yuvDstTmp->bufs[0].copyFrom(pcYuvDst.bufs[0]);
#endif
      }
    }
    if (!bioApplied && (lumaOnly || chromaOnly))
    {
#if JVET_Z0136_OOB
      pcYuvDst.addWeightedAvg(pcYuvSrc0, pcYuvSrc1, clpRngs, BCW_DEFAULT, chromaOnly, lumaOnly, mcMask, mcStride,
                              mcMaskChroma, mcCStride, isOOB);
#else
      pcYuvDst.addAvg(pcYuvSrc0, pcYuvSrc1, clpRngs, chromaOnly, lumaOnly);
#endif
    }
#if MULTI_PASS_DMVR
    // this part is to derive the chroma dst pred
    else if (!isBdofMvRefine || !bioApplied || yuvDstTmp != NULL)
#else
    else
#endif
    {
#if JVET_Z0136_OOB
      if (bioApplied)
      {
        pcYuvDst.addWeightedAvg(pcYuvSrc0, pcYuvSrc1, clpRngs, BCW_DEFAULT, true, false, mcMask, mcStride, mcMaskChroma, mcCStride, isOOB);
      }
      else
      {
        pcYuvDst.addWeightedAvg(pcYuvSrc0, pcYuvSrc1, clpRngs, BCW_DEFAULT, chromaOnly, lumaOnly, mcMask, mcStride, mcMaskChroma, mcCStride, isOOB);
      }
#else
      pcYuvDst.addAvg(pcYuvSrc0, pcYuvSrc1, clpRngs, bioApplied);
#endif
    }
#if INTER_LIC && MULTI_PASS_DMVR
    else if (isBdofMvRefine == true && pu.cu->licFlag == true)
    {
#if JVET_Z0136_OOB
      pcYuvDst.addWeightedAvg(pcYuvSrc0, pcYuvSrc1, clpRngs, BCW_DEFAULT, true/*chromaOnly*/, false/*lumaOnly*/, mcMask, mcStride, mcMaskChroma, mcCStride, isOOB);
#else
      pcYuvDst.addWeightedAvg(pcYuvSrc0, pcYuvSrc1, clpRngs, BCW_DEFAULT, true/*chromaOnly*/, false/*lumaOnly*/);
#endif    
    }
#endif
    if (yuvDstTmp)
    {
      if (bioApplied)
      {
        if (isChromaEnabled(yuvDstTmp->chromaFormat))
        {
          yuvDstTmp->bufs[1].copyFrom(pcYuvDst.bufs[1]);
          yuvDstTmp->bufs[2].copyFrom(pcYuvDst.bufs[2]);
        }
      }
      else
      {
        yuvDstTmp->copyFrom(pcYuvDst, lumaOnly, chromaOnly);
      }
    }
  }
  else if (refIdx0 >= 0 && refIdx1 < 0)
  {
#if ENABLE_OBMC
    if ( false )
#else
    if( pu.cu->geoFlag )
#endif
    {
#if GPM_BASE_CHANGE
      pcYuvDst.copyFrom( pcYuvSrc0, lumaOnly, chromaOnly );
#else
      pcYuvDst.copyFrom( pcYuvSrc0 );
#endif
    }
    else
    {
      pcYuvDst.copyClip( pcYuvSrc0, clpRngs, lumaOnly, chromaOnly );
    }
    if (yuvDstTmp)
    {
      yuvDstTmp->copyFrom( pcYuvDst, lumaOnly, chromaOnly );
    }
  }
  else if (refIdx0 < 0 && refIdx1 >= 0)
  {
#if ENABLE_OBMC
    if ( false )
#else
    if( pu.cu->geoFlag )
#endif
    {
#if GPM_BASE_CHANGE
      pcYuvDst.copyFrom( pcYuvSrc1, lumaOnly, chromaOnly );
#else
      pcYuvDst.copyFrom( pcYuvSrc1 );
#endif
    }
    else
    {
      pcYuvDst.copyClip( pcYuvSrc1, clpRngs, lumaOnly, chromaOnly );
    }
    if (yuvDstTmp)
    {
      yuvDstTmp->copyFrom(pcYuvDst, lumaOnly, chromaOnly);
    }
  }
}

void InterPrediction::motionCompensation(PredictionUnit &pu, PelUnitBuf &predBuf, const RefPicList eRefPicList,
                                         const bool luma, const bool chroma, PelUnitBuf *predBufWOBIO,
                                         const bool isSubPu)
{
  // Note: there appears to be an interaction with weighted prediction that
  // makes the code follow different paths if chroma is on or off (in the encoder).
  // Therefore for 4:0:0, "chroma" is not changed to false.
#if MULTI_HYP_PRED
  if (pu.numAddHyps > 0)
  {
    CHECK(pu.ciipFlag, "ciip flag should be 0");
    CHECK(pu.cu->geoFlag, "geo flag shoule be 0");
    CHECK(eRefPicList != REF_PIC_LIST_X, "Multi Hyp: eRefPicList != REF_PIC_LIST_X");
    xAddHypMC(pu, predBuf, predBufWOBIO, luma, chroma, false);
    return;
  }
#else
  CHECK(predBufWOBIO && pu.ciipFlag, "the case should not happen!");
#endif

  if (!pu.cs->pcv->isEncoder)
  {
#if JVET_AE0169_BIPREDICTIVE_IBC
    if (CU::isIBC(*pu.cu) && pu.interDir == 1)
#else
    if (CU::isIBC(*pu.cu))
#endif
    {
      CHECK(!luma, "IBC only for Chroma is not allowed.");
      xIntraBlockCopy(pu, predBuf, COMPONENT_Y);
#if JVET_AC0112_IBC_LIC && !JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
      bool doIBCLic = pu.cu->ibcLicFlag;
#if JVET_AC0112_IBC_CIIP
      doIBCLic &= !pu.ibcCiipFlag;
#endif
#if JVET_AC0112_IBC_GPM
      doIBCLic &= !pu.ibcGpmFlag;
#endif
      if (doIBCLic)
      {
        PelBuf dstBuf = predBuf.Y();
        xLocalIlluComp(pu, COMPONENT_Y, pu.bv, dstBuf);
      }
#endif
      if (chroma && isChromaEnabled(pu.chromaFormat))
      {
        xIntraBlockCopy(pu, predBuf, COMPONENT_Cb);
        xIntraBlockCopy(pu, predBuf, COMPONENT_Cr);
#if JVET_AC0112_IBC_LIC && !JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
        if (doIBCLic)
        {
          PelBuf dstBufCb = predBuf.Cb();
          xLocalIlluComp(pu, COMPONENT_Cb, pu.bv, dstBufCb);
          PelBuf dstBufCr = predBuf.Cr();
          xLocalIlluComp(pu, COMPONENT_Cr, pu.bv, dstBufCr);
        }
#endif
      }
      return;
    }
  }
  // dual tree handling for IBC as the only ref
  if ((!luma || !chroma) && eRefPicList == REF_PIC_LIST_0)
  {
    xPredInterUni(pu, eRefPicList, predBuf, false, false, luma, chroma);
    return;
  }
  // else, go with regular MC below
        CodingStructure &cs = *pu.cs;
  const PPS &pps            = *cs.pps;
  const SliceType sliceType =  cs.slice->getSliceType();
  if( eRefPicList != REF_PIC_LIST_X )
  {
    CHECK(predBufWOBIO != nullptr, "the case should not happen!");
    if (!CU::isIBC(*pu.cu) && ((sliceType == P_SLICE && pps.getUseWP()) || (sliceType == B_SLICE && pps.getWPBiPred()))
#if INTER_LIC
      && !pu.cu->licFlag
#endif
      )
    {
      xPredInterUni(pu, eRefPicList, predBuf, true, false, luma, chroma);
      xWeightedPredictionUni(pu, predBuf, eRefPicList, predBuf, -1, m_maxCompIDToPred, (luma && !chroma),
                             (!luma && chroma));
    }
    else
    {
      xPredInterUni(pu, eRefPicList, predBuf, false, false, luma, chroma);
    }
  }
  else
  {
#if !MULTI_PASS_DMVR_EXTENSION
    const int refIdx0 = pu.refIdx[REF_PIC_LIST_0];
    const int refIdx1 = pu.refIdx[REF_PIC_LIST_1];
#endif
#if !INTER_RM_SIZE_CONSTRAINTS && !MULTI_PASS_DMVR_EXTENSION
#if ENABLE_OBMC
    if (pu.cu->isobmcMC == false)
#endif
    CHECK(!pu.cu->affine && refIdx0 >= 0 && refIdx1 >= 0 && pu.lwidth() + pu.lheight() == 12,
          "invalid 4x8/8x4 bi-predicted blocks");
#endif

#if !MULTI_PASS_DMVR_EXTENSION
    bool bioApplied = false;
    if (pu.cs->sps->getBDOFEnabledFlag() && !pu.cs->picHeader->getBdofDisabledFlag())
    {
      if (pu.cu->affine || isSubPu)
      {
        bioApplied = false;
      }
      else
      {
#if JVET_AJ0097_BDOF_LDB
        const bool bioLDB = PU::isBiPredFromSameDirUnEqDistPoc(pu) && !pu.cu->geoFlag
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
            && PU::isMergeIndexBDOFCondition(pu)
#endif
            ;
        bioApplied = (PU::isSimpleSymmetricBiPred(pu) || bioLDB) && PU::dmvrBdofSizeCheck(pu) && !pu.ciipFlag && !pu.cu->smvdMode;
#else
        bioApplied = PU::isSimpleSymmetricBiPred(pu) && PU::dmvrBdofSizeCheck(pu) && !pu.ciipFlag && !pu.cu->smvdMode;
#endif
      }
      if (pu.mmvdEncOptMode == 2 && pu.mmvdMergeFlag)
      {
        bioApplied = false;
      }
#if ENABLE_OBMC
      if (pu.cu->isobmcMC)
      {
        bioApplied = false;
      }
#endif
#if JVET_AG0098_AMVP_WITH_SBTMVP
      if (pu.amvpSbTmvpFlag)
      {
        bioApplied = false;
      }
#endif
    }

    bool refIsScaled = ( refIdx0 < 0 ? false : pu.cu->slice->getRefPic( REF_PIC_LIST_0, refIdx0 )->isRefScaled( pu.cs->sps, pu.cs->pps ) ) ||
                       ( refIdx1 < 0 ? false : pu.cu->slice->getRefPic( REF_PIC_LIST_1, refIdx1 )->isRefScaled( pu.cs->sps, pu.cs->pps ) );
    bioApplied = refIsScaled ? false : bioApplied;
    bool dmvrApplied = !isSubPu && PU::checkDMVRCondition(pu);
#if MULTI_PASS_DMVR
    if ((pu.lumaSize().width > MAX_BDOF_APPLICATION_REGION || pu.lumaSize().height > MAX_BDOF_APPLICATION_REGION)
        && pu.mergeType != MergeType::SUBPU_ATMVP && (bioApplied && !dmvrApplied && !pu.bdmvrRefine))
#else
    if ((pu.lumaSize().width > MAX_BDOF_APPLICATION_REGION || pu.lumaSize().height > MAX_BDOF_APPLICATION_REGION)
        && pu.mergeType != MergeType::SUBPU_ATMVP && (bioApplied && !dmvrApplied))
#endif
    {
      xSubPuBio(pu, predBuf, eRefPicList, predBufWOBIO);
    }
    else
#endif
    {
#if MULTI_PASS_DMVR_EXTENSION
#if JVET_AG0098_AMVP_WITH_SBTMVP
      if ((pu.mergeType != MergeType::DEFAULT_N && pu.mergeType != MergeType::IBC) || pu.availableBdofRefinedMv == AFFINE_SUBPU_BDOF_APPLY_AND_STORE_MV || pu.availableBdofRefinedMv == AFFINE_SUBPU_BDOF_APPLY_WITHOUT_STORE_MV || pu.amvpSbTmvpFlag)
#else
      if( (pu.mergeType != MergeType::DEFAULT_N && pu.mergeType != MergeType::IBC) || pu.availableBdofRefinedMv == AFFINE_SUBPU_BDOF_APPLY_AND_STORE_MV || pu.availableBdofRefinedMv == AFFINE_SUBPU_BDOF_APPLY_WITHOUT_STORE_MV)
#endif
#else
#if JVET_AG0098_AMVP_WITH_SBTMVP
      if ((pu.mergeType != MergeType::DEFAULT_N && pu.mergeType != MergeType::IBC) || pu.amvpSbTmvpFlag)
#else
      if (pu.mergeType != MergeType::DEFAULT_N && pu.mergeType != MergeType::IBC)
#endif
#endif
      {
        CHECK(predBufWOBIO != nullptr, "the case should not happen!");
        xSubPuMC(pu, predBuf, eRefPicList, luma, chroma);
      }
      else if (xCheckIdenticalMotion(pu))
      {
        xPredInterUni(pu, REF_PIC_LIST_0, predBuf, false, false, luma, chroma);
#if JVET_AG0276_NLIC
        if (pu.cu->altLMFlag)
        {
          for (int comp = 0; comp < MAX_NUM_COMPONENT; comp++)
          {
            ComponentID compID = (ComponentID)comp;
            if (!luma && isLuma(compID))
            {
              continue;
            }
            if (!chroma && isChroma(compID))
            {
              continue;
            }

            int scale = pu.cu->altLMParaUnit.scale[comp];
            int shift = 5;
            int offset = pu.cu->altLMParaUnit.offset[comp];
            predBuf.bufs[comp].linearTransform(scale, shift, offset, true, pu.cu->slice->clpRng(compID));
          }
        }
#endif
#if INTER_LIC
        Slice* slice = pu.cu->slice;
        if (m_storeBeforeLIC && !m_isAddHypMC)
        {
          if (pu.mergeFlag && ((slice->getPOC() - slice->getRefPOC(REF_PIC_LIST_0, 0)) == 1) && slice->getCheckLDC())
          {
            m_predictionBeforeLIC.copyFrom(predBuf, (luma && !chroma), (chroma && !luma));
          }
          else
          {
            UnitArea localUnitArea(pu.chromaFormat, Area(0, 0, pu.lumaSize().width, pu.lumaSize().height));
            PelUnitBuf predBeforeLICBuffer = m_acPredBeforeLICBuffer[REF_PIC_LIST_0].getBuf(localUnitArea);
            m_predictionBeforeLIC.copyFrom(predBeforeLICBuffer, (luma && !chroma), (chroma && !luma));
          }
        }
        bool disCond = pu.ciipFlag && !(((slice->getPOC() - slice->getRefPOC(REF_PIC_LIST_0, 0)) == 1) && slice->getCheckLDC());
        if (pu.cu->licFlag && !disCond)
        {
          for (int comp = 0; comp < MAX_NUM_COMPONENT; comp++)
          {
            m_scale[REF_PIC_LIST_1][comp] = m_scale[REF_PIC_LIST_0][comp];
            m_offset[REF_PIC_LIST_1][comp] = m_offset[REF_PIC_LIST_0][comp];
          }
        }
#endif
        if (predBufWOBIO)
        {
          predBufWOBIO->copyFrom(predBuf, (luma && !chroma), (chroma && !luma));
        }
      }
      else
      {
#if MULTI_PASS_DMVR
        m_bdofMvRefined = false;
#if !MULTI_PASS_DMVR_EXTENSION
        if (pu.bdmvrRefine && !bioApplied)
        {
          for (int bdofSubPuIdx = 0; bdofSubPuIdx < BDOF_SUBPU_MAX_NUM; bdofSubPuIdx++)
          {
            m_bdofSubPuMvOffset[bdofSubPuIdx].setZero();
          }
        }
#endif
        xPredInterBi(pu, predBuf, luma, chroma, predBufWOBIO, isSubPu);
        if (m_bdofMvRefined)
        {
#if MULTI_PASS_DMVR_EXTENSION
          xPredInterBiSubPuBDOF(pu, predBuf, luma, chroma, isSubPu);  // do not change the predBufWOBIO
#else
          xPredInterBiSubPuBDOF(pu, predBuf, luma, chroma);  // do not change the predBufWOBIO
#endif
#if INTER_LIC && JVET_AG0276_NLIC
          if (pu.cu->altLMFlag)
          {
            for (int comp = 0; comp < MAX_NUM_COMPONENT; comp++)
            {
              ComponentID compID = (ComponentID)comp;
              if (!luma && isLuma(compID))
              {
                continue;
              }
              if (!chroma && isChroma(compID))
              {
                continue;
              }

              int scale = pu.cu->altLMParaUnit.scale[comp];
              int shift = 5;
              int offset = pu.cu->altLMParaUnit.offset[comp];
              predBuf.bufs[comp].linearTransform(scale, shift, offset, true, pu.cu->slice->clpRng(compID));
            }
          }
#endif
          m_bdofMvRefined = false;
        }
#else
        xPredInterBi(pu, predBuf, luma, chroma, predBufWOBIO, isSubPu);
#endif
      }
    }
  }

#if !ENABLE_OBMC
#if GPM_EXTENSION
  if (pu.cu->geoFlag && pu.interDir == 3)
  {
    const bool lumaOnly = luma && !chroma;
    const bool chromaOnly = !luma && chroma;
    convert2HighPrec(pu, predBuf, lumaOnly, chromaOnly);
  }
#endif
#endif

  return;
}

#if GPM_EXTENSION
void InterPrediction::convert2HighPrec(PredictionUnit& pu, PelUnitBuf& predBuf, bool lumaOnly, bool chromaOnly, PelUnitBuf* yuvPredTmp)
{
  const size_t istart = chromaOnly ? 1 : 0;
  const size_t iend = lumaOnly ? 1 : predBuf.bufs.size();

  CHECK(lumaOnly && chromaOnly, "should not happen");

  if (yuvPredTmp)
  {
    CHECK(yuvPredTmp->bufs.size() != predBuf.bufs.size(), "src buffer size differs from dst buffer size, better doublecheck");
  }

  PelUnitBuf& dstBuf = yuvPredTmp ? *yuvPredTmp : predBuf;

  for (size_t i = istart; i < iend; i++)
  {
    const ComponentID compId = ComponentID(i);
    const ClpRng& clpRng = pu.cu->slice->clpRng(compId);

    const int biShift = IF_INTERNAL_PREC - pu.cu->slice->clpRng(compId).bd;
    const Pel biOffset = -IF_INTERNAL_OFFS;
    dstBuf.bufs[compId].linearTransform(1, -biShift, biOffset, false, clpRng);
  }
}
#endif

void InterPrediction::motionCompensateCu(CodingUnit &cu, const RefPicList eRefPicList, const bool luma,
                                         const bool chroma)
{
  for( auto &pu : CU::traversePUs( cu ) )
  {
    PelUnitBuf predBuf = cu.cs->getPredBuf( pu );
    motionCompensation(pu, predBuf, eRefPicList, luma, chroma, nullptr, false);
  }
}

void InterPrediction::motionCompensatePu(PredictionUnit &pu, const RefPicList eRefPicList, const bool luma,
                                         const bool chroma)
{
  PelUnitBuf predBuf = pu.cs->getPredBuf( pu );
  motionCompensation(pu, predBuf, eRefPicList, luma, chroma, nullptr, false);
}
#if ENABLE_OBMC
/** Function for sub-block based Overlapped Block Motion Compensation (OBMC).
*
* This function can:
* 1. Perform sub-block OBMC for a CU.
* 2. Before motion estimation, subtract (scaled) predictors generated by applying neighboring motions to current CU/PU from the original signal of current CU/PU,
*    to make the motion estimation biased to OBMC.
*/
void InterPrediction::subBlockOBMC(PredictionUnit& pu, PelUnitBuf* pDst, bool doLuma, bool doChroma)
{
#if JVET_AL0079_AFFINE_MC_OBMC_CONDITION && MULTI_PASS_DMVR_EXTENSION
  if (pu.cs->sps->getUseOBMC() && !pu.cs->slice->getUseIBC() && pu.mergeFlag && PU::checkDoAffineBdofRefine(pu))
  {
    pu.cu->obmcFlag = true;
  }
#endif
  if (
    pu.cs->sps->getUseOBMC() == false
    || pu.cu->obmcFlag == false
    || pu.lwidth() * pu.lheight() < 32
#if INTRA_OBMC
#if INTRA_TMP
    || ((pu.cu->tmpFlag || pu.cu->predMode == MODE_IBC) && !CU::isIntraObmcAllowed(*pu.cu))
#else
    || (pu.cu->predMode == MODE_IBC && !CU::isIntraObmcAllowed(*pu.cu))
#endif
#else
    || CU::isIBC(*pu.cu)
#if JVET_AC0112_IBC_LIC && !INTER_LIC
    || pu.cu->ibcLicFlag
#endif
#endif
    )
  {
    pu.cu->obmcFlag = false;
    return;
  }
#if INTRA_OBMC
  if (pu.cu->predMode == MODE_IBC)
  {
    doChroma = false;
  }
#endif
#if INTRA_OBMC
#if INTRA_TMP
  if (pu.cu->cs->sps->getUseOBMC() && ((pu.cu->predMode == MODE_INTER && pu.mergeFlag) || CU::isIBC(*pu.cu) || PU::isTmp(pu)))
#else
  if (pu.cu->cs->sps->getUseOBMC() && ((pu.cu->predMode == MODE_INTER && pu.mergeFlag) || CU::isIBC(*pu.cu)))
#endif
#else
  if (pu.cu->cs->sps->getUseOBMC() && pu.cu->predMode == MODE_INTER && pu.mergeFlag)
#endif
  {
    if (!m_neighbSccChecked)
    {
      m_nbIsSCC = isSCC(pu);
      m_neighbSccChecked = true;
    }
    if (m_nbIsSCC)
    {
      pu.cu->obmcFlag = false;
      return;
    }
  }

#if INTRA_OBMC
#if INTRA_OBMC
#if INTRA_TMP
  const bool isInterBlk = (CU::isIBC(*pu.cu) || PU::isTmp(pu)) ? false : true;
#else
  const bool isInterBlk = CU::isIBC(*pu.cu) ? false : true;
#endif
#endif
  if (pu.cs->sps->getUseDimd() && !m_dimdForOBMCFilled)
  {
    m_modeGetCheck[0] = m_pcIntraPred->getGradForOBMC(pu, pu.cu->cs->picture->getRecoBuf(pu.Y()), pu.Y(), *pu.cu, true, pu.cs->pcv->minCUWidth, m_modeBuf[0]);
    m_modeGetCheck[1] = m_pcIntraPred->getGradForOBMC(pu, pu.cu->cs->picture->getRecoBuf(pu.Y()), pu.Y(), *pu.cu, false, pu.cs->pcv->minCUWidth, m_modeBuf[1]);

    m_dimdForOBMCFilled = true;
  }
#endif

  const UnitArea orgPuArea = pu;
  PredictionUnit subPu = pu;

  const uint32_t uiWidth = pu.lwidth();
  const uint32_t uiHeight = pu.lheight();

  const uint32_t uiMinCUW = pu.cs->pcv->minCUWidth;

  const uint32_t uiHeightInBlock = uiHeight / uiMinCUW;
  const uint32_t uiWidthInBlock = uiWidth / uiMinCUW;

#if MULTI_PASS_DMVR
#if JVET_AG0098_AMVP_WITH_SBTMVP
  bool bSubMotion = pu.cu->affine || pu.bdmvrRefine || pu.amvpSbTmvpFlag;
#else
  bool bSubMotion = pu.cu->affine || pu.bdmvrRefine;
#endif
#else
#if JVET_AG0098_AMVP_WITH_SBTMVP
  bool bSubMotion = pu.cu->affine || PU::checkDMVRCondition(pu) || pu.amvpSbTmvpFlag;
#else
  bool bSubMotion = pu.cu->affine || PU::checkDMVRCondition(pu);
#endif
#endif
#if JVET_AL0079_AFFINE_MC_OBMC_CONDITION && MULTI_PASS_DMVR_EXTENSION
  // gmpAffine mode will set both geoFlag and affineFlag in OBMC process
  if (pu.cu->affine && pu.mergeType == MergeType::DEFAULT_N && !PU::checkDoAffineBdofRefine(pu))
  {
    bSubMotion = false;
  }
#endif
#if AFFINE_MC_ENHANCEMENT
  if (doLuma == false && pu.cu->affine == true && pu.mergeType == MergeType::DEFAULT_N
#if SPEEDUP_PIXEL_AFFINE_MC
      && pu.afMmvdFlag == false
#endif
      )
  {
    bSubMotion = false;
  }
#endif

  m_geoOBMC = pu.cu->geoFlag;

#if OBMC_MVD_BASED_SPEED_UP
  const int cuArea = pu.lumaSize().area();
  CHECK(!((OBMC_MVD_THR_UNI_MIN_HIGH > OBMC_MVD_THR_UNI_MIN_MEDIUM)
          && (OBMC_MVD_THR_UNI_MIN_MEDIUM > OBMC_MVD_THR_UNI_MIN_LOW)),
        "OBMC MVD thresholds are not monotonic");
  const int minThr = (cuArea <= 128) ? OBMC_MVD_THR_UNI_MIN_LOW
                                     : ((cuArea <= 512) ? OBMC_MVD_THR_UNI_MIN_MEDIUM : OBMC_MVD_THR_UNI_MIN_HIGH);
#endif

  MotionInfo neighMi = MotionInfo();
#if INTER_LIC || (INTRA_OBMC && JVET_AC0112_IBC_LIC)
  int  licScale[2][3] = { {LIC_BASE_SCALE,}, }, licOffset[2][3] = { {0,}, };
#endif
#if INTER_LIC && (INTRA_OBMC && JVET_AC0112_IBC_LIC)
  bool licFlag = pu.cu->licFlag;
  bool ibcLicFlag = pu.cu->ibcLicFlag;
  setLicParam(ibcLicFlag || licFlag, pu.refIdx[0], pu.refIdx[1], doLuma, doChroma, pu.cu->licScale, pu.cu->licOffset, licScale, licOffset);
#elif INTER_LIC
  bool licFlag = pu.cu->licFlag;
  setLicParam(licFlag, pu.refIdx[0], pu.refIdx[1], doLuma, doChroma, pu.cu->licScale, pu.cu->licOffset, licScale, licOffset);
#else
  bool ibcLicFlag = pu.cu->ibcLicFlag;
  setLicParam(ibcLicFlag, pu.refIdx[0], pu.refIdx[1], doLuma, doChroma, pu.cu->licScale, pu.cu->licOffset, licScale, licOffset);
#endif
#if AFFINE_MC_ENHANCEMENT
  MergeType orgPuMrgType = pu.mergeType;
#if SPEEDUP_PIXEL_AFFINE_MC
#if INTER_LIC
  bool orgAffMmvdFlag = (pu.affineOppositeLic == false && pu.cu->geoFlag == false && pu.afMmvdFlag == true);
#else
  bool orgAffMmvdFlag = (pu.cu->geoFlag == false && pu.afMmvdFlag == true);
#endif
#endif
#endif
#if JVET_AG0276_NLIC
  bool altLMFlag = pu.cu->altLMFlag;
  AltLMInterUnit altLMParaUnit = pu.cu->altLMParaUnit;
#endif
  int bcwIdx = pu.cu->bcwIdx;
  bool affine = pu.cu->affine;
  bool geo = pu.cu->geoFlag;
#if INTRA_OBMC
#if INTRA_TMP
  bool tmpFlag = pu.cu->tmpFlag;
#endif
  PredMode predMode = pu.cu->predMode;
#endif
  subPu.cu->affine = false;
  subPu.cu->bcwIdx = BCW_DEFAULT;
  subPu.cu->geoFlag = false;
#if INTER_LIC
  subPu.cu->licFlag = false;
#endif
  subPu.ciipFlag = false;
#if JVET_AG0135_AFFINE_CIIP
  subPu.ciipAffine = false;
#endif
#if INTRA_OBMC
  subPu.multiRefIdx = 0;
#if CIIP_EXTENSION
  subPu.ciipPDPC = false;
#endif
#if INTRA_OBMC && JVET_AC0112_IBC_LIC
  subPu.cu->ibcLicFlag = false;
#endif
#if INTRA_TMP
  if (PU::isTmp(pu))
  {
    subPu.cu->predMode = MODE_IBC;
    subPu.cu->tmpFlag = false;
  }
#endif
#endif
  subPu.mmvdEncOptMode = 0;
#if MULTI_PASS_DMVR
  subPu.bdmvrRefine = false;
#endif
#if JVET_AG0098_AMVP_WITH_SBTMVP
  subPu.amvpSbTmvpFlag = false;
#endif
  subPu.mmvdMergeFlag = false;
#if MULTI_HYP_PRED
  subPu.addHypData.clear();
  subPu.numAddHyps = 0;
#endif
  PelUnitBuf pcYuvPred = pDst == nullptr ? pu.cs->getPredBuf(pu) : *pDst;

  UnitArea localUnitAreaL(pu.chromaFormat, Area(0, 0, uiMinCUW, pu.lheight()));
  UnitArea localUnitAreaT(pu.chromaFormat, Area(0, 0, pu.lwidth(), uiMinCUW));

  PelUnitBuf pcYuvTmpPredL0 = (m_obmcSLmode != 0) ? m_tmpNbObmcBufL.getBuf(localUnitAreaL) : m_tmpObmcBufL0.getBuf(localUnitAreaL);
  PelUnitBuf pcYuvTmpPredT0 = (m_obmcSLmode != 0) ? m_tmpNbObmcBufA.getBuf(localUnitAreaT) : m_tmpObmcBufT0.getBuf(localUnitAreaT);

#if INTRA_OBMC
  PelUnitBuf pcYuvTmpIntraPredL0 = m_tmpNbIntraObmcBufL.getBuf(localUnitAreaL);
  PelUnitBuf pcYuvTmpIntraPredT0 = m_tmpNbIntraObmcBufA.getBuf(localUnitAreaT);

  PelUnitBuf beforeOBMC = m_beforeOBMCBuf.subBuf(UnitAreaRelative(*pu.cu, pu));
  if (!m_geoOBMC)
  {
    beforeOBMC.copyFrom(pcYuvPred, doLuma && !doChroma, !doLuma && doChroma);
  }
#endif

  for (int iBlkBoundary = 0; iBlkBoundary < 2; iBlkBoundary++)  // 0 - top; 1 - left
  {
    unsigned int uiLengthInBlock = ((iBlkBoundary == 0) ? uiWidthInBlock : uiHeightInBlock);


    int iSub = 0, iState = 0;

    while (iSub < uiLengthInBlock)
    {
      int      iLength = 0;
      Position curOffset = (iBlkBoundary == 0) ? Position(iSub * uiMinCUW, 0) : Position(0, iSub * uiMinCUW);

#if INTER_LIC || (INTRA_OBMC && JVET_AC0112_IBC_LIC)
      Position posNeighbor;
#endif
      subPu.cu->bcwIdx = bcwIdx;
#if INTER_LIC && (INTRA_OBMC && JVET_AC0112_IBC_LIC)
      subPu.cu->licFlag = licFlag;
      subPu.cu->ibcLicFlag = ibcLicFlag;
      setLicParam(licFlag || ibcLicFlag, pu.refIdx[0], pu.refIdx[1], doLuma, doChroma, licScale, licOffset, pu.cu->licScale, pu.cu->licOffset);
#elif INTER_LIC
      subPu.cu->licFlag = licFlag;
      setLicParam(licFlag, pu.refIdx[0], pu.refIdx[1], doLuma, doChroma, licScale, licOffset, pu.cu->licScale, pu.cu->licOffset);
#else
      subPu.cu->ibcLicFlag = ibcLicFlag;
      setLicParam(ibcLicFlag, pu.refIdx[0], pu.refIdx[1], doLuma, doChroma, licScale, licOffset, pu.cu->licScale, pu.cu->licOffset);
#endif
#if JVET_AG0276_NLIC
      subPu.cu->altLMFlag = altLMFlag;
      subPu.cu->altLMParaUnit = altLMParaUnit;
#endif
      iState = PU::getSameNeigMotion(pu, neighMi, curOffset, iBlkBoundary, iLength, uiLengthInBlock - iSub, (m_obmcSLmode == 1) ? 1 : 0);

      if (iState == 2)  // do OBMC
      {
        subPu = neighMi;
        if (iBlkBoundary == 0)
        {
          subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(orgPuArea.lumaPos().offset(iSub * uiMinCUW, 0), Size{ iLength * uiMinCUW, uiMinCUW })));
#if INTER_LIC || (INTRA_OBMC && JVET_AC0112_IBC_LIC)
          posNeighbor = orgPuArea.lumaPos().offset(iSub * uiMinCUW, -1);
#endif
        }
        else
        {
          subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(orgPuArea.lumaPos().offset(0, iSub * uiMinCUW), Size{ uiMinCUW, iLength * uiMinCUW })));
#if INTER_LIC || (INTRA_OBMC && JVET_AC0112_IBC_LIC)
          posNeighbor = orgPuArea.lumaPos().offset(-1, iSub * uiMinCUW);
#endif
        }

        const UnitArea predArea = UnitAreaRelative(orgPuArea, subPu);
        PelUnitBuf     cPred = pcYuvPred.subBuf(predArea);
        PelUnitBuf cTmp1;

        if (iBlkBoundary == 0)//above
        {
          cTmp1 = pcYuvTmpPredT0.subBuf(predArea);
        }
        else//left
        {
          cTmp1 = pcYuvTmpPredL0.subBuf(predArea);
        }
#if INTRA_OBMC
        PelUnitBuf cTmpBeforeOBMC = beforeOBMC.subBuf(predArea);
#endif
#if INTER_LIC || (INTRA_OBMC && JVET_AC0112_IBC_LIC)
        PredictionUnit* neighPu = pu.cs->getPU(posNeighbor, pu.chType);
#endif
        subPu.cu->bcwIdx = neighPu->cu->bcwIdx;
#if INTER_LIC && (INTRA_OBMC && JVET_AC0112_IBC_LIC)
        subPu.cu->licFlag = neighPu->cu->licFlag;
        subPu.cu->ibcLicFlag = neighPu->cu->ibcLicFlag;
        setLicParam(subPu.cu->licFlag || subPu.cu->ibcLicFlag, subPu.refIdx[0], subPu.refIdx[1], doLuma, doChroma, neighPu->cu->licScale, neighPu->cu->licOffset, subPu.cu->licScale, subPu.cu->licOffset);
#elif INTER_LIC
        subPu.cu->licFlag = neighPu->cu->licFlag;
        setLicParam(subPu.cu->licFlag, subPu.refIdx[0], subPu.refIdx[1], doLuma, doChroma, neighPu->cu->licScale, neighPu->cu->licOffset, subPu.cu->licScale, subPu.cu->licOffset);
#else
        subPu.cu->ibcLicFlag = neighPu->cu->ibcLicFlag;
        setLicParam(subPu.cu->ibcLicFlag, subPu.refIdx[0], subPu.refIdx[1], doLuma, doChroma, neighPu->cu->licScale, neighPu->cu->licOffset, subPu.cu->licScale, subPu.cu->licOffset);
#endif
#if JVET_AG0276_NLIC
        subPu.cu->altLMFlag = neighPu->cu->altLMFlag;
        subPu.cu->altLMParaUnit = neighPu->cu->altLMParaUnit;
#endif
#if INTRA_OBMC
        std::vector<Pel>* lut = nullptr;
        PredMode modeBak = subPu.cu->predMode;
        subPu.cu->predMode = subPu.refIdx[0] == IBC_REF_IDX ? MODE_IBC : MODE_INTER;
        int imv = subPu.cu->imv;
        if (m_pcReshape->getSliceReshaperInfo().getUseSliceReshaper() && m_pcReshape->getCTUFlag())
        {
          lut = (CU::isIBC(*pu.cu) && !neighMi.isIBCmot) ? &m_pcReshape->getFwdLUT() : (!CU::isIBC(*pu.cu) && neighMi.isIBCmot) ? &m_pcReshape->getInvLUT() : nullptr;
        }
        if (neighMi.isIBCmot)
        {
          subPu.cu->imv = 0;
        }
#endif
        if (m_obmcSLmode < 2)
        {
#if INTRA_OBMC
          xSubBlockMotionCompensation(subPu, cTmp1, doLuma, doChroma, lut);
#else
         xSubBlockMotionCompensation(subPu, cTmp1, doLuma, doChroma);
#endif
        }
        if (m_obmcSLmode != 1)
        {
        for (int compID = (doLuma ? 0 : 1); compID < (doChroma ? 3 : 1); compID++)
        {
#if INTRA_OBMC
          xSubblockOBMC(ComponentID(compID), subPu, cPred, cTmp1, cTmpBeforeOBMC, iBlkBoundary, lut);
#else
          xSubblockOBMC(ComponentID(compID), subPu, cPred, cTmp1, iBlkBoundary);
#endif
        }
        }
#if INTRA_OBMC
        subPu.cu->predMode = modeBak;
        subPu.cu->imv = imv;
#endif
        iSub += iLength;
      }
#if INTRA_OBMC
      else if (iState == 1 && m_modeGetCheck[iBlkBoundary])
      {
        int cumLength = 0;
        while (cumLength < iLength)
        {
          cumLength++;
          int currLength = 1;
          while ((m_modeBuf[iBlkBoundary][iSub] == m_modeBuf[iBlkBoundary][iSub + currLength])
            && (cumLength < iLength) && (currLength < (MAX_INTRA_SIZE / uiMinCUW)))
          {
            currLength++;
            cumLength++;
          }

          const bool intraOBMCCond = (((iBlkBoundary == 0) && ((m_modeBuf[iBlkBoundary][iSub] >= DIA_IDX) && (m_modeBuf[iBlkBoundary][iSub] <= VDIA_IDX))) || ((iBlkBoundary == 1) && (m_modeBuf[iBlkBoundary][iSub] > DC_IDX) && (m_modeBuf[iBlkBoundary][iSub] <= DIA_IDX)));
          if (!intraOBMCCond)
          {
            iSub += currLength;
            continue;
          }

          if (iBlkBoundary == 0)
          {
            subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(orgPuArea.lumaPos().offset(iSub * uiMinCUW, 0), Size{ currLength*uiMinCUW, uiMinCUW })));
          }
          else
          {
            subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(orgPuArea.lumaPos().offset(0, iSub * uiMinCUW), Size{ uiMinCUW, currLength*uiMinCUW })));
          }

          const UnitArea predArea = UnitAreaRelative(orgPuArea, subPu);
          PelUnitBuf     cPredForBlend = pcYuvPred.subBuf(predArea);
          PelUnitBuf cTmp = (iBlkBoundary == 0) ? pcYuvTmpIntraPredT0.subBuf(predArea) : pcYuvTmpIntraPredL0.subBuf(predArea);
#if INTRA_OBMC
          if ( (!m_obmcLoadIntraPred && (pu.cu->slice->getSliceType() == I_SLICE || isInterBlk) ) || (pu.cu->slice->getSliceType() != I_SLICE && !isInterBlk) )
#else
          if (m_obmcSLmode < 2 && ((!m_obmcLoadIntraPred && pu.cu->slice->getSliceType() == I_SLICE) || pu.cu->slice->getSliceType() != I_SLICE))
#endif
          {
            subBlockIntraForOBMC(subPu, iSub, (iBlkBoundary == 0), cTmp,
#if INTRA_OBMC
              isInterBlk ? true : doLuma,
              isInterBlk ? true : doChroma
#else
              doLuma, doChroma
#endif
            );
          }
          if (m_obmcSLmode != 1)
          {
            for (int compID = (doLuma ? 0 : 1); compID < (doChroma ? 3 : 1); compID++)
            {
              PelUnitBuf cTmpBeforeOBMC = beforeOBMC.subBuf(predArea);
              xSubblockOBMC(ComponentID(compID), subPu, cPredForBlend, cTmp, cTmpBeforeOBMC, iBlkBoundary, nullptr, false, true);
            }
          }
          iSub += currLength;
        }
      }
#endif
      else if (iState == 1 || iState == 3)   // consecutive intra neighbors or   skip OBMC based on MV similarity
      {
        iSub += iLength;
      }
      else                    // unavailable neighbors
      {
        iSub += uiLengthInBlock;
        break;
      }
    }
    CHECK(iSub != uiLengthInBlock, "not all sub-blocks are merged");
  }
#if INTRA_OBMC
#if INTRA_OBMC
  if (!m_obmcLoadIntraPred && (pu.cu->slice->getSliceType() == I_SLICE || isInterBlk))
#else
  if (!m_obmcLoadIntraPred && pu.cu->slice->getSliceType() == I_SLICE)
#endif
  {
    m_obmcLoadIntraPred = true;
  }
#endif
  if (!bSubMotion
    || (m_obmcSLmode == 1)
#if INTER_LIC
    || licFlag
#endif
#if INTRA_OBMC && JVET_AC0112_IBC_LIC
    || ibcLicFlag
#endif
    )
  {
    pu.cu->bcwIdx = bcwIdx;
#if INTER_LIC && (INTRA_OBMC && JVET_AC0112_IBC_LIC)
    pu.cu->licFlag = licFlag;
    pu.cu->ibcLicFlag = ibcLicFlag;
    setLicParam(licFlag || ibcLicFlag, pu.refIdx[0], pu.refIdx[1], doLuma, doChroma, licScale, licOffset, pu.cu->licScale, pu.cu->licOffset);
#elif INTER_LIC
    pu.cu->licFlag = licFlag;
    setLicParam(licFlag, pu.refIdx[0], pu.refIdx[1], doLuma, doChroma, licScale, licOffset, pu.cu->licScale, pu.cu->licOffset);
#else
    pu.cu->ibcLicFlag = ibcLicFlag;
    setLicParam(ibcLicFlag, pu.refIdx[0], pu.refIdx[1], doLuma, doChroma, licScale, licOffset, pu.cu->licScale, pu.cu->licOffset);
#endif
#if JVET_AG0276_NLIC
    pu.cu->altLMFlag = altLMFlag;
    pu.cu->altLMParaUnit = altLMParaUnit;
#endif
#if INTRA_OBMC
    pu.cu->predMode = predMode;
#if INTRA_TMP
    pu.cu->tmpFlag = tmpFlag;
#endif
#endif
    pu.cu->affine = affine;
    pu.cu->geoFlag = geo;
    m_geoOBMC = false;
    return;
  }
#if AFFINE_MC_ENHANCEMENT
  if (affine == true && orgPuMrgType == MergeType::DEFAULT_N
#if SPEEDUP_PIXEL_AFFINE_MC
      && orgAffMmvdFlag == false
#endif
      )
  {
    doChroma = false;
  }
#endif
  subPu.cu->bcwIdx = bcwIdx;
#if INTER_LIC && (INTRA_OBMC && JVET_AC0112_IBC_LIC)
  subPu.cu->licFlag = licFlag;
  subPu.cu->ibcLicFlag = ibcLicFlag;
  setLicParam(licFlag || ibcLicFlag, pu.refIdx[0], pu.refIdx[1], doLuma, doChroma, licScale, licOffset, pu.cu->licScale, pu.cu->licOffset);
#elif INTER_LIC
  subPu.cu->licFlag = licFlag;
  setLicParam(licFlag, pu.refIdx[0], pu.refIdx[1], doLuma, doChroma, licScale, licOffset, pu.cu->licScale, pu.cu->licOffset);
#else
  subPu.cu->ibcLicFlag = ibcLicFlag;
  setLicParam(ibcLicFlag, pu.refIdx[0], pu.refIdx[1], doLuma, doChroma, licScale, licOffset, pu.cu->licScale, pu.cu->licOffset);
#endif
#if JVET_AG0276_NLIC
  subPu.cu->altLMFlag = altLMFlag;
  subPu.cu->altLMParaUnit = altLMParaUnit;
#endif
  PelUnitBuf pcYuvTmpPred = m_tmpSubObmcBuf;

  PelUnitBuf cTmp1 = pcYuvTmpPred.subBuf(UnitArea(pu.chromaFormat, Area(0, 0, uiMinCUW, uiMinCUW)));
  PelUnitBuf cTmp2 = pcYuvTmpPred.subBuf(UnitArea(pu.chromaFormat, Area(4, 0, uiMinCUW, uiMinCUW)));
  PelUnitBuf cTmp3 = pcYuvTmpPred.subBuf(UnitArea(pu.chromaFormat, Area(8, 0, uiMinCUW, uiMinCUW)));
  PelUnitBuf cTmp4 = pcYuvTmpPred.subBuf(UnitArea(pu.chromaFormat, Area(12, 0, uiMinCUW, uiMinCUW)));
  PelUnitBuf zero  = pcYuvTmpPred.subBuf(UnitArea(pu.chromaFormat, Area(16, 0, uiMinCUW, uiMinCUW)));

  for (int iSubX = 0; iSubX < uiWidthInBlock; iSubX += 1)
  {
    for (int iSubY = 0; iSubY < uiHeightInBlock; iSubY += 1)
    {
      bool bCURBoundary = (iSubX == uiWidthInBlock - 1);
      bool bCUBBoundary = (iSubY == uiHeightInBlock - 1);

      const int posX = iSubX * uiMinCUW;
      const int posY = iSubY * uiMinCUW;
      Position posSubBlock = pu.lumaPos().offset(posX, posY);
      MotionInfo currMi = pu.getMotionInfo(posSubBlock);

      subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(orgPuArea.lumaPos().offset(posX, posY), Size{ uiMinCUW, uiMinCUW })));


#if OBMC_MI_BASED_BEST_NBR
      int        mvdSum[4];
      MotionInfo NeighMi[4];
#endif

      const UnitArea predArea = UnitAreaRelative(orgPuArea, subPu);
      PelUnitBuf     cPred = pcYuvPred.subBuf(predArea);

      bool isAboveAvail = false, isLeftAvail = false, isBelowAvail = false, isRightAvail = false;

      // above
      if (iSubY)
      {
#if OBMC_MI_BASED_BEST_NBR
        isAboveAvail = PU::getNeighborMotion(pu, currMi, NeighMi[0], posSubBlock.offset(0, -1));
#else
        isAboveAvail = PU::getNeighborMotion(pu, currMi, neighMi, posSubBlock.offset(0, -1));
#endif

#if OBMC_MVD_BASED_SPEED_UP
        if (isAboveAvail)
        {
#if OBMC_MI_BASED_BEST_NBR
        PU::nbrDisableOnThr(currMi, NeighMi[0], isAboveAvail, minThr, mvdSum[0]);
#else
        PU::nbrDisableOnThr(currMi, neighMi, isAboveAvail, minThr);
#endif
        }
#endif

#if !OBMC_MI_BASED_BEST_NBR
        if (isAboveAvail)
        {
        subPu = neighMi;
        xSubBlockMotionCompensation(subPu, cTmp1, doLuma, doChroma);
        }
#endif
      }

      // left
      if (iSubX)
      {

#if OBMC_MI_BASED_BEST_NBR
        isLeftAvail = PU::getNeighborMotion(pu, currMi, NeighMi[1], posSubBlock.offset(-1, 0));
#else
        isLeftAvail = PU::getNeighborMotion(pu, currMi, neighMi, posSubBlock.offset(-1, 0));
#endif


#if OBMC_MVD_BASED_SPEED_UP
        if (isLeftAvail)
        {
#if OBMC_MI_BASED_BEST_NBR
        PU::nbrDisableOnThr(currMi, NeighMi[1], isLeftAvail, minThr, mvdSum[1]);
#else
        PU::nbrDisableOnThr(currMi, neighMi, isLeftAvail, minThr);
#endif
        }
#endif

#if !OBMC_MI_BASED_BEST_NBR
        if (isLeftAvail)
        {
        subPu = neighMi;
        xSubBlockMotionCompensation(subPu, cTmp2, doLuma, doChroma);
        }
#endif
      }

      // below
      if (!bCUBBoundary)
      {
#if OBMC_MI_BASED_BEST_NBR
        isBelowAvail = PU::getNeighborMotion(pu, currMi, NeighMi[2], posSubBlock.offset(0, uiMinCUW));
#else
        isBelowAvail = PU::getNeighborMotion(pu, currMi, neighMi, posSubBlock.offset(0, uiMinCUW));
#endif

#if OBMC_MVD_BASED_SPEED_UP
        if (isBelowAvail)
        {
#if OBMC_MI_BASED_BEST_NBR
        PU::nbrDisableOnThr(currMi, NeighMi[2], isBelowAvail, minThr, mvdSum[2]);
#else
        PU::nbrDisableOnThr(currMi, neighMi, isBelowAvail, minThr);
#endif
        }
#endif

#if !OBMC_MI_BASED_BEST_NBR
        if (isBelowAvail)
        {
        subPu = neighMi;
        xSubBlockMotionCompensation(subPu, cTmp3, doLuma, doChroma);
        }
#endif
      }

      // right
      if (!bCURBoundary)
      {

#if OBMC_MI_BASED_BEST_NBR
        isRightAvail = PU::getNeighborMotion(pu, currMi, NeighMi[3], posSubBlock.offset(uiMinCUW, 0));
#else
        isRightAvail = PU::getNeighborMotion(pu, currMi, neighMi, posSubBlock.offset(uiMinCUW, 0));
#endif

#if OBMC_MVD_BASED_SPEED_UP
        if (isRightAvail)
        {
#if OBMC_MI_BASED_BEST_NBR
        PU::nbrDisableOnThr(currMi, NeighMi[3], isRightAvail, minThr, mvdSum[3]);
#else
        PU::nbrDisableOnThr(currMi, neighMi, isRightAvail, minThr);
#endif
        }
#endif

#if !OBMC_MI_BASED_BEST_NBR
        if (isRightAvail)
        {
        subPu = neighMi;
        xSubBlockMotionCompensation(subPu, cTmp4, doLuma, doChroma);
        }
#endif
      }

#if OBMC_MI_BASED_BEST_NBR
      {
        std::vector<bool> nbrAvail       = { isAboveAvail, isLeftAvail, isBelowAvail, isRightAvail };
        std::vector<bool> nbrAvailPruned = { false, false, false, false };

        PU::getPrunedNbrList(currMi, NeighMi, mvdSum, nbrAvail, nbrAvailPruned);

        isAboveAvail = false;
        isLeftAvail  = false;
        isBelowAvail = false;
        isRightAvail = false;

        if (nbrAvailPruned[0])
        {
          isAboveAvail = true;
          subPu        = NeighMi[0];
          xSubBlockMotionCompensation(subPu, cTmp1, doLuma, doChroma);
        }

        if (nbrAvailPruned[1])
        {
          isLeftAvail = true;
          subPu       = NeighMi[1];
          xSubBlockMotionCompensation(subPu, cTmp2, doLuma, doChroma);
        }

        if (nbrAvailPruned[2])
        {
          isBelowAvail = true;
          subPu        = NeighMi[2];
          xSubBlockMotionCompensation(subPu, cTmp3, doLuma, doChroma);
        }

        if (nbrAvailPruned[3])
        {
          isRightAvail = true;
          subPu        = NeighMi[3];
          xSubBlockMotionCompensation(subPu, cTmp4, doLuma, doChroma);
        }
      }
#endif

      if( isAboveAvail || isLeftAvail || isBelowAvail || isRightAvail )
      {
        for (int compID = (doLuma ? 0 : 1); compID < (doChroma ? 3 : 1); compID++)
        {
          xSubblockOBMCBlending( ComponentID( compID ), subPu, cPred, isAboveAvail ? cTmp1: zero, isLeftAvail ? cTmp2: zero, isBelowAvail ? cTmp3: zero, isRightAvail ? cTmp4: zero, isAboveAvail, isLeftAvail, isBelowAvail, isRightAvail, true );
        }
      }
    }
  }
  pu.cu->bcwIdx = bcwIdx;
#if INTER_LIC && (INTRA_OBMC && JVET_AC0112_IBC_LIC)
  pu.cu->licFlag = licFlag;
  pu.cu->ibcLicFlag = ibcLicFlag;
  setLicParam(licFlag || ibcLicFlag, pu.refIdx[0], pu.refIdx[1], doLuma, doChroma, licScale, licOffset, pu.cu->licScale, pu.cu->licOffset);
#elif INTER_LIC
  pu.cu->licFlag = licFlag;
  setLicParam(licFlag, pu.refIdx[0], pu.refIdx[1], doLuma, doChroma, licScale, licOffset, pu.cu->licScale, pu.cu->licOffset);
#else
  pu.cu->ibcLicFlag = ibcLicFlag;
  setLicParam(ibcLicFlag, pu.refIdx[0], pu.refIdx[1], doLuma, doChroma, licScale, licOffset, pu.cu->licScale, pu.cu->licOffset);
#endif
#if JVET_AG0276_NLIC
  pu.cu->altLMFlag = altLMFlag;
  pu.cu->altLMParaUnit = altLMParaUnit;
#endif
#if INTRA_OBMC
  pu.cu->predMode = predMode;
#if INTRA_TMP
  pu.cu->tmpFlag = tmpFlag;
#endif
#endif
  pu.cu->affine = affine;
  pu.cu->geoFlag = geo;
  m_geoOBMC = false;
  return;
}

// Function for (weighted) averaging predictors of current block and predictors generated by applying neighboring motions to current block.
#if INTRA_OBMC
void InterPrediction::xSubblockOBMC(const ComponentID eComp, PredictionUnit &pu, PelUnitBuf &pcYuvPredDst, PelUnitBuf &pcYuvPredSrc, PelUnitBuf &pcYuvBefore, int iDir, std::vector<Pel>* lmcsLut, bool bSubMotion, bool isIntra)
#else
void InterPrediction::xSubblockOBMC(const ComponentID eComp, PredictionUnit &pu, PelUnitBuf &pcYuvPredDst, PelUnitBuf &pcYuvPredSrc, int iDir, bool bSubMotion)
#endif
{
  int iWidth = pu.blocks[eComp].width;
  int iHeight = pu.blocks[eComp].height;

  if (iWidth == 0 || iHeight == 0)
  {
    return;
  }

  Pel* pOrgDst = pcYuvPredDst.bufs[eComp].buf;
  Pel* pOrgSrc = pcYuvPredSrc.bufs[eComp].buf;
  const ptrdiff_t strideDst = pcYuvPredDst.bufs[eComp].stride;
  const ptrdiff_t strideSrc = pcYuvPredSrc.bufs[eComp].stride;

#if !OBMC_MVD_BASED_SPEED_UP
#if ENABLE_OBMC
#if INTRA_OBMC
  Pel*     pBefore = pcYuvBefore.bufs[eComp].buf;
  const ptrdiff_t strideBefore = pcYuvBefore.bufs[eComp].stride;
  if (!isIntra && skipObmcConditionByPixel(pu, eComp, iWidth, iHeight, pOrgSrc, strideSrc, pBefore, strideBefore, pu.cs->sps->getBitDepth(toChannelType(eComp)), lmcsLut)
#else
  if (skipObmcConditionByPixel(pu, eComp, iWidth, iHeight, pOrgSrc, strideSrc, pOrgDst, strideDst, pu.cs->sps->getBitDepth(toChannelType(eComp)))
#endif
    && !m_geoOBMC
    )
  {
    return;
  }
#endif
#endif
  weightObmcBoundary(pOrgDst, pOrgSrc, strideDst, strideSrc, iWidth, iHeight, iDir, eComp, -1, bSubMotion);
}

bool InterPrediction::isSCC(const PredictionUnit  &pu)
{
#if INTRA_OBMC
  if (pu.cs->sps->getPLTMode() || pu.cs->sps->getBDPCMEnabledFlag())
#else
  if (pu.cs->sps->getIBCFlag() || pu.cs->sps->getPLTMode() || pu.cs->sps->getBDPCMEnabledFlag())
#endif
  {
    const uint32_t uiMinCUW = pu.cs->pcv->minCUWidth;
    for (int iBlkBoundary = 0; iBlkBoundary < 2; iBlkBoundary++)   // 0 - top; 1 - left
    {
      unsigned int uiLengthInBlock = ((iBlkBoundary == 0) ? pu.lwidth() / uiMinCUW : pu.lheight() / uiMinCUW);
      for (unsigned int iSub = 0; iSub < uiLengthInBlock; iSub++)
      {
        Position        curOffset = (iBlkBoundary == 0) ? Position(iSub * uiMinCUW, 0) : Position(0, iSub * uiMinCUW);
        const Position  posCur(pu.lumaPos().offset(curOffset));
        Position        posNeigh = Position(0, 0);
        if (iBlkBoundary == 0)   // top
        {
          posNeigh = posCur.offset(0, -1);
        }
        else   // left
        {
          posNeigh = posCur.offset(-1, 0);
        }
        const unsigned pLevel              = pu.cs->sps->getLog2ParallelMergeLevelMinus2() + 2;
        const PredictionUnit *puNeigh = pu.cs->getPURestricted(posNeigh, pu, ChannelType::LUMA );
        if (!puNeigh || !PU::isDiffMER(pu.lumaPos(), posNeigh, pLevel))
        {
          break;
        }

        MotionInfo miNeigh = puNeigh->getMotionInfo(posNeigh);

        if (miNeigh.isSCC || miNeigh.isRefSCC || miNeigh.isRefRefSCC)
        {
          return true;
        }
      }
    }
    // Non-adjacent candidates
    const unsigned pLevel              = pu.cs->sps->getLog2ParallelMergeLevelMinus2() + 2;
    int            offsetX             = 0;
    int            offsetY             = 0;
    const int      candidateNum[4]     = { 3, 5, 5, 5 };
    const int      idxMap[4][5]        = { { 0, 1, 4 }, { 0, 1, 2, 3, 4 }, { 0, 1, 2, 3, 4 }, { 0, 1, 2, 3, 4 } };

    for (int idxDistance = 0; idxDistance < NADISTANCE_LEVEL; idxDistance++)
    {
      const int iNonAdjDistanceHor = pu.Y().width * (idxDistance + 1);
      const int iNonAdjDistanceVer = pu.Y().height * (idxDistance + 1);

      for (int naspIdx = 0; naspIdx < candidateNum[idxDistance]; naspIdx++)
      {
        switch (idxMap[idxDistance][naspIdx])
        {
        case 0:
          offsetX = -iNonAdjDistanceHor - 1;
          offsetY = pu.Y().height + iNonAdjDistanceVer - 1;
          break;
        case 1:
          offsetX = pu.Y().width + iNonAdjDistanceHor - 1;
          offsetY = -iNonAdjDistanceVer - 1;
          break;
        case 2:
          offsetX = pu.Y().width >> 1;
          offsetY = -iNonAdjDistanceVer - 1;
          break;
        case 3:
          offsetX = -iNonAdjDistanceHor - 1;
          offsetY = pu.Y().height >> 1;
          break;
        case 4:
          offsetX = -iNonAdjDistanceHor - 1;
          offsetY = -iNonAdjDistanceVer - 1;
          break;
        default:
          CHECK(true, "Unknown index for non-adjacent AMVP candidate");
          break;
        }

        Position              posNonAdjacent = pu.Y().topLeft().offset(offsetX, offsetY);
        const PredictionUnit *puNonAdjacent  = pu.cs->getPURestricted(posNonAdjacent, pu, ChannelType::LUMA);
        bool isAvailableNonAdjacent          = puNonAdjacent && PU::isDiffMER(pu.lumaPos(), posNonAdjacent, pLevel);

        if (isAvailableNonAdjacent)
        {
          MotionInfo miNonAdjacent = puNonAdjacent->getMotionInfo(posNonAdjacent);
          if (miNonAdjacent.isSCC || miNonAdjacent.isRefSCC)
          {
            return true;
          }
        }
      }
    }
  }
  return false;
}
// dst is the prediction of the current block
#if INTRA_OBMC
bool InterPrediction::skipObmcConditionByPixel(PredictionUnit& pu, ComponentID comp, int width, int height, const Pel* src, ptrdiff_t strideSrc, const Pel* dst, ptrdiff_t strideDst, int bitDepth, std::vector<Pel>* lmcsLut)
#else
bool InterPrediction::skipObmcConditionByPixel(PredictionUnit& pu, ComponentID comp, int width, int height, const Pel* src, ptrdiff_t strideSrc, const Pel* dst, ptrdiff_t strideDst, int bitDepth)
#endif
{
  const SPS &sps = *pu.cs->sps;
  const int baseThreshold = 96;
  const int threshold = baseThreshold << (bitDepth - 8);

  const UnitArea unitArea(pu.chromaFormat, Area(Position(0, 0), pu.Y()));
  PelUnitBuf refFromNeighbor = m_obmcPelStorage.getBuf(unitArea);

  // reference based checking
  for (int refList = 0; refList < 2; refList++)
  {
    if (pu.interDir & (refList + 1))
    {
      Mv mv = pu.mv[refList];
      clipMv(mv, pu.lumaPos(), pu.lumaSize(), sps, *pu.cs->pps);
      mv.roundToPrecision(MvPrecision::INTERNAL, MvPrecision::ONE);
#if INTRA_OBMC
      if (CU::isIBC(*pu.cu))
      {
        const int picWidth = pu.cs->slice->getPPS()->getPicWidthInLumaSamples();
        const int picHeight = pu.cs->slice->getPPS()->getPicHeightInLumaSamples();
        const uint32_t ctuSize = pu.cs->slice->getSPS()->getMaxCUWidth();
        int xPred = mv.getHor() >> MV_FRACTIONAL_BITS_INTERNAL;
        int yPred = mv.getVer() >> MV_FRACTIONAL_BITS_INTERNAL;
        if (!PU::isValidBv(pu, pu.Y().x, pu.Y().y, pu.Y().width, pu.Y().height, picWidth, picHeight, xPred, yPred, ctuSize))
        {
          return false;
        }
      }
      const Picture *refPic = pu.refIdx[refList] == IBC_REF_IDX ? pu.cu->slice->getPic() : pu.cs->slice->getRefPic(RefPicList(refList), pu.refIdx[refList])->unscaledPic;
      xPredInterBlk(comp, pu, refPic, mv, refFromNeighbor, false, pu.cs->slice->clpRng(comp), false, pu.refIdx[refList] == IBC_REF_IDX ? true : false, pu.cs->slice->getScalingRatio(RefPicList(refList), pu.refIdx[refList]), false, nullptr, 0, nullptr);
#if !OBMC_BLOCK_DIFF_CODE_OPT
      if (isLuma(comp) && lmcsLut)
      {
        refFromNeighbor.Y().rspSignal(*lmcsLut);
      }
#endif
#else
      const Picture *refPic = pu.cs->slice->getRefPic(RefPicList(refList), pu.refIdx[refList])->unscaledPic;
      xPredInterBlk(comp, pu, refPic, mv, refFromNeighbor, false, pu.cs->slice->clpRng(comp), false, false, pu.cs->slice->getScalingRatio(RefPicList(refList), pu.refIdx[refList]), false, nullptr, 0, nullptr);
#endif
#if OBMC_BLOCK_DIFF_CODE_OPT
      ptrdiff_t strideRef =  refFromNeighbor.bufs[comp].stride;
      const Pel* ref = refFromNeighbor.bufs[comp].buf;
      const Pel* pred = dst;
      if (isLuma(comp) && lmcsLut)
      {
        std::vector<Pel> pLUT = *lmcsLut;
        for (int h = 0; h < height; h++)
        {
          const Pel* row0 = pred;
          const Pel* row1 = ref;
          int x = 0;
          for (; x < width; x++)
          {
            if (std::abs(row0[x] - pLUT[row1[x]]) >= threshold)
            {
              return true;
            }
          }
          pred += strideDst;
          ref += strideRef;
        }
      }
      else
      {
        if (m_if.m_pixelDiffObmcCond(pred, ref, strideDst, strideRef, width, height, threshold))
        {
          return true;
        }
      }
#else
      const ptrdiff_t strideRef = refFromNeighbor.bufs[comp].stride;
      const Pel* ref =  refFromNeighbor.bufs[comp].buf;
      const Pel* pred = dst;
      for (int h = 0; h < height; h++)
      {
        for (int w = 0; w < width; w++)
        {
          if (std::abs(pred[w] - ref[w]) >= threshold)
          {
            return true;
          }
        }
        pred += strideDst;
        ref += strideRef;
      }
#endif
    }
  }
  return false;
}

#if INTRA_OBMC
void InterPrediction::subBlockIntraForOBMC(PredictionUnit &subPu, const int iSub, const bool isAbove, PelUnitBuf &cTmp, bool doLuma, bool doChroma)
{
  const uint32_t uiMinCUW = subPu.cs->pcv->minCUWidth;
  const int scaleX = getComponentScaleX((ComponentID)COMPONENT_Cb, subPu.chromaFormat);
  const int scaleY = getComponentScaleX((ComponentID)COMPONENT_Cb, subPu.chromaFormat);

  const uint32_t origIntraDir[2] = { subPu.intraDir[ChannelType::LUMA], subPu.intraDir[ChannelType::CHROMA] };
  subPu.intraDir[ChannelType::LUMA] = m_modeBuf[isAbove ? 0 : 1][iSub];
  subPu.intraDir[ChannelType::CHROMA] = m_modeBuf[isAbove ? 0 : 1][iSub];

  m_pcIntraPred->m_intraOBMCNeighState = (iSub == 0) ? INTRA_OBMC_BOTH_NEIGH_AVAIL : (isAbove ? INTRA_OBMC_ONLY_ABOVE_AVAIL : INTRA_OBMC_ONLY_LEFT_AVAIL);

  bool prepareRef = false;
  prepareRef |= (isAbove && subPu.Y().topLeft().x != 0 && subPu.intraDir[ChannelType::LUMA] < VER_IDX);
  prepareRef |= (!isAbove && subPu.Y().topLeft().y != 0 && subPu.intraDir[ChannelType::LUMA] > HOR_IDX);
  prepareRef &= m_pcIntraPred->m_intraOBMCNeighState != INTRA_OBMC_BOTH_NEIGH_AVAIL;
  m_pcIntraPred->m_refSampleForOBMC = prepareRef;

  CodingUnit *origCu = subPu.cu;
  CodingUnit tempCu = *subPu.cu;
  tempCu.firstPU = &subPu;
  subPu.cu = &tempCu;
  subPu.cu->UnitArea::operator=(UnitArea(subPu));

  for (uint32_t c = doLuma ? 0 : 1; c < ((doChroma && subPu.Cb().valid()) ? MAX_NUM_COMPONENT : 1); c++)
  {
    const uint32_t uiScaledMinCUW = c == 0 ? uiMinCUW : (isAbove ? (uiMinCUW >> scaleX) : (uiMinCUW >> scaleY));

    if (iSub != 0)
    {
      m_pcIntraPred->initIntraPatternChTypeOBMC(tempCu, subPu.blocks[c]);
    }
    else
    {
      m_pcIntraPred->initIntraPatternChType(tempCu, subPu.blocks[c]);
    }
    const int sizeSide = (isAbove ? subPu.blocks[c].height : subPu.blocks[c].width) + 2;

    if (prepareRef)
    {
      memset(m_pcIntraPred->m_refSampleForOBMCBuf, -1, sizeof(Pel) * (MAX_INTRA_SIZE + 3));
      memset(m_pcIntraPred->m_refSampleForOBMCBufFiltered, -1, sizeof(Pel) * (MAX_INTRA_SIZE + 3));
      const PelBuf pRecoBuf = subPu.cu->cs->picture->getRecoBuf().bufs[c];
      for (int i = 0; i <= sizeSide; i++)
      {
        const int currPos_ = isAbove ? (subPu.blocks[c].topLeft().x - 1 - i) : (subPu.blocks[c].topLeft().y - 1 - i);
        const Position currPos = isAbove ? Position(currPos_, subPu.blocks[c].topLeft().y - 1) : Position(subPu.blocks[c].topLeft().x - 1, currPos_);

        if ((currPos_ + 1) % uiScaledMinCUW == 0)
        {
          bool valid = subPu.cs->isDecomp(currPos, (c == 0) ? ChannelType::LUMA : ChannelType::CHROMA);
          if (valid)
          {
            valid = (subPu.cs->getCURestricted(currPos, *subPu.cu, (c == 0) ? ChannelType::LUMA : ChannelType::CHROMA) != NULL);
          }
          if (!valid)
          {
            for (int j = i; j <= sizeSide; j++)
            {
              m_pcIntraPred->m_refSampleForOBMCBuf[j] = m_pcIntraPred->m_refSampleForOBMCBuf[i - 1];
            }
            break;
          }
        }

        m_pcIntraPred->m_refSampleForOBMCBuf[i] = pRecoBuf.at(currPos);
      }

      if (m_pcIntraPred->getIpaParam()->refFilterFlag)
      {
        m_pcIntraPred->m_refSampleForOBMCBufFiltered[0] = m_pcIntraPred->m_refSampleForOBMCBuf[0];
        m_pcIntraPred->m_refSampleForOBMCBufFiltered[sizeSide] = m_pcIntraPred->m_refSampleForOBMCBuf[sizeSide];
        for (int i = 1; i < sizeSide; i++)
        {
          m_pcIntraPred->m_refSampleForOBMCBufFiltered[i] = (m_pcIntraPred->m_refSampleForOBMCBuf[i - 1] + 2 * m_pcIntraPred->m_refSampleForOBMCBuf[i] + m_pcIntraPred->m_refSampleForOBMCBuf[i + 1] + 2) >> 2;
        }
      }
      else
      {
        for (int i = 0; i <= sizeSide; i++)
        {
          m_pcIntraPred->m_refSampleForOBMCBufFiltered[i] = m_pcIntraPred->m_refSampleForOBMCBuf[i];
        }
      }
    }

    m_pcIntraPred->predIntraAng(ComponentID(c), cTmp.bufs[c], subPu
#if JVET_AK0118_BF_FOR_INTRA_PRED
      , true
#endif
#if PDP
      , false
#endif
    );

    if (c == 0 && !CU::isIBC(*subPu.cu))
    {
      if (subPu.cs->picHeader->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())
      {
        cTmp.bufs[c].rspSignal(m_pcReshape->getInvLUT());
      }
    }
  }

  m_pcIntraPred->m_refSampleForOBMC = false;

  subPu.cu = origCu;
  m_pcIntraPred->m_intraOBMCNeighState = INTRA_OBMC_BOTH_NEIGH_AVAIL;

  subPu.intraDir[ChannelType::LUMA] = origIntraDir[0];
  subPu.intraDir[ChannelType::CHROMA] = origIntraDir[1];
}
#endif
void InterPrediction::xSubblockOBMCBlending(const ComponentID eComp, PredictionUnit &pu, PelUnitBuf &pcYuvPredDst, PelUnitBuf &pcYuvPredSrc1, PelUnitBuf &pcYuvPredSrc2, PelUnitBuf &pcYuvPredSrc3, PelUnitBuf &pcYuvPredSrc4, bool isAboveAvail, bool isLeftAvail, bool isBelowAvail, bool isRightAvail, bool bSubMotion)
{
  int iWidth = pu.blocks[eComp].width;
  int iHeight = pu.blocks[eComp].height;

  if (iWidth == 0 || iHeight == 0)
  {
    return;
  }

  Pel* pOrgDst = pcYuvPredDst.bufs[eComp].buf;
  Pel* pOrgSrc1 = pcYuvPredSrc1.bufs[eComp].buf;
  Pel* pOrgSrc2 = pcYuvPredSrc2.bufs[eComp].buf;
  Pel* pOrgSrc3 = pcYuvPredSrc3.bufs[eComp].buf;
  Pel* pOrgSrc4 = pcYuvPredSrc4.bufs[eComp].buf;

  const ptrdiff_t strideDst = pcYuvPredDst.bufs[eComp].stride;
  const ptrdiff_t strideSrc = pcYuvPredSrc1.bufs[eComp].stride;
  weightObmcInnerBoundary(eComp, pOrgDst, pOrgSrc1, pOrgSrc2, pOrgSrc3, pOrgSrc4, strideDst, strideSrc, iWidth, iHeight, isAboveAvail, isLeftAvail, isBelowAvail, isRightAvail);
}
#if INTRA_OBMC
void InterPrediction::xSubBlockMotionCompensation(PredictionUnit &pu, PelUnitBuf &pcYuvPred, bool bLuma, bool bChroma, std::vector<Pel>* lmcsLut)
#else
void InterPrediction::xSubBlockMotionCompensation(PredictionUnit &pu, PelUnitBuf &pcYuvPred, bool bLuma, bool bChroma)
#endif
{
#if INTRA_OBMC
  if ((CU::isIBC(*pu.cu) && pu.interDir == 1) || xCheckIdenticalMotion(pu))
#else
  if (xCheckIdenticalMotion(pu))
#endif
  {
    xPredInterUni(pu, REF_PIC_LIST_0, pcYuvPred, false, false, bLuma, bChroma);
#if JVET_AG0276_NLIC
    if (pu.cu->altLMFlag)
    {
      for (int comp = 0; comp < MAX_NUM_COMPONENT; comp++)
      {
        ComponentID compID = (ComponentID)comp;
        if (compID == COMPONENT_Y && !bLuma)
        {
          continue;
        }
        if (compID != COMPONENT_Y && !bChroma)
        {
          continue;
        }
        int scale = pu.cu->altLMParaUnit.scale[comp];
        int shift = 5;
        int offset = pu.cu->altLMParaUnit.offset[comp];
        pcYuvPred.bufs[comp].linearTransform(scale, shift, offset, true, pu.cu->slice->clpRng(compID));
      }
    }
#endif
  }
  else
  {
    xPredInterBi(pu, pcYuvPred, bLuma, bChroma, nullptr, false);
  }
#if INTRA_OBMC
  if (lmcsLut)
  {
    pcYuvPred.Y().rspSignal(*lmcsLut);
  }
#endif
}
#endif
int InterPrediction::rightShiftMSB(int numer, int denom)
{
  return numer >> floorLog2(denom);
}

void InterPrediction::motionCompensationGeo( CodingUnit &cu,
                                             MergeCtx &geoMrgCtx
#if GPM_EXTENSION
                                            , AffineMergeCtx& gpmAffMrgCtx
                                            , Mv(&subMvBuf)[2][MAX_NUM_SUBCU_DMVR]
                                            , Mv(&subBdofBuf)[GEO_MAX_NUM_UNI_CANDS][BDOF_SUBPU_MAX_NUM]
                                            , IntraPrediction* pcIntraPred, std::vector<Pel>* reshapeLUT
#endif
                                           )
{
#if JVET_AJ0107_GPM_SHAPE_ADAPT
  const int     whIdx     = cu.cs->sps->getUseGeoShapeAdapt() ? Clip3(0, GEO_NUM_CU_SHAPES - 1, floorLog2(cu.firstPU->lwidth()) - floorLog2(cu.firstPU->lheight()) + GEO_SQUARE_IDX) : GEO_SQUARE_IDX;
  const uint8_t splitDir = g_gpmSplitDir[whIdx][cu.firstPU->geoSplitDir];
#else
  const uint8_t splitDir = cu.firstPU->geoSplitDir;
#endif

  for( auto &pu : CU::traversePUs( cu ) )
  {
    const UnitArea localUnitArea(cu.cs->area.chromaFormat, Area(0, 0, pu.lwidth(), pu.lheight()));

    PelUnitBuf predBuf = cu.cs->getPredBuf(pu);
    PelUnitBuf tmpGeoBuf[2];

#if ENABLE_OBMC
    cu.isobmcMC = true;
    cu.obmcFlag = true;
    m_obmcSLmode = 1;
    subBlockOBMC(pu);
    cu.isobmcMC = false;
    m_obmcSLmode = 2;
#endif

#if GPM_EXTENSION
    const int numInterCand = cu.cs->sps->getNumGpmInterCand();
    int8_t interPartIdx = -1;

#if DIMD
    int dimdMode = -1;
    if (pu.gpmIntraFlag)
    {
      m_pcIntraPred->deriveDimdMode(cu.cs->picture->getRecoBuf(cu.Y()), cu.Y(), cu);
      dimdMode = cu.dimdInfo.dimdModes[0];
    }
#endif

#if TIMD
    int timdMode = cu.cs->sps->getUseTimd() && pu.gpmIntraFlag ? m_pcIntraPred->deriveTimdMode(cu.cs->picture->getRecoBuf(cu.Y()), cu.Y(), cu) : -1;
#endif
#endif

    for (int i = 0; i < 2; i++)
    {
      tmpGeoBuf[i] = m_geoPartBuf[i].getBuf(localUnitArea);

#if GPM_EXTENSION
      pu.gpmDmvrRefine[i] = false;

      bool isIntra = cu.firstPU->geoMergeIdx[i] >= numInterCand ? true : false;

      if (isIntra)
      {
        interPartIdx = (i + 1) % 2;
        uint8_t mpmList[GEO_MAX_NUM_INTRA_CANDS];

        PU::getGeoIntraMPMs(pu, mpmList, splitDir, g_geoTmShape[i][g_geoParams[splitDir].angleIdx]
#if DIMD
          , dimdMode
#endif
#if TIMD
          , timdMode
#endif
        );
        pu.intraDir[ChannelType::LUMA] = mpmList[cu.firstPU->geoMergeIdx[i] - numInterCand];

        pcIntraPred->initIntraPatternChType(cu, pu.Y());
        pcIntraPred->predIntraAng(COMPONENT_Y, tmpGeoBuf[i].Y(), pu);
        if (isChromaEnabled(pu.chromaFormat))
        {
          pu.intraDir[ChannelType::CHROMA] = pu.intraDir[ChannelType::LUMA];
          pcIntraPred->initIntraPatternChType(cu, pu.Cb());
          pcIntraPred->predIntraAng(COMPONENT_Cb, tmpGeoBuf[i].Cb(), pu);
          pcIntraPred->initIntraPatternChType(cu, pu.Cr());
          pcIntraPred->predIntraAng(COMPONENT_Cr, tmpGeoBuf[i].Cr(), pu);
        }
      }
      else
      {
        if (pu.gpmAffFlag[i])
        {
          gpmAffMrgCtx.setAffMergeInfo(pu, cu.firstPU->geoMergeIdx[i]);
          if (pu.refIdx[0] >= 0)
          {
            PU::setAllAffineMv(pu, pu.mvAffi[0][0], pu.mvAffi[0][1], pu.mvAffi[0][2], REF_PIC_LIST_0);
          }
          if (pu.refIdx[1] >= 0)
          {
            PU::setAllAffineMv(pu, pu.mvAffi[1][0], pu.mvAffi[1][1], pu.mvAffi[1][2], REF_PIC_LIST_1);
          }
        }
        else
        {
          if (pu.geoMMVDFlag[i])
          {
            geoMrgCtx.setGeoMmvdMergeInfo(pu, cu.firstPU->geoMergeIdx[i], cu.firstPU->geoMMVDIdx[i]);
          }
          else
          {
#endif
            geoMrgCtx.setMergeInfo(pu, cu.firstPU->geoMergeIdx[i]);
#if GPM_EXTENSION && MULTI_PASS_DMVR
            if (PU::checkBDMVRCondition(pu))
            {
              pu.bdmvrRefine = true;
              PU::spanPuMv2DmvrBuffer(pu, subMvBuf[0], subMvBuf[1]);
              setBdmvrSubPuMvBuf(subMvBuf[0], subMvBuf[1]);
              pu.gpmDmvrRefine[i] = pu.bdmvrRefine;
            }
#endif
#if GPM_EXTENSION
          }
        }
#endif
#if !GPM_BASE_CHANGE
      PU::spanMotionInfo(pu);
#endif
      // TODO: check 4:0:0 interaction with weighted prediction.
      motionCompensation(pu, tmpGeoBuf[i], REF_PIC_LIST_X, true, isChromaEnabled(pu.chromaFormat), nullptr, false);
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
      if (pu.cu->licFlag)
      {
        if (pu.interDir == 1)
        {
          xSetLicParam(false, -1, true, true, pu.cu->licScale[1], pu.cu->licOffset[1], pu.cu->licScale[1], pu.cu->licOffset[1]);
        }
        else if (pu.interDir == 2)
        {
          xSetLicParam(false, -1, true, true, pu.cu->licScale[0], pu.cu->licOffset[0], pu.cu->licScale[0], pu.cu->licOffset[0]);
        }
      }
#endif
#if GPM_EXTENSION && MULTI_PASS_DMVR
      if (pu.bdmvrRefine)
      {
        ::memcpy(subBdofBuf[i], getBdofSubPuMvOffset(), sizeof(Mv) * BDOF_SUBPU_MAX_NUM);
      }
      pu.bdmvrRefine = false;
#endif
#if ENABLE_OBMC
      PU::spanGeoMotionInfoOnePart(pu
#if GPM_EXTENSION
        , pu.gpmDmvrRefine[i]
        , subBdofBuf[i]
#endif
      );
      cu.isobmcMC = true;
      cu.obmcFlag = true;
#if MULTI_PASS_DMVR && GPM_EXTENSION
      pu.bdmvrRefine = pu.gpmDmvrRefine[i];
#endif
      subBlockOBMC(pu, &tmpGeoBuf[i]);
#if MULTI_PASS_DMVR && GPM_EXTENSION
      pu.bdmvrRefine = false;
#endif
      cu.isobmcMC = false;
#endif
#if GPM_EXTENSION
      pu.cu->affine = false;
#endif
      if (g_mctsDecCheckEnabled && !MCTSHelper::checkMvBufferForMCTSConstraint(pu, true))
      {
        printf("DECODER_GEO_PU: pu motion vector across tile boundaries (%d,%d,%d,%d)\n", pu.lx(), pu.ly(), pu.lwidth(),
               pu.lheight());
      }
#if GPM_EXTENSION
      }
#endif

    }
#if GPM_EXTENSION
    if (pu.gpmIntraFlag)
    {
#if !ENABLE_OBMC
      tmpGeoBuf[interPartIdx].roundToOutputBitdepth(tmpGeoBuf[interPartIdx], cu.slice->clpRngs());
#endif
      if (reshapeLUT)
      {
        tmpGeoBuf[interPartIdx].Y().rspSignal(*reshapeLUT);
      }
    }
#endif

#if GPM_EXTENSION || ENABLE_OBMC
    weightedGeoBlk(pu, splitDir, ChannelType::LUMA, predBuf, tmpGeoBuf[0], tmpGeoBuf[1]
#if ENABLE_OBMC
                  , true
#else
                  , pu.gpmIntraFlag
#endif
#if GPM_EXTENSION
                  , pu.geoBldIdx
#endif
                  );

    if (isChromaEnabled(pu.chromaFormat))
    {
      weightedGeoBlk(pu, splitDir, ChannelType::CHROMA, predBuf, tmpGeoBuf[0], tmpGeoBuf[1]
#if ENABLE_OBMC
                  , true
#else
                  , pu.gpmIntraFlag
#endif
#if GPM_EXTENSION
                  , pu.geoBldIdx
#endif
                    );
    }
#else
    weightedGeoBlk(pu, splitDir, ChannelType::LUMA, predBuf, tmpGeoBuf[0], tmpGeoBuf[1], false
#if GPM_EXTENSION
                  , pu.geoBldIdx
#endif
                  );
    if (isChromaEnabled(pu.chromaFormat))
    {
      weightedGeoBlk(pu, splitDir, ChannelType::CHROMA, predBuf, tmpGeoBuf[0], tmpGeoBuf[1], false
#if GPM_EXTENSION
                   , pu.geoBldIdx
#endif
                    );
    }
#endif

#if ENABLE_OBMC
    pu.cu->obmcFlag = true;
    m_obmcSLmode = 0;
#endif
  }
}

void InterPrediction::weightedGeoBlk(PredictionUnit &pu, const uint8_t splitDir, const ChannelType channel,
                                     PelUnitBuf &predDst, PelUnitBuf &predSrc0, PelUnitBuf &predSrc1
                                     , bool rounded
#if GPM_EXTENSION
                                     , int8_t bldIdx
#endif
                                    )
{
  if (isLuma(channel))
  {
    m_if.weightedGeoBlk( pu, pu.lumaSize().width, pu.lumaSize().height, COMPONENT_Y, splitDir, predDst, predSrc0, predSrc1, rounded
#if GPM_EXTENSION
                       , bldIdx
#endif
                       );
  }
  else
  {
    m_if.weightedGeoBlk( pu, pu.chromaSize().width, pu.chromaSize().height, COMPONENT_Cb, splitDir, predDst, predSrc0, predSrc1, rounded
#if GPM_EXTENSION
                       , bldIdx
#endif
                       );
    m_if.weightedGeoBlk( pu, pu.chromaSize().width, pu.chromaSize().height, COMPONENT_Cr, splitDir, predDst, predSrc0, predSrc1, rounded
#if GPM_EXTENSION
                       , bldIdx
#endif
                       );
  }
}

#if ENABLE_OBMC
void  InterPrediction::weightObmcBoundary(Pel* orgDst, Pel* orgSrc, ptrdiff_t strideDst, ptrdiff_t strideSrc, const int width, const int height, const int dir, const ComponentID comp, const int blendMode, const bool subMotion)
{
  m_if.m_weightObmcBoundary(orgDst, orgSrc, strideDst, strideSrc, width, height, dir, comp, blendMode, subMotion);
}

void InterPrediction::weightObmcInnerBoundary(const ComponentID comp, Pel* pOrgDst, Pel* pOrgSrc1, Pel* pOrgSrc2, Pel* pOrgSrc3, Pel* pOrgSrc4, ptrdiff_t dstStride, ptrdiff_t srcStride, const int width, const int height, bool isAboveAvail, bool isLeftAvail, bool isBelowAvail, bool isRightAvail)
{
  m_if.m_weightObmcInnerBoundary(comp, pOrgDst, pOrgSrc1, pOrgSrc2, pOrgSrc3, pOrgSrc4, dstStride, srcStride, width, height, isAboveAvail, isLeftAvail, isBelowAvail, isRightAvail);
}
#endif

void InterPrediction::xDmvrPrefetch(const PredictionUnit &pu, const bool forLuma)
{
  const int mvShift = MV_FRACTIONAL_BITS_INTERNAL;
  const int start   = forLuma ? 0 : 1;
  const int end     = forLuma ? 1 : MAX_NUM_COMPONENT;

  for (const auto l: { REF_PIC_LIST_0, REF_PIC_LIST_1 })
  {
    const Picture *refPic = pu.cu->slice->getRefPic(l, pu.refIdx[l])->unscaledPic;

    for (int compID = start; compID < end; compID++)
    {
      PelBuf &dstBuf = m_yuvRefBufDmvr[l].bufs[compID];
#if IF_12TAP
      dstBuf.stride = dstBuf.width + DMVR_SPAN - 1 + (pu.cu->imv == IMV_HPEL ? NTAPS_LUMA : NTAPS_LUMA_12TAP);
#else
      dstBuf.stride = dstBuf.width + DMVR_SPAN - 1 + NTAPS_LUMA;
#endif
#if IF_12TAP
      const int filtersize = isLuma((ComponentID)compID) ? (pu.cu->imv == IMV_HPEL ? NTAPS_LUMA : NTAPS_LUMA_12TAP) : NTAPS_CHROMA_6TAP;
#else
      const int filtersize     = isLuma((ComponentID) compID) ? NTAPS_LUMA : NTAPS_CHROMA;
#endif
      const int width          = dstBuf.width + filtersize - 1;
      const int height         = dstBuf.height + filtersize - 1;
      const int mvshiftTempHor = mvShift + getComponentScaleX((ComponentID) compID, pu.chromaFormat);
      const int mvshiftTempVer = mvShift + getComponentScaleY((ComponentID) compID, pu.chromaFormat);
      const int halfFilterSize = (filtersize >> 1) - 1;

      Mv cMv = pu.mv[l] - Mv(halfFilterSize << mvshiftTempHor, halfFilterSize << mvshiftTempVer);

      bool wrapRef = false;
      if (refPic->isWrapAroundEnabled(pu.cs->sps, pu.cs->pps))
      {
        wrapRef = wrapClipMv(cMv, pu.blocks[0].pos(), pu.blocks[0].size(), pu.cs->sps, pu.cs->pps);
      }
      else
      {
        clipMv(cMv, pu.lumaPos(), pu.lumaSize(), *pu.cs->sps, *pu.cs->pps);
      }
      /* Pre-fetch similar to HEVC*/
      {
        Position recOffset =
          pu.blocks[compID].pos().offset(cMv.getHor() >> mvshiftTempHor, cMv.getVer() >> mvshiftTempVer);
        CPelBuf refBuf = refPic->getRecoBuf(
          CompArea((ComponentID) compID, pu.chromaFormat, recOffset, pu.blocks[compID].size()), wrapRef);
        g_pelBufOP.copyBuffer(refBuf.buf, refBuf.stride, dstBuf.bufAt(DMVR_RANGE, DMVR_RANGE), dstBuf.stride, width,
                              height);
      }
    }
  }
}

void InterPrediction::xDmvrPad(const PredictionUnit &pu)
{
  for (const auto l: { REF_PIC_LIST_0, REF_PIC_LIST_1 })
  {
    for (int compID = 0; compID < getNumberValidComponents(pu.chromaFormat); compID++)
    {
      PelBuf &buf = m_yuvRefBufDmvr[l].bufs[compID];
#if IF_12TAP
      const int filtersize = isLuma(ComponentID(compID)) ? (pu.cu->imv == IMV_HPEL ? NTAPS_LUMA : NTAPS_LUMA_12TAP) : NTAPS_CHROMA_6TAP;
#else
      const int filtersize = isLuma(ComponentID(compID)) ? NTAPS_LUMA : NTAPS_CHROMA;
#endif
      const int width      = buf.width + filtersize - 1;
      const int height     = buf.height + filtersize - 1;
      // using larger padsize for 4:2:2
      const int padsize = DMVR_RANGE >> getComponentScaleY((ComponentID) compID, pu.chromaFormat);
      g_pelBufOP.padding(buf.bufAt(DMVR_RANGE, DMVR_RANGE), buf.stride, width, height, padsize);
    }
  }
}

constexpr InterPrediction::DmvrDist InterPrediction::UNDEFINED_DMVR_DIST;

void InterPrediction::xDmvrIntegerRefine(int bd, DmvrDist &minCost, Mv &deltaMv, DmvrDist *sadPtr, int width,
                                         int height
#if MULTI_PASS_DMVR_EXTENSION
                                       , bool useMR
#endif
)
{
  for (const auto &mvd: m_dmvrSearchOffsets)
  {
    const int32_t sadOffset = mvd.ver * DMVR_SPAN + mvd.hor;

    if (sadPtr[sadOffset] == UNDEFINED_DMVR_DIST)
    {
      sadPtr[sadOffset] = xDmvrCost(bd, mvd, width, height
#if MULTI_PASS_DMVR_EXTENSION
        ,useMR
#endif
      );
    }
    if (sadPtr[sadOffset] < minCost)
    {
      minCost = sadPtr[sadOffset];
      deltaMv = mvd;
    }
  }
}

void InterPrediction::xDmvrFinalMc(const PredictionUnit &pu, PelUnitBuf yuvSrc[NUM_REF_PIC_LIST_01],
                                   const bool applyBdof, const Mv mergeMV[NUM_REF_PIC_LIST_01], const bool blockMoved)
{
  /*always high precision MVs are used*/
  int mvShift = MV_FRACTIONAL_BITS_INTERNAL;

  for (const auto l: { REF_PIC_LIST_0, REF_PIC_LIST_1 })
  {
    Mv cMv = pu.mv[l];

    const Picture *refPic = pu.cu->slice->getRefPic(l, pu.refIdx[l])->unscaledPic;

    Mv cMvClipped = cMv;
    if( !pu.cs->pps->getWrapAroundEnabledFlag() )
    {
      clipMv( cMvClipped, pu.lumaPos(), pu.lumaSize(), *pu.cs->sps, *pu.cs->pps );
    }

    Mv startMv = mergeMV[l];

    if (g_mctsDecCheckEnabled && !MCTSHelper::checkMvForMCTSConstraint(pu, startMv, MvPrecision::INTERNAL))
    {
      const Area& tileArea = pu.cs->picture->mctsInfo.getTileArea();
      printf( "Attempt an access over tile boundary at block %d,%d %d,%d with MV %d,%d (in Tile TL: %d,%d BR: %d,%d)\n",
        pu.lx(), pu.ly(), pu.lwidth(), pu.lheight(), startMv.getHor(), startMv.getVer(), tileArea.topLeft().x, tileArea.topLeft().y, tileArea.bottomRight().x, tileArea.bottomRight().y );
      THROW( "MCTS constraint failed!" );
    }
    for (int co = 0; co < getNumberValidComponents(pu.chromaFormat); co++)
    {
      const auto compId = ComponentID(co);

      Pel *srcBufPtr    = nullptr;
      ptrdiff_t srcBufStride = 0;

      // when blockMoved is false, only luma data has been prefetched
      if (blockMoved || isLuma(compId))
      {
        const int mvshiftTempHor = mvShift + getComponentScaleX(compId, pu.chromaFormat);
        const int mvshiftTempVer = mvShift + getComponentScaleY(compId, pu.chromaFormat);
#if IF_12TAP
        const int leftPixelExtra = ((isLuma(compId) ? (pu.cu->imv == IMV_HPEL ? NTAPS_LUMA : NTAPS_LUMA_12TAP) : NTAPS_CHROMA_6TAP) >> 1) - 1;
#else
        const int leftPixelExtra = ((isLuma(compId) ? NTAPS_LUMA : NTAPS_CHROMA) >> 1) - 1;
#endif
        const int deltaIntMvX    = (cMv.getHor() >> mvshiftTempHor) - (startMv.getHor() >> mvshiftTempHor);
        const int deltaIntMvY    = (cMv.getVer() >> mvshiftTempVer) - (startMv.getVer() >> mvshiftTempVer);

        CHECK(abs(deltaIntMvX) > DMVR_RANGE || abs(deltaIntMvY) > DMVR_RANGE, "not expected DMVR movement");

        PelBuf &srcBuf = m_yuvRefBufDmvr[l].bufs[compId];

        srcBufPtr = srcBuf.bufAt(DMVR_RANGE + leftPixelExtra + deltaIntMvX, DMVR_RANGE + leftPixelExtra + deltaIntMvY);
        srcBufStride = srcBuf.stride;
      }

      JVET_J0090_SET_CACHE_ENABLE(false);
      xPredInterBlk(compId, pu, refPic, cMvClipped, yuvSrc[l], true, pu.cs->slice->getClpRngs().comp[compId], applyBdof,
                    false, pu.cu->slice->getScalingRatio(l, pu.refIdx[l]), false, srcBufPtr, srcBufStride,
                    isLuma(compId) && applyBdof ? m_filteredBlockTmp[2 + l][compId] : nullptr);
      JVET_J0090_SET_CACHE_ENABLE(false);
    }
  }
}

auto InterPrediction::xDmvrCost(int bitDepth, const Mv &mvd, int width, int height
#if MULTI_PASS_DMVR_EXTENSION
  , bool useMR
#endif
) -> DmvrDist
{
  const Pel *p0 = m_dmvrInitialPred[REF_PIC_LIST_0].bufAt(DMVR_RANGE + mvd.hor, DMVR_RANGE + mvd.ver);
  const Pel *p1 = m_dmvrInitialPred[REF_PIC_LIST_1].bufAt(DMVR_RANGE - mvd.hor, DMVR_RANGE - mvd.ver);

  const ptrdiff_t s0 = m_dmvrInitialPred[REF_PIC_LIST_0].stride;
  const ptrdiff_t s1 = m_dmvrInitialPred[REF_PIC_LIST_1].stride;

  DistParam cDistParam;
  cDistParam.applyWeight = false;
#if MULTI_PASS_DMVR_EXTENSION
  cDistParam.useMR = useMR;
#else
  cDistParam.useMR = false;
#endif
  m_pcRdCost->setDistParam(cDistParam, p0, p1, s0, s1, bitDepth, COMPONENT_Y, width, height, 1);
  return DmvrDist(cDistParam.distFunc(cDistParam) >> 1);
}

Mv InterPrediction::xDmvrSubpelRefine(const DmvrDist *sadPtr)
{
  auto getRefinement = [](DmvrDist s0, DmvrDist s1, DmvrDist s2) -> int
  {
    CHECK(s0 > s1 || s0 > s2, "s0 should be smallest value");

    const DmvrDist den = s1 + s2 - 2 * s0;

    if (0 != den)
    {
      if (s1 != s0 && s2 != s0)
      {
        const DmvrDist num  = ((s1 - s2) << MV_FRACTIONAL_BITS_INTERNAL) >> 1;
        DmvrDist       rem  = abs(num);
        const bool     sign = num < 0;

        int q = 0;

        for (int i = 2; i >= 0; i--)
        {
          const DmvrDist div = den << i;

          if (rem >= div)
          {
            rem -= div;
            q += 1 << i;
          }
        }

        return sign ? -q : q;
      }
      else
      {
        constexpr int HALF_PEL = 1 << MV_FRACTIONAL_BITS_INTERNAL >> 1;
        return s1 == s0 ? -HALF_PEL : HALF_PEL;
      }
    }

    return 0;
  };

  return Mv(getRefinement(sadPtr[0], sadPtr[-1], sadPtr[1]),
            getRefinement(sadPtr[0], sadPtr[-DMVR_SPAN], sadPtr[DMVR_SPAN]));
}

#if MULTI_PASS_DMVR
inline int32_t div_for_maxq7(int64_t N, int64_t D)
{
  int32_t sign, q;
  sign = 0;
  if (N < 0)
  {
    sign = 1;
    N = -N;
  }

  q = 0;
  D = (D << 3);
  if (N >= D)
  {
    N -= D;
    q++;
  }
  q = (q << 1);

  D = (D >> 1);
  if (N >= D)
  {
    N -= D;
    q++;
  }
  q = (q << 1);

  if (N >= (D >> 1))
  {
    q++;
  }
  if (sign)
  {
    return (-q);
  }
  return(q);
}
void xSubPelErrorSrfc(uint64_t* sadBuffer, int32_t* deltaMv)
{
  int64_t numerator, denominator;
  int32_t mvDeltaSubPel;
  int32_t mvSubPelLvl = 4;/*1: half pel, 2: Qpel, 3:1/8, 4: 1/16*/
  /*horizontal*/
  numerator = (int64_t)((sadBuffer[1] - sadBuffer[3]) << mvSubPelLvl);
  denominator = (int64_t)((sadBuffer[1] + sadBuffer[3] - (sadBuffer[0] << 1)));

  if (denominator > 0)
  {
    if ((sadBuffer[1] != sadBuffer[0]) && (sadBuffer[3] != sadBuffer[0]))
    {
      mvDeltaSubPel = div_for_maxq7(numerator, denominator);
      deltaMv[0] = (mvDeltaSubPel);
    }
    else
    {
      if (sadBuffer[1] == sadBuffer[0])
      {
        deltaMv[0] = -8;// half pel
      }
      else
      {
        deltaMv[0] = 8;// half pel
      }
    }
  }
  else
  {
    if (sadBuffer[1] < sadBuffer[3])
    {
      deltaMv[0] = -8;
    }
    else if (sadBuffer[1] == sadBuffer[3])
    {
      deltaMv[0] = 0;
    }
    else
    {
      deltaMv[0] = 8;
    }
  }

  /*vertical*/
  numerator = (int64_t)((sadBuffer[2] - sadBuffer[4]) << mvSubPelLvl);
  denominator = (int64_t)((sadBuffer[2] + sadBuffer[4] - (sadBuffer[0] << 1)));
  if (denominator > 0)
  {
    if ((sadBuffer[2] != sadBuffer[0]) && (sadBuffer[4] != sadBuffer[0]))
    {
      mvDeltaSubPel = div_for_maxq7(numerator, denominator);
      deltaMv[1] = (mvDeltaSubPel);
    }
    else
    {
      if (sadBuffer[2] == sadBuffer[0])
      {
        deltaMv[1] = -8;// half pel
      }
      else
      {
        deltaMv[1] = 8;// half pel
      }
    }
  }
  else
  {
    if (sadBuffer[2] < sadBuffer[4])
    {
      deltaMv[1] = -8;
    }
    else if (sadBuffer[2] == sadBuffer[4])
    {
      deltaMv[1] = 0;
    }
    else
    {
      deltaMv[1] = 8;
    }
  }
  return;
}
#endif

void InterPrediction::xDmvrInitialMc(const PredictionUnit &pu, const ClpRngs &clpRngs)
{
  for (const auto l: { REF_PIC_LIST_0, REF_PIC_LIST_1 })
  {
    Mv mergeMv = pu.mv[l];
    const Picture* refUnscaledPic = pu.cu->slice->getRefPic(l, pu.refIdx[l])->unscaledPic;
    if (refUnscaledPic->isRefScaled(pu.cs->sps, pu.cs->pps))
    {
      const ScalingRatio scalingRatio = pu.cu->slice->getScalingRatio(l, pu.refIdx[l]);
      PelUnitBuf dstBuf(ChromaFormat::_400, m_dmvrInitialPred[l]);
      bool  wrapRef = false;
      if (refUnscaledPic->isWrapAroundEnabled(pu.cs->sps, pu.cs->pps))
      {
        Mv rcMv = mergeMv;
        wrapRef = wrapClipMv(rcMv, pu.lumaPos(), pu.lumaSize(), pu.cs->sps, pu.cs->pps);
      }
      xPredInterBlkRPR(scalingRatio, *(pu.cs->sps), *(pu.cs->pps), CompArea(COMPONENT_Y, pu.cu->chromaFormat, pu.blocks[COMPONENT_Y], Size(m_dmvrInitialPred[l].width, m_dmvrInitialPred[l].height)),
          refUnscaledPic, mergeMv, dstBuf.bufs[COMPONENT_Y].buf, dstBuf.bufs[COMPONENT_Y].stride,
          true/*bi*/, wrapRef, pu.cu->slice->clpRng(COMPONENT_Y), InterpolationFilter::Filter::DMVR, false);
      continue;
    }
    if (!pu.cs->pps->getWrapAroundEnabledFlag())
    {
      clipMv(mergeMv, pu.lumaPos(), pu.lumaSize(), *pu.cs->sps, *pu.cs->pps);
    }
#if IF_12TAP
    const int leftPixelExtra = ((pu.cu->imv == IMV_HPEL ? NTAPS_LUMA : NTAPS_LUMA_12TAP) >> 1) - 1;
#else
    const int leftPixelExtra = (NTAPS_LUMA >> 1) - 1;
#endif
    Pel      *srcBufPtr      = m_yuvRefBufDmvr[l].bufs[COMPONENT_Y].bufAt(leftPixelExtra, leftPixelExtra);
    const ptrdiff_t srcBufStride   = m_yuvRefBufDmvr[l].bufs[COMPONENT_Y].stride;

    PelUnitBuf dstBuf(ChromaFormat::_400, m_dmvrInitialPred[l]);

    xPredInterBlk(COMPONENT_Y, pu, pu.cu->slice->getRefPic(l, pu.refIdx[l])->unscaledPic, mergeMv, dstBuf, true,
                  clpRngs.comp[COMPONENT_Y], false, false, pu.cu->slice->getScalingRatio(l, pu.refIdx[l]), true,
                  srcBufPtr, srcBufStride, nullptr);
  }
}

static constexpr int ACTIVITY_TH[MAX_QP + 1] = {
  0,  0,  0,  0,  0,  1,  1,  1,  1,  1,  2,  2,  2,  3,  3,  3,  4,  4,  5,  5,  6,  6,
  7,  7,  8,  9,  9,  10, 10, 11, 12, 13, 13, 14, 15, 16, 17, 18, 18, 19, 20, 21, 22, 23,
  24, 25, 26, 27, 29, 30, 31, 32, 33, 34, 36, 36, 36, 36, 37, 37, 37, 37, 37, 37,
};

void InterPrediction::xProcessDMVR(PredictionUnit &pu, PelUnitBuf &pcYuvDst, const ClpRngs &clpRngs,
                                   const bool applyBdof)
{
#if MULTI_PASS_DMVR
  CHECK(true, "DMVR is removed when MULTI_PASS_DMVR is turned on.");
#else
  /*use merge MV as starting MV*/
  const Mv mergeMv[] = { pu.mv[REF_PIC_LIST_0], pu.mv[REF_PIC_LIST_1] };

  const int dy = std::min<int>(pu.lumaSize().height, DMVR_SUBCU_HEIGHT);
  const int dx = std::min<int>(pu.lumaSize().width, DMVR_SUBCU_WIDTH);

  const Position puPos = pu.lumaPos();

  int bd = pu.cs->slice->getClpRngs().comp[COMPONENT_Y].bd;

#if JVET_J0090_MEMORY_BANDWITH_MEASURE
  JVET_J0090_SET_CACHE_ENABLE(true);
  /*Always High Precision*/
  int mvShift = MV_FRACTIONAL_BITS_INTERNAL;

  for (int k = 0; k < NUM_REF_PIC_LIST_01; k++)
  {
    RefPicList refId = (RefPicList)k;
    const Picture* refPic = pu.cu->slice->getRefPic(refId, pu.refIdx[refId]);
    for (int compID = 0; compID < MAX_NUM_COMPONENT; compID++)
    {
      Mv cMv = pu.mv[refId];
      int mvshiftTemp = mvShift + getComponentScaleX((ComponentID)compID, pu.chromaFormat);
#if IF_12TAP
      int filtersize = (compID == (COMPONENT_Y)) ? (pu.cu->imv == IMV_HPEL ? NTAPS_LUMA : NTAPS_LUMA_12TAP) : NTAPS_CHROMA_6TAP;#else
      int filtersize = (compID == (COMPONENT_Y)) ? NTAPS_LUMA : NTAPS_CHROMA;
#endif
      cMv += Mv(-(((filtersize >> 1) - 1) << mvshiftTemp), -(((filtersize >> 1) - 1) << mvshiftTemp));
      bool wrapRef = false;
      if ( pu.cs->pps->getWrapAroundEnabledFlag() )
      {
        wrapRef = wrapClipMv(cMv, pu.blocks[0].pos(), pu.blocks[0].size(), pu.cs->sps, pu.cs->pps);
      }
      else
      {
        clipMv(cMv, pu.lumaPos(), pu.lumaSize(), *pu.cs->sps, *pu.cs->pps);
      }

      int width = pcYuvDst.bufs[compID].width + (filtersize - 1);
      int height = pcYuvDst.bufs[compID].height + (filtersize - 1);

      CPelBuf refBuf;
      Position recOffset = pu.blocks[compID].pos().offset(cMv.getHor() >> mvshiftTemp, cMv.getVer() >> mvshiftTemp);
      refBuf = refPic->getRecoBuf(CompArea((ComponentID)compID, pu.chromaFormat, recOffset, pu.blocks[compID].size()), wrapRef);

      JVET_J0090_SET_REF_PICTURE(refPic, (ComponentID)compID);
      for (int row = 0; row < height; row++)
      {
        for (int col = 0; col < width; col++)
        {
          JVET_J0090_CACHE_ACCESS(((Pel *)refBuf.buf) + row * refBuf.stride + col, __FILE__, __LINE__);
        }
      }
    }
  }
  JVET_J0090_SET_CACHE_ENABLE(false);
#endif

  PredictionUnit  subPu = pu;
  subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(puPos.x, puPos.y, dx, dy)));

  PelUnitBuf srcPred[NUM_REF_PIC_LIST_01];

  for (const auto l: { REF_PIC_LIST_0, REF_PIC_LIST_1 })
  {
    // point mc buffer to centre point to avoid multiplication to reach each iteration to the begining
    m_dmvrInitialPred[l] = PelBuf(m_yuvPredTempDmvr[l], dx + DMVR_SPAN - 1, dy + DMVR_SPAN - 1);

    m_yuvRefBufDmvr[l] = !isChromaEnabled(pu.chromaFormat)
                           ? PelUnitBuf(pu.chromaFormat, PelBuf(m_refSamplesDmvr[l][COMPONENT_Y], pcYuvDst.Y()))
                           : PelUnitBuf(pu.chromaFormat, PelBuf(m_refSamplesDmvr[l][COMPONENT_Y], pcYuvDst.Y()),
                                        PelBuf(m_refSamplesDmvr[l][COMPONENT_Cb], pcYuvDst.Cb()),
                                        PelBuf(m_refSamplesDmvr[l][COMPONENT_Cr], pcYuvDst.Cr()));
    m_yuvRefBufDmvr[l] = m_yuvRefBufDmvr[l].subBuf(UnitAreaRelative(pu, subPu));
    // stride is set in xDmvrPrefetch()

    srcPred[l] = !isChromaEnabled(pu.chromaFormat)
                   ? PelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[l][COMPONENT_Y], pcYuvDst.Y()))
                   : PelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[l][COMPONENT_Y], pcYuvDst.Y()),
                                PelBuf(m_acYuvPred[l][COMPONENT_Cb], pcYuvDst.Cb()),
                                PelBuf(m_acYuvPred[l][COMPONENT_Cr], pcYuvDst.Cr()));
    srcPred[l] = srcPred[l].subBuf(UnitAreaRelative(pu, subPu));
  }

  bool      riskArtifact          = false;
  const int widthInSubPu          = pu.lumaSize().width / DMVR_SUBCU_WIDTH;
  const int spatActivityThreshold = ACTIVITY_TH[std::max<int>(0, pu.cu->qp)];

  // subblock boundary activity threshold
  // corresponds to encoding in 1/2 reduced resolution when GOP based RPR is used
  const int boundaryDiffThreshold =
    pu.cu->slice->getPPS()->getPPSId() == (ENC_PPS_ID_RPR + pu.cu->slice->getNalUnitLayerId()) && pu.cu->slice->getSPS()->getGOPBasedRPREnabledFlag() ? 5 : 10;

  int subPuIdx = 0;

  for (int yStart = 0; yStart < pu.lumaSize().height; yStart += dy)
  {
    for (int xStart = 0; xStart < pu.lumaSize().width; xStart += dx)
    {
      const int x = puPos.x + xStart;
      const int y = puPos.y + yStart;

      subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(x, y, dx, dy)));
      subPu.mv[REF_PIC_LIST_0] = mergeMv[REF_PIC_LIST_0];
      subPu.mv[REF_PIC_LIST_1] = mergeMv[REF_PIC_LIST_1];

      xDmvrPrefetch(subPu, true);

      xDmvrInitialMc(subPu, clpRngs);

      bool checkDmvr = xDmvrGetEncoderCheckFlag() && xStart != 0 && yStart != 0;
      if (checkDmvr)
      {
        checkDmvr = false;

        CHECK(dx != DMVR_SUBCU_WIDTH, "bad subblock width");
        CHECK(dy != DMVR_SUBCU_HEIGHT, "bad subblock height");

        for (int listIdx = 0; listIdx < NUM_REF_PIC_LIST_01; listIdx++)
        {
          int blkSumAct = 0;

          const ptrdiff_t blkStride = m_dmvrInitialPred[listIdx].stride;
          const Pel*      org       = m_dmvrInitialPred[listIdx].buf;

          for (int row = 1; row < DMVR_SUBCU_HEIGHT; row++)
          {
            for (int col = 1; col < DMVR_SUBCU_WIDTH; col++)
            {
              blkSumAct += std::abs(org[row * blkStride + col] - org[row * blkStride + col - 1]);
              blkSumAct += std::abs(org[row * blkStride + col] - org[row * blkStride + col - blkStride]);
            }
          }

          if (blkSumAct / ((DMVR_SUBCU_WIDTH - 1) * (DMVR_SUBCU_HEIGHT - 1)) < spatActivityThreshold)
          {
            checkDmvr = true;
            break;
          }
        }
      }

      std::array<DmvrDist, DMVR_AREA> sads;
      sads.fill(UNDEFINED_DMVR_DIST);
      DmvrDist *sadPtr = &sads[sads.size() / 2];

      DmvrDist minCost = xDmvrCost(clpRngs.comp[COMPONENT_Y].bd, Mv(), dx, dy);
      minCost -= minCost >> 2;
      sadPtr[0] = minCost;

#if JVET_AJ0237_INTERNAL_12BIT
      const bool significantCost = minCost >= dx * dy * m_dmvrCostLambda;
#else
      const bool significantCost = minCost >= dx * dy;
#endif

      Mv deltaMv;
      if (significantCost)
      {
        xDmvrIntegerRefine(bd, minCost, deltaMv, sadPtr, dx, dy);
        sadPtr += deltaMv.ver * DMVR_SPAN + deltaMv.hor;
      }

#if JVET_AJ0237_INTERNAL_12BIT
      const bool applyBdofSubPu = applyBdof && minCost >= 2 * dx * dy * m_dmvrCostLambda;
#else
      const bool applyBdofSubPu = applyBdof && minCost >= 2 * dx * dy;
#endif

      const bool doSubpelRefine =
        significantCost && deltaMv.getAbsHor() != DMVR_RANGE && deltaMv.getAbsVer() != DMVR_RANGE;

      deltaMv.changePrecision(MvPrecision::ONE, MvPrecision::INTERNAL);

      if (doSubpelRefine)
      {
        deltaMv += xDmvrSubpelRefine(sadPtr);
      }

      const bool blockMoved = deltaMv != Mv();

      if (blockMoved)
      {
        if (isChromaEnabled(pu.chromaFormat))
        {
          xDmvrPrefetch(subPu, false);
        }
        xDmvrPad(subPu);
      }

      pu.mvdL0SubPu[subPuIdx] = deltaMv;
      subPu.mv[REF_PIC_LIST_0] += deltaMv;
      subPu.mv[REF_PIC_LIST_1] -= deltaMv;

      subPu.mv[REF_PIC_LIST_0].clipToStorageBitDepth();
      subPu.mv[REF_PIC_LIST_1].clipToStorageBitDepth();

      xDmvrFinalMc(subPu, srcPred, applyBdofSubPu, mergeMv, blockMoved);

      PelUnitBuf subPredBuf = pcYuvDst.subBuf(UnitAreaRelative(pu, subPu));
#if JVET_Z0136_OOB
      bool isOOB[2] = { false, false };
      if (pu.interDir == 3)
      {
          isOOB[0] = isMvOOB(subPu.mv[0], subPu.Y().topLeft(), subPu.lumaSize(), subPu.cu->slice->getSPS(),
                             subPu.cu->slice->getPPS(), pu.cs->mcMask[0], pu.cs->mcMaskChroma[0]);
          isOOB[1] = isMvOOB(subPu.mv[1], subPu.Y().topLeft(), subPu.lumaSize(), subPu.cu->slice->getSPS(),
                             subPu.cu->slice->getPPS(), pu.cs->mcMask[1], pu.cs->mcMaskChroma[1]);
          xWeightedAverage(subPu, srcPred[REF_PIC_LIST_0], srcPred[REF_PIC_LIST_1], subPredBuf,
                           subPu.cu->slice->getSPS()->getBitDepths(), subPu.cu->slice->clpRngs(), applyBdofSubPu, false,
                           false, nullptr, pu.cs->mcMask, subPredBuf.Y().width, pu.cs->mcMaskChroma,
                           pu.chromaFormat == ChromaFormat::_400 ? 0 : subPredBuf.Cb().width, isOOB
        );
      }
      else
      {
        xWeightedAverage(subPu, srcPred[REF_PIC_LIST_0], srcPred[REF_PIC_LIST_1], subPredBuf,
                         subPu.cu->slice->getSPS()->getBitDepths(), subPu.cu->slice->clpRngs(), applyBdofSubPu, false,
                         false, nullptr, pu.cs->mcMask, subPredBuf.Y().width, pu.cs->mcMaskChroma,
                         pu.chromaFormat == ChromaFormat::_400 ? 0 : subPredBuf.Cb().width, isOOB
        );
      }
#else
      xWeightedAverage(subPu, srcPred[REF_PIC_LIST_0], srcPred[REF_PIC_LIST_1], subPredBuf,
                       subPu.cu->slice->getSPS()->getBitDepths(), subPu.cu->slice->clpRngs(), applyBdofSubPu, false,
                       false, nullptr);
#endif
      if (checkDmvr)
      {
        checkDmvr = false;

        const ptrdiff_t blkStride = pcYuvDst.bufs[COMPONENT_Y].stride;
        const Pel*      org       = subPredBuf.bufs[COMPONENT_Y].buf;

        // check boundary diff above
        int blkSumAct = 0;

        for (int col = 0; col < DMVR_SUBCU_WIDTH; col++)
        {
          blkSumAct += std::abs(org[col] - org[col - blkStride]);
        }
        checkDmvr = blkSumAct / DMVR_SUBCU_WIDTH > boundaryDiffThreshold;

        if (!checkDmvr)
        {
          // check boundary diff left
          blkSumAct = 0;

          for (int row = 0; row < DMVR_SUBCU_HEIGHT; row++)
          {
            blkSumAct += std::abs(org[row * blkStride] - org[row * blkStride - 1]);
          }
          checkDmvr = blkSumAct / DMVR_SUBCU_HEIGHT > boundaryDiffThreshold;
        }

        if (checkDmvr)
        {
          constexpr int MV_THRESHOLD = 28;   // subblock motion difference threshold

          if (abs(pu.mvdL0SubPu[subPuIdx].hor - pu.mvdL0SubPu[subPuIdx - 1].hor) >= MV_THRESHOLD
              || abs(pu.mvdL0SubPu[subPuIdx].ver - pu.mvdL0SubPu[subPuIdx - 1].ver) >= MV_THRESHOLD
              || abs(pu.mvdL0SubPu[subPuIdx].hor - pu.mvdL0SubPu[subPuIdx - widthInSubPu].hor) >= MV_THRESHOLD
              || abs(pu.mvdL0SubPu[subPuIdx].ver - pu.mvdL0SubPu[subPuIdx - widthInSubPu].ver) >= MV_THRESHOLD)
          {
            riskArtifact = true;
          }
        }
      }
      subPuIdx++;
    }
  }
  if (xDmvrGetEncoderCheckFlag())
  {
    pu.dmvrImpreciseMv = riskArtifact;
  }
  JVET_J0090_SET_CACHE_ENABLE(true);
#endif
}

#if AFFINE_DMVR
void InterPrediction::xInitBilateralMatching(const int width, const int height, const int bitDepth, const bool useMR, const bool useHadmard)
{
  m_dmvrInitialPred[0] = PelBuf(m_yuvPredTempDmvr[0], width, height);
  m_dmvrInitialPred[1] = PelBuf(m_yuvPredTempDmvr[1], width, height);

  m_bmDistParam.applyWeight = false;
  m_bmDistParam.useMR = useMR;

  m_pcRdCost->setDistParam(m_bmDistParam, m_dmvrInitialPred[REF_PIC_LIST_0], m_dmvrInitialPred[REF_PIC_LIST_1], bitDepth, COMPONENT_Y, useHadmard);

#if FULL_NBIT
  if (useHadmard)
  {
    m_bmCostShift = 1;  // magic shift, benefit for early terminate
  }
  else
  {
#if JVET_AJ0237_INTERNAL_12BIT
    m_bmCostShift = bitDepth > 8 ? 2 : 0;
#else
    m_bmCostShift = bitDepth > 8 ? bitDepth - 8 : 0;
#endif
  }
#else
  m_bmCostShift = 0;
#endif
}

#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
void InterPrediction::xBmAffineInit(const PredictionUnit& pu, int mergeIdx)
#else
void InterPrediction::xBmAffineInit(const PredictionUnit& pu)
#endif
{
  m_bmClpRng = pu.cs->slice->clpRng(COMPONENT_Y);

  m_bmRefPic[REF_PIC_LIST_0] = pu.cu->slice->getRefPic(REF_PIC_LIST_0, pu.refIdx[REF_PIC_LIST_0])->unscaledPic;
  m_bmRefPic[REF_PIC_LIST_1] = pu.cu->slice->getRefPic(REF_PIC_LIST_1, pu.refIdx[REF_PIC_LIST_1])->unscaledPic;
  m_bmRefBuf[REF_PIC_LIST_0] = m_bmRefPic[REF_PIC_LIST_0]->getRecoBuf(COMPONENT_Y, false);
  m_bmRefBuf[REF_PIC_LIST_1] = m_bmRefPic[REF_PIC_LIST_1]->getRecoBuf(COMPONENT_Y, false);

  int width = pu.Y().width;
  int height = pu.Y().height;
  Position puPos = pu.lumaPos();
#if MULTI_PASS_DMVR_EXTENSION
  const bool useMR = (pu.cu->bcwIdx != BCW_DEFAULT) ? true : false;
#endif

  int deltaMvHorX[2], deltaMvHorY[2], deltaMvVerX[2], deltaMvVerY[2];
  int blockWidth[2] = { 4, 4 };
  int blockHeight[2] = { 4, 4 };
  int minSbW = width > 16 ? 8 : 4;
  int minSbH = height > 16 ? 8 : 4;
  blockWidth[0] = blockWidth[1] = minSbW;
  blockHeight[0] = blockHeight[1] = minSbH;

  for (int i = 0; i < 2; i++)
  {
    deltaMvHorX[i] = (pu.mvAffi[i][1] - pu.mvAffi[i][0]).getHor() << (MAX_CU_DEPTH - floorLog2(width));
    deltaMvHorY[i] = (pu.mvAffi[i][1] - pu.mvAffi[i][0]).getVer() << (MAX_CU_DEPTH - floorLog2(width));
    if (pu.cu->affineType == AffineModel::_6_PARAMS)
    {
      deltaMvVerX[i] = (pu.mvAffi[i][2] - pu.mvAffi[i][0]).getHor() << (MAX_CU_DEPTH - floorLog2(height));
      deltaMvVerY[i] = (pu.mvAffi[i][2] - pu.mvAffi[i][0]).getVer() << (MAX_CU_DEPTH - floorLog2(height));
    }
    else
    {
      deltaMvVerX[i] = -deltaMvHorY[i];
      deltaMvVerY[i] = deltaMvHorX[i];
    }
    blockWidth[i] = PU::deriveAffineSubBlkSize(width, blockWidth[i], deltaMvHorX[i], deltaMvHorY[i], MAX_CU_DEPTH);
    blockHeight[i] = PU::deriveAffineSubBlkSize(height, blockHeight[i], deltaMvVerX[i], deltaMvVerY[i], MAX_CU_DEPTH);
  }

  const int dx = std::min(blockWidth[0], blockWidth[1]);
  const int dy = std::min(blockHeight[0], blockHeight[1]);

  m_bmSubBlkW = dx;
  m_bmSubBlkH = dy;
  m_bmInterpolationTmpBuf = PelBuf(m_filteredBlockTmp[0][COMPONENT_Y], m_bmSubBlkW, m_bmSubBlkH);
  m_bmFilterSize = 2;
  m_bmInterpolationHOfst = ((m_bmFilterSize >> 1) - 1) * m_bmRefBuf[REF_PIC_LIST_0].stride;
  m_bmInterpolationVOfst = ((m_bmFilterSize >> 1) - 1) * m_bmInterpolationTmpBuf.stride;


  xBmInitAffineSubBlocks(puPos, width, height, m_bmSubBlkW, m_bmSubBlkH);
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
  bool useHadmard = true;
  if (mergeIdx != -1
    && pu.cu->cs->sps->getUseAltCost()
    )
  {
    if (mergeIdx % 2 == 0)
    {
      useHadmard = true;
    }
    else
    {
      useHadmard = false;
    }
  }
#endif
  xInitBilateralMatching(pu.lwidth(), pu.lheight(), m_bmClpRng.bd,
#if MULTI_PASS_DMVR_EXTENSION
    useMR,
#else
    false,
#endif
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
    useHadmard);
#else
    true);
#endif
}

void InterPrediction::xBmInitAffineSubBlocks(const Position puPos, const int width, const int height, const int dx, const int dy)
{
  const int stepY = dy;
  const int stepX = dx;
  const int halfBW = dx >> 1;
  const int halfBH = dy >> 1;

  BMSubBlkInfo currSubBlk;
  m_bmSubBlkList.clear();
  for (int y = puPos.y, yStart = halfBH; y < (puPos.y + height); y = y + stepY, yStart = yStart + stepY)
  {
    for (int x = puPos.x, xStart = halfBW; x < (puPos.x + width); x = x + stepX, xStart = xStart + stepX)
    {
      currSubBlk.Area::operator=(Area(x, y, dx, dy));
      currSubBlk.m_cXInPU = xStart;
      currSubBlk.m_cYInPU = yStart;
      currSubBlk.m_bmCost = std::numeric_limits<uint32_t>::max();
      m_bmSubBlkList.push_back(currSubBlk);
    }
  }
}
uint32_t InterPrediction::xGetBilateralMatchingErrorAffine(const PredictionUnit& pu, Mv(&mvAffi)[2][3], bool skipInterpolation)
{
  const int width  = pu.Y().width;
  const int height = pu.Y().height;
  int       deltaMvHorX[2], deltaMvHorY[2], deltaMvVerX[2], deltaMvVerY[2];

  for (int i = 0; i < 2; i++)
  {
    deltaMvHorX[i] = (mvAffi[i][1] - mvAffi[i][0]).getHor() << (MAX_CU_DEPTH - floorLog2(width));
    deltaMvHorY[i] = (mvAffi[i][1] - mvAffi[i][0]).getVer() << (MAX_CU_DEPTH - floorLog2(width));
    if (pu.cu->affineType == AffineModel::_6_PARAMS)
    {
      deltaMvVerX[i] = (mvAffi[i][2] - mvAffi[i][0]).getHor() << (MAX_CU_DEPTH - floorLog2(height));
      deltaMvVerY[i] = (mvAffi[i][2] - mvAffi[i][0]).getVer() << (MAX_CU_DEPTH - floorLog2(height));
    }
    else
    {
      deltaMvVerX[i] = -deltaMvHorY[i];
      deltaMvVerY[i] = deltaMvHorX[i];
    }
  }

  int iMvScaleTmpHor, iMvScaleTmpVer;
  int iMvScaleTmpHor0[2] = { mvAffi[0][0].getHor() << MAX_CU_DEPTH, mvAffi[1][0].getHor() << MAX_CU_DEPTH };
  int iMvScaleTmpVer0[2] = { mvAffi[0][0].getVer() << MAX_CU_DEPTH, mvAffi[1][0].getVer() << MAX_CU_DEPTH };

  ptrdiff_t refStride = m_bmRefBuf[0].stride;
  CHECK(refStride != m_bmRefBuf[1].stride, "refStride != m_bmRefBuf[1].stride");
  ptrdiff_t dstStride = m_dmvrInitialPred[0].stride;
  CHECK(dstStride != m_dmvrInitialPred[1].stride, "dstStride != m_dmvrInitialPred[1].stride");

  Pel* dst[2] = { m_dmvrInitialPred[0].buf, m_dmvrInitialPred[1].buf };
  const int initPosX = m_bmSubBlkList.begin()->x;
  const int initPosY = m_bmSubBlkList.begin()->y;
  Mv       mv[2];
  uint32_t cost = 0;
  for (std::vector<BMSubBlkInfo>::iterator it = m_bmSubBlkList.begin(); it != m_bmSubBlkList.end(); ++it)
  {
    for (int i = 0; i < 2; i++)
    {
      iMvScaleTmpHor = iMvScaleTmpHor0[i] + deltaMvHorX[i] * it->m_cXInPU + deltaMvVerX[i] * it->m_cYInPU;
      iMvScaleTmpVer = iMvScaleTmpVer0[i] + deltaMvHorY[i] * it->m_cXInPU + deltaMvVerY[i] * it->m_cYInPU;
      mv[i]          = Mv(iMvScaleTmpHor, iMvScaleTmpVer);
      mv[i] >>= MAX_CU_DEPTH;
      clipMv(mv[i], pu.lumaPos(), pu.lumaSize(), *pu.cs->sps, *pu.cs->pps);
    }
    const ptrdiff_t offset = it->x - initPosX + (it->y - initPosY) * dstStride;
    for (int i = 0; i < 2; i++)
    {
      if (skipInterpolation && (it->m_mv[i] == mv[i]) && (it->m_bmCost != std::numeric_limits<uint32_t>::max()))
      {
        continue;
      }
      it->m_mv[i] = mv[i];
      iMvScaleTmpHor = mv[i].getHor();
      iMvScaleTmpVer = mv[i].getVer();

      int xFrac, yFrac, xInt, yInt;

      xInt  = iMvScaleTmpHor >> 4;
      xFrac = iMvScaleTmpHor & 15;
      yInt  = iMvScaleTmpVer >> 4;
      yFrac = iMvScaleTmpVer & 15;

      const Pel* ref   = m_bmRefBuf[i].buf + xInt + it->x + (yInt + it->y) * refStride;
      Pel* ptDst = &dst[i][offset];
      if (yFrac == 0)
      {
        m_if.filterHor(COMPONENT_Y, ref, refStride, ptDst, dstStride, m_bmSubBlkW, m_bmSubBlkH, xFrac, false,
                       m_bmClpRng, InterpolationFilter::Filter::DMVR);
      }
      else if (xFrac == 0)
      {
        m_if.filterVer(COMPONENT_Y, ref, refStride, ptDst, dstStride, m_bmSubBlkW, m_bmSubBlkH, yFrac, true, false,
                       m_bmClpRng, InterpolationFilter::Filter::DMVR);
      }
      else
      {
        m_if.filterHor(COMPONENT_Y, ref - m_bmInterpolationHOfst, refStride, m_bmInterpolationTmpBuf.buf,
                       m_bmInterpolationTmpBuf.stride, m_bmSubBlkW, m_bmSubBlkH + m_bmFilterSize - 1, xFrac, false,
                       m_bmClpRng, InterpolationFilter::Filter::DMVR);
        JVET_J0090_SET_CACHE_ENABLE(false);
        m_if.filterVer(COMPONENT_Y, m_bmInterpolationTmpBuf.buf + m_bmInterpolationVOfst,
                       m_bmInterpolationTmpBuf.stride, ptDst, dstStride, m_bmSubBlkW, m_bmSubBlkH, yFrac, false, false,
                       m_bmClpRng, InterpolationFilter::Filter::DMVR);
        JVET_J0090_SET_CACHE_ENABLE(true);
      }
    }
    it->m_bmCost = 1;
  }
  cost = ((uint32_t)m_bmDistParam.distFunc(m_bmDistParam) >> m_bmCostShift);
  return cost;
}
void InterPrediction::xDeriveCPMV(PredictionUnit &pu, const Mv(&curShiftMv)[2][3], const int deltaMvHorX, const int deltaMvHorY, const int deltaMvVerX, const int deltaMvVerY, const int baseCP, Mv(&cpMV)[2][3])
{
  int width = pu.lwidth();
  int height = pu.lheight();
  int mvx = 0, mvy = 0;
  if (baseCP == 0)
  {
    //fix top-left
    cpMV[0][0] = pu.mvAffiRefined[0][0] + curShiftMv[0][0];
    cpMV[1][0] = pu.mvAffiRefined[1][0] + curShiftMv[1][0];

    mvx = deltaMvHorX * width;
    mvy = deltaMvHorY * width;
    mvx >>= MAX_CU_DEPTH;
    mvy >>= MAX_CU_DEPTH;

    cpMV[0][1] = pu.mvAffiRefined[0][1] + curShiftMv[0][1] + Mv(mvx, mvy);
    cpMV[1][1] = pu.mvAffiRefined[1][1] + curShiftMv[1][1] - Mv(mvx, mvy);

    mvx = deltaMvVerX * height;
    mvy = deltaMvVerY * height;
    mvx >>= MAX_CU_DEPTH;
    mvy >>= MAX_CU_DEPTH;


    cpMV[0][2] = pu.mvAffiRefined[0][2] + curShiftMv[0][2] + Mv(mvx, mvy);
    cpMV[1][2] = pu.mvAffiRefined[1][2] + curShiftMv[1][2] - Mv(mvx, mvy);
  }
  else if (baseCP == 1)
  {
    //fix top-right
    mvx = -deltaMvHorX * width;
    mvy = -deltaMvHorY * width;
    mvx >>= MAX_CU_DEPTH;
    mvy >>= MAX_CU_DEPTH;

    cpMV[0][0] = pu.mvAffiRefined[0][0] + curShiftMv[0][0] + Mv(mvx, mvy);
    cpMV[1][0] = pu.mvAffiRefined[1][0] + curShiftMv[1][0] - Mv(mvx, mvy);

    cpMV[0][1] = pu.mvAffiRefined[0][1] + curShiftMv[0][1];
    cpMV[1][1] = pu.mvAffiRefined[1][1] + curShiftMv[1][1];

    mvx = -deltaMvHorX * width + deltaMvVerX * height;
    mvy = -deltaMvHorY * width + deltaMvVerY * height;
    mvx >>= MAX_CU_DEPTH;
    mvy >>= MAX_CU_DEPTH;

    cpMV[0][2] = pu.mvAffiRefined[0][2] + curShiftMv[0][2] + Mv(mvx, mvy);
    cpMV[1][2] = pu.mvAffiRefined[1][2] + curShiftMv[1][2] - Mv(mvx, mvy);
  }
  else if (baseCP == 2)
  {
    //fix bottom-left
    mvx = -deltaMvVerX * height;
    mvy = -deltaMvVerY * height;
    mvx >>= MAX_CU_DEPTH;
    mvy >>= MAX_CU_DEPTH;

    cpMV[0][0] = pu.mvAffiRefined[0][0] + curShiftMv[0][0] + Mv(mvx, mvy);
    cpMV[1][0] = pu.mvAffiRefined[1][0] + curShiftMv[1][0] - Mv(mvx, mvy);

    mvx = -deltaMvVerX * height + deltaMvHorX * width;
    mvy = -deltaMvVerY * height + deltaMvHorY * width;
    mvx >>= MAX_CU_DEPTH;
    mvy >>= MAX_CU_DEPTH;

    cpMV[0][1] = pu.mvAffiRefined[0][1] + curShiftMv[0][1] + Mv(mvx, mvy);
    cpMV[1][1] = pu.mvAffiRefined[1][1] + curShiftMv[1][1] - Mv(mvx, mvy);

    cpMV[0][2] = pu.mvAffiRefined[0][2] + curShiftMv[0][2];
    cpMV[1][2] = pu.mvAffiRefined[1][2] + curShiftMv[1][2];

  }
  else
  {
    CHECK(1, "invalid base control point");
  }
}

auto InterPrediction::xBDMVRMv6ParameterSearchAffine(Distortion curBestCost, PredictionUnit& pu) -> Distortion
{
  static const int  cSearchOffset[8][4] = { {0,0,0,-1},{0,0,-1,0},{0,-1,0,0},{-1,0,0,0},{0,0,0,1},{0,0,1,0},{0,1,0,0},{1,0,0,0} };
  Mv curShiftMv[2][3] = { { Mv(0,0) ,Mv(0,0) ,Mv(0,0) },{Mv(0,0),Mv(0,0),Mv(0,0)} };
  int  nDirectStart = 0;
  int  nDirectEnd = 7;
  const int  nDirectRounding = 8;
  const int  nDirectMask = 0x07;
  // Calculate TM cost of initial MVs, if it is not set
  if (curBestCost == std::numeric_limits<Distortion>::max())
  {
    Mv cpMV[2][3] = { { pu.mvAffiRefined[0][0] , pu.mvAffiRefined[0][1], pu.mvAffiRefined[0][2] },{ pu.mvAffiRefined[1][0], pu.mvAffiRefined[1][1] , pu.mvAffiRefined[1][2] } };
    {
      curBestCost = xGetBilateralMatchingErrorAffine(pu, cpMV, true);
    }
  }
#if !AFFINE_PARA_REFINEMENT_SEARCH_ENHANCE
  Distortion localCostArray[9] = { std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(),
    std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(),
    std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(), curBestCost };
  int costCmp[4] = { 0 };
#endif
  int baseNum = DMVR_PARA_BASE_NUM;
  int maxSearchRounds;
  int width = pu.lwidth();
  int height = pu.lheight();
#if !AFFINE_PARA_REFINEMENT_SEARCH_ENHANCE
  Distortion lastBestCost = std::numeric_limits<Distortion>::max();
#else
  maxSearchRounds = DMVR_PARA_ROUND_NUM;
#endif
  for (int baseCP = 0; baseCP < baseNum; baseCP++)
  {
    int bestDeltaMvHorX = 0;
    int bestDeltaMvHorY = 0;
    int bestDeltaMvVerX = 0;
    int bestDeltaMvVerY = 0;
#if !AFFINE_PARA_REFINEMENT_SEARCH_ENHANCE
    nDirectStart = 0;
    nDirectEnd = 7;

    if (baseCP == 0)
    {
      maxSearchRounds = DMVR_PARA_ROUND_NUM_BASE0;
    }
    else if (baseCP == 1)
    {
      maxSearchRounds = DMVR_PARA_ROUND_NUM_BASE1;
    }
    else if (baseCP == 2)
    {
      maxSearchRounds = DMVR_PARA_ROUND_NUM_BASE2;
    }
    else
    {
      CHECK(1, "");
    }
#endif
    for (int uiRound = 0; uiRound < maxSearchRounds; uiRound++)
    {
      int nBestDirect = -1;

      int curDeltaMvHorX = bestDeltaMvHorX;
      int curDeltaMvHorY = bestDeltaMvHorY;
      int curDeltaMvVerX = bestDeltaMvVerX;
      int curDeltaMvVerY = bestDeltaMvVerY;
#if !AFFINE_PARA_REFINEMENT_SEARCH_ENHANCE
      lastBestCost = curBestCost;
#endif
      for (int nIdx = nDirectStart; nIdx <= nDirectEnd; nIdx++)
      {
        int nDirect = (nIdx + nDirectRounding) & nDirectMask;
        int deltaMvHorX, deltaMvHorY, deltaMvVerX, deltaMvVerY;
#if !AFFINE_PARA_REFINEMENT_SEARCH_ENHANCE
        if (baseCP)
        {
          if ((costCmp[0] == -1 && nDirect == 4) ||
            (costCmp[0] == 1 && nDirect == 0) ||
            (costCmp[1] == -1 && nDirect == 5) ||
            (costCmp[1] == 1 && nDirect == 1) ||
            (costCmp[2] == -1 && nDirect == 6) ||
            (costCmp[2] == 1 && nDirect == 2) ||
            (costCmp[3] == -1 && nDirect == 7) ||
            (costCmp[3] == 1 && nDirect == 3))
          {
            continue;
          }
        }
#endif
        int istep = 1;
        Mv cpMV[2][3];
        deltaMvHorX = curDeltaMvHorX + ((istep * cSearchOffset[nDirect][0]) << (MAX_CU_DEPTH - PARA_PRECISION_BIT));
        deltaMvHorY = curDeltaMvHorY + ((istep*cSearchOffset[nDirect][1]) << (MAX_CU_DEPTH - PARA_PRECISION_BIT));
        deltaMvVerX = curDeltaMvVerX + ((istep*cSearchOffset[nDirect][2]) << (MAX_CU_DEPTH - PARA_PRECISION_BIT));
        deltaMvVerY = curDeltaMvVerY + ((istep*cSearchOffset[nDirect][3]) << (MAX_CU_DEPTH - PARA_PRECISION_BIT));


        xDeriveCPMV(pu, curShiftMv, deltaMvHorX, deltaMvHorY, deltaMvVerX, deltaMvVerY, baseCP, cpMV);
        Distortion tmCost = 0;
        tmCost += xGetBilateralMatchingErrorAffine(pu, cpMV, true);
#if !AFFINE_PARA_REFINEMENT_SEARCH_ENHANCE
        if (baseCP == 0)
        {
          localCostArray[nDirect] = tmCost;
        }
#endif
        if (tmCost < curBestCost)
        {
          nBestDirect = nDirect;
          curBestCost = tmCost;
          bestDeltaMvHorX = deltaMvHorX;
          bestDeltaMvHorY = deltaMvHorY;
          bestDeltaMvVerX = deltaMvVerX;
          bestDeltaMvVerY = deltaMvVerY;
        }
      }
#if !AFFINE_PARA_REFINEMENT_SEARCH_ENHANCE
      if (curBestCost > lastBestCost * TH_COST)
      {
        break;
      }
      if (baseCP == 0)
      {
        costCmp[0] = localCostArray[0] < localCostArray[4] ? -1 : (localCostArray[0] > localCostArray[4] ? 1 : 0);
        costCmp[1] = localCostArray[1] < localCostArray[5] ? -1 : (localCostArray[1] > localCostArray[5] ? 1 : 0);
        costCmp[2] = localCostArray[2] < localCostArray[6] ? -1 : (localCostArray[2] > localCostArray[6] ? 1 : 0);
        costCmp[3] = localCostArray[3] < localCostArray[7] ? -1 : (localCostArray[3] > localCostArray[7] ? 1 : 0);
      }
#endif
      if (nBestDirect == -1)
      {
        break;
      }
      int nStep = 3;
      nDirectStart = nBestDirect - nStep;
      nDirectEnd = nBestDirect + nStep;
#if !AFFINE_PARA_REFINEMENT_SEARCH_ENHANCE
      if (baseCP == 0 && (uiRound + 1) < maxSearchRounds)
      {
        int prevCenter = (nBestDirect + 4) & 0x7;
        localCostArray[prevCenter] = localCostArray[8];
        localCostArray[8] = localCostArray[nBestDirect];
      }
#endif
    }

    int mvx = 0, mvy = 0;
    if (baseCP == 0)
    {
      //fix top-left
      mvx = bestDeltaMvHorX * width;
      mvy = bestDeltaMvHorY * width;
      mvx >>= MAX_CU_DEPTH;
      mvy >>= MAX_CU_DEPTH;

      curShiftMv[0][1] += Mv(mvx, mvy);
      curShiftMv[1][1] -= Mv(mvx, mvy);

      mvx = bestDeltaMvVerX * height;
      mvy = bestDeltaMvVerY * height;
      mvx >>= MAX_CU_DEPTH;
      mvy >>= MAX_CU_DEPTH;

      curShiftMv[0][2] += Mv(mvx, mvy);
      curShiftMv[1][2] -= Mv(mvx, mvy);
    }
    else if (baseCP == 1)
    {
      //fix top-right

      mvx = -bestDeltaMvHorX * width;
      mvy = -bestDeltaMvHorY * width;
      mvx >>= MAX_CU_DEPTH;
      mvy >>= MAX_CU_DEPTH;

      curShiftMv[0][0] += Mv(mvx, mvy);
      curShiftMv[1][0] -= Mv(mvx, mvy);

      mvx = -bestDeltaMvHorX * width + bestDeltaMvVerX * height;
      mvy = -bestDeltaMvHorY * width + bestDeltaMvVerY * height;
      mvx >>= MAX_CU_DEPTH;
      mvy >>= MAX_CU_DEPTH;

      curShiftMv[0][2] += Mv(mvx, mvy);
      curShiftMv[1][2] -= Mv(mvx, mvy);
    }
    else if (baseCP == 2)
    {
      //fix bottom-left
      mvx = -bestDeltaMvVerX * height;
      mvy = -bestDeltaMvVerY * height;
      mvx >>= MAX_CU_DEPTH;
      mvy >>= MAX_CU_DEPTH;

      curShiftMv[0][0] += Mv(mvx, mvy);
      curShiftMv[1][0] -= Mv(mvx, mvy);

      mvx = -bestDeltaMvVerX * height + bestDeltaMvHorX * width;
      mvy = -bestDeltaMvVerY * height + bestDeltaMvHorY * width;
      mvx >>= MAX_CU_DEPTH;
      mvy >>= MAX_CU_DEPTH;

      curShiftMv[0][1] += Mv(mvx, mvy);
      curShiftMv[1][1] -= Mv(mvx, mvy);

    }
  }
  pu.mvAffiRefined[0][0] += curShiftMv[0][0];
  pu.mvAffiRefined[0][1] += curShiftMv[0][1];
  pu.mvAffiRefined[0][2] += curShiftMv[0][2];
  pu.mvAffiRefined[1][0] += curShiftMv[1][0];
  pu.mvAffiRefined[1][1] += curShiftMv[1][1];
  pu.mvAffiRefined[1][2] += curShiftMv[1][2];
  return curBestCost;
}
#endif

#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
void InterPrediction::bmAdaptiveAffineIntSearch(const PredictionUnit& pu, Mv(&mvOffsetL0)[2], Distortion& minCostL0, Mv(&mvOffsetL1)[2], Distortion& minCostL1)
{
  int iWidthExt  = m_bmSubBlkW + (AFFINE_DMVR_INT_SRCH_RANGE << 1);
  int iHeightExt = m_bmSubBlkH + (AFFINE_DMVR_INT_SRCH_RANGE << 1);
  int dstStride = iWidthExt;
  int searchCenterBufPos = AFFINE_DMVR_INT_SRCH_RANGE * dstStride + AFFINE_DMVR_INT_SRCH_RANGE;

  Distortion totalCostL0[2 * AFFINE_DMVR_INT_SRCH_RANGE + 1][2 * AFFINE_DMVR_INT_SRCH_RANGE + 1];
  Distortion totalCostL1[2 * AFFINE_DMVR_INT_SRCH_RANGE + 1][2 * AFFINE_DMVR_INT_SRCH_RANGE + 1];
  Mv mvInitial[2];
  Mv mvPreInterOffset = Mv((AFFINE_DMVR_INT_SRCH_RANGE << MV_FRACTIONAL_BITS_INTERNAL), (AFFINE_DMVR_INT_SRCH_RANGE << MV_FRACTIONAL_BITS_INTERNAL));

  bool useHadmard = true;
  DistParam cDistParam;
  cDistParam.applyWeight = false;
  cDistParam.useMR = false;
  int bmCostShift = 0;
  int bitDepth = pu.cu->slice->clpRng(COMPONENT_Y).bd;
#if FULL_NBIT
  if (useHadmard)
  {
    bmCostShift = 1;  // magic shift, benefit for early terminate
  }
  else
  {
#if JVET_AJ0237_INTERNAL_12BIT
    bmCostShift = bitDepth > 8 ? 2 : 0;
#else
    bmCostShift = bitDepth > 8 ? bitDepth - 8 : 0;
#endif
  }
#else
  bmCostShift = 0;
#endif

  Pel* pelBuffer[2] = { m_filteredBlock[3][REF_PIC_LIST_0][0] + searchCenterBufPos, m_filteredBlock[3][REF_PIC_LIST_1][0] + searchCenterBufPos };
  PelUnitBuf predBuf[2];
  predBuf[REF_PIC_LIST_0] = (PelUnitBuf(pu.chromaFormat, PelBuf(m_filteredBlock[3][REF_PIC_LIST_0][0], dstStride, iWidthExt, iHeightExt)));
  predBuf[REF_PIC_LIST_1] = (PelUnitBuf(pu.chromaFormat, PelBuf(m_filteredBlock[3][REF_PIC_LIST_1][0], dstStride, iWidthExt, iHeightExt)));

  for (int i = -AFFINE_DMVR_INT_SRCH_RANGE; i <= AFFINE_DMVR_INT_SRCH_RANGE; i++)
  {
    for (int j = -AFFINE_DMVR_INT_SRCH_RANGE; j <= AFFINE_DMVR_INT_SRCH_RANGE; j++)
    {
      totalCostL0[AFFINE_DMVR_INT_SRCH_RANGE + i][AFFINE_DMVR_INT_SRCH_RANGE + j] = (abs(i) + abs(j)) << 4;
      totalCostL1[AFFINE_DMVR_INT_SRCH_RANGE + i][AFFINE_DMVR_INT_SRCH_RANGE + j] = (abs(i) + abs(j)) << 4;
    }
  }

  PredictionUnit subPu = pu;
  Distortion costArrayL0[2 * AFFINE_DMVR_INT_SRCH_RANGE + 1][2 * AFFINE_DMVR_INT_SRCH_RANGE + 1];
  Distortion costArrayL1[2 * AFFINE_DMVR_INT_SRCH_RANGE + 1][2 * AFFINE_DMVR_INT_SRCH_RANGE + 1];

  for (std::vector<BMSubBlkInfo>::iterator it = m_bmSubBlkList.begin(); it != m_bmSubBlkList.end(); ++it)
  {
    subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, *it));
    for (int list = 0; list < 2; list++)
    {
      mvInitial[list] = it->m_mv[list];
      xBDMVRFillBlkPredPelBuffer(subPu, *m_bmRefPic[list], mvInitial[list] - mvPreInterOffset, predBuf[list], pu.cs->slice->clpRng(COMPONENT_Y)); //bi-linear interpolation
    }
    Distortion currSubBlkCost;
    Distortion bestSubBlkCostL0 = std::numeric_limits<Distortion>::max();
    Mv bestSubBlkDeltaMvL0;
    int iBestL0 = 0, jBestL0 = 0;
    Distortion bestSubBlkCostL1 = std::numeric_limits<Distortion>::max();
    Mv bestSubBlkDeltaMvL1;
    int iBestL1 = 0, jBestL1 = 0;
    for (int i = -AFFINE_DMVR_INT_SRCH_RANGE; i <= AFFINE_DMVR_INT_SRCH_RANGE; i++)
    {
      for (int j = -AFFINE_DMVR_INT_SRCH_RANGE; j <= AFFINE_DMVR_INT_SRCH_RANGE; j++)
      {
        int ofst = i * dstStride + j;
        PelBuf     currBuf[2];
        // set pointer to search L0
        if (pu.affBMDir == 0 || pu.affBMDir == 1)
        {
          currBuf[0] = PelBuf(pelBuffer[REF_PIC_LIST_0] + ofst, dstStride, m_bmSubBlkW, m_bmSubBlkH);
          currBuf[1] = PelBuf(pelBuffer[REF_PIC_LIST_1], dstStride, m_bmSubBlkW, m_bmSubBlkH);

          m_pcRdCost->setDistParam(cDistParam, currBuf[0], currBuf[1], bitDepth, COMPONENT_Y, useHadmard);
          currSubBlkCost = cDistParam.distFunc(cDistParam) >> bmCostShift;

          totalCostL0[AFFINE_DMVR_INT_SRCH_RANGE + i][AFFINE_DMVR_INT_SRCH_RANGE + j] += currSubBlkCost;

          costArrayL0[AFFINE_DMVR_INT_SRCH_RANGE + i][AFFINE_DMVR_INT_SRCH_RANGE + j] = currSubBlkCost;
          if (currSubBlkCost < bestSubBlkCostL0)
          {
            bestSubBlkCostL0 = currSubBlkCost;
            iBestL0 = i;
            jBestL0 = j;
          }
        }
        // set pointer to search L1
        if (pu.affBMDir == 0 || pu.affBMDir == 2)
        {
          currBuf[0] = PelBuf(pelBuffer[REF_PIC_LIST_0], dstStride, m_bmSubBlkW, m_bmSubBlkH);
          currBuf[1] = PelBuf(pelBuffer[REF_PIC_LIST_1] + ofst, dstStride, m_bmSubBlkW, m_bmSubBlkH);

          m_pcRdCost->setDistParam(cDistParam, currBuf[0], currBuf[1], bitDepth, COMPONENT_Y, useHadmard);
          currSubBlkCost = cDistParam.distFunc(cDistParam) >> bmCostShift;

          totalCostL1[AFFINE_DMVR_INT_SRCH_RANGE + i][AFFINE_DMVR_INT_SRCH_RANGE + j] += currSubBlkCost;

          costArrayL1[AFFINE_DMVR_INT_SRCH_RANGE + i][AFFINE_DMVR_INT_SRCH_RANGE + j] = currSubBlkCost;
          if (currSubBlkCost < bestSubBlkCostL1)
          {
            bestSubBlkCostL1 = currSubBlkCost;
            iBestL1 = i;
            jBestL1 = j;
          }
        }
      }
    }
    // Hpel refine for RMVF for L0
    if (pu.affBMDir == 0 || pu.affBMDir == 1)
    {
      bestSubBlkDeltaMvL0.set(jBestL0 << MV_FRACTIONAL_BITS_INTERNAL, iBestL0 << MV_FRACTIONAL_BITS_INTERNAL);
      if (abs(iBestL0) != AFFINE_DMVR_INT_SRCH_RANGE && abs(jBestL0) != AFFINE_DMVR_INT_SRCH_RANGE)
      {
        uint64_t sadbuffer[5];
        int32_t tempDeltaMv[2] = { 0,0 };
        iBestL0 += AFFINE_DMVR_INT_SRCH_RANGE;
        jBestL0 += AFFINE_DMVR_INT_SRCH_RANGE;
        sadbuffer[0] = costArrayL0[iBestL0][jBestL0];
        sadbuffer[1] = costArrayL0[iBestL0][jBestL0 - 1];
        sadbuffer[2] = costArrayL0[iBestL0 - 1][jBestL0];
        sadbuffer[3] = costArrayL0[iBestL0][jBestL0 + 1];
        sadbuffer[4] = costArrayL0[iBestL0 + 1][jBestL0];
        xSubPelErrorSrfc(sadbuffer, tempDeltaMv);
        bestSubBlkDeltaMvL0 += Mv(tempDeltaMv[0], tempDeltaMv[1]);
      }
      it->m_mvRefineL0[0] = mvInitial[0] + bestSubBlkDeltaMvL0;
      it->m_mvRefineL0[1] = mvInitial[1];
    }
    // Hpel refine for RMVF for L1
    if (pu.affBMDir == 0 || pu.affBMDir == 2)
    {
      bestSubBlkDeltaMvL1.set(jBestL1 << MV_FRACTIONAL_BITS_INTERNAL, iBestL1 << MV_FRACTIONAL_BITS_INTERNAL);
      if (abs(iBestL1) != AFFINE_DMVR_INT_SRCH_RANGE && abs(jBestL1) != AFFINE_DMVR_INT_SRCH_RANGE)
      {
        uint64_t sadbuffer[5];
        int32_t tempDeltaMv[2] = { 0,0 };
        iBestL1 += AFFINE_DMVR_INT_SRCH_RANGE;
        jBestL1 += AFFINE_DMVR_INT_SRCH_RANGE;
        sadbuffer[0] = costArrayL1[iBestL1][jBestL1];
        sadbuffer[1] = costArrayL1[iBestL1][jBestL1 - 1];
        sadbuffer[2] = costArrayL1[iBestL1 - 1][jBestL1];
        sadbuffer[3] = costArrayL1[iBestL1][jBestL1 + 1];
        sadbuffer[4] = costArrayL1[iBestL1 + 1][jBestL1];
        xSubPelErrorSrfc(sadbuffer, tempDeltaMv);
        bestSubBlkDeltaMvL1 += Mv(tempDeltaMv[0], tempDeltaMv[1]);
      }
      it->m_mvRefineL1[1] = mvInitial[1] + bestSubBlkDeltaMvL1;
      it->m_mvRefineL1[0] = mvInitial[0];
    }
  }

  int iBestL0 = 0, jBestL0 = 0;
  int iBestL1 = 0, jBestL1 = 0;

  for (int i = -AFFINE_DMVR_INT_SRCH_RANGE; i <= AFFINE_DMVR_INT_SRCH_RANGE; i++)
  {
    for (int j = -AFFINE_DMVR_INT_SRCH_RANGE; j <= AFFINE_DMVR_INT_SRCH_RANGE; j++)
    {
      if (pu.affBMDir == 0 || pu.affBMDir == 1)
      {
        if (totalCostL0[AFFINE_DMVR_INT_SRCH_RANGE + i][AFFINE_DMVR_INT_SRCH_RANGE + j] < minCostL0)
        {
          minCostL0 = totalCostL0[AFFINE_DMVR_INT_SRCH_RANGE + i][AFFINE_DMVR_INT_SRCH_RANGE + j];
          mvOffsetL0[REF_PIC_LIST_0].set(j << MV_FRACTIONAL_BITS_INTERNAL, i << MV_FRACTIONAL_BITS_INTERNAL);
          iBestL0 = i;
          jBestL0 = j;
        }
      }
      if (pu.affBMDir == 0 || pu.affBMDir == 2)
      {
        if (totalCostL1[AFFINE_DMVR_INT_SRCH_RANGE + i][AFFINE_DMVR_INT_SRCH_RANGE + j] < minCostL1)
        {
          minCostL1 = totalCostL1[AFFINE_DMVR_INT_SRCH_RANGE + i][AFFINE_DMVR_INT_SRCH_RANGE + j];
          mvOffsetL1[REF_PIC_LIST_1].set(j << MV_FRACTIONAL_BITS_INTERNAL, i << MV_FRACTIONAL_BITS_INTERNAL);
          iBestL1 = i;
          jBestL1 = j;
        }
      }
    }
  }

  minCostL0 -= ((abs(iBestL0) + abs(jBestL0)) << 4);
  minCostL1 -= ((abs(iBestL1) + abs(jBestL1)) << 4);
  mvOffsetL1[REF_PIC_LIST_0] = Mv(0, 0);
  mvOffsetL0[REF_PIC_LIST_1] = Mv(0, 0);
}
void InterPrediction::bmAdaptiveAffineHPelSearch(const PredictionUnit& pu, Mv(&curBestMv)[2], Distortion& minCost, Distortion localCostArray[9], RefPicList refList)
{
  static const Mv   cSearchOffset[8] = { Mv(-1 , 1) , Mv(0 , 1) , Mv(1 ,  1) , Mv(1 ,  0) , Mv(1 , -1) , Mv(0 , -1) , Mv(-1 , -1) , Mv(-1 , 0) };
  int  nDirectStart = 0;
  int  nDirectEnd = 7;
  const int  nDirectRounding = 8;
  const int  nDirectMask = 0x07;

  minCost += getDecoderSideDerivedMvCost(Mv(0, 0), curBestMv[refList], AFFINE_DMVR_SEARCH_RANGE + 1, DECODER_SIDE_MV_WEIGHT);

  int maxSearchRounds = 2;
  int searchStepShift = MV_FRACTIONAL_BITS_INTERNAL - 1;

  for (uint32_t uiRound = 0; uiRound < maxSearchRounds; uiRound++)
  {
    int nBestDirect = -1;
    Mv  mvCurCenter[2] = { curBestMv[0], curBestMv[1] };

    for (int nIdx = nDirectStart; nIdx <= nDirectEnd; nIdx++)
    {
      int nDirect = (nIdx + nDirectRounding) & nDirectMask;

      Mv mvOffset(cSearchOffset[nDirect].getHor() << searchStepShift, cSearchOffset[nDirect].getVer() << searchStepShift);

      if (uiRound > 0)
      {
        if ((nDirect % 2) == 0)
        {
          continue;
        }
      }
      Mv mvCand[2];
      if (refList == REF_PIC_LIST_0)
      {
        mvCand[0] = mvCurCenter[0] + mvOffset;
        mvCand[1] = mvCurCenter[1];
      }
      else if (refList == REF_PIC_LIST_1)
      {
        mvCand[1] = mvCurCenter[1] + mvOffset;
        mvCand[0] = mvCurCenter[0];
      }
      Distortion tmCost = getDecoderSideDerivedMvCost(Mv(0, 0), mvCand[refList], AFFINE_DMVR_SEARCH_RANGE + 1, DECODER_SIDE_MV_WEIGHT);

      bool skipOtherRef = uiRound || nIdx != nDirectStart;
      if (tmCost > minCost)
      {
        localCostArray[nDirect] = 2 * tmCost;
        if (!skipOtherRef)
        {
          xGetBilateralMatchingErrorAdaptiveAffine(pu, mvCand, refList, skipOtherRef);
        }
        continue;
      }
      tmCost += xGetBilateralMatchingErrorAdaptiveAffine(pu, mvCand, refList, skipOtherRef);

      localCostArray[nDirect] = tmCost;

      if (tmCost < minCost)
      {
        if (!uiRound)
        {
          nBestDirect = nDirect;
        }
        minCost = tmCost;
        curBestMv[0] = mvCand[0];
        curBestMv[1] = mvCand[1];
      }
    }
    if (nBestDirect == -1)
    {
      break;
    }

    int nStep = 2 - (nBestDirect & 0x01);
    nDirectStart = nBestDirect - nStep;
    nDirectEnd = nBestDirect + nStep;

    if ((uiRound + 1) < maxSearchRounds)
    {
      xBDMVRUpdateSquareSearchCostLog(localCostArray, nBestDirect);
    }
  }
  minCost -= getDecoderSideDerivedMvCost(Mv(0, 0), curBestMv[refList], AFFINE_DMVR_SEARCH_RANGE + 1, DECODER_SIDE_MV_WEIGHT);
}
Distortion InterPrediction::xGetBilateralMatchingErrorAdaptiveAffine(const PredictionUnit& pu, Mv(&mvOffset)[2], RefPicList refList, bool skipOtherRef)
{
  ptrdiff_t refStride = m_bmRefBuf[0].stride;
  CHECK(refStride != m_bmRefBuf[1].stride,  "refStride != m_bmRefBuf[1].stride");
  ptrdiff_t dstStride = m_dmvrInitialPred[0].stride;
  CHECK(dstStride != m_dmvrInitialPred[1].stride, "dstStride != m_dmvrInitialPred[1].stride");

  Pel* dst[2] = { m_dmvrInitialPred[0].buf, m_dmvrInitialPred[1].buf };

  const int initPosX = m_bmSubBlkList.begin()->getX();
  const int initPosY = m_bmSubBlkList.begin()->getY();

  int iMvScaleTmpHor, iMvScaleTmpVer;

  Distortion cost = 0;
  for (std::vector<BMSubBlkInfo>::iterator it = m_bmSubBlkList.begin(); it != m_bmSubBlkList.end(); ++it)
  {
    const ptrdiff_t offset = it->getX() - initPosX + (it->getY() - initPosY) * dstStride;
    for (int i = 0; i < 2; i++)
    {
      if (skipOtherRef && (i != refList))
      {
        continue;
      }
      Mv mv = it->m_mv[i] + mvOffset[i];

      clipMv(mv, pu.lumaPos(), pu.lumaSize(), *pu.cs->sps, *pu.cs->pps);
      iMvScaleTmpHor = mv.getHor();
      iMvScaleTmpVer = mv.getVer();

      int xFrac, yFrac, xInt, yInt;

      xInt = iMvScaleTmpHor >> 4;
      xFrac = iMvScaleTmpHor & 15;
      yInt = iMvScaleTmpVer >> 4;
      yFrac = iMvScaleTmpVer & 15;

      const Pel* ref = m_bmRefBuf[i].buf + xInt + it->x + (yInt + it->y) * refStride;
      Pel* ptDst = &dst[i][offset];
      if (yFrac == 0)
      {
        m_if.filterHor(COMPONENT_Y, ref, refStride, ptDst, dstStride, m_bmSubBlkW, m_bmSubBlkH, xFrac, false, m_bmClpRng, InterpolationFilter::Filter::DMVR);
      }
      else if (xFrac == 0)
      {
        m_if.filterVer(COMPONENT_Y, ref, refStride, ptDst, dstStride, m_bmSubBlkW, m_bmSubBlkH, yFrac, true, false, m_bmClpRng, InterpolationFilter::Filter::DMVR);
      }
      else
      {
        m_if.filterHor(COMPONENT_Y, ref - m_bmInterpolationHOfst, refStride, m_bmInterpolationTmpBuf.buf, m_bmInterpolationTmpBuf.stride, m_bmSubBlkW, m_bmSubBlkH + m_bmFilterSize - 1, xFrac, false, m_bmClpRng, InterpolationFilter::Filter::DMVR);
        JVET_J0090_SET_CACHE_ENABLE(false);
        m_if.filterVer(COMPONENT_Y, m_bmInterpolationTmpBuf.buf + m_bmInterpolationVOfst, m_bmInterpolationTmpBuf.stride, ptDst, dstStride, m_bmSubBlkW, m_bmSubBlkH, yFrac, false, false, m_bmClpRng, InterpolationFilter::Filter::DMVR);
        JVET_J0090_SET_CACHE_ENABLE(true);
      }
    }
  }
  cost = (m_bmDistParam.distFunc(m_bmDistParam) >> m_bmCostShift);
  return cost;
}
bool InterPrediction::bmAdaptiveAffineRegression(PredictionUnit& pu, Distortion& minCost, RefPicList refList)
{
  std::vector<RMVFInfo> mvInfoVec[2];
  for (std::vector<BMSubBlkInfo>::iterator it = m_bmSubBlkList.begin(); it != m_bmSubBlkList.end(); ++it)
  {
    Position mvPos = Position(it->m_cXInPU, it->m_cYInPU);
    if (refList == REF_PIC_LIST_0)
    {
      mvInfoVec[0].push_back(RMVFInfo(it->m_mvRefineL0[0], mvPos, -1));
    }
    else if (refList == REF_PIC_LIST_1)
    {
      mvInfoVec[1].push_back(RMVFInfo(it->m_mvRefineL1[1], mvPos, -1));
    }
  }

  Mv mvAffieRMVF[2][3];
  for (int list = 0; list < 2; list++)
  {
    if (list == refList)
    {
      PU::deriveAffineCandFromMvField(Position(0, 0), pu.lwidth(), pu.lheight(), mvInfoVec[list], mvAffieRMVF[list]);
    }
    else
    {
      mvAffieRMVF[list][0] = pu.mvAffi[list][0];
      mvAffieRMVF[list][1] = pu.mvAffi[list][1];
      if (pu.cu->affineType == AffineModel::_4_PARAMS)
      {
        int deltaMvHorX, deltaMvHorY, deltaMvVerX, deltaMvVerY;

        deltaMvHorX = (mvAffieRMVF[list][1] - mvAffieRMVF[list][0]).getHor() << (MAX_CU_DEPTH - floorLog2(pu.lumaSize().width));
        deltaMvHorY = (mvAffieRMVF[list][1] - mvAffieRMVF[list][0]).getVer() << (MAX_CU_DEPTH - floorLog2(pu.lumaSize().width));
        deltaMvVerX = -deltaMvHorY;
        deltaMvVerY = deltaMvHorX;

        int iMvScaleTmpHor, iMvScaleTmpVer;
        int iMvScaleTmpHor0 = mvAffieRMVF[list][0].getHor() << MAX_CU_DEPTH;
        int iMvScaleTmpVer0 = mvAffieRMVF[list][0].getVer() << MAX_CU_DEPTH;
        Mv mv;
        iMvScaleTmpHor = iMvScaleTmpHor0 + deltaMvVerX * pu.lumaSize().height;
        iMvScaleTmpVer = iMvScaleTmpVer0 + deltaMvVerY * pu.lumaSize().height;
        mv = Mv(iMvScaleTmpHor, iMvScaleTmpVer);
        mv >>= MAX_CU_DEPTH;
        clipMv(mv, pu.lumaPos(), pu.lumaSize(), *pu.cs->sps, *pu.cs->pps);
        pu.mvAffi[list][2] = mv;
      }
      mvAffieRMVF[list][2] = pu.mvAffi[list][2];
    }
  }

  auto savedAffineType = pu.cu->affineType;
  pu.cu->affineType = AffineModel::_6_PARAMS;
  Distortion tmCost = xGetBilateralMatchingErrorAffine(pu, mvAffieRMVF, true);
  if (tmCost < minCost)
  {
    for (int cpmvIdx = 0; cpmvIdx < 3; cpmvIdx++)
    {
      pu.mvAffi[0][cpmvIdx] = mvAffieRMVF[0][cpmvIdx];
      pu.mvAffi[1][cpmvIdx] = mvAffieRMVF[1][cpmvIdx];
    }

    minCost = tmCost;
    return true;
  }
  else
  {
    pu.cu->affineType = savedAffineType;
    return false;
  }
}
#endif

#if AFFINE_DMVR
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
void InterPrediction::xProcessDMVR4Affine(PredictionUnit& pu, const ClpRngs& clpRngs, int mergeIdx)
#else
void InterPrediction::xProcessDMVR4Affine(PredictionUnit& pu, const ClpRngs& clpRngs)
#endif
{
  int width = pu.Y().width;
  int height = pu.Y().height;
  int deltaMvHorX[2], deltaMvHorY[2], deltaMvVerX[2], deltaMvVerY[2];
  int mvScaleHor[2];
  int mvScaleVer[2];
  int blockWidth[2] = { 4, 4 };
  int blockHeight[2] = { 4, 4 };
  int minSbW = width > 16 ? 8 : 4;
  int minSbH = height > 16 ? 8 : 4;
  blockWidth[0] = blockWidth[1] = minSbW;
  blockHeight[0] = blockHeight[1] = minSbH;
  for (int i = 0; i < 2; i++)
  {
    deltaMvHorX[i] = (pu.mvAffi[i][1] - pu.mvAffi[i][0]).getHor() << (MAX_CU_DEPTH - floorLog2(width));
    deltaMvHorY[i] = (pu.mvAffi[i][1] - pu.mvAffi[i][0]).getVer() << (MAX_CU_DEPTH - floorLog2(width));
    if (pu.cu->affineType == AffineModel::_6_PARAMS)
    {
      deltaMvVerX[i] = (pu.mvAffi[i][2] - pu.mvAffi[i][0]).getHor() << (MAX_CU_DEPTH - floorLog2(height));
      deltaMvVerY[i] = (pu.mvAffi[i][2] - pu.mvAffi[i][0]).getVer() << (MAX_CU_DEPTH - floorLog2(height));
    }
    else
    {
      deltaMvVerX[i] = -deltaMvHorY[i];
      deltaMvVerY[i] = deltaMvHorX[i];
    }
    mvScaleHor[i] = pu.mvAffi[i][0].getHor() << MAX_CU_DEPTH;
    mvScaleVer[i] = pu.mvAffi[i][0].getVer() << MAX_CU_DEPTH;
    blockWidth[i] = PU::deriveAffineSubBlkSize(width, blockWidth[i], deltaMvHorX[i], deltaMvHorY[i], MAX_CU_DEPTH);
    blockHeight[i] = PU::deriveAffineSubBlkSize(height, blockHeight[i], deltaMvVerX[i], deltaMvVerY[i], MAX_CU_DEPTH);
  }

  const int dx = std::min(blockWidth[0], blockWidth[1]);
  const int dy = std::min(blockHeight[0], blockHeight[1]);

  const Position puPos = pu.lumaPos();

  int bd = pu.cs->slice->getClpRngs().comp[COMPONENT_Y].bd;

#if MULTI_PASS_DMVR_EXTENSION
  const bool useMR = (pu.cu->bcwIdx != BCW_DEFAULT) ? true : false;
#endif

#if JVET_J0090_MEMORY_BANDWITH_MEASURE
  JVET_J0090_SET_CACHE_ENABLE(true);
  /*Always High Precision*/
  int mvShift = MV_FRACTIONAL_BITS_INTERNAL;

  for (int k = 0; k < NUM_REF_PIC_LIST_01; k++)
  {
    RefPicList refId = (RefPicList)k;
    const Picture* refPic = pu.cu->slice->getRefPic(refId, pu.refIdx[refId]);
    for (int compID = 0; compID < MAX_NUM_COMPONENT; compID++)
    {
      Mv cMv = pu.mv[refId];
      int mvshiftTemp = mvShift + getComponentScaleX((ComponentID)compID, pu.chromaFormat);
      int filtersize = (compID == (COMPONENT_Y)) ? NTAPS_LUMA : NTAPS_CHROMA;
      cMv += Mv(-(((filtersize >> 1) - 1) << mvshiftTemp), -(((filtersize >> 1) - 1) << mvshiftTemp));
      bool wrapRef = false;
      if (pu.cs->pps->getWrapAroundEnabledFlag())
      {
        wrapRef = wrapClipMv(cMv, pu.blocks[0].pos(), pu.blocks[0].size(), pu.cs->sps, pu.cs->pps);
      }
      else
      {
        clipMv(cMv, pu.lumaPos(), pu.lumaSize(), *pu.cs->sps, *pu.cs->pps);
      }

      int width = pcYuvDst.bufs[compID].width + (filtersize - 1);
      int height = pcYuvDst.bufs[compID].height + (filtersize - 1);

      CPelBuf refBuf;
      Position recOffset = pu.blocks[compID].pos().offset(cMv.getHor() >> mvshiftTemp, cMv.getVer() >> mvshiftTemp);
      refBuf = refPic->getRecoBuf(CompArea((ComponentID)compID, pu.chromaFormat, recOffset, pu.blocks[compID].size()), wrapRef);

      JVET_J0090_SET_REF_PICTURE(refPic, (ComponentID)compID);
      for (int row = 0; row < height; row++)
      {
        for (int col = 0; col < width; col++)
        {
          JVET_J0090_CACHE_ACCESS(((Pel*)refBuf.buf) + row * refBuf.stride + col, __FILE__, __LINE__);
        }
      }
    }
  }
  JVET_J0090_SET_CACHE_ENABLE(false);
#endif

  PredictionUnit  subPu = pu;
  subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(puPos.x, puPos.y, dx, dy)));

  PelUnitBuf srcPred[NUM_REF_PIC_LIST_01];

  for (const auto l : { REF_PIC_LIST_0, REF_PIC_LIST_1 })
  {
    // point mc buffer to centre point to avoid multiplication to reach each iteration to the begining
    m_dmvrInitialPred[l] = PelBuf(m_yuvPredTempDmvr[l], dx + DMVR_SPAN - 1, dy + DMVR_SPAN - 1);
    m_yuvRefBufDmvr[l] = !isChromaEnabled(pu.chromaFormat)
      ? PelUnitBuf(pu.chromaFormat, PelBuf(m_refSamplesDmvr[l][COMPONENT_Y], pu.Y()))
      : PelUnitBuf(pu.chromaFormat, PelBuf(m_refSamplesDmvr[l][COMPONENT_Y], pu.Y()),
        PelBuf(m_refSamplesDmvr[l][COMPONENT_Cb], pu.Cb()),
        PelBuf(m_refSamplesDmvr[l][COMPONENT_Cr], pu.Cr()));
    m_yuvRefBufDmvr[l] = m_yuvRefBufDmvr[l].subBuf(UnitAreaRelative(pu, subPu));
    // stride is set in xDmvrPrefetch()

    srcPred[l] = !isChromaEnabled(pu.chromaFormat)
      ? PelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[l][COMPONENT_Y], pu.Y()))
      : PelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[l][COMPONENT_Y], pu.Y()),
        PelBuf(m_acYuvPred[l][COMPONENT_Cb], pu.Cb()),
        PelBuf(m_acYuvPred[l][COMPONENT_Cr], pu.Cr()));
    srcPred[l] = srcPred[l].subBuf(UnitAreaRelative(pu, subPu));
  }

  int mvScaleTmpHor[2];
  int mvScaleTmpVer[2];
  for (int list = 0; list < 2; list++)
  {
    mvScaleHor[list] = mvScaleHor[list] + deltaMvHorX[list] * (dx >> 1) + deltaMvVerX[list] * (dy >> 1);
    mvScaleVer[list] = mvScaleVer[list] + deltaMvHorY[list] * (dx >> 1) + deltaMvVerY[list] * (dy >> 1);
  }
  std::array<DmvrDist, DMVR_AREA> sadsTotal;
  sadsTotal.fill(0);
  std::vector<RMVFInfo> mvInfoVec[2];
  for (int yStart = 0; yStart < pu.lumaSize().height; yStart += dy)
  {
    for (int xStart = 0; xStart < pu.lumaSize().width; xStart += dx)
    {
      const int x = puPos.x + xStart;
      const int y = puPos.y + yStart;

      // derive subblock MV 
      Mv currMv[2];
      for (int list = 0; list < 2; list++)
      {
        mvScaleTmpHor[list] = mvScaleHor[list] + deltaMvHorX[list] * (xStart + (dx >> 1)) + deltaMvVerX[list] * (yStart + (dy >> 1));
        mvScaleTmpVer[list] = mvScaleVer[list] + deltaMvHorY[list] * (xStart + (dx >> 1)) + deltaMvVerY[list] * (yStart + (dy >> 1));
        currMv[list].set(mvScaleTmpHor[list], mvScaleTmpVer[list]);
        currMv[list] >>= MAX_CU_DEPTH;
        currMv[list].clipToStorageBitDepth();
      }
      subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(x, y, dx, dy)));
      subPu.mv[REF_PIC_LIST_0] = currMv[0];
      subPu.mv[REF_PIC_LIST_1] = currMv[1];

      xDmvrPrefetch(subPu, true);

      xDmvrInitialMc(subPu, clpRngs);


      std::array<DmvrDist, DMVR_AREA> sads;
      sads.fill(UNDEFINED_DMVR_DIST);
      DmvrDist* sadPtr = &sads[sads.size() / 2];

      DmvrDist minCost = xDmvrCost(clpRngs.comp[COMPONENT_Y].bd, Mv(), dx, dy
#if MULTI_PASS_DMVR_EXTENSION
        , useMR
#endif
      );
      minCost -= minCost >> 2;
      sadPtr[0] = minCost;

      Mv deltaMv;
      xDmvrIntegerRefine(bd, minCost, deltaMv, sadPtr, dx, dy
#if MULTI_PASS_DMVR_EXTENSION
        , useMR
#endif
      );
      for (int i = 0; i < sadsTotal.size(); i++)
      {
        sadsTotal[i] += sads[i];
      }
      const bool doSubpelRefine = deltaMv.getAbsHor() != DMVR_RANGE && deltaMv.getAbsVer() != DMVR_RANGE;

      sadPtr += deltaMv.ver * DMVR_SPAN + deltaMv.hor;
      deltaMv.changePrecision(MvPrecision::ONE, MvPrecision::INTERNAL);

      if (doSubpelRefine)
      {
        deltaMv += xDmvrSubpelRefine(sadPtr);
      }
      Position mvPos = Position(xStart + (dx >> 1), yStart + (dy >> 1));
      mvInfoVec[0].push_back(RMVFInfo(currMv[0] + deltaMv, mvPos, -1));
      mvInfoVec[1].push_back(RMVFInfo(currMv[1] - deltaMv, mvPos, -1));
    }
  }
  DmvrDist minDist = MAX_INT;
  Mv bestDeltaMv;
  for (int i = 0; i < sadsTotal.size(); i++)
  {
    if (sadsTotal[i] < minDist)
    {
      minDist = sadsTotal[i];
      bestDeltaMv = m_dmvrSearchOffsets[i];
    }
  }

  // subpel mv derivation
  {
    DmvrDist* sadPtr = &sadsTotal[sadsTotal.size() / 2];
    sadPtr += bestDeltaMv.ver * DMVR_SPAN + bestDeltaMv.hor;
    const bool doSubpelRefine = bestDeltaMv.getAbsHor() != DMVR_RANGE && bestDeltaMv.getAbsVer() != DMVR_RANGE;

    bestDeltaMv.changePrecision(MvPrecision::ONE, MvPrecision::INTERNAL);

    if (doSubpelRefine)
    {
      bestDeltaMv += xDmvrSubpelRefine(sadPtr);
    }
  }

  for (int idx = 0; idx < 3; idx++)
  {
    pu.mvAffiRefined[0][idx] = pu.mvAffi[0][idx] + bestDeltaMv;
    pu.mvAffiRefined[1][idx] = pu.mvAffi[1][idx] - bestDeltaMv;
  }

  auto savedAffineType = pu.cu->affineType;
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
  xBmAffineInit(pu, mergeIdx);
#else
  xBmAffineInit(pu);
#endif
  DmvrDist currCost = xGetBilateralMatchingErrorAffine(pu, pu.mvAffiRefined, true);
  Mv mvAffReg[2][3];
  for (int list = 0; list < 2; list++)
  {
    PU::deriveAffineCandFromMvField(Position(0, 0), pu.lwidth(), pu.lheight(), mvInfoVec[list], mvAffReg[list]);
  }
  pu.cu->affineType = AffineModel::_6_PARAMS;
  DmvrDist regCost = xGetBilateralMatchingErrorAffine(pu, mvAffReg, true);
  if (regCost < currCost)
  {
    currCost = regCost;
    for (int idx = 0; idx < 3; idx++)
    {
      pu.mvAffiRefined[0][idx] = mvAffReg[0][idx];
      pu.mvAffiRefined[1][idx] = mvAffReg[1][idx];
    }
  }
  else
  {
    pu.cu->affineType = savedAffineType;
  }
  if (m_bmSubBlkList.size() <= 2)
  {
    currCost = xGetBilateralMatchingErrorAffine(pu, pu.mvAffiRefined, true);
  }
  if (currCost >= pu.lumaSize().area())
  {
    bmAffineCpmvSearch(pu, currCost);
  }
  DmvrDist minCost = std::min(currCost, regCost);
  const int  lumaArea = pu.lumaSize().area();
#if JVET_AJ0237_INTERNAL_12BIT
  const bool isTooSmallDist = minCost < lumaArea * m_dmvrCostLambda;
#else
  const bool isTooSmallDist = minCost < lumaArea;
#endif
  if (!isTooSmallDist  &&  pu.lwidth() > m_bmSubBlkW && pu.lheight() > m_bmSubBlkH  && PU::checkBDMVRCpmvRefinementPuUsage(pu))
  {
    minCost = (DmvrDist)xBDMVRMv6ParameterSearchAffine(minCost, pu);
    pu.cu->affineType = AffineModel::_6_PARAMS;
  }
}
void InterPrediction::bmAffineCpmvSearch(PredictionUnit& pu, DmvrDist& minCost)
{
  std::vector<Mv> cpmv2Test[2][3];

  bool add = true;
  for (int cpmvIdx = 0; cpmvIdx < (pu.cu->affineType == AffineModel::_6_PARAMS ? 3 : 2); cpmvIdx++)
  {
    cpmv2Test[0][cpmvIdx].push_back(pu.mvAffiRefined[0][cpmvIdx]);
    cpmv2Test[1][cpmvIdx].push_back(pu.mvAffiRefined[1][cpmvIdx]);
  }

  const int width = pu.lwidth();
  const int height = pu.lheight();
  const int halfW = width >> 1;
  const int halfH = height >> 1;
  const int sbBlkSize = 8;
  const int dx = std::min<int>(halfW, sbBlkSize);
  const int dy = std::min<int>(halfH, sbBlkSize);
  const int halfDx = dx >> 1;
  const int halfDy = dy >> 1;
  PredictionUnit subPu = pu;

#if MULTI_PASS_DMVR_EXTENSION
  const bool useMR = (pu.cu->bcwIdx != BCW_DEFAULT) ? true : false;
#endif

  // center position for conner blocks
  Position blkPos[3] = { pu.lumaPos(), pu.lumaPos().offset(width, 0), pu.lumaPos().offset(0, height) };

  Mv mvInitial_PU[2], mvFinal_PU[2];
  Mv mvAffiBest[2][3];
  bool update = false;

  for (int cpmvIdx = 0; cpmvIdx < (pu.cu->affineType == AffineModel::_6_PARAMS ? 3 : 2); cpmvIdx++)
  {
    subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(blkPos[cpmvIdx].x - halfDx, blkPos[cpmvIdx].y - halfDy, dx, dy)));

    mvInitial_PU[0] = mvFinal_PU[0] = pu.mvAffiRefined[0][cpmvIdx];
    mvInitial_PU[1] = mvFinal_PU[1] = pu.mvAffiRefined[1][cpmvIdx];

    Distortion subPuMinCost = std::numeric_limits<Distortion>::max();
    subPuMinCost = xBDMVRMvSquareSearch<false>(mvFinal_PU, subPuMinCost, subPu, mvInitial_PU, 3, MV_FRACTIONAL_BITS_INTERNAL,
#if MULTI_PASS_DMVR_EXTENSION
      useMR,
#else
      false,
#endif
      true);
    if (subPuMinCost > 0)
    {
      subPuMinCost = xBDMVRMvSquareSearch<true>(mvFinal_PU, subPuMinCost, subPu, mvInitial_PU, 2, MV_FRACTIONAL_BITS_INTERNAL - 1,
#if MULTI_PASS_DMVR_EXTENSION
        useMR,
#else
        false,
#endif
        true);
    }

    add = true;
    for (int i = 0; i < cpmv2Test[0][cpmvIdx].size(); i++)
    {
      if (mvFinal_PU[0] == cpmv2Test[0][cpmvIdx][i] && mvFinal_PU[1] == cpmv2Test[1][cpmvIdx][i])
      {
        add = false;
        break;
      }
    }
    if (add)
    {
      cpmv2Test[0][cpmvIdx].push_back(mvFinal_PU[0]);
      cpmv2Test[1][cpmvIdx].push_back(mvFinal_PU[1]);
    }
  }

  Mv mvAffi[2][3];
  for (int cand0 = 0; cand0 < cpmv2Test[0][0].size(); cand0++)
  {
    for (int cand1 = 0; cand1 < cpmv2Test[0][1].size(); cand1++)
    {
      for (int cand2 = 0; cand2 < (pu.cu->affineType == AffineModel::_6_PARAMS ? cpmv2Test[0][2].size() : 1); cand2++)
      {
        if (cand0 == 0 && cand1 == 0 && cand2 == 0)
        {
          continue;
        }

        mvAffi[0][0] = cpmv2Test[0][0][cand0];
        mvAffi[1][0] = cpmv2Test[1][0][cand0];

        mvAffi[0][1] = cpmv2Test[0][1][cand1];
        mvAffi[1][1] = cpmv2Test[1][1][cand1];
        if (pu.cu->affineType == AffineModel::_6_PARAMS)
        {
          mvAffi[0][2] = cpmv2Test[0][2][cand2];
          mvAffi[1][2] = cpmv2Test[1][2][cand2];
        }

        DmvrDist tmCost = xGetBilateralMatchingErrorAffine(pu, mvAffi);
        if (tmCost < minCost)
        {
          update = true;
          minCost = tmCost;
          for (int cpmvIdx = 0; cpmvIdx < 3; cpmvIdx++)
          {
            mvAffiBest[0][cpmvIdx] = mvAffi[0][cpmvIdx];
            mvAffiBest[1][cpmvIdx] = mvAffi[1][cpmvIdx];
          }
        }
      }
    }
  }

  if (update)
  {
    for (int cpmvIdx = 0; cpmvIdx < 3; cpmvIdx++)
    {
      pu.mvAffiRefined[0][cpmvIdx] = mvAffiBest[0][cpmvIdx];
      pu.mvAffiRefined[1][cpmvIdx] = mvAffiBest[1][cpmvIdx];
    }
  }
}
#endif
#if JVET_J0090_MEMORY_BANDWITH_MEASURE
void InterPrediction::cacheAssign( CacheModel *cache )
{
  m_cacheModel = cache;
  m_if.cacheAssign( cache );
  m_if.initInterpolationFilter( !cache->isCacheEnable() );
}
#endif

#if IBC_ARMC_TM || JVET_AA0061_IBC_MBVD
bool InterPrediction::xARMCGetCurBlkTemplate(PredictionUnit& pu, int nCurBlkWidth, int nCurBlkHeight)
{
  m_bARMCTemplateAvailabe[0] = xARMCIsTopTempAvailable(pu);
  m_bARMCTemplateAvailabe[1] = xARMCIsLeftTempAvailable(pu);

  if (!m_bARMCTemplateAvailabe[0] && !m_bARMCTemplateAvailabe[1])
  {
    return false;
  }

  const Picture& currPic = *pu.cs->picture;
  const CPelBuf recBuf = currPic.getRecoBuf(pu.cs->picture->blocks[COMPONENT_Y]);
  std::vector<Pel>& invLUT = m_pcReshape->getInvLUT();

  if (m_bARMCTemplateAvailabe[0])
  {
    const Pel* rec = recBuf.bufAt(pu.blocks[COMPONENT_Y].pos().offset(0, -ARMC_MERGE_TEMPLATE_SIZE));
    Pel* pcY = m_acYuvCurARMCTemplate[0];
    for (int k = 0; k < nCurBlkWidth; k++)
    {
      for (int l = 0; l < ARMC_MERGE_TEMPLATE_SIZE; l++)
      {
        int recVal = rec[k + l * recBuf.stride];

        if (m_pcReshape->getSliceReshaperInfo().getUseSliceReshaper() && m_pcReshape->getCTUFlag())
        {
          recVal = invLUT[recVal];
        }

        pcY[k + l * nCurBlkWidth] = recVal;
      }
    }
  }

  if (m_bARMCTemplateAvailabe[1])
  {
    Pel* pcY = m_acYuvCurARMCTemplate[1];
    const Pel* rec = recBuf.bufAt(pu.blocks[COMPONENT_Y].pos().offset(-ARMC_MERGE_TEMPLATE_SIZE, 0));
    for (int k = 0; k < nCurBlkHeight; k++)
    {
      for (int l = 0; l < ARMC_MERGE_TEMPLATE_SIZE; l++)
      {
        int recVal = rec[recBuf.stride * k + l];

        if (m_pcReshape->getSliceReshaperInfo().getUseSliceReshaper() && m_pcReshape->getCTUFlag())
        {
          recVal = invLUT[recVal];
        }

        pcY[ARMC_MERGE_TEMPLATE_SIZE * k + l] = recVal;
      }
    }
  }

return true;
}
bool InterPrediction::xARMCIsTopTempAvailable(PredictionUnit& pu)
{
  const CodingStructure& cs = *pu.cs;
  Position posRT = pu.Y().topRight();
  const PredictionUnit* puAbove = cs.getPURestricted(posRT.offset(0, -1), pu, pu.chType);

  return (puAbove && pu.cu != puAbove->cu);
}
bool InterPrediction::xARMCIsLeftTempAvailable(PredictionUnit& pu)
{
  const CodingStructure& cs = *pu.cs;
  Position posLB = pu.Y().bottomLeft();
  const PredictionUnit* puLeft = cs.getPURestricted(posLB.offset(-1, 0), pu, pu.chType);

  return (puLeft && pu.cu != puLeft->cu);
}
void InterPrediction::updateCandList(uint32_t uiCand, Distortion uiCost, uint32_t uiMrgCandNum, uint32_t* RdCandList, Distortion* CandCostList)
{
  uint32_t i;
  uint32_t shift = 0;

  while (shift < uiMrgCandNum && uiCost < CandCostList[uiMrgCandNum - 1 - shift])
  {
    shift++;
  }

  if (shift != 0)
  {
    for (i = 1; i < shift; i++)
    {
      RdCandList[uiMrgCandNum - i] = RdCandList[uiMrgCandNum - 1 - i];
      CandCostList[uiMrgCandNum - i] = CandCostList[uiMrgCandNum - 1 - i];
    }
    RdCandList[uiMrgCandNum - shift] = uiCand;
    CandCostList[uiMrgCandNum - shift] = uiCost;
  }
}
#endif

#if IBC_ARMC_TM
void  InterPrediction::adjustIBCMergeCandidates(PredictionUnit& pu, MergeCtx& mrgCtx, int mrgCandIdx)
{
  if (mrgCtx.numValidMergeCand <= 1)
  {
    return;
  }
  uint32_t RdCandList[IBC_MRG_MAX_NUM_CANDS][IBC_MRG_MAX_NUM_CANDS];
  Distortion candCostList[IBC_MRG_MAX_NUM_CANDS][IBC_MRG_MAX_NUM_CANDS];

  for (uint32_t i = 0; i < IBC_MRG_MAX_NUM_CANDS; i++)
  {
    for (uint32_t j = 0; j < IBC_MRG_MAX_NUM_CANDS; j++)
    {
      RdCandList[i][j] = j;
      candCostList[i][j] = MAX_UINT;
    }
  }

  Distortion uiCost;

  DistParam cDistParam;
  cDistParam.applyWeight = false;

  /*const SPS &sps = *pu.cs->sps;
  Position puPos = pu.lumaPos();*/
  int nWidth = pu.lumaSize().width;
  int nHeight = pu.lumaSize().height;

  if (!xARMCIBCGetCurBlkTemplate(pu, nWidth, nHeight))
  {
    return;
  }

  constexpr bool useSatd = false;
  for (uint32_t uiMergeCand = ((mrgCandIdx < 0) ? 0 : (mrgCandIdx / ADAPTIVE_IBC_SUB_GROUP_SIZE) * ADAPTIVE_IBC_SUB_GROUP_SIZE); uiMergeCand < (((mrgCandIdx < 0) || ((mrgCandIdx / ADAPTIVE_IBC_SUB_GROUP_SIZE + 1) * ADAPTIVE_IBC_SUB_GROUP_SIZE > mrgCtx.numValidMergeCand)) ? mrgCtx.numValidMergeCand : ((mrgCandIdx / ADAPTIVE_IBC_SUB_GROUP_SIZE + 1) * ADAPTIVE_IBC_SUB_GROUP_SIZE)); ++uiMergeCand)
  {
    bool firstGroup = (uiMergeCand / ADAPTIVE_IBC_SUB_GROUP_SIZE) == 0 ? true : false;
    bool lastGroup = ((uiMergeCand / ADAPTIVE_IBC_SUB_GROUP_SIZE + 1) * ADAPTIVE_IBC_SUB_GROUP_SIZE >= mrgCtx.numValidMergeCand) ? true : false;
    if (lastGroup && !firstGroup)
    {
      break;
    }
    uiCost = 0;

    mrgCtx.setMergeInfo(pu, uiMergeCand);

    if (pu.bv == Mv(0, 0))
    {
      break;
    }

    PelBuf pcBufPredRefTop = PelBuf(m_acYuvRefARMCTemplate[0], nWidth, ARMC_MERGE_TEMPLATE_SIZE);
    PelBuf pcBufPredCurTop = PelBuf(m_acYuvCurARMCTemplate[0], nWidth, ARMC_MERGE_TEMPLATE_SIZE);
    PelBuf pcBufPredRefLeft = PelBuf(m_acYuvRefARMCTemplate[1], ARMC_MERGE_TEMPLATE_SIZE, nHeight);
    PelBuf pcBufPredCurLeft = PelBuf(m_acYuvCurARMCTemplate[1], ARMC_MERGE_TEMPLATE_SIZE, nHeight);
#if JVET_AC0112_IBC_LIC
#if JVET_AA0061_IBC_MBVD
    getIBCARMCRefTemplate(pu, nWidth, nHeight, !pu.ibcMbvdMergeFlag);
#else
    getIBCARMCRefTemplate(pu, nWidth, nHeight, true);
#endif
#else
    getIBCARMCRefTemplate(pu, nWidth, nHeight);
#endif

    if (m_bARMCTemplateAvailabe[0])
    {
      m_pcRdCost->setDistParam(cDistParam, pcBufPredCurTop, pcBufPredRefTop, pu.cs->sps->getBitDepth(ChannelType::LUMA), COMPONENT_Y, useSatd);
      uiCost += cDistParam.distFunc(cDistParam);
    }

    if (m_bARMCTemplateAvailabe[1])
    {
      m_pcRdCost->setDistParam(cDistParam, pcBufPredCurLeft, pcBufPredRefLeft, pu.cs->sps->getBitDepth(ChannelType::LUMA), COMPONENT_Y, useSatd);
      uiCost += cDistParam.distFunc(cDistParam);
    }
    updateCandList(uiMergeCand, uiCost, ADAPTIVE_IBC_SUB_GROUP_SIZE, RdCandList[uiMergeCand / ADAPTIVE_IBC_SUB_GROUP_SIZE], candCostList[uiMergeCand / ADAPTIVE_IBC_SUB_GROUP_SIZE]);
  }

  updateIBCCandInfo(pu, mrgCtx, RdCandList
    , mrgCandIdx
  );
  pu.mergeIdx = mrgCandIdx;    //restore the merge index
}
void  InterPrediction::updateIBCCandInfo(PredictionUnit& pu, MergeCtx& mrgCtx, uint32_t(*RdCandList)[IBC_MRG_MAX_NUM_CANDS], int mrgCandIdx)
{
#if GDR_ENABLED
  const CodingStructure& cs = *pu.cs;
  const bool isEncodeGdrClean = cs.sps->getGDREnabledFlag() && cs.pcv->isEncoder && cs.picture->gdrParam.inGdrInterval
    && cs.isClean(pu.Y().topRight(), ChannelType::LUMA);
#endif
  MergeCtx mrgCtxTmp;
  for (uint32_t ui = 0; ui < IBC_MRG_MAX_NUM_CANDS; ++ui)
  {
    mrgCtxTmp.bcwIdx[ui] = BCW_DEFAULT;
    mrgCtxTmp.interDirNeighbours[ui] = 0;
    mrgCtxTmp.mvFieldNeighbours[ui][0].refIdx = NOT_VALID;
    mrgCtxTmp.mvFieldNeighbours[ui][1].refIdx = NOT_VALID;
#if GDR_ENABLED
    if (isEncodeGdrClean)
    {
      mrgCtxTmp.mvSolid[ui][0] = true;
      mrgCtxTmp.mvSolid[ui][1] = true;
      mrgCtxTmp.mvValid[ui][0] = true;
      mrgCtxTmp.mvValid[ui][1] = true;
    }
#endif
#if JVET_AA0070_RRIBC
    mrgCtxTmp.rribcFlipTypes[ui] = 0;
#endif
#if JVET_AC0112_IBC_LIC
    mrgCtxTmp.ibcLicFlags[ui] = 0;
#endif
    mrgCtxTmp.useAltHpelIf[ui] = false;
#if INTER_LIC
    mrgCtxTmp.licFlags[ui] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    mrgCtxTmp.setDefaultLICParamToCtx(ui);
#endif
#endif
  }
  for (uint32_t uiMergeCand = ((mrgCandIdx < 0) ? 0 : (mrgCandIdx / ADAPTIVE_IBC_SUB_GROUP_SIZE) * ADAPTIVE_IBC_SUB_GROUP_SIZE); uiMergeCand < (((mrgCandIdx < 0) || ((mrgCandIdx / ADAPTIVE_IBC_SUB_GROUP_SIZE + 1) * ADAPTIVE_IBC_SUB_GROUP_SIZE > mrgCtx.numValidMergeCand)) ? mrgCtx.numValidMergeCand : ((mrgCandIdx / ADAPTIVE_IBC_SUB_GROUP_SIZE + 1) * ADAPTIVE_IBC_SUB_GROUP_SIZE)); ++uiMergeCand)
  {
    bool firstGroup = (uiMergeCand / ADAPTIVE_IBC_SUB_GROUP_SIZE) == 0 ? true : false;
    bool lastGroup = ((uiMergeCand / ADAPTIVE_IBC_SUB_GROUP_SIZE + 1) * ADAPTIVE_IBC_SUB_GROUP_SIZE >= mrgCtx.numValidMergeCand) ? true : false;
    if (lastGroup && !firstGroup)
    {
      break;
    }

    mrgCtx.setMergeInfo(pu, uiMergeCand);
    if (pu.bv == Mv(0, 0))
    {
      break;
    }

    mrgCtxTmp.bcwIdx[uiMergeCand] = mrgCtx.bcwIdx[uiMergeCand];
    mrgCtxTmp.interDirNeighbours[uiMergeCand] = mrgCtx.interDirNeighbours[uiMergeCand];
    mrgCtxTmp.mvFieldNeighbours[uiMergeCand][0] = mrgCtx.mvFieldNeighbours[uiMergeCand][0];
    mrgCtxTmp.mvFieldNeighbours[uiMergeCand][1] = mrgCtx.mvFieldNeighbours[uiMergeCand][1];
#if GDR_ENABLED
    if (isEncodeGdrClean)
    {
      mrgCtxTmp.mvSolid[uiMergeCand][0] = mrgCtx.mvSolid[uiMergeCand][0];
      mrgCtxTmp.mvSolid[uiMergeCand][1] = mrgCtx.mvSolid[uiMergeCand][1];
      mrgCtxTmp.mvValid[uiMergeCand][0] = mrgCtx.mvValid[uiMergeCand][0];
      mrgCtxTmp.mvValid[uiMergeCand][1] = mrgCtx.mvValid[uiMergeCand][1];
    }
#endif
    mrgCtxTmp.useAltHpelIf[uiMergeCand] = mrgCtx.useAltHpelIf[uiMergeCand];
#if INTER_LIC 
    mrgCtxTmp.licFlags[uiMergeCand] = mrgCtx.licFlags[uiMergeCand];
#endif
#if JVET_AA0070_RRIBC
    mrgCtxTmp.rribcFlipTypes[uiMergeCand] = mrgCtx.rribcFlipTypes[uiMergeCand];
#endif
#if JVET_AC0112_IBC_LIC
    mrgCtxTmp.ibcLicFlags[uiMergeCand] = mrgCtx.ibcLicFlags[uiMergeCand];
#endif
  }
  //update
  for (uint32_t uiMergeCand = ((mrgCandIdx < 0) ? 0 : (mrgCandIdx / ADAPTIVE_IBC_SUB_GROUP_SIZE) * ADAPTIVE_IBC_SUB_GROUP_SIZE); uiMergeCand < (((mrgCandIdx < 0) || ((mrgCandIdx / ADAPTIVE_IBC_SUB_GROUP_SIZE + 1) * ADAPTIVE_IBC_SUB_GROUP_SIZE > mrgCtx.numValidMergeCand)) ? mrgCtx.numValidMergeCand : ((mrgCandIdx / ADAPTIVE_IBC_SUB_GROUP_SIZE + 1) * ADAPTIVE_IBC_SUB_GROUP_SIZE)); ++uiMergeCand)
  {
    bool firstGroup = (uiMergeCand / ADAPTIVE_IBC_SUB_GROUP_SIZE) == 0 ? true : false;
    bool lastGroup = ((uiMergeCand / ADAPTIVE_IBC_SUB_GROUP_SIZE + 1) * ADAPTIVE_IBC_SUB_GROUP_SIZE >= mrgCtx.numValidMergeCand) ? true : false;
    if (lastGroup && !firstGroup)
    {
      break;
    }

    mrgCtx.setMergeInfo(pu, uiMergeCand);
    if (pu.bv == Mv(0, 0))
    {
      break;
    }
    mrgCtx.bcwIdx[uiMergeCand] = mrgCtxTmp.bcwIdx[RdCandList[uiMergeCand / ADAPTIVE_IBC_SUB_GROUP_SIZE][uiMergeCand % ADAPTIVE_IBC_SUB_GROUP_SIZE]];
    mrgCtx.interDirNeighbours[uiMergeCand] = mrgCtxTmp.interDirNeighbours[RdCandList[uiMergeCand / ADAPTIVE_IBC_SUB_GROUP_SIZE][uiMergeCand % ADAPTIVE_IBC_SUB_GROUP_SIZE]];
    mrgCtx.mvFieldNeighbours[uiMergeCand][0] = mrgCtxTmp.mvFieldNeighbours[RdCandList[uiMergeCand / ADAPTIVE_IBC_SUB_GROUP_SIZE][uiMergeCand % ADAPTIVE_IBC_SUB_GROUP_SIZE]][0];
    mrgCtx.mvFieldNeighbours[uiMergeCand][1] = mrgCtxTmp.mvFieldNeighbours[RdCandList[uiMergeCand / ADAPTIVE_IBC_SUB_GROUP_SIZE][uiMergeCand % ADAPTIVE_IBC_SUB_GROUP_SIZE]][1];
#if GDR_ENABLED
    if (isEncodeGdrClean)
    {
      mrgCtx.mvSolid[uiMergeCand][0] = mrgCtxTmp.mvSolid[RdCandList[uiMergeCand / ADAPTIVE_IBC_SUB_GROUP_SIZE][uiMergeCand % ADAPTIVE_IBC_SUB_GROUP_SIZE]][0];
      mrgCtx.mvSolid[uiMergeCand][1] = mrgCtxTmp.mvSolid[RdCandList[uiMergeCand / ADAPTIVE_IBC_SUB_GROUP_SIZE][uiMergeCand % ADAPTIVE_IBC_SUB_GROUP_SIZE]][1];
      mrgCtx.mvValid[uiMergeCand][0] = mrgCtxTmp.mvValid[RdCandList[uiMergeCand / ADAPTIVE_IBC_SUB_GROUP_SIZE][uiMergeCand % ADAPTIVE_IBC_SUB_GROUP_SIZE]][0];
      mrgCtx.mvValid[uiMergeCand][1] = mrgCtxTmp.mvValid[RdCandList[uiMergeCand / ADAPTIVE_IBC_SUB_GROUP_SIZE][uiMergeCand % ADAPTIVE_IBC_SUB_GROUP_SIZE]][1];

    }
#endif
#if JVET_AA0070_RRIBC
    mrgCtx.rribcFlipTypes[uiMergeCand] = mrgCtxTmp.rribcFlipTypes[RdCandList[uiMergeCand / ADAPTIVE_IBC_SUB_GROUP_SIZE][uiMergeCand % ADAPTIVE_IBC_SUB_GROUP_SIZE]];
#endif
#if JVET_AC0112_IBC_LIC
    mrgCtx.ibcLicFlags[uiMergeCand] = mrgCtxTmp.ibcLicFlags[RdCandList[uiMergeCand / ADAPTIVE_IBC_SUB_GROUP_SIZE][uiMergeCand % ADAPTIVE_IBC_SUB_GROUP_SIZE]];
#endif
    mrgCtx.useAltHpelIf[uiMergeCand] = mrgCtxTmp.useAltHpelIf[RdCandList[uiMergeCand / ADAPTIVE_IBC_SUB_GROUP_SIZE][uiMergeCand % ADAPTIVE_IBC_SUB_GROUP_SIZE]];
#if INTER_LIC
    mrgCtx.licFlags[uiMergeCand] = mrgCtxTmp.licFlags[RdCandList[uiMergeCand / ADAPTIVE_IBC_SUB_GROUP_SIZE][uiMergeCand%ADAPTIVE_IBC_SUB_GROUP_SIZE]];
#endif
  }
}
void  InterPrediction::adjustIBCMergeCandidates(PredictionUnit& pu, MergeCtx& mrgCtx, uint32_t startPos, uint32_t endPos)
{
  if (mrgCtx.numValidMergeCand <= 1)
  {
    return;
  }

  uint32_t RdCandList[IBC_MRG_MAX_NUM_CANDS_MEM];
  Distortion candCostList[IBC_MRG_MAX_NUM_CANDS_MEM];

  for (uint32_t i = 0; i < IBC_MRG_MAX_NUM_CANDS_MEM; i++)
  {
    RdCandList[i] = i;
    candCostList[i] = MAX_UINT;
  }

  Distortion uiCost;

  DistParam cDistParam;
  cDistParam.applyWeight = false;

  /*const SPS &sps = *pu.cs->sps;
  Position puPos = pu.lumaPos();*/
  int nWidth = pu.lumaSize().width;
  int nHeight = pu.lumaSize().height;

  if (!xARMCIBCGetCurBlkTemplate(pu, nWidth, nHeight))
  {
    return;
  }

  constexpr bool useSatd = false;
  for (uint32_t uiMergeCand = startPos; uiMergeCand < endPos; ++uiMergeCand)
  {
    uiCost = 0;

    mrgCtx.setMergeInfo(pu, uiMergeCand);

    if (pu.bv == Mv(0, 0))
    {
      break;
    }

    PelBuf pcBufPredRefTop = PelBuf(m_acYuvRefARMCTemplate[0], nWidth, ARMC_MERGE_TEMPLATE_SIZE);
    PelBuf pcBufPredCurTop = PelBuf(m_acYuvCurARMCTemplate[0], nWidth, ARMC_MERGE_TEMPLATE_SIZE);
    PelBuf pcBufPredRefLeft = PelBuf(m_acYuvRefARMCTemplate[1], ARMC_MERGE_TEMPLATE_SIZE, nHeight);
    PelBuf pcBufPredCurLeft = PelBuf(m_acYuvCurARMCTemplate[1], ARMC_MERGE_TEMPLATE_SIZE, nHeight);

#if JVET_AC0112_IBC_LIC
#if JVET_AA0061_IBC_MBVD
    getIBCARMCRefTemplate(pu, nWidth, nHeight, !pu.ibcMbvdMergeFlag);
#else
    getIBCARMCRefTemplate(pu, nWidth, nHeight, true);
#endif
#else
    getIBCARMCRefTemplate(pu, nWidth, nHeight);
#endif

    if (m_bARMCTemplateAvailabe[0])
    {
      m_pcRdCost->setDistParam(cDistParam, pcBufPredCurTop, pcBufPredRefTop, pu.cs->sps->getBitDepth(ChannelType::LUMA), COMPONENT_Y, useSatd);
      uiCost += cDistParam.distFunc(cDistParam);
    }

    if (m_bARMCTemplateAvailabe[1])
    {
      m_pcRdCost->setDistParam(cDistParam, pcBufPredCurLeft, pcBufPredRefLeft, pu.cs->sps->getBitDepth(ChannelType::LUMA), COMPONENT_Y, useSatd);
      uiCost += cDistParam.distFunc(cDistParam);
    }

    updateCandList(uiMergeCand, uiCost, IBC_MRG_MAX_NUM_CANDS_MEM, RdCandList, candCostList);
  }

  updateIBCCandInfo(pu, mrgCtx, RdCandList, startPos, endPos);
}
void  InterPrediction::updateIBCCandInfo(PredictionUnit& pu, MergeCtx& mrgCtx, uint32_t* RdCandList, uint32_t startPos, uint32_t endPos)
{
#if GDR_ENABLED
  const CodingStructure& cs = *pu.cs;
  const bool isEncodeGdrClean = cs.sps->getGDREnabledFlag() && cs.pcv->isEncoder && cs.picture->gdrParam.inGdrInterval
    && cs.isClean(pu.Y().topRight(), ChannelType::LUMA);
#endif
  MergeCtx mrgCtxTmp;
  for (uint32_t ui = 0; ui < IBC_MRG_MAX_NUM_CANDS_MEM; ++ui)
  {
    mrgCtxTmp.bcwIdx[ui] = BCW_DEFAULT;
    mrgCtxTmp.interDirNeighbours[ui] = 0;
    mrgCtxTmp.mvFieldNeighbours[ui][0].refIdx = NOT_VALID;
    mrgCtxTmp.mvFieldNeighbours[ui][1].refIdx = NOT_VALID;
#if GDR_ENABLED
    if (isEncodeGdrClean)
    {
      mrgCtxTmp.mvSolid[ui][0] = true;
      mrgCtxTmp.mvSolid[ui][1] = true;
      mrgCtxTmp.mvValid[ui][0] = true;
      mrgCtxTmp.mvValid[ui][1] = true;
    }
#endif
#if JVET_AA0070_RRIBC
    mrgCtxTmp.rribcFlipTypes[ui] = 0;
#endif
#if JVET_AC0112_IBC_LIC
    mrgCtxTmp.ibcLicFlags[ui] = false;
#endif
#if INTER_LIC
    mrgCtxTmp.licFlags[ui] = false;
#endif
    mrgCtxTmp.useAltHpelIf[ui] = false;
  }
  for (uint32_t uiMergeCand = startPos; uiMergeCand < endPos; ++uiMergeCand)
  {
    mrgCtx.setMergeInfo(pu, uiMergeCand);
    if (pu.bv == Mv(0, 0))
    {
      break;
    }
    mrgCtxTmp.bcwIdx[uiMergeCand] = mrgCtx.bcwIdx[uiMergeCand];
    mrgCtxTmp.interDirNeighbours[uiMergeCand] = mrgCtx.interDirNeighbours[uiMergeCand];
    mrgCtxTmp.mvFieldNeighbours[uiMergeCand][0] = mrgCtx.mvFieldNeighbours[uiMergeCand][0];
    mrgCtxTmp.mvFieldNeighbours[uiMergeCand][1] = mrgCtx.mvFieldNeighbours[uiMergeCand][1];
#if GDR_ENABLED
    if (isEncodeGdrClean)
    {
      mrgCtxTmp.mvSolid[uiMergeCand][0] = mrgCtx.mvSolid[uiMergeCand][0];
      mrgCtxTmp.mvSolid[uiMergeCand][1] = mrgCtx.mvSolid[uiMergeCand][1];
      mrgCtxTmp.mvValid[uiMergeCand][0] = mrgCtx.mvValid[uiMergeCand][0];
      mrgCtxTmp.mvValid[uiMergeCand][1] = mrgCtx.mvValid[uiMergeCand][1];
    }
#endif
#if JVET_AA0070_RRIBC
    mrgCtxTmp.rribcFlipTypes[uiMergeCand] = mrgCtx.rribcFlipTypes[uiMergeCand];
#endif
#if JVET_AC0112_IBC_LIC
    mrgCtxTmp.ibcLicFlags[uiMergeCand] = mrgCtx.ibcLicFlags[uiMergeCand];
#endif
#if INTER_LIC
    mrgCtxTmp.licFlags[uiMergeCand] = mrgCtx.licFlags[uiMergeCand];
#endif
    mrgCtxTmp.useAltHpelIf[uiMergeCand] = mrgCtx.useAltHpelIf[uiMergeCand];
  }
  //update
  for (uint32_t uiMergeCand = startPos; uiMergeCand < endPos; ++uiMergeCand)
  {
    mrgCtx.setMergeInfo(pu, uiMergeCand);
    if (pu.bv == Mv(0, 0))
    {
      break;
    }
    mrgCtx.bcwIdx[uiMergeCand] = mrgCtxTmp.bcwIdx[RdCandList[uiMergeCand - startPos]];
    mrgCtx.interDirNeighbours[uiMergeCand] = mrgCtxTmp.interDirNeighbours[RdCandList[uiMergeCand - startPos]];
    mrgCtx.mvFieldNeighbours[uiMergeCand][0] = mrgCtxTmp.mvFieldNeighbours[RdCandList[uiMergeCand - startPos]][0];
    mrgCtx.mvFieldNeighbours[uiMergeCand][1] = mrgCtxTmp.mvFieldNeighbours[RdCandList[uiMergeCand - startPos]][1];
#if GDR_ENABLED
    if (isEncodeGdrClean)
    {
      mrgCtx.mvSolid[uiMergeCand][0] = mrgCtxTmp.mvSolid[RdCandList[uiMergeCand - startPos]][0];
      mrgCtx.mvSolid[uiMergeCand][1] = mrgCtxTmp.mvSolid[RdCandList[uiMergeCand - startPos]][1];
      mrgCtx.mvValid[uiMergeCand][0] = mrgCtxTmp.mvValid[RdCandList[uiMergeCand - startPos]][0];
      mrgCtx.mvValid[uiMergeCand][1] = mrgCtxTmp.mvValid[RdCandList[uiMergeCand - startPos]][1];

    }
#endif
#if JVET_AA0070_RRIBC
    mrgCtx.rribcFlipTypes[uiMergeCand] = mrgCtxTmp.rribcFlipTypes[RdCandList[uiMergeCand - startPos]];
#endif
#if JVET_AC0112_IBC_LIC
    mrgCtx.ibcLicFlags[uiMergeCand] = mrgCtxTmp.ibcLicFlags[RdCandList[uiMergeCand - startPos]];
#endif
#if INTER_LIC
    mrgCtx.licFlags[uiMergeCand] = mrgCtxTmp.licFlags[RdCandList[uiMergeCand - startPos]];
#endif
    mrgCtx.useAltHpelIf[uiMergeCand] = mrgCtxTmp.useAltHpelIf[RdCandList[uiMergeCand - startPos]];

  }
}
#endif


#if JVET_AA0061_IBC_MBVD
void  InterPrediction::sortIbcMergeMbvdCandidates(PredictionUnit& pu, MergeCtx& mrgCtx, uint32_t* ibcMbvdLUT, uint32_t* ibcMbvdValidNum, int ibcMbvdIdx)
{
#if JVET_AE0169_BIPREDICTIVE_IBC
  const int numBaseIdx = std::min<int>(IBC_MBVD_BASE_NUM, mrgCtx.numValidMergeCand);
  const int tempNum = (const int)(numBaseIdx * IBC_MBVD_MAX_REFINE_NUM);
#else
  const int tempNum = (const int)(std::min<int>(IBC_MBVD_BASE_NUM, mrgCtx.numValidMergeCand) * IBC_MBVD_MAX_REFINE_NUM);
#endif
  const int groupSize = std::min<int>(tempNum, ADAPTIVE_SUB_GROUP_SIZE_IBC_MBVD);

  Distortion candCostList[IBC_MBVD_BASE_NUM * IBC_MBVD_MAX_REFINE_NUM];

  for (uint32_t i = 0; i < tempNum; i++)
  {
    ibcMbvdLUT[i] = i;
    candCostList[i] = MAX_UINT;
  }
  Distortion uiCost;
  DistParam cDistParam;
  cDistParam.applyWeight = false;
  int nWidth = pu.lumaSize().width;
  int nHeight = pu.lumaSize().height;
  if (!xARMCIBCGetCurBlkTemplate(pu, nWidth, nHeight))
  {
    return;
  }

#if !JVET_AE0169_BIPREDICTIVE_IBC
  int startMMVDIdx = 0;
  int endMMVDIdx = tempNum;
  if (ibcMbvdIdx != -1)
  {
    uint32_t gpId = ibcMbvdIdx / groupSize;
    startMMVDIdx = gpId * groupSize;
    endMMVDIdx = (gpId + 1) * groupSize;
  }
#endif

  int encGrpSize = IBC_MBVD_SIZE_ENC;
#if !JVET_AE0169_BIPREDICTIVE_IBC
  int baseIdx = 0;
#endif
#if !JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  const int cuPelX = pu.Y().x;
  const int cuPelY = pu.Y().y;
  int roiWidth = pu.lwidth();
  int roiHeight = pu.lheight();
  const int picWidth = pu.cs->slice->getPPS()->getPicWidthInLumaSamples();
  const int picHeight = pu.cs->slice->getPPS()->getPicHeightInLumaSamples();
  const unsigned int  lcuWidth = pu.cs->slice->getSPS()->getMaxCUWidth();
#endif
  constexpr bool useSatd = false;
#if JVET_AE0169_BIPREDICTIVE_IBC
  for (int baseIdx = 0; baseIdx < numBaseIdx; baseIdx++)
  {
    if (!((1 << baseIdx) & ibcMbvdIdx))
    {
      continue;
    }
    for (int mmvdMergeCand = baseIdx * groupSize; mmvdMergeCand < (baseIdx + 1) * groupSize; mmvdMergeCand++)
#else
  for (int mmvdMergeCand = startMMVDIdx; mmvdMergeCand < endMMVDIdx; mmvdMergeCand++)
#endif
  {
    bool mbvdCandMisAlign = mrgCtx.setIbcMbvdMergeCandiInfo(pu, mmvdMergeCand, mmvdMergeCand);
    if (mbvdCandMisAlign)
    {
      continue;
    }
#if !JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    int xPred = pu.bv.getHor();
    int yPred = pu.bv.getVer();
#endif

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    uint32_t bvValidType = PU::checkValidBvPU(pu, COMPONENT_Y, pu.mv[0], true, 0);
    if (bvValidType == IBC_BV_INVALID)
#else
    if (!PU::searchBv(pu, cuPelX, cuPelY, roiWidth, roiHeight, picWidth, picHeight, xPred, yPred, lcuWidth)) // not valid bv derived
#endif
    {
      continue;
    }

    baseIdx = mmvdMergeCand / IBC_MBVD_MAX_REFINE_NUM;
    ibcMbvdValidNum[baseIdx]++;
    uiCost = 0;

    PelUnitBuf pcBufPredRefTop = (PelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvRefARMCTemplate[0], nWidth, ARMC_MERGE_TEMPLATE_SIZE)));
    PelUnitBuf pcBufPredCurTop = (PelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvCurARMCTemplate[0], nWidth, ARMC_MERGE_TEMPLATE_SIZE)));
    PelUnitBuf pcBufPredRefLeft = (PelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvRefARMCTemplate[1], ARMC_MERGE_TEMPLATE_SIZE, nHeight)));
    PelUnitBuf pcBufPredCurLeft = (PelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvCurARMCTemplate[1], ARMC_MERGE_TEMPLATE_SIZE, nHeight)));

    getIBCARMCRefTemplate(pu, nWidth, nHeight);

    if (m_bARMCTemplateAvailabe[0])
    {
      m_pcRdCost->setDistParam(cDistParam, pcBufPredCurTop.Y(), pcBufPredRefTop.Y(), pu.cs->sps->getBitDepth(ChannelType::LUMA), COMPONENT_Y, useSatd);
      uiCost += cDistParam.distFunc(cDistParam);
    }

    if (m_bARMCTemplateAvailabe[1])
    {
      m_pcRdCost->setDistParam(cDistParam, pcBufPredCurLeft.Y(), pcBufPredRefLeft.Y(), pu.cs->sps->getBitDepth(ChannelType::LUMA), COMPONENT_Y, useSatd);
      uiCost += cDistParam.distFunc(cDistParam);
    }

    // update part
    uint32_t i;
    uint32_t shift = 0;
    uint32_t gpIdx = mmvdMergeCand / groupSize;
    uint32_t endIdx = gpIdx * groupSize + encGrpSize;
    while (shift < encGrpSize && uiCost < candCostList[endIdx - 1 - shift])
    {
      shift++;
    }
    if (shift != 0)
    {
      for (i = 1; i < shift; i++)
      {
        ibcMbvdLUT[endIdx - i] = ibcMbvdLUT[endIdx - 1 - i];
        candCostList[endIdx - i] = candCostList[endIdx - 1 - i];
      }
      ibcMbvdLUT[endIdx - shift] = mmvdMergeCand;
      candCostList[endIdx - shift] = uiCost;
    }
  }
#if JVET_AE0169_BIPREDICTIVE_IBC
  }
#endif
}
#endif

#if JVET_AC0112_IBC_LIC || IBC_ARMC_TM || JVET_AA0061_IBC_MBVD
bool InterPrediction::xARMCIBCGetCurBlkTemplate(PredictionUnit& pu, int nCurBlkWidth, int nCurBlkHeight)
{
  m_bARMCTemplateAvailabe[0] = xARMCIsTopTempAvailable(pu);
  m_bARMCTemplateAvailabe[1] = xARMCIsLeftTempAvailable(pu);

  if (!m_bARMCTemplateAvailabe[0] && !m_bARMCTemplateAvailabe[1])
  {
    return false;
  }

  const Picture& currPic = *pu.cs->picture;
  const CPelBuf recBuf = currPic.getRecoBuf(pu.cs->picture->blocks[COMPONENT_Y]);

  if (m_bARMCTemplateAvailabe[0])
  {
    const Pel* rec = recBuf.bufAt(pu.blocks[COMPONENT_Y].pos().offset(0, -ARMC_MERGE_TEMPLATE_SIZE));
    PelBuf pcYBuf = PelBuf(m_acYuvCurARMCTemplate[0], nCurBlkWidth, ARMC_MERGE_TEMPLATE_SIZE);
    Pel* pcY = pcYBuf.bufAt(0, 0);
    for (int k = 0; k < nCurBlkWidth; k++)
    {
      for (int l = 0; l < ARMC_MERGE_TEMPLATE_SIZE; l++)
      {
        int recVal = rec[k + l * recBuf.stride];
        pcY[k + l * nCurBlkWidth] = recVal;
      }
    }
  }

  if (m_bARMCTemplateAvailabe[1])
  {
    PelBuf pcYBuf = PelBuf(m_acYuvCurARMCTemplate[1], ARMC_MERGE_TEMPLATE_SIZE, nCurBlkHeight);
    Pel* pcY = pcYBuf.bufAt(0, 0);
    const Pel* rec = recBuf.bufAt(pu.blocks[COMPONENT_Y].pos().offset(-ARMC_MERGE_TEMPLATE_SIZE, 0));
    for (int k = 0; k < nCurBlkHeight; k++)
    {
      for (int l = 0; l < ARMC_MERGE_TEMPLATE_SIZE; l++)
      {
        int recVal = rec[recBuf.stride * k + l];
        pcY[ARMC_MERGE_TEMPLATE_SIZE * k + l] = recVal;
      }
    }
  }

  return true;
}
void InterPrediction::getIBCARMCRefTemplate(PredictionUnit& pu, int nCurBlkWidth, int nCurBlkHeight
#if JVET_AC0112_IBC_LIC
                                         , bool doIbcLic
#endif
)
{
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  int filterIdx = 1;
  Mv mvCurr = pu.mv[0];
#else
  Mv mvCurr;
  mvCurr = pu.bv;
  const int lumaShift = 2 + MV_FRACTIONAL_BITS_DIFF;
  const int horShift  = (lumaShift + ::getComponentScaleX(COMPONENT_Y, pu.chromaFormat));
  const int verShift  = (lumaShift + ::getComponentScaleY(COMPONENT_Y, pu.chromaFormat));
#endif
  const Picture&  currPic = *pu.cs->picture;
#if JVET_AC0112_IBC_LIC
  const CPelBuf recBuf = currPic.getRecoBuf(pu.cs->picture->blocks[COMPONENT_Y]);
#endif
#if JVET_AC0112_IBC_LIC
#if INTER_LIC
  Pel* refLeftTemplate = m_pcLICRefLeftTemplate[0][COMPONENT_Y];
  Pel* refAboveTemplate = m_pcLICRefAboveTemplate[0][COMPONENT_Y];
  Pel* recLeftTemplate = m_pcIBCLICRecLeftTemplate[COMPONENT_Y];
  Pel* recAboveTemplate = m_pcIBCLICRecAboveTemplate[COMPONENT_Y];
#else
  Pel* refLeftTemplate  = m_pcLICRefLeftTemplate;
  Pel* refAboveTemplate = m_pcLICRefAboveTemplate;
  Pel* recLeftTemplate  = m_pcLICRecLeftTemplate;
  Pel* recAboveTemplate = m_pcLICRecAboveTemplate;
#endif
  int numTemplate[2] = { 0 , 0 }; // 0:Above, 1:Left
  const int bitDepth = pu.cs->sps->getBitDepth(toChannelType(COMPONENT_Y));
  const int precShift = std::max(0, bitDepth - 12);
  const ClpRng& clpRng = pu.cu->cs->slice->clpRng(COMPONENT_Y);
  int shift = 0, scale = 0, offset = 0;
  Mv mvTop(0, -ARMC_MERGE_TEMPLATE_SIZE);
  Mv mvLeft(-ARMC_MERGE_TEMPLATE_SIZE, 0);
  if (m_bARMCTemplateAvailabe[0])
  {
#if JVET_AA0070_RRIBC
    if (pu.cu->rribcFlipType == 2)
    {
      mvTop.setVer(nCurBlkHeight);
    }
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    mvTop <<= MV_FRACTIONAL_BITS_INTERNAL;
#endif
    mvTop += mvCurr;

    MotionInfo miTop;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    miTop.mv[0] = mvTop;
    miTop.useAltHpelIf = pu.cu->imv == IMV_HPEL;
#else
    miTop.mv[0] = Mv(mvTop.hor <<horShift , mvTop.ver<< verShift);
#endif
    miTop.refIdx[0] = IBC_REF_IDX;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    Mv mvTop2(0, -(1 << MV_FRACTIONAL_BITS_INTERNAL));
#else
    Mv mvTop2(0, -1);
#endif
    mvTop2 += mvTop;
    MotionInfo miTop2;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    miTop2.mv[0] = mvTop2;
    miTop2.useAltHpelIf = pu.cu->imv == IMV_HPEL;
#else
    miTop2.mv[0] = Mv(mvTop2.hor <<horShift , mvTop2.ver<< verShift);
#endif
    miTop2.refIdx[0] = IBC_REF_IDX;

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    if (!PU::checkIsIBCCandidateValid(pu, miTop, filterIdx, true, true))
    {
#if JVET_AA0070_RRIBC
      if (pu.cu->rribcFlipType == 2)
      {
        mvTop.setVer(mvCurr.getVer() + ((nCurBlkHeight - ARMC_MERGE_TEMPLATE_SIZE) << MV_FRACTIONAL_BITS_INTERNAL));
      }
      else
#endif
      mvTop = mvCurr;
    }
    else if (doIbcLic && pu.cu->ibcLicFlag
#if JVET_AA0070_RRIBC
          && pu.cu->rribcFlipType == 0
#endif
          && PU::checkIsIBCCandidateValid(pu, miTop2, filterIdx, true, true))
#else
#if JVET_AA0070_RRIBC
    if (pu.cu->rribcFlipType == 2)
    {
      if (!PU::checkIsIBCCandidateValid(pu, miTop, true, true))
      {
        mvTop.setVer(mvCurr.getVer() + nCurBlkHeight - ARMC_MERGE_TEMPLATE_SIZE);
      }
    }
    else
#endif
    if (!PU::checkIsIBCCandidateValid(pu, miTop, true, true))
    {
      mvTop = mvCurr;
    }
#if JVET_AA0070_RRIBC
    else if (doIbcLic && pu.cu->ibcLicFlag && pu.cu->rribcFlipType == 0 && PU::checkIsIBCCandidateValid(pu, miTop2, true, true))
#else
    else if (doIbcLic && pu.cu->ibcLicFlag && PU::checkIsIBCCandidateValid(pu, miTop2, true, true))
#endif
#endif
    {
      xGetIbcLicPredBlkTpl<true>(*pu.cu, COMPONENT_Y, recBuf, mvTop, 0, 0, nCurBlkWidth, refAboveTemplate);
      const Pel* rec2 = recBuf.bufAt(pu.blocks[COMPONENT_Y].pos().offset(0, -2));
      for (int k = 0; k < nCurBlkWidth; k++)
      {
        int refVal = refAboveTemplate[k];
        int recVal = rec2[k];
        recVal >>= precShift;
        refVal >>= precShift;
        refAboveTemplate[k] = refVal;
        recAboveTemplate[k] = recVal;
        numTemplate[0]++;
      }
    }
  }
  if (m_bARMCTemplateAvailabe[1])
  {
#if JVET_AA0070_RRIBC
    if (pu.cu->rribcFlipType == 1)
    {
      mvLeft.setHor(nCurBlkWidth);
    }
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    mvLeft <<= MV_FRACTIONAL_BITS_INTERNAL;
#endif
    mvLeft += mvCurr;

    MotionInfo miLeft;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    miLeft.mv[0] = mvLeft;
    miLeft.useAltHpelIf = pu.cu->imv == IMV_HPEL;
#else
    miLeft.mv[0] = Mv(mvLeft.hor <<horShift , mvLeft.ver<< verShift);
#endif
    miLeft.refIdx[0] = IBC_REF_IDX;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    Mv mvLeft2(-(1 << MV_FRACTIONAL_BITS_INTERNAL), 0);
#else
    Mv mvLeft2(-1, 0);
#endif
    mvLeft2 += mvLeft;
    MotionInfo miLeft2;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    miLeft2.mv[0] = mvLeft2;
    miLeft2.useAltHpelIf = pu.cu->imv == IMV_HPEL;
#else
    miLeft2.mv[0] = Mv(mvLeft2.hor <<horShift , mvLeft2.ver<< verShift);
#endif
    miLeft2.refIdx[0] = IBC_REF_IDX;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    if (!PU::checkIsIBCCandidateValid(pu, miLeft, filterIdx, true, false))
    {
#if JVET_AA0070_RRIBC
      if (pu.cu->rribcFlipType == 1)
      {
        mvLeft.setHor(mvCurr.getHor() + ((nCurBlkWidth - ARMC_MERGE_TEMPLATE_SIZE) << MV_FRACTIONAL_BITS_INTERNAL));
      }
      else
#endif
      mvLeft = mvCurr;
    }
    else if(doIbcLic && pu.cu->ibcLicFlag
#if JVET_AA0070_RRIBC
         && pu.cu->rribcFlipType == 0 
#endif
         && PU::checkIsIBCCandidateValid(pu, miLeft2, filterIdx, true, false))
#else
#if JVET_AA0070_RRIBC
    if (pu.cu->rribcFlipType == 1)
    {
      if (!PU::checkIsIBCCandidateValid(pu, miLeft, true, false))
      {
         mvLeft.setHor(mvCurr.getHor() + nCurBlkWidth - ARMC_MERGE_TEMPLATE_SIZE);
      }
    }
    else
#endif
    if (!PU::checkIsIBCCandidateValid(pu, miLeft, true, false))
    {
      mvLeft = mvCurr;
    }
#if JVET_AA0070_RRIBC
    else if (doIbcLic && pu.cu->ibcLicFlag && pu.cu->rribcFlipType == 0 && PU::checkIsIBCCandidateValid(pu, miLeft2, true, false))
#else
    else if (doIbcLic && pu.cu->ibcLicFlag && PU::checkIsIBCCandidateValid(pu, miLeft2, true, false))
#endif
#endif
    {
      xGetIbcLicPredBlkTpl<false>(*pu.cu, COMPONENT_Y, recBuf, mvLeft, 0, 0, nCurBlkHeight, refLeftTemplate);
      const Pel* rec2 = recBuf.bufAt(pu.blocks[COMPONENT_Y].pos().offset(-2, 0));
      for (int k = 0; k < nCurBlkHeight; k++)
      {
        int refVal = refLeftTemplate[k];
        int recVal = rec2[recBuf.stride * k];
        recVal >>= precShift;
        refVal >>= precShift;
        refLeftTemplate[k] = refVal;
        recLeftTemplate[k] = recVal;
        numTemplate[1]++;
      }
    }
  }
  if (numTemplate[0] + numTemplate[1] > 0)
  {
    xGetLICParamGeneral(*pu.cu, COMPONENT_Y, numTemplate, refLeftTemplate, refAboveTemplate, recLeftTemplate, recAboveTemplate, shift, scale, offset);
  }
  if (m_bARMCTemplateAvailabe[0])
  {
    Pel* pelRefY = m_acYuvRefARMCTemplate[0];
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    bool isFracMv = pu.cs->sps->getIBCFracFlag() && mvTop.isFracMv();
    if (isFracMv)
    {
      PelUnitBuf pcYBuf(pu.chromaFormat, PelBuf(pelRefY, nCurBlkWidth, ARMC_MERGE_TEMPLATE_SIZE));
      getPredIBCBlk(pu, COMPONENT_Y, &currPic, mvTop, pcYBuf, filterIdx == 1, true);
#if JVET_AA0070_RRIBC
      pcYBuf.Y().flip(pu.cu->rribcFlipType);
#endif
      if (numTemplate[0] + numTemplate[1] > 0)
      {
        pcYBuf.Y().linearTransform(scale, shift, offset, true, clpRng);
      }
    }
    else
    {
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    const Pel* rec = recBuf.bufAt(pu.blocks[COMPONENT_Y].pos().offset(mvTop.hor >> MV_FRACTIONAL_BITS_INTERNAL, mvTop.ver >> MV_FRACTIONAL_BITS_INTERNAL));
#else
    const Pel* rec = recBuf.bufAt(pu.blocks[COMPONENT_Y].pos().offset(mvTop.hor, mvTop.ver));
#endif
          Pel* pcY = pelRefY;
    if (numTemplate[0] + numTemplate[1] > 0)
    {
      for (int k = 0; k < nCurBlkWidth; k++)
      {
        for (int l = 0; l < ARMC_MERGE_TEMPLATE_SIZE; l++)
        {
#if JVET_AA0070_RRIBC
          int recVal;
          if (pu.cu->rribcFlipType == 0)
          {
            recVal = rec[k + l * recBuf.stride];
          }
          else if (pu.cu->rribcFlipType == 1)
          {
            recVal = rec[nCurBlkWidth - 1 - k + l * recBuf.stride];
          }
          else
          {
            recVal = rec[k + (ARMC_MERGE_TEMPLATE_SIZE - 1 - l) * recBuf.stride];
          }
#else
          int recVal = rec[k + l * recBuf.stride];
#endif
          pcY[k + l * nCurBlkWidth] = ClipPel(((recVal * scale) >> shift) + offset, clpRng);
        }
      }
    }
    else
    {
      for (int k = 0; k < nCurBlkWidth; k++)
      {
        for (int l = 0; l < ARMC_MERGE_TEMPLATE_SIZE; l++)
        {
#if JVET_AA0070_RRIBC
          int recVal;
          if (pu.cu->rribcFlipType == 0)
          {
            recVal = rec[k + l * recBuf.stride];
          }
          else if (pu.cu->rribcFlipType == 1)
          {
            recVal = rec[nCurBlkWidth - 1 - k + l * recBuf.stride];
          }
          else
          {
            recVal = rec[k + (ARMC_MERGE_TEMPLATE_SIZE - 1 - l) * recBuf.stride];
          }
#else
          int recVal = rec[k + l * recBuf.stride];
#endif
          pcY[k + l * nCurBlkWidth] = recVal;
        }
      }
    }
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    }
#endif
  }
  if (m_bARMCTemplateAvailabe[1])
  {
    Pel* pelRefY = m_acYuvRefARMCTemplate[1];
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    bool isFracMv = pu.cs->sps->getIBCFracFlag() && mvLeft.isFracMv();
    if (isFracMv)
    {
      PelUnitBuf pcYBuf(pu.chromaFormat, PelBuf(pelRefY, ARMC_MERGE_TEMPLATE_SIZE, nCurBlkHeight));
      getPredIBCBlk(pu, COMPONENT_Y, &currPic, mvLeft, pcYBuf, filterIdx == 1, true);
#if JVET_AA0070_RRIBC
      pcYBuf.Y().flip(pu.cu->rribcFlipType);
#endif
      if (numTemplate[0] + numTemplate[1] > 0)
      {
        PelBuf pcYBufTranspose = PelBuf(pelRefY, nCurBlkHeight, ARMC_MERGE_TEMPLATE_SIZE);
        pcYBufTranspose.linearTransform(scale, shift, offset, true, clpRng);
      }
    }
    else
    {
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    const Pel* rec = recBuf.bufAt(pu.blocks[COMPONENT_Y].pos().offset( mvLeft.hor >> MV_FRACTIONAL_BITS_INTERNAL, mvLeft.ver >> MV_FRACTIONAL_BITS_INTERNAL));
#else
    const Pel* rec = recBuf.bufAt(pu.blocks[COMPONENT_Y].pos().offset( mvLeft.hor,  mvLeft.ver));
#endif
          Pel* pcY = pelRefY;
    if (numTemplate[0] + numTemplate[1] > 0)
    {
      for (int k = 0; k < nCurBlkHeight; k++)
      {
        for (int l = 0; l < ARMC_MERGE_TEMPLATE_SIZE; l++)
        {
#if JVET_AA0070_RRIBC
          int recVal;
          if (pu.cu->rribcFlipType == 0)
          {
            recVal = rec[recBuf.stride * k + l];
          }
          else if (pu.cu->rribcFlipType == 1)
          {
            recVal = rec[recBuf.stride * k + ARMC_MERGE_TEMPLATE_SIZE - 1 - l];
          }
          else
          {
            recVal = rec[recBuf.stride * (nCurBlkHeight - 1 - k) + l];
          }
#else
          int recVal = rec[recBuf.stride * k + l];
#endif
          pcY[ARMC_MERGE_TEMPLATE_SIZE * k + l] = ClipPel(((recVal * scale) >> shift) + offset, clpRng);
        }
      }
    }
    else
    {
      for (int k = 0; k < nCurBlkHeight; k++)
      {
        for (int l = 0; l < ARMC_MERGE_TEMPLATE_SIZE; l++)
        {
#if JVET_AA0070_RRIBC
          int recVal;
          if (pu.cu->rribcFlipType == 0)
          {
            recVal = rec[recBuf.stride * k + l];
          }
          else if (pu.cu->rribcFlipType == 1)
          {
            recVal = rec[recBuf.stride * k + ARMC_MERGE_TEMPLATE_SIZE - 1 - l];
          }
          else
          {
            recVal = rec[recBuf.stride * (nCurBlkHeight - 1 - k) + l];
          }
#else
          int recVal = rec[recBuf.stride * k + l];
#endif
          pcY[ARMC_MERGE_TEMPLATE_SIZE * k + l] = recVal;
        }
      }
    }
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    }
#endif
  }

#else
  if (m_bARMCTemplateAvailabe[0])
  {
    Mv mvTop(0, -ARMC_MERGE_TEMPLATE_SIZE);
#if JVET_AA0070_RRIBC
    if (pu.cu->rribcFlipType == 2)
    {
      mvTop.setVer(nCurBlkHeight);
    }
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    mvTop <<= MV_FRACTIONAL_BITS_INTERNAL;
#endif
    mvTop += mvCurr;

    MotionInfo miTop;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    miTop.mv[0] = mvTop;
    miTop.useAltHpelIf = pu.cu->imv == IMV_HPEL;
#else
    miTop.mv[0] = Mv(mvTop.hor << horShift, mvTop.ver << verShift);
#endif
    miTop.refIdx[0] = IBC_REF_IDX;

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    if (!PU::checkIsIBCCandidateValid(pu, miTop, filterIdx, true, true))
    {
#if JVET_AA0070_RRIBC
      if (pu.cu->rribcFlipType == 2)
      {
        mvTop.setVer(mvCurr.getVer() + ((nCurBlkHeight - ARMC_MERGE_TEMPLATE_SIZE) << MV_FRACTIONAL_BITS_INTERNAL));
      }
      else
#endif
      mvTop = mvCurr;
    }
#else
#if JVET_AA0070_RRIBC
    if (pu.cu->rribcFlipType == 2)
    {
      if (!PU::checkIsIBCCandidateValid(pu, miTop, true, true))
      {
        mvTop.setVer(mvCurr.getVer() + nCurBlkHeight - ARMC_MERGE_TEMPLATE_SIZE);
      }
    }
    else
#endif
    if (!PU::checkIsIBCCandidateValid(pu, miTop, true, true))
    {
      mvTop = mvCurr;
    }
#endif

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    PelUnitBuf pcYBuf(pu.chromaFormat, PelBuf(m_acYuvRefARMCTemplate[0], nCurBlkWidth, ARMC_MERGE_TEMPLATE_SIZE));
    getPredIBCBlk(pu, COMPONENT_Y, &currPic, mvTop, pcYBuf, filterIdx == 1);
#if JVET_AA0070_RRIBC
    pcYBuf.Y().flip(pu.cu->rribcFlipType);
#endif
#else
    const Pel* rec = recBuf.bufAt(pu.blocks[COMPONENT_Y].pos().offset(mvTop.hor, mvTop.ver));
    PelBuf pcYBuf = PelBuf(m_acYuvRefARMCTemplate[0], nCurBlkWidth, ARMC_MERGE_TEMPLATE_SIZE);
    Pel* pcY = pcYBuf.bufAt(0, 0);
    for (int k = 0; k < nCurBlkWidth; k++)
    {
      for (int l = 0; l < ARMC_MERGE_TEMPLATE_SIZE; l++)
      {
#if JVET_AA0070_RRIBC
        int recVal;
        if (pu.cu->rribcFlipType == 0)
        {
          recVal = rec[k + l * recBuf.stride];
        }
        else if (pu.cu->rribcFlipType == 1)
        {
          recVal = rec[nCurBlkWidth - 1 - k + l * recBuf.stride];
        }
        else
        {
          recVal = rec[k + (ARMC_MERGE_TEMPLATE_SIZE - 1 - l) * recBuf.stride];
        }
#else
        int recVal = rec[k + l * recBuf.stride];
#endif
        pcY[k + l * nCurBlkWidth] = recVal;
      }
    }
#endif
  }

  if (m_bARMCTemplateAvailabe[1])
  {
    Mv mvLeft(-ARMC_MERGE_TEMPLATE_SIZE, 0);
#if JVET_AA0070_RRIBC
    if (pu.cu->rribcFlipType == 1)
    {
      mvLeft.setHor(nCurBlkWidth);
    }
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    mvLeft <<= MV_FRACTIONAL_BITS_INTERNAL;
#endif
    mvLeft += mvCurr;

    MotionInfo miLeft;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    miLeft.mv[0] = mvLeft;
    miLeft.useAltHpelIf = pu.cu->imv == IMV_HPEL;
#else
    miLeft.mv[0] = Mv(mvLeft.hor << horShift, mvLeft.ver << verShift);
#endif
    miLeft.refIdx[0] = IBC_REF_IDX;

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    if (!PU::checkIsIBCCandidateValid(pu, miLeft, filterIdx, true, false))
    {
#if JVET_AA0070_RRIBC
      if (pu.cu->rribcFlipType == 1)
      {
        mvLeft.setHor(mvCurr.getHor() + ((nCurBlkWidth - ARMC_MERGE_TEMPLATE_SIZE) << MV_FRACTIONAL_BITS_INTERNAL));
      }
      else
#endif
      mvLeft = mvCurr;
    }
#else
#if JVET_AA0070_RRIBC
    if (pu.cu->rribcFlipType == 1)
    {
      if (!PU::checkIsIBCCandidateValid(pu, miLeft, true, false))
      {
        mvLeft.setHor(mvCurr.getHor() + nCurBlkWidth - ARMC_MERGE_TEMPLATE_SIZE);
      }
    }
    else
#endif
    if (!PU::checkIsIBCCandidateValid(pu, miLeft, true, false))
    {
      mvLeft = mvCurr;
    }
#endif

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    PelUnitBuf pcYBuf(pu.chromaFormat, PelBuf(m_acYuvRefARMCTemplate[1], ARMC_MERGE_TEMPLATE_SIZE, nCurBlkHeight));
    getPredIBCBlk(pu, COMPONENT_Y, &currPic, mvLeft, pcYBuf, filterIdx == 1);
#if JVET_AA0070_RRIBC
    pcYBuf.Y().flip(pu.cu->rribcFlipType);
#endif
#else
    PelBuf pcYBuf = PelBuf(m_acYuvRefARMCTemplate[1], ARMC_MERGE_TEMPLATE_SIZE, nCurBlkHeight);
    Pel* pcY = pcYBuf.bufAt(0, 0);
    const Pel* rec = recBuf.bufAt(pu.blocks[COMPONENT_Y].pos().offset(mvLeft.hor, mvLeft.ver));
    for (int k = 0; k < nCurBlkHeight; k++)
    {
      for (int l = 0; l < ARMC_MERGE_TEMPLATE_SIZE; l++)
      {
#if JVET_AA0070_RRIBC
        int recVal;
        if (pu.cu->rribcFlipType == 0)
        {
          recVal = rec[recBuf.stride * k + l];
        }
        else if (pu.cu->rribcFlipType == 1)
        {
          recVal = rec[recBuf.stride * k + ARMC_MERGE_TEMPLATE_SIZE - 1 - l];
        }
        else
        {
          recVal = rec[recBuf.stride * (nCurBlkHeight - 1 - k) + l];
        }
#else
        int recVal = rec[recBuf.stride * k + l];
#endif
        pcY[ARMC_MERGE_TEMPLATE_SIZE * k + l] = recVal;
      }
    }
#endif
  }
#endif
}
#endif

void InterPrediction::xFillIBCBuffer(CodingUnit &cu)
{
  for (auto &currPU : CU::traverseTUs(cu))
  {
    for (const CompArea &area : currPU.blocks)
    {
      if (!area.valid())
      {
        continue;
      }

      const int shiftSampleHor = ::getComponentScaleX(area.compID, cu.chromaFormat);
      const int shiftSampleVer = ::getComponentScaleY(area.compID, cu.chromaFormat);
#if JVET_Z0153_IBC_EXT_REF
      const int pux = area.x % (m_IBCBufferWidth  >> shiftSampleHor);
      const int puy = area.y % (m_ibcBufferHeight >> shiftSampleVer);
#else
      const unsigned int lcuWidth = cu.cs->slice->getSPS()->getMaxCUWidth();
      const int ctuSizeLog2Ver = floorLog2(lcuWidth) - shiftSampleVer;
      const int pux = area.x & ((m_IBCBufferWidth >> shiftSampleHor) - 1);
      const int puy = area.y & (( 1 << ctuSizeLog2Ver ) - 1);
#endif
      const CompArea dstArea = CompArea(area.compID, cu.chromaFormat, Position(pux, puy), Size(area.width, area.height));
      CPelBuf srcBuf = cu.cs->getRecoBuf(area);
      PelBuf dstBuf = m_IBCBuffer.getBuf(dstArea);

      dstBuf.copyFrom(srcBuf);
    }
  }
}

void InterPrediction::xIntraBlockCopy(PredictionUnit &pu, PelUnitBuf &predBuf, const ComponentID compID)
{
#if JVET_Z0153_IBC_EXT_REF
  const int shiftSampleHor = ::getComponentScaleX(compID, pu.chromaFormat);
  const int shiftSampleVer = ::getComponentScaleY(compID, pu.chromaFormat);
#else
  const unsigned int lcuWidth = pu.cs->slice->getSPS()->getMaxCUWidth();
  const int shiftSampleHor = ::getComponentScaleX(compID, pu.chromaFormat);
  const int shiftSampleVer = ::getComponentScaleY(compID, pu.chromaFormat);
  const int ctuSizeLog2Ver = floorLog2(lcuWidth) - shiftSampleVer;
#endif
  pu.bv = pu.mv[REF_PIC_LIST_0];
  pu.bv.changePrecision(MvPrecision::INTERNAL, MvPrecision::ONE);
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if (pu.cs->sps->getIBCFracFlag())
  {
    const int bvShiftHor = MV_FRACTIONAL_BITS_INTERNAL + ::getComponentScaleX(compID, pu.chromaFormat);
    const int bvShiftVer = MV_FRACTIONAL_BITS_INTERNAL + ::getComponentScaleY(compID, pu.chromaFormat);
    int xFrac = pu.mv[REF_PIC_LIST_0].hor & ((1 << bvShiftHor) - 1);
    int yFrac = pu.mv[REF_PIC_LIST_0].ver & ((1 << bvShiftVer) - 1);

    if (xFrac != 0 || yFrac != 0)
    {
      xPredInterBlk(compID, pu, pu.cu->slice->getPic(), pu.mv[0], predBuf, false, pu.cu->slice->clpRng(compID), false, true, REF_PIC_LIST_X);
      return;
    }
  }
#endif
  int refx, refy;
  if (compID == COMPONENT_Y)
  {
    refx = pu.Y().x + pu.bv.hor;
    refy = pu.Y().y + pu.bv.ver;
  }
  else
  {//Cb or Cr
    refx = pu.Cb().x + (pu.bv.hor >> shiftSampleHor);
    refy = pu.Cb().y + (pu.bv.ver >> shiftSampleVer);
  }
#if JVET_Z0153_IBC_EXT_REF
  refx = refx % (m_IBCBufferWidth  >> shiftSampleHor);
  refy = refy % (m_ibcBufferHeight >> shiftSampleVer);
  refx += (refx < 0) ? (m_IBCBufferWidth  >> shiftSampleHor) : 0;
  refy += (refy < 0) ? (m_ibcBufferHeight >> shiftSampleVer) : 0;
#else
  refx &= ((m_IBCBufferWidth >> shiftSampleHor) - 1);
  refy &= ((1 << ctuSizeLog2Ver) - 1);
#endif

#if JVET_Z0153_IBC_EXT_REF
  if (refy + predBuf.bufs[compID].height <= (m_ibcBufferHeight >> shiftSampleVer))
#else
  if (refx + predBuf.bufs[compID].width <= (m_IBCBufferWidth >> shiftSampleHor))
#endif
  {
    const CompArea srcArea = CompArea(compID, pu.chromaFormat, Position(refx, refy), Size(predBuf.bufs[compID].width, predBuf.bufs[compID].height));
    const CPelBuf refBuf = m_IBCBuffer.getBuf(srcArea);
    predBuf.bufs[compID].copyFrom(refBuf);
  }
  else
  {//wrap around
#if JVET_Z0153_IBC_EXT_REF
    int height = (m_ibcBufferHeight >> shiftSampleVer) - refy;
    CompArea srcArea = CompArea(compID, pu.chromaFormat, Position(refx, refy), Size(predBuf.bufs[compID].width, height));
    CPelBuf srcBuf = m_IBCBuffer.getBuf(srcArea);
    PelBuf dstBuf = PelBuf(predBuf.bufs[compID].bufAt(Position(0, 0)), predBuf.bufs[compID].stride, Size(predBuf.bufs[compID].width, height));
    dstBuf.copyFrom(srcBuf);

    height = refy + predBuf.bufs[compID].height - (m_ibcBufferHeight >> shiftSampleVer);
    srcArea = CompArea(compID, pu.chromaFormat, Position(refx, 0), Size(predBuf.bufs[compID].width, height));
    srcBuf = m_IBCBuffer.getBuf(srcArea);
    dstBuf = PelBuf(predBuf.bufs[compID].bufAt(Position(0, (m_ibcBufferHeight >> shiftSampleVer) - refy)), predBuf.bufs[compID].stride, Size(predBuf.bufs[compID].width, height));
    dstBuf.copyFrom(srcBuf);
#else
    int width = (m_IBCBufferWidth >> shiftSampleHor) - refx;
    CompArea srcArea = CompArea(compID, pu.chromaFormat, Position(refx, refy), Size(width, predBuf.bufs[compID].height));
    CPelBuf srcBuf = m_IBCBuffer.getBuf(srcArea);
    PelBuf dstBuf = PelBuf(predBuf.bufs[compID].bufAt(Position(0, 0)), predBuf.bufs[compID].stride, Size(width, predBuf.bufs[compID].height));
    dstBuf.copyFrom(srcBuf);

    width = refx + predBuf.bufs[compID].width - (m_IBCBufferWidth >> shiftSampleHor);
    srcArea = CompArea(compID, pu.chromaFormat, Position(0, refy), Size(width, predBuf.bufs[compID].height));
    srcBuf = m_IBCBuffer.getBuf(srcArea);
    dstBuf = PelBuf(predBuf.bufs[compID].bufAt(Position((m_IBCBufferWidth >> shiftSampleHor) - refx, 0)), predBuf.bufs[compID].stride, Size(width, predBuf.bufs[compID].height));
    dstBuf.copyFrom(srcBuf);
#endif
  }
#if JVET_AC0112_IBC_LIC && JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS

  if (pu.cu->ibcLicFlag
#if JVET_AC0112_IBC_CIIP
    && !pu.ibcCiipFlag
#endif
#if JVET_AC0112_IBC_GPM
    && !pu.ibcGpmFlag
#endif
    )
  {
    PelBuf dstBuf = predBuf.bufs[compID];
    xLocalIlluComp(pu, compID, pu.mv[0], dstBuf
#if JVET_AG0136_INTRA_TMP_LIC
                   , true
#endif
                   );
  }
#endif
}

void InterPrediction::resetIBCBuffer(const ChromaFormat chromaFormatIdc, const int ctuSize)
{
#if JVET_Z0153_IBC_EXT_REF
  const UnitArea area = UnitArea(chromaFormatIdc, Area(0, 0, m_IBCBufferWidth, m_ibcBufferHeight));
#else
  const UnitArea area = UnitArea(chromaFormatIdc, Area(0, 0, m_IBCBufferWidth, ctuSize));
#endif
  m_IBCBuffer.getBuf(area).fill(-1);
}

void InterPrediction::resetVPDUforIBC(const ChromaFormat chromaFormatIdc, const int ctuSize, const int vSize,
                                      const int xPos, const int yPos)
{
#if JVET_Z0153_IBC_EXT_REF
  return;
#else
#if JVET_Z0153_IBC_EXT_REF
  if(xPos == 0)
  {
    const UnitArea area = UnitArea(chromaFormatIdc, Area(0, yPos & (m_ibcBufferHeight - 1), m_IBCBufferWidth, ctuSize));
    m_IBCBuffer.getBuf(area).fill(-1);
  }

  const int leftBound = xPos - (ctuSize < 256 ? 3 * ctuSize : 2 * ctuSize);
  if(leftBound >= 0)
  {
    const UnitArea area = UnitArea(chromaFormatIdc, Area(leftBound % m_IBCBufferWidth, (yPos + ctuSize) % m_ibcBufferHeight, ctuSize, ctuSize));
    m_IBCBuffer.getBuf(area).fill(-1);
  }
#else
  const UnitArea area =
    UnitArea(chromaFormatIdc, Area(xPos & (m_IBCBufferWidth - 1), yPos & (ctuSize - 1), vSize, vSize));
  m_IBCBuffer.getBuf(area).fill(-1);
#endif
#endif
}

bool InterPrediction::isLumaBvValid(const int ctuSize, const int xCb, const int yCb, const int width, const int height, const int xBv, const int yBv)
{
#if JVET_Z0153_IBC_EXT_REF
  int refTLx = xCb + xBv;
  int refTLy = yCb + yBv;
#else
  if(((yCb + yBv) & (ctuSize - 1)) + height > ctuSize)
  {
    return false;
  }
  int refTLx = xCb + xBv;
  int refTLy = (yCb + yBv) & (ctuSize - 1);
#endif
  PelBuf buf = m_IBCBuffer.Y();
  for(int x = 0; x < width; x += 4)
  {
    for(int y = 0; y < height; y += 4)
    {
#if JVET_Z0153_IBC_EXT_REF
      if(buf.at((x + refTLx) % m_IBCBufferWidth, (y + refTLy) % m_ibcBufferHeight) == -1)
      {
        return false;
      }
      if(buf.at((x + 3 + refTLx) % m_IBCBufferWidth, (y + refTLy) % m_ibcBufferHeight) == -1)
      {
        return false;
      }
      if(buf.at((x + refTLx) % m_IBCBufferWidth, (y + 3 + refTLy) % m_ibcBufferHeight) == -1)
      {
        return false;
      }
      if(buf.at((x + 3 + refTLx) % m_IBCBufferWidth, (y + 3 + refTLy) % m_ibcBufferHeight) == -1)
      {
        return false;
      }
#else
      if(buf.at((x + refTLx) & (m_IBCBufferWidth - 1), y + refTLy) == -1) return false;
      if(buf.at((x + 3 + refTLx) & (m_IBCBufferWidth - 1), y + refTLy) == -1) return false;
      if(buf.at((x + refTLx) & (m_IBCBufferWidth - 1), y + 3 + refTLy) == -1) return false;
      if(buf.at((x + 3 + refTLx) & (m_IBCBufferWidth - 1), y + 3 + refTLy) == -1) return false;
#endif
    }
  }
  return true;
}

#if JVET_AC0112_IBC_GPM
void InterPrediction::motionCompensationIbcGpm( CodingUnit &cu, MergeCtx &ibcGpmMrgCtx, IntraPrediction* pcIntraPred)
{
//  if ((int)(cu.firstPU->ibcGpmMergeIdx0)-IBC_GPM_MAX_NUM_UNI_CANDS > 0 || (int)(cu.firstPU->ibcGpmMergeIdx1)-IBC_GPM_MAX_NUM_UNI_CANDS > 0)
//  {
//    pcIntraPred->deriveDimdMode(cu.cs->picture->getRecoBuf(cu.Y()), cu.Y(), cu);
//    cu.timdInfo.modes[0] = pcIntraPred->deriveTimdMode(cu.cs->picture->getRecoBuf(cu.Y()), cu.Y(), cu);
//  }

#if JVET_AJ0107_GPM_SHAPE_ADAPT
  const uint8_t splitDir = g_ibcGpmSplitDir[cu.firstPU->ibcGpmSplitDir];
#else
  const uint8_t splitDir = cu.firstPU->ibcGpmSplitDir;
#endif
  const uint8_t candIdx0 = cu.firstPU->ibcGpmMergeIdx0;
  const uint8_t candIdx1 = cu.firstPU->ibcGpmMergeIdx1;
  //const uint8_t bldIdx = cu.firstPU->ibcGpmBldIdx;

  for( auto &pu : CU::traversePUs( cu ) )
  {
    const UnitArea localUnitArea( cu.cs->area.chromaFormat, Area( 0, 0, pu.lwidth(), pu.lheight() ) );
    PelUnitBuf tmpGeoBuf0 = m_geoPartBuf[0].getBuf( localUnitArea );
    PelUnitBuf tmpGeoBuf1 = m_geoPartBuf[1].getBuf( localUnitArea );
    PelUnitBuf predBuf = cu.cs->getPredBuf( pu );
    const bool chroma = isChromaEnabled(cu.chromaFormat) && cu.Cb().valid();
    int orgMergeIdx = pu.mergeIdx;

    bool isIntra0 = candIdx0 >= IBC_GPM_MAX_NUM_UNI_CANDS;
    bool isIntra1 = candIdx1 >= IBC_GPM_MAX_NUM_UNI_CANDS;
    if (isIntra0)
    {
      uint8_t mpmList[GEO_MAX_NUM_INTRA_CANDS];

#if JVET_AJ0107_GPM_SHAPE_ADAPT
      PU::getGeoIntraMPMs(pu, mpmList, splitDir, g_geoTmShape[0][g_geoParams[g_ibcGpmSplitDir[pu.ibcGpmSplitDir]].angleIdx]);
#else
      PU::getGeoIntraMPMs(pu, mpmList, splitDir, g_geoTmShape[0][g_geoParams[pu.ibcGpmSplitDir].angleIdx]);
#endif
      pu.intraDir[ChannelType::LUMA] = mpmList[candIdx0 - IBC_GPM_MAX_NUM_UNI_CANDS];
      pcIntraPred->initIntraPatternChType(cu, pu.Y());
      pcIntraPred->predIntraAng(COMPONENT_Y, tmpGeoBuf0.Y(), pu);
      pu.intraDir[ChannelType::LUMA] = DC_IDX;
      pu.intraDir[ChannelType::CHROMA] = PLANAR_IDX;
      if (chroma)
      {
        pu.intraDir[ChannelType::CHROMA] = mpmList[candIdx0 - IBC_GPM_MAX_NUM_UNI_CANDS];
        pcIntraPred->initIntraPatternChType(cu, pu.Cb());
        pcIntraPred->predIntraAng(COMPONENT_Cb, tmpGeoBuf0.Cb(), pu);
        pcIntraPred->initIntraPatternChType(cu, pu.Cr());
        pcIntraPred->predIntraAng(COMPONENT_Cr, tmpGeoBuf0.Cr(), pu);
        pu.intraDir[ChannelType::CHROMA] = PLANAR_IDX;
      }
    }
    else
    {
      ibcGpmMrgCtx.setMergeInfo( pu, candIdx0 );
      PU::spanMotionInfo(pu, ibcGpmMrgCtx);
      motionCompensation(pu, tmpGeoBuf0, REF_PIC_LIST_0, true, chroma, nullptr, false);
    }

    if (isIntra1)
    {
      uint8_t mpmList[GEO_MAX_NUM_INTRA_CANDS];
#if JVET_AJ0107_GPM_SHAPE_ADAPT
      PU::getGeoIntraMPMs(pu, mpmList, splitDir, g_geoTmShape[1][g_geoParams[g_ibcGpmSplitDir[pu.ibcGpmSplitDir]].angleIdx]);
#else
      PU::getGeoIntraMPMs(pu, mpmList, splitDir, g_geoTmShape[1][g_geoParams[pu.ibcGpmSplitDir].angleIdx]);
#endif
      pu.intraDir[ChannelType::LUMA] = mpmList[candIdx1 - IBC_GPM_MAX_NUM_UNI_CANDS];
      pcIntraPred->initIntraPatternChType(cu, pu.Y());
      pcIntraPred->predIntraAng(COMPONENT_Y, tmpGeoBuf1.Y(), pu);
      pu.intraDir[ChannelType::LUMA] = DC_IDX;
      pu.intraDir[ChannelType::CHROMA] = PLANAR_IDX;
      if (chroma)
      {
        pu.intraDir[ChannelType::CHROMA] = mpmList[candIdx1 - IBC_GPM_MAX_NUM_UNI_CANDS];
        pcIntraPred->initIntraPatternChType(cu, pu.Cb());
        pcIntraPred->predIntraAng(COMPONENT_Cb, tmpGeoBuf1.Cb(), pu);
        pcIntraPred->initIntraPatternChType(cu, pu.Cr());
        pcIntraPred->predIntraAng(COMPONENT_Cr, tmpGeoBuf1.Cr(), pu);
        pu.intraDir[ChannelType::CHROMA] = PLANAR_IDX;
      }
    }
    else
    {
      ibcGpmMrgCtx.setMergeInfo( pu, candIdx1 );
      PU::spanMotionInfo(pu, ibcGpmMrgCtx);
      motionCompensation(pu, tmpGeoBuf1, REF_PIC_LIST_0, true, chroma, nullptr, false);
    }
    weightedGeoBlk(pu, splitDir, ChannelType::LUMA, predBuf, tmpGeoBuf0, tmpGeoBuf1, true);
    if (chroma)
    {
      weightedGeoBlk(pu, splitDir, ChannelType::CHROMA, predBuf, tmpGeoBuf0, tmpGeoBuf1, true);
    }
    pu.mergeIdx = orgMergeIdx;
    ibcGpmMrgCtx.setMergeInfo( pu, pu.mergeIdx );
    pu.intraDir[ChannelType::LUMA] = DC_IDX;
    pu.intraDir[ChannelType::CHROMA] = PLANAR_IDX;
  }
}

#if JVET_AA0070_RRIBC
void  InterPrediction::adjustIbcMergeRribcCand(PredictionUnit &pu, MergeCtx& mrgCtx, uint32_t startPos, uint32_t endPos, bool* isSkipThisCand)
{
  if (mrgCtx.numValidMergeCand <= 1)
  {
    return;
  }

  uint32_t rdCandList[IBC_MRG_MAX_NUM_CANDS];
  Distortion candCostList[IBC_MRG_MAX_NUM_CANDS];
  for (uint32_t i = 0; i < IBC_MRG_MAX_NUM_CANDS; i++)
  {
    rdCandList[i] = i;
    candCostList[i] = MAX_UINT;
  }

  Distortion uiCost;
  int candNumNoRribc = 0;
  bool noNeedSort = true;
  for (uint32_t uiMergeCand = startPos; uiMergeCand < endPos; ++uiMergeCand)
  {
    uiCost = 0;
    if (mrgCtx.mvFieldNeighbours[uiMergeCand][0].mv.hor == 0 && mrgCtx.mvFieldNeighbours[uiMergeCand][1].mv.ver == 0)
    {
      break;
    }
    if (candNumNoRribc >= mrgCtx.numValidMergeCand)
    {
      break;
    }
    if (mrgCtx.rribcFlipTypes[uiMergeCand] > 0)
    {
      uiCost = MAX_UINT - 1;
      if (noNeedSort && uiMergeCand < mrgCtx.numValidMergeCand)
      {
        noNeedSort = false;
      }
    }
    else
    {
      candNumNoRribc++;
      uiCost = uiMergeCand;
    }
    updateCandList(uiMergeCand, uiCost, IBC_MRG_MAX_NUM_CANDS, rdCandList, candCostList);
  }
  if (!noNeedSort)
  {
    updateIBCCandInfo(pu, mrgCtx, rdCandList, startPos, endPos);
    if (isSkipThisCand)
    {
      for (int i = 0; i < mrgCtx.numValidMergeCand; i++)
      {
        isSkipThisCand[i] = isSkipThisCand[rdCandList[i]];
      }
    }
  }
}
#endif
#endif

bool InterPrediction::xPredInterBlkRPR(const ScalingRatio scalingRatio, const SPS &sps, const PPS &pps, const CompArea &blk,
                                       const Picture *refPic, const Mv &mv, Pel *dst, const ptrdiff_t dstStride,
                                       const bool bi, const bool wrapRef, const ClpRng &clpRng,
                                       const InterpolationFilter::Filter filterIndex, const bool useAltHpelIf)
{
  const ChromaFormat  chFmt = blk.chromaFormat;
  const ComponentID compID = blk.compID;
  const bool          rndRes = !bi;

  int shiftHor = MV_FRACTIONAL_BITS_INTERNAL + (isLuma(compID) ? 0 : 1);
  int shiftVer = MV_FRACTIONAL_BITS_INTERNAL + (isLuma(compID) ? 0 : 1);

  int width = blk.width;
  int height = blk.height;
  CPelBuf refBuf;

  const bool scaled = refPic->isRefScaled( &sps, &pps );

  if( scaled )
  {
    int row, col;
    int refPicWidth = refPic->getPicWidthInLumaSamples();
    int refPicHeight = refPic->getPicHeightInLumaSamples();

    InterpolationFilter::Filter xFilter       = filterIndex;
    InterpolationFilter::Filter yFilter       = filterIndex;

#if JVET_AE0150_SMALL_SCALE_RPR_FILTERS
    const int rprThreshold3 = (1 << ScalingRatio::BITS) * 11 / 10; // 1.1 ~ 1.35 --> use RPR3, the 1.35x filter
    const int rprThreshold1 = (1 << ScalingRatio::BITS) * 27 / 20; // 1.35 ~ 1.75 --> use RPR1, the 1.5x filter
#else
    const int rprThreshold1 = (1 << ScalingRatio::BITS) * 5 / 4;
#endif
    const int rprThreshold2 = (1 << ScalingRatio::BITS) * 7 / 4; // > 1.75 --> use RPR2, the 2x filter

    if (filterIndex == InterpolationFilter::Filter::DEFAULT || !isLuma(compID)
#if IF_12TAP
       || filterIndex == InterpolationFilter::Filter::DEFAULT_12TAP
#endif
      )
    {
      if (scalingRatio.x > rprThreshold2)
      {
        xFilter = InterpolationFilter::Filter::RPR2;
      }
      else if (scalingRatio.x > rprThreshold1)
      {
        xFilter = InterpolationFilter::Filter::RPR1;
      }
#if JVET_AE0150_SMALL_SCALE_RPR_FILTERS
      else if (scalingRatio.x > rprThreshold3)
      {
        xFilter = InterpolationFilter::Filter::RPR3;
      }
#endif

      if (scalingRatio.y > rprThreshold2)
      {
        yFilter = InterpolationFilter::Filter::RPR2;
      }
      else if (scalingRatio.y > rprThreshold1)
      {
        yFilter = InterpolationFilter::Filter::RPR1;
      }
#if JVET_AE0150_SMALL_SCALE_RPR_FILTERS
      else if (scalingRatio.y > rprThreshold3)
      {
        yFilter = InterpolationFilter::Filter::RPR3;
      }
#endif
    }
    else if (filterIndex == InterpolationFilter::Filter::AFFINE)
    {
      if (scalingRatio.x > rprThreshold2)
      {
        xFilter = InterpolationFilter::Filter::AFFINE_RPR2;
      }
      else if (scalingRatio.x > rprThreshold1)
      {
        xFilter = InterpolationFilter::Filter::AFFINE_RPR1;
      }
#if JVET_AE0150_SMALL_SCALE_RPR_FILTERS
      else if (scalingRatio.x > rprThreshold3)
      {
        xFilter = InterpolationFilter::Filter::AFFINE_RPR3;
      }
#endif

      if (scalingRatio.y > rprThreshold2)
      {
        yFilter = InterpolationFilter::Filter::AFFINE_RPR2;
      }
      else if (scalingRatio.y > rprThreshold1)
      {
        yFilter = InterpolationFilter::Filter::AFFINE_RPR1;
      }
#if JVET_AE0150_SMALL_SCALE_RPR_FILTERS
      else if (scalingRatio.y > rprThreshold3)
      {
        yFilter = InterpolationFilter::Filter::AFFINE_RPR3;
      }
#endif
    }

    if (useAltHpelIf)
    {
      if (xFilter == InterpolationFilter::Filter::DEFAULT && scalingRatio.x == SCALE_1X.x)
      {
        xFilter = InterpolationFilter::Filter::HALFPEL_ALT;
      }
      if (yFilter == InterpolationFilter::Filter::DEFAULT && scalingRatio.y == SCALE_1X.y)
      {
        yFilter = InterpolationFilter::Filter::HALFPEL_ALT;
      }
    }
    const int posShift = ScalingRatio::BITS - 4;


    const uint32_t scaleX = ::getComponentScaleX(compID, chFmt);
    const uint32_t scaleY = ::getComponentScaleY(compID, chFmt);

    const int64_t posX =
      ((blk.pos().x << scaleX) - (pps.getScalingWindow().getWindowLeftOffset() * SPS::getWinUnitX(chFmt))) >> scaleX;
    const int64_t posY =
      ((blk.pos().y << scaleY) - (pps.getScalingWindow().getWindowTopOffset() * SPS::getWinUnitY(chFmt))) >> scaleY;

    int addX =
      isLuma(compID) ? 0 : int(1 - sps.getHorCollocatedChromaFlag()) * 8 * (scalingRatio.x - SCALE_1X.x);
    int addY =
      isLuma(compID) ? 0 : int(1 - sps.getVerCollocatedChromaFlag()) * 8 * (scalingRatio.y - SCALE_1X.y);

    int boundLeft   = 0;
    int boundRight  = refPicWidth >> scaleX;
    int boundTop    = 0;
    int boundBottom = refPicHeight >> scaleY;
    if( refPic->subPictures.size() > 1 )
    {
      const SubPic& curSubPic = pps.getSubPicFromPos(blk.lumaPos());
      if( curSubPic.getTreatedAsPicFlag() )
      {
        boundLeft   = curSubPic.getSubPicLeft() >> scaleX;
        boundRight  = curSubPic.getSubPicRight() >> scaleX;
        boundTop    = curSubPic.getSubPicTop() >> scaleY;
        boundBottom = curSubPic.getSubPicBottom() >> scaleY;
      }
    }

    int64_t x0Int;
    int64_t y0Int;

    x0Int = ((posX << (4 + scaleX)) + mv.getHor()) * (int64_t) scalingRatio.x + addX;
    x0Int += (int64_t)(refPic->getScalingWindow().getWindowLeftOffset() * SPS::getWinUnitX(chFmt)) << (posShift + 8);

    y0Int = ((posY << (4 + scaleY)) + mv.getVer()) * (int64_t) scalingRatio.y + addY;
    y0Int += (int64_t)(refPic->getScalingWindow().getWindowTopOffset() * SPS::getWinUnitY(chFmt)) << ((posShift + 8));

    const int extSize = isLuma( compID ) ? 1 : 2;

    const int vFilterSize =
        (xFilter == InterpolationFilter::Filter::DMVR) ? NTAPS_BILINEAR :
#if IF_12TAP
        (isLuma( compID ) ? NTAPS_LUMA_12TAP : NTAPS_CHROMA_6TAP);
#else
        (isLuma( compID ) ? NTAPS_LUMA : NTAPS_CHROMA);
#endif

#if JVET_AA0096_MC_BOUNDARY_PADDING
    int offset = PIC_MARGIN / 2;
    offset += MC_PAD_SIZE;
#else
    const int offset = PIC_MARGIN / 2;
#endif
    boundLeft   -= (((int)sps.getMaxCUWidth() + offset) >> scaleX);
    boundTop    -= (((int)sps.getMaxCUHeight() + offset) >> scaleY);
    boundRight  += (offset >> scaleX);
    boundBottom += (offset >> scaleY);
    int64_t rightShiftX = posShift + 8 + scaleX - shiftHor;
    int64_t rightShiftY = posShift + 8 + scaleY - shiftVer;
    int64_t offsetX = ((int64_t)1) << (rightShiftX - 1);
    int64_t offsetY = ((int64_t)1) << (rightShiftY - 1);
    int xInt0 = (int32_t)((x0Int + offsetX) >> rightShiftX) >> shiftHor;
    int yInt0 = (int32_t)((y0Int + offsetY) >> rightShiftY) >> shiftVer;
    xInt0 = std::min( std::max( boundLeft, xInt0 ), boundRight );
    yInt0 = std::min( std::max( boundTop, yInt0 ), boundBottom );
    int refHeight = ((int32_t)(((int64_t)((height - 1) << (4 + scaleY)) * (int64_t)scalingRatio.y) >> rightShiftY) >> shiftVer) + 1;
    refHeight = std::max<int>( 1, refHeight );

    int tmpStride = width;
    int xInt = 0, yInt = 0;

    for( col = 0; col < width; col++ )
    {
      int xFrac = (int32_t)((x0Int + (int64_t)(col << (4 + scaleX)) * (int64_t)scalingRatio.x + offsetX) >> rightShiftX);
      xInt = xFrac >> shiftHor;
      xInt = std::min( std::max( boundLeft, xInt ), boundRight );
      xFrac &= ((1 << shiftHor) - 1);
      CHECK( xInt0 > xInt, "Wrong horizontal starting point" );

      Position offset = Position( xInt, yInt0 );
      refBuf = refPic->getRecoBuf( CompArea( compID, chFmt, offset, Size( 1, refHeight ) ), wrapRef );

      Pel *const tempBuf = m_filteredBlockTmpRPR + col;

      m_if.filterHor(compID, (Pel *) refBuf.buf - ((vFilterSize >> 1) - 1) * refBuf.stride, refBuf.stride, tempBuf,
                     tmpStride, 1, refHeight + vFilterSize - 1 + extSize, xFrac, false, clpRng, xFilter);
    }

    for( row = 0; row < height; row++ )
    {
      int yFrac = (int32_t)((y0Int + (int64_t)(row << (4 + scaleY)) * (int64_t)scalingRatio.y + offsetY) >> rightShiftY);
      yInt = yFrac >> shiftVer;
      yInt = std::min( std::max( boundTop, yInt ), boundBottom );
      yFrac &= ((1 << shiftVer) - 1);
      CHECK( yInt0 > yInt, "Wrong vertical starting point" );

      const Pel *const tempBuf = m_filteredBlockTmpRPR + (yInt - yInt0) * tmpStride;

      JVET_J0090_SET_CACHE_ENABLE( false );
      m_if.filterVer(compID, tempBuf + ((vFilterSize >> 1) - 1) * tmpStride, tmpStride, dst + row * dstStride,
                     dstStride, width, 1, yFrac, false, rndRes, clpRng, yFilter);
      JVET_J0090_SET_CACHE_ENABLE( true );
    }
  }

  return scaled;
}
#if INTER_LIC
void InterPrediction::xLocalIlluComp(const PredictionUnit& pu,
                                     const ComponentID     compID,
                                     const Picture&        refPic,
                                     const Mv&             mv,
                                     const bool            biPred,
                                     PelBuf&               dstBuf
                                     , const ScalingRatio* scalingRatio
)
{
  Pel* refLeftTemplate = m_pcLICRefLeftTemplate[0][compID];  // alway using L0 buffer because the function is only called for uni-pred
  Pel* refAboveTemplate = m_pcLICRefAboveTemplate[0][compID];
  Pel* recLeftTemplate = m_pcLICRecLeftTemplate[compID];
  Pel* recAboveTemplate = m_pcLICRecAboveTemplate[compID];
  int numTemplate[2] = { 0 , 0 }; // 0:Above, 1:Left
#if JVET_AG0276_NLIC
  static int shift_s, scale_s, offset_s;
  if (!m_skipDoLic)
#endif
  xGetSublkTemplate(*pu.cu, compID, refPic, mv, pu.blocks[compID].width, pu.blocks[compID].height, 0, 0, numTemplate, refLeftTemplate, refAboveTemplate, recLeftTemplate, recAboveTemplate
    , scalingRatio
  );

  m_fillLicTpl[compID] = true;
  int shift = 0, scale = 0, offset = 0;
#if JVET_AG0276_NLIC
  if (m_skipDoLic)
  {
    shift = shift_s; scale = scale_s; offset = offset_s;
  }
  else
  {
#endif
    xGetLICParamGeneral(*pu.cu, compID, numTemplate, refLeftTemplate, refAboveTemplate, recLeftTemplate, recAboveTemplate, shift, scale, offset
    );
#if JVET_AG0276_NLIC
  shift_s = shift; scale_s = scale; offset_s = offset;
  }
#endif
  if (!biPred)
  {
    if (!m_isAddHypMC)
    {
      m_scale[m_iRefListIdx][compID] = scale;
      m_offset[m_iRefListIdx][compID] = offset;
    }
  }
  const ClpRng& clpRng = pu.cu->cs->slice->clpRng(compID);
  dstBuf.linearTransform(scale, shift, offset, true, clpRng);
}

void InterPrediction::xGetSublkTemplate(const CodingUnit& cu,
                                        const ComponentID compID,
                                        const Picture&    refPic,
                                        const Mv&         mv,
                                        const int         sublkWidth,
                                        const int         sublkHeight,
                                        const int         posW,
                                        const int         posH,
                                        int*              numTemplate,
                                        Pel*              refLeftTemplate,
                                        Pel*              refAboveTemplate,
                                        Pel*              recLeftTemplate,
                                        Pel*              recAboveTemplate
                                        , const ScalingRatio* scalingRatio
)
{
  const int       bitDepth = cu.cs->sps->getBitDepth(toChannelType(compID));
  const int       precShift = std::max(0, bitDepth - 12);

  const Picture&  currPic = *cu.cs->picture;
  const CodingUnit* const cuAbove = cu.cs->getCU(cu.blocks[compID].pos().offset(0, -1), toChannelType(compID));
  const CodingUnit* const cuLeft = cu.cs->getCU(cu.blocks[compID].pos().offset(-1, 0), toChannelType(compID));
  const CPelBuf recBuf = cuAbove || cuLeft ? currPic.getRecoBuf(cu.cs->picture->blocks[compID]) : CPelBuf();
  const CPelBuf refBuf = cuAbove || cuLeft ? refPic.getRecoBuf(refPic.blocks[compID]) : CPelBuf();

  std::vector<Pel>& invLUT = m_pcReshape->getInvLUT();

#if INTER_LIC
  bool bInvLUT = isLuma(compID) && cu.cs->picHeader->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag();
#endif
  // above
  if (cuAbove && posH == 0)
  {
    xGetPredBlkTpl<true>(cu, compID, refBuf, mv, posW, posH, sublkWidth, refAboveTemplate
     , &refPic
     , scalingRatio
      );
#if INTER_LIC
    numTemplate[0] += sublkWidth;
    if (precShift)
    {
      for (int k = posW; k < posW + sublkWidth; k++)
      {
        int refVal = refAboveTemplate[k];
        refVal >>= precShift;
        refAboveTemplate[k] = refVal;
      }
    }
    if (!m_fillLicTpl[compID])
    {
      const Pel* rec = recBuf.bufAt(cu.blocks[compID].pos().offset(0, -1));
      if (bInvLUT)
      {
        for (int k = posW; k < posW + sublkWidth; k++)
        {
          int recVal = rec[k];
          recVal = invLUT[recVal];
          recVal >>= precShift;
          recAboveTemplate[k] = recVal;
        }
      }
      else
      {
        for (int k = posW; k < posW + sublkWidth; k++)
        {
          int recVal = rec[k];
          recVal >>= precShift;
          recAboveTemplate[k] = recVal;
        }
      }
    }
#else
    const Pel*    rec = recBuf.bufAt(cu.blocks[compID].pos().offset(0, -1));
    for (int k = posW; k < posW + sublkWidth; k++)
    {
      int refVal = refAboveTemplate[k];
      int recVal = rec[k];

      if (isLuma(compID) && cu.cs->picHeader->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())
      {
        recVal = invLUT[recVal];
      }

      recVal >>= precShift;
      refVal >>= precShift;

      refAboveTemplate[k] = refVal;
      recAboveTemplate[k] = recVal;
      numTemplate[0]++;
    }
#endif
  }

  // left
  if (cuLeft && posW == 0)
  {
    xGetPredBlkTpl<false>(cu, compID, refBuf, mv, posW, posH, sublkHeight, refLeftTemplate
      , &refPic
      , scalingRatio
      );
#if INTER_LIC
    numTemplate[1] += sublkHeight;
    if (precShift)
    {
      for (int k = posH; k < posH + sublkHeight; k++)
      {
        int refVal = refLeftTemplate[k];
        refVal >>= precShift;
        refLeftTemplate[k] = refVal;
      }
    }
    if (!m_fillLicTpl[compID])
    {
      const Pel* rec = recBuf.bufAt(cu.blocks[compID].pos().offset(-1, 0));
      if (bInvLUT)
      {
        for (int k = posH; k < posH + sublkHeight; k++)
        {
          int recVal = rec[recBuf.stride * k];
          recVal = invLUT[recVal];
          recVal >>= precShift;
          recLeftTemplate[k] = recVal;
        }
      }
      else
      {
        for (int k = posH; k < posH + sublkHeight; k++)
        {
          int recVal = rec[recBuf.stride * k];
          recVal >>= precShift;
          recLeftTemplate[k] = recVal;
        }
      }
    }
#else
    const Pel*    rec = recBuf.bufAt(cu.blocks[compID].pos().offset(-1, 0));

    for (int k = posH; k < posH + sublkHeight; k++)
    {
      int refVal = refLeftTemplate[k];
      int recVal = rec[recBuf.stride * k];

      if (isLuma(compID) && cu.cs->picHeader->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())
      {
        recVal = invLUT[recVal];
      }

      recVal >>= precShift;
      refVal >>= precShift;

      refLeftTemplate[k] = refVal;
      recLeftTemplate[k] = recVal;
      numTemplate[1]++;
    }
#endif
  }
}
#endif
#if INTER_LIC || JVET_AC0112_IBC_LIC
void InterPrediction::xGetLICParamGeneral(const CodingUnit& cu,
                                          const ComponentID compID,
                                          int*              numTemplate,
                                          Pel*              refLeftTemplate,
                                          Pel*              refAboveTemplate,
                                          Pel*              recLeftTemplate,
                                          Pel*              recAboveTemplate,
                                          int&              shift,
                                          int&              scale,
                                          int&              offset
)
{
  const int       cuWidth = cu.blocks[compID].width;
  const int       cuHeight = cu.blocks[compID].height;

  const int       bitDepth = cu.cs->sps->getBitDepth(toChannelType(compID));
  const int       precShift = std::max(0, bitDepth - 12);
  const int       maxNumMinus1 = 30 - 2 * std::min(bitDepth, 12) - 1;
  const int       minDimBit = 
                              floorLog2(std::min(cuHeight, cuWidth));
  const int       minDim = 1 << minDimBit;
  int             minStepBit = minDim > 8 ? 1 : 0;
  while (minDimBit > minStepBit + maxNumMinus1) 
  { 
    minStepBit++; 
  } //make sure log2(2*minDim/tmpStep) + 2*min(bitDepth,12) <= 30
  const int       numSteps = minDim >> minStepBit;
  const int       dimShift = minDimBit - minStepBit;

  //----- get correlation data -----
  int x = 0, y = 0, xx = 0, xy = 0, cntShift = 0;
  // above
  if (numTemplate[0] != 0)
  {
    for (int k = 0; k < numSteps; k++)
    {
      CHECK(((k * cuWidth) >> dimShift) >= cuWidth, "Out of range");

      int refVal = refAboveTemplate[((k * cuWidth) >> dimShift)];
      int recVal = recAboveTemplate[((k * cuWidth) >> dimShift)];
      x += refVal;
      y += recVal;
      xx += refVal * refVal;
      xy += refVal * recVal;
    }
    cntShift = dimShift;
  }

  // left
  if (numTemplate[1] != 0)
  {
    for (int k = 0; k < numSteps; k++)
    {
      CHECK(((k * cuHeight) >> dimShift) >= cuHeight, "Out of range");

      int refVal = refLeftTemplate[((k * cuHeight) >> dimShift)];
      int recVal = recLeftTemplate[((k * cuHeight) >> dimShift)];
      x += refVal;
      y += recVal;
      xx += refVal * refVal;
      xy += refVal * recVal;
    }

    cntShift += (cntShift ? 1 : dimShift);
  }
  //----- determine scale and offset -----
  shift = m_licShift;
  if (cntShift == 0)
  {
    scale = (1 << shift);
    offset = 0;
#if INTRA_OBMC
#if INTER_LIC
    if (!m_isAddHypMC)
    {
#endif
    m_shift[0][compID] = shift;
    m_scale[0][compID] = scale;
    m_offset[0][compID] = offset;
#if INTER_LIC
    }
#endif
#endif
    return;
  }

  const int cropShift = std::max(0, bitDepth - precShift + cntShift - 15);
  const int xzOffset = (xx >> m_licRegShift);
  const int sumX = x << precShift;
  const int sumY = y << precShift;
  const int sumXX = ((xx + xzOffset) >> (cropShift << 1)) << cntShift;
  const int sumXY = ((xy + xzOffset) >> (cropShift << 1)) << cntShift;
  const int sumXsumX = (x >> cropShift) * (x >> cropShift);
  const int sumXsumY = (x >> cropShift) * (y >> cropShift);
  int a1 = sumXY - sumXsumY;
  int a2 = sumXX - sumXsumX;
  int scaleShiftA2 = getMSB(abs(a2)) - 6;
  int scaleShiftA1 = scaleShiftA2 - m_licShiftDiff;
  scaleShiftA2 = std::max(0, scaleShiftA2);
  scaleShiftA1 = std::max(0, scaleShiftA1);
  const int scaleShiftA = scaleShiftA2 + 15 - shift - scaleShiftA1;
  a1 = a1 >> scaleShiftA1;
  a2 = Clip3(0, 63, a2 >> scaleShiftA2);
  scale = int((int64_t(a1) * int64_t(m_licMultApprox[a2])) >> scaleShiftA);
  scale = Clip3(0, 1 << (shift + 2), scale);
  const int maxOffset = (1 << (bitDepth - 1)) - 1;
  const int minOffset = -1 - maxOffset;
  offset = (sumY - ((scale * sumX) >> shift) + ((1 << (cntShift)) >> 1)) >> cntShift;
  offset = Clip3(minOffset, maxOffset, offset);
#if INTRA_OBMC
#if INTER_LIC
  if (!m_isAddHypMC)
  {
#endif
  m_shift[0][compID] = shift;
  m_scale[0][compID] = scale;
  m_offset[0][compID] = offset;
#if INTER_LIC
  }
#endif
#endif
}
#endif

#if INTER_LIC || JVET_AC0112_IBC_LIC
template <bool trueAfalseL>
void InterPrediction::xGetPredBlkTpl(const CodingUnit& cu, const ComponentID compID, const CPelBuf& refBuf, const Mv& mv, const int posW, const int posH, const int tplSize, Pel* predBlkTpl
  , const Picture*             refPic
  , const ScalingRatio* scalingRatio
)
{
  if (cu.cs->sps->getRprEnabledFlag() && refPic)
  {
    if (refPic->isRefScaled(cu.cs->sps, cu.cs->pps))
    {
      Position tmpPos = trueAfalseL ? cu.blocks[compID].pos().offset(posW, posH - 1) : cu.blocks[compID].pos().offset(posW - 1, posH);
      Size     tmpSize = trueAfalseL ? Size(tplSize, 1) : Size(1, tplSize);
      Pel*     dest = trueAfalseL ? predBlkTpl + posW : predBlkTpl + posH;
      int      destStride = trueAfalseL ? tplSize : 1;

      bool  wrapRef = false;
      if (refPic->isWrapAroundEnabled(cu.cs->sps, cu.cs->pps))
      {
        Mv rcMv = mv;
        wrapRef = wrapClipMv(rcMv, tmpPos, tmpSize, cu.cs->sps, cu.cs->pps);
      }
      xPredInterBlkRPR(*scalingRatio, *cu.cs->sps, *cu.cs->pps, CompArea(compID, cu.chromaFormat, tmpPos, tmpSize),
        refPic, mv, dest, destStride, false, wrapRef, cu.slice->clpRng(compID),
#if IF_12TAP
        InterpolationFilter::Filter::DEFAULT_12TAP
#else
        InterpolationFilter::Filter::DEFAULT
#endif
        , false);
      return;
    }
}
#if INTER_LIC
  const int lumaShift = (m_useHighPrecMv ? 4 : 2) + MV_FRACTIONAL_BITS_DIFF;
#else
  const int lumaShift = 2 + MV_FRACTIONAL_BITS_DIFF;
#endif
  const int horShift = (lumaShift + ::getComponentScaleX(compID, cu.chromaFormat));
  const int verShift = (lumaShift + ::getComponentScaleY(compID, cu.chromaFormat));

  const int xInt = mv.getHor() >> horShift;
  const int yInt = mv.getVer() >> verShift;
  const int xFrac = mv.getHor() & ((1 << horShift) - 1);
  const int yFrac = mv.getVer() & ((1 << verShift) - 1);

  const Pel* ref;
  Pel* dst;
  int refStride, dstStride, bw, bh;
  if (trueAfalseL)
  {
    ref = refBuf.bufAt(cu.blocks[compID].pos().offset(xInt + posW, yInt + posH - 1));
    dst = predBlkTpl + posW;
    refStride = (int)refBuf.stride;
    dstStride = tplSize;
    bw = tplSize;
    bh = 1;
  }
  else
  {
    ref = refBuf.bufAt(cu.blocks[compID].pos().offset(xInt + posW - 1, yInt + posH));
    dst = predBlkTpl + posH;
    refStride = (int)refBuf.stride;
    dstStride = 1;
    bw = 1;
    bh = tplSize;
  }
#if IF_12TAP
  const auto  nFilterIdx = InterpolationFilter::Filter::DEFAULT_12TAP;
#else
  const auto  nFilterIdx = InterpolationFilter::Filter::DEFAULT;
#endif
#if INTER_LIC
  if (m_useHighPrecMv)
  {
    if (xFrac == 0 && yFrac == 0)
    {
      m_if.m_filterCopy[1/*isFirst*/][1](cu.slice->clpRng(compID), ref, refStride, dst, dstStride, bw, bh, false);
    }
    else if (yFrac == 0)
    {
      m_if.m_filterHor[InterpolationFilter::_12_TAPS/*12-tap*/][1/*isFirst*/][1](cu.slice->clpRng(compID), ref, refStride, dst, dstStride, bw, bh, InterpolationFilter::m_lumaFilter64[xFrac]);
    }
    else if (xFrac == 0)
    {
      m_if.m_filterVer[InterpolationFilter::_12_TAPS/*12-tap*/][1/*isFirst*/][1](cu.slice->clpRng(compID), ref, refStride, dst, dstStride, bw, bh, InterpolationFilter::m_lumaFilter64[yFrac]);
    }
    else
    {
      const int filterSize = NTAPS_LUMA_12TAP;
      const int rowsAbove = (filterSize - 1) >> 1;
      PelBuf tmpBuf = PelBuf(m_filteredBlockTmp[0][compID], Size(bw, bh + filterSize - 1));
      m_if.m_filterHor[InterpolationFilter::_12_TAPS/*12-tap*/][1/*isFirst*/][0](cu.slice->clpRng(compID), ref - rowsAbove * refStride, refStride, tmpBuf.buf, tmpBuf.stride,
        bw, bh + filterSize - 1, InterpolationFilter::m_lumaFilter64[xFrac]);
      JVET_J0090_SET_CACHE_ENABLE(false);
      m_if.m_filterVer[InterpolationFilter::_12_TAPS/*12-tap*/][0/*isFirst*/][1](cu.slice->clpRng(compID), tmpBuf.buf + rowsAbove * tmpBuf.stride, tmpBuf.stride, dst, dstStride,
        bw, bh, InterpolationFilter::m_lumaFilter64[yFrac]);
      JVET_J0090_SET_CACHE_ENABLE(true);
    }
  }
  else
#endif
  if (yFrac == 0)
  {
    m_if.filterHor(compID, (Pel*)ref, refStride, dst, dstStride, bw, bh, xFrac, true, cu.slice->clpRng(compID), nFilterIdx);
  }
  else if (xFrac == 0)
  {
    m_if.filterVer(compID, (Pel*)ref, refStride, dst, dstStride, bw, bh, yFrac, true, true, cu.slice->clpRng(compID), nFilterIdx);
  }
  else
  {
#if IF_12TAP
    const int vFilterSize = isLuma(compID) ? NTAPS_LUMA_12TAP : NTAPS_CHROMA_6TAP;
#else
    const int vFilterSize = isLuma(compID) ? NTAPS_LUMA : NTAPS_CHROMA;
#endif
    PelBuf tmpBuf = PelBuf(m_filteredBlockTmp[0][compID], Size(bw, bh + vFilterSize - 1));

    m_if.filterHor(compID, (Pel*)ref - ((vFilterSize >> 1) - 1)*refStride, refStride, tmpBuf.buf, tmpBuf.stride, bw, bh + vFilterSize - 1, xFrac, false, cu.slice->clpRng(compID), nFilterIdx);
    JVET_J0090_SET_CACHE_ENABLE(false);
    m_if.filterVer(compID, tmpBuf.buf + ((vFilterSize >> 1) - 1)*tmpBuf.stride, tmpBuf.stride, dst, dstStride, bw, bh, yFrac, false, true, cu.slice->clpRng(compID), nFilterIdx);
    JVET_J0090_SET_CACHE_ENABLE(true);
  }
}
#if INTER_LIC
void InterPrediction::xGetSublkTemplateAndRef(const CodingUnit& cu, const ComponentID compID, const Picture& refPic, const Mv& mv, const int sublkWidth, const int sublkHeight, const int posW, const int posH, int* numTemplate, Pel* refLeftTemplate, Pel* refAboveTemplate, Pel* recLeftTemplate, Pel* recAboveTemplate, bool recSample, bool refSample
  , const ScalingRatio* scalingRatio
)
{
  const int       bitDepth = cu.cs->sps->getBitDepth(toChannelType(compID));
  const int       precShift = std::max(0, bitDepth - 12);

  const Picture&  currPic = *cu.cs->picture;
  const CodingUnit* const cuAbove = cu.cs->getCU(cu.blocks[compID].pos().offset(0, -1), toChannelType(compID));
  const CodingUnit* const cuLeft = cu.cs->getCU(cu.blocks[compID].pos().offset(-1, 0), toChannelType(compID));
  const CPelBuf recBuf = cuAbove || cuLeft ? currPic.getRecoBuf(cu.cs->picture->blocks[compID]) : CPelBuf();
  const CPelBuf refBuf = cuAbove || cuLeft ? refPic.getRecoBuf(refPic.blocks[compID]) : CPelBuf();

  std::vector<Pel>& invLUT = m_pcReshape->getInvLUT();
  bool bInvLUT = isLuma(compID) && cu.cs->picHeader->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag();

  // above
  if (cuAbove && posH == 0)
  {
    if (refSample)
    {
      xGetPredBlkTpl<true>(cu, compID, refBuf, mv, posW, posH, sublkWidth, refAboveTemplate
        , &refPic
        , scalingRatio
        );
    }
    if (refSample && precShift)
    {
      for (int k = posW; k < posW + sublkWidth; k++)
      {
        int refVal = refAboveTemplate[k];
        refVal >>= precShift;
        refAboveTemplate[k] = refVal;
      }
    }
    if (recSample)
    {
      numTemplate[0] += sublkWidth;
      if (!m_fillLicTpl[compID])
      {
        const Pel* rec = recBuf.bufAt(cu.blocks[compID].pos().offset(0, -1));
        if (bInvLUT)
        {
          for (int k = posW; k < posW + sublkWidth; k++)
          {
            int recVal = rec[k];
            recVal = invLUT[recVal];
            recVal >>= precShift;
            recAboveTemplate[k] = recVal;
          }
        }
        else
        {
          for (int k = posW; k < posW + sublkWidth; k++)
          {
            int recVal = rec[k];
            recVal >>= precShift;
            recAboveTemplate[k] = recVal;
          }
        }
      }
    }
  }

  // left
  if (cuLeft && posW == 0)
  {
    if (refSample)
    {
      xGetPredBlkTpl<false>(cu, compID, refBuf, mv, posW, posH, sublkHeight, refLeftTemplate
        , &refPic
        , scalingRatio
        );
    }
    if (refSample && precShift)
    {
      for (int k = posH; k < posH + sublkHeight; k++)
      {
        int refVal = refLeftTemplate[k];
        refVal >>= precShift;
        refLeftTemplate[k] = refVal;
      }
    }
    if (recSample)
    {
      numTemplate[1] += sublkHeight;
      if (!m_fillLicTpl[compID])
      {
        const Pel* rec = recBuf.bufAt(cu.blocks[compID].pos().offset(-1, 0));
        if (bInvLUT)
        {
          for (int k = posH; k < posH + sublkHeight; k++)
          {
            int recVal = rec[recBuf.stride * k];
            recVal = invLUT[recVal];
            recVal >>= precShift;
            recLeftTemplate[k] = recVal;
          }
        }
        else
        {
          for (int k = posH; k < posH + sublkHeight; k++)
          {
            int recVal = rec[recBuf.stride * k];
            recVal >>= precShift;
            recLeftTemplate[k] = recVal;
          }
        }
      }
    }
  }
}

void InterPrediction::xLicRemHighFreq(const CodingUnit& cu, int compID, int licIdx)
{
  const int width = cu.blocks[compID].width;
  const int height = cu.blocks[compID].height;
  const ClpRng& clpRng = cu.cs->slice->clpRng(ComponentID(compID));

  int    refRefList = 1 - (licIdx % 2);
  int8_t bcwWeight = getBcwWeight(cu.bcwIdx, 1 - refRefList);
  int8_t bcwWeightOther = BCW_WEIGHT_BASE - bcwWeight;

  int normalizer = ((1 << 16) + (bcwWeight > 0 ? (bcwWeight >> 1) : -(bcwWeight >> 1))) / bcwWeight;
  int weight0 = normalizer << BCW_LOG2_WEIGHT_BASE;
  int weight1 = bcwWeightOther * normalizer;
  Intermediate_Int offset = (1 << 15);

  if (m_numTemplate[compID][0])  // above
  {
    if (licIdx > 0)
    {
      if ((width & 3) == 0)
      {
        g_pelBufOP.licRemoveWeightHighFreq4(&(m_pcLICRecAboveTemplate[compID][0]), &(m_curLICRefAboveTemplate[refRefList][compID][0]), &(m_curLICRecAboveTemplate[compID][0]), width, weight0, weight1, offset, clpRng);
      }
      else if ((width & 1) == 0)
      {
        g_pelBufOP.licRemoveWeightHighFreq2(&(m_pcLICRecAboveTemplate[compID][0]), &(m_curLICRefAboveTemplate[refRefList][compID][0]), &(m_curLICRecAboveTemplate[compID][0]), width, weight0, weight1, offset, clpRng);
      }
      else
      {
        THROW("Unsupported size!");
      }
    }
    else
    {
      memcpy(m_curLICRecAboveTemplate[compID], m_pcLICRecAboveTemplate[compID], width * sizeof(Pel));
    }
  }
  if (m_numTemplate[compID][1])  // left
  {
    if (licIdx > 0)
    {
      if ((height & 3) == 0)
      {
        g_pelBufOP.licRemoveWeightHighFreq4(&(m_pcLICRecLeftTemplate[compID][0]), &(m_curLICRefLeftTemplate[refRefList][compID][0]), &(m_curLICRecLeftTemplate[compID][0]), height, weight0, weight1, offset, clpRng);
      }
      else if ((height & 1) == 0)
      {
        g_pelBufOP.licRemoveWeightHighFreq2(&(m_pcLICRecLeftTemplate[compID][0]), &(m_curLICRefLeftTemplate[refRefList][compID][0]), &(m_curLICRecLeftTemplate[compID][0]), height, weight0, weight1, offset, clpRng);
      }
      else
      {
        THROW("Unsupported size!");
      }
    }
    else
    {
      memcpy(m_curLICRecLeftTemplate[compID], m_pcLICRecLeftTemplate[compID], height * sizeof(Pel));
    }
  }
}

void InterPrediction::xLicCompAdj(const PredictionUnit& pu, PelUnitBuf& pcYuvPred, const bool lumaOnly, const bool chromaOnly, bool refIsScaled)
{
  const Slice &slice = *pu.cs->slice;
#if ENABLE_OBMC
  if (pu.cu->isobmcMC)
  {
    if (pu.cu->licFlag && pu.refIdx[0] >= 0 && pu.refIdx[1] >= 0)
    {
      const Pel biOffset = -IF_INTERNAL_OFFS;
      for (int refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
      {
        PelUnitBuf curSrcPred = (refList == 0) ? PelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[0][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[0][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[0][2], pcYuvPred.Cr())) :
          PelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[1][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[1][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[1][2], pcYuvPred.Cr()));
        for (int compID = 0; compID < MAX_NUM_COMPONENT; compID++)
        {
          if (isLuma(ComponentID(compID)) && chromaOnly)
          {
            continue;
          }
          if (isChroma(ComponentID(compID)) && lumaOnly)
          {
            continue;
          }
          const ClpRng& clpRng = pu.cu->slice->clpRng(ComponentID(compID));
          const int biShift = IF_INTERNAL_PREC - clpRng.bd;
          curSrcPred.bufs[compID].toLast(clpRng);
          curSrcPred.bufs[compID].linearTransform(pu.cu->licScale[refList][compID], m_licShift, pu.cu->licOffset[refList][compID], true, clpRng);
          curSrcPred.bufs[compID].linearTransform(1, -biShift, biOffset, false, clpRng);
        }
      }
    }
  }
#endif
  else
  if (pu.cu->licFlag && !(pu.ciipFlag && !(((slice.getPOC() - slice.getRefPOC(REF_PIC_LIST_0, 0)) == 1) && slice.getCheckLDC())) && pu.refIdx[0] >= 0 && pu.refIdx[1] >= 0)
  {
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    bool useInheritedMode = pu.cu->licInheritPara || pu.cu->geoFlag;
#endif
    {
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
      if (useInheritedMode)
      {
        for (uint32_t refList = 0; refList < 2; refList++)
        {
          for (int compID = 0; compID < MAX_NUM_COMPONENT; compID++)
          {
            m_scale[refList][compID] = pu.cu->licScale[refList][compID];
            m_offset[refList][compID] = pu.cu->licOffset[refList][compID];
            m_shift[refList][compID] = m_licShift;
          }
        }
      }
      else
      {
#endif
      for (uint32_t licIdx = 0; licIdx < NUM_LIC_ITERATION; licIdx++)
      {
        int licRefList = (licIdx % 2);

        for (int compID = 0; compID < MAX_NUM_COMPONENT; compID++)
        {
          if (isLuma(ComponentID(compID)) && chromaOnly)
          {
            CHECK(m_numTemplate[compID][0] != 0 || m_numTemplate[compID][1] != 0, " there should be no luma template samples");
            continue;
          }
          if (isChroma(ComponentID(compID)) && lumaOnly)
          {
            CHECK(m_numTemplate[compID][0] != 0 || m_numTemplate[compID][1] != 0, " there should be no chroma template samples");
            continue;
          }

          xLicRemHighFreq(*pu.cu, compID, licIdx);
          xGetLICParamGeneral(*pu.cu, ComponentID(compID), m_numTemplate[compID], m_pcLICRefLeftTemplate[licRefList][compID], m_pcLICRefAboveTemplate[licRefList][compID], m_curLICRecLeftTemplate[compID], m_curLICRecAboveTemplate[compID], m_shift[licRefList][compID], m_scale[licRefList][compID], m_offset[licRefList][compID]);

          const ClpRng& clpRng = pu.cu->slice->clpRng(ComponentID(compID));
          if (licIdx < (NUM_LIC_ITERATION - 1))
          {
            if (m_numTemplate[compID][0])
            {
              int cWidth = pu.blocks[compID].width;
              PelBuf aboveTemplate(m_pcLICRefAboveTemplate[licRefList][compID], Size(cWidth, 1));
              PelBuf curAboveTemplate(m_curLICRefAboveTemplate[licRefList][compID], Size(cWidth, 1));
              curAboveTemplate.copyFrom(aboveTemplate);
              curAboveTemplate.linearTransform(m_scale[licRefList][compID], m_shift[licRefList][compID], m_offset[licRefList][compID], true, clpRng);
            }
            if (m_numTemplate[compID][1])
            {
              int cHeight = pu.blocks[compID].height;
              PelBuf leftTemplate(m_pcLICRefLeftTemplate[licRefList][compID], Size(cHeight, 1));
              PelBuf curLeftTemplate(m_curLICRefLeftTemplate[licRefList][compID], Size(cHeight, 1));
              curLeftTemplate.copyFrom(leftTemplate);
              curLeftTemplate.linearTransform(m_scale[licRefList][compID], m_shift[licRefList][compID], m_offset[licRefList][compID], true, clpRng);
            }
          }
        }
      }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
      }
#endif
      const Pel biOffset = -IF_INTERNAL_OFFS;
      for (int refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
      {
        PelUnitBuf curSrcPred = (refList == 0) ? PelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[0][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[0][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[0][2], pcYuvPred.Cr())) :
          PelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[1][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[1][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[1][2], pcYuvPred.Cr()));
        for (int compID = 0; compID < MAX_NUM_COMPONENT; compID++)
        {
          if (isLuma(ComponentID(compID)) && chromaOnly)
          {
            continue;
          }
          if (isChroma(ComponentID(compID)) && lumaOnly)
          {
            continue;
          }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
          if (!useInheritedMode) // Note: for LIC inheritance mode, linearTransform has been done at the end of xPredInterBlk and thus it can be bypassed here. However, linearTransform is not performed at xPredInterBlk when LIC-BDOF condition is true, and has to be performed at xLicCompAdjBdof
          {
#endif
          const ClpRng& clpRng = pu.cu->slice->clpRng(ComponentID(compID));
          const int biShift = IF_INTERNAL_PREC - clpRng.bd;
          curSrcPred.bufs[compID].toLast(clpRng);
          curSrcPred.bufs[compID].linearTransform(m_scale[refList][compID], m_shift[refList][compID], m_offset[refList][compID], true, clpRng);
          curSrcPred.bufs[compID].linearTransform(1, -biShift, biOffset, false, clpRng);
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
          }
#endif
        }
      }
    }
  }
}
void InterPrediction::xLicCompAdjBdof(const PredictionUnit& pu, PelUnitBuf& pcYuvPred, const bool lumaOnly, const bool chromaOnly, bool refIsScaled)
{

#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  bool useInheritedMode = pu.cu->licInheritPara || pu.cu->geoFlag;
  if (useInheritedMode)
  {
    for (uint32_t refList = 0; refList < 2; refList++)
    {
      for (int compID = 0; compID < MAX_NUM_COMPONENT; compID++)
      {
        m_scale[refList][compID] = pu.cu->licScale[refList][compID];
        m_offset[refList][compID] = pu.cu->licOffset[refList][compID];
        m_shift[refList][compID] = m_licShift;
      }
    }
  }
  else
  {
#endif
  for (uint32_t licIdx = 0; licIdx < NUM_LIC_ITERATION; licIdx++)
  {
    int licRefList = (licIdx % 2);

    for (int compID = 0; compID < MAX_NUM_COMPONENT; compID++)
    {
      if (isLuma(ComponentID(compID)) && chromaOnly)
      {
        continue;
      }
      if (isChroma(ComponentID(compID)) && lumaOnly)
      {
        continue;
      }

      xLicRemHighFreq(*pu.cu, compID, licIdx);
      xGetLICParamGeneral(*pu.cu, ComponentID(compID), m_numTemplate[compID], m_pcLICRefLeftTemplate[licRefList][compID], m_pcLICRefAboveTemplate[licRefList][compID], m_curLICRecLeftTemplate[compID], m_curLICRecAboveTemplate[compID], m_shift[licRefList][compID], m_scale[licRefList][compID], m_offset[licRefList][compID]);

      const ClpRng& clpRng = pu.cu->slice->clpRng(ComponentID(compID));
      if (licIdx < (NUM_LIC_ITERATION - 1))
      {
        if (m_numTemplate[compID][0])
        {
          int cWidth = pu.blocks[compID].width;
          PelBuf aboveTemplate(m_pcLICRefAboveTemplate[licRefList][compID], Size(cWidth, 1));
          PelBuf curAboveTemplate(m_curLICRefAboveTemplate[licRefList][compID], Size(cWidth, 1));
          curAboveTemplate.copyFrom(aboveTemplate);
          curAboveTemplate.linearTransform(m_scale[licRefList][compID], m_shift[licRefList][compID], m_offset[licRefList][compID], true, clpRng);
        }
        if (m_numTemplate[compID][1])
        {
          int cHeight = pu.blocks[compID].height;
          PelBuf leftTemplate(m_pcLICRefLeftTemplate[licRefList][compID], Size(cHeight, 1));
          PelBuf curLeftTemplate(m_curLICRefLeftTemplate[licRefList][compID], Size(cHeight, 1));
          curLeftTemplate.copyFrom(leftTemplate);
          curLeftTemplate.linearTransform(m_scale[licRefList][compID], m_shift[licRefList][compID], m_offset[licRefList][compID], true, clpRng);
        }
      }
    }
  }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  }
#endif
  const Pel biOffset = -IF_INTERNAL_OFFS;
  for (int refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
  {
    PelUnitBuf curSrcPred = (refList == 0) ? PelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[0][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[0][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[0][2], pcYuvPred.Cr())) :
      PelUnitBuf(pu.chromaFormat, PelBuf(m_acYuvPred[1][0], pcYuvPred.Y()), PelBuf(m_acYuvPred[1][1], pcYuvPred.Cb()), PelBuf(m_acYuvPred[1][2], pcYuvPred.Cr()));
    for (int compID = 0; compID < MAX_NUM_COMPONENT; compID++)
    {
      if (isLuma(ComponentID(compID)) && chromaOnly)
      {
        continue;
      }
      if (isChroma(ComponentID(compID)) && lumaOnly)
      {
        continue;
      }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
      if (isChroma(ComponentID(compID)) && pu.cu->geoFlag)
      {
        continue;
      }
#endif
      if (compID == COMPONENT_Y)
      {
        curSrcPred.bufs[compID].height += ((BIO_EXTEND_SIZE + 1) << 1);
        curSrcPred.bufs[compID].width += ((BIO_EXTEND_SIZE + 1) << 1);
        curSrcPred.bufs[compID].stride += ((BIO_EXTEND_SIZE + 1) << 1);
        curSrcPred.bufs[compID].buf = m_filteredBlockTmp[2 + refList][compID];
      }
      const ClpRng& clpRng = pu.cu->slice->clpRng(ComponentID(compID));
      const int biShift = IF_INTERNAL_PREC - clpRng.bd;
      curSrcPred.bufs[compID].toLast(clpRng);
      curSrcPred.bufs[compID].linearTransform(m_scale[refList][compID], m_shift[refList][compID], m_offset[refList][compID], true, clpRng);
      curSrcPred.bufs[compID].linearTransform(1, -biShift, biOffset, false, clpRng);
      if (compID == COMPONENT_Y)
      {
        if (refList == 1)
        {
          m_fillLicTpl[compID] = false;
        }
      }
    }
  }
}
#endif


#if JVET_AC0112_IBC_LIC
void InterPrediction::xLocalIlluComp(const PredictionUnit& pu,
                                     const ComponentID     compID,
                                     const Mv&             bv,
                                     PelBuf&               dstBuf
#if JVET_AG0136_INTRA_TMP_LIC
                                   , const bool            isLinearTransformDone
#endif
                                    )
{
#if INTER_LIC
  Pel* refLeftTemplate = m_pcLICRefLeftTemplate[0][compID];
  Pel* refAboveTemplate = m_pcLICRefAboveTemplate[0][compID];
  Pel* recLeftTemplate = m_pcIBCLICRecLeftTemplate[compID];
  Pel* recAboveTemplate = m_pcIBCLICRecAboveTemplate[compID];
#else
  Pel* refLeftTemplate  = m_pcLICRefLeftTemplate;
  Pel* refAboveTemplate = m_pcLICRefAboveTemplate;
  Pel* recLeftTemplate  = m_pcLICRecLeftTemplate;
  Pel* recAboveTemplate = m_pcLICRecAboveTemplate;
#endif
  int numTemplate[2] = { 0 , 0 }; // 0:Above, 1:Left
  xGetSublkTemplate(*pu.cu, compID, bv, pu.blocks[compID].width, pu.blocks[compID].height, 0, 0, numTemplate, refLeftTemplate, refAboveTemplate, recLeftTemplate, recAboveTemplate);

  int shift = 0, scale = 0, offset = 0;
  xGetLICParamGeneral(*pu.cu, compID, numTemplate, refLeftTemplate, refAboveTemplate, recLeftTemplate, recAboveTemplate, shift, scale, offset
  );
#if JVET_AG0136_INTRA_TMP_LIC
  if (!isLinearTransformDone)
  {
    m_arrayLicParams[0] = shift;
    m_arrayLicParams[1] = scale;
    m_arrayLicParams[2] = offset;
    return;
  }
#endif

  const ClpRng& clpRng = pu.cu->cs->slice->clpRng(compID);
  dstBuf.linearTransform(scale, shift, offset, true, clpRng);
}

void InterPrediction::xGetSublkTemplate(const CodingUnit& cu,
                                        const ComponentID compID,
                                        const Mv&         bv,
                                        const int         sublkWidth,
                                        const int         sublkHeight,
                                        const int         posW,
                                        const int         posH,
                                        int*              numTemplate,
                                        Pel*              refLeftTemplate,
                                        Pel*              refAboveTemplate,
                                        Pel*              recLeftTemplate,
                                        Pel*              recAboveTemplate
)
{
  const int       bitDepth = cu.cs->sps->getBitDepth(toChannelType(compID));
  const int       precShift = std::max(0, bitDepth - 12);
  const int shiftSampleHor = ::getComponentScaleX(compID, cu.chromaFormat);
  const int shiftSampleVer = ::getComponentScaleY(compID, cu.chromaFormat);
  Mv _bv = bv;
#if !JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if( isChroma(compID) )
  {
    _bv.hor = (bv.hor >> shiftSampleHor);
    _bv.ver = (bv.ver >> shiftSampleVer);
  }
#endif

  const Picture&  currPic = *cu.cs->picture;
  const CodingUnit* const cuAbove = cu.cs->getCU(cu.blocks[compID].pos().offset(0, -1), toChannelType(compID));
  const CodingUnit* const cuLeft = cu.cs->getCU(cu.blocks[compID].pos().offset(-1, 0), toChannelType(compID));
  const CPelBuf recBuf = cuAbove || cuLeft ? currPic.getRecoBuf(cu.cs->picture->blocks[compID]) : CPelBuf();
  const CPelBuf refBuf = cuAbove || cuLeft ? currPic.getRecoBuf(cu.cs->picture->blocks[compID]) : CPelBuf();
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  int  filterIdx = (int)InterpolationFilter::Filter::BILINEAR;
#endif

  // above
#if !JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  const int lumaShift = 2 + MV_FRACTIONAL_BITS_DIFF;
#endif
  if (cuAbove && posH == 0)
  {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    Mv mvTop(0, -((1 + shiftSampleVer) << MV_FRACTIONAL_BITS_INTERNAL));
#else
    Mv mvTop(0, -(1 << shiftSampleVer));
#endif
    mvTop += bv;
    MotionInfo miTop;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    miTop.mv[0] = mvTop;
#else
    miTop.mv[0] = Mv(mvTop.hor << lumaShift, mvTop.ver << lumaShift);
#endif
    miTop.refIdx[0] = IBC_REF_IDX;
    bool refBvValid = false;
    if (PU::checkIsIBCCandidateValid(*cu.firstPU, miTop
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                                    , filterIdx
#endif
                                    , true, true
                                    ))
    {
      refBvValid = true;
    }
    if (refBvValid)
    {
      xGetIbcLicPredBlkTpl<true>(cu, compID, refBuf, _bv, posW, posH, sublkWidth, refAboveTemplate);
      const Pel*    rec = recBuf.bufAt(cu.blocks[compID].pos().offset(0, -1));

      for (int k = posW; k < posW + sublkWidth; k++)
      {
        int refVal = refAboveTemplate[k];
        int recVal = rec[k];

        recVal >>= precShift;
        refVal >>= precShift;

        refAboveTemplate[k] = refVal;
        recAboveTemplate[k] = recVal;
        numTemplate[0]++;
      }
    }
  }

  // left
  if (cuLeft && posW == 0)
  {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    Mv mvLeft(-((1 + shiftSampleHor) << MV_FRACTIONAL_BITS_INTERNAL), 0);
#else
    Mv mvLeft(-(1 << shiftSampleHor), 0);
#endif
    mvLeft += bv;
    MotionInfo miLeft;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    miLeft.mv[0] = mvLeft;
#else
    miLeft.mv[0] = Mv(mvLeft.hor << lumaShift, mvLeft.ver << lumaShift);
#endif
    miLeft.refIdx[0] = IBC_REF_IDX;
    bool refBvValid = false;
    if (PU::checkIsIBCCandidateValid(*cu.firstPU, miLeft
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                                   , filterIdx
#endif
                                   , true, false
                                   ))
    {
      refBvValid = true;
    }
    if (refBvValid)
    {
      xGetIbcLicPredBlkTpl<false>(cu, compID, refBuf, _bv, posW, posH, sublkHeight, refLeftTemplate);
      const Pel*   rec = recBuf.bufAt(cu.blocks[compID].pos().offset(-1, 0));

      for (int k = posH; k < posH + sublkHeight; k++)
      {
        int refVal = refLeftTemplate[k];
        int recVal = rec[recBuf.stride * k];

        recVal >>= precShift;
        refVal >>= precShift;

        refLeftTemplate[k] = refVal;
        recLeftTemplate[k] = recVal;
        numTemplate[1]++;
      }
    }
  }
}
template <bool trueAfalseL>
void InterPrediction::xGetIbcLicPredBlkTpl(const CodingUnit& cu, const ComponentID compID, const CPelBuf& refBuf, const Mv& mv, const int posW, const int posH, const int tplSize, Pel* predBlkTpl
)
{
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  bool isFracMv = cu.cs->sps->getIBCFracFlag() && (compID == COMPONENT_Y ? mv.isFracMv() : mv.isFracMv<false>(cu.chromaFormat));
  if (isFracMv)
  {
    Mv curMv;
    Pel* dst;
    int dstStride, bw, bh;
    if( trueAfalseL )
    {
      curMv.set(mv.hor + (posW << MV_FRACTIONAL_BITS_INTERNAL), mv.ver + ((posH - 1) << MV_FRACTIONAL_BITS_INTERNAL));
      dst = predBlkTpl + posW;
      dstStride = tplSize;
      bw = tplSize;
      bh = 1;
    }
    else
    {
      curMv.set(mv.hor + ((posW - 1) << MV_FRACTIONAL_BITS_INTERNAL), mv.ver + (posH << MV_FRACTIONAL_BITS_INTERNAL));
      dst = predBlkTpl + posH;
      dstStride = 1;
      bw = 1;
      bh = tplSize;
    }

    const bool isBilinearMC = true;
    PelBuf tempBuf(dst, dstStride, bw, bh);
    PelUnitBuf pcUnitBuf(cu.chromaFormat, tempBuf, tempBuf, tempBuf);
    getPredIBCBlk(*cu.firstPU, compID, cu.slice->getPic(), curMv, pcUnitBuf, isBilinearMC, true);

    return;
  }
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  const int bvShftHor = MV_FRACTIONAL_BITS_INTERNAL + ::getComponentScaleX(compID, cu.chromaFormat);
  const int bvShftVer = MV_FRACTIONAL_BITS_INTERNAL + ::getComponentScaleY(compID, cu.chromaFormat);
  const int xInt = mv.getHor() >> bvShftHor;
  const int yInt = mv.getVer() >> bvShftVer;
#else
  const int xInt = mv.getHor();
  const int yInt = mv.getVer();
#endif
  const int xFrac = 0;
  const int yFrac = 0;

  const Pel* ref;
  Pel* dst;
  ptrdiff_t  refStride, dstStride;
  int  bw, bh;
  if( trueAfalseL )
  {
    ref = refBuf.bufAt(cu.blocks[compID].pos().offset(xInt + posW, yInt + posH - 1));
    dst = predBlkTpl + posW;
    refStride = refBuf.stride;
    dstStride = tplSize;
    bw = tplSize;
    bh = 1;
  }
  else
  {
    ref = refBuf.bufAt(cu.blocks[compID].pos().offset(xInt + posW - 1, yInt + posH));
    dst = predBlkTpl + posH;
    refStride = refBuf.stride;
    dstStride = 1;
    bw = 1;
    bh = tplSize;
  }

  const bool useAltHpelIf = false;
  const auto nFilterIdx = useAltHpelIf ? InterpolationFilter::Filter::HALFPEL_ALT :
#if IF_12TAP
                          InterpolationFilter::Filter::DEFAULT_12TAP;
#else
                          InterpolationFilter::Filter::DEFAULT;
#endif

  if ( yFrac == 0 )
  {
    m_if.filterHor( compID, (Pel*) ref, refStride, dst, dstStride, bw, bh, xFrac, true, cu.slice->clpRng(compID), nFilterIdx);
  }
  else if ( xFrac == 0 )
  {
    m_if.filterVer( compID, (Pel*) ref, refStride, dst, dstStride, bw, bh, yFrac, true, true, cu.slice->clpRng(compID), nFilterIdx);
  }
}
#endif
#endif // #if JVET_AC0112_IBC_LIC

#if JVET_AC0104_IBC_BVD_PREDICTION
  struct CandCheckEnv
  {
    const std::vector<Mv>& cMvdDerived;
    const Mv& cMvPred;
    const PredictionUnit& pu;
    const int picWidth;
    const int picHeight;
    const int lcuWidth;
    InterTM::TplMatchingCtrl<1, TM_SEARCH_RANGE>& tplCtrl;
    std::vector<std::pair<Mv, Distortion>>& aMvCostVec;

    CandCheckEnv(const std::vector<Mv>& cMvdDerived_in, const Mv& cMvPred_in, const PredictionUnit& pu_in, const int picWidth_in, const int picHeight_in, const int lcuWidth_in
               , InterTM::TplMatchingCtrl<1, TM_SEARCH_RANGE>& tplCtrl_in, std::vector<std::pair<Mv, Distortion>>& aMvCostVec_in)
    : cMvdDerived(cMvdDerived_in),
      cMvPred    (cMvPred_in),
      pu         (pu_in),
      picWidth   (picWidth_in),
      picHeight  (picHeight_in),
      lcuWidth   (lcuWidth_in),
      tplCtrl    (tplCtrl_in),
      aMvCostVec (aMvCostVec_in) {}

    template <bool doBoundaryCheck>
    bool estimate(const int n) // modified list
    {
      auto cMvdTest = cMvdDerived[n];
      Mv cMvTest = cMvPred + cMvdTest;

#if !JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
      int xPred = cMvTest.getHor() >> MV_FRACTIONAL_BITS_INTERNAL;
      int yPred = cMvTest.getVer() >> MV_FRACTIONAL_BITS_INTERNAL;
#endif

      bool res = tplCtrl.getTemplatePresentFlag();
      tplCtrl.setUseAboveFlag(true); // initialize
      tplCtrl.setUseLeftFlag(true);
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
      int filterIdx = (int)InterpolationFilter::Filter::BILINEAR; // Aligned with TMP's setting
#endif

      if (res && doBoundaryCheck)
      {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
        res = PU::checkValidBv(pu, COMPONENT_Y, (int)pu.lwidth(), (int)pu.lheight(), cMvTest, false, (int)InterpolationFilter::Filter::IBC, false, true) == IBC_BV_VALID;
#else
        res = PU::isValidBv(pu, pu.lumaPos().x, pu.lumaPos().y, pu.lwidth(), pu.lheight(), picWidth, picHeight, xPred, yPred, lcuWidth);
#endif
      }
      bool useTop  = tplCtrl.getUseAboveFlag();
      bool useLeft = tplCtrl.getUseLeftFlag();

      if (res && doBoundaryCheck)
      {
#if JVET_AA0070_RRIBC
        if (1 == pu.cu->rribcFlipType) // hor
        {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
          Mv cMvTemp(cMvTest.hor + (pu.lwidth() << MV_FRACTIONAL_BITS_INTERNAL), cMvTest.ver);
          useLeft &= PU::checkValidBv(pu, COMPONENT_Y, 1, (int)pu.lheight(), cMvTemp, false, filterIdx, false, true) == IBC_BV_VALID;
          cMvTemp.set(cMvTest.hor, cMvTest.ver - (1 << MV_FRACTIONAL_BITS_INTERNAL));
          useTop  &= PU::checkValidBv(pu, COMPONENT_Y, (int)pu.lwidth(), 1, cMvTemp, false, filterIdx, false, true) == IBC_BV_VALID;
#else
          useTop &= PU::isValidBv(pu, pu.lumaPos().x, pu.lumaPos().y, pu.lwidth(), 1, picWidth, picHeight, xPred, yPred, lcuWidth);
          xPred += pu.lwidth(); //at least, template size of 1 should be available
          useLeft &= PU::isValidBv(pu, pu.lumaPos().x, pu.lumaPos().y, 1, pu.lheight(), picWidth, picHeight, xPred, yPred, lcuWidth);
#endif
        }
        else if (2 == pu.cu->rribcFlipType) // ver
        {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
          Mv cMvTemp(cMvTest.hor - (1 << MV_FRACTIONAL_BITS_INTERNAL), cMvTest.ver);
          useLeft &= PU::checkValidBv(pu, COMPONENT_Y, 1, (int)pu.lheight(), cMvTemp, false, filterIdx, false, true) == IBC_BV_VALID;
          cMvTemp.set(cMvTest.hor, cMvTest.ver + (pu.lheight() << MV_FRACTIONAL_BITS_INTERNAL));
          useTop  &= PU::checkValidBv(pu, COMPONENT_Y, (int)pu.lwidth(), 1, cMvTemp, false, filterIdx, false, true) == IBC_BV_VALID;
#else
          useLeft &= PU::isValidBv(pu, pu.lumaPos().x, pu.lumaPos().y, 1, pu.lheight(), picWidth, picHeight, xPred, yPred, lcuWidth);
          yPred += pu.lheight(); //at least, template size of 1 should be available
          useTop &= PU::isValidBv(pu, pu.lumaPos().x, pu.lumaPos().y, pu.lwidth(), 1, picWidth, picHeight, xPred, yPred, lcuWidth);
#endif
        }
        else
#endif
        {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
          Mv cMvTemp(cMvTest.hor - (1 << MV_FRACTIONAL_BITS_INTERNAL), cMvTest.ver);
          useLeft &= PU::checkValidBv(pu, COMPONENT_Y, 1, (int)pu.lheight(), cMvTemp, false, filterIdx, false, true) == IBC_BV_VALID;
          cMvTemp.set(cMvTest.hor, cMvTest.ver - (1 << MV_FRACTIONAL_BITS_INTERNAL));
          useTop  &= PU::checkValidBv(pu, COMPONENT_Y, (int)pu.lwidth(), 1, cMvTemp, false, filterIdx, false, true) == IBC_BV_VALID;
#else
          useLeft &= PU::isValidBv(pu, pu.lumaPos().x, pu.lumaPos().y, 1, pu.lheight(), picWidth, picHeight, xPred - 1, yPred, lcuWidth);
          useTop  &= PU::isValidBv(pu, pu.lumaPos().x, pu.lumaPos().y, pu.lwidth(), 1,  picWidth, picHeight, xPred, yPred - 1, lcuWidth);
#endif
        }
      }

      if (!res || (!useTop && !useLeft))
      {
        aMvCostVec[n] = { cMvdTest, std::numeric_limits<Distortion>::max() };
        return false;
      }
      tplCtrl.setUseAboveFlag(useTop);
      tplCtrl.setUseLeftFlag(useLeft);
      Distortion uiCost = tplCtrl.getTempMatchError(cMvTest);
      aMvCostVec[n] = { cMvdTest, uiCost };

      if (!doBoundaryCheck)
      {
        CHECK(!res, "candidate is invalid, but check is skipped");
      }
      return res && useTop && useLeft;
    }

    template <bool leftChecked, bool rightChecked, int step>
    bool checkSubRange(bool leftValid, bool rightValid, int idxLeft, int idxRight, int rangeLen)
    {
      if (!leftChecked)
      {
        leftValid = estimate<true>(idxLeft); // with boundary check
      }
      if (!rightChecked)
      {
        rightValid = estimate<true>(idxRight); // with boundary check
      }

      if (rangeLen <= 2)
      {
        return rightValid;
      }
      else if (leftValid && rightValid) //get costs with no boundary checks: all values should be valid in the range
      {
        for (int n = idxLeft + step; n < idxRight; n += step)
        {
          estimate<false>(n); // no boundary check, assume the candidate is OK
        }
        return true;
      }
      else
      {
        int rangeLenLeft = (rangeLen >> 1) + (rangeLen % 2);
        int rangeLenRight = rangeLen <= 1 ? 0 : rangeLen - rangeLenLeft;
      
        if (rangeLenLeft > 0)
        {
          leftValid = checkSubRange<true, false, step>(leftValid, false /*rightValid*/
            , idxLeft, idxLeft + (rangeLenLeft - 1) * step, rangeLenLeft); //leftValid is for the right interval
        }
        if (rangeLenRight > 0)
        {
          checkSubRange<true, true, step>(leftValid, rightValid
            , idxRight - (rangeLenRight)*step, idxRight, rangeLenRight + 1); //leftValid is for the right interval
        }
        return rightValid;
      }

      return true;
    }
  };

  void InterPrediction::deriveBvdSignIBC(const Mv& cMvPred, const Mv& cMvdKnownAtDecoder, PredictionUnit& pu, std::vector<Mv>& cMvdDerived, int imv)
  {
    const int& horPrefix = pu.bvdSuffixInfo.horPrefix;
    const int& verPrefix = pu.bvdSuffixInfo.verPrefix;

    const int iHorMSBins = pu.bvdSuffixInfo.horOffsetPredictionNumBins;
    const int iVerMSBins = pu.bvdSuffixInfo.verOffsetPredictionNumBins;

    uint16_t patternsNum = 0;
    Mv tmp = cMvdKnownAtDecoder;
    tmp.changeIbcPrecInternal2Amvr(pu.cu->imv);

    if (horPrefix < 0 && verPrefix < 0)
    {
      return;
    }

    int horAbs = -1;
    int verAbs = -1;

    horAbs = tmp.getAbsHor();
    verAbs = tmp.getAbsVer();

    const int iTotalNumberOfBins = iHorMSBins + iVerMSBins;
    const int numSignBits =
      ((0 != horAbs && !pu.bvdSuffixInfo.horEncodeSignInEP) ? 1 : 0) +
      ((0 != verAbs && !pu.bvdSuffixInfo.verEncodeSignInEP) ? 1 : 0);

    patternsNum = 1 << (iTotalNumberOfBins + numSignBits);
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    cMvdDerived.resize(0);
#else
    cMvdDerived.clear();
#endif
    cMvdDerived.reserve(patternsNum);

    auto getValueOfSuffixLSBins = [](const int absValue, const int iPrefix, const int iMSBins, const int groupMinValue)
    {
      CHECK(iPrefix + 1 < iMSBins, "Incorrect values of either prefix or the number of bins to be predicted");
      const int offset = (1 << (iPrefix + 1)) - 1 - ((1 << (iPrefix + 1 - iMSBins)) - 1); //MSB position is prefix-1;

      int iSuffix = absValue - 1 - groupMinValue;

      iSuffix = iSuffix & ~(offset);

      return iSuffix;
    };

    //extract suffix
    const auto si = pu.bvdSuffixInfo;
    const int iHorKnown = horPrefix < 0 ? 0 :
      pu.bvdSuffixInfo.horPrefixGroupStartValue + getValueOfSuffixLSBins(horAbs, horPrefix, iHorMSBins, si.horPrefixGroupStartValue) + 1;
    const int iVerKnown = verPrefix < 0 ? 0 :
      pu.bvdSuffixInfo.verPrefixGroupStartValue + getValueOfSuffixLSBins(verAbs, verPrefix, iVerMSBins, si.verPrefixGroupStartValue) + 1;


    const int iRemainedBinsInHorSuffix = (horPrefix < 0 ? 0 : pu.bvdSuffixInfo.iBinsInHorSuffix) - iHorMSBins;
    CHECK(iRemainedBinsInHorSuffix < 0, "Incorrect number of remained bins in the suffix of a horizontal component");
    const int iRemainedBinsInVerSuffix = (verPrefix < 0 ? 0 : pu.bvdSuffixInfo.iBinsInVerSuffix) - iVerMSBins;
    CHECK(iRemainedBinsInVerSuffix < 0, "Incorrect number of remained bins in the suffix of a vertical component");

    const int iHorRange = 1 << iHorMSBins;
    const int iVerRange = 1 << iVerMSBins;
    constexpr int maxPatternCount = 4096;
    CHECK(iHorRange >= maxPatternCount, "iHorRange > 128");
    CHECK(iVerRange >= maxPatternCount, "iVerRange > 128");
    CHECK(iHorRange < 0, "iHorRange < 0");
    CHECK(iVerRange < 0, "iVerRange < 0");

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && JVET_AA0070_RRIBC
    bool rrIBCmode = false;
#if JVET_AA0070_RRIBC
    rrIBCmode |= pu.cu->rribcFlipType != 0;
#endif
#else
#if JVET_AA0070_RRIBC
    const bool rrIBCmode = pu.cu->rribcFlipType != 0;
#endif
#endif

    const bool horPositiveAllowed = !si.horEncodeSignInEP || (si.horEncodeSignInEP && cMvdKnownAtDecoder.getHor() > 0);
    const bool horNegativeAllowed = !si.horEncodeSignInEP || (si.horEncodeSignInEP && cMvdKnownAtDecoder.getHor() < 0);
    const bool verPositiveAllowed = !si.verEncodeSignInEP || (si.verEncodeSignInEP && cMvdKnownAtDecoder.getVer() > 0);
    const bool verNegativeAllowed = !si.verEncodeSignInEP || (si.verEncodeSignInEP && cMvdKnownAtDecoder.getVer() < 0);
#if JVET_AA0070_RRIBC
    if (rrIBCmode)
    {
      CHECK(si.horEncodeSignInEP, "si.horEncodeSignInEP in RRIBC mode");
      CHECK(si.verEncodeSignInEP, "si.verEncodeSignInEP in RRIBC mode");
    }
#endif
    if (iHorKnown == 0)
    {
      for (unsigned int iVerCnt = 0; iVerCnt < iVerRange; ++iVerCnt)
      {
        const int iVerComp = iVerKnown + (iVerCnt << iRemainedBinsInVerSuffix);

        CHECK(cMvdKnownAtDecoder.getHor() != 0, "cMvdKnownAtDecoder.getHor() != 0");
        if (verNegativeAllowed)
        {
          cMvdDerived.push_back(Mv(0, -iVerComp));
        }
        if (verPositiveAllowed)
        {
          cMvdDerived.push_back(Mv(0, iVerComp));
        }
      }
    }
    else if (iVerKnown == 0)
    {
      for (unsigned int iHorCnt = 0; iHorCnt < iHorRange; ++iHorCnt)
      {
        const int iHorComp = iHorKnown + (iHorCnt << iRemainedBinsInHorSuffix);
        if (horNegativeAllowed)
        {
          cMvdDerived.push_back(Mv(-iHorComp, 0));
        }
        if (horPositiveAllowed)
        {
          cMvdDerived.push_back(Mv(iHorComp, 0));
        }
      }
    }
    else
    {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && JVET_AA0070_RRIBC
      CHECK(rrIBCmode, "1-D BV mode is not allowed in 2-D BV coding");
#else
#if JVET_AA0070_RRIBC
      CHECK(pu.cu->rribcFlipType != 0, "pu.cu->rribcFlipType !=0");
#endif
#endif
      for (unsigned int iHorCnt = 0; iHorCnt < iHorRange; ++iHorCnt)
      {
        const int iHorComp = iHorKnown + (iHorCnt << iRemainedBinsInHorSuffix);
        for (unsigned int iVerCnt = 0; iVerCnt < iVerRange; ++iVerCnt)
        {
          const int iVerComp = iVerKnown + (iVerCnt << iRemainedBinsInVerSuffix);
          if (horNegativeAllowed)
          {
            if (verNegativeAllowed)
            {
              cMvdDerived.push_back(Mv(-iHorComp, -iVerComp));
            }
            if (verPositiveAllowed)
            {
              cMvdDerived.push_back(Mv(-iHorComp, iVerComp));
            }
          }
          if (horPositiveAllowed)
          {
            if (verNegativeAllowed)
            {
              cMvdDerived.push_back(Mv(iHorComp, -iVerComp));
            }
            if (verPositiveAllowed)
            {
              cMvdDerived.push_back(Mv(iHorComp, iVerComp));
            }
          }
        }
      }
    }

    for (auto& bvdCand : cMvdDerived)
    {
      bvdCand.changeIbcPrecAmvr2Internal(pu.cu->imv);
    }

    if (!pu.lumaPos().x && !pu.lumaPos().y)
    {
      return;
    }

    InterTM::TplMatchingCtrl<1, TM_SEARCH_RANGE> tplCtrl(pu, this, nullptr, COMPONENT_Y, true, 0, REF_PIC_LIST_0, IBC_REF_IDX, Mv(0, 0), nullptr, std::numeric_limits<Distortion>::max());
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    static std::vector<std::pair<Mv, Distortion>> aMvCostVec;
    aMvCostVec.resize(patternsNum);
#else
    std::vector<std::pair<Mv, Distortion>> aMvCostVec(patternsNum);
#endif

    const          int picWidth = pu.cs->slice->getPPS()->getPicWidthInLumaSamples();
    const          int picHeight = pu.cs->slice->getPPS()->getPicHeightInLumaSamples();
    const unsigned int lcuWidth = pu.cs->slice->getSPS()->getMaxCUWidth();

    int step = -1;
    CandCheckEnv checkEnv(cMvdDerived, cMvPred, pu, picWidth, picHeight, lcuWidth, tplCtrl, aMvCostVec);
    int idxOffset = 0;
    //typedef void (CandCheckEnv::* RangeCheckFxn)(bool , bool , int , int , int );
    auto checkRange = [&step, &checkEnv, &idxOffset](int idxRight, int rangeLen)
    {
      switch (step)
      {
      case 1:
        checkEnv.checkSubRange<false, false, 1>(false, false, idxOffset, idxRight, rangeLen);
        break;
      case 2:
        checkEnv.checkSubRange<false, false, 2>(false, false, idxOffset, idxRight, rangeLen);
        break;
      case 3:
        checkEnv.checkSubRange<false, false, 3>(false, false, idxOffset, idxRight, rangeLen);
        break;
      case 4:
        checkEnv.checkSubRange<false, false, 4>(false, false, idxOffset, idxRight, rangeLen);
        break;
      }
      idxOffset++;
    };

    if (iHorKnown == 0)
    {
      step = (verNegativeAllowed ? 1 : 0) + (verPositiveAllowed ? 1 : 0);
      if (verNegativeAllowed)
      {
        checkRange(idxOffset + (iVerRange - 1) * step, iVerRange);
      }
      if (verPositiveAllowed)
      {
        checkRange(idxOffset + (iVerRange - 1) * step, iVerRange);
      }
    }
    else if (iVerKnown == 0)
    {
      step = (horNegativeAllowed ? 1 : 0) + (horPositiveAllowed ? 1 : 0);

      if (horNegativeAllowed)
      {
        checkRange(idxOffset + (iHorRange - 1) * step, iHorRange);
      }
      if (horPositiveAllowed)
      {
        checkRange(idxOffset + (iHorRange - 1) * step, iHorRange);
      }
    }
    else
    {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && JVET_AA0070_RRIBC
      CHECK(rrIBCmode, "1-D BV mode is not allowed in 2-D BV coding");
#else
#if JVET_AA0070_RRIBC
      CHECK(pu.cu->rribcFlipType != 0, "pu.cu->rribcFlipType !=0");
#endif
#endif
      step = (horNegativeAllowed ? 1 : 0) * ((verNegativeAllowed ? 1 : 0) + (verPositiveAllowed ? 1 : 0)) +
        (horPositiveAllowed ? 1 : 0) * ((verNegativeAllowed ? 1 : 0) + (verPositiveAllowed ? 1 : 0));
      for (unsigned int iHorCnt = 0; iHorCnt < iHorRange; ++iHorCnt)
      {
        //for (unsigned int iVerCnt = 0; iVerCnt < iVerRange; ++iVerCnt)
        idxOffset = iHorCnt * iVerRange * step;
        {
          if (horNegativeAllowed)
          {
            if (verNegativeAllowed)
            {
              checkRange(idxOffset + (iVerRange - 1) * step, iVerRange);

            }
            if (verPositiveAllowed)
            {
              checkRange(idxOffset + (iVerRange - 1) * step, iVerRange);
            }
          }
          if (horPositiveAllowed)
          {
            if (verNegativeAllowed)
            {
              checkRange(idxOffset + (iVerRange - 1) * step, iVerRange);
            }
            if (verPositiveAllowed)
            {
              checkRange(idxOffset + (iVerRange - 1) * step, iVerRange);
            }
          }
        }
      }
    }

    std::stable_sort(aMvCostVec.begin(), aMvCostVec.end(), [](const std::pair<Mv, Distortion>& l, const std::pair<Mv, Distortion>& r) {return l.second < r.second; });

    for (int n = 0; n < patternsNum; ++n)
    {
      cMvdDerived[n] = aMvCostVec[n].first;
    }
  }

  void InterPrediction::applyOffsets(Mv& cMvdInput, std::vector<Mv>& cMvdDerived, const MvdSuffixInfo& si, int imv)
  {
    const int& horPrefix = si.horPrefix;
    const int& verPrefix = si.verPrefix;

    const int& horOffsetPrediction = si.horOffsetPrediction;
    const int& verOffsetPrediction = si.verOffsetPrediction;

    if (horPrefix < 0 && verPrefix < 0)
    {
      return;
    }
    constexpr int maxPatternCount = 4096;
    bool isCandValid[maxPatternCount];

    size_t patternsCount = cMvdDerived.size();
    int firstValidIdx = -1;
    for (int i = 0; i < cMvdDerived.size(); ++i)
    {
      isCandValid[i] = sgn2(cMvdDerived[i].getHor()) == sgn2(cMvdInput.getHor()) && sgn2(cMvdDerived[i].getVer()) == sgn2(cMvdInput.getVer());
      if (isCandValid[i] && firstValidIdx < 0)
      {
        firstValidIdx = i;
      }
      cMvdDerived[i].changeIbcPrecInternal2Amvr(imv);
    }

    CHECK(firstValidIdx < 0, "firstValidIdx<0");

    Mv tmp = cMvdInput;
    tmp.changeIbcPrecInternal2Amvr(imv);

    const int horSuffixMSBpos = si.iBinsInHorSuffix - 1;
    const int verSuffixMSBpos = si.iBinsInVerSuffix - 1;

    int numMSBhor = si.horOffsetPredictionNumBins;
    int numMSBver = si.verOffsetPredictionNumBins;

    int posLeastSignificant = std::numeric_limits<int>::max(), posMostSignificant = -1;
    if (horPrefix >= 0 && numMSBhor > 0)
    {
      posLeastSignificant = std::min(posLeastSignificant, horSuffixMSBpos - numMSBhor);
      posMostSignificant = std::max(posMostSignificant, horSuffixMSBpos);
    }
    if (verPrefix >= 0 && numMSBver > 0)
    {
      posLeastSignificant = std::min(posLeastSignificant, verSuffixMSBpos - numMSBver);
      posMostSignificant = std::max(posMostSignificant, verSuffixMSBpos);
    }

    // Check if x is in [low..high]
    auto inRange = [](int low, int high, int x)
    {
      return ((x - high) * (x - low) <= 0);
    };

    typedef enum
    {
      MV_HOR_COMPONENT,
      MV_VER_COMPONENT
    } MvComp;

    auto getMagnitudeParams = [si](const Mv& derived, int significanceOffset, MvComp mvComp)
    {
      const bool useHor = mvComp == MV_HOR_COMPONENT;
      //int prefix = useHor ? derived.horPrefix : derived.verPrefix;

      int offsetMask = 1 << significanceOffset;
      //extract suffix
      int absValue = useHor ? derived.getAbsHor() : derived.getAbsVer();

      int suffix = MvdSuffixInfo::getSuffix(absValue - 1, useHor ? si.horPrefixGroupStartValue : si.verPrefixGroupStartValue);

      //Get bit values at desired positions
      bool bitPresent = (suffix & offsetMask) != 0;

      int baseVal = absValue - (bitPresent ? offsetMask : 0);

      return std::pair<int, bool>(baseVal, bitPresent);
    };

    int horBitCount = 0;
    int verBitCount = 0;

    int baseVal = 0;
    bool bitPresent = false;


    for (int i = posMostSignificant; i > posLeastSignificant; --i)
    {
      const Mv& derived = cMvdDerived[firstValidIdx];

      const int significanceOffset = (1 << i);

      bool useHor = (numMSBhor > 0 && horPrefix >= 0) ? inRange(horSuffixMSBpos - numMSBhor + 1, horSuffixMSBpos, i) : false;
      bool useVer = (numMSBver > 0 && verPrefix >= 0) ? inRange(verSuffixMSBpos - numMSBver + 1, verSuffixMSBpos, i) : false;

      if (useHor && useVer)
      {
        int bit = (horOffsetPrediction >> (numMSBhor - 1 - horBitCount)) & 1;
        std::tie(baseVal, bitPresent) = getMagnitudeParams(derived, i, MV_HOR_COMPONENT);

        if (0 == bit) // HOR hypothesis is not correct
        {
          bitPresent = !bitPresent;
        }
        tmp.setHor(sgn2(derived.getHor()) * (baseVal + (bitPresent ? significanceOffset : 0)));

        if (1 == bit) // HOR hypothesis is correct
        {
          int bit = (verOffsetPrediction >> (numMSBver - 1 - verBitCount)) & 1;
          std::tie(baseVal, bitPresent) = getMagnitudeParams(derived, i, MV_VER_COMPONENT);
          if (0 == bit) // VER hypothesis is not correct
          {
            bitPresent = !bitPresent;
          }
          tmp.setVer(sgn2(derived.getVer()) * (baseVal + (bitPresent ? significanceOffset : 0)));
        }
        else
        {
          bool candFound = false;
          for (int j = firstValidIdx; j < patternsCount; ++j)
          {
            if (!isCandValid[j])
            {
              continue;
            }
            Mv& v = cMvdDerived[j];

            bool bitPresentHyp = false;
            std::tie(baseVal, bitPresentHyp) = getMagnitudeParams(v, i, MV_HOR_COMPONENT);
            candFound = bitPresent == bitPresentHyp; // "bitPresent" should be already XORed 

            if (candFound)
            {
              int bit = (verOffsetPrediction >> (numMSBver - 1 - verBitCount)) & 1;

              std::tie(baseVal, bitPresent) = getMagnitudeParams(v, i, MV_VER_COMPONENT);
              if (0 == bit) // VER hypothesis is not correct
              {
                bitPresent = !bitPresent;
              }
              tmp.setVer(sgn2(v.getVer()) * (baseVal + (bitPresent ? significanceOffset : 0)));

              break;
            }
          }
          CHECK(!candFound, "Consistency check error!");
        }
        ++horBitCount;
        ++verBitCount;

        const int currentHorSuffix = MvdSuffixInfo::getSuffix(tmp.getAbsHor() - 1, si.horPrefixGroupStartValue);
        const int currentVerSuffix = MvdSuffixInfo::getSuffix(tmp.getAbsVer() - 1, si.verPrefixGroupStartValue);

        // Update validity
        int firstValidIdxNew = -1;
        for (int j = firstValidIdx; j < patternsCount; ++j)
        {
          if (!isCandValid[j])
          {
            continue;
          }
          isCandValid[j] = checkBitMatch(currentHorSuffix, MvdSuffixInfo::getSuffix(cMvdDerived[j].getAbsHor() - 1, si.horPrefixGroupStartValue), i)
            && checkBitMatch(currentVerSuffix, MvdSuffixInfo::getSuffix(cMvdDerived[j].getAbsVer() - 1, si.verPrefixGroupStartValue), i);

          if (isCandValid[j] && firstValidIdxNew == -1)
          {
            firstValidIdxNew = j;
          }
        }
        CHECK(firstValidIdxNew < firstValidIdx, "firstValidIdxNew< firstValidIdx");
        firstValidIdx = firstValidIdxNew;
      }
      else if (useHor)
      {
        int bit = (horOffsetPrediction >> (numMSBhor - 1 - horBitCount)) & 1;
        std::tie(baseVal, bitPresent) = getMagnitudeParams(derived, i, MV_HOR_COMPONENT);

        if (0 == bit) // HOR hypothesis is not correct
        {
          bitPresent = !bitPresent;
        }
        tmp.setHor(sgn2(derived.getHor()) * (baseVal + (bitPresent ? significanceOffset : 0)));
        ++horBitCount;

        // Update validity
        int firstValidIdxNew = -1;

        const int currentSuffix = MvdSuffixInfo::getSuffix(tmp.getAbsHor() - 1, si.horPrefixGroupStartValue);

        for (int j = firstValidIdx; j < patternsCount; ++j)
        {
          if (!isCandValid[j])
          {
            continue;
          }
          isCandValid[j] = checkBitMatch(currentSuffix, MvdSuffixInfo::getSuffix(cMvdDerived[j].getAbsHor() - 1, si.horPrefixGroupStartValue), i);

          if (isCandValid[j] && firstValidIdxNew == -1)
          {
            firstValidIdxNew = j;
          }
        }
        CHECK(firstValidIdxNew < firstValidIdx, "firstValidIdxNew< firstValidIdx");
        firstValidIdx = firstValidIdxNew;

      }
      else if (useVer)
      {
        int bit = (verOffsetPrediction >> (numMSBver - 1 - verBitCount)) & 1;
        std::tie(baseVal, bitPresent) = getMagnitudeParams(derived, i, MV_VER_COMPONENT);

        if (0 == bit) // VER hypothesis is not correct
        {
          bitPresent = !bitPresent;
        }
        tmp.setVer(sgn2(derived.getVer()) * (baseVal + (bitPresent ? significanceOffset : 0)));
        ++verBitCount;

        const int currentSuffix = MvdSuffixInfo::getSuffix(tmp.getAbsVer() - 1, si.verPrefixGroupStartValue);
        // Update validity
        int firstValidIdxNew = -1;
        for (int j = firstValidIdx; j < patternsCount; ++j)
        {
          if (!isCandValid[j])
          {
            continue;
          }
          isCandValid[j] = checkBitMatch(currentSuffix, MvdSuffixInfo::getSuffix(cMvdDerived[j].getAbsVer() - 1, si.verPrefixGroupStartValue), i);

          if (isCandValid[j] && firstValidIdxNew == -1)
          {
            firstValidIdxNew = j;
          }
        }
        CHECK(firstValidIdxNew < firstValidIdx, "firstValidIdxNew< firstValidIdx");
        firstValidIdx = firstValidIdxNew;
      }
    }
    CHECK(numMSBhor != horBitCount, "numMSBhor != horBitCount");
    CHECK(numMSBver != verBitCount, "numMSBver != verBitCount");

    cMvdInput = tmp;
    cMvdInput.changeIbcPrecAmvr2Internal(imv);
  }

  void InterPrediction::initOffsets(Mv& cMvdInput, std::vector<Mv>& cMvdDerived, MvdSuffixInfo& si, int imv)
  {
    unsigned int& horOffsetPrediction = si.horOffsetPrediction;
    unsigned int& verOffsetPrediction = si.verOffsetPrediction;

    const int horPrefix = si.horPrefix;
    const int verPrefix = si.verPrefix;

    Mv tmp = cMvdInput;
    tmp.changeIbcPrecInternal2Amvr(imv);

    horOffsetPrediction = 0;
    verOffsetPrediction = 0;

    //filter cMvdDerived to contain only elements with matching signs
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    static std::vector<Mv> cMvdFiltered;
    cMvdFiltered.resize(0);
#else
    std::vector<Mv> cMvdFiltered;
#endif
    std::copy_if(cMvdDerived.begin(), cMvdDerived.end(), std::back_inserter(cMvdFiltered),
      [cMvdInput](Mv& mv)
      {
        return sgn2(mv.getHor()) == sgn2(cMvdInput.getHor())
            && sgn2(mv.getVer()) == sgn2(cMvdInput.getVer());
      }
    );

    int numMSBhor = si.horOffsetPredictionNumBins;
    int numMSBver = si.verOffsetPredictionNumBins;

    if (numMSBhor <= 0 && numMSBver <= 0)
    {
      return;
    }

    // all cand vectors -> back to amvr resolution
    for (auto& v : cMvdFiltered)
    {
      v.changeIbcPrecInternal2Amvr(imv);
    }

    const int horSuffixMSBpos = si.iBinsInHorSuffix - 1;
    const int verSuffixMSBpos = si.iBinsInVerSuffix - 1;

    int posLeastSignificant = std::numeric_limits<int>::max(), posMostSignificant = -1;
    if (horPrefix >= 0 && numMSBhor > 0)
    {
      posLeastSignificant = std::min(posLeastSignificant, horSuffixMSBpos - numMSBhor);
      posMostSignificant = std::max(posMostSignificant, horSuffixMSBpos);
    }
    if (verPrefix >= 0 && numMSBver > 0)
    {
      posLeastSignificant = std::min(posLeastSignificant, verSuffixMSBpos - numMSBver);
      posMostSignificant = std::max(posMostSignificant, verSuffixMSBpos);
    }

    // Check if x is in [low..high]
    auto inRange = [](int low, int high, int x)
    {
      return ((x - high) * (x - low) <= 0);
    };

    int horBitCount = 0;
    int verBitCount = 0;

    const int inputHorSuffix = si.horPrefix >= 0 ? MvdSuffixInfo::getSuffix(tmp.getAbsHor() - 1, si.horPrefixGroupStartValue) : 0;
    const int inputVerSuffix = si.verPrefix >= 0 ? MvdSuffixInfo::getSuffix(tmp.getAbsVer() - 1, si.verPrefixGroupStartValue) : 0;

    for (int i = posMostSignificant; i > posLeastSignificant; --i)
    {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
      cMvdDerived.resize(0);
#else
      cMvdDerived.clear();
#endif
      cMvdDerived.reserve(cMvdFiltered.size());
      std::copy(cMvdFiltered.begin(), cMvdFiltered.end(), back_inserter(cMvdDerived));

      bool useHor = (numMSBhor > 0 && horSuffixMSBpos >= 0) ? inRange(horSuffixMSBpos - numMSBhor + 1, horSuffixMSBpos, i) : false;
      bool useVer = (numMSBver > 0 && verSuffixMSBpos >= 0) ? inRange(verSuffixMSBpos - numMSBver + 1, verSuffixMSBpos, i) : false;

      if (useHor && useVer)
      {
        if (checkBitMatch(inputHorSuffix, MvdSuffixInfo::getSuffix(cMvdDerived[0].getAbsHor() - 1, si.horPrefixGroupStartValue), i))
        {
          int bit = 1 << (numMSBhor - 1 - horBitCount);
          horOffsetPrediction |= bit;
          int bitNonShifted = checkBitMatch(inputVerSuffix, MvdSuffixInfo::getSuffix(cMvdDerived[0].getAbsVer() - 1, si.verPrefixGroupStartValue), i) ? 1 : 0;
          bit = bitNonShifted << (numMSBver - 1 - verBitCount);
          verOffsetPrediction |= bit;
        }
        else
        {
          bool candFound = false;
          for (const auto& v : cMvdDerived)
          {
            candFound = checkBitMatch(inputHorSuffix, MvdSuffixInfo::getSuffix(v.getAbsHor() - 1, si.horPrefixGroupStartValue), i);
            if (candFound)
            {
              int bitNonShifted = checkBitMatch(inputVerSuffix, MvdSuffixInfo::getSuffix(v.getAbsVer() - 1, si.verPrefixGroupStartValue), i);
              int bit = bitNonShifted << (numMSBver - 1 - verBitCount);
              verOffsetPrediction |= bit;
              break;
            }
          }
          CHECK(!candFound, "Consistency check error!");
        }
        ++horBitCount;
        ++verBitCount;

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
        cMvdFiltered.resize(0);
#else
        cMvdFiltered.clear();
#endif
        std::copy_if(cMvdDerived.begin(), cMvdDerived.end(), std::back_inserter(cMvdFiltered),
          [inputHorSuffix, inputVerSuffix, i, si](Mv& mv)
          {
            return checkBitMatch(inputHorSuffix, MvdSuffixInfo::getSuffix(mv.getAbsHor() - 1, si.horPrefixGroupStartValue), i)
              && checkBitMatch(inputVerSuffix, MvdSuffixInfo::getSuffix(mv.getAbsVer() - 1, si.verPrefixGroupStartValue), i);
          }
        );
      }
      else if (useHor)
      {
        if (checkBitMatch(inputHorSuffix, MvdSuffixInfo::getSuffix(cMvdDerived[0].getAbsHor() - 1, si.horPrefixGroupStartValue), i))
        {
          int bit = 1 << (numMSBhor - 1 - horBitCount);
          horOffsetPrediction |= bit;
        }
        ++horBitCount;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
        cMvdFiltered.resize(0);
#else
        cMvdFiltered.clear();
#endif
        std::copy_if(cMvdDerived.begin(), cMvdDerived.end(), std::back_inserter(cMvdFiltered),
          [inputHorSuffix, i, si](Mv& mv)
          {
            return checkBitMatch(inputHorSuffix, MvdSuffixInfo::getSuffix(mv.getAbsHor() - 1, si.horPrefixGroupStartValue), i);
          }
        );

      }
      else if (useVer)
      {
        if (checkBitMatch(inputVerSuffix, MvdSuffixInfo::getSuffix(cMvdDerived[0].getAbsVer() - 1, si.verPrefixGroupStartValue), i))
        {
          int bit = 1 << (numMSBver - 1 - verBitCount);
          verOffsetPrediction |= bit;
        }
        ++verBitCount;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
        cMvdFiltered.resize(0);
#else
        cMvdFiltered.clear();
#endif
        std::copy_if(cMvdDerived.begin(), cMvdDerived.end(), std::back_inserter(cMvdFiltered),
          [inputVerSuffix, i, si](Mv& mv)
          {
            return checkBitMatch(inputVerSuffix, MvdSuffixInfo::getSuffix(mv.getAbsVer() - 1, si.verPrefixGroupStartValue), i);
          }
        );
      }
    }

    if (horPrefix >= 0)
    {
      CHECK(numMSBhor != horBitCount, "numMSBhor != horBitCount");
    }

    if (verPrefix >= 0)
    {
      CHECK(numMSBver != verBitCount, "numMSBver != verBitCount");
    }
  }

  int InterPrediction::deriveMVSDIdxFromMVDTransIBC(const Mv& cMvd, const std::vector<Mv>& cMvdDerived, const MvdSuffixInfo& si) const
  {
    int mvsdIdx = 0;
    int shift = 0;
    int bin = 0;

    if (cMvd.getHor() && !si.horEncodeSignInEP)
    {
      bin = (sgn2(cMvdDerived[0].getHor()) == sgn2(cMvd.getHor())) ? 0 : 1;
      mvsdIdx += bin << shift;
      shift++;
    }

    if (cMvd.getVer() && !si.verEncodeSignInEP)
    {
      for (int i = 0; i < (int)cMvdDerived.size(); i++)
      {
        if (sgn2(cMvdDerived[i].getHor()) == sgn2(cMvd.getHor()))
        {
          bin = (sgn2(cMvdDerived[i].getVer()) == sgn2(cMvd.getVer())) ? 0 : 1;
          mvsdIdx += bin << shift;
          shift++;
          break;
        }
      }
    }
    return mvsdIdx;
  }

  Mv InterPrediction::deriveMVDFromMVSDIdxTransIBC(int mvsdIdx, const std::vector<Mv>& cMvdDerived, const MvdSuffixInfo& si) const
  {
    int bin = 0;
    Mv cMvd = Mv(0, 0);


    if (si.horEncodeSignInEP)
    {
      cMvd.setHor(cMvdDerived[0].getHor());
    }

    if (cMvdDerived[0].getHor() && !si.horEncodeSignInEP)
    {
      bin = mvsdIdx & 1;
      int val = bin ? -cMvdDerived[0].getHor() : cMvdDerived[0].getHor();
      cMvd.setHor(val);
      mvsdIdx >>= 1;
    }

    if (si.verEncodeSignInEP)
    {
      cMvd.setVer(cMvdDerived[0].getVer());
    }

    if (cMvdDerived[0].getVer() && !si.verEncodeSignInEP)
    {
      for (int i = 0; i < (int)cMvdDerived.size(); i++)
      {
        if (sgn2(cMvdDerived[i].getHor()) == sgn2(cMvd.getHor()))
        {
          bin = mvsdIdx & 1;
          int val = bin ? -cMvdDerived[i].getVer() : cMvdDerived[i].getVer();
          cMvd.setVer(val);
          mvsdIdx >>= 1;
          break;
        }
      }
    }
    return cMvd;
  }
#endif // #if JVET_AC0104_IBC_BVD_PREDICTION

#if INTER_CCCM || INTRA_OBMC
void InterPrediction::setIntraPrediction(IntraPrediction* intra)
{
  m_pcIntraPred = intra;
}
#endif

void MergeCtx::setMergeInfo( PredictionUnit& pu, int candIdx ) const
{
#if ADAPT_DMVR
  pu.mergeIdx = candIdx;
  if (pu.bmMergeFlag && pu.bmDir == 2)
  {
    candIdx -= BM_MRG_MAX_NUM_CANDS;
  }
#endif
#if !IBC_ARMC_TM
  CHECK( candIdx >= numValidMergeCand, "Merge candidate does not exist" );
#endif
  pu.regularMergeFlag        = !(pu.ciipFlag || pu.cu->geoFlag);
  pu.mergeFlag               = true;
  pu.mmvdMergeFlag = false;
  pu.interDir                = interDirNeighbours[candIdx];
  pu.cu->imv = (!pu.cu->geoFlag && useAltHpelIf[candIdx]) ? IMV_HPEL : 0;
#if !ADAPT_DMVR
  pu.mergeIdx                = candIdx;
#endif
  pu.mergeType               = CU::isIBC(*pu.cu) ? MergeType::IBC : MergeType::DEFAULT_N;
#if MULTI_PASS_DMVR
  pu.bdmvrRefine             = false;
#endif
  for (const auto l: { REF_PIC_LIST_0, REF_PIC_LIST_1 })
  {
    pu.mv[l]     = mvFieldNeighbours[candIdx][l].mv;
    pu.mvd[l]    = Mv();
    pu.refIdx[l] = mvFieldNeighbours[candIdx][l].refIdx;
    pu.mvpIdx[l] = NOT_VALID;
    pu.mvpNum[l] = NOT_VALID;
  }
#if GDR_ENABLED
  CodingStructure &cs = *pu.cs;
  const bool       isEncodeGdrClean =
    cs.sps->getGDREnabledFlag() && cs.pcv->isEncoder
    && ((cs.picture->gdrParam.inGdrInterval && cs.isClean(pu.Y().topRight(), ChannelType::LUMA))
        || (cs.picture->gdrParam.verBoundary == -1));

  if (isEncodeGdrClean)
  {
    for (const auto l: { REF_PIC_LIST_0, REF_PIC_LIST_1 })
    {
      Mv mv = pu.mv[l];

      int refIdx = pu.refIdx[l];

      pu.mvSolid[l] = mvSolid[candIdx][l];
      pu.mvValid[l] = cs.isClean(pu.Y().topRight(), mv, l, refIdx);
    }
  }
#endif
#if JVET_AG0276_NLIC
  pu.cu->altLMFlag = altLMFlag[candIdx];
  pu.cu->altLMParaUnit = altLMParaNeighbours[candIdx];
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  bool initializeAltLM = !pu.cu->altLMFlag && !pu.cu->geoFlag;
  if (initializeAltLM)
  {
    pu.cu->altLMParaUnit.resetAltLinearModel();
  }
#endif
#endif
  if (CU::isIBC(*pu.cu))
  {
    pu.bv = pu.mv[REF_PIC_LIST_0];
    pu.bv.changePrecision(MvPrecision::INTERNAL, MvPrecision::ONE);   // used for only integer resolution
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    if (!pu.cs->sps->getIBCFracFlag())
    {
#endif
    	pu.cu->imv = pu.cu->imv == IMV_HPEL ? 0 : pu.cu->imv;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    }
#if MULTI_HYP_PRED
    pu.addHypData.clear();
    pu.numAddHyps = 0;
    pu.numSignalledHyps = 0;
#endif
#endif
#if JVET_AC0112_IBC_LIC
    pu.cu->ibcLicFlag = ibcLicFlags[candIdx];
#endif
#if JVET_AA0070_RRIBC
    pu.cu->rribcFlipType = rribcFlipTypes[candIdx];
#endif
  }
#if JVET_AA0070_RRIBC
  else
  {
    pu.cu->rribcFlipType = 0;

  }
#endif
  pu.cu->bcwIdx = (interDirNeighbours[candIdx] == 3) ? bcwIdx[candIdx] : BCW_DEFAULT;
#if MULTI_HYP_PRED
  if (CU::isInter(*pu.cu))
  {
    if (pu.Y().area() <= MULTI_HYP_PRED_RESTRICT_BLOCK_SIZE || std::min(pu.Y().width, pu.Y().height) < MULTI_HYP_PRED_RESTRICT_MIN_WH 
      || !pu.regularMergeFlag
      || pu.ciipFlag
#if INTER_LIC
      || pu.mergeOppositeLic
#endif
#if JVET_AG0276_NLIC
      || pu.cu->altLMFlag
#endif
#if ADAPT_DMVR
      || pu.bmMergeFlag
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
      || pu.affBMMergeFlag
#endif
      || pu.cu->geoFlag
      )
    {
      pu.addHypData.clear();
      pu.numSignalledHyps = 0;
      pu.numAddHyps = 0;
    }
    else
    {
      if (pu.cu->cs->pcv->isEncoder)
      {
        pu.numSignalledHyps = 0;
        pu.addHypData.clear();
      }
      pu.numAddHyps = pu.numSignalledHyps;
      int mergeMHPSize = (int)addHypNeighbours[candIdx].size();
      if (mergeMHPSize > 0)
      {
      	 CHECK(pu.numSignalledHyps != (int)pu.addHypData.size(), "error")
         for (int i = mergeMHPSize - 1; i >= 0; i--)
         {
         	 pu.addHypData.insert(pu.addHypData.begin(), addHypNeighbours[candIdx][i]);
           pu.numAddHyps++;
         }
         CHECK(pu.numAddHyps != pu.addHypData.size(), "error");
      }
    }
  }
#endif
#if INTER_LIC
  pu.cu->licFlag = licFlags[candIdx];
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  CHECK(!licFlags[candIdx] && licInheritPara[candIdx], "!licFlags[candIdx] && licInheritPara[candIdx]");
  setLICParamToPu(pu, candIdx, licInheritPara[candIdx]);
#endif
#endif
  PU::restrictBiPredMergeCandsOne(pu);
  pu.mmvdEncOptMode = 0;
}
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
template <typename MergeCtxType>
void MergeCtx::setLICParamToPu(const MergeCtxType& src, PredictionUnit& pu, int candIdx, bool hasLIC)
{
  hasLIC &= pu.cs->slice->getUseLIC();
  if (hasLIC)
  {
    pu.cu->licInheritPara = src.licInheritPara[candIdx];
    for (int list = 0; list < 2; list++)
    {
      if (src.interDirNeighbours[candIdx] & (list + 1))
      {
        for (int comp = 0; comp < 3; comp++)
        {
          pu.cu->licScale[list][comp] = src.licScale[candIdx][list][comp];
          pu.cu->licOffset[list][comp] = src.licOffset[candIdx][list][comp];
        }
      }
      else
      {
        for (int comp = 0; comp < 3; comp++)
        {
          pu.cu->licScale[list][comp] = 32;
          pu.cu->licOffset[list][comp] = 0;
        }
      }
    }
  }
  else
  {
    pu.cu->licInheritPara = false;
    for (int list = 0; list < 2; list++)
    {
      for (int comp = 0; comp < 3; comp++)
      {
        pu.cu->licScale[list][comp] = 32;
        pu.cu->licOffset[list][comp] = 0;
      }
    }
  }
}

template <typename MergeCtxType>
void MergeCtx::loadLICParamFromPu(MergeCtxType& dst, const PredictionUnit* pu, int candIdx, bool allowAltModel, bool hasLIC)
{
  hasLIC &= (pu != nullptr && pu->cs->slice->getUseLIC());
#if JVET_AG0276_NLIC
  allowAltModel &= (pu != nullptr);
  if (pu->cu->altLMFlag && !allowAltModel)
  {
    hasLIC = false;
  }
#endif

  if (!hasLIC)
  {
    MergeCtx::setDefaultLICParamToCtx(dst, candIdx);
#if JVET_AG0276_NLIC
    dst.altLMParaNeighbours[candIdx].resetAltLinearModel();
#endif
    return;
  }

  CHECK(pu == nullptr, "pu cannot be a null pointer");
  dst.licInheritPara[candIdx] = true;
#if JVET_AG0276_NLIC
  if (allowAltModel)
  {
    dst.altLMParaNeighbours[candIdx] = pu->cu->altLMParaUnit;
  }
  else
  {
    dst.altLMParaNeighbours[candIdx].resetAltLinearModel();
  }

#endif

#if JVET_AG0276_NLIC
  if (allowAltModel && pu->cu->altLMFlag)
  {
    setLICParamUsingAltLM(dst, candIdx);
#if INTER_LIC
    dst.altLMParaNeighbours[candIdx] = pu->cu->altLMBRParaUnit;
#endif
    return;
  }
#endif

  for (int list = 0; list < 2; list++)
  {
    for (int comp = 0; comp < 3; comp++)
    {
      dst.licScale[candIdx][list][comp] = pu->cu->licScale[list][comp];
      dst.licOffset[candIdx][list][comp] = pu->cu->licOffset[list][comp];
    }
  }
}

template <typename MergeCtxType>
void MergeCtx::loadLICParamFromMotInfo(MergeCtxType& dst, const MotionInfo* mi, int candIdx, bool allowAltModel, bool hasLIC)
{
  CHECK(true, "Invalid function");
}

template <typename MergeCtxType>
void MergeCtx::copyLICParamFromCtx(MergeCtxType& dst, int candIdxDst, const MergeCtxType& src, int candIdxSrc)
{
  dst.licInheritPara[candIdxDst] = src.licInheritPara[candIdxSrc];
  for (int list = 0; list < 2; list++)
  {
    if (src.interDirNeighbours[candIdxSrc] & (list + 1))
    {
      for (int comp = 0; comp < 3; comp++)
      {
        dst.licScale[candIdxDst][list][comp] = src.licScale[candIdxSrc][list][comp];
        dst.licOffset[candIdxDst][list][comp] = src.licOffset[candIdxSrc][list][comp];
      }
    }
    else
    {
      for (int comp = 0; comp < 3; comp++)
      {
        dst.licScale[candIdxDst][list][comp] = 32;
        dst.licOffset[candIdxDst][list][comp] = 0;
      }
    }
  }
}

template <typename MergeCtxType>
void MergeCtx::setDefaultLICParamToCtx(MergeCtxType& dst, int candIdx)
{
  dst.licInheritPara[candIdx] = false;
  for (int list = 0; list < 2; list++)
  {
    for (int comp = 0; comp < 3; comp++)
    {
      dst.licScale[candIdx][list][comp] = 32;
      dst.licOffset[candIdx][list][comp] = 0;
    }
  }
}

template <typename MergeCtxType>
void MergeCtx::setInheritAndLICFlags(MergeCtxType& dst, int candIdx)
{
  bool licL0 = false;
  bool licL1 = false;

  if (dst.interDirNeighbours[candIdx] & 1)
  {
    licL0 = dst.licScale[candIdx][0][0] != 32 || dst.licScale[candIdx][0][1] != 32 || dst.licScale[candIdx][0][2] != 32 ||
      dst.licOffset[candIdx][0][0] != 0 || dst.licOffset[candIdx][0][1] != 0 || dst.licOffset[candIdx][0][2] != 0;
  }

  if (dst.interDirNeighbours[candIdx] & 2)
  {
    licL1 = dst.licScale[candIdx][1][0] != 32 || dst.licScale[candIdx][1][1] != 32 || dst.licScale[candIdx][1][2] != 32 ||
      dst.licOffset[candIdx][1][0] != 0 || dst.licOffset[candIdx][1][1] != 0 || dst.licOffset[candIdx][1][2] != 0;
  }

  dst.licInheritPara[candIdx] = (licL0 | licL1);
  dst.licFlags[candIdx] = dst.licInheritPara[candIdx];
}

#if JVET_AG0276_NLIC
template <typename MergeCtxType>
void MergeCtx::setLICParamUsingAltLM(MergeCtxType& dst, int candIdx)
{
  dst.licInheritPara[candIdx] = true;
  for (int list = 0; list < 2; list++)
  {
    if (dst.interDirNeighbours[candIdx] & (list + 1))
    {
      for (int comp = 0; comp < 3; comp++)
      {
        dst.licScale[candIdx][list][comp] = dst.altLMParaNeighbours[candIdx].scale[comp];
        dst.licOffset[candIdx][list][comp] = dst.altLMParaNeighbours[candIdx].offset[comp];
      }
    }
    else
    {
      for (int comp = 0; comp < 3; comp++)
      {
        dst.licScale[candIdx][list][comp] = 32;
        dst.licOffset[candIdx][list][comp] = 0;
      }
    }
  }
}
#endif

void MergeCtx::setLICParamToPu(PredictionUnit& pu, int candIdx, bool hasLIC) { MergeCtx::setLICParamToPu(*this, pu, candIdx, hasLIC); }
void MergeCtx::setLICParamToPu(PredictionUnit& pu, int candIdx, bool hasLIC) const { MergeCtx::setLICParamToPu(*this, pu, candIdx, hasLIC); }
void MergeCtx::loadLICParamFromPu(const PredictionUnit* pu, int candIdx, bool allowAltModel, bool hasLIC) { MergeCtx::loadLICParamFromPu(*this, pu, candIdx, allowAltModel, hasLIC); }
void MergeCtx::loadLICParamFromMotInfo(const MotionInfo*     mi, int candIdx, bool allowAltModel, bool hasLIC) { MergeCtx::loadLICParamFromMotInfo(*this, mi, candIdx, allowAltModel, hasLIC); }
void MergeCtx::copyLICParamFromCtx(int candIdx, const MergeCtx& src, int candIdxSrc) { MergeCtx::copyLICParamFromCtx(*this, candIdx, src, candIdxSrc); }
void MergeCtx::setDefaultLICParamToCtx(int candIdx) { MergeCtx::setDefaultLICParamToCtx(*this, candIdx); }
void MergeCtx::setInheritAndLICFlags(int candIdx) { MergeCtx::setInheritAndLICFlags(*this, candIdx); }
#if JVET_AG0276_NLIC
void MergeCtx::setLICParamUsingAltLM(int candIdx) { MergeCtx::setLICParamUsingAltLM(*this, candIdx); }
#endif
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
void MergeCtx::setIbcL1Info( PredictionUnit& pu, int candIdx )
{
  pu.interDir = 3;
  pu.ibcMergeIdx1 = candIdx;
  pu.mv[REF_PIC_LIST_1] = mvFieldNeighbours[candIdx][0].mv;
  pu.refIdx[REF_PIC_LIST_1] = IBC_REF_IDX;
#if JVET_AC0112_IBC_LIC
  pu.cu->ibcLicFlag = false;
#endif
#if JVET_AA0070_RRIBC
  pu.cu->rribcFlipType = 0;
#endif
}
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
void AffineMergeCtx::setLICParamToPu(PredictionUnit& pu, int candIdx, bool hasLIC) { MergeCtx::setLICParamToPu(*this, pu, candIdx, hasLIC); }
void AffineMergeCtx::setLICParamToPu(PredictionUnit& pu, int candIdx, bool hasLIC) const { MergeCtx::setLICParamToPu(*this, pu, candIdx, hasLIC); }
void AffineMergeCtx::loadLICParamFromPu(const PredictionUnit* pu, int candIdx, bool allowAltModel, bool hasLIC) { MergeCtx::loadLICParamFromPu(*this, pu, candIdx, allowAltModel, hasLIC); }
void AffineMergeCtx::loadLICParamFromMotInfo(const MotionInfo*     mi, int candIdx, bool allowAltModel, bool hasLIC) { MergeCtx::loadLICParamFromMotInfo(*this, mi, candIdx, allowAltModel, hasLIC); }
void AffineMergeCtx::copyLICParamFromCtx(int candIdx, const AffineMergeCtx& src, int candIdxSrc) { MergeCtx::copyLICParamFromCtx(*this, candIdx, src, candIdxSrc); }
void AffineMergeCtx::setDefaultLICParamToCtx(int candIdx) { MergeCtx::setDefaultLICParamToCtx(*this, candIdx); }
void AffineMergeCtx::setInheritAndLICFlags(int candIdx) { MergeCtx::setInheritAndLICFlags(*this, candIdx); }
#if JVET_AG0276_NLIC
void AffineMergeCtx::setLICParamUsingAltLM(int candIdx) { MergeCtx::setLICParamUsingAltLM(*this, candIdx); }
#endif
#endif

#if NON_ADJACENT_MRG_CAND || ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS || MULTI_PASS_DMVR || GPM_EXTENSION || (IBC_ARMC_TM || IBC_LIST_MODIFY) || GPM_EXTENSION
bool MergeCtx::xCheckSimilarMotion(int mergeCandIndex, uint32_t mvdSimilarityThresh, int compareNum) const
{
  if (mvFieldNeighbours[mergeCandIndex][0].refIdx < 0 && mvFieldNeighbours[mergeCandIndex][1].refIdx < 0)
  {
    return true;
  }

  if (compareNum == -1)
  {
    compareNum = mergeCandIndex;
  }

  if (mvdSimilarityThresh > 1)
  {
    for (uint32_t ui = 0; ui < compareNum; ui++)
    {
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
      if(licInheritPara[ui] == licInheritPara[mergeCandIndex])
#endif
      if (interDirNeighbours[ui] == interDirNeighbours[mergeCandIndex])
      {
        if (interDirNeighbours[ui] == 3)
        {
          if (mvFieldNeighbours[ui][0].refIdx == mvFieldNeighbours[mergeCandIndex][0].refIdx &&
              mvFieldNeighbours[ui][1].refIdx == mvFieldNeighbours[mergeCandIndex][1].refIdx )
          {
            Mv mvDiffL0 = mvFieldNeighbours[ui][0].mv - mvFieldNeighbours[mergeCandIndex][0].mv;
            Mv mvDiffL1 = mvFieldNeighbours[ui][1].mv - mvFieldNeighbours[mergeCandIndex][1].mv;

            if (mvDiffL0.getAbsHor() < mvdSimilarityThresh && mvDiffL0.getAbsVer() < mvdSimilarityThresh
             && mvDiffL1.getAbsHor() < mvdSimilarityThresh && mvDiffL1.getAbsVer() < mvdSimilarityThresh)
            {
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
              if (licInheritPara[ui])
              {
                for (int comp = 0; comp < 1; comp++)
                {
                  if (licScale [ui][0][comp] != licScale [mergeCandIndex][0][comp]) return false;
                  if (licOffset[ui][0][comp] != licOffset[mergeCandIndex][0][comp]) return false;
                  if (licScale [ui][1][comp] != licScale [mergeCandIndex][1][comp]) return false;
                  if (licOffset[ui][1][comp] != licOffset[mergeCandIndex][1][comp]) return false;
                }
              }
#endif
              return true;
            }
          }
        }
        else if (interDirNeighbours[ui] == 1)
        {
          if (mvFieldNeighbours[ui][0].refIdx == mvFieldNeighbours[mergeCandIndex][0].refIdx )
          {
            Mv mvDiff = mvFieldNeighbours[ui][0].mv - mvFieldNeighbours[mergeCandIndex][0].mv;
            if (mvDiff.getAbsHor() < mvdSimilarityThresh && mvDiff.getAbsVer() < mvdSimilarityThresh)
            {
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
              if (licInheritPara[ui])
              {
                for (int comp = 0; comp < 1; comp++)
                {
                  if (licScale [ui][0][comp] != licScale [mergeCandIndex][0][comp]) return false;
                  if (licOffset[ui][0][comp] != licOffset[mergeCandIndex][0][comp]) return false;
                }
              }
#endif
              return true;
            }
          }
        }
        else if (interDirNeighbours[ui] == 2)
        {
          if (mvFieldNeighbours[ui][1].refIdx == mvFieldNeighbours[mergeCandIndex][1].refIdx )
          {
            Mv mvDiff = mvFieldNeighbours[ui][1].mv - mvFieldNeighbours[mergeCandIndex][1].mv;
            if (mvDiff.getAbsHor() < mvdSimilarityThresh && mvDiff.getAbsVer() < mvdSimilarityThresh)
            {
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
              if (licInheritPara[ui])
              {
                for (int comp = 0; comp < 1; comp++)
                {
                  if (licScale [ui][1][comp] != licScale [mergeCandIndex][1][comp]) return false;
                  if (licOffset[ui][1][comp] != licOffset[mergeCandIndex][1][comp]) return false;
                }
              }
#endif
              return true;
            }
          }
        }
      }
    }

    return false;
  }

  for (uint32_t ui = 0; ui < compareNum; ui++)
  {
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    if(licInheritPara[ui] == licInheritPara[mergeCandIndex])
#endif
    if (interDirNeighbours[ui] == interDirNeighbours[mergeCandIndex])
    {
      if (interDirNeighbours[ui] == 3)
      {
        if (mvFieldNeighbours[ui][0].refIdx == mvFieldNeighbours[mergeCandIndex][0].refIdx &&
            mvFieldNeighbours[ui][1].refIdx == mvFieldNeighbours[mergeCandIndex][1].refIdx &&
            mvFieldNeighbours[ui][0].mv     == mvFieldNeighbours[mergeCandIndex][0].mv     &&
            mvFieldNeighbours[ui][1].mv     == mvFieldNeighbours[mergeCandIndex][1].mv)
        {
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
          if (licInheritPara[ui])
          {
            for (int comp = 0; comp < 1; comp++)
            {
              if (licScale [ui][0][comp] != licScale [mergeCandIndex][0][comp]) return false;
              if (licOffset[ui][0][comp] != licOffset[mergeCandIndex][0][comp]) return false;
              if (licScale [ui][1][comp] != licScale [mergeCandIndex][1][comp]) return false;
              if (licOffset[ui][1][comp] != licOffset[mergeCandIndex][1][comp]) return false;
            }
          }
#endif
          return true;
        }
      }
      else if (interDirNeighbours[ui] == 1)
      {
        if (mvFieldNeighbours[ui][0].refIdx == mvFieldNeighbours[mergeCandIndex][0].refIdx &&
            mvFieldNeighbours[ui][0].mv     == mvFieldNeighbours[mergeCandIndex][0].mv)
        {
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
          if (licInheritPara[ui])
          {
            for (int comp = 0; comp < 1; comp++)
            {
              if (licScale [ui][0][comp] != licScale [mergeCandIndex][0][comp]) return false;
              if (licOffset[ui][0][comp] != licOffset[mergeCandIndex][0][comp]) return false;
            }
          }
#endif
          return true;
        }
      }
      else if (interDirNeighbours[ui] == 2)
      {
        if (mvFieldNeighbours[ui][1].refIdx == mvFieldNeighbours[mergeCandIndex][1].refIdx &&
            mvFieldNeighbours[ui][1].mv     == mvFieldNeighbours[mergeCandIndex][1].mv)
        {
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
          if (licInheritPara[ui])
          {
            for (int comp = 0; comp < 1; comp++)
            {
              if (licScale [ui][1][comp] != licScale [mergeCandIndex][1][comp]) return false;
              if (licOffset[ui][1][comp] != licOffset[mergeCandIndex][1][comp]) return false;
            }
          }
#endif
          return true;
        }
      }
    }
  }

  return false;
}
#endif

#if INTER_LIC || defined(TOOLS)
void MergeCtx::initMrgCand(int cnt)
{
  bcwIdx[cnt] = BCW_DEFAULT;
#if JVET_AG0276_NLIC
  altLMFlag[cnt] = false;
  altLMParaNeighbours[cnt].resetAltLinearModel();
#endif
  licFlags[cnt] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  setDefaultLICParamToCtx(cnt);
#endif
#if JVET_AC0112_IBC_LIC
  ibcLicFlags[cnt] = false;
#endif
#if JVET_AA0070_RRIBC
  rribcFlipTypes[cnt] = 0;
#endif
  interDirNeighbours[cnt] = 0;
  mvFieldNeighbours[cnt][REF_PIC_LIST_0].refIdx = NOT_VALID;
  mvFieldNeighbours[cnt][REF_PIC_LIST_1].refIdx = NOT_VALID;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  mvFieldNeighbours[cnt][REF_PIC_LIST_0].mv.setZero();
  mvFieldNeighbours[cnt][REF_PIC_LIST_1].mv.setZero();
#endif
  useAltHpelIf[cnt] = false;
#if MULTI_HYP_PRED
  addHypNeighbours[cnt].clear();
#endif
#if CMVP
  candtype[cnt] = -1;
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
  refineTmvpParams.refineTmvpRefList[(cnt << 1)] = REF_PIC_LIST_X;
  refineTmvpParams.refineTmvpRefList[(cnt << 1) + 1] = REF_PIC_LIST_X;
#endif
}

void MergeCtx::clearAll(int num)
{
#if IBC_ARMC_TM
  num = std::min(num, NUM_MERGE_CANDS);
#else
  num = std::min(num, MRG_MAX_NUM_CANDS);
#endif
  for (int i = num - 1; i >= 0; --i)
  {
    initMrgCand(i);
  }
}
#endif

#if INTER_LIC
void MergeCtx::swapLICFlag(int num)
{
  num = num == NOT_VALID ? numValidMergeCand : num;
  for (int i = num - 1; i >= 0; i--)
  {
    licFlags[i] = !licFlags[i];
#if BCW_LIC_COMBO_OFF
    bcwIdx[i] = BCW_DEFAULT;
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    licInheritPara[i] = false;
    setDefaultLICParamToCtx(i);
#endif
  }
}
#endif

void MergeCtx::getMmvdDeltaMv(const Slice& slice, const MmvdIdx candIdx, Mv deltaMv[NUM_REF_PIC_LIST_01]) const
{
  const int mvdBaseIdx = candIdx.pos.baseIdx;
  const int mvdStep = candIdx.pos.step;
  const int mvdPosition = candIdx.pos.position;

  int offset = 1 << (mvdStep + MV_FRACTIONAL_BITS_DIFF);
  if (slice.getPicHeader()->getDisFracMMVD())
  {
    offset <<= 2;
  }
  const int refList0 = mmvdBaseMv[mvdBaseIdx][REF_PIC_LIST_0].refIdx;
  const int refList1 = mmvdBaseMv[mvdBaseIdx][REF_PIC_LIST_1].refIdx;

  const Mv dMvTable[4] = { Mv(offset,0), Mv(-offset,0), Mv(0, offset), Mv(0, -offset) };
  if ((refList0 != -1) && (refList1 != -1))
  {
    const int poc0 = slice.getRefPOC(REF_PIC_LIST_0, refList0);
    const int poc1 = slice.getRefPOC(REF_PIC_LIST_1, refList1);
    const int currPoc = slice.getPOC();
    deltaMv[0] = dMvTable[mvdPosition];

    if ((poc0 - currPoc) == (poc1 - currPoc))
    {
      deltaMv[1] = deltaMv[0];
    }
    else if (abs(poc1 - currPoc) > abs(poc0 - currPoc))
    {
      const int scale = PU::getDistScaleFactor(currPoc, poc0, currPoc, poc1);
      deltaMv[1] = deltaMv[0];
      const bool isL0RefLongTerm = slice.getRefPic(REF_PIC_LIST_0, refList0)->longTerm;
      const bool isL1RefLongTerm = slice.getRefPic(REF_PIC_LIST_1, refList1)->longTerm;
      if (isL0RefLongTerm || isL1RefLongTerm)
      {
        if ((poc1 - currPoc)*(poc0 - currPoc) > 0)
        {
          deltaMv[0] = deltaMv[1];
        }
        else
        {
          deltaMv[0].set(-1 * deltaMv[1].getHor(), -1 * deltaMv[1].getVer());
        }
      }
      else
      {
        deltaMv[0] = deltaMv[1].getScaledMv(scale);
      }
    }
    else
    {
      const int scale = PU::getDistScaleFactor(currPoc, poc1, currPoc, poc0);
      const bool isL0RefLongTerm = slice.getRefPic(REF_PIC_LIST_0, refList0)->longTerm;
      const bool isL1RefLongTerm = slice.getRefPic(REF_PIC_LIST_1, refList1)->longTerm;
      if (isL0RefLongTerm || isL1RefLongTerm)
      {
        if ((poc1 - currPoc)*(poc0 - currPoc) > 0)
        {
          deltaMv[1] = deltaMv[0];
        }
        else
        {
          deltaMv[1].set(-1 * deltaMv[0].getHor(), -1 * deltaMv[0].getVer());
        }
      }
      else
      {
        deltaMv[1] = deltaMv[0].getScaledMv(scale);
      }
    }
  }
  else if (refList0 != -1)
  {
    deltaMv[0] = dMvTable[mvdPosition];
  }
  else if (refList1 != -1)
  {
    deltaMv[1] = dMvTable[mvdPosition];
  }
}

#if IBC_LIST_MODIFY
bool MergeCtx::xCheckSimilarIbcMotion(int mergeCandIndex, uint32_t mvdSimilarityThresh, int compareNum) const
{
  if (mvFieldNeighbours[mergeCandIndex][0].refIdx < 0)
  {
    return true;
  }

  if (mvdSimilarityThresh > 1)
  {
    for (uint32_t ui = 0; ui < mergeCandIndex; ui++)
    {
      Mv mvDiff = mvFieldNeighbours[ui][0].mv - mvFieldNeighbours[mergeCandIndex][0].mv;
      if (mvDiff.getAbsHor() < mvdSimilarityThresh && mvDiff.getAbsVer() < mvdSimilarityThresh)
      {
        return true;
      }
    }
  }
  else
  {
    if (compareNum == -1)
    {
      compareNum = mergeCandIndex;
    }

    for (uint32_t ui = 0; ui < compareNum; ui++)
    {
      if (mvFieldNeighbours[ui][0].mv == mvFieldNeighbours[mergeCandIndex][0].mv)
      {
        return true;
      }
    }
  }

  return false;
}
#endif

void MergeCtx::setMmvdMergeCandiInfo(PredictionUnit &pu, const MmvdIdx candIdx)
{
  Mv tempMv[NUM_REF_PIC_LIST_01];

#if GDR_ENABLED
  const CodingStructure &cs = *pu.cs;
  const bool             isEncodeGdrClean =
    cs.sps->getGDREnabledFlag() && cs.pcv->isEncoder
    && ((cs.picture->gdrParam.inGdrInterval && cs.isClean(pu.Y().topRight(), ChannelType::LUMA))
        || (cs.picture->gdrParam.verBoundary == -1));
#endif

  getMmvdDeltaMv(*pu.cs->slice, candIdx, tempMv);
  const int mvdBaseIdx  = candIdx.pos.baseIdx;

  const int refList0 = mmvdBaseMv[mvdBaseIdx][0].refIdx;
  const int refList1 = mmvdBaseMv[mvdBaseIdx][1].refIdx;

  if ((refList0 != -1) && (refList1 != -1))
  {
    pu.interDir = 3;
    pu.mv[REF_PIC_LIST_0]     = mmvdBaseMv[mvdBaseIdx][0].mv + tempMv[0];
    pu.refIdx[REF_PIC_LIST_0] = refList0;
    pu.mv[REF_PIC_LIST_1]     = mmvdBaseMv[mvdBaseIdx][1].mv + tempMv[1];
    pu.refIdx[REF_PIC_LIST_1] = refList1;
#if GDR_ENABLED
    if (isEncodeGdrClean)
    {
      Mv mv0 = pu.mv[REF_PIC_LIST_0];
      Mv mv1 = pu.mv[REF_PIC_LIST_1];

      int refIdx0 = pu.refIdx[REF_PIC_LIST_0];
      int refIdx1 = pu.refIdx[REF_PIC_LIST_1];

      mmvdValid[mvdBaseIdx][0] = cs.isClean(pu.Y().topRight(), mv0, REF_PIC_LIST_0, refIdx0);
      mmvdValid[mvdBaseIdx][1] = cs.isClean(pu.Y().topRight(), mv1, REF_PIC_LIST_1, refIdx1);

      pu.mvSolid[REF_PIC_LIST_0] = mmvdSolid[mvdBaseIdx][0];
      pu.mvSolid[REF_PIC_LIST_1] = mmvdSolid[mvdBaseIdx][1];

      pu.mvValid[REF_PIC_LIST_0] = mmvdValid[mvdBaseIdx][0];
      pu.mvValid[REF_PIC_LIST_1] = mmvdValid[mvdBaseIdx][1];
    }
#endif
  }
  else if (refList0 != -1)
  {
    pu.interDir = 1;
    pu.mv[REF_PIC_LIST_0]     = mmvdBaseMv[mvdBaseIdx][0].mv + tempMv[0];
    pu.refIdx[REF_PIC_LIST_0] = refList0;
    pu.mv[REF_PIC_LIST_1] = Mv(0, 0);
    pu.refIdx[REF_PIC_LIST_1] = -1;

#if GDR_ENABLED
    if (isEncodeGdrClean)
    {
      Mv mv0 = pu.mv[REF_PIC_LIST_0];
      //Mv mv1 = pu.mv[REF_PIC_LIST_1];

      int refIdx0 = pu.refIdx[REF_PIC_LIST_0];
      //int refIdx1 = pu.refIdx[REF_PIC_LIST_1];

      pu.mvSolid[REF_PIC_LIST_0] = mmvdSolid[mvdBaseIdx][0];
      pu.mvSolid[REF_PIC_LIST_1] = true;

      mmvdValid[mvdBaseIdx][0] = cs.isClean(pu.Y().topRight(), mv0, REF_PIC_LIST_0, refIdx0);
      mmvdValid[mvdBaseIdx][1] = true;

      pu.mvValid[REF_PIC_LIST_0] = mmvdValid[mvdBaseIdx][0];
      pu.mvValid[REF_PIC_LIST_1] = true;
    }
#endif
  }
  else if (refList1 != -1)
  {
    pu.interDir = 2;
    pu.mv[REF_PIC_LIST_0] = Mv(0, 0);
    pu.refIdx[REF_PIC_LIST_0] = -1;
    pu.mv[REF_PIC_LIST_1]     = mmvdBaseMv[mvdBaseIdx][1].mv + tempMv[1];
    pu.refIdx[REF_PIC_LIST_1] = refList1;
#if GDR_ENABLED
    if (isEncodeGdrClean)
    {
      // Mv mv0 = pu.mv[REF_PIC_LIST_0];
      Mv mv1 = pu.mv[REF_PIC_LIST_1];

      // int refIdx0 = pu.refIdx[REF_PIC_LIST_0];
      int refIdx1 = pu.refIdx[REF_PIC_LIST_1];

      mmvdValid[mvdBaseIdx][0] = true;
      mmvdValid[mvdBaseIdx][1] = cs.isClean(pu.Y().topRight(), mv1, REF_PIC_LIST_1, refIdx1);

      pu.mvSolid[REF_PIC_LIST_0] = true;
      pu.mvSolid[REF_PIC_LIST_1] = mmvdSolid[mvdBaseIdx][1];

      pu.mvValid[REF_PIC_LIST_0] = true;
      pu.mvValid[REF_PIC_LIST_1] = mmvdValid[mvdBaseIdx][1];
    }
#endif
  }

  pu.mmvdMergeFlag    = true;
  pu.mmvdMergeIdx     = candIdx;
  pu.mergeFlag        = true;
  pu.regularMergeFlag = true;
  pu.mergeIdx         = candIdx.val;
  pu.mergeType        = MergeType::DEFAULT_N;
#if MULTI_PASS_DMVR
  pu.bdmvrRefine      = false;
#endif

  pu.mvd[REF_PIC_LIST_0] = Mv();
  pu.mvd[REF_PIC_LIST_1] = Mv();
  pu.mvpIdx[REF_PIC_LIST_0] = NOT_VALID;
  pu.mvpIdx[REF_PIC_LIST_1] = NOT_VALID;
  pu.mvpNum[REF_PIC_LIST_0] = NOT_VALID;
  pu.mvpNum[REF_PIC_LIST_1] = NOT_VALID;
  pu.cu->imv                = mmvdUseAltHpelIf[mvdBaseIdx] ? IMV_HPEL : 0;
#if JVET_AG0276_NLIC
  pu.cu->altLMFlag = altLMFlag[mvdBaseIdx];
  pu.cu->altLMParaUnit = altLMParaNeighbours[mvdBaseIdx];
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  bool initializeAltLM = !pu.cu->altLMFlag && !pu.cu->geoFlag;
  if (initializeAltLM)
  {
    pu.cu->altLMParaUnit.resetAltLinearModel();
  }
#endif
#endif
  pu.cu->bcwIdx = (interDirNeighbours[mvdBaseIdx] == 3) ? bcwIdx[mvdBaseIdx] : BCW_DEFAULT;
#if INTER_LIC
  pu.cu->licFlag = licFlags[mvdBaseIdx];
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  setLICParamToPu(pu, mvdBaseIdx, licInheritPara[mvdBaseIdx]);
#endif
#endif
  for (int refList = 0; refList < 2; refList++)
  {
    if (pu.refIdx[refList] >= 0)
    {
      pu.mv[refList].clipToStorageBitDepth();
    }
  }
  PU::restrictBiPredMergeCandsOne(pu);
}

#if JVET_AA0061_IBC_MBVD
bool MergeCtx::setIbcMbvdMergeCandiInfo(PredictionUnit& pu, int candIdx, int candIdxMaped
#if JVET_AE0169_BIPREDICTIVE_IBC
                                      , int candIdx1, int candIdxMaped1
#endif
)
{
  const int mvShift = MV_FRACTIONAL_BITS_DIFF + 2;
  const int refMvdCands[IBC_MBVD_STEP_NUM] = { 1 << mvShift , 2 << mvShift , 4 << mvShift , 8 << mvShift , 12 << mvShift , 16 << mvShift , 24 << mvShift , 32 << mvShift , 40 << mvShift , 48 << mvShift , 56 << mvShift ,
    64 << mvShift , 72 << mvShift , 80 << mvShift , 88 << mvShift , 96 << mvShift , 104 << mvShift , 112 << mvShift , 120 << mvShift , 128 << mvShift };
  int fPosGroup = 0;
  int fPosBaseIdx = 0;
  int fPosStep = 0;
  int tempIdx = 0;
  int fPosPosition = 0;
  Mv tempMv;

  if (candIdxMaped == -1)
  {
    candIdxMaped = candIdx;
  }
  tempIdx = candIdxMaped;

  fPosGroup = tempIdx / (IBC_MBVD_BASE_NUM * IBC_MBVD_MAX_REFINE_NUM);
  tempIdx = tempIdx - fPosGroup * (IBC_MBVD_BASE_NUM * IBC_MBVD_MAX_REFINE_NUM);
  fPosBaseIdx = tempIdx / IBC_MBVD_MAX_REFINE_NUM;
  tempIdx = tempIdx - fPosBaseIdx * (IBC_MBVD_MAX_REFINE_NUM);
  fPosStep = tempIdx / IBC_MBVD_OFFSET_DIR;
  fPosPosition = tempIdx - fPosStep * (IBC_MBVD_OFFSET_DIR);
  int offset = refMvdCands[fPosStep];
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if (!pu.cu->slice->getPicHeader()->getDisFracMBVD() || !pu.cs->slice->getSPS()->getPLTMode())
  {
    offset >>= 2;
  }
#endif

  const int refList0 = ibcMbvdBaseBv[fPosBaseIdx][0].refIdx;
  const int xDir[] = { 1, -1,  0,  0,  1, -1,  1, -1, 2, -2,  2, -2, 1,  1, -1, -1 };
  const int yDir[] = { 0,  0,  1, -1,  1, -1, -1,  1, 1,  1, -1, -1, 2, -2,  2, -2 };

  if (refList0 != -1)
  {
    tempMv = Mv(xDir[fPosPosition] * offset, yDir[fPosPosition] * offset);
#if JVET_AA0070_RRIBC
    //check the BVD direction and base BV flip direction
    if ((rribcFlipTypes[fPosBaseIdx] == 1) && (yDir[fPosPosition] != 0))
    {
      return true;
    }
    if ((rribcFlipTypes[fPosBaseIdx] == 2) && (xDir[fPosPosition] != 0))
    {
      return true;
    }
#endif
    pu.interDir = 1;
    pu.mv[REF_PIC_LIST_0] = ibcMbvdBaseBv[fPosBaseIdx][0].mv + tempMv;
    pu.refIdx[REF_PIC_LIST_0] = refList0;
    pu.mv[REF_PIC_LIST_1] = Mv(0, 0);
    pu.refIdx[REF_PIC_LIST_1] = -1;
  }

  pu.ibcMbvdMergeFlag = true;
  pu.ibcMbvdMergeIdx = candIdx;
  pu.mergeFlag = true;
  pu.mergeType = MergeType::IBC;

#if JVET_AE0169_BIPREDICTIVE_IBC
  pu.ibcMergeIdx1 = MAX_INT;
  if (candIdxMaped1 == -1)
  {
    candIdxMaped1 = candIdx1;
  }
  if (candIdxMaped1 != -1)
  {
    if (candIdx1 < IBC_MRG_MAX_NUM_CANDS)
    {
      fPosBaseIdx = candIdx1;
      tempMv = Mv();
#if JVET_AA0070_RRIBC
      //check the BVD direction and base BV flip direction
      if (rribcFlipTypes[fPosBaseIdx] == 1)
      {
        return true;
      }
      if (rribcFlipTypes[fPosBaseIdx] == 2)
      {
        return true;
      }
#endif
    }
    else
    {
      tempIdx = candIdxMaped1;

      fPosGroup = tempIdx / (IBC_MBVD_BASE_NUM * IBC_MBVD_MAX_REFINE_NUM);
      tempIdx = tempIdx - fPosGroup * (IBC_MBVD_BASE_NUM * IBC_MBVD_MAX_REFINE_NUM);
      fPosBaseIdx = tempIdx / IBC_MBVD_MAX_REFINE_NUM;
      tempIdx = tempIdx - fPosBaseIdx * (IBC_MBVD_MAX_REFINE_NUM);
      fPosStep = tempIdx / IBC_MBVD_OFFSET_DIR;
      fPosPosition = tempIdx - fPosStep * (IBC_MBVD_OFFSET_DIR);
      int offset = refMvdCands[fPosStep];
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
      if (!pu.cu->slice->getPicHeader()->getDisFracMBVD() || !pu.cs->slice->getSPS()->getPLTMode())
      {
        offset >>= 2;
      }
#endif

      tempMv = Mv(xDir[fPosPosition] * offset, yDir[fPosPosition] * offset);
#if JVET_AA0070_RRIBC
      //check the BVD direction and base BV flip direction
      if ((rribcFlipTypes[fPosBaseIdx] == 1) && (yDir[fPosPosition] != 0))
      {
        return true;
      }
      if ((rribcFlipTypes[fPosBaseIdx] == 2) && (xDir[fPosPosition] != 0))
      {
        return true;
      }
#endif
    }
    pu.interDir = 3;
    pu.mv[REF_PIC_LIST_1] = ibcMbvdBaseBv[fPosBaseIdx][0].mv + tempMv;
    pu.refIdx[REF_PIC_LIST_1] = IBC_REF_IDX;
    pu.ibcMergeIdx1 = candIdx1;
  }
#endif

  pu.mvd[REF_PIC_LIST_0] = Mv();
  pu.mvd[REF_PIC_LIST_1] = Mv();
  pu.mvpIdx[REF_PIC_LIST_0] = NOT_VALID;
  pu.mvpIdx[REF_PIC_LIST_1] = NOT_VALID;
  pu.mvpNum[REF_PIC_LIST_0] = NOT_VALID;
  pu.mvpNum[REF_PIC_LIST_1] = NOT_VALID;

#if JVET_AE0169_BIPREDICTIVE_IBC
  pu.cu->bcwIdx = BCW_DEFAULT;
#else
  pu.cu->bcwIdx = (interDirNeighbours[fPosBaseIdx] == 3) ? bcwIdx[fPosBaseIdx] : BCW_DEFAULT;
#endif

  for (int refList = 0; refList < 2; refList++)
  {
    if (pu.refIdx[refList] >= 0)
    {
      pu.mv[refList].clipToStorageBitDepth();
    }
  }
  pu.bv = pu.mv[REF_PIC_LIST_0];
  pu.bv.changePrecision(MvPrecision::SIXTEENTH, MvPrecision::ONE); // used for only integer resolution
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if (pu.cs->sps->getIBCFracFlag())
  {
    pu.cu->imv = (!pu.cu->geoFlag && useAltHpelIf[fPosBaseIdx]) ? IMV_HPEL : 0;
  }
  else
#endif
  pu.cu->imv = pu.cu->imv == IMV_HPEL ? 0 : pu.cu->imv;
#if JVET_AC0112_IBC_LIC
  pu.cu->ibcLicFlag = 
#if JVET_AE0169_BIPREDICTIVE_IBC
                      pu.interDir == 3 ? false :
#endif
                      ibcLicFlags[fPosBaseIdx];
#endif
#if JVET_AA0070_RRIBC
  pu.cu->rribcFlipType = 
#if JVET_AE0169_BIPREDICTIVE_IBC
                         pu.interDir == 3 ? 0 :
#endif
                         rribcFlipTypes[fPosBaseIdx];
#endif
#if MULTI_HYP_PRED
  pu.addHypData.clear();
  pu.numAddHyps = 0;
#endif
  return false;
}
#endif

#if defined(TOOLS)
template <bool isIBC>
void MergeCtx::copyMrgCand(int dstCandIdx, MergeCtx& srcCtx, int srcCandIdx)
{
  if (this == (&srcCtx) && dstCandIdx == srcCandIdx)
  {
    return;
  }

  for (int r = 0; r < 2; ++r)
  {
    mvFieldNeighbours[dstCandIdx][r] = srcCtx.mvFieldNeighbours[srcCandIdx][r];
#if GDR_ENABLED
    mvSolid[dstCandIdx][r] = srcCtx.mvSolid[srcCandIdx][r];
    mvValid[dstCandIdx][r] = srcCtx.mvValid[srcCandIdx][r];
    mvPos  [dstCandIdx][r] = srcCtx.mvPos  [srcCandIdx][r];
    mvType [dstCandIdx][r] = srcCtx.mvType [srcCandIdx][r];
#endif
  }
  bcwIdx           [dstCandIdx]    = srcCtx.bcwIdx           [srcCandIdx];
#if JVET_AG0276_NLIC
  altLMFlag        [dstCandIdx]    = srcCtx.altLMFlag        [srcCandIdx];
  altLMParaNeighbours[dstCandIdx]  = srcCtx.altLMParaNeighbours[srcCandIdx];
#endif
#if INTER_LIC
  licFlags         [dstCandIdx]    = srcCtx.licFlags         [srcCandIdx];
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  copyLICParamFromCtx(dstCandIdx, srcCtx, srcCandIdx);
#endif
#endif
  interDirNeighbours[dstCandIdx]   = srcCtx.interDirNeighbours[srcCandIdx];
  useAltHpelIf      [dstCandIdx]   = srcCtx.useAltHpelIf      [srcCandIdx];
#if MULTI_HYP_PRED
  addHypNeighbours  [dstCandIdx]   = srcCtx.addHypNeighbours  [srcCandIdx];
#endif
#if CMVP
  candtype          [dstCandIdx]   = srcCtx.candtype[srcCandIdx];
#endif

  if (isIBC)
  {
#if JVET_AC0112_IBC_LIC
    ibcLicFlags   [dstCandIdx] = srcCtx.ibcLicFlags   [srcCandIdx];
#endif
#if JVET_AA0070_RRIBC
    rribcFlipTypes[dstCandIdx] = srcCtx.rribcFlipTypes[srcCandIdx];
#endif
  }
}
#endif

#if GPM_EXTENSION
void MergeCtx::setGeoMmvdMergeInfo(PredictionUnit& pu, int mergeIdx, int mmvdIdx) const
{
  bool extMMVD = pu.cs->picHeader->getGPMMMVDTableFlag();
  CHECKD(mergeIdx >= numValidMergeCand, "Merge candidate does not exist");
  CHECKD(mmvdIdx >= (extMMVD ? GPM_EXT_MMVD_MAX_REFINE_NUM : GPM_MMVD_MAX_REFINE_NUM), "GPM MMVD index is invalid");
  CHECKD(!pu.cu->geoFlag || CU::isIBC(*pu.cu), "incorrect GPM setting")

  pu.regularMergeFlag = !(pu.ciipFlag || pu.cu->geoFlag);
  pu.mergeFlag = true;
  pu.mmvdMergeFlag = false;

  int desiredDir = interDirNeighbours[mergeIdx];

  if (interDirNeighbours[mergeIdx] == 3)
  {
    if (!pu.cs->slice->getCheckLDC())
    {
      desiredDir = (mergeIdx % 2) + 1;
    }
  }
  pu.interDir = desiredDir;

  pu.cu->imv = 0;
  pu.mergeIdx = mergeIdx;
  pu.mergeType = MergeType::DEFAULT_N;

#if MULTI_PASS_DMVR
  pu.bdmvrRefine = false;
#endif
#if INTER_LIC
  pu.cu->licFlag = pu.cs->slice->getUseLIC() ? licFlags[mergeIdx] : false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  setLICParamToPu(pu, mergeIdx, licInheritPara[mergeIdx]);
#endif
#if JVET_AG0276_NLIC
  pu.cu->altLMFlag = altLMFlag[mergeIdx];
  pu.cu->altLMParaUnit = altLMParaNeighbours[mergeIdx];
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  bool initializeAltLM = !pu.cu->altLMFlag && !pu.cu->geoFlag;
  if (initializeAltLM)
  {
    pu.cu->altLMParaUnit.resetAltLinearModel();
  }
#endif
#if !JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  if (pu.interDir == 3)
  {
    CHECK(pu.cu->licFlag, "LIC is not used with bi-prediction in merge");
  }
#endif
#endif
#endif
  Mv  mvOffset = PU::getGpmMmvdOffset(extMMVD, mmvdIdx);

  if (desiredDir == 3)
  {
    pu.refIdx[REF_PIC_LIST_0] = mvFieldNeighbours[mergeIdx][0].refIdx;
    pu.refIdx[REF_PIC_LIST_1] = mvFieldNeighbours[mergeIdx][1].refIdx;
  }
  else
  {
    int listTarget = desiredDir - 1;
    int listEmpty = 1 - listTarget;

    pu.refIdx[RefPicList(listTarget)] = mvFieldNeighbours[mergeIdx][listTarget].refIdx;
    pu.refIdx[RefPicList(listEmpty)] = -1;
  }

  if (pu.refIdx[REF_PIC_LIST_0] >= 0 && pu.refIdx[REF_PIC_LIST_1] >= 0)
  {
    Mv tempMv[2] = { Mv(), Mv() };
    PU::getGpmMmvdOffsetBi(pu, pu.refIdx[REF_PIC_LIST_0], pu.refIdx[REF_PIC_LIST_1], mvOffset, tempMv);
    pu.mv[REF_PIC_LIST_0] = mvFieldNeighbours[mergeIdx][0].mv + tempMv[0];
    pu.mv[REF_PIC_LIST_1] = mvFieldNeighbours[mergeIdx][1].mv + tempMv[1];
  }
  else
  {
    if (pu.refIdx[REF_PIC_LIST_0] >= 0)
    {
      pu.mv[REF_PIC_LIST_0] = mvFieldNeighbours[mergeIdx][0].mv + mvOffset;
    }
    else
    {
      pu.mv[REF_PIC_LIST_0] = Mv();
    }

    if (pu.refIdx[REF_PIC_LIST_1] >= 0)
    {
      pu.mv[REF_PIC_LIST_1] = mvFieldNeighbours[mergeIdx][1].mv + mvOffset;
    }
    else
    {
      pu.mv[REF_PIC_LIST_1] = Mv();
    }
  }

  pu.mvd[REF_PIC_LIST_0] = Mv();
  pu.mvd[REF_PIC_LIST_1] = Mv();
  pu.mvpIdx[REF_PIC_LIST_0] = NOT_VALID;
  pu.mvpIdx[REF_PIC_LIST_1] = NOT_VALID;
  pu.mvpNum[REF_PIC_LIST_0] = NOT_VALID;
  pu.mvpNum[REF_PIC_LIST_1] = NOT_VALID;
  pu.cu->bcwIdx = (interDirNeighbours[mergeIdx] == 3) ? bcwIdx[mergeIdx] : BCW_DEFAULT;

#if MULTI_HYP_PRED
  pu.addHypData.clear();
  pu.numAddHyps = 0;
  pu.numSignalledHyps = 0;
#endif

  PU::restrictBiPredMergeCandsOne(pu);

  pu.mmvdEncOptMode = 0;
}
#endif

#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
void MergeCtx::copyRefineTmvpCtxModellingParams(MergeCtx &orgMergeCtx, uint32_t srcMrgIdxL0, uint32_t srcMrgIdxL1, uint32_t dstMrgIdxL0, uint32_t dstMrgIdxL1)
{
  refineTmvpParams.refineTmvpRefList    [dstMrgIdxL0]    = orgMergeCtx.refineTmvpParams.refineTmvpRefList    [srcMrgIdxL0];
  refineTmvpParams.refineTmvpRefList    [dstMrgIdxL1]    = orgMergeCtx.refineTmvpParams.refineTmvpRefList    [srcMrgIdxL1];
  if (orgMergeCtx.refineTmvpParams.refineTmvpRefList[srcMrgIdxL0] == REF_PIC_LIST_0)
  {
    refineTmvpParams.refineTmvpCol          [dstMrgIdxL0]    = orgMergeCtx.refineTmvpParams.refineTmvpCol          [srcMrgIdxL0];
    refineTmvpParams.refineTmvpRefIdx       [dstMrgIdxL0]    = orgMergeCtx.refineTmvpParams.refineTmvpRefIdx       [srcMrgIdxL0];
    refineTmvpParams.refineTmvpTargetRefIdx [dstMrgIdxL0]    = orgMergeCtx.refineTmvpParams.refineTmvpTargetRefIdx [srcMrgIdxL0];
    refineTmvpParams.refineTmvpSbFlag       [dstMrgIdxL0]    = orgMergeCtx.refineTmvpParams.refineTmvpSbFlag       [srcMrgIdxL0];
    refineTmvpParams.refineTmvpPosition     [dstMrgIdxL0][0] = orgMergeCtx.refineTmvpParams.refineTmvpPosition     [srcMrgIdxL0][0];
    refineTmvpParams.refineTmvpPosition     [dstMrgIdxL0][1] = orgMergeCtx.refineTmvpParams.refineTmvpPosition     [srcMrgIdxL0][1];
    refineTmvpParams.refineTmvpColRefPicList[dstMrgIdxL0]    = orgMergeCtx.refineTmvpParams.refineTmvpColRefPicList[srcMrgIdxL0];
    refineTmvpParams.refineTmvpColRefPOC    [dstMrgIdxL0]    = orgMergeCtx.refineTmvpParams.refineTmvpColRefPOC    [srcMrgIdxL0];
    refineTmvpParams.refineTmvpMiPtr        [dstMrgIdxL0]    = orgMergeCtx.refineTmvpParams.refineTmvpMiPtr        [srcMrgIdxL0];
  }
  else
  {
    CHECK(orgMergeCtx.refineTmvpParams.refineTmvpRefList[srcMrgIdxL0] != REF_PIC_LIST_X, "this is not possible");
  }
  if (orgMergeCtx.refineTmvpParams.refineTmvpRefList[srcMrgIdxL1] == REF_PIC_LIST_1)
  {
    refineTmvpParams.refineTmvpCol          [dstMrgIdxL1]    = orgMergeCtx.refineTmvpParams.refineTmvpCol          [srcMrgIdxL1];
    refineTmvpParams.refineTmvpRefIdx       [dstMrgIdxL1]    = orgMergeCtx.refineTmvpParams.refineTmvpRefIdx       [srcMrgIdxL1];
    refineTmvpParams.refineTmvpTargetRefIdx [dstMrgIdxL1]    = orgMergeCtx.refineTmvpParams.refineTmvpTargetRefIdx [srcMrgIdxL1];
    refineTmvpParams.refineTmvpSbFlag       [dstMrgIdxL1]    = orgMergeCtx.refineTmvpParams.refineTmvpSbFlag       [srcMrgIdxL1];
    refineTmvpParams.refineTmvpPosition     [dstMrgIdxL1][0] = orgMergeCtx.refineTmvpParams.refineTmvpPosition     [srcMrgIdxL1][0];
    refineTmvpParams.refineTmvpPosition     [dstMrgIdxL1][1] = orgMergeCtx.refineTmvpParams.refineTmvpPosition     [srcMrgIdxL1][1];
    refineTmvpParams.refineTmvpColRefPicList[dstMrgIdxL1]    = orgMergeCtx.refineTmvpParams.refineTmvpColRefPicList[srcMrgIdxL1];
    refineTmvpParams.refineTmvpColRefPOC    [dstMrgIdxL1]    = orgMergeCtx.refineTmvpParams.refineTmvpColRefPOC    [srcMrgIdxL1];
    refineTmvpParams.refineTmvpMiPtr        [dstMrgIdxL1]    = orgMergeCtx.refineTmvpParams.refineTmvpMiPtr        [srcMrgIdxL1];
  }
  else
  {
    CHECK(orgMergeCtx.refineTmvpParams.refineTmvpRefList[srcMrgIdxL1] != REF_PIC_LIST_X, "this is not possible");
  }
}
#endif
#if JVET_AG0276_NLIC
bool AffineMergeCtx::xCheckSimilarMotionNLic(int mergeCandIndex, uint32_t mvdSimilarityThresh, bool isAlt) const
{
  if (mvFieldNeighbours[mergeCandIndex][0][0].refIdx < 0 && mvFieldNeighbours[mergeCandIndex][0][1].refIdx < 0)
  {
    return true;
  }

  if (mvdSimilarityThresh > 1)
  {
    int mvdTh = mvdSimilarityThresh;
    for (uint32_t ui = 0; ui < mergeCandIndex; ui++)
    {
      if (!isAlt && altLMFlag[ui])
      {
        continue;
      }
      if (isAlt && !altLMFlag[ui])
      {
        continue;
      }
      if (interDirNeighbours[ui] == interDirNeighbours[mergeCandIndex])
      {
        if (interDirNeighbours[ui] == 3)
        {
          if (mvFieldNeighbours[ui][0][0].refIdx == mvFieldNeighbours[mergeCandIndex][0][0].refIdx &&
            mvFieldNeighbours[ui][0][1].refIdx == mvFieldNeighbours[mergeCandIndex][0][1].refIdx)
          {
            Mv mvDiff0L0 = mvFieldNeighbours[ui][0][0].mv - mvFieldNeighbours[mergeCandIndex][0][0].mv;
            Mv mvDiff0L1 = mvFieldNeighbours[ui][0][1].mv - mvFieldNeighbours[mergeCandIndex][0][1].mv;

            Mv mvDiff1L0 = mvFieldNeighbours[ui][1][0].mv - mvFieldNeighbours[mergeCandIndex][1][0].mv;
            Mv mvDiff1L1 = mvFieldNeighbours[ui][1][1].mv - mvFieldNeighbours[mergeCandIndex][1][1].mv;

            Mv mvDiff2L0 = mvFieldNeighbours[ui][2][0].mv - mvFieldNeighbours[mergeCandIndex][2][0].mv;
            Mv mvDiff2L1 = mvFieldNeighbours[ui][2][1].mv - mvFieldNeighbours[mergeCandIndex][2][1].mv;
            if (mvDiff0L0.getAbsHor() < mvdTh && mvDiff0L0.getAbsVer() < mvdTh
              && mvDiff0L1.getAbsHor() < mvdTh && mvDiff0L1.getAbsVer() < mvdTh
              &&mvDiff1L0.getAbsHor() < mvdTh && mvDiff1L0.getAbsVer() < mvdTh
              && mvDiff1L1.getAbsHor() < mvdTh && mvDiff1L1.getAbsVer() < mvdTh
              &&mvDiff2L0.getAbsHor() < mvdTh && mvDiff2L0.getAbsVer() < mvdTh
              && mvDiff2L1.getAbsHor() < mvdTh && mvDiff2L1.getAbsVer() < mvdTh
              )
            {
              return true;
            }
          }
        }
        else if (interDirNeighbours[ui] == 1)
        {
          if (mvFieldNeighbours[ui][0][0].refIdx == mvFieldNeighbours[mergeCandIndex][0][0].refIdx)
          {
            Mv mvDiff0 = mvFieldNeighbours[ui][0][0].mv - mvFieldNeighbours[mergeCandIndex][0][0].mv;
            Mv mvDiff1 = mvFieldNeighbours[ui][1][0].mv - mvFieldNeighbours[mergeCandIndex][1][0].mv;
            Mv mvDiff2 = mvFieldNeighbours[ui][2][0].mv - mvFieldNeighbours[mergeCandIndex][2][0].mv;
            if (mvDiff0.getAbsHor() < mvdTh && mvDiff0.getAbsVer() < mvdTh
              &&mvDiff1.getAbsHor() < mvdTh && mvDiff1.getAbsVer() < mvdTh
              &&mvDiff2.getAbsHor() < mvdTh && mvDiff2.getAbsVer() < mvdTh
              )
            {
              return true;
            }
          }
        }
        else if (interDirNeighbours[ui] == 2)
        {
          if (mvFieldNeighbours[ui][0][1].refIdx == mvFieldNeighbours[mergeCandIndex][0][1].refIdx)
          {
            Mv mvDiff0 = mvFieldNeighbours[ui][0][1].mv - mvFieldNeighbours[mergeCandIndex][0][1].mv;
            Mv mvDiff1 = mvFieldNeighbours[ui][1][1].mv - mvFieldNeighbours[mergeCandIndex][1][1].mv;
            Mv mvDiff2 = mvFieldNeighbours[ui][2][1].mv - mvFieldNeighbours[mergeCandIndex][2][1].mv;
            if (mvDiff0.getAbsHor() < mvdTh && mvDiff0.getAbsVer() < mvdTh
              &&mvDiff1.getAbsHor() < mvdTh && mvDiff1.getAbsVer() < mvdTh
              && mvDiff2.getAbsHor() < mvdTh && mvDiff2.getAbsVer() < mvdTh
              )
            {
              return true;
            }
          }
        }
      }
    }
    return false;
  }

  for (uint32_t ui = 0; ui < mergeCandIndex; ui++)
  {
    if (!isAlt && altLMFlag[ui])
    {
      continue;
    }
    if (isAlt && !altLMFlag[ui])
    {
      continue;
    }
    if (interDirNeighbours[ui] == interDirNeighbours[mergeCandIndex])
    {
      if (interDirNeighbours[ui] == 3)
      {
        if (mvFieldNeighbours[ui][0][0].refIdx == mvFieldNeighbours[mergeCandIndex][0][0].refIdx &&
          mvFieldNeighbours[ui][0][1].refIdx == mvFieldNeighbours[mergeCandIndex][0][1].refIdx &&
          mvFieldNeighbours[ui][0][0].mv == mvFieldNeighbours[mergeCandIndex][0][0].mv     &&
          mvFieldNeighbours[ui][0][1].mv == mvFieldNeighbours[mergeCandIndex][0][1].mv&&
          mvFieldNeighbours[ui][1][0].mv == mvFieldNeighbours[mergeCandIndex][1][0].mv     &&
          mvFieldNeighbours[ui][1][1].mv == mvFieldNeighbours[mergeCandIndex][1][1].mv&&
          mvFieldNeighbours[ui][2][0].mv == mvFieldNeighbours[mergeCandIndex][2][0].mv     &&
          mvFieldNeighbours[ui][2][1].mv == mvFieldNeighbours[mergeCandIndex][2][1].mv
          )
        {
          return true;
        }
      }
      else if (interDirNeighbours[ui] == 1)
      {
        if (mvFieldNeighbours[ui][0][0].refIdx == mvFieldNeighbours[mergeCandIndex][0][0].refIdx &&
          mvFieldNeighbours[ui][0][0].mv == mvFieldNeighbours[mergeCandIndex][0][0].mv&&
          mvFieldNeighbours[ui][1][0].mv == mvFieldNeighbours[mergeCandIndex][1][0].mv&&
          mvFieldNeighbours[ui][2][0].mv == mvFieldNeighbours[mergeCandIndex][2][0].mv
          )
        {
          return true;
        }
      }
      else if (interDirNeighbours[ui] == 2)
      {
        if (mvFieldNeighbours[ui][0][1].refIdx == mvFieldNeighbours[mergeCandIndex][0][1].refIdx &&
          mvFieldNeighbours[ui][0][1].mv == mvFieldNeighbours[mergeCandIndex][0][1].mv &&
          mvFieldNeighbours[ui][1][1].mv == mvFieldNeighbours[mergeCandIndex][1][1].mv &&
          mvFieldNeighbours[ui][2][1].mv == mvFieldNeighbours[mergeCandIndex][2][1].mv
          )
        {
          return true;
        }
      }
    }
  }
  return false;
}
void AltLMMergeCtx::initAltLMMergeCtx(int idx)
{
  altLMParaNeighbours[idx].resetAltLinearModel();
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  initMrgCand(idx);
#else
  mvFieldNeighbours[idx][0].setMvField(Mv(), -1);
  mvFieldNeighbours[idx][1].setMvField(Mv(), -1);
  interDirNeighbours[idx] = 0;
  bcwIdx[idx] = BCW_DEFAULT;
  useAltHpelIf[idx] = false;
#endif
}

bool AltLMMergeCtx::xCheckSameMotion(int mrgCandIdx, uint32_t mvdSimilarityThresh)
{
  for (int ui = 0; ui < mrgCandIdx; ui++)
  {
    bool sameMotion = false;
    bool sameInterDir = (interDirNeighbours[ui] == interDirNeighbours[mrgCandIdx]);
    if (sameInterDir && interDirNeighbours[mrgCandIdx] == 3)
    {
      sameInterDir = (bcwIdx[ui] == bcwIdx[mrgCandIdx]);
    }

    if (sameInterDir)
    {
      if (interDirNeighbours[ui] == 3)
      {
        if (mvFieldNeighbours[ui][0].refIdx == mvFieldNeighbours[mrgCandIdx][0].refIdx     &&
          mvFieldNeighbours[ui][1].refIdx == mvFieldNeighbours[mrgCandIdx][1].refIdx)
        {
          Mv mvDiffL0 = mvFieldNeighbours[ui][0].mv - mvFieldNeighbours[mrgCandIdx][0].mv;
          Mv mvDiffL1 = mvFieldNeighbours[ui][1].mv - mvFieldNeighbours[mrgCandIdx][1].mv;

          if (mvDiffL0.getAbsHor() < mvdSimilarityThresh && mvDiffL0.getAbsVer() < mvdSimilarityThresh
            && mvDiffL1.getAbsHor() < mvdSimilarityThresh && mvDiffL1.getAbsVer() < mvdSimilarityThresh)
          {
            sameMotion = true;
          }
        }
      }
      else if (interDirNeighbours[ui] == 1)
      {
        if (mvFieldNeighbours[ui][0].refIdx == mvFieldNeighbours[mrgCandIdx][0].refIdx)
        {
          Mv mvDiff = mvFieldNeighbours[ui][0].mv - mvFieldNeighbours[mrgCandIdx][0].mv;
          if (mvDiff.getAbsHor() < mvdSimilarityThresh && mvDiff.getAbsVer() < mvdSimilarityThresh)
          {
            sameMotion = true;
          }
        }
      }
      else if (interDirNeighbours[ui] == 2)
      {
        if (mvFieldNeighbours[ui][1].refIdx == mvFieldNeighbours[mrgCandIdx][1].refIdx)
        {
          Mv mvDiff = mvFieldNeighbours[ui][1].mv - mvFieldNeighbours[mrgCandIdx][1].mv;
          if (mvDiff.getAbsHor() < mvdSimilarityThresh && mvDiff.getAbsVer() < mvdSimilarityThresh)
          {
            sameMotion = true;
          }
        }
      }
    }

    if (sameMotion)
    {
      return true;
    }
  }
  return false;
}
bool AltLMAffineMergeCtx::xCheckSameAffMotion(const PredictionUnit& pu, int cnt)
{
  if (cnt < 1)
  {
    return true;
  }

  const int CPMV_SIMILARITY_THREH = 1;
  const int PARA_SIMILARITY_THREH = 1;

  const int lastIdx = cnt;
  for (int idx = 0; idx < cnt; idx++)
  {
    if (affineType[idx] != affineType[lastIdx])
    {
      continue;
    }

    if (interDirNeighbours[idx] != interDirNeighbours[lastIdx])
    {
      continue;
    }

    if (interDirNeighbours[idx] == 3 && bcwIdx[idx] != bcwIdx[lastIdx])
    {
      continue;
    }

    if ((interDirNeighbours[lastIdx] & 1) != 0)
    {
      if (mvFieldNeighbours[idx][0][0].refIdx != mvFieldNeighbours[lastIdx][0][0].refIdx)
      {
        continue;
      }
      Mv acMvTemp[3];
      int affinePara[4], affineParaLast[4];
      acMvTemp[0] = mvFieldNeighbours[idx][0][0].mv;
      acMvTemp[1] = mvFieldNeighbours[idx][1][0].mv;
      acMvTemp[2] = mvFieldNeighbours[idx][2][0].mv;
      PU::deriveAffineParametersFromMVs(pu, acMvTemp, affinePara, affineType[idx]);
      acMvTemp[0] = mvFieldNeighbours[lastIdx][0][0].mv;
      acMvTemp[1] = mvFieldNeighbours[lastIdx][1][0].mv;
      acMvTemp[2] = mvFieldNeighbours[lastIdx][2][0].mv;
      PU::deriveAffineParametersFromMVs(pu, acMvTemp, affineParaLast, affineType[idx]);

      if (
        abs(mvFieldNeighbours[idx][0][0].mv.getHor() - mvFieldNeighbours[lastIdx][0][0].mv.getHor()) > CPMV_SIMILARITY_THREH ||
        abs(mvFieldNeighbours[idx][0][0].mv.getVer() - mvFieldNeighbours[lastIdx][0][0].mv.getVer()) > CPMV_SIMILARITY_THREH ||
        abs(affinePara[0] - affineParaLast[0]) > PARA_SIMILARITY_THREH ||
        abs(affinePara[2] - affineParaLast[2]) > PARA_SIMILARITY_THREH
        )
      {
        continue;
      }


      if (affineType[idx] == AffineModel::_6_PARAMS)
      {
        if (abs(affinePara[1] - affineParaLast[1]) > PARA_SIMILARITY_THREH ||
          abs(affinePara[3] - affineParaLast[3]) > PARA_SIMILARITY_THREH)
        {
          continue;
        }
      }
    }

    if ((interDirNeighbours[lastIdx] & 2) != 0)
    {
      if (mvFieldNeighbours[idx][0][1].refIdx != mvFieldNeighbours[lastIdx][0][1].refIdx)
      {
        continue;
      }
      Mv acMvTemp[3];
      int affinePara[4], affineParaLast[4];
      acMvTemp[0] = mvFieldNeighbours[idx][0][1].mv;
      acMvTemp[1] = mvFieldNeighbours[idx][1][1].mv;
      acMvTemp[2] = mvFieldNeighbours[idx][2][1].mv;
      PU::deriveAffineParametersFromMVs(pu, acMvTemp, affinePara, affineType[idx]);
      acMvTemp[0] = mvFieldNeighbours[lastIdx][0][1].mv;
      acMvTemp[1] = mvFieldNeighbours[lastIdx][1][1].mv;
      acMvTemp[2] = mvFieldNeighbours[lastIdx][2][1].mv;
      PU::deriveAffineParametersFromMVs(pu, acMvTemp, affineParaLast, affineType[idx]);

      if (
        abs(mvFieldNeighbours[idx][0][1].mv.getHor() - mvFieldNeighbours[lastIdx][0][1].mv.getHor()) > CPMV_SIMILARITY_THREH ||
        abs(mvFieldNeighbours[idx][0][1].mv.getVer() - mvFieldNeighbours[lastIdx][0][1].mv.getVer()) > CPMV_SIMILARITY_THREH ||
        abs(affinePara[0] - affineParaLast[0]) > PARA_SIMILARITY_THREH ||
        abs(affinePara[2] - affineParaLast[2]) > PARA_SIMILARITY_THREH)
      {
        continue;
      }

      if (affineType[idx] == AffineModel::_6_PARAMS)
      {
        if (abs(affinePara[1] - affineParaLast[1]) > PARA_SIMILARITY_THREH ||
          abs(affinePara[3] - affineParaLast[3]) > PARA_SIMILARITY_THREH)
        {
          continue;
        }
      }
    }
    return false;
  }
  return true;
}

void AltLMAffineMergeCtx::initAltLMAffMergeCtx(int idx)
{
  altLMParaNeighbours[idx].resetAltLinearModel();
  for (int mvNum = 0; mvNum < 3; mvNum++)
  {
    mvFieldNeighbours[idx][mvNum][0].setMvField(Mv(), -1);
    mvFieldNeighbours[idx][mvNum][1].setMvField(Mv(), -1);
  }
  interDirNeighbours[idx] = 0;
  affineType[idx] = AffineModel::_4_PARAMS;
  bcwIdx[idx] = BCW_DEFAULT;
#if ENABLE_OBMC
  obmcFlags[idx] = true;
#endif
}

void AltLMAffineMergeCtx::init()
{
  for (int i = 0; i < ALT_AFF_MRG_MAX_NUM_CANDS; i++)
  {
    initAltLMAffMergeCtx(i);
  }
  numValidMergeCand = 0;
}

bool AltLMAffineMergeCtx::xCheckSameAffMotion(const PredictionUnit& pu, int cnt, AltLMAffineMergeCtx& altAffMrgCtx1)
{
  const int cpmvSimilarityThresh = 1;
  const int paraSimilarityThresh = 1;

  const int lastIdx = cnt;
  for (int idx = 0; idx < altAffMrgCtx1.numValidMergeCand; idx++)
  {
    if (altAffMrgCtx1.affineType[idx] != affineType[lastIdx])
    {
      continue;
    }

    if (altAffMrgCtx1.interDirNeighbours[idx] != interDirNeighbours[lastIdx])
    {
      continue;
    }

    if (altAffMrgCtx1.interDirNeighbours[idx] == 3 && altAffMrgCtx1.bcwIdx[idx] != bcwIdx[lastIdx])
    {
      continue;
    }

    if ((interDirNeighbours[lastIdx] & 1) != 0)
    {
      if (altAffMrgCtx1.mvFieldNeighbours[idx][0][0].refIdx != mvFieldNeighbours[lastIdx][0][0].refIdx)
      {
        continue;
      }
      Mv acMvTemp[3];
      int affinePara[4], affineParaLast[4];
      acMvTemp[0] = altAffMrgCtx1.mvFieldNeighbours[idx][0][0].mv;
      acMvTemp[1] = altAffMrgCtx1.mvFieldNeighbours[idx][1][0].mv;
      acMvTemp[2] = altAffMrgCtx1.mvFieldNeighbours[idx][2][0].mv;
      PU::deriveAffineParametersFromMVs(pu, acMvTemp, affinePara, affineType[idx]);
      acMvTemp[0] = mvFieldNeighbours[lastIdx][0][0].mv;
      acMvTemp[1] = mvFieldNeighbours[lastIdx][1][0].mv;
      acMvTemp[2] = mvFieldNeighbours[lastIdx][2][0].mv;
      PU::deriveAffineParametersFromMVs(pu, acMvTemp, affineParaLast, affineType[idx]);

      if (abs(altAffMrgCtx1.mvFieldNeighbours[idx][0][0].mv.getHor() - mvFieldNeighbours[lastIdx][0][0].mv.getHor()) > cpmvSimilarityThresh ||
        abs(altAffMrgCtx1.mvFieldNeighbours[idx][0][0].mv.getVer() - mvFieldNeighbours[lastIdx][0][0].mv.getVer()) > cpmvSimilarityThresh ||
        abs(affinePara[0] - affineParaLast[0]) > paraSimilarityThresh ||
        abs(affinePara[2] - affineParaLast[2]) > paraSimilarityThresh)
      {
        continue;
      }


      if (affineType[idx] == AffineModel::_6_PARAMS)
      {
        if (abs(affinePara[1] - affineParaLast[1]) > paraSimilarityThresh ||
          abs(affinePara[3] - affineParaLast[3]) > paraSimilarityThresh)
        {
          continue;
        }
      }
    }

    if ((interDirNeighbours[lastIdx] & 2) != 0)
    {
      if (altAffMrgCtx1.mvFieldNeighbours[idx][0][1].refIdx != mvFieldNeighbours[lastIdx][0][1].refIdx)
      {
        continue;
      }
      Mv acMvTemp[3];
      int affinePara[4], affineParaLast[4];
      acMvTemp[0] = altAffMrgCtx1.mvFieldNeighbours[idx][0][1].mv;
      acMvTemp[1] = altAffMrgCtx1.mvFieldNeighbours[idx][1][1].mv;
      acMvTemp[2] = altAffMrgCtx1.mvFieldNeighbours[idx][2][1].mv;
      PU::deriveAffineParametersFromMVs(pu, acMvTemp, affinePara, affineType[idx]);
      acMvTemp[0] = mvFieldNeighbours[lastIdx][0][1].mv;
      acMvTemp[1] = mvFieldNeighbours[lastIdx][1][1].mv;
      acMvTemp[2] = mvFieldNeighbours[lastIdx][2][1].mv;
      PU::deriveAffineParametersFromMVs(pu, acMvTemp, affineParaLast, affineType[idx]);

      if (abs(altAffMrgCtx1.mvFieldNeighbours[idx][0][1].mv.getHor() - mvFieldNeighbours[lastIdx][0][1].mv.getHor()) > cpmvSimilarityThresh ||
        abs(altAffMrgCtx1.mvFieldNeighbours[idx][0][1].mv.getVer() - mvFieldNeighbours[lastIdx][0][1].mv.getVer()) > cpmvSimilarityThresh ||
        abs(affinePara[0] - affineParaLast[0]) > paraSimilarityThresh ||
        abs(affinePara[2] - affineParaLast[2]) > paraSimilarityThresh)
      {
        continue;
      }

      if (affineType[idx] == AffineModel::_6_PARAMS)
      {
        if (abs(affinePara[1] - affineParaLast[1]) > paraSimilarityThresh ||
          abs(affinePara[3] - affineParaLast[3]) > paraSimilarityThresh)
        {
          continue;
        }
      }
    }
    return false;
  }
  return true;
}
#endif
#if JVET_AL0160_SBSMVP
bool AffineMergeCtx::xCheckSimilarSbTMVP(PredictionUnit pu, int mergeCandIndex, uint32_t mvdSimilarityThresh) const
{
  if (mvFieldNeighbours[mergeCandIndex][0][0].refIdx < 0 && mvFieldNeighbours[mergeCandIndex][0][1].refIdx < 0)
  {
    return true;
  }
  Size      puSize = pu.lumaSize();
  int       numPartLine = std::max(puSize.width >> ATMVP_SUB_BLOCK_SIZE, 1u);
  int       numPartCol = std::max(puSize.height >> ATMVP_SUB_BLOCK_SIZE, 1u);
  int       puHeight = numPartCol == 1 ? puSize.height : 1 << ATMVP_SUB_BLOCK_SIZE;
  int       puWidth = numPartLine == 1 ? puSize.width : 1 << ATMVP_SUB_BLOCK_SIZE;
  const int incrRow = (puWidth >> ATMVP_SUB_BLOCK_SIZE);
  const ptrdiff_t incrColumn = mrgCtx->subPuMvpMiBuf.stride - (puSize.width >> ATMVP_SUB_BLOCK_SIZE);
  if (mvdSimilarityThresh > 1)
  {
    int mvdTh = mvdSimilarityThresh;
    for (uint32_t ui = 0; ui < mergeCandIndex; ui++)
    {
      if (interDirNeighbours[ui] == interDirNeighbours[mergeCandIndex])
      {
        bool similarCheck = false;
        if (interDirNeighbours[ui] == 3)
        {
          if (mvFieldNeighbours[ui][0][0].refIdx == mvFieldNeighbours[mergeCandIndex][0][0].refIdx
            && mvFieldNeighbours[ui][0][1].refIdx == mvFieldNeighbours[mergeCandIndex][0][1].refIdx)
          {
            Mv mvDiffL0 = mvFieldNeighbours[ui][0][0].mv - mvFieldNeighbours[mergeCandIndex][0][0].mv;
            Mv mvDiffL1 = mvFieldNeighbours[ui][0][1].mv - mvFieldNeighbours[mergeCandIndex][0][1].mv;
            if (mvDiffL0.getAbsHor() < mvdTh && mvDiffL0.getAbsVer() < mvdTh && mvDiffL1.getAbsHor() < mvdTh && mvDiffL1.getAbsVer() < mvdTh)
            {
              similarCheck = true;
            }
          }
        }
        else if (interDirNeighbours[ui] == 1)
        {
          if (mvFieldNeighbours[ui][0][0].refIdx == mvFieldNeighbours[mergeCandIndex][0][0].refIdx)
          {
            Mv mvDiff = mvFieldNeighbours[ui][0][0].mv - mvFieldNeighbours[mergeCandIndex][0][0].mv;
            if (mvDiff.getAbsHor() < mvdTh && mvDiff.getAbsVer() < mvdTh)
            {
              similarCheck = true;
            }
          }
        }
        else if (interDirNeighbours[ui] == 2)
        {
          if (mvFieldNeighbours[ui][0][1].refIdx == mvFieldNeighbours[mergeCandIndex][0][1].refIdx)
          {
            Mv mvDiff = mvFieldNeighbours[ui][0][1].mv - mvFieldNeighbours[mergeCandIndex][0][1].mv;
            if (mvDiff.getAbsHor() < mvdTh && mvDiff.getAbsVer() < mvdTh)
            {
              similarCheck = true;
            }
          }
        }
        if (similarCheck)
        {
#if JVET_AL0160_SBSMVP
          MotionInfo* mi0 = colIdx[ui] >= 0 ? mrgCtx->subPuMvpMiBuf.buf: mrgCtx->subSpatialPuMvpMiBuf[-1 - colIdx[ui]].buf;
          MotionInfo* mi1 = colIdx[mergeCandIndex] >= 0 ? mrgCtx->subPuMvpMiBuf.buf: mrgCtx->subSpatialPuMvpMiBuf[-1 - colIdx[mergeCandIndex]].buf;
#else
          MotionInfo* mi0 = mrgCtx->subPuMvpMiBuf.buf;
          MotionInfo* mi1 = mrgCtx->subPuMvpMiBuf.buf;
#endif
          for (int h = 0; h < puSize.height && similarCheck; h += puHeight)
          {
            for (int w = 0; w < puSize.width && similarCheck; w += puWidth)
            {
              if (mi0->interDir != mi1->interDir)
              {
                similarCheck = false;
              }
              else
              {
                if (mi0->interDir == 1)
                {
                  if (mi1->refIdx[0] == mi0->refIdx[0])
                  {
                    Mv mvDiff = mi0->mv[0] - mi1->mv[0];
                    if (mvDiff.getAbsHor() >= mvdTh || mvDiff.getAbsVer() >= mvdTh)
                    {
                      similarCheck = false;
                    }
                  }
                  else
                  {
                    similarCheck = false;
                  }
                }
                else if (mi0->interDir == 2)
                {
                  if (mi1->refIdx[1] == mi0->refIdx[1])
                  {
                    Mv mvDiff = mi0->mv[1] - mi1->mv[1];
                    if (mvDiff.getAbsHor() >= mvdTh || mvDiff.getAbsVer() >= mvdTh)
                    {
                      similarCheck = false;
                    }
                  }
                  else
                  {
                    similarCheck = false;
                  }
                }
                else
                {
                  if (mi1->refIdx[1] == mi0->refIdx[1] && mi1->refIdx[0] == mi0->refIdx[0])
                  {
                    Mv mvDiffL0 = mi0->mv[1] - mi1->mv[1];
                    Mv mvDiffL1 = mi0->mv[0] - mi1->mv[0];
                    if (mvDiffL0.getAbsHor() >= mvdTh || mvDiffL0.getAbsVer() >= mvdTh || mvDiffL1.getAbsHor() >= mvdTh || mvDiffL1.getAbsVer() >= mvdTh)
                    {
                      similarCheck = false;
                    }
                  }
                  else
                  {
                    similarCheck = false;
                  }
                }
              }
              mi0 += incrRow;
              mi1 += incrRow;
            }
            mi0 += incrColumn;
            mi1 += incrColumn;
          }
          if (similarCheck)
          {
            return true;
          }
        }
      }
    }
    return false;
  }
  else
  {
    for (uint32_t ui = 0; ui < mergeCandIndex; ui++)
    {
#if JVET_AL0160_SBSMVP
      if (colIdx[mergeCandIndex] < 0)
      {
        if (colIdx[mergeCandIndex] == (-1 - SUB_SMVP_TYPE_TR))
        {
          if (colIdx[ui] >= (-1 - SUB_SMVP_TYPE_TL))
          {
            continue;
          }
        }
        else
        {
          if (colIdx[ui] < 0)
          {
            continue;
          }
        }
      }
#endif
      if (interDirNeighbours[ui] == interDirNeighbours[mergeCandIndex])
      {
        bool similarCheck = false;
        if (interDirNeighbours[ui] == 3)
        {
          if (mvFieldNeighbours[ui][0][0].refIdx == mvFieldNeighbours[mergeCandIndex][0][0].refIdx
            && mvFieldNeighbours[ui][0][1].refIdx == mvFieldNeighbours[mergeCandIndex][0][1].refIdx
            && mvFieldNeighbours[ui][0][0].mv == mvFieldNeighbours[mergeCandIndex][0][0].mv
            && mvFieldNeighbours[ui][0][1].mv == mvFieldNeighbours[mergeCandIndex][0][1].mv)
          {
            similarCheck = true;
          }
        }
        else if (interDirNeighbours[ui] == 1)
        {
          if (mvFieldNeighbours[ui][0][0].refIdx == mvFieldNeighbours[mergeCandIndex][0][0].refIdx
            && mvFieldNeighbours[ui][0][0].mv == mvFieldNeighbours[mergeCandIndex][0][0].mv)
          {
            similarCheck = true;
          }
        }
        else if (interDirNeighbours[ui] == 2)
        {
          if (mvFieldNeighbours[ui][0][1].refIdx == mvFieldNeighbours[mergeCandIndex][0][1].refIdx
            && mvFieldNeighbours[ui][0][1].mv == mvFieldNeighbours[mergeCandIndex][0][1].mv)
          {
            similarCheck = true;
          }
        }
        if (similarCheck)
        {
#if JVET_AL0160_SBSMVP
          MotionInfo* mi0 = colIdx[ui] >= 0 ? mrgCtx->subPuMvpMiBuf.buf : mrgCtx->subSpatialPuMvpMiBuf[-1 - colIdx[ui]].buf;
          MotionInfo* mi1 = colIdx[mergeCandIndex] >= 0 ? mrgCtx->subPuMvpMiBuf.buf : mrgCtx->subSpatialPuMvpMiBuf[-1 - colIdx[mergeCandIndex]].buf;
#else
          MotionInfo* mi0 = mrgCtx->subPuMvpMiBuf.buf;
          MotionInfo* mi1 = mrgCtx->subPuMvpMiBuf.buf;
#endif
          for (int h = 0; h < puSize.height && similarCheck; h += puHeight)
          {
            for (int w = 0; w < puSize.width && similarCheck; w += puWidth)
            {
              if (mi0->interDir != mi1->interDir)
              {
                similarCheck = false;
              }
              else
              {
                if (mi0->interDir == 1)
                {
                  if (mi1->refIdx[0] != mi0->refIdx[0] || mi1->mv[0] != mi0->mv[0])
                  {
                    similarCheck = false;
                  }
                }
                else if (mi0->interDir == 2)
                {
                  if (mi1->refIdx[1] != mi0->refIdx[1] || mi1->mv[1] != mi0->mv[1])
                  {
                    similarCheck = false;
                  }
                }
                else
                {
                  if (mi1->refIdx[1] != mi0->refIdx[1] || mi1->mv[1] != mi0->mv[1] || mi1->refIdx[0] != mi0->refIdx[0] || mi1->mv[0] != mi0->mv[0])
                  {
                    similarCheck = false;
                  }
                }
              }
              mi0 += incrRow;
              mi1 += incrRow;
            }
            mi0 += incrColumn;
            mi1 += incrColumn;
          }
          if (similarCheck)
          {
            return true;
          }
        }
      }
    }
  }
  return false;
}
#endif
#if GPM_EXTENSION ||  AFFINE_DMVR
bool AffineMergeCtx::xCheckSimilarMotion(int mergeCandIndex, uint32_t mvdSimilarityThresh) const
{
  if (mvFieldNeighbours[mergeCandIndex][0][0].refIdx < 0 && mvFieldNeighbours[mergeCandIndex][0][1].refIdx < 0)
  {
    return true;
  }

  if (mvdSimilarityThresh > 1)
  {
    int mvdTh = mvdSimilarityThresh;
    for (uint32_t ui = 0; ui < mergeCandIndex; ui++)
    {
      if (interDirNeighbours[ui] == interDirNeighbours[mergeCandIndex])
      {
        if (interDirNeighbours[ui] == 3)
        {
          if (mvFieldNeighbours[ui][0][0].refIdx == mvFieldNeighbours[mergeCandIndex][0][0].refIdx &&
            mvFieldNeighbours[ui][0][1].refIdx == mvFieldNeighbours[mergeCandIndex][0][1].refIdx)
          {

            Mv mvDiff0L0 = mvFieldNeighbours[ui][0][0].mv - mvFieldNeighbours[mergeCandIndex][0][0].mv;
            Mv mvDiff0L1 = mvFieldNeighbours[ui][0][1].mv - mvFieldNeighbours[mergeCandIndex][0][1].mv;

            Mv mvDiff1L0 = mvFieldNeighbours[ui][1][0].mv - mvFieldNeighbours[mergeCandIndex][1][0].mv;
            Mv mvDiff1L1 = mvFieldNeighbours[ui][1][1].mv - mvFieldNeighbours[mergeCandIndex][1][1].mv;

            Mv mvDiff2L0 = mvFieldNeighbours[ui][2][0].mv - mvFieldNeighbours[mergeCandIndex][2][0].mv;
            Mv mvDiff2L1 = mvFieldNeighbours[ui][2][1].mv - mvFieldNeighbours[mergeCandIndex][2][1].mv;

            if (mvDiff0L0.getAbsHor() < mvdTh && mvDiff0L0.getAbsVer() < mvdTh
              && mvDiff0L1.getAbsHor() < mvdTh && mvDiff0L1.getAbsVer() < mvdTh
              && mvDiff1L0.getAbsHor() < mvdTh && mvDiff1L0.getAbsVer() < mvdTh
              && mvDiff1L1.getAbsHor() < mvdTh && mvDiff1L1.getAbsVer() < mvdTh
              && mvDiff2L0.getAbsHor() < mvdTh && mvDiff2L0.getAbsVer() < mvdTh
              && mvDiff2L1.getAbsHor() < mvdTh && mvDiff2L1.getAbsVer() < mvdTh
              )
            {
              return true;
            }
          }
        }
        else
        {
          const uint8_t list = (interDirNeighbours[ui] + 1) % 2;

          if (mvFieldNeighbours[ui][0][list].refIdx == mvFieldNeighbours[mergeCandIndex][0][list].refIdx)
          {
            Mv mvDiff0 = mvFieldNeighbours[ui][0][list].mv - mvFieldNeighbours[mergeCandIndex][0][list].mv;
            Mv mvDiff1 = mvFieldNeighbours[ui][1][list].mv - mvFieldNeighbours[mergeCandIndex][1][list].mv;
            Mv mvDiff2 = mvFieldNeighbours[ui][2][list].mv - mvFieldNeighbours[mergeCandIndex][2][list].mv;

            if (mvDiff0.getAbsHor() < mvdTh && mvDiff0.getAbsVer() < mvdTh
              && mvDiff1.getAbsHor() < mvdTh && mvDiff1.getAbsVer() < mvdTh
              && mvDiff2.getAbsHor() < mvdTh && mvDiff2.getAbsVer() < mvdTh
              )
            {
              return true;
            }
          }
        }
      }
    }
    return false;
  }

  for (uint32_t ui = 0; ui < mergeCandIndex; ui++)
  {
    if (interDirNeighbours[ui] == interDirNeighbours[mergeCandIndex])
    {
      if (interDirNeighbours[ui] == 3)
      {
        if (mvFieldNeighbours[ui][0][0].refIdx == mvFieldNeighbours[mergeCandIndex][0][0].refIdx &&
          mvFieldNeighbours[ui][0][1].refIdx == mvFieldNeighbours[mergeCandIndex][0][1].refIdx &&
          mvFieldNeighbours[ui][0][0].mv == mvFieldNeighbours[mergeCandIndex][0][0].mv &&
          mvFieldNeighbours[ui][0][1].mv == mvFieldNeighbours[mergeCandIndex][0][1].mv &&
          mvFieldNeighbours[ui][1][0].mv == mvFieldNeighbours[mergeCandIndex][1][0].mv &&
          mvFieldNeighbours[ui][1][1].mv == mvFieldNeighbours[mergeCandIndex][1][1].mv &&
          mvFieldNeighbours[ui][2][0].mv == mvFieldNeighbours[mergeCandIndex][2][0].mv &&
          mvFieldNeighbours[ui][2][1].mv == mvFieldNeighbours[mergeCandIndex][2][1].mv)
        {
          return true;
        }
      }
      else
      {
        const uint8_t list = (interDirNeighbours[ui] + 1) % 2;

        if (mvFieldNeighbours[ui][0][list].refIdx == mvFieldNeighbours[mergeCandIndex][0][list].refIdx &&
          mvFieldNeighbours[ui][0][list].mv == mvFieldNeighbours[mergeCandIndex][0][list].mv &&
          mvFieldNeighbours[ui][1][list].mv == mvFieldNeighbours[mergeCandIndex][1][list].mv &&
          mvFieldNeighbours[ui][2][list].mv == mvFieldNeighbours[mergeCandIndex][2][list].mv)
        {
          return true;
        }
      }
    }
  }
  return false;
}

void AffineMergeCtx::setAffMergeInfo(PredictionUnit &pu, int candIdx) const
{
  if (candIdx >= m_indexOffset)
  {
    candIdx -= m_indexOffset;
  }
#if !AFFINE_DMVR
  CHECK(!pu.cu->geoFlag || CU::isIBC(*pu.cu), "incorrect GPM setting")
#endif
  Mv  mvOffset(0, 0);

  pu.cu->affine     = true;
  pu.cu->affineType = affineType[candIdx];
  pu.cu->bcwIdx     = bcwIdx[candIdx];
#if INTER_LIC
  pu.cu->licFlag = licFlags[candIdx];
#if JVET_AG0276_NLIC
  pu.cu->altLMFlag = altLMFlag[candIdx];
  pu.cu->altLMParaUnit = altLMParaNeighbours[candIdx];
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  setLICParamToPu(pu, candIdx, licInheritPara[candIdx]);
#endif
#endif
#if JVET_AL0160_SBSMVP
  pu.colIdx         = colIdx[candIdx];
#endif
  pu.mergeFlag      = true;
  pu.mergeType      = mergeType[candIdx];
  pu.interDir       = interDirNeighbours[candIdx];
  pu.cu->imv        = 0;
#if MULTI_HYP_PRED
  if (pu.cs->pcv->isEncoder)
  {
    pu.numAddHyps = 0;
    pu.numSignalledHyps = 0;
    pu.addHypData.clear();
  }
 
#endif
  if (pu.mergeType == MergeType::SUBPU_ATMVP)
  {
    THROW("Invalid merge type");
  }
  else
  {
    for (int i = 0; i < 2; ++i)
    {
      if (pu.cs->slice->getNumRefIdx(RefPicList(i)) > 0)
      {
        pu.mvpIdx[i]     = 0;
        pu.mvpNum[i]     = 0;
        pu.mvd[i]        = Mv();

        pu.refIdx[i]     = mvFieldNeighbours[candIdx][0][i].refIdx;
        pu.mvAffi[i][0]  = mvFieldNeighbours[candIdx][0][i].mv + mvOffset;
        pu.mvAffi[i][1]  = mvFieldNeighbours[candIdx][1][i].mv + mvOffset;
        pu.mvAffi[i][2]  = mvFieldNeighbours[candIdx][2][i].mv + mvOffset;

        pu.mv[i] = pu.mvAffi[i][0];// For split reordering
      }
      else
      {
        pu.mvpIdx[i]     = 0;
        pu.mvpNum[i]     = 0;
        pu.mvd[i]        = Mv();
        pu.refIdx[i]     = -1;
        pu.mvAffi[i][0]  = Mv();
        pu.mvAffi[i][1]  = Mv();
        pu.mvAffi[i][2]  = Mv();

        pu.mv[i] = Mv();// For split reordering
      }
    }
  }
}
#endif

#if MULTI_PASS_DMVR
void InterPrediction::xBDMVRFillBlkPredPelBuffer(const PredictionUnit& pu, const Picture& refPic, const Mv& _mv, PelUnitBuf& dstBuf, const ClpRng& clpRng)
{
  const ComponentID compID = COMPONENT_Y;
  const CPelBuf     refBuf = refPic.getRecoBuf(refPic.blocks[compID]);

  const int lumaShift = 2 + MV_FRACTIONAL_BITS_DIFF;
  const int horShift = (lumaShift + ::getComponentScaleX(compID, pu.chromaFormat));
  const int verShift = (lumaShift + ::getComponentScaleY(compID, pu.chromaFormat));

  Mv mv(_mv);
  clipMv(mv, pu.lumaPos(), pu.lumaSize(), *pu.cu->cs->sps, *pu.cu->cs->pps);
  const int xInt = mv.getHor() >> horShift;
  const int yInt = mv.getVer() >> verShift;
  const int xFrac = mv.getHor() & ((1 << horShift) - 1);
  const int yFrac = mv.getVer() & ((1 << verShift) - 1);

  const Pel* ref = refBuf.bufAt(pu.blocks[compID].pos().offset(xInt, yInt));
  Pel* dst = dstBuf.bufs[compID].buf;
  ptrdiff_t  refStride = refBuf.stride;
  ptrdiff_t  dstStride = dstBuf.bufs[compID].stride;
  int  bw = (int)dstBuf.bufs[compID].width;
  int  bh = (int)dstBuf.bufs[compID].height;

  const int  nFilterIdx = 0;
  const bool useAltHpelIf = pu.cu->imv == IMV_HPEL;
  const bool biMCForDMVR = true;

  const auto filterIdx =
    biMCForDMVR ? InterpolationFilter::Filter::DMVR
    : (useAltHpelIf ? InterpolationFilter::Filter::HALFPEL_ALT : InterpolationFilter::Filter::DEFAULT);

  if (yFrac == 0)
  {
    m_if.filterHor(compID, ref, refStride, dst, dstStride, bw, bh, xFrac, false/*rndRes=!bi*/, pu.cu->slice->clpRng(compID), filterIdx);
  }
  else if (xFrac == 0)
  {
    m_if.filterVer(compID, ref, refStride, dst, dstStride, bw, bh, yFrac, true, false/*rndRes=!bi*/, pu.cu->slice->clpRng(compID), filterIdx);
  }
  else
  {
    int vFilterSize = isLuma(compID) ? (nFilterIdx == 1 ? NTAPS_BILINEAR : NTAPS_LUMA) : NTAPS_CHROMA;
    if (biMCForDMVR)
    {
      vFilterSize = NTAPS_BILINEAR;
    }
    PelBuf tmpBuf = PelBuf(m_filteredBlockTmp[0][compID], Size(bw + 2 * BDMVR_INTME_RANGE, bh + 2 * BDMVR_INTME_RANGE));

    m_if.filterHor(compID, (Pel*)ref - ((vFilterSize >> 1) - 1) * refStride, refStride, tmpBuf.buf, tmpBuf.stride, bw, bh + vFilterSize - 1, xFrac, false, pu.cu->slice->clpRng(compID), filterIdx);
    JVET_J0090_SET_CACHE_ENABLE(false);
    m_if.filterVer(compID, tmpBuf.buf + ((vFilterSize >> 1) - 1) * tmpBuf.stride, tmpBuf.stride, dst, dstStride, bw, bh, yFrac, false, false/*rndRes=!bi*/, pu.cu->slice->clpRng(compID), filterIdx);
    JVET_J0090_SET_CACHE_ENABLE(true);
  }
}
#endif

#if INTER_LIC
void AffineMergeCtx::swapLICFlag(int num)
{
  num = num == NOT_VALID ? numValidMergeCand : num;
  for (int i = num - 1; i >= 0; i--)
  {
    licFlags[i] = !licFlags[i];
#if BCW_LIC_COMBO_OFF
    bcwIdx[i] = BCW_DEFAULT;
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    setDefaultLICParamToCtx(i);
#endif
  }
}
#endif

#if defined(TOOLS)
void AffineMergeCtx::initAffMrgCand(int candIdx)
{
  for (int r = 0; r < 2; ++r)
  {
    for (int cp = 0; cp < 3; ++cp)
    {
      mvFieldNeighbours[candIdx][cp][r].mv.setZero();
      mvFieldNeighbours[candIdx][cp][r].refIdx = NOT_VALID;
    }
  }
  interDirNeighbours[candIdx] = 0;
  affineType        [candIdx] = AffineModel::_4_PARAMS;
  bcwIdx            [candIdx] = BCW_DEFAULT;
#if INTER_LIC
  licFlags          [candIdx] = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  setDefaultLICParamToCtx(candIdx);
#endif
#endif
  mergeType         [candIdx] = MergeType::DEFAULT_N;
#if ENABLE_OBMC
  obmcFlags         [candIdx] = true;
#endif
#if JVET_AL0160_SBSMVP
  colIdx            [candIdx] = 0;
#endif
}

void AffineMergeCtx::copyAffMrgCand(int dstCandIdx, AffineMergeCtx& srcCtx, int srcCandIdx)
{
  for (int cp = 0; cp < 3; ++cp)
  {
    for (int r = 0; r < 2; ++r)
    {
      mvFieldNeighbours[dstCandIdx][cp][r] = srcCtx.mvFieldNeighbours[srcCandIdx][cp][r];
#if GDR_ENABLED
      mvSolid          [dstCandIdx][cp][r] = srcCtx.mvSolid          [srcCandIdx][cp][r];
      mvValid          [dstCandIdx][cp][r] = srcCtx.mvValid          [srcCandIdx][cp][r];
#endif
    }
  }
  interDirNeighbours[dstCandIdx] = srcCtx.interDirNeighbours[srcCandIdx];
  affineType        [dstCandIdx] = srcCtx.affineType        [srcCandIdx];
  bcwIdx            [dstCandIdx] = srcCtx.bcwIdx            [srcCandIdx];
#if INTER_LIC
  licFlags          [dstCandIdx] = srcCtx.licFlags          [srcCandIdx];
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  copyLICParamFromCtx(dstCandIdx, srcCtx, srcCandIdx);
#endif
#endif
  mergeType         [dstCandIdx] = srcCtx.mergeType         [srcCandIdx];
#if ENABLE_OBMC
  obmcFlags         [dstCandIdx] = srcCtx.obmcFlags         [srcCandIdx];
#endif
}
#endif

#if MULTI_PASS_DMVR
#if ADAPT_DMVR
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
bool InterPrediction::processBDMVRPU2Dir(PredictionUnit& pu, bool subPURefine[2], Mv(&finalMvDir)[2], int mergeIdx)
#else
bool InterPrediction::processBDMVRPU2Dir(PredictionUnit& pu, bool subPURefine[2], Mv(&finalMvDir)[2])
#endif
{
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
  bool useHadmard = false;
  if (mergeIdx != -1
    && pu.cu->cs->sps->getUseAltCost()
    )
  {
    mergeIdx = mergeIdx % BM_MRG_MAX_NUM_CANDS;
    if (mergeIdx % 2 == 0)
    {
      useHadmard = false;
    }
    else
    {
      useHadmard = true;
    }
  }
#endif
  const int lumaArea = pu.lumaSize().area();
  bool       bUseMR = lumaArea > 64;
#if MULTI_PASS_DMVR_EXTENSION
  bUseMR |= (pu.cu->bcwIdx != BCW_DEFAULT);
#endif
  subPURefine[0] = subPURefine[1] = true;

  Distortion minCost = std::numeric_limits<Distortion>::max();
  Mv         mvInitial_PU[2] = { pu.mv[0], pu.mv[1] };
  Mv         mvFinal[2] = { pu.mv[0], pu.mv[1] };

#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
  Distortion initCost = xBDMVRGetMatchingError(pu, mvInitial_PU, bUseMR, useHadmard);
#else
  Distortion initCost = xBDMVRGetMatchingError(pu, mvInitial_PU, bUseMR, false);
#endif
#if JVET_AJ0237_INTERNAL_12BIT
  if (initCost < lumaArea * m_dmvrCostLambda)
#else
  if (initCost < lumaArea)
#endif
  {
    subPURefine[0] = false;
    subPURefine[1] = false;
    finalMvDir[0] = mvFinal[0];
    finalMvDir[1] = mvFinal[1];
    return false;
  }

#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
  minCost = xBDMVRMvOneTemplateHPelSquareSearch<1>(mvFinal, initCost, pu, mvInitial_PU, 2, MV_FRACTIONAL_BITS_INTERNAL - 1, bUseMR, useHadmard);
#else
  minCost = xBDMVRMvOneTemplateHPelSquareSearch<1>(mvFinal, initCost, pu, mvInitial_PU, 2, MV_FRACTIONAL_BITS_INTERNAL - 1, bUseMR, false);
#endif
#if JVET_AJ0237_INTERNAL_12BIT
  subPURefine[0] = minCost >= lumaArea * m_dmvrCostLambda;
#else
  subPURefine[0] = minCost >= lumaArea;
#endif
  finalMvDir[0] = mvFinal[0];

  mvFinal[0] = mvInitial_PU[0];
  mvFinal[1] = mvInitial_PU[1];
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
  minCost = xBDMVRMvOneTemplateHPelSquareSearch<2>(mvFinal, initCost, pu, mvInitial_PU, 2, MV_FRACTIONAL_BITS_INTERNAL - 1, bUseMR, useHadmard);
#else
  minCost = xBDMVRMvOneTemplateHPelSquareSearch<2>(mvFinal, initCost, pu, mvInitial_PU, 2, MV_FRACTIONAL_BITS_INTERNAL - 1, bUseMR, false);
#endif
#if JVET_AJ0237_INTERNAL_12BIT
  subPURefine[1] = minCost >= lumaArea * m_dmvrCostLambda;
#else
  subPURefine[1] = minCost >= lumaArea;
#endif
  finalMvDir[1] = mvFinal[1];

  return true;
}

#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
void InterPrediction::processBDMVRSubPU(PredictionUnit& pu, bool subPURefine, int mergeIdx)
#else
void InterPrediction::processBDMVRSubPU(PredictionUnit& pu, bool subPURefine)
#endif
{
  if (!subPURefine)
  {
    // span motion to subPU
    const int dy = std::min<int>(pu.lumaSize().height, DMVR_SUBCU_HEIGHT);
    const int dx = std::min<int>(pu.lumaSize().width, DMVR_SUBCU_WIDTH);
    Position puPos = pu.lumaPos();

    int subPuIdx = 0;
    const int dmvrSubPuStrideIncr = DMVR_SUBPU_STRIDE - std::max(1, (int)(pu.lumaSize().width >> DMVR_SUBCU_WIDTH_LOG2));
    for (int y = puPos.y, yStart = 0; y < (puPos.y + pu.lumaSize().height); y = y + dy, yStart = yStart + dy)
    {
      for (int x = puPos.x, xStart = 0; x < (puPos.x + pu.lumaSize().width); x = x + dx, xStart = xStart + dx)
      {
        m_bdmvrSubPuMvBuf[REF_PIC_LIST_0][subPuIdx] = pu.mv[0];
        m_bdmvrSubPuMvBuf[REF_PIC_LIST_1][subPuIdx] = pu.mv[1];
        subPuIdx++;
      }
      subPuIdx += dmvrSubPuStrideIncr;
    }
    return;
  }

  const int dy = std::min<int>(pu.lumaSize().height, DMVR_SUBCU_HEIGHT);
  const int dx = std::min<int>(pu.lumaSize().width, DMVR_SUBCU_WIDTH);
  Position puPos = pu.lumaPos();
  PredictionUnit subPu = pu;

  int subPuIdx = 0;
  const int dmvrSubPuStrideIncr = DMVR_SUBPU_STRIDE - std::max(1, (int)(pu.lumaSize().width >> DMVR_SUBCU_WIDTH_LOG2));
  Distortion minCost = std::numeric_limits<Distortion>::max();
  const Mv   mvInitial[2] = { pu.mv[0], pu.mv[1] };
  Mv         mvFinal[2] = { pu.mv[0], pu.mv[1] };
  Mv         mvOffset;

#if JVET_AJ0237_INTERNAL_12BIT
  const Distortion earlyTerminateTh = dx * dy * m_dmvrCostLambda;
#else
  const Distortion earlyTerminateTh = dx * dy;
#endif
  const int adaptiveSearchRangeHor = (dx >> 1) < BDMVR_INTME_RANGE ? (dx >> 1) : BDMVR_INTME_RANGE;
  const int adaptiveSearchRangeVer = (dy >> 1) < BDMVR_INTME_RANGE ? (dy >> 1) : BDMVR_INTME_RANGE;
  const bool adaptRange = (adaptiveSearchRangeHor != BDMVR_INTME_RANGE || adaptiveSearchRangeVer != BDMVR_INTME_RANGE);
  const int maxSearchRound = std::min(pu.bmMergeFlag ? BM_MRG_SUB_PU_INT_MAX_SRCH_ROUND : BDMVR_INTME_MAX_NUM_SEARCH_ITERATION, 5);

  // prepare cDistParam for cost calculation
  DistParam cDistParam;
  cDistParam.applyWeight = false;
#if MULTI_PASS_DMVR_EXTENSION
  const bool useMR = (pu.cu->bcwIdx != BCW_DEFAULT) ? true : false;
  cDistParam.useMR = useMR;
#else
  cDistParam.useMR = false;
#endif

  Pel* pelBuffer[2] = { nullptr, nullptr };
  pelBuffer[0] = m_filteredBlock[3][REF_PIC_LIST_0][0] + BDMVR_CENTER_POSITION;
  pelBuffer[1] = m_filteredBlock[3][REF_PIC_LIST_1][0] + BDMVR_CENTER_POSITION;

  PelUnitBuf predBuf[2] = { PelUnitBuf(pu.chromaFormat, PelBuf(pelBuffer[REF_PIC_LIST_0], BDMVR_BUF_STRIDE, dx, dy)),
    PelUnitBuf(pu.chromaFormat, PelBuf(pelBuffer[REF_PIC_LIST_1], BDMVR_BUF_STRIDE, dx, dy)) };

#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
  bool useHadamard = true;
  if (mergeIdx != -1
    && pu.cu->cs->sps->getUseAltCost()
    )
  {
    mergeIdx = mergeIdx % BM_MRG_MAX_NUM_CANDS;
    if (mergeIdx % 2 == 0)
    {
      useHadamard = true;
    }
    else
    {
      useHadamard = false;
    }
  }
#else
  bool useHadamard = true;          // STAD cost function
#endif
  m_pcRdCost->setDistParam(cDistParam, predBuf[0].Y(), predBuf[1].Y(), pu.cu->slice->clpRng(COMPONENT_Y).bd, COMPONENT_Y, useHadamard);

  // prepare buffer for pre-interpolaction 
  const Picture& refPic0 = *pu.cu->slice->getRefPic(REF_PIC_LIST_0, pu.refIdx[REF_PIC_LIST_0])->unscaledPic;
  const Picture& refPic1 = *pu.cu->slice->getRefPic(REF_PIC_LIST_1, pu.refIdx[REF_PIC_LIST_1])->unscaledPic;

  int iWidthExt = dx + (BDMVR_INTME_RANGE << 1);
  int iHeightExt = dy + (BDMVR_INTME_RANGE << 1);
  int iWidthOffset = BDMVR_SIMD_IF_FACTOR - (iWidthExt & (BDMVR_SIMD_IF_FACTOR - 1));
  iWidthOffset &= (BDMVR_SIMD_IF_FACTOR - 1);
  iWidthExt += iWidthOffset; // This ensures that iWidthExt is a factor-of-n number, assuming BDMVR_SIMD_IF_FACTOR is equal to n

  PelUnitBuf predBufExt[2] = { (PelUnitBuf(pu.chromaFormat, PelBuf(m_filteredBlock[3][REF_PIC_LIST_0][0], BDMVR_BUF_STRIDE, iWidthExt, iHeightExt))),
    (PelUnitBuf(pu.chromaFormat, PelBuf(m_filteredBlock[3][REF_PIC_LIST_1][0], BDMVR_BUF_STRIDE, iWidthExt, iHeightExt))) };

  Mv mvTopLeft[2] = { mvInitial[0] - Mv((BDMVR_INTME_RANGE << MV_FRACTIONAL_BITS_INTERNAL), (BDMVR_INTME_RANGE << MV_FRACTIONAL_BITS_INTERNAL)),
    mvInitial[1] - Mv((BDMVR_INTME_RANGE << MV_FRACTIONAL_BITS_INTERNAL), (BDMVR_INTME_RANGE << MV_FRACTIONAL_BITS_INTERNAL)) };
  for (int y = puPos.y, yStart = 0; y < (puPos.y + pu.lumaSize().height); y = y + dy, yStart = yStart + dy)
  {
    for (int x = puPos.x, xStart = 0; x < (puPos.x + pu.lumaSize().width); x = x + dx, xStart = xStart + dx)
    {
      subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(x, y, dx, dy)));

      minCost = std::numeric_limits<Distortion>::max();

      // Pre-interpolation
      if (refPic0.isRefScaled(pu.cs->sps, pu.cs->pps))
      {
        const ScalingRatio scalingRatio = pu.cu->slice->getScalingRatio(REF_PIC_LIST_0, pu.refIdx[REF_PIC_LIST_0]);
        bool  wrapRef = false;
        if (refPic0.isWrapAroundEnabled(pu.cs->sps, pu.cs->pps))
        {
          Mv rcMv = mvTopLeft[0];
          wrapRef = wrapClipMv(rcMv, pu.lumaPos(), pu.lumaSize(), pu.cs->sps, pu.cs->pps);
        }
        xPredInterBlkRPR(scalingRatio, *(pu.cs->sps), *(pu.cs->pps), CompArea(COMPONENT_Y, pu.cu->chromaFormat, subPu.lumaPos(), Size(iWidthExt, iHeightExt)),
            &refPic0, mvTopLeft[0], predBufExt[0].bufs[COMPONENT_Y].buf, predBufExt[0].bufs[COMPONENT_Y].stride,
            true/*bi*/, wrapRef, pu.cu->slice->clpRng(COMPONENT_Y), InterpolationFilter::Filter::DMVR, false);
      }
      else
      xBDMVRFillBlkPredPelBuffer(subPu, refPic0, mvTopLeft[0], predBufExt[0], pu.cs->slice->clpRng(COMPONENT_Y));
      if (refPic1.isRefScaled(pu.cs->sps, pu.cs->pps))
      {
        const ScalingRatio scalingRatio = pu.cu->slice->getScalingRatio(REF_PIC_LIST_1, pu.refIdx[REF_PIC_LIST_1]);
        bool  wrapRef = false;
        if (refPic1.isWrapAroundEnabled(pu.cs->sps, pu.cs->pps))
        {
          Mv rcMv = mvTopLeft[1];
          wrapRef = wrapClipMv(rcMv, pu.lumaPos(), pu.lumaSize(), pu.cs->sps, pu.cs->pps);
        }
        xPredInterBlkRPR(scalingRatio, *(pu.cs->sps), *(pu.cs->pps), CompArea(COMPONENT_Y, pu.cu->chromaFormat, subPu.lumaPos(), Size(iWidthExt, iHeightExt)),
            &refPic1, mvTopLeft[1], predBufExt[1].bufs[COMPONENT_Y].buf, predBufExt[1].bufs[COMPONENT_Y].stride,
            true/*bi*/, wrapRef, pu.cu->slice->clpRng(COMPONENT_Y), InterpolationFilter::Filter::DMVR, false);
      }
      else
      xBDMVRFillBlkPredPelBuffer(subPu, refPic1, mvTopLeft[1], predBufExt[1], pu.cs->slice->clpRng(COMPONENT_Y));

      if (adaptRange)
      {
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
        if (useHadamard)
        {
#endif
        minCost = xBDMVRMvIntPelFullSearch<true, true>(mvOffset, minCost, mvInitial,
          maxSearchRound,
          adaptiveSearchRangeHor, adaptiveSearchRangeVer,
#if JVET_X0056_DMVD_EARLY_TERMINATION
          true,
#elif ADAPT_DMVR
          pu.bmMergeFlag,
#else
          false,
#endif
          earlyTerminateTh, cDistParam,
          pelBuffer, BDMVR_BUF_STRIDE);
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
        }
        else
        {
          minCost = xBDMVRMvIntPelFullSearch<true, false>(mvOffset, minCost, mvInitial,
            maxSearchRound,
            adaptiveSearchRangeHor, adaptiveSearchRangeVer,
#if JVET_X0056_DMVD_EARLY_TERMINATION
            true,
#elif ADAPT_DMVR
            pu.bmMergeFlag,
#else
            false,
#endif
            earlyTerminateTh, cDistParam,
            pelBuffer, BDMVR_BUF_STRIDE);
        }
#endif
      }
      else
      {
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
        if (useHadamard)
        {
#endif
        minCost = xBDMVRMvIntPelFullSearch<false, true>(mvOffset, minCost, mvInitial,
          maxSearchRound,
          adaptiveSearchRangeHor, adaptiveSearchRangeVer,
#if JVET_X0056_DMVD_EARLY_TERMINATION
          true,
#elif ADAPT_DMVR
          pu.bmMergeFlag,
#else
          false,
#endif
          earlyTerminateTh, cDistParam,
          pelBuffer, BDMVR_BUF_STRIDE);
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
        }
        else
        {
          minCost = xBDMVRMvIntPelFullSearch<false, false>(mvOffset, minCost, mvInitial,
            maxSearchRound,
            adaptiveSearchRangeHor, adaptiveSearchRangeVer,
#if JVET_X0056_DMVD_EARLY_TERMINATION
            true,
#elif ADAPT_DMVR
            pu.bmMergeFlag,
#else
            false,
#endif
            earlyTerminateTh, cDistParam,
            pelBuffer, BDMVR_BUF_STRIDE);
        }
#endif
      }
      if (minCost >= earlyTerminateTh)
      {
        int bestOffsetIdx = (mvOffset.getVer() + BDMVR_INTME_RANGE) * BDMVR_INTME_STRIDE + (mvOffset.getHor() + BDMVR_INTME_RANGE);
        mvOffset <<= MV_FRACTIONAL_BITS_INTERNAL;

        mvFinal[0] = mvInitial[0] + mvOffset;
        mvFinal[1] = mvInitial[1] - mvOffset;

        minCost = m_SADsEnlargeArray_bilMrg[bestOffsetIdx];
        Distortion tmpCost = getDecoderSideDerivedMvCost(mvInitial[0], mvFinal[0], BDMVR_INTME_RANGE + 1, DECODER_SIDE_MV_WEIGHT);
        if (minCost >= tmpCost)
        {
          minCost += tmpCost;
          minCost = xBDMVRMvSquareSearch<true>(mvFinal, minCost/*std::numeric_limits<Distortion>::max()*/, subPu, mvInitial, 2, MV_FRACTIONAL_BITS_INTERNAL - 1,
#if MULTI_PASS_DMVR_EXTENSION
            useMR,
#else
            false,
#endif
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
            useHadamard);
#else
            true);
#endif
        }
      }
      else
      {
        mvOffset <<= MV_FRACTIONAL_BITS_INTERNAL;

        mvFinal[0] = mvInitial[0] + mvOffset;
        mvFinal[1] = mvInitial[1] - mvOffset;
      }

      m_bdmvrSubPuMvBuf[REF_PIC_LIST_0][subPuIdx] = mvFinal[0];
      m_bdmvrSubPuMvBuf[REF_PIC_LIST_1][subPuIdx] = mvFinal[1];
      subPuIdx++;
    }
    subPuIdx += dmvrSubPuStrideIncr;
  }
}

#endif

Distortion InterPrediction::getDecoderSideDerivedMvCost(const Mv& mvStart, const Mv& mvCur, int searchRangeInFullPel, int weight)
{
  int searchRange = searchRangeInFullPel << MV_FRACTIONAL_BITS_INTERNAL;
  Mv mvDist = mvStart - mvCur;
  Distortion cost = std::numeric_limits<Distortion>::max();
  if (mvDist.getAbsHor() <= searchRange && mvDist.getAbsVer() <= searchRange)
  {
    cost = (mvDist.getAbsHor() + mvDist.getAbsVer()) * weight;
    cost >>= MV_FRACTIONAL_BITS_DIFF;
  }

  return cost;
}

void InterPrediction::xBDMVRUpdateSquareSearchCostLog(Distortion* costLog, int bestDirect)
{
  CHECK(bestDirect < 0 || bestDirect > 7, "Error: Unknown bestDirect");

  int prevCenter = (bestDirect + 4) & 0x7;
  costLog[prevCenter] = costLog[8];
  costLog[8] = costLog[bestDirect];

  if (prevCenter & 0x1)
  {
    costLog[(prevCenter - 1 + 8) & 0x7] = costLog[(prevCenter - 2 + 8) & 0x7];
    costLog[(prevCenter + 1 + 8) & 0x7] = costLog[(prevCenter + 2 + 8) & 0x7];
    costLog[(prevCenter - 2 + 8) & 0x7] = costLog[(prevCenter - 3 + 8) & 0x7];
    costLog[(prevCenter + 2 + 8) & 0x7] = costLog[(prevCenter + 3 + 8) & 0x7];
    for (int offset = 3; offset < 6; ++offset)
    {
      costLog[(prevCenter + offset + 8) & 0x7] = std::numeric_limits<Distortion>::max();
    }
  }
  else
  {
    costLog[(prevCenter - 1 + 8) & 0x7] = costLog[(prevCenter - 3 + 8) & 0x7];
    costLog[(prevCenter + 1 + 8) & 0x7] = costLog[(prevCenter + 3 + 8) & 0x7];
    for (int offset = 2; offset < 7; ++offset)
    {
      costLog[(prevCenter + offset + 8) & 0x7] = std::numeric_limits<Distortion>::max();
    }
  }
}

bool InterPrediction::processBDMVR(PredictionUnit& pu
#if ADAPT_DMVR_FAST_TERMINATE
                                 , bool saveDMVRmv, MvField* DMVRmvBufL0, MvField* DMVRmvBufL1
#endif
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
                                 , int mergeIdx
#endif
)
{
  if (!pu.cs->sps->getUseDMVR() || pu.cs->picHeader->getDmvrDisabledFlag() || !pu.cs->slice->isInterB())
  {
    return false;
  }
  CHECK(!pu.mergeFlag, "Merge mode must be used here");
  CHECK(pu.refIdx[0] < 0 || pu.refIdx[1] < 0, "Bilateral DMVR is performed for bi-prediction");
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
  bool useHadmard = false;
  if (mergeIdx != -1
    && pu.cu->cs->sps->getUseAltCost()
    )
  {
    mergeIdx = mergeIdx % BM_MRG_MAX_NUM_CANDS;
    if (mergeIdx % 2 == 0)
    {
      useHadmard = false;
    }
    else
    {
      useHadmard = true;
    }
  }
#endif

#if JVET_AL0081_BDOF_LDB_MV_REFINE
  bool bypassDMVRrefine = PU::isBiPredFromSameDirUnEqDistPoc(pu);
  bool subPURefine = true;
  Mv puOrgMv[2] = { pu.mv[0], pu.mv[1] };
  int scale0 = 256;
  int scale1 = 256;

  if (bypassDMVRrefine)
  {
    CHECK(pu.bmDir == 1 || pu.bmDir == 2, "this is impossible to have bypassDMVRrefine with pu.bmDir = 1 or pu.bmDir = 2");
    subPURefine = false;
  }
  else
  {
#endif
#if MULTI_PASS_DMVR_EXTENSION
    const int poc0 = pu.cu->slice->getRefPOC(REF_PIC_LIST_0, pu.refIdx[0]);
    const int poc1 = pu.cu->slice->getRefPOC(REF_PIC_LIST_1, pu.refIdx[1]);
    const int poc = pu.cu->slice->getPOC();
#if !JVET_AL0081_BDOF_LDB_MV_REFINE
    int scale0 = 256;
    int scale1 = 256;
#endif
    //if (pu.bmDir == 0)
  if(true)
    {
      if (abs(poc1 - poc) > abs(poc0 - poc))
      {
        scale0 = (abs(poc0 - poc) << 8 ) / abs(poc1 - poc);
      }
      else if (abs(poc1 - poc) < abs(poc0 - poc))
      {
        scale1 = (abs(poc1 - poc) << 8 ) / abs(poc0 - poc);
      }
    }
#endif

  const int lumaArea = pu.lumaSize().area();
#if !JVET_AL0081_BDOF_LDB_MV_REFINE
  bool subPURefine = true;
  Mv puOrgMv[2] = { pu.mv[0], pu.mv[1] };
#endif
  {
    Distortion minCost = std::numeric_limits<Distortion>::max();
    bool       bUseMR = lumaArea > 64;
#if MULTI_PASS_DMVR_EXTENSION
    bUseMR |= (pu.cu->bcwIdx != BCW_DEFAULT);
#endif
    Mv         mvFinal_PU[2] = { pu.mv[0], pu.mv[1] };
    Mv         mvInitial_PU[2] = { pu.mv[0], pu.mv[1] };

#if ADAPT_DMVR
    if (pu.bmDir == 1)
    {
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
      minCost = xBDMVRGetMatchingError(pu, mvInitial_PU, bUseMR, useHadmard);
#else
      minCost = xBDMVRGetMatchingError(pu, mvInitial_PU, bUseMR, false);
#endif
#if JVET_AJ0237_INTERNAL_12BIT
      if (minCost >= (lumaArea * m_dmvrCostLambda))
#else
      if (minCost >= lumaArea)
#endif
      {
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
        minCost = xBDMVRMvOneTemplateHPelSquareSearch<1>(mvFinal_PU, minCost, pu, mvInitial_PU, 2, MV_FRACTIONAL_BITS_INTERNAL - 1, bUseMR, useHadmard);
#else
        minCost = xBDMVRMvOneTemplateHPelSquareSearch<1>(mvFinal_PU, minCost, pu, mvInitial_PU, 2, MV_FRACTIONAL_BITS_INTERNAL - 1, bUseMR, false);
#endif
      }
    }
    else if (pu.bmDir == 2)
    {
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
      minCost = xBDMVRGetMatchingError(pu, mvInitial_PU, bUseMR, useHadmard);
#else
      minCost = xBDMVRGetMatchingError(pu, mvInitial_PU, bUseMR, false);
#endif
#if JVET_AJ0237_INTERNAL_12BIT
      if (minCost >= (lumaArea * m_dmvrCostLambda))
#else
      if (minCost >= lumaArea)
#endif
      {
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
        minCost = xBDMVRMvOneTemplateHPelSquareSearch<2>(mvFinal_PU, minCost, pu, mvInitial_PU, 2, MV_FRACTIONAL_BITS_INTERNAL - 1, bUseMR, useHadmard);
#else
        minCost = xBDMVRMvOneTemplateHPelSquareSearch<2>(mvFinal_PU, minCost, pu, mvInitial_PU, 2, MV_FRACTIONAL_BITS_INTERNAL - 1, bUseMR, false); 
#endif
      }
    }
    else
    {
#endif
#if INTER_LIC
      if (pu.cu->licFlag == true && pu.cu->slice->getUseLIC() == true)
      {
        m_numTemplate[COMPONENT_Y][0] = 0;
        m_numTemplate[COMPONENT_Y][1] = 0;
        m_fillLicTpl[COMPONENT_Y] = false;
        m_scale[0][COMPONENT_Y] = 1;
        m_scale[1][COMPONENT_Y] = 1;
        m_shift[0][COMPONENT_Y] = 0;
        m_shift[1][COMPONENT_Y] = 0;
        m_offset[0][COMPONENT_Y] = 0;
        m_offset[1][COMPONENT_Y] = 0;

        Mv mv0Clip = pu.mv[0], mv1Clip = pu.mv[1];
        clipMv(mv0Clip, pu.lumaPos(), pu.lumaSize(), *pu.cs->sps, *pu.cs->pps);
        clipMv(mv1Clip, pu.lumaPos(), pu.lumaSize(), *pu.cs->sps, *pu.cs->pps);
        xGetSublkTemplateAndRef(*pu.cu, COMPONENT_Y, *pu.cu->slice->getRefPic(REF_PIC_LIST_0, pu.refIdx[0])->unscaledPic, mv0Clip, pu.blocks[COMPONENT_Y].width, pu.blocks[COMPONENT_Y].height, 0, 0, m_numTemplate[COMPONENT_Y],
          m_pcLICRefLeftTemplate[0][COMPONENT_Y], m_pcLICRefAboveTemplate[0][COMPONENT_Y],
          m_pcLICRecLeftTemplate[COMPONENT_Y], m_pcLICRecAboveTemplate[COMPONENT_Y], true, true
          , &(pu.cu->slice->getScalingRatio(REF_PIC_LIST_0, pu.refIdx[0]))
        );
        xGetSublkTemplateAndRef(*pu.cu, COMPONENT_Y, *pu.cu->slice->getRefPic(REF_PIC_LIST_1, pu.refIdx[1])->unscaledPic, mv1Clip, pu.blocks[COMPONENT_Y].width, pu.blocks[COMPONENT_Y].height, 0, 0, m_numTemplate[COMPONENT_Y],
          m_pcLICRefLeftTemplate[1][COMPONENT_Y], m_pcLICRefAboveTemplate[1][COMPONENT_Y],
          m_pcLICRecLeftTemplate[COMPONENT_Y], m_pcLICRecAboveTemplate[COMPONENT_Y], false, true
          , &(pu.cu->slice->getScalingRatio(REF_PIC_LIST_1, pu.refIdx[1]))
        );
        if (m_numTemplate[COMPONENT_Y][0] + m_numTemplate[COMPONENT_Y][1] > 0)
        {
          for (uint32_t licIdx = 0; licIdx < NUM_LIC_ITERATION; licIdx++)
          {
            int licRefList = (licIdx % 2);
            xLicRemHighFreq(*pu.cu, COMPONENT_Y, licIdx);
            xGetLICParamGeneral(*pu.cu, COMPONENT_Y, m_numTemplate[COMPONENT_Y],
              m_pcLICRefLeftTemplate[licRefList][COMPONENT_Y], m_pcLICRefAboveTemplate[licRefList][COMPONENT_Y],
              m_curLICRecLeftTemplate[COMPONENT_Y], m_curLICRecAboveTemplate[COMPONENT_Y],
              m_shift[licRefList][COMPONENT_Y], m_scale[licRefList][COMPONENT_Y], m_offset[licRefList][COMPONENT_Y]);
            const ClpRng& clpRng = pu.cu->slice->clpRng(COMPONENT_Y);
            if (licIdx < (NUM_LIC_ITERATION - 1))
            {
              if (m_numTemplate[COMPONENT_Y][0])
              {
                int cWidth = pu.blocks[COMPONENT_Y].width;
                PelBuf aboveTemplate(m_pcLICRefAboveTemplate[licRefList][COMPONENT_Y], Size(cWidth, 1));
                PelBuf curAboveTemplate(m_curLICRefAboveTemplate[licRefList][COMPONENT_Y], Size(cWidth, 1));
                curAboveTemplate.copyFrom(aboveTemplate);
                curAboveTemplate.linearTransform(m_scale[licRefList][COMPONENT_Y], m_shift[licRefList][COMPONENT_Y], m_offset[licRefList][COMPONENT_Y], true, clpRng);
              }
              if (m_numTemplate[COMPONENT_Y][1])
              {
                int cHeight = pu.blocks[COMPONENT_Y].height;
                PelBuf leftTemplate(m_pcLICRefLeftTemplate[licRefList][COMPONENT_Y], Size(cHeight, 1));
                PelBuf curLeftTemplate(m_curLICRefLeftTemplate[licRefList][COMPONENT_Y], Size(cHeight, 1));
                curLeftTemplate.copyFrom(leftTemplate);
                curLeftTemplate.linearTransform(m_scale[licRefList][COMPONENT_Y], m_shift[licRefList][COMPONENT_Y], m_offset[licRefList][COMPONENT_Y], true, clpRng);
              }
            }
          }
        }
      }
#endif
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
      minCost = xBDMVRMvSquareSearch<false>(mvFinal_PU, minCost, pu, mvInitial_PU, BDMVR_INTME_MAX_NUM_SEARCH_ITERATION, MV_FRACTIONAL_BITS_INTERNAL, bUseMR, useHadmard);
#else
      minCost = xBDMVRMvSquareSearch<false>(mvFinal_PU, minCost, pu, mvInitial_PU, BDMVR_INTME_MAX_NUM_SEARCH_ITERATION, MV_FRACTIONAL_BITS_INTERNAL, bUseMR, false);
#endif
      if (minCost > 0)
      {
#if INTER_LIC
        if (pu.cu->licFlag == true && pu.cu->slice->getUseLIC() == true)
        {
          pu.mv[0] = mvFinal_PU[0];
          pu.mv[1] = mvFinal_PU[1];

          m_numTemplate[COMPONENT_Y][0] = 0;
          m_numTemplate[COMPONENT_Y][1] = 0;
          m_fillLicTpl[COMPONENT_Y] = false;
          m_scale[0][COMPONENT_Y] = 1;
          m_scale[1][COMPONENT_Y] = 1;
          m_shift[0][COMPONENT_Y] = 0;
          m_shift[1][COMPONENT_Y] = 0;
          m_offset[0][COMPONENT_Y] = 0;
          m_offset[1][COMPONENT_Y] = 0;
          Mv mv0Clip = pu.mv[0], mv1Clip = pu.mv[1];
          clipMv(mv0Clip, pu.lumaPos(), pu.lumaSize(), *pu.cs->sps, *pu.cs->pps);
          clipMv(mv1Clip, pu.lumaPos(), pu.lumaSize(), *pu.cs->sps, *pu.cs->pps);
          xGetSublkTemplateAndRef(*pu.cu, COMPONENT_Y, *pu.cu->slice->getRefPic(REF_PIC_LIST_0, pu.refIdx[0])->unscaledPic, mv0Clip, pu.blocks[COMPONENT_Y].width, pu.blocks[COMPONENT_Y].height, 0, 0, m_numTemplate[COMPONENT_Y],
            m_pcLICRefLeftTemplate[0][COMPONENT_Y], m_pcLICRefAboveTemplate[0][COMPONENT_Y],
            m_pcLICRecLeftTemplate[COMPONENT_Y], m_pcLICRecAboveTemplate[COMPONENT_Y], true, true
            , &(pu.cu->slice->getScalingRatio(REF_PIC_LIST_0, pu.refIdx[0]))
          );
          xGetSublkTemplateAndRef(*pu.cu, COMPONENT_Y, *pu.cu->slice->getRefPic(REF_PIC_LIST_1, pu.refIdx[1])->unscaledPic, mv1Clip, pu.blocks[COMPONENT_Y].width, pu.blocks[COMPONENT_Y].height, 0, 0, m_numTemplate[COMPONENT_Y],
            m_pcLICRefLeftTemplate[1][COMPONENT_Y], m_pcLICRefAboveTemplate[1][COMPONENT_Y],
            m_pcLICRecLeftTemplate[COMPONENT_Y], m_pcLICRecAboveTemplate[COMPONENT_Y], false, true
            , &(pu.cu->slice->getScalingRatio(REF_PIC_LIST_1, pu.refIdx[1]))
          );
          if (m_numTemplate[COMPONENT_Y][0] + m_numTemplate[COMPONENT_Y][1] > 0)
          {
            for (uint32_t licIdx = 0; licIdx < NUM_LIC_ITERATION; licIdx++)
            {
              int licRefList = (licIdx % 2);
              xLicRemHighFreq(*pu.cu, COMPONENT_Y, licIdx);
              xGetLICParamGeneral(*pu.cu, COMPONENT_Y, m_numTemplate[COMPONENT_Y],
                m_pcLICRefLeftTemplate[licRefList][COMPONENT_Y], m_pcLICRefAboveTemplate[licRefList][COMPONENT_Y],
                m_curLICRecLeftTemplate[COMPONENT_Y], m_curLICRecAboveTemplate[COMPONENT_Y],
                m_shift[licRefList][COMPONENT_Y], m_scale[licRefList][COMPONENT_Y], m_offset[licRefList][COMPONENT_Y]);
              const ClpRng& clpRng = pu.cu->slice->clpRng(COMPONENT_Y);
              if (licIdx < (NUM_LIC_ITERATION - 1))
              {
                if (m_numTemplate[COMPONENT_Y][0])
                {
                  int cWidth = pu.blocks[COMPONENT_Y].width;
                  PelBuf aboveTemplate(m_pcLICRefAboveTemplate[licRefList][COMPONENT_Y], Size(cWidth, 1));
                  PelBuf curAboveTemplate(m_curLICRefAboveTemplate[licRefList][COMPONENT_Y], Size(cWidth, 1));
                  curAboveTemplate.copyFrom(aboveTemplate);
                  curAboveTemplate.linearTransform(m_scale[licRefList][COMPONENT_Y], m_shift[licRefList][COMPONENT_Y], m_offset[licRefList][COMPONENT_Y], true, clpRng);
                }
                if (m_numTemplate[COMPONENT_Y][1])
                {
                  int cHeight = pu.blocks[COMPONENT_Y].height;
                  PelBuf leftTemplate(m_pcLICRefLeftTemplate[licRefList][COMPONENT_Y], Size(cHeight, 1));
                  PelBuf curLeftTemplate(m_curLICRefLeftTemplate[licRefList][COMPONENT_Y], Size(cHeight, 1));
                  curLeftTemplate.copyFrom(leftTemplate);
                  curLeftTemplate.linearTransform(m_scale[licRefList][COMPONENT_Y], m_shift[licRefList][COMPONENT_Y], m_offset[licRefList][COMPONENT_Y], true, clpRng);
                }
              }
            }
          }
        }
#endif
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
        minCost = xBDMVRMvSquareSearch<true>(mvFinal_PU, minCost, pu, mvInitial_PU, 2, MV_FRACTIONAL_BITS_INTERNAL - 1, bUseMR, useHadmard);
#else
        minCost = xBDMVRMvSquareSearch<true>(mvFinal_PU, minCost, pu, mvInitial_PU, 2, MV_FRACTIONAL_BITS_INTERNAL - 1, bUseMR, false);
#endif
      }
#if INTER_LIC
      m_numTemplate[COMPONENT_Y][0] = 0;
      m_numTemplate[COMPONENT_Y][1] = 0;
      m_fillLicTpl[COMPONENT_Y] = false;
      m_scale[0][COMPONENT_Y] = 1;
      m_scale[1][COMPONENT_Y] = 1;
      m_shift[0][COMPONENT_Y] = 0;
      m_shift[1][COMPONENT_Y] = 0;
      m_offset[0][COMPONENT_Y] = 0;
      m_offset[1][COMPONENT_Y] = 0;
#endif
#if ADAPT_DMVR
    }
#endif

#if JVET_AJ0237_INTERNAL_12BIT
    subPURefine = minCost >= (lumaArea * m_dmvrCostLambda);
#else
    subPURefine = minCost >= lumaArea;
#endif
#if MULTI_PASS_DMVR_EXTENSION
    pu.mv[REF_PIC_LIST_0] = (mvFinal_PU[0] - puOrgMv[0]).getScaledMv(scale0) + puOrgMv[0];
    pu.mv[REF_PIC_LIST_1] = (mvFinal_PU[1] - puOrgMv[1]).getScaledMv(scale1) + puOrgMv[1];
#else
    pu.mv[REF_PIC_LIST_0] = mvFinal_PU[0];
    pu.mv[REF_PIC_LIST_1] = mvFinal_PU[1];
#endif
#if ADAPT_DMVR_FAST_TERMINATE
    if (saveDMVRmv)
    {
      DMVRmvBufL0->mv = pu.mv[0];
      DMVRmvBufL0->refIdx = pu.refIdx[0];
      DMVRmvBufL1->mv = pu.mv[1];
      DMVRmvBufL1->refIdx = pu.refIdx[1];
    }
#endif
  }
#if JVET_AL0081_BDOF_LDB_MV_REFINE
  }
#endif
#if INTER_LIC
  if (pu.cu->licFlag == true)
  {
    subPURefine = false;
  }
#endif
  if (!subPURefine)
  {
    // span motion to subPU
    const int dy = std::min<int>(pu.lumaSize().height, DMVR_SUBCU_HEIGHT);
    const int dx = std::min<int>(pu.lumaSize().width, DMVR_SUBCU_WIDTH);
    Position puPos = pu.lumaPos();

    int subPuIdx = 0;
    const int dmvrSubPuStrideIncr = DMVR_SUBPU_STRIDE - std::max(1, (int)(pu.lumaSize().width >> DMVR_SUBCU_WIDTH_LOG2));
    for (int y = puPos.y, yStart = 0; y < (puPos.y + pu.lumaSize().height); y = y + dy, yStart = yStart + dy)
    {
      for (int x = puPos.x, xStart = 0; x < (puPos.x + pu.lumaSize().width); x = x + dx, xStart = xStart + dx)
      {
        m_bdmvrSubPuMvBuf[REF_PIC_LIST_0][subPuIdx] = pu.mv[0];
        m_bdmvrSubPuMvBuf[REF_PIC_LIST_1][subPuIdx] = pu.mv[1];
        subPuIdx++;
      }
      subPuIdx += dmvrSubPuStrideIncr;
    }
    pu.mv[0] = puOrgMv[0];
    pu.mv[1] = puOrgMv[1];
    return true;
  }

  const int dy = std::min<int>(pu.lumaSize().height, DMVR_SUBCU_HEIGHT);
  const int dx = std::min<int>(pu.lumaSize().width, DMVR_SUBCU_WIDTH);
  Position puPos = pu.lumaPos();
  PredictionUnit subPu = pu;

  int subPuIdx = 0;
  const int dmvrSubPuStrideIncr = DMVR_SUBPU_STRIDE - std::max(1, (int)(pu.lumaSize().width >> DMVR_SUBCU_WIDTH_LOG2));
  Distortion minCost = std::numeric_limits<Distortion>::max();
  const Mv   mvInitial[2] = { pu.mv[0], pu.mv[1] };
  Mv         mvFinal[2] = { pu.mv[0], pu.mv[1] };
  Mv         mvOffset;

#if JVET_AJ0237_INTERNAL_12BIT
  const Distortion earlyTerminateTh = dx * dy * m_dmvrCostLambda;
#else
  const Distortion earlyTerminateTh = dx * dy;
#endif
  const int adaptiveSearchRangeHor = (dx >> 1) < BDMVR_INTME_RANGE ? (dx >> 1) : BDMVR_INTME_RANGE;
  const int adaptiveSearchRangeVer = (dy >> 1) < BDMVR_INTME_RANGE ? (dy >> 1) : BDMVR_INTME_RANGE;
  const bool adaptRange = (adaptiveSearchRangeHor != BDMVR_INTME_RANGE || adaptiveSearchRangeVer != BDMVR_INTME_RANGE);
#if ADAPT_DMVR
  const int maxSearchRound = std::min(pu.bmMergeFlag ? BM_MRG_SUB_PU_INT_MAX_SRCH_ROUND : BDMVR_INTME_MAX_NUM_SEARCH_ITERATION, 5);
#else
  const int maxSearchRound = std::min(BDMVR_INTME_MAX_NUM_SEARCH_ITERATION, 5);
#endif

  // prepare cDistParam for cost calculation
  DistParam cDistParam;
  cDistParam.applyWeight = false;
  cDistParam.useMR = false;
#if MULTI_PASS_DMVR_EXTENSION
  const bool useMeanRm = (pu.cu->bcwIdx != BCW_DEFAULT) ? true : false;
  cDistParam.useMR |= useMeanRm;
#endif

  Pel* pelBuffer[2] = { nullptr, nullptr };
  pelBuffer[0] = m_filteredBlock[3][REF_PIC_LIST_0][0] + BDMVR_CENTER_POSITION;
  pelBuffer[1] = m_filteredBlock[3][REF_PIC_LIST_1][0] + BDMVR_CENTER_POSITION;

  PelUnitBuf predBuf[2] = { PelUnitBuf(pu.chromaFormat, PelBuf(pelBuffer[REF_PIC_LIST_0], BDMVR_BUF_STRIDE, dx, dy)),
    PelUnitBuf(pu.chromaFormat, PelBuf(pelBuffer[REF_PIC_LIST_1], BDMVR_BUF_STRIDE, dx, dy)) };

#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
  bool useHadamard = true;
  if (mergeIdx != -1
    && pu.cu->cs->sps->getUseAltCost()
    )
  {
    mergeIdx = mergeIdx % BM_MRG_MAX_NUM_CANDS;
    if (mergeIdx % 2 == 0)
    {
      useHadamard = true;
    }
    else
    {
      useHadamard = false;
    }
  }
#else
  bool useHadamard = true;          // STAD cost function
#endif
  m_pcRdCost->setDistParam(cDistParam, predBuf[0].Y(), predBuf[1].Y(), pu.cu->slice->clpRng(COMPONENT_Y).bd, COMPONENT_Y, useHadamard);

  // prepare buffer for pre-interpolation
  const Picture& refPic0 = *pu.cu->slice->getRefPic(REF_PIC_LIST_0, pu.refIdx[REF_PIC_LIST_0])->unscaledPic;
  const Picture& refPic1 = *pu.cu->slice->getRefPic(REF_PIC_LIST_1, pu.refIdx[REF_PIC_LIST_1])->unscaledPic;

  int iWidthExt = dx + (BDMVR_INTME_RANGE << 1);
  int iHeightExt = dy + (BDMVR_INTME_RANGE << 1);
  int iWidthOffset = BDMVR_SIMD_IF_FACTOR - (iWidthExt & (BDMVR_SIMD_IF_FACTOR - 1));
  iWidthOffset &= (BDMVR_SIMD_IF_FACTOR - 1);
  iWidthExt += iWidthOffset; // This ensures that iWidthExt is a factor-of-n number, assuming BDMVR_SIMD_IF_FACTOR is equal to n

  PelUnitBuf predBufExt[2] = { (PelUnitBuf(pu.chromaFormat, PelBuf(m_filteredBlock[3][REF_PIC_LIST_0][0], BDMVR_BUF_STRIDE, iWidthExt, iHeightExt))),
    (PelUnitBuf(pu.chromaFormat, PelBuf(m_filteredBlock[3][REF_PIC_LIST_1][0], BDMVR_BUF_STRIDE, iWidthExt, iHeightExt))) };

  Mv mvTopLeft[2] = { mvInitial[0] - Mv((BDMVR_INTME_RANGE << MV_FRACTIONAL_BITS_INTERNAL), (BDMVR_INTME_RANGE << MV_FRACTIONAL_BITS_INTERNAL)),
                      mvInitial[1] - Mv((BDMVR_INTME_RANGE << MV_FRACTIONAL_BITS_INTERNAL), (BDMVR_INTME_RANGE << MV_FRACTIONAL_BITS_INTERNAL)) };

  for (int y = puPos.y, yStart = 0; y < (puPos.y + pu.lumaSize().height); y = y + dy, yStart = yStart + dy)
  {
    for (int x = puPos.x, xStart = 0; x < (puPos.x + pu.lumaSize().width); x = x + dx, xStart = xStart + dx)
    {
      subPu.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(x, y, dx, dy)));

      minCost = std::numeric_limits<Distortion>::max();

      // Pre-interpolation
      if (refPic0.isRefScaled(pu.cs->sps, pu.cs->pps))
      {
        const ScalingRatio scalingRatio = pu.cu->slice->getScalingRatio(REF_PIC_LIST_0, pu.refIdx[REF_PIC_LIST_0]);
        bool  wrapRef = false;
        if (refPic0.isWrapAroundEnabled(pu.cs->sps, pu.cs->pps))
        {
          Mv rcMv = mvTopLeft[0];
          wrapRef = wrapClipMv(rcMv, pu.lumaPos(), pu.lumaSize(), pu.cs->sps, pu.cs->pps);
        }
        xPredInterBlkRPR(scalingRatio, *(pu.cs->sps), *(pu.cs->pps), CompArea(COMPONENT_Y, pu.cu->chromaFormat, subPu.lumaPos(), Size(iWidthExt, iHeightExt)),
            &refPic0, mvTopLeft[0], predBufExt[0].bufs[COMPONENT_Y].buf, predBufExt[0].bufs[COMPONENT_Y].stride,
            true/*bi*/, wrapRef, pu.cu->slice->clpRng(COMPONENT_Y), InterpolationFilter::Filter::DMVR, false);
      }
      else
      xBDMVRFillBlkPredPelBuffer(subPu, refPic0, mvTopLeft[0], predBufExt[0], pu.cs->slice->clpRng(COMPONENT_Y));
      if (refPic1.isRefScaled(pu.cs->sps, pu.cs->pps))
      {
        const ScalingRatio scalingRatio = pu.cu->slice->getScalingRatio(REF_PIC_LIST_1, pu.refIdx[REF_PIC_LIST_1]);
        bool  wrapRef = false;
        if (refPic1.isWrapAroundEnabled(pu.cs->sps, pu.cs->pps))
        {
          Mv rcMv = mvTopLeft[1];
          wrapRef = wrapClipMv(rcMv, pu.lumaPos(), pu.lumaSize(), pu.cs->sps, pu.cs->pps);
        }
        xPredInterBlkRPR(scalingRatio, *(pu.cs->sps), *(pu.cs->pps), CompArea(COMPONENT_Y, pu.cu->chromaFormat, subPu.lumaPos(), Size(iWidthExt, iHeightExt)),
            &refPic1, mvTopLeft[1], predBufExt[1].bufs[COMPONENT_Y].buf, predBufExt[1].bufs[COMPONENT_Y].stride,
            true/*bi*/, wrapRef, pu.cu->slice->clpRng(COMPONENT_Y), InterpolationFilter::Filter::DMVR, false);
      }
      else
      xBDMVRFillBlkPredPelBuffer(subPu, refPic1, mvTopLeft[1], predBufExt[1], pu.cs->slice->clpRng(COMPONENT_Y));

      if (adaptRange)
      {
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
        if (useHadamard)
        {
#endif
        minCost = xBDMVRMvIntPelFullSearch<true, true>(mvOffset, minCost, mvInitial,
          maxSearchRound,
          adaptiveSearchRangeHor, adaptiveSearchRangeVer,
#if JVET_X0056_DMVD_EARLY_TERMINATION
          true,
#elif ADAPT_DMVR
          pu.bmMergeFlag,
#else
          false,
#endif
          earlyTerminateTh, cDistParam,
          pelBuffer, BDMVR_BUF_STRIDE);
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
        }
        else
        {
          minCost = xBDMVRMvIntPelFullSearch<true, false>(mvOffset, minCost, mvInitial,
            maxSearchRound,
            adaptiveSearchRangeHor, adaptiveSearchRangeVer,
#if ADAPT_DMVR
            pu.bmMergeFlag,
#else
            false,
#endif
            earlyTerminateTh, cDistParam,
            pelBuffer, BDMVR_BUF_STRIDE);
        }
#endif
      }
      else
      {
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
        if (useHadamard)
        {
#endif
        minCost = xBDMVRMvIntPelFullSearch<false, true>(mvOffset, minCost, mvInitial,
          maxSearchRound,
          adaptiveSearchRangeHor, adaptiveSearchRangeVer,
#if JVET_X0056_DMVD_EARLY_TERMINATION
          true,
#elif ADAPT_DMVR
          pu.bmMergeFlag,
#else
          false,
#endif
          earlyTerminateTh, cDistParam,
          pelBuffer, BDMVR_BUF_STRIDE);
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
        }
        else
        {
          minCost = xBDMVRMvIntPelFullSearch<false, false>(mvOffset, minCost, mvInitial,
            maxSearchRound,
            adaptiveSearchRangeHor, adaptiveSearchRangeVer,
#if ADAPT_DMVR
            pu.bmMergeFlag,
#else
            false,
#endif
            earlyTerminateTh, cDistParam,
            pelBuffer, BDMVR_BUF_STRIDE);
        }
#endif
      }
      if (minCost >= earlyTerminateTh)
      {
        int bestOffsetIdx = (mvOffset.getVer() + BDMVR_INTME_RANGE) * BDMVR_INTME_STRIDE + (mvOffset.getHor() + BDMVR_INTME_RANGE);
        mvOffset <<= MV_FRACTIONAL_BITS_INTERNAL;

        mvFinal[0] = mvInitial[0] + mvOffset;
        mvFinal[1] = mvInitial[1] - mvOffset;
        minCost = m_SADsEnlargeArray_bilMrg[bestOffsetIdx];

        Distortion tmpCost = getDecoderSideDerivedMvCost(mvInitial[0], mvFinal[0], BDMVR_INTME_RANGE + 1, DECODER_SIDE_MV_WEIGHT);
        if (minCost >= tmpCost)
        {
          minCost += tmpCost;
          minCost = xBDMVRMvSquareSearch<true>(mvFinal, minCost/*std::numeric_limits<Distortion>::max()*/, subPu, mvInitial, 2, MV_FRACTIONAL_BITS_INTERNAL - 1,
#if MULTI_PASS_DMVR_EXTENSION
            useMeanRm,
#else
            false,
#endif
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
            useHadamard);
#else
            true);
#endif
        }
      }
      else
      {
        mvOffset <<= MV_FRACTIONAL_BITS_INTERNAL;

        mvFinal[0] = mvInitial[0] + mvOffset;
        mvFinal[1] = mvInitial[1] - mvOffset;
      }
#if MULTI_PASS_DMVR_EXTENSION
      m_bdmvrSubPuMvBuf[REF_PIC_LIST_0][subPuIdx] = (mvFinal[0] - mvInitial[0]).getScaledMv(scale0) + mvInitial[0];
      m_bdmvrSubPuMvBuf[REF_PIC_LIST_1][subPuIdx] = (mvFinal[1] - mvInitial[1]).getScaledMv(scale1) + mvInitial[1];
#else
      m_bdmvrSubPuMvBuf[REF_PIC_LIST_0][subPuIdx] = mvFinal[0];
      m_bdmvrSubPuMvBuf[REF_PIC_LIST_1][subPuIdx] = mvFinal[1];
#endif
      subPuIdx++;
    }
    subPuIdx += dmvrSubPuStrideIncr;
  }

  pu.mv[0] = puOrgMv[0];
  pu.mv[1] = puOrgMv[1];
  return true;
}
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
bool InterPrediction::processBDMVR4AdaptiveAffine(PredictionUnit& pu, Mv(&mvAffiL0)[2][3], Mv(&mvAffiL1)[2][3], AffineModel& affTypeL0, AffineModel& affTypeL1)
{
  if (!pu.cs->sps->getUseDMVR() || pu.cs->picHeader->getDmvrDisabledFlag() || !pu.cs->slice->isInterB())
  {
    return false;
  }
  CHECK(pu.affBMMergeFlag == false, "this is not possible");
  CHECK(!pu.mergeFlag, "Merge mode must be used here");
  CHECK(pu.refIdx[0] < 0 || pu.refIdx[1] < 0, "Bilateral DMVR is performed for bi-prediction");

  Mv mvFinalPUL0[2];
  mvFinalPUL0[0].setZero();
  mvFinalPUL0[1].setZero();

  Mv mvFinalPUL1[2];
  mvFinalPUL1[0].setZero();
  mvFinalPUL1[1].setZero();

  xBmAffineInit(pu);
  xGetBilateralMatchingErrorAffine(pu, pu.mvAffi);
  for (std::vector<BMSubBlkInfo>::iterator it = m_bmSubBlkList.begin(); it != m_bmSubBlkList.end(); ++it)
  {
    it->m_bmCost = std::numeric_limits<uint32_t>::max();
  }

  Distortion minCostL0 = std::numeric_limits<Distortion>::max();
  Distortion minCostL1 = std::numeric_limits<Distortion>::max();
  bmAdaptiveAffineIntSearch(pu, mvFinalPUL0, minCostL0, mvFinalPUL1, minCostL1);
#if JVET_AJ0237_INTERNAL_12BIT
  const int lumaArea = pu.lumaSize().area() * m_dmvrCostLambda;
#else
  const int lumaArea = pu.lumaSize().area();
#endif

  //  sub-pel search for L0
  if (minCostL0 > lumaArea)
  {
    if (pu.affBMDir == 0 || pu.affBMDir == 1)
    {
      Distortion localCostArray[9] = { std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(),
        std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(),
        std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(), minCostL0 };

      bmAdaptiveAffineHPelSearch(pu, mvFinalPUL0, minCostL0, localCostArray, REF_PIC_LIST_0);
      // Model-based fractional MVD optimization
      if (localCostArray[8] > 0 && localCostArray[8] == minCostL0)
      {
        uint64_t sadbuffer[5];
        sadbuffer[0] = (uint64_t)localCostArray[8]; // center
        sadbuffer[1] = (uint64_t)localCostArray[7]; // left
        sadbuffer[2] = (uint64_t)localCostArray[5]; // above
        sadbuffer[3] = (uint64_t)localCostArray[3]; // right
        sadbuffer[4] = (uint64_t)localCostArray[1]; // bottom

        int32_t tempDeltaMv[2] = { 0, 0 };
        xSubPelErrorSrfc(sadbuffer, tempDeltaMv);
        if (tempDeltaMv[0] != 0 || tempDeltaMv[1] != 0)
        {
          mvFinalPUL0[REF_PIC_LIST_0] += Mv(tempDeltaMv[0], tempDeltaMv[1]);
        }
      }
    }
  }

  //  sub-pel search for L1
  if (minCostL1 > lumaArea)
  {
    if (pu.affBMDir == 0 || pu.affBMDir == 2)
    {
      Distortion localCostArray[9] = { std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(),
        std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(),
        std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(), minCostL1 };

      bmAdaptiveAffineHPelSearch(pu, mvFinalPUL1, minCostL1, localCostArray, REF_PIC_LIST_1);
      // Model-based fractional MVD optimization
      if (localCostArray[8] > 0 && localCostArray[8] == minCostL1)
      {
        uint64_t sadbuffer[5];
        sadbuffer[0] = (uint64_t)localCostArray[8]; // center
        sadbuffer[1] = (uint64_t)localCostArray[7]; // left
        sadbuffer[2] = (uint64_t)localCostArray[5]; // above
        sadbuffer[3] = (uint64_t)localCostArray[3]; // right
        sadbuffer[4] = (uint64_t)localCostArray[1]; // bottom

        int32_t tempDeltaMv[2] = { 0, 0 };
        xSubPelErrorSrfc(sadbuffer, tempDeltaMv);
        if (tempDeltaMv[0] != 0 || tempDeltaMv[1] != 0)
        {
          mvFinalPUL1[REF_PIC_LIST_1] += Mv(tempDeltaMv[0], tempDeltaMv[1]);
        }
      }
    }
  }


  bool needRecalBMCostL0 = true;
  bool needRecalBMCostL1 = true;

  affTypeL0 = AffineModel(pu.cu->affineType);
  affTypeL1 = AffineModel(pu.cu->affineType);

  if (pu.affBMDir == 0)
  {
    Mv cMv[2][3];
    AffineModel oriAffType = AffineModel(pu.cu->affineType);
    cMv[0][0] = pu.mvAffi[0][0];
    cMv[0][1] = pu.mvAffi[0][1];
    cMv[0][2] = pu.mvAffi[0][2];
    cMv[1][0] = pu.mvAffi[1][0];
    cMv[1][1] = pu.mvAffi[1][1];
    cMv[1][2] = pu.mvAffi[1][2];

    std::vector<BMSubBlkInfo> subBlkMvBackup;
    subBlkMvBackup = m_bmSubBlkList;

    // process affine regression and CPMV search and refinenement only if L0 distortion is significant
    if (minCostL0 > lumaArea)
    {
      pu.mvAffi[0][0] += mvFinalPUL0[0];
      pu.mvAffi[0][1] += mvFinalPUL0[0];
      pu.mvAffi[0][2] += mvFinalPUL0[0];
      CHECK(mvFinalPUL0[1] != Mv(), "this is not possible");
      pu.mvAffi[1][0] += mvFinalPUL0[1];
      pu.mvAffi[1][1] += mvFinalPUL0[1];
      pu.mvAffi[1][2] += mvFinalPUL0[1];

      if (m_bmSubBlkList.size() > 2)
      {
        if (needRecalBMCostL0)
        {
          minCostL0 = xGetBilateralMatchingErrorAffine(pu, pu.mvAffi, true);
          needRecalBMCostL0 = false;
        }
        bmAdaptiveAffineRegression(pu, minCostL0, REF_PIC_LIST_0);
      }

      for (int mvpIdx = 0; mvpIdx < 3; mvpIdx++)
      {
        pu.mvAffiRefined[REF_PIC_LIST_0][mvpIdx] = pu.mvAffi[REF_PIC_LIST_0][mvpIdx];
        pu.mvAffiRefined[REF_PIC_LIST_1][mvpIdx] = pu.mvAffi[REF_PIC_LIST_1][mvpIdx];
      }
      //

      if (pu.lwidth() > m_bmSubBlkW && pu.lheight() > m_bmSubBlkH)
      {
        if (needRecalBMCostL0)
        {
          minCostL0 = xGetBilateralMatchingErrorAffine(pu, pu.mvAffi, true);
        }
#if JVET_AJ0237_INTERNAL_12BIT
        const int  lumaArea = pu.lumaSize().area() * m_dmvrCostLambda;
#else
        const int  lumaArea = pu.lumaSize().area();
#endif
        const bool isTooSmallDist = minCostL0 < lumaArea;
        if (!isTooSmallDist)
        {
          minCostL0 = xBDMVRMv6ParameterSearchAffine(minCostL0, pu);
          pu.cu->affineType = AffineModel::_6_PARAMS;
        }
      }
      

      for (int mvpIdx = 0; mvpIdx < 3; mvpIdx++)
      {
        pu.mvAffi[REF_PIC_LIST_0][mvpIdx] = pu.mvAffiRefined[REF_PIC_LIST_0][mvpIdx];
        pu.mvAffi[REF_PIC_LIST_1][mvpIdx] = pu.mvAffiRefined[REF_PIC_LIST_1][mvpIdx];
      }
      mvAffiL0[0][0] = pu.mvAffi[0][0];
      mvAffiL0[0][1] = pu.mvAffi[0][1];
      mvAffiL0[0][2] = pu.mvAffi[0][2];
      mvAffiL0[1][0] = pu.mvAffi[1][0];
      mvAffiL0[1][1] = pu.mvAffi[1][1];
      mvAffiL0[1][2] = pu.mvAffi[1][2];
    }
    else
    {
      // Save refine CPMV
      mvAffiL0[0][0] = cMv[0][0] + mvFinalPUL0[0];
      mvAffiL0[0][1] = cMv[0][1] + mvFinalPUL0[0];
      mvAffiL0[0][2] = cMv[0][2] + mvFinalPUL0[0];
      mvAffiL0[1][0] = cMv[1][0] + mvFinalPUL0[1];
      mvAffiL0[1][1] = cMv[1][1] + mvFinalPUL0[1];
      mvAffiL0[1][2] = cMv[1][2] + mvFinalPUL0[1];
    }

    affTypeL0 = AffineModel(pu.cu->affineType);
    pu.cu->affineType = oriAffType;

    // process affine regression and CPMV search and refinenement only if L1 distortion is significant
    if (minCostL1 > lumaArea)
    {
      pu.mvAffi[0][0] = cMv[0][0];
      pu.mvAffi[0][1] = cMv[0][1];
      pu.mvAffi[0][2] = cMv[0][2];
      pu.mvAffi[1][0] = cMv[1][0];
      pu.mvAffi[1][1] = cMv[1][1];
      pu.mvAffi[1][2] = cMv[1][2];

      CHECK(mvFinalPUL1[0] != Mv(), "this is not possible");
      pu.mvAffi[0][0] += mvFinalPUL1[0];
      pu.mvAffi[0][1] += mvFinalPUL1[0];
      pu.mvAffi[0][2] += mvFinalPUL1[0];
      pu.mvAffi[1][0] += mvFinalPUL1[1];
      pu.mvAffi[1][1] += mvFinalPUL1[1];
      pu.mvAffi[1][2] += mvFinalPUL1[1];

      m_bmSubBlkList = subBlkMvBackup;

      if (m_bmSubBlkList.size() > 2)
      {
        if (needRecalBMCostL1)
        {
          minCostL1 = xGetBilateralMatchingErrorAffine(pu, pu.mvAffi, true);
          needRecalBMCostL1 = false;
        }   // needRecalBMCostL1
        bmAdaptiveAffineRegression(pu, minCostL1, REF_PIC_LIST_1);
      }

      for (int mvpIdx = 0; mvpIdx < 3; mvpIdx++)
      {
        pu.mvAffiRefined[REF_PIC_LIST_0][mvpIdx] = pu.mvAffi[REF_PIC_LIST_0][mvpIdx];
        pu.mvAffiRefined[REF_PIC_LIST_1][mvpIdx] = pu.mvAffi[REF_PIC_LIST_1][mvpIdx];
      }
      //

      if (pu.lwidth() > m_bmSubBlkW && pu.lheight() > m_bmSubBlkH)
      {
        if (needRecalBMCostL1)
        {
          minCostL1 = xGetBilateralMatchingErrorAffine(pu, pu.mvAffi, true);
        }
#if JVET_AJ0237_INTERNAL_12BIT
        const int  lumaArea = pu.lumaSize().area() * m_dmvrCostLambda;
#else
        const int  lumaArea = pu.lumaSize().area();
#endif
        const bool isTooSmallDist = minCostL1 < lumaArea;
        if (!isTooSmallDist)
        {
          minCostL1 = xBDMVRMv6ParameterSearchAffine(minCostL1, pu);
          pu.cu->affineType = AffineModel::_6_PARAMS;
        }
      }
      

      for (int mvpIdx = 0; mvpIdx < 3; mvpIdx++)
      {
        pu.mvAffi[REF_PIC_LIST_0][mvpIdx] = pu.mvAffiRefined[REF_PIC_LIST_0][mvpIdx];
        pu.mvAffi[REF_PIC_LIST_1][mvpIdx] = pu.mvAffiRefined[REF_PIC_LIST_1][mvpIdx];
      }
      mvAffiL1[0][0] = pu.mvAffi[0][0];
      mvAffiL1[0][1] = pu.mvAffi[0][1];
      mvAffiL1[0][2] = pu.mvAffi[0][2];
      mvAffiL1[1][0] = pu.mvAffi[1][0];
      mvAffiL1[1][1] = pu.mvAffi[1][1];
      mvAffiL1[1][2] = pu.mvAffi[1][2];
    }
    else
    {
      // Save refine CPMV
      mvAffiL1[0][0] = cMv[0][0] + mvFinalPUL1[0];
      mvAffiL1[0][1] = cMv[0][1] + mvFinalPUL1[0];
      mvAffiL1[0][2] = cMv[0][2] + mvFinalPUL1[0];
      mvAffiL1[1][0] = cMv[1][0] + mvFinalPUL1[1];
      mvAffiL1[1][1] = cMv[1][1] + mvFinalPUL1[1];
      mvAffiL1[1][2] = cMv[1][2] + mvFinalPUL1[1];
    }
    affTypeL1 = AffineModel(pu.cu->affineType);
  }
  else
  {
    Distortion minCost = pu.affBMDir == 1 ? minCostL0 : minCostL1;
    if (pu.affBMDir == 1)
    {
      pu.mvAffi[0][0] += mvFinalPUL0[0];
      pu.mvAffi[0][1] += mvFinalPUL0[0];
      pu.mvAffi[0][2] += mvFinalPUL0[0];
      pu.mvAffi[1][0] += mvFinalPUL0[1];
      pu.mvAffi[1][1] += mvFinalPUL0[1];
      pu.mvAffi[1][2] += mvFinalPUL0[1];
    }
    else
    {
      pu.mvAffi[0][0] += mvFinalPUL1[0];
      pu.mvAffi[0][1] += mvFinalPUL1[0];
      pu.mvAffi[0][2] += mvFinalPUL1[0];
      pu.mvAffi[1][0] += mvFinalPUL1[1];
      pu.mvAffi[1][1] += mvFinalPUL1[1];
      pu.mvAffi[1][2] += mvFinalPUL1[1];
    }

    bool needRecalBMCost = pu.affBMDir == 1 ? needRecalBMCostL0 : needRecalBMCostL1;

    // process affine regression and CPMV search and refinenement only if distortion is significant
    if (minCost > lumaArea)
    {
      if (m_bmSubBlkList.size() > 2)
      {
        if (needRecalBMCost)
        {
          minCost = xGetBilateralMatchingErrorAffine(pu, pu.mvAffi, true);
          needRecalBMCost = false;
        }   // needRecalBMCost

        bmAdaptiveAffineRegression(pu, minCost, RefPicList(pu.affBMDir >> 1));
      }

      for (int mvpIdx = 0; mvpIdx < 3; mvpIdx++)
      {
        pu.mvAffiRefined[REF_PIC_LIST_0][mvpIdx] = pu.mvAffi[REF_PIC_LIST_0][mvpIdx];
        pu.mvAffiRefined[REF_PIC_LIST_1][mvpIdx] = pu.mvAffi[REF_PIC_LIST_1][mvpIdx];
      }
      //

      if (pu.lwidth() > m_bmSubBlkW && pu.lheight() > m_bmSubBlkH)
      {
        if (needRecalBMCost)
        {
          minCost = xGetBilateralMatchingErrorAffine(pu, pu.mvAffi, true);
        }
#if JVET_AJ0237_INTERNAL_12BIT
        const int  lumaArea = pu.lumaSize().area() * m_dmvrCostLambda;
#else
        const int  lumaArea = pu.lumaSize().area();
#endif
        const bool isTooSmallDist = minCost < lumaArea;
        if (!isTooSmallDist)
        {
          minCost = xBDMVRMv6ParameterSearchAffine(minCost, pu);
          pu.cu->affineType = AffineModel::_6_PARAMS;
        }
      }

      for (int mvpIdx = 0; mvpIdx < 3; mvpIdx++)
      {
        pu.mvAffi[REF_PIC_LIST_0][mvpIdx] = pu.mvAffiRefined[REF_PIC_LIST_0][mvpIdx];
        pu.mvAffi[REF_PIC_LIST_1][mvpIdx] = pu.mvAffiRefined[REF_PIC_LIST_1][mvpIdx];
      }
    }
  }
  
  return true;
}
#endif

#if ADAPT_DMVR
template <uint8_t dir>
#endif
void InterPrediction::xBDMVRPreInterpolation(const PredictionUnit& pu, const Mv(&mvCenter)[2], bool doPreInterpolationFP, bool doPreInterpolationHP, int phaseStepHP)
{
  if (doPreInterpolationFP)
  {
    for (uint32_t refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
    {
#if ADAPT_DMVR
      if (!(dir & (1 << refList)))
      {
        continue;
      }
#endif
      const Picture& refPic = *pu.cu->slice->getRefPic((RefPicList)refList, pu.refIdx[refList])->unscaledPic;

#if MULTI_PASS_DMVR
      int shift1 = 8;
      if (BDMVR_INTME_MAX_NUM_SEARCH_ITERATION == 4 && AMVP_MERGE_MODE_REDUCED_MV_REFINE_SEARCH_ROUND == 4)
      {
        shift1 = 4;
      }
      else if (BDMVR_INTME_MAX_NUM_SEARCH_ITERATION == 4)
      {
        if (pu.amvpMergeModeFlag[0] == false && pu.amvpMergeModeFlag[1] == false)
        {
          shift1 = 4;
        }
      }
      int shift2 = BDMVR_INTME_RANGE - shift1;
      Mv mv = mvCenter[refList] - Mv((shift1 << MV_FRACTIONAL_BITS_INTERNAL), (shift1 << MV_FRACTIONAL_BITS_INTERNAL));
      int dstStride = MAX_CU_SIZE + (BDMVR_INTME_RANGE << 1) + (BDMVR_SIMD_IF_FACTOR - 2);
      int iWidthExt = (int)pu.lwidth() + (shift1 << 1);
      int iHeightExt = (int)pu.lheight() + (shift1 << 1);
      int iWidthOffset = BDMVR_SIMD_IF_FACTOR - (iWidthExt & (BDMVR_SIMD_IF_FACTOR - 1));
      iWidthOffset &= (BDMVR_SIMD_IF_FACTOR - 1);
      iWidthExt += iWidthOffset; // This ensures that iWidthExt is a factor-of-n number, assuming BDMVR_SIMD_IF_FACTOR is equal to n
      PelUnitBuf predBuf = (PelUnitBuf(pu.chromaFormat, PelBuf(m_filteredBlock[3][refList][0], dstStride, iWidthExt, iHeightExt)));
      predBuf.bufs[COMPONENT_Y].buf += dstStride * shift2 + shift2;
#else
      int dstStride = MAX_CU_SIZE + (BDMVR_INTME_RANGE << 1) + (BDMVR_SIMD_IF_FACTOR - 2);
      int iWidthExt = (int)pu.lwidth() + (BDMVR_INTME_RANGE << 1);
      int iHeightExt = (int)pu.lheight() + (BDMVR_INTME_RANGE << 1);
      int iWidthOffset = BDMVR_SIMD_IF_FACTOR - (iWidthExt & (BDMVR_SIMD_IF_FACTOR - 1));
      iWidthOffset &= (BDMVR_SIMD_IF_FACTOR - 1);
      iWidthExt += iWidthOffset; // This ensures that iWidthExt is a factor-of-n number, assuming BDMVR_SIMD_IF_FACTOR is equal to n

      Mv mv = mvCenter[refList] - Mv((BDMVR_INTME_RANGE << MV_FRACTIONAL_BITS_INTERNAL), (BDMVR_INTME_RANGE << MV_FRACTIONAL_BITS_INTERNAL));
      PelUnitBuf predBuf = (PelUnitBuf(pu.chromaFormat, PelBuf(m_filteredBlock[3][refList][0], dstStride, iWidthExt, iHeightExt)));
#endif
      if (refPic.isRefScaled(pu.cs->sps, pu.cs->pps))
      {
        const ScalingRatio scalingRatio = pu.cu->slice->getScalingRatio((RefPicList)refList, pu.refIdx[refList]);
        bool  wrapRef = false;
        if (refPic.isWrapAroundEnabled(pu.cs->sps, pu.cs->pps))
        {
          Mv rcMv = mv;
          wrapRef = wrapClipMv(rcMv, pu.lumaPos(), pu.lumaSize(), pu.cs->sps, pu.cs->pps);
        }
        xPredInterBlkRPR(scalingRatio, *(pu.cs->sps), *(pu.cs->pps), CompArea(COMPONENT_Y, pu.cu->chromaFormat, pu.lumaPos(), Size(iWidthExt, iHeightExt)),
            &refPic, mv, predBuf.bufs[COMPONENT_Y].buf, predBuf.bufs[COMPONENT_Y].stride,
            true/*bi*/, wrapRef, pu.cu->slice->clpRng(COMPONENT_Y), InterpolationFilter::Filter::DMVR, false);
      }
      else
      xBDMVRFillBlkPredPelBuffer(pu, refPic, mv, predBuf, pu.cs->slice->clpRng(COMPONENT_Y));
    }
  }

  if (doPreInterpolationHP)
  {
    const int offset = 0 - (1 << (MV_FRACTIONAL_BITS_INTERNAL - 1));
    const Mv  cPhaseOffset[3] = { Mv(offset , 0), Mv(offset, offset), Mv(0 , offset) };

    for (int refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
    {
#if ADAPT_DMVR
      if (!(dir & (1 << refList)))
      {
        continue;
      }
#endif

      const Picture& refPic = *pu.cu->slice->getRefPic((RefPicList)refList, pu.refIdx[refList])->unscaledPic;
      for (int phaseIdx = 0; phaseIdx < 3; phaseIdx += phaseStepHP)
      {
        int iRefStride = MAX_CU_SIZE + (BDMVR_INTME_RANGE << 1) + (BDMVR_SIMD_IF_FACTOR - 2);
        int iWidthExt = (int)pu.lwidth() + 1 - (phaseIdx >> 1);
        int iHeightExt = (int)pu.lheight() + 1 - ((2 - phaseIdx) >> 1);
        int iWidthOffset = BDMVR_SIMD_IF_FACTOR - (iWidthExt & (BDMVR_SIMD_IF_FACTOR - 1));
        iWidthOffset &= (BDMVR_SIMD_IF_FACTOR - 1);
        iWidthExt += iWidthOffset; // This ensures that iWidthExt is a factor-of-n number, assuming BDMVR_SIMD_IF_FACTOR is equal to n

        Mv mv = mvCenter[refList] + cPhaseOffset[phaseIdx];
        PelUnitBuf predBuf = PelUnitBuf(pu.chromaFormat, PelBuf(m_filteredBlock[phaseIdx][refList][0], iRefStride, iWidthExt, iHeightExt));
        if (refPic.isRefScaled(pu.cs->sps, pu.cs->pps))
        {
          const ScalingRatio scalingRatio = pu.cu->slice->getScalingRatio((RefPicList)refList, pu.refIdx[refList]);
          bool  wrapRef = false;
          if (refPic.isWrapAroundEnabled(pu.cs->sps, pu.cs->pps))
          {
            Mv rcMv = mv;
            wrapRef = wrapClipMv(rcMv, pu.lumaPos(), pu.lumaSize(), pu.cs->sps, pu.cs->pps);
          }
          xPredInterBlkRPR(scalingRatio, *(pu.cs->sps), *(pu.cs->pps), CompArea(COMPONENT_Y, pu.cu->chromaFormat, pu.lumaPos(), Size(iWidthExt, iHeightExt)),
              &refPic, mv, predBuf.bufs[COMPONENT_Y].buf, predBuf.bufs[COMPONENT_Y].stride,
              true/*bi*/, wrapRef, pu.cu->slice->clpRng(COMPONENT_Y), InterpolationFilter::Filter::DMVR, false);
        }
        else
        xBDMVRFillBlkPredPelBuffer(pu, refPic, mv, predBuf, pu.cs->slice->clpRng(COMPONENT_Y));
      }
    }
  }
}

template <bool adaptRange, bool useHadamard>
Distortion InterPrediction::xBDMVRMvIntPelFullSearch(Mv& mvOffset, Distortion curBestCost, const Mv(&initialMv)[2], const int32_t maxSearchRounds, const int maxHorOffset, const int maxVerOffset, const bool earlySkip, const Distortion earlyTerminateTh, DistParam& cDistParam, Pel* pelBuffer[2], const int stride)
{
  // check initial cost
  mvOffset.setZero();
  cDistParam.org.buf = pelBuffer[0];
  cDistParam.cur.buf = pelBuffer[1];

#if FULL_NBIT
  if (useHadamard)
  {
    curBestCost = cDistParam.distFunc(cDistParam) >> 1;  // magic shift, benefit for early terminate
  }
  else
  {
#if JVET_AJ0237_INTERNAL_12BIT
    int32_t precisionAdj = cDistParam.bitDepth > 8 ? 2 : 0;
#else
    int32_t precisionAdj = cDistParam.bitDepth > 8 ? cDistParam.bitDepth - 8 : 0;
#endif
    curBestCost = cDistParam.distFunc(cDistParam) >> precisionAdj;
  }
#else
  curBestCost = cDistParam.distFunc(cDistParam);
#endif

  m_SADsEnlargeArray_bilMrg[BDMVR_INTME_CENTER] = curBestCost;
  curBestCost = curBestCost - (curBestCost >> 2);  // cost tuning

  if (curBestCost < earlyTerminateTh)
  {
    return curBestCost;
  }

  Distortion tmCost = MAX_UINT64;
  Distortion prevMinCost = MAX_UINT64;

  for (int searchPrio = 1; searchPrio < maxSearchRounds; searchPrio++)
  {
    prevMinCost = curBestCost;
    for (int currIdx = 0; currIdx < m_pSearchEnlargeOffsetNum[searchPrio]; currIdx++)
    {
      tmCost = 0;
      int horOffset = m_pSearchEnlargeOffset_bilMrg[searchPrio][currIdx].getHor();
      int verOffset = m_pSearchEnlargeOffset_bilMrg[searchPrio][currIdx].getVer();
      int searchOffsetIdx = m_pSearchEnlargeOffsetToIdx[searchPrio][currIdx];

      if (adaptRange)
      {
        if (abs(horOffset) > maxHorOffset || abs(verOffset) > maxVerOffset)
        {
          continue;
        }
      }

      int bufOffset = verOffset * stride + horOffset;
      cDistParam.org.buf = pelBuffer[0] + bufOffset;
      cDistParam.cur.buf = pelBuffer[1] - bufOffset;

#if FULL_NBIT
      if (useHadamard)
      {
        m_SADsEnlargeArray_bilMrg[searchOffsetIdx] = cDistParam.distFunc(cDistParam) >> 1;  // magic shift, benefit for early terminate
      }
      else
      {
#if JVET_AJ0237_INTERNAL_12BIT
        int32_t precisionAdj = cDistParam.bitDepth > 8 ? 2 : 0;
#else
        int32_t precisionAdj = cDistParam.bitDepth > 8 ? cDistParam.bitDepth - 8 : 0;
#endif
        m_SADsEnlargeArray_bilMrg[searchOffsetIdx] = cDistParam.distFunc(cDistParam) >> precisionAdj;
      }
#else
      m_SADsEnlargeArray_bilMrg[searchOffsetIdx] = cDistParam.distFunc(cDistParam);
#endif

      tmCost += m_SADsEnlargeArray_bilMrg[searchOffsetIdx];
      tmCost += (m_SADsEnlargeArray_bilMrg[searchOffsetIdx] >> costShift_1_bilMrg[searchOffsetIdx]);
      tmCost += (m_SADsEnlargeArray_bilMrg[searchOffsetIdx] >> costShift_2_bilMrg[searchOffsetIdx]);

      if (tmCost < curBestCost)
      {
        mvOffset = Mv(horOffset, verOffset);
        curBestCost = tmCost;
      }
    }

    if (curBestCost < earlyTerminateTh)
    {
      break;
    }
    if (earlySkip && searchPrio > 1 && prevMinCost - curBestCost < earlyTerminateTh)
    {
      break;
    }
  }
  return curBestCost;
}

template<bool hPel>
Distortion InterPrediction::xBDMVRMvSquareSearch(Mv(&curBestMv)[2], Distortion curBestCost, PredictionUnit& pu, const Mv(&initialMv)[2], int32_t maxSearchRounds, int32_t searchStepShift, bool useMR, bool useHadmard)
{
  static const Mv   cSearchOffset[8] = { Mv(-1 , 1) , Mv(0 , 1) , Mv(1 ,  1) , Mv(1 ,  0) , Mv(1 , -1) , Mv(0 , -1) , Mv(-1 , -1) , Mv(-1 , 0) };
  int  nDirectStart = 0;
  int  nDirectEnd = 7;
  const int  nDirectRounding = 8;
  const int  nDirectMask = 0x07;
  bool doPreInterpolation = searchStepShift == MV_FRACTIONAL_BITS_INTERNAL;

  // Calculate TM cost of initial MVs, if it is not set
  if (curBestCost == std::numeric_limits<Distortion>::max())
  {
    CHECK(searchStepShift < MV_FRACTIONAL_BITS_INTERNAL - 1, "this is not possible");
    if (hPel)
    {
      doPreInterpolation = true;
      Distortion tmCost = getDecoderSideDerivedMvCost(initialMv[0], curBestMv[0], BDMVR_INTME_RANGE + (MV_FRACTIONAL_BITS_INTERNAL - searchStepShift), DECODER_SIDE_MV_WEIGHT);
      curBestCost = xBDMVRGetMatchingError(pu, curBestMv, useMR, useHadmard);
      if (curBestCost < tmCost)
      {
        return curBestCost;
      }

      curBestCost += tmCost;
    }
    else
    {
#if ADAPT_DMVR
      curBestCost = xBDMVRGetMatchingError<3>(pu, curBestMv, 0/*subPuOffset*/, useHadmard, useMR,
        doPreInterpolation, searchStepShift, curBestMv, initialMv, -1);
#else
      curBestCost = xBDMVRGetMatchingError(pu, curBestMv, 0/*subPuOffset*/, useHadmard, useMR,
        doPreInterpolation, searchStepShift, curBestMv, initialMv, -1);
#endif
    }
  }

  Distortion localCostArray[9] = { std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(),
                                   std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(),
                                   std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(), curBestCost };

  // Iterative search process
  for (uint32_t uiRound = 0; uiRound < maxSearchRounds; uiRound++)
  {
    int nBestDirect = -1;
    Mv  mvCurCenter[2] = { curBestMv[0], curBestMv[1] };
    doPreInterpolation |= (searchStepShift == MV_FRACTIONAL_BITS_INTERNAL - 1);
    int phaseStepHP = (hPel && uiRound + 1 == maxSearchRounds) ? 2 : 1;

    for (int nIdx = nDirectStart; nIdx <= nDirectEnd; nIdx++)
    {
#if INTER_LIC
      if (curBestCost == 0)
      {
        return curBestCost;
      }
#endif
      int nDirect = (nIdx + nDirectRounding) & nDirectMask;

      Mv mvOffset(cSearchOffset[nDirect].getHor() << searchStepShift, cSearchOffset[nDirect].getVer() << searchStepShift);

      if (hPel && uiRound > 0)
      {
        if ((nDirect % 2) == 0)
        {
          continue;
        }
      }
      Mv mvCand[2] = { mvCurCenter[0] + mvOffset, mvCurCenter[1] - mvOffset };
      if (!hPel)
      {
        int currentIdx = BDMVR_INTME_CENTER + ((mvCand[0] - initialMv[0]).hor >> searchStepShift) +
          ((mvCand[0] - initialMv[0]).ver >> searchStepShift) * BDMVR_INTME_STRIDE;
        if (currentIdx < 0 || currentIdx >= BDMVR_INTME_AREA)
        {
          continue;
        }
      }

      Distortion tmCost = getDecoderSideDerivedMvCost(initialMv[0], mvCand[0], BDMVR_INTME_RANGE + (MV_FRACTIONAL_BITS_INTERNAL - searchStepShift), DECODER_SIDE_MV_WEIGHT);

      if (tmCost > curBestCost)
      {
        localCostArray[nDirect] = 2 * tmCost;
        continue;
      }

#if ADAPT_DMVR
      tmCost += xBDMVRGetMatchingError<3>(pu, mvCand, 0/*subPuOffset*/, useHadmard, useMR,
        doPreInterpolation, searchStepShift, mvCurCenter, initialMv, nDirect, phaseStepHP);
#else
      tmCost += xBDMVRGetMatchingError(pu, mvCand, 0/*subPuOffset*/, useHadmard, useMR,
          doPreInterpolation, searchStepShift, mvCurCenter, initialMv, nDirect, phaseStepHP);
#endif
      localCostArray[nDirect] = tmCost;
      if (hPel && uiRound > 0)
      {
        continue;
      }

      if (tmCost < curBestCost)
      {
        nBestDirect = nDirect;
        curBestCost = tmCost;
        curBestMv[0] = mvCand[0];
        curBestMv[1] = mvCand[1];
      }
    }

    if (nBestDirect == -1)
    {
      break;
    }

    int nStep = 2 - (nBestDirect & 0x01);
    nDirectStart = nBestDirect - nStep;
    nDirectEnd = nBestDirect + nStep;

    if ((uiRound + 1) < maxSearchRounds)
    {
      xBDMVRUpdateSquareSearchCostLog(localCostArray, nBestDirect);
    }
  }

  if (!hPel)
  {
    return curBestCost;
  }

  // Model-based fractional MVD optimization
  Mv mvDiff = curBestMv[0] - initialMv[0];
  if (localCostArray[8] > 0 && localCostArray[8] == curBestCost && mvDiff.getAbsHor() != (BDMVR_INTME_RANGE << MV_FRACTIONAL_BITS_INTERNAL) && mvDiff.getAbsVer() != (BDMVR_INTME_RANGE << MV_FRACTIONAL_BITS_INTERNAL))
  {
    uint64_t sadbuffer[5];
    sadbuffer[0] = (uint64_t)localCostArray[8]; // center
    sadbuffer[1] = (uint64_t)localCostArray[7]; // left
    sadbuffer[2] = (uint64_t)localCostArray[5]; // above
    sadbuffer[3] = (uint64_t)localCostArray[3]; // right
    sadbuffer[4] = (uint64_t)localCostArray[1]; // bottom

    int32_t tempDeltaMv[2] = { 0, 0 };
    xSubPelErrorSrfc(sadbuffer, tempDeltaMv);

    curBestMv[0] += Mv(tempDeltaMv[0], tempDeltaMv[1]);
    curBestMv[1] -= Mv(tempDeltaMv[0], tempDeltaMv[1]);
  }

  return curBestCost;
}

#if ADAPT_DMVR
template <uint8_t dir>
Distortion InterPrediction::xBDMVRMvOneTemplateHPelSquareSearch(Mv(&curBestMv)[2], Distortion curBestCost, PredictionUnit& pu,
  const Mv(&initialMv)[2], int32_t maxSearchRounds, int32_t searchStepShift,
  bool useMR, bool useHadmard)
{
  if (curBestCost == 0)
  {
    return 0;
  }

  static const Mv   cSearchOffset[8] = { Mv(-1 , 1) , Mv(0 , 1) , Mv(1 ,  1) , Mv(1 ,  0) , Mv(1 , -1) , Mv(0 , -1) , Mv(-1 , -1) , Mv(-1 , 0) };
  int  nDirectStart = 0;
  int  nDirectEnd = 7;
  const int  nDirectRounding = 8;
  const int  nDirectMask = 0x07;
  bool doPreInterpolation = searchStepShift == MV_FRACTIONAL_BITS_INTERNAL;
  const int curRefList = (dir >> 1);
  const int templateRefList = 1 - curRefList;
  // Calculate TM cost of initial MVs, if it is not set
  if (curBestCost == std::numeric_limits<Distortion>::max())
  {
    CHECK(searchStepShift < MV_FRACTIONAL_BITS_INTERNAL - 1, "this is not possible");
    Distortion tmCost = getDecoderSideDerivedMvCost(initialMv[curRefList], curBestMv[curRefList], BDMVR_INTME_RANGE + (MV_FRACTIONAL_BITS_INTERNAL - searchStepShift), DECODER_SIDE_MV_WEIGHT);
    curBestCost = xBDMVRGetMatchingError(pu, curBestMv, useMR, useHadmard);
    if (curBestCost < tmCost)
    {
      return curBestCost;
    }

    curBestCost += tmCost;
  }

  Distortion localCostArray[9] = { std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(),
    std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(),
    std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max(), curBestCost };

  // Iterative search process
  for (uint32_t uiRound = 0; uiRound < maxSearchRounds; uiRound++)
  {
    int nBestDirect = -1;
    Mv  mvCurCenter[2] = { curBestMv[0], curBestMv[1] };
    doPreInterpolation |= (searchStepShift == MV_FRACTIONAL_BITS_INTERNAL - 1);

    for (int nIdx = nDirectStart; nIdx <= nDirectEnd; nIdx++)
    {
      int nDirect = (nIdx + nDirectRounding) & nDirectMask;

      Mv mvOffset(cSearchOffset[nDirect].getHor() << searchStepShift, cSearchOffset[nDirect].getVer() << searchStepShift);

      if (uiRound > 0)
      {
        if ((nDirect % 2) == 0)
        {
          continue;
        }
      }
      Mv mvCand[2] = { mvCurCenter[0] + mvOffset, mvCurCenter[1] - mvOffset };
      mvCand[templateRefList] = initialMv[templateRefList];
      Distortion tmCost = getDecoderSideDerivedMvCost(initialMv[curRefList], mvCand[curRefList], BDMVR_INTME_RANGE + (MV_FRACTIONAL_BITS_INTERNAL - searchStepShift), DECODER_SIDE_MV_WEIGHT);

      if (tmCost > curBestCost)
      {
        localCostArray[nDirect] = 2 * tmCost;
        continue;
      }

      tmCost += xBDMVRGetMatchingError<dir>(pu, mvCand, 0/*subPuOffset*/, useHadmard, useMR,
        doPreInterpolation, searchStepShift, mvCurCenter, initialMv, nDirect);
      localCostArray[nDirect] = tmCost;
      if (uiRound > 0)
      {
        continue;
      }

      if (tmCost < curBestCost)
      {
        nBestDirect = nDirect;
        curBestCost = tmCost;
        curBestMv[0] = mvCand[0];
        curBestMv[1] = mvCand[1];
      }
    }

    if (nBestDirect == -1)
    {
      break;
    }

    int nStep = 2 - (nBestDirect & 0x01);
    nDirectStart = nBestDirect - nStep;
    nDirectEnd = nBestDirect + nStep;

    if ((uiRound + 1) < maxSearchRounds)
    {
      xBDMVRUpdateSquareSearchCostLog(localCostArray, nBestDirect);
    }
  }

  CHECK(curBestMv[templateRefList] != initialMv[templateRefList], "this is not possible");
  // Model-based fractional MVD optimization
  Mv mvDiff = curBestMv[curRefList] - initialMv[curRefList];
  if (localCostArray[8] > 0 && localCostArray[8] == curBestCost && mvDiff.getAbsHor() != (BDMVR_INTME_RANGE << MV_FRACTIONAL_BITS_INTERNAL) && mvDiff.getAbsVer() != (BDMVR_INTME_RANGE << MV_FRACTIONAL_BITS_INTERNAL))
  {
    uint64_t sadbuffer[5];
    sadbuffer[0] = (uint64_t)localCostArray[8]; // center
    sadbuffer[1] = (uint64_t)localCostArray[7]; // left
    sadbuffer[2] = (uint64_t)localCostArray[5]; // above
    sadbuffer[3] = (uint64_t)localCostArray[3]; // right
    sadbuffer[4] = (uint64_t)localCostArray[1]; // bottom

    int32_t tempDeltaMv[2] = { 0, 0 };
    xSubPelErrorSrfc(sadbuffer, tempDeltaMv);

    if (dir == 1)
      curBestMv[0] += Mv(tempDeltaMv[0], tempDeltaMv[1]);
    else
      curBestMv[1] -= Mv(tempDeltaMv[0], tempDeltaMv[1]);
  }

  return curBestCost;
}
#endif

Distortion InterPrediction::xBDMVRGetMatchingError(const PredictionUnit& pu, const Mv(&mv)[2], bool useMR, bool useHadmard)
{
  // Fill L0'a and L1's prediction blocks
  Pel* pelBuffer[2] = { m_filteredBlock[3][REF_PIC_LIST_0][0] + BDMVR_CENTER_POSITION, m_filteredBlock[3][REF_PIC_LIST_1][0] + BDMVR_CENTER_POSITION };
  const SizeType stride = BDMVR_BUF_STRIDE;
  PelUnitBuf     predBuf[2] = { PelUnitBuf(pu.chromaFormat, PelBuf(pelBuffer[REF_PIC_LIST_0], stride, pu.lwidth(), pu.lheight())),
                                  PelUnitBuf(pu.chromaFormat, PelBuf(pelBuffer[REF_PIC_LIST_1], stride, pu.lwidth(), pu.lheight())) };

  for (uint32_t refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
  {
#if AMVP_MERGE_MODE
    if (pu.amvpMergeModeFlag[1 - refList])
    {
      continue;
    }
#endif
    const Picture& refPic = *pu.cu->slice->getRefPic((RefPicList)refList, pu.refIdx[refList])->unscaledPic;
    if (refPic.isRefScaled(pu.cs->sps, pu.cs->pps))
    {
      const ScalingRatio scalingRatio = pu.cu->slice->getScalingRatio((RefPicList)refList, pu.refIdx[refList]);
      bool  wrapRef = false;
      if (refPic.isWrapAroundEnabled(pu.cs->sps, pu.cs->pps))
      {
        Mv rcMv = mv[refList];
        wrapRef = wrapClipMv(rcMv, pu.lumaPos(), pu.lumaSize(), pu.cs->sps, pu.cs->pps);
      }
      xPredInterBlkRPR(scalingRatio, *(pu.cs->sps), *(pu.cs->pps), CompArea(COMPONENT_Y, pu.cu->chromaFormat, pu.lumaPos(), pu.lumaSize()),
          &refPic, mv[refList], predBuf[refList].bufs[COMPONENT_Y].buf, predBuf[refList].bufs[COMPONENT_Y].stride,
          true/*bi*/, wrapRef, pu.cu->slice->clpRng(COMPONENT_Y), InterpolationFilter::Filter::DMVR, false);
    }
    else
    xBDMVRFillBlkPredPelBuffer(pu, refPic, mv[refList], predBuf[refList], pu.cs->slice->clpRng(COMPONENT_Y));
  }

  // Compute distortion between L0'a and L1's prediction blocks
  DistParam cDistParam;
  cDistParam.applyWeight = false;
  cDistParam.useMR = useMR;

  m_pcRdCost->setDistParam(cDistParam, predBuf[0].Y(), predBuf[1].Y(), pu.cu->slice->clpRng(COMPONENT_Y).bd, COMPONENT_Y, useHadmard);
#if FULL_NBIT
  if (useHadmard)
  {
    return cDistParam.distFunc(cDistParam) >> 1;  // magic shift, benefit for early terminate
  }
  else
  {
#if JVET_AJ0237_INTERNAL_12BIT
    int32_t precisionAdj = cDistParam.bitDepth > 8 ? 2 : 0;
#else
    int32_t precisionAdj = cDistParam.bitDepth > 8 ? cDistParam.bitDepth - 8 : 0;
#endif
    return cDistParam.distFunc(cDistParam) >> precisionAdj;
  }
#else
  return cDistParam.distFunc(cDistParam);
#endif
}

#if ADAPT_DMVR
template <uint8_t dir>
#endif
Distortion InterPrediction::xBDMVRGetMatchingError(const PredictionUnit& pu, const Mv(&mv)[2], const int subPuBufOffset, bool useHadmard, bool useMR
  , bool& doPreInterpolation, int32_t searchStepShift, const Mv(&mvCenter)[2]
  , const Mv(&mvInitial)[2]
  , int nDirect
  , int phaseStepHP
)
{
  // Pre-interpolation
  if (doPreInterpolation)
  {
#if ADAPT_DMVR
    xBDMVRPreInterpolation<dir>(pu, mvCenter, searchStepShift == MV_FRACTIONAL_BITS_INTERNAL, searchStepShift == MV_FRACTIONAL_BITS_INTERNAL - 1);
#else
    xBDMVRPreInterpolation(pu, mvCenter, searchStepShift == MV_FRACTIONAL_BITS_INTERNAL, searchStepShift == MV_FRACTIONAL_BITS_INTERNAL - 1, phaseStepHP);
#endif
    doPreInterpolation = false;
#if INTER_LIC
    bool applyLicToDmvr = false;
#if AMVP_MERGE_MODE
    applyLicToDmvr |= (pu.amvpMergeModeFlag[0] || pu.amvpMergeModeFlag[1]);
#endif
#if AMVP_MERGE_MODE && ADAPT_DMVR
    applyLicToDmvr |= (pu.amvpMergeModeFlag[0] == false && pu.amvpMergeModeFlag[1] == false && pu.bmMergeFlag == false);
#endif
    applyLicToDmvr &= (pu.cu->licFlag == true && pu.cu->slice->getUseLIC() == true);
    applyLicToDmvr &= (m_scale[0][COMPONENT_Y] != 0 && m_scale[1][COMPONENT_Y] != 0);
    if (applyLicToDmvr == true)
    {
      const ClpRng& clpRng = pu.cu->slice->clpRng(COMPONENT_Y);
      for (int refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
      {
        if (searchStepShift == MV_FRACTIONAL_BITS_INTERNAL)
        {
          int dstStride = MAX_CU_SIZE + (BDMVR_INTME_RANGE << 1) + (BDMVR_SIMD_IF_FACTOR - 2);
          int iWidthExt = (int)pu.lwidth() + (BDMVR_INTME_RANGE << 1);
          int iHeightExt = (int)pu.lheight() + (BDMVR_INTME_RANGE << 1);
          int iWidthOffset = BDMVR_SIMD_IF_FACTOR - (iWidthExt & (BDMVR_SIMD_IF_FACTOR - 1));
          iWidthOffset &= (BDMVR_SIMD_IF_FACTOR - 1);
          iWidthExt += iWidthOffset; // This ensures that iWidthExt is a factor-of-n number, assuming BDMVR_SIMD_IF_FACTOR is equal to n
          PelUnitBuf curSrcPred = (PelUnitBuf(pu.chromaFormat, PelBuf(m_filteredBlock[3][refList][0], dstStride, iWidthExt, iHeightExt)));
          curSrcPred.bufs[COMPONENT_Y].linearTransform(m_scale[refList][COMPONENT_Y], m_shift[refList][COMPONENT_Y], m_offset[refList][COMPONENT_Y], true, clpRng);
        }
        if (searchStepShift == MV_FRACTIONAL_BITS_INTERNAL - 1)
        {
          for (int phaseIdx = 0; phaseIdx < 3; phaseIdx++)
          {
            int iRefStride = MAX_CU_SIZE + (BDMVR_INTME_RANGE << 1) + (BDMVR_SIMD_IF_FACTOR - 2);
            int iWidthExt = (int)pu.lwidth() + 1 - (phaseIdx >> 1);
            int iHeightExt = (int)pu.lheight() + 1 - ((2 - phaseIdx) >> 1);
            int iWidthOffset = BDMVR_SIMD_IF_FACTOR - (iWidthExt & (BDMVR_SIMD_IF_FACTOR - 1));
            iWidthOffset &= (BDMVR_SIMD_IF_FACTOR - 1);
            iWidthExt += iWidthOffset; // This ensures that iWidthExt is a factor-of-n number, assuming BDMVR_SIMD_IF_FACTOR is equal to n
            PelUnitBuf curSrcPred = PelUnitBuf(pu.chromaFormat, PelBuf(m_filteredBlock[phaseIdx][refList][0], iRefStride, iWidthExt, iHeightExt));
            curSrcPred.bufs[COMPONENT_Y].linearTransform(m_scale[refList][COMPONENT_Y], m_shift[refList][COMPONENT_Y], m_offset[refList][COMPONENT_Y], true, clpRng);
          }
        }
      }
    }
#endif
  }

  // Locate L0'a and L1's prediction blocks in pre-interpolation buffer
  const int32_t stride = BDMVR_BUF_STRIDE;
  Pel* pelBuffer[2] = { nullptr, nullptr };

  if (searchStepShift == MV_FRACTIONAL_BITS_INTERNAL)
  {
    Mv mvDiff[2] = { mv[0] - mvInitial[0], mv[1] - mvInitial[1] };
    mvDiff[0] >>= MV_FRACTIONAL_BITS_INTERNAL;
    mvDiff[1] >>= MV_FRACTIONAL_BITS_INTERNAL;

#if ADAPT_DMVR
    if (dir == 1)
    {
      // fix template at refList1 
      CHECK(subPuBufOffset != 0, "this is not possible");
      pelBuffer[0] = m_filteredBlock[3][REF_PIC_LIST_0][0] + subPuBufOffset + BDMVR_CENTER_POSITION + mvDiff[0].getVer() * stride + mvDiff[0].getHor();
      pelBuffer[1] = m_filteredBlock[3][REF_PIC_LIST_1][0] + BDMVR_CENTER_POSITION;
    }
    else if (dir == 2)
    {
      CHECK(subPuBufOffset != 0, "this is not possible");
      pelBuffer[0] = m_filteredBlock[3][REF_PIC_LIST_0][0] + BDMVR_CENTER_POSITION;
      pelBuffer[1] = m_filteredBlock[3][REF_PIC_LIST_1][0] + subPuBufOffset + BDMVR_CENTER_POSITION + mvDiff[1].getVer() * stride + mvDiff[1].getHor();
    }
    else
    {
      pelBuffer[0] = m_filteredBlock[3][REF_PIC_LIST_0][0] + subPuBufOffset + BDMVR_CENTER_POSITION + mvDiff[0].getVer() * stride + mvDiff[0].getHor();
      pelBuffer[1] = m_filteredBlock[3][REF_PIC_LIST_1][0] + subPuBufOffset + BDMVR_CENTER_POSITION + mvDiff[1].getVer() * stride + mvDiff[1].getHor();
    }
#else
    pelBuffer[0] = m_filteredBlock[3][REF_PIC_LIST_0][0] + subPuBufOffset + (BDMVR_INTME_RANGE + mvDiff[0].getVer()) * stride + BDMVR_INTME_RANGE + mvDiff[0].getHor();
    pelBuffer[1] = m_filteredBlock[3][REF_PIC_LIST_1][0] + subPuBufOffset + (BDMVR_INTME_RANGE + mvDiff[1].getVer()) * stride + BDMVR_INTME_RANGE + mvDiff[1].getHor();
#endif
  }
  else if (searchStepShift == MV_FRACTIONAL_BITS_INTERNAL - 1)
  {
    const int32_t  cFracBufOffset[8] = { stride, stride, stride + 1, 1, 1, 0, 0, 0 };
    static const uint32_t phaseIdxList[4] = { 1, 2, 1, 0 };

    int phaseIdx = phaseIdxList[nDirect & 0x3];
#if ADAPT_DMVR
    if (dir == 3)
    {
      pelBuffer[0] = m_filteredBlock[phaseIdx][REF_PIC_LIST_0][0] + cFracBufOffset[nDirect];
      pelBuffer[1] = m_filteredBlock[phaseIdx][REF_PIC_LIST_1][0] + cFracBufOffset[(nDirect + 4) & 0x7];
    }
    else if (dir == 1)
    {
      pelBuffer[0] = m_filteredBlock[phaseIdx][REF_PIC_LIST_0][0] + cFracBufOffset[nDirect];
      pelBuffer[1] = m_filteredBlock[3][REF_PIC_LIST_1][0] + BDMVR_CENTER_POSITION;
    }
    else
    {
      pelBuffer[0] = m_filteredBlock[3][REF_PIC_LIST_0][0] + BDMVR_CENTER_POSITION;
      pelBuffer[1] = m_filteredBlock[phaseIdx][REF_PIC_LIST_1][0] + cFracBufOffset[(nDirect + 4) & 0x7];
    }
#else
    pelBuffer[0] = m_filteredBlock[phaseIdx][REF_PIC_LIST_0][0] + cFracBufOffset[nDirect];
    pelBuffer[1] = m_filteredBlock[phaseIdx][REF_PIC_LIST_1][0] + cFracBufOffset[(nDirect + 4) & 0x7];
#endif
  }
  else
  {
    return xBDMVRGetMatchingError(pu, mv, useMR);
  }

  PelUnitBuf predBuf[2] = { PelUnitBuf(pu.chromaFormat, PelBuf(pelBuffer[REF_PIC_LIST_0], stride, pu.lwidth(), pu.lheight())),
                            PelUnitBuf(pu.chromaFormat, PelBuf(pelBuffer[REF_PIC_LIST_1], stride, pu.lwidth(), pu.lheight())) };

  // Compute distortion between L0'a and L1's prediction blocks
  DistParam cDistParam;
  cDistParam.applyWeight = false;
  cDistParam.useMR = useMR;

  m_pcRdCost->setDistParam(cDistParam, predBuf[0].Y(), predBuf[1].Y(), pu.cu->slice->clpRng(COMPONENT_Y).bd, COMPONENT_Y, useHadmard);
#if FULL_NBIT
  if (useHadmard)
  {
    return cDistParam.distFunc(cDistParam) >> 1;  // magic shift, benefit for early terminate
  }
  else
  {
#if JVET_AJ0237_INTERNAL_12BIT
    int32_t precisionAdj = cDistParam.bitDepth > 8 ? 2 : 0;
#else
    int32_t precisionAdj = cDistParam.bitDepth > 8 ? cDistParam.bitDepth - 8 : 0;
#endif
    return cDistParam.distFunc(cDistParam) >> precisionAdj;
  }
#else
  return cDistParam.distFunc(cDistParam);
#endif
}
#endif

#if MULTI_HYP_PRED
void InterPrediction::xAddHypMC(PredictionUnit& pu, PelUnitBuf& predBuf, PelUnitBuf* predBufWOBIO, bool luma, bool chroma, bool isSubPu)
{
  CHECK(pu.Y().area() <= MULTI_HYP_PRED_RESTRICT_BLOCK_SIZE, "Multi Hyp: Block too small!");
  CHECK(!pu.mergeFlag && pu.interDir != 3, "multihyp selected for AMVP uni prediction");
  // save and strip off last hypothesis
  // get prediction without last hypothes
  const int saveImv = pu.cu->imv;
  const auto savedAffine = pu.cu->affine;
#if INTER_LIC
  auto savedLICFlag = pu.cu->licFlag;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  auto savedLICInheritePara = pu.cu->licInheritPara;
#endif
#endif
  auto savedSmvdMode = pu.cu->smvdMode;
  CHECK(isSubPu, "error");
  CHECK((int)pu.addHypData.size() != pu.numAddHyps, "error");
  pu.numAddHyps = 0;
  motionCompensation(pu, predBuf, REF_PIC_LIST_X, luma, chroma, predBufWOBIO, isSubPu);

  for (int i = 0; i < pu.addHypData.size(); i++)
  {
    const MultiHypPredictionData mhData = pu.addHypData[i];
    // get legacy ref list and ref idx
    const auto &MHRefPics = pu.cs->slice->getMultiHypRefPicList();
    CHECK(mhData.refIdx < 0, "Multi Hyp: mhData.refIdx < 0");
    CHECK(mhData.refIdx >= MHRefPics.size(), "Multi Hyp: mhData.refIdx >= MHRefPics.size()");
    const int iRefPicList = mhData.isMrg ? mhData.refList : MHRefPics[mhData.refIdx].refList;
    const int iRefIdx = mhData.isMrg ? mhData.refIdx : MHRefPics[mhData.refIdx].refIdx;
    CHECK(iRefIdx < 0, "error");
    CHECK(iRefPicList != 0 && iRefPicList != 1, "error");
    // construct fake object using legacy indexing
    InterPredictionData fakePredData;
    fakePredData.interDir = iRefPicList + 1;
    fakePredData.mv[iRefPicList] = mhData.mv;
    fakePredData.refIdx[iRefPicList] = iRefIdx;
    fakePredData.refIdx[1 - iRefPicList] = NOT_VALID;
    fakePredData.mergeFlag = false;
    fakePredData.mergeType = MergeType::DEFAULT_N;
    fakePredData.mmvdMergeFlag = false;
    fakePredData.regularMergeFlag = false;
    fakePredData.ciipFlag = false;
    fakePredData.numAddHyps = 0;
    fakePredData.addHypData.clear();
    fakePredData.mmvdEncOptMode = 0;
#if GPM_EXTENSION
    fakePredData.gpmIntraFlag = 0;
#endif
#if MULTI_PASS_DMVR
    fakePredData.bdmvrRefine = false;
    fakePredData.dmvrImpreciseMv = false;
#endif
#if AFFINE_MMVD
    fakePredData.afMmvdFlag = false;
#endif 
#if AMVP_MERGE_MODE
    fakePredData.amvpMergeModeFlag[0] = false;
    fakePredData.amvpMergeModeFlag[1] = false;
#endif
#if JVET_AG0098_AMVP_WITH_SBTMVP
    fakePredData.amvpSbTmvpFlag = false;
#endif
#if MULTI_PASS_DMVR_EXTENSION
    fakePredData.availableBdofRefinedMv = AFFINE_SUBPU_BDOF_NOT_APPLY;
#endif

#if INTER_LIC
    m_isAddHypMC = true;
#endif
    const InterPredictionData savedPredData(pu);
    pu = fakePredData;
    pu.cu->affine = false;
    pu.cu->imv = mhData.imv;
    pu.cu->smvdMode = 0;
#if INTER_LIC
    pu.cu->licFlag = mhData.licFlag;
#endif
    // get prediction for current additional hypothesis
    const UnitArea unitAreaFromPredBuf(predBuf.chromaFormat, Area(Position(0, 0), predBuf.Y()));
    PelUnitBuf tempBuf = m_additionalHypothesisStorage.getBuf(unitAreaFromPredBuf);
    motionCompensation(pu, tempBuf, REF_PIC_LIST_X, luma, chroma, predBufWOBIO, isSubPu);
    // restore PU
    predBuf.addHypothesisAndClip(tempBuf, g_addHypWeight[mhData.weightIdx], pu.cs->slice->clpRngs(), chroma);
    pu = savedPredData;
    pu.cu->affine = savedAffine;
    pu.cu->imv = saveImv;
#if INTER_LIC
    pu.cu->licFlag = savedLICFlag;
    m_isAddHypMC = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    pu.cu->licInheritPara = savedLICInheritePara;
#endif
#endif
    pu.cu->smvdMode = savedSmvdMode;
  }
  pu.numAddHyps = (int)pu.addHypData.size();
}
#endif

#if AMVP_MERGE_MODE
#if INTER_LIC
void InterPrediction::getAmvpMergeModeMergeList(PredictionUnit& pu, MvField* mvFieldAmListCommon, bool* licAmListCommon, const int decAmvpRefIdx)
#else
void InterPrediction::getAmvpMergeModeMergeList(PredictionUnit& pu, MvField* mvFieldAmListCommon, const int decAmvpRefIdx)
#endif
{
  RefPicList refListMerge = pu.amvpMergeModeFlag[0] ? REF_PIC_LIST_0 : REF_PIC_LIST_1;
  RefPicList refListAmvp = RefPicList(1 - refListMerge);
  for (int idx = 0; idx < pu.cu->slice->getNumRefIdx(refListAmvp) * AMVP_MAX_NUM_CANDS_MEM; idx++)
  {
    mvFieldAmListCommon[idx] = MvField();
    mvFieldAmListCommon[MAX_NUM_AMVP_CANDS_MAX_REF + idx] = MvField();
#if INTER_LIC
    licAmListCommon[idx] = false;
    licAmListCommon[MAX_NUM_AMVP_CANDS_MAX_REF + idx] = false;
#endif
  }
  int amvpRefIdxStart = 0;
  int amvpRefIdxEnd = pu.cu->slice->getNumRefIdx(refListAmvp);
  int decAmvpMvpIdx = -1;
  if (decAmvpRefIdx >= 0)
  {
    amvpRefIdxStart = decAmvpRefIdx;
    amvpRefIdxEnd = decAmvpRefIdx + 1;
    decAmvpMvpIdx = pu.mvpIdx[refListAmvp];
  }
#if INTER_LIC
  bool orgLICFlag = pu.cu->licFlag;
#endif
#if MULTI_PASS_DMVR
  const bool useMR = pu.lumaSize().area() > 64;
#endif

  for (int refIdxAmvp = amvpRefIdxStart; refIdxAmvp < amvpRefIdxEnd; refIdxAmvp++)
  {
    if (pu.cu->slice->getAmvpMergeModeValidRefIdx(refListAmvp, refIdxAmvp) == false)
    {
      continue;
    }
    pu.refIdx[refListAmvp] = refIdxAmvp;
#if JVET_AB0078_AMVPMERGE_LDB
    const int pocAmvp = pu.cu->slice->getRefPOC(refListAmvp, pu.refIdx[refListAmvp]);
    const int curPoc = pu.cu->slice->getPOC();
#endif
#if !INTER_LIC
    AMVPInfo amvpInfo;
    PU::fillMvpCand(pu, refListAmvp, refIdxAmvp, amvpInfo
#if ENABLE_AMVP_INFO_CACHE || JVET_AL0214_MV_REFINEMENT_FOR_TMVP
                  , this
#endif
    );
#endif
    MergeCtx bmMergeCtx;
    PU::getInterMergeCandidates(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
        this,
#endif
        pu, bmMergeCtx, 0, AMVP_MERGE_MODE_MERGE_LIST_MAX_CANDS - 1);
#if INTER_LIC
    bool licOnIsNeeded  = std::any_of(std::begin(bmMergeCtx.licFlags), std::begin(bmMergeCtx.licFlags) + bmMergeCtx.numValidMergeCand, [](int x) { return  x; });
    bool licOffIsNeeded = std::any_of(std::begin(bmMergeCtx.licFlags), std::begin(bmMergeCtx.licFlags) + bmMergeCtx.numValidMergeCand, [](int x) { return !x; });
    AMVPInfo amvpInfo, amvpLicInfo;
    if (licOffIsNeeded)
    {
      pu.cu->licFlag = false;
      PU::fillMvpCand(pu, refListAmvp, refIdxAmvp, amvpInfo
#if ENABLE_AMVP_INFO_CACHE || JVET_AL0214_MV_REFINEMENT_FOR_TMVP
                    , this
#endif
      );
    }
    if (licOnIsNeeded)
    {
      pu.cu->licFlag = true;
      PU::fillMvpCand(pu, refListAmvp, refIdxAmvp, amvpLicInfo
#if ENABLE_AMVP_INFO_CACHE || JVET_AL0214_MV_REFINEMENT_FOR_TMVP
                    , this
#endif
      );
    }
    pu.cu->licFlag = orgLICFlag;
#endif

    if (bmMergeCtx.numValidMergeCand == 0)
    {
      continue;
    }

    int bestMvpIdxLoopStart = 0;
    int bestMvpIdxLoopEnd = amvpInfo.numCand;
    if (decAmvpRefIdx >= 0)
    {
      bestMvpIdxLoopStart = decAmvpMvpIdx;
      bestMvpIdxLoopEnd = bestMvpIdxLoopStart + 1;
    }

    for (int bestMvpIdxToTest = bestMvpIdxLoopStart; bestMvpIdxToTest < bestMvpIdxLoopEnd; bestMvpIdxToTest++)
    {
      const int mvFieldMergeIdx = refIdxAmvp * AMVP_MAX_NUM_CANDS_MEM + bestMvpIdxToTest;
      const int mvFieldAmvpIdx = MAX_NUM_AMVP_CANDS_MAX_REF + mvFieldMergeIdx;
#if INTER_LIC
      if (licOnIsNeeded)
      {
        pu.cu->licFlag = bmMergeCtx.licFlags[0];
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
        bmMergeCtx.setLICParamToPu(pu, 0, bmMergeCtx.licInheritPara[0]);
#endif
        if (bmMergeCtx.licFlags[0])
        {
          pu.mv[refListAmvp] = amvpLicInfo.mvCand[bestMvpIdxToTest];
        }
        else
        {
          pu.mv[refListAmvp] = amvpInfo.mvCand[bestMvpIdxToTest];
        }
        pu.refIdx[refListAmvp] = refIdxAmvp;
        pu.mv[refListMerge] = bmMergeCtx.mvFieldNeighbours[0][refListMerge].mv;
        pu.refIdx[refListMerge] = bmMergeCtx.mvFieldNeighbours[0][refListMerge].refIdx;
        if (bestMvpIdxToTest == 0 || bestMvpIdxToTest == 2)
        {
          amvpMergeModeMvRefinement(pu, mvFieldAmListCommon, licAmListCommon, mvFieldMergeIdx, mvFieldAmvpIdx);
        }
        else if (bmMergeCtx.numValidMergeCand == 1)
        {
          mvFieldAmListCommon[mvFieldMergeIdx].refIdx = bmMergeCtx.mvFieldNeighbours[0][refListMerge].refIdx;
          mvFieldAmListCommon[mvFieldMergeIdx].mv = bmMergeCtx.mvFieldNeighbours[0][refListMerge].mv;
          mvFieldAmListCommon[mvFieldAmvpIdx].refIdx = refIdxAmvp;
          if (bmMergeCtx.licFlags[0])
          {
            mvFieldAmListCommon[mvFieldAmvpIdx].mv = amvpLicInfo.mvCand[bestMvpIdxToTest];
          }
          else
          {
            mvFieldAmListCommon[mvFieldAmvpIdx].mv = amvpInfo.mvCand[bestMvpIdxToTest];
          }
          licAmListCommon[mvFieldMergeIdx] = bmMergeCtx.licFlags[0];
          licAmListCommon[mvFieldAmvpIdx] = bmMergeCtx.licFlags[0];
        }
        else
        {
          pu.cu->licFlag = bmMergeCtx.licFlags[1];
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
          bmMergeCtx.setLICParamToPu(pu, 1, bmMergeCtx.licInheritPara[1]);
#endif
          if (bmMergeCtx.licFlags[1])
          {
            pu.mv[refListAmvp] = amvpLicInfo.mvCand[bestMvpIdxToTest];
          }
          else
          {
            pu.mv[refListAmvp] = amvpInfo.mvCand[bestMvpIdxToTest];
          }
          pu.refIdx[refListAmvp] = refIdxAmvp;
          pu.mv[refListMerge] = bmMergeCtx.mvFieldNeighbours[1][refListMerge].mv;
          pu.refIdx[refListMerge] = bmMergeCtx.mvFieldNeighbours[1][refListMerge].refIdx;
          amvpMergeModeMvRefinement(pu, mvFieldAmListCommon, licAmListCommon, mvFieldMergeIdx, mvFieldAmvpIdx);
        }
        if (bestMvpIdxToTest == 2)
        {
          mvFieldAmListCommon[mvFieldAmvpIdx].mv.roundTransPrecInternal2Amvr(pu.cu->imv);
        }
      }
      else
      {
        pu.refIdx[refListAmvp] = refIdxAmvp;
#endif
        pu.mv[refListAmvp] = amvpInfo.mvCand[bestMvpIdxToTest];

#if MULTI_PASS_DMVR
        // BM select merge candidate
        struct bmCostSort
        {
          int mergeIdx;
          Distortion bmCost;
        };
        bmCostSort temp;
        const auto CostIncSort = [](const bmCostSort &x, const bmCostSort &y) { return x.bmCost < y.bmCost; };
        std::vector<bmCostSort> input;
        // here to select the merge cand which has minimum BM cost, at each cand, the cost is derived by  minBMcost(mvpIdx0, mvpIdx1)
        if (bmMergeCtx.numValidMergeCand > 1)
        {
          // pre Fill AMVP prediction blocks
          Pel* pelBufferAmvp = m_filteredBlock[3][refListAmvp][0] + BDMVR_CENTER_POSITION;
          const SizeType stride = BDMVR_BUF_STRIDE;
          PelUnitBuf predBufAmvp = PelUnitBuf(pu.chromaFormat, PelBuf(pelBufferAmvp, stride, pu.lwidth(), pu.lheight()));
          const Picture& refPicAmvp = *pu.cu->slice->getRefPic((RefPicList)refListAmvp, pu.refIdx[refListAmvp])->unscaledPic;
          if (refPicAmvp.isRefScaled(pu.cs->sps, pu.cs->pps))
          {
            const ScalingRatio scalingRatio = pu.cu->slice->getScalingRatio((RefPicList)refListAmvp, pu.refIdx[refListAmvp]);
            bool  wrapRef = false;
            if (refPicAmvp.isWrapAroundEnabled(pu.cs->sps, pu.cs->pps))
            {
              Mv rcMv = pu.mv[refListAmvp];
              wrapRef = wrapClipMv(rcMv, pu.lumaPos(), pu.lumaSize(), pu.cs->sps, pu.cs->pps);
            }
            // make this always shift to 10 bits to match DMVR filter output
            xPredInterBlkRPR(scalingRatio, *(pu.cs->sps), *(pu.cs->pps), CompArea(COMPONENT_Y, pu.cu->chromaFormat, pu.lumaPos(), pu.lumaSize()),
                &refPicAmvp, pu.mv[refListAmvp], predBufAmvp.bufs[COMPONENT_Y].buf, predBufAmvp.bufs[COMPONENT_Y].stride,
                true/*bi*/, wrapRef, pu.cu->slice->clpRng(COMPONENT_Y), InterpolationFilter::Filter::DMVR, false);
          }
          else
          xBDMVRFillBlkPredPelBuffer(pu, refPicAmvp, pu.mv[refListAmvp], predBufAmvp, pu.cs->slice->clpRng(COMPONENT_Y));
          Mv mvAmBdmvr[2];
          for (int mergeIdx = 0; mergeIdx < bmMergeCtx.numValidMergeCand; mergeIdx++)
          {
            pu.refIdx[refListMerge] = bmMergeCtx.mvFieldNeighbours[mergeIdx][refListMerge].refIdx;
            mvAmBdmvr[refListAmvp] = amvpInfo.mvCand[bestMvpIdxToTest];
            mvAmBdmvr[refListMerge] = bmMergeCtx.mvFieldNeighbours[mergeIdx][refListMerge].mv;

#if JVET_AB0078_AMVPMERGE_LDB
            const int pocMerge = pu.cu->slice->getRefPOC(refListMerge, pu.refIdx[refListMerge]);
            if (pu.cu->cs->sps->getUseDMVR() && ((pocAmvp - curPoc) * (pocMerge - curPoc) < 0))
#else
            if (pu.cu->cs->sps->getUseDMVR())
#endif
            {
            Distortion tmpBmCost = xBDMVRGetMatchingError(pu, mvAmBdmvr, useMR);
            temp.mergeIdx = mergeIdx;
            temp.bmCost = tmpBmCost;
            }
            else
            {
              temp.mergeIdx = mergeIdx;
              temp.bmCost = std::numeric_limits<Distortion>::max();
            }
            input.push_back(temp);
          }
          stable_sort(input.begin(), input.end(), CostIncSort);
        }
        else
        {
          temp.mergeIdx = 0;
          temp.bmCost = 0;
          input.push_back(temp);
        }

        pu.mv[refListMerge] = bmMergeCtx.mvFieldNeighbours[input[0].mergeIdx][refListMerge].mv;
        pu.refIdx[refListMerge] = bmMergeCtx.mvFieldNeighbours[input[0].mergeIdx][refListMerge].refIdx;
#else
        if (bmMergeCtx.numValidMergeCand > 0)
        {
          pu.mv[refListMerge] = bmMergeCtx.mvFieldNeighbours[0][refListMerge].mv;
          pu.refIdx[refListMerge] = bmMergeCtx.mvFieldNeighbours[0][refListMerge].refIdx;
        }
#endif

        if (bestMvpIdxToTest == 0 || bestMvpIdxToTest == 2)
        {
#if INTER_LIC
          amvpMergeModeMvRefinement(pu, mvFieldAmListCommon, licAmListCommon, mvFieldMergeIdx, mvFieldAmvpIdx);
#else
          amvpMergeModeMvRefinement(pu, mvFieldAmListCommon, mvFieldMergeIdx, mvFieldAmvpIdx);
#endif
        }
#if MULTI_PASS_DMVR
        else if (bmMergeCtx.numValidMergeCand == 1)
        {
          mvFieldAmListCommon[mvFieldMergeIdx].refIdx = bmMergeCtx.mvFieldNeighbours[input[0].mergeIdx][refListMerge].refIdx;
          mvFieldAmListCommon[mvFieldMergeIdx].mv = bmMergeCtx.mvFieldNeighbours[input[0].mergeIdx][refListMerge].mv;
          mvFieldAmListCommon[mvFieldAmvpIdx].refIdx = refIdxAmvp;
          mvFieldAmListCommon[mvFieldAmvpIdx].mv = amvpInfo.mvCand[bestMvpIdxToTest];
#if INTER_LIC
          licAmListCommon[mvFieldMergeIdx] = licAmListCommon[mvFieldAmvpIdx] = false;
#endif
        }
        else
        {
          pu.mv[refListAmvp] = amvpInfo.mvCand[bestMvpIdxToTest];
          pu.refIdx[refListAmvp] = refIdxAmvp;
          pu.mv[refListMerge] = bmMergeCtx.mvFieldNeighbours[input[1].mergeIdx][refListMerge].mv;
          pu.refIdx[refListMerge] = bmMergeCtx.mvFieldNeighbours[input[1].mergeIdx][refListMerge].refIdx;
#if INTER_LIC
          amvpMergeModeMvRefinement(pu, mvFieldAmListCommon, licAmListCommon, mvFieldMergeIdx, mvFieldAmvpIdx);
#else
          amvpMergeModeMvRefinement(pu, mvFieldAmListCommon, mvFieldMergeIdx, mvFieldAmvpIdx);
#endif
        }
#else
        else if (bmMergeCtx.numValidMergeCand == 1)
        {
          mvFieldAmListCommon[mvFieldMergeIdx].refIdx = bmMergeCtx.mvFieldNeighbours[0][refListMerge].refIdx;
          mvFieldAmListCommon[mvFieldMergeIdx].mv = bmMergeCtx.mvFieldNeighbours[0][refListMerge].mv;
          mvFieldAmListCommon[mvFieldAmvpIdx].refIdx = refIdxAmvp;
          mvFieldAmListCommon[mvFieldAmvpIdx].mv = amvpInfo.mvCand[bestMvpIdxToTest];
#if INTER_LIC
          licAmListCommon[mvFieldMergeIdx] = licAmListCommon[mvFieldAmvpIdx] = false;
#endif
        }
        else
        {
          pu.mv[refListAmvp] = amvpInfo.mvCand[bestMvpIdxToTest];
          pu.refIdx[refListAmvp] = refIdxAmvp;
          pu.mv[refListMerge] = bmMergeCtx.mvFieldNeighbours[1][refListMerge].mv;
          pu.refIdx[refListMerge] = bmMergeCtx.mvFieldNeighbours[1][refListMerge].refIdx;
#if INTER_LIC
          amvpMergeModeMvRefinement(pu, mvFieldAmListCommon, licAmListCommon, mvFieldMergeIdx, mvFieldAmvpIdx);
#else
          amvpMergeModeMvRefinement(pu, mvFieldAmListCommon, mvFieldMergeIdx, mvFieldAmvpIdx);
#endif
        }
#endif
        if (bestMvpIdxToTest == 2)
        {
          mvFieldAmListCommon[mvFieldAmvpIdx].mv.roundTransPrecInternal2Amvr(pu.cu->imv);
        }
#if INTER_LIC
      }
      pu.cu->licFlag = orgLICFlag;
#endif
    } // bestMvpIdxLoop
  }  // refIdxAmvp loop
}
#if INTER_LIC
void InterPrediction::amvpMergeModeMvRefinement(PredictionUnit& pu, MvField* mvField_amList, bool* licAmListCommon, const int mvField_merge_idx, const int mvField_amvp_idx)
#else
void InterPrediction::amvpMergeModeMvRefinement(PredictionUnit& pu, MvField* mvField_amList, const int mvField_merge_idx, const int mvField_amvp_idx)
#endif
{
  const RefPicList refListMerge = pu.amvpMergeModeFlag[0] ? REF_PIC_LIST_0 : REF_PIC_LIST_1;
  const RefPicList refListAmvp = RefPicList(1 - refListMerge);

#if MULTI_PASS_DMVR
  const int curPoc = pu.cu->slice->getPOC();
  const int mergeRefPoc = pu.cu->slice->getRefPOC(refListMerge, pu.refIdx[refListMerge]);
#if INTER_LIC
  const bool useMR = pu.lumaSize().area() > 64 || pu.cu->licFlag;
#else
  const bool useMR = pu.lumaSize().area() > 64;
#endif
  const int amvpRefPoc = pu.cu->slice->getRefPOC(refListAmvp, pu.refIdx[refListAmvp]);
#if INTER_LIC
  if ((mergeRefPoc - curPoc) == (curPoc - amvpRefPoc) && pu.cu->cs->sps->getUseDMVR())
#else
  if ((mergeRefPoc - curPoc) == (curPoc - amvpRefPoc) && pu.cu->cs->sps->getUseDMVR())
#endif
#endif
  {
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
    bool useHadmard = false;
    if (pu.cu->cs->sps->getUseAltCost())
    {
      if (mvField_merge_idx % 2 == 0)
      {
        useHadmard = false;
      }
      else
      {
        useHadmard = true;
      }
    }
#endif
    Mv         mvInitial[2];
    mvInitial[refListAmvp] = pu.mv[refListAmvp];;
    mvInitial[refListMerge] = pu.mv[refListMerge];
    Mv         mvFinal[2] = { mvInitial[0], mvInitial[1] };
    Distortion curBmCost = std::numeric_limits<Distortion>::max();
#if INTER_LIC
    if (pu.cu->licFlag == true && pu.cu->slice->getUseLIC() == true)
    {
      m_numTemplate[COMPONENT_Y][0] = 0;
      m_numTemplate[COMPONENT_Y][1] = 0;
      m_fillLicTpl[COMPONENT_Y] = false;
      m_scale[0][COMPONENT_Y] = 1;
      m_scale[1][COMPONENT_Y] = 1;
      m_shift[0][COMPONENT_Y] = 0;
      m_shift[1][COMPONENT_Y] = 0;
      m_offset[0][COMPONENT_Y] = 0;
      m_offset[1][COMPONENT_Y] = 0;
      Mv mv0Clip = pu.mv[0], mv1Clip = pu.mv[1];
      clipMv(mv0Clip, pu.lumaPos(), pu.lumaSize(), *pu.cs->sps, *pu.cs->pps);
      clipMv(mv1Clip, pu.lumaPos(), pu.lumaSize(), *pu.cs->sps, *pu.cs->pps);
      xGetSublkTemplateAndRef(*pu.cu, COMPONENT_Y, *pu.cu->slice->getRefPic(REF_PIC_LIST_0, pu.refIdx[0])->unscaledPic, mv0Clip, pu.blocks[COMPONENT_Y].width, pu.blocks[COMPONENT_Y].height, 0, 0, m_numTemplate[COMPONENT_Y],
        m_pcLICRefLeftTemplate[0][COMPONENT_Y], m_pcLICRefAboveTemplate[0][COMPONENT_Y],
        m_pcLICRecLeftTemplate[COMPONENT_Y], m_pcLICRecAboveTemplate[COMPONENT_Y], true, true
        , &(pu.cu->slice->getScalingRatio(REF_PIC_LIST_0, pu.refIdx[0]))
      );
      xGetSublkTemplateAndRef(*pu.cu, COMPONENT_Y, *pu.cu->slice->getRefPic(REF_PIC_LIST_1, pu.refIdx[1])->unscaledPic, mv1Clip, pu.blocks[COMPONENT_Y].width, pu.blocks[COMPONENT_Y].height, 0, 0, m_numTemplate[COMPONENT_Y],
        m_pcLICRefLeftTemplate[1][COMPONENT_Y], m_pcLICRefAboveTemplate[1][COMPONENT_Y],
        m_pcLICRecLeftTemplate[COMPONENT_Y], m_pcLICRecAboveTemplate[COMPONENT_Y], false, true
        , &(pu.cu->slice->getScalingRatio(REF_PIC_LIST_1, pu.refIdx[1]))
      );
      if (m_numTemplate[COMPONENT_Y][0] + m_numTemplate[COMPONENT_Y][1] > 0)
      {
        for (uint32_t licIdx = 0; licIdx < NUM_LIC_ITERATION; licIdx++)
        {
          int licRefList = (licIdx % 2);
          xLicRemHighFreq(*pu.cu, COMPONENT_Y, licIdx);
          xGetLICParamGeneral(*pu.cu, COMPONENT_Y, m_numTemplate[COMPONENT_Y],
            m_pcLICRefLeftTemplate[licRefList][COMPONENT_Y], m_pcLICRefAboveTemplate[licRefList][COMPONENT_Y],
            m_curLICRecLeftTemplate[COMPONENT_Y], m_curLICRecAboveTemplate[COMPONENT_Y],
            m_shift[licRefList][COMPONENT_Y], m_scale[licRefList][COMPONENT_Y], m_offset[licRefList][COMPONENT_Y]);
          const ClpRng& clpRng = pu.cu->slice->clpRng(COMPONENT_Y);
          if (licIdx < (NUM_LIC_ITERATION - 1))
          {
            if (m_numTemplate[COMPONENT_Y][0])
            {
              int cWidth = pu.blocks[COMPONENT_Y].width;
              PelBuf aboveTemplate(m_pcLICRefAboveTemplate[licRefList][COMPONENT_Y], Size(cWidth, 1));
              PelBuf curAboveTemplate(m_curLICRefAboveTemplate[licRefList][COMPONENT_Y], Size(cWidth, 1));
              curAboveTemplate.copyFrom(aboveTemplate);
              curAboveTemplate.linearTransform(m_scale[licRefList][COMPONENT_Y], m_shift[licRefList][COMPONENT_Y], m_offset[licRefList][COMPONENT_Y], true, clpRng);
            }
            if (m_numTemplate[COMPONENT_Y][1])
            {
              int cHeight = pu.blocks[COMPONENT_Y].height;
              PelBuf leftTemplate(m_pcLICRefLeftTemplate[licRefList][COMPONENT_Y], Size(cHeight, 1));
              PelBuf curLeftTemplate(m_curLICRefLeftTemplate[licRefList][COMPONENT_Y], Size(cHeight, 1));
              curLeftTemplate.copyFrom(leftTemplate);
              curLeftTemplate.linearTransform(m_scale[licRefList][COMPONENT_Y], m_shift[licRefList][COMPONENT_Y], m_offset[licRefList][COMPONENT_Y], true, clpRng);
            }
          }
        }
      }
    }
#endif
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
    curBmCost = xBDMVRMvSquareSearch<false>(mvFinal, curBmCost, pu, mvInitial,
      AMVP_MERGE_MODE_REDUCED_MV_REFINE_SEARCH_ROUND, MV_FRACTIONAL_BITS_INTERNAL, useMR, useHadmard);
#else
    curBmCost = xBDMVRMvSquareSearch<false>(mvFinal, curBmCost, pu, mvInitial,
      AMVP_MERGE_MODE_REDUCED_MV_REFINE_SEARCH_ROUND, MV_FRACTIONAL_BITS_INTERNAL, useMR, false);
#endif
#if INTER_LIC
    if (pu.cu->licFlag == true && pu.cu->slice->getUseLIC() == true && curBmCost > 0)
    {
      pu.mv[0] = mvFinal[0];
      pu.mv[1] = mvFinal[1];
      m_numTemplate[COMPONENT_Y][0] = 0;
      m_numTemplate[COMPONENT_Y][1] = 0;
      m_fillLicTpl[COMPONENT_Y] = false;
      m_scale[0][COMPONENT_Y] = 1;
      m_scale[1][COMPONENT_Y] = 1;
      m_shift[0][COMPONENT_Y] = 0;
      m_shift[1][COMPONENT_Y] = 0;
      m_offset[0][COMPONENT_Y] = 0;
      m_offset[1][COMPONENT_Y] = 0;
      Mv mv0Clip = pu.mv[0], mv1Clip = pu.mv[1];
      clipMv(mv0Clip, pu.lumaPos(), pu.lumaSize(), *pu.cs->sps, *pu.cs->pps);
      clipMv(mv1Clip, pu.lumaPos(), pu.lumaSize(), *pu.cs->sps, *pu.cs->pps);
      xGetSublkTemplateAndRef(*pu.cu, COMPONENT_Y, *pu.cu->slice->getRefPic(REF_PIC_LIST_0, pu.refIdx[0])->unscaledPic, mv0Clip, pu.blocks[COMPONENT_Y].width, pu.blocks[COMPONENT_Y].height, 0, 0, m_numTemplate[COMPONENT_Y],
        m_pcLICRefLeftTemplate[0][COMPONENT_Y], m_pcLICRefAboveTemplate[0][COMPONENT_Y],
        m_pcLICRecLeftTemplate[COMPONENT_Y], m_pcLICRecAboveTemplate[COMPONENT_Y], true, true
        , &(pu.cu->slice->getScalingRatio(REF_PIC_LIST_0, pu.refIdx[0]))
      );
      xGetSublkTemplateAndRef(*pu.cu, COMPONENT_Y, *pu.cu->slice->getRefPic(REF_PIC_LIST_1, pu.refIdx[1])->unscaledPic, mv1Clip, pu.blocks[COMPONENT_Y].width, pu.blocks[COMPONENT_Y].height, 0, 0, m_numTemplate[COMPONENT_Y],
        m_pcLICRefLeftTemplate[1][COMPONENT_Y], m_pcLICRefAboveTemplate[1][COMPONENT_Y],
        m_pcLICRecLeftTemplate[COMPONENT_Y], m_pcLICRecAboveTemplate[COMPONENT_Y], false, true
        , &(pu.cu->slice->getScalingRatio(REF_PIC_LIST_1, pu.refIdx[1]))
      );
      if (m_numTemplate[COMPONENT_Y][0] + m_numTemplate[COMPONENT_Y][1] > 0)
      {
        for (uint32_t licIdx = 0; licIdx < NUM_LIC_ITERATION; licIdx++)
        {
          int licRefList = (licIdx % 2);
          xLicRemHighFreq(*pu.cu, COMPONENT_Y, licIdx);
          xGetLICParamGeneral(*pu.cu, COMPONENT_Y, m_numTemplate[COMPONENT_Y],
            m_pcLICRefLeftTemplate[licRefList][COMPONENT_Y], m_pcLICRefAboveTemplate[licRefList][COMPONENT_Y],
            m_curLICRecLeftTemplate[COMPONENT_Y], m_curLICRecAboveTemplate[COMPONENT_Y],
            m_shift[licRefList][COMPONENT_Y], m_scale[licRefList][COMPONENT_Y], m_offset[licRefList][COMPONENT_Y]);
          const ClpRng& clpRng = pu.cu->slice->clpRng(COMPONENT_Y);
          if (licIdx < (NUM_LIC_ITERATION - 1))
          {
            if (m_numTemplate[COMPONENT_Y][0])
            {
              int cWidth = pu.blocks[COMPONENT_Y].width;
              PelBuf aboveTemplate(m_pcLICRefAboveTemplate[licRefList][COMPONENT_Y], Size(cWidth, 1));
              PelBuf curAboveTemplate(m_curLICRefAboveTemplate[licRefList][COMPONENT_Y], Size(cWidth, 1));
              curAboveTemplate.copyFrom(aboveTemplate);
              curAboveTemplate.linearTransform(m_scale[licRefList][COMPONENT_Y], m_shift[licRefList][COMPONENT_Y], m_offset[licRefList][COMPONENT_Y], true, clpRng);
            }
            if (m_numTemplate[COMPONENT_Y][1])
            {
              int cHeight = pu.blocks[COMPONENT_Y].height;
              PelBuf leftTemplate(m_pcLICRefLeftTemplate[licRefList][COMPONENT_Y], Size(cHeight, 1));
              PelBuf curLeftTemplate(m_curLICRefLeftTemplate[licRefList][COMPONENT_Y], Size(cHeight, 1));
              curLeftTemplate.copyFrom(leftTemplate);
              curLeftTemplate.linearTransform(m_scale[licRefList][COMPONENT_Y], m_shift[licRefList][COMPONENT_Y], m_offset[licRefList][COMPONENT_Y], true, clpRng);
            }
          }
        }
      }
    }
#endif
#if INTER_LIC
    if (curBmCost > 0)
    {
#endif
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
      curBmCost = xBDMVRMvSquareSearch<true>(mvFinal, curBmCost, pu, mvInitial,
        2, MV_FRACTIONAL_BITS_INTERNAL - 1, useMR, useHadmard);
#else
      curBmCost = xBDMVRMvSquareSearch<true>(mvFinal, curBmCost, pu, mvInitial,
        2, MV_FRACTIONAL_BITS_INTERNAL - 1, useMR, false);
#endif
#if INTER_LIC
    }
    m_numTemplate[COMPONENT_Y][0] = 0;
    m_numTemplate[COMPONENT_Y][1] = 0;
    m_fillLicTpl[COMPONENT_Y] = false;
    m_scale[0][COMPONENT_Y] = 1;
    m_scale[1][COMPONENT_Y] = 1;
    m_shift[0][COMPONENT_Y] = 0;
    m_shift[1][COMPONENT_Y] = 0;
    m_offset[0][COMPONENT_Y] = 0;
    m_offset[1][COMPONENT_Y] = 0;
#endif
    pu.mv[refListMerge] = mvFinal[refListMerge];
    pu.mv[refListAmvp] = mvFinal[refListAmvp];
  }
  mvField_amList[mvField_merge_idx].refIdx = pu.refIdx[refListMerge];
  mvField_amList[mvField_merge_idx].mv = pu.mv[refListMerge];
  mvField_amList[mvField_amvp_idx].refIdx = pu.refIdx[refListAmvp];
  mvField_amList[mvField_amvp_idx].mv = pu.mv[refListAmvp];
#if INTER_LIC
  licAmListCommon[mvField_merge_idx] = pu.cu->licFlag;
  licAmListCommon[mvField_amvp_idx] = pu.cu->licFlag;
#endif
}
#endif

#if INTER_CCCM
inline void InterPrediction::getNonDownSampledLumaVals(const PredictionUnit* pu, const PelBuf &luma, const int x, const int y, Pel* s, const int flipType)
{
  const Pel* piSrc = luma.buf;
  const int iRecStride = (int)luma.stride;
  if (pu->chromaFormat == ChromaFormat::_444)
  {
    s[0] = piSrc[x + iRecStride * y];
  }
  else if (pu->chromaFormat == ChromaFormat::_422)
  {
    const int offLeft = x > 0 ? -1 : 0;
    s[0] = piSrc[2 * x + iRecStride * y];
    s[1] = piSrc[2 * x + offLeft + iRecStride * y];
    s[2] = piSrc[2 * x + 1 + iRecStride * y];
  }
  else if (pu->cs->sps->getCclmCollocatedChromaFlag())
  {
    const int offLeft = x > 0 ? -1 : 0;
    const int offAbove = y > 0 ? -1 : 0;
    s[0] = piSrc[2 * x + iRecStride * 2 * y];
    s[1] = piSrc[2 * x + offLeft + iRecStride * 2 * y];
    s[2] = piSrc[2 * x + 1 + iRecStride * 2 * y];
    s[3] = piSrc[2 * x + iRecStride * (2 * y + 1)];
    s[4] = piSrc[2 * x + iRecStride * (2 * y + offAbove)];
    if (flipType == 1) // horizontal
    {
      std::swap(s[1], s[2]);
    }
    else if (flipType == 2) // vertical
    {
      std::swap(s[3], s[4]);
    }
  }
  else
  {
    const int offLeft = x > 0 ? -1 : 0;
    s[0] = piSrc[2 * x + iRecStride * y * 2];
    s[1] = piSrc[2 * x + offLeft + iRecStride * y * 2];
    s[2] = piSrc[2 * x + 1 + iRecStride * y * 2];
    s[3] = piSrc[2 * x + iRecStride * (y * 2 + 1)];
    s[4] = piSrc[2 * x + offLeft + iRecStride * (y * 2 + 1)];
    s[5] = piSrc[2 * x + 1 + iRecStride * (y * 2 + 1)];
    if (flipType == 1) // horizontal
    {
      std::swap(s[1], s[2]);
      std::swap(s[4], s[5]);
    }
    else if (flipType == 2) // vertical
    {
      std::swap(s[1], s[4]);
      std::swap(s[0], s[3]);
      std::swap(s[2], s[5]);
    }
  }
}

inline void InterPrediction::getNonDownSampledLumaValsOffset(const PredictionUnit* pu, const PelBuf &luma, const int x, const int y, Pel* s, const int offset, const int flipType)
{
  getNonDownSampledLumaVals(pu, luma, x, y, s, flipType);
  if (pu->chromaFormat == ChromaFormat::_444)
  {
    s[0] -= offset;
  }
  else if (pu->chromaFormat == ChromaFormat::_422)
  {
    s[0] -= offset;
    s[1] -= offset;
    s[2] -= offset;
  }
  else if (pu->cs->sps->getCclmCollocatedChromaFlag())
  {
    s[0] -= offset;
    s[1] -= offset;
    s[2] -= offset;
    s[3] -= offset;
    s[4] -= offset;
  }
  else
  {
    s[0] -= offset;
    s[1] -= offset;
    s[2] -= offset;
    s[3] -= offset;
    s[4] -= offset;
    s[5] -= offset;
  }
}

inline int InterPrediction::computeOffset(const PelBuf &buf)
{
  int sum = 0;
  sum += buf.at(0, 0);
  sum += buf.at(buf.width - 1, 0);
  sum += buf.at(buf.width - 1, buf.height - 1);
  sum += buf.at(0, buf.height - 1);
  return ((sum + 2) >> 2);
}

bool InterPrediction::deriveInterCccmPrediction(const TransformUnit* tu, const PelBuf& lumaPrediction, const PelBuf& lumaReconstruction, const PelBuf& inBufCb, const PelBuf& inBufCr, PelBuf& outBufCb, PelBuf& outBufCr)
{
  const int subSampleX[7][7] =
  { { 1,1,1,1,1,1,1 },
    { 1,1,1,1,1,1,2 },
    { 1,1,1,1,1,2,4 },
    { 1,1,1,1,2,4,8 },
    { 1,1,1,1,2,4,8 },
    { 1,1,1,1,2,4,8 },
    { 1,1,1,1,2,4,8 } };

  const int subSampleY[7][7] =
  { {1,1,1,1,1,1,1},
    {1,1,1,1,1,1,1},
    {1,1,1,1,1,1,1},
    {1,1,1,1,1,1,1},
    {1,1,1,2,2,2,2},
    {1,1,2,4,4,4,4},
    {1,2,4,8,8,8,8} };

  Pel(*a)[CCCM_REF_SAMPLES_MAX] = m_pcIntraPred->m_a;
  Pel* cb = m_pcIntraPred->m_cb;
  Pel* cr = m_pcIntraPred->m_cr;
  Pel* samples = m_pcIntraPred->m_samples;
  int sampleNum = 0;
  int offset[MAX_NUM_COMPONENT];

  offset[COMPONENT_Y] = computeOffset(lumaPrediction);
  offset[COMPONENT_Cb] = computeOffset(inBufCb);
  offset[COMPONENT_Cr] = computeOffset(inBufCr);
  
  CccmModel interCccmModels[] = { CccmModel(INTER_CCCM_NUM_PARAMS, tu->cs->sps->getBitDepth(ChannelType::CHROMA)), CccmModel(INTER_CCCM_NUM_PARAMS, tu->cs->sps->getBitDepth(ChannelType::CHROMA)) };

  const Size chromaSize = Size(inBufCb);
  const int dsX = subSampleX[floorLog2(chromaSize.width) - 1][floorLog2(chromaSize.height) - 1];
  const int dsY = subSampleY[floorLog2(chromaSize.width) - 1][floorLog2(chromaSize.height) - 1];

#if JVET_AA0070_RRIBC
  const int flipType = CU::isIBC(*tu->cu) ? tu->cu->rribcFlipType : 0;
#else
  const int flipType = 0;
#endif

  Pel s[6] = { 0 };

  // collect data
  for (int y = 0; y < chromaSize.height; y += dsY)
  {
    for (int x = 0; x < chromaSize.width; x += dsX)
    {
      getNonDownSampledLumaValsOffset(tu->cu->firstPU, lumaPrediction, x, y, s, offset[COMPONENT_Y]);
      a[0][sampleNum] = s[0];
      a[1][sampleNum] = s[3];
      a[2][sampleNum] = s[1];
      a[3][sampleNum] = s[2];
      a[4][sampleNum] = s[4];
      a[5][sampleNum] = s[5];
      a[6][sampleNum] = interCccmModels[0].nonlinear((s[0] + s[3] + 1) >> 1);
      a[7][sampleNum] = interCccmModels[0].bias();
      cb[sampleNum] = inBufCb.at(x, y);
      cr[sampleNum] = inBufCr.at(x, y);
      sampleNum++;
    }
  }

  if (!sampleNum)
  {
    return false;
  }

  // solve

  m_pcIntraPred->m_cccmSolver.solve2(a, cb, cr, sampleNum, offset[COMPONENT_Cb], offset[COMPONENT_Cr], interCccmModels[0], interCccmModels[1], true);
  
  const ClpRng& clpRngCb = tu->cs->slice->clpRng(COMPONENT_Cb);
  const ClpRng& clpRngCr = tu->cs->slice->clpRng(COMPONENT_Cr);


  // apply models
  for (int y = 0; y < chromaSize.height; y++)
  {
    for (int x = 0; x < chromaSize.width; x++)
    {
      getNonDownSampledLumaValsOffset(tu->cu->firstPU, lumaReconstruction, x, y, s, offset[COMPONENT_Y], flipType);
      samples[0] = s[0];
      samples[1] = s[3];
      samples[2] = s[1];
      samples[3] = s[2];
      samples[4] = s[4];
      samples[5] = s[5];
      samples[6] = interCccmModels[COMPONENT_Cb - 1].nonlinear((s[0] + s[3] + 1) >> 1);
      samples[7] = interCccmModels[COMPONENT_Cr - 1].bias();
      const int interCccmCb = interCccmModels[COMPONENT_Cb - 1].convolve(samples);
      const int interCccmCr = interCccmModels[COMPONENT_Cr - 1].convolve(samples);
      outBufCb.at(x, y) = ClipPel((3 * interCccmCb + inBufCb.at(x, y) + 2) >> 2, clpRngCb);
      outBufCr.at(x, y) = ClipPel((3 * interCccmCr + inBufCr.at(x, y) + 2) >> 2, clpRngCr);
    }
  }

  return true;
}
#endif

#if JVET_AA0096_MC_BOUNDARY_PADDING
  void InterPrediction::mcFramePad(Picture *pcCurPic, Slice &slice)
  {
    const Size     blkSizeBuff = Size(slice.getSPS()->getMaxCUWidth(), slice.getSPS()->getMaxCUWidth());
    const Area     blkAreaBuff = Area(Position(), blkSizeBuff);
    const UnitArea blkUnitAreaBuff(slice.getSPS()->getChromaFormatIdc(), blkAreaBuff);

    const Size     blkSizeCurBuff = Size(4, 4);
    const Area     blkAreaCurBuff = Area(Position(), blkSizeCurBuff);
    const UnitArea blkUnitCurAreaBuff(slice.getSPS()->getChromaFormatIdc(), blkAreaCurBuff);

    const Size     blkSizeConBuff = Size(MC_PAD_SIZE, MC_PAD_SIZE);
    const Area     blkAreaConBuff = Area(Position(), blkSizeConBuff);
    const UnitArea blkUnitConAreaBuff(slice.getSPS()->getChromaFormatIdc(), blkAreaConBuff);

    PelStorage *pPadBuffYUV = new PelStorage;
    pPadBuffYUV->create(blkUnitAreaBuff);
    PelStorage *pPadYUVContainerDyn = new PelStorage;
    pPadYUVContainerDyn->create(blkUnitConAreaBuff);
    PelStorage *pCurBuffYUV = new PelStorage;
    pCurBuffYUV->create(blkUnitCurAreaBuff);

    PredictionUnit blkDataTmp(blkUnitAreaBuff);
    CodingUnit     blkCUTmp(blkUnitAreaBuff);
    blkDataTmp.cs          = pcCurPic->cs;
    blkDataTmp.cu          = &blkCUTmp;
    blkDataTmp.cu->bcwIdx  = BCW_DEFAULT;
#if INTER_LIC
    blkDataTmp.cu->licFlag = false;
#endif
    blkDataTmp.cu->affine  = false;
    blkDataTmp.cu->geoFlag = false;
    blkDataTmp.cu->imv     = IMV_OFF;
    blkDataTmp.cu->slice   = &slice;
    blkDataTmp.cu->cs      = pcCurPic->cs;

    // four directions MC padding
    mcFramePadOneSide(pcCurPic, slice, PAD_TOP, pPadBuffYUV, &blkDataTmp, pPadYUVContainerDyn, blkUnitAreaBuff,
                      pCurBuffYUV);
    mcFramePadOneSide(pcCurPic, slice, PAD_BOTTEM, pPadBuffYUV, &blkDataTmp, pPadYUVContainerDyn, blkUnitAreaBuff,
                      pCurBuffYUV);
    mcFramePadOneSide(pcCurPic, slice, PAD_LEFT, pPadBuffYUV, &blkDataTmp, pPadYUVContainerDyn, blkUnitAreaBuff,
                      pCurBuffYUV);
    mcFramePadOneSide(pcCurPic, slice, PAD_RIGHT, pPadBuffYUV, &blkDataTmp, pPadYUVContainerDyn, blkUnitAreaBuff,
                      pCurBuffYUV);

    // repetitive padding for the extend padding area
    mcFramePadRepExt(pcCurPic, slice);

    pPadBuffYUV->destroy();
    delete pPadBuffYUV;
    pPadYUVContainerDyn->destroy();
    delete pPadYUVContainerDyn;
    pCurBuffYUV->destroy();
    delete pCurBuffYUV;
  }

  void InterPrediction::mcFramePadOneSide(Picture *pcCurPic, Slice &slice, PadDirection padDir, PelStorage *pPadBuffYUV,
                                          PredictionUnit *blkDataTmp, PelStorage *pPadYUVContainerDyn,
                                          const UnitArea blkUnitAreaBuff, PelStorage *pCurBuffYUV)
  {
    const int ctuSize        = slice.getSPS()->getMaxCUWidth();
    const int iWidthFrm = slice.getPPS()->getPicWidthInLumaSamples();
    const int iHeightFrm = slice.getPPS()->getPicHeightInLumaSamples();
    const int numCtuInWidth  = iWidthFrm / ctuSize + (iWidthFrm % ctuSize != 0);
    const int numCtuInHeight = iHeightFrm / ctuSize + (iHeightFrm % ctuSize != 0);
    const int xBlkBoundIdx   = (iWidthFrm % ctuSize) == 0 ? (ctuSize / 4 - 1) : ((iWidthFrm % ctuSize) / 4) - 1;
    const int yBlkBoundIdx   = (iHeightFrm % ctuSize) == 0 ? (ctuSize / 4 - 1) : ((iHeightFrm % ctuSize) / 4) - 1;
    const int maxCtuIdx      = (padDir == PAD_TOP || padDir == PAD_BOTTEM) ? numCtuInWidth : numCtuInHeight;

    int maxCh = pcCurPic->chromaFormat == ChromaFormat::_400 ? 0 : 2;

    for (int ctuIdx = 0; ctuIdx < maxCtuIdx; ctuIdx++)
    {
      Position ctuPos;
      if (padDir == PAD_TOP)
      {
        ctuPos = ctuPos.offset(ctuSize * ctuIdx, 0);
      }
      else if (padDir == PAD_BOTTEM)
      {
        ctuPos = ctuPos.offset(ctuSize * ctuIdx, ctuSize * (numCtuInHeight - 1));
      }
      else if (padDir == PAD_LEFT)
      {
        ctuPos = ctuPos.offset(0, ctuSize * ctuIdx);
      }
      else
      {
        ctuPos = ctuPos.offset(ctuSize * (numCtuInWidth - 1), ctuSize * ctuIdx);
      }

      int maxIdxSubBlkPlus1;
      if (padDir == PAD_TOP || padDir == PAD_BOTTEM)
      {
        maxIdxSubBlkPlus1 = (ctuIdx == (numCtuInWidth - 1)) ? (xBlkBoundIdx + 1) : (ctuSize / 4);
      }
      else
      {
        maxIdxSubBlkPlus1 = (ctuIdx == (numCtuInHeight - 1)) ? (yBlkBoundIdx + 1) : (ctuSize / 4);
      }

      // MC
      for (int subBlkIdx = 0; subBlkIdx < maxIdxSubBlkPlus1; subBlkIdx++)
      {
        blkDataTmp->cu->bcwIdx = BCW_DEFAULT;
        Position subBlkPos     = ctuPos;
        if (padDir == PAD_TOP || padDir == PAD_BOTTEM)
        {
          subBlkPos = subBlkPos.offset(subBlkIdx * 4, 0);
        }
        else
        {
          subBlkPos = subBlkPos.offset(0, subBlkIdx * 4);
        }
        Position subBlkMvPos = subBlkPos;
        if (padDir == PAD_BOTTEM)
        {
          subBlkMvPos = subBlkMvPos.offset(0, yBlkBoundIdx * 4);
        }
        else if (padDir == PAD_RIGHT)
        {
          subBlkMvPos = subBlkMvPos.offset(xBlkBoundIdx * 4, 0);
        }

        short reflistIdx[2] = { -1, -1 };
        Mv    subBlkMv[2];

        if (pcCurPic->cs->getMotionInfo(subBlkMvPos).isInter && !pcCurPic->cs->getMotionInfo(subBlkMvPos).isIBCmot)
        {
          reflistIdx[0] = pcCurPic->cs->getMotionInfo(subBlkMvPos).refIdx[REF_PIC_LIST_0];
          reflistIdx[1] = pcCurPic->cs->getMotionInfo(subBlkMvPos).refIdx[REF_PIC_LIST_1];
          subBlkMv[0]   = pcCurPic->cs->getMotionInfo(subBlkMvPos).mv[REF_PIC_LIST_0];
          subBlkMv[1]   = pcCurPic->cs->getMotionInfo(subBlkMvPos).mv[REF_PIC_LIST_1];
        }
        int useList = -1;
        if (reflistIdx[0] >= 0 && reflistIdx[1] >= 0)
        {
          CHECK(CU::isIBC(*blkDataTmp->cu), "this is not possible");
          if (padDir == PAD_TOP)
          {
            useList = (subBlkMv[0].getVer() > subBlkMv[1].getVer()) ? 0 : 1;
          }
          else if (padDir == PAD_BOTTEM)
          {
            useList = (subBlkMv[0].getVer() <= subBlkMv[1].getVer()) ? 0 : 1;
          }
          else if (padDir == PAD_LEFT)
          {
            useList = (subBlkMv[0].getHor() > subBlkMv[1].getHor()) ? 0 : 1;
          }
          else
          {
            useList = (subBlkMv[0].getHor() <= subBlkMv[1].getHor()) ? 0 : 1;
          }
        }
        else
        {
          useList = (reflistIdx[0] >= 0) ? 0 : 1;
        }
        reflistIdx[1 - useList] = -1;
        int validPadSize        = 0;
        if (reflistIdx[useList] >= 0)
        {
          int      iMVBitShift = MV_FRACTIONAL_BITS_INTERNAL;
          MvField  tempBiMvFieldAddOffset[2];
          Mv       mvAddOffset;
          Position subBlkMCPos = subBlkPos, mcBlksize;
          bool isRefScaled = pcCurPic->cs->slice->getRefPic(RefPicList(useList), reflistIdx[useList])->isRefScaled(pcCurPic->cs->sps, pcCurPic->cs->pps);
          const ScalingRatio scalingRatio = pcCurPic->cs->slice->getScalingRatio(RefPicList(useList), reflistIdx[useList]);
          const int posShift = ScalingRatio::BITS - 4;
          const uint32_t scaleX = ::getComponentScaleX(COMPONENT_Y, m_currChromaFormat);
          const uint32_t scaleY = ::getComponentScaleY(COMPONENT_Y, m_currChromaFormat);
          int64_t rightShiftX = posShift + 8 + scaleX - MV_FRACTIONAL_BITS_INTERNAL;
          int64_t rightShiftY = posShift + 8 + scaleY - MV_FRACTIONAL_BITS_INTERNAL;
          int64_t offsetX = ((int64_t)1) << (rightShiftX - 1);
          int64_t offsetY = ((int64_t)1) << (rightShiftY - 1);
          if (padDir == PAD_TOP)
          {
            mvAddOffset.set(0, -ctuSize << iMVBitShift);
            validPadSize = (((subBlkMv[useList].getVer() >> iMVBitShift) + 3) >> 2) << 2;
            if (isRefScaled)
            {
              validPadSize = ((((int32_t)(((int64_t)subBlkMv[useList].getVer() * (int64_t)scalingRatio.y + offsetY) >> rightShiftY) >> MV_FRACTIONAL_BITS_INTERNAL) + 3) >> 2) << 2;
            }
            if (subBlkMv[useList].getVer() > 0
                && !slice.getRefPic((useList == 1) ? REF_PIC_LIST_1 : REF_PIC_LIST_0, reflistIdx[useList])->unscaledPic->cs->slice->isIntra()
                && slice.getTLayer() >= PAD_MORE_TL)
            {
                validPadSize = std::max(validPadSize, 4);
            }

            validPadSize = std::max(validPadSize, 0);
            validPadSize = std::min(validPadSize, MC_PAD_SIZE);
            mcBlksize    = mcBlksize.offset(4, validPadSize);
            subBlkMCPos  = subBlkMCPos.offset(0, (ctuSize - validPadSize));
          }
          else if (padDir == PAD_BOTTEM)
          {
            mvAddOffset.set(0, ((yBlkBoundIdx + 1) * 4) << iMVBitShift);
            validPadSize = (((-subBlkMv[useList].getVer() >> iMVBitShift) + 3) >> 2) << 2;
            if (isRefScaled)
            {
              validPadSize = ((((int32_t)(((int64_t)(0 - subBlkMv[useList].getVer()) * (int64_t)scalingRatio.y + offsetY) >> rightShiftY) >> MV_FRACTIONAL_BITS_INTERNAL) + 3) >> 2) << 2;
            }
            if (subBlkMv[useList].getVer() < 0
                && !slice.getRefPic((useList == 1) ? REF_PIC_LIST_1 : REF_PIC_LIST_0, reflistIdx[useList])->unscaledPic->cs->slice->isIntra()
                && slice.getTLayer() >= PAD_MORE_TL)
            {
                validPadSize = std::max(validPadSize, 4);
            }

            validPadSize = std::max(validPadSize, 0);
            validPadSize = std::min(validPadSize, MC_PAD_SIZE);
            mcBlksize    = mcBlksize.offset(4, validPadSize);
          }
          else if (padDir == PAD_LEFT)
          {
            mvAddOffset.set(-ctuSize << iMVBitShift, 0);
            validPadSize = (((subBlkMv[useList].getHor() >> iMVBitShift) + 3) >> 2) << 2;
            if (isRefScaled)
            {
              validPadSize = ((((int32_t)(((int64_t)subBlkMv[useList].getHor() * (int64_t)scalingRatio.x + offsetX) >> rightShiftX) >> MV_FRACTIONAL_BITS_INTERNAL) + 3) >> 2) << 2;
            }
            if (subBlkMv[useList].getHor() > 0
                && !slice.getRefPic((useList == 1) ? REF_PIC_LIST_1 : REF_PIC_LIST_0, reflistIdx[useList])->unscaledPic->cs->slice->isIntra()
                && slice.getTLayer() >= PAD_MORE_TL)
            {
                validPadSize = std::max(validPadSize, 4);
            }

            validPadSize = std::max(validPadSize, 0);
            validPadSize = std::min(validPadSize, MC_PAD_SIZE);
            mcBlksize    = mcBlksize.offset(validPadSize, 4);
            subBlkMCPos  = subBlkMCPos.offset((ctuSize - validPadSize), 0);
          }
          else
          {
            mvAddOffset.set(((xBlkBoundIdx + 1) * 4) << iMVBitShift, 0);
            validPadSize = (((-subBlkMv[useList].getHor() >> iMVBitShift) + 3) >> 2) << 2;
            if (isRefScaled)
            {
              validPadSize = ((((int32_t)(((int64_t)(0 - subBlkMv[useList].getHor()) * (int64_t)scalingRatio.x + offsetX) >> rightShiftX) >> MV_FRACTIONAL_BITS_INTERNAL) + 3) >> 2) << 2;
            }
            if (subBlkMv[useList].getHor() < 0
                && !slice.getRefPic((useList == 1) ? REF_PIC_LIST_1 : REF_PIC_LIST_0, reflistIdx[useList])->unscaledPic->cs->slice->isIntra()
                && slice.getTLayer() >= PAD_MORE_TL)
            {
                validPadSize = std::max(validPadSize, 4);
            }

            validPadSize = std::max(validPadSize, 0);
            validPadSize = std::min(validPadSize, MC_PAD_SIZE);
            mcBlksize    = mcBlksize.offset(validPadSize, 4);
          }

          tempBiMvFieldAddOffset[useList].mv     = mvAddOffset + subBlkMv[useList];
          tempBiMvFieldAddOffset[useList].refIdx = (int8_t) (reflistIdx[useList]);
          if (reflistIdx[1 - useList] >= 0)
          {
            tempBiMvFieldAddOffset[1 - useList].mv     = mvAddOffset + subBlkMv[1 - useList];
            tempBiMvFieldAddOffset[1 - useList].refIdx = (int8_t) reflistIdx[1 - useList];
          }

          if (validPadSize > 0)
          {
            // start to predict the DC compensate area
            const Size     blkSizeCurBuff = Size(4, 4);
            const Area     blkAreaCurBuff = Area(Position(), blkSizeCurBuff);
            const UnitArea blkUnitCurAreaBuff(slice.getSPS()->getChromaFormatIdc(), blkAreaCurBuff);
            int            CompDiff[3] = { 0, 0, 0 };
            for (int chan = 0; chan <= maxCh; chan++)
            {
              Position curposition(subBlkMvPos.getX() >> getComponentScaleX(ComponentID(chan), ChromaFormat::_420),
                                   subBlkMvPos.getY() >> getComponentScaleY(ComponentID(chan), ChromaFormat::_420));
              blkDataTmp->blocks[chan].pos().repositionTo(curposition);
              blkDataTmp->cu->blocks[chan].pos().repositionTo(curposition);
            }
            PelUnitBuf     pcYuvPred   = pCurBuffYUV->getBuf(blkUnitCurAreaBuff);
            PredictionUnit resizePu4X4 = *blkDataTmp;
            
            CHECK(pcYuvPred.Y().width != 4, "this is not possible");
            CHECK(pcYuvPred.Y().height != 4, "this is not possible");
            resizePu4X4.UnitArea::operator=(
              UnitArea(blkDataTmp->chromaFormat, Area(blkDataTmp->lumaPos().x, blkDataTmp->lumaPos().y, 4, 4)));
            blkDataTmp->refIdx[useList]     = (int8_t) reflistIdx[useList];
            blkDataTmp->mv[useList]         = subBlkMv[useList];
            blkDataTmp->refIdx[1 - useList] = (int8_t) reflistIdx[1 - useList];
            blkDataTmp->mv[1 - useList]     = subBlkMv[1 - useList];
            blkDataTmp->interDir            = useList + 1;
            resizePu4X4                     = *blkDataTmp;
            xPredInterUni(resizePu4X4, RefPicList(useList), pcYuvPred, false, false, true, true);

            for (int chan = 0; chan <= maxCh; chan++)
            {
              const ComponentID ch = ComponentID(chan);

              Pel *piTxtRec = pcCurPic->getBuf(ch, PIC_RECONSTRUCTION)
                                .bufAt(subBlkMvPos.getX() >> getComponentScaleX(ComponentID(chan), ChromaFormat::_420),
                                       subBlkMvPos.getY() >> getComponentScaleY(ComponentID(chan), ChromaFormat::_420));
              const ptrdiff_t iStrideRec = pcCurPic->getBuf(ch, PIC_RECONSTRUCTION).stride;

              Pel *     piTxtBuff   = pCurBuffYUV->getBuf(blkUnitCurAreaBuff).bufs[ch].bufAt(0, 0);
              const ptrdiff_t iStrideBuff = pCurBuffYUV->getBuf(blkUnitCurAreaBuff).bufs[ch].stride;
              for (int idy = 0; idy < (4 >> getComponentScaleY(ComponentID(chan), ChromaFormat::_420)); idy++)
              {
                for (int idx = 0; idx < (4 >> getComponentScaleX(ComponentID(chan), ChromaFormat::_420)); idx++)
                {
                  CompDiff[chan] += (piTxtRec[idx] - piTxtBuff[idx]);
                }
                piTxtRec += iStrideRec;
                piTxtBuff += iStrideBuff;
              }
              CompDiff[chan] /= 16 >> getComponentScaleX(ComponentID(chan), ChromaFormat::_420)
                                >> getComponentScaleY(ComponentID(chan), ChromaFormat::_420);
            }
            // start to predict the padding area
            for (int chan = 0; chan <= maxCh; chan++)
            {
              Position curposition(subBlkMCPos.getX() >> getComponentScaleX(ComponentID(chan), ChromaFormat::_420),
                                   subBlkMCPos.getY() >> getComponentScaleY(ComponentID(chan), ChromaFormat::_420));
              blkDataTmp->blocks[chan].pos().repositionTo(curposition);
              blkDataTmp->cu->blocks[chan].pos().repositionTo(curposition);
            }
            Size           blkSizeConBuff = Size(mcBlksize.getX(), mcBlksize.getY());
            Area           blkAreaConBuff = Area(Position(), blkSizeConBuff);
            UnitArea       blkUnitConAreaBuff(slice.getSPS()->getChromaFormatIdc(), blkAreaConBuff);
            PelUnitBuf     pcYuvPad    = pPadYUVContainerDyn->getBuf(blkUnitConAreaBuff);
            PredictionUnit resizePuPad = *blkDataTmp;
            CHECK(pcYuvPad.Y().width != mcBlksize.getX(), "this is not possible");
            CHECK(pcYuvPad.Y().height != mcBlksize.getY(), "this is not possible");
            resizePuPad.UnitArea::operator=(
              UnitArea(blkDataTmp->chromaFormat,
                       Area(blkDataTmp->lumaPos().x, blkDataTmp->lumaPos().y, mcBlksize.getX(), mcBlksize.getY())));
            blkDataTmp->refIdx[useList]     = tempBiMvFieldAddOffset[useList].refIdx;
            blkDataTmp->mv[useList]         = tempBiMvFieldAddOffset[useList].mv;
            blkDataTmp->refIdx[1 - useList] = tempBiMvFieldAddOffset[1 - useList].refIdx;
            blkDataTmp->mv[1 - useList]     = tempBiMvFieldAddOffset[1 - useList].mv;
            blkDataTmp->interDir            = useList + 1;
            resizePuPad                     = *blkDataTmp;

            xPredInterUni(resizePuPad, RefPicList(useList), pcYuvPad, false, false, true, true);

            for (int chan = 0; chan <= maxCh; chan++)
            {
              const ComponentID ch = ComponentID(chan);
#if JVET_AJ0237_INTERNAL_12BIT
              const int maxValue = (1 << slice.getSPS()->getBitDepth(toChannelType(ch))) - 1;
#endif
              Pel *piTxtBuff =
                pPadBuffYUV->getBuf(blkUnitAreaBuff)
                  .bufs[ch]
                  .bufAt((subBlkMCPos - ctuPos).getX() >> getComponentScaleX(ComponentID(chan), ChromaFormat::_420),
                         (subBlkMCPos - ctuPos).getY() >> getComponentScaleY(ComponentID(chan), ChromaFormat::_420));
              const ptrdiff_t iStrideBuff = pPadBuffYUV->getBuf(blkUnitAreaBuff).bufs[ch].stride;
              Pel *     piTmpBuff   = pPadYUVContainerDyn->getBuf(blkUnitConAreaBuff).bufs[ch].bufAt(0, 0);
              const ptrdiff_t iStrideTmp  = pPadYUVContainerDyn->getBuf(blkUnitConAreaBuff).bufs[ch].stride;

              for (int idy = 0; idy < mcBlksize.getY() >> getComponentScaleY(ComponentID(chan), ChromaFormat::_420);
                   idy++)
              {
                for (int idx = 0; idx < mcBlksize.getX() >> getComponentScaleX(ComponentID(chan), ChromaFormat::_420);
                     idx++)
                {
                  piTxtBuff[idx] = piTmpBuff[idx];
                  piTxtBuff[idx] += CompDiff[chan];

                  piTxtBuff[idx] = (piTxtBuff[idx] < 0) ? 0 : piTxtBuff[idx];
#if JVET_AJ0237_INTERNAL_12BIT
                  piTxtBuff[idx] = (piTxtBuff[idx] > maxValue) ? maxValue : piTxtBuff[idx];
#else
                  piTxtBuff[idx] = (piTxtBuff[idx] > 1023) ? 1023 : piTxtBuff[idx];
#endif
                }
                piTxtBuff += iStrideBuff;
                piTmpBuff += iStrideTmp;
              }
            }
          }
        }

        for (int chan = 0; chan <= maxCh; chan++)
        {
          const ComponentID ch = ComponentID(chan);
          Position          subBlkRepSrcPos;
          Position          subBlkRepPos;
          Position          repBlkSize;

          const ptrdiff_t iStrideBuff = pPadBuffYUV->getBuf(blkUnitAreaBuff).bufs[ch].stride;
          ptrdiff_t       iStrideSrc;

          if (padDir == PAD_TOP)
          {
            repBlkSize     = repBlkSize.offset(4 >> getComponentScaleX(ch, ChromaFormat::_420),
                                               (ctuSize - validPadSize) >> getComponentScaleY(ch, ChromaFormat::_420));
            subBlkRepPos   = subBlkRepPos.offset(subBlkIdx * 4, 0);
            Pel *piTxtBuff = pPadBuffYUV->getBuf(blkUnitAreaBuff)
                               .bufs[ch]
                               .bufAt(subBlkRepPos.getX() >> getComponentScaleX(ch, ChromaFormat::_420),
                                      subBlkRepPos.getY() >> getComponentScaleY(ch, ChromaFormat::_420));
            Pel *piTxtSrc;
            if (validPadSize == 0)
            {
              subBlkRepSrcPos = subBlkRepSrcPos.offset(subBlkPos.getX(), subBlkPos.getY());
              piTxtSrc        = pcCurPic->getBuf(ch, PIC_RECONSTRUCTION)
                           .bufAt(subBlkRepSrcPos.getX() >> getComponentScaleX(ch, ChromaFormat::_420),
                                  subBlkRepSrcPos.getY() >> getComponentScaleY(ch, ChromaFormat::_420));
            }
            else
            {
              subBlkRepSrcPos = subBlkRepSrcPos.offset(subBlkIdx * 4, (ctuSize - validPadSize));
              piTxtSrc        = pPadBuffYUV->getBuf(blkUnitAreaBuff)
                           .bufs[ch]
                           .bufAt(subBlkRepSrcPos.getX() >> getComponentScaleX(ch, ChromaFormat::_420),
                                  subBlkRepSrcPos.getY() >> getComponentScaleY(ch, ChromaFormat::_420));
            }
            for (int idy = 0; idy < repBlkSize.getY(); idy++)
            {
              memcpy(piTxtBuff, piTxtSrc, sizeof(Pel) * repBlkSize.getX());
              piTxtBuff += iStrideBuff;
            }
          }
          else if (padDir == PAD_BOTTEM)
          {
            repBlkSize     = repBlkSize.offset(4 >> getComponentScaleX(ch, ChromaFormat::_420),
                                           (ctuSize - validPadSize) >> getComponentScaleY(ch, ChromaFormat::_420));
            subBlkRepPos   = subBlkRepPos.offset(subBlkIdx * 4, validPadSize);
            Pel *piTxtBuff = pPadBuffYUV->getBuf(blkUnitAreaBuff)
                               .bufs[ch]
                               .bufAt(subBlkRepPos.getX() >> getComponentScaleX(ch, ChromaFormat::_420),
                                      subBlkRepPos.getY() >> getComponentScaleY(ch, ChromaFormat::_420));
            Pel *piTxtSrc;
            if (validPadSize == 0)
            {
              subBlkRepSrcPos = subBlkRepSrcPos.offset(subBlkPos.getX(), iHeightFrm);
              piTxtSrc        = pcCurPic->getBuf(ch, PIC_RECONSTRUCTION)
                           .bufAt(subBlkRepSrcPos.getX() >> getComponentScaleX(ch, ChromaFormat::_420),
                                  (subBlkRepSrcPos.getY() >> getComponentScaleY(ch, ChromaFormat::_420)) - 1);
            }
            else
            {
              subBlkRepSrcPos = subBlkRepSrcPos.offset(subBlkIdx * 4, validPadSize);
              piTxtSrc        = pPadBuffYUV->getBuf(blkUnitAreaBuff)
                           .bufs[ch]
                           .bufAt(subBlkRepSrcPos.getX() >> getComponentScaleX(ch, ChromaFormat::_420),
                                  (subBlkRepSrcPos.getY() >> getComponentScaleY(ch, ChromaFormat::_420)) - 1);
            }
            for (int idy = 0; idy < repBlkSize.getY(); idy++)
            {
              memcpy(piTxtBuff, piTxtSrc, sizeof(Pel) * repBlkSize.getX());
              piTxtBuff += iStrideBuff;
            }
          }
          else if (padDir == PAD_LEFT)
          {
            repBlkSize     = repBlkSize.offset((ctuSize - validPadSize) >> getComponentScaleX(ch, ChromaFormat::_420),
                                           4 >> getComponentScaleY(ch, ChromaFormat::_420));
            subBlkRepPos   = subBlkRepPos.offset(0, subBlkIdx * 4);
            Pel *piTxtBuff = pPadBuffYUV->getBuf(blkUnitAreaBuff)
                               .bufs[ch]
                               .bufAt(subBlkRepPos.getX() >> getComponentScaleX(ch, ChromaFormat::_420),
                                      subBlkRepPos.getY() >> getComponentScaleY(ch, ChromaFormat::_420));
            Pel *piTxtSrc;
            if (validPadSize == 0)
            {
              subBlkRepSrcPos = subBlkRepSrcPos.offset(subBlkPos.getX(), subBlkPos.getY());
              piTxtSrc        = pcCurPic->getBuf(ch, PIC_RECONSTRUCTION)
                           .bufAt(subBlkRepSrcPos.getX() >> getComponentScaleX(ch, ChromaFormat::_420),
                                  subBlkRepSrcPos.getY() >> getComponentScaleY(ch, ChromaFormat::_420));
              iStrideSrc = pcCurPic->getBuf(ch, PIC_RECONSTRUCTION).stride;
            }
            else
            {
              subBlkRepSrcPos = subBlkRepSrcPos.offset((ctuSize - validPadSize), subBlkIdx * 4);
              piTxtSrc        = pPadBuffYUV->getBuf(blkUnitAreaBuff)
                           .bufs[ch]
                           .bufAt(subBlkRepSrcPos.getX() >> getComponentScaleX(ch, ChromaFormat::_420),
                                  subBlkRepSrcPos.getY() >> getComponentScaleY(ch, ChromaFormat::_420));
              iStrideSrc = pPadBuffYUV->getBuf(blkUnitAreaBuff).bufs[ch].stride;
            }
            for (int idy = 0; idy < repBlkSize.getY(); idy++)
            {
              for (int idx = 0; idx < repBlkSize.getX(); idx++)
              {
                piTxtBuff[idx] = piTxtSrc[0];
              }
              piTxtBuff += iStrideBuff;
              piTxtSrc += iStrideSrc;
            }
          }
          else
          {
            subBlkRepPos   = subBlkRepPos.offset(validPadSize, subBlkIdx * 4);
            Pel *piTxtBuff = pPadBuffYUV->getBuf(blkUnitAreaBuff)
                               .bufs[ch]
                               .bufAt(subBlkRepPos.getX() >> getComponentScaleX(ch, ChromaFormat::_420),
                                      subBlkRepPos.getY() >> getComponentScaleY(ch, ChromaFormat::_420));
            repBlkSize = repBlkSize.offset((ctuSize - validPadSize) >> getComponentScaleX(ch, ChromaFormat::_420),
                                           4 >> getComponentScaleY(ch, ChromaFormat::_420));
            Pel *piTxtSrc;
            if (validPadSize == 0)
            {
              subBlkRepSrcPos = subBlkRepSrcPos.offset(iWidthFrm, subBlkPos.getY());
              piTxtSrc        = pcCurPic->getBuf(ch, PIC_RECONSTRUCTION)
                           .bufAt((subBlkRepSrcPos.getX() >> getComponentScaleX(ch, ChromaFormat::_420)) - 1,
                                  subBlkRepSrcPos.getY() >> getComponentScaleY(ch, ChromaFormat::_420));
              iStrideSrc = pcCurPic->getBuf(ch, PIC_RECONSTRUCTION).stride;
            }
            else
            {
              subBlkRepSrcPos = subBlkRepSrcPos.offset(validPadSize, subBlkIdx * 4);
              piTxtSrc        = pPadBuffYUV->getBuf(blkUnitAreaBuff)
                           .bufs[ch]
                           .bufAt((subBlkRepSrcPos.getX() >> getComponentScaleX(ch, ChromaFormat::_420)) - 1,
                                  subBlkRepSrcPos.getY() >> getComponentScaleY(ch, ChromaFormat::_420));
              iStrideSrc = pPadBuffYUV->getBuf(blkUnitAreaBuff).bufs[ch].stride;
            }
            for (int idy = 0; idy < repBlkSize.getY(); idy++)
            {
              for (int idx = 0; idx < repBlkSize.getX(); idx++)
              {
                piTxtBuff[idx] = piTxtSrc[0];
              }
              piTxtBuff += iStrideBuff;
              piTxtSrc += iStrideSrc;
            }
          }
        }
      }
      // Copy MC results from Buffer to Rec
      for (int chan = 0; chan <= maxCh; chan++)
      {
        const ComponentID ch       = ComponentID(chan);
        Pel *             piTxtRec = pcCurPic->getBuf(ch, PIC_RECONSTRUCTION)
                          .bufAt(ctuPos.getX() >> getComponentScaleX(ch, ChromaFormat::_420),
                                 ctuPos.getY() >> getComponentScaleY(ch, ChromaFormat::_420));
        const ptrdiff_t iStrideRec  = pcCurPic->getBuf(ch, PIC_RECONSTRUCTION).stride;
        Pel *     piTxtBuff   = pPadBuffYUV->getBuf(blkUnitAreaBuff).bufs[ch].bufAt(0, 0);
        const ptrdiff_t iStrideBuff = pPadBuffYUV->getBuf(blkUnitAreaBuff).bufs[ch].stride;
        int       iWidthBuff, iHeightBuff;
        if (padDir == PAD_TOP || padDir == PAD_BOTTEM)
        {
          iWidthBuff  = (maxIdxSubBlkPlus1 * 4) >> getComponentScaleX(ch, ChromaFormat::_420);
          iHeightBuff = ctuSize >> getComponentScaleY(ch, ChromaFormat::_420);
        }
        else
        {
          iWidthBuff  = ctuSize >> getComponentScaleX(ch, ChromaFormat::_420);
          iHeightBuff = (maxIdxSubBlkPlus1 * 4) >> getComponentScaleY(ch, ChromaFormat::_420);
        }

        const int blkSize = (4 >> getComponentScaleX(ch, ChromaFormat::_420));
        if (padDir == PAD_TOP)
        {
          piTxtRec -= iStrideRec * iHeightBuff;
        }
        else if (padDir == PAD_BOTTEM)
        {
          piTxtRec += iStrideRec * (yBlkBoundIdx + 1) * blkSize;
        }
        else if (padDir == PAD_LEFT)
        {
          piTxtRec -= iWidthBuff;
        }
        else
        {
          piTxtRec += (xBlkBoundIdx + 1) * blkSize;
        }

        for (int idy = -iHeightBuff; idy < 0; idy++)
        {
          memcpy(piTxtRec, piTxtBuff, sizeof(Pel) * iWidthBuff);
          piTxtBuff += iStrideBuff;
          piTxtRec += iStrideRec;
        }
      }
    }
  }

  void InterPrediction::mcFramePadRepExt(Picture *pcCurPic, Slice &slice)
  {
    int maxCh = pcCurPic->chromaFormat == ChromaFormat::_400 ? 0 : 2;
    for (int chan = 0; chan <= maxCh; chan++)
    {
      const ComponentID ch         = ComponentID(chan);
      Pel *             piTxtRec   = pcCurPic->getBuf(ch, PIC_RECONSTRUCTION).bufAt(0, 0);
      const ptrdiff_t         iStrideRec = pcCurPic->getBuf(ch, PIC_RECONSTRUCTION).stride;
      const int iWidthFrm = slice.getPPS()->getPicWidthInLumaSamples() >> getComponentScaleX(ch, ChromaFormat::_420);
      const int iHeightFrm = slice.getPPS()->getPicHeightInLumaSamples() >> getComponentScaleY(ch, ChromaFormat::_420);
      int       ctuSize     = slice.getSPS()->getMaxCUWidth() >> getComponentScaleX(ch, ChromaFormat::_420);
      int       extPadSizeX = (pcCurPic->margin - slice.getSPS()->getMaxCUWidth()) >> getComponentScaleX(ch, ChromaFormat::_420);
      int       extPadSizeY = (pcCurPic->margin - slice.getSPS()->getMaxCUWidth()) >> getComponentScaleY(ch, ChromaFormat::_420);
      // left and right

      piTxtRec -= ctuSize * iStrideRec;
      for (int idy = -ctuSize; idy < iHeightFrm + ctuSize; idy++)
      {
        for (int idx = -(ctuSize + extPadSizeX); idx < -ctuSize; idx++)
        {
          piTxtRec[idx] = piTxtRec[-ctuSize];
        }
        for (int idx = iWidthFrm + ctuSize; idx < iWidthFrm + ctuSize + extPadSizeX; idx++)
        {
          piTxtRec[idx] = piTxtRec[iWidthFrm + ctuSize - 1];
        }
        piTxtRec += iStrideRec;
      }

      // Top
      Pel *piTxtRecSrc;
      piTxtRec = pcCurPic->getBuf(ch, PIC_RECONSTRUCTION).bufAt(0, 0);
      piTxtRec -= (ctuSize + extPadSizeX);
      piTxtRecSrc = piTxtRec;
      for (int idy = 0; idy < ctuSize; idy++)
      {
        piTxtRec -= iStrideRec;
        memcpy(piTxtRec, piTxtRecSrc, sizeof(Pel) * (ctuSize + extPadSizeX));
        memcpy(piTxtRec + (ctuSize + extPadSizeX + iWidthFrm), piTxtRecSrc + (ctuSize + extPadSizeX + iWidthFrm),
               sizeof(Pel) * (ctuSize + extPadSizeX));
      }
      piTxtRecSrc -= ctuSize * iStrideRec;
      for (int idy = 0; idy < extPadSizeY; idy++)
      {
        piTxtRec -= iStrideRec;
        memcpy(piTxtRec, piTxtRecSrc, sizeof(Pel) * (((ctuSize + extPadSizeX) << 1) + iWidthFrm));
      }
      // Bottem
      piTxtRec = pcCurPic->getBuf(ch, PIC_RECONSTRUCTION).bufAt(0, 0);
      piTxtRec -= (ctuSize + extPadSizeX);
      piTxtRec += (iHeightFrm - 1) * iStrideRec;
      piTxtRecSrc = piTxtRec;
      for (int idy = 0; idy < ctuSize; idy++)
      {
        piTxtRec += iStrideRec;
        memcpy(piTxtRec, piTxtRecSrc, sizeof(Pel) * (ctuSize + extPadSizeX));
        memcpy(piTxtRec + (ctuSize + extPadSizeX + iWidthFrm), piTxtRecSrc + (ctuSize + extPadSizeX + iWidthFrm),
               sizeof(Pel) * (ctuSize + extPadSizeX));
      }
      piTxtRecSrc += ctuSize * iStrideRec;
      for (int idy = 0; idy < extPadSizeY; idy++)
      {
        piTxtRec += iStrideRec;
        memcpy(piTxtRec, piTxtRecSrc, sizeof(Pel) * (((ctuSize + extPadSizeX) << 1) + iWidthFrm));
      }
    }
  }
#endif
#if ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
template <bool isLog2Lambda>
Distortion InterTM::Lib::getTMMvCost(const Mv& mvStart, const Mv& mvCur, int searchRangeInFullPel, int lambda)
{
  int searchRange = searchRangeInFullPel << MV_FRACTIONAL_BITS_INTERNAL;
  int absDiffHor = abs(mvCur.getHor() - mvStart.getHor());
  int absDiffVer = abs(mvCur.getVer() - mvStart.getVer());
  if (absDiffHor <= searchRange && absDiffVer <= searchRange)
  {
    if (isLog2Lambda)
    {
      return ((absDiffHor + absDiffVer) << lambda) >> MV_FRACTIONAL_BITS_DIFF;
    }
    else
    {
      return ((absDiffHor + absDiffVer) * lambda) >> MV_FRACTIONAL_BITS_DIFF;
    }
  }
  return std::numeric_limits<Distortion>::max();
}

int InterTM::Lib::getDeltaMean(const PelBuf& bufCur, const PelBuf& bufRef, const int rowSubShift, const int bd)
{
  int64_t deltaSum = g_pelBufOP.getSumOfDifference(bufCur.buf, bufCur.stride, bufRef.buf, bufRef.stride, bufCur.width, bufCur.height, rowSubShift, bd);
  return int(deltaSum / (int64_t)bufCur.area());
}

uint32_t InterTM::Lib::getTMMvdThreshold(const PredictionUnit& pu)
{
  uint32_t numPixels = pu.lumaSize().area();
  if (numPixels < 64)
  {
    return 1 << MV_FRACTIONAL_BITS_INTERNAL;
  }
  else if (numPixels < 256)
  {
    return 2 << MV_FRACTIONAL_BITS_INTERNAL;
  }
  else
  {
    return 4 << MV_FRACTIONAL_BITS_INTERNAL;
  }
}

void InterTM::Lib::saveMotionFromPu(const PredictionUnit& pu, MergeCtx& dst, int dstIdx)
{
  dst.interDirNeighbours[dstIdx] = pu.interDir;
  dst.bcwIdx            [dstIdx] = pu.cu->bcwIdx;  // Bcw may change, because bi may be reduced to uni by deriveTMMv(pu)

  for (int r = 0; r < 2; ++r)
  {
    if (pu.interDir & (r + 1))
    {
      dst.mvFieldNeighbours[dstIdx][r].setMvField(pu.mv[r], pu.refIdx[r]);
    }
    else
    {
      dst.mvFieldNeighbours[dstIdx][r].mv.setZero();
      dst.mvFieldNeighbours[dstIdx][r].refIdx = NOT_VALID;
    }
  }
}

const Picture* InterTM::Lib::getRefPic(const PredictionUnit& pu, RefPicList eRefList, int refIdx)
{
  if (CU::isIBC(*pu.cu))
  {
    return pu.cu->slice->getPic();
  }

  if (refIdx < 0 || refIdx >= pu.cu->slice->getNumRefIdx(eRefList))
  {
    return nullptr;
  }

  if (pu.cs->sps->getRprEnabledFlag() && pu.cu->slice->getRefPic(eRefList, refIdx)->isRefScaled(pu.cs->sps, pu.cs->pps))
  {
    return nullptr;
  }
  return pu.cu->slice->getRefPic(eRefList, refIdx)->unscaledPic;
}

#if MULTI_PASS_DMVR
namespace InterTM
{
  namespace Lib
  {
    Distortion tmCostArray[9];
  }
}

template <InterTM::SearchPattern searchPattern>
void InterTM::Lib
            ::nextTmCostAarray(int bestDirect, Distortion* costLog)
{
  if (searchPattern == SearchPattern::CROSS_4PT)
  {
    CHECKD(bestDirect < 0 || bestDirect > 3, "Error: Unknown bestDirect in TM cross search");

    int prevCenter      = (bestDirect + 2) & 0x3;
    costLog[prevCenter] = costLog[4];
    costLog[4]          = costLog[bestDirect];

    for (int offset = 1; offset < 4; ++offset)
    {
      costLog[(prevCenter + offset + 4) & 0x3] = std::numeric_limits<Distortion>::max();
    }
  }
}

template <InterTM::SearchPattern searchPattern>
void InterTM::Lib::deriveCostBasedMv(Mv& mv, Distortion minCost, Distortion* costLog)
{
  if (minCost == 0)
  {
    return;
  }

  if (searchPattern == SearchPattern::CROSS_4PT)
  {
    deriveCostBasedOffset(mv.hor, costLog[3], costLog[4], costLog[1], 0);
    deriveCostBasedOffset(mv.ver, costLog[2], costLog[4], costLog[0], 0);
  }
  else
  {
    CHECKD(true, "Unknown search method for TM");
  }
}

void InterTM::Lib::deriveCostBasedOffset(int& mvComp, Distortion costLorA, Distortion costCenter, Distortion costRorB, int log2StepSize)
{
  if (costLorA == std::numeric_limits<Distortion>::max() || costRorB == std::numeric_limits<Distortion>::max() || (costCenter > costLorA || costCenter > costRorB))
  {
    return;
  }

  const int extraMvFracBit = MV_FRACTIONAL_BITS_INTERNAL - 1;

  int64_t numerator   = (int64_t)(costLorA - costRorB);
  int64_t denominator = (int64_t)((costLorA + costRorB - (costCenter << 1)) << 1);
  
  if (denominator != 0)
  {
    if (costCenter != costLorA && costCenter != costRorB)
    {
      if (extraMvFracBit > 1 || log2StepSize > 1)
      {
        mvComp += binaryDivision(numerator, denominator, extraMvFracBit + log2StepSize);
      }
    }
    else
    {
      const int off = 1 << (extraMvFracBit - 1);
      mvComp += ((costCenter == costLorA ? -off : off) << log2StepSize);
    }
  }
}

int InterTM::Lib::binaryDivision(int64_t numerator, int64_t denominator, int fracBits)
{
  if (fracBits < 2) // Because the result of division is assumed to be less than 0.5
  {
    return 0;
  }

  int sign = 0;
  if (numerator < 0)
  {
    sign = 1;
    numerator = -numerator;
  }

  numerator   <<=  fracBits;
  denominator <<= (fracBits - 2); // This "-2" is by the assumption that the result of division is always less than 0.5

  int quotient = 0;
  for (int binIdx = 0; binIdx < fracBits - 2; ++binIdx)
  {
    if (numerator >= denominator)
    {
      numerator -= denominator;
      ++quotient;
    }
    quotient    <<= 1;
    denominator >>= 1;
  }

  if (numerator >= denominator)
  {
    ++quotient;
  }

  return sign ? -quotient : quotient;
}
#endif // #if MULTI_PASS_DMVR
#endif // #if ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS

#if ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
template <int tplSize, int sr>
void InterTM::TplMatchingCtrl<tplSize, sr>
            ::InterPredResources
            ::set(InterPrediction* interPred)
{
  m_pcReshape    = interPred->m_pcReshape;
  m_pcRdCost     = interPred->m_pcRdCost;
  m_if           = &interPred->m_if;
  m_ifBuf        = interPred->m_filteredBlockTmp[0][0];
  m_preFillBufA  = interPred->m_filteredBlock[3][1][0];
  m_preFillBufL  = interPred->m_filteredBlock[3][0][0];

  m_curTplBuf  [0] = interPred->m_pcTplBuffers[0];
  m_curTplBuf  [1] = interPred->m_pcTplBuffers[1];
  m_refTplBuf  [0] = interPred->m_pcTplBuffers[2];
  m_refTplBuf  [1] = interPred->m_pcTplBuffers[3];
}

template <int tplSize, int sr>
InterTM::TplMatchingCtrl<tplSize, sr>
       ::TplMatchingCtrl(const PredictionUnit&     pu,
                               InterPrediction*    interPred,
                               bool*               curTplFilled,
                         const ComponentID         compID,
                         const bool                useWeight,
                         const int                 maxSearchRounds,
                         const RefPicList          eRefList,
                         const int                 refIdx,
                         const Mv&                 mvStart,
                         const MvField*            otherRefListMvf,
                         const Distortion          curBestCost
)
: m_cu              (pu.cu)
, m_pu              (&pu)
, m_interPred       (interPred)
, m_mvStart         (mvStart)
, m_mvFinal         (mvStart)
, m_minCost         (curBestCost)
, m_useWeight       (useWeight)
, m_maxSearchRounds (maxSearchRounds)
, m_compID          (compID)
, m_useAbove        (false)
, m_useLeft         (false)
, m_curTplPoluted   (false)
{
  m_refPic = Lib::getRefPic(*m_pu, eRefList, refIdx);
  if (m_refPic == nullptr)
  {
    return;
  }

  // Bridge interPred resources
  m_interRes.set(m_interPred);

  // Initialization
  bool tplAvalableAbove = xFindCurTemplate<true >();
  bool tplAvalableLeft  = xFindCurTemplate<false>();

  m_curTplAbove = PelBuf(tplAvalableAbove ? m_interRes.m_curTplBuf[1] : nullptr, pu.lwidth(), tplSize );
  m_curTplLeft  = PelBuf(tplAvalableLeft  ? m_interRes.m_curTplBuf[0] : nullptr, tplSize, pu.lheight());
  m_refTplAbove = PelBuf(tplAvalableAbove ? m_interRes.m_refTplBuf[1] : nullptr, m_curTplAbove        );
  m_refTplLeft  = PelBuf(tplAvalableLeft  ? m_interRes.m_refTplBuf[0] : nullptr, m_curTplLeft         );
  if (curTplFilled == nullptr || !*curTplFilled)
  {
    xFillCurTemplate<true >(m_interRes.m_curTplBuf[1]);
    xFillCurTemplate<false>(m_interRes.m_curTplBuf[0]);
    if (curTplFilled != nullptr)
    {
      *curTplFilled = true;
    }
  }

  setUseAboveFlag(tplAvalableAbove);
  setUseLeftFlag (tplAvalableLeft);
  m_mvInvalid = otherRefListMvf != nullptr && m_refPic->getPOC() == Lib::getRefPic(*m_pu, eRefList, refIdx)->getPOC() ? &otherRefListMvf->mv : nullptr; // to avoid finding the same mv as otherMvf's
#if JVET_X0056_DMVD_EARLY_TERMINATION
  m_earlyTerminateTh = tplSize * ((tplAvalableAbove ? m_pu->lwidth() : 0) + (tplAvalableLeft ? m_pu->lheight() : 0));
#endif

  // Pre-interpolate samples on search area (note: this is non-normative speedup which performs only when mv search, e.g., maxSearchRounds > 0, is requested)
  bool prefillRefSr = maxSearchRounds > 0;
  m_refSrAbove.buf = nullptr;
  m_refSrLeft.buf  = nullptr;
  if (prefillRefSr)
  {
    if (tplAvalableAbove)
    {
      int srWidth    = m_curTplAbove.width  + 2 * sr;
      int srHeight   = m_curTplAbove.height + 2 * sr;
      int srWidthExt = (((srWidth + 3) >> 2) << 2); // Note: make it be a multiple of 4, just for enabling SIMD non-normatively
      m_refSrAbove = PelBuf(m_interRes.m_preFillBufA, srWidthExt, srHeight);
      m_refSrAbove = xGetRefTemplate<true, true>(*m_pu, *m_refPic, mvStart, m_refSrAbove);
      m_refSrAbove = m_refSrAbove.subBuf(Position(sr, sr), m_curTplAbove);
    }

    if (tplAvalableLeft)
    {
       int srWidth    = m_curTplLeft.width  + 2 * sr;
       int srHeight   = m_curTplLeft.height + 2 * sr;
       int srWidthExt = (((srWidth + 3) >> 2) << 2); // Note: make it be a multiple of 4, just for enabling SIMD non-normatively
       m_refSrLeft  = PelBuf(m_interRes.m_preFillBufL, srWidthExt, srHeight);
       m_refSrLeft = xGetRefTemplate<false, true>(*m_pu, *m_refPic, mvStart, m_refSrLeft);
       m_refSrLeft = m_refSrLeft.subBuf(Position(sr, sr), m_curTplLeft);
    }
  }
}

template <int tplSize, int sr>
void InterTM::TplMatchingCtrl<tplSize, sr>
            ::deriveMvUni(RefPicList eRefList, int maxSearchRounds)
{
#if INTER_LIC || JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  static bool checkLicFlag = true;
  if (checkLicFlag && m_cu->licFlag)
  {
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    bool runDeriveMvUni = true;
    bool licParamExists = m_cu->geoFlag; // for merge modes that already have LIC param stored in cu by setMergeCtx
    if (licParamExists)
    {
      runDeriveMvUni = m_cu->licScale[eRefList][m_compID] != 0; // MV refinement can be skipped when LIC's scale is 0
      if (runDeriveMvUni)
      {
        inverseCurTemplateLIC(LIC_SHIFT, m_cu->licScale[eRefList][m_compID], m_cu->licOffset[eRefList][m_compID]);
      }
    }
#endif

    checkLicFlag = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    if (runDeriveMvUni)
#endif
    deriveMvUni(eRefList, maxSearchRounds);
    checkLicFlag = true;

#if INTER_LIC || JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    // Update template cost with LIC parameters
    int& shift  = m_interPred->m_shift [eRefList][m_compID];
    int& scale  = m_interPred->m_scale [eRefList][m_compID];
    int& offset = m_interPred->m_offset[eRefList][m_compID];
    getLICParamAndCost(eRefList, shift, scale, offset); // Update minCost and set derived LIC param to InterPrediction's local LIC parameter buffer
#endif
    return;
  }
#endif

  if (m_minCost == std::numeric_limits<Distortion>::max())
  {
    m_minCost = getTempMatchError(m_mvStart);
  }

  if (maxSearchRounds <= 0 || m_minCost == std::numeric_limits<Distortion>::max())
  {
    return;
  }

  int searchStepShift = (m_cu->imv == IMV_4PEL ? MV_FRACTIONAL_BITS_INTERNAL + 2 : MV_FRACTIONAL_BITS_INTERNAL);
  xRefineMvSearch<SearchPattern::DIAMOND_8PT>(m_mvFinal, maxSearchRounds, searchStepShift    );
  xRefineMvSearch<SearchPattern::CROSS_4PT  >(m_mvFinal,               1, searchStepShift    );
  xRefineMvSearch<SearchPattern::CROSS_4PT  >(m_mvFinal,               1, searchStepShift - 1);

#if MULTI_PASS_DMVR
#if JVET_AL0081_BDOF_LDB_MV_REFINE
  bool bypassDMVRrefine = PU::isBiPredFromSameDirUnEqDistPoc(*m_pu);
  if (m_pu->bdmvrRefine && !bypassDMVRrefine)
#else
  if (m_pu->bdmvrRefine)
#endif
  {
    if (m_pu->mergeFlag && m_cu->imv != IMV_HPEL) // note: IMV_HPEL is a must-have check to avoid disabling half-pel interpolation in MC
    {
      Lib::deriveCostBasedMv<SearchPattern::CROSS_4PT>(m_mvFinal, m_minCost, Lib::tmCostArray);
    }
    return;
  }
#endif
  xRefineMvSearch<SearchPattern::CROSS_4PT  >(m_mvFinal, 1, searchStepShift - 2);
  xRefineMvSearch<SearchPattern::CROSS_4PT  >(m_mvFinal, 1, searchStepShift - 3);
}

template <int tplSize, int sr>
void InterTM::TplMatchingCtrl<tplSize, sr>
            ::removeHighFreq(const Picture& otherRefPic, const Mv& otherRefMv, const uint8_t curRefBcwWeight, int shift, int scale, int offset)
{
  xRemoveHighFreq<true >(otherRefPic, otherRefMv, curRefBcwWeight, shift, scale, offset);
  xRemoveHighFreq<false>(otherRefPic, otherRefMv, curRefBcwWeight, shift, scale, offset);
}
template <int tplSize, int sr>
Distortion InterTM::TplMatchingCtrl<tplSize, sr>
                  ::getTempMatchError(const Mv& mv, int shift, int scale, int offset)
{
  if (!getTemplatePresentFlag())
  {
    return std::numeric_limits<Distortion>::max();
  }

  Distortion sumA = xGetTempMatchError<true >(mv, shift, scale, offset);
#if JVET_AC0104_IBC_BVD_PREDICTION
  if (sumA == std::numeric_limits<Distortion>::max())
  {
    return std::numeric_limits<Distortion>::max();
  }
#endif
  Distortion sumL = xGetTempMatchError<false>(mv, shift, scale, offset);
#if JVET_AC0104_IBC_BVD_PREDICTION
  if (sumL == std::numeric_limits<Distortion>::max())
  {
    return std::numeric_limits<Distortion>::max();
  }
#endif

  return sumA + sumL;
}

#if INTER_LIC
template <int tplSize, int sr>
void InterTM::TplMatchingCtrl<tplSize, sr>
            ::inverseCurTemplateLIC(int shift, int scale, int offset)
{
  CHECKD(scale == 0, "Scale cannot be zero");
  if (offset == 0 && scale == (1 << shift))
  {
    return;
  }
  m_curTplPoluted = true;

  //    cur - scale * pred / 32 - offset  =>  [ ( 32 * N/scale ) * cur / N + ( 32 * N/scale ) * (-offset) / N ] - pred = invScale * cur / N + invOffset - pred
  const int invShift  = 16;
        int invScale  = ((1 << (shift + invShift)) + (scale > 0 ? (scale >> 1) : -(scale >> 1))) / scale;
        int invOffset = ((-offset * invScale) + (1 << (invShift - 1))) >> invShift;

  for (int isLeftTpl = 0; isLeftTpl <= 1; ++isLeftTpl)
  {
    PelBuf& curTplBuf = isLeftTpl == 0 ? m_curTplAbove : m_curTplLeft;
    if (curTplBuf.buf != nullptr)
    {
      const ClpRng& clpRng = m_cu->cs->slice->clpRng(m_compID);
      curTplBuf.linearTransform(invScale, invShift, invOffset, false, clpRng);
    }
  }
}

template <int tplSize, int sr>
void InterTM::TplMatchingCtrl<tplSize, sr>
            ::getLICParamAndCost(RefPicList eRefList, int& shift, int& scale, int& offset)
{
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  bool licParamExists = m_cu->geoFlag;
#endif
  Mv mv = getFinalMv();

  // Derive LIC param
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  if (licParamExists)
  {
    shift  = LIC_SHIFT;
    scale  = m_cu->licScale [eRefList][m_compID];
    offset = m_cu->licOffset[eRefList][m_compID];
  }
  else
  {
#endif
  Pel* refLeftTemplate  = m_interPred->m_pcLICRefLeftTemplate [eRefList][m_compID];
  Pel* refAboveTemplate = m_interPred->m_pcLICRefAboveTemplate[eRefList][m_compID];
  Pel* recLeftTemplate  = m_interPred->m_pcLICRecLeftTemplate [m_compID];
  Pel* recAboveTemplate = m_interPred->m_pcLICRecAboveTemplate[m_compID];
  m_interPred->m_numTemplate[m_compID][0] = m_interPred->m_numTemplate[m_compID][1] = 0;

  clipMv(mv, m_pu->lumaPos(), m_pu->lumaSize(), *m_pu->cs->sps, *m_pu->cs->pps);
#if JVET_AF0190_RPR_TMP_REORDER_LIC
  CHECK(m_refPic.isRefScaled(m_cu->cs->sps, m_cu->cs->pps), "m_refPic.isRefScaled(m_cu->cs->sps, m_cu->cs->pps)");
#endif
  m_interPred->xGetSublkTemplate(*m_cu, m_compID, *m_refPic, mv, m_pu->blocks[m_compID].width, m_pu->blocks[m_compID].height, 0, 0, m_interPred->m_numTemplate[m_compID], refLeftTemplate, refAboveTemplate, recLeftTemplate, recAboveTemplate);
  m_interPred->m_fillLicTpl[m_compID] = true;
  m_interPred->xGetLICParamGeneral(*m_cu, m_compID, m_interPred->m_numTemplate[m_compID], refLeftTemplate, refAboveTemplate, recLeftTemplate, recAboveTemplate, shift, scale, offset);
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  }
#endif

  // Compute TM cost
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  if (licParamExists && scale != 0) // When scale!=0, current template has been modified by TplMatchingCtrl::inverseCurTemplateLIC, and thus cannot be used to compute LIC error if curTpl is not going to be re-filled
  {
    CHECKD(scale < 0, "Invalid scale of LIC");
    m_minCost = (m_minCost *    (scale) + ((Distortion)1 << (shift - 1))) >> shift;
    return;
  }
#endif

  m_minCost = getTempMatchError(mv, shift, scale, offset);
}
#endif // INTER_LIC

template <int tplSize, int sr>
template <bool trueAfalseL>
bool InterTM::TplMatchingCtrl<tplSize, sr>
            ::xFindCurTemplate()
{
  const Position          posOffset = trueAfalseL ? Position(0, -tplSize) : Position(-tplSize, 0);
  const CodingUnit* const cuNeigh   = m_cu->cs->getCU(m_pu->blocks[m_compID].pos().offset(posOffset), toChannelType(m_compID));

  if (cuNeigh == nullptr)
  {
    return false;
  }

  // Stay in reference region for IBC
  if( CU::isIBC(*m_cu) )
  {
    const int roiWidth     = trueAfalseL ? m_pu->lwidth()  : tplSize;
    const int roiHeight    = trueAfalseL ? tplSize         : m_pu->lheight();
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    const Mv  tempBv       = (trueAfalseL ? Mv(0, -(tplSize << MV_FRACTIONAL_BITS_INTERNAL)) : Mv(-(tplSize << MV_FRACTIONAL_BITS_INTERNAL), 0));
    if (PU::checkValidBv(*m_pu, m_compID, roiWidth, roiHeight, tempBv, true) != IBC_BV_VALID)
    {
      return false;
    }
#else
    const int cuPelX       = m_pu->lx();
    const int cuPelY       = m_pu->ly();
    const int picWidth     = m_pu->cs->slice->getPPS()->getPicWidthInLumaSamples();
    const int picHeight    = m_pu->cs->slice->getPPS()->getPicHeightInLumaSamples();
    const uint32_t ctuSize = m_pu->cs->slice->getSPS()->getMaxCUWidth();
    const Mv  tempBv       = trueAfalseL ? Mv(0, -tplSize) : Mv(-tplSize, 0);
    if (!PU::isValidBv(*m_pu, cuPelX, cuPelY, roiWidth, roiHeight, picWidth, picHeight, tempBv.getHor(), tempBv.getVer(), ctuSize))
    {
      return false;
    }
#endif
  }
  return true;
}

template <int tplSize, int sr>
template <bool trueAfalseL>
void InterTM::TplMatchingCtrl<tplSize, sr>
            ::xFillCurTemplate(Pel* tpl)
{
  if((trueAfalseL && !getAboveTplPresentFlag()) || (!trueAfalseL && !getLeftTplPresentFlag()))
  {
    return;
  }

  const Picture&  currPic   = *m_cu->cs->picture;
  const CPelBuf   recBuf    = currPic.getRecoBuf(currPic.blocks[m_compID]);
  const Position  recPos    = trueAfalseL ? Position(0, -tplSize) : Position(-tplSize, 0);
  const Pel*      rec       = recBuf.bufAt(m_pu->blocks[m_compID].pos().offset(recPos));
        Pel*      dst       = tpl;
  const Size      dstSize   = (trueAfalseL ? Size(m_pu->lwidth(), tplSize) : Size(tplSize, m_pu->lheight()));
  const ptrdiff_t recStride = recBuf.stride;
  const ptrdiff_t dstStride = dstSize.width;
  const int       bw        = static_cast<int>(dstSize.width);
  const int       bh        = static_cast<int>(dstSize.height);

  const bool useLUT = !CU::isIBC(*m_cu) && isLuma(m_compID) && m_cu->cs->picHeader->getLmcsEnabledFlag() && m_interRes.m_pcReshape->getCTUFlag();
  if(useLUT)
  {
    std::vector<Pel>& invLUT = m_interRes.m_pcReshape->getInvLUT();
    for (int h = 0; h < bh; h++)
    {
      for (int w = 0; w < bw; w++)
      {
        dst[w] = invLUT[rec[w]];
      }
      rec += recStride;
      dst += dstStride;
    }
  }
  else
  {
#if JVET_AC0104_IBC_BVD_PREDICTION && JVET_AA0070_RRIBC
    if (CU::isIBC(*m_cu) && m_cu->rribcFlipType == 2)
    {
      InterpolationFilter::filterReverseCopy<true >(m_cu->slice->clpRng(m_compID), rec, recStride, dst, dstStride, bw, bh);
    }
    else if (CU::isIBC(*m_cu) && m_cu->rribcFlipType == 1)
    {
      InterpolationFilter::filterReverseCopy<false>(m_cu->slice->clpRng(m_compID), rec, recStride, dst, dstStride, bw, bh);
    }
    else
#endif
    m_interRes.m_if->m_filterCopy[true][true](m_cu->slice->clpRng(m_compID), rec, recStride, dst, dstStride, bw, bh, false);
  }
}

template <int tplSize, int sr>
template <bool trueAfalseL, bool preFill>
bool InterTM::TplMatchingCtrl<tplSize, sr>
            ::xFindRefTemplate(Mv _mv)
{
  const bool useTpl = preFill
                    ? (trueAfalseL ? getAboveTplPresentFlag() : getLeftTplPresentFlag())
                    : (trueAfalseL ? getUseAboveFlag()        : getUseLeftFlag()       );
  if (!useTpl)
  {
    return false;
  }

  // Stay in reference region for IBC
  if( CU::isIBC(*m_cu) 
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    && !preFill
#endif
    )
  {
    Mv tempBv = trueAfalseL ? Mv(0, -tplSize) : Mv(-tplSize, 0);
#if JVET_AC0104_IBC_BVD_PREDICTION && JVET_AA0070_RRIBC
    if (m_cu->rribcFlipType == 1 && !trueAfalseL)
    {
      tempBv.set(m_pu->lwidth() + tplSize - 1, 0); //at least, template size should be available
    }
    else if(m_cu->rribcFlipType == 2 && trueAfalseL)
    {
      tempBv.set( 0, m_pu->lheight() + tplSize - 1 );
    }
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    tempBv <<= MV_FRACTIONAL_BITS_INTERNAL;
#else
    _mv.changePrecision(MvPrecision::INTERNAL, MvPrecision::ONE);
#endif
    tempBv += _mv;

    const int roiWidth     = trueAfalseL ? m_pu->lwidth() : tplSize;
    const int roiHeight    = trueAfalseL ? tplSize        : m_pu->lheight();
#if !JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    const int cuPelX       = m_pu->lx();
    const int cuPelY       = m_pu->ly();
    const int picWidth     = m_pu->cs->slice->getPPS()->getPicWidthInLumaSamples();
    const int picHeight    = m_pu->cs->slice->getPPS()->getPicHeightInLumaSamples();
    const uint32_t ctuSize = m_pu->cs->slice->getSPS()->getMaxCUWidth();
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    const int filterIdx    = (int)InterpolationFilter::Filter::BILINEAR;
    if (PU::checkValidBv(*m_pu, m_compID, roiWidth, roiHeight, tempBv, false, filterIdx, false, true) != IBC_BV_VALID)
#else
    if (!PU::isValidBv(*m_pu, cuPelX, cuPelY, roiWidth, roiHeight, picWidth, picHeight, tempBv.getHor(), tempBv.getVer(), ctuSize))
#endif
    {
      return false;
    }
  }

  return true;
}

template <int tplSize, int sr>
template <bool trueAfalseL, bool preFill>
PelBuf InterTM::TplMatchingCtrl<tplSize, sr>
              ::xGetRefTemplate(const PredictionUnit& curPu, const Picture& refPic, const Mv& _mv, PelBuf& dstBuf, int shift, int scale, int offset)
{
  if (!xFindRefTemplate<trueAfalseL, preFill>(_mv))
  {
    return PelBuf();
  }

  const ClpRng& clpRng = m_cu->slice->clpRng(m_compID);
  if (shift != MAX_INT && scale == 0)
  {
    dstBuf.linearTransform(0, 0, offset, true, clpRng);
    return dstBuf;
  }

  // read from pre-interpolated buffer
  PelBuf& refSrBuf = trueAfalseL ? m_refSrAbove : m_refSrLeft;
  if (!preFill && refPic.getPOC() == m_refPic->getPOC() && refSrBuf.buf != nullptr
#if !JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    && !CU::isIBC(*m_cu)
#endif
    )
  {
    Mv mvDiff = _mv - m_mvStart;
    if ((mvDiff.getAbsHor() & ((1 << MV_FRACTIONAL_BITS_INTERNAL) - 1)) == 0 && (mvDiff.getAbsVer() & ((1 << MV_FRACTIONAL_BITS_INTERNAL) - 1)) == 0)
    {
      mvDiff >>= MV_FRACTIONAL_BITS_INTERNAL;
      if (mvDiff.getAbsHor() <= sr && mvDiff.getAbsVer() <= sr)
      {
        PelBuf tmpBuf = refSrBuf.subBuf(Position(mvDiff.getHor(), mvDiff.getVer()), dstBuf);
        if (shift != MAX_INT)
        {
          dstBuf.copyFrom(tmpBuf);
          dstBuf.linearTransform(scale, shift, offset, true, clpRng);
          return dstBuf;
        }
        else
        {
          return tmpBuf;
        }
      }
    }
  }

  // Do interpolation on the fly
#if JVET_AC0104_IBC_BVD_PREDICTION && JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && JVET_AA0070_RRIBC
  Position blkPos  = trueAfalseL 
                   ? (m_cu->rribcFlipType == 2 ? Position(curPu.lx(), curPu.ly() + curPu.lheight()) : Position(curPu.lx(), curPu.ly() - tplSize))
                   : (m_cu->rribcFlipType == 1 ? Position(curPu.lx() + curPu.lwidth(), curPu.ly())  : Position(curPu.lx() - tplSize, curPu.ly()));
#else
  Position blkPos  = ( trueAfalseL ? Position(curPu.lx(), curPu.ly() - tplSize) : Position(curPu.lx() - tplSize, curPu.ly()) );
#endif
  Size     blkSize = Size(dstBuf.width, dstBuf.height);
  Mv       mv      = _mv - (preFill ? Mv(sr << MV_FRACTIONAL_BITS_INTERNAL, sr << MV_FRACTIONAL_BITS_INTERNAL) : Mv());

  bool wrapRef = false;
#if JVET_AC0104_IBC_BVD_PREDICTION
  if( !CU::isIBC(*m_cu) )
#endif
  {
    if ( m_cu->cs->pps->getWrapAroundEnabledFlag() )
    {
      wrapRef = wrapClipMv(mv, blkPos, blkSize, m_cu->cs->sps, m_cu->cs->pps);
    }
    else
    {
      clipMv( mv, blkPos, blkSize, *m_cu->cs->sps, *m_cu->cs->pps );
    }
  }

  const int lumaShift = 2 + MV_FRACTIONAL_BITS_DIFF;
  const int horShift  = (lumaShift + ::getComponentScaleX(m_compID, m_cu->chromaFormat));
  const int verShift  = (lumaShift + ::getComponentScaleY(m_compID, m_cu->chromaFormat));

  const int xInt  = mv.getHor() >> horShift;
  const int yInt  = mv.getVer() >> verShift;
  const int xFrac = mv.getHor() & ((1 << horShift) - 1);
  const int yFrac = mv.getVer() & ((1 << verShift) - 1);

  const CPelBuf   refBuf    = refPic.getRecoBuf(refPic.blocks[m_compID], wrapRef);
  const Pel*      ref       = refBuf.bufAt(blkPos.offset(xInt, yInt));
        Pel*      dst       = dstBuf.buf;
        ptrdiff_t refStride = refBuf.stride;
        ptrdiff_t dstStride = dstBuf.stride;
        int       bw = (int)blkSize.width;
        int       bh = (int)blkSize.height;
#if JVET_AC0104_IBC_BVD_PREDICTION && JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if (m_cu->cs->sps->getIBCFracFlag() && CU::isIBC(*m_cu)) // non-normative speed-up for IBC MC
  {
    bool isFracMv = m_compID == COMPONENT_Y ? mv.isFracMv() : mv.isFracMv<false>(m_cu->chromaFormat);
    if (!isFracMv)
    {
      PelBuf tmpBuf((Pel*)ref, refStride, blkSize.width, blkSize.height);
      if (shift != MAX_INT)
      {
        dstBuf.copyFrom(tmpBuf);
        dstBuf.linearTransform(scale, shift, offset, true, clpRng);
        return dstBuf;
      }
      else
      {
        return tmpBuf;
      }
    }
  }
#endif

  const auto nFilterIdx = InterpolationFilter::Filter::BILINEAR;
  if ( yFrac == 0 )
  {
    m_interRes.m_if->filterHor( m_compID, (Pel*) ref, refStride, dst, dstStride, bw, bh, xFrac, true, clpRng, nFilterIdx );
  }
  else if ( xFrac == 0 )
  {
    m_interRes.m_if->filterVer( m_compID, (Pel*) ref, refStride, dst, dstStride, bw, bh, yFrac, true, true, clpRng, nFilterIdx );
  }
  else
  {
    const int vFilterSize = NTAPS_BILINEAR;
    PelBuf tmpBuf = PelBuf(m_interRes.m_ifBuf, Size(bw, bh+vFilterSize-1));

    m_interRes.m_if->filterHor( m_compID, (Pel*)ref - ((vFilterSize>>1) -1)*refStride, refStride, tmpBuf.buf, tmpBuf.stride, bw, bh+vFilterSize-1, xFrac, false, clpRng, nFilterIdx );
    JVET_J0090_SET_CACHE_ENABLE( false );
    m_interRes.m_if->filterVer( m_compID, tmpBuf.buf + ((vFilterSize>>1) -1)*tmpBuf.stride, tmpBuf.stride, dst, dstStride, bw, bh, yFrac, false, true, clpRng, nFilterIdx );
    JVET_J0090_SET_CACHE_ENABLE( true );
  }

  if (shift != MAX_INT)
  {
    dstBuf.linearTransform(scale, shift, offset, true, clpRng);
  }
  return dstBuf;
}

template <int tplSize, int sr>
template <bool trueAfalseL>
void InterTM::TplMatchingCtrl<tplSize, sr>
            ::xRemoveHighFreq(const Picture& otherRefPic, const Mv& otherRefMv, const uint8_t curRefBcwWeight, int shift, int scale, int offset)
{
  PelBuf& curTplBuf = trueAfalseL ? m_curTplAbove : m_curTplLeft;
  PelBuf  refTplBuf = trueAfalseL ? m_refTplAbove : m_refTplLeft;

  if (curTplBuf.buf != nullptr)
  {
    m_curTplPoluted = true;
    refTplBuf = xGetRefTemplate<trueAfalseL, false>(*m_pu, otherRefPic, otherRefMv, refTplBuf, shift, scale, offset);
    if (curRefBcwWeight != g_BcwWeights[BCW_DEFAULT])
    {
      curTplBuf.removeWeightHighFreq(refTplBuf, false, m_cu->slice->clpRng(m_compID), curRefBcwWeight);
    }
    else
    {
      curTplBuf.removeHighFreq(refTplBuf, false, m_cu->slice->clpRng(m_compID));
    }
  }
}

template <int tplSize, int sr>
template <bool trueAfalseL>
Distortion InterTM::TplMatchingCtrl<tplSize, sr>
                  ::xGetTempMatchError(const Mv& mv, int shift, int scale, int offset)
{
  const bool useTpl = trueAfalseL ? getUseAboveFlag() : getUseLeftFlag();
  if (!useTpl)
  {
    return 0;
  }

  PelBuf& curTplBuf = trueAfalseL ? m_curTplAbove : m_curTplLeft;
  PelBuf  refTplBuf = trueAfalseL ? m_refTplAbove : m_refTplLeft;

  const int rowSubShift   = 0;
  const int bitDepth      = m_cu->slice->clpRng(m_compID).bd;

  // fetch reference template block
  refTplBuf = xGetRefTemplate<trueAfalseL, false>(*m_pu, *m_refPic, mv, refTplBuf, shift, scale, offset);
  if (refTplBuf.buf == nullptr)
  {
    return std::numeric_limits<Distortion>::max();
  }

  // compute matching cost
  DistParam cDistParam;
  cDistParam.applyWeight = false;
#if INTER_LIC
  cDistParam.useMR       = m_cu->licFlag && shift == MAX_INT;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  cDistParam.useMR      &= !m_cu->geoFlag;
#endif
#else
  cDistParam.useMR       = false;
#endif

  Distortion partSum = 0;
  if (m_useWeight)
  {
    int tmWeightIdx  = (m_pu->lwidth() >= TM_MIN_CU_SIZE_FOR_ALT_WEIGHTED_COST && m_pu->lheight() >= TM_MIN_CU_SIZE_FOR_ALT_WEIGHTED_COST ? 1 : 0);
    m_interRes.m_pcRdCost->setDistParam( cDistParam, curTplBuf, refTplBuf, bitDepth, trueAfalseL, tmWeightIdx, rowSubShift, m_compID );
    partSum = cDistParam.distFunc( cDistParam );
  }
  else
  {
    m_interRes.m_pcRdCost->setDistParam( cDistParam, curTplBuf, refTplBuf, bitDepth, m_compID, false );
    cDistParam.subShift = rowSubShift;
    partSum = cDistParam.distFunc( cDistParam );
#if FULL_NBIT
    partSum >>= (bitDepth > 8 ? bitDepth - 8 : 0);
#endif
  }

  return partSum;
}

template <int tplSize, int sr>
template <InterTM::SearchPattern searchPattern>
bool InterTM::TplMatchingCtrl<tplSize, sr>
            ::xRefineMvSearch(const Mv mvSeed, const int maxSearchRounds, const int searchStepShift, int* prevState)
{
  if (!m_pu->mergeFlag || m_cu->imv == IMV_HPEL) // note: IMV_HPEL is a must-have check for MRG to avoid disabling half-pel interpolation in MC
  {
    static const int finestMvdPrec[NUM_IMV_MODES] = { MV_FRACTIONAL_BITS_INTERNAL - 2, MV_FRACTIONAL_BITS_INTERNAL, MV_FRACTIONAL_BITS_INTERNAL + 2, MV_FRACTIONAL_BITS_INTERNAL - 1 };
    if (searchStepShift < finestMvdPrec[m_cu->imv])
    {
      return false;
    }
  }

  // Search pattern configuration
  static const Mv patternCross4  [] = { Mv(0, 1), Mv(1, 0), Mv(0, -1), Mv(-1, 0) };
  static const Mv patternDiamond8[] = { Mv(0, 2), Mv(1, 1), Mv(2, 0), Mv(1, -1), Mv(0, -2), Mv(-1, -1), Mv(-2, 0), Mv(-1, 1) };

  int       directStart = 0, directEnd = 0, directRounding = 0, directMask = 0;
  const Mv *pSearchOffset = nullptr;
#if MULTI_PASS_DMVR
  Distortion *costArray = Lib::tmCostArray;
#endif
  if (searchPattern == SearchPattern::CROSS_4PT)
  {
    directEnd      = 3;
    directRounding = 4;
    directMask     = 0x03;
    pSearchOffset  = patternCross4;
#if MULTI_PASS_DMVR
    costArray[4]   = m_minCost;
    memset(costArray, -1, 5 * sizeof(Distortion));
#endif
  }
  else if (searchPattern == SearchPattern::DIAMOND_8PT)
  {
    directEnd      = 7;
    directRounding = 8;
    directMask     = 0x07;
    pSearchOffset  = patternDiamond8;
#if MULTI_PASS_DMVR
    costArray[8]   = m_minCost;
    memset(costArray, -1, 9 * sizeof(Distortion));
#endif
  }
  else
  {
    CHECK(true, "Unknown search method for TM");
  }

  auto prepareForNextRound = [&](int round, int direct)
  {
    int nStep   = searchPattern == SearchPattern::DIAMOND_8PT
                ? (2 - (direct & 0x01)) : 1;
    directStart = direct - nStep;
    directEnd   = direct + nStep;

#if MULTI_PASS_DMVR
    if ((round + 1) < maxSearchRounds)
    {
      Lib::nextTmCostAarray<searchPattern>(direct, costArray); // note: when using this feature, make sure m_minCost is associated with mvSeed
    }
#endif
  };

  int _prevStateTmp = NOT_VALID;
  int& nextState = prevState == nullptr ? _prevStateTmp : *prevState;
  if (nextState != NOT_VALID) // for resuming search
  {
    prepareForNextRound(maxSearchRounds, nextState);
  }
#if JVET_X0056_DMVD_EARLY_TERMINATION
  const int earlyTermThStart = nextState == NOT_VALID ? 0 : -1;
#endif

  // Iterative search
  Mv mvCurCenter(mvSeed);
  for (int uiRound = 0; uiRound < maxSearchRounds; uiRound++, mvCurCenter = m_mvFinal)
  {
    int directBest = NOT_VALID;
#if JVET_X0056_DMVD_EARLY_TERMINATION
    Distortion prevMinCost = m_minCost;
#endif

    for (int nIdx = directStart; nIdx <= directEnd; nIdx++)
    {
      int nDirect = (nIdx + directRounding) & directMask;

      Mv mvOffset = pSearchOffset[nDirect];
      mvOffset  <<= searchStepShift;
      Mv mvCand   = mvCurCenter + mvOffset;
      Distortion cost = Lib::getTMMvCost<true>(m_mvStart, mvCand, sr, TM_MV_COST_LAMBDA_LOG2); // MV cost is used just for skipping search
      if (cost >= m_minCost || (m_mvInvalid != nullptr && *m_mvInvalid == mvCand))
      {
        continue;
      }

      cost = getTempMatchError(mvCand);
#if MULTI_PASS_DMVR
      costArray[nDirect] = cost;
#endif

      if (cost < m_minCost)
      {
        m_minCost  = cost;
        m_mvFinal  = mvCand;
        directBest = nDirect;
        nextState  = nDirect;
      }
    }

    if (directBest == NOT_VALID)
    {
      nextState = NOT_VALID;
      return false;
    }

#if JVET_X0056_DMVD_EARLY_TERMINATION
    if (uiRound > earlyTermThStart && prevMinCost < (m_minCost + m_earlyTerminateTh))
    {
      return false;
    }
#endif

    // Update parameters for next round
    prepareForNextRound(uiRound, directBest);

  }

  return true;
}


template <int tplSize, int sr>
template <InterTM::DeriveMvOption methodIdx>
Distortion InterTM::TplMatchingCtrl<tplSize, sr>
                  ::deriveTMMvPu(PredictionUnit& pu, InterPrediction* interPred, bool* _curTplFilled, bool useWeightedCost, int maxSearchRoundsUni, int maxSearchRoundsBi
#if MULTI_PASS_DMVR
                               , Mv (*mvBufBDMVR)[2][MAX_NUM_SUBCU_DMVR]
#endif
                                )
{
#if MULTI_PASS_DMVR
  pu.bdmvrRefine = false;
  if (mvBufBDMVR != nullptr && PU::checkBDMVRCondition(pu))
  {
    interPred->setBdmvrSubPuMvBuf((*mvBufBDMVR)[0], (*mvBufBDMVR)[1]);
    Distortion tmCost = std::numeric_limits<Distortion>::max();
    pu.bdmvrRefine = interPred->processBDMVR(pu
#if ADAPT_DMVR_FAST_TERMINATE
                                                                   , false, nullptr, nullptr
#endif
    );
    return tmCost;
  }
#endif
  if (tplSize <= 0)
  {
    return std::numeric_limits<Distortion>::max();
  }

  const ComponentID compId = COMPONENT_Y;
        bool        dummy  = false;
        bool*       curTplFilled = _curTplFilled == nullptr ? &dummy : _curTplFilled;

  // Configuration of function behavior
  const bool evalBi2Uni = ((int)methodIdx & (int)DeriveMvOption::NO_BI2UNI) == 0;

  // Uni-pred MV refinement
  Distortion minCostUni[NUM_REF_PIC_LIST_01] = { std::numeric_limits<Distortion>::max(), std::numeric_limits<Distortion>::max() };
  int numRefList = pu.cu->slice->isInterB() ? NUM_REF_PIC_LIST_01 : 1;
  for (int iRefList = 0; iRefList < numRefList; ++iRefList)
  {
    if (pu.interDir & (iRefList + 1))
    {
      minCostUni[iRefList] = deriveTMMv<methodIdx>(pu, interPred, curTplFilled, useWeightedCost, compId, std::numeric_limits<Distortion>::max(), (RefPicList)iRefList, pu.refIdx[iRefList], maxSearchRoundsUni, pu.mv[iRefList]);
    }
  }

  const RefPicList eBetterRefList = minCostUni[0] <= minCostUni[1] ? REF_PIC_LIST_0 : REF_PIC_LIST_1;
  const RefPicList eWorseRefList  = (RefPicList)(1 - eBetterRefList);
  if (minCostUni[eWorseRefList] == std::numeric_limits<Distortion>::max() || CU::isIBC(*pu.cu))
  {
    return numRefList != NUM_REF_PIC_LIST_01 
         ? minCostUni[eBetterRefList] : std::numeric_limits<Distortion>::max();
  }

#if GPM_EXTENSION
  bool useAlfThresh = false;
#endif
  auto isUniBetter = [&](Distortion costBi, Distortion bestCostUni) { return !evalBi2Uni ? false :
#if GPM_EXTENSION
                                                                             useAlfThresh ? (pu.cs->slice->getCheckLDC() ? false : (costBi > ((3 * bestCostUni) >> 2))) : // 0.75x
#endif
                                                                             costBi > (bestCostUni + (bestCostUni >> 3)); }; // 1.125x

  // Bi-pred MVs refinement

  bool doBi = numRefList == NUM_REF_PIC_LIST_01;
#if MULTI_PASS_DMVR
  doBi &= !PU::checkBDMVRCondition(pu);
#endif
  if (doBi)
  {
    MvField    mvfBetterUni(pu.mv[eBetterRefList], pu.refIdx[eBetterRefList]);
    Distortion minCostBi = deriveTMMv<methodIdx>(pu, interPred, curTplFilled, useWeightedCost, compId, std::numeric_limits<Distortion>::max(), eWorseRefList, pu.refIdx[eWorseRefList], maxSearchRoundsBi, pu.mv[eWorseRefList], &mvfBetterUni);

#if GPM_EXTENSION
    useAlfThresh = pu.cu->geoFlag;
#endif
    if (isUniBetter(minCostBi, minCostUni[eBetterRefList]))
    {

      pu.interDir = 1 + eBetterRefList;
      pu.mv    [eWorseRefList].setZero();
      pu.refIdx[eWorseRefList] = NOT_VALID;
      pu.cu->bcwIdx = BCW_DEFAULT;
      return minCostUni[eBetterRefList];
    }
    return minCostBi;
  }

  return minCostUni[eBetterRefList];
}

template <int tplSize, int sr>
template <InterTM::DeriveMvOption methodIdx>
Distortion InterTM::TplMatchingCtrl<tplSize, sr>
                  ::deriveTMMv(PredictionUnit& pu, InterPrediction* interPred, bool* curTplFilled, bool useWeightedCost, ComponentID compId, Distortion curBestCost, RefPicList eRefList, int refIdx, int maxSearchRounds, Mv& mv, const MvField* otherMvf)
{
  if (tplSize <= 0)
  {
    return std::numeric_limits<Distortion>::max();
  }

  CHECKD(refIdx < 0, "Invalid reference index for TM");
  InterTM::TplMatchingCtrl<tplSize, sr> tplCtrl(pu, interPred, curTplFilled, compId, useWeightedCost, maxSearchRounds, eRefList, refIdx, mv, otherMvf, curBestCost);
  if (!tplCtrl.getTemplatePresentFlag())
  {
    return std::numeric_limits<Distortion>::max();
  }

  const CodingUnit& cu = *pu.cu;
  if (otherMvf != nullptr)
  {
    if (cu.slice->getRefPic((RefPicList)(1 - eRefList), otherMvf->refIdx)->isRefScaled(pu.cs->sps, pu.cs->pps))
    {
      return std::numeric_limits<Distortion>::max();
    }
    const Picture* otherRefPic = Lib::getRefPic(pu, (RefPicList)(1 - eRefList), otherMvf->refIdx);
    CHECKD(otherRefPic == nullptr, "Invalid reference picture in bi-pred template matching");
    tplCtrl.removeHighFreq(*otherRefPic, otherMvf->mv, getBcwWeight(cu.bcwIdx, eRefList)
#if INTER_LIC || JVET_AH0314_LIC_INHERITANCE_FOR_MRG
                         , cu.licFlag ? interPred->m_shift[1 - eRefList][compId] : MAX_INT, interPred->m_scale[1 - eRefList][compId], interPred->m_offset[1 - eRefList][compId] // note: make sure m_shift[[1-eRefList], etc. have been configured before calling removeHighFreq 
#endif
    );
  }

  tplCtrl.deriveMvUni(eRefList, maxSearchRounds);
  if (curTplFilled != nullptr)
  {
    *curTplFilled = !tplCtrl.isCurTemplatePoluted();
  }

  mv = tplCtrl.getFinalMv();
  return otherMvf == nullptr
       ? tplCtrl.getMinCost()
       : (tplCtrl.getMinCost() * getBcwWeight(cu.bcwIdx, eRefList) + (BCW_WEIGHT_BASE >> 1)) >> BCW_LOG2_WEIGHT_BASE;
}

namespace InterTM
{
  // Explicit instantiation of member function template
#define X_EXTRA_ARGS
#if MULTI_PASS_DMVR
#define X_EXTRA_ARGS_TEMP X_EXTRA_ARGS
#undef X_EXTRA_ARGS
#define X_EXTRA_ARGS X_EXTRA_ARGS_TEMP , Mv(*)[2][MAX_NUM_SUBCU_DMVR]
#undef X_EXTRA_ARGS_TEMP
#endif
  template Distortion TplMatchingCtrl<TM_TPL_SIZE, TM_SEARCH_RANGE>::deriveTMMvPu(PredictionUnit&, InterPrediction*, bool*, bool, int, int X_EXTRA_ARGS);
  template Distortion TplMatchingCtrl<1,           TM_SEARCH_RANGE>::deriveTMMvPu(PredictionUnit&, InterPrediction*, bool*, bool, int, int X_EXTRA_ARGS);
#undef X_EXTRA_ARGS
}
#endif // #if ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS

#if ENABLE_AMVP_INFO_CACHE
namespace EncAmvpBufList
{
  template <typename AmvpInfoT, int N>
  int AmvpBufList<AmvpInfoT, N>::getModeIdx(const PredictionUnit& pu, RefPicList eRefList, int refIdx, InterPrediction* interPred)
  {
    int modeIdx = NOT_VALID;
    if (pu.cu->affine)
    {
      modeIdx = pu.cu->affineType == AffineModel::_4_PARAMS ? EncAmvpBufList::AFF_4_PARAM : EncAmvpBufList::AFF_6_PARAM;
    }
    else if (CU::isIBC(*pu.cu))
    {
#if JVET_AA0070_RRIBC
      const static int modeIdxList[] = { EncAmvpBufList::IBC, EncAmvpBufList::IBC_1D_HOR, EncAmvpBufList::IBC_1D_VER };
      modeIdx = modeIdxList[pu.getBvType()];
#else
      modeIdx = EncAmvpBufList::IBC;
#endif
    }
    else
    {
      modeIdx = EncAmvpBufList::DEFAULT;
    }
    
    modeIdx += pu.cu->imv;
    CHECKD(modeIdx >= N, "Array out-of-bound access");
    return modeIdx;
  }

  template <typename AmvpInfoT, int N>
  void AmvpBufList<AmvpInfoT, N>::clearAll()
  {
    m_curBufModeRead = NOT_VALID;
    for (int n = 0; n < N; ++n)
    {
      for (int r = 0; r < MAX_NUM_REF; ++r)
      {
        m_amvpBufList[n][REF_PIC_LIST_0][r].init();
        m_amvpBufList[n][REF_PIC_LIST_1][r].init();
      }
    }
  }

  template <typename AmvpInfoT, int N>
  void AmvpBufList<AmvpInfoT, N>::writeAmvpInfo(const AmvpInfoT& src, const PredictionUnit& pu, RefPicList eRefList, int refIdx, InterPrediction* interPred)
  {
    writeAmvpInfo(src, getModeIdx(pu, eRefList, refIdx, interPred), eRefList, refIdx);
    if (CU::isIBC(*pu.cu))
    {
      return;
    }

#if AMVP_MERGE_MODE
    if constexpr (std::is_same<AmvpInfoT, AMVPInfo>::value)
    {
      if (PU::isAmvpMergeMode(pu))
      {
        AmvpInfoT& dst = m_amvpBufList[getModeIdx(pu, eRefList, refIdx, interPred)][eRefList][refIdx];
        dst.convFromAmvpMerge();
      }
    }
#endif
  }

  template <typename AmvpInfoT, int N>
  void AmvpBufList<AmvpInfoT, N>::writeAmvpInfo(const AmvpInfoT& src, const int modeIdx, RefPicList eRefList, int refIdx)
  {
    AmvpInfoT& dst = m_amvpBufList[modeIdx][eRefList][refIdx];
    CHECKD(dst.numCand != 0, "An attemp of write to a non-empty entry of encoder amvp buffer indicates that readAmvpInfo fails");
    dst = src;
  }

  template <typename AmvpInfoT, int N>
  bool AmvpBufList<AmvpInfoT, N>::readAmvpInfo(AmvpInfoT& dst, const PredictionUnit& pu, RefPicList eRefList, int refIdx, InterPrediction* interPred)
  {
    bool found = readAmvpInfo(dst, getModeIdx(pu, eRefList, refIdx, interPred), eRefList, refIdx);
    if (CU::isIBC(*pu.cu))
    {
      return found;
    }

    if constexpr (std::is_same<AmvpInfoT, AMVPInfo>::value)
    {
#if AMVP_MERGE_MODE
      if (found && PU::isAmvpMergeMode(pu))
      {
        dst.convToAmvpMerge();
      }
#endif
    }
    else if constexpr (std::is_same<AmvpInfoT, AffineAMVPInfo>::value)
    {
    }
    return found;
  }

  template <typename AmvpInfoT, int N>
  bool AmvpBufList<AmvpInfoT, N>::readAmvpInfo(AmvpInfoT& dst, const int modeIdx, RefPicList eRefList, int refIdx)
  {
    const AmvpInfoT& src = m_amvpBufList[modeIdx][eRefList][refIdx];
    if (src.numCand > 0)
    {
      dst = src;
      m_curBufModeRead = modeIdx;
      return true;
    }
    m_curBufModeRead = NOT_VALID;
    return false;
  }


  // Explicit instantiation of static members and template classes
  template<> AMVPInfo AmvpBufList<AMVPInfo, NUM_BUF_MODES_MEM>::m_amvpBufList[NUM_BUF_MODES_MEM][NUM_REF_PIC_LIST_01][MAX_NUM_REF] = { { { AMVPInfo() } } };
  template<> int      AmvpBufList<AMVPInfo, NUM_BUF_MODES_MEM>::m_curBufModeRead = NOT_VALID;
  template class AmvpBufList<AMVPInfo, NUM_BUF_MODES_MEM>;

  template<> AffineAMVPInfo AmvpBufList<AffineAMVPInfo, NUM_BUF_MODES_AFFINE_MEM>::m_amvpBufList[NUM_BUF_MODES_AFFINE_MEM][NUM_REF_PIC_LIST_01][MAX_NUM_REF] = { { { AffineAMVPInfo() } } };
  template<> int            AmvpBufList<AffineAMVPInfo, NUM_BUF_MODES_AFFINE_MEM>::m_curBufModeRead = NOT_VALID;
  template class AmvpBufList<AffineAMVPInfo, NUM_BUF_MODES_AFFINE_MEM>;
};
#endif

#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
bool InterPrediction::refineTmvpCompareTwoMotionInfo(MotionInfo& srcMotionInfo, const MotionInfo& dstMotionInfo, RefPicList targetRefList, int scaleFactor)
{
  if( srcMotionInfo.isInter != dstMotionInfo.isInter  )
  {
    return true;
  }
  if (srcMotionInfo.isIBCmot != dstMotionInfo.isIBCmot)
  {
    return true;
  }
  if( srcMotionInfo.sliceIdx != dstMotionInfo.sliceIdx )
  {
    return true;
  }
  if (srcMotionInfo.refIdx[targetRefList] != dstMotionInfo.refIdx[targetRefList])
  {
    return true;
  }
#if INTER_LIC
  if (srcMotionInfo.usesLIC != dstMotionInfo.usesLIC)
  {
    return true;
  }
#endif
  Mv srcScaledMv = srcMotionInfo.mv[targetRefList];
  Mv dstScaledMv = dstMotionInfo.mv[targetRefList];
  if (scaleFactor != 4096)
  {
    srcScaledMv = srcMotionInfo.mv[targetRefList].getScaledMv(scaleFactor);
    dstScaledMv = dstMotionInfo.mv[targetRefList].getScaledMv(scaleFactor);
  }
  Mv deltaMv = srcScaledMv - dstScaledMv;

  if (deltaMv.getAbsHor() >= 8 || deltaMv.getAbsVer() >= 8)
  {
    return true;
  }
  return false;
}

void InterPrediction::refineTmvpCoverSearchForRefinedMv(bool refineTmvpIsSbTmvp, const PredictionUnit &pu, const RefPicList &eRefPicList, const Position &_pos, Mv& rcMv,
    const int &refIdx, bool sbFlag, int col, int* targetRefIdx, int sbTmvpType, RefPicList refineTmvpColRefPicList, int colRefPOC, const MotionInfo& refineTmvpMiAddr)
{
  if (*targetRefIdx < 0)
  {
    *targetRefIdx = TMVP_REFINE_OFF_SET_TARGET_REF_IDX - *targetRefIdx;
  }
  const unsigned scale = 4 * std::max<int>(1, 4 * AMVP_DECIMATION_FACTOR / 4);
  const unsigned mask  = ~( scale - 1 );
  const Position pos = Position{ PosType( _pos.x & mask ), PosType( _pos.y & mask ) };
  const Slice &slice = *pu.cs->slice;
  int tmvpRefinedMvPosIdx = -1;
  CodingStructure* refineTmvpCurPicCs = nullptr;
  Mv refineTmvpBestScaledMv;
  if (pu.cs->pcv->isEncoder)
  {
    tmvpRefinedMvPosIdx = (pos.x >> 2) + ((pos.y * pu.cs->picture->getPicWidthInLumaSamples()) >> 4);
    refineTmvpCurPicCs = slice.getPic()->cs;
    refineTmvpBestScaledMv = Mv(refineTmvpCurPicCs->tmvpRefinedMv[col][refineTmvpColRefPicList][eRefPicList][*targetRefIdx][refineTmvpIsSbTmvp][0][tmvpRefinedMvPosIdx],
                        refineTmvpCurPicCs->tmvpRefinedMv[col][refineTmvpColRefPicList][eRefPicList][*targetRefIdx][refineTmvpIsSbTmvp][1][tmvpRefinedMvPosIdx]);
    if (refineTmvpBestScaledMv != Mv(MAX_INT, MAX_INT))
    {
      rcMv = refineTmvpBestScaledMv;
      return;
    }
  }
  // use coldir.
  const RefPicList colPicRefList = RefPicList(slice.isInterB() ? 1 - slice.getColFromL0Flag() : 0);
  const int colPicRefIdx         = slice.getColRefIdx();
  const Picture* const pColPic = slice.getRefPic(colPicRefList, colPicRefIdx);
  int pocCur = slice.getPOC();
  int pocCol = pColPic->getPOC();
  // Scale the vector.
  Mv cColMv = refineTmvpMiAddr.mv[refineTmvpColRefPicList];
  cColMv.setHor(PU::getRoundMvComp(cColMv.getHor()));
  cColMv.setVer(PU::getRoundMvComp(cColMv.getVer()));
  if (refineTmvpIsSbTmvp == false && cColMv == Mv())
  {
    rcMv = cColMv;
    if (pu.cs->pcv->isEncoder)
    {
      refineTmvpCurPicCs->tmvpRefinedMv[col][refineTmvpColRefPicList][eRefPicList][*targetRefIdx][refineTmvpIsSbTmvp][0][tmvpRefinedMvPosIdx] = rcMv.hor;
      refineTmvpCurPicCs->tmvpRefinedMv[col][refineTmvpColRefPicList][eRefPicList][*targetRefIdx][refineTmvpIsSbTmvp][1][tmvpRefinedMvPosIdx] = rcMv.ver;
    }
    return;
  }
  const int currRefPOC = slice.getRefPOC(eRefPicList, *targetRefIdx);
  if ((pocCol - currRefPOC) * (colRefPOC - currRefPOC) != 0)
  {
    const int distScaleFromColRefPocToCurRefPoc = PU::getDistScaleFactor(pocCol, currRefPOC, pocCol, colRefPOC);
    Mv scaledColMv;
    if (distScaleFromColRefPocToCurRefPoc == 4096)
    {
      scaledColMv = cColMv;
    }
    else
    {
      scaledColMv = cColMv.getScaledMv(distScaleFromColRefPocToCurRefPoc);
    }
    int refineTmvpHorMin = 0, refineTmvpHorMax = cColMv.hor, refineTmvpVerMin = 0, refineTmvpVerMax = cColMv.ver;
    if ((pocCol - currRefPOC) * (colRefPOC - currRefPOC) < 0)
    {
      if (cColMv.hor < 0)
      {
        refineTmvpHorMin = cColMv.hor;
        refineTmvpHorMax = 0;
      }
      if (cColMv.ver < 0)
      {
        refineTmvpVerMin = cColMv.ver;
        refineTmvpVerMax = 0;
      }
    }
    else if ((pocCol - currRefPOC) * (colRefPOC - currRefPOC) > 0)
    {
      if (std::abs(pocCol - currRefPOC) < std::abs(colRefPOC - currRefPOC))
      {
        refineTmvpHorMin = scaledColMv.hor - std::abs(scaledColMv.hor);
        refineTmvpHorMax = scaledColMv.hor + std::abs(scaledColMv.hor);
        refineTmvpVerMin = scaledColMv.ver - std::abs(scaledColMv.ver);
        refineTmvpVerMax = scaledColMv.ver + std::abs(scaledColMv.ver);
      }
      else if (std::abs(pocCol - currRefPOC) > std::abs(colRefPOC - currRefPOC))
      {
        refineTmvpHorMin = scaledColMv.hor - std::abs(scaledColMv.hor - cColMv.hor);
        refineTmvpHorMax = scaledColMv.hor + std::abs(scaledColMv.hor - cColMv.hor);
        refineTmvpVerMin = scaledColMv.ver - std::abs(scaledColMv.ver - cColMv.ver);
        refineTmvpVerMax = scaledColMv.ver + std::abs(scaledColMv.ver - cColMv.ver);
      }
      else
      {
        CHECK(1, "this is not possible");
      }
    }
    else
    {
      CHECK(1, "this is not possible");
    }
    Mv refineTmvpRangeMinClip(refineTmvpHorMin, refineTmvpVerMin), refineTmvpRangeMaxClip(refineTmvpHorMax, refineTmvpVerMax);
    clipMv(refineTmvpRangeMinClip, pos, Size(4, 4), *pu.cu->cs->sps, *pu.cu->cs->pps);
    clipMv(refineTmvpRangeMaxClip, pos, Size(4, 4), *pu.cu->cs->sps, *pu.cu->cs->pps);
    refineTmvpHorMin = std::min(refineTmvpRangeMinClip.hor, scaledColMv.hor);
    refineTmvpVerMin = std::min(refineTmvpRangeMinClip.ver, scaledColMv.ver);
    refineTmvpHorMax = std::max(refineTmvpRangeMaxClip.hor, scaledColMv.hor);
    refineTmvpVerMax = std::max(refineTmvpRangeMaxClip.ver, scaledColMv.ver);
    if (refineTmvpIsSbTmvp == false && refineTmvpVerMax - refineTmvpVerMin < 16 && refineTmvpHorMax - refineTmvpHorMin < 16)
    {
      refineTmvpBestScaledMv = scaledColMv;
    }
    else
    {
      // do refinement
      PredictionUnit colBlk = pu;
      int refineTmvpPosX = pos.x, refineTmvpPosY = pos.y, refineTmvpWidth = 4, refineTmvpHeight = 4;
      // get colBlk position and size
      int refineTmvpPreWidth = 0, refineTmvpPreHeight = 0;
      bool findLeftDiffMi = false, findRightDiffMi= false, finfAboveDiffMi = false, findBelowDiffMi = false;
      int refineTmvpMaxDimensionSize = refineTmvpIsSbTmvp ? 8 : 16;// TODO_sps_config (slice.getSPS()->getRefineTmvpCfgIdx() == 2 ? 8 : 16);
      while (refineTmvpPreWidth < refineTmvpWidth || refineTmvpPreHeight < refineTmvpHeight)
      {
        refineTmvpPreWidth = refineTmvpWidth;
        refineTmvpPreHeight = refineTmvpHeight;
        // adjust horizontal pos and width
        Position refineTmvpCurXPos(refineTmvpPosX, refineTmvpPosY);
        if (findLeftDiffMi == false)
        {
          findLeftDiffMi = refineTmvpWidth >= refineTmvpMaxDimensionSize || refineTmvpPosX < 4;
          int refineTmvpY = 0;
          while (findLeftDiffMi == false && refineTmvpY < refineTmvpHeight)
          {
            findLeftDiffMi = refineTmvpCompareTwoMotionInfo(pColPic->cs->getMotionInfo(refineTmvpCurXPos.offset(-1, refineTmvpY)), refineTmvpMiAddr, refineTmvpColRefPicList, distScaleFromColRefPocToCurRefPoc);
            refineTmvpY += 4;
          }
          if (findLeftDiffMi == false)
          {
            refineTmvpPosX -= 4;
            refineTmvpWidth += 4;
          }
        }
        if (findRightDiffMi == false && refineTmvpPosX == refineTmvpCurXPos.x)
        {
          findRightDiffMi = refineTmvpWidth >= refineTmvpMaxDimensionSize || refineTmvpPosX + refineTmvpWidth >= pColPic->getPicWidthInLumaSamples();
          int refineTmvpY = 0;
          while (findRightDiffMi == false && refineTmvpY < refineTmvpHeight)
          {
            findRightDiffMi = refineTmvpCompareTwoMotionInfo(pColPic->cs->getMotionInfo(refineTmvpCurXPos.offset(refineTmvpWidth, refineTmvpY)), refineTmvpMiAddr, refineTmvpColRefPicList, distScaleFromColRefPocToCurRefPoc);
            refineTmvpY += 4;
          }
          if (findRightDiffMi == false)
          {
            refineTmvpWidth += 4;
          }
        }
        // adjust vertical pos and height
        Position refineTmvpCurYPos(refineTmvpPosX, refineTmvpPosY);
        if (finfAboveDiffMi == false)
        {
          finfAboveDiffMi = refineTmvpHeight >= refineTmvpMaxDimensionSize || refineTmvpPosY < 4;
          int refineTmvpX = 0;
          while (finfAboveDiffMi == false && refineTmvpX < refineTmvpWidth)
          {
            finfAboveDiffMi = refineTmvpCompareTwoMotionInfo(pColPic->cs->getMotionInfo(refineTmvpCurYPos.offset(refineTmvpX, -1)), refineTmvpMiAddr, refineTmvpColRefPicList, distScaleFromColRefPocToCurRefPoc);
            refineTmvpX += 4;
          }
          if (finfAboveDiffMi == false)
          {
            refineTmvpPosY -= 4;
            refineTmvpHeight += 4;
          }
        }
        if (findBelowDiffMi == false && refineTmvpPosY == refineTmvpCurYPos.y)
        {
          findBelowDiffMi = refineTmvpHeight >= refineTmvpMaxDimensionSize || refineTmvpPosY + refineTmvpHeight >= pColPic->getPicHeightInLumaSamples();
          int refineTmvpX = 0;
          while (findBelowDiffMi == false && refineTmvpX < refineTmvpWidth)
          {
            findBelowDiffMi = refineTmvpCompareTwoMotionInfo(pColPic->cs->getMotionInfo(refineTmvpCurYPos.offset(refineTmvpX, refineTmvpHeight)), refineTmvpMiAddr, refineTmvpColRefPicList, distScaleFromColRefPocToCurRefPoc);
            refineTmvpX += 4;
          }
          if (findBelowDiffMi == false)
          {
            refineTmvpHeight += 4;
          }
        }
      }
      colBlk.UnitArea::operator=(UnitArea(pu.chromaFormat, Area(refineTmvpPosX, refineTmvpPosY, refineTmvpWidth, refineTmvpHeight)));
      // search start from here
      refineTmvpBestScaledMv = scaledColMv;
      refineTmvpSearchForRefinedMv(refineTmvpIsSbTmvp, colBlk, colPicRefList, colPicRefIdx, eRefPicList, *targetRefIdx, refineTmvpBestScaledMv, refineTmvpHorMin, refineTmvpHorMax, refineTmvpVerMin, refineTmvpVerMax);
    }
    // -----------------------scaling Mv--------------------------------------------------
    Mv refineTmvpRcOrgMv = cColMv;
    const int distscale = PU::getDistScaleFactor(pocCur, currRefPOC, pocCol, colRefPOC);
    if (distscale == 4096)
    {
      refineTmvpRcOrgMv = cColMv;
      refineTmvpRcOrgMv.clipToStorageBitDepth();
    }
    else
    {
      refineTmvpRcOrgMv = cColMv.getScaledMv(distscale);
    }
    if (scaledColMv == refineTmvpBestScaledMv)
    {
      rcMv = refineTmvpRcOrgMv;
    }
    else
    {
      Mv refineTmvpRcUpdateMv = refineTmvpBestScaledMv;
      const int distScaleFromCurPocToCurRefPoc = PU::getDistScaleFactor(pocCur, currRefPOC, pocCol, currRefPOC);
      if (distScaleFromCurPocToCurRefPoc == 4096)
      {
        refineTmvpRcUpdateMv = refineTmvpBestScaledMv;
        refineTmvpRcUpdateMv.clipToStorageBitDepth();
      }
      else
      {
        refineTmvpRcUpdateMv = refineTmvpBestScaledMv.getScaledMv(distScaleFromCurPocToCurRefPoc);
      }
      if (scaledColMv.hor == refineTmvpBestScaledMv.hor)
      {
        refineTmvpRcUpdateMv.hor = refineTmvpRcOrgMv.hor;
      }
      if (scaledColMv.ver == refineTmvpBestScaledMv.ver)
      {
        refineTmvpRcUpdateMv.ver = refineTmvpRcOrgMv.ver;
      }
      rcMv = refineTmvpRcUpdateMv;
    }
    if (pu.cs->pcv->isEncoder)
    {
      refineTmvpCurPicCs->tmvpRefinedMv[col][refineTmvpColRefPicList][eRefPicList][*targetRefIdx][refineTmvpIsSbTmvp][0][tmvpRefinedMvPosIdx] = rcMv.hor;
      refineTmvpCurPicCs->tmvpRefinedMv[col][refineTmvpColRefPicList][eRefPicList][*targetRefIdx][refineTmvpIsSbTmvp][1][tmvpRefinedMvPosIdx] = rcMv.ver;
    }
  }
  else
  {
    const int distscale = PU::getDistScaleFactor(pocCur, currRefPOC, pocCol, colRefPOC);
    if (distscale == 4096)
    {
      rcMv = cColMv;
      rcMv.clipToStorageBitDepth();
    }
    else
    {
      rcMv = cColMv.getScaledMv(distscale);
    }
    if (pu.cs->pcv->isEncoder)
    {
      refineTmvpCurPicCs->tmvpRefinedMv[col][refineTmvpColRefPicList][eRefPicList][*targetRefIdx][refineTmvpIsSbTmvp][0][tmvpRefinedMvPosIdx] = rcMv.hor;
      refineTmvpCurPicCs->tmvpRefinedMv[col][refineTmvpColRefPicList][eRefPicList][*targetRefIdx][refineTmvpIsSbTmvp][1][tmvpRefinedMvPosIdx] = rcMv.ver;
    }
  }
}
void InterPrediction::refineTmvpSearchForRefinedMv(bool refineTmvpIsSbTmvp, const PredictionUnit& pu,
    const int srcRefList, const int srcRefIdx, const int dstRefList, const int dstRefIdx,
    Mv& dstMv, int horMin, int horMax, int verMin, int verMax)
{
  // prepare
  Mv scaledColMv = dstMv;
  int puWidth = pu.lwidth(), puHeight = pu.lheight(), refineTmvpSearchNr = 8;
  int refineTmvpHorMinStep = (horMax - horMin) / refineTmvpSearchNr, refineTmvpVerMinStep = (verMax - verMin) / refineTmvpSearchNr;
  refineTmvpHorMinStep &= 65520; // BIN 1111 1111 1111 0000
  refineTmvpHorMinStep = std::max(std::min((puWidth << 3), refineTmvpHorMinStep), 16);
  refineTmvpVerMinStep &= 65520; // BIN 1111 1111 1111 0000
  refineTmvpVerMinStep = std::max(std::min((puHeight << 3), refineTmvpVerMinStep), 16);
  int refineTmvpHorSearchRange = refineTmvpHorMinStep * refineTmvpSearchNr, refineTmvpVerSearchRange = refineTmvpVerMinStep * refineTmvpSearchNr;
  horMin = std::max(scaledColMv.hor - refineTmvpHorSearchRange, horMin);
  horMin += (scaledColMv.hor - horMin) % refineTmvpHorMinStep;
  horMax = std::min(scaledColMv.hor + refineTmvpHorSearchRange, horMax);
  verMin = std::max(scaledColMv.ver - refineTmvpVerSearchRange, verMin);
  verMin += (scaledColMv.ver - verMin) % refineTmvpVerMinStep;
  verMax = std::min(scaledColMv.ver + refineTmvpVerSearchRange, verMax);

  // Fill L0'a and L1's prediction blocks
  Pel*     pelBuffer[2] = { m_filteredBlock[3][REF_PIC_LIST_0][0], m_filteredBlock[3][REF_PIC_LIST_1][0] };
  int refineTmvpHorRangeIntPelOrg = horMax - horMin;
  refineTmvpHorRangeIntPelOrg -= (refineTmvpHorRangeIntPelOrg % refineTmvpHorMinStep);
  refineTmvpHorRangeIntPelOrg >>= 4;
  int refineTmvpHorRangeIntPel = ((horMax - horMin) >> 4) + puWidth;
  int refineTmvpHorRangeOffset = BDMVR_SIMD_IF_FACTOR - ( refineTmvpHorRangeIntPel & ( BDMVR_SIMD_IF_FACTOR - 1 ) );
  refineTmvpHorRangeOffset     &= ( BDMVR_SIMD_IF_FACTOR - 1 );
  refineTmvpHorRangeIntPel     += refineTmvpHorRangeOffset; // This ensures that iWidthExt is a factor-of-n number, assuming BDMVR_SIMD_IF_FACTOR is equal to n
  int refineTmvpVerRangeIntPel = ((verMax - verMin) >> 4) + puHeight;
  const int refineTmvpBufStride = (int)pu.cu->cs->sps->getMaxCUWidth()  + EXT_PICTURE_SIZE;
  PelUnitBuf     predBuf[2]   = { PelUnitBuf(pu.chromaFormat, PelBuf(pelBuffer[REF_PIC_LIST_0], refineTmvpBufStride, puWidth, puHeight)),
                                  PelUnitBuf(pu.chromaFormat, PelBuf(pelBuffer[REF_PIC_LIST_1], refineTmvpBufStride, puWidth, puHeight)) };
  const Picture&   srcRefPic  = *pu.cu->slice->getRefPic((RefPicList)srcRefList, srcRefIdx)->unscaledPic;
  xBDMVRFillBlkPredPelBuffer( pu, srcRefPic, Mv(), predBuf[0], pu.cs->slice->clpRng(COMPONENT_Y) );
  const Picture&   dstRefPic  = *pu.cu->slice->getRefPic((RefPicList)dstRefList, dstRefIdx)->unscaledPic;
  // Compute distortion between L0'a and L1's prediction blocks
  int useMR = false, useHadmard = true;
  DistParam cDistParam;
  cDistParam.applyWeight = false;
  cDistParam.useMR       = useMR;
  m_pcRdCost->setDistParam(cDistParam, predBuf[0].Y(), predBuf[1].Y(), pu.cu->slice->clpRng(COMPONENT_Y).bd, COMPONENT_Y, useHadmard);
  Mv extDstMv = Mv(horMin, verMin);
  PelUnitBuf predExtBufDst = PelUnitBuf(pu.chromaFormat, PelBuf(pelBuffer[REF_PIC_LIST_1], refineTmvpBufStride, refineTmvpHorRangeIntPel, refineTmvpVerRangeIntPel));
  const ScalingRatio dstRefScalingRatio = pu.cu->slice->getScalingRatio((RefPicList)dstRefList, dstRefIdx);
  bool  wrapRef = false;
  if (dstRefPic.isWrapAroundEnabled(pu.cs->sps, pu.cs->pps))
  {
    Mv rcMv = extDstMv;
    wrapRef = wrapClipMv(rcMv, pu.lumaPos(), pu.lumaSize(), pu.cs->sps, pu.cs->pps);
  }
  if (dstRefPic.isRefScaled(pu.cs->sps, pu.cs->pps))
  {
    xPredInterBlkRPR(dstRefScalingRatio, *(pu.cs->sps), *(pu.cs->pps), CompArea(COMPONENT_Y, pu.cu->chromaFormat, pu.lumaPos(), Size(refineTmvpHorRangeIntPel, refineTmvpVerRangeIntPel)),
        &dstRefPic, extDstMv, predExtBufDst.bufs[COMPONENT_Y].buf, predExtBufDst.bufs[COMPONENT_Y].stride,
        true/*bi*/, wrapRef, pu.cu->slice->clpRng(COMPONENT_Y), InterpolationFilter::Filter::DMVR, false);
  }
  else
  xBDMVRFillBlkPredPelBuffer( pu, dstRefPic, extDstMv, predExtBufDst, pu.cs->slice->clpRng(COMPONENT_Y) );
  cDistParam.cur.buf = pelBuffer[1] + ((scaledColMv.hor - horMin) >> 4) + ((scaledColMv.ver - verMin) >> 4) * refineTmvpBufStride;
  Distortion refineTmvpBestDist = cDistParam.distFunc(cDistParam) >> 1;
  refineTmvpBestDist -= (refineTmvpBestDist >> 3);
  Distortion refineTmvpDistTH = (pu.lwidth() * pu.lheight());
  // search start from here
  Distortion refineTmvpTempDist = refineTmvpBestDist;
  if (refineTmvpBestDist >= refineTmvpDistTH)
  {
    int refineTmvpBufOffset = 0, refineTmvpBufOffsetHorIncr = refineTmvpHorMinStep / 16, refineTmvpBufOffsetVerIncr = refineTmvpVerMinStep / 16 * refineTmvpBufStride - (refineTmvpHorRangeIntPelOrg + refineTmvpBufOffsetHorIncr);
    for (int refineTmvpVerCand = verMin; refineTmvpVerCand <= verMax; refineTmvpVerCand += refineTmvpVerMinStep)
    {
      for (int refineTmvpHorCand = horMin; refineTmvpHorCand <= horMax; refineTmvpHorCand += refineTmvpHorMinStep)
      {
        if (refineTmvpBestDist < refineTmvpDistTH)
        {
          continue;
        }
        refineTmvpTempDist = std::abs(refineTmvpHorCand - scaledColMv.hor) + std::abs(refineTmvpVerCand - scaledColMv.ver);
        if (refineTmvpTempDist > refineTmvpBestDist || refineTmvpTempDist == 0)
        {
          refineTmvpBufOffset += refineTmvpBufOffsetHorIncr;
          continue;
        }
        cDistParam.cur.buf = pelBuffer[1] + refineTmvpBufOffset;
        refineTmvpTempDist += (cDistParam.distFunc(cDistParam) >> 1);
        if (refineTmvpTempDist < refineTmvpBestDist)
        {
          refineTmvpBestDist = refineTmvpTempDist;
          dstMv.hor = refineTmvpHorCand;
          dstMv.ver = refineTmvpVerCand;
        }
        refineTmvpBufOffset += refineTmvpBufOffsetHorIncr;
      }
      refineTmvpBufOffset += refineTmvpBufOffsetVerIncr;
    }
    if (refineTmvpIsSbTmvp)// TODO_sps_config || (pu.cu->slice->getCheckLDC() && pu.cu->slice->getSPS()->getRefineTmvpCfgIdx() < 2))
    {
      if (refineTmvpBestDist >= refineTmvpDistTH && (refineTmvpVerMinStep > 16 || refineTmvpHorMinStep > 16))
      {
        int refineTmvpBestIntHorMin = std::max(horMin, dstMv.hor - (refineTmvpHorMinStep - 16));
        int refineTmvpBestIntHorMax = std::min(horMax, dstMv.hor + (refineTmvpHorMinStep - 16));
        int refineTmvpBestIntVerMin = std::max(verMin, dstMv.ver - (refineTmvpVerMinStep - 16));
        int refineTmvpBestIntVerMax = std::min(verMax, dstMv.ver + (refineTmvpVerMinStep - 16));
        int refineTmvpBestIntHorRangeIntOrg = (refineTmvpBestIntHorMax - refineTmvpBestIntHorMin) / 16;
        int refineTmvpBestIntBufOffset = (refineTmvpBestIntHorMin - horMin) / 16 + (refineTmvpBestIntVerMin - verMin) / 16 * refineTmvpBufStride;
        int refineTmvpBestIntBufOffsetVerIncr = refineTmvpBufStride - (refineTmvpBestIntHorRangeIntOrg + 1);

        for (int refineTmvpVerCand = refineTmvpBestIntVerMin; refineTmvpVerCand <= refineTmvpBestIntVerMax; refineTmvpVerCand += 16)
        {
          for (int refineTmvpHorCand = refineTmvpBestIntHorMin; refineTmvpHorCand <= refineTmvpBestIntHorMax; refineTmvpHorCand += 16)
          {
            if (refineTmvpBestDist < refineTmvpDistTH)
            {
              continue;
            }
            refineTmvpTempDist = std::abs(refineTmvpHorCand - scaledColMv.hor) + std::abs(refineTmvpVerCand - scaledColMv.ver);
            if (refineTmvpTempDist > refineTmvpBestDist || refineTmvpTempDist == 0)
            {
              refineTmvpBestIntBufOffset += 1;
              continue;
            }
            cDistParam.cur.buf = pelBuffer[1] + refineTmvpBestIntBufOffset;
            refineTmvpTempDist += (cDistParam.distFunc(cDistParam) >> 1);
            if (refineTmvpTempDist < refineTmvpBestDist)
            {
              refineTmvpBestDist = refineTmvpTempDist;
              dstMv.hor = refineTmvpHorCand;
              dstMv.ver = refineTmvpVerCand;
            }
            refineTmvpBestIntBufOffset += 1;
          }
          refineTmvpBestIntBufOffset += refineTmvpBestIntBufOffsetVerIncr;
        }
      }
    }
  }
  if (refineTmvpIsSbTmvp == false)
  {
    return;
  }
  uint64_t sadbuffer[5];
  // H-pel search
  if (refineTmvpBestDist >= refineTmvpDistTH)
  {
    const Mv  refineTmvpCurBestScaledMv = dstMv;
    const Mv  refineTmvpSquareSearchCandMvOffset[8] = { Mv(-8, -8), Mv(0, -8), Mv(8, -8), Mv(-8, 0), Mv(8, 0),   Mv(-8, 8),    Mv(0, 8),        Mv(8, 8) };
    const int refineTmvpSquareSearchHpelPhase [8]   = {          1,         2,         1,         0,        0,           1,           2,               1 };
    const int refineTmvpSquareSearchBufferOffset[8] = {          0,         0,         1,         0,        1, refineTmvpBufStride, refineTmvpBufStride, refineTmvpBufStride + 1 };
    const int refineTmvpCostLogIndex[8]             = {          0,         2,         0,         1,        3,           0,           4,               0 };
    const Mv  hPelPhaseOffset[3] = { Mv( -8 , 0 ), Mv( -8, -8 ), Mv( 0 , -8 ) };
    for (int phaseIdx = 0 ; phaseIdx < 3 ; phaseIdx++)
    {
      int iWidthExt    = (int)puWidth  + 1 - (     phaseIdx  >> 1);
      int iHeightExt   = (int)puHeight + 1 - ((2 - phaseIdx) >> 1);
      int iWidthOffset = BDMVR_SIMD_IF_FACTOR - ( iWidthExt & ( BDMVR_SIMD_IF_FACTOR - 1 ) );
      iWidthOffset    &= ( BDMVR_SIMD_IF_FACTOR - 1 );
      iWidthExt       += iWidthOffset; // This ensures that iWidthExt is a factor-of-n number, assuming BDMVR_SIMD_IF_FACTOR is equal to n
      PelUnitBuf hPelPredBuf = PelUnitBuf(pu.chromaFormat, PelBuf(m_filteredBlock[phaseIdx][REF_PIC_LIST_1][0], refineTmvpBufStride, iWidthExt, iHeightExt));
      Mv mv = refineTmvpCurBestScaledMv + hPelPhaseOffset[phaseIdx];
      if (dstRefPic.isRefScaled(pu.cs->sps, pu.cs->pps))
      {
        xPredInterBlkRPR(dstRefScalingRatio, *(pu.cs->sps), *(pu.cs->pps), CompArea(COMPONENT_Y, pu.cu->chromaFormat, pu.lumaPos(), Size(iWidthExt, iHeightExt)),
            &dstRefPic, mv, hPelPredBuf.bufs[COMPONENT_Y].buf, hPelPredBuf.bufs[COMPONENT_Y].stride,
            true/*bi*/, wrapRef, pu.cu->slice->clpRng(COMPONENT_Y), InterpolationFilter::Filter::DMVR, false);
      }
      else
      xBDMVRFillBlkPredPelBuffer( pu, dstRefPic, mv, hPelPredBuf, pu.cs->slice->clpRng(COMPONENT_Y) );
    }
    for (int refineTmvpCount = 0; refineTmvpCount < 8; refineTmvpCount++)
    {
      Mv refineTmvpTmpCand = refineTmvpCurBestScaledMv + refineTmvpSquareSearchCandMvOffset[refineTmvpCount];
      refineTmvpTempDist = (refineTmvpTmpCand - scaledColMv).getAbsHor() + (refineTmvpTmpCand - scaledColMv).getAbsVer();
      if (refineTmvpTempDist > refineTmvpBestDist)
      {
        sadbuffer[refineTmvpCostLogIndex[refineTmvpCount]] = (refineTmvpTempDist << 1);
        continue;
      }
      cDistParam.cur.buf = m_filteredBlock[refineTmvpSquareSearchHpelPhase[refineTmvpCount]][REF_PIC_LIST_1][0] + refineTmvpSquareSearchBufferOffset[refineTmvpCount];
      sadbuffer[refineTmvpCostLogIndex[refineTmvpCount]] = (cDistParam.distFunc(cDistParam) >> 1);
      refineTmvpTempDist += sadbuffer[refineTmvpCostLogIndex[refineTmvpCount]];
      if (refineTmvpTempDist < refineTmvpBestDist)
      {
        refineTmvpBestDist = refineTmvpTempDist;
        dstMv = refineTmvpTmpCand;
      }
    }
#if TODO_sps_config
    if (dstMv != scaledColMv && pu.cu->slice->getSPS()->getRefineTmvpCfgIdx() == 0)
    {
      sadbuffer[0] = refineTmvpBestDist - std::abs(dstMv.hor - scaledColMv.hor) - std::abs(dstMv.ver - scaledColMv.ver);
      if (dstMv != refineTmvpCurBestScaledMv)
      {
        for (int phaseIdx = 0 ; phaseIdx < 3 ; phaseIdx += 2)
        {
          int iWidthExt    = (int)puWidth  + 1 - (     phaseIdx  >> 1);
          int iHeightExt   = (int)puHeight + 1 - ((2 - phaseIdx) >> 1);
          int iWidthOffset = BDMVR_SIMD_IF_FACTOR - ( iWidthExt & ( BDMVR_SIMD_IF_FACTOR - 1 ) );
          iWidthOffset    &= ( BDMVR_SIMD_IF_FACTOR - 1 );
          iWidthExt       += iWidthOffset; // This ensures that iWidthExt is a factor-of-n number, assuming BDMVR_SIMD_IF_FACTOR is equal to n
          PelUnitBuf hPelPredBuf = PelUnitBuf(pu.chromaFormat, PelBuf(m_filteredBlock[phaseIdx][REF_PIC_LIST_1][0], refineTmvpBufStride, iWidthExt, iHeightExt));
          Mv mv = dstMv + hPelPhaseOffset[phaseIdx];
          xBDMVRFillBlkPredPelBuffer( pu, dstRefPic, mv, hPelPredBuf, pu.cs->slice->clpRng(COMPONENT_Y) );
        }
        cDistParam.cur.buf = m_filteredBlock[refineTmvpSquareSearchHpelPhase[3]][REF_PIC_LIST_1][0] + refineTmvpSquareSearchBufferOffset[3];
        sadbuffer[1] = (uint64_t)(cDistParam.distFunc(cDistParam) >> 1); // left
        cDistParam.cur.buf = m_filteredBlock[refineTmvpSquareSearchHpelPhase[1]][REF_PIC_LIST_1][0] + refineTmvpSquareSearchBufferOffset[1];
        sadbuffer[2] = (uint64_t)(cDistParam.distFunc(cDistParam) >> 1); // above
        cDistParam.cur.buf = m_filteredBlock[refineTmvpSquareSearchHpelPhase[4]][REF_PIC_LIST_1][0] + refineTmvpSquareSearchBufferOffset[4];
        sadbuffer[3] = (uint64_t)(cDistParam.distFunc(cDistParam) >> 1); // right
        cDistParam.cur.buf = m_filteredBlock[refineTmvpSquareSearchHpelPhase[6]][REF_PIC_LIST_1][0] + refineTmvpSquareSearchBufferOffset[6];
        sadbuffer[4] = (uint64_t)(cDistParam.distFunc(cDistParam) >> 1); // bottom
      }
      int32_t tempDeltaMv[2] = {0, 0};
      xSubPelErrorSrfc(sadbuffer, tempDeltaMv);
      dstMv += Mv(tempDeltaMv[0], tempDeltaMv[1]);
    }
#endif
  }
  // Q-pel search
  if (refineTmvpBestDist >= refineTmvpDistTH
#if TODO_sps_config
      && pu.cu->slice->getSPS()->getRefineTmvpCfgIdx() > 0
#endif
      )
  {
    Mv refineTmvpCurBestScaledMv = dstMv;
    cDistParam.cur.buf = pelBuffer[1];
    const Mv  refineTmvpSquareSearchCandMvOffset[8] = { Mv(-4, -4), Mv(0, -4), Mv(4, -4), Mv(-4, 0), Mv(4, 0), Mv(-4, 4), Mv(0, 4), Mv(4, 4) };
    for (int refineTmvpCount = 0; refineTmvpCount < 8; refineTmvpCount++)
    {
      Mv refineTmvpTmpCand = refineTmvpCurBestScaledMv + refineTmvpSquareSearchCandMvOffset[refineTmvpCount];
      refineTmvpTempDist = (refineTmvpTmpCand - scaledColMv).getAbsHor() + (refineTmvpTmpCand - scaledColMv).getAbsVer();
      if (refineTmvpTempDist > refineTmvpBestDist)
      {
        continue;
      }
      if (dstRefPic.isRefScaled(pu.cs->sps, pu.cs->pps))
      {
        xPredInterBlkRPR(dstRefScalingRatio, *(pu.cs->sps), *(pu.cs->pps), CompArea(COMPONENT_Y, pu.cu->chromaFormat, pu.lumaPos(), pu.lumaSize()),
            &dstRefPic, refineTmvpTmpCand, predBuf[1].bufs[COMPONENT_Y].buf, predBuf[1].bufs[COMPONENT_Y].stride,
            true/*bi*/, wrapRef, pu.cu->slice->clpRng(COMPONENT_Y), InterpolationFilter::Filter::DMVR, false);
      }
      else
      xBDMVRFillBlkPredPelBuffer( pu, dstRefPic, refineTmvpTmpCand, predBuf[1], pu.cs->slice->clpRng(COMPONENT_Y) );
      refineTmvpTempDist += (cDistParam.distFunc(cDistParam) >> 1);
      if (refineTmvpTempDist < refineTmvpBestDist)
      {
        refineTmvpBestDist = refineTmvpTempDist;
        dstMv = refineTmvpTmpCand;
      }
    }
  }
}
#endif
