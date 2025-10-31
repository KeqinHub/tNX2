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
 \file     EncSampleAdaptiveOffset.cpp
 \brief       estimation part of sample adaptive offset class
 */
#include "EncSampleAdaptiveOffset.h"

#include "CommonLib/UnitTools.h"
#include "CommonLib/dtrace_codingstruct.h"
#include "CommonLib/dtrace_buffer.h"
#include "CommonLib/CodingStructure.h"
#if JVET_V0094_AF0112_BILATERAL_FILTER
#include "CommonLib/BilateralFilter.h"
#endif

#include <string.h>
#include <stdlib.h>
#include <stdio.h>
#include <math.h>

//! \ingroup EncoderLib
//! \{


#define SAOCtx(c) SubCtx( Ctx::Sao, c )
#if CCSAO
#include <algorithm>

struct SetIdxCount
{
  uint8_t  setIdx;
  uint16_t count;
};

bool compareSetIdxCount(SetIdxCount a, SetIdxCount b) { return a.count > b.count; }

bool compareCtbCost(CtbCost a, CtbCost b) { return a.cost < b.cost; }
#endif

//! rounding with IBDI
inline double xRoundIbdi2(int bitDepth, double x)
{
#if FULL_NBIT
  return ((x) >= 0 ? ((int)((x) + 0.5)) : ((int)((x) -0.5)));
#else
  if (DISTORTION_PRECISION_ADJUSTMENT(bitDepth) == 0)
  {
    return ((x) >= 0 ? ((int)((x) + 0.5)) : ((int)((x) -0.5)));
  }
  else
  {
    return ((x) > 0) ? (int)(((int)(x) + (1 << (DISTORTION_PRECISION_ADJUSTMENT(bitDepth) - 1)))
                             / (1 << DISTORTION_PRECISION_ADJUSTMENT(bitDepth)))
                     : ((int)(((int)(x) - (1 << (DISTORTION_PRECISION_ADJUSTMENT(bitDepth) - 1)))
                              / (1 << DISTORTION_PRECISION_ADJUSTMENT(bitDepth))));
  }
#endif
}
#if JVET_AJ0237_INTERNAL_12BIT
inline int64_t EncSampleAdaptiveOffset::estSaoDist(int64_t count, int64_t offset, int64_t diffSum, int shift, int bdShift)
#else
inline int64_t EncSampleAdaptiveOffset::estSaoDist(int64_t count, int64_t offset, int64_t diffSum, int shift)
#endif
{
#if JVET_AJ0237_INTERNAL_12BIT
  int64_t tmpOffset = offset << bdShift;
  return ((count * tmpOffset * tmpOffset - diffSum * tmpOffset * 2) >> shift);
#else
  return (( count*offset*offset-diffSum*offset*2 ) >> shift);
#endif
}
inline double xRoundIbdi(int bitDepth, double x)
{
  return (bitDepth > 8 ? xRoundIbdi2(bitDepth, (x)) : ((x)>=0 ? ((int)((x)+0.5)) : ((int)((x)-0.5)))) ;
}

EncSampleAdaptiveOffset::EncSampleAdaptiveOffset() { ::memset(m_saoDisabledRate, 0, sizeof(m_saoDisabledRate)); }

EncSampleAdaptiveOffset::~EncSampleAdaptiveOffset()
{
  destroyEncData();
}

void EncSampleAdaptiveOffset::createEncData(bool isPreDBFSamplesUsed, uint32_t numCTUsPic)
{
  //statistics
  const uint32_t sizeInCtus = numCTUsPic;
  m_statData.resize( sizeInCtus );

  for(uint32_t i=0; i< sizeInCtus; i++)
  {
    m_statData[i] = new StatDataArray[MAX_NUM_COMPONENT];
  }

  if(isPreDBFSamplesUsed)
  {
    m_preDBFstatData.resize( sizeInCtus );
    for(uint32_t i=0; i< sizeInCtus; i++)
    {
      m_preDBFstatData[i] = new StatDataArray[MAX_NUM_COMPONENT];
    }
  }

  for (const auto typeIdc: { SAOModeNewTypes::EO_0, SAOModeNewTypes::EO_90, SAOModeNewTypes::EO_135,
                             SAOModeNewTypes::EO_45, SAOModeNewTypes::BO })
  {
    m_skipLinesR[COMPONENT_Y ][typeIdc]= 5;
    m_skipLinesR[COMPONENT_Cb][typeIdc]= m_skipLinesR[COMPONENT_Cr][typeIdc]= 3;

    m_skipLinesB[COMPONENT_Y ][typeIdc]= 4;
    m_skipLinesB[COMPONENT_Cb][typeIdc]= m_skipLinesB[COMPONENT_Cr][typeIdc]= 2;

    if(isPreDBFSamplesUsed)
    {
      switch (typeIdc)
      {
      case SAOModeNewTypes::EO_0:
        m_skipLinesR[COMPONENT_Y][typeIdc]  = 5;
        m_skipLinesR[COMPONENT_Cb][typeIdc] = m_skipLinesR[COMPONENT_Cr][typeIdc] = 3;

        m_skipLinesB[COMPONENT_Y][typeIdc]  = 3;
        m_skipLinesB[COMPONENT_Cb][typeIdc] = m_skipLinesB[COMPONENT_Cr][typeIdc] = 1;
        break;

      case SAOModeNewTypes::EO_90:
        m_skipLinesR[COMPONENT_Y][typeIdc]  = 4;
        m_skipLinesR[COMPONENT_Cb][typeIdc] = m_skipLinesR[COMPONENT_Cr][typeIdc] = 2;

        m_skipLinesB[COMPONENT_Y][typeIdc]  = 4;
        m_skipLinesB[COMPONENT_Cb][typeIdc] = m_skipLinesB[COMPONENT_Cr][typeIdc] = 2;
        break;

      case SAOModeNewTypes::EO_135:
      case SAOModeNewTypes::EO_45:
        m_skipLinesR[COMPONENT_Y][typeIdc]  = 5;
        m_skipLinesR[COMPONENT_Cb][typeIdc] = m_skipLinesR[COMPONENT_Cr][typeIdc] = 3;

        m_skipLinesB[COMPONENT_Y][typeIdc]  = 4;
        m_skipLinesB[COMPONENT_Cb][typeIdc] = m_skipLinesB[COMPONENT_Cr][typeIdc] = 2;
        break;

      case SAOModeNewTypes::BO:
        m_skipLinesR[COMPONENT_Y][typeIdc]  = 4;
        m_skipLinesR[COMPONENT_Cb][typeIdc] = m_skipLinesR[COMPONENT_Cr][typeIdc] = 2;

        m_skipLinesB[COMPONENT_Y][typeIdc]  = 3;
        m_skipLinesB[COMPONENT_Cb][typeIdc] = m_skipLinesB[COMPONENT_Cr][typeIdc] = 1;
        break;

      default:
        THROW("Not a supported type");
        break;
      }
    }
  }

#if CCSAO
  if (m_createdEnc)
  {
    return;
  }
  m_createdEnc = true;

  //band
  CCSAOSetTypes ccsaoType = CCSAO_SET_TYPE_BAND;
  m_ccSaoStatCtb[ccsaoType] = new CcSaoStatData* [maxCombinations[ccsaoType]];
  for (int candPosY = 0; candPosY < MAX_CCSAO_CAND_POS_Y; candPosY++)
  {
    for (int bandNumY = 1; bandNumY <= MAX_CCSAO_BAND_NUM_Y; bandNumY++)
    {
      for (int bandNumU = 1; bandNumU <= MAX_CCSAO_BAND_NUM_U; bandNumU++)
      {
        for (int bandNumV = 1; bandNumV <= MAX_CCSAO_BAND_NUM_V; bandNumV++)
        {
          int storeIdx = getCcSaoBandStatIdx(candPosY, bandNumY, bandNumU, bandNumV);
          if (bandNumY * bandNumU * bandNumV > MAX_CCSAO_CLASS_NUM)
          {
            m_ccSaoStatCtb[ccsaoType][storeIdx] = nullptr;
          }
          else
          {
            m_ccSaoStatCtb[ccsaoType][storeIdx] = new CcSaoStatData[m_numCTUsInPic];
          }
        }
      }
    }
  }
  //edge
  ccsaoType = CCSAO_SET_TYPE_EDGE;
  m_ccSaoStatCtb[ccsaoType] = new CcSaoStatData * [maxCombinations[ccsaoType]];
  for (int edgeCmp = COMPONENT_Y; edgeCmp < MAX_NUM_COMPONENT; edgeCmp++)
  {
    for (const auto edgeDir : { SAOModeNewTypes::EO_0, SAOModeNewTypes::EO_90, SAOModeNewTypes::EO_135,
                     SAOModeNewTypes::EO_45 })
    {
      for (int edgeIdc = 0; edgeIdc < MAX_CCSAO_EDGE_IDC; edgeIdc++)
      {
        const int edgeNum = g_ccSaoEdgeNum[edgeIdc][0];
        for (int edgeThr = 0; edgeThr < MAX_CCSAO_EDGE_THR; edgeThr++)
        {
          for (int bandIdc = 0; bandIdc < MAX_CCSAO_BAND_IDC; bandIdc++)
          {
            const int bandNum = g_ccSaoBandTab[bandIdc][1];
            int storeIdx = getCcSaoEdgeStatIdx(bandIdc, edgeCmp, edgeIdc, edgeDir, edgeThr);
            if (bandNum * edgeNum > MAX_CCSAO_CLASS_NUM)
            {
              m_ccSaoStatCtb[ccsaoType][storeIdx] = nullptr;
            }
            else
            {
              m_ccSaoStatCtb[ccsaoType][storeIdx] = new CcSaoStatData[m_numCTUsInPic];
            }
          }
        }
      }
    }
  }
  m_ctbCost = new CtbCost[m_numCTUsInPic];

  m_bestCcSaoControl = new uint8_t[m_numCTUsInPic];
  m_tempCcSaoControl = new uint8_t[m_numCTUsInPic];
  m_initCcSaoControl = new uint8_t[m_numCTUsInPic];

  for (int i = 0; i < MAX_CCSAO_SET_NUM; i++)
  {
    m_trainingDistortion[i] = new int64_t[m_numCTUsInPic];
  }
#endif
}

void EncSampleAdaptiveOffset::destroyEncData()
{
  for(uint32_t i=0; i< m_statData.size(); i++)
  {
    delete[] m_statData[i];
  }
  m_statData.clear();


  for(int i=0; i< m_preDBFstatData.size(); i++)
  {
    delete[] m_preDBFstatData[i];
  }
  m_preDBFstatData.clear();
#if CCSAO
  if (!m_createdEnc)
  {
    return;
  }
  m_createdEnc = false;

  if (m_ctbCost)
  {
    delete[] m_ctbCost;
    m_ctbCost = nullptr;
  }

  for (int ccsaoType = 0; ccsaoType < NUM_CCSAO_SET_TYPES; ccsaoType++)
  {
    if (m_ccSaoStatCtb[ccsaoType])
    { 
      for (int storeIdx = 0; storeIdx < maxCombinations[ccsaoType]; storeIdx++)
      {
        if (m_ccSaoStatCtb[ccsaoType][storeIdx])
        {
          delete[] m_ccSaoStatCtb[ccsaoType][storeIdx];
          m_ccSaoStatCtb[ccsaoType][storeIdx] = nullptr;
        }
      }
      delete[] m_ccSaoStatCtb[ccsaoType];
      m_ccSaoStatCtb[ccsaoType] = nullptr;
    }
  }

  if (m_bestCcSaoControl) { delete[] m_bestCcSaoControl; m_bestCcSaoControl = nullptr; }
  if (m_tempCcSaoControl) { delete[] m_tempCcSaoControl; m_tempCcSaoControl = nullptr; }
  if (m_initCcSaoControl) { delete[] m_initCcSaoControl; m_initCcSaoControl = nullptr; }

  for (int i = 0; i < MAX_CCSAO_SET_NUM; i++)
  {
    if (m_trainingDistortion[i]) { delete[] m_trainingDistortion[i]; m_trainingDistortion[i] = nullptr; }
  }
#endif
}

void EncSampleAdaptiveOffset::initCABACEstimator(CABACEncoder *cabacEncoder, CtxPool *ctxPool, Slice *pcSlice)
{
  m_CABACEstimator = cabacEncoder->getCABACEstimator( pcSlice->getSPS() );
  m_ctxPool        = ctxPool;
  m_CABACEstimator->initCtxModels( *pcSlice );
  m_CABACEstimator->resetBits();
}

void EncSampleAdaptiveOffset::SAOProcess(CodingStructure &cs, bool *sliceEnabled, const double *lambdas,
#if ENABLE_QPA
                                         const double lambdaChromaWeight,
#endif
                                         const bool testSAODisableAtPictureLevel, const double saoEncodingRate,
                                         const double saoEncodingRateChroma, const bool isPreDBFSamplesUsed,
                                         bool isGreedyMergeEncoding
#if JVET_V0094_AF0112_BILATERAL_FILTER
                                          ,BIFCabacEst* bifCABACEstimator
#endif
  , bool usingTrueOrg)
{
#if !JVET_V0094_AF0112_BILATERAL_FILTER
  PelUnitBuf org = usingTrueOrg ? cs.getTrueOrgBuf() : cs.getOrgBuf();
#else
  PelUnitBuf org = cs.getOrgBuf();
#endif
  PelUnitBuf res = cs.getRecoBuf();
  PelUnitBuf src = m_tempBuf;
#if !JVET_V0094_AF0112_BILATERAL_FILTER
  // Moved until after the bilateral filter has been initialized
  memcpy(m_lambda, lambdas, sizeof(m_lambda));
#endif

  src.copyFrom(res);

#if JVET_V0094_AF0112_BILATERAL_FILTER
  const PreCalcValues& pcv          = *cs.pcv;
  BifParams&           bifParams    = cs.picture->getBifParam(COMPONENT_Y);
  int                  width        = cs.picture->lwidth();
  int                  height       = cs.picture->lheight();
  int                  block_width  = pcv.maxCUWidth;
  int                  block_height = pcv.maxCUHeight;

  int width_in_blocks  = width / block_width + (width % block_width != 0);
  int height_in_blocks = height / block_height + (height % block_height != 0);

  bifParams.numBlocks = width_in_blocks * height_in_blocks;
  bifParams.ctuOn.resize(bifParams.numBlocks);

  std::fill(bifParams.ctuOn.begin(), bifParams.ctuOn.end(), 0);

  // Currently no RDO to figure out if we should turn CTUs on or off
  bifParams.frmOn    = 1;
  bifParams.allCtuOn = 1;

  if (bifParams.frmOn == 0)
  {
    std::fill(bifParams.ctuOn.begin(), bifParams.ctuOn.end(), 0);
  }
  else if (bifParams.allCtuOn)
  {
    std::fill(bifParams.ctuOn.begin(), bifParams.ctuOn.end(), 1);
  }

  // double MseNoFltFrame = 0;
  // double MseFltDefFrame = 0;
  // double MseFltDefSwitchFrame = 0;
  // int CtuIdx = 0;
#if JVET_X0071_CHROMA_BILATERAL_FILTER
  if (cs.pps->getUseChromaBIF())
  {
    const PreCalcValues& pcv         = *cs.pcv;
    BifParams&           bifParamsCb = cs.picture->getBifParam(COMPONENT_Cb);
    BifParams&           bifParamsCr = cs.picture->getBifParam(COMPONENT_Cr);
    int                  width       = cs.picture->lwidth();
    int                  height      = cs.picture->lheight();
    int                  blockWidth  = pcv.maxCUWidth;
    int                  blockHeight = pcv.maxCUHeight;

    int widthInBlocks  = width / blockWidth + (width % blockWidth != 0);
    int heightInBlocks = height / blockHeight + (height % blockHeight != 0);

    bifParamsCb.numBlocks = widthInBlocks * heightInBlocks;
    bifParamsCr.numBlocks = widthInBlocks * heightInBlocks;

    bifParamsCb.ctuOn.resize(bifParamsCb.numBlocks);
    bifParamsCr.ctuOn.resize(bifParamsCr.numBlocks);
    std::fill(bifParamsCb.ctuOn.begin(), bifParamsCb.ctuOn.end(), 0);
    std::fill(bifParamsCr.ctuOn.begin(), bifParamsCr.ctuOn.end(), 0);
    bifParamsCb.frmOn    = 0;
    bifParamsCr.frmOn    = 0;
    bifParamsCb.allCtuOn = 0;
    bifParamsCr.allCtuOn = 0;

    if (bifParamsCb.frmOn == 0)
    {
      std::fill(bifParamsCb.ctuOn.begin(), bifParamsCb.ctuOn.end(), 0);
    }
    else if (bifParamsCb.allCtuOn)
    {
      std::fill(bifParamsCb.ctuOn.begin(), bifParamsCb.ctuOn.end(), 1);
    }

    if (bifParamsCr.frmOn == 0)
    {
      std::fill(bifParamsCr.ctuOn.begin(), bifParamsCr.ctuOn.end(), 0);
    }
    else if (bifParamsCr.allCtuOn)
    {
      std::fill(bifParamsCr.ctuOn.begin(), bifParamsCr.ctuOn.end(), 1);
    }
  }

  BilateralFilter bilateralFilter;
  if (!cs.sps->getSAOEnabledFlag() && (cs.pps->getUseBIF() || cs.pps->getUseChromaBIF()))
  {
    bilateralFilter.create();
#if JVET_AJ0237_INTERNAL_12BIT
    bilateralFilter.setInternalBitDepth(cs.sps->getBitDepth(ChannelType::LUMA));
#endif
    if (cs.pps->getUseBIF())
    {
      bilateralFilter.bilateralFilterPicRDOperCTU(COMPONENT_Y, cs, src, bifCABACEstimator);   // Filters from src to res
    }
    if (cs.pps->getUseChromaBIF())
    {
      // Cb
      bilateralFilter.bilateralFilterPicRDOperCTU(COMPONENT_Cb, cs, src, bifCABACEstimator);
      // Cr
      bilateralFilter.bilateralFilterPicRDOperCTU(COMPONENT_Cr, cs, src, bifCABACEstimator);
    }
    bilateralFilter.destroy();
    return;
  }
  memcpy(m_lambda, lambdas, sizeof(m_lambda));
#else
  BilateralFilter bilateralFilter;

  // Special case when SAO = 0 and BIF = 1.
  // Just filter reconstruction and return.
  // No need to estimate SAO parameters.
  if (!cs.sps->getSAOEnabledFlag() && cs.pps->getUseBIF())
  {
    bilateralFilter.create();
    bilateralFilter.bilateralFilterPicRDOperCTU(COMPONENT_Y, cs, src, bifCABACEstimator);   // Filters from src to res
    bilateralFilter.destroy();
    return;
  }
  memcpy(m_lambda, lambdas, sizeof(m_lambda));
#endif
#endif

  //collect statistics
#if JVET_V0094_AF0112_BILATERAL_FILTER
#if JVET_X0071_CHROMA_BILATERAL_FILTER
  if (cs.pps->getUseBIF() || cs.pps->getUseChromaBIF())
  {
    bilateralFilter.create();
#if JVET_AJ0237_INTERNAL_12BIT
    bilateralFilter.setInternalBitDepth(cs.sps->getBitDepth(ChannelType::LUMA));
#endif
    if (cs.pps->getUseBIF())
    {
      bilateralFilter.bilateralFilterPicRDOperCTU(COMPONENT_Y, cs, src,
                                                  bifCABACEstimator);   // Filters from src to res'
    }
    if (cs.pps->getUseChromaBIF())
    {
      // Cb
      bilateralFilter.bilateralFilterPicRDOperCTU(COMPONENT_Cb, cs, src, bifCABACEstimator);
      // Cr
      bilateralFilter.bilateralFilterPicRDOperCTU(COMPONENT_Cr, cs, src, bifCABACEstimator);
    }
    getStatistics(m_statData, org, src, res, cs);
    bilateralFilter.destroy();
  }
  else
  {
    getStatistics(m_statData, org, src, src, cs);
  }
#else
  // apply BILAT to res
  if (cs.pps->getUseBIF())
  {
    bilateralFilter.create();
    bilateralFilter.bilateralFilterPicRDOperCTU(COMPONENT_Y, cs, src, bifCABACEstimator);   // Filters from src to res
    getStatistics(m_statData, org, src, res, cs);
    bilateralFilter.destroy();
  }
  else
  {
    getStatistics(m_statData, org, src, src, cs);
  }
#endif
#else
  getStatistics(m_statData, org, src, cs);
#endif

  if(isPreDBFSamplesUsed)
  {
    addPreDBFStatistics(m_statData);
  }

#if JVET_V0094_AF0112_BILATERAL_FILTER
#if JVET_X0071_CHROMA_BILATERAL_FILTER
  if (cs.pps->getUseBIF() || cs.pps->getUseChromaBIF())
  {
    res.copyFrom(src);
  }
#else
  // undo BILAT on res
  if (cs.pps->getUseBIF())
    res.copyFrom(src);
#endif
#endif

  //slice on/off
  decidePicParams(*cs.slice, sliceEnabled, saoEncodingRate, saoEncodingRateChroma);

  //block on/off
  std::vector<SAOBlkParam> reconParams(cs.pcv->sizeInCtus);
  decideBlkParams(cs, sliceEnabled, m_statData, src, res, &reconParams[0], cs.picture->getSAO(),
                  testSAODisableAtPictureLevel,
#if ENABLE_QPA
                  lambdaChromaWeight,
#endif
                  saoEncodingRate, saoEncodingRateChroma, isGreedyMergeEncoding);

  DTRACE_UPDATE(g_trace_ctx, (std::make_pair("poc", cs.slice->getPOC())));
  DTRACE_PIC_COMP(D_REC_CB_LUMA_SAO, cs, cs.getRecoBuf(), COMPONENT_Y);
  DTRACE_PIC_COMP(D_REC_CB_CHROMA_SAO, cs, cs.getRecoBuf(), COMPONENT_Cb);
  DTRACE_PIC_COMP(D_REC_CB_CHROMA_SAO, cs, cs.getRecoBuf(), COMPONENT_Cr);

  DTRACE    ( g_trace_ctx, D_CRC, "SAO" );
  DTRACE_CRC( g_trace_ctx, D_CRC, cs, cs.getRecoBuf() );
}

void EncSampleAdaptiveOffset::getPreDBFStatistics( CodingStructure& cs, bool usingTrueOrg )
{
  PelUnitBuf org = usingTrueOrg ? cs.getTrueOrgBuf() : cs.getOrgBuf();
  PelUnitBuf rec = cs.getRecoBuf();
  getStatistics(m_preDBFstatData, org,
#if JVET_V0094_AF0112_BILATERAL_FILTER
                rec, rec,
#else
                rec,
#endif    
    cs, true);
}

void EncSampleAdaptiveOffset::addPreDBFStatistics(std::vector<StatDataArray *> &blkStats)
{
  const uint32_t numCTUsPic = (uint32_t)blkStats.size();
  for(uint32_t n=0; n< numCTUsPic; n++)
  {
    for(uint32_t compIdx=0; compIdx < MAX_NUM_COMPONENT; compIdx++)
    {
      for (const auto typeIdc: { SAOModeNewTypes::EO_0, SAOModeNewTypes::EO_90, SAOModeNewTypes::EO_135,
                                 SAOModeNewTypes::EO_45, SAOModeNewTypes::BO })
      {
        blkStats[n][compIdx][typeIdc] += m_preDBFstatData[n][compIdx][typeIdc];
      }
    }
  }
}

void EncSampleAdaptiveOffset::getStatistics(std::vector<StatDataArray *> &blkStats, PelUnitBuf &orgYuv,
                                            PelUnitBuf &srcYuv,
#if JVET_V0094_AF0112_BILATERAL_FILTER
                                            PelUnitBuf& bifYuv,
#endif  
  CodingStructure &cs, bool isCalculatePreDeblockSamples)
{
  bool isLeftAvail, isRightAvail, isAboveAvail, isBelowAvail, isAboveLeftAvail, isAboveRightAvail;

  const PreCalcValues& pcv = *cs.pcv;
  const int numberOfComponents = getNumberValidComponents(pcv.chrFormat);

  size_t lineBufferSize = pcv.maxCUWidth + 1;
  if (m_signLineBuf1.size() != lineBufferSize)
  {
    m_signLineBuf1.resize(lineBufferSize);
    m_signLineBuf2.resize(lineBufferSize);
  }

  int ctuRsAddr = 0;
  for( uint32_t yPos = 0; yPos < pcv.lumaHeight; yPos += pcv.maxCUHeight )
  {
    for( uint32_t xPos = 0; xPos < pcv.lumaWidth; xPos += pcv.maxCUWidth )
    {
      const uint32_t width  = (xPos + pcv.maxCUWidth  > pcv.lumaWidth)  ? (pcv.lumaWidth - xPos)  : pcv.maxCUWidth;
      const uint32_t height = (yPos + pcv.maxCUHeight > pcv.lumaHeight) ? (pcv.lumaHeight - yPos) : pcv.maxCUHeight;
      const UnitArea area( cs.area.chromaFormat, Area(xPos , yPos, width, height) );

      deriveLoopFilterBoundaryAvailability(cs, area.Y(), isLeftAvail, isAboveAvail, isAboveLeftAvail);

      //NOTE: The number of skipped lines during gathering CTU statistics depends on the slice boundary availabilities.
      //For simplicity, here only picture boundaries are considered.

      isRightAvail      = (xPos + pcv.maxCUWidth  < pcv.lumaWidth );
      isBelowAvail      = (yPos + pcv.maxCUHeight < pcv.lumaHeight);
      isAboveRightAvail = ((yPos > 0) && (isRightAvail));

      int numHorVirBndry = 0, numVerVirBndry = 0;
      int horVirBndryPos[] = { -1,-1,-1 };
      int verVirBndryPos[] = { -1,-1,-1 };
      int horVirBndryPosComp[] = { -1,-1,-1 };
      int verVirBndryPosComp[] = { -1,-1,-1 };
      bool isCtuCrossedByVirtualBoundaries = isCrossedByVirtualBoundaries(xPos, yPos, width, height, numHorVirBndry, numVerVirBndry, horVirBndryPos, verVirBndryPos, cs.picHeader );

      for(int compIdx = 0; compIdx < numberOfComponents; compIdx++)
      {
        const ComponentID compID = ComponentID(compIdx);
        const CompArea& compArea = area.block( compID );

        ptrdiff_t srcStride  = srcYuv.get(compID).stride;
        Pel* srcBlk     = srcYuv.get(compID).bufAt( compArea );

        ptrdiff_t orgStride  = orgYuv.get(compID).stride;
        Pel* orgBlk     = orgYuv.get(compID).bufAt( compArea );

#if JVET_V0094_AF0112_BILATERAL_FILTER
        ptrdiff_t bifStride = bifYuv.get(compID).stride;
        Pel* bifBlk    = bifYuv.get(compID).bufAt(compArea);
#endif

        for (int i = 0; i < numHorVirBndry; i++)
        {
          horVirBndryPosComp[i] = (horVirBndryPos[i] >> ::getComponentScaleY(compID, area.chromaFormat)) - compArea.y;
        }
        for (int i = 0; i < numVerVirBndry; i++)
        {
          verVirBndryPosComp[i] = (verVirBndryPos[i] >> ::getComponentScaleX(compID, area.chromaFormat)) - compArea.x;
        }

        getBlkStats(compID, cs.sps->getBitDepth(toChannelType(compID)), blkStats[ctuRsAddr][compID], srcBlk, orgBlk,
#if JVET_V0094_AF0112_BILATERAL_FILTER
                    bifBlk, bifStride,
#endif
                    srcStride, orgStride, compArea.width, compArea.height, isLeftAvail, isRightAvail, isAboveAvail,
                    isBelowAvail, isAboveLeftAvail, isAboveRightAvail, isCalculatePreDeblockSamples,
                    isCtuCrossedByVirtualBoundaries, horVirBndryPosComp, verVirBndryPosComp, numHorVirBndry,
                    numVerVirBndry);
      }
      ctuRsAddr++;
    }
  }
}

void EncSampleAdaptiveOffset::decidePicParams(const Slice& slice, bool* sliceEnabled, const double saoEncodingRate, const double saoEncodingRateChroma)
{
  if ( slice.getPendingRasInit() )
  { // reset
    for (int compIdx = 0; compIdx < MAX_NUM_COMPONENT; compIdx++)
    {
      for (int tempLayer = 1; tempLayer < MAX_TLAYER; tempLayer++)
      {
        m_saoDisabledRate[compIdx][tempLayer] = 0.0;
      }
    }
  }

  const int hierPredLayerIdx = slice.getHierPredLayerIdx();

  //decide sliceEnabled[compIdx]
  const int numberOfComponents = m_numberOfComponents;
  for (int compIdx = 0; compIdx < MAX_NUM_COMPONENT; compIdx++)
  {
    sliceEnabled[compIdx] = false;
  }

  for (int compIdx = 0; compIdx < numberOfComponents; compIdx++)
  {
    // reset flags & counters
    sliceEnabled[compIdx] = true;

    if (saoEncodingRate>0.0)
    {
      if (saoEncodingRateChroma>0.0)
      {
        // decide slice-level on/off based on previous results
        if (hierPredLayerIdx > 0
            && (m_saoDisabledRate[compIdx][hierPredLayerIdx - 1]
                > ((compIdx == COMPONENT_Y) ? saoEncodingRate : saoEncodingRateChroma)))
        {
          sliceEnabled[compIdx] = false;
        }
      }
      else
      {
        // decide slice-level on/off based on previous results
        if (hierPredLayerIdx > 0 && (m_saoDisabledRate[COMPONENT_Y][0] > saoEncodingRate))
        {
          sliceEnabled[compIdx] = false;
        }
      }
    }
  }
}

int64_t EncSampleAdaptiveOffset::getDistortion(const int channelBitDepth, SAOModeNewTypes typeIdc, int typeAuxInfo,
                                               int *invQuantOffset, SAOStatData &statData)
{
  int64_t dist = 0;

  const int shift = 2 * DISTORTION_PRECISION_ADJUSTMENT(channelBitDepth);

  switch(typeIdc)
  {
  case SAOModeNewTypes::EO_0:
  case SAOModeNewTypes::EO_90:
  case SAOModeNewTypes::EO_135:
  case SAOModeNewTypes::EO_45:
    for (int offsetIdx = 0; offsetIdx < NUM_SAO_EO_CLASSES; offsetIdx++)
    {
      dist += estSaoDist(statData.count[offsetIdx], invQuantOffset[offsetIdx], statData.diff[offsetIdx], shift);
    }
    break;
  case SAOModeNewTypes::BO:
    for (int offsetIdx = typeAuxInfo; offsetIdx < typeAuxInfo + 4; offsetIdx++)
    {
      const int bandIdx = offsetIdx % NUM_SAO_BO_CLASSES;
      dist += estSaoDist(statData.count[bandIdx], invQuantOffset[bandIdx], statData.diff[bandIdx], shift);
    }
    break;
  default:
    THROW("Not a supported type");
    break;
  }

  return dist;
}

int EncSampleAdaptiveOffset::estIterOffset(SAOModeNewTypes typeIdx, double lambda, int offsetInput, int64_t count,
                                           int64_t diffSum, int shift, int bitIncrease, int64_t &bestDist,
                                           double &bestCost, int offsetTh)
{
  int iterOffset, tempOffset;
  int64_t tempDist, tempRate;
  double tempCost, tempMinCost;
  int offsetOutput = 0;
  iterOffset = offsetInput;
  // Assuming sending quantized value 0 results in zero offset and sending the value zero needs 1 bit. entropy coder can be used to measure the exact rate here.
  tempMinCost = lambda;
  while (iterOffset != 0)
  {
    // Calculate the bits required for signaling the offset
    tempRate = (typeIdx == SAOModeNewTypes::BO) ? (abs((int) iterOffset) + 2) : (abs((int) iterOffset) + 1);
    if (abs((int)iterOffset)==offsetTh) //inclusive
    {
      tempRate --;
    }
    // Do the dequantization before distortion calculation
    tempOffset  = iterOffset << bitIncrease;
    tempDist    = estSaoDist( count, tempOffset, diffSum, shift);
    tempCost    = ((double)tempDist + lambda * (double) tempRate);
    if(tempCost < tempMinCost)
    {
      tempMinCost = tempCost;
      offsetOutput = iterOffset;
      bestDist = tempDist;
      bestCost = tempCost;
    }
    iterOffset = (iterOffset > 0) ? (iterOffset-1):(iterOffset+1);
  }
  return offsetOutput;
}

void EncSampleAdaptiveOffset::deriveOffsets(ComponentID compIdx, const int channelBitDepth, SAOModeNewTypes typeIdc,
                                            SAOStatData &statData, int *quantOffsets, int &typeAuxInfo)
{
  int bitDepth = channelBitDepth;
  int shift = 2 * DISTORTION_PRECISION_ADJUSTMENT(bitDepth);
  int offsetTh = SampleAdaptiveOffset::getMaxOffsetQVal(channelBitDepth);  //inclusive

  ::memset(quantOffsets, 0, sizeof(int)*MAX_NUM_SAO_CLASSES);

  //derive initial offsets
  int numClasses = (typeIdc == SAOModeNewTypes::BO) ? ((int) NUM_SAO_BO_CLASSES) : ((int) NUM_SAO_EO_CLASSES);
  for(int classIdx=0; classIdx< numClasses; classIdx++)
  {
    if ((typeIdc != SAOModeNewTypes::BO) && (classIdx == SAO_CLASS_EO_PLAIN))
    {
      continue; //offset will be zero
    }

    if(statData.count[classIdx] == 0)
    {
      continue; //offset will be zero
    }

    quantOffsets[classIdx] =
      (int) xRoundIbdi(bitDepth, (double)(statData.diff[classIdx] << DISTORTION_PRECISION_ADJUSTMENT(bitDepth))
                                   / (double)(statData.count[classIdx] << m_offsetStepLog2[compIdx]));
    quantOffsets[classIdx] = Clip3(-offsetTh, offsetTh, quantOffsets[classIdx]);
  }

  // adjust offsets
  switch(typeIdc)
  {
  case SAOModeNewTypes::EO_0:
  case SAOModeNewTypes::EO_90:
  case SAOModeNewTypes::EO_135:
  case SAOModeNewTypes::EO_45:
  {
    int64_t classDist;
    double  classCost;
    for (int classIdx = 0; classIdx < NUM_SAO_EO_CLASSES; classIdx++)
    {
      if (classIdx == SAO_CLASS_EO_FULL_VALLEY && quantOffsets[classIdx] < 0)
      {
        quantOffsets[classIdx] = 0;
      }
      if (classIdx == SAO_CLASS_EO_HALF_VALLEY && quantOffsets[classIdx] < 0)
      {
        quantOffsets[classIdx] = 0;
      }
      if (classIdx == SAO_CLASS_EO_HALF_PEAK && quantOffsets[classIdx] > 0)
      {
        quantOffsets[classIdx] = 0;
      }
      if (classIdx == SAO_CLASS_EO_FULL_PEAK && quantOffsets[classIdx] > 0)
      {
        quantOffsets[classIdx] = 0;
      }

      if (quantOffsets[classIdx] != 0)   // iterative adjustment only when derived offset is not zero
      {
        quantOffsets[classIdx] =
          estIterOffset(typeIdc, m_lambda[compIdx], quantOffsets[classIdx], statData.count[classIdx],
                        statData.diff[classIdx], shift, m_offsetStepLog2[compIdx], classDist, classCost, offsetTh);
      }
    }

    typeAuxInfo = 0;
  }
      break;
      case SAOModeNewTypes::BO:
      {
        int64_t  distBOClasses[NUM_SAO_BO_CLASSES];
        double costBOClasses[NUM_SAO_BO_CLASSES];
        ::memset(distBOClasses, 0, sizeof(int64_t)*NUM_SAO_BO_CLASSES);
        for(int classIdx=0; classIdx< NUM_SAO_BO_CLASSES; classIdx++)
        {
          costBOClasses[classIdx]= m_lambda[compIdx];
          if( quantOffsets[classIdx] != 0 ) //iterative adjustment only when derived offset is not zero
          {
            quantOffsets[classIdx] = estIterOffset(
              typeIdc, m_lambda[compIdx], quantOffsets[classIdx], statData.count[classIdx], statData.diff[classIdx],
              shift, m_offsetStepLog2[compIdx], distBOClasses[classIdx], costBOClasses[classIdx], offsetTh);
          }
        }

        //decide the starting band index
        double minCost = MAX_DOUBLE, cost;
        for(int band=0; band< NUM_SAO_BO_CLASSES- 4+ 1; band++)
        {
          cost  = costBOClasses[band  ];
          cost += costBOClasses[band+1];
          cost += costBOClasses[band+2];
          cost += costBOClasses[band+3];

          if(cost < minCost)
          {
            minCost = cost;
            typeAuxInfo = band;
          }
        }
        //clear those unused classes
        int clearQuantOffset[NUM_SAO_BO_CLASSES];
        ::memset(clearQuantOffset, 0, sizeof(int)*NUM_SAO_BO_CLASSES);
        for(int i=0; i< 4; i++)
        {
          int band = (typeAuxInfo+i)%NUM_SAO_BO_CLASSES;
          clearQuantOffset[band] = quantOffsets[band];
        }
        ::memcpy(quantOffsets, clearQuantOffset, sizeof(int)*NUM_SAO_BO_CLASSES);
      }
      break;
    default:
      {
        THROW("Not a supported type");
      }
  }
}

void EncSampleAdaptiveOffset::deriveModeNewRDO(const BitDepths &bitDepths, int ctuRsAddr, MergeBlkParams &mergeList,
                                               bool *sliceEnabled, std::vector<StatDataArray *> &blkStats,
                                               SAOBlkParam &modeParam, double &modeNormCost)
{
  double minCost, cost;
  uint64_t previousFracBits;
  const int numberOfComponents = m_numberOfComponents;

  int64_t dist[MAX_NUM_COMPONENT], modeDist[MAX_NUM_COMPONENT];
  SAOOffset testOffset[MAX_NUM_COMPONENT];
  int invQuantOffset[MAX_NUM_SAO_CLASSES];
  for(int comp=0; comp < MAX_NUM_COMPONENT; comp++)
  {
    modeDist[comp] = 0;
  }

  //pre-encode merge flags
  modeParam[COMPONENT_Y].modeIdc = SAOMode::OFF;
  const TempCtx ctxStartBlk(m_ctxPool, SAOCtx(m_CABACEstimator->getCtx()));
  m_CABACEstimator->sao_block_params(modeParam, bitDepths, sliceEnabled,
                                     (mergeList[SAOModeMergeTypes::LEFT] != nullptr),
                                     (mergeList[SAOModeMergeTypes::ABOVE] != nullptr), true);
  const TempCtx ctxStartLuma(m_ctxPool, SAOCtx(m_CABACEstimator->getCtx()));
  TempCtx       ctxBestLuma(m_ctxPool);

  //------ luma --------//
  {
    const ComponentID compIdx = COMPONENT_Y;
    //"off" case as initial cost
    modeParam[compIdx].modeIdc = SAOMode::OFF;
    m_CABACEstimator->resetBits();
    m_CABACEstimator->sao_offset_params(modeParam[compIdx], compIdx, sliceEnabled[compIdx],
                                        bitDepths[ChannelType::LUMA]);
    modeDist[compIdx] = 0;
    minCost           = m_lambda[compIdx] * (FRAC_BITS_SCALE * m_CABACEstimator->getEstFracBits());
    ctxBestLuma = SAOCtx( m_CABACEstimator->getCtx() );
    if(sliceEnabled[compIdx])
    {
      for (const auto typeIdc: { SAOModeNewTypes::EO_0, SAOModeNewTypes::EO_90, SAOModeNewTypes::EO_135,
                                 SAOModeNewTypes::EO_45, SAOModeNewTypes::BO })
      {
        testOffset[compIdx].modeIdc         = SAOMode::NEW;
        testOffset[compIdx].typeIdc.newType = typeIdc;

        //derive coded offset
        deriveOffsets(compIdx, bitDepths[ChannelType::LUMA], typeIdc, blkStats[ctuRsAddr][compIdx][typeIdc],
                      testOffset[compIdx].offset, testOffset[compIdx].typeAuxInfo);

        //inversed quantized offsets
        invertQuantOffsets(compIdx, typeIdc, testOffset[compIdx].typeAuxInfo, invQuantOffset, testOffset[compIdx].offset);

        //get distortion
        dist[compIdx] =
          getDistortion(bitDepths[ChannelType::LUMA], testOffset[compIdx].typeIdc.newType,
                        testOffset[compIdx].typeAuxInfo, invQuantOffset, blkStats[ctuRsAddr][compIdx][typeIdc]);

        //get rate
        m_CABACEstimator->getCtx() = SAOCtx( ctxStartLuma );
        m_CABACEstimator->resetBits();
        m_CABACEstimator->sao_offset_params(testOffset[compIdx], compIdx, sliceEnabled[compIdx],
                                            bitDepths[ChannelType::LUMA]);
        double rate = FRAC_BITS_SCALE * m_CABACEstimator->getEstFracBits();
        cost = (double)dist[compIdx] + m_lambda[compIdx]*rate;
        if(cost < minCost)
        {
          minCost = cost;
          modeDist[compIdx] = dist[compIdx];
          modeParam[compIdx]= testOffset[compIdx];
          ctxBestLuma = SAOCtx( m_CABACEstimator->getCtx() );
        }
      }
    }
    m_CABACEstimator->getCtx() = SAOCtx( ctxBestLuma );
  }

  //------ chroma --------//
//"off" case as initial cost
  cost = 0;
  previousFracBits = 0;
  m_CABACEstimator->resetBits();
  for(uint32_t componentIndex = COMPONENT_Cb; componentIndex < numberOfComponents; componentIndex++)
  {
    const ComponentID component = ComponentID(componentIndex);

    modeParam[component].modeIdc = SAOMode::OFF;
    modeDist [component]         = 0;
    m_CABACEstimator->sao_offset_params(modeParam[component], component, sliceEnabled[component],
                                        bitDepths[ChannelType::CHROMA]);
    const uint64_t currentFracBits = m_CABACEstimator->getEstFracBits();
    cost += m_lambda[component] * FRAC_BITS_SCALE * (currentFracBits - previousFracBits);
    previousFracBits = currentFracBits;
  }

  minCost = cost;

  //doesn't need to store cabac status here since the whole CTU parameters will be re-encoded at the end of this function

  for (const auto typeIdc: { SAOModeNewTypes::EO_0, SAOModeNewTypes::EO_90, SAOModeNewTypes::EO_135,
                             SAOModeNewTypes::EO_45, SAOModeNewTypes::BO })
  {
    m_CABACEstimator->getCtx() = SAOCtx( ctxBestLuma );
    m_CABACEstimator->resetBits();
    previousFracBits = 0;
    cost = 0;

    for(uint32_t componentIndex = COMPONENT_Cb; componentIndex < numberOfComponents; componentIndex++)
    {
      const ComponentID component = ComponentID(componentIndex);
      if(!sliceEnabled[component])
      {
        testOffset[component].modeIdc = SAOMode::OFF;
        dist[component]= 0;
        continue;
      }
      testOffset[component].modeIdc         = SAOMode::NEW;
      testOffset[component].typeIdc.newType = typeIdc;

      //derive offset & get distortion
      deriveOffsets(component, bitDepths[ChannelType::CHROMA], typeIdc, blkStats[ctuRsAddr][component][typeIdc],
                    testOffset[component].offset, testOffset[component].typeAuxInfo);
      invertQuantOffsets(component, typeIdc, testOffset[component].typeAuxInfo, invQuantOffset, testOffset[component].offset);
      dist[component] = getDistortion(bitDepths[ChannelType::CHROMA], typeIdc, testOffset[component].typeAuxInfo,
                                      invQuantOffset, blkStats[ctuRsAddr][component][typeIdc]);
      m_CABACEstimator->sao_offset_params(testOffset[component], component, sliceEnabled[component],
                                          bitDepths[ChannelType::CHROMA]);
      const uint64_t currentFracBits = m_CABACEstimator->getEstFracBits();
      cost += dist[component] + (m_lambda[component] * FRAC_BITS_SCALE * (currentFracBits - previousFracBits));
      previousFracBits = currentFracBits;
    }

    if(cost < minCost)
    {
      minCost = cost;
      for(uint32_t componentIndex = COMPONENT_Cb; componentIndex < numberOfComponents; componentIndex++)
      {
        modeDist[componentIndex]  = dist[componentIndex];
        modeParam[componentIndex] = testOffset[componentIndex];
      }
    }

  } // SAO_TYPE loop

  //----- re-gen rate & normalized cost----//
  modeNormCost = 0;
  for(uint32_t componentIndex = COMPONENT_Y; componentIndex < numberOfComponents; componentIndex++)
  {
    modeNormCost += (double)modeDist[componentIndex] / m_lambda[componentIndex];
  }

  m_CABACEstimator->getCtx() = SAOCtx( ctxStartBlk );
  m_CABACEstimator->resetBits();
  m_CABACEstimator->sao_block_params(modeParam, bitDepths, sliceEnabled,
                                     (mergeList[SAOModeMergeTypes::LEFT] != nullptr),
                                     (mergeList[SAOModeMergeTypes::ABOVE] != nullptr), false);
  modeNormCost += FRAC_BITS_SCALE * m_CABACEstimator->getEstFracBits();
}

void EncSampleAdaptiveOffset::deriveModeMergeRDO(const BitDepths &bitDepths, int ctuRsAddr, MergeBlkParams &mergeList,
                                                 bool *sliceEnabled, std::vector<StatDataArray *> &blkStats,
                                                 SAOBlkParam &modeParam, double &modeNormCost)
{
  modeNormCost = MAX_DOUBLE;

  double cost;
  SAOBlkParam testBlkParam;
  const int numberOfComponents = m_numberOfComponents;

  const TempCtx ctxStart(m_ctxPool, SAOCtx(m_CABACEstimator->getCtx()));
  TempCtx       ctxBest(m_ctxPool);

  for (const auto mergeType: { SAOModeMergeTypes::LEFT, SAOModeMergeTypes::ABOVE })
  {
    if (mergeList[mergeType] == nullptr)
    {
      continue;
    }

    testBlkParam = *(mergeList[mergeType]);
    //normalized distortion
    double normDist=0;
    for(int compIdx = 0; compIdx < numberOfComponents; compIdx++)
    {
      testBlkParam[compIdx].modeIdc           = SAOMode::MERGE;
      testBlkParam[compIdx].typeIdc.mergeType = mergeType;

      SAOOffset& mergedOffsetParam = (*(mergeList[mergeType]))[compIdx];

      if (mergedOffsetParam.modeIdc != SAOMode::OFF)
      {
        //offsets have been reconstructed. Don't call inversed quantization function.
        normDist +=
          (((double) getDistortion(bitDepths[toChannelType(ComponentID(compIdx))], mergedOffsetParam.typeIdc.newType,
                                   mergedOffsetParam.typeAuxInfo, mergedOffsetParam.offset,
                                   blkStats[ctuRsAddr][compIdx][mergedOffsetParam.typeIdc.newType]))
           / m_lambda[compIdx]);
      }
    }

    //rate
    m_CABACEstimator->getCtx() = SAOCtx( ctxStart );
    m_CABACEstimator->resetBits();
    m_CABACEstimator->sao_block_params(testBlkParam, bitDepths, sliceEnabled,
                                       (mergeList[SAOModeMergeTypes::LEFT] != nullptr),
                                       (mergeList[SAOModeMergeTypes::ABOVE] != nullptr), false);
    double rate = FRAC_BITS_SCALE * m_CABACEstimator->getEstFracBits();
    cost = normDist+rate;

    if(cost < modeNormCost)
    {
      modeNormCost = cost;
      modeParam    = testBlkParam;
      ctxBest      = SAOCtx( m_CABACEstimator->getCtx() );
    }
  }
  if( modeNormCost < MAX_DOUBLE )
  {
    m_CABACEstimator->getCtx() = SAOCtx( ctxBest );
  }
}

void EncSampleAdaptiveOffset::decideBlkParams(CodingStructure &cs, bool *sliceEnabled,
                                              std::vector<StatDataArray *> &blkStats, PelUnitBuf &srcYuv,
                                              PelUnitBuf &resYuv, SAOBlkParam *reconParams, SAOBlkParam *codedParams,
                                              const bool testSAODisableAtPictureLevel,
#if ENABLE_QPA
                                              const double chromaWeight,
#endif
                                              const double saoEncodingRate, const double saoEncodingRateChroma,
                                              const bool isGreedymergeEncoding)

{
  const PreCalcValues& pcv = *cs.pcv;
  bool allBlksDisabled = true;
#if JVET_V0094_AF0112_BILATERAL_FILTER
  if (cs.sps->getSAOEnabledFlag())
  {
    // If SAO is enabled, we should investigate the components.
    // If SAO is disabled, we should stick with allBlksDisabled=true;
#endif
  const uint32_t numberOfComponents = m_numberOfComponents;
  for(uint32_t compId = COMPONENT_Y; compId < numberOfComponents; compId++)
  {
    if (sliceEnabled[compId])
    {
      allBlksDisabled = false;
    }
  }
#if JVET_V0094_AF0112_BILATERAL_FILTER
  }
#endif

#if JVET_V0094_AF0112_BILATERAL_FILTER
  BilateralFilter bilateralFilter;
  bilateralFilter.create();
#if JVET_AJ0237_INTERNAL_12BIT
  bilateralFilter.setInternalBitDepth(cs.sps->getBitDepth(ChannelType::LUMA));
#endif
#endif

  const TempCtx ctxPicStart(m_ctxPool, SAOCtx(m_CABACEstimator->getCtx()));

  SAOBlkParam modeParam;
  double minCost, modeCost;

  double minCost2 = 0;
  std::vector<StatDataArray *> groupBlkStat;
  if (isGreedymergeEncoding)
  {
    groupBlkStat.resize(cs.pcv->sizeInCtus);
    for (uint32_t k = 0; k < cs.pcv->sizeInCtus; k++)
    {
      groupBlkStat[k] = new StatDataArray[MAX_NUM_COMPONENT];
    }
  }
  SAOBlkParam  testBlkParam;
  SAOBlkParam  groupParam;

  MergeBlkParams tempMergeList;
  MergeBlkParams startingMergeList;
  tempMergeList.fill(nullptr);
  startingMergeList.fill(nullptr);

  int     mergeCtuAddr = 1; //Ctu to be merged
  int     groupSize = 1;
  double  cost[2]      = { 0, 0 };
  TempCtx ctxBeforeMerge(m_ctxPool);
  TempCtx ctxAfterMerge(m_ctxPool);

  double totalCost = 0;   // Used if testSAODisableAtPictureLevel==true

  int ctuRsAddr = 0;
#if ENABLE_QPA
  CHECK ((chromaWeight > 0.0) && (cs.slice->getFirstCtuRsAddrInSlice() != 0), "incompatible start CTU address, must be 0");
#endif

  for( uint32_t yPos = 0; yPos < pcv.lumaHeight; yPos += pcv.maxCUHeight )
  {
    for (uint32_t xPos = 0; xPos < pcv.lumaWidth; xPos += pcv.maxCUWidth, ctuRsAddr++)
    {
      if(allBlksDisabled)
      {
        codedParams[ctuRsAddr].reset();
#if JVET_V0094_AF0112_BILATERAL_FILTER
#if JVET_X0071_CHROMA_BILATERAL_FILTER
        if (!cs.pps->getUseBIF() && !cs.pps->getUseChromaBIF())
        {
          continue;
        }
#else
        // In the combined filter, we cannot continue here, even if SAO is
        // turned off for all blocks, since we need to perform the bilateral
        // filter later on (see next JVET_V0094_BILATERAL_FILTER).
        if (!cs.pps->getUseBIF())
        {
          // Unless we are not using BIF. Then it is safe to continue.
          continue;
        }
#endif
#else
        continue;
#endif
      }

      const uint32_t width  = (xPos + pcv.maxCUWidth > pcv.lumaWidth) ? (pcv.lumaWidth - xPos) : pcv.maxCUWidth;
      const uint32_t height = (yPos + pcv.maxCUHeight > pcv.lumaHeight) ? (pcv.lumaHeight - yPos) : pcv.maxCUHeight;
      const UnitArea area(pcv.chrFormat, Area(xPos, yPos, width, height));

      const TempCtx ctxStart(m_ctxPool, SAOCtx(m_CABACEstimator->getCtx()));
      TempCtx       ctxBest(m_ctxPool);

      if (ctuRsAddr == mergeCtuAddr - 1)
      {
        ctxBeforeMerge = SAOCtx(m_CABACEstimator->getCtx());
      }

      //get merge list
      MergeBlkParams mergeList;
      getMergeList(cs, ctuRsAddr, reconParams, mergeList);

      minCost = MAX_DOUBLE;
#if ENABLE_QPA
      if (chromaWeight > 0.0) // temporarily adopt local (CTU-wise) lambdas from QPA
      {
        for (int compIdx = 0; compIdx < MAX_NUM_COMPONENT; compIdx++)
        {
          m_lambda[compIdx] = isLuma((ComponentID) compIdx) ? cs.picture->m_uEnerHpCtu[ctuRsAddr]
                                                            : cs.picture->m_uEnerHpCtu[ctuRsAddr] / chromaWeight;
        }
      }
#endif
      bool firstMode = true;
      for (const auto mode: { SAOMode::NEW, SAOMode::MERGE })
      {
        if (!firstMode)
        {
          m_CABACEstimator->getCtx() = SAOCtx( ctxStart );
        }
        firstMode = false;

        switch (mode)
        {
        case SAOMode::NEW:
          deriveModeNewRDO(cs.sps->getBitDepths(), ctuRsAddr, mergeList, sliceEnabled, blkStats, modeParam, modeCost);
          break;
        case SAOMode::MERGE:
          deriveModeMergeRDO(cs.sps->getBitDepths(), ctuRsAddr, mergeList, sliceEnabled, blkStats, modeParam, modeCost);
          break;
        default:
          THROW("Invalid SAO mode");
          break;
        }

        if (modeCost < minCost)
        {
          minCost                = modeCost;
          codedParams[ctuRsAddr] = modeParam;
          ctxBest                = SAOCtx( m_CABACEstimator->getCtx() );
        }
      }

      if (!isGreedymergeEncoding)
      {
        totalCost += minCost;
      }

      m_CABACEstimator->getCtx() = SAOCtx( ctxBest );

      //apply reconstructed offsets
      reconParams[ctuRsAddr] = codedParams[ctuRsAddr];
      reconstructBlkSAOParam(reconParams[ctuRsAddr], mergeList);

      if (isGreedymergeEncoding)
      {
        if (ctuRsAddr == mergeCtuAddr - 1)
        {
          cost[0]   = minCost;   // previous
          groupSize = 1;
          getMergeList(cs, ctuRsAddr, reconParams, startingMergeList);
        }
        else if (ctuRsAddr == mergeCtuAddr)
        {
          cost[1]  = minCost;
          minCost2 = MAX_DOUBLE;
          for (int tmp = groupSize; tmp >= 0; tmp--)
          {
            for (int compIdx = 0; compIdx < MAX_NUM_COMPONENT; compIdx++)
            {
              for (const auto i: { SAOModeNewTypes::EO_0, SAOModeNewTypes::EO_90, SAOModeNewTypes::EO_135,
                                   SAOModeNewTypes::EO_45, SAOModeNewTypes::BO })
              {
                for (int j = 0; j < MAX_NUM_SAO_CLASSES; j++)
                {
                  if (tmp == groupSize)
                  {
                    groupBlkStat[ctuRsAddr][compIdx][i].count[j] = blkStats[ctuRsAddr - tmp][compIdx][i].count[j];
                    groupBlkStat[ctuRsAddr][compIdx][i].diff[j] = blkStats[ctuRsAddr - tmp][compIdx][i].diff[j];
                  }
                  else
                  {
                    groupBlkStat[ctuRsAddr][compIdx][i].count[j] += blkStats[ctuRsAddr - tmp][compIdx][i].count[j];
                    groupBlkStat[ctuRsAddr][compIdx][i].diff[j] += blkStats[ctuRsAddr - tmp][compIdx][i].diff[j];
                  }
                }
              }
            }
          }

          // Derive new offset for grouped CTUs
          m_CABACEstimator->getCtx() = SAOCtx(ctxBeforeMerge);
          deriveModeNewRDO(cs.sps->getBitDepths(), ctuRsAddr, startingMergeList, sliceEnabled, groupBlkStat, modeParam, modeCost);

          //rate for mergeLeft CTB
          testBlkParam[COMPONENT_Y].modeIdc           = SAOMode::MERGE;
          testBlkParam[COMPONENT_Y].typeIdc.mergeType = SAOModeMergeTypes::LEFT;
          m_CABACEstimator->resetBits();
          m_CABACEstimator->sao_block_params(testBlkParam, cs.sps->getBitDepths(), sliceEnabled, true, false, true);
          double rate = FRAC_BITS_SCALE * m_CABACEstimator->getEstFracBits();
          modeCost += rate * groupSize;
          if (modeCost < minCost2)
          {
            groupParam = modeParam;
            minCost2 = modeCost;
            ctxAfterMerge = SAOCtx(m_CABACEstimator->getCtx());
          }

          // Test merge mode for grouped CTUs
          m_CABACEstimator->getCtx() = SAOCtx(ctxStart);
          deriveModeMergeRDO(cs.sps->getBitDepths(), ctuRsAddr, startingMergeList, sliceEnabled, groupBlkStat, modeParam, modeCost);
          modeCost += rate * groupSize;
          if (modeCost < minCost2)
          {
            minCost2 = modeCost;
            groupParam = modeParam;
            ctxAfterMerge = SAOCtx(m_CABACEstimator->getCtx());
          }

          totalCost += cost[0];
          totalCost += cost[1];

          if ((cost[0] + cost[1]) > minCost2)   // merge current CTU
          {
            //original merge all
            totalCost                          = totalCost - cost[0] - cost[1] + minCost2;
            codedParams[ctuRsAddr - groupSize] = groupParam;
            for (int compIdx = 0; compIdx < MAX_NUM_COMPONENT; compIdx++)
            {
              codedParams[ctuRsAddr][compIdx].modeIdc           = SAOMode::MERGE;
              codedParams[ctuRsAddr][compIdx].typeIdc.mergeType = SAOModeMergeTypes::LEFT;
            }
            for (int i = groupSize; i >= 0; i--) //change previous results
            {
              reconParams[ctuRsAddr - i] = codedParams[ctuRsAddr - i];
              getMergeList(cs, ctuRsAddr - i, reconParams, tempMergeList);
              reconstructBlkSAOParam(reconParams[ctuRsAddr - i], tempMergeList);
            }

            mergeCtuAddr += 1;
            if (mergeCtuAddr % pcv.widthInCtus == 0) //reaching the end of a row
            {
              mergeCtuAddr += 1;
            }
            else //next CTU can be merged with current group
            {
              cost[0] = minCost2;
              groupSize += 1;
            }
            m_CABACEstimator->getCtx() = SAOCtx(ctxAfterMerge);
          }
          else // don't merge current CTU
          {
            mergeCtuAddr += 1;
            // Current block will be the starting block for successive operations
            cost[0] = cost[1];
            getMergeList(cs, ctuRsAddr, reconParams, startingMergeList);
            groupSize = 1;
            m_CABACEstimator->getCtx() = SAOCtx(ctxStart);
            ctxBeforeMerge = SAOCtx(m_CABACEstimator->getCtx());
            m_CABACEstimator->getCtx() = SAOCtx(ctxBest);
            if (mergeCtuAddr% pcv.widthInCtus == 0) //reaching the end of a row
            {
              mergeCtuAddr += 1;
            }
          }   // else, if(cost[0] + cost[1] > minCost2)
        }//else if (ctuRsAddr == mergeCtuAddr)
      }
      else
      {
#if CCSAO
      offsetCTUnoClip(area, srcYuv, resYuv, reconParams[ctuRsAddr], cs);
#if JVET_V0094_AF0112_BILATERAL_FILTER
      if (cs.pps->getUseBIF())
      {
        BifParams& bifParams = cs.picture->getBifParam( COMPONENT_Y );
        for (auto& currCU : cs.traverseCUs(CS::getArea(cs, area, ChannelType::LUMA), ChannelType::LUMA))
        {
          for (auto& currTU : CU::traverseTUs(currCU))
          {
            bool applyBIF = bifParams.ctuOn[ctuRsAddr] && m_bilateralFilter.getApplyBIF(currTU, COMPONENT_Y);
            if (applyBIF)
            {
#if JVET_Z0105_LOOP_FILTER_VIRTUAL_BOUNDARY
              bool clipTop = false, clipBottom = false, clipLeft = false, clipRight = false;
              int  numHorVirBndry = 0, numVerVirBndry = 0;
              int  horVirBndryPos[]               = { 0, 0, 0 };
              int  verVirBndryPos[]               = { 0, 0, 0 };
              bool isTUCrossedByVirtualBoundaries = bilateralFilter.isCrossedByVirtualBoundaries(
                cs, currTU.Y().x, currTU.Y().y, currTU.lumaSize().width, currTU.lumaSize().height, clipTop, clipBottom,
                clipLeft, clipRight, numHorVirBndry, numVerVirBndry, horVirBndryPos, verVirBndryPos);
#endif
              bilateralFilter.bilateralFilterDiamond5x5( COMPONENT_Y, srcYuv, resYuv, currTU.cu->qp, cs.slice->clpRng(COMPONENT_Y), currTU, true
#if JVET_Z0105_LOOP_FILTER_VIRTUAL_BOUNDARY
                , isTUCrossedByVirtualBoundaries, horVirBndryPos, verVirBndryPos, numHorVirBndry, numVerVirBndry, clipTop, clipBottom, clipLeft, clipRight
#endif
              );
            }
          }
        }
      }
#if JVET_X0071_CHROMA_BILATERAL_FILTER
      if(cs.pps->getUseChromaBIF())
      {
        bool isDualTree = CS::isDualITree(cs);
        ChannelType chType = isDualTree ? ChannelType::CHROMA : ChannelType::LUMA;
        bool applyChromaBIF = false;

#if JVET_Z0105_LOOP_FILTER_VIRTUAL_BOUNDARY
        const int chromaScaleX = getChannelTypeScaleX( ChannelType::CHROMA, cs.pcv->chrFormat );
        const int chromaScaleY = getChannelTypeScaleY( ChannelType::CHROMA, cs.pcv->chrFormat );
#endif

        for (auto &currCU : cs.traverseCUs(CS::getArea(cs, area, chType), chType))
        {
          bool chromaValid = currCU.Cb().valid() && currCU.Cr().valid();
          if(!chromaValid)
          {
            continue;
          }
          for (auto &currTU : CU::traverseTUs(currCU))
          {
            for(int compIdx = COMPONENT_Cb ; compIdx < MAX_NUM_COMPONENT; compIdx++)
            {
              ComponentID compID = ComponentID( compIdx );
              BifParams& chromaBifParams = cs.picture->getBifParam( compID );
              bool ctuEnableChromaBIF = chromaBifParams.ctuOn[ctuRsAddr];

              applyChromaBIF = ctuEnableChromaBIF && m_bilateralFilter.getApplyBIF(currTU, compID);
              if(applyChromaBIF)
              {
#if JVET_Z0105_LOOP_FILTER_VIRTUAL_BOUNDARY
                bool      clipTop = false, clipBottom = false, clipLeft = false, clipRight = false;
                int       numHorVirBndry = 0, numVerVirBndry = 0;
                int       horVirBndryPos[]               = { 0, 0, 0 };
                int       verVirBndryPos[]               = { 0, 0, 0 };
                CompArea &myArea                         = currTU.block(compID);
                int       yPos                           = myArea.y << chromaScaleY;
                int       xPos                           = myArea.x << chromaScaleX;
                bool      isTUCrossedByVirtualBoundaries = m_bilateralFilter.isCrossedByVirtualBoundaries(
                  cs, xPos, yPos, myArea.width << chromaScaleX, myArea.height << chromaScaleY, clipTop, clipBottom,
                  clipLeft, clipRight, numHorVirBndry, numVerVirBndry, horVirBndryPos, verVirBndryPos);

#endif
                bilateralFilter.bilateralFilterDiamond5x5(compID, srcYuv, resYuv, currTU.cu->qp, cs.slice->clpRng(compID), currTU, true
#if JVET_Z0105_LOOP_FILTER_VIRTUAL_BOUNDARY
                  , isTUCrossedByVirtualBoundaries, horVirBndryPos, verVirBndryPos, numHorVirBndry, numVerVirBndry, clipTop, clipBottom, clipLeft, clipRight
#endif
                );
              }
            }
          }
        }
      }
#endif
#endif
#else
#if JVET_V0094_AF0112_BILATERAL_FILTER
#if JVET_X0071_CHROMA_BILATERAL_FILTER
        if (cs.pps->getUseBIF() || cs.pps->getUseChromaBIF())
#else
        if (cs.pps->getUseBIF())
#endif
        {
          offsetCTUnoClip(area, srcYuv, resYuv, reconParams[ctuRsAddr], cs);
          // Avoid old slow code
          // offsetCTUonlyBIF(area, srcYuv, resYuv, reconParams[ctuRsAddr], cs);
          // and instead do the code included below.

          // We don't need to clip if SAO was not performed on luma.
          SAOBlkParam mySAOblkParam = cs.picture->getSAO()[ctuRsAddr];
          SAOOffset&  myCtbOffset   = mySAOblkParam[0];
          BifParams&  bifParams     = cs.picture->getBifParam(COMPONENT_Y);

          bool clipLumaIfNoBilat = false;
          if (myCtbOffset.modeIdc != SAOMode::OFF)
            clipLumaIfNoBilat = true;
#if JVET_X0071_CHROMA_BILATERAL_FILTER
          SAOOffset& myCtbOffsetCb = mySAOblkParam[1];
          SAOOffset& myCtbOffsetCr = mySAOblkParam[2];

          bool clipChromaIfNoBilat[MAX_NUM_COMPONENT] = { false };

          if (myCtbOffsetCb.modeIdc != SAOMode::OFF)
          {
            clipChromaIfNoBilat[COMPONENT_Cb] = true;
          }
          if (myCtbOffsetCr.modeIdc != SAOMode::OFF)
          {
            clipChromaIfNoBilat[COMPONENT_Cr] = true;
          }
          if (cs.pps->getUseBIF())
          {
#endif

            for (auto& currCU: cs.traverseCUs(CS::getArea(cs, area, ChannelType::LUMA), ChannelType::LUMA))
            {
              for (auto& currTU: CU::traverseTUs(currCU))
              {
                bool applyBIF = bifParams.ctuOn[ctuRsAddr] && m_bilateralFilter.getApplyBIF(currTU, COMPONENT_Y);

                if (applyBIF)
                {
                  bilateralFilter.bilateralFilterDiamond5x5(
                    COMPONENT_Y, srcYuv, resYuv, currTU.cu->qp, cs.slice->clpRng(COMPONENT_Y), currTU, false);
                }
                else
                {
                  // We don't need to clip if SAO was not performed on luma.
                  if (clipLumaIfNoBilat)
                  {
                    bilateralFilter.clipNotBilaterallyFilteredBlocks(COMPONENT_Y, srcYuv, resYuv,
                                                                     cs.slice->clpRng(COMPONENT_Y), currTU);
                  }
                }
              }
            }
#if JVET_X0071_CHROMA_BILATERAL_FILTER
          }   // BIF LUMA is disabled
          else
          {
            for (auto& currCU: cs.traverseCUs(CS::getArea(cs, area, ChannelType::LUMA), ChannelType::LUMA))
            {
              for (auto& currTU: CU::traverseTUs(currCU))
              {
                if (clipLumaIfNoBilat)
                {
                  m_bilateralFilter.clipNotBilaterallyFilteredBlocks(COMPONENT_Y, srcYuv, resYuv,
                                                                     cs.slice->clpRng(COMPONENT_Y), currTU);
                }
              }
            }
          }
          if (cs.pps->getUseChromaBIF())
          {
            bool        isDualTree     = CS::isDualITree(cs);
            ChannelType chType         = isDualTree ? ChannelType::CHROMA : ChannelType::LUMA;
            bool        applyChromaBIF = false;

            for (auto& currCU: cs.traverseCUs(CS::getArea(cs, area, chType), chType))
            {
              bool chromaValid = currCU.Cb().valid() && currCU.Cr().valid();
              if (!chromaValid)
              {
                continue;
              }
              for (auto& currTU: CU::traverseTUs(currCU))
              {
                for (int compIdx = COMPONENT_Cb; compIdx < MAX_NUM_COMPONENT; compIdx++)
                {
                  ComponentID compID             = ComponentID(compIdx);
                  BifParams&  chromaBifParams    = cs.picture->getBifParam(compID);
                  bool        ctuEnableChromaBIF = chromaBifParams.ctuOn[ctuRsAddr];
                  applyChromaBIF = ctuEnableChromaBIF && m_bilateralFilter.getApplyBIF(currTU, compID);
                  if (applyChromaBIF)
                  {
                    m_bilateralFilter.bilateralFilterDiamond5x5(
                      compID, srcYuv, resYuv, currTU.cu->qp, cs.slice->clpRng(compID), currTU, false);
                  }
                  else
                  {
                    bool useClip = clipChromaIfNoBilat[compID];
                    if (useClip && currTU.blocks[compID].valid())
                    {
                      m_bilateralFilter.clipNotBilaterallyFilteredBlocks(compID, srcYuv, resYuv,
                                                                         cs.slice->clpRng(compID), currTU);
                    }
                  }
                }
              }
            }
          }   // BIF chroma is disabled
          else
          {
            bool        isDualTree = CS::isDualITree(cs);
            ChannelType chType     = isDualTree ? ChannelType::CHROMA : ChannelType::LUMA;

            for (auto& currCU: cs.traverseCUs(CS::getArea(cs, area, chType), chType))
            {
              bool chromaValid = currCU.Cb().valid() && currCU.Cr().valid();
              if (!chromaValid)
              {
                continue;
              }
              for (auto& currTU: CU::traverseTUs(currCU))
              {
                if (clipChromaIfNoBilat[COMPONENT_Cb] && currTU.blocks[COMPONENT_Cb].valid())
                {
                  m_bilateralFilter.clipNotBilaterallyFilteredBlocks(COMPONENT_Cb, srcYuv, resYuv,
                                                                     cs.slice->clpRng(COMPONENT_Cb), currTU);
                }
                if (clipChromaIfNoBilat[COMPONENT_Cr] && currTU.blocks[COMPONENT_Cr].valid())
                {
                  m_bilateralFilter.clipNotBilaterallyFilteredBlocks(COMPONENT_Cr, srcYuv, resYuv,
                                                                     cs.slice->clpRng(COMPONENT_Cr), currTU);
                }
              }
            }
          }
#endif
        }
        else
        {
          // We do not do BIF for this sequence, so we can use the regular SAO function
          offsetCTU(area, srcYuv, resYuv, reconParams[ctuRsAddr], cs);
        }
#else
        offsetCTU(area, srcYuv, resYuv, reconParams[ctuRsAddr], cs);
#endif
#endif
      }
    }   // ctuRsAddr
  }

#if ENABLE_QPA
  // restore global lambdas (might be unnecessary)
  if (chromaWeight > 0.0)
  {
    memcpy(m_lambda, cs.slice->getLambdas(), sizeof(m_lambda));
  }
#endif
  //reconstruct
#if JVET_V0094_AF0112_BILATERAL_FILTER
#if JVET_X0071_CHROMA_BILATERAL_FILTER
  if (isGreedymergeEncoding || (cs.pps->getUseBIF() && allBlksDisabled)
      || (cs.pps->getUseChromaBIF() && allBlksDisabled))
#else
  if (isGreedymergeEncoding || (cs.pps->getUseBIF() && allBlksDisabled))
#endif
#else
  if (isGreedymergeEncoding)
#endif
  {
    ctuRsAddr = 0;
    for (uint32_t yPos = 0; yPos < pcv.lumaHeight; yPos += pcv.maxCUHeight)
    {
      for (uint32_t xPos = 0; xPos < pcv.lumaWidth; xPos += pcv.maxCUWidth)
      {
        const uint32_t width = (xPos + pcv.maxCUWidth > pcv.lumaWidth) ? (pcv.lumaWidth - xPos) : pcv.maxCUWidth;
        const uint32_t height = (yPos + pcv.maxCUHeight > pcv.lumaHeight) ? (pcv.lumaHeight - yPos) : pcv.maxCUHeight;

        const UnitArea area(pcv.chrFormat, Area(xPos, yPos, width, height));

#if JVET_V0094_AF0112_BILATERAL_FILTER
        if (cs.pps->getUseBIF())
        {
          resYuv.subBuf(area).bufs[COMPONENT_Y].copyFrom(srcYuv.subBuf(area).bufs[COMPONENT_Y]);
        }
#if JVET_X0071_CHROMA_BILATERAL_FILTER
        if (cs.pps->getUseChromaBIF())
        {
          resYuv.subBuf(area).bufs[COMPONENT_Cb].copyFrom(srcYuv.subBuf(area).bufs[COMPONENT_Cb]);
          resYuv.subBuf(area).bufs[COMPONENT_Cr].copyFrom(srcYuv.subBuf(area).bufs[COMPONENT_Cr]);
        }
#endif
#endif
#if CCSAO
        offsetCTUnoClip(area, srcYuv, resYuv, reconParams[ctuRsAddr], cs);
#if JVET_V0094_AF0112_BILATERAL_FILTER
        if (cs.pps->getUseBIF())
        {
          BifParams& bifParams = cs.picture->getBifParam( COMPONENT_Y );
          for (auto& currCU : cs.traverseCUs(CS::getArea(cs, area, ChannelType::LUMA), ChannelType::LUMA))
          {
            for (auto& currTU : CU::traverseTUs(currCU))
            {
              bool applyBIF = bifParams.ctuOn[ctuRsAddr] && m_bilateralFilter.getApplyBIF(currTU, COMPONENT_Y);
              if (applyBIF)
              {
#if JVET_Z0105_LOOP_FILTER_VIRTUAL_BOUNDARY
                bool clipTop = false, clipBottom = false, clipLeft = false, clipRight = false;
                int  numHorVirBndry = 0, numVerVirBndry = 0;
                int  horVirBndryPos[]               = { 0, 0, 0 };
                int  verVirBndryPos[]               = { 0, 0, 0 };
                bool isTUCrossedByVirtualBoundaries = bilateralFilter.isCrossedByVirtualBoundaries(
                  cs, currTU.Y().x, currTU.Y().y, currTU.lumaSize().width, currTU.lumaSize().height, clipTop,
                  clipBottom, clipLeft, clipRight, numHorVirBndry, numVerVirBndry, horVirBndryPos, verVirBndryPos);
#endif

                bilateralFilter.bilateralFilterDiamond5x5( COMPONENT_Y, srcYuv, resYuv, currTU.cu->qp, cs.slice->clpRng(COMPONENT_Y), currTU, true
#if JVET_Z0105_LOOP_FILTER_VIRTUAL_BOUNDARY
                  , isTUCrossedByVirtualBoundaries, horVirBndryPos, verVirBndryPos, numHorVirBndry, numVerVirBndry, clipTop, clipBottom, clipLeft, clipRight
#endif
                );
              }
            }
          }
        }
#if JVET_X0071_CHROMA_BILATERAL_FILTER
        if(cs.pps->getUseChromaBIF())
        {
          bool isDualTree = CS::isDualITree(cs);
          ChannelType chType = isDualTree ? ChannelType::CHROMA : ChannelType::LUMA;
          bool applyChromaBIF = false;
#if JVET_Z0105_LOOP_FILTER_VIRTUAL_BOUNDARY
          const int chromaScaleX = getChannelTypeScaleX( ChannelType::CHROMA, cs.pcv->chrFormat );
          const int chromaScaleY = getChannelTypeScaleY( ChannelType::CHROMA, cs.pcv->chrFormat );
#endif

          for (auto &currCU : cs.traverseCUs(CS::getArea(cs, area, chType), chType))
          {
            bool chromaValid = currCU.Cb().valid() && currCU.Cr().valid();
            if(!chromaValid)
            {
              continue;
            }

            for (auto &currTU : CU::traverseTUs(currCU))
            {
              for(int compIdx = COMPONENT_Cb; compIdx < MAX_NUM_COMPONENT; compIdx++)
              {
                ComponentID compID = ComponentID( compIdx );
                BifParams& chromaBifParams = cs.picture->getBifParam( compID );
                bool ctuEnableChromaBIF = chromaBifParams.ctuOn[ctuRsAddr];

                applyChromaBIF = ctuEnableChromaBIF && m_bilateralFilter.getApplyBIF(currTU, compID);
                if(applyChromaBIF)
                {
#if JVET_Z0105_LOOP_FILTER_VIRTUAL_BOUNDARY
                  bool      clipTop = false, clipBottom = false, clipLeft = false, clipRight = false;
                  int       numHorVirBndry = 0, numVerVirBndry = 0;
                  int       horVirBndryPos[]               = { 0, 0, 0 };
                  int       verVirBndryPos[]               = { 0, 0, 0 };
                  CompArea &myArea                         = currTU.block(compID);
                  int       yPos                           = myArea.y << chromaScaleY;
                  int       xPos                           = myArea.x << chromaScaleX;
                  bool      isTUCrossedByVirtualBoundaries = m_bilateralFilter.isCrossedByVirtualBoundaries(
                    cs, xPos, yPos, myArea.width << chromaScaleX, myArea.height << chromaScaleY, clipTop, clipBottom,
                    clipLeft, clipRight, numHorVirBndry, numVerVirBndry, horVirBndryPos, verVirBndryPos);

#endif
                  bilateralFilter.bilateralFilterDiamond5x5(compID, srcYuv, resYuv, currTU.cu->qp, cs.slice->clpRng(compID), currTU, true
#if JVET_Z0105_LOOP_FILTER_VIRTUAL_BOUNDARY
                    , isTUCrossedByVirtualBoundaries, horVirBndryPos, verVirBndryPos, numHorVirBndry, numVerVirBndry, clipTop, clipBottom, clipLeft, clipRight
#endif
                  );
                }
              }
            }
          }
        }
#endif
#endif
#else
#if JVET_V0094_AF0112_BILATERAL_FILTER
#if JVET_X0071_CHROMA_BILATERAL_FILTER
        if (cs.pps->getUseBIF() || cs.pps->getUseChromaBIF())
        {
          offsetCTUnoClip(area, srcYuv, resYuv, reconParams[ctuRsAddr], cs);
          SAOBlkParam mySAOblkParam = cs.picture->getSAO()[ctuRsAddr];
          SAOOffset&  myCtbOffset   = mySAOblkParam[0];
          BifParams&  bifParams     = cs.picture->getBifParam(COMPONENT_Y);

          bool clipLumaIfNoBilat = false;
          if (myCtbOffset.modeIdc != SAOMode::OFF)
          {
            clipLumaIfNoBilat = true;
          }

          SAOOffset& myCtbOffsetCb                          = mySAOblkParam[1];
          SAOOffset& myCtbOffsetCr                          = mySAOblkParam[2];
          bool       clipChromaIfNoBilat[MAX_NUM_COMPONENT] = { false };

          if (myCtbOffsetCb.modeIdc != SAOMode::OFF)
          {
            clipChromaIfNoBilat[COMPONENT_Cb] = true;
          }
          if (myCtbOffsetCr.modeIdc != SAOMode::OFF)
          {
            clipChromaIfNoBilat[COMPONENT_Cr] = true;
          }
          if (cs.pps->getUseBIF())
          {
            for (auto& currCU: cs.traverseCUs(CS::getArea(cs, area, ChannelType::LUMA), ChannelType::LUMA))
            {
              for (auto& currTU: CU::traverseTUs(currCU))
              {
                bool applyBIF = bifParams.ctuOn[ctuRsAddr] && m_bilateralFilter.getApplyBIF(currTU, COMPONENT_Y);
                if (applyBIF)
                {
                  bilateralFilter.bilateralFilterDiamond5x5(
                    COMPONENT_Y, srcYuv, resYuv, currTU.cu->qp, cs.slice->clpRng(COMPONENT_Y), currTU, false);
                }
                else
                {
                  // We don't need to clip if SAO was not performed on luma.
                  if (clipLumaIfNoBilat)
                  {
                    bilateralFilter.clipNotBilaterallyFilteredBlocks(COMPONENT_Y, srcYuv, resYuv,
                                                                     cs.slice->clpRng(COMPONENT_Y), currTU);
                  }
                }
              }
            }
          }
          else
          {
            for (auto& currCU: cs.traverseCUs(CS::getArea(cs, area, ChannelType::LUMA), ChannelType::LUMA))
            {
              for (auto& currTU: CU::traverseTUs(currCU))
              {
                if (clipLumaIfNoBilat)
                {
                  bilateralFilter.clipNotBilaterallyFilteredBlocks(COMPONENT_Y, srcYuv, resYuv,
                                                                   cs.slice->clpRng(COMPONENT_Y), currTU);
                }
              }
            }
          }

          if (cs.pps->getUseChromaBIF())
          {
            bool        isDualTree     = CS::isDualITree(cs);
            ChannelType chType         = isDualTree ? ChannelType::CHROMA : ChannelType::LUMA;
            bool        applyChromaBIF = false;

            for (auto& currCU: cs.traverseCUs(CS::getArea(cs, area, chType), chType))
            {
              bool chromaValid = currCU.Cb().valid() && currCU.Cr().valid();
              if (!chromaValid)
              {
                continue;
              }
              for (auto& currTU: CU::traverseTUs(currCU))
              {
                for (int compIdx = COMPONENT_Cb; compIdx < MAX_NUM_COMPONENT; compIdx++)
                {
                  ComponentID compID             = ComponentID(compIdx);
                  BifParams&  chromaBifParams    = cs.picture->getBifParam(compID);
                  bool        ctuEnableChromaBIF = chromaBifParams.ctuOn[ctuRsAddr];

                  applyChromaBIF = ctuEnableChromaBIF && m_bilateralFilter.getApplyBIF(currTU, compID);
                  if (applyChromaBIF)
                  {
                    bilateralFilter.bilateralFilterDiamond5x5(
                      compID, srcYuv, resYuv, currTU.cu->qp, cs.slice->clpRng(compID), currTU, false);
                  }
                  else
                  {
                    bool useClip = clipChromaIfNoBilat[compID];
                    if (useClip && currTU.blocks[compIdx].valid())
                    {
                      bilateralFilter.clipNotBilaterallyFilteredBlocks(compID, srcYuv, resYuv, cs.slice->clpRng(compID),
                                                                       currTU);
                    }
                  }
                }
              }
            }
          }
          else
          {
            bool        isDualTree = CS::isDualITree(cs);
            ChannelType chType     = isDualTree ? ChannelType::CHROMA : ChannelType::LUMA;

            for (auto& currCU: cs.traverseCUs(CS::getArea(cs, area, chType), chType))
            {
              bool chromaValid = currCU.Cb().valid() && currCU.Cr().valid();
              if (!chromaValid)
              {
                continue;
              }
              for (auto& currTU: CU::traverseTUs(currCU))
              {
                if (clipChromaIfNoBilat[COMPONENT_Cb] && currTU.blocks[COMPONENT_Cb].valid())
                {
                  bilateralFilter.clipNotBilaterallyFilteredBlocks(COMPONENT_Cb, srcYuv, resYuv,
                                                                   cs.slice->clpRng(COMPONENT_Cb), currTU);
                }
                if (clipChromaIfNoBilat[COMPONENT_Cr] && currTU.blocks[COMPONENT_Cr].valid())
                {
                  bilateralFilter.clipNotBilaterallyFilteredBlocks(COMPONENT_Cr, srcYuv, resYuv,
                                                                   cs.slice->clpRng(COMPONENT_Cr), currTU);
                }
              }
            }
          }
        }   // BIF = 1 OR CBIF = 1
        else
        {
          offsetCTU(area, srcYuv, resYuv, reconParams[ctuRsAddr], cs);
        }
#else
        if (cs.pps->getUseBIF())
        {
          offsetCTUnoClip(area, srcYuv, resYuv, reconParams[ctuRsAddr], cs);

          // Avoid old slow code
          // offsetCTUonlyBIF(area, srcYuv, resYuv, reconParams[ctuRsAddr], cs);
          // and instead do the code included below.

          // We don't need to clip if SAO was not performed on luma.
          SAOBlkParam mySAOblkParam = cs.picture->getSAO()[ctuRsAddr];
          SAOOffset&  myCtbOffset   = mySAOblkParam[0];
          BifParams&  bifParams     = cs.picture->getBifParam(COMPONENT_Y);

          bool clipLumaIfNoBilat = false;
          if (myCtbOffset.modeIdc != SAOMode::OFF)
          {
            clipLumaIfNoBilat = true;
          }

          for (auto& currCU: cs.traverseCUs(CS::getArea(cs, area, ChannelType::LUMA), ChannelType::LUMA))
          {
            for (auto& currTU: CU::traverseTUs(currCU))
            {
              bool applyBIF = bifParams.ctuOn[ctuRsAddr] && m_bilateralFilter.getApplyBIF(currTU, COMPONENT_Y);
              if (applyBIF)
              {

                bilateralFilter.bilateralFilterDiamond5x5(
                  COMPONENT_Y, srcYuv, resYuv, currTU.cu->qp, cs.slice->clpRng(COMPONENT_Y), currTU, false);
              }
              else
              {
                // We don't need to clip if SAO was not performed on luma.
                if (clipLumaIfNoBilat)
                {
                  bilateralFilter.clipNotBilaterallyFilteredBlocks(COMPONENT_Y, srcYuv, resYuv,
                                                                   cs.slice->clpRng(COMPONENT_Y), currTU);
                }
              }
            }
          }
        }
        else
        {
          // We do not use BIF so we can use the regular SAO function call
          offsetCTU(area, srcYuv, resYuv, reconParams[ctuRsAddr], cs);
        }
#endif
#else
        offsetCTU(area, srcYuv, resYuv, reconParams[ctuRsAddr], cs);
#endif
#endif
        ctuRsAddr++;
      }
    }
    //delete memory
#if JVET_V0094_AF0112_BILATERAL_FILTER
#if JVET_X0071_CHROMA_BILATERAL_FILTER
    if (!(cs.pps->getUseBIF()) || !(cs.pps->getUseChromaBIF()) || !allBlksDisabled)
    {
#else
    if (!(cs.pps->getUseBIF()) || !allBlksDisabled)
    {
#endif
#endif
    for (uint32_t i = 0; i< groupBlkStat.size(); i++)
    {
      delete[] groupBlkStat[i];
    }
    groupBlkStat.clear();
#if JVET_V0094_AF0112_BILATERAL_FILTER
    }
#endif
  }
  if (!allBlksDisabled && (totalCost >= 0)
      && testSAODisableAtPictureLevel)   // SAO has not beneficial in this case - disable it
  {
    for( ctuRsAddr = 0; ctuRsAddr < pcv.sizeInCtus; ctuRsAddr++)
    {
      codedParams[ctuRsAddr].reset();
    }

    for (uint32_t componentIndex = 0; componentIndex < MAX_NUM_COMPONENT; componentIndex++)
    {
      sliceEnabled[componentIndex] = false;
    }
    m_CABACEstimator->getCtx() = SAOCtx(ctxPicStart);

    resYuv.copyFrom(srcYuv);
  }

  disabledRate(cs, reconParams, saoEncodingRate, saoEncodingRateChroma);

#if JVET_V0094_AF0112_BILATERAL_FILTER
  bilateralFilter.destroy();
#endif
}

void EncSampleAdaptiveOffset::disabledRate(CodingStructure &cs, SAOBlkParam *reconParams, const double saoEncodingRate,
                                           const double saoEncodingRateChroma)
{
  if (saoEncodingRate > 0.0)
  {
    const PreCalcValues& pcv = *cs.pcv;

    const uint32_t numberOfComponents = getNumberValidComponents( cs.picture->chromaFormat );

    const int hierPredLayerIdx = cs.slice->getHierPredLayerIdx();

    int numCtusForSAOOff[MAX_NUM_COMPONENT];

    for (int compIdx = 0; compIdx < numberOfComponents; compIdx++)
    {
      numCtusForSAOOff[compIdx] = 0;
      for( int ctuRsAddr=0; ctuRsAddr< pcv.sizeInCtus; ctuRsAddr++)
      {
        if (reconParams[ctuRsAddr][compIdx].modeIdc == SAOMode::OFF)
        {
          numCtusForSAOOff[compIdx]++;
        }
      }
    }
    if (saoEncodingRateChroma > 0.0)
    {
      for (int compIdx = 0; compIdx < numberOfComponents; compIdx++)
      {
        m_saoDisabledRate[compIdx][hierPredLayerIdx] = (double) numCtusForSAOOff[compIdx] / (double) pcv.sizeInCtus;
      }
    }
    else if (hierPredLayerIdx == 0)
    {
      m_saoDisabledRate[COMPONENT_Y][0] =
        (double) (numCtusForSAOOff[COMPONENT_Y] + numCtusForSAOOff[COMPONENT_Cb] + numCtusForSAOOff[COMPONENT_Cr])
        / (double) (pcv.sizeInCtus * 3);
    }
  }
}

void EncSampleAdaptiveOffset::getBlkStats(const ComponentID compIdx, const int channelBitDepth,
                                          StatDataArray &statsDataTypes, Pel *srcBlk, Pel *orgBlk,
#if JVET_V0094_AF0112_BILATERAL_FILTER
                          Pel* bifBlk, ptrdiff_t bifStride,
#endif
  ptrdiff_t srcStride,
                                          ptrdiff_t orgStride, int width, int height, bool isLeftAvail,
                                          bool isRightAvail, bool isAboveAvail, bool isBelowAvail,
                                          bool isAboveLeftAvail, bool isAboveRightAvail,
                                          bool isCalculatePreDeblockSamples, bool isCtuCrossedByVirtualBoundaries,
                                          int horVirBndryPos[], int verVirBndryPos[], int numHorVirBndry,
                                          int numVerVirBndry)
{
  int x,y, startX, startY, endX, endY, edgeType, firstLineStartX, firstLineEndX;
  int8_t signLeft, signRight, signDown;
  int64_t *diff, *count;
  Pel *srcLine, *orgLine;
#if JVET_V0094_AF0112_BILATERAL_FILTER
  Pel* bifLine;
#endif
  const EnumArray<int, SAOModeNewTypes> &skipLinesR = m_skipLinesR[compIdx];
  const EnumArray<int, SAOModeNewTypes> &skipLinesB = m_skipLinesB[compIdx];

  for (const auto typeIdx: { SAOModeNewTypes::EO_0, SAOModeNewTypes::EO_90, SAOModeNewTypes::EO_135,
                             SAOModeNewTypes::EO_45, SAOModeNewTypes::BO })
  {
    SAOStatData &statsData = statsDataTypes[typeIdx];
    statsData.reset();

    srcLine = srcBlk;
    orgLine = orgBlk;
#if JVET_V0094_AF0112_BILATERAL_FILTER
    bifLine = bifBlk;
#endif
    diff    = statsData.diff;
    count   = statsData.count;
    switch(typeIdx)
    {
    case SAOModeNewTypes::EO_0:
    {
      diff += 2;
      count += 2;

      endY   = isBelowAvail ? (height - skipLinesB[typeIdx]) : height;
      startX = !isCalculatePreDeblockSamples ? (isLeftAvail ? 0 : 1)
                                             : (isRightAvail ? (width - skipLinesR[typeIdx]) : (width - 1));
      endX   = !isCalculatePreDeblockSamples ? (isRightAvail ? (width - skipLinesR[typeIdx]) : (width - 1))
                                             : (isRightAvail ? width : (width - 1));

      for (y = 0; y < endY; y++)
      {
        signLeft = (int8_t) sgn(srcLine[startX] - srcLine[startX - 1]);
        for (x = startX; x < endX; x++)
        {
          signRight = (int8_t) sgn(srcLine[x] - srcLine[x + 1]);
          if (isCtuCrossedByVirtualBoundaries
              && isProcessDisabled(x, y, numVerVirBndry, 0, verVirBndryPos, horVirBndryPos))
          {
            signLeft = -signRight;
            continue;
          }
          edgeType = signRight + signLeft;
          signLeft = -signRight;

#if JVET_V0094_AF0112_BILATERAL_FILTER
          diff[edgeType] += (orgLine[x] - bifLine[x]);
#else
          diff[edgeType] += (orgLine[x] - srcLine[x]);
#endif
          count[edgeType]++;
        }
        srcLine += srcStride;
        orgLine += orgStride;
#if JVET_V0094_AF0112_BILATERAL_FILTER
        bifLine += bifStride;
#endif
      }
      if (isCalculatePreDeblockSamples)
      {
        if (isBelowAvail)
        {
          startX = isLeftAvail ? 0 : 1;
          endX   = isRightAvail ? width : (width - 1);

          for (y = 0; y < skipLinesB[typeIdx]; y++)
          {
            signLeft = (int8_t) sgn(srcLine[startX] - srcLine[startX - 1]);
            for (x = startX; x < endX; x++)
            {
              signRight = (int8_t) sgn(srcLine[x] - srcLine[x + 1]);
              if (isCtuCrossedByVirtualBoundaries
                  && isProcessDisabled(x, endY + y, numVerVirBndry, 0, verVirBndryPos, horVirBndryPos))
              {
                signLeft = -signRight;
                continue;
              }
              edgeType = signRight + signLeft;
              signLeft = -signRight;

#if JVET_V0094_AF0112_BILATERAL_FILTER
              diff[edgeType] += (orgLine[x] - bifLine[x]);
#else
              diff[edgeType] += (orgLine[x] - srcLine[x]);
#endif
              count[edgeType]++;
            }
            srcLine += srcStride;
            orgLine += orgStride;
#if JVET_V0094_AF0112_BILATERAL_FILTER
            bifLine += bifStride;
#endif
          }
        }
      }
      break;
    }
    case SAOModeNewTypes::EO_90:
    {
      diff += 2;
      count += 2;
      int8_t *signUpLine = m_signLineBuf1.data();

      startX = (!isCalculatePreDeblockSamples) ? 0 : (isRightAvail ? (width - skipLinesR[typeIdx]) : width);
      startY = isAboveAvail ? 0 : 1;
      endX   = (!isCalculatePreDeblockSamples) ? (isRightAvail ? (width - skipLinesR[typeIdx]) : width) : width;
      endY   = isBelowAvail ? (height - skipLinesB[typeIdx]) : (height - 1);
      if (!isAboveAvail)
      {
        srcLine += srcStride;
        orgLine += orgStride;
#if JVET_V0094_AF0112_BILATERAL_FILTER
        bifLine += bifStride;
#endif
      }

      Pel *srcLineAbove = srcLine - srcStride;
      for (x = startX; x < endX; x++)
      {
        signUpLine[x] = (int8_t) sgn(srcLine[x] - srcLineAbove[x]);
      }

      Pel *srcLineBelow;
      for (y = startY; y < endY; y++)
      {
        srcLineBelow = srcLine + srcStride;

        for (x = startX; x < endX; x++)
        {
          signDown = (int8_t) sgn(srcLine[x] - srcLineBelow[x]);
          if (isCtuCrossedByVirtualBoundaries
              && isProcessDisabled(x, y, 0, numHorVirBndry, verVirBndryPos, horVirBndryPos))
          {
            signUpLine[x] = -signDown;
            continue;
          }
          edgeType      = signDown + signUpLine[x];
          signUpLine[x] = -signDown;

#if JVET_V0094_AF0112_BILATERAL_FILTER
          diff[edgeType] += (orgLine[x] - bifLine[x]);
#else
          diff[edgeType] += (orgLine[x] - srcLine[x]);

#endif
          count[edgeType]++;
        }
        srcLine += srcStride;
        orgLine += orgStride;
#if JVET_V0094_AF0112_BILATERAL_FILTER
        bifLine += bifStride;
#endif
      }
      if (isCalculatePreDeblockSamples)
      {
        if (isBelowAvail)
        {
          startX = 0;
          endX   = width;

          for (y = 0; y < skipLinesB[typeIdx]; y++)
          {
            srcLineBelow = srcLine + srcStride;
            srcLineAbove = srcLine - srcStride;

            for (x = startX; x < endX; x++)
            {
              if (isCtuCrossedByVirtualBoundaries
                  && isProcessDisabled(x, y + endY, 0, numHorVirBndry, verVirBndryPos, horVirBndryPos))
              {
                continue;
              }
              edgeType = sgn(srcLine[x] - srcLineBelow[x]) + sgn(srcLine[x] - srcLineAbove[x]);
#if JVET_V0094_AF0112_BILATERAL_FILTER
              diff[edgeType] += (orgLine[x] - bifLine[x]);
#else
              diff[edgeType] += (orgLine[x] - srcLine[x]);
#endif
              count[edgeType]++;
            }
            srcLine += srcStride;
            orgLine += orgStride;
#if JVET_V0094_AF0112_BILATERAL_FILTER
            bifLine += bifStride;
#endif
          }
        }
      }
      break;
    }
    case SAOModeNewTypes::EO_135:
    {
      diff += 2;
      count += 2;
      int8_t *signTmpLine;

      int8_t *signUpLine   = m_signLineBuf1.data();
      int8_t *signDownLine = m_signLineBuf2.data();

      startX = (!isCalculatePreDeblockSamples) ? (isLeftAvail ? 0 : 1)
                                               : (isRightAvail ? (width - skipLinesR[typeIdx]) : (width - 1));

      endX = (!isCalculatePreDeblockSamples) ? (isRightAvail ? (width - skipLinesR[typeIdx]) : (width - 1))
                                             : (isRightAvail ? width : (width - 1));
      endY = isBelowAvail ? (height - skipLinesB[typeIdx]) : (height - 1);

      // prepare 2nd line's upper sign
      Pel *srcLineBelow = srcLine + srcStride;
      for (x = startX; x < endX + 1; x++)
      {
        signUpLine[x] = (int8_t) sgn(srcLineBelow[x] - srcLine[x - 1]);
      }

      // 1st line
      Pel *srcLineAbove = srcLine - srcStride;
      firstLineStartX   = (!isCalculatePreDeblockSamples) ? (isAboveLeftAvail ? 0 : 1) : startX;
      firstLineEndX     = (!isCalculatePreDeblockSamples) ? (isAboveAvail ? endX : 1) : endX;
      for (x = firstLineStartX; x < firstLineEndX; x++)
      {
        if (isCtuCrossedByVirtualBoundaries
            && isProcessDisabled(x, 0, numVerVirBndry, numHorVirBndry, verVirBndryPos, horVirBndryPos))
        {
          continue;
        }
        edgeType = sgn(srcLine[x] - srcLineAbove[x - 1]) - signUpLine[x + 1];
#if JVET_V0094_AF0112_BILATERAL_FILTER
        diff[edgeType] += (orgLine[x] - bifLine[x]);
#else
        diff[edgeType] += (orgLine[x] - srcLine[x]);
#endif
        count[edgeType]++;
      }
      srcLine += srcStride;
      orgLine += orgStride;
#if JVET_V0094_AF0112_BILATERAL_FILTER
      bifLine += bifStride;
#endif

      // middle lines
      for (y = 1; y < endY; y++)
      {
        srcLineBelow = srcLine + srcStride;

        for (x = startX; x < endX; x++)
        {
          signDown = (int8_t) sgn(srcLine[x] - srcLineBelow[x + 1]);
          if (isCtuCrossedByVirtualBoundaries
              && isProcessDisabled(x, y, numVerVirBndry, numHorVirBndry, verVirBndryPos, horVirBndryPos))
          {
            signDownLine[x + 1] = -signDown;
            continue;
          }
          edgeType = signDown + signUpLine[x];
#if JVET_V0094_AF0112_BILATERAL_FILTER
          diff[edgeType] += (orgLine[x] - bifLine[x]);
#else
          diff[edgeType] += (orgLine[x] - srcLine[x]);
#endif
          count[edgeType] ++;

          signDownLine[x + 1] = -signDown;
        }
        signDownLine[startX] = (int8_t) sgn(srcLineBelow[startX] - srcLine[startX - 1]);

        signTmpLine  = signUpLine;
        signUpLine   = signDownLine;
        signDownLine = signTmpLine;

        srcLine += srcStride;
        orgLine += orgStride;
#if JVET_V0094_AF0112_BILATERAL_FILTER
        bifLine += bifStride;
#endif
      }
      if (isCalculatePreDeblockSamples)
      {
        if (isBelowAvail)
        {
          startX = isLeftAvail ? 0 : 1;
          endX   = isRightAvail ? width : (width - 1);

          for (y = 0; y < skipLinesB[typeIdx]; y++)
          {
            srcLineBelow = srcLine + srcStride;
            srcLineAbove = srcLine - srcStride;

            for (x = startX; x < endX; x++)
            {
              if (isCtuCrossedByVirtualBoundaries
                  && isProcessDisabled(x, y + endY, numVerVirBndry, numHorVirBndry, verVirBndryPos, horVirBndryPos))
              {
                continue;
              }
              edgeType = sgn(srcLine[x] - srcLineBelow[x + 1]) + sgn(srcLine[x] - srcLineAbove[x - 1]);
#if JVET_V0094_AF0112_BILATERAL_FILTER
              diff[edgeType] += (orgLine[x] - bifLine[x]);
#else
              diff[edgeType] += (orgLine[x] - srcLine[x]);
#endif
              count[edgeType]++;
            }
            srcLine += srcStride;
            orgLine += orgStride;
#if JVET_V0094_AF0112_BILATERAL_FILTER
            bifLine += bifStride;
#endif
          }
        }
      }
      break;
    }
    case SAOModeNewTypes::EO_45:
    {
      diff += 2;
      count += 2;
      int8_t *signUpLine = m_signLineBuf1.data();

      startX = (!isCalculatePreDeblockSamples) ? (isLeftAvail ? 0 : 1)
                                               : (isRightAvail ? (width - skipLinesR[typeIdx]) : (width - 1));
      endX   = (!isCalculatePreDeblockSamples) ? (isRightAvail ? (width - skipLinesR[typeIdx]) : (width - 1))
                                               : (isRightAvail ? width : (width - 1));
      endY   = isBelowAvail ? (height - skipLinesB[typeIdx]) : (height - 1);

      // prepare 2nd line upper sign
      Pel *srcLineBelow = srcLine + srcStride;
      for (x = startX - 1; x < endX; x++)
      {
        signUpLine[x + 1] = (int8_t) sgn(srcLineBelow[x] - srcLine[x + 1]);
      }

      // first line
      Pel *srcLineAbove = srcLine - srcStride;

      firstLineStartX = !isCalculatePreDeblockSamples ? (isAboveAvail ? startX : endX) : startX;
      firstLineEndX   = !isCalculatePreDeblockSamples ? (!isRightAvail && isAboveRightAvail ? width : endX) : endX;

      for (x = firstLineStartX; x < firstLineEndX; x++)
      {
        if (isCtuCrossedByVirtualBoundaries
            && isProcessDisabled(x, 0, numVerVirBndry, numHorVirBndry, verVirBndryPos, horVirBndryPos))
        {
          continue;
        }
        edgeType = sgn(srcLine[x] - srcLineAbove[x + 1]) - signUpLine[x];
#if JVET_V0094_AF0112_BILATERAL_FILTER
        diff[edgeType] += (orgLine[x] - bifLine[x]);
#else
        diff[edgeType] += (orgLine[x] - srcLine[x]);
#endif
        count[edgeType]++;
      }

      srcLine += srcStride;
      orgLine += orgStride;
#if JVET_V0094_AF0112_BILATERAL_FILTER
      bifLine += bifStride;
#endif

      // middle lines
      for (y = 1; y < endY; y++)
      {
        srcLineBelow = srcLine + srcStride;

        for (x = startX; x < endX; x++)
        {
          signDown = (int8_t) sgn(srcLine[x] - srcLineBelow[x - 1]);
          if (isCtuCrossedByVirtualBoundaries
              && isProcessDisabled(x, y, numVerVirBndry, numHorVirBndry, verVirBndryPos, horVirBndryPos))
          {
            signUpLine[x] = -signDown;
            continue;
          }
          edgeType = signDown + signUpLine[x + 1];

#if JVET_V0094_AF0112_BILATERAL_FILTER
          diff[edgeType] += (orgLine[x] - bifLine[x]);
#else
          diff[edgeType] += (orgLine[x] - srcLine[x]);
#endif
          count[edgeType]++;

          signUpLine[x] = -signDown;
        }
        signUpLine[endX] = (int8_t) sgn(srcLineBelow[endX - 1] - srcLine[endX]);
        srcLine += srcStride;
        orgLine += orgStride;
#if JVET_V0094_AF0112_BILATERAL_FILTER
        bifLine += bifStride;
#endif
      }
      if (isCalculatePreDeblockSamples)
      {
        if (isBelowAvail)
        {
          startX = isLeftAvail ? 0 : 1;
          endX   = isRightAvail ? width : (width - 1);

          for (y = 0; y < skipLinesB[typeIdx]; y++)
          {
            srcLineBelow = srcLine + srcStride;
            srcLineAbove = srcLine - srcStride;

            for (x = startX; x < endX; x++)
            {
              if (isCtuCrossedByVirtualBoundaries
                  && isProcessDisabled(x, y + endY, numVerVirBndry, numHorVirBndry, verVirBndryPos, horVirBndryPos))
              {
                continue;
              }
              edgeType = sgn(srcLine[x] - srcLineBelow[x - 1]) + sgn(srcLine[x] - srcLineAbove[x + 1]);
#if JVET_V0094_AF0112_BILATERAL_FILTER
              diff[edgeType] += (orgLine[x] - bifLine[x]);
#else
              diff[edgeType] += (orgLine[x] - srcLine[x]);
#endif
              count[edgeType]++;
            }
            srcLine += srcStride;
            orgLine += orgStride;
#if JVET_V0094_AF0112_BILATERAL_FILTER
            bifLine += bifStride;
#endif
          }
        }
      }
      break;
    }
    case SAOModeNewTypes::BO:
    {
      startX = !isCalculatePreDeblockSamples ? 0 : (isRightAvail ? (width - skipLinesR[typeIdx]) : width);
      endX   = !isCalculatePreDeblockSamples ? (isRightAvail ? (width - skipLinesR[typeIdx]) : width) : width;
      endY   = isBelowAvail ? (height - skipLinesB[typeIdx]) : height;

      const int shiftBits = channelBitDepth - NUM_SAO_BO_CLASSES_LOG2;
      for (y = 0; y < endY; y++)
      {
        for (x = startX; x < endX; x++)
        {
          const int bandIdx = srcLine[x] >> shiftBits;
#if JVET_V0094_AF0112_BILATERAL_FILTER
          diff[bandIdx] += (orgLine[x] - bifLine[x]);
#else
          diff[bandIdx] += (orgLine[x] - srcLine[x]);
#endif
          count[bandIdx]++;
        }
        srcLine += srcStride;
        orgLine += orgStride;
#if JVET_V0094_AF0112_BILATERAL_FILTER
        bifLine += bifStride;
#endif
      }
      if (isCalculatePreDeblockSamples)
      {
        if (isBelowAvail)
        {
          startX = 0;
          endX   = width;

          for (y = 0; y < skipLinesB[typeIdx]; y++)
          {
            for (x = startX; x < endX; x++)
            {
              const int bandIdx = srcLine[x] >> shiftBits;
#if JVET_V0094_AF0112_BILATERAL_FILTER
              diff[bandIdx] += (orgLine[x] - bifLine[x]);
#else
              diff[bandIdx] += (orgLine[x] - srcLine[x]);
#endif
              count[bandIdx]++;
            }
            srcLine += srcStride;
            orgLine += orgStride;
#if JVET_V0094_AF0112_BILATERAL_FILTER
            bifLine += bifStride;
#endif
          }
        }
      }
      break;
    }
    default:
      THROW("Not a supported SAO type");
      break;
    }
  }
}

void EncSampleAdaptiveOffset::deriveLoopFilterBoundaryAvailability(CodingStructure &cs, const Position &pos,
                                                                   bool &isLeftAvail, bool &isAboveAvail,
                                                                   bool &isAboveLeftAvail) const
{
  bool isLoopFiltAcrossSlicePPS = cs.pps->getLoopFilterAcrossSlicesEnabledFlag();
  bool isLoopFiltAcrossTilePPS = cs.pps->getLoopFilterAcrossTilesEnabledFlag();

  const int width = cs.pcv->maxCUWidth;
  const int height = cs.pcv->maxCUHeight;
  const CodingUnit *cuCurr      = cs.getCU(pos, ChannelType::LUMA);
  const CodingUnit *cuLeft      = cs.getCU(pos.offset(-width, 0), ChannelType::LUMA);
  const CodingUnit *cuAbove     = cs.getCU(pos.offset(0, -height), ChannelType::LUMA);
  const CodingUnit *cuAboveLeft = cs.getCU(pos.offset(-width, -height), ChannelType::LUMA);

  if (!isLoopFiltAcrossSlicePPS)
  {
    isLeftAvail      = (cuLeft      == nullptr) ? false : CU::isSameSlice(*cuCurr, *cuLeft);
    isAboveAvail     = (cuAbove     == nullptr) ? false : CU::isSameSlice(*cuCurr, *cuAbove);
    isAboveLeftAvail = (cuAboveLeft == nullptr) ? false : CU::isSameSlice(*cuCurr, *cuAboveLeft);
  }
  else
  {
    isLeftAvail      = (cuLeft      != nullptr);
    isAboveAvail     = (cuAbove     != nullptr);
    isAboveLeftAvail = (cuAboveLeft != nullptr);
  }

  if (!isLoopFiltAcrossTilePPS)
  {
    isLeftAvail      = (!isLeftAvail)      ? false : CU::isSameTile(*cuCurr, *cuLeft);
    isAboveAvail     = (!isAboveAvail)     ? false : CU::isSameTile(*cuCurr, *cuAbove);
    isAboveLeftAvail = (!isAboveLeftAvail) ? false : CU::isSameTile(*cuCurr, *cuAboveLeft);
  }

  const SubPic& curSubPic = cs.pps->getSubPicFromCU(*cuCurr);
  if (!curSubPic.getloopFilterAcrossEnabledFlag())
  {
    isLeftAvail      = (!isLeftAvail)      ? false : CU::isSameSubPic(*cuCurr, *cuLeft);
    isAboveAvail     = (!isAboveAvail)     ? false : CU::isSameSubPic(*cuCurr, *cuAbove);
    isAboveLeftAvail = (!isAboveLeftAvail) ? false : CU::isSameSubPic(*cuCurr, *cuAboveLeft);
  }
}


#if CCSAO
void EncSampleAdaptiveOffset::CCSAOProcess(CodingStructure& cs, const double* lambdas, const int intraPeriod)
{
#if JVET_Z0118_GDR
  if( cs.slice->isIDRorBLA() || cs.slice->getPendingRasInit() || cs.slice->isInterGDR() )
#else
  if( cs.slice->isIDRorBLA() || cs.slice->getPendingRasInit() )
#endif
  {
    g_ccSaoPrvParam[COMPONENT_Y ].clear();
    g_ccSaoPrvParam[COMPONENT_Cb].clear();
    g_ccSaoPrvParam[COMPONENT_Cr].clear();
  }

#if JVET_AJ0237_INTERNAL_12BIT
  if (!cs.slice->isIntra() && !cs.slice->getCheckLDC() && (cs.slice->getSPS()->getBitDepth(ChannelType::LUMA) > 10) && (cs.slice->getSliceQp() > 45) && (m_picWidth * m_picHeight <= 1920 * 1080))
  {
    for (int compIdx = COMPONENT_Y; compIdx < MAX_NUM_COMPONENT; compIdx++)
    {
      ComponentID compID = (ComponentID)compIdx;
      m_ccSaoComParam.reset(compID);
      memset(m_ccSaoControl[compID], 0, sizeof(uint8_t) * m_numCTUsInPic);
    }
    return;
  }
#endif

  PelUnitBuf orgYuv = cs.getOrgBuf(); 
  PelUnitBuf dstYuv = cs.getRecoBuf();
  PelUnitBuf srcYuv = m_ccSaoBuf.getBuf( cs.area );
  srcYuv.extendBorderPel( MAX_CCSAO_FILTER_LENGTH >> 1 );
  m_intraPeriod = intraPeriod;

  setupCcSaoLambdas(cs, lambdas);
  setupCcSaoSH(cs, orgYuv);

  const TempCtx ctxStartCcSao(m_ctxPool, SubCtx(Ctx::CcSaoControlIdc, m_CABACEstimator->getCtx()));
  for (int compIdx = COMPONENT_Y; compIdx < MAX_NUM_COMPONENT; compIdx++)
  {
    ComponentID compID = (ComponentID)compIdx;
    getCcSaoStat(cs, compID, orgYuv, srcYuv, dstYuv);
    m_CABACEstimator->getCtx() = SubCtx(Ctx::CcSaoControlIdc, ctxStartCcSao); 
    deriveCcSao(cs, compID, orgYuv, srcYuv, dstYuv);
  }
  setupCcSaoPrv(cs);
  applyCcSao(cs, *cs.pcv, srcYuv, dstYuv);
}

void EncSampleAdaptiveOffset::setupCcSaoLambdas(CodingStructure& cs, const double* lambdas)
{
  m_lambda[COMPONENT_Y ] = m_picWidth * m_picHeight <= 416 * 240 
                         ? lambdas[COMPONENT_Y ] * 4.0 
                         : lambdas[COMPONENT_Y ];
  m_lambda[COMPONENT_Cb] = lambdas[COMPONENT_Cb];
  m_lambda[COMPONENT_Cr] = lambdas[COMPONENT_Cr];
}

void EncSampleAdaptiveOffset::setupCcSaoSH(CodingStructure& cs, const CPelUnitBuf& orgYuv)
{
  Position topLeftLuma = Position(0, 0);
  Size     sizeLuma    = cs.area.lumaSize();

  if( isChromaEnabled( cs.picture->chromaFormat) )
  {
    const CompArea  yArea   = CompArea( COMPONENT_Y,  cs.picture->chromaFormat, Area(topLeftLuma,sizeLuma), true );
    const CompArea  cbArea  = CompArea( COMPONENT_Cb, cs.picture->chromaFormat, Area(topLeftLuma,sizeLuma), true );
    const CompArea  crArea  = CompArea( COMPONENT_Cr, cs.picture->chromaFormat, Area(topLeftLuma,sizeLuma), true );
    const CPelBuf   orgY    = cs.picture->getOrigBuf( yArea  );
    const CPelBuf   orgCb   = cs.picture->getOrigBuf( cbArea );
    const CPelBuf   orgCr   = cs.picture->getOrigBuf( crArea );

    const int       m0      = ( yArea.x > 0 ? 0 : 1 );
    const int       n0      = ( yArea.y > 0 ? 0 : 1 );
    const int       m1      = ( yArea.x + yArea.width  < cs.picture->Y().width  ? yArea.width  : yArea.width  - 1 );
    const int       n1      = ( yArea.y + yArea.height < cs.picture->Y().height ? yArea.height : yArea.height - 1 );
    const int       x0      = ( cbArea.x > 0 ? 0 : 1 );
    const int       y0      = ( cbArea.y > 0 ? 0 : 1 );
    const int       x1      = ( cbArea.x + cbArea.width  < cs.picture->Cb().width  ? cbArea.width  : cbArea.width  - 1 );
    const int       y1      = ( cbArea.y + cbArea.height < cs.picture->Cb().height ? cbArea.height : cbArea.height - 1 );
    const ptrdiff_t       ys      = orgY .stride;
    const ptrdiff_t       cbs     = orgCb.stride;
    const ptrdiff_t       crs     = orgCr.stride;
    const Pel*      pY      = orgY .buf + n0 * ys;
    const Pel*      pCb     = orgCb.buf + y0 * cbs;
    const Pel*      pCr     = orgCr.buf + y0 * crs;

    int             absSumY  = 0;
    int             absSumCb = 0;
    int             absSumCr = 0;
    double          avgY     = 0;
    double          avgCb    = 0;
    double          avgCr    = 0;

    for( int n = n0; n < n1; n++, pY += ys )
    {
      for( int m = m0; m < m1; m++ )
      {
        int y  = ( 12*(int)pY [m] - 2*((int)pY [m-1] + (int)pY [m+1] + (int)pY [m-ys ] + (int)pY [m+ys ]) - ((int)pY [m-1-ys ] + (int)pY [m+1-ys ] + (int)pY [m-1+ys ] + (int)pY [m+1+ys ]) );
        absSumY += abs(y);
      }
    }

    for( int y = y0; y < y1; y++, pCb += cbs, pCr += crs )
    {
      for( int x = x0; x < x1; x++ )
      {
        int cb = ( 12*(int)pCb[x] - 2*((int)pCb[x-1] + (int)pCb[x+1] + (int)pCb[x-cbs] + (int)pCb[x+cbs]) - ((int)pCb[x-1-cbs] + (int)pCb[x+1-cbs] + (int)pCb[x-1+cbs] + (int)pCb[x+1+cbs]) );
        int cr = ( 12*(int)pCr[x] - 2*((int)pCr[x-1] + (int)pCr[x+1] + (int)pCr[x-crs] + (int)pCr[x+crs]) - ((int)pCr[x-1-crs] + (int)pCr[x+1-crs] + (int)pCr[x-1+crs] + (int)pCr[x+1+crs]) );
        absSumCb += abs(cb);
        absSumCr += abs(cr);
      }
    }

    avgY  = (double)absSumY  / (yArea .width * yArea .height);
    avgCb = (double)absSumCb / (cbArea.width * cbArea.height);
    avgCr = (double)absSumCr / (crArea.width * crArea.height);
    m_extChroma = 1.2 * avgCb > avgY || 1.2 * avgCr > avgY;
  }
}

void EncSampleAdaptiveOffset::deriveCcSao( CodingStructure& cs, const ComponentID compID
                                           , const CPelUnitBuf& orgYuv, const CPelUnitBuf& srcYuv, const CPelUnitBuf& dstYuv )
{
  double bestCost = 0;
  double tempCost = 0;
  double bestCostS[MAX_CCSAO_SET_NUM + 1] = { 0 };

  double bestCostG[17] = { 0 };
  int    classNumG[17] = { 0 };
  int    stageNum = m_intraPeriod == 1 ? MAX_CCSAO_CLASS_NUM / 4 : MAX_CCSAO_CLASS_NUM / 16;
  for( int stage = 1; stage <= stageNum; stage++ )
  {
    classNumG[stage] = stage * (MAX_CCSAO_CLASS_NUM / stageNum);
  }

  const int edgeCmpNum = m_extChroma ? MAX_NUM_COMPONENT : MAX_NUM_LUMA_COMP;
  const int edgeIdcNum = m_intraPeriod != 1 || cs.sps->getPLTMode() || m_extChroma ? MAX_CCSAO_EDGE_IDC : 1;

  m_bestCcSaoParam.reset();
  memset( m_bestCcSaoControl, 0, sizeof( uint8_t ) * m_numCTUsInPic );

  for( int setNum = 1; setNum <= MAX_CCSAO_SET_NUM; setNum++ )
  {
    setupInitCcSaoParam( cs, compID, setNum, m_trainingDistortion, m_initCcSaoParam, m_bestCcSaoParam, m_initCcSaoControl, m_bestCcSaoControl );

    for( int stage = 1; stage <= stageNum; stage++ )
    {
      for( int bandNumY = 1; bandNumY <= MAX_CCSAO_BAND_NUM_Y; bandNumY++ )
      {
        for( int bandNumU = 1; bandNumU <= MAX_CCSAO_BAND_NUM_U; bandNumU++ )
        {
          for( int bandNumV = 1; bandNumV <= MAX_CCSAO_BAND_NUM_V; bandNumV++ )
          {
            for( int candPosY = 0; candPosY < MAX_CCSAO_CAND_POS_Y && bandNumY > 1; candPosY++ )
            {
              if( bandNumY < bandNumU || bandNumY < bandNumV )
              {
                continue;
              }

              int classNum = bandNumY * bandNumU * bandNumV;
              if( classNum > MAX_CCSAO_CLASS_NUM )
              {
                continue;
              }

              if( classNum <= classNumG[stage - 1] || classNum > classNumG[stage] )
              {
                continue;
              }

              setupTempCcSaoParam( cs, compID, setNum, 0 /*dummy*/, candPosY, bandNumY, bandNumU, bandNumV, m_tempCcSaoParam, m_initCcSaoParam, m_tempCcSaoControl, m_initCcSaoControl /*, 0 (default Band type*/ );
              deriveCcSaoRDO(cs, compID, m_trainingDistortion, m_bestCcSaoParam, m_tempCcSaoParam, m_bestCcSaoControl, m_tempCcSaoControl, bestCost, tempCost);
            }
          }
        }
      }

      bestCostG[stage] = bestCost;
      if( bestCostG[stage] >= bestCostG[stage - 1] )
      {
        break;
      }
    }

    for (int edgeCmp = COMPONENT_Y; edgeCmp < edgeCmpNum; edgeCmp++)
    {
      for (int edgeDir = 0; edgeDir < MAX_CCSAO_EDGE_DIR; edgeDir++)
      {
        for (int edgeIdc = 0; edgeIdc < edgeIdcNum; edgeIdc++)
        {
          for (int bandIdc = 0; bandIdc < MAX_CCSAO_BAND_IDC; bandIdc++)
          {
            for (int edgeThr = 0; edgeThr < MAX_CCSAO_EDGE_THR; edgeThr++)
            {
              const int edgeNum = g_ccSaoEdgeNum[edgeIdc][0];
              const int bandNum = g_ccSaoBandTab[bandIdc][1];
              if (bandNum * edgeNum > MAX_CCSAO_CLASS_NUM)
              {
                continue;
              }
              
              setupTempCcSaoParam(cs, compID, setNum
                                , edgeCmp
                                , edgeDir, bandIdc, edgeThr
                                , edgeIdc
                                , m_tempCcSaoParam, m_initCcSaoParam, m_tempCcSaoControl, m_initCcSaoControl, CCSAO_SET_TYPE_EDGE);
              deriveCcSaoRDO(cs, compID, m_trainingDistortion, m_bestCcSaoParam, m_tempCcSaoParam, m_bestCcSaoControl, m_tempCcSaoControl, bestCost, tempCost);
            }
          }
        }
      }
    }

    bestCostS[setNum] = bestCost;
    if (bestCostS[setNum] >= bestCostS[setNum - 1])
    {
      break;
    }
  }

  if (!cs.slice->isIntra())
  {
    for (int prvId = 0; prvId < g_ccSaoPrvParam[compID].size(); prvId++)
    {
      if (g_ccSaoPrvParam[compID][prvId].temporalId > cs.slice->getTLayer())
      {
        continue;
      }

      for (int reuseMode = CCSAO_REUSE_PARAM; reuseMode < NUM_CCSAO_REUSE_MODES; reuseMode++)
      {
        if (reuseMode == CCSAO_REUSE_PARAM_CTU && (g_ccSaoPrvParam[compID][prvId].picHeight != m_picHeight || g_ccSaoPrvParam[compID][prvId].picWidth != m_picWidth))
        {
          continue;
        }
        setupTempCcSaoParamFromPrv(cs, compID, prvId, reuseMode, m_tempCcSaoParam, g_ccSaoPrvParam[compID][prvId], m_tempCcSaoControl);
        deriveCcSaoRDO(cs, compID, m_trainingDistortion, m_bestCcSaoParam, m_tempCcSaoParam, m_bestCcSaoControl, m_tempCcSaoControl, bestCost, tempCost);
      }
    }
  }

  bool oneBlockFiltered = false;
  for (int ctbIdx = 0; m_bestCcSaoParam.setNum > 0 && ctbIdx < m_numCTUsInPic; ctbIdx++)
  {
    if (m_bestCcSaoControl[ctbIdx])
    {
      oneBlockFiltered = true;
      break;
    }
  }
  
  m_ccSaoComParam.reset(compID);
  memset(m_ccSaoControl[compID], 0, sizeof(uint8_t) * m_numCTUsInPic);

  m_ccSaoComParam.enabled  [compID] = oneBlockFiltered;
  m_ccSaoComParam.extChroma[compID] = m_extChroma;
  if (oneBlockFiltered)
  {
    CcSaoEncParam storedBestCcSaoParam = m_bestCcSaoParam;
    memcpy(m_tempCcSaoControl, m_bestCcSaoControl, sizeof(uint8_t) * m_numCTUsInPic);

    int setNum = 0;
    for (int setIdx = 0; setIdx < MAX_CCSAO_SET_NUM; setIdx++)
    {
      uint8_t setIdc = m_bestCcSaoParam.mapIdxToIdc[setIdx];
      if (m_bestCcSaoParam.setEnabled[setIdx])
      {
        for (int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++)
        {
          if (m_tempCcSaoControl[ctbIdx] == (setIdx + 1) )
          {
            m_bestCcSaoControl[ctbIdx] = setIdc;
          }
        }
        m_bestCcSaoParam.setType[setIdc - 1]               = storedBestCcSaoParam.setType[setIdx];
        m_bestCcSaoParam.candPos[setIdc - 1][COMPONENT_Cb] = storedBestCcSaoParam.candPos[setIdx][COMPONENT_Cb];
        m_bestCcSaoParam.candPos[setIdc - 1][COMPONENT_Y ] = storedBestCcSaoParam.candPos[setIdx][COMPONENT_Y ];
        m_bestCcSaoParam.bandNum[setIdc - 1][COMPONENT_Y ] = storedBestCcSaoParam.bandNum[setIdx][COMPONENT_Y ];
        m_bestCcSaoParam.bandNum[setIdc - 1][COMPONENT_Cb] = storedBestCcSaoParam.bandNum[setIdx][COMPONENT_Cb];
        m_bestCcSaoParam.bandNum[setIdc - 1][COMPONENT_Cr] = storedBestCcSaoParam.bandNum[setIdx][COMPONENT_Cr];
        memcpy(m_bestCcSaoParam.offset[setIdc - 1], storedBestCcSaoParam.offset[setIdx], sizeof(storedBestCcSaoParam.offset[setIdx]));
        setNum++;
      }
      m_bestCcSaoParam.setEnabled[setIdx] = setIdx < m_bestCcSaoParam.setNum ? true : false;
    }
    CHECK(setNum != m_bestCcSaoParam.setNum, "Number of sets enabled != setNum");

    m_ccSaoComParam.reusePrv  [compID] = m_bestCcSaoParam.reusePrv;
    m_ccSaoComParam.reusePrvId[compID] = m_bestCcSaoParam.reusePrvId;
    m_ccSaoComParam.setNum    [compID] = m_bestCcSaoParam.setNum;

    for ( int setIdx = 0; setIdx < m_bestCcSaoParam.setNum; setIdx++ )
    {
      m_ccSaoComParam.setEnabled[compID][setIdx]               = m_bestCcSaoParam.setEnabled[setIdx];
      m_ccSaoComParam.setType[compID][setIdx] = m_bestCcSaoParam.setType[setIdx];
      m_ccSaoComParam.candPos   [compID][setIdx][COMPONENT_Cb] = m_bestCcSaoParam.candPos   [setIdx][COMPONENT_Cb];
      m_ccSaoComParam.candPos   [compID][setIdx][COMPONENT_Y ] = m_bestCcSaoParam.candPos   [setIdx][COMPONENT_Y ];
      m_ccSaoComParam.bandNum   [compID][setIdx][COMPONENT_Y ] = m_bestCcSaoParam.bandNum   [setIdx][COMPONENT_Y ];
      m_ccSaoComParam.bandNum   [compID][setIdx][COMPONENT_Cb] = m_bestCcSaoParam.bandNum   [setIdx][COMPONENT_Cb];
      m_ccSaoComParam.bandNum   [compID][setIdx][COMPONENT_Cr] = m_bestCcSaoParam.bandNum   [setIdx][COMPONENT_Cr];
      memcpy(m_ccSaoComParam.offset[compID][setIdx], m_bestCcSaoParam.offset[setIdx], sizeof(m_bestCcSaoParam.offset[setIdx]));
    }
    memcpy(m_ccSaoControl[compID], m_bestCcSaoControl, sizeof(uint8_t) * m_numCTUsInPic);
  }
}

void EncSampleAdaptiveOffset::setupInitCcSaoParam(CodingStructure& cs, const ComponentID compID, const int setNum, int64_t* trainingDistortion[MAX_CCSAO_SET_NUM], CcSaoEncParam& initCcSaoParam, CcSaoEncParam& bestCcSaoParam, uint8_t* initCcSaoControl, uint8_t* bestCcSaoControl)
{
  initCcSaoParam.reset();
  if (setNum == 1)
  {
    std::fill_n(initCcSaoControl, m_numCTUsInPic, 1);
    return;
  }

#if JVET_AJ0237_INTERNAL_12BIT
  const int shift = 2 * DISTORTION_PRECISION_ADJUSTMENT(cs.sps->getBitDepth(CHANNEL_TYPE_LUMA));
#endif
  memset(initCcSaoControl, 0, sizeof(uint8_t) * m_numCTUsInPic);


  for (int setIdx = 0; setIdx < MAX_CCSAO_SET_NUM; setIdx++)
  {
    if (bestCcSaoParam.setEnabled[setIdx])
    {
      getCcSaoDistortion(compID, setIdx, bestCcSaoParam, trainingDistortion
#if JVET_AJ0237_INTERNAL_12BIT
        , shift
#endif        
        );
    }
  }

  initCcSaoParam = bestCcSaoParam;

  int ctbCntOn = 0;
  for (int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++)
  {
    int64_t dist = 0;

    if (bestCcSaoControl[ctbIdx])
    {
      int setIdx = bestCcSaoControl[ctbIdx] - 1;
      dist = trainingDistortion[setIdx][ctbIdx];
      ctbCntOn++;
    }
    m_ctbCost[ctbIdx].pos = ctbIdx;
    m_ctbCost[ctbIdx].cost = (double)dist;
  }
  std::stable_sort(m_ctbCost, m_ctbCost + m_numCTUsInPic, compareCtbCost);

  for (int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++)
  {
    int ctbPos = m_ctbCost[ctbIdx].pos;
    if (ctbIdx < ctbCntOn)
    {
      if (ctbIdx * 2 > ctbCntOn)
      {
        initCcSaoControl[ctbPos] = setNum;
      }
      else
      {
        initCcSaoControl[ctbPos] = bestCcSaoControl[ctbPos];
      }
    }
    else
    {
      initCcSaoControl[ctbPos] = 0;
    }
  }
}

void EncSampleAdaptiveOffset::setupTempCcSaoParam(CodingStructure& cs, const ComponentID compID, const int setNum, const int edgeCmp, const int candPosY, const int bandNumY, const int bandNumU, const int bandNumV, CcSaoEncParam& tempCcSaoParam, CcSaoEncParam& initCcSaoParam, uint8_t* tempCcSaoControl, uint8_t* initCcSaoControl, int setType)
{
  tempCcSaoParam = initCcSaoParam;
  memcpy(tempCcSaoControl, initCcSaoControl, sizeof(uint8_t) * m_numCTUsInPic);

  tempCcSaoParam.setNum = setNum;
  tempCcSaoParam.setEnabled[setNum - 1] = true;
  tempCcSaoParam.setType   [setNum - 1] = setType;
  tempCcSaoParam.candPos   [setNum - 1][COMPONENT_Cb] = edgeCmp;
  tempCcSaoParam.candPos   [setNum - 1][COMPONENT_Y ] = candPosY;
  tempCcSaoParam.bandNum   [setNum - 1][COMPONENT_Y ] = bandNumY;
  tempCcSaoParam.bandNum   [setNum - 1][COMPONENT_Cb] = bandNumU;
  tempCcSaoParam.bandNum   [setNum - 1][COMPONENT_Cr] = bandNumV;

  CHECK( setNum > MAX_CCSAO_SET_NUM, "setNum exceeds the buffer size" );

  for (int setIdx = 0; setIdx <= setNum; setIdx++)
  {
    tempCcSaoParam.mapIdxToIdc[setIdx] = setIdx < setNum ? setIdx + 1 : 0;
  }
}

void EncSampleAdaptiveOffset::setupTempCcSaoParamFromPrv(CodingStructure& cs, const ComponentID compID, const int prvId, const int reuseMode, CcSaoEncParam& tempCcSaoParam, CcSaoPrvParam& prvCcSaoParam, uint8_t* tempCcSaoControl)
{
  tempCcSaoParam.reset();
  memset(tempCcSaoControl, 0, sizeof(uint8_t) * m_numCTUsInPic);
  std::fill_n(tempCcSaoControl, m_numCTUsInPic, 1);
  tempCcSaoParam.reusePrv   = reuseMode;
  tempCcSaoParam.reusePrvId = prvId;
  tempCcSaoParam.setNum     = prvCcSaoParam.setNum;
  memcpy( tempCcSaoParam.setEnabled, prvCcSaoParam.setEnabled, sizeof( tempCcSaoParam.setEnabled ) );
  memcpy( tempCcSaoParam.setType   , prvCcSaoParam.setType   , sizeof( tempCcSaoParam.setType    ) );
  memcpy( tempCcSaoParam.candPos   , prvCcSaoParam.candPos   , sizeof( tempCcSaoParam.candPos    ) );
  memcpy( tempCcSaoParam.bandNum   , prvCcSaoParam.bandNum   , sizeof( tempCcSaoParam.bandNum    ) );
  memcpy( tempCcSaoParam.offset    , prvCcSaoParam.offset    , sizeof( tempCcSaoParam.offset     ) );
  if (reuseMode == CCSAO_REUSE_PARAM_CTU)
  {
    memcpy( tempCcSaoControl, prvCcSaoParam.ccSaoControl, sizeof(uint8_t) * m_numCTUsInPic );
  }
  CHECK( tempCcSaoParam.setNum > MAX_CCSAO_SET_NUM, "setNum exceeds the buffer size" );

  for (int setIdx = 0; setIdx <= tempCcSaoParam.setNum; setIdx++)
  {
    tempCcSaoParam.mapIdxToIdc[setIdx] = setIdx < tempCcSaoParam.setNum ? setIdx + 1 : 0;
  }
}

int EncSampleAdaptiveOffset::getCcSaoBandStatIdx(const int candPosY, const int bandY, const int bandU, const int bandV)
{
  return candPosY * MAX_CCSAO_BAND_NUM_Y * MAX_CCSAO_BAND_NUM_U * MAX_CCSAO_BAND_NUM_V + ( bandY - 1 ) * MAX_CCSAO_BAND_NUM_U * MAX_CCSAO_BAND_NUM_V + ( bandU - 1 ) * MAX_CCSAO_BAND_NUM_V + ( bandV - 1 );
}

int EncSampleAdaptiveOffset::getCcSaoEdgeStatIdx(const int bandIdc, const int edgeCmp, const int edgeIdc, const SAOModeNewTypes edgeDir, const int edgeThr)
{
  int idx = bandIdc * MAX_CCSAO_EDGE_DIR * MAX_CCSAO_EDGE_THR + (edgeDir - SAOModeNewTypes::EO_0)* MAX_CCSAO_EDGE_THR + edgeThr;
  idx = idx * MAX_NUM_COMPONENT + edgeCmp;
  idx = idx * MAX_CCSAO_EDGE_IDC + edgeIdc;

  return idx;
}

void EncSampleAdaptiveOffset::getCcSaoStat(CodingStructure& cs, const ComponentID compID, const CPelUnitBuf& orgYuv, const CPelUnitBuf& srcYuv, const CPelUnitBuf& dstYuv)
{
  const int chromaScaleX = getChannelTypeScaleX(ChannelType::CHROMA, cs.area.chromaFormat);
  const int chromaScaleY = getChannelTypeScaleY(ChannelType::CHROMA, cs.area.chromaFormat);
  const int chromaScaleYM1 = 1 - chromaScaleY;
  int bitDepth = cs.sps->getBitDepth(toChannelType(compID));
  bool isLumaComp = isLuma(compID);
  const int bdShift = std::max(0, bitDepth - 10);

  const PreCalcValues& pcv = *cs.pcv;
  int ctuRsAddr = 0;
  for (uint32_t yPos = 0; yPos < pcv.lumaHeight; yPos += pcv.maxCUHeight)
  {
    for (uint32_t xPos = 0; xPos < pcv.lumaWidth; xPos += pcv.maxCUWidth)
    {
      const uint32_t width = (xPos + pcv.maxCUWidth > pcv.lumaWidth) ? (pcv.lumaWidth - xPos) : pcv.maxCUWidth;
      const uint32_t height = (yPos + pcv.maxCUHeight > pcv.lumaHeight) ? (pcv.lumaHeight - yPos) : pcv.maxCUHeight;
      const UnitArea area(cs.area.chromaFormat, Area(xPos, yPos, width, height));

      int compWidth = area.block(compID).width;
      int compHeight = area.block(compID).height;

      //NOTE: The number of skipped lines during gathering CTU statistics depends on the slice boundary availabilities.
      //For simplicity, here only picture boundaries are considered.
      for (int type = 0; type < NUM_CCSAO_SET_TYPES; type++)
      {
        for (int i = 0; i < maxCombinations[type]; i++)
        {
          if(m_ccSaoStatCtb[type][i])
          {
            m_ccSaoStatCtb[type][i][ctuRsAddr].reset();
          }
        }
      }      

      int numHorVirBndry = 0, numVerVirBndry = 0;
      int horVirBndryPos[] = { -1,-1,-1 };
      int verVirBndryPos[] = { -1,-1,-1 };
      int horVirBndryPosComp[] = { -1,-1,-1 };
      int verVirBndryPosComp[] = { -1,-1,-1 };
      bool isCtuCrossedByVirtualBoundaries = isCrossedByVirtualBoundaries(xPos, yPos, width, height, numHorVirBndry, numVerVirBndry, horVirBndryPos, verVirBndryPos, cs.picHeader);

      const CompArea& compArea = area.block(compID);
      const ptrdiff_t   srcStrideY = srcYuv.get(COMPONENT_Y).stride;
      const ptrdiff_t   srcStrideU = srcYuv.get(COMPONENT_Cb).stride;
      const ptrdiff_t   srcStrideV = srcYuv.get(COMPONENT_Cr).stride;
      const ptrdiff_t   dstStride = dstYuv.get(compID).stride;
      const ptrdiff_t   orgStride = orgYuv.get(compID).stride;

      const int edgeCmpNum = m_extChroma ? MAX_NUM_COMPONENT : MAX_NUM_LUMA_COMP;
      const int edgeIdcNum = m_intraPeriod != 1 || cs.sps->getPLTMode() || m_extChroma ? MAX_CCSAO_EDGE_IDC : 1;
      const ptrdiff_t srcStrideTab[MAX_NUM_COMPONENT] = { srcStrideY, srcStrideU, srcStrideU };

      for (int i = 0; i < numHorVirBndry; i++)
      {
        horVirBndryPosComp[i] = (horVirBndryPos[i] >> ::getComponentScaleY(compID, area.chromaFormat)) - compArea.y;
      }
      for (int i = 0; i < numVerVirBndry; i++)
      {
        verVirBndryPosComp[i] = (verVirBndryPos[i] >> ::getComponentScaleX(compID, area.chromaFormat)) - compArea.x;
      }

      //band
      for (int candPosY = 0; candPosY < MAX_CCSAO_CAND_POS_Y; candPosY++)
      {
        const int candPosYX = g_ccSaoCandPosX[COMPONENT_Y][candPosY];
        const int candPosYY = g_ccSaoCandPosY[COMPONENT_Y][candPosY];
        const Pel* srcY = srcYuv.get(COMPONENT_Y).bufAt(area.block(COMPONENT_Y)) + srcStrideY * candPosYY + candPosYX;
        const Pel* srcU = srcYuv.get(COMPONENT_Cb).bufAt(area.block(COMPONENT_Cb));
        const Pel* srcV = srcYuv.get(COMPONENT_Cr).bufAt(area.block(COMPONENT_Cr));
        const Pel* dst = dstYuv.get(compID).bufAt(compArea);
        const Pel* org = orgYuv.get(compID).bufAt(compArea);

        for (int y = 0; y < compHeight; y++)
        {
          for (int x = 0; x < compWidth; x++)
          {
            if (isCtuCrossedByVirtualBoundaries)
            {
              if (isProcessDisabled(x, y, (candPosY == 1 || candPosY == 7) ? 0 : numVerVirBndry, (candPosY == 3 || candPosY == 5) ? 0 : numHorVirBndry, verVirBndryPosComp, horVirBndryPosComp))
              {
                continue;
              }
            }

            const Pel* colY = isLumaComp ? srcY + x : (srcY + (x << chromaScaleX));
            const Pel* colU = isLumaComp ? (srcU + (x >> chromaScaleX)) : srcU + x;
            const Pel* colV = isLumaComp ? (srcV + (x >> chromaScaleX)) : srcV + x;

            Pel diff = org[x] - dst[x];
            
            for (int bandNumY = 1; bandNumY <= MAX_CCSAO_BAND_NUM_Y; bandNumY++)
            {
              const int bandY = (*colY * bandNumY) >> bitDepth;
              for (int bandNumU = 1; bandNumU <= MAX_CCSAO_BAND_NUM_U; bandNumU++)
              {
                const int bandU = (*colU * bandNumU) >> bitDepth;
                for (int bandNumV = 1; bandNumV <= MAX_CCSAO_BAND_NUM_V; bandNumV++)
                {                  
                  if (bandNumY * bandNumU * bandNumV > MAX_CCSAO_CLASS_NUM)
                  {
                    continue;
                  }
                  const int bandV = (*colV * bandNumV) >> bitDepth;
                  const int bandIdx = bandY * bandNumU * bandNumV + bandU * bandNumV + bandV;
                  int storeIdx = getCcSaoBandStatIdx(candPosY, bandNumY, bandNumU, bandNumV);
                  m_ccSaoStatCtb[CCSAO_SET_TYPE_BAND][storeIdx][ctuRsAddr].diff[bandIdx] += diff;
                  m_ccSaoStatCtb[CCSAO_SET_TYPE_BAND][storeIdx][ctuRsAddr].count[bandIdx]++;
                }
              }
            }
          }
          org += orgStride;
          dst += dstStride;

          if (isLumaComp)
          {
            srcY += srcStrideY;
            srcU += srcStrideU * ((y & 0x1) | chromaScaleYM1);
            srcV += srcStrideV * ((y & 0x1) | chromaScaleYM1);
          }
          else
          {
            srcY += (srcStrideY << chromaScaleY);
            srcU += srcStrideU;
            srcV += srcStrideV;
          }      
        }       
      }

      //edge
      for (int edgeCmp = COMPONENT_Y; edgeCmp < edgeCmpNum; edgeCmp++)
      {
        const ptrdiff_t srcStrideE = srcStrideTab[edgeCmp];
        for (const auto edgeDir : { SAOModeNewTypes::EO_0, SAOModeNewTypes::EO_90, SAOModeNewTypes::EO_135,
                           SAOModeNewTypes::EO_45 })
        {
           int edgeDirIdx = edgeDir - SAOModeNewTypes::START_EO;
           int edgePosXA = g_ccSaoEdgePosX[edgeDirIdx][0], edgePosYA = g_ccSaoEdgePosY[edgeDirIdx][0];
           int edgePosXB = g_ccSaoEdgePosX[edgeDirIdx][1], edgePosYB = g_ccSaoEdgePosY[edgeDirIdx][1];
           const Pel* srcY = srcYuv.get(COMPONENT_Y).bufAt(area.block(COMPONENT_Y));
           const Pel* srcU = srcYuv.get(COMPONENT_Cb).bufAt(area.block(COMPONENT_Cb));
           const Pel* srcV = srcYuv.get(COMPONENT_Cr).bufAt(area.block(COMPONENT_Cr));
           const Pel* dst = dstYuv.get(compID).bufAt(compArea);
           const Pel* org = orgYuv.get(compID).bufAt(compArea);

           for (int y = 0; y < compHeight; y++)
           {
             for (int x = 0; x < compWidth; x++)
             {
               if (isCtuCrossedByVirtualBoundaries)
               {
                 if (isProcessDisabled(x, y, (edgeDir == SAOModeNewTypes::EO_90) ? 0 : numVerVirBndry, (edgeDir == SAOModeNewTypes::EO_0 ) ? 0 : numHorVirBndry, verVirBndryPosComp, horVirBndryPosComp))
                 {
                   continue;
                 }
               }

               const Pel* colY = isLumaComp ? srcY + x : (srcY + (x << chromaScaleX));
               const Pel* colU = isLumaComp ? (srcU + (x >> chromaScaleX)) : srcU + x;
               const Pel* colV = isLumaComp ? (srcV + (x >> chromaScaleX)) : srcV + x;

               const Pel* col[MAX_NUM_COMPONENT] = { colY, colU, colV };
               const Pel* colE = col[edgeCmp];
               const Pel* colA = colE + srcStrideE * edgePosYA + edgePosXA;
               const Pel* colB = colE + srcStrideE * edgePosYB + edgePosXB;

               const int diff = org[x] - dst[x];
               for (int edgeIdc = 0; edgeIdc < edgeIdcNum; edgeIdc++)
               {
                 const int edgeNum = g_ccSaoEdgeNum[edgeIdc][0];
                 const int edgeNumUni = g_ccSaoEdgeNum[edgeIdc][1];
                 for (int edgeThr = 0; edgeThr < MAX_CCSAO_EDGE_THR; edgeThr++)
                 {
#if JVET_AJ0237_INTERNAL_12BIT
                   const int edgeThrVal = g_ccSaoEdgeThr[edgeIdc][edgeThr] << bdShift;
#else
                   const int edgeThrVal = g_ccSaoEdgeThr[edgeIdc][edgeThr];
#endif
                   const int edgeIdxA = getCcSaoEdgeIdx(*colE, *colA, edgeThrVal, edgeIdc);
                   const int edgeIdxB = getCcSaoEdgeIdx(*colE, *colB, edgeThrVal, edgeIdc);
                   const int edgeIdx = edgeIdxA * edgeNumUni + edgeIdxB;
                   for (int bandIdc = 0; bandIdc < MAX_CCSAO_BAND_IDC; bandIdc++)
                   {
                     const int bandNum = g_ccSaoBandTab[bandIdc][1];
                     if (bandNum * edgeNum > MAX_CCSAO_CLASS_NUM)
                     {
                       continue;
                     }
                     const int bandCmp = g_ccSaoBandTab[bandIdc][0];
                     const int bandIdx = (*col[bandCmp] * bandNum) >> bitDepth;
                     const int classIdx = bandIdx * edgeNum + edgeIdx;

                     int storeIdx = getCcSaoEdgeStatIdx(bandIdc, edgeCmp, edgeIdc, edgeDir, edgeThr);
                     m_ccSaoStatCtb[CCSAO_SET_TYPE_EDGE][storeIdx][ctuRsAddr].diff[classIdx] += diff;
                     m_ccSaoStatCtb[CCSAO_SET_TYPE_EDGE][storeIdx][ctuRsAddr].count[classIdx]++;
                   }
                 }
               }
             }//for x
             org += orgStride;
             dst += dstStride;
             if (isLumaComp)
             {
               srcY += srcStrideY;
               srcU += srcStrideU * ((y & 0x1) | chromaScaleYM1);
               srcV += srcStrideV * ((y & 0x1) | chromaScaleYM1);
             }
             else
             {
               srcY += (srcStrideY << chromaScaleY);
               srcU += srcStrideU;
               srcV += srcStrideV;
             }
           }
        }
      }
      ctuRsAddr++;
    }
  }
}

void EncSampleAdaptiveOffset::getCcSaoFrameStats(const ComponentID compID, const int setIdx, const uint8_t* ccSaoControl
  , CcSaoEncParam& ccsaoEncParam)
{
  m_ccSaoStatFrame.reset();
  int setIdc = setIdx + 1;
  int storeIdx = getStoreIdx(setIdx, ccsaoEncParam);
  int setType = ccsaoEncParam.setType[setIdx];

  for (int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++)
  {
    if (ccSaoControl[ctbIdx] == setIdc)
    {
      m_ccSaoStatFrame += m_ccSaoStatCtb[setType][storeIdx][ctbIdx];
    }
  }
}
inline int EncSampleAdaptiveOffset::estCcSaoIterOffset(const double lambda, const int offsetInput, const int64_t count, const int64_t diffSum, const int shift, const int bitIncrease, int64_t& bestDist, double& bestCost, const int offsetTh)
{
  int iterOffset, tempOffset;
  int64_t tempDist, tempRate;
  double tempCost, tempMinCost;
  int offsetOutput = 0;
  iterOffset = offsetInput;
  // Assuming sending quantized value 0 results in zero offset and sending the value zero needs 1 bit. entropy coder can be used to measure the exact rate here.
  tempMinCost = lambda;
  while (iterOffset != 0)
  {
    // Calculate the bits required for signaling the offset
    tempRate = lengthUvlc(abs(iterOffset)) + (iterOffset == 0 ? 0 : 1);

    // Do the dequantization before distortion calculation
    tempOffset = iterOffset << bitIncrease;
    tempDist = estSaoDist(count, tempOffset, diffSum, shift);
    tempCost = ((double)tempDist + lambda * (double)tempRate);
    if (tempCost < tempMinCost)
    {
      tempMinCost = tempCost;
      offsetOutput = iterOffset;
      bestDist = tempDist;
      bestCost = tempCost;
    }
    iterOffset = (iterOffset > 0) ? (iterOffset - 1) : (iterOffset + 1);
  }
  return offsetOutput;
}

void EncSampleAdaptiveOffset::deriveCcSaoOffsets(const ComponentID compID, const int bitDepth, short offset[MAX_CCSAO_CLASS_NUM])
{
  int quantOffsets[MAX_CCSAO_CLASS_NUM] = { 0 };

#if JVET_AJ0237_INTERNAL_12BIT
  int shift = 2 * DISTORTION_PRECISION_ADJUSTMENT(bitDepth);
#endif

  for(int k = 0; k < MAX_CCSAO_CLASS_NUM; k++)
  {
    if(m_ccSaoStatFrame.count[k] == 0)
      continue;

    quantOffsets[k] =
#if JVET_AJ0237_INTERNAL_12BIT
      (int) xRoundIbdi(bitDepth, (double)(m_ccSaoStatFrame.diff [k] << DISTORTION_PRECISION_ADJUSTMENT(bitDepth))
                               / (double)((int64_t)m_ccSaoStatFrame.count[k] << m_offsetStepLog2[compID]));
#else
      (int) xRoundIbdi(bitDepth, (double)(m_ccSaoStatFrame.diff [k] << DISTORTION_PRECISION_ADJUSTMENT(bitDepth))
                               / (double)(m_ccSaoStatFrame.count[k]));
#endif
    quantOffsets[k] = Clip3(-MAX_CCSAO_OFFSET_THR, MAX_CCSAO_OFFSET_THR, quantOffsets[k]);
  }

  int64_t dist[MAX_CCSAO_CLASS_NUM] = { 0 };
  double  cost[MAX_CCSAO_CLASS_NUM] = { 0 };
  for (int k = 0; k < MAX_CCSAO_CLASS_NUM; k++)
  {
    cost[k] = m_lambda[compID];
    if (quantOffsets[k] != 0)
    {
#if JVET_AJ0237_INTERNAL_12BIT
      quantOffsets[k] = estCcSaoIterOffset(m_lambda[compID], quantOffsets[k], m_ccSaoStatFrame.count[k], m_ccSaoStatFrame.diff[k], shift, m_offsetStepLog2[compID], dist[k], cost[k], MAX_CCSAO_OFFSET_THR);
#else
      quantOffsets[k] = estCcSaoIterOffset(m_lambda[compID], quantOffsets[k], m_ccSaoStatFrame.count[k], m_ccSaoStatFrame.diff[k], 0, 0, dist[k], cost[k], MAX_CCSAO_OFFSET_THR);
#endif
    }
  }

  for (int k = 0; k < MAX_CCSAO_CLASS_NUM; k++)
  {
    CHECK(quantOffsets[k] < -MAX_CCSAO_OFFSET_THR || quantOffsets[k] > MAX_CCSAO_OFFSET_THR, "Exceeded valid range for CCSAO offset");
    offset[k] = quantOffsets[k];
  }
}
int EncSampleAdaptiveOffset::getStoreIdx(const int setIdx, CcSaoEncParam& ccsaoEncParam)
{
  if (ccsaoEncParam.setType[setIdx] == CCSAO_SET_TYPE_BAND)
  {
    return getCcSaoBandStatIdx(ccsaoEncParam.candPos[setIdx][COMPONENT_Y], ccsaoEncParam.bandNum[setIdx][COMPONENT_Y], ccsaoEncParam.bandNum[setIdx][COMPONENT_Cb], ccsaoEncParam.bandNum[setIdx][COMPONENT_Cr]);
  }
  else
  {
    const uint16_t edgeCmp = ccsaoEncParam.candPos[setIdx][COMPONENT_Cb];
    const uint16_t edgeIdc = ccsaoEncParam.bandNum[setIdx][COMPONENT_Cr];
    const uint16_t edgeDir = ccsaoEncParam.candPos[setIdx][COMPONENT_Y];
    const uint16_t edgeThr = ccsaoEncParam.bandNum[setIdx][COMPONENT_Cb];
    const uint16_t bandIdc = ccsaoEncParam.bandNum[setIdx][COMPONENT_Y];
    return getCcSaoEdgeStatIdx(bandIdc, edgeCmp, edgeIdc, (SAOModeNewTypes)edgeDir, edgeThr);
  }
}
void EncSampleAdaptiveOffset::getCcSaoDistortion(const ComponentID compID, const int setIdx, CcSaoEncParam& ccsaoEncParam, int64_t* trainingDistortion[MAX_CCSAO_SET_NUM]
#if JVET_AJ0237_INTERNAL_12BIT
, const int shift
#endif
)
{
  ::memset(trainingDistortion[setIdx], 0, sizeof(int64_t) * m_numCTUsInPic);
  int setType = ccsaoEncParam.setType[setIdx];
  int storeIdx = getStoreIdx(setIdx, ccsaoEncParam);
  short* offset = ccsaoEncParam.offset[setIdx];
  for (int ctbIdx = 0; ctbIdx < m_numCTUsInPic; ctbIdx++)
  {
    for (int k = 0; k < MAX_CCSAO_CLASS_NUM; k++)
    {
      trainingDistortion[setIdx][ctbIdx]
#if JVET_AJ0237_INTERNAL_12BIT
        += estSaoDist(m_ccSaoStatCtb[setType][storeIdx][ctbIdx].count[k], offset[k], m_ccSaoStatCtb[setType][storeIdx][ctbIdx].diff[k], shift, m_offsetStepLog2[compID]);
#else
        += estSaoDist(m_ccSaoStatCtb[setType][storeIdx][ctbIdx].count[k], offset[k], m_ccSaoStatCtb[setType][storeIdx][ctbIdx].diff[k], 0);
#endif
    }
  }
}

void EncSampleAdaptiveOffset::determineCcSaoControlIdc(CodingStructure& cs, const ComponentID compID 
                                                     , const int ctuWidthC, const int ctuHeightC, const int picWidthC, const int picHeightC
                                                     , CcSaoEncParam& ccSaoParam, uint8_t* ccSaoControl
                                                     , int64_t* trainingDistorsion[MAX_CCSAO_SET_NUM]
                                                     , int64_t& curTotalDist, double& curTotalRate)
{
  bool setEnabled[MAX_CCSAO_SET_NUM];
  std::fill_n(setEnabled, MAX_CCSAO_SET_NUM, false);

  SetIdxCount setIdxCount[MAX_CCSAO_SET_NUM];
  for (int i = 0; i < MAX_CCSAO_SET_NUM; i++)
  {
    setIdxCount[i].setIdx = i;
    setIdxCount[i].count  = 0;
  }

  double prevRate = curTotalRate;

  TempCtx ctxInitial(m_ctxPool);
  TempCtx ctxBest(m_ctxPool);
  TempCtx ctxStart(m_ctxPool);
  ctxInitial = SubCtx(Ctx::CcSaoControlIdc, m_CABACEstimator->getCtx());
  ctxBest    = SubCtx(Ctx::CcSaoControlIdc, m_CABACEstimator->getCtx());

  int ctbIdx = 0;
  for (int yCtb = 0; yCtb < picHeightC; yCtb += ctuHeightC)
  {
    for (int xCtb = 0; xCtb < picWidthC; xCtb += ctuWidthC)
    {
      int64_t  bestDist   = MAX_INT;
      double   bestRate   = MAX_DOUBLE;
      double   bestCost   = MAX_DOUBLE;
      uint8_t  bestSetIdc = 0;
      uint8_t  bestSetIdx = 0;

      m_CABACEstimator->getCtx() = SubCtx(Ctx::CcSaoControlIdc,ctxBest);
      ctxStart                   = SubCtx(Ctx::CcSaoControlIdc, m_CABACEstimator->getCtx());

      for (int setIdx = 0; setIdx <= MAX_CCSAO_SET_NUM; setIdx++)
      {
        if (setIdx < MAX_CCSAO_SET_NUM && !ccSaoParam.setEnabled[setIdx])
          continue;

        uint8_t setIdc = ccSaoParam.mapIdxToIdc[setIdx];
        m_CABACEstimator->getCtx() = SubCtx(Ctx::CcSaoControlIdc,ctxStart);
        m_CABACEstimator->resetBits();
        const Position lumaPos = Position({ xCtb << getComponentScaleX(compID, cs.pcv->chrFormat),
                                            yCtb << getComponentScaleY(compID, cs.pcv->chrFormat) });
        m_CABACEstimator->codeCcSaoControlIdc(setIdc, cs, compID, ctbIdx, ccSaoControl, lumaPos, ccSaoParam.setNum);
        int64_t dist = setIdx == MAX_CCSAO_SET_NUM ? 0 : trainingDistorsion[setIdx][ctbIdx];
        double  rate = FRAC_BITS_SCALE * m_CABACEstimator->getEstFracBits();
        double  cost = rate * m_lambda[compID] + dist;

        if (cost < bestCost)
        {
          bestCost   = cost;
          bestRate   = rate;
          bestDist   = dist;
          bestSetIdc = setIdc;
          bestSetIdx = setIdx;
          ctxBest = SubCtx(Ctx::CcSaoControlIdc, m_CABACEstimator->getCtx());
          ccSaoControl[ctbIdx] = setIdx == MAX_CCSAO_SET_NUM ? 0 : setIdx + 1;
        }
      }
      if (bestSetIdc != 0)
      {
        setEnabled [bestSetIdx] = true;
        setIdxCount[bestSetIdx].count++;
      }
      curTotalRate += bestRate;
      curTotalDist += bestDist;
      ctbIdx++;
    }
  }

  if (!ccSaoParam.reusePrv)
  {
  std::copy_n(setEnabled, MAX_CCSAO_SET_NUM, ccSaoParam.setEnabled);

  std::stable_sort(setIdxCount, setIdxCount + MAX_CCSAO_SET_NUM, compareSetIdxCount);

  int setIdc = 1;
  ccSaoParam.setNum = 0;
  for (SetIdxCount &s : setIdxCount)
  {
    int setIdx = s.setIdx;
    if (ccSaoParam.setEnabled[setIdx])
    {
      ccSaoParam.mapIdxToIdc[setIdx] = setIdc;
      ccSaoParam.setNum++;
      setIdc++;
    }
  }

  curTotalRate = prevRate;
  m_CABACEstimator->getCtx() = SubCtx(Ctx::CcSaoControlIdc,ctxInitial);
  m_CABACEstimator->resetBits();
  ctbIdx = 0;
  for (int yCtb = 0; yCtb < picHeightC; yCtb += ctuHeightC)
  {
    for (int xCtb = 0; xCtb < picWidthC; xCtb += ctuWidthC)
    {
      const int setIdxPlus1 = ccSaoControl[ctbIdx];
      const Position lumaPos = Position({ xCtb << getComponentScaleX(compID, cs.pcv->chrFormat), 
                                          yCtb << getComponentScaleY(compID, cs.pcv->chrFormat) });

      m_CABACEstimator->codeCcSaoControlIdc(setIdxPlus1 == 0 ? 0 : ccSaoParam.mapIdxToIdc[setIdxPlus1 - 1],
                                            cs, compID, ctbIdx, ccSaoControl, lumaPos, ccSaoParam.setNum);
      ctbIdx++;
    }
  }
  curTotalRate += FRAC_BITS_SCALE*m_CABACEstimator->getEstFracBits();
  }

  // restore for next iteration
  m_CABACEstimator->getCtx() = SubCtx(Ctx::CcSaoControlIdc,ctxInitial);
}

int EncSampleAdaptiveOffset::lengthUvlc(int uiCode)
{
  int uiLength = 1;
  int uiTemp = ++uiCode;

  CHECK(!uiTemp, "Integer overflow");

  while (1 != uiTemp)
  {
    uiTemp >>= 1;
    uiLength += 2;
  }
  // Take care of cases where uiLength > 32
  return (uiLength >> 1) + ((uiLength + 1) >> 1);
}

int EncSampleAdaptiveOffset::getCcSaoParamRate(const ComponentID compID, const CcSaoEncParam& ccSaoParam)
{
  int bits = 0;

  if (ccSaoParam.setNum > 0)
  {
    bits += lengthUvlc(ccSaoParam.setNum - 1);

    int signaledSetNum = 0;
    for (int setIdx = 0; setIdx < MAX_CCSAO_SET_NUM; setIdx++)
    {
      if (ccSaoParam.setEnabled[setIdx])
      {
        bits += 1;
        if (ccSaoParam.setType[setIdx] == CCSAO_SET_TYPE_EDGE)
        {
          bits += m_extChroma ? MAX_CCSAO_EDGE_CMP_BITS : 0;
          bits += MAX_CCSAO_EDGE_IDC_BITS;
          bits += MAX_CCSAO_EDGE_DIR_BITS;
          bits += MAX_CCSAO_EDGE_THR_BITS;
          bits += MAX_CCSAO_BAND_IDC_BITS;
        }
        else
        {
          bits += MAX_CCSAO_CAND_POS_Y_BITS;
          bits += MAX_CCSAO_BAND_NUM_Y_BITS;
          bits += MAX_CCSAO_BAND_NUM_U_BITS;
          bits += MAX_CCSAO_BAND_NUM_V_BITS;
        }
        int classNum = getCcSaoClassNumEnc(setIdx, ccSaoParam);

        for (int i = 0; i < classNum; i++)
        {
          bits += lengthUvlc(abs(ccSaoParam.offset[setIdx][i])) + (ccSaoParam.offset[setIdx][i] == 0 ? 0 : 1);
        }
        signaledSetNum++;
      }
    }
    CHECK(signaledSetNum != ccSaoParam.setNum, "Number of sets signaled not the same as indicated");
  }
  return bits;
}

int EncSampleAdaptiveOffset::getCcSaoClassNumEnc(const int setIdx, const CcSaoEncParam& ccSaoParam)
{
  int classNum = 0;

  if (ccSaoParam.setType[setIdx] == CCSAO_SET_TYPE_EDGE)
  {
    int bandIdc = ccSaoParam.bandNum[setIdx][COMPONENT_Y ], bandNum = g_ccSaoBandTab[bandIdc][1];
    int edgeIdc = ccSaoParam.bandNum[setIdx][COMPONENT_Cr], edgeNum = g_ccSaoEdgeNum[edgeIdc][0];
    classNum = bandNum * edgeNum;
  }
  else
  {
    classNum = ccSaoParam.bandNum[setIdx][COMPONENT_Y ]
             * ccSaoParam.bandNum[setIdx][COMPONENT_Cb]
             * ccSaoParam.bandNum[setIdx][COMPONENT_Cr];
  }
  
  return classNum;
}

void EncSampleAdaptiveOffset::deriveCcSaoRDO(CodingStructure& cs, const ComponentID compID, int64_t* trainingDistortion[MAX_CCSAO_SET_NUM], CcSaoEncParam& bestCcSaoParam, CcSaoEncParam& tempCcSaoParam, uint8_t* bestCcSaoControl, uint8_t* tempCcSaoControl, double& bestCost, double& tempCost)
{
  const int scaleX          = getComponentScaleX(compID, cs.pcv->chrFormat);
  const int scaleY          = getComponentScaleY(compID, cs.pcv->chrFormat);
  const int ctuWidthC       = cs.pcv->maxCUWidth  >> scaleX;
  const int ctuHeightC      = cs.pcv->maxCUHeight >> scaleY;
  const int picWidthC       = cs.pcv->lumaWidth   >> scaleX;
  const int picHeightC      = cs.pcv->lumaHeight  >> scaleY;
  const int maxTrainingIter = 15;

  const TempCtx ctxStartCcSaoControlFlag  ( m_ctxPool, SubCtx( Ctx::CcSaoControlIdc, m_CABACEstimator->getCtx() ) );

#if JVET_AJ0237_INTERNAL_12BIT
  const int shift = 2 * DISTORTION_PRECISION_ADJUSTMENT(cs.sps->getBitDepth(toChannelType(compID)));
#endif

  int    trainingIter = 0;
  bool   keepTraining = true;
  bool   improved = false;
  double prevCost = MAX_DOUBLE;
  while (keepTraining)
  {
    improved = false;

    for (int setIdx = 0; setIdx < MAX_CCSAO_SET_NUM; setIdx++)
    {
      if (tempCcSaoParam.setEnabled[setIdx])
      {
        if (tempCcSaoParam.reusePrv)
        {
          getCcSaoDistortion(compID, setIdx
            , tempCcSaoParam, trainingDistortion
#if JVET_AJ0237_INTERNAL_12BIT
            , shift
#endif
                            );
        }
        else
        {
          getCcSaoFrameStats(compID, setIdx, tempCcSaoControl, tempCcSaoParam);
          deriveCcSaoOffsets(compID, cs.sps->getBitDepth(toChannelType(compID)), tempCcSaoParam.offset[setIdx]);
          getCcSaoDistortion(compID, setIdx, tempCcSaoParam, trainingDistortion
#if JVET_AJ0237_INTERNAL_12BIT
            , shift
#endif
          );
        }
      }
    }

    m_CABACEstimator->getCtx() = SubCtx(Ctx::CcSaoControlIdc,ctxStartCcSaoControlFlag);

    int64_t curTotalDist = 0;
    double  curTotalRate = 0;
    if (tempCcSaoParam.reusePrv == CCSAO_REUSE_PARAM_CTU)
    {
      for (int ctbIdx = 0; ctbIdx < cs.pcv->sizeInCtus; ctbIdx++)
      {
        if (tempCcSaoControl[ctbIdx])
        {
          int setIdx = tempCcSaoControl[ctbIdx] - 1;
          curTotalDist += trainingDistortion[setIdx][ctbIdx];
        }
      }
    }
    else
    {
      determineCcSaoControlIdc(cs, compID, ctuWidthC, ctuHeightC, picWidthC, picHeightC,tempCcSaoParam, tempCcSaoControl, trainingDistortion,curTotalDist, curTotalRate);
    }
    if (tempCcSaoParam.setNum > 0)
    {
      curTotalRate += !cs.slice->isIntra() ? 1 : 0;  // +1 reusePrv flag 
      curTotalRate += tempCcSaoParam.reusePrv ? 1 : 0;  // +1 reuseMode flag 
      curTotalRate += tempCcSaoParam.reusePrv 
                    ? MAX_CCSAO_PRV_NUM_BITS 
                    : getCcSaoParamRate(compID, tempCcSaoParam);
      tempCost = curTotalRate * m_lambda[compID] + curTotalDist;

      if (tempCost < prevCost)
      {
        prevCost = tempCost;
        improved = true;
      }

      if (tempCost < bestCost)
      {
        bestCost = tempCost;
        bestCcSaoParam = tempCcSaoParam;
        memcpy(bestCcSaoControl, tempCcSaoControl, sizeof(uint8_t) * m_numCTUsInPic);
      }
    }

    trainingIter++;
    if (!improved || trainingIter > maxTrainingIter || tempCcSaoParam.reusePrv)
    {
      keepTraining = false;
    }
  }
}

void EncSampleAdaptiveOffset::setupCcSaoPrv(CodingStructure &cs)
{
  for (int compIdx = 0; compIdx < MAX_NUM_COMPONENT; compIdx++)
  {
    if (m_ccSaoComParam.enabled[compIdx] && m_ccSaoComParam.reusePrv[compIdx] != CCSAO_REUSE_PARAM_CTU)
    {
      if (g_ccSaoPrvParam[compIdx].size() == MAX_CCSAO_PRV_NUM)
      {
        g_ccSaoPrvParam[compIdx].pop_back();
      }

      CcSaoPrvParam prvParam;
      prvParam.temporalId = cs.slice->getTLayer();
      prvParam.setNum     = m_ccSaoComParam.setNum[compIdx];
      std::memcpy( prvParam.setEnabled, m_ccSaoComParam.setEnabled[compIdx], sizeof( prvParam.setEnabled ) );
      std::memcpy( prvParam.setType,    m_ccSaoComParam.setType   [compIdx], sizeof( prvParam.setType    ) );
      std::memcpy( prvParam.candPos,    m_ccSaoComParam.candPos   [compIdx], sizeof( prvParam.candPos    ) );
      std::memcpy( prvParam.bandNum,    m_ccSaoComParam.bandNum   [compIdx], sizeof( prvParam.bandNum    ) );
      std::memcpy( prvParam.offset,     m_ccSaoComParam.offset    [compIdx], sizeof( prvParam.offset     ) );
      prvParam.picHeight = m_picHeight;
      prvParam.picWidth = m_picWidth;
      g_ccSaoPrvParam[compIdx].insert(g_ccSaoPrvParam[compIdx].begin(), prvParam);
    }
  }
}
#endif
//! \}
