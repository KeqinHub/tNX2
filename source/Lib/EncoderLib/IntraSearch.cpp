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

/** \file     EncSearch.cpp
 *  \brief    encoder intra search class
 */

#include "IntraSearch.h"

#include "EncModeCtrl.h"

#include "CommonLib/CommonDef.h"
#include "CommonLib/Rom.h"
#include "CommonLib/Picture.h"
#include "CommonLib/UnitTools.h"
#if JVET_V0094_AF0112_BILATERAL_FILTER
#include "CommonLib/BilateralFilter.h"
#endif

#include "CommonLib/dtrace_next.h"
#include "CommonLib/dtrace_buffer.h"
#if JVET_AJ0249_NEURAL_NETWORK_BASED
#include "CommonLib/IntraPredictionNN.h"
#endif
#include <math.h>
#include <limits>

#define IntraLumaCtx(c) SubCtx( Ctx::IntraLuma, c)
#define IntraChromaCtx(c) SubCtx( Ctx::IntraChroma, c)
#if INTRA_TMP
#define IntraTmpCtx(c) SubCtx( Ctx::IntraTmp, c)
#endif

 //! \ingroup EncoderLib
 //! \{
#define PLTCtx(c) SubCtx( Ctx::Palette, c )
IntraSearch::IntraSearch()
  : m_pSplitCS(nullptr)
  , m_pFullCS(nullptr)
  , m_pBestCS(nullptr)
  , m_pcEncCfg(nullptr)
#if JVET_V0094_AF0112_BILATERAL_FILTER
  , m_bilateralFilter(nullptr)
#endif
  , m_pcTrQuant(nullptr)
  , m_pcRdCost(nullptr)
  , m_pcReshape(nullptr)
  , m_CABACEstimator(nullptr)
  , m_ctxPool(nullptr)
  , m_isInitialized(false)
{
  for( uint32_t ch = 0; ch < MAX_NUM_TBLOCKS; ch++ )
  {
    m_pSharedPredTransformSkip[ch] = nullptr;
  }
#if EIP
  for (int i = 0; i < NUM_DERIVED_EIP; i++)
  {
    m_eipPredBuf[i] = nullptr;
  }
  for(int i = 0; i < MAX_MERGE_EIP;i++)
  {
    m_eipMergePredBuf[i] = nullptr;
  }
#endif
  m_minErrorIndexMap = nullptr;
  for (unsigned i = 0; i < (MAXPLTSIZE + 1); i++)
  {
    m_indexError[i] = nullptr;
  }
  for (unsigned i = 0; i < NUM_TRELLIS_STATE; i++)
  {
    m_statePtRDOQ[i] = nullptr;
  }
#if PDP_STORAGE
  for( int i = 0; i < NUM_LUMA_MODE; i++ )
  {
    m_pdpIntraPredBuf[ i ] = nullptr;
  }
#endif
}

void IntraSearch::destroy()
{
  CHECK( !m_isInitialized, "Not initialized" );

  if( m_pcEncCfg )
  {
    const uint32_t numLayersToAllocateSplit = 1;
    const uint32_t numLayersToAllocateFull  = 1;
    const int      numSaveLayersToAllocate  = 2;

    for (uint32_t layer = 0; layer < numSaveLayersToAllocate; layer++)
    {
      m_pSaveCS[layer]->destroy();
      delete m_pSaveCS[layer];
    }

    const uint32_t numWidths  = gp_sizeIdxInfo->numWidths();
    const uint32_t numHeights = gp_sizeIdxInfo->numHeights();

    for( uint32_t width = 0; width < numWidths; width++ )
    {
      for( uint32_t height = 0; height < numHeights; height++ )
      {
        if( gp_sizeIdxInfo->isCuSize( gp_sizeIdxInfo->sizeFrom( width ) ) && gp_sizeIdxInfo->isCuSize( gp_sizeIdxInfo->sizeFrom( height ) ) 
          && gp_sizeIdxInfo->sizeFrom(width) <= m_pcEncCfg->getMaxCUWidth() && gp_sizeIdxInfo->sizeFrom(height) <= m_pcEncCfg->getMaxCUHeight())
        {
          for (uint32_t layer = 0; layer < numLayersToAllocateSplit; layer++)
          {
            m_pSplitCS[width][height][layer]->destroy();

            delete m_pSplitCS[width][height][layer];
          }

          for (uint32_t layer = 0; layer < numLayersToAllocateFull; layer++)
          {
            m_pFullCS[width][height][layer]->destroy();

            delete m_pFullCS[width][height][layer];
          }

          delete[] m_pSplitCS[width][height];
          delete[] m_pFullCS [width][height];

          m_pBestCS[width][height]->destroy();
          m_pTempCS[width][height]->destroy();

          delete m_pTempCS[width][height];
          delete m_pBestCS[width][height];
        }
      }

      delete[] m_pSplitCS[width];
      delete[] m_pFullCS [width];

      delete[] m_pTempCS[width];
      delete[] m_pBestCS[width];
    }

    delete[] m_pSplitCS;
    delete[] m_pFullCS;

    delete[] m_pBestCS;
    delete[] m_pTempCS;

    delete[] m_pSaveCS;
  }

  m_pSplitCS = m_pFullCS = nullptr;

  m_pBestCS = m_pTempCS = nullptr;

  m_pSaveCS = nullptr;

  for( uint32_t ch = 0; ch < MAX_NUM_TBLOCKS; ch++ )
  {
    delete[] m_pSharedPredTransformSkip[ch];
    m_pSharedPredTransformSkip[ch] = nullptr;
  }

  m_tmpStorageCtu.destroy();
  m_colorTransResiBuf.destroy();
#if INTRA_CHROMA_CCCM
  for (uint32_t ccpIdx = 0; ccpIdx < NUM_CCP_MODES_IN_CCCM; ccpIdx++)
  {
    for (uint32_t cccmIdx = 0; cccmIdx < NUM_CCCM_MODES; cccmIdx++)
    {
      m_cccmStorage[ccpIdx][cccmIdx].destroy();
    }
  }
#endif
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  for( uint32_t ccpIdx = 0; ccpIdx < ( MAX_CCP_CAND_LIST_SIZE << 1 ); ccpIdx++ )
  {
    m_ccpMergeAdjustStorage[ccpIdx].destroy();
  }
#endif
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  m_ddCcpStorage.destroy();

  for (int i = 0; i < MAX_DDCCP_FUSION_NUM; i++)
  {
    m_ccpFusionStorage[i].destroy();
  }
#endif
#if JVET_AA0126_GLM
  for (uint32_t ccpIdx = 0; ccpIdx < NUM_CCP_MODES_IN_GLM; ccpIdx++)
  {
    for (uint32_t glmIdx = 0; glmIdx < NUM_GLM_PATTERN * NUM_GLM_MODE; glmIdx++)
    {
      m_glmStorage[ccpIdx][glmIdx].destroy();
    }
  }
#endif
#if TMRL_CHROMA
  for (uint32_t i = 0; i < CHROMA_TMRL_LIST_SIZE; i++)
  {
    m_chromaMrlStorage[i].destroy();
  }
#endif
#if JVET_Z0050_CCLM_SLOPE
  for (uint32_t i = 0; i < NUM_CCP_MODES_IN_CCLM_SLOPE_ADJ; i++)
  {
    m_cclmSlopeAdjStorage[i].destroy();
  }
#endif
#if JVET_AD0188_CCP_MERGE
  for (uint32_t i = 0; i < MAX_CCP_CAND_LIST_SIZE; i++)
  {
    m_intraCcpMergeStorage[i].destroy();
  }
#endif
#if JVET_AD0120_LBCCP
  for (uint32_t i = 0; i < LBCCP_MM_MODE_NUM; i++)
  {
    m_lbccpStorage[i].destroy();
  }
#endif
#if EIP
  for (int i = 0; i < NUM_DERIVED_EIP; i++)
  {
    delete[] m_eipPredBuf[i];
    m_eipPredBuf[i] = nullptr;
  }
  for(int i = 0; i < MAX_MERGE_EIP;i++)
  {
    delete[] m_eipMergePredBuf[i];
    m_eipMergePredBuf[i] = nullptr;
  }
#endif
#if INTRA_CHROMA_PREDICTOR_REUSE
  for (uint32_t i = 0; i < NUM_CHROMA_INTRA_MODE; i++)
  {
    m_normalChromaModesStorage[i].destroy();
  }
  m_dimdFusionStorage.destroy();
#endif
  m_isInitialized = false;
  if (m_indexError[0] != nullptr)
  {
    for (unsigned i = 0; i < (MAXPLTSIZE + 1); i++)
    {
      delete[] m_indexError[i];
      m_indexError[i] = nullptr;
    }
  }
  if (m_minErrorIndexMap != nullptr)
  {
    delete[] m_minErrorIndexMap;
    m_minErrorIndexMap = nullptr;
  }
  if (m_statePtRDOQ[0] != nullptr)
  {
    for (unsigned i = 0; i < NUM_TRELLIS_STATE; i++)
    {
      delete[] m_statePtRDOQ[i];
      m_statePtRDOQ[i] = nullptr;
    }
  }
#if PDP_STORAGE
  for (int i = 0; i < NUM_LUMA_MODE; i++)
  {
    if (m_pdpIntraPredBuf[i])
    {
      delete[] m_pdpIntraPredBuf[i];
      m_pdpIntraPredBuf[i] = nullptr;
    }
  }
#endif
}

IntraSearch::~IntraSearch()
{
  if( m_isInitialized )
  {
    destroy();
  }
}
#if JVET_AJ0249_NEURAL_NETWORK_BASED
void IntraSearch::resetIndicesRepresentationPnnMemories()
{
  for (auto it{m_indicesRepresentationPnn.begin()}; it != m_indicesRepresentationPnn.end(); it++)
  {
    std::fill(it->begin(), it->end(), MAX_INT);
  }
}
#endif
void IntraSearch::init(EncCfg *pcEncCfg,
#if JVET_V0094_AF0112_BILATERAL_FILTER
                       BilateralFilter* bilateralFilter,
#endif 
  TrQuant *pcTrQuant, RdCost *pcRdCost, CABACWriter *CABACEstimator,
                       CtxPool *ctxPool, const uint32_t maxCUWidth, const uint32_t maxCUHeight,
                       const uint32_t maxTotalCUDepth, EncReshape *pcReshape, const unsigned bitDepthY)
{
  CHECK(m_isInitialized, "Already initialized");

  m_pcEncCfg       = pcEncCfg;
#if JVET_V0094_AF0112_BILATERAL_FILTER
  m_bilateralFilter = bilateralFilter;
#endif
  m_pcTrQuant      = pcTrQuant;
  m_pcRdCost       = pcRdCost;
  m_CABACEstimator = CABACEstimator;
  m_ctxPool        = ctxPool;
  m_pcReshape      = pcReshape;

  const ChromaFormat cform = pcEncCfg->getChromaFormatIdc();

  IntraPrediction::init(cform, pcEncCfg->getBitDepth(ChannelType::LUMA)
#if JVET_AJ0249_NEURAL_NETWORK_BASED
, pcEncCfg->getNnipMode()
#endif 
#if JVET_AK0118_BF_FOR_INTRA_PRED
  , m_pcReshape, m_bilateralFilter
#endif
  );
  m_tmpStorageCtu.create(UnitArea(cform, Area(0, 0, maxCUWidth, maxCUHeight)));
  m_colorTransResiBuf.create(UnitArea(cform, Area(0, 0, maxCUWidth, maxCUHeight)));
#if INTRA_CHROMA_CCCM
  for (uint32_t ccpIdx = 0; ccpIdx < NUM_CCP_MODES_IN_CCCM; ccpIdx++)
  {
    for (uint32_t cccmIdx = 0; cccmIdx < NUM_CCCM_MODES; cccmIdx++)
    {
      m_cccmStorage[ccpIdx][cccmIdx].create(UnitArea(cform, Area(0, 0, MAX_CU_SIZE, MAX_CU_SIZE)));
    }
  }
#endif
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  for( uint32_t ccpIdx = 0; ccpIdx < ( MAX_CCP_CAND_LIST_SIZE << 1 ); ccpIdx++ )
  {
    m_ccpMergeAdjustStorage[ccpIdx].create( UnitArea( cform, Area( 0, 0, maxCUWidth, maxCUHeight ) ) );
  }
#endif
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  m_ddCcpStorage.create(UnitArea(cform, Area(0, 0, maxCUWidth, maxCUHeight)));

  for (int i = 0; i < MAX_DDCCP_FUSION_NUM; i++)
  {
    m_ccpFusionStorage[i].create(UnitArea(cform, Area(0, 0, maxCUWidth, maxCUHeight)));
  }
#endif
#if JVET_AA0126_GLM
  for (uint32_t ccpIdx = 0; ccpIdx < NUM_CCP_MODES_IN_GLM; ccpIdx++)
  {
    for (uint32_t glmIdx = 0; glmIdx < NUM_GLM_PATTERN * NUM_GLM_MODE; glmIdx++)
    {
      m_glmStorage[ccpIdx][glmIdx].create(UnitArea(cform, Area(0, 0, MAX_CU_SIZE, MAX_CU_SIZE)));
    }
  }
#endif
#if TMRL_CHROMA
  for (uint32_t i = 0; i < CHROMA_TMRL_LIST_SIZE; i++)
  {
    m_chromaMrlStorage[i].create(UnitArea(cform, Area(0, 0, maxCUWidth, maxCUHeight)));
  }
#endif
#if JVET_Z0050_CCLM_SLOPE
  for (uint32_t i = 0; i < NUM_CCP_MODES_IN_CCLM_SLOPE_ADJ; i++)
  {
    m_cclmSlopeAdjStorage[i].create(UnitArea(cform, Area(0, 0, MAX_CU_SIZE, MAX_CU_SIZE)));
  }
#endif
#if JVET_AD0188_CCP_MERGE
  for (uint32_t i = 0; i < MAX_CCP_CAND_LIST_SIZE; i++)
  {
    m_intraCcpMergeStorage[i].create(UnitArea(cform, Area(0, 0, MAX_CU_SIZE, MAX_CU_SIZE)));
  }
#endif
#if JVET_AD0120_LBCCP
  for (uint32_t i = 0; i < LBCCP_MM_MODE_NUM; i++)
  {
    m_lbccpStorage[i].create(UnitArea(cform, Area(0, 0, MAX_CU_SIZE, MAX_CU_SIZE)));
  }
#endif
#if EIP
  for (int i = 0; i < NUM_DERIVED_EIP; i++)
  {
    m_eipPredBuf[i] = new Pel[MAX_EIP_SIZE * MAX_EIP_SIZE];
  }
  for(int i = 0; i < MAX_MERGE_EIP;i++)
  {
    m_eipMergePredBuf[i] = new Pel[MAX_EIP_SIZE * MAX_EIP_SIZE];
  }
#endif
#if INTRA_CHROMA_PREDICTOR_REUSE
  for (uint32_t i = 0; i < NUM_CHROMA_INTRA_MODE; i++)
  {
    m_normalChromaModesStorage[i].create(UnitArea(cform, Area(0, 0, maxCUWidth, maxCUHeight)));
  }
  m_dimdFusionStorage.create(UnitArea(cform, Area(0, 0, maxCUWidth, maxCUHeight)));
#endif

  for( uint32_t ch = 0; ch < MAX_NUM_TBLOCKS; ch++ )
  {
    m_pSharedPredTransformSkip[ch] = new Pel[maxCUWidth * maxCUHeight];
  }

  const uint32_t numWidths  = gp_sizeIdxInfo->numWidths();
  const uint32_t numHeights = gp_sizeIdxInfo->numHeights();

  const uint32_t numLayersToAllocateSplit = 1;
  const uint32_t numLayersToAllocateFull  = 1;

  m_pBestCS = new CodingStructure**[numWidths];
  m_pTempCS = new CodingStructure**[numWidths];

  m_pFullCS  = new CodingStructure***[numWidths];
  m_pSplitCS = new CodingStructure***[numWidths];
  for( uint32_t width = 0; width < numWidths; width++ )
  {
    m_pBestCS[width] = new CodingStructure*[numHeights];
    m_pTempCS[width] = new CodingStructure*[numHeights];

    m_pFullCS [width] = new CodingStructure**[numHeights];
    m_pSplitCS[width] = new CodingStructure**[numHeights];

    for( uint32_t height = 0; height < numHeights; height++ )
    {
      if(  gp_sizeIdxInfo->isCuSize( gp_sizeIdxInfo->sizeFrom( width ) ) && gp_sizeIdxInfo->isCuSize( gp_sizeIdxInfo->sizeFrom( height ) ) 
        && gp_sizeIdxInfo->sizeFrom(width) <= maxCUWidth && gp_sizeIdxInfo->sizeFrom(height) <= maxCUHeight)
      {
        m_pBestCS[width][height] = new CodingStructure(m_unitPool);
        m_pTempCS[width][height] = new CodingStructure(m_unitPool);

        m_pBestCS[width][height]->create(m_pcEncCfg->getChromaFormatIdc(), Area(0, 0, gp_sizeIdxInfo->sizeFrom(width), gp_sizeIdxInfo->sizeFrom(height)), false, (bool)pcEncCfg->getPLTMode());
        m_pTempCS[width][height]->create(m_pcEncCfg->getChromaFormatIdc(), Area(0, 0, gp_sizeIdxInfo->sizeFrom(width), gp_sizeIdxInfo->sizeFrom(height)), false, (bool)pcEncCfg->getPLTMode());

        m_pFullCS[width][height]  = new CodingStructure *[numLayersToAllocateFull];
        m_pSplitCS[width][height] = new CodingStructure *[numLayersToAllocateSplit];

        for (uint32_t layer = 0; layer < numLayersToAllocateFull; layer++)
        {
          m_pFullCS[width][height][layer] = new CodingStructure(m_unitPool);

          m_pFullCS[width][height][layer]->create(m_pcEncCfg->getChromaFormatIdc(), Area(0, 0, gp_sizeIdxInfo->sizeFrom(width), gp_sizeIdxInfo->sizeFrom(height)), false, (bool)pcEncCfg->getPLTMode());
        }

        for (uint32_t layer = 0; layer < numLayersToAllocateSplit; layer++)
        {
          m_pSplitCS[width][height][layer] = new CodingStructure(m_unitPool);
          m_pSplitCS[width][height][layer]->create(m_pcEncCfg->getChromaFormatIdc(), Area(0, 0, gp_sizeIdxInfo->sizeFrom(width), gp_sizeIdxInfo->sizeFrom(height)), false, (bool)pcEncCfg->getPLTMode());
        }
      }
      else
      {
        m_pBestCS[width][height] = nullptr;
        m_pTempCS[width][height] = nullptr;

        m_pFullCS [width][height] = nullptr;
        m_pSplitCS[width][height] = nullptr;
      }
    }
  }

  const int numSaveLayersToAllocate = 2;

  m_pSaveCS = new CodingStructure *[numSaveLayersToAllocate];

  for (uint32_t depth = 0; depth < numSaveLayersToAllocate; depth++)
  {
    m_pSaveCS[depth] = new CodingStructure(m_unitPool);
    m_pSaveCS[depth]->create(UnitArea(cform, Area(0, 0, maxCUWidth, maxCUHeight)), false, (bool)pcEncCfg->getPLTMode());
  }

  m_isInitialized = true;
  if (pcEncCfg->getPLTMode())
  {
    if (m_indexError[0] == nullptr)
    {
      for (unsigned i = 0; i < (MAXPLTSIZE + 1); i++)
      {
        m_indexError[i] = new double[MAX_CU_BLKSIZE_PLT*MAX_CU_BLKSIZE_PLT];
      }
    }
    if (m_minErrorIndexMap == nullptr)
    {
      m_minErrorIndexMap = new uint8_t[MAX_CU_BLKSIZE_PLT*MAX_CU_BLKSIZE_PLT];
    }
    if (m_statePtRDOQ[0] == nullptr)
    {
      for (unsigned i = 0; i < NUM_TRELLIS_STATE; i++)
      {
        m_statePtRDOQ[i] = new uint8_t[MAX_CU_BLKSIZE_PLT*MAX_CU_BLKSIZE_PLT];
      }
    }
  }
#if DIMD
  m_skipObicLfnstMtsPass = false;
  m_skipDimdLfnstMtsPass = false;
#endif
#if EIP
  m_skipEipLfnstMtsPass = false;
#endif
#if TIMD
  m_skipTimdLfnstMtsPass = false;
  m_skipTimdMergeLfnstPass = false;
#endif
#if SGPM
  m_skipSgpmLfnstMtsPass = false;
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  m_skipNnLfnstMtsPass = false;
#endif
#if PDP_STORAGE
  for (int i = 0; i < NUM_LUMA_MODE; i++)
  {
    if( i>2 && i%2 )
    {
      continue;
    }
    m_pdpIntraPredBuf[i] = new Pel[ MAX_PDP_SIZE * MAX_PDP_SIZE ]; //MAX_PDP_SIZE where pdp is applied.
  }
#endif
}


//////////////////////////////////////////////////////////////////////////
// INTRA PREDICTION
//////////////////////////////////////////////////////////////////////////
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
static constexpr double COST_UNKNOWN = -65536.0;

double IntraSearch::findInterCUCost( CodingUnit &cu )
{
  if( cu.isConsIntra() && !cu.slice->isIntra() )
  {
    //search corresponding inter CU cost
    for( int i = 0; i < m_numCuInSCIPU; i++ )
    {
      if( cu.lumaPos() == m_cuAreaInSCIPU[i].pos() && cu.lumaSize() == m_cuAreaInSCIPU[i].size() )
      {
        return m_cuCostInSCIPU[i];
      }
    }
  }
  return COST_UNKNOWN;
}
#endif

#if GDR_ENABLED
int IntraSearch::getNumTopRecons(PredictionUnit &pu, int lumaDirMode, bool isChroma)
{
  const int w = isChroma ? pu.Cb().width : pu.Y().width;
  const int h = isChroma ? pu.Cb().height : pu.Y().height;

  int numOfTopRecons = w;

  const int refIdx             = pu.multiRefIdx;
  const int predModeIntra      = getModifiedWideAngle(w, h, lumaDirMode);
  const int isModeVer          = predModeIntra >= DIA_IDX;
  const int intraPredAngleMode = (isModeVer) ? predModeIntra - VER_IDX : -(predModeIntra - HOR_IDX);

  const int absAngMode         = abs(intraPredAngleMode);
  const int signAng            = intraPredAngleMode < 0 ? -1 : 1;
  const int absAng             = (lumaDirMode > DC_IDX && lumaDirMode < NUM_LUMA_MODE) ? angTable[absAngMode] : 0;

  const int invAngle           = invAngTable[absAngMode];
  const int intraPredAngle     = signAng * absAng;

  const int sideSize = isModeVer ? h : w;
  const int maxScale = 2;

  const int angularScale = std::min(maxScale, floorLog2(sideSize) - (floorLog2(3 * invAngle - 2) - 8));

  bool applyPDPC;

  // 1.0 derive PDPC
  applyPDPC  = (refIdx == 0) ? true : false;
  if (lumaDirMode > DC_IDX && lumaDirMode < NUM_LUMA_MODE)
  {
    if (intraPredAngleMode < 0)
    {
      applyPDPC &= false;
    }
    else if (intraPredAngleMode > 0)
    {
      applyPDPC &= (angularScale >= 0);
    }
  }

  // 2.0 calculate number of recons
  switch (lumaDirMode)
  {
  case PLANAR_IDX:
    numOfTopRecons = applyPDPC ? (w + 1) : (w + 1);
    break;

  case DC_IDX:
    numOfTopRecons = applyPDPC ? (w) : (w);
    break;

  case HOR_IDX:
    numOfTopRecons = applyPDPC ? (w) : (w);
    break;

  case VER_IDX:
    numOfTopRecons = applyPDPC ? (w) : (w);
    break;

  default:
    // 2..66
    // note: There should be a way to reduce the number of top recons, in case of non PDPC
    applyPDPC |= isChroma;

    if (predModeIntra >= DIA_IDX)
    {
      if (intraPredAngle < 0)
      {
        numOfTopRecons = (applyPDPC) ? (w + w) : (w + 1);
      }
      else
      {
        numOfTopRecons = (applyPDPC) ? (w + w) : (w + w);
      }
    }
    else
    {
      if (intraPredAngle < 0)
      {
        numOfTopRecons = (applyPDPC) ? (w + w) : (w);
      }
      else
      {
        numOfTopRecons = (applyPDPC) ? (w + w) : (w);
      }
    }
    break;
  }

  return numOfTopRecons;
}

bool IntraSearch::isValidIntraPredLuma(PredictionUnit &pu, int lumaDirMode)
{
  bool isValid  = true;

  if (pu.cs->picture->gdrParam.inGdrInterval)
  {
    int x = pu.Y().x;

    // count num of recons on the top
    int virX             = pu.cs->picture->gdrParam.verBoundary;
    int numOfTopRecons   = getNumTopRecons(pu, lumaDirMode, false);

    // check if recon is out of boundary
    if (x < virX && virX < (x + numOfTopRecons))
    {
      isValid = false;
    }
  }

  return isValid;
}

bool IntraSearch::isValidIntraPredChroma(PredictionUnit &pu, int lumaDirMode, int chromaDirMode)
{
  bool isValid = true;
  CodingStructure *cs = pu.cs;

  if (pu.cs->picture->gdrParam.inGdrInterval)
  {
    // note: chroma cordinate
    int cbX = pu.Cb().x;
    //int cbY = pu.Cb().y;
    int cbW = pu.Cb().width;
    int cbH = pu.Cb().height;

    int chromaScaleX = getComponentScaleX(COMPONENT_Cb, cs->area.chromaFormat);
    int chromaScaleY = getComponentScaleY(COMPONENT_Cb, cs->area.chromaFormat);

    int lumaX = cbX << chromaScaleX;
    // int lumaY = cbY << chromaScaleY;
    int lumaW = cbW << chromaScaleX;
    int lumaH = cbH << chromaScaleY;

    int numOfTopRecons = lumaW;
    int virX           = pu.cs->picture->gdrParam.verBoundary;

    // count num of recons on the top
    switch (chromaDirMode)
    {

    case LM_CHROMA_IDX :
      numOfTopRecons = lumaW;
      break;

    case MDLM_L_IDX :
      numOfTopRecons = lumaW;
      break;

    // note: could reduce the actual #of
    case MDLM_T_IDX:
      numOfTopRecons = (lumaW + lumaH);
      break;

    case DM_CHROMA_IDX: numOfTopRecons = getNumTopRecons(pu, lumaDirMode, true) << chromaScaleX; break;

    default: numOfTopRecons = getNumTopRecons(pu, chromaDirMode, true) << chromaScaleX; break;
    }

    // check if recon is out of boundary
    if (lumaX < virX && virX < (lumaX + numOfTopRecons))
    {
      isValid = false;
    }
  }

  return isValid;
}
#endif
#if EIP
void IntraSearch::fillEipDimdModes(CodingUnit& cu)
{
  PredictionUnit& pu = *cu.firstPU;

  const auto modeIdx = cu.eipMmFlag ? (pu.intraDir[ChannelType::LUMA] + m_numSigEip) : pu.intraDir[ChannelType::LUMA];

  if (cu.eipMerge)
  {
    PelBuf eipSaveBuf(m_eipMergePredBuf[modeIdx], pu.Y());
    cu.eipModel.eipDimdMode = m_eipMergeModel[modeIdx].eipDimdMode = deriveIpmForTransform(cu, eipSaveBuf
#if DERIVE_2ND_VIPM
        , m_eipMergeModel[modeIdx].eipDimdMode2nd
#endif
    );
#if DERIVE_2ND_VIPM
    cu.eipModel.eipDimdMode2nd = m_eipMergeModel[modeIdx].eipDimdMode2nd;
#endif
    CHECK(modeIdx >= NUM_EIP_MERGE_SIGNAL, "modeIdx >= NUM_EIP_MERGE_SIGNAL");
  }
  else
  {
    PelBuf eipSaveBuf(m_eipPredBuf[modeIdx], pu.Y());
    cu.eipModel.eipDimdMode = m_eipModel[modeIdx].eipDimdMode = deriveIpmForTransform(cu, eipSaveBuf
#if DERIVE_2ND_VIPM
        , m_eipModel[modeIdx].eipDimdMode2nd
#endif
    );
#if DERIVE_2ND_VIPM
    cu.eipModel.eipDimdMode2nd = m_eipModel[modeIdx].eipDimdMode2nd;
#endif
    CHECK(modeIdx >= NUM_DERIVED_EIP, "modeIdx >= NUM_DERIVED_EIP");
  }
}
#endif

#if SGPM
void IntraSearch::generateCandListSgpm(CodingUnit &cu, Partitioner &partitioner, PelBuf &piPred,
    const TempCtx &ctxStartIntraLuma,
    DistParam &distParamSad,
    DistParam &distParamHad
    )
{
  PredictionUnit&  pu  = *cu.firstPU;
  auto             cs  = cu.cs;
  m_savedRdModeListSGPM.clear();
  m_savedModeCostSGPM.clear();
  m_savedHadModeListSGPM.clear();
  m_savedHadListSGPM.clear();
#if INTRA_TMP
  cu.tmpFlag      = false;
#endif
  pu.multiRefIdx = 0;
  cu.mipFlag = false;
#if TIMD
  cu.timdFlag = false;
  cu.timdMrg = false;
#endif
#if DIMD
  cu.dimdFlag = false;
#endif
  const CompArea& area = pu.Y();
  CompArea tmpArea(COMPONENT_Y, area.chromaFormat, Position(0, 0), area.size());

  auto width = pu.lumaSize().width;
  auto height = pu.lumaSize().height;

  initIntraPatternChType(cu, pu.Y(), true
#if JVET_AB0157_INTRA_FUSION
      ,0 , false
#endif              
      );

  // frac bits calculate once because all are the same
  cu.sgpmIdx = 0;

  pu.intraDir[ChannelType::LUMA] = cu.sgpmList[0].mode0;
  pu.intraDir1[ChannelType::LUMA] = cu.sgpmList[0].mode1;

#if !RSGPM
  cu.sgpmFlag = true;
  // NB xFracModeBitsIntra will not affect the mode for chroma that may have already been pre-estimated.
  m_CABACEstimator->getCtx() = IntraLumaCtx(ctxStartIntraLuma);

  uint64_t fracModeBits = xFracModeBitsIntra(pu, 0, ChannelType::LUMA);
  cu.sgpmFlag = false;
#endif

  const double sqrtLambdaForFirstPass = m_pcRdCost->getMotionLambda( ) * FRAC_BITS_SCALE;

  for (int sgpmIdx = 0; sgpmIdx < SGPM_NUM; sgpmIdx++)
  {
    int sgpmMode0 = cu.sgpmList[sgpmIdx].mode0;
    int sgpmMode1 = cu.sgpmList[sgpmIdx].mode1;
#if JVET_AG0152_SGPM_ITMP_IBC
    Mv sgpmBV0 = cu.sgpmList[sgpmIdx].sgpmBv0;
    Mv sgpmBV1 = cu.sgpmList[sgpmIdx].sgpmBv1;
#endif
    PelBuf src0 = m_tempBuffer[0].getBuf(tmpArea);
    PelBuf src1 = m_tempBuffer[1].getBuf(tmpArea);

    // Get mode0 prediction
    const ModeInfo mi0(false, false, 0, sgpmMode0);
#if CACHE_INTRA_PREDICTIONS
    PredictionCacheEntry& cacheEntryMode0 = m_cachedPredictions[mi0];
#if PDP
    if (!(cacheEntryMode0.isValid() && !cacheEntryMode0.isPDPMode()))
#else
      if (!cacheEntryMode0.isValid())
#endif
      {
#endif
#if JVET_AG0152_SGPM_ITMP_IBC 
        if (sgpmMode0 >= SGPM_BV_START_IDX)
        {
#if JVET_AG0152_SGPM_ITMP_IBC
          pu.intraDir[ChannelType::LUMA] = PLANAR_IDX;
#endif
          // BV based mode
#if JVET_AH0200_INTRA_TMP_BV_REORDER
          predUsingBv(src0.buf, src0.stride, sgpmBV0, cu, false);
#else
          predUsingBv(src0.buf, src0.stride, timdBv, cu);
#endif
#if JVET_AL0188_SGPM_FLIPAWARE_BV
          int timdBvFlip = bvFlip[idxIn2];
          if (timdBvFlip)
          {
            src0.flipSignal(timdBvFlip == 1);
          }
#endif
        }
        else
        {
#endif
          // Perform the prediction
          pu.intraDir[ChannelType::LUMA] = sgpmMode0;
          initPredIntraParams(pu, pu.Y(), *cs->sps);
          predIntraAng(COMPONENT_Y, src0, pu
#if JVET_AK0118_BF_FOR_INTRA_PRED
              , true
#endif
#if JVET_AB0157_INTRA_FUSION
              , false
#endif
#if PDP
              , false
#endif
              );
#if JVET_AG0152_SGPM_ITMP_IBC
        }
#endif
#if CACHE_INTRA_PREDICTIONS
#if JVET_AG0152_SGPM_ITMP_IBC
        cacheEntryMode0.store(src0);
#endif
      }
      else
      {
        cacheEntryMode0.retrieve(src0);
      }
#endif
    // Get mode1 prediction
    const ModeInfo mi1(false, false, 0, sgpmMode1);
#if CACHE_INTRA_PREDICTIONS
    PredictionCacheEntry& cacheEntryMode1 = m_cachedPredictions[mi1];
#if PDP
    if (!(cacheEntryMode1.isValid() && !cacheEntryMode1.isPDPMode()))
#else
      if (!cacheEntryMode1.isValid())
#endif
      {
#endif
#if JVET_AG0152_SGPM_ITMP_IBC 
        if (sgpmMode1 >= SGPM_BV_START_IDX)
        {
#if JVET_AG0152_SGPM_ITMP_IBC
          pu.intraDir[ChannelType::LUMA] = PLANAR_IDX;
#endif
          // BV based mode
#if JVET_AH0200_INTRA_TMP_BV_REORDER
          predUsingBv(src1.buf, src1.stride, sgpmBV1, cu, false);
#else
          predUsingBv(src1.buf, src1.stride, sgpmBV1, cu);
#endif
#if JVET_AL0188_SGPM_FLIPAWARE_BV
          int timdBvFlip = bvFlip[idxIn2];
          if (timdBvFlip)
          {
            src1.flipSignal(timdBvFlip == 1);
          }
#endif
        }
        else
        {
#endif
          // Perform the prediction
          pu.intraDir[ChannelType::LUMA] = sgpmMode1;
          initPredIntraParams(pu, pu.Y(), *cs->sps);
          predIntraAng(COMPONENT_Y, src1, pu
#if JVET_AK0118_BF_FOR_INTRA_PRED
              , true
#endif
#if JVET_AB0157_INTRA_FUSION
              , false
#endif
#if PDP
              , false
#endif
              );
#if JVET_AG0152_SGPM_ITMP_IBC
        }
#endif
#if CACHE_INTRA_PREDICTIONS
#if JVET_AG0152_SGPM_ITMP_IBC
        cacheEntryMode1.store(src1);
#endif
      }
      else
      {
        cacheEntryMode1.retrieve(src1);
      }
#endif

#if JVET_AJ0107_GPM_SHAPE_ADAPT
    int splitDir = g_sgpmSplitDir[cu.sgpmList[sgpmIdx].splitDir];
#else
    int splitDir = cu.sgpmList[sgpmIdx].splitDir;
#endif

#if RSGPM
    cu.sgpmFlag = true;
    cu.sgpmIdx = sgpmIdx;

    // NB xFracModeBitsIntra will not affect the mode for chroma that may have already been pre-estimated.
    m_CABACEstimator->getCtx() = IntraLumaCtx(ctxStartIntraLuma);

    uint64_t fracModeBits = xFracModeBitsIntra(pu, 0, ChannelType::LUMA);
    cu.sgpmFlag = false;

    if (cu.sgpmList[sgpmIdx].isRegression)
    {
      PelUnitBuf pred = PelUnitBuf(pu.chromaFormat, piPred);
      PelUnitBuf pred0 = PelUnitBuf(pu.chromaFormat, src0);
      PelUnitBuf pred1 = PelUnitBuf(pu.chromaFormat, src1);
      m_blendBuf.resize(pu.lwidth() * pu.lheight());
      int16_t* blendBuf = m_blendBuf.data();
      WeightBuf bufWeight = WeightBuf(blendBuf, pu.lumaSize());
      const int geoBlendingLog2WeightBase = 5;
      m_if.m_weightAffineBlk(pu, bufWeight, geoBlendingLog2WeightBase, cu.sgpmList[sgpmIdx].blendModel);
      m_if.weightedBlendBlk(pu, pu.lumaSize().width, pu.lumaSize().height, COMPONENT_Y, pred, pred0, pred1, bufWeight, geoBlendingLog2WeightBase, false);
    }
    else
    {
#endif
      m_if.m_weightedSgpm(pu, width, height, COMPONENT_Y, splitDir, piPred, src0, src1);
#if RSGPM
    }
#endif

#if CACHE_INTRA_PREDICTIONS
    // Cache the prediction
    const ModeInfo mi(false, false, 0, SGPM_IDX + sgpmIdx);
    PredictionCacheEntry& cacheEntry = m_cachedPredictions[mi];
    CHECK(cacheEntry.isValid(), "wrong logic for sgpm prediction.");
    cacheEntry.store(piPred);
#if JVET_AK0118_BF_FOR_INTRA_PRED
    // Actually no bf for sgpm.
    cacheEntry.setBfFiltered();
#endif
#endif

    Distortion minSadHad = std::min(distParamSad.distFunc(distParamSad) * 2, distParamHad.distFunc(distParamHad));

    double cost = (double)minSadHad + (double)fracModeBits * sqrtLambdaForFirstPass;

#if !CACHE_INTRA_PREDICTIONS
    const ModeInfo mi(false, false, 0, SGPM_IDX + sgpmIdx);
#endif
    updateCandList(mi, cost, m_savedRdModeListSGPM, m_savedModeCostSGPM, SGPM_NUM);
    updateCandList(mi, double(minSadHad), m_savedHadModeListSGPM, m_savedHadListSGPM, SGPM_NUM);
  }

  cu.sgpmFlag = false;

}
#endif
#if EIP
bool IntraSearch::generateCandListEip(CodingUnit &cu, Partitioner &partitioner, PelBuf &piPred,
    const TempCtx &ctxStartIntraLuma,
    DistParam &distParamSad,
    DistParam &distParamHad,
    const int numRdEIP
    )
{
  bool isEipModeTested = false;
  PredictionUnit&  pu  = *cu.firstPU;
  m_uiSavedRdModeListEip.clear();
  m_uiSavedHadModeListEip.clear();
  m_dSavedModeCostEip.clear();
  m_dSavedHadListEip.clear();
  m_encBestEipCost = MAX_DOUBLE;
  cu.eipMmFlag = false;
  m_numSigEip = 0;
#if INTRA_TMP
  cu.tmpFlag = false;
#endif
  cu.mipFlag = false;
  cu.sgpmFlag = false;
  pu.multiRefIdx = 0;

  cu.eipFlag = true;
  cu.eipMerge = false;
  initEipParams(pu, COMPONENT_Y);
  static_vector<EipModelCandidate,NUM_DERIVED_EIP> eipModelCandList;
  static_vector<EipModelCandidate, MAX_MERGE_EIP> eipMergeCandList;
  getCurEipCands(pu, eipModelCandList);
  getNeiEipCands(pu, eipMergeCandList);
  reorderEipCands(pu, eipMergeCandList);

  const double sqrtLambdaForFirstPass = m_pcRdCost->getMotionLambda( ) * FRAC_BITS_SCALE;

  for(int mergeFlag = 0; mergeFlag < 2; mergeFlag++)
  {
    cu.eipMerge = bool(mergeFlag);
    for(int i = 0; i < (cu.eipMerge ? eipMergeCandList.size() : eipModelCandList.size()); i++)
    {
      pu.intraDir[ChannelType::LUMA] = i;
      cu.eipMmFlag = (!cu.eipMerge) && (i >= m_numSigEip);
      if (cu.eipMmFlag)
      {
        pu.intraDir[ChannelType::LUMA] -= m_numSigEip;
      }
      cu.eipModel = cu.eipMerge ? eipMergeCandList[i] : eipModelCandList[i];
      if(cu.eipMerge)
      {
        m_eipMergeModel[i] = cu.eipModel;
        m_eipMergeModel[i].eipDimdMode = -1;
#if DERIVE_2ND_VIPM
        m_eipMergeModel[i].eipDimdMode2nd = -1;
#endif
      }
      else
      {
        m_eipModel[i] = cu.eipModel;
      }
      eipPred(pu, piPred);
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
      Distortion sadCost = distParamSad.distFunc(distParamSad);
      Distortion minSadHad = std::min(sadCost * 2, distParamHad.distFunc(distParamHad));
#else
      Distortion minSadHad = std::min(distParamSad.distFunc(distParamSad) * 2, distParamHad.distFunc(distParamHad));
#endif
      m_CABACEstimator->getCtx() = IntraLumaCtx(ctxStartIntraLuma);
      uint64_t fracModeBits = xFracModeBitsIntra(pu, pu.intraDir[ChannelType::LUMA], ChannelType::LUMA);
      double cost = double(minSadHad) + double(fracModeBits) * sqrtLambdaForFirstPass;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
      m_bestIntraSADCost = std::min(m_bestIntraSADCost, cost - (double)minSadHad + (double)sadCost);
#endif

      ModeInfo modeInfo(false, cu.eipMerge, 0, EIP_IDX + i);
      PelBuf eipSaveBuf(cu.eipMerge ? m_eipMergePredBuf[i]: m_eipPredBuf[i], pu.Y());
      eipSaveBuf.copyFrom(piPred);
      if (!cu.eipModel.bMm && cost < m_encBestEipCost)
      {
        m_encBestEipCost = cost;
      }
      updateCandList(modeInfo, cost, m_uiSavedRdModeListEip, m_dSavedModeCostEip, numRdEIP);
      updateCandList(modeInfo, double(minSadHad * 0.8), m_uiSavedHadModeListEip, m_dSavedHadListEip, numRdEIP);
    }
  }
  if (m_dSavedModeCostEip.size() > 0)
  {
    isEipModeTested = true;
  }
  cu.eipFlag = false;
  cu.eipMerge = false;
  cu.eipMmFlag = false;
  return isEipModeTested;
}
#endif
void IntraSearch::updateIntraCandListWithMip(CodingUnit &cu, Partitioner &partitioner, PelBuf &piPred,
    static_vector<ModeInfo, FAST_UDI_MAX_RDMODE_NUM> &rdModeList,
    static_vector<double, FAST_UDI_MAX_RDMODE_NUM>   &candCostList,
    static_vector<ModeInfo, FAST_UDI_MAX_RDMODE_NUM> &hadModeList,
    static_vector<double, FAST_UDI_MAX_RDMODE_NUM>   &candHadList,
    const TempCtx &ctxStartIntraLuma,
    int   numModesForFullRD,
    const int numHadCand,
    double &tmpBestSatdCost,
    DistParam &distParamSad,
    DistParam &distParamHad,
    double    *mipHadCost
    )
{
  PredictionUnit&  pu  = *cu.firstPU;
  auto             cs  = cu.cs;

#if GDR_ENABLED
  const bool isEncodeGdrClean = cs->sps->getGDREnabledFlag() && cs->pcv->isEncoder && cs->picture->gdrParam.inGdrInterval
                                && cs->isClean(pu.Y().topRight(), ChannelType::LUMA);
#endif

  cu.mipFlag     = true;
  pu.multiRefIdx = 0;
#if INTRA_TMP
  cu.tmpFlag = 0;
#endif
#if TMRL
  cu.tmrlFlag    = false;
#endif

  const double sqrtLambdaForFirstPass = m_pcRdCost->getMotionLambda( ) * FRAC_BITS_SCALE;

  initIntraPatternChType(cu, pu.Y(), false
#if SGPM
      , 0
#endif
#if JVET_AB0157_INTRA_FUSION
      , false
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
      , false, true
#endif
      );
  initIntraMip(pu, pu.Y());
  const int transpOff    = MatrixIntraPrediction::getNumModesMip(pu.Y());
  const int numModesFull = (transpOff << 1);
  for (uint32_t modeFull = 0; modeFull < numModesFull; modeFull++)
  {
    const bool     isTransposed = (modeFull >= transpOff ? true : false);
    const uint32_t mode         = (isTransposed ? modeFull - transpOff : modeFull);
    const ModeInfo mi(true, isTransposed, 0, mode);

#if GDR_ENABLED
    if (isEncodeGdrClean && !isValidIntraPredLuma(pu, mode))
    {
      continue;
    }
#endif

#if CACHE_INTRA_PREDICTIONS
    PredictionCacheEntry& cacheEntry = m_cachedPredictions[mi];
    if (!cacheEntry.isValid())
    {
#endif
      // Perform the prediction
      pu.mipTransposedFlag           = isTransposed;
      pu.intraDir[ChannelType::LUMA] = mode;
      predIntraMip(COMPONENT_Y, piPred, pu);

#if CACHE_INTRA_PREDICTIONS
      // Cache the prediction
      cacheEntry.store(piPred);
#if JVET_AK0118_BF_FOR_INTRA_PRED
      cacheEntry.setBfFiltered();
#endif
    }
    else
    {
      cacheEntry.retrieve(piPred);
    }
#endif

    // Use the min between SAD and HAD as the cost criterion
    // SAD is scaled by 2 to align with the scaling of HAD
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    Distortion sadCost = distParamSad.distFunc(distParamSad);
    Distortion minSadHad = std::min(sadCost * 2, distParamHad.distFunc(distParamHad));
#else
    Distortion minSadHad =
      std::min(distParamSad.distFunc(distParamSad) * 2, distParamHad.distFunc(distParamHad));
#endif

    m_CABACEstimator->getCtx() = IntraLumaCtx(ctxStartIntraLuma);

    uint64_t fracModeBits = xFracModeBitsIntra(pu, mode, ChannelType::LUMA);

    double cost            = double(minSadHad) + double(fracModeBits) * sqrtLambdaForFirstPass;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    m_bestIntraSADCost = std::min(m_bestIntraSADCost, cost - double(minSadHad) + (double)sadCost);
#endif
    mipHadCost[modeFull]   = cost;
    DTRACE(g_trace_ctx, D_INTRA_COST, "IntraMIP: %u, %llu, %f (%d)\n", minSadHad, fracModeBits, cost,
        modeFull);

#if MIP_ENC_OPT
    updateCandList(mi, cost, rdModeList, candCostList, numModesForFullRD);
#else
    updateCandList(mi, cost, rdModeList, candCostList, numModesForFullRD + 1);
#endif
    updateCandList(mi, 0.8 * double(minSadHad), hadModeList, candHadList, numHadCand);
  }

}
#if INTRA_TMP
bool IntraSearch::updateIntraCandListWithITmp(CodingUnit &cu, Partitioner &partitioner, PelBuf &piPred,
    static_vector<ModeInfo, FAST_UDI_MAX_RDMODE_NUM> &rdModeList,
    static_vector<double, FAST_UDI_MAX_RDMODE_NUM>   &candCostList,
    static_vector<ModeInfo, FAST_UDI_MAX_RDMODE_NUM> &hadModeList,
    static_vector<double, FAST_UDI_MAX_RDMODE_NUM>   &candHadList,
    const TempCtx &ctxStartIntraTmp,
    const TempCtx &ctxStartIntraLuma,
    int   numModesForFullRD,
    const int numHadCand,
    double &tmpBestSatdCost,
    DistParam &distParamSad,
    DistParam &distParamHad
#if JVET_AG0136_INTRA_TMP_LIC
    , InterPrediction* pcInterPred 
#endif
    )
{
  bool isTmpModeTestd = false;
  // derive TPM candidate using hadamard
  PredictionUnit& pu = *cu.firstPU;
  const SPS       &sps = *cu.cs->sps;
  //if (testTmp)
  cu.tmpFlag = true;
  cu.mipFlag = false;
  pu.multiRefIdx = 0;

#if JVET_AD0086_ENHANCED_INTRA_TMP
  static_vector<ModeInfo, FAST_UDI_MAX_RDMODE_NUM> uiRdModeListTmp;
  static_vector<double, FAST_UDI_MAX_RDMODE_NUM> CandCostListTmp;
#else
  int foundCandiNum = 0;
  bool bsuccessfull = 0;
#endif

  const double sqrtLambdaForFirstPass = m_pcRdCost->getMotionLambda( ) * FRAC_BITS_SCALE;

#if JVET_AH0200_INTRA_TMP_BV_REORDER
  int adjustedTMPNonLicBvNum = TMP_REFINE_NONLIC_BV_NUM;
  int adjustedTmpLicBvNum = TMP_REFINE_LIC_BV_NUM;

  if (m_pcEncCfg->getIntraPeriod() != 1)
  {
    adjustedTMPNonLicBvNum = 10;
    adjustedTmpLicBvNum = 4;
  }

  static_vector<ModeInfo, FAST_UDI_MAX_RDMODE_NUM> uiRdModeListFracTmp;
  static_vector<double, FAST_UDI_MAX_RDMODE_NUM> candCostListFracTmp;
  Distortion backupMinSadHad[MTMP_NUM];
  Distortion backupSadCost[MTMP_NUM];
  Distortion backupLicMinSadHad[MTMP_NUM][4];
  Distortion backupLicSadCost[MTMP_NUM][4];
  static_vector<ModeInfo, FAST_UDI_MAX_RDMODE_NUM> uiRdModeListLicFracTmp;
  static_vector<double, FAST_UDI_MAX_RDMODE_NUM> candCostListLicFracTmp;
  static_vector<ModeInfo, FAST_UDI_MAX_RDMODE_NUM> uiRdModeListTmpLic;
  static_vector<double, FAST_UDI_MAX_RDMODE_NUM> candCostListTmpLic;
#endif
  CodingUnit cuCopy = cu;

  CodedCUInfo &relatedCU = ((EncModeCtrlMTnoRQT *)m_modeCtrl)->getBlkInfo(partitioner.currArea());

  RefTemplateType templateType = getRefTemplateType(cuCopy, cuCopy.blocks[COMPONENT_Y]);
  if (templateType != RefTemplateType::NO_TEMPLATE)
  {
#if JVET_AD0086_ENHANCED_INTRA_TMP
    cu.tmpIsSubPel = 0;
#if JVET_AG0136_INTRA_TMP_LIC
    cu.tmpSubPelIdx = -1;
#else
    cu.tmpSubPelIdx = 0;
#endif
#if JVET_AH0200_INTRA_TMP_BV_REORDER
    cu.tmpFracIdx = 0;
    int numModesForFracIntraTmp = numModesForFullRD + adjustedTMPNonLicBvNum;
    if (relatedCU.skipFracTmp)
    {
      numModesForFracIntraTmp = numModesForFullRD;
    }
    if (m_tmpNumCand > 0)
    {
      for (int idxInList = 0; idxInList < rdModeList.size(); idxInList++)
      {
        if (cu.lwidth() * cu.lheight() > TMP_SKIP_REFINE_THRESHOLD)
        {
          break;
        }
        updateCandList(rdModeList[idxInList], candCostList[idxInList], uiRdModeListFracTmp, candCostListFracTmp, numModesForFracIntraTmp);
      }
    }

    int numModesForLicFracIntraTmp = numModesForFullRD + adjustedTmpLicBvNum;
    if (relatedCU.skipFracTmp)
    {
      numModesForLicFracIntraTmp = numModesForFullRD;
    }
    if (m_tmpNumCandUseMR > 0)
    {
      for (int idxInList = 0; idxInList < rdModeList.size(); idxInList++)
      {
        if (cu.lwidth() * cu.lheight() > TMP_SKIP_REFINE_THRESHOLD)
        {
          break;
        }
        updateCandList(rdModeList[idxInList], candCostList[idxInList], uiRdModeListLicFracTmp, candCostListLicFracTmp, numModesForLicFracIntraTmp);
      }
    }
#endif
    for(int tmpFusionFlag = 0; tmpFusionFlag <= 1; tmpFusionFlag++)
    {
      cu.tmpFusionFlag = tmpFusionFlag ? true: false;

      for (int tmpFlmFlag = 0; tmpFlmFlag <= 1; tmpFlmFlag++)
      {
#if REMOVE_INTRATMP_FLM
        if (tmpFlmFlag == 1)
        {
          continue;
        }
#endif
        cu.tmpFlmFlag = tmpFlmFlag ? true: false;
        if(tmpFlmFlag && tmpFusionFlag)
        {
          continue;
        }

#if JVET_AG0136_INTRA_TMP_LIC
        for (int tmpLicFlag = 0; tmpLicFlag <= 1; tmpLicFlag++)
        {
          cu.ibcLicFlag = tmpLicFlag ? true : false;
          cu.tmpLicFlag = tmpLicFlag ? true : false;
          if (tmpLicFlag && tmpFlmFlag)
          {
            continue;
          }
          const int ibcLicLoopNum = (sps.getItmpLicExtension() && cu.tmpLicFlag && !cu.tmpFusionFlag) ? 4 : 1;
          for (int licIdc = 0; licIdc < ibcLicLoopNum; licIdc++)
          {
            CHECK(licIdc>0,"licIdc>0 detected")
            int idxNum = cu.tmpFusionFlag ? TMP_GROUP_IDX << 1 : (cu.tmpLicFlag ? m_tmpNumCandUseMR : m_tmpNumCand);
#else
            int idxNum = cu.tmpFusionFlag ? TMP_GROUP_IDX << 1 : m_tmpNumCand;
#endif                    
            for (int tmpIdx = 0; tmpIdx < idxNum; tmpIdx++)
            {
#if JVET_AG0136_INTRA_TMP_LIC
              if (cu.tmpFusionFlag && !(cu.tmpLicFlag ? m_tmpFusionInfoUseMR : m_tmpFusionInfo)[tmpIdx].bValid)
#else
              if(cu.tmpFusionFlag && !m_tmpFusionInfo[tmpIdx].bValid)
#endif
              {
                continue;
              }

              cu.tmpIdx    = tmpIdx;

              int placeHolder;
              generateTMPrediction(piPred.buf, piPred.stride, placeHolder, pu
#if JVET_AG0136_INTRA_TMP_LIC
                  , cu.tmpLicFlag
#endif
                  , false);
#if JVET_AG0136_INTRA_TMP_LIC
              if (cu.tmpLicFlag)
              {
                if (!cu.tmpFusionFlag)
                {
                    const auto& arrayLicParams = getMemLicParams(0, cu.tmpIdx);
                    piPred.linearTransform(arrayLicParams[1], arrayLicParams[0], arrayLicParams[2], true, cu.cs->slice->clpRng(COMPONENT_Y));
                }
              }
#endif
              xGenerateTmpFlmPred(piPred, pu.lwidth(), pu.lheight(), templateType, pu.cu, false);
              xTMPFusionApplyModel(piPred, pu.lwidth(), pu.lheight(), templateType, pu.cu
#if JVET_AG0136_INTRA_TMP_LIC
                  , cu.tmpLicFlag
#endif
                  , false);              
#else
              bsuccessfull = generateTMPrediction(piPred.buf, piPred.stride, pu.Y(), foundCandiNum, pu.cu);
            }
            else
            {
              foundCandiNum = 1;
#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST 
              bsuccessfull = generateTmDcPrediction(piPred.buf, piPred.stride, pu.lwidth(), pu.lheight(), 1 << (sps.getBitDepth(ChannelType::LUMA) - 1), pu.cu);
#else
              bsuccessfull = generateTmDcPrediction(piPred.buf, piPred.stride, pu.lwidth(), pu.lheight(), 1 << (sps.getBitDepth(ChannelType::LUMA) - 1));
#endif 
            }
            if (bsuccessfull && foundCandiNum >= 1)
            {
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
              Distortion sadCost = distParamSad.distFunc(distParamSad);
              Distortion minSadHad = std::min(sadCost * 2, distParamHad.distFunc(distParamHad));
#else
              Distortion minSadHad =
                std::min(distParamSad.distFunc(distParamSad) * 2, distParamHad.distFunc(distParamHad));
#endif
              m_CABACEstimator->getCtx() = IntraTmpCtx(ctxStartIntraTmp);

              uint64_t fracModeBits = xFracModeBitsIntra(pu, 0, ChannelType::LUMA);

              double cost = double(minSadHad) + double(fracModeBits) * sqrtLambdaForFirstPass;
#if SKIP_IBC_BY_INTRATMP
              if (cost < m_bestIntratmpSATDCost)
              {
                m_bestIntratmpSATDCost = cost;
              }
#endif
#if JVET_AH0200_INTRA_TMP_BV_REORDER
              isTmpModeTestd = true;
              if (!tmpFusionFlag && !tmpFlmFlag)
              {
                if (tmpBestSatdCost > cost)
                {
                  tmpBestSatdCost = cost;
                }
              }
#endif

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
#if JVET_AH0200_INTRA_TMP_BV_REORDER
              if (tmpFlmFlag || tmpFusionFlag
                  || (cu.lwidth() * cu.lheight() > TMP_SKIP_REFINE_THRESHOLD))
              {
#endif
                m_bestIntraSADCost = std::min(m_bestIntraSADCost, cost - double(minSadHad) + (double)sadCost);
#if JVET_AH0200_INTRA_TMP_BV_REORDER
              }
#endif
#endif
              DTRACE(g_trace_ctx, D_INTRA_COST, "IntraTPM: %u, %llu, %f (%d)\n", minSadHad, fracModeBits, cost, 0);
#if JVET_AD0086_ENHANCED_INTRA_TMP
#if JVET_AG0136_INTRA_TMP_LIC
#if JVET_AH0200_INTRA_TMP_BV_REORDER
              if (tmpFlmFlag || tmpFusionFlag || (cu.lwidth() * cu.lheight() > TMP_SKIP_REFINE_THRESHOLD))
              {
                updateCandList(ModeInfo(0, 0, 0, 0, 1, cu.tmpIdx, cu.tmpFusionFlag, cu.tmpFlmFlag, cu.tmpLicFlag
                      , cu.tmpIsSubPel, cu.tmpSubPelIdx, cu.tmpFracIdx), cost, rdModeList, candCostList, numModesForFullRD);
                updateCandList(ModeInfo(0, 0, 0, 0, 1, cu.tmpIdx, cu.tmpFusionFlag, cu.tmpFlmFlag, cu.tmpLicFlag
                      , cu.tmpIsSubPel, cu.tmpSubPelIdx, cu.tmpFracIdx), 0.8 * double(minSadHad), hadModeList, candHadList, numHadCand);
              }
              else if (cu.tmpLicFlag)
              {
                backupLicMinSadHad[cu.tmpIdx][0] = minSadHad;
                backupLicSadCost[cu.tmpIdx][0] = sadCost;
                updateCandList(ModeInfo(0, 0, 0, 0, 1, cu.tmpIdx, cu.tmpFusionFlag, cu.tmpFlmFlag, cu.tmpLicFlag
                      , cu.tmpIsSubPel, cu.tmpSubPelIdx, cu.tmpFracIdx), cost, uiRdModeListLicFracTmp, candCostListLicFracTmp, numModesForLicFracIntraTmp);
              }
              else
              {
                backupMinSadHad[cu.tmpIdx] = minSadHad;
                backupSadCost[cu.tmpIdx] = sadCost;
                updateCandList(ModeInfo(0, 0, 0, 0, 1, cu.tmpIdx, cu.tmpFusionFlag, cu.tmpFlmFlag, cu.tmpLicFlag
                      , cu.tmpIsSubPel, cu.tmpSubPelIdx, cu.tmpFracIdx), cost, uiRdModeListFracTmp, candCostListFracTmp, numModesForFracIntraTmp);
              }
#else
              updateCandList(ModeInfo(0, 0, 0, 0, 1, cu.tmpIdx, cu.tmpFusionFlag, cu.tmpFlmFlag, cu.tmpLicFlag
                    , cu.tmpIsSubPel, cu.tmpSubPelIdx), cost, rdModeList, candCostList, numModesForFullRD);
              updateCandList(ModeInfo(0, 0, 0, 0, 1, cu.tmpIdx, cu.tmpFusionFlag, cu.tmpFlmFlag, cu.tmpLicFlag


                    , cu.tmpIsSubPel, cu.tmpSubPelIdx), 0.8 * double(minSadHad), hadModeList, candHadList, numHadCand);
#endif
#else
              updateCandList(ModeInfo(0, 0, 0, 0, 1, cu.tmpIdx, cu.tmpFusionFlag, cu.tmpFlmFlag, cu.tmpIsSubPel, cu.tmpSubPelIdx), cost, rdModeList, candCostList, numModesForFullRD);
              updateCandList(ModeInfo(0, 0, 0, 0, 1, cu.tmpIdx, cu.tmpFusionFlag, cu.tmpFlmFlag, cu.tmpIsSubPel, cu.tmpSubPelIdx), 0.8 * double(minSadHad), hadModeList, candHadList, numHadCand);
#endif
            }
#else
            updateCandList(ModeInfo(0, 0, 0, 0, 1), cost, rdModeList, candCostList, numModesForFullRD);
            updateCandList(ModeInfo(0, 0, 0, 0, 1), 0.8 * double(minSadHad), hadModeList, candHadList, numHadCand);
#endif
#if JVET_AD0086_ENHANCED_INTRA_TMP
            //record the best full-pel candidates
#if JVET_AH0200_INTRA_TMP_BV_REORDER
            if (!tmpFlmFlag && !tmpFusionFlag && tmpLicFlag)
            {
              for (int idxInList = 0; idxInList < uiRdModeListLicFracTmp.size(); idxInList++)
              {
                if (cu.lwidth() * cu.lheight() > TMP_SKIP_REFINE_THRESHOLD)
                {
                  break;
                }
                if (uiRdModeListLicFracTmp[idxInList].tmpFlag)
                {
                  updateCandList(uiRdModeListLicFracTmp[idxInList], candCostListLicFracTmp[idxInList], uiRdModeListTmpLic, candCostListTmpLic, numModesForLicFracIntraTmp);
                }
                if (idxInList >= numModesForFullRD && uiRdModeListTmpLic.size() >= adjustedTmpLicBvNum)
                {
                  break;
                }
                if (idxInList >= (numModesForFullRD - 1) && relatedCU.skipFracTmp)
                {
                  break;
                }
              }
            }
#endif

#if JVET_AG0136_INTRA_TMP_LIC
            if (!tmpFlmFlag && !tmpFusionFlag && !tmpLicFlag)
#else
              if(!tmpFlmFlag&&!tmpFusionFlag)
#endif
              {
#if JVET_AH0200_INTRA_TMP_BV_REORDER			  
                for (int idxInList = 0; idxInList < uiRdModeListFracTmp.size(); idxInList++)
                {
                  if (cu.lwidth() * cu.lheight() > TMP_SKIP_REFINE_THRESHOLD)
                  {
                    break;
                  }
                  if (uiRdModeListFracTmp[idxInList].tmpFlag)
                  {
                    updateCandList(uiRdModeListFracTmp[idxInList], candCostListFracTmp[idxInList], uiRdModeListTmp, CandCostListTmp, numModesForFracIntraTmp);
                  }
                  if (idxInList >= numModesForFullRD && uiRdModeListTmp.size() >= adjustedTMPNonLicBvNum)
                  {
                    break;
                  }
                  if (idxInList >= (numModesForFullRD - 1) && relatedCU.skipFracTmp)
                  {
                    break;
                  }
                }
#else
                for(int idxInList=0; idxInList < rdModeList.size(); idxInList++)
                {
                  if(rdModeList[idxInList].tmpFlag){
                    updateCandList(rdModeList[idxInList], candCostList[idxInList], uiRdModeListTmp, CandCostListTmp, numModesForFullRD);
                  }
                }
#endif
              }
#if JVET_AG0136_INTRA_TMP_LIC
          }
        }
#endif                  
      }
    }
    //fractional BV
    cu.tmpFusionFlag = false;
    cu.tmpFlmFlag = false;
#if JVET_AG0136_INTRA_TMP_LIC
    cu.tmpLicFlag = false;
#endif
#if !JVET_AH0200_INTRA_TMP_BV_REORDER
    for(int idxInList=0; idxInList < uiRdModeListTmp.size(); idxInList++)
    {
      cu.tmpIdx = uiRdModeListTmp[idxInList].tmpIdx;
      xPadForInterpolation(&cu);
      for(int tmpIsSubPel = 1; tmpIsSubPel < 4; tmpIsSubPel++)
      {
        for (int idx = 0; idx < TMP_MAX_SUBPEL_DIR; idx++)
        {
          cu.tmpIsSubPel = tmpIsSubPel;
          cu.tmpSubPelIdx = idx;
          int placeHolder;
          generateTMPrediction(piPred.buf, piPred.stride, placeHolder, pu
#if JVET_AG0136_INTRA_TMP_LIC
              , cu.tmpLicFlag
#endif
              , false);

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
          Distortion sadCost = distParamSad.distFunc(distParamSad);
          Distortion minSadHad = std::min(sadCost * 2, distParamHad.distFunc(distParamHad));
#else
          Distortion minSadHad =
            std::min(distParamSad.distFunc(distParamSad) * 2, distParamHad.distFunc(distParamHad));
#endif
          m_CABACEstimator->getCtx() = IntraTmpCtx(ctxStartIntraTmp);

          uint64_t fracModeBits = xFracModeBitsIntra(pu, 0, ChannelType::LUMA);

          double cost = double(minSadHad) + double(fracModeBits) * sqrtLambdaForFirstPass;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
          m_bestIntraSADCost = std::min(m_bestIntraSADCost, cost - double(minSadHad) + (double)sadCost);
#endif
          DTRACE(g_trace_ctx, D_INTRA_COST, "IntraTPM: %u, %llu, %f (%d)\n", minSadHad, fracModeBits, cost, 0);
#if JVET_AG0136_INTRA_TMP_LIC
          updateCandList(ModeInfo(0, 0, 0, 0, 1, cu.tmpIdx, cu.tmpFusionFlag, cu.tmpFlmFlag, cu.tmpLicFlag                        
                , cu.tmpIsSubPel, cu.tmpSubPelIdx), cost, rdModeList, candCostList, numModesForFullRD);
          updateCandList(ModeInfo(0, 0, 0, 0, 1, cu.tmpIdx, cu.tmpFusionFlag, cu.tmpFlmFlag, cu.tmpLicFlag
                , cu.tmpIsSubPel, cu.tmpSubPelIdx), 0.8 * double(minSadHad), hadModeList, candHadList, numHadCand);
#else
          updateCandList(ModeInfo(0, 0, 0, 0, 1, cu.tmpIdx, cu.tmpFusionFlag, cu.tmpFlmFlag, cu.tmpIsSubPel, cu.tmpSubPelIdx), cost, rdModeList, candCostList, numModesForFullRD);
          updateCandList(ModeInfo(0, 0, 0, 0, 1, cu.tmpIdx, cu.tmpFusionFlag, cu.tmpFlmFlag, cu.tmpIsSubPel, cu.tmpSubPelIdx), 0.8 * double(minSadHad), hadModeList, candHadList, numHadCand);
#endif
        }
      }
    }
#endif

#if JVET_AH0200_INTRA_TMP_BV_REORDER
    for (int idxInList = 0; idxInList < uiRdModeListTmp.size(); idxInList++)
    {
      cu.tmpIdx = uiRdModeListTmp[idxInList].tmpIdx;
      cu.tmpLicFlag = uiRdModeListTmp[idxInList].tmpLicFlag;
      CHECK(cu.tmpLicFlag, "cu.tmpLicFlag == 1");
      cu.ibcLicFlag = cu.tmpLicFlag;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      searchFracCandidate(&cu, getTargetPatch(), templateType);
#else
      searchFracCandidate(&cu, getTargetPatch(floorLog2(std::max(cu.lwidth(), cu.lheight())) - 2), templateType);
#endif
      for (int spIdx = 0; spIdx < std::min(2, (int)m_mtmpFracCandList[cu.tmpIdx].size()); spIdx++)
      {
        cu.tmpIsSubPel = m_mtmpFracCandList[cu.tmpIdx][spIdx].m_subpel;
        cu.tmpSubPelIdx = m_mtmpFracCandList[cu.tmpIdx][spIdx].m_fracDir;
        CHECK(cu.tmpIsSubPel < 0 || cu.tmpIsSubPel > 2, "cu.tmpIsSubPel < 1 || cu.tmpIsSubPel > 2");
        cu.tmpFracIdx = spIdx;

        Distortion sadCost;
        Distortion minSadHad;
        uint64_t fracModeBits = 0;
        double cost;
        if (cu.tmpIsSubPel)
        {
          int placeHolder;
          generateTMPrediction(piPred.buf, piPred.stride, placeHolder, pu, cu.tmpLicFlag, false);
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS&&JVET_AE0169_BIPREDICTIVE_IBC
          sadCost = distParamSad.distFunc(distParamSad);
          minSadHad = std::min(sadCost * 2, distParamHad.distFunc(distParamHad));
#else
          minSadHad =
            std::min(distParamSad.distFunc(distParamSad) * 2, distParamHad.distFunc(distParamHad));
#endif
        }
        else
        {
          sadCost = backupSadCost[cu.tmpIdx];
          minSadHad = backupMinSadHad[cu.tmpIdx];
        }
        if (!cu.tmpIsSubPel && !cu.tmpFracIdx)
        {
          cost = CandCostListTmp[idxInList];
        }
        else
        {
          m_CABACEstimator->getCtx() = IntraLumaCtx(ctxStartIntraLuma);

          fracModeBits = xFracModeBitsIntra(pu, 0, ChannelType::LUMA);
          cost = double(minSadHad) + double(fracModeBits) * sqrtLambdaForFirstPass;
        }

#if SKIP_IBC_BY_INTRATMP
        if (cost < m_bestIntratmpSATDCost)
        {
          m_bestIntratmpSATDCost = cost;
        }
#endif

        if (tmpBestSatdCost > cost)
        {
          tmpBestSatdCost = cost;
        }

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS&&JVET_AE0169_BIPREDICTIVE_IBC
        m_bestIntraSADCost = std::min(m_bestIntraSADCost, cost - double(minSadHad) + (double)sadCost);
#endif
        DTRACE(g_trace_ctx, D_INTRA_COST, "IntraTPM: %u, %llu, %f (%d)\n", minSadHad, fracModeBits, cost, 0);
#if JVET_AG0136_INTRA_TMP_LIC
        updateCandList(ModeInfo(0, 0, 0, 0, 1, cu.tmpIdx, cu.tmpFusionFlag, cu.tmpFlmFlag, cu.tmpLicFlag
              , cu.tmpIsSubPel, cu.tmpSubPelIdx, cu.tmpFracIdx), cost, rdModeList, candCostList, numModesForFullRD);
        updateCandList(ModeInfo(0, 0, 0, 0, 1, cu.tmpIdx, cu.tmpFusionFlag, cu.tmpFlmFlag, cu.tmpLicFlag
              , cu.tmpIsSubPel, cu.tmpSubPelIdx, cu.tmpFracIdx), 0.8 * double(minSadHad), hadModeList, candHadList, numHadCand);
#else
        updateCandList(ModeInfo(0, 0, 0, NOT_INTRA_SUBPARTITIONS, 0, 1, cu.tmpIdx, cu.tmpFusionFlag, cu.tmpFlmFlag, cu.tmpIsSubPel, cu.tmpSubPelIdx, cu.tmpFracIdx), cost, uiRdModeList, candCostList, numModesForFullRD);
        updateCandList(ModeInfo(0, 0, 0, NOT_INTRA_SUBPARTITIONS, 0, 1, cu.tmpIdx, cu.tmpFusionFlag, cu.tmpFlmFlag, cu.tmpIsSubPel, cu.tmpSubPelIdx, cu.tmpFracIdx), 0.8 * double(minSadHad), uiHadModeList, candHadList, numHadCand);
#endif
      }
    }

    for (int idxInList = 0; idxInList < uiRdModeListTmpLic.size(); idxInList++)
    {
      cu.tmpIdx = uiRdModeListTmpLic[idxInList].tmpIdx;
      cu.tmpLicFlag = uiRdModeListTmpLic[idxInList].tmpLicFlag;
      CHECK(!cu.tmpLicFlag, "cu.tmpLicFlag != 0");
      cu.ibcLicFlag = cu.tmpLicFlag;
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
      searchFracCandidate(&cu, getTargetPatch(), templateType);
#else
      searchFracCandidate(&cu, getTargetPatch(floorLog2(std::max(cu.lwidth(), cu.lheight())) - 2), templateType);
#endif
      for (int spIdx = 0; spIdx < std::min(2, (int)m_mtmpFracCandList[cu.tmpIdx].size()); spIdx++)
      {
        cu.tmpIsSubPel = m_mtmpFracCandList[cu.tmpIdx][spIdx].m_subpel;
        cu.tmpSubPelIdx = m_mtmpFracCandList[cu.tmpIdx][spIdx].m_fracDir;
        CHECK(cu.tmpIsSubPel < 0 || cu.tmpIsSubPel > 2, "cu.tmpIsSubPel < 1 || cu.tmpIsSubPel > 2");
        cu.tmpFracIdx = spIdx;

        Distortion sadCost;
        Distortion minSadHad;
        uint64_t fracModeBits = 0;
        double cost;
        if (cu.tmpIsSubPel)
        {
          int placeHolder;
          generateTMPrediction(piPred.buf, piPred.stride, placeHolder, pu, cu.tmpLicFlag, false);

          if (cu.tmpLicFlag)
          {
            PelBuf bufDumb;
            pcInterPred->LicItmp(pu, bufDumb, false);
            const auto& arrayLicParams = pcInterPred->getArrayLicParams();
            piPred.linearTransform(arrayLicParams[1], arrayLicParams[0], arrayLicParams[2], true, cu.cs->slice->clpRng(COMPONENT_Y));
          }

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS&&JVET_AE0169_BIPREDICTIVE_IBC
          sadCost = distParamSad.distFunc(distParamSad);
          minSadHad = std::min(sadCost * 2, distParamHad.distFunc(distParamHad));
#else
          minSadHad =
            std::min(distParamSad.distFunc(distParamSad) * 2, distParamHad.distFunc(distParamHad));
#endif
        }
        else
        {
          sadCost = backupLicSadCost[cu.tmpIdx][0];
          minSadHad = backupLicMinSadHad[cu.tmpIdx][0];
        }
        if (!cu.tmpIsSubPel && !cu.tmpFracIdx)
        {
          cost = candCostListTmpLic[idxInList];
        }
        else
        {
          m_CABACEstimator->getCtx() = IntraLumaCtx(ctxStartIntraLuma);

          fracModeBits = xFracModeBitsIntra(pu, 0, ChannelType::LUMA);
          cost = double(minSadHad) + double(fracModeBits) * sqrtLambdaForFirstPass;
        }
        if (tmpBestSatdCost > cost)
        {
          tmpBestSatdCost = cost;
        }
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS&&JVET_AE0169_BIPREDICTIVE_IBC
        m_bestIntraSADCost = std::min(m_bestIntraSADCost, cost - double(minSadHad) + (double)sadCost);
#endif
        DTRACE(g_trace_ctx, D_INTRA_COST, "IntraTPM: %u, %llu, %f (%d)\n", minSadHad, fracModeBits, cost, 0);
        updateCandList(ModeInfo(0, 0, 0, 0, 1, cu.tmpIdx, cu.tmpFusionFlag, cu.tmpFlmFlag, cu.tmpLicFlag
              , cu.tmpIsSubPel, cu.tmpSubPelIdx, cu.tmpFracIdx), cost, rdModeList, candCostList, numModesForFullRD);
        updateCandList(ModeInfo(0, 0, 0, 0, 1, cu.tmpIdx, cu.tmpFusionFlag, cu.tmpFlmFlag, cu.tmpLicFlag
              , cu.tmpIsSubPel, cu.tmpSubPelIdx, cu.tmpFracIdx), 0.8 * double(minSadHad), hadModeList, candHadList, numHadCand);
      }
    }
#endif
#endif
  }
#if JVET_AD0086_ENHANCED_INTRA_TMP
  cu.tmpFlag       = 0;
  cu.tmpFusionFlag = false;
  cu.tmpFlmFlag    = false;
#if JVET_AG0136_INTRA_TMP_LIC
  cu.tmpLicFlag    = false;
  cu.ibcLicFlag    = false;
#endif
  cu.tmpIsSubPel   = 0;
#if JVET_AG0136_INTRA_TMP_LIC
  cu.tmpSubPelIdx  = -1;
#else
  cu.tmpSubPelIdx  = 0;
#endif
  cu.tmpIdx        = 0;
#endif
#if JVET_AH0200_INTRA_TMP_BV_REORDER
  cu.tmpFracIdx = -1;
#endif
  return isTmpModeTestd;

}
#endif
void IntraSearch::intraPredWithCache(CodingUnit &cu, Partitioner &partitioner, const ModeInfo &mi, PelBuf &piPred)
{

  PredictionUnit& pu = *cu.firstPU;
#if JVET_AK0059_MDIP
  const uint32_t  modeIdx = mi.modeId == MDIP_IDX ? cu.mdipMode : mi.modeId;
#else
  const uint32_t  modeIdx = mi.modeId;
#endif
  bool            pdpExcluded = mi.mRefId;

  pu.multiRefIdx                 = mi.mRefId;
#if JVET_AK0059_MDIP
  pu.intraDir[ChannelType::LUMA] = modeIdx;
#else
  pu.intraDir[ChannelType::LUMA] = modeIdx;
#endif

#if TMRL
  const int tmrlIdx = mi.mRefId - MAX_REF_LINE_IDX;
  bool isTmrl  = tmrlIdx >= 0;

  if(isTmrl)
  {
    cu.tmrlListIdx = tmrlIdx;
    pu.intraDir[ChannelType::LUMA] = m_tmrlList[tmrlIdx].intraDir;
    pu.multiRefIdx = m_tmrlList[tmrlIdx].multiRefIdx;
  }
#endif
#if CACHE_INTRA_PREDICTIONS
  PredictionCacheEntry& cacheEntry = m_cachedPredictions[mi];
  if (!cacheEntry.isValid())
  {
#endif
    // Perform the prediction
    const SPS       &sps = *cu.cs->sps;
#if JVET_AC0105_DIRECTIONAL_PLANAR
    if( mi.modeId == PL_HOR_IDX || mi.modeId == PL_VER_IDX)
    {
      pu.intraDir[ChannelType::LUMA] = PLANAR_IDX;
      cu.plIdx = (PlanarMode) ( (mi.modeId == PL_VER_IDX) + 1);
      pdpExcluded = true;
    }
#endif

    initPredIntraParams(pu, pu.Y(), sps);
    predIntraAng(COMPONENT_Y, piPred, pu
#if JVET_AK0118_BF_FOR_INTRA_PRED
        , !isTmrl
#endif
#if JVET_AB0157_INTRA_FUSION
        , isTmrl
#endif
        );

#if CACHE_INTRA_PREDICTIONS
    // Cache the prediction
    cacheEntry.store(piPred);
#if SGPM && PDP
    const int sizeIdx = getPdpSizeIdx( pu.lumaSize() );
    const int m = sizeIdx > 12 ? 2 : 0;
    const int s = sizeIdx > 12 ? 4 : 2;
    bool pdpMode = !pdpExcluded && (sizeIdx >= 0 && m_refAvailable && sps.getUsePDP() && !(modeIdx > 1 && modeIdx % s != m));
    cacheEntry.setPDPMode(pdpMode);
#if PDP_STORAGE
    if (pdpMode)
    {
      const CompArea& area = pu.Y();
      CompArea tmpArea(COMPONENT_Y, area.chromaFormat, Position(0, 0), area.size());
      PelBuf predBuf(m_pdpIntraPredBuf[modeIdx], tmpArea);
      predBuf.copyFrom(piPred);
      m_pdpIntraPredReady[modeIdx] = true;
    }
#endif
#endif
  }
  else
  {
    cacheEntry.retrieve(piPred);
  }
#endif
}
bool IntraSearch::estIntraPredLumaQT(CodingUnit &cu, Partitioner &partitioner, const double bestCostSoFar, bool mtsCheckRangeFlag, int mtsFirstCheckId, int mtsLastCheckId, bool moreProbMtsIdxFirst, CodingStructure* bestCS
#if JVET_AG0136_INTRA_TMP_LIC
                                     , InterPrediction* pcInterPred 
#endif
)
{
  CodingStructure &cs  = *cu.cs;
  const SPS       &sps = *cs.sps;

  const uint32_t logWidth  = floorLog2(partitioner.currArea().lwidth());
  const uint32_t logHeight = floorLog2(partitioner.currArea().lheight());

  // Lambda calculation at equivalent Qp of 4 is recommended because at that Qp, the quantization divisor is 1.
  const double sqrtLambdaForFirstPass = m_pcRdCost->getMotionLambda( ) * FRAC_BITS_SCALE;

  //===== loop over partitions =====

  const TempCtx ctxStart(m_ctxPool, m_CABACEstimator->getCtx());
  const TempCtx ctxStartIntraLuma(m_ctxPool, IntraLumaCtx(m_CABACEstimator->getCtx()));
#if INTRA_TMP
  const TempCtx ctxStartIntraTmp(m_ctxPool, IntraTmpCtx(m_CABACEstimator->getCtx()));
#endif

#if JVET_AJ0249_NEURAL_NETWORK_BASED
  const bool isNnIn = cu.slice->getPnnMode();
#endif

  CHECK( !cu.firstPU, "CU has no PUs" );
#if JVET_AH0103_LOW_DELAY_LFNST_NSPT
  bool spsIntraLfnstEnabled = ((cu.slice->getSliceType() == I_SLICE && cu.cs->sps->getUseIntraLfnstISlice()) ||
                               (cu.slice->getSliceType() != I_SLICE && cu.cs->sps->getUseIntraLfnstPBSlice()));
#else
  bool spsIntraLfnstEnabled = sps.getUseLfnst();
#endif
  // variables for saving fast intra modes scan results across multiple LFNST passes
  bool lfnstLoadFlag = spsIntraLfnstEnabled && cu.lfnstIdx != 0;
  bool lfnstSaveFlag = spsIntraLfnstEnabled && cu.lfnstIdx == 0;

  lfnstSaveFlag &= sps.getExplicitMtsIntraEnabled() ? cu.mtsFlag == 0 : true;
  const uint32_t lfnstIdx = cu.lfnstIdx;
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  double costInterCU = findInterCUCost( cu );
#endif

  const int width  = partitioner.currArea().lwidth();
  const int height = partitioner.currArea().lheight();

  // Marking MTS usage for faster MTS
  // 0: MTS is either not applicable for current CU (cuWidth > MTS_INTRA_MAX_CU_SIZE or cuHeight > MTS_INTRA_MAX_CU_SIZE), not active in the config file or the fast decision algorithm is not used in this case
  // 1: MTS fast algorithm can be applied for the current CU, and the DCT2 is being checked
  // 2: MTS is being checked for current CU. Stored results of DCT2 can be utilized for speedup
  uint8_t mtsUsageFlag = 0;
#if INTRA_MTS_MAX_SIZE_CFG
  const int maxSizeEMT = sps.getIntraMtsMaxSize();
#else
  const int maxSizeEMT = MTS_INTRA_MAX_CU_SIZE;
#endif
  if (width <= maxSizeEMT && height <= maxSizeEMT && sps.getExplicitMtsIntraEnabled())
  {
    mtsUsageFlag = ( spsIntraLfnstEnabled && cu.mtsFlag == 1 ) ? 2 : 1;
  }

  if( width * height < 64 && !m_pcEncCfg->getUseFastLfnst() )
  {
    mtsUsageFlag = 0;
  }
#if JVET_W0103_INTRA_MTS || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if (!cu.mtsFlag && !cu.lfnstIdx)
  {
#if JVET_W0103_INTRA_MTS
    m_globalBestCostStore = MAX_DOUBLE;
    m_globalBestCostValid = false;
    if (bestCS->getCU(partitioner.chType) != NULL && bestCS->getCU(partitioner.chType)->predMode != MODE_INTRA && bestCostSoFar != MAX_DOUBLE)
    {
      m_globalBestCostStore = bestCostSoFar;
      m_globalBestCostValid = true;
    }
#endif
#if JVET_Y0142_ADAPT_INTRA_MTS
    m_modesForMts.clear();
    m_modesCoeffAbsSumDCT2.clear();
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
    m_bestIntraSADHADCost = MAX_DOUBLE;
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    m_bestIntraSADCost = MAX_DOUBLE;
#endif
#if JVET_AK0059_MDIP_ADD_RDO
    m_dSavedSadHadRdCostMdip = MAX_DOUBLE;
#endif
  }
#endif
  const bool colorTransformIsEnabled = sps.getUseColorTrans() && !CS::isDualITree(cs);
  const bool isFirstColorSpace       = colorTransformIsEnabled && ((m_pcEncCfg->getRGBFormatFlag() && cu.colorTransform) || (!m_pcEncCfg->getRGBFormatFlag() && !cu.colorTransform));
  const bool isSecondColorSpace      = colorTransformIsEnabled && ((m_pcEncCfg->getRGBFormatFlag() && !cu.colorTransform) || (!m_pcEncCfg->getRGBFormatFlag() && cu.colorTransform));

  double bestCurrentCost = bestCostSoFar;

#if JVET_AK0059_MDIP
  bool testMdip = CU::allowMdip(cu) && cu.mdipMode != -1;

  if(cu.lfnstIdx == 0 && cu.mtsFlag == 0)
  {
    memset(m_includeExcludingMode, false, sizeof(m_includeExcludingMode));
    if(cu.cs->sps->getUseMdip() && (cu.cs->sps->getUseDimd() || (!cu.cs->sps->getUseDimd() && CU::allowMdip(cu))))
    {
      for(int i = 0; i < EXCLUDING_MODE_NUM; i++ )
      {
        const auto excludedMode = cu.excludingMode[ i ];
        CHECK( excludedMode < 0 || excludedMode >= NUM_LUMA_MODE, "Wrong excludedMode mode" );
        m_includeExcludingMode[ excludedMode ] = true;
      }
    }
  }
#endif

  PredictionUnit& pu = *cu.firstPU;
#if PDP
  const CompArea& area = pu.Y();
  CompArea tmpArea(COMPONENT_Y, area.chromaFormat, Position(0, 0), area.size());
#endif

  const bool testBDPCM = sps.getBDPCMEnabledFlag() && CU::bdpcmAllowed(cu, ComponentID(partitioner.chType)) && cu.mtsFlag == 0 && cu.lfnstIdx == 0;
  static_vector<ModeInfo, FAST_UDI_MAX_RDMODE_NUM> hadModeList;
  static_vector<double, FAST_UDI_MAX_RDMODE_NUM>   candCostList;
  static_vector<double, FAST_UDI_MAX_RDMODE_NUM>   candHadList;
#if GDR_ENABLED
  const bool isEncodeGdrClean = cs.sps->getGDREnabledFlag() && cs.pcv->isEncoder && cs.picture->gdrParam.inGdrInterval
                                && cs.isClean(pu.Y().topRight(), ChannelType::LUMA);
#endif
  bool validReturn = false;

  DistParam distParamSad;
  DistParam distParamHad;
  static_vector<ModeInfo, FAST_UDI_MAX_RDMODE_NUM> rdModeList;

  auto  updateIntraCandListsLuma = [&](const ModeInfo &mi, const uint32_t mode, int numModesForFullRD, int numHadCand, bool updateBestIntraSAD = true) -> double
  {
    // Use the min between SAD and HAD as the cost criterion
    // SAD is scaled by 2 to align with the scaling of HAD
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    Distortion sadCost = distParamSad.distFunc(distParamSad);
    Distortion minSadHad = std::min(sadCost * 2, distParamHad.distFunc(distParamHad));
#else
    Distortion minSadHad += std::min(distParamSad.distFunc(distParamSad) * 2, distParamHad.distFunc(distParamHad));
#endif

    // NB xFracModeBitsIntra will not affect the mode for chroma that may have already been pre-estimated.
    m_CABACEstimator->getCtx() = IntraLumaCtx(ctxStartIntraLuma);

    uint64_t fracModeBits = xFracModeBitsIntra(pu, mode, ChannelType::LUMA);

    double cost = (double) minSadHad + (double) fracModeBits * sqrtLambdaForFirstPass;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    if(updateBestIntraSAD)
    {
      m_bestIntraSADCost = std::min(m_bestIntraSADCost, cost - (double)minSadHad + (double)sadCost);
    }
#endif

    DTRACE(g_trace_ctx, D_INTRA_COST, "IntraHAD: %u, %llu, %f (%d)\n", minSadHad, fracModeBits, cost, mode);

    updateCandList(mi, cost, rdModeList, candCostList, numModesForFullRD);
    updateCandList(mi, double(minSadHad), hadModeList, candHadList, numHadCand);

    return cost;
  };
  {
    candHadList.clear();
    candCostList.clear();
    hadModeList.clear();
#if JVET_AH0200_INTRA_TMP_BV_REORDER || JVET_AG0058_EIP
    double tmpBestSatdCost = MAX_DOUBLE;
    CodedCUInfo &relatedCU = ((EncModeCtrlMTnoRQT *)m_modeCtrl)->getBlkInfo(partitioner.currArea());
    bool isTmpModeTestd = false;
#endif	

    CHECK(pu.cu != &cu, "PU is not contained in the CU");

    //===== determine set of modes to be tested (using prediction signal only) =====
    int numModesAvailable = NUM_LUMA_MODE; // total number of Intra modes
    const bool fastMip    = sps.getUseMIP() && m_pcEncCfg->getUseFastMIP();
    const bool mipAllowed = sps.getUseMIP() && isLuma(partitioner.chType) && ((cu.lfnstIdx == 0) || allowLfnstWithMip(cu.firstPU->lumaSize()));
    const bool testMip = mipAllowed && !(cu.lwidth() > (8 * cu.lheight()) || cu.lheight() > (8 * cu.lwidth()));
    const bool supportedMipBlkSize = pu.lwidth() <= MIP_MAX_WIDTH && pu.lheight() <= MIP_MAX_HEIGHT;
#if SGPM
    const bool sgpmAllowed = sps.getUseSgpm() && isLuma(partitioner.chType);
    bool testSgpm = sgpmAllowed && cu.lwidth() >= GEO_MIN_CU_SIZE_EX && cu.lheight() >= GEO_MIN_CU_SIZE_EX
      && cu.lwidth() <= GEO_MAX_CU_SIZE_EX && cu.lheight() <= GEO_MAX_CU_SIZE_EX
      && cu.lwidth() < 8 * cu.lheight() && cu.lheight() < 8 * cu.lwidth() && cu.lx() && cu.ly()
      && cu.lwidth() * cu.lheight() >= SGPM_MIN_PIX;
    bool SGPMSaveFlag = (cu.lfnstIdx == 0 && cu.mtsFlag == 0);
    bool bestSgpmMode = false;
    int  bestSgpmIdx = 0;
#if RSGPM || JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
    int bestSgpmDimd = 0;
#endif
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
    int bestSgpmDimd2nd = 0;
#endif
#endif
#if EIP
  bool testEip = isLuma(partitioner.chType) && sps.getUseEip() && (getAllowedEip(cu, COMPONENT_Y) || getAllowedEipMerge(cu, COMPONENT_Y));
  bool eipSaveFlag = (cu.lfnstIdx == 0 && cu.mtsFlag == 0);
  double eipCost = MAX_DOUBLE;
  bool setSkipEipControl = (m_pcEncCfg->getIntraPeriod() == 1) && !cu.lfnstIdx && !cu.mtsFlag;
  testEip &= !relatedCU.skipEip;
  double eipBestSatdCost = MAX_DOUBLE;
  bool isEipModeTested = false;
#endif

#if INTRA_TMP
    const bool tmpAllowed = sps.getUseIntraTMP() && isLuma(partitioner.chType) && ((cu.lfnstIdx == 0) || allowLfnstWithTmp());
    const bool testTmp = tmpAllowed && (cu.lwidth() <= sps.getIntraTMPMaxSize() && cu.lheight() <= sps.getIntraTMPMaxSize());
#endif

    int numModesForFullRD = g_intraModeNumFastUseMPM2D[logWidth - MIN_CU_LOG2][logHeight - MIN_CU_LOG2];
#if TIMD
    //missing RD w.r.t ECM, part of TIMDSAD macro but not specific to the method.
    bool modList = cu.slice->getSPS()->getUseTimd() && cu.slice->getSliceType() == I_SLICE;
    if (modList)
    {
      numModesForFullRD++;
    }
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    if (m_pcEncCfg->getIBCFastMethod() & IBC_FAST_METHOD_NONSCC)
    {
      numModesForFullRD = (numModesForFullRD > 1) ? (numModesForFullRD - 1) : numModesForFullRD;
    }
#endif
#if INTRA_OBMC
#if JVET_AG0136_INTRA_TMP_LIC
    int bestTmpLicParam[2] = {LIC_BASE_SCALE, 0};
#endif
    bool enableOBMC = (sps.getUseOBMC() && cu.lwidth() * cu.lheight() >= 32);
#endif

#if JVET_AC0105_DIRECTIONAL_PLANAR
    PlanarMode bestPlMode = PlanarMode::PLANAR;
#endif
#if DIMD || TIMD || SGPM
    double regAngCost = MAX_DOUBLE;
#endif
#if JVET_AK0059_MDIP
    bool bestMdipMode = false;
#endif
#if DIMD
    bool bestDimdMode = false;
    bool bestObicMode = false;
    double obicAngCost = MAX_DOUBLE, dimdAngCost = MAX_DOUBLE;
    bool setSkipDimdControl = (m_pcEncCfg->getIntraPeriod() == 1) && !cu.lfnstIdx && !cu.mtsFlag;
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
    double regAngCostSupp = MAX_DOUBLE;
    const bool setSkipNnControl = m_pcEncCfg->getIntraPeriod() == 1 && !cu.lfnstIdx && !cu.mtsFlag;
    double nnAngCost = MAX_DOUBLE;
#endif
#if PDP_STORAGE
  if (!cu.lfnstIdx && !cu.mtsFlag)
  {
    std::memset( m_pdpIntraPredReady, 0, sizeof( m_pdpIntraPredReady ) );
  }
#endif
#if TIMD
    bool bestTimdMode = false;
    bool bestTimdMrgMode = 0;
    TransType bestTimdTrType[2] = { TransType::DCT2, TransType::DCT2 };
    double timdAngCost = MAX_DOUBLE;
    double timdMergeAngCost[NUM_TIMD_MERGE_MODES];
    for (int i = 0; i < NUM_TIMD_MERGE_MODES; i++)
    {
      timdMergeAngCost[i] = MAX_DOUBLE;
    }
    bool setSkipTimdControl = (m_pcEncCfg->getIntraPeriod() == 1) && !cu.lfnstIdx && !cu.mtsFlag;
#endif
#if SGPM
    double sgpmCost = MAX_DOUBLE;
    bool setSkipSgpmControl = (m_pcEncCfg->getIntraPeriod() == 1) && !cu.lfnstIdx && !cu.mtsFlag;
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
    bool bestLfnstSecFlag = false;
    const bool isShapeHandledPnn = isNnIn && IntraPredictionNN::hasPnnPrediction(cu);
    int idxShift = 0;
    int idxPnnBackwardCompatibility = -MAX_INT;
#endif

#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST 
    int intraTmpDimdMode = 0;
#endif 
    if (isSecondColorSpace)
    {
      rdModeList.clear();
      if (m_numSavedRdModeFirstColorSpace[m_savedRdModeIdx] > 0)
      {
        for (int i = 0; i < m_numSavedRdModeFirstColorSpace[m_savedRdModeIdx]; i++)
        {
          rdModeList.push_back(m_savedRdModeFirstColorSpace[m_savedRdModeIdx][i]);
        }
      }
      else
      {
        return false;
      }
    }
    else
    {
      if (mtsUsageFlag != 2)
      {
        // this should always be true
        CHECK(!pu.Y().valid(), "PU is not valid");
#if !JVET_AB0157_TMRL || JVET_AD0082_TMRL_CONFIG
#if JVET_AH0065_RELAX_LINE_BUFFER
        bool isFirstLineOfCtu = pu.block(COMPONENT_Y).y == 0;
#else
        bool isFirstLineOfCtu     = (((pu.block(COMPONENT_Y).y) & ((pu.cs->sps)->getMaxCUWidth() - 1)) == 0);
#endif
#if JVET_Y0116_EXTENDED_MRL_LIST
        int  numOfPassesExtendRef = MRL_NUM_REF_LINES;
        if (!sps.getUseMRL() || isFirstLineOfCtu) 
        {
          numOfPassesExtendRef = 1;
        }
        else
        {
          bool checkLineOutsideCtu[MRL_NUM_REF_LINES - 1];
          for (int mrlIdx = 1; mrlIdx < MRL_NUM_REF_LINES; mrlIdx++)
          {
#if JVET_AH0065_RELAX_LINE_BUFFER
            bool isLineOutsideCtu = (cu.block(COMPONENT_Y).y <= MULTI_REF_LINE_IDX[mrlIdx]) ? true : false;
#else
            bool isLineOutsideCtu =
              ((cu.block(COMPONENT_Y).y) % ((cu.cs->sps)->getMaxCUWidth()) <= MULTI_REF_LINE_IDX[mrlIdx]) ? true
              : false;
#endif
            checkLineOutsideCtu[mrlIdx-1] = isLineOutsideCtu;
          }
          if (checkLineOutsideCtu[0]) 
          {
            numOfPassesExtendRef = 1;
          }
          else
          {
            for (int mrlIdx = MRL_NUM_REF_LINES - 2; mrlIdx > 0; mrlIdx--)
            {
              if (checkLineOutsideCtu[mrlIdx] && !checkLineOutsideCtu[mrlIdx - 1])
              {
                numOfPassesExtendRef = mrlIdx + 1;
                break;
              }
            }
          }
        }
#else
        int  numOfPassesExtendRef = ((!sps.getUseMRL() || isFirstLineOfCtu) ? 1 : MRL_NUM_REF_LINES);
#endif
#endif
        pu.multiRefIdx            = 0;
#if TMRL
        cu.tmrlFlag               = false;
#endif

        if (numModesForFullRD != numModesAvailable)
        {
          CHECK(numModesForFullRD >= numModesAvailable, "Too many modes for full RD search");

          const CompArea &area = pu.Y();

          PelBuf piOrg  = cs.getOrgBuf(area);
          PelBuf piPred = cs.getPredBuf(area);

          if (cu.slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())
          {
#if !PDP
            CompArea tmpArea(COMPONENT_Y, area.chromaFormat, Position(0, 0), area.size());
#endif
            PelBuf   tmpOrg = m_tmpStorageCtu.getBuf(tmpArea);
            tmpOrg.copyFrom(piOrg);
            tmpOrg.rspSignal(m_pcReshape->getFwdLUT());
            m_pcRdCost->setDistParam(distParamSad, tmpOrg, piPred, sps.getBitDepth(ChannelType::LUMA), COMPONENT_Y,
                                     false);   // Use SAD cost
            m_pcRdCost->setDistParam(distParamHad, tmpOrg, piPred, sps.getBitDepth(ChannelType::LUMA), COMPONENT_Y,
                                     true);   // Use HAD (SATD) cost
          }
          else
          {
            m_pcRdCost->setDistParam(distParamSad, piOrg, piPred, sps.getBitDepth(ChannelType::LUMA), COMPONENT_Y,
                                     false);   // Use SAD cost
            m_pcRdCost->setDistParam(distParamHad, piOrg, piPred, sps.getBitDepth(ChannelType::LUMA), COMPONENT_Y,
                                     true);   // Use HAD (SATD) cost
          }

          distParamSad.applyWeight = false;
          distParamHad.applyWeight = false;

          if (testMip && supportedMipBlkSize)
          {
            numModesForFullRD += fastMip
                                   ? std::max(numModesForFullRD, floorLog2(std::min(pu.lwidth(), pu.lheight())) - 1)
                                   : numModesForFullRD;
          }
#if JVET_AJ0249_NEURAL_NETWORK_BASED
          if (isNnIn)
          {
            numModesForFullRD += 1;
          }
#endif
#if INTRA_TMP
          if (testTmp && !m_pcEncCfg->getUseFastIntraTMP())
          {
            numModesForFullRD += 1; // testing tpm
          }
#if JVET_AG0136_INTRA_TMP_LIC 
          if( testTmp && m_pcEncCfg->getItmpLicMode())
          {
            numModesForFullRD += 1; // testing lic itmp
          }
#endif
          const int numHadCand = (testMip ? 2 : 1) * 3 + testTmp;
          
          cu.tmpFlag = false;
#else
          const int numHadCand = (testMip ? 2 : 1) * 3;
#endif

#if TMRL
          double tmrlCostList[MRL_LIST_SIZE];
          std::fill(std::begin(tmrlCostList), std::end(tmrlCostList), MAX_DOUBLE);
#endif
#if JVET_AC0105_DIRECTIONAL_PLANAR
          double dirPlanarCostList[2]{ MAX_DOUBLE };
#endif

          //*** Derive (regular) candidates using Hadamard
          cu.mipFlag = false;

          //===== init pattern for luma prediction =====
          initIntraPatternChType(cu, pu.Y(), true
#if JVET_AB0157_INTRA_FUSION
            ,0, false
#endif
          );
          bool satdChecked[NUM_INTRA_MODE];
          std::fill_n(satdChecked, NUM_INTRA_MODE, false);

#if TIMDM_OBIC_OPT
          int addRDO = 0;
          {
            bool isTimdValid = cu.slice->getSPS()->getUseTimd();
            if (cu.lwidth() * cu.lheight() > 1024 && cu.slice->getSliceType() == I_SLICE)
            {
              isTimdValid = false;
            }
            if (isTimdValid && lfnstIdx == 0 && !cu.mtsFlag)
            {
#if JVET_AH0065_RELAX_LINE_BUFFER
              bool isFirstLineOfCtu = pu.block(COMPONENT_Y).y == 0;
              int  numOfPassesExtendRef = ((!sps.getUseMRL() || isFirstLineOfCtu) ? 1 : 3);
#else
              bool isFirstLineOfCtu     = (((pu.block(COMPONENT_Y).y) & ((pu.cs->sps)->getMaxCUWidth() - 1)) == 0);
#if JVET_Y0116_EXTENDED_MRL_LIST
              int  numOfPassesExtendRef = 3;
              if (!sps.getUseMRL() || isFirstLineOfCtu)
              {
                numOfPassesExtendRef = 1;
              }
              else
              {
                bool checkLineOutsideCtu[2];
                for (int mrlIdx = 1; mrlIdx < 3; mrlIdx++)
                {
                  bool isLineOutsideCtu = ((cu.block(COMPONENT_Y).y) % ((cu.cs->sps)->getMaxCUWidth()) <= MULTI_REF_LINE_IDX[mrlIdx]) ? true : false;
                  checkLineOutsideCtu[mrlIdx-1] = isLineOutsideCtu;
                }
                if (checkLineOutsideCtu[0])
                {
                  numOfPassesExtendRef = 1;
                }
                else
                {
                  if (checkLineOutsideCtu[1] && !checkLineOutsideCtu[0])
                  {
                    numOfPassesExtendRef = 2;
                  }
                }
              }
#else
              int  numOfPassesExtendRef = ((!sps.getUseMRL() || isFirstLineOfCtu) ? 1 : MRL_NUM_REF_LINES);
#endif
#endif
              for (int mRefNum = 1; mRefNum < numOfPassesExtendRef; mRefNum++)
              {
                addRDO = addRDO + 1;
              }
            }
          }
          numModesForFullRD = numModesForFullRD + addRDO; 
#endif
          if (!lfnstLoadFlag)
          {
            for (int modeIdx = 0; modeIdx < numModesAvailable; modeIdx++)
            {
              const uint32_t mode = modeIdx;
              const ModeInfo mi(false, false, 0, mode);

              // Skip checking extended Angular modes in the first round of SATD
              if (mode > DC_IDX && (mode & 1))
              {
                continue;
              }
#if GDR_ENABLED
              if (isEncodeGdrClean && !isValidIntraPredLuma(pu, mode))
              {
                continue;
              }
#endif

#if JVET_AK0059_MDIP
              bool exclude = false;
              {
                exclude |= (mode == cu.mdipMode);
              }
              if (exclude)
              {
                continue;
              }
#endif

              intraPredWithCache(cu, partitioner, mi, piPred);
              updateIntraCandListsLuma(mi, mode, numModesForFullRD, numHadCand);

              satdChecked[mode] = true;
            }
#if JVET_AC0105_DIRECTIONAL_PLANAR
#if PDP           
#if JVET_AL0125_IMPROVEMENT_ON_MPM
            const bool& enablePlanarSort = PU::determinePDPTemp(pu);
            bool planarDisable = false;
            if (cu.slice->getPnnMode() && IntraPredictionNN::hasPnnPrediction(cu))
            {
              planarDisable = true;
            }
            bool testDirPlanar = isLuma(partitioner.chType) && !(enablePlanarSort||planarDisable);
#else
            const bool& enablePlanarSort = PU::determinePDPTemp(pu);
            bool testDirPlanar = isLuma(partitioner.chType) && !enablePlanarSort;
#endif
#else
            bool testDirPlanar = isLuma(partitioner.chType);
#endif

            if (testDirPlanar)
            {
              for (int dirPlanarModeIdx = 0; dirPlanarModeIdx < 2; dirPlanarModeIdx++)
              {
                uint32_t mode = PLANAR_IDX;
                pu.intraDir[ChannelType::LUMA] = mode;
                cu.plIdx = (PlanarMode) (dirPlanarModeIdx + 1);
                const ModeInfo mi(false, false, 0, dirPlanarModeIdx ? PL_VER_IDX : PL_HOR_IDX);
#if GDR_ENABLED
                if (isEncodeGdrClean && !isValidIntraPredLuma(pu, mode))
                {
                  continue;
                }
#endif
                intraPredWithCache(cu, partitioner, mi, piPred);
                dirPlanarCostList[dirPlanarModeIdx]= updateIntraCandListsLuma(mi, mode, numModesForFullRD, numHadCand, false);
              }
            }
            cu.plIdx = PlanarMode::PLANAR;
#endif
            if (!sps.getUseMIP() && lfnstSaveFlag)
            {
              // save found best modes
              m_savedNumRdModesLfnst = numModesForFullRD;
              m_savedRdModeListLfnst = rdModeList;
              m_savedModeCostLfnst   = candCostList;
              // PBINTRA fast
              m_savedHadModeListLfnst   = hadModeList;
              m_savedHadListLfnst       = candHadList;
              lfnstSaveFlag             = false;
            }
          }   // NSSTFlag
          if (!sps.getUseMIP() && lfnstLoadFlag)
          {
            // restore saved modes
            numModesForFullRD = m_savedNumRdModesLfnst;
            rdModeList        = m_savedRdModeListLfnst;
            candCostList      = m_savedModeCostLfnst;
            // PBINTRA fast
            hadModeList = m_savedHadModeListLfnst;
            candHadList = m_savedHadListLfnst;
          }   // !LFNSTFlag

          if (!(sps.getUseMIP() && lfnstLoadFlag))
          {
            static_vector<ModeInfo, FAST_UDI_MAX_RDMODE_NUM> parentCandList = rdModeList;

            // Second round of SATD for extended Angular modes
#if GDR_ENABLED
            int nn = numModesForFullRD;
            if (isEncodeGdrClean)
            {
              nn = std::min((int)numModesForFullRD, (int)parentCandList.size());
            }
#if JVET_AK0059_MDIP
            for (int modeIdx = 0; modeIdx < nn + testMdip; modeIdx++)
#else
            for (int modeIdx = 0; modeIdx < nn; modeIdx++)
#endif
#else
            for (int modeIdx = 0; modeIdx < numModesForFullRD; modeIdx++)
#endif
            {
#if JVET_AK0059_MDIP
              bool isMdip = modeIdx == nn;
              unsigned parentMode = isMdip ? cu.mdipMode : parentCandList[modeIdx].modeId;
              if ((parentMode > (DC_IDX + 1) && parentMode < (NUM_LUMA_MODE - 1)) || isMdip)
              {
                int start = isMdip ? 0 : -1;
                int end   = isMdip ? 0 :  1;
                for (int subModeIdx = start; subModeIdx <= end; subModeIdx += 2)
                {
                  if (isMdip)
                  {
                    cu.mdipFlag = true;
                  }
                  const unsigned mode = parentMode + subModeIdx;
                  CHECK(cu.mdipFlag && mode != cu.mdipMode, "CU coded using MDIP, yet mode is not MDIP mode");
                  bool exclude = false;
                  if (!isMdip)
                  {
                    exclude |= (mode == cu.mdipMode);
                  }
                  if (exclude)
                  {
                    continue;
                  }
#else
                  unsigned parentMode = parentCandList[modeIdx].modeId;
                  if (parentMode > (DC_IDX + 1) && parentMode < (NUM_LUMA_MODE - 1))
                  {
                    for (int subModeIdx = -1; subModeIdx <= 1; subModeIdx += 2)
                    {
                      const unsigned mode = parentMode + subModeIdx;
#endif
#if GDR_ENABLED
                  if (isEncodeGdrClean && !isValidIntraPredLuma(pu, mode))
                  {
                    continue;
                  }
#endif
                  if (!satdChecked[mode])
                  {
#if JVET_AK0059_MDIP
                    const ModeInfo mi(false, false, 0, isMdip ? MDIP_IDX : mode);
#else
                    const ModeInfo mi(false, false, 0, mode);
#endif

                    intraPredWithCache(cu, partitioner, mi, piPred);

#if !JVET_AK0059_MDIP_ADD_RDO
                    updateIntraCandListsLuma(mi, mode, numModesForFullRD, numHadCand);
#else
                    double cost = updateIntraCandListsLuma(mi, mode, numModesForFullRD, numHadCand);
                    if (isMdip)
                    {
                      m_dSavedSadHadRdCostMdip = cost;
                    }
#endif

                    satdChecked[mode] = true;
#if JVET_AK0059_MDIP
                    cu.mdipFlag = false;
#endif
                  }
#if JVET_AK0059_MDIP
                  cu.mdipFlag = false;
#endif
                }
              }
            }
            pu.multiRefIdx    = 1;
#if SECONDARY_MPM
            const int numMPMs = NUM_PRIMARY_MOST_PROBABLE_MODES;
            uint8_t* multiRefMPM = m_intraMPM;
#else
            const int numMPMs = NUM_MOST_PROBABLE_MODES;
            unsigned  multiRefMPM[numMPMs];
#endif
#if !SECONDARY_MPM
            PU::getIntraMPMs(pu, multiRefMPM);
#endif
#if TMRL
            if (CU::allowTmrl(cu))
            {
              cu.tmrlFlag = true;
              for (auto multiRefIdx : EXT_REF_LINE_IDX)
              {
                pu.multiRefIdx = multiRefIdx;
                initIntraPatternChType(cu, pu.Y(), true);

                for (auto i = 0; i < MRL_LIST_SIZE; i++)
                {
                  if (m_tmrlList[i].multiRefIdx != multiRefIdx)
                  {
                    continue;
                  }

                  uint32_t uiMode = i + MAX_REF_LINE_IDX;
                  const ModeInfo mi(false, false, uiMode, 0);

                  intraPredWithCache(cu, partitioner, mi, piPred);
                  tmrlCostList[i] = updateIntraCandListsLuma(mi, pu.intraDir[ChannelType::LUMA], numModesForFullRD, numHadCand);
                }
              }
              cu.tmrlFlag = false;
            }
            else
            {
#endif
#if MRL_FAST
              double costPrev = candCostList[0];
#endif
              for (int mRefNum = 1; mRefNum < numOfPassesExtendRef; mRefNum++)
              {
                int multiRefIdx = MULTI_REF_LINE_IDX[mRefNum];

                pu.multiRefIdx = multiRefIdx;
                {
                  initIntraPatternChType(cu, pu.Y(), true
                  
#if JVET_AB0157_INTRA_FUSION
                  , 0, false
#endif
                  );
                }
                for (int x = 1; x < numMPMs; x++)
                {
                  uint32_t mode = multiRefMPM[x];
#if GDR_ENABLED
                  if (isEncodeGdrClean && !isValidIntraPredLuma(pu, mode))
                  {
                    continue;
                  }
#endif
                  {
                    const ModeInfo mi(false, false, multiRefIdx, mode);

                    intraPredWithCache(cu, partitioner, mi, piPred);

#if !MRL_FAST
                    updateIntraCandListsLuma(mi, mode, numModesForFullRD, numHadCand);
#else
                    double cost = updateIntraCandListsLuma(mi, mode, numModesForFullRD, numHadCand);
                    if( cost < costPrev * MRL_FAST_TH )
                    {
                      costPrev = cost;
                    }
                    else
                    {
                      mRefNum = numOfPassesExtendRef;
                    }
#endif
                  }
                }
              }
#if TMRL
            }
#endif
#if GDR_ENABLED
            if (!isEncodeGdrClean)
#endif
            {
              CHECKD(rdModeList.size() != numModesForFullRD, "Error: RD mode list size");
            }
#if INTRA_TMP
            // derive TPM candidate using hadamard
#if INTRATMP_FAST
            if (testTmp && !relatedCU.skipFracTmp)
#else
            if (testTmp)
#endif
            {
              isTmpModeTestd = updateIntraCandListWithITmp(cu, partitioner, piPred, rdModeList, candCostList, hadModeList, candHadList, ctxStartIntraTmp, ctxStartIntraLuma, numModesForFullRD, numHadCand, tmpBestSatdCost, distParamSad, distParamHad
#if JVET_AG0136_INTRA_TMP_LIC
                  ,  pcInterPred 
#endif
                  );
            }
#endif
            if (lfnstSaveFlag && testMip
                && !allowLfnstWithMip(cu.firstPU->lumaSize()))   // save a different set for the next run
            {
              // save found best modes
              m_savedRdModeListLfnst = rdModeList;
              m_savedModeCostLfnst   = candCostList;
              // PBINTRA fast
              m_savedHadModeListLfnst   = hadModeList;
              m_savedHadListLfnst       = candHadList;
              m_savedNumRdModesLfnst    = g_intraModeNumFastUseMPM2D[logWidth - MIN_CU_LOG2][logHeight - MIN_CU_LOG2];
              m_savedRdModeListLfnst.resize(m_savedNumRdModesLfnst);
              m_savedModeCostLfnst.resize(m_savedNumRdModesLfnst);
              // PBINTRA fast
              m_savedHadModeListLfnst.resize(3);
              m_savedHadListLfnst.resize(3);
              lfnstSaveFlag = false;
            }
            //*** Derive MIP candidates using Hadamard
            if (testMip && !supportedMipBlkSize)
            {
              // avoid estimation for unsupported blk sizes
              const int transpOff    = MatrixIntraPrediction::getNumModesMip(pu.Y());
              const int numModesFull = (transpOff << 1);
              for (uint32_t modeFull = 0; modeFull < numModesFull; modeFull++)
              {
                const bool     isTransposed = (modeFull >= transpOff ? true : false);
                const uint32_t mode         = (isTransposed ? modeFull - transpOff : modeFull);

                numModesForFullRD++;
                rdModeList.push_back(ModeInfo(true, isTransposed, 0, mode));
                candCostList.push_back(0);
              }
            }
            else if (testMip)
            {
              double mipHadCost[MAX_NUM_MIP_MODE] = { MAX_DOUBLE };
              const double thresholdHadCost = 1.0 + 1.4 / sqrt((double) (pu.lwidth() * pu.lheight()));

              updateIntraCandListWithMip(cu, partitioner, piPred, rdModeList, candCostList, hadModeList, candHadList, ctxStartIntraLuma, numModesForFullRD, numHadCand, tmpBestSatdCost, distParamSad, distParamHad, mipHadCost);
              reduceHadCandList(rdModeList, candCostList, numModesForFullRD, thresholdHadCost, mipHadCost, pu, fastMip
#if TMRL
                  , tmrlCostList
#endif
#if JVET_AC0105_DIRECTIONAL_PLANAR
                  , dirPlanarCostList
#endif
#if TIMDM_OBIC_OPT
                  , addRDO > 0 ? 1 : 0
#endif
                  );
            }
            if (sps.getUseMIP() && lfnstSaveFlag)
            {
              // save found best modes
              m_savedNumRdModesLfnst = numModesForFullRD;
              m_savedRdModeListLfnst = rdModeList;
              m_savedModeCostLfnst   = candCostList;
              // PBINTRA fast
              m_savedHadModeListLfnst   = hadModeList;
              m_savedHadListLfnst       = candHadList;
              lfnstSaveFlag             = false;
            }
          }
          else   // if( sps.getUseMIP() && lfnstLoadFlag)
          {
            // restore saved modes
            numModesForFullRD = m_savedNumRdModesLfnst;
            rdModeList        = m_savedRdModeListLfnst;
            candCostList      = m_savedModeCostLfnst;
            // PBINTRA fast
            hadModeList = m_savedHadModeListLfnst;
            candHadList = m_savedHadListLfnst;
          }

#if SGPM
          if (testSgpm)
          {
            if(SGPMSaveFlag)
            {
              generateCandListSgpm(cu, partitioner, piPred, ctxStartIntraLuma, distParamSad, distParamHad);
            }
#if RSGPM
            numModesForFullRD++;
            int updateNum = (int)m_savedRdModeListSGPM.size();
#else
            int updateNum = std::min<int>((numModesForFullRD + 1) / 2, (int)m_savedRdModeListSGPM.size());
#endif
            for (auto listIdx = 0; listIdx < updateNum; listIdx++)
            {
              updateCandList(m_savedRdModeListSGPM[listIdx], m_savedModeCostSGPM[listIdx], rdModeList, candCostList, numModesForFullRD);
              updateCandList(m_savedHadModeListSGPM[listIdx], m_savedHadListSGPM[listIdx], hadModeList, candHadList, numHadCand);
            }
          }
#endif

#if EIP
          if (testEip)
          {
            if (eipSaveFlag)
            {
              isEipModeTested = generateCandListEip(cu, partitioner, piPred, ctxStartIntraLuma, distParamSad, distParamHad, std::max(NUM_EIP_MERGE_SIGNAL + NUM_DERIVED_EIP, (numModesForFullRD + 1) / 2));
              if(isEipModeTested)
              {
                eipBestSatdCost = m_dSavedModeCostEip[0];
              }
            }
            for (auto i = 0; i < m_uiSavedRdModeListEip.size(); i++)
            {
              updateCandList(m_uiSavedRdModeListEip[i], m_dSavedModeCostEip[i], rdModeList, candCostList, numModesForFullRD);
              updateCandList(m_uiSavedHadModeListEip[i], m_dSavedHadListEip[i], hadModeList, candHadList, numHadCand);
            }
            int numEip = 0;
            for(int i = 0; i < numModesForFullRD - 1; i++)
            {
              bool isEip = (rdModeList[i].modeId >= EIP_IDX && rdModeList[i].modeId < EIP_IDX + std::max(NUM_DERIVED_EIP, MAX_MERGE_EIP));
              numEip += (isEip ? 1 : 0);
            }
            int numNonEip = numModesForFullRD - numEip;
            int lastModeId = rdModeList[numModesForFullRD - 1].modeId;
            bool lastModeIsEip = (lastModeId >= EIP_IDX && lastModeId < EIP_IDX + std::max(NUM_DERIVED_EIP, MAX_MERGE_EIP)) ;
            bool reduceRD = m_dSavedModeCostEip.size() ? (pu.Y().area() < 256) && (m_encBestEipCost < candCostList[numModesForFullRD - 1]) && (lastModeIsEip || (numNonEip > 1)) : false;
            if (reduceRD && m_pcEncCfg->getIntraPeriod() == 1)
            {
              rdModeList.pop_back();
              candCostList.pop_back();
              numModesForFullRD = int(rdModeList.size());
            }
          }
#endif

#if SKIP_IBC_BY_INTRATMP
          m_bestIntraSATDCost = candCostList[0];
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
          m_bestIntraSADHADCost = candCostList[numModesForFullRD - 1];
#if JVET_AH0200_INTRA_TMP_BV_REORDER
          if (isTmpModeTestd)
          {
#if JVET_AI0136_ADAPTIVE_DUAL_TREE
            if (relatedCU && !relatedCU->skipFracTmp && (tmpBestSatdCost > m_bestIntraSADHADCost * TMP_ENC_REFINE_THRESHOLD))
            {
              relatedCU->skipFracTmp = true;
            }
#else
            if (!relatedCU.skipFracTmp && (tmpBestSatdCost > m_bestIntraSADHADCost * TMP_ENC_REFINE_THRESHOLD))
            {
              relatedCU.skipFracTmp = true;
            }
#endif
          }
#endif
#if EIP
          if (isEipModeTested && m_pcEncCfg->getIntraPeriod() == 1)
          {
#if JVET_AI0136_ADAPTIVE_DUAL_TREE
            if (relatedCU && !relatedCU->skipEip && (eipBestSatdCost > m_bestIntraSADHADCost * ENC_EIP_SAD_CHK_RATE))
            {
              relatedCU->skipEip = true;
            }
#else
            if (!relatedCU.skipEip && (eipBestSatdCost > m_bestIntraSADHADCost * ENC_EIP_SAD_CHK_RATE))
            {
              relatedCU.skipEip = true;
            }
#endif
          }
#endif
#endif
#if JVET_AK0059_MDIP_ADD_RDO
          cu.mdipFlag = false;
          if (testMdip)
          {
            bool mdipIncluded = false;
            ModeInfo mdipCandidate(false, false, 0, MDIP_IDX);
            for (int j = 0; j < numModesForFullRD; j++)
            {
              mdipIncluded |= (mdipCandidate == rdModeList[j]);
            }

            const double thresholdMdip = 1.5;
            if (!mdipIncluded)
            {
              if (m_dSavedSadHadRdCostMdip < candCostList[0] * thresholdMdip)
              {
                numModesForFullRD++;
                rdModeList.push_back(mdipCandidate);
                candCostList.push_back(0);
              }
            }
          }
#endif
#if TIMDM_OBIC_OPT
          if (addRDO)
          {
            int idx = numModesForFullRD - 1;
            if (candCostList[idx] > candCostList[0] * 1.02)
            {
              numModesForFullRD--;
              rdModeList.pop_back();
              candCostList.pop_back();
            }
          }
#endif
          if (m_pcEncCfg->getFastUDIUseMPMEnabled())
          {

#if SECONDARY_MPM
            auto preds = m_intraMPM;
#else
            const int numMPMs = NUM_MOST_PROBABLE_MODES;
            unsigned  preds[numMPMs];
#endif

            pu.multiRefIdx = 0;
#if TMRL
            cu.tmrlFlag    = false;
#endif

#if SECONDARY_MPM
            int numCand = m_mpmListSize;
#if !JVET_AJ0249_NEURAL_NETWORK_BASED
              numCand = (numCand > 2) ? 2 : numCand;
#endif
#else
            const int numCand = PU::getIntraMPMs(pu, preds);
#endif

#if JVET_AJ0249_NEURAL_NETWORK_BASED
              for (int j = 0; j < (isNnIn ? ((numCand > 1) ? 1 : numCand) : ((numCand > 2) ? 2 : numCand)); j++)
#else
              for (int j = 0; j < numCand; j++)
#endif
            {
              bool     mostProbableModeIncluded = false;
              ModeInfo mostProbableMode(false, false, 0, preds[j]);

#if GDR_ENABLED
              int nn = numModesForFullRD;
              if (isEncodeGdrClean)
              {
                nn = std::min((int) numModesForFullRD, (int) rdModeList.size());
              }

              for (int i = 0; i < nn; i++)
#else
              for (int i = 0; i < numModesForFullRD; i++)
#endif
              {
                mostProbableModeIncluded |= (mostProbableMode == rdModeList[i]);
              }
#if GDR_ENABLED
              if (!isEncodeGdrClean && !mostProbableModeIncluded)
#else
              if (!mostProbableModeIncluded)
#endif
              {
                numModesForFullRD++;
                rdModeList.push_back(mostProbableMode);
                candCostList.push_back(0);
              }
            }
          }
        }
        else
        {
          THROW("Full search not supported for MIP");
        }
        if (spsIntraLfnstEnabled && mtsUsageFlag == 1)
        {
          // Store the modes to be checked with RD
          m_savedNumRdModes[lfnstIdx] = numModesForFullRD;
          std::copy_n(rdModeList.begin(), numModesForFullRD, m_savedRdModeList[lfnstIdx]);
        }
      }
      else   // mtsUsage = 2 (here we potentially reduce the number of modes that will be full-RD checked)
      {
        if ((m_pcEncCfg->getUseFastLfnst() || !cu.slice->isIntra()) && m_bestModeCostValid[lfnstIdx])
        {
          numModesForFullRD = 0;
#if JVET_W0103_INTRA_MTS
          double thresholdSkipMode = 1.0 + ((cu.lfnstIdx > 0) ? 0.1 : 0.8) * (1.4 / sqrt((double)(width * height)));
          std::vector<std::pair<ModeInfo, double>> modeInfoWithDCT2Cost(m_savedNumRdModes[0]);
          for (int i = 0; i < m_savedNumRdModes[0]; i++)
          {
            modeInfoWithDCT2Cost[i] = { m_savedRdModeList[0][i], m_modeCostStore[0][i] };
          }
          std::stable_sort(modeInfoWithDCT2Cost.begin(), modeInfoWithDCT2Cost.end(), [](const std::pair<ModeInfo, double> & l, const std::pair<ModeInfo, double> & r) {return l.second < r.second; });

          // **Reorder the modes** and skip checking the modes with much larger R-D cost than the best mode
          for (int i = 0; i < m_savedNumRdModes[0]; i++)
          {
            if (modeInfoWithDCT2Cost[i].second <= thresholdSkipMode * modeInfoWithDCT2Cost[0].second)
            {
              rdModeList.push_back(modeInfoWithDCT2Cost[i].first);
              numModesForFullRD++;
            }
          }
#else
          double thresholdSkipMode = 1.0 + ((cu.lfnstIdx > 0) ? 0.1 : 1.0) * (1.4 / sqrt((double) (width * height)));

          // Skip checking the modes with much larger R-D cost than the best mode
          for (int i = 0; i < m_savedNumRdModes[lfnstIdx]; i++)
          {
            if (m_modeCostStore[lfnstIdx][i] <= thresholdSkipMode * m_bestModeCostStore[lfnstIdx])
            {
              rdModeList.push_back(m_savedRdModeList[lfnstIdx][i]);
              numModesForFullRD++;
            }
          }
#endif
        }
        else   // this is necessary because we skip the candidates list calculation, since it was already obtained for
               // the DCT-II. Now we load it
        {
          // Restore the modes to be checked with RD
          numModesForFullRD = m_savedNumRdModes[lfnstIdx];
          rdModeList.resize(numModesForFullRD);
          std::copy_n(m_savedRdModeList[lfnstIdx], m_savedNumRdModes[lfnstIdx], rdModeList.begin());
          candCostList.resize(numModesForFullRD);
        }
      }

#if DIMD
      bool isDimdValid = cu.slice->getSPS()->getUseDimd() && cu.dimdInfo.dimdModes[0] >= 0
#if TIMDM_OBIC_OPT
        && cu.dimdInfo.dimdIsBlend
#endif
        ;
      if (isDimdValid)
      {
        cu.dimdFlag    = false;
        ModeInfo m = ModeInfo(false, false, 0, DIMD_IDX);
        rdModeList.push_back(m);
        numModesForFullRD++;
      }

      bool isObicValid = cu.slice->getSPS()->getUseDimd() && cu.slice->getSPS()->getUseObic()
                         && cu.obicInfo.obicModes[0] >= 0 && CU::isObicAvail(cu);
      if (isObicValid)
      {
        cu.obicFlag    = false;
        ModeInfo m = ModeInfo(false, false, 0, OBIC_IDX);
        rdModeList.push_back(m);
        numModesForFullRD++;
      }
#endif

#if GDR_ENABLED
      if (!isEncodeGdrClean)
#endif
      {
        CHECK(numModesForFullRD != rdModeList.size(), "Inconsistent state!");
      }
#if PDP_STORAGE
      if( !cu.lfnstIdx && !cu.mtsFlag )
      {
        std::memcpy(m_pdpIntraPredBufIP, m_pdpIntraPredBuf, sizeof(m_pdpIntraPredBufIP));
      }
      
#endif
      // after this point, don't use numModesForFullRD

      // PBINTRA fast
      if (m_pcEncCfg->getUsePbIntraFast() && !cs.slice->isIntra() && rdModeList.size() < numModesAvailable
          && !cs.slice->getDisableSATDForRD() && (mtsUsageFlag != 2 || lfnstIdx > 0))
      {
        double   pbintraRatio = (lfnstIdx > 0) ? 1.25 : PBINTRA_RATIO;
        int      maxSize      = -1;
        ModeInfo bestMipMode;
        int      bestMipIdx = -1;
        for (int idx = 0; idx < rdModeList.size(); idx++)
        {
          if (rdModeList[idx].mipFlg)
          {
            bestMipMode = rdModeList[idx];
            bestMipIdx  = idx;
            break;
          }
        }
        const int numHadCand = 3;
        for (int k = numHadCand - 1; k >= 0; k--)
        {
          if (candHadList.size() < (k + 1) || candHadList[k] > cs.interHad * pbintraRatio)
          {
            maxSize = k;
          }
        }
        if (maxSize > 0)
        {
          rdModeList.resize(std::min<size_t>(rdModeList.size(), maxSize));
          if (bestMipIdx >= 0)
          {
            if (rdModeList.size() <= bestMipIdx)
            {
              rdModeList.push_back(bestMipMode);
            }
          }
        }
        if (maxSize == 0)
        {
          cs.dist     = std::numeric_limits<Distortion>::max();
          cs.interHad = 0;

          //===== reset context models =====
          m_CABACEstimator->getCtx() = IntraLumaCtx(ctxStartIntraLuma);

          return false;
        }
      }
#if JVET_AJ0249_NEURAL_NETWORK_BASED
    if (isShapeHandledPnn)
    {
      ModeInfo currMode(false, false, 0, PNN_IDX);
      rdModeList.insert(rdModeList.begin(), currMode);
      idxShift++;
      if (cu.lfnstIdx && isAllowedMultiple(width, height))
      {
        rdModeList.insert(rdModeList.begin(), currMode);
        idxShift++;
      }
#if JVET_AH0103_LOW_DELAY_LFNST_NSPT
      if (sps.getUseIntraLfnstISlice())
#else
      if (sps.getUseLfnst())
#endif
      {
        idxPnnBackwardCompatibility = static_cast<int>(rdModeList.size());
      }
    }
#endif
    }

#if JVET_Y0142_ADAPT_INTRA_MTS
    if (spsIntraLfnstEnabled && m_modesForMts.size() == 0 && cu.mtsFlag)
    {
      //===== reset context models =====
      m_CABACEstimator->getCtx() = IntraLumaCtx(ctxStartIntraLuma);

      return false;
    }
#endif

#if TIMD
    if (PU::isTimdApplicable(*cu.firstPU))
    {
      cu.timdFlag = false;
      rdModeList.push_back( ModeInfo( false, false, 0, TIMD_IDX ) );
    }
    cu.timdMrg = 0;
    bool isTimdMrgValid = PU::canTimdMerge(*cu.firstPU) && cu.timdMrgList[0].modes[0] != INVALID_TIMD_IDX;
    if (isTimdMrgValid && !cu.mtsFlag /* No MTS loop for Timd-Mrg CUs, as they inherit transform type from their cands*/)
    {
      int iNum = std::min(NUM_TIMD_MERGE_MODES, cu.timdMrgCand);
      for (int idx = 0; idx < iNum; idx++)
      {
        if (cu.timdMrgList[idx].modes[0] != INVALID_TIMD_IDX)
        {
          ModeInfo m = ModeInfo( false, false, 0, TIMDM_IDX + idx );
          rdModeList.push_back(m);
        }
      }
    }
#endif
    if (testBDPCM && !isSecondColorSpace)
    {
      for (int i = 0; i < NUM_BDPCM_MODES; i++)
      {
        rdModeList.push_back(ModeInfo(false, false, 0, BDPCM_IDX + i));
      }
    }

    //===== check modes (using r-d costs) =====
    ModeInfo       bestPuMode;
    BdpcmMode      bestBDPCMMode    = BdpcmMode::NONE;
    double         bestCostNonBDPCM = MAX_DOUBLE;

    CodingStructure *csTemp = m_pTempCS[gp_sizeIdxInfo->idxFrom( cu.lwidth() )][gp_sizeIdxInfo->idxFrom( cu.lheight() )];
    CodingStructure *csBest = m_pBestCS[gp_sizeIdxInfo->idxFrom( cu.lwidth() )][gp_sizeIdxInfo->idxFrom( cu.lheight() )];

    csTemp->slice = cs.slice;
    csBest->slice = cs.slice;
    csTemp->initStructData();
    csBest->initStructData();
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    csTemp->picture = cs.picture;
    csBest->picture = cs.picture;
#endif

    // just to be sure
    numModesForFullRD = (int) rdModeList.size();

    int bestLfnstIdx = cu.lfnstIdx;
#if JVET_AJ0249_NEURAL_NETWORK_BASED
    double costRdPnn = MAX_DOUBLE;
    bool isFirstScanned = true;
#endif

    for (int mode = 0; mode < rdModeList.size(); mode++)
    {
#if JVET_AJ0249_NEURAL_NETWORK_BASED
      const int idxInModeCostStore = mode - idxShift;
#if JVET_W0103_INTRA_MTS
#if JVET_AH0103_LOW_DELAY_LFNST_NSPT
      if (sps.getUseIntraLfnstISlice() && isShapeHandledPnn && mode == idxPnnBackwardCompatibility && m_globalBestCostStore > costRdPnn)
#else
      if (sps.getUseLfnst() && isShapeHandledPnn && mode == idxPnnBackwardCompatibility && m_globalBestCostStore > costRdPnn)
#endif
      {
        m_globalBestCostStore = costRdPnn;
      }
#endif
#endif
      // set CU/PU to luma prediction mode
      ModeInfo orgMode = rdModeList[mode];

      if (sps.getUseColorTrans() && !m_pcEncCfg->getRGBFormatFlag() && isSecondColorSpace && mode)
      {
        continue;
      }
#if INTRA_TMP
      cu.tmpFlag = orgMode.tmpFlag;
#if INTRA_OBMC
      cu.obmcFlag = enableOBMC;
#endif
#if JVET_AD0086_ENHANCED_INTRA_TMP
      cu.tmpIdx = orgMode.tmpIdx;
      cu.tmpFusionFlag = orgMode.tmpFusionFlag;
      cu.tmpFlmFlag = orgMode.tmpFlmFlag;
#if JVET_AG0136_INTRA_TMP_LIC
      cu.tmpLicFlag = orgMode.tmpLicFlag;
      cu.ibcLicFlag = orgMode.tmpLicFlag;
#endif
      if (cu.tmpFlag)
      {
        cu.tmpIsSubPel = orgMode.tmpIsSubPel;
        cu.tmpSubPelIdx = orgMode.tmpSubPelIdx;
#if JVET_AH0200_INTRA_TMP_BV_REORDER
        cu.tmpFracIdx = orgMode.tmpFracIdx;
#endif
      }
#if JVET_AH0200_INTRA_TMP_BV_REORDER
      else
      {
        cu.tmpFracIdx = -1;
    }
#endif
#endif
#if JVET_W0103_INTRA_MTS
#if !JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST
      if (cu.tmpFlag && cu.mtsFlag) continue;
#endif
#endif
#endif
      cu.mipFlag                     = orgMode.mipFlg;
      pu.mipTransposedFlag           = orgMode.mipTrFlg;
      pu.multiRefIdx                 = orgMode.mRefId;

      cu.bdpcmMode = BdpcmMode::NONE;
      if (orgMode.modeId >= BDPCM_IDX && orgMode.modeId < BDPCM_IDX + NUM_BDPCM_MODES)
      {
        cu.bdpcmMode = BdpcmMode(orgMode.modeId - BDPCM_IDX + 1);
        orgMode = ModeInfo(false, false, 0, cu.bdpcmMode == BdpcmMode::VER ? VER_IDX : HOR_IDX);
      }
      if (isSecondColorSpace && m_savedBDPCMModeFirstColorSpace[m_savedRdModeIdx][mode] != BdpcmMode::NONE)
      {
        // @NOTE: This will likely need revisiting, particularly regarding the interaction
        //        with intra prediction caching.  At the time of writing, though, the ACT
        //        is broken for other reasons and it is not possible to test any changes.
        cu.bdpcmMode = m_savedBDPCMModeFirstColorSpace[m_savedRdModeIdx][mode];
      }

      pu.intraDir[ChannelType::LUMA] = orgMode.modeId;
#if EIP
      cu.eipFlag = (mode >= 0) && (orgMode.modeId >= EIP_IDX) && (orgMode.modeId < EIP_IDX + std::max(NUM_DERIVED_EIP, MAX_MERGE_EIP));
      if (cu.eipFlag)
      {
        if (m_skipEipLfnstMtsPass)
        {
          cu.eipFlag = false;
          CHECK(!cu.lfnstIdx && !cu.mtsFlag, "invalid logic");
          continue;
        }
        cu.eipMerge = orgMode.mipTrFlg;
        pu.intraDir[ChannelType::LUMA] = orgMode.modeId - EIP_IDX;
        cu.eipModel = cu.eipMerge ? m_eipMergeModel[pu.intraDir[ChannelType::LUMA]] : m_eipModel[pu.intraDir[ChannelType::LUMA]];
        cu.eipMmFlag = (!cu.eipMerge) && (pu.intraDir[ChannelType::LUMA] >= m_numSigEip);
        if(cu.eipMmFlag)
        {
          pu.intraDir[ChannelType::LUMA] -= m_numSigEip;
        }
        if (cu.eipModel.eipDimdMode == -1)
        {
          fillEipDimdModes(cu);
        }
#if JVET_AI0050_INTER_MTSS
        cu.dimdDerivedIntraDir2nd = cu.eipModel.eipDimdMode2nd;
#endif
      }
#endif
#if JVET_AC0105_DIRECTIONAL_PLANAR
      cu.plIdx = PlanarMode::PLANAR;
      if (orgMode.modeId == PL_HOR_IDX)
      {
        pu.intraDir[ChannelType::LUMA] = PLANAR_IDX;
        cu.plIdx = PlanarMode::PLANAR_HOR;
      }
      if (orgMode.modeId == PL_VER_IDX)
      {
        pu.intraDir[ChannelType::LUMA] = PLANAR_IDX;
        cu.plIdx = PlanarMode::PLANAR_VER;
      }
#endif
#if JVET_AK0059_MDIP
      cu.mdipFlag = false;
      if (orgMode.modeId == MDIP_IDX)
      {
        cu.mdipFlag = true;
        pu.intraDir[ChannelType::LUMA] = cu.mdipMode;
      }
#endif
#if DIMD
      cu.dimdFlag = false;
      if (orgMode.modeId == DIMD_IDX)
      {
        if (m_skipDimdLfnstMtsPass)
        {
          continue;
        }
        pu.intraDir[ChannelType::LUMA] = cu.dimdInfo.dimdModes[0];
        cu.dimdFlag = true;
      }
      cu.obicFlag = false;
      if (orgMode.modeId == OBIC_IDX)
      {
        if (m_skipObicLfnstMtsPass)
        {
          continue;
        }
        pu.intraDir[ChannelType::LUMA] = cu.obicInfo.obicModes[0];
        cu.dimdFlag = true;
        cu.obicFlag = true;
      }
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
      if (mode >= 0 && orgMode.modeId == PNN_IDX && m_skipNnLfnstMtsPass)
      {
        continue;
      }
#endif
#if TIMD
      cu.timdFlag = false;
      if (orgMode.modeId == TIMD_IDX)
      {
        if (m_skipTimdLfnstMtsPass)
        {
          continue;
        }
        pu.intraDir[ChannelType::LUMA] = cu.timdInfo.modes[0];
        cu.timdFlag = true;
      }
      cu.timdMrg = 0;
      if( orgMode.modeId >= TIMDM_IDX  && orgMode.modeId < TIMDM_IDX + NUM_TIMD_MERGE_MODES + 1)
      {
        if (m_skipTimdMergeLfnstPass)
        {
          continue;
        }
        cu.timdMrg = orgMode.modeId - TIMDM_IDX + 1;
        cu.timdFlag = true;
        pu.intraDir[ChannelType::LUMA] = cu.timdMrgList[orgMode.modeId - TIMDM_IDX].modes[0];
        pu.multiRefIdx = orgMode.mRefId;
      }
#endif
#if SGPM
      cu.sgpmFlag = false;
      if (orgMode.modeId >= SGPM_IDX && orgMode.modeId < SGPM_IDX + SGPM_NUM)
      {
        if (m_skipSgpmLfnstMtsPass)
        {
          CHECK(!cu.lfnstIdx && !cu.mtsFlag, "invalid logic");
          continue;
        }
        cu.sgpmFlag = true;
        cu.sgpmIdx = orgMode.modeId - SGPM_IDX;
#if JVET_AG0152_SGPM_ITMP_IBC
        pu.intraDir[ChannelType::LUMA] = cu.sgpmList[cu.sgpmIdx].mode0  >= SGPM_BV_START_IDX ? 0 : cu.sgpmList[cu.sgpmIdx].mode0;
        pu.intraDir1[ChannelType::LUMA] = cu.sgpmList[cu.sgpmIdx].mode1  >= SGPM_BV_START_IDX ? 0 : cu.sgpmList[cu.sgpmIdx].mode1;
#else
        pu.intraDir[ChannelType::LUMA] = cu.sgpmList[cu.sgpmIdx].mode0;
        pu.intraDir1[ChannelType::LUMA] = cu.sgpmList[cu.sgpmIdx].mode1;

#endif
      }
#endif
#if TMRL
      cu.tmrlFlag = false;
      if (orgMode.mRefId >= MAX_REF_LINE_IDX)
      {
        int tmrlListIdx = orgMode.mRefId - MAX_REF_LINE_IDX;
        cu.tmrlListIdx = tmrlListIdx;
        pu.multiRefIdx = m_tmrlList[tmrlListIdx].multiRefIdx;
        pu.intraDir[ChannelType::LUMA] = m_tmrlList[tmrlListIdx].intraDir;
        cu.tmrlFlag = true;
      }
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
      if (pu.intraDir[ChannelType::LUMA] == PNN_IDX && cu.lfnstIdx && isAllowedMultiple(width, height))
      {
        if (isFirstScanned)
        {
          cu.lfnstSecFlag = false;
          isFirstScanned = false;
        }
        else
        {
          cu.lfnstSecFlag = true;
        }
      }
      else
      {
        cu.lfnstSecFlag = false;
      }
#endif
      CHECK(cu.mipFlag && pu.multiRefIdx, "Error: combination of MIP and MRL not supported");
      CHECK(pu.multiRefIdx && (pu.intraDir[ChannelType::LUMA] == PLANAR_IDX),
            "Error: combination of MRL and Planar mode not supported");
#if INTRA_TMP
      CHECK( cu.mipFlag && cu.tmpFlag, "Error: combination of MIP and TPM not supported" );
      CHECK( cu.tmpFlag && pu.multiRefIdx, "Error: combination of TPM and MRL not supported" );
#endif
      pu.intraDir[ChannelType::CHROMA] = cu.colorTransform ? DM_CHROMA_IDX : pu.intraDir[ChannelType::CHROMA];
#if JVET_Y0142_ADAPT_INTRA_MTS
      if (cu.mtsFlag)
      {
        int mtsModeIdx = -1;
        for (int i = 0; i < m_modesForMts.size(); i++)
        {
          if (orgMode == m_modesForMts[i])
          {
            mtsModeIdx = i;
            break;
          }
        }
        if (mtsModeIdx == -1)
        {
          mtsModeIdx = 0;
        }
        CHECK(mtsModeIdx == -1, "mtsModeIdx==-1");
        m_coeffAbsSumDCT2 = (m_modesForMts.size() == 0) ? 10 : m_modesCoeffAbsSumDCT2[mtsModeIdx];
      }
#endif

      // set context models
      m_CABACEstimator->getCtx() = ctxStart;

      // determine residual for partition
      cs.initSubStructure( *csTemp, partitioner.chType, cs.area, true );

      bool tmpValidReturn = false;
      {
        if (cu.colorTransform)
        {
          tmpValidReturn = xRecurIntraCodingACTQT(*csTemp, partitioner, mtsCheckRangeFlag, mtsFirstCheckId, mtsLastCheckId, moreProbMtsIdxFirst);
        }
        else
        {
          tmpValidReturn = xRecurIntraCodingLumaQT(*csTemp, partitioner, orgMode, mtsCheckRangeFlag, mtsFirstCheckId, mtsLastCheckId, moreProbMtsIdxFirst
#if JVET_AG0136_INTRA_TMP_LIC
            , pcInterPred
#endif
          );
        }
      }
      validReturn |= tmpValidReturn;

#if JVET_Y0142_ADAPT_INTRA_MTS
      if (!cu.mtsFlag && !lfnstIdx)
      {
        m_modesForMts.push_back(orgMode);
        m_modesCoeffAbsSumDCT2.push_back(m_coeffAbsSumDCT2);
      }
#endif

      if (spsIntraLfnstEnabled && mtsUsageFlag == 1
#if TIMD
          && !cu.timdFlag
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED 
        && /*(isNnIn ? !(cu.dimd && !cu.obicFlag) : true) && */ cu.firstPU->intraDir[ChannelType::LUMA] != PNN_IDX
#endif
      )
      {
#if JVET_AJ0249_NEURAL_NETWORK_BASED
        m_modeCostStore[lfnstIdx][idxInModeCostStore] = tmpValidReturn ? csTemp->cost : (MAX_DOUBLE / 2.0);
#else
        m_modeCostStore[lfnstIdx][mode] = tmpValidReturn ? csTemp->cost : (MAX_DOUBLE / 2.0); //(MAX_DOUBLE / 2.0) ??
#endif
      }
      DTRACE(g_trace_ctx, D_INTRA_COST, "IntraCost T [x=%d,y=%d,w=%d,h=%d] %f (%d,%d,%d,%d,%d) \n", cu.blocks[0].x,
        cu.blocks[0].y, (int)width, (int)height, csTemp->cost, orgMode.modeId, pu.multiRefIdx,
        cu.mipFlag, cu.lfnstIdx, cu.mtsFlag);
#if JVET_AJ0249_NEURAL_NETWORK_BASED
    if (orgMode.modeId == PNN_IDX)
    {
      cu.indicesRepresentationPnn[COMPONENT_Y] = m_indicesRepresentationPnn[COMPONENT_Y];
    }
#endif
      if( tmpValidReturn )
      {
        if (isFirstColorSpace)
        {
          if (m_pcEncCfg->getRGBFormatFlag())
          {
            sortRdModeListFirstColorSpace(
              orgMode, csTemp->cost, cu.bdpcmMode, m_savedRdModeFirstColorSpace[m_savedRdModeIdx],
              m_savedRdCostFirstColorSpace[m_savedRdModeIdx], m_savedBDPCMModeFirstColorSpace[m_savedRdModeIdx],
              m_numSavedRdModeFirstColorSpace[m_savedRdModeIdx]);
          }
        }
#if DIMD || TIMD || SGPM
        if (true
#if DIMD
         && !cu.dimdFlag
#endif
#if TIMD
         && !cu.timdFlag
#endif
        )
        {
          if (csTemp->cost < regAngCost)
          {
            regAngCost = csTemp->cost;
          }
        }
#endif

#if DIMD
        if (setSkipDimdControl && cu.dimdFlag)
        {
          if (cu.obicFlag)
          {
            if (csTemp->cost < obicAngCost)
            {
              obicAngCost = csTemp->cost;
            }
          }
          else
          {
            if (csTemp->cost < dimdAngCost)
            {
              dimdAngCost = csTemp->cost;
            }
          }
        }
#endif

#if TIMD
        if (setSkipTimdControl && cu.timdFlag)
        {
          if (cu.timdMrg)
          {
            if (csTemp->cost < timdMergeAngCost[cu.timdMrg - 1])
            {
              timdMergeAngCost[cu.timdMrg - 1] = csTemp->cost;
            }
          }
          else
          {
            if (csTemp->cost < timdAngCost)
            {
              timdAngCost = csTemp->cost;
            }
          }
        }
#endif
#if SGPM
        if (setSkipSgpmControl && cu.sgpmFlag)
        {
          if (csTemp->cost < sgpmCost)
          {
            sgpmCost = csTemp->cost;
          }
        }
#endif
#if EIP
        if (setSkipEipControl)
        {
          if (cu.eipFlag && (csTemp->cost < eipCost))
          {
            eipCost = csTemp->cost;
          }
        }
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
        if (setSkipNnControl)
        {
          if (cu.firstPU->intraDir[ChannelType::LUMA] == PNN_IDX)
          {
            if (csTemp->cost < nnAngCost)
            {
              nnAngCost = csTemp->cost;
            }
          }
          else
          {
              if (csTemp->cost < regAngCostSupp)
              {
                regAngCostSupp = csTemp->cost;
              }
          }
        }
#if JVET_AH0103_LOW_DELAY_LFNST_NSPT
        if (sps.getUseIntraLfnstISlice())
#else
        if (sps.getUseLfnst())
#endif
        {
          if (orgMode.modeId == PNN_IDX)
          {
            costRdPnn = csTemp->cost;
          }
#if JVET_W0103_INTRA_MTS && JVET_AH0103_LOW_DELAY_LFNST_NSPT
          if (orgMode.modeId != PNN_IDX && m_globalBestCostStore > csTemp->cost)
          {
            m_globalBestCostStore = csTemp->cost;
            m_globalBestCostValid = true;
          }
#endif
        }
#endif
        // check r-d cost
        if( csTemp->cost < csBest->cost )
        {
          std::swap( csTemp, csBest );

          bestPuMode    = orgMode;
          bestBDPCMMode = cu.bdpcmMode;
#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST 
          if (cu.tmpFlag)
          {
            CodingUnit* curCu = csBest->getCU(partitioner.currArea().lumaPos(), partitioner.chType);
            intraTmpDimdMode = curCu->intraTmpDimdMode;
#if INTRA_OBMC
#if JVET_AG0136_INTRA_TMP_LIC
            bestTmpLicParam[0] = curCu->licScale[0][COMPONENT_Y];
            bestTmpLicParam[1] = curCu->licOffset[0][COMPONENT_Y];
#endif
            pu.interDir = 1;             // use list 0 for IBC mode
            pu.refIdx[REF_PIC_LIST_0] = IBC_REF_IDX;
            pu.mv[0] = csBest->pus[0]->mv[0];
            pu.bv = csBest->pus[0]->bv;
#endif
          }
#endif 
#if JVET_AC0105_DIRECTIONAL_PLANAR
          bestPlMode    = cu.plIdx;
#endif
#if DIMD
          bestDimdMode = cu.dimdFlag;
          bestObicMode = cu.obicFlag;
#endif
#if JVET_AK0059_MDIP
          bestMdipMode = cu.mdipFlag;
#endif
#if TIMD
          bestTimdMode = cu.timdFlag;
          bestTimdMrgMode = cu.timdMrg;
          if (cu.timdFlag && !cu.timdMrg)
          {
            m_pcTrQuant->getTrTypes(*csBest->cus[0]->firstTU, COMPONENT_Y, bestTimdTrType[0], bestTimdTrType[1]);
          }
#endif
#if SGPM
          bestSgpmMode = cu.sgpmFlag;
          bestSgpmIdx = cu.sgpmIdx;
#if RSGPM
          if (cu.sgpmFlag && PU::isRegressionSgpm(*cu.firstPU))
          {
            CodingUnit* curCu = csBest->getCU(partitioner.currArea().lumaPos(), partitioner.chType);
            bestSgpmDimd = curCu->sgpmDimdMode;
          }
#endif
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
          CodingUnit* curCu = csBest->getCU(partitioner.currArea().lumaPos(), partitioner.chType);
          bestSgpmDimd2nd = curCu->dimdDerivedIntraDir2nd;
#endif
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
          bestLfnstSecFlag = cu.lfnstSecFlag;
#endif
#if JVET_AH0103_LOW_DELAY_LFNST_NSPT
          if (sps.getUseIntraLfnstISlice() && mtsUsageFlag == 1)
#else
          if (sps.getUseLfnst() && mtsUsageFlag == 1)
#endif
          {
            m_bestModeCostStore[ lfnstIdx ] = csBest->cost; //cs.cost;
            m_bestModeCostValid[ lfnstIdx ] = true;
          }
#if JVET_W0103_INTRA_MTS && !JVET_AJ0249_NEURAL_NETWORK_BASED
#if JVET_AH0103_LOW_DELAY_LFNST_NSPT
          if (sps.getUseIntraLfnstISlice() && m_globalBestCostStore > csBest->cost)
#else
          if (sps.getUseLfnst() && m_globalBestCostStore > csBest->cost)
#endif
          {
            m_globalBestCostStore = csBest->cost;
            m_globalBestCostValid = true;
          }
#endif
          if( csBest->cost < bestCurrentCost )
          {
            bestCurrentCost = csBest->cost;
          }
        }
        if (cu.bdpcmMode == BdpcmMode::NONE && csBest->cost < bestCostNonBDPCM)
        {
          bestCostNonBDPCM = csBest->cost;
        }
      }

      csTemp->releaseIntermediateData();
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      if( m_pcEncCfg->getFastLocalDualTreeMode() )
      {
        if( cu.isConsIntra() && !cu.slice->isIntra() && csBest->cost != MAX_DOUBLE && costInterCU != COST_UNKNOWN )
        {
          if( m_pcEncCfg->getFastLocalDualTreeMode() == 2 )
          {
            //Note: only try one intra mode, which is especially useful to reduce EncT for LDB case (around 4%)
            break;
          }
          else
          {
            if( csBest->cost > costInterCU * 1.5 )
            {
              break;
            }
          }
        }
      }
      if (sps.getUseColorTrans() && !CS::isDualITree(cs))
      {
        if ((m_pcEncCfg->getRGBFormatFlag() && !cu.colorTransform) && csBest->cost != MAX_DOUBLE && bestCS->cost != MAX_DOUBLE )
        {
          if (csBest->cost > bestCS->cost)
          {
            break;
          }
        }
      }
#endif
    } // Mode loop

#if DIMD
    if (setSkipDimdControl)
    {
      if (regAngCost != MAX_DOUBLE && dimdAngCost != MAX_DOUBLE && regAngCost * 1.5 < dimdAngCost)
      {
        m_skipDimdLfnstMtsPass = true;
      }
      if (regAngCost != MAX_DOUBLE && obicAngCost != MAX_DOUBLE && regAngCost * 1.5 < obicAngCost)
      {
        m_skipObicLfnstMtsPass = true;
      }
    }
#endif

#if TIMD
    if (setSkipTimdControl)
    {
      if (regAngCost != MAX_DOUBLE && timdAngCost != MAX_DOUBLE && regAngCost * 1.3 < timdAngCost)
      {
        m_skipTimdLfnstMtsPass = true;
      }
      for (int i = 0; i < NUM_TIMD_MERGE_MODES; i++)
      {
        if (timdMergeAngCost[i] != MAX_DOUBLE && (regAngCost * 1.3 < timdMergeAngCost[i] || timdAngCost * 1.3 < timdMergeAngCost[i]))
        {
          m_skipTimdMergeLfnstPass = true;
        }
        if (timdMergeAngCost[i] != MAX_DOUBLE && timdAngCost != MAX_DOUBLE && timdMergeAngCost[i] * 2 < timdAngCost)
        {
          m_skipTimdLfnstMtsPass = true;
        }
      }
    }
#endif
#if SGPM
    if (setSkipSgpmControl)
    {
      if (regAngCost != MAX_DOUBLE && sgpmCost != MAX_DOUBLE && regAngCost * 1.2 < sgpmCost)
      {
        m_skipSgpmLfnstMtsPass = true;
      }
    }
#endif
#if EIP
    if (setSkipEipControl)
    {
      if(regAngCost != MAX_DOUBLE && eipCost != MAX_DOUBLE && regAngCost * EIP_LNFST_MTS_RATE < eipCost)
      {
        m_skipEipLfnstMtsPass = true;
      }
    }
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
    if (setSkipNnControl && regAngCostSupp != MAX_DOUBLE && nnAngCost != MAX_DOUBLE && regAngCostSupp * 1.5 < nnAngCost)
    {
      m_skipNnLfnstMtsPass = true;
    }
#endif
    cu.lfnstIdx = bestLfnstIdx;

    if( validReturn )
    {
      if (cu.colorTransform)
      {
        cs.useSubStructure(*csBest, partitioner.chType, pu, true, true, KEEP_PRED_AND_RESI_SIGNALS, KEEP_PRED_AND_RESI_SIGNALS, true);
      }
      else
      {
        cs.useSubStructure(*csBest, partitioner.chType, pu.singleChan(ChannelType::LUMA), true, true,
                           KEEP_PRED_AND_RESI_SIGNALS, KEEP_PRED_AND_RESI_SIGNALS, true);
      }
    }
#if INTRA_TMP
    if (bestPuMode.tmpFlag)
    {
      pu.interDir               = 1;             // use list 0 for IBC mode
      pu.refIdx[REF_PIC_LIST_0] = IBC_REF_IDX;   // last idx in the list
      pu.mv[0]                  = csBest->pus[0]->mv[0];
      pu.bv                     = csBest->pus[0]->bv;
    }
#endif
    csBest->releaseIntermediateData();
    if( validReturn )
    {
      //=== update PU data ====
#if INTRA_TMP
      cu.tmpFlag = bestPuMode.tmpFlag;
#if INTRA_OBMC
      cu.obmcFlag = enableOBMC;
#endif
#if JVET_AD0086_ENHANCED_INTRA_TMP
      cu.tmpIdx        = bestPuMode.tmpIdx;
      cu.tmpFusionFlag = bestPuMode.tmpFusionFlag;
      cu.tmpFlmFlag    = bestPuMode.tmpFlmFlag;
#if JVET_AG0136_INTRA_TMP_LIC
      cu.tmpLicFlag    = bestPuMode.tmpLicFlag;
      cu.ibcLicFlag    = bestPuMode.tmpLicFlag;
#if INTRA_OBMC
      cu.licScale [REF_PIC_LIST_0][COMPONENT_Y] = cu.tmpLicFlag ? bestTmpLicParam[0] : LIC_BASE_SCALE;
      cu.licOffset[REF_PIC_LIST_0][COMPONENT_Y] = cu.tmpLicFlag ? bestTmpLicParam[1] : 0;
#endif
#endif
      cu.tmpIsSubPel   = bestPuMode.tmpIsSubPel;
      cu.tmpSubPelIdx  = bestPuMode.tmpSubPelIdx;
#if JVET_AH0200_INTRA_TMP_BV_REORDER
      cu.tmpFracIdx = bestPuMode.tmpFracIdx;
#endif
#endif
#endif
      cu.mipFlag                     = bestPuMode.mipFlg;
      pu.mipTransposedFlag           = bestPuMode.mipTrFlg;
      pu.multiRefIdx                 = bestPuMode.mRefId;
      pu.intraDir[ChannelType::LUMA] = bestPuMode.modeId;
#if JVET_AC0105_DIRECTIONAL_PLANAR
      cu.plIdx                       = bestPlMode;
      if (cu.plIdx > PlanarMode::PLANAR)
      {
        pu.intraDir[ChannelType::LUMA] = PLANAR_IDX;
      }
#endif
#if JVET_AK0059_MDIP
      cu.mdipFlag = bestMdipMode;
      if (cu.mdipFlag)
      {
        pu.intraDir[ChannelType::LUMA] = cu.mdipMode;
      }
#endif
#if DIMD
      cu.dimdFlag = bestDimdMode;
      cu.obicFlag = bestObicMode;
      if (cu.dimdFlag && !cu.obicFlag)
      {
        pu.intraDir[ChannelType::LUMA] = cu.dimdInfo.dimdModes[0];
        CHECK(pu.multiRefIdx > 0, "use of DIMD");
      }
      if (cu.obicFlag)
      {
        pu.intraDir[ChannelType::LUMA] = cu.obicInfo.obicModes[0];
        CHECK(pu.multiRefIdx > 0, "use of OBIC");
      }
#endif
      cu.bdpcmMode = bestBDPCMMode;
#if JVET_AJ0249_NEURAL_NETWORK_BASED
      cu.lfnstSecFlag = bestLfnstSecFlag;
#endif
#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST 
      if (cu.tmpFlag)
      {
        cu.intraTmpDimdMode = intraTmpDimdMode;
      }
#endif
      if (cu.colorTransform)
      {
        CHECK(pu.intraDir[ChannelType::CHROMA] != DM_CHROMA_IDX,
              "chroma should use DM mode for adaptive color transform");
      }
#if TIMD
      cu.timdFlag = bestTimdMode;
      cu.timdMrg = bestTimdMrgMode;
      if (cu.timdFlag)
      {
        pu.intraDir[ChannelType::LUMA] = cu.timdInfo.modes[0];
        if (!cu.timdMrg)
        {
          cu.timdInfo.trType[0] = bestTimdTrType[0];
          cu.timdInfo.trType[1] = bestTimdTrType[1];
        }
      }
      if (cu.timdMrg)
      {
        CHECKD(!cu.timdFlag, "cu.timdFlag should always be true for TIMD-merge CUs");
        pu.intraDir[ChannelType::LUMA] = cu.timdMrgList[cu.timdMrg - 1].modes[0];
      }
#endif
#if SGPM
      cu.sgpmFlag = bestSgpmMode;
      cu.sgpmIdx = bestSgpmIdx;
#if RSGPM || JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
      cu.sgpmDimdMode = bestSgpmDimd;
#endif
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
      cu.dimdDerivedIntraDir2nd = bestSgpmDimd2nd;
#endif
      if (cu.sgpmFlag)
      {
#if JVET_AG0152_SGPM_ITMP_IBC
        pu.intraDir[ChannelType::LUMA] = cu.sgpmList[cu.sgpmIdx].mode0  >= SGPM_BV_START_IDX ? 0 : cu.sgpmList[cu.sgpmIdx].mode0;
        pu.intraDir1[ChannelType::LUMA] = cu.sgpmList[cu.sgpmIdx].mode1  >= SGPM_BV_START_IDX ? 0 : cu.sgpmList[cu.sgpmIdx].mode1;
#else
        pu.intraDir[ChannelType::LUMA] = cu.sgpmList[cu.sgpmIdx].mode0;
        pu.intraDir1[ChannelType::LUMA] = cu.sgpmList[cu.sgpmIdx].mode1;
#endif
      }
#endif
#if TMRL
      cu.tmrlFlag = bestPuMode.mRefId >= MAX_REF_LINE_IDX;
      if(cu.tmrlFlag)
      {
        int tmrlListIdx = bestPuMode.mRefId - MAX_REF_LINE_IDX;
        cu.tmrlListIdx = tmrlListIdx;
        pu.multiRefIdx = m_tmrlList[tmrlListIdx].multiRefIdx;
        pu.intraDir[ChannelType::LUMA] = m_tmrlList[tmrlListIdx].intraDir;
      }
#endif
#if EIP
      cu.eipFlag = (bestPuMode.modeId >= EIP_IDX) && (bestPuMode.modeId < EIP_IDX + std::max(NUM_DERIVED_EIP, MAX_MERGE_EIP));
      if (cu.eipFlag)
      {
        cu.eipMerge = bestPuMode.mipTrFlg;
        pu.intraDir[ChannelType::LUMA] = bestPuMode.modeId - EIP_IDX;
        cu.eipModel = cu.eipMerge ? m_eipMergeModel[pu.intraDir[ChannelType::LUMA]] : m_eipModel[pu.intraDir[ChannelType::LUMA]];
        cu.eipMmFlag = (!cu.eipMerge) && (pu.intraDir[ChannelType::LUMA] >= m_numSigEip);
        if(cu.eipMmFlag)
        {
          pu.intraDir[ChannelType::LUMA] -= m_numSigEip;
        }
        if (cu.eipModel.eipDimdMode == -1)
        {
          fillEipDimdModes(cu);
        }
#if JVET_AI0050_INTER_MTSS
        cu.dimdDerivedIntraDir2nd = cu.eipModel.eipDimdMode2nd;
#endif
      }
#endif
    }
  }

  //===== reset context models =====
  m_CABACEstimator->getCtx() = ctxStart;

  return validReturn;
}

#if JVET_AD0120_LBCCP
void IntraSearch::fillLbccpCandList(PredictionUnit pu, const TempCtx& ctxStartIntraChroma, const PelUnitBuf& lbccpBuf, int &lbccpCandIdx, std::vector<LbCcpModeInfo> &miLbccpList)
{
  const double  sqrtLambdaForFirstPass = m_pcRdCost->getMotionLambda() * FRAC_BITS_SCALE;

  int64_t          sad = 0, sadCb = 0, satdCb = 0, sadCr = 0, satdCr = 0;
  CodingStructure &cs = *(pu.cs);
  DistParam        distParamSadCb, distParamSatdCb;
  DistParam        distParamSadCr, distParamSatdCr;
  m_pcRdCost->setDistParam(distParamSadCb, cs.getOrgBuf(pu.Cb()), lbccpBuf.Cb(), pu.cs->sps->getBitDepth(ChannelType::CHROMA), COMPONENT_Cb, false);
  m_pcRdCost->setDistParam(distParamSatdCb, cs.getOrgBuf(pu.Cb()), lbccpBuf.Cb(), pu.cs->sps->getBitDepth(ChannelType::CHROMA), COMPONENT_Cb, true);
  m_pcRdCost->setDistParam(distParamSadCr, cs.getOrgBuf(pu.Cr()), lbccpBuf.Cr(),  pu.cs->sps->getBitDepth(ChannelType::CHROMA), COMPONENT_Cr, false);
  m_pcRdCost->setDistParam(distParamSatdCr, cs.getOrgBuf(pu.Cr()), lbccpBuf.Cr(), pu.cs->sps->getBitDepth(ChannelType::CHROMA), COMPONENT_Cr, true);
  distParamSadCb.applyWeight  = false;
  distParamSatdCb.applyWeight = false;
  distParamSadCr.applyWeight  = false;
  distParamSatdCr.applyWeight = false;

  sadCb  = distParamSadCb.distFunc(distParamSadCb) * 2;
  satdCb = distParamSatdCb.distFunc(distParamSatdCb);
  sad    = std::min(sadCb, satdCb);
  sadCr  = distParamSadCr.distFunc(distParamSadCr) * 2;
  satdCr = distParamSatdCr.distFunc(distParamSatdCr);
  sad += std::min(sadCr, satdCr);

  m_CABACEstimator->getCtx() = IntraChromaCtx( ctxStartIntraChroma );
  uint64_t fracModeBits      = xFracModeBitsIntra(pu, MMLM_CHROMA_IDX, ChannelType::CHROMA);
  double   cost              = (double) sad + (double) fracModeBits * sqrtLambdaForFirstPass;

  int cccmFlag = 0, cccmNoSubFlag = 0, cccmMultiFilterIdx = 0;
  cccmFlag               = pu.cccmFlag;
  cccmNoSubFlag          = pu.cccmNoSubFlag;
  cccmMultiFilterIdx     = pu.cccmMultiFilterIdx;
  miLbccpList.push_back({ lbccpCandIdx, cccmFlag, cccmNoSubFlag, cccmMultiFilterIdx, 
#if TMRL_CHROMA
                          0,
#endif
                          cost });
  lbccpCandIdx++;
}
#endif

#if JVET_AA0126_GLM
void IntraSearch::estGlmPred( PredictionUnit& pu, const TempCtx& ctxStartIntraChroma, std::vector<ChromaIntraPredictionModeInfo>& chromaIntraModeList, int* satdGlmIdcBest )
{
  if( !PU::isLMCModeEnabled( pu, LM_CHROMA_IDX ) || pu.cu->slice->getDisableLmChromaCheck() || !PU::hasGlmFlag( pu, LM_CHROMA_IDX ) )
  {
    return;
  }

  const double sqrtLambdaForFirstPass = m_pcRdCost->getMotionLambda() * FRAC_BITS_SCALE;

  int64_t satdGlmCosts[ NUM_CHROMA_MODE ] = { 0 };

  xGlmSetLumaRefValue( pu, pu.Cb() );
  // Generate all GLM templates at encoder
  xGetLumaRecPixelsGlmAll( pu, pu.Cb() );
  int numAvailGlmModes = 0;

#if MMLM
  for( int mode = LM_CHROMA_IDX; mode <= MMLM_T_IDX; mode++ )
#else
  for( int mode = LM_CHROMA_IDX; mode <= MDLM_T_IDX; mode++ )
#endif
  {
    satdGlmIdcBest[ mode - LM_CHROMA_IDX ] = 0;
    if( PU::hasGlmFlag( pu, mode ) )
    {
      ComponentID       compID = COMPONENT_Cb;
      int64_t         satdBest = 0;
      int& idcsBest = satdGlmIdcBest[ mode - LM_CHROMA_IDX ];

      pu.intraDir[ ChannelType::CHROMA ] = mode;
      pu.glmIdc = 0;

#if JVET_AD0188_CCP_MERGE
      pu.curCand = {};
#endif
      xFindBestGlmIdcSATD( pu, compID, idcsBest, satdBest );

      satdGlmCosts[ mode - LM_CHROMA_IDX ] += satdBest; // Summing up Cb and Cr cost

      if( idcsBest == 0 )
      {
        break;
      }
#if INTRA_CHROMA_ENCODER_OPT
      if( idcsBest > 0 )
      {
        numAvailGlmModes++;
        pu.glmIdc = satdGlmIdcBest[ mode - LM_CHROMA_IDX ];
        m_CABACEstimator->getCtx() = IntraChromaCtx( ctxStartIntraChroma );
        uint64_t estbits = xFracModeBitsIntra( pu, pu.intraDir[ ChannelType::CHROMA ], ChannelType::CHROMA );
        double   curCost = ( double ) satdBest + sqrtLambdaForFirstPass * ( double ) estbits;
        chromaIntraModeList.push_back( { pu.intraDir[ ChannelType::CHROMA ], 16, curCost } );
      }
#endif
    }
    if( numAvailGlmModes >= 2 )
    {
      int maxCcpModeListIdx = ( int ) chromaIntraModeList.size() - 1;

      if( chromaIntraModeList[ maxCcpModeListIdx ].cost < chromaIntraModeList[ maxCcpModeListIdx - 1 ].cost )
      {
        chromaIntraModeList[ maxCcpModeListIdx - 1 ] = chromaIntraModeList[ maxCcpModeListIdx ];
        chromaIntraModeList.pop_back();
      }
      else
      {
        chromaIntraModeList.pop_back();
      }
      numAvailGlmModes--;
    }
  }
  pu.glmIdc = 0;
}
#endif

#if JVET_Z0050_CCLM_SLOPE
void IntraSearch::estCclmSlopePred( PredictionUnit& pu, const TempCtx& ctxStartIntraChroma, std::vector<ChromaIntraPredictionModeInfo>& chromaIntraModeList, CclmOffsets* satdCclmOffsetsBest )
{
  if( !PU::isLMCModeEnabled( pu, LM_CHROMA_IDX ) || !PU::hasCclmDeltaFlag( pu, LM_CHROMA_IDX ) )
  {
    return;
  }

  const double  sqrtLambdaForFirstPass = m_pcRdCost->getMotionLambda() * FRAC_BITS_SCALE;
  int64_t satdCclmCosts[ NUM_CHROMA_MODE ] = { 0 };
  int numAvailSlopeAdjMode = 0;

  for( int mode = LM_CHROMA_IDX; mode <= MDLM_T_IDX; mode++ )
  {
    int saIdx = mode - LM_CHROMA_IDX;

    satdCclmOffsetsBest[ saIdx ].setAllZero();

    if( PU::hasCclmDeltaFlag( pu, mode ) )
    {
      for( int comp = COMPONENT_Cb; comp <= COMPONENT_Cr; comp++ )
      {
        ComponentID       compID = ComponentID( comp );
        int            deltaBest = 0;
        int64_t         satdBest = 0;
        CclmOffsets& offsetsBest = satdCclmOffsetsBest[ saIdx ];

        pu.intraDir[ ChannelType::CHROMA ] = mode;
        pu.cclmOffsets.setAllZero();

        xFindBestCclmDeltaSlopeSATD( pu, compID, 0, deltaBest, satdBest );

        offsetsBest.setOffset( compID, 0, deltaBest );

#if MMLM
        if( PU::isMultiModeLM( mode ) )
        {
          // Set best found values for the first model to get a matching second model
          pu.cclmOffsets.setOffsets( offsetsBest.cb0, offsetsBest.cr0, 0, 0 );

          xFindBestCclmDeltaSlopeSATD( pu, compID, 1, deltaBest, satdBest );

          offsetsBest.setOffset( compID, 1, deltaBest );
        }
#endif

        satdCclmCosts[ saIdx ] += satdBest; // Summing up Cb and Cr cost
      }

      if( satdCclmOffsetsBest[ saIdx ].isActive() )
      {
        numAvailSlopeAdjMode++;

        pu.cclmOffsets = satdCclmOffsetsBest[ saIdx ];

        m_CABACEstimator->getCtx() = IntraChromaCtx( ctxStartIntraChroma );
        uint64_t estbits = xFracModeBitsIntra( pu, pu.intraDir[ ChannelType::CHROMA ], ChannelType::CHROMA );
        double   curCost = ( double ) satdCclmCosts[ saIdx ] + sqrtLambdaForFirstPass * ( double ) estbits;

        chromaIntraModeList.push_back( { (uint32_t) saIdx, 31, curCost } );
      }
    }

    if( numAvailSlopeAdjMode == 2 )
    {
      int maxCcpModeListIdx = ( int ) chromaIntraModeList.size() - 1;

      if( chromaIntraModeList[ maxCcpModeListIdx ].cost < chromaIntraModeList[ maxCcpModeListIdx - 1 ].cost )
      {
        chromaIntraModeList[ maxCcpModeListIdx - 1 ] = chromaIntraModeList[ maxCcpModeListIdx ];
        chromaIntraModeList.pop_back();
      }
      else
      {
        chromaIntraModeList.pop_back();
      }
      numAvailSlopeAdjMode--;
    }
  }
  pu.cclmOffsets.setAllZero();
}
#endif

void IntraSearch::estRegularChromaPred( PredictionUnit& pu, const TempCtx& ctxStartIntraChroma, std::vector<ChromaIntraPredictionModeInfo>& chromaIntraModeList, uint32_t* chromaCandModes, InterPrediction* pcInterPred
#if JVET_AD0120_LBCCP && MMLM
  , const int lbccpCandIdx, CcpModelCandidate* ccpCandLbccp
#endif
)
{
  const UnitArea localUnitArea( pu.chromaFormat, Area( 0, 0, ( pu.Cb().width ) << getChannelTypeScaleX( ChannelType::CHROMA, pu.chromaFormat ), ( pu.Cb().height ) << getChannelTypeScaleY( ChannelType::CHROMA, pu.chromaFormat ) ) );
  const double  sqrtLambdaForFirstPass = m_pcRdCost->getMotionLambda() * FRAC_BITS_SCALE;

  DistParam distParamSad;
  DistParam distParamSatd;

  uint32_t satdModeList[ NUM_CHROMA_MODE ];
  double satdSortedCost[ NUM_CHROMA_MODE ];
  for( int i = 0; i < NUM_CHROMA_MODE; i++ )
  {
    satdModeList[ i ] = 0;
    satdSortedCost[ i ] = MAX_DOUBLE; // for the mode not pre-select by SATD, do RDO by default, so set the initial value 0.
  }

#if MMLM
  m_encPreRDRun = true;
#endif

  int32_t minMode = 0;
#if DIMD
  int32_t maxMode = NUM_CHROMA_MODE - ( pu.cu->slice->getSPS()->getUseDimd() ? 0 : 1 );
#else
  int32_t maxMode = NUM_CHROMA_MODE;
#endif

#if INTRA_CHROMA_PREDICTOR_REUSE
  for (uint32_t i = 0; i < NUM_CHROMA_INTRA_MODE; i++)
  {
    m_normalChromaModesStorageTemp[ i ] = m_normalChromaModesStorage[ i ].getBuf( localUnitArea );
  }
#endif
  PelUnitBuf lbCccpStorage = m_lbccpStorage[ lbccpCandIdx ].getBuf( localUnitArea );

  for( int idx = minMode; idx < maxMode; idx++ )
  {
    int mode = chromaCandModes[ idx ];

    satdModeList[ idx ] = mode;
    if( PU::isLMCMode( mode ) && ( !PU::isLMCModeEnabled( pu, mode ) || pu.cu->slice->getDisableLmChromaCheck() ) )
    {
      continue;
    }
#if !INTRA_CHROMA_ENCODER_OPT
    if( ( mode == LM_CHROMA_IDX ) || ( mode == PLANAR_IDX ) || ( mode == DM_CHROMA_IDX )
#if DIMD
      || ( mode == DIMD_CHROMA_IDX )
#endif
      ) // only pre-check regular modes and MDLM modes, not including DM ,Planar, and LM
    {
      continue;
    }
#endif
    pu.intraDir[ ChannelType::CHROMA ] = mode;   // temporary assigned, for SATD checking.

    int64_t sad = 0;
    int64_t sadCb = 0;
    int64_t satdCb = 0;
    int64_t sadCr = 0;
    int64_t satdCr = 0;
    CodingStructure& cs = *( pu.cs );
#if JVET_AD0120_LBCCP && JVET_AD0188_CCP_MERGE
    pu.curCand = {};
#endif
    CompArea areaCb = pu.Cb();
    PelBuf orgCb = cs.getOrgBuf( areaCb );
    PelBuf predCb = cs.getPredBuf( areaCb );
    m_pcRdCost->setDistParam( distParamSad, orgCb, predCb, pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cb, false );
    m_pcRdCost->setDistParam( distParamSatd, orgCb, predCb, pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cb, true );
    distParamSad.applyWeight = false;
    distParamSatd.applyWeight = false;

    if( PU::isLMCMode( mode ) )
    {
      predIntraChromaLM( COMPONENT_Cb, predCb, pu, areaCb, mode );
    }
    else
    {
      initPredIntraParams( pu, pu.Cb(), *pu.cs->sps );
      predIntraAng( COMPONENT_Cb, predCb, pu );
    }
    sadCb = distParamSad.distFunc( distParamSad ) * 2;
    satdCb = distParamSatd.distFunc( distParamSatd );
    sad += std::min( sadCb, satdCb );
    CompArea areaCr = pu.Cr();
    PelBuf orgCr = cs.getOrgBuf( areaCr );
    PelBuf predCr = cs.getPredBuf( areaCr );
    m_pcRdCost->setDistParam( distParamSad, orgCr, predCr, pu.cs->sps->getBitDepth( ChannelType::CHROMA ),
      COMPONENT_Cr, false );
    m_pcRdCost->setDistParam( distParamSatd, orgCr, predCr, pu.cs->sps->getBitDepth( ChannelType::CHROMA ),
      COMPONENT_Cr, true );
    distParamSad.applyWeight = false;
    distParamSatd.applyWeight = false;
    if( PU::isLMCMode( mode ) )
    {
      predIntraChromaLM( COMPONENT_Cr, predCr, pu, areaCr, mode );
    }
    else
    {
      initPredIntraParams( pu, pu.Cr(), *pu.cs->sps );
      predIntraAng( COMPONENT_Cr, predCr, pu );
    }
    sadCr = distParamSad.distFunc( distParamSad ) * 2;
    satdCr = distParamSatd.distFunc( distParamSatd );
    sad += std::min( sadCr, satdCr );
#if INTRA_CHROMA_ENCODER_OPT
    double cost = 0;
    m_CABACEstimator->getCtx() = IntraChromaCtx( ctxStartIntraChroma );
    uint64_t fracModeBits = xFracModeBitsIntra( pu, pu.intraDir[ ChannelType::CHROMA ], ChannelType::CHROMA );
    cost = ( double ) sad + ( double ) fracModeBits * sqrtLambdaForFirstPass;
    satdSortedCost[ idx ] = cost;
#else
    satdSortedCost[ idx ] = sad;
#endif
#if INTRA_CHROMA_PREDICTOR_REUSE
    if (pu.cs->slice->isIntra())
    {
      m_normalChromaModesStorageTemp[mode].Cb().copyFrom( predCb );
      m_normalChromaModesStorageTemp[mode].Cr().copyFrom( predCr );
#if JVET_AD0188_CCP_MERGE
      if (PU::isLMCMode( mode ))
      {
        m_cclmCcpParamsStorage[ mode - LM_CHROMA_IDX ] = pu.curCand;
      }
#endif 
    }
#endif
#if JVET_AD0120_LBCCP && MMLM
    if( mode == MMLM_CHROMA_IDX )
    {
      lbCccpStorage.Cb().copyFrom( predCb );
      lbCccpStorage.Cr().copyFrom( predCr );
#if JVET_AD0188_CCP_MERGE
      ccpCandLbccp[ lbccpCandIdx ] = pu.curCand;
#endif
    }
#endif
  }

#if MMLM
  m_encPreRDRun = false;
#endif

  // sort the mode based on the cost from small to large.

  for( int i = minMode; i < maxMode; i++ )
  {
    for( int j = i + 1; j < maxMode; j++ )
    {
      if( satdSortedCost[ j ] < satdSortedCost[ i ] )
      {
        std::swap( satdModeList[ i ], satdModeList[ j ] );
        std::swap( satdSortedCost[ i ], satdSortedCost[ j ] );
      }
    }
  }
#if INTRA_CHROMA_ENCODER_OPT
  int numNormalChromaIntraRdChecks = std::min( MAX_NORMAL_CHROMA_INTRA_RD_CHECKS, maxMode );
  for( int i = 0; i < numNormalChromaIntraRdChecks; i++ )
  {
    chromaIntraModeList.push_back( { satdModeList[ i ], 0, satdSortedCost[ i ] } );
  }
#else
  int reducedModeNumber = 2; // reduce the number of chroma modes
#if MMLM
  reducedModeNumber += 3;    // Match number of RDs with the anchor
#endif
  for( int i = 0; i < reducedModeNumber; i++ )
  {
    modeIsEnable[ satdModeList[ maxMode - 1 - i ] ] = 0;   // disable the last reducedModeNumber modes
  }
#endif
}

#if INTRA_CHROMA_CCCM
void IntraSearch::estIntraCccmPred( PredictionUnit& pu, const TempCtx& ctxStartIntraChroma, std::vector<ChromaIntraPredictionModeInfo>& chromaIntraModeList )
{
  const double sqrtLambdaForFirstPass = m_pcRdCost->getMotionLambda() * FRAC_BITS_SCALE;

#if MMLM
  uint32_t ccpModeCandidates[ NUM_CCP_MODES_IN_CCCM ] = { LM_CHROMA_IDX, MDLM_L_IDX, MDLM_T_IDX, MMLM_CHROMA_IDX, MMLM_L_IDX, MMLM_T_IDX };
#else
  uint32_t ccpModeCandidates[ NUM_CCP_MODES_IN_CCCM ] = { LM_CHROMA_IDX, MDLM_L_IDX, MDLM_T_IDX };
#endif
  uint32_t cccmModeCandidates[ NUM_CCCM_MODES ] = { CCCM_NORMAL_MODE, CCCM_MDF1_MODE, CCCM_MDF2_MODE, CCCM_MDF3_MODE, CCCM_NOSUB_MODE };

  bool isCccmFullEnabled = PU::cccmSingleModeAvail( pu, LM_CHROMA_IDX );
  bool isCccmLeftEnabled = PU::cccmSingleModeAvail( pu, MDLM_L_IDX );
  bool isCccmTopEnabled = PU::cccmSingleModeAvail( pu, MDLM_T_IDX );
#if MMLM
  bool isMultiCccmFullEnabled = PU::cccmMultiModeAvail( pu, MMLM_CHROMA_IDX );
  bool isMultiCccmLeftEnabled = PU::cccmMultiModeAvail( pu, MMLM_L_IDX );
  bool isMultiCccmTopEnabled = PU::cccmMultiModeAvail( pu, MMLM_T_IDX );
#endif
#if MMLM
  bool isCccmEnabled = isCccmFullEnabled || isCccmLeftEnabled || isCccmTopEnabled || isMultiCccmFullEnabled || isMultiCccmLeftEnabled || isMultiCccmTopEnabled;
#else
  bool isCccmEnabled = isCccmFullEnabled || isCccmLeftEnabled || isCccmTopEnabled;
#endif

  if( isCccmEnabled )
  {
    pu.cccmFlag = 1;
    pu.cccmNoSubFlag = 1;
    xGetLumaRecPixels( pu, pu.Cb() );
    pu.cccmNoSubFlag = 0;
    pu.cccmMultiFilterIdx = 1; // derive subsamples of MDF1, MDF2, MDF3
    xGetLumaRecPixels( pu, pu.Cb() );
    pu.cccmMultiFilterIdx = 0;

    if( m_firstTransformCccmSatd || !CS::isDualITree( *pu.cs ) )
    {
      for( int i = 0; i < TOTAL_NUM_CCCM_MODES; i++ )
      {
        m_satdCccmModeList[ i ] = -1;
        m_satdSortedCccmCost[ i ] = MAX_DOUBLE; // for the mode not pre-select by SATD, do RDO by default, so set the initial value 0.
      }

      for( int ccpIdx = 0; ccpIdx < NUM_CCP_MODES_IN_CCCM; ccpIdx++ )
      {
        bool isCcpModeEnabled = false;
        if( ccpModeCandidates[ ccpIdx ] == LM_CHROMA_IDX )
        {
          isCcpModeEnabled = isCccmFullEnabled;
          pu.cccmFlag = 1;
        }
        else if( ccpModeCandidates[ ccpIdx ] == MDLM_L_IDX )
        {
          isCcpModeEnabled = isCccmLeftEnabled;
          pu.cccmFlag = 2;
        }
        else if( ccpModeCandidates[ ccpIdx ] == MDLM_T_IDX )
        {
          isCcpModeEnabled = isCccmTopEnabled;
          pu.cccmFlag = 3;
        }
#if MMLM
        else if( ccpModeCandidates[ ccpIdx ] == MMLM_CHROMA_IDX )
        {
          isCcpModeEnabled = isMultiCccmFullEnabled;
          pu.cccmFlag = 1;
        }
        else if( ccpModeCandidates[ ccpIdx ] == MMLM_L_IDX )
        {
          isCcpModeEnabled = isMultiCccmLeftEnabled;
          pu.cccmFlag = 2;
        }
        else if( ccpModeCandidates[ ccpIdx ] == MMLM_T_IDX )
        {
          isCcpModeEnabled = isMultiCccmTopEnabled;
          pu.cccmFlag = 3;
        }
#endif

        if( isCcpModeEnabled )
        {
          pu.intraDir[ ChannelType::CHROMA ] = ccpModeCandidates[ ccpIdx ]; // temporary assigned, for SATD checking.

          for( int cccmIdx = 0; cccmIdx < NUM_CCCM_MODES; cccmIdx++ )
          {
            if( cccmModeCandidates[ cccmIdx ] == CCCM_MDF1_MODE && ( ccpModeCandidates[ ccpIdx ] == MMLM_T_IDX || ccpModeCandidates[ ccpIdx ] == MDLM_T_IDX || ccpModeCandidates[ ccpIdx ] == MMLM_L_IDX || ccpModeCandidates[ ccpIdx ] == MDLM_L_IDX ) )
            {
              continue;
            }
            else if( cccmModeCandidates[ cccmIdx ] == CCCM_MDF2_MODE && ( ccpModeCandidates[ ccpIdx ] == MMLM_L_IDX || ccpModeCandidates[ ccpIdx ] == MMLM_T_IDX || ccpModeCandidates[ ccpIdx ] == MDLM_L_IDX ) )
            {
              continue;
            }
            else if( cccmModeCandidates[ cccmIdx ] == CCCM_MDF3_MODE && ( ccpModeCandidates[ ccpIdx ] == MMLM_T_IDX || ccpModeCandidates[ ccpIdx ] == MMLM_L_IDX || ccpModeCandidates[ ccpIdx ] == MDLM_T_IDX ) )
            {
              continue;
            }
            else if( cccmModeCandidates[ cccmIdx ] == CCCM_NOSUB_MODE && ( ccpModeCandidates[ ccpIdx ] == MMLM_T_IDX || ccpModeCandidates[ ccpIdx ] == MDLM_T_IDX ) )
            {
              continue;
            }

            const int currCccmModeIndex = ccpIdx * NUM_CCCM_MODES + cccmIdx;
            if( !m_rdCccmModeEnabled[ currCccmModeIndex ] )
            {
              continue;
            }

            if( cccmModeCandidates[ cccmIdx ] == CCCM_MDF1_MODE )
            {
              pu.cccmMultiFilterIdx = 1;
            }
            else if( cccmModeCandidates[ cccmIdx ] == CCCM_MDF2_MODE )
            {
              pu.cccmMultiFilterIdx = 2;
            }
            else if( cccmModeCandidates[ cccmIdx ] == CCCM_MDF3_MODE )
            {
              pu.cccmMultiFilterIdx = 3;
            }
            else
            {
              pu.cccmMultiFilterIdx = 0;
            }

            if( cccmModeCandidates[ cccmIdx ] == CCCM_NOSUB_MODE )
            {
              pu.cccmNoSubFlag = 1;
            }
            else
            {
              pu.cccmNoSubFlag = 0;
            }

            int64_t sad = 0;
            int64_t sadCb = 0;
            int64_t satdCb = 0;
            int64_t sadCr = 0;
            int64_t satdCr = 0;
            CodingStructure& cs = *( pu.cs );

            DistParam distParamSadCb;
            DistParam distParamSatdCb;
            DistParam distParamSadCr;
            DistParam distParamSatdCr;

            CompArea areaCb = pu.Cb();
            PelBuf orgCb = cs.getOrgBuf( areaCb );
            CompArea areaCr = pu.Cr();
            PelBuf orgCr = cs.getOrgBuf( areaCr );

            m_pcRdCost->setDistParam( distParamSadCb, orgCb, m_cccmStorageTemp[ ccpIdx ][ cccmIdx ].Cb(), pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cb, false );
            m_pcRdCost->setDistParam( distParamSatdCb, orgCb, m_cccmStorageTemp[ ccpIdx ][ cccmIdx ].Cb(), pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cb, true );
            distParamSadCb.applyWeight = false;
            distParamSatdCb.applyWeight = false;

            m_pcRdCost->setDistParam( distParamSadCr, orgCr, m_cccmStorageTemp[ ccpIdx ][ cccmIdx ].Cr(), pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cr, false );
            m_pcRdCost->setDistParam( distParamSatdCr, orgCr, m_cccmStorageTemp[ ccpIdx ][ cccmIdx ].Cr(), pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cr, true );
            distParamSadCr.applyWeight = false;
            distParamSatdCr.applyWeight = false;
#if JVET_AD0188_CCP_MERGE
            pu.curCand = {};
#endif
            predIntraCCCM( pu, m_cccmStorageTemp[ ccpIdx ][ cccmIdx ].Cb(), m_cccmStorageTemp[ ccpIdx ][ cccmIdx ].Cr(), ccpModeCandidates[ ccpIdx ] );
#if JVET_AD0188_CCP_MERGE
            m_cccmParamsStorage[ ccpIdx ][ cccmIdx ] = pu.curCand;
#endif
            sadCb = distParamSadCb.distFunc( distParamSadCb ) * 2;
            satdCb = distParamSatdCb.distFunc( distParamSatdCb );
            sad += std::min( sadCb, satdCb );
            sadCr = distParamSadCr.distFunc( distParamSadCr ) * 2;
            satdCr = distParamSatdCr.distFunc( distParamSatdCr );
            sad += std::min( sadCr, satdCr );

            m_CABACEstimator->getCtx() = IntraChromaCtx( ctxStartIntraChroma );
            uint64_t fracModeBits = xFracModeBitsIntra( pu, pu.intraDir[ ChannelType::CHROMA ], ChannelType::CHROMA );
            double   cost = ( double ) sad + ( double ) fracModeBits * sqrtLambdaForFirstPass;

            m_satdCccmModeList[ currCccmModeIndex ] = currCccmModeIndex;
            m_satdSortedCccmCost[ currCccmModeIndex ] = cost;
          }
        }
      }

      for( int i = 0; i < MAX_CCCM_RD_CHECKS; i++ )
      {
        for( int j = i + 1; j < TOTAL_NUM_CCCM_MODES; j++ )
        {
          if( m_satdSortedCccmCost[ j ] < m_satdSortedCccmCost[ i ] )
          {
            std::swap( m_satdCccmModeList[ i ], m_satdCccmModeList[ j ] );
            std::swap( m_satdSortedCccmCost[ i ], m_satdSortedCccmCost[ j ] );
          }
        }
      }

      m_firstTransformCccmSatd = false;
    }

    for( int i = 0; i < MAX_CCCM_RD_CHECKS; i++ )
    {
      if( m_satdCccmModeList[ i ] > -1 )
      {
        if( !m_rdCccmModeEnabled[ m_satdCccmModeList[ i ] ] )
        {
          continue;
        }
        
        uint32_t intraModeIndex = m_satdCccmModeList[ i ] / NUM_CCCM_MODES;
        uint32_t ccpModeIndex = 1 + ( m_satdCccmModeList[ i ] % NUM_CCCM_MODES );

        chromaIntraModeList.push_back( { intraModeIndex, ccpModeIndex, m_satdSortedCccmCost[ i ] } );
      }
    }

    pu.cccmFlag = 0;
    pu.cccmNoSubFlag = 0;
    pu.cccmMultiFilterIdx = 0;
  }
}
#endif

#if DIMD
void IntraSearch::estDimdFusionPred( PredictionUnit& pu, const TempCtx& ctxStartIntraChroma, std::vector<ChromaIntraPredictionModeInfo>& chromaIntraModeList )
{
#if JVET_AH0136_CHROMA_REORDERING
#if CCCM_CHROMA_FUSION
  const int sumLength = pu.blocks[ COMPONENT_Cb ].width + pu.blocks[ COMPONENT_Cb ].height;
  bool allowChromaFusion = pu.cu->slice->getSPS()->getUseDimd() && pu.cs->sps->getUseLMChroma() && !pu.cu->slice->getDisableLmChromaCheck() && PU::cccmMultiModeAvail( pu, MMLM_CHROMA_IDX ) && sumLength > 8;
#else
  bool allowChromaFusion = pu.cu->slice->getSPS()->getUseDimd() && pu.cs->sps->getUseLMChroma() && !pu.cu->slice->getDisableLmChromaCheck();
#endif 
  int fusionChromaMode = DIMD_CHROMA_IDX;

  if( pu.cs->sps->getUseChromaReordering() && CS::isDualITree( *pu.cs ) && pu.cs->slice->isIntra() )
  {
    fusionChromaMode = pu.cu->chromaList[ 1 ];
    if( pu.cu->chromaList[ 0 ] == pu.cu->chromaList[ 1 ] )
    {
      allowChromaFusion = false;
    }
  }
#else
  bool allowChromaFusion = pu.cu->slice->getSPS()->getUseDimd();
#endif

  if( !allowChromaFusion )
  {
    return;
  }

#if INTRA_CHROMA_PREDICTOR_REUSE
  const UnitArea localUnitArea( pu.chromaFormat, Area( 0, 0, ( pu.Cb().width ) << getChannelTypeScaleX( ChannelType::CHROMA, pu.chromaFormat ), ( pu.Cb().height ) << getChannelTypeScaleY( ChannelType::CHROMA, pu.chromaFormat ) ) );
  m_dimdFusionStorageTemp = m_dimdFusionStorage.getBuf(localUnitArea);
#endif

  DistParam distParamSad;
  DistParam distParamSatd;

  const double sqrtLambdaForFirstPass = m_pcRdCost->getMotionLambda() * FRAC_BITS_SCALE;

#if JVET_AH0136_CHROMA_REORDERING
  int chromaIntraMode = fusionChromaMode;
#else
  int chromaIntraMode = DIMD_CHROMA_IDX;
#endif
  pu.intraDir[ ChannelType::CHROMA ] = chromaIntraMode;
  pu.isChromaFusion = true;
#if JVET_AD0120_LBCCP && JVET_AD0188_CCP_MERGE
  pu.curCand = {};
#endif

  int64_t sad = 0;
  int64_t sadCb = 0;
  int64_t satdCb = 0;
  int64_t sadCr = 0;
  int64_t satdCr = 0;
  CodingStructure& cs = *( pu.cs );

#if INTRA_CHROMA_PREDICTOR_REUSE
  m_pcRdCost->setDistParam( distParamSad, cs.getOrgBuf(pu.Cb()), m_dimdFusionStorageTemp.Cb(), cs.sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cb, false );
  m_pcRdCost->setDistParam( distParamSatd, cs.getOrgBuf(pu.Cb()), m_dimdFusionStorageTemp.Cb(), cs.sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cb, true );
#else
  CompArea areaCb = pu.Cb();
  PelBuf orgCb = cs.getOrgBuf( areaCb );
  PelBuf predCb = cs.getPredBuf( areaCb );
  m_pcRdCost->setDistParam( distParamSad, orgCb, predCb, cs.sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cb, false );
  m_pcRdCost->setDistParam( distParamSatd, orgCb, predCb, cs.sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cb, true );
#endif
  distParamSad.applyWeight = false;
  distParamSatd.applyWeight = false;
  initPredIntraParams( pu, pu.Cb(), *cs.sps );
#if INTRA_CHROMA_PREDICTOR_REUSE
  predIntraAng( COMPONENT_Cb, m_dimdFusionStorageTemp.Cb(), pu );
  geneChromaFusionPred( COMPONENT_Cb, m_dimdFusionStorageTemp.Cb(), pu );
#else
  predIntraAng( COMPONENT_Cb, predCb, pu );
  geneChromaFusionPred( COMPONENT_Cb, predCb, pu );
#endif
  sadCb = distParamSad.distFunc( distParamSad ) * 2;
  satdCb = distParamSatd.distFunc( distParamSatd );
  sad += std::min( sadCb, satdCb );

#if INTRA_CHROMA_PREDICTOR_REUSE
  m_pcRdCost->setDistParam( distParamSad, cs.getOrgBuf(pu.Cr()), m_dimdFusionStorageTemp.Cr(), cs.sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cr, false );
  m_pcRdCost->setDistParam( distParamSatd, cs.getOrgBuf(pu.Cr()), m_dimdFusionStorageTemp.Cr(), cs.sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cr, true );
#else
  CompArea areaCr = pu.Cr();
  PelBuf orgCr = cs.getOrgBuf( areaCr );
  PelBuf predCr = cs.getPredBuf( areaCr );
  m_pcRdCost->setDistParam( distParamSad, orgCr, predCr, cs.sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cr, false );
  m_pcRdCost->setDistParam( distParamSatd, orgCr, predCr, cs.sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cr, true );
#endif
  distParamSad.applyWeight = false;
  distParamSatd.applyWeight = false;
  initPredIntraParams( pu, pu.Cr(), *cs.sps );
#if INTRA_CHROMA_PREDICTOR_REUSE
  predIntraAng( COMPONENT_Cr, m_dimdFusionStorageTemp.Cr(), pu );
  geneChromaFusionPred( COMPONENT_Cr, m_dimdFusionStorageTemp.Cr(), pu );
#else
  predIntraAng( COMPONENT_Cr, predCr, pu );
  geneChromaFusionPred( COMPONENT_Cr, predCr, pu );
#endif
  sadCr = distParamSad.distFunc( distParamSad ) * 2;
  satdCr = distParamSatd.distFunc( distParamSatd );
  sad += std::min( sadCr, satdCr );

#if JVET_AD0188_CCP_MERGE && INTRA_CHROMA_PREDICTOR_REUSE
  m_dimdFusionCcpParamsStorage = pu.curCand;
#endif

  m_CABACEstimator->getCtx() = IntraChromaCtx( ctxStartIntraChroma );

  uint64_t fracModeBits = xFracModeBitsIntra( pu, pu.intraDir[ ChannelType::CHROMA ], ChannelType::CHROMA );
  double cost = ( double ) sad + ( double ) fracModeBits * sqrtLambdaForFirstPass;

  chromaIntraModeList.push_back( { pu.intraDir[ ChannelType::CHROMA ], 41, cost } );
  pu.isChromaFusion = false;
}
#endif

#if JVET_AD0120_LBCCP && MMLM
void IntraSearch::estLbCcpPred( PredictionUnit& pu, const TempCtx& ctxStartIntraChroma, std::vector<ChromaIntraPredictionModeInfo>& chromaIntraModeList, int& lbccpCandIdx, CcpModelCandidate* ccpCandLbccp, std::vector<LbCcpModeInfo>& miLbccpList )
{
  if( !pu.cs->sps->getUseLMChroma() )
  {
    return;
  }

  const UnitArea localUnitArea( pu.chromaFormat, Area( 0, 0, ( pu.Cb().width ) << getChannelTypeScaleX( ChannelType::CHROMA, pu.chromaFormat ), ( pu.Cb().height ) << getChannelTypeScaleY( ChannelType::CHROMA, pu.chromaFormat ) ) );

  PelUnitBuf lbCcpStorage = m_lbccpStorage[ lbccpCandIdx ].getBuf( localUnitArea );

  pu.intraDir[ ChannelType::CHROMA ] = MMLM_CHROMA_IDX;
  pu.lbccpFlag = 1;
  pu.cccmFlag = 0;
  pu.cccmNoSubFlag = 0;
  pu.cccmMultiFilterIdx = 0;
  lbccpFilterPred( COMPONENT_Cb, lbCcpStorage.Cb(), pu );
  lbccpFilterPred( COMPONENT_Cr, lbCcpStorage.Cr(), pu );
  fillLbccpCandList( pu, ctxStartIntraChroma, lbCcpStorage, lbccpCandIdx, miLbccpList );

  if( PU::cccmMultiModeAvail( pu, MMLM_CHROMA_IDX ) )
  {
    pu.cccmFlag = 1;
    int idxStart = lbccpCandIdx;
    int idxEnd = lbccpCandIdx + 1 + CCCM_MDF3_MODE;
    for( int i = idxStart; i < idxEnd; i++ )
    {
      pu.cccmMultiFilterIdx = i - idxStart;
#if JVET_AD0188_CCP_MERGE
      pu.curCand = {};
#endif
      lbCcpStorage = m_lbccpStorage[ lbccpCandIdx ].getBuf( localUnitArea );

      predIntraCCCM( pu, lbCcpStorage.Cb(), lbCcpStorage.Cr(), pu.intraDir[ ChannelType::CHROMA ] );
#if JVET_AD0188_CCP_MERGE
      ccpCandLbccp[ lbccpCandIdx ] = pu.curCand;
#endif
      fillLbccpCandList( pu, ctxStartIntraChroma, lbCcpStorage, lbccpCandIdx, miLbccpList );
    }
    pu.cccmMultiFilterIdx = 0;

    if( pu.cu->slice->getSPS()->getUseCccm() > 1 )
    {
      pu.cccmNoSubFlag = 1;
#if JVET_AD0188_CCP_MERGE
      pu.curCand = {};
#endif
      lbCcpStorage = m_lbccpStorage[ lbccpCandIdx ].getBuf( localUnitArea );

      predIntraCCCM( pu, lbCcpStorage.Cb(), lbCcpStorage.Cr(), pu.intraDir[ ChannelType::CHROMA ] );
#if JVET_AD0188_CCP_MERGE
      ccpCandLbccp[ lbccpCandIdx ] = pu.curCand;
#endif
      fillLbccpCandList( pu, ctxStartIntraChroma, lbCcpStorage, lbccpCandIdx, miLbccpList );

      pu.cccmNoSubFlag = 0;
    }
    std::stable_sort( miLbccpList.begin(), miLbccpList.end(), []( const LbCcpModeInfo& l, const LbCcpModeInfo& r ) { return l.cost < r.cost; } );
  }

  for( uint32_t candIdx = 0; candIdx < miLbccpList.size(); candIdx++ )
  {
    chromaIntraModeList.push_back( { candIdx, 11, miLbccpList[ candIdx ].cost } );
  }

  pu.lbccpFlag = 0;
  pu.cccmFlag = 0;
  pu.cccmNoSubFlag = 0;
  pu.cccmMultiFilterIdx = 0;
#if JVET_AD0188_CCP_MERGE
  pu.curCand = {};
#endif
}
#endif

#if JVET_AD0188_CCP_MERGE
void IntraSearch::estIntraCcpMergePred( PredictionUnit& pu, const TempCtx& ctxStartIntraChroma, std::vector<ChromaIntraPredictionModeInfo>& chromaIntraModeList, CcpModelCandidate* candList
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  , int* fusionList
#endif
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  , int& numPosAdjust, CcpModelCandidate* ccpMergeAdjustCandList
#endif
)
{
  if( !PU::hasIntraCcpMerge( pu ) )
  {
    return;
  }

  int numPos = 0;
  int numSATDtest = 0;

#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  double orderedAdjustCCPcost[ MAX_CCP_CAND_LIST_SIZE << 1 ];
  int orderedAdjustCcpCand[ MAX_CCP_CAND_LIST_SIZE << 1 ];
#endif

  const UnitArea localUnitArea( pu.chromaFormat, Area( 0, 0, ( pu.Cb().width ) << getChannelTypeScaleX( ChannelType::CHROMA, pu.chromaFormat ), ( pu.Cb().height ) << getChannelTypeScaleY( ChannelType::CHROMA, pu.chromaFormat ) ) );

  const bool testDdCcpFusion = true; // pu.cu->slice->getSPS()->getUseDdCcpFusion()

  DistParam distParamSad;
  DistParam distParamSatd;

  pu.cccmFlag = 0;
  pu.cccmNoSubFlag = 0;

  double orderedIntraCcpCost[ MAX_CCP_CAND_LIST_SIZE ];

#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  if( !m_skipCcpMergeListConstruction || pu.cu->slice->getSliceType() != I_SLICE )
  {
    numPos = PU::getIntraCcpCandidateList( pu, candList );

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
    reorderCcpCandidates( pu, candList, numPos, fusionList );
#else
    reorderCcpCandidates( pu, candList, numPos );
#endif
    m_skipCcpMergeListConstruction = true;
    m_ccpMergeListSize = numPos;

    memcpy( m_candListCcpMerge, candList, sizeof( *m_candListCcpMerge ) * numPos );
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
    memcpy( m_fusionList, fusionList, sizeof( m_fusionList ) );
#endif
  }
  else
  {
    numPos = m_ccpMergeListSize;
    memcpy( candList, m_candListCcpMerge, sizeof( *candList ) * numPos );
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
    memcpy( fusionList, m_fusionList, sizeof( m_fusionList ) );
#endif
  }

  bool isCcpMergeAdjustEnabledInRdo[ MAX_CCP_CAND_LIST_SIZE << 1 ] = { false };
  for( int i = 0; i < ( MAX_CCP_CAND_LIST_SIZE << 1 ); i++ )
  {
    orderedAdjustCCPcost[ i ] = MAX_DOUBLE;
    orderedAdjustCcpCand[ i ] = i;
    isCcpMergeAdjustEnabledInRdo[ i ] = true;
  }

  if( PU::hasCcpMergeAdjustFlag( pu ) && ( !m_skipCcpMergeAdjustListConstruction || pu.cu->slice->getSliceType() != I_SLICE ) )
  {
    pu.ccpMergeAdjustFlag = 1;
    static CcpModelCandidate cand[ MAX_NUM_DERIVED_CCP_ADJUST_CAND ];
    int candFlyNum = 0;
    numPosAdjust = PU::getIntraCcpCandidateList( pu, ccpMergeAdjustCandList, -1, &cand[ 0 ], candFlyNum );

    if( numPosAdjust < MAX_CCP_CAND_LIST_INIT_SIZE )
    {
      deriveCcpMergeAdjustCands( pu, pu.blocks[ 1 ], &cand[ 0 ], candFlyNum );
      for( int i = 0; i < candFlyNum; i++ )
      {
        ccpMergeAdjustCandList[ numPosAdjust ] = cand[ i ];
        numPosAdjust++;
        if( numPosAdjust >= MAX_CCP_CAND_LIST_INIT_SIZE )
        {
          break;
        }
      }
    }

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
    int fusionList2[ MAX_CCP_CAND_LIST_INIT_SIZE * 2 ] = { MAX_CCP_CAND_LIST_INIT_SIZE };
    reorderCcpCandidates( pu, ccpMergeAdjustCandList, numPosAdjust, fusionList2 );
#else
    reorderCcpCandidates( pu, ccpMergeAdjustCandList, numPosAdjust );
#endif
    numPosAdjust = std::min( numPosAdjust, pu.cs->sps->getMaxNumCcpMergeAdjustCand() );
    adjustCcpCandidates( pu, ccpMergeAdjustCandList, numPosAdjust, -1 );

    memcpy( ccpMergeAdjustCandList + numPosAdjust, ccpMergeAdjustCandList, sizeof( *ccpMergeAdjustCandList ) * numPosAdjust );

    pu.ccpMergeAdjustFlag = 2;
    adjustCcpCandidates( pu, &ccpMergeAdjustCandList[ numPosAdjust ], numPosAdjust, -1 );
    pu.ccpMergeAdjustFlag = 0;
    m_ccpMergeAdjustListSize = numPosAdjust << 1;

    memcpy( m_candListAdjust, ccpMergeAdjustCandList, sizeof( *ccpMergeAdjustCandList ) * m_ccpMergeAdjustListSize );
    m_skipCcpMergeAdjustListConstruction = true;
  }
  else if( PU::hasCcpMergeAdjustFlag( pu ) )
  {
    memcpy( ccpMergeAdjustCandList, m_candListAdjust, sizeof( *ccpMergeAdjustCandList ) * m_ccpMergeAdjustListSize );
    numPosAdjust = m_ccpMergeAdjustListSize >> 1;
  }
#else
  numPos = PU::getIntraCcpCandidateList( pu, candList );

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  reorderCcpCandidates( pu, candList, numPos, fusionList );
#else
  reorderCcpCandidates( pu, candList, numPos );
#endif
#endif

  const double sqrtLambdaForFirstPass = m_pcRdCost->getMotionLambda() * FRAC_BITS_SCALE;
  int orderedCcpCandList[ MAX_CCP_CAND_LIST_SIZE ];

  for( int nonAdjCccmCand = 0; nonAdjCccmCand < numPos; nonAdjCccmCand++ )
  {
    pu.intraDir[ ChannelType::CHROMA ] = LM_CHROMA_IDX;   // temporary assigned, for SATD checking.
    pu.idxIntraCcpMerge = nonAdjCccmCand + 1;
    PelUnitBuf ccpCandStorage = m_intraCcpMergeStorage[ nonAdjCccmCand ].getBuf( localUnitArea );

    pu.curCand = candList[ nonAdjCccmCand ];
    predCcpCandidate( pu, ccpCandStorage.Cb(), ccpCandStorage.Cr() );
    candList[ nonAdjCccmCand ] = pu.curCand;

    uint64_t sad = 0;
    uint64_t sadCb = 0;
    uint64_t satdCb = 0;
    uint64_t sadCr = 0;
    uint64_t satdCr = 0;
    CodingStructure& cs = *( pu.cs );

    CompArea areaCb = pu.Cb();
    PelBuf   orgCb = cs.getOrgBuf( areaCb );
    PelBuf   predCb = ccpCandStorage.Cb();

    CompArea areaCr = pu.Cr();
    PelBuf   orgCr = cs.getOrgBuf( areaCr );
    PelBuf   predCr = ccpCandStorage.Cr();
    m_pcRdCost->setDistParam( distParamSad, orgCb, predCb, pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cb, false );
    m_pcRdCost->setDistParam( distParamSatd, orgCb, predCb, pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cb, true );
    distParamSad.applyWeight = false;
    distParamSatd.applyWeight = false;

    sadCb = distParamSad.distFunc( distParamSad ) * 2;
    satdCb = distParamSatd.distFunc( distParamSatd );
    sad += std::min( sadCb, satdCb );

    m_pcRdCost->setDistParam( distParamSad, orgCr, predCr, pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cr, false );
    m_pcRdCost->setDistParam( distParamSatd, orgCr, predCr, pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cr, true );
    distParamSad.applyWeight = false;
    distParamSatd.applyWeight = false;

    sadCr = distParamSad.distFunc( distParamSad ) * 2;
    satdCr = distParamSatd.distFunc( distParamSatd );
    sad += std::min( sadCr, satdCr );

    m_CABACEstimator->getCtx() = IntraChromaCtx( ctxStartIntraChroma );
    uint64_t estbits = xFracModeBitsIntra( pu, pu.intraDir[ ChannelType::CHROMA ], ChannelType::CHROMA );
    double   curCost = ( double ) sad + sqrtLambdaForFirstPass * ( double ) estbits;

    orderedIntraCcpCost[ nonAdjCccmCand ] = curCost;
    orderedCcpCandList[ nonAdjCccmCand ] = nonAdjCccmCand;

    for( int i = 0; i < nonAdjCccmCand; i++ )
    {
      if( curCost < orderedIntraCcpCost[ i ] )
      {
        for( int j = nonAdjCccmCand; j > i; j-- )
        {
          orderedIntraCcpCost[ j ] = orderedIntraCcpCost[ j - 1 ];
          orderedCcpCandList[ j ] = orderedCcpCandList[ j - 1 ];
        }
        orderedIntraCcpCost[ i ] = curCost;
        orderedCcpCandList[ i ] = nonAdjCccmCand;
        break;
      }
    }
  }

  numSATDtest = std::min( 7, numPos );
  for( uint32_t rdIdx = 0; rdIdx < numSATDtest; rdIdx++ )
  {
    chromaIntraModeList.push_back( { (uint32_t) orderedCcpCandList[rdIdx], 21, orderedIntraCcpCost[ rdIdx ] } );
  }

  pu.idxIntraCcpMerge = 0;
  pu.curCand = {};

#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  pu.ccpMergeAdjustFlag = 1;
  const int numPosAdjust2 = numPosAdjust << 1;

  for( int ccpMergeIdx = 0; ccpMergeIdx < numPosAdjust2; ccpMergeIdx++ )
  {
    pu.intraDir[ ChannelType::CHROMA ] = LM_CHROMA_IDX;
    pu.idxIntraCcpMerge = ( ccpMergeIdx % numPosAdjust ) + 1;
    pu.ccpMergeAdjustFlag = ccpMergeIdx >= numPosAdjust ? 2 : 1;

    if( m_skipCcpMergeAdjustSatd )
    {
      if( m_isCcpMergeAdjustEnabledInRdo[ ccpMergeIdx ] == 0 )
      {
        continue;
      }
    }

    int nonAdjCCCMCand = ccpMergeIdx;
    PelUnitBuf ccpMergeAdjustCandStorage = m_ccpMergeAdjustStorage[ nonAdjCCCMCand ].getBuf( localUnitArea );

    uint64_t sad = 0;
    uint64_t sadCb = 0;
    uint64_t satdCb = 0;
    uint64_t sadCr = 0;
    uint64_t satdCr = 0;
    CodingStructure& cs = *( pu.cs );

    CompArea areaCb = pu.Cb();
    PelBuf orgCb = cs.getOrgBuf( areaCb );
    PelBuf predCb = ccpMergeAdjustCandStorage.Cb();

    CompArea areaCr = pu.Cr();
    PelBuf orgCr = cs.getOrgBuf( areaCr );
    PelBuf predCr = ccpMergeAdjustCandStorage.Cr();
    m_pcRdCost->setDistParam( distParamSad, orgCb, predCb, pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cb, false );
    m_pcRdCost->setDistParam( distParamSatd, orgCb, predCb, pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cb, true );
    distParamSad.applyWeight = false;
    distParamSatd.applyWeight = false;

    pu.curCand = ccpMergeAdjustCandList[ ccpMergeIdx ];
    predCcpCandidate( pu, predCb, predCr );
    ccpMergeAdjustCandList[ ccpMergeIdx ] = pu.curCand;

    sadCb = distParamSad.distFunc( distParamSad ) * 2;
    satdCb = distParamSatd.distFunc( distParamSatd );
    sad += std::min( sadCb, satdCb );

    m_pcRdCost->setDistParam( distParamSad, orgCr, predCr, pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cr, false );
    m_pcRdCost->setDistParam( distParamSatd, orgCr, predCr, pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cr, true );
    distParamSad.applyWeight = false;
    distParamSatd.applyWeight = false;

    sadCr = distParamSad.distFunc( distParamSad ) * 2;
    satdCr = distParamSatd.distFunc( distParamSatd );
    sad += std::min( sadCr, satdCr );

    m_CABACEstimator->getCtx() = IntraChromaCtx( ctxStartIntraChroma );
    uint64_t estbits = xFracModeBitsIntra( pu, pu.intraDir[ ChannelType::CHROMA ], ChannelType::CHROMA );
    double curCost = ( double ) sad + sqrtLambdaForFirstPass * ( double ) estbits;
    orderedAdjustCCPcost[ nonAdjCCCMCand ] = curCost;
    orderedAdjustCcpCand[ nonAdjCCCMCand ] = nonAdjCCCMCand;
  }

  for( int i = 0; i < numPosAdjust2; i++ )
  {
    for( int j = i + 1; j < numPosAdjust2; j++ )
    {
      if( orderedAdjustCCPcost[ j ] < orderedAdjustCCPcost[ i ] )
      {
        std::swap( orderedAdjustCcpCand[ i ], orderedAdjustCcpCand[ j ] );
        std::swap( orderedAdjustCCPcost[ i ], orderedAdjustCCPcost[ j ] );
      }
    }
  }
  isCcpMergeAdjustEnabledInRdo[ orderedAdjustCcpCand[ 0 ] ] = true;

  for( int ccpMergeIdx = 1; ccpMergeIdx < numPosAdjust2; ccpMergeIdx++ )
  {
    if( orderedAdjustCCPcost[ ccpMergeIdx ] > 1.15 * orderedAdjustCCPcost[ 0 ] )
    {
      break;
    }
    isCcpMergeAdjustEnabledInRdo[ orderedAdjustCcpCand[ ccpMergeIdx ] ] = true;
  }

  if( m_skipCcpMergeAdjustSatd == false )
  {
    m_skipCcpMergeAdjustSatd = true;
    memcpy( m_isCcpMergeAdjustEnabledInRdo, isCcpMergeAdjustEnabledInRdo, sizeof( *isCcpMergeAdjustEnabledInRdo ) * numPosAdjust2 );
  }
  numSATDtest = std::min( 4, numPosAdjust2 );

  for( uint32_t rdIdx = 0; rdIdx < numSATDtest; rdIdx++ )
  {
    chromaIntraModeList.push_back( { (uint32_t) orderedAdjustCcpCand[ rdIdx ], 51, orderedAdjustCCPcost[ rdIdx ] } );
  }

  pu.idxIntraCcpMerge = 0;
  pu.ccpMergeAdjustFlag = 0;
  pu.curCand = {};
#endif

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  if( testDdCcpFusion )
  {
    if( !m_skipDdCcpMergeFusionList || !( pu.cu->slice->getSliceType() == I_SLICE ) )
    {
      pu.idxIntraCcpMerge = 1;
      int numRDtestFusion = 5;
      int numRDtestFusionMinusOne = numRDtestFusion - 1;
      int orderedCCPFusionCand[ MAX_DDCCP_FUSION_NUM ];
      double orderedCCPFusioncost[ MAX_DDCCP_FUSION_NUM ];

      int ccpFusionIdx;

      for( ccpFusionIdx = 0; ccpFusionIdx < MAX_DDCCP_FUSION_NUM; ccpFusionIdx++ )
      {
        int ccpMergeIndex0 = fusionList[ 2 * ccpFusionIdx ];
        int ccpMergeIndex1 = fusionList[ 2 * ccpFusionIdx + 1 ];
        if( ccpMergeIndex0 >= numPos || ccpMergeIndex1 >= numPos )
        {
          continue;
        }

        pu.intraDir[ ChannelType::CHROMA ] = LM_CHROMA_IDX;
        pu.decoderDerivedNonLocalCCPFusion = ccpFusionIdx + 1;

        uint64_t         sad = 0;
        uint64_t         sadCb = 0;
        uint64_t         satdCb = 0;
        uint64_t         sadCr = 0;
        uint64_t         satdCr = 0;
        CodingStructure& cs = *( pu.cs );

        PelUnitBuf ccpCandStorage0 = m_intraCcpMergeStorage[ ccpMergeIndex0 ].getBuf( localUnitArea );
        PelUnitBuf ccpCandStorage1 = m_intraCcpMergeStorage[ ccpMergeIndex1 ].getBuf( localUnitArea );

        CompArea areaCb = pu.Cb();
        PelBuf   orgCb  = cs.getOrgBuf( areaCb );
        PelBuf   srcCb0 = ccpCandStorage0.Cb();
        PelBuf   srcCb1 = ccpCandStorage1.Cb();

        CompArea areaCr = pu.Cr();
        PelBuf   orgCr  = cs.getOrgBuf( areaCr );
        PelBuf   srcCr0 = ccpCandStorage0.Cr();
        PelBuf   srcCr1 = ccpCandStorage1.Cr();

        PelUnitBuf ddccpFusionStorage = m_ccpFusionStorage[ ccpFusionIdx ].getBuf( localUnitArea );

        PelBuf   predCb = ddccpFusionStorage.Cb();
        PelBuf   predCr = ddccpFusionStorage.Cr();
        for( int y = 0; y < areaCb.height; y++ )
        {
          for( int x = 0; x < areaCb.width; x++ )
          {
            predCb.at( x, y ) = ( srcCb0.at( x, y ) + srcCb1.at( x, y ) + 1 ) >> 1;
            predCr.at( x, y ) = ( srcCr0.at( x, y ) + srcCr1.at( x, y ) + 1 ) >> 1;
          }
        }

        m_pcRdCost->setDistParam( distParamSad, orgCb, predCb, pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cb, false );
        m_pcRdCost->setDistParam( distParamSatd, orgCb, predCb, pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cb, true );
        distParamSad.applyWeight = false;
        distParamSatd.applyWeight = false;
        sadCb = distParamSad.distFunc( distParamSad ) * 2;
        satdCb = distParamSatd.distFunc( distParamSatd );
        sad += std::min( sadCb, satdCb );

        m_pcRdCost->setDistParam( distParamSad, orgCr, predCr, pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cr, false );
        m_pcRdCost->setDistParam( distParamSatd, orgCr, predCr, pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cr, true );
        distParamSad.applyWeight = false;
        distParamSatd.applyWeight = false;
        sadCr = distParamSad.distFunc( distParamSad ) * 2;
        satdCr = distParamSatd.distFunc( distParamSatd );
        sad += std::min( sadCr, satdCr );

        m_CABACEstimator->getCtx() = IntraChromaCtx( ctxStartIntraChroma );
        uint64_t estbits = xFracModeBitsIntra( pu, pu.intraDir[ ChannelType::CHROMA ], ChannelType::CHROMA );
        double   curCost = ( double ) sad + sqrtLambdaForFirstPass * ( double ) estbits;

        orderedCCPFusioncost[ ccpFusionIdx ] = curCost;
        orderedCCPFusionCand[ ccpFusionIdx ] = ccpFusionIdx;
        int maxNumFusionModeIdxForComparison = std::min( numRDtestFusion, ccpFusionIdx );

        for( int i = 0; i < maxNumFusionModeIdxForComparison; i++ )
        {
          if( curCost < orderedCCPFusioncost[ i ] )
          {
            for( int j = numRDtestFusionMinusOne; j > i; j-- )
            {
              orderedCCPFusioncost[ j ] = orderedCCPFusioncost[ j - 1 ];
              orderedCCPFusionCand[ j ] = orderedCCPFusionCand[ j - 1 ];
            }
            orderedCCPFusioncost[ i ] = curCost;
            orderedCCPFusionCand[ i ] = ccpFusionIdx;
            break;
          }
        }
      }

      m_numCcpMergefusionRdo = std::min( ccpFusionIdx, numRDtestFusion );
      int numRdDdccpMergeFusion = 0;

      for( int i = 0; i < m_numCcpMergefusionRdo; i++ )
      {
        if( orderedCCPFusioncost[ i ] > 1.15 * orderedCCPFusioncost[ 0 ] )
        {
          break;
        }
        numRdDdccpMergeFusion++;
        m_ddccpMergeFusionCost[ i ] = orderedCCPFusioncost[ i ];
        m_ddCcpMergeFusionModeIndex[ i ] = orderedCCPFusionCand[ i ];
      }
      m_numCcpMergefusionRdo = numRdDdccpMergeFusion;
      m_skipDdCcpMergeFusionList = true;
      pu.decoderDerivedNonLocalCCPFusion = 0;
    }

    for( int rdIdx = 0; rdIdx < m_numCcpMergefusionRdo; rdIdx++ )
    {
      chromaIntraModeList.push_back( { (uint32_t) m_ddCcpMergeFusionModeIndex[ rdIdx ], 22, m_ddccpMergeFusionCost[ rdIdx ] } );
    }
  }
#endif

  pu.idxIntraCcpMerge = 0;
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  pu.decoderDerivedNonLocalCCPFusion = 0;
#endif
#if JVET_AD0120_LBCCP
  pu.lbccpFlag = 0;
#endif
  pu.curCand = {};
}
#endif

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
void IntraSearch::estDecodeDerivedCcpPred( PredictionUnit& pu, const TempCtx& ctxStartIntraChroma, std::vector<ChromaIntraPredictionModeInfo>& chromaIntraModeList )
{
  if( !PU::hasDecoderDerivedCCP( pu ) )
  {
    return;
  }

  const double sqrtLambdaForFirstPass = m_pcRdCost->getMotionLambda() * FRAC_BITS_SCALE;

#if INTRA_CHROMA_CCCM
  if( !pu.cs->sps->getUseCccm() )
  {
#endif
    pu.cccmFlag = 1;
    pu.cccmNoSubFlag = 0;
    pu.cccmMultiFilterIdx = 0; // derive subsamples of MDF1, MDF2, MDF3
    xGetLumaRecPixels( pu, pu.Cb() );
    pu.cccmFlag = 0;
#if INTRA_CHROMA_CCCM
  }
#endif
  pu.intraDir[ ChannelType::CHROMA ] = LM_CHROMA_IDX;
  xGetLumaRecPixels( pu, pu.Cb() );

  if( !m_skipDdCcpListConstruction || !( CS::isDualITree( *pu.cs ) ) )
  {
    m_decoderDerivedCcpList.clear();
    decoderDerivedCcp( pu, m_decoderDerivedCcpList );
    m_skipDdCcpListConstruction = true;
  }
  
  if( !m_decoderDerivedCcpList.size() )
  {
    return;
  }

  const int idx = 0;
  pu.decoderDerivedCcpMode = idx + 1;
  DecoderDerivedCcpCandidate& decoderDerivedCcpCandidate = m_decoderDerivedCcpList[ idx ];

  pu.intraDir[ ChannelType::CHROMA ] = decoderDerivedCcpCandidate.lmIndex;
  pu.cccmFlag = decoderDerivedCcpCandidate.isCccm;
  pu.curCand = decoderDerivedCcpCandidate.ddccpCand;
#if JVET_AD0120_LBCCP
  pu.lbccpFlag = decoderDerivedCcpCandidate.isLbccp;
#endif

  int64_t sad = 0;
  int64_t sadCb = 0;
  int64_t satdCb = 0;
  int64_t sadCr = 0;
  int64_t satdCr = 0;
  CodingStructure& cs = *( pu.cs );

  DistParam distParamSadCb;
  DistParam distParamSatdCb;
  DistParam distParamSadCr;
  DistParam distParamSatdCr;

  CompArea areaCb = pu.Cb();
  PelBuf orgCb = cs.getOrgBuf( areaCb );
  CompArea areaCr = pu.Cr();
  PelBuf orgCr = cs.getOrgBuf( areaCr );

  m_pcRdCost->setDistParam( distParamSadCb, orgCb, m_ddCcpStorageTemp.Cb(), pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cb, false );
  m_pcRdCost->setDistParam( distParamSatdCb, orgCb, m_ddCcpStorageTemp.Cb(), pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cb, true );

  distParamSadCb.applyWeight = false;
  distParamSatdCb.applyWeight = false;

  m_pcRdCost->setDistParam( distParamSadCr, orgCr, m_ddCcpStorageTemp.Cr(), pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cr, false );
  m_pcRdCost->setDistParam( distParamSatdCr, orgCr, m_ddCcpStorageTemp.Cr(), pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cr, true );

  distParamSadCr.applyWeight = false;
  distParamSatdCr.applyWeight = false;

  if( firstTransformDdccp || !( CS::isDualITree( *pu.cs ) ) )
  {
    if( pu.cccmFlag )
    {
      predIntraCCCM( pu, m_ddCcpStorageTemp.Cb(), m_ddCcpStorageTemp.Cr(), pu.intraDir[ ChannelType::CHROMA ] );
    }
    else
    {
      predIntraChromaLM( COMPONENT_Cb, m_ddCcpStorageTemp.Cb(), pu, areaCb, pu.intraDir[ ChannelType::CHROMA ] );
      predIntraChromaLM( COMPONENT_Cr, m_ddCcpStorageTemp.Cr(), pu, areaCr, pu.intraDir[ ChannelType::CHROMA ] );
    }
    predDecoderDerivedIntraCCCMFusions( pu, m_ddCcpStorageTemp.Cb(), m_ddCcpStorageTemp.Cr(), m_decoderDerivedCcpList );
    firstTransformDdccp = false;
  }

  sadCb = distParamSadCb.distFunc( distParamSadCb ) * 2;
  satdCb = distParamSatdCb.distFunc( distParamSatdCb );
  sad += std::min( sadCb, satdCb );
  sadCr = distParamSadCr.distFunc( distParamSadCr ) * 2;
  satdCr = distParamSatdCr.distFunc( distParamSatdCr );
  sad += std::min( sadCr, satdCr );

  m_CABACEstimator->getCtx() = IntraChromaCtx( ctxStartIntraChroma );

  uint64_t fracModeBits = xFracModeBitsIntra( pu, pu.intraDir[ ChannelType::CHROMA ], ChannelType::CHROMA );
  double cost = ( double ) sad + ( double ) fracModeBits * sqrtLambdaForFirstPass;

  chromaIntraModeList.push_back( { ( uint32_t ) idx, 15, cost } );

  pu.decoderDerivedCcpMode = 0;
  pu.cccmFlag = 0;
#if JVET_AD0120_LBCCP
  pu.lbccpFlag = 0;
#endif
  pu.curCand = {};
}
#endif

void IntraSearch::estIntraPredChromaQT( CodingUnit &cu, Partitioner &partitioner 
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                                      , InterPrediction* pcInterPred
#endif
)
{
  const ChromaFormat format = cu.chromaFormat;
  const uint32_t    numberValidComponents = getNumberValidComponents( format );
  CodingStructure& cs = *cu.cs;

  const TempCtx ctxStart( m_ctxPool, m_CABACEstimator->getCtx() );
  const TempCtx ctxStartIntraChroma( m_ctxPool, IntraChromaCtx( m_CABACEstimator->getCtx() ) );

  cs.setDecomp( cs.area.Cb(), false );

  auto& pu = *cu.firstPU;

  uint32_t   bestMode = 0;
  Distortion bestDist = 0;
  double     bestCost = MAX_DOUBLE;
  BdpcmMode  bestBDPCMMode = BdpcmMode::NONE;
#if DIMD
  bool       isChromaFusion = false;
#endif
#if INTRA_CHROMA_CCCM
  int        bestCccmMode = 0;
  int        bestNoSubCccm = 0;
  int        bestCccmMultiFilterIdx = 0;
#endif
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  Distortion bestDistBeforeDdccp = UINT64_MAX;
  int        bestDecoderDerivedCcpMode = 0;
  int        bestDdNonLocalMergeFusion = 0;
#endif
#if JVET_Z0050_CCLM_SLOPE
  CclmOffsets bestCclmOffsets = {};
  CclmOffsets satdCclmOffsetsBest[ NUM_CHROMA_MODE ];
#endif
#if JVET_AA0126_GLM
  int bestGlmIdc = 0;
  int satdGlmIdcBest[ NUM_CHROMA_MODE ] = { 0 };
#endif
#if TMRL_CHROMA
  bool bestChromaTmrlFlag = false;
  int bestChromaTmrlIdx = 0;
#endif
#if JVET_AD0188_CCP_MERGE
  int                      bestNonAdjCccm = 0;
  CcpModelCandidate        bestIntraCcpModel;
#endif
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  int bestCcpMergeAdjustFlag = 0;
#endif
#if JVET_AD0120_LBCCP
  int bestLbccpFlag = 0;
#endif

  //----- init mode list ----
  DistParam distParamSad;
  DistParam distParamSatd;
  int32_t minMode = 0;

  //----- check chroma modes -----
  uint32_t chromaCandModes[ NUM_CHROMA_MODE ];
  PU::getIntraChromaCandModes( pu, chromaCandModes );
#if DIMD
#if JVET_AH0136_CHROMA_REORDERING
  if( !CS::isDualITree( *cu.cs ) )
  {
#endif
    // derive DIMD chroma mode
    CompArea areaCb = pu.Cb();
    CompArea areaCr = pu.Cr();
    CompArea lumaArea = CompArea( COMPONENT_Y, pu.chromaFormat, areaCb.lumaPos(), recalcSize( pu.chromaFormat, ChannelType::CHROMA, ChannelType::LUMA, areaCb.size() ) );//needed for correct pos/size (4x4 Tus)
    IntraPrediction::deriveDimdChromaMode( cs.picture->getRecoBuf( lumaArea ), cs.picture->getRecoBuf( areaCb ), cs.picture->getRecoBuf( areaCr ), lumaArea, areaCb, areaCr, *pu.cu );
#if JVET_AH0136_CHROMA_REORDERING
  }
#endif
#endif

  // create a temporary CS
  CodingStructure& saveCS = *m_pSaveCS[ 0 ];
  saveCS.pcv = cs.pcv;
  saveCS.picture = cs.picture;
  saveCS.sps = cs.sps;
  saveCS.area.repositionTo( cs.area );
  saveCS.clearTUs();

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if( CS::isDualITree( cs ) )
#else
  if( cu.isSepTree() )
#endif
  {
    if( partitioner.canSplit( TU_MAX_TR_SPLIT, cs
#if JVET_AI0087_BTCUS_RESTRICTION
      , false, false
#endif 
    ) )
    {
      partitioner.splitCurrArea( TU_MAX_TR_SPLIT, cs );

      do
      {
        cs.addTU( CS::getArea( cs, partitioner.currArea(), partitioner.chType ), partitioner.chType ).depth = partitioner.currTrDepth;
      }
      while( partitioner.nextPart( cs ) );

      partitioner.exitCurrSplit();
    }
    else
    {
      cs.addTU( CS::getArea( cs, partitioner.currArea(), partitioner.chType ), partitioner.chType );
    }
  }

  auto& orgTUs = m_orgTUs;
  orgTUs.clear();
  // create a store for the TUs
  for( const auto& ptu : cs.tus )
  {
    // for split TUs in HEVC, add the TUs without Chroma parts for correct setting of Cbfs
    if( pu.contains( *ptu, ChannelType::CHROMA ) )
    {
      saveCS.addTU( *ptu, partitioner.chType );
      orgTUs.push_back( ptu );
    }
  }

  std::vector<ChromaIntraPredictionModeInfo> chromaIntraModeList;
  chromaIntraModeList.clear();

#if JVET_AD0120_LBCCP && MMLM
  std::vector<LbCcpModeInfo> miLbccpList;
#if JVET_AD0188_CCP_MERGE
  CcpModelCandidate ccpCandLbccp[ LBCCP_MM_MODE_NUM ];
#endif

  for( uint32_t i = 0; i < LBCCP_MM_MODE_NUM; i++ )
  {
#if JVET_AD0188_CCP_MERGE
    ccpCandLbccp[ i ] = {};
#endif
  }
  int lbccpCandIdx = 0;
#endif

#if INTRA_CHROMA_CCCM
#if MMLM
  uint32_t ccpModeCandidates[ NUM_CCP_MODES_IN_CCCM ] = { LM_CHROMA_IDX, MDLM_L_IDX, MDLM_T_IDX, MMLM_CHROMA_IDX, MMLM_L_IDX, MMLM_T_IDX };
#else
  uint32_t ccpModeCandidates[ NUM_CCP_MODES_IN_CCCM ] = { LM_CHROMA_IDX, MDLM_L_IDX, MDLM_T_IDX };
#endif
  uint32_t cccmModeCandidates[ NUM_CCCM_MODES ] = { CCCM_NORMAL_MODE, CCCM_MDF1_MODE, CCCM_MDF2_MODE, CCCM_MDF3_MODE, CCCM_NOSUB_MODE };
#endif

#if JVET_AD0188_CCP_MERGE || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  CcpModelCandidate candList[ MAX_CCP_CAND_LIST_SIZE ];
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  int               fusionList[ MAX_DDCCP_FUSION_NUM * 2 ] = { MAX_DDCCP_FUSION_NUM };
#endif
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  int numPosAdjust = 0;
  CcpModelCandidate ccpMergeAdjustCandList[ MAX_CCP_CAND_LIST_INIT_SIZE << 1 ];
#endif
#endif

  pu.intraDir[ ChannelType::CHROMA ] = MDLM_L_IDX;   // temporary assigned, just to indicate this is a MDLM mode. for luma down-sampling operation.
  initIntraPatternChType( cu, pu.Cb() );
  initIntraPatternChType( cu, pu.Cr() );
  xGetLumaRecPixels( pu, pu.Cb() );

  // Fill luma reference buffer for the two-sided CCLM
  pu.intraDir[ ChannelType::CHROMA ] = LM_CHROMA_IDX;
  xGetLumaRecPixels( pu, pu.Cb() );

  const UnitArea localUnitArea( pu.chromaFormat, Area( 0, 0, ( pu.Cb().width ) << getChannelTypeScaleX( ChannelType::CHROMA, pu.chromaFormat ), ( pu.Cb().height ) << getChannelTypeScaleY( ChannelType::CHROMA, pu.chromaFormat ) ) );

#if JVET_AA0126_GLM
  estGlmPred( pu, ctxStartIntraChroma, chromaIntraModeList, satdGlmIdcBest );
#endif

#if JVET_Z0050_CCLM_SLOPE
  estCclmSlopePred( pu, ctxStartIntraChroma, chromaIntraModeList, satdCclmOffsetsBest );
#endif

  estRegularChromaPred( pu, ctxStartIntraChroma, chromaIntraModeList, chromaCandModes, pcInterPred
#if JVET_AD0120_LBCCP && MMLM
    , lbccpCandIdx, ccpCandLbccp
#endif
  );

#if INTRA_CHROMA_CCCM
  estIntraCccmPred( pu, ctxStartIntraChroma, chromaIntraModeList );
#endif

#if DIMD
  estDimdFusionPred( pu, ctxStartIntraChroma, chromaIntraModeList );
#endif

#if JVET_AD0120_LBCCP && MMLM
  estLbCcpPred( pu, ctxStartIntraChroma, chromaIntraModeList, lbccpCandIdx, ccpCandLbccp, miLbccpList );
#endif

#if JVET_AD0188_CCP_MERGE || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  estIntraCcpMergePred( pu, ctxStartIntraChroma, chromaIntraModeList, candList
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
    , fusionList
#endif
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
    , numPosAdjust, ccpMergeAdjustCandList
#endif
  );
#endif

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  estDecodeDerivedCcpPred( pu, ctxStartIntraChroma, chromaIntraModeList );
#endif

  std::stable_sort( chromaIntraModeList.begin(), chromaIntraModeList.end(), []( const ChromaIntraPredictionModeInfo& l, const ChromaIntraPredictionModeInfo& r ) { return l.cost < r.cost; } );

  const int chromaIntraModeListSize = ( int ) chromaIntraModeList.size();
  int numRdChecksForChromaIntraModes = std::min( chromaIntraModeListSize, MAX_CHROMA_INTRA_RD_CHECKS );

  // save the dist
  Distortion baseDist = cs.dist;

  const bool testBDPCM = CU::bdpcmAllowed( cu, COMPONENT_Cb ) && cu.mtsFlag == 0 && cu.lfnstIdx == 0;

  auto resetChromaSyntax = []( PredictionUnit& pu )
  {
#if INTRA_CHROMA_CCCM
    pu.cccmFlag = 0;
    pu.cccmNoSubFlag = 0;
    pu.cccmMultiFilterIdx = 0;
#endif
#if DIMD
    pu.isChromaFusion = false;
#endif
#if JVET_AA0126_GLM
    pu.glmIdc = 0;
#endif
#if JVET_AD0120_LBCCP
    pu.lbccpFlag = 0;
#endif
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
    pu.ccpMergeAdjustFlag = 0;
#endif
#if JVET_AD0188_CCP_MERGE
    pu.idxIntraCcpMerge = 0;
    pu.curCand = {};
#endif
#if TMRL_CHROMA
    pu.chromaMrlIdx = 0;
    pu.chromaTmrlFlag = false;
    pu.chromaTmrlIdx = 0;
#endif
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
    pu.decoderDerivedNonLocalCCPFusion = 0;
    pu.decoderDerivedCcpMode = 0;
#endif
#if JVET_Z0050_CCLM_SLOPE
    pu.cclmOffsets.setAllZero();
#endif
  };

  auto storeBestChromaSyntax = [&]( PredictionUnit& pu, double cost, Distortion dist )
  {
    bestCost = cost;
    bestDist = dist;
    bestMode = pu.intraDir[ ChannelType::CHROMA ];
    bestBDPCMMode = cu.bdpcmModeChroma;
#if DIMD
    isChromaFusion = pu.isChromaFusion;
#endif
#if JVET_AD0188_CCP_MERGE
    bestIntraCcpModel = pu.curCand;
    bestNonAdjCccm = pu.idxIntraCcpMerge;
#endif
#if TMRL_CHROMA
    bestChromaTmrlFlag = pu.chromaTmrlFlag;
    bestChromaTmrlIdx = pu.chromaTmrlIdx;
#endif
#if JVET_Z0050_CCLM_SLOPE
    bestCclmOffsets = pu.cclmOffsets;
#endif
#if INTRA_CHROMA_CCCM
    bestCccmMode = pu.cccmFlag;
    bestNoSubCccm = pu.cccmNoSubFlag;
    bestCccmMultiFilterIdx = pu.cccmMultiFilterIdx;
#endif
#if JVET_AA0126_GLM
    bestGlmIdc = pu.glmIdc;
    //bestIntraCcpModel.glmIdc = pu.glmIdc; // it is not used
#endif
#if JVET_AD0120_LBCCP
    bestLbccpFlag = pu.lbccpFlag;
#endif
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
    bestCcpMergeAdjustFlag = pu.ccpMergeAdjustFlag;
#endif
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
    bestDdNonLocalMergeFusion = pu.decoderDerivedNonLocalCCPFusion;
    bestDecoderDerivedCcpMode = pu.decoderDerivedCcpMode;
#endif
  };

  resetChromaSyntax( pu );

  for( int32_t mode = minMode - ( 2 * int( testBDPCM ) ); mode < numRdChecksForChromaIntraModes; mode++ )
  {

    ChromaIntraPredictionModeInfo* chromaIntraCandidate = mode < 0 ? nullptr : &chromaIntraModeList[ mode ];

    if( mode >= MIN_CHROMA_INTRA_RD_CHECKS && chromaIntraModeList[ mode ].cost >= 1.05 * chromaIntraModeList[ 0 ].cost )
    {
      break;
    }

    int chromaIntraMode;
    PelUnitBuf predStorage;

#if INTRA_CHROMA_CCCM
    int currCccmModeIndex = -1;
#endif
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
    bool biasCondition = false;
#endif

    cu.bdpcmModeChroma = BdpcmMode::NONE;
    if( mode < 0 )
    {
      cu.bdpcmModeChroma = BdpcmMode( -mode );
#if JVET_AH0136_CHROMA_REORDERING
      chromaIntraMode = cu.bdpcmModeChroma == BdpcmMode::VER ? VER_IDX : HOR_IDX;
#else
      chromaIntraMode = cu.bdpcmModeChroma == BdpcmMode::VER ? chromaCandModes[ 1 ] : chromaCandModes[ 2 ];
#endif
    }
#if JVET_AD0120_LBCCP
    else if( chromaIntraCandidate->ccpModeIndex == 11 )
    {
      chromaIntraMode = MMLM_CHROMA_IDX;
      pu.lbccpFlag = 1;

      LbCcpModeInfo& lbCcpCandidate = miLbccpList[ chromaIntraCandidate->intraModeIndex ];

      pu.cccmFlag = lbCcpCandidate.isCccm;
      pu.cccmNoSubFlag = lbCcpCandidate.isCccmNoSub;
      pu.cccmMultiFilterIdx = lbCcpCandidate.cccmMultiFilterIdx;
      pu.curCand = ccpCandLbccp[ lbCcpCandidate.bufIdx ];

      predStorage = m_lbccpStorage[ lbCcpCandidate.bufIdx ].getBuf( localUnitArea );
    }
#endif
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
    else if( chromaIntraCandidate->ccpModeIndex == 15 )
    {
      const int idx = chromaIntraCandidate->intraModeIndex;
      pu.decoderDerivedCcpMode = idx + 1;

      DecoderDerivedCcpCandidate& decoderDerivedCcpCandidate = m_decoderDerivedCcpList[ idx ];

      chromaIntraMode = decoderDerivedCcpCandidate.lmIndex;
      pu.cccmFlag = decoderDerivedCcpCandidate.isCccm;
      pu.curCand = decoderDerivedCcpCandidate.ddccpCand;
#if JVET_AD0120_LBCCP
      pu.lbccpFlag = decoderDerivedCcpCandidate.isLbccp;
#endif
      biasCondition = true;

      predStorage = m_ddCcpStorageTemp;
    }
    else if( chromaIntraCandidate->ccpModeIndex == 22 )
    {
      chromaIntraMode = LM_CHROMA_IDX;
      pu.idxIntraCcpMerge = 1;

      const int ccpFusionIdx = chromaIntraCandidate->intraModeIndex;

      pu.decoderDerivedNonLocalCCPFusion = ccpFusionIdx + 1;
      pu.curCand = candList[ fusionList[ 2 * ccpFusionIdx ] ];

      predStorage = m_ccpFusionStorage[ ccpFusionIdx ].getBuf( localUnitArea );
    }
#endif
#if INTRA_CHROMA_CCCM
    else if( chromaIntraCandidate->ccpModeIndex >= 1 && chromaIntraCandidate->ccpModeIndex <= NUM_CCCM_MODES )
    {
      const int ccpIdx = chromaIntraCandidate->intraModeIndex;
      const int cccmIdx = chromaIntraCandidate->ccpModeIndex - 1;

      currCccmModeIndex = ccpIdx * NUM_CCCM_MODES + cccmIdx;

      chromaIntraMode = ccpModeCandidates[ ccpIdx ];
      const int cccmMode = cccmModeCandidates[ cccmIdx ];

      if( chromaIntraMode == LM_CHROMA_IDX
#if MMLM
        || chromaIntraMode == MMLM_CHROMA_IDX
#endif
        )
      {
        pu.cccmFlag = 1;
      }
      else if( chromaIntraMode == MDLM_L_IDX
#if MMLM
        || chromaIntraMode == MMLM_L_IDX
#endif
        )
      {
        pu.cccmFlag = 2;
      }
      else if( chromaIntraMode == MDLM_T_IDX
#if MMLM
        || chromaIntraMode == MMLM_T_IDX
#endif
        )
      {
        pu.cccmFlag = 3;
      }
      else
      {
        pu.cccmFlag = 1;
      }

      if( cccmMode == CCCM_NOSUB_MODE )
      {
        pu.cccmMultiFilterIdx = 0;
        pu.cccmNoSubFlag = 1;
      }
      else
      {
        pu.cccmMultiFilterIdx = cccmMode;
        pu.cccmNoSubFlag = 0;
      }

      predStorage = m_cccmStorageTemp[ ccpIdx ][ cccmIdx ];

#if JVET_AD0188_CCP_MERGE
      if( pu.cs->slice->isIntra() )
      {
        pu.curCand = m_cccmParamsStorage[ ccpIdx ][ cccmIdx ];
      }
#endif
    }
#endif
#if JVET_AA0126_GLM
    else if( chromaIntraCandidate->ccpModeIndex == 16 )
    {
      chromaIntraMode = chromaIntraCandidate->intraModeIndex;
      pu.glmIdc = satdGlmIdcBest[ chromaIntraMode - LM_CHROMA_IDX ];

      const int predModeIdx = chromaIntraMode == LM_CHROMA_IDX ? 0 : ( chromaIntraMode == MDLM_L_IDX ? 1 : 2 );

      predStorage = m_glmStorage[ predModeIdx ][ pu.glmIdc - 1 ].getBuf( localUnitArea );

#if JVET_AD0188_CCP_MERGE
      if( pu.cs->slice->isIntra() )
      {
        pu.curCand = m_glmParamsStorage[ predModeIdx ][ pu.glmIdc - 1 ];
      }
#endif
    }
#endif
#if JVET_AD0188_CCP_MERGE
    else if( chromaIntraCandidate->ccpModeIndex == 21 )
    {
      chromaIntraMode = LM_CHROMA_IDX;
      const int nonAdjCccmCand = chromaIntraCandidate->intraModeIndex;

      pu.idxIntraCcpMerge = nonAdjCccmCand + 1;
      pu.curCand = candList[ nonAdjCccmCand ];

      predStorage = m_intraCcpMergeStorage[ nonAdjCccmCand ].getBuf( localUnitArea );
    }
#endif
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
    else if( chromaIntraCandidate->ccpModeIndex == 51 )
    {
      chromaIntraMode = LM_CHROMA_IDX;
      const int nonAdjCccmCand = chromaIntraCandidate->intraModeIndex;

      pu.ccpMergeAdjustFlag = nonAdjCccmCand >= numPosAdjust ? 2 : 1;
      pu.idxIntraCcpMerge = ( nonAdjCccmCand % numPosAdjust ) + 1;
      pu.curCand = ccpMergeAdjustCandList[ nonAdjCccmCand ];

      predStorage = m_ccpMergeAdjustStorage[ nonAdjCccmCand ].getBuf( localUnitArea );
    }
#endif
#if DIMD
    else if( chromaIntraCandidate->ccpModeIndex == 41 )
    {
#if JVET_AH0136_CHROMA_REORDERING
      chromaIntraMode = chromaIntraCandidate->intraModeIndex;
#else
      chromaIntraMode = DIMD_CHROMA_IDX;
#endif
      pu.isChromaFusion = true;
#if INTRA_CHROMA_PREDICTOR_REUSE
      predStorage = m_dimdFusionStorageTemp;
#if JVET_AD0188_CCP_MERGE
      if( pu.cs->slice->isIntra() )
      {
        pu.curCand = m_dimdFusionCcpParamsStorage;
      }
#endif
#endif
    }
#endif
#if JVET_Z0050_CCLM_SLOPE
    else if( chromaIntraCandidate->ccpModeIndex == 31 )
    {
      int predModeIdx = chromaIntraCandidate->intraModeIndex;

      chromaIntraMode = predModeIdx + LM_CHROMA_IDX;
      pu.cclmOffsets = satdCclmOffsetsBest[ predModeIdx ];

#if MMLM
      predModeIdx = predModeIdx * 3;
#else
      predModeIdx = predModeIdx * 2;
#endif

      CHECK( predModeIdx >= NUM_CCP_MODES_IN_CCLM_SLOPE_ADJ, "cclm slope adj pred buf storage index out of range" );
      predStorage = m_cclmSlopeAdjStorage[ predModeIdx ].getBuf( localUnitArea );
    }
#endif
#if TMRL_CHROMA
    else if( chromaIntraCandidate->ccpModeIndex == 12 )
    {
      // to do
      continue;
    }
#endif
    else
    {
      chromaIntraMode = chromaIntraCandidate->intraModeIndex;
      cu.bdpcmModeChroma = BdpcmMode::NONE;

      if( PU::isLMCMode( chromaIntraMode ) && ( !PU::isLMCModeEnabled( pu, chromaIntraMode ) || cu.slice->getDisableLmChromaCheck() ) )
      {
        continue;
      }
#if DIMD
      if( chromaIntraMode == DIMD_CHROMA_IDX && !cu.slice->getSPS()->getUseDimd() ) // when DIMD is disabled, then DIMD_CHROMA is disabled.
      {
        continue;
      }
#endif

#if INTRA_CHROMA_PREDICTOR_REUSE
      predStorage = m_normalChromaModesStorageTemp[chromaIntraMode];
#if JVET_AD0188_CCP_MERGE
      if( pu.cs->slice->isIntra() && PU::isLMCMode( chromaIntraMode ) )
      {
        pu.curCand = m_cclmCcpParamsStorage[ chromaIntraMode - LM_CHROMA_IDX ];
      }
      else
      {
        pu.curCand = {};
      }
#endif 
#endif
    }

    cs.setDecomp( pu.Cb(), false );
    cs.dist = baseDist;

    //----- restore context models -----
    m_CABACEstimator->getCtx() = ctxStart;

    //----- chroma coding -----
    pu.intraDir[ ChannelType::CHROMA ] = chromaIntraMode;

    xRecurIntraChromaCodingQT( cs, partitioner
#if INTRA_CHROMA_ENCODER_OPT
      , predStorage
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
      , pcInterPred
#endif
    );

    if( cs.sps->getTransformSkipEnabledFlag() )
    {
      m_CABACEstimator->getCtx() = ctxStart;
    }

    uint64_t fracBits = xGetIntraFracBitsQT( cs, partitioner, false, true, -1 );
    Distortion dist = cs.dist;
    double     cost = m_pcRdCost->calcRdCost( fracBits, dist - baseDist );

#if INTRA_CHROMA_CCCM
    if( currCccmModeIndex >= 0 )
    {
      if( cost < m_rdCccmBestCost[ currCccmModeIndex ] )
      {
        m_rdCccmBestCost[ currCccmModeIndex ] = cost;
      }
    }
#endif

    //----- compare -----
#if GDR_ENABLED
    bool allOk = cost < bestCost;

    if( m_pcEncCfg->getGdrEnabled() )
    {
      allOk = allOk && bestCost && isValidIntraPredChroma( pu, ( int ) PU::getCoLocatedIntraLumaMode( pu ), chromaIntraMode );
    }

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
    if( allOk && biasCondition )
    {
      allOk = cs.slice->getSliceType() == I_SLICE || dist < 1.1 * bestDistBeforeDdccp;
    }
#endif

    if( allOk )
#else
    if( cost < bestCost
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
      && ( !biasCondition || ( biasCondition && ( cs.slice->getSliceType() == I_SLICE || dist < 1.1 * bestDistBeforeDdccp ) )
#endif
        )
#endif
    {
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
      if( dist < bestDistBeforeDdccp )
      {
        bestDistBeforeDdccp = dist;
      }
#endif
      for( uint32_t i = getFirstComponentOfChannel( ChannelType::CHROMA ); i < numberValidComponents; i++ )
      {
        const CompArea& area = pu.blocks[ i ];

        saveCS.getRecoBuf( area ).copyFrom( cs.getRecoBuf( area ) );
#if KEEP_PRED_AND_RESI_SIGNALS
        saveCS.getPredBuf( area ).copyFrom( cs.getPredBuf( area ) );
        saveCS.getResiBuf( area ).copyFrom( cs.getResiBuf( area ) );
#endif
        saveCS.getPredBuf( area ).copyFrom( cs.getPredBuf( area ) );
        cs.picture->getPredBuf( area ).copyFrom( cs.getPredBuf( area ) );
#if !INTRA_CHROMA_CCCM
        cs.picture->getRecoBuf( area ).copyFrom( cs.getRecoBuf( area ) );
#endif

        for( uint32_t j = 0; j < saveCS.tus.size(); j++ )
        {
          saveCS.tus[ j ]->copyComponentFrom( *orgTUs[ j ], area.compID );
        }
      }

      storeBestChromaSyntax( pu, cost, dist );
    }

    resetChromaSyntax( pu );
  }

#if TMRL_CHROMA
  if( PU::hasChromaTmrl( pu ) && pu.cs->sps->getUseTmrl() )
  {
    PelUnitBuf chromaMrlStorage[ CHROMA_TMRL_LIST_SIZE ];
    for( uint32_t i = 0; i < CHROMA_TMRL_LIST_SIZE; i++ )
    {
      chromaMrlStorage[ i ] = m_chromaMrlStorage[ i ].getBuf( localUnitArea );
    }

    bool mrlIsEnable[ CHROMA_TMRL_LIST_SIZE ];
    int32_t mrlMap[ CHROMA_TMRL_LIST_SIZE ][ 2 ];
    double satdChromaMrlCost[ CHROMA_TMRL_LIST_SIZE ];
    int satdChromaMrlList[ CHROMA_TMRL_LIST_SIZE ];
    const double sqrtLambdaForFirstPass = m_pcRdCost->getMotionLambda() * FRAC_BITS_SCALE;

    for( int i = 0; i < CHROMA_TMRL_LIST_SIZE; i++ )
    {
      mrlIsEnable[ i ] = false;
      mrlMap[ i ][ 0 ] = mrlMap[ i ][ 1 ] = 0;
      satdChromaMrlCost[ i ] = MAX_DOUBLE;
      satdChromaMrlList[ i ] = i;
    }

    Distortion sad = 0;
    Distortion sadCb = 0, satdCb = 0;
    Distortion sadCr = 0, satdCr = 0;
    CodingStructure& cs = *( pu.cs );
    DistParam distParamSadCb, distParamSatdCb;
    DistParam distParamSadCr, distParamSatdCr;

    m_pcRdCost->setDistParam( distParamSadCb, cs.getOrgBuf( pu.Cb() ), chromaMrlStorage[ 0 ].Cb(), pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cb, false );
    m_pcRdCost->setDistParam( distParamSatdCb, cs.getOrgBuf( pu.Cb() ), chromaMrlStorage[ 0 ].Cb(), pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cb, true );
    m_pcRdCost->setDistParam( distParamSadCr, cs.getOrgBuf( pu.Cr() ), chromaMrlStorage[ 0 ].Cr(), pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cr, false );
    m_pcRdCost->setDistParam( distParamSatdCr, cs.getOrgBuf( pu.Cr() ), chromaMrlStorage[ 0 ].Cr(), pu.cs->sps->getBitDepth( ChannelType::CHROMA ), COMPONENT_Cr, true );

    distParamSadCb.applyWeight = false;
    distParamSatdCb.applyWeight = false;
    distParamSadCr.applyWeight = false;
    distParamSatdCr.applyWeight = false;

    pu.chromaTmrlFlag = true;
    for( auto multiRefIdx : CHROMA_MULTI_REF_LINE_IDX )
    {
      pu.chromaMrlIdx = multiRefIdx;
      initIntraPatternChType( cu, pu.Cb() );
      initIntraPatternChType( cu, pu.Cr() );

      for( auto i = 0; i < CHROMA_TMRL_LIST_SIZE; i++ )
      {
        if( m_chromaTmrlList[ i ].multiRefIdx != multiRefIdx )
        {
          continue;
        }
        pu.intraDir[ ChannelType::CHROMA ] = m_chromaTmrlList[ i ].intraDir;
        pu.chromaTmrlIdx = i;
        initPredIntraParams( pu, pu.Cb(), *pu.cs->sps );
        predIntraAng( COMPONENT_Cb, chromaMrlStorage[ i ].Cb(), pu );
        initPredIntraParams( pu, pu.Cr(), *pu.cs->sps );
        predIntraAng( COMPONENT_Cr, chromaMrlStorage[ i ].Cr(), pu );

        distParamSadCb.cur = chromaMrlStorage[ i ].Cb();
        distParamSatdCb.cur = chromaMrlStorage[ i ].Cb();
        distParamSadCr.cur = chromaMrlStorage[ i ].Cr();
        distParamSatdCr.cur = chromaMrlStorage[ i ].Cr();

        sadCb = distParamSadCb.distFunc( distParamSadCb ) * 2;
        satdCb = distParamSatdCb.distFunc( distParamSatdCb );
        sad = std::min( sadCb, satdCb );
        sadCr = distParamSadCr.distFunc( distParamSadCr ) * 2;
        satdCr = distParamSatdCr.distFunc( distParamSatdCr );
        sad += std::min( sadCr, satdCr );

        m_CABACEstimator->getCtx() = ctxStart;
        m_CABACEstimator->resetBits();
        m_CABACEstimator->intraChromaTmrl( pu );
        uint64_t estbits = m_CABACEstimator->getEstFracBits();
        double   curCost = ( double ) sad + sqrtLambdaForFirstPass * ( double ) estbits;

        mrlMap[ i ][ 0 ] = pu.intraDir[ ChannelType::CHROMA ];
        mrlMap[ i ][ 1 ] = pu.chromaMrlIdx;
        satdChromaMrlCost[ i ] = curCost;
        mrlIsEnable[ i ] = true;
      }
    }

    for( int i = 0; i < 1; i++ )
    {
      for( int j = i + 1; j < CHROMA_TMRL_LIST_SIZE; j++ )
      {
        if( satdChromaMrlCost[ j ] < satdChromaMrlCost[ i ] )
        {
          std::swap( satdChromaMrlList[ i ], satdChromaMrlList[ j ] );
          std::swap( satdChromaMrlCost[ i ], satdChromaMrlCost[ j ] );
        }
      }
    }

    for( int i = 1; i < CHROMA_TMRL_LIST_SIZE; i++ )
    {
      mrlIsEnable[ satdChromaMrlList[ i ] ] = false;
    }
    for( int32_t lstIdx = 0; lstIdx < 1; lstIdx++ )
    {
      int iModedx = satdChromaMrlList[ lstIdx ];
      pu.chromaTmrlIdx = iModedx;
      if( !mrlIsEnable[ iModedx ] )
      {
        break;
      }
      int chromaIntraMode = mrlMap[ iModedx ][ 0 ];
      pu.chromaMrlIdx = mrlMap[ iModedx ][ 1 ];
      cs.setDecomp( pu.Cb(), false );
      cs.dist = baseDist;
      //----- restore context models -----
      m_CABACEstimator->getCtx() = ctxStart;

      //----- chroma coding -----
      pu.intraDir[ ChannelType::CHROMA ] = chromaIntraMode;
      xRecurIntraChromaCodingQT( cs, partitioner,
        chromaMrlStorage[ iModedx ]
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
        , pcInterPred
#endif
      );

      if( cs.sps->getTransformSkipEnabledFlag() )
      {
        m_CABACEstimator->getCtx() = ctxStart;
      }

      uint64_t fracBits = xGetIntraFracBitsQT( cs, partitioner, false, true, -1 );
      Distortion dist = cs.dist;
      double    cost = m_pcRdCost->calcRdCost( fracBits, dist - baseDist );

      //----- compare -----
      if( cost < bestCost )
      {
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        if( dist < bestDistBeforeDdccp )
        {
          bestDistBeforeDdccp = dist;
        }
#endif
        for( uint32_t i = getFirstComponentOfChannel( ChannelType::CHROMA ); i < numberValidComponents; i++ )
        {
          const CompArea& area = pu.blocks[ i ];

          saveCS.getRecoBuf( area ).copyFrom( cs.getRecoBuf( area ) );
#if KEEP_PRED_AND_RESI_SIGNALS
          saveCS.getPredBuf( area ).copyFrom( cs.getPredBuf( area ) );
          saveCS.getResiBuf( area ).copyFrom( cs.getResiBuf( area ) );
#endif
          saveCS.getPredBuf( area ).copyFrom( cs.getPredBuf( area ) );
          cs.picture->getPredBuf( area ).copyFrom( cs.getPredBuf( area ) );
#if JVET_Z0118_GDR
          cs.updateReconMotIPM( area );
#else
          cs.picture->getRecoBuf( area ).copyFrom( cs.getRecoBuf( area ) );
#endif

          for( uint32_t j = 0; j < saveCS.tus.size(); j++ )
          {
            saveCS.tus[ j ]->copyComponentFrom( *orgTUs[ j ], area.compID );
          }
        }

        bestCost = cost;
        bestDist = dist;
        bestMode = chromaIntraMode;
        bestBDPCMMode = cu.bdpcmModeChroma;
#if DIMD
        isChromaFusion = pu.isChromaFusion;
#endif
#if JVET_AD0188_CCP_MERGE
        bestIntraCcpModel = pu.curCand;
        bestNonAdjCccm = pu.idxIntraCcpMerge;
#endif
        bestChromaTmrlFlag = pu.chromaTmrlFlag;
        bestChromaTmrlIdx = pu.chromaTmrlIdx;
#if JVET_Z0050_CCLM_SLOPE
        bestCclmOffsets = pu.cclmOffsets;
#endif
#if INTRA_CHROMA_CCCM
        bestCccmMode = pu.cccmFlag;
        bestNoSubCccm = pu.cccmNoSubFlag;
        bestCccmMultiFilterIdx = pu.cccmMultiFilterIdx;
#endif
#if JVET_AA0126_GLM
        bestGlmIdc = pu.glmIdc;
        bestIntraCcpModel.glmIdc = pu.glmIdc;
#endif
#if JVET_AD0120_LBCCP
        bestLbccpFlag = pu.lbccpFlag;
#endif
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
        bestCcpMergeAdjustFlag = pu.ccpMergeAdjustFlag;
#endif
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        bestDdNonLocalMergeFusion = pu.decoderDerivedNonLocalCCPFusion;
        bestDecoderDerivedCcpMode = pu.decoderDerivedCcpMode;
#endif
#if JVET_Z0050_CCLM_SLOPE
        bestCclmOffsets = pu.cclmOffsets;
#endif
      }
    }
    pu.chromaMrlIdx = 0;
    pu.chromaTmrlFlag = false;
    pu.chromaTmrlIdx = 0;
    initPredIntraParams( pu, pu.Cb(), *pu.cs->sps );
    Pel* refBufUnfiltered = m_refBuffer[ COMPONENT_Cb ][ PRED_BUF_UNFILTERED ];
    xFillReferenceSamples( cs.picture->getRecoBuf( cu.Cb() ), refBufUnfiltered, cu.Cb(), cu );
    initPredIntraParams( pu, pu.Cr(), *pu.cs->sps );
    refBufUnfiltered = m_refBuffer[ COMPONENT_Cr ][ PRED_BUF_UNFILTERED ];
    xFillReferenceSamples( cs.picture->getRecoBuf( cu.Cr() ), refBufUnfiltered, cu.Cr(), cu );
  }
#endif

#if INTRA_CHROMA_CCCM
  if( bestCost < m_rdIntraChromaBestCost )
  {
    m_rdIntraChromaBestCost = bestCost;
  }

  for( int ccpModeIdx = 0; ccpModeIdx < TOTAL_NUM_CCCM_MODES; ccpModeIdx++ )
  {
    if( m_rdCccmBestCost[ ccpModeIdx ] >= 1.15 * m_rdIntraChromaBestCost )
    {
      m_rdCccmModeEnabled[ ccpModeIdx ] = false;
    }
  }
#endif

  for( uint32_t i = getFirstComponentOfChannel( ChannelType::CHROMA ); i < numberValidComponents; i++ )
  {
    const CompArea& area = pu.blocks[ i ];

    cs.getRecoBuf( area ).copyFrom( saveCS.getRecoBuf( area ) );
#if KEEP_PRED_AND_RESI_SIGNALS
    cs.getPredBuf( area ).copyFrom( saveCS.getPredBuf( area ) );
    cs.getResiBuf( area ).copyFrom( saveCS.getResiBuf( area ) );
#endif
    cs.getPredBuf( area ).copyFrom( saveCS.getPredBuf( area ) );
    cs.picture->getPredBuf( area ).copyFrom( cs.getPredBuf( area ) );

    cs.picture->getRecoBuf( area ).copyFrom( cs.getRecoBuf( area ) );

    for( uint32_t j = 0; j < saveCS.tus.size(); j++ )
    {
      orgTUs[ j ]->copyComponentFrom( *saveCS.tus[ j ], area.compID );
    }
  }

  pu.intraDir[ ChannelType::CHROMA ] = bestMode;
  cs.dist = bestDist;
  cu.bdpcmModeChroma = bestBDPCMMode;
#if DIMD
  pu.isChromaFusion = isChromaFusion;
#endif
#if TMRL_CHROMA
  pu.chromaTmrlFlag = bestChromaTmrlFlag;
  pu.chromaTmrlIdx = bestChromaTmrlIdx;
#endif
#if INTRA_CHROMA_CCCM
  pu.cccmFlag = bestCccmMode;
  pu.cccmNoSubFlag = bestNoSubCccm;
  pu.cccmMultiFilterIdx = bestCccmMultiFilterIdx;
#endif
#if JVET_Z0050_CCLM_SLOPE
  pu.cclmOffsets = bestCclmOffsets;
#endif
#if JVET_AA0126_GLM
  pu.glmIdc = bestGlmIdc;
#endif
#if JVET_AD0188_CCP_MERGE
  pu.idxIntraCcpMerge = bestNonAdjCccm;
  pu.curCand = bestIntraCcpModel;
#endif
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  pu.ccpMergeAdjustFlag = bestCcpMergeAdjustFlag;
#endif
#if JVET_AD0120_LBCCP
  pu.lbccpFlag = bestLbccpFlag;
#endif
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  pu.decoderDerivedCcpMode = bestDecoderDerivedCcpMode;
  pu.decoderDerivedNonLocalCCPFusion = bestDdNonLocalMergeFusion;

#if !DDCCP_CCP_MODEL_STORAGE_FIX
  // This is a needed hack, since Decoder Derived CCP implementation rewrites the model and possibly other PU parameters, so the best storage is wrong.
  if( pu.decoderDerivedCcpMode )
  {
#if INTRA_CHROMA_CCCM
    pu.cccmFlag = 0;
#endif
    pu.curCand = m_decoderDerivedCcpList[ 0 ].ddccpCand;
  }
#endif
#endif

  //----- restore context models -----
  m_CABACEstimator->getCtx() = ctxStart;
}

#if JVET_Z0050_CCLM_SLOPE
void IntraSearch::xFindBestCclmDeltaSlopeSATD(PredictionUnit &pu, ComponentID compID, int cclmModel, int &deltaBest, int64_t &sadBest)
{

  CodingStructure& cs = *(pu.cs);
  CompArea       area = compID == COMPONENT_Cb ? pu.Cb() : pu.Cr();
  PelBuf       orgBuf = cs.getOrgBuf(area);
  PelBuf      predBuf = cs.getPredBuf(area);
  int       maxOffset = 4;
  int            mode = pu.intraDir[ChannelType::CHROMA];

  DistParam distParamSad;
  DistParam distParamSatd;

  m_pcRdCost->setDistParam(distParamSad, orgBuf, predBuf, pu.cs->sps->getBitDepth(ChannelType::CHROMA), compID, false);
  m_pcRdCost->setDistParam(distParamSatd, orgBuf, predBuf, pu.cs->sps->getBitDepth(ChannelType::CHROMA), compID, true);

  distParamSad.applyWeight = false;
  distParamSatd.applyWeight = false;
  const UnitArea localUnitArea(cs.area.chromaFormat, Area(0, 0, (pu.Cb().width) << 1, (pu.Cb().height) << 1));
  PelUnitBuf cclmSlopeAdjStorage[NUM_CCP_MODES_IN_CCLM_SLOPE_ADJ];

  sadBest = -1;
  int predModeIdx = mode - LM_CHROMA_IDX;
#if MMLM
  predModeIdx = predModeIdx * 2 + cclmModel;
#endif

  // Search positive offsets
  for (int offset = 0; offset <= maxOffset; offset++)
  {
    pu.cclmOffsets.setOffset(compID, cclmModel, offset);

    predIntraChromaLM(compID, predBuf, pu, area, mode);
    int64_t sad = distParamSad.distFunc(distParamSad) * 2;
    int64_t satd = distParamSatd.distFunc(distParamSatd);
    int64_t sadThis = std::min(sad, satd);

    if (sadBest == -1 || sadThis < sadBest)
    {
      sadBest = sadThis;
      deltaBest = offset;
      cclmSlopeAdjStorage[predModeIdx] = m_cclmSlopeAdjStorage[predModeIdx].getBuf(localUnitArea);
      cclmSlopeAdjStorage[predModeIdx].bufs[compID].copyFrom(predBuf);
    }
    else
    {
      break;
    }
  }

  // Search negative offsets only if positives didn't help
  if (deltaBest == 0)
  {
    for (int offset = -1; offset >= -maxOffset; offset--)
    {
      pu.cclmOffsets.setOffset(compID, cclmModel, offset);

      predIntraChromaLM(compID, predBuf, pu, area, mode);

      int64_t sad = distParamSad.distFunc(distParamSad) * 2;
      int64_t satd = distParamSatd.distFunc(distParamSatd);
      int64_t sadThis = std::min(sad, satd);

      if (sadThis < sadBest)
      {
        sadBest = sadThis;
        deltaBest = offset;
        cclmSlopeAdjStorage[predModeIdx] = m_cclmSlopeAdjStorage[predModeIdx].getBuf(localUnitArea);
        cclmSlopeAdjStorage[predModeIdx].bufs[compID].copyFrom(predBuf);
      }
      else
      {
        break;
      }
    }
  }
}
#endif
#if JVET_AA0126_GLM
void IntraSearch::xFindBestGlmIdcSATD(PredictionUnit &pu, ComponentID compID, int &idcBest, int64_t &sadBest)
{
  CodingStructure& cs = *(pu.cs);
  CompArea       area = compID == COMPONENT_Cb ? pu.Cb() : pu.Cr();
  PelBuf       orgBuf = cs.getOrgBuf(area);
  PelBuf      predBuf = cs.getPredBuf(area);
  int          maxIdc = NUM_GLM_PATTERN * NUM_GLM_MODE;
  int            mode = pu.intraDir[ChannelType::CHROMA];

  DistParam distParamSad;
  DistParam distParamSatd;

  m_pcRdCost->setDistParam(distParamSad, orgBuf, predBuf, pu.cs->sps->getBitDepth(ChannelType::LUMA), compID, false);
  m_pcRdCost->setDistParam(distParamSatd, orgBuf, predBuf, pu.cs->sps->getBitDepth(ChannelType::LUMA), compID, true);

  distParamSad.applyWeight = false;
  distParamSatd.applyWeight = false;

  sadBest = -1;

  CompArea       areacr = pu.Cr();
  PelBuf       orgBufcr = cs.getOrgBuf(areacr);
  PelBuf      predBufcr = cs.getPredBuf(areacr);

  DistParam distParamSadcr;
  DistParam distParamSatdcr;

  m_pcRdCost->setDistParam(distParamSadcr, orgBufcr, predBufcr, pu.cs->sps->getBitDepth(ChannelType::CHROMA), COMPONENT_Cr, false);
  m_pcRdCost->setDistParam(distParamSatdcr, orgBufcr, predBufcr, pu.cs->sps->getBitDepth(ChannelType::CHROMA), COMPONENT_Cr, true);

  distParamSadcr.applyWeight = false;
  distParamSatdcr.applyWeight = false;

  const UnitArea localUnitArea(cs.area.chromaFormat, Area(0, 0, (pu.Cb().width) << 1, (pu.Cb().height) << 1));
  PelUnitBuf glmStorage[NUM_CCP_MODES_IN_GLM][NUM_GLM_PATTERN * NUM_GLM_MODE];

  // Search positive idcs
  for (int idc = 0; idc <= maxIdc; idc++)
  {
    pu.glmIdc = idc;

    predIntraChromaLM(compID, predBuf, pu, area, mode);
    predIntraChromaLM(COMPONENT_Cr, predBufcr, pu, areacr, mode);

    int64_t sad = distParamSad.distFunc(distParamSad) * 2;
    int64_t satd = distParamSatd.distFunc(distParamSatd);
    int64_t sadThis = std::min(sad, satd);
    int64_t sadcr = distParamSadcr.distFunc(distParamSadcr) * 2;
    int64_t satdcr = distParamSatdcr.distFunc(distParamSatdcr);
    int64_t sadThiscr = std::min(sadcr, satdcr);
    sadThis += sadThiscr;

    if (idc > 0)
    {
      int predModeIdx = pu.intraDir[ChannelType::CHROMA] == LM_CHROMA_IDX ? 0 : (pu.intraDir[ChannelType::CHROMA] == MDLM_L_IDX ? 1 : 2);
      glmStorage[predModeIdx][idc - 1] = m_glmStorage[predModeIdx][idc - 1].getBuf(localUnitArea);
      glmStorage[predModeIdx][idc - 1].Cb().copyFrom(predBuf);
      glmStorage[predModeIdx][idc - 1].Cr().copyFrom(predBufcr);
#if JVET_AD0188_CCP_MERGE
     m_glmParamsStorage[predModeIdx][idc - 1] = pu.curCand;
#endif
    }

    if (sadBest == -1 || sadThis < sadBest)
    {
      sadBest = sadThis;
      idcBest = pu.glmIdc;
    }
  }
}
#endif

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
void IntraSearch::saveCuAreaCostInSCIPU( Area area, double cost )
{
  if( m_numCuInSCIPU < NUM_INTER_CU_INFO_SAVE )
  {
    m_cuAreaInSCIPU[m_numCuInSCIPU] = area;
    m_cuCostInSCIPU[m_numCuInSCIPU] = cost;
    m_numCuInSCIPU++;
  }
}

void IntraSearch::initCuAreaCostInSCIPU()
{
  for( int i = 0; i < NUM_INTER_CU_INFO_SAVE; i++ )
  {
    m_cuAreaInSCIPU[i] = Area();
    m_cuCostInSCIPU[i] = 0;
  }
  m_numCuInSCIPU = 0;
}
#endif

void IntraSearch::PLTSearch(CodingStructure &cs, Partitioner& partitioner, ComponentID compBegin, uint32_t numComp)
{
  CodingUnit    &cu = *cs.getCU(partitioner.chType);
  TransformUnit &tu = *cs.getTU(partitioner.chType);
  uint32_t height = cu.block(compBegin).height;
  uint32_t width = cu.block(compBegin).width;
  if (m_pcEncCfg->getLmcs() && (cs.slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag()))
  {
    cs.getPredBuf().copyFrom(cs.getOrgBuf());
    cs.getPredBuf().Y().rspSignal(m_pcReshape->getFwdLUT());
  }
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if( cu.isLocalSepTree() )
  {
    cs.prevPLT.curPLTSize[compBegin] = cs.prevPLT.curPLTSize[COMPONENT_Y];
  }
#endif
  cu.lastPLTSize[compBegin] = cs.prevPLT.curPLTSize[compBegin];
  //derive palette
  derivePLTLossy(cs, partitioner, compBegin, numComp);
  reorderPLT(cs, partitioner, compBegin, numComp);

  bool idxExist[MAXPLTSIZE + 1] = { false };
  preCalcPLTIndexRD(cs, partitioner, compBegin, numComp); // Pre-calculate distortions for each pixel
  double rdCost = MAX_DOUBLE;
  deriveIndexMap(cs, partitioner, compBegin, numComp, PLT_SCAN_HORTRAV, rdCost, idxExist); // Optimize palette index map (horizontal scan)
  if ((cu.curPLTSize[compBegin] + cu.useEscape[compBegin]) > 1)
  {
    deriveIndexMap(cs, partitioner, compBegin, numComp, PLT_SCAN_VERTRAV, rdCost, idxExist); // Optimize palette index map (vertical scan)
  }
  // Remove unused palette entries
  uint8_t newPLTSize = 0;
  int idxMapping[MAXPLTSIZE + 1];
  memset(idxMapping, -1, sizeof(int) * (MAXPLTSIZE + 1));
  for (int i = 0; i < cu.curPLTSize[compBegin]; i++)
  {
    if (idxExist[i])
    {
      idxMapping[i] = newPLTSize;
      newPLTSize++;
    }
  }
  idxMapping[cu.curPLTSize[compBegin]] = cu.useEscape[compBegin]? newPLTSize: -1;
  if (newPLTSize != cu.curPLTSize[compBegin]) // there exist unused palette entries
  { // update palette table and reuseflag
    Pel curPLTtmp[MAX_NUM_COMPONENT][MAXPLTSIZE];
    int reuseFlagIdx = 0, curPLTtmpIdx = 0, reuseEntrySize = 0;
    memset(cu.reuseflag[compBegin], false, sizeof(bool) * MAXPLTPREDSIZE);
    int compBeginTmp = compBegin;
    int numCompTmp   = numComp;
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if( cu.isLocalSepTree() )
    {
      memset(cu.reuseflag[COMPONENT_Y], false, sizeof(bool) * MAXPLTPREDSIZE);
      compBeginTmp = COMPONENT_Y;
      numCompTmp   = getNumberValidComponents(cu.chromaFormat);
    }
#endif
    for (int curIdx = 0; curIdx < cu.curPLTSize[compBegin]; curIdx++)
    {
      if (idxExist[curIdx])
      {
        for (int comp = compBeginTmp; comp < (compBeginTmp + numCompTmp); comp++)
        {
          curPLTtmp[comp][curPLTtmpIdx] = cu.curPLT[comp][curIdx];
        }

        // Update reuse flags
        if (curIdx < cu.reusePLTSize[compBegin])
        {
          bool match = false;
          for (; reuseFlagIdx < cs.prevPLT.curPLTSize[compBegin]; reuseFlagIdx++)
          {
            bool matchTmp = true;
            for (int comp = compBegin; comp < (compBegin + numComp); comp++)
            {
              matchTmp = matchTmp && (curPLTtmp[comp][curPLTtmpIdx] == cs.prevPLT.curPLT[comp][reuseFlagIdx]);
            }
            if (matchTmp)
            {
              match = true;
              break;
            }
          }
          if (match)
          {
            cu.reuseflag[compBegin][reuseFlagIdx] = true;
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
            if( cu.isLocalSepTree() )
            {
              cu.reuseflag[COMPONENT_Y][reuseFlagIdx] = true;
            }
#endif
            reuseEntrySize++;
          }
        }
        curPLTtmpIdx++;
      }
    }
    cu.reusePLTSize[compBegin] = reuseEntrySize;
    // update palette table
    cu.curPLTSize[compBegin] = newPLTSize;
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if( cu.isLocalSepTree() )
    {
      cu.curPLTSize[COMPONENT_Y] = newPLTSize;
    }
#endif
    for (int comp = compBeginTmp; comp < (compBeginTmp + numCompTmp); comp++)
    {
      memcpy( cu.curPLT[comp], curPLTtmp[comp], sizeof(Pel)*cu.curPLTSize[compBegin]);
    }
  }
  cu.useRotation[compBegin] = m_bestScanRotationMode;
  int indexMaxSize = cu.useEscape[compBegin] ? (cu.curPLTSize[compBegin] + 1) : cu.curPLTSize[compBegin];
  if (indexMaxSize <= 1)
  {
    cu.useRotation[compBegin] = false;
  }
  //reconstruct pixel
  PelBuf    curPLTIdx = tu.getcurPLTIdx(compBegin);
  for (uint32_t y = 0; y < height; y++)
  {
    for (uint32_t x = 0; x < width; x++)
    {
      curPLTIdx.at(x, y) = idxMapping[curPLTIdx.at(x, y)];
      if (curPLTIdx.at(x, y) == cu.curPLTSize[compBegin])
      {
        calcPixelPred(cs, partitioner, y, x, compBegin, numComp);
      }
      else
      {
        for (uint32_t compID = compBegin; compID < (compBegin + numComp); compID++)
        {
          CompArea area = cu.blocks[compID];
          PelBuf   recBuf = cs.getRecoBuf(area);
          uint32_t scaleX = getComponentScaleX((ComponentID)COMPONENT_Cb, cs.sps->getChromaFormatIdc());
          uint32_t scaleY = getComponentScaleY((ComponentID)COMPONENT_Cb, cs.sps->getChromaFormatIdc());
          if (compBegin != COMPONENT_Y || compID == COMPONENT_Y)
          {
            recBuf.at(x, y) = cu.curPLT[compID][curPLTIdx.at(x, y)];
          }
          else if (compBegin == COMPONENT_Y && compID != COMPONENT_Y && y % (1 << scaleY) == 0 && x % (1 << scaleX) == 0)
          {
            recBuf.at(x >> scaleX, y >> scaleY) = cu.curPLT[compID][curPLTIdx.at(x, y)];
          }
        }
      }
    }
  }
#if !NN_LF_UNIFIED
  cs.getPredBuf().fill(0);
#endif
  cs.getResiBuf().fill(0);
  cs.getOrgResiBuf().fill(0);

  cs.fracBits = MAX_UINT;
  cs.cost = MAX_DOUBLE;
  Distortion distortion = 0;
  for (uint32_t comp = compBegin; comp < (compBegin + numComp); comp++)
  {
    const ComponentID compID = ComponentID(comp);
    CPelBuf reco = cs.getRecoBuf(compID);
    CPelBuf org = cs.getOrgBuf(compID);
#if WCG_EXT
    if (m_pcEncCfg->getLumaLevelToDeltaQPMapping().isEnabled() || (
      m_pcEncCfg->getLmcs() && (cs.slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())))
    {
      const CPelBuf orgLuma = cs.getOrgBuf(cs.area.blocks[COMPONENT_Y]);

      if (compID == COMPONENT_Y && !(m_pcEncCfg->getLumaLevelToDeltaQPMapping().isEnabled()))
      {
        const CompArea &areaY = cu.Y();

        CompArea tmpArea1(COMPONENT_Y, areaY.chromaFormat, Position(0, 0), areaY.size());
        PelBuf   tmpRecLuma = m_tmpStorageCtu.getBuf(tmpArea1);
        tmpRecLuma.copyFrom(reco);
        tmpRecLuma.rspSignal(m_pcReshape->getInvLUT());
        distortion += m_pcRdCost->getDistPart(org, tmpRecLuma, cs.sps->getBitDepth(toChannelType(compID)), compID,
                                              DFuncWtd::SSE_WTD, orgLuma);
      }
      else
      {
        distortion += m_pcRdCost->getDistPart(org, reco, cs.sps->getBitDepth(toChannelType(compID)), compID,
                                              DFuncWtd::SSE_WTD, orgLuma);
      }
    }
    else
#endif
    {
      distortion += m_pcRdCost->getDistPart(org, reco, cs.sps->getBitDepth(toChannelType(compID)), compID, DFunc::SSE);
    }
  }

  cs.dist += distortion;
  const CompArea &area = cu.blocks[compBegin];
  cs.setDecomp(area);
  cs.picture->getRecoBuf(area).copyFrom(cs.getRecoBuf(area));
#if NN_LF_UNIFIED
  cs.getPredBuf().copyFrom(cs.getRecoBuf());
#endif
}

void IntraSearch::calcPixelPredRD(CodingStructure& cs, Partitioner& partitioner, Pel* orgBuf, Pel* paPixelValue, Pel* paRecoValue, ComponentID compBegin, uint32_t numComp)
{
  CodingUnit &cu = *cs.getCU(partitioner.chType);
  TransformUnit &tu = *cs.getTU(partitioner.chType);

  int qp[3];
  int qpRem[3];
  int qpPer[3];
  int quantiserScale[3];
  int quantiserRightShift[3];
  int rightShiftOffset[3];
  int invquantiserRightShift[3];
  int add[3];

  for (uint32_t ch = compBegin; ch < (compBegin + numComp); ch++)
  {
    QpParam cQP(tu, ComponentID(ch));
    qp[ch] = cQP.Qp(true);
    qpRem[ch] = qp[ch] % 6;
    qpPer[ch] = qp[ch] / 6;
    quantiserScale[ch] = g_quantScales[0][qpRem[ch]];
    quantiserRightShift[ch] = QUANT_SHIFT + qpPer[ch];
    rightShiftOffset[ch] = 1 << (quantiserRightShift[ch] - 1);
    invquantiserRightShift[ch] = IQUANT_SHIFT;
    add[ch] = 1 << (invquantiserRightShift[ch] - 1);
  }

  for (uint32_t ch = compBegin; ch < (compBegin + numComp); ch++)
  {
    const int  channelBitDepth = cu.cs->sps->getBitDepth(toChannelType((ComponentID)ch));
    paPixelValue[ch] = Pel(std::max<int>(0, ((orgBuf[ch] * quantiserScale[ch] + rightShiftOffset[ch]) >> quantiserRightShift[ch])));
    assert(paPixelValue[ch] < (1 << (channelBitDepth + 1)));
    paRecoValue[ch] = (((paPixelValue[ch] * g_invQuantScales[0][qpRem[ch]]) << qpPer[ch]) + add[ch]) >> invquantiserRightShift[ch];
    paRecoValue[ch] = Pel(ClipBD<int>(paRecoValue[ch], channelBitDepth));//to be checked
  }
}

void IntraSearch::preCalcPLTIndexRD(CodingStructure& cs, Partitioner& partitioner, ComponentID compBegin, uint32_t numComp)
{
  CodingUnit &cu = *cs.getCU(partitioner.chType);
  uint32_t height = cu.block(compBegin).height;
  uint32_t width = cu.block(compBegin).width;
  bool lossless = (m_pcEncCfg->getCostMode() == COST_LOSSLESS_CODING && cs.slice->isLossless());

  CPelBuf   orgBuf[3];
  for (int comp = compBegin; comp < (compBegin + numComp); comp++)
  {
    CompArea  area = cu.blocks[comp];
    if (m_pcEncCfg->getLmcs() && (cs.slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag()))
    {
      orgBuf[comp] = cs.getPredBuf(area);
    }
    else
    {
      orgBuf[comp] = cs.getOrgBuf(area);
    }
  }

  int rasPos;
  uint32_t scaleX = getComponentScaleX(COMPONENT_Cb, cs.sps->getChromaFormatIdc());
  uint32_t scaleY = getComponentScaleY(COMPONENT_Cb, cs.sps->getChromaFormatIdc());
  for (uint32_t y = 0; y < height; y++)
  {
    for (uint32_t x = 0; x < width; x++)
    {
      rasPos = y * width + x;;
      // chroma discard
      bool discardChroma = (compBegin == COMPONENT_Y) && (y&scaleY || x&scaleX);
      Pel curPel[3];
      for (int comp = compBegin; comp < (compBegin + numComp); comp++)
      {
        uint32_t pX1 = (comp > 0 && compBegin == COMPONENT_Y) ? (x >> scaleX) : x;
        uint32_t pY1 = (comp > 0 && compBegin == COMPONENT_Y) ? (y >> scaleY) : y;
        curPel[comp] = orgBuf[comp].at(pX1, pY1);
      }

      uint8_t  pltIdx = 0;
      double minError = MAX_DOUBLE;
      uint8_t  bestIdx = 0;
      for (uint8_t z = 0; z < cu.curPLTSize[compBegin]; z++)
      {
        m_indexError[z][rasPos] = minError;
      }
      while (pltIdx < cu.curPLTSize[compBegin])
      {
        uint64_t sqrtError = 0;
        if (lossless)
        {
          for (int comp = compBegin; comp < (discardChroma ? 1 : (compBegin + numComp)); comp++)
          {
            sqrtError += int64_t(abs(curPel[comp] - cu.curPLT[comp][pltIdx]));
          }
          if (sqrtError == 0)
          {
            m_indexError[pltIdx][rasPos] = (double) sqrtError;
            minError                     = (double) sqrtError;
            bestIdx                      = pltIdx;
            break;
          }
        }
        else
        {
          for (int comp = compBegin; comp < (discardChroma ? 1 : (compBegin + numComp)); comp++)
          {
            int64_t tmpErr = int64_t(curPel[comp] - cu.curPLT[comp][pltIdx]);
            if (isChroma((ComponentID) comp))
            {
              sqrtError += uint64_t(tmpErr * tmpErr * ENC_CHROMA_WEIGHTING);
            }
            else
            {
              sqrtError += tmpErr * tmpErr;
            }
          }
          m_indexError[pltIdx][rasPos] = (double) sqrtError;
          if (sqrtError < minError)
          {
            minError = (double) sqrtError;
            bestIdx  = pltIdx;
          }
        }
        pltIdx++;
      }

      Pel paPixelValue[3], paRecoValue[3];
      if (!lossless)
      {
        calcPixelPredRD(cs, partitioner, curPel, paPixelValue, paRecoValue, compBegin, numComp);
      }
      uint64_t error = 0, rate = 0;
      for (int comp = compBegin; comp < (discardChroma ? 1 : (compBegin + numComp)); comp++)
      {
        if (lossless)
        {
          rate += getEpExGolombNumBins(curPel[comp], 5);
        }
        else
        {
          int64_t tmpErr = int64_t(curPel[comp] - paRecoValue[comp]);
          if (isChroma((ComponentID) comp))
          {
            error += uint64_t(tmpErr * tmpErr * ENC_CHROMA_WEIGHTING);
          }
          else
          {
            error += tmpErr * tmpErr;
          }
          rate += getEpExGolombNumBins(paPixelValue[comp], 5);   // encode quantized escape color
        }
      }
      double rdCost = (double)error + m_pcRdCost->getLambda()*(double)rate;
      m_indexError[cu.curPLTSize[compBegin]][rasPos] = rdCost;
      if (rdCost < minError)
      {
        minError = rdCost;
        bestIdx = (uint8_t)cu.curPLTSize[compBegin];
      }
      m_minErrorIndexMap[rasPos] = bestIdx; // save the optimal index of the current pixel
    }
  }
}

void IntraSearch::deriveIndexMap(CodingStructure &cs, Partitioner &partitioner, ComponentID compBegin, uint32_t numComp,
                                 PLTScanMode pltScanMode, double &minCost, bool *idxExist)
{
  CodingUnit    &cu = *cs.getCU(partitioner.chType);
  TransformUnit &tu = *cs.getTU(partitioner.chType);
  uint32_t      height = cu.block(compBegin).height;
  uint32_t      width = cu.block(compBegin).width;

  int   total     = height*width;
  Pel  *runIndex = tu.getPLTIndex(compBegin);
  PLTRunMode* runType   = tu.getRunTypes(toChannelType(compBegin));
  m_scanOrder = g_scanOrder[SCAN_UNGROUPED][pltScanMode ? CoeffScanType::TRAV_VER : CoeffScanType::TRAV_HOR][gp_sizeIdxInfo->idxFrom(width)][gp_sizeIdxInfo->idxFrom(height)];
// Trellis initialization
  for (int i = 0; i < 2; i++)
  {
    std::fill_n(m_prevRunTypeRDOQ[i], NUM_TRELLIS_STATE, PLTRunMode::INDEX);
    memset(m_prevRunPosRDOQ[i],  0, sizeof(int)*NUM_TRELLIS_STATE);
    memset(m_stateCostRDOQ[i],  0, sizeof (double)*NUM_TRELLIS_STATE);
  }
  for (int state = 0; state < NUM_TRELLIS_STATE; state++)
  {
    m_statePtRDOQ[state][0] = 0;
  }
// Context modeling
  const FracBitsAccess& fracBits = m_CABACEstimator->getCtx().getFracBitsAcess();
  BinFracBits fracBitsPltCopyFlagIndex[RUN_IDX_THRE + 1];
  for (int dist = 0; dist <= RUN_IDX_THRE; dist++)
  {
    const unsigned ctxId           = DeriveCtx::CtxPltCopyFlag(PLTRunMode::INDEX, dist);
    fracBitsPltCopyFlagIndex[dist] = fracBits.getFracBitsArray(Ctx::IdxRunModel( ctxId ) );
  }
  BinFracBits fracBitsPltCopyFlagAbove[RUN_IDX_THRE + 1];
  for (int dist = 0; dist <= RUN_IDX_THRE; dist++)
  {
    const unsigned ctxId           = DeriveCtx::CtxPltCopyFlag(PLTRunMode::COPY, dist);
    fracBitsPltCopyFlagAbove[dist] = fracBits.getFracBitsArray(Ctx::CopyRunModel( ctxId ) );
  }
  const BinFracBits fracBitsPltRunType = fracBits.getFracBitsArray( Ctx::RunTypeFlag() );

// Trellis RDO per CG
  bool contTrellisRD = true;
  for (int subSetId = 0; ( subSetId <= (total - 1) >> LOG2_PALETTE_CG_SIZE ) && contTrellisRD; subSetId++)
  {
    int minSubPos = subSetId << LOG2_PALETTE_CG_SIZE;
    int maxSubPos = minSubPos + (1 << LOG2_PALETTE_CG_SIZE);
    maxSubPos = (maxSubPos > total) ? total : maxSubPos; // if last position is out of the current CU size
    contTrellisRD =
      deriveSubblockIndexMap(cs, partitioner, compBegin, pltScanMode, minSubPos, maxSubPos, fracBitsPltRunType,
                             fracBitsPltCopyFlagIndex, fracBitsPltCopyFlagAbove, minCost, (bool) pltScanMode);
  }
  if (!contTrellisRD)
  {
    return;
  }


// best state at the last scan position
  double  sumRdCost = MAX_DOUBLE;
  uint8_t bestState = 0;
  for (uint8_t state = 0; state < NUM_TRELLIS_STATE; state++)
  {
    if (m_stateCostRDOQ[0][state] < sumRdCost)
    {
      sumRdCost = m_stateCostRDOQ[0][state];
      bestState = state;
    }
  }

  PLTRunMode checkRunTable[MAX_CU_BLKSIZE_PLT * MAX_CU_BLKSIZE_PLT];
  uint8_t checkIndexTable[MAX_CU_BLKSIZE_PLT*MAX_CU_BLKSIZE_PLT];
  uint8_t bestStateTable [MAX_CU_BLKSIZE_PLT*MAX_CU_BLKSIZE_PLT];
  uint8_t nextState = bestState;
// best trellis path
  for (int i = (width*height - 1); i >= 0; i--)
  {
    bestStateTable[i] = nextState;
    int rasterPos = m_scanOrder[i].idx;
    nextState = m_statePtRDOQ[nextState][rasterPos];
  }
// reconstruct index and runs based on the state pointers
  for (int i = 0; i < (width*height); i++)
  {
    int rasterPos = m_scanOrder[i].idx;
    int  abovePos = (pltScanMode == PLT_SCAN_HORTRAV) ? m_scanOrder[i].idx - width : m_scanOrder[i].idx - 1;
        nextState = bestStateTable[i];
    if ( nextState == 0 ) // same as the previous
    {
      checkRunTable[rasterPos] = checkRunTable[ m_scanOrder[i - 1].idx ];
      if (checkRunTable[rasterPos] == PLTRunMode::INDEX)
      {
        checkIndexTable[rasterPos] = checkIndexTable[m_scanOrder[i - 1].idx];
      }
      else
      {
        checkIndexTable[rasterPos] = checkIndexTable[ abovePos ];
      }
    }
    else if (nextState == 1) // CopyAbove mode
    {
      checkRunTable[rasterPos]   = PLTRunMode::COPY;
      checkIndexTable[rasterPos] = checkIndexTable[abovePos];
    }
    else if (nextState == 2) // Index mode
    {
      checkRunTable[rasterPos]   = PLTRunMode::INDEX;
      checkIndexTable[rasterPos] = m_minErrorIndexMap[rasterPos];
    }
  }

// Escape flag
  m_bestEscape = false;
  for (int pos = 0; pos < (width*height); pos++)
  {
    uint8_t index = checkIndexTable[pos];
    if (index == cu.curPLTSize[compBegin])
    {
      m_bestEscape = true;
      break;
    }
  }

// Horizontal scan v.s vertical scan
  if (sumRdCost < minCost)
  {
    cu.useEscape[compBegin] = m_bestEscape;
    m_bestScanRotationMode = pltScanMode;
    memset(idxExist, false, sizeof(bool) * (MAXPLTSIZE + 1));
    for (int pos = 0; pos < (width*height); pos++)
    {
      runIndex[pos] = checkIndexTable[pos];
      runType[pos] = checkRunTable[pos];
      idxExist[checkIndexTable[pos]] = true;
    }
    minCost = sumRdCost;
  }
}

bool IntraSearch::deriveSubblockIndexMap(CodingStructure &cs, Partitioner &partitioner, ComponentID compBegin,
                                         PLTScanMode pltScanMode, int minSubPos, int maxSubPos,
                                         const BinFracBits &fracBitsPltRunType,
                                         const BinFracBits *fracBitsPltIndexINDEX,
                                         const BinFracBits *fracBitsPltIndexCOPY, const double minCost, bool useRotate)
{
  CodingUnit &cu    = *cs.getCU(partitioner.chType);
  uint32_t   height = cu.block(compBegin).height;
  uint32_t   width  = cu.block(compBegin).width;
  int indexMaxValue = cu.curPLTSize[compBegin];

  int refId = 0;
  int currRasterPos, currScanPos, prevScanPos, aboveScanPos, roffset;
  int log2Width = (pltScanMode == PLT_SCAN_HORTRAV) ? floorLog2(width): floorLog2(height);
  int buffersize = (pltScanMode == PLT_SCAN_HORTRAV) ? 2*width: 2*height;
  for (int curPos = minSubPos; curPos < maxSubPos; curPos++)
  {
    currRasterPos = m_scanOrder[curPos].idx;
    prevScanPos = (curPos == 0) ? 0 : (curPos - 1) % buffersize;
    roffset = (curPos >> log2Width) << log2Width;
    aboveScanPos = roffset - (curPos - roffset + 1);
    aboveScanPos %= buffersize;
    currScanPos = curPos % buffersize;
    if ((pltScanMode == PLT_SCAN_HORTRAV && curPos < width) || (pltScanMode == PLT_SCAN_VERTRAV && curPos < height))
    {
      aboveScanPos = -1; // first column/row: above row is not valid
    }

// Trellis stats:
// 1st state: same as previous scanned sample
// 2nd state: Copy_Above mode
// 3rd state: Index mode
// Loop of current state
    for ( int curState = 0; curState < NUM_TRELLIS_STATE; curState++ )
    {
      double    minRdCost          = MAX_DOUBLE;
      int       minState           = 0; // best prevState
      uint8_t   bestRunIndex       = 0;
      auto      bestRunType        = PLTRunMode::INDEX;
      auto      bestPrevCodedType  = PLTRunMode::INDEX;
      int       bestPrevCodedPos   = 0;
      if ( ( curState == 0 && curPos == 0 ) || ( curState == 1 && aboveScanPos < 0 ) ) // state not available
      {
        m_stateCostRDOQ[1 - refId][curState] = MAX_DOUBLE;
        continue;
      }

      PLTRunMode runType  = PLTRunMode::INDEX;
      uint8_t runIndex = 0;
      if ( curState == 1 ) // 2nd state: Copy_Above mode
      {
        runType = PLTRunMode::COPY;
      }
      else if ( curState == 2 ) // 3rd state: Index mode
      {
        runType  = PLTRunMode::INDEX;
        runIndex = m_minErrorIndexMap[currRasterPos];
      }

// Loop of previous state
      for ( int stateID = 0; stateID < NUM_TRELLIS_STATE; stateID++ )
      {
        if ( m_stateCostRDOQ[refId][stateID] == MAX_DOUBLE )
        {
          continue;
        }
        if ( curState == 0 ) // 1st state: same as previous scanned sample
        {
          runType = m_runMapRDOQ[refId][stateID][prevScanPos];
          runIndex = (runType == PLTRunMode::INDEX) ? m_indexMapRDOQ[refId][stateID][prevScanPos]
                                                    : m_indexMapRDOQ[refId][stateID][aboveScanPos];
        }
        else if ( curState == 1 ) // 2nd state: Copy_Above mode
        {
          runIndex = m_indexMapRDOQ[refId][stateID][aboveScanPos];
        }
        PLTRunMode prevRunType   = m_runMapRDOQ[refId][stateID][prevScanPos];
        uint8_t prevRunIndex  = m_indexMapRDOQ[refId][stateID][prevScanPos];
        uint8_t aboveRunIndex = (aboveScanPos >= 0) ? m_indexMapRDOQ[refId][stateID][aboveScanPos] : 0;
        int      dist = curPos - m_prevRunPosRDOQ[refId][stateID] - 1;
        double rdCost = m_stateCostRDOQ[refId][stateID];
        if (rdCost >= minRdCost)
        {
          continue;
        }

// Calculate Rd cost
        PLTRunMode         prevCodedRunType = m_prevRunTypeRDOQ[refId][stateID];
        int  prevCodedPos     = m_prevRunPosRDOQ [refId][stateID];
        const BinFracBits* fracBitsPt =
          (m_prevRunTypeRDOQ[refId][stateID] == PLTRunMode::INDEX) ? fracBitsPltIndexINDEX : fracBitsPltIndexCOPY;
        rdCost += rateDistOptPLT(runType, runIndex, prevRunType, prevRunIndex, aboveRunIndex, prevCodedRunType, prevCodedPos, curPos, (pltScanMode == PLT_SCAN_HORTRAV) ? width : height, dist, indexMaxValue, fracBitsPt, fracBitsPltRunType);
        if (rdCost < minRdCost) // update minState ( minRdCost )
        {
          minRdCost    = rdCost;
          minState     = stateID;
          bestRunType  = runType;
          bestRunIndex = runIndex;
          bestPrevCodedType = prevCodedRunType;
          bestPrevCodedPos  = prevCodedPos;
        }
      }
// Update trellis info of current state
      m_stateCostRDOQ  [1 - refId][curState]  = minRdCost;
      m_prevRunTypeRDOQ[1 - refId][curState]  = bestPrevCodedType;
      m_prevRunPosRDOQ [1 - refId][curState]  = bestPrevCodedPos;
      m_statePtRDOQ[curState][currRasterPos] = minState;
      int buffer2update = std::min(buffersize, curPos);
      memcpy(m_indexMapRDOQ[1 - refId][curState], m_indexMapRDOQ[refId][minState], sizeof(uint8_t)*buffer2update);
      std::copy_n(m_runMapRDOQ[refId][minState], buffer2update, m_runMapRDOQ[1 - refId][curState]);
      m_indexMapRDOQ[1 - refId][curState][currScanPos] = bestRunIndex;
      m_runMapRDOQ  [1 - refId][curState][currScanPos] = bestRunType;
    }

    if (useRotate) // early terminate: Rd cost >= min cost in horizontal scan
    {
      if ((m_stateCostRDOQ[1 - refId][0] >= minCost) &&
         (m_stateCostRDOQ[1 - refId][1] >= minCost) &&
         (m_stateCostRDOQ[1 - refId][2] >= minCost) )
      {
        return 0;
      }
    }
    refId = 1 - refId;
  }
  return 1;
}

double IntraSearch::rateDistOptPLT(PLTRunMode runType, uint8_t runIndex, PLTRunMode prevRunType, uint8_t prevRunIndex,
                                   uint8_t aboveRunIndex, PLTRunMode& prevCodedRunType, int& prevCodedPos, int scanPos,
                                   uint32_t width, int dist, int indexMaxValue, const BinFracBits* IndexfracBits,
                                   const BinFracBits& TypefracBits)
{
  double rdCost = 0.0;
  bool   identityFlag = !((runType != prevRunType) || ((runType == PLTRunMode::INDEX) && (runIndex != prevRunIndex)));

  if ((!identityFlag && runType == PLTRunMode::INDEX) || scanPos == 0)   // encode index value
  {
    uint8_t refIndex = (prevRunType == PLTRunMode::INDEX) ? prevRunIndex : aboveRunIndex;
    refIndex = (scanPos == 0) ? ( indexMaxValue + 1) : refIndex;
    if ( runIndex == refIndex )
    {
      rdCost = MAX_DOUBLE;
      return rdCost;
    }
    rdCost += m_pcRdCost->getLambda()*(getTruncBinBits((runIndex > refIndex) ? runIndex - 1 : runIndex, (scanPos == 0) ? (indexMaxValue + 1) : indexMaxValue)  << SCALE_BITS);
  }
  rdCost += m_indexError[runIndex][m_scanOrder[scanPos].idx] * (1 << SCALE_BITS);
  if (scanPos > 0)
  {
    rdCost += m_pcRdCost->getLambda()*( identityFlag ? (IndexfracBits[(dist < RUN_IDX_THRE) ? dist : RUN_IDX_THRE].intBits[1]) : (IndexfracBits[(dist < RUN_IDX_THRE) ? dist : RUN_IDX_THRE].intBits[0] ) );
  }
  if (!identityFlag && scanPos >= width && prevRunType != PLTRunMode::COPY)
  {
    rdCost += m_pcRdCost->getLambda() * TypefracBits.intBits[runType == PLTRunMode::INDEX ? 0 : 1];
  }
  if (!identityFlag || scanPos == 0)
  {
    prevCodedRunType = runType;
    prevCodedPos = scanPos;
  }
  return rdCost;
}

uint32_t IntraSearch::getEpExGolombNumBins(uint32_t symbol, uint32_t count)
{
  uint32_t numBins = 0;
  while (symbol >= (uint32_t)(1 << count))
  {
    numBins++;
    symbol -= 1 << count;
    count++;
  }
  numBins++;
  numBins += count;
  assert(numBins <= 32);
  return numBins;
}

uint32_t IntraSearch::getTruncBinBits(const uint32_t symbol, const uint32_t numSymbols)
{
  CHECKD(symbol >= numSymbols, "symbol must be less than numSymbols");

  const uint32_t thresh = floorLog2(numSymbols);

  const uint32_t val = 1 << thresh;

  const uint32_t b = numSymbols - val;

  return symbol < val - b ? thresh : thresh + 1;
}

void IntraSearch::calcPixelPred(CodingStructure& cs, Partitioner& partitioner, uint32_t yPos, uint32_t xPos, ComponentID compBegin, uint32_t numComp)
{
  CodingUnit    &cu = *cs.getCU(partitioner.chType);
  TransformUnit &tu = *cs.getTU(partitioner.chType);
  bool lossless = (m_pcEncCfg->getCostMode() == COST_LOSSLESS_CODING && cs.slice->isLossless());

  CPelBuf   orgBuf[3];
  for (int comp = compBegin; comp < (compBegin + numComp); comp++)
  {
    CompArea  area = cu.blocks[comp];
    if (m_pcEncCfg->getLmcs() && (cs.slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag()))
    {
      orgBuf[comp] = cs.getPredBuf(area);
    }
    else
    {
      orgBuf[comp] = cs.getOrgBuf(area);
    }
  }

  int qp[3];
  int qpRem[3];
  int qpPer[3];
  int quantiserScale[3];
  int quantiserRightShift[3];
  int rightShiftOffset[3];
  int invquantiserRightShift[3];
  int add[3];
  if (!lossless)
  {
    for (uint32_t ch = compBegin; ch < (compBegin + numComp); ch++)
    {
      QpParam cQP(tu, ComponentID(ch));
      qp[ch]                     = cQP.Qp(true);
      qpRem[ch]                  = qp[ch] % 6;
      qpPer[ch]                  = qp[ch] / 6;
      quantiserScale[ch]         = g_quantScales[0][qpRem[ch]];
      quantiserRightShift[ch]    = QUANT_SHIFT + qpPer[ch];
      rightShiftOffset[ch]       = 1 << (quantiserRightShift[ch] - 1);
      invquantiserRightShift[ch] = IQUANT_SHIFT;
      add[ch]                    = 1 << (invquantiserRightShift[ch] - 1);
    }
  }

  uint32_t scaleX = getComponentScaleX(COMPONENT_Cb, cs.sps->getChromaFormatIdc());
  uint32_t scaleY = getComponentScaleY(COMPONENT_Cb, cs.sps->getChromaFormatIdc());
  for (uint32_t ch = compBegin; ch < (compBegin + numComp); ch++)
  {
    const int channelBitDepth = cu.cs->sps->getBitDepth(toChannelType((ComponentID)ch));
    CompArea  area = cu.blocks[ch];
    PelBuf    recBuf = cs.getRecoBuf(area);
    PLTescapeBuf escapeValue = tu.getescapeValue((ComponentID)ch);
    if (compBegin != COMPONENT_Y || ch == 0)
    {
      if (lossless)
      {
        escapeValue.at(xPos, yPos) = orgBuf[ch].at(xPos, yPos);
        recBuf.at(xPos, yPos)      = orgBuf[ch].at(xPos, yPos);
      }
      else
      {
        escapeValue.at(xPos, yPos) = std::max<TCoeff>(
          0, ((orgBuf[ch].at(xPos, yPos) * quantiserScale[ch] + rightShiftOffset[ch]) >> quantiserRightShift[ch]));
        assert(escapeValue.at(xPos, yPos) < (TCoeff(1) << (channelBitDepth + 1)));
        TCoeff value = (((escapeValue.at(xPos, yPos) * g_invQuantScales[0][qpRem[ch]]) << qpPer[ch]) + add[ch])
                       >> invquantiserRightShift[ch];
        recBuf.at(xPos, yPos) = Pel(ClipBD<TCoeff>(value, channelBitDepth));   // to be checked
      }
    }
    else if (compBegin == COMPONENT_Y && ch > 0 && yPos % (1 << scaleY) == 0 && xPos % (1 << scaleX) == 0)
    {
      uint32_t yPosC = yPos >> scaleY;
      uint32_t xPosC = xPos >> scaleX;
      if (lossless)
      {
        escapeValue.at(xPosC, yPosC) = orgBuf[ch].at(xPosC, yPosC);
        recBuf.at(xPosC, yPosC)      = orgBuf[ch].at(xPosC, yPosC);
      }
      else
      {
        escapeValue.at(xPosC, yPosC) = std::max<TCoeff>(
          0, ((orgBuf[ch].at(xPosC, yPosC) * quantiserScale[ch] + rightShiftOffset[ch]) >> quantiserRightShift[ch]));
        assert(escapeValue.at(xPosC, yPosC) < (TCoeff(1) << (channelBitDepth + 1)));
        TCoeff value = (((escapeValue.at(xPosC, yPosC) * g_invQuantScales[0][qpRem[ch]]) << qpPer[ch]) + add[ch])
                       >> invquantiserRightShift[ch];
        recBuf.at(xPosC, yPosC) = Pel(ClipBD<TCoeff>(value, channelBitDepth));   // to be checked
      }
    }
  }
}

void IntraSearch::derivePLTLossy(CodingStructure& cs, Partitioner& partitioner, ComponentID compBegin, uint32_t numComp)
{
  CodingUnit &cu = *cs.getCU(partitioner.chType);
  const int   channelBitDepth_L = cs.sps->getBitDepth(ChannelType::LUMA);
  const int   channelBitDepth_C = cs.sps->getBitDepth(ChannelType::CHROMA);
  bool lossless        = (m_pcEncCfg->getCostMode() == COST_LOSSLESS_CODING && cs.slice->isLossless());
  int  pcmShiftRight_L = (channelBitDepth_L - PLT_ENCBITDEPTH);
  int  pcmShiftRight_C = (channelBitDepth_C - PLT_ENCBITDEPTH);
  if (lossless)
  {
    pcmShiftRight_L = 0;
    pcmShiftRight_C = 0;
  }

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  int maxPltSize = CS::isDualITree(cs) ? MAXPLTSIZE_DUALTREE : MAXPLTSIZE;
#else
  int maxPltSize = cu.isSepTree() ? MAXPLTSIZE_DUALTREE : MAXPLTSIZE;
#endif

  uint32_t height = cu.block(compBegin).height;
  uint32_t width = cu.block(compBegin).width;

  CPelBuf   orgBuf[3];
  for (int comp = compBegin; comp < (compBegin + numComp); comp++)
  {
    CompArea  area = cu.blocks[comp];
    if (m_pcEncCfg->getLmcs() && (cs.slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag()))
    {
      orgBuf[comp] = cs.getPredBuf(area);
    }
    else
    {
      orgBuf[comp] = cs.getOrgBuf(area);
    }
  }

  TransformUnit &tu = *cs.getTU(partitioner.chType);
  QpParam cQP(tu, compBegin);
  int qp = cQP.Qp(true) - 6*(channelBitDepth_L - 8);
  qp = (qp < 0) ? 0 : ((qp > 56) ? 56 : qp);
  int errorLimit = g_paletteQuant[qp];

  if (lossless)
  {
    errorLimit = 0;
  }
  uint32_t totalSize = height*width;
  SortingElement *pelList = new SortingElement[totalSize];
  SortingElement  element;
  SortingElement *pelListSort = new SortingElement[MAXPLTSIZE + 1];
  uint32_t dictMaxSize = maxPltSize;
  uint32_t idx = 0;
  int last = -1;

  uint32_t scaleX = getComponentScaleX(COMPONENT_Cb, cs.sps->getChromaFormatIdc());
  uint32_t scaleY = getComponentScaleY(COMPONENT_Cb, cs.sps->getChromaFormatIdc());
  for (uint32_t y = 0; y < height; y++)
  {
    for (uint32_t x = 0; x < width; x++)
    {
      uint32_t org[3], pX, pY;
      for (int comp = compBegin; comp < (compBegin + numComp); comp++)
      {
        pX = (comp > 0 && compBegin == COMPONENT_Y) ? (x >> scaleX) : x;
        pY = (comp > 0 && compBegin == COMPONENT_Y) ? (y >> scaleY) : y;
        org[comp] = orgBuf[comp].at(pX, pY);
      }
      element.setAll(org, compBegin, numComp);

      ComponentID tmpCompBegin = compBegin;
      int tmpNumComp = numComp;
      if (cs.sps->getChromaFormatIdc() != ChromaFormat::_444 && numComp == 3
          && (x != ((x >> scaleX) << scaleX) || (y != ((y >> scaleY) << scaleY))))
      {
        tmpCompBegin = COMPONENT_Y;
        tmpNumComp   = 1;
      }
      int besti = last, bestSAD = (last == -1) ? MAX_UINT : pelList[last].getSAD(element, cs.sps->getBitDepths(), tmpCompBegin, tmpNumComp, lossless);
      if (lossless)
      {
        if (bestSAD)
        {
          for (int i = idx - 1; i >= 0; i--)
          {
            uint32_t sad = pelList[i].getSAD(element, cs.sps->getBitDepths(), tmpCompBegin, tmpNumComp, lossless);
            if (sad == 0)
            {
              bestSAD = sad;
              besti   = i;
              break;
            }
          }
        }
      }
      else
      {
        if (bestSAD)
        {
          for (int i = idx - 1; i >= 0; i--)
          {
            uint32_t sad = pelList[i].getSAD(element, cs.sps->getBitDepths(), tmpCompBegin, tmpNumComp, lossless);
            if (sad < bestSAD)
            {
              bestSAD = sad;
              besti   = i;
              if (!sad)
              {
                break;
              }
            }
          }
        }
      }
      if (besti >= 0 && pelList[besti].almostEqualData(element, errorLimit, cs.sps->getBitDepths(), tmpCompBegin, tmpNumComp, lossless))
      {
        pelList[besti].addElement(element, tmpCompBegin, tmpNumComp);
        last = besti;
      }
      else
      {
        pelList[idx].copyDataFrom(element, tmpCompBegin, tmpNumComp);
        for (int comp = tmpCompBegin; comp < (tmpCompBegin + tmpNumComp); comp++)
        {
          pelList[idx].setCnt(1, comp);
        }
        last = idx;
        idx++;
      }
    }
  }

  if (cs.sps->getChromaFormatIdc() != ChromaFormat::_444 && numComp == 3)
  {
    for( int i = 0; i < idx; i++ )
    {
      pelList[i].setCnt( pelList[i].getCnt(COMPONENT_Y) + (pelList[i].getCnt(COMPONENT_Cb) >> 2), MAX_NUM_COMPONENT);
    }
  }
  else
  {
    if( compBegin == 0 )
    {
      for( int i = 0; i < idx; i++ )
      {
        pelList[i].setCnt(pelList[i].getCnt(COMPONENT_Y), COMPONENT_Cb);
        pelList[i].setCnt(pelList[i].getCnt(COMPONENT_Y), COMPONENT_Cr);
        pelList[i].setCnt(pelList[i].getCnt(COMPONENT_Y), MAX_NUM_COMPONENT);
      }
    }
    else
    {
      for( int i = 0; i < idx; i++ )
      {
        pelList[i].setCnt(pelList[i].getCnt(COMPONENT_Cb), COMPONENT_Y);
        pelList[i].setCnt(pelList[i].getCnt(COMPONENT_Cb), MAX_NUM_COMPONENT);
      }
    }
  }

  for (int i = 0; i < dictMaxSize; i++)
  {
    pelListSort[i].setCnt(0, COMPONENT_Y);
    pelListSort[i].setCnt(0, COMPONENT_Cb);
    pelListSort[i].setCnt(0, COMPONENT_Cr);
    pelListSort[i].setCnt(0, MAX_NUM_COMPONENT);
    pelListSort[i].resetAll(compBegin, numComp);
  }

  //bubble sorting
  dictMaxSize = 1;
  for (int i = 0; i < idx; i++)
  {
    if( pelList[i].getCnt(MAX_NUM_COMPONENT) > pelListSort[dictMaxSize - 1].getCnt(MAX_NUM_COMPONENT) )
    {
      int j;
      for (j = dictMaxSize; j > 0; j--)
      {
        if (pelList[i].getCnt(MAX_NUM_COMPONENT) > pelListSort[j - 1].getCnt(MAX_NUM_COMPONENT))
        {
          pelListSort[j].copyAllFrom(pelListSort[j - 1], compBegin, numComp);
          dictMaxSize = std::min(dictMaxSize + 1, (uint32_t)maxPltSize);
        }
        else
        {
          break;
        }
      }
      pelListSort[j].copyAllFrom(pelList[i], compBegin, numComp);
    }
  }

  uint32_t paletteSize = 0;
  uint64_t numColorBits = 0;
  for (int comp = compBegin; comp < (compBegin + numComp); comp++)
  {
    numColorBits += (comp > 0) ? channelBitDepth_C : channelBitDepth_L;
  }
  const int plt_lambda_shift = (compBegin > 0) ? pcmShiftRight_C : pcmShiftRight_L;
  double    bitCost          = m_pcRdCost->getLambda() / (double) (1 << (2 * plt_lambda_shift)) * numColorBits;
  bool   reuseflag[MAXPLTPREDSIZE] = { false };
  int    run;
  double reuseflagCost;
  for (int i = 0; i < maxPltSize; i++)
  {
    if( pelListSort[i].getCnt(MAX_NUM_COMPONENT) )
    {
      ComponentID tmpCompBegin = compBegin;
      int tmpNumComp = numComp;
      if (cs.sps->getChromaFormatIdc() != ChromaFormat::_444 && numComp == 3
          && pelListSort[i].getCnt(COMPONENT_Cb) == 0)
      {
        tmpCompBegin = COMPONENT_Y;
        tmpNumComp   = 1;
      }

      for( int comp = tmpCompBegin; comp < (tmpCompBegin + tmpNumComp); comp++ )
      {
        int half = pelListSort[i].getCnt(comp) >> 1;
        cu.curPLT[comp][paletteSize] = (pelListSort[i].getSumData(comp) + half) / pelListSort[i].getCnt(comp);
      }

      int best = -1;
      if( errorLimit )
      {
        double pal[MAX_NUM_COMPONENT], err = 0.0, bestCost = 0.0;
        for( int comp = tmpCompBegin; comp < (tmpCompBegin + tmpNumComp); comp++ )
        {
          pal[comp] = pelListSort[i].getSumData(comp) / (double)pelListSort[i].getCnt(comp);
          err = pal[comp] - cu.curPLT[comp][paletteSize];
          if( isChroma((ComponentID) comp) )
          {
            bestCost += (err * err * PLT_CHROMA_WEIGHTING) / (1 << (2 * pcmShiftRight_C)) * pelListSort[i].getCnt(comp);
          }
          else
          {
            bestCost += (err * err) / (1 << (2 * pcmShiftRight_L)) * pelListSort[i].getCnt(comp);
          }
        }
        bestCost += bitCost;

        for( int t = 0; t < cs.prevPLT.curPLTSize[compBegin]; t++ )
        {
          double cost = 0.0;
          for( int comp = tmpCompBegin; comp < (tmpCompBegin + tmpNumComp); comp++ )
          {
            err = pal[comp] - cs.prevPLT.curPLT[comp][t];
            if( isChroma((ComponentID) comp) )
            {
              cost += (err * err * PLT_CHROMA_WEIGHTING) / (1 << (2 * pcmShiftRight_C)) * pelListSort[i].getCnt(comp);
            }
            else
            {
              cost += (err * err) / (1 << (2 * pcmShiftRight_L)) * pelListSort[i].getCnt(comp);
            }
          }
          run = 0;
          for (int t2 = t; t2 >= 0; t2--)
          {
            if (!reuseflag[t2])
            {
              run++;
            }
            else
            {
              break;
            }
          }
          reuseflagCost = m_pcRdCost->getLambda() / (double)(1 << (2 * plt_lambda_shift)) * getEpExGolombNumBins(run ? run + 1 : run, 0);
          cost += reuseflagCost;

          if( cost < bestCost )
          {
            best = t;
            bestCost = cost;
          }
        }
        if( best != -1 )
        {
          for( int comp = tmpCompBegin; comp < (tmpCompBegin + tmpNumComp); comp++ )
          {
            cu.curPLT[comp][paletteSize] = cs.prevPLT.curPLT[comp][best];
          }
          reuseflag[best] = true;
        }
      }

      bool duplicate = false;
      if( pelListSort[i].getCnt(MAX_NUM_COMPONENT) == 1 && best == -1 )
      {
        duplicate = true;
      }
      else
      {
        for( int t = 0; t < paletteSize; t++ )
        {
          bool duplicateTmp = true;
          for( int comp = tmpCompBegin; comp < (tmpCompBegin + tmpNumComp); comp++ )
          {
            duplicateTmp = duplicateTmp && (cu.curPLT[comp][paletteSize] == cu.curPLT[comp][t]);
          }
          if( duplicateTmp )
          {
            duplicate = true;
            break;
          }
        }
      }
      if( !duplicate )
      {
        if (cs.sps->getChromaFormatIdc() != ChromaFormat::_444 && numComp == 3
            && pelListSort[i].getCnt(COMPONENT_Cb) == 0)
        {
          if( best != -1 )
          {
            cu.curPLT[COMPONENT_Cb][paletteSize] = cs.prevPLT.curPLT[COMPONENT_Cb][best];
            cu.curPLT[COMPONENT_Cr][paletteSize] = cs.prevPLT.curPLT[COMPONENT_Cr][best];
          }
          else
          {
            cu.curPLT[COMPONENT_Cb][paletteSize] = 1 << (channelBitDepth_C - 1);
            cu.curPLT[COMPONENT_Cr][paletteSize] = 1 << (channelBitDepth_C - 1);
          }
        }
        paletteSize++;
      }
    }
    else
    {
      break;
    }
  }
  cu.curPLTSize[compBegin] = paletteSize;
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if( cu.isLocalSepTree() )
  {
    cu.curPLTSize[COMPONENT_Y] = paletteSize;
  }
#endif

  delete[] pelList;
  delete[] pelListSort;
}
// -------------------------------------------------------------------------------------------------------------------
// Intra search
// -------------------------------------------------------------------------------------------------------------------

void IntraSearch::xEncIntraHeader(CodingStructure &cs, Partitioner &partitioner, const bool &hasLuma,
                                  const bool &hasChroma, const int subTuIdx)
{
  CodingUnit &cu = *cs.getCU( partitioner.chType );

  if (hasLuma)
  {
    bool isFirst =
    partitioner.currArea().lumaPos() == cs.area.lumaPos();

    // CU header
    if( isFirst )
    {
      if ((!cs.slice->isIntra()
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
           || cs.slice->getUseIBC()
#else
           || cs.slice->getSPS()->getIBCFlag()
#endif
           || cs.slice->getSPS()->getPLTMode())
          && cu.Y().valid())
      {
        m_CABACEstimator->cu_skip_flag( cu );
        m_CABACEstimator->pred_mode   ( cu );
      }
      if (CU::isPLT(cu))
      {
        return;
      }
    }

    PredictionUnit &pu = *cs.getPU(partitioner.currArea().lumaPos(), partitioner.chType);

    // luma prediction mode
    if (isFirst)
    {
      if ( !cu.Y().valid())
      {
        m_CABACEstimator->pred_mode( cu );
      }
      m_CABACEstimator->bdpcm_mode( cu, COMPONENT_Y );
#if SECONDARY_MPM
      setLumaIntraPredIdx(pu);
#endif
      m_CABACEstimator->intra_luma_pred_mode( pu );
    }
  }

  if (hasChroma)
  {
    bool isFirst = partitioner.currArea().Cb().valid() && partitioner.currArea().chromaPos() == cs.area.chromaPos();

    PredictionUnit &pu = *cs.getPU(partitioner.currArea().chromaPos(), ChannelType::CHROMA);

    if( isFirst )
    {
      m_CABACEstimator->bdpcm_mode(cu, ComponentID(ChannelType::CHROMA));
#if JVET_AH0136_CHROMA_REORDERING
      if (cu.bdpcmModeChroma != BdpcmMode::NONE)
      {
        return;
      }
#endif
      m_CABACEstimator->intra_chroma_pred_mode( pu );
    }
  }
}

void IntraSearch::xEncSubdivCbfQT(CodingStructure &cs, Partitioner &partitioner, const bool &hasLuma,
                                  const bool &hasChroma, const int subTuIdx
)
{
  const UnitArea &currArea = partitioner.currArea();
          int subTuCounter = subTuIdx;
          TransformUnit &currTU       = *cs.getTU(currArea.block(partitioner.chType), partitioner.chType, subTuCounter);
          CodingUnit    &currCU       = *currTU.cu;
          uint32_t       currDepth    = partitioner.currTrDepth;

          const bool  subdiv = currTU.depth > currDepth;
          ComponentID compID = isLuma(partitioner.chType) ? COMPONENT_Y : COMPONENT_Cb;

          if (partitioner.canSplit(TU_MAX_TR_SPLIT, cs
#if JVET_AI0087_BTCUS_RESTRICTION
            , false, false
#endif 
          ))
          {
            CHECK(!subdiv, "TU split implied");
          }
  else
  {
            CHECK(subdiv &&  isLuma(compID), "No TU subdivision is allowed with QTBT");
  }

  if (hasChroma)
  {
    {
      const uint32_t numberValidComponents = getNumberValidComponents(currArea.chromaFormat);
      const uint32_t cbfDepth              = (currDepth);

      for (uint32_t ch = COMPONENT_Cb; ch < numberValidComponents; ch++)
      {
        const ComponentID compID = ComponentID(ch);

        if (currDepth == 0 || TU::getCbfAtDepth(currTU, compID, currDepth - 1))
        {
          const bool prevCbf = (compID == COMPONENT_Cr ? TU::getCbfAtDepth(currTU, COMPONENT_Cb, currDepth) : false);
          m_CABACEstimator->cbf_comp(TU::getCbfAtDepth(currTU, compID, currDepth), currArea.blocks[compID], cbfDepth, prevCbf, currCU.getBdpcmMode(compID));
        }
      }
    }
  }

  if (subdiv)
  {
    if( partitioner.canSplit( TU_MAX_TR_SPLIT, cs
#if JVET_AI0087_BTCUS_RESTRICTION
      , false, false
#endif 
    ) )
    {
      partitioner.splitCurrArea( TU_MAX_TR_SPLIT, cs );
    }
    else
    {
      THROW("Cannot perform an implicit split!");
    }

    do
    {
      xEncSubdivCbfQT(cs, partitioner, hasLuma, hasChroma, subTuCounter);
      subTuCounter += subTuCounter != -1 ? 1 : 0;
    } while( partitioner.nextPart( cs ) );

    partitioner.exitCurrSplit();
  }
  else
  {
    //===== Cbfs =====
    if (hasLuma)
    {
      bool previousCbf       = false;
      bool lastCbfIsInferred = false;
      if( !lastCbfIsInferred )
      {
        m_CABACEstimator->cbf_comp(TU::getCbfAtDepth(currTU, COMPONENT_Y, currDepth), currTU.Y(), currTU.depth, previousCbf, currCU.getBdpcmMode(COMPONENT_Y));
      }
    }
  }
}

void IntraSearch::xEncCoeffQT( CodingStructure &cs, Partitioner &partitioner, const ComponentID compID, const int subTuIdx, CUCtx* cuCtx )
{
  const UnitArea &currArea  = partitioner.currArea();

  int            subTuCounter = subTuIdx;
  TransformUnit &currTU       = *cs.getTU(currArea.block(partitioner.chType), partitioner.chType, subTuIdx);
  uint32_t       currDepth    = partitioner.currTrDepth;
  const bool     subdiv       = currTU.depth > currDepth;

  if (subdiv)
  {
    if (partitioner.canSplit(TU_MAX_TR_SPLIT, cs
#if JVET_AI0087_BTCUS_RESTRICTION
      , false, false
#endif 
    ))
    {
      partitioner.splitCurrArea(TU_MAX_TR_SPLIT, cs);
    }
    else
    {
      THROW("Implicit TU split not available!");
    }

    do
    {
      xEncCoeffQT( cs, partitioner, compID, subTuCounter, cuCtx );
      subTuCounter += subTuCounter != -1 ? 1 : 0;
    } while( partitioner.nextPart( cs ) );

    partitioner.exitCurrSplit();
  }
  else
  {
    if (currArea.blocks[compID].valid())
    {
      if (compID == COMPONENT_Cr)
      {
        const int cbfMask =
          (TU::getCbf(currTU, COMPONENT_Cb) ? CBF_MASK_CB : 0) + (TU::getCbf(currTU, COMPONENT_Cr) ? CBF_MASK_CR : 0);
        m_CABACEstimator->joint_cb_cr(currTU, cbfMask);
      }
      if (TU::getCbf(currTU, compID))
      {
        if (isLuma(compID))
        {
          m_CABACEstimator->residual_coding(currTU, compID, cuCtx);
          m_CABACEstimator->mts_idx(*currTU.cu, cuCtx);
        }
        else
        {
          m_CABACEstimator->residual_coding(currTU, compID);
        }
      }
    }
  }
}

uint64_t IntraSearch::xGetIntraFracBitsQT(CodingStructure &cs, Partitioner &partitioner, const bool &hasLuma,
                                          const bool &hasChroma, const int subTuIdx, CUCtx *cuCtx)
{
  m_CABACEstimator->resetBits();

  xEncIntraHeader(cs, partitioner, hasLuma, hasChroma, subTuIdx);
  xEncSubdivCbfQT(cs, partitioner, hasLuma, hasChroma, subTuIdx);

  if (hasLuma)
  {
    xEncCoeffQT( cs, partitioner, COMPONENT_Y, subTuIdx, cuCtx );
  }
  if (hasChroma)
  {
    xEncCoeffQT( cs, partitioner, COMPONENT_Cb, subTuIdx);
    xEncCoeffQT( cs, partitioner, COMPONENT_Cr, subTuIdx);
  }

  CodingUnit& cu = *cs.getCU(partitioner.chType);

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if (cuCtx && hasLuma && CS::isDualITree(cs))
#else
  if (cuCtx && hasLuma && cu.isSepTree())
#endif
  {
    m_CABACEstimator->residual_lfnst_mode(cu, *cuCtx);
  }

  uint64_t fracBits = m_CABACEstimator->getEstFracBits();
  return fracBits;
}

uint64_t IntraSearch::xGetIntraFracBitsQTSingleChromaComponent( CodingStructure &cs, Partitioner &partitioner, const ComponentID compID )
{
  m_CABACEstimator->resetBits();

  if( compID == COMPONENT_Cb )
  {
    //intra mode coding
    PredictionUnit &pu = *cs.getPU( partitioner.currArea().lumaPos(), partitioner.chType );
    m_CABACEstimator->intra_chroma_pred_mode( pu );
    //xEncIntraHeader(cs, partitioner, false, true);
  }
  CHECK( partitioner.currTrDepth != 1, "error in the depth!" );
  const UnitArea &currArea = partitioner.currArea();

  TransformUnit &currTU = *cs.getTU(currArea.block(partitioner.chType), partitioner.chType);

  //cbf coding
  const bool prevCbf = ( compID == COMPONENT_Cr ? TU::getCbfAtDepth( currTU, COMPONENT_Cb, partitioner.currTrDepth ) : false );
  m_CABACEstimator->cbf_comp(TU::getCbfAtDepth(currTU, compID, partitioner.currTrDepth), currArea.blocks[compID],
                             partitioner.currTrDepth - 1, prevCbf, currTU.cu->getBdpcmMode(compID));
  //coeffs coding and cross comp coding
  if( TU::getCbf( currTU, compID ) )
  {
    m_CABACEstimator->residual_coding( currTU, compID );
  }

  uint64_t fracBits = m_CABACEstimator->getEstFracBits();
  return fracBits;
}

uint64_t IntraSearch::xGetIntraFracBitsQTChroma(TransformUnit& currTU, const ComponentID &compID)
{
  m_CABACEstimator->resetBits();
  // Include Cbf and jointCbCr flags here as we make decisions across components

  if ( currTU.jointCbCr )
  {
    const bool cbfMaskCb = TU::getCbf(currTU, COMPONENT_Cb);
    const bool cbfMaskCr = TU::getCbf(currTU, COMPONENT_Cr);
    const int  cbfMask   = (cbfMaskCb ? CBF_MASK_CB : 0) + (cbfMaskCr ? CBF_MASK_CR : 0);

    m_CABACEstimator->cbf_comp(cbfMaskCb, currTU.blocks[COMPONENT_Cb], currTU.depth, false,
                              currTU.cu->getBdpcmMode(COMPONENT_Cb));
    m_CABACEstimator->cbf_comp(cbfMaskCr, currTU.blocks[COMPONENT_Cr], currTU.depth, cbfMaskCb,
                               currTU.cu->getBdpcmMode(COMPONENT_Cr));

    if (cbfMask != 0)
    {
      m_CABACEstimator->joint_cb_cr( currTU, cbfMask );
    }
    if (cbfMaskCb)
    {
      m_CABACEstimator->residual_coding( currTU, COMPONENT_Cb );
    }
    if (cbfMaskCr)
    {
      m_CABACEstimator->residual_coding( currTU, COMPONENT_Cr );
    }
  }
  else
  {
    if ( compID == COMPONENT_Cb )
    {
      m_CABACEstimator->cbf_comp(TU::getCbf(currTU, compID), currTU.blocks[compID], currTU.depth, false,
                                 currTU.cu->getBdpcmMode(compID));
    }
    else
    {
      const bool cbCbf    = TU::getCbf( currTU, COMPONENT_Cb );
      const bool crCbf    = TU::getCbf( currTU, compID );
      const int  cbfMask  = (cbCbf ? CBF_MASK_CB : 0) + (crCbf ? CBF_MASK_CR : 0);
      m_CABACEstimator->cbf_comp(crCbf, currTU.blocks[compID], currTU.depth, cbCbf,
                                 currTU.cu->getBdpcmMode(compID));
      m_CABACEstimator->joint_cb_cr( currTU, cbfMask );
    }
  }

  if( !currTU.jointCbCr && TU::getCbf( currTU, compID ) )
  {
    m_CABACEstimator->residual_coding( currTU, compID );
  }

  uint64_t fracBits = m_CABACEstimator->getEstFracBits();
  return fracBits;
}
#if JVET_W0103_INTRA_MTS
void IntraSearch::xSelectAMTForFullRD(TransformUnit &tu, const ModeInfo& modeInfo

#if JVET_AG0136_INTRA_TMP_LIC
                                      , InterPrediction* pcInterPred
#endif
)
{
  if (!tu.blocks[COMPONENT_Y].valid())
  {
    return;
  }

  if (!tu.cu->mtsFlag)
  {
    return;
  }

  CodingStructure &cs = *tu.cs;
  m_pcRdCost->setChromaFormat(cs.sps->getChromaFormatIdc());

  const CompArea      &area = tu.blocks[COMPONENT_Y];

  const ChannelType    chType = toChannelType(COMPONENT_Y);


  PelBuf         piOrg = cs.getOrgBuf(area);
  PelBuf         piPred = cs.getPredBuf(area);
  PelBuf         piResi = cs.getResiBuf(area);

#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST
  PredictionUnit& pu = *cs.getPU(area.pos(), chType);
#else
  const PredictionUnit& pu = *cs.getPU(area.pos(), chType);
#endif
  //===== init availability pattern =====
  PelBuf sharedPredTS(m_pSharedPredTransformSkip[COMPONENT_Y], area);
  initIntraPatternChType(*tu.cu, area);

  //===== get prediction signal =====
#if CACHE_INTRA_PREDICTIONS
  PredictionCacheEntry& cacheEntry = m_cachedPredictions[modeInfo];
#if JVET_AK0118_BF_FOR_INTRA_PRED
  if (!cacheEntry.isValid() || !cacheEntry.isBfFiltered() )
#else
  if (!cacheEntry.isValid())
#endif
  {
#endif
#if INTRA_TMP && JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST
    if (PU::isTmp(pu, chType))
    {
      int foundCandiNum;
      RefTemplateType tempType = getRefTemplateType(*(tu.cu), tu.cu->blocks[COMPONENT_Y]);
      if (tempType != RefTemplateType::NO_TEMPLATE)
      {
#if JVET_AD0086_ENHANCED_INTRA_TMP
#if !JVET_AH0200_INTRA_TMP_BV_REORDER
        if (pu.cu->tmpIsSubPel)
        {
          xPadForInterpolation(tu.cu);
        }
#endif
        generateTMPrediction(piPred.buf, piPred.stride, foundCandiNum, pu
#if JVET_AG0136_INTRA_TMP_LIC
                           , (tu.cu)->tmpLicFlag
                           , !(tu.cu)->tmpFlmFlag
#endif
        );
#if JVET_AG0136_INTRA_TMP_LIC
        if ((tu.cu)->tmpLicFlag)
        {
          if (!(tu.cu)->tmpFusionFlag)
          {
#if JVET_AH0200_INTRA_TMP_BV_REORDER
            PelBuf bufDumb;
            pcInterPred->LicItmp(pu, bufDumb, false);
            const auto& arrayLicParams = pcInterPred->getArrayLicParams();
#else
            const auto& arrayLicParams = getMemLicParams(0, (tu.cu)->tmpIdx);
#endif
            piPred.linearTransform(arrayLicParams[1], arrayLicParams[0], arrayLicParams[2], true, (tu.cu)->cs->slice->clpRng(COMPONENT_Y));
          }
        }
#endif
        xGenerateTmpFlmPred(piPred, pu.lwidth(), pu.lheight(), tempType, tu.cu);
        xTMPFusionApplyModel(piPred, pu.lwidth(), pu.lheight(), tempType, tu.cu
#if JVET_AG0136_INTRA_TMP_LIC
                           , (tu.cu)->tmpLicFlag
#endif
        );
#else
        generateTMPrediction(piPred.buf, piPred.stride, pu.Y(), foundCandiNum, tu.cu);
#endif
        pu.interDir = 1;              // use list 0 for IBC mode
        pu.refIdx[REF_PIC_LIST_0] = IBC_REF_IDX;
#if JVET_AD0086_ENHANCED_INTRA_TMP
        CodingUnit *cu         = pu.cu;
        int         pX, pY;
#if JVET_AG0136_INTRA_TMP_LIC
      const int tmpIdx = cu->tmpFusionFlag ? (cu->tmpLicFlag ? m_tmpFusionInfoUseMR : m_tmpFusionInfo)[cu->tmpIdx].tmpFusionIdx : cu->tmpIdx;
      pX = (cu->tmpLicFlag ? m_tmpXdispUseMR : m_tmpXdisp)[tmpIdx];
      pY = (cu->tmpLicFlag ? m_tmpYdispUseMR : m_tmpYdisp)[tmpIdx];
#else
      int tmpIdx = cu->tmpFusionFlag ? m_tmpFusionInfo[cu->tmpIdx].tmpFusionIdx : cu->tmpIdx;
      pX = m_tmpXdisp[tmpIdx];
      pY = m_tmpYdisp[tmpIdx];
#endif
#if JVET_AG0136_INTRA_TMP_LIC
      if (cu->tmpFusionFlag && (((cu->tmpLicFlag ? m_tmpFusionInfoUseMR : m_tmpFusionInfo)[cu->tmpIdx].tmpFusionNumber < 1) || (cu->tmpLicFlag ? m_tmpFusionInfoUseMR : m_tmpFusionInfo)[cu->tmpIdx].bFilter))
#else
      if (cu->tmpFusionFlag
          && ((m_tmpFusionInfo[cu->tmpIdx].tmpFusionNumber < 1) || m_tmpFusionInfo[cu->tmpIdx].bFilter))
#endif
      {
        pu.mv[0].set(pX << MV_FRACTIONAL_BITS_INTERNAL, pY << MV_FRACTIONAL_BITS_INTERNAL);
        pu.bv.set(pX, pY);
      }
#else
        pu.mv->set(m_tempLibFast.getX() << MV_FRACTIONAL_BITS_INTERNAL, m_tempLibFast.getY() << MV_FRACTIONAL_BITS_INTERNAL);
        pu.bv.set(m_tempLibFast.getX(), m_tempLibFast.getY());
#endif
      }
      else
      {
        foundCandiNum = 1;
#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST 
        generateTmDcPrediction(piPred.buf, piPred.stride, pu.lwidth(), pu.lheight(), 1 << (tu.cu->cs->sps->getBitDepth(ChannelType::LUMA) - 1), pu.cu);
#else
        generateTmDcPrediction(piPred.buf, piPred.stride, pu.lwidth(), pu.lheight(), 1 << (tu.cu->cs->sps->getBitDepth(CHANNEL_TYPE_LUMA) - 1));
#endif 

        pu.interDir = 1;             // use list 0 for IBC mode
        pu.refIdx[REF_PIC_LIST_0] = IBC_REF_IDX;
        pu.mv->set(0, 0);
        pu.bv.set(0, 0);
      }
#if INTRA_OBMC
      if (pu.cu->obmcFlag)
      {
        PU::spanMotionInfo(pu);
        pu.cu->isobmcMC = true;
        m_pcInterPred->subBlockOBMC(pu, nullptr, true, false);
        pu.cu->isobmcMC = false;
      }
#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST
      pu.cu->intraTmpDimdMode = deriveIpmForTransform(*pu.cu, piPred
#if JVET_AK0217_INTRA_MTSS || JVET_AI0050_INTER_MTSS
        , pu.cu->dimdDerivedIntraDir2nd
#endif
      );
#endif
#endif
      CHECK(foundCandiNum < 1, "");
  
    }
    else
#endif
    if (PU::isMIP(pu, chType))
    {
      initIntraMip(pu, area);
      predIntraMip(COMPONENT_Y, piPred, pu);
    }
#if EIP
    else if (PU::isEIP(pu, chType))
    {
      const CPelBuf eipSaveBuf(pu.cu->eipMerge ? m_eipMergePredBuf[pu.intraDir[ChannelType::LUMA]] : m_eipPredBuf[pu.intraDir[ChannelType::LUMA] + (pu.cu->eipMmFlag ? m_numSigEip: 0)], pu.Y());
      piPred.copyFrom(eipSaveBuf);
    }
#endif
    else
    {
      predIntraAng(COMPONENT_Y, piPred, pu);
    }

#if CACHE_INTRA_PREDICTIONS
    cacheEntry.store(piPred);
#if JVET_AK0118_BF_FOR_INTRA_PRED
    cacheEntry.setBfFiltered();
#endif
  }
  else
  {
    cacheEntry.retrieve(piPred);
#if JVET_AJ0249_NEURAL_NETWORK_BASED
    if (PU::getFinalIntraMode(pu, chType) == PNN_IDX)
    {
      tu.cu->indicesRepresentationPnn[COMPONENT_Y] = m_indicesRepresentationPnn[COMPONENT_Y];
    }
#endif
#if INTRA_TMP
    if (PU::isTmp(pu, chType))
    {
#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST
      pu.cu->intraTmpDimdMode = deriveIpmForTransform(*pu.cu, piPred
#if JVET_AK0217_INTRA_MTSS || JVET_AI0050_INTER_MTSS
        , pu.cu->dimdDerivedIntraDir2nd
#endif
      );
#endif
#if INTRA_OBMC
      setIntraTmpBvInfo(pu);
#endif
    }
#endif
  }
#endif
#if MIP_DIMD_LFNST
  if (PU::isMIP(pu, chType) && pu.cu->lfnstIdx > 0)
  {
    pu.cu->mipDimdMode = deriveIpmForTransform(*pu.cu, piPred
#if JVET_AK0217_INTRA_MTSS || JVET_AI0050_INTER_MTSS
      , pu.cu->dimdDerivedIntraDir2nd
#endif
    );
  }
#endif
#if RSGPM
  if (PU::isRegressionSgpm(pu))
  {
    pu.cu->sgpmDimdMode = deriveIpmForTransform(*pu.cu, piPred);
  }
#endif

  // save prediction
  sharedPredTS.copyFrom(piPred);
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  if (PU::getFinalIntraMode(pu, chType) == PNN_IDX)
  {
    m_indicesRepresentationPnn[COMPONENT_Y] = tu.cu->indicesRepresentationPnn[COMPONENT_Y];
  }
#endif
  const Slice           &slice = *cs.slice;
  //===== get residual signal =====
  piResi.copyFrom(piOrg);
  if (slice.getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())
  {
    piResi.rspSignal(m_pcReshape->getFwdLUT());
    piResi.subtract(piPred);
  }
  else
  {
    piResi.subtract(piPred);
  }
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
  if (!tu.cu->lfnstIdx && tu.mtsIdx[0] == MtsType::DCT2_DCT2 && tu.cs->sps->getImplicitMtsIntraEnabled())
  {
#if JVET_AK0217_INTRA_MTSS
    bool secondGroup = false;
    tu.intraDirStat = TU::getFinalIntraModeForTransform(tu, COMPONENT_Y, secondGroup);
#else
    tu.intraDirStat = TU::getFinalIntraModeForTransform(tu, COMPONENT_Y);
#endif
  }
#endif
  // do transform and calculate Coeff AbsSum for all MTS candidates
#if JVET_Y0142_ADAPT_INTRA_MTS
  int nCands = MTS_NCANDS[2];
  if (m_coeffAbsSumDCT2 >= 0 && m_coeffAbsSumDCT2 <= MTS_TH_COEFF[0])
  {
    nCands = MTS_NCANDS[0];
  }
  else if (m_coeffAbsSumDCT2 > MTS_TH_COEFF[0] && m_coeffAbsSumDCT2 <= MTS_TH_COEFF[1])
  {
    nCands = MTS_NCANDS[1];
  }
#if JVET_Y0142_ADAPT_INTRA_MTS_SPS
  if (cs.sps->getIntraMtsOneCand() && CU::isIntra(*tu.cu)) nCands = 1;
#endif
  std::vector<std::pair<int, uint64_t>> coeffAbsSum(nCands);
  for (int i = 0; i < nCands; i++)
#else
  std::vector<std::pair<int, uint64_t>> coeffAbsSum(4);
  for (int i = 0; i < 4; i++)
#endif
  {
    tu.mtsIdx[0] = MtsType::DST7_DST7 + i;
    uint64_t AbsSum = m_pcTrQuant->transformNxN(tu);
    coeffAbsSum[i] = { i, AbsSum };
  }
  std::stable_sort(coeffAbsSum.begin(), coeffAbsSum.end(), [](const std::pair<int, uint64_t> & l, const std::pair<int, uint64_t> & r) {return l.second < r.second; });
#if JVET_Y0142_ADAPT_INTRA_MTS
  for (int i = 0; i < nCands; i++)
#else
  for (int i = 0; i < 4; i++)
#endif
  {
    m_testAMTForFullRD[i] = coeffAbsSum[i].first;
  }
#if JVET_Y0142_ADAPT_INTRA_MTS
  m_numCandAMTForFullRD = nCands;
#else
  m_numCandAMTForFullRD = 4;
#endif
#if !JVET_Y0142_ADAPT_INTRA_MTS
  if (m_pcEncCfg->getUseFastLfnst())
  {
    double skipThreshold = 1.0 + 1.0 / sqrt((double)(area.width*area.height));
    skipThreshold = std::max(skipThreshold, 1.03);
    for (int i = 1; i < m_numCandAMTForFullRD; i++)
    {
      if (coeffAbsSum[i].second > skipThreshold * coeffAbsSum[0].second)
      {
        m_numCandAMTForFullRD = i;
        break;
      }
    }
  }
#endif
}
#endif

void IntraSearch::xIntraCodingTUBlock(TransformUnit &tu, const ComponentID &compID, Distortion &dist, const ModeInfo *modeInfo,
                                      const int &default0Save1Load2, uint32_t *numSig, TrModeList *trModes,
                                      const bool loadTr
#if JVET_AG0136_INTRA_TMP_LIC
                                      , InterPrediction* pcInterPred
#endif
)
{
  if (!tu.blocks[compID].valid())
  {
    return;
  }

  CodingStructure &cs                       = *tu.cs;
  m_pcRdCost->setChromaFormat(cs.sps->getChromaFormatIdc());

  const CompArea      &area                 = tu.blocks[compID];
  const SPS           &sps                  = *cs.sps;
#if JVET_V0094_AF0112_BILATERAL_FILTER
  const PPS           &pps                  = *cs.pps;
#endif

  const ChannelType    chType               = toChannelType(compID);
  const int            bitDepth             = sps.getBitDepth(chType);

  PelBuf         piOrg                      = cs.getOrgBuf    (area);
  PelBuf         piPred                     = cs.getPredBuf   (area);
  PelBuf         piResi                     = cs.getResiBuf   (area);
  PelBuf         piReco                     = cs.getRecoBuf   (area);
#if JVET_AD0086_ENHANCED_INTRA_TMP
  PredictionUnit &pu          = *cs.getPU(area.pos(), chType);
#else
  const PredictionUnit &pu          = *cs.getPU(area.pos(), chType);
#endif
  const uint32_t        chFinalMode = PU::getFinalIntraMode(pu, chType);

  //===== init availability pattern =====
  CHECK( tu.jointCbCr && compID == COMPONENT_Cr, "wrong combination of compID and jointCbCr" );
  bool jointCbCr = tu.jointCbCr && compID == COMPONENT_Cb;

  if (compID == COMPONENT_Y)
  {
#if CACHE_INTRA_PREDICTIONS
    bool isCached = true;
#if JVET_AK0118_BF_FOR_INTRA_PRED
    bool isBfFiltered = false;
#endif
    PredictionCacheEntry *cacheEntry = nullptr;
    isCached = isCached && modeInfo != nullptr;
    if (isCached)
    {
      auto  modeKey = *modeInfo;
      if(tu.cu->bdpcmMode != BdpcmMode::NONE)
      {
        modeKey = ModeInfo(false, false, 0,  BDPCM_IDX + (tu.cu->bdpcmMode == BdpcmMode::HOR ? 0 : 1));
      }
      cacheEntry = &m_cachedPredictions[modeKey];
      isCached = isCached && cacheEntry->isValid();
#if JVET_AK0118_BF_FOR_INTRA_PRED
      isBfFiltered = cacheEntry->isBfFiltered();
#endif
    }

#if JVET_AK0118_BF_FOR_INTRA_PRED
    if (!isCached || !isBfFiltered)
#else
    if (!isCached)
#endif
    {
#endif
      // Perform the prediction
      PelBuf sharedPredTS( m_pSharedPredTransformSkip[compID], area );
      if( default0Save1Load2 != 2 )
      {
        CompArea areaPredReg(COMPONENT_Y, tu.chromaFormat, area);
        initIntraPatternChType(*tu.cu, area);
        //===== get prediction signal =====
        if (compID != COMPONENT_Y && tu.cu->bdpcmModeChroma == BdpcmMode::NONE && PU::isLMCMode(chFinalMode))
        {
          xGetLumaRecPixels( pu, area );
          predIntraChromaLM(compID, piPred, pu, area, chFinalMode);
        }
        else
        {
#if INTRA_TMP
          if (PU::isTmp(pu, chType))
          {
            int foundCandiNum;
            RefTemplateType tempType = getRefTemplateType(*(tu.cu), tu.cu->blocks[COMPONENT_Y]);
            if (tempType != RefTemplateType::NO_TEMPLATE)
            {
#if JVET_AD0086_ENHANCED_INTRA_TMP
#if !JVET_AH0200_INTRA_TMP_BV_REORDER
              if (pu.cu->tmpIsSubPel)
              {
                xPadForInterpolation(tu.cu);
              }
#endif
              int placeHolder;
              generateTMPrediction(piPred.buf, piPred.stride, placeHolder, pu
#if JVET_AG0136_INTRA_TMP_LIC
                , (tu.cu)->tmpLicFlag
                , !(tu.cu)->tmpFlmFlag
#endif
              );
#if JVET_AG0136_INTRA_TMP_LIC
              if ((tu.cu)->tmpLicFlag)
              {
                if (!(tu.cu)->tmpFusionFlag)
                {
#if JVET_AH0200_INTRA_TMP_BV_REORDER
                  PelBuf bufDumb;
                  pcInterPred->LicItmp(pu, bufDumb, false);
                  const auto& arrayLicParams = pcInterPred->getArrayLicParams();
#else
                  const auto& arrayLicParams = getMemLicParams(0, (tu.cu)->tmpIdx);
#endif
                  piPred.linearTransform(arrayLicParams[1], arrayLicParams[0], arrayLicParams[2], true, (tu.cu)->cs->slice->clpRng(COMPONENT_Y));
                }
              }
#endif
            xGenerateTmpFlmPred(piPred, pu.lwidth(), pu.lheight(), tempType, pu.cu);
            xTMPFusionApplyModel(piPred, pu.lwidth(), pu.lheight(), tempType, pu.cu
#if JVET_AG0136_INTRA_TMP_LIC
              , (tu.cu)->tmpLicFlag
#endif
            );
            foundCandiNum = 1;
#else
              generateTMPrediction(piPred.buf, piPred.stride, pu.Y(), foundCandiNum, tu.cu);
#endif
              pu.interDir = 1;             // use list 0 for IBC mode
              pu.refIdx[REF_PIC_LIST_0] = IBC_REF_IDX;   // last idx in the list
#if JVET_AD0086_ENHANCED_INTRA_TMP
              CodingUnit *cu = pu.cu;
              int pX, pY;
#if JVET_AG0136_INTRA_TMP_LIC
              const int tmpIdx = cu->tmpFusionFlag ? ((tu.cu)->tmpLicFlag ? m_tmpFusionInfoUseMR : m_tmpFusionInfo)[cu->tmpIdx].tmpFusionIdx : cu->tmpIdx;
              pX = (cu->tmpLicFlag ? m_tmpXdispUseMR : m_tmpXdisp)[tmpIdx];
              pY = (cu->tmpLicFlag ? m_tmpYdispUseMR : m_tmpYdisp)[tmpIdx];
#else
              int tmpIdx = cu->tmpFusionFlag ? m_tmpFusionInfo[cu->tmpIdx].tmpFusionIdx : cu->tmpIdx;
              pX = m_tmpXdisp[tmpIdx];
              pY = m_tmpYdisp[tmpIdx];
#endif
#if JVET_AG0136_INTRA_TMP_LIC
              if (cu->tmpFusionFlag && ((((tu.cu)->tmpLicFlag ? m_tmpFusionInfoUseMR : m_tmpFusionInfo)[cu->tmpIdx].tmpFusionNumber < 1) || ((tu.cu)->tmpLicFlag ? m_tmpFusionInfoUseMR : m_tmpFusionInfo)[cu->tmpIdx].bFilter))
#else
              if (cu->tmpFusionFlag
                && ((m_tmpFusionInfo[cu->tmpIdx].tmpFusionNumber < 1) || m_tmpFusionInfo[cu->tmpIdx].bFilter))
#endif
              {
                pu.mv[0].set(pX << MV_FRACTIONAL_BITS_INTERNAL, pY << MV_FRACTIONAL_BITS_INTERNAL);
                pu.bv.set(pX, pY);
              }
#else
              pu.mv->set(m_tempLibFast.getX() << MV_FRACTIONAL_BITS_INTERNAL, m_tempLibFast.getY() << MV_FRACTIONAL_BITS_INTERNAL);
              pu.bv.set(m_tempLibFast.getX(), m_tempLibFast.getY());
#endif
            }
            else
            {
              foundCandiNum = 1;
#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST 
              generateTmDcPrediction(piPred.buf, piPred.stride, pu.lwidth(), pu.lheight(), 1 << (tu.cu->cs->sps->getBitDepth(ChannelType::LUMA) - 1), pu.cu);
#else
              generateTmDcPrediction(piPred.buf, piPred.stride, pu.lwidth(), pu.lheight(), 1 << (tu.cu->cs->sps->getBitDepth(CHANNEL_TYPE_LUMA) - 1));
#endif 

              pu.interDir = 1;             // use list 0 for IBC mode
              pu.refIdx[REF_PIC_LIST_0] = IBC_REF_IDX;   // last idx in the list
              pu.mv->set(0, 0);
              pu.bv.set(0, 0);
            }
#if INTRA_OBMC
            if (pu.cu->obmcFlag)
            {
              PU::spanMotionInfo(pu);
              pu.cu->isobmcMC = true;
              m_pcInterPred->subBlockOBMC(pu, nullptr, true, false);
              pu.cu->isobmcMC = false;
            }
            pu.cu->intraTmpDimdMode = deriveIpmForTransform(*pu.cu, piPred
#if JVET_AK0217_INTRA_MTSS || JVET_AI0050_INTER_MTSS
              , pu.cu->dimdDerivedIntraDir2nd
#endif
            );
#endif
            CHECK(foundCandiNum < 1, "");
          }
          else if (PU::isMIP(pu, chType))
#else
          if (PU::isMIP(pu, chType))
#endif
          {
            initIntraMip(pu, area);
#if DIMD
            predIntraMip(compID, piPred, pu);
#else
            predIntraMip(compID, piPred, pu);
#endif
          }
#if EIP
          else if (PU::isEIP(pu, chType))
          {
            const CPelBuf eipSaveBuf(pu.cu->eipMerge ? m_eipMergePredBuf[pu.intraDir[ChannelType::LUMA]] : m_eipPredBuf[pu.intraDir[ChannelType::LUMA] + (pu.cu->eipMmFlag ? m_numSigEip: 0)], pu.Y());
            piPred.copyFrom(eipSaveBuf);
#if JVET_AK0217_INTRA_MTSS
            const auto modeIdx = pu.cu->eipMmFlag ? ( pu.intraDir[ChannelType::LUMA] + m_numSigEip ) : pu.intraDir[ChannelType::LUMA];
            EipModelCandidate& eipModel = pu.cu->eipMerge ? m_eipMergeModel[ modeIdx ] : m_eipModel[ modeIdx ];

            CHECK( eipModel.eipDimdMode != pu.cu->eipModel.eipDimdMode, "EIP model eipDimdMode does not match" );
            CHECK( eipModel.eipDimdMode2nd != pu.cu->eipModel.eipDimdMode2nd, "EIP model eipDimdMode2nd does not match" );
#endif
          }
#endif
          else
          {
            predIntraAng(compID, piPred, pu);
#if DIMD
            if (compID != COMPONENT_Y && pu.isChromaFusion)
            {
              geneChromaFusionPred(compID, piPred, pu);
            }
#endif
          }
        }

        // save prediction
        if (default0Save1Load2 == 1)
        {
          sharedPredTS.copyFrom(piPred);
        }
#if JVET_AJ0249_NEURAL_NETWORK_BASED
        if (chFinalMode == PNN_IDX)
        {
          m_indicesRepresentationPnn[compID] = tu.cu->indicesRepresentationPnn[compID];
        }
#endif
      }
      else
      {
        // load prediction
        piPred.copyFrom(sharedPredTS);
#if JVET_AJ0249_NEURAL_NETWORK_BASED
        if (chFinalMode == PNN_IDX)
        {
          tu.cu->indicesRepresentationPnn[compID] = m_indicesRepresentationPnn[compID];
        }
#endif
#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST
      if (PU::isTmp(pu, chType)){
      pu.cu->intraTmpDimdMode = deriveIpmForTransform(*pu.cu, piPred
#if JVET_AK0217_INTRA_MTSS || JVET_AI0050_INTER_MTSS
        , pu.cu->dimdDerivedIntraDir2nd
#endif
      );
#if INTRA_OBMC
      setIntraTmpBvInfo(pu);
#endif
      }
#endif
      }
#if CACHE_INTRA_PREDICTIONS
      // Cache prediction
      if (modeInfo != nullptr)
      {
        cacheEntry->store(piPred);
#if JVET_AJ0249_NEURAL_NETWORK_BASED
        if (chFinalMode == PNN_IDX)
        {
          m_indicesRepresentationPnn[compID] = tu.cu->indicesRepresentationPnn[compID];
        }
#endif
#if JVET_AK0118_BF_FOR_INTRA_PRED
        cacheEntry->setBfFiltered();
#endif
      }
    }
    else
    {
      CHECK(cacheEntry == nullptr, "Trying to retrieve a cache without first locating the relevant entry");
      cacheEntry->retrieve(piPred);
#if JVET_AJ0249_NEURAL_NETWORK_BASED
      if (chFinalMode == PNN_IDX)
      {
        tu.cu->indicesRepresentationPnn[compID] = m_indicesRepresentationPnn[compID];
      }
#endif
#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST
      if (PU::isTmp(pu, chType)){
      pu.cu->intraTmpDimdMode = deriveIpmForTransform(*pu.cu, piPred
#if JVET_AK0217_INTRA_MTSS || JVET_AI0050_INTER_MTSS
        , pu.cu->dimdDerivedIntraDir2nd
#endif
      );
#if INTRA_OBMC
      setIntraTmpBvInfo(pu);
#endif
      }
#endif
    }
#endif

#if MIP_DIMD_LFNST
    if (PU::isMIP(pu, chType) &&
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
      (pu.cu->lfnstIdx > 0 || tu.cs->sps->getImplicitMtsIntraEnabled()))
#else
      pu.cu->lfnstIdx > 0)
#endif
    {
      pu.cu->mipDimdMode = deriveIpmForTransform(*pu.cu, piPred
#if JVET_AK0217_INTRA_MTSS || JVET_AI0050_INTER_MTSS
        , pu.cu->dimdDerivedIntraDir2nd
#endif
      );
    }
#endif

#if DERIVE_VIPM && SGPM
#if JVET_AK0217_INTRA_MTSS
    bool deriveIpm = PU::isSgpm(pu, chType);
#else
    bool deriveIpm = false;
#if RSGPM
    deriveIpm |= PU::isRegressionSgpm(pu);
#endif
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
    deriveIpm |= pu.cu->sgpmFlag && pu.cs->sps->getImplicitMtsIntraEnabled();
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
    // GV TODO derived twice?
#if JVET_AK0222_SGPM_DIMD_LFNST
    if (pu.cu->sgpmFlag && pu.cu->lfnstIdx && pu.cu->lwidth() * pu.cu->lheight() < MAX_SGPM_VIPM_SIZE)
    {
      pu.cu->dimdDerivedIntraDir = deriveIpmForTransform(*pu.cu, piPred, pu.cu->dimdDerivedIntraDir2nd);
    }
#endif
  }

  DTRACE(g_trace_ctx, D_PRED, "@(%4d,%4d) [%2dx%2d] IMode=%d\n", tu.lx(), tu.ly(), tu.lwidth(), tu.lheight(),
         chFinalMode);
  //DTRACE_PEL_BUF( D_PRED, piPred, tu, tu.cu->predMode, COMPONENT_Y );

  const Slice           &slice = *cs.slice;
  bool flag = slice.getLmcsEnabledFlag() && (slice.isIntra() || (!slice.isIntra() && m_pcReshape->getCTUFlag()));
#if JVET_W0103_INTRA_MTS
  if (!tu.cu->mtsFlag && isLuma(compID))
#else
  if (isLuma(compID))
#endif
  {
    //===== get residual signal =====
    piResi.copyFrom( piOrg  );
    if (slice.getLmcsEnabledFlag() && m_pcReshape->getCTUFlag() && compID == COMPONENT_Y)
    {
      CompArea      tmpArea(COMPONENT_Y, area.chromaFormat, Position(0, 0), area.size());
      PelBuf        tmpPred = m_tmpStorageCtu.getBuf(tmpArea);
      tmpPred.copyFrom(piPred);
      piResi.rspSignal(m_pcReshape->getFwdLUT());
      piResi.subtract(tmpPred);
    }
    else
    {
      piResi.subtract( piPred );
    }
  }

  //===== transform and quantization =====
  //--- init rate estimation arrays for RDOQ ---
  //--- transform and quantization           ---
  TCoeff absSum = 0;

  const QpParam cQP(tu, compID);

#if RDOQ_CHROMA_LAMBDA
  m_pcTrQuant->selectLambda(compID);
#endif

  flag =flag && (tu.blocks[compID].width*tu.blocks[compID].height > 4);
  if (flag && isChroma(compID) && slice.getPicHeader()->getLmcsChromaResidualScaleFlag() )
  {
    int cResScaleInv = tu.getChromaAdj();
    double cResScale = (double)(1 << CSCALE_FP_PREC) / (double)cResScaleInv;
    m_pcTrQuant->setLambda(m_pcTrQuant->getLambda() / (cResScale*cResScale));
  }

  PelBuf          crOrg;
  PelBuf          crPred;
  PelBuf          crResi;
  PelBuf          crReco;

  if (isChroma(compID))
  {
    const CompArea &crArea = tu.blocks[ COMPONENT_Cr ];
    crOrg  = cs.getOrgBuf  ( crArea );
    crPred = cs.getPredBuf ( crArea );
    crResi = cs.getResiBuf ( crArea );
    crReco = cs.getRecoBuf ( crArea );
  }
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
  if (isLuma(compID) && tu.mtsIdx[0] == MtsType::DCT2_DCT2 && tu.cs->sps->getImplicitMtsIntraEnabled())
  {
#if JVET_AK0217_INTRA_MTSS
    bool secondGroup = false;
    tu.intraDirStat = TU::getFinalIntraModeForTransform(tu, COMPONENT_Y, secondGroup);
#else
    tu.intraDirStat = TU::getFinalIntraModeForTransform(tu, COMPONENT_Y);
#endif
  }
#endif
  if ( jointCbCr )
  {
    // Lambda is loosened for the joint mode with respect to single modes as the same residual is used for both chroma blocks
    const int    absIct = abs( TU::getICTMode(tu) );
    const double lfact  = ( absIct == 1 || absIct == 3 ? 0.8 : 0.5 );
    m_pcTrQuant->setLambda( lfact * m_pcTrQuant->getLambda() );
  }
  if ( sps.getJointCbCrEnabledFlag() && isChroma(compID) && (tu.cu->cs->slice->getSliceQp() > 18) )
  {
    m_pcTrQuant->setLambda( 1.3 * m_pcTrQuant->getLambda() );
  }

  if( isLuma(compID) )
  {
    if (trModes)
    {
#if JVET_Y0142_ADAPT_INTRA_MTS
      m_pcTrQuant->transformNxN(tu, compID, cQP, *trModes, 8);
#else
      m_pcTrQuant->transformNxN(tu, compID, cQP, *trModes, m_pcEncCfg->getMtsIntraMaxCand());
#endif
      tu.mtsIdx[compID] = trModes->at(0).first;
    }
    if (!(m_pcEncCfg->getCostMode() == COST_LOSSLESS_CODING && slice.isLossless()
          && tu.mtsIdx[compID] == MtsType::DCT2_DCT2)
        || tu.cu->bdpcmMode != BdpcmMode::NONE)
    {
      m_pcTrQuant->transformNxN(tu, compID, cQP, absSum, m_CABACEstimator->getCtx(), loadTr);
    }

    DTRACE(g_trace_ctx, D_TU_ABS_SUM, "%d: comp=%d, abssum=%d\n", DTRACE_GET_COUNTER(g_trace_ctx, D_TU_ABS_SUM), compID,
           absSum);
#if JVET_Y0142_ADAPT_INTRA_MTS
    if (isLuma(compID) && tu.mtsIdx[compID] > MtsType::SKIP)
    {
      bool signHiding = cs.slice->getSignDataHidingEnabledFlag();
      CoeffCodingContext  cctx(tu, compID, signHiding, BdpcmMode::NONE);
      const TCoeff*       coeff = tu.getCoeffs(compID).buf;
      int          scanPosLast = -1;
      uint64_t     coeffAbsSum = 0;

      for (int scanPos = 0; scanPos < cctx.maxNumCoeff(); scanPos++)
      {
        unsigned blkPos = cctx.blockPos(scanPos);
        if (coeff[blkPos])
        {
          scanPosLast = scanPos;
          coeffAbsSum += abs(coeff[blkPos]);
        }
      }
      int nCands = (coeffAbsSum > MTS_TH_COEFF[1]) ? MTS_NCANDS[2] : (coeffAbsSum > MTS_TH_COEFF[0]) ? MTS_NCANDS[1] : MTS_NCANDS[0];
#if JVET_Y0142_ADAPT_INTRA_MTS_SPS
      if (cs.sps->getIntraMtsOneCand() && CU::isIntra(*tu.cu))
      {
        nCands = 1;
      }
#endif
      bool isInvalid = (scanPosLast <= 0) || ((tu.mtsIdx[COMPONENT_Y] - MtsType::DST7_DST7) >= nCands);
      if (isInvalid)
      {
        m_validMtsReturn = false;
        dist = MAX_INT;
        return;
      }
    }
#endif
    if (m_pcEncCfg->getCostMode() == COST_LOSSLESS_CODING && slice.isLossless()
        && tu.mtsIdx[compID] == MtsType::DCT2_DCT2 && BdpcmMode::NONE == tu.cu->bdpcmMode)
    {
      absSum = 0;
      tu.getCoeffs(compID).fill(0);
      TU::setCbfAtDepth(tu, compID, tu.depth, 0);
    }

    //--- inverse transform ---
    if (absSum > 0)
    {
      m_pcTrQuant->invTransformNxN(tu, compID, piResi, cQP);
    }
    else
    {
      piResi.fill(0);
    }
  }
  else // chroma
  {
    ComponentID codeCompId =
      tu.jointCbCr != 0 ? ((tu.jointCbCr & CBF_MASK_CB) != 0 ? COMPONENT_Cb : COMPONENT_Cr) : compID;

    const QpParam qpCbCr(tu, codeCompId);

    if( tu.jointCbCr )
    {
      ComponentID otherCompId = ( codeCompId==COMPONENT_Cr ? COMPONENT_Cb : COMPONENT_Cr );
      tu.getCoeffs( otherCompId ).fill(0); // do we need that?
      TU::setCbfAtDepth (tu, otherCompId, tu.depth, false );
    }
    PelBuf& codeResi = ( codeCompId == COMPONENT_Cr ? crResi : piResi );
    absSum           = 0;

    if (trModes)
    {
      m_pcTrQuant->transformNxN(tu, codeCompId, qpCbCr, *trModes, m_pcEncCfg->getMtsIntraMaxCand());
      tu.mtsIdx[codeCompId] = trModes->at(0).first;
      if (tu.jointCbCr)
      {
        tu.mtsIdx[(codeCompId == COMPONENT_Cr) ? COMPONENT_Cb : COMPONENT_Cr] = MtsType::DCT2_DCT2;
      }
    }
    // encoder bugfix: Set loadTr to aovid redundant transform process
    if (!(m_pcEncCfg->getCostMode() == COST_LOSSLESS_CODING && slice.isLossless()
          && tu.mtsIdx[compID] == MtsType::DCT2_DCT2)
        || tu.cu->bdpcmModeChroma != BdpcmMode::NONE)
    {
      m_pcTrQuant->transformNxN(tu, codeCompId, qpCbCr, absSum, m_CABACEstimator->getCtx(), loadTr);
    }
    if ((m_pcEncCfg->getCostMode() == COST_LOSSLESS_CODING && slice.isLossless()
         && tu.mtsIdx[compID] == MtsType::DCT2_DCT2)
        && BdpcmMode::NONE == tu.cu->bdpcmModeChroma)
    {
      absSum = 0;
      tu.getCoeffs(compID).fill(0);
      TU::setCbfAtDepth(tu, compID, tu.depth, 0);
    }

    DTRACE(g_trace_ctx, D_TU_ABS_SUM, "%d: comp=%d, abssum=%d\n", DTRACE_GET_COUNTER(g_trace_ctx, D_TU_ABS_SUM),
           codeCompId, absSum);

    int codedCbfMask = 0;

    if (absSum > 0)
    {
      m_pcTrQuant->invTransformNxN(tu, codeCompId, codeResi, qpCbCr);
      codedCbfMask += codeCompId == COMPONENT_Cb ? CBF_MASK_CB : CBF_MASK_CR;
    }
    else
    {
      codeResi.fill(0);
    }

    if( tu.jointCbCr )
    {
      if (tu.jointCbCr == 3 && codedCbfMask == CBF_MASK_CB)
      {
        codedCbfMask = CBF_MASK_CBCR;
        TU::setCbfAtDepth (tu, COMPONENT_Cr, tu.depth, true );
      }
      if( tu.jointCbCr != codedCbfMask )
      {
        dist = std::numeric_limits<Distortion>::max();
        return;
      }
      m_pcTrQuant->invTransformICT( tu, piResi, crResi );
      absSum = codedCbfMask;
    }
  }

  //===== reconstruction =====
  if (flag && absSum > 0 && isChroma(compID) && slice.getPicHeader()->getLmcsChromaResidualScaleFlag())
  {
    piResi.scaleSignal(tu.getChromaAdj(), 0, tu.cu->cs->slice->clpRng(compID));
    if( jointCbCr )
    {
      crResi.scaleSignal(tu.getChromaAdj(), 0, tu.cu->cs->slice->clpRng(COMPONENT_Cr));
    }
  }

  if (slice.getLmcsEnabledFlag() && m_pcReshape->getCTUFlag() && compID == COMPONENT_Y)
  {
    CompArea      tmpArea(COMPONENT_Y, area.chromaFormat, Position(0,0), area.size());
    PelBuf        tmpPred = m_tmpStorageCtu.getBuf(tmpArea);
    tmpPred.copyFrom(piPred);
#if JVET_AG0145_ADAPTIVE_CLIPPING
    ClpRng clpRng = cs.slice->clpRng(compID);
    if (pu.cu->cs->sps->getUseLmcs() && pu.cu->cs->picHeader->getLmcsEnabledFlag())
    {
      std::vector<Pel>& fwdLUT = m_pcReshape->getFwdLUT();
      clpRng.min = fwdLUT[cs.slice->getLumaPelMin()];
      clpRng.max = fwdLUT[cs.slice->getLumaPelMax()];
    }
    else
    {
      clpRng.min = cs.slice->getLumaPelMin();
      clpRng.max = cs.slice->getLumaPelMax();
    }
    piReco.reconstruct(tmpPred, piResi, clpRng);
#else
    piReco.reconstruct(tmpPred, piResi, cs.slice->clpRng(compID));
#endif
  }
  else
  {
#if JVET_AG0145_ADAPTIVE_CLIPPING
    ClpRng clpRng = cs.slice->clpRng(compID);
    if (compID == COMPONENT_Y)
    {
      if (pu.cu->cs->sps->getUseLmcs() && pu.cu->cs->picHeader->getLmcsEnabledFlag())
      {
        std::vector<Pel>& fwdLUT = m_pcReshape->getFwdLUT();
        clpRng.min = fwdLUT[cs.slice->getLumaPelMin()];
        clpRng.max = fwdLUT[cs.slice->getLumaPelMax()];
      }
      else
      {
        clpRng.min = cs.slice->getLumaPelMin();
        clpRng.max = cs.slice->getLumaPelMax();
      }
    }
    piReco.reconstruct(piPred, piResi, clpRng);
#else
    piReco.reconstruct(piPred, piResi, cs.slice->clpRng( compID ));
#endif
    if( jointCbCr )
    {
      crReco.reconstruct(crPred, crResi, cs.slice->clpRng( COMPONENT_Cr ));
    }
  }


#if INTRA_TRANS_ENC_OPT
  if (isLuma(compID)
      && ((tu.mtsIdx[COMPONENT_Y] > MtsType::SKIP && !tu.cu->lfnstIdx) || (CS::isDualITree(cs) && tu.cu->lfnstIdx)))
  {
    bool signHiding = cs.slice->getSignDataHidingEnabledFlag();
    CoeffCodingContext  cctx(tu, COMPONENT_Y, signHiding, BdpcmMode::NONE);
    int scanPosLast = -1;
    TCoeff* coeff = tu.getCoeffs(compID).buf;
    for (int scanPos = cctx.maxNumCoeff() - 1; scanPos >= 0; scanPos--)
    {
      unsigned blkPos = cctx.blockPos(scanPos);
      if (coeff[blkPos])
      {
        scanPosLast = scanPos;
        break;
      }
    }
    if (scanPosLast < 1)
    {
      return;
    }
  }
#endif

#if SIGN_PREDICTION
  if (sps.getNumPredSigns() > 0)
  {
    bool bJccrWithCr = tu.jointCbCr && !(tu.jointCbCr >> 1);
    bool bIsJccr     = tu.jointCbCr && isChroma(compID);
    ComponentID signPredCompID = bIsJccr ? (bJccrWithCr ? COMPONENT_Cr : COMPONENT_Cb): compID;
    bool reshapeChroma = flag && (TU::getCbf(tu, signPredCompID) || tu.jointCbCr) && isChroma(signPredCompID) && slice.getPicHeader()->getLmcsChromaResidualScaleFlag();
    m_pcTrQuant->predCoeffSigns(tu, compID, reshapeChroma);
  }
#endif

#if JVET_V0094_AF0112_BILATERAL_FILTER
  CompArea tmpArea1(COMPONENT_Y, area.chromaFormat, Position(0, 0), area.size());
  PelBuf   tmpRecLuma;
  if (isLuma(compID))
  {
    tmpRecLuma = m_tmpStorageCtu.getBuf(tmpArea1);
    tmpRecLuma.copyFrom(piReco);
  }
#if JVET_X0071_CHROMA_BILATERAL_FILTER
  CompArea tmpArea2(compID, area.chromaFormat, Position(0, 0), area.size());
  PelBuf   tmpRecChroma;
  if (isChroma(compID))
  {
    tmpRecChroma = m_tmpStorageCtu.getBuf(tmpArea2);
    tmpRecChroma.copyFrom(piReco);
  }
#endif
  //===== update distortion =====
#if WCG_EXT

  if (m_pcEncCfg->getLumaLevelToDeltaQPMapping().isEnabled()
      || (m_pcEncCfg->getLmcs() && slice.getLmcsEnabledFlag()
          && (m_pcReshape->getCTUFlag() || (isChroma(compID) && m_pcEncCfg->getReshapeIntraCMD()))))
  {
    const CPelBuf orgLuma = cs.getOrgBuf(cs.area.blocks[COMPONENT_Y]);
    if (isLuma(compID))
    {
      if (!(m_pcEncCfg->getLumaLevelToDeltaQPMapping().isEnabled()))
      {
        tmpRecLuma.rspSignal(m_pcReshape->getInvLUT());
      }

      bool applyBIF = pps.getUseBIF() && m_bilateralFilter->getApplyBIF(tu, compID);
      if (applyBIF)
      {
        CompArea compArea    = tu.blocks[compID];
        PelBuf   recIPredBuf = cs.slice->getPic()->getRecoBuf(compArea);
        if (!(m_pcEncCfg->getLumaLevelToDeltaQPMapping().isEnabled()))
        {
          m_bilateralFilter->bilateralFilterRDOdiamond5x5(compID, tmpRecLuma, tmpRecLuma, tmpRecLuma, tu.cu->qp,
                                                          recIPredBuf, cs.slice->clpRng(compID), tu, true, true,
                                                          &m_pcReshape->getInvLUT());
        }
        else
        {
          std::vector<Pel> invLUT;
          m_bilateralFilter->bilateralFilterRDOdiamond5x5(compID, tmpRecLuma, tmpRecLuma, tmpRecLuma, tu.cu->qp,
                                                          recIPredBuf, cs.slice->clpRng(compID), tu, true, false,
                                                          &invLUT);
        }
      }

      dist += m_pcRdCost->getDistPart(piOrg, tmpRecLuma, sps.getBitDepth(toChannelType(compID)), compID, DFuncWtd::SSE_WTD, orgLuma);
    }
    else
    {
#if JVET_X0071_CHROMA_BILATERAL_FILTER
      bool applyChromaBIF = pps.getUseChromaBIF() && m_bilateralFilter->getApplyBIF(tu, compID);
      if (applyChromaBIF)
      {
        CompArea compArea    = tu.blocks[compID];
        PelBuf   recIPredBuf = cs.slice->getPic()->getRecoBuf(compArea);
        m_bilateralFilter->bilateralFilterRDOdiamond5x5(compID, tmpRecChroma, tmpRecChroma, tmpRecChroma, tu.cu->qp,
                                                        recIPredBuf, cs.slice->clpRng(compID), tu, true);
      }
      dist += m_pcRdCost->getDistPart(piOrg, tmpRecChroma, bitDepth, compID, DFuncWtd::SSE_WTD, orgLuma);
#else
      dist += m_pcRdCost->getDistPart(piOrg, piReco, bitDepth, compID, DFuncWtd::SSE_WTD, orgLuma);
#endif
      if (jointCbCr)
      {
#if JVET_X0071_CHROMA_BILATERAL_FILTER
        if (compID == COMPONENT_Cr)
        {
          dist += m_pcRdCost->getDistPart(crOrg, tmpRecChroma, bitDepth, COMPONENT_Cr, DFuncWtd::SSE_WTD, orgLuma);
        }
        else
        {
          dist += m_pcRdCost->getDistPart(crOrg, crReco, bitDepth, COMPONENT_Cr, DFuncWtd::SSE_WTD, orgLuma);
        }
#else
        dist += m_pcRdCost->getDistPart(crOrg, crReco, bitDepth, COMPONENT_Cr, DFuncWtd::SSE_WTD, orgLuma);
#endif
      }
    }
  }
  else
#endif
  {
    if (isLuma(compID))
    {
      bool applyBIF = pps.getUseBIF() && m_bilateralFilter->getApplyBIF(tu, compID);
      if (applyBIF)
      {
        CompArea         compArea    = tu.blocks[compID];
        PelBuf           recIPredBuf = cs.slice->getPic()->getRecoBuf(compArea);
        std::vector<Pel> invLUT;
        m_bilateralFilter->bilateralFilterRDOdiamond5x5(compID, tmpRecLuma, tmpRecLuma, tmpRecLuma, tu.cu->qp,
                                                        recIPredBuf, cs.slice->clpRng(compID), tu, true, false,
                                                        &invLUT);
      }

      dist += m_pcRdCost->getDistPart(piOrg, tmpRecLuma, bitDepth, compID, DFunc::SSE);
    }
    else
    {
#if JVET_X0071_CHROMA_BILATERAL_FILTER
      bool applyChromaBIF = pps.getUseChromaBIF() && m_bilateralFilter->getApplyBIF(tu, compID);
      if (applyChromaBIF)
      {
        CompArea compArea    = tu.blocks[compID];
        PelBuf   recIPredBuf = cs.slice->getPic()->getRecoBuf(compArea);
        m_bilateralFilter->bilateralFilterRDOdiamond5x5(compID, tmpRecChroma, tmpRecChroma, tmpRecChroma, tu.cu->qp,
                                                        recIPredBuf, cs.slice->clpRng(compID), tu, true);
      }
      dist += m_pcRdCost->getDistPart(piOrg, tmpRecChroma, bitDepth, compID, DFunc::SSE);
#else
      dist += m_pcRdCost->getDistPart(piOrg, piReco, bitDepth, compID, DFunc::SSE);
#endif
      if (jointCbCr)
      {
#if JVET_X0071_CHROMA_BILATERAL_FILTER
        if (compID == COMPONENT_Cr)
        {
          dist += m_pcRdCost->getDistPart(crOrg, tmpRecChroma, bitDepth, COMPONENT_Cr, DFunc::SSE);
        }
        else
        {
          dist += m_pcRdCost->getDistPart(crOrg, crReco, bitDepth, COMPONENT_Cr, DFunc::SSE);
        }
#else
        dist += m_pcRdCost->getDistPart(crOrg, crReco, bitDepth, COMPONENT_Cr, DFunc::SSE);
#endif
      }
    }
  }
#else
  //===== update distortion =====
#if WCG_EXT
  if (m_pcEncCfg->getLumaLevelToDeltaQPMapping().isEnabled()
      || (m_pcEncCfg->getLmcs() && slice.getLmcsEnabledFlag()
          && (m_pcReshape->getCTUFlag() || (isChroma(compID) && m_pcEncCfg->getReshapeIntraCMD()))))
  {
    const CPelBuf orgLuma = cs.getOrgBuf(cs.area.blocks[COMPONENT_Y]);
    if (compID == COMPONENT_Y && !(m_pcEncCfg->getLumaLevelToDeltaQPMapping().isEnabled()))
    {
      CompArea tmpArea1(COMPONENT_Y, area.chromaFormat, Position(0, 0), area.size());
      PelBuf   tmpRecLuma = m_tmpStorageCtu.getBuf(tmpArea1);
      tmpRecLuma.copyFrom(piReco);
      tmpRecLuma.rspSignal(m_pcReshape->getInvLUT());
      dist += m_pcRdCost->getDistPart(piOrg, tmpRecLuma, sps.getBitDepth(toChannelType(compID)), compID, DFuncWtd::SSE_WTD, orgLuma);
    }
    else
    {
      dist += m_pcRdCost->getDistPart(piOrg, piReco, bitDepth, compID, DFuncWtd::SSE_WTD, orgLuma);
      if (jointCbCr)
      {
        dist += m_pcRdCost->getDistPart(crOrg, crReco, bitDepth, COMPONENT_Cr, DFuncWtd::SSE_WTD, orgLuma);
      }
    }
  }
  else
#endif
  {
    dist += m_pcRdCost->getDistPart(piOrg, piReco, bitDepth, compID, DFunc::SSE);
    if (jointCbCr)
    {
      dist += m_pcRdCost->getDistPart(crOrg, crReco, bitDepth, COMPONENT_Cr, DFunc::SSE);
    }
  }
#endif
}

void IntraSearch::xIntraCodingACTTUBlock(TransformUnit &tu, const ComponentID &compID, Distortion &dist,
                                         TrModeList *trModes, const bool loadTr)
{
  if (!tu.blocks[compID].valid())
  {
    THROW("tu does not exist");
  }

  CodingStructure     &cs = *tu.cs;
  const SPS           &sps = *cs.sps;
  const Slice         &slice = *cs.slice;
  const CompArea      &area = tu.blocks[compID];
  const CompArea &crArea = tu.blocks[COMPONENT_Cr];

  PelBuf piOrgResi = cs.getOrgResiBuf(area);
  PelBuf piResi    = cs.getResiBuf(area);
  PelBuf crOrgResi = cs.getOrgResiBuf(crArea);
  PelBuf crResi    = cs.getResiBuf(crArea);
  TCoeff absSum    = 0;

  CHECK(tu.jointCbCr && compID == COMPONENT_Cr, "wrong combination of compID and jointCbCr");
  bool jointCbCr = tu.jointCbCr && compID == COMPONENT_Cb;

  m_pcRdCost->setChromaFormat(cs.sps->getChromaFormatIdc());
  if (m_pcEncCfg->getCostMode() != COST_LOSSLESS_CODING || !slice.isLossless())
  m_pcTrQuant->lambdaAdjustColorTrans(true);

  if (jointCbCr)
  {
    ComponentID compIdCode = (tu.jointCbCr >> 1 ? COMPONENT_Cb : COMPONENT_Cr);
    m_pcTrQuant->selectLambda(compIdCode);
  }
  else
  {
    m_pcTrQuant->selectLambda(compID);
  }

  bool flag = slice.getLmcsEnabledFlag() && (slice.isIntra() || (!slice.isIntra() && m_pcReshape->getCTUFlag())) && (tu.blocks[compID].width*tu.blocks[compID].height > 4);
  if (flag && isChroma(compID) && slice.getPicHeader()->getLmcsChromaResidualScaleFlag())
  {
    int    cResScaleInv = tu.getChromaAdj();
    double cResScale = (double)(1 << CSCALE_FP_PREC) / (double)cResScaleInv;
    m_pcTrQuant->setLambda(m_pcTrQuant->getLambda() / (cResScale*cResScale));
  }

  if (jointCbCr)
  {
    // Lambda is loosened for the joint mode with respect to single modes as the same residual is used for both chroma blocks
    const int    absIct = abs(TU::getICTMode(tu));
    const double lfact = (absIct == 1 || absIct == 3 ? 0.8 : 0.5);
    m_pcTrQuant->setLambda(lfact * m_pcTrQuant->getLambda());
  }
  if (sps.getJointCbCrEnabledFlag() && isChroma(compID) && (slice.getSliceQp() > 18))
  {
    m_pcTrQuant->setLambda(1.3 * m_pcTrQuant->getLambda());
  }

  if (isLuma(compID))
  {
    QpParam cQP(tu, compID);

    if (trModes)
    {
      m_pcTrQuant->transformNxN(tu, compID, cQP, *trModes, m_pcEncCfg->getMtsIntraMaxCand());
      tu.mtsIdx[compID] = trModes->at(0).first;
    }
    if (!(m_pcEncCfg->getCostMode() == COST_LOSSLESS_CODING && slice.isLossless()
          && tu.mtsIdx[compID] == MtsType::DCT2_DCT2)
        || tu.cu->bdpcmMode != BdpcmMode::NONE)
    {
      m_pcTrQuant->transformNxN(tu, compID, cQP, absSum, m_CABACEstimator->getCtx(), loadTr);
    }
    if ((m_pcEncCfg->getCostMode() == COST_LOSSLESS_CODING && slice.isLossless()
         && tu.mtsIdx[compID] == MtsType::DCT2_DCT2)
        && tu.cu->bdpcmMode == BdpcmMode::NONE)
    {
      absSum = 0;
      tu.getCoeffs(compID).fill(0);
      TU::setCbfAtDepth(tu, compID, tu.depth, 0);
    }

    if (absSum > 0)
    {
      m_pcTrQuant->invTransformNxN(tu, compID, piResi, cQP);
    }
    else
    {
      piResi.fill(0);
    }
  }
  else
  {
    int         codedCbfMask = 0;
    ComponentID codeCompId = (tu.jointCbCr ? (tu.jointCbCr >> 1 ? COMPONENT_Cb : COMPONENT_Cr) : compID);
    QpParam qpCbCr(tu, codeCompId);

    if (tu.jointCbCr)
    {
      ComponentID otherCompId = (codeCompId == COMPONENT_Cr ? COMPONENT_Cb : COMPONENT_Cr);
      tu.getCoeffs(otherCompId).fill(0);
      TU::setCbfAtDepth(tu, otherCompId, tu.depth, false);
    }

    PelBuf& codeResi = (codeCompId == COMPONENT_Cr ? crResi : piResi);
    absSum           = 0;
    if (trModes)
    {
      m_pcTrQuant->transformNxN(tu, codeCompId, qpCbCr, *trModes, m_pcEncCfg->getMtsIntraMaxCand());
      tu.mtsIdx[codeCompId] = trModes->at(0).first;
      if (tu.jointCbCr)
      {
        tu.mtsIdx[(codeCompId == COMPONENT_Cr) ? COMPONENT_Cb : COMPONENT_Cr] = MtsType::DCT2_DCT2;
      }
    }
    if (!(m_pcEncCfg->getCostMode() == COST_LOSSLESS_CODING && slice.isLossless()
          && tu.mtsIdx[codeCompId] == MtsType::DCT2_DCT2)
        || tu.cu->bdpcmModeChroma != BdpcmMode::NONE)
    {
      m_pcTrQuant->transformNxN(tu, codeCompId, qpCbCr, absSum, m_CABACEstimator->getCtx(), loadTr);
    }
    if (absSum > 0)
    {
      m_pcTrQuant->invTransformNxN(tu, codeCompId, codeResi, qpCbCr);
      codedCbfMask += codeCompId == COMPONENT_Cb ? CBF_MASK_CB : CBF_MASK_CR;
    }
    else
    {
      codeResi.fill(0);
    }

    if (tu.jointCbCr)
    {
      if (tu.jointCbCr == 3 && codedCbfMask == CBF_MASK_CB)
      {
        codedCbfMask = CBF_MASK_CBCR;
        TU::setCbfAtDepth(tu, COMPONENT_Cr, tu.depth, true);
      }
      if (tu.jointCbCr != codedCbfMask)
      {
        dist = std::numeric_limits<Distortion>::max();
        if (m_pcEncCfg->getCostMode() != COST_LOSSLESS_CODING || !slice.isLossless())
        m_pcTrQuant->lambdaAdjustColorTrans(false);
        return;
      }
      m_pcTrQuant->invTransformICT(tu, piResi, crResi);
      absSum = codedCbfMask;
    }
  }

  if (m_pcEncCfg->getCostMode() != COST_LOSSLESS_CODING || !slice.isLossless())
  {
    m_pcTrQuant->lambdaAdjustColorTrans(false);
  }

  dist += m_pcRdCost->getDistPart(piOrgResi, piResi, sps.getBitDepth(toChannelType(compID)), compID, DFunc::SSE);
  if (jointCbCr)
  {
    dist += m_pcRdCost->getDistPart(crOrgResi, crResi, sps.getBitDepth(toChannelType(COMPONENT_Cr)), COMPONENT_Cr,
                                    DFunc::SSE);
  }
}

bool IntraSearch::xRecurIntraCodingLumaQT( CodingStructure &cs, Partitioner &partitioner, const ModeInfo& modeInfo, bool mtsCheckRangeFlag, int mtsFirstCheckId, int mtsLastCheckId, bool moreProbMtsIdxFirst 
#if JVET_AG0136_INTRA_TMP_LIC
                                          , InterPrediction* pcInterPred
#endif
)
{
  const UnitArea &currArea = partitioner.currArea();
  const CodingUnit     &cu = *cs.getCU( currArea.lumaPos(), partitioner.chType );
  uint32_t currDepth       = partitioner.currTrDepth;
  const SPS &sps           = *cs.sps;

  bool checkFull  = !partitioner.canSplit(TU_MAX_TR_SPLIT, cs
#if JVET_AI0087_BTCUS_RESTRICTION
    , false, false
#endif 
  );
  bool checkSplit = partitioner.canSplit(TU_MAX_TR_SPLIT, cs
#if JVET_AI0087_BTCUS_RESTRICTION
    , false, false
#endif 
  );

  const Slice &slice = *cs.slice;
  uint32_t numSig = 0;

  double     singleCost                         = MAX_DOUBLE;
  Distortion singleDistLuma                     = 0;
  uint64_t   singleFracBits                     = 0;

  std::array<int, MAX_NUM_COMPONENT> bestModeIds;
  bestModeIds.fill(0);

  const TempCtx ctxStart(m_ctxPool, m_CABACEstimator->getCtx());
  TempCtx       ctxBest(m_ctxPool);

  CodingStructure *csSplit = nullptr;
  CodingStructure *csFull  = nullptr;

  CUCtx cuCtx;
  cuCtx.isDQPCoded = true;
  cuCtx.isChromaQpAdjCoded = true;

  if (checkSplit)
  {
    csSplit = &cs;
  }
  else if (checkFull)
  {
    csFull = &cs;
  }

  bool validReturnFull = false;
#if JVET_AH0103_LOW_DELAY_LFNST_NSPT
  bool spsIntraLfnstEnabled = ((slice.getSliceType() == I_SLICE && sps.getUseIntraLfnstISlice()) ||
                               (slice.getSliceType() != I_SLICE && sps.getUseIntraLfnstPBSlice()));
#else
  bool spsIntraLfnstEnabled = sps.getUseLfnst();
#endif
  if (checkFull)
  {
    csFull->cost = 0.0;

    TransformUnit &tu = csFull->addTU( CS::getArea( *csFull, currArea, partitioner.chType ), partitioner.chType );
    tu.depth = currDepth;

    const bool tsAllowed  = TU::isTSAllowed( tu, COMPONENT_Y );
    const bool mtsAllowed = CU::isMtsAllowed( cu, COMPONENT_Y );
#if JVET_AK0217_INTRA_MTSS
    const bool testMdir   = CU::isMdirAllowed(cu) && cu.lfnstIdx <= (cu.lwidth() * cu.lheight() < 256 ? MTSS_CAND_NUM[0] : MTSS_CAND_NUM[1]);
#endif
    const bool checkTransformSkip = tsAllowed && !cu.mtsFlag && !cu.lfnstIdx;

    TrModeList trModes;
    uint8_t    nNumTransformCands;
    int        firstCheckId, lastCheckId;

    if( spsIntraLfnstEnabled )
    {
      nNumTransformCands = cu.mtsFlag ? 4 : 1; // MTS does not use trModes here
#if JVET_AK0217_INTRA_MTSS
      if (testMdir)
      {
        nNumTransformCands = 2;
      }
#endif

      // We add the MTS candidates to the loop
      firstCheckId = (mtsCheckRangeFlag && cu.mtsFlag) ? mtsFirstCheckId : 0;
      lastCheckId  = (mtsCheckRangeFlag && cu.mtsFlag) ? mtsLastCheckId  : nNumTransformCands - 1;

      if(checkTransformSkip)
      {
        trModes.push_back(TrMode(MtsType::DCT2_DCT2, true));   // DCT2
        trModes.push_back(TrMode(MtsType::SKIP, true));        // TS
        lastCheckId++; // TransformSkip will still be the last one to be checked (when modeId == lastCheckId) as long as checkTransformSkip is true. Not in nNumTransformCands.
      }
    }
    else
    {
      if (m_pcEncCfg->getCostMode() == COST_LOSSLESS_CODING && slice.isLossless())
      {
        nNumTransformCands = 1;
        CHECK(!tsAllowed && cu.bdpcmMode == BdpcmMode::NONE, "transform skip should be enabled for LS");
        if (cu.bdpcmMode != BdpcmMode::NONE)
        {
          trModes.push_back(TrMode(MtsType::DCT2_DCT2, true));
        }
        else
        {
          trModes.push_back(TrMode(MtsType::SKIP, true));
        }
      }
      else
      {
#if JVET_Y0142_ADAPT_INTRA_MTS
        nNumTransformCands = 1 + (tsAllowed ? 1 : 0) + (mtsAllowed ? 6 : 0); // DCT + TS + 6 MTS = 8 tests
#else
        nNumTransformCands = 1 + (tsAllowed ? 1 : 0) + (mtsAllowed ? 4 : 0); // DCT + TS + 4 MTS = 6 tests
#endif
        trModes.push_back(TrMode(MtsType::DCT2_DCT2, true));   // DCT2
        if (tsAllowed)
        {
          trModes.push_back(TrMode(MtsType::SKIP, true));
        }
        if (mtsAllowed)
        {
#if JVET_AG0061_INTER_LFNST_NSPT
          for (MtsType mtsIdx = MtsType::DST7_DST7; mtsIdx < MtsType::MTS_NUM; mtsIdx++)
#else
          for (MtsType mtsIdx = MtsType::DST7_DST7; mtsIdx < MtsType::NUM; mtsIdx++)
#endif
          {
            trModes.push_back(TrMode(mtsIdx, true));
          }
        }
      }

      firstCheckId = 0;
      lastCheckId  = trModes[nNumTransformCands - 1].first - MtsType::DCT2_DCT2;
    }
    bool isNotOnlyOneMode = spsIntraLfnstEnabled ? lastCheckId != firstCheckId : nNumTransformCands != 1;

    CHECK( !tu.Y().valid(), "Invalid TU" );

    CodingStructure &saveCS = *m_pSaveCS[0];

    TransformUnit *tmpTU = nullptr;

    Distortion singleDistTmpLuma = 0;
    uint64_t   singleTmpFracBits = 0;
    double     singleCostTmp     = 0;

    if( isNotOnlyOneMode )
    {
      saveCS.pcv     = cs.pcv;
      saveCS.picture = cs.picture;
      saveCS.sps     = cs.sps;
      saveCS.area.repositionTo(cs.area);
      saveCS.clearTUs();
      tmpTU = &saveCS.addTU(currArea, partitioner.chType);
    }

    bool cbfBestMode      = false;
    bool cbfBestModeValid = false;
    bool cbfDCT2          = true;
#if JVET_W0103_INTRA_MTS
    if (spsIntraLfnstEnabled && cu.mtsFlag)
    {
      xSelectAMTForFullRD(tu, modeInfo
#if JVET_AG0136_INTRA_TMP_LIC
        , pcInterPred
#endif      
      );
    }
#endif
    for( int modeId = firstCheckId; modeId <= ( spsIntraLfnstEnabled ? lastCheckId : ( nNumTransformCands - 1 ) ); modeId++ )
    {
      int transformIndex = modeId;
#if JVET_W0103_INTRA_MTS
      if (spsIntraLfnstEnabled && cu.mtsFlag)
      {
        if (modeId >= m_numCandAMTForFullRD)
        {
          continue;
        }
        transformIndex = m_testAMTForFullRD[modeId];
      }
#if JVET_Y0142_ADAPT_INTRA_MTS
      m_validMtsReturn = true;
#endif
#endif
      if( spsIntraLfnstEnabled )
      {
        if( ( transformIndex < lastCheckId ) || ( ( transformIndex == lastCheckId ) && !checkTransformSkip ) ) //we avoid this if the mode is transformSkip
        {
          // Skip checking other transform candidates if zero CBF is encountered and it is the best transform so far
          if( m_pcEncCfg->getUseFastLfnst() && transformIndex && !cbfBestMode && cbfBestModeValid )
          {
            continue;
          }
        }
      }
      else
      {
        if (!(m_pcEncCfg->getCostMode() == COST_LOSSLESS_CODING && slice.isLossless()))
        {
          if (!cbfDCT2
              || (m_pcEncCfg->getUseTransformSkipFast()
                  && MtsType::DCT2_DCT2 + bestModeIds[COMPONENT_Y] == MtsType::SKIP))
          {
            break;
          }
          if (!trModes[modeId].second)
          {
            continue;
          }
        }
        tu.mtsIdx[COMPONENT_Y] = trModes[modeId].first;
      }


      if ((modeId != firstCheckId) && isNotOnlyOneMode)
      {
        m_CABACEstimator->getCtx() = ctxStart;
      }

      int default0Save1Load2 = 0;
      singleDistTmpLuma = 0;

      if( modeId == firstCheckId && ( spsIntraLfnstEnabled ? ( modeId != lastCheckId ) : ( nNumTransformCands > 1 ) ) )
      {
        default0Save1Load2 = 1;
      }
      else if (modeId != firstCheckId)
      {
        if( spsIntraLfnstEnabled && !cbfBestModeValid )
        {
          default0Save1Load2 = 1;
        }
        else
        {
          default0Save1Load2 = 2;
        }
      }
      if( spsIntraLfnstEnabled )
      {
        if( cu.mtsFlag )
        {
          if( moreProbMtsIdxFirst )
          {
            const ChannelType     chType      = toChannelType( COMPONENT_Y );
            const CompArea&       area        = tu.blocks[ COMPONENT_Y ];
            const PredictionUnit& pu          = *cs.getPU( area.pos(), chType );
            uint32_t              intraMode   = pu.intraDir[chType];

            if( transformIndex == 1 )
            {
              tu.mtsIdx[COMPONENT_Y] = (intraMode < DIA_IDX) ? MtsType::DST7_DCT8 : MtsType::DCT8_DST7;
            }
            else if( transformIndex == 2 )
            {
              tu.mtsIdx[COMPONENT_Y] = (intraMode < DIA_IDX) ? MtsType::DCT8_DST7 : MtsType::DST7_DCT8;
            }
            else
            {
              tu.mtsIdx[COMPONENT_Y] = MtsType::DST7_DST7 + transformIndex;
            }
          }
          else
          {
            tu.mtsIdx[COMPONENT_Y] = MtsType::DST7_DST7 + transformIndex;
          }
        }
#if JVET_AK0217_INTRA_MTSS
        else if (testMdir)
        {
          tu.mdirIdx[COMPONENT_Y] = transformIndex;
          tu.mtsIdx[COMPONENT_Y] = MtsType::DCT2_DCT2;
        }
#endif
        else
        {
          tu.mtsIdx[COMPONENT_Y] = MtsType::DCT2_DCT2 + transformIndex;
        }

        if( checkTransformSkip )
        {
          xIntraCodingTUBlock( tu, COMPONENT_Y, singleDistTmpLuma, &modeInfo, default0Save1Load2, &numSig, modeId == 0 ? &trModes : nullptr, true
#if JVET_AG0136_INTRA_TMP_LIC
            , pcInterPred
#endif
          );
          if( modeId == 0 )
          {
            for( int i = 0; i < 2; i++ )
            {
              if( trModes[ i ].second )
              {
                lastCheckId = trModes[i].first - MtsType::DCT2_DCT2;
              }
            }
          }
        }
#if JVET_W0103_INTRA_MTS
        else if (cu.mtsFlag)
        {
          xIntraCodingTUBlock(tu, COMPONENT_Y, singleDistTmpLuma, &modeInfo, 2, &numSig, nullptr, true
#if JVET_AG0136_INTRA_TMP_LIC
            , pcInterPred
#endif
          );
        }
#endif
        else
        {
          xIntraCodingTUBlock( tu, COMPONENT_Y, singleDistTmpLuma, &modeInfo, default0Save1Load2, &numSig 
#if JVET_AG0136_INTRA_TMP_LIC
            , nullptr, false, pcInterPred
#endif
          );
        }
      }
      else
      {
        if( nNumTransformCands > 1 )
        {
          xIntraCodingTUBlock( tu, COMPONENT_Y, singleDistTmpLuma, &modeInfo, default0Save1Load2, &numSig, modeId == 0 ? &trModes : nullptr, true
#if JVET_AG0136_INTRA_TMP_LIC
            , pcInterPred
#endif
          );
          if( modeId == 0 )
          {
            for( int i = 0; i < nNumTransformCands; i++ )
            {
              if( trModes[ i ].second )
              {
                lastCheckId = trModes[i].first - MtsType::DCT2_DCT2;
              }
            }
          }
        }
        else
        {
          xIntraCodingTUBlock( tu, COMPONENT_Y, singleDistTmpLuma, &modeInfo, default0Save1Load2, &numSig 
#if JVET_AG0136_INTRA_TMP_LIC
            , nullptr, false, pcInterPred
#endif
          );
        }
      }
#if JVET_Y0142_ADAPT_INTRA_MTS
      cuCtx.mtsCoeffAbsSum = 0;
#endif
      cuCtx.mtsLastScanPos = false;
#if INTRA_TRANS_ENC_OPT
      cuCtx.lfnstLastScanPos = false;
#endif
      cuCtx.violatesMtsCoeffConstraint = false;
      //----- determine rate and r-d cost -----
      if ((spsIntraLfnstEnabled ? (modeId == lastCheckId && modeId != 0 && checkTransformSkip)
                                : (trModes[modeId].first != MtsType::DCT2_DCT2))
          && !TU::getCbfAtDepth(tu, COMPONENT_Y, currDepth))
      {
        //In order not to code TS flag when cbf is zero, the case for TS with cbf being zero is forbidden.
        if (m_pcEncCfg->getCostMode() != COST_LOSSLESS_CODING || !slice.isLossless())
        {
          singleCostTmp = MAX_DOUBLE;
        }
        else
        {
          singleTmpFracBits = xGetIntraFracBitsQT(*csFull, partitioner, true, false, -1, &cuCtx);
          singleCostTmp = m_pcRdCost->calcRdCost(singleTmpFracBits, singleDistTmpLuma);
        }
      }
      else
      {
#if JVET_Y0142_ADAPT_INTRA_MTS
        if (tu.mtsIdx[COMPONENT_Y] > MtsType::SKIP && !m_validMtsReturn)
        {
          singleTmpFracBits = 0;
        }
        else
        {
          singleTmpFracBits = xGetIntraFracBitsQT(*csFull, partitioner, true, false, -1, &cuCtx);
        }
#else
        singleTmpFracBits = xGetIntraFracBitsQT(*csFull, partitioner, true, false, -1, &cuCtx);
#endif
        if (tu.mtsIdx[COMPONENT_Y] > MtsType::SKIP)
        {
#if JVET_Y0142_ADAPT_INTRA_MTS
          if (!m_validMtsReturn)
#else
          if (!cuCtx.mtsLastScanPos)
#endif
          {
            singleCostTmp = MAX_DOUBLE;
          }
          else
          {
            singleCostTmp = m_pcRdCost->calcRdCost(singleTmpFracBits, singleDistTmpLuma);
          }
        }
#if INTRA_TRANS_ENC_OPT
        else if (CS::isDualITree(cs) && cu.lfnstIdx)
        {
          if (!cuCtx.lfnstLastScanPos)
          {
            singleCostTmp = MAX_DOUBLE;
          }
          else
          {
            singleCostTmp = m_pcRdCost->calcRdCost(singleTmpFracBits, singleDistTmpLuma);
          }
        }
#endif
        else
        {
          singleCostTmp = m_pcRdCost->calcRdCost(singleTmpFracBits, singleDistTmpLuma);
        }
      }
#if JVET_W0103_INTRA_MTS
      if (spsIntraLfnstEnabled && cu.mtsFlag)
      {
        if (singleCostTmp != MAX_DOUBLE)
        {
          const CompArea&       area = tu.blocks[COMPONENT_Y];
          double skipThreshold = 1.0 + 1.0 / sqrt((double)(area.width*area.height));
          skipThreshold = std::max(skipThreshold, !m_pcEncCfg->getUseFastLfnst() ? 1.06 : 1.03);
#if JVET_Y0142_ADAPT_INTRA_MTS
          skipThreshold = (m_coeffAbsSumDCT2 >= MTS_TH_COEFF[1]) ? std::max(skipThreshold, 1.06) : skipThreshold;
#endif
          if (singleCostTmp > skipThreshold * m_globalBestCostStore)
          {
            m_numCandAMTForFullRD = modeId + 1;
          }
        }
      }
#if JVET_Y0142_ADAPT_INTRA_MTS
      if (tu.mtsIdx[0] == MtsType::DCT2_DCT2 && !cu.lfnstIdx)
      {
        m_coeffAbsSumDCT2 = cuCtx.mtsCoeffAbsSum;
      }
#endif
#endif
      if (singleCostTmp < singleCost)
      {
        singleCost     = singleCostTmp;
        singleDistLuma = singleDistTmpLuma;
        singleFracBits = singleTmpFracBits;

        if( spsIntraLfnstEnabled )
        {
          bestModeIds[COMPONENT_Y] = modeId;
          cbfBestMode = TU::getCbfAtDepth( tu, COMPONENT_Y, currDepth );
          cbfBestModeValid = true;
          validReturnFull = true;
        }
        else
        {
          bestModeIds[COMPONENT_Y] = trModes[modeId].first - MtsType::DCT2_DCT2;
          if (trModes[modeId].first == MtsType::DCT2_DCT2)
          {
            cbfDCT2 = TU::getCbfAtDepth( tu, COMPONENT_Y, currDepth );
          }
        }

        if (bestModeIds[COMPONENT_Y] != lastCheckId)
        {
          saveCS.getPredBuf( tu.Y() ).copyFrom( csFull->getPredBuf( tu.Y() ) );
          saveCS.getRecoBuf( tu.Y() ).copyFrom( csFull->getRecoBuf( tu.Y() ) );
#if KEEP_PRED_AND_RESI_SIGNALS || JVET_AD0222_ALF_RESI_CLASS || JVET_AJ0188_CODING_INFO_CLASSIFICATION || JVET_AF0197_CCALF_LUMA_RESI_INPUT || JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
          saveCS.getResiBuf   ( tu.Y() ).copyFrom( csFull->getResiBuf   ( tu.Y() ) );
#endif
#if KEEP_PRED_AND_RESI_SIGNALS
          saveCS.getOrgResiBuf( tu.Y() ).copyFrom( csFull->getOrgResiBuf( tu.Y() ) );
#endif

          tmpTU->copyComponentFrom( tu, COMPONENT_Y );

          ctxBest = m_CABACEstimator->getCtx();
        }
      }
    }

    if( spsIntraLfnstEnabled && !validReturnFull )
    {
      csFull->cost = MAX_DOUBLE;

      if (checkSplit)
      {
        ctxBest = m_CABACEstimator->getCtx();
      }
    }
    else
    {
      if (bestModeIds[COMPONENT_Y] != lastCheckId)
      {
        csFull->getPredBuf( tu.Y() ).copyFrom( saveCS.getPredBuf( tu.Y() ) );
        csFull->getRecoBuf( tu.Y() ).copyFrom( saveCS.getRecoBuf( tu.Y() ) );
#if KEEP_PRED_AND_RESI_SIGNALS || JVET_AD0222_ALF_RESI_CLASS || JVET_AJ0188_CODING_INFO_CLASSIFICATION || JVET_AF0197_CCALF_LUMA_RESI_INPUT || JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
        csFull->getResiBuf   ( tu.Y() ).copyFrom( saveCS.getResiBuf   ( tu.Y() ) );
#endif
#if KEEP_PRED_AND_RESI_SIGNALS
        csFull->getOrgResiBuf( tu.Y() ).copyFrom( saveCS.getOrgResiBuf( tu.Y() ) );
#endif
        tu.copyComponentFrom( *tmpTU, COMPONENT_Y );

        if (!checkSplit)
        {
          m_CABACEstimator->getCtx() = ctxBest;
        }
      }
      else if (checkSplit)
      {
        ctxBest = m_CABACEstimator->getCtx();
      }

      csFull->cost += singleCost;
      csFull->dist += singleDistLuma;
      csFull->fracBits += singleFracBits;
    }
  }

  bool validReturnSplit = false;
  if (checkSplit)
  {
    //----- store full entropy coding status, load original entropy coding status -----
    if (checkFull)
    {
      m_CABACEstimator->getCtx() = ctxStart;
    }
    //----- code splitted block -----
    csSplit->cost = 0;

    bool splitCbfLuma    = false;
    bool splitIsSelected = true;
    if( partitioner.canSplit( TU_MAX_TR_SPLIT, cs 
#if JVET_AI0087_BTCUS_RESTRICTION
      , false, false
#endif 
    ) )
    {
      partitioner.splitCurrArea( TU_MAX_TR_SPLIT, cs );
    }

    do
    {
      bool tmpValidReturnSplit = xRecurIntraCodingLumaQT( *csSplit, partitioner, modeInfo, false, mtsCheckRangeFlag, mtsFirstCheckId, mtsLastCheckId );
#if SIGN_PREDICTION
      if (sps.getNumPredSigns() > 0)
      {
        cs.picture->getRecoBuf(  partitioner.currArea()  ).copyFrom( cs.getRecoBuf( partitioner.currArea() ) );
      }
#endif
      if( spsIntraLfnstEnabled && !tmpValidReturnSplit )
      {
        splitIsSelected = false;
        break;
      }

      csSplit->setDecomp(partitioner.currArea().Y());

      splitCbfLuma |= TU::getCbfAtDepth(*csSplit->getTU(partitioner.currArea().lumaPos(), partitioner.chType, -1),
                                        COMPONENT_Y, partitioner.currTrDepth);

    } while( partitioner.nextPart( *csSplit ) );

    partitioner.exitCurrSplit();

    if( splitIsSelected )
    {
      for( auto &ptu : csSplit->tus )
      {
        if( currArea.Y().contains( ptu->Y() ) )
        {
          TU::setCbfAtDepth(*ptu, COMPONENT_Y, currDepth, splitCbfLuma ? 1 : 0);
        }
      }

      //----- restore context states -----
      m_CABACEstimator->getCtx() = ctxStart;

      cuCtx.violatesLfnstConstrained.fill(false);
      cuCtx.lfnstLastScanPos = false;
      cuCtx.violatesMtsCoeffConstraint = false;
      cuCtx.mtsLastScanPos = false;
#if JVET_Y0142_ADAPT_INTRA_MTS
      cuCtx.mtsCoeffAbsSum = 0;
#endif
      //----- determine rate and r-d cost -----
      csSplit->fracBits = xGetIntraFracBitsQT( *csSplit, partitioner, true, false, -1, &cuCtx );

      //--- update cost ---
      csSplit->cost     = m_pcRdCost->calcRdCost(csSplit->fracBits, csSplit->dist);

      validReturnSplit = true;
    }
  }

  bool retVal = false;
  if( csFull || csSplit )
  {
    if( !spsIntraLfnstEnabled || validReturnFull || validReturnSplit )
    {
      // otherwise this would've happened in useSubStructure
      cs.picture->getRecoBuf(currArea.Y()).copyFrom(cs.getRecoBuf(currArea.Y()));
      cs.picture->getPredBuf(currArea.Y()).copyFrom(cs.getPredBuf(currArea.Y()));
      cs.cost = m_pcRdCost->calcRdCost(cs.fracBits, cs.dist);
      retVal = true;
    }
  }
  return retVal;
}

bool IntraSearch::xRecurIntraCodingACTQT(CodingStructure &cs, Partitioner &partitioner, bool mtsCheckRangeFlag, int mtsFirstCheckId, int mtsLastCheckId, bool moreProbMtsIdxFirst)
{
  const UnitArea &currArea = partitioner.currArea();
  uint32_t       currDepth = partitioner.currTrDepth;
  const Slice    &slice = *cs.slice;
  const SPS      &sps = *cs.sps;

  bool checkFull  = !partitioner.canSplit(TU_MAX_TR_SPLIT, cs
#if JVET_AI0087_BTCUS_RESTRICTION
    , false, false
#endif 
  );
  bool checkSplit = !checkFull;

  TempCtx ctxStart(m_ctxPool, m_CABACEstimator->getCtx());
  TempCtx ctxBest(m_ctxPool);

  CodingStructure *csSplit = nullptr;
  CodingStructure *csFull = nullptr;
  if (checkSplit)
  {
    csSplit = &cs;
  }
  else if (checkFull)
  {
    csFull = &cs;
  }

  bool validReturnFull = false;
#if JVET_AH0103_LOW_DELAY_LFNST_NSPT
  bool spsIntraLfnstEnabled = ((slice.getSliceType() == I_SLICE && sps.getUseIntraLfnstISlice()) ||
                               (slice.getSliceType() != I_SLICE && sps.getUseIntraLfnstPBSlice()));
#else
  bool spsIntraLfnstEnabled = sps.getUseLfnst();
#endif

  if (checkFull)
  {
    TransformUnit        &tu = csFull->addTU(CS::getArea(*csFull, currArea, partitioner.chType), partitioner.chType);
    tu.depth = currDepth;
    const CodingUnit     &cu = *csFull->getCU(tu.Y().pos(), ChannelType::LUMA);
    const PredictionUnit &pu = *csFull->getPU(tu.Y().pos(), ChannelType::LUMA);
    CHECK(!tu.Y().valid() || !tu.Cb().valid() || !tu.Cr().valid(), "Invalid TU");
    CHECK(tu.cu != &cu, "wrong CU fetch");
    CHECK(pu.intraDir[ChannelType::CHROMA] != DM_CHROMA_IDX, "chroma should use DM mode for adaptive color transform");

    // 1. intra prediction and forward color transform

    PelUnitBuf orgBuf = csFull->getOrgBuf(tu);
    PelUnitBuf predBuf = csFull->getPredBuf(tu);
    PelUnitBuf resiBuf = csFull->getResiBuf(tu);
    PelUnitBuf orgResiBuf = csFull->getOrgResiBuf(tu);
    bool doReshaping = (slice.getLmcsEnabledFlag() && slice.getPicHeader()->getLmcsChromaResidualScaleFlag() && (slice.isIntra() || m_pcReshape->getCTUFlag()) && (tu.blocks[COMPONENT_Cb].width * tu.blocks[COMPONENT_Cb].height > 4));
    if (doReshaping)
    {
#if LMCS_CHROMA_CALC_CU
      const Area area =
        tu.cu->Y().valid() ? tu.cu->Y()
                       : Area(recalcPosition(tu.chromaFormat, tu.chType, ChannelType::LUMA, tu.cu->block(tu.chType).pos()),
                              recalcSize(tu.chromaFormat, tu.chType, ChannelType::LUMA, tu.cu->block(tu.chType).size()));
#else
      const Area area =
        tu.Y().valid() ? tu.Y()
                       : Area(recalcPosition(tu.chromaFormat, tu.chType, ChannelType::LUMA, tu.block(tu.chType).pos()),
                              recalcSize(tu.chromaFormat, tu.chType, ChannelType::LUMA, tu.block(tu.chType).size()));
#endif
      const CompArea &areaY = CompArea(COMPONENT_Y, tu.chromaFormat, area);
      int             adj = m_pcReshape->calculateChromaAdjVpduNei(tu, areaY);
      tu.setChromaAdj(adj);
    }

    for (int i = 0; i < getNumberValidComponents(tu.chromaFormat); i++)
    {
      ComponentID          compID = (ComponentID)i;
      const CompArea       &area = tu.blocks[compID];
      const ChannelType    chType = toChannelType(compID);

      PelBuf         piOrg = orgBuf.bufs[compID];
      PelBuf         piPred = predBuf.bufs[compID];
      PelBuf         piResi = resiBuf.bufs[compID];

      initIntraPatternChType(*tu.cu, area);
      if (PU::isMIP(pu, chType))
      {
        initIntraMip(pu, area);
        predIntraMip(compID, piPred, pu);
      }
      else
      {
        predIntraAng(compID, piPred, pu);
      }

      piResi.copyFrom(piOrg);
      if (slice.getLmcsEnabledFlag() && m_pcReshape->getCTUFlag() && compID == COMPONENT_Y)
      {
        CompArea tmpArea(COMPONENT_Y, area.chromaFormat, Position(0, 0), area.size());
        PelBuf   tmpPred = m_tmpStorageCtu.getBuf(tmpArea);
        tmpPred.copyFrom(piPred);
        piResi.rspSignal(m_pcReshape->getFwdLUT());
        piResi.subtract(tmpPred);
      }
      else if (doReshaping && (compID != COMPONENT_Y))
      {
        piResi.subtract(piPred);
        int cResScaleInv = tu.getChromaAdj();
        piResi.scaleSignal(cResScaleInv, 1, slice.clpRng(compID));
      }
      else
      {
        piResi.subtract(piPred);
      }
    }

    resiBuf.colorSpaceConvert(orgResiBuf, true, cs.slice->clpRng(COMPONENT_Y));

    // 2. luma residual optimization
    double  singleCostLuma         = MAX_DOUBLE;
    bool    checkTransformSkip     = sps.getTransformSkipEnabledFlag();
    int     bestLumaModeId         = 0;
    uint8_t nNumTransformCands     = cu.mtsFlag ? 4 : 1;
    uint8_t numTransformIndexCands = nNumTransformCands;

    const bool tsAllowed = TU::isTSAllowed(tu, COMPONENT_Y);
    const bool mtsAllowed = CU::isMtsAllowed(cu, COMPONENT_Y);
    const bool lossless = m_pcEncCfg->getCostMode() == COST_LOSSLESS_CODING && slice.isLossless();
    TrModeList trModes;

    if (spsIntraLfnstEnabled)
    {
      checkTransformSkip &= tsAllowed;
      checkTransformSkip &= !cu.mtsFlag;
      checkTransformSkip &= !cu.lfnstIdx;

      if (!cu.mtsFlag && checkTransformSkip)
      {
        trModes.push_back(TrMode(MtsType::DCT2_DCT2, true));   // DCT2
        trModes.push_back(TrMode(MtsType::SKIP, true));        // TS
      }
    }
    else
    {
      if (lossless)
      {
        nNumTransformCands = 1;
        CHECK(!tsAllowed && cu.bdpcmMode == BdpcmMode::NONE, "transform skip should be enabled for LS");
        if (cu.bdpcmMode != BdpcmMode::NONE)
        {
          trModes.push_back(TrMode(MtsType::DCT2_DCT2, true));
        }
        else
        {
          trModes.push_back(TrMode(MtsType::SKIP, true));
        }
      }
      else
      {
        nNumTransformCands = 1 + (tsAllowed ? 1 : 0) + (mtsAllowed ? 4 : 0);   // DCT + TS + 4 MTS = 6 tests

        trModes.push_back(TrMode(MtsType::DCT2_DCT2, true));   // DCT2
        if (tsAllowed)
        {
          trModes.push_back(TrMode(MtsType::SKIP, true));
        }
        if (mtsAllowed)
        {
#if JVET_AG0061_INTER_LFNST_NSPT
          for (MtsType i = MtsType::DST7_DST7; i < MtsType::MTS_NUM; i++)
#else
          for (MtsType i = MtsType::DST7_DST7; i < MtsType::NUM; i++)
#endif
          {
            trModes.push_back(TrMode(i, true));
          }
        }
      }
    }

    CodingStructure &saveLumaCS = *m_pSaveCS[0];
    TransformUnit   *tmpTU = nullptr;
    Distortion      singleDistTmpLuma = 0;
    uint64_t        singleTmpFracBits = 0;
    double          singleCostTmp = 0;
    int             firstCheckId = (spsIntraLfnstEnabled && mtsCheckRangeFlag && cu.mtsFlag) ? mtsFirstCheckId : 0;
    int              lastCheckId = spsIntraLfnstEnabled ? ((mtsCheckRangeFlag && cu.mtsFlag)
                                                                ? (mtsLastCheckId + (int) checkTransformSkip)
                                                                : (numTransformIndexCands - (firstCheckId + 1) + (int) checkTransformSkip))
                                                           : trModes[nNumTransformCands - 1].first - MtsType::DCT2_DCT2;
    bool            isNotOnlyOneMode = spsIntraLfnstEnabled ? lastCheckId != firstCheckId : nNumTransformCands != 1;

    if (isNotOnlyOneMode)
    {
      saveLumaCS.pcv = csFull->pcv;
      saveLumaCS.picture = csFull->picture;
      saveLumaCS.sps = csFull->sps;
      saveLumaCS.area.repositionTo(csFull->area);
      saveLumaCS.clearTUs();
      tmpTU = &saveLumaCS.addTU(currArea, partitioner.chType);
    }

    bool cbfBestMode      = false;
    bool cbfBestModeValid = false;
    bool cbfDCT2          = true;

    if (m_pcEncCfg->getCostMode() != COST_LOSSLESS_CODING || !slice.isLossless())
    {
      m_pcRdCost->lambdaAdjustColorTrans(true, COMPONENT_Y);
    }

    for (int modeIndex = firstCheckId; spsIntraLfnstEnabled || modeIndex < trModes.size(); modeIndex++)
    {
      const int modeId = spsIntraLfnstEnabled ? modeIndex : trModes[modeIndex].first - MtsType::DCT2_DCT2;
      if (modeId > lastCheckId)
      {
        break;
      }
      uint8_t transformIndex = modeId;
      csFull->getResiBuf(tu.Y()).copyFrom(csFull->getOrgResiBuf(tu.Y()));

      m_CABACEstimator->getCtx() = ctxStart;
      m_CABACEstimator->resetBits();

      if (spsIntraLfnstEnabled)
      {
        if ((transformIndex < lastCheckId) || ((transformIndex == lastCheckId) && !checkTransformSkip)) //we avoid this if the mode is transformSkip
        {
          // Skip checking other transform candidates if zero CBF is encountered and it is the best transform so far
          if (m_pcEncCfg->getUseFastLfnst() && transformIndex && !cbfBestMode && cbfBestModeValid)
          {
            continue;
          }
        }
      }
      else
      {
        if (!lossless)
        {
          if (!cbfDCT2 || (m_pcEncCfg->getUseTransformSkipFast() && bestLumaModeId == 1))
          {
            break;
          }
          if (!trModes[modeIndex].second)
          {
            continue;
          }
        }
        tu.mtsIdx[COMPONENT_Y] = MtsType::DCT2_DCT2 + modeId;
      }

      singleDistTmpLuma = 0;
      if (spsIntraLfnstEnabled)
      {
        if (cu.mtsFlag)
        {
          if (moreProbMtsIdxFirst)
          {
            const uint32_t intraMode = pu.intraDir[ChannelType::LUMA];

            if (transformIndex == 1)
            {
              tu.mtsIdx[COMPONENT_Y] = (intraMode < DIA_IDX) ? MtsType::DST7_DCT8 : MtsType::DCT8_DST7;
            }
            else if (transformIndex == 2)
            {
              tu.mtsIdx[COMPONENT_Y] = (intraMode < DIA_IDX) ? MtsType::DCT8_DST7 : MtsType::DST7_DCT8;
            }
            else
            {
              tu.mtsIdx[COMPONENT_Y] = MtsType::DST7_DST7 + transformIndex;
            }
          }
          else
          {
            tu.mtsIdx[COMPONENT_Y] = MtsType::DST7_DST7 + transformIndex;
          }
        }
        else
        {
          tu.mtsIdx[COMPONENT_Y] = MtsType::DCT2_DCT2 + transformIndex;
        }

        if (!cu.mtsFlag && checkTransformSkip)
        {
          xIntraCodingACTTUBlock(tu, COMPONENT_Y, singleDistTmpLuma, modeId == 0 ? &trModes : nullptr, true);
          if (modeId == 0)
          {
            for (int i = 0; i < 2; i++)
            {
              if (trModes[i].second)
              {
                lastCheckId = trModes[i].first - MtsType::DCT2_DCT2;
              }
            }
          }
        }
        else
        {
          xIntraCodingACTTUBlock(tu, COMPONENT_Y, singleDistTmpLuma);
        }
      }
      else
      {
        if (nNumTransformCands > 1)
        {
          xIntraCodingACTTUBlock(tu, COMPONENT_Y, singleDistTmpLuma, modeId == 0 ? &trModes : nullptr, true);
          if (modeId == 0)
          {
            for (int i = 0; i < nNumTransformCands; i++)
            {
              if (trModes[i].second)
              {
                lastCheckId = trModes[i].first - MtsType::DCT2_DCT2;
              }
            }
          }
        }
        else
        {
          xIntraCodingACTTUBlock(tu, COMPONENT_Y, singleDistTmpLuma);
        }
      }

      CUCtx cuCtx;
      cuCtx.isDQPCoded = true;
      cuCtx.isChromaQpAdjCoded = true;
      //----- determine rate and r-d cost -----
      if ((spsIntraLfnstEnabled ? (modeId == lastCheckId && modeId != 0 && checkTransformSkip) : (modeId != 0)) && !TU::getCbfAtDepth(tu, COMPONENT_Y, currDepth))
      {
        //In order not to code TS flag when cbf is zero, the case for TS with cbf being zero is forbidden.
        if (m_pcEncCfg->getCostMode() != COST_LOSSLESS_CODING || !slice.isLossless())
        singleCostTmp = MAX_DOUBLE;
        else
        {
          singleTmpFracBits = xGetIntraFracBitsQT(*csFull, partitioner, true, false, -1);
          singleCostTmp = m_pcRdCost->calcRdCost(singleTmpFracBits, singleDistTmpLuma, false);
        }
      }
      else
      {
        singleTmpFracBits = xGetIntraFracBitsQT(*csFull, partitioner, true, false, -1, &cuCtx);

        if (tu.mtsIdx[COMPONENT_Y] > MtsType::SKIP)
        {
#if JVET_Y0142_ADAPT_INTRA_MTS
          int nCands = (cuCtx.mtsCoeffAbsSum > MTS_TH_COEFF[1]) ? MTS_NCANDS[2] : (cuCtx.mtsCoeffAbsSum > MTS_TH_COEFF[0]) ? MTS_NCANDS[1] : MTS_NCANDS[0];
#if JVET_Y0142_ADAPT_INTRA_MTS_SPS
          if (cs.sps->getIntraMtsOneCand() && CU::isIntra(*tu.cu)) nCands = 1;
#endif
          bool isInvalid = !cuCtx.mtsLastScanPos || ((tu.mtsIdx[COMPONENT_Y] - MtsType::SKIP) >= nCands);
          if (isInvalid)
#else
          if (!cuCtx.mtsLastScanPos)
#endif
          {
            singleCostTmp = MAX_DOUBLE;
          }
          else
          {
            singleCostTmp = m_pcRdCost->calcRdCost(singleTmpFracBits, singleDistTmpLuma, false);
          }
        }
        else
        {
          singleCostTmp = m_pcRdCost->calcRdCost(singleTmpFracBits, singleDistTmpLuma, false);
        }
      }

      if (singleCostTmp < singleCostLuma)
      {
        singleCostLuma  = singleCostTmp;
        validReturnFull = true;

        if (spsIntraLfnstEnabled)
        {
          bestLumaModeId = modeId;
          cbfBestMode = TU::getCbfAtDepth(tu, COMPONENT_Y, currDepth);
          cbfBestModeValid = true;
        }
        else
        {
          bestLumaModeId = modeId;
          if (modeId == 0)
          {
            cbfDCT2 = TU::getCbfAtDepth(tu, COMPONENT_Y, currDepth);
          }
        }

        if (bestLumaModeId != lastCheckId)
        {
          saveLumaCS.getResiBuf(tu.Y()).copyFrom(csFull->getResiBuf(tu.Y()));
          tmpTU->copyComponentFrom(tu, COMPONENT_Y);
          ctxBest = m_CABACEstimator->getCtx();
        }
      }
    }
    if (m_pcEncCfg->getCostMode() != COST_LOSSLESS_CODING || !slice.isLossless())
    {
      m_pcRdCost->lambdaAdjustColorTrans(false, COMPONENT_Y);
    }

    if (spsIntraLfnstEnabled)
    {
      if (!validReturnFull)
      {
        csFull->cost = MAX_DOUBLE;
        return false;
      }
    }
    else
    {
      CHECK(!validReturnFull, "no transform mode was tested for luma");
    }

    csFull->setDecomp(currArea.Y(), true);
    csFull->setDecomp(currArea.Cb(), true);

    if (bestLumaModeId != lastCheckId)
    {
      csFull->getResiBuf(tu.Y()).copyFrom(saveLumaCS.getResiBuf(tu.Y()));
      tu.copyComponentFrom(*tmpTU, COMPONENT_Y);
      m_CABACEstimator->getCtx() = ctxBest;
    }

    // 3 chroma residual optimization
    CodingStructure &saveChromaCS = *m_pSaveCS[1];
    saveChromaCS.pcv = csFull->pcv;
    saveChromaCS.picture = csFull->picture;
    saveChromaCS.sps = csFull->sps;
    saveChromaCS.area.repositionTo(csFull->area);
    saveChromaCS.initStructData(MAX_INT, true);
    tmpTU = &saveChromaCS.addTU(currArea, partitioner.chType);

    CompArea&  cbArea = tu.blocks[COMPONENT_Cb];
    CompArea&  crArea = tu.blocks[COMPONENT_Cr];

    tu.jointCbCr = 0;

    CompStorage  orgResiCb[5], orgResiCr[5]; // 0:std, 1-3:jointCbCr (placeholder at this stage), 4:crossComp
    orgResiCb[0].create(cbArea);
    orgResiCr[0].create(crArea);
    orgResiCb[0].copyFrom(csFull->getOrgResiBuf(cbArea));
    orgResiCr[0].copyFrom(csFull->getOrgResiBuf(crArea));

    // 3.1 regular chroma residual coding
    csFull->getResiBuf(cbArea).copyFrom(orgResiCb[0]);
    csFull->getResiBuf(crArea).copyFrom(orgResiCr[0]);

    for (uint32_t c = COMPONENT_Cb; c < ::getNumberValidTBlocks(*csFull->pcv); c++)
    {
      const ComponentID compID = ComponentID(c);

      double  singleBestCostChroma = MAX_DOUBLE;
      int     bestModeId           = -1;
      bool    tsAllowed            = TU::isTSAllowed(tu, compID) && (m_pcEncCfg->getUseChromaTS()) && !cu.lfnstIdx;
      uint8_t numTransformCands    = 1 + (tsAllowed ? 1 : 0);   // DCT + TS = 2 tests
      bool    cbfDCT2              = true;

      trModes.clear();
      if (lossless)
      {
        numTransformCands = 1;
        CHECK(!tsAllowed && cu.bdpcmModeChroma == BdpcmMode::NONE, "transform skip should be enabled for LS");
        if (cu.bdpcmModeChroma != BdpcmMode::NONE)
        {
          trModes.push_back(TrMode(MtsType::DCT2_DCT2, true));
        }
        else
        {
          trModes.push_back(TrMode(MtsType::SKIP, true));
        }
      }
      else
      {
        trModes.push_back(TrMode(MtsType::DCT2_DCT2, true));   // DCT
        if (tsAllowed)
        {
          trModes.push_back(TrMode(MtsType::SKIP, true));   // TS
        }
      }
      if (m_pcEncCfg->getCostMode() != COST_LOSSLESS_CODING || !slice.isLossless())
      {
        if (doReshaping)
        {
          int cResScaleInv = tu.getChromaAdj();
          m_pcRdCost->lambdaAdjustColorTrans(true, compID, true, &cResScaleInv);
        }
        else
        {
          m_pcRdCost->lambdaAdjustColorTrans(true, compID);
        }
      }

      TempCtx ctxBegin(m_ctxPool);
      ctxBegin = m_CABACEstimator->getCtx();

      for (int modeId = 0; modeId < numTransformCands; modeId++)
      {
        if (m_pcEncCfg->getCostMode() != COST_LOSSLESS_CODING || !slice.isLossless())
        {
          if (modeId && !cbfDCT2)
          {
            continue;
          }
          if (!trModes[modeId].second)
          {
            continue;
          }
        }

        if (modeId > 0)
        {
          m_CABACEstimator->getCtx() = ctxBegin;
        }

        tu.mtsIdx[compID] = trModes[modeId].first;
        Distortion singleDistChroma = 0;
        if (numTransformCands > 1)
        {
          xIntraCodingACTTUBlock(tu, compID, singleDistChroma, modeId == 0 ? &trModes : nullptr, true);
        }
        else
        {
          xIntraCodingACTTUBlock(tu, compID, singleDistChroma);
        }
        if (tu.mtsIdx[compID] == MtsType::DCT2_DCT2)
        {
          cbfDCT2 = TU::getCbfAtDepth(tu, compID, currDepth);
        }
        uint64_t fracBitChroma    = xGetIntraFracBitsQTChroma(tu, compID);
        double   singleCostChroma = m_pcRdCost->calcRdCost(fracBitChroma, singleDistChroma, false);
        if (singleCostChroma < singleBestCostChroma)
        {
          singleBestCostChroma  = singleCostChroma;
          bestModeId            = modeId;
          if (bestModeId != (numTransformCands - 1))
          {
            saveChromaCS.getResiBuf(tu.blocks[compID]).copyFrom(csFull->getResiBuf(tu.blocks[compID]));
            tmpTU->copyComponentFrom(tu, compID);
            ctxBest = m_CABACEstimator->getCtx();
          }
        }
      }

      if (bestModeId != (numTransformCands - 1))
      {
        csFull->getResiBuf(tu.blocks[compID]).copyFrom(saveChromaCS.getResiBuf(tu.blocks[compID]));
        tu.copyComponentFrom(*tmpTU, compID);
        m_CABACEstimator->getCtx() = ctxBest;
      }
      if (m_pcEncCfg->getCostMode() != COST_LOSSLESS_CODING || !slice.isLossless())
      {
        m_pcRdCost->lambdaAdjustColorTrans(false, compID);
      }
    }

    Position tuPos = tu.Y();
    tuPos.relativeTo(cu.Y());
    const UnitArea relativeUnitArea(tu.chromaFormat, Area(tuPos, tu.Y().size()));
    PelUnitBuf     invColorTransResidual = m_colorTransResiBuf.getBuf(relativeUnitArea);
    csFull->getResiBuf(tu).colorSpaceConvert(invColorTransResidual, false, cs.slice->clpRng(COMPONENT_Y));

    Distortion totalDist = 0;
    for (uint32_t c = COMPONENT_Y; c < ::getNumberValidTBlocks(*csFull->pcv); c++)
    {
      const ComponentID compID = ComponentID(c);
      const CompArea&   area = tu.blocks[compID];
      PelBuf            piOrg = csFull->getOrgBuf(area);
      PelBuf            piReco = csFull->getRecoBuf(area);
      PelBuf            piPred = csFull->getPredBuf(area);
      PelBuf            piResi = invColorTransResidual.bufs[compID];

      if (doReshaping && (compID != COMPONENT_Y))
      {
        piResi.scaleSignal(tu.getChromaAdj(), 0, slice.clpRng(compID));
      }
      piReco.reconstruct(piPred, piResi, cs.slice->clpRng(compID));

      if (m_pcEncCfg->getLumaLevelToDeltaQPMapping().isEnabled() || (m_pcEncCfg->getLmcs()
        && slice.getLmcsEnabledFlag() && (m_pcReshape->getCTUFlag() || (isChroma(compID) && m_pcEncCfg->getReshapeIntraCMD()))))
      {
        const CPelBuf orgLuma = csFull->getOrgBuf(csFull->area.blocks[COMPONENT_Y]);
        if (compID == COMPONENT_Y && !(m_pcEncCfg->getLumaLevelToDeltaQPMapping().isEnabled()))
        {
          CompArea tmpArea1(COMPONENT_Y, area.chromaFormat, Position(0, 0), area.size());
          PelBuf   tmpRecLuma = m_tmpStorageCtu.getBuf(tmpArea1);
          tmpRecLuma.copyFrom(piReco);
          tmpRecLuma.rspSignal(m_pcReshape->getInvLUT());
          totalDist += m_pcRdCost->getDistPart(piOrg, tmpRecLuma, sps.getBitDepth(toChannelType(compID)), compID,
                                               DFuncWtd::SSE_WTD, orgLuma);
        }
        else
        {
          totalDist += m_pcRdCost->getDistPart(piOrg, piReco, sps.getBitDepth(toChannelType(compID)), compID,
                                               DFuncWtd::SSE_WTD, orgLuma);
        }
      }
      else
      {
        totalDist += m_pcRdCost->getDistPart(piOrg, piReco, sps.getBitDepth(toChannelType(compID)), compID, DFunc::SSE);
      }
    }

    m_CABACEstimator->getCtx() = ctxStart;
    uint64_t totalBits = xGetIntraFracBitsQT(*csFull, partitioner, true, true, -1);
    double   totalCost = m_pcRdCost->calcRdCost(totalBits, totalDist);

    saveChromaCS.getResiBuf(cbArea).copyFrom(csFull->getResiBuf(cbArea));
    saveChromaCS.getResiBuf(crArea).copyFrom(csFull->getResiBuf(crArea));
    saveChromaCS.getRecoBuf(tu).copyFrom(csFull->getRecoBuf(tu));
    tmpTU->copyComponentFrom(tu, COMPONENT_Cb);
    tmpTU->copyComponentFrom(tu, COMPONENT_Cr);
    ctxBest = m_CABACEstimator->getCtx();

    // 3.2 jointCbCr
    double     bestCostJointCbCr = totalCost;
    Distortion bestDistJointCbCr = totalDist;
    uint64_t   bestBitsJointCbCr = totalBits;
    int        bestJointCbCr = tu.jointCbCr; assert(!bestJointCbCr);

    bool       lastIsBest = false;
    CbfMaskList jointCbfMasksToTest;
    if (sps.getJointCbCrEnabledFlag() && (TU::getCbf(tu, COMPONENT_Cb) || TU::getCbf(tu, COMPONENT_Cr)))
    {
      m_pcTrQuant->selectICTCandidates(tu, orgResiCb, orgResiCr, jointCbfMasksToTest);
    }

    for (int cbfMask : jointCbfMasksToTest)
    {
      tu.jointCbCr = (uint8_t)cbfMask;

      ComponentID codeCompId  = (cbfMask & CBF_MASK_CB) != 0 ? COMPONENT_Cb : COMPONENT_Cr;
      ComponentID otherCompId = codeCompId == COMPONENT_Cb ? COMPONENT_Cr : COMPONENT_Cb;

      bool        tsAllowed = TU::isTSAllowed(tu, codeCompId) && (m_pcEncCfg->getUseChromaTS()) && !cu.lfnstIdx;
      uint8_t     numTransformCands = 1 + (tsAllowed ? 1 : 0); // DCT + TS = 2 tests
      bool        cbfDCT2 = true;

      trModes.clear();
      trModes.push_back(TrMode(MtsType::DCT2_DCT2, true));   // DCT2
      if (tsAllowed)
      {
        trModes.push_back(TrMode(MtsType::SKIP, true));   // TS
      }

      for (int modeId = 0; modeId < numTransformCands; modeId++)
      {
        if (modeId && !cbfDCT2)
        {
          continue;
        }
        if (!trModes[modeId].second)
        {
          continue;
        }
        Distortion distTmp = 0;
        tu.mtsIdx[codeCompId] = trModes[modeId].first;
        tu.mtsIdx[otherCompId]     = MtsType::DCT2_DCT2;
        m_CABACEstimator->getCtx() = ctxStart;
        csFull->getResiBuf(cbArea).copyFrom(orgResiCb[cbfMask]);
        csFull->getResiBuf(crArea).copyFrom(orgResiCr[cbfMask]);
        if (nNumTransformCands > 1)
        {
          xIntraCodingACTTUBlock(tu, COMPONENT_Cb, distTmp, modeId == 0 ? &trModes : nullptr, true);
        }
        else
        {
          xIntraCodingACTTUBlock(tu, COMPONENT_Cb, distTmp);
        }

        double   costTmp = std::numeric_limits<double>::max();
        uint64_t bitsTmp = 0;
        if (distTmp < std::numeric_limits<Distortion>::max())
        {
          if (tu.mtsIdx[codeCompId] == MtsType::DCT2_DCT2)
          {
            cbfDCT2 = true;
          }
          csFull->getResiBuf(tu).colorSpaceConvert(invColorTransResidual, false, csFull->slice->clpRng(COMPONENT_Y));
          distTmp = 0;
          for (uint32_t c = COMPONENT_Y; c < ::getNumberValidTBlocks(*csFull->pcv); c++)
          {
            const ComponentID compID = ComponentID(c);
            const CompArea &  area   = tu.blocks[compID];
            PelBuf            piOrg  = csFull->getOrgBuf(area);
            PelBuf            piReco = csFull->getRecoBuf(area);
            PelBuf            piPred = csFull->getPredBuf(area);
            PelBuf            piResi = invColorTransResidual.bufs[compID];

            if (doReshaping && (compID != COMPONENT_Y))
            {
              piResi.scaleSignal(tu.getChromaAdj(), 0, slice.clpRng(compID));
            }
            piReco.reconstruct(piPred, piResi, cs.slice->clpRng(compID));
            if (m_pcEncCfg->getLumaLevelToDeltaQPMapping().isEnabled()
                || (m_pcEncCfg->getLmcs() && slice.getLmcsEnabledFlag()
                    && (m_pcReshape->getCTUFlag() || (isChroma(compID) && m_pcEncCfg->getReshapeIntraCMD()))))
            {
              const CPelBuf orgLuma = csFull->getOrgBuf(csFull->area.blocks[COMPONENT_Y]);
              if (compID == COMPONENT_Y && !(m_pcEncCfg->getLumaLevelToDeltaQPMapping().isEnabled()))
              {
                CompArea tmpArea1(COMPONENT_Y, area.chromaFormat, Position(0, 0), area.size());
                PelBuf   tmpRecLuma = m_tmpStorageCtu.getBuf(tmpArea1);
                tmpRecLuma.copyFrom(piReco);
                tmpRecLuma.rspSignal(m_pcReshape->getInvLUT());
                distTmp += m_pcRdCost->getDistPart(piOrg, tmpRecLuma, sps.getBitDepth(toChannelType(compID)), compID,
                                                   DFuncWtd::SSE_WTD, orgLuma);
              }
              else
              {
                distTmp += m_pcRdCost->getDistPart(piOrg, piReco, sps.getBitDepth(toChannelType(compID)), compID,
                                                   DFuncWtd::SSE_WTD, orgLuma);
              }
            }
            else
            {
              distTmp +=
                m_pcRdCost->getDistPart(piOrg, piReco, sps.getBitDepth(toChannelType(compID)), compID, DFunc::SSE);
            }
          }

          bitsTmp = xGetIntraFracBitsQT(*csFull, partitioner, true, true, -1);
          costTmp = m_pcRdCost->calcRdCost(bitsTmp, distTmp);
        }
        else if (tu.mtsIdx[codeCompId] == MtsType::DCT2_DCT2)
        {
          cbfDCT2 = false;
        }

        if (costTmp < bestCostJointCbCr)
        {
          bestCostJointCbCr = costTmp;
          bestDistJointCbCr = distTmp;
          bestBitsJointCbCr = bitsTmp;
          bestJointCbCr     = tu.jointCbCr;
          lastIsBest        = (cbfMask == jointCbfMasksToTest.back() && modeId == (numTransformCands - 1));

          // store data
          if (!lastIsBest)
          {
            saveChromaCS.getResiBuf(cbArea).copyFrom(csFull->getResiBuf(cbArea));
            saveChromaCS.getResiBuf(crArea).copyFrom(csFull->getResiBuf(crArea));
            saveChromaCS.getRecoBuf(tu).copyFrom(csFull->getRecoBuf(tu));
            tmpTU->copyComponentFrom(tu, COMPONENT_Cb);
            tmpTU->copyComponentFrom(tu, COMPONENT_Cr);

            ctxBest = m_CABACEstimator->getCtx();
          }
        }
      }
    }

    if (!lastIsBest)
    {
      csFull->getResiBuf(cbArea).copyFrom(saveChromaCS.getResiBuf(cbArea));
      csFull->getResiBuf(crArea).copyFrom(saveChromaCS.getResiBuf(crArea));
      csFull->getRecoBuf(tu).copyFrom(saveChromaCS.getRecoBuf(tu));
      tu.copyComponentFrom(*tmpTU, COMPONENT_Cb);
      tu.copyComponentFrom(*tmpTU, COMPONENT_Cr);

      m_CABACEstimator->getCtx() = ctxBest;
    }
    tu.jointCbCr = bestJointCbCr;
    csFull->picture->getRecoBuf(tu).copyFrom(csFull->getRecoBuf(tu));

    csFull->dist += bestDistJointCbCr;
    csFull->fracBits += bestBitsJointCbCr;
    csFull->cost = m_pcRdCost->calcRdCost(csFull->fracBits, csFull->dist);
  }

  bool validReturnSplit = false;
  if (checkSplit)
  {
    if (partitioner.canSplit(TU_MAX_TR_SPLIT, *csSplit
#if JVET_AI0087_BTCUS_RESTRICTION
      , false, false
#endif 
    ))
    {
      partitioner.splitCurrArea(TU_MAX_TR_SPLIT, *csSplit);
    }

    bool splitIsSelected = true;
    do
    {
      bool tmpValidReturnSplit = xRecurIntraCodingACTQT(*csSplit, partitioner, mtsCheckRangeFlag, mtsFirstCheckId, mtsLastCheckId, moreProbMtsIdxFirst);
      if (spsIntraLfnstEnabled)
      {
        if (!tmpValidReturnSplit)
        {
          splitIsSelected = false;
          break;
        }
      }
      else
      {
        CHECK(!tmpValidReturnSplit, "invalid RD of sub-TU partitions for ACT");
      }
    } while (partitioner.nextPart(*csSplit));

    partitioner.exitCurrSplit();

    if (splitIsSelected)
    {
      unsigned compCbf[3] = { 0, 0, 0 };
      for (auto &currTU : csSplit->traverseTUs(currArea, partitioner.chType))
      {
        for (unsigned ch = 0; ch < getNumberValidTBlocks(*csSplit->pcv); ch++)
        {
          compCbf[ch] |= (TU::getCbfAtDepth(currTU, ComponentID(ch), currDepth + 1) ? 1 : 0);
        }
      }

      for (auto &currTU : csSplit->traverseTUs(currArea, partitioner.chType))
      {
        TU::setCbfAtDepth(currTU, COMPONENT_Y, currDepth, compCbf[COMPONENT_Y]);
        TU::setCbfAtDepth(currTU, COMPONENT_Cb, currDepth, compCbf[COMPONENT_Cb]);
        TU::setCbfAtDepth(currTU, COMPONENT_Cr, currDepth, compCbf[COMPONENT_Cr]);
      }

      m_CABACEstimator->getCtx() = ctxStart;
      csSplit->fracBits = xGetIntraFracBitsQT(*csSplit, partitioner, true, true, -1);
      csSplit->cost = m_pcRdCost->calcRdCost(csSplit->fracBits, csSplit->dist);

      validReturnSplit = true;
    }
  }

  bool retVal = false;
  if (csFull || csSplit)
  {
    if (spsIntraLfnstEnabled)
    {
      if (validReturnFull || validReturnSplit)
      {
        retVal = true;
      }
    }
    else
    {
      CHECK(!validReturnFull && !validReturnSplit, "illegal TU optimization");
      retVal = true;
    }
  }
  return retVal;
}

ChromaCbfs IntraSearch::xRecurIntraChromaCodingQT( CodingStructure &cs, Partitioner& partitioner
#if INTRA_CHROMA_ENCODER_OPT
                                                 , const PelUnitBuf& predStorage
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                                                 , InterPrediction* pcInterPred
#endif
)
{
  UnitArea   currArea = partitioner.currArea();
  const bool keepResi = cs.sps->getUseLMChroma() || KEEP_PRED_AND_RESI_SIGNALS;

  if (!currArea.Cb().valid())
  {
    return ChromaCbfs(false);
  }
  const Slice           &slice = *cs.slice;

  TransformUnit        &currTU = *cs.getTU(currArea.chromaPos(), ChannelType::CHROMA);
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  PredictionUnit &pu     = *cs.getPU(currArea.chromaPos(), ChannelType::CHROMA);
#else
  const PredictionUnit &pu     = *cs.getPU(currArea.chromaPos(), ChannelType::CHROMA);
#endif

  uint32_t   currDepth   = partitioner.currTrDepth;
  ChromaCbfs cbfs(false);

  if (currDepth == currTU.depth)
  {
    if (!currArea.Cb().valid() || !currArea.Cr().valid())
    {
      return cbfs;
    }

    CodingStructure &saveCS = *m_pSaveCS[1];
    saveCS.pcv      = cs.pcv;
    saveCS.picture  = cs.picture;
    saveCS.sps      = cs.sps;
    saveCS.area.repositionTo( cs.area );
    saveCS.initStructData( MAX_INT, true );
    TransformUnit &tmpTU = saveCS.addTU(currArea, partitioner.chType);

    cs.setDecomp(currArea.Cb(), true); // set in advance (required for Cb2/Cr2 in 4:2:2 video)

    const unsigned      numTBlocks  = ::getNumberValidTBlocks( *cs.pcv );

    CompArea&  cbArea         = currTU.blocks[COMPONENT_Cb];
    CompArea&  crArea         = currTU.blocks[COMPONENT_Cr];
    double     bestCostCb     = MAX_DOUBLE;
    double     bestCostCr     = MAX_DOUBLE;
    Distortion bestDistCb     = 0;
    Distortion bestDistCr     = 0;
    int        maxModesTested = 0;

    TempCtx ctxStartTU(m_ctxPool);
    TempCtx ctxStart(m_ctxPool);
    TempCtx ctxBest(m_ctxPool);

    ctxStartTU       = m_CABACEstimator->getCtx();
    currTU.jointCbCr = 0;

    // Do predictions here to avoid repeating the "default0Save1Load2" stuff
    int predMode =
      pu.cu->bdpcmModeChroma != BdpcmMode::NONE ? BDPCM_IDX : PU::getFinalIntraMode(pu, ChannelType::CHROMA);
    PelBuf piPredCb = cs.getPredBuf(cbArea);
    PelBuf piPredCr = cs.getPredBuf(crArea);

    initIntraPatternChType( *currTU.cu, cbArea);
    initIntraPatternChType( *currTU.cu, crArea);
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION	  
    if (pu.decoderDerivedCcpMode)
    {
      if (pu.cs->slice->isIntra() && !predStorage.bufs.empty())
      {
        piPredCb.copyFrom(predStorage.Cb());
        piPredCr.copyFrom(predStorage.Cr());
      }
      else
      {
        if (pu.cccmFlag)
        {
          predIntraCCCM(pu, piPredCb, piPredCr, predMode);
        }
        else
        {
          xGetLumaRecPixels(pu, cbArea);
          predIntraChromaLM(COMPONENT_Cb, piPredCb, pu, cbArea, predMode);
          predIntraChromaLM(COMPONENT_Cr, piPredCr, pu, crArea, predMode);
        }
        predDecoderDerivedIntraCCCMFusions(pu, piPredCb, piPredCr, m_decoderDerivedCcpList);
      }
#if DDCCP_CCP_MODEL_STORAGE_FIX
      pu.cccmFlag = 0;
      pu.lbccpFlag = 0;
#endif
    }
    else
#endif
 #if JVET_AD0188_CCP_MERGE
    if (pu.idxIntraCcpMerge)
    {
      if (!predStorage.bufs.empty())
      {
        piPredCb.copyFrom(predStorage.Cb());
        piPredCr.copyFrom(predStorage.Cr());
      }
      else
      {
        predCcpCandidate(pu, piPredCb, piPredCr);
      }
    }
    else
#endif
#if JVET_AD0120_LBCCP
    if (pu.lbccpFlag && PU::isLMCMode( predMode ) && !predStorage.bufs.empty())
    {
        piPredCb.copyFrom(predStorage.Cb());
        piPredCr.copyFrom(predStorage.Cr());
    }
    else
#endif
#if INTRA_CHROMA_CCCM
    if( pu.cccmFlag )
    {
      if (pu.cs->slice->isIntra() && !predStorage.bufs.empty())
      {
        piPredCb.copyFrom(predStorage.Cb());
        piPredCr.copyFrom(predStorage.Cr());
      }
      else
      {
        predIntraCCCM( pu, piPredCb, piPredCr, predMode );
      }
    }
    else
#endif
    if( PU::isLMCMode( predMode ) )
    {
#if JVET_AA0126_GLM
      if (pu.cs->slice->isIntra() && !predStorage.bufs.empty() && pu.glmIdc)
      {
        piPredCb.copyFrom(predStorage.Cb());
        piPredCr.copyFrom(predStorage.Cr());
      }
      else
      {
#endif
        xGetLumaRecPixels(pu, cbArea);
        predIntraChromaLM(COMPONENT_Cb, piPredCb, pu, cbArea, predMode);
        predIntraChromaLM(COMPONENT_Cr, piPredCr, pu, crArea, predMode);
#if JVET_AA0126_GLM
      }
#endif
    }
    else if (PU::isMIP(pu, ChannelType::CHROMA))
    {
      initIntraMip(pu, cbArea);
      predIntraMip(COMPONENT_Cb, piPredCb, pu);

      initIntraMip(pu, crArea);
      predIntraMip(COMPONENT_Cr, piPredCr, pu);
    }
    else
    {
#if INTRA_CHROMA_PREDICTOR_REUSE
      if (pu.cs->slice->isIntra() && pu.isChromaFusion && !predStorage.bufs.empty())
      {
        piPredCb.copyFrom(predStorage.Cb());
        piPredCr.copyFrom(predStorage.Cr());
      }
      else
#endif
#if TMRL_CHROMA
      if (pu.cs->slice->isIntra() && pu.chromaTmrlFlag && !predStorage.bufs.empty())
      {
        piPredCb.copyFrom(predStorage.Cb());
        piPredCr.copyFrom(predStorage.Cr());
      }
      else
#endif
#if INTRA_CHROMA_PREDICTOR_REUSE
      if (pu.cs->slice->isIntra() && !predStorage.bufs.empty())
      {
        piPredCb.copyFrom(predStorage.Cb());
        piPredCr.copyFrom(predStorage.Cr());
      }
      else        
#endif
      {
        predIntraAng( COMPONENT_Cb, piPredCb, pu);
        predIntraAng( COMPONENT_Cr, piPredCr, pu);
#if DIMD
        if (pu.isChromaFusion)
        {
          geneChromaFusionPred(COMPONENT_Cb, piPredCb, pu);
          geneChromaFusionPred(COMPONENT_Cr, piPredCr, pu);
        }
#endif
      }
    }
#if JVET_AK0064_CCP_LFNST_NSPT
    if (PU::isLMCMode(predMode) && currTU.cu->lfnstIdx)
    {
      IntraPrediction::deriveChromaIpmForTransform(piPredCb, piPredCr, *pu.cu);
    }
#endif

    // determination of chroma residuals including reshaping and cross-component prediction
    //----- get chroma residuals -----
    PelBuf resiCb  = cs.getResiBuf(cbArea);
    PelBuf resiCr  = cs.getResiBuf(crArea);
    resiCb.copyFrom( cs.getOrgBuf (cbArea) );
    resiCr.copyFrom( cs.getOrgBuf (crArea) );
    resiCb.subtract( piPredCb );
    resiCr.subtract( piPredCr );

    //----- get reshape parameter ----
    bool doReshaping = ( cs.slice->getLmcsEnabledFlag() && cs.picHeader->getLmcsChromaResidualScaleFlag()
                         && (cs.slice->isIntra() || m_pcReshape->getCTUFlag()) && (cbArea.width * cbArea.height > 4) );
    if( doReshaping )
    {
#if LMCS_CHROMA_CALC_CU
      const Area area =
        currTU.cu->Y().valid()
          ? currTU.cu->Y()
          : Area(
            recalcPosition(currTU.chromaFormat, currTU.chType, ChannelType::LUMA, currTU.cu->block(currTU.chType).pos()),
            recalcSize(currTU.chromaFormat, currTU.chType, ChannelType::LUMA, currTU.cu->block(currTU.chType).size()));
#else
      const Area area =
        currTU.Y().valid()
          ? currTU.Y()
          : Area(
            recalcPosition(currTU.chromaFormat, currTU.chType, ChannelType::LUMA, currTU.block(currTU.chType).pos()),
            recalcSize(currTU.chromaFormat, currTU.chType, ChannelType::LUMA, currTU.block(currTU.chType).size()));
#endif
      const CompArea &areaY = CompArea(COMPONENT_Y, currTU.chromaFormat, area);
      int adj = m_pcReshape->calculateChromaAdjVpduNei(currTU, areaY);
      currTU.setChromaAdj(adj);
    }

    //----- get cross component prediction parameters -----
    //===== store original residual signals =====
    CompStorage  orgResiCb[4], orgResiCr[4]; // 0:std, 1-3:jointCbCr (placeholder at this stage)
    orgResiCb[0].create( cbArea );
    orgResiCr[0].create( crArea );
    orgResiCb[0].copyFrom( resiCb );
    orgResiCr[0].copyFrom( resiCr );
    if( doReshaping )
    {
      int cResScaleInv = currTU.getChromaAdj();
      orgResiCb[0].scaleSignal( cResScaleInv, 1, currTU.cu->cs->slice->clpRng(COMPONENT_Cb) );
      orgResiCr[0].scaleSignal( cResScaleInv, 1, currTU.cu->cs->slice->clpRng(COMPONENT_Cr) );
    }

    for( uint32_t c = COMPONENT_Cb; c < numTBlocks; c++)
    {
      const ComponentID compID  = ComponentID(c);
      const CompArea&   area    = currTU.blocks[compID];

      double     singleCost     = MAX_DOUBLE;
      int        bestModeId     = 0;
      Distortion singleDistCTmp = 0;
      double     singleCostTmp  = 0;

      const bool tsAllowed = TU::isTSAllowed(currTU, compID) && m_pcEncCfg->getUseChromaTS() && !currTU.cu->lfnstIdx;
      uint8_t    nNumTransformCands = 1 + (tsAllowed ? 1 : 0);   // DCT + TS = 2 tests
      TrModeList trModes;
      if (m_pcEncCfg->getCostMode() == COST_LOSSLESS_CODING && slice.isLossless())
      {
        nNumTransformCands = 1;
        CHECK(!tsAllowed && currTU.cu->bdpcmModeChroma == BdpcmMode::NONE, "transform skip should be enabled for LS");
        if (currTU.cu->bdpcmModeChroma != BdpcmMode::NONE)
        {
          trModes.push_back(TrMode(MtsType::DCT2_DCT2, true));
        }
        else
        {
          trModes.push_back(TrMode(MtsType::SKIP, true));
        }
      }
      else
      {
        trModes.push_back(TrMode(MtsType::DCT2_DCT2, true));   // DCT2

        if (tsAllowed)
        {
          trModes.push_back(TrMode(MtsType::SKIP, true));   // TS
        }
      }
      CHECK(!currTU.Cb().valid(), "Invalid TU");

      const int  totalModesToTest = nNumTransformCands;
      bool       cbfDCT2          = true;
      const bool isOneMode        = false;
      maxModesTested              = totalModesToTest > maxModesTested ? totalModesToTest : maxModesTested;

      int currModeId = 0;
      int default0Save1Load2 = 0;

      if (!isOneMode)
      {
        ctxStart = m_CABACEstimator->getCtx();
      }

      for (int modeId = 0; modeId < nNumTransformCands; modeId++)
      {
        resiCb.copyFrom(orgResiCb[0]);
        resiCr.copyFrom(orgResiCr[0]);
        currTU.mtsIdx[compID] = currTU.cu->bdpcmModeChroma != BdpcmMode::NONE ? MtsType::SKIP : trModes[modeId].first;

        currModeId++;

        const bool isFirstMode = (currModeId == 1);
        const bool isLastMode  = false;   // Always store output to saveCS and tmpTU
        if (!(m_pcEncCfg->getCostMode() == COST_LOSSLESS_CODING && slice.isLossless()))
        {
          // if DCT2's cbf==0, skip ts search
          if (!cbfDCT2 && trModes[modeId].first == MtsType::SKIP)
          {
            break;
          }
          if (!trModes[modeId].second)
          {
            continue;
          }
        }

        if (!isFirstMode)   // if not first mode to be tested
        {
          m_CABACEstimator->getCtx() = ctxStart;
        }

        singleDistCTmp = 0;

        if (nNumTransformCands > 1)
        {
          xIntraCodingTUBlock(currTU, compID, singleDistCTmp, nullptr, default0Save1Load2, nullptr,
                              modeId == 0 ? &trModes : nullptr, true);
        }
        else
        {
          xIntraCodingTUBlock(currTU, compID, singleDistCTmp, nullptr, default0Save1Load2);
        }

        if (((currTU.mtsIdx[compID] == MtsType::SKIP && currTU.cu->bdpcmModeChroma == BdpcmMode::NONE)
             && !TU::getCbf(currTU, compID)))   // In order not to code TS flag when cbf is zero, the case for TS with
                                                // cbf being zero is forbidden.
        {
          if (m_pcEncCfg->getCostMode() != COST_LOSSLESS_CODING || !slice.isLossless())
          {
            singleCostTmp = MAX_DOUBLE;
          }
          else
          {
            uint64_t fracBitsTmp = xGetIntraFracBitsQTChroma(currTU, compID);
            singleCostTmp        = m_pcRdCost->calcRdCost(fracBitsTmp, singleDistCTmp);
          }
        }
        else if (!isOneMode)
        {
          uint64_t fracBitsTmp = xGetIntraFracBitsQTChroma(currTU, compID);
          singleCostTmp        = m_pcRdCost->calcRdCost(fracBitsTmp, singleDistCTmp);
        }

        if (singleCostTmp < singleCost)
        {
          singleCost  = singleCostTmp;
          bestModeId  = currModeId;

          if (c == COMPONENT_Cb)
          {
            bestCostCb = singleCostTmp;
            bestDistCb = singleDistCTmp;
          }
          else
          {
            bestCostCr = singleCostTmp;
            bestDistCr = singleDistCTmp;
          }

          if (currTU.mtsIdx[compID] == MtsType::DCT2_DCT2)
          {
            cbfDCT2 = TU::getCbfAtDepth(currTU, compID, currDepth);
          }

          if (!isLastMode)
          {
#if KEEP_PRED_AND_RESI_SIGNALS
            saveCS.getPredBuf(area).copyFrom(cs.getPredBuf(area));
            saveCS.getOrgResiBuf(area).copyFrom(cs.getOrgResiBuf(area));
#endif
            saveCS.getPredBuf(area).copyFrom(cs.getPredBuf(area));
            if (keepResi)
            {
              saveCS.getResiBuf(area).copyFrom(cs.getResiBuf(area));
            }
            saveCS.getRecoBuf(area).copyFrom(cs.getRecoBuf(area));

            tmpTU.copyComponentFrom(currTU, compID);

            ctxBest = m_CABACEstimator->getCtx();
          }
        }
      }

      // Done with one component of separate coding of Cr and Cb, just switch to the best Cb contexts if Cr coding is still to be done
      if ((c == COMPONENT_Cb && bestModeId < totalModesToTest) || (c == COMPONENT_Cb && m_pcEncCfg->getCostMode() == COST_LOSSLESS_CODING && slice.isLossless()))
      {
        m_CABACEstimator->getCtx() = ctxBest;

        currTU.copyComponentFrom(tmpTU, COMPONENT_Cb); // Cbf of Cb is needed to estimate cost for Cr Cbf
      }
    }

    {
      // Test using joint chroma residual coding
      double     bestCostCbCr   = bestCostCb + bestCostCr;
      Distortion bestDistCbCr   = bestDistCb + bestDistCr;
      int        bestJointCbCr  = 0;
      CbfMaskList jointCbfMasksToTest;

      const bool cbfCb = TU::getCbf(tmpTU, COMPONENT_Cb);
      const bool cbfCr = TU::getCbf(tmpTU, COMPONENT_Cr);

      if (cs.sps->getJointCbCrEnabledFlag() && (cbfCb || cbfCr))
      {
        m_pcTrQuant->selectICTCandidates(currTU, orgResiCb, orgResiCr, jointCbfMasksToTest);
      }

      const bool dctCb = cbfCb && tmpTU.mtsIdx[COMPONENT_Cb] == MtsType::DCT2_DCT2;
      const bool dctCr = cbfCr && tmpTU.mtsIdx[COMPONENT_Cr] == MtsType::DCT2_DCT2;

      const bool tsCb = cbfCb && tmpTU.mtsIdx[COMPONENT_Cb] == MtsType::SKIP;
      const bool tsCr = cbfCr && tmpTU.mtsIdx[COMPONENT_Cr] == MtsType::SKIP;

      const bool checkDctOnly = (dctCb && !cbfCr) || (dctCr && !cbfCb) || (dctCb && dctCr);
      const bool checkTsOnly  = (tsCb && !cbfCr) || (tsCr && !cbfCb) || (tsCb && tsCr);

      if (jointCbfMasksToTest.size() && currTU.cu->bdpcmModeChroma != BdpcmMode::NONE)
      {
        CHECK(!checkTsOnly || checkDctOnly, "bdpcm only allows transform skip");
      }
      for( int cbfMask : jointCbfMasksToTest )
      {
        currTU.jointCbCr = (uint8_t) cbfMask;

        ComponentID codeCompId  = (cbfMask & CBF_MASK_CB) != 0 ? COMPONENT_Cb : COMPONENT_Cr;
        ComponentID otherCompId = codeCompId == COMPONENT_Cb ? COMPONENT_Cr : COMPONENT_Cb;

        bool        tsAllowed = TU::isTSAllowed(currTU, codeCompId) && (m_pcEncCfg->getUseChromaTS()) && !currTU.cu->lfnstIdx;
        uint8_t     numTransformCands = 1 + (tsAllowed ? 1 : 0); // DCT + TS = 2 tests
        bool        cbfDCT2 = true;

        TrModeList trModes;
        if (checkDctOnly || checkTsOnly)
        {
          numTransformCands = 1;
        }

        if (!checkTsOnly || currTU.cu->bdpcmModeChroma != BdpcmMode::NONE)
        {
          trModes.push_back(TrMode(MtsType::DCT2_DCT2, true));   // DCT2
        }
        if (tsAllowed && !checkDctOnly)
        {
          trModes.push_back(TrMode(MtsType::SKIP, true));   // TS
        }
        for (int modeId = 0; modeId < numTransformCands; modeId++)
        {
          if (modeId && !cbfDCT2)
          {
            continue;
          }
          if (!trModes[modeId].second)
          {
            continue;
          }
          Distortion distTmp = 0;
          currTU.mtsIdx[codeCompId] =
            currTU.cu->bdpcmModeChroma != BdpcmMode::NONE ? MtsType::SKIP : trModes[modeId].first;
          currTU.mtsIdx[otherCompId] = MtsType::DCT2_DCT2;
          m_CABACEstimator->getCtx() = ctxStartTU;

          resiCb.copyFrom(orgResiCb[cbfMask]);
          resiCr.copyFrom(orgResiCr[cbfMask]);
          if (numTransformCands > 1)
          {
            xIntraCodingTUBlock(currTU, COMPONENT_Cb, distTmp, nullptr, 0, nullptr, modeId == 0 ? &trModes : nullptr, true);
          }
          else
          {
            xIntraCodingTUBlock(currTU, COMPONENT_Cb, distTmp, nullptr, 0);
          }
          double costTmp = std::numeric_limits<double>::max();
          if (distTmp < std::numeric_limits<Distortion>::max())
          {
            uint64_t bits = xGetIntraFracBitsQTChroma(currTU, COMPONENT_Cb);
            costTmp       = m_pcRdCost->calcRdCost(bits, distTmp);
            if (currTU.mtsIdx[codeCompId] == MtsType::DCT2_DCT2)
            {
              cbfDCT2 = true;
            }
          }
          else if (currTU.mtsIdx[codeCompId] == MtsType::DCT2_DCT2)
          {
            cbfDCT2 = false;
          }

          if (costTmp < bestCostCbCr)
          {
            bestCostCbCr  = costTmp;
            bestDistCbCr  = distTmp;
            bestJointCbCr = currTU.jointCbCr;

            // store data
            {
#if KEEP_PRED_AND_RESI_SIGNALS
              saveCS.getOrgResiBuf(cbArea).copyFrom(cs.getOrgResiBuf(cbArea));
              saveCS.getOrgResiBuf(crArea).copyFrom(cs.getOrgResiBuf(crArea));
#endif
              saveCS.getPredBuf(cbArea).copyFrom(cs.getPredBuf(cbArea));
              saveCS.getPredBuf(crArea).copyFrom(cs.getPredBuf(crArea));
              if (keepResi)
              {
                saveCS.getResiBuf(cbArea).copyFrom(cs.getResiBuf(cbArea));
                saveCS.getResiBuf(crArea).copyFrom(cs.getResiBuf(crArea));
              }
              saveCS.getRecoBuf(cbArea).copyFrom(cs.getRecoBuf(cbArea));
              saveCS.getRecoBuf(crArea).copyFrom(cs.getRecoBuf(crArea));

              tmpTU.copyComponentFrom(currTU, COMPONENT_Cb);
              tmpTU.copyComponentFrom(currTU, COMPONENT_Cr);

              ctxBest = m_CABACEstimator->getCtx();
            }
          }
        }
      }

      // Retrieve the best CU data (unless it was the very last one tested)
      {
#if KEEP_PRED_AND_RESI_SIGNALS
        cs.getPredBuf   (cbArea).copyFrom(saveCS.getPredBuf   (cbArea));
        cs.getOrgResiBuf(cbArea).copyFrom(saveCS.getOrgResiBuf(cbArea));
        cs.getPredBuf   (crArea).copyFrom(saveCS.getPredBuf   (crArea));
        cs.getOrgResiBuf(crArea).copyFrom(saveCS.getOrgResiBuf(crArea));
#endif
        cs.getPredBuf   (cbArea).copyFrom(saveCS.getPredBuf   (cbArea));
        cs.getPredBuf   (crArea).copyFrom(saveCS.getPredBuf   (crArea));

        if( keepResi )
        {
          cs.getResiBuf (cbArea).copyFrom(saveCS.getResiBuf   (cbArea));
          cs.getResiBuf (crArea).copyFrom(saveCS.getResiBuf   (crArea));
        }
        cs.getRecoBuf   (cbArea).copyFrom(saveCS.getRecoBuf   (cbArea));
        cs.getRecoBuf   (crArea).copyFrom(saveCS.getRecoBuf   (crArea));

        currTU.copyComponentFrom(tmpTU, COMPONENT_Cb);
        currTU.copyComponentFrom(tmpTU, COMPONENT_Cr);

        m_CABACEstimator->getCtx() = ctxBest;
      }

      // Copy results to the picture structures
      cs.picture->getRecoBuf(cbArea).copyFrom(cs.getRecoBuf(cbArea));
      cs.picture->getRecoBuf(crArea).copyFrom(cs.getRecoBuf(crArea));
      cs.picture->getPredBuf(cbArea).copyFrom(cs.getPredBuf(cbArea));
      cs.picture->getPredBuf(crArea).copyFrom(cs.getPredBuf(crArea));

      cbfs.cbf(COMPONENT_Cb) = TU::getCbf(currTU, COMPONENT_Cb);
      cbfs.cbf(COMPONENT_Cr) = TU::getCbf(currTU, COMPONENT_Cr);

      currTU.jointCbCr = ( (cbfs.cbf(COMPONENT_Cb) + cbfs.cbf(COMPONENT_Cr)) ? bestJointCbCr : 0 );
      cs.dist         += bestDistCbCr;
    }
  }
  else
  {
    unsigned    numValidTBlocks   = ::getNumberValidTBlocks( *cs.pcv );
    ChromaCbfs  SplitCbfs         ( false );

    if( partitioner.canSplit( TU_MAX_TR_SPLIT, cs 
#if JVET_AI0087_BTCUS_RESTRICTION
      , false, false
#endif 
    ) )
    {
      partitioner.splitCurrArea( TU_MAX_TR_SPLIT, cs );
    }
    else
    {
      THROW( "Implicit TU split not available" );
    }

    do
    {
      ChromaCbfs subCbfs = xRecurIntraChromaCodingQT( cs, partitioner 
#if INTRA_CHROMA_ENCODER_OPT
                                                    , predStorage
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                                                    , pcInterPred
#endif
	  );

      for( uint32_t ch = COMPONENT_Cb; ch < numValidTBlocks; ch++ )
      {
        const ComponentID compID = ComponentID( ch );
        SplitCbfs.cbf( compID ) |= subCbfs.cbf( compID );
      }
    } while( partitioner.nextPart( cs ) );

    partitioner.exitCurrSplit();
    cbfs.Cb |= SplitCbfs.Cb;
    cbfs.Cr |= SplitCbfs.Cr;
    {
      for (auto &ptu: cs.tus)
      {
        if (currArea.Cb().contains(ptu->Cb()) || (!ptu->Cb().valid() && currArea.Y().contains(ptu->Y())))
        {
          TU::setCbfAtDepth(*ptu, COMPONENT_Cb, currDepth, SplitCbfs.Cb);
          TU::setCbfAtDepth(*ptu, COMPONENT_Cr, currDepth, SplitCbfs.Cr);
        }
      }
    }
  }

  return cbfs;
}

uint64_t IntraSearch::xFracModeBitsIntra(PredictionUnit &pu, const uint32_t &mode, const ChannelType &chType)
{
  uint32_t orgMode = mode;

  if (!pu.ciipFlag)
  {
    std::swap(orgMode, pu.intraDir[chType]);
  }

  m_CABACEstimator->resetBits();

  if( isLuma( chType ) )
  {
    if (!pu.ciipFlag)
    {
#if SECONDARY_MPM
      setLumaIntraPredIdx(pu);
#endif
      m_CABACEstimator->intra_luma_pred_mode(pu);
    }
  }
  else
  {
    m_CABACEstimator->intra_chroma_pred_mode( pu );
  }

  if ( !pu.ciipFlag )
  {
    std::swap(orgMode, pu.intraDir[chType]);
  }

  return m_CABACEstimator->getEstFracBits();
}

void IntraSearch::sortRdModeListFirstColorSpace(ModeInfo mode, double cost, const BdpcmMode bdpcmMode,
                                                ModeInfo *rdModeList, double *rdCostList, BdpcmMode *bdpcmModeList,
                                                int &candNum)
{
  if (candNum == 0)
  {
    rdModeList[0] = mode;
    rdCostList[0] = cost;
    bdpcmModeList[0] = bdpcmMode;
    candNum++;
    return;
  }

  int insertPos = -1;
  for (int pos = candNum - 1; pos >= 0; pos--)
  {
    if (cost < rdCostList[pos])
    {
      insertPos = pos;
    }
  }

  if (insertPos >= 0)
  {
    for (int i = candNum - 1; i >= insertPos; i--)
    {
      rdModeList[i + 1] = rdModeList[i];
      rdCostList[i + 1] = rdCostList[i];
      bdpcmModeList[i + 1] = bdpcmModeList[i];
    }
    rdModeList[insertPos] = mode;
    rdCostList[insertPos] = cost;
    bdpcmModeList[insertPos] = bdpcmMode;
    candNum++;
  }
  else
  {
    rdModeList[candNum] = mode;
    rdCostList[candNum] = cost;
    bdpcmModeList[candNum] = bdpcmMode;
    candNum++;
  }

  CHECK(candNum > FAST_UDI_MAX_RDMODE_NUM, "exceed intra mode candidate list capacity");

  return;
}

void IntraSearch::invalidateBestRdModeFirstColorSpace()
{
  int numSaveRdClass = 4 * NUM_LFNST_NUM_PER_SET * 2;
  int savedRdModeListSize = FAST_UDI_MAX_RDMODE_NUM;

  for (int i = 0; i < numSaveRdClass; i++)
  {
    m_numSavedRdModeFirstColorSpace[i] = 0;
    for (int j = 0; j < savedRdModeListSize; j++)
    {
      m_savedRdModeFirstColorSpace[i][j] = ModeInfo(false, false, 0, 0);
      m_savedBDPCMModeFirstColorSpace[i][j] = BdpcmMode::NONE;
      m_savedRdCostFirstColorSpace[i][j] = MAX_DOUBLE;
    }
  }
}

template<typename T, size_t N>
void IntraSearch::reduceHadCandList(static_vector<T, N>& candModeList, static_vector<double, N>& candCostList, int& numModesForFullRD, const double thresholdHadCost, const double* mipHadCost, const PredictionUnit &pu, const bool fastMip
#if TMRL
  , const double* tmrlCostList
#endif
#if JVET_AC0105_DIRECTIONAL_PLANAR
  , const double* dirPlanarCostList
#endif
#if TIMDM_OBIC_OPT
  , int addRDO
#endif
)
{
  const int maxCandPerType = numModesForFullRD >> 1;
  static_vector<ModeInfo, FAST_UDI_MAX_RDMODE_NUM> tempRdModeList;
  static_vector<double, FAST_UDI_MAX_RDMODE_NUM> tempCandCostList;
  const double minCost = candCostList[0];
#if !MIP_ENC_OPT
  bool keepOneMip = candModeList.size() > numModesForFullRD;
#endif
  int numConv = 0;
  int numMip = 0;
#if MIP_ENC_OPT
  for (int idx = 0; idx < candModeList.size() - 1; idx++)
#else
  for (int idx = 0; idx < candModeList.size() - (keepOneMip?0:1); idx++)
#endif
  {
    bool addMode = false;
    const ModeInfo& orgMode = candModeList[idx];

    if (!orgMode.mipFlg)
    {
#if JVET_AJ0249_NEURAL_NETWORK_BASED
#if TIMDM_OBIC_OPT
      addMode = numConv < ((pu.cu)->slice->getPnnMode() ? (
#if MIP_ENC_OPT
        6
#else
        4
#endif
        +addRDO) : (
#if MIP_ENC_OPT
          5
#else
          3
#endif
          +addRDO));
#else
      addMode = numConv < ((pu.cu)->slice->getPnnMode() ? 4 : 3);
#endif
#else
#if TIMDM_OBIC_OPT
      addMode = numConv < (
#if MIP_ENC_OPT
          5
#else
          3
#endif
          +addRDO);
#else
      addMode = (numConv < 3);
#endif
#endif
      numConv += addMode ? 1:0;
    }
    else
    {
#if MIP_ENC_OPT
      addMode = ( numMip < maxCandPerType || (candCostList[idx] < thresholdHadCost * minCost) );
#else
      addMode = ( numMip < maxCandPerType || (candCostList[idx] < thresholdHadCost * minCost) || keepOneMip );
      keepOneMip = false;
#endif
      numMip += addMode ? 1:0;
    }
    if( addMode )
    {
      tempRdModeList.push_back(orgMode);
      tempCandCostList.push_back(candCostList[idx]);
    }
  }
#if !MIP_ENC_OPT
  if ((pu.lwidth() > 8 && pu.lheight() > 8))
  {
    // Sort MIP candidates by Hadamard cost
    const int transpOff = MatrixIntraPrediction::getNumModesMip(pu.Y());

    static_vector<uint8_t, FAST_UDI_MAX_RDMODE_NUM> sortedMipModes(0);
    static_vector<double, FAST_UDI_MAX_RDMODE_NUM> sortedMipCost(0);
    for( uint8_t mode : { 0, 1, 2 } )
    {
      uint8_t candMode = mode + uint8_t((mipHadCost[mode + transpOff] < mipHadCost[mode]) ? transpOff : 0);
      updateCandList(candMode, mipHadCost[candMode], sortedMipModes, sortedMipCost, 3);
    }

    // Append MIP mode to RD mode list
    const int modeListSize = int(tempRdModeList.size());
    for (int idx = 0; idx < 3; idx++)
    {
      const bool     isTransposed = (sortedMipModes[idx] >= transpOff ? true : false);
      const uint32_t mipIdx       = (isTransposed ? sortedMipModes[idx] - transpOff : sortedMipModes[idx]);
      const ModeInfo mipMode(true, isTransposed, 0, mipIdx);
      bool alreadyIncluded = false;
      for (int modeListIdx = 0; modeListIdx < modeListSize; modeListIdx++)
      {
        if (tempRdModeList[modeListIdx] == mipMode)
        {
          alreadyIncluded = true;
          break;
        }
      }

      if (!alreadyIncluded)
      {
#if SGPM
        updateCandList(mipMode, sortedMipCost[idx], tempRdModeList, tempCandCostList, tempRdModeList.size() + 1);
#else
        tempRdModeList.push_back(mipMode);
        tempCandCostList.push_back(0);
#endif
        if (fastMip)
        {
          break;
        }
      }
    }
  }
#endif
#if TMRL
  if (pu.lwidth() > 8 && pu.lheight() > 8 && CU::allowTmrl(*pu.cu))
  {
    // Sort TMRL candidates by cost.
    static_vector<uint8_t, FAST_UDI_MAX_RDMODE_NUM> sortedTmrlModes(0);
    static_vector<double, FAST_UDI_MAX_RDMODE_NUM>  sortedTmrlCost(0);
    for (uint8_t tmrlListIdx = 0; tmrlListIdx < MRL_LIST_SIZE; tmrlListIdx++)
    {
      CHECK(tmrlCostList[tmrlListIdx] == MAX_DOUBLE, "tmrlCostList is not filled.");
      updateCandList(tmrlListIdx, tmrlCostList[tmrlListIdx], sortedTmrlModes, sortedTmrlCost, 3);
    }

    // Append TMRL mode to RD mode list
    const int modeListSize = int(tempRdModeList.size());
    for (int idx = 0; idx < 3; idx++)
    {
      const uint8_t  tmrlListIdx = sortedTmrlModes[idx];
      const ModeInfo tmrlMode(false, false, tmrlListIdx + MAX_REF_LINE_IDX, 0);
      bool           alreadyIncluded = false;
      for (int modeListIdx = 0; modeListIdx < modeListSize; modeListIdx++)
      {
        if (tempRdModeList[modeListIdx] == tmrlMode)
        {
          alreadyIncluded = true;
          break;
        }
      }

      if (!alreadyIncluded)
      {
        const auto numRd = tempRdModeList.size() + 1;
        updateCandList(tmrlMode, sortedTmrlCost[idx], tempRdModeList, tempCandCostList, numRd);
        break;
      }
    }
  }
#endif

#if JVET_AC0105_DIRECTIONAL_PLANAR
#if JVET_AJ0249_NEURAL_NETWORK_BASED
#if PDP
  const bool& enablePlanarSort = PU::determinePDPTemp(pu);
#if JVET_AL0125_IMPROVEMENT_ON_MPM
  bool planarDisable = false;
  if (pu.cu->slice->getPnnMode() && IntraPredictionNN::hasPnnPrediction(*pu.cu))
  {
    planarDisable = true;
  }
  if (!(pu.cu)->slice->getPnnMode() && !(enablePlanarSort|| planarDisable))
#else
  if (!(pu.cu)->slice->getPnnMode() && !enablePlanarSort)
#endif
#else
  if (!(pu.cu)->slice->getPnnMode())
#endif
  {
#elif PDP
  const bool& enablePlanarSort = PU::determinePDPTemp(pu);
  if (!enablePlanarSort)
{
#endif
  static_vector<uint8_t, 2> sortedDirPlanarModes(2);
  static_vector<double, 2>  sortedDirPlanarCost(2);

  for (int i = 0; i < 2; i++)
  {
    sortedDirPlanarModes[i] = 0;
    sortedDirPlanarCost[i] = MAX_DOUBLE;
  }

  for (uint8_t idx = 0; idx < 2; idx++)
  {
    CHECK(dirPlanarCostList[idx] == MAX_DOUBLE, "dirPlanarCostList is not filled.");
    updateCandList(idx, dirPlanarCostList[idx], sortedDirPlanarModes, sortedDirPlanarCost, 2);
  }

  const int modeListSize = int(tempRdModeList.size());
  for (int idx = 0; idx < 2; idx++)
  {
    const uint8_t  dirPlanarListIdx = sortedDirPlanarModes[idx];
    const ModeInfo dirPlanarMode(false, false, 0, dirPlanarListIdx == 0 ? PL_HOR_IDX : PL_VER_IDX);
    bool alreadyIncluded = false;
    for (int modeListIdx = 0; modeListIdx < modeListSize; modeListIdx++)
    {
      if (tempRdModeList[modeListIdx] == dirPlanarMode)
      {
        alreadyIncluded = true;
        break;
      }
    }

    if (!alreadyIncluded)
    {
      const auto numRd = tempRdModeList.size() + 1;
      updateCandList(dirPlanarMode, sortedDirPlanarCost[idx], tempRdModeList, tempCandCostList, numRd);
      break;
    }
  }
#if JVET_AJ0249_NEURAL_NETWORK_BASED || PDP
  }
#endif
#endif

  candModeList = tempRdModeList;
  candCostList = tempCandCostList;
  numModesForFullRD = int(candModeList.size());
}

#if SECONDARY_MPM
void IntraSearch::setLumaIntraPredIdx(PredictionUnit& pu)
{
  const int numMPMs = NUM_PRIMARY_MOST_PROBABLE_MODES + NUM_SECONDARY_MOST_PROBABLE_MODES;
  int predIdx = numMPMs;

  for (int idx = 0; idx < numMPMs; idx++)
  {
    if (pu.intraDir[ChannelType::LUMA] == m_intraMPM[idx])
    {
      predIdx = idx;
      break;
    }
  }
  if (predIdx < NUM_PRIMARY_MOST_PROBABLE_MODES)
  {
    pu.mpmFlag = true;
    pu.secondMpmFlag = false;
  }
  else if (predIdx < numMPMs)
  {
    pu.mpmFlag = false;
    pu.secondMpmFlag = true;
  }
  else
  {
    pu.mpmFlag = false;
    pu.secondMpmFlag = false;
    for (int idx = 0; idx < CU::getNumNonMPMs(*pu.cu); idx++)
    {
      if (pu.intraDir[ChannelType::LUMA] == m_intraNonMPM[idx])
      {
        predIdx = idx;
        break;
      }
    }

  }
  pu.intraPredIdx = predIdx;
}
#endif
