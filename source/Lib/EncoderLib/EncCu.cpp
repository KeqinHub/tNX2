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

/** \file     EncCu.cpp
    \brief    Coding Unit (CU) encoder class
*/

#include "EncCu.h"

#include "EncLib.h"
#include "Analyze.h"
#include "AQp.h"

#include "CommonLib/dtrace_codingstruct.h"
#include "CommonLib/Picture.h"
#include "CommonLib/UnitTools.h"
#include "MCTS.h"


#include "CommonLib/dtrace_buffer.h"

#include <stdio.h>
#include <cmath>
#include <algorithm>

//! \ingroup EncoderLib
//! \{

// ====================================================================================================================

#if GPM_BASE_CHANGE
void deriveSadMask(const int splitDir, const int width, const int wIdx, const int hIdx, int& maskStride, int& maskStride2, int& stepX, Pel*& sadMask)
{
  maskStride = 0;
  maskStride2 = 0;
  stepX = 1;

  int16_t angle = g_geoParams[splitDir].angleIdx;
  if (g_angle2mirror[angle] == 2)
  {
    maskStride = -GEO_WEIGHT_MASK_SIZE;
    maskStride2 = -width;
    sadMask = &g_globalGeoEncSADmask[g_angle2mask[g_geoParams[splitDir].angleIdx]]
      [(GEO_WEIGHT_MASK_SIZE - 1 - g_weightOffset[splitDir][hIdx][wIdx][1])
        * GEO_WEIGHT_MASK_SIZE
        + g_weightOffset[splitDir][hIdx][wIdx][0]];
  }
  else if (g_angle2mirror[angle] == 1)
  {
    stepX = -1;
    maskStride2 = width;
    maskStride = GEO_WEIGHT_MASK_SIZE;
    sadMask = &g_globalGeoEncSADmask[g_angle2mask[g_geoParams[splitDir].angleIdx]]
      [g_weightOffset[splitDir][hIdx][wIdx][1] * GEO_WEIGHT_MASK_SIZE
        + (GEO_WEIGHT_MASK_SIZE - 1 - g_weightOffset[splitDir][hIdx][wIdx][0])];
  }
  else
  {
    maskStride = GEO_WEIGHT_MASK_SIZE;
    maskStride2 = -width;
    sadMask = &g_globalGeoEncSADmask[g_angle2mask[g_geoParams[splitDir].angleIdx]]
      [g_weightOffset[splitDir][hIdx][wIdx][1] * GEO_WEIGHT_MASK_SIZE
        + g_weightOffset[splitDir][hIdx][wIdx][0]];
  }
}
#else
const MergeIdxPair EncCu::m_geoModeTest[GEO_MAX_NUM_CANDS] = {
  MergeIdxPair{ 0, 1 }, MergeIdxPair{ 1, 0 }, MergeIdxPair{ 0, 2 }, MergeIdxPair{ 1, 2 }, MergeIdxPair{ 2, 0 },
  MergeIdxPair{ 2, 1 }, MergeIdxPair{ 0, 3 }, MergeIdxPair{ 1, 3 }, MergeIdxPair{ 2, 3 }, MergeIdxPair{ 3, 0 },
  MergeIdxPair{ 3, 1 }, MergeIdxPair{ 3, 2 }, MergeIdxPair{ 0, 4 }, MergeIdxPair{ 1, 4 }, MergeIdxPair{ 2, 4 },
  MergeIdxPair{ 3, 4 }, MergeIdxPair{ 4, 0 }, MergeIdxPair{ 4, 1 }, MergeIdxPair{ 4, 2 }, MergeIdxPair{ 4, 3 },
  MergeIdxPair{ 0, 5 }, MergeIdxPair{ 1, 5 }, MergeIdxPair{ 2, 5 }, MergeIdxPair{ 3, 5 }, MergeIdxPair{ 4, 5 },
  MergeIdxPair{ 5, 0 }, MergeIdxPair{ 5, 1 }, MergeIdxPair{ 5, 2 }, MergeIdxPair{ 5, 3 }, MergeIdxPair{ 5, 4 }
};
#endif

EncCu::EncCu()
{
#if GPM_EXTENSION
  m_gpmSecondPass = false;
#endif
}

void EncCu::create( EncCfg* encCfg )
{
#if JVET_V0094_AF0112_BILATERAL_FILTER
  m_bilateralFilter = new BilateralFilter();
  m_bilateralFilter->create();
#if JVET_AJ0237_INTERNAL_12BIT
  m_bilateralFilter->setInternalBitDepth(encCfg->getBitDepth(ChannelType::LUMA));
#endif
#endif
  unsigned      uiMaxWidth    = encCfg->getMaxCUWidth();
  unsigned      uiMaxHeight   = encCfg->getMaxCUHeight();
  ChromaFormat  chromaFormat  = encCfg->getChromaFormatIdc();

  unsigned      numWidths     = gp_sizeIdxInfo->numWidths();
  unsigned      numHeights    = gp_sizeIdxInfo->numHeights();
  m_pTempCS = new CodingStructure**  [numWidths];
  m_pBestCS = new CodingStructure**  [numWidths];
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  m_pTempCS2 = new CodingStructure** [numWidths];
  m_pBestCS2 = new CodingStructure** [numWidths];
#endif
#if ENABLE_OBMC
  m_tempWoOBMCBuffer.create(UnitArea(chromaFormat, Area(0, 0, uiMaxWidth, uiMaxHeight)));
#endif
#if INTER_LIC
  m_pTempCSLIC = new CodingStructure**[numWidths];
  m_predBeforeLicBuffer.create(UnitArea(chromaFormat, Area(0, 0, uiMaxWidth, uiMaxHeight)));
#endif
  m_pelUnitBufPool.initPelUnitBufPool(chromaFormat, uiMaxWidth, uiMaxHeight);
  m_mergeItemList.init(encCfg->getMaxMergeRdCandNumTotal(), chromaFormat, uiMaxWidth, uiMaxHeight);
  for( unsigned w = 0; w < numWidths; w++ )
  {
    m_pTempCS[w] = new CodingStructure*  [numHeights];
    m_pBestCS[w] = new CodingStructure*  [numHeights];
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    m_pTempCS2[w] = new CodingStructure* [numHeights];
    m_pBestCS2[w] = new CodingStructure* [numHeights];
#endif
#if INTER_LIC
    m_pTempCSLIC[w] = new CodingStructure*[numHeights];
#endif
    for( unsigned h = 0; h < numHeights; h++ )
    {
      unsigned width  = gp_sizeIdxInfo->sizeFrom( w );
      unsigned height = gp_sizeIdxInfo->sizeFrom( h );

      if( gp_sizeIdxInfo->isCuSize( width ) && gp_sizeIdxInfo->isCuSize( height ) 
        && width <= uiMaxWidth && height <= uiMaxHeight)
      {
        m_pTempCS[w][h] = new CodingStructure(m_unitPool);
        m_pBestCS[w][h] = new CodingStructure(m_unitPool);

        m_pTempCS[w][h]->create(chromaFormat, Area(0, 0, width, height), false, (bool)encCfg->getPLTMode());
        m_pBestCS[w][h]->create(chromaFormat, Area(0, 0, width, height), false, (bool)encCfg->getPLTMode());

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
        m_pTempCS2[w][h] = new CodingStructure(m_unitPool);
        m_pBestCS2[w][h] = new CodingStructure(m_unitPool);

        m_pTempCS2[w][h]->create(chromaFormat, Area(0, 0, width, height), false, (bool)encCfg->getPLTMode());
        m_pBestCS2[w][h]->create(chromaFormat, Area(0, 0, width, height), false, (bool)encCfg->getPLTMode());
#endif

#if INTER_LIC
        m_pTempCSLIC[w][h] = new CodingStructure(m_unitPool);
        m_pTempCSLIC[w][h]->create(chromaFormat, Area(0, 0, width, height), false, (bool)encCfg->getPLTMode());
#endif
      }
      else
      {
        m_pTempCS[w][h] = nullptr;
        m_pBestCS[w][h] = nullptr;
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
        m_pTempCS2[w][h] = nullptr;
        m_pBestCS2[w][h] = nullptr;
#endif
#if INTER_LIC
        m_pTempCSLIC[w][h] = nullptr;
#endif
      }
    }
  }

#if GPM_EXTENSION
  for (unsigned ui = 0; ui < GEO_MAX_NUM_UNI_CANDS; ui++)
  {
    for (unsigned vi = 0; vi < GPM_EXT_MMVD_MAX_REFINE_NUM; vi++)
    {
      m_acGeoMMVDBuffer[ui][vi].create(chromaFormat, Area(0, 0, uiMaxWidth, uiMaxHeight));
#if !ENABLE_OBMC
      m_acGeoMMVDTmpBuffer[ui][vi].create(chromaFormat, Area(0, 0, uiMaxWidth, uiMaxHeight));
#endif
    }
  }
#endif

#if GPM_BASE_CHANGE || MULTI_HYP_PRED
  for (unsigned ui = 0; ui < GEO_MAX_TRY_WEIGHTED_SAD; ui++)
  {
    m_acGeoBlendedBuffer[ui].create(chromaFormat, Area(0, 0, uiMaxWidth, uiMaxHeight));
  }
#endif

#if ENABLE_OBMC
  m_pTempCUWoOBMC = nullptr;
  m_pPredBufWoOBMC = nullptr;

  if (encCfg->getUseOBMC())
  {
    m_pTempCUWoOBMC = new CodingStructure**[numWidths];
    m_pPredBufWoOBMC = new PelStorage*[numWidths];

    for (unsigned w = 0; w < numWidths; w++)
    {
      m_pTempCUWoOBMC[w] = new CodingStructure*[numHeights];
      m_pPredBufWoOBMC[w] = new PelStorage[numHeights];

      for (unsigned h = 0; h < numHeights; h++)
      {
        uint32_t width = gp_sizeIdxInfo->sizeFrom(w);
        uint32_t height = gp_sizeIdxInfo->sizeFrom(h);

        if (gp_sizeIdxInfo->isCuSize(width) && gp_sizeIdxInfo->isCuSize(height)
          && width <= uiMaxWidth && height <= uiMaxHeight)
        {
          m_pTempCUWoOBMC[w][h] = new CodingStructure(m_unitPool);
          m_pTempCUWoOBMC[w][h]->create(chromaFormat, Area(0, 0, width, height), false, false);
          m_pPredBufWoOBMC[w][h].create(UnitArea(chromaFormat, Area(0, 0, width, height)));
        }
        else
        {
          m_pTempCUWoOBMC[w][h] = nullptr;
        }
      }
    }
  }
#endif
  m_cuChromaQpOffsetIdxPlus1 = 0;

  unsigned maxDepth = numWidths + numHeights;

  m_modeCtrl = new EncModeCtrlMTnoRQT();

  m_modeCtrl->create( *encCfg );
#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_GPM || MULTI_HYP_PRED
  for (unsigned ui = 0; ui < GEO_NUM_RDO_BUFFER; ui++)
  {
    m_acMergeBuffer[ui].create( chromaFormat, Area( 0, 0, uiMaxWidth, uiMaxHeight ) );
  }
#endif

#if JVET_AA0061_IBC_MBVD
  for (unsigned ui = 0; ui < IBC_MBVD_BASE_NUM * IBC_MBVD_SIZE_ENC; ui++)
  {
    m_acMbvdBuffer[ui].create(chromaFormat, Area(0, 0, uiMaxWidth, uiMaxHeight));
  }
  for (unsigned ui = 0; ui < IBC_MBVD_BASE_NUM; ui++)
  {
    m_acMergeTmpBuffer[ui].create(chromaFormat, Area(0, 0, uiMaxWidth, uiMaxHeight));
  }
#endif
  m_ctxBuffer.resize(maxDepth);
  m_CurrCtx = 0;
}


void EncCu::destroy()
{
  unsigned numWidths  = gp_sizeIdxInfo->numWidths();
  unsigned numHeights = gp_sizeIdxInfo->numHeights();
#if JVET_V0094_AF0112_BILATERAL_FILTER
  m_bilateralFilter->destroy();
  delete m_bilateralFilter;
#endif
#if ENABLE_OBMC
  m_tempWoOBMCBuffer.destroy();
#endif
  for( unsigned w = 0; w < numWidths; w++ )
  {
    for( unsigned h = 0; h < numHeights; h++ )
    {
      if (m_pBestCS[w][h])
      {
        m_pBestCS[w][h]->destroy();
      }
      if (m_pTempCS[w][h])
      {
        m_pTempCS[w][h]->destroy();
      }

      delete m_pBestCS[w][h];
      delete m_pTempCS[w][h];

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      if (m_pBestCS2[w][h])
      {
        m_pBestCS2[w][h]->destroy();
      }
      if (m_pTempCS2[w][h])
      {
        m_pTempCS2[w][h]->destroy();
      }

      delete m_pBestCS2[w][h];
      delete m_pTempCS2[w][h];
#endif
#if INTER_LIC
      if (m_pTempCSLIC[w][h])
      {
        m_pTempCSLIC[w][h]->destroy();
      }
      delete m_pTempCSLIC[w][h];
      m_predBeforeLicBuffer.destroy();
#endif
    }

    delete[] m_pTempCS[w];
    delete[] m_pBestCS[w];
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    delete[] m_pTempCS2[w];
    delete[] m_pBestCS2[w];
#endif
#if INTER_LIC
    delete[] m_pTempCSLIC[w];
#endif
  }

  delete[] m_pBestCS; m_pBestCS = nullptr;
  delete[] m_pTempCS; m_pTempCS = nullptr;
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  delete[] m_pBestCS2; m_pBestCS2 = nullptr;
  delete[] m_pTempCS2; m_pTempCS2 = nullptr;
#endif

#if GPM_EXTENSION
  for (unsigned ui = 0; ui < GEO_MAX_NUM_UNI_CANDS; ui++)
  {
    for (unsigned vi = 0; vi < GPM_EXT_MMVD_MAX_REFINE_NUM; vi++)
    {
      m_acGeoMMVDBuffer[ui][vi].destroy();
#if !ENABLE_OBMC
      m_acGeoMMVDTmpBuffer[ui][vi].destroy();
#endif
    }
  }
#endif

#if GPM_BASE_CHANGE  || MULTI_HYP_PRED
  for (unsigned ui = 0; ui < GEO_MAX_TRY_WEIGHTED_SAD; ui++)
  {
    m_acGeoBlendedBuffer[ui].destroy();
  }
#endif

#if ENABLE_OBMC
  if (m_pTempCUWoOBMC)
  {
    for (unsigned w = 0; w < numWidths; w++)
    {
      for (unsigned h = 0; h < numHeights; h++)
      {
        if( gp_sizeIdxInfo->isCuSize( gp_sizeIdxInfo->sizeFrom( w ) ) && gp_sizeIdxInfo->isCuSize( gp_sizeIdxInfo->sizeFrom( h ) )
          && gp_sizeIdxInfo->sizeFrom(w) <= m_pcEncCfg->getMaxCUWidth() && gp_sizeIdxInfo->sizeFrom(h) <= m_pcEncCfg->getMaxCUHeight())
        {
          m_pTempCUWoOBMC[w][h]->destroy();
          delete m_pTempCUWoOBMC[w][h];

          m_pPredBufWoOBMC[w][h].destroy();
        }
      }
      delete[] m_pTempCUWoOBMC[w];
      delete[] m_pPredBufWoOBMC[w];
    }

    delete[] m_pTempCUWoOBMC;
    m_pTempCUWoOBMC = nullptr;

    delete[] m_pPredBufWoOBMC;
    m_pPredBufWoOBMC = nullptr;
  }
#endif
#if INTER_LIC
  delete[] m_pTempCSLIC; m_pTempCSLIC = nullptr;
#endif
#if REUSE_CU_RESULTS
  if (m_tmpStorageCtu)
  {
    m_tmpStorageCtu->destroy();
    delete m_tmpStorageCtu;
    m_tmpStorageCtu = nullptr;
  }
#endif

#if REUSE_CU_RESULTS
  m_modeCtrl->destroy();
#endif
  delete m_modeCtrl;
  m_modeCtrl = nullptr;

#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_GPM || MULTI_HYP_PRED
  for (unsigned ui = 0; ui < GEO_NUM_RDO_BUFFER; ui++)
  {
    m_acMergeBuffer[ui].destroy();
  }
#endif
#if JVET_AA0061_IBC_MBVD
  for (unsigned ui = 0; ui < IBC_MBVD_BASE_NUM * IBC_MBVD_SIZE_ENC; ui++)
  {
    m_acMbvdBuffer[ui].destroy();
  }
  for (unsigned ui = 0; ui < IBC_MBVD_BASE_NUM; ui++)
  {
    m_acMergeTmpBuffer[ui].destroy();
  }
#endif
}

EncCu::~EncCu()
{
}

/** \param    pcEncLib      pointer of encoder class
 */
void EncCu::init( EncLib* pcEncLib, const SPS& sps )
{
  m_pcEncCfg           = pcEncLib;
  m_pcIntraSearch      = pcEncLib->getIntraSearch();
  m_pcInterSearch      = pcEncLib->getInterSearch();
  m_pcTrQuant          = pcEncLib->getTrQuant();
  m_pcRdCost           = pcEncLib->getRdCost ();
  m_CABACEstimator     = pcEncLib->getCABACEncoder()->getCABACEstimator( &sps );
  m_CABACEstimator->setEncCu(this);
  m_ctxPool            = pcEncLib->getCtxCache();
  m_pcRateCtrl         = pcEncLib->getRateCtrl();
  m_pcSliceEncoder     = pcEncLib->getSliceEncoder();
  m_deblockingFilter   = pcEncLib->getDeblockingFilter();

#if GPM_EXTENSION
  const int sourceWidth  = m_pcEncCfg->getSourceWidth();
  const int sourceHeight = m_pcEncCfg->getSourceHeight();
  m_fastGpmMmvdSearch = (((m_pcEncCfg->getIntraPeriod() > 0) && ((sourceWidth * sourceHeight) <= (1920 * 1080))) || ((m_pcEncCfg->getIntraPeriod() < 0) && ((sourceWidth * sourceHeight) >= (1280 * 720)))) && !m_pcEncCfg->getIBCMode();
  m_maxNumGpmDir4MMVD = ((m_pcEncCfg->getIntraPeriod() < 0) ? 50 : (m_fastGpmMmvdSearch ? 36 : 64));
#endif

#if GPM_BASE_CHANGE
  m_numCandPerPar = GEO_ENC_MAX_CAND_PER_PART;

  int numGpmCand = m_pcEncCfg->getMaxNumGeoCand();

#if GPM_EXTENSION
  numGpmCand += GEO_MAX_NUM_INTRA_CANDS;
  numGpmCand += m_pcEncCfg->getMaxNumGpmAffCand();
#endif
#if JVET_AC0112_IBC_GPM
  if (numGpmCand < IBC_GPM_MAX_NUM_UNI_CANDS + IBC_GPM_MAX_NUM_INTRA_CANDS)
  {
    numGpmCand = IBC_GPM_MAX_NUM_UNI_CANDS + IBC_GPM_MAX_NUM_INTRA_CANDS;
  }
#endif

#if GPM_EXTENSION
  m_geoCostList.init( numGpmCand, GPM_EXT_MMVD_MAX_REFINE_NUM );
#else
  m_geoCostList.init( numGpmCand, 0);
#endif
#else
#if JVET_AC0112_IBC_GPM
  int numGpmCand = IBC_GPM_MAX_NUM_UNI_CANDS + IBC_GPM_MAX_NUM_INTRA_CANDS;
  m_geoCostList.init(numGpmCand);
#else
  m_geoCostList.init(m_pcEncCfg->getMaxNumGeoCand());
#endif
#endif
  m_AFFBestSATDCost = MAX_DOUBLE;

  DecCu::init( m_pcTrQuant, m_pcIntraSearch, m_pcInterSearch );

  m_modeCtrl->init( m_pcEncCfg, m_pcRateCtrl, m_pcRdCost );
  m_modeCtrl->setBIMQPMap( m_pcEncCfg->getAdaptQPmap() );

  m_pcInterSearch->setModeCtrl( m_modeCtrl );
  m_modeCtrl->setInterSearch(m_pcInterSearch);
  m_pcIntraSearch->setModeCtrl( m_modeCtrl );

  m_pcGOPEncoder = pcEncLib->getGOPEncoder();
  m_pcGOPEncoder->setModeCtrl( m_modeCtrl );

#if GPM_EXTENSION
  for (int i = 0; i < GEO_MAX_NUM_UNI_CANDS; i++)
  {
    m_mvBufEncBDOF4GPM[i] = &(m_mvBufBDOF4GPM[i][0]);
  }
#endif
}

// ====================================================================================================================
// Public member functions
// ====================================================================================================================

void EncCu::compressCtu(CodingStructure &cs, const UnitArea &area, const unsigned ctuRsAddr,
                        const EnumArray<int, ChannelType> &prevQP, const EnumArray<int, ChannelType> &currQP)
{
  m_modeCtrl->initCTUEncoding( *cs.slice );
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  cs.treeType = TREE_D;
#endif

  cs.slice->m_mapPltCost[0].clear();
  cs.slice->m_mapPltCost[1].clear();
  // init the partitioning manager
  QTBTPartitioner partitioner;
  partitioner.initCtu(area, ChannelType::LUMA, *cs.slice);
  if (m_pcEncCfg->getIBCMode())
  {
    if (area.lx() == 0 && area.ly() == 0)
    {
      m_pcInterSearch->resetIbcSearch();
    }
    m_pcInterSearch->resetCtuRecord();
    m_ctuIbcSearchRangeX = m_pcEncCfg->getIBCLocalSearchRangeX();
    m_ctuIbcSearchRangeY = m_pcEncCfg->getIBCLocalSearchRangeY();
  }
  if (m_pcEncCfg->getIBCMode() && m_pcEncCfg->getIBCHashSearch() && (m_pcEncCfg->getIBCFastMethod() & IBC_FAST_METHOD_ADAPTIVE_SEARCHRANGE))
  {
    const int hashHitRatio = m_ibcHashMap.getHashHitRatio(area.Y()); // in percent
    if (hashHitRatio < 5) // 5%
    {
      m_ctuIbcSearchRangeX >>= 1;
      m_ctuIbcSearchRangeY >>= 1;
    }
    if (cs.slice->getNumRefIdx(REF_PIC_LIST_0) > 0)
    {
      m_ctuIbcSearchRangeX >>= 1;
      m_ctuIbcSearchRangeY >>= 1;
    }
  }
  // init current context pointer
  m_CurrCtx = m_ctxBuffer.data();

  CodingStructure *tempCS = m_pTempCS[gp_sizeIdxInfo->idxFrom( area.lumaSize().width )][gp_sizeIdxInfo->idxFrom( area.lumaSize().height )];
  CodingStructure *bestCS = m_pBestCS[gp_sizeIdxInfo->idxFrom( area.lumaSize().width )][gp_sizeIdxInfo->idxFrom( area.lumaSize().height )];

  cs.initSubStructure(*tempCS, partitioner.chType, partitioner.currArea(), false);
  cs.initSubStructure(*bestCS, partitioner.chType, partitioner.currArea(), false);
  tempCS->currQP[ChannelType::LUMA] = bestCS->currQP[ChannelType::LUMA] = tempCS->baseQP = bestCS->baseQP =
    currQP[ChannelType::LUMA];
  tempCS->prevQP[ChannelType::LUMA] = bestCS->prevQP[ChannelType::LUMA] = prevQP[ChannelType::LUMA];

#if FAST_AFFINE_ME
  tempCS->isParCUSkip = false;
  bestCS->isParCUSkip = false;
#endif

  xCompressCU(tempCS, bestCS, partitioner);
  cs.slice->m_mapPltCost[0].clear();
  cs.slice->m_mapPltCost[1].clear();
  // all signals were already copied during compression if the CTU was split - at this point only the structures are copied to the top level CS
  const bool copyUnsplitCTUSignals = bestCS->cus.size() == 1;
  cs.useSubStructure(*bestCS, partitioner.chType, CS::getArea(*bestCS, area, partitioner.chType), copyUnsplitCTUSignals,
                     false, false, copyUnsplitCTUSignals, true);

  if (CS::isDualITree (cs) && isChromaEnabled (cs.pcv->chrFormat))
  {
    m_CABACEstimator->getCtx() = m_CurrCtx->start;

    partitioner.initCtu(area, ChannelType::CHROMA, *cs.slice);

    cs.initSubStructure(*tempCS, partitioner.chType, partitioner.currArea(), false);
    cs.initSubStructure(*bestCS, partitioner.chType, partitioner.currArea(), false);
    tempCS->currQP[ChannelType::CHROMA] = bestCS->currQP[ChannelType::CHROMA] = tempCS->baseQP = bestCS->baseQP =
      currQP[ChannelType::CHROMA];
    tempCS->prevQP[ChannelType::CHROMA] = bestCS->prevQP[ChannelType::CHROMA] = prevQP[ChannelType::CHROMA];

    xCompressCU(tempCS, bestCS, partitioner);

    const bool copyUnsplitCTUSignals = bestCS->cus.size() == 1;
    cs.useSubStructure(*bestCS, partitioner.chType, CS::getArea(*bestCS, area, partitioner.chType),
                       copyUnsplitCTUSignals, false, false, copyUnsplitCTUSignals, true);
  }

  if (m_pcEncCfg->getUseRateCtrl())
  {
    (m_pcRateCtrl->getRCPic()->getLCU(ctuRsAddr)).m_actualMSE = (double)bestCS->dist / (double)m_pcRateCtrl->getRCPic()->getLCU(ctuRsAddr).m_numberOfPixel;
  }
  // reset context states and uninit context pointer
  m_CABACEstimator->getCtx() = m_CurrCtx->start;
  m_CurrCtx                  = 0;


  // Ensure that a coding was found
  // Selected mode's RD-cost must be not MAX_DOUBLE.
  CHECK( bestCS->cus.empty()                                   , "No possible encoding found" );
  CHECK( bestCS->cus[0]->predMode == NUMBER_OF_PREDICTION_MODES, "No possible encoding found" );
  CHECK( bestCS->cost             == MAX_DOUBLE                , "No possible encoding found" );
}

// ====================================================================================================================
// Protected member functions
// ====================================================================================================================

static int xCalcHADs8x8_ISlice(const Pel *piOrg, const ptrdiff_t strideOrg)
{
  int k, i, j, jj;
  int diff[64], m1[8][8], m2[8][8], m3[8][8], iSumHad = 0;

  for (k = 0; k < 64; k += 8)
  {
    diff[k + 0] = piOrg[0];
    diff[k + 1] = piOrg[1];
    diff[k + 2] = piOrg[2];
    diff[k + 3] = piOrg[3];
    diff[k + 4] = piOrg[4];
    diff[k + 5] = piOrg[5];
    diff[k + 6] = piOrg[6];
    diff[k + 7] = piOrg[7];

    piOrg += strideOrg;
  }

  //horizontal
  for (j = 0; j < 8; j++)
  {
    jj = j << 3;
    m2[j][0] = diff[jj    ] + diff[jj + 4];
    m2[j][1] = diff[jj + 1] + diff[jj + 5];
    m2[j][2] = diff[jj + 2] + diff[jj + 6];
    m2[j][3] = diff[jj + 3] + diff[jj + 7];
    m2[j][4] = diff[jj    ] - diff[jj + 4];
    m2[j][5] = diff[jj + 1] - diff[jj + 5];
    m2[j][6] = diff[jj + 2] - diff[jj + 6];
    m2[j][7] = diff[jj + 3] - diff[jj + 7];

    m1[j][0] = m2[j][0] + m2[j][2];
    m1[j][1] = m2[j][1] + m2[j][3];
    m1[j][2] = m2[j][0] - m2[j][2];
    m1[j][3] = m2[j][1] - m2[j][3];
    m1[j][4] = m2[j][4] + m2[j][6];
    m1[j][5] = m2[j][5] + m2[j][7];
    m1[j][6] = m2[j][4] - m2[j][6];
    m1[j][7] = m2[j][5] - m2[j][7];

    m2[j][0] = m1[j][0] + m1[j][1];
    m2[j][1] = m1[j][0] - m1[j][1];
    m2[j][2] = m1[j][2] + m1[j][3];
    m2[j][3] = m1[j][2] - m1[j][3];
    m2[j][4] = m1[j][4] + m1[j][5];
    m2[j][5] = m1[j][4] - m1[j][5];
    m2[j][6] = m1[j][6] + m1[j][7];
    m2[j][7] = m1[j][6] - m1[j][7];
  }

  //vertical
  for (i = 0; i < 8; i++)
  {
    m3[0][i] = m2[0][i] + m2[4][i];
    m3[1][i] = m2[1][i] + m2[5][i];
    m3[2][i] = m2[2][i] + m2[6][i];
    m3[3][i] = m2[3][i] + m2[7][i];
    m3[4][i] = m2[0][i] - m2[4][i];
    m3[5][i] = m2[1][i] - m2[5][i];
    m3[6][i] = m2[2][i] - m2[6][i];
    m3[7][i] = m2[3][i] - m2[7][i];

    m1[0][i] = m3[0][i] + m3[2][i];
    m1[1][i] = m3[1][i] + m3[3][i];
    m1[2][i] = m3[0][i] - m3[2][i];
    m1[3][i] = m3[1][i] - m3[3][i];
    m1[4][i] = m3[4][i] + m3[6][i];
    m1[5][i] = m3[5][i] + m3[7][i];
    m1[6][i] = m3[4][i] - m3[6][i];
    m1[7][i] = m3[5][i] - m3[7][i];

    m2[0][i] = m1[0][i] + m1[1][i];
    m2[1][i] = m1[0][i] - m1[1][i];
    m2[2][i] = m1[2][i] + m1[3][i];
    m2[3][i] = m1[2][i] - m1[3][i];
    m2[4][i] = m1[4][i] + m1[5][i];
    m2[5][i] = m1[4][i] - m1[5][i];
    m2[6][i] = m1[6][i] + m1[7][i];
    m2[7][i] = m1[6][i] - m1[7][i];
  }

  for (i = 0; i < 8; i++)
  {
    for (j = 0; j < 8; j++)
    {
      iSumHad += abs(m2[i][j]);
    }
  }
  iSumHad -= abs(m2[0][0]);
  iSumHad = (iSumHad + 2) >> 2;
  return(iSumHad);
}

#if JVET_AI0087_BTCUS_RESTRICTION
bool EncCu::isLumaNonBoundaryCu(const Partitioner &partitioner, SizeType picWidth, SizeType picHeight)
{
  bool validCU = false;
  if (isLuma(partitioner.chType))
  {
    int maxWidthHeight = std::max(partitioner.currArea().lwidth(), partitioner.currArea().lheight()) - 1;
    if ((partitioner.currArea().Y().x + maxWidthHeight < picWidth)
      && (partitioner.currArea().Y().y + maxWidthHeight < picHeight))
    {
      validCU = true;
    }
  }
  return validCU;
}
bool EncCu::xStoreRDcostandPredMode(CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &partitioner, const EncTestMode &encTestMode, double lastModeBestCost)
{
  if (EncCu::isLumaNonBoundaryCu(partitioner, bestCS->picture->lwidth(), bestCS->picture->lheight()))
  {
    bool PrevbestCostisChangedtoNewBestCost = (lastModeBestCost != bestCS->cost);
    if ((partitioner.currBtDepth == 1) && (partitioner.currPartIdx() == 0) && PrevbestCostisChangedtoNewBestCost)
    {
      if (partitioner.currPartLevel().split == CU_HORZ_SPLIT
        || partitioner.currPartLevel().split == CU_VERT_SPLIT)   // BTH or BTV Case
      {
        if (partitioner.currPartLevel().split == CU_HORZ_SPLIT)
        {
          if (partitioner.currArea().lwidth() == 128)
          {
            bestCS->btFirstPartDecs[0] = encTestMode.type == ETM_SPLIT_BT_H
              ? CU_HORZ_SPLIT
              : (encTestMode.type == ETM_SPLIT_BT_V ? CU_VERT_SPLIT : 0);
            tempCS->btFirstPartDecs[0] = encTestMode.type == ETM_SPLIT_BT_H
              ? CU_HORZ_SPLIT
              : (encTestMode.type == ETM_SPLIT_BT_V ? CU_VERT_SPLIT : 0);
          }
          else if (partitioner.currArea().lwidth() == 64)
          {
            bestCS->btFirstPartDecs[1] = encTestMode.type == ETM_SPLIT_BT_H
              ? CU_HORZ_SPLIT
              : (encTestMode.type == ETM_SPLIT_BT_V ? CU_VERT_SPLIT : 0);
            tempCS->btFirstPartDecs[1] = encTestMode.type == ETM_SPLIT_BT_H
              ? CU_HORZ_SPLIT
              : (encTestMode.type == ETM_SPLIT_BT_V ? CU_VERT_SPLIT : 0);
          }
          else if (partitioner.currArea().lwidth() == 32)
          {
            bestCS->btFirstPartDecs[2] = encTestMode.type == ETM_SPLIT_BT_H
              ? CU_HORZ_SPLIT
              : (encTestMode.type == ETM_SPLIT_BT_V ? CU_VERT_SPLIT : 0);
            tempCS->btFirstPartDecs[2] = encTestMode.type == ETM_SPLIT_BT_H
              ? CU_HORZ_SPLIT
              : (encTestMode.type == ETM_SPLIT_BT_V ? CU_VERT_SPLIT : 0);
          }
          else if (partitioner.currArea().lwidth() == 16)
          {
            bestCS->btFirstPartDecs[3] = encTestMode.type == ETM_SPLIT_BT_H
              ? CU_HORZ_SPLIT
              : (encTestMode.type == ETM_SPLIT_BT_V ? CU_VERT_SPLIT : 0);
            tempCS->btFirstPartDecs[3] = encTestMode.type == ETM_SPLIT_BT_H
              ? CU_HORZ_SPLIT
              : (encTestMode.type == ETM_SPLIT_BT_V ? CU_VERT_SPLIT : 0);
          }
        }
        else
        {
          if (partitioner.currArea().lheight() == 128)
          {
            bestCS->btFirstPartDecs[0] = encTestMode.type == ETM_SPLIT_BT_H
              ? CU_HORZ_SPLIT
              : (encTestMode.type == ETM_SPLIT_BT_V ? CU_VERT_SPLIT : 0);
            tempCS->btFirstPartDecs[0] = encTestMode.type == ETM_SPLIT_BT_H
              ? CU_HORZ_SPLIT
              : (encTestMode.type == ETM_SPLIT_BT_V ? CU_VERT_SPLIT : 0);
          }
          else if (partitioner.currArea().lheight() == 64)
          {
            bestCS->btFirstPartDecs[1] = encTestMode.type == ETM_SPLIT_BT_H
              ? CU_HORZ_SPLIT
              : (encTestMode.type == ETM_SPLIT_BT_V ? CU_VERT_SPLIT : 0);
            tempCS->btFirstPartDecs[1] = encTestMode.type == ETM_SPLIT_BT_H
              ? CU_HORZ_SPLIT
              : (encTestMode.type == ETM_SPLIT_BT_V ? CU_VERT_SPLIT : 0);
          }
          else if (partitioner.currArea().lheight() == 32)
          {
            bestCS->btFirstPartDecs[2] = encTestMode.type == ETM_SPLIT_BT_H
              ? CU_HORZ_SPLIT
              : (encTestMode.type == ETM_SPLIT_BT_V ? CU_VERT_SPLIT : 0);
            tempCS->btFirstPartDecs[2] = encTestMode.type == ETM_SPLIT_BT_H
              ? CU_HORZ_SPLIT
              : (encTestMode.type == ETM_SPLIT_BT_V ? CU_VERT_SPLIT : 0);
          }
          else if (partitioner.currArea().lheight() == 16)
          {
            bestCS->btFirstPartDecs[3] = encTestMode.type == ETM_SPLIT_BT_H
              ? CU_HORZ_SPLIT
              : (encTestMode.type == ETM_SPLIT_BT_V ? CU_VERT_SPLIT : 0);
            tempCS->btFirstPartDecs[3] = encTestMode.type == ETM_SPLIT_BT_H
              ? CU_HORZ_SPLIT
              : (encTestMode.type == ETM_SPLIT_BT_V ? CU_VERT_SPLIT : 0);
          }
        }
      }
    }
  }

  return true;
}
#endif

#if JVET_AJ0226_MTT_SKIP
void EncCu::xStoreMttSplitFlagCabacBits(CodingStructure*& tempCS, Partitioner& partitioner, int mttSplitFlagCabacBits)
{
  m_CABACEstimator->getCtx() = SubCtx(Ctx::ctxPartition, m_CurrCtx->start);
  // TTH Split flag CABAC bits
  m_CABACEstimator->resetBits();
#if JVET_AI0087_BTCUS_RESTRICTION
  m_CABACEstimator->split_cu_mode(PartSplit::CU_TRIH_SPLIT, *tempCS, partitioner, 0);
#else
  m_CABACEstimator->split_cu_mode(PartSplit::CU_TRIH_SPLIT, *tempCS, partitioner);
#endif

  if (partitioner.currArea().lheight() == 256)
  {
    m_modeCtrl->setTthCabacBits(mttSplitFlagCabacBits + (int)m_CABACEstimator->getEstFracBits(), 0);
  }
  else if (partitioner.currArea().lheight() == 128)
  {
    m_modeCtrl->setTthCabacBits(mttSplitFlagCabacBits + (int)m_CABACEstimator->getEstFracBits(), 1);
  }
  else if (partitioner.currArea().lheight() == 64)
  {
    m_modeCtrl->setTthCabacBits(mttSplitFlagCabacBits + (int)m_CABACEstimator->getEstFracBits(), 2);
  }
  else if (partitioner.currArea().lheight() == 32)
  {
    m_modeCtrl->setTthCabacBits(mttSplitFlagCabacBits + (int)m_CABACEstimator->getEstFracBits(), 3);
  }

  m_CABACEstimator->getCtx() = SubCtx(Ctx::ctxPartition, m_CurrCtx->start);

  // TTV Split flag CABAC bits
  m_CABACEstimator->resetBits();
#if JVET_AI0087_BTCUS_RESTRICTION
  m_CABACEstimator->split_cu_mode(PartSplit::CU_TRIV_SPLIT, *tempCS, partitioner, 0);
#else
  m_CABACEstimator->split_cu_mode(PartSplit::CU_TRIV_SPLIT, *tempCS, partitioner);
#endif
  if (partitioner.currArea().lheight() == 256)
  {
    m_modeCtrl->setTtvCabacBits(mttSplitFlagCabacBits + (int)m_CABACEstimator->getEstFracBits(), 0);
  }
  else if (partitioner.currArea().lheight() == 128)
  {
    m_modeCtrl->setTtvCabacBits(mttSplitFlagCabacBits + (int)m_CABACEstimator->getEstFracBits(), 1);
  }
  else if (partitioner.currArea().lheight() == 64)
  {
    m_modeCtrl->setTtvCabacBits(mttSplitFlagCabacBits + (int)m_CABACEstimator->getEstFracBits(), 2);
  }
  else if (partitioner.currArea().lheight() == 32)
  {
    m_modeCtrl->setTtvCabacBits(mttSplitFlagCabacBits + (int)m_CABACEstimator->getEstFracBits(), 3);
  }

  m_CABACEstimator->getCtx() = SubCtx(Ctx::ctxPartition, m_CurrCtx->start);

  // BTH Split flag CABAC bits
  m_CABACEstimator->resetBits();
#if JVET_AI0087_BTCUS_RESTRICTION
  m_CABACEstimator->split_cu_mode(PartSplit::CU_HORZ_SPLIT, *tempCS, partitioner, 0);
#else
  m_CABACEstimator->split_cu_mode(PartSplit::CU_HORZ_SPLIT, *tempCS, partitioner);
#endif

  if (partitioner.currArea().lheight() == 256)
  {
    m_modeCtrl->setBthCabacBits(mttSplitFlagCabacBits + (int)m_CABACEstimator->getEstFracBits(), 0);
  }
  else if (partitioner.currArea().lheight() == 128)
  {
    m_modeCtrl->setBthCabacBits(mttSplitFlagCabacBits + (int)m_CABACEstimator->getEstFracBits(), 1);
  }
  else if (partitioner.currArea().lheight() == 64)
  {
    m_modeCtrl->setBthCabacBits(mttSplitFlagCabacBits + (int)m_CABACEstimator->getEstFracBits(), 2);
  }
  else if (partitioner.currArea().lheight() == 32)
  {
    m_modeCtrl->setBthCabacBits(mttSplitFlagCabacBits + (int)m_CABACEstimator->getEstFracBits(), 3);
  }

  m_CABACEstimator->getCtx() = SubCtx(Ctx::ctxPartition, m_CurrCtx->start);

  // BTV Split flag CABAC bits
  m_CABACEstimator->resetBits();
#if JVET_AI0087_BTCUS_RESTRICTION
  m_CABACEstimator->split_cu_mode(PartSplit::CU_VERT_SPLIT, *tempCS, partitioner, 0);
#else
  m_CABACEstimator->split_cu_mode(PartSplit::CU_VERT_SPLIT, *tempCS, partitioner);
#endif
  if (partitioner.currArea().lheight() == 256)
  {
    m_modeCtrl->setBtvCabacBits(mttSplitFlagCabacBits + (int)m_CABACEstimator->getEstFracBits(), 0);
  }
  else if (partitioner.currArea().lheight() == 128)
  {
    m_modeCtrl->setBtvCabacBits(mttSplitFlagCabacBits + (int)m_CABACEstimator->getEstFracBits(), 1);
  }
  else if (partitioner.currArea().lheight() == 64)
  {
    m_modeCtrl->setBtvCabacBits(mttSplitFlagCabacBits + (int)m_CABACEstimator->getEstFracBits(), 2);
  }
  else if (partitioner.currArea().lheight() == 32)
  {
    m_modeCtrl->setBtvCabacBits(mttSplitFlagCabacBits + (int)m_CABACEstimator->getEstFracBits(), 3);
  }

  m_CABACEstimator->getCtx() = SubCtx(Ctx::ctxPartition, m_CurrCtx->start);

  // QT Split flag CABAC bits
  m_CABACEstimator->resetBits();
#if JVET_AI0087_BTCUS_RESTRICTION
  m_CABACEstimator->split_cu_mode(PartSplit::CU_QUAD_SPLIT, *tempCS, partitioner, 0);
#else
  m_CABACEstimator->split_cu_mode(PartSplit::CU_QUAD_SPLIT, *tempCS, partitioner);
#endif

  if (partitioner.currArea().lheight() == 256)
  {
    m_modeCtrl->setQtCabacBits(mttSplitFlagCabacBits + (int)m_CABACEstimator->getEstFracBits(), 0);
  }
  else if (partitioner.currArea().lheight() == 128)
  {
    m_modeCtrl->setQtCabacBits(mttSplitFlagCabacBits + (int)m_CABACEstimator->getEstFracBits(), 1);
  }
  else if (partitioner.currArea().lheight() == 64)
  {
    m_modeCtrl->setQtCabacBits(mttSplitFlagCabacBits + (int)m_CABACEstimator->getEstFracBits(), 2);
  }
  else if (partitioner.currArea().lheight() == 32)
  {
    m_modeCtrl->setQtCabacBits(mttSplitFlagCabacBits + (int)m_CABACEstimator->getEstFracBits(), 3);
  }

  m_CABACEstimator->getCtx() = SubCtx(Ctx::ctxPartition, m_CurrCtx->start);
}
#endif

int  EncCu::updateCtuDataISlice(const CPelBuf buf)
{
  int  xBl, yBl;
  const int iBlkSize = 8;
  const Pel* pOrgInit = buf.buf;
  ptrdiff_t  iStrideOrig = buf.stride;

  int iSumHad = 0;
  for( yBl = 0; ( yBl + iBlkSize ) <= buf.height; yBl += iBlkSize )
  {
    for( xBl = 0; ( xBl + iBlkSize ) <= buf.width; xBl += iBlkSize )
    {
      const Pel* pOrg = pOrgInit + iStrideOrig*yBl + xBl;
      iSumHad += xCalcHADs8x8_ISlice( pOrg, iStrideOrig );
    }
  }
  return( iSumHad );
}

bool EncCu::xCheckBestMode( CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &partitioner, const EncTestMode& encTestMode )
{
  bool bestCSUpdated = false;

  if( !tempCS->cus.empty() )
  {
    if( tempCS->cus.size() == 1 )
    {
      const CodingUnit& cu = *tempCS->cus.front();
      CHECK(cu.skip && !cu.firstPU->mergeFlag, "Skip flag without a merge flag is not allowed!" );
    }

#if WCG_EXT
    DTRACE_BEST_MODE( tempCS, bestCS, m_pcRdCost->getLambda( true ) );
#else
    DTRACE_BEST_MODE( tempCS, bestCS, m_pcRdCost->getLambda() );
#endif
#if MULTI_HYP_PRED
    if (tempCS->sps->getUseInterMultiHyp() && tempCS->slice->isInterB())
    {
      m_baseResultsForMH.insert(m_baseResultsForMH.end(), tempCS->m_MEResults.begin(), tempCS->m_MEResults.end());
      tempCS->m_MEResults.clear(); // avoid duplicate insert
    }
#endif
    if( m_modeCtrl->useModeResult( encTestMode, tempCS, partitioner ) )
    {
      std::swap( tempCS, bestCS );
     
      // store temp best CI for next CU coding
      m_CurrCtx->best = m_CABACEstimator->getCtx();
      m_bestModeUpdated = true;
      bestCSUpdated = true;
    }
  }

  // reset context states
  m_CABACEstimator->getCtx() = m_CurrCtx->start;
  return bestCSUpdated;
}

void EncCu::xCompressCU( CodingStructure*& tempCS, CodingStructure*& bestCS, Partitioner& partitioner, double maxCostAllowed 
#if JVET_AJ0226_MTT_SKIP  
  , int mttSplitFlagCabacBits
#endif
)
{
  CHECK(maxCostAllowed < 0, "Wrong value of maxCostAllowed!");
#if JVET_AA0133_INTER_MTS_OPT
  m_pcInterSearch->setBestCost(maxCostAllowed);
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  m_pcIntraSearch->resetCuData();
#endif
  uint32_t compBegin;
  uint32_t numComp;
  bool jointPLT = false;

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if (CS::isDualITree(*tempCS))
#else
  if (partitioner.isSepTree( *tempCS ))
#endif
  {
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if( !CS::isDualITree(*tempCS) && partitioner.treeType != TREE_D )
    {
      compBegin = COMPONENT_Y;
      numComp   = getNumberValidComponents(tempCS->area.chromaFormat);
      jointPLT = true;
    }
    else
#endif
    {
      if (isLuma(partitioner.chType))
      {
        compBegin = COMPONENT_Y;
        numComp   = 1;
      }
      else
      {
        compBegin = COMPONENT_Cb;
        numComp   = 2;
      }
    }
  }
  else
  {
    compBegin = COMPONENT_Y;
    numComp   = getNumberValidComponents(tempCS->area.chromaFormat);
    jointPLT = true;
  }
  SplitSeries splitmode = -1;
  uint8_t   bestLastPLTSize[MAX_NUM_CHANNEL_TYPE];
  Pel       bestLastPLT[MAX_NUM_COMPONENT][MAXPLTPREDSIZE]; // store LastPLT for
  uint8_t   curLastPLTSize[MAX_NUM_CHANNEL_TYPE];
  Pel       curLastPLT[MAX_NUM_COMPONENT][MAXPLTPREDSIZE]; // store LastPLT if no partition
  for (int i = compBegin; i < (compBegin + numComp); i++)
  {
    ComponentID comID = jointPLT ? (ComponentID)compBegin : ((i > 0) ? COMPONENT_Cb : COMPONENT_Y);
    bestLastPLTSize[comID] = 0;
    curLastPLTSize[comID] = tempCS->prevPLT.curPLTSize[comID];
    memcpy(curLastPLT[i], tempCS->prevPLT.curPLT[i], tempCS->prevPLT.curPLTSize[comID] * sizeof(Pel));
  }

  Slice&   slice      = *tempCS->slice;
  const PPS &pps      = *tempCS->pps;
  const SPS &sps      = *tempCS->sps;
  const uint32_t uiLPelX  = tempCS->area.Y().lumaPos().x;
  const uint32_t uiTPelY  = tempCS->area.Y().lumaPos().y;

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  const ModeType modeTypeParent  = partitioner.modeType;
  const TreeType treeTypeParent  = partitioner.treeType;
  const ChannelType chTypeParent = partitioner.chType;
#endif
  const UnitArea currCsArea = clipArea( CS::getArea( *bestCS, bestCS->area, partitioner.chType ), *tempCS->picture );
#if MULTI_HYP_PRED
  m_baseResultsForMH.clear();
#endif
#if ENABLE_OBMC
  const unsigned wIdx = gp_sizeIdxInfo->idxFrom(partitioner.currArea().lwidth());
  const unsigned hIdx = gp_sizeIdxInfo->idxFrom(partitioner.currArea().lheight());
#endif
#if ENABLE_OBMC
  if (m_pTempCUWoOBMC && !slice.isIntra())
  {
    tempCS->initSubStructure(*m_pTempCUWoOBMC[wIdx][hIdx], partitioner.chType, partitioner.currArea(), false);
  }
#endif
#if INTER_LIC
  if (m_pTempCSLIC && !slice.isIntra())
  {
    tempCS->initSubStructure(*m_pTempCSLIC[gp_sizeIdxInfo->idxFrom(partitioner.currArea().lwidth())][gp_sizeIdxInfo->idxFrom(partitioner.currArea().lheight())], partitioner.chType, partitioner.currArea(), false);
  }
#endif
  tempCS->splitRdCostBest = nullptr;
  bestCS->splitRdCostBest = nullptr;
  if (m_pcEncCfg->getDPF())
  {
    m_modeCtrl->setCurrCsArea(currCsArea);
    m_modeCtrl->setQpCtu(m_pcSliceEncoder->getQpCtu());
  }
#if BIM_IMPROVEMENTS_FOR_LAMBDA_ADAPTATION
  double deltaQPForLambda = 0.0;
  m_modeCtrl->initCULevel( partitioner, *tempCS, deltaQPForLambda );
#else
  m_modeCtrl->initCULevel( partitioner, *tempCS );
#endif
#if INTRA_OBMC
  m_pcInterSearch->setDIMDForOBMC(false);
  m_pcInterSearch->setModeGetCheck(0, false);
  m_pcInterSearch->setModeGetCheck(1, false);
  m_pcInterSearch->setClearModeBuf(0);
  m_pcInterSearch->setClearModeBuf(1);
  m_pcInterSearch->m_obmcLoadIntraPred = false;
#endif
#if INTER_LIC
  m_pcInterSearch->resetFillLicTpl();
#endif
#if ENABLE_OBMC
  m_pcInterSearch->m_neighbSccChecked = false;
#endif
#if GDR_ENABLED
  if (m_pcEncCfg->getGdrEnabled())
  {
    bool isInGdrInterval = slice.getPic()->gdrParam.inGdrInterval;

    // 1.0 applicable to inter picture only
    if (isInGdrInterval)
    {
      int gdrPocStart = m_pcEncCfg->getGdrPocStart();
      int gdrInterval = m_pcEncCfg->getGdrInterval();
      int gdrPeriod = m_pcEncCfg->getGdrPeriod();

      int picWidth = slice.getPPS()->getPicWidthInLumaSamples();
      int m1, m2, n1;

      int curPoc = slice.getPOC();
      int gdrPoc = (curPoc - gdrPocStart) % gdrPeriod;

      int begGdrX = 0;
      int endGdrX = 0;

      double dd = (picWidth / (double)gdrInterval);
      int mm = (int)((picWidth / (double)gdrInterval) + 0.49999);
      m1 = ((mm + 7) >> 3) << 3;
      m2 = ((mm + 0) >> 3) << 3;

      if (dd > mm && m1 == m2)
      {
        m1 = m1 + 8;
      }

      n1 = (picWidth - m2 * gdrInterval) / 8;

      if (gdrPoc < n1)
      {
        begGdrX = m1 * gdrPoc;
        endGdrX = begGdrX + m1;
      }
      else
      {
        begGdrX = m1 * n1 + m2 * (gdrPoc - n1);
        endGdrX = begGdrX + m2;
        if (picWidth <= endGdrX)
        {
          begGdrX = picWidth;
          endGdrX = picWidth;
        }
      }

      bool isInRefreshArea = tempCS->withinRefresh(begGdrX, endGdrX);

      if (isInRefreshArea)
      {
        m_modeCtrl->forceIntraMode();
      }
      else if (tempCS->containRefresh(begGdrX, endGdrX) || tempCS->overlapRefresh(begGdrX, endGdrX))
      {
        // 1.3.1 enable only vertical splits (QT, BT_V, TT_V)
        m_modeCtrl->forceVerSplitOnly();

        // 1.3.2 remove TT_V if it does not satisfy the condition
        if (tempCS->refreshCrossTTV(begGdrX, endGdrX))
        {
          m_modeCtrl->forceRemoveTTV();
        }
      }

      if (tempCS->area.lwidth() != tempCS->area.lheight())
      {
        m_modeCtrl->forceRemoveQT();
      }

      if (!m_modeCtrl->anyPredModeLeft())
      {
        m_modeCtrl->forceRemoveDontSplit();
      }

      if (isInRefreshArea && !m_modeCtrl->anyIntraIBCMode() && (tempCS->area.lwidth() == 4 || tempCS->area.lheight() == 4))
      {
        m_modeCtrl->finishCULevel(partitioner);
        return;
      }
    }
  }
#endif

  if (partitioner.currQtDepth == 0 && partitioner.currMtDepth == 0 && !tempCS->slice->isIntra()
      && (sps.getUseSbt() || sps.getExplicitMtsInterEnabled()))
  {
    auto slsSbt = dynamic_cast<SaveLoadEncInfoSbt*>( m_modeCtrl );
    int maxSLSize = sps.getUseSbt() ? tempCS->slice->getSPS()->getMaxTbSize() : MTS_INTER_MAX_CU_SIZE;
    slsSbt->resetSaveloadSbt( maxSLSize );
  }
  m_sbtCostSave[0] = m_sbtCostSave[1] = MAX_DOUBLE;
#if JVET_AA0133_INTER_MTS_OPT
  m_mtsCostSave = MAX_DOUBLE;
#endif
#if JVET_AG0061_INTER_LFNST_NSPT
  m_LNCostSave = MAX_DOUBLE;
#endif
  m_CurrCtx->start = m_CABACEstimator->getCtx();

#if JVET_AJ0226_MTT_SKIP  
  if (partitioner.currBtDepth == 0 && (partitioner.currArea().lwidth() == partitioner.currArea().lheight()) && (partitioner.currArea().lwidth() == 32 || partitioner.currArea().lwidth() == 64 || partitioner.currArea().lwidth() == 128 || partitioner.currArea().lwidth() == 256))
  {
    EncCu::xStoreMttSplitFlagCabacBits(tempCS, partitioner, mttSplitFlagCabacBits);
  }
#endif

  if( slice.getUseChromaQpAdj() )
  {
    // TODO M0133 : double check encoder decisions with respect to chroma QG detection and actual encode
    int lgMinCuSize = sps.getLog2MinCodingBlockSize() +
      std::max<int>(0, floorLog2(sps.getCTUSize()) - sps.getLog2MinCodingBlockSize() - int((slice.getCuChromaQpOffsetSubdiv()+1) / 2));
    if( partitioner.currQgChromaEnable() )
    {
      m_cuChromaQpOffsetIdxPlus1 = ( ( uiLPelX >> lgMinCuSize ) + ( uiTPelY >> lgMinCuSize ) ) % ( pps.getChromaQpOffsetListLen() + 1 );
    }
  }
  else
  {
    m_cuChromaQpOffsetIdxPlus1 = 0;
  }

  if( !m_modeCtrl->anyMode() )
  {
    m_modeCtrl->finishCULevel( partitioner );
    return;
  }

  DTRACE_UPDATE( g_trace_ctx, std::make_pair( "cux", uiLPelX ) );
  DTRACE_UPDATE( g_trace_ctx, std::make_pair( "cuy", uiTPelY ) );
  DTRACE_UPDATE( g_trace_ctx, std::make_pair( "cuw", tempCS->area.lwidth() ) );
  DTRACE_UPDATE( g_trace_ctx, std::make_pair( "cuh", tempCS->area.lheight() ) );
  DTRACE( g_trace_ctx, D_COMMON, "@(%4d,%4d) [%2dx%2d]\n", tempCS->area.lx(), tempCS->area.ly(), tempCS->area.lwidth(), tempCS->area.lheight() );


  m_pcInterSearch->resetSavedAffineMotion();

#if ENABLE_AMVP_INFO_CACHE
  if (!slice.isIntra())
  {
    EncAmvpBuf::clearAll();
    EncAmvpBufAff::clearAll();
  }
#endif
#if INTER_LIC
  m_pcInterSearch->m_fastLicCtrl.init();
#endif

#if JVET_AE0169_BIPREDICTIVE_IBC
  m_skipIbcMerge = (m_pcEncCfg->getIBCFastMethod() & IBC_FAST_METHOD_NONSCC) ? true : false;
#endif

  double bestIntPelCost = MAX_DOUBLE;

  if (tempCS->slice->getSPS()->getUseColorTrans())
  {
    tempCS->tmpColorSpaceCost = MAX_DOUBLE;
    bestCS->tmpColorSpaceCost = MAX_DOUBLE;
    tempCS->firstColorSpaceSelected = true;
    bestCS->firstColorSpaceSelected = true;
  }

  if (tempCS->slice->getSPS()->getUseColorTrans() && !CS::isDualITree(*tempCS))
  {
    tempCS->firstColorSpaceTestOnly = false;
    bestCS->firstColorSpaceTestOnly = false;
    tempCS->tmpColorSpaceIntraCost[0] = MAX_DOUBLE;
    tempCS->tmpColorSpaceIntraCost[1] = MAX_DOUBLE;
    bestCS->tmpColorSpaceIntraCost[0] = MAX_DOUBLE;
    bestCS->tmpColorSpaceIntraCost[1] = MAX_DOUBLE;

    if (tempCS->bestParent && tempCS->bestParent->firstColorSpaceTestOnly)
    {
      tempCS->firstColorSpaceTestOnly = bestCS->firstColorSpaceTestOnly = true;
    }
  }

  double splitRdCostBest[NUM_PART_SPLIT];
  std::fill(std::begin(splitRdCostBest), std::end(splitRdCostBest), MAX_DOUBLE);
  if (tempCS->slice->getCheckLDC())
  {
    m_bestBcwCost.fill(std::numeric_limits<double>::max());
    m_bestBcwIdx.fill(BCW_NUM);
  }
#if FAST_AFFINE_ME
  bool isCurBestSkip = false;
  bool isParCUBestSkip = tempCS->isParCUSkip;   // save parent's data locally
#endif
  do
  {
    for (int i = compBegin; i < (compBegin + numComp); i++)
    {
      ComponentID comID = jointPLT ? (ComponentID)compBegin : ((i > 0) ? COMPONENT_Cb : COMPONENT_Y);
      tempCS->prevPLT.curPLTSize[comID] = curLastPLTSize[comID];
      memcpy(tempCS->prevPLT.curPLT[i], curLastPLT[i], curLastPLTSize[comID] * sizeof(Pel));
    }
    EncTestMode currTestMode = m_modeCtrl->currTestMode();
    currTestMode.maxCostAllowed = maxCostAllowed;

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if (pps.getUseDQP() && CS::isDualITree(*tempCS) && isChroma(partitioner.chType))
#else
    if (pps.getUseDQP() && partitioner.isSepTree(*tempCS) && isChroma( partitioner.chType ))
#endif
    {
      const Position chromaCentral(tempCS->area.Cb().chromaPos().offset(tempCS->area.Cb().chromaSize().width >> 1, tempCS->area.Cb().chromaSize().height >> 1));
      const Position lumaRefPos(chromaCentral.x << getComponentScaleX(COMPONENT_Cb, tempCS->area.chromaFormat), chromaCentral.y << getComponentScaleY(COMPONENT_Cb, tempCS->area.chromaFormat));
      const CodingStructure* baseCS = bestCS->picture->cs;
      const CodingUnit      *colLumaCu = baseCS->getCU(lumaRefPos, ChannelType::LUMA);

      if (colLumaCu)
      {
        currTestMode.qp = colLumaCu->qp;
      }
    }

#if SHARP_LUMA_DELTA_QP || ENABLE_QPA_SUB_CTU
    if (partitioner.currQgEnable() && (
        (m_pcEncCfg->getBIM()) ||
#if SHARP_LUMA_DELTA_QP
        (m_pcEncCfg->getLumaLevelToDeltaQPMapping().isEnabled()) ||
#endif
        (m_pcEncCfg->getSmoothQPReductionEnable()) ||
#if ENABLE_QPA_SUB_CTU
        (m_pcEncCfg->getUsePerceptQPA() && !m_pcEncCfg->getUseRateCtrl() && pps.getUseDQP())
#else
        false
#endif
      ))
    {
      if (currTestMode.qp >= 0)
      {
        updateLambda (&slice, currTestMode.qp,
#if WCG_EXT && ER_CHROMA_QP_WCG_PPS
                      m_pcEncCfg->getWCGChromaQPControl().isEnabled(),
#endif
#if BIM_IMPROVEMENTS_FOR_LAMBDA_ADAPTATION
                      deltaQPForLambda,
#endif
                      CS::isDualITree (*tempCS) || (partitioner.currDepth == 0));
      }
    }
#endif

    if( currTestMode.type == ETM_INTER_ME )
    {
#if JVET_AI0087_BTCUS_RESTRICTION 
      double lastModeBestCost = bestCS->cost == MAX_DOUBLE ? MAX_DOUBLE : bestCS->cost;
#endif
#if FAST_AFFINE_ME
      tempCS->isParCUSkip = isParCUBestSkip;
#endif
#if ENABLE_OBMC
      bool tryObmc = true;
      if (m_pTempCUWoOBMC && !slice.isIntra())
      {
        m_pTempCUWoOBMC[wIdx][hIdx]->initStructData(currTestMode.qp);
      }
#endif
      if( ( currTestMode.opts & ETO_IMV ) != 0 )
      {
        const bool skipAltHpelIF = (currTestMode.getAmvrSearchMode() == EncTestMode::AmvrSearchMode::HALF_PEL)
                                   && (bestIntPelCost > 1.25 * bestCS->cost);
        if (!skipAltHpelIF)
        {
          tempCS->bestCS = bestCS;
#if ENABLE_OBMC
          tryObmc = xCheckRDCostInterAmvr(tempCS, bestCS, partitioner, currTestMode, bestIntPelCost);
#else
          xCheckRDCostInterAmvr(tempCS, bestCS, partitioner, currTestMode, bestIntPelCost);
#endif
#if JVET_AI0087_BTCUS_RESTRICTION 
          xStoreRDcostandPredMode(tempCS, bestCS, partitioner, currTestMode, lastModeBestCost);
#endif
          tempCS->bestCS = nullptr;
          splitRdCostBest[CTU_LEVEL] = bestCS->cost;
          tempCS->splitRdCostBest = splitRdCostBest;
        }
      }
      else
      {
        tempCS->bestCS = bestCS;
        xCheckRDCostInter( tempCS, bestCS, partitioner, currTestMode );
#if JVET_AI0087_BTCUS_RESTRICTION 
        xStoreRDcostandPredMode(tempCS, bestCS, partitioner, currTestMode, lastModeBestCost);
#endif
        tempCS->bestCS = nullptr;
        splitRdCostBest[CTU_LEVEL] = bestCS->cost;
        tempCS->splitRdCostBest = splitRdCostBest;
      }
#if ENABLE_OBMC
      if (tryObmc)
      {
        xCheckRDCostInterWoOBMC(tempCS, bestCS, partitioner, currTestMode);
      }
#endif
    }
    else if (currTestMode.type == ETM_HASH_INTER)
    {
#if JVET_AI0087_BTCUS_RESTRICTION 
      double lastModeBestCost = bestCS->cost == MAX_DOUBLE ? MAX_DOUBLE : bestCS->cost;
#endif
      xCheckRDCostHashInter( tempCS, bestCS, partitioner, currTestMode );
      splitRdCostBest[CTU_LEVEL] = bestCS->cost;
      tempCS->splitRdCostBest = splitRdCostBest;
#if JVET_AI0087_BTCUS_RESTRICTION 
      xStoreRDcostandPredMode(tempCS, bestCS, partitioner, currTestMode, lastModeBestCost);
#endif
    }
#if REUSE_CU_RESULTS
    else if( currTestMode.type == ETM_RECO_CACHED )
    {
#if JVET_AI0087_BTCUS_RESTRICTION 
      double lastModeBestCost = bestCS->cost == MAX_DOUBLE ? MAX_DOUBLE : bestCS->cost;
#endif
      xReuseCachedResult( tempCS, bestCS, partitioner );
#if JVET_AI0087_BTCUS_RESTRICTION 
      xStoreRDcostandPredMode(tempCS, bestCS, partitioner, currTestMode, lastModeBestCost);
#endif
      splitRdCostBest[CTU_LEVEL] = bestCS->cost;
      tempCS->splitRdCostBest = splitRdCostBest;
    }
#endif
#if MULTI_HYP_PRED
    else if (currTestMode.type == ETM_INTER_MULTIHYP)
    {
#if JVET_AI0087_BTCUS_RESTRICTION 
      double lastModeBestCost = bestCS->cost == MAX_DOUBLE ? MAX_DOUBLE : bestCS->cost;
#endif
      xCheckRDCostInterMultiHyp2Nx2N(tempCS, bestCS, partitioner, currTestMode);
#if JVET_AI0087_BTCUS_RESTRICTION 
      xStoreRDcostandPredMode(tempCS, bestCS, partitioner, currTestMode, lastModeBestCost);
#endif
    }
#endif
    else if( currTestMode.type == ETM_MERGE_SKIP )
    {
#if JVET_AI0087_BTCUS_RESTRICTION 
      double lastModeBestCost = bestCS->cost == MAX_DOUBLE ? MAX_DOUBLE : bestCS->cost;
#endif
      xCheckRDCostUnifiedMerge(tempCS, bestCS, partitioner, currTestMode);
#if JVET_AI0087_BTCUS_RESTRICTION 
      xStoreRDcostandPredMode(tempCS, bestCS, partitioner, currTestMode, lastModeBestCost);
#endif
      CodingUnit* cu = bestCS->getCU(partitioner.chType);
      if (cu)
      {
        cu->mmvdSkip = cu->skip == false ? false : cu->mmvdSkip;
      }
      splitRdCostBest[CTU_LEVEL] = bestCS->cost;
      tempCS->splitRdCostBest = splitRdCostBest;
    }
    else if( currTestMode.type == ETM_INTRA )
    {
#if JVET_AI0087_BTCUS_RESTRICTION 
      double lastModeBestCost = bestCS->cost == MAX_DOUBLE ? MAX_DOUBLE : bestCS->cost;
#endif
      if (slice.getSPS()->getUseColorTrans() && !CS::isDualITree(*tempCS))
      {
        bool skipSecColorSpace = false;
        skipSecColorSpace = xCheckRDCostIntra(tempCS, bestCS, partitioner, currTestMode, (m_pcEncCfg->getRGBFormatFlag() ? true : false));
        if ((m_pcEncCfg->getCostMode() == COST_LOSSLESS_CODING && slice.isLossless()) && !m_pcEncCfg->getRGBFormatFlag())
        {
          skipSecColorSpace = true;
        }
        if (!skipSecColorSpace && !tempCS->firstColorSpaceTestOnly)
        {
          xCheckRDCostIntra(tempCS, bestCS, partitioner, currTestMode, (m_pcEncCfg->getRGBFormatFlag() ? false : true));
        }

        if (!tempCS->firstColorSpaceTestOnly)
        {
          if (tempCS->tmpColorSpaceIntraCost[0] != MAX_DOUBLE && tempCS->tmpColorSpaceIntraCost[1] != MAX_DOUBLE)
          {
            double skipCostRatio = m_pcEncCfg->getRGBFormatFlag() ? 1.1 : 1.0;
            if (tempCS->tmpColorSpaceIntraCost[1] > (skipCostRatio*tempCS->tmpColorSpaceIntraCost[0]))
            {
              tempCS->firstColorSpaceTestOnly = bestCS->firstColorSpaceTestOnly = true;
            }
          }
        }
        else
        {
          CHECK(tempCS->tmpColorSpaceIntraCost[1] != MAX_DOUBLE, "the RD test of the second color space should be skipped");
        }
      }
      else
      {
        xCheckRDCostIntra(tempCS, bestCS, partitioner, currTestMode, false);
      }
#if JVET_AJ0226_MTT_SKIP
      if ((partitioner.chType == ChannelType::LUMA) && partitioner.currBtDepth == 0 && (partitioner.currArea().lwidth() == partitioner.currArea().lheight()))
      {
        if ((partitioner.currArea().Y().x + partitioner.currArea().lheight() - 1 < bestCS->picture->lwidth())
          && (partitioner.currArea().Y().y + partitioner.currArea().lheight() - 1 < bestCS->picture->lheight()))
        {
          if (partitioner.currArea().lheight() == 64)
          {
            m_modeCtrl->setNoSplitIntraCost64CU(bestCS->cost);
          }
          if (partitioner.currArea().lheight() == 32)
          {
            m_modeCtrl->setNoSplitIntraCost32CU(bestCS->cost);
          }
        }
      }
#endif
      if (partitioner.currQtDepth == 1 && partitioner.currBtDepth == 0 && partitioner.currArea().lwidth() == 64
          && partitioner.currArea().lheight() == 64)
      {
        if ((partitioner.chType == ChannelType::LUMA)
            && ((partitioner.currArea().Y().x + 63 < bestCS->picture->lwidth())
                && (partitioner.currArea().Y().y + 63 < bestCS->picture->lheight())))
        {      
          m_modeCtrl->setNoSplitIntraCost(bestCS->cost);
        }
      }

#if JVET_AI0087_BTCUS_RESTRICTION 
      xStoreRDcostandPredMode(tempCS, bestCS, partitioner, currTestMode, lastModeBestCost);
#endif
      splitRdCostBest[CTU_LEVEL] = bestCS->cost;
      tempCS->splitRdCostBest = splitRdCostBest;
    }
    else if (currTestMode.type == ETM_PALETTE)
    {
#if JVET_AI0087_BTCUS_RESTRICTION 
    double lastModeBestCost = bestCS->cost == MAX_DOUBLE ? MAX_DOUBLE : bestCS->cost;
#endif
      xCheckPLT( tempCS, bestCS, partitioner, currTestMode );
#if JVET_AI0087_BTCUS_RESTRICTION 
      xStoreRDcostandPredMode(tempCS, bestCS, partitioner, currTestMode, lastModeBestCost);
#endif
      splitRdCostBest[CTU_LEVEL] = bestCS->cost;
      tempCS->splitRdCostBest = splitRdCostBest;
    }
    else if (currTestMode.type == ETM_IBC)
    {
#if JVET_AI0087_BTCUS_RESTRICTION 
    double lastModeBestCost = bestCS->cost == MAX_DOUBLE ? MAX_DOUBLE : bestCS->cost;
#endif
#if JVET_AA0070_RRIBC
      bool isSecondPass = false;
      if (m_pcEncCfg->getIntraPeriod() <= 1)
      {
        CodedCUInfo &relatedCU = ((EncModeCtrlMTnoRQT *) m_modeCtrl)->getBlkInfo(partitioner.currArea());
        isSecondPass = relatedCU.isRribcTested;
        relatedCU.isRribcTested = true;
      }
#endif
      xCheckRDCostIBCMode(tempCS, bestCS, partitioner, currTestMode
#if JVET_AA0070_RRIBC
                        , isSecondPass
#endif
      );
#if JVET_AI0087_BTCUS_RESTRICTION 
      xStoreRDcostandPredMode(tempCS, bestCS, partitioner, currTestMode, lastModeBestCost);
#endif
      splitRdCostBest[CTU_LEVEL] = bestCS->cost;
      tempCS->splitRdCostBest = splitRdCostBest;
    }
    else if (currTestMode.type == ETM_IBC_MERGE)
    {
#if JVET_AI0087_BTCUS_RESTRICTION 
    double lastModeBestCost = bestCS->cost == MAX_DOUBLE ? MAX_DOUBLE : bestCS->cost;
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
      if (!m_skipIbcMerge)
      {
#endif
      xCheckRDCostIBCModeMerge2Nx2N(tempCS, bestCS, partitioner, currTestMode);
#if JVET_AE0169_BIPREDICTIVE_IBC
      }
#endif
#if JVET_AI0087_BTCUS_RESTRICTION 
      xStoreRDcostandPredMode(tempCS, bestCS, partitioner, currTestMode, lastModeBestCost);
#endif
      splitRdCostBest[CTU_LEVEL] = bestCS->cost;
      tempCS->splitRdCostBest = splitRdCostBest;
    }
    else if( isModeSplit( currTestMode ) )
    {
#if FAST_AFFINE_ME
      tempCS->isParCUSkip = isCurBestSkip;
#endif
      if (bestCS->cus.size() != 0)
      {
        splitmode = bestCS->cus[0]->splitSeries;
      }
#if JVET_AI0087_BTCUS_RESTRICTION 
      double lastModeBestCost = bestCS->cost == MAX_DOUBLE ? MAX_DOUBLE : bestCS->cost;
#endif
#if JVET_AJ0226_MTT_SKIP      
      if (partitioner.currBtDepth == 0 && (currTestMode.type == ETM_SPLIT_QT) && (partitioner.currArea().lwidth() == partitioner.currArea().lheight()) && partitioner.chType == ChannelType::LUMA)
      {
        mttSplitFlagCabacBits = (partitioner.currArea().lwidth() == 128 ? m_modeCtrl->getQtCabacBits(0) : partitioner.currArea().lwidth() == 64 ? m_modeCtrl->getQtCabacBits(1) : partitioner.currArea().lwidth() == 32 ? m_modeCtrl->getQtCabacBits(2) : 0);
      }
#endif
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      xCheckModeSplit(tempCS, bestCS, partitioner, currTestMode, splitRdCostBest
#if JVET_AJ0226_MTT_SKIP 
        , mttSplitFlagCabacBits
#endif
      );
      tempCS->splitRdCostBest = splitRdCostBest;
#else
      assert( partitioner.modeType == tempCS->modeType );
      int signalModeConsVal = tempCS->signalModeCons( getPartSplit( currTestMode ), partitioner, modeTypeParent );
      int numRoundRdo = signalModeConsVal == LDT_MODE_TYPE_SIGNAL ? 2 : 1;
      bool skipInterPass = false;
      for( int i = 0; i < numRoundRdo; i++ )
      {
        //change cons modes
        if( signalModeConsVal == LDT_MODE_TYPE_SIGNAL )
        {
          CHECK( numRoundRdo != 2, "numRoundRdo shall be 2 - [LDT_MODE_TYPE_SIGNAL]" );
          tempCS->modeType = partitioner.modeType = (i == 0) ? MODE_TYPE_INTER : MODE_TYPE_INTRA;
        }
        else if( signalModeConsVal == LDT_MODE_TYPE_INFER )
        {
          CHECK( numRoundRdo != 1, "numRoundRdo shall be 1 - [LDT_MODE_TYPE_INFER]" );
          tempCS->modeType = partitioner.modeType = MODE_TYPE_INTRA;
        }
        else if( signalModeConsVal == LDT_MODE_TYPE_INHERIT )
        {
          CHECK( numRoundRdo != 1, "numRoundRdo shall be 1 - [LDT_MODE_TYPE_INHERIT]" );
          tempCS->modeType = partitioner.modeType = modeTypeParent;
        }

        //for lite intra encoding fast algorithm, set the status to save inter coding info
        if( modeTypeParent == MODE_TYPE_ALL && tempCS->modeType == MODE_TYPE_INTER )
        {
          m_pcIntraSearch->setSaveCuCostInSCIPU( true );
          m_pcIntraSearch->setNumCuInSCIPU( 0 );
        }
        else if( modeTypeParent == MODE_TYPE_ALL && tempCS->modeType != MODE_TYPE_INTER )
        {
          m_pcIntraSearch->setSaveCuCostInSCIPU( false );
          if( tempCS->modeType == MODE_TYPE_ALL )
          {
            m_pcIntraSearch->setNumCuInSCIPU( 0 );
          }
        }

        xCheckModeSplit( tempCS, bestCS, partitioner, currTestMode, modeTypeParent, skipInterPass, splitRdCostBest 
#if JVET_AJ0226_MTT_SKIP 
          , mttSplitFlagCabacBits
#endif
        );
        tempCS->splitRdCostBest = splitRdCostBest;
        //recover cons modes
        tempCS->modeType = partitioner.modeType = modeTypeParent;
        tempCS->treeType = partitioner.treeType = treeTypeParent;
        partitioner.chType = chTypeParent;
        if( modeTypeParent == MODE_TYPE_ALL )
        {
          m_pcIntraSearch->setSaveCuCostInSCIPU( false );
          if( numRoundRdo == 2 && tempCS->modeType == MODE_TYPE_INTRA )
          {
            m_pcIntraSearch->initCuAreaCostInSCIPU();
          }
        }
        if( skipInterPass )
        {
          break;
        }
      }
#endif
#if JVET_AI0087_BTCUS_RESTRICTION 
      xStoreRDcostandPredMode(tempCS, bestCS, partitioner, currTestMode, lastModeBestCost);
#endif
#if GDR_ENABLED
      if (bestCS->cus.size() > 0 && splitmode != bestCS->cus[0]->splitSeries)
#else
      if (splitmode != bestCS->cus[0]->splitSeries)
#endif
      {
        splitmode = bestCS->cus[0]->splitSeries;
        const CodingUnit&     cu = *bestCS->cus.front();
        cu.cs->prevPLT = bestCS->prevPLT;
        for (int i = compBegin; i < (compBegin + numComp); i++)
        {
          ComponentID comID = jointPLT ? (ComponentID)compBegin : ((i > 0) ? COMPONENT_Cb : COMPONENT_Y);
          bestLastPLTSize[comID] = bestCS->cus[0]->cs->prevPLT.curPLTSize[comID];
          memcpy(bestLastPLT[i], bestCS->cus[0]->cs->prevPLT.curPLT[i], bestCS->cus[0]->cs->prevPLT.curPLTSize[comID] * sizeof(Pel));
        }
      }
    }
    else
    {
      THROW( "Don't know how to handle mode: type = " << currTestMode.type << ", options = " << currTestMode.opts );
    }
#if FAST_AFFINE_ME
    if (currTestMode.type < ETM_SPLIT_QT)
    {
      if (!bestCS->cus.empty() && bestCS->cus[0]->skip)
      {
        isCurBestSkip = true;
      }
    }
#endif
  } while( m_modeCtrl->nextMode( *tempCS, partitioner ) );


  //////////////////////////////////////////////////////////////////////////
  // Finishing CU
  if( tempCS->cost == MAX_DOUBLE && bestCS->cost == MAX_DOUBLE )
  {
    //although some coding modes were planned to be tried in RDO, no coding mode actually finished encoding due to early termination
    //thus tempCS->cost and bestCS->cost are both MAX_DOUBLE; in this case, skip the following process for normal case
    m_modeCtrl->finishCULevel( partitioner );
    return;
  }

  // set context states
  m_CABACEstimator->getCtx() = m_CurrCtx->best;

  // QP from last processed CU for further processing
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  //copy the qp of the last non-chroma CU
  int numCUInThisNode = (int)bestCS->cus.size();
  if (numCUInThisNode > 1 && bestCS->cus.back()->chType == ChannelType::CHROMA && !CS::isDualITree(*bestCS))
  {
    CHECK(bestCS->cus[numCUInThisNode - 2]->chType != ChannelType::LUMA, "wrong chType");
    bestCS->prevQP[partitioner.chType] = bestCS->cus[numCUInThisNode - 2]->qp;
  }
  else
  {
#endif
    bestCS->prevQP[partitioner.chType] = bestCS->cus.back()->qp;
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  }
#endif

  if ((!slice.isIntra() 
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
       || slice.getUseIBC()
#else
       || slice.getSPS()->getIBCFlag()
#endif
#if INTRA_TMP
       || slice.getSPS()->getUseIntraTMP()
#endif
      ) && isLuma(partitioner.chType) && bestCS->cus.size() == 1
      && (CU::isInter(*bestCS->cus.back()) || CU::isIBC(*bestCS->cus.back())
#if INTRA_TMP
          || bestCS->cus.back()->tmpFlag
#endif
         )
      && bestCS->area.Y() == (*bestCS->cus.back()).Y())
  {
    const CodingUnit&     cu = *bestCS->cus.front();

    CU::saveMotionForHmvp(cu);
  }

#if JVET_AD0188_CCP_MERGE
  {
    const CodingUnit &cu          = *bestCS->cus.front();
    if (!(cu.chromaFormat == ChromaFormat::_400 || (CS::isDualITree(*bestCS) && cu.chType == ChannelType::LUMA))
      && CU::isIntra(cu) && bestCS->cus.size() == 1
      && bestCS->area.Cb() == (*bestCS->cus.back()).Cb())
    {
      CU::saveModelsInHCCP(cu);
    }
    }
#endif

#if EIP
  {
    const CodingUnit &cu          = *bestCS->cus.front();
    CHECK(cu.chType != partitioner.chType, "different partition type." );
    if(slice.getSPS()->getUseEip() && partitioner.chType == ChannelType::LUMA && CU::isIntra(cu)
       && bestCS->cus.size() == 1 && bestCS->area.Y() == (*bestCS->cus.back()).Y())
    {
      CU::saveModelsInHEIP(cu);
    }
  }
#endif

  bestCS->picture->getPredBuf(currCsArea).copyFrom(bestCS->getPredBuf(currCsArea));
  bestCS->picture->getRecoBuf( currCsArea ).copyFrom( bestCS->getRecoBuf( currCsArea ) );
  m_modeCtrl->finishCULevel( partitioner );
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if( m_pcIntraSearch->getSaveCuCostInSCIPU() && bestCS->cus.size() == 1 )
  {
    m_pcIntraSearch->saveCuAreaCostInSCIPU( Area( partitioner.currArea().lumaPos(), partitioner.currArea().lumaSize() ), bestCS->cost );
  }
#endif

  if (bestCS->cus.size() == 1) // no partition
  {
    CHECK(bestCS->cus[0]->tileIdx != bestCS->pps->getTileIdx(bestCS->area.lumaPos()), "Wrong tile index!");
    if (CU::isPLT(*bestCS->cus[0]))
    {
      for (int i = compBegin; i < (compBegin + numComp); i++)
      {
        ComponentID comID = jointPLT ? (ComponentID)compBegin : ((i > 0) ? COMPONENT_Cb : COMPONENT_Y);
        bestCS->prevPLT.curPLTSize[comID] = curLastPLTSize[comID];
        memcpy(bestCS->prevPLT.curPLT[i], curLastPLT[i], curLastPLTSize[comID] * sizeof(Pel));
      }
      bestCS->reorderPrevPLT(bestCS->prevPLT, bestCS->cus[0]->curPLTSize, bestCS->cus[0]->curPLT, bestCS->cus[0]->reuseflag, compBegin, numComp, jointPLT);
    }
    else
    {
      for (int i = compBegin; i<(compBegin + numComp); i++)
      {
        ComponentID comID = jointPLT ? (ComponentID)compBegin : ((i > 0) ? COMPONENT_Cb : COMPONENT_Y);
        bestCS->prevPLT.curPLTSize[comID] = curLastPLTSize[comID];
        memcpy(bestCS->prevPLT.curPLT[i], curLastPLT[i], bestCS->prevPLT.curPLTSize[comID] * sizeof(Pel));
      }
    }
  }
  else
  {
    for (int i = compBegin; i<(compBegin + numComp); i++)
    {
      ComponentID comID = jointPLT ? (ComponentID)compBegin : ((i > 0) ? COMPONENT_Cb : COMPONENT_Y);
      bestCS->prevPLT.curPLTSize[comID] = bestLastPLTSize[comID];
      memcpy(bestCS->prevPLT.curPLT[i], bestLastPLT[i], bestCS->prevPLT.curPLTSize[comID] * sizeof(Pel));
    }
  }
  const CodingUnit&     cu = *bestCS->cus.front();
  cu.cs->prevPLT = bestCS->prevPLT;
  // Assert if Best prediction mode is NONE
  // Selected mode's RD-cost must be not MAX_DOUBLE.
  CHECK( bestCS->cus.empty()                                   , "No possible encoding found" );
  CHECK( bestCS->cus[0]->predMode == NUMBER_OF_PREDICTION_MODES, "No possible encoding found" );
  CHECK( bestCS->cost             == MAX_DOUBLE                , "No possible encoding found" );
}

#if SHARP_LUMA_DELTA_QP || ENABLE_QPA_SUB_CTU
void EncCu::updateLambda(Slice *slice, const int dQP,
#if WCG_EXT && ER_CHROMA_QP_WCG_PPS
                         const bool useWCGChromaControl,
#endif
#if BIM_IMPROVEMENTS_FOR_LAMBDA_ADAPTATION
                         double deltaQPForLambda,
#endif
                         const bool updateRdCostLambda)
{
#if WCG_EXT && ER_CHROMA_QP_WCG_PPS
  if (useWCGChromaControl)
  {
    const double lambda = m_pcSliceEncoder->initializeLambda (slice, m_pcSliceEncoder->getGopId(), slice->getSliceQp(), (double)dQP);
    const int clippedQP = Clip3(-slice->getSPS()->getQpBDOffset(ChannelType::LUMA), MAX_QP, dQP);

    m_pcSliceEncoder->setUpLambda (slice, lambda, clippedQP);
    return;
  }
#endif
  int          qp        = dQP;
  const double oldQP     = (double)slice->getSliceQpBase();
#if ENABLE_QPA_SUB_CTU
  const double oldLambda =
    (m_pcEncCfg->getUsePerceptQPA() && !m_pcEncCfg->getUseRateCtrl() && slice->getPPS()->getUseDQP())
      ? slice->getLambdas()[0]
      : m_pcSliceEncoder->calculateLambda(slice, m_pcSliceEncoder->getGopId(), oldQP, oldQP, qp);
#else
  const double oldLambda = m_pcSliceEncoder->calculateLambda(slice, m_pcSliceEncoder->getGopId(), oldQP, oldQP, qp);
#endif
#if BIM_IMPROVEMENTS_FOR_LAMBDA_ADAPTATION
  double newLambda = oldLambda * pow(2.0, ((double)dQP - oldQP) / 3.0);
  newLambda = newLambda * pow(2.0, deltaQPForLambda / 3.0);
#else
  const double newLambda = oldLambda * pow (2.0, ((double)dQP - oldQP) / 3.0);
#endif
#if RDOQ_CHROMA_LAMBDA
  const double lambdaArray[MAX_NUM_COMPONENT] = {newLambda / m_pcRdCost->getDistortionWeight (COMPONENT_Y),
                                                 newLambda / m_pcRdCost->getDistortionWeight (COMPONENT_Cb),
                                                 newLambda / m_pcRdCost->getDistortionWeight (COMPONENT_Cr)};
  m_pcTrQuant->setLambdas (lambdaArray);
#else
  m_pcTrQuant->setLambda (newLambda);
#endif
  if (updateRdCostLambda)
  {
    m_pcRdCost->setLambda (newLambda, slice->getSPS()->getBitDepths());
#if WCG_EXT
    if (!m_pcEncCfg->getLumaLevelToDeltaQPMapping().isEnabled())
    {
      m_pcRdCost->saveUnadjustedLambda();
    }
#endif
  }
}
#endif // SHARP_LUMA_DELTA_QP || ENABLE_QPA_SUB_CTU

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
void EncCu::xCheckModeSplit(CodingStructure*& tempCS, CodingStructure*& bestCS, Partitioner& partitioner, const EncTestMode& encTestMode, double* splitRdCostBest
#else
void EncCu::xCheckModeSplit(CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &partitioner, const EncTestMode& encTestMode, const ModeType modeTypeParent, bool &skipInterPass, double *splitRdCostBest 
#endif
#if JVET_AJ0226_MTT_SKIP  
  , int mttSplitFlagCabacBits
#endif
)
{
  const int qp                = encTestMode.qp;
  const Slice &slice          = *tempCS->slice;
  const int oldPrevQp         = tempCS->prevQP[partitioner.chType];
  const auto oldMotionLut     = tempCS->motionLut;
#if JVET_AD0188_CCP_MERGE
  const auto oldCCPLut        = tempCS->ccpLut;
#endif
#if EIP
  const auto oldEipLut        = tempCS->eipLut;
#endif
#if ENABLE_QPA_SUB_CTU
  const PPS &pps              = *tempCS->pps;
  const uint32_t currDepth    = partitioner.currDepth;
#endif
  const auto oldPLT           = tempCS->prevPLT;

  const PartSplit split = getPartSplit( encTestMode );
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  const ModeType modeTypeChild = partitioner.modeType;
#endif

  CHECK( split == CU_DONT_SPLIT, "No proper split provided!" );
#if FAST_AFFINE_ME
  bool isCurBestSkip = tempCS->isParCUSkip;
#endif

  tempCS->initStructData( qp );

  m_CABACEstimator->getCtx() = m_CurrCtx->start;

  const TempCtx ctxStart(m_ctxPool, SubCtx(Ctx::ctxPartition, m_CABACEstimator->getCtx()));
  m_CABACEstimator->resetBits();

  m_CABACEstimator->split_cu_mode( split, *tempCS, partitioner 
#if JVET_AI0087_BTCUS_RESTRICTION
    , false
#endif
  );
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  m_CABACEstimator->mode_constraint( split, *tempCS, partitioner, modeTypeChild );
#endif

  double costTemp = 0;
  if( m_pcEncCfg->getFastAdaptCostPredMode() == 2 )
  {
    int numChild = 3;
    if( split == CU_VERT_SPLIT || split == CU_HORZ_SPLIT )
    {
      numChild--;
    }
    else if( split == CU_QUAD_SPLIT )
    {
      numChild++;
    }

    int64_t approxBits = numChild << SCALE_BITS;

    const double factor =
      (tempCS->currQP[partitioner.chType] > 30 ? 1.11 : 1.085) + (isChroma(partitioner.chType) ? 0.2 : 0.0);

    costTemp = m_pcRdCost->calcRdCost( uint64_t( m_CABACEstimator->getEstFracBits() + approxBits + ( ( bestCS->fracBits ) / factor ) ), Distortion( bestCS->dist / factor ) ) + bestCS->costDbOffset / factor;
  }
  else if (m_pcEncCfg->getFastAdaptCostPredMode() == 1)
  {
    const double factor =
      (tempCS->currQP[partitioner.chType] > 30 ? 1.1 : 1.075) + (isChroma(partitioner.chType) ? 0.2 : 0.0);
    costTemp = m_pcRdCost->calcRdCost( uint64_t( m_CABACEstimator->getEstFracBits() + ( ( bestCS->fracBits ) / factor ) ), Distortion( bestCS->dist / factor ) ) + bestCS->costDbOffset / factor;
  }
  else
  {
    const double factor = (tempCS->currQP[partitioner.chType] > 30 ? 1.1 : 1.075);
    costTemp = m_pcRdCost->calcRdCost( uint64_t( m_CABACEstimator->getEstFracBits() + ( ( bestCS->fracBits ) / factor ) ), Distortion( bestCS->dist / factor ) ) + bestCS->costDbOffset / factor;
  }
  tempCS->useDbCost = m_pcEncCfg->getUseEncDbOpt();
  if( !tempCS->useDbCost )
  {
    CHECK( bestCS->costDbOffset != 0, "error" );
  }
  const double cost = costTemp;

  m_CABACEstimator->getCtx() = SubCtx(Ctx::ctxPartition, ctxStart);
  if ((cost > bestCS->cost + bestCS->costDbOffset
       && (!m_pcEncCfg->getEncILOpt()
           || tempCS->slice->getRpl(REF_PIC_LIST_0)->getNumberOfInterLayerPictures() + tempCS->slice->getRpl(REF_PIC_LIST_1)->getNumberOfInterLayerPictures() == 0
           || bestCS->useInterlayerRef))
#if ENABLE_QPA_SUB_CTU
    || (m_pcEncCfg->getUsePerceptQPA() && !m_pcEncCfg->getUseRateCtrl() && pps.getUseDQP() && (slice.getCuQpDeltaSubdiv() > 0) && (split == CU_HORZ_SPLIT || split == CU_VERT_SPLIT) &&
        (currDepth == 0)) // force quad-split or no split at CTU level
#endif
    )
  {
    xCheckBestMode( tempCS, bestCS, partitioner, encTestMode );
    return;
  }

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  const bool chromaNotSplit = modeTypeParent == MODE_TYPE_ALL && modeTypeChild == MODE_TYPE_INTRA ? true : false;
  if( partitioner.treeType != TREE_D )
  {
    tempCS->treeType = TREE_L;
  }
  else
  {
    if( chromaNotSplit )
    {
      CHECK(partitioner.chType != ChannelType::LUMA, "chType must be luma");
      tempCS->treeType = partitioner.treeType = TREE_L;
    }
    else
    {
      tempCS->treeType = partitioner.treeType = TREE_D;
    }
  }
#endif

  partitioner.splitCurrArea( split, *tempCS );
  bool qgEnableChildren = partitioner.currQgEnable(); // QG possible at children level
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  bool qgChromaEnableChildren = partitioner.currQgChromaEnable(); // Chroma QG possible at children level
#endif

  m_CurrCtx++;

  tempCS->getRecoBuf().fill( 0 );

  tempCS->getPredBuf().fill(0);
  AffineMVInfo tmpMVInfo;
  bool isAffMVInfoSaved;
#if GDR_ENABLED
  AffineMVInfoSolid tmpMVInfoSolid;
  m_pcInterSearch->savePrevAffMVInfo(0, tmpMVInfo, tmpMVInfoSolid, isAffMVInfoSaved);
#else
  m_pcInterSearch->savePrevAffMVInfo(0, tmpMVInfo, isAffMVInfoSaved);
#endif
  BlkUniMvInfo tmpUniMvInfo;
  bool         isUniMvInfoSaved = false;
  if (!tempCS->slice->isIntra())
  {
    m_pcInterSearch->savePrevUniMvInfo(tempCS->area.Y(), tmpUniMvInfo, isUniMvInfoSaved);
  }
#if INTER_LIC
  BlkUniMvInfo tmpUniMvInfoLIC;
  bool         isUniMvInfoSavedLIC = false;
  if (tempCS->slice->getUseLIC() && !tempCS->slice->isIntra())
  {
    m_pcInterSearch->swapUniMvBuffer();
    m_pcInterSearch->savePrevUniMvInfo(tempCS->area.Y(), tmpUniMvInfoLIC, isUniMvInfoSavedLIC);
    m_pcInterSearch->swapUniMvBuffer();
  }
#endif
  do
  {
    const auto &subCUArea  = partitioner.currArea();

    if( tempCS->picture->Y().contains( subCUArea.lumaPos() ) )
    {
      const unsigned wIdx    = gp_sizeIdxInfo->idxFrom( subCUArea.lwidth () );
      const unsigned hIdx    = gp_sizeIdxInfo->idxFrom( subCUArea.lheight() );

      CodingStructure *tempSubCS = m_pTempCS[wIdx][hIdx];
      CodingStructure *bestSubCS = m_pBestCS[wIdx][hIdx];

      if (partitioner.currQtDepth == 1 && partitioner.currBtDepth == 0 && partitioner.currArea().lwidth() == 64
          && partitioner.currArea().lheight() == 64)
      {
        if ((partitioner.chType == ChannelType::LUMA)
            && ((partitioner.currArea().Y().x + 63 < bestCS->picture->lwidth())
                && (partitioner.currArea().Y().y + 63 < bestCS->picture->lheight())))
        {
          m_modeCtrl->setNoSplitIntraCost(0.0);
        }
      }
#if JVET_AJ0226_MTT_SKIP
      if ((partitioner.chType == ChannelType::LUMA) && partitioner.currBtDepth == 0 && (partitioner.currArea().lwidth() == partitioner.currArea().lheight()))
      {
        if (((partitioner.currArea().Y().x + partitioner.currArea().lheight() - 1) < bestCS->picture->lwidth())
          && ((partitioner.currArea().Y().y + partitioner.currArea().lheight() - 1) < bestCS->picture->lheight()))
        {
          if (partitioner.currArea().lheight() == 64)
          {
            m_modeCtrl->setNoSplitIntraCost64CU(0.0);
          }
          if (partitioner.currArea().lheight() == 32)
          {
            m_modeCtrl->setNoSplitIntraCost32CU(0.0);
          }
        }
      }
#endif 
#if JVET_AI0087_BTCUS_RESTRICTION
      if (EncCu::isLumaNonBoundaryCu(partitioner, bestCS->picture->lwidth(), bestCS->picture->lheight()))
      {
        if (partitioner.currPartLevel().split == CU_HORZ_SPLIT
          || partitioner.currPartLevel().split == CU_VERT_SPLIT)   // BTH or BTV Case
        {
          if ((partitioner.currBtDepth == 1) && (partitioner.currPartIdx() == 0))
          {
            if (partitioner.currPartLevel().split == CU_HORZ_SPLIT)
            {
              if (partitioner.currArea().lwidth() == 128)
              {
                tempCS->btFirstPartDecs[0] = 0;
                bestCS->btFirstPartDecs[0] = 0;
              }
              else if (partitioner.currArea().lwidth() == 64)
              {
                tempCS->btFirstPartDecs[1] = 0;
                bestCS->btFirstPartDecs[1] = 0;
              }
              else if (partitioner.currArea().lwidth() == 32)
              {
                tempCS->btFirstPartDecs[2] = 0;
                bestCS->btFirstPartDecs[2] = 0;
              }
              else if (partitioner.currArea().lwidth() == 16)
              {
                tempCS->btFirstPartDecs[3] = 0;
                bestCS->btFirstPartDecs[3] = 0;
              }
            }
            else
            {
              if (partitioner.currArea().lheight() == 128)
              {
                tempCS->btFirstPartDecs[0] = 0;
                bestCS->btFirstPartDecs[0] = 0;
              }
              else if (partitioner.currArea().lheight() == 64)
              {
                tempCS->btFirstPartDecs[1] = 0;
                bestCS->btFirstPartDecs[1] = 0;
              }
              else if (partitioner.currArea().lheight() == 32)
              {
                tempCS->btFirstPartDecs[2] = 0;
                bestCS->btFirstPartDecs[2] = 0;
              }
              if (partitioner.currArea().lheight() == 16)
              {
                tempCS->btFirstPartDecs[3] = 0;
                bestCS->btFirstPartDecs[3] = 0;
              }
            }
          }
        }
      }
#endif

      tempCS->initSubStructure( *tempSubCS, partitioner.chType, subCUArea, false );
      tempCS->initSubStructure( *bestSubCS, partitioner.chType, subCUArea, false );
      tempSubCS->bestParent = bestSubCS->bestParent = bestCS;
      double newMaxCostAllowed = isLuma(partitioner.chType) ? std::min(encTestMode.maxCostAllowed, bestCS->cost - m_pcRdCost->calcRdCost(tempCS->fracBits, tempCS->dist)) : MAX_DOUBLE;
      newMaxCostAllowed = std::max(0.0, newMaxCostAllowed);
#if FAST_AFFINE_ME
      tempSubCS->isParCUSkip = bestSubCS->isParCUSkip = isCurBestSkip;
#endif
      xCompressCU(tempSubCS, bestSubCS, partitioner, newMaxCostAllowed
#if JVET_AJ0226_MTT_SKIP  
        , mttSplitFlagCabacBits
#endif
      );
      tempSubCS->bestParent = bestSubCS->bestParent = nullptr;

      if( bestSubCS->cost == MAX_DOUBLE )
      {
        CHECK( split == CU_QUAD_SPLIT, "Split decision reusing cannot skip quad split" );
        tempCS->cost = MAX_DOUBLE;
        tempCS->costDbOffset = 0;
        tempCS->useDbCost = m_pcEncCfg->getUseEncDbOpt();
        m_CurrCtx--;
        partitioner.exitCurrSplit();
        xCheckBestMode( tempCS, bestCS, partitioner, encTestMode );

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
        if (isLuma(partitioner.chType))
        {
          tempCS->motionLut = oldMotionLut;
        }
#endif
#if JVET_AD0188_CCP_MERGE
        tempCS->ccpLut  = oldCCPLut;
#endif
#if EIP
        tempCS->eipLut  = oldEipLut;
#endif
        return;
      }

      bool keepResi = KEEP_PRED_AND_RESI_SIGNALS;
      if (m_pcEncCfg->getDPF())
      {
        tempCS->useSubStructure(*bestSubCS, partitioner.chType, CS::getArea(*tempCS, subCUArea, partitioner.chType), true, true, keepResi, keepResi, true);
      }
      else
      {
        tempCS->useSubStructure(*bestSubCS, partitioner.chType, CS::getArea(*tempCS, subCUArea, partitioner.chType), KEEP_PRED_AND_RESI_SIGNALS, true, keepResi, keepResi, true);
      }

      if( partitioner.currQgEnable() )
      {
        tempCS->prevQP[partitioner.chType] = bestSubCS->prevQP[partitioner.chType];
      }

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      if( partitioner.isConsInter() )
      {
        for( int i = 0; i < bestSubCS->cus.size(); i++ )
        {
          CHECK(!CU::isInter(*bestSubCS->cus[i]), "all CUs must be inter mode in an Inter coding region (SCIPU)");
        }
      }
      else if( partitioner.isConsIntra() )
      {
        for( int i = 0; i < bestSubCS->cus.size(); i++ )
        {
          CHECK(CU::isInter(*bestSubCS->cus[i]), "all CUs must not be inter mode in an Intra coding region (SCIPU)");
        }
      }
#endif

      tempSubCS->releaseIntermediateData();
      bestSubCS->releaseIntermediateData();

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      if( !tempCS->slice->isIntra() && partitioner.isConsIntra() )
      {
        tempCS->cost = m_pcRdCost->calcRdCost( tempCS->fracBits, tempCS->dist );
        if( tempCS->cost > bestCS->cost )
        {
          tempCS->cost = MAX_DOUBLE;
          tempCS->costDbOffset = 0;
          tempCS->useDbCost = m_pcEncCfg->getUseEncDbOpt();
          m_CurrCtx--;
          partitioner.exitCurrSplit();
          if (isLuma(partitioner.chType))
          {
            tempCS->motionLut = oldMotionLut;
          }
#if JVET_AD0188_CCP_MERGE
        tempCS->ccpLut   = oldCCPLut;
#endif
          return;
        }
      }
#endif
    }
  } while( partitioner.nextPart( *tempCS ) );

  partitioner.exitCurrSplit();


  m_CurrCtx--;

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if( chromaNotSplit )
  {
    //Note: In local dual tree region, the chroma CU refers to the central luma CU's QP.
    //If the luma CU QP shall be predQP (no residual in it and before it in the QG), it must be revised to predQP before encoding the chroma CU
    //Otherwise, the chroma CU uses predQP+deltaQP in encoding but is decoded as using predQP, thus causing encoder-decoded mismatch on chroma qp.
    if( tempCS->pps->getUseDQP() )
    {
      //find parent CS that including all coded CUs in the QG before this node
      CodingStructure* qgCS = tempCS;
      bool deltaQpCodedBeforeThisNode = false;
      if( partitioner.currArea().lumaPos() != partitioner.currQgPos )
      {
        int numParentNodeToQgCS = 0;
        while( qgCS->area.lumaPos() != partitioner.currQgPos )
        {
          CHECK( qgCS->parent == nullptr, "parent of qgCS shall exsit" );
          qgCS = qgCS->parent;
          numParentNodeToQgCS++;
        }

        //check whether deltaQP has been coded (in luma CU or luma&chroma CU) before this node
        CodingStructure* parentCS = tempCS->parent;
        for( int i = 0; i < numParentNodeToQgCS; i++ )
        {
          //checking each parent
          CHECK( parentCS == nullptr, "parentCS shall exsit" );
          for( const auto &cu : parentCS->cus )
          {
            if( cu->rootCbf && !isChroma( cu->chType ) )
            {
              deltaQpCodedBeforeThisNode = true;
              break;
            }
          }
          parentCS = parentCS->parent;
        }
      }

      //revise luma CU qp before the first luma CU with residual in the SCIPU to predQP
      if( !deltaQpCodedBeforeThisNode )
      {
        //get pred QP of the QG
        const CodingUnit *cuFirst = qgCS->getCU(ChannelType::LUMA);
        CHECK( cuFirst->lumaPos() != partitioner.currQgPos, "First cu of the Qg is wrong" );
        const int predQp = CU::predictQP(*cuFirst, qgCS->prevQP[ChannelType::LUMA]);

        //revise to predQP
        int firstCuHasResidual = (int)tempCS->cus.size();
        for( int i = 0; i < tempCS->cus.size(); i++ )
        {
          if( tempCS->cus[i]->rootCbf )
          {
            firstCuHasResidual = i;
            break;
          }
        }

        for( int i = 0; i < firstCuHasResidual; i++ )
        {
          tempCS->cus[i]->qp = predQp;
        }
      }
    }
    assert( tempCS->treeType == TREE_L );
    uint32_t numCuPuTu[6];
    tempCS->picture->cs->getNumCuPuTuOffset( numCuPuTu );
    tempCS->picture->cs->useSubStructure( *tempCS, partitioner.chType, CS::getArea( *tempCS, partitioner.currArea(), partitioner.chType ), false, true, false, false, false );

    if (isChromaEnabled(tempCS->pcv->chrFormat))
    {
      partitioner.chType = ChannelType::CHROMA;
      tempCS->treeType = partitioner.treeType = TREE_C;

      m_CurrCtx++;

      const unsigned   wIdx         = gp_sizeIdxInfo->idxFrom(partitioner.currArea().lwidth());
      const unsigned   hIdx         = gp_sizeIdxInfo->idxFrom(partitioner.currArea().lheight());
      CodingStructure *tempCSChroma = m_pTempCS2[wIdx][hIdx];
      CodingStructure *bestCSChroma = m_pBestCS2[wIdx][hIdx];
      tempCS->initSubStructure(*tempCSChroma, partitioner.chType, partitioner.currArea(), false);
      tempCS->initSubStructure(*bestCSChroma, partitioner.chType, partitioner.currArea(), false);
      tempCS->treeType = TREE_D;
      xCompressCU(tempCSChroma, bestCSChroma, partitioner);

      // attach chromaCS to luma CS and update cost
      bool keepResi = KEEP_PRED_AND_RESI_SIGNALS;
      // bestCSChroma->treeType = tempCSChroma->treeType = TREE_C;
      CHECK(bestCSChroma->treeType != TREE_C || tempCSChroma->treeType != TREE_C, "wrong treeType for chroma CS");
      tempCS->useSubStructure(*bestCSChroma, partitioner.chType,
                              CS::getArea(*bestCSChroma, partitioner.currArea(), partitioner.chType),
                              KEEP_PRED_AND_RESI_SIGNALS, true, keepResi, true, true);

      // release tmp resource
      tempCSChroma->releaseIntermediateData();
      bestCSChroma->releaseIntermediateData();
      // tempCS->picture->cs->releaseIntermediateData();
      m_CurrCtx--;
    }
    tempCS->picture->cs->clearCuPuTuIdxMap( partitioner.currArea(), numCuPuTu[0], numCuPuTu[1], numCuPuTu[2], numCuPuTu + 3 );


    //recover luma tree status
    partitioner.chType   = ChannelType::LUMA;
    partitioner.treeType = TREE_D;
    partitioner.modeType = MODE_TYPE_ALL;
  }
  else
  {
    if (!qgChromaEnableChildren) // check at deepest cQG level only
    {
      xCheckChromaQPOffset( *tempCS, partitioner );
    }
  }
#endif

  // Finally, generate split-signaling bits for RD-cost check
  const PartSplit implicitSplit = partitioner.getImplicitSplit( *tempCS );

  {
    bool enforceQT = implicitSplit == CU_QUAD_SPLIT;

    // LARGE CTU bug
    if( m_pcEncCfg->getUseFastLCTU() )
    {
      unsigned minDepth = 0;
      unsigned maxDepth = floorLog2(tempCS->sps->getCTUSize()) - floorLog2(tempCS->sps->getMinQTSize(slice.getSliceType(), partitioner.chType));

      if( auto ad = dynamic_cast<AdaptiveDepthPartitioner*>( &partitioner ) )
      {
        ad->setMaxMinDepth( minDepth, maxDepth, *tempCS );
      }

      if( minDepth > partitioner.currQtDepth )
      {
        // enforce QT
        enforceQT = true;
      }
    }

    if( !enforceQT )
    {
      m_CABACEstimator->resetBits();

      m_CABACEstimator->split_cu_mode( split, *tempCS, partitioner 
#if JVET_AI0087_BTCUS_RESTRICTION
        , false
#endif
      );

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      partitioner.modeType = modeTypeParent;
      m_CABACEstimator->mode_constraint( split, *tempCS, partitioner, modeTypeChild );
#endif
      tempCS->fracBits += m_CABACEstimator->getEstFracBits(); // split bits
    }
  }

  tempCS->cost = m_pcRdCost->calcRdCost( tempCS->fracBits, tempCS->dist );

  // Check Delta QP bits for splitted structure
  if( !qgEnableChildren ) // check at deepest QG level only
  {
    xCheckDQP(*tempCS, partitioner, true);
  }

  // If the configuration being tested exceeds the maximum number of bytes for a slice / slice-segment, then
  // a proper RD evaluation cannot be performed. Therefore, termination of the
  // slice/slice-segment must be made prior to this CTU.
  // This can be achieved by forcing the decision to be that of the rpcTempCU.
  // The exception is each slice / slice-segment must have at least one CTU.
  if (bestCS->cost != MAX_DOUBLE)
  {
  }
  else
  {
    bestCS->costDbOffset = 0;
  }
  tempCS->useDbCost = m_pcEncCfg->getUseEncDbOpt();

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if( tempCS->cus.size() > 0 && modeTypeParent == MODE_TYPE_ALL && modeTypeChild == MODE_TYPE_INTER )
  {
    int areaSizeNoResiCu = 0;
    for( int k = 0; k < tempCS->cus.size(); k++ )
    {
      areaSizeNoResiCu += (tempCS->cus[k]->rootCbf == false) ? tempCS->cus[k]->lumaSize().area() : 0;
    }
    if( areaSizeNoResiCu >= (tempCS->area.lumaSize().area() >> 1) )
    {
      skipInterPass = true;
    }
  }
#endif

  splitRdCostBest[getPartSplit(encTestMode)] = tempCS->cost;
  // RD check for sub partitioned coding structure.
  xCheckBestMode( tempCS, bestCS, partitioner, encTestMode );

#if GDR_ENABLED
  if (isAffMVInfoSaved)
  {
    m_pcInterSearch->addAffMVInfo(tmpMVInfo, tmpMVInfoSolid);
  }
#else
  if (isAffMVInfoSaved)
  {
    m_pcInterSearch->addAffMVInfo(tmpMVInfo);
  }
#endif

  if (!tempCS->slice->isIntra() && isUniMvInfoSaved)
  {
    m_pcInterSearch->addUniMvInfo(tmpUniMvInfo);
  }
#if INTER_LIC
  if (!tempCS->slice->isIntra() && isUniMvInfoSavedLIC)
  {
    m_pcInterSearch->swapUniMvBuffer();
    m_pcInterSearch->addUniMvInfo(tmpUniMvInfoLIC);
    m_pcInterSearch->swapUniMvBuffer();
  }
#endif
  tempCS->motionLut = oldMotionLut;
#if JVET_AD0188_CCP_MERGE
  tempCS->ccpLut = oldCCPLut;
#endif

  tempCS->prevPLT   = oldPLT;

#if EIP
  tempCS->eipLut    = oldEipLut;
#endif

  tempCS->releaseIntermediateData();

  tempCS->prevQP[partitioner.chType] = oldPrevQp;
}
#if ENABLE_OBMC
void EncCu::xCheckRDCostInterWoOBMC(CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &partitioner, const EncTestMode& encTestMode)
{

  if (!tempCS->sps->getUseOBMC())
  {
    return;
  }

  if (m_modeCtrl->getFastDeltaQp())
  {
    if (tempCS->area.lumaSize().width > tempCS->pcv->fastDeltaQPCuMaxSize)
    {
      return; // only check necessary 2Nx2N Inter in fast deltaqp mode
    }
  }

  tempCS->initStructData(encTestMode.qp);

  const SPS &sps = *tempCS->sps;
  const unsigned wIdx = gp_sizeIdxInfo->idxFrom(tempCS->area.lwidth());
  const unsigned hIdx = gp_sizeIdxInfo->idxFrom(tempCS->area.lheight());

  CodingStructure* CSWoOBMC = m_pTempCUWoOBMC[wIdx][hIdx];

  if(CSWoOBMC->cus.size() == 0)
    return;

  CodingUnit *cu = CSWoOBMC->getCU(partitioner.chType);

  if (
    !cu->obmcFlag
    || cu->predMode == MODE_INTRA
    || cu->firstPU->mergeFlag
    || CU::isIBC(*cu)
    || cu->geoFlag
#if JVET_AG0098_AMVP_WITH_SBTMVP
    || cu->firstPU->amvpSbTmvpFlag
#endif
    )
  {
    return;
  }

  m_bestModeUpdated = tempCS->useDbCost = bestCS->useDbCost = false;

  const Distortion uiSADOBMCOff = m_pcRdCost->getDistPart(tempCS->getOrgBuf(cu->Y()), m_pPredBufWoOBMC[wIdx][hIdx].Y(),
    sps.getBitDepth(ChannelType::LUMA), COMPONENT_Y, DFunc::SAD_FULL_NBIT);
  const Distortion uiSADOBMCOn = m_pcRdCost->getDistPart(tempCS->getOrgBuf(cu->Y()), CSWoOBMC->getPredBuf(cu->Y()),
    sps.getBitDepth(ChannelType::LUMA), COMPONENT_Y,  DFunc::SAD_FULL_NBIT);

  const double    dOBMCThOff = 1.0;
  const bool   bCheckOBMCOff = uiSADOBMCOff * dOBMCThOff < uiSADOBMCOn;

  if (!bCheckOBMCOff)
  {
    return;
  }

  tempCS->copyStructure(*CSWoOBMC, partitioner.chType);
  tempCS->getPredBuf(*cu).copyFrom(m_pPredBufWoOBMC[wIdx][hIdx]);
  cu = tempCS->getCU(partitioner.chType);
  cu->obmcFlag = false;
  xEncodeInterResidual(tempCS, bestCS, partitioner, encTestMode, 0);
  if (m_bestModeUpdated && bestCS->cost != MAX_DOUBLE)
  {
    xCalDebCost(*bestCS, partitioner);
  }
}
#endif
bool EncCu::xCheckRDCostIntra(CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &partitioner, const EncTestMode& encTestMode, bool adaptiveColorTrans)
{
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  m_pcIntraSearch->resetIndicesRepresentationPnnMemories();
  m_pcIntraSearch->resetAreDimdObicPredictionsSaved();
  m_pcIntraSearch->setEvalIdx(-1);
#endif
#if SKIP_IBC_BY_INTRATMP
  m_pcIntraSearch->m_bestIntraSATDCost = MAX_DOUBLE;
  m_pcIntraSearch->m_bestIntratmpSATDCost = MAX_DOUBLE;
#endif
  double          bestInterCost             = m_modeCtrl->getBestInterCost();
  double          costSize2Nx2NmtsFirstPass = m_modeCtrl->getMtsSize2Nx2NFirstPassCost();
  bool            skipSecondMtsPass         = m_modeCtrl->getSkipSecondMtsPass();
  const SPS&      sps                       = *tempCS->sps;
#if INTRA_MTS_MAX_SIZE_CFG
  const int       maxSizeMts                = sps.getIntraMtsMaxSize();
#else
  const int       maxSizeMts                = MTS_INTRA_MAX_CU_SIZE;
#endif
  uint8_t         considerMtsSecondPass =
    (sps.getExplicitMtsIntraEnabled() && isLuma(partitioner.chType) && partitioner.currArea().lwidth() <= maxSizeMts
     && partitioner.currArea().lheight() <= maxSizeMts)
              ? 1
              : 0;

  const  CodingUnit *bestCU      = bestCS->getCU( partitioner.chType );
  Distortion interHad = m_modeCtrl->getInterHad();
#if JVET_AG0146_DIMD_ITMP_IBC
  bool isBvDimd = 0;
  Mv   bvDimd   = Mv(0, 0);
  bool bvDimdDerived = 0;
#endif
#if (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
  bool bvListDerived = 0;
#endif
#if TIMD
  TimdInfo timdInfo;
  int timdMrgCand = -1;
  TimdInfo timdMrgList[NUM_TIMD_MERGE_MODES];
  std::fill(std::begin(timdMrgList), std::end(timdMrgList), TimdInfo());
  if (isLuma(partitioner.chType))
  {
    for (int i = 0; i <= EXT_VDIA_IDX; i++)
    {
      g_timdMrgCost[i] = MAX_UINT64;
    }
  }
#endif
#if INTRA_TMP
#if JVET_AD0086_ENHANCED_INTRA_TMP
#if (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
  int tmpXdisp = 0;
  int tmpYdisp = 0;
#endif
  m_pcIntraSearch->initTmpDisp();
  m_pcIntraSearch->initTmpFlmParams();
  m_pcIntraSearch->initTmpFusionInfo();
#else
  m_pcIntraSearch->initTmpDisp();
#endif
#endif
#if SGPM
  SgpmInfo sgpmInfo;
  SgpmInfo sgpmList[SGPM_NUM];
  std::fill(std::begin(sgpmList), std::end(sgpmList), SgpmInfo());
#endif

  double dct2Cost                =   MAX_DOUBLE;
  double bestNonDCT2Cost         = MAX_DOUBLE;
  double trGrpBestCost     [ 4 ] = { MAX_DOUBLE, MAX_DOUBLE, MAX_DOUBLE, MAX_DOUBLE };
  double globalBestCost          =   MAX_DOUBLE;
  bool   bestSelFlag       [ 4 ] = { false, false, false, false };
  bool   trGrpCheck        [ 4 ] = { true, true, true, true };
  int    startMtsIdx       [ 4 ] = { 0, 1, 2, 3 };
  int    endMtsIdx         [ 4 ] = { 0, 1, 2, 3 };
#if JVET_W0103_INTRA_MTS
#if JVET_Y0142_ADAPT_INTRA_MTS
  endMtsIdx[0] = 5; //put all MTS candidates in "Grp 0"
#else
  endMtsIdx[0] = 3; //put all MTS candidates in "Grp 0"
#endif
#endif
  double trGrpStopThreshold[ 3 ] = { 1.001, 1.001, 1.001 };
  int    bestMtsFlag             =   0;
  int    bestLfnstIdx            =   0;

#if JVET_W0119_LFNST_EXTENSION
  const int tuWidth  = ( CS::isDualITree( *tempCS ) && partitioner.chType == ChannelType::CHROMA ) ? partitioner.currArea().blocks[ 1 ].width  : partitioner.currArea().lwidth();
  const int tuHeight = ( CS::isDualITree( *tempCS ) && partitioner.chType == ChannelType::CHROMA ) ? partitioner.currArea().blocks[ 1 ].height : partitioner.currArea().lheight();
  const int kerCandNum  = getUseLfnstExtSignaling(sps, tuWidth, tuHeight) ? 3 : 2;
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  const int maxLfnstIdx = (CS::isDualITree(*tempCS) && partitioner.chType == ChannelType::CHROMA && (partitioner.currArea().lwidth() < 8 || partitioner.currArea().lheight() < 8))
                             || ( partitioner.currArea().lwidth() > sps.getMaxTbSize() || partitioner.currArea().lheight() > sps.getMaxTbSize() ) ? 0 : kerCandNum;

#else
  const int maxLfnstIdx = (partitioner.isSepTree(*tempCS) && partitioner.chType == ChannelType::CHROMA && (partitioner.currArea().lwidth() < 8 || partitioner.currArea().lheight() < 8))
                             || ( partitioner.currArea().lwidth() > sps.getMaxTbSize() || partitioner.currArea().lheight() > sps.getMaxTbSize() ) ? 0 : kerCandNum;
#endif
#else
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  const int maxLfnstIdx = (CS::isDualITree(*tempCS) && partitioner.chType == ChannelType::CHROMA && (partitioner.currArea().lwidth() < 8 || partitioner.currArea().lheight() < 8))
                             || (partitioner.currArea().lwidth() > sps.getMaxTbSize() || partitioner.currArea().lheight() > sps.getMaxTbSize()) ? 0 : 2;
#else
  const int maxLfnstIdx = (partitioner.isSepTree(*tempCS) && partitioner.chType == ChannelType::CHROMA && (partitioner.currArea().lwidth() < 8 || partitioner.currArea().lheight() < 8))
                             || (partitioner.currArea().lwidth() > sps.getMaxTbSize() || partitioner.currArea().lheight() > sps.getMaxTbSize()) ? 0 : 2;
#endif
#endif
#if JVET_AH0103_LOW_DELAY_LFNST_NSPT
  bool spsIntraLfnstEnabled = ( ( tempCS->slice->getSliceType() == I_SLICE && sps.getUseIntraLfnstISlice() ) ||
                                ( tempCS->slice->getSliceType() != I_SLICE && sps.getUseIntraLfnstPBSlice() ) );
#else
  bool spsIntraLfnstEnabled = sps.getUseLfnst();
#endif
  bool       skipOtherLfnst      = false;
  int        startLfnstIdx       = 0;
  int        endLfnstIdx         = spsIntraLfnstEnabled ? maxLfnstIdx : 0;
#if INTRA_TRANS_ENC_OPT
  if (m_pcEncCfg->getIntraPeriod() == 1)
  {
    CodedCUInfo    &relatedCU = ((EncModeCtrlMTnoRQT *)m_modeCtrl)->getBlkInfo(partitioner.currArea());
    if (isLuma(partitioner.chType) && relatedCU.skipLfnstTest)
    {
      endLfnstIdx = startLfnstIdx;
    }
  }
#endif
#if JVET_W0103_INTRA_MTS
  int grpNumMax = 1;
#else
  int grpNumMax = spsIntraLfnstEnabled ? m_pcEncCfg->getMtsIntraMaxCand() : 1;
#endif
  m_pcIntraSearch->invalidateBestModeCost();
  if (sps.getUseColorTrans() && !CS::isDualITree(*tempCS))
  {
    if ((m_pcEncCfg->getRGBFormatFlag() && adaptiveColorTrans) || (!m_pcEncCfg->getRGBFormatFlag() && !adaptiveColorTrans))
    {
      m_pcIntraSearch->invalidateBestRdModeFirstColorSpace();
    }
  }
#if CACHE_INTRA_PREDICTIONS
  m_pcIntraSearch->invalidateCachedPredictions();
#endif
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
  static_vector<int, 2> candModeListForTransformTmp;
#endif
#if JVET_AK0217_INTRA_MTSS
  static_vector<int, MTSS_LIST_SIZE> candModeListForTransformMtssTmp;
  static_vector<int, MTSS_LIST_SIZE> candCostListForTransformMtssTmp;
#endif
  bool foundZeroRootCbf = false;

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if (sps.getUseColorTrans())
  {
    CHECK(tempCS->treeType != TREE_D || partitioner.treeType != TREE_D, "localtree should not be applied when adaptive color transform is enabled");
    CHECK(tempCS->modeType != MODE_TYPE_ALL || partitioner.modeType != MODE_TYPE_ALL, "localtree should not be applied when adaptive color transform is enabled");
    CHECK(adaptiveColorTrans && (CS::isDualITree(*tempCS) || partitioner.chType != ChannelType::LUMA),
          "adaptive color transform cannot be applied to dual-tree");

  }
#endif

#if DIMD
  DimdInfo dimdInfo;
  ObicInfo obicInfo;
  bool dimdDerived = false;
  bool obicDerived = false;
#endif
#if JVET_AK0059_MDIP
  bool mdipDerived = false;
  int mdipMode = 0;
  int excludingMode[EXCLUDING_MODE_NUM] = {0};
#endif
  if (isLuma(partitioner.chType))
  {
    CodingUnit cu(tempCS->area);
    cu.cs      = tempCS;
    cu.slice   = tempCS->slice;
    cu.tileIdx = tempCS->pps->getTileIdx(tempCS->area.lumaPos());
    PredictionUnit pu(tempCS->area);
    pu.cu = &cu;
    pu.cs = tempCS;

#if ENABLE_OBMC
    PU::spanSCCInfo(pu);
#endif

#if DIMD
    if (cu.slice->getSPS()->getUseDimd())
    {
      const CompArea& area = cu.Y();
#if JVET_AK0059_MDIP
      IntraPrediction::deriveDimdMode(bestCS->picture->getRecoBuf(area), area, cu, true);
#else
      IntraPrediction::deriveDimdMode(bestCS->picture->getRecoBuf(area), area, cu);
#endif
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
      candModeListForTransformTmp = cu.candModeListForTransform;
#endif
      dimdDerived   = true;
      dimdInfo = cu.dimdInfo;

      if (cu.slice->getSPS()->getUseObic() && CU::isObicAvail(cu))
      {
        IntraPrediction::deriveObicMode(cu);
        obicInfo.obicIsBlend = cu.obicInfo.obicIsBlend;
        for (int i = 0; i < OBIC_FUSION_NUM; i++)
        {
          obicInfo.obicModes[i] = cu.obicInfo.obicModes[i];
          obicInfo.obicFusionWeight[i] = cu.obicInfo.obicFusionWeight[i];
        }
        obicDerived = true;
      }
    }
#endif
#if JVET_AK0217_INTRA_MTSS
    const CompArea &area = cu.Y();
    IntraPrediction::deriveDimdModeList(bestCS->picture->getRecoBuf(area), area, cu, cu.candModeListForTransformMtss, cu.candCostListForTransformMtss);
    candCostListForTransformMtssTmp = cu.candCostListForTransformMtss;
    candModeListForTransformMtssTmp = cu.candModeListForTransformMtss;
#endif

#if JVET_AK0059_MDIP
    if (CU::allowMdip(cu))
    {
      cu.firstPU = &pu;
      const CompArea &area = cu.Y();
      m_pcIntraSearch->deriveMdipMode(bestCS->picture->getRecoBuf(area), area, cu);
      mdipMode = cu.mdipMode;
      mdipDerived = true;
    }
    memcpy( excludingMode, cu.excludingMode, sizeof( excludingMode ) );
#endif
#if PDP
    std::memset(m_pcIntraSearch->m_mpmIncludedPdpMode, 0, sizeof(m_pcIntraSearch->m_mpmIncludedPdpMode));
#endif
#if SECONDARY_MPM
#if JVET_AD0085_MPM_SORTING
    if (PU::allowMPMSorted(pu))
    {
      m_pcIntraSearch->getMpmListSize() =
      PU::getIntraMPMs(pu, m_pcIntraSearch->m_intraMPM, m_pcIntraSearch->m_intraNonMPM
#if PDP
        , true
        , true
#endif
#if JVET_AD0085_MPM_SORTING || PDP
        , m_pcIntraSearch
#endif
      );
    }
    else
    {
#endif
    m_pcIntraSearch->getMpmListSize() = PU::getIntraMPMs( pu, m_pcIntraSearch->m_intraMPM, m_pcIntraSearch->m_intraNonMPM 
#if PDP
                                                        , true
                                                        , false
#endif
#if JVET_AD0085_MPM_SORTING || PDP
                                                        , m_pcIntraSearch
#endif
    );
#if JVET_AD0085_MPM_SORTING
    }
#endif
#endif
  }

#if DIMD
  m_pcIntraSearch->m_skipObicLfnstMtsPass = false;
  m_pcIntraSearch->m_skipDimdLfnstMtsPass = false;
#endif
#if EIP
  m_pcIntraSearch->m_skipEipLfnstMtsPass = false;
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  m_pcIntraSearch->m_skipNnLfnstMtsPass = false;
#endif
#if TIMD
  bool timdDerived = false;
  bool timdMrgDerived = false;
  m_pcIntraSearch->m_skipTimdLfnstMtsPass = false;
  m_pcIntraSearch->m_skipTimdMergeLfnstPass = false;
#endif
#if SGPM
  bool sgpmDerived = false;
  m_pcIntraSearch->m_skipSgpmLfnstMtsPass = false;
#endif
#if TMRL
  bool tmrlDerived = false;
#endif
#if INTRA_TRANS_ENC_OPT
  m_modeCtrl->resetLfnstCost();
#endif
#if INTRA_TMP
  bool tmpDerived = 0;
#endif
#if INTRA_CHROMA_CCCM
  if (tempCS->slice->getSPS()->getUseCccm())
  {
    m_pcIntraSearch->m_firstTransformCccmSatd = true;
    m_pcIntraSearch->m_rdIntraChromaBestCost = MAX_DOUBLE;
    for (int ccpModeIdx = 0; ccpModeIdx < TOTAL_NUM_CCCM_MODES; ccpModeIdx++)
    {
      m_pcIntraSearch->m_rdCccmModeEnabled[ccpModeIdx] = true;
      m_pcIntraSearch->m_rdCccmBestCost[ccpModeIdx] = MAX_DOUBLE;
    }

    CodingUnit cu(tempCS->area);
    cu.cs = tempCS;
    cu.slice = tempCS->slice;
    cu.tileIdx = tempCS->pps->getTileIdx(tempCS->area.lumaPos());
    PredictionUnit pu(tempCS->area);
    pu.cu = &cu;
    pu.cs = tempCS;
    CodingStructure &cs = *cu.cs;
    const UnitArea localUnitArea(cs.area.chromaFormat, Area(0, 0, (pu.Cb().width) << 1, (pu.Cb().height) << 1));
    for (int ccpIdx = 0; ccpIdx < NUM_CCP_MODES_IN_CCCM; ccpIdx++)
    {
      for (int cccmIdx = 0; cccmIdx < NUM_CCCM_MODES; cccmIdx++)
      {
        m_pcIntraSearch->m_cccmStorageTemp[ccpIdx][cccmIdx] = m_pcIntraSearch->m_cccmStorage[ccpIdx][cccmIdx].getBuf(localUnitArea);
      }
    }
  }  
#endif
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  //if (tempCS->slice->getSPS()->getUseDdCcpFusion())
  {
    m_pcIntraSearch->m_skipDdCcpListConstruction = false;
    m_pcIntraSearch->firstTransformDdccp = true;
    CodingUnit cu(tempCS->area);
    cu.cs = tempCS;
    cu.slice = tempCS->slice;
    cu.tileIdx = tempCS->pps->getTileIdx(tempCS->area.lumaPos());
    PredictionUnit pu(tempCS->area);
    pu.cu = &cu;
    pu.cs = tempCS;
    CodingStructure &cs = *cu.cs;
    const UnitArea localUnitArea(cs.area.chromaFormat, Area(0, 0, (pu.Cb().width) << 1, (pu.Cb().height) << 1));
    m_pcIntraSearch->m_ddCcpStorageTemp = m_pcIntraSearch->m_ddCcpStorage.getBuf(localUnitArea);

    m_pcIntraSearch->m_skipDdCcpMergeFusionList = false;
    for (int i = 0; i < 5; i++)
    {
      m_pcIntraSearch->m_ddccpMergeFusionCost[i] = MAX_DOUBLE;
    }
  }
#endif
#if JVET_AH0136_CHROMA_REORDERING
#if DIMD
  int8_t dimdChromaModes[DIMD_FUSION_NUM - 1] = { -1 };
  int8_t dimdChromaMode = -1;
#endif
  int8_t chromaList[NUM_NONLM_CHROMA_MODE] = { -1 };

  if (CS::isDualITree(*tempCS) && isChroma(partitioner.chType))
  {
    CodingUnit cu(tempCS->area);
    cu.cs = tempCS;
    cu.slice = tempCS->slice;
    cu.tileIdx = tempCS->pps->getTileIdx(tempCS->area.lumaPos());

    PredictionUnit pu(tempCS->area);
    pu.cu = &cu;
    cu.firstPU = &pu;
    pu.cs = bestCS;
    cu.cs = bestCS;

    const CompArea areaCb = tempCS->area.Cb();
    const CompArea areaCr = tempCS->area.Cr();
    const CompArea lumaArea = CompArea(COMPONENT_Y, (tempCS->area).chromaFormat, areaCb.lumaPos(), recalcSize((tempCS->area).chromaFormat, ChannelType::CHROMA, ChannelType::LUMA, areaCb.size()));
#if DIMD
    IntraPrediction::deriveDimdChromaMode(bestCS->picture->getRecoBuf(lumaArea), bestCS->picture->getRecoBuf(areaCb), bestCS->picture->getRecoBuf(areaCr), lumaArea, areaCb, areaCr, cu);
    dimdChromaMode = cu.dimdChromaMode;
#endif
    if (tempCS->slice->getSPS()->getUseChromaReordering() && cu.cs->slice->isIntra())
    {
      m_pcIntraSearch->deriveNonCcpChromaModes(bestCS->picture->getRecoBuf(lumaArea), bestCS->picture->getRecoBuf(areaCb), bestCS->picture->getRecoBuf(areaCr), lumaArea, areaCb, areaCr, cu, pu, m_pcInterSearch);

      memcpy( chromaList, cu.chromaList, sizeof( *chromaList ) * NUM_NONLM_CHROMA_MODE );
#if DIMD
      memcpy( dimdChromaModes, cu.dimdChromaModes, sizeof( *dimdChromaModes ) * 5 );
#endif
    }
  }
#endif

#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  m_pcIntraSearch->m_skipCcpMergeAdjustSatd = false;
  m_pcIntraSearch->m_skipCcpMergeAdjustListConstruction = false;
  m_pcIntraSearch->m_ccpMergeAdjustListSize = 0;
  m_pcIntraSearch->m_skipCcpMergeListConstruction = false;
  m_pcIntraSearch->m_ccpMergeListSize = 0;
#endif

  for( int trGrpIdx = 0; trGrpIdx < grpNumMax; trGrpIdx++ )
  {
    const uint8_t startMtsFlag = trGrpIdx > 0;
    const uint8_t endMtsFlag   = spsIntraLfnstEnabled ? considerMtsSecondPass : 0;

    if( ( trGrpIdx == 0 || ( !skipSecondMtsPass && considerMtsSecondPass ) ) && trGrpCheck[ trGrpIdx ] )
    {
      for( int lfnstIdx = startLfnstIdx; lfnstIdx <= endLfnstIdx; lfnstIdx++ )
      {
        for( uint8_t mtsFlag = startMtsFlag; mtsFlag <= endMtsFlag; mtsFlag++ )
        {
          if (sps.getUseColorTrans() && !CS::isDualITree(*tempCS))
          {
            m_pcIntraSearch->setSavedRdModeIdx(trGrpIdx*(NUM_LFNST_NUM_PER_SET * 2) + lfnstIdx * 2 + mtsFlag);
          }
          if (mtsFlag > 0 && lfnstIdx > 0)
          {
            continue;
          }
          //3) if interHad is 0, only try further modes if some intra mode was already better than inter
          if( spsIntraLfnstEnabled && m_pcEncCfg->getUsePbIntraFast() && !tempCS->slice->isIntra() && bestCU && CU::isInter( *bestCS->getCU( partitioner.chType ) ) && interHad == 0 )
          {
            continue;
          }

          tempCS->initStructData( encTestMode.qp );

          CodingUnit &cu      = tempCS->addCU( CS::getArea( *tempCS, tempCS->area, partitioner.chType ), partitioner.chType );

          partitioner.setCUData( cu );
          cu.slice            = tempCS->slice;
          cu.tileIdx          = tempCS->pps->getTileIdx( tempCS->area.lumaPos() );
          cu.skip             = false;
          cu.mmvdSkip = false;
#if ENABLE_OBMC
          cu.obmcFlag    = false;
#endif
          cu.predMode         = MODE_INTRA;
          cu.chromaQpAdj      = m_cuChromaQpOffsetIdxPlus1;
          cu.qp               = encTestMode.qp;
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
          cu.candModeListForTransform = candModeListForTransformTmp;
#endif 
#if DIMD
          cu.dimdFlag = false;
          if( dimdDerived )
          {
            cu.dimdInfo = dimdInfo;
          }

          cu.obicFlag = false;
          if (obicDerived)
          {
            cu.obicInfo.obicIsBlend = obicInfo.obicIsBlend;
            for (int i = 0; i < OBIC_FUSION_NUM; i++)
            {
              cu.obicInfo.obicModes[i] = obicInfo.obicModes[i];
              cu.obicInfo.obicFusionWeight[i] = obicInfo.obicFusionWeight[i];
            }
          }
#endif
#if JVET_AK0217_INTRA_MTSS
          cu.candModeListForTransformMtss = candModeListForTransformMtssTmp;
          cu.candCostListForTransformMtss = candCostListForTransformMtssTmp;
#endif
          cu.lfnstIdx         = lfnstIdx;
          cu.mtsFlag          = mtsFlag;
          cu.colorTransform = adaptiveColorTrans;

          CU::addPUs( cu );
#if (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
          if (bvListDerived == 0)
          {
#if JVET_AH0200_INTRA_TMP_BV_REORDER
            m_pcIntraSearch->m_bvBasedMergeCandidates.clear();
            m_pcIntraSearch->m_sgpmMvBasedMergeCandidates.clear();
#endif
            PU::getItmpMergeCandidate(*cu.firstPU, m_pcIntraSearch->m_bvBasedMergeCandidates
#if JVET_AH0200_INTRA_TMP_BV_REORDER
              , m_pcIntraSearch->m_sgpmMvBasedMergeCandidates
#endif
            );
            bvListDerived = 1;
          }
#endif
#if JVET_AG0146_DIMD_ITMP_IBC
          if (bvDimdDerived == 0)
          {
            const CompArea& area = cu.Y();
            m_pcIntraSearch->getBestNonAnglularMode(bestCS->picture->getRecoBuf(area), area, cu, m_pcIntraSearch->m_bvBasedMergeCandidates);
            isBvDimd = cu.isBvDimd;
            bvDimd = cu.bvDimd;
            bvDimdDerived = 1;
          }
          else
          {
            cu.isBvDimd = isBvDimd;
            cu.bvDimd = bvDimd;
          }
#endif
#if JVET_AK0059_MDIP
          cu.mdipFlag = false;
          if(mdipDerived)
          {
            cu.mdipMode = mdipMode;
          }
          memcpy( cu.excludingMode, excludingMode, sizeof( cu.excludingMode ) );
#endif

#if TIMD
          cu.timdFlag = false;
          if (PU::isTimdApplicable(*cu.firstPU))
          {
            if (!timdDerived)
            {
              const CompArea &area = cu.Y();
              cu.timdInfo.modes[0] = m_pcIntraSearch->deriveTimdMode(bestCS->picture->getRecoBuf(area), area, cu
#if SGPM
                                                                   , true, true
#endif
              );
              timdInfo             = cu.timdInfo;
              timdDerived          = true;
            }
            else
            {
              cu.timdInfo = timdInfo;
            }
          }
          cu.timdMrg = 0;
          if (PU::canTimdMerge(*cu.firstPU))
          {
            if (!timdMrgDerived)
            {
              const CompArea &area = cu.Y();
              m_pcIntraSearch->deriveTimdMergeModes(bestCS->picture->getRecoBuf(area), area, cu);
              for (int i = 0; i < NUM_TIMD_MERGE_MODES; i++)
              {
                timdMrgList[i] = cu.timdMrgList[i];
              }
              timdMrgCand = cu.timdMrgCand;
              timdMrgDerived = true;
            }
            else
            {
              for (int i = 0; i < NUM_TIMD_MERGE_MODES; i++)
              {
                cu.timdMrgList[i] = timdMrgList[i];
              }
              cu.timdMrgCand = timdMrgCand;
            }
          }
#endif
#if INTRA_TMP
          if (isLuma(partitioner.chType) && cu.slice->getSPS()->getUseIntraTMP())
          {
            const bool tmpAllowed = sps.getUseIntraTMP() && isLuma(partitioner.chType) && ((cu.lfnstIdx == 0) || allowLfnstWithTmp());
            const bool testTmp = tmpAllowed && (cu.lwidth() <= sps.getIntraTMPMaxSize() && cu.lheight() <= sps.getIntraTMPMaxSize());
#if INTRATMP_FAST
            CodedCUInfo &relatedCU = ((EncModeCtrlMTnoRQT *)m_modeCtrl)->getBlkInfo(partitioner.currArea());
            if (testTmp == 1 && tmpDerived == 0 && !relatedCU.skipFracTmp)
#else
            if (testTmp == 1 && tmpDerived == 0)
#endif
            {
              RefTemplateType templateType = m_pcIntraSearch->getRefTemplateType(cu, cu.blocks[COMPONENT_Y]);
              if (templateType != RefTemplateType::NO_TEMPLATE)
              {
                m_pcIntraSearch->getTargetTemplate(&cu, cu.lwidth(), cu.lheight(), templateType);
                m_pcIntraSearch->candidateSearchIntra(&cu, cu.lwidth(), cu.lheight(), templateType
#if JVET_AG0136_INTRA_TMP_LIC || (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
                                                      , true
#endif
                );
#if JVET_AG0136_INTRA_TMP_LIC
                PelBuf bufDumb;
                cu.ibcLicFlag = true;
                cu.tmpLicFlag = true;
                constexpr int licIdc = 0;
                {
                  for (int idx = 0; idx < m_pcIntraSearch->getTmpNumCandUseMR(); idx++)
                  {
                    m_pcIntraSearch->setBvMvFromMemory(cu, idx, true);
                    m_pcInterSearch->LicItmp(*(cu.firstPU), bufDumb, false);
                    m_pcIntraSearch->getMemLicParams(licIdc, idx) = m_pcInterSearch->getArrayLicParams();
                  }
                  for (int idx = m_pcIntraSearch->getTmpNumCandUseMR(); idx < MTMP_NUM; idx++)
                  {
                    m_pcIntraSearch->getMemLicParams(licIdc, idx) = m_pcIntraSearch->getMemLicParams(licIdc, idx - m_pcIntraSearch->getTmpNumCandUseMR());
                  }
                }
                cu.ibcLicFlag = false;
                cu.tmpLicFlag = false;
#endif
#if JVET_AD0086_ENHANCED_INTRA_TMP
#if !REMOVE_INTRATMP_FLM
                for (int idx = 0; idx < m_pcIntraSearch->getTmpNumCand() && idx < MTMP_NUM; idx++)
                {
                  cu.tmpIdx = idx;
                  m_pcIntraSearch->xCalTmpFlmParam(&cu, cu.lwidth(), cu.lheight(), templateType);
                }
#endif
                cu.tmpIdx = 0;
                m_pcIntraSearch->xTMPBuildFusionCandidate(cu, templateType
#if JVET_AG0136_INTRA_TMP_LIC
                                                          , false
#endif
                );
#if !JVET_AG0136_INTRA_TMP_LIC
                cu.tmpIdx = 0;
                cu.tmpFusionFlag = 0;
#endif
#endif
#if JVET_AG0136_INTRA_TMP_LIC
                m_pcIntraSearch->xTMPBuildFusionCandidate(cu, templateType, true);
#endif
              }
              tmpDerived = 1;
#if (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
              tmpXdisp = cu.tmpXdisp;
              tmpYdisp = cu.tmpYdisp;
#endif
            }
#if (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
            else
            {
              cu.tmpXdisp = tmpXdisp;
              cu.tmpYdisp = tmpYdisp;
            }
#endif
          }
#endif

#if SGPM
          cu.sgpmFlag = false;
          if (isLuma(partitioner.chType) && sps.getUseSgpm())
          {
            if (!(cu.lwidth() >= GEO_MIN_CU_SIZE_EX && cu.lheight() >= GEO_MIN_CU_SIZE_EX
              && cu.lwidth() <= GEO_MAX_CU_SIZE_EX && cu.lheight() <= GEO_MAX_CU_SIZE_EX
              && cu.lwidth() < 8 * cu.lheight() && cu.lheight() < 8 * cu.lwidth() && cu.lx() && cu.ly()
              && cu.lwidth() * cu.lheight() >= SGPM_MIN_PIX))
            {
              sgpmDerived = true;
            }
            if (!sgpmDerived)
            {
              const CompArea& area = cu.Y();
#if TIMD
              CHECK(PU::sgpmUsesTIMD(*cu.firstPU) && !timdDerived, "TIMD must be derived if needed for SGPM");
#endif
              m_pcIntraSearch->deriveSgpmModeOrdered(bestCS->picture->getRecoBuf(area), area, cu);
              for (int i = 0; i < SGPM_NUM; i++)
              {
                sgpmList[i] = cu.sgpmList[i];
              }
              sgpmDerived = true;
            }
            else
            {
              for (int i = 0; i < SGPM_NUM; i++)
              {
                cu.sgpmList[i] = sgpmList[i];
              }
            }
          }
#endif
#if TMRL
          cu.tmrlFlag = false;
          if (CU::allowTmrl(cu))
          {
            if (!tmrlDerived)
            {
              m_pcIntraSearch->getTmrlList(cu);
              tmrlDerived = true;
            }
          }
#endif
#if JVET_AH0136_CHROMA_REORDERING
          if (CS::isDualITree(*tempCS) && isChroma(partitioner.chType))
          {
#if DIMD
            cu.dimdChromaMode = dimdChromaMode;
#endif
            if (tempCS->slice->isIntra() && tempCS->slice->getSPS()->getUseChromaReordering())
            {
              for (int i = 0; i < NUM_NONLM_CHROMA_MODE; i++)
              {
                cu.chromaList[i] = chromaList[i];
              }
#if DIMD
              for (int i = 0; i < DIMD_FUSION_NUM - 1; i++)
              {
                cu.dimdChromaModes[i] = dimdChromaModes[i];
              }
#endif
            }
          }
#endif

          tempCS->interHad    = interHad;

          m_bestModeUpdated = tempCS->useDbCost = bestCS->useDbCost = false;

          bool validCandRet = false;
          if( isLuma( partitioner.chType ) )
          {
            //ISP uses the value of the best cost so far (luma if it is the fast version) to avoid test non-necessary subpartitions
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
            double bestCostSoFar = CS::isDualITree(*tempCS) ? m_modeCtrl->getBestCostWithoutSplitFlags()
                                   : bestCU && CU::isIntra(*bestCU) ? bestCS->lumaCost
                                                                    : bestCS->cost;

            if (CS::isDualITree(*tempCS) && encTestMode.maxCostAllowed < bestCostSoFar)
#else
            double bestCostSoFar = partitioner.isSepTree(*tempCS)   ? m_modeCtrl->getBestCostWithoutSplitFlags()
                                   : bestCU && CU::isIntra(*bestCU) ? bestCS->lumaCost
                                                                    : bestCS->cost;
            if (partitioner.isSepTree(*tempCS) && encTestMode.maxCostAllowed < bestCostSoFar)
#endif
            {
              bestCostSoFar = encTestMode.maxCostAllowed;
            }

            validCandRet = m_pcIntraSearch->estIntraPredLumaQT(cu, partitioner, bestCostSoFar, mtsFlag, startMtsIdx[trGrpIdx], endMtsIdx[trGrpIdx], (trGrpIdx > 0), !cu.colorTransform ? bestCS : nullptr
#if JVET_AG0136_INTRA_TMP_LIC
                                                               , m_pcInterSearch
#endif
            );

            if (!validCandRet)
            {
              continue;
            }
#if INTRA_TMP
            if (cu.tmpFlag)
            {
              PU::spanMotionInfo(*cu.firstPU);
            }
#endif
#if ENABLE_OBMC 
#if INTRA_TMP
            if (!cu.tmpFlag)
            {
#endif
               PU::spanSCCInfo(*cu.firstPU);
#if INTRA_TMP
            }
#endif
#endif
            if (sps.getUseColorTrans() && m_pcEncCfg->getRGBFormatFlag() && !CS::isDualITree(*tempCS) && !cu.colorTransform)
            {
              double curLumaCost = m_pcRdCost->calcRdCost(tempCS->fracBits, tempCS->dist);
              if (curLumaCost > bestCS->cost)
              {
                continue;
              }
            }

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
            if (!CS::isDualITree(*tempCS))
#else
            if( !partitioner.isSepTree( *tempCS ) )
#endif
            {
              tempCS->lumaCost = m_pcRdCost->calcRdCost( tempCS->fracBits, tempCS->dist );
#if CHROMA_INTRA_SPEEDUP
              if (tempCS->lumaCost > bestCostSoFar)
              {
                continue;
              }
#endif
            }

            if (m_pcEncCfg->getUsePbIntraFast() && tempCS->dist == std::numeric_limits<Distortion>::max()
                && tempCS->interHad == 0)
            {
              interHad = 0;
              // JEM assumes only perfect reconstructions can from now on beat the inter mode
              m_modeCtrl->enforceInterHad( 0 );
              continue;
            }

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
            if (!CS::isDualITree(*tempCS))
#else
            if( !partitioner.isSepTree( *tempCS ) )
#endif
            {
              if (!cu.colorTransform)
              {
                cu.cs->picture->getRecoBuf(cu.Y()).copyFrom(cu.cs->getRecoBuf(COMPONENT_Y));
                cu.cs->picture->getPredBuf(cu.Y()).copyFrom(cu.cs->getPredBuf(COMPONENT_Y));
              }
              else
              {
                cu.cs->picture->getRecoBuf(cu).copyFrom(cu.cs->getRecoBuf(cu));
                cu.cs->picture->getPredBuf(cu).copyFrom(cu.cs->getPredBuf(cu));
              }
            }
          }

          if (isChromaEnabled(tempCS->area.chromaFormat)
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
              && (partitioner.chType == ChannelType::CHROMA || !CS::isDualITree(*tempCS)) && !cu.colorTransform)
#else
              && (partitioner.chType == ChannelType::CHROMA || !cu.isSepTree()) && !cu.colorTransform)
#endif
          {
            TUIntraSubPartitioner subTuPartitioner( partitioner );

            m_pcIntraSearch->estIntraPredChromaQT(
              cu,
              partitioner
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
            , m_pcInterSearch
#endif
			  );
          }

          cu.rootCbf = false;

          for( uint32_t t = 0; t < getNumberValidTBlocks( *cu.cs->pcv ); t++ )
          {
            cu.rootCbf |= cu.firstTU->cbf[t] != 0;
          }

          if (!cu.rootCbf)
          {
            cu.colorTransform = false;
            foundZeroRootCbf = true;
          }
#if SECONDARY_MPM
          for (auto& pu : CU::traversePUs(cu))
          {
            m_pcIntraSearch->setLumaIntraPredIdx(pu);
          }
#endif

          // Get total bits for current mode: encode CU
          m_CABACEstimator->resetBits();

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
          if ((!cu.cs->slice->isIntra() || cu.cs->slice->getUseIBC())
#else
          if ((!cu.cs->slice->isIntra() || cu.cs->slice->getSPS()->getIBCFlag())
#endif
            && cu.Y().valid()
            )
          {
            m_CABACEstimator->cu_skip_flag ( cu );
          }
          m_CABACEstimator->pred_mode      ( cu );
          m_CABACEstimator->adaptive_color_transform(cu);
          m_CABACEstimator->cu_pred_data   ( cu );

          // Encode Coefficients
          CUCtx cuCtx;
          cuCtx.isDQPCoded = true;
          cuCtx.isChromaQpAdjCoded = true;
          m_CABACEstimator->cu_residual( cu, partitioner, cuCtx );

          tempCS->fracBits = m_CABACEstimator->getEstFracBits();
          tempCS->cost     = m_pcRdCost->calcRdCost(tempCS->fracBits, tempCS->dist);


          double tmpCostWithoutSplitFlags = tempCS->cost;
          xEncodeDontSplit( *tempCS, partitioner );

          xCheckDQP( *tempCS, partitioner );
          xCheckChromaQPOffset( *tempCS, partitioner );

          // Check if low frequency non-separable transform (LFNST) is too expensive
          if (lfnstIdx && !cuCtx.lfnstLastScanPos)
          {
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
            bool cbfAtZeroDepth = CS::isDualITree(*tempCS) ? cu.rootCbf
#else
            bool cbfAtZeroDepth = cu.isSepTree() ? cu.rootCbf
#endif
                                  : (isChromaEnabled(tempCS->area.chromaFormat)
                                     && std::min(cu.firstTU->blocks[1].width, cu.firstTU->blocks[1].height) < 4)
                                    ? TU::getCbfAtDepth(*cu.firstTU, COMPONENT_Y, 0)
                                    : cu.rootCbf;
#if INTRA_TRANS_ENC_OPT
            if (CS::isDualITree(*tempCS) && (isLuma(partitioner.chType)))
            {
              CHECK(cbfAtZeroDepth, "such case should be wrapped out during the RD!");
            }
#endif
            if( cbfAtZeroDepth )
            {
              tempCS->cost = MAX_DOUBLE;
              tmpCostWithoutSplitFlags = MAX_DOUBLE;
            }
          }

          if (isLuma(partitioner.chType) && cu.firstTU->mtsIdx[COMPONENT_Y] > MtsType::SKIP)
          {
            CHECK(!cuCtx.mtsLastScanPos, "MTS is disallowed to only contain DC coefficient");
          }

          if( mtsFlag == 0 && lfnstIdx == 0 )
          {
            dct2Cost = tempCS->cost;
          }
          else if (tmpCostWithoutSplitFlags < bestNonDCT2Cost)
          {
            bestNonDCT2Cost = tmpCostWithoutSplitFlags;
          }

          if( tempCS->cost < bestCS->cost )
          {
            m_modeCtrl->setBestCostWithoutSplitFlags( tmpCostWithoutSplitFlags );
          }

          if (!mtsFlag)
          {
            static_cast<double &>(costSize2Nx2NmtsFirstPass) = tempCS->cost;
          }

          if( spsIntraLfnstEnabled && !tempCS->cus.empty() )
          {
            skipOtherLfnst = m_modeCtrl->checkSkipOtherLfnst( encTestMode, tempCS, partitioner );
          }

          xCalDebCost( *tempCS, partitioner );
          tempCS->useDbCost = m_pcEncCfg->getUseEncDbOpt();


#if WCG_EXT
          DTRACE_MODE_COST( *tempCS, m_pcRdCost->getLambda( true ) );
#else
          DTRACE_MODE_COST( *tempCS, m_pcRdCost->getLambda() );
#endif
          if (sps.getUseColorTrans() && !CS::isDualITree(*tempCS))
          {
            int colorSpaceIdx = ((m_pcEncCfg->getRGBFormatFlag() && adaptiveColorTrans) || (!m_pcEncCfg->getRGBFormatFlag() && !adaptiveColorTrans)) ? 0 : 1;
            if (tempCS->cost < tempCS->tmpColorSpaceIntraCost[colorSpaceIdx])
            {
              tempCS->tmpColorSpaceIntraCost[colorSpaceIdx] = tempCS->cost;
              bestCS->tmpColorSpaceIntraCost[colorSpaceIdx] = tempCS->cost;
            }
          }
          if( !spsIntraLfnstEnabled )
          {
            xCheckBestMode( tempCS, bestCS, partitioner, encTestMode );
          }
          else
          {
            if( xCheckBestMode( tempCS, bestCS, partitioner, encTestMode ) )
            {
              trGrpBestCost[ trGrpIdx ] = globalBestCost = bestCS->cost;
              bestSelFlag  [ trGrpIdx ] = true;
              bestMtsFlag               = mtsFlag;
              bestLfnstIdx              = lfnstIdx;
              if( bestCS->cus.size() == 1 )
              {
                CodingUnit &cu = *bestCS->cus.front();
                if (cu.firstTU->mtsIdx[COMPONENT_Y] == MtsType::SKIP)
                {
                  if( ( floorLog2( cu.firstTU->blocks[ COMPONENT_Y ].width ) + floorLog2( cu.firstTU->blocks[ COMPONENT_Y ].height ) ) >= 6 )
                  {
                    endLfnstIdx = 0;
                  }
                }
              }
            }
            //now we check whether the second pass of SIZE_2Nx2N and the whole Intra SIZE_NxN should be skipped or not
            if (!mtsFlag && !tempCS->slice->isIntra() && bestCU && !CU::isIntra(*bestCU))
            {
              const double thEmtInterFastSkipIntra = 1.4; // Skip checking Intra if "2Nx2N using DCT2" is worse than best Inter mode
              if( costSize2Nx2NmtsFirstPass > thEmtInterFastSkipIntra * bestInterCost )
              {
                skipSecondMtsPass = true;
                m_modeCtrl->setSkipSecondMtsPass( true );
                break;
              }
            }
          }

        } //for emtCuFlag
        if( skipOtherLfnst )
        {
          startLfnstIdx = lfnstIdx;
          endLfnstIdx   = lfnstIdx;
          break;
        }
      } //for lfnstIdx
    } //if (!skipSecondMtsPass && considerMtsSecondPass && trGrpCheck[iGrpIdx])

    if( spsIntraLfnstEnabled && trGrpIdx < 3 )
    {
      trGrpCheck[ trGrpIdx + 1 ] = false;

      if( bestSelFlag[ trGrpIdx ] && considerMtsSecondPass )
      {
        double dCostRatio = dct2Cost / trGrpBestCost[ trGrpIdx ];
        trGrpCheck[ trGrpIdx + 1 ] = ( bestMtsFlag != 0 || bestLfnstIdx != 0 ) && dCostRatio < trGrpStopThreshold[ trGrpIdx ];
      }
    }
  } //trGrpIdx
  if(!adaptiveColorTrans)
  {
    m_modeCtrl->setBestNonDCT2Cost(bestNonDCT2Cost);
  }
#if PDP_STORAGE
  std::memset( m_pcIntraSearch->m_pdpIntraPredReady, 0, sizeof( m_pcIntraSearch->m_pdpIntraPredReady ) );
#endif
  return foundZeroRootCbf;
}


void EncCu::xCheckPLT(CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &partitioner, const EncTestMode& encTestMode)
{
  if (((partitioner.currArea().lumaSize().width * partitioner.currArea().lumaSize().height <= 16) && (isLuma(partitioner.chType)) )
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    || ((partitioner.currArea().chromaSize().width * partitioner.currArea().chromaSize().height <= 16) && (!isLuma(partitioner.chType)) && CS::isDualITree(*tempCS)))
#else
    || ((partitioner.currArea().chromaSize().width * partitioner.currArea().chromaSize().height <= 16) && (!isLuma(partitioner.chType)) && partitioner.isSepTree(*tempCS) )
    || (partitioner.isLocalSepTree(*tempCS)  && (!isLuma(partitioner.chType))  )  )
#endif
  {
    return;
  }
  tempCS->initStructData(encTestMode.qp);
  CodingUnit &cu = tempCS->addCU(CS::getArea(*tempCS, tempCS->area, partitioner.chType), partitioner.chType);
  partitioner.setCUData(cu);
  cu.slice = tempCS->slice;
  cu.tileIdx = tempCS->pps->getTileIdx(tempCS->area.lumaPos());
  cu.skip = false;
  cu.mmvdSkip = false;
  cu.predMode = MODE_PLT;
#if ENABLE_OBMC
  cu.obmcFlag    = false;
#endif
  cu.chromaQpAdj = m_cuChromaQpOffsetIdxPlus1;
  cu.qp = encTestMode.qp;
  cu.bdpcmMode   = BdpcmMode::NONE;

  tempCS->addPU(CS::getArea(*tempCS, tempCS->area, partitioner.chType), partitioner.chType);
  tempCS->addTU(CS::getArea(*tempCS, tempCS->area, partitioner.chType), partitioner.chType);
  // Search
  tempCS->dist = 0;

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if (CS::isDualITree(*tempCS))
#else
  if (cu.isSepTree())
#endif
  {
    if (isLuma(partitioner.chType))
    {
      m_pcIntraSearch->PLTSearch(*tempCS, partitioner, COMPONENT_Y, 1);
    }
    if (isChromaEnabled(tempCS->area.chromaFormat) && partitioner.chType == ChannelType::CHROMA)
    {
      m_pcIntraSearch->PLTSearch(*tempCS, partitioner, COMPONENT_Cb, 2);
    }
  }
  else
  {
    m_pcIntraSearch->PLTSearch(*tempCS, partitioner, COMPONENT_Y, getNumberValidComponents(cu.chromaFormat));
  }

#if ENABLE_OBMC
  if (isLuma( partitioner.chType ) )
  {
    PU::spanSCCInfo(*cu.firstPU);
  }
#endif
  
  m_CABACEstimator->getCtx() = m_CurrCtx->start;
  m_CABACEstimator->resetBits();
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if ((!cu.cs->slice->isIntra() || cu.cs->slice->getUseIBC())
#else
  if ((!cu.cs->slice->isIntra() || cu.cs->slice->getSPS()->getIBCFlag())
#endif
    && cu.Y().valid())
  {
    m_CABACEstimator->cu_skip_flag(cu);
  }
  m_CABACEstimator->pred_mode(cu);
  // signaling
  CUCtx cuCtx;
  cuCtx.isDQPCoded = true;
  cuCtx.isChromaQpAdjCoded = true;

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if (CS::isDualITree(*tempCS))
#else
  if (cu.isSepTree())
#endif
  {
    if (isLuma(partitioner.chType))
    {
      m_CABACEstimator->cu_palette_info(cu, COMPONENT_Y, 1, cuCtx);
    }
    if (isChromaEnabled(tempCS->area.chromaFormat) && (partitioner.chType == ChannelType::CHROMA))
    {
      m_CABACEstimator->cu_palette_info(cu, COMPONENT_Cb, 2, cuCtx);
    }
  }
  else
  {
    m_CABACEstimator->cu_palette_info(cu, COMPONENT_Y, getNumberValidComponents(cu.chromaFormat), cuCtx);
  }
  tempCS->fracBits = m_CABACEstimator->getEstFracBits();
  tempCS->cost = m_pcRdCost->calcRdCost(tempCS->fracBits, tempCS->dist);

  xEncodeDontSplit(*tempCS, partitioner);
  xCheckDQP(*tempCS, partitioner);
  xCheckChromaQPOffset( *tempCS, partitioner );
  xCalDebCost(*tempCS, partitioner);
  tempCS->useDbCost = m_pcEncCfg->getUseEncDbOpt();
  const Area currCuArea = cu.block(getFirstComponentOfChannel(partitioner.chType));
  cu.slice->m_mapPltCost[isChroma(partitioner.chType)][currCuArea.pos()][currCuArea.size()] = tempCS->cost;
#if WCG_EXT
  DTRACE_MODE_COST(*tempCS, m_pcRdCost->getLambda(true));
#else
  DTRACE_MODE_COST(*tempCS, m_pcRdCost->getLambda());
#endif
  xCheckBestMode(tempCS, bestCS, partitioner, encTestMode);


}

void EncCu::xCheckDQP( CodingStructure& cs, Partitioner& partitioner, bool bKeepCtx )
{
  CHECK( bKeepCtx && cs.cus.size() <= 1 && partitioner.getImplicitSplit( cs ) == CU_DONT_SPLIT, "bKeepCtx should only be set in split case" );
  CHECK( !bKeepCtx && cs.cus.size() > 1, "bKeepCtx should never be set for non-split case" );

  if( !cs.pps->getUseDQP() )
  {
    return;
  }

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if (CS::isDualITree(cs) && isChroma(partitioner.chType))
#else
  if (partitioner.isSepTree(cs) && isChroma(partitioner.chType))
#endif
  {
    return;
  }

  if( !partitioner.currQgEnable() ) // do not consider split or leaf/not leaf QG condition (checked by caller)
  {
    return;
  }


  CodingUnit* cuFirst = cs.getCU( partitioner.chType );

  CHECK( !cuFirst, "No CU available" );

  bool hasResidual = false;
  for( const auto &cu : cs.cus )
  {
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if (cu->rootCbf)
#else
    //not include the chroma CU because chroma CU is decided based on corresponding luma QP and deltaQP is not signaled at chroma CU
    if( cu->rootCbf && !isChroma( cu->chType ))
#endif
    {
      hasResidual = true;
      break;
    }
  }

  int predQP = CU::predictQP(*cuFirst, cs.prevQP[partitioner.chType]);

  if( hasResidual )
  {
    TempCtx ctxTemp(m_ctxPool);
    if (!bKeepCtx)
    {
      ctxTemp = SubCtx(Ctx::DeltaQP, m_CABACEstimator->getCtx());
    }

    m_CABACEstimator->resetBits();
    m_CABACEstimator->cu_qp_delta( *cuFirst, predQP, cuFirst->qp );

    cs.fracBits += m_CABACEstimator->getEstFracBits(); // dQP bits
    cs.cost      = m_pcRdCost->calcRdCost(cs.fracBits, cs.dist);

    if (!bKeepCtx)
    {
      m_CABACEstimator->getCtx() = SubCtx(Ctx::DeltaQP, ctxTemp);
    }

    // NOTE: reset QPs for CUs without residuals up to first coded CU
    for( const auto &cu : cs.cus )
    {
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      if (cu->rootCbf)
#else
      //not include the chroma CU because chroma CU is decided based on corresponding luma QP and deltaQP is not signaled at chroma CU
      if( cu->rootCbf && !isChroma( cu->chType ))
#endif
      {
        break;
      }
      cu->qp = predQP;
    }
  }
  else
  {
    // No residuals: reset CU QP to predicted value
    for( const auto &cu : cs.cus )
    {
      cu->qp = predQP;
    }
  }
}

void EncCu::xCheckChromaQPOffset( CodingStructure& cs, Partitioner& partitioner )
{
  // doesn't apply if CU chroma QP offset is disabled
  if( !cs.slice->getUseChromaQpAdj() )
  {
    return;
  }

  // doesn't apply to luma CUs
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if (CS::isDualITree(cs) && isLuma(partitioner.chType))
#else
  if( partitioner.isSepTree(cs) && isLuma(partitioner.chType) )
#endif
  {
    return;
  }

  // check cost only at cQG top-level (everything below shall not be influenced by adj coding: it occurs only once)
  if( !partitioner.currQgChromaEnable() )
  {
    return;
  }

  // check if chroma is coded or not
  bool isCoded = false;
  for( auto &cu : cs.cus )
  {
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    SizeType channelWidth  = !CS::isDualITree(*cu->cs) ? cu->lwidth() : cu->chromaSize().width;
    SizeType channelHeight = !CS::isDualITree(*cu->cs) ? cu->lheight() : cu->chromaSize().height;
#else
    SizeType channelWidth = !cu->isSepTree() ? cu->lwidth() : cu->chromaSize().width;
    SizeType channelHeight = !cu->isSepTree() ? cu->lheight() : cu->chromaSize().height;
#endif

    for( const TransformUnit &tu : CU::traverseTUs(*cu) )
    {
      if( tu.cbf[COMPONENT_Cb] || tu.cbf[COMPONENT_Cr] || channelWidth > 64 || channelHeight > 64)
      {
        isCoded = true;
        break;
      }
    }
    if (isCoded)
    {
      // estimate cost for coding cu_chroma_qp_offset
      TempCtx ctxTempAdjFlag(m_ctxPool);
      TempCtx ctxTempAdjIdc(m_ctxPool);
      ctxTempAdjFlag = SubCtx( Ctx::ChromaQpAdjFlag, m_CABACEstimator->getCtx() );
      ctxTempAdjIdc = SubCtx( Ctx::ChromaQpAdjIdc,   m_CABACEstimator->getCtx() );
      m_CABACEstimator->resetBits();
      m_CABACEstimator->cu_chroma_qp_offset( *cu );
      cs.fracBits += m_CABACEstimator->getEstFracBits();
      cs.cost      = m_pcRdCost->calcRdCost(cs.fracBits, cs.dist);
      m_CABACEstimator->getCtx() = SubCtx( Ctx::ChromaQpAdjFlag, ctxTempAdjFlag );
      m_CABACEstimator->getCtx() = SubCtx( Ctx::ChromaQpAdjIdc,  ctxTempAdjIdc  );
      break;
    }
    else
    {
      // chroma QP adj is forced to 0 for leading uncoded CUs
      cu->chromaQpAdj = 0;
    }
  }
}

void EncCu::xCheckRDCostHashInter( CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &partitioner, const EncTestMode& encTestMode )
{
#if ENABLE_OBMC
  double bestOBMCCost = MAX_DOUBLE;
#endif
  bool isPerfectMatch = false;

  tempCS->initStructData(encTestMode.qp);
  m_pcInterSearch->resetBufferedUniMotions();
  m_pcInterSearch->setAffineModeSelected(false);
#if INTER_LIC
  m_pcInterSearch->setDoAffineLic(true);
#endif
  CodingUnit &cu = tempCS->addCU(tempCS->area, partitioner.chType);

  partitioner.setCUData(cu);
  cu.slice = tempCS->slice;
  cu.tileIdx = tempCS->pps->getTileIdx(tempCS->area.lumaPos());
  cu.skip = false;
  cu.predMode = MODE_INTER;
  cu.chromaQpAdj = m_cuChromaQpOffsetIdxPlus1;
  cu.qp = encTestMode.qp;
#if INTER_LIC
  cu.licFlag = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  cu.licInheritPara = false;
#endif
#endif
  CU::addPUs(cu);
  cu.mmvdSkip = false;
  cu.firstPU->mmvdMergeFlag = false;

  if (m_pcInterSearch->predInterHashSearch(cu, partitioner, isPerfectMatch))
  {
    double equBcwCost = MAX_DOUBLE;

    m_bestModeUpdated = tempCS->useDbCost = bestCS->useDbCost = false;
#if ENABLE_OBMC //normal inter
    const unsigned wIdx = gp_sizeIdxInfo->idxFrom(partitioner.currArea().lwidth());
    CodingStructure *prevCS = tempCS;
    PelUnitBuf tempWoOBMCBuf = m_tempWoOBMCBuffer.subBuf(UnitAreaRelative(cu, cu));
    tempWoOBMCBuf.copyFrom(tempCS->getPredBuf(cu));
    cu.isobmcMC = true;
#if AFFINE_MC_ENHANCEMENT
    cu.obmcFlag = (cu.lwidth() * cu.lheight() < 32)
                  || (tempCS->sps->getUseOBMC() == false) ? false : true;
#else
    cu.obmcFlag = true;
#endif
    m_pcInterSearch->subBlockOBMC(*cu.firstPU);
    cu.isobmcMC = false;
#endif
    xEncodeInterResidual(tempCS, bestCS, partitioner, encTestMode, 0, 0, &equBcwCost);
#if ENABLE_OBMC // xCheckRDCostInter
    double tempCost = (prevCS == tempCS) ? tempCS->cost : bestCS->cost;
    if (m_pTempCUWoOBMC && tempCost < bestOBMCCost && tempCS->sps->getUseOBMC() == true)
    {
      const unsigned hIdx = gp_sizeIdxInfo->idxFrom(prevCS->area.lheight());
      m_pTempCUWoOBMC[wIdx][hIdx]->clearCUs();
      m_pTempCUWoOBMC[wIdx][hIdx]->clearPUs();
      m_pTempCUWoOBMC[wIdx][hIdx]->clearTUs();
      m_pTempCUWoOBMC[wIdx][hIdx]->copyStructure(*prevCS, partitioner.chType);

      m_pPredBufWoOBMC[wIdx][hIdx].copyFrom(tempWoOBMCBuf);
      m_pTempCUWoOBMC[wIdx][hIdx]->getPredBuf(cu).copyFrom(prevCS->getPredBuf(cu));
#if NNVC_USE_PRED
    m_pTempCUWoOBMC[wIdx][hIdx]->getPredBufCustom(cu).copyFrom(prevCS->getPredBufCustom(cu));
#endif
      bestOBMCCost = tempCost;
    }
#endif
    if ( m_bestModeUpdated && bestCS->cost != MAX_DOUBLE )
    {
      xCalDebCost( *bestCS, partitioner );
    }
  }
  tempCS->initStructData(encTestMode.qp);
  int minSize = std::min(cu.lwidth(), cu.lheight());
  if (minSize < 64)
  {
    isPerfectMatch = false;
  }
  m_modeCtrl->setIsHashPerfectMatch(isPerfectMatch);
}

int getDmvrMvdNum(const PredictionUnit& pu)
{
  int dx = std::max<int>(pu.lwidth() >> DMVR_SUBCU_WIDTH_LOG2, 1);
  int dy = std::max<int>(pu.lheight() >> DMVR_SUBCU_HEIGHT_LOG2, 1);
  return(dx * dy);
}
#if MULTI_HYP_PRED
void EncCu::predInterSearchAdditionalHypothesisMulti(const MEResultVec& in, MEResultVec& out, PredictionUnit& pu, const MergeCtx &mrgCtx)
{
  for (const auto& x : in)
  {
    *pu.cu = x.cu;
    pu = x.pu;
#if ENABLE_OBMC
#if AFFINE_MC_ENHANCEMENT
    pu.cu->obmcFlag = (pu.lwidth() * pu.lheight() < 32)
                      || (pu.cu->cs->sps->getUseOBMC() == false) ? false : true;
#endif
#endif

    if (pu.mergeType == MergeType::SUBPU_ATMVP)
    {
      PU::spanMotionInfo(pu, mrgCtx, true);
    }
    else if (x.cu.affine)
    {
      PU::setAllAffineMv(pu, pu.mvAffi[0][0], pu.mvAffi[0][1], pu.mvAffi[0][2], REF_PIC_LIST_0);
      PU::setAllAffineMv(pu, pu.mvAffi[1][0], pu.mvAffi[1][1], pu.mvAffi[1][2], REF_PIC_LIST_1);
    }
#if MULTI_PASS_DMVR
    else if( pu.bdmvrRefine )
    {
      m_pcInterSearch->setBdmvrSubPuMvBuf(m_mvBufBDMVR[pu.mergeIdx << 1], m_mvBufBDMVR[(pu.mergeIdx << 1) + 1]);
    }
#endif

#if GPM_EXTENSION
    pu.gpmDirMode = 0;
#endif

    m_pcInterSearch->predInterSearchAdditionalHypothesis(pu, x, x.bits, x.cost, out);
  }
}

void EncCu::xCheckRDCostInterMultiHyp2Nx2N(CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &partitioner, const EncTestMode& encTestMode)
{
  if (tempCS->area.Y().area() <= MULTI_HYP_PRED_RESTRICT_BLOCK_SIZE || std::min(tempCS->area.Y().width, tempCS->area.Y().height) < MULTI_HYP_PRED_RESTRICT_MIN_WH)
  {
    return;
  }
  const SPS &sps = *tempCS->sps;
  CHECKD(!tempCS->slice->isInterB(), "Multi Hyp only allowed in B slices");
  CHECKD(encTestMode.opts != ETO_STANDARD, "unknown encoding option to EncCu::xCheckRDCostInterMultiHyp2Nx2N()");

  if ( (m_pcEncCfg->getBaseQP() > 32) || (m_pcEncCfg->getBaseQP() > 27 && tempCS->slice->getTLayer() >= 4) )
  {
    return;
  }

  if (m_modeCtrl->getFastDeltaQp())
  {
    if (tempCS->area.lumaSize().width > tempCS->pcv->fastDeltaQPCuMaxSize)
    {
      return; // only check necessary 2Nx2N Inter in fast deltaqp mode
    }
  }
  MEResultVec mhResults;
  const auto RDCostComp = [](const MEResult &x, const MEResult &y) { return x.cost < y.cost; };

  MergeCtx mrgCtx;
  if (sps.getSbTMVPEnabledFlag())
  {
    Size bufSize = g_miScaling.scale(tempCS->area.lumaSize());
    mrgCtx.subPuMvpMiBuf = MotionBuf(m_SubPuEncMiBuf, bufSize);
  }
#if JVET_AL0160_SBSMVP
  if (sps.getSpatialMVPEnabledFlag())
  {
    Size bufSize = g_miScaling.scale(tempCS->area.lumaSize());
    for (int i = 0; i < NUM_SUB_SMVP; i++)
    {
      mrgCtx.subSpatialPuMvpMiBuf[i] = MotionBuf(m_subSpatialPuEncMiBuf[i], bufSize);
    }
  }
#endif
  
  const UnitArea localUnitArea(tempCS->area.chromaFormat, Area(0, 0, tempCS->area.Y().width, tempCS->area.Y().height));
  m_pcInterSearch->initMHPTmpBuffer(m_acMergeBuffer, m_acMergeBuffer + GEO_MAX_NUM_UNI_CANDS, GEO_MAX_NUM_UNI_CANDS, m_acGeoBlendedBuffer, GEO_MAX_TRY_WEIGHTED_SAD, localUnitArea);

  // Hadamard-based pre-search
  {
    MEResultVec base = m_baseResultsForMH;

    if (base.empty())
    { 
      return;
    }

    tempCS->initStructData(encTestMode.qp);
    CodingUnit &cu = tempCS->addCU(tempCS->area, partitioner.chType);
    PredictionUnit &pu = tempCS->addPU(cu, partitioner.chType);

    int iter = 0;
    do
    {
      MEResultVec out;
      const auto survivors = iter > 0 ? 2 : m_pcEncCfg->getNumMHPCandsToTest();

      std::stable_sort(base.begin(), base.end(), RDCostComp);
      if (base.size() > survivors)
      {
        base.resize(survivors);
      }

#if INTER_LIC
      if (iter == 0)
      {
        bool hasTwoLicOpt = false;
        bool firstLic = base.begin()->cu.licFlag;
        for (int idx = 1; idx < (int)base.size(); idx++)
        {
          if (firstLic != base[idx].cu.licFlag)
          {
            hasTwoLicOpt = true;
            break;
          }
        }
        m_pcInterSearch->m_encMhpMrgHasLic = hasTwoLicOpt;
      }
#endif

      predInterSearchAdditionalHypothesisMulti(base, out, pu, mrgCtx);
#if INTER_LIC
      m_pcInterSearch->m_encMhpMrgHasLic = false;
#endif
      mhResults.insert(mhResults.end(), out.begin(), out.end());
      base = out;

      iter++;
    } while (!base.empty());
  }
  std::stable_sort(mhResults.begin(), mhResults.end(), RDCostComp);
  for (int i = 0; i < std::min((int)mhResults.size(), m_pcEncCfg->getAddHypTries()); ++i)
  {
    tempCS->initStructData(encTestMode.qp);
    CodingUnit& cu = tempCS->addCU(tempCS->area, partitioner.chType);
    PredictionUnit& pu = tempCS->addPU(cu, partitioner.chType);
    pu = mhResults[i].pu;
    cu = mhResults[i].cu;
    cu.skip = false;
    cu.mmvdSkip = false;

    CHECKD(cu.qtDepth != partitioner.currQtDepth, "Mismatch");
    CHECKD(cu.btDepth != partitioner.currBtDepth, "Mismatch");
    CHECKD(cu.mtDepth != partitioner.currMtDepth, "Mismatch");

    bool needSpanAffine = pu.cu->affine && ((pu.mergeFlag && pu.mergeType == MergeType::DEFAULT_N) || !pu.mergeFlag);
    if (needSpanAffine)
    {
      if (pu.refIdx[0] >= 0)
      {
        PU::setAllAffineMv(pu, pu.mvAffi[0][0], pu.mvAffi[0][1], pu.mvAffi[0][2], REF_PIC_LIST_0);
      }
      if (pu.refIdx[1] >= 0)
      {
        PU::setAllAffineMv(pu, pu.mvAffi[1][0], pu.mvAffi[1][1], pu.mvAffi[1][2], REF_PIC_LIST_1);
      }
    }

#if MULTI_PASS_DMVR
    if (pu.bdmvrRefine)
    {
      m_pcInterSearch->setBdmvrSubPuMvBuf(m_mvBufBDMVR[pu.mergeIdx << 1], m_mvBufBDMVR[(pu.mergeIdx << 1) + 1]);
    }
    else
    {
      PU::spanMotionInfo(pu, mrgCtx);
    }
#else
    PU::spanMotionInfo(pu, mrgCtx);
#endif

#if MULTI_PASS_DMVR_EXTENSION
    if (PU::checkDoAffineBdofRefine(pu))
    {
      pu.availableBdofRefinedMv = AFFINE_SUBPU_BDOF_APPLY_AND_STORE_MV;
      m_pcInterSearch->setDoAffineSubPuBdof(false);
      m_pcInterSearch->setBdofSubPuMvBuf(m_mvBufEncMhpAffineBDOF);
      if (pu.mergeType == MergeType::SUBPU_ATMVP)
      {
        int bioSubPuIdx = 0;
        const int bioSubPuStrideIncr = BDOF_SUBPU_STRIDE - (int)(pu.lumaSize().width >> BDOF_SUBPU_DIM_LOG2);
        for (int yy = 0; yy < pu.lumaSize().height; yy += 4)
        {
          for (int xx = 0; xx < pu.lumaSize().width; xx += 4)
          {
            m_mvBufEncMhpAffineBDOF[bioSubPuIdx].setZero();
            bioSubPuIdx++;
          }
          bioSubPuIdx += bioSubPuStrideIncr;
        }
      }
    }
    m_pcInterSearch->motionCompensatePu(pu, REF_PIC_LIST_X, true, true);

    pu.availableBdofRefinedMv = AFFINE_SUBPU_BDOF_NOT_APPLY;
    if (m_pcInterSearch->getDoAffineSubPuBdof() == true)
    {
      PU::setAffineBdofRefinedMotion(pu, m_mvBufEncMhpAffineBDOF);
      m_pcInterSearch->setDoAffineSubPuBdof(false);
    }
#else
    m_pcInterSearch->motionCompensatePu(pu, REF_PIC_LIST_X, true, true);
#endif


#if INTER_LIC
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    m_pcInterSearch->writeLicParamToExternal(!cu.licInheritPara && cu.licFlag && !InterPrediction::disallowInterCiipLIC(cu, cu.firstPU->ciipFlag), cu.firstPU->refIdx[0], cu.firstPU->refIdx[1], true, true, cu.licScale, cu.licOffset);
#else
    m_pcInterSearch->writeLicParamToExternal(cu.licFlag && !InterPrediction::disallowInterCiipLIC(cu, cu.firstPU->ciipFlag), cu.firstPU->refIdx[0], cu.firstPU->refIdx[1], true, true, cu.licScale, cu.licOffset);
#endif
#endif

#if MULTI_PASS_DMVR
    if (pu.bdmvrRefine)
    {
#if INTER_LIC
      if (pu.cu->licFlag)
      {
        memset((void*)m_pcInterSearch->getBdofSubPuMvOffset(), 0, BDOF_SUBPU_MAX_NUM * sizeof(Mv));
#if JVET_AG0276_NLIC
        pu.mv[0] = pu.orgMv4AltLM[0];
        pu.mv[1] = pu.orgMv4AltLM[1];
#endif
      }
#endif
      PU::spanMotionInfo(pu, mrgCtx);
      PU::spanDmvrDeltaMvL0(*cu.firstPU, m_mvBufBDMVR[pu.mergeIdx << 1], m_mvBufBDMVR[(pu.mergeIdx << 1) + 1], m_pcInterSearch->getBdofSubPuMvOffset());
    }
#endif

#if ENABLE_OBMC
    if (!pu.cu->affine && pu.mergeFlag)
    {
      pu.cu->obmcFlag = true;
    }
    cu.isobmcMC = true;
    m_pcInterSearch->subBlockOBMC(pu);
    cu.isobmcMC = false;
#endif

    xEncodeInterResidual(tempCS, bestCS, partitioner, encTestMode);

  }
  if (m_bestModeUpdated)
  {
    xCalDebCost(*bestCS, partitioner);
  }
}
#endif
void EncCu::xCheckRDCostUnifiedMerge(CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &partitioner, const EncTestMode& encTestMode)
{
  const Slice &slice = *tempCS->slice;

  CHECK(slice.getSliceType() == I_SLICE, "Merge modes not available for I-slices");

  tempCS->initStructData(encTestMode.qp);

  MergeCtx mergeCtx, gpmMergeCtx;
#if GPM_EXTENSION
  AffineMergeCtx gpmAffMergeCtx;
#endif
  AffineMergeCtx affineMergeCtx;
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
  RefineTmvpSbTmvpParams*    encSbTmvpParams    = new RefineTmvpSbTmvpParams   [1/*SUB_TMVP_NUM*/];
  RefineTmvpSbTmvpSubParams* encSbTmvpSubParams = new RefineTmvpSbTmvpSubParams[1/*SUB_TMVP_NUM*/ * (tempCS->area.lumaSize().area() >> 4)];
  AffineMergeCtx affineNoSbtmvpMergeCtx;
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  AffineMergeCtx affineBMMergeCtx;
  AffineMergeCtx affineBMMergeLX[2];
  bool checkaffBmMrg = false;
#endif
#if INTER_LIC
  MergeCtx mergeCtxOppositeLic;
  AffineMergeCtx affineMergeCtxOppositeLic;
  AltLMMergeCtx altLMBRMrgCtx;
  AltLMAffineMergeCtx altLMBRAffMrgCtx;
  altLMBRAffMrgCtx.init();
#endif
#if JVET_AG0276_NLIC
  AltLMMergeCtx altLMMrgCtx;
  AltLMAffineMergeCtx altLMAffMrgCtx;
  altLMAffMrgCtx.init();
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  AltLMMergeCtx mrgCtxInherited;
#endif
#endif
#if JVET_AG0276_NLIC || JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  MergeCtx mergeOrgCtx;
#endif
#if ADAPT_DMVR
  MergeCtx bmMrgCtx;
  bool checkBmMrg = false;
#endif
  GeoComboCostList &comboList = m_comboList;
#if GPM_EXTENSION
  GeoComboCostList& comboListMmvd = m_comboListMmvd;
#endif
  const SPS &sps = *tempCS->sps;
#if JVET_AJ0085_SUBBLOCK_MERGE_MODE_EXTENSION
  CodingUnit tempCu(tempCS->area);
  tempCu.cs = tempCS;
  tempCu.slice = tempCS->slice;
  tempCu.tileIdx = tempCS->pps->getTileIdx(tempCS->area.lumaPos());
  bool affineMrgAvailSize = CU::isAffineAllowed(tempCu);
#endif

#if GPM_EXTENSION
  PelUnitBufVector<GEO_NUM_INTRA_RDO_BUFFER> geoIntraBuffer(m_pelUnitBufPool);
  uint8_t geoIntraMPMList[GEO_NUM_PARTITION_MODE][2][GEO_MAX_NUM_INTRA_CANDS];
  int8_t intraRDOBufIdx[NUM_LUMA_MODE];
  memset(intraRDOBufIdx, -1, sizeof(int8_t) * NUM_LUMA_MODE);
#endif

#if GDR_ENABLED
  bool isEncodeGdrClean = false;
  CodingStructure *cs;
#endif
  if (sps.getSbTMVPEnabledFlag())
  {
    Size bufSize = g_miScaling.scale(tempCS->area.lumaSize());
    mergeCtx.subPuMvpMiBuf = MotionBuf(m_SubPuEncMiBuf, bufSize);
#if JVET_AG0276_NLIC || JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    mergeOrgCtx.subPuMvpMiBuf = MotionBuf(m_SubPuEncMiBuf, bufSize);
#endif
    affineMergeCtx.mrgCtx = &mergeCtx;
#if INTER_LIC
    mergeCtxOppositeLic.subPuMvpMiBuf = MotionBuf(m_SubPuEncMiBuf, bufSize);
#endif
  }
#if JVET_AL0160_SBSMVP
  if (sps.getSpatialMVPEnabledFlag())
  {
    Size bufSize = g_miScaling.scale(tempCS->area.lumaSize());
    for (int i = 0; i < NUM_SUB_SMVP; i++)
    {
      mergeCtx.subSpatialPuMvpMiBuf[i] = MotionBuf(m_subSpatialPuEncMiBuf[i], bufSize);
#if JVET_AG0276_NLIC || JVET_AH0314_LIC_INHERITANCE_FOR_MRG
      mergeOrgCtx.subSpatialPuMvpMiBuf[i] = MotionBuf(m_subSpatialPuEncMiBuf[i], bufSize);
#endif
#if INTER_LIC
      mergeCtxOppositeLic.subSpatialPuMvpMiBuf[i] = MotionBuf(m_subSpatialPuEncMiBuf[i], bufSize);
#endif
    }
    affineMergeCtx.mrgCtx = &mergeCtx;
  }
#endif

#if MULTI_PASS_DMVR
  bool applyBDMVR[MRG_MAX_NUM_CANDS] = { false };
#if ADAPT_DMVR
  bool applyBDMVR4BM[(BM_MRG_MAX_NUM_CANDS << 1) << 1] = { false };
#endif
#endif
#if MULTI_PASS_DMVR_EXTENSION
  for (int i = 0; i < AFFINE_MRG_MAX_NUM_CANDS; i++)
  {
    m_doEncAffineBDOF[i] = false;
  }
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  for (int i = 0; i < AFFINE_ADAPTIVE_DMVR_MAX_CAND; i++)
  {
    m_doEncAffineBmBDOF[(i << 1) + 0] = false;
    m_doEncAffineBmBDOF[(i << 1) + 1] = false;
  }
#endif
#endif
  setMergeBestSATDCost(MAX_DOUBLE);
#if ADAPT_DMVR_FAST_TERMINATE
  m_regularDMVRCnt = 0;
#endif

#if INTER_LIC
  bool hasOppositelicMrg = false;
  bool hasOppositelicAff = false;
#endif
  PredictionUnit* pu = getPuForInterPrediction(tempCS);
  partitioner.setCUData(*pu->cu);
#if INTER_LIC
  hasOppositelicMrg = PU::hasOppositeLICFlag(*pu);
  pu->cu->affine = true;
  hasOppositelicAff = PU::hasOppositeLICFlag(*pu);
  pu->cu->affine = false;
#endif

  PU::getInterMergeCandidates(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
      m_pcInterSearch,
#endif
      *pu, mergeCtx, 0);
  PU::getInterMMVDMergeCandidates(*pu, mergeCtx);
  pu->regularMergeFlag = true;
#if JVET_AG0276_NLIC || JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  mergeOrgCtx = mergeCtx;
#endif
#if INTER_LIC
  if (hasOppositelicMrg && pu->cs->sps->getUseMergeOppositeLic())
  {
    mergeCtxOppositeLic = mergeCtx;
    mergeCtxOppositeLic.numValidMergeCand = 0;
#if JVET_AG0276_NLIC
#if SKIP_ZERO_PAD_CAND
    for (int i = 0; i < mergeCtx.numCandToTestEnc; i++)
#else
    for (int i = 0; i < mergeCtx.numValidMergeCand; i++)
#endif
#else
    for (int i = 0; i < pu->cs->sps->getMaxNumOppositeLicMergeCand(); i++)
#endif
    {
      mergeCtxOppositeLic.licFlags[i] = !mergeCtx.licFlags[i];
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
      mergeCtxOppositeLic.licInheritPara[i] = false;
#endif
#if BCW_LIC_COMBO_OFF
      mergeCtxOppositeLic.bcwIdx[i] = BCW_DEFAULT;
#endif
      mergeCtxOppositeLic.numValidMergeCand++;
      if (mergeCtxOppositeLic.numValidMergeCand == pu->cs->sps->getMaxNumOppositeLicMergeCand())
      {
        break;
      }
    }
#if SKIP_ZERO_PAD_CAND
    mergeCtxOppositeLic.numCandToTestEnc = std::min(mergeCtx.numCandToTestEnc, (int)pu->cs->sps->getMaxNumOppositeLicMergeCand());
#endif
  }
#endif
#if JVET_AG0276_NLIC
  if (pu->cs->sps->getUseAltLM() && !CU::isTLCond(*pu->cu))
  {
    PU::getAltMergeCandidates(*pu, altLMMrgCtx);
#if INTER_LIC
    if (hasOppositelicMrg && pu->cs->sps->getUseMergeOppositeLic())
    {
      PU::getAltBRMergeCandidates(*pu, altLMBRMrgCtx);
    }
#endif
  }
#endif
#if MULTI_PASS_DMVR
  if (pu->cu->cs->sps->getUseDMVR() && !pu->cu->cs->picHeader->getDmvrDisabledFlag())
  {
#if SKIP_ZERO_PAD_CAND
    for (uint32_t uiMergeCand = 0; uiMergeCand < mergeCtx.numCandToTestEnc; uiMergeCand++)
#else
    for (uint32_t uiMergeCand = 0; uiMergeCand < mergeCtx.numValidMergeCand; uiMergeCand++)
#endif
    {
 
      if (mergeCtx.interDirNeighbours[uiMergeCand] == 3)
      {
        mergeCtx.setMergeInfo(*pu, uiMergeCand);
        applyBDMVR[uiMergeCand] = PU::checkBDMVRCondition(*pu);
        if (applyBDMVR[uiMergeCand])
        {
          pu->bdmvrRefine = true;
          m_pcInterSearch->setBdmvrSubPuMvBuf(m_mvBufBDMVR[uiMergeCand << 1], m_mvBufBDMVR[(uiMergeCand << 1) + 1]);

          if (mergeCtx.xCheckSimilarMotion(pu->mergeIdx, PU::getBDMVRMvdThreshold(*pu)))
          {
            // span motion to subPU
            for (int subPuIdx = 0; subPuIdx < MAX_NUM_SUBCU_DMVR; subPuIdx++)
            {
              m_mvBufBDMVR[uiMergeCand << 1][subPuIdx]       = pu->mv[0];
              m_mvBufBDMVR[(uiMergeCand << 1) + 1][subPuIdx] = pu->mv[1];
            }
          }
          else
          {
#if ADAPT_DMVR_FAST_TERMINATE
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
            pu->bdmvrRefine = m_pcInterSearch->processBDMVR(*pu, true, &m_regularDMVRmv[0][m_regularDMVRCnt], &m_regularDMVRmv[1][m_regularDMVRCnt], uiMergeCand);
#else
            pu->bdmvrRefine = m_pcInterSearch->processBDMVR(*pu, true, &m_regularDMVRmv[0][m_regularDMVRCnt], &m_regularDMVRmv[1][m_regularDMVRCnt]);
#endif
            m_regularDMVRCnt++;
#else
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
            pu->bdmvrRefine = m_pcInterSearch->processBDMVR( *pu, uiMergeCand );
#else
            pu->bdmvrRefine = m_pcInterSearch->processBDMVR(*pu);
#endif
#endif
          }
          applyBDMVR[uiMergeCand] = pu->bdmvrRefine;
        }
      }
    }
#if ADAPT_DMVR
    checkBmMrg = PU::isBMMergeFlagCoded(*pu);
    if (checkBmMrg)
    {
      pu->bmMergeFlag = true;
      PU::getInterBMCandidates(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
        m_pcInterSearch,
#endif
          *pu, bmMrgCtx);
      if (bmMrgCtx.numValidMergeCand == 0)
      {
        checkBmMrg = false;
      }

      pu->bmMergeFlag = false;
      pu->bdmvrRefine = false;
    }
#endif
  }
#endif
#if GDR_ENABLED
  cs = pu->cs;
  isEncodeGdrClean = cs->sps->getGDREnabledFlag() && cs->pcv->isEncoder 
    && ((cs->picture->gdrParam.inGdrInterval && cs->isClean(pu->Y().topRight(), ChannelType::LUMA)) 
      || (cs->picture->gdrParam.verBoundary == -1));
#endif

  PelUnitBufVector<MRG_MAX_NUM_CANDS> mrgPredBufNoCiip(m_pelUnitBufPool);
  PelUnitBufVector<MRG_MAX_NUM_CANDS> mrgPredBufNoMvRefine(m_pelUnitBufPool);
#if GPM_EXTENSION
  PelUnitBuf geoMMVDBuf[GEO_MAX_NUM_UNI_CANDS][GPM_EXT_MMVD_MAX_REFINE_NUM];
  PelUnitBufVector<GEO_MAX_ALL_INTER_UNI_CANDS> geoBuffer(m_pelUnitBufPool);
#else
  PelUnitBufVector<MRG_MAX_NUM_CANDS> geoBuffer(m_pelUnitBufPool);
#endif
#if JVET_AG0135_AFFINE_CIIP
  PelUnitBufVector<AFFINE_MRG_MAX_NUM_CANDS> affMrgPredBuf4Ciip(m_pelUnitBufPool);
  PelUnitBufVector<AFFINE_MRG_MAX_NUM_CANDS> affMrgPredBufNoCiip(m_pelUnitBufPool);
  static_vector<bool, AFFINE_MRG_MAX_NUM_CANDS> isAffineTestedAsSkip;
#endif
  static_vector<bool, MRG_MAX_NUM_CANDS> isRegularTestedAsSkip;
  // As CIIP may be reset to regular merge when no residuals, dmvrL0mvd cannot be put into mergeItem
  Mv dmvrL0Mvd[MRG_MAX_NUM_CANDS][MAX_NUM_SUBCU_DMVR];
  const int   numDmvrMvd = getDmvrMvdNum(*pu);
  bool dmvrImpreciseMv[MRG_MAX_NUM_CANDS] = { 0,0,0,0,0,0};
  const double sqrtLambdaForFirstPass = m_pcRdCost->getMotionLambda() * FRAC_BITS_SCALE;

  const UnitArea localUnitArea(tempCS->area.chromaFormat, Area(0, 0, tempCS->area.Y().width, tempCS->area.Y().height));
#if SKIP_ZERO_PAD_CAND
#if JVET_AG0276_NLIC
  for (int i = 0; i < std::max(mergeCtx.numCandToTestEnc, mergeCtxOppositeLic.numCandToTestEnc); i++)
#else
  for (int i = 0; i < mergeCtx.numCandToTestEnc; i++)
#endif
#else
#if JVET_AG0276_NLIC
  for (int i = 0; i < std::max(mergeCtx.numValidMergeCand, mergeCtxOppositeLic.numValidMergeCand); i++)
#else
  for (int i = 0; i < mergeCtx.numValidMergeCand; i++)
#endif
#endif
  {
    mrgPredBufNoCiip.push_back(m_pelUnitBufPool.getPelUnitBuf(localUnitArea));
    mrgPredBufNoMvRefine.push_back(m_pelUnitBufPool.getPelUnitBuf(localUnitArea));
    isRegularTestedAsSkip.push_back(false);
  }
#if ADAPT_DMVR
  PelUnitBufVector<(BM_MRG_MAX_NUM_CANDS << 1)> bmmrgPredBuf(m_pelUnitBufPool);
  for (int i = 0; i < (BM_MRG_MAX_NUM_CANDS << 1); i++)
  {
    bmmrgPredBuf.push_back(m_pelUnitBufPool.getPelUnitBuf(localUnitArea));
  }
#endif

  int numMergeSatdCand = bestCS->area.lumaSize().area() >= 64 ? m_pcEncCfg->getMergeRdCandQuotaRegular() : m_pcEncCfg->getMergeRdCandQuotaRegularSmallBlk();

  bool isIntrainterEnabled = sps.getUseCiip();
#if CIIP_RM_BLOCK_SIZE_CONSTRAINTS
#if CTU_256
  const int maxSize = std::min<int>( MAX_TB_SIZEY, MAX_INTRA_SIZE );

  if( bestCS->area.lwidth() * bestCS->area.lheight() < 32 || bestCS->area.lwidth() > maxSize || bestCS->area.lheight() > maxSize )
#else
  if (bestCS->area.lwidth() * bestCS->area.lheight() < 32)
#endif
#else
  if (bestCS->area.lwidth() * bestCS->area.lheight() < 64 || bestCS->area.lwidth() >= MAX_CU_SIZE || bestCS->area.lheight() >= MAX_CU_SIZE)
#endif
  {
    isIntrainterEnabled = false;
  }
  if (isIntrainterEnabled)
  {
    numMergeSatdCand += m_pcEncCfg->getMergeRdCandQuotaCiip();
  }

  if (tempCS->picHeader->getMaxNumAffineMergeCand() > 0 
#if JVET_AJ0085_SUBBLOCK_MERGE_MODE_EXTENSION
    && affineMrgAvailSize
#else
    && pu->lwidth() >= 8 && pu->lheight() >= 8
#endif
    )
  {
    PU::getAffineMergeCand(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
        m_pcInterSearch, encSbTmvpParams, encSbTmvpSubParams,
#endif
        *pu, affineMergeCtx);
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
    checkaffBmMrg = PU::isAffBMMergeFlagCoded(*pu);
    if (checkaffBmMrg)
    {
      PU::getBMAffineMergeCand(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
          m_pcInterSearch,
#endif
          *pu, affineBMMergeCtx, -1);
      CHECK(affineBMMergeCtx.numValidMergeCand == 0, "this is not possible");
      affineBMMergeCtx.numValidMergeCand = AFFINE_ADAPTIVE_DMVR_MAX_CAND;
      affineBMMergeCtx.maxNumMergeCand   = AFFINE_ADAPTIVE_DMVR_MAX_CAND;
#if SKIP_ZERO_PAD_CAND
      affineBMMergeCtx.numCandToTestEnc = affineBMMergeCtx.numCandToTestEnc >= AFFINE_ADAPTIVE_DMVR_MAX_CAND - 1 ? AFFINE_ADAPTIVE_DMVR_MAX_CAND : affineBMMergeCtx.numCandToTestEnc + 1;
#endif
    }
    else
    {
      affineBMMergeCtx.numValidMergeCand = 0;
      affineBMMergeCtx.maxNumMergeCand   = 0;
    }
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
    for (int refineTmvpIdx = 0; refineTmvpIdx < affineMergeCtx.numValidMergeCand; refineTmvpIdx++)
    {
      if (affineMergeCtx.mergeType[refineTmvpIdx] == MergeType::SUBPU_ATMVP
#if JVET_AL0160_SBSMVP
          && affineMergeCtx.colIdx[refineTmvpIdx] >= 0
#endif
#if TODO_sps_config
          && (pu.cu->slice->getCheckLDC() == true || pu.cu->slice->getSPS()->getRefineTmvpCfgIdx() < 2)
#endif
          )
      {
        PU::refineTmvpGetInterMergeSubPuMvpCand(m_pcInterSearch, *pu, *affineMergeCtx.mrgCtx, encSbTmvpParams, encSbTmvpSubParams
#if JVET_AL0160_SBSMVP
                                    , affineMergeCtx.colIdx[refineTmvpIdx]
#else
                                    , 0
#endif
                                    );
      }
    }
#endif
#if JVET_AG0276_NLIC
    if (sps.getUseAffAltLM() && !CU::isTLCond(*pu->cu))
    {
      PU::getAltLMAffineMergeCand(*pu, altLMAffMrgCtx);
#if INTER_LIC
      if (hasOppositelicAff && pu->cs->sps->getUseAffMergeOppositeLic())
      {
        PU::getAltLMBRAffineMergeCand(*pu, altLMBRAffMrgCtx);
      }
#endif
    }
#endif
#if INTER_LIC
    int cntAffOppositeLic = 0;
    affineMergeCtxOppositeLic.numValidMergeCand = 0;
#if JVET_AG0276_NLIC && SKIP_ZERO_PAD_CAND
    affineMergeCtxOppositeLic.numCandToTestEnc = 0;
#endif
    if (hasOppositelicAff && pu->cs->sps->getUseAffMergeOppositeLic())
    {
#if JVET_AG0276_NLIC && SKIP_ZERO_PAD_CAND
      for (int i = 0; i < affineMergeCtx.numCandToTestEnc; i++)
#else
      for (int i = 0; i < affineMergeCtx.numValidMergeCand; i++)
#endif
      {
        if (affineMergeCtx.mergeType[i] != MergeType::SUBPU_ATMVP)
        {
          for (int mvNum = 0; mvNum < 3; mvNum++)
          {
            for (int list = 0; list < 2; list++)
            {
              affineMergeCtxOppositeLic.mvFieldNeighbours[cntAffOppositeLic][mvNum][list] = affineMergeCtx.mvFieldNeighbours[i][mvNum][list];
            }
          }
          affineMergeCtxOppositeLic.interDirNeighbours[cntAffOppositeLic] = affineMergeCtx.interDirNeighbours[i];
          affineMergeCtxOppositeLic.affineType[cntAffOppositeLic] = affineMergeCtx.affineType[i];
          affineMergeCtxOppositeLic.mergeType[cntAffOppositeLic] = affineMergeCtx.mergeType[i];
#if BCW_LIC_COMBO_OFF
          affineMergeCtxOppositeLic.bcwIdx[cntAffOppositeLic] = BCW_DEFAULT;
#else
          affineMergeCtxOppositeLic.bcwIdx[cntAffOppositeLic] = affineMergeCtx.bcwIdx[i];
#endif                                                  
          affineMergeCtxOppositeLic.licFlags[cntAffOppositeLic] = !affineMergeCtx.licFlags[i];
#if JVET_AG0276_NLIC
          affineMergeCtxOppositeLic.altLMFlag[cntAffOppositeLic] = affineMergeCtx.altLMFlag[i];
          affineMergeCtxOppositeLic.altLMParaNeighbours[cntAffOppositeLic] = affineMergeCtx.altLMParaNeighbours[i];
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
          affineMergeCtxOppositeLic.licInheritPara[cntAffOppositeLic] = false;
#endif
#if ENABLE_OBMC
          affineMergeCtxOppositeLic.obmcFlags[cntAffOppositeLic] = affineMergeCtx.obmcFlags[i];
#endif
#if JVET_AL0160_SBSMVP
          affineMergeCtxOppositeLic.colIdx[cntAffOppositeLic] = affineMergeCtx.colIdx[i];
#endif
          cntAffOppositeLic++;
#if JVET_AG0276_NLIC && SKIP_ZERO_PAD_CAND
          affineMergeCtxOppositeLic.numCandToTestEnc++;
#endif
          affineMergeCtxOppositeLic.numValidMergeCand++;
          if (affineMergeCtxOppositeLic.numValidMergeCand == pu->cs->sps->getMaxNumAffineOppositeLicMergeCand())
          {
            break;
          }
        }
        else
        {
          continue;
        }
      }
#if SKIP_ZERO_PAD_CAND
      affineMergeCtxOppositeLic.numCandToTestEnc = std::min(affineMergeCtxOppositeLic.numCandToTestEnc, (int)pu->cs->sps->getMaxNumAffineOppositeLicMergeCand());
#endif
      affineMergeCtxOppositeLic.maxNumMergeCand = std::min(affineMergeCtxOppositeLic.numValidMergeCand, (int)pu->cs->sps->getMaxNumAffineOppositeLicMergeCand());
    }
#endif
    numMergeSatdCand += std::min(m_pcEncCfg->getMergeRdCandQuotaSubBlk(), affineMergeCtx.numValidMergeCand);
#if AFFINE_DMVR
    if (pu->cs->sps->getUseDMVR() && !pu->cs->picHeader->getDmvrDisabledFlag())
    {
      AffineModel affType[AFFINE_MRG_MAX_NUM_CANDS];
      Mv refinedAffineMv[AFFINE_MRG_MAX_NUM_CANDS][2][3];
      bool applyBDMVR4Affine[AFFINE_MRG_MAX_NUM_CANDS] = { false };
      for (uint32_t uiAffMergeCand = 0; uiAffMergeCand < affineMergeCtx.numValidMergeCand; uiAffMergeCand++)
      {
        if (affineMergeCtx.interDirNeighbours[uiAffMergeCand] == 3 && affineMergeCtx.mergeType[uiAffMergeCand] != MergeType::SUBPU_ATMVP)
        {
          affineMergeCtx.setAffMergeInfo(*pu, uiAffMergeCand);
#if INTER_LIC
          pu->cu->licFlag = false;
#endif
          if (PU::checkDMVR4AffineCondition(*pu))
          {
            if (!affineMergeCtx.xCheckSimilarMotion(uiAffMergeCand, PU::getBDMVRMvdThreshold(*pu)))
            {
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
              m_pcInterSearch->xProcessDMVR4Affine(*pu, slice.clpRngs(), uiAffMergeCand);
#else
              m_pcInterSearch->xProcessDMVR4Affine(*pu, slice.clpRngs());
#endif
              refinedAffineMv[uiAffMergeCand][0][0] = pu->mvAffiRefined[REF_PIC_LIST_0][0];
              refinedAffineMv[uiAffMergeCand][0][1] = pu->mvAffiRefined[REF_PIC_LIST_0][1];
              refinedAffineMv[uiAffMergeCand][0][2] = pu->mvAffiRefined[REF_PIC_LIST_0][2];
              refinedAffineMv[uiAffMergeCand][1][0] = pu->mvAffiRefined[REF_PIC_LIST_1][0];
              refinedAffineMv[uiAffMergeCand][1][1] = pu->mvAffiRefined[REF_PIC_LIST_1][1];
              refinedAffineMv[uiAffMergeCand][1][2] = pu->mvAffiRefined[REF_PIC_LIST_1][2];
              affType[uiAffMergeCand] = pu->cu->affineType;
              applyBDMVR4Affine[uiAffMergeCand] = true;
            }
          }
        }
      }

      for (uint32_t uiAffMergeCand = 0; uiAffMergeCand < affineMergeCtx.numValidMergeCand; uiAffMergeCand++)
      {
        if (applyBDMVR4Affine[uiAffMergeCand])
        {
          affineMergeCtx.mvFieldNeighbours[uiAffMergeCand][0][REF_PIC_LIST_0].mv = refinedAffineMv[uiAffMergeCand][0][0];
          affineMergeCtx.mvFieldNeighbours[uiAffMergeCand][1][REF_PIC_LIST_0].mv = refinedAffineMv[uiAffMergeCand][0][1];
          affineMergeCtx.mvFieldNeighbours[uiAffMergeCand][2][REF_PIC_LIST_0].mv = refinedAffineMv[uiAffMergeCand][0][2];
          affineMergeCtx.mvFieldNeighbours[uiAffMergeCand][0][REF_PIC_LIST_1].mv = refinedAffineMv[uiAffMergeCand][1][0];
          affineMergeCtx.mvFieldNeighbours[uiAffMergeCand][1][REF_PIC_LIST_1].mv = refinedAffineMv[uiAffMergeCand][1][1];
          affineMergeCtx.mvFieldNeighbours[uiAffMergeCand][2][REF_PIC_LIST_1].mv = refinedAffineMv[uiAffMergeCand][1][2];
          affineMergeCtx.affineType[uiAffMergeCand] = affType[uiAffMergeCand];
        }
      }
      pu->cu->affine = false;
    }
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
    if (checkaffBmMrg && affineBMMergeCtx.numValidMergeCand > 0)//PU::checkBDMVR4Affine(*pu))
    {
      affineBMMergeLX[0] = affineBMMergeCtx;
      affineBMMergeLX[1] = affineBMMergeCtx;
      CHECK(affineBMMergeLX[0].numValidMergeCand != affineBMMergeCtx.numValidMergeCand, "this is not possible");
      CHECK(affineBMMergeLX[1].numValidMergeCand != affineBMMergeCtx.numValidMergeCand, "this is not possible");
      CHECK(pu->cu->affine == true, "this is not possible");
#if INTER_LIC
      bool savedLicFlag = pu->cu->licFlag;
      pu->cu->licFlag = false;
      CHECK(pu->cu->licFlag == true, "this is not possible");
#endif
      pu->affBMMergeFlag = true;
      for (uint32_t uiAffMergeCand = 0; uiAffMergeCand < affineBMMergeCtx.numValidMergeCand; uiAffMergeCand++)
      {
        affineBMMergeCtx.setAffMergeInfo(*pu, uiAffMergeCand);
        CHECK(affineBMMergeCtx.m_indexOffset != 0, "this is not possible");
        CHECK(pu->cu->affine == false, "this is not possible");
        CHECK(pu->affBMMergeFlag == false, "this is not possible");
#if INTER_LIC
        pu->cu->licFlag = false;
#endif
        if (PU::checkDMVR4AffineCondition(*pu))
        {
          if (PU::checkBDMVR4Affine(*pu))
          {
            Mv refinedMvLX[2/*bmDir*/][2/*refList*/][3/*mvpIdx*/];
            AffineModel affTypeLX[2/*bmDir*/];
            CHECK(pu->affBMDir != 0, "this is not possible");
            m_pcInterSearch->processBDMVR4AdaptiveAffine(*pu, refinedMvLX[0], refinedMvLX[1], affTypeLX[0], affTypeLX[1]);
            for (int testAffBmDir = 0; testAffBmDir < 2; testAffBmDir++)
            {
              for (int mvpIdx = 0; mvpIdx < 3; mvpIdx++)
              {
                affineBMMergeLX[testAffBmDir].mvFieldNeighbours[uiAffMergeCand][mvpIdx][REF_PIC_LIST_0].mv = refinedMvLX[testAffBmDir][REF_PIC_LIST_0][mvpIdx];
                affineBMMergeLX[testAffBmDir].mvFieldNeighbours[uiAffMergeCand][mvpIdx][REF_PIC_LIST_1].mv = refinedMvLX[testAffBmDir][REF_PIC_LIST_1][mvpIdx];
              }
              affineBMMergeLX[testAffBmDir].affineType[uiAffMergeCand] = affTypeLX[testAffBmDir];
            }
          }
        }
      }
      pu->affBMDir = 0;
      pu->affBMMergeFlag = false;
      pu->cu->affine = false;
#if INTER_LIC
      pu->cu->licFlag = savedLicFlag;
#endif
    }
#endif
#if JVET_AG0135_AFFINE_CIIP
    for (int i = 0; i < affineMergeCtx.numValidMergeCand; i++)
    {
      affMrgPredBuf4Ciip.push_back(m_pelUnitBufPool.getPelUnitBuf(localUnitArea));
      affMrgPredBufNoCiip.push_back(m_pelUnitBufPool.getPelUnitBuf(localUnitArea));
      isAffineTestedAsSkip.push_back(false);
    }
#endif
  }

#if GPM_EXTENSION
  CodedCUInfo& relatedCU = ((EncModeCtrlMTnoRQT*)m_modeCtrl)->getBlkInfo(partitioner.currArea());
  m_gpmSecondPass = relatedCU.isGPMTested;
  if (!relatedCU.isGPMTested)
  {
    relatedCU.isGPMTested = 1;
  }
#endif

  bool toAddGpmCand = false;

  if (sps.getUseGeo() && pu->cs->slice->isInterB()
#if GPM_EXTENSION
    && !relatedCU.skipGPM
#endif
    && GEO_MIN_CU_SIZE <= pu->lwidth() && pu->lwidth() <= GEO_MAX_CU_SIZE && pu->lwidth() < 8 * pu->lheight()
    && GEO_MIN_CU_SIZE <= pu->lheight() && pu->lheight() <= GEO_MAX_CU_SIZE && pu->lheight() < 8 * pu->lwidth())
  {
    pu->mergeFlag = true;
    pu->regularMergeFlag = false;
    pu->cu->geoFlag = true;
#if GPM_EXTENSION
    PU::setGpmDirMode(*pu);
#endif
    PU::getGeoMergeCandidates(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
        m_pcInterSearch,
#endif
        *pu, gpmMergeCtx);
#if GPM_EXTENSION
    if (PU::isAffineGPMValid(*pu))
    {
      PU::getGeoAffMergeCandidates(*pu, gpmAffMergeCtx, m_pcInterSearch);
    }
#endif
    toAddGpmCand = prepareGpmComboList(gpmMergeCtx, localUnitArea, sqrtLambdaForFirstPass, comboList, geoBuffer, pu
#if GPM_EXTENSION
                                      , comboListMmvd, geoMMVDBuf, relatedCU
                                      , geoIntraMPMList, intraRDOBufIdx, geoIntraBuffer
                                      , gpmAffMergeCtx
#endif
                                      );
#if !GPM_BASE_CHANGE
    numMergeSatdCand += toAddGpmCand ? std::min(m_pcEncCfg->getMergeRdCandQuotaGpm(), (int)comboList.list.size()) : 0;
#endif
  }

  numMergeSatdCand = std::min(numMergeSatdCand, m_pcEncCfg->getMaxMergeRdCandNumTotal());

  // 1. Pass: get SATD-cost for selected candidates and reduce their count
  m_mergeItemList.resetList(numMergeSatdCand);
  if (m_pcEncCfg->getEncILOpt())
  {
    m_mergeItemList.resetBackupList(1);
  }
  const TempCtx ctxStart(m_ctxPool, m_CABACEstimator->getCtx());
#if MULTI_PASS_DMVR
  pu->bdmvrRefine = false;
#endif
  DistParam distParam;
  const bool bUseHadamard = !tempCS->slice->getDisableSATDForRD();
  // the third arguments to setDistParam is dummy and will be updated before being used
  m_pcRdCost->setDistParam(distParam, tempCS->getOrgBuf().Y(), tempCS->getOrgBuf().Y(), sps.getBitDepth(ChannelType::LUMA), COMPONENT_Y, bUseHadamard);
  addRegularCandsToPruningList(mergeCtx, localUnitArea, sqrtLambdaForFirstPass, ctxStart, numDmvrMvd, dmvrL0Mvd, dmvrImpreciseMv, mrgPredBufNoCiip,
    mrgPredBufNoMvRefine, distParam, pu
#if MULTI_PASS_DMVR
  , applyBDMVR
#endif
  );
  // CIIP needs to be checked right after regular merge as the checking is based on the best 4 regular merge cand in the mergeItemList
  if (isIntrainterEnabled)
  {
    addCiipCandsToPruningList(mergeCtx, localUnitArea, sqrtLambdaForFirstPass, ctxStart, mrgPredBufNoCiip, mrgPredBufNoMvRefine, distParam, pu);
  }

#if JVET_AG0276_NLIC
  if (pu->cs->sps->getUseAltLM() && !CU::isTLCond(*pu->cu))
  {
    addRegularAltLicCandsToPruningList(altLMMrgCtx, localUnitArea, sqrtLambdaForFirstPass, ctxStart, distParam, pu
#if INTER_LIC
                                     , false
#endif
    );
  }
#endif

#if INTER_LIC
  if (hasOppositelicMrg && pu->cs->sps->getUseMergeOppositeLic())
  {
#if SKIP_ZERO_PAD_CAND
    mergeCtxOppositeLic.numCandToTestEnc = std::min(mergeCtxOppositeLic.numCandToTestEnc, (int)pu->cs->sps->getMaxNumOppositeLicMergeCand());
#endif
    addRegularLicFlipCandsToPruningList(mergeCtxOppositeLic, localUnitArea, sqrtLambdaForFirstPass, ctxStart, distParam, pu);

#if JVET_AG0276_NLIC
    if (pu->cs->sps->getUseAltLM() && !CU::isTLCond(*pu->cu))
    {
#if INTER_LIC
      addRegularAltLicCandsToPruningList(altLMBRMrgCtx, localUnitArea, sqrtLambdaForFirstPass, ctxStart, distParam, pu
                                       , true
      );
#endif
    }
#endif
  }
#endif
  if (pu->cs->sps->getUseMMVD())
  {
    addMmvdCandsToPruningList(mergeCtx, localUnitArea, sqrtLambdaForFirstPass, ctxStart, distParam, pu);
  }
  if (affineMergeCtx.numValidMergeCand > 0
#if JVET_AJ0085_SUBBLOCK_MERGE_MODE_EXTENSION
    && affineMrgAvailSize
#endif
    )
  {
#if JVET_AG0135_AFFINE_CIIP
    addAffineCandsToPruningList(affineMergeCtx, localUnitArea, sqrtLambdaForFirstPass, ctxStart, affMrgPredBufNoCiip, affMrgPredBuf4Ciip, distParam, pu);
#else
    addAffineCandsToPruningList(affineMergeCtx, localUnitArea, sqrtLambdaForFirstPass, ctxStart, distParam, pu);
#endif
#if JVET_AG0135_AFFINE_CIIP
    if (pu->cs->sps->getUseCiipAffine() && isIntrainterEnabled)
    {
      addAffCiipCandsToPruningList(affineMergeCtx, localUnitArea, sqrtLambdaForFirstPass, ctxStart, affMrgPredBufNoCiip, affMrgPredBuf4Ciip, distParam, pu);
    }
#endif
#if JVET_AG0276_NLIC
    if (pu->cs->sps->getUseAffAltLM() && !CU::isTLCond(*pu->cu))
    {
      addAffineAltLicCandsToPruningList(altLMAffMrgCtx, localUnitArea, sqrtLambdaForFirstPass, ctxStart, distParam, pu
#if INTER_LIC
        , false
#endif
      );
    }
#endif
#if INTER_LIC
    if (hasOppositelicAff && pu->cs->sps->getUseAffMergeOppositeLic())
    {
      addAffineLicFlipCandsToPruningList(affineMergeCtxOppositeLic, localUnitArea, sqrtLambdaForFirstPass, ctxStart, distParam, pu);
#if JVET_AG0276_NLIC
      if (pu->cs->sps->getUseAffAltLM() && !CU::isTLCond(*pu->cu))
      {
        addAffineAltLicCandsToPruningList(altLMBRAffMrgCtx, localUnitArea, sqrtLambdaForFirstPass, ctxStart, distParam, pu
          , true
        );
      }
#endif
    }
#endif
#if AFFINE_MMVD
#if JVET_AL0079_AFFINE_MC_OBMC_CONDITION
    m_pcInterSearch->setEncOnly(true);
#endif
    addAffineMmvdCandsToPruningList(affineMergeCtx, localUnitArea, sqrtLambdaForFirstPass, ctxStart, distParam, pu);
#endif
#if JVET_AL0079_AFFINE_MC_OBMC_CONDITION
    m_pcInterSearch->setEncOnly(false);
#endif
  }
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  if (checkaffBmMrg && affineBMMergeCtx.numValidMergeCand > 0)
  {
    addAffineBMMergeCandsToPruningList(affineBMMergeCtx, affineBMMergeLX, localUnitArea, sqrtLambdaForFirstPass, ctxStart, distParam, pu);
  }
#endif

#if ENABLE_OBMC
#if GPM_EXTENSION
  bool gpmObmcDone[GEO_MAX_ALL_INTER_UNI_CANDS] = { false };
#else
  bool gpmObmcDone[GEO_MAX_NUM_UNI_CANDS] = { false };
#endif
#endif
  if (toAddGpmCand)
  {
#if GPM_BASE_CHANGE
    m_mergeItemList.resetGpmList(GEO_MAX_TRY_WEIGHTED_SATD);
#endif
    addGpmCandsToPruningList(gpmMergeCtx, localUnitArea, sqrtLambdaForFirstPass, ctxStart, comboList, geoBuffer, distParam, pu
#if GPM_EXTENSION
                            , comboListMmvd, geoMMVDBuf, relatedCU
                            , geoIntraMPMList, intraRDOBufIdx, geoIntraBuffer
                            , gpmAffMergeCtx
#endif
#if ENABLE_OBMC
                            , gpmObmcDone
#endif
                            );
  }

#if ADAPT_DMVR
  if (sps.getUseDMVR() && checkBmMrg)
  {
    addBMMergeCandsToPruningList(bmMrgCtx, localUnitArea, sqrtLambdaForFirstPass, ctxStart, bmmrgPredBuf, distParam, pu, applyBDMVR4BM);
  }
#endif

  if (m_pcEncCfg->getEncILOpt())
  {
    m_mergeItemList.insertBackupItemsToList();
  }

  // Try to limit number of candidates using SATD-costs
  const double threshold = m_mergeItemList.getMergeItemInList(0)->cost * MRG_FAST_RATIO;
  numMergeSatdCand = updateRdCheckingNum(threshold, numMergeSatdCand);
#if GPM_BASE_CHANGE
  double minSatdCost = m_mergeItemList.getMergeItemInList(0)->cost;

  if (toAddGpmCand)
  {
    if (m_mergeItemList.getMergeItemInGpmList(0)->cost < minSatdCost)
    {
      minSatdCost = m_mergeItemList.getMergeItemInGpmList(0)->cost;
    }
    m_mergeItemList.insertGpmItemsToList(numMergeSatdCand);
    numMergeSatdCand = (int)m_mergeItemList.size();
  }
  setMergeBestSATDCost(minSatdCost);
#else
  setMergeBestSATDCost(m_mergeItemList.getMergeItemInList(0)->cost);
#endif

#if GPM_BASE_CHANGE
#if GPM_EXTENSION
  uint8_t isGeoChromaAvail[GEO_MAX_ALL_INTER_UNI_CANDS] = { 0 };
  const int numGpmInterCand = pu->cs->sps->getNumGpmInterCand();
  uint8_t isGeoIntraChromaAvail[GEO_NUM_INTRA_RDO_BUFFER] = { 0 };
  uint8_t isGeoMMVDChromaAvail[GEO_MAX_NUM_UNI_CANDS][GPM_EXT_MMVD_MAX_REFINE_NUM] = { { 0 } };
#else
  uint8_t isGeoChromaAvail[GEO_MAX_NUM_UNI_CANDS] = { 0 };
#endif
  pu->cu->geoFlag = true;
  pu->cu->affine = false;
#if INTER_LIC
  pu->cu->licFlag = false;
#if JVET_AG0276_NLIC
  pu->cu->altLMFlag = false;
  pu->cu->altLMParaUnit.resetAltLinearModel();
  pu->cu->altLMBRParaUnit.resetAltLinearModel();
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  pu->cu->licInheritPara = false;
//  m_pcInterSearch->writeLicParamToExternal(pu->cu->licFlag, pu->refIdx[0], pu->refIdx[1], true, true, pu->cu->licScale, pu->cu->licOffset);
#endif
#endif
  pu->cu->imv = 0;
  pu->cu->bcwIdx = BCW_DEFAULT;
#if MULTI_PASS_DMVR
  pu->bdmvrRefine = false;
#endif
#if GPM_EXTENSION && MULTI_PASS_DMVR
  m_pcInterSearch->setBdmvrSubPuMvBuf(m_mvBufBDMVR4GPM[0], m_mvBufBDMVR4GPM[1]);
#endif
#if CIIP_EXTENSION
  pu->ciipPDPC = false;
#endif
#if ADAPT_DMVR
  pu->bmMergeFlag = false;
  pu->bmDir = 0;
#endif
#if ENABLE_OBMC
  m_pcInterSearch->m_obmcSLmode = 2;
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  pu->affBMMergeFlag = false;
  pu->affBMDir = 0;
#endif
  for (uint32_t mrgHadIdx = 0; (mrgHadIdx < numMergeSatdCand) && isChromaEnabled(pu->chromaFormat); mrgHadIdx++)
  {
    auto mergeItem = m_mergeItemList.getMergeItemInList(mrgHadIdx);
    if (mergeItem->mergeItemType != MergeItem::MergeItemType::GPM)
    {
      continue;
    }

    GpmMergeInfo& gpmInfo = mergeItem->gpmMrgInfo;

    for (uint8_t partIdx = 0; partIdx < 2; partIdx++)
    {
#if GPM_EXTENSION
      if (gpmInfo.isIntra[partIdx])
      {
        const uint8_t intraMode = geoIntraMPMList[gpmInfo.splitDir][partIdx][gpmInfo.mrgIdx[partIdx] - numGpmInterCand];
        const int bufIdx = intraRDOBufIdx[intraMode];
        if (isGeoIntraChromaAvail[bufIdx] == 0)
        {
          pu->gpmIntraFlag = true;

          pu->intraDir[ChannelType::CHROMA] = intraMode;
          m_pcIntraSearch->initIntraPatternChType(*pu->cu, pu->Cb());
          m_pcIntraSearch->predIntraAng(COMPONENT_Cb, geoIntraBuffer[bufIdx]->Cb(), *pu);
          m_pcIntraSearch->initIntraPatternChType(*pu->cu, pu->Cr());
          m_pcIntraSearch->predIntraAng(COMPONENT_Cr, geoIntraBuffer[bufIdx]->Cr(), *pu);

          pu->gpmIntraFlag = false;
          isGeoIntraChromaAvail[bufIdx] = 1;
        }
      }
      else
      {
        if (gpmInfo.isAffine[partIdx])
        {
          const int bufIdx = gpmInfo.mrgIdx[partIdx] + pu->cs->sps->getMaxNumGeoCand();
          if (isGeoChromaAvail[bufIdx] == 0)
          {
            gpmAffMergeCtx.setAffMergeInfo(*pu, gpmInfo.mrgIdx[partIdx]);
            if (pu->refIdx[0] >= 0)
            {
              PU::setAllAffineMv(*pu, pu->mvAffi[0][0], pu->mvAffi[0][1], pu->mvAffi[0][2], REF_PIC_LIST_0);
            }
            if (pu->refIdx[1] >= 0)
            {
              PU::setAllAffineMv(*pu, pu->mvAffi[1][0], pu->mvAffi[1][1], pu->mvAffi[1][2], REF_PIC_LIST_1);
            }
            m_pcInterSearch->motionCompensation(*pu, *geoBuffer[bufIdx], REF_PIC_LIST_X, false, true, nullptr, false);

#if ENABLE_OBMC
            PU::spanGeoMotionInfoOnePart(*pu);
            pu->cu->isobmcMC = true;
            pu->cu->obmcFlag = true;
            m_pcInterSearch->subBlockOBMC(*pu, geoBuffer[bufIdx], false, true);
            pu->cu->isobmcMC = false;
#endif
            isGeoChromaAvail[bufIdx] = 1;
          }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
          m_pcInterSearch->setLicParam(gpmAffMergeCtx.licFlags[gpmInfo.mrgIdx[partIdx]], gpmAffMergeCtx.mvFieldNeighbours[gpmInfo.mrgIdx[partIdx]][0][0].refIdx, gpmAffMergeCtx.mvFieldNeighbours[gpmInfo.mrgIdx[partIdx]][0][1].refIdx,
            true, true, gpmAffMergeCtx.licScale[gpmInfo.mrgIdx[partIdx]], gpmAffMergeCtx.licOffset[gpmInfo.mrgIdx[partIdx]], mergeItem->licScale, mergeItem->licOffset);
          mergeItem->licFlag = gpmAffMergeCtx.licFlags[gpmInfo.mrgIdx[partIdx]];
          mergeItem->licInheritPara = gpmAffMergeCtx.licFlags[gpmInfo.mrgIdx[partIdx]];
#endif
        }
        else
        {
          if (gpmInfo.isMMVD[partIdx])
          {
            const int bufMrgIdx = gpmInfo.mrgIdx[partIdx];
            const int bufMmvdIdx = gpmInfo.mmvdIdx[partIdx];
            if ( isGeoMMVDChromaAvail[bufMrgIdx][bufMmvdIdx] == 0 )
            {
              gpmMergeCtx.setGeoMmvdMergeInfo(*pu, bufMrgIdx, bufMmvdIdx);
              m_pcInterSearch->motionCompensation(*pu, geoMMVDBuf[bufMrgIdx][bufMmvdIdx], REF_PIC_LIST_X, false, true, nullptr, false);

#if ENABLE_OBMC
              PU::spanGeoMotionInfoOnePart(*pu);
              pu->cu->isobmcMC = true;
              pu->cu->obmcFlag = true;
              m_pcInterSearch->subBlockOBMC(*pu, &geoMMVDBuf[bufMrgIdx][bufMmvdIdx], false, true);
              pu->cu->isobmcMC = false;
#endif
              isGeoMMVDChromaAvail[bufMrgIdx][bufMmvdIdx] = 1;
            }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
            int desiredDir = gpmMergeCtx.interDirNeighbours[gpmInfo.mrgIdx[partIdx]];

            if (desiredDir == 3)
            {
              if (!pu->cs->slice->getCheckLDC())
              {
                desiredDir = (gpmInfo.mrgIdx[partIdx] % 2) + 1;
              }
            }
            int refIdx0 = (desiredDir & 1) ? gpmMergeCtx.mvFieldNeighbours[gpmInfo.mrgIdx[partIdx]][0].refIdx : -1;
            int refIdx1 = (desiredDir >> 1) ? gpmMergeCtx.mvFieldNeighbours[gpmInfo.mrgIdx[partIdx]][1].refIdx : -1;
            m_pcInterSearch->setLicParam(gpmMergeCtx.licFlags[gpmInfo.mrgIdx[partIdx]], refIdx0, refIdx1,
              true, true, gpmMergeCtx.licScale[gpmInfo.mrgIdx[partIdx]], gpmMergeCtx.licOffset[gpmInfo.mrgIdx[partIdx]], mergeItem->licScale, mergeItem->licOffset);
            mergeItem->licFlag = gpmMergeCtx.licFlags[gpmInfo.mrgIdx[partIdx]];
            mergeItem->licInheritPara = gpmMergeCtx.licFlags[gpmInfo.mrgIdx[partIdx]];
            mergeItem->gpmMrgInfo.gpmPartRefIdx[partIdx][0] = refIdx0;
            mergeItem->gpmMrgInfo.gpmPartRefIdx[partIdx][1] = refIdx1;
#endif
          }
          else
          {
#endif
              const int bufIdx = gpmInfo.mrgIdx[partIdx];

              if (isGeoChromaAvail[bufIdx] == 0)
              {
                gpmMergeCtx.setMergeInfo(*pu, bufIdx);

#if GPM_EXTENSION && MULTI_PASS_DMVR
              if (gpmInfo.hasRefine[partIdx])
              {
                pu->bdmvrRefine = true;
                PU::spanPuMv2DmvrBuffer(*pu, m_mvBufBDMVR4GPM[0], m_mvBufBDMVR4GPM[1]);
                ::memcpy(m_pcInterSearch->getBdofSubPuMvOffset(), m_mvBufEncBDOF4GPM[bufIdx], sizeof(Mv) * BDOF_SUBPU_MAX_NUM);
                m_pcInterSearch->setLumaBdofReady(true);
              }
#endif
              m_pcInterSearch->motionCompensation(*pu, *geoBuffer[bufIdx], REF_PIC_LIST_X, false, true, nullptr, false);
#if GPM_EXTENSION && MULTI_PASS_DMVR
              pu->bdmvrRefine = false;
              m_pcInterSearch->setLumaBdofReady(false);
#endif

#if ENABLE_OBMC
              PU::spanGeoMotionInfoOnePart(*pu
#if GPM_EXTENSION
                , gpmInfo.hasRefine[partIdx]
                , gpmInfo.hasRefine[partIdx] ? m_mvBufEncBDOF4GPM[bufIdx] : nullptr
#endif
                  );
              pu->cu->isobmcMC = true;
              pu->cu->obmcFlag = true;
#if MULTI_PASS_DMVR && GPM_EXTENSION
              pu->bdmvrRefine = gpmInfo.hasRefine[partIdx];
#endif
              m_pcInterSearch->subBlockOBMC(*pu, geoBuffer[bufIdx], false, true);
#if MULTI_PASS_DMVR && GPM_EXTENSION
              pu->bdmvrRefine = false;
#endif
              pu->cu->isobmcMC = false;
#endif
                isGeoChromaAvail[bufIdx] = 1;
              }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
            m_pcInterSearch->setLicParam(gpmMergeCtx.licFlags[gpmInfo.mrgIdx[partIdx]], gpmMergeCtx.mvFieldNeighbours[gpmInfo.mrgIdx[partIdx]][0].refIdx, gpmMergeCtx.mvFieldNeighbours[gpmInfo.mrgIdx[partIdx]][1].refIdx,
              true, true, gpmMergeCtx.licScale[gpmInfo.mrgIdx[partIdx]], gpmMergeCtx.licOffset[gpmInfo.mrgIdx[partIdx]], mergeItem->licScale, mergeItem->licOffset);
            mergeItem->licFlag = gpmMergeCtx.licFlags[gpmInfo.mrgIdx[partIdx]];
            mergeItem->licInheritPara = gpmMergeCtx.licFlags[gpmInfo.mrgIdx[partIdx]];
#if GPM_EXTENSION
            mergeItem->gpmMrgInfo.gpmPartRefIdx[partIdx][0] = gpmMergeCtx.mvFieldNeighbours[gpmInfo.mrgIdx[partIdx]][0].refIdx;
            mergeItem->gpmMrgInfo.gpmPartRefIdx[partIdx][1] = gpmMergeCtx.mvFieldNeighbours[gpmInfo.mrgIdx[partIdx]][1].refIdx;
#endif
#endif
#if GPM_EXTENSION
          }
        }
      pu->cu->affine = false;
    }
#endif
  }

#if GPM_EXTENSION
    for (uint8_t partIdx = 0; partIdx < 2; partIdx++)
    {
      pu->geoMMVDFlag[partIdx] = gpmInfo.isMMVD[partIdx];
      pu->geoMMVDIdx[partIdx]  = gpmInfo.mmvdIdx[partIdx];

      pu->gpmAffFlag[partIdx] = gpmInfo.isAffine[partIdx];
      pu->gpmDmvrRefine[partIdx] = gpmInfo.hasRefine[partIdx];
    }
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    pu->cu->licFlag = mergeItem->licFlag;
#endif
    PU::spanGeoMotionInfo(*pu, gpmMergeCtx,
#if GPM_EXTENSION
                            gpmAffMergeCtx,
#endif
                            gpmInfo.splitDir,
                            gpmInfo.mrgIdx
#if GPM_EXTENSION
      , pu->gpmDmvrRefine[0] ? m_mvBufEncBDOF4GPM[gpmInfo.mrgIdx[0]] : nullptr
      , pu->gpmDmvrRefine[1] ? m_mvBufEncBDOF4GPM[gpmInfo.mrgIdx[1]] : nullptr
#endif
    );
    mergeItem->getMvBuf(*pu).copyFrom(pu->getMotionBuf());

#if GPM_EXTENSION
    pu->cu->affine = false;
    pu->gpmDmvrRefine[0] = false;
    pu->gpmDmvrRefine[1] = false;
#endif
  }
  pu->cu->geoFlag = false;
#if ENABLE_OBMC
  m_pcInterSearch->m_obmcSLmode = 0;
#endif
#endif

  // 2. Pass: RD checking 
  tempCS->initStructData(encTestMode.qp);
  m_CABACEstimator->getCtx() = ctxStart;
  m_bestModeUpdated = tempCS->useDbCost = bestCS->useDbCost = false;
  bool bestIsSkip = false;

#if MERGE_RDO_SPEED_UP
  std::vector<double> rdCostResiPass0(numMergeSatdCand);
#endif
#if ENABLE_OBMC
  int obmcAffineCiipAllowed = -1;
#endif
  for (uint32_t noResidualPass = 0; noResidualPass < 2; noResidualPass++)
  {
    const bool forceNoResidual = noResidualPass == 1;
    for (uint32_t mrgHadIdx = 0; mrgHadIdx < numMergeSatdCand; mrgHadIdx++)
    {
      auto mergeItem = m_mergeItemList.getMergeItemInList(mrgHadIdx);
#if MERGE_RDO_SPEED_UP
      if (noResidualPass == 0)
      {
        rdCostResiPass0[mrgHadIdx] = MAX_DOUBLE;
      } 
      if (noResidualPass == 1 && rdCostResiPass0[mrgHadIdx] < MAX_DOUBLE && rdCostResiPass0[mrgHadIdx] > bestCS->cost*MERGE_RD_COST_FACTOR)
      {
        continue;
      } 
#endif
      CHECK(mergeItem == nullptr, "Wrong merge item");
      if (noResidualPass != 0 && mergeItem->mergeItemType == MergeItem::MergeItemType::CIIP) // intrainter does not support skip mode
      {
        if (isRegularTestedAsSkip[mergeItem->mergeIdx])
        {
          continue;
        }
      }
#if JVET_AG0135_AFFINE_CIIP
      if (noResidualPass != 0 && (mergeItem->mergeItemType == MergeItem::MergeItemType::AFFINECIIP || mergeItem->mergeItemType == MergeItem::MergeItemType::SBTMVPCIIP)) // intrainter does not support skip mode
      {
        if (isAffineTestedAsSkip[mergeItem->mergeIdx])
        {
          continue;
        }
      }
#endif
      if (((noResidualPass != 0) && mergeItem->noResidual) || ((noResidualPass == 0) && bestIsSkip))
      {
        continue;
      }

      pu = getPuForInterPrediction(tempCS);
      pu->dmvrImpreciseMv = false;
      partitioner.setCUData(*pu->cu);
#if ENABLE_OBMC
      if(obmcAffineCiipAllowed == -1)
      {
        obmcAffineCiipAllowed = ! (m_pcInterSearch->adaptiveObmcSccCondition(*pu) || (pu->lwidth() * pu->lheight() < 32));
      }
#endif
#if MULTI_PASS_DMVR
      CHECK(pu->bdmvrRefine == true, "This is not possible");
      const bool isDMVR = mergeItem->isBDMVR(applyBDMVR
#if ADAPT_DMVR
                                           , applyBDMVR4BM
#endif
#endif
      );

      const bool resetCiip2Regular = mergeItem->exportMergeInfo(*pu, forceNoResidual
#if MULTI_HYP_PRED
                                                              , &mergeCtx
#endif
      );
#if ENABLE_OBMC
      if (pu->cu->affine)
      {
        pu->cu->obmcFlag =
#if JVET_AG0276_NLIC
                           pu->cu->altLMFlag
          ? (
#if INTER_LIC
                           pu->affineOppositeLic ? altLMBRAffMrgCtx.obmcFlags[mergeItem->mergeIdx] :
#endif
                           altLMAffMrgCtx.obmcFlags[mergeItem->mergeIdx]) :
#endif
#if INTER_LIC
                           pu->affineOppositeLic ? affineMergeCtxOppositeLic.obmcFlags[mergeItem->mergeIdx] :
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
                           pu->affBMMergeFlag ? affineBMMergeCtx.obmcFlags[mergeItem->mergeIdx] :
#endif
                           affineMergeCtx.obmcFlags[mergeItem->mergeIdx];
      }
#endif

#if INTER_LIC
      if (!pu->cu->licFlag)
      {
        m_pcInterSearch->setDefaultLicParam(true, true, pu->cu->licScale, pu->cu->licOffset);
      }
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
      if (pu->cu->licInheritPara)
      {
        m_pcInterSearch->setLicParam(pu->cu->licFlag, pu->refIdx[0], pu->refIdx[1], true, true, mergeItem->licScale, mergeItem->licOffset, pu->cu->licScale, pu->cu->licOffset);
      }
#endif
#endif
      if (m_pcEncCfg->getMCTSEncConstraint())
      {
#if !MULTI_PASS_DMVR
        bool isDMVR = PU::checkDMVRCondition(*pu);
#endif
        if ((isDMVR && MCTSHelper::isRefBlockAtRestrictedTileBoundary(*pu)) || (!isDMVR && !(MCTSHelper::checkMvBufferForMCTSConstraint(*pu))))
        {
          // Do not use this mode
          tempCS->initStructData(encTestMode.qp);
          continue;
        }
      }

      if (mergeItem->mergeItemType == MergeItem::MergeItemType::MMVD && mergeItem->noBdofRefine)
      {
        // no BDOF refinement was made for the luma prediction, need to have luma prediction again
        mergeItem->lumaPredReady = false;
      }
#if AFFINE_MMVD
#if JVET_AL0079_AFFINE_MC_OBMC_CONDITION
      if (mergeItem->mergeItemType == MergeItem::MergeItemType::AFFINEMMVD)
#else
      if (mergeItem->mergeItemType == MergeItem::MergeItemType::AFFINEMMVD && mergeItem->useSimpleAffineMC)
#endif
      {
        mergeItem->lumaPredReady = false;
        mergeItem->chromaPredReady = false;
      }
#endif

      PelUnitBuf *predBuf1 = nullptr, *predBuf2 = nullptr;
      if (mergeItem->mergeItemType == MergeItem::MergeItemType::CIIP)
      {
        predBuf1 = mrgPredBufNoMvRefine[mergeItem->mergeIdx];
#if INTER_LIC
        m_pcInterSearch->setLicParam(pu->cu->licFlag && !InterPrediction::disallowInterCiipLIC(*pu->cu, pu->ciipFlag), pu->refIdx[0], pu->refIdx[1], true, true, mergeItem->licScale, mergeItem->licOffset, pu->cu->licScale, pu->cu->licOffset);
#endif
      }
#if JVET_AG0135_AFFINE_CIIP
      else if (mergeItem->mergeItemType == MergeItem::MergeItemType::AFFINECIIP || mergeItem->mergeItemType == MergeItem::MergeItemType::SBTMVPCIIP)
      {
        predBuf1 = affMrgPredBuf4Ciip[mergeItem->mergeIdx];
#if INTER_LIC
        m_pcInterSearch->setLicParam(pu->cu->licFlag && !InterPrediction::disallowInterCiipLIC(*pu->cu, pu->ciipFlag), pu->refIdx[0], pu->refIdx[1], true, true, mergeItem->licScale, mergeItem->licOffset, pu->cu->licScale, pu->cu->licOffset);
#endif
      }
#endif
      else if (mergeItem->mergeItemType == MergeItem::MergeItemType::GPM)
      {
#if GPM_EXTENSION
        const int bufOffset0 = pu->gpmAffFlag[0] ? pu->cs->sps->getMaxNumGeoCand() : 0;
        const int bufOffset1 = pu->gpmAffFlag[1] ? pu->cs->sps->getMaxNumGeoCand() : 0;
        predBuf1 = mergeItem->gpmMrgInfo.isIntra[0] ? geoIntraBuffer[intraRDOBufIdx[geoIntraMPMList[pu->geoSplitDir][0][pu->geoMergeIdx[0] - numGpmInterCand]]] : geoBuffer[pu->geoMergeIdx[0] + bufOffset0];
        predBuf2 = mergeItem->gpmMrgInfo.isIntra[1] ? geoIntraBuffer[intraRDOBufIdx[geoIntraMPMList[pu->geoSplitDir][1][pu->geoMergeIdx[1] - numGpmInterCand]]] : geoBuffer[pu->geoMergeIdx[1] + bufOffset1];

        if (pu->geoMMVDFlag[0])
        {
          predBuf1 = &geoMMVDBuf[pu->geoMergeIdx[0]][pu->geoMMVDIdx[0]];
        }

        if (pu->geoMMVDFlag[1])
        {
          predBuf2 = &geoMMVDBuf[pu->geoMergeIdx[1]][pu->geoMMVDIdx[1]];
        }
#else
        predBuf1 = geoBuffer[pu->geoMergeIdx[0]];
        predBuf2 = geoBuffer[pu->geoMergeIdx[1]];
#endif

#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
#if GPM_EXTENSION
        CHECK(pu->cu->licFlag && mergeItem->gpmMrgInfo.isIntra[0] && mergeItem->gpmMrgInfo.isIntra[1], "LIC flag shall be false when both GPM parts are intra");
        bool usePart2 = !mergeItem->gpmMrgInfo.isIntra[1];
        m_pcInterSearch->setLicParam(pu->cu->licFlag, usePart2 ? mergeItem->gpmMrgInfo.gpmPartRefIdx[1][0] : mergeItem->gpmMrgInfo.gpmPartRefIdx[0][0], usePart2 ? mergeItem->gpmMrgInfo.gpmPartRefIdx[1][1] : mergeItem->gpmMrgInfo.gpmPartRefIdx[0][1], true, true, mergeItem->licScale, mergeItem->licOffset, pu->cu->licScale, pu->cu->licOffset);
#else
        m_pcInterSearch->setLicParam(pu->cu->licFlag, pu->refIdx[0], pu->refIdx[1], true, true, mergeItem->licScale, mergeItem->licOffset, pu->cu->licScale, pu->cu->licOffset);
#endif
#endif
      }
      PelUnitBuf dstPredBuf = tempCS->getPredBuf(*pu);
      if (!resetCiip2Regular && !mergeItem->lumaPredReady && !mergeItem->chromaPredReady)
      {
#if JVET_AL0160_SBSMVP
        pu->colIdx = affineMergeCtx.colIdx[mergeItem->mergeIdx];
#endif
#if MULTI_PASS_DMVR
        CHECK(pu->bdmvrRefine, "this is not possible");
#endif
        generateMergePrediction(localUnitArea, mergeItem, *pu, true, true, dstPredBuf, true, forceNoResidual, predBuf1, predBuf2
#if MULTI_PASS_DMVR
                              , isDMVR
#endif
        );
#if INTER_LIC
        m_pcInterSearch->setLicParam(pu->cu->licFlag, pu->refIdx[0], pu->refIdx[1], true, true, mergeItem->licScale, mergeItem->licOffset, pu->cu->licScale, pu->cu->licOffset);
#endif
#if MULTI_PASS_DMVR_EXTENSION
        CHECK(PU::checkDoAffineBdofRefine(*pu), "this is not possible");
#endif
      }
      else
      {
        if (resetCiip2Regular)
        {
#if JVET_AG0135_AFFINE_CIIP
          if (mergeItem->mergeItemType == MergeItem::MergeItemType::CIIP)
          {
#endif
          dstPredBuf.copyFrom(*mrgPredBufNoCiip[mergeItem->mergeIdx]);
#if MULTI_PASS_DMVR
          CHECK(mergeItem->mergeIdx >= MRG_MAX_NUM_CANDS, "Wrong DMVR flag");
          CHECK(pu->bdmvrRefine, "this is not possible");
          pu->bdmvrRefine = isDMVR;
#endif
#if MULTI_PASS_DMVR_EXTENSION
          CHECK(PU::checkDoAffineBdofRefine(*pu), "this is not possible");
#endif
#if JVET_AG0135_AFFINE_CIIP
          }
          else if (mergeItem->mergeItemType == MergeItem::MergeItemType::AFFINECIIP || mergeItem->mergeItemType == MergeItem::MergeItemType::SBTMVPCIIP)
          {
            dstPredBuf.copyFrom(*affMrgPredBufNoCiip[mergeItem->mergeIdx]);
#if JVET_AL0160_SBSMVP
            pu->colIdx = affineMergeCtx.colIdx[mergeItem->mergeIdx];
#endif
#if INTER_LIC
            m_pcInterSearch->setLicParam(pu->cu->licFlag, pu->refIdx[0], pu->refIdx[1], true, true, mergeItem->licScale, mergeItem->licOffset, pu->cu->licScale, pu->cu->licOffset);
#endif
          }
#endif
        }
        else if (mergeItem->lumaPredReady && mergeItem->chromaPredReady)
        {
#if MULTI_PASS_DMVR
          if (mergeItem->mergeItemType == MergeItem::MergeItemType::REGULAR)
          {
            CHECK(mergeItem->mergeIdx >= MRG_MAX_NUM_CANDS, "Wrong DMVR flag");
            CHECK(pu->bdmvrRefine, "this is not possible");
            pu->bdmvrRefine = isDMVR;
          }
#endif
#if ADAPT_DMVR
          if (mergeItem->mergeItemType == MergeItem::MergeItemType::BM)
          {
#if INTER_LIC
            CHECK(pu->cu->licFlag, "Adaptive DMVR mode cannot enable LIC now")
#endif
            CHECK(pu->bmDir == 1 && mergeItem->mergeIdx >= BM_MRG_MAX_NUM_CANDS, "Wrong mergeIdx");
            CHECK(pu->bmDir == 2 && (mergeItem->mergeIdx >= (BM_MRG_MAX_NUM_CANDS << 1) || mergeItem->mergeIdx < BM_MRG_MAX_NUM_CANDS), "Wrong mergeIdx");
            CHECK(pu->bdmvrRefine, "this is not possible");
            pu->bdmvrRefine = isDMVR;
          }
#endif
#if JVET_AG0135_AFFINE_CIIP
          if (mergeItem->mergeItemType == MergeItem::MergeItemType::AFFINECIIP || mergeItem->mergeItemType == MergeItem::MergeItemType::SBTMVPCIIP)
          {
#if JVET_AL0160_SBSMVP
            pu->colIdx = affineMergeCtx.colIdx[mergeItem->mergeIdx];
#endif
          }
#endif
          dstPredBuf.copyFrom(mergeItem->getPredBuf(localUnitArea));
#if INTER_LIC
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
          if (mergeItem->mergeItemType != MergeItem::MergeItemType::GPM)
          {
#if JVET_AG0135_AFFINE_CIIP
            m_pcInterSearch->setLicParam((pu->cu->licInheritPara && !pu->ciipFlag) || (pu->cu->licFlag && !InterPrediction::disallowInterCiipLIC(*pu->cu, pu->ciipFlag)), pu->refIdx[0], pu->refIdx[1], true, true, mergeItem->licScale, mergeItem->licOffset, pu->cu->licScale, pu->cu->licOffset);
#else
            m_pcInterSearch->setLicParam((pu->cu->licInheritPara && !pu->ciipFlag) || pu->cu->licFlag, pu->refIdx[0], pu->refIdx[1], true, true, mergeItem->licScale, mergeItem->licOffset, pu->cu->licScale, pu->cu->licOffset);
#endif
#else
#if JVET_AG0135_AFFINE_CIIP
          m_pcInterSearch->setLicParam(pu->cu->licFlag && !InterPrediction::disallowInterCiipLIC(*pu->cu, pu->ciipFlag), pu->refIdx[0], pu->refIdx[1], true, true, mergeItem->licScale, mergeItem->licOffset, pu->cu->licScale, pu->cu->licOffset);
#else
          m_pcInterSearch->setLicParam(pu->cu->licFlag, pu->refIdx[0], pu->refIdx[1], true, true, mergeItem->licScale, mergeItem->licOffset, pu->cu->licScale, pu->cu->licOffset);
#endif
#endif
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
          }
          else
          {
#if GPM_EXTENSION
            CHECK(pu->cu->licFlag && mergeItem->gpmMrgInfo.isIntra[0] && mergeItem->gpmMrgInfo.isIntra[1], "LIC flag shall be false when both GPM parts are intra");
            bool usePart2 = !mergeItem->gpmMrgInfo.isIntra[1];
            m_pcInterSearch->setLicParam(pu->cu->licFlag, usePart2 ? mergeItem->gpmMrgInfo.gpmPartRefIdx[1][0] : mergeItem->gpmMrgInfo.gpmPartRefIdx[0][0], usePart2 ? mergeItem->gpmMrgInfo.gpmPartRefIdx[1][1] : mergeItem->gpmMrgInfo.gpmPartRefIdx[0][1], true, true, mergeItem->licScale, mergeItem->licOffset, pu->cu->licScale, pu->cu->licOffset);
#else
          m_pcInterSearch->setLicParam(pu->cu->licFlag, pu->refIdx[0], pu->refIdx[1], true, true, mergeItem->licScale, mergeItem->licOffset, pu->cu->licScale, pu->cu->licOffset);
#endif
          }
#endif
        }
        else
        {
          dstPredBuf.copyFrom(mergeItem->getPredBuf(localUnitArea), mergeItem->lumaPredReady, mergeItem->chromaPredReady);
#if INTER_LIC
          if (!pu->cu->geoFlag)
          {
            m_pcInterSearch->setLicParam(pu->cu->licFlag && !InterPrediction::disallowInterCiipLIC(*pu->cu, pu->ciipFlag), pu->refIdx[0], pu->refIdx[1], mergeItem->lumaPredReady, mergeItem->chromaPredReady, mergeItem->licScale, mergeItem->licOffset, pu->cu->licScale, pu->cu->licOffset); // note: must set luma LIC model as OBMC refers model parameters for motion similarity check
          }
#endif
#if JVET_AL0160_SBSMVP && INTER_LIC
          pu->colIdx = affineMergeCtxOppositeLic.colIdx[mergeItem->mergeIdx];
#endif
#if MULTI_PASS_DMVR
          CHECK(pu->bdmvrRefine, "this is not possible");
#endif
          generateMergePrediction(localUnitArea, mergeItem, *pu, !mergeItem->lumaPredReady, !mergeItem->chromaPredReady,
            dstPredBuf, true, forceNoResidual, predBuf1, predBuf2
#if MULTI_PASS_DMVR
          , isDMVR
#endif
          );
#if INTER_LIC
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
          if (!pu->cu->geoFlag)
          {
#endif
            m_pcInterSearch->setLicParam(pu->cu->licFlag && !InterPrediction::disallowInterCiipLIC(*pu->cu, pu->ciipFlag), pu->refIdx[0], pu->refIdx[1], true, true, mergeItem->licScale, mergeItem->licOffset, pu->cu->licScale, pu->cu->licOffset);
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
          }
#endif
#endif
#if MULTI_PASS_DMVR_EXTENSION
          CHECK(PU::checkDoAffineBdofRefine(*pu), "this is not possible");
#endif
        }
      }
#if MULTI_PASS_DMVR && ADAPT_DMVR
      if (pu->bdmvrRefine && pu->bmMergeFlag)
      {
        CHECK(mergeItem->mergeIdx >= (BM_MRG_MAX_NUM_CANDS << 1), "Wrong DMVR flag");
        CHECK(applyBDMVR4BM[mergeItem->mergeIdx] == false, "this is not possible");
        PU::spanDmvrDeltaMvL0(*pu, m_mvBufBDMVR4BM[mergeItem->mergeIdx << 1], m_mvBufBDMVR4BM[(mergeItem->mergeIdx << 1) + 1], m_mvBufEncBDOF4BM[mergeItem->mergeIdx]);
      }
      else
#endif
#if MULTI_PASS_DMVR
      if (pu->bdmvrRefine)
#else
      if (PU::checkDMVRCondition(*pu))
#endif
      {
#if MULTI_PASS_DMVR
        CHECK(mergeItem->mergeIdx >= MRG_MAX_NUM_CANDS, "Wrong DMVR flag");
        CHECK(applyBDMVR[mergeItem->mergeIdx] == false, "this is not possible");
        PU::spanDmvrDeltaMvL0(*pu, m_mvBufBDMVR[mergeItem->mergeIdx << 1], m_mvBufBDMVR[(mergeItem->mergeIdx << 1) + 1], m_mvBufEncBDOF[mergeItem->mergeIdx]);
#else
        CHECK(mergeItem->mergeIdx >= MRG_MAX_NUM_CANDS, "Wrong DMVR flag");
        std::copy_n(
                    dmvrL0Mvd[mergeItem->mergeIdx], numDmvrMvd, pu->mvdL0SubPu);
#endif
        pu->dmvrImpreciseMv = dmvrImpreciseMv[mergeItem->mergeIdx];
        if (pu->dmvrImpreciseMv)
        {
          tempCS->initStructData(encTestMode.qp);
          continue;
        }
      }
#if MULTI_PASS_DMVR_EXTENSION
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
      if (pu->cu->affine
#else
      if (pu->cu->affine && m_doEncAffineBDOF[mergeItem->mergeIdx]
#endif
#if AFFINE_MMVD
        && !pu->afMmvdFlag
#endif
#if INTER_LIC
        && !pu->affineOppositeLic
#endif
#if JVET_AG0276_NLIC
        && !pu->cu->altLMFlag
#endif
        )
      {
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
        if (pu->affBMMergeFlag)
        {
          if (m_doEncAffineBmBDOF[(mergeItem->mergeIdx << 1) + mergeItem->affBmDir - 1])
          {
            PU::setAffineBdofRefinedMotion(*pu, m_mvBufEncAffineBmBDOF[(mergeItem->mergeIdx << 1) + mergeItem->affBmDir - 1]);
          }
        }
        else
        {
          if (m_doEncAffineBDOF[mergeItem->mergeIdx])
          {
            PU::setAffineBdofRefinedMotion(*pu, m_mvBufEncAffineBDOF[mergeItem->mergeIdx]);
          }
        }
#else
        PU::setAffineBdofRefinedMotion(*pu, m_mvBufEncAffineBDOF[mergeItem->mergeIdx]);
#endif
      }
#endif
#if ENABLE_OBMC
#if JVET_AG0135_AFFINE_CIIP
      if (pu->ciipAffine)
      {
#if JVET_AL0079_AFFINE_MC_OBMC_CONDITION && MULTI_PASS_DMVR_EXTENSION
        pu->cu->obmcFlag = pu->cu->obmcFlag || (pu->cs->sps->getUseOBMC() && !pu->cs->slice->getUseIBC() && pu->mergeFlag && PU::checkDoAffineBdofRefine(*pu));
#endif
        pu->cu->obmcFlag = pu->cu->obmcFlag && obmcAffineCiipAllowed;
      }
#endif
      if (!pu->cu->affine && (mergeItem->mergeItemType == MergeItem::MergeItemType::MMVD 
        || mergeItem->mergeItemType == MergeItem::MergeItemType::SBTMVP 
        ))
      {
        pu->cu->isobmcMC = true;
        m_pcInterSearch->subBlockOBMC(*pu, &dstPredBuf);
        pu->cu->isobmcMC = false;
      }
#if JVET_AG0135_AFFINE_CIIP
      if (!pu->ciipAffine && (pu->cu->affine
#if INTER_LIC
        || pu->affineOppositeLic
#endif
        || (resetCiip2Regular && (mergeItem->mergeItemType == MergeItem::MergeItemType::AFFINECIIP || mergeItem->mergeItemType == MergeItem::MergeItemType::SBTMVPCIIP) ))
#else
      if (pu->cu->affine
#if INTER_LIC
        || pu->affineOppositeLic
#endif
#endif
        )
      {
        pu->cu->isobmcMC = true;
        m_pcInterSearch->subBlockOBMC(*pu, &dstPredBuf);
        pu->cu->isobmcMC = false;
      }
#if MERGE_SATD_SKIP_OBMC
      else if (mergeItem->mergeItemType == MergeItem::MergeItemType::REGULAR
#if ADAPT_DMVR
        || mergeItem->mergeItemType == MergeItem::MergeItemType::BM
#endif
#if INTER_LIC
        || mergeItem->mergeItemType == MergeItem::MergeItemType::REGULARLICFLIP 
#endif
#if JVET_AG0135_AFFINE_CIIP
        || (resetCiip2Regular && mergeItem->mergeItemType == MergeItem::MergeItemType::CIIP)
#else
        || resetCiip2Regular
#endif
        )
      {
        CHECK(!pu->cu->obmcFlag, "");
        pu->cu->isobmcMC = true;
        m_pcInterSearch->subBlockOBMC(*pu, &dstPredBuf);
        pu->cu->isobmcMC = false;
      }
#endif
#endif

      if (!pu->cu->mmvdSkip && !pu->ciipFlag && !pu->cu->affine && !pu->cu->geoFlag && noResidualPass != 0
#if ADAPT_DMVR
       && !pu->bmMergeFlag
#endif
#if JVET_AG0276_NLIC
        && mergeItem->mergeItemType != MergeItem::MergeItemType::REGULARALTLM
#endif
        )
      {
#if INTER_LIC
        if (pu->mergeOppositeLic)
        {
          CHECK(mergeItem->mergeIdx >= mergeCtxOppositeLic.numValidMergeCand, "out of normal merge");
          isRegularTestedAsSkip[mergeItem->mergeIdx] = true;
        }
        else
#endif
        {
          CHECK(mergeItem->mergeIdx >= mergeCtx.numValidMergeCand, "out of normal merge");
          isRegularTestedAsSkip[mergeItem->mergeIdx] = true;
        }
      }
#if JVET_AG0135_AFFINE_CIIP
      if (!pu->cu->mmvdSkip && !pu->ciipFlag && pu->cu->affine && !pu->cu->geoFlag && noResidualPass != 0
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
          && !pu->affBMMergeFlag
#endif
#if JVET_AG0276_NLIC
          && !pu->cu->altLMFlag
#endif
          )
      {
        CHECK(mergeItem->mergeIdx >= affineMergeCtx.numValidMergeCand, "out of normal merge");
        isAffineTestedAsSkip[mergeItem->mergeIdx] = true;
      }
#endif

#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        bool isSolid = true;
        bool isValid = true;

        if (pu->refIdx[0] >= 0)
        {
          isSolid = isSolid && pu->mvSolid[0];
          isValid = isValid && pu->mvValid[0];
        }

        if (pu->refIdx[1] >= 0)
        {
          isSolid = isSolid && pu->mvSolid[1];
          isValid = isValid && pu->mvValid[1];
        }

        if (isSolid && isValid)
        {
          xEncodeInterResidual(tempCS, bestCS, partitioner, encTestMode, noResidualPass,
            noResidualPass == 0 ? &mergeItem->noResidual : nullptr
#if MERGE_RDO_SPEED_UP
            ,nullptr ,&rdCostResiPass0[mrgHadIdx]
#endif 
          );
        }
      }
      else
      {
        xEncodeInterResidual(tempCS, bestCS, partitioner, encTestMode, noResidualPass,
          noResidualPass == 0 ? &mergeItem->noResidual : nullptr
#if MERGE_RDO_SPEED_UP
          ,nullptr ,&rdCostResiPass0[mrgHadIdx]
#endif 
        );
      }
#else
      xEncodeInterResidual(tempCS, bestCS, partitioner, encTestMode, noResidualPass,
        noResidualPass == 0 ? &mergeItem->noResidual : nullptr);
#endif

      if (m_pcEncCfg->getUseFastDecisionForMerge() && !bestIsSkip && !pu->ciipFlag)
      {
        bestIsSkip = !bestCS->cus.empty() && bestCS->getCU(partitioner.chType)->rootCbf == 0;
      }
      tempCS->initStructData(encTestMode.qp);
    }   // end loop mrgHadIdx

    if (noResidualPass == 0 && m_pcEncCfg->getUseEarlySkipDetection())
    {
      checkEarlySkip(bestCS, partitioner);
    }
  }

  if (m_bestModeUpdated && bestCS->cost != MAX_DOUBLE)
  {
    xCalDebCost(*bestCS, partitioner);
  }
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
  delete [] encSbTmvpParams;
  delete [] encSbTmvpSubParams;
#endif
}

//////////////////////////////////////////////////////////////////////////////////////////////
// ibc merge/skip mode check
void EncCu::xCheckRDCostIBCModeMerge2Nx2N(CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &partitioner, const EncTestMode& encTestMode)
{
  CHECK(partitioner.chType == ChannelType::CHROMA, "chroma IBC is derived");
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  CHECKD(!tempCS->sps->getUseIbcMerge(), "IBC merge should not be chekced at encoder with IBC merge disabled");
#endif

  if (!CU::canUseIbc(tempCS->area))
  {
    return;   // don't use IBC for large CUs
  }
#if SKIP_IBC_BY_INTRATMP
  if (m_pcEncCfg->getIBCFastMethod() & IBC_FAST_METHOD_NONSCC && m_pcEncCfg->getIntraPeriod() == 1 && m_pcIntraSearch->m_bestIntratmpSATDCost != MAX_DOUBLE)
  {
    if (m_pcIntraSearch->m_bestIntratmpSATDCost > m_pcIntraSearch->m_bestIntraSATDCost * 1.2)
    {
      return;
    }
  }
#if INTRATMP_FAST
  CodedCUInfo &relatedCU = ((EncModeCtrlMTnoRQT *)m_modeCtrl)->getBlkInfo(partitioner.currArea());
  if (m_pcEncCfg->getIBCFastMethod() & IBC_FAST_METHOD_NONSCC && relatedCU.skipFracTmp)
  {
    return;
  }
#endif
#endif

  const SPS &sps = *tempCS->sps;

  tempCS->initStructData(encTestMode.qp);
  MergeCtx mergeCtx;
#if JVET_AA0061_IBC_MBVD
  MergeCtx mergeCtxTmp;
  uint32_t ibcMbvdLUT[IBC_MBVD_NUM];
  uint32_t ibcMbvdValidNum[IBC_MBVD_BASE_NUM] = { 0 };
#endif

  const UnitArea localUnitArea(tempCS->area.chromaFormat, Area(0, 0, tempCS->area.Y().width, tempCS->area.Y().height));

#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_GPM
  PelUnitBuf intraPredBuf[NUM_LUMA_MODE];
  bool intraPredBufSet[NUM_LUMA_MODE] = {false, };
#endif
#if JVET_AC0112_IBC_CIIP
  bool testIbcCiip = tempCS->sps->getUseIbcCiip() && (tempCS->area.lwidth() * tempCS->area.lheight() >= 32) && tempCS->area.lwidth() <= 32 && tempCS->area.lheight() <= 32 && (tempCS->area.lx() > 0 || tempCS->area.ly() > 0);
  int wIbc = 13, wIntra = 3, shift = 4;
  PelUnitBufVector<1> ibcBlendBuf(m_pelUnitBufPool);
  ibcBlendBuf.push_back(m_pelUnitBufPool.getPelUnitBuf(localUnitArea));
  int ibcCiipIntraList[IBC_CIIP_MAX_NUM_INTRA_CANDS] = {PLANAR_IDX, HOR_IDX};
  double ibcCiipBestSatdCost = MAX_DOUBLE;
  int ibcCiipBestMergeCand = 0;
  int ibcCiipBestIntraCand = 0;
#if JVET_AE0169_BIPREDICTIVE_IBC
  int ibcCiipBestIntraDir = PLANAR_IDX;
#endif
#endif
#if JVET_AC0112_IBC_GPM
  MergeCtx mergeCtxIbcGeo;
  int skipCandNum[IBC_MRG_MAX_NUM_CANDS] = {0, };
  DistParam distParamSad;
  Distortion sadIntraWholeBlk[NUM_LUMA_MODE];
  uint8_t ibcGpmIntraCandList[GEO_NUM_PARTITION_MODE][2][IBC_GPM_MAX_NUM_INTRA_CANDS];
#endif

  if (sps.getSbTMVPEnabledFlag())
  {
    Size bufSize = g_miScaling.scale(tempCS->area.lumaSize());
    mergeCtx.subPuMvpMiBuf = MotionBuf(m_SubPuEncMiBuf, bufSize);
  }
#if JVET_AL0160_SBSMVP
  if (sps.getSpatialMVPEnabledFlag())
  {
    Size bufSize = g_miScaling.scale(tempCS->area.lumaSize());
    for (int i = 0; i < NUM_SUB_SMVP; i++)
    {
      mergeCtx.subSpatialPuMvpMiBuf[i] = MotionBuf(m_subSpatialPuEncMiBuf[i], bufSize);
    }
  }
#endif
#if GDR_ENABLED
  bool gdrClean = true;
#endif
  {
    // first get merge candidates
    CodingUnit cu(tempCS->area);
    cu.cs       = tempCS;
    cu.predMode = MODE_IBC;
    cu.slice    = tempCS->slice;
    cu.tileIdx  = tempCS->pps->getTileIdx(tempCS->area.lumaPos());
    cu.mmvdSkip = false;
    cu.geoFlag  = false;
#if ENABLE_OBMC
    cu.obmcFlag    = false;
#endif

    PredictionUnit pu(tempCS->area);
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    cu.firstPU = (cu.firstPU == nullptr ? &pu : cu.firstPU);
#endif
    pu.cu               = &cu;
    pu.cs               = tempCS;
    pu.mmvdMergeFlag    = false;
    pu.regularMergeFlag = false;
#if INTER_LIC
    cu.licFlag = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    cu.licInheritPara = false;
#endif
#endif
#if JVET_AC0112_IBC_LIC
    cu.ibcLicFlag = false;
#endif

#if JVET_AA0070_RRIBC
    cu.rribcFlipType = 0;
    pu.mergeFlag = true;
#endif
    PU::getIBCMergeCandidates(pu, mergeCtx
#if IBC_ARMC_TM
                            , IBC_MRG_MAX_NUM_CANDS_MEM - 1
#else
                            , IBC_MRG_MAX_NUM_CANDS
#endif
                            );
#if JVET_AA0070_RRIBC
    pu.mergeFlag = false;
#endif
#if IBC_ARMC_TM
    {
      m_pcInterSearch->adjustIBCMergeCandidates(pu, mergeCtx
#if IBC_ARMC_TM
                                              , 0, IBC_MRG_MAX_NUM_CANDS_MEM
#endif
      );
    }
#endif

#if JVET_AA0070_RRIBC && JVET_AA0061_IBC_MBVD
    pu.ibcMbvdMergeFlag = true;
    pu.mergeFlag = true;
    PU::getIBCMergeCandidates(pu, mergeCtxTmp
#if IBC_ARMC_TM
                            , IBC_MRG_MAX_NUM_CANDS_MEM - 1
#else
                            , IBC_MRG_MAX_NUM_CANDS - 1
#endif
    );
    pu.mergeFlag = false;

#if IBC_ARMC_TM
    if(true
    )
    {
      m_pcInterSearch->adjustIBCMergeCandidates(pu, mergeCtxTmp
#if IBC_ARMC_TM
                                              , 0, IBC_MRG_MAX_NUM_CANDS_MEM
#endif
      );
    }
#endif
    pu.ibcMbvdMergeFlag = false;
#endif

#if GDR_ENABLED
    gdrClean = tempCS->isClean(pu.Y().topRight(), ChannelType::LUMA);
#endif
  }
#if GDR_ENABLED
  const bool isEncodeGdrClean =
    tempCS->sps->getGDREnabledFlag() && tempCS->pcv->isEncoder && tempCS->picture->gdrParam.inGdrInterval && gdrClean;
#endif
#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_GPM || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  const int numCandidates = MRG_MAX_NUM_CANDS
#if JVET_AA0061_IBC_MBVD
                          + IBC_MBVD_NUM
#endif
#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_GPM
                          + 2
#endif
    ;
#endif

#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_GPM || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  std::array<bool, numCandidates> candHasNoResidual;
#else
  std::array<bool, MRG_MAX_NUM_CANDS> candHasNoResidual;
#endif
  candHasNoResidual.fill(false);   // TODO: this isn't set to any other value

#if GDR_ENABLED
#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_GPM || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  std::array<bool, numCandidates> MrgSolid;
  std::array<bool, numCandidates> MrgValid;
#else
  std::array<bool, MRG_MAX_NUM_CANDS> MrgSolid;
  std::array<bool, MRG_MAX_NUM_CANDS> MrgValid;
#endif
  if (isEncodeGdrClean)
  {
    MrgSolid.fill(false);
    MrgValid.fill(false);
  }
#endif

  bool bestIsSkip = false;

#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_GPM
  static_vector<ModeIbcInfo, numCandidates>  rdModeList;
  static_vector<double, numCandidates> candCostList;
#else
  static_vector<int, MRG_MAX_NUM_CANDS>    rdModeList;
  static_vector<double, MRG_MAX_NUM_CANDS> candCostList;
#endif

#if JVET_AC0112_IBC_GPM
  Distortion sadWholeBlk[IBC_MRG_MAX_NUM_CANDS<<1];
  bool isSkipThisCand[IBC_GPM_MAX_NUM_UNI_CANDS<<1] = {false, };
  PelUnitBuf ibcPredBuf[IBC_MRG_MAX_NUM_CANDS<<1];
  static_vector<uint8_t, IBC_MRG_MAX_NUM_CANDS<<1> mergeCandList0[GEO_NUM_PARTITION_MODE];
  static_vector<uint8_t, IBC_MRG_MAX_NUM_CANDS<<1> mergeCandList1[GEO_NUM_PARTITION_MODE];
  static_vector<double, IBC_MRG_MAX_NUM_CANDS<<1> sadCostList0[GEO_NUM_PARTITION_MODE];
  static_vector<double, IBC_MRG_MAX_NUM_CANDS<<1> sadCostList1[GEO_NUM_PARTITION_MODE];
  int ibcGpmCandNumValid = 0;
  PelUnitBufVector<1> geoCombBuf(m_pelUnitBufPool);
  geoCombBuf.push_back(m_pelUnitBufPool.getPelUnitBuf(localUnitArea));
  static_vector<uint8_t, IBC_GPM_MAX_NUM_INTRA_CANDS> intraCandList0[GEO_NUM_PARTITION_MODE];
  static_vector<uint8_t, IBC_GPM_MAX_NUM_INTRA_CANDS> intraCandList1[GEO_NUM_PARTITION_MODE];
  static_vector<double, IBC_GPM_MAX_NUM_INTRA_CANDS> intraSadCostList0[GEO_NUM_PARTITION_MODE];
  static_vector<double, IBC_GPM_MAX_NUM_INTRA_CANDS> intraSadCostList1[GEO_NUM_PARTITION_MODE];
  bool testIbcGpm = tempCS->sps->getUseIbcGpm() && (tempCS->area.lx() > 0 || tempCS->area.ly() > 0);
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
  bool testIbcBi = (tempCS->slice->getBiPredictionIBCFlag() && tempCS->sps->getMaxNumIBCMergeCand() > 1);
#endif

#if JVET_AC0112_IBC_LIC && JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  m_pcInterSearch->m_storeBeforeLIC = false;
#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_GPM
  PelUnitBufVector<1> mrgPredBufWoLIC(m_pelUnitBufPool);
  mrgPredBufWoLIC.push_back(m_pelUnitBufPool.getPelUnitBuf(localUnitArea));
  m_pcInterSearch->m_predictionBeforeLIC = *mrgPredBufWoLIC[0];
#endif
#endif

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  bool encOptMC = tempCS->sps->getIBCFracFlag();
  auto isFracBv = [&tempCS](Mv mv)
  {
    return tempCS->sps->getIBCFracFlag()
       && ((mv.hor & ((1 << MV_FRACTIONAL_BITS_INTERNAL) - 1)) != 0 || (mv.ver & ((1 << MV_FRACTIONAL_BITS_INTERNAL) - 1)) != 0);
  };
#endif

  // 1. Pass: get SATD-cost for selected candidates and reduce their count
  {
    const double sqrtLambdaForFirstPass = m_pcRdCost->getMotionLambda();

    CodingUnit& cu = tempCS->addCU(CS::getArea(*tempCS, tempCS->area, partitioner.chType), partitioner.chType);

    partitioner.setCUData(cu);
    cu.slice       = tempCS->slice;
    cu.tileIdx     = tempCS->pps->getTileIdx(tempCS->area.lumaPos());
    cu.skip        = false; 
    cu.predMode    = MODE_IBC;
    cu.chromaQpAdj = m_cuChromaQpOffsetIdxPlus1;
    cu.qp          = encTestMode.qp;
    cu.mmvdSkip    = false;
#if INTER_LIC
    cu.licFlag = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    cu.licInheritPara = false;
#endif
#endif
#if JVET_AC0112_IBC_LIC
    cu.ibcLicFlag  = false;
#endif
    cu.geoFlag     = false;
#if ENABLE_OBMC
    cu.obmcFlag    = false;
#endif
    PredictionUnit &pu           = tempCS->addPU(cu, partitioner.chType);   // tempCS->addPU(cu);
    pu.mmvdMergeFlag             = false;
    pu.regularMergeFlag          = false;
#if JVET_AC0112_IBC_CIIP
    pu.ibcCiipFlag               = false;
#endif
#if JVET_AC0112_IBC_GPM
    pu.ibcGpmFlag                = false;
#endif

    const bool     useHadamard = !cu.slice->getDisableSATDForRD();
    const Picture* refPic      = pu.cu->slice->getPic();
    const CPelBuf  refBuf      = refPic->getRecoBuf(pu.blocks[COMPONENT_Y]);
#if JVET_AC0112_IBC_LIC || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    PelBuf         predBuf     = tempCS->getPredBuf(pu.Y());
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    PelUnitBuf     predUnitBuf = pu.cs->getPredBuf(pu);
#endif
#endif

#if JVET_AA0070_RRIBC
    pu.cu->rribcFlipType = 0;
    const CompArea &area = cu.blocks[COMPONENT_Y];
    CompArea        tmpArea(COMPONENT_Y, area.chromaFormat, Position(0, 0), area.size());
    PelBuf          tmpOrgLuma = m_tmpStorageCtu->getBuf(tmpArea);
    tmpOrgLuma.copyFrom(tempCS->getOrgBuf().Y());
    if (tempCS->slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())
    {
      tmpOrgLuma.rspSignal( m_pcReshape->getFwdLUT());
    }
    PelStorage m_tmpStorageCUflipH;
    m_tmpStorageCUflipH.create(UnitArea(pu.chromaFormat, Area(0, 0, MAX_CU_SIZE, MAX_CU_SIZE)));
    PelBuf tmpOrgLumaFlipH = m_tmpStorageCUflipH.getBuf(tmpArea);
    tmpOrgLumaFlipH.copyFrom(tmpOrgLuma);
    tmpOrgLumaFlipH.flipSignal(true);

    PelStorage m_tmpStorageCUflipV;
    m_tmpStorageCUflipV.create(UnitArea(pu.chromaFormat, Area(0, 0, MAX_CU_SIZE, MAX_CU_SIZE)));
    PelBuf tmpOrgLumaFlipV = m_tmpStorageCUflipV.getBuf(tmpArea);
    tmpOrgLumaFlipV.copyFrom(tmpOrgLuma);
    tmpOrgLumaFlipV.flipSignal(false);

    PelBuf* tmpOrgLumaRRIBC[] = {&tmpOrgLuma, &tmpOrgLumaFlipH, &tmpOrgLumaFlipV};
    DistParam distParam;
#else
    CPelBuf origLuma = tempCS->getOrgBuf().Y();
    if (tempCS->slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())
    {
      const CompArea &area = cu.blocks[COMPONENT_Y];
      const CompArea  tmpArea(COMPONENT_Y, area.chromaFormat, Position(0, 0), area.size());
      PelBuf          tmpLuma = m_tmpStorageCtu->getBuf(tmpArea);
      tmpLuma.copyFrom(origLuma);
      tmpLuma.rspSignal(m_pcReshape->getFwdLUT());
      origLuma = tmpLuma;
    }

    DistParam distParam;
    m_pcRdCost->setDistParam(distParam, origLuma, refBuf, sps.getBitDepth(ChannelType::LUMA), COMPONENT_Y, useHadamard);
#endif

#if JVET_AC0112_IBC_GPM
    int dimdMode = -1;
    int timdMode = -1;
#endif
#if JVET_AC0112_IBC_CIIP
    if (testIbcCiip)
    {
#if TIMD
#if DIMD
      IntraPrediction::deriveDimdMode(tempCS->picture->getRecoBuf(tempCS->area.Y()), tempCS->area.Y(), cu);
#endif
      cu.timdInfo.modes[0] = m_pcIntraSearch->deriveTimdMode(tempCS->picture->getRecoBuf(cu.Y()), cu.Y(), cu);
      ibcCiipIntraList[0] = MAP131TO67(cu.timdInfo.modes[0]);
      ibcCiipIntraList[1] = cu.timdInfo.isBlended ? MAP131TO67(cu.timdInfo.modes[1]) : (DIA_IDX == ibcCiipIntraList[0] ? PLANAR_IDX : DIA_IDX);
#else
      ibcCiipIntraList[0] = PLANAR_IDX;
      ibcCiipIntraList[1] = DIA_IDX;
#endif
#if JVET_AC0112_IBC_GPM
      dimdMode = cu.dimdInfo.dimdModes[0];
      timdMode = cu.timdInfo.modes[0];
#endif
      pu.ibcCiipFlag = true;
      pu.intraDir[ChannelType::LUMA] = ibcCiipIntraList[0];
      m_pcIntraSearch->initIntraPatternChType(*pu.cu, pu.Y(), true);
      m_pcIntraSearch->initPredIntraParams(pu, pu.Y(), *pu.cs->sps);
      intraPredBuf[pu.intraDir[ChannelType::LUMA]] = m_acMergeBuffer[pu.intraDir[ChannelType::LUMA] + IBC_GPM_MAX_NUM_UNI_CANDS].getBuf(localUnitArea);
      m_pcIntraSearch->predIntraAng(COMPONENT_Y, intraPredBuf[pu.intraDir[ChannelType::LUMA]].Y(), pu);
      intraPredBufSet[pu.intraDir[ChannelType::LUMA]] = true;
      pu.ibcCiipFlag = false;
    }
#endif
#if JVET_AC0112_IBC_GPM
    if (pu.lwidth() < 8 || pu.lheight() < 8 || pu.lwidth() > 32 || pu.lheight() > 32)
    {
      testIbcGpm = false;
    }
    if (testIbcGpm)
    {
#if JVET_AA0070_RRIBC
      m_pcRdCost->setDistParam(distParamSad, tmpOrgLuma, refBuf, sps.getBitDepth(ChannelType::LUMA), COMPONENT_Y, false);
#else
      m_pcRdCost->setDistParam(distParamSad, origLuma, refBuf, sps.getBitDepth(ChannelType::LUMA), COMPONENT_Y, false);
#endif
      if (dimdMode == -1 || timdMode == -1)
      {
#if DIMD
        IntraPrediction::deriveDimdMode(tempCS->picture->getRecoBuf(cu.Y()), cu.Y(), cu);
        dimdMode = cu.dimdInfo.dimdModes[0];
#endif
#if TIMD
        cu.timdInfo.modes[0] = m_pcIntraSearch->deriveTimdMode(tempCS->picture->getRecoBuf(cu.Y()), cu.Y(), cu);
        timdMode = cu.timdInfo.modes[0];
#endif
      }
      pu.ibcGpmFlag = true;
      m_pcIntraSearch->initIntraPatternChType(*pu.cu, pu.Y(), true);
      for (int splitDir = 0; splitDir < GEO_NUM_PARTITION_MODE; splitDir++)
      {
#if JVET_AJ0107_GPM_SHAPE_ADAPT
        if (splitDir >= IBC_GPM_MAX_SPLIT_DIR_SECOND_SET_NUM + IBC_GPM_MAX_SPLIT_DIR_FIRST_SET_NUM)
#else
        if (!g_ibcGpmSecondSetSplitDir[splitDir] && g_geoParams[splitDir].angleIdx % 8 != 0)
#endif
        {
          continue;
        }
        for (int partIdx = 0; partIdx < 2; partIdx++)
        {
#if JVET_AJ0107_GPM_SHAPE_ADAPT
          PU::getGeoIntraMPMs(pu, ibcGpmIntraCandList[splitDir][partIdx], g_ibcGpmSplitDir[splitDir], g_geoTmShape[partIdx][g_geoParams[g_ibcGpmSplitDir[splitDir]].angleIdx]);
#else
          PU::getGeoIntraMPMs(pu, ibcGpmIntraCandList[splitDir][partIdx], splitDir, g_geoTmShape[partIdx][g_geoParams[splitDir].angleIdx]);
#endif
          CHECK(ibcGpmIntraCandList[splitDir][partIdx][0] < 0 || ibcGpmIntraCandList[splitDir][partIdx][0] > 66 || ibcGpmIntraCandList[splitDir][partIdx][1] < 0 || ibcGpmIntraCandList[splitDir][partIdx][1] > 66 || ibcGpmIntraCandList[splitDir][partIdx][2] < 0 || ibcGpmIntraCandList[splitDir][partIdx][2] > 66, "wrong intra mode");
          for (int intraIdx = 0; intraIdx < IBC_GPM_MAX_NUM_INTRA_CANDS; intraIdx++)
          {
            uint8_t intraCand = ibcGpmIntraCandList[splitDir][partIdx][intraIdx];
            if (!intraPredBufSet[intraCand])
            {
              intraPredBufSet[intraCand] = true;
              pu.intraDir[ChannelType::LUMA] = intraCand;
              intraPredBuf[intraCand] = m_acMergeBuffer[intraCand + IBC_GPM_MAX_NUM_UNI_CANDS].getBuf(localUnitArea);
              m_pcIntraSearch->initPredIntraParams(pu, pu.Y(), *pu.cs->sps);
              m_pcIntraSearch->predIntraAng(COMPONENT_Y, intraPredBuf[intraCand].Y(), pu);
            }
            distParamSad.cur.buf = intraPredBuf[intraCand].Y().buf;
            distParamSad.cur.stride = intraPredBuf[intraCand].Y().stride;
            sadIntraWholeBlk[intraCand] = distParamSad.distFunc(distParamSad);
          }
        }
      }
      pu.ibcGpmFlag = false;
    }
#endif

#if JVET_AA0061_IBC_MBVD && !JVET_AA0070_RRIBC
    int numValidBvIBC = mergeCtx.numValidMergeCand;
#endif
    for (int mergeCand = 0; mergeCand < mergeCtx.numValidMergeCand; mergeCand++)
    {
      mergeCtx.setMergeInfo(pu, mergeCand);   // set bv info in merge mode
#if !IBC_LIST_MODIFY && !JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
      const int cuPelX    = pu.lx();
      const int cuPelY    = pu.ly();
      const int roiWidth  = pu.lwidth();
      const int roiHeight = pu.lheight();
      const int picWidth  = pu.cs->slice->getPPS()->getPicWidthInLumaSamples();
      const int picHeight = pu.cs->slice->getPPS()->getPicHeightInLumaSamples();
      const int ctuWidth  = pu.cs->slice->getSPS()->getMaxCUWidth();
#endif
#if JVET_AC0112_IBC_GPM
#if JVET_AA0070_RRIBC
      const int mergeCandIbcGpm = mergeCand - skipCandNum[mergeCand > 0 ? mergeCand - 1 : 0];
#else
      const int mergeCandIbcGpm = mergeCand;
#endif
#endif
      const int xPred     = pu.bv.getHor();
      const int yPred     = pu.bv.getVer();

#if !IBC_LIST_MODIFY  //should have already been checked at merge list construction
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
      if(PU::checkValidBvPU(pu, COMPONENT_Y, pu.mv[0], true) == IBC_BV_INVALID)   // not valid bv derived
#else
      if (!m_pcInterSearch->isValidBv(pu, cuPelX, cuPelY, roiWidth, roiHeight, picWidth, picHeight, xPred, yPred, ctuWidth))   // not valid bv derived
#endif
#else
      if (xPred == 0 && yPred == 0)
#endif
      {
#if JVET_AA0061_IBC_MBVD && !JVET_AA0070_RRIBC
        numValidBvIBC--;
#endif
#if JVET_AC0112_IBC_GPM
        isSkipThisCand[mergeCandIbcGpm] = true;
        skipCandNum[mergeCand] = mergeCand > 0 ? skipCandNum[mergeCand - 1] + 1 : 1;
#endif
        continue;
      }
#if JVET_AC0112_IBC_GPM && JVET_AA0070_RRIBC
      skipCandNum[mergeCand] = mergeCand > 0 ? skipCandNum[mergeCand - 1] : 0;
      if (pu.cu->rribcFlipType > 0)
      {
        isSkipThisCand[mergeCandIbcGpm] = true;
        skipCandNum[mergeCand]++;
      }
#endif

#if JVET_AA0070_RRIBC
      m_pcRdCost->setDistParam(distParam, *tmpOrgLumaRRIBC[pu.cu->rribcFlipType], refBuf, sps.getBitDepth(ChannelType::LUMA), COMPONENT_Y, useHadamard);
#endif

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
      bool foundFracBV = isFracBv(pu.mv[0]);
      if (foundFracBV)
      {
#if JVET_AC0112_IBC_LIC && (JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_GPM)
        m_pcInterSearch->m_storeBeforeLIC = pu.cu->ibcLicFlag;
#endif
        m_pcInterSearch->getPredIBCBlk(pu, COMPONENT_Y, pu.cu->slice->getPic(), pu.mv[0], predUnitBuf, encOptMC);
#if JVET_AC0112_IBC_LIC && (JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_GPM)
        m_pcInterSearch->m_storeBeforeLIC = false;
#endif
        distParam.cur = predBuf;
      }
      else
#endif
#if JVET_AC0112_IBC_LIC
      if (pu.cu->ibcLicFlag)
      {
        CPelBuf cPredIBC = refBuf;
        cPredIBC.buf = refBuf.bufAt(xPred, yPred);
        predBuf.copyFrom(cPredIBC);
        m_pcInterSearch->xLocalIlluComp(pu, COMPONENT_Y
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                                      , pu.mv[0]
#else
                                      , pu.bv
#endif
                                      , predBuf
#if JVET_AG0136_INTRA_TMP_LIC
                                      , true
#endif
                                      );
        distParam.cur = predBuf;
      }
      else
#endif
      distParam.cur.buf = refBuf.bufAt(xPred, yPred);

      const Distortion sad      = distParam.distFunc(distParam);
      const int        bitsCand = std::min<int>(mergeCand + 1
#if JVET_AA0061_IBC_MBVD
                                              , tempCS->sps->getMaxNumIBCMergeCand() - 1)
#else
                                              , tempCS->sps->getMaxNumMergeCand() - 1)
#endif
#if JVET_AC0112_IBC_CIIP
                                + (testIbcCiip ? 1 : 0) // for ibc_ciip_flag
#endif
#if JVET_AC0112_IBC_GPM
                                + (testIbcGpm ? 1 : 0) // for ibc_gpm_flag
#endif
#if JVET_AA0061_IBC_MBVD
                                + (pu.cs->sps->getUseIbcMbvd() ? 1: 0) // for ibc_mbvd_flag
#endif
      ;
      const double     cost     = sad + bitsCand * sqrtLambdaForFirstPass;

#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        bool isSolidandValid = true;

        for (const auto l: { REF_PIC_LIST_0, REF_PIC_LIST_1 })
        {
          if (mergeCtx.mvFieldNeighbours[mergeCand][l].refIdx >= 0)
          {
            const Mv& mv     = mergeCtx.mvFieldNeighbours[mergeCand][l].mv;
            const int refIdx = mergeCtx.mvFieldNeighbours[mergeCand][l].refIdx;

            mergeCtx.mvValid[mergeCand][l] = tempCS->isClean(pu.Y().bottomRight(), mv, l, refIdx);

            isSolidandValid &= mergeCtx.mvSolid[mergeCand][l];
            isSolidandValid &= mergeCtx.mvValid[mergeCand][l];
          }
        }

        if (!isSolidandValid)
        {
          continue;
        }
      }
#endif

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && (JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_GPM)
      CPelBuf cPredIBC = distParam.cur;
#if JVET_AC0112_IBC_LIC
      if (pu.cu->ibcLicFlag)
      {
        cPredIBC.buf    = foundFracBV ? m_pcInterSearch->m_predictionBeforeLIC.Y().buf    : refBuf.bufAt(xPred, yPred);
        cPredIBC.stride = foundFracBV ? m_pcInterSearch->m_predictionBeforeLIC.Y().stride : refBuf.stride;
      }
#endif
#endif

#if JVET_AC0112_IBC_CIIP
      // Add IBC-CIIP candidates
      if (testIbcCiip)
      {
        int intraDir = ibcCiipIntraList[1];
        if (!intraPredBufSet[intraDir])
        {
          pu.ibcCiipFlag = true;
          pu.intraDir[ChannelType::LUMA] = intraDir;
          intraPredBufSet[intraDir] = true;
          intraPredBuf[intraDir] = m_acMergeBuffer[intraDir + IBC_GPM_MAX_NUM_UNI_CANDS].getBuf(localUnitArea);
          m_pcIntraSearch->initPredIntraParams(pu, pu.Y(), *pu.cs->sps);
          m_pcIntraSearch->predIntraAng(COMPONENT_Y, intraPredBuf[intraDir].Y(), pu);
          pu.ibcCiipFlag = false;
        }
        for (int dirIdx = 0; dirIdx < IBC_CIIP_MAX_NUM_INTRA_CANDS; dirIdx++)
        {
          int height = pu.lheight();
          int width = pu.lwidth();
#if !JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
          const Pel *pPredIbc = refBuf.bufAt(xPred, yPred);
#endif
          Pel *pPredDst = ibcBlendBuf[0]->Y().buf;
          ptrdiff_t dstStride = ibcBlendBuf[0]->Y().stride;
          Pel *pPredIntra = intraPredBuf[ibcCiipIntraList[dirIdx]].Y().buf;
          ptrdiff_t intraStride = intraPredBuf[ibcCiipIntraList[dirIdx]].Y().stride;
          m_pcIntraSearch->m_ibcCiipBlending(pPredDst, dstStride
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                                           , cPredIBC.buf, cPredIBC.stride
#else
                                           , pPredIbc, refBuf.stride
#endif
                                           , pPredIntra, intraStride, wIbc, wIntra, shift, width, height);

          distParam.cur.buf    = pPredDst;
          distParam.cur.stride = dstStride;

          Distortion sad2 = distParam.distFunc(distParam);
          int bitsCand2 = std::min<int>(mergeCand + 1, tempCS->sps->getMaxNumMergeCand() - 1)
                        + dirIdx + (dirIdx == IBC_CIIP_MAX_NUM_INTRA_CANDS - 1 ? 0 : 1 )
                        + 1  // for ibc_ciip_flag
#if JVET_AA0061_IBC_MBVD
                        + (pu.cs->sps->getUseIbcMbvd() ? 1 : 0) // for ibc_mbvd_flag
#endif
          ;
          double cost2 = (double)sad2 + (double)bitsCand2 * sqrtLambdaForFirstPass;
          if (cost2 < ibcCiipBestSatdCost)
          {
            ibcCiipBestMergeCand = mergeCand;
#if JVET_AE0169_BIPREDICTIVE_IBC
            ibcCiipBestIntraDir  = intraDir;
#endif
            ibcCiipBestIntraCand = dirIdx;
            ibcCiipBestSatdCost  = cost2;
          }
        }
      }
#endif

#if JVET_AC0112_IBC_GPM
      // Add IBC-GPM candidates
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && JVET_AE0169_BIPREDICTIVE_IBC
      if ((testIbcGpm || testIbcBi)
#else
      if (testIbcGpm
#endif
#if JVET_AA0070_RRIBC
        && pu.cu->rribcFlipType == 0
#endif
        )
      {
        ibcGpmCandNumValid++;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
        distParamSad.cur = cPredIBC;
#else
        distParamSad.cur.buf = refBuf.bufAt(xPred, yPred);
        distParamSad.cur.stride = refBuf.stride;
#endif
        ibcPredBuf[mergeCandIbcGpm] = m_acMergeBuffer[mergeCandIbcGpm].getBuf(localUnitArea);
        ibcPredBuf[mergeCandIbcGpm].bufs[COMPONENT_Y].copyFrom(distParamSad.cur);
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && JVET_AE0169_BIPREDICTIVE_IBC
        if (testIbcGpm)
        {
#endif
        sadWholeBlk[mergeCandIbcGpm] = distParamSad.distFunc(distParamSad);
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && JVET_AE0169_BIPREDICTIVE_IBC
        }
#endif
      }
#endif

      updateCandList(
#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_GPM
                     ModeIbcInfo(mergeCand)
#else
                     mergeCand
#endif
                   , cost, rdModeList, candCostList
      );
    }

#if JVET_AC0112_IBC_GPM
    if(mergeCtx.numValidMergeCand > 0
#if JVET_AE0169_BIPREDICTIVE_IBC
      && (testIbcGpm || testIbcBi)
#else
      && testIbcGpm
#endif
      )
    {
      mergeCtxIbcGeo = mergeCtx;
#if JVET_AA0070_RRIBC
      m_pcInterSearch->adjustIbcMergeRribcCand(pu, mergeCtxIbcGeo, 0, mergeCtxIbcGeo.numValidMergeCand, isSkipThisCand);
      for (int i = 0; i < skipCandNum[mergeCtx.numValidMergeCand - 1]; i++)
      {
        isSkipThisCand[mergeCtx.numValidMergeCand - 1 - i] = true;
      }
#endif
    }
#endif

#if JVET_AE0169_BIPREDICTIVE_IBC
    // Add bi-predictive IBC candidates
    if (testIbcBi && mergeCtx.numValidMergeCand > 1)
    {
      for (int mergeCand0 = 0; mergeCand0 < mergeCtx.numValidMergeCand - 1; mergeCand0++)
      {
        if (isSkipThisCand[mergeCand0])
        {
          continue;
        }
        for (int mergeCand1 = mergeCand0 + 1; mergeCand1 < mergeCtx.numValidMergeCand; mergeCand1++)
        {
          if (isSkipThisCand[mergeCand1])
          {
            continue;
          }

          mergeCtxIbcGeo.setMergeInfo(pu, mergeCand0); // set bv info in merge mode
          mergeCtxIbcGeo.setIbcL1Info(pu, mergeCand1);

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
          PelBuf refBufBi = predBuf;
          refBufBi.avg(ibcPredBuf[mergeCand0].Y(), ibcPredBuf[mergeCand1].Y());
#else
          Position posL0(pu.bv.getHor(), pu.bv.getVer());
          CPelBuf refBufL0 = refBuf.subBuf(posL0, refBuf);
          Mv bvL1 = pu.mv[1];
          bvL1.changePrecision(MvPrecision::INTERNAL, MvPrecision::ONE);
          Position posL1(bvL1.getHor(), bvL1.getVer());
          CPelBuf refBufL1 = refBuf.subBuf(posL1, refBuf);
          PelBuf refBufBi = predBuf;
          refBufBi.avg(refBufL0, refBufL1);
#endif

#if JVET_AA0070_RRIBC
          m_pcRdCost->setDistParam(distParam, tmpOrgLuma, refBufBi, sps.getBitDepth(ChannelType::LUMA), COMPONENT_Y, useHadamard);
#else
          m_pcRdCost->setDistParam(distParam, origLuma, refBufBi, sps.getBitDepth(ChannelType::LUMA), COMPONENT_Y, useHadamard);
#endif
          Distortion sad = distParam.distFunc(distParam);
          unsigned int bitsCand = mergeCand1 + 1;
#if JVET_AA0061_IBC_MBVD
          if (mergeCand1 == tempCS->sps->getMaxNumIBCMergeCand() - 1)
#else
          if (mergeCand1 == tempCS->sps->getMaxNumMergeCand() - 1)
#endif
          {
            bitsCand--;
          }
#if JVET_AA0061_IBC_MBVD
          if (pu.cs->sps->getUseIbcMbvd())
          {
            bitsCand++; // for ibc_mbvd_flag
          }
#endif
          double cost = (double)sad + (double)bitsCand * sqrtLambdaForFirstPass;
          updateCandList(ModeIbcInfo(mergeCand0
#if JVET_AC0112_IBC_CIIP
                                   , false, 0
#endif
                                   , false, 0, 0, 0, mergeCand0, mergeCand1), cost, rdModeList, candCostList);
        }
      }
    }
#endif

#if JVET_AA0061_IBC_MBVD
    ////////////////////////////////////////////////////////
    // Add IBC-MBVD candidates
#if JVET_AA0070_RRIBC
    int numValidBvIBC = mergeCtxTmp.numValidMergeCand;
#endif
    if (numValidBvIBC)
    {
      if (pu.cs->sps->getUseIbcMbvd())
      {
#if JVET_AA0070_RRIBC
        for (unsigned int mergeCand = 0; mergeCand < mergeCtxTmp.numValidMergeCand; mergeCand++)
        {
          mergeCtxTmp.setMergeInfo(pu, mergeCand); // set bv info in merge mode

#if !IBC_LIST_MODIFY //should have already been checked at merge list construction
          const int xPred = pu.bv.getHor();
          const int yPred = pu.bv.getVer();
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
          if (PU::checkValidBvPU(pu, COMPONENT_Y, pu.mv[0], true) == IBC_BV_INVALID)   // not valid bv derived
#else
          if (!m_pcInterSearch->isValidBv(pu, cuPelX, cuPelY, roiWidth, roiHeight, picWidth, picHeight, xPred, yPred, ctuWidth))  // not valid bv derived
#endif
#else
          if (pu.bv.getHor() == 0 && pu.bv.getVer() == 0)
#endif
          {
            numValidBvIBC--;
            continue;
          }
        }
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
        const int baseNum = std::min(std::min(numValidBvIBC, IBC_MBVD_BASE_NUM), (int)tempCS->sps->getMaxNumIBCMergeCand());
        mergeCtxTmp.numValidMergeCand = baseNum;
#else
        const int baseNum = std::min(numValidBvIBC, IBC_MBVD_BASE_NUM);
#endif
#if !JVET_AA0070_RRIBC
        mergeCtxTmp = mergeCtx;
#endif
        PU::getIbcMbvdMergeCandidates(pu, mergeCtxTmp, baseNum);

#if IBC_ARMC_TM
        {
          bool flag = pu.ibcMbvdMergeFlag;
          pu.ibcMbvdMergeFlag = true;
          m_pcInterSearch->sortIbcMergeMbvdCandidates(pu, mergeCtxTmp, ibcMbvdLUT, ibcMbvdValidNum);
          pu.ibcMbvdMergeFlag = flag;
        }      
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
        struct CheckBiSadList
        {
          int mmvdMergeCandtemp;
          Distortion sad;
        };
        CheckBiSadList mbvdSadList[IBC_MBVD_NUM_BI_CANDIDATES];
        int numMbvdSadList = 0;
        bool testIbcBiMbvd = tempCS->slice->getBiPredictionIBCFlag();
        if (testIbcBiMbvd)
        {
          for (int i = 0; i < IBC_MBVD_NUM_BI_CANDIDATES; i++)
          {
            mbvdSadList[i].mmvdMergeCandtemp = -1;
            mbvdSadList[i].sad = std::numeric_limits<Distortion>::max();
          }
        }
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
        CPelBuf predBufMbvd[IBC_MBVD_SIZE_ENC * IBC_MBVD_BASE_NUM];
#endif
#endif

        const int tempNum =
                            baseNum * IBC_MBVD_MAX_REFINE_NUM;
        for (unsigned int mmvdMergeCandtemp = 0; mmvdMergeCandtemp < tempNum; mmvdMergeCandtemp++)
        {
          int baseIdx = 0;
          baseIdx = mmvdMergeCandtemp / IBC_MBVD_MAX_REFINE_NUM;
          if (mmvdMergeCandtemp - (mmvdMergeCandtemp / IBC_MBVD_MAX_REFINE_NUM) * IBC_MBVD_MAX_REFINE_NUM >= IBC_MBVD_SIZE_ENC)
          {
            continue;
          }
          if (mmvdMergeCandtemp - (mmvdMergeCandtemp / IBC_MBVD_MAX_REFINE_NUM) * IBC_MBVD_MAX_REFINE_NUM >= ibcMbvdValidNum[baseIdx])
          {
            continue;
          }
          unsigned int mmvdMergeCand = ibcMbvdLUT[mmvdMergeCandtemp];
          bool mbvdCandMisAlign = mergeCtxTmp.setIbcMbvdMergeCandiInfo(pu, mmvdMergeCandtemp, mmvdMergeCand);
          CHECK(mbvdCandMisAlign, "MBVD candidate is invalid");

          int xPred = pu.bv.getHor();
          int yPred = pu.bv.getVer();

          PU::spanMotionInfo(pu, mergeCtxTmp);

#if JVET_AA0070_RRIBC
          m_pcRdCost->setDistParam(distParam, *tmpOrgLumaRRIBC[pu.cu->rribcFlipType], refBuf, sps.getBitDepth(ChannelType::LUMA), COMPONENT_Y, useHadamard);
#endif

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
#if JVET_AE0169_BIPREDICTIVE_IBC
          int bufNum = 
                       mmvdMergeCandtemp - (baseIdx * IBC_MBVD_MAX_REFINE_NUM) + (baseIdx * IBC_MBVD_SIZE_ENC);
#endif
          bool foundFracBV = isFracBv(pu.mv[0]);
          if (foundFracBV)
          {
#if JVET_AE0169_BIPREDICTIVE_IBC
            if (testIbcCiip || testIbcBiMbvd)
            {
              if (pu.cu->ibcLicFlag)
              {
                predBuf = tempCS->getPredBuf(pu.Y());
                m_pcInterSearch->m_predictionBeforeLIC = m_acMbvdBuffer[bufNum].getBuf(localUnitArea);
                predBufMbvd[bufNum] = m_pcInterSearch->m_predictionBeforeLIC.Y();
              }
              else
              {
                predBuf = m_acMbvdBuffer[bufNum].getBuf(localUnitArea).Y();
                predBufMbvd[bufNum] = predBuf;
              }
              predUnitBuf = PelUnitBuf(pu.chromaFormat, predBuf);
            }
#endif
#if JVET_AC0112_IBC_LIC && JVET_AC0112_IBC_CIIP
            m_pcInterSearch->m_storeBeforeLIC = pu.cu->ibcLicFlag;
#endif
            m_pcInterSearch->getPredIBCBlk(pu, COMPONENT_Y, pu.cu->slice->getPic(), pu.mv[0], predUnitBuf, encOptMC);
#if JVET_AC0112_IBC_LIC && JVET_AC0112_IBC_CIIP
            m_pcInterSearch->m_storeBeforeLIC = false;
#endif
            distParam.cur = predBuf;
          }
          else
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && JVET_AE0169_BIPREDICTIVE_IBC
          {
            if (testIbcCiip || testIbcBiMbvd)
            {
              predBuf = tempCS->getPredBuf(pu.Y());
              predBufMbvd[bufNum] = refBuf;
              predBufMbvd[bufNum].buf = refBuf.bufAt(xPred, yPred);
            }
#endif
#endif
#if JVET_AC0112_IBC_LIC
          if (pu.cu->ibcLicFlag)
          {
            Pel* piPred = predBuf.buf;
            int predStride = (int)predBuf.stride;
            int height = predBuf.height;
            int width = predBuf.width;
            for (int h = 0; h < height; h++)
            {
              memcpy(piPred, refBuf.bufAt(xPred, yPred + h), width * sizeof(Pel));
              piPred += predStride;
            }
            m_pcInterSearch->xLocalIlluComp(pu, COMPONENT_Y
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                                          , pu.mv[0]
#else
                                          , pu.bv
#endif
                                          , predBuf
#if JVET_AG0136_INTRA_TMP_LIC
                                          , true
#endif
            );
            distParam.cur = predBuf;
          }
          else
#endif
          distParam.cur.buf = refBuf.bufAt(xPred, yPred);
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && JVET_AE0169_BIPREDICTIVE_IBC
          }
#endif

          Distortion sad = distParam.distFunc(distParam);
#if JVET_AE0169_BIPREDICTIVE_IBC
          if (testIbcBiMbvd)
          {
            int pos;
            for (pos = 0; pos < IBC_MBVD_NUM_BI_CANDIDATES; pos++)
            {
              if (sad < mbvdSadList[pos].sad)
              {
                break;
              }
            }
            if (pos < IBC_MBVD_NUM_BI_CANDIDATES)
            {
              for (int i = std::min(numMbvdSadList, IBC_MBVD_NUM_BI_CANDIDATES - 1); i > pos; i--)
              {
                mbvdSadList[i] = mbvdSadList[i - 1];
              }
              mbvdSadList[pos].mmvdMergeCandtemp = mmvdMergeCandtemp;
              mbvdSadList[pos].sad = sad;
              numMbvdSadList = std::min(numMbvdSadList + 1, IBC_MBVD_NUM_BI_CANDIDATES);
            }
          }
#endif
          uint32_t bitsCand = PU::getIbcMbvdEstBits(pu, mmvdMergeCandtemp);
#if JVET_AC0112_IBC_CIIP
          uint32_t ibcMbvdBits = bitsCand;
#endif
          bitsCand++; // for ibc_mbvd_flag
#if JVET_AC0112_IBC_CIIP && JVET_AE0169_BIPREDICTIVE_IBC
          if (testIbcCiip)
          {
            bitsCand++; // for ibc_ciip_flag
          }
#endif
          double cost = (double)sad + (double)bitsCand * sqrtLambdaForFirstPass;

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && JVET_AC0112_IBC_CIIP
#if !JVET_AE0169_BIPREDICTIVE_IBC
          CPelBuf cPredIBC = distParam.cur;
#if JVET_AC0112_IBC_LIC
          if (pu.cu->ibcLicFlag)
          {
            cPredIBC.buf = foundFracBV ? m_pcInterSearch->m_predictionBeforeLIC.Y().buf : refBuf.bufAt(xPred, yPred);
            cPredIBC.stride = foundFracBV ? m_pcInterSearch->m_predictionBeforeLIC.Y().stride : refBuf.stride;
          }
#endif
#endif
#endif
#if JVET_AC0112_IBC_CIIP
          if (testIbcCiip)
          {
            int intraDir = ibcCiipIntraList[1];
            if (!intraPredBufSet[intraDir])
            {
              pu.ibcCiipFlag = true;
              pu.intraDir[ChannelType::LUMA] = intraDir;
              intraPredBufSet[intraDir] = true;
              intraPredBuf[intraDir] = m_acMergeBuffer[intraDir + IBC_GPM_MAX_NUM_UNI_CANDS].getBuf(localUnitArea);
              m_pcIntraSearch->initPredIntraParams(pu, pu.Y(), *pu.cs->sps, 0);
              m_pcIntraSearch->predIntraAng(COMPONENT_Y, intraPredBuf[intraDir].Y(), pu);
              pu.ibcCiipFlag = false;
            }
            for (int dirIdx = 0; dirIdx < IBC_CIIP_MAX_NUM_INTRA_CANDS; dirIdx++)
            {
              int height = pu.lheight();
              int width = pu.lwidth();
#if !JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
              const Pel *pPredIbc = refBuf.bufAt(xPred, yPred);
#endif
              Pel* pPredDst = ibcBlendBuf[0]->Y().buf;
              int dstStride = (int)ibcBlendBuf[0]->Y().stride;
              Pel* pPredIntra = intraPredBuf[ibcCiipIntraList[dirIdx]].Y().buf;
              int intraStride = (int)intraPredBuf[ibcCiipIntraList[dirIdx]].Y().stride;
              m_pcIntraSearch->m_ibcCiipBlending(pPredDst, dstStride
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
#if JVET_AE0169_BIPREDICTIVE_IBC
                                               , predBufMbvd[bufNum].buf, predBufMbvd[bufNum].stride
#else
                                               , cPredIBC.buf, cPredIBC.stride
#endif
#else
                                               , pPredIbc, refBuf.stride
#endif
                                               , pPredIntra, intraStride, wIbc, wIntra, shift, width, height);

              distParam.cur.buf = pPredDst;
              distParam.cur.stride = dstStride;

              Distortion sad2 = distParam.distFunc(distParam);
              uint32_t bitsCand2 = ibcMbvdBits;
              bitsCand2++; // for ibc_mbvd_flag
              bitsCand2 += dirIdx + 1;
#if JVET_AE0169_BIPREDICTIVE_IBC
              bitsCand2++; // for ibc_ciip_flag
#endif
              if (dirIdx == IBC_CIIP_MAX_NUM_INTRA_CANDS - 1)
              {
                bitsCand2--;
              }
              double cost2 = (double)sad2 + (double)bitsCand2 * sqrtLambdaForFirstPass;
              if (cost2 < ibcCiipBestSatdCost)
              {
                ibcCiipBestMergeCand = mmvdMergeCandtemp + mergeCtx.numValidMergeCand;
#if JVET_AE0169_BIPREDICTIVE_IBC
                ibcCiipBestIntraDir = intraDir;
#endif
                ibcCiipBestIntraCand = dirIdx;
                ibcCiipBestSatdCost = cost2;
              }
            }
          }
#endif

          int tmpMrgIdx = mmvdMergeCandtemp + mergeCtx.numValidMergeCand;
          updateCandList(
#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_GPM
                         ModeIbcInfo(tmpMrgIdx)
#else
                         tmpMrgIdx
#endif
                       , cost, rdModeList, candCostList);
        } //mmvdMergeCandtemp loop
#if JVET_AE0169_BIPREDICTIVE_IBC
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
        m_pcInterSearch->m_predictionBeforeLIC = *mrgPredBufWoLIC[0];
        predBuf = tempCS->getPredBuf(pu.Y());
#endif
        if (testIbcBiMbvd && numMbvdSadList > 0)
        {
          bool checkBiMbvd[IBC_MBVD_BASE_NUM] = { false, };
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
          PelBuf mbvdCenterBuf[IBC_MBVD_BASE_NUM];
#endif

          for (int candIdx = 0; candIdx < numMbvdSadList; candIdx++)
          {
            int baseIdx = mbvdSadList[candIdx].mmvdMergeCandtemp / IBC_MBVD_MAX_REFINE_NUM;
            if (!mergeCtxTmp.rribcFlipTypes[baseIdx])
            {
              checkBiMbvd[baseIdx] = true;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
              const Mv& baseBv = 
                                 mergeCtxTmp.ibcMbvdBaseBv[baseIdx][0].mv;
              bool foundFracBV = isFracBv(baseBv);
              if (foundFracBV)
              {
                mbvdCenterBuf[baseIdx] = m_acMergeTmpBuffer[baseIdx].getBuf(localUnitArea).Y();
#if JVET_AC0112_IBC_LIC && JVET_AC0112_IBC_CIIP
                m_pcInterSearch->m_storeBeforeLIC = false;
#endif
                PelUnitBuf dstPic = PelUnitBuf(pu.chromaFormat, mbvdCenterBuf[baseIdx]);
                m_pcInterSearch->getPredIBCBlk(pu, COMPONENT_Y, pu.cu->slice->getPic(), baseBv, dstPic, encOptMC);
              }
#endif
            }
          }
          for (unsigned int mmvdMergeCandidx0 = 0; mmvdMergeCandidx0 < numMbvdSadList; mmvdMergeCandidx0++)
          {
            for (unsigned int mmvdMergeCandidx1 = mmvdMergeCandidx0 + 1; mmvdMergeCandidx1 < numMbvdSadList + baseNum; mmvdMergeCandidx1++)
            {
              int mmvdMergeCandtemp0 = mbvdSadList[mmvdMergeCandidx0].mmvdMergeCandtemp;
              int mmvdMergeCandtemp1;
              int mmvdMergeCand1;
              if (mmvdMergeCandidx1 >= numMbvdSadList)
              {
                mmvdMergeCandtemp1 = mmvdMergeCandidx1 - numMbvdSadList;
                if (!checkBiMbvd[mmvdMergeCandtemp1])
                {
                  continue;
                }
                mmvdMergeCand1 = -1;
              }
              else
              {
                mmvdMergeCandtemp1 = mbvdSadList[mmvdMergeCandidx1].mmvdMergeCandtemp;
                if (mmvdMergeCandtemp0 > mmvdMergeCandtemp1)
                {
                  std::swap(mmvdMergeCandtemp0, mmvdMergeCandtemp1);
                }
                mmvdMergeCand1 = ibcMbvdLUT[mmvdMergeCandtemp1];
                mmvdMergeCandtemp1 += IBC_MRG_MAX_NUM_CANDS;
              }
              int mmvdMergeCand0 = ibcMbvdLUT[mmvdMergeCandtemp0];
              bool mbvdCandMisAlign = mergeCtxTmp.setIbcMbvdMergeCandiInfo(pu, mmvdMergeCandtemp0, mmvdMergeCand0, mmvdMergeCandtemp1, mmvdMergeCand1);
              CHECK(mbvdCandMisAlign, "MBVD candidate is invalid");

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
              int baseIdx0 = mmvdMergeCandtemp0 / IBC_MBVD_MAX_REFINE_NUM;
              int bufNum0 = mmvdMergeCandtemp0 - (baseIdx0 * IBC_MBVD_MAX_REFINE_NUM) + (baseIdx0 * IBC_MBVD_SIZE_ENC);
              CPelBuf refBufL1;
              if (mmvdMergeCandidx1 >= numMbvdSadList)
              {
                bool foundFracBV = isFracBv(pu.mv[1]);
                if (foundFracBV)
                {
                  refBufL1 = mbvdCenterBuf[mmvdMergeCandtemp1];
                }
                else
                {
                  Mv bvL1 = pu.mv[1];
                  bvL1.changePrecision(MvPrecision::SIXTEENTH, MvPrecision::ONE);
                  Position posL1(bvL1.getHor(), bvL1.getVer());
                  refBufL1 = refBuf.subBuf(posL1, refBuf);
                }
              }
              else
              {
                int baseIdx1 = (mmvdMergeCandtemp1 - IBC_MRG_MAX_NUM_CANDS) / IBC_MBVD_MAX_REFINE_NUM;
                int bufNum1 = (mmvdMergeCandtemp1 - IBC_MRG_MAX_NUM_CANDS) - (baseIdx1 * IBC_MBVD_MAX_REFINE_NUM) + (baseIdx1 * IBC_MBVD_SIZE_ENC);
                refBufL1 = predBufMbvd[bufNum1];
              }
              PelBuf refBufBi = predBuf;
              refBufBi.avg(predBufMbvd[bufNum0], refBufL1);
#else
              Position posL0(pu.bv.getHor(), pu.bv.getVer());
              CPelBuf refBufL0 = refBuf.subBuf(posL0, refBuf);
              Mv bvL1 = pu.mv[1];
              bvL1.changePrecision(MvPrecision::INTERNAL, MvPrecision::ONE);
              Position posL1(bvL1.getHor(), bvL1.getVer());
              CPelBuf refBufL1 = refBuf.subBuf(posL1, refBuf);
              PelBuf refBufBi = predBuf;
              refBufBi.avg(refBufL0, refBufL1);
#endif

              m_pcRdCost->setDistParam(distParam, tmpOrgLuma, refBufBi, sps.getBitDepth(ChannelType::LUMA), COMPONENT_Y, useHadamard);
              Distortion sad = distParam.distFunc(distParam);
              uint32_t bitsCand = PU::getIbcMbvdEstBits(pu, mmvdMergeCandtemp0, mmvdMergeCandtemp1);
              bitsCand += 2; // for ibc_mbvd_flag+ibc_mbvd_mode
              double cost = (double)sad + (double)bitsCand * sqrtLambdaForFirstPass;

              int tmpMrgIdx = mmvdMergeCandtemp0 + mergeCtx.numValidMergeCand;
              updateCandList(
#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_GPM
                             ModeIbcInfo(tmpMrgIdx
#if JVET_AC0112_IBC_CIIP
                                        , false, 0
#endif
#if JVET_AC0112_IBC_GPM
                                        , false, 0, 0, 0
#endif
#if JVET_AC0112_IBC_GPM || JVET_AE0169_BIPREDICTIVE_IBC
                                        , mmvdMergeCandtemp0, mmvdMergeCandtemp1
#endif
                             )
#else
                             tmpMrgIdx
#endif
                           , cost, rdModeList, candCostList);
            }
          }
        }
#endif
      }
    }
#endif

#if JVET_AA0070_RRIBC
    m_tmpStorageCUflipH.destroy();
    m_tmpStorageCUflipV.destroy();
#endif

#if JVET_AC0112_IBC_GPM
    static_vector<int, IBC_GPM_MAX_TRY_WEIGHTED_SATD> geoSplitDirList;
    static_vector<int, IBC_GPM_MAX_TRY_WEIGHTED_SATD> geoMergeCand0;
    static_vector<int, IBC_GPM_MAX_TRY_WEIGHTED_SATD> geoMergeCand1;
    static_vector<uint8_t, IBC_GPM_MAX_TRY_WEIGHTED_SATD>  geoBldIdxList;
    static_vector<double,  IBC_GPM_MAX_TRY_WEIGHTED_SATD>  geoSADCostList;
    int numSATDCands = IBC_GPM_MAX_TRY_WEIGHTED_SATD;
    double ibcGpmBestSatdCost = MAX_DOUBLE;
    int bestCandidateIdx = 0;
    int m_numIbcCandPerPar = 6;
    if (testIbcGpm && ibcGpmCandNumValid > 0)
    {
      int bitsCandSplit = floorLog2(IBC_GPM_MAX_SPLIT_DIR_SECOND_SET_NUM) + 1;

      int wIdx = floorLog2(cu.lwidth())  - GEO_MIN_CU_LOG2;
      int hIdx = floorLog2(cu.lheight()) - GEO_MIN_CU_LOG2;
#if JVET_AJ0107_GPM_SHAPE_ADAPT
      for (int splitDirIdx = 0; splitDirIdx < GEO_NUM_PARTITION_MODE; splitDirIdx++)
#else
      for (int splitDir = 0; splitDir < GEO_NUM_PARTITION_MODE; splitDir++)
#endif
      {
#if JVET_AJ0107_GPM_SHAPE_ADAPT
        if (splitDirIdx >= IBC_GPM_MAX_SPLIT_DIR_SECOND_SET_NUM + IBC_GPM_MAX_SPLIT_DIR_FIRST_SET_NUM)
#else
        if (!g_ibcGpmSecondSetSplitDir[splitDir] && g_geoParams[splitDir].angleIdx % 8 != 0)
#endif
        {
          continue;
        }
        int maskStride = 0, maskStride2 = 0;
        int stepX = 1;
        Pel* sadMask;
#if JVET_AJ0107_GPM_SHAPE_ADAPT
        int splitDir = g_ibcGpmSplitDir[splitDirIdx];
#endif
        int16_t angle = g_geoParams[splitDir].angleIdx;
        if (g_angle2mirror[angle] == 2)
        {
          maskStride = -GEO_WEIGHT_MASK_SIZE;
          maskStride2 = -(int)cu.lwidth();
          sadMask = &g_globalGeoEncSADmask[g_angle2mask[g_geoParams[splitDir].angleIdx]][(GEO_WEIGHT_MASK_SIZE - 1 - g_weightOffset[splitDir][hIdx][wIdx][1]) * GEO_WEIGHT_MASK_SIZE + g_weightOffset[splitDir][hIdx][wIdx][0]];
        }
        else if (g_angle2mirror[angle] == 1)
        {
          stepX = -1;
          maskStride2 = cu.lwidth();
          maskStride = GEO_WEIGHT_MASK_SIZE;
          sadMask = &g_globalGeoEncSADmask[g_angle2mask[g_geoParams[splitDir].angleIdx]][g_weightOffset[splitDir][hIdx][wIdx][1] * GEO_WEIGHT_MASK_SIZE + (GEO_WEIGHT_MASK_SIZE - 1 - g_weightOffset[splitDir][hIdx][wIdx][0])];
        }
        else
        {
          maskStride = GEO_WEIGHT_MASK_SIZE;
          maskStride2 = -(int)cu.lwidth();
          sadMask = &g_globalGeoEncSADmask[g_angle2mask[g_geoParams[splitDir].angleIdx]][g_weightOffset[splitDir][hIdx][wIdx][1] * GEO_WEIGHT_MASK_SIZE + g_weightOffset[splitDir][hIdx][wIdx][0]];
        }
        Distortion sadSmall = 0, sadLarge = 0;
        double tempCost = 0;
#if JVET_AA0070_RRIBC
        m_pcRdCost->setDistParam(distParam, tmpOrgLuma, refBuf.buf, refBuf.stride, sadMask, maskStride, stepX, maskStride2, sps.getBitDepth(ChannelType::LUMA), COMPONENT_Y);
#else
        if (tempCS->slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())
        {
          const CompArea &area = cu.blocks[COMPONENT_Y];
          CompArea    tmpArea(COMPONENT_Y, area.chromaFormat, Position(0, 0), area.size());
          PelBuf tmpLuma = m_tmpStorageCtu->getBuf(tmpArea);
          tmpLuma.rspSignal(m_pcReshape->getFwdLUT());
          m_pcRdCost->setDistParam(distParam, tmpLuma, refBuf.buf, refBuf.stride, sadMask, maskStride, stepX, maskStride2, sps.getBitDepth(ChannelType::LUMA), COMPONENT_Y);
        }
        else
        {
          m_pcRdCost->setDistParam(distParam, tempCS->getOrgBuf().Y(), refBuf.buf, refBuf.stride, sadMask, maskStride, stepX, maskStride2, sps.getBitDepth(ChannelType::LUMA), COMPONENT_Y);
        }
#endif
        for (uint8_t mergeCand = 0; mergeCand < mergeCtx.numValidMergeCand; mergeCand++)
        {
          if (isSkipThisCand[mergeCand])
          {
            continue;
          }
          distParam.cur = ibcPredBuf[mergeCand].Y();
          sadLarge = distParam.distFunc(distParam);
          tempCost = (double)sadLarge;
#if JVET_AJ0107_GPM_SHAPE_ADAPT
          splitDir = splitDirIdx; // Temporarily set to splitDirIdx 
#endif
          m_geoCostList.insert(splitDir, 0, mergeCand
#if GPM_BASE_CHANGE
                             , 0
#endif
                             , tempCost);
          sortCandList(tempCost, mergeCand, sadCostList0[splitDir], mergeCandList0[splitDir], m_numIbcCandPerPar);
          sadSmall = sadWholeBlk[mergeCand] - sadLarge;
          tempCost = (double)sadSmall;
          m_geoCostList.insert(splitDir, 1, mergeCand
#if GPM_BASE_CHANGE
                             , 0
#endif
                             , tempCost);
          sortCandList(tempCost, mergeCand, sadCostList1[splitDir], mergeCandList1[splitDir], m_numIbcCandPerPar);
#if JVET_AJ0107_GPM_SHAPE_ADAPT
          splitDir = g_ibcGpmSplitDir[splitDirIdx];
#endif
        }

        for (uint8_t mergeCand = IBC_GPM_MAX_NUM_UNI_CANDS; mergeCand < IBC_GPM_MAX_NUM_UNI_CANDS + IBC_GPM_MAX_NUM_INTRA_CANDS; mergeCand++)
        {
          int intraIdx = mergeCand - IBC_GPM_MAX_NUM_UNI_CANDS;
#if JVET_AJ0107_GPM_SHAPE_ADAPT
          int splitDir = splitDirIdx;
#endif
          int rdobuffer = ibcGpmIntraCandList[splitDir][0][intraIdx];
          distParam.cur = intraPredBuf[rdobuffer].Y();
          sadLarge = distParam.distFunc(distParam);
          tempCost = (double)sadLarge;
          m_geoCostList.insert(splitDir, 0, mergeCand
#if GPM_BASE_CHANGE
                             , 0
#endif
                             , tempCost);
          sortIntraCandList(tempCost, mergeCand, intraSadCostList0[splitDir], intraCandList0[splitDir]);

          if (ibcGpmIntraCandList[splitDir][0][intraIdx] != ibcGpmIntraCandList[splitDir][1][intraIdx])
          {
            rdobuffer = ibcGpmIntraCandList[splitDir][1][intraIdx];
            distParam.cur = intraPredBuf[rdobuffer].Y();
            sadLarge = distParam.distFunc(distParam);
          }
          sadSmall = sadIntraWholeBlk[rdobuffer] - sadLarge;
          tempCost = (double)sadSmall;
          m_geoCostList.insert(splitDir, 1, mergeCand
#if GPM_BASE_CHANGE
                             , 0
#endif
                             , tempCost);
          sortIntraCandList(tempCost, mergeCand, intraSadCostList1[splitDir], intraCandList1[splitDir]);
        }
      }

      for (int splitDir = 0; splitDir < GEO_NUM_PARTITION_MODE; splitDir++)
      {
#if JVET_AJ0107_GPM_SHAPE_ADAPT
        if (splitDir >= IBC_GPM_MAX_SPLIT_DIR_SECOND_SET_NUM + IBC_GPM_MAX_SPLIT_DIR_FIRST_SET_NUM)
#else
        if (!g_ibcGpmSecondSetSplitDir[splitDir] && g_geoParams[splitDir].angleIdx % 8 != 0)
#endif
        {
          continue;
        }
        uint8_t numCandMerge0 = std::min(m_numIbcCandPerPar, (int)mergeCandList0[splitDir].size());
        uint8_t numCandIntra0 = (uint8_t)intraCandList0[splitDir].size();
        uint8_t numCandPart0 = numCandMerge0 + numCandIntra0;
        for (uint8_t candIdx0 = 0; candIdx0 < numCandPart0; candIdx0++)
        {
          uint8_t mergeCand0 = candIdx0 < numCandMerge0 ? mergeCandList0[splitDir][candIdx0] : intraCandList0[splitDir][candIdx0 - numCandMerge0];
          uint8_t numCandMerge1 = std::min(m_numIbcCandPerPar, (int)mergeCandList1[splitDir].size());
          uint8_t numCandIntra1 = candIdx0 < numCandMerge0 ? (uint8_t)intraCandList1[splitDir].size() : 0;
          uint8_t numCandPart1 = numCandMerge1 + numCandIntra1;
          uint8_t candStart1 = 0;
          for (uint8_t candIdx1 = candStart1; candIdx1 < numCandPart1; candIdx1++)
          {
            uint8_t mergeCand1 = candIdx1 < numCandMerge1 ? mergeCandList1[splitDir][candIdx1] : intraCandList1[splitDir][candIdx1 - numCandMerge1];
            if (mergeCand0 == mergeCand1)
            {
              continue;
            }
            if ((candIdx0 >= numCandMerge0 && candIdx1 >= numCandMerge1) || (candIdx0 < numCandMerge0 && candIdx1 < numCandMerge1))
            {
              continue;
            }
            if (isSkipThisCand[mergeCand0] || isSkipThisCand[mergeCand1])
            {
              continue;
            }
#if GPM_BASE_CHANGE
            double tempCost = m_geoCostList.getCost(splitDir, mergeCand0, 0, mergeCand1, 0);
#else
            const MergeIdxPair mergeIdxPair = { mergeCand0, mergeCand1 };
            double tempCost = m_geoCostList.getCost(splitDir, mergeIdxPair);
#endif
            updateGeoIbcCandList(tempCost, splitDir, mergeCand0, mergeCand1, 0, 0, geoSADCostList, geoSplitDirList, geoMergeCand0, geoMergeCand1, numSATDCands);
          }
        }
      }

#if JVET_AA0070_RRIBC
      m_pcRdCost->setDistParam(distParam, tmpOrgLuma, m_acMergeBuffer[0].Y(), sps.getBitDepth(ChannelType::LUMA), COMPONENT_Y, useHadamard);
#else
      if (tempCS->slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())
      {
        const CompArea &area = cu.blocks[COMPONENT_Y];
        CompArea tmpArea(COMPONENT_Y, area.chromaFormat, Position(0, 0), area.size());
        PelBuf tmpLuma = m_tmpStorageCtu->getBuf(tmpArea);
        tmpLuma.rspSignal( m_pcReshape->getFwdLUT());
        m_pcRdCost->setDistParam(distParam, tmpLuma, m_acMergeBuffer[0].Y(), sps.getBitDepth(ChannelType::LUMA), COMPONENT_Y, useHadamard);
      }
      else
      {
        m_pcRdCost->setDistParam(distParam, tempCS->getOrgBuf().Y(), m_acMergeBuffer[0].Y(), sps.getBitDepth(ChannelType::LUMA), COMPONENT_Y, useHadamard);
      }
#endif
      int numberGeoCandChecked = (int)geoSADCostList.size();
      for (uint8_t bldIdx = 0; bldIdx < IBC_GPM_NUM_BLENDING; bldIdx++)
      {
        for (uint8_t candidateIdx = 0; candidateIdx < numberGeoCandChecked; candidateIdx++)
        {
          int splitDir = geoSplitDirList[candidateIdx];
          int mergeCand0 = geoMergeCand0[candidateIdx];
          int mergeCand1 = geoMergeCand1[candidateIdx];
          int isIntra0 = (mergeCand0 >= IBC_GPM_MAX_NUM_UNI_CANDS) ? 1 : 0;
          int isIntra1 = (mergeCand1 >= IBC_GPM_MAX_NUM_UNI_CANDS) ? 1 : 0;
#if JVET_AJ0107_GPM_SHAPE_ADAPT
          int bitsCand = 1 + (g_geoParams[g_ibcGpmSplitDir[splitDir]].angleIdx % 8 == 0 ? 4 : bitsCandSplit);
#else
          int bitsCand = 1 + (g_geoParams[splitDir].angleIdx % 8 == 0 ? 4 : bitsCandSplit);
#endif
          if (IBC_GPM_NUM_BLENDING > 1)
          {
            bitsCand++;
            if (bldIdx > 0)
            {
              bitsCand += 2;
            }
          }
#if JVET_AE0169_BIPREDICTIVE_IBC
          if (!isIntra0 && tempCS->sps->getMaxNumIBCMergeCand() > 1)
          {
            bitsCand++;
          }
#endif
          {
            PelUnitBuf predSrc0, predSrc1;
            if (isIntra0)
            {
              int intraIdx0 = mergeCand0 - IBC_GPM_MAX_NUM_UNI_CANDS;
              int rdoBuffer = ibcGpmIntraCandList[splitDir][0][intraIdx0];
              predSrc0 = intraPredBuf[rdoBuffer];
              bitsCand += intraIdx0 + 1;
              if (intraIdx0 == IBC_GPM_MAX_NUM_INTRA_CANDS - 1)
              {
                bitsCand--;
              }
            }
            else
            {
              predSrc0 = ibcPredBuf[mergeCand0];
              int tempMergeCand0 = mergeCand0 > mergeCtx.numValidMergeCand ? mergeCand0 - mergeCtx.numValidMergeCand : mergeCand0;
              bitsCand += tempMergeCand0 + 1;
              if (tempMergeCand0 == tempCS->sps->getMaxNumIBCMergeCand() - 1)
              {
                bitsCand--;
              }
            }
            if (isIntra1)
            {
              int intraIdx1 = mergeCand1 - IBC_GPM_MAX_NUM_UNI_CANDS;
              int rdoBuffer = ibcGpmIntraCandList[splitDir][1][intraIdx1];
              predSrc1 = intraPredBuf[rdoBuffer];
              bitsCand += intraIdx1 + 1;
              if (intraIdx1 == IBC_GPM_MAX_NUM_INTRA_CANDS - 1)
              {
                bitsCand--;
              }
            }
            else
            {
              predSrc1 = ibcPredBuf[mergeCand1];
              int tempMergeCand1 = mergeCand1 > mergeCtx.numValidMergeCand ? mergeCand1 - mergeCtx.numValidMergeCand : mergeCand1;
              bitsCand += tempMergeCand1 + 1;
              if (tempMergeCand1 == tempCS->sps->getMaxNumIBCMergeCand() - 1)
              {
                bitsCand--;
              }
#if JVET_AE0169_BIPREDICTIVE_IBC
              if (!isIntra0 && mergeCand1 > mergeCand0)
              {
                bitsCand--;
              }
#endif
            }
#if JVET_AJ0107_GPM_SHAPE_ADAPT
            m_pcInterSearch->weightedGeoBlk(pu, g_ibcGpmSplitDir[splitDir], ChannelType::LUMA, *geoCombBuf[0], predSrc0, predSrc1, true);
#else
            m_pcInterSearch->weightedGeoBlk(pu, splitDir, ChannelType::LUMA, *geoCombBuf[0], predSrc0, predSrc1, true);
#endif
          }
          distParam.cur.buf = geoCombBuf[0]->Y().buf;
          distParam.cur.stride = geoCombBuf[0]->Y().stride;
          Distortion sad = distParam.distFunc(distParam);
          double updateCost = (double)sad;
#if JVET_AC0112_IBC_CIIP
          if (testIbcCiip)
          {
            bitsCand++; // for ibc_ciip_flag
          }
#endif
#if JVET_AC0112_IBC_GPM
          bitsCand++; // for ibc_gpm_flag
#endif
#if JVET_AA0061_IBC_MBVD
          if (pu.cs->sps->getUseIbcMbvd())
          {
            bitsCand++; // for ibc_mbvd_flag
          }
#endif
          updateCost += bitsCand * sqrtLambdaForFirstPass;
          if (updateCost < ibcGpmBestSatdCost)
          {
            bestCandidateIdx = candidateIdx * IBC_GPM_NUM_BLENDING + bldIdx;
            ibcGpmBestSatdCost = updateCost;
          }
        }
      }
    }
#endif

    // Try to limit number of candidates using SATD-costs
    if (!candCostList.empty())
    {
      // Keep only elements with a cost within MRG_FAST_RATIO times the lowest cost
      double th = MRG_FAST_RATIO * candCostList[0];
#if JVET_AE0169_BIPREDICTIVE_IBC
      if (m_pcEncCfg->getIBCFastMethod() & IBC_FAST_METHOD_NONSCC)
      {
        double intraCost = useHadamard ? m_pcIntraSearch->getBestIntraSADHADCost() : m_pcIntraSearch->getBestIntraSADCost();
        double bvpCost   = (double)m_pcInterSearch->getBestBvpSADHADCost();
        th = std::min(th, 1.1 * std::min(intraCost, bvpCost));
      }
#endif
      rdModeList.resize(std::distance(candCostList.begin(), std::find_if(candCostList.begin() + 1, candCostList.end(),
                                                                         [th](double c) { return c > th; })));

#if JVET_AC0112_IBC_CIIP
      if (testIbcCiip && ibcCiipBestSatdCost != MAX_DOUBLE)
      {
        if (ibcCiipBestSatdCost < candCostList[candCostList.size() - 1])
        {
          rdModeList.resize(rdModeList.size() + 1);
          rdModeList[rdModeList.size() - 1].mergeCand = ibcCiipBestMergeCand;
          rdModeList[rdModeList.size() - 1].isCIIP    = true;
          rdModeList[rdModeList.size() - 1].dirIdx    = ibcCiipBestIntraCand;
#if JVET_AC0112_IBC_GPM || JVET_AE0169_BIPREDICTIVE_IBC
#if JVET_AC0112_IBC_GPM
          rdModeList[rdModeList.size() - 1].isIbcGpm = false;
#endif
          rdModeList[rdModeList.size() - 1].mergeIdx0 = MAX_INT;
          rdModeList[rdModeList.size() - 1].mergeIdx1 = MAX_INT;
#endif
        }
      }
#endif

#if JVET_AC0112_IBC_GPM
      if (testIbcGpm && ibcGpmBestSatdCost != MAX_DOUBLE && ibcGpmBestSatdCost < candCostList[candCostList.size() - 1])
      {
        uint8_t candidateIdx = bestCandidateIdx;
        int splitDir = geoSplitDirList[candidateIdx / IBC_GPM_NUM_BLENDING];
        int mergeCand0 = geoMergeCand0[candidateIdx / IBC_GPM_NUM_BLENDING];
        int mergeCand1 = geoMergeCand1[candidateIdx / IBC_GPM_NUM_BLENDING];
        int bldIdx = candidateIdx % IBC_GPM_NUM_BLENDING;
        rdModeList.resize(rdModeList.size() + 1);
        rdModeList.at(rdModeList.size() - 1) = ModeIbcInfo(0
#if JVET_AC0112_IBC_CIIP
                                                         , false, 0
#endif
                                                         , true, splitDir, bldIdx, candidateIdx, mergeCand0, mergeCand1);
      }
#endif
    }
    else
    {
      tempCS->dist         = 0;
      tempCS->fracBits     = 0;
      tempCS->cost         = MAX_DOUBLE;
      tempCS->costDbOffset = 0;
      tempCS->initStructData(encTestMode.qp);
      return;
    }

    tempCS->initStructData(encTestMode.qp);
  }

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  bool satdCandPredFilled[IBC_ENC_MAX_PRED_BUFFER_SZ] = { false, };
  PelUnitBufVector<IBC_ENC_MAX_PRED_BUFFER_SZ> satdCandPredUnitBuf(m_pelUnitBufPool);
  for (int i = 0; i < IBC_ENC_MAX_PRED_BUFFER_SZ; i++)
  {
    satdCandPredUnitBuf.push_back(m_pelUnitBufPool.getPelUnitBuf(localUnitArea));
    satdCandPredFilled[i] = false;
  }
#if INTRA_OBMC
  int  licScale[IBC_ENC_MAX_PRED_BUFFER_SZ][3], licOffset[IBC_ENC_MAX_PRED_BUFFER_SZ][3];
#endif
#endif

  const int iteration = 2;
  m_bestModeUpdated = tempCS->useDbCost = bestCS->useDbCost = false;
#if JVET_AA0061_IBC_MBVD
  int numMrgRDOCand = std::min(NUM_IBC_MRG_RDO_CAND, (int)rdModeList.size());
#endif
  // 2. Pass: check candidates using full RD test
  for (int numResidualPass = 0; numResidualPass < iteration; numResidualPass++)
  {
#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_GPM || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
#if JVET_AA0061_IBC_MBVD
    for (unsigned int mrgHADIdx = 0; mrgHADIdx < numMrgRDOCand; mrgHADIdx++)
#else
    for (unsigned int mrgHADIdx = 0; mrgHADIdx < rdModeList.size(); mrgHADIdx++)
#endif
#else
    for (const int mergeCand: rdModeList)
#endif
    {
#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_GPM
      int mergeCand = rdModeList[mrgHADIdx].mergeCand;
#elif JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
      int mergeCand = rdModeList[mrgHADIdx];
#endif
#if JVET_AC0112_IBC_CIIP
      if (numResidualPass == 1 && rdModeList[mrgHADIdx].isCIIP)
      {
        continue;
      }
#endif

#if JVET_AC0112_IBC_GPM
      if (rdModeList[mrgHADIdx].isIbcGpm)
      {
        mergeCand = rdModeList[mrgHADIdx].mergeIdx0 < IBC_GPM_MAX_NUM_UNI_CANDS ? rdModeList[mrgHADIdx].mergeIdx0 : rdModeList[mrgHADIdx].mergeIdx1;
      }
#endif

      if (!(numResidualPass == 1 && candHasNoResidual[mergeCand]))
      {
        if (!(bestIsSkip && numResidualPass == 0))
        {
          {
            // first get merge candidates
            CodingUnit &cu = tempCS->addCU(CS::getArea(*tempCS, tempCS->area, (const ChannelType)partitioner.chType), (const ChannelType)partitioner.chType);

            partitioner.setCUData(cu);
            cu.slice = tempCS->slice;
            cu.tileIdx = tempCS->pps->getTileIdx( tempCS->area.lumaPos() );
            cu.skip = false;
            cu.predMode = MODE_IBC;
            cu.chromaQpAdj = m_cuChromaQpOffsetIdxPlus1;
            cu.qp = encTestMode.qp;
            cu.sbtInfo = 0;
            cu.mmvdSkip    = false;
            cu.geoFlag     = false;
#if INTER_LIC
            cu.licFlag = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
            cu.licInheritPara = false;
#endif
#endif
#if JVET_AC0112_IBC_LIC
            cu.ibcLicFlag = false;
#endif
#if JVET_AA0070_RRIBC
            cu.rribcFlipType = 0;
#endif

#if ENABLE_OBMC
            cu.obmcFlag    = false;
#endif
            PredictionUnit& pu               = tempCS->addPU(cu, partitioner.chType);
            pu.intraDir[ChannelType::LUMA]   = DC_IDX;                               // set intra pred for ibc block
            pu.intraDir[ChannelType::CHROMA] = PLANAR_IDX;                           // set intra pred for ibc block
            pu.mmvdMergeFlag = false;
            pu.regularMergeFlag              = false;
#if JVET_AG0098_AMVP_WITH_SBTMVP
            pu.amvpSbTmvpFlag = false;
#endif
#if JVET_AC0112_IBC_CIIP
            pu.ibcCiipFlag = rdModeList[mrgHADIdx].isCIIP;
            pu.ibcCiipIntraIdx = rdModeList[mrgHADIdx].dirIdx;
#endif
#if JVET_AC0112_IBC_GPM
            pu.ibcGpmFlag = rdModeList[mrgHADIdx].isIbcGpm;
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
            int mergeCand1 = pu.ibcGpmFlag ? MAX_INT : rdModeList[mrgHADIdx].mergeIdx1;
#endif
#if JVET_AA0061_IBC_MBVD
            int numPreviousBv = mergeCtx.numValidMergeCand;
            if (mergeCand >= numPreviousBv)
            {
              mergeCand -= numPreviousBv;
#if JVET_AE0169_BIPREDICTIVE_IBC
              int ibcMbvdIdx1 = mergeCand1 == MAX_INT ? -1 : mergeCand1;
              int ibcMbvdIdx1LUT = (mergeCand1 == MAX_INT || ibcMbvdIdx1 < IBC_MRG_MAX_NUM_CANDS) ? -1 : ibcMbvdLUT[ibcMbvdIdx1 - IBC_MRG_MAX_NUM_CANDS];
#endif
              bool mbvdCandMisAlign = mergeCtxTmp.setIbcMbvdMergeCandiInfo(pu, mergeCand, ibcMbvdLUT[mergeCand]
#if JVET_AE0169_BIPREDICTIVE_IBC
                                                                         , ibcMbvdIdx1, ibcMbvdIdx1LUT
#endif
              );
              CHECK(mbvdCandMisAlign, "MBVD candidate is invalid");
              PU::spanMotionInfo(pu, mergeCtxTmp
              );
            }
            else
            {
#endif
#if JVET_AC0112_IBC_GPM
            if (pu.ibcGpmFlag)
            {
              mergeCtxIbcGeo.setMergeInfo(pu, mergeCand);
              PU::spanMotionInfo(pu, mergeCtxIbcGeo);
            }
#if JVET_AE0169_BIPREDICTIVE_IBC
            else if (mergeCand1 != MAX_INT)
            {
              mergeCtxIbcGeo.setMergeInfo(pu, mergeCand);
              mergeCtxIbcGeo.setIbcL1Info(pu, mergeCand1);
              PU::spanMotionInfo(pu, mergeCtxIbcGeo);
            }
#endif
            else
            {
#endif
            mergeCtx.setMergeInfo(pu, mergeCand);
            PU::spanMotionInfo(pu, mergeCtx
            );

#if JVET_AC0112_IBC_GPM
            }
#endif
#if JVET_AA0061_IBC_MBVD
            }
#endif
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
            const bool chroma = !CS::isDualITree(*pu.cs);
#else
            const bool chroma = !pu.cu->isSepTree();
#endif
#if GDR_ENABLED
            // redo validation again for Skip
            {
              CodingStructure &cs = *pu.cs;

              if (isEncodeGdrClean)
              {
                for (const auto l: { REF_PIC_LIST_0, REF_PIC_LIST_1 })
                {
                  if (mergeCtx.mvFieldNeighbours[mergeCand][l].refIdx >= 0)
                  {
                    Mv  mv     = mergeCtx.mvFieldNeighbours[mergeCand][l].mv;
                    int refIdx = mergeCtx.mvFieldNeighbours[mergeCand][l].refIdx;

                    mergeCtx.mvValid[mergeCand][l] = cs.isClean(pu.Y().bottomRight(), mv, l, refIdx);
                  }
                }
              }
            }
#endif
            //  MC
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
            bool hasBufferedCanPred = mrgHADIdx < IBC_ENC_MAX_PRED_BUFFER_SZ && satdCandPredFilled[mrgHADIdx];
#endif
#if JVET_AC0112_IBC_GPM
            if (pu.ibcGpmFlag)
            {
              pu.ibcGpmMergeIdx0 = rdModeList[mrgHADIdx].mergeIdx0;
              pu.ibcGpmMergeIdx1 = rdModeList[mrgHADIdx].mergeIdx1;
              pu.ibcGpmSplitDir = rdModeList[mrgHADIdx].splitDir;
              pu.ibcGpmBldIdx = rdModeList[mrgHADIdx].bldIdx;
              int intraBufIdx = rdModeList[mrgHADIdx].mergeIdx0 >= IBC_GPM_MAX_NUM_UNI_CANDS
                              ? ibcGpmIntraCandList[pu.ibcGpmSplitDir][0][pu.ibcGpmMergeIdx0 - IBC_GPM_MAX_NUM_UNI_CANDS]
                              : ibcGpmIntraCandList[pu.ibcGpmSplitDir][1][pu.ibcGpmMergeIdx1 - IBC_GPM_MAX_NUM_UNI_CANDS];
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
              pu.intraDir[ChannelType::CHROMA] = PLANAR_IDX;
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
              if (!hasBufferedCanPred)
              {
#endif
              m_pcInterSearch->motionCompensatePu(pu, REF_PIC_LIST_0, true, chroma);
#if !JVET_AK0076_EXTENDED_OBMC_IBC
              PelUnitBuf predBuf = cu.cs->getPredBuf(pu);
#if JVET_AJ0107_GPM_SHAPE_ADAPT
              m_pcInterSearch->weightedGeoBlk(pu, g_ibcGpmSplitDir[pu.ibcGpmSplitDir], ChannelType::LUMA, *geoCombBuf[0], pu.ibcGpmMergeIdx0 < IBC_GPM_MAX_NUM_UNI_CANDS ? predBuf : intraPredBuf[intraBufIdx], pu.ibcGpmMergeIdx1 < IBC_GPM_MAX_NUM_UNI_CANDS ? predBuf : intraPredBuf[intraBufIdx], true);
#else
              m_pcInterSearch->weightedGeoBlk(pu, pu.ibcGpmSplitDir, ChannelType::LUMA, *geoCombBuf[0], pu.ibcGpmMergeIdx0 < IBC_GPM_MAX_NUM_UNI_CANDS ? predBuf : intraPredBuf[intraBufIdx], pu.ibcGpmMergeIdx1 < IBC_GPM_MAX_NUM_UNI_CANDS ? predBuf : intraPredBuf[intraBufIdx], true);
#endif
#endif

              if (chroma)
              {
#if JVET_AK0076_EXTENDED_OBMC_IBC
                pu.intraDir[ChannelType::CHROMA] = intraDir;
                if (!intraPredBufSet[intraDir])
                {
                  intraPredBuf[intraDir] = m_acMergeBuffer[intraDir + IBC_GPM_MAX_NUM_UNI_CANDS].getBuf(localUnitArea);
                  intraPredBufSet[intraDir] = true;
                }

                m_pcIntraSearch->initIntraPatternChType(*pu.cu, pu.Cb());
                m_pcIntraSearch->predIntraAng(COMPONENT_Cb, intraPredBuf[intraDir].Cb(), pu);
                m_pcIntraSearch->initIntraPatternChType(*pu.cu, pu.Cr());
                m_pcIntraSearch->predIntraAng(COMPONENT_Cr, intraPredBuf[intraDir].Cr(), pu);
#else
                if (pu.ibcGpmMergeIdx0 >= IBC_GPM_MAX_NUM_UNI_CANDS)
                {
                  pu.intraDir[ChannelType::CHROMA] = ibcGpmIntraCandList[pu.ibcGpmSplitDir][0][pu.ibcGpmMergeIdx0 - IBC_GPM_MAX_NUM_UNI_CANDS];
                }
                else
                {
                  pu.intraDir[ChannelType::CHROMA] = ibcGpmIntraCandList[pu.ibcGpmSplitDir][1][pu.ibcGpmMergeIdx1 - IBC_GPM_MAX_NUM_UNI_CANDS];
                }
                m_pcIntraSearch->initIntraPatternChType(*pu.cu, pu.Cb());
                m_pcIntraSearch->predIntraAng(COMPONENT_Cb, intraPredBuf[intraBufIdx].Cb(), pu);
                m_pcIntraSearch->initIntraPatternChType(*pu.cu, pu.Cr());
                m_pcIntraSearch->predIntraAng(COMPONENT_Cr, intraPredBuf[intraBufIdx].Cr(), pu);
                pu.intraDir[ChannelType::CHROMA] = PLANAR_IDX;
                PelUnitBuf predBuf = cu.cs->getPredBuf(pu);
#if JVET_AJ0107_GPM_SHAPE_ADAPT
                m_pcInterSearch->weightedGeoBlk(pu, g_ibcGpmSplitDir[pu.ibcGpmSplitDir], ChannelType::CHROMA, *geoCombBuf[0], pu.ibcGpmMergeIdx0 < IBC_GPM_MAX_NUM_UNI_CANDS ? predBuf : intraPredBuf[intraBufIdx], pu.ibcGpmMergeIdx1 < IBC_GPM_MAX_NUM_UNI_CANDS ? predBuf : intraPredBuf[intraBufIdx], true);
#else
                m_pcInterSearch->weightedGeoBlk(pu, pu.ibcGpmSplitDir, ChannelType::CHROMA, *geoCombBuf[0], pu.ibcGpmMergeIdx0 < IBC_GPM_MAX_NUM_UNI_CANDS ? predBuf : intraPredBuf[intraBufIdx], pu.ibcGpmMergeIdx1 < IBC_GPM_MAX_NUM_UNI_CANDS ? predBuf : intraPredBuf[intraBufIdx], true);
#endif
#endif
              }
#if JVET_AK0076_EXTENDED_OBMC_IBC
              if (rdModeList[mrgHADIdx].mergeIdx0 >= IBC_GPM_MAX_NUM_UNI_CANDS || rdModeList[mrgHADIdx].mergeIdx1 >= IBC_GPM_MAX_NUM_UNI_CANDS)
              {
                if (pu.tmMergeFlag)
                {
                  PU::spanMotionInfo(pu, mergeCtxTmIbcGeo);
                }
                else
                {
                  PU::spanMotionInfo(pu, mergeCtxIbcGeo);
                }
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                if (!encOptMC)
#endif
                {
                  PelUnitBuf interBuf = ibcPredBuf[(rdModeList[mrgHADIdx].mergeIdx0 < IBC_GPM_MAX_NUM_UNI_CANDS) ? rdModeList[mrgHADIdx].mergeIdx0 : rdModeList[mrgHADIdx].mergeIdx1];
                  tempCS->getPredBuf().Y().copyFrom(interBuf.Y());
                }
                cu.obmcFlag = true;
                cu.isobmcMC = true;
#if JVET_AJ0161_OBMC_EXT_WITH_INTRA_PRED
                m_pcInterSearch->subBlockOBMC(pu, nullptr, m_pcIntraSearch, !chroma);
#else
                m_pcInterSearch->subBlockOBMC(pu, nullptr, !chroma);
#endif
                cu.isobmcMC = false;

                PelUnitBuf predSrc0, predSrc1;
                if (pu.ibcGpmMergeIdx0 < IBC_GPM_MAX_NUM_UNI_CANDS)
                {
                  predSrc0 = cu.cs->getPredBuf(pu);
                  predSrc1 = intraPredBuf[intraDir];
                }
                else
                {
                  predSrc0 = intraPredBuf[intraDir];
                  predSrc1 = cu.cs->getPredBuf(pu);
                }
#if JVET_AJ0107_GPM_SHAPE_ADAPT
                m_pcInterSearch->weightedGeoBlk(pu, g_ibcGpmSplitDir[pu.ibcGpmSplitDir], pu.ibcGpmBldIdx, ChannelType::LUMA, *geoCombBuf[0], predSrc0, predSrc1, true);
#else
                m_pcInterSearch->weightedGeoBlk(pu, pu.ibcGpmSplitDir, pu.ibcGpmBldIdx, ChannelType::LUMA, *geoCombBuf[0], predSrc0, predSrc1, true);
#endif
                if (chroma)
                {
#if JVET_AJ0107_GPM_SHAPE_ADAPT
                  m_pcInterSearch->weightedGeoBlk(pu, g_ibcGpmSplitDir[pu.ibcGpmSplitDir], pu.ibcGpmBldIdx, ChannelType::CHROMA, *geoCombBuf[0], predSrc0, predSrc1, true);
#else
                  m_pcInterSearch->weightedGeoBlk(pu, pu.ibcGpmSplitDir, pu.ibcGpmBldIdx, ChannelType::CHROMA, *geoCombBuf[0], predSrc0, predSrc1, true);
#endif
                }
              }
#endif
              tempCS->getPredBuf().copyFrom(*geoCombBuf[0]
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                                          , !chroma, false
#endif
              );
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
              }
#endif
            }
            else
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
            if (!hasBufferedCanPred)
            {
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
            m_pcInterSearch->motionCompensatePu(pu, REF_PIC_LIST_X, true, chroma);
#else
            m_pcInterSearch->motionCompensatePu(pu, REF_PIC_LIST_0, true, chroma);
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
            }
#endif

#if INTRA_OBMC
            if (!hasBufferedCanPred)
            {
#if JVET_AC0112_IBC_LIC
              m_pcInterSearch->writeLicParamToExternal(cu.ibcLicFlag && !InterPrediction::disallowIbcLIC(pu), cu.firstPU->refIdx[0], cu.firstPU->refIdx[1], true, chroma, cu.licScale, cu.licOffset);
#endif
              cu.obmcFlag = true;
              cu.isobmcMC = true;
              m_pcInterSearch->subBlockOBMC(pu, nullptr
#if JVET_AJ0161_OBMC_EXT_WITH_INTRA_PRED
                                          , m_pcIntraSearch
#endif
                                          , true, chroma);
              cu.isobmcMC = false;
            }
#endif

#if JVET_AC0112_IBC_CIIP
            if (pu.ibcCiipFlag)
            {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
              if (!hasBufferedCanPred)
              {
#endif
              if (pu.ibcCiipIntraIdx > 0)
              {
#if JVET_AE0169_BIPREDICTIVE_IBC
                int intraDir = ibcCiipIntraList[1] = ibcCiipBestIntraDir;
#else
                int intraDir = ibcCiipIntraList[1];
#endif
                if (!intraPredBufSet[intraDir])
                {
                  pu.intraDir[ChannelType::LUMA] = intraDir;
                  intraPredBufSet[intraDir] = true;
                  intraPredBuf[intraDir] = m_acMergeBuffer[intraDir + IBC_GPM_MAX_NUM_UNI_CANDS].getBuf(localUnitArea);
                  m_pcIntraSearch->initPredIntraParams(pu, pu.Y(), *pu.cs->sps);
                  m_pcIntraSearch->predIntraAng(COMPONENT_Y, intraPredBuf[intraDir].Y(), pu);
                }
              }
              m_pcIntraSearch->geneWeightedPred(COMPONENT_Y, tempCS->getPredBuf(pu).Y(), pu, tempCS->getPredBuf(pu).Y(), intraPredBuf[ibcCiipIntraList[pu.ibcCiipIntraIdx]].Y().buf, intraPredBuf[ibcCiipIntraList[pu.ibcCiipIntraIdx]].Y().stride);

              if (chroma)
              {
                pu.intraDir[ChannelType::CHROMA] = ibcCiipIntraList[pu.ibcCiipIntraIdx];
                m_pcIntraSearch->initIntraPatternChType(*pu.cu, pu.Cb());
                m_pcIntraSearch->predIntraAng(COMPONENT_Cb, intraPredBuf[pu.intraDir[ChannelType::CHROMA]].Cb(), pu);
                m_pcIntraSearch->initIntraPatternChType(*pu.cu, pu.Cr());
                m_pcIntraSearch->predIntraAng(COMPONENT_Cr, intraPredBuf[pu.intraDir[ChannelType::CHROMA]].Cr(), pu);
                m_pcIntraSearch->geneWeightedPred(COMPONENT_Cb, tempCS->getPredBuf(pu).Cb(), pu, tempCS->getPredBuf(pu).Cb(), intraPredBuf[pu.intraDir[ChannelType::CHROMA]].Cb().buf, intraPredBuf[pu.intraDir[ChannelType::CHROMA]].Cb().stride);
                m_pcIntraSearch->geneWeightedPred(COMPONENT_Cr, tempCS->getPredBuf(pu).Cr(), pu, tempCS->getPredBuf(pu).Cr(), intraPredBuf[pu.intraDir[ChannelType::CHROMA]].Cr().buf, intraPredBuf[pu.intraDir[ChannelType::CHROMA]].Cr().stride);
              }
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
              }
#endif
              pu.intraDir[ChannelType::LUMA] = DC_IDX;
              pu.intraDir[ChannelType::CHROMA] = PLANAR_IDX;
            }
#endif

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
            if (hasBufferedCanPred) // Load buffered pred
            {
#if INTRA_OBMC && JVET_AC0112_IBC_LIC
              m_pcInterSearch->setLicParam(pu.cu->ibcLicFlag, IBC_REF_IDX, NOT_VALID, true, chroma, reinterpret_cast<int(&)[2][3]>(*(licScale + mrgHADIdx)), reinterpret_cast<int(&)[2][3]>(*(licOffset + mrgHADIdx)), pu.cu->licScale, pu.cu->licOffset);
#endif
              tempCS->getPredBuf().copyFrom(*satdCandPredUnitBuf[mrgHADIdx], !chroma, false);
            }
            else if (mrgHADIdx < IBC_ENC_MAX_PRED_BUFFER_SZ) // Save pred into buffer for future use
            {
#if INTRA_OBMC && JVET_AC0112_IBC_LIC
              m_pcInterSearch->setLicParam(pu.cu->ibcLicFlag, IBC_REF_IDX, NOT_VALID, true, chroma, pu.cu->licScale, pu.cu->licOffset, reinterpret_cast<int(&)[2][3]>(*(licScale + mrgHADIdx)), reinterpret_cast<int(&)[2][3]>(*(licOffset + mrgHADIdx)));
#endif
              satdCandPredFilled[mrgHADIdx] = true;
              satdCandPredUnitBuf[mrgHADIdx]->copyFrom(tempCS->getPredBuf(), !chroma, false);
            }
#endif

            m_CABACEstimator->getCtx() = m_CurrCtx->start;

#if GDR_ENABLED
            bool mvSolidAndValid = true;
            if (isEncodeGdrClean)
            {
              for (const auto l: { REF_PIC_LIST_0, REF_PIC_LIST_1 })
              {
                if (mergeCtx.mvFieldNeighbours[mergeCand][l].refIdx >= 0)
                {
                  mvSolidAndValid &= mergeCtx.mvSolid[mergeCand][l];
                  mvSolidAndValid &= mergeCtx.mvValid[mergeCand][l];
                }
              }
            }
            if (mvSolidAndValid)
#endif
            {
              m_pcInterSearch->encodeResAndCalcRdInterCU(*tempCS, partitioner, (numResidualPass != 0), true, chroma);
            }

            if (tempCS->slice->getSPS()->getUseColorTrans())
            {
              bestCS->tmpColorSpaceCost = tempCS->tmpColorSpaceCost;
              bestCS->firstColorSpaceSelected = tempCS->firstColorSpaceSelected;
            }
            xEncodeDontSplit(*tempCS, partitioner);

            xCheckDQP(*tempCS, partitioner);
            xCheckChromaQPOffset( *tempCS, partitioner );

#if JVET_AC0112_IBC_CIIP
            if ((tempCS->getCU(partitioner.chType))->skip && (tempCS->getCU(partitioner.chType))->firstPU->ibcCiipFlag)
            {
              tempCS->cost = MAX_DOUBLE;
              tempCS->costDbOffset = 0;
            }
#endif
            DTRACE_MODE_COST(*tempCS, m_pcRdCost->getLambda());
            xCheckBestMode(tempCS, bestCS, partitioner, encTestMode);

            tempCS->initStructData(encTestMode.qp);
          }

          if (m_pcEncCfg->getUseFastDecisionForMerge() && !bestIsSkip)
          {
            const CodingUnit* cu = bestCS->getCU(partitioner.chType);
            bestIsSkip           = cu != nullptr && cu->rootCbf == 0;
          }
        }
      }
    }
  }
  if ( m_bestModeUpdated && bestCS->cost != MAX_DOUBLE )
  {
    xCalDebCost( *bestCS, partitioner );
  }
}

PredictionUnit* EncCu::getPuForInterPrediction(CodingStructure* cs)
{
  PredictionUnit* pu = cs->getPU(ChannelType::LUMA);
  if (pu == nullptr)
  {
    CHECK(cs->getCU(ChannelType::LUMA) != nullptr, "Wrong CU/PU setting in CS");
    CodingUnit &cu = cs->addCU(cs->area, ChannelType::LUMA);
    pu = &cs->addPU(cu, ChannelType::LUMA);
  }
  pu->cu->slice = cs->slice;
  pu->cu->tileIdx = cs->pps->getTileIdx(cs->area.lumaPos());
  pu->cu->skip = false;
  pu->cu->mmvdSkip = false;
  pu->cu->geoFlag = false;
#if AMVP_MERGE_MODE || JVET_AE0169_BIPREDICTIVE_IBC
  pu->amvpMergeModeFlag[REF_PIC_LIST_0] = false;
  pu->amvpMergeModeFlag[REF_PIC_LIST_1] = false;
#endif
  pu->cu->predMode = MODE_INTER;
  pu->cu->chromaQpAdj = m_cuChromaQpOffsetIdxPlus1;
  pu->cu->qp = cs->currQP[ChannelType::LUMA];
#if INTER_LIC
  pu->cu->licFlag = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  pu->cu->licInheritPara = false;
#endif
#endif
#if JVET_AG0098_AMVP_WITH_SBTMVP
  pu->amvpSbTmvpFlag = false;
#endif
#if ADAPT_DMVR
  pu->bmMergeFlag = false;
#endif
#if MULTI_HYP_PRED
  pu->numAddHyps = 0;
  pu->numSignalledHyps = 0;
  pu->addHypData.clear();
#endif
  return pu;
}

void EncCu::generateMergePrediction(const UnitArea& unitArea, MergeItem* mergeItem, PredictionUnit& pu, bool luma, bool chroma, 
  PelUnitBuf& dstBuf, bool finalRd, bool forceNoResidual, PelUnitBuf* predBuf1, PelUnitBuf* predBuf2
#if MULTI_PASS_DMVR
, bool applyBDMVR
#endif
)
{
  CHECK((luma && mergeItem->lumaPredReady) || (chroma && mergeItem->chromaPredReady), "Prediction has been avaiable");
#if JVET_AJ0107_GPM_SHAPE_ADAPT
  int whIdx = pu.cs->sps->getUseGeoShapeAdapt() ? Clip3(0, GEO_NUM_CU_SHAPES - 1, floorLog2(pu.lwidth()) - floorLog2(pu.lheight()) + GEO_SQUARE_IDX) : GEO_SQUARE_IDX;
#endif
  if (!finalRd)
  {
    mergeItem->useInterLayerRef = pu.checkUseInterLayerRef();
  }
#if MULTI_HYP_PRED
  int numHypDataSize = (int)pu.addHypData.size();
  pu.numAddHyps = 0;
#endif
#if MULTI_PASS_DMVR
  Mv* mvBufBDMVR[2] = { nullptr, nullptr };
  Mv* mvBufEncBDOF = nullptr;
#endif
  switch (mergeItem->mergeItemType)
  {
  case MergeItem::MergeItemType::REGULAR:
    // here predBuf1 is predBufNoMvRefine, predBuf2 is predBufNoCiip
#if MULTI_PASS_DMVR
    if (applyBDMVR)
    {

      mvBufBDMVR[0] = &m_mvBufBDMVR[ mergeItem->mergeIdx << 1     ][0];
      mvBufBDMVR[1] = &m_mvBufBDMVR[(mergeItem->mergeIdx << 1) + 1][0];
      mvBufEncBDOF  = &m_mvBufEncBDOF[mergeItem->mergeIdx][0];
      if (pu.cu->cs->sps->getUseCiip())
      {
        pu.ciipFlag = true;
        m_pcInterSearch->motionCompensation(pu, *predBuf1, REF_PIC_LIST_X);
        pu.ciipFlag = false;
      }
      pu.bdmvrRefine = true;
#if MULTI_HYP_PRED
      pu.numAddHyps = numHypDataSize;
#endif
      m_pcInterSearch->setBdmvrSubPuMvBuf(mvBufBDMVR[0], mvBufBDMVR[1]);
      m_pcInterSearch->motionCompensation(pu, dstBuf, REF_PIC_LIST_X);
      if (pu.bdmvrRefine)
      {
        ::memcpy(mvBufEncBDOF, m_pcInterSearch->getBdofSubPuMvOffset(), sizeof(Mv) * BDOF_SUBPU_MAX_NUM);
      }
    }
    else
    {
#endif
#if INTER_LIC
      if (pu.cu->licFlag)
      {
        m_pcInterSearch->m_storeBeforeLIC = true;
      }
#endif
      m_pcInterSearch->motionCompensation(pu, dstBuf, REF_PIC_LIST_X, luma, chroma, predBuf1, false);
#if INTER_LIC
      if (pu.cu->licFlag)
      {
        predBuf1->copyFrom(m_pcInterSearch->m_predictionBeforeLIC);
      }
      m_pcInterSearch->m_storeBeforeLIC = false;
#if JVET_AG0276_NLIC
      if (pu.cu->altLMFlag)
      {
        predBuf1->copyFrom(dstBuf);
      }
#endif
#endif
#if MULTI_PASS_DMVR
    }
#endif
#if MULTI_HYP_PRED
    if (numHypDataSize > 0 && !applyBDMVR)
    {
      pu.numAddHyps = numHypDataSize;
      m_pcInterSearch->motionCompensation(pu, dstBuf, REF_PIC_LIST_X, luma, chroma, nullptr, false);
    }
#endif
#if INTER_LIC
    m_pcInterSearch->writeLicParamToExternal(pu.cu->licFlag, pu.refIdx[0], pu.refIdx[1], luma, chroma, mergeItem->licScale, mergeItem->licOffset);
    m_pcInterSearch->setLicParam(pu.cu->licFlag, pu.refIdx[0], pu.refIdx[1], true, chroma, mergeItem->licScale, mergeItem->licOffset, pu.cu->licScale, pu.cu->licOffset); // note: luma LIC must be copied as OBMC refers to it in motion similarity check for both luma and chroma
#endif
#if ENABLE_OBMC && !MERGE_SATD_SKIP_OBMC
#if MULTI_PASS_DMVR
    if (applyBDMVR)
    {
      PU::spanDmvrDeltaMvL0(pu, mvBufBDMVR[0], mvBufBDMVR[1], mvBufEncBDOF);
    }
#endif
    pu.cu->isobmcMC = true;
    pu.cu->obmcFlag = true;
    m_pcInterSearch->subBlockOBMC(pu, &dstBuf, luma, chroma);
    pu.cu->isobmcMC = false;
#endif
    if (predBuf2 != nullptr)
    {
      if (luma && chroma)
      {
        predBuf2->copyFrom(dstBuf);
      }
      else
      {
        predBuf2->copyFrom(dstBuf, luma, chroma);
      }
    }

    if (mergeItem->interDir == 3)
    {
#if INTER_LIC && MULTI_PASS_DMVR
      if (!applyBDMVR || !pu.cu->licFlag)
      {
#endif
        mergeItem->mvField[0][REF_PIC_LIST_0].mv = pu.mv[REF_PIC_LIST_0];
        mergeItem->mvField[0][REF_PIC_LIST_1].mv = pu.mv[REF_PIC_LIST_1];
#if INTER_LIC && MULTI_PASS_DMVR
      }
#endif
    }
    break;
#if JVET_AG0276_NLIC
  case MergeItem::MergeItemType::REGULARALTLM:
    m_pcInterSearch->m_storeBeforeLIC = false;
    m_pcInterSearch->motionCompensation(pu, dstBuf, REF_PIC_LIST_X, luma, chroma, predBuf1, false);
#if MULTI_HYP_PRED
    if (numHypDataSize > 0)
    {
      pu.numAddHyps = numHypDataSize;
      m_pcInterSearch->motionCompensation(pu, dstBuf, REF_PIC_LIST_X, luma, chroma, nullptr, false);
    }
#endif
#if ENABLE_OBMC
    pu.cu->isobmcMC = true;
    pu.cu->obmcFlag = true;
    m_pcInterSearch->subBlockOBMC(pu, &dstBuf, luma, chroma);
    pu.cu->isobmcMC = false;
#endif
    break;
#endif
#if INTER_LIC
  case MergeItem::MergeItemType::REGULARLICFLIP:
    m_pcInterSearch->m_storeBeforeLIC = false;
    m_pcInterSearch->motionCompensation(pu, dstBuf, REF_PIC_LIST_X, luma, chroma, predBuf1, false);
    m_pcInterSearch->writeLicParamToExternal(pu.cu->licFlag, pu.refIdx[0], pu.refIdx[1], luma, chroma, mergeItem->licScale, mergeItem->licOffset);
    m_pcInterSearch->setLicParam(pu.cu->licFlag, pu.refIdx[0], pu.refIdx[1], true, chroma, mergeItem->licScale, mergeItem->licOffset, pu.cu->licScale, pu.cu->licOffset); // note: luma LIC must be copied as OBMC refers to it in motion similarity check for both luma and chroma
#if ENABLE_OBMC && !MERGE_SATD_SKIP_OBMC
    pu.cu->isobmcMC = true;
    pu.cu->obmcFlag = true;
    m_pcInterSearch->subBlockOBMC(pu, &dstBuf, luma, chroma);
    pu.cu->isobmcMC = false;
#endif
    break;
#endif
  case MergeItem::MergeItemType::CIIP:
    // here predBuf1 is predBufNoMvRefine
    CHECK(predBuf1 == nullptr, "Invalid input buffer to CIIP");
    if (luma)
    {
      dstBuf.Y().copyFrom(predBuf1->Y());
#if ENABLE_OBMC
#if INTER_LIC
      m_pcInterSearch->setLicParam(pu.cu->licFlag && !InterPrediction::disallowInterCiipLIC(*pu.cu, true), pu.refIdx[0], pu.refIdx[1], true, false, mergeItem->licScale, mergeItem->licOffset, pu.cu->licScale, pu.cu->licOffset);
#endif
      pu.cu->isobmcMC = true;
      pu.cu->obmcFlag = true;
      m_pcInterSearch->subBlockOBMC(pu, &dstBuf, true, false);
      pu.cu->isobmcMC = false;
#endif
      if (pu.cs->slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())
      {
        dstBuf.Y().rspSignal(m_pcReshape->getFwdLUT());
      }
#if CIIP_EXTENSION
      m_pcIntraSearch->geneWeightedPred(dstBuf.Y(), pu, m_pcIntraSearch->getPredictorPtr2(COMPONENT_Y, 0, pu.ciipPDPC), ChannelType::LUMA);
#else
      m_pcIntraSearch->geneWeightedPred(dstBuf.Y(), pu, m_pcIntraSearch->getPredictorPtr2(COMPONENT_Y, 0), ChannelType::LUMA);
#endif
    }
    if (chroma)
    {
#if JVET_AG0276_NLIC
      if (!(pu.cu->altLMFlag && pu.ciipFlag && pu.interDir == 3))
      {
#endif
        dstBuf.copyFrom(*predBuf1, false, true);
#if JVET_AG0276_NLIC
      }
#endif
#if ENABLE_OBMC
#if INTER_LIC
      m_pcInterSearch->setLicParam(pu.cu->licFlag && !InterPrediction::disallowInterCiipLIC(*pu.cu, true), pu.refIdx[0], pu.refIdx[1], true, true, mergeItem->licScale, mergeItem->licOffset, pu.cu->licScale, pu.cu->licOffset); // note: luma LIC must be copied as OBMC refers to it in motion similarity check for both luma and chroma
#endif
      pu.cu->isobmcMC = true;
      pu.cu->obmcFlag = true;
      m_pcInterSearch->subBlockOBMC(pu, &dstBuf, false, true);
      pu.cu->isobmcMC = false;
#endif

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      if (pu.chromaSize().width > 2)
#endif
      {
#if CIIP_EXTENSION
        m_pcIntraSearch->geneWeightedPred(dstBuf.Cb(), pu, m_pcIntraSearch->getPredictorPtr2(COMPONENT_Cb, 0, pu.ciipPDPC), ChannelType::CHROMA);
        m_pcIntraSearch->geneWeightedPred(dstBuf.Cr(), pu, m_pcIntraSearch->getPredictorPtr2(COMPONENT_Cr, 0, pu.ciipPDPC), ChannelType::CHROMA);
#else
        m_pcIntraSearch->geneWeightedPred(dstBuf.Cb(), pu, m_pcIntraSearch->getPredictorPtr2(COMPONENT_Cb, 0));
        m_pcIntraSearch->geneWeightedPred(dstBuf.Cr(), pu, m_pcIntraSearch->getPredictorPtr2(COMPONENT_Cr, 0));
#endif
      }
    }
    break;

  case MergeItem::MergeItemType::MMVD:
    pu.mmvdEncOptMode = finalRd ? 0 : (pu.mmvdMergeIdx.pos.step > 2 ? 2 : 1);
    mergeItem->noBdofRefine = pu.mmvdEncOptMode == 2 && pu.cs->sps->getBDOFEnabledFlag();
    m_pcInterSearch->motionCompensation(pu, dstBuf, REF_PIC_LIST_X, luma, chroma, nullptr, false);
#if INTER_LIC
    m_pcInterSearch->writeLicParamToExternal(pu.cu->licFlag, pu.refIdx[0], pu.refIdx[1], luma, chroma, mergeItem->licScale, mergeItem->licOffset);
#endif
    break;

  case MergeItem::MergeItemType::SBTMVP:
    m_pcInterSearch->motionCompensation(pu, dstBuf, REF_PIC_LIST_X, luma, chroma, nullptr, false);
#if JVET_AG0135_AFFINE_CIIP
    if (predBuf1 != nullptr)
    {
      if (luma && chroma)
      {
        predBuf1->copyFrom(dstBuf);
      }
      else
      {
        predBuf1->copyFrom(dstBuf, luma, chroma);
      }
    }
    if (predBuf2 != nullptr)
    {
      if (luma && chroma)
      {
        predBuf2->copyFrom(dstBuf);
      }
      else
      {
        predBuf2->copyFrom(dstBuf, luma, chroma);
      }
    }
#endif
    break;

  case MergeItem::MergeItemType::AFFINE:
#if INTER_LIC && JVET_AG0135_AFFINE_CIIP
    if (pu.cu->licFlag)
    {
      m_pcInterSearch->m_storeBeforeLIC = true;
    }
#endif
    m_pcInterSearch->motionCompensation(pu, dstBuf, REF_PIC_LIST_X, luma, chroma, nullptr, false);
#if INTER_LIC
    m_pcInterSearch->writeLicParamToExternal(pu.cu->licFlag, pu.refIdx[0], pu.refIdx[1], luma, chroma, mergeItem->licScale, mergeItem->licOffset);
#endif
#if JVET_AG0135_AFFINE_CIIP
    if (predBuf1 != nullptr)
    {
      if (luma && chroma)
      {
        predBuf1->copyFrom(dstBuf);
      }
      else
      {
        predBuf1->copyFrom(dstBuf, luma, chroma);
      }
#if INTER_LIC
#if JVET_AG0276_NLIC
      if (pu.cu->licFlag && !pu.cu->altLMFlag)
#else
      if (pu.cu->licFlag)
#endif
      {
        if (luma && chroma)
        {
          predBuf1->copyFrom(m_pcInterSearch->m_predictionBeforeLIC);
        }
        else
        {
          predBuf1->copyFrom(m_pcInterSearch->m_predictionBeforeLIC, luma, chroma);
        }
      }
      m_pcInterSearch->m_storeBeforeLIC = false;
#endif
    }
    if (predBuf2 != nullptr)
    {
      if (luma && chroma)
      {
        predBuf2->copyFrom(dstBuf);
      }
      else
      {
        predBuf2->copyFrom(dstBuf, luma, chroma);
      }
    }
#endif
    break;

#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  case MergeItem::MergeItemType::AFFINEBM:
    CHECK(m_pcInterSearch->m_storeBeforeLIC, "this is not possible");
    m_pcInterSearch->motionCompensation(pu, dstBuf, REF_PIC_LIST_X, luma, chroma, nullptr, false);
#if INTER_LIC
    m_pcInterSearch->writeLicParamToExternal(pu.cu->licFlag, pu.refIdx[0], pu.refIdx[1], luma, chroma, mergeItem->licScale, mergeItem->licOffset);
#endif
    break;
#endif

#if JVET_AG0135_AFFINE_CIIP
  case MergeItem::MergeItemType::SBTMVPCIIP:
  case MergeItem::MergeItemType::AFFINECIIP:
    CHECK(predBuf1 == nullptr, "Invalid input buffer to Affine CIIP");
    if (luma)
    {
      dstBuf.Y().copyFrom(predBuf1->Y());
#if ENABLE_OBMC
#if !(JVET_AL0079_AFFINE_MC_OBMC_CONDITION && MULTI_PASS_DMVR_EXTENSION)
      if (pu.cu->obmcFlag)
#endif
      {
#if INTER_LIC
        m_pcInterSearch->setLicParam(pu.cu->licFlag && !InterPrediction::disallowInterCiipLIC(*pu.cu, true), pu.refIdx[0], pu.refIdx[1], true, false, mergeItem->licScale, mergeItem->licOffset, pu.cu->licScale, pu.cu->licOffset);
#endif
        pu.cu->isobmcMC = true;
        m_pcInterSearch->subBlockOBMC(pu, &dstBuf, true, false);
        pu.cu->isobmcMC = false;
      }
#endif
      if (pu.cs->slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())
      {
        dstBuf.Y().rspSignal(m_pcReshape->getFwdLUT());
      }
#if CIIP_EXTENSION
      m_pcIntraSearch->geneWeightedPred(dstBuf.Y(), pu, m_pcIntraSearch->getPredictorPtr2(COMPONENT_Y, 0, pu.ciipPDPC), ChannelType::LUMA);
#else
      m_pcIntraSearch->geneWeightedPred(dstBuf.Y(), pu, m_pcIntraSearch->getPredictorPtr2(COMPONENT_Y, 0));
#endif
    }
    if (chroma)
    {
      dstBuf.copyFrom(*predBuf1, false, true);
#if ENABLE_OBMC
#if !(JVET_AL0079_AFFINE_MC_OBMC_CONDITION && MULTI_PASS_DMVR_EXTENSION)
      if (pu.cu->obmcFlag)
#endif
      {
#if INTER_LIC
        m_pcInterSearch->setLicParam(pu.cu->licFlag && !InterPrediction::disallowInterCiipLIC(*pu.cu, true), pu.refIdx[0], pu.refIdx[1], false, true, mergeItem->licScale, mergeItem->licOffset, pu.cu->licScale, pu.cu->licOffset); // note: luma LIC must be copied as OBMC refers to it in motion similarity check for both luma and chroma
#endif
        pu.cu->isobmcMC = true;
        m_pcInterSearch->subBlockOBMC(pu, &dstBuf, false, true);
        pu.cu->isobmcMC = false;
      }
#endif
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      if (pu.chromaSize().width > 2)
#endif
      {
#if CIIP_EXTENSION
        m_pcIntraSearch->geneWeightedPred(dstBuf.Cb(), pu, m_pcIntraSearch->getPredictorPtr2(COMPONENT_Cb, 0, pu.ciipPDPC), ChannelType::CHROMA);
        m_pcIntraSearch->geneWeightedPred(dstBuf.Cr(), pu, m_pcIntraSearch->getPredictorPtr2(COMPONENT_Cr, 0, pu.ciipPDPC), ChannelType::CHROMA);
#else
        m_pcIntraSearch->geneWeightedPred(dstBuf.Cb(), pu, m_pcIntraSearch->getPredictorPtr2(COMPONENT_Cb, 0));
        m_pcIntraSearch->geneWeightedPred(dstBuf.Cr(), pu, m_pcIntraSearch->getPredictorPtr2(COMPONENT_Cr, 0));
#endif
      }
    }
    break;
#endif
#if JVET_AG0276_NLIC
  case MergeItem::MergeItemType::AFFINEALTLM:
    m_pcInterSearch->motionCompensation(pu, dstBuf, REF_PIC_LIST_X, luma, chroma, nullptr, false);
    break;
#endif
#if INTER_LIC
  case MergeItem::MergeItemType::AFFINELICFLIP:
    m_pcInterSearch->motionCompensation(pu, dstBuf, REF_PIC_LIST_X, luma, chroma, nullptr, false);
    m_pcInterSearch->writeLicParamToExternal(pu.cu->licFlag, pu.refIdx[0], pu.refIdx[1], luma, chroma, mergeItem->licScale, mergeItem->licOffset);
    break;
#endif

#if AFFINE_MMVD
  case MergeItem::MergeItemType::AFFINEMMVD:
    pu.mmvdEncOptMode = finalRd ? 0 : (pu.mmvdMergeIdx.pos.step > 2 ? 3 : 0);
    mergeItem->useSimpleAffineMC = (pu.mmvdEncOptMode == 3);
#if AFFINE_MMVD_FAST_MC
    m_pcInterSearch->setUseFastAffineMC(mergeItem->useSimpleAffineMC);
#endif
    m_pcInterSearch->motionCompensation(pu, dstBuf, REF_PIC_LIST_X, luma, chroma, nullptr, false);
#if AFFINE_MMVD_FAST_MC
    m_pcInterSearch->setUseFastAffineMC(false);
#endif
#if INTER_LIC
    m_pcInterSearch->writeLicParamToExternal(pu.cu->licFlag, pu.refIdx[0], pu.refIdx[1], luma, chroma, mergeItem->licScale, mergeItem->licOffset);
#endif
    break;
#endif

  case MergeItem::MergeItemType::GPM:
    // here predBuf1 and predBuf2 point to geoBuffer[mergeCand0] and geoBuffer[mergeCand1], respectively
    CHECK(predBuf1 == nullptr || predBuf2 == nullptr, "Invalid input buffer to GPM");
#if GPM_EXTENSION
    if (mergeItem->gpmMrgInfo.isIntra[0] || mergeItem->gpmMrgInfo.isIntra[1])
    {
      if (mergeItem->gpmMrgInfo.isIntra[0])
      {
        dstBuf.copyFrom(*predBuf2, !chroma, !luma);
      }
      else
      {
        dstBuf.copyFrom(*predBuf1, !chroma, !luma);
      }

      if (luma)
      {
#if !ENABLE_OBMC
        dstBuf.Y().roundToOutputBitdepth(dstBuf.Y(), pu.cs->slice->clpRng(COMPONENT_Y));
#endif
        if (pu.cs->slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())
        {
          dstBuf.Y().rspSignal(m_pcReshape->getFwdLUT());
        }
      }
#if !ENABLE_OBMC
      if (chroma)
      {
        dstBuf.Cb().roundToOutputBitdepth(dstBuf.Cb(), pu.cs->slice->clpRng(COMPONENT_Cb));
        dstBuf.Cr().roundToOutputBitdepth(dstBuf.Cr(), pu.cs->slice->clpRng(COMPONENT_Cr));
      }
#endif

      m_pcInterSearch->weightedGeoBlk(pu
#if JVET_AJ0107_GPM_SHAPE_ADAPT
        , g_gpmSplitDir[whIdx][pu.geoSplitDir]
#else
        , pu.geoSplitDir
#endif
        , luma && chroma ? ChannelType::NUM : luma ? ChannelType::LUMA : ChannelType::CHROMA
        , dstBuf, mergeItem->gpmMrgInfo.isIntra[0] ? *predBuf1 : dstBuf, mergeItem->gpmMrgInfo.isIntra[1] ? *predBuf2 : dstBuf
                                    , true
#if GPM_EXTENSION
                                    , mergeItem->gpmMrgInfo.bldIdx
#endif
      );
    }
    else
    {
#endif
    m_pcInterSearch->weightedGeoBlk(pu
#if JVET_AJ0107_GPM_SHAPE_ADAPT
      , g_gpmSplitDir[whIdx][pu.geoSplitDir]
#else
      , pu.geoSplitDir
#endif
      , luma && chroma ? ChannelType::NUM : luma ? ChannelType::LUMA : ChannelType::CHROMA
      , dstBuf, *predBuf1, *predBuf2
#if ENABLE_OBMC
      , true
#else
#if GPM_EXTENSION
      , false
#endif
#endif
#if GPM_EXTENSION
      , mergeItem->gpmMrgInfo.bldIdx
#endif
    );
#if GPM_EXTENSION
    }
#endif
    break;
#if ADAPT_DMVR
  case MergeItem::MergeItemType::BM:
#if MULTI_PASS_DMVR
    if (applyBDMVR)
    {
      {
        mvBufBDMVR[0] = &m_mvBufBDMVR4BM[ mergeItem->mergeIdx << 1     ][0];
        mvBufBDMVR[1] = &m_mvBufBDMVR4BM[(mergeItem->mergeIdx << 1) + 1][0];
        mvBufEncBDOF  = &m_mvBufEncBDOF4BM[mergeItem->mergeIdx][0];
      }
      pu.bdmvrRefine = true;
      m_pcInterSearch->setBdmvrSubPuMvBuf(mvBufBDMVR[0], mvBufBDMVR[1]);
      m_pcInterSearch->motionCompensation(pu, dstBuf, REF_PIC_LIST_X);
      if (pu.bdmvrRefine)
      {
        ::memcpy(mvBufEncBDOF, m_pcInterSearch->getBdofSubPuMvOffset(), sizeof(Mv) * BDOF_SUBPU_MAX_NUM);
      }
    }
    else
    {
#endif
      m_pcInterSearch->motionCompensation(pu, dstBuf, REF_PIC_LIST_X, luma, chroma, nullptr, false);
#if MULTI_PASS_DMVR
    }
#endif
#if ENABLE_OBMC && !MERGE_SATD_SKIP_OBMC
#if MULTI_PASS_DMVR
    if (applyBDMVR)
    {
      PU::spanDmvrDeltaMvL0(pu, mvBufBDMVR[0], mvBufBDMVR[1], mvBufEncBDOF);
    }
#endif
    pu.cu->isobmcMC = true;
    pu.cu->obmcFlag = true;
    m_pcInterSearch->subBlockOBMC(pu, &dstBuf, luma, chroma);
    pu.cu->isobmcMC = false;
#endif
    break;
#endif
  default:
    THROW("Wrong merge item type");
  }
  auto mergeItemPredBuf = mergeItem->getPredBuf(unitArea);
  if (dstBuf.Y().buf == mergeItemPredBuf.Y().buf)
  {
    // dst is the internal buffer
    mergeItem->lumaPredReady |= luma;
    mergeItem->chromaPredReady |= chroma;
  }
  else if (finalRd)
  {
    // at final RD stage, with and without residuals are both checked
    // it makes sense to buffer the prediction
    if (luma && chroma)
    {
      mergeItemPredBuf.copyFrom(dstBuf);
    }
    else
    {
      mergeItemPredBuf.copyFrom(dstBuf, luma, chroma);
    }
    mergeItem->lumaPredReady |= luma;
    mergeItem->chromaPredReady |= chroma;
  }
}

double EncCu::calcLumaCost4MergePrediction(const TempCtx& ctxStart, const PelUnitBuf& predBuf, double lambda, PredictionUnit& pu, DistParam& distParam
#if MULTI_HYP_PRED
  ,Distortion* saveDist
#endif
)
{
  distParam.cur = predBuf.Y();
  auto dist = distParam.distFunc(distParam);
  m_CABACEstimator->getCtx() = SubCtx( Ctx::MergeFlag,             ctxStart );
  m_CABACEstimator->getCtx() = SubCtx( Ctx::MergeIdx,              ctxStart );

  m_CABACEstimator->getCtx() = SubCtx( Ctx::MmvdFlag,              ctxStart );
  m_CABACEstimator->getCtx() = SubCtx( Ctx::MmvdMergeIdx,          ctxStart );
  m_CABACEstimator->getCtx() = SubCtx( Ctx::MmvdStepMvpIdx,        ctxStart );

  m_CABACEstimator->getCtx() = SubCtx( Ctx::SubblockMergeFlag,     ctxStart );
  m_CABACEstimator->getCtx() = SubCtx( Ctx::AffMergeIdx,           ctxStart );

  m_CABACEstimator->getCtx() = SubCtx( Ctx::RegularMergeFlag,      ctxStart );
  m_CABACEstimator->getCtx() = SubCtx( Ctx::CiipFlag,              ctxStart );

#if JVET_AG0135_AFFINE_CIIP
  m_CABACEstimator->getCtx() = SubCtx( Ctx::CiipAffineFlag,        ctxStart );
#endif

#if AFFINE_MMVD
  m_CABACEstimator->getCtx() = SubCtx( Ctx::AfMmvdFlag,            ctxStart );
  m_CABACEstimator->getCtx() = SubCtx( Ctx::AfMmvdIdx,             ctxStart );
  m_CABACEstimator->getCtx() = SubCtx( Ctx::AfMmvdOffsetStep,      ctxStart );
#endif

#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  m_CABACEstimator->getCtx() = SubCtx( Ctx::affBMFlag,             ctxStart );
#endif

#if ADAPT_DMVR
  m_CABACEstimator->getCtx() = SubCtx( Ctx::BMMergeFlag,           ctxStart );
#endif

#if INTER_LIC
  m_CABACEstimator->getCtx() = SubCtx( Ctx::MergeFlagOppositeLic,  ctxStart );
  m_CABACEstimator->getCtx() = SubCtx( Ctx::AffineFlagOppositeLic, ctxStart );
#endif

#if JVET_AG0276_NLIC
  m_CABACEstimator->getCtx() = SubCtx( Ctx::AltLMFlag,             ctxStart );
#endif

#if MULTI_HYP_PRED
  m_CABACEstimator->getCtx() = SubCtx( Ctx::MultiHypothesisFlag,   ctxStart );
  m_CABACEstimator->getCtx() = SubCtx( Ctx::MHWeight,              ctxStart );
  m_CABACEstimator->getCtx() = SubCtx( Ctx::MHRefPic,              ctxStart );
  m_CABACEstimator->getCtx() = SubCtx( Ctx::MVPIdx,                ctxStart );
  m_CABACEstimator->getCtx() = SubCtx( Ctx::Mvd,                   ctxStart );
#endif
  auto fracBits = m_pcInterSearch->xCalcPuMeBits(pu);
  double cost = (double)dist + (double)fracBits * lambda;
#if MULTI_HYP_PRED
  if (saveDist)
  {
    *saveDist = dist;
  }
#endif
  return cost;
}

unsigned int EncCu::updateRdCheckingNum(double threshold, unsigned int numMergeSatdCand)
{
  numMergeSatdCand = std::min(numMergeSatdCand, (unsigned int) m_mergeItemList.size());
  int numMergeSatdCandOrig = numMergeSatdCand;

  for (uint32_t i = 0; i < numMergeSatdCand; i++)
  {
    const auto mergeItem = m_mergeItemList.getMergeItemInList(i);
    if (mergeItem == nullptr || mergeItem->cost > threshold)
    {
      numMergeSatdCand = i;
      break;
    }
  }

  if (m_pcEncCfg->getEncILOpt())
  {
    for (uint32_t i = numMergeSatdCand; i < numMergeSatdCandOrig; i++)
    {
      const auto mergeItem = m_mergeItemList.getMergeItemInList(i);
      if (mergeItem->useInterLayerRef)
      {
        m_mergeItemList.swapItems(i, numMergeSatdCand);
        ++numMergeSatdCand;
      }
    }
  }

  return numMergeSatdCand;
}

void EncCu::checkEarlySkip(const CodingStructure* bestCS, const Partitioner &partitioner)
{
  const CodingUnit     &bestCU = *bestCS->getCU(partitioner.chType);
  const PredictionUnit &bestPU = *bestCS->getPU(partitioner.chType);

  if (bestCU.rootCbf == 0)
  {
    if (bestPU.mergeFlag)
    {
      m_modeCtrl->setEarlySkipDetected();
    }
    else if (m_pcEncCfg->getMotionEstimationSearchMethod() != MESearchMethod::SELECTIVE)
    {
      int mvdAbsSum = 0;

      for (auto l : { REF_PIC_LIST_0, REF_PIC_LIST_1 })
      {
        if (bestCS->slice->getNumRefIdx(l) > 0)
        {
          mvdAbsSum += bestPU.mvd[l].getAbsHor() + bestPU.mvd[l].getAbsVer();
        }
      }

      if (mvdAbsSum == 0)
      {
        m_modeCtrl->setEarlySkipDetected();
      }
    }
  }
}

template <size_t N>
void EncCu::addRegularCandsToPruningList(const MergeCtx& mergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPassIntra,
  const TempCtx& ctxStart, int numDmvrMvd, Mv dmvrL0Mvd[MRG_MAX_NUM_CANDS][MAX_NUM_SUBCU_DMVR], bool dmvrImpreciseMv[MRG_MAX_NUM_CANDS],
  PelUnitBufVector<N>& mrgPredBufNoCiip, PelUnitBufVector<N>& mrgPredBufNoMvRefine, DistParam& distParam, PredictionUnit* pu
#if MULTI_PASS_DMVR
, bool* applyBDMVR
#endif
)
{
  // only set this to true when cfg, size, tid, framerate all fulfilled
  const bool enableVisualCheck = (m_pcEncCfg->getFrameRate().getFloatVal() <= DMVR_ENC_SELECT_FRAME_RATE_THR
                                  || !m_pcEncCfg->getDMVREncMvSelectDisableHighestTemporalLayer()
                                  || pu->cu->slice->getTLayer() != pu->cu->slice->getSPS()->getMaxTLayers() - 1)
                                 && m_pcEncCfg->getDMVREncMvSelection()
                                 && pu->lumaSize().width >= DMVR_ENC_SELECT_SIZE_THR
                                 && pu->lumaSize().height >= DMVR_ENC_SELECT_SIZE_THR;
  m_pcInterSearch->xDmvrSetEncoderCheckFlag(enableVisualCheck);
#if SKIP_ZERO_PAD_CAND
  for (uint32_t uiMergeCand = 0; uiMergeCand < mergeCtx.numCandToTestEnc; uiMergeCand++)
#else
  for (uint32_t uiMergeCand = 0; uiMergeCand < mergeCtx.numValidMergeCand; uiMergeCand++)
#endif
  {
    pu->dmvrImpreciseMv = false;
#if MULTI_PASS_DMVR
    pu->bdmvrRefine     = false; // init as false
#endif
    MergeItem* regularMerge = m_mergeItemList.allocateNewMergeItem();
    regularMerge->importMergeInfo(mergeCtx, uiMergeCand, MergeItem::MergeItemType::REGULAR, *pu);
    // update Pu info
    regularMerge->exportMergeInfo(*pu, false
#if MULTI_HYP_PRED
                                , &mergeCtx
#endif
    );
#if MULTI_HYP_PRED && JVET_AG0276_NLIC && INTER_LIC
    if (applyBDMVR != nullptr && applyBDMVR[uiMergeCand] && pu->cu->licFlag)
    {
      pu->orgMv4AltLM[0] = pu->mv[0];
      pu->orgMv4AltLM[1] = pu->mv[1];
    }
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    if (pu->cu->licInheritPara)
    {
      m_pcInterSearch->setLicParam(pu->cu->licFlag, pu->refIdx[0], pu->refIdx[1], true, true, mergeCtx.licScale[uiMergeCand], mergeCtx.licOffset[uiMergeCand], pu->cu->licScale, pu->cu->licOffset);
    }
#endif
    auto dstBuf = regularMerge->getPredBuf(localUnitArea);
    // For regular merge cands, both luma and chroma are predicted at the pruning stage.
    // CIIP may be reset back to regular merge in the pass of no residuals. In this case,
    // mrgPredBufNoCiip will be used directly without performing prediction
#if INTER_LIC
    m_pcInterSearch->m_predictionBeforeLIC = m_predBeforeLicBuffer.getBuf(localUnitArea);
#endif
    generateMergePrediction(localUnitArea, regularMerge, *pu, true, true, dstBuf, false, false,
      mrgPredBufNoMvRefine[uiMergeCand], mrgPredBufNoCiip[uiMergeCand]
#if MULTI_PASS_DMVR
    , applyBDMVR != nullptr ? applyBDMVR[uiMergeCand] : false
#endif
    );
#if INTER_LIC
//    m_pelUnitBufPool.giveBack(m_pcInterSearch->m_predictionBeforeLIC);
#endif

#if MULTI_HYP_PRED
    Distortion dist;
#endif
    regularMerge->cost = calcLumaCost4MergePrediction(ctxStart, dstBuf, sqrtLambdaForFirstPassIntra, *pu, distParam
#if MULTI_HYP_PRED
                                                   , &dist
#endif
    );
#if MULTI_PASS_DMVR
    if (applyBDMVR != nullptr && applyBDMVR[uiMergeCand])
#else
    if (PU::checkDMVRCondition(*pu))
#endif
    {
#if !MULTI_PASS_DMVR
      std::copy_n(pu->mvdL0SubPu, numDmvrMvd, dmvrL0Mvd[regularMerge->mergeIdx]);
#endif
      dmvrImpreciseMv[regularMerge->mergeIdx] = enableVisualCheck ? pu->dmvrImpreciseMv : false;
      if (enableVisualCheck && pu->dmvrImpreciseMv)
      {
        regularMerge->cost = MAX_DOUBLE;
      }
    }
#if MULTI_HYP_PRED
    const bool testMHP = pu->cs->sps->getUseInterMultiHyp() && (pu->Y().area() > MULTI_HYP_PRED_RESTRICT_BLOCK_SIZE
        && std::min(pu->lwidth(), pu->lheight()) >= MULTI_HYP_PRED_RESTRICT_MIN_WH);
    if (testMHP && pu->addHypData.size() < pu->cs->sps->getMaxNumAddHyps())
    {
      uint32_t uiBitsCand = uiMergeCand + 1 + 1 + 1; // one bit for merge flag,  one bit for subblock_merge_flag, and one bit for regualr_merge_flag
      MEResult mergeResult;
      mergeResult.cu = *pu->cu;
      mergeResult.pu = *pu;
      mergeResult.bits = uiBitsCand;
      mergeResult.cost = dist + m_pcRdCost->getCost(uiBitsCand);
      m_baseResultsForMH.push_back(mergeResult);
    }
#endif
    m_mergeItemList.insertMergeItemToList(regularMerge, m_pcEncCfg->getEncILOpt());

  }
  m_pcInterSearch->xDmvrSetEncoderCheckFlag(false);
#if MULTI_PASS_DMVR
  pu->bdmvrRefine = false;
#if MULTI_HYP_PRED && JVET_AG0276_NLIC && INTER_LIC
  pu->orgMv4AltLM[0] = Mv();
  pu->orgMv4AltLM[1] = Mv();
#endif
#endif
}
#if JVET_AG0276_NLIC
void EncCu::addRegularAltLicCandsToPruningList(const AltLMMergeCtx& mergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPassIntra,
  const TempCtx& ctxStart, DistParam& distParam, PredictionUnit* pu
#if INTER_LIC
  , bool isBRCand
#endif
)
{
  for (uint32_t uiMergeCand = 0; uiMergeCand < mergeCtx.numValidMergeCand; uiMergeCand++)
  {
    pu->dmvrImpreciseMv = false;
#if MULTI_PASS_DMVR
    pu->bdmvrRefine = false; // init as false
#endif
    MergeItem* regularMerge = m_mergeItemList.allocateNewMergeItem();
    regularMerge->isBRCand = isBRCand;
    regularMerge->importMergeInfo(mergeCtx, uiMergeCand, MergeItem::MergeItemType::REGULARALTLM);
    // update Pu info
    regularMerge->exportMergeInfo(*pu, false);
    auto dstBuf = regularMerge->getPredBuf(localUnitArea);
    generateMergePrediction(localUnitArea, regularMerge, *pu, true, false, dstBuf, false, false,
      nullptr, nullptr);
    regularMerge->cost = calcLumaCost4MergePrediction(ctxStart, dstBuf, sqrtLambdaForFirstPassIntra, *pu, distParam);
    m_mergeItemList.insertMergeItemToList(regularMerge, m_pcEncCfg->getEncILOpt());
  }
}
#endif
#if INTER_LIC
void EncCu::addRegularLicFlipCandsToPruningList(const MergeCtx& mergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPassIntra,
  const TempCtx& ctxStart, DistParam& distParam, PredictionUnit* pu)
{
#if SKIP_ZERO_PAD_CAND
  for (uint32_t uiMergeCand = 0; uiMergeCand < mergeCtx.numCandToTestEnc; uiMergeCand++)
#else
  for (uint32_t uiMergeCand = 0; uiMergeCand < mergeCtx.numValidMergeCand; uiMergeCand++)
#endif
  {
    pu->dmvrImpreciseMv = false;
#if MULTI_PASS_DMVR
    pu->bdmvrRefine = false; // init as false
#endif
    MergeItem* regularMerge = m_mergeItemList.allocateNewMergeItem();
    regularMerge->importMergeInfo(mergeCtx, uiMergeCand, MergeItem::MergeItemType::REGULARLICFLIP, *pu);
    // update Pu info
    regularMerge->exportMergeInfo(*pu, false
#if MULTI_HYP_PRED
      , &mergeCtx
#endif
    );
    auto dstBuf = regularMerge->getPredBuf(localUnitArea);
    generateMergePrediction(localUnitArea, regularMerge, *pu, true, false, dstBuf, false, false,
      nullptr, nullptr);
    regularMerge->cost = calcLumaCost4MergePrediction(ctxStart, dstBuf, sqrtLambdaForFirstPassIntra, *pu, distParam);
    m_mergeItemList.insertMergeItemToList(regularMerge, m_pcEncCfg->getEncILOpt());
  }
}
#endif

#if ADAPT_DMVR
template <size_t N>
#if MULTI_PASS_DMVR
void EncCu::addBMMergeCandsToPruningList(const MergeCtx& mergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPassIntra,
  const TempCtx& ctxStart, PelUnitBufVector<N>& bmmrgPredBuf, DistParam& distParam, PredictionUnit* pu, bool* applyBDMVR)
#else
void EncCu::addRegularCandsToPruningList(const MergeCtx& mergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPassIntra,
  const TempCtx& ctxStart, int numDmvrMvd, Mv dmvrL0Mvd[MRG_MAX_NUM_CANDS][MAX_NUM_SUBCU_DMVR], bool dmvrImpreciseMv[MRG_MAX_NUM_CANDS],
  PelUnitBufVector<N>& mrgPredBufNoCiip, PelUnitBufVector<N>& mrgPredBufNoMvRefine, DistParam& distParam, PredictionUnit* pu)
#endif
{
  bool subPuRefine[2] = { false, false };
  Mv   finalMvDir[2];

  for (uint32_t candIdx = 0; candIdx < mergeCtx.numValidMergeCand; candIdx++)
  {
    pu->dmvrImpreciseMv = false;
#if MULTI_PASS_DMVR
    pu->bdmvrRefine = false; // init as false
#endif
    pu->mv[REF_PIC_LIST_0] = mergeCtx.mvFieldNeighbours[candIdx][0].mv;
    pu->mv[REF_PIC_LIST_1] = mergeCtx.mvFieldNeighbours[candIdx][1].mv;
    pu->refIdx[REF_PIC_LIST_0] = mergeCtx.mvFieldNeighbours[candIdx][0].refIdx;
    pu->refIdx[REF_PIC_LIST_1] = mergeCtx.mvFieldNeighbours[candIdx][1].refIdx;

#if INTER_LIC
    pu->cu->licFlag = mergeCtx.licFlags[candIdx];
#endif
#if MULTI_PASS_DMVR_EXTENSION
    pu->cu->bcwIdx = mergeCtx.bcwIdx[candIdx];
#endif
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
    bool test2nd = m_pcInterSearch->processBDMVRPU2Dir(*pu, subPuRefine, finalMvDir, candIdx);
#else
    bool test2nd = m_pcInterSearch->processBDMVRPU2Dir(*pu, subPuRefine, finalMvDir);
#endif

    // For regular merge cands, both luma and chroma are predicted at the pruning stage.
    // CIIP may be reset back to regular merge in the pass of no residuals. In this case,
    // mrgPredBufNoCiip will be used directly without performing prediction
    for (int tmpbmDir = 1; tmpbmDir <= (test2nd ? 2 : 1); tmpbmDir++)
    {

#if ADAPT_DMVR_FAST_TERMINATE
      if (tmpbmDir == 1)
      {
        if (finalMvDir[0] == pu->mv[0])
        {
          continue;
      }
    }
      else
      {
        if (finalMvDir[1] == pu->mv[1])
        {
          continue;
        }
      }
      bool Isskip = false;
      if (tmpbmDir == 1)
      {
        for (int i = 0; i < m_regularDMVRCnt; i++)
        {
          if (m_regularDMVRmv[0][i].mv == finalMvDir[0] && m_regularDMVRmv[0][i].refIdx == pu->refIdx[0])
          {
            Isskip = true;
          }
        }
      }
      else
      {
        for (int i = 0; i < m_regularDMVRCnt; i++)
        {
          if (m_regularDMVRmv[1][i].mv == finalMvDir[1] && m_regularDMVRmv[1][i].refIdx == pu->refIdx[1])
          {
            Isskip = true;
          }
        }
      }
      if (Isskip)
      {
        continue;
      }
#endif
      MergeItem* bmMerge = m_mergeItemList.allocateNewMergeItem();
#if CIIP_EXTENSION
      bmMerge->importMergeInfo(mergeCtx, candIdx, MergeItem::MergeItemType::BM, *pu, false, tmpbmDir);
#else
      bmMerge->importMergeInfo(mergeCtx, candIdx, MergeItem::MergeItemType::BM, *pu, tmpbmDir);
#endif
      // update Pu info
      bmMerge->exportMergeInfo(*pu, false);
      auto dstBuf = bmMerge->getPredBuf(localUnitArea);

      pu->bmDir = tmpbmDir;
      uint8_t curDir = pu->bmDir - 1;
      uint8_t refDir = 1 - curDir;
      uint32_t uiMergeCand = candIdx;
      if (pu->bmDir == 2)
      {
        uiMergeCand = candIdx + BM_MRG_MAX_NUM_CANDS;
        bmMerge->mergeIdx += BM_MRG_MAX_NUM_CANDS;
      }
      pu->mergeIdx = uiMergeCand;
      applyBDMVR[uiMergeCand] = true;
      pu->bdmvrRefine = true;
      pu->mv[curDir] = finalMvDir[curDir];
      pu->mv[refDir] = mergeCtx.mvFieldNeighbours[candIdx][refDir].mv;

      m_pcInterSearch->setBdmvrSubPuMvBuf(m_mvBufBDMVR4BM[uiMergeCand << 1], m_mvBufBDMVR4BM[(uiMergeCand << 1) + 1]);

#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
      m_pcInterSearch->processBDMVRSubPU(*pu, subPuRefine[curDir], uiMergeCand);
#else
      m_pcInterSearch->processBDMVRSubPU(*pu, subPuRefine[curDir]);
#endif

#if MULTI_PASS_DMVR
      generateMergePrediction(localUnitArea, bmMerge, *pu, true, true, dstBuf, false, false,
        bmmrgPredBuf[uiMergeCand], nullptr, applyBDMVR[uiMergeCand]);

      bmMerge->cost = calcLumaCost4MergePrediction(ctxStart, dstBuf, sqrtLambdaForFirstPassIntra, *pu, distParam);
      if (applyBDMVR[uiMergeCand])
      {
#else
      generateMergePrediction(localUnitArea, bmMerge, *pu, true, true, dstBuf, false, false,
        mrgPredBufNoMvRefine[uiMergeCand], mrgPredBufNoCiip[uiMergeCand]);

      bmMerge->cost = calcLumaCost4MergePrediction(ctxStart, dstBuf, sqrtLambdaForFirstPassIntra, *pu, distParam);
      if (PU::checkDMVRCondition(*pu))
      {
        std::copy_n(pu->mvdL0SubPu, numDmvrMvd, dmvrL0Mvd[regularMerge->mergeIdx]);
#endif
      }
      m_mergeItemList.insertMergeItemToList(bmMerge, m_pcEncCfg->getEncILOpt());
    }
  }
#if MULTI_PASS_DMVR
  pu->bdmvrRefine = false;
#if MULTI_PASS_DMVR_EXTENSION
  pu->cu->bcwIdx = BCW_DEFAULT;
#endif
#endif
}
#endif

template <size_t N>
void EncCu::addCiipCandsToPruningList(const MergeCtx& mergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPassIntra,
  const TempCtx& ctxStart, PelUnitBufVector<N>& mrgPredBufNoCiip, PelUnitBufVector<N>& mrgPredBufNoMvRefine, DistParam& distParam, PredictionUnit* pu)
{
  // save the to-be-tested merge candidates
#if INTER_LIC
  int licParamScale[MRG_MAX_NUM_CANDS][NUM_REF_PIC_LIST_01][MAX_NUM_COMPONENT];
  int licParamOffset[MRG_MAX_NUM_CANDS][NUM_REF_PIC_LIST_01][MAX_NUM_COMPONENT];
#endif
  static_vector<int, NUM_MRG_SATD_CAND> ciipMergeIdxList;
  for (int index = 0; index < std::min(NUM_MRG_SATD_CAND, (int)m_mergeItemList.size()); index++)
  {
    const MergeItem* regularMerge = m_mergeItemList.getMergeItemInList(index);
    ciipMergeIdxList.push_back(regularMerge->mergeIdx);
#if INTER_LIC
    m_pcInterSearch->setLicParam(true, regularMerge->mvField[0][0].refIdx, regularMerge->mvField[0][1].refIdx, true, true, regularMerge->licScale, regularMerge->licOffset, licParamScale[regularMerge->mergeIdx], licParamOffset[regularMerge->mergeIdx]);
#endif
  }
#if CIIP_EXTENSION && TIMD
  int intraMode = PLANAR_IDX;
  if (mergeCtx.numValidMergeCand)
  {
    const CompArea &area = pu->cu->Y();
    if (pu->cu->slice->getSPS()->getUseTimd() && (pu->cu->lwidth() * pu->cu->lheight() <= CIIP_MAX_SIZE) && pu->cu->cs->slice->getSPS()->getUseCiipTimd())
    {
#if SECONDARY_MPM && DIMD
      IntraPrediction::deriveDimdMode(pu->cu->cs->picture->getRecoBuf(area), area, *pu->cu);
#endif
      pu->cu->timdInfo.modes[0] = m_pcIntraSearch->deriveTimdMode(pu->cu->cs->picture->getRecoBuf(area), area, *pu->cu);
      intraMode = MAP131TO67(pu->cu->timdInfo.modes[0]);
    }
  }
#endif

#if CIIP_EXTENSION
  for (int ciippdpc = 0; ciippdpc < 2; ciippdpc++)
  {
    pu->ciipFlag = true;
    pu->ciipPDPC = ciippdpc ? true : false;
    // calculate intra prediction only once and save in m_pcIntraSearch->getPredictorPtr2
#if TIMD
    pu->intraDir[ChannelType::LUMA] = (ciippdpc == 1) ? PLANAR_IDX : intraMode;
#else
    pu->intraDir[ChannelType::LUMA] = PLANAR_IDX;
#endif
    pu->intraDir[ChannelType::CHROMA] = PLANAR_IDX;

    m_pcIntraSearch->initIntraPatternChType(*pu->cu, pu->Y());
    m_pcIntraSearch->predIntraAng(COMPONENT_Y, pu->cs->getPredBuf(*pu).Y(), *pu);
    m_pcIntraSearch->switchBuffer(*pu, COMPONENT_Y, pu->cs->getPredBuf(*pu).Y(), m_pcIntraSearch->getPredictorPtr2(COMPONENT_Y, 0, ciippdpc));

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if (isChromaEnabled(pu->cs->pcv->chrFormat))
#else
    if (isChromaEnabled(pu->cs->pcv->chrFormat) && pu->chromaSize().width > 2)
#endif
    {
      m_pcIntraSearch->initIntraPatternChType(*pu->cu, pu->Cb());
      m_pcIntraSearch->predIntraAng(COMPONENT_Cb, pu->cs->getPredBuf(*pu).Cb(), *pu);
      m_pcIntraSearch->switchBuffer(*pu, COMPONENT_Cb, pu->cs->getPredBuf(*pu).Cb(), m_pcIntraSearch->getPredictorPtr2(COMPONENT_Cb, 0, ciippdpc));
      m_pcIntraSearch->initIntraPatternChType(*pu->cu, pu->Cr());
      m_pcIntraSearch->predIntraAng(COMPONENT_Cr, pu->cs->getPredBuf(*pu).Cr(), *pu);
      m_pcIntraSearch->switchBuffer(*pu, COMPONENT_Cr, pu->cs->getPredBuf(*pu).Cr(), m_pcIntraSearch->getPredictorPtr2(COMPONENT_Cr, 0, ciippdpc));
    }
  }
#else
  bool ciipIntraPredReady = false;
#endif
  for (auto ciipMergeIdx : ciipMergeIdxList)
  {
#if CIIP_EXTENSION
    for (int ciippdpc = 0; ciippdpc < 2; ciippdpc++)
    {
#endif
#if !CIIP_EXTENSION
      if (!ciipIntraPredReady)
      {

        // calculate intra prediction only once and save in m_pcIntraSearch->getPredictorPtr2
        pu->intraDir[ChannelType::LUMA] = PLANAR_IDX;
        m_pcIntraSearch->initIntraPatternChType(*pu->cu, pu->Y());
        m_pcIntraSearch->predIntraAng(COMPONENT_Y, pu->cs->getPredBuf(*pu).Y(), *pu);
        m_pcIntraSearch->switchBuffer(*pu, COMPONENT_Y, pu->cs->getPredBuf(*pu).Y(), m_pcIntraSearch->getPredictorPtr2(COMPONENT_Y, 0));

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
        if (isChromaEnabled(pu->cs->pcv->chrFormat))
#else
        if (isChromaEnabled(pu->cs->pcv->chrFormat) && pu->chromaSize().width > 2)
#endif
        {
          pu->intraDir[ChannelType::CHROMA] = DM_CHROMA_IDX;
          m_pcIntraSearch->initIntraPatternChType(*pu->cu, pu->Cb());
          m_pcIntraSearch->predIntraAng(COMPONENT_Cb, pu->cs->getPredBuf(*pu).Cb(), *pu);
          m_pcIntraSearch->switchBuffer(*pu, COMPONENT_Cb, pu->cs->getPredBuf(*pu).Cb(), m_pcIntraSearch->getPredictorPtr2(COMPONENT_Cb, 0));
          m_pcIntraSearch->initIntraPatternChType(*pu->cu, pu->Cr());
          m_pcIntraSearch->predIntraAng(COMPONENT_Cr, pu->cs->getPredBuf(*pu).Cr(), *pu);
          m_pcIntraSearch->switchBuffer(*pu, COMPONENT_Cr, pu->cs->getPredBuf(*pu).Cr(), m_pcIntraSearch->getPredictorPtr2(COMPONENT_Cr, 0));
        }
        ciipIntraPredReady = true;
      }
#endif
      MergeItem* ciipMerge = m_mergeItemList.allocateNewMergeItem();
#if CIIP_EXTENSION && TIMD
      pu->intraDir[ChannelType::LUMA] = (ciippdpc == 1) ? PLANAR_IDX : intraMode;
#endif
      ciipMerge->importMergeInfo(mergeCtx, ciipMergeIdx, MergeItem::MergeItemType::CIIP, *pu
#if CIIP_EXTENSION
        , ciippdpc ? true : false
#endif
      );
      ciipMerge->exportMergeInfo(*pu, false);
#if INTER_LIC
      m_pcInterSearch->setLicParam(pu->cu->licFlag, pu->refIdx[0], pu->refIdx[1], true, true, licParamScale[ciipMergeIdx], licParamOffset[ciipMergeIdx], ciipMerge->licScale, ciipMerge->licOffset);
#endif
      auto dstBuf = ciipMerge->getPredBuf(localUnitArea);
#if ENABLE_OBMC
#else
#endif
      generateMergePrediction(localUnitArea, ciipMerge, *pu, true, false, dstBuf, false, false,
        mrgPredBufNoMvRefine[ciipMerge->mergeIdx], nullptr);
      if (pu->cs->slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())
      {
        // distortion is calculated in the original domain
        PelUnitBuf* tmp = m_pelUnitBufPool.getPelUnitBuf(localUnitArea);
        tmp->copyFrom(dstBuf, true, false);
        tmp->Y().rspSignal(m_pcReshape->getInvLUT());
        ciipMerge->cost = calcLumaCost4MergePrediction(ctxStart, *tmp, sqrtLambdaForFirstPassIntra, *pu, distParam);
        m_pelUnitBufPool.giveBack(tmp);
      }
      else
      {
        ciipMerge->cost = calcLumaCost4MergePrediction(ctxStart, dstBuf, sqrtLambdaForFirstPassIntra, *pu, distParam);
      }
      m_mergeItemList.insertMergeItemToList(ciipMerge, m_pcEncCfg->getEncILOpt());
#if CIIP_EXTENSION
    }
#endif
  }
}

#if JVET_AG0135_AFFINE_CIIP
template <size_t N>
void EncCu::addAffCiipCandsToPruningList(const AffineMergeCtx& affineMergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPassIntra,
  const TempCtx& ctxStart, PelUnitBufVector<N>& affMrgPredBufwoCIIP, PelUnitBufVector<N>& affMrgPredBufForCIIP, DistParam& distParam, PredictionUnit* pu)
{
  // save the to-be-tested merge candidates
#if INTER_LIC
  int licParamScale[AFFINE_MRG_MAX_NUM_CANDS][NUM_REF_PIC_LIST_01][MAX_NUM_COMPONENT];
  int licParamOffset[AFFINE_MRG_MAX_NUM_CANDS][NUM_REF_PIC_LIST_01][MAX_NUM_COMPONENT];
#endif
  static_vector<int, NUM_MRG_SATD_CAND> ciipAffMergeIdxList;
  for (int index = 0; index < (int)m_mergeItemList.size(); index++)
  {
    MergeItem* affineMerge = m_mergeItemList.getMergeItemInList(index);
    if (affineMerge->mergeItemType == MergeItem::MergeItemType::AFFINE || affineMerge->mergeItemType == MergeItem::MergeItemType::SBTMVP)
    {
      CHECK(affineMerge->lumaPredReady == false, "this is not possible");
      if (affineMerge->chromaPredReady == false)
      {
        // update Pu info
#if JVET_AL0160_SBSMVP
        pu->colIdx = affineMergeCtx.colIdx[affineMerge->mergeIdx];
#endif
        affineMerge->exportMergeInfo(*pu, false);
#if ENABLE_OBMC && AFFINE_MC_ENHANCEMENT
        pu->cu->obmcFlag = affineMergeCtx.obmcFlags[affineMerge->mergeIdx];
#endif
        auto dstBuf = affineMerge->getPredBuf(localUnitArea);
        generateMergePrediction(localUnitArea, affineMerge, *pu, false, true, dstBuf, false, false, affMrgPredBufForCIIP[affineMerge->mergeIdx], affMrgPredBufwoCIIP[affineMerge->mergeIdx]);
      }
      ciipAffMergeIdxList.push_back(affineMerge->mergeIdx);
#if INTER_LIC
      m_pcInterSearch->setLicParam(true, affineMerge->mvField[0][0].refIdx, affineMerge->mvField[0][1].refIdx, true, true, affineMerge->licScale, affineMerge->licOffset, licParamScale[affineMerge->mergeIdx], licParamOffset[affineMerge->mergeIdx]);
#endif
    }
    if ((int)ciipAffMergeIdxList.size() == NUM_MRG_SATD_CAND)
    {
      break;
    }
  }

#if CIIP_EXTENSION && TIMD
  int intraMode = PLANAR_IDX;
  if (affineMergeCtx.numValidMergeCand)
  {
    const CompArea &area = pu->cu->Y();
    if (pu->cu->slice->getSPS()->getUseTimd() && (pu->cu->lwidth() * pu->cu->lheight() <= CIIP_MAX_SIZE) && pu->cu->cs->slice->getSPS()->getUseCiipTimd())
    {
#if SECONDARY_MPM && DIMD
      IntraPrediction::deriveDimdMode(pu->cu->cs->picture->getRecoBuf(area), area, *pu->cu);
#endif
      pu->cu->timdInfo.modes[0] = m_pcIntraSearch->deriveTimdMode(pu->cu->cs->picture->getRecoBuf(area), area, *pu->cu);
      intraMode = MAP131TO67(pu->cu->timdInfo.modes[0]);
    }
  }
#endif

  bool ciipIntraPredReady = false;
  for (auto ciipAffMergeIdx : ciipAffMergeIdxList)
  {
    if (!ciipIntraPredReady)
    {
      // calculate intra prediction only once and save in m_pcIntraSearch->getPredictorPtr2
      pu->intraDir[ChannelType::LUMA] = PLANAR_IDX;
#if CIIP_EXTENSION && TIMD
      uint32_t intraCnt = 0;
      pu->intraDir[ChannelType::LUMA] = (intraCnt == 1) ? PLANAR_IDX : intraMode;
#endif
      m_pcIntraSearch->initIntraPatternChType(*pu->cu, pu->Y());
      m_pcIntraSearch->predIntraAng(COMPONENT_Y, pu->cs->getPredBuf(*pu).Y(), *pu);
      m_pcIntraSearch->switchBuffer(*pu, COMPONENT_Y, pu->cs->getPredBuf(*pu).Y(), m_pcIntraSearch->getPredictorPtr2(COMPONENT_Y, 0
#if CIIP_EXTENSION
        , 0
#endif
      ));

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      if (isChromaEnabled(pu->cs->pcv->chrFormat))
#else
      if (isChromaEnabled(pu->cs->pcv->chrFormat) && pu->chromaSize().width > 2)
#endif
      {
        pu->intraDir[ChannelType::CHROMA] = PLANAR_IDX;
        m_pcIntraSearch->initIntraPatternChType(*pu->cu, pu->Cb());
        m_pcIntraSearch->predIntraAng(COMPONENT_Cb, pu->cs->getPredBuf(*pu).Cb(), *pu);
        m_pcIntraSearch->switchBuffer(*pu, COMPONENT_Cb, pu->cs->getPredBuf(*pu).Cb(), m_pcIntraSearch->getPredictorPtr2(COMPONENT_Cb, 0
#if CIIP_EXTENSION
          , 0
#endif
        ));
        m_pcIntraSearch->initIntraPatternChType(*pu->cu, pu->Cr());
        m_pcIntraSearch->predIntraAng(COMPONENT_Cr, pu->cs->getPredBuf(*pu).Cr(), *pu);
        m_pcIntraSearch->switchBuffer(*pu, COMPONENT_Cr, pu->cs->getPredBuf(*pu).Cr(), m_pcIntraSearch->getPredictorPtr2(COMPONENT_Cr, 0
#if CIIP_EXTENSION
          , 0
#endif
        ));
      }
      ciipIntraPredReady = true;
    }
    MergeItem* ciipMerge = m_mergeItemList.allocateNewMergeItem();
#if CIIP_EXTENSION
    pu->ciipPDPC = false;
#endif
#if JVET_AL0160_SBSMVP
    pu->colIdx = affineMergeCtx.colIdx[ciipAffMergeIdx];
#endif
    if (affineMergeCtx.mergeType[ciipAffMergeIdx] == MergeType::SUBPU_ATMVP)
    {
      ciipMerge->importMergeInfo(affineMergeCtx, ciipAffMergeIdx, MergeItem::MergeItemType::SBTMVPCIIP, *pu);
    }
    else
    {
      ciipMerge->importMergeInfo(affineMergeCtx, ciipAffMergeIdx, MergeItem::MergeItemType::AFFINECIIP, *pu);
    }
    ciipMerge->exportMergeInfo(*pu, false);
#if INTER_LIC
    m_pcInterSearch->setLicParam(pu->cu->licFlag, pu->refIdx[0], pu->refIdx[1], true, true, licParamScale[ciipAffMergeIdx], licParamOffset[ciipAffMergeIdx], ciipMerge->licScale, ciipMerge->licOffset);
#endif
#if ENABLE_OBMC
    pu->cu->obmcFlag = affineMergeCtx.obmcFlags[ciipAffMergeIdx];
#endif
#if MULTI_PASS_DMVR_EXTENSION
    if (m_doEncAffineBDOF[ciipAffMergeIdx]
#if AFFINE_MMVD
      && !pu->afMmvdFlag
#endif
#if INTER_LIC
      && !pu->affineOppositeLic
#endif
#if JVET_AG0276_NLIC
      && !pu->cu->altLMFlag
#endif
      )
    {
      PU::setAffineBdofRefinedMotion(*pu, m_mvBufEncAffineBDOF[ciipAffMergeIdx]);
    }
#endif
    auto dstBuf = ciipMerge->getPredBuf(localUnitArea);
    bool performChroma = false;
#if AFFINE_DMVR
    if (PU::checkDMVR4CIIPAffineCondition(*pu))
    {
      performChroma = true;
    }
#endif
#if MULTI_PASS_DMVR_EXTENSION
    if (PU::checkDoAffineBdofRefine(*pu))
    {
      performChroma = true;
    }
#endif
    generateMergePrediction(localUnitArea, ciipMerge, *pu, true, performChroma, dstBuf, false, false, affMrgPredBufForCIIP[ciipMerge->mergeIdx], nullptr);

    if (pu->cs->slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())
    {
      // distortion is calculated in the original domain
      PelUnitBuf* tmp = m_pelUnitBufPool.getPelUnitBuf(localUnitArea);
      tmp->copyFrom(dstBuf, true, false);
      tmp->Y().rspSignal(m_pcReshape->getInvLUT());
      ciipMerge->cost = calcLumaCost4MergePrediction(ctxStart, *tmp, sqrtLambdaForFirstPassIntra, *pu, distParam);
      m_pelUnitBufPool.giveBack(tmp);
    }
    else
    {
      ciipMerge->cost = calcLumaCost4MergePrediction(ctxStart, dstBuf, sqrtLambdaForFirstPassIntra, *pu, distParam);
    }
    m_mergeItemList.insertMergeItemToList(ciipMerge, m_pcEncCfg->getEncILOpt());
  }
  pu->ciipFlag = false;
  pu->ciipAffine = false;
#if JVET_AL0160_SBSMVP
  pu->colIdx = 0;
#endif
}
#endif

void EncCu::addMmvdCandsToPruningList(const MergeCtx& mergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPassIntra,
  const TempCtx& ctxStart, DistParam& distParam, PredictionUnit* pu)
{
  pu->cu->mmvdSkip = true;
  pu->regularMergeFlag = true;
  for (int mmvdMergeCand = 0; mmvdMergeCand < MmvdIdx::ADD_NUM; mmvdMergeCand++)
  {
    MmvdIdx mmvdIdx;
    mmvdIdx.val = mmvdMergeCand;
    if (mmvdIdx.pos.step >= m_pcEncCfg->getMmvdDisNum() || mmvdIdx.pos.baseIdx >= mergeCtx.numValidMergeCand)
    {
      continue;
    }

    MergeItem* mmvdMerge = m_mergeItemList.allocateNewMergeItem();
    mmvdMerge->importMergeInfo(mergeCtx, mmvdIdx.val, MergeItem::MergeItemType::MMVD, *pu);
    mmvdMerge->exportMergeInfo(*pu, false);
    auto dstBuf = mmvdMerge->getPredBuf(localUnitArea);
    generateMergePrediction(localUnitArea, mmvdMerge, *pu, true, false, dstBuf, false, false, nullptr, nullptr);
#if MULTI_HYP_PRED
    Distortion dist;
#endif
    mmvdMerge->cost = calcLumaCost4MergePrediction(ctxStart, dstBuf, sqrtLambdaForFirstPassIntra, *pu, distParam
#if MULTI_HYP_PRED
      , &dist
#endif
    );
#if MULTI_HYP_PRED
    const bool testMHP = pu->cs->sps->getUseInterMultiHyp()
      && (pu->Y().area() > MULTI_HYP_PRED_RESTRICT_BLOCK_SIZE
        && std::min(pu->lwidth(), pu->lheight()) >= MULTI_HYP_PRED_RESTRICT_MIN_WH);
    if (testMHP && pu->addHypData.size() < pu->cs->slice->getSPS()->getMaxNumAddHyps())
    {
      uint32_t uiBitsCand = mmvdIdx.pos.baseIdx + mmvdIdx.pos.step + 2 + 1 + 1 + 1; // one bit for merge flag,  one bit for subblock_merge_flag, and one bit for regualr_merge_flag
      MEResult mergeResult;
      mergeResult.cu = *pu->cu;
      mergeResult.pu = *pu;
      mergeResult.pu.mmvdEncOptMode = 0;
      mergeResult.bits = uiBitsCand;
      mergeResult.cost = dist + m_pcRdCost->getCost(uiBitsCand);
      m_baseResultsForMH.push_back(mergeResult);
    }
#endif
    m_mergeItemList.insertMergeItemToList(mmvdMerge, m_pcEncCfg->getEncILOpt());

  }
}

#if JVET_AG0135_AFFINE_CIIP
template <size_t N>
void EncCu::addAffineCandsToPruningList(AffineMergeCtx& affineMergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPass,
  const TempCtx& ctxStart, PelUnitBufVector<N>& affMrgPredBufwoCIIP, PelUnitBufVector<N>& affMrgPredBuf4CIIP, DistParam& distParam, PredictionUnit* pu)
#else
void EncCu::addAffineCandsToPruningList(AffineMergeCtx& affineMergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPass,
  const TempCtx& ctxStart, DistParam& distParam, PredictionUnit* pu)
#endif
{
#if GDR_ENABLED
  CodingStructure* cs = pu->cs;
  bool isEncodeGdrClean = cs->sps->getGDREnabledFlag() && cs->pcv->isEncoder 
    && ((cs->picture->gdrParam.inGdrInterval && cs->isClean(pu->Y().topRight(), ChannelType::LUMA))
      || (cs->picture->gdrParam.verBoundary == -1));
#endif
#if SKIP_ZERO_PAD_CAND
  for (uint32_t mergeIdx = 0; mergeIdx < affineMergeCtx.numCandToTestEnc; mergeIdx++)
#else
  for (uint32_t mergeIdx = 0; mergeIdx < affineMergeCtx.numValidMergeCand; mergeIdx++)
#endif
  {
    MergeItem* mergeItem = m_mergeItemList.allocateNewMergeItem();
    mergeItem->importMergeInfo(affineMergeCtx, mergeIdx, affineMergeCtx.mergeType[mergeIdx] == MergeType::SUBPU_ATMVP
#if AFFINE_MMVD
      ? MergeItem::MergeItemType::SBTMVP : MergeItem::MergeItemType::AFFINE, *pu);
#else
      ? MergeItem::MergeItemType::SBTMVP : MergeItem::MergeItemType::AFFINE, localUnitArea);
#endif
    // update Pu info
#if JVET_AL0160_SBSMVP
    pu->colIdx = affineMergeCtx.colIdx[mergeItem->mergeIdx];
#endif
    mergeItem->exportMergeInfo(*pu, false);
#if ENABLE_OBMC && AFFINE_MC_ENHANCEMENT
    pu->cu->obmcFlag = affineMergeCtx.obmcFlags[mergeItem->mergeIdx];
#endif
    auto dstBuf = mergeItem->getPredBuf(localUnitArea);
#if MULTI_PASS_DMVR_EXTENSION
    m_pcInterSearch->setDoAffineSubPuBdof(false);
    pu->availableBdofRefinedMv = AFFINE_SUBPU_BDOF_NOT_APPLY;
    if (PU::checkDoAffineBdofRefine(*pu))
    {
      pu->availableBdofRefinedMv = AFFINE_SUBPU_BDOF_APPLY_AND_STORE_MV;
      m_pcInterSearch->setBdofSubPuMvBuf(m_mvBufEncAffineBDOF[mergeItem->mergeIdx]);
    }
#endif
#if JVET_AG0135_AFFINE_CIIP && INTER_LIC
    m_pcInterSearch->m_predictionBeforeLIC = m_predBeforeLicBuffer.getBuf(localUnitArea);
#endif
#if AFFINE_DMVR
    if (PU::checkDMVR4AffineCondition(*pu))
    {
      // for current implementation, chroma MC will also be performed in affine DMVR
#if JVET_AG0135_AFFINE_CIIP
      generateMergePrediction(localUnitArea, mergeItem, *pu, true, true, dstBuf, false, false, affMrgPredBuf4CIIP[mergeItem->mergeIdx], affMrgPredBufwoCIIP[mergeItem->mergeIdx]);
#else
      generateMergePrediction(localUnitArea, mergeItem, *pu, true, true, dstBuf, false, false, nullptr, nullptr);
#endif
    }
    else
#endif
#if MULTI_PASS_DMVR_EXTENSION
    if (pu->availableBdofRefinedMv == AFFINE_SUBPU_BDOF_APPLY_AND_STORE_MV)
    {
#if JVET_AG0135_AFFINE_CIIP
      generateMergePrediction(localUnitArea, mergeItem, *pu, true, true, dstBuf, false, false, affMrgPredBuf4CIIP[mergeItem->mergeIdx], affMrgPredBufwoCIIP[mergeItem->mergeIdx]);
#else
      generateMergePrediction(localUnitArea, mergeItem, *pu, true, true, dstBuf, false, false, nullptr, nullptr);
#endif
    }
    else
#endif
    {
#if JVET_AG0135_AFFINE_CIIP
#if INTER_LIC
      if (pu->cu->licFlag)
      {
        generateMergePrediction(localUnitArea, mergeItem, *pu, true, true, dstBuf, false, false, affMrgPredBuf4CIIP[mergeItem->mergeIdx], affMrgPredBufwoCIIP[mergeItem->mergeIdx]);
      }
      else
#endif
      {
        generateMergePrediction(localUnitArea, mergeItem, *pu, true, false, dstBuf, false, false, affMrgPredBuf4CIIP[mergeItem->mergeIdx], affMrgPredBufwoCIIP[mergeItem->mergeIdx]);
      }
#else
      generateMergePrediction(localUnitArea, mergeItem, *pu, true, false, dstBuf, false, false, nullptr, nullptr);
#endif
    }
    mergeItem->cost = calcLumaCost4MergePrediction(ctxStart, dstBuf, sqrtLambdaForFirstPass, *pu, distParam);
#if MULTI_PASS_DMVR_EXTENSION
    m_doEncAffineBDOF[mergeItem->mergeIdx] = m_pcInterSearch->getDoAffineSubPuBdof();
    m_pcInterSearch->setDoAffineSubPuBdof(false);
    CHECK(pu->availableBdofRefinedMv != AFFINE_SUBPU_BDOF_NOT_APPLY, "this is not possible");
#endif

#if GDR_ENABLED
    if (isEncodeGdrClean)
    {
      Mv zero = Mv(0, 0);
      const bool isValid = cs->isSubPuClean(*pu, &zero);
      for (auto &c: affineMergeCtx.mvValid[mergeIdx])
      {
        c[0] = isValid;
        c[1] = isValid;
      }
    }
#endif
#if GDR_ENABLED
    if (isEncodeGdrClean)
    {
      bool isSolid0 = affineMergeCtx.isSolid(mergeIdx, REF_PIC_LIST_0);
      bool isSolid1 = affineMergeCtx.isSolid(mergeIdx, REF_PIC_LIST_1);
      bool isValid0 = affineMergeCtx.isValid(mergeIdx, REF_PIC_LIST_0);
      bool isValid1 = affineMergeCtx.isValid(mergeIdx, REF_PIC_LIST_1);

      if (!isSolid0 || !isSolid1 || !isValid0 || !isValid1)
      {
        mergeItem->cost = MAX_DOUBLE;
      }
    }
#endif
    m_mergeItemList.insertMergeItemToList(mergeItem, m_pcEncCfg->getEncILOpt());
  }
}
#if JVET_AG0276_NLIC
void EncCu::addAffineAltLicCandsToPruningList(AltLMAffineMergeCtx& affineMergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPass,
  const TempCtx& ctxStart, DistParam& distParam, PredictionUnit* pu
#if INTER_LIC
  , bool isBRCand
#endif
)
{
  for (uint32_t mergeIdx = 0; mergeIdx < affineMergeCtx.numValidMergeCand; mergeIdx++)
  {
    MergeItem* mergeItem = m_mergeItemList.allocateNewMergeItem();
    mergeItem->isBRCand = isBRCand;
    mergeItem->importMergeInfo(affineMergeCtx, mergeIdx, MergeItem::MergeItemType::AFFINEALTLM);
    // update Pu info
    mergeItem->exportMergeInfo(*pu, false);
#if ENABLE_OBMC && AFFINE_MC_ENHANCEMENT
    pu->cu->obmcFlag = affineMergeCtx.obmcFlags[mergeItem->mergeIdx];
#endif
    auto dstBuf = mergeItem->getPredBuf(localUnitArea);
    bool performChroma = false;
#if MULTI_PASS_DMVR_EXTENSION
    if (PU::checkDoAffineBdofRefine(*pu))
    {
      performChroma = true;
    }
#endif
    generateMergePrediction(localUnitArea, mergeItem, *pu, true, performChroma, dstBuf, false, false, nullptr, nullptr);
    mergeItem->cost = calcLumaCost4MergePrediction(ctxStart, dstBuf, sqrtLambdaForFirstPass, *pu, distParam);

    m_mergeItemList.insertMergeItemToList(mergeItem, m_pcEncCfg->getEncILOpt());
  }
}
#endif
#if INTER_LIC
void EncCu::addAffineLicFlipCandsToPruningList(AffineMergeCtx& affineMergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPass,
  const TempCtx& ctxStart, DistParam& distParam, PredictionUnit* pu)
{
#if SKIP_ZERO_PAD_CAND
  for (uint32_t mergeIdx = 0; mergeIdx < affineMergeCtx.numCandToTestEnc; mergeIdx++)
#else
  for (uint32_t mergeIdx = 0; mergeIdx < affineMergeCtx.numValidMergeCand; mergeIdx++)
#endif
  {
    MergeItem* mergeItem = m_mergeItemList.allocateNewMergeItem();
    mergeItem->importMergeInfo(affineMergeCtx, mergeIdx, MergeItem::MergeItemType::AFFINELICFLIP
#if AFFINE_MMVD
      , *pu);
#else
      , localUnitArea);
#endif
    // update Pu info
#if JVET_AL0160_SBSMVP
    pu->colIdx = affineMergeCtx.colIdx[mergeItem->mergeIdx];
#endif
    mergeItem->exportMergeInfo(*pu, false);
#if ENABLE_OBMC && AFFINE_MC_ENHANCEMENT
    pu->cu->obmcFlag = affineMergeCtx.obmcFlags[mergeItem->mergeIdx];
#endif
    auto dstBuf = mergeItem->getPredBuf(localUnitArea);
    generateMergePrediction(localUnitArea, mergeItem, *pu, true, false, dstBuf, false, false, nullptr, nullptr);
    mergeItem->cost = calcLumaCost4MergePrediction(ctxStart, dstBuf, sqrtLambdaForFirstPass, *pu, distParam);
    m_mergeItemList.insertMergeItemToList(mergeItem, m_pcEncCfg->getEncILOpt());
  }
}
#endif
#if AFFINE_MMVD
void EncCu::addAffineMmvdCandsToPruningList(AffineMergeCtx& affineMergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPass,
  const TempCtx& ctxStart, DistParam& distParam, PredictionUnit* pu)
{
#if GDR_ENABLED
  CodingStructure* cs = pu->cs;
  bool isEncodeGdrClean = cs->sps->getGDREnabledFlag() && cs->pcv->isEncoder
    && ((cs->picture->gdrParam.inGdrInterval && cs->isClean(pu->Y().topRight(), ChannelType::LUMA))
      || (cs->picture->gdrParam.verBoundary == -1));
#endif
  int  afMmvdBaseIdxToMergeIdxOffset = (int)PU::getMergeIdxFromAfMmvdBaseIdx(affineMergeCtx, 0);
#if SKIP_ZERO_PAD_CAND
  int  afMmvdBaseCount = std::min<int>((int)AF_MMVD_BASE_NUM, affineMergeCtx.numCandToTestEnc - afMmvdBaseIdxToMergeIdxOffset);
#else
  int  afMmvdBaseCount = std::min<int>((int)AF_MMVD_BASE_NUM, affineMergeCtx.numValidMergeCand - afMmvdBaseIdxToMergeIdxOffset);
#endif
  int  afMmvdCandCount = afMmvdBaseCount * AF_MMVD_MAX_REFINE_NUM;
  if (afMmvdBaseCount < 1)
  {
    return;
  }
  for (uint32_t mergeIdx = 0; mergeIdx < afMmvdCandCount; mergeIdx++)
  {
    MergeItem* mergeItem = m_mergeItemList.allocateNewMergeItem();
    mergeItem->importMergeInfo(affineMergeCtx, mergeIdx, MergeItem::MergeItemType::AFFINEMMVD, *pu);
    // update Pu info
#if JVET_AL0160_SBSMVP
    pu->colIdx = affineMergeCtx.colIdx[mergeItem->mergeIdx];
#endif
    mergeItem->exportMergeInfo(*pu, false);
#if ENABLE_OBMC && AFFINE_MC_ENHANCEMENT
    pu->cu->obmcFlag = affineMergeCtx.obmcFlags[mergeItem->mergeIdx];
#endif
    auto dstBuf = mergeItem->getPredBuf(localUnitArea);
    generateMergePrediction(localUnitArea, mergeItem, *pu, true, false, dstBuf, false, false, nullptr, nullptr);
    mergeItem->cost = calcLumaCost4MergePrediction(ctxStart, dstBuf, sqrtLambdaForFirstPass, *pu, distParam);

#if GDR_ENABLED
    if (isEncodeGdrClean)
    {
      Mv zero = Mv(0, 0);
      const bool isValid = cs->isSubPuClean(*pu, &zero);
      for (auto& c : affineMergeCtx.mvValid[mergeIdx])
      {
        c[0] = isValid;
        c[1] = isValid;
      }
    }
#endif
#if GDR_ENABLED
    if (isEncodeGdrClean)
    {
      bool isSolid0 = affineMergeCtx.isSolid(mergeIdx, REF_PIC_LIST_0);
      bool isSolid1 = affineMergeCtx.isSolid(mergeIdx, REF_PIC_LIST_1);
      bool isValid0 = affineMergeCtx.isValid(mergeIdx, REF_PIC_LIST_0);
      bool isValid1 = affineMergeCtx.isValid(mergeIdx, REF_PIC_LIST_1);

      if (!isSolid0 || !isSolid1 || !isValid0 || !isValid1)
      {
        mergeItem->cost = MAX_DOUBLE;
      }
    }
#endif
    m_mergeItemList.insertMergeItemToList(mergeItem, m_pcEncCfg->getEncILOpt());
  }
}
#endif

#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
void EncCu::addAffineBMMergeCandsToPruningList(AffineMergeCtx& affineMergeCtx, AffineMergeCtx* affineBMMergeLX, const UnitArea& localUnitArea, double sqrtLambdaForFirstPass,
  const TempCtx& ctxStart, DistParam& distParam, PredictionUnit* pu)
{
#if GDR_ENABLED
  CodingStructure* cs = pu->cs;
  bool isEncodeGdrClean = cs->sps->getGDREnabledFlag() && cs->pcv->isEncoder
    && ((cs->picture->gdrParam.inGdrInterval && cs->isClean(pu->Y().topRight(), ChannelType::LUMA))
      || (cs->picture->gdrParam.verBoundary == -1));
#endif

  for (int tmpAffBMDir = 1; tmpAffBMDir <= 2; tmpAffBMDir++)
  {
    for (uint32_t mergeIdx = 0; mergeIdx < affineBMMergeLX[tmpAffBMDir - 1].numValidMergeCand; mergeIdx++)
    {
      MergeItem* mergeItem = m_mergeItemList.allocateNewMergeItem();
      mergeItem->importMergeInfo(affineBMMergeLX[tmpAffBMDir - 1], mergeIdx, MergeItem::MergeItemType::AFFINEBM, *pu, tmpAffBMDir);
      // update Pu info
#if JVET_AL0160_SBSMVP
      pu->colIdx = affineBMMergeLX[tmpAffBMDir - 1].colIdx[mergeItem->mergeIdx];
      CHECK(affineBMMergeLX[tmpAffBMDir - 1].colIdx[mergeItem->mergeIdx] != affineMergeCtx.colIdx[mergeItem->mergeIdx], "this is not possible");
#endif
      mergeItem->exportMergeInfo(*pu, false);
#if ENABLE_OBMC && AFFINE_MC_ENHANCEMENT
      pu->cu->obmcFlag = affineBMMergeLX[tmpAffBMDir - 1].obmcFlags[mergeItem->mergeIdx];
      CHECK(affineBMMergeLX[tmpAffBMDir - 1].obmcFlags[mergeItem->mergeIdx] != affineMergeCtx.obmcFlags[mergeItem->mergeIdx], "this is not possible");
#endif
      auto dstBuf = mergeItem->getPredBuf(localUnitArea);
      CHECK(pu->affBMMergeFlag == false, "this is not possible");
      CHECK(pu->affBMDir != tmpAffBMDir, "this is not possible");
#if MULTI_PASS_DMVR_EXTENSION
      m_pcInterSearch->setDoAffineSubPuBdof(false);
      pu->availableBdofRefinedMv = AFFINE_SUBPU_BDOF_NOT_APPLY;
      CHECK(pu->cu->affine == false, "this is not possible");
      CHECK(pu->interDir != 3, "this is not possible");
      if (PU::checkDoAffineBdofRefine(*pu))
      {
        pu->availableBdofRefinedMv = AFFINE_SUBPU_BDOF_APPLY_AND_STORE_MV;
        m_pcInterSearch->setBdofSubPuMvBuf(m_mvBufEncAffineBmBDOF[(mergeItem->mergeIdx << 1) + tmpAffBMDir - 1]);
      }
#endif
#if JVET_AG0135_AFFINE_CIIP && INTER_LIC
      m_pcInterSearch->m_predictionBeforeLIC = m_predBeforeLicBuffer.getBuf(localUnitArea);
#endif
#if MULTI_PASS_DMVR_EXTENSION
      if (pu->availableBdofRefinedMv == AFFINE_SUBPU_BDOF_APPLY_AND_STORE_MV)
      {
        generateMergePrediction(localUnitArea, mergeItem, *pu, true, true, dstBuf, false, false, nullptr, nullptr);
      }
      else
#endif
      {
        generateMergePrediction(localUnitArea, mergeItem, *pu, true, false, dstBuf, false, false, nullptr, nullptr);
      }
      mergeItem->cost = calcLumaCost4MergePrediction(ctxStart, dstBuf, sqrtLambdaForFirstPass, *pu, distParam);
#if MULTI_PASS_DMVR_EXTENSION
      CHECK(mergeItem->mergeIdx >= AFFINE_ADAPTIVE_DMVR_MAX_CAND, "this is not possible");
      m_doEncAffineBmBDOF[(mergeItem->mergeIdx << 1) + tmpAffBMDir - 1] = m_pcInterSearch->getDoAffineSubPuBdof();
      m_pcInterSearch->setDoAffineSubPuBdof(false);
      CHECK(pu->availableBdofRefinedMv != AFFINE_SUBPU_BDOF_NOT_APPLY, "this is not possible");
#endif

#if GDR_ENABLED
      if (isEncodeGdrClean)
      {
        Mv zero = Mv(0, 0);
        const bool isValid = cs->isSubPuClean(*pu, &zero);
        for (auto& c : affineBMMergeLX[tmpAffBMDir - 1].mvValid[mergeIdx])
        {
          c[0] = isValid;
          c[1] = isValid;
        }
      }
      if (isEncodeGdrClean)
      {
        bool isSolid0 = affineBMMergeLX[tmpAffBMDir - 1].isSolid(mergeIdx, REF_PIC_LIST_0);
        bool isSolid1 = affineBMMergeLX[tmpAffBMDir - 1].isSolid(mergeIdx, REF_PIC_LIST_1);
        bool isValid0 = affineBMMergeLX[tmpAffBMDir - 1].isValid(mergeIdx, REF_PIC_LIST_0);
        bool isValid1 = affineBMMergeLX[tmpAffBMDir - 1].isValid(mergeIdx, REF_PIC_LIST_1);

        if (!isSolid0 || !isSolid1 || !isValid0 || !isValid1)
        {
          mergeItem->cost = MAX_DOUBLE;
        }
      }
#endif
      m_mergeItemList.insertMergeItemToList(mergeItem, m_pcEncCfg->getEncILOpt());
    }
  }
}
#endif
template <size_t N>
void EncCu::addGpmCandsToPruningList(const MergeCtx& mergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPass,
  const TempCtx& ctxStart, const GeoComboCostList& comboList, PelUnitBufVector<N>& geoBuffer, DistParam& distParamSAD2, PredictionUnit* pu
#if GPM_EXTENSION
  , const GeoComboCostList& comboListMmvd
  , PelUnitBuf geoMMVDBuf[GEO_MAX_NUM_UNI_CANDS][GPM_EXT_MMVD_MAX_REFINE_NUM]
  , CodedCUInfo& relatedCU
  , uint8_t mpmList[GEO_NUM_PARTITION_MODE][2][GEO_MAX_NUM_INTRA_CANDS]
  , int8_t* intraRDOBufIdx
  , PelUnitBufVector<GEO_NUM_INTRA_RDO_BUFFER>& geoIntraBuffer
  , const AffineMergeCtx& affMergeCtx
#endif
#if ENABLE_OBMC
  , bool* obmcDone
#endif
 )
{
#if MULTI_HYP_PRED
  pu->addHypData.clear();
  pu->numAddHyps = 0;
  pu->numSignalledHyps = 0;
#endif

  const int geoNumMrgSadCand = (int)comboList.list.size();
  int totalCand = geoNumMrgSadCand;

#if GPM_EXTENSION
  const int geoNumMrgSadCand2 = (int)comboListMmvd.list.size();
  totalCand += geoNumMrgSadCand2;
  const int numGpmInterCand = pu->cu->cs->sps->getNumGpmInterCand();
  PelUnitBufVector<1> geoTempBuf(m_pelUnitBufPool);
  geoTempBuf.push_back(m_pelUnitBufPool.getPelUnitBuf(localUnitArea));
  const int maxNumGeoCand = pu->cu->cs->sps->getMaxNumGeoCand();
#endif

#if GPM_EXTENSION
  int8_t bldStart = 0;
  int8_t bldEnd = GEO_BLENDING_NUM;

  if (PU::useLargeBlend(*pu))
  {
    bldStart = 1;
    bldEnd = TOTAL_GEO_BLENDING_NUM;
  }

  if (!pu->cu->cs->sps->getUseGeoAdaptBlend())
  {
    bldStart = GEO_BLEND_DEFAULT;
    bldEnd = bldStart + 1;
  }
#endif

  auto loadGpmStates = [&]()
  {
    m_CABACEstimator->getCtx() = SubCtx(Ctx::MergeFlag,          ctxStart);
    m_CABACEstimator->getCtx() = SubCtx(Ctx::SubblockMergeFlag,  ctxStart);
    m_CABACEstimator->getCtx() = SubCtx(Ctx::RegularMergeFlag,   ctxStart);
    m_CABACEstimator->getCtx() = SubCtx(Ctx::CiipFlag,           ctxStart);

#if GPM_BASE_CHANGE
    m_CABACEstimator->getCtx() = SubCtx(Ctx::GpmMergeIdx,        ctxStart);
#else
    m_CABACEstimator->getCtx() = SubCtx(Ctx::MergeIdx,           ctxStart);
#endif
#if GPM_EXTENSION
    m_CABACEstimator->getCtx() = SubCtx(Ctx::GeoBldFlag,         ctxStart);
    m_CABACEstimator->getCtx() = SubCtx(Ctx::GeoMmvdFlag,        ctxStart);
    m_CABACEstimator->getCtx() = SubCtx(Ctx::GeoMmvdStepMvpIdx,  ctxStart);
    m_CABACEstimator->getCtx() = SubCtx(Ctx::AffineFlag,         ctxStart);
    m_CABACEstimator->getCtx() = SubCtx(Ctx::GpmAffMergeIdx,     ctxStart);
    m_CABACEstimator->getCtx() = SubCtx(Ctx::GPMIntraFlag,       ctxStart);
#endif
  };

#if GPM_MMVD_SAD_USE_SHORT_TAP
  bool mcDoneMmvd[GEO_MAX_NUM_UNI_CANDS][GPM_EXT_MMVD_MAX_REFINE_NUM] = { { false } };
#endif

  pu->cu->geoFlag = true;
#if ENABLE_OBMC
  pu->cu->obmcFlag = true;
  pu->cu->affine = false;
#if INTER_LIC
  pu->cu->licFlag = false;
#endif
  pu->cu->imv = 0;
#if MULTI_PASS_DMVR
  pu->bdmvrRefine = false;
#endif

  pu->cu->isobmcMC = true;
  m_pcInterSearch->m_obmcSLmode = 1;
  m_pcInterSearch->subBlockOBMC(*pu);
  m_pcInterSearch->m_obmcSLmode = 2;
  pu->cu->isobmcMC = false;

#if GPM_EXTENSION
  bool obmcDoneMmvd[GEO_MAX_NUM_UNI_CANDS][GPM_EXT_MMVD_MAX_REFINE_NUM] = { { false } };
#endif

  auto performOBMCOnOnePartition = [&]
  (PredictionUnit& pu, int mergeCand
#if GPM_EXTENSION
    , bool isAffine = false
    , bool hasRefine = false
#endif
    , int mmvdCand = -1
    )
    {
      bool needObmc = false;
      pu.cu->affine = false;

#if INTER_LIC
      pu.cu->licFlag = false;
#endif

      PelUnitBuf* obmcBuf = geoBuffer[mergeCand];

      if (mmvdCand != -1)
      {
#if GPM_EXTENSION
        if (!obmcDoneMmvd[mergeCand][mmvdCand])
        {
          mergeCtx.setGeoMmvdMergeInfo(pu, mergeCand, mmvdCand);
#if GPM_MMVD_SAD_USE_SHORT_TAP
          if (!mcDoneMmvd[mergeCand][mmvdCand])
          {
            m_pcInterSearch->motionCompensation(pu, geoMMVDBuf[mergeCand][mmvdCand], REF_PIC_LIST_X, true, false, nullptr, false);
            mcDoneMmvd[mergeCand][mmvdCand] = true;
          }
#endif
          PU::spanGeoMotionInfoOnePart(pu);
          obmcBuf = &geoMMVDBuf[mergeCand][mmvdCand];
          needObmc = true;
          obmcDoneMmvd[mergeCand][mmvdCand] = true;
        }
#endif
      }
      else
      {
        if (!obmcDone[mergeCand])
        {
#if GPM_EXTENSION
          if (isAffine)
          {
            int remapedMergeCand = mergeCand - maxNumGeoCand;
            affMergeCtx.setAffMergeInfo(pu, remapedMergeCand);
            PU::spanGeoMotionInfoOnePart(pu);
          }
          else
          {
#endif
          mergeCtx.setMergeInfo(pu, mergeCand);
          PU::spanGeoMotionInfoOnePart(pu
#if GPM_EXTENSION
            , hasRefine
            , m_mvBufEncBDOF4GPM[mergeCand]
#endif
          );
#if GPM_EXTENSION
          }
#endif
          obmcDone[mergeCand] = true;
          needObmc = true;
        }
      }

      if (needObmc)
      {
        pu.cu->isobmcMC = true;
        pu.cu->obmcFlag = true;

#if MULTI_PASS_DMVR && GPM_EXTENSION
        pu.bdmvrRefine = hasRefine;
#endif
        m_pcInterSearch->subBlockOBMC(pu, obmcBuf, true
#if GPM_BASE_CHANGE
          , false
#else
          , true
#endif
        );

        pu.cu->affine = false;
#if MULTI_PASS_DMVR && GPM_EXTENSION
        pu.bdmvrRefine = false;
#endif
        pu.cu->isobmcMC = false;
      }
    };
#else
#if GPM_MMVD_SAD_USE_SHORT_TAP
auto performMcForMmvd = [&]
(PredictionUnit& pu, int mergeCand, int mmvdCand)
  {
    if (!mcDoneMmvd[mergeCand][mmvdCand])
    {
      mergeCtx.setGeoMmvdMergeInfo(pu, mergeCand, mmvdCand);
      m_pcInterSearch->motionCompensation(pu, geoMMVDBuf[mergeCand][mmvdCand], REF_PIC_LIST_X, true, false, nullptr, false);
      mcDoneMmvd[mergeCand][mmvdCand] = true;
    }
  };
#endif
#endif

  for (int sadCandIdx = 0; sadCandIdx < totalCand; sadCandIdx++)
  {
#if GPM_EXTENSION
    const GeoComboCostList& comboList2Fetch = sadCandIdx >= geoNumMrgSadCand ? comboListMmvd : comboList;
    const int candidateIdx = sadCandIdx >= geoNumMrgSadCand ? (sadCandIdx - geoNumMrgSadCand) : sadCandIdx;
#else
    const GeoComboCostList& comboList2Fetch = comboList;
    const int candidateIdx = sadCandIdx;
#endif

    const int splitDir = comboList2Fetch.list[candidateIdx].splitDir;
    const MergeIdxPair mergeIdxPair = comboList2Fetch.list[candidateIdx].mergeIdx;

#if GPM_EXTENSION
    bool hasRefine0 = comboList2Fetch.list[candidateIdx].refineP0;
    bool hasRefine1 = comboList2Fetch.list[candidateIdx].refineP1;

    pu->gpmIntraFlag = false;

    bool isIntra0 = mergeIdxPair[0] >= numGpmInterCand;
    bool isIntra1 = mergeIdxPair[1] >= numGpmInterCand;

    bool isAffine0 = mergeIdxPair[0] >= maxNumGeoCand;
    bool isAffine1 = mergeIdxPair[1] >= maxNumGeoCand;

    isAffine0 = isAffine0 && mergeIdxPair[0] < numGpmInterCand;
    isAffine1 = isAffine1 && mergeIdxPair[1] < numGpmInterCand;

    MergeIdxPair mergeIdxPairRemap = mergeIdxPair;
    if (isAffine0)
    {
      mergeIdxPairRemap[0] -= maxNumGeoCand;
    }

    if (isAffine1)
    {
      mergeIdxPairRemap[1] -= maxNumGeoCand;
    }

    bool isMMVD0 = comboList2Fetch.list[candidateIdx].mmvdIdx0 > 0;
    bool isMMVD1 = comboList2Fetch.list[candidateIdx].mmvdIdx1 > 0;
    int mmvdIdx0 = isMMVD0 ? comboList2Fetch.list[candidateIdx].mmvdIdx0 - 1 : 0;
    int mmvdIdx1 = isMMVD1 ? comboList2Fetch.list[candidateIdx].mmvdIdx1 - 1 : 0;
#endif

#if ENABLE_OBMC
#if GPM_EXTENSION
    if (!isIntra0)
    {
#endif
      performOBMCOnOnePartition(*pu
        , mergeIdxPair[0]
#if GPM_EXTENSION
          , isAffine0
#endif
#if GPM_EXTENSION
        , hasRefine0
        , isMMVD0 ? mmvdIdx0 : -1
#endif
      );
#if GPM_EXTENSION
    }
#endif

#if GPM_EXTENSION
    if (!isIntra1)
    {
#endif
      performOBMCOnOnePartition(*pu
        , mergeIdxPair[1]
#if GPM_EXTENSION
          , isAffine1
#endif
#if GPM_EXTENSION
        , hasRefine1
        , isMMVD1 ? mmvdIdx1 : -1
#endif
      );
#if GPM_EXTENSION
      }
#endif
#else
#if GPM_MMVD_SAD_USE_SHORT_TAP
    if (isMMVD0)
    {
      performMcForMmvd(*pu, mergeIdxPair[0], mmvdIdx0);
    }

    if (isMMVD1)
    {
      performMcForMmvd(*pu, mergeIdxPair[1], mmvdIdx1);
    }
#endif
#endif

#if GPM_EXTENSION
    for (int8_t bldIdx = bldStart; bldIdx < bldEnd; bldIdx++)
    {
    GpmMergeInfo gpmMrgInfo( splitDir, bldIdx,
                             isMMVD0, mmvdIdx0, isMMVD1, mmvdIdx1,
                             isIntra0, isIntra1,
                             isAffine0, isAffine1,
                             hasRefine0, hasRefine1,
                             mergeIdxPairRemap );
#else
#if GPM_BASE_CHANGE
    GpmMergeInfo gpmMrgInfo( splitDir,
                             mergeIdxPair );
#else
    const int gpmIndex = MergeItem::getGpmUnfiedIndex(splitDir, mergeIdxPair);
#endif
#endif

    MergeItem* mergeItem = m_mergeItemList.allocateNewMergeItem();
#if GPM_BASE_CHANGE
    mergeItem->importMergeInfo( mergeCtx,
#if GPM_EXTENSION
                                affMergeCtx,
#endif
                                gpmMrgInfo,
                                MergeItem::MergeItemType::GPM, *pu);
#else
    mergeItem->importMergeInfo(mergeCtx, gpmIndex, MergeItem::MergeItemType::GPM, *pu);
#endif
    auto dstBuf = mergeItem->getPredBuf(localUnitArea);

#if GPM_EXTENSION
    PelUnitBuf* predBuf1 = isIntra0 ? geoIntraBuffer[intraRDOBufIdx[mpmList[splitDir][0][mergeIdxPair[0] - numGpmInterCand]]] : geoBuffer[mergeIdxPair[0]];
    PelUnitBuf* predBuf2 = isIntra1 ? geoIntraBuffer[intraRDOBufIdx[mpmList[splitDir][1][mergeIdxPair[1] - numGpmInterCand]]] : geoBuffer[mergeIdxPair[1]];

    if (isMMVD0)
    {
      predBuf1 = &geoMMVDBuf[mergeIdxPair[0]][mmvdIdx0];
    }

    if (isMMVD1)
    {
      predBuf2 = &geoMMVDBuf[mergeIdxPair[1]][mmvdIdx1];
    }

    generateMergePrediction(localUnitArea, mergeItem, *pu, true, false, dstBuf, false, false,
      predBuf1, predBuf2);

    if ( (isIntra0 || isIntra1) && pu->cs->slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())
    {
      geoTempBuf[0]->copyFrom(dstBuf, true);
      geoTempBuf[0]->Y().rspSignal(m_pcReshape->getInvLUT());

      dstBuf = *geoTempBuf[0];
    }
#else
    generateMergePrediction(localUnitArea, mergeItem, *pu, true, false, dstBuf, false, false,
      geoBuffer[mergeIdxPair[0]], geoBuffer[mergeIdxPair[1]]);
#endif
    distParamSAD2.cur = dstBuf.Y();
    auto dist = distParamSAD2.distFunc(distParamSAD2);
    loadGpmStates();
    auto fracBits = m_pcInterSearch->xCalcPuMeBits(*pu);
    mergeItem->cost = (double)dist + (double)fracBits * sqrtLambdaForFirstPass;
#if GPM_BASE_CHANGE
    m_mergeItemList.insertMergeItemToGpmList( mergeItem );
#else
    m_mergeItemList.insertMergeItemToList(mergeItem, m_pcEncCfg->getEncILOpt());
#endif
#if GPM_EXTENSION
    }
#endif
  }
#if GPM_EXTENSION
  relatedCU.numGeoDirCand = (int)m_mergeItemList.getGpmListSize();
  for (int idx = 0; idx < (int)m_mergeItemList.getGpmListSize(); idx++)
  {
    auto mergeItem = m_mergeItemList.getMergeItemInGpmList(idx);
    relatedCU.geoDirCandList[idx] = mergeItem->gpmMrgInfo.splitDir;
  }
#endif
#if ENABLE_OBMC
  m_pcInterSearch->m_obmcSLmode = 0;
#endif
  pu->cu->geoFlag = false;
}

template <size_t N>
bool EncCu::prepareGpmComboList(const MergeCtx& mergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPass,
  GeoComboCostList& comboList, PelUnitBufVector<N>& geoBuffer, PredictionUnit* pu
#if GPM_EXTENSION
  , GeoComboCostList& comboListMmvd
  , PelUnitBuf geoMMVDBuf[GEO_MAX_NUM_UNI_CANDS][GPM_EXT_MMVD_MAX_REFINE_NUM]
  , CodedCUInfo& relatedCU
  , uint8_t geoIntraMPMList[GEO_NUM_PARTITION_MODE][2][GEO_MAX_NUM_INTRA_CANDS]
  , int8_t* intraRDOBufIdx
  , PelUnitBufVector<GEO_NUM_INTRA_RDO_BUFFER>& geoIntraBuffer
  , const AffineMergeCtx& affMergeCtx
#endif
  )
{
#if !GPM_EXTENSION
#if GDR_ENABLED
  CodingStructure &cs = *pu->cs;
  const bool isEncodeGdrClean = cs.sps->getGDREnabledFlag() && cs.pcv->isEncoder 
    && ((cs.picture->gdrParam.inGdrInterval && cs.isClean(pu->Y().topRight(), ChannelType::LUMA))
      || (cs.picture->gdrParam.verBoundary == -1));
#endif
#endif

#if MULTI_HYP_PRED
  pu->addHypData.clear();
  pu->numAddHyps = 0;
  pu->numSignalledHyps = 0;
#endif

#if GPM_BASE_CHANGE
#if JVET_AJ0107_GPM_SHAPE_ADAPT
  int whIdx = pu->cs->sps->getUseGeoShapeAdapt() ? Clip3(0, GEO_NUM_CU_SHAPES - 1, floorLog2(pu->lwidth()) - floorLog2(pu->lheight()) + GEO_SQUARE_IDX) : GEO_SQUARE_IDX;
#endif

#if GPM_EXTENSION
  std::array<bool, GEO_MAX_NUM_UNI_CANDS> refinePossible;
  refinePossible.fill(false);
#if MULTI_PASS_DMVR
  m_pcInterSearch->setBdmvrSubPuMvBuf(m_mvBufBDMVR4GPM[0], m_mvBufBDMVR4GPM[1]);
#endif
  const bool evalGpmIntra = PU::gpmIntraAvail(*pu);
  const uint8_t maxNumGpmAffCand = pu->cs->sps->getMaxNumGpmAffCand();
#endif

  const TempCtx ctxStart(m_ctxPool, m_CABACEstimator->getCtx());

  const double sqrtLambdaFracBits = sqrtLambdaForFirstPass;

  double geoModeCost[GEO_NUM_PARTITION_MODE] = { 0 };
  double geoMergeIdxCost[GEO_MAX_NUM_UNI_CANDS] = { 0 };

  for (int idx = 0; idx < GEO_NUM_PARTITION_MODE; idx++)
  {
    uint64_t fracBits = m_CABACEstimator->geo_mode_est(ctxStart, idx);
    geoModeCost[idx] = (double)fracBits * sqrtLambdaFracBits;
  }

  int numGeoCand = pu->cs->sps->getMaxNumGeoCand();

  for (int idx = 0; idx < numGeoCand; idx++)
  {
    uint64_t fracBits = m_CABACEstimator->geo_mergeIdx_est(ctxStart, idx, numGeoCand);
    geoMergeIdxCost[idx] = (double)fracBits * sqrtLambdaFracBits;
  }

#if GPM_EXTENSION
  double geoAffMergeIdxCost[GEO_MAX_NUM_UNI_AFF_CANDS] = { 0 };
  double geoAffineFlagCost[2] = { 0 };

  if (PU::isAffineGPMValid(*pu))
  {
    int  affGPMFlagCtxOffset = DeriveCtx::CtxAffineFlag(*(pu->cu));

    for (int idx = 0; idx < 2; idx++)
    {
      uint64_t fracBits = m_CABACEstimator->geo_affFlag_est(ctxStart, idx, affGPMFlagCtxOffset);
      geoAffineFlagCost[idx] = (double)fracBits * sqrtLambdaFracBits;
    }

    for (int idx = 0; idx < maxNumGpmAffCand; idx++)
    {
      uint64_t fracBits = m_CABACEstimator->geo_mergeIdx_est(ctxStart, idx, maxNumGpmAffCand, 1);
      geoAffMergeIdxCost[idx] = (double)fracBits * sqrtLambdaFracBits;
    }
  }
#endif

#if GPM_EXTENSION
  const bool evalGpmMmvd = PU::gpmMmvdAvail(*pu);

  bool extMMVD = pu->cs->picHeader->getGPMMMVDTableFlag();

  double geoMMVDFlagCost[2] = { 0 };
  double geoMMVDIdxCost[GPM_EXT_MMVD_MAX_REFINE_NUM] = { 0 };

  if (evalGpmMmvd)
  {
    for (int idx = 0; idx < 2; idx++)
    {
      uint64_t fracBits = m_CABACEstimator->geo_mmvdFlag_est(ctxStart, idx);
      geoMMVDFlagCost[idx] = (double)fracBits * sqrtLambdaFracBits;
    }
    for (int idx = 0; idx < (extMMVD ? GPM_EXT_MMVD_MAX_REFINE_NUM : GPM_MMVD_MAX_REFINE_NUM); idx++)
    {
      uint64_t fractBits = m_CABACEstimator->geo_mmvdIdx_est(ctxStart, idx, extMMVD);
      geoMMVDIdxCost[idx] = (double)fractBits * sqrtLambdaFracBits;
    }
  }
#endif

#if GPM_EXTENSION
  double geoIntraFlag0Cost[2] = { 0 };
  double geoIntraIdxCost[GEO_MAX_NUM_INTRA_CANDS] = { 0 };

  if (evalGpmIntra)
  {
    for (int idx = 0; idx < 2; idx++)
    {
      uint64_t fracBits = m_CABACEstimator->geo_intraFlag_est(ctxStart, idx);
      geoIntraFlag0Cost[idx] = (double)fracBits * sqrtLambdaFracBits;
    }

    for (int idx = 0; idx < GEO_MAX_NUM_INTRA_CANDS; idx++)
    {
      uint64_t fracBits = m_CABACEstimator->geo_intraIdx_est(idx);
      geoIntraIdxCost[idx] = (double)fracBits * sqrtLambdaFracBits;
    }
  }
#endif

#if GPM_EXTENSION
  int numSATDCands = (m_fastGpmMmvdSearch && m_gpmSecondPass) ? 70 : 80;
  if (!m_gpmSecondPass && PU::isAffineGPMValid(*pu))
  {
    numSATDCands += (maxNumGpmAffCand + 1);
  }
#else
  int numSATDCands = 70;
#endif

  static_vector<int,    GEO_NUM_PARTITION_MODE> selGeoModeList;
  static_vector<double, GEO_NUM_PARTITION_MODE> selGeoModeRDList;

  static_vector<int, GEO_ENC_MAX_CAND_PER_PART> mergeCandList0[GEO_NUM_PARTITION_MODE];
  static_vector<int, GEO_ENC_MAX_CAND_PER_PART> mergeCandList1[GEO_NUM_PARTITION_MODE];
  static_vector<int, GEO_ENC_MAX_CAND_PER_PART> mmvdCandList0[GEO_NUM_PARTITION_MODE];
  static_vector<int, GEO_ENC_MAX_CAND_PER_PART> mmvdCandList1[GEO_NUM_PARTITION_MODE];

  static_vector<double, GEO_ENC_MAX_CAND_PER_PART> sadCostList0[GEO_NUM_PARTITION_MODE];
  static_vector<double, GEO_ENC_MAX_CAND_PER_PART> sadCostList1[GEO_NUM_PARTITION_MODE];

#if GPM_EXTENSION
  static_vector<uint8_t,    GEO_MAX_NUM_INTRA_CANDS> intraCandList0[GEO_NUM_PARTITION_MODE];
  static_vector<uint8_t,    GEO_MAX_NUM_INTRA_CANDS> intraCandList1[GEO_NUM_PARTITION_MODE];
  static_vector<double, GEO_MAX_NUM_INTRA_CANDS> intraSadCostList0[GEO_NUM_PARTITION_MODE];
  static_vector<double, GEO_MAX_NUM_INTRA_CANDS> intraSadCostList1[GEO_NUM_PARTITION_MODE];
#endif

  static_vector<int, GEO_MAX_TRY_WEIGHTED_SAD> geoSplitDirList;
  static_vector<int, GEO_MAX_TRY_WEIGHTED_SAD> geoMergeCand0;
  static_vector<int, GEO_MAX_TRY_WEIGHTED_SAD> geoMergeCand1;
#if GPM_EXTENSION
  static_vector<int, GEO_MAX_TRY_WEIGHTED_SAD> geoMmvdCand0;
  static_vector<int, GEO_MAX_TRY_WEIGHTED_SAD> geoMmvdCand1;

  static_vector<double, GEO_MAX_TRY_WEIGHTED_SAD> geoSADCostListMmvd;
  static_vector<int, GEO_MAX_TRY_WEIGHTED_SAD> geoSplitDirListMmvd;
  static_vector<int, GEO_MAX_TRY_WEIGHTED_SAD> geoMergeCand0Mmvd;
  static_vector<int, GEO_MAX_TRY_WEIGHTED_SAD> geoMergeCand1Mmvd;
  static_vector<int, GEO_MAX_TRY_WEIGHTED_SAD> geoMmvdCand0Mmvd;
  static_vector<int, GEO_MAX_TRY_WEIGHTED_SAD> geoMmvdCand1Mmvd;
#endif
  static_vector<double, GEO_MAX_TRY_WEIGHTED_SAD> geoSADCostList;
#endif

  sqrtLambdaForFirstPass /= FRAC_BITS_SCALE;
#if !ENABLE_OBMC
#if GPM_EXTENSION
  PelUnitBufVector<GEO_MAX_ALL_INTER_UNI_CANDS> geoTempBuf(m_pelUnitBufPool);
#else
  PelUnitBufVector<MRG_MAX_NUM_CANDS> geoTempBuf(m_pelUnitBufPool);
#endif
#endif

#if !GPM_BASE_CHANGE
  const int bitsForPartitionIdx = floorLog2(GEO_NUM_PARTITION_MODE);
#endif
  uint8_t maxNumMergeCandidates = pu->cs->sps->getMaxNumGeoCand();
  DistParam distParam;
  DistParam distParamWholeBlk;
  // the third arguments to setDistParam is dummy and will be updated before being used
  m_pcRdCost->setDistParam(distParamWholeBlk, pu->cs->getOrgBuf().Y(), pu->cs->getOrgBuf().Y(), pu->cs->sps->getBitDepth(ChannelType::LUMA), COMPONENT_Y);
#if !GPM_EXTENSION
  Distortion bestWholeBlkSad = MAX_UINT64;
  double bestWholeBlkCost = MAX_DOUBLE;
#endif
#if GPM_EXTENSION
  double bestMrgCost = MAX_DOUBLE;
  double bestNormalMrgCost = MAX_DOUBLE;

  Distortion sadWholeBlk[GEO_MAX_ALL_INTER_UNI_CANDS];
#else
  Distortion sadWholeBlk[GEO_MAX_NUM_UNI_CANDS];
#endif

#if GPM_EXTENSION
  Distortion sadMMVDWholeBlk[GEO_MAX_NUM_UNI_CANDS][GPM_EXT_MMVD_MAX_REFINE_NUM];
  double mmvdMrgCost[GEO_MAX_NUM_UNI_CANDS][GPM_EXT_MMVD_MAX_REFINE_NUM];
#endif

  int        pocMrg[GEO_MAX_NUM_UNI_CANDS];
  Mv         mergeMv[GEO_MAX_NUM_UNI_CANDS];
  bool       isSkipThisCand[GEO_MAX_NUM_UNI_CANDS];

  for (int i = 0; i < maxNumMergeCandidates; i++)
  {
    isSkipThisCand[i] = false;
  }

#if CIIP_EXTENSION
  pu->ciipPDPC = false;
#endif

  for (uint8_t mergeCand = 0; mergeCand < maxNumMergeCandidates; mergeCand++)
  {
    geoBuffer.push_back(m_pelUnitBufPool.getPelUnitBuf(localUnitArea));
#if !ENABLE_OBMC
    geoTempBuf.push_back(m_pelUnitBufPool.getPelUnitBuf(localUnitArea));
#endif
    mergeCtx.setMergeInfo(*pu, mergeCand);
#if GPM_EXTENSION
#if MULTI_PASS_DMVR
    refinePossible[mergeCand] = PU::checkBDMVRCondition(*pu);
#endif
#endif
    const int  listIdx = mergeCtx.mvFieldNeighbours[mergeCand][0].refIdx == -1 ? 1 : 0;
    const auto refPicList = RefPicList(listIdx);
    const int  refIdx = mergeCtx.mvFieldNeighbours[mergeCand][listIdx].refIdx;

    pocMrg[mergeCand] = pu->cs->slice->getRefPic(refPicList, refIdx)->getPOC();
    mergeMv[mergeCand] = mergeCtx.mvFieldNeighbours[mergeCand][listIdx].mv;

    for (int i = 0; i < mergeCand; i++)
    {
      if (pocMrg[mergeCand] == pocMrg[i] && mergeMv[mergeCand] == mergeMv[i])
      {
        isSkipThisCand[mergeCand] = true;
        break;
      }
    }

#if !GPM_BASE_CHANGE
    PU::spanMotionInfo(*pu, mergeCtx);
#endif
    if (m_pcEncCfg->getMCTSEncConstraint() && (!(MCTSHelper::checkMvBufferForMCTSConstraint(*pu))))
    {
      return false;
    }
#if GPM_BASE_CHANGE

#if GPM_EXTENSION && MULTI_PASS_DMVR
    if (refinePossible[mergeCand])
    {
      pu->bdmvrRefine = true;
      PU::spanPuMv2DmvrBuffer(*pu, m_mvBufBDMVR4GPM[0], m_mvBufBDMVR4GPM[1]);
    }
#endif

    m_pcInterSearch->motionCompensation(*pu, *geoBuffer[mergeCand], REF_PIC_LIST_X, true, false, nullptr, false);
#else
    m_pcInterSearch->motionCompensation(*pu, *geoBuffer[mergeCand], REF_PIC_LIST_X);
#endif
#if GPM_EXTENSION && MULTI_PASS_DMVR
    if (pu->bdmvrRefine)
    {
      ::memcpy(m_mvBufEncBDOF4GPM[mergeCand], m_pcInterSearch->getBdofSubPuMvOffset(), sizeof(Mv) * BDOF_SUBPU_MAX_NUM);
    }
    pu->bdmvrRefine = false;
#endif
#if ENABLE_OBMC
    distParamWholeBlk.cur = geoBuffer[mergeCand]->Y();
#else
    geoTempBuf[mergeCand]->Y().copyFrom(geoBuffer[mergeCand]->Y());
    geoTempBuf[mergeCand]->Y().roundToOutputBitdepth(geoTempBuf[mergeCand]->Y(), pu->cs->slice->clpRng(COMPONENT_Y));
    distParamWholeBlk.cur = geoTempBuf[mergeCand]->Y();
#endif
    sadWholeBlk[mergeCand] = distParamWholeBlk.distFunc(distParamWholeBlk);
#if !GPM_EXTENSION
#if GDR_ENABLED
    bool allOk = (sadWholeBlk[mergeCand] < bestWholeBlkSad);
    if (isEncodeGdrClean)
    {
      bool isSolid = mergeCtx.mvSolid[mergeCand][listIdx];
      bool isValid = mergeCtx.mvValid[mergeCand][listIdx];
      allOk = allOk && isSolid && isValid;
    }
#endif
#if GDR_ENABLED
    if (allOk)
#else
    if (sadWholeBlk[mergeCand] < bestWholeBlkSad)
#endif
    {
      bestWholeBlkSad = sadWholeBlk[mergeCand];
#if GPM_BASE_CHANGE
      bestWholeBlkCost = (double)bestWholeBlkSad + geoMergeIdxCost[mergeCand];
#else
      int bitsCand = mergeCand + 1;
      bestWholeBlkCost = (double)bestWholeBlkSad + (double)bitsCand * sqrtLambdaForFirstPass;
#endif
    }
#endif
#if GPM_EXTENSION
    double curCost = sadWholeBlk[mergeCand] + geoMergeIdxCost[mergeCand];

    curCost += geoAffineFlagCost[0];
    curCost += geoIntraFlag0Cost[0];

    if (curCost < bestNormalMrgCost)
    {
      bestNormalMrgCost = curCost;
    }
    curCost += geoMMVDFlagCost[0];
    if (curCost < bestMrgCost)
    {
      bestMrgCost = curCost;
    }
#endif
  }

  bool allCandsAreSame = true;
  for (uint8_t mergeCand = 1; mergeCand < maxNumMergeCandidates; mergeCand++)
  {
    allCandsAreSame &= isSkipThisCand[mergeCand];
  }
  if (allCandsAreSame)
  {
    return false;
  }

#if GPM_EXTENSION
  PelUnitBufVector<1> bufferBlendedInOrg(m_pelUnitBufPool);
  bufferBlendedInOrg.push_back(m_pelUnitBufPool.getPelUnitBuf(localUnitArea));
  const int numGpmInterCand = pu->cs->sps->getNumGpmInterCand();
  const bool hasReshape = pu->cs->slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag();

  int intraRDOBufCnt = 0;
  Distortion sadIntraWholeBlk[GEO_NUM_INTRA_RDO_BUFFER];
  PelUnitBufVector<GEO_NUM_INTRA_RDO_BUFFER> geoIntraTempBuf(m_pelUnitBufPool);

  if (evalGpmIntra)
  {
#if DIMD
    IntraPrediction::deriveDimdMode(pu->cs->picture->getRecoBuf(pu->Y()), pu->Y(), *pu->cu);
    int dimdMode = pu->cu->dimdInfo.dimdModes[0];
#endif
#if TIMD
    int timdMode = pu->cs->sps->getUseTimd() ? m_pcIntraSearch->deriveTimdMode(pu->cs->picture->getRecoBuf(pu->Y()), pu->Y(), *pu->cu) : -1;
#endif
    for (int splitDir = 0; splitDir < GEO_NUM_PARTITION_MODE; splitDir++)
    {
#if JVET_AJ0107_GPM_SHAPE_ADAPT
      int mapSplitDir = g_gpmSplitDir[whIdx][splitDir];
#endif
      for (int partIdx = 0; partIdx < 2; partIdx++)
      {
        PU::getGeoIntraMPMs(*pu, geoIntraMPMList[splitDir][partIdx]
#if JVET_AJ0107_GPM_SHAPE_ADAPT
          , mapSplitDir, g_geoTmShape[partIdx][g_geoParams[mapSplitDir].angleIdx]
#else
          , splitDir, g_geoTmShape[partIdx][g_geoParams[splitDir].angleIdx]
#endif
#if DIMD
          , dimdMode
#endif
#if TIMD
          , timdMode
#endif
        );
        for (int intraIdx = 0; intraIdx < GEO_MAX_NUM_INTRA_CANDS; intraIdx++)
        {
          uint8_t intraPred = geoIntraMPMList[splitDir][partIdx][intraIdx];

          if (intraRDOBufIdx[intraPred] == -1)
          {
            uint8_t intraCand = intraRDOBufCnt++;

            CHECKD(intraCand >= GEO_NUM_INTRA_RDO_BUFFER, "Geo Intra buffer overflow");
            geoIntraBuffer.push_back(m_pelUnitBufPool.getPelUnitBuf(localUnitArea));

            intraRDOBufIdx[intraPred] = intraCand;
            pu->intraDir[ChannelType::LUMA] = intraPred;

            pu->gpmIntraFlag = true;
            m_pcIntraSearch->initIntraPatternChType(*pu->cu, pu->Y());
            m_pcIntraSearch->predIntraAng(COMPONENT_Y, geoIntraBuffer[intraCand]->Y(), *pu);
            pu->gpmIntraFlag = false;
          }
        }
      }
    }

    if (hasReshape)
    {
      for (int intraCand = 0; intraCand < intraRDOBufCnt; intraCand++)
      {
        geoIntraTempBuf.push_back(m_pelUnitBufPool.getPelUnitBuf(localUnitArea));

        geoIntraTempBuf[intraCand]->copyFrom(*geoIntraBuffer[intraCand], true);
        geoIntraTempBuf[intraCand]->Y().rspSignal(m_pcReshape->getInvLUT());

        distParamWholeBlk.cur.buf = geoIntraTempBuf[intraCand]->Y().buf;
        distParamWholeBlk.cur.stride = geoIntraTempBuf[intraCand]->Y().stride;
        sadIntraWholeBlk[intraCand] = distParamWholeBlk.distFunc(distParamWholeBlk);
      }
    }
    else
    {
      for (int intraCand = 0; intraCand < intraRDOBufCnt; intraCand++)
      {
        distParamWholeBlk.cur.buf = geoIntraBuffer[intraCand]->Y().buf;
        distParamWholeBlk.cur.stride = geoIntraBuffer[intraCand]->Y().stride;
        sadIntraWholeBlk[intraCand] = distParamWholeBlk.distFunc(distParamWholeBlk);
      }
    }
  }
#endif

#if GPM_EXTENSION
  for (uint8_t mergeCand = 0; mergeCand < maxNumGpmAffCand; mergeCand++)
  {
    geoBuffer.push_back(m_pelUnitBufPool.getPelUnitBuf(localUnitArea));
#if !ENABLE_OBMC
    geoTempBuf.push_back(m_pelUnitBufPool.getPelUnitBuf(localUnitArea));
#endif
    affMergeCtx.setAffMergeInfo(*pu, mergeCand);

    if (m_pcEncCfg->getMCTSEncConstraint() && (!(MCTSHelper::checkMvBufferForMCTSConstraint(*pu))))
    {
      pu->cu->affine = false;
      return false;
    }
#if ENABLE_OBMC
    pu->cu->obmcFlag = true;
#endif
    const int bufIdx = mergeCand + maxNumMergeCandidates;

    m_pcInterSearch->motionCompensation(*pu, *geoBuffer[bufIdx], REF_PIC_LIST_X, true, false, nullptr, false);
#if ENABLE_OBMC
    distParamWholeBlk.cur = geoBuffer[bufIdx]->Y();
#else
    geoTempBuf[bufIdx]->Y().copyFrom(geoBuffer[bufIdx]->Y());
    geoTempBuf[bufIdx]->Y().roundToOutputBitdepth(geoTempBuf[bufIdx]->Y(), pu->cs->slice->clpRng(COMPONENT_Y));
    distParamWholeBlk.cur = geoTempBuf[bufIdx]->Y();
#endif
    sadWholeBlk[bufIdx] = distParamWholeBlk.distFunc(distParamWholeBlk);
    pu->cu->affine = false;

#if GPM_EXTENSION
    double curCost = sadWholeBlk[bufIdx] + geoAffMergeIdxCost[mergeCand];
    curCost += geoAffineFlagCost[1];
    if (curCost < bestNormalMrgCost)
    {
      bestNormalMrgCost = curCost;
    }
    curCost += geoMMVDFlagCost[0];
    if (curCost < bestMrgCost)
    {
      bestMrgCost = curCost;
    }
#endif
  }
#endif

  const int wIdx = floorLog2(pu->lwidth()) - GEO_MIN_CU_LOG2;
  const int hIdx = floorLog2(pu->lheight()) - GEO_MIN_CU_LOG2;

  for (int splitDir = 0; splitDir < GEO_NUM_PARTITION_MODE; splitDir++)
  {
#if JVET_AJ0107_GPM_SHAPE_ADAPT
    int mapSplitDir = g_gpmSplitDir[whIdx][splitDir];
#endif
    int maskStride = 0, maskStride2 = 0;
    int stepX = 1;
#if GPM_BASE_CHANGE
    Pel* sadMask = nullptr;
#if JVET_AJ0107_GPM_SHAPE_ADAPT
    deriveSadMask(mapSplitDir, pu->lwidth(), wIdx, hIdx, maskStride, maskStride2, stepX, sadMask);
#else
    deriveSadMask(splitDir, pu->lwidth(), wIdx, hIdx, maskStride, maskStride2, stepX, sadMask);
#endif
#else
    Pel    *sadMask;
    int16_t angle = g_geoParams[splitDir].angleIdx;
    if (g_angle2mirror[angle] == 2)
    {
      maskStride = -GEO_WEIGHT_MASK_SIZE;
      maskStride2 = -(int)pu->lwidth();
      sadMask = &g_globalGeoEncSADmask[g_angle2mask[g_geoParams[splitDir].angleIdx]]
        [(GEO_WEIGHT_MASK_SIZE - 1 - g_weightOffset[splitDir][hIdx][wIdx][1])
        * GEO_WEIGHT_MASK_SIZE
        + g_weightOffset[splitDir][hIdx][wIdx][0]];
    }
    else if (g_angle2mirror[angle] == 1)
    {
      stepX = -1;
      maskStride2 = pu->lwidth();
      maskStride = GEO_WEIGHT_MASK_SIZE;
      sadMask = &g_globalGeoEncSADmask[g_angle2mask[g_geoParams[splitDir].angleIdx]]
        [g_weightOffset[splitDir][hIdx][wIdx][1] * GEO_WEIGHT_MASK_SIZE
        + (GEO_WEIGHT_MASK_SIZE - 1 - g_weightOffset[splitDir][hIdx][wIdx][0])];
    }
    else
    {
      maskStride = GEO_WEIGHT_MASK_SIZE;
      maskStride2 = -(int)pu->lwidth();
      sadMask = &g_globalGeoEncSADmask[g_angle2mask[g_geoParams[splitDir].angleIdx]]
        [g_weightOffset[splitDir][hIdx][wIdx][1] * GEO_WEIGHT_MASK_SIZE
        + g_weightOffset[splitDir][hIdx][wIdx][0]];
    }
#endif

#if GPM_EXTENSION
    for (uint8_t mergeCand = 0; mergeCand < (maxNumMergeCandidates + maxNumGpmAffCand); mergeCand++)
#else
    for (uint8_t mergeCand = 0; mergeCand < maxNumMergeCandidates; mergeCand++)
#endif
    {
      m_pcRdCost->setDistParam(distParam, pu->cs->getOrgBuf().Y(),
#if ENABLE_OBMC
        geoBuffer[mergeCand]->Y().buf, geoBuffer[mergeCand]->Y().stride,
#else
        geoTempBuf[mergeCand]->Y().buf, geoTempBuf[mergeCand]->Y().stride,
#endif
        sadMask, maskStride, stepX, maskStride2,
        pu->cs->sps->getBitDepth(ChannelType::LUMA), COMPONENT_Y);
      const Distortion sadLarge = distParam.distFunc(distParam);
      const Distortion sadSmall = sadWholeBlk[mergeCand] - sadLarge;

#if !GPM_BASE_CHANGE
      const int bitsCand = mergeCand + 1;
#endif

#if GPM_BASE_CHANGE
      double costBit = 0;
#if GPM_EXTENSION
      if (mergeCand >= maxNumMergeCandidates)
      {
        costBit += geoMMVDFlagCost[0];
        costBit += geoAffineFlagCost[1];
        costBit += geoAffMergeIdxCost[mergeCand - maxNumMergeCandidates];
      }
      else
      {
        costBit += geoMMVDFlagCost[0];
        costBit += geoAffineFlagCost[0];
        costBit += geoIntraFlag0Cost[0];
#endif
        costBit += geoMergeIdxCost[mergeCand];
#if GPM_EXTENSION
      }
#endif
      const double cost0 = (double)sadLarge + costBit;
      const double cost1 = (double)sadSmall + costBit;
#else
      const double cost0 = (double)sadLarge + (double)bitsCand * sqrtLambdaForFirstPass;
      const double cost1 = (double)sadSmall + (double)bitsCand * sqrtLambdaForFirstPass;
#endif

#if GPM_BASE_CHANGE
      m_geoCostList.insert(splitDir, 0, mergeCand, 0, cost0);
      sortCandList(cost0, mergeCand, 0, sadCostList0[splitDir], mergeCandList0[splitDir], mmvdCandList0[splitDir], m_numCandPerPar);
#else
      m_geoCostList.insert(splitDir, 0, mergeCand, cost0);
#endif

#if GPM_BASE_CHANGE
      m_geoCostList.insert(splitDir, 1, mergeCand, 0, cost1);
      sortCandList(cost1, mergeCand, 0, sadCostList1[splitDir], mergeCandList1[splitDir], mmvdCandList1[splitDir], m_numCandPerPar);
#else
      m_geoCostList.insert(splitDir, 1, mergeCand, cost1);
#endif

    }

#if GPM_EXTENSION
    if (evalGpmIntra)
    {
      for (uint8_t intraIdx = 0; intraIdx < GEO_MAX_NUM_INTRA_CANDS; intraIdx++)
      {
        uint8_t intraPred = intraRDOBufIdx[geoIntraMPMList[splitDir][0][intraIdx]];

        m_pcRdCost->setDistParam(distParam, pu->cs->getOrgBuf().Y(), hasReshape ? geoIntraTempBuf[intraPred]->Y().buf : geoIntraBuffer[intraPred]->Y().buf, hasReshape ? geoIntraTempBuf[intraPred]->Y().stride : geoIntraBuffer[intraPred]->Y().stride,
          sadMask, maskStride, stepX, maskStride2,
          pu->cs->sps->getBitDepth(ChannelType::LUMA), COMPONENT_Y);

        double costBit = geoIntraIdxCost[intraIdx] + geoIntraFlag0Cost[1];
        costBit += geoMMVDFlagCost[0];
        costBit += geoAffineFlagCost[0];

        Distortion sadLarge = distParam.distFunc(distParam);
        const double cost0 = (double)sadLarge + costBit;
        m_geoCostList.insert(splitDir, 0, intraIdx + numGpmInterCand, 0, cost0);
        sortIntraCandList(cost0, (uint8_t)(intraIdx + numGpmInterCand), intraSadCostList0[splitDir], intraCandList0[splitDir]);

        Distortion sadSmall = 0;
        if (intraPred != intraRDOBufIdx[geoIntraMPMList[splitDir][1][intraIdx]])
        {
          intraPred = intraRDOBufIdx[geoIntraMPMList[splitDir][1][intraIdx]];

          m_pcRdCost->setDistParam(distParam, pu->cs->getOrgBuf().Y(), hasReshape ? geoIntraTempBuf[intraPred]->Y().buf : geoIntraBuffer[intraPred]->Y().buf, hasReshape ? geoIntraTempBuf[intraPred]->Y().stride : geoIntraBuffer[intraPred]->Y().stride, sadMask, maskStride, stepX, maskStride2,
            pu->cs->sps->getBitDepth(ChannelType::LUMA), COMPONENT_Y);
          sadLarge = distParam.distFunc(distParam);
        }
        sadSmall = sadIntraWholeBlk[intraPred] - sadLarge;
        const double cost1 = (double)sadSmall + costBit;
        m_geoCostList.insert(splitDir, 1, intraIdx + numGpmInterCand, 0, cost1);
        sortIntraCandList(cost1, (uint8_t)(intraIdx + numGpmInterCand), intraSadCostList1[splitDir], intraCandList1[splitDir]);
      }
    }
#endif
#if GPM_BASE_CHANGE
    updateCandList(splitDir, (sadCostList0[splitDir][0] + sadCostList1[splitDir][0]), selGeoModeList, selGeoModeRDList, GEO_NUM_PARTITION_MODE);
#endif
  }

#if GPM_BASE_CHANGE
  for (int splitDir = 0; splitDir < GEO_NUM_PARTITION_MODE; splitDir++)
  {
    int numInterCandPart0 = std::min(m_numCandPerPar, (int)mergeCandList0[splitDir].size());
    int numInterCandPart1 = std::min(m_numCandPerPar, (int)mergeCandList1[splitDir].size());

    int numCandPart0 = numInterCandPart0;
    int numCandPart1 = numInterCandPart1;

#if GPM_EXTENSION
    numCandPart0 += (int)intraCandList0[splitDir].size();
    numCandPart1 += (int)intraCandList1[splitDir].size();
#endif

    for (int candIdx0 = 0; candIdx0 < numCandPart0; candIdx0++)
    {
      for (int candIdx1 = 0; candIdx1 < numCandPart1; candIdx1++)
      {
#if GPM_EXTENSION
        bool isIntra0 = (candIdx0 >= numInterCandPart0);
        bool isIntra1 = (candIdx1 >= numInterCandPart1);

        if (isIntra0 && isIntra1)
        {
          continue;
        }

        int mergeCand0 = isIntra0 ? intraCandList0[splitDir][candIdx0 - numInterCandPart0] : mergeCandList0[splitDir][candIdx0];
        int mergeCand1 = isIntra1 ? intraCandList1[splitDir][candIdx1 - numInterCandPart1] : mergeCandList1[splitDir][candIdx1];
#else
        int mergeCand0 = mergeCandList0[splitDir][candIdx0];
        int mergeCand1 = mergeCandList1[splitDir][candIdx1];
#endif

        if (mergeCand0 == mergeCand1)
        {
          continue;
        }

        double tempCost = m_geoCostList.getCost(splitDir, mergeCand0, 0, mergeCand1, 0);

#if !GPM_EXTENSION
        if (tempCost > bestWholeBlkCost) // to check
        {
          continue;
        }
#endif

        tempCost = tempCost + geoModeCost[splitDir];
        updateGeoMMVDCandList(tempCost, splitDir, mergeCand0, mergeCand1, 0, 0,
                              geoSADCostList, geoSplitDirList, geoMergeCand0, geoMergeCand1,
#if GPM_EXTENSION
                              geoMmvdCand0, geoMmvdCand1,
#endif
                              numSATDCands);
      }
    }
  }

  DistParam distParamSATD;
  const bool bUseHadamard = !pu->cs->slice->getDisableSATDForRD();
  m_pcRdCost->setDistParam(distParamSATD, pu->cs->getOrgBuf().Y(), pu->cs->getOrgBuf().Y(), pu->cs->sps->getBitDepth(ChannelType::LUMA), COMPONENT_Y, bUseHadamard);

#if GPM_EXTENSION
#if SPEEDUP_GPM_MMVD
  bool gradSkipGPM = false;
  const CPelBuf bufCurrArea = pu->cs->getOrgBuf().Y();
  int cuHeight = bufCurrArea.height;
  int cuWidth  = bufCurrArea.width;

  double horVal = 0;
  double verVal = 0;
  double dupVal = 0;
  double dowVal = 0;

  for (unsigned j = 0; j < cuWidth - 1; j++)
  {
    for (unsigned k = 0; k < cuHeight - 1; k++)
    {
      horVal += abs(bufCurrArea.at(j + 1, k)     - bufCurrArea.at(j, k));
      verVal += abs(bufCurrArea.at(j, k + 1)     - bufCurrArea.at(j, k));
      dowVal += abs(bufCurrArea.at(j + 1, k)     - bufCurrArea.at(j, k + 1));
      dupVal += abs(bufCurrArea.at(j + 1, k + 1) - bufCurrArea.at(j, k));
    }
  }

  double maxGrad = std::max({ horVal, verVal, dowVal, dupVal });
  double minGrad = std::min({ horVal, verVal, dowVal, dupVal });
  gradSkipGPM = (maxGrad - minGrad) <= 0.25 * minGrad ? true : false;
  bool skipGPMMMVD = evalGpmMmvd ? false : true;
  skipGPMMMVD |= gradSkipGPM;
#else
  bool skipGPMMMVD = evalGpmMmvd ? false : true;
#endif

#if GPM_EXTENSION
  bool isBaseMergeCandIncluded[GEO_MAX_ALL_INTER_UNI_CANDS] = { 0 };
#else
  bool isBaseMergeCandIncluded[GEO_MAX_NUM_UNI_CANDS] = { 0 };
#endif
  bool isGPMModeIncludedForMMVD[GEO_NUM_PARTITION_MODE] = { 0 };

  if (!skipGPMMMVD)
  {
    skipGPMMMVD = (selGeoModeRDList[0] > (bestNormalMrgCost * 1.1));
  }

  if (!skipGPMMMVD)
  {
    const bool simpleMMVD = (m_pcEncCfg->getIntraPeriod() == -1);

#if GPM_MMVD_SAD_USE_SHORT_TAP
    m_pcInterSearch->m_encEvalGpmMmvd = true;
#endif

    if (m_gpmSecondPass)
    {
      for (int i = 0; i < relatedCU.numGeoDirCand; i++)
      {
        isGPMModeIncludedForMMVD[relatedCU.geoDirCandList[i]] = true;
#if GPM_EXTENSION
        std::memset(isBaseMergeCandIncluded, true, GEO_MAX_ALL_INTER_UNI_CANDS * sizeof(bool));
#else
        std::memset(isBaseMergeCandIncluded, true, GEO_MAX_NUM_UNI_CANDS * sizeof(bool));
#endif
      }
    }
    else
    {
      const uint8_t baseCandToAlwaysInclude = std::min( BASE_CAND_ENC_TO_EVAL, maxNumMergeCandidates );
      std::memset(isBaseMergeCandIncluded, true, baseCandToAlwaysInclude * sizeof(bool));

      double dirCostThresh = (selGeoModeRDList[0] * 1.2);
      isGPMModeIncludedForMMVD[selGeoModeList[0]] = true;
      isBaseMergeCandIncluded[mergeCandList0[selGeoModeList[0]][0]] = true;
      isBaseMergeCandIncluded[mergeCandList1[selGeoModeList[0]][0]] = true;

      for (int i = 1; i < m_maxNumGpmDir4MMVD; i++)
      {
        if (selGeoModeRDList[i] > dirCostThresh)
        {
          break;
        }
        else
        {
          isGPMModeIncludedForMMVD[selGeoModeList[i]] = true;
          isBaseMergeCandIncluded[mergeCandList0[selGeoModeList[i]][0]] = true;
          isBaseMergeCandIncluded[mergeCandList1[selGeoModeList[i]][0]] = true;
        }
      }
    }

#if !ENABLE_OBMC
    PelUnitBuf geoMMVDTempBuf[GEO_MAX_NUM_UNI_CANDS][GPM_EXT_MMVD_MAX_REFINE_NUM];
#endif

    for (uint8_t mergeCand = 0; mergeCand < maxNumMergeCandidates; mergeCand++)
    {
      if (isSkipThisCand[mergeCand])
      {
        continue;
      }
      if (!isBaseMergeCandIncluded[mergeCand])
      {
        continue;
      }

      for (uint8_t mmvdCand = 0; mmvdCand < (extMMVD ? GPM_EXT_MMVD_MAX_REFINE_NUM : GPM_MMVD_MAX_REFINE_NUM); mmvdCand++)
      {
        if (simpleMMVD)
        {
          int mmvdStep = (extMMVD ? (mmvdCand >> 3) : (mmvdCand >> 2));
          if (mmvdStep >= 5 && (!m_fastGpmMmvdSearch || (m_fastGpmMmvdSearch && !m_gpmSecondPass)))
          {
            continue;
          }
        }

        geoMMVDBuf[mergeCand][mmvdCand] = m_acGeoMMVDBuffer[mergeCand][mmvdCand].getBuf(localUnitArea);

        mergeCtx.setGeoMmvdMergeInfo(*pu, mergeCand, mmvdCand);

        if (m_pcEncCfg->getMCTSEncConstraint() && (!(MCTSHelper::checkMvBufferForMCTSConstraint(*pu))))
        {
#if GPM_MMVD_SAD_USE_SHORT_TAP
          m_pcInterSearch->m_encEvalGpmMmvd = false;
#endif
          return false;
        }

        m_pcInterSearch->motionCompensation(*pu, geoMMVDBuf[mergeCand][mmvdCand], REF_PIC_LIST_X, true, false, nullptr, false);

#if ENABLE_OBMC
        distParamWholeBlk.cur = geoMMVDBuf[mergeCand][mmvdCand].Y();
#else
        geoMMVDTempBuf[mergeCand][mmvdCand] = m_acGeoMMVDTmpBuffer[mergeCand][mmvdCand].getBuf(localUnitArea);
        geoMMVDTempBuf[mergeCand][mmvdCand].Y().copyFrom(geoMMVDBuf[mergeCand][mmvdCand].Y());
        geoMMVDTempBuf[mergeCand][mmvdCand].Y().roundToOutputBitdepth(geoMMVDTempBuf[mergeCand][mmvdCand].Y(), pu->cs->slice->clpRng(COMPONENT_Y));
        distParamWholeBlk.cur = geoMMVDTempBuf[mergeCand][mmvdCand].Y();
#endif
        sadMMVDWholeBlk[mergeCand][mmvdCand] = distParamWholeBlk.distFunc(distParamWholeBlk);

        mmvdMrgCost[mergeCand][mmvdCand] = sadMMVDWholeBlk[mergeCand][mmvdCand] + geoMergeIdxCost[mergeCand] + geoMMVDFlagCost[1] + geoMMVDIdxCost[mmvdCand];
        if (mmvdMrgCost[mergeCand][mmvdCand] < bestMrgCost)
        {
          bestMrgCost = mmvdMrgCost[mergeCand][mmvdCand];
        }
      }
    }

    double mrgCostThres = (bestMrgCost * 3);

    for (int splitDir = 0; splitDir < GEO_NUM_PARTITION_MODE; splitDir++)
    {
      if (!isGPMModeIncludedForMMVD[splitDir])
      {
        continue;
      }

      int maskStride = 0, maskStride2 = 0;
      int stepX = 1;
      Pel* sadMask = nullptr;
#if JVET_AJ0107_GPM_SHAPE_ADAPT
      deriveSadMask(g_gpmSplitDir[whIdx][splitDir], pu->lwidth(), wIdx, hIdx, maskStride, maskStride2, stepX, sadMask);
#else
      deriveSadMask(splitDir, pu->lwidth(), wIdx, hIdx, maskStride, maskStride2, stepX, sadMask);
#endif

      for (uint8_t mergeCand = 0; mergeCand < maxNumMergeCandidates; mergeCand++)
      {
        if (isSkipThisCand[mergeCand])
        {
          continue;
        }
        if (!isBaseMergeCandIncluded[mergeCand])
        {
          continue;
        }

        for (uint8_t mmvdCand = 0; mmvdCand < (extMMVD ? GPM_EXT_MMVD_MAX_REFINE_NUM : GPM_MMVD_MAX_REFINE_NUM); mmvdCand++)
        {
          if (simpleMMVD)
          {
            int mmvdStep = (extMMVD ? (mmvdCand >> 3) : (mmvdCand >> 2));
            if (mmvdStep >= 5 && (!m_fastGpmMmvdSearch || (m_fastGpmMmvdSearch && !m_gpmSecondPass)))
            {
              continue;
            }
          }

          if (mmvdMrgCost[mergeCand][mmvdCand] > mrgCostThres)
          {
            continue;
          }

          m_pcRdCost->setDistParam(distParam, pu->cs->getOrgBuf().Y(),
#if ENABLE_OBMC
            geoMMVDBuf[mergeCand][mmvdCand].Y().buf, geoMMVDBuf[mergeCand][mmvdCand].Y().stride,
#else
            geoMMVDTempBuf[mergeCand][mmvdCand].Y().buf, geoMMVDTempBuf[mergeCand][mmvdCand].Y().stride,
#endif
            sadMask, maskStride, stepX, maskStride2,
            pu->cs->sps->getBitDepth(ChannelType::LUMA), COMPONENT_Y);
          const Distortion sadLarge = distParam.distFunc(distParam);

          const Distortion sadSmall = sadMMVDWholeBlk[mergeCand][mmvdCand] - sadLarge;

          double costBit = geoMMVDFlagCost[1] + geoMergeIdxCost[mergeCand] + geoMMVDIdxCost[mmvdCand];

          const double cost0 = (double)sadLarge + costBit;
          const double cost1 = (double)sadSmall + costBit;

          m_geoCostList.insert(splitDir, 0, mergeCand, (mmvdCand + 1), cost0);
          sortCandList(cost0, mergeCand, (mmvdCand + 1), sadCostList0[splitDir], mergeCandList0[splitDir], mmvdCandList0[splitDir], m_numCandPerPar);

          m_geoCostList.insert(splitDir, 1, mergeCand, (mmvdCand + 1), cost1);
          sortCandList(cost1, mergeCand, (mmvdCand + 1), sadCostList1[splitDir], mergeCandList1[splitDir], mmvdCandList1[splitDir], m_numCandPerPar);
        }
      }
    }

    for (int splitDir = 0; splitDir < GEO_NUM_PARTITION_MODE; splitDir++)
    {
#if GPM_EXTENSION
      int numCandMerge0 = std::min(m_numCandPerPar, (int)mergeCandList0[splitDir].size());
      int numCandIntra0 = (int)intraCandList0[splitDir].size();
      int numCandPart0 = numCandMerge0 + numCandIntra0;
      for (int candIdx0 = 0; candIdx0 < numCandPart0; candIdx0++)
      {
        int mergeCand0 = candIdx0 < numCandMerge0 ? mergeCandList0[splitDir][candIdx0] : intraCandList0[splitDir][candIdx0 - numCandMerge0];
        int mmvdCand0  = candIdx0 < numCandMerge0 ? mmvdCandList0[splitDir][candIdx0] : 0;

        int numCandMerge1 = std::min(m_numCandPerPar, (int)mergeCandList1[splitDir].size());
        int numCandIntra1 = candIdx0 < numCandMerge0 ? (int)intraCandList1[splitDir].size() : 0;
        int numCandPart1  = numCandMerge0 + numCandIntra1;

        for (int candIdx1 = 0; candIdx1 < numCandPart1; candIdx1++)
        {
          int mergeCand1 = candIdx1 < numCandMerge1 ? mergeCandList1[splitDir][candIdx1] : intraCandList1[splitDir][candIdx1 - numCandMerge1];
          int mmvdCand1  = candIdx1 < numCandMerge1 ? mmvdCandList1[splitDir][candIdx1] : 0;

#else
      int numCandPart0 = std::min(m_numCandPerPar, (int)mergeCandList0[splitDir].size());
      int numCandPart1 = std::min(m_numCandPerPar, (int)mergeCandList1[splitDir].size());
      for (int candIdx0 = 0; candIdx0 < numCandPart0; candIdx0++)
      {
        for (int candIdx1 = 0; candIdx1 < numCandPart1; candIdx1++)
        {
          int mergeCand0 = mergeCandList0[splitDir][candIdx0];
          int mergeCand1 = mergeCandList1[splitDir][candIdx1];
          int mmvdCand0 = mmvdCandList0[splitDir][candIdx0];
          int mmvdCand1 = mmvdCandList1[splitDir][candIdx1];
#endif

          if ((mmvdCand0 == 0) && (mmvdCand1 == 0))
          {
            continue;
          }
          if ((mmvdCand0 == mmvdCand1) && (mmvdCand0 > 0))
          {
            if (mergeCand0 == mergeCand1)
            {
              continue;
            }
          }

          double tempCost = m_geoCostList.getCost(splitDir, mergeCand0, mmvdCand0, mergeCand1, mmvdCand1);

          tempCost = tempCost + geoModeCost[splitDir];

          updateGeoMMVDCandList(tempCost, splitDir, mergeCand0, mergeCand1, mmvdCand0, mmvdCand1,
                               geoSADCostListMmvd, geoSplitDirListMmvd, geoMergeCand0Mmvd, geoMergeCand1Mmvd, geoMmvdCand0Mmvd, geoMmvdCand1Mmvd, numSATDCands);

        }
      }
    }

#if GPM_MMVD_SAD_USE_SHORT_TAP
    m_pcInterSearch->m_encEvalGpmMmvd = false;
#endif
  }
#endif

  comboList.list.clear();

  const int M = GEO_MAX_TRY_WEIGHTED_SAD;
  auto loadIntoComboList = [&](GeoComboCostList& combo, static_vector<double, M>& costList,
    static_vector<int, M>& splitDirList, static_vector<int, M>& mergeCand0List, static_vector<int, M>& mergeCand1List,
#if GPM_EXTENSION
    static_vector<int, M>& mmvdCand0List, static_vector<int, M>& mmvdCand1List,
#endif
    int numCand)
    {
      for (int candidateIdx = 0; candidateIdx < numCand; candidateIdx++)
      {
        int splitDir = splitDirList[candidateIdx];
        int mergeCand0 = mergeCand0List[candidateIdx];
        int mergeCand1 = mergeCand1List[candidateIdx];

        const MergeIdxPair mergeIdxPair = { (uint8_t)mergeCand0, (uint8_t)mergeCand1 };

#if GPM_EXTENSION
        int mmvdCand0 = mmvdCand0List[candidateIdx];
        int mmvdCand1 = mmvdCand1List[candidateIdx];

        combo.list.push_back(GeoMergeCombo(splitDir, mergeIdxPair, costList[candidateIdx], mmvdCand0, mmvdCand1
#if GPM_EXTENSION
          , (mmvdCand0 > 0 || mergeCand0 >= maxNumMergeCandidates) ? false : refinePossible[mergeCand0]
          , (mmvdCand1 > 0 || mergeCand1 >= maxNumMergeCandidates) ? false : refinePossible[mergeCand1]
#endif
            ));
#else
        combo.list.push_back(GeoMergeCombo(splitDir, mergeIdxPair, costList[candidateIdx]
#if GPM_EXTENSION
            , (mergeCand0 >= maxNumMergeCandidates) ? false : refinePossible[mergeCand0]
            , (mergeCand1 >= maxNumMergeCandidates) ? false : refinePossible[mergeCand1]
#endif
              ));
#endif
      }
    };

  int numCand2Compete = (int)geoSADCostList.size();

  loadIntoComboList(comboList, geoSADCostList, geoSplitDirList, geoMergeCand0, geoMergeCand1
#if GPM_EXTENSION
    , geoMmvdCand0, geoMmvdCand1
#endif
    , numCand2Compete
  );

  if (comboList.list.empty())
  {
    return false;
  }


#if GPM_EXTENSION
  comboListMmvd.list.clear();

  if (!skipGPMMMVD)
  {
    numCand2Compete = (int)geoSADCostListMmvd.size();
    loadIntoComboList(comboListMmvd, geoSADCostListMmvd, geoSplitDirListMmvd, geoMergeCand0Mmvd, geoMergeCand1Mmvd, geoMmvdCand0Mmvd, geoMmvdCand1Mmvd, numCand2Compete);
  }
#endif

  return true;

#else
  comboList.list.clear();
  for (int geoMotionIdx = 0; geoMotionIdx < maxNumMergeCandidates * (maxNumMergeCandidates - 1); geoMotionIdx++)
  {
    const MergeIdxPair mergeIdxPair = m_geoModeTest[geoMotionIdx];

#if GDR_ENABLED
    if (isEncodeGdrClean)
    {
      if (!mergeCtx.mvSolid[mergeIdxPair[0]][0] || !mergeCtx.mvSolid[mergeIdxPair[0]][1] || !mergeCtx.mvSolid[mergeIdxPair[1]][0]
        || !mergeCtx.mvSolid[mergeIdxPair[1]][1] || !mergeCtx.mvValid[mergeIdxPair[0]][0] || !mergeCtx.mvValid[mergeIdxPair[0]][1]
        || !mergeCtx.mvValid[mergeIdxPair[1]][0] || !mergeCtx.mvValid[mergeIdxPair[1]][1])
      {
        // don't insert candidate into comboList so we don't have to test for cleanliness later
        continue;
      }
    }
#endif

    for (int splitDir = 0; splitDir < GEO_NUM_PARTITION_MODE; splitDir++)
    {
      double tempCost = m_geoCostList.getCost(splitDir, mergeIdxPair);

      if (tempCost > bestWholeBlkCost)
      {
        continue;
      }

      tempCost = tempCost + (double)bitsForPartitionIdx * sqrtLambdaForFirstPass;
      comboList.list.push_back(GeoMergeCombo(splitDir, mergeIdxPair, tempCost));
    }
   }
  if (comboList.list.empty())
  {
    return false;
  }
  comboList.sortByCost();
  return true;
#endif
}

void EncCu::xCheckRDCostIBCMode(CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &partitioner, const EncTestMode& encTestMode
#if JVET_AA0070_RRIBC
                              , bool isSecondPass
#endif
)
{
  if (!CU::canUseIbc(tempCS->area))
  {
    // skip IBC mode for blocks larger than 64x64
    return;
  }
#if SKIP_IBC_BY_INTRATMP
  if (m_pcEncCfg->getIBCFastMethod() & IBC_FAST_METHOD_NONSCC && m_pcEncCfg->getIntraPeriod() == 1 && m_pcIntraSearch->m_bestIntratmpSATDCost != MAX_DOUBLE)
  {
    if (m_pcIntraSearch->m_bestIntratmpSATDCost > m_pcIntraSearch->m_bestIntraSATDCost * 1.2)
    {
      return;
    }
  }
#if INTRATMP_FAST
  CodedCUInfo &relatedCU = ((EncModeCtrlMTnoRQT *)m_modeCtrl)->getBlkInfo(partitioner.currArea());
  if (m_pcEncCfg->getIBCFastMethod() & IBC_FAST_METHOD_NONSCC && relatedCU.skipFracTmp)
  {
    return;
  }
#endif
#endif

#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_LIC
  m_bestModeUpdated = tempCS->useDbCost = bestCS->useDbCost = false;
#endif

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS || JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_LIC || JVET_AE0169_BIPREDICTIVE_IBC
  Distortion tempCost[1] = { 0 };
#endif
#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_LIC || JVET_AE0169_BIPREDICTIVE_IBC
  double curBestCost = bestCS->cost;
  bool searchedByHash[1] = {false};
  Distortion searchCost[2] = {0, 0};
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
#if JVET_AC0112_IBC_LIC
  m_pcInterSearch->m_storeBeforeLIC = false;
#endif
#endif
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  m_pcInterSearch->m_bestSrchCostIntBv.init(true);
#endif

#if JVET_AC0112_IBC_CIIP || JVET_AE0169_BIPREDICTIVE_IBC
  const UnitArea localUnitArea(tempCS->area.chromaFormat, Area(0, 0, tempCS->area.Y().width, tempCS->area.Y().height));
#endif
#if JVET_AC0112_IBC_CIIP
  PelUnitBufVector<IBC_CIIP_MAX_NUM_INTRA_CANDS> intraPredBuf(m_pelUnitBufPool);
  for (int i = 0; i < IBC_CIIP_MAX_NUM_INTRA_CANDS; i++)
  {
    intraPredBuf.push_back(m_pelUnitBufPool.getPelUnitBuf(localUnitArea));
  }
  bool skipSecondIbcCiipPass = false;
  Distortion intraCandCost[2] = {0, 0};
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
  bool skipSecondBiPass = false;
  int biIdxMax = tempCS->slice->getBiPredictionIBCFlag() ? 2 : 1;
  bool predCiip = false;
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
  m_pcInterSearch->resetBestBvpSADHADCost();
#endif

#if JVET_AC0112_IBC_LIC
  bool skipSecondLicPass = false;
  int licIdxMax = tempCS->slice->getSPS()->getUseIbcLic() && (tempCS->area.lx() > 0 || tempCS->area.ly() > 0) ? 2 : 1;
  if (tempCS->area.lwidth() * tempCS->area.lheight() < 32 || tempCS->area.lwidth() * tempCS->area.lheight() > 256)
  {
    licIdxMax = 1;
  }
#endif

#if JVET_AC0112_IBC_CIIP
  int ibcCiipLoopNum = (tempCS->sps->getUseIbcCiip() && tempCS->slice->getSliceType() == I_SLICE && (tempCS->area.lwidth() * tempCS->area.lheight() >= 32) && tempCS->area.lwidth() <= 32 && tempCS->area.lheight() <= 32 && (tempCS->area.lx() > 0 || tempCS->area.ly() > 0)) ? 2 : 1;
#endif
#if JVET_AA0070_RRIBC && (JVET_AC0112_IBC_CIIP || JVET_AE0169_BIPREDICTIVE_IBC)
  if(isSecondPass)
  {
    const CodedCUInfo& relatedCU = ((EncModeCtrlMTnoRQT *)m_modeCtrl)->getBlkInfo(partitioner.currArea());
    if (relatedCU.isRribcCoded)
    {
#if JVET_AC0112_IBC_CIIP
      ibcCiipLoopNum = 1;
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
      biIdxMax = 1;
#endif
    }  
  }
#endif

#if JVET_AE0169_BIPREDICTIVE_IBC
  for (int biIdx = 0; biIdx < biIdxMax; biIdx++)
  {
    if (biIdx == 1 && (skipSecondBiPass || m_pcInterSearch->getAmvpMergeValidCand() == 0))
    {
      continue;
    }
#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_LIC
    if (biIdx == 1)
    {
#if JVET_AC0112_IBC_CIIP
      ibcCiipLoopNum = 1;
#endif
#if JVET_AC0112_IBC_LIC
      licIdxMax = 1;
#endif
    }
#endif
#endif // for (int biIdx = 0; biIdx < biIdxMax; biIdx++)
#if JVET_AC0112_IBC_CIIP
  for (int ibcCiipIdx = 0; ibcCiipIdx < ibcCiipLoopNum; ibcCiipIdx++)
  {
    if (ibcCiipIdx == 1 && skipSecondIbcCiipPass)
    {
      continue;
    }
#if JVET_AC0112_IBC_LIC
    if (ibcCiipIdx > 0)
    {
      CodingUnit* preBestCu = bestCS->getCU(partitioner.chType);
      if (preBestCu && preBestCu->ibcLicFlag)
      {
        continue;
      }
      licIdxMax = 1;
    }
#endif
#endif // for (int ibcCiipIdx = 0; ibcCiipIdx < ibcCiipLoopNum; ibcCiipIdx++)
#if JVET_AC0112_IBC_LIC
  for (int licIdx = 0; licIdx < licIdxMax; licIdx++)
  {
    if (licIdx == 1 && skipSecondLicPass)
    {
      continue;
    }
#endif // for (int licIdx = 0; licIdx < licIdxMax; licIdx++)

  tempCS->initStructData(encTestMode.qp);

#if !(JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_LIC)
  m_bestModeUpdated = tempCS->useDbCost = bestCS->useDbCost = false;
#endif

  CodingUnit &cu = tempCS->addCU(CS::getArea(*tempCS, tempCS->area, partitioner.chType), partitioner.chType);

  partitioner.setCUData(cu);
  cu.slice       = tempCS->slice;
  cu.tileIdx     = tempCS->pps->getTileIdx(tempCS->area.lumaPos());
  cu.skip        = false;
  cu.predMode    = MODE_IBC;
  cu.chromaQpAdj = m_cuChromaQpOffsetIdxPlus1;
  cu.qp          = encTestMode.qp;
  cu.imv         = 0;
  cu.sbtInfo     = 0;
  cu.mmvdSkip    = false;
#if JVET_AC0112_IBC_LIC
  cu.ibcLicFlag = licIdx;
#endif
#if ENABLE_OBMC
#if INTRA_OBMC
  cu.obmcFlag = true;
#else
  cu.obmcFlag = false;
#endif
#endif

  CU::addPUs(cu);

  m_bestModeUpdated = tempCS->useDbCost = bestCS->useDbCost = false;

  PredictionUnit& pu               = *cu.firstPU;
  pu.mmvdMergeFlag    = false;
#if JVET_AG0098_AMVP_WITH_SBTMVP
  pu.amvpSbTmvpFlag = false;
#endif
#if JVET_AC0112_IBC_CIIP
  pu.ibcCiipFlag = ibcCiipIdx;
#endif
  pu.regularMergeFlag              = false;

#if JVET_AC0112_IBC_CIIP
#if JVET_AE0169_BIPREDICTIVE_IBC
  if (ibcCiipIdx > 0 && !predCiip)
#else
  if (ibcCiipIdx > 0)
#endif
  {
    int ibcCiipIntraList[IBC_CIIP_MAX_NUM_INTRA_CANDS] = {PLANAR_IDX, HOR_IDX};
#if TIMD
#if DIMD
    IntraPrediction::deriveDimdMode(tempCS->picture->getRecoBuf(tempCS->area.Y()), tempCS->area.Y(), cu);
#endif
    cu.timdInfo.modes[0] = m_pcIntraSearch->deriveTimdMode(tempCS->picture->getRecoBuf(cu.Y()), cu.Y(), cu);
    ibcCiipIntraList[0] = MAP131TO67(cu.timdInfo.modes[0]);
    ibcCiipIntraList[1] = cu.timdInfo.isBlended ? MAP131TO67(cu.timdInfo.modes[1]) : (DIA_IDX == ibcCiipIntraList[0] ? PLANAR_IDX : DIA_IDX);
#else
    ibcCiipIntraList[0] = PLANAR_IDX;
    ibcCiipIntraList[1] = DIA_IDX;
#endif
    m_pcIntraSearch->initIntraPatternChType(*pu.cu, pu.Y(), true);
    for (int i = 0; i < IBC_CIIP_MAX_NUM_INTRA_CANDS; i++)
    {
      pu.ibcCiipIntraIdx = i;
      pu.intraDir[ChannelType::LUMA] = ibcCiipIntraList[i];
      m_pcIntraSearch->initPredIntraParams(pu, pu.Y(), *pu.cs->sps);
      m_pcIntraSearch->predIntraAng(COMPONENT_Y, intraPredBuf[i]->Y(), pu);
      pu.interDir = 1;
      pu.refIdx[REF_PIC_LIST_0] = IBC_REF_IDX;
#if JVET_AA0070_RRIBC
      pu.cu->rribcFlipType = 0;
#endif
      m_pcInterSearch->predIBCSearch(cu, partitioner, m_ctuIbcSearchRangeX, m_ctuIbcSearchRangeY, m_ibcHashMap, tempCost, &intraPredBuf[i]->Y()
#if JVET_AA0070_RRIBC
                                   , isSecondPass
#endif
#if JVET_AC0112_IBC_LIC || JVET_AC0112_IBC_CIIP || JVET_AE0169_BIPREDICTIVE_IBC
                                   , nullptr
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && JVET_AC0112_IBC_CIIP
                                   , true
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && (JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_LIC)
                                   , std::numeric_limits<double>::max()
#endif
      );
      intraCandCost[i] = tempCost[0];
    }
    pu.ibcCiipIntraIdx = intraCandCost[0] <= intraCandCost[1] ? 0 : 1;
    tempCost[0] = intraCandCost[0] <= intraCandCost[1] ? intraCandCost[0] : intraCandCost[1];
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if (!CS::isDualITree(*tempCS))
#else
    if (!pu.cu->isSepTree())
#endif
    {
      pu.intraDir[ChannelType::CHROMA] = ibcCiipIntraList[pu.ibcCiipIntraIdx];
      m_pcIntraSearch->initIntraPatternChType(*pu.cu, pu.Cb());
      m_pcIntraSearch->predIntraAng(COMPONENT_Cb, intraPredBuf[pu.ibcCiipIntraIdx]->Cb(), pu);
      m_pcIntraSearch->initIntraPatternChType(*pu.cu, pu.Cr());
      m_pcIntraSearch->predIntraAng(COMPONENT_Cr, intraPredBuf[pu.ibcCiipIntraIdx]->Cr(), pu);
    }
#if JVET_AE0169_BIPREDICTIVE_IBC
    predCiip = true;
#endif
  }
#if JVET_AE0169_BIPREDICTIVE_IBC
  else if (ibcCiipIdx > 0)
  {
    pu.ibcCiipIntraIdx = intraCandCost[0] <= intraCandCost[1] ? 0 : 1;
    tempCost[0] = intraCandCost[0] <= intraCandCost[1] ? intraCandCost[0] : intraCandCost[1];
  }
#endif
#endif

  pu.intraDir[ChannelType::LUMA]   = DC_IDX;       // set intra pred for ibc block
  pu.intraDir[ChannelType::CHROMA] = PLANAR_IDX;   // set intra pred for ibc block
#if JVET_AE0169_BIPREDICTIVE_IBC
  pu.interDir               = biIdx == 1 ? 3 : 1;
#else
  pu.interDir               = 1;             // use list 0 for IBC mode
#endif
  pu.refIdx[REF_PIC_LIST_0] = IBC_REF_IDX;   // last idx in the list
#if JVET_AE0169_BIPREDICTIVE_IBC
  pu.refIdx[REF_PIC_LIST_1] = (pu.interDir == 3) ? IBC_REF_IDX : -1;
#endif

#if JVET_AA0070_RRIBC
  pu.cu->rribcFlipType = 0;
#endif
  bool isValid = m_pcInterSearch->predIBCSearch(cu, partitioner, m_ctuIbcSearchRangeX, m_ctuIbcSearchRangeY, m_ibcHashMap
#if JVET_AC0112_IBC_LIC || JVET_AC0112_IBC_CIIP || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS || JVET_AE0169_BIPREDICTIVE_IBC
                                              , tempCost
#endif
#if JVET_AC0112_IBC_CIIP
                                              , pu.ibcCiipFlag ? &intraPredBuf[pu.ibcCiipIntraIdx]->Y() : nullptr
#endif
#if JVET_AA0070_RRIBC
                                              , isSecondPass
#endif
#if JVET_AC0112_IBC_LIC || JVET_AC0112_IBC_CIIP || JVET_AE0169_BIPREDICTIVE_IBC
#if JVET_AC0112_IBC_CIIP
                                              , pu.ibcCiipFlag ? nullptr : searchedByHash
#else
                                              , searchedByHash
#endif
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && JVET_AC0112_IBC_CIIP
                                              , false
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && (JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_LIC || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS)
                                              , 1.1 * m_pcIntraSearch->getBestIntraSADCost()
#endif
  );

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_LIC || JVET_AE0169_BIPREDICTIVE_IBC
  double dCost = (double)tempCost[0];
  if ((m_pcEncCfg->getIBCFastMethod() & IBC_FAST_METHOD_NONSCC) && (dCost > 1.1 * m_pcIntraSearch->getBestIntraSADCost()))
  {
#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_LIC || JVET_AE0169_BIPREDICTIVE_IBC
    continue;
#else
    return;
#endif
  }
#endif
#endif
#if JVET_AC0112_IBC_LIC
  if (licIdx == 0 && searchedByHash[0])
  {
    skipSecondLicPass = true;
  }
#endif
#if JVET_AC0112_IBC_CIIP
  if (ibcCiipIdx == 0 && searchedByHash[0])
  {
    skipSecondIbcCiipPass = true;
  }
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
  if (biIdx == 0 && searchedByHash[0])
  {
    skipSecondBiPass = true;
  }
#endif

  if (isValid)
  {
#if JVET_AC0112_IBC_LIC
#if JVET_AC0112_IBC_CIIP
#if JVET_AE0169_BIPREDICTIVE_IBC
    if (ibcCiipIdx == 0 && biIdx == 0)
#else
    if (ibcCiipIdx == 0)
#endif
    {
      searchCost[licIdx] = tempCost[0];
    }
#else
    searchCost[licIdx] = tempCost[0];
#endif
    if (licIdx > 0 && searchCost[0] > 0 && searchCost[1] > 1.05 * searchCost[0])
    {
      continue;
    }
#endif
#if JVET_AC0112_IBC_CIIP
#if JVET_AC0112_IBC_LIC
    if (licIdx == 0)
    {
      searchCost[ibcCiipIdx] = tempCost[0];
    }
#else
    searchCost[ibcCiipIdx] = tempCost[0];
#endif
    if (ibcCiipIdx > 0 && searchCost[0] > 0 && searchCost[1] > 1.2 * searchCost[0])
    {
      continue;
    }
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
    if (true
#if JVET_AC0112_IBC_CIIP
        && ibcCiipIdx == 0
#endif
#if JVET_AC0112_IBC_LIC
        && licIdx == 0
#endif
      )
    {
      searchCost[biIdx] = tempCost[0];
    }
    if (biIdx > 0 && searchCost[0] > 0 && searchCost[1] > 1.2 * searchCost[0])
    {
      continue;
    }
#endif

    PU::spanMotionInfo(pu);
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    const bool chroma = !CS::isDualITree(*tempCS);
#else
    const bool chroma = !pu.cu->isSepTree();
#endif
    //  MC
#if JVET_AE0169_BIPREDICTIVE_IBC
    m_pcInterSearch->motionCompensatePu(pu, REF_PIC_LIST_X, true, chroma);
#else
    m_pcInterSearch->motionCompensatePu(pu, REF_PIC_LIST_0, true, chroma);
#endif
#if INTRA_OBMC
#if JVET_AC0112_IBC_LIC
    m_pcInterSearch->writeLicParamToExternal(cu.ibcLicFlag && !InterPrediction::disallowIbcLIC(pu), pu.refIdx[0], pu.refIdx[1], true, chroma, cu.licScale, cu.licOffset);
#endif
    cu.isobmcMC = true;
    cu.obmcFlag = true;
    m_pcInterSearch->subBlockOBMC(*cu.firstPU, nullptr
#if JVET_AJ0161_OBMC_EXT_WITH_INTRA_PRED
                                , m_pcIntraSearch
#endif
                                , true, chroma);
    cu.isobmcMC = false;
#endif

#if JVET_AC0112_IBC_CIIP
    if (pu.ibcCiipFlag)
    {
      m_pcIntraSearch->geneWeightedPred( COMPONENT_Y, cu.cs->getPredBuf(pu).Y(), pu, cu.cs->getPredBuf(pu).Y(), intraPredBuf[pu.ibcCiipIntraIdx]->Y().buf, intraPredBuf[pu.ibcCiipIntraIdx]->Y().stride );
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      const bool chroma = !(CS::isDualITree(*tempCS));
#else
      const bool chroma = !pu.cu->isSepTree();
#endif
      if (chroma)
      {
        m_pcIntraSearch->geneWeightedPred( COMPONENT_Cb, cu.cs->getPredBuf(pu).Cb(), pu, cu.cs->getPredBuf(pu).Cb(), intraPredBuf[pu.ibcCiipIntraIdx]->Cb().buf, intraPredBuf[pu.ibcCiipIntraIdx]->Cb().stride );
        m_pcIntraSearch->geneWeightedPred( COMPONENT_Cr, cu.cs->getPredBuf(pu).Cr(), pu, cu.cs->getPredBuf(pu).Cr(), intraPredBuf[pu.ibcCiipIntraIdx]->Cr().buf, intraPredBuf[pu.ibcCiipIntraIdx]->Cr().stride );
      }
    }
#endif
    m_pcInterSearch->encodeResAndCalcRdInterCU(*tempCS, partitioner, false, true, chroma);
    if (tempCS->slice->getSPS()->getUseColorTrans())
    {
      bestCS->tmpColorSpaceCost       = tempCS->tmpColorSpaceCost;
      bestCS->firstColorSpaceSelected = tempCS->firstColorSpaceSelected;
    }

    xEncodeDontSplit(*tempCS, partitioner);

#if ENABLE_QPA_SUB_CTU
    xCheckDQP(*tempCS, partitioner);
#else
    // this if-check is redundant
    if (tempCS->pps->getUseDQP() && partitioner.currQgEnable())
    {
      xCheckDQP(*tempCS, partitioner);
    }
#endif
    xCheckChromaQPOffset(*tempCS, partitioner);

    tempCS->useDbCost = m_pcEncCfg->getUseEncDbOpt();
    if (m_bestModeUpdated)
    {
      xCalDebCost(*tempCS, partitioner);
    }

#if JVET_AE0169_BIPREDICTIVE_IBC
    if (biIdx == 0
#if JVET_AC0112_IBC_CIIP
        && ibcCiipIdx == 0
#endif
#if JVET_AC0112_IBC_LIC
        && licIdx == 0
#endif
      )
    {
#if JVET_AC0112_IBC_CIIP
      if (tempCS->cost > curBestCost * 1.1)
      {
        skipSecondIbcCiipPass = true;
      }
#endif
#if JVET_AC0112_IBC_LIC
      if (tempCS->cost > curBestCost * 1.4)
      {
        skipSecondLicPass = true;
      }
#endif
      if (tempCS->cost > curBestCost * 1.2)
      {
        skipSecondBiPass = true;
      }
    }
#else
#if JVET_AC0112_IBC_CIIP
    if (ibcCiipIdx == 0 && tempCS->cost > curBestCost * 1.1)
    {
      skipSecondIbcCiipPass = true;
    }
#endif
#if JVET_AC0112_IBC_LIC
    if (licIdx == 0 && tempCS->cost > curBestCost * 1.4)
    {
      skipSecondLicPass = true;
    }
#endif
#endif

#if JVET_AE0169_BIPREDICTIVE_IBC
    if (tempCS->cost < curBestCost * 1.2)
    {
      m_skipIbcMerge = false;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
      if (m_pcEncCfg->getIBCFastMethod() & IBC_FAST_METHOD_NONSCC)
      {
        if (cu.slice->getDisableSATDForRD())
        {
          m_pcInterSearch->setBestBvpSADHADCost(tempCost[0]);
        }
        else
        {
          DistParam distParam;
          const CPelBuf predBuf = pu.cs->getPredBuf(pu).Y();
          PelUnitBufVector<1> tempOrigBuf(m_pelUnitBufPool);
          if (tempCS->slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())
          {
            tempOrigBuf.push_back(m_pelUnitBufPool.getPelUnitBuf(localUnitArea));
            PelBuf& tmpLuma = tempOrigBuf[0]->Y();
            tmpLuma.copyFrom(tempCS->getOrgBuf().Y());
            tmpLuma.rspSignal(m_pcReshape->getFwdLUT());
            m_pcRdCost->setDistParam(distParam, tmpLuma, predBuf, tempCS->sps->getBitDepth(ChannelType::LUMA), COMPONENT_Y, true);
          }
          else
          {
            m_pcRdCost->setDistParam(distParam, tempCS->getOrgBuf().Y(), predBuf, tempCS->sps->getBitDepth(ChannelType::LUMA), COMPONENT_Y, true);
          }
          Distortion satd = distParam.distFunc(distParam);
#if JVET_AA0070_RRIBC
          const uint32_t bvType = pu.getBvType();
#else
          const uint32_t bvType = 0;
#endif
          const bool     zeroMvdCheckX = bvType == 2;
          const bool     zeroMvdCheckY = bvType == 1;
          const uint32_t addExtraBits  = 1 + bvType; // rrIBCType must be 0 when IBC bi-pred is used for the CU
          Distortion binCost = m_pcRdCost->getBvCost<true, true>(pu.mvd[0], pu.cu->imv, cu.cs->sps->getIBCFracFlag() ? 0 : 1
                                                               , zeroMvdCheckX, zeroMvdCheckY, addExtraBits
                                                               , pu.mvpIdx[0]);
          if (pu.interDir == 3
#if JVET_AC0112_IBC_LIC
              && !pu.cu->ibcLicFlag
#endif
#if JVET_AC0112_IBC_CIIP
              && !pu.ibcCiipFlag
#endif
#if JVET_AA0070_RRIBC
              && !pu.cu->rribcFlipType
#endif
            )
          {
            binCost += m_pcRdCost->getBvpMergeCost(pu.mergeIdx);
          }
          m_pcInterSearch->setBestBvpSADHADCost(satd + binCost);
        }
      }
#endif
    }
#endif

    DTRACE_MODE_COST(*tempCS, m_pcRdCost->getLambda());
    xCheckBestMode(tempCS, bestCS, partitioner, encTestMode);
    if (m_bestModeUpdated && bestCS->cost != MAX_DOUBLE)
    {
      xCalDebCost(*bestCS, partitioner);
    }
  }
  else
  {
    tempCS->dist         = 0;
    tempCS->fracBits     = 0;
    tempCS->cost         = MAX_DOUBLE;
    tempCS->costDbOffset = 0;
#if JVET_AC0112_IBC_CIIP
    if (ibcCiipIdx == 0)
    {
      break;
    }
#endif
  }
#if JVET_AC0112_IBC_LIC
  }
#endif
#if JVET_AC0112_IBC_CIIP
  }
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
  }
#endif
}

  // check ibc mode in encoder RD
  //////////////////////////////////////////////////////////////////////////////////////////////

void EncCu::xCheckRDCostInter( CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &partitioner, const EncTestMode& encTestMode )
{
  const EncType encType = dynamic_cast<EncLib*>(m_pcEncCfg)->getEncType();
  if (m_pcEncCfg->getDPF() && encType == ENC_PRE)
  {
    const int sizeCu = m_pcEncCfg->getCTUSize();
    const int sizeBlk = BLK_32;
    const int maxDepth = floorLog2(sizeCu / sizeBlk);
    if (partitioner.currDepth < maxDepth)
    {
      return;
    }
  }
#if ENABLE_OBMC
  double bestOBMCCost = MAX_DOUBLE;
#endif
#if AMVP_MERGE_MODE
  int maxBdmvrAmSearchLoop = 3;
  m_pcInterSearch->m_amvpOnlyCost = std::numeric_limits<Distortion>::max();
#if INTER_RM_SIZE_CONSTRAINTS
  if (!tempCS->slice->isInterB() || (tempCS->slice->getUseAmvpMergeMode() == false) || tempCS->slice->getCheckLDC()
#else
  if (!tempCS->slice->isInterB() || (tempCS->slice->getUseAmvpMergeMode() == false) || tempCS->slice->getCheckLDC() || (tempCS->area.lwidth() + tempCS->area.lheight() <= 12)
#endif
#if INTER_LIC
    || (tempCS->slice->getUseLIC() && (encTestMode.opts & ETO_LIC))
#endif
    )
  {
    maxBdmvrAmSearchLoop = 1;
  }

  for (int bdmvrAmSearchLoop = 0; bdmvrAmSearchLoop < maxBdmvrAmSearchLoop; bdmvrAmSearchLoop++)
  {
    bool bdmvrAmMergeNotValid = false;
#endif
#if INTER_LIC
    if (m_pcInterSearch->m_fastLicCtrl.skipRDCheckForLIC((encTestMode.opts & ETO_LIC) > 0, IMV_OFF, bestCS->cost, tempCS->area.Y().area()))
    {
      return;
    }
#endif
    m_pcInterSearch->setAffineModeSelected(false);
#if INTER_LIC
    m_pcInterSearch->setDoAffineLic(true);
#endif
    m_pcInterSearch->resetBufferedUniMotions();

#if AMVP_MERGE_MODE || INTER_LIC
    int bcwLoopNum = tempCS->slice->isInterB() && tempCS->sps->getUseBcw()
#else
    const int bcwLoopNum = tempCS->slice->isInterB() && tempCS->sps->getUseBcw()
#endif
                             && tempCS->area.lwidth() * tempCS->area.lheight() >= BCW_SIZE_CONSTRAINT
                           ? BCW_NUM
                           : 1;
#if INTER_LIC
    bool lic = encTestMode.opts & ETO_LIC;
    if (lic)
    {
      tempCS->initStructData(encTestMode.qp);

      CodingUnit &cu = tempCS->addCU(tempCS->area, partitioner.chType);

      partitioner.setCUData(cu);
      cu.slice       = tempCS->slice;
#if LIC_AMVP_SPEEDUP
      bool skipLicMEbyNeighbor = m_pcInterSearch->getSkipLicMEbyNeighbor(*tempCS);
      if (skipLicMEbyNeighbor)
      {
        tempCS->initStructData(encTestMode.qp);
        return;
      }
#endif
    }
#if !INTER_LIC || BCW_LIC_COMBO_OFF
    bcwLoopNum = lic ? 1 : bcwLoopNum;
#endif
#endif
#if AMVP_MERGE_MODE
    bcwLoopNum = (bdmvrAmSearchLoop > 0) ? 1 : bcwLoopNum;
#endif
    double curBestCost = bestCS->cost;
    double equBcwCost = MAX_DOUBLE;

    m_bestModeUpdated = false;
    tempCS->useDbCost = false;
    bestCS->useDbCost = false;
    for( int bcwLoopIdx = 0; bcwLoopIdx < bcwLoopNum; bcwLoopIdx++ )
    {
      if( m_pcEncCfg->getUseBcwFast() )
      {
        const auto blkCache = dynamic_cast<CacheBlkInfoCtrl *>(m_modeCtrl);

        if( blkCache )
        {
          const bool    isBestInter = blkCache->getInter(bestCS->area);
          const uint8_t bestBcwIdx  = blkCache->getBcwIdx(bestCS->area);

          if( isBestInter && g_BcwSearchOrder[bcwLoopIdx] != BCW_DEFAULT && g_BcwSearchOrder[bcwLoopIdx] != bestBcwIdx )
          {
            continue;
          }
        }
      }
      if( !tempCS->slice->getCheckLDC() )
      {
        if( bcwLoopIdx != 0 && bcwLoopIdx != 3 && bcwLoopIdx != 4 )
        {
          continue;
        }
      }
#if INTER_LIC
      if (m_pcEncCfg->getFastLicBcw() && lic && g_BcwSearchOrder[bcwLoopIdx] != BCW_DEFAULT)
      {
        continue;
      }
#endif
      tempCS->initStructData(encTestMode.qp);

      CodingUnit &cu = tempCS->addCU(tempCS->area, partitioner.chType);

      partitioner.setCUData(cu);
      cu.slice       = tempCS->slice;
      cu.tileIdx     = tempCS->pps->getTileIdx(tempCS->area.lumaPos());
      cu.skip        = false;
      cu.mmvdSkip    = false;
      cu.predMode    = MODE_INTER;
#if INTER_LIC
      cu.licFlag = lic;
#endif
      cu.chromaQpAdj = m_cuChromaQpOffsetIdxPlus1;
      cu.qp          = encTestMode.qp;
      CU::addPUs(cu);

      cu.bcwIdx       = g_BcwSearchOrder[bcwLoopIdx];
      uint8_t bcwIdx  = cu.bcwIdx;
      bool    testBcw = bcwIdx != BCW_DEFAULT;

#if ENABLE_OBMC && AFFINE_MC_ENHANCEMENT && !INTER_LIC
      if ((tempCS->area.lwidth() * tempCS->area.lheight() < 32)
          || tempCS->sps->getUseOBMC() == false)
      {
        cu.obmcFlag = false;
      }
#endif

#if GDR_ENABLED
      const bool isEncodeGdrClean =
        tempCS->sps->getGDREnabledFlag() && tempCS->pcv->isEncoder
        && ((tempCS->picture->gdrParam.inGdrInterval && tempCS->isClean(cu.Y().topRight(), ChannelType::LUMA))
            || (tempCS->picture->gdrParam.verBoundary == -1));
#endif
#if MULTI_PASS_DMVR_EXTENSION
      m_pcInterSearch->setBdofSubPuMvBuf(m_mvBufEncAffineBDOF[0]);
#endif
#if INTER_LIC
      if (cu.slice->getUseLIC() && lic)
      {
        m_pcInterSearch->swapUniMvBuffer();
      }
#endif
#if AMVP_MERGE_MODE
      if (bdmvrAmSearchLoop == 0)
      {
        cu.firstPU->amvpMergeModeFlag[REF_PIC_LIST_0] = false;
        cu.firstPU->amvpMergeModeFlag[REF_PIC_LIST_1] = false;
      }
      else if (bdmvrAmSearchLoop == 1)
      {
        cu.firstPU->amvpMergeModeFlag[REF_PIC_LIST_0] = true;
        cu.firstPU->amvpMergeModeFlag[REF_PIC_LIST_1] = false;
      }
      else
      {
        cu.firstPU->amvpMergeModeFlag[REF_PIC_LIST_0] = false;
        cu.firstPU->amvpMergeModeFlag[REF_PIC_LIST_1] = true;
      }
#if INTER_LIC
      if( m_pcEncCfg->getFastLicAffine() )
      {
        m_pcInterSearch->setDoAffineLic( bestCS->cus.size() ? ( bestCS->cus.front()->affine || bestCS->cus.front()->licFlag ) : false );
      }
#endif
      if (cu.firstPU->amvpMergeModeFlag[0] || cu.firstPU->amvpMergeModeFlag[1])
      {
#if JVET_AB0078_AMVPMERGE_LDB
        if (bdmvrAmSearchLoop == 1 && tempCS->picHeader->getMvdL1ZeroFlag())
        {
          tempCS->initStructData(encTestMode.qp);
          continue;
        }
#endif
#if MULTI_HYP_PRED && MULTI_PASS_DMVR_EXTENSION
        m_pcInterSearch->setBdofSubPuMvBuf(m_mvBufEncMhpAffineBDOF);
#endif
        m_pcInterSearch->predInterSearch(cu, partitioner, bdmvrAmMergeNotValid,
#if AMVP_MERGE_MODE && INTER_LIC
          mvField_amList_enc, m_licAmListEnc, m_mvBufEncAmBDMVR[0], m_mvBufEncAmBDMVR[1]);
#else
          mvField_amList_enc, m_mvBufEncAmBDMVR[0], m_mvBufEncAmBDMVR[1] );
#endif
      }
      else
      {
#if MULTI_PASS_DMVR_EXTENSION
        {
#if MULTI_HYP_PRED
          m_pcInterSearch->setBdofSubPuMvBuf(m_mvBufEncMhpAffineBDOF);
#endif
          m_pcInterSearch->predInterSearch( cu, partitioner, bdmvrAmMergeNotValid );
        }
#else
        m_pcInterSearch->predInterSearch( cu, partitioner, bdmvrAmMergeNotValid );
#endif
      }
      if ((cu.firstPU->refIdx[REF_PIC_LIST_0] < 0 && cu.firstPU->refIdx[REF_PIC_LIST_1] < 0) || bdmvrAmMergeNotValid)
      {
        tempCS->initStructData(encTestMode.qp);
        continue;
      }
#else
#if INTER_LIC
      if (m_pcEncCfg->getFastLicAffine())
      {
        m_pcInterSearch->setDoAffineLic( bestCS->cus.size() ? ( bestCS->cus.front()->affine || bestCS->cus.front()->licFlag ) : false );
      }
#endif
      m_pcInterSearch->predInterSearch(cu, partitioner);
#endif
#if INTER_LIC
      if (cu.slice->getUseLIC() && lic)
      {
        m_pcInterSearch->swapUniMvBuffer();
      }
#endif
      bcwIdx = CU::getValidBcwIdx(cu);
      if (testBcw && bcwIdx == BCW_DEFAULT)   // Enabled BCW but the search results is uni
      {
        continue;
      }
      CHECK(!testBcw && bcwIdx != BCW_DEFAULT, "Bad BCW index");
      bool isClean = true;
#if GDR_ENABLED
      // 2.0 xCheckRDCostInter: check residual (compare with bestCS)
      if (isEncodeGdrClean)
      {
        if (cu.affine && cu.firstPU)
        {
          bool L0ok = true, L1ok = true, L3ok = true;

          L0ok = L0ok && cu.firstPU->mvAffiSolid[0][0] && cu.firstPU->mvAffiSolid[0][1] && cu.firstPU->mvAffiSolid[0][2];
          L0ok = L0ok && cu.firstPU->mvAffiValid[0][0] && cu.firstPU->mvAffiValid[0][1] && cu.firstPU->mvAffiValid[0][2];

          L1ok = L1ok && cu.firstPU->mvAffiSolid[1][0] && cu.firstPU->mvAffiSolid[1][1] && cu.firstPU->mvAffiSolid[1][2];
          L1ok = L1ok && cu.firstPU->mvAffiValid[1][0] && cu.firstPU->mvAffiValid[1][1] && cu.firstPU->mvAffiValid[1][2];

          L3ok = L0ok && L1ok;

          if (cu.firstPU->interDir == 1 && !L0ok)
          {
            isClean = false;
          }
          if (cu.firstPU->interDir == 2 && !L1ok)
          {
            isClean = false;
          }
          if (cu.firstPU->interDir == 3 && !L3ok)
          {
            isClean = false;
          }
        }
        else if (cu.firstPU)
        {
          bool L0ok = true;
          bool L1ok = true;
          bool L3ok = true;

          L0ok = L0ok && cu.firstPU->mvSolid[0];
          L0ok = L0ok && cu.firstPU->mvValid[0];

          L1ok = L1ok && cu.firstPU->mvSolid[1];
          L1ok = L1ok && cu.firstPU->mvValid[1];

          L3ok = L0ok && L1ok;

          if (cu.firstPU->interDir == 1 && !L0ok)
          {
            isClean = false;
          }
          if (cu.firstPU->interDir == 2 && !L1ok)
          {
            isClean = false;
          }
          if (cu.firstPU->interDir == 3 && !L3ok)
          {
            isClean = false;
          }
        }
        else
        {
          isClean = false;
        }
      }
#endif
#if AFFINE_MC_ENHANCEMENT
#if JVET_AL0079_AFFINE_MC_OBMC_CONDITION
      PelUnitBuf tempAffineWoOBMCBuf;
#if INTER_LIC
      bool tempLicFlag = false;
      int tempLicScale[2][3] = { { 0 } };
      int tempLicOffset[2][3] = { { 0 } };
#endif
#endif
      if (cu.affine == true)
      {
#if INTER_LIC
        CodingStructure *prevLicCS = tempCS;
#endif
#if ENABLE_OBMC
        if (tempCS->sps->getUseOBMC() == false
            )
#endif
        {
          xEncodeInterResidual( tempCS, bestCS, partitioner, encTestMode, 0, 0, &equBcwCost);
        }
#if ENABLE_OBMC
        else
        {
          CodingStructure *prevCS = tempCS;
#if JVET_AL0079_AFFINE_MC_OBMC_CONDITION
          tempAffineWoOBMCBuf = m_tempWoOBMCBuffer.subBuf(UnitAreaRelative(cu, cu));
          tempAffineWoOBMCBuf.copyFrom(tempCS->getPredBuf(cu));
#if INTER_LIC
          tempLicFlag = cu.licFlag;
          for (int idx1 = 0; idx1 < 2; idx1++)
          {
            for (int idx2 = 0; idx2 < 3; idx2++)
            {
              tempLicScale[idx1][idx2] = cu.licScale[idx1][idx2];
              tempLicOffset[idx1][idx2] = cu.licOffset[idx1][idx2];
            }
          }
#endif
#endif
          cu.isobmcMC = true;
          m_pcInterSearch->subBlockOBMC(*cu.firstPU);
          cu.isobmcMC = false;
          xEncodeInterResidual( tempCS, bestCS, partitioner, encTestMode, 0, 0, &equBcwCost);
          if (prevCS != tempCS)
          {
            tempCS->initStructData(encTestMode.qp);
            tempCS->copyStructure(*bestCS, partitioner.chType);
#if INTER_LIC
            prevLicCS = tempCS;
#endif
          }
          CodingUnit * cuBest = tempCS->getCU(partitioner.chType);
          cuBest->obmcFlag = false;
          PelUnitBuf predBuf = tempCS->getPredBuf(*cuBest->firstPU);
#if JVET_AL0079_AFFINE_MC_OBMC_CONDITION
          predBuf.copyFrom(tempAffineWoOBMCBuf);
#if INTER_LIC
          CHECK(tempLicFlag != cuBest->licFlag, "this is not possible");
          for (int idx1 = 0; idx1 < 2; idx1++)
          {
            for (int idx2 = 0; idx2 < 3; idx2++)
            {
              cuBest->licScale[idx1][idx2] = tempLicScale[idx1][idx2];
              cuBest->licOffset[idx1][idx2] = tempLicOffset[idx1][idx2];
            }
          }
#endif
#else
          m_pcInterSearch->motionCompensation( *cuBest->firstPU, predBuf, REF_PIC_LIST_X );
#if INTER_LIC
          m_pcInterSearch->writeLicParamToExternal(cuBest->licFlag, cuBest->firstPU->refIdx[0], cuBest->firstPU->refIdx[1], true, true, cuBest->licScale, cuBest->licOffset);
#endif
#endif
          xEncodeInterResidual( tempCS, bestCS, partitioner, encTestMode, 0, 0, &equBcwCost);
        }
#endif
#if INTER_LIC
        bool testLIC = tempCS->slice->getUseLIC() && !lic
#if !INTER_LIC || BCW_LIC_COMBO_OFF
                    && bcwLoopIdx == 0
#endif
                    && cu.lumaSize().area() >= LIC_MIN_CU_PIXELS;
        if (testLIC)
        {
#if ENABLE_OBMC
          bool decidedObmcFlag = false;
#endif
          if (prevLicCS == tempCS)
          {
#if ENABLE_OBMC
            decidedObmcFlag = true;
#endif
          }
          else
          {
            tempCS->initStructData(encTestMode.qp);
            tempCS->copyStructure(*bestCS, partitioner.chType);
          }
          prevLicCS = tempCS;
          CodingUnit * cuLicBest = tempCS->getCU(partitioner.chType);
          PelUnitBuf predBuf = tempCS->getPredBuf(*cuLicBest->firstPU);
          cuLicBest->licFlag = true;
#if ENABLE_OBMC
          cuLicBest->obmcFlag = decidedObmcFlag;
#endif
          PU::spanMotionInfo(*cuLicBest->firstPU);
          m_pcInterSearch->motionCompensation( *cuLicBest->firstPU, predBuf, REF_PIC_LIST_X );
#if INTER_LIC
          m_pcInterSearch->writeLicParamToExternal(cuLicBest->licFlag, cuLicBest->firstPU->refIdx[0], cuLicBest->firstPU->refIdx[1], true, true, cuLicBest->licScale, cuLicBest->licOffset);
#endif
#if JVET_AL0079_AFFINE_MC_OBMC_CONDITION
          tempAffineWoOBMCBuf = m_tempWoOBMCBuffer.subBuf(UnitAreaRelative(cu, cu));
          tempAffineWoOBMCBuf.copyFrom(tempCS->getPredBuf(cu));
          tempLicFlag = cuLicBest->licFlag;
          for (int idx1 = 0; idx1 < 2; idx1++)
          {
            for (int idx2 = 0; idx2 < 3; idx2++)
            {
              tempLicScale[idx1][idx2] = cuLicBest->licScale[idx1][idx2];
              tempLicOffset[idx1][idx2] = cuLicBest->licOffset[idx1][idx2];
            }
          }
#endif
#if ENABLE_OBMC
          if (decidedObmcFlag == true)
          {
            cuLicBest->isobmcMC = true;
            m_pcInterSearch->subBlockOBMC(*cuLicBest->firstPU);
            cuLicBest->isobmcMC = false;
          }
#endif
          xEncodeInterResidual( tempCS, bestCS, partitioner, encTestMode, 0, 0, &equBcwCost);
          if (prevLicCS != tempCS)
          {
            tempCS->initStructData(encTestMode.qp);
            tempCS->copyStructure(*bestCS, partitioner.chType);
          }
          CodingUnit * cuLic2Best = tempCS->getCU(partitioner.chType);
          predBuf = tempCS->getPredBuf(*cuLic2Best->firstPU);
          cuLic2Best->licFlag = true;
#if ENABLE_OBMC
          cuLic2Best->obmcFlag = !decidedObmcFlag;
#endif
          PU::spanMotionInfo(*cuLic2Best->firstPU);
#if JVET_AL0079_AFFINE_MC_OBMC_CONDITION
          predBuf.copyFrom(tempAffineWoOBMCBuf);
          CHECK(tempLicFlag != cuLic2Best->licFlag, "this is not possible");
          for (int idx1 = 0; idx1 < 2; idx1++)
          {
            for (int idx2 = 0; idx2 < 3; idx2++)
            {
              cuLic2Best->licScale[idx1][idx2] = tempLicScale[idx1][idx2];
              cuLic2Best->licOffset[idx1][idx2] = tempLicOffset[idx1][idx2];
            }
          }
#else
          m_pcInterSearch->motionCompensation( *cuLic2Best->firstPU, predBuf, REF_PIC_LIST_X );
#if INTER_LIC
          m_pcInterSearch->writeLicParamToExternal(cuLic2Best->licFlag, cuLic2Best->firstPU->refIdx[0], cuLic2Best->firstPU->refIdx[1], true, true, cuLic2Best->licScale, cuLic2Best->licOffset);
#endif
#endif
#if ENABLE_OBMC
          if (decidedObmcFlag == false)
          {
            cuLic2Best->isobmcMC = true;
            m_pcInterSearch->subBlockOBMC(*cuLic2Best->firstPU);
            cuLic2Best->isobmcMC = false;
          }
#endif
          xEncodeInterResidual( tempCS, bestCS, partitioner, encTestMode, 0, 0, &equBcwCost);
        }
#endif
#if GDR_ENABLED
        if (!testBcw && bestCS->cus.size() > 0)
#else
        if (!testBcw)
#endif
        {
          m_pcInterSearch->setAffineModeSelected(bestCS->cus.front()->affine && !(bestCS->cus.front()->firstPU->mergeFlag));
        }
      }
      else
      {
#endif
#if ENABLE_OBMC //normal inter
      const unsigned wIdx = gp_sizeIdxInfo->idxFrom(partitioner.currArea().lwidth());
      CodingStructure *prevCS = tempCS;
      PelUnitBuf tempWoOBMCBuf = m_tempWoOBMCBuffer.subBuf(UnitAreaRelative(cu, cu));
      tempWoOBMCBuf.copyFrom(tempCS->getPredBuf(cu));
      cu.isobmcMC = true;
      cu.obmcFlag = true;
      m_pcInterSearch->subBlockOBMC(*cu.firstPU);
      cu.isobmcMC = false;
#endif
#if INTER_LIC && ENABLE_OBMC
      double licLoopCost[2] = { std::numeric_limits<double>::max(), std::numeric_limits<double>::max() };
      bool bestLic = false;
      bool isLicTested = false;
      int licScale[2][3] = {};
      int licOffset[2][3] = {};
      m_pcInterSearch->setDefaultLicParam(true, true, licScale, licOffset);
#endif
      if (isClean)
      {
#if INTER_LIC
        const unsigned wIdx = gp_sizeIdxInfo->idxFrom(tempCS->area.lwidth());
        const unsigned hIdx = gp_sizeIdxInfo->idxFrom(tempCS->area.lheight());
        bool testLIC = tempCS->slice->getUseLIC() && !lic
#if !INTER_LIC || BCW_LIC_COMBO_OFF
                    && bcwLoopIdx == 0
#endif
#if AMVP_MERGE_MODE
                    && !PU::isAmvpMergeMode(*cu.firstPU)
#endif
                    && cu.lumaSize().area() >= LIC_MIN_CU_PIXELS;
#if INTER_LIC && ENABLE_OBMC
        isLicTested = testLIC;
#endif
        if (testLIC)
        {
          // backup the current tempCS for testing LICFlag = true
          m_pTempCSLIC[wIdx][hIdx]->initStructData(encTestMode.qp);
          m_pTempCSLIC[wIdx][hIdx]->copyStructure(*tempCS, partitioner.chType);
        }

        for (int licLoopIdx = 0; licLoopIdx < (testLIC ? 2 : 1); licLoopIdx++)
        {
          if (licLoopIdx)
          {
            // restore tempCS and refine predictor with LIC
            tempCS->initStructData(encTestMode.qp);
            tempCS->copyStructure(*m_pTempCSLIC[wIdx][hIdx], partitioner.chType);

            CodingUnit* tempCU = tempCS->getCU(partitioner.chType);
#if JVET_AG0098_AMVP_WITH_SBTMVP
            if (tempCU->firstPU->amvpSbTmvpFlag)
            {
              continue;
            }
#endif
            tempCU->licFlag = true;
            PU::spanMotionInfo(*tempCU->firstPU);
            PelUnitBuf predBuf = tempCS->getPredBuf(*tempCU->firstPU);
            m_pcInterSearch->motionCompensation(*tempCU->firstPU, predBuf, REF_PIC_LIST_X);
#if INTER_LIC && ENABLE_OBMC
            m_pcInterSearch->writeLicParamToExternal(true, tempCU->firstPU->refIdx[0], tempCU->firstPU->refIdx[1], true, true, tempCU->licScale, tempCU->licOffset);
            m_pcInterSearch->writeLicParamToExternal(true, tempCU->firstPU->refIdx[0], tempCU->firstPU->refIdx[1], true, true, licScale,         licOffset        );
#endif
#if ENABLE_OBMC //normal inter
            PelUnitBuf tempLicWoOBMCBuf = m_predBeforeLicBuffer.subBuf(UnitAreaRelative(cu, cu));
            tempLicWoOBMCBuf.copyFrom(tempCS->getPredBuf(cu));
            tempCU->isobmcMC = true;
            tempCU->obmcFlag = true;
#if INTER_LIC
            tempCU->licFlag = true;
#endif
            m_pcInterSearch->subBlockOBMC(*tempCU->firstPU);
            tempCU->isobmcMC = false;
#endif
          }
#if INTER_LIC && ENABLE_OBMC
          CodingStructure *prevCS = tempCS;
#endif
#endif
          xEncodeInterResidual(tempCS, bestCS, partitioner, encTestMode, 0, 0, &equBcwCost);
#if INTER_LIC && ENABLE_OBMC
          licLoopCost[licLoopIdx] = prevCS->cost;
          if (licLoopIdx)
          {
            if (prevCS == bestCS)
            {
              PelUnitBuf tempLicWoOBMCBuf = m_predBeforeLicBuffer.subBuf(UnitAreaRelative(cu, cu));
              tempWoOBMCBuf.copyFrom(tempLicWoOBMCBuf);
              bestLic = true;
            }
          }
#endif
#if INTER_LIC
        } // for( int licLoopIdx = 0; licLoopIdx < (testLIC ? 2 : 1); licLoopIdx++ )
#endif
      }
#if GDR_ENABLED
      if (!testBcw && bestCS->cus.size() > 0)
#else
      if (!testBcw)
#endif
      {
        m_pcInterSearch->setAffineModeSelected(bestCS->cus.front()->affine && !(bestCS->cus.front()->firstPU->mergeFlag));
      }
#if ENABLE_OBMC // xCheckRDCostInter
      double tempCost = (prevCS == tempCS) ? tempCS->cost : bestCS->cost;
#if INTER_LIC
      if (isLicTested)
      {
        tempCost = std::min(licLoopCost[0], licLoopCost[1]);
      }
#endif
      if (m_pTempCUWoOBMC && tempCost < bestOBMCCost && tempCS->sps->getUseOBMC() == true)
      {
        const unsigned hIdx = gp_sizeIdxInfo->idxFrom(prevCS->area.lheight());
        m_pTempCUWoOBMC[wIdx][hIdx]->clearCUs();
        m_pTempCUWoOBMC[wIdx][hIdx]->clearPUs();
        m_pTempCUWoOBMC[wIdx][hIdx]->clearTUs();
        m_pTempCUWoOBMC[wIdx][hIdx]->copyStructure(*prevCS, partitioner.chType);

        m_pPredBufWoOBMC[wIdx][hIdx].copyFrom(tempWoOBMCBuf);
        m_pTempCUWoOBMC[wIdx][hIdx]->getPredBuf(cu).copyFrom(prevCS->getPredBuf(cu));
#if INTER_LIC
#if AMVP_MERGE_MODE || JVET_AG0098_AMVP_WITH_SBTMVP
        bool supportLIC = true;
#if AMVP_MERGE_MODE
        supportLIC &= !bdmvrAmSearchLoop;
#endif
#if JVET_AG0098_AMVP_WITH_SBTMVP
        supportLIC &= !m_pTempCUWoOBMC[wIdx][hIdx]->pus.front()->amvpSbTmvpFlag;
#endif
        if(supportLIC)
        {
#endif
        m_pTempCUWoOBMC[wIdx][hIdx]->cus.front()->licFlag = bestLic || lic;
        if (bestLic)
        {
          m_pcInterSearch->setLicParam(true, m_pTempCUWoOBMC[wIdx][hIdx]->cus.front()->firstPU->refIdx[0], m_pTempCUWoOBMC[wIdx][hIdx]->cus.front()->firstPU->refIdx[1], true, true, licScale, licOffset, m_pTempCUWoOBMC[wIdx][hIdx]->cus.front()->licScale, m_pTempCUWoOBMC[wIdx][hIdx]->cus.front()->licOffset);
        }
        if( !m_pTempCUWoOBMC[wIdx][hIdx]->cus.front()->licFlag )
        {
          m_pcInterSearch->setDefaultLicParam(true, true, m_pTempCUWoOBMC[wIdx][hIdx]->cus.front()->licScale, m_pTempCUWoOBMC[wIdx][hIdx]->cus.front()->licOffset);
        }
        PU::spanMotionInfo(*m_pTempCUWoOBMC[wIdx][hIdx]->pus.front());
#if AMVP_MERGE_MODE || JVET_AG0098_AMVP_WITH_SBTMVP
        }
#endif
#endif
        bestOBMCCost = tempCost;
      }
#endif
#if AFFINE_MC_ENHANCEMENT
      }
#endif
      if (m_pcEncCfg->getUseBcwFast())
      {
        if (equBcwCost > curBestCost * BCW_COST_TH)
        {
          break;
        }
        if (!testBcw && cu.firstPU->interDir != 3 && m_pcEncCfg->getIsLowDelay())
        {
          break;
        }
        if (!testBcw && xIsBcwSkip(cu))
        {
          break;
        }
      }
    }
    if ( m_bestModeUpdated && bestCS->cost != MAX_DOUBLE )
    {
      xCalDebCost( *bestCS, partitioner );
    }
#if AMVP_MERGE_MODE
  }
#endif
}

bool EncCu::xCheckRDCostInterAmvr(CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &partitioner,
                                  const EncTestMode &encTestMode, double &bestIntPelCost)
{
#if AMVP_MERGE_MODE
  bool bdmvrAmMergeNotValid = false;
#endif
#if ENABLE_OBMC
  double bestOBMCCost = MAX_DOUBLE;
#endif
  const auto amvrSearchMode = encTestMode.getAmvrSearchMode();
  m_pcInterSearch->setAffineModeSelected(false);
#if INTER_LIC
  m_pcInterSearch->setDoAffineLic(true);
#endif
  // Only Half-Pel, int-Pel, 4-Pel and fast 4-Pel allowed
  CHECK(amvrSearchMode < EncTestMode::AmvrSearchMode::FULL_PEL
          || amvrSearchMode > EncTestMode::AmvrSearchMode::HALF_PEL,
        "Unsupported AMVR Mode");
  const bool testAltHpelFilter = amvrSearchMode == EncTestMode::AmvrSearchMode::HALF_PEL;
  // Fast 4-Pel Mode
#if INTER_LIC
  int iIMV = int(amvrSearchMode);
  if (m_pcInterSearch->m_fastLicCtrl.skipRDCheckForLIC((encTestMode.opts & ETO_LIC) > 0, (iIMV <= 2 ? iIMV : iIMV - 1), bestCS->cost, tempCS->area.Y().area()))
  {
    return false;
  }
#endif
  m_bestModeUpdated = false;
  tempCS->useDbCost = false;
  bestCS->useDbCost = false;

  EncTestMode encTestModeBase = encTestMode;                                        // copy for clearing non-IMV options
  encTestModeBase.opts        = EncTestModeOpts( encTestModeBase.opts & ETO_IMV );  // clear non-IMV options (is that intended?)
#if INTER_LIC
  bool lic = encTestMode.opts & ETO_LIC;
#if LIC_AMVP_SPEEDUP
  if (lic)
  {
    bool skipLicMEbyNeighbor = m_pcInterSearch->getSkipLicMEbyNeighbor(*bestCS);
    if (skipLicMEbyNeighbor)
    {
      return false;
    }
  }
#endif
#endif
  m_pcInterSearch->resetBufferedUniMotions();
#if INTER_LIC
  int bcwLoopNum = tempCS->slice->isInterB() && tempCS->sps->getUseBcw()
    && tempCS->area.lwidth() * tempCS->area.lheight() >= BCW_SIZE_CONSTRAINT
    ? BCW_NUM
    : 1;
#else
  const int bcwLoopNum = tempCS->slice->isInterB() && tempCS->sps->getUseBcw()
    && tempCS->area.lwidth() * tempCS->area.lheight() >= BCW_SIZE_CONSTRAINT
    ? BCW_NUM
    : 1;
#endif
#if INTER_LIC && BCW_LIC_COMBO_OFF
  bcwLoopNum = lic ? 1 : bcwLoopNum;
#endif
  bool validMode = false;
  double curBestCost = bestCS->cost;
  double equBcwCost = MAX_DOUBLE;
  for( int bcwLoopIdx = 0; bcwLoopIdx < bcwLoopNum; bcwLoopIdx++ )
  {
    if( m_pcEncCfg->getUseBcwFast() )
    {
      const auto blkCache = dynamic_cast<CacheBlkInfoCtrl *>(m_modeCtrl);

      if( blkCache )
      {
        const bool    isBestInter = blkCache->getInter(bestCS->area);
        const uint8_t bestBcwIdx  = blkCache->getBcwIdx(bestCS->area);

        if( isBestInter && g_BcwSearchOrder[bcwLoopIdx] != BCW_DEFAULT && g_BcwSearchOrder[bcwLoopIdx] != bestBcwIdx )
        {
          continue;
        }
      }
    }

    if( !tempCS->slice->getCheckLDC() )
    {
      if( bcwLoopIdx != 0 && bcwLoopIdx != 3 && bcwLoopIdx != 4 )
      {
        continue;
      }
    }
#if INTER_LIC
    if (!lic)
    {
#endif
      if (m_pcEncCfg->getUseBcwFast() && tempCS->slice->getCheckLDC() && g_BcwSearchOrder[bcwLoopIdx] != BCW_DEFAULT
          && (m_bestBcwIdx[0] != BCW_NUM && g_BcwSearchOrder[bcwLoopIdx] != m_bestBcwIdx[0])
          && (m_bestBcwIdx[1] != BCW_NUM && g_BcwSearchOrder[bcwLoopIdx] != m_bestBcwIdx[1]))
      {
        continue;
      }
#if INTER_LIC
    }
    if (m_pcEncCfg->getFastLicBcw() && lic && g_BcwSearchOrder[bcwLoopIdx] != BCW_DEFAULT)
    {
      continue;
    }
#endif
    tempCS->initStructData(encTestMode.qp);

    CodingUnit &cu = tempCS->addCU(tempCS->area, partitioner.chType);

    partitioner.setCUData(cu);
    cu.slice       = tempCS->slice;
    cu.tileIdx     = tempCS->pps->getTileIdx(tempCS->area.lumaPos());
    cu.skip        = false;
    cu.mmvdSkip    = false;
    cu.predMode    = MODE_INTER;
#if INTER_LIC
    cu.licFlag     = lic;
#endif
    cu.chromaQpAdj = m_cuChromaQpOffsetIdxPlus1;
    cu.qp          = encTestMode.qp;

    CU::addPUs(cu);

#if GDR_ENABLED
    const bool isEncodeGdrClean =
      tempCS->sps->getGDREnabledFlag() && tempCS->pcv->isEncoder
      && ((tempCS->picture->gdrParam.inGdrInterval && tempCS->isClean(cu.Y().topRight(), ChannelType::LUMA))
          || (tempCS->picture->gdrParam.verBoundary == -1));
#endif
    if (testAltHpelFilter)
    {
      cu.imv = IMV_HPEL;
    }
    else
    {
      cu.imv = amvrSearchMode == EncTestMode::AmvrSearchMode::FULL_PEL ? IMV_FPEL : IMV_4PEL;
    }

    const bool affineAmvrEnabledFlag = !testAltHpelFilter && cu.slice->getSPS()->getAffineAmvrEnabledFlag();

    cu.bcwIdx = g_BcwSearchOrder[bcwLoopIdx];

    uint8_t    bcwIdx  = cu.bcwIdx;
    const bool testBcw = bcwIdx != BCW_DEFAULT;

#if ENABLE_OBMC && AFFINE_MC_ENHANCEMENT && !INTER_LIC
      if ((tempCS->area.lwidth() * tempCS->area.lheight() < 32)
          || tempCS->sps->getUseOBMC() == false)
    {
      cu.obmcFlag = false;
    }
#endif

    cu.firstPU->interDir = 10;
#if AMVP_MERGE_MODE || JVET_AE0169_BIPREDICTIVE_IBC
    cu.firstPU->amvpMergeModeFlag[REF_PIC_LIST_0] = false;
    cu.firstPU->amvpMergeModeFlag[REF_PIC_LIST_1] = false;
#endif
#if INTER_LIC
    if (cu.slice->getUseLIC() && lic)
    {
      m_pcInterSearch->swapUniMvBuffer();
    }
    if (m_pcEncCfg->getFastLicAffine())
    {
      m_pcInterSearch->setDoAffineLic( bestCS->cus.size() ? ( bestCS->cus.front()->affine || bestCS->cus.front()->licFlag ) : false );
    }
#endif
#if MULTI_PASS_DMVR_EXTENSION
#if MULTI_HYP_PRED
    m_pcInterSearch->setBdofSubPuMvBuf(m_mvBufEncMhpAffineBDOF);
#else
    m_pcInterSearch->setBdofSubPuMvBuf(m_mvBufEncAffineBDOF[0]);
#endif
#endif
#if AMVP_MERGE_MODE
    m_pcInterSearch->predInterSearch(cu, partitioner, bdmvrAmMergeNotValid);
#else
    m_pcInterSearch->predInterSearch(cu, partitioner);
#endif

#if INTER_LIC
    if (cu.slice->getUseLIC() && lic)
    {
      m_pcInterSearch->swapUniMvBuffer();
    }
#endif
    if (cu.firstPU->interDir <= 3)
    {
      bcwIdx = CU::getValidBcwIdx(cu);
      CHECK(!testBcw && bcwIdx != BCW_DEFAULT, "Bad BCW index");
    }
    else
    {
      if (m_bestModeUpdated && bestCS->cost != MAX_DOUBLE)
      {
        xCalDebCost(*bestCS, partitioner);
      }
      return false;
    }

    if (m_pcEncCfg->getMCTSEncConstraint()
        && ((cu.firstPU->refIdx[L0] < 0 && cu.firstPU->refIdx[L1] < 0)
            || !MCTSHelper::checkMvBufferForMCTSConstraint(*cu.firstPU)))
    {
      // Do not use this mode
      continue;
    }
    if (testBcw && bcwIdx == BCW_DEFAULT)   // Enabled Bcw but the search results is uni.
    {
      continue;
    }
    if (!CU::hasSubCUNonZeroMVd(cu) && !CU::hasSubCUNonZeroAffineMVd(cu))
    {
      xCheckBestMode(tempCS, bestCS, partitioner, encTestModeBase);
      if (affineAmvrEnabledFlag)
      {
        continue;
      }
      else
      {
        if (m_bestModeUpdated && bestCS->cost != MAX_DOUBLE)
        {
          xCalDebCost(*bestCS, partitioner);
        }
        return false;
      }
    }
#if AFFINE_MC_ENHANCEMENT
#if JVET_AL0079_AFFINE_MC_OBMC_CONDITION
    PelUnitBuf tempAffineWoOBMCBuf;
#if INTER_LIC
    bool tempLicFlag = false;
    int tempLicScale[2][3] = { { 0 } };
    int tempLicOffset[2][3] = { { 0 } };
#endif
#endif
    if (cu.affine == true)
    {
#if INTER_LIC
      CodingStructure *prevLicCS = tempCS;
#endif
#if ENABLE_OBMC
      if (tempCS->sps->getUseOBMC() == false
          )
#endif
      {
        xEncodeInterResidual( tempCS, bestCS, partitioner, encTestMode, 0, 0, &equBcwCost);
      }
#if ENABLE_OBMC
      else
      {
        CodingStructure *prevCS = tempCS;
#if JVET_AL0079_AFFINE_MC_OBMC_CONDITION
        tempAffineWoOBMCBuf = m_tempWoOBMCBuffer.subBuf(UnitAreaRelative(cu, cu));
        tempAffineWoOBMCBuf.copyFrom(tempCS->getPredBuf(cu));
#if INTER_LIC
        tempLicFlag = cu.licFlag;
        for (int idx1 = 0; idx1 < 2; idx1++)
        {
          for (int idx2 = 0; idx2 < 3; idx2++)
          {
            tempLicScale[idx1][idx2] = cu.licScale[idx1][idx2];
            tempLicOffset[idx1][idx2] = cu.licOffset[idx1][idx2];
          }
        }
#endif
#endif
        cu.isobmcMC = true;
        m_pcInterSearch->subBlockOBMC(*cu.firstPU);
        cu.isobmcMC = false;
        xEncodeInterResidual( tempCS, bestCS, partitioner, encTestMode, 0, 0, &equBcwCost);
        if (prevCS != tempCS)
        {
          tempCS->initStructData(encTestMode.qp);
          tempCS->copyStructure(*bestCS, partitioner.chType);
#if INTER_LIC
          prevLicCS = tempCS;
#endif
        }
        CodingUnit * cuBest = tempCS->getCU(partitioner.chType);
        cuBest->obmcFlag = false;
        PelUnitBuf predBuf = tempCS->getPredBuf(*cuBest->firstPU);
#if JVET_AL0079_AFFINE_MC_OBMC_CONDITION
        predBuf.copyFrom(tempAffineWoOBMCBuf);
#if INTER_LIC
        CHECK(tempLicFlag != cuBest->licFlag, "this is not possible");
        for (int idx1 = 0; idx1 < 2; idx1++)
        {
          for (int idx2 = 0; idx2 < 3; idx2++)
          {
            cuBest->licScale[idx1][idx2] = tempLicScale[idx1][idx2];
            cuBest->licOffset[idx1][idx2] = tempLicOffset[idx1][idx2];
          }
        }
#endif
#else
        m_pcInterSearch->motionCompensation( *(cuBest->firstPU), predBuf, REF_PIC_LIST_X );
#if INTER_LIC
        m_pcInterSearch->writeLicParamToExternal(cuBest->licFlag, cuBest->firstPU->refIdx[0], cuBest->firstPU->refIdx[1], true, true, cuBest->licScale, cuBest->licOffset);
#endif
#endif
        xEncodeInterResidual( tempCS, bestCS, partitioner, encTestMode, 0, 0, &equBcwCost);
      }
#endif
#if INTER_LIC
      bool testLIC = tempCS->slice->getUseLIC() && !lic
#if !INTER_LIC || BCW_LIC_COMBO_OFF
                  && bcwLoopIdx == 0
#endif
                  && cu.lumaSize().area() >= LIC_MIN_CU_PIXELS;
      if (testLIC)
      {
#if ENABLE_OBMC
        bool decidedObmcFlag = false;
#endif
        if (prevLicCS == tempCS)
        {
#if ENABLE_OBMC
          decidedObmcFlag = true;
#endif
        }
        else
        {
          tempCS->initStructData(encTestMode.qp);
          tempCS->copyStructure(*bestCS, partitioner.chType);
        }
        prevLicCS = tempCS;
        CodingUnit * cuLicBest = tempCS->getCU(partitioner.chType);
        PelUnitBuf predBuf = tempCS->getPredBuf(*cuLicBest->firstPU);
        cuLicBest->licFlag = true;
#if ENABLE_OBMC
        cuLicBest->obmcFlag = decidedObmcFlag;
#endif
        PU::spanMotionInfo(*cuLicBest->firstPU);
        m_pcInterSearch->motionCompensation( *cuLicBest->firstPU, predBuf, REF_PIC_LIST_X );
#if INTER_LIC
        m_pcInterSearch->writeLicParamToExternal(cuLicBest->licFlag, cuLicBest->firstPU->refIdx[0], cuLicBest->firstPU->refIdx[1], true, true, cuLicBest->licScale, cuLicBest->licOffset);
#endif
#if JVET_AL0079_AFFINE_MC_OBMC_CONDITION
        tempAffineWoOBMCBuf = m_tempWoOBMCBuffer.subBuf(UnitAreaRelative(cu, cu));
        tempAffineWoOBMCBuf.copyFrom(tempCS->getPredBuf(cu));
        tempLicFlag = cuLicBest->licFlag;
        for (int idx1 = 0; idx1 < 2; idx1++)
        {
          for (int idx2 = 0; idx2 < 3; idx2++)
          {
            tempLicScale[idx1][idx2] = cuLicBest->licScale[idx1][idx2];
            tempLicOffset[idx1][idx2] = cuLicBest->licOffset[idx1][idx2];
          }
        }
#endif
#if ENABLE_OBMC
        if (decidedObmcFlag == true)
        {
          cuLicBest->isobmcMC = true;
          m_pcInterSearch->subBlockOBMC(*cuLicBest->firstPU);
          cuLicBest->isobmcMC = false;
        }
#endif
        xEncodeInterResidual( tempCS, bestCS, partitioner, encTestMode, 0, 0, &equBcwCost);
        if (prevLicCS != tempCS)
        {
          tempCS->initStructData(encTestMode.qp);
          tempCS->copyStructure(*bestCS, partitioner.chType);
        }
        CodingUnit * cuLic2Best = tempCS->getCU(partitioner.chType);
        predBuf = tempCS->getPredBuf(*cuLic2Best->firstPU);
        cuLic2Best->licFlag = true;
#if ENABLE_OBMC
        cuLic2Best->obmcFlag = !decidedObmcFlag;
#endif
        PU::spanMotionInfo(*cuLic2Best->firstPU);
#if JVET_AL0079_AFFINE_MC_OBMC_CONDITION
        predBuf.copyFrom(tempAffineWoOBMCBuf);
        CHECK(tempLicFlag != cuLic2Best->licFlag, "this is not possible");
        for (int idx1 = 0; idx1 < 2; idx1++)
        {
          for (int idx2 = 0; idx2 < 3; idx2++)
          {
            cuLic2Best->licScale[idx1][idx2] = tempLicScale[idx1][idx2];
            cuLic2Best->licOffset[idx1][idx2] = tempLicOffset[idx1][idx2];
          }
        }
#else
        m_pcInterSearch->motionCompensation( *cuLic2Best->firstPU, predBuf, REF_PIC_LIST_X );
#if INTER_LIC
        m_pcInterSearch->writeLicParamToExternal(cuLic2Best->licFlag, cuLic2Best->firstPU->refIdx[0], cuLic2Best->firstPU->refIdx[1], true, true, cuLic2Best->licScale, cuLic2Best->licOffset);
#endif
#endif
#if ENABLE_OBMC
        if (decidedObmcFlag == false)
        {
          cuLic2Best->isobmcMC = true;
          m_pcInterSearch->subBlockOBMC(*cuLic2Best->firstPU);
          cuLic2Best->isobmcMC = false;
        }
#endif
        xEncodeInterResidual( tempCS, bestCS, partitioner, encTestMode, 0, 0, &equBcwCost);
      }
#endif
    }
    else
    {
#endif
#if ENABLE_OBMC //normal inter IMV
    CodingStructure *prevCS = tempCS;
    PelUnitBuf tempWoOBMCBuf = m_tempWoOBMCBuffer.subBuf(UnitAreaRelative(cu, cu));
    tempWoOBMCBuf.copyFrom(tempCS->getPredBuf(cu));
    cu.isobmcMC = true;
    cu.obmcFlag = true;
    m_pcInterSearch->subBlockOBMC(*cu.firstPU);
    cu.isobmcMC = false;
#endif
#if INTER_LIC && ENABLE_OBMC
    double licLoopCost[2] = { std::numeric_limits<double>::max(), std::numeric_limits<double>::max() };
    bool bestLic = false;
    bool isLicTested = false;
    int licScale[2][3] = {};
    int licOffset[2][3] = {};
    m_pcInterSearch->setDefaultLicParam(true, true, licScale, licOffset);
#endif
#if GDR_ENABLED
    // 2.0 xCheckRDCostInter: check residual (compare with bestCS)
    bool isClean = true;
    if (isEncodeGdrClean)
    {
      if (cu.affine && cu.firstPU)
      {
        bool L0ok = true, L1ok = true, L3ok = true;

        L0ok = L0ok && cu.firstPU->mvAffiSolid[0][0] && cu.firstPU->mvAffiSolid[0][1] && cu.firstPU->mvAffiSolid[0][2];
        L0ok = L0ok && cu.firstPU->mvAffiValid[0][0] && cu.firstPU->mvAffiValid[0][1] && cu.firstPU->mvAffiValid[0][2];

        L1ok = L1ok && cu.firstPU->mvAffiSolid[1][0] && cu.firstPU->mvAffiSolid[1][1] && cu.firstPU->mvAffiSolid[1][2];
        L1ok = L1ok && cu.firstPU->mvAffiValid[1][0] && cu.firstPU->mvAffiValid[1][1] && cu.firstPU->mvAffiValid[1][2];

        L3ok = L0ok && L1ok;

        if (cu.firstPU->interDir == 1 && !L0ok)
        {
          isClean = false;
        }
        if (cu.firstPU->interDir == 2 && !L1ok)
        {
          isClean = false;
        }
        if (cu.firstPU->interDir == 3 && !L3ok)
        {
          isClean = false;
        }
      }
      else if (cu.firstPU)
      {
        bool L0ok = cu.firstPU->mvSolid[0] && cu.firstPU->mvValid[0];
        bool L1ok = cu.firstPU->mvSolid[1] && cu.firstPU->mvValid[1];
        bool L3ok = L0ok && L1ok;

        if (cu.firstPU->interDir == 1 && !L0ok)
        {
          isClean = false;
        }
        if (cu.firstPU->interDir == 2 && !L1ok)
        {
          isClean = false;
        }
        if (cu.firstPU->interDir == 3 && !L3ok)
        {
          isClean = false;
        }
      }
      else
      {
        isClean = false;
      }

#if !defined(TOOLS)
      if (isClean)
      {
        xEncodeInterResidual(tempCS, bestCS, partitioner, encTestMode, 0, 0, &equBcwCost);
      }
#endif
    }
#else
#if !defined(TOOLS)
    xEncodeInterResidual(tempCS, bestCS, partitioner, encTestModeBase, 0, 0, &equBcwCost);
#endif
#endif
#if defined(TOOLS)
#if GDR_ENABLED
    if(isClean)
#endif
    {
#if INTER_LIC
      const unsigned wIdx = gp_sizeIdxInfo->idxFrom(tempCS->area.lwidth());
      const unsigned hIdx = gp_sizeIdxInfo->idxFrom(tempCS->area.lheight());
      bool testLIC = tempCS->slice->getUseLIC() && !lic
#if !INTER_LIC || BCW_LIC_COMBO_OFF
                  && bcwLoopIdx == 0
#endif
#if AMVP_MERGE_MODE
                  && !PU::isAmvpMergeMode(*cu.firstPU)
#endif
                  && cu.lumaSize().area() >= LIC_MIN_CU_PIXELS;
#if INTER_LIC && ENABLE_OBMC
      isLicTested = testLIC;
#endif
      if (testLIC)
      {
        // backup the current tempCS for testing LICFlag = true
        m_pTempCSLIC[wIdx][hIdx]->initStructData(encTestMode.qp);
        m_pTempCSLIC[wIdx][hIdx]->copyStructure(*tempCS, partitioner.chType);
      }

      for (int licLoopIdx = 0; licLoopIdx < (testLIC ? 2 : 1); licLoopIdx++)
      {
        if (licLoopIdx)
        {
          // restore tempCS and refine predictor with LIC
          tempCS->initStructData(encTestMode.qp);
          tempCS->copyStructure(*m_pTempCSLIC[wIdx][hIdx], partitioner.chType);

          CodingUnit* tempCU = tempCS->getCU(partitioner.chType);
#if JVET_AG0098_AMVP_WITH_SBTMVP
          if (tempCU->firstPU->amvpSbTmvpFlag)
          {
            continue;
          }
#endif
          tempCU->licFlag = true;
          PU::spanMotionInfo(*tempCU->firstPU);
          PelUnitBuf predBuf = tempCS->getPredBuf(*tempCU->firstPU);
          m_pcInterSearch->motionCompensation(*tempCU->firstPU, predBuf, REF_PIC_LIST_X);
#if INTER_LIC && ENABLE_OBMC
          m_pcInterSearch->writeLicParamToExternal(true, tempCU->firstPU->refIdx[0], tempCU->firstPU->refIdx[1], true, true, tempCU->licScale, tempCU->licOffset);
          m_pcInterSearch->writeLicParamToExternal(true, tempCU->firstPU->refIdx[0], tempCU->firstPU->refIdx[1], true, true, licScale, licOffset);
#endif
#if ENABLE_OBMC //normal inter IMV
          PelUnitBuf tempLicWoOBMCBuf = m_predBeforeLicBuffer.subBuf(UnitAreaRelative(cu, cu));
          tempLicWoOBMCBuf.copyFrom(tempCS->getPredBuf(cu));
          tempCU->isobmcMC = true;
          tempCU->obmcFlag = true;
#if INTER_LIC
          tempCU->licFlag = true;
#endif
          m_pcInterSearch->subBlockOBMC(*tempCU->firstPU);
          tempCU->isobmcMC = false;
#endif
        }
#if INTER_LIC && ENABLE_OBMC
        CodingStructure *prevCS = tempCS;
#endif
#endif
        xEncodeInterResidual(tempCS, bestCS, partitioner, encTestMode, 0, 0, &equBcwCost);
#if INTER_LIC && ENABLE_OBMC
        licLoopCost[licLoopIdx] = prevCS->cost;
        if (licLoopIdx)
        {
          if (prevCS == bestCS)
          {
            PelUnitBuf tempLicWoOBMCBuf = m_predBeforeLicBuffer.subBuf(UnitAreaRelative(cu, cu));
            tempWoOBMCBuf.copyFrom(tempLicWoOBMCBuf);
            bestLic = true;
          }
        }
#endif
#if INTER_LIC
      }
#endif
    }
#endif
#if ENABLE_OBMC
    double tempCost = (prevCS == tempCS) ? tempCS->cost : bestCS->cost;
#if INTER_LIC
    if (isLicTested)
    {
      tempCost = std::min(licLoopCost[0], licLoopCost[1]);
    }
#endif
    if (m_pTempCUWoOBMC && tempCost < bestOBMCCost && tempCS->sps->getUseOBMC() == true)
    {
      const unsigned wIdx = gp_sizeIdxInfo->idxFrom(tempCS->area.lwidth());
      const unsigned hIdx = gp_sizeIdxInfo->idxFrom(tempCS->area.lheight());

      m_pTempCUWoOBMC[wIdx][hIdx]->clearCUs();
      m_pTempCUWoOBMC[wIdx][hIdx]->clearPUs();
      m_pTempCUWoOBMC[wIdx][hIdx]->clearTUs();
      m_pTempCUWoOBMC[wIdx][hIdx]->copyStructure(*prevCS, partitioner.chType);

      m_pPredBufWoOBMC[wIdx][hIdx].copyFrom(tempWoOBMCBuf);
      m_pTempCUWoOBMC[wIdx][hIdx]->getPredBuf(cu).copyFrom(prevCS->getPredBuf(cu));
#if INTER_LIC
#if JVET_AG0098_AMVP_WITH_SBTMVP
      bool supportLIC = true;
      supportLIC &= !m_pTempCUWoOBMC[wIdx][hIdx]->pus.front()->amvpSbTmvpFlag;
      if (supportLIC)
      {
#endif
      m_pTempCUWoOBMC[wIdx][hIdx]->cus.front()->licFlag = bestLic || lic;
      if (bestLic)
      {
        m_pcInterSearch->setLicParam(true, m_pTempCUWoOBMC[wIdx][hIdx]->cus.front()->firstPU->refIdx[0], m_pTempCUWoOBMC[wIdx][hIdx]->cus.front()->firstPU->refIdx[1], true, true, licScale, licOffset, m_pTempCUWoOBMC[wIdx][hIdx]->cus.front()->licScale, m_pTempCUWoOBMC[wIdx][hIdx]->cus.front()->licOffset);
      }
      PU::spanMotionInfo(*m_pTempCUWoOBMC[wIdx][hIdx]->pus.front());
#if JVET_AG0098_AMVP_WITH_SBTMVP
      }
#endif
#endif
      bestOBMCCost = tempCost;
    }
#endif
#if AFFINE_MC_ENHANCEMENT
    }
#endif
    if (cu.imv == IMV_FPEL && tempCS->cost < bestIntPelCost)
    {
      bestIntPelCost = tempCS->cost;
    }

    if (m_pcEncCfg->getUseBcwFast())
    {
      // Early termination conditions
      if (equBcwCost > curBestCost * BCW_COST_TH)
      {
        break;
      }
      if (!testBcw && cu.firstPU->interDir != 3 && m_pcEncCfg->getIsLowDelay())
      {
        break;
      }
      if (!testBcw && xIsBcwSkip(cu))
      {
        break;
      }
    }

    validMode = true;
  }
  if ( m_bestModeUpdated && bestCS->cost != MAX_DOUBLE )
  {
    xCalDebCost( *bestCS, partitioner );
  }

  return tempCS->slice->getSPS()->getAffineAmvrEnabledFlag() ? validMode : true;
}

void EncCu::xCalDebCost( CodingStructure &cs, Partitioner &partitioner, bool calDist )
{
  if ( cs.cost == MAX_DOUBLE )
  {
    cs.costDbOffset = 0;
  }
  if ( cs.slice->getDeblockingFilterDisable() || ( !m_pcEncCfg->getUseEncDbOpt() && !calDist ) )
  {
    return;
  }

  m_deblockingFilter->setEnc(true);
  const ChromaFormat format = cs.area.chromaFormat;
  CodingUnit*                cu = cs.getCU(partitioner.chType);

  const Position lumaPos      = cu->Y().valid()
                                  ? cu->Y().pos()
                                  : recalcPosition(format, cu->chType, ChannelType::LUMA, cu->block(cu->chType).pos());
  bool topEdgeAvai = lumaPos.y > 0 && ((lumaPos.y % 4) == 0);
  bool leftEdgeAvai = lumaPos.x > 0 && ((lumaPos.x % 4) == 0);
  bool anyEdgeAvai = topEdgeAvai || leftEdgeAvai;
  cs.costDbOffset = 0;

  if ( calDist )
  {
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    ComponentID compStr = (CS::isDualITree(*cu->cs) && !isLuma(partitioner.chType)) ? COMPONENT_Cb : COMPONENT_Y;
    ComponentID compEnd = (CS::isDualITree(*cu->cs) && isLuma(partitioner.chType)) || !isChromaEnabled(cs.area.chromaFormat)
                            ? COMPONENT_Y
                            : COMPONENT_Cr;
#else
    ComponentID compStr = ( cu->isSepTree() && !isLuma( partitioner.chType ) ) ? COMPONENT_Cb : COMPONENT_Y;
    ComponentID compEnd = (cu->isSepTree() && isLuma(partitioner.chType)) || !isChromaEnabled(cs.area.chromaFormat)
                            ? COMPONENT_Y
                            : COMPONENT_Cr;
#endif
    Distortion finalDistortion = 0;
    for ( int comp = compStr; comp <= compEnd; comp++ )
    {
      const ComponentID compID = ComponentID( comp );
      CPelBuf org = cs.getOrgBuf( compID );
      CPelBuf reco = cs.getRecoBuf( compID );
      finalDistortion += getDistortionDb(cs, org, reco, compID, cs.area.block(COMPONENT_Y), false);
    }
    //updated distortion
    cs.dist = finalDistortion;
  }

  if ( anyEdgeAvai && m_pcEncCfg->getUseEncDbOpt() )
  {
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    ComponentID compStr = (CS::isDualITree(*cu->cs) && !isLuma( partitioner.chType ) ) ? COMPONENT_Cb : COMPONENT_Y;
    ComponentID compEnd = (CS::isDualITree(*cu->cs) && isLuma(partitioner.chType)) || !isChromaEnabled(cs.area.chromaFormat)
                            ? COMPONENT_Y
                            : COMPONENT_Cr;
#else
    ComponentID compStr = ( cu->isSepTree() && !isLuma( partitioner.chType ) ) ? COMPONENT_Cb : COMPONENT_Y;
    ComponentID compEnd = (cu->isSepTree() && isLuma(partitioner.chType)) || !isChromaEnabled(cs.area.chromaFormat)
                            ? COMPONENT_Y
                            : COMPONENT_Cr;
#endif

    const UnitArea currCsArea = clipArea(cs.area, *cs.picture);

    PelStorage&          picDbBuf = m_deblockingFilter->getDbEncPicYuvBuffer();

    //deblock neighbour pixels
    const Size lumaSize = cu->Y().valid()
                            ? cu->Y().size()
                            : recalcSize(format, cu->chType, ChannelType::LUMA, cu->block(cu->chType).size());

    const int verOffset = lumaPos.y > 7 ? 8 : 4;
    const int horOffset = lumaPos.x > 7 ? 8 : 4;
    const UnitArea areaTop(  format, Area( lumaPos.x, lumaPos.y - verOffset, lumaSize.width, verOffset  ) );
    const UnitArea areaLeft( format, Area( lumaPos.x - horOffset, lumaPos.y, horOffset, lumaSize.height ) );
    for ( int compIdx = compStr; compIdx <= compEnd; compIdx++ )
    {
      ComponentID compId = (ComponentID)compIdx;

      //Copy current CU's reco to Deblock Pic Buffer
      const CompArea&  curCompArea = currCsArea.block( compId );
      picDbBuf.getBuf( curCompArea ).copyFrom( cs.getRecoBuf( curCompArea ) );
      if (cs.slice->getLmcsEnabledFlag() && m_pcReshape->getSliceReshaperInfo().getUseSliceReshaper() && isLuma(compId))
      {
        picDbBuf.getBuf( curCompArea ).rspSignal( m_pcReshape->getInvLUT() );
      }

      //left neighbour
      if ( leftEdgeAvai )
      {
        const CompArea&  compArea = areaLeft.block(compId);
        picDbBuf.getBuf( compArea ).copyFrom( cs.picture->getRecoBuf( compArea ) );
        if (cs.slice->getLmcsEnabledFlag() && m_pcReshape->getSliceReshaperInfo().getUseSliceReshaper() && isLuma(compId))
        {
          picDbBuf.getBuf( compArea ).rspSignal( m_pcReshape->getInvLUT() );
        }
      }
      //top neighbour
      if ( topEdgeAvai )
      {
        const CompArea&  compArea = areaTop.block( compId );
        picDbBuf.getBuf( compArea ).copyFrom( cs.picture->getRecoBuf( compArea ) );
        if (cs.slice->getLmcsEnabledFlag() && m_pcReshape->getSliceReshaperInfo().getUseSliceReshaper() && isLuma(compId))
        {
          picDbBuf.getBuf( compArea ).rspSignal( m_pcReshape->getInvLUT() );
        }
      }
    }

#if JVET_V0094_AF0112_BILATERAL_FILTER
    // Bilateral:
    // The CU itself, the above area and the area to the left have been copied into
    //     PelStorage&          picDbBuf = m_pcLoopFilter->getDbEncPicYuvBuffer();
    //  It is now possible to insert the code for bilateral filtering here.

    if (cs.pps->getUseBIF() && (!CS::isDualITree(cs) || isLuma(partitioner.chType)))
    {
      if (leftEdgeAvai && topEdgeAvai)
      {
        Pel* pDst = picDbBuf.bufs[COMPONENT_Y].buf
                    + (currCsArea.block(COMPONENT_Y).y - 1) * picDbBuf.bufs[COMPONENT_Y].stride
                    + currCsArea.block(COMPONENT_Y).x - 1;
        Pel* pSrc = cs.picture->getRecoBuf().bufs[COMPONENT_Y].buf
                    + (currCsArea.block(COMPONENT_Y).y - 1) * cs.picture->getRecoBuf().bufs[COMPONENT_Y].stride
                    + currCsArea.block(COMPONENT_Y).x - 1;
        if (cs.slice->getLmcsEnabledFlag() && m_pcReshape->getSliceReshaperInfo().getUseSliceReshaper())
        {
          *pDst = m_pcReshape->getInvLUT()[*pSrc];
        }
        else
        {
          *pDst = *pSrc;
        }
      }

      for (auto& currTU: CU::traverseTUs(*cu))
      {
        bool applyBIF = m_bilateralFilter->getApplyBIF(currTU, COMPONENT_Y);
        if (applyBIF)
        {
          CompArea&        compArea    = currTU.block(COMPONENT_Y);
          PelBuf           recBuf      = picDbBuf.getBuf(compArea);
          PelBuf           recIPredBuf = recBuf;
          std::vector<Pel> invLUT;
          m_bilateralFilter->bilateralFilterRDOdiamond5x5(COMPONENT_Y, recBuf, recBuf, recBuf, currTU.cu->qp,
                                                          recIPredBuf, cs.slice->clpRng(COMPONENT_Y), currTU, true,
                                                          false, &invLUT);
        }
      }
    }
#if JVET_X0071_CHROMA_BILATERAL_FILTER
    if (cs.pps->getUseChromaBIF())
    {
      bool applyChromaBIF = false;

      if (leftEdgeAvai && topEdgeAvai)
      {
        Pel* pDst = picDbBuf.bufs[COMPONENT_Cb].buf
                    + (currCsArea.block(COMPONENT_Cb).y - 1) * picDbBuf.bufs[COMPONENT_Cb].stride
                    + currCsArea.block(COMPONENT_Cb).x - 1;
        Pel* pSrc = cs.picture->getRecoBuf().bufs[COMPONENT_Cb].buf
                    + (currCsArea.block(COMPONENT_Cb).y - 1) * cs.picture->getRecoBuf().bufs[COMPONENT_Cb].stride
                    + currCsArea.block(COMPONENT_Cb).x - 1;
        *pDst = *pSrc;

        pDst = picDbBuf.bufs[COMPONENT_Cr].buf
               + (currCsArea.block(COMPONENT_Cr).y - 1) * picDbBuf.bufs[COMPONENT_Cr].stride
               + currCsArea.block(COMPONENT_Cr).x - 1;
        pSrc = cs.picture->getRecoBuf().bufs[COMPONENT_Cr].buf
               + (currCsArea.block(COMPONENT_Cr).y - 1) * cs.picture->getRecoBuf().bufs[COMPONENT_Cr].stride
               + currCsArea.block(COMPONENT_Cr).x - 1;
        *pDst = *pSrc;
      }

      for (auto& currTU: CU::traverseTUs(*cu))
      {
        for (int compIdx = COMPONENT_Cb; compIdx < MAX_NUM_COMPONENT; compIdx++)
        {
          ComponentID compID = ComponentID(compIdx);
          applyChromaBIF = m_bilateralFilter->getApplyBIF(currTU, compID);
          if (applyChromaBIF)
          {
            CompArea& compArea    = currTU.block(compID);
            PelBuf    recBuf      = picDbBuf.getBuf(compArea);
            PelBuf    recIPredBuf = recBuf;
            m_bilateralFilter->bilateralFilterRDOdiamond5x5(compID, recBuf, recBuf, recBuf, currTU.cu->qp, recIPredBuf,
                                                            cs.slice->clpRng(compID), currTU, true);
          }
        }
      }
    }
#endif
#endif
    //deblock
    if ( leftEdgeAvai )
    {
      m_deblockingFilter->resetFilterLengths();
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION || JVET_AK0121_LOOPFILTERS_OFFSET_REFINEMENT
      m_deblockingFilter->deblockCu( *cu, DeblockingFilter::EdgeDir::VER, false, picDbBuf);
#else
      m_deblockingFilter->deblockCu(*cu, DeblockingFilter::EdgeDir::VER);
#endif
    }

    if (topEdgeAvai)
    {
      m_deblockingFilter->resetFilterLengths();
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION || JVET_AK0121_LOOPFILTERS_OFFSET_REFINEMENT
      m_deblockingFilter->deblockCu( *cu, DeblockingFilter::EdgeDir::HOR, false, picDbBuf);
#else
      m_deblockingFilter->deblockCu(*cu, DeblockingFilter::EdgeDir::HOR);
#endif
    }

    //update current CU SSE
    Distortion distCur = 0;
    for ( int compIdx = compStr; compIdx <= compEnd; compIdx++ )
    {
      ComponentID compId = (ComponentID)compIdx;
      CPelBuf reco = picDbBuf.getBuf( currCsArea.block( compId ) );
      CPelBuf org = cs.getOrgBuf( compId );
      distCur += getDistortionDb(cs, org, reco, compId, currCsArea.block(COMPONENT_Y), true);
    }

    //calculate difference between DB_before_SSE and DB_after_SSE for neighbouring CUs
    Distortion distBeforeDb = 0, distAfterDb = 0;
    for (int compIdx = compStr; compIdx <= compEnd; compIdx++)
    {
      ComponentID compId = (ComponentID)compIdx;
      if ( leftEdgeAvai )
      {
        const CompArea&  compArea = areaLeft.block( compId );
        CPelBuf org = cs.picture->getOrigBuf( compArea );
        CPelBuf reco = cs.picture->getRecoBuf( compArea );
        CPelBuf recoDb = picDbBuf.getBuf( compArea );
        distBeforeDb += getDistortionDb(cs, org, reco, compId, areaLeft.block(COMPONENT_Y), false);
        distAfterDb += getDistortionDb(cs, org, recoDb, compId, areaLeft.block(COMPONENT_Y), true);
      }
      if ( topEdgeAvai )
      {
        const CompArea&  compArea = areaTop.block( compId );
        CPelBuf org = cs.picture->getOrigBuf( compArea );
        CPelBuf reco = cs.picture->getRecoBuf( compArea );
        CPelBuf recoDb = picDbBuf.getBuf( compArea );
        distBeforeDb += getDistortionDb(cs, org, reco, compId, areaTop.block(COMPONENT_Y), false);
        distAfterDb += getDistortionDb(cs, org, recoDb, compId, areaTop.block(COMPONENT_Y), true);
      }
    }

    //updated cost
    int64_t distTmp = distCur - cs.dist + distAfterDb - distBeforeDb;
    const int sign    = sgn2(distTmp);
    distTmp = distTmp < 0 ? -distTmp : distTmp;
    cs.costDbOffset = sign * m_pcRdCost->calcRdCost( 0, distTmp );
  }

  m_deblockingFilter->setEnc( false );
}

Distortion EncCu::getDistortionDb( CodingStructure &cs, CPelBuf org, CPelBuf reco, ComponentID compID, const CompArea& compArea, bool afterDb )
{
  Distortion dist = 0;
#if WCG_EXT
  m_pcRdCost->setChromaFormat(cs.sps->getChromaFormatIdc());
  CPelBuf orgLuma = cs.picture->getOrigBuf(compArea);
  if (m_pcEncCfg->getLumaLevelToDeltaQPMapping().isEnabled() || (
    m_pcEncCfg->getLmcs() && (cs.slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())))
  {
    if ( compID == COMPONENT_Y && !afterDb && !m_pcEncCfg->getLumaLevelToDeltaQPMapping().isEnabled())
    {
      CompArea tmpArea(COMPONENT_Y, cs.area.chromaFormat, Position(0, 0), compArea.size());
      PelBuf   tmpRecLuma = m_tmpStorageCtu->getBuf(tmpArea);
      tmpRecLuma.copyFrom( reco );
      tmpRecLuma.rspSignal( m_pcReshape->getInvLUT() );
      dist += m_pcRdCost->getDistPart(org, tmpRecLuma, cs.sps->getBitDepth(toChannelType(compID)), compID,
                                      DFuncWtd::SSE_WTD, orgLuma);
    }
    else
    {
      dist += m_pcRdCost->getDistPart(org, reco, cs.sps->getBitDepth(toChannelType(compID)), compID,
                                      DFuncWtd::SSE_WTD, orgLuma);
    }
  }
  else if (m_pcEncCfg->getLmcs() && cs.slice->getLmcsEnabledFlag() && cs.slice->isIntra()) //intra slice
  {
    if ( compID == COMPONENT_Y && afterDb )
    {
      CompArea tmpArea(COMPONENT_Y, cs.area.chromaFormat, Position(0, 0), compArea.size());
      PelBuf   tmpRecLuma = m_tmpStorageCtu->getBuf(tmpArea);
      tmpRecLuma.copyFrom( reco );
      tmpRecLuma.rspSignal( m_pcReshape->getFwdLUT() );
      dist += m_pcRdCost->getDistPart(org, tmpRecLuma, cs.sps->getBitDepth(toChannelType(compID)), compID, DFunc::SSE);
    }
    else
    {
      if ((isChroma(compID) && m_pcEncCfg->getReshapeIntraCMD()))
      {
        dist += m_pcRdCost->getDistPart(org, reco, cs.sps->getBitDepth(toChannelType(compID)), compID,
                                        DFuncWtd::SSE_WTD, orgLuma);
      }
      else
      {
        dist += m_pcRdCost->getDistPart(org, reco, cs.sps->getBitDepth(toChannelType(compID)), compID, DFunc::SSE);
      }
    }
  }
  else
#endif
  {
    dist = m_pcRdCost->getDistPart(org, reco, cs.sps->getBitDepth(toChannelType(compID)), compID, DFunc::SSE);
  }
  return dist;
}

void EncCu::xEncodeInterResidual(CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &partitioner,
                                 const EncTestMode &encTestMode, int residualPass, bool *bestHasNonResi,
                                 double *equBcwCost
#if MERGE_RDO_SPEED_UP
  ,double* curRdCost
#endif 
)
{
  CodingUnit*            cu        = tempCS->getCU( partitioner.chType );
  double   bestCostInternal        = MAX_DOUBLE;
  double           bestCost        = bestCS->cost;
  double           bestCostBegin   = bestCS->cost;
  CodingUnit*      prevBestCU      = bestCS->getCU( partitioner.chType );
  uint8_t          prevBestSbt     = ( prevBestCU == nullptr ) ? 0 : prevBestCU->sbtInfo;
#if JVET_AA0133_INTER_MTS_OPT
  bool             prevBestMts     = ( prevBestCU == nullptr ) ? 0 : (prevBestCU->firstTU->mtsIdx[COMPONENT_Y] > MtsType::SKIP) ? true : false;
#endif
#if JVET_AG0061_INTER_LFNST_NSPT
  bool             prevBestLN      = ( prevBestCU == nullptr ) ? 0 : prevBestCU->lfnstIdx ? true : false;
#endif
  bool              swapped        = false; // avoid unwanted data copy
  bool             reloadCU        = false;

#if INTER_CCCM
  static Pel bufPredBackup[ MAX_CU_SIZE * MAX_CU_SIZE * 3 ] ;

  UnitBuf<Pel> predBackup(cu->chromaFormat, cu->blocks[0], bufPredBackup);
  predBackup.copyFrom(tempCS->getPredBuf());
#endif


  const PredictionUnit& pu = *cu->firstPU;

  // Check whether MV and MVD are in valid range
  for (int refList = 0; refList < NUM_REF_PIC_LIST_01; refList++)
  {
    if (pu.refIdx[refList] >= 0)
    {
      if (!cu->affine)
      {
        if (!pu.mv[refList].isInRange())
        {
          return;
        }

        Mv signaledMvd = pu.mvd[refList];
        signaledMvd.changeTransPrecInternal2Amvr(cu->imv);

        if (!signaledMvd.isInRangeDelta())
        {
          return;
        }
      }
      else
      {
        for (int ctrlP = cu->getNumAffineMvs() - 1; ctrlP >= 0; ctrlP--)
        {
          if (!pu.mvAffi[refList][ctrlP].isInRange())
          {
            return;
          }

          Mv signaledMvd = pu.mvdAffi[refList][ctrlP];
          signaledMvd.changeAffinePrecInternal2Amvr(cu->imv);

          if (!signaledMvd.isInRangeDelta())
          {
            return;
          }
        }
      }
    }
  }

  if (m_pcEncCfg->getEncILOpt())
  {
    tempCS->useInterlayerRef = pu.checkUseInterLayerRef();
  }

  const bool mtsAllowed = tempCS->sps->getExplicitMtsInterEnabled() && CU::isInter(*cu)
#if JVET_AA0133_INTER_MTS_OPT
                           && partitioner.currArea().lwidth() <= tempCS->sps->getInterMtsMaxSize()
                           && partitioner.currArea().lheight() <= tempCS->sps->getInterMtsMaxSize();
  m_pcInterSearch->setBestCost(bestCS->cost);
  cu->mtsFlag = false;
#else
                          && partitioner.currArea().lwidth() <= MTS_INTER_MAX_CU_SIZE
                          && partitioner.currArea().lheight() <= MTS_INTER_MAX_CU_SIZE;
#endif
  #if JVET_AG0061_INTER_LFNST_NSPT
  cu->lfnstFlag           = false;
  cu->lfnstIdx            = 0;
#if JVET_AI0050_INTER_MTSS
  cu->lfnstIntra          = 0;
#endif
  const bool lfnstAllowed = CU::isLfnstEnabled(*cu)
                            && partitioner.currArea().lwidth() <= tempCS->sps->getMaxTbSize()
                            && partitioner.currArea().lheight() <= tempCS->sps->getMaxTbSize();
#endif
  uint8_t sbtAllowed = cu->checkAllowedSbt();
  //SBT resolution-dependent fast algorithm: not try size-64 SBT in RDO for low-resolution sequences (now resolution below HD)
  if( tempCS->pps->getPicWidthInLumaSamples() < (uint32_t)m_pcEncCfg->getSbtFast64WidthTh() )
  {
    sbtAllowed = ((cu->lwidth() > 32 || cu->lheight() > 32)) ? 0 : sbtAllowed;
  }

  uint8_t numRDOTried = 0;
  Distortion sbtOffDist = 0;
  bool    sbtOffRootCbf = 0;
  double  sbtOffCost      = MAX_DOUBLE;
  double  currBestCost = MAX_DOUBLE;
#if JVET_AA0133_INTER_MTS_OPT
  double  mtsOffCost = MAX_DOUBLE;
#endif
#if JVET_AG0061_INTER_LFNST_NSPT
  double  LNOffCost = MAX_DOUBLE;
#endif
  bool    doPreAnalyzeResi = ( sbtAllowed || mtsAllowed ) && residualPass == 0;

  m_pcInterSearch->initTuAnalyzer();
  if( doPreAnalyzeResi )
  {
    m_pcInterSearch->calcMinDistSbt( *tempCS, *cu, sbtAllowed );
  }

  auto    slsSbt = dynamic_cast<SaveLoadEncInfoSbt*>( m_modeCtrl );
  int     slShift = 4 + std::min( (int)gp_sizeIdxInfo->idxFrom( cu->lwidth() ) + (int)gp_sizeIdxInfo->idxFrom( cu->lheight() ), 9 );
  Distortion curPuSse = m_pcInterSearch->getEstDistSbt( NUMBER_SBT_MODE );
  uint8_t currBestSbt = 0;
  auto       currBestTrs = MtsType::NONE;
  uint8_t histBestSbt = MAX_UCHAR;
  auto       histBestTrs = MtsType::NONE;
  m_pcInterSearch->setHistBestTrs(MAX_UCHAR, MtsType::NONE);
  if( doPreAnalyzeResi )
  {
    if( m_pcInterSearch->getSkipSbtAll() && !mtsAllowed ) //emt is off
    {
      histBestSbt = 0; //try DCT2
      m_pcInterSearch->setHistBestTrs( histBestSbt, histBestTrs );
    }
    else
    {
      assert( curPuSse != std::numeric_limits<uint64_t>::max() );
      SaveLoadEncInfoSbt::BestSbt compositeSbtTrs = slsSbt->findBestSbt(cu->cs->area, (uint32_t) (curPuSse >> slShift));

      histBestSbt = compositeSbtTrs.sbt;
      histBestTrs = compositeSbtTrs.trs;
      if( m_pcInterSearch->getSkipSbtAll() && CU::isSbtMode( histBestSbt ) ) //special case, skip SBT when loading SBT
      {
        histBestSbt = 0; //try DCT2
      }
      m_pcInterSearch->setHistBestTrs( histBestSbt, histBestTrs );
    }
  }

  {
    if( reloadCU )
    {
      if( bestCost == bestCS->cost ) //The first EMT pass didn't become the bestCS, so we clear the TUs generated
      {
        tempCS->clearTUs();
      }
      else if( false == swapped )
      {
        tempCS->initStructData( encTestMode.qp );
        tempCS->copyStructure( *bestCS, partitioner.chType );
#if INTER_CCCM
        tempCS->getPredBuf().copyFrom(predBackup);
#else
        tempCS->getPredBuf().copyFrom( bestCS->getPredBuf() );
#endif
        bestCost = bestCS->cost;
        cu       = tempCS->getCU( partitioner.chType );
        swapped = true;
      }
      else
      {
        tempCS->clearTUs();
        bestCost = bestCS->cost;
        cu       = tempCS->getCU( partitioner.chType );
      }

      //we need to restart the distortion for the new tempCS, the bit count and the cost
      tempCS->dist     = 0;
      tempCS->fracBits = 0;
      tempCS->cost     = MAX_DOUBLE;
      tempCS->costDbOffset = 0;
    }

    reloadCU    = true; // enable cu reloading
    cu->skip    = false;
    cu->sbtInfo = 0;
#if JVET_AG0061_INTER_LFNST_NSPT
    cu->lfnstFlag = false;
    cu->lfnstIdx = 0;
#if JVET_AI0050_INTER_MTSS
    cu->lfnstIntra = 0;
#endif
#endif
    const bool skipResidual = residualPass == 1;
    if( skipResidual || histBestSbt == MAX_UCHAR || !CU::isSbtMode( histBestSbt ) )
    {
#if INTER_CCCM
      tempCS->getPredBuf().copyFrom(predBackup);
#endif
      m_pcInterSearch->encodeResAndCalcRdInterCU(*tempCS, partitioner, skipResidual);
      if (tempCS->slice->getSPS()->getUseColorTrans())
      {
        bestCS->tmpColorSpaceCost       = tempCS->tmpColorSpaceCost;
        bestCS->firstColorSpaceSelected = tempCS->firstColorSpaceSelected;
      }
#if JVET_AA0133_INTER_MTS_OPT
      numRDOTried += 1;
#else
      numRDOTried += mtsAllowed ? 2 : 1;
#endif
      xEncodeDontSplit(*tempCS, partitioner);

      xCheckDQP(*tempCS, partitioner);
      xCheckChromaQPOffset(*tempCS, partitioner);

      if (nullptr != bestHasNonResi && (bestCostInternal > tempCS->cost))
      {
        bestCostInternal = tempCS->cost;
        if (!(tempCS->getPU(partitioner.chType)->ciipFlag))
          *bestHasNonResi = !cu->rootCbf;
      }

      if (cu->rootCbf == false)
      {
        if (tempCS->getPU(partitioner.chType)->ciipFlag)
        {
          tempCS->cost         = MAX_DOUBLE;
          tempCS->costDbOffset = 0;
          return;
        }
      }
      currBestCost  = tempCS->cost;
      sbtOffCost    = tempCS->cost;
      sbtOffDist    = tempCS->dist;
      sbtOffRootCbf = cu->rootCbf;
      currBestSbt   = CU::getSbtInfo(cu->firstTU->mtsIdx[COMPONENT_Y] > MtsType::SKIP ? SBT_OFF_MTS : SBT_OFF_DCT, 0);
      currBestTrs   = cu->firstTU->mtsIdx[COMPONENT_Y];

#if WCG_EXT
      DTRACE_MODE_COST(*tempCS, m_pcRdCost->getLambda(true));
#else
      DTRACE_MODE_COST(*tempCS, m_pcRdCost->getLambda());
#endif
#if MERGE_RDO_SPEED_UP
      if (curRdCost)
      {
        *curRdCost = MIN(*curRdCost, tempCS->cost);
      }
#endif 
      xCheckBestMode(tempCS, bestCS, partitioner, encTestMode);
    }

    uint8_t numSbtRdo = CU::numSbtModeRdo( sbtAllowed );
    //early termination if all SBT modes are not allowed
    //normative
    if( !sbtAllowed || skipResidual )
    {
      numSbtRdo = 0;
    }
    //fast algorithm
    if( ( histBestSbt != MAX_UCHAR && !CU::isSbtMode( histBestSbt ) ) || m_pcInterSearch->getSkipSbtAll() )
    {
      numSbtRdo = 0;
    }
    if( bestCost != MAX_DOUBLE && sbtOffCost != MAX_DOUBLE )
    {
      double th = 1.07;
      if( !( prevBestSbt == 0 || m_sbtCostSave[0] == MAX_DOUBLE ) )
      {
        assert( m_sbtCostSave[1] <= m_sbtCostSave[0] );
        th *= ( m_sbtCostSave[0] / m_sbtCostSave[1] );
      }
      if( sbtOffCost > bestCost * th )
      {
        numSbtRdo = 0;
      }
    }
    if( !sbtOffRootCbf && sbtOffCost != MAX_DOUBLE )
    {
      double th = Clip3( 0.05, 0.55, ( 27 - cu->qp ) * 0.02 + 0.35 );
      if( sbtOffCost < m_pcRdCost->calcRdCost( ( cu->lwidth() * cu->lheight() ) << SCALE_BITS, 0 ) * th )
      {
        numSbtRdo = 0;
      }
    }

    if( histBestSbt != MAX_UCHAR && numSbtRdo != 0 )
    {
      numSbtRdo = 1;
      m_pcInterSearch->initSbtRdoOrder( CU::getSbtMode( CU::getSbtIdx( histBestSbt ), CU::getSbtPos( histBestSbt ) ) );
    }
#if JVET_AI0050_SBT_LFNST
    std::vector<TrCost> trCosts;
    double costSbt[NUMBER_SBT_MODE];
    bool   skipCurSbt[NUMBER_SBT_MODE];
    std::fill_n(costSbt, NUMBER_SBT_MODE, MAX_DOUBLE);
    std::fill_n(skipCurSbt, NUMBER_SBT_MODE, true);

    const int32_t iPicSize = pu.cu->slice->getPic()->lumaSize().area();
    bool iPicSizeCondition = iPicSize < 4096000;
    for (int lfnstIdx = 0; lfnstIdx < (tempCS->sps->getUseSbtLfnst() ? 2 : 1); lfnstIdx++)
    {
      if (lfnstIdx && prevBestSbt == 0 && trCosts[0].second != MAX_DOUBLE && trCosts[0].second != std::numeric_limits<int>::max() && iPicSizeCondition) // 4096000 = 2560 * 1600
      {
        double th = 1.04; 
        if (trCosts[0].second > bestCS->cost * th)
        {
          continue;
        }
      }
#endif
    for( int sbtModeIdx = 0; sbtModeIdx < numSbtRdo; sbtModeIdx++ )
    {
#if JVET_AI0050_SBT_LFNST
      if (lfnstIdx && skipCurSbt[sbtModeIdx] && iPicSizeCondition)
      {
        continue;
      }
#endif
      uint8_t sbtMode = m_pcInterSearch->getSbtRdoOrder( sbtModeIdx );
      uint8_t sbtIdx = CU::getSbtIdxFromSbtMode( sbtMode );
      uint8_t sbtPos = CU::getSbtPosFromSbtMode( sbtMode );

      //fast algorithm (early skip, save & load)
      if( histBestSbt == MAX_UCHAR )
      {
        uint8_t skipCode = m_pcInterSearch->skipSbtByRDCost( cu->lwidth(), cu->lheight(), cu->mtDepth, sbtIdx, sbtPos, bestCS->cost, sbtOffDist, sbtOffCost, sbtOffRootCbf );
        if( skipCode != MAX_UCHAR )
        {
          continue;
        }

        if( sbtModeIdx > 0 )
        {
          uint8_t prevSbtMode = m_pcInterSearch->getSbtRdoOrder( sbtModeIdx - 1 );
          //make sure the prevSbtMode is the same size as the current SBT mode (otherwise the estimated dist may not be comparable)
          if( CU::isSameSbtSize( prevSbtMode, sbtMode ) )
          {
            Distortion currEstDist = m_pcInterSearch->getEstDistSbt( sbtMode );
            Distortion prevEstDist = m_pcInterSearch->getEstDistSbt( prevSbtMode );
            if( currEstDist > prevEstDist * 1.15 )
            {
              continue;
            }
          }
        }
      }

      //init tempCS and TU
      if( bestCost == bestCS->cost ) //The first EMT pass didn't become the bestCS, so we clear the TUs generated
      {
        tempCS->clearTUs();
      }
      else if( false == swapped )
      {
        tempCS->initStructData( encTestMode.qp );
        tempCS->copyStructure( *bestCS, partitioner.chType );
#if INTER_CCCM
        tempCS->getPredBuf().copyFrom(predBackup);
#else
        tempCS->getPredBuf().copyFrom( bestCS->getPredBuf() );
#endif
        bestCost = bestCS->cost;
        cu = tempCS->getCU( partitioner.chType );
        swapped = true;
      }
      else
      {
        tempCS->clearTUs();
        bestCost = bestCS->cost;
        cu = tempCS->getCU( partitioner.chType );
      }

      //we need to restart the distortion for the new tempCS, the bit count and the cost
      tempCS->dist = 0;
      tempCS->fracBits = 0;
      tempCS->cost = MAX_DOUBLE;
      cu->skip = false;
#if JVET_AG0061_INTER_LFNST_NSPT && DERIVE_VIPM
#if JVET_AI0050_SBT_LFNST
      cu->lfnstFlag = lfnstIdx;
      if (cu->lfnstFlag)
      {
        Position pos(0, 0);
        Size size(0, 0);
        CU::getSbtPosAndSize(*cu, pos, size, sbtMode);
        PelBuf subBuf = cu->cs->getPredBuf(*cu->firstPU).Y().subBuf(pos, size);
        cu->dimdDerivedIntraDir = m_pcIntraSearch->deriveIpmForTransform(*cu, subBuf
#if JVET_AI0050_INTER_MTSS
          , cu->dimdDerivedIntraDir2nd
#endif
        , true
        );
      }
#else
      cu->lfnstFlag = false;
#endif
      cu->lfnstIdx = 0;
#if JVET_AI0050_INTER_MTSS
      cu->lfnstIntra = 0;
#endif
#endif
      //set SBT info
      cu->setSbtIdx( sbtIdx );
      cu->setSbtPos( sbtPos );

#if INTER_CCCM
      tempCS->getPredBuf().copyFrom(predBackup);
#endif
      //try residual coding
#if JVET_AI0050_SBT_LFNST
      bool isValid = m_pcInterSearch->encodeResAndCalcRdInterCU(*tempCS, partitioner, skipResidual);
#else
      m_pcInterSearch->encodeResAndCalcRdInterCU(*tempCS, partitioner, skipResidual);
#endif
#if JVET_AI0050_SBT_LFNST
      if (isValid || !cu->lfnstFlag)
      {
#endif
      if (tempCS->slice->getSPS()->getUseColorTrans())
      {
        bestCS->tmpColorSpaceCost = tempCS->tmpColorSpaceCost;
        bestCS->firstColorSpaceSelected = tempCS->firstColorSpaceSelected;
      }
      numRDOTried++;

      xEncodeDontSplit( *tempCS, partitioner );

      xCheckDQP( *tempCS, partitioner );
      xCheckChromaQPOffset( *tempCS, partitioner );

      if (nullptr != bestHasNonResi && (bestCostInternal > tempCS->cost))
      {
        bestCostInternal = tempCS->cost;
        if( !( tempCS->getPU( partitioner.chType )->ciipFlag ) )
          *bestHasNonResi = !cu->rootCbf;
      }
      if( tempCS->cost < currBestCost )
      {
        currBestSbt = cu->sbtInfo;
#if JVET_AJ0260_SBT_CORNER_MODE
        currBestTrs = tempCS->tus[ cu->getSbtTuIdx() ]->mtsIdx[ COMPONENT_Y ];
#else
        currBestTrs = tempCS->tus[cu->sbtInfo ? cu->getSbtPos() : 0]->mtsIdx[COMPONENT_Y];
#endif
        CHECKD(currBestTrs != MtsType::DCT2_DCT2 && currBestTrs != MtsType::SKIP, "Wrong currBestTrs" );
        currBestCost = tempCS->cost;
      }
#if JVET_AI0050_SBT_LFNST
      if (lfnstIdx == 0)
      {
        costSbt[sbtModeIdx] = tempCS->cost;
      }
#endif
#if WCG_EXT
      DTRACE_MODE_COST( *tempCS, m_pcRdCost->getLambda( true ) );
#else
      DTRACE_MODE_COST( *tempCS, m_pcRdCost->getLambda() );
#endif
#if MERGE_RDO_SPEED_UP
     if (curRdCost)
     {
       *curRdCost = MIN(*curRdCost, tempCS->cost);
     }
#endif 
      xCheckBestMode( tempCS, bestCS, partitioner, encTestMode );
#if JVET_AI0050_SBT_LFNST
      }
      }
      if (lfnstIdx == 0)
      {
        for (int i = 0; i < NUMBER_SBT_MODE; i++)
        {
          trCosts.push_back(TrCost(i, int(std::min<double>(costSbt[i], std::numeric_limits<int>::max()))));
        }
        std::stable_sort(trCosts.begin(), trCosts.end(), [](const TrCost  l, const TrCost r) {return l.second < r.second; });
        for (int i = 0; i < NUM_SBT_LFNST_RDO; i++)
        {
          if (trCosts[i].second != MAX_DOUBLE && trCosts[i].second != std::numeric_limits<int>::max())
          {
            double th = 1.1;
            if (i == 0 || (i > 0 && (trCosts[i].second < th * trCosts[0].second)))
            {
              skipCurSbt[trCosts[i].first] = false;
            }
          }
        }
      }
#endif
    }
#if JVET_AA0133_INTER_MTS_OPT
    if (!skipResidual && mtsAllowed)
    {
#if !JVET_AG0061_INTER_LFNST_NSPT
      if (bestCost == bestCS->cost) //The first EMT pass didn't become the bestCS, so we clear the TUs generated
      {
        tempCS->clearTUs();
      }
      else if (false == swapped)
      {
        tempCS->initStructData(encTestMode.qp);
        tempCS->copyStructure(*bestCS, partitioner.chType);
#if INTER_CCCM
        tempCS->getPredBuf().copyFrom(predBackup);
#else
        tempCS->getPredBuf().copyFrom(bestCS->getPredBuf());
#endif
        bestCost = bestCS->cost;
        cu = tempCS->getCU(partitioner.chType);
        swapped = true;
      }
      else
      {
        tempCS->clearTUs();
        bestCost = bestCS->cost;
        cu = tempCS->getCU(partitioner.chType);
      }

      //we need to restart the distortion for the new tempCS, the bit count and the cost
      tempCS->dist = 0;
      tempCS->fracBits = 0;
      tempCS->cost = MAX_DOUBLE;
      tempCS->costDbOffset = 0;
      cu->skip = false;
      cu->sbtInfo = 0;
      cu->mtsFlag = true;
#endif
      m_pcInterSearch->setBestCost(bestCS->cost);
      mtsOffCost = currBestCost;
      bool testMts = true;
      if (bestCost != MAX_DOUBLE && mtsOffCost != MAX_DOUBLE)
      {
        double th = 1.07;
        if (!(prevBestMts == 0 || m_mtsCostSave == MAX_DOUBLE))
        {
          assert(m_sbtCostSave[1] <= m_mtsCostSave);
          th *= (m_mtsCostSave / m_sbtCostSave[1]);
        }
        if (mtsOffCost > bestCost * th)
        {
          testMts = false;
        }
      }
      if (testMts)
      {
#if JVET_AG0061_INTER_LFNST_NSPT
        if (bestCost == bestCS->cost)   // The first EMT pass didn't become the bestCS, so we clear the TUs generated
        {
          tempCS->clearTUs();
        }
        else if (false == swapped)
        {
          tempCS->initStructData(encTestMode.qp);
          tempCS->copyStructure(*bestCS, partitioner.chType);
#if INTER_CCCM
          tempCS->getPredBuf().copyFrom(predBackup);
#else
          tempCS->getPredBuf().copyFrom(bestCS->getPredBuf());
#endif
          bestCost = bestCS->cost;
          cu       = tempCS->getCU(partitioner.chType);
          swapped  = true;
        }
        else
        {
          tempCS->clearTUs();
          bestCost = bestCS->cost;
          cu       = tempCS->getCU(partitioner.chType);
        }

        // we need to restart the distortion for the new tempCS, the bit count and the cost
        tempCS->dist         = 0;
        tempCS->fracBits     = 0;
        tempCS->cost         = MAX_DOUBLE;
        tempCS->costDbOffset = 0;
        cu->skip             = false;
        cu->sbtInfo          = 0;
        cu->mtsFlag          = true;
        cu->lfnstFlag        = false;
        cu->lfnstIdx         = 0;
#if JVET_AI0050_INTER_MTSS
        cu->lfnstIntra       = 0;
#endif
#endif

#if INTER_CCCM
        tempCS->getPredBuf().copyFrom(predBackup);
#endif
        //try residual coding
        bool isValid = m_pcInterSearch->encodeResAndCalcRdInterCU(*tempCS, partitioner, skipResidual);
        if (isValid)
        {
          if (tempCS->slice->getSPS()->getUseColorTrans())
          {
            bestCS->tmpColorSpaceCost = tempCS->tmpColorSpaceCost;
            bestCS->firstColorSpaceSelected = tempCS->firstColorSpaceSelected;
          }
          numRDOTried++;

          xEncodeDontSplit(*tempCS, partitioner);

          xCheckDQP(*tempCS, partitioner);
          xCheckChromaQPOffset(*tempCS, partitioner);

          if (NULL != bestHasNonResi && (bestCostInternal > tempCS->cost))
          {
            bestCostInternal = tempCS->cost;
            if (!(tempCS->getPU(partitioner.chType)->ciipFlag))
            {
              *bestHasNonResi = !cu->rootCbf;
            }
          }
          if (cu->rootCbf == false)
          {
            if (tempCS->getPU(partitioner.chType)->ciipFlag)
            {
              tempCS->cost = MAX_DOUBLE;
              tempCS->costDbOffset = 0;
              return;
            }
          }
          if (tempCS->cost < currBestCost)
          {
            currBestCost = tempCS->cost;
            sbtOffCost = tempCS->cost;
            sbtOffDist = tempCS->dist;
            sbtOffRootCbf = cu->rootCbf;
            currBestSbt = CU::getSbtInfo(cu->firstTU->mtsIdx[COMPONENT_Y] > MtsType::SKIP ? SBT_OFF_MTS : SBT_OFF_DCT, 0);
            currBestTrs = cu->firstTU->mtsIdx[COMPONENT_Y];
          }
#if WCG_EXT
          DTRACE_MODE_COST(*tempCS, m_pcRdCost->getLambda(true));
#else
          DTRACE_MODE_COST(*tempCS, m_pcRdCost->getLambda());
#endif
#if MERGE_RDO_SPEED_UP
          if (curRdCost)
          {
            *curRdCost = MIN(*curRdCost, tempCS->cost);
          }
#endif 
          xCheckBestMode(tempCS, bestCS, partitioner, encTestMode);
        }
      }
    }
#endif
    if( bestCostBegin != bestCS->cost )
    {
      m_sbtCostSave[0] = sbtOffCost;
      m_sbtCostSave[1] = currBestCost;
#if JVET_AA0133_INTER_MTS_OPT
      m_mtsCostSave = mtsOffCost;
#endif
    }
#if JVET_AG0061_INTER_LFNST_NSPT
    if (!skipResidual && lfnstAllowed)
    {
      /*fast algorithm*/
      LNOffCost = currBestCost;
      bool testLN = true;
      if (bestCost != MAX_DOUBLE && LNOffCost != MAX_DOUBLE)
      {
#if JVET_AH0103_LOW_DELAY_LFNST_NSPT
        double th = m_pcEncCfg->getUseFastInterLfnst() ? 1.01 : std::max((1.0 + 1.0 / sqrt(cu->lwidth() * cu->lheight())), 1.07);
#else
        double th = std::max((1.0 + 1.0 / sqrt(cu->lwidth() * cu->lheight())), 1.07);
#endif
        if (!(prevBestLN == 0 || m_LNCostSave == MAX_DOUBLE))
        {
          CHECK(m_sbtCostSave[1] > m_LNCostSave, "Wrong SBT cost");
          th *= (m_LNCostSave / m_sbtCostSave[1]);
        }
        if (LNOffCost > bestCost * th)
        {
          testLN = false;
        }
      }
      if (testLN)
      {
        if (bestCost == bestCS->cost)   // The first EMT pass didn't become the bestCS, so we clear the TUs generated
        {
          tempCS->clearTUs();
        }
        else if (false == swapped)
        {
          tempCS->initStructData(encTestMode.qp);
          tempCS->copyStructure(*bestCS, partitioner.chType);
#if INTER_CCCM
          tempCS->getPredBuf().copyFrom(predBackup);
#else
          tempCS->getPredBuf().copyFrom(bestCS->getPredBuf());
#endif
          bestCost = bestCS->cost;
          cu = tempCS->getCU(partitioner.chType);
          swapped = true;
        }
        else
        {
          tempCS->clearTUs();
          bestCost = bestCS->cost;
          cu       = tempCS->getCU(partitioner.chType);
        }
#if DERIVE_VIPM
        PelBuf predBuf = cu->cs->getPredBuf(*cu->firstPU).Y();
        cu->dimdDerivedIntraDir = m_pcIntraSearch->deriveIpmForTransform(*cu, predBuf
#if JVET_AI0050_INTER_MTSS
          , cu->dimdDerivedIntraDir2nd
#endif
        , true
        );
#endif
        // we need to restart the distortion for the new tempCS, the bit count and the cost
        tempCS->dist         = 0;
        tempCS->fracBits     = 0;
        tempCS->cost         = MAX_DOUBLE;
        tempCS->costDbOffset = 0;
        cu->skip             = false;
        cu->sbtInfo          = 0;
        cu->mtsFlag          = false;
        cu->lfnstFlag        = true;
        cu->lfnstIdx         = 0;
#if JVET_AI0050_INTER_MTSS
        cu->lfnstIntra       = 0;
#endif
        m_pcInterSearch->setBestCost(bestCS->cost);

#if INTER_CCCM
          tempCS->getPredBuf().copyFrom(predBackup);
#endif

        // try residual coding
        bool isValid = m_pcInterSearch->encodeResAndCalcRdInterCU(*tempCS, partitioner, skipResidual);
        if (isValid)
        {
          if (tempCS->slice->getSPS()->getUseColorTrans())
          {
            bestCS->tmpColorSpaceCost       = tempCS->tmpColorSpaceCost;
            bestCS->firstColorSpaceSelected = tempCS->firstColorSpaceSelected;
          }
          numRDOTried++;

          xEncodeDontSplit(*tempCS, partitioner);

          xCheckDQP(*tempCS, partitioner);
          xCheckChromaQPOffset(*tempCS, partitioner);

          if (NULL != bestHasNonResi && (bestCostInternal > tempCS->cost))
          {
            bestCostInternal = tempCS->cost;
            if (!(tempCS->getPU(partitioner.chType)->ciipFlag))
            {
              *bestHasNonResi = !cu->rootCbf;
            }
          }

#if JVET_AC0112_IBC_CIIP
          if ((tempCS->getCU(partitioner.chType))->skip && (tempCS->getCU(partitioner.chType))->firstPU->ibcCiipFlag)
          {
            tempCS->cost         = MAX_DOUBLE;
            tempCS->costDbOffset = 0;
          }
#endif
          if (cu->rootCbf == false)
          {
            if (tempCS->getPU(partitioner.chType)->ciipFlag)
            {
              tempCS->cost         = MAX_DOUBLE;
              tempCS->costDbOffset = 0;
              return;
            }
          }
          if (tempCS->cost < currBestCost)
          {
            currBestCost = tempCS->cost;
            currBestSbt  = CU::getSbtInfo(SBT_OFF_MTS, 0);
          }

#if WCG_EXT
          DTRACE_MODE_COST(*tempCS, m_pcRdCost->getLambda(true));
#else
          DTRACE_MODE_COST(*tempCS, m_pcRdCost->getLambda());
#endif
#if MERGE_RDO_SPEED_UP
          if (curRdCost)
          {
            *curRdCost = MIN(*curRdCost, tempCS->cost);
          }
#endif 
          xCheckBestMode(tempCS, bestCS, partitioner, encTestMode);
        }
      }
      if (bestCostBegin != bestCS->cost)
      {
        m_sbtCostSave[1] = currBestCost;
        m_LNCostSave     = LNOffCost;
      }
    }
#endif
  } //end emt loop

  if( histBestSbt == MAX_UCHAR && doPreAnalyzeResi && numRDOTried > 1 )
  {
    slsSbt->saveBestSbt( cu->cs->area, (uint32_t)( curPuSse >> slShift ), currBestSbt, currBestTrs );
  }
  tempCS->cost = currBestCost;
  if( ETM_INTER_ME == encTestMode.type )
  {
    if (equBcwCost != nullptr)
    {
      if (tempCS->cost < (*equBcwCost) && cu->bcwIdx == BCW_DEFAULT)
      {
        ( *equBcwCost ) = tempCS->cost;
      }
    }
    else
    {
#if ENABLE_OBMC
      if (cu->obmcFlag)
#endif
      CHECK(equBcwCost == nullptr, "equBcwCost == nullptr");
    }
#if INTER_LIC
    if (!cu->licFlag)
    {
#endif
      if (tempCS->slice->getCheckLDC() && !cu->imv && cu->bcwIdx != BCW_DEFAULT && tempCS->cost < m_bestBcwCost[1])
      {
        if( tempCS->cost < m_bestBcwCost[0] )
        {
          m_bestBcwCost[1] = m_bestBcwCost[0];
          m_bestBcwCost[0] = tempCS->cost;
          m_bestBcwIdx[1] = m_bestBcwIdx[0];
          m_bestBcwIdx[0]  = cu->bcwIdx;
        }
        else
        {
          m_bestBcwCost[1] = tempCS->cost;
          m_bestBcwIdx[1]  = cu->bcwIdx;
        }
      }
#if INTER_LIC
    }
    m_pcInterSearch->m_fastLicCtrl.setBestAmvpRDBeforeLIC(*cu, currBestCost);
#endif
  }
}


void EncCu::xEncodeDontSplit( CodingStructure &cs, Partitioner &partitioner )
{
  m_CABACEstimator->resetBits();

  m_CABACEstimator->split_cu_mode( CU_DONT_SPLIT, cs, partitioner 
#if JVET_AI0087_BTCUS_RESTRICTION
    , false
#endif
  );

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if( partitioner.treeType == TREE_C )
  {
    CHECK( m_CABACEstimator->getEstFracBits() != 0, "must be 0 bit" );
  }
#endif

  cs.fracBits += m_CABACEstimator->getEstFracBits(); // split bits
  cs.cost      = m_pcRdCost->calcRdCost( cs.fracBits, cs.dist );
}

#if REUSE_CU_RESULTS
void EncCu::xReuseCachedResult( CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &partitioner )
{
  m_pcRdCost->setChromaFormat(tempCS->sps->getChromaFormatIdc());
  BestEncInfoCache* bestEncCache = dynamic_cast<BestEncInfoCache*>( m_modeCtrl );
  CHECK( !bestEncCache, "If this mode is chosen, mode controller has to implement the mode caching capabilities" );
  EncTestMode cachedMode;

  if( bestEncCache->setCsFrom( *tempCS, cachedMode, partitioner ) )
  {
    CodingUnit& cu = *tempCS->cus.front();
    partitioner.setCUData( cu );
#if JVET_AJ0249_NEURAL_NETWORK_BASED
    m_pcIntraSearch->setEvalIdx(-1);
#endif
#if MULTI_PASS_DMVR
    for (auto& pu : CU::traversePUs(cu))
    {
      pu.bdmvrRefine = false;
    }
#endif

    if (CU::isIntra(cu) || CU::isPLT(cu))
    {
      xReconIntraQT( cu );
    }
    else
    {
      xDeriveCuMvs(cu);
      xReconInter( cu );
    }

    Distortion finalDistortion = 0;
    tempCS->useDbCost = m_pcEncCfg->getUseEncDbOpt();
    if (!tempCS->slice->getDeblockingFilterDisable() && m_pcEncCfg->getUseEncDbOpt())
    {
      xCalDebCost( *tempCS, partitioner, true );
      finalDistortion = tempCS->dist;
    }
    else
    {
      const SPS &sps                = *tempCS->sps;
      const int  numValidComponents = getNumberValidComponents(tempCS->area.chromaFormat);

      for (int comp = 0; comp < numValidComponents; comp++)
      {
        const ComponentID compID = ComponentID(comp);

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
        if (CS::isDualITree(*tempCS) && toChannelType(compID) != partitioner.chType)
#else
        if (partitioner.isSepTree(*tempCS) && toChannelType(compID) != partitioner.chType)
#endif
        {
          continue;
        }

        CPelBuf reco = tempCS->getRecoBuf(compID);
        CPelBuf org  = tempCS->getOrgBuf(compID);

#if JVET_V0094_AF0112_BILATERAL_FILTER
        const CompArea& area = cu.blocks[COMPONENT_Y];
        CompArea        tmpArea(COMPONENT_Y, area.chromaFormat, Position(0, 0), area.size());
        PelBuf          tmpRecLuma = m_tmpStorageCtu->getBuf(tmpArea);
        if (isLuma(compID))
        {
          tmpRecLuma.copyFrom(reco);

          if (m_pcEncCfg->getLumaLevelToDeltaQPMapping().isEnabled()
              || (m_pcEncCfg->getLmcs() && (tempCS->slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())))
          {
            tmpRecLuma.rspSignal(m_pcReshape->getInvLUT());
          }
        }
        if (tempCS->pps->getUseBIF() && isLuma(compID))
        {
          for (auto& currTU: CU::traverseTUs(cu))
          {
            bool applyBIF = m_bilateralFilter->getApplyBIF(currTU, compID);
            if (applyBIF)
            {
              Position tuPosInCu   = currTU.lumaPos() - cu.lumaPos();
              PelBuf   tmpSubBuf   = tmpRecLuma.subBuf(tuPosInCu, currTU.lumaSize());
              CompArea compArea    = currTU.blocks[compID];
              PelBuf   recIPredBuf = tempCS->slice->getPic()->getRecoBuf(compArea);
              // Do we need to use clipArea?

              // Only reshape surrounding samples if reshaping is on
              if (m_pcEncCfg->getLmcs() && (tempCS->slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())
                  && !(m_pcEncCfg->getLumaLevelToDeltaQPMapping().isEnabled()))
              {
                m_bilateralFilter->bilateralFilterRDOdiamond5x5(compID, tmpSubBuf, tmpSubBuf, tmpSubBuf, currTU.cu->qp,
                                                                recIPredBuf, tempCS->slice->clpRng(compID), currTU,
                                                                true, true, &m_pcReshape->getInvLUT());
              }
              else
              {
                std::vector<Pel> invLUT;
                m_bilateralFilter->bilateralFilterRDOdiamond5x5(compID, tmpSubBuf, tmpSubBuf, tmpSubBuf, currTU.cu->qp,
                                                                recIPredBuf, tempCS->slice->clpRng(compID), currTU,
                                                                true, false, &invLUT);
              }
            }
          }
        }
#if JVET_X0071_CHROMA_BILATERAL_FILTER
        const CompArea& areaChroma = cu.blocks[compID];
        CompArea        tmpAreaChroma(compID, areaChroma.chromaFormat, Position(0, 0), areaChroma.size());
        PelBuf          tmpRecChroma;
        if (isChroma(compID))
        {
          tmpRecChroma = m_tmpStorageCtu->getBuf(tmpAreaChroma);
          tmpRecChroma.copyFrom(reco);
        }

        if (tempCS->pps->getUseChromaBIF() && isChroma(compID))
        {
          bool applyChromaBIF = false;
          for (auto& currTU: CU::traverseTUs(cu))
          {
            applyChromaBIF = m_bilateralFilter->getApplyBIF(currTU, compID);

            if (applyChromaBIF)
            {
              Position tuPosInCu   = currTU.chromaPos() - cu.chromaPos();
              PelBuf   tmpSubBuf   = tmpRecChroma.subBuf(tuPosInCu, currTU.chromaSize());
              CompArea compArea    = currTU.blocks[compID];
              PelBuf   recIPredBuf = tempCS->slice->getPic()->getRecoBuf(compArea);
              m_bilateralFilter->bilateralFilterRDOdiamond5x5(compID, tmpSubBuf, tmpSubBuf, tmpSubBuf, currTU.cu->qp,
                                                              recIPredBuf, tempCS->slice->clpRng(compID), currTU, true);
            }
          }
        }
#endif

#if WCG_EXT
        if (m_pcEncCfg->getLumaLevelToDeltaQPMapping().isEnabled()
            || (m_pcEncCfg->getLmcs() && (tempCS->slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())))
        {
          const CPelBuf orgLuma = tempCS->getOrgBuf(tempCS->area.blocks[COMPONENT_Y]);
          if (compID == COMPONENT_Y && !(m_pcEncCfg->getLumaLevelToDeltaQPMapping().isEnabled()))
          {
            finalDistortion += m_pcRdCost->getDistPart(org, tmpRecLuma, sps.getBitDepth(toChannelType(compID)), compID, DFuncWtd::SSE_WTD, orgLuma);
          }
          else
          {
#if JVET_X0071_CHROMA_BILATERAL_FILTER
            if (isChroma(compID) && tempCS->pps->getUseChromaBIF())
            {
              finalDistortion += m_pcRdCost->getDistPart(org, tmpRecChroma, sps.getBitDepth(toChannelType(compID)), compID, DFuncWtd::SSE_WTD, orgLuma);
            }
            else
            {
              finalDistortion += m_pcRdCost->getDistPart(org, reco, sps.getBitDepth(toChannelType(compID)), compID, DFuncWtd::SSE_WTD, orgLuma);
            }
#else
            finalDistortion += m_pcRdCost->getDistPart(org, reco, sps.getBitDepth(toChannelType(compID)), compID, DFuncWtd::SSE_WTD, orgLuma);
#endif
          }
        }
        else
#endif
        {
          finalDistortion +=
            m_pcRdCost->getDistPart(org, reco, sps.getBitDepth(toChannelType(compID)), compID, DFunc::SSE);
        }
#else
#if WCG_EXT
        if (m_pcEncCfg->getLumaLevelToDeltaQPMapping().isEnabled()
            || (m_pcEncCfg->getLmcs() && (tempCS->slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())))
        {
          const CPelBuf orgLuma = tempCS->getOrgBuf(tempCS->area.blocks[COMPONENT_Y]);
          if (compID == COMPONENT_Y && !(m_pcEncCfg->getLumaLevelToDeltaQPMapping().isEnabled()))
          {
            const CompArea& area = cu.blocks[COMPONENT_Y];
            CompArea        tmpArea(COMPONENT_Y, area.chromaFormat, Position(0, 0), area.size());
            PelBuf          tmpRecLuma = m_tmpStorageCtu->getBuf(tmpArea);
            tmpRecLuma.copyFrom(reco);
            tmpRecLuma.rspSignal(m_pcReshape->getInvLUT());
            finalDistortion += m_pcRdCost->getDistPart(org, tmpRecLuma, sps.getBitDepth(toChannelType(compID)), compID, DFuncWtd::SSE_WTD, orgLuma);
          }
          else
          {
            finalDistortion += m_pcRdCost->getDistPart(org, reco, sps.getBitDepth(toChannelType(compID)), compID, DFuncWtd::SSE_WTD, orgLuma);
          }
        }
        else
#endif
        {
          finalDistortion +=
            m_pcRdCost->getDistPart(org, reco, sps.getBitDepth(toChannelType(compID)), compID, DFunc::SSE);
        }
#endif
      }
    }

    m_CABACEstimator->getCtx() = m_CurrCtx->start;
    m_CABACEstimator->resetBits();

    CUCtx cuCtx;
    cuCtx.isDQPCoded = true;
    cuCtx.isChromaQpAdjCoded = true;
    m_CABACEstimator->coding_unit( cu, partitioner, cuCtx );


    tempCS->dist     = finalDistortion;
    tempCS->fracBits = m_CABACEstimator->getEstFracBits();
    tempCS->cost     = m_pcRdCost->calcRdCost( tempCS->fracBits, tempCS->dist );
    if (m_pcEncCfg->getEncILOpt())
    {
      tempCS->useInterlayerRef = cu.firstPU->checkUseInterLayerRef();
    }

    xEncodeDontSplit( *tempCS,         partitioner );
    xCheckDQP       ( *tempCS,         partitioner );
    xCheckChromaQPOffset( *tempCS,     partitioner );
    xCheckBestMode  (  tempCS, bestCS, partitioner, cachedMode );
  }
  else
  {
    THROW( "Should never happen!" );
  }
}
#endif

MergeItem::MergeItem()
{

}
MergeItem::~MergeItem()
{

}

void MergeItem::create(ChromaFormat chromaFormat, const Area& area)
{
  if (m_pelStorage.bufs.empty())
  {
    m_pelStorage.create(chromaFormat, area);
    m_mvStorage.resize(area.area() >> (MIN_CU_LOG2 << 1));
  }

  // reset data
  cost = MAX_DOUBLE;
  mergeIdx = 0;
  bcwIdx = 0;
#if INTER_LIC
  licFlag = false;
#endif
  interDir = 0;
#if CIIP_EXTENSION && TIMD
  intraMode = PLANAR_IDX;
#endif
  useAltHpelIf = false;
  useInterLayerRef = false;
  affineType = AffineModel::_4_PARAMS;
#if AFFINE_MMVD
  afMmvdFlag = false;
  afMmvdBaseIdx = 0;
  afMmvdStep = 0;
  afMmvdDir = 0;
  afMmvdBaseIdxToMergeIdxOffset = 0;
  useSimpleAffineMC = false;
#endif
  mergeItemType = MergeItemType::NUM;

#if GPM_BASE_CHANGE
  gpmMrgInfo.reset();
#endif

  noBdofRefine = false;
  noResidual = false;
#if CIIP_EXTENSION
  ciipPDPC = false;
#endif
#if ADAPT_DMVR
  bmMergeFlag = false;
  bmDir = 0;
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  affBmDir = 0;
#endif
  lumaPredReady = false;

  chromaPredReady = false;
}

void MergeItem::importMergeInfo(const MergeCtx& mergeCtx, int _mergeIdx, MergeItemType _mergeItemType, PredictionUnit& pu
#if CIIP_EXTENSION
                              , bool _ciipPDPC
#endif
#if ADAPT_DMVR
                              , int8_t bmDirection
#endif
)
{
#if defined(TOOLS)
  auto routineDataCopy = [&](int candIdx)
  {
    mvField[0][REF_PIC_LIST_0] = mergeCtx.mvFieldNeighbours[candIdx][REF_PIC_LIST_0];
    mvField[0][REF_PIC_LIST_1] = mergeCtx.mvFieldNeighbours[candIdx][REF_PIC_LIST_1];
    interDir     = mergeCtx.interDirNeighbours[candIdx];
    bcwIdx       = mergeCtx.bcwIdx            [candIdx];
#if INTER_LIC
    licFlag      = mergeCtx.licFlags          [candIdx];
#if JVET_AG0276_NLIC
    altLMFlag     = mergeCtx.altLMFlag          [candIdx];
    altLMParaUnit = mergeCtx.altLMParaNeighbours[candIdx];
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    licInheritPara = mergeCtx.licInheritPara[candIdx];
#endif
#endif
    useAltHpelIf = mergeCtx.useAltHpelIf      [candIdx];
  };
#endif
  mergeIdx = _mergeIdx;
  mergeItemType = _mergeItemType;
#if CIIP_EXTENSION
  ciipPDPC = false;
#endif
  switch (_mergeItemType)
  {
  case MergeItemType::REGULAR:
  case MergeItemType::CIIP:
#if defined(TOOLS)
    CHECK(mergeIdx >= MRG_MAX_NUM_CANDS, "Too large merge index");
    routineDataCopy(mergeIdx);
#if CIIP_EXTENSION
    if (_mergeItemType == MergeItemType::CIIP)
    {
#if TIMD
      intraMode = pu.intraDir[ChannelType::LUMA];
#endif
      ciipPDPC = _ciipPDPC;
    }
#endif
    break;
#else
    CHECK(mergeIdx >= MRG_MAX_NUM_CANDS, "Too large merge index");
    mvField[0][REF_PIC_LIST_0] = mergeCtx.mvFieldNeighbours[mergeIdx][REF_PIC_LIST_0];
    mvField[0][REF_PIC_LIST_1] = mergeCtx.mvFieldNeighbours[mergeIdx][REF_PIC_LIST_1];
    interDir = mergeCtx.interDirNeighbours[mergeIdx];
    bcwIdx = mergeCtx.bcwIdx[mergeIdx];
#if INTER_LIC
    licFlag = mergeCtx.licFlags[mergeIdx];
#endif
#if CIIP_EXTENSION && TIMD
    intraMode = pu.intraDir[ChannelType::LUMA];
#endif
    useAltHpelIf = mergeCtx.useAltHpelIf[mergeIdx];
#if CIIP_EXTENSION
    this->ciipPDPC = ciipPDPC;
#endif
    break;
#endif

  case MergeItemType::MMVD:
  {
    MmvdIdx candIdx;
    candIdx.val = mergeIdx;
    const int mmvdBaseIdx = candIdx.pos.baseIdx;
#if defined(TOOLS)
    routineDataCopy(mmvdBaseIdx);
#endif
    mvField[0][REF_PIC_LIST_0] = mergeCtx.mmvdBaseMv[mmvdBaseIdx][REF_PIC_LIST_0];
    mvField[0][REF_PIC_LIST_1] = mergeCtx.mmvdBaseMv[mmvdBaseIdx][REF_PIC_LIST_1];
    Mv tempMv[NUM_REF_PIC_LIST_01];
    mergeCtx.getMmvdDeltaMv(*pu.cs->slice, candIdx, tempMv);
    mvField[0][REF_PIC_LIST_0].mv += tempMv[REF_PIC_LIST_0];
    mvField[0][REF_PIC_LIST_1].mv += tempMv[REF_PIC_LIST_1];
#if !defined(TOOLS)
    interDir = mergeCtx.interDirNeighbours[mmvdBaseIdx];
    bcwIdx = mergeCtx.bcwIdx[mmvdBaseIdx];
#if INTER_LIC
    licFlag = mergeCtx.licFlags[mmvdBaseIdx];
#endif
    useAltHpelIf = mergeCtx.useAltHpelIf[mmvdBaseIdx];
#endif
    break;
  }
  case MergeItemType::GPM:
    mvField[0][REF_PIC_LIST_0].setMvField(Mv(0, 0), -1);
    mvField[0][REF_PIC_LIST_1].setMvField(Mv(0, 0), -1);
    bcwIdx = BCW_DEFAULT;
#if INTER_LIC
    licFlag = false;
#endif
    useAltHpelIf = false;
    MergeItem::updateGpmIdx(mergeIdx, pu.geoSplitDir, pu.geoMergeIdx);
    pu.mergeFlag = true;
    pu.cu->affine = false;
    pu.cu->geoFlag = true;
#if INTER_LIC
    pu.cu->licFlag = false;
#if JVET_AG0276_NLIC
    altLMFlag = mergeCtx.altLMFlag[mergeIdx];
    altLMParaUnit = mergeCtx.altLMParaNeighbours[mergeIdx];
#endif
#endif
    pu.mergeType = MergeType::DEFAULT_N;
#if !GPM_BASE_CHANGE
    PU::spanMotionInfo(pu, getMvBuf(pu));
#endif
    PU::spanGeoMotionInfo(pu, mergeCtx,
#if GPM_EXTENSION
                          AffineMergeCtx(),
#endif
                          pu.geoSplitDir,
                          pu.geoMergeIdx);
    getMvBuf(pu).copyFrom(pu.getMotionBuf());
    break;

#if ADAPT_DMVR
  case MergeItemType::BM:
    routineDataCopy(mergeIdx);
    bmMergeFlag = true;
    bmDir = bmDirection;
    CHECK(bmDir != 1 && bmDir != 2, "Invalid bmDir");
    break;
#endif

#if INTER_LIC
  case MergeItemType::REGULARLICFLIP:
    CHECK(mergeIdx >= REG_MRG_MAX_NUM_CANDS_OPPOSITELIC, "Too large merge index");
    routineDataCopy(mergeIdx);
    break;
#endif

  case MergeItemType::IBC:
  default:
    THROW("Wrong merge item type");
  }

}

#if GPM_BASE_CHANGE
void MergeItem::importMergeInfo(const MergeCtx& mergeCtx,
#if GPM_EXTENSION
                                const AffineMergeCtx& affMergeCtx,
#endif
                                GpmMergeInfo& _mergeInfo,
                                MergeItemType _mergeItemType, PredictionUnit& pu)
{
  CHECKD(_mergeItemType != MergeItemType::GPM, "this func. is supposed to be only for GPM");

  gpmMrgInfo = _mergeInfo;
  mergeItemType = _mergeItemType;

  mvField[0][REF_PIC_LIST_0].setMvField(Mv(0, 0), -1);
  mvField[0][REF_PIC_LIST_1].setMvField(Mv(0, 0), -1);
  bcwIdx = BCW_DEFAULT;
#if INTER_LIC
  licFlag = false;
#endif
  useAltHpelIf = false;
#if CIIP_EXTENSION
  this->ciipPDPC = false;
#endif

  pu.geoSplitDir = _mergeInfo.splitDir;
  pu.geoMergeIdx = _mergeInfo.mrgIdx;
#if GPM_EXTENSION
  pu.geoBldIdx   = _mergeInfo.bldIdx;

  pu.geoMMVDFlag[0] = _mergeInfo.isMMVD[0];
  pu.geoMMVDFlag[1] = _mergeInfo.isMMVD[1];

  pu.geoMMVDIdx[0] = _mergeInfo.mmvdIdx[0];
  pu.geoMMVDIdx[1] = _mergeInfo.mmvdIdx[1];

  pu.gpmIntraFlag = _mergeInfo.isIntra[0] || _mergeInfo.isIntra[1];

  pu.gpmDmvrRefine[0] = _mergeInfo.hasRefine[0];
  pu.gpmDmvrRefine[1] = _mergeInfo.hasRefine[1];

  pu.gpmAffFlag[0] = _mergeInfo.isAffine[0];
  pu.gpmAffFlag[1] = _mergeInfo.isAffine[1];

  for (uint8_t partIdx = 0; partIdx < 2; partIdx++)
  {
    if (pu.gpmAffFlag[partIdx])
    {
      const int candIdx = _mergeInfo.mrgIdx[partIdx];
      gpmMrgInfo.gpmPartAffType[partIdx] = affMergeCtx.affineType[candIdx];

      const MvField* mvFieldCpmv0 = affMergeCtx.mvFieldNeighbours[candIdx][0];
      const MvField* mvFieldCpmv1 = affMergeCtx.mvFieldNeighbours[candIdx][1];
      const MvField* mvFieldCpmv2 = affMergeCtx.mvFieldNeighbours[candIdx][2];

      for (uint8_t list = 0; list < 2; list++)
      {
        if (mvFieldCpmv0[list].refIdx >= 0)
        {
          gpmMrgInfo.gpmPartRefIdx[partIdx][list] = mvFieldCpmv0[list].refIdx;
          gpmMrgInfo.gpmPartmvAffi[partIdx][list][0] = mvFieldCpmv0[list].mv;
          gpmMrgInfo.gpmPartmvAffi[partIdx][list][1] = mvFieldCpmv1[list].mv;
          gpmMrgInfo.gpmPartmvAffi[partIdx][list][2] = mvFieldCpmv2[list].mv;
        }
        else
        {
          gpmMrgInfo.gpmPartRefIdx[partIdx][list] = -1;
        }
      }
    }
  }
#endif
  pu.mergeFlag = true;
  pu.regularMergeFlag = false;
  pu.ciipFlag = false;
  pu.cu->affine = false;
  pu.cu->geoFlag = true;
#if INTER_LIC
  pu.cu->licFlag = false;
#endif
  pu.mergeType = MergeType::DEFAULT_N;
}
#endif

#if AFFINE_MMVD
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
void MergeItem::importMergeInfo(const AffineMergeCtx& mergeCtx, int _mergeIdx, MergeItemType _mergeItemType, const PredictionUnit& pu, int8_t bmAffDirection)
#else
void MergeItem::importMergeInfo(const AffineMergeCtx& mergeCtx, int _mergeIdx, MergeItemType _mergeItemType, const PredictionUnit& pu)
#endif
#else
void MergeItem::importMergeInfo(const AffineMergeCtx& mergeCtx, int _mergeIdx, MergeItemType _mergeItemType, const UnitArea& unitArea)
#endif
{
  mergeIdx = _mergeIdx;
  mergeItemType = _mergeItemType;
#if AFFINE_MMVD
  if (MergeItemType::AFFINEMMVD == mergeItemType)
  {
    afMmvdBaseIdxToMergeIdxOffset = (int)PU::getMergeIdxFromAfMmvdBaseIdx(mergeCtx, 0);
    int baseIdx = (int)mergeIdx / AF_MMVD_MAX_REFINE_NUM;
    int stepIdx = (int)mergeIdx - baseIdx * AF_MMVD_MAX_REFINE_NUM;
    int dirIdx = stepIdx % AF_MMVD_OFFSET_DIR;
    stepIdx = stepIdx / AF_MMVD_OFFSET_DIR;

    afMmvdBaseIdx = (uint8_t)baseIdx;
    afMmvdDir = (uint8_t)dirIdx;
    afMmvdStep = (uint8_t)stepIdx;

    mergeIdx = (uint8_t)(baseIdx + afMmvdBaseIdxToMergeIdxOffset);
  }
#endif

  affineType = mergeCtx.affineType[mergeIdx];
  interDir = mergeCtx.interDirNeighbours[mergeIdx];
  bcwIdx = mergeCtx.bcwIdx[mergeIdx];
#if INTER_LIC
  licFlag = mergeCtx.licFlags[mergeIdx];
#if JVET_AG0276_NLIC
  altLMFlag = mergeCtx.altLMFlag[mergeIdx];
  altLMParaUnit = mergeCtx.altLMParaNeighbours[mergeIdx];
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  licInheritPara = mergeCtx.licInheritPara[mergeIdx];
#endif
#endif
  useAltHpelIf = false;
#if CIIP_EXTENSION
  this->ciipPDPC = false;
#endif
  switch (_mergeItemType)
  {
#if JVET_AG0135_AFFINE_CIIP
  case MergeItemType::SBTMVPCIIP:
    CHECK(mergeIdx >= AFFINE_MRG_MAX_NUM_CANDS, "Too large merge index");
    mvField = mergeCtx.mvFieldNeighbours[mergeIdx];
#if AFFINE_MMVD
    getMvBuf(pu).copyFrom(mergeCtx.mrgCtx->subPuMvpMiBuf);
#else
    getMvBuf(unitArea).copyFrom(mergeCtx.mrgCtx->subPuMvpMiBuf);
#endif
#if JVET_AL0160_SBSMVP
    if (mergeCtx.colIdx[mergeIdx] < 0)
    {
      getMvBuf(pu).copyFrom(mergeCtx.mrgCtx->subSpatialPuMvpMiBuf[-1 - mergeCtx.colIdx[mergeIdx]]);
    }
#endif
#if CIIP_EXTENSION && TIMD    
    intraMode = pu.intraDir[ChannelType::LUMA];
#endif
    break;
#endif

  case MergeItemType::SBTMVP:
    mvField = mergeCtx.mvFieldNeighbours[mergeIdx];
#if AFFINE_MMVD
    getMvBuf(pu).copyFrom(mergeCtx.mrgCtx->subPuMvpMiBuf);
#else
    getMvBuf(unitArea).copyFrom(mergeCtx.mrgCtx->subPuMvpMiBuf);
#endif
#if JVET_AL0160_SBSMVP
    if (mergeCtx.colIdx[mergeIdx] < 0)
    {
      getMvBuf(pu).copyFrom(mergeCtx.mrgCtx->subSpatialPuMvpMiBuf[-1 - mergeCtx.colIdx[mergeIdx]]);
    }
#endif
    break;

#if JVET_AG0135_AFFINE_CIIP
  case MergeItemType::AFFINECIIP:
    CHECK(mergeIdx >= AFFINE_MRG_MAX_NUM_CANDS, "Too large merge index");
    mvField = mergeCtx.mvFieldNeighbours[mergeIdx];
#if CIIP_EXTENSION && TIMD    
    intraMode = pu.intraDir[ChannelType::LUMA];
#endif
    break;
#endif

  case MergeItemType::AFFINE:
    mvField = mergeCtx.mvFieldNeighbours[mergeIdx];
    break;

#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  case MergeItemType::AFFINEBM:
    mvField    = mergeCtx.mvFieldNeighbours[mergeIdx];
    affBmDir   = bmAffDirection;
    CHECK(affBmDir != 1 && affBmDir != 2, "Invalid affBMDir");
    break;
#endif

#if INTER_LIC
  case MergeItemType::AFFINELICFLIP:
    mvField = mergeCtx.mvFieldNeighbours[mergeIdx];
    break;
#endif
#if AFFINE_MMVD
  case MergeItemType::AFFINEMMVD:
    PU::getAfMmvdMvf(pu, mergeCtx, mvField, mergeIdx, afMmvdStep, afMmvdDir);
    break;
#endif

  default:
    THROW("Wrong merge item type");
  }
}
#if JVET_AG0276_NLIC
void MergeItem::importMergeInfo(const AltLMMergeCtx& mergeCtx, int _mergeIdx, MergeItemType _mergeItemType)
{
  mergeIdx = _mergeIdx;
  mergeItemType = _mergeItemType;
#if CIIP_EXTENSION
  this->ciipPDPC = false;
#endif
  switch (_mergeItemType)
  {
  case MergeItemType::REGULARALTLM:
    CHECK(mergeIdx >= ALT_MRG_MAX_NUM_CANDS, "Too large merge index");
    mvField[0][REF_PIC_LIST_0] = mergeCtx.mvFieldNeighbours[mergeIdx][REF_PIC_LIST_0];
    mvField[0][REF_PIC_LIST_1] = mergeCtx.mvFieldNeighbours[mergeIdx][REF_PIC_LIST_1];
    interDir = mergeCtx.interDirNeighbours[mergeIdx];
    bcwIdx = mergeCtx.bcwIdx[mergeIdx];
    licFlag = false;
    useAltHpelIf = mergeCtx.useAltHpelIf[mergeIdx];
    altLMFlag = true;
    altLMParaUnit = mergeCtx.altLMParaNeighbours[mergeIdx];
    break;
  default:
    THROW("Wrong merge item type");
  }
}
void MergeItem::importMergeInfo(const AltLMAffineMergeCtx& mergeCtx, int _mergeIdx, MergeItemType _mergeItemType)
{
  mergeIdx = _mergeIdx;
  mergeItemType = _mergeItemType;

  affineType = mergeCtx.affineType[mergeIdx];
  interDir = mergeCtx.interDirNeighbours[mergeIdx];
  bcwIdx = mergeCtx.bcwIdx[mergeIdx];
  useAltHpelIf = false;
  altLMFlag = true;
  altLMParaUnit = mergeCtx.altLMParaNeighbours[mergeIdx];
#if CIIP_EXTENSION
  this->ciipPDPC = false;
#endif

  switch (_mergeItemType)
  {
  case MergeItemType::AFFINEALTLM:
    mvField = mergeCtx.mvFieldNeighbours[mergeIdx];
    break;

  default:
    THROW("Wrong merge item type");
  }
}
#endif
bool MergeItem::exportMergeInfo(PredictionUnit& pu, bool forceNoResidual
#if MULTI_HYP_PRED
  , const MergeCtx* mergeCtx
#endif
)
{
  pu.mergeFlag = true;
  pu.regularMergeFlag = false;
#if INTER_LIC
  pu.affineOppositeLic = false;
  pu.mergeOppositeLic = false;
#endif
  pu.mmvdMergeFlag = false;
  pu.interDir = interDir;
  pu.mergeIdx = mergeIdx;
  pu.mergeType = MergeType::DEFAULT_N;
  pu.mv[REF_PIC_LIST_0] = mvField[0][REF_PIC_LIST_0].mv;
  pu.mv[REF_PIC_LIST_1] = mvField[0][REF_PIC_LIST_1].mv;
  pu.refIdx[REF_PIC_LIST_0] = mvField[0][REF_PIC_LIST_0].refIdx;
  pu.refIdx[REF_PIC_LIST_1] = mvField[0][REF_PIC_LIST_1].refIdx;
  pu.mvd[REF_PIC_LIST_0] = Mv();
  pu.mvd[REF_PIC_LIST_1] = Mv();
  pu.mvpIdx[REF_PIC_LIST_0] = NOT_VALID;
  pu.mvpIdx[REF_PIC_LIST_1] = NOT_VALID;
  pu.mvpNum[REF_PIC_LIST_0] = NOT_VALID;
  pu.mvpNum[REF_PIC_LIST_1] = NOT_VALID;
  pu.cu->bcwIdx = (interDir == 3) ? bcwIdx : BCW_DEFAULT;
#if INTER_LIC
  pu.cu->licFlag = licFlag;
#if JVET_AG0276_NLIC
  pu.cu->altLMFlag = false;
  pu.cu->altLMParaUnit.resetAltLinearModel();
  pu.cu->altLMBRParaUnit.resetAltLinearModel();
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  pu.cu->licInheritPara = false;
#endif
#endif
#if JVET_AG0135_AFFINE_CIIP
  pu.ciipAffine = false;
#endif
  pu.mmvdEncOptMode = 0;
  pu.cu->mmvdSkip = false;
  pu.cu->affine = false;
  pu.cu->affineType = AffineModel::_4_PARAMS;
  pu.cu->geoFlag = false;
  pu.cu->mtsFlag = false;
  pu.ciipFlag = false;
#if CIIP_EXTENSION
  pu.ciipPDPC = false;
#endif
  pu.cu->imv = (!pu.cu->geoFlag && useAltHpelIf) ? IMV_HPEL : 0;
#if GPM_EXTENSION
  pu.geoBldIdx = GEO_BLEND_DEFAULT;

  pu.gpmIntraFlag = false;
  pu.gpmAffFlag[0] = false;
  pu.gpmAffFlag[1] = false;

  pu.geoMMVDFlag[0] = false;
  pu.geoMMVDFlag[1] = false;

  pu.geoMMVDIdx[0] = 0;
  pu.geoMMVDIdx[1] = 0;

  pu.gpmDirMode = 0;
  pu.gpmDmvrRefine[0] = false;
  pu.gpmDmvrRefine[1] = false;
#endif
#if ADAPT_DMVR
  pu.bmMergeFlag = false;
  pu.bmDir = 0;
#endif
#if MULTI_HYP_PRED
  pu.addHypData.clear();
  pu.numAddHyps = 0;
  pu.numSignalledHyps = 0;
#endif
#if AFFINE_MMVD
  pu.afMmvdFlag = false;
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  pu.affBMMergeFlag = false;
  pu.affBMDir = 0;
#endif
  const bool resetCiip2Regular = mergeItemType == MergeItemType::CIIP && forceNoResidual;
#if JVET_AG0135_AFFINE_CIIP
  const bool resetCiip2Affine = mergeItemType == MergeItemType::AFFINECIIP && forceNoResidual;
  const bool resetCiip2SBTMVP = mergeItemType == MergeItemType::SBTMVPCIIP && forceNoResidual;
#endif
  MergeItemType updatedType =
#if JVET_AG0135_AFFINE_CIIP
                              resetCiip2SBTMVP  ? MergeItemType::SBTMVP   :
                              resetCiip2Affine  ? MergeItemType::AFFINE   :
#endif
                              resetCiip2Regular ? MergeItemType::REGULAR  : mergeItemType;

#if MULTI_HYP_PRED && JVET_AG0276_NLIC && INTER_LIC
  pu.orgMv4AltLM[0] = Mv();
  pu.orgMv4AltLM[1] = Mv();
#endif
  switch (updatedType)
  {
  case MergeItemType::REGULAR:
    pu.regularMergeFlag = true;
#if JVET_AG0276_NLIC
    pu.cu->altLMFlag = altLMFlag;
    pu.cu->altLMParaUnit = altLMParaUnit;
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    pu.cu->licInheritPara = licInheritPara;
#endif
    PU::restrictBiPredMergeCandsOne(pu);
    break;
#if JVET_AG0276_NLIC
  case MergeItemType::REGULARALTLM:
    pu.regularMergeFlag = true;
    pu.cu->altLMFlag = true;
    pu.cu->altLMParaUnit = altLMParaUnit;
#if INTER_LIC
    pu.mergeOppositeLic = isBRCand;
#endif
    PU::restrictBiPredMergeCandsOne(pu);
    break;
#endif
#if INTER_LIC
  case MergeItemType::REGULARLICFLIP:
    pu.regularMergeFlag = true;
    pu.mergeOppositeLic = true;
#if JVET_AG0276_NLIC
    pu.cu->altLMFlag = altLMFlag;
    pu.cu->altLMParaUnit = altLMParaUnit;
#endif
    PU::restrictBiPredMergeCandsOne(pu);
    break;
#endif

  case MergeItemType::CIIP:
    CHECK(forceNoResidual, "Cannot force no residuals for CIIP");
    pu.ciipFlag = true;
#if JVET_AG0276_NLIC
    pu.cu->altLMFlag = altLMFlag;
    pu.cu->altLMParaUnit = altLMParaUnit;
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    pu.cu->licInheritPara = false;
#endif
#if CIIP_EXTENSION && TIMD
    pu.intraDir[ChannelType::LUMA] = intraMode;
#else
    pu.intraDir[ChannelType::LUMA] = PLANAR_IDX;
#endif
#if (CIIP_EXTENSION && TIMD) || JVET_AG0135_AFFINE_CIIP
    pu.intraDir[ChannelType::CHROMA] = PLANAR_IDX;
#else
    pu.intraDir[ChannelType::CHROMA] = DM_CHROMA_IDX;
#endif
#if CIIP_EXTENSION
    pu.ciipPDPC = ciipPDPC;
#endif
#if CIIP_RM_BLOCK_SIZE_CONSTRAINTS
    PU::restrictBiPredMergeCandsOne(pu);
#endif
    break;

  case MergeItemType::MMVD:
    pu.mmvdMergeFlag = true;
    pu.mmvdMergeIdx.val = mergeIdx;
    pu.regularMergeFlag = true;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    pu.cu->licInheritPara = licInheritPara;
#endif
    if (forceNoResidual)
    {
      pu.cu->mmvdSkip = true;
    }
    PU::restrictBiPredMergeCandsOne(pu);
    break;

  case MergeItemType::SBTMVP:
    pu.cu->affine = true;
    pu.mergeType = MergeType::SUBPU_ATMVP;

    break;

  case MergeItemType::AFFINE:
    pu.cu->affine = true;
    pu.cu->affineType = affineType;
    PU::setAllAffineMvField(pu, mvField, REF_PIC_LIST_0);
    PU::setAllAffineMvField(pu, mvField, REF_PIC_LIST_1);
#if JVET_AG0276_NLIC
    pu.cu->altLMFlag = altLMFlag;
    pu.cu->altLMParaUnit = altLMParaUnit;
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    pu.cu->licInheritPara = false;
#endif
    break;

#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  case MergeItemType::AFFINEBM:
    pu.cu->affine     = true;
    pu.cu->affineType = affineType;
    pu.affBMMergeFlag = true;
    pu.affBMDir       = affBmDir;
    PU::setAllAffineMvField(pu, mvField, REF_PIC_LIST_0);
    PU::setAllAffineMvField(pu, mvField, REF_PIC_LIST_1);
#if JVET_AG0276_NLIC
    pu.cu->altLMFlag     = altLMFlag;
    pu.cu->altLMParaUnit = altLMParaUnit;
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    pu.cu->licInheritPara = false;
#endif
    break;
#endif

#if JVET_AG0135_AFFINE_CIIP
  case MergeItemType::SBTMVPCIIP:
    pu.cu->affine = true;
    pu.mergeType = MergeType::SUBPU_ATMVP;
    pu.ciipFlag = true;
    pu.ciipAffine = true;
#if CIIP_EXTENSION && TIMD
    pu.intraDir[ChannelType::LUMA] = intraMode;
#else
    pu.intraDir[ChannelType::LUMA] = PLANAR_IDX;
#endif
    pu.intraDir[ChannelType::CHROMA] = PLANAR_IDX;
    break;

  case MergeItemType::AFFINECIIP:
    pu.cu->affine = true;
    pu.cu->affineType = affineType;
    PU::setAllAffineMvField(pu, mvField, REF_PIC_LIST_0);
    PU::setAllAffineMvField(pu, mvField, REF_PIC_LIST_1);
    pu.ciipFlag = true;
    pu.ciipAffine = true;
#if JVET_AG0276_NLIC
    pu.cu->altLMFlag = altLMFlag;
    pu.cu->altLMParaUnit = altLMParaUnit;
#endif
#if CIIP_EXTENSION && TIMD
    pu.intraDir[ChannelType::LUMA] = intraMode;
#else
    pu.intraDir[ChannelType::LUMA] = PLANAR_IDX;
#endif
    pu.intraDir[ChannelType::CHROMA] = PLANAR_IDX;
    break;
#endif
#if JVET_AG0276_NLIC
  case MergeItemType::AFFINEALTLM:
    pu.cu->affine = true;
    pu.cu->affineType = affineType;
    PU::setAllAffineMvField(pu, mvField, REF_PIC_LIST_0);
    PU::setAllAffineMvField(pu, mvField, REF_PIC_LIST_1);
    pu.cu->altLMFlag = true;
    pu.cu->altLMParaUnit = altLMParaUnit;
    pu.affineOppositeLic = isBRCand;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    pu.cu->licInheritPara = false;
#endif
    break;
#endif
#if INTER_LIC
  case MergeItemType::AFFINELICFLIP:
    pu.cu->affine = true;
    pu.affineOppositeLic = true;
    pu.cu->affineType = affineType;
    PU::setAllAffineMvField(pu, mvField, REF_PIC_LIST_0);
    PU::setAllAffineMvField(pu, mvField, REF_PIC_LIST_1);
#if JVET_AG0276_NLIC
    pu.cu->altLMFlag = altLMFlag;
    pu.cu->altLMParaUnit = altLMParaUnit;
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    pu.cu->licInheritPara = false;
#endif
    break;
#endif
#if AFFINE_MMVD
  case MergeItemType::AFFINEMMVD:
    pu.cu->affine = true;
    pu.cu->affineType = affineType;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    pu.cu->licInheritPara = false;
#endif
    pu.afMmvdFlag = true;
    pu.afMmvdBaseIdx = afMmvdBaseIdx;
    pu.afMmvdDir = afMmvdDir;
    pu.afMmvdStep = afMmvdStep;

    PU::setAllAffineMvField(pu, mvField, REF_PIC_LIST_0);
    PU::setAllAffineMvField(pu, mvField, REF_PIC_LIST_1);
    break;
#endif

  case MergeItemType::GPM:
    pu.mergeIdx = -1;
    pu.cu->geoFlag = true;
    pu.cu->bcwIdx = BCW_DEFAULT;
#if INTER_LIC
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    pu.cu->licFlag = licFlag;
    pu.cu->licInheritPara = licInheritPara;
#else
    pu.cu->licFlag = false;
#endif
#endif
#if GPM_EXTENSION
    PU::setGpmDirMode(pu);
    pu.gpmDmvrRefine[0] = gpmMrgInfo.hasRefine[0];
    pu.gpmDmvrRefine[1] = gpmMrgInfo.hasRefine[1];
#endif
#if GPM_BASE_CHANGE
    pu.geoSplitDir = gpmMrgInfo.splitDir;
#if GPM_EXTENSION
    pu.geoBldIdx = gpmMrgInfo.bldIdx;
    pu.gpmIntraFlag = gpmMrgInfo.isIntra[0] || gpmMrgInfo.isIntra[1];

    pu.gpmAffFlag[0] = gpmMrgInfo.isAffine[0];
    pu.gpmAffFlag[1] = gpmMrgInfo.isAffine[1];

    for (uint8_t partIdx = 0; partIdx < 2; partIdx++)
    {
      if (gpmMrgInfo.isAffine[partIdx])
      {
        pu.gpmPartAffType[partIdx] = gpmMrgInfo.gpmPartAffType[partIdx];

        for (uint8_t list = 0; list < 2; list++)
        {
          if (gpmMrgInfo.gpmPartRefIdx[partIdx][list] >= 0)
          {
            pu.gpmPartRefIdx[partIdx][list] = gpmMrgInfo.gpmPartRefIdx[partIdx][list];
            pu.gpmPartmvAffi[partIdx][list][0] = gpmMrgInfo.gpmPartmvAffi[partIdx][list][0];
            pu.gpmPartmvAffi[partIdx][list][1] = gpmMrgInfo.gpmPartmvAffi[partIdx][list][1];
            pu.gpmPartmvAffi[partIdx][list][2] = gpmMrgInfo.gpmPartmvAffi[partIdx][list][2];
          }
          else
          {
            pu.gpmPartRefIdx[partIdx][list] = -1;
          }
        }
      }
    }

    pu.geoMMVDFlag[0] = gpmMrgInfo.isMMVD[0];
    pu.geoMMVDFlag[1] = gpmMrgInfo.isMMVD[1];

    pu.geoMMVDIdx[0] = gpmMrgInfo.mmvdIdx[0];
    pu.geoMMVDIdx[1] = gpmMrgInfo.mmvdIdx[1];
#endif
    pu.geoMergeIdx = gpmMrgInfo.mrgIdx;
#else
    MergeItem::updateGpmIdx(mergeIdx, pu.geoSplitDir, pu.geoMergeIdx);
#endif
    pu.cu->imv = 0;
#if ENABLE_OBMC
    pu.cu->obmcFlag = true;
#endif
    break;

#if ADAPT_DMVR
  case MergeItemType::BM:
    pu.regularMergeFlag = true;
    pu.bmMergeFlag = true;
    pu.bmDir = bmDir;
#if INTER_LIC
    pu.cu->licFlag = licFlag;
#endif
    break;
#endif

  case MergeItemType::IBC:
  default:
    THROW("Wrong merge item type");
  }
#if MULTI_HYP_PRED
  pu.addHypData.clear();
  pu.numAddHyps = 0;
  pu.numSignalledHyps = 0;
  if (updatedType == MergeItemType::REGULAR && mergeCtx)
  {
    pu.addHypData = mergeCtx->addHypNeighbours[mergeIdx];
    pu.numAddHyps = (int)pu.addHypData.size();
  }
  if (pu.Y().area() <= MULTI_HYP_PRED_RESTRICT_BLOCK_SIZE || std::min(pu.Y().width, pu.Y().height) < MULTI_HYP_PRED_RESTRICT_MIN_WH
      || !pu.regularMergeFlag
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
    )
  {
    pu.addHypData.clear();
    pu.numAddHyps = 0;
    pu.numSignalledHyps = 0;
  }
  PU::restrictBiPredMergeCandsOne(pu);
#endif
  if (mergeItemType == MergeItemType::GPM)
  {
    pu.getMotionBuf().copyFrom(getMvBuf(pu));
  }
  else
  {
    PU::spanMotionInfo(pu, getMvBuf(pu));
  }

#if GDR_ENABLED
  CodingStructure &cs = *pu.cs;
  const bool isEncodeGdrClean = cs.sps->getGDREnabledFlag() && cs.pcv->isEncoder 
    && ((cs.picture->gdrParam.inGdrInterval && cs.isClean(pu.Y().topRight(), ChannelType::LUMA)) 
    || (cs.picture->gdrParam.verBoundary == -1));
  if (isEncodeGdrClean)
  {
    Mv mv0 = pu.mv[REF_PIC_LIST_0];
    Mv mv1 = pu.mv[REF_PIC_LIST_1];

    int refIdx0 = pu.refIdx[REF_PIC_LIST_0];
    int refIdx1 = pu.refIdx[REF_PIC_LIST_1];

    pu.mvSolid[REF_PIC_LIST_0] = mvSolid[0];
    pu.mvSolid[REF_PIC_LIST_1] = mvSolid[1];
    pu.mvValid[REF_PIC_LIST_0] = cs.isClean(pu.Y().topRight(), mv0, REF_PIC_LIST_0, refIdx0);
    pu.mvValid[REF_PIC_LIST_1] = cs.isClean(pu.Y().topRight(), mv1, REF_PIC_LIST_1, refIdx1);
  }
#endif
  return resetCiip2Regular
#if JVET_AG0135_AFFINE_CIIP
    || resetCiip2Affine || resetCiip2SBTMVP
#endif
    ;
}

MergeItemList::MergeItemList()
{

}

MergeItemList::~MergeItemList()
{
  for (auto p : m_list)
  {
    m_mergeItemPool.giveBack(p);
  }
  for (auto p : m_backupList)
  {
    m_mergeItemPool.giveBack(p);
  }
#if GPM_BASE_CHANGE
  for (auto p : m_gpmList)
  {
    m_mergeItemPool.giveBack(p);
  }
#endif
  m_list.clear();
  m_backupList.clear();
#if GPM_BASE_CHANGE
  m_gpmList.clear();
#endif
}

void MergeItemList::init(size_t maxSize, ChromaFormat chromaFormat, int ctuWidth, int ctuHeight)
{
#if GPM_BASE_CHANGE
  m_list.reserve(maxSize + 1 + GEO_MAX_TRY_WEIGHTED_SATD); // to avoid reallocation when inserting a new item, and reserve enough space for GPM items
#else
  m_list.reserve(maxSize + 1); // to avoid reallocation when inserting a new item
#endif
  m_backupList.reserve(2);
#if GPM_BASE_CHANGE
  m_gpmList.reserve(GEO_MAX_TRY_WEIGHTED_SATD);
#endif
  m_chromaFormat = chromaFormat;
  m_ctuArea.x = 0;
  m_ctuArea.y = 0;
  m_ctuArea.width = ctuWidth;
  m_ctuArea.height = ctuHeight;
}

MergeItem* MergeItemList::allocateNewMergeItem()
{
  MergeItem* p = m_mergeItemPool.get();
  p->create(m_chromaFormat, m_ctuArea);

  return p;
}

void MergeItemList::insertMergeItemToList(MergeItem* p, bool trackInterLayerCand)
{
  if (m_list.empty())
  {
    m_list.push_back(p);
    m_numInterLayers += (trackInterLayerCand && p->useInterLayerRef) ? 1 : 0;
  }
  else if (m_list.size() == m_maxTrackingNum && p->cost >= m_list.back()->cost)
  {
    if (trackInterLayerCand && p->useInterLayerRef && m_numInterLayers < m_maxTrackingBackupNum)
    {
      insertMergeItemToBackupList(p);
    }
    else
    {
      m_mergeItemPool.giveBack(p);
    }
  }
  else
  {
    if (m_list.size() == m_maxTrackingNum)
    {
      if (trackInterLayerCand && m_list.back()->useInterLayerRef && (--m_numInterLayers) < m_maxTrackingBackupNum)
      {
        insertMergeItemToBackupList(m_list.back());
      }
      else
      {
        m_mergeItemPool.giveBack(m_list.back());
      }
      m_list.pop_back();
    }
    auto it = std::find_if(m_list.begin(), m_list.end(), [&p](const MergeItem *mi) { return p->cost < mi->cost; });
    m_list.insert(it, p);
    m_numInterLayers += (trackInterLayerCand && p->useInterLayerRef) ? 1 : 0;
  }
}

MergeItem* MergeItemList::getMergeItemInList(size_t index)
{
  return index < m_maxTrackingNum ? m_list[index] : nullptr;
}

void MergeItemList::resetList(size_t maxTrackingNum)
{
  for (auto p : m_list)
  {
    m_mergeItemPool.giveBack(p);
  }
  m_list.clear();
  m_list.reserve(maxTrackingNum);
  m_maxTrackingNum = maxTrackingNum;
  m_numInterLayers = 0;
}

#if GPM_BASE_CHANGE
MergeItem* MergeItemList::getMergeItemInGpmList(size_t index)
{
  return index < m_maxTrackingGpmNum && (m_gpmList.size() > index) ? m_gpmList[index] : nullptr;
}

void MergeItemList::resetGpmList(size_t maxNumGpmRD)
{
  for (auto p : m_gpmList)
  {
    m_mergeItemPool.giveBack(p);
  }
  m_gpmList.clear();
  m_gpmList.reserve(maxNumGpmRD);
  m_maxTrackingGpmNum = maxNumGpmRD;
}

void MergeItemList::insertMergeItemToGpmList(MergeItem* p)
{
  if (m_gpmList.empty())
  {
    m_gpmList.push_back(p);
  }
  else if (m_gpmList.size() == m_maxTrackingGpmNum && p->cost >= m_gpmList.back()->cost)
  {
    m_mergeItemPool.giveBack(p);
  }
  else
  {
    if (m_gpmList.size() == m_maxTrackingGpmNum)
    {
      m_mergeItemPool.giveBack(m_gpmList.back());
      m_gpmList.pop_back();
    }
    auto it = std::find_if(m_gpmList.begin(), m_gpmList.end(), [&p](const MergeItem* mi) { return p->cost < mi->cost; });
    m_gpmList.insert(it, p);
  }
}

void MergeItemList::insertGpmItemsToList(int pos)
{
  if (m_gpmList.size() == 0)
  {
    return;
  }

  double th = m_gpmList.size() == 1 ? MAX_DOUBLE : MRG_FAST_RATIO * m_gpmList[0]->cost;

  int numAdded = 0;

  if (pos != -1)
  {
    int curListSize = (int)m_list.size();
    for (int i = 0; i < curListSize - pos; i++)
    {
      m_mergeItemPool.giveBack(m_list.back());
      m_list.pop_back();
    }

    for (auto p : m_gpmList)
    {
      if ( p->cost > th )
      {
        break;
      }
      m_list.insert(m_list.end(), p);
      numAdded++;
    }
  }
  else
  {
    for (auto p : m_gpmList)
    {
      if (p->cost > th)
      {
        break;
      }
      numAdded++;
      auto it = std::find_if(m_list.begin(), m_list.end(), [&p](const MergeItem* mi) { return p->cost < mi->cost; });
      m_list.insert(it, p);
    }
  }

  m_maxTrackingNum += numAdded;

  const int rmSize = (int)m_gpmList.size() - numAdded;
  for (int i = 0; i < rmSize; i++)
  {
    m_mergeItemPool.giveBack(m_gpmList.back());
    m_gpmList.pop_back();
  }

  m_gpmList.clear();
}
#endif

void MergeItemList::insertMergeItemToBackupList(MergeItem* p)
{
  if (m_backupList.empty())
  {
    m_backupList.push_back(p);
  }
  else if (m_backupList.size() == m_maxTrackingBackupNum && p->cost >= m_backupList.back()->cost)
  {
    m_mergeItemPool.giveBack(p);
  }
  else
  {
    if (m_backupList.size() == m_maxTrackingBackupNum)
    {
      m_mergeItemPool.giveBack(m_backupList.back());
      m_backupList.pop_back();
    }
    auto it = std::find_if(m_backupList.begin(), m_backupList.end(), [&p](const MergeItem *mi) { return p->cost < mi->cost; });
    m_backupList.insert(it, p);
  }
}

void MergeItemList::resetBackupList(size_t maxTrackingBackupNum)
{
  for (auto p : m_backupList)
  {
    m_mergeItemPool.giveBack(p);
  }
  m_backupList.clear();
  m_backupList.reserve(2*maxTrackingBackupNum-1);
  m_maxTrackingBackupNum = maxTrackingBackupNum;
}

void MergeItemList::insertBackupItemsToList()
{
  if (m_backupList.size() == 0 || m_numInterLayers >= m_maxTrackingBackupNum)
  {
    return;
  }

  size_t backupSize          = m_backupList.size();
  size_t maxNumReplacedItems = std::min(m_backupList.size(), m_maxTrackingBackupNum - m_numInterLayers);
  int    numReplacedItems    = 0;
  while ( numReplacedItems < maxNumReplacedItems && m_list.size()>0 )
  {
    if (m_list.back()->useInterLayerRef)
    {
      m_backupList.push_back(m_list.back()); //temporarily insert in backup
      m_list.pop_back();
    }
    else
    {
      m_mergeItemPool.giveBack(m_list.back());
      m_list.pop_back();
      ++numReplacedItems;
    }
  }

  m_list.insert( m_list.end(), m_backupList.begin() + backupSize, m_backupList.end() );         //re-insert IL items temporarily placed in backup list.
  m_list.insert( m_list.end(), m_backupList.begin(), m_backupList.begin() + numReplacedItems ); //insert IL item initially in backup in replacement of removed non-IL items.
  m_numInterLayers += numReplacedItems;

  for (int i = 0; i < m_backupList.size() - numReplacedItems; i++)
  {
    m_mergeItemPool.giveBack(m_backupList.back());
  }
  m_backupList.clear();
}


//! \}
