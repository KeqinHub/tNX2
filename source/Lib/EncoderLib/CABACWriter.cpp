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

/** \file     CABACWriter.cpp
 *  \brief    Writer for low level syntax
 */

#include "CommonLib/Contexts.h"
#include "CABACWriter.h"

#include "EncLib.h"

#include "CommonLib/UnitTools.h"
#include "CommonLib/dtrace_buffer.h"

#include <map>
#include <algorithm>
#include <limits>


//! \ingroup EncoderLib
//! \{

#if JVET_AG0196_CABAC_RETRAIN
void CABACWriter::initCtxModels(Slice& slice)
#else
void CABACWriter::initCtxModels(const Slice& slice)
#endif
{
  int       qp                = slice.getSliceQp();
  SliceType sliceType         = slice.getSliceType();
  SliceType encCABACTableIdx  = slice.getEncCABACTableIdx();
  if( !slice.isIntra() && (encCABACTableIdx==B_SLICE || encCABACTableIdx==P_SLICE) && slice.getPPS()->getCabacInitPresentFlag() )
  {
    sliceType = encCABACTableIdx;
  }
#if JVET_AH0176_LOW_DELAY_B_CTX
  if (sliceType == B_SLICE && slice.getCheckLDC())
  {
    sliceType = L_SLICE;
  }
#endif

#if JVET_AG0196_CABAC_RETRAIN
  slice.setCabacInitSliceType(sliceType);
#endif
  m_binEncoder.reset(qp, (int) sliceType);
  m_binEncoder.setBaseLevel(slice.getRiceBaseLevel());
  m_binEncoder.riceStatReset(slice.getSPS()->getBitDepth(ChannelType::LUMA),
                             slice.getSPS()->getSpsRangeExtension().getPersistentRiceAdaptationEnabledFlag());
#if JVET_Z0135_TEMP_CABAC
  if (slice.getSPS()->getTempCabacInitMode())
  {
    m_CABACDataStore->loadCtxStates(&slice, getCtx());
  }
#endif
}

#if JVET_AI0087_BTCUS_RESTRICTION 
bool CABACWriter::isLumaNonBoundaryCu(const Partitioner& partitioner, SizeType picWidth, SizeType picHeight)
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

void CABACWriter::setBtFirstPart(Partitioner& partitioner, SizeType blockSize, PartSplit setValue)
{
  if (blockSize == 128)
  {
    partitioner.btFirstPartDecs[0] = setValue;
  }
  else if (blockSize == 64)
  {
    partitioner.btFirstPartDecs[1] = setValue;
  }
  else if (blockSize == 32)
  {
    partitioner.btFirstPartDecs[2] = setValue;
  }
  else if (blockSize == 16)
  {
    partitioner.btFirstPartDecs[3] = setValue;
  }
}
#endif

template <class BinProbModel>
SliceType xGetCtxInitId( const Slice& slice, const BinEncIf& binEncoder, Ctx& ctxTest )
{
  const CtxStore<BinProbModel>& ctxStoreTest = static_cast<const CtxStore<BinProbModel>&>( ctxTest );
  const CtxStore<BinProbModel>& ctxStoreRef  = static_cast<const CtxStore<BinProbModel>&>( binEncoder.getCtx() );
  int qp = slice.getSliceQp();
  if( !slice.isIntra() )
  {
    SliceType aSliceTypeChoices[] = { B_SLICE, P_SLICE };
    uint64_t  bestCost            = std::numeric_limits<uint64_t>::max();
    SliceType bestSliceType       = aSliceTypeChoices[0];
    for (uint32_t idx=0; idx<2; idx++)
    {
      uint64_t  curCost           = 0;
      SliceType curSliceType      = aSliceTypeChoices[idx];
#if JVET_AH0176_LOW_DELAY_B_CTX
      if (curSliceType == B_SLICE && slice.getCheckLDC())
      {
        ctxTest.init(qp, (int)L_SLICE);
      }
      else
      {
        ctxTest.init(qp, (int)curSliceType);
      }
#else
      ctxTest.init(qp, (int)curSliceType);
#endif
      for( int k = 0; k < Ctx::NumberOfContexts; k++ )
      {
        if( binEncoder.getNumBins(k) > 0 )
        {
          curCost += uint64_t( binEncoder.getNumBins(k) ) * ctxStoreRef[k].estFracExcessBits( ctxStoreTest[k] );
        }
      }
      if (curCost < bestCost)
      {
        bestSliceType = curSliceType;
        bestCost      = curCost;
      }
    }
    return bestSliceType;
  }
  else
  {
    return I_SLICE;
  }
}

SliceType CABACWriter::getCtxInitId( const Slice& slice )
{
  switch (m_testCtx.getBpmType())
  {
  case BpmType::STD: return xGetCtxInitId<BinProbModel_Std>(slice, m_binEncoder, m_testCtx);
  default:        return  NUMBER_OF_SLICE_TYPES;
  }
}

unsigned estBits( BinEncIf& binEnc, const std::vector<bool>& bins, const Ctx& ctx, const int ctxId, const uint8_t winSize )
{
  binEnc.initCtxAndWinSize( ctxId, ctx, winSize );
  binEnc.start();
  const std::size_t numBins   = bins.size();
  unsigned          startBits = binEnc.getNumWrittenBits();
  for( std::size_t binId = 0; binId < numBins; binId++ )
  {
    unsigned  bin = ( bins[binId] ? 1 : 0 );
    binEnc.encodeBin( bin, ctxId );
  }
  unsigned endBits    = binEnc.getNumWrittenBits();
  unsigned codedBits  = endBits - startBits;
  return   codedBits;
}

//================================================================================
//  clause 7.3.8.1
//--------------------------------------------------------------------------------
//    void  end_of_slice()
//================================================================================

void CABACWriter::end_of_slice()
{
  m_binEncoder.encodeBinTrm(1);
  m_binEncoder.finish();
}

#if JVET_V0094_AF0112_BILATERAL_FILTER
void CABACWriter::bif(const ComponentID compID, const Slice& slice, const BifParams& bifParams)
{
  for (int i = 0; i < bifParams.numBlocks; ++i)
  {
    bif(compID, slice, bifParams, i);
  }
}

void CABACWriter::bif(const ComponentID compID, const Slice& slice, const BifParams& bifParams, unsigned ctuRsAddr)
{
  const PPS& pps = *slice.getPPS();

  if (isLuma(compID) && !pps.getUseBIF())
  {
    return;
  }

#if JVET_X0071_CHROMA_BILATERAL_FILTER
  if (isChroma(compID) && !pps.getUseChromaBIF())
  {
    return;
  }
#endif

  if (ctuRsAddr == 0)
  {
    m_binEncoder.encodeBinEP(bifParams.allCtuOn);
    if (bifParams.allCtuOn == 0)
    {
      m_binEncoder.encodeBinEP(bifParams.frmOn);
    }
  }

  if (bifParams.allCtuOn == 0 && bifParams.frmOn)
  {
    m_binEncoder.encodeBin(bifParams.ctuOn[ctuRsAddr], Ctx::BifCtrlFlags[compID]());
  }
}
#endif
//================================================================================
//  clause 7.3.8.2
//--------------------------------------------------------------------------------
//    bool  coding_tree_unit( cs, area, qp, ctuRsAddr, skipSao, skipAlf )
//================================================================================

void CABACWriter::coding_tree_unit(CodingStructure &cs, const UnitArea &area, EnumArray<int, ChannelType> &qps,
                                   unsigned ctuRsAddr, bool skipSao /* = false */, bool skipAlf /* = false */)
{
  DTRACE(g_trace_ctx, D_SYNTAX, "coding_tree_unit() pos=(%d,%d)\n", area.lx(), area.ly());
  CUCtx           cuCtx(qps[ChannelType::LUMA]);
  QTBTPartitioner partitioner;

  partitioner.initCtu(area, ChannelType::LUMA, *cs.slice);
#if NN_LF_UNIFIED
  if (cs.sps->getNnlfUnifiedEnabledFlag() && !skipSao && ctuRsAddr == 0)
  {
    writeNnlfUnifiedParameters(cs);
  }
#endif
  if( !skipSao )
  {
    sao( *cs.slice, ctuRsAddr );
  }
#if CCSAO
  if ( !skipSao )
  {
    for ( int compIdx = 0; compIdx < getNumberValidComponents( cs.pcv->chrFormat ); compIdx++ )
    {
      if (cs.slice->m_ccSaoComParam.enabled[compIdx] && cs.slice->m_ccSaoComParam.reusePrv[compIdx] != CCSAO_REUSE_PARAM_CTU)
      {
        const int setNum = cs.slice->m_ccSaoComParam.setNum[compIdx];

        const int      ry = ctuRsAddr / cs.pcv->widthInCtus;
        const int      rx = ctuRsAddr % cs.pcv->widthInCtus;
        const Position lumaPos(rx * cs.pcv->maxCUWidth, ry * cs.pcv->maxCUHeight);

        codeCcSaoControlIdc(cs.slice->m_ccSaoControl[compIdx][ctuRsAddr], cs, ComponentID(compIdx), ctuRsAddr, cs.slice->m_ccSaoControl[compIdx], lumaPos, setNum);
        // Allocated ccSaoControl in setupCcSaoPrv, assigned here
        g_ccSaoPrvParam[compIdx][0].ccSaoControl[ctuRsAddr] = cs.slice->m_ccSaoControl[compIdx][ctuRsAddr];
      }
    }
  }
#endif
  if (!skipAlf)
  {
#if JVET_AL0153_ALF_CCCM
    lfCccm(cs, ctuRsAddr);
#endif
    for (int compIdx = 0; compIdx < MAX_NUM_COMPONENT; compIdx++)
    {
      ComponentID compID = (ComponentID)compIdx;
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU 
      if (compIdx == COMPONENT_Y || (compIdx != COMPONENT_Y && !cs.slice->getAlfReuseFlag((ComponentID)compIdx)))
#endif
      codeAlfCtuEnableFlag(cs, ctuRsAddr, compIdx, nullptr);
#if ALF_IMPROVEMENT
      AlfMode m = cs.slice->getAlfEnabledFlag(compID) ? cs.slice->getPic()->getAlfModes(compIdx)[ctuRsAddr] : AlfMode::OFF;
#endif
      if (isLuma(compID))
      {
#if ALF_IMPROVEMENT        
        if (m != AlfMode::OFF)
        {
          codeAlfCtuFilterIndex(cs, ctuRsAddr, m);
          if(!isAlfLumaFixed(m))
          {
            int apsIdx = cs.slice->getAlfApsIdsLuma()[alfLumaApsIdx(m)];
            codeAlfCtuAlternative(cs, ctuRsAddr, COMPONENT_Y, cs.slice->getAlfAPSs()[apsIdx]->getAlfAPSParam().numAlternativesLuma, alfLumaAltIdx(m));
          }
        }
#else
        codeAlfCtuFilterIndex(cs, ctuRsAddr, cs.slice->getAlfEnabledFlag(COMPONENT_Y));
#endif
      }
      if (isChroma(compID))
      {
#if ALF_IMPROVEMENT
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
        if (m != AlfMode::OFF && (!cs.slice->getAlfReuseFlag(compID)))
#else
        if (m != AlfMode::OFF)
#endif
        {
          int apsIdx = cs.slice->getAlfApsIdChroma();
          codeAlfCtuAlternative(cs, ctuRsAddr, compID, cs.slice->getAlfAPSs()[apsIdx]->getAlfAPSParam().numAlternativesChroma, m - AlfMode::CHROMA0);
        }
#else
        AlfMode *alfModes =
          cs.slice->getAlfEnabledFlag(compID) ? cs.slice->getPic()->getAlfModes(compIdx) : nullptr;
        if (alfModes != nullptr && alfModes[ctuRsAddr] != AlfMode::OFF)
        {
          codeAlfCtuAlternative( cs, ctuRsAddr, compIdx );
        }
#endif
      }
    }
  }

  if ( !skipAlf )
  {
    for ( int compIdx = 1; compIdx < getNumberValidComponents( cs.pcv->chrFormat ); compIdx++ )
    {
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
      if (cs.slice->m_ccAlfFilterParam.ccAlfFilterEnabled[compIdx - 1] && (!cs.slice->getCcalfReuseFlag(ComponentID(compIdx))))
#else
      if (cs.slice->m_ccAlfFilterParam.ccAlfFilterEnabled[compIdx - 1])
#endif
      {
        const int filterCount   = cs.slice->m_ccAlfFilterParam.ccAlfFilterCount[compIdx - 1];

        const int      ry = ctuRsAddr / cs.pcv->widthInCtus;
        const int      rx = ctuRsAddr % cs.pcv->widthInCtus;
        const Position lumaPos(rx * cs.pcv->maxCUWidth, ry * cs.pcv->maxCUHeight);

        codeCcAlfFilterControlIdc(cs.slice->m_ccAlfFilterControl[compIdx - 1][ctuRsAddr], cs, ComponentID(compIdx),
                                  ctuRsAddr, cs.slice->m_ccAlfFilterControl[compIdx - 1], lumaPos, filterCount);
      }
    }
  }

#if JVET_AK0065_TALF
  const TAlfControl talfControl = cs.slice->getTAlfControl();
  if (!skipAlf && talfControl.enabledFlag)
  {
    const int            ry = ctuRsAddr / cs.pcv->widthInCtus;
    const int            rx = ctuRsAddr % cs.pcv->widthInCtus;
    const Position lumaPos(rx * cs.pcv->maxCUWidth, ry * cs.pcv->maxCUHeight);
    const int apsId = talfControl.apsIds[cs.slice->m_tAlfCtbControl[ctuRsAddr].setIdx];
    const int filterCount = cs.slice->getTAlfAPSs()[apsId]->getTAlfAPSParam().filterCount;
    const int numSets = int(talfControl.apsIds.size());
    const bool newFilters = talfControl.newFilters;
    codeTAlfFilterControlIdc(cs.slice->m_tAlfCtbControl[ctuRsAddr], cs, COMPONENT_Y, ctuRsAddr, cs.slice->m_tAlfCtbControl, lumaPos, filterCount, numSets, newFilters);
  }
#endif
#if TU_256
  if (CS::isDualITree(cs) && isChromaEnabled(cs.pcv->chrFormat) && cs.pcv->maxCUWidth > std::min<int>( MAX_TB_SIZEY, MAX_INTRA_SIZE ))
#else
  if (CS::isDualITree(cs) && isChromaEnabled(cs.pcv->chrFormat) && cs.pcv->maxCUWidth > 64)
#endif
  {
    CUCtx           chromaCuCtx(qps[ChannelType::CHROMA]);
    QTBTPartitioner chromaPartitioner;
    chromaPartitioner.initCtu(area, ChannelType::CHROMA, *cs.slice);
    coding_tree(cs, partitioner, cuCtx, &chromaPartitioner, &chromaCuCtx);
    qps[ChannelType::LUMA]   = cuCtx.qp;
    qps[ChannelType::CHROMA] = chromaCuCtx.qp;
  }
  else
  {
    coding_tree(cs, partitioner, cuCtx);
    qps[ChannelType::LUMA] = cuCtx.qp;
    if (CS::isDualITree(cs) && isChromaEnabled(cs.pcv->chrFormat))
    {
      CUCtx cuCtxChroma(qps[ChannelType::CHROMA]);
      partitioner.initCtu(area, ChannelType::CHROMA, *cs.slice);
      coding_tree(cs, partitioner, cuCtxChroma);
      qps[ChannelType::CHROMA] = cuCtxChroma.qp;
    }
  }
}

//================================================================================
//  clause 7.3.8.3
//--------------------------------------------------------------------------------
//    void  sao             ( slice, ctuRsAddr )
//    void  sao_block_params  ( saoPars, bitDepths, sliceEnabled, leftMergeAvail, aboveMergeAvail, onlyEstMergeInfo )
//    void  sao_offset_params ( ctbPars, compID, sliceEnabled, bitDepth )
//================================================================================

void CABACWriter::sao( const Slice& slice, unsigned ctuRsAddr )
{
  const SPS& sps = *slice.getSPS();
  if( !sps.getSAOEnabledFlag() )
  {
    return;
  }

  CodingStructure     &cs           = *slice.getPic()->cs;
  const PreCalcValues &pcv          = *cs.pcv;
  const SAOBlkParam   &saoCtuParams = cs.picture->getSAO()[ctuRsAddr];

  const bool sliceSaoLumaFlag = slice.getSaoEnabledFlag(ChannelType::LUMA);
  const bool sliceSaoChromaFlag =
    slice.getSaoEnabledFlag(ChannelType::CHROMA) && isChromaEnabled(sps.getChromaFormatIdc());

  if (!sliceSaoLumaFlag && !sliceSaoChromaFlag)
  {
    return;
  }

  const bool sliceEnabled[3] = { sliceSaoLumaFlag, sliceSaoChromaFlag, sliceSaoChromaFlag };

  const int frameWidthInCtus = pcv.widthInCtus;

  const int ry = ctuRsAddr / frameWidthInCtus;
  const int rx = ctuRsAddr - ry * frameWidthInCtus;

  const Position pos(rx * cs.pcv->maxCUWidth, ry * cs.pcv->maxCUHeight);

  const unsigned curSliceIdx = slice.getIndependentSliceIdx();
  const TileIdx  curTileIdx  = cs.pps->getTileIdx(pos);

  const bool leftMergeAvail =
    cs.getCURestricted(pos.offset(-(int) pcv.maxCUWidth, 0), pos, curSliceIdx, curTileIdx, ChannelType::LUMA)
    != nullptr;
  const bool aboveMergeAvail =
    cs.getCURestricted(pos.offset(0, -(int) pcv.maxCUHeight), pos, curSliceIdx, curTileIdx, ChannelType::LUMA)
    != nullptr;

  sao_block_params(saoCtuParams, sps.getBitDepths(), sliceEnabled, leftMergeAvail, aboveMergeAvail, false);
}

void CABACWriter::sao_block_params(const SAOBlkParam &saoPars, const BitDepths &bitDepths, const bool *sliceEnabled,
                                   bool leftMergeAvail, bool aboveMergeAvail, bool onlyEstMergeInfo)
{
  bool isLeftMerge  = false;
  bool isAboveMerge = false;
  if( leftMergeAvail )
  {
    // sao_merge_left_flag
    isLeftMerge = (saoPars[COMPONENT_Y].modeIdc == SAOMode::MERGE
                   && saoPars[COMPONENT_Y].typeIdc.mergeType == SAOModeMergeTypes::LEFT);
    m_binEncoder.encodeBin((isLeftMerge), Ctx::SaoMergeFlag());
  }
  if( aboveMergeAvail && !isLeftMerge )
  {
    // sao_merge_above_flag
    isAboveMerge = (saoPars[COMPONENT_Y].modeIdc == SAOMode::MERGE
                    && saoPars[COMPONENT_Y].typeIdc.mergeType == SAOModeMergeTypes::ABOVE);
    m_binEncoder.encodeBin((isAboveMerge), Ctx::SaoMergeFlag());
  }
  if( onlyEstMergeInfo )
  {
    return; //only for RDO
  }
  if( !isLeftMerge && !isAboveMerge )
  {
    // explicit parameters
    for( int compIdx=0; compIdx < MAX_NUM_COMPONENT; compIdx++ )
    {
      sao_offset_params(saoPars[compIdx], ComponentID(compIdx), sliceEnabled[compIdx],
                        bitDepths[toChannelType(ComponentID(compIdx))]);
    }
  }
}

void CABACWriter::sao_offset_params(const SAOOffset &ctbPars, ComponentID compID, bool sliceEnabled, int bitDepth)
{
  if( !sliceEnabled )
  {
    CHECK(ctbPars.modeIdc != SAOMode::OFF, "Sao must be off, if it is disabled on slice level");
    return;
  }
  const bool isFirstCompOfChType = ( getFirstComponentOfChannel( toChannelType(compID) ) == compID );

  if( isFirstCompOfChType )
  {
    // sao_type_idx_luma / sao_type_idx_chroma
    if (ctbPars.modeIdc == SAOMode::OFF)
    {
      m_binEncoder.encodeBin(0, Ctx::SaoTypeIdx());
    }
    else if (ctbPars.typeIdc.newType == SAOModeNewTypes::BO)
    {
      m_binEncoder.encodeBin(1, Ctx::SaoTypeIdx());
      m_binEncoder.encodeBinEP(0);
    }
    else
    {
      CHECK(!(ctbPars.typeIdc.newType < SAOModeNewTypes::START_BO), "Unspecified error");
      m_binEncoder.encodeBin(1, Ctx::SaoTypeIdx());
      m_binEncoder.encodeBinEP(1);
    }
  }

  if (ctbPars.modeIdc == SAOMode::NEW)
  {
    const int maxOffsetQVal = SampleAdaptiveOffset::getMaxOffsetQVal( bitDepth );
    int       numClasses    = (ctbPars.typeIdc.newType == SAOModeNewTypes::BO ? 4 : NUM_SAO_EO_CLASSES);
    int       k             = 0;
    int       offset[4];
    for( int i = 0; i < numClasses; i++ )
    {
      if (ctbPars.typeIdc.newType != SAOModeNewTypes::BO && i == SAO_CLASS_EO_PLAIN)
      {
        continue;
      }
      int classIdx =
        (ctbPars.typeIdc.newType == SAOModeNewTypes::BO ? (ctbPars.typeAuxInfo + i) % NUM_SAO_BO_CLASSES : i);
      offset[k++]  = ctbPars.offset[classIdx];
    }

    // sao_offset_abs
    for( int i = 0; i < 4; i++ )
    {
      unsigned absOffset = ( offset[i] < 0 ? -offset[i] : offset[i] );
      unary_max_eqprob( absOffset, maxOffsetQVal );
    }

    // band offset mode
    if (ctbPars.typeIdc.newType == SAOModeNewTypes::BO)
    {
      // sao_offset_sign
      for( int i = 0; i < 4; i++ )
      {
        if( offset[i] )
        {
          m_binEncoder.encodeBinEP((offset[i] < 0));
        }
      }
      // sao_band_position
      m_binEncoder.encodeBinsEP(ctbPars.typeAuxInfo, NUM_SAO_BO_CLASSES_LOG2);
    }
    // edge offset mode
    else
    {
      if( isFirstCompOfChType )
      {
        // sao_eo_class_luma / sao_eo_class_chroma
        CHECK(ctbPars.typeIdc.newType < SAOModeNewTypes::START_EO, "sao edge offset class is outside valid range");
        m_binEncoder.encodeBinsEP(to_underlying(ctbPars.typeIdc.newType) - to_underlying(SAOModeNewTypes::START_EO),
                                  NUM_SAO_EO_TYPES_LOG2);
      }
    }
  }
}

#if CCSAO
void CABACWriter::codeCcSaoControlIdc(uint8_t idcVal, CodingStructure &cs, const ComponentID compID,
                                      const int curIdx, const uint8_t *controlIdc, Position lumaPos,
                                      const int setNum)
{
  CHECK(idcVal > setNum, "Set index is too large");

  const uint32_t curSliceIdx    = cs.slice->getIndependentSliceIdx();
  const uint32_t curTileIdx     = cs.pps->getTileIdx( lumaPos );
  Position       leftLumaPos    = lumaPos.offset(-(int)cs.pcv->maxCUWidth, 0);
  Position       aboveLumaPos   = lumaPos.offset(0, -(int)cs.pcv->maxCUWidth);
  bool           leftAvail      = cs.getCURestricted( leftLumaPos,  lumaPos, curSliceIdx, curTileIdx, ChannelType::LUMA ) ? true : false;
  bool           aboveAvail     = cs.getCURestricted( aboveLumaPos, lumaPos, curSliceIdx, curTileIdx, ChannelType::LUMA ) ? true : false;
  int            ctxt           = 0;

  if (leftAvail)
  {
    ctxt += ( controlIdc[curIdx - 1]) ? 1 : 0;
  }
  if (aboveAvail)
  {
    ctxt += (controlIdc[curIdx - cs.pcv->widthInCtus]) ? 1 : 0;
  }
  ctxt += ( compID == COMPONENT_Y  ) ? 0 
        : ( compID == COMPONENT_Cb ) ? 3 : 6;

  m_binEncoder.encodeBin( ( idcVal == 0 ) ? 0 : 1, Ctx::CcSaoControlIdc( ctxt ) ); // ON/OFF flag is context coded
  if ( idcVal > 0 )
  {
    int val = (idcVal - 1);
    while ( val )
    {
      m_binEncoder.encodeBinEP( 1 );
      val--;
    }
    if ( idcVal < setNum )
    {
      m_binEncoder.encodeBinEP( 0 );
    }
  }
  DTRACE( g_trace_ctx, D_SYNTAX, "cc_sao_control_idc() compID=%d pos=(%d,%d) ctxt=%d, setNum=%d, idcVal=%d\n", compID, lumaPos.x, lumaPos.y, ctxt, setNum, idcVal );
}
#endif

//================================================================================
//  clause 7.3.8.4
//--------------------------------------------------------------------------------
//    void  coding_tree       ( cs, partitioner, cuCtx )
//    void  split_cu_flag     ( split, cs, partitioner )
//    void  split_cu_mode_mt  ( split, cs, partitioner )
//================================================================================

void CABACWriter::coding_tree(const CodingStructure& cs, Partitioner& partitioner, CUCtx& cuCtx, Partitioner* pPartitionerChroma, CUCtx* pCuCtxChroma)
{
  const PPS      &pps         = *cs.pps;
  const UnitArea &currArea    = partitioner.currArea();
  const CodingUnit &cu          = *cs.getCU(currArea.block(partitioner.chType), partitioner.chType);

  // Reset delta QP coding flag and ChromaQPAdjustemt coding flag
  //Note: do not reset qg at chroma CU
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if (pps.getUseDQP() && partitioner.currQgEnable())
#else
  if( pps.getUseDQP() && partitioner.currQgEnable() && !isChroma( partitioner.chType ) )
#endif
  {
    cuCtx.qgStart    = true;
    cuCtx.isDQPCoded          = false;
  }
  if( cs.slice->getUseChromaQpAdj() && partitioner.currQgChromaEnable() )
  {
    cuCtx.isChromaQpAdjCoded  = false;
  }
  // Reset delta QP coding flag and ChromaQPAdjustemt coding flag
  if (CS::isDualITree(cs) && pPartitionerChroma != nullptr)
  {
    if (pps.getUseDQP() && pPartitionerChroma->currQgEnable())
    {
      pCuCtxChroma->qgStart    = true;
      pCuCtxChroma->isDQPCoded = false;
    }
    if (cs.slice->getUseChromaQpAdj() && pPartitionerChroma->currQgChromaEnable())
    {
      pCuCtxChroma->isChromaQpAdjCoded = false;
    }
  }

  const PartSplit splitMode = CU::getSplitAtDepth( cu, partitioner.currDepth );

  split_cu_mode( splitMode, cs, partitioner 
#if JVET_AI0087_BTCUS_RESTRICTION
    , true
#endif
  );

#if JVET_AI0087_BTCUS_RESTRICTION
  CHECK(!partitioner.canSplit(splitMode, cs, false, false), "The chosen split mode is invalid!");
#else
  CHECK( !partitioner.canSplit( splitMode, cs ), "The chosen split mode is invalid!" );
#endif

  if( splitMode != CU_DONT_SPLIT )
  {
#if TU_256
    const int maxSize = std::min<int>( MAX_TB_SIZEY, MAX_INTRA_SIZE );
    if (CS::isDualITree(cs) && pPartitionerChroma != nullptr
        && (partitioner.currArea().lwidth() >= maxSize || partitioner.currArea().lheight() >= maxSize))
#else
    if (CS::isDualITree(cs) && pPartitionerChroma != nullptr
        && (partitioner.currArea().lwidth() >= 64 || partitioner.currArea().lheight() >= 64))
#endif
    {
      partitioner.splitCurrArea(CU_QUAD_SPLIT, cs);
      pPartitionerChroma->splitCurrArea(CU_QUAD_SPLIT, cs);
      bool beContinue     = true;
      bool lumaContinue   = true;
      bool chromaContinue = true;

      while (beContinue)
      {
#if TU_256
        if (partitioner.currArea().lwidth() > maxSize || partitioner.currArea().lheight() > maxSize)
#else
        if (partitioner.currArea().lwidth() > 64 || partitioner.currArea().lheight() > 64)
#endif
        {
          if (cs.picture->block(partitioner.chType).contains(partitioner.currArea().block(partitioner.chType).pos()))
          {
            coding_tree(cs, partitioner, cuCtx, pPartitionerChroma, pCuCtxChroma);
          }
          lumaContinue   = partitioner.nextPart(cs);
          chromaContinue = pPartitionerChroma->nextPart(cs);
          CHECK(lumaContinue != chromaContinue, "luma chroma partition should be matched");
          beContinue = lumaContinue;
        }
        else
        {
          // dual tree coding under 64x64 block
          if (cs.picture->block(partitioner.chType).contains(partitioner.currArea().block(partitioner.chType).pos()))
          {
            coding_tree(cs, partitioner, cuCtx);
          }
          lumaContinue = partitioner.nextPart(cs);
          if (cs.picture->block(pPartitionerChroma->chType)
                .contains(pPartitionerChroma->currArea().block(pPartitionerChroma->chType).pos()))
          {
            coding_tree(cs, *pPartitionerChroma, *pCuCtxChroma);
          }
          chromaContinue = pPartitionerChroma->nextPart(cs);
          CHECK(lumaContinue != chromaContinue, "luma chroma partition should be matched");
          beContinue = lumaContinue;
        }
      }
      partitioner.exitCurrSplit();
      pPartitionerChroma->exitCurrSplit();
    }
    else
    {
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      const ModeType modeTypeParent = partitioner.modeType;
      const ModeType modeTypeChild  = CU::getModeTypeAtDepth(cu, partitioner.currDepth);
      mode_constraint(splitMode, cs, partitioner, modeTypeChild);
      partitioner.modeType = modeTypeChild;

      bool chromaNotSplit = modeTypeParent == MODE_TYPE_ALL && modeTypeChild == MODE_TYPE_INTRA ? true : false;
      CHECK(chromaNotSplit && partitioner.chType != ChannelType::LUMA, "chType must be luma");
      if (partitioner.treeType == TREE_D)
      {
        partitioner.treeType = chromaNotSplit ? TREE_L : TREE_D;
      }
#endif
      partitioner.splitCurrArea( splitMode, cs );

      do
      {
        if (cs.picture->block(partitioner.chType).contains(partitioner.currArea().block(partitioner.chType).pos()))
        {
          coding_tree( cs, partitioner, cuCtx );
        }
      } while( partitioner.nextPart( cs ) );

      partitioner.exitCurrSplit();
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      if( chromaNotSplit )
      {
        if (isChromaEnabled(cs.pcv->chrFormat))
        {
          CHECK(partitioner.chType != ChannelType::LUMA, "must be luma status");
          partitioner.chType   = ChannelType::CHROMA;
          partitioner.treeType = TREE_C;

          if (cs.picture->block(partitioner.chType).contains(partitioner.currArea().block(partitioner.chType).pos()))
          {
            coding_tree(cs, partitioner, cuCtx);
          }
        }

        //recover
        partitioner.chType   = ChannelType::LUMA;
        partitioner.treeType = TREE_D;
      }
      partitioner.modeType = modeTypeParent;
#endif
    }
    return;
  }

  // Predict QP on start of quantization group
  if( cuCtx.qgStart )
  {
    cuCtx.qgStart = false;
    cuCtx.qp = CU::predictQP( cu, cuCtx.qp );
  }
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  CHECK( cu.treeType != partitioner.treeType, "treeType mismatch" );
#endif

#if JVET_AG0117_CABAC_SPATIAL_TUNING
  // If context data collection is active and if on bottom of the CTU, start the counters
  if (m_binEncoder.getBinBuffer())
  {
    m_binEncoder.setBinBufferActive(CU::isOnCtuBottom(cu));
  }
#endif
  // coding unit
  coding_unit( cu, partitioner, cuCtx );

#if JVET_AG0117_CABAC_SPATIAL_TUNING
  // Done with the data collection for this CU
  if (m_binEncoder.getBinBuffer())
  {
    m_binEncoder.setBinBufferActive(false);
  }
#endif
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if (cu.chType == ChannelType::CHROMA)
  {
    DTRACE_COND( (isEncoding()), g_trace_ctx, D_QP, "[chroma CU]x=%d, y=%d, w=%d, h=%d, qp=%d\n", cu.Cb().x, cu.Cb().y, cu.Cb().width, cu.Cb().height, cu.qp );
  }
  else
  {
#endif
    DTRACE_COND((isEncoding()), g_trace_ctx, D_QP, "x=%d, y=%d, w=%d, h=%d, qp=%d\n", cu.Y().x, cu.Y().y, cu.Y().width,
                cu.Y().height, cu.qp);
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  }
#endif

#if ENABLE_TRACING //pred samples trace
  {
    bool chromaValid = cu.Cb().valid() && cu.Cr().valid();
    bool lumaValid   = cu.Y().valid();
    for( uint32_t c = 0; c < MAX_NUM_COMPONENT; c++ )
    {
      const ComponentID compID = ComponentID( c );
      if((compID == COMPONENT_Y && !lumaValid) || 
         (compID != COMPONENT_Y && !chromaValid))
      {
        continue;
      }          
      const CompArea&   compArea = cu.blocks[compID];
      const CPelBuf predPel = cs.picture->getPredBuf( compArea );
      DTRACE_PEL_BUF_COND(( !isEncoding() ), D_PRED_SAMPLES, predPel, cu, cu.predMode, compID);
    }
  }
#endif
  DTRACE_BLOCK_REC_COND( ( !isEncoding() ), cs.picture->getRecoBuf( cu ), cu, cu.predMode );
}

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
void CABACWriter::mode_constraint( const PartSplit split, const CodingStructure& cs, Partitioner& partitioner, const ModeType modeType )
{
  CHECK( split == CU_DONT_SPLIT, "splitMode shall not be no split" );
  int val = cs.signalModeCons( split, partitioner, partitioner.modeType );
  if( val == LDT_MODE_TYPE_SIGNAL )
  {
    CHECK( modeType == MODE_TYPE_ALL, "shall not be no constraint case" );
    bool flag = modeType == MODE_TYPE_INTRA;
    int ctxIdx = DeriveCtx::CtxModeConsFlag( cs, partitioner );
    m_binEncoder.encodeBin(flag, Ctx::ModeConsFlag(ctxIdx));
    DTRACE( g_trace_ctx, D_SYNTAX, "mode_cons_flag() flag=%d\n", flag );
  }
  else if( val == LDT_MODE_TYPE_INFER )
  {
    assert( modeType == MODE_TYPE_INTRA );
  }
  else
  {
    assert( modeType == partitioner.modeType );
  }
}
#endif

void CABACWriter::split_cu_mode( const PartSplit split, const CodingStructure& cs, Partitioner& partitioner 
#if JVET_AI0087_BTCUS_RESTRICTION
  , bool updatePartInfo
#endif
)
{
#if JVET_AI0087_BTCUS_RESTRICTION
  bool disableBTV = false;
  bool disableBTH = false;

  if (CABACWriter::isLumaNonBoundaryCu(partitioner, cs.picture->lwidth(), cs.picture->lheight()))
  {
    if ((partitioner.currBtDepth == 0) && (partitioner.currArea().lwidth() == partitioner.currArea().lheight()))
    {
      if (updatePartInfo)
      {
        CABACWriter::setBtFirstPart(partitioner, partitioner.currArea().lwidth(), CTU_LEVEL);
      }
    }

    if ((partitioner.currBtDepth == 1) && (partitioner.currPartIdx() == 1))
    {
      if (partitioner.currPartLevel().split == CU_HORZ_SPLIT)   // BTH Case
      {
        if (updatePartInfo)
        {
          if (partitioner.currArea().lwidth() == 128 && partitioner.btFirstPartDecs[0] == CU_VERT_SPLIT)
          {
            disableBTV = true;
          }
          else if (partitioner.currArea().lwidth() == 64 && partitioner.btFirstPartDecs[1] == CU_VERT_SPLIT)
          {
            disableBTV = true;
          }
          else if (partitioner.currArea().lwidth() == 32 && partitioner.btFirstPartDecs[2] == CU_VERT_SPLIT)
          {
            disableBTV = true;
          }
          else if (partitioner.currArea().lwidth() == 16 && partitioner.btFirstPartDecs[3] == CU_VERT_SPLIT)
          {
            disableBTV = true;
          }
        }
        else
        {
          if (partitioner.currArea().lwidth() == 128 && cs.btFirstPartDecs[0] == CU_VERT_SPLIT)
          {
            disableBTV = true;
          }
          else if (partitioner.currArea().lwidth() == 64 && cs.btFirstPartDecs[1] == CU_VERT_SPLIT)
          {
            disableBTV = true;
          }
          else if (partitioner.currArea().lwidth() == 32 && cs.btFirstPartDecs[2] == CU_VERT_SPLIT)
          {
            disableBTV = true;
          }
          else if (partitioner.currArea().lwidth() == 16 && cs.btFirstPartDecs[3] == CU_VERT_SPLIT)
          {
            disableBTV = true;
          }
        }
      }
      else if (partitioner.currPartLevel().split == CU_VERT_SPLIT)   // BTV Case
      {
        if (updatePartInfo)
        {
          if (partitioner.currArea().lheight() == 128 && partitioner.btFirstPartDecs[0] == CU_HORZ_SPLIT)
          {
            disableBTH = true;
          }
          else if (partitioner.currArea().lheight() == 64 && partitioner.btFirstPartDecs[1] == CU_HORZ_SPLIT)
          {
            disableBTH = true;
          }
          else if (partitioner.currArea().lheight() == 32 && partitioner.btFirstPartDecs[2] == CU_HORZ_SPLIT)
          {
            disableBTH = true;
          }
          else if (partitioner.currArea().lheight() == 16 && partitioner.btFirstPartDecs[3] == CU_HORZ_SPLIT)
          {
            disableBTH = true;
          }
        }
        else
        {
          if (partitioner.currArea().lheight() == 128 && cs.btFirstPartDecs[0] == CU_HORZ_SPLIT)
          {
            disableBTH = true;
          }
          else if (partitioner.currArea().lheight() == 64 && cs.btFirstPartDecs[1] == CU_HORZ_SPLIT)
          {
            disableBTH = true;
          }
          else if (partitioner.currArea().lheight() == 32 && cs.btFirstPartDecs[2] == CU_HORZ_SPLIT)
          {
            disableBTH = true;
          }
          else if (partitioner.currArea().lheight() == 16 && cs.btFirstPartDecs[3] == CU_HORZ_SPLIT)
          {
            disableBTH = true;
          }
        }
      }
    }
}
#endif
  bool canNo, canQt, canBh, canBv, canTh, canTv;
#if JVET_AH0135_TEMPORAL_PARTITIONING
  unsigned maxMtt;
  partitioner.canSplit( cs, canNo, canQt, canBh, canBv, canTh, canTv, maxMtt 
#if JVET_AI0087_BTCUS_RESTRICTION
    , disableBTV, disableBTH
#endif
  );
#else
  partitioner.canSplit( cs, canNo, canQt, canBh, canBv, canTh, canTv 
#if JVET_AI0087_BTCUS_RESTRICTION
    , disableBTV, disableBTH
#endif
  );
#endif

  bool canSpl[6] = { canNo, canQt, canBh, canBv, canTh, canTv };

  unsigned ctxSplit = 0, ctxQtSplit = 0, ctxBttHV = 0, ctxBttH12 = 0, ctxBttV12;
  DeriveCtx::CtxSplit( cs, partitioner, ctxSplit, ctxQtSplit, ctxBttHV, ctxBttH12, ctxBttV12, canSpl 
#if JVET_AI0087_BTCUS_RESTRICTION
    , disableBTV, disableBTH
#endif
  );

  const bool canSplit = canBh || canBv || canTh || canTv || canQt;
  const bool isNo     = split == CU_DONT_SPLIT;
#if JVET_AH0135_TEMPORAL_PARTITIONING
  bool canBtt = canBh || canBv || canTh || canTv;
  const bool isQt = split == CU_QUAD_SPLIT;
#endif

  if( canNo && canSplit )
  {
#if JVET_AH0135_TEMPORAL_PARTITIONING
    bool colSplitPredExist = false;
    SplitPred currentSplitPred;

    Picture* pColPic = cs.slice->getRefPic(RefPicList(cs.slice->isInterB() ? 1 - cs.slice->getColFromL0Flag() : 0), cs.slice->getColRefIdx());
    if (!cs.slice->isIntra() && pColPic != NULL && !pColPic->isRefScaled(cs.sps, cs.pps) && pColPic->cs->slice != NULL
      && (pColPic->cs->area.Y().contains(partitioner.currArea().blocks[(int)partitioner.chType].pos().offset((partitioner.currArea().blocks[(int)partitioner.chType].lumaSize().width) >> 1,
        ((partitioner.currArea().blocks[(int)partitioner.chType].lumaSize().height) >> 1)))))
    {
      currentSplitPred = pColPic->cs->getQtDepthInfo(partitioner.currArea().blocks[(int)partitioner.chType].pos().offset((partitioner.currArea().blocks[(int)partitioner.chType].lumaSize().width) >> 1,
        ((partitioner.currArea().blocks[(int)partitioner.chType].lumaSize().height) >> 1)));
      colSplitPredExist = true;
    }
    if (colSplitPredExist && (partitioner.currQtDepth < currentSplitPred.qtDetphCol))
    {
      if (canQt && canBtt)
      {
        m_binEncoder.encodeBin(isQt, Ctx::SplitQtFlag(ctxQtSplit));
        canBtt = false;
        if (isQt)
        {
          return;
        }
        else
        {
          m_binEncoder.encodeBin(!isNo, Ctx::SplitFlag(ctxSplit));
        }
      }
      else
      {
        m_binEncoder.encodeBin(!isNo, Ctx::SplitFlag(ctxSplit));
      }
    }
    else
    {
#endif
    m_binEncoder.encodeBin(!isNo, Ctx::SplitFlag(ctxSplit));
#if JVET_AH0135_TEMPORAL_PARTITIONING
    }
#endif
  }

  DTRACE( g_trace_ctx, D_SYNTAX, "split_cu_mode() ctx=%d split=%d\n", ctxSplit, !isNo );

  if( isNo )
  {
    return;
  }

#if !JVET_AH0135_TEMPORAL_PARTITIONING
  const bool canBtt = canBh || canBv || canTh || canTv;
  const bool isQt   = split == CU_QUAD_SPLIT;
#endif

  if( canQt && canBtt )
  {
    m_binEncoder.encodeBin(isQt, Ctx::SplitQtFlag(ctxQtSplit));
  }

  DTRACE( g_trace_ctx, D_SYNTAX, "split_cu_mode() ctx=%d qt=%d\n", ctxQtSplit, isQt );

  if( isQt )
  {
    return;
  }

  const bool canHor = canBh || canTh;
  const bool canVer = canBv || canTv;
  const bool  isVer = split == CU_VERT_SPLIT || split == CU_TRIV_SPLIT;

  if( canVer && canHor )
  {
    m_binEncoder.encodeBin(isVer, Ctx::SplitHvFlag(ctxBttHV));
  }

  const bool can14 = isVer ? canTv : canTh;
  const bool can12 = isVer ? canBv : canBh;
  const bool  is12 = isVer ? ( split == CU_VERT_SPLIT ) : ( split == CU_HORZ_SPLIT );

  if( can12 && can14 )
  {
    m_binEncoder.encodeBin(is12, Ctx::Split12Flag(isVer ? ctxBttV12 : ctxBttH12));
  }

#if JVET_AI0087_BTCUS_RESTRICTION
  if (CABACWriter::isLumaNonBoundaryCu(partitioner, cs.picture->lwidth(), cs.picture->lheight()))
  {
    if (updatePartInfo && (partitioner.currBtDepth == 1) && (partitioner.currPartIdx() == 0))
    {
      if (partitioner.currPartLevel().split == CU_HORZ_SPLIT)   // BTH Case
      {
        if (split == CU_VERT_SPLIT)
        {
          CABACWriter::setBtFirstPart(partitioner, partitioner.currArea().lwidth(), CU_VERT_SPLIT);
        }
        else
        {
          CABACWriter::setBtFirstPart(partitioner, partitioner.currArea().lwidth(), CTU_LEVEL);
        }
      }
      else if (partitioner.currPartLevel().split == CU_VERT_SPLIT)   // BTV Case
      {
        if (split == CU_HORZ_SPLIT)
        {
          CABACWriter::setBtFirstPart(partitioner, partitioner.currArea().lheight(), CU_HORZ_SPLIT);
        }
        else
        {
          CABACWriter::setBtFirstPart(partitioner, partitioner.currArea().lheight(), CTU_LEVEL);
        }
      }
    }
  }
#endif
  DTRACE( g_trace_ctx, D_SYNTAX, "split_cu_mode() ctxHv=%d ctx12=%d mode=%d\n", ctxBttHV, isVer ? ctxBttV12 : ctxBttH12, split );
}

//================================================================================
//  clause 7.3.8.5
//--------------------------------------------------------------------------------
//    void  coding_unit               ( cu, partitioner, cuCtx )
//    void  cu_skip_flag              ( cu )
//    void  pred_mode                 ( cu )
//    void  part_mode                 ( cu )
//    void  cu_pred_data              ( pus )
//    void  cu_lic_flag               ( cu )
//    void  intra_luma_pred_modes     ( pus )
//    void  intra_chroma_pred_mode    ( pu )
//    void  cu_residual               ( cu, partitioner, cuCtx )
//    void  rqt_root_cbf              ( cu )
//    void  end_of_ctu                ( cu, cuCtx )
//================================================================================

void CABACWriter::coding_unit( const CodingUnit& cu, Partitioner& partitioner, CUCtx& cuCtx )
{
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  DTRACE(g_trace_ctx, D_SYNTAX, "coding_unit() pos=(%d,%d) size=%dx%d chType=%d depth=%d\n", cu.blocks[(int)cu.chType].x, cu.blocks[(int)cu.chType].y, cu.blocks[(int)cu.chType].width, cu.blocks[(int)cu.chType].height, (int)cu.chType, cu.depth);
#else
  DTRACE( g_trace_ctx, D_SYNTAX, "coding_unit() treeType=%d modeType=%d\n", cu.treeType, cu.modeType );
#endif
  CodingStructure& cs = *cu.cs;

  // skip flag
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if ((!cs.slice->isIntra() || cs.slice->getUseIBC()) && cu.Y().valid())
#else
  if ((!cs.slice->isIntra() || cs.slice->getSPS()->getIBCFlag()) && cu.Y().valid())
#endif
  {
    cu_skip_flag( cu );
  }


  // skip data
  if( cu.skip )
  {
    CHECK( !cu.firstPU->mergeFlag, "Merge flag has to be on!" );
    CHECK(cu.colorTransform, "ACT should not be enabled for skip mode");
    PredictionUnit&   pu = *cu.firstPU;
    prediction_unit ( pu );
#if ENABLE_OBMC
    // it just sets the OBMC flag and does not parse any syntax.
    obmc_flag        ( cu );
#endif
#if INTER_LIC
    cu_lic_flag(cu);
#endif
    end_of_ctu      ( cu, cuCtx );
    return;
  }

  // prediction mode and partitioning data
  pred_mode ( cu );
  if (CU::isIntra(cu))
  {
    adaptive_color_transform(cu);
  }
  if (CU::isPLT(cu))
  {
    CHECK(cu.colorTransform, "ACT should not be enabled for PLT mode");
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if (CS::isDualITree(*cu.cs))
#else
    if (cu.isSepTree())
#endif
    {
      if (isLuma(partitioner.chType))
      {
        cu_palette_info(cu, COMPONENT_Y, 1, cuCtx);
      }
      if (isChromaEnabled(cu.chromaFormat) && partitioner.chType == ChannelType::CHROMA)
      {
        cu_palette_info(cu, COMPONENT_Cb, 2, cuCtx);
      }
    }
    else
    {
      cu_palette_info(cu, COMPONENT_Y, getNumberValidComponents(cu.chromaFormat), cuCtx);
    }
    end_of_ctu(cu, cuCtx);
    return;
  }

  // prediction data ( intra prediction modes / reference indexes + motion vectors )
  cu_pred_data( cu );

  // residual data ( coded block flags + transform coefficient levels )
  cu_residual( cu, partitioner, cuCtx );

  // end of cu
  end_of_ctu( cu, cuCtx );
}

void CABACWriter::cu_skip_flag( const CodingUnit& cu )
{
  unsigned ctxId = DeriveCtx::CtxSkipFlag( cu );

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if (cu.slice->isIntra() && cu.cs->slice->getUseIBC())
#else
  if (cu.slice->isIntra() && cu.cs->slice->getSPS()->getIBCFlag())
#endif
#else
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if ((cu.slice->isIntra() || cu.isConsIntra()) && cu.cs->slice->getUseIBC())
#else
  if ((cu.slice->isIntra() || cu.isConsIntra()) && cu.cs->slice->getSPS()->getIBCFlag())
#endif
#endif
  {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    if( !cu.slice->getSPS()->getUseIbcMerge() )
    {      
      return;
    }
#endif

    if (CU::canUseIbc(cu))   // disable IBC mode larger than 64x64
    {
      m_binEncoder.encodeBin((cu.skip), Ctx::SkipFlag(ctxId));
      DTRACE(g_trace_ctx, D_SYNTAX, "cu_skip_flag() ctx=%d skip=%d\n", ctxId, cu.skip ? 1 : 0);
    }
    return;
  }
#if !INTER_RM_SIZE_CONSTRAINTS
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if ( !cu.cs->slice->getUseIBC() && cu.lwidth() == 4 && cu.lheight() == 4 )
#else
  if ( !cu.cs->slice->getSPS()->getIBCFlag() && cu.lwidth() == 4 && cu.lheight() == 4 )
#endif
  {
    return;
  }
#endif

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if( !cu.cs->slice->getUseIBC() && cu.isConsIntra() )
#else
  if( !cu.cs->slice->getSPS()->getIBCFlag() && cu.isConsIntra() )
#endif
  {
    return;
  }
#endif

  m_binEncoder.encodeBin((cu.skip), Ctx::SkipFlag(ctxId));

  DTRACE( g_trace_ctx, D_SYNTAX, "cu_skip_flag() ctx=%d skip=%d\n", ctxId, cu.skip ? 1 : 0 );
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if (cu.skip && cu.cs->slice->getUseIBC())
#else
  if (cu.skip && cu.cs->slice->getSPS()->getIBCFlag())
#endif
  {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    if( !cu.slice->getSPS()->getUseIbcMerge() )
    {
      CHECKD(CU::isIBC(cu), "IBC skip shall not be used with IBC merge disabled");
    }
    else
#endif
    // disable IBC mode larger than 64x64 and disable IBC when only allowing inter mode
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if( CU::canUseIbc(cu) )
#else
    if (CU::canUseIbc(cu) && !cu.isConsInter())
#endif
    {
#if !INTER_RM_SIZE_CONSTRAINTS
      if ( cu.lwidth() == 4 && cu.lheight() == 4 )
      {
        return;
      }
#endif
      unsigned ctxidx = DeriveCtx::CtxIBCFlag(cu);
      m_binEncoder.encodeBin(CU::isIBC(cu) ? 1 : 0, Ctx::IBCFlag(ctxidx));
      DTRACE(g_trace_ctx, D_SYNTAX, "ibc() ctx=%d cu.predMode=%d\n", ctxidx, cu.predMode);
    }
  }
}

void CABACWriter::pred_mode( const CodingUnit& cu )
{
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if (cu.cs->slice->getUseIBC() && cu.chType != ChannelType::CHROMA)
#else
  if (cu.cs->slice->getSPS()->getIBCFlag() && cu.chType != ChannelType::CHROMA)
#endif
  {
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if( cu.isConsInter() )
    {
      assert( CU::isInter( cu ) );
      return;
    }
#endif

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
#if INTER_RM_SIZE_CONSTRAINTS
    if (cu.cs->slice->isIntra())
#else
    if (cu.cs->slice->isIntra() || (cu.lwidth() == 4 && cu.lheight() == 4))
#endif
#else
#if INTER_RM_SIZE_CONSTRAINTS
    if ( cu.cs->slice->isIntra() || cu.isConsIntra() )
#else
    if ( cu.cs->slice->isIntra() || ( cu.lwidth() == 4 && cu.lheight() == 4 ) || cu.isConsIntra() )
#endif
#endif
    {
      if (CU::canUseIbc(cu))
      {
        unsigned ctxidx = DeriveCtx::CtxIBCFlag(cu);
        m_binEncoder.encodeBin(CU::isIBC(cu), Ctx::IBCFlag(ctxidx));
      }
      if (!CU::isIBC(cu) && cu.cs->slice->getSPS()->getPLTMode() && cu.lwidth() <= 64 && cu.lheight() <= 64 && (cu.lumaSize().width * cu.lumaSize().height > 16) )
      {
        m_binEncoder.encodeBin(CU::isPLT(cu), Ctx::PLTFlag(0));
      }
    }
    else
    {
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      if( cu.isConsInter() )
      {
        return;
      }
#endif
      m_binEncoder.encodeBin((CU::isIntra(cu) || CU::isPLT(cu)), Ctx::PredMode(DeriveCtx::CtxPredModeFlag(cu)));
      if (CU::isIntra(cu) || CU::isPLT(cu))
      {
        if (cu.cs->slice->getSPS()->getPLTMode() && cu.lwidth() <= 64 && cu.lheight() <= 64 && (cu.lumaSize().width * cu.lumaSize().height > 16) )
        {
          m_binEncoder.encodeBin(CU::isPLT(cu), Ctx::PLTFlag(0));
        }
      }
      else
      {
        if (CU::canUseIbc(cu))   // disable IBC mode larger than 64x64
        {
          unsigned ctxidx = DeriveCtx::CtxIBCFlag(cu);
          m_binEncoder.encodeBin(CU::isIBC(cu), Ctx::IBCFlag(ctxidx));
        }
      }
    }
  }
  else
  {
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if( cu.isConsInter() )
    {
      assert( CU::isInter( cu ) );
      return;
    }
#endif

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
#if INTER_RM_SIZE_CONSTRAINTS
    if (cu.cs->slice->isIntra())
#else
    if (cu.cs->slice->isIntra() || (cu.lwidth() == 4 && cu.lheight() == 4))
#endif
#else
#if INTER_RM_SIZE_CONSTRAINTS
    if ( cu.cs->slice->isIntra() || cu.isConsIntra() )
#else
    if ( cu.cs->slice->isIntra() || ( cu.lwidth() == 4 && cu.lheight() == 4 ) || cu.isConsIntra() )
#endif
#endif
    {
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      if (cu.cs->slice->getSPS()->getPLTMode() && cu.lwidth() <= 64 && cu.lheight() <= 64 && (((!isLuma(cu.chType)) && (cu.chromaSize().width * cu.chromaSize().height > 16)) || ((isLuma(cu.chType)) && ((cu.lumaSize().width * cu.lumaSize().height) > 16))) && (CS::isDualITree(*cu.cs) || isLuma(cu.chType)))
#else
      if (cu.cs->slice->getSPS()->getPLTMode() && cu.lwidth() <= 64 && cu.lheight() <= 64 && ( ( (!isLuma(cu.chType)) && (cu.chromaSize().width * cu.chromaSize().height > 16) ) || ((isLuma(cu.chType)) && ((cu.lumaSize().width * cu.lumaSize().height) > 16 ) )  ) && (!cu.isLocalSepTree() || isLuma(cu.chType)  ) )
#endif
      {
        m_binEncoder.encodeBin((CU::isPLT(cu)), Ctx::PLTFlag(0));
      }
      return;
    }
    m_binEncoder.encodeBin((CU::isIntra(cu) || CU::isPLT(cu)), Ctx::PredMode(DeriveCtx::CtxPredModeFlag(cu)));

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if ((CU::isIntra(cu) || CU::isPLT(cu)) && cu.cs->slice->getSPS()->getPLTMode() && cu.lwidth() <= 64 && cu.lheight() <= 64 && (((!isLuma(cu.chType)) && (cu.chromaSize().width * cu.chromaSize().height > 16)) || ((isLuma(cu.chType)) && ((cu.lumaSize().width * cu.lumaSize().height) > 16))) && (CS::isDualITree(*cu.cs) || isLuma(cu.chType)))
#else
    if ((CU::isIntra(cu) || CU::isPLT(cu)) && cu.cs->slice->getSPS()->getPLTMode() && cu.lwidth() <= 64 && cu.lheight() <= 64 && ( ( (!isLuma(cu.chType)) && (cu.chromaSize().width * cu.chromaSize().height > 16) ) || ((isLuma(cu.chType)) && ((cu.lumaSize().width * cu.lumaSize().height) > 16 ) )  ) && (!cu.isLocalSepTree() || isLuma(cu.chType)  )  )
#endif
    {
      m_binEncoder.encodeBin((CU::isPLT(cu)), Ctx::PLTFlag(0));
    }
  }
}

void CABACWriter::bdpcm_mode( const CodingUnit& cu, const ComponentID compID )
{
  if (!cu.cs->sps->getBDPCMEnabledFlag())
  {
    return;
  }
  if (!CU::bdpcmAllowed(cu, compID))
  {
    return;
  }

  const BdpcmMode bdpcmMode = cu.getBdpcmMode(compID);

  unsigned ctxId = isLuma(compID) ? 0 : 2;
  m_binEncoder.encodeBin(bdpcmMode != BdpcmMode::NONE ? 1 : 0, Ctx::BDPCMMode(ctxId));

  if (bdpcmMode != BdpcmMode::NONE)
  {
    m_binEncoder.encodeBin(bdpcmMode != BdpcmMode::HOR ? 1 : 0, Ctx::BDPCMMode(ctxId + 1));
  }
  if (isLuma(compID))
  {
    DTRACE(g_trace_ctx, D_SYNTAX, "bdpcm_mode(%d) x=%d, y=%d, w=%d, h=%d, bdpcm=%d\n", ChannelType::LUMA,
           cu.lumaPos().x, cu.lumaPos().y, cu.lwidth(), cu.lheight(), cu.bdpcmMode);
  }
  else
  {
    DTRACE(g_trace_ctx, D_SYNTAX, "bdpcm_mode(%d) x=%d, y=%d, w=%d, h=%d, bdpcm=%d\n", ChannelType::CHROMA,
           cu.chromaPos().x, cu.chromaPos().y, cu.chromaSize().width, cu.chromaSize().height, cu.bdpcmModeChroma);
  }
}

void CABACWriter::cu_pred_data( const CodingUnit& cu )
{
  if( CU::isIntra( cu ) )
  {
    if( cu.Y().valid() )
    {
      bdpcm_mode( cu, COMPONENT_Y );
    }

    intra_luma_pred_modes  ( cu );
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if ((!cu.Y().valid() || (!CS::isDualITree(*cu.cs) && cu.Y().valid())) && isChromaEnabled(cu.chromaFormat))
#else
    if( ( !cu.Y().valid() || ( !cu.isSepTree() && cu.Y().valid() ) ) && isChromaEnabled(cu.chromaFormat) )
#endif
    {
      bdpcm_mode(cu, ComponentID(ChannelType::CHROMA));
    }
    intra_chroma_pred_modes( cu );
    return;
  }
  if (!cu.Y().valid()) // dual tree chroma CU
  {
    return;
  }
  for( auto &pu : CU::traversePUs( cu ) )
  {
    prediction_unit( pu );
  }

  imv_mode   ( cu );
  affine_amvr_mode( cu );
#if JVET_AC0104_IBC_BVD_PREDICTION
  for (auto &pu : CU::traversePUs(cu))
  {
    mvsd_data(pu);
  }
#endif
#if INTER_LIC
  cu_lic_flag(cu);
#endif
  cu_bcw_flag( cu );
#if ENABLE_OBMC
  obmc_flag  ( cu );
#endif
}

void CABACWriter::cu_bcw_flag(const CodingUnit& cu)
{
  if(!CU::isBcwIdxCoded(cu))
  {
    return;
  }
#if AMVP_MERGE_MODE
  auto &pu = *cu.firstPU;
  if (pu.amvpMergeModeFlag[REF_PIC_LIST_0] || pu.amvpMergeModeFlag[REF_PIC_LIST_1])
  {
    return;
  }
#endif

  CHECK(!(BCW_NUM > 1 && (BCW_NUM == 2 || (BCW_NUM & 0x01) == 1)), " !( BCW_NUM > 1 && ( BCW_NUM == 2 || ( BCW_NUM & 0x01 ) == 1 ) ) ");
  const uint8_t bcwCodingIdx = (uint8_t)g_BcwCodingOrder[CU::getValidBcwIdx(cu)];

  const int32_t numBcw = (cu.slice->getCheckLDC()) ? 5 : 3;
  m_binEncoder.encodeBin((bcwCodingIdx == 0 ? 0 : 1), Ctx::BcwIdx(0));
  if(numBcw > 2 && bcwCodingIdx != 0)
  {
    const uint32_t prefixNumBits = numBcw - 2;
    const uint32_t step = 1;

    uint8_t idx = 1;
    for(int ui = 0; ui < prefixNumBits; ++ui)
    {
      if (bcwCodingIdx == idx)
      {
        m_binEncoder.encodeBinEP(0);
        break;
      }
      else
      {
        m_binEncoder.encodeBinEP(1);
        idx += step;
      }
    }
  }

  DTRACE(g_trace_ctx, D_SYNTAX, "cu_bcw_flag() bcw_idx=%d\n", cu.bcwIdx ? 1 : 0);
#if MULTI_HYP_PRED
  mh_pred_data(*cu.firstPU);
#endif
}
#if ENABLE_OBMC
void CABACWriter::obmc_flag(const CodingUnit& cu)
{
  //obmc is false
  if (!cu.cs->sps->getUseOBMC() || CU::isIBC(cu) || cu.predMode == MODE_INTRA  || cu.predMode == MODE_PLT 
    || cu.lwidth() * cu.lheight() < 32)
  {
    return;
  }
#if JVET_AG0098_AMVP_WITH_SBTMVP
  if (cu.firstPU->amvpSbTmvpFlag)
  {
    CHECK(!cu.obmcFlag, "obmc flag should be true for AMVP with SbTMVP mode");
    return;
  }
#endif
  //obmc is true
  if (cu.firstPU->mergeFlag)
  {
    return;
  }
  bool ctxCond = cu.affine == false;
#if MULTI_HYP_PRED
  ctxCond = ctxCond || cu.firstPU->addHypData.size() > 0;
#endif
  m_binEncoder.encodeBin(cu.obmcFlag ? 1 : 0, ctxCond ? Ctx::ObmcFlag(0) : Ctx::ObmcFlag(1));
  DTRACE(g_trace_ctx, D_SYNTAX, "obmc_flag() pos=(%d,%d) ctx=%d obmc_flag=%d\n", cu.lx(), cu.ly(), ctxCond ? 0 : 1, cu.obmcFlag);
}
#endif
void CABACWriter::xWriteTruncBinCode(const uint32_t symbol, const uint32_t numSymbols)
{
  CHECKD(symbol >= numSymbols, "symbol must be less than numSymbols");

  const int thresh = floorLog2(numSymbols);

  const int val = 1 << thresh;

  const int b = numSymbols - val;

  if (symbol < val - b)
  {
    m_binEncoder.encodeBinsEP(symbol, thresh);
  }
  else
  {
    m_binEncoder.encodeBinsEP(symbol + val - b, thresh + 1);
  }
}

void CABACWriter::extend_ref_line(const PredictionUnit& pu)
{

  const CodingUnit& cu = *pu.cu;
  if (!cu.Y().valid() || !CU::isIntra(cu) || !isLuma(cu.chType) || cu.bdpcmMode != BdpcmMode::NONE)
  {
    return;
  }
  if( !cu.cs->sps->getUseMRL() )
  {
    return;
  }
#if JVET_AH0065_RELAX_LINE_BUFFER
  bool isFirstLineOfCtu = cu.block(COMPONENT_Y).y == 0;
#else
  bool isFirstLineOfCtu = (((cu.block(COMPONENT_Y).y)&((cu.cs->sps)->getMaxCUWidth() - 1)) == 0);
#endif
  if (isFirstLineOfCtu)
  {
    return;
  }
  int multiRefIdx = pu.multiRefIdx;
#if JVET_Y0116_EXTENDED_MRL_LIST
  if (MRL_NUM_REF_LINES > 1)
  {
    m_binEncoder.encodeBin(multiRefIdx != MULTI_REF_LINE_IDX[0], Ctx::MultiRefLineIdx(0));
    if (MRL_NUM_REF_LINES > 2 && multiRefIdx != MULTI_REF_LINE_IDX[0])
    {
      m_binEncoder.encodeBin(multiRefIdx != MULTI_REF_LINE_IDX[1], Ctx::MultiRefLineIdx(1));
      if (MRL_NUM_REF_LINES > 3 && multiRefIdx != MULTI_REF_LINE_IDX[1]
        )
      {
        m_binEncoder.encodeBin(multiRefIdx != MULTI_REF_LINE_IDX[2], Ctx::MultiRefLineIdx(2));
        if (MRL_NUM_REF_LINES > 4 && multiRefIdx != MULTI_REF_LINE_IDX[2])
        {
          m_binEncoder.encodeBin(multiRefIdx != MULTI_REF_LINE_IDX[3], Ctx::MultiRefLineIdx(3));
          if (MRL_NUM_REF_LINES > 5 && multiRefIdx != MULTI_REF_LINE_IDX[3])
          {
            m_binEncoder.encodeBin(multiRefIdx != MULTI_REF_LINE_IDX[4], Ctx::MultiRefLineIdx(4));
          }
        }
      }
    }
  }
#else
  if (MRL_NUM_REF_LINES > 1)
  {

    m_binEncoder.encodeBin(multiRefIdx != MULTI_REF_LINE_IDX[0], Ctx::MultiRefLineIdx(0));

    if (MRL_NUM_REF_LINES > 2 && multiRefIdx != MULTI_REF_LINE_IDX[0])
    {
      m_binEncoder.encodeBin(multiRefIdx != MULTI_REF_LINE_IDX[1], Ctx::MultiRefLineIdx(1));
    }
  }
#endif
}

void CABACWriter::extend_ref_line(const CodingUnit& cu)
{
  if (!cu.Y().valid() || !CU::isIntra(cu) || !isLuma(cu.chType) || cu.bdpcmMode != BdpcmMode::NONE)
  {
    return;
  }
  if( !cu.cs->sps->getUseMRL() )
  {
    return;
  }

  const int numBlocks = CU::getNumPUs(cu);
  const PredictionUnit* pu = cu.firstPU;

  for (int k = 0; k < numBlocks; k++)
  {
#if JVET_AH0065_RELAX_LINE_BUFFER
    bool isFirstLineOfCtu = cu.block(COMPONENT_Y).y == 0;
#else
    bool isFirstLineOfCtu = (((cu.block(COMPONENT_Y).y)&((cu.cs->sps)->getMaxCUWidth() - 1)) == 0);
#endif
    if (isFirstLineOfCtu)
    {
      return;
    }
    int multiRefIdx = pu->multiRefIdx;
#if JVET_Y0116_EXTENDED_MRL_LIST
    if (MRL_NUM_REF_LINES > 1)
    {
      m_binEncoder.encodeBin(multiRefIdx != MULTI_REF_LINE_IDX[0], Ctx::MultiRefLineIdx(0));
      if (MRL_NUM_REF_LINES > 2 && multiRefIdx != MULTI_REF_LINE_IDX[0])
      {

        m_binEncoder.encodeBin(multiRefIdx != MULTI_REF_LINE_IDX[1], Ctx::MultiRefLineIdx(1));

        if (MRL_NUM_REF_LINES > 3 && multiRefIdx != MULTI_REF_LINE_IDX[1]

          )
        {
          m_binEncoder.encodeBin(multiRefIdx != MULTI_REF_LINE_IDX[2], Ctx::MultiRefLineIdx(2));
          if (MRL_NUM_REF_LINES > 4 && multiRefIdx != MULTI_REF_LINE_IDX[2])
          {
            m_binEncoder.encodeBin(multiRefIdx != MULTI_REF_LINE_IDX[3], Ctx::MultiRefLineIdx(3));
            if (MRL_NUM_REF_LINES > 5 && multiRefIdx != MULTI_REF_LINE_IDX[3])
            {
              m_binEncoder.encodeBin(multiRefIdx != MULTI_REF_LINE_IDX[4], Ctx::MultiRefLineIdx(4));
            }
          }
        }
      }
    }
#else
    if (MRL_NUM_REF_LINES > 1)
    {
      m_binEncoder.encodeBin(multiRefIdx != MULTI_REF_LINE_IDX[0], Ctx::MultiRefLineIdx(0));

      if (MRL_NUM_REF_LINES > 2 && multiRefIdx != MULTI_REF_LINE_IDX[0])
      {
        m_binEncoder.encodeBin(multiRefIdx != MULTI_REF_LINE_IDX[1], Ctx::MultiRefLineIdx(1));
      }

    }
#endif
    pu = pu->next;
  }
}

void CABACWriter::intra_luma_pred_modes( const CodingUnit& cu )
{
  if( !cu.Y().valid() )
  {
    return;
  }

  if (cu.bdpcmMode != BdpcmMode::NONE)
  {
    cu.firstPU->intraDir[ChannelType::LUMA] = cu.bdpcmMode == BdpcmMode::VER ? VER_IDX : HOR_IDX;
    return;
  }
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  cu_pnn_flag(cu);
  if ((cu.firstPU)->intraDir[ChannelType::LUMA] == PNN_IDX)
  {
    return;
  }
#if ENABLE_DIMD
  if (cu.slice->getPnnMode())
  {
    cu_dimd_flag(cu);
  }
  if (cu.dimd)
  {
    return;
  }
#endif
#endif
#if DIMD
  dimd_flag(cu);
  if (cu.dimdFlag)
  {
    return;
  }
#endif
#if INTRA_TMP
  int tmpMaxSize = cu.cs->sps->getIntraTMPMaxSize();
  if( cu.lwidth() <= tmpMaxSize && cu.lheight() <= tmpMaxSize )
  {
    tmp_flag(cu);
    if( cu.tmpFlag )
    {
      return;
    }
  }
#endif
  mip_flag(cu);
  if (cu.mipFlag)
  {
    mip_pred_modes(cu);
    return;
  }
#if TIMD
  cu_timd_flag(cu);
  if (cu.timdFlag)
  {
    return;
  }
#endif
#if EIP
  cu_eip_flag(cu);
  if (cu.eipFlag)
  {
    return;
  }
#endif

#if JVET_AK0059_MDIP
  mdip_flag(cu);
  if (cu.mdipFlag)
  {
    return;
  }
#endif
#if SGPM
  sgpm_flag(cu);
  if (cu.sgpmFlag)
  {
    return;
  }
#endif

#if TMRL
  if (CU::allowTmrl(cu))
  {
    cuTmrlFlag(cu);
    if (cu.tmrlFlag)
    {
      return;
    }
  }
  else
  {
    extend_ref_line(cu);
  }
#else
  extend_ref_line( cu );
#endif

  const int numBlocks = CU::getNumPUs( cu );
#if !SECONDARY_MPM
  const int numMPMs   = NUM_MOST_PROBABLE_MODES;
  unsigned  mpmPreds   [4][numMPMs];
  unsigned  mpmIdxs    [4];
  unsigned  ipred_modes [4];
#endif

  const PredictionUnit* pu = cu.firstPU;

  // prev_intra_luma_pred_flag
  for( int k = 0; k < numBlocks; k++ )
  {
#if !SECONDARY_MPM
    unsigned*  mpmPred   = mpmPreds[k];
    unsigned&  mpmIdx    = mpmIdxs[k];
    unsigned&  ipred_mode = ipred_modes[k];
    PU::getIntraMPMs( *pu, mpmPred );

    ipred_mode = pu->intraDir[ChannelType::LUMA];
    mpmIdx    = numMPMs;
    for( unsigned idx = 0; idx < numMPMs; idx++ )
    {
      if( ipred_mode == mpmPred[idx] )
      {
        mpmIdx = idx;
        break;
      }
    }
#endif
    if ( pu->multiRefIdx )
    {
#if SECONDARY_MPM
      CHECK(!pu->mpmFlag, "use of non-MPM");
#else
      CHECK(mpmIdx >= numMPMs, "use of non-MPM");
#endif
    }
    else
    {
#if SECONDARY_MPM
      m_binEncoder.encodeBin(pu->mpmFlag, Ctx::IntraLumaMpmFlag());
#else
      m_binEncoder.encodeBin(mpmIdx < numMPMs, Ctx::IntraLumaMpmFlag());
#endif
    }

    pu = pu->next;
  }

  pu = cu.firstPU;

  // mpm_idx / rem_intra_luma_pred_mode
  for( int k = 0; k < numBlocks; k++ )
  {
#if SECONDARY_MPM
    if(pu->mpmFlag)
#else
    const unsigned& mpmIdx = mpmIdxs[k];
    if( mpmIdx < numMPMs )
#endif
    {
#if SECONDARY_MPM
      const unsigned mpmIdx = pu->intraPredIdx;
#endif

      unsigned ctx = 1;
#if SECONDARY_MPM
      unsigned ctx2 = (ctx ? (pu->multiRefIdx == 0 ? 2 : 1) : 0);
#endif
#if JVET_AL0125_IMPROVEMENT_ON_MPM
      bool plannar = false;
      if (cu.slice->getPnnMode() && IntraPredictionNN::hasPnnPrediction(cu))
      {
        plannar = true;
      }
#endif
      if (pu->multiRefIdx == 0)
      {
#if JVET_AL0125_IMPROVEMENT_ON_MPM
        if (plannar)
        {
          m_binEncoder.encodeBin(mpmIdx > 0, Ctx::IntraLumaMPMfistIdxFlag());
        }
        else
        {
          m_binEncoder.encodeBin(mpmIdx > 0, Ctx::IntraLumaPlanarFlag(ctx));
        }
#else
        m_binEncoder.encodeBin(mpmIdx > 0, Ctx::IntraLumaPlanarFlag(ctx));
#endif
      }
      if (mpmIdx)
      {
#if SECONDARY_MPM
        m_binEncoder.encodeBin(mpmIdx > 1, Ctx::IntraLumaMPMIdx(0 + ctx2));
#else
        m_binEncoder.encodeBinEP(mpmIdx > 1);
#endif
      }
      if (mpmIdx > 1)
      {
        m_binEncoder.encodeBinEP(mpmIdx > 2);
      }
      if (mpmIdx > 2)
      {
        m_binEncoder.encodeBinEP(mpmIdx > 3);
      }
      if (mpmIdx > 3)
      {
        m_binEncoder.encodeBinEP(mpmIdx > 4);
      }
    }
    else
    {
#if !SECONDARY_MPM
      unsigned* mpmPred   = mpmPreds[k];
      unsigned  ipred_mode = ipred_modes[k];

      // sorting of MPMs
      std::sort( mpmPred, mpmPred + numMPMs );
#endif

#if SECONDARY_MPM
      if( pu->secondMpmFlag )
      {
        uint8_t secondaryMPMIdx = pu->intraPredIdx - NUM_PRIMARY_MOST_PROBABLE_MODES;
        m_binEncoder.encodeBin(1, Ctx::IntraLumaSecondMpmFlag());
#if JVET_AD0085_MPM_SORTING
        if (cu.cs->sps->getUseMpmSorting())
        {
          int       ctxId         = 0;
          const int maxNumCtxBins = (NUM_SECONDARY_MOST_PROBABLE_MODES / 4) - 1;
          int       prefixIdx     = secondaryMPMIdx / 4;
          for (int val = 0; val < maxNumCtxBins; val++)
          {
            unsigned int bin = (val == prefixIdx ? 0 : 1);
            m_binEncoder.encodeBin(bin, Ctx::IntraLumaSecondMpmIdx(ctxId++));
            if (!bin)
            {
              break;
            }
          }

          m_binEncoder.encodeBinsEP(secondaryMPMIdx - prefixIdx * 4, 2);
        }
        else
        {
#endif
          m_binEncoder.encodeBinsEP(secondaryMPMIdx, 4);
#if JVET_AD0085_MPM_SORTING
        }
#endif
      }
      else
      {
        m_binEncoder.encodeBin(0, Ctx::IntraLumaSecondMpmFlag());
                 
        unsigned nonMPMIdx = pu->intraPredIdx;
#if JVET_AK0059_MDIP
        if (cu.cs->sps->getUseMdip() && (cu.cs->sps->getUseDimd() || (!cu.cs->sps->getUseDimd() && CU::allowMdip(cu))))
        {
          const int numNonMpm = CU::allowMdip(cu) ? NUM_NON_MPM_MODES : NUM_NON_MPM_MODES + MDIP_NUM;
          xWriteTruncBinCode(nonMPMIdx, numNonMpm);   // Remaining mode is truncated binary coded
        }
        else
        {
          xWriteTruncBinCode(nonMPMIdx,  NUM_LUMA_MODE - NUM_MOST_PROBABLE_MODES);   // Remaining mode is truncated binary coded
        }
#else
        xWriteTruncBinCode(nonMPMIdx,
                           NUM_LUMA_MODE - NUM_MOST_PROBABLE_MODES);   // Remaining mode is truncated binary coded
#endif
      }
#else
      std::sort(mpmPred, mpmPred + numMPMs);

      for (int idx = numMPMs - 1; idx >= 0; idx--)
      {
        if (ipred_mode > mpmPred[idx])
        {
          ipred_mode--;
        }
      }
      CHECK(ipred_mode >= 64, "Incorrect mode");
      xWriteTruncBinCode(ipred_mode,
                         NUM_LUMA_MODE - NUM_MOST_PROBABLE_MODES);   // Remaining mode is truncated binary coded
#endif
    }

#if JVET_AC0105_DIRECTIONAL_PLANAR
#if SECONDARY_MPM
#if PDP
    const bool& enablePlanarSort = PU::determinePDPTemp(*pu);
#if JVET_AL0125_IMPROVEMENT_ON_MPM
    bool planarDisable = false;
    if (cu.slice->getPnnMode() && IntraPredictionNN::hasPnnPrediction(cu))
    {
      planarDisable = true;
    }
    if (CU::isDirectionalPlanarAvailable(cu) && !(enablePlanarSort || planarDisable) && pu->mpmFlag && pu->intraPredIdx == 0)
#else
    if (CU::isDirectionalPlanarAvailable(cu) && !enablePlanarSort && pu->mpmFlag && pu->intraPredIdx == 0)
#endif
#else
    if (CU::isDirectionalPlanarAvailable(cu) && pu->mpmFlag && pu->intraPredIdx == 0)
#endif
#else
    if (CU::isDirectionalPlanarAvailable(cu) && mpmIdx == 0)
#endif
    {
      m_binEncoder.encodeBin(cu.plIdx > PlanarMode::PLANAR, Ctx::IntraLumaPlanarFlag(2));
      if (cu.plIdx > PlanarMode::PLANAR)
      {
        m_binEncoder.encodeBin(cu.plIdx > PlanarMode::PLANAR_HOR, Ctx::IntraLumaPlanarFlag(3));
      }
      DTRACE(g_trace_ctx, D_SYNTAX, "intra_luma_pred_modes() idx=%d pos=(%d,%d) pl_idx=%d\n", k, pu->lumaPos().x, pu->lumaPos().y, cu.plIdx);
    }
#endif

    DTRACE(g_trace_ctx, D_SYNTAX, "intra_luma_pred_modes() idx=%d pos=(%d,%d) intraPredIdx=%d\n", k, pu->lumaPos().x, pu->lumaPos().y, pu->intraPredIdx );
    pu = pu->next;
  }
}
#if JVET_AJ0249_NEURAL_NETWORK_BASED
void CABACWriter::cu_pnn_flag(const CodingUnit& cu)
{
  if (!cu.Y().valid())
  {
    return;
  }
  if (cu.slice->getPnnMode() && IntraPredictionNN::hasPnnPrediction(cu))
  {
    const uint16_t ctxId = DeriveCtx::CtxPnnLuminanceFlag(cu);
    if ((cu.firstPU)->intraDir[ChannelType::LUMA] == PNN_IDX)
    {
      m_binEncoder.encodeBin(1, Ctx::PnnLuminanceFlag(ctxId));
    }
    else
    {
      m_binEncoder.encodeBin(0, Ctx::PnnLuminanceFlag(ctxId));
    }
    DTRACE(g_trace_ctx, D_SYNTAX, "cu_pnn_flag() ctx=%d pos=(%d,%d) pnn=%d\n", ctxId, cu.lumaPos().x, cu.lumaPos().y, (cu.firstPU)->intraDir[ChannelType::LUMA] == PNN_IDX ? 1: 0);
  }
}
#endif

void CABACWriter::intra_luma_pred_mode( const PredictionUnit& pu )
{
  if (pu.cu->bdpcmMode != BdpcmMode::NONE)
  {
    return;
  }
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  cu_pnn_flag(*pu.cu);
  if (pu.intraDir[ChannelType::LUMA] == PNN_IDX)
  {
    return;
  }
#if ENABLE_DIMD
  if ((pu.cu)->slice->getPnnMode())
  {
    cu_dimd_flag(*pu.cu);
  }
  if ((pu.cu)->dimd)
  {
    return;
  }
#endif
#endif
#if DIMD
  dimd_flag(*pu.cu);
  if (pu.cu->dimdFlag)
  {
    return;
  }
#endif
#if INTRA_TMP
  // check if sufficient search range is available
  //bool bCheck = pu.cu->
  int tmpMaxSize = pu.cu->cs->sps->getIntraTMPMaxSize();
  if( pu.cu->lwidth() <= tmpMaxSize && pu.cu->lheight() <= tmpMaxSize )
  {
    tmp_flag(*pu.cu);
    if( pu.cu->tmpFlag )
    {
      return;
    }
  }
#endif
  mip_flag(*pu.cu);
  if (pu.cu->mipFlag)
  {
    mip_pred_mode(pu);
    return;
  }
#if TIMD
  cu_timd_flag(*pu.cu);
  if (pu.cu->timdFlag)
  {
    return;
  }
#endif
#if EIP
  cu_eip_flag(*pu.cu);
  if (pu.cu->eipFlag)
  {
    return;
  }
#endif
#if JVET_AK0059_MDIP
  mdip_flag(*pu.cu);
  if (pu.cu->mdipFlag)
  {
    return;
  }
#endif
#if SGPM
  sgpm_flag(*pu.cu);
  if (pu.cu->sgpmFlag)
  {
    return;
  }
#endif

#if TMRL
  if (CU::allowTmrl(*pu.cu))
  {
    cuTmrlFlag(*pu.cu);
    if (pu.cu->tmrlFlag)
    {
      return;
    }
  }
  else
  {
    extend_ref_line(pu);
  }
#else
  extend_ref_line( pu );
#endif
  // prev_intra_luma_pred_flag
#if !SECONDARY_MPM
  const int numMPMs  = NUM_MOST_PROBABLE_MODES;
  unsigned  mpmPred[numMPMs];

  PU::getIntraMPMs( pu, mpmPred );

  unsigned ipred_mode = pu.intraDir[ChannelType::LUMA];
  unsigned mpmIdx = numMPMs;

  for( int idx = 0; idx < numMPMs; idx++ )
  {
    if( ipred_mode == mpmPred[idx] )
    {
      mpmIdx = idx;
      break;
    }
  }
#endif

  if ( pu.multiRefIdx )
  {
#if SECONDARY_MPM
    CHECK(!pu.mpmFlag, "use of non-MPM");
#else
    CHECK(mpmIdx >= numMPMs, "use of non-MPM");
#endif
  }
  else
  {
#if SECONDARY_MPM
    m_binEncoder.encodeBin(pu.mpmFlag, Ctx::IntraLumaMpmFlag());
#else
    m_binEncoder.encodeBin(mpmIdx < numMPMs, Ctx::IntraLumaMpmFlag());
#endif
  }

  // mpm_idx / rem_intra_luma_pred_mode
#if SECONDARY_MPM
  if( pu.mpmFlag )
#else
  if( mpmIdx < numMPMs )
#endif
  {
    unsigned ctx = 1;
#if SECONDARY_MPM
    unsigned ctx2 = (ctx ? (pu.multiRefIdx == 0 ? 2 : 1) : 0);
#if JVET_AL0125_IMPROVEMENT_ON_MPM
    bool plannar = false;
    if (pu.cu->slice->getPnnMode() && IntraPredictionNN::hasPnnPrediction(*pu.cu))
    {
      plannar = true;
    }
#endif
    const unsigned mpmIdx = pu.intraPredIdx;
#endif

    if (pu.multiRefIdx == 0)
    {
#if JVET_AL0125_IMPROVEMENT_ON_MPM
      if (plannar)
      {
        m_binEncoder.encodeBin(mpmIdx > 0, Ctx::IntraLumaMPMfistIdxFlag());
      }
      else
      {
        m_binEncoder.encodeBin(mpmIdx > 0, Ctx::IntraLumaPlanarFlag(ctx));
      }
#else
      m_binEncoder.encodeBin(mpmIdx > 0, Ctx::IntraLumaPlanarFlag(ctx));
#endif
    }
    if (mpmIdx)
    {
#if SECONDARY_MPM
        m_binEncoder.encodeBin(mpmIdx > 1, Ctx::IntraLumaMPMIdx(0 + ctx2));
#else
      m_binEncoder.encodeBinEP(mpmIdx > 1);
#endif
    }
    if (mpmIdx > 1)
    {
      m_binEncoder.encodeBinEP(mpmIdx > 2);
    }
    if (mpmIdx > 2)
    {
      m_binEncoder.encodeBinEP(mpmIdx > 3);
    }
    if (mpmIdx > 3)
    {
      m_binEncoder.encodeBinEP(mpmIdx > 4);
    }
  }
  else
  {
#if !SECONDARY_MPM
    std::sort( mpmPred, mpmPred + numMPMs );
#endif
    { 
#if SECONDARY_MPM
      if ( pu.secondMpmFlag)
      {
        uint8_t secondMpmIdx = pu.intraPredIdx;
        m_binEncoder.encodeBin(1, Ctx::IntraLumaSecondMpmFlag());
#if JVET_AD0085_MPM_SORTING
        if (pu.cs->sps->getUseMpmSorting())
        {
          int       ctxId         = 0;
          const int maxNumCtxBins = (NUM_SECONDARY_MOST_PROBABLE_MODES / 4) - 1;
          int       prefixIdx     = secondMpmIdx / 4;
          for (int val = 0; val < maxNumCtxBins; val++)
          {
            unsigned int bin = (val == prefixIdx ? 0 : 1);
            m_binEncoder.encodeBin(bin, Ctx::IntraLumaSecondMpmIdx(ctxId++));
            if (!bin)
            {
              break;
            }
          }

          m_binEncoder.encodeBinsEP(secondMpmIdx - prefixIdx * 4, 2);
        }
        else
        {
#endif
          m_binEncoder.encodeBinsEP(secondMpmIdx, 4);
#if JVET_AD0085_MPM_SORTING
        }
#endif
      }
      else
      {
        m_binEncoder.encodeBin(0, Ctx::IntraLumaSecondMpmFlag());

        unsigned   non_mpmIdx = pu.intraPredIdx;
        xWriteTruncBinCode(non_mpmIdx, CU::getNumNonMPMs(*pu.cu));  // Remaining mode is truncated binary coded
      }
#else
      std::sort(mpmPred, mpmPred + numMPMs);

      for (int idx = numMPMs - 1; idx >= 0; idx--)
      {
        if (ipred_mode > mpmPred[idx])
        {
          ipred_mode--;
        }
      }

      xWriteTruncBinCode(ipred_mode, NUM_LUMA_MODE - NUM_MOST_PROBABLE_MODES);  // Remaining mode is truncated binary coded
#endif
    }
  }

#if JVET_AC0105_DIRECTIONAL_PLANAR
#if SECONDARY_MPM
#if PDP
  const bool& enablePlanarSort = PU::determinePDPTemp(pu);
#if JVET_AL0125_IMPROVEMENT_ON_MPM
  bool planarDisable = false;
  if (pu.cu->slice->getPnnMode() && IntraPredictionNN::hasPnnPrediction(*pu.cu))
  {
    planarDisable = true;
  }
  if (CU::isDirectionalPlanarAvailable(*pu.cu) && !(enablePlanarSort || planarDisable) && pu.mpmFlag
      && pu.intraPredIdx == 0)
#else
  if (CU::isDirectionalPlanarAvailable(*pu.cu) && !enablePlanarSort && pu.mpmFlag && pu.intraPredIdx == 0)
#endif
#else
  if (CU::isDirectionalPlanarAvailable(*pu.cu) && pu.mpmFlag && pu.intraPredIdx == 0)
#endif
#else
  if (CU::isDirectionalPlanarAvailable(*pu.cu) && mpmIdx == 0)
#endif
  {
    m_binEncoder.encodeBin(pu.cu->plIdx > PlanarMode::PLANAR, Ctx::IntraLumaPlanarFlag(2));
    if (pu.cu->plIdx > PlanarMode::PLANAR)
    {
      m_binEncoder.encodeBin(pu.cu->plIdx > PlanarMode::PLANAR_HOR, Ctx::IntraLumaPlanarFlag(3));
    }
  }
#endif
}


#if JVET_AK0059_MDIP
void CABACWriter::mdip_flag(const CodingUnit& cu)
{
#if DIMD && !JVET_AJ0249_NEURAL_NETWORK_BASED
  if (cu.dimdFlag)
  {
    return;
  }
#endif
  if (!cu.Y().valid() || cu.predMode != MODE_INTRA || !isLuma(cu.chType)
#if TIMD
      || cu.timdFlag
#endif
   )
  {
    return;
  }
  if (CU::allowMdip(cu))
  {
    m_binEncoder.encodeBin(cu.mdipFlag, Ctx::MdipFlag());
  }
}
#endif

void CABACWriter::intra_chroma_pred_modes( const CodingUnit& cu )
{
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if (!isChromaEnabled(cu.chromaFormat) || (CS::isDualITree(*cu.cs) && isLuma(cu.chType)))
#else
  if (!isChromaEnabled(cu.chromaFormat) || (cu.isSepTree() && isLuma(cu.chType)))
#endif
  {
    return;
  }

  if (cu.bdpcmModeChroma != BdpcmMode::NONE)
  {
    cu.firstPU->intraDir[ChannelType::CHROMA] = cu.bdpcmModeChroma == BdpcmMode::VER ? VER_IDX : HOR_IDX;
    return;
  }
  const PredictionUnit* pu = cu.firstPU;

  intra_chroma_pred_mode( *pu );
}

#if JVET_AD0188_CCP_MERGE || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
void CABACWriter::intraCcpMergeIndex(const PredictionUnit &pu)
{
  if (PU::hasIntraCcpMerge(pu))
  {
    CHECK(pu.idxIntraCcpMerge < 0 || pu.idxIntraCcpMerge > MAX_CCP_CAND_LIST_SIZE, "Invalid idxIntraCcpMerge");
    {
      m_binEncoder.encodeBin(pu.idxIntraCcpMerge ? 1 : 0, Ctx::IntraCcpMerge(0));
      if (pu.idxIntraCcpMerge)
      {
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        //if (pu.cu->slice->getSPS()->getUseDdCcpFusion())
        {
          m_binEncoder.encodeBin(pu.decoderDerivedNonLocalCCPFusion > 0 ? 1 : 0, Ctx::decoderDerivedNonLocalCCP(0));
        }
        if (pu.decoderDerivedNonLocalCCPFusion > 0)
        {
          unary_max_eqprob(pu.decoderDerivedNonLocalCCPFusion - 1, MAX_DDCCP_FUSION_NUM - 1);
        }
        else
        {
#endif
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
          if( PU::hasCcpMergeAdjustFlag( pu ) )
          {
            m_binEncoder.encodeBin( pu.ccpMergeAdjustFlag ? 1 : 0, Ctx::ccpMergeAdjust( 0 ) );
            if( pu.ccpMergeAdjustFlag )
            {
              m_binEncoder.encodeBin( pu.ccpMergeAdjustFlag > 1 ? 1 : 0, Ctx::ccpMergeAdjust( 1 ) );
            }
          }
          if( pu.ccpMergeAdjustFlag )
          {
            unary_max_eqprob( pu.idxIntraCcpMerge - 1, pu.cs->sps->getMaxNumCcpMergeAdjustCand() - 1 );
          }
          else
#endif
        unary_max_eqprob(pu.idxIntraCcpMerge - 1, MAX_CCP_CAND_LIST_SIZE - 1);
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
        }
#endif
      }
#if JVET_AI0136_ADAPTIVE_DUAL_TREE
      DTRACE(g_trace_ctx, D_SYNTAX, "intraCcpMergeIndex() pos=(%d, %d) idxIntraCcpMerge=%d\n", pu.blocks[pu.chType].pos().x, pu.blocks[pu.chType].pos().y, pu.idxIntraCcpMerge);
#endif
    }
  }
}
#endif

void CABACWriter::intra_chroma_lmc_mode(const PredictionUnit& pu)
{
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  decoderDerivedCcpModes(pu);
  if (pu.decoderDerivedCcpMode)
  {
    return;
  }
#endif

#if JVET_AD0188_CCP_MERGE || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  intraCcpMergeIndex(pu);
  if (pu.idxIntraCcpMerge)
  {
    return;
  }
#endif
  const unsigned intraDir = pu.intraDir[ChannelType::CHROMA];
#if MMLM
  int lmModeList[NUM_CHROMA_MODE];
#else 
  int lmModeList[10];
#endif
  PU::getLMSymbolList(pu, lmModeList);
  int symbol = -1;
  for (int k = 0; k < LM_SYMBOL_NUM; k++)
  {
    if (lmModeList[k] == intraDir)
    {
      symbol = k;
      break;
    }
  }
  CHECK(symbol < 0, "invalid symbol found");

  m_binEncoder.encodeBin(symbol == 0 ? 0 : 1, Ctx::CclmModeIdx(0));

  if (symbol > 0)
  {
#if MMLM
    CHECK(symbol > 5, "invalid symbol for MMLM");
    m_binEncoder.encodeBin(symbol == 1 ? 0 : 1, Ctx::MMLMFlag(0));

    if (symbol > 1)
    {
      m_binEncoder.encodeBinEP(symbol > 2);
    }

    if (symbol > 2)
    {
      m_binEncoder.encodeBinEP(symbol > 3);
    }
    if (symbol > 3)
    {
      m_binEncoder.encodeBinEP(symbol > 4);
    }
#else
    CHECK(symbol > 2, "invalid symbol for MMLM");
    unsigned int symbol_minus_1 = symbol - 1;
    m_binEncoder.encodeBinEP(symbol_minus_1);
#endif
  }

#if INTRA_CHROMA_CCCM
  cccmFlag( pu );
#endif
#if JVET_AA0126_GLM
  glmIdc(pu);
#endif
#if JVET_Z0050_CCLM_SLOPE
  cclmDeltaSlope(pu);
#endif
#if JVET_AD0120_LBCCP
  lbccpFlag(pu);
#endif
}

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
void CABACWriter::decoderDerivedCcpModes(const PredictionUnit &pu)
{
  if (PU::hasDecoderDerivedCCP(pu))
  {
    m_binEncoder.encodeBin(pu.decoderDerivedCcpMode > 0 ? 1 : 0, Ctx::decoderDerivedCCP(0));
  }
}
#endif

#if INTRA_CHROMA_CCCM
void CABACWriter::cccmFlag(const PredictionUnit& pu)
{
  if ( pu.cs->sps->getUseCccm() == 0 )
  {    
    return;
  }

  const unsigned intraDir = pu.intraDir[ChannelType::CHROMA];

  if ( PU::cccmSingleModeAvail(pu, intraDir) || PU::cccmMultiModeAvail(pu, intraDir) )
  {
    m_binEncoder.encodeBin( pu.cccmFlag ? 1 : 0, Ctx::CccmFlag( 0 ) );
    if (pu.cccmFlag)
    {
      if (intraDir != MMLM_T_IDX && intraDir != MMLM_L_IDX)
      {
        m_binEncoder.encodeBin(pu.cccmMultiFilterIdx > 0 ? 1 : 0, Ctx::CccmMdfFlag(0));
      }
      if (pu.cccmMultiFilterIdx > 0)
      {
        if (intraDir == LM_CHROMA_IDX || intraDir == MMLM_CHROMA_IDX)
        {
          m_binEncoder.encodeBin(pu.cccmMultiFilterIdx > 1 ? 1 : 0, Ctx::CccmMdfFlag(1));
          if (pu.cccmMultiFilterIdx > 1)
          {
            m_binEncoder.encodeBin(pu.cccmMultiFilterIdx > 2 ? 1 : 0, Ctx::CccmMdfFlag(2));
          }
        }
      }
      if ( pu.cs->sps->getUseCccm() == 2 )
      {
        if (pu.cccmMultiFilterIdx == 0 && !(intraDir == MMLM_T_IDX || intraDir == MDLM_T_IDX))
        {
          m_binEncoder.encodeBin( pu.cccmNoSubFlag ? 1 : 0, Ctx::CccmFlag( 1 ) );
        }
      }
    }
  }
}
#endif
#if JVET_Z0050_CCLM_SLOPE
void CABACWriter::cclmDelta(const PredictionUnit& pu, int8_t delta)
{
  if (delta)
  {
    int deltaAbs = abs(delta);

    if (deltaAbs == 1)
    {
      m_binEncoder.encodeBinsEP(0, 1);
    }
    else if (deltaAbs == 2)
    {
      m_binEncoder.encodeBinsEP(2, 2);
    }
    else if (deltaAbs == 3)
    {
      m_binEncoder.encodeBinsEP(6, 3);
    }
    else
    {
      m_binEncoder.encodeBinsEP(7, 3);
    }

    m_binEncoder.encodeBin(delta < 0 ? 1 : 0, Ctx::CclmDeltaFlags(4));
  }
}

void CABACWriter::cclmDeltaSlope(const PredictionUnit& pu)
{
#if INTRA_CHROMA_CCCM
  if (pu.cccmFlag)
  {
    return;
  }
#endif

  if (PU::hasCclmDeltaFlag(pu))
  {
    bool deltaActive = pu.cclmOffsets.isActive();

    m_binEncoder.encodeBin(deltaActive ? 1 : 0, Ctx::CclmDeltaFlags(0));

    if (deltaActive)
    {
      bool bothActive = pu.cclmOffsets.cb0 && pu.cclmOffsets.cr0;

      m_binEncoder.encodeBin(bothActive ? 1 : 0, Ctx::CclmDeltaFlags(3));

      if (!bothActive)
      {
        m_binEncoder.encodeBin(pu.cclmOffsets.cb0 ? 1 : 0, Ctx::CclmDeltaFlags(1));

#if MMLM
        if (PU::isMultiModeLM(pu.intraDir[ChannelType::CHROMA]) && !pu.cclmOffsets.cb0)
        {
          m_binEncoder.encodeBin(pu.cclmOffsets.cr0 ? 1 : 0, Ctx::CclmDeltaFlags(2));
        }
#endif
      }

      cclmDelta(pu, pu.cclmOffsets.cb0);
      cclmDelta(pu, pu.cclmOffsets.cr0);

#if MMLM
      // Now the same for the second model (if applicable)
      if (PU::isMultiModeLM(pu.intraDir[ChannelType::CHROMA]))
      {
        bool bothActive = pu.cclmOffsets.cb1 && pu.cclmOffsets.cr1;

        m_binEncoder.encodeBin(bothActive ? 1 : 0, Ctx::CclmDeltaFlags(3));

        if (!bothActive)
        {
          m_binEncoder.encodeBin(pu.cclmOffsets.cb1 ? 1 : 0, Ctx::CclmDeltaFlags(1));

          if (!pu.cclmOffsets.cb1)
          {
            if (pu.cclmOffsets.cb0 || pu.cclmOffsets.cr0 || pu.cclmOffsets.cb1)
            {
              m_binEncoder.encodeBin(pu.cclmOffsets.cr1 ? 1 : 0, Ctx::CclmDeltaFlags(2));
            }
          }
        }

        cclmDelta(pu, pu.cclmOffsets.cb1);
        cclmDelta(pu, pu.cclmOffsets.cr1);
      }
#endif
    }
  }
}
#endif
#if JVET_AA0126_GLM
void CABACWriter::glmIdc(const PredictionUnit& pu)
{
  if (PU::hasGlmFlag(pu))
  {
    bool glmActive = pu.glmIdc;

    m_binEncoder.encodeBin(glmActive ? 1 : 0, Ctx::GlmFlags(0));

    if (glmActive)
    {
      int glmIdx = pu.glmIdc - 1;
      m_binEncoder.encodeBin(glmIdx >= NUM_GLM_PATTERN ? 1 : 0, Ctx::GlmFlags(1));
      glmIdx -= glmIdx >= NUM_GLM_PATTERN ? NUM_GLM_PATTERN : 0;
      m_binEncoder.encodeBin(glmIdx > 0, Ctx::GlmFlags(2));
      if (glmIdx > 0)
      {
        m_binEncoder.encodeBin(glmIdx > 1, Ctx::GlmFlags(3));
        if (glmIdx > 1)
        {
          m_binEncoder.encodeBin(glmIdx > 2, Ctx::GlmFlags(4));
        }
      }
    }
  }
}
#endif

#if JVET_AD0120_LBCCP
void CABACWriter::lbccpFlag(const PredictionUnit &pu)
{
#if JVET_AE0100_BVGCCCM
  if (pu.bvgCccmFlag)
  {
    return;
  }
#endif
  const unsigned intraDir = pu.intraDir[ChannelType::CHROMA];

  if (PU::hasLbccpFlag(pu, intraDir))
  {
    m_binEncoder.encodeBin(pu.lbccpFlag, Ctx::LbccpFlag(0));
  }
}
#endif

void CABACWriter::intra_chroma_pred_mode(const PredictionUnit& pu)
{
  const unsigned intraDir = pu.intraDir[ChannelType::CHROMA];
  if (pu.cu->colorTransform)
  {
    CHECK(pu.intraDir[ChannelType::CHROMA] != DM_CHROMA_IDX, "chroma should use DM for adaptive color transform");
    return;
  }
#if CCLM_LATENCY_RESTRICTION_RMV
  if (pu.cs->sps->getUseLMChroma())
#else
  if (pu.cs->sps->getUseLMChroma() && pu.cu->checkCCLMAllowed())
#endif
  {
    m_binEncoder.encodeBin(PU::isLMCMode(intraDir) ? 1 : 0, Ctx::CclmModeFlag(0));
    if (PU::isLMCMode(intraDir))
    {
      intra_chroma_lmc_mode(pu);
      return;
    }
  }

#if TMRL_CHROMA
  if (PU::hasChromaTmrl(pu) && pu.cs->sps->getUseTmrl())
  {
    intraChromaTmrl(pu);
    if (pu.chromaTmrlFlag)
    {
      return;
    }
  }
#endif


#if JVET_AH0136_CHROMA_REORDERING
  if (pu.cs->sps->getUseChromaReordering() && CS::isDualITree(*pu.cs))
  {
    int chromaIdx = 0;
    bool hasMode = false;
    int mode = 
    PU::getFinalIntraMode(pu, ChannelType::CHROMA);

    int start = 0;
    int end = 6;
    int preModeNum = 2;
#if ENABLE_DIMD && JVET_Z0050_DIMD_CHROMA_FUSION
    if (!pu.cu->slice->getSPS()->getUseDimd())
    {
      end--;
    }
#endif

    for (int i = start; i < end; i++)
    {
      if (mode == pu.cu->chromaList[i])
      {
        chromaIdx = i;
        hasMode = true;
        break;
      }
    }


    CHECK(!hasMode, "wrong mode");
    const bool     isDerivedMode = chromaIdx == 0;
    m_binEncoder.encodeBin(isDerivedMode ? 0 : 1, Ctx::IntraChromaPredMode(0));
    if (isDerivedMode)
    {
      return;
    }

#if DIMD
    if (pu.cu->slice->getSPS()->getUseDimd())
    {
      const bool     isDimdChromaMode = chromaIdx == 1;
      m_binEncoder.encodeBin(isDimdChromaMode ? 0 : 1, Ctx::DimdChromaFlag());
      if (isDimdChromaMode)
      {
#if CCCM_CHROMA_FUSION
        const int sumLength = pu.blocks[COMPONENT_Cb].width + pu.blocks[COMPONENT_Cb].height;
        if (PU::cccmMultiModeAvail(pu, MMLM_CHROMA_IDX) && sumLength > 8)
#endif
#if CCLM_LATENCY_RESTRICTION_RMV
        if (pu.cs->sps->getUseLMChroma())
#else
        if (pu.cs->sps->getUseLMChroma() && pu.cu->checkCCLMAllowed())
#endif
        {
          const bool isFusion = pu.isChromaFusion;
          m_binEncoder.encodeBin(isFusion ? 1 : 0, Ctx::ChromaFusionFlag());
        }
        return;
      }
    }
    else
    {
      chromaIdx++;
    }
#endif

    // chroma candidate index
    m_binEncoder.encodeBinsEP(chromaIdx - preModeNum, 2);
    return;
  }
#endif

  const bool     isDerivedMode = intraDir == DM_CHROMA_IDX;
  m_binEncoder.encodeBin(isDerivedMode ? 0 : 1, Ctx::IntraChromaPredMode(0));
  if (isDerivedMode)
  {
    return;
  }

#if DIMD
  if (pu.cu->slice->getSPS()->getUseDimd())
  {
    const bool     isDimdChromaMode = intraDir == DIMD_CHROMA_IDX;
    m_binEncoder.encodeBin(isDimdChromaMode ? 0 : 1, Ctx::DimdChromaFlag());
    if (isDimdChromaMode)
    {
#if CCCM_CHROMA_FUSION
      const int sumLength = pu.blocks[COMPONENT_Cb].width + pu.blocks[COMPONENT_Cb].height;
      if (PU::cccmMultiModeAvail(pu, MMLM_CHROMA_IDX) && sumLength > 8)
      {
#endif
      const bool     isFusion = pu.isChromaFusion;
      m_binEncoder.encodeBin(isFusion ? 1 : 0, Ctx::ChromaFusionFlag());
#if CCCM_CHROMA_FUSION
      }
#endif
      return;
    }
  }
#endif

  // chroma candidate index
  unsigned chromaCandModes[NUM_CHROMA_MODE];
  PU::getIntraChromaCandModes(pu, chromaCandModes);

  int candId = 0;
  for (; candId < NUM_CHROMA_MODE; candId++)
  {
    if (intraDir == chromaCandModes[candId])
    {
      break;
    }
  }

  CHECK(candId >= NUM_CHROMA_MODE, "Chroma prediction mode index out of bounds");
  CHECK(chromaCandModes[candId] == DM_CHROMA_IDX, "The intra dir cannot be DM_CHROMA for this path");
  
  m_binEncoder.encodeBinsEP(candId, 2);
}

void CABACWriter::cu_residual( const CodingUnit& cu, Partitioner& partitioner, CUCtx& cuCtx )
{
  if (!CU::isIntra(cu))
  {
    PredictionUnit& pu = *cu.firstPU;
#if MULTI_HYP_PRED
    if (!(pu.mergeFlag && pu.numSignalledHyps == 0))
#else
    if( !pu.mergeFlag )
#endif
    {
      rqt_root_cbf( cu );
    }
    else
    {
      CHECK(!cu.rootCbf, "error");
    }
    if( cu.rootCbf )
    {
      sbt_mode( cu );
    }

    if( !cu.rootCbf )

    {
      CHECK(cu.colorTransform, "ACT should not be enabled for root_cbf = 0");
      return;
    }
  }

  if (CU::isInter(cu) || CU::isIBC(cu))
  {
    adaptive_color_transform(cu);
  }

  cuCtx.violatesLfnstConstrained.fill(false);
  cuCtx.lfnstLastScanPos                              = false;
  cuCtx.violatesMtsCoeffConstraint                    = false;
  cuCtx.mtsLastScanPos                                = false;
#if JVET_Y0142_ADAPT_INTRA_MTS
  cuCtx.mtsCoeffAbsSum = 0;
#endif
  transform_tree( *cu.cs, partitioner, cuCtx );

  residual_lfnst_mode( cu, cuCtx );
#if JVET_AE0102_LFNST_CTX
  // call coeff coding, check the ordering of tus
  if (isEncoding())
  {
    for (auto& currTU : CU::traverseTUs(cu))
    {
      transform_unit(currTU, cuCtx, partitioner, -1, true);
    }
  }
#endif
  mts_idx            ( cu, &cuCtx );

#if SIGN_PREDICTION
  if(isEncoding())
  {
    // In the final coding stage, predicted signs are signaled here.
    for (auto& currTU: CU::traverseTUs(cu))
    {
      for (int compIdx = COMPONENT_Y; compIdx < MAX_NUM_COMPONENT; ++compIdx)
      {
        ComponentID compID = (ComponentID) compIdx;
        codePredictedSigns(currTU, compID);
      }
    }
  }
#endif
}

void CABACWriter::rqt_root_cbf( const CodingUnit& cu )
{
  m_binEncoder.encodeBin(cu.rootCbf, Ctx::QtRootCbf());

  DTRACE( g_trace_ctx, D_SYNTAX, "rqt_root_cbf() ctx=0 root_cbf=%d pos=(%d,%d)\n", cu.rootCbf ? 1 : 0, cu.lumaPos().x, cu.lumaPos().y );
}

void CABACWriter::adaptive_color_transform(const CodingUnit& cu)
{
  if (!cu.slice->getSPS()->getUseColorTrans())
  {
    return;
  }

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if (CS::isDualITree(*cu.cs))
#else
  if (cu.isSepTree())
#endif
  {
    CHECK(cu.colorTransform, "adaptive color transform should be disabled when dualtree and localtree are enabled");
    return;
  }

  if (CU::isInter(cu) || CU::isIBC(cu) || CU::isIntra(cu))
  {
    m_binEncoder.encodeBin(cu.colorTransform, Ctx::ACTFlag());
  }
}

void CABACWriter::sbt_mode( const CodingUnit& cu )
{
  uint8_t sbtAllowed = cu.checkAllowedSbt();
  if( !sbtAllowed )
  {
    return;
  }

  SizeType cuWidth = cu.lwidth();
  SizeType cuHeight = cu.lheight();
  uint8_t sbtIdx = cu.getSbtIdx();
  uint8_t sbtPos = cu.getSbtPos();

  //bin - flag
  bool sbtFlag = cu.sbtInfo != 0;
  uint8_t ctxIdx = ( cuWidth * cuHeight <= 256 ) ? 1 : 0;
  m_binEncoder.encodeBin(sbtFlag, Ctx::SbtFlag(ctxIdx));
  if( !sbtFlag )
  {
    return;
  }

  bool sbtQuadFlag = sbtIdx == SBT_HOR_QUAD || sbtIdx == SBT_VER_QUAD;
  bool sbtHorFlag = sbtIdx == SBT_HOR_HALF || sbtIdx == SBT_HOR_QUAD;
  bool sbtPosFlag = sbtPos == SBT_POS1;

  uint8_t sbtVerHalfAllow = CU::targetSbtAllowed( SBT_VER_HALF, sbtAllowed );
  uint8_t sbtHorHalfAllow = CU::targetSbtAllowed( SBT_HOR_HALF, sbtAllowed );
  uint8_t sbtVerQuadAllow = CU::targetSbtAllowed( SBT_VER_QUAD, sbtAllowed );
  uint8_t sbtHorQuadAllow = CU::targetSbtAllowed( SBT_HOR_QUAD, sbtAllowed );

#if JVET_AJ0260_SBT_CORNER_MODE
  const uint8_t sbtQuadModeAllowed = CU::targetSbtAllowed( SBT_QUAD, sbtAllowed );
  const uint8_t sbtQuarterModeAllowed = CU::targetSbtAllowed( SBT_QUARTER, sbtAllowed );

  auto sbtQuadMode = [&]( const bool isLast, int& modeIdx )
  {
    if( sbtQuadModeAllowed )
    {
      modeIdx++;

      const bool bSbtQuad = sbtIdx == SBT_QUAD;

      CHECK( !sbtVerHalfAllow && !sbtHorHalfAllow, "Wrong SBT QUAD setting" );

      // SBT QUAD restriction
      CHECK( cuWidth < SBT_QUAD_MIN_BLOCK_SIZE, "Width must be SBT_QUAD_MIN_BLOCK_SIZE or larger for SBT QUAD" );
      CHECK( cuHeight < SBT_QUAD_MIN_BLOCK_SIZE, "Height must be SBT_QUAD_MIN_BLOCK_SIZE or larger for SBT QUAD" );

      if( !isLast )
      {
        m_binEncoder.encodeBin( bSbtQuad, Ctx::SbtQuadFlag( 2 ) );
      }

      if( bSbtQuad )
      {
        //pos
        uint8_t horIdx = ( sbtPos >> 0 ) & 0x1;
        uint8_t verIdx = ( sbtPos >> 1 ) & 0x1;
        m_binEncoder.encodeBin( horIdx, Ctx::SbtPosFlag( 1 ) );
        m_binEncoder.encodeBin( verIdx, Ctx::SbtPosFlag( 2 ) );
        DTRACE( g_trace_ctx, D_SYNTAX, "sbt_mode() pos=(%d,%d) sbtInfo=%d\n", cu.lx(), cu.ly(), ( int ) cu.sbtInfo );
        return true;
      }
    }

    return false;
  };

  auto sbtQuarterMode = [&]( const bool isLast, int& modeIdx )
  {
    if( sbtQuarterModeAllowed )
    {
      modeIdx++;

      const bool bSbtQuarter = sbtIdx == SBT_QUARTER;

      // SBT QUARTER restriction
      CHECK( cuWidth < SBT_QUARTER_MIN_BLOCK_SIZE, "Width must be SBT_QUARTER_MIN_BLOCK_SIZE or larger for SBT QUARTER" );
      CHECK( cuHeight < SBT_QUARTER_MIN_BLOCK_SIZE, "Height must be SBT_QUARTER_MIN_BLOCK_SIZE or larger for SBT QUARTER" );

      if( !isLast )
      {
        m_binEncoder.encodeBin( bSbtQuarter, Ctx::SbtQuadFlag( 3 ) );
      }

      if( bSbtQuarter )
      {
        //pos
        uint8_t horIdx = ( sbtPos >> 0 ) & 0x1;
        uint8_t verIdx = ( sbtPos >> 1 ) & 0x1;
        m_binEncoder.encodeBin( horIdx, Ctx::SbtPosFlag( 3 ) );
        m_binEncoder.encodeBin( verIdx, Ctx::SbtPosFlag( 4 ) );
        DTRACE( g_trace_ctx, D_SYNTAX, "sbt_mode() pos=(%d,%d) sbtInfo=%d\n", cu.lx(), cu.ly(), ( int ) cu.sbtInfo );
        return true;
      }
    }

    return false;
  };

  auto sbtRectMode = [&]( const bool isLast, int& modeIdx )
  {
    modeIdx++;

    const bool sbtRect = sbtIdx <= SBT_HOR_QUAD;

    if( !isLast )
    {
      m_binEncoder.encodeBin( sbtRect, Ctx::SbtQuadFlag( 1 ) );
    }

    if( !sbtRect )
    {
      return false;
    }
#endif

  //bin - type
  if( ( sbtHorHalfAllow || sbtVerHalfAllow ) && ( sbtHorQuadAllow || sbtVerQuadAllow ) )
  {
    m_binEncoder.encodeBin(sbtQuadFlag, Ctx::SbtQuadFlag(0));
  }
  else
  {
    assert( sbtQuadFlag == 0 );
  }

  //bin - dir
  if( ( sbtQuadFlag && sbtVerQuadAllow && sbtHorQuadAllow ) || ( !sbtQuadFlag && sbtVerHalfAllow && sbtHorHalfAllow ) ) //both direction allowed
  {
    uint8_t ctxIdx = ( cuWidth == cuHeight ) ? 0 : ( cuWidth < cuHeight ? 1 : 2 );
    m_binEncoder.encodeBin(sbtHorFlag, Ctx::SbtHorFlag(ctxIdx));
  }
  else
  {
    assert( sbtHorFlag == ( ( sbtQuadFlag && sbtHorQuadAllow ) || ( !sbtQuadFlag && sbtHorHalfAllow ) ) );
  }

  //bin - pos
  m_binEncoder.encodeBin(sbtPosFlag, Ctx::SbtPosFlag(0));

  DTRACE( g_trace_ctx, D_SYNTAX, "sbt_mode() pos=(%d,%d) sbtInfo=%d\n", cu.lx(), cu.ly(), (int)cu.sbtInfo );

#if JVET_AJ0260_SBT_CORNER_MODE
  return true;

  };

  int numSbtModesM1 = 1 - ( ( sbtVerHalfAllow + sbtHorHalfAllow + sbtVerQuadAllow + sbtHorQuadAllow ) ? 1 : 0 ) + ( sbtQuadModeAllowed ? 1 : 0 ) + ( sbtQuarterModeAllowed ? 1 : 0 );

  int modeIdx = 0;

  if( sbtRectMode( modeIdx == numSbtModesM1, modeIdx ) )
  {
    return;
  }
  else if( sbtQuadMode( modeIdx == numSbtModesM1, modeIdx ) )
  {
    return;
  }
  else if( sbtQuarterMode( modeIdx == numSbtModesM1, modeIdx ) )
  {
    return;
  }
#endif
}

void CABACWriter::end_of_ctu( const CodingUnit& cu, CUCtx& cuCtx )
{
  const bool    isLastSubCUOfCtu  = CU::isLastSubCUOfCtu( cu );

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if (isLastSubCUOfCtu && (!CS::isDualITree(*cu.cs) || !isChromaEnabled(cu.chromaFormat) || isChroma(cu.chType)))
#else
  if (isLastSubCUOfCtu && (!cu.isSepTree() || !isChromaEnabled(cu.chromaFormat) || isChroma(cu.chType)))
#endif
  {
    cuCtx.isDQPCoded = ( cu.cs->pps->getUseDQP() && !cuCtx.isDQPCoded );
  }
}

void CABACWriter::cu_palette_info(const CodingUnit& cu, ComponentID compBegin, uint32_t numComp, CUCtx& cuCtx)
{
  const SPS&       sps = *(cu.cs->sps);
  TransformUnit&   tu = *cu.firstTU;
  uint32_t indexMaxSize = cu.useEscape[compBegin] ? (cu.curPLTSize[compBegin] + 1) : cu.curPLTSize[compBegin];

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  int maxPltSize = CS::isDualITree(*cu.cs) ? MAXPLTSIZE_DUALTREE : MAXPLTSIZE;
#else
  int maxPltSize = cu.isSepTree() ? MAXPLTSIZE_DUALTREE : MAXPLTSIZE;
#endif

  if (cu.lastPLTSize[compBegin])
  {
    xEncodePLTPredIndicator(cu, maxPltSize, compBegin);
  }

  uint32_t reusedPLTnum = 0;
  for (int idx = 0; idx < cu.lastPLTSize[compBegin]; idx++)
  {
    if (cu.reuseflag[compBegin][idx])
    {
      reusedPLTnum++;
    }
  }
  if (reusedPLTnum < maxPltSize)
  {
    exp_golomb_eqprob(cu.curPLTSize[compBegin] - reusedPLTnum, 0);
  }

  for (int comp = compBegin; comp < (compBegin + numComp); comp++)
  {
    for (int idx = cu.reusePLTSize[compBegin]; idx < cu.curPLTSize[compBegin]; idx++)
    {
      ComponentID compID = (ComponentID)comp;
      const int  channelBitDepth = sps.getBitDepth(toChannelType(compID));
      m_binEncoder.encodeBinsEP(cu.curPLT[comp][idx], channelBitDepth);
    }
  }
  uint32_t signalEscape = (cu.useEscape[compBegin]) ? 1 : 0;
  if (cu.curPLTSize[compBegin] > 0)
  {
    m_binEncoder.encodeBinEP(signalEscape);
  }
  //encode index map
  uint32_t   height = cu.block(compBegin).height;
  uint32_t   width = cu.block(compBegin).width;

  m_scanOrder = g_scanOrder[SCAN_UNGROUPED][(cu.useRotation[compBegin]) ? CoeffScanType::TRAV_VER : CoeffScanType::TRAV_HOR][gp_sizeIdxInfo->idxFrom(width)][gp_sizeIdxInfo->idxFrom(height)];
  uint32_t total = height * width;
  if (indexMaxSize > 1)
  {
    codeScanRotationModeFlag(cu, compBegin);
  }
  else
  {
    assert(!cu.useRotation[compBegin]);
  }

  if (cu.useEscape[compBegin] && cu.cs->pps->getUseDQP() && !cuCtx.isDQPCoded)
  {
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if (!CS::isDualITree(*tu.cs) || isLuma(tu.chType))
#else
    if (!cu.isSepTree() || isLuma(tu.chType))
#endif
    {
      cu_qp_delta(cu, cuCtx.qp, cu.qp);
      cuCtx.qp = cu.qp;
      cuCtx.isDQPCoded = true;
    }
  }
  if (cu.useEscape[compBegin] && cu.cs->slice->getUseChromaQpAdj() && !cuCtx.isChromaQpAdjCoded)
  {
    if (!CS::isDualITree(*tu.cs) || isChroma(tu.chType))
    {
      cu_chroma_qp_offset(cu);
      cuCtx.isChromaQpAdjCoded = true;
    }
  }

  uint32_t prevRunPos = 0;
  auto     prevRunType = PLTRunMode::INDEX;
  for (int subSetId = 0; subSetId <= (total - 1) >> LOG2_PALETTE_CG_SIZE; subSetId++)
  {
    cuPaletteSubblockInfo(cu, compBegin, numComp, subSetId, prevRunPos, prevRunType);
  }
  CHECK(cu.curPLTSize[compBegin] > maxPltSize, " Current palette size is larger than maximum palette size");
}

void CABACWriter::cuPaletteSubblockInfo(const CodingUnit& cu, ComponentID compBegin, uint32_t numComp, int subSetId,
                                        uint32_t& prevRunPos, PLTRunMode& prevRunType)
{
  const SPS&      sps = *(cu.cs->sps);
  TransformUnit&  tu  = *cu.firstTU;
  PLTtypeBuf      runType      = tu.getrunType(toChannelType(compBegin));
  PelBuf          curPLTIdx = tu.getcurPLTIdx(compBegin);
  uint32_t        indexMaxSize = cu.useEscape[compBegin] ? (cu.curPLTSize[compBegin] + 1) : cu.curPLTSize[compBegin];
  uint32_t        totalPel = cu.block(compBegin).height*cu.block(compBegin).width;

  int minSubPos = subSetId << LOG2_PALETTE_CG_SIZE;
  int maxSubPos = minSubPos + (1 << LOG2_PALETTE_CG_SIZE);
  maxSubPos = (maxSubPos > totalPel) ? totalPel : maxSubPos; // if last position is out of the current CU size

  unsigned runCopyFlag[(1 << LOG2_PALETTE_CG_SIZE)];
  for (int i = 0; i < (1 << LOG2_PALETTE_CG_SIZE); i++)
  {
    runCopyFlag[i] = MAX_INT;
  }

  if (minSubPos == 0)
  {
    runCopyFlag[0] = 0;
  }

  // PLT runCopy flag and runType - context coded
  int curPos = minSubPos;
  for (; curPos < maxSubPos && indexMaxSize > 1; curPos++)
  {
    uint32_t posy = m_scanOrder[curPos].y;
    uint32_t posx = m_scanOrder[curPos].x;
    uint32_t posyprev = (curPos == 0) ? 0 : m_scanOrder[curPos - 1].y;
    uint32_t posxprev = (curPos == 0) ? 0 : m_scanOrder[curPos - 1].x;
    // encode runCopyFlag
    bool     identityFlag = !((runType.at(posx, posy) != runType.at(posxprev, posyprev))
                          || ((runType.at(posx, posy) == PLTRunMode::INDEX)
                              && (curPLTIdx.at(posx, posy) != curPLTIdx.at(posxprev, posyprev))));

    const CtxSet& ctxSet = (prevRunType == PLTRunMode::INDEX) ? Ctx::IdxRunModel : Ctx::CopyRunModel;
    if ( curPos > 0 )
    {
      int dist = curPos - prevRunPos - 1;
      const unsigned  ctxId = DeriveCtx::CtxPltCopyFlag(prevRunType, dist);
      runCopyFlag[curPos - minSubPos] = identityFlag;
      m_binEncoder.encodeBin(identityFlag, ctxSet(ctxId));
      DTRACE(g_trace_ctx, D_SYNTAX, "plt_copy_flag() bin=%d ctx=%d\n", identityFlag, ctxId);
    }
    // encode run_type
    if ( !identityFlag || curPos == 0 )
    {
      prevRunPos  = curPos;
      prevRunType = runType.at(posx, posy);
      if (((posy == 0) && !cu.useRotation[compBegin]) || ((posx == 0) && cu.useRotation[compBegin]))
      {
        assert(runType.at(posx, posy) == PLTRunMode::INDEX);
      }
      else if (curPos != 0 && runType.at(posxprev, posyprev) == PLTRunMode::COPY)
      {
        assert(runType.at(posx, posy) == PLTRunMode::INDEX);
      }
      else
      {
        m_binEncoder.encodeBin(runType.at(posx, posy) != PLTRunMode::INDEX ? 1 : 0, Ctx::RunTypeFlag());
      }
      DTRACE(g_trace_ctx, D_SYNTAX, "plt_type_flag() bin=%d sp=%d\n", runType.at(posx, posy), curPos);
    }
  }

  // PLT index values - bypass coded
  if (indexMaxSize > 1)
  {
    curPos = minSubPos;
    for (; curPos < maxSubPos; curPos++)
    {
      uint32_t posy = m_scanOrder[curPos].y;
      uint32_t posx = m_scanOrder[curPos].x;
      if (runCopyFlag[curPos - minSubPos] == 0 && runType.at(posx, posy) == PLTRunMode::INDEX)
      {
        writePLTIndex(cu, curPos, curPLTIdx, runType, indexMaxSize, compBegin);
        DTRACE(g_trace_ctx, D_SYNTAX, "plt_idx_idc() value=%d sp=%d\n", curPLTIdx.at(posx, posy), curPos);
      }
    }
  }

  // Quantized escape colors - bypass coded
  uint32_t scaleX = getComponentScaleX(COMPONENT_Cb, sps.getChromaFormatIdc());
  uint32_t scaleY = getComponentScaleY(COMPONENT_Cb, sps.getChromaFormatIdc());
  for (int comp = compBegin; comp < (compBegin + numComp); comp++)
  {
    ComponentID compID = (ComponentID)comp;
    for (curPos = minSubPos; curPos < maxSubPos; curPos++)
    {
      uint32_t posy = m_scanOrder[curPos].y;
      uint32_t posx = m_scanOrder[curPos].x;
      if (curPLTIdx.at(posx, posy) == cu.curPLTSize[compBegin])
      {
        PLTescapeBuf escapeValue = tu.getescapeValue((ComponentID) comp);
        if (compID == COMPONENT_Y || compBegin != COMPONENT_Y)
        {
          exp_golomb_eqprob((unsigned) escapeValue.at(posx, posy), 5);
          DTRACE(g_trace_ctx, D_SYNTAX, "plt_escape_val() value=%d etype=%d sp=%d\n", escapeValue.at(posx, posy), comp,
                 curPos);
        }
        if (compBegin == COMPONENT_Y && compID != COMPONENT_Y && posy % (1 << scaleY) == 0 && posx % (1 << scaleX) == 0)
        {
          uint32_t posxC = posx >> scaleX;
          uint32_t posyC = posy >> scaleY;
          exp_golomb_eqprob((unsigned) escapeValue.at(posxC, posyC), 5);
          DTRACE(g_trace_ctx, D_SYNTAX, "plt_escape_val() value=%d etype=%d sp=%d\n", escapeValue.at(posx, posy), comp,
                 curPos);
        }
      }
    }
  }
}

void CABACWriter::codeScanRotationModeFlag(const CodingUnit& cu, ComponentID compBegin)
{
  m_binEncoder.encodeBin((cu.useRotation[compBegin]), Ctx::RotationFlag());
}

void CABACWriter::xEncodePLTPredIndicator(const CodingUnit& cu, uint32_t maxPLTSize, ComponentID compBegin)
{
  int lastPredIdx = -1;
  uint32_t run = 0;
  uint32_t numPLTPredicted = 0;
  for (uint32_t idx = 0; idx < cu.lastPLTSize[compBegin]; idx++)
  {
    if (cu.reuseflag[compBegin][idx])
    {
      numPLTPredicted++;
      lastPredIdx = idx;
    }
  }

  int idx = 0;
  while (idx <= lastPredIdx)
  {
    if (cu.reuseflag[compBegin][idx])
    {
      exp_golomb_eqprob(run ? run + 1 : run, 0);
      run = 0;
    }
    else
    {
      run++;
    }
    idx++;
  }
  if ((numPLTPredicted < maxPLTSize && lastPredIdx + 1 < cu.lastPLTSize[compBegin]) || !numPLTPredicted)
  {
    exp_golomb_eqprob(1, 0);
  }
}

Pel CABACWriter::writePLTIndex(const CodingUnit& cu, uint32_t idx, PelBuf& paletteIdx, PLTtypeBuf& paletteRunType, int maxSymbol, ComponentID compBegin)
{
  uint32_t posy = m_scanOrder[idx].y;
  uint32_t posx = m_scanOrder[idx].x;
  Pel curLevel = (paletteIdx.at(posx, posy) == cu.curPLTSize[compBegin]) ? (maxSymbol - 1) : paletteIdx.at(posx, posy);
  if (idx) // R0348: remove index redundancy
  {
    uint32_t prevposy = m_scanOrder[idx - 1].y;
    uint32_t prevposx = m_scanOrder[idx - 1].x;
    if (paletteRunType.at(prevposx, prevposy) == PLTRunMode::INDEX)
    {
      Pel leftLevel = paletteIdx.at(prevposx, prevposy); // left index
      if (leftLevel == cu.curPLTSize[compBegin]) // escape mode
      {
        leftLevel = maxSymbol - 1;
      }
      assert(leftLevel != curLevel);
      if (curLevel > leftLevel)
      {
        curLevel--;
      }
    }
    else
    {
      Pel aboveLevel;
      if (cu.useRotation[compBegin])
      {
        assert(prevposx > 0);
        aboveLevel = paletteIdx.at(posx - 1, posy);
        if (paletteIdx.at(posx - 1, posy) == cu.curPLTSize[compBegin]) // escape mode
        {
          aboveLevel = maxSymbol - 1;
        }
      }
      else
      {
        assert(prevposy > 0);
        aboveLevel = paletteIdx.at(posx, posy - 1);
        if (paletteIdx.at(posx, posy - 1) == cu.curPLTSize[compBegin]) // escape mode
        {
          aboveLevel = maxSymbol - 1;
        }
      }
      assert(curLevel != aboveLevel);
      if (curLevel > aboveLevel)
      {
        curLevel--;
      }
    }
    maxSymbol--;
  }
  assert(maxSymbol > 0);
  assert(curLevel >= 0);
  assert(maxSymbol > curLevel);
  if (maxSymbol > 1)
  {
    xWriteTruncBinCode(curLevel, maxSymbol);
  }
  return curLevel;
}


//================================================================================
//  clause 7.3.8.6
//--------------------------------------------------------------------------------
//    void  prediction_unit ( pu );
//    void  merge_flag      ( pu );
//    void  merge_idx       ( pu );
//    void  inter_pred_idc  ( pu );
//    void  ref_idx         ( pu, refList );
//    void  mvp_flag        ( pu, refList );
//================================================================================

void CABACWriter::prediction_unit( const PredictionUnit& pu )
{
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  CHECK( pu.cu->treeType == TREE_C, "cannot be chroma CU" );
#endif

  if( pu.cu->skip )
  {
    CHECK( !pu.mergeFlag, "merge_flag must be true for skipped CUs" );
  }
  else
  {
    merge_flag( pu );
  }
#if JVET_AA0070_RRIBC
  rribc_data(*pu.cu);
#endif
#if JVET_AC0112_IBC_LIC
  ibcLicFlag(*pu.cu);
#endif

  if( pu.mergeFlag )
  {
    merge_data(pu);
#if MULTI_HYP_PRED
    if( !pu.cu->skip && !CU::isIBC( *pu.cu ) )
    {
      CHECK(pu.numAddHyps > pu.addHypData.size(), "wrong number of additional hypotheseis in mergemode");
      mh_pred_data(pu);
    }
    else
    {
      CHECK(pu.numSignalledHyps != 0, "wrong number");
      CHECK(pu.numAddHyps != pu.addHypData.size(), "wrong number of additional hypotheseis in mergemode");
    }
#endif
  }
  else if (CU::isIBC(*pu.cu))
  {
#if JVET_AE0169_BIPREDICTIVE_IBC
    ibcBiPredictionFlag(pu);
#endif
#if JVET_AC0112_IBC_CIIP
    ibcCiipFlag(pu);
    if (pu.ibcCiipFlag)
    {
      ibcCiipIntraIdx(pu);
    }
#endif
    ref_idx(pu, REF_PIC_LIST_0);
#if JVET_Z0131_IBC_BVD_BINARIZATION
    Mv mvd = pu.mvd[REF_PIC_LIST_0];
    bvdCoding(mvd, pu.cu->imv
#if JVET_AC0104_IBC_BVD_PREDICTION
            , pu.isBvdPredApplicable()
#endif
#if JVET_AA0070_RRIBC
            , pu.cu->rribcFlipType
#endif
            );  
#else
#if JVET_AC0104_IBC_BVD_PREDICTION
#error "Not implemented in ECM"
#endif
    mvd_coding(pu, pu.mvd[REF_PIC_LIST_0], pu.cu->imv
#if JVET_AA0070_RRIBC
             , pu.cu->rribcFlipType
#endif
             );
#endif
    if (pu.cs->sps->getMaxNumIBCMergeCand() == 1)
    {
      CHECK( pu.mvpIdx[REF_PIC_LIST_0], "mvpIdx for IBC mode should be 0" );
    }
    else
    {
      mvp_flag(pu, REF_PIC_LIST_0);
    }
#if JVET_AE0169_BIPREDICTIVE_IBC
    if (pu.amvpMergeModeFlag[REF_PIC_LIST_1])
    {
      merge_idx(pu);
    }
#endif
  }
  else
  {
#if AMVP_MERGE_MODE
    amvpMerge_mode(pu);
    if (!(pu.amvpMergeModeFlag[0] || pu.amvpMergeModeFlag[1]))
    {
#endif
    inter_pred_idc( pu );
    affine_flag   ( *pu.cu );
#if JVET_AG0098_AMVP_WITH_SBTMVP
    amvpSbTmvpFlag(pu);
#endif
    smvd_mode(pu);
#if AMVP_MERGE_MODE
    }
#endif
    if( pu.interDir != 2 /* PRED_L1 */ 
#if AMVP_MERGE_MODE
	&& !pu.amvpMergeModeFlag[REF_PIC_LIST_0]
#endif
    )
    {
      ref_idx     ( pu, REF_PIC_LIST_0 );
#if AMVP_MERGE_MODE
      mvp_flag    ( pu, REF_PIC_LIST_0 );
#endif
      if ( pu.cu->affine )
      {
        for (int i = 0; i < pu.cu->getNumAffineMvs(); i++)
        {
          mvd_coding(pu, pu.mvdAffi[REF_PIC_LIST_0][i], pu.cu->imv);
        }
      }
#if JVET_AG0098_AMVP_WITH_SBTMVP
      else if (pu.amvpSbTmvpFlag)
      {
        amvpSbTmvpMvdCoding(pu);
      }
#endif
#if AMVP_MERGE_MODE
      else if (pu.amvpMergeModeFlag[REF_PIC_LIST_1])
      {
        CHECK(pu.mvd[REF_PIC_LIST_0].hor != 0, "this is not possible");
        CHECK(pu.mvd[REF_PIC_LIST_0].ver != 0, "this is not possible");
      }
#endif
      else
      {
        mvd_coding(pu, pu.mvd[REF_PIC_LIST_0], pu.cu->imv);
      }
#if !AMVP_MERGE_MODE
      mvp_flag    ( pu, REF_PIC_LIST_0 );
#endif
    }
    if( pu.interDir != 1 /* PRED_L0 */ 
#if AMVP_MERGE_MODE
	&& !pu.amvpMergeModeFlag[REF_PIC_LIST_1]
    && pu.cu->smvdMode != 1
#endif
	  )
    {
#if !AMVP_MERGE_MODE
      if ( pu.cu->smvdMode != 1 )
#endif
      {
        ref_idx(pu, REF_PIC_LIST_1);
#if AMVP_MERGE_MODE
        mvp_flag( pu, REF_PIC_LIST_1 );
#endif
        if (!pu.cs->picHeader->getMvdL1ZeroFlag() || pu.interDir != 3 /* PRED_BI */)
        {
          if (pu.cu->affine)
          {
            for (int i = 0; i < pu.cu->getNumAffineMvs(); i++)
            {
              mvd_coding(pu, pu.mvdAffi[REF_PIC_LIST_1][i], pu.cu->imv);
            }
          }
#if JVET_AG0098_AMVP_WITH_SBTMVP
          else if (pu.amvpSbTmvpFlag)
          {
            amvpSbTmvpMvdCoding(pu);
          }
#endif
#if AMVP_MERGE_MODE
          else if (pu.amvpMergeModeFlag[REF_PIC_LIST_0])
          {
            CHECK(pu.mvd[REF_PIC_LIST_1].hor != 0, "this is not possible");
            CHECK(pu.mvd[REF_PIC_LIST_1].ver != 0, "this is not possible");
          }
#endif
          else
          {
            mvd_coding(pu, pu.mvd[REF_PIC_LIST_1], pu.cu->imv);
          }
        }
      }
#if !AMVP_MERGE_MODE
      mvp_flag    ( pu, REF_PIC_LIST_1 );
#endif
    }
#if AMVP_MERGE_MODE
    if (pu.cu->smvdMode == 1)
    {
      CHECK(pu.refIdx[REF_PIC_LIST_1] != pu.cs->slice->getSymRefIdx(REF_PIC_LIST_1), "Wrong L1 reference index");
      mvp_flag(pu, REF_PIC_LIST_1);
    }
#endif
  }
}

#if JVET_AC0104_IBC_BVD_PREDICTION
void CABACWriter::mvsd_data(const PredictionUnit&  pu)
{
#if JVET_AC0104_IBC_BVD_PREDICTION
  CHECK(pu.cu->slice->getSliceType() == I_SLICE && !CU::isIBC(*pu.cu), "cannot be I Slice");
#else
  CHECK(pu.cu->slice->getSliceType() == I_SLICE, "cannot be I Slice");
#endif

  if (pu.cu->skip || pu.mergeFlag
#if JVET_AG0098_AMVP_WITH_SBTMVP
    || pu.amvpSbTmvpFlag
#endif
#if JVET_AC0104_IBC_BVD_PREDICTION
    || (CU::isIBC(*pu.cu) && !pu.isBvdPredApplicable())
#else
    || CU::isIBC(*pu.cu)
#endif
    || CU::isInter(*pu.cu)
    || CU::isIntra(*pu.cu)
    || CU::isPLT(*pu.cu)
     )
  {
    return;
  }

  if (pu.interDir != 2 /* PRED_L1 */)
  {
    {
      mvsdIdxFunc(pu, REF_PIC_LIST_0);
    }
  }

#if JVET_AC0104_IBC_BVD_PREDICTION
  if (CU::isIBC(*pu.cu))
  {
    return;
  }
#endif


}
#endif

#if JVET_AE0169_BIPREDICTIVE_IBC
void CABACWriter::ibcBiPredictionFlag( const PredictionUnit& pu )
{
  if (!pu.cs->slice->getBiPredictionIBCFlag())
  {
    return;
  }
#if JVET_AC0112_IBC_LIC || JVET_AA0070_RRIBC
  if (!pu.mergeFlag)
  {
#if JVET_AC0112_IBC_LIC
    if (pu.cu->ibcLicFlag)
    {
      return;
    }
#endif
#if JVET_AA0070_RRIBC
    if (pu.cu->rribcFlipType)
    {
      return;
    }
#endif
  }
#endif
  m_binEncoder.encodeBin(pu.interDir == 3 ? 1 : 0, Ctx::BiPredIbcFlag(pu.mergeFlag ? 0 : 1));

  DTRACE( g_trace_ctx, D_SYNTAX, "ibc_bi_prediction_flag() inter_dir=%d\n", pu.interDir );
}

void CABACWriter::ibcMergeIdx1( const PredictionUnit& pu )
{
  if (pu.interDir != 3)
  {
    return;
  }

  int numCandminus2 = int(pu.cs->sps->getMaxNumIBCMergeCand()) - pu.mergeIdx - 2;
  if( numCandminus2 > 0 )
  {
    CHECK(pu.ibcMergeIdx1 <= pu.mergeIdx, "pu.ibcMergeIdx1 <= pu.mergeIdx");
    int idx1 = pu.ibcMergeIdx1 - pu.mergeIdx - 1;
    const CtxSet mrgIdxCtxSet = Ctx::MergeIdx;
    unsigned int uiUnaryIdx = 0;
    for (; uiUnaryIdx < numCandminus2; ++uiUnaryIdx)
    {
      unsigned int uiSymbol = idx1 == uiUnaryIdx ? 0 : 1;
      m_binEncoder.encodeBin(uiSymbol, mrgIdxCtxSet((uiUnaryIdx > LAST_MERGE_IDX_CABAC - 1 ? LAST_MERGE_IDX_CABAC - 1 : uiUnaryIdx)));
      if (uiSymbol == 0)
      {
        break;
      }
    }
  }

  DTRACE( g_trace_ctx, D_SYNTAX, "ibc_merge_idx1() ibc_merge_idx1=%d\n", pu.ibcMergeIdx1 );
}
#endif

#if JVET_AA0061_IBC_MBVD
void CABACWriter::ibcMbvdData(const PredictionUnit& pu)
{
  if (!pu.cs->sps->getUseIbcMbvd() || !pu.mergeFlag || !CU::isIBC(*pu.cu))
  {
    return;
  }
  m_binEncoder.encodeBin(pu.ibcMbvdMergeFlag, Ctx::IbcMbvdFlag());
  DTRACE(g_trace_ctx, D_SYNTAX, "ibc_mbvd_data() ibc_mbvd_flag=%d pos=(%d,%d) size=%dx%d\n", pu.ibcMbvdMergeFlag ? 1 : 0, pu.lumaPos().x, pu.lumaPos().y, pu.lumaSize().width, pu.lumaSize().height);

  if (!pu.ibcMbvdMergeFlag)
  {
    return;
  }

  const int mbvdsPerBase = IBC_MBVD_MAX_REFINE_NUM;

#if JVET_AE0169_BIPREDICTIVE_IBC
  if (pu.interDir == 3)
  {
    m_binEncoder.encodeBin(pu.ibcMergeIdx1 < IBC_MRG_MAX_NUM_CANDS ? 0 : 1, Ctx::IbcMbvdFlag(1));
    DTRACE(g_trace_ctx, D_SYNTAX, "ibc_mbvd_data() bi_mbvd_mode=%d\n", pu.ibcMergeIdx1 < IBC_MRG_MAX_NUM_CANDS ? 1 : 2);
  }
#endif
  int mvpIdx = pu.ibcMbvdMergeIdx;
  uint8_t var0;
  var0 = mvpIdx / mbvdsPerBase;
  mvpIdx -= var0 * mbvdsPerBase;

  // Base affine merge candidate idx

#if JVET_AE0169_BIPREDICTIVE_IBC
  int numBaseCandMinus1 = std::min(int(pu.cs->sps->getMaxNumIBCMergeCand()) - 1, IBC_MBVD_BASE_NUM - 1);
#else
  int numBaseCandMinus1 = IBC_MBVD_BASE_NUM - 1;
#endif
  if (numBaseCandMinus1 > 0)
  {
    // to support more base candidates
    m_binEncoder.encodeBin((var0 == 0 ? 0 : 1), Ctx::IbcMbvdMergeIdx());

    if (var0 > 0)
    {
      for (unsigned idx = 1; idx < numBaseCandMinus1; idx++)
      {
        m_binEncoder.encodeBinEP(var0 == idx ? 0 : 1);
        if (var0 == idx)
        {
          break;
        }
      }
    }
  }
  DTRACE(g_trace_ctx, D_SYNTAX, "ibc_mbvd_data() base_idx=%d\n", var0);

#if JVET_AE0169_BIPREDICTIVE_IBC
  int ibcMbvdSizeEnc = IBC_MBVD_SIZE_ENC;
  uint8_t var1 = 0;
  int mvpIdx1 = 0;
  if (pu.interDir == 3 && pu.ibcMergeIdx1 >= IBC_MRG_MAX_NUM_CANDS)
  {
    mvpIdx1 = pu.ibcMergeIdx1 - IBC_MRG_MAX_NUM_CANDS;
    var1 = mvpIdx1 / mbvdsPerBase;
    mvpIdx1 -= var1 * mbvdsPerBase;
    CHECK(var1 < var0, "var1 < var0");
    if (numBaseCandMinus1 > 0 && var0 < numBaseCandMinus1)
    {
      // to support more base candidates
      m_binEncoder.encodeBinEP(var0 == var1 ? 0 : 1);

      if (var1 > var0)
      {
        for (unsigned idx = var0 + 1; idx < numBaseCandMinus1; idx++)
        {
          if (idx == var0 + 1)
          {
            m_binEncoder.encodeBin(var1 == idx ? 0 : 1, Ctx::IbcMbvdMergeIdx());
          }
          else
          {
            m_binEncoder.encodeBinEP(var1 == idx ? 0 : 1);
          }
          if (var1 == idx)
          {
            break;
          }
        }
      }
    }
    if (var1 == var0)
    {
      ibcMbvdSizeEnc--;
    }
    DTRACE(g_trace_ctx, D_SYNTAX, "ibc_mbvd_data() base_idx1=%d\n", var1);
  }

  unsigned int ricePar = 1;
  unsigned int riceParVal = 1 << ricePar;
  int mvpIdxby2 = mvpIdx >> ricePar;
  int remain = ibcMbvdSizeEnc;
  for (unsigned int uiUnaryIdx = 0; remain > riceParVal; ++uiUnaryIdx, remain -= riceParVal)
  {
    unsigned int uiSymbol = mvpIdxby2 == uiUnaryIdx ? 0 : 1;
    m_binEncoder.encodeBin(uiSymbol, Ctx::IbcMbvdStepMvpIdx((uiUnaryIdx > LAST_MERGE_MMVD_IDX_CABAC - 1 ? LAST_MERGE_MMVD_IDX_CABAC - 1 : uiUnaryIdx)));
    if (uiSymbol == 0)
    {
      break;
    }
  }
  int length = remain >= riceParVal ? ricePar : ceilLog2(remain);
  if (length > 0)
  {
    m_binEncoder.encodeBinsEP(mvpIdx % riceParVal, length);
  }
  DTRACE(g_trace_ctx, D_SYNTAX, "ibc_mbvd_data() ibc_merge_idx=%d\n", pu.ibcMbvdMergeIdx);

  if (pu.interDir == 3 && pu.ibcMergeIdx1 >= IBC_MRG_MAX_NUM_CANDS)
  {
    if (var0 == var1)
    {
      CHECK(mvpIdx1 <= mvpIdx, "mvpIdx1 <= mvpIdx");
      ibcMbvdSizeEnc = IBC_MBVD_SIZE_ENC - (mvpIdx + 1);
      mvpIdx1 -= (mvpIdx + 1);
    }
    int mvpIdx1by2 = mvpIdx1 >> ricePar;
    int remain1 = ibcMbvdSizeEnc;
    for (unsigned int uiUnaryIdx = 0; remain1 > riceParVal; ++uiUnaryIdx, remain1 -= riceParVal)
    {
      unsigned int uiSymbol = mvpIdx1by2 == uiUnaryIdx ? 0 : 1;
      m_binEncoder.encodeBin(uiSymbol, Ctx::IbcMbvdStepMvpIdx((uiUnaryIdx > LAST_MERGE_MMVD_IDX_CABAC - 1 ? LAST_MERGE_MMVD_IDX_CABAC - 1 : uiUnaryIdx)));
      if (uiSymbol == 0)
      {
        break;
      }
    }
    int length1 = remain1 >= riceParVal ? ricePar : ceilLog2(remain1);
    if (length1 > 0)
    {
      m_binEncoder.encodeBinsEP(mvpIdx1 % riceParVal, length1);
    }
    DTRACE(g_trace_ctx, D_SYNTAX, "ibc_mbvd_data() ibc_merge_idx1=%d\n", pu.ibcMergeIdx1 - IBC_MRG_MAX_NUM_CANDS);
  }
#else
  unsigned int ricePar = 1;
  int numCandStepMinus1 = (IBC_MBVD_SIZE_ENC >> ricePar) - 1;
  if (ricePar > 0)
  {
    m_binEncoder.encodeBinsEP(mvpIdx % (1 << ricePar), ricePar);
  }
  mvpIdx >>= ricePar;
  for (unsigned int uiUnaryIdx = 0; uiUnaryIdx < numCandStepMinus1; ++uiUnaryIdx)
  {
    unsigned int uiSymbol = mvpIdx == uiUnaryIdx ? 0 : 1;
    m_binEncoder.encodeBin(uiSymbol, Ctx::IbcMbvdStepMvpIdx((uiUnaryIdx > LAST_MERGE_MMVD_IDX_CABAC - 1 ? LAST_MERGE_MMVD_IDX_CABAC - 1 : uiUnaryIdx)));
    if (uiSymbol == 0)
    {
      break;
    }
  }

  DTRACE(g_trace_ctx, D_SYNTAX, "ibc_mbvd_data() merge_idx=%d\n", pu.ibcMbvdMergeIdx);
#endif
}
#endif

#if JVET_AC0112_IBC_CIIP
void CABACWriter::ibcCiipFlag(const PredictionUnit& pu)
{
  if (!pu.cs->sps->getUseIbcCiip() || (pu.lx() == 0 && pu.ly() == 0))
  {
    return;
  }
  if (pu.lwidth() * pu.lheight() < 32 || pu.lwidth() > 32 || pu.lheight() > 32)
  {
    return;
  }
#if JVET_AE0169_BIPREDICTIVE_IBC
  if (pu.interDir == 3)
  {
    return;
  }
#endif
  if (pu.mergeFlag)
  {
    if (pu.cu->skip)
    {
      return;
    }
    m_binEncoder.encodeBin(pu.ibcCiipFlag, Ctx::IbcCiipFlag(0));
  }
  else
  {
#if JVET_AA0070_RRIBC
    if (pu.cu->rribcFlipType)
    {
      return;
    }
#endif
#if JVET_AC0112_IBC_LIC
    if (pu.cu->ibcLicFlag)
    {
      return;
    }
#endif
    if (pu.cs->slice->getSliceType() != I_SLICE)
    {
      return;
    }
    m_binEncoder.encodeBin(pu.ibcCiipFlag, Ctx::IbcCiipFlag(1));
  }
  DTRACE(g_trace_ctx, D_SYNTAX, "ibc_ciip_flag() ibc_ciip_flag=%d\n", pu.ibcCiipFlag);
}

void CABACWriter::ibcCiipIntraIdx(const PredictionUnit& pu)
{
  m_binEncoder.encodeBin( pu.ibcCiipIntraIdx > 0, Ctx::IbcCiipIntraIdx() );
  DTRACE(g_trace_ctx, D_SYNTAX, "ibc_ciip_intra_idx() ibc_ciip_intra_idx=%d\n", pu.ibcCiipIntraIdx);
}
#endif

#if JVET_AC0112_IBC_GPM
void CABACWriter::ibcGpmFlag(const PredictionUnit& pu)
{
  if (!pu.cs->sps->getUseIbcGpm() || (pu.lx() == 0 && pu.ly() == 0))
  {
    return;
  }
  if (pu.lwidth() < 8 || pu.lheight() < 8 || pu.lwidth() > 32 || pu.lheight() > 32)
  {
    return;
  }
  m_binEncoder.encodeBin(pu.ibcGpmFlag, Ctx::IbcGpmFlag());
  DTRACE(g_trace_ctx, D_SYNTAX, "ibc_gpm_flag() ibc_gpm_flag=%d\n", pu.ibcGpmFlag);
}

void CABACWriter::ibcGpmMergeIdx(const PredictionUnit& pu)
{
  uint8_t splitDir = pu.ibcGpmSplitDir;
  uint8_t candIdx0 = pu.ibcGpmMergeIdx0;
  uint8_t candIdx1 = pu.ibcGpmMergeIdx1;

  uint8_t splitDirIdx = 0;
#if JVET_AJ0107_GPM_SHAPE_ADAPT
  if (g_ibcGpmSplitDirFirstSetRank[splitDir] != 0)
#else
  if (g_geoParams[splitDir].angleIdx % 8 == 0)
#endif
  {
    m_binEncoder.encodeBin( 1, Ctx::IbcGpmSplitDirSetFlag() );
#if JVET_AJ0107_GPM_SHAPE_ADAPT
    m_binEncoder.encodeBinsEP(g_ibcGpmSplitDirFirstSetRank[splitDir] - 1, 3);
#else
    splitDirIdx = g_ibcGpmFirstSetSplitDirToIdx[splitDir];
    m_binEncoder.encodeBinsEP(splitDirIdx, 3);
#endif
  }
  else
  {
    m_binEncoder.encodeBin( 0, Ctx::IbcGpmSplitDirSetFlag() );
    uint8_t prefix = 0;
    for (uint8_t i = 0; i < splitDir; i++)
    {
#if JVET_AJ0107_GPM_SHAPE_ADAPT
      if (g_ibcGpmSplitDirFirstSetRank[i] != 0)
#else
      if (!g_ibcGpmSecondSetSplitDir[i])
#endif
      {
        prefix++;
      }
    }
    splitDirIdx = splitDir - prefix;
    xWriteTruncBinCode(splitDirIdx, IBC_GPM_MAX_SPLIT_DIR_SECOND_SET_NUM);
  }

  bool isIntra0 = (pu.ibcGpmMergeIdx0 >= IBC_GPM_MAX_NUM_UNI_CANDS);
  bool isIntra1 = (pu.ibcGpmMergeIdx1 >= IBC_GPM_MAX_NUM_UNI_CANDS);
  m_binEncoder.encodeBin( isIntra0 ? 1 : 0, Ctx::IbcGpmIntraFlag() );

  const int maxNumIbcGpmCand = pu.cs->sps->getMaxNumIBCMergeCand();
  int numCandminus2 = maxNumIbcGpmCand - 2;
  if (isIntra0)
  {
    unary_max_eqprob(candIdx0 - IBC_GPM_MAX_NUM_UNI_CANDS, IBC_GPM_MAX_NUM_INTRA_CANDS-1);
  }
  else if (numCandminus2 >= 0)
  {
    m_binEncoder.encodeBin(candIdx0 == 0 ? 0 : 1, Ctx::MergeIdx());
    if (candIdx0 > 0)
    {
      unary_max_eqprob(candIdx0 - 1, numCandminus2);
    }
  }
  if (isIntra1)
  {
    unary_max_eqprob(candIdx1 - IBC_GPM_MAX_NUM_UNI_CANDS, IBC_GPM_MAX_NUM_INTRA_CANDS-1);
  }
  else if (numCandminus2 >= 0)
  {
    m_binEncoder.encodeBin(candIdx1 == 0 ? 0 : 1, Ctx::MergeIdx());
    if (candIdx1 > 0)
    {
      unary_max_eqprob(candIdx1 - 1, numCandminus2);
    }
  }
  DTRACE(g_trace_ctx, D_SYNTAX, "ibc_gpm_merge_idx() ibc_gpm_splt_dir=%d merge_idx0=%d merge_idx1=%d\n", pu.ibcGpmSplitDir, pu.ibcGpmMergeIdx0, pu.ibcGpmMergeIdx1);
}

void CABACWriter::ibcGpmAdaptBlendIdx(const int idx)
{
  if (IBC_GPM_NUM_BLENDING == 1
  )
  {
    return;
  }
  if (idx == 0)
  {
    m_binEncoder.encodeBin(1, Ctx::IbcGpmBldIdx(0));
  }
  else
  {
    m_binEncoder.encodeBin(0, Ctx::IbcGpmBldIdx(0));
    if (idx == 2 || idx == 1)
    {
      m_binEncoder.encodeBin(1, Ctx::IbcGpmBldIdx(1));
      m_binEncoder.encodeBin(idx == 2, Ctx::IbcGpmBldIdx(2));
    }
    else
    {
      m_binEncoder.encodeBin(0, Ctx::IbcGpmBldIdx(1));
      m_binEncoder.encodeBin(idx == 3, Ctx::IbcGpmBldIdx(3));
    }
  }
  DTRACE(g_trace_ctx, D_SYNTAX, "ibc_gpm_adapt_blend_idx() ibc_gpm_bld_idx=%d\n", idx);
}
#endif

#if JVET_AC0112_IBC_LIC
void CABACWriter::ibcLicFlag(const CodingUnit& cu)
{
  if (!cu.cs->sps->getUseIbcLic()
    )
  {
    return;
  }
  if (!CU::isIBC(cu) || cu.firstPU->mergeFlag)
  {
    return;
  }
#if JVET_AA0070_RRIBC
  if (cu.rribcFlipType > 0)
  {
    return;
  }
#endif
  int lumaSz = cu.lwidth() * cu.lheight();
  if (lumaSz < 32
     || lumaSz > 256
    )
  {
    return;
  }
  m_binEncoder.encodeBin(cu.ibcLicFlag ? 1 : 0, Ctx::IbcLicFlag());
  DTRACE(g_trace_ctx, D_SYNTAX, "cu_ibc_lic_flag() lic_flag=%d\n", cu.ibcLicFlag);
}
#endif

void CABACWriter::smvd_mode( const PredictionUnit& pu )
{
  if ( pu.interDir != 3 || pu.cu->affine )
  {
    return;
  }

  if ( pu.cs->slice->getBiDirPred() == false )
  {
    return;
  }

  m_binEncoder.encodeBin(pu.cu->smvdMode ? 1 : 0, Ctx::SmvdFlag());

  DTRACE( g_trace_ctx, D_SYNTAX, "symmvd_flag() symmvd=%d pos=(%d,%d) size=%dx%d\n", pu.cu->smvdMode ? 1 : 0, pu.lumaPos().x, pu.lumaPos().y, pu.lumaSize().width, pu.lumaSize().height );
}


#if JVET_AG0098_AMVP_WITH_SBTMVP
void CABACWriter::amvpSbTmvpFlag(const PredictionUnit& pu)
{
  if (!pu.cs->sps->getSbTMVPEnabledFlag())
  {
    return;
  }

  if (!pu.cs->slice->getAmvpSbTmvpEnabledFlag())
  {
    return;
  }

  if (pu.cu->affine)
  {
    return;
  }
  if (pu.interDir == 3)
  {
    return;
  }
  if (pu.lwidth() < 8 || pu.lheight() < 8)
  {
    return;
  }

  m_binEncoder.encodeBin(pu.amvpSbTmvpFlag ? 1 : 0, Ctx::amvpSbTmvpFlag(0));

  DTRACE(g_trace_ctx, D_SYNTAX, "amvpSbTmvpFlag() amvpSbTmvpFlag=%d pos=(%d,%d) size=%dx%d\n", pu.amvpSbTmvpFlag ? 1 : 0, pu.lumaPos().x, pu.lumaPos().y, pu.lumaSize().width, pu.lumaSize().height);
  if (pu.amvpSbTmvpFlag)
  {
    if (isEncoding())
    {
      g_picAmvpSbTmvpEnabledArea += pu.lwidth() * pu.lheight();
    }
  }
}

void CABACWriter::amvpSbTmvpMvdCoding(const PredictionUnit& pu)
{
  if (pu.amvpSbTmvpMvdIdx < 0)
  {
    m_binEncoder.encodeBin(1, Ctx::amvpSbTmvpMvdIdx(0));
    DTRACE(g_trace_ctx, D_SYNTAX, "amvpSbTmvpMvdCoding() pos=(%d,%d) size=(%d,%d) amvpSbTmvpMvdIdx:%d\n", pu.lx(), pu.ly(), pu.lwidth(), pu.lheight(), -1);
  }
  else
  {
    m_binEncoder.encodeBin(0, Ctx::amvpSbTmvpMvdIdx(0));

    int numStepCandMinus1 = pu.cs->slice->getAmvpSbTmvpNumOffset() - 1;
    unsigned int amvpSbTmvpMvdIdx = (unsigned int)pu.amvpSbTmvpMvdIdx;
    m_binEncoder.encodeBinsEP(amvpSbTmvpMvdIdx % (1 << 2), 2);
    amvpSbTmvpMvdIdx >>= 2;
    for (unsigned int uiUnaryIdx = 0; uiUnaryIdx < numStepCandMinus1; ++uiUnaryIdx)
    {
      unsigned int uiSymbol = amvpSbTmvpMvdIdx == uiUnaryIdx ? 0 : 1;
      m_binEncoder.encodeBin(uiSymbol, Ctx::amvpSbTmvpMvdIdx(uiUnaryIdx + 1));
      if (uiSymbol == 0)
      {
        break;
      }
    }
    DTRACE(g_trace_ctx, D_SYNTAX, "amvpSbTmvpMvdCoding() pos=(%d,%d) size=(%d,%d) amvpSbTmvpMvdIdx:%d numStepCandMinus1:%d\n", pu.lx(), pu.ly(), pu.lwidth(), pu.lheight(), pu.amvpSbTmvpMvdIdx, numStepCandMinus1);
  }
}
#endif

void CABACWriter::subblock_merge_flag( const CodingUnit& cu )
{

  if ( !cu.cs->slice->isIntra() && (cu.slice->getPicHeader()->getMaxNumAffineMergeCand() > 0) && 
#if JVET_AJ0085_SUBBLOCK_MERGE_MODE_EXTENSION
    CU::isAffineAllowed(cu)
#else
    cu.lumaSize().width >= 8 && cu.lumaSize().height >= 8
#endif
    )
  {
    unsigned ctxId = DeriveCtx::CtxAffineFlag( cu );
#if JVET_AJ0085_SUBBLOCK_MERGE_MODE_EXTENSION
    if (CU::affineCtxInc(cu))
    {
      ctxId += 3;
    }
#endif
    m_binEncoder.encodeBin(cu.affine, Ctx::SubblockMergeFlag(ctxId));
    DTRACE( g_trace_ctx, D_SYNTAX, "subblock_merge_flag() subblock_merge_flag=%d ctx=%d pos=(%d,%d)\n", cu.affine ? 1 : 0, ctxId, cu.Y().x, cu.Y().y );
  }
}

void CABACWriter::affine_flag( const CodingUnit& cu )
{
#if INTER_RM_SIZE_CONSTRAINTS
  if ( !cu.cs->slice->isIntra() && cu.cs->sps->getUseAffine() && cu.lumaSize().width >= 8 && cu.lumaSize().height >= 8 )
#else
  if ( !cu.cs->slice->isIntra() && cu.cs->sps->getUseAffine() && cu.lumaSize().width > 8 && cu.lumaSize().height > 8 )
#endif
  {
    unsigned ctxId = DeriveCtx::CtxAffineFlag( cu );
    m_binEncoder.encodeBin(cu.affine, Ctx::AffineFlag(ctxId));
    DTRACE( g_trace_ctx, D_SYNTAX, "affine_flag() affine=%d ctx=%d pos=(%d,%d)\n", cu.affine ? 1 : 0, ctxId, cu.Y().x, cu.Y().y );

    if ( cu.affine && cu.cs->sps->getUseAffineType() )
    {
      unsigned ctxId = 0;
      m_binEncoder.encodeBin(cu.affineType != AffineModel::_4_PARAMS ? 1 : 0, Ctx::AffineType(ctxId));
      DTRACE(g_trace_ctx, D_SYNTAX, "affine_type() affine_type=%d ctx=%d pos=(%d,%d)\n",
             cu.affineType != AffineModel::_4_PARAMS ? 1 : 0, ctxId, cu.Y().x, cu.Y().y);
    }
  }
}

#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
void CABACWriter::affBmFlag(const PredictionUnit& pu)
{

  if (!PU::isAffBMMergeFlagCoded(pu))
  {
    CHECK(pu.affBMMergeFlag != false, "");
    return;
  }
  m_binEncoder.encodeBin(pu.affBMMergeFlag, Ctx::affBMFlag(0));
  DTRACE(g_trace_ctx, D_SYNTAX, "aff_bm_flag() aff_bm_flag=%d\n", pu.affBMMergeFlag);
  if (pu.affBMMergeFlag)
  {
    CHECK(pu.affBMDir != 1 && pu.affBMDir != 2, "pu.affBMDir != 1 && pu.affBMDir != 2");
    m_binEncoder.encodeBin(pu.affBMDir >> 1, Ctx::affBMFlag(1));
    DTRACE(g_trace_ctx, D_SYNTAX, "aff_bm_flag() aff_bm_dir=%d\n", pu.affBMDir);
  }
}
#endif
void CABACWriter::merge_flag( const PredictionUnit& pu )
{
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if( CU::isIBC( *pu.cu ) && !pu.cu->slice->getSPS()->getUseIbcMerge() )
  {
    CHECKD( pu.mergeFlag, "IBC merge flag shall be disabled" );
    return;
  }
#endif
  m_binEncoder.encodeBin(pu.mergeFlag, Ctx::MergeFlag());

  DTRACE( g_trace_ctx, D_SYNTAX, "merge_flag() merge=%d pos=(%d,%d) size=%dx%d\n", pu.mergeFlag ? 1 : 0, pu.lumaPos().x, pu.lumaPos().y, pu.lumaSize().width, pu.lumaSize().height );

}

void CABACWriter::merge_data(const PredictionUnit& pu)
{
  if (CU::isIBC(*pu.cu))
  {
#if JVET_AE0169_BIPREDICTIVE_IBC
    ibcBiPredictionFlag(pu);
#endif
#if JVET_AA0061_IBC_MBVD
    ibcMbvdData(pu);
#endif
#if JVET_AC0112_IBC_CIIP
#if JVET_AE0169_BIPREDICTIVE_IBC
    if (pu.interDir != 3)
#endif
    ibcCiipFlag(pu);
    if (pu.ibcCiipFlag)
    {
      ibcCiipIntraIdx(pu);
    }
#endif
#if JVET_AC0112_IBC_GPM
    const bool hasIbcGpmFlag = true
#if JVET_AC0112_IBC_CIIP
                            && !pu.ibcCiipFlag
#endif
#if JVET_AA0061_IBC_MBVD
                            && !pu.ibcMbvdMergeFlag
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
                            && pu.interDir != 3
#endif
    ;
    if(hasIbcGpmFlag)
    {
      ibcGpmFlag(pu);
      if (pu.ibcGpmFlag)
      {
        ibcGpmMergeIdx(pu);
        ibcGpmAdaptBlendIdx(pu.ibcGpmBldIdx);
      }
    }
#endif
    merge_idx(pu);
#if JVET_AE0169_BIPREDICTIVE_IBC
    if (pu.interDir == 3 
#if JVET_AA0061_IBC_MBVD
     && !pu.ibcMbvdMergeFlag // Note: pu.ibcMergeIdx1 is handled at either ibcMbvdData() or merge_idx()
#endif
      )
    {
      ibcMergeIdx1(pu);
    }
#endif
    return;
  }
#if JVET_AG0135_AFFINE_CIIP
  if (pu.ciipAffine)
  {
    pu.cu->affine = false;
  }
#endif
  subblock_merge_flag(*pu.cu);
  if (pu.cu->affine)
  {
#if AFFINE_MMVD
    affine_mmvd_data(pu);
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
    if (!pu.afMmvdFlag)
    {
      affBmFlag(pu);
    }
#endif
#if INTER_LIC
    if (PU::hasOppositeLICFlag(pu) && pu.cs->sps->getUseAffMergeOppositeLic()
#if AFFINE_MMVD
      && !pu.afMmvdFlag
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
      && !pu.affBMMergeFlag
#endif
      )
    {
      m_binEncoder.encodeBin(pu.affineOppositeLic, Ctx::AffineFlagOppositeLic(0));
#if JVET_AG0276_NLIC
      if (pu.cs->sps->getUseAffAltLM() && !CU::isTLCond(*pu.cu))
      {
        m_binEncoder.encodeBin(pu.cu->altLMFlag, Ctx::AltLMFlag(0));
      }
#endif
    }
#endif
#if JVET_AG0276_NLIC
    else
    {
      if (pu.cs->sps->getUseAffAltLM() && !CU::isTLCond(*pu.cu)
#if AFFINE_MMVD
        && !pu.afMmvdFlag
#endif
        )
      {
        m_binEncoder.encodeBin(pu.cu->altLMFlag, Ctx::AltLMFlag(0));
      }
    }
#endif
    merge_idx(pu);
    return;
  }
#if JVET_AG0135_AFFINE_CIIP
  if (pu.ciipAffine)
  {
    pu.cu->affine = true;
  }
#endif
#if CIIP_RM_BLOCK_SIZE_CONSTRAINTS
#if CTU_256
  const int maxSize = std::min<int>( MAX_TB_SIZEY, MAX_INTRA_SIZE );

  const bool ciipAvailable = pu.cs->sps->getUseCiip() && !pu.cu->skip && pu.cu->lwidth() * pu.cu->lheight() >= 32 && pu.cu->lwidth() <= maxSize && pu.cu->lheight() <= maxSize;
#else
  const bool ciipAvailable = pu.cs->sps->getUseCiip() && !pu.cu->skip && pu.cu->lwidth() * pu.cu->lheight() >= 32;
#endif
#else
  const bool ciipAvailable = pu.cs->sps->getUseCiip() && !pu.cu->skip && pu.cu->lwidth() < MAX_CU_SIZE && pu.cu->lheight() < MAX_CU_SIZE && pu.cu->lwidth() * pu.cu->lheight() >= 64;
#endif
  const bool geoAvailable = pu.cu->cs->slice->getSPS()->getUseGeo() && pu.cu->cs->slice->isInterB() &&
    pu.cs->sps->getMaxNumGeoCand() > 1
                                                                    && pu.cu->lwidth() >= GEO_MIN_CU_SIZE && pu.cu->lheight() >= GEO_MIN_CU_SIZE
                                                                    && pu.cu->lwidth() <= GEO_MAX_CU_SIZE && pu.cu->lheight() <= GEO_MAX_CU_SIZE
                                                                    && pu.cu->lwidth() < 8 * pu.cu->lheight() && pu.cu->lheight() < 8 * pu.cu->lwidth();
  if (geoAvailable || ciipAvailable)
  {
    m_binEncoder.encodeBin(pu.regularMergeFlag, Ctx::RegularMergeFlag(pu.cu->skip ? 0 : 1));
  }
  if (pu.regularMergeFlag)
  {
#if ADAPT_DMVR
    bm_merge_flag(pu);
#endif
    if (pu.cs->sps->getUseMMVD()
#if ADAPT_DMVR
      && !pu.bmMergeFlag
#endif
      )
    {
      m_binEncoder.encodeBin(pu.mmvdMergeFlag, Ctx::MmvdFlag(0));
      DTRACE(g_trace_ctx, D_SYNTAX, "mmvd_merge_flag() mmvd_merge=%d pos=(%d,%d) size=%dx%d\n", pu.mmvdMergeFlag ? 1 : 0, pu.lumaPos().x, pu.lumaPos().y, pu.lumaSize().width, pu.lumaSize().height);
    }
    if (pu.mmvdMergeFlag || pu.cu->mmvdSkip)
    {
      mmvd_merge_idx(pu);
    }
    else
    {
#if INTER_LIC
      if (pu.regularMergeFlag
#if ADAPT_DMVR
        && !pu.bmMergeFlag
#endif
        )
      {
        if (pu.cs->sps->getUseMergeOppositeLic() && PU::hasOppositeLICFlag(pu))
        {
          m_binEncoder.encodeBin(pu.mergeOppositeLic, Ctx::MergeFlagOppositeLic(0));
#if JVET_AG0276_NLIC
          if (pu.cs->sps->getUseAltLM() && !CU::isTLCond(*pu.cu))
          {
            m_binEncoder.encodeBin(pu.cu->altLMFlag, Ctx::AltLMFlag(0));
          }
#endif
        }
#if JVET_AG0276_NLIC
        else if (pu.cs->sps->getUseAltLM() && !CU::isTLCond(*pu.cu))
        {
          m_binEncoder.encodeBin(pu.cu->altLMFlag, Ctx::AltLMFlag(0));
        }
#endif
      }
#endif
      merge_idx(pu);
    }
  }
  else
  {
    if (geoAvailable && ciipAvailable)
    {
      ciip_flag(pu);
    }
#if CIIP_EXTENSION || JVET_AG0135_AFFINE_CIIP
    else if (ciipAvailable)
    {
      ciip_flag(pu, false);
    }
#endif
    merge_idx(pu);
  }
}

void CABACWriter::imv_mode( const CodingUnit& cu )
{
  const SPS *sps = cu.cs->sps;

  if( !sps->getAMVREnabledFlag() )
  {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    if (CU::isIBC(cu) && !cu.firstPU->mergeFlag)
    {
      CHECKD(cu.imv != 1, "Error on default IMV flag of IBC AMVP mode")
    }
#endif
    return;
  }
  if ( cu.affine )
  {
    return;
  }
#if AMVP_MERGE_MODE
  auto &pu = *cu.firstPU;
  if (pu.amvpMergeModeFlag[0] || pu.amvpMergeModeFlag[1])
  {
#if JVET_AE0169_BIPREDICTIVE_IBC
  if(!CU::isIBC(cu))
  {
#endif
    return;
#if JVET_AE0169_BIPREDICTIVE_IBC
  }
#endif
  }
#endif

#if JVET_AG0098_AMVP_WITH_SBTMVP
  if (cu.firstPU->amvpSbTmvpFlag && !cu.cs->slice->getAmvpSbTmvpAmvrEnabledFlag())
  {
      return;
  }
#endif

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  bool useIBCFrac = CU::isIBC(cu) && !cu.firstPU->mergeFlag && cu.cs->sps->getIBCFracFlag()
#if JVET_AA0070_RRIBC
                 && (cu.rribcFlipType == 0)
#endif
    ;
#endif
  bool nonZeroMvd = CU::hasSubCUNonZeroMVd(cu);
  if (!nonZeroMvd)
  {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    if (CU::isIBC(cu) && !cu.firstPU->mergeFlag)
    {
      CHECKD(cu.imv != (useIBCFrac ? IBC_SUBPEL_AMVR_MODE_FOR_ZERO_MVD : 1), "Error on default IMV flag of IBC AMVP mode")
    }
#endif
    return;
  }

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  const CtxSet& imvCtx = CU::isIBC(cu) && cu.cs->sps->getIBCFracFlag() ? Ctx::ImvFlagIBC : Ctx::ImvFlag;
  if (CU::isIBC(cu) && cu.cs->sps->getIBCFracFlag())
  {
    CHECKD(cu.imv == IMV_HPEL, "IBC does not support IMV_HPEL");
  }
#endif

  if (CU::isIBC(cu) == false
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    || useIBCFrac
#endif
  )
    m_binEncoder.encodeBin((cu.imv > 0)
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                         , imvCtx( 0 )
#else
                         , Ctx::ImvFlag(0)
#endif
    );
  DTRACE( g_trace_ctx, D_SYNTAX, "imv_mode() value=%d ctx=%d\n", (cu.imv > 0), 0 );

#if JVET_AG0098_AMVP_WITH_SBTMVP
  if (cu.firstPU->amvpSbTmvpFlag)
  {
    return;
  }
#endif

  if( sps->getAMVREnabledFlag() && cu.imv > 0 )
  {
    if (!CU::isIBC(cu))
    {
      m_binEncoder.encodeBin(cu.imv < IMV_HPEL
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                           , imvCtx(4)
#else
                           , Ctx::ImvFlag(4)
#endif
      );
      DTRACE(g_trace_ctx, D_SYNTAX, "imv_mode() value=%d ctx=%d\n", cu.imv < 3, 4);
    }
    if (cu.imv < IMV_HPEL)
    {
      m_binEncoder.encodeBin((cu.imv > 1)
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                           , imvCtx( 1 )
#else
                           , Ctx::ImvFlag(1)
#endif
      );
      DTRACE(g_trace_ctx, D_SYNTAX, "imv_mode() value=%d ctx=%d\n", (cu.imv > 1), 1);
    }
  }

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if (CU::isIBC(cu))
  {
    CHECKD(cu.cs->sps->getIBCFracFlag() && cu.imv == IMV_HPEL, "IBC does not support IMV_HPEL");
    CHECKD(!useIBCFrac && (cu.imv == IMV_OFF || cu.imv == IMV_HPEL), "Fractiona IBC is not enabled to support fractional BVD coding");
  }
#endif
  DTRACE( g_trace_ctx, D_SYNTAX, "imv_mode() IMVFlag=%d\n", cu.imv );
}

void CABACWriter::affine_amvr_mode( const CodingUnit& cu )
{
  const SPS* sps = cu.slice->getSPS();

  if( !sps->getAffineAmvrEnabledFlag() || !cu.affine )
  {
    return;
  }

  if ( !CU::hasSubCUNonZeroAffineMVd( cu ) )
  {
    return;
  }

  m_binEncoder.encodeBin((cu.imv > 0), Ctx::ImvFlag(2));
  DTRACE( g_trace_ctx, D_SYNTAX, "affine_amvr_mode() value=%d ctx=%d\n", (cu.imv > 0), 2 );

  if( cu.imv > 0 )
  {
    m_binEncoder.encodeBin((cu.imv > 1), Ctx::ImvFlag(3));
    DTRACE( g_trace_ctx, D_SYNTAX, "affine_amvr_mode() value=%d ctx=%d\n", (cu.imv > 1), 3 );
  }
  DTRACE( g_trace_ctx, D_SYNTAX, "affine_amvr_mode() IMVFlag=%d\n", cu.imv );
}

#if GPM_BASE_CHANGE
void CABACWriter::geo_merge_idx_1part(const PredictionUnit& pu, const int mergeIdx, const int maxCand
#if GPM_EXTENSION
                                    , bool isAffine
#endif
)
{
#if GPM_EXTENSION
  CtxSet mrgIdxCtxSet = isAffine ? Ctx::GpmAffMergeIdx : Ctx::GpmMergeIdx;
#else
  CtxSet mrgIdxCtxSet = Ctx::GpmMergeIdx;
#endif

  unsigned int uiUnaryIdx = 0;
  for (; uiUnaryIdx < maxCand + 1; ++uiUnaryIdx)
  {
    unsigned int uiSymbol = (mergeIdx == uiUnaryIdx ? 0 : 1);

    m_binEncoder.encodeBin(uiSymbol, mrgIdxCtxSet((uiUnaryIdx > GPM_LAST_MERGE_IDX_CABAC - 1 ? GPM_LAST_MERGE_IDX_CABAC - 1 : uiUnaryIdx)));

    if (uiSymbol == 0)
    {
      break;
    }
  }
}
#endif

#if GPM_EXTENSION
void CABACWriter::geoAdaptiveBlendingIdx(const int idx, const PredictionUnit& pu)
{
  int ctxOffset = 0;
  int idxToCode = idx;

  const bool largeBlend = PU::useLargeBlend(pu);
  if (largeBlend)
  {
    ctxOffset = 4;
    idxToCode--;
  }

  if (idxToCode == GEO_BLEND_DEFAULT)
  {
    m_binEncoder.encodeBin(1, Ctx::GeoBldFlag(0 + ctxOffset));
  }
  else
  {
    m_binEncoder.encodeBin(0, Ctx::GeoBldFlag(0 + ctxOffset));
    if (idxToCode == 0 || idxToCode == 1)
    {
      m_binEncoder.encodeBin(1, Ctx::GeoBldFlag(1 + ctxOffset));
      m_binEncoder.encodeBin(idxToCode == 0, Ctx::GeoBldFlag(2 + ctxOffset));
    }
    else
    {
      m_binEncoder.encodeBin(0, Ctx::GeoBldFlag(1 + ctxOffset));
      m_binEncoder.encodeBin(idxToCode == 3, Ctx::GeoBldFlag(3 + ctxOffset));
    }
  }
  DTRACE(g_trace_ctx, D_SYNTAX, "geo_adaptive_blending_idx() geo_bld_idx=%d\n", idx);
}
#endif

#if GPM_EXTENSION
void CABACWriter::geo_mmvd_idx(const PredictionUnit& pu, uint8_t partIdx)
{
  int geoMMVDIdx = pu.geoMMVDIdx[partIdx];
  bool extMMVD = pu.cs->picHeader->getGPMMMVDTableFlag();

  CHECK(geoMMVDIdx >= (extMMVD ? GPM_EXT_MMVD_MAX_REFINE_NUM : GPM_MMVD_MAX_REFINE_NUM), "invalid GPM MMVD index exist");

  int step = (extMMVD ? (geoMMVDIdx >> 3) : (geoMMVDIdx >> 2));
  int direction = (extMMVD ? (geoMMVDIdx - (step << 3)) : (geoMMVDIdx - (step << 2)));

  int mmvdStepToIdx[GPM_EXT_MMVD_REFINE_STEP] = { 5, 0, 1, 2, 3, 4, 6, 7, 8 };
  step = mmvdStepToIdx[step];

  int numStepCandMinus1 = (extMMVD ? GPM_EXT_MMVD_REFINE_STEP : GPM_MMVD_REFINE_STEP) - 1;
  if (numStepCandMinus1 > 0)
  {
    if (step == 0)
    {
      m_binEncoder.encodeBin(0, Ctx::GeoMmvdStepMvpIdx());
    }
    else
    {
      m_binEncoder.encodeBin(1, Ctx::GeoMmvdStepMvpIdx());
      for (unsigned idx = 1; idx < numStepCandMinus1; idx++)
      {
        m_binEncoder.encodeBinEP(step == idx ? 0 : 1);
        if (step == idx)
        {
          break;
        }
      }
    }
  }

  int maxMMVDDir = (extMMVD ? GPM_EXT_MMVD_REFINE_DIRECTION : GPM_MMVD_REFINE_DIRECTION);
  m_binEncoder.encodeBinsEP(direction, maxMMVDDir > 4 ? 3 : 2);

  DTRACE(g_trace_ctx, D_SYNTAX, "geo_mmvd_idx() geo_mmvd_idx%d=%d\n", (int)partIdx, geoMMVDIdx);
}
#endif

void CABACWriter::merge_idx( const PredictionUnit& pu )
{
  if ( pu.cu->affine )
  {
#if AFFINE_MMVD
    if (pu.afMmvdFlag)
    {
      return;
    }
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
    if (pu.affBMMergeFlag)
    {
      if (AFFINE_ADAPTIVE_DMVR_MAX_CAND <= 1)
      {
        return;
      }
    }
#endif
    int numCandminus1 = int( pu.cs->picHeader->getMaxNumAffineMergeCand() ) - 1;
#if INTER_LIC
    if (pu.affineOppositeLic)
    {
      numCandminus1 = int(pu.cs->picHeader->getMaxNumAffineOppositeLicMergeCand()) - 1;
    }
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
    if (pu.affBMMergeFlag)
    {
      numCandminus1 = AFFINE_ADAPTIVE_DMVR_MAX_CAND - 1;
    }
#endif
#if JVET_AG0276_NLIC
    if (pu.cu->altLMFlag)
    {
      numCandminus1 = ALT_AFF_MRG_MAX_NUM_CANDS - 1;
    }
#endif
    if ( numCandminus1 > 0 )
    {
      unsigned int unaryIdx = 0;
      for (; unaryIdx < numCandminus1; ++unaryIdx)
      {
        unsigned int symbol = pu.mergeIdx == unaryIdx ? 0 : 1;
        m_binEncoder.encodeBin(symbol, Ctx::AffMergeIdx((unaryIdx > 2 ? 2 : unaryIdx)));
        if (symbol == 0)
        {
          break;
        }
      }
    }
    DTRACE( g_trace_ctx, D_SYNTAX, "aff_merge_idx() aff_merge_idx=%d\n", pu.mergeIdx );
  }
  else
  {
    if( pu.cu->geoFlag )
    {
      const uint8_t splitDir = pu.geoSplitDir;
      const uint8_t candIdx0 = pu.geoMergeIdx[0];
      uint8_t       candIdx1 = pu.geoMergeIdx[1];

      xWriteTruncBinCode(splitDir, GEO_NUM_PARTITION_MODE);

#if GPM_BASE_CHANGE
#if GPM_EXTENSION
      if (pu.cs->sps->getUseGeoAdaptBlend())
      {
        geoAdaptiveBlendingIdx(pu.geoBldIdx, pu);
      }
#endif
      const int maxNumGeoCand = pu.cs->sps->getMaxNumGeoCand();
      const int numCandminus2 = maxNumGeoCand - 2;

      bool isIntra0 = false;
      bool isIntra1 = false;

#if GPM_EXTENSION
      const bool mmvdAvail = PU::gpmMmvdAvail(pu);

      if (mmvdAvail)
      {
        m_binEncoder.encodeBin(pu.geoMMVDFlag[0], Ctx::GeoMmvdFlag());
        if (pu.geoMMVDFlag[0])
        {
          geo_mmvd_idx(pu, 0);
        }
      }
      else
      {
        CHECK(pu.geoMMVDFlag[0] || pu.geoMMVDFlag[1], "geoMMVDFlag[0/1] being non-zero when GPM MMVD is supposed to be off");
      }

      const int maxNumAffGpmCand = pu.cs->sps->getMaxNumAffineMergeCand();
      int numAffGpmCandMinus2 = maxNumAffGpmCand - 2;

      const bool isAffGPMValid = PU::isAffineGPMValid(pu);

      bool writeAffineP0 = isAffGPMValid;
      writeAffineP0 = writeAffineP0 && !pu.geoMMVDFlag[0];

      if (writeAffineP0)
      {
        m_binEncoder.encodeBin(pu.gpmAffFlag[0] ? 1 : 0, Ctx::AffineFlag(DeriveCtx::CtxAffineFlag(*pu.cu)));
      }

      const int numGpmInterCand = pu.cs->sps->getNumGpmInterCand();

      isIntra0 = (pu.geoMergeIdx[0] >= numGpmInterCand);
      isIntra1 = (pu.geoMergeIdx[1] >= numGpmInterCand);
      CHECKD(isIntra0 && isIntra1, "Not allowed to have both GPM paritions coded with intra");
      CHECKD(pu.gpmIntraFlag != (isIntra0 || isIntra1), "gpmIntraFlag shall be equal to (isIntra0 || isIntra1)");


      bool writeIntraP0 = PU::gpmIntraAvail(pu);
      writeIntraP0 = writeIntraP0 && !pu.gpmAffFlag[0];
      writeIntraP0 = writeIntraP0 && !pu.geoMMVDFlag[0];

      if (writeIntraP0)
      {
        m_binEncoder.encodeBin(isIntra0 ? 1 : 0, Ctx::GPMIntraFlag());
      }

      if (mmvdAvail)
      {
        m_binEncoder.encodeBin(pu.geoMMVDFlag[1], Ctx::GeoMmvdFlag());
        if (pu.geoMMVDFlag[1])
        {
          geo_mmvd_idx(pu, 1);
        }
      }
      bool writeAffineP1 = isAffGPMValid;
      writeAffineP1 = writeAffineP1 && !pu.geoMMVDFlag[1];

      if (writeAffineP1)
      {
        m_binEncoder.encodeBin(pu.gpmAffFlag[1] ? 1 : 0, Ctx::AffineFlag(DeriveCtx::CtxAffineFlag(*pu.cu)));
      }

      bool writeIntraP1 = PU::gpmIntraAvail(pu) && !isIntra0;
      writeIntraP1 = writeIntraP1 && !pu.gpmAffFlag[1];
      writeIntraP1 = writeIntraP1 && !pu.geoMMVDFlag[1];

      if (writeIntraP1)
      {
        m_binEncoder.encodeBin(isIntra1 ? 1 : 0, Ctx::GPMIntraFlag());
      }
#endif

      if (isIntra0)
      {
#if GPM_EXTENSION
        unary_max_eqprob(candIdx0 - numGpmInterCand, GEO_MAX_NUM_INTRA_CANDS - 1);
#else
        CHECK(1, "isIntra0 being non-zero when GPM_EXTENSION = 0");
#endif
      }
      else
      {
        int numCandPart0 = numCandminus2;

#if GPM_EXTENSION
        if (pu.gpmAffFlag[0])
        {
          numCandPart0 = numAffGpmCandMinus2;
        }
        geo_merge_idx_1part(pu, candIdx0, numCandPart0, pu.gpmAffFlag[0]);
#else
        geo_merge_idx_1part(pu, candIdx0, numCandPart0);
#endif
      }

      if (isIntra1)
      {
#if GPM_EXTENSION
        unary_max_eqprob(candIdx1 - numGpmInterCand, GEO_MAX_NUM_INTRA_CANDS - 1);
#else
        CHECK(1, "isIntra1 being non-zero when GPM_EXTENSION = 0");
#endif
      }
      else
      {
        if (isIntra0)
        {
          int numCandPart1 = numCandminus2;

#if GPM_EXTENSION
          if (pu.gpmAffFlag[1])
          {
            numCandPart1 = numAffGpmCandMinus2;
          }
          geo_merge_idx_1part(pu, candIdx1, numCandPart1, pu.gpmAffFlag[1]);
#else
          geo_merge_idx_1part(pu, candIdx1, numCandPart1);
#endif
        }
#if GPM_EXTENSION
        else if (pu.gpmAffFlag[1] || pu.gpmAffFlag[0])
        {
          if (!pu.gpmAffFlag[1])
          {
            // part0 affine, part1 normal
            geo_merge_idx_1part(pu, candIdx1, numCandminus2);
          }
          else if (pu.gpmAffFlag[1] && pu.gpmAffFlag[0])
          {
            // part0 affine, part1 affine
            candIdx1 -= candIdx1 < candIdx0 ? 0 : 1;
            geo_merge_idx_1part(pu, candIdx1, numAffGpmCandMinus2 - 1, true);
          }
          else
          {
            // part0 normal, part1 affine
            geo_merge_idx_1part(pu, candIdx1, numAffGpmCandMinus2, true);
          }
        }
#endif
        else
        {
#if GPM_EXTENSION
          bool avoidDuplicate = false;
          if (pu.geoMMVDFlag[0] && pu.geoMMVDFlag[1])
          {
            avoidDuplicate = (pu.geoMMVDIdx[0] == pu.geoMMVDIdx[1]) ? true : false;
          }
          else if (!pu.geoMMVDFlag[0] && !pu.geoMMVDFlag[1])
          {
            avoidDuplicate = true;
          }
          if (avoidDuplicate)
          {
#endif
          candIdx1 -= candIdx1 < candIdx0 ? 0 : 1;
          geo_merge_idx_1part(pu, candIdx1, numCandminus2 - 1);
#if GPM_EXTENSION
          }
          else
          {
            geo_merge_idx_1part(pu, candIdx1, numCandminus2);
          }
#endif
        }
      }

      DTRACE( g_trace_ctx, D_SYNTAX, "merge_idx() geo_split_dir=%d\n", pu.geoSplitDir );
      DTRACE( g_trace_ctx, D_SYNTAX, "merge_idx() geo_idx0=%d\n", pu.geoMergeIdx[ 0 ] );
      DTRACE( g_trace_ctx, D_SYNTAX, "merge_idx() geo_idx1=%d\n", pu.geoMergeIdx[ 1 ] );
      return;
#else
      candIdx1 -= candIdx1 < candIdx0 ? 0 : 1;

      const int maxNumGeoCand = pu.cs->sps->getMaxNumGeoCand();
      CHECK(maxNumGeoCand < 2, "Incorrect max number of geo candidates");
      CHECK(candIdx0 >= maxNumGeoCand, "Incorrect candIdx0");
      CHECK(candIdx1 >= maxNumGeoCand, "Incorrect candIdx1");
      const int numCandminus2 = maxNumGeoCand - 2;
      m_binEncoder.encodeBin(candIdx0 == 0 ? 0 : 1, Ctx::MergeIdx());
      if( candIdx0 > 0 )
      {
        unary_max_eqprob(candIdx0 - 1, numCandminus2);
      }
      if (numCandminus2 > 0)
      {
        m_binEncoder.encodeBin(candIdx1 == 0 ? 0 : 1, Ctx::MergeIdx());
        if (candIdx1 > 0)
        {
          unary_max_eqprob(candIdx1 - 1, numCandminus2 - 1);
        }
      }
      return;
#endif
    }
    int numCandminus1;
#if ADAPT_DMVR
    uint8_t mergeIdx = pu.mergeIdx;
#endif
    if (CU::isIBC(*pu.cu))
    {
#if JVET_AA0061_IBC_MBVD
#if JVET_AE0169_BIPREDICTIVE_IBC
      if (pu.ibcMbvdMergeFlag && (pu.interDir == 1 || pu.ibcMergeIdx1 >= IBC_MRG_MAX_NUM_CANDS))
#else
      if (pu.ibcMbvdMergeFlag)
#endif
      {
        return;
      }
#endif
#if JVET_AC0112_IBC_GPM
      if (pu.ibcGpmFlag)
      {
        return;
      }
#endif
      numCandminus1 = int(pu.cs->sps->getMaxNumIBCMergeCand()) - 1;
#if JVET_AE0169_BIPREDICTIVE_IBC
      if (pu.interDir == 3 && pu.mergeFlag)
      {
#if JVET_AA0061_IBC_MBVD
        if (pu.ibcMbvdMergeFlag)
        {
          numCandminus1 = std::min(numCandminus1, IBC_MBVD_BASE_NUM - 1);
          mergeIdx = pu.ibcMergeIdx1;
        }
        else
#endif
        numCandminus1--;
      }
#endif
    }
#if ADAPT_DMVR
    else if (pu.bmMergeFlag)
    {
      numCandminus1 = int(pu.cs->sps->getMaxNumBMMergeCand()) - 1;
      if (pu.bmDir == 2)
      {
        CHECK(mergeIdx < BM_MRG_MAX_NUM_CANDS, "mergeIdx out of range");
        mergeIdx -= BM_MRG_MAX_NUM_CANDS;
      }
    }
#endif
    else
    {
#if CMVP
      int blkSizeThresForAddCMVP = 128;
      uint32_t numCmvpCands = (pu.lumaSize().width + pu.lumaSize().height < blkSizeThresForAddCMVP) ? NUM_ADD_CMVP_CANDS : 0;
      numCandminus1 = int(pu.cs->sps->getMaxNumMergeCand()) + numCmvpCands - 1;
#else
      numCandminus1 = int(pu.cs->sps->getMaxNumMergeCand()) - 1;
#endif
    }
#if INTER_LIC
    if (pu.mergeOppositeLic)
    {
      numCandminus1 = int(pu.cs->sps->getMaxNumOppositeLicMergeCand()) - 1;
    }
#endif
#if JVET_AG0276_NLIC
    if (pu.cu->altLMFlag)
    {
      numCandminus1 = ALT_MRG_MAX_NUM_CANDS - 1;
    }
#endif
#if ADAPT_DMVR
    CHECK(mergeIdx > numCandminus1, "mergeIdx out of range");
#else
    CHECK(pu.mergeIdx > numCandminus1, "mergeIdx out of range");
#endif
    if (numCandminus1 > 0)
    {
#if NON_ADJACENT_MRG_CAND
      unsigned int uiUnaryIdx = 0;
      for (; uiUnaryIdx < numCandminus1; ++uiUnaryIdx)
      {
#if ADAPT_DMVR
        unsigned int uiSymbol = mergeIdx == uiUnaryIdx ? 0 : 1;
#else
        unsigned int uiSymbol = pu.mergeIdx == uiUnaryIdx ? 0 : 1;
#endif
        m_binEncoder.encodeBin(uiSymbol, Ctx::MergeIdx((uiUnaryIdx > LAST_MERGE_IDX_CABAC - 1 ? LAST_MERGE_IDX_CABAC - 1 : uiUnaryIdx)));
        if (uiSymbol == 0)
        {
          break;
        }
      }
#else
#if ADAPT_DMVR
      if (mergeIdx == 0)
#else
   if (pu.mergeIdx == 0)
#endif
   {
     m_binEncoder.encodeBin(0, Ctx::MergeIdx());
     DTRACE(g_trace_ctx, D_SYNTAX, "merge_idx() merge_idx=%d\n", pu.mergeIdx);
     return;
   }
   else
   {
     m_binEncoder.encodeBin(1, Ctx::MergeIdx());
     for (unsigned idx = 1; idx < numCandminus1; idx++)
     {
#if ADAPT_DMVR
       m_binEncoder.encodeBinEP(mergeIdx == idx ? 0 : 1);
       if (mergeIdx == idx)
#else
       m_binEncoder.encodeBinEP(pu.mergeIdx == idx ? 0 : 1);
#endif
       if (pu.mergeIdx == idx)
       {
         break;
       }
     }
   }
#endif
    }
#if JVET_AE0169_BIPREDICTIVE_IBC && JVET_AA0061_IBC_MBVD
    if (pu.ibcMbvdMergeFlag)
      DTRACE(g_trace_ctx, D_SYNTAX, "merge_idx() ibc_merge_idx1=%d\n", mergeIdx);
    else
#endif
#if ADAPT_DMVR
    DTRACE(g_trace_ctx, D_SYNTAX, "merge_idx() merge_idx=%d\n", mergeIdx);
#else
    DTRACE(g_trace_ctx, D_SYNTAX, "merge_idx() merge_idx=%d\n", pu.mergeIdx);
#endif
  }
}
void CABACWriter::mmvd_merge_idx(const PredictionUnit& pu)
{
  const int mvdBaseIdx  = pu.mmvdMergeIdx.pos.baseIdx;
  const int mvdStep     = pu.mmvdMergeIdx.pos.step;
  const int mvdPosition = pu.mmvdMergeIdx.pos.position;

  CHECK(mvdBaseIdx >= std::min<int>(pu.cs->sps->getMaxNumMergeCand(), MmvdIdx::BASE_MV_NUM), "MMVD base index out of range");

  if (pu.cs->sps->getMaxNumMergeCand() > 1)
  {
    static_assert(MmvdIdx::BASE_MV_NUM == 2, "");
    m_binEncoder.encodeBin(mvdBaseIdx, Ctx::MmvdMergeIdx());
  }
  DTRACE(g_trace_ctx, D_SYNTAX, "base_mvp_idx() base_mvp_idx=%d\n", mvdBaseIdx);

  int numStepCandMinus1 = MmvdIdx::REFINE_STEP - 1;
  if (numStepCandMinus1 > 0)
  {
    if (mvdStep == 0)
    {
      m_binEncoder.encodeBin(0, Ctx::MmvdStepMvpIdx());
    }
    else
    {
      m_binEncoder.encodeBin(1, Ctx::MmvdStepMvpIdx());
      for (unsigned idx = 1; idx < numStepCandMinus1; idx++)
      {
        m_binEncoder.encodeBinEP(mvdStep == idx ? 0 : 1);
        if (mvdStep == idx)
        {
          break;
        }
      }
    }
  }
  DTRACE(g_trace_ctx, D_SYNTAX, "MmvdStepMvpIdx() MmvdStepMvpIdx=%d\n", mvdStep);

  m_binEncoder.encodeBinsEP(mvdPosition, 2);

  DTRACE(g_trace_ctx, D_SYNTAX, "pos() pos=%d\n", mvdPosition);
  DTRACE(g_trace_ctx, D_SYNTAX, "mmvd_merge_idx() mmvd_merge_idx=%d\n", pu.mmvdMergeIdx.val);
}

#if AFFINE_MMVD
void CABACWriter::affine_mmvd_data(const PredictionUnit& pu)
{
  if (!pu.cs->sps->getUseAffineMmvdMode() || !pu.mergeFlag || !pu.cu->affine)
  {
    return;
  }

  m_binEncoder.encodeBin(pu.afMmvdFlag, Ctx::AfMmvdFlag());
  DTRACE(g_trace_ctx, D_SYNTAX, "affine_mmvd_flag() af_mmvd_merge=%d pos=(%d,%d) size=%dx%d\n", pu.afMmvdFlag ? 1 : 0, pu.lumaPos().x, pu.lumaPos().y, pu.lumaSize().width, pu.lumaSize().height);

  if (!pu.afMmvdFlag)
  {
    return;
  }

  // Base affine merge candidate idx
  uint8_t afMmvdBaseIdx = pu.afMmvdBaseIdx;

  int numCandminus1_base = AF_MMVD_BASE_NUM - 1;
  if (numCandminus1_base > 0)
  {
    // to support more base candidates
    m_binEncoder.encodeBin((afMmvdBaseIdx == 0 ? 0 : 1), Ctx::AfMmvdIdx());

    if (afMmvdBaseIdx > 0)
    {
      for (unsigned idx = 1; idx < numCandminus1_base; idx++)
      {
        m_binEncoder.encodeBinEP(afMmvdBaseIdx == idx ? 0 : 1);
        if (afMmvdBaseIdx == idx)
        {
          break;
        }
      }
    }
  }
  DTRACE(g_trace_ctx, D_SYNTAX, "afMmvd_base_idx() afMmvd_base_idx=%d\n", afMmvdBaseIdx);

  {
    // Code Step Value
    uint8_t step = pu.afMmvdStep;
    int numCandminus1_base = AF_MMVD_STEP_NUM - 1;
    if (numCandminus1_base > 0)
    {
      m_binEncoder.encodeBin((step == 0 ? 0 : 1), Ctx::AfMmvdOffsetStep());

      if (step > 0)
      {
        for (unsigned idx = 1; idx < numCandminus1_base; idx++)
        {
          m_binEncoder.encodeBinEP(step == idx ? 0 : 1);
          if (step == idx)
          {
            break;
          }
        }
      }
    }
    DTRACE(g_trace_ctx, D_SYNTAX, "afMmvd_offsetStep() afMmvd_offSetstep=%d\n", pu.afMmvdStep);
  }

  {
    // Code Dir Value
    uint8_t offsetDir = pu.afMmvdDir;
    uint8_t b0 = offsetDir & 0x1;
    uint8_t b1 = (offsetDir >> 1) & 0x1;
    m_binEncoder.encodeBinEP(b0);
    m_binEncoder.encodeBinEP(b1);
    DTRACE(g_trace_ctx, D_SYNTAX, "afMmvd_offsetDir() afMmvd_offsetDir=%d\n", pu.afMmvdDir);
  }
}
#endif

void CABACWriter::inter_pred_idc( const PredictionUnit& pu )
{
  if( !pu.cs->slice->isInterB() )
  {
    return;
  }
  if( !(PU::isBipredRestriction(pu)) )
  {
    unsigned ctxId = DeriveCtx::CtxInterDir(pu);
    if( pu.interDir == 3 )
    {
      m_binEncoder.encodeBin(1, Ctx::InterDir(ctxId));
      DTRACE( g_trace_ctx, D_SYNTAX, "inter_pred_idc() ctx=%d value=%d pos=(%d,%d)\n", ctxId, pu.interDir, pu.lumaPos().x, pu.lumaPos().y );
      return;
    }
    else
    {
      m_binEncoder.encodeBin(0, Ctx::InterDir(ctxId));
    }
  }
#if CTU_256
  m_binEncoder.encodeBin((pu.interDir == 2), Ctx::InterDir(7));
  DTRACE( g_trace_ctx, D_SYNTAX, "inter_pred_idc() ctx=7 value=%d pos=(%d,%d)\n", pu.interDir, pu.lumaPos().x, pu.lumaPos().y );
#else
  m_binEncoder.encodeBin((pu.interDir == 2), Ctx::InterDir(5));
  DTRACE( g_trace_ctx, D_SYNTAX, "inter_pred_idc() ctx=5 value=%d pos=(%d,%d)\n", pu.interDir, pu.lumaPos().x, pu.lumaPos().y );
#endif
}

void CABACWriter::ref_idx( const PredictionUnit& pu, RefPicList eRefList )
{
  if ( pu.cu->smvdMode )
  {
    CHECK( pu.refIdx[eRefList] != pu.cs->slice->getSymRefIdx( eRefList ), "Invalid reference index!\n" );
    return;
  }
#if AMVP_MERGE_MODE
  if (pu.amvpMergeModeFlag[1 - eRefList])
  {
    if (pu.cu->slice->getAmvpMergeModeOnlyOneValidRefIdx(eRefList) >= 0)
    {
      return;
    }
  }
#endif

#if JVET_AG0098_AMVP_WITH_SBTMVP
  if (pu.amvpSbTmvpFlag)
  {
    return;
  }
#endif

  int numRef  = pu.cs->slice->getNumRefIdx(eRefList);

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if (eRefList == REF_PIC_LIST_0 && pu.cs->slice->getUseIBC())
#else
  if (eRefList == REF_PIC_LIST_0 && pu.cs->sps->getIBCFlag())
#endif
  {
    if (CU::isIBC(*pu.cu))
    {
      return;
    }
  }

  if( numRef <= 1 )
  {
    return;
  }
  int refIdx  = pu.refIdx[eRefList];
  m_binEncoder.encodeBin((refIdx > 0), Ctx::RefPic());
  if( numRef <= 2 || refIdx == 0 )
  {
    DTRACE( g_trace_ctx, D_SYNTAX, "ref_idx() value=%d pos=(%d,%d)\n", refIdx, pu.lumaPos().x, pu.lumaPos().y );
    return;
  }
  m_binEncoder.encodeBin((refIdx > 1), Ctx::RefPic(1));
  if( numRef <= 3 || refIdx == 1 )
  {
    DTRACE( g_trace_ctx, D_SYNTAX, "ref_idx() value=%d pos=(%d,%d)\n", refIdx, pu.lumaPos().x, pu.lumaPos().y );
    return;
  }
  for( int idx = 3; idx < numRef; idx++ )
  {
    if( refIdx > idx - 1 )
    {
      m_binEncoder.encodeBinEP(1);
    }
    else
    {
      m_binEncoder.encodeBinEP(0);
      break;
    }
  }
  DTRACE( g_trace_ctx, D_SYNTAX, "ref_idx() value=%d pos=(%d,%d)\n", refIdx, pu.lumaPos().x, pu.lumaPos().y );
}
#if MULTI_HYP_PRED
void CABACWriter::mh_pred_data(const PredictionUnit& pu)
{
  if (!pu.cs->sps->getUseInterMultiHyp() || !pu.cs->slice->isInterB())
  {
    CHECKD(pu.numSignalledHyps != 0, "error");
    CHECKD(!pu.addHypData.empty(), "Multi Hyp: !pu.addHypData.empty()");
    return;
  }
  if (pu.ciipFlag)
  {
    CHECKD(pu.numSignalledHyps != 0, "error");
    CHECKD(!pu.addHypData.empty(), "Multi Hyp: !pu.addHypData.empty()");
    return;
  }
#if ADAPT_DMVR
  if (pu.bmMergeFlag)
  {
    CHECKD(pu.numSignalledHyps != 0, "error");
    CHECKD(!pu.addHypData.empty(), "Multi Hyp: !pu.addHypData.empty()");
    return;
  }
#endif
#if JVET_AG0276_NLIC
  if (pu.mergeFlag && pu.cu->altLMFlag)
  {
    CHECKD(pu.numSignalledHyps != 0, "error");
    CHECKD(!pu.addHypData.empty(), "Multi Hyp: !pu.addHypData.empty() for ALT LM");
    return;
  }
#endif
  if (pu.mergeFlag && pu.cu->affine)
  {
    CHECKD(pu.numSignalledHyps != 0, "error");
    CHECKD(!pu.addHypData.empty(), "Multi Hyp: !pu.addHypData.empty() for AFFINE_MERGE");
    return;
  }
#if INTER_LIC
  if (pu.mergeFlag && pu.mergeOppositeLic)
  {
    CHECKD(pu.numSignalledHyps != 0, "error");
    CHECKD(!pu.addHypData.empty(), "Multi Hyp: !pu.addHypData.empty() for FLIPLIC");
    return;
  }
  if (pu.mergeFlag && pu.affineOppositeLic)
  {
    CHECKD(pu.numSignalledHyps != 0, "error");
    CHECKD(!pu.addHypData.empty(), "Multi Hyp: !pu.addHypData.empty() for FLIPLIC");
    return;
  }
#endif
  if (pu.cu->geoFlag)
  {
    CHECKD(pu.numSignalledHyps != 0, "error");
    CHECKD(!pu.addHypData.empty(), "Multi Hyp: !pu.addHypData.empty()");
    return;
  }

  if(!pu.mergeFlag && pu.cu->bcwIdx == BCW_DEFAULT)
  {
    CHECKD(pu.numSignalledHyps != 0, "error");
    CHECKD(!pu.addHypData.empty(), "Multi Hyp: !pu.addHypData.empty()");
    return;
  }

  if (!pu.mergeFlag && pu.cu->affine && pu.cu->imv)
  {
    return;
  }
  if( CU::isIBC( *pu.cu ) )
  {
    CHECKD(pu.numSignalledHyps != 0, "error");
    CHECKD(!pu.addHypData.empty(), "Multi Hyp: !pu.addHypData.empty()");
    return;
  }

#if JVET_AG0098_AMVP_WITH_SBTMVP
  if (pu.amvpSbTmvpFlag)
  {
    return;
  }
#endif

  if (pu.Y().area() <= MULTI_HYP_PRED_RESTRICT_BLOCK_SIZE || std::min(pu.Y().width, pu.Y().height) < MULTI_HYP_PRED_RESTRICT_MIN_WH)
  {
    CHECKD(pu.numSignalledHyps != 0, "error");
    CHECKD(!pu.addHypData.empty(), "Multi Hyp: !pu.addHypData.empty()");
    return;
  }

  const int numMHRef = pu.cs->slice->getNumMultiHypRefPics();
  CHECKD(numMHRef <= 0, "Multi Hyp: numMHRef <= 0");
  const size_t maxNumAddHyps = pu.cs->sps->getMaxNumAddHyps();
  CHECKD(pu.addHypData.size() > maxNumAddHyps, "Multi Hyp: pu.addHypData.size() > maxNumAddHyps");
  CHECKD(pu.addHypData.size() != pu.numAddHyps, "Multi Hyp: pu.addHypData.size() > maxNumAddHyps");
  CHECKD(pu.numAddHyps != 0 && pu.numAddHyps != 1 && pu.numAddHyps != 2, "error");
  CHECKD(pu.numSignalledHyps != 0 && pu.numAddHyps == 0, "error");
  int hypIdx = 0;
  for (int i = pu.numAddHyps - pu.numSignalledHyps; i < pu.addHypData.size(); i++)
  {
    m_binEncoder.encodeBin(1, Ctx::MultiHypothesisFlag(hypIdx));
    if( hypIdx < 1 )
    {
      hypIdx++;
    }
    const MultiHypPredictionData &mhData = pu.addHypData[i];

    m_binEncoder.encodeBin(mhData.isMrg, Ctx::MultiHypothesisFlag(2));
    if (mhData.isMrg)
    {
      const int maxNumGeoCand = pu.cs->sps->getMaxNumGeoCand();
      CHECK(maxNumGeoCand < 2, "Incorrect max number of geo candidates");
      CHECK(mhData.mrgIdx >= maxNumGeoCand, "Incorrect mhData.mrgIdx");
      int numCandminus2 = maxNumGeoCand - 2;
      m_binEncoder.encodeBin(mhData.mrgIdx == 0 ? 0 : 1, Ctx::MergeIdx());
      if (mhData.mrgIdx > 0)
      {
        unary_max_eqprob(mhData.mrgIdx - 1, numCandminus2);
      }
      unary_max_symbol(mhData.weightIdx, Ctx::MHWeight(), Ctx::MHWeight(1), pu.cs->sps->getNumAddHypWeights() - 1);
      continue;
    }
    CHECKD(mhData.refIdx < 0, "Multi Hyp: mhData.refIdx < 0");
    CHECKD(mhData.refIdx >= numMHRef, "Multi Hyp: mhData.refIdx >= numMHRef");
    ref_idx_mh(numMHRef, mhData.refIdx);
    Mv mhMvd = mhData.mvd;
    mvd_coding(pu, mhMvd, pu.cu->imv);
    m_binEncoder.encodeBin(mhData.mvpIdx, Ctx::MVPIdx());
    CHECKD(mhData.weightIdx < 0, "Multi Hyp: mhData.weightIdx < 0");
    CHECKD(mhData.weightIdx >= pu.cs->sps->getNumAddHypWeights(), "Multi Hyp: mhData.weightIdx >= pu.cs->sps->getSpsNext().getNumAddHypWeights()");
    unary_max_symbol(mhData.weightIdx, Ctx::MHWeight(), Ctx::MHWeight(1), pu.cs->sps->getNumAddHypWeights() - 1);
  }

  if( pu.numSignalledHyps < maxNumAddHyps )
  {
    m_binEncoder.encodeBin( 0, Ctx::MultiHypothesisFlag( hypIdx ) );
  }
}

void CABACWriter::ref_idx_mh(const int numRef, const int refIdx)
{
  if (numRef <= 1)
  {
    return;
  }
  m_binEncoder.encodeBin((refIdx > 0), Ctx::MHRefPic());
  if (numRef <= 2 || refIdx == 0)
  {
    return;
  }
  m_binEncoder.encodeBin((refIdx > 1), Ctx::MHRefPic(1));
  if (numRef <= 3 || refIdx == 1)
  {
    return;
  }
  for (int idx = 3; idx < numRef; idx++)
  {
    if (refIdx > idx - 1)
    {
      m_binEncoder.encodeBinEP(1);
    }
    else
    {
      m_binEncoder.encodeBinEP(0);
      break;
    }
  }
}
#endif
void CABACWriter::mvp_flag( const PredictionUnit& pu, RefPicList eRefList )
{
#if AMVP_MERGE_MODE
  if (pu.amvpMergeModeFlag[eRefList])
  {
    return;
  }
  if (pu.amvpMergeModeFlag[1 - eRefList] == true
#if JVET_AE0169_BIPREDICTIVE_IBC
      && !CU::isIBC(*pu.cu)
#endif
  )
  {
    if (pu.mvpIdx[eRefList] < 2)
    {
      {
        m_binEncoder.encodeBin(0, Ctx::MVPIdx());
      }
      m_binEncoder.encodeBinEP(pu.mvpIdx[eRefList]);
    }
    else
    {
      m_binEncoder.encodeBin(1, Ctx::MVPIdx());
    }
    return;
  }
#endif
  m_binEncoder.encodeBin(pu.mvpIdx[eRefList], Ctx::MVPIdx());
  DTRACE( g_trace_ctx, D_SYNTAX, "mvp_flag() value=%d pos=(%d,%d)\n", pu.mvpIdx[eRefList], pu.lumaPos().x, pu.lumaPos().y );
  DTRACE( g_trace_ctx, D_SYNTAX, "mvpIdx(refList:%d)=%d\n", eRefList, pu.mvpIdx[eRefList] );
}

#if JVET_AG0135_AFFINE_CIIP
void CABACWriter::ciipAffineFlag(const PredictionUnit& pu)
{
  if (!pu.cu->slice->isIntra() && pu.cs->sps->getUseCiipAffine() && (pu.cu->slice->getPicHeader()->getMaxNumAffineMergeCand() > 0) &&
#if JVET_AJ0085_SUBBLOCK_MERGE_MODE_EXTENSION
    CU::isAffineAllowed(*pu.cu)
#else
    pu.cu->lumaSize().width >= 8 && pu.cu->lumaSize().height >= 8
#endif
    )
  {
    unsigned ctxId = DeriveCtx::CtxCiipAffineFlag(*pu.cu);
#if JVET_AJ0085_SUBBLOCK_MERGE_MODE_EXTENSION
    if (CU::affineCtxInc(*pu.cu))
    {
      ctxId += 3;
    }
#endif
    m_binEncoder.encodeBin(pu.ciipAffine, Ctx::CiipAffineFlag(ctxId));

    DTRACE( g_trace_ctx, D_SYNTAX, "ciipAffineFlag() pos=(%d,%d) size=%dx%d ciipAffine=%d ctxId=%d\n", pu.lumaPos().x, pu.lumaPos().y, pu.lumaSize().width, pu.lumaSize().height, pu.ciipAffine ? 1 : 0, ctxId );
  }
}
#endif

void CABACWriter::ciip_flag(const PredictionUnit &pu
#if CIIP_EXTENSION || JVET_AG0135_AFFINE_CIIP
                          , bool parseFlag
#endif
)
{
  if (!pu.cs->sps->getUseCiip())
  {
    CHECK(pu.ciipFlag == true, "invalid Ciip SPS");
    return;
  }
  if (pu.cu->skip)
  {
    CHECK(pu.ciipFlag == true, "invalid Ciip and skip");
    return;
  }
#if CIIP_EXTENSION || JVET_AG0135_AFFINE_CIIP
  if (parseFlag)
  {
#endif
  m_binEncoder.encodeBin(pu.ciipFlag, Ctx::CiipFlag());
  DTRACE(g_trace_ctx, D_SYNTAX, "ciip_flag() Ciip=%d pos=(%d,%d) size=%dx%d\n", pu.ciipFlag ? 1 : 0, pu.lumaPos().x,
         pu.lumaPos().y, pu.lumaSize().width, pu.lumaSize().height);
#if CIIP_EXTENSION || JVET_AG0135_AFFINE_CIIP
  }
  else
  {
    CHECK(!pu.ciipFlag, "pu.ciipFlag must be true");
  }
#endif
#if CIIP_EXTENSION && JVET_AG0135_AFFINE_CIIP
  if (pu.ciipFlag)
  {
    ciipAffineFlag( pu );
    if (!pu.ciipAffine)
    {
      m_binEncoder.encodeBin(pu.ciipPDPC, Ctx::CiipFlag(1));
      DTRACE(g_trace_ctx, D_SYNTAX, "ciip_flag() ciip_pdpc_flag=%d pos=(%d,%d) size=%dx%d\n", pu.ciipPDPC ? 1 : 0, pu.lumaPos().x, pu.lumaPos().y, pu.lumaSize().width, pu.lumaSize().height);
    }
  }
#elif CIIP_EXTENSION
  if (pu.ciipFlag)
  {
    m_binEncoder.encodeBin(pu.ciipPDPC, Ctx::CiipFlag(1));
    DTRACE(g_trace_ctx, D_SYNTAX, "ciip_flag() ciip_pdpc_flag=%d pos=(%d,%d) size=%dx%d\n", pu.ciipPDPC ? 1 : 0, pu.lumaPos().x, pu.lumaPos().y, pu.lumaSize().width, pu.lumaSize().height);
  }
#elif JVET_AG0135_AFFINE_CIIP
  if (pu.ciipFlag)
  {
    ciipAffineFlag(pu);
  }
#endif
}

#if GPM_BASE_CHANGE
uint64_t CABACWriter::geo_mode_est(const TempCtx& ctxStart, const int geoMode)
{
  resetBits();
  xWriteTruncBinCode(geoMode, GEO_NUM_PARTITION_MODE);
  return getEstFracBits();
}

uint64_t CABACWriter::geo_mergeIdx_est(const TempCtx& ctxStart, const int candIdx, const int maxNumGeoCand
#if GPM_EXTENSION
  , int isAffine
#endif
)
{
#if GPM_EXTENSION
  getCtx() = isAffine ? SubCtx(Ctx::GpmAffMergeIdx, ctxStart) : SubCtx(Ctx::GpmMergeIdx, ctxStart);
#else
  getCtx() = SubCtx(Ctx::GpmMergeIdx, ctxStart);
#endif

  resetBits();

  int numCandminus2 = maxNumGeoCand - 2;
#if GPM_EXTENSION
  if (numCandminus2 < 0)
  {
    return 0;
  }
#endif

#if GPM_EXTENSION
  CtxSet mrgIdxCtxSet = isAffine ? Ctx::GpmAffMergeIdx : Ctx::GpmMergeIdx;
#else
  CtxSet mrgIdxCtxSet = Ctx::GpmMergeIdx;
#endif

  unsigned int uiUnaryIdx = 0;
  for (; uiUnaryIdx < numCandminus2 + 1; ++uiUnaryIdx)
  {
    unsigned int uiSymbol = (candIdx == uiUnaryIdx ? 0 : 1);

    m_binEncoder.encodeBin(uiSymbol, mrgIdxCtxSet((uiUnaryIdx > GPM_LAST_MERGE_IDX_CABAC - 1 ? GPM_LAST_MERGE_IDX_CABAC - 1 : uiUnaryIdx)));

    if (uiSymbol == 0)
    {
      break;
    }
  }

  return getEstFracBits();
}

#if GPM_EXTENSION
uint64_t CABACWriter::geo_intraFlag_est(const TempCtx& ctxStart, const int flag)
{
  getCtx() = SubCtx(Ctx::GPMIntraFlag, ctxStart);
  resetBits();

  m_binEncoder.encodeBin(flag, Ctx::GPMIntraFlag());

  return getEstFracBits();
}
uint64_t CABACWriter::geo_intraIdx_est(const int intraIdx)
{
  resetBits();
  unary_max_eqprob(intraIdx, GEO_MAX_NUM_INTRA_CANDS - 1);
  return getEstFracBits();
}
#endif

#if GPM_EXTENSION
uint64_t  CABACWriter::geo_mmvdFlag_est(const TempCtx& ctxStart, const int flag)
{
  getCtx() = SubCtx(Ctx::GeoMmvdFlag, ctxStart);
  resetBits();

  m_binEncoder.encodeBin(flag, Ctx::GeoMmvdFlag());

  return getEstFracBits();
}
uint64_t CABACWriter::geo_mmvdIdx_est(const TempCtx& ctxStart, const int geoMMVDIdx, const bool extMMVD)
{
  getCtx() = SubCtx(Ctx::GeoMmvdStepMvpIdx, ctxStart);
  resetBits();

  CHECKD(geoMMVDIdx >= (extMMVD ? GPM_EXT_MMVD_MAX_REFINE_NUM : GPM_MMVD_MAX_REFINE_NUM), "invalid GPM MMVD index exist");
  int step = (extMMVD ? (geoMMVDIdx >> 3) : (geoMMVDIdx >> 2));
  int direction = (extMMVD ? (geoMMVDIdx - (step << 3)) : (geoMMVDIdx - (step << 2)));

  int mmvdStepToIdx[GPM_EXT_MMVD_REFINE_STEP] = { 5, 0, 1, 2, 3, 4, 6, 7, 8 };
  step = mmvdStepToIdx[step];

  int numStepCandMinus1 = (extMMVD ? GPM_EXT_MMVD_REFINE_STEP : GPM_MMVD_REFINE_STEP) - 1;
  if (numStepCandMinus1 > 0)
  {
    if (step == 0)
    {
      m_binEncoder.encodeBin(0, Ctx::GeoMmvdStepMvpIdx());
    }
    else
    {
      m_binEncoder.encodeBin(1, Ctx::GeoMmvdStepMvpIdx());
      for (unsigned idx = 1; idx < numStepCandMinus1; idx++)
      {
        m_binEncoder.encodeBinEP(step == idx ? 0 : 1);
        if (step == idx)
        {
          break;
        }
      }
    }
  }
  int maxMMVDDir = (extMMVD ? GPM_EXT_MMVD_REFINE_DIRECTION : GPM_MMVD_REFINE_DIRECTION);
  m_binEncoder.encodeBinsEP(direction, maxMMVDDir > 4 ? 3 : 2);
  return getEstFracBits();
}
#endif

#if GPM_EXTENSION
uint64_t CABACWriter::geo_affFlag_est(const TempCtx& ctxStart, const int flag, int ctxOffset)
{
  getCtx() = SubCtx(Ctx::AffineFlag, ctxStart);
  resetBits();

  m_binEncoder.encodeBin(flag, Ctx::AffineFlag(ctxOffset));

  return getEstFracBits();
}
#endif
#endif

//================================================================================
//  clause 7.3.8.8
//--------------------------------------------------------------------------------
//    void  transform_tree      ( cs, area, cuCtx, chromaCbfs )
//    bool  split_transform_flag( split, depth )
//    bool  cbf_comp            ( cbf, area, depth )
//================================================================================
void CABACWriter::transform_tree( const CodingStructure& cs, Partitioner& partitioner, CUCtx& cuCtx,                         const PartSplit ispType, const int subTuIdx 
#if JVET_AE0102_LFNST_CTX
  , const bool codeTuCoeff
#endif
)
{
  const UnitArea&       area = partitioner.currArea();
  int             subTuCounter = subTuIdx;
  const TransformUnit  &tu           = *cs.getTU(area.block(partitioner.chType).pos(), partitioner.chType, subTuIdx);
  const CodingUnit&     cu = *tu.cu;
  const unsigned        trDepth = partitioner.currTrDepth;
  const bool            split = (tu.depth > trDepth);

  // split_transform_flag
  if( partitioner.canSplit( TU_MAX_TR_SPLIT, cs 
#if JVET_AI0087_BTCUS_RESTRICTION
    , false, false
#endif
  ) )
  {
    CHECK( !split, "transform split implied" );
  }
  else if( cu.sbtInfo && partitioner.canSplit( PartSplit( cu.getSbtTuSplit() ), cs 
#if JVET_AI0087_BTCUS_RESTRICTION
    , false, false
#endif
  ) )
  {
    CHECK( !split, "transform split implied - sbt" );
  }
  else
  {
    CHECK(split, "transform split not allowed with QTBT");
  }

  if( split )
  {
    if( partitioner.canSplit( TU_MAX_TR_SPLIT, cs 
#if JVET_AI0087_BTCUS_RESTRICTION
      , false, false
#endif
    ) )
    {
#if ENABLE_TRACING
      const CompArea &tuArea = partitioner.currArea().block(partitioner.chType);
      DTRACE( g_trace_ctx, D_SYNTAX, "transform_tree() maxTrSplit chType=%d pos=(%d,%d) size=%dx%d\n", partitioner.chType, tuArea.x, tuArea.y, tuArea.width, tuArea.height );

#endif
      partitioner.splitCurrArea( TU_MAX_TR_SPLIT, cs );
    }
    else if( cu.sbtInfo && partitioner.canSplit( PartSplit( cu.getSbtTuSplit() ), cs 
#if JVET_AI0087_BTCUS_RESTRICTION
      , false, false
#endif
    ) )
    {
      partitioner.splitCurrArea( PartSplit( cu.getSbtTuSplit() ), cs );
    }
    else
    {
      THROW( "Implicit TU split not available" );
    }

    do
    {
      transform_tree( cs, partitioner, cuCtx,                ispType, subTuCounter );
      subTuCounter += subTuCounter != -1 ? 1 : 0;
    } while( partitioner.nextPart( cs ) );

    partitioner.exitCurrSplit();
  }
  else
  {
    DTRACE(g_trace_ctx, D_SYNTAX, "transform_unit() pos=(%d,%d) size=%dx%d depth=%d trDepth=%d\n",
           tu.block(tu.chType).x, tu.block(tu.chType).y, tu.block(tu.chType).width, tu.block(tu.chType).height,
           cu.depth, partitioner.currTrDepth);

    transform_unit( tu, cuCtx, partitioner, subTuCounter);
  }
}

void CABACWriter::cbf_comp(bool cbf, const CompArea &area, unsigned depth, const bool prevCbf, const BdpcmMode bdpcmMode)
{
  unsigned  ctxId = DeriveCtx::CtxQtCbf(area.compID, prevCbf);
  const CtxSet&   ctxSet  = Ctx::QtCbf[ area.compID ];

  if (bdpcmMode != BdpcmMode::NONE)
  {
    ctxId = area.compID == COMPONENT_Cr ? 2 : 1;
  }

  m_binEncoder.encodeBin(cbf ? 1 : 0, ctxSet(ctxId));

  DTRACE(g_trace_ctx, D_SYNTAX, "cbf_comp() etype=%d pos=(%d,%d) ctx=%d cbf=%d\n", area.compID, area.x, area.y, ctxId,
         cbf ? 1 : 0);
}

//================================================================================
//  clause 7.3.8.9
//--------------------------------------------------------------------------------
//================================================================================
void CABACWriter::mvd_coding(const PredictionUnit& pu, Mv mvd, int amvr
#if JVET_AA0070_RRIBC
                           , const int rribc_flip_type
#endif
)
{
  if (CU::isIBC(*pu.cu))
  {
    mvd.changeIbcPrecInternal2Amvr(amvr);
  }
  else if (pu.cu->affine)
  {
    mvd.changeAffinePrecInternal2Amvr(amvr);
  }
  else
  {
    mvd.changeTransPrecInternal2Amvr(amvr);
  }
  const int horMvd = mvd.getHor();
  const int verMvd = mvd.getVer();
  const unsigned int horAbs = std::abs(horMvd);
  const unsigned int verAbs = std::abs(verMvd);
  
  // abs_mvd_greater0_flag[ 0 | 1 ]
#if JVET_AA0070_RRIBC
  if (rribc_flip_type != 2)
  {
    m_binEncoder.encodeBin((horAbs > 0), Ctx::Mvd());
  }
  if (rribc_flip_type != 1)
  {
    m_binEncoder.encodeBin((verAbs > 0), Ctx::Mvd());
  }
#else
  m_binEncoder.encodeBin((horAbs > 0), Ctx::Mvd());
  m_binEncoder.encodeBin((verAbs > 0), Ctx::Mvd());
#endif

  // abs_mvd_greater1_flag[ 0 | 1 ]
  if( horAbs > 0 )
  {
    m_binEncoder.encodeBin((horAbs > 1), Ctx::Mvd(1));
  }
  if( verAbs > 0 )
  {
    m_binEncoder.encodeBin((verAbs > 1), Ctx::Mvd(1));
  }

  // abs_mvd_minus2[ 0 | 1 ] and mvd_sign_flag[ 0 | 1 ]
  if( horAbs > 0 )
  {
    if( horAbs > 1 )
    {
      m_binEncoder.encodeRemAbsEP(horAbs - 2, 1, 0, MV_BITS - 1);
    }
    m_binEncoder.encodeBinEP((horMvd < 0));
  }
  if( verAbs > 0 )
  {
    if( verAbs > 1 )
    {
      m_binEncoder.encodeRemAbsEP(verAbs - 2, 1, 0, MV_BITS - 1);
    }
    m_binEncoder.encodeBinEP((verMvd < 0));
  }
}


#if JVET_Z0131_IBC_BVD_BINARIZATION || JVET_AC0104_IBC_BVD_PREDICTION
void CABACWriter::bvdCoding( Mv mvd, int amvr
#if JVET_AC0104_IBC_BVD_PREDICTION
                           , const bool useBvdPred
#endif
#if JVET_AA0070_RRIBC
                           , const int rribcFlipType
#endif
)
{
  mvd.changeIbcPrecInternal2Amvr(amvr);

  int       horMvd = mvd.getHor();
  int       verMvd = mvd.getVer();

  unsigned  horAbs  = unsigned( horMvd < 0 ? -horMvd : horMvd );
  unsigned  verAbs  = unsigned( verMvd < 0 ? -verMvd : verMvd );

#if JVET_AA0070_RRIBC
  if (rribcFlipType != 2)
  {
    m_binEncoder.encodeBin((horAbs > 0), Ctx::Bvd(HOR_BVD_CTX_OFFSET));
  }
  if (rribcFlipType != 1)
  {
    m_binEncoder.encodeBin((verAbs > 0), Ctx::Bvd(VER_BVD_CTX_OFFSET));
  }
#else
  m_binEncoder.encodeBin((horAbs > 0), Ctx::Bvd(HOR_BVD_CTX_OFFSET));
  m_binEncoder.encodeBin((verAbs > 0), Ctx::Bvd(VER_BVD_CTX_OFFSET));
#endif

#if JVET_AC0104_IBC_BVD_PREDICTION
  if (useBvdPred)
  {
    if (horAbs)
    {
      xWriteBvdContextPrefix(horAbs - 1, NUM_HOR_BVD_CTX, HOR_BVD_CTX_OFFSET, BVD_CODING_GOLOMB_ORDER);
    }
    if (verAbs)
    {
      xWriteBvdContextPrefix(verAbs - 1, NUM_VER_BVD_CTX, VER_BVD_CTX_OFFSET, BVD_CODING_GOLOMB_ORDER);
    }
  }
  else
  {
#endif
  if (horAbs > 0)
  {
    xWriteBvdContext(horAbs - 1, NUM_HOR_BVD_CTX, HOR_BVD_CTX_OFFSET, BVD_CODING_GOLOMB_ORDER);
    m_binEncoder.encodeBinEP((horMvd < 0));
  }
  if (verAbs > 0)
  {
    xWriteBvdContext(verAbs - 1, NUM_VER_BVD_CTX, VER_BVD_CTX_OFFSET, BVD_CODING_GOLOMB_ORDER);
    m_binEncoder.encodeBinEP((verMvd < 0));
  }
#if JVET_AC0104_IBC_BVD_PREDICTION
  }
#endif
}

void CABACWriter::xWriteBvdContext( unsigned uiSymbol, unsigned ctxT, int offset, int param )
{
  unsigned bins = 0;
  unsigned numBins = 0;
  while (uiSymbol >= (unsigned)(1 << param))
  {
    bins <<= 1;
    bins++;
    numBins++;
    uiSymbol -= 1 << param;
    param++;
  }

  bins <<= 1;
  numBins++;

  unsigned temp = 0;
  unsigned bitCount = 0;
  for (int i = numBins-1; i >=0 ; i--)
  {
    temp = bins>>i;
    if (bitCount >= ctxT)
    {
      m_binEncoder.encodeBinEP(temp);
    }
    else
    {
      m_binEncoder.encodeBin(temp, Ctx::Bvd(offset + bitCount + 1));
    }
    bins -= (temp << i);
    bitCount++;
  }
  m_binEncoder.encodeBinsEP(uiSymbol, param);
}
#endif

#if JVET_AC0104_IBC_BVD_PREDICTION
void CABACWriter::bvdCodingRemainder( const Mv& rMvd, const MvdSuffixInfo& si, int8_t imv )
{
  int horAbs = rMvd.getAbsHor();
  int verAbs = rMvd.getAbsVer();

  const unsigned int horOffsetPrediction = si.horOffsetPrediction;
  const unsigned int verOffsetPrediction = si.verOffsetPrediction;

  const int horParam = si.horPrefix;
  const int verParam = si.verPrefix;

  if (horParam >= 0 || verParam >= 0)
  {
    const int iHorMSBins = si.horOffsetPredictionNumBins;
    const int iVerMSBins = si.verOffsetPredictionNumBins;

    if (horParam >= 0)
    {
      for (int i = iHorMSBins - 1; i >= 0; --i)
      {
        const int          bin          = (horOffsetPrediction >> i) & 1;
        const int          prev2Bin     = (i + 1 > iHorMSBins - 1) ? -1 :
                                                                     (i + 1 == iHorMSBins - 1) ? si.horSignHypMatch :
                                                                      /*otherwise*/              (horOffsetPrediction>> (i + 2)) & 1;
        const int          prevBin      = (i == iHorMSBins - 1) ? si.horSignHypMatch : ((horOffsetPrediction >> (i+1)) & 1);
        const int          imvShift     = Mv::getImvPrecShift(imv
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                                                            , si.isFracBvEnabled
#endif
        );
        const int          iCtxIdx      = DeriveCtx::CtxSmBvdBin(prev2Bin, prevBin, true, i + imvShift);
        const unsigned int ctx          = Ctx::MvsdIdxBVDMSB(iCtxIdx);

        m_binEncoder.encodeBin((0 == bin) ? 1 : 0, ctx);
      }

      xWriteBvdContextSuffix(horAbs - 1, BVD_CODING_GOLOMB_ORDER, horParam, iHorMSBins );
    }
    if (verParam >= 0)
    {
      for (int i = iVerMSBins - 1; i >= 0; --i)
      {
        const int          bin      = (verOffsetPrediction >> i) & 1;
        const int          prev2Bin = (i + 1 > iVerMSBins - 1) ? -1 :
                                                                 (i + 1 == iVerMSBins - 1) ? si.verSignHypMatch :
                                                                 /*otherwise*/               (verOffsetPrediction>> (i + 2)) & 1;
        const int          prevBin  = (i == iVerMSBins - 1) ? si.verSignHypMatch : ((verOffsetPrediction>>(i+1)) & 1);
        const int          imvShift = Mv::getImvPrecShift(imv
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                                                        , si.isFracBvEnabled
#endif
        );
        const int          iCtxIdx  = DeriveCtx::CtxSmBvdBin(prev2Bin, prevBin, false, i + imvShift);
        const unsigned int ctx      = Ctx::MvsdIdxBVDMSB(iCtxIdx);

        m_binEncoder.encodeBin((0 == bin) ? 1 : 0, ctx);
      }

      xWriteBvdContextSuffix(verAbs - 1, BVD_CODING_GOLOMB_ORDER, verParam, iVerMSBins);
    }
  }
  else
  {
    if (horAbs != 0)
    {
      xWriteBvdContextSuffix(horAbs - 1, BVD_CODING_GOLOMB_ORDER, horParam, 0 );
    }
    if (verAbs != 0)
    {
      xWriteBvdContextSuffix(verAbs - 1, BVD_CODING_GOLOMB_ORDER, verParam, 0 );
    }
  }
}

unsigned CABACWriter::xWriteBvdContextPrefix( unsigned uiSymbol, unsigned ctxT, int offset, int param )
{
  unsigned bins = 0;
  unsigned numBins = 0;
  while (uiSymbol >= (unsigned)(1 << param))
  {
    bins <<= 1;
    bins++;
    numBins++;
    uiSymbol -= 1 << param;
    param++;
  }

  bins <<= 1;
  numBins++;

  unsigned temp = 0;
  unsigned bitCount = 0;
  for (int i = numBins - 1; i >= 0; i--)
  {
    temp = bins >> i;
    if (bitCount >= ctxT)
    {
      m_binEncoder.encodeBinEP(temp);
    }
    else
    {
      m_binEncoder.encodeBin(temp, Ctx::Bvd(offset + bitCount + 1));
    }
    bins -= (temp << i);
    bitCount++;
  }
  return numBins - 1; // less by 1 as compared to what xReadBvdContextPrefix() returns
}

void CABACWriter::xWriteBvdContextSuffix( unsigned uiSymbol, int param, int paramUpdated, int numSkipMSB )
{
  unsigned numBins = 0;
  while (uiSymbol >= (unsigned) (1 << param))
  {
    numBins++;
    uiSymbol -= 1 << param;
    param++;
  }
  numBins++;
  paramUpdated++;

  CHECK(paramUpdated != numBins, "Enc side prefix bits check error");

  if (0 != numSkipMSB)
  {
    CHECK(paramUpdated == 0, "paramUpdated = 0");
    paramUpdated-= numSkipMSB;
    unsigned skipMask = ( 1 << (paramUpdated + numSkipMSB)) -1 - ((1 << (paramUpdated)) - 1);
    uiSymbol &= ~skipMask;
    CHECK(uiSymbol >= (1 << paramUpdated), "uiSymbol >= (1<<paramUpdated)");
  }

  if (paramUpdated > 0)
  {
    CHECK(uiSymbol >= (1 << (paramUpdated+1)), "uiSymbol >= (1<<paramUpdated)");
    m_binEncoder.encodeBinsEP(uiSymbol, paramUpdated);
  }
}
#endif

#if JVET_AC0104_IBC_BVD_PREDICTION
void CABACWriter::mvsdIdxFunc(const PredictionUnit &pu, RefPicList eRefList)
{

#if JVET_AC0104_IBC_BVD_PREDICTION
  if (CU::isIBC(*pu.cu) && !pu.isBvdPredApplicable())
  {
    return;
  }
#endif

  if (pu.cu->cs->picHeader->getMvdL1ZeroFlag() && eRefList == REF_PIC_LIST_1 && pu.interDir == 3)
  {
    return;
  }
  if (pu.cu->smvdMode && eRefList == REF_PIC_LIST_1)
  {
    return;
  }

  Mv  trMv  = Mv(pu.mvd[eRefList].getAbsHor(), pu.mvd[eRefList].getAbsVer());
  int Thres = THRES_TRANS;

  int mvsdIdx = pu.mvsdIdx[eRefList];

  if (trMv != Mv(0, 0))
  {
    CHECK(mvsdIdx == -1, "mvsdIdx == -1 for transMv");
  }

#if JVET_AC0104_IBC_BVD_PREDICTION
  if (CU::isIBC(*pu.cu))
  {
    Mv mvd = pu.mvd[eRefList];
    mvd.changeIbcPrecInternal2Amvr(pu.cu->imv);

    MvdSuffixInfo si = pu.bvdSuffixInfo;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    si.isFracBvEnabled = pu.cs->sps->getIBCFracFlag();
#endif
    si.initPrefixes(mvd, pu.cu->imv, false);
    if (si.horPrefix >= 0)
    {
      CHECK(si.horOffsetPredictionNumBins != pu.bvdSuffixInfo.horOffsetPredictionNumBins, "mismatch in RDO and writing");
      CHECK(si.horPrefix != pu.bvdSuffixInfo.horPrefix, "mismatch in RDO and writing");
    }
    if (si.verPrefix >= 0)
    {
      CHECK(si.verPrefix != pu.bvdSuffixInfo.verPrefix, "mismatch in RDO and writing");
      CHECK(si.verOffsetPredictionNumBins != pu.bvdSuffixInfo.verOffsetPredictionNumBins, "mismatch in RDO and writing");
    }

    int horPrefix = si.horPrefix;
    int verPrefix = si.verPrefix;

    si.horSignHypMatch = -1;
    si.verSignHypMatch = -1;

    if (horPrefix < 0 && verPrefix < 0)
    {
      return;
    }
    Mv trMv = Mv(horPrefix < 0 ? 0 : MvdSuffixInfo::xGetGolombGroupMinValue(horPrefix),
                 verPrefix < 0 ? 0 : MvdSuffixInfo::xGetGolombGroupMinValue(verPrefix));
    trMv.changeTransPrecAmvr2Internal(pu.cu->imv);
    if (pu.mvd[eRefList].getHor())
    {
      if (pu.bvdSuffixInfo.horEncodeSignInEP)
      {
        unsigned bin = pu.mvd[eRefList].getHor() < 0 ? 1 : 0;
        m_binEncoder.encodeBinEP(bin);
      }
      else
      {
        uint8_t ctxId = (trMv.getHor() <= Thres) ? 0 : 1;
        int     bin   = mvsdIdx & 1;

        m_binEncoder.encodeBin(bin, Ctx::MvsdIdx(ctxId));


        si.horSignHypMatch = 0 == bin;
        mvsdIdx >>= 1;
      }
    } // if (pu.mvd[eRefList].getHor())

    if (pu.mvd[eRefList].getVer())
    {
      if (pu.bvdSuffixInfo.verEncodeSignInEP)
      {
        unsigned bin = pu.mvd[eRefList].getVer() < 0 ? 1 : 0;
        m_binEncoder.encodeBinEP(bin);
      }
      else
      {
        uint8_t ctxId = (trMv.getVer() <= Thres) ? 0 : 1;
        int     bin   = mvsdIdx & 1;

        m_binEncoder.encodeBin(bin, Ctx::MvsdIdx(ctxId));


        si.verSignHypMatch = 0 == bin;
        mvsdIdx >>= 1;
      }
    } // if (pu.mvd[eRefList].getVer())
    bvdCodingRemainder(mvd, si, pu.cu->imv );
    return;
  }
#endif


}
#endif

//================================================================================
//  clause 7.3.8.10
//--------------------------------------------------------------------------------
//    void  transform_unit      ( tu, cuCtx, chromaCbfs )
//    void  cu_qp_delta         ( cu )
//    void  cu_chroma_qp_offset ( cu )
//================================================================================
void CABACWriter::transform_unit( const TransformUnit& tu, CUCtx& cuCtx, Partitioner& partitioner, const int subTuCounter
#if JVET_AE0102_LFNST_CTX
  , const bool codeTuCoeff
#endif
)
{
  const CodingUnit&       cu = *tu.cu;
  const UnitArea&         area = partitioner.currArea();
  const unsigned          trDepth = partitioner.currTrDepth;
  ChromaCbfs              chromaCbfs;
#if JVET_AE0102_LFNST_CTX
  if (codeTuCoeff == false)
  {
#endif
  CHECK(tu.depth != trDepth, " transform unit should be not be futher partitioned");

  // cbf_cb & cbf_cr
  if (isChromaEnabled(area.chromaFormat))
  {
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if (area.blocks[COMPONENT_Cb].valid() && (!CS::isDualITree(*tu.cs) || partitioner.chType == ChannelType::CHROMA))
#else
    if (area.blocks[COMPONENT_Cb].valid() && (!cu.isSepTree() || partitioner.chType == ChannelType::CHROMA) )
#endif
    {
      unsigned cbfDepth = trDepth;
      chromaCbfs.Cb     = TU::getCbfAtDepth(tu, COMPONENT_Cb, trDepth);
      if (!(cu.sbtInfo && tu.noResidual))
      {
        cbf_comp(chromaCbfs.Cb, area.blocks[COMPONENT_Cb], cbfDepth, false, cu.getBdpcmMode(COMPONENT_Cb));
      }

      chromaCbfs.Cr = TU::getCbfAtDepth(tu, COMPONENT_Cr, trDepth);
      if (!(cu.sbtInfo && tu.noResidual))
      {
        cbf_comp(chromaCbfs.Cr, area.blocks[COMPONENT_Cr], cbfDepth, chromaCbfs.Cb,cu.getBdpcmMode(COMPONENT_Cr));
      }
    }
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    else if (CS::isDualITree(*tu.cs))
#else
    else if (cu.isSepTree())
#endif
    {
      chromaCbfs = ChromaCbfs(false);
    }
  }
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  else if (CS::isDualITree(*tu.cs))
#else
  else if (cu.isSepTree())
#endif
  {
    chromaCbfs = ChromaCbfs(false);
  }

  if (!isChroma(partitioner.chType))
  {
    if (!CU::isIntra(cu) && trDepth == 0 && !chromaCbfs.sigChroma(area.chromaFormat))
    {
      CHECK(!TU::getCbfAtDepth(tu, COMPONENT_Y, trDepth), "Luma cbf must be true for inter units with no chroma coeffs");
    }
    else if (cu.sbtInfo && tu.noResidual)
    {
      CHECK(TU::getCbfAtDepth(tu, COMPONENT_Y, trDepth), "Luma cbf must be false for inter sbt no-residual tu");
    }
    else if (cu.sbtInfo && !chromaCbfs.sigChroma(area.chromaFormat))
    {
      assert(!tu.noResidual);
      CHECK(!TU::getCbfAtDepth(tu, COMPONENT_Y, trDepth), "Luma cbf must be true for inter sbt residual tu");
    }
    else
    {
      bool lumaCbfIsInferredACT =
        (cu.colorTransform && CU::isIntra(cu) && trDepth == 0 && !chromaCbfs.sigChroma(area.chromaFormat));
      CHECK(lumaCbfIsInferredACT && !TU::getCbfAtDepth(tu, COMPONENT_Y, trDepth), "adaptive color transform cannot have all zero coefficients");
      bool lastCbfIsInferred    = lumaCbfIsInferredACT; // ISP and ACT are mutually exclusive
      bool previousCbf          = false;
      if (!lastCbfIsInferred)
      {
        cbf_comp(TU::getCbfAtDepth(tu, COMPONENT_Y, trDepth), tu.Y(), trDepth, previousCbf, cu.getBdpcmMode(COMPONENT_Y));
      }
    }
  }
  bool        lumaOnly  = !isChromaEnabled(cu.chromaFormat) || !tu.blocks[COMPONENT_Cb].valid();
  bool        cbf[3]    = { TU::getCbf( tu, COMPONENT_Y ), chromaCbfs.Cb, chromaCbfs.Cr };
  bool        cbfLuma   = ( cbf[ COMPONENT_Y ] != 0 );
  bool        cbfChroma = false;

  if( !lumaOnly )
  {
    if( tu.blocks[COMPONENT_Cb].valid() )
    {
      cbf   [ COMPONENT_Cb  ] = TU::getCbf( tu, COMPONENT_Cb );
      cbf   [ COMPONENT_Cr  ] = TU::getCbf( tu, COMPONENT_Cr );
    }
    cbfChroma = ( cbf[ COMPONENT_Cb ] || cbf[ COMPONENT_Cr ] );
  }

#if TU_256
  if( ( cu.lwidth() > MAX_TB_SIZEY || cu.lheight() > MAX_TB_SIZEY || cbfLuma || cbfChroma ) &&
#else
  if( ( cu.lwidth() > 64 || cu.lheight() > 64 || cbfLuma || cbfChroma ) &&
#endif
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    (!CS::isDualITree(*tu.cs) || isLuma(tu.chType)))
#else
    (!tu.cu->isSepTree() || isLuma(tu.chType)) )
#endif
  {
    if( cu.cs->pps->getUseDQP() && !cuCtx.isDQPCoded )
    {
      cu_qp_delta(cu, cuCtx.qp, cu.qp);
      cuCtx.qp = cu.qp;
      cuCtx.isDQPCoded = true;
    }
  }

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if (!CS::isDualITree(*tu.cs) || isChroma(tu.chType))   // !DUAL_TREE_LUMA
#else
  if (!cu.isSepTree() || isChroma(tu.chType))   // !DUAL_TREE_LUMA
#endif
  {
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    SizeType channelWidth = !CS::isDualITree(*tu.cs) ? cu.lwidth() : cu.chromaSize().width;
    SizeType channelHeight = !CS::isDualITree(*tu.cs) ? cu.lheight() : cu.chromaSize().height;
#else
    SizeType channelWidth = !cu.isSepTree() ? cu.lwidth() : cu.chromaSize().width;
    SizeType channelHeight = !cu.isSepTree() ? cu.lheight() : cu.chromaSize().height;
#endif

#if TU_256
    if (cu.cs->slice->getUseChromaQpAdj() && (channelWidth > MAX_TB_SIZEY || channelHeight > MAX_TB_SIZEY || cbfChroma) && !cuCtx.isChromaQpAdjCoded)
#else
    if (cu.cs->slice->getUseChromaQpAdj() && (channelWidth > 64 || channelHeight > 64 || cbfChroma) && !cuCtx.isChromaQpAdjCoded)
#endif
    {
      cu_chroma_qp_offset(cu);
      cuCtx.isChromaQpAdjCoded = true;
    }
  }
#if INTER_CCCM
  if (!lumaOnly)
  {
    interCccm(tu);
  }
#endif
  if( !lumaOnly )
  {
    joint_cb_cr( tu, ( cbf[COMPONENT_Cb] ? 2 : 0 ) + ( cbf[COMPONENT_Cr] ? 1 : 0 ) );
  }
#if JVET_AE0102_LFNST_CTX
  }
#endif
#if JVET_AE0102_LFNST_CTX
  if (TU::getCbf(tu, COMPONENT_Y) != 0)
#else
  if (cbfLuma)
#endif
  {
    residual_coding(tu, COMPONENT_Y, &cuCtx
#if JVET_AE0102_LFNST_CTX
      , codeTuCoeff
#endif    
    );
  }
#if JVET_AE0102_LFNST_CTX
  if (!(cu.chromaFormat == ChromaFormat::_400 || !tu.blocks[COMPONENT_Cb].valid()))
#else
  if (!lumaOnly)
#endif
  {
    for (ComponentID compID = COMPONENT_Cb; compID <= COMPONENT_Cr; compID = ComponentID(compID + 1))
    {
#if JVET_AE0102_LFNST_CTX
      if (TU::getCbf(tu, compID))
#else
      if (cbf[compID])
#endif
      {
        residual_coding(tu, compID, &cuCtx
#if JVET_AE0102_LFNST_CTX
          , codeTuCoeff
#endif          
        );
      }
    }
  }

  DTRACE_COND((isEncoding()), g_trace_ctx, D_DQP, "x=%d, y=%d, d=%d, qpAdj=%d\n", cu.block(cu.chType).lumaPos().x,
              cu.block(cu.chType).lumaPos().y, cu.qtDepth, cu.chromaQpAdj);
}

void CABACWriter::cu_qp_delta( const CodingUnit& cu, int predQP, const int8_t qp )
{
  CHECK(!( predQP != std::numeric_limits<int>::max()), "Unspecified error");
  int       DQp         = qp - predQP;
  int       qpBdOffsetY = cu.cs->sps->getQpBDOffset(ChannelType::LUMA);
  DQp                   = ( DQp + (MAX_QP + 1) + (MAX_QP + 1) / 2 + qpBdOffsetY + (qpBdOffsetY / 2)) % ((MAX_QP + 1) + qpBdOffsetY) - (MAX_QP + 1) / 2 - (qpBdOffsetY / 2);
  unsigned  absDQP      = unsigned( DQp < 0 ? -DQp : DQp );
  unsigned  unaryDQP    = std::min<unsigned>( absDQP, CU_DQP_TU_CMAX );

  unary_max_symbol( unaryDQP, Ctx::DeltaQP(), Ctx::DeltaQP(1), CU_DQP_TU_CMAX );
  if( absDQP >= CU_DQP_TU_CMAX )
  {
    exp_golomb_eqprob( absDQP - CU_DQP_TU_CMAX, CU_DQP_EG_k );
  }
  if( absDQP > 0 )
  {
    m_binEncoder.encodeBinEP(DQp < 0);
  }

  DTRACE_COND((isEncoding()), g_trace_ctx, D_DQP, "x=%d, y=%d, d=%d, pred_qp=%d, DQp=%d, qp=%d\n",
              cu.block(cu.chType).lumaPos().x, cu.block(cu.chType).lumaPos().y, cu.qtDepth, predQP, DQp, qp);
}


void CABACWriter::cu_chroma_qp_offset( const CodingUnit& cu )
{
  // cu_chroma_qp_offset_flag
  unsigned qpAdj = cu.chromaQpAdj;
  if( qpAdj == 0 )
  {
    m_binEncoder.encodeBin(0, Ctx::ChromaQpAdjFlag());
  }
  else
  {
    m_binEncoder.encodeBin(1, Ctx::ChromaQpAdjFlag());
    int length = cu.cs->pps->getChromaQpOffsetListLen();
    if( length > 1 )
    {
      unary_max_symbol( qpAdj-1, Ctx::ChromaQpAdjIdc(), Ctx::ChromaQpAdjIdc(), length-1 );
    }
  }
}

//================================================================================
//  clause 7.3.8.11
//--------------------------------------------------------------------------------
//    void        residual_coding         ( tu, compID )
//    void        transform_skip_flag     ( tu, compID )
//    void        last_sig_coeff          ( coeffCtx )
//    void        residual_coding_subblock( coeffCtx )
//================================================================================

void CABACWriter::joint_cb_cr( const TransformUnit& tu, const int cbfMask )
{
  if ( !tu.cu->slice->getSPS()->getJointCbCrEnabledFlag() )
  {
    return;
  }

  CHECK( tu.jointCbCr && tu.jointCbCr != cbfMask, "wrong value of jointCbCr (" << (int)tu.jointCbCr << " vs " << (int)cbfMask << ")" );
  if ((CU::isIntra(*tu.cu) && cbfMask != 0) || cbfMask == CBF_MASK_CBCR)
  {
    m_binEncoder.encodeBin(tu.jointCbCr ? 1 : 0, Ctx::JointCbCrFlag(cbfMask - 1));
  }
}

void CABACWriter::residual_coding( const TransformUnit& tu, ComponentID compID, CUCtx* cuCtx 
#if JVET_AE0102_LFNST_CTX  
  , const bool codeTuCoeff
#endif 
)
{
  const CodingUnit& cu = *tu.cu;
#if JVET_AE0102_LFNST_CTX
  DTRACE(g_trace_ctx, D_SYNTAX, "residual_coding() codeTuCoeff=%d etype=%d pos=(%d,%d) size=%dx%d predMode=%d\n", codeTuCoeff, tu.blocks[compID].compID, tu.blocks[compID].x, tu.blocks[compID].y, tu.blocks[compID].width, tu.blocks[compID].height, cu.predMode);
#else
  DTRACE(g_trace_ctx, D_SYNTAX, "residual_coding() etype=%d pos=(%d,%d) size=%dx%d predMode=%d\n", tu.blocks[compID].compID, tu.blocks[compID].x, tu.blocks[compID].y, tu.blocks[compID].width, tu.blocks[compID].height, cu.predMode);
#endif
  if( compID == COMPONENT_Cr && tu.jointCbCr == 3 )
  {
    return;
  }

#if JVET_AE0102_LFNST_CTX
  if (codeTuCoeff == false)
  {
#endif
  ts_flag            ( tu, compID );
#if JVET_AE0102_LFNST_CTX
  }
#endif
  if (tu.mtsIdx[compID] == MtsType::SKIP && !tu.cs->slice->getTSResidualCodingDisabledFlag())
  {
#if JVET_AE0102_LFNST_CTX
    if (!isEncoding())
    {
#endif
    residual_codingTS( tu, compID );
#if JVET_AE0102_LFNST_CTX
    }
    else
    {
      if (codeTuCoeff == true)
      {
        residual_codingTS(tu, compID);
      }
    }
#endif
    return;
  }

  // determine sign hiding
  bool signHiding = cu.cs->slice->getSignDataHidingEnabledFlag();

  // init coeff coding context
  CoeffCodingContext  cctx(tu, compID, signHiding, BdpcmMode::NONE);
  const TCoeff*       coeff   = tu.getCoeffs( compID ).buf;

  // determine and set last coeff position and sig group flags
  int                      scanPosLast = -1;
  std::bitset<MLS_GRP_NUM> sigGroupFlags;
  for( int scanPos = 0; scanPos < cctx.maxNumCoeff(); scanPos++)
  {
    unsigned blkPos = cctx.blockPos( scanPos );
    if( coeff[blkPos] )
    {
      scanPosLast = scanPos;
      sigGroupFlags.set( scanPos >> cctx.log2CGSize() );
    }
  }
  CHECK( scanPosLast < 0, "Coefficient coding called for empty TU" );
  cctx.setScanPosLast(scanPosLast);
#if JVET_AE0102_LFNST_CTX
  if (codeTuCoeff == false)
  {
#endif

  if (cuCtx && tu.mtsIdx[compID] != MtsType::SKIP && tu.blocks[compID].height >= 4 && tu.blocks[compID].width >= 4)
  {
    uint32_t  width = tu.blocks[ compID ].width;
    uint32_t height = tu.blocks[ compID ].height;
#if JVET_AC0130_NSPT
    bool allowNspt = CU::isNsptAllowed(cu, width, height);
#endif
    const int maxLfnstPos = ( 
#if JVET_AC0130_NSPT
      allowNspt ? getNsptMatrixDim( width, height ) : 
#endif
#if JVET_W0119_LFNST_EXTENSION
      getLfnstMatrixDim( width, height, cu.cs->sps->getUseLfnstExt() ) 
#else
      getLfnstMatrixDim( width, height ) 
#endif
      ) - 1;
    cuCtx->violatesLfnstConstrained[toChannelType(compID)] |= cctx.scanPosLast() > maxLfnstPos;
#if JVET_AG0061_INTER_LFNST_NSPT
    const int lfnstLastScanPosTh = isLuma(compID) ? (CU::isIntra(cu) ? LFNST_LAST_SIG_LUMA : LFNST_LAST_SIG_LUMA_INTER) : LFNST_LAST_SIG_CHROMA;
    cuCtx->lfnstLastScanPos |= (CU::isIntra(cu) || isLuma(compID)) ? (cctx.scanPosLast() >= lfnstLastScanPosTh) : false;
#else
    const int lfnstLastScanPosTh = isLuma(compID) ? LFNST_LAST_SIG_LUMA : LFNST_LAST_SIG_CHROMA;
    cuCtx->lfnstLastScanPos |= cctx.scanPosLast() >= lfnstLastScanPosTh;
#endif
  }
  if (cuCtx && isLuma(compID) && tu.mtsIdx[compID] != MtsType::SKIP)
  {
    cuCtx->mtsLastScanPos |= cctx.scanPosLast() >= 1;
#if JVET_Y0142_ADAPT_INTRA_MTS
    const auto  coeffStride = tu.getCoeffs(compID).stride;
    const int  uiWidth = tu.getCoeffs(compID).width;
    const int  uiHeight = tu.getCoeffs(compID).height;
    uint64_t coeffAbsSum = 0;

    for (int y = 0; y < uiHeight; y++)
    {
      for (int x = 0; x < uiWidth; x++)
      {
        coeffAbsSum += abs(coeff[(y * coeffStride) + x]);
      }
    }
    cuCtx->mtsCoeffAbsSum = (int64_t)coeffAbsSum;
#endif
  }


  // code last coeff position
  last_sig_coeff( cctx, tu, compID );
#if JVET_AE0102_LFNST_CTX
  if (isEncoding() && codeTuCoeff == false)
  {
    return;
  }
  }
#endif
  // code subblocks
#if TCQ_8STATES
  const uint64_t stateTab = g_stateTransTab[tu.cs->slice->getDepQuantEnabledIdc()];
#else
  const int stateTab = (tu.cs->slice->getDepQuantEnabledFlag() ? 32040 : 0);
#endif
  int       state     = 0;

  int ctxBinSampleRatio = (compID == COMPONENT_Y) ? MAX_TU_LEVEL_CTX_CODED_BIN_CONSTRAINT_LUMA : MAX_TU_LEVEL_CTX_CODED_BIN_CONSTRAINT_CHROMA;
  cctx.regBinLimit = (tu.getTbAreaAfterCoefZeroOut(compID) * ctxBinSampleRatio) >> 4;

  int baseLevel = m_binEncoder.getCtx().getBaseLevel();
  cctx.setBaseLevel(baseLevel);
  if (tu.cs->slice->getSPS()->getSpsRangeExtension().getPersistentRiceAdaptationEnabledFlag())
  {
    cctx.setUpdateHist(1);
    unsigned riceStats    = m_binEncoder.getCtx().getGRAdaptStats((unsigned) compID);
    TCoeff historyValue = (TCoeff)1 << riceStats;
    cctx.setHistValue(historyValue);
  }
  for( int subSetId = ( cctx.scanPosLast() >> cctx.log2CGSize() ); subSetId >= 0; subSetId--)
  {
    cctx.initSubblock       ( subSetId, sigGroupFlags[subSetId] );

#if !TU_256
    if (tu.cs->sps->getMtsEnabled() && cu.sbtInfo != 0 && tu.blocks[compID].height <= 32
        && tu.blocks[compID].width <= 32 && compID == COMPONENT_Y)
    {
      if( ( tu.blocks[ compID ].height == 32 && cctx.cgPosY() >= ( 16 >> cctx.log2CGHeight() ) )
       || ( tu.blocks[ compID ].width  == 32 && cctx.cgPosX() >= ( 16 >> cctx.log2CGWidth()  ) ) )
      {
        continue;
      }
    }
#endif
#if JVET_AE0102_LFNST_CTX 
    int lfnstidx = (cuCtx != nullptr && !cuCtx->lfnstLastScanPos) ? 0 : cu.lfnstIdx;
    if (lfnstidx == 0 && cu.lfnstIdx != 0)
    {
      cctx.updateCtxSets();
    }
    residual_coding_subblock(cctx, coeff, stateTab, state, lfnstidx);

#else
    residual_coding_subblock(cctx, coeff, stateTab, state);
#endif

#if !TU_256
    if ( cuCtx && isLuma(compID) && cctx.isSigGroup() && ( cctx.cgPosY() > 3 || cctx.cgPosX() > 3 ) )
    {
      cuCtx->violatesMtsCoeffConstraint = true;
    }
#endif
  }

#if SIGN_PREDICTION
  if (!isEncoding())
  {
    codePredictedSigns(tu, compID);
  }
#endif
}

void CABACWriter::ts_flag( const TransformUnit& tu, ComponentID compID )
{
  const int tsFlag = tu.mtsIdx[compID] == MtsType::SKIP ? 1 : 0;
  int ctxIdx = isLuma(compID) ? 0 : 1;

  if( TU::isTSAllowed ( tu, compID ) )
  {
    m_binEncoder.encodeBin(tsFlag, Ctx::TransformSkipFlag(ctxIdx));
  }
  DTRACE( g_trace_ctx, D_SYNTAX, "ts_flag() etype=%d pos=(%d,%d) mtsIdx=%d\n", COMPONENT_Y, tu.blocks[compID].x, tu.blocks[compID].y, tsFlag );
}

void CABACWriter::mts_idx( const CodingUnit& cu, CUCtx* cuCtx )
{
  TransformUnit &tu = *cu.firstTU;
  MtsType        mtsIdx = tu.mtsIdx[COMPONENT_Y];

  if (CU::isMtsAllowed(cu, COMPONENT_Y) && cuCtx && !cuCtx->violatesMtsCoeffConstraint && cuCtx->mtsLastScanPos
      && cu.lfnstIdx == 0 && mtsIdx != MtsType::SKIP)
  {
    int symbol = mtsIdx != MtsType::DCT2_DCT2 ? 1 : 0;
#if JVET_W0103_INTRA_MTS
#if JVET_Y0142_ADAPT_INTRA_MTS
    int ctxIdx = 0;
    if (CU::isIntra(cu))
    {
      ctxIdx = (cuCtx->mtsCoeffAbsSum > MTS_TH_COEFF[1]) ? 2 : (cuCtx->mtsCoeffAbsSum > MTS_TH_COEFF[0]) ? 1 : 0;
    }
#else
    int ctxIdx = (cu.mipFlag) ? 3 : 0;
#endif
#else
    int ctxIdx = 0;
#endif
    m_binEncoder.encodeBin(symbol, Ctx::MtsIdx(ctxIdx));

    if( symbol )
    {
#if JVET_W0103_INTRA_MTS
      int trIdx = (tu.mtsIdx[COMPONENT_Y] - MtsType::DST7_DST7);
#if JVET_Y0142_ADAPT_INTRA_MTS
      int nCands = CU::isIntra(cu) ? MTS_NCANDS[ctxIdx] : 4;
#if JVET_Y0142_ADAPT_INTRA_MTS_SPS
      if (cu.cs->sps->getIntraMtsOneCand() && CU::isIntra(cu))
      {
        nCands = 1;
      }
#endif
      if (trIdx < 0 || trIdx >= nCands)
      {
        //Don't do anything.
      }
      else
      {
        CHECK(trIdx < 0 || trIdx >= nCands, "trIdx outside range");
        xWriteTruncBinCode(trIdx, nCands);
      }
#else
      CHECK(trIdx < 0 || trIdx >= 4, "trIdx outside range");
      m_binEncoder.encodeBin(trIdx >> 1, Ctx::MtsIdx(1));
      m_binEncoder.encodeBin(trIdx & 1, Ctx::MtsIdx(2));
#endif
#else
      ctxIdx = 1;
      for( int i = 0; i < 3; i++, ctxIdx++ )
      {
        symbol = mtsIdx > MtsType::DST7_DST7 + i ? 1 : 0;
        m_binEncoder.encodeBin(symbol, Ctx::MtsIdx(ctxIdx));

        if( !symbol )
        {
          break;
        }
      }
#endif
    }
  }
  DTRACE( g_trace_ctx, D_SYNTAX, "mts_idx() etype=%d pos=(%d,%d) mtsIdx=%d\n", COMPONENT_Y, tu.cu->lx(), tu.cu->ly(), mtsIdx);
}

void CABACWriter::residual_lfnst_mode( const CodingUnit& cu, CUCtx& cuCtx )
{
  bool lfnstEnabled = CU::isLfnstEnabled(cu);
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  int chIdx = CS::isDualITree(*cu.cs) && isChroma(cu.chType) ? 1 : 0;
#else
  int chIdx = cu.isSepTree() && isChroma(cu.chType) ? 1 : 0;
#endif

  if (
#if INTRA_TMP
         (lfnstEnabled && CU::isIntra(cu) && ((cu.mipFlag && !allowLfnstWithMip(cu.firstPU->lumaSize())) || (cu.tmpFlag && !allowLfnstWithTmp())))
#else
         (lfnstEnabled && CU::isIntra(cu) && cu.mipFlag && !allowLfnstWithMip(cu.firstPU->lumaSize()))
#endif
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      || (CS::isDualITree(*cu.cs) && isChroma(cu.chType) && std::min(cu.blocks[1].width, cu.blocks[1].height) < 4)
#else
      || (cu.isSepTree() && isChroma(cu.chType) && std::min(cu.blocks[1].width, cu.blocks[1].height) < 4)
#endif
      || (cu.blocks[chIdx].lumaSize().width > cu.cs->sps->getMaxTbSize()
          || cu.blocks[chIdx].lumaSize().height > cu.cs->sps->getMaxTbSize())
#if JVET_AG0061_INTER_LFNST_NSPT && JVET_AI0050_SBT_LFNST
    || (!cu.cs->sps->getUseSbtLfnst() && cu.sbtInfo && CU::isInter(cu))
#elif JVET_AG0061_INTER_LFNST_NSPT
    || (cu.sbtInfo && CU::isInter(cu)) //JVET-AG0208 (EE2-related: On LFNST/NSPT index signalling)
#endif
    )
  {
    return;
  }

  if( lfnstEnabled )
  {
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    const bool lumaFlag                   = CS::isDualITree(*cu.cs) ? (  isLuma(cu.chType) ? true : false) : true;
    const bool chromaFlag                 = CS::isDualITree(*cu.cs) ? (isChroma(cu.chType) ? true : false) : true;
#else
    const bool lumaFlag                   = cu.isSepTree() ? (   isLuma( cu.chType ) ? true : false ) : true;
    const bool chromaFlag                 = cu.isSepTree() ? ( isChroma( cu.chType ) ? true : false ) : true;
#endif

    bool       nonZeroCoeffNonTsCorner8x8 = (lumaFlag && cuCtx.violatesLfnstConstrained[ChannelType::LUMA])
                                      || (chromaFlag && cuCtx.violatesLfnstConstrained[ChannelType::CHROMA]);
    bool isTrSkip = false;
    for (auto &currTU : CU::traverseTUs(cu))
    {
      const uint32_t numValidComp = getNumberValidComponents(cu.chromaFormat);
      for (uint32_t compID = COMPONENT_Y; compID < numValidComp; compID++)
      {
        if (currTU.blocks[compID].valid() && TU::getCbf(currTU, (ComponentID) compID)
            && currTU.mtsIdx[compID] == MtsType::SKIP)
        {
          isTrSkip = true;
          break;
        }
      }
    }
    if ((!cuCtx.lfnstLastScanPos) || nonZeroCoeffNonTsCorner8x8 || isTrSkip)
    {
      return;
    }
  }
  else
  {
    return;
  }
#if JVET_AG0061_INTER_LFNST_NSPT
  if (CU::isInter(cu))
  {
    uint32_t idxLfnst = cu.lfnstIdx;
    CHECK( idxLfnst >= ( CU::getUseLfnstExtSignaling(cu, chIdx) ? 4 : 3 ), "idxLfnst out of range" );

    m_binEncoder.encodeBin(idxLfnst > 0, Ctx::InterLfnstIdx(0));
    if (idxLfnst > 0)
    {
      m_binEncoder.encodeBin(idxLfnst > 1, Ctx::InterLfnstIdx(1));
      if (CU::getUseLfnstExtSignaling(cu, chIdx))
      {
        if (idxLfnst > 1)
        {
          m_binEncoder.encodeBin(idxLfnst > 2, Ctx::InterLfnstIdx(2));
        }
      }
    }
#if JVET_AI0050_INTER_MTSS
    if (cu.cs->sps->getUseInterMtss() && idxLfnst > 0 && cu.geoFlag)
    {
      m_binEncoder.encodeBin(cu.lfnstIntra, Ctx::InterLfnstIntraIdx());
    }
#endif
  }
  else
  {
#endif
    unsigned cctx = 0;
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if( CS::isDualITree(*cu.cs) )
#else
    if (cu.isSepTree())
#endif
    {
      cctx++;
    }

#if JVET_W0119_LFNST_EXTENSION
    if (CU::getUseLfnstExtSignaling(cu, chIdx))
    {
      uint32_t idxLfnst = cu.lfnstIdx;
      CHECK( idxLfnst >= 4, "Wrong idxLfnst");

      uint32_t firstBit  = idxLfnst & 1;
      uint32_t secondBit = (idxLfnst >> 1) & 1;
      m_binEncoder.encodeBin(firstBit, Ctx::ExtLfnstIdx(cctx));
      cctx = 2 + firstBit;
      m_binEncoder.encodeBin(secondBit, Ctx::ExtLfnstIdx(cctx));
    }
    else // vvc lfnst
#endif
    {
      const uint32_t idxLfnst = cu.lfnstIdx;
      CHECK( idxLfnst >= 3, "Wrong idxLfnst" );
      m_binEncoder.encodeBin(idxLfnst ? 1 : 0, Ctx::VvcLfnstIdx(cctx));

      if( idxLfnst )
      {
        m_binEncoder.encodeBin((idxLfnst - 1) ? 1 : 0, Ctx::VvcLfnstIdx(2));
      }
    }
#if JVET_AJ0249_NEURAL_NETWORK_BASED
    if (isLuma(cu.chType) && cu.lfnstIdx && isAllowedMultiple(cu.lwidth(), cu.lheight()))
    {
      const uint32_t intraMode = PU::getFinalIntraMode(*cu.firstPU, cu.chType);
      if (intraMode == PNN_IDX)
      {
#if JVET_W0119_LFNST_EXTENSION
        if (CU::getUseLfnstExtSignaling(cu, chIdx))
        {
          m_binEncoder.encodeBin(cu.lfnstSecFlag, Ctx::ExtLfnstIdx(4));
        }
        else
#endif
        {
          m_binEncoder.encodeBin(cu.lfnstSecFlag, Ctx::VvcLfnstIdx(3));
        }
      }
    }
#endif
#if JVET_AK0217_INTRA_MTSS
    const uint32_t idxLfnst = cu.lfnstIdx;
    if (CU::isMdirAllowed(cu) && idxLfnst <= (cu.lwidth() * cu.lheight() < 256 ? MTSS_CAND_NUM[0] : MTSS_CAND_NUM[1]))
    {
#if JVET_W0119_LFNST_EXTENSION
      if (CU::getUseLfnstExtSignaling(cu, chIdx))
      {
        m_binEncoder.encodeBin(cu.firstTU->mdirIdx[COMPONENT_Y], Ctx::ExtLfnstIdx(4));
      }
      else
#endif
      {
        m_binEncoder.encodeBin(cu.firstTU->mdirIdx[COMPONENT_Y], Ctx::VvcLfnstIdx(3));
      }
    }
#endif
#if JVET_AG0061_INTER_LFNST_NSPT
  }
#endif
  DTRACE( g_trace_ctx, D_SYNTAX, "residual_lfnst_mode() etype=%d pos=(%d,%d) mode=%d\n", COMPONENT_Y, cu.lx(), cu.ly(), ( int ) cu.lfnstIdx );
}

void CABACWriter::last_sig_coeff( CoeffCodingContext& cctx, const TransformUnit& tu, ComponentID compID )
{
  unsigned blkPos = cctx.blockPos( cctx.scanPosLast() );
  unsigned posX, posY;
  {
    posY  = blkPos / cctx.width();
    posX  = blkPos - ( posY * cctx.width() );
  }

  unsigned CtxLast;
  unsigned GroupIdxX = g_groupIdx[posX];
  unsigned GroupIdxY = g_groupIdx[posY];

  unsigned maxLastPosX = cctx.maxLastPosX();
  unsigned maxLastPosY = cctx.maxLastPosY();

  unsigned zoTbWdith  = getNonzeroTuSize(cctx.width());
  unsigned zoTbHeight = getNonzeroTuSize(cctx.height());

#if !TU_256
  if (tu.cs->sps->getMtsEnabled() && tu.cu->sbtInfo != 0 && tu.blocks[compID].width <= 32
      && tu.blocks[compID].height <= 32 && compID == COMPONENT_Y)
  {
    maxLastPosX = (tu.blocks[compID].width == 32) ? g_groupIdx[15] : maxLastPosX;
    maxLastPosY = (tu.blocks[compID].height == 32) ? g_groupIdx[15] : maxLastPosY;
    zoTbWdith = (tu.blocks[compID].width == 32) ? 16 : zoTbWdith;
    zoTbHeight = (tu.blocks[compID].height == 32) ? 16 : zoTbHeight;
  }
#endif
  if (isEncoding())
  {
    if ((posX + posY) > ((zoTbWdith + zoTbHeight + 2) / 2))
    {
      tu.cu->slice->updateCntRightBottom(1);
    }
    else
    {
      tu.cu->slice->updateCntRightBottom(-1);
    }
  }
  if (tu.cu->slice->getReverseLastSigCoeffFlag())
  {
    posX = zoTbWdith - 1 - posX;
    posY = zoTbHeight - 1 - posY;

    GroupIdxX = g_groupIdx[posX];
    GroupIdxY = g_groupIdx[posY];
  }

  for( CtxLast = 0; CtxLast < GroupIdxX; CtxLast++ )
  {
    m_binEncoder.encodeBin(1, cctx.lastXCtxId(CtxLast));
  }
  if( GroupIdxX < maxLastPosX )
  {
    m_binEncoder.encodeBin(0, cctx.lastXCtxId(CtxLast));
  }
  for( CtxLast = 0; CtxLast < GroupIdxY; CtxLast++ )
  {
    m_binEncoder.encodeBin(1, cctx.lastYCtxId(CtxLast));
  }
  if( GroupIdxY < maxLastPosY )
  {
    m_binEncoder.encodeBin(0, cctx.lastYCtxId(CtxLast));
  }
  if( GroupIdxX > 3 )
  {
#if JVET_AK0097_LAST_POS_SIGNALING
    bool isMaxX = false;
    bool isMaxXisSignaled = false;

    if ((cctx.width() >= SECONDARY_PREFIX_START_SIZE) && GroupIdxX == maxLastPosX)
    {
      CHECK(GroupIdxX >= (LAST_SIGNIFICANT_GROUPS - 1), "Abnormal situation");
      CHECKD(GroupIdxX >= (LAST_SIGNIFICANT_GROUPS - 1), "Abnormal situation");
      isMaxX = (posX == (g_minInGroup[GroupIdxX + 1] - 1));
      int ctxId = compID == 0 ? g_aucLog2[cctx.width() / SECONDARY_PREFIX_START_SIZE] : (5 + compID - 1);
      m_binEncoder.encodeBin(isMaxX ? 1 : 0, Ctx::lastXSecondaryPrefix(ctxId));
      isMaxXisSignaled = true;
      DTRACE(g_trace_ctx, D_SYNTAX, "last_sig_coeff() isMaxX=%d\n", isMaxX ? 1 : 0);
    }

    if (!isMaxX)
    {
#endif
    posX -= g_minInGroup[GroupIdxX];
#if JVET_AK0097_LAST_POS_SIGNALING
    bool allTo1 = true;
    for (int i = ((GroupIdxX - 2) >> 1) - 1; i >= 1; i--)
#else
    for (int i = ( ( GroupIdxX - 2 ) >> 1 ) - 1 ; i >= 0; i-- )
#endif
    {
#if JVET_AK0097_LAST_POS_SIGNALING
      if (i == (((GroupIdxX - 2) >> 1) - 1))
      {
        int ctxOf = g_aucLog2[(cctx.width() / ID_SUFFIX_CTX_START_SIZE)];
        CHECK(ctxOf<0 || ctxOf>g_aucLog2[128 / ID_SUFFIX_CTX_START_SIZE], "Abnormal value of ctxOf");
        m_binEncoder.encodeBin((posX >> i) & 1, Ctx::lastXSuffix[compID](ctxOf));
      }
      else
      {
        m_binEncoder.encodeBinEP((posX >> i) & 1);
      }
      DTRACE(g_trace_ctx, D_SYNTAX, "last_sig_coeff() lastXSuffixBin(%d)=%d\n", i, (posX >> i) & 1);
      allTo1 &= (((posX >> i) & 1) == 1);
#else
      m_binEncoder.encodeBinEP((posX >> i) & 1);
#endif
    }
#if JVET_AK0097_LAST_POS_SIGNALING
    if (!isMaxXisSignaled || !allTo1)
    {
      m_binEncoder.encodeBinEP((posX >> 0) & 1);
    }
    DTRACE(g_trace_ctx, D_SYNTAX, "last_sig_coeff() uiTempX=%d\n", posX);
    }
#endif
  }
  if( GroupIdxY > 3 )
  {
#if JVET_AK0097_LAST_POS_SIGNALING
    bool isMaxY = false;
    bool isMaxYisSignaled = false;
    if ((cctx.height() >= SECONDARY_PREFIX_START_SIZE) && GroupIdxY == maxLastPosY)
    {
      CHECK(GroupIdxY >= (LAST_SIGNIFICANT_GROUPS - 1), "Abnormal situation");
      CHECKD(GroupIdxY >= (LAST_SIGNIFICANT_GROUPS - 1), "Abnormal situation");
      isMaxY = (posY == (g_minInGroup[GroupIdxY + 1] - 1));
      int ctxId = compID == 0 ? g_aucLog2[cctx.height() / SECONDARY_PREFIX_START_SIZE] : (5 + compID - 1);
      m_binEncoder.encodeBin(isMaxY ? 1 : 0, Ctx::lastYSecondaryPrefix(ctxId));
      isMaxYisSignaled = true;
      DTRACE(g_trace_ctx, D_SYNTAX, "last_sig_coeff() isMaxY=%d\n", isMaxY ? 1 : 0);
    }
    if (!isMaxY)
    {
#endif
    posY -= g_minInGroup[GroupIdxY];
#if JVET_AK0097_LAST_POS_SIGNALING
    bool allTo1 = true;
    for (int i = ((GroupIdxY - 2) >> 1) - 1; i >= 1; i--)
#else
    for ( int i = ( ( GroupIdxY - 2 ) >> 1 ) - 1 ; i >= 0; i-- )
#endif
    {
#if JVET_AK0097_LAST_POS_SIGNALING
      if (i == (((GroupIdxY - 2) >> 1) - 1))
      {
        int ctxOf = g_aucLog2[(cctx.height() / ID_SUFFIX_CTX_START_SIZE)];
        CHECK(ctxOf<0 || ctxOf>g_aucLog2[128 / ID_SUFFIX_CTX_START_SIZE], "Abnormal value of ctxOf");
        m_binEncoder.encodeBin((posY >> i) & 1, Ctx::lastYSuffix[compID](ctxOf));
      }
      else
      {
        m_binEncoder.encodeBinEP((posY >> i) & 1);
      }
      DTRACE(g_trace_ctx, D_SYNTAX, "last_sig_coeff() lastYSuffixBin(%d)=%d\n", i, (posY >> i) & 1);
      allTo1 &= (((posY >> i) & 1) == 1);
#else
      m_binEncoder.encodeBinEP((posY >> i) & 1);
#endif
    }
#if JVET_AK0097_LAST_POS_SIGNALING
    if (!isMaxYisSignaled || !allTo1)
    {
      m_binEncoder.encodeBinEP((posY >> 0) & 1);
    }
    DTRACE(g_trace_ctx, D_SYNTAX, "last_sig_coeff() uiTempY=%d\n", posY);
    }
#endif
  }
}

#if TCQ_8STATES
#if JVET_AE0102_LFNST_CTX 
void CABACWriter::residual_coding_subblock(CoeffCodingContext& cctx, const TCoeff* coeff, const uint64_t stateTransTable, int& state, int lfnstIdx)
#else
void CABACWriter::residual_coding_subblock(CoeffCodingContext& cctx, const TCoeff* coeff, const uint64_t stateTransTable, int& state)
#endif
#else
#if JVET_AE0102_LFNST_CTX 
void CABACWriter::residual_coding_subblock(CoeffCodingContext& cctx, const TCoeff* coeff, const int stateTransTable, int& state, int lfnstIdx)
#else
void CABACWriter::residual_coding_subblock( CoeffCodingContext& cctx, const TCoeff* coeff, const int stateTransTable, int& state )
#endif
#endif
{
  //===== init =====
  const int   minSubPos   = cctx.minSubPos();
  const bool  isLast      = cctx.isLast();
#if SIGN_PREDICTION
#if JVET_Y0141_SIGN_PRED_IMPROVE
  const int  cgStartPosX = cctx.cgPosX() << cctx.log2CGWidth();
  const int  cgStartPosY = cctx.cgPosY() << cctx.log2CGHeight();
  const bool isSPArea    = (cgStartPosX < SIGN_PRED_FREQ_RANGE) && (cgStartPosY < SIGN_PRED_FREQ_RANGE);
  const bool signPredQualified = cctx.getPredSignsQualified() > 0 && isSPArea && cctx.width() >= 4 && cctx.height() >= 4;
#else
  const bool isFirst           = !cctx.isNotFirst();
  const bool signPredQualified = cctx.getPredSignsQualified() > 0 && isFirst && cctx.width() >= 4 && cctx.height() >= 4;
#endif
#endif
  int         firstSigPos = ( isLast ? cctx.scanPosLast() : cctx.maxSubPos() );
  int         nextSigPos  = firstSigPos;
  int baseLevel = cctx.getBaseLevel();
  bool updateHistory = cctx.getUpdateHist();

  //===== encode significant_coeffgroup_flag =====
  if( !isLast && cctx.isNotFirst() )
  {
    if( cctx.isSigGroup() )
    {
      m_binEncoder.encodeBin(1, cctx.sigGroupCtxId());
    }
    else
    {
      m_binEncoder.encodeBin(0, cctx.sigGroupCtxId());
      return;
    }
  }

  uint8_t   ctxOffset[16];

  //===== encode absolute values =====
  const int inferSigPos     = nextSigPos != cctx.scanPosLast() ? (cctx.isNotFirst() ? minSubPos : -1) : nextSigPos;
  int       firstNZPos      = nextSigPos;
  int       lastNZPos       = -1;
  int       numNonZero      = 0;
  unsigned  signPattern     = 0;
  int       remRegBins      = cctx.regBinLimit;
  int       firstPos2ndPass = minSubPos - 1;

  for( ; nextSigPos >= minSubPos && remRegBins >= 4; nextSigPos-- )
  {
    const TCoeff level   = coeff[cctx.blockPos(nextSigPos)];
    unsigned     sigFlag = (level != 0);
    if( numNonZero || nextSigPos != inferSigPos )
    {
#if JVET_AE0102_LFNST_CTX 
      const unsigned sigCtxId = cctx.sigCtxIdAbs(nextSigPos, coeff, state, lfnstIdx);
#else
      const unsigned sigCtxId = cctx.sigCtxIdAbs(nextSigPos, coeff, state);
#endif
      m_binEncoder.encodeBin(sigFlag, sigCtxId);
      DTRACE( g_trace_ctx, D_SYNTAX_RESI, "sig_bin() bin=%d ctx=%d\n", sigFlag, sigCtxId );
      remRegBins--;
    }
    else if( nextSigPos != cctx.scanPosLast() )
    {
#if JVET_AE0102_LFNST_CTX 
      cctx.sigCtxIdAbs(nextSigPos, coeff, state, lfnstIdx); // required for setting variables that are needed for gtx/par context selection
#else
      cctx.sigCtxIdAbs(nextSigPos, coeff, state); // required for setting variables that are needed for gtx/par context selection
#endif
    }

    if( sigFlag )
    {
      uint8_t&  ctxOff  = ctxOffset[ nextSigPos - minSubPos ];
      ctxOff            = cctx.ctxOffsetAbs();
      numNonZero++;
      firstNZPos  = nextSigPos;
      lastNZPos   = std::max<int>( lastNZPos, nextSigPos );
      const TCoeff absLevel = abs(level);

      if (nextSigPos != cctx.scanPosLast())
      {
        signPattern <<= 1;
      }
      if (level < 0)
      {
        signPattern++;
      }

      const bool gt1 = absLevel > 1;
      m_binEncoder.encodeBin( gt1, cctx.greater1CtxIdAbs(ctxOff) );
      DTRACE( g_trace_ctx, D_SYNTAX_RESI, "gt1_flag() bin=%d ctx=%d\n", gt1, cctx.greater1CtxIdAbs(ctxOff) );
      remRegBins--;

      if( gt1 )
      {
#if !JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
        m_binEncoder.encodeBin(absLevel & 1, cctx.parityCtxIdAbs(ctxOff));
        DTRACE(g_trace_ctx, D_SYNTAX_RESI, "par_flag() bin=%d ctx=%d\n", absLevel & 1, cctx.parityCtxIdAbs(ctxOff));

        remRegBins--;
        const bool gt2 = absLevel > 3;
#else
        const bool gt2 = absLevel > 2;
#endif

        
        m_binEncoder.encodeBin(gt2, cctx.greater2CtxIdAbs(ctxOff));
        DTRACE(g_trace_ctx, D_SYNTAX_RESI, "gt2_flag() bin=%d ctx=%d\n", gt2, cctx.greater2CtxIdAbs(ctxOff));
        remRegBins--;

        if (gt2)
        {
#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
          if (gt2)
          {
            int gtX = 1;
            TCoeff    remAbsLevel = absLevel - 2;
            for (int i = 1; i < GTN - 1; i++)
            {
              if (gtX)
              {
                remAbsLevel -= 1;
                gtX = !!remAbsLevel;
                unsigned int ctxId = (i == 1) ? cctx.greater3CtxIdAbs(ctxOff) : cctx.greater4CtxIdAbs(ctxOff);
                m_binEncoder.encodeBin(gtX, ctxId);
                DTRACE(g_trace_ctx, D_SYNTAX_RESI, "gt%d_flag() bin=%d ctx=%d\n", i + 2, gtX, ctxId);
                remRegBins--;
              }
              else
              {
                gtX = 0;
                break;
              }
            }
            if (gtX)
            {
              remAbsLevel -= 1;
              m_binEncoder.encodeBinEP(remAbsLevel & 1);
              DTRACE(g_trace_ctx, D_SYNTAX_RESI, "par_flag() bin=%d \n", remAbsLevel & 1);
              remAbsLevel >>= 1;
              firstPos2ndPass = std::max(firstPos2ndPass, nextSigPos);
            }
          }
#else
          // Start 2nd pass with first coeff that has absLevel > 3
          firstPos2ndPass = std::max(firstPos2ndPass, nextSigPos);
#endif
        }
      }
    }

#if TCQ_8STATES
    state = int((stateTransTable >> ((state << 3) + ((level & 1) << 2))) & 15);
#else
    state = (stateTransTable >> ((state << 2) + ((level & 1) << 1))) & 3;
#endif
  }
  int minPos2ndPass = nextSigPos;
  cctx.regBinLimit = remRegBins;

  //===== 2nd PASS: Go-rice codes =====
  for (int scanPos = firstPos2ndPass; scanPos > minPos2ndPass; scanPos--)
  {
    unsigned absLevel = (unsigned) abs( coeff[ cctx.blockPos( scanPos ) ] );
#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
    if (absLevel >= GTN_LEVEL)
#else
    if( absLevel >= 4 )
#endif
    {
      const unsigned ricePar = (cctx.*(cctx.deriveRiceRRC))(scanPos, coeff, baseLevel
#if JVET_AE0102_LFNST_CTX
        , lfnstIdx
#endif
#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
        , true
#endif
        );
#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
      unsigned rem = (absLevel - GTN_LEVEL) >> 1;
#else
      unsigned rem      = ( absLevel - 4 ) >> 1;
#endif
      m_binEncoder.encodeRemAbsEP(rem, ricePar, COEF_REMAIN_BIN_REDUCTION, cctx.maxLog2TrDRange());
      DTRACE( g_trace_ctx, D_SYNTAX_RESI, "rem_val() bin=%d ctx=%d\n", rem, ricePar );
      if ((updateHistory) && (rem > 0))
      {
        unsigned &riceStats = m_binEncoder.getCtx().getGRAdaptStats((unsigned) (cctx.compID()));
        cctx.updateRiceStat(riceStats, rem, 1);
        cctx.setUpdateHist(0);
        updateHistory = 0;
      }
    }
  }

  //===== coeff bypass ====
  for (int scanPos = minPos2ndPass; scanPos >= minSubPos; scanPos--)
  {
    TCoeff      coeffVal  = coeff[cctx.blockPos(scanPos)];
    unsigned    absLevel  = (unsigned) abs(coeffVal);
    int rice = (cctx.*(cctx.deriveRiceRRC))(scanPos, coeff, 0
#if JVET_AE0102_LFNST_CTX
      , lfnstIdx
#endif
#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
      , false
#endif
      );
    int         pos0      = g_goRicePosCoeff0(state, rice);
    unsigned  rem       = ( absLevel == 0 ? pos0 : absLevel <= pos0 ? absLevel-1 : absLevel );
    m_binEncoder.encodeRemAbsEP(rem, rice, COEF_REMAIN_BIN_REDUCTION, cctx.maxLog2TrDRange());
    DTRACE( g_trace_ctx, D_SYNTAX_RESI, "rem_val() bin=%d ctx=%d\n", rem, rice );
#if TCQ_8STATES
    state = int((stateTransTable >> ((state << 3) + ((absLevel & 1) << 2))) & 15);
#else
    state = (stateTransTable >> ((state << 2) + ((absLevel & 1) << 1))) & 3;
#endif
    if ((updateHistory) && (rem > 0))
    {
      unsigned &riceStats = m_binEncoder.getCtx().getGRAdaptStats((unsigned) cctx.compID());
      cctx.updateRiceStat(riceStats, rem, 0);
      cctx.setUpdateHist(0);
      updateHistory = 0;
    }
    if( absLevel )
    {
      numNonZero++;
      firstNZPos = scanPos;
      lastNZPos   = std::max<int>( lastNZPos, scanPos );
      signPattern <<= 1;
      if (coeffVal < 0)
      {
        signPattern++;
      }
    }
  }

  //===== encode sign's =====
  unsigned numSigns = numNonZero;
  if( cctx.hideSign( firstNZPos, lastNZPos ) )
  {
    numSigns    --;
    signPattern >>= 1;
  }
#if SIGN_PREDICTION
  if( !signPredQualified)
  {
#endif
  m_binEncoder.encodeBinsEP(signPattern, numSigns);
#if SIGN_PREDICTION
  }
#endif
}

void CABACWriter::residual_codingTS( const TransformUnit& tu, ComponentID compID )
{
  DTRACE( g_trace_ctx, D_SYNTAX, "residual_codingTS() etype=%d pos=(%d,%d) size=%dx%d\n", tu.blocks[compID].compID, tu.blocks[compID].x, tu.blocks[compID].y, tu.blocks[compID].width, tu.blocks[compID].height );

  // init coeff coding context
  CoeffCodingContext  cctx    ( tu, compID, false, isLuma(compID) ? tu.cu->bdpcmMode : tu.cu->bdpcmModeChroma);
  const TCoeff*       coeff   = tu.getCoeffs( compID ).buf;
  int maxCtxBins = (cctx.maxNumCoeff() * 7) >> 2;
  cctx.setNumCtxBins(maxCtxBins);

  // determine and set last coeff position and sig group flags
  std::bitset<MLS_GRP_NUM> sigGroupFlags;
  for( int scanPos = 0; scanPos < cctx.maxNumCoeff(); scanPos++)
  {
    unsigned blkPos = cctx.blockPos( scanPos );
    if( coeff[blkPos] )
    {
      sigGroupFlags.set( scanPos >> cctx.log2CGSize() );
    }
  }

  // code subblocks
  for( int subSetId = 0; subSetId <= ( cctx.maxNumCoeff() - 1 ) >> cctx.log2CGSize(); subSetId++ )
  {
    cctx.initSubblock         ( subSetId, sigGroupFlags[subSetId] );
    int goRiceParam = 1;
    bool ricePresentFlag = false;
    unsigned RiceBit[8]   = { 0, 0, 0, 0, 0, 0, 0, 0 };
    if (tu.cu->slice->getSPS()->getSpsRangeExtension().getTSRCRicePresentFlag() && tu.mtsIdx[compID] == MtsType::SKIP)
    {
      goRiceParam = goRiceParam + tu.cu->slice->getTsrcIndex();
      if (isEncoding())
      {
        ricePresentFlag = true;
        for (int i = 0; i < MAX_TSRC_RICE; i++)
        {
          RiceBit[i] = tu.cu->slice->getRiceBit(i);
        }
      }
    }
    residual_coding_subblockTS( cctx, coeff, RiceBit, goRiceParam, ricePresentFlag);
    if (tu.cu->slice->getSPS()->getSpsRangeExtension().getTSRCRicePresentFlag() && tu.mtsIdx[compID] == MtsType::SKIP
        && isEncoding())
    {
      for (int i = 0; i < MAX_TSRC_RICE; i++)
      {
        tu.cu->slice->setRiceBit(i, RiceBit[i]);
      }
    }
  }
}

void CABACWriter::residual_coding_subblockTS(CoeffCodingContext &cctx, const TCoeff *coeff, unsigned (&RiceBit)[8],
                                             const int riceParam, bool ricePresentFlag)
{
  //===== init =====
  const int   minSubPos   = cctx.maxSubPos();
  int         firstSigPos = cctx.minSubPos();
  int         nextSigPos  = firstSigPos;

  //===== encode significant_coeffgroup_flag =====
  if( !cctx.isLastSubSet() || !cctx.only1stSigGroup() )
  {
    if( cctx.isSigGroup() )
    {
      m_binEncoder.encodeBin(1, cctx.sigGroupCtxId(true));
      DTRACE(g_trace_ctx, D_SYNTAX_RESI, "ts_sigGroup() bin=%d ctx=%d\n", 1, cctx.sigGroupCtxId());
    }
    else
    {
      m_binEncoder.encodeBin(0, cctx.sigGroupCtxId(true));
      DTRACE(g_trace_ctx, D_SYNTAX_RESI, "ts_sigGroup() bin=%d ctx=%d\n", 0, cctx.sigGroupCtxId());
      return;
    }
  }

  //===== encode absolute values =====
  const int inferSigPos   = minSubPos;
  int       remAbsLevel   = -1;
  int       numNonZero    =  0;

  int rightPixel, belowPixel, modAbsCoeff;

  int lastScanPosPass1 = -1;
  int lastScanPosPass2 = -1;
  for (; nextSigPos <= minSubPos && cctx.numCtxBins() >= 4; nextSigPos++)
  {
    TCoeff   coeffVal = coeff[cctx.blockPos(nextSigPos)];
    unsigned sigFlag  = (coeffVal != 0);
    if( numNonZero || nextSigPos != inferSigPos )
    {
      const unsigned sigCtxId = cctx.sigCtxIdAbsTS(nextSigPos, coeff);
      m_binEncoder.encodeBin(sigFlag, sigCtxId);
      DTRACE(g_trace_ctx, D_SYNTAX_RESI, "ts_sig_bin() bin=%d ctx=%d\n", sigFlag, sigCtxId);
      cctx.decimateNumCtxBins(1);
    }

    if( sigFlag )
    {
      //===== encode sign's =====
      int            sign      = coeffVal < 0;
      const unsigned signCtxId = cctx.signCtxIdAbsTS(nextSigPos, coeff, cctx.bdpcm());
      m_binEncoder.encodeBin(sign, signCtxId);
      cctx.decimateNumCtxBins(1);
      numNonZero++;
      cctx.neighTS(rightPixel, belowPixel, nextSigPos, coeff);
      modAbsCoeff = cctx.deriveModCoeff(rightPixel, belowPixel, abs(coeffVal), cctx.bdpcm() != BdpcmMode::NONE);
      remAbsLevel = modAbsCoeff - 1;

      unsigned gt1 = !!remAbsLevel;
      const unsigned gt1CtxId = cctx.lrg1CtxIdAbsTS(nextSigPos, coeff, cctx.bdpcm());
      m_binEncoder.encodeBin(gt1, gt1CtxId);
      DTRACE(g_trace_ctx, D_SYNTAX_RESI, "ts_gt1_flag() bin=%d ctx=%d\n", gt1, gt1CtxId);
      cctx.decimateNumCtxBins(1);

      if( gt1 )
      {
        remAbsLevel  -= 1;
        m_binEncoder.encodeBin(remAbsLevel & 1, cctx.parityCtxIdAbsTS());
        DTRACE(g_trace_ctx, D_SYNTAX_RESI, "ts_par_flag() bin=%d ctx=%d\n", remAbsLevel & 1, cctx.parityCtxIdAbsTS());
        cctx.decimateNumCtxBins(1);
      }
    }
    lastScanPosPass1 = nextSigPos;
  }

  int cutoffVal = 2;
  int numGtBins = 4;
  for (int scanPos = firstSigPos; scanPos <= minSubPos && cctx.numCtxBins() >= 4; scanPos++)
  {
    unsigned absLevel;
    cctx.neighTS(rightPixel, belowPixel, scanPos, coeff);
    absLevel =
      cctx.deriveModCoeff(rightPixel, belowPixel, abs(coeff[cctx.blockPos(scanPos)]), cctx.bdpcm() != BdpcmMode::NONE);
    cutoffVal = 2;
    for (int i = 0; i < numGtBins; i++)
    {
      if (absLevel >= cutoffVal)
      {
        unsigned gt2 = (absLevel >= (cutoffVal + 2));
        m_binEncoder.encodeBin(gt2, cctx.greaterXCtxIdAbsTS(cutoffVal >> 1));
        DTRACE(g_trace_ctx, D_SYNTAX_RESI, "ts_gt%d_flag() bin=%d ctx=%d sp=%d coeff=%d\n", i, gt2,
               cctx.greaterXCtxIdAbsTS(cutoffVal >> 1), scanPos, std::min<int>(absLevel, cutoffVal + 2));
        cctx.decimateNumCtxBins(1);
      }
      cutoffVal += 2;
    }
    lastScanPosPass2 = scanPos;
  }

  //===== coeff bypass ====
  for( int scanPos = firstSigPos; scanPos <= minSubPos; scanPos++ )
  {
    unsigned absLevel;
    cctx.neighTS(rightPixel, belowPixel, scanPos, coeff);
    cutoffVal = (scanPos <= lastScanPosPass2 ? 10 : (scanPos <= lastScanPosPass1 ? 2 : 0));
    absLevel  = cctx.deriveModCoeff(rightPixel, belowPixel, abs(coeff[cctx.blockPos(scanPos)]),
                                    cctx.bdpcm() != BdpcmMode::NONE || cutoffVal == 0);

    if( absLevel >= cutoffVal )
    {
      unsigned  rem = scanPos <= lastScanPosPass1 ? (absLevel - cutoffVal) >> 1 : absLevel;
      m_binEncoder.encodeRemAbsEP(rem, riceParam, COEF_REMAIN_BIN_REDUCTION, cctx.maxLog2TrDRange());
      DTRACE(g_trace_ctx, D_SYNTAX_RESI, "ts_rem_val() bin=%d ctx=%d sp=%d\n", rem, riceParam, scanPos);
      if ( ricePresentFlag && (isEncoding()) && (cctx.compID() == COMPONENT_Y))
      {
        for (int idx = 1; idx < 9; idx++)
        {
          uint32_t length;
          uint32_t symbol = rem;
          if (rem < (5 << idx))
          {
            length = rem >> idx;
            RiceBit[idx - 1] += (length + 1 + idx);
          }
          else
          {
            length = idx;
            symbol = symbol - (5 << idx);
            while (symbol >= (1 << length))
            {
              symbol -= (1 << (length++));
            }
            RiceBit[idx - 1] += (5 + length + 1 - idx + length);
          }
        }
      }

      if (absLevel && scanPos > lastScanPosPass1)
      {
        const int sign = coeff[cctx.blockPos(scanPos)] < 0 ? 1 : 0;
        m_binEncoder.encodeBinEP(sign);
      }
    }
  }
}

//================================================================================
//  helper functions
//--------------------------------------------------------------------------------
//    void  unary_max_symbol  ( symbol, ctxId0, ctxIdN, maxSymbol )
//    void  unary_max_eqprob  ( symbol,                 maxSymbol )
//    void  exp_golomb_eqprob ( symbol, count )
//================================================================================

void CABACWriter::unary_max_symbol( unsigned symbol, unsigned ctxId0, unsigned ctxIdN, unsigned maxSymbol )
{
  CHECK( symbol > maxSymbol, "symbol > maxSymbol" );
  const unsigned totalBinsToWrite = std::min( symbol + 1, maxSymbol );
  for( unsigned binsWritten = 0; binsWritten < totalBinsToWrite; ++binsWritten )
  {
    const unsigned nextBin = symbol > binsWritten;
    m_binEncoder.encodeBin(nextBin, binsWritten == 0 ? ctxId0 : ctxIdN);
  }
}


void CABACWriter::unary_max_eqprob( unsigned symbol, unsigned maxSymbol )
{
  if( maxSymbol == 0 )
  {
    return;
  }
  bool     codeLast = ( maxSymbol > symbol );
  unsigned bins     = 0;
  unsigned numBins  = 0;
  while( symbol-- )
  {
    bins   <<= 1;
    bins   ++;
    numBins++;
  }
  if( codeLast )
  {
    bins  <<= 1;
    numBins++;
  }
  CHECK(!( numBins <= 32 ), "Unspecified error");
  m_binEncoder.encodeBinsEP(bins, numBins);
}

void CABACWriter::exp_golomb_eqprob( unsigned symbol, unsigned count )
{
  unsigned bins    = 0;
  unsigned numBins = 0;
  while( symbol >= (unsigned)(1<<count) )
  {
    bins <<= 1;
    bins++;
    numBins++;
    symbol -= 1 << count;
    count++;
  }
  bins <<= 1;
  numBins++;
  //CHECK(!( numBins + count <= 32 ), "Unspecified error");
  m_binEncoder.encodeBinsEP(bins, numBins);
  m_binEncoder.encodeBinsEP(symbol, count);
}

void CABACWriter::codeAlfCtuEnableFlags( CodingStructure& cs, ChannelType channel, AlfParam* alfParam)
{
  if( isLuma( channel ) )
  {
    if (alfParam->enabledFlag[COMPONENT_Y])
    {
      codeAlfCtuEnableFlags( cs, COMPONENT_Y, alfParam );
    }
  }
  else
  {
    if (alfParam->enabledFlag[COMPONENT_Cb])
    {
      codeAlfCtuEnableFlags( cs, COMPONENT_Cb, alfParam );
    }
    if (alfParam->enabledFlag[COMPONENT_Cr])
    {
      codeAlfCtuEnableFlags( cs, COMPONENT_Cr, alfParam );
    }
  }
}
void CABACWriter::codeAlfCtuEnableFlags( CodingStructure& cs, ComponentID compID, AlfParam* alfParam)
{
  uint32_t numCTUs = cs.pcv->sizeInCtus;

  for( int ctuIdx = 0; ctuIdx < numCTUs; ctuIdx++ )
  {
    codeAlfCtuEnableFlag( cs, ctuIdx, compID, alfParam );
  }
}

void CABACWriter::codeAlfCtuEnableFlag( CodingStructure& cs, uint32_t ctuRsAddr, const int compIdx, AlfParam* alfParam)
{
  const bool alfComponentEnabled =
    (alfParam != nullptr) ? alfParam->enabledFlag[compIdx] : cs.slice->getAlfEnabledFlag((ComponentID) compIdx);

  if( cs.sps->getALFEnabledFlag() && alfComponentEnabled )
  {
    const PreCalcValues& pcv = *cs.pcv;

    const int frameWidthInCtus = pcv.widthInCtus;

    const int ry = ctuRsAddr / frameWidthInCtus;
    const int rx = ctuRsAddr - ry * frameWidthInCtus;

    const Position pos(rx * cs.pcv->maxCUWidth, ry * cs.pcv->maxCUHeight);

    const uint32_t curSliceIdx = cs.slice->getIndependentSliceIdx();
    const TileIdx  curTileIdx  = cs.pps->getTileIdx(pos);

    const bool leftAvail =
      cs.getCURestricted(pos.offset(-(int) pcv.maxCUWidth, 0), pos, curSliceIdx, curTileIdx, ChannelType::LUMA)
      != nullptr;
    const bool aboveAvail =
      cs.getCURestricted(pos.offset(0, -(int) pcv.maxCUHeight), pos, curSliceIdx, curTileIdx, ChannelType::LUMA)
      != nullptr;

    const int leftCTUAddr  = leftAvail ? ctuRsAddr - 1 : -1;
    const int aboveCTUAddr = aboveAvail ? ctuRsAddr - frameWidthInCtus : -1;

    AlfMode *alfModes = cs.slice->getPic()->getAlfModes(compIdx);
    int ctx = 0;
    ctx += leftCTUAddr > -1 ? (alfModes[leftCTUAddr] != AlfMode::OFF ? 1 : 0) : 0;
    ctx += aboveCTUAddr > -1 ? (alfModes[aboveCTUAddr] != AlfMode::OFF ? 1 : 0) : 0;
    m_binEncoder.encodeBin(alfModes[ctuRsAddr] != AlfMode::OFF, Ctx::ctbAlfFlag(compIdx * 3 + ctx));
  }
}

void CABACWriter::codeCcAlfFilterControlIdc(uint8_t idcVal, CodingStructure &cs, const ComponentID compID,
                                            const int curIdx, const uint8_t *filterControlIdc, Position lumaPos,
                                            const int filterCount)
{
  CHECK(idcVal > filterCount, "Filter index is too large");

  const uint32_t curSliceIdx    = cs.slice->getIndependentSliceIdx();
  const TileIdx  curTileIdx     = cs.pps->getTileIdx( lumaPos );
  Position       leftLumaPos    = lumaPos.offset(-(int)cs.pcv->maxCUWidth, 0);
  Position       aboveLumaPos   = lumaPos.offset(0, -(int)cs.pcv->maxCUWidth);
  bool leftAvail = cs.getCURestricted(leftLumaPos, lumaPos, curSliceIdx, curTileIdx, ChannelType::LUMA) ? true : false;
  bool aboveAvail =
    cs.getCURestricted(aboveLumaPos, lumaPos, curSliceIdx, curTileIdx, ChannelType::LUMA) ? true : false;
  int            ctxt           = 0;

  if (leftAvail)
  {
#if JVET_X0071_LONGER_CCALF
    ctxt += ( filterControlIdc[curIdx - 1] != 1 ) ? 1 : 0;
#else
    ctxt += ( filterControlIdc[curIdx - 1]) ? 1 : 0;
#endif
  }
  if (aboveAvail)
  {
#if JVET_X0071_LONGER_CCALF
    ctxt += (filterControlIdc[curIdx - cs.pcv->widthInCtus] != 1) ? 1 : 0;
#else
    ctxt += (filterControlIdc[curIdx - cs.pcv->widthInCtus]) ? 1 : 0;
#endif
  }
  ctxt += ( compID == COMPONENT_Cr ) ? 3 : 0;

#if JVET_X0071_LONGER_CCALF
  int       pos0 = 1;
  unsigned  mappedIdc = (idcVal == 0 ? pos0 : idcVal <= pos0 ? idcVal - 1 : idcVal);
  m_binEncoder.encodeBin((mappedIdc == 0) ? 0 : 1, Ctx::CcAlfFilterControlFlag(ctxt)); // ON/OFF flag is context coded
  if (mappedIdc > 0)
  {
    int val = (mappedIdc - 1);
    while (val)
    {
      m_binEncoder.encodeBinEP(1);
      val--;
    }
    if (mappedIdc < filterCount)
    {
      m_binEncoder.encodeBinEP(0);
    }
  }
#else
  m_binEncoder.encodeBin((idcVal == 0) ? 0 : 1, Ctx::CcAlfFilterControlFlag(ctxt));   // ON/OFF flag is context coded
  if ( idcVal > 0 )
  {
    int val = (idcVal - 1);
    while ( val )
    {
      m_binEncoder.encodeBinEP(1);
      val--;
    }
    if ( idcVal < filterCount )
    {
      m_binEncoder.encodeBinEP(0);
    }
  }
#endif
  DTRACE( g_trace_ctx, D_SYNTAX, "ccAlfFilterControlIdc() compID=%d pos=(%d,%d) ctxt=%d, filterCount=%d, idcVal=%d\n", compID, lumaPos.x, lumaPos.y, ctxt, filterCount, idcVal );
}
#if INTRA_TMP
void CABACWriter::tmp_flag(const CodingUnit& cu)
{
  if (!cu.Y().valid())
  {
    return;
  }
   
#if DIMD
  if (cu.dimdFlag)
  {
    return;
  }
#endif

  if (!cu.cs->sps->getUseIntraTMP())
  {
    return;
  }

  unsigned ctxId = DeriveCtx::CtxTmpFlag(cu);
  m_binEncoder.encodeBin(cu.tmpFlag, Ctx::TmpFlag(ctxId));
  DTRACE(g_trace_ctx, D_SYNTAX, "tmp_flag() pos=(%d,%d) mode=%d\n", cu.lumaPos().x, cu.lumaPos().y, cu.tmpFlag ? 1 : 0);
#if JVET_AD0086_ENHANCED_INTRA_TMP
  if (cu.tmpFlag)
  {
    unsigned ctxId_fusion = DeriveCtx::CtxTmpFusionFlag(cu);
    m_binEncoder.encodeBin(cu.tmpFusionFlag, Ctx::TmpFusion(ctxId_fusion));
    DTRACE(g_trace_ctx, D_SYNTAX, "tmp_fusion_flag() pos=(%d,%d) mode=%d\n", cu.lumaPos().x, cu.lumaPos().y,
           cu.tmpFusionFlag ? 1 : 0);
    if (cu.tmpFusionFlag)
    {
      m_binEncoder.encodeBin(cu.tmpIdx >= TMP_GROUP_IDX ? 1: 0, Ctx::TmpFusion(4));

      int tmpFusionIdx = cu.tmpIdx;
      tmpFusionIdx = tmpFusionIdx >=  TMP_GROUP_IDX ? tmpFusionIdx - TMP_GROUP_IDX: tmpFusionIdx;
      m_binEncoder.encodeBin(tmpFusionIdx ? 1: 0, Ctx::TmpFusion(5));
      if (tmpFusionIdx)
      {
        m_binEncoder.encodeBinEP(tmpFusionIdx > 1 ? 1 : 0);
      }
#if JVET_AG0136_INTRA_TMP_LIC
      m_binEncoder.encodeBin(cu.tmpLicFlag, Ctx::TmpLic(0));
#endif
      DTRACE(g_trace_ctx, D_SYNTAX, "tmp_fusion_idx() pos=(%d,%d) mode=%d\n", cu.lumaPos().x, cu.lumaPos().y, cu.tmpIdx);
    }
    else
    {
      if (cu.tmpIdx < 3)
      {
        m_binEncoder.encodeBin(1, Ctx::TmpIdx(0));
        if (cu.tmpIdx == 0)
        {
          m_binEncoder.encodeBin(1, Ctx::TmpIdx(1));
        }
        else
        {
          m_binEncoder.encodeBin(0, Ctx::TmpIdx(1));
          if (cu.tmpIdx == 1)
          {
            m_binEncoder.encodeBin(1, Ctx::TmpIdx(2));
          }
          else
          {
            m_binEncoder.encodeBin(0, Ctx::TmpIdx(2));
          }
        }
      }
      else
      {
        m_binEncoder.encodeBin(0, Ctx::TmpIdx(0));
        xWriteTruncBinCode(cu.tmpIdx - 3, MTMP_NUM - 3);
      }
      DTRACE(g_trace_ctx, D_SYNTAX, "tmp_idx() pos=(%d,%d) mode=%d\n", cu.lumaPos().x, cu.lumaPos().y, cu.tmpIdx);

#if !REMOVE_INTRATMP_FLM
      m_binEncoder.encodeBin(cu.tmpFlmFlag, Ctx::TmpFusion(3));
      DTRACE(g_trace_ctx, D_SYNTAX, "tmp_flm_flag() pos=(%d,%d) mode=%d\n", cu.lumaPos().x, cu.lumaPos().y,
             cu.tmpFlmFlag);
#endif
#if JVET_AG0136_INTRA_TMP_LIC
      if (!cu.tmpFlmFlag)
      {
        m_binEncoder.encodeBin(cu.tmpLicFlag, Ctx::TmpLic(0));
        DTRACE(g_trace_ctx, D_SYNTAX, "tmpLicFlag() pos=(%d,%d) mode=%d\n", cu.lumaPos().x, cu.lumaPos().y, cu.tmpLicFlag);
      }
#if !JVET_AH0200_INTRA_TMP_BV_REORDER
      if (!cu.tmpFlmFlag && !cu.tmpLicFlag)
#else
      if (!cu.tmpFlmFlag)
#endif
#else
      if (!cu.tmpFlmFlag)
#endif
      {
#if JVET_AH0200_INTRA_TMP_BV_REORDER
        if (cu.lwidth() * cu.lheight() <= TMP_SKIP_REFINE_THRESHOLD)
        {
          m_binEncoder.encodeBin( cu.tmpFracIdx > 0 ? 1 : 0, Ctx::TmpFlag( 7 ) );
        }

        DTRACE( g_trace_ctx, D_SYNTAX, "tmp_is_subpel() pos=(%d,%d) tmpFracIdx=%d\n", cu.lumaPos().x, cu.lumaPos().y, cu.tmpFracIdx );
#else
        m_binEncoder.encodeBin(cu.tmpIsSubPel != 0 ? 1 : 0, Ctx::TmpFlag(4));
        if (cu.tmpIsSubPel)
        {
          m_binEncoder.encodeBin(cu.tmpIsSubPel >= 2 ? 1 : 0, Ctx::TmpFlag(5));
          if (cu.tmpIsSubPel >= 2)
          {
            m_binEncoder.encodeBin(cu.tmpIsSubPel == 3 ? 1 : 0, Ctx::TmpFlag(6));
          }
          m_binEncoder.encodeBinsEP(cu.tmpSubPelIdx, 3);
        }
        DTRACE(g_trace_ctx, D_SYNTAX, "tmp_is_subpel() pos=(%d,%d) mode=%d\n", cu.lumaPos().x, cu.lumaPos().y, cu.tmpIsSubPel);
#endif
      }
    }
  }
#endif
}
#endif
void CABACWriter::mip_flag( const CodingUnit& cu )
{
  if( !cu.Y().valid() )
  {
    return;
  }
  if( !cu.cs->sps->getUseMIP() )
  {
    return;
  }

  unsigned ctxId = DeriveCtx::CtxMipFlag( cu );
  m_binEncoder.encodeBin(cu.mipFlag, Ctx::MipFlag(ctxId));
  DTRACE( g_trace_ctx, D_SYNTAX, "mip_flag() pos=(%d,%d) mode=%d\n", cu.lumaPos().x, cu.lumaPos().y, cu.mipFlag ? 1 : 0 );
}

void CABACWriter::mip_pred_modes( const CodingUnit& cu )
{
  if( !cu.Y().valid() )
  {
    return;
  }
  for( const auto &pu : CU::traversePUs( cu ) )
  {
    mip_pred_mode( pu );
  }
}

void CABACWriter::mip_pred_mode( const PredictionUnit& pu )
{
  m_binEncoder.encodeBinEP((pu.mipTransposedFlag ? 1 : 0));

  const int numModes = MatrixIntraPrediction::getNumModesMip(pu.Y());
  CHECKD(pu.intraDir[ChannelType::LUMA] < 0 || pu.intraDir[ChannelType::LUMA] >= numModes, "Invalid MIP mode");
  xWriteTruncBinCode(pu.intraDir[ChannelType::LUMA], numModes);

  DTRACE(g_trace_ctx, D_SYNTAX, "mip_pred_mode() pos=(%d,%d) mode=%d transposed=%d\n", pu.lumaPos().x, pu.lumaPos().y,
         pu.intraDir[ChannelType::LUMA], pu.mipTransposedFlag ? 1 : 0);
}

#if SIGN_PREDICTION
#if JVET_Y0141_SIGN_PRED_IMPROVE
struct SignCombInfo
{
  unsigned idx;
  bool     sign;
  bool     isSignPred;

  SignCombInfo(const bool _sign, const unsigned _idx, const bool _isPred)
    : idx(_idx), sign(_sign), isSignPred(_isPred) {}
};
#endif

void CABACWriter::codePredictedSigns( const TransformUnit &tu, ComponentID compID )
{
  if (compID >= tu.blocks.size())
  {
    return;
  }
  if (tu.jointCbCr)
  {
    if (!(tu.jointCbCr >> 1) && compID == COMPONENT_Cb)
    {
      return;
    }
    if ((tu.jointCbCr >> 1) && compID == COMPONENT_Cr)
    {
      return;
    }
  }
  if (!tu.blocks[compID].valid() || !TU::getCbf(tu, compID) || !TU::getDelayedSignCoding(tu, compID))
  {
    return;
  }

  const CtxSet* ctx = &Ctx::SignPred[to_underlying(toChannelType( compID ))];
  int ctxOffset = CU::isIntra( *tu.cu ) ? 0 : 2;
  const bool useSignPred = TU::getUseSignPred( tu, compID );

  CCoeffBuf       buff     = tu.getCoeffs(compID);
  CSignBuf        signBuff = tu.getCoeffSigns(compID);
  const TCoeff*   coeff    = buff.buf;
  const SignType* signs    = signBuff.buf;

#if JVET_Y0141_SIGN_PRED_IMPROVE
  CIdxBuf signScanIdxBuff = tu.getCoeffSignsScanIdx(compID);
  const unsigned *signScanIdx  = signScanIdxBuff.buf;
  uint32_t extAreaWidth  = std::min<uint32_t>(tu.blocks[compID].width, SIGN_PRED_FREQ_RANGE); // Area coded in the function
  uint32_t extAreaHeight = std::min<uint32_t>(tu.blocks[compID].height, SIGN_PRED_FREQ_RANGE);
#else
  constexpr uint32_t extAreaWidth = SIGN_PRED_FREQ_RANGE;
  constexpr uint32_t extAreaHeight = SIGN_PRED_FREQ_RANGE;
#endif

  if (!useSignPred)
  {
    for (uint32_t y = 0; y < extAreaHeight; y++)
    {
      for (uint32_t x = 0; x < extAreaWidth; x++)
      {
        TCoeff coef = coeff[x];
        if (coef && signs[x] != SignType::HIDDEN)
        {
          m_binEncoder.encodeBinEP(coef < 0 ? 1 : 0);
        }
      }
      coeff += buff.stride;
      signs += signBuff.stride;
    }
    return;
  }

#if JVET_Y0141_SIGN_PRED_IMPROVE
  bool     lfnstEnabled = TU::isLfnstAppliedToComponent(tu, compID);
  uint32_t extAreaSize  = lfnstEnabled ? SIGN_PRED_FREQ_RANGE_LFNST : tu.cs->sps->getSignPredArea();  // SP size
  uint32_t spAreaWidth  = std::min(tu.blocks[compID].width, extAreaSize); // Area coded using SP if used, otherwise = extArea
  uint32_t spAreaHeight = std::min(tu.blocks[compID].height, extAreaSize);

  // Encoder: sorting at writing, as the derived positions were sorted by level
  std::vector<SignCombInfo> signCombList;
  static_vector<uint32_t, SIGN_PRED_MAX_NUM> levelList;
  const int32_t maxNumPredSigns = lfnstEnabled ? std::min(SIGN_PRED_NUM_PRED_SIGN_LFNST, tu.cs->sps->getNumPredSigns())
                                               : tu.cs->sps->getNumPredSigns();
  for (uint32_t y = 0; y < spAreaHeight; y++)
  {
    for (uint32_t x = 0; x < spAreaWidth; x++)
    {
      TCoeff coef = coeff[x];
      if (coef)
      {
        SignType sign = signs[x];
        if (sign != SignType::HIDDEN)
        {
          if (sign == SignType::BYPASS)
          {
            const bool   curSign = coef < 0;
            unsigned     scanIdx = signScanIdx[x];
            signCombList.push_back({curSign, scanIdx, false});
          }
          else
          {
            const bool errSignPred =
              !(coef > 0 && sign == SignType::POSITIVE) &&
              !(coef < 0 && sign == SignType::NEGATIVE);
            unsigned     scanIdx = signScanIdx[x];
            signCombList.push_back({errSignPred, scanIdx, true});
          }
          if (levelList.size() < maxNumPredSigns)
          {
            levelList.push_back(abs(coef));
          }
        }
      }
    }
    coeff += buff.stride;
    signs += signBuff.stride;
    signScanIdx += signScanIdxBuff.stride;
  }
  std::stable_sort(signCombList.begin(), signCombList.end(), 
    [](const SignCombInfo& cand0, const SignCombInfo& cand1) { return (cand0.idx < cand1.idx); }
  );
  int numScanPos = 0;
  for (uint32_t idx = 0; idx < signCombList.size(); idx++)
  {
    if (signCombList[idx].isSignPred)
    {
      const bool errSignPred = signCombList[idx].sign;
      uint32_t   level       = levelList[numScanPos++];
      int        levOffset   = (level < 2) ? 0 : 1;
      m_binEncoder.encodeBin(errSignPred ? 1 : 0, (*ctx)(ctxOffset + levOffset));
    }
    else
    {
      const bool curSign = signCombList[idx].sign;
      m_binEncoder.encodeBinEP(curSign ? 1 : 0);
    }
  }
  if (spAreaWidth != extAreaWidth || spAreaHeight != extAreaHeight)
  {
    coeff = buff.buf;
    for (uint32_t y = 0; y < extAreaHeight; y++)
    {
      uint32_t startX = (y < spAreaHeight) ? spAreaWidth : 0;
      uint32_t endX   = extAreaWidth - 1;
      for (uint32_t x = startX; x <= endX; x++)
      {
        TCoeff coef = coeff[x];
        if (coef)
        {
          uint32_t curSign = (coef < 0) ? 1 : 0;
          m_binEncoder.encodeBinEP(curSign);
        }
      }
      coeff += buff.stride;
    }
  }
#else
  for( uint32_t y = 0; y < SIGN_PRED_FREQ_RANGE; y++ )
  {
    for( uint32_t x = 0; x < SIGN_PRED_FREQ_RANGE; x++ )
    {
      TCoeff coef = coeff[x];

      if( coef )
      {
        TCoeff sign = signs[x];
        if( sign != SignType::HIDDEN )
        {
          if( sign == SignType::BYPASS )
          {
            m_binEncoder.encodeBinEP( coef < 0 ? 1 : 0 );
          }
          else
          {
            uint32_t errSignPred = ( ( coef > 0 && sign == SignType::POSITIVE ) || ( coef < 0 && sign == SignType::NEGATIVE ) ) ? 0 : 1;
            uint32_t ctxId = ( x || y ) ? 1 : 0;
            m_binEncoder.encodeBin( errSignPred, ( *ctx )( ctxId + ctxOffset ) );
          }
        }
      }
    }
    coeff += buff.stride;
    signs += signBuff.stride;
  }
#endif
}
#endif

#if DIMD
void CABACWriter::dimd_flag( const CodingUnit& cu )
{
  if( !cu.Y().valid() || !cu.cs->sps->getUseDimd())
  {
    return;
  }

  unsigned ctxId = DeriveCtx::CtxDimdFlag( cu );
  m_binEncoder.encodeBin(cu.dimdFlag, Ctx::DimdFlag(ctxId));
  obic_flag(cu);
  DTRACE( g_trace_ctx, D_SYNTAX, "dimd_flag() pos=(%d,%d) mode=%d\n", cu.lumaPos().x, cu.lumaPos().y, cu.dimdFlag ? 1 : 0 );
}

void CABACWriter::obic_flag(const CodingUnit& cu )
{
  if (!cu.dimdFlag || !cu.Y().valid() || cu.predMode != MODE_INTRA || !isLuma(cu.chType))
  {
    return;
  }
  if (!CU::isObicAvail(cu))
  {
    return;
  }
  m_binEncoder.encodeBin(cu.obicFlag ? 1 : 0, Ctx::ObicFlag(0));
}
#endif

#if TIMD
void CABACWriter::cu_timd_flag( const CodingUnit& cu )
{
  if (!PU::isTimdApplicable(*cu.firstPU))
  {
    return;
  }

  unsigned ctxId = DeriveCtx::CtxTimdFlag(cu);
  m_binEncoder.encodeBin(cu.timdFlag, Ctx::TimdFlag(ctxId));
  DTRACE(g_trace_ctx, D_SYNTAX, "cu_timd_flag() ctx=%d pos=(%d,%d) timd=%d\n", ctxId, cu.lumaPos().x, cu.lumaPos().y, cu.timdFlag);

  cu_timd_merge_flag(cu);
}

void CABACWriter::cu_timd_merge_flag( const CodingUnit& cu )
{
  if (!cu.timdFlag)
  {
    return;
  }
  if (!PU::canTimdMerge(*cu.firstPU))
  {
    return;
  }
  int ctxId = cu.lwidth() * cu.lheight() >= 64 ? 0 : 1;
  m_binEncoder.encodeBin(cu.timdMrg ? 1 : 0, Ctx::TimdMrgFlag(ctxId));  
}
#endif

#if EIP
void CABACWriter::cu_eip_flag(const CodingUnit& cu)
{
  if (cu.timdFlag || cu.dimdFlag || !cu.Y().valid() || !isLuma(cu.chType))
  {
    return;
  }

  const bool bCanUseEip = getAllowedEip(cu, COMPONENT_Y) || getAllowedEipMerge(cu, COMPONENT_Y);
  if (bCanUseEip)
  {
    m_binEncoder.encodeBin(cu.eipFlag, Ctx::EipFlag(0));
    if (cu.eipFlag)
    {
      if (getAllowedEip(cu, COMPONENT_Y) && getAllowedEipMerge(cu, COMPONENT_Y))
      {
        m_binEncoder.encodeBin(cu.eipMerge, Ctx::EipFlag(1));
      }
      if(cu.eipMerge)
      {
        CHECK(cu.firstPU->intraDir[ChannelType::LUMA] >= NUM_EIP_MERGE_SIGNAL, "cu.firstPU->intraDir[0] >= NUM_EIP_MERGE_SIGNAL");
        unary_max_eqprob(cu.firstPU->intraDir[ChannelType::LUMA], NUM_EIP_MERGE_SIGNAL - 1);
      }
      else
      {
        CHECK(cu.firstPU->intraDir[ChannelType::LUMA] >= NUM_DERIVED_EIP, "cu.firstPU->intraDir[0] >= NUM_DERIVED_EIP");
        static_vector<EIPInfo, NUM_DERIVED_EIP> eipInfoList;
        m_binEncoder.encodeBin(cu.eipMmFlag, Ctx::EipFlag(2));
        int eipNum = getAllowedCurEip(cu, COMPONENT_Y, eipInfoList, cu.eipMmFlag);
        int eipIdx = cu.firstPU->intraDir[ChannelType::LUMA];

        if (eipNum > 1)
        {
          xWriteTruncBinCode(eipIdx, eipNum);
        }
      }
    }
  }
  DTRACE(g_trace_ctx, D_SYNTAX, "eip_flag() pos=(%d,%d) mode=%d\n", cu.lumaPos().x, cu.lumaPos().y, cu.eipFlag ? 1 : 0);
}
#endif

#if SGPM
void CABACWriter::sgpm_flag(const CodingUnit& cu)
{
  if (!cu.cs->sps->getUseSgpm())
  {
    return;
  }
  if (!(cu.lwidth() >= GEO_MIN_CU_SIZE_EX && cu.lheight() >= GEO_MIN_CU_SIZE_EX && cu.lwidth() <= GEO_MAX_CU_SIZE_EX
    && cu.lheight() <= GEO_MAX_CU_SIZE_EX && cu.lwidth() < 8 * cu.lheight() && cu.lheight() < 8 * cu.lwidth()
    && cu.lwidth() * cu.lheight() >= SGPM_MIN_PIX))
  {
    return;
  }

  if (cu.mipFlag
#if DIMD
    || cu.dimdFlag
#endif
#if TIMD
    || cu.timdFlag
#endif
    )
  {
    return;
  }
  if (!cu.Y().valid() || cu.predMode != MODE_INTRA || !isLuma(cu.chType))
  {
    return;
  }
  if (!(cu.lx() && cu.ly()))
  {
    return;
  }

  unsigned ctxId = DeriveCtx::CtxSgpmFlag(cu);
  m_binEncoder.encodeBin(cu.sgpmFlag, Ctx::SgpmFlag(ctxId));
  DTRACE(g_trace_ctx, D_SYNTAX, "sgpm_flag() pos=(%d,%d) ctx=%d sgpm_flag=%d\n", cu.lumaPos().x, cu.lumaPos().y, ctxId, cu.sgpmFlag);

  if (cu.sgpmFlag)
  {
    xWriteTruncBinCode(cu.sgpmIdx, SGPM_NUM);
    DTRACE(g_trace_ctx, D_SYNTAX, "sgpm_flag() pos=(%d,%d) sgpm_idx=%d\n", cu.lumaPos().x, cu.lumaPos().y, cu.sgpmIdx);
  }
}
#endif

#if ALF_IMPROVEMENT
void CABACWriter::codeAlfCtuFilterIndex(CodingStructure& cs, uint32_t ctuRsAddr, AlfMode m)
{
#else
void CABACWriter::codeAlfCtuFilterIndex(CodingStructure& cs, uint32_t ctuRsAddr, bool alfEnableLuma)
{
  if (!cs.sps->getALFEnabledFlag() || !alfEnableLuma)
  {
    return;
  }

  AlfMode *alfModes = cs.slice->getPic()->getAlfModes(COMPONENT_Y);

  AlfMode m = alfModes[ctuRsAddr];
  if (m == AlfMode::OFF)
  {
    return;
  }
#endif
  const int numAps = cs.slice->getNumAlfApsIdsLuma();

  const bool alfUseApsFlag = !isAlfLumaFixed(m);
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  if (numAps > 0 && cs.sps->getALFFixedFilterEnabledFlag())
#else
  if (numAps > 0)
#endif
  {
    m_binEncoder.encodeBin(alfUseApsFlag ? 1 : 0, Ctx::alfUseApsFlag());
  }
  if (alfUseApsFlag)
  {
#if ALF_IMPROVEMENT
    const uint32_t alfLumaPrevFilterIdx = alfLumaApsIdx(m);
#else
    const uint32_t alfLumaPrevFilterIdx = m - AlfMode::LUMA0;
#endif
    CHECK(alfLumaPrevFilterIdx >= numAps, "alfLumaPrevFilterIdx is too large");

    if (numAps > 1)
    {
      xWriteTruncBinCode(alfLumaPrevFilterIdx, numAps);
    }
  }
  else
  {
    const uint32_t alfLumaFixedFilterIdx = m - AlfMode::LUMA_FIXED0;
    xWriteTruncBinCode(alfLumaFixedFilterIdx, ALF_NUM_FIXED_FILTER_SETS);
  }
}

void CABACWriter::codeAlfCtuAlternatives( CodingStructure& cs, ChannelType channel, AlfParam* alfParam)
{
  if( isChroma( channel ) )
  {
    if (alfParam->enabledFlag[COMPONENT_Cb])
    {
      codeAlfCtuAlternatives( cs, COMPONENT_Cb, alfParam );
    }
    if (alfParam->enabledFlag[COMPONENT_Cr])
    {
      codeAlfCtuAlternatives( cs, COMPONENT_Cr, alfParam );
    }
  }
}

void CABACWriter::codeAlfCtuAlternatives( CodingStructure& cs, ComponentID compID, AlfParam* alfParam)
{
  if( compID == COMPONENT_Y )
  {
    return;
  }
  uint32_t numCTUs = cs.pcv->sizeInCtus;
  AlfMode *alfModes = cs.slice->getPic()->getAlfModes(compID);
#if ALF_IMPROVEMENT
  int numAlt = alfParam->numAlternativesChroma;
#endif
  for( int ctuIdx = 0; ctuIdx < numCTUs; ctuIdx++ )
  {
#if ALF_IMPROVEMENT
    AlfMode m = alfModes[ctuIdx];
    if (m != AlfMode::OFF)
#else
    if (alfModes[ctuIdx] != AlfMode::OFF)
#endif
    {
#if ALF_IMPROVEMENT
      codeAlfCtuAlternative( cs, ctuIdx, compID, numAlt, m - AlfMode::CHROMA0 );
#else
      codeAlfCtuAlternative( cs, ctuIdx, compID, alfParam );
#endif
    }
  }
}

#if ALF_IMPROVEMENT
void CABACWriter::codeAlfCtuAlternative( CodingStructure& cs, uint32_t ctuRsAddr, const int compIdx, int numAlts, int altIdx )
{
  if( numAlts <= 1 )
  {
    return;
  }

  CHECK( altIdx >= numAlts, "Invalid ALF mode" );

  for( int i = 0; i < altIdx; ++i )
  {
    m_binEncoder.encodeBin(1, Ctx::ctbAlfAlternative(compIdx));
  }
  if( altIdx < numAlts-1 )
  {
    m_binEncoder.encodeBin(0, Ctx::ctbAlfAlternative(compIdx));
  }
}
#else
void CABACWriter::codeAlfCtuAlternative( CodingStructure& cs, uint32_t ctuRsAddr, const int compIdx, const AlfParam* alfParam )
{
  if( compIdx == COMPONENT_Y )
  {
    return;
  }
  int apsIdx = alfParam ? 0 : cs.slice->getAlfApsIdChroma();
  const AlfParam& alfParamRef = alfParam ? (*alfParam) : cs.slice->getAlfAPSs()[apsIdx]->getAlfAPSParam();

  if( alfParam || (cs.sps->getALFEnabledFlag() && cs.slice->getAlfEnabledFlag( (ComponentID)compIdx )) )
  {
    AlfMode *alfModes = cs.slice->getPic()->getAlfModes(compIdx);

    if (alfModes[ctuRsAddr] != AlfMode::OFF)
    {
      const int numAlts = alfParamRef.numAlternativesChroma;
      const int numOnes = alfModes[ctuRsAddr] - AlfMode::CHROMA0;
      CHECK(numOnes >= numAlts, "Invalid ALF mode");
      for( int i = 0; i < numOnes; ++i )
      {
        m_binEncoder.encodeBin(1, Ctx::ctbAlfAlternative(compIdx - 1));
      }
      if( numOnes < numAlts-1 )
      {
        m_binEncoder.encodeBin(0, Ctx::ctbAlfAlternative(compIdx - 1));
      }
    }
  }
}
#endif
#if NN_LF_UNIFIED
void CABACWriter::writeNnlfUnifiedParameters(const CodingStructure& cs)
{
  // signal parameter id of each block
  NNFilterUnified::FilterParameters &prm = cs.picture->m_picprm;
  
  int cpt = 0;
  int prmNum = prm.prmNum;
  
  if( prm.sprm.mode < prmNum ) // no block level signalling
  {
    return;
  }
    
  for (int y = 0; y < prm.numBlocksHeight; ++y)
  {
    for (int x = 0; x < prm.numBlocksWidth; ++x, ++cpt)
    {
      int code = prm.prmId[cpt];

      m_binEncoder.encodeBin( code != -1, Ctx::nnlfUnifiedParams( 0 ) );
      
      if (prmNum > 1 && code != -1)
      {
        m_binEncoder.encodeBin( code == 0, Ctx::nnlfUnifiedParams( 1 ) );
      }
      if (prmNum > 2 && code > 0)
      {
        xWriteTruncBinCode(code - 1, prmNum - 1);
      }
    }
  }
  
}
#if JVET_AK0093_NON_NORMATIVE_TDO
void CABACWriter::computeCostNnlfUnifiedParameters(const CodingStructure& cs, const std::vector<int>& bsFilteringBlocks)
{
  NNFilterUnified::FilterParameters& prm = cs.picture->m_picprm;

  int cpt = 0;
  int prmNum = prm.prmNum;
  for (int y = 0; y < prm.numBlocksHeight; ++y)
  {
    for (int x = 0; x < prm.numBlocksWidth; ++x, ++cpt)
    {
      int code = bsFilteringBlocks[cpt];

      m_binEncoder.encodeBin(code != -1, Ctx::nnlfUnifiedParams(0));

      if (prmNum > 1 && code != -1)
      {
        m_binEncoder.encodeBin(code == 0, Ctx::nnlfUnifiedParams(1));
      }
      if (prmNum > 2 && code > 0)
      {
        xWriteTruncBinCode(code - 1, prmNum - 1);
      }
    }
  }
}
#endif
#endif


#if JVET_AA0070_RRIBC
void CABACWriter::rribc_data(const CodingUnit& cu)
{
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if (!cu.cs->sps->getUseRRIbc() || !CU::isIBC(cu) || cu.firstPU->mergeFlag)
#else
  if (!CU::isIBC(cu) || cu.firstPU->mergeFlag)
#endif
  {
    return;
  }

  unsigned ctxId = DeriveCtx::CtxRribcFlipType(cu);
  m_binEncoder.encodeBin(cu.rribcFlipType > 0, Ctx::rribcFlipType(ctxId));
  if (cu.rribcFlipType)
  {
    CHECK(cu.rribcFlipType != 1 && cu.rribcFlipType != 2, "cu.rribcFlipType != 1 && cu.rribcFlipType != 2");
    m_binEncoder.encodeBin(cu.rribcFlipType >> 1, Ctx::rribcFlipType(3));
  }
  DTRACE(g_trace_ctx, D_SYNTAX, "rribc_data() rribcFlipType = %d\n", cu.rribcFlipType);
}
#endif

#if AMVP_MERGE_MODE
void CABACWriter::amvpMerge_mode(const PredictionUnit& pu)
{
  if (PU::isBipredRestriction(pu))
  {
    return;
  }
  if (pu.amvpMergeModeFlag[0] || pu.amvpMergeModeFlag[1])
  {
    m_binEncoder.encodeBin(1, Ctx::amFlagState(0));
    if (pu.cu->cs->picHeader->getMvdL1ZeroFlag() == false)
    {
      if (pu.amvpMergeModeFlag[REF_PIC_LIST_0])
      {
        m_binEncoder.encodeBinEP(0);
      }
      else
      {
        m_binEncoder.encodeBinEP(1);
      }
    }
  }
  else
  {
    if (pu.cu->slice->getUseAmvpMergeMode())
    {
      m_binEncoder.encodeBin(0, Ctx::amFlagState(0));
    }
  }
}
#endif

#if INTER_LIC
void CABACWriter::cu_lic_flag(const CodingUnit& cu)
{
  if (CU::isLICFlagPresent(cu))
  {
    m_binEncoder.encodeBin(cu.licFlag ? 1 : 0, Ctx::LICFlag(0));
    DTRACE(g_trace_ctx, D_SYNTAX, "cu_lic_flag() lic_flag=%d\n", cu.licFlag ? 1 : 0);
  }
}
#endif

#if TMRL
void CABACWriter::cuTmrlFlag(const CodingUnit& cu)
{
  const PredictionUnit* pu = cu.firstPU;
  int ctxOffset = 0;
  int ctx = Ctx::TmrlDerive(ctxOffset++);
  m_binEncoder.encodeBin(cu.tmrlFlag, ctx);
  DTRACE(g_trace_ctx, D_SYNTAX, "cu_tmrl_flag() ctx=%d pos=(%d,%d) tmrl=%d\n", ctx, cu.lumaPos().x, cu.lumaPos().y, cu.tmrlFlag);
  if (cu.tmrlFlag)
  {
    const int maxNumCtxBins = (MRL_LIST_SIZE / MRL_IDX_RICE_CODE_DIVISOR) - 1;
    int mrlIdxPrefix = cu.tmrlListIdx / MRL_IDX_RICE_CODE_DIVISOR;
    for (int val = 0; val < maxNumCtxBins; val++)
    {
      unsigned int bin = (val == mrlIdxPrefix ? 0 : 1);
      m_binEncoder.encodeBin(bin, Ctx::TmrlDerive(ctxOffset++));
      if (!bin)
      {
        break;
      }
    }

    uint32_t mrlIdxSuffix = uint32_t(cu.tmrlListIdx & (MRL_IDX_RICE_CODE_DIVISOR - 1));
    const int ctxPrefix = Ctx::TmrlDerive(maxNumCtxBins + 1);
    m_binEncoder.encodeBin((mrlIdxSuffix & 1), ctxPrefix);
    const int ctxSuffix = Ctx::TmrlDerive(maxNumCtxBins + 2);
    m_binEncoder.encodeBin(((mrlIdxSuffix >> 1) & 1), ctxSuffix);
    DTRACE(g_trace_ctx, D_SYNTAX, "cu_tmrl_idx() ctx=%d,%d pos=(%d,%d) tmrlidx=%d\n",
           ctxPrefix, ctxSuffix, cu.lumaPos().x, cu.lumaPos().y, cu.tmrlListIdx);
  }
  else
  {
    CHECK(pu->multiRefIdx, "?");
  }
}
#endif

#if TMRL_CHROMA
void CABACWriter::intraChromaTmrl(const PredictionUnit& pu)
{
  const auto ctx = Ctx::ChromaTmrlFlag();
  m_binEncoder.encodeBin(pu.chromaTmrlFlag ? 1 : 0, ctx);
  if (pu.chromaTmrlFlag)
  {
    CHECK(pu.chromaTmrlIdx >= CHROMA_TMRL_LIST_SIZE, "Chroma tmrl index out of bounds");
    unary_max_eqprob(pu.chromaTmrlIdx, CHROMA_TMRL_LIST_SIZE - 1);
  }
  DTRACE(g_trace_ctx, D_SYNTAX, "intraChromaTmrl() ctx=%d pos=(%d,%d) chromaTmrlFlag=%d chromaTmrlIdx=%d\n",
         ctx, pu.block(ChannelType::CHROMA).x, pu.block(ChannelType::CHROMA).y,
         pu.chromaTmrlFlag ? 1 : 0, pu.chromaTmrlIdx);
}
#endif

#if INTER_CCCM
void CABACWriter::interCccm(const TransformUnit& tu)
{
  if (TU::interCccmAllowed(tu))
  {
    m_binEncoder.encodeBin(tu.interCccm > 0 ? 1 : 0, Ctx::InterCccmFlag(0));
    DTRACE(g_trace_ctx, D_SYNTAX, "inter_cccm() pos=(%d,%d) inter_cccm_flag=%d\n", tu.lumaPos().x, tu.lumaPos().y, tu.interCccm > 0 ? 1 : 0);
  }
}
#endif
#if JVET_AK0065_TALF
void CABACWriter::codeTAlfFilterControlIdc(TAlfCtbParam curControl, CodingStructure& cs, const ComponentID compID, const int curIdx, const TAlfCtbParam* filterControlIdc, Position lumaPos, const int filterCount, const int numSets, const bool newFilters)
{
  CHECK(curControl.filterIdx >= filterCount, "curControl.filterIdx >= filterCount");
  const uint32_t curSliceIdx = cs.slice->getIndependentSliceIdx();
  const uint32_t curTileIdx = cs.pps->getTileIdx(lumaPos);
  Position       leftLumaPos = lumaPos.offset(-(int)cs.pcv->maxCUWidth, 0);
  Position       aboveLumaPos = lumaPos.offset(0, -(int)cs.pcv->maxCUWidth);
  bool           leftAvail = cs.getCURestricted(leftLumaPos, lumaPos, curSliceIdx, curTileIdx, ChannelType::LUMA) ? true : false;
  bool           aboveAvail = cs.getCURestricted(aboveLumaPos, lumaPos, curSliceIdx, curTileIdx, ChannelType::LUMA) ? true : false;
  int            ctxId = 0;
  if (leftAvail)
  {
    ctxId += (filterControlIdc[curIdx - 1].enabledFlag ? 1 : 0);
  }
  if (aboveAvail)
  {
    ctxId += (filterControlIdc[curIdx - cs.pcv->widthInCtus].enabledFlag ? 1 : 0);
  }
  if (newFilters)
  {
    ctxId += 3;
  }
  m_binEncoder.encodeBin(curControl.enabledFlag, Ctx::TAlfFilterControlFlag(ctxId)); // ON/OFF flag is context coded
  if (curControl.enabledFlag)
  {
    if (numSets > 1 && !newFilters)
    {
        unary_max_eqprob(curControl.setIdx, numSets - 1);
    }
    if (filterCount > 1)
    {
        unary_max_eqprob(curControl.filterIdx, filterCount - 1);
    }
  }
}
#endif
#if JVET_AL0153_ALF_CCCM
void CABACWriter::lfCccm(const CodingStructure& cs, const uint32_t ctuRsAddr)
{
  if (!cs.sps->getLfCccmEnabledFlag())
  {
    return;
  }
  if (!cs.slice->getLfCccmEnabledFlag())
  {
    return;
  }
  if (ctuRsAddr == 0 && !cs.slice->isIntra() && cs.slice->lfCccmGetReferencePicture())
  {
    m_binEncoder.encodeBin(cs.slice->m_lfCccmFrameLevelInherit ? 1 : 0, Ctx::LfCccmFlag(1));
  }
  if (cs.slice->m_lfCccmFrameLevelInherit)
  {
    return;
  }
  m_binEncoder.encodeBin(cs.slice->m_lfCccmEnabled.at(ctuRsAddr) ? 1 : 0, Ctx::LfCccmFlag(0));
  if (cs.slice->m_lfCccmEnabled.at(ctuRsAddr))
  {
    const int nCand = (int)cs.slice->lfCccmGetMergeCandidates(ctuRsAddr).size();
    if (nCand)
    {
      m_binEncoder.encodeBin(cs.slice->m_lfCccmCTUMerge.at(ctuRsAddr) ? 1 : 0, Ctx::LfCccmFlag(2));
      if (cs.slice->m_lfCccmCTUMerge.at(ctuRsAddr) && nCand > 1)
      {
        m_binEncoder.encodeBin(cs.slice->m_lfCccmCTUMerge.at(ctuRsAddr) == 3 ? 1 : 0, Ctx::LfCccmFlag(3));
      }
      if (cs.slice->m_lfCccmCTUMerge.at(ctuRsAddr))
      {
        return;
      }
    }

    m_binEncoder.encodeBin(cs.slice->m_lfCccmWindowSizeIndex.at(ctuRsAddr) & 1, Ctx::LfCccmFlag(4));
    m_binEncoder.encodeBin((cs.slice->m_lfCccmWindowSizeIndex.at(ctuRsAddr) >> 1) & 1, Ctx::LfCccmFlag(5));
    m_binEncoder.encodeBin((cs.slice->m_lfCccmWindowSizeIndex.at(ctuRsAddr) >> 2) & 1, Ctx::LfCccmFlag(6));

    m_binEncoder.encodeBin(cs.slice->m_lfCccmModelType.at(ctuRsAddr) & 1, Ctx::LfCccmFlag(7));
    m_binEncoder.encodeBin((cs.slice->m_lfCccmModelType.at(ctuRsAddr) >> 1) & 1, Ctx::LfCccmFlag(8));
    m_binEncoder.encodeBin((cs.slice->m_lfCccmModelType.at(ctuRsAddr) >> 2) & 1, Ctx::LfCccmFlag(9));
  }
}
#endif
#if ADAPT_DMVR
void CABACWriter::bm_merge_flag(const PredictionUnit& pu)
{
  if (!PU::isBMMergeFlagCoded(pu))
  {
    return;
  }

  unsigned ctxId = DeriveCtx::CtxBMMrgFlag(*pu.cu);
  m_binEncoder.encodeBin(pu.bmMergeFlag, Ctx::BMMergeFlag(ctxId));
  if (pu.bmMergeFlag)
  {
    CHECK(pu.bmDir != 1 && pu.bmDir != 2, "pu.bmDir != 1 && pu.bmDir != 2");
    m_binEncoder.encodeBin(pu.bmDir >> 1, Ctx::BMMergeFlag(3));
  }

  DTRACE(g_trace_ctx, D_SYNTAX, "bm_merge_flag() bmMergeFlag=%d, bmDir = %d\n", pu.bmMergeFlag ? 1 : 0, pu.bmDir);
}
#endif

//! \}
