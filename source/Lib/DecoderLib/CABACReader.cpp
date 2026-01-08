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

/** \file     CABACReader.cpp
 *  \brief    Reader for low level syntax
 */

#include "CABACReader.h"

#include "CommonLib/CodingStructure.h"
#include "CommonLib/TrQuant.h"
#include "CommonLib/UnitTools.h"
#include "CommonLib/SampleAdaptiveOffset.h"
#include "CommonLib/dtrace_next.h"
#include "CommonLib/Picture.h"
#include "CommonLib/MatrixIntraPrediction.h"

#if RExt__DECODER_DEBUG_BIT_STATISTICS
#include "CommonLib/CodingStatistics.h"
#endif

#if RExt__DECODER_DEBUG_BIT_STATISTICS
#define RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET(x)                                                               \
  const CodingStatisticsClassType CSCT(x);                                                                             \
  m_binDecoder.set(CSCT)
#define RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET2(x, y)                                                           \
  const CodingStatisticsClassType CSCT(x, y);                                                                          \
  m_binDecoder.set(CSCT)
#define RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET_SIZE(x, s)                                                       \
  const CodingStatisticsClassType CSCT(x, s.width, s.height);                                                          \
  m_binDecoder.set(CSCT)
#define RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET_SIZE2(x, s, z)                                                   \
  const CodingStatisticsClassType CSCT(x, s.width, s.height, z);                                                       \
  m_binDecoder.set(CSCT)
#define RExt__DECODER_DEBUG_BIT_STATISTICS_SET(x) m_binDecoder.set(x);
#else
#define RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET(x)
#define RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET2(x,y)
#define RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET_SIZE(x,s)
#define RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET_SIZE2(x,s,z)
#define RExt__DECODER_DEBUG_BIT_STATISTICS_SET(x)
#endif

#if JVET_AG0196_CABAC_RETRAIN
namespace CabacRetrain
{
  extern SliceType sliceReport;
}
#endif

void CABACReader::initCtxModels( Slice& slice )
{
  SliceType sliceType  = slice.getSliceType();
  int       qp         = slice.getSliceQp();
  if( slice.getPPS()->getCabacInitPresentFlag() && slice.getCabacInitFlag() )
  {
    switch( sliceType )
    {
    case P_SLICE:           // change initialization table to B_SLICE initialization
      sliceType = B_SLICE;
      break;
    case B_SLICE:           // change initialization table to P_SLICE initialization
      sliceType = P_SLICE;
      break;
    default     :           // should not occur
      THROW( "Invalid slice type" );
      break;
    }
  }
#if JVET_AH0176_LOW_DELAY_B_CTX
  if (sliceType == B_SLICE && slice.getCheckLDC())
  {
    sliceType = L_SLICE;
  }
#endif
  m_binDecoder.reset(qp, (int) sliceType);
  m_binDecoder.setBaseLevel(slice.getRiceBaseLevel());
  m_binDecoder.riceStatReset(slice.getSPS()->getBitDepth(ChannelType::LUMA),
                             slice.getSPS()->getSpsRangeExtension().getPersistentRiceAdaptationEnabledFlag());

#if JVET_AG0196_CABAC_RETRAIN
  slice.setCabacInitSliceType(sliceType);
#endif
#if JVET_Z0135_TEMP_CABAC
  if (slice.getSPS()->getTempCabacInitMode())
  {
    m_CABACDataStore->loadCtxStates(&slice, getCtx());
  }
#endif
#if JVET_AG0196_CABAC_RETRAIN
  CabacRetrain::sliceReport = slice.getCabacInitSliceType();
#endif
}


//================================================================================
//  clause 7.3.8.1
//--------------------------------------------------------------------------------
//    bool  terminating_bit()
//    void  remaining_bytes( noTrailingBytesExpected )
//================================================================================

bool CABACReader::terminating_bit()
{
  if (m_binDecoder.decodeBinTrm())
  {
    m_binDecoder.finish();
#if RExt__DECODER_DEBUG_BIT_STATISTICS
    CodingStatistics::IncrementStatisticEP(STATS__TRAILING_BITS, m_bitstream->readOutTrailingBits(), 0);
#else
    m_bitstream->readOutTrailingBits();
#endif
    return true;
  }
  return false;
}

#if JVET_AI0087_BTCUS_RESTRICTION 
bool CABACReader::isLumaNonBoundaryCu(const Partitioner& partitioner, SizeType picWidth, SizeType picHeight)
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
void CABACReader::setBtFirstPart(const Partitioner& partitioner, SizeType blockSize, CodingStructure& cs, PartSplit setValue)
{
  if (blockSize == 128)
  {
    cs.btFirstPartDecs[0] = setValue;
  }
  else if (blockSize == 64)
  {
    cs.btFirstPartDecs[1] = setValue;
  }
  else if (blockSize == 32)
  {
    cs.btFirstPartDecs[2] = setValue;
  }
  else if (blockSize == 16)
  {
    cs.btFirstPartDecs[3] = setValue;
  }
}
#endif

void CABACReader::remaining_bytes( bool noTrailingBytesExpected )
{
  if( noTrailingBytesExpected )
  {
    CHECK(0 != m_bitstream->getNumBitsLeft(), "Bits left when not supposed");
  }
  else
  {
    while (m_bitstream->getNumBitsLeft())
    {
      unsigned trailingNullByte = m_bitstream->readByte();
      if( trailingNullByte != 0 )
      {
        THROW( "Trailing byte should be '0', but has a value of " << std::hex << trailingNullByte << std::dec << "\n" );
      }
    }
  }
}

//================================================================================
//  clause 7.3.8.2
//--------------------------------------------------------------------------------
//    void  coding_tree_unit( cs, area, qpL, qpC, ctuRsAddr )
//================================================================================

void CABACReader::coding_tree_unit(CodingStructure &cs, const UnitArea &area, EnumArray<int, ChannelType> &qps,
                                   unsigned ctuRsAddr)
{
  DTRACE(g_trace_ctx, D_SYNTAX, "coding_tree_unit() pos=(%d,%d)\n", area.lx(), area.ly());
  CUCtx           cuCtx(qps[ChannelType::LUMA]);
  QTBTPartitioner partitioner;

  partitioner.initCtu(area, ChannelType::LUMA, *cs.slice);
#if JVET_AI0087_BTCUS_RESTRICTION 
  std::memset(cs.btFirstPartDecs, 0, sizeof(cs.btFirstPartDecs));
#endif
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  cs.treeType = partitioner.treeType = TREE_D;
  cs.modeType = partitioner.modeType = MODE_TYPE_ALL;
#endif

#if NN_LF_UNIFIED
  if (cs.sps->getNnlfUnifiedEnabledFlag() && ctuRsAddr == 0)
  {
    readNnlfUnifiedParameters(cs);
  }
#endif

  sao( cs, ctuRsAddr );
#if CCSAO
  if (cs.sps->getCCSAOEnabledFlag())
  {
    for ( int compIdx = 0; compIdx < getNumberValidComponents( cs.pcv->chrFormat ); compIdx++ )
    {
      if (cs.slice->m_ccSaoComParam.enabled[compIdx] && cs.slice->m_ccSaoComParam.reusePrv[compIdx] != CCSAO_REUSE_PARAM_CTU)
      {
        const int setNum = cs.slice->m_ccSaoComParam.setNum[compIdx];

        const int      ry = ctuRsAddr / cs.pcv->widthInCtus;
        const int      rx = ctuRsAddr % cs.pcv->widthInCtus;
        const Position lumaPos(rx * cs.pcv->maxCUWidth, ry * cs.pcv->maxCUHeight);

        ccSaoControlIdc(cs, ComponentID(compIdx), ctuRsAddr, cs.slice->m_ccSaoControl[compIdx], lumaPos, setNum);
        // Allocated ccSaoControl in ParseCcSao, assigned here
        g_ccSaoPrvParam[compIdx][0].ccSaoControl[ctuRsAddr] = cs.slice->m_ccSaoControl[compIdx][ctuRsAddr];
      }
      else if (cs.slice->m_ccSaoComParam.enabled[compIdx])  // && CCSAO_REUSE_PARAM_CTU
      {
        // load ccSaoControl
        int prvId = cs.slice->m_ccSaoComParam.reusePrvId[compIdx];
        cs.slice->m_ccSaoControl[compIdx][ctuRsAddr] = g_ccSaoPrvParam[compIdx][prvId].ccSaoControl[ctuRsAddr];
      }
      else
      {
        cs.slice->m_ccSaoControl[compIdx][ctuRsAddr] = 0;
      }
    }
  }
#endif
#if JVET_AL0153_ALF_CCCM
  lfCccm(cs, ctuRsAddr);
#endif
  if (cs.sps->getALFEnabledFlag() && (cs.slice->getAlfEnabledFlag(COMPONENT_Y)))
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

    for( int compIdx = 0; compIdx < MAX_NUM_COMPONENT; compIdx++ )
    {
      ComponentID compID = (ComponentID)compIdx;
      if (cs.slice->getAlfEnabledFlag(compID))
      {
        AlfMode *alfModes = cs.slice->getPic()->getAlfModes(compIdx);
        int ctx = 0;
        ctx += leftCTUAddr > -1 ? (alfModes[leftCTUAddr] != AlfMode::OFF ? 1 : 0) : 0;
        ctx += aboveCTUAddr > -1 ? (alfModes[aboveCTUAddr] != AlfMode::OFF ? 1 : 0) : 0;
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
        bool enabled = false;
        if (compID == COMPONENT_Y || (compID != COMPONENT_Y && !cs.slice->getAlfReuseFlag(compID)))
        {
          RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET(STATS__CABAC_BITS__ALF);
          enabled = m_binDecoder.decodeBin(Ctx::ctbAlfFlag(compIdx * 3 + ctx)) != 0;
        }
#else
        RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET(STATS__CABAC_BITS__ALF);
        const bool enabled = m_binDecoder.decodeBin(Ctx::ctbAlfFlag(compIdx * 3 + ctx)) != 0;
#endif

        if (!enabled)
        {
          alfModes[ctuRsAddr] = AlfMode::OFF;
        }
        else
        {
          if (isLuma(compID))
          {
            readAlfCtuFilterIndex(cs, ctuRsAddr);
#if ALF_IMPROVEMENT
            AlfMode m = cs.slice->getPic()->getAlfModes(COMPONENT_Y)[ctuRsAddr];
            if (m != AlfMode::OFF && !isAlfLumaFixed(m))
            {
              int apsIdx = cs.slice->getAlfApsIdsLuma()[alfLumaApsIdx(m)];
              const int numAlts = cs.slice->getAlfAPSs()[apsIdx]->getAlfAPSParam().numAlternativesLuma;
              uint8_t decoded = 0;
              while (decoded < numAlts - 1 && m_binDecoder.decodeBin(Ctx::ctbAlfAlternative(COMPONENT_Y)))
              {
                ++decoded;
              }
              alfModes[ctuRsAddr] = AlfMode::LUMA0 + alfLumaApsIdx(m) * ALF_MAX_NUM_ALTERNATIVES_LUMA + decoded;
            }
#endif
          }
          else
          {
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
            if (!cs.slice->getAlfReuseFlag(compID))
            {
#endif
            const int apsIdx = cs.slice->getAlfApsIdChroma();
            CHECK(cs.slice->getAlfAPSs()[apsIdx] == nullptr, "APS not initialized");
            const AlfParam &alfParam = cs.slice->getAlfAPSs()[apsIdx]->getAlfAPSParam();
            const int       numAlts  = alfParam.numAlternativesChroma;

            uint8_t decoded = 0;
#if ALF_IMPROVEMENT
            while (decoded < numAlts - 1 && m_binDecoder.decodeBin(Ctx::ctbAlfAlternative(compIdx)))
#else
            while (decoded < numAlts - 1 && m_binDecoder.decodeBin(Ctx::ctbAlfAlternative(compIdx - 1)))
#endif
            {
              ++ decoded;
            }

            alfModes[ctuRsAddr] = AlfMode::CHROMA0 + decoded;
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
            }
#endif
          }
        }
      }
    }
  }
  if (cs.sps->getCCALFEnabledFlag())
  {
    for ( int compIdx = 1; compIdx < getNumberValidComponents( cs.pcv->chrFormat ); compIdx++ )
    {
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
      if (cs.slice->m_ccAlfFilterParam.ccAlfFilterEnabled[compIdx - 1] && (!cs.slice->getCcalfReuseFlag(ComponentID(compIdx))))
#else
      if (cs.slice->m_ccAlfFilterParam.ccAlfFilterEnabled[compIdx - 1])
#endif
      {
        const int filterCount = cs.slice->m_ccAlfFilterParam.ccAlfFilterCount[compIdx - 1];

        const int ry = ctuRsAddr / cs.pcv->widthInCtus;
        const int rx = ctuRsAddr % cs.pcv->widthInCtus;

        const Position lumaPos(rx * cs.pcv->maxCUWidth, ry * cs.pcv->maxCUHeight);

        ccAlfFilterControlIdc(cs, ComponentID(compIdx), ctuRsAddr, cs.slice->m_ccAlfFilterControl[compIdx - 1], lumaPos,
                              filterCount);
      }
    }
  }

#if JVET_AK0065_TALF
  const TAlfControl talfControl = cs.slice->getTAlfControl();
  if (cs.sps->getUseTAlf() && talfControl.enabledFlag)
  {
    const int    ry = ctuRsAddr / cs.pcv->widthInCtus;
    const int    rx = ctuRsAddr % cs.pcv->widthInCtus;
    const Position lumaPos(rx * cs.pcv->maxCUWidth, ry * cs.pcv->maxCUHeight);
    readTAlfFilterControlIdc(cs, COMPONENT_Y, ctuRsAddr, cs.slice->m_tAlfCtbControl, lumaPos);
  }
#endif

#if TU_256
  if (CS::isDualITree(cs) && isChromaEnabled(cs.pcv->chrFormat) && cs.pcv->maxCUWidth > std::min<int>( MAX_TB_SIZEY, MAX_INTRA_SIZE ))
#else
  if (CS::isDualITree(cs) && isChromaEnabled(cs.pcv->chrFormat) && cs.pcv->maxCUWidth > 64)
#endif
  {
    QTBTPartitioner chromaPartitioner;
    chromaPartitioner.initCtu(area, ChannelType::CHROMA, *cs.slice);
    CUCtx cuCtxChroma(qps[ChannelType::CHROMA]);
    coding_tree(cs, partitioner, cuCtx, &chromaPartitioner, &cuCtxChroma);
    qps[ChannelType::LUMA]   = cuCtx.qp;
    qps[ChannelType::CHROMA] = cuCtxChroma.qp;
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

  DTRACE_COND( ctuRsAddr == 0, g_trace_ctx, D_QP_PER_CTU, "\n%4d %2d", cs.picture->poc, cs.slice->getSliceQpBase() );
  DTRACE(g_trace_ctx, D_QP_PER_CTU, " %3d", qps[ChannelType::LUMA] - cs.slice->getSliceQpBase());
}
#if NN_LF_UNIFIED
void CABACReader::readNnlfUnifiedParameters( CodingStructure& cs )
{
  // parse parameter id of each block
  NNFilterUnified::FilterParameters& prm = cs.picture->m_picprm;
  const NNFilterUnified::SliceParameters& sprm = cs.picture->slices[0]->getNnlfUnifiedParameters();
  int cpt = 0;
  int prmNum = prm.prmNum;
  for( int y = 0; y < prm.numBlocksHeight; ++y )
  {
    for( int x = 0; x < prm.numBlocksWidth; ++x, ++cpt )
    {
      if( sprm.mode < prmNum )
      {
        prm.prmId[cpt] = sprm.mode;
        continue;
      }

      bool useNnlf, useFirstParam = false;
      useNnlf = m_binDecoder.decodeBin( Ctx::nnlfUnifiedParams( 0 ) );

      if( prmNum == 1 )
      {
        prm.prmId[cpt] = useNnlf ? 0 : -1;
      }
      else if( !useNnlf )
      {
        prm.prmId[cpt] = -1;
      }
      else
      {
        useFirstParam = m_binDecoder.decodeBin( Ctx::nnlfUnifiedParams( 1 ) );
        if( prmNum == 2 )
        {
          prm.prmId[cpt] = useFirstParam ? 0 : 1;
        }
        else if( useFirstParam )
        {
          prm.prmId[cpt] = 0;
        }
        else
        {
          uint32_t nnlfPrmIdMinus1 = 0;
          xReadTruncBinCode( nnlfPrmIdMinus1, prmNum - 1 );
          prm.prmId[cpt] = nnlfPrmIdMinus1 + 1;
        }
      }
    }
  }
}
#endif
void CABACReader::readAlfCtuFilterIndex(CodingStructure& cs, unsigned ctuRsAddr)
{
  const int  numAps        = cs.slice->getNumAlfApsIdsLuma();
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  bool alfUseApsFlag = numAps > 0;
  if (cs.sps->getALFFixedFilterEnabledFlag() && alfUseApsFlag)
  {
    alfUseApsFlag = m_binDecoder.decodeBin(Ctx::alfUseApsFlag()) != 0;
  }
#else
  const bool alfUseApsFlag = numAps > 0 && m_binDecoder.decodeBin(Ctx::alfUseApsFlag()) != 0;
#endif

  AlfMode m;
  if (alfUseApsFlag)
  {
    uint32_t alfLumaPrevFilterIdx = 0;
    if (numAps > 1)
    {
      xReadTruncBinCode(alfLumaPrevFilterIdx, numAps);
    }
#if ALF_IMPROVEMENT
    m = AlfMode::LUMA0 + alfLumaPrevFilterIdx * ALF_MAX_NUM_ALTERNATIVES_LUMA;
#else
    m = AlfMode::LUMA0 + alfLumaPrevFilterIdx;
#endif
  }
  else
  {
    uint32_t alfLumaFixedFilterIdx = 0;
    xReadTruncBinCode(alfLumaFixedFilterIdx, ALF_NUM_FIXED_FILTER_SETS);
    m = AlfMode::LUMA_FIXED0 + alfLumaFixedFilterIdx;
  }

  AlfMode *alfModes   = cs.slice->getPic()->getAlfModes(COMPONENT_Y);
  alfModes[ctuRsAddr] = m;
}

void CABACReader::ccAlfFilterControlIdc(CodingStructure &cs, const ComponentID compID, const int curIdx,
                                        uint8_t *filterControlIdc, Position lumaPos, int filterCount)
{
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__CROSS_COMPONENT_ALF_BLOCK_LEVEL_IDC );

  const Position leftLumaPos  = lumaPos.offset(-(int) cs.pcv->maxCUWidth, 0);
  const Position aboveLumaPos = lumaPos.offset(0, -(int) cs.pcv->maxCUWidth);

  const uint32_t curSliceIdx = cs.slice->getIndependentSliceIdx();
  const TileIdx  curTileIdx  = cs.pps->getTileIdx(lumaPos);

  const bool leftAvail =
    cs.getCURestricted(leftLumaPos, lumaPos, curSliceIdx, curTileIdx, ChannelType::LUMA) != nullptr;
  const bool aboveAvail =
    cs.getCURestricted(aboveLumaPos, lumaPos, curSliceIdx, curTileIdx, ChannelType::LUMA) != nullptr;

  int ctxt = 0;
  if (leftAvail)
  {
#if JVET_X0071_LONGER_CCALF
    ctxt += ( filterControlIdc[curIdx - 1] != 1 ) ? 1 : 0;
#else
    ctxt += ( filterControlIdc[curIdx - 1] ) ? 1 : 0;
#endif
  }
  if (aboveAvail)
  {
#if JVET_X0071_LONGER_CCALF
    ctxt += ( filterControlIdc[curIdx - cs.pcv->widthInCtus] != 1 ) ? 1 : 0;
#else
    ctxt += ( filterControlIdc[curIdx - cs.pcv->widthInCtus] ) ? 1 : 0;
#endif
  }
  ctxt += ( compID == COMPONENT_Cr ) ? 3 : 0;

  int idcVal = m_binDecoder.decodeBin(Ctx::CcAlfFilterControlFlag(ctxt));
  if ( idcVal )
  {
    while ((idcVal != filterCount) && m_binDecoder.decodeBinEP())
    {
      idcVal++;
    }
  }
#if JVET_X0071_LONGER_CCALF
  int pos0 = 1;
  idcVal = (idcVal == pos0 ? 0 : idcVal < pos0 ? idcVal + 1 : idcVal);
#endif
  filterControlIdc[curIdx] = idcVal;

  DTRACE(g_trace_ctx, D_SYNTAX, "ccAlfFilterControlIdc() compID=%d pos=(%d,%d) ctxt=%d, filterCount=%d, idcVal=%d\n",
         compID, lumaPos.x, lumaPos.y, ctxt, filterCount, idcVal);
}
#if JVET_AK0065_TALF
void CABACReader::readTAlfFilterControlIdc(CodingStructure &cs, const ComponentID compID, const int curIdx,  TAlfCtbParam *filterControlIdc, Position lumaPos)
{
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__CROSS_COMPONENT_ALF_BLOCK_LEVEL_IDC );

  Position       leftLumaPos    = lumaPos.offset(-(int)cs.pcv->maxCUWidth, 0);
  Position       aboveLumaPos   = lumaPos.offset(0, -(int)cs.pcv->maxCUWidth);
  const uint32_t curSliceIdx    = cs.slice->getIndependentSliceIdx();
  const uint32_t curTileIdx     = cs.pps->getTileIdx( lumaPos );
  bool           leftAvail      = cs.getCURestricted( leftLumaPos,  lumaPos, curSliceIdx, curTileIdx, ChannelType::LUMA ) ? true : false;
  bool           aboveAvail     = cs.getCURestricted( aboveLumaPos, lumaPos, curSliceIdx, curTileIdx, ChannelType::LUMA ) ? true : false;
  int            ctxId           = 0;

  if (leftAvail)
  {
    ctxId += ( filterControlIdc[curIdx - 1].enabledFlag ) ? 1 : 0;
  }
  if (aboveAvail)
  {
    ctxId += ( filterControlIdc[curIdx - cs.pcv->widthInCtus].enabledFlag ) ? 1 : 0;
  }
  auto talfControl = cs.slice->getTAlfControl();
  if (talfControl.newFilters)
  {
    ctxId += 3;
  }
  filterControlIdc[curIdx].reset();
  filterControlIdc[curIdx].enabledFlag = m_binDecoder.decodeBin( Ctx::TAlfFilterControlFlag( ctxId ) );
  if (filterControlIdc[curIdx].enabledFlag)
  {
    int      numSets = int(talfControl.apsIds.size());
    if (numSets > 1 && !talfControl.newFilters)
    {
      filterControlIdc[curIdx].setIdx = unary_max_eqprob(numSets - 1);
    }
    int       apsId       = talfControl.apsIds[filterControlIdc[curIdx].setIdx];
    const int filterCount = cs.slice->getTAlfAPSs()[apsId]->getTAlfAPSParam().filterCount;
    if (filterCount > 1)
    {
      filterControlIdc[curIdx].filterIdx = unary_max_eqprob(filterCount - 1);
    }
  }
}
#endif
#if JVET_AL0153_ALF_CCCM
void CABACReader::lfCccm(CodingStructure& cs, const uint32_t ctuRsAddr)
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
    cs.slice->m_lfCccmFrameLevelInherit = m_binDecoder.decodeBin(Ctx::LfCccmFlag(1));
  }
  if (cs.slice->m_lfCccmFrameLevelInherit)
  {
    return;
  }
  cs.slice->m_lfCccmEnabled.at(ctuRsAddr) = m_binDecoder.decodeBin(Ctx::LfCccmFlag(0));
  if (cs.slice->m_lfCccmEnabled.at(ctuRsAddr))
  {
    const int nCand = (int)cs.slice->lfCccmGetMergeCandidates(ctuRsAddr).size();
    if (nCand)
    {
      cs.slice->m_lfCccmCTUMerge.at(ctuRsAddr) = m_binDecoder.decodeBin(Ctx::LfCccmFlag(2));
      if (cs.slice->m_lfCccmCTUMerge.at(ctuRsAddr) && nCand > 1)
      {
        cs.slice->m_lfCccmCTUMerge.at(ctuRsAddr) += 2 * m_binDecoder.decodeBin(Ctx::LfCccmFlag(3));
      }
      if (cs.slice->m_lfCccmCTUMerge.at(ctuRsAddr))
      {
        cs.slice->lfCccmMerge(ctuRsAddr);
        return;
      }
    }
    cs.slice->m_lfCccmCTUMerge.at(ctuRsAddr) = 0;

    cs.slice->m_lfCccmWindowSizeIndex.at(ctuRsAddr) += m_binDecoder.decodeBin(Ctx::LfCccmFlag(4));
    cs.slice->m_lfCccmWindowSizeIndex.at(ctuRsAddr) += 2 * m_binDecoder.decodeBin(Ctx::LfCccmFlag(5));
    cs.slice->m_lfCccmWindowSizeIndex.at(ctuRsAddr) += 4 * m_binDecoder.decodeBin(Ctx::LfCccmFlag(6));

    cs.slice->m_lfCccmModelType.at(ctuRsAddr) = m_binDecoder.decodeBin(Ctx::LfCccmFlag(7));
    cs.slice->m_lfCccmModelType.at(ctuRsAddr) += 2 * m_binDecoder.decodeBin(Ctx::LfCccmFlag(8));
    cs.slice->m_lfCccmModelType.at(ctuRsAddr) += 4 * m_binDecoder.decodeBin(Ctx::LfCccmFlag(9));
  }
}
#endif

//================================================================================
//  clause 7.3.8.3
//--------------------------------------------------------------------------------
//    void  sao( slice, ctuRsAddr )
//================================================================================

void CABACReader::sao( CodingStructure& cs, unsigned ctuRsAddr )
{
  const SPS &sps = *cs.sps;

#if JVET_V0094_AF0112_BILATERAL_FILTER
#if JVET_X0071_CHROMA_BILATERAL_FILTER
  if (!(cs.pps->getUseBIF() || cs.sps->getSAOEnabledFlag() || cs.pps->getUseChromaBIF()))
#else
  // If neither BIF nor SAO is enabled, we can return.
  if (!(cs.pps->getUseBIF() || cs.sps->getSAOEnabledFlag()))
#endif
  {
    return;
  }
  // At least one is enabled, it is safe to assume we can do getSAO().
  SAOBlkParam& saoCtuParams = cs.picture->getSAO()[ctuRsAddr];
#endif

  if( !sps.getSAOEnabledFlag() )
  {
    return;
  }

  const Slice &slice = *cs.slice;
#if JVET_V0094_AF0112_BILATERAL_FILTER
  // The getSAO() function call has been moved up.
#else
  SAOBlkParam& saoCtuParams = cs.picture->getSAO()[ctuRsAddr];
#endif

  const bool sliceSaoLumaFlag = slice.getSaoEnabledFlag(ChannelType::LUMA);
  const bool sliceSaoChromaFlag =
    slice.getSaoEnabledFlag(ChannelType::CHROMA) && isChromaEnabled(sps.getChromaFormatIdc());

  saoCtuParams[COMPONENT_Y].modeIdc  = SAOMode::OFF;
  saoCtuParams[COMPONENT_Cb].modeIdc = SAOMode::OFF;
  saoCtuParams[COMPONENT_Cr].modeIdc = SAOMode::OFF;

  if (!sliceSaoLumaFlag && !sliceSaoChromaFlag)
  {
    return;
  }

  // merge
  const int frameWidthInCtus = cs.pcv->widthInCtus;

  const int ry = ctuRsAddr / frameWidthInCtus;
  const int rx = ctuRsAddr - ry * frameWidthInCtus;

  const Position  pos( rx * cs.pcv->maxCUWidth, ry * cs.pcv->maxCUHeight );
  const unsigned  curSliceIdx = cs.slice->getIndependentSliceIdx();

  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__SAO );

  auto mergeType = SAOModeMergeTypes::NONE;

  const TileIdx curTileIdx = cs.pps->getTileIdx(pos);

  if (cs.getCURestricted(pos.offset(-(int) cs.pcv->maxCUWidth, 0), pos, curSliceIdx, curTileIdx, ChannelType::LUMA))
  {
    // sao_merge_left_flag
    mergeType = m_binDecoder.decodeBin(Ctx::SaoMergeFlag()) ? SAOModeMergeTypes::LEFT : SAOModeMergeTypes::NONE;
  }

  if (mergeType == SAOModeMergeTypes::NONE
      && cs.getCURestricted(pos.offset(0, -(int) cs.pcv->maxCUHeight), pos, curSliceIdx, curTileIdx, ChannelType::LUMA))
  {
    // sao_merge_above_flag
    mergeType = m_binDecoder.decodeBin(Ctx::SaoMergeFlag()) ? SAOModeMergeTypes::ABOVE : SAOModeMergeTypes::NONE;
  }

  if (mergeType != SAOModeMergeTypes::NONE)
  {
    if (sliceSaoLumaFlag || sliceSaoChromaFlag)
    {
      saoCtuParams[COMPONENT_Y].modeIdc           = SAOMode::MERGE;
      saoCtuParams[COMPONENT_Y].typeIdc.mergeType = mergeType;
    }
    if (sliceSaoChromaFlag)
    {
      saoCtuParams[COMPONENT_Cb].modeIdc           = SAOMode::MERGE;
      saoCtuParams[COMPONENT_Cr].modeIdc           = SAOMode::MERGE;
      saoCtuParams[COMPONENT_Cb].typeIdc.mergeType = mergeType;
      saoCtuParams[COMPONENT_Cr].typeIdc.mergeType = mergeType;
    }
    return;
  }

  // explicit parameters
  ComponentID firstComp = sliceSaoLumaFlag ? COMPONENT_Y : COMPONENT_Cb;
  ComponentID lastComp  = sliceSaoChromaFlag ? COMPONENT_Cr : COMPONENT_Y;
  for( ComponentID compID = firstComp; compID <= lastComp; compID = ComponentID( compID + 1 ) )
  {
    SAOOffset &sao_pars = saoCtuParams[compID];

    // sao_type_idx_luma / sao_type_idx_chroma
    if( compID != COMPONENT_Cr )
    {
      if (m_binDecoder.decodeBin(Ctx::SaoTypeIdx()))
      {
        if (m_binDecoder.decodeBinEP())
        {
          // edge offset
          sao_pars.modeIdc         = SAOMode::NEW;
          sao_pars.typeIdc.newType = SAOModeNewTypes::START_EO;
        }
        else
        {
          // band offset
          sao_pars.modeIdc         = SAOMode::NEW;
          sao_pars.typeIdc.newType = SAOModeNewTypes::START_BO;
        }
      }
    }
    else //Cr, follow Cb SAO type
    {
      sao_pars.modeIdc = saoCtuParams[COMPONENT_Cb].modeIdc;
      sao_pars.typeIdc = saoCtuParams[COMPONENT_Cb].typeIdc;
    }
    if (sao_pars.modeIdc == SAOMode::OFF)
    {
      continue;
    }

    // sao_offset_abs
    int       offset[4];
    const int maxOffsetQVal = SampleAdaptiveOffset::getMaxOffsetQVal( sps.getBitDepth( toChannelType(compID) ) );

    offset[0] = (int) unary_max_eqprob(maxOffsetQVal);
    offset[1] = (int) unary_max_eqprob(maxOffsetQVal);
    offset[2] = (int) unary_max_eqprob(maxOffsetQVal);
    offset[3] = (int) unary_max_eqprob(maxOffsetQVal);

    // band offset mode
    if (sao_pars.typeIdc.newType == SAOModeNewTypes::START_BO)
    {
      // sao_offset_sign
      for( int k = 0; k < 4; k++ )
      {
        if (offset[k] && m_binDecoder.decodeBinEP())
        {
          offset[k] = -offset[k];
        }
      }
      // sao_band_position
      sao_pars.typeAuxInfo = m_binDecoder.decodeBinsEP(NUM_SAO_BO_CLASSES_LOG2);
      for( int k = 0; k < 4; k++ )
      {
        sao_pars.offset[ ( sao_pars.typeAuxInfo + k ) % MAX_NUM_SAO_CLASSES ] = offset[k];
      }
      continue;
    }

    // edge offset mode
    sao_pars.typeAuxInfo = 0;
    if( compID != COMPONENT_Cr )
    {
      // sao_eo_class_luma / sao_eo_class_chroma
      sao_pars.typeIdc.newType =
        SAOModeNewTypes(to_underlying(sao_pars.typeIdc.newType) + m_binDecoder.decodeBinsEP(NUM_SAO_EO_TYPES_LOG2));
    }
    else
    {
      sao_pars.typeIdc = saoCtuParams[COMPONENT_Cb].typeIdc;
    }
    sao_pars.offset[ SAO_CLASS_EO_FULL_VALLEY ] =  offset[0];
    sao_pars.offset[ SAO_CLASS_EO_HALF_VALLEY ] =  offset[1];
    sao_pars.offset[ SAO_CLASS_EO_PLAIN       ] =  0;
    sao_pars.offset[ SAO_CLASS_EO_HALF_PEAK   ] = -offset[2];
    sao_pars.offset[ SAO_CLASS_EO_FULL_PEAK   ] = -offset[3];
  }
}

#if JVET_V0094_AF0112_BILATERAL_FILTER
void CABACReader::bif(const ComponentID compID, CodingStructure& cs)
{
  int width  = cs.picture->lwidth();
  int height = cs.picture->lheight();

  int blockWidth  = cs.pcv->maxCUWidth;
  int blockHeight = cs.pcv->maxCUHeight;

  int widthInBlocks  = width / blockWidth + (width % blockWidth != 0);
  int heightInBlocks = height / blockHeight + (height % blockHeight != 0);

  for (int i = 0; i < widthInBlocks * heightInBlocks; i++)
  {
    bif(compID, cs, i);
  }
}

void CABACReader::bif(const ComponentID compID, CodingStructure& cs, unsigned ctuRsAddr)
{
  //  const SPS&   sps = *cs.sps;
  const PPS& pps = *cs.pps;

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

  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET2(STATS__CABAC_BITS__BIF, compID);

  BifParams& bifParams = cs.picture->getBifParam(compID);

  if (ctuRsAddr == 0)
  {
    int width       = cs.picture->lwidth();
    int height      = cs.picture->lheight();
    int blockWidth  = cs.pcv->maxCUWidth;
    int blockHeight = cs.pcv->maxCUHeight;

    int widthInBlocks   = width / blockWidth + (width % blockWidth != 0);
    int heightInBlocks  = height / blockHeight + (height % blockHeight != 0);
    bifParams.numBlocks = widthInBlocks * heightInBlocks;
    bifParams.ctuOn.resize(bifParams.numBlocks);
    std::fill(bifParams.ctuOn.begin(), bifParams.ctuOn.end(), 0);

    bifParams.allCtuOn = m_binDecoder.decodeBinEP();

    if (bifParams.allCtuOn == 0)
    {
      bifParams.frmOn = m_binDecoder.decodeBinEP();
    }
    else
    {
      bifParams.frmOn = 0;
    }
  }

  if (bifParams.allCtuOn)
  {
    bifParams.ctuOn[ctuRsAddr] = 1;
  }
  else
  {
    if (bifParams.frmOn)
    {
      bifParams.ctuOn[ctuRsAddr] = m_binDecoder.decodeBin(Ctx::BifCtrlFlags[compID]());
    }
    else
    {
      bifParams.ctuOn[ctuRsAddr] = 0;
    }
  }
}
#endif
#if CCSAO
void CABACReader::ccSaoControlIdc(CodingStructure &cs, const ComponentID compID, const int curIdx,
                                  uint8_t *controlIdc, Position lumaPos, int setNum)
{
  //RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__CROSS_COMPONENT_SAO_BLOCK_LEVEL_IDC );

  Position       leftLumaPos    = lumaPos.offset(-(int)cs.pcv->maxCUWidth, 0);
  Position       aboveLumaPos   = lumaPos.offset(0, -(int)cs.pcv->maxCUWidth);
  const uint32_t curSliceIdx    = cs.slice->getIndependentSliceIdx();
  const uint32_t curTileIdx     = cs.pps->getTileIdx( lumaPos );
  bool           leftAvail      = cs.getCURestricted( leftLumaPos,  lumaPos, curSliceIdx, curTileIdx, ChannelType::LUMA ) ? true : false;
  bool           aboveAvail     = cs.getCURestricted( aboveLumaPos, lumaPos, curSliceIdx, curTileIdx, ChannelType::LUMA ) ? true : false;
  int            ctxt           = 0;

  if (leftAvail)
  {
    ctxt += ( controlIdc[curIdx - 1] ) ? 1 : 0;
  }
  if (aboveAvail)
  {
    ctxt += ( controlIdc[curIdx - cs.pcv->widthInCtus] ) ? 1 : 0;
  }
  ctxt += ( compID == COMPONENT_Y  ) ? 0 
        : ( compID == COMPONENT_Cb ) ? 3 : 6;

  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET2(STATS__CABAC_BITS__SAO, compID);
  int idcVal  = m_binDecoder.decodeBin( Ctx::CcSaoControlIdc( ctxt ) );
  if ( idcVal )
  {
    while ( ( idcVal != setNum ) && m_binDecoder.decodeBinEP() )
    {
      idcVal++;
    }
  }
  controlIdc[curIdx] = idcVal;
  DTRACE(g_trace_ctx, D_SYNTAX, "cc_sao_control_idc() compID=%d pos=(%d,%d) ctxt=%d, setNum=%d, idcVal=%d\n",
         compID, lumaPos.x, lumaPos.y, ctxt, setNum, idcVal);
}
#endif
//================================================================================
//  clause 7.3.8.4
//--------------------------------------------------------------------------------
//    void  coding_tree       ( cs, partitioner, cuCtx )
//    bool  split_cu_flag     ( cs, partitioner )
//    split split_cu_mode_mt  ( cs, partitioner )
//================================================================================

void CABACReader::coding_tree( CodingStructure& cs, Partitioner& partitioner, CUCtx& cuCtx, Partitioner* pPartitionerChroma, CUCtx* pCuCtxChroma)
{
  const PPS      &pps         = *cs.pps;
  const UnitArea &currArea    = partitioner.currArea();

  // Reset delta QP coding flag and ChromaQPAdjustemt coding flag
  //Note: do not reset qg at chroma CU
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if( pps.getUseDQP() && partitioner.currQgEnable() )
#else
  if( pps.getUseDQP() && partitioner.currQgEnable() && !isChroma(partitioner.chType) )
#endif
  {
    cuCtx.qgStart    = true;
    cuCtx.isDQPCoded = false;
  }
  if( cs.slice->getUseChromaQpAdj() && partitioner.currQgChromaEnable() )
  {
    cuCtx.isChromaQpAdjCoded  = false;
    cs.chromaQpAdj = 0;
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
      cs.chromaQpAdj = 0;
    }
  }

  const PartSplit splitMode = split_cu_mode( cs, partitioner );

#if JVET_AI0087_BTCUS_RESTRICTION
  CHECK(!partitioner.canSplit(splitMode, cs, false, false), "Got an invalid split!");
#else
  CHECK( !partitioner.canSplit( splitMode, cs ), "Got an invalid split!" );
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
          if (cs.area.block(partitioner.chType).contains(partitioner.currArea().block(partitioner.chType).pos()))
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
          if (cs.area.block(partitioner.chType).contains(partitioner.currArea().block(partitioner.chType).pos()))
          {
            coding_tree(cs, partitioner, cuCtx);
          }
          lumaContinue = partitioner.nextPart(cs);
          if (cs.area.block(pPartitionerChroma->chType)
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

      // cat the chroma CUs together
      CodingUnit *currentCu        = cs.getCU(partitioner.currArea().lumaPos(), ChannelType::LUMA);
      CodingUnit *nextCu           = nullptr;
      CodingUnit *tempLastLumaCu   = nullptr;
      CodingUnit *tempLastChromaCu = nullptr;
      ChannelType currentChType    = currentCu->chType;
      while (currentCu->next != nullptr)
      {
        nextCu = currentCu->next;
        if (currentChType != nextCu->chType && isLuma(currentChType))
        {
          tempLastLumaCu = currentCu;
          if (tempLastChromaCu != nullptr)   // swap
          {
            tempLastChromaCu->next = nextCu;
          }
        }
        else if (currentChType != nextCu->chType && currentChType == ChannelType::CHROMA)
        {
          tempLastChromaCu = currentCu;
          if (tempLastLumaCu != nullptr)   // swap
          {
            tempLastLumaCu->next = nextCu;
          }
        }
        currentCu     = nextCu;
        currentChType = currentCu->chType;
      }

      CodingUnit *chromaFirstCu = cs.getCU(pPartitionerChroma->currArea().chromaPos(), ChannelType::CHROMA);
      tempLastLumaCu->next      = chromaFirstCu;
    }
    else
    {
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      const ModeType modeTypeParent = partitioner.modeType;
      cs.modeType = partitioner.modeType = mode_constraint(cs, partitioner, splitMode);   // change for child nodes
      // decide chroma split or not
      bool chromaNotSplit = modeTypeParent == MODE_TYPE_ALL && partitioner.modeType == MODE_TYPE_INTRA;
      CHECK(chromaNotSplit && partitioner.chType != ChannelType::LUMA, "chType must be luma");
      if (partitioner.treeType == TREE_D)
      {
        cs.treeType = partitioner.treeType = chromaNotSplit ? TREE_L : TREE_D;
      }
#endif
      partitioner.splitCurrArea( splitMode, cs );
      do
      {
        if (cs.area.block(partitioner.chType).contains(partitioner.currArea().block(partitioner.chType).pos()))
        {
          coding_tree( cs, partitioner, cuCtx );
        }
      } while( partitioner.nextPart( cs ) );

      partitioner.exitCurrSplit();
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      if( chromaNotSplit )
      {
        CHECK(partitioner.chType != ChannelType::LUMA, "must be luma status");
        partitioner.chType = ChannelType::CHROMA;
        cs.treeType = partitioner.treeType = TREE_C;

        if (cs.picture->block(partitioner.chType).contains(partitioner.currArea().block(partitioner.chType).pos()))
        {
          coding_tree( cs, partitioner, cuCtx );
        }

        //recover treeType
        partitioner.chType = ChannelType::LUMA;
        cs.treeType = partitioner.treeType = TREE_D;
      }

      //recover ModeType
      cs.modeType = partitioner.modeType = modeTypeParent;
#endif
    }
    return;
  }

  CodingUnit& cu = cs.addCU( CS::getArea( cs, currArea, partitioner.chType ), partitioner.chType );

  partitioner.setCUData( cu );
  cu.slice   = cs.slice;
  cu.tileIdx = cs.pps->getTileIdx( currArea.lumaPos() );
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  CHECK( cu.cs->treeType != partitioner.treeType, "treeType mismatch" );
  int lumaQPinLocalDualTree = -1;
#endif

  // Predict QP on start of quantization group
  if( cuCtx.qgStart )
  {
    cuCtx.qgStart = false;
    cuCtx.qp = CU::predictQP( cu, cuCtx.qp );
  }

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if (pps.getUseDQP() && CS::isDualITree(cs) && isChroma(cu.chType))
#else
  if (pps.getUseDQP() && partitioner.isSepTree(cs) && isChroma(cu.chType))
#endif
  {
    const Position chromaCentral(cu.chromaPos().offset(cu.chromaSize().width >> 1, cu.chromaSize().height >> 1));
    const Position lumaRefPos(chromaCentral.x << getComponentScaleX(COMPONENT_Cb, cu.chromaFormat), chromaCentral.y << getComponentScaleY(COMPONENT_Cb, cu.chromaFormat));
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    const CodingUnit* colLumaCu = cs.getCU(lumaRefPos, ChannelType::LUMA);
#else
    //derive chroma qp, but the chroma qp is saved in cuCtx.qp which is used for luma qp
    //therefore, after decoding the chroma CU, the cuCtx.qp shall be recovered to luma qp in order to decode next luma cu qp
    const CodingUnit* colLumaCu = cs.getLumaCU( lumaRefPos );
    CHECK( colLumaCu == nullptr, "colLumaCU shall exist" );
    lumaQPinLocalDualTree = cuCtx.qp;
#endif

    if (colLumaCu)
    {
      cuCtx.qp = colLumaCu->qp;
    }
  }

  cu.qp = cuCtx.qp;                 //NOTE: CU QP can be changed by deltaQP signaling at TU level
  cu.chromaQpAdj = cs.chromaQpAdj;  //NOTE: CU chroma QP adjustment can be changed by adjustment signaling at TU level

  // coding unit
#if JVET_AG0117_CABAC_SPATIAL_TUNING
  // If context data collection is active and if on bottom of the CTU, start the counters
  if (m_binDecoder.getBinBuffer())
  {
    m_binDecoder.setBinBufferActive(CU::isOnCtuBottom(cu));
  }
#endif
  coding_unit( cu, partitioner, cuCtx );
#if JVET_AG0117_CABAC_SPATIAL_TUNING
  // Done with the data collection for this CU
  if (m_binDecoder.getBinBuffer())
  {
    m_binDecoder.setBinBufferActive(false);
  }
#endif
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  //recover cuCtx.qp to luma qp after decoding the chroma CU
  if( pps.getUseDQP() && partitioner.isSepTree( cs ) && isChroma( cu.chType ) )
  {
    cuCtx.qp = lumaQPinLocalDualTree;
  }
#endif

  uint32_t compBegin;
  uint32_t numComp;
  bool jointPLT = false;
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if (CS::isDualITree(*cu.cs))
#else
  if (cu.isSepTree())
#endif
  {
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if( cu.isLocalSepTree() )
    {
      compBegin = COMPONENT_Y;
      numComp   = getNumberValidComponents(cu.chromaFormat);
      jointPLT = true;
    }
    else
    {
#endif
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
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    }
#endif
  }
  else
  {
    compBegin = COMPONENT_Y;
    numComp   = getNumberValidComponents(cu.chromaFormat);
    jointPLT = true;
  }
  if (CU::isPLT(cu))
  {
    cs.reorderPrevPLT(cs.prevPLT, cu.curPLTSize, cu.curPLT, cu.reuseflag, compBegin, numComp, jointPLT);
  }
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if (cu.chType == ChannelType::CHROMA)
  {
    DTRACE( g_trace_ctx, D_QP, "[chroma CU]x=%d, y=%d, w=%d, h=%d, qp=%d\n", cu.Cb().x, cu.Cb().y, cu.Cb().width, cu.Cb().height, cu.qp );
  }
  else
  {
#endif
    DTRACE(g_trace_ctx, D_QP, "x=%d, y=%d, w=%d, h=%d, qp=%d\n", cu.Y().x, cu.Y().y, cu.Y().width, cu.Y().height,
           cu.qp);
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  }
#endif
}

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
ModeType CABACReader::mode_constraint( CodingStructure& cs, Partitioner &partitioner, PartSplit splitMode )
{
  const int val = cs.signalModeCons(splitMode, partitioner, partitioner.modeType);
  if( val == LDT_MODE_TYPE_SIGNAL )
  {
    int ctxIdx = DeriveCtx::CtxModeConsFlag( cs, partitioner );
    RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET_SIZE2(STATS__CABAC_BITS__MODE_CONSTRAINT_FLAG,
                                                        partitioner.currArea().block(partitioner.chType).size(),
                                                        partitioner.chType);
    bool flag = m_binDecoder.decodeBin(Ctx::ModeConsFlag(ctxIdx));
    DTRACE( g_trace_ctx, D_SYNTAX, "mode_cons_flag() flag=%d\n", flag );
    return flag ? MODE_TYPE_INTRA : MODE_TYPE_INTER;
  }
  else if( val == LDT_MODE_TYPE_INFER )
  {
    return MODE_TYPE_INTRA;
  }
  else
  {
    return partitioner.modeType;
  }
}
#endif

PartSplit CABACReader::split_cu_mode( CodingStructure& cs, Partitioner &partitioner )
{
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET_SIZE2(
    STATS__CABAC_BITS__SPLIT_FLAG, partitioner.currArea().block(partitioner.chType).size(), partitioner.chType);
#if JVET_AI0087_BTCUS_RESTRICTION
  bool disableBTV = false;
  bool disableBTH = false;

  if (CABACReader::isLumaNonBoundaryCu(partitioner, cs.picture->lwidth(), cs.picture->lheight()))
  {
    if ((partitioner.currBtDepth == 0) && (partitioner.currArea().lwidth() == partitioner.currArea().lheight()))
    {
      CABACReader::setBtFirstPart(partitioner, partitioner.currArea().lwidth(), cs, CTU_LEVEL);
    }

    if ((partitioner.currBtDepth == 1) && (partitioner.currPartIdx() == 1))
    {
      if (partitioner.currPartLevel().split == CU_HORZ_SPLIT)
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
      else if (partitioner.currPartLevel().split == CU_VERT_SPLIT)   // BTV Case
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
#endif

  PartSplit mode = CU_DONT_SPLIT;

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

  bool isSplit = canBh || canBv || canTh || canTv || canQt;
#if JVET_AH0135_TEMPORAL_PARTITIONING
  bool canBtt = canBh || canBv || canTh || canTv;
  bool       isQt = canQt;
#endif

  if( canNo && isSplit )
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
      if (isQt && canBtt)
      {
        isQt = m_binDecoder.decodeBin(Ctx::SplitQtFlag(ctxQtSplit));

        if (isQt)
        {
          return CU_QUAD_SPLIT;
        }
        canBtt = false;

        if (!isQt)
        {
          isSplit = m_binDecoder.decodeBin(Ctx::SplitFlag(ctxSplit));
        }
      }
      else
      {
        isSplit = m_binDecoder.decodeBin(Ctx::SplitFlag(ctxSplit));
      }
    }
    else
    {
#endif
    isSplit = m_binDecoder.decodeBin(Ctx::SplitFlag(ctxSplit));
#if JVET_AH0135_TEMPORAL_PARTITIONING
    }
#endif
  }

  DTRACE( g_trace_ctx, D_SYNTAX, "split_cu_mode() ctx=%d split=%d\n", ctxSplit, isSplit );

  if( !isSplit )
  {
    return CU_DONT_SPLIT;
  }

#if !JVET_AH0135_TEMPORAL_PARTITIONING
  const bool canBtt = canBh || canBv || canTh || canTv;
  bool       isQt   = canQt;
#endif

  if( isQt && canBtt )
  {
    isQt = m_binDecoder.decodeBin(Ctx::SplitQtFlag(ctxQtSplit));
  }

  DTRACE( g_trace_ctx, D_SYNTAX, "split_cu_mode() ctx=%d qt=%d\n", ctxQtSplit, isQt );

  if( isQt )
  {
    return CU_QUAD_SPLIT;
  }

  const bool canHor = canBh || canTh;
  bool        isVer = canBv || canTv;

  if( isVer && canHor )
  {
    isVer = m_binDecoder.decodeBin(Ctx::SplitHvFlag(ctxBttHV));
  }

  const bool can14 = isVer ? canTv : canTh;
  bool        is12 = isVer ? canBv : canBh;

  if( is12 && can14 )
  {
    is12 = m_binDecoder.decodeBin(Ctx::Split12Flag(isVer ? ctxBttV12 : ctxBttH12));
  }

  if (isVer && is12)
  {
    mode = CU_VERT_SPLIT;
  }
  else if (isVer && !is12)
  {
    mode = CU_TRIV_SPLIT;
  }
  else if (!isVer && is12)
  {
    mode = CU_HORZ_SPLIT;
  }
  else
  {
    mode = CU_TRIH_SPLIT;
  }

#if JVET_AI0087_BTCUS_RESTRICTION
  if (CABACReader::isLumaNonBoundaryCu(partitioner, cs.picture->lwidth(), cs.picture->lheight()))
  {
    if ((partitioner.currBtDepth == 1) && (partitioner.currPartIdx() == 0))
    {
      if (partitioner.currPartLevel().split == CU_HORZ_SPLIT)   // BTH Case
      {
        if (mode == CU_VERT_SPLIT)
        {
          CABACReader::setBtFirstPart(partitioner, partitioner.currArea().lwidth(), cs, CU_VERT_SPLIT);
        }
        else
        {
          CABACReader::setBtFirstPart(partitioner, partitioner.currArea().lwidth(), cs, CTU_LEVEL);
        }
      }
      else if (partitioner.currPartLevel().split == CU_VERT_SPLIT)   // BTV Case
      {
        if (mode == CU_HORZ_SPLIT)
        {
          CABACReader::setBtFirstPart(partitioner, partitioner.currArea().lheight(), cs, CU_HORZ_SPLIT);
        }
        else
        {
          CABACReader::setBtFirstPart(partitioner, partitioner.currArea().lheight(), cs, CTU_LEVEL);
        }
      }
    }
  }
#endif

  DTRACE( g_trace_ctx, D_SYNTAX, "split_cu_mode() ctxHv=%d ctx12=%d mode=%d\n", ctxBttHV, isVer ? ctxBttV12 : ctxBttH12, mode );

  return mode;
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

void CABACReader::coding_unit( CodingUnit &cu, Partitioner &partitioner, CUCtx& cuCtx )
{
  CodingStructure& cs = *cu.cs;
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  DTRACE(g_trace_ctx, D_SYNTAX, "coding_unit() pos=(%d,%d) size=%dx%d chType=%d depth=%d\n", cu.blocks[(int)cu.chType].x, cu.blocks[(int)cu.chType].y, cu.blocks[(int)cu.chType].width, cu.blocks[(int)cu.chType].height, (int)cu.chType, cu.depth);
#else
  CHECK( cu.treeType != partitioner.treeType || cu.modeType != partitioner.modeType, "treeType or modeType mismatch" );
  DTRACE( g_trace_ctx, D_SYNTAX, "coding_unit() treeType=%d modeType=%d\n", cu.treeType, cu.modeType );
#endif
  PredictionUnit&    pu = cs.addPU(cu, partitioner.chType);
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
    cu.colorTransform = false;
    cs.addEmptyTUs( partitioner );
    prediction_unit  ( pu );
#if ENABLE_OBMC
    obmc_flag  ( cu );
#endif
#if INTER_LIC
    cu_lic_flag(cu);
#endif
    end_of_ctu( cu, cuCtx );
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
    cu.colorTransform = false;
    cs.addTU(cu, partitioner.chType);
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

  // --> create PUs

  // prediction data ( intra prediction modes / reference indexes + motion vectors )
  cu_pred_data( cu );

  // residual data ( coded block flags + transform coefficient levels )
  cu_residual( cu, partitioner, cuCtx );

  // check end of cu
  end_of_ctu( cu, cuCtx );
}

void CABACReader::cu_skip_flag( CodingUnit& cu )
{
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__SKIP_FLAG );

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
    cu.skip = false;
    cu.rootCbf = false;
    cu.predMode = MODE_INTRA;
    cu.mmvdSkip = false;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    if( !cu.slice->getSPS()->getUseIbcMerge() )
    {
      return;
    }
#endif
    if (CU::canUseIbc(cu))
    {
      unsigned ctxId = DeriveCtx::CtxSkipFlag(cu);
      unsigned skip  = m_binDecoder.decodeBin(Ctx::SkipFlag(ctxId));
      DTRACE(g_trace_ctx, D_SYNTAX, "cu_skip_flag() ctx=%d skip=%d\n", ctxId, skip ? 1 : 0);
      if (skip)
      {
        cu.skip     = true;
        cu.rootCbf  = false;
        cu.predMode = MODE_IBC;
        cu.mmvdSkip = false;
      }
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
  if ( !cu.cs->slice->getUseIBC() && cu.isConsIntra() )
#else
  if ( !cu.cs->slice->getSPS()->getIBCFlag() && cu.isConsIntra() )
#endif
  {
    return;
  }
#endif
  unsigned ctxId  = DeriveCtx::CtxSkipFlag(cu);
  unsigned skip   = m_binDecoder.decodeBin(Ctx::SkipFlag(ctxId));

  DTRACE( g_trace_ctx, D_SYNTAX, "cu_skip_flag() ctx=%d skip=%d\n", ctxId, skip ? 1 : 0 );

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if (skip && cu.cs->slice->getUseIBC())
#else
  if (skip && cu.cs->slice->getSPS()->getIBCFlag())
#endif
  {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    if( !cu.slice->getSPS()->getUseIbcMerge() )
    {
      cu.predMode = MODE_INTER;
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
        cu.skip     = true;
        cu.rootCbf  = false;
        cu.predMode = MODE_IBC;
        cu.mmvdSkip = false;
        return;
      }
#endif
      unsigned ctxidx = DeriveCtx::CtxIBCFlag(cu);
      if (m_binDecoder.decodeBin(Ctx::IBCFlag(ctxidx)))
      {
        cu.skip                      = true;
        cu.rootCbf                   = false;
        cu.predMode                  = MODE_IBC;
        cu.mmvdSkip                  = false;
        cu.firstPU->regularMergeFlag = false;
      }
      else
      {
        cu.predMode = MODE_INTER;
      }
      DTRACE(g_trace_ctx, D_SYNTAX, "ibc() ctx=%d cu.predMode=%d\n", ctxidx, cu.predMode);
    }
    else
    {
      cu.predMode = MODE_INTER;
    }
  }
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if ((skip && CU::isInter(cu) && cu.cs->slice->getUseIBC()) ||
    (skip && !cu.cs->slice->getUseIBC()))
#else
  if ((skip && CU::isInter(cu) && cu.cs->slice->getSPS()->getIBCFlag()) ||
    (skip && !cu.cs->slice->getSPS()->getIBCFlag()))
#endif
  {
    cu.skip     = true;
    cu.rootCbf  = false;
    cu.predMode = MODE_INTER;
  }
}

void CABACReader::imv_mode( CodingUnit& cu )
{
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__OTHER );

  if( !cu.cs->sps->getAMVREnabledFlag() )
  {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    cu.imv = CU::isIBC(cu) && !cu.firstPU->mergeFlag ? 1 : cu.imv;
#endif
    return;
  }
#if AMVP_MERGE_MODE
  auto &pu = *cu.firstPU;
  if (pu.amvpMergeModeFlag[REF_PIC_LIST_0] || pu.amvpMergeModeFlag[REF_PIC_LIST_1])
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
    cu.imv = CU::isIBC(cu) && !cu.firstPU->mergeFlag ? (useIBCFrac ? IBC_SUBPEL_AMVR_MODE_FOR_ZERO_MVD : IMV_FPEL) : cu.imv;
#endif
    return;
  }

  if ( cu.affine )
  {
    return;
  }

#if JVET_AG0098_AMVP_WITH_SBTMVP
  if (cu.firstPU->amvpSbTmvpFlag && !cu.cs->slice->getAmvpSbTmvpAmvrEnabledFlag())
  {
    cu.imv = 0;
    return;
  }
#endif

  const SPS *sps = cu.cs->sps;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  const CtxSet& imvCtx = CU::isIBC(cu) && cu.cs->sps->getIBCFracFlag() ? Ctx::ImvFlagIBC : Ctx::ImvFlag;
#endif

  unsigned value = 0;
  if (CU::isIBC(cu)
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
      && !useIBCFrac
#endif
    )
  {
    value = 1;
  }
  else
  {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    value = m_binDecoder.decodeBin(imvCtx(0));
#else
    value = m_binDecoder.decodeBin(Ctx::ImvFlag(0));
#endif
  }
  DTRACE( g_trace_ctx, D_SYNTAX, "imv_mode() value=%d ctx=%d\n", value, 0 );

  cu.imv = value;

#if JVET_AG0098_AMVP_WITH_SBTMVP
  if (cu.firstPU->amvpSbTmvpFlag)
  {
    return;
  }
#endif
  if( sps->getAMVREnabledFlag() && value )
  {
    if (!CU::isIBC(cu))
    {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
      value = m_binDecoder.decodeBin(imvCtx(4));
#else
      value = m_binDecoder.decodeBin(Ctx::ImvFlag(4));
#endif
      DTRACE(g_trace_ctx, D_SYNTAX, "imv_mode() value=%d ctx=%d\n", value, 4);
      cu.imv = value ? 1 : IMV_HPEL;
    }
    if (value)
    {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
      value = m_binDecoder.decodeBin(imvCtx(1));
#else
      value = m_binDecoder.decodeBin(Ctx::ImvFlag(1));
#endif
      DTRACE(g_trace_ctx, D_SYNTAX, "imv_mode() value=%d ctx=%d\n", value, 1);
      value++;
      cu.imv = value;
    }
  }

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if (CU::isIBC(cu))
  {
    CHECK(cu.cs->sps->getIBCFracFlag() && cu.imv == IMV_HPEL, "IBC does not support IMV_HPEL");
    CHECK(!useIBCFrac && (cu.imv == IMV_OFF || cu.imv == IMV_HPEL), "Fractiona IBC is not enabled to support fractional BVD coding");
  }
#endif
  DTRACE( g_trace_ctx, D_SYNTAX, "imv_mode() IMVFlag=%d\n", cu.imv );
}

void CABACReader::affine_amvr_mode( CodingUnit& cu )
{
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__OTHER );

  const SPS* sps = cu.slice->getSPS();

  if( !sps->getAffineAmvrEnabledFlag() || !cu.affine )
  {
    return;
  }

  if ( !CU::hasSubCUNonZeroAffineMVd( cu ) )
  {
    return;
  }

  unsigned value = 0;
  value          = m_binDecoder.decodeBin(Ctx::ImvFlag(2));
  DTRACE( g_trace_ctx, D_SYNTAX, "affine_amvr_mode() value=%d ctx=%d\n", value, 2 );

  if( value )
  {
    value = m_binDecoder.decodeBin(Ctx::ImvFlag(3));
    DTRACE( g_trace_ctx, D_SYNTAX, "affine_amvr_mode() value=%d ctx=%d\n", value, 3 );
    value++;
  }

  cu.imv = value;
  DTRACE( g_trace_ctx, D_SYNTAX, "affine_amvr_mode() IMVFlag=%d\n", cu.imv );
}

void CABACReader::pred_mode( CodingUnit& cu )
{
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__PRED_MODE );
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if (cu.cs->slice->getUseIBC() && cu.chType != ChannelType::CHROMA)
#else
  if (cu.cs->slice->getSPS()->getIBCFlag() && cu.chType != ChannelType::CHROMA)
#endif
  {
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if( cu.isConsInter() )
    {
      cu.predMode = MODE_INTER;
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
      cu.predMode = MODE_INTRA;
      if (CU::canUseIbc(cu))   // disable IBC mode larger than 64x64
      {
        unsigned ctxidx = DeriveCtx::CtxIBCFlag(cu);
        if (m_binDecoder.decodeBin(Ctx::IBCFlag(ctxidx)))
        {
          cu.predMode = MODE_IBC;
        }
      }
      if (!CU::isIBC(cu) && cu.cs->slice->getSPS()->getPLTMode() && cu.lwidth() <= 64 && cu.lheight() <= 64 && (cu.lumaSize().width * cu.lumaSize().height > 16) )
      {
        if (m_binDecoder.decodeBin(Ctx::PLTFlag(0)))
        {
          cu.predMode = MODE_PLT;
        }
      }
    }
    else
    {
      if (m_binDecoder.decodeBin(Ctx::PredMode(DeriveCtx::CtxPredModeFlag(cu))))
      {
        cu.predMode = MODE_INTRA;
        if (cu.cs->slice->getSPS()->getPLTMode() && cu.lwidth() <= 64 && cu.lheight() <= 64 && (cu.lumaSize().width * cu.lumaSize().height > 16) )
        {
          if (m_binDecoder.decodeBin(Ctx::PLTFlag(0)))
          {
            cu.predMode = MODE_PLT;
          }
        }
      }
      else
      {
        cu.predMode = MODE_INTER;
        if (CU::canUseIbc(cu))   // disable IBC mode larger than 64x64
        {
          unsigned ctxidx = DeriveCtx::CtxIBCFlag(cu);
          if (m_binDecoder.decodeBin(Ctx::IBCFlag(ctxidx)))
          {
            cu.predMode = MODE_IBC;
          }
        }
      }
    }
  }
  else
  {
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if( cu.isConsInter() )
    {
      cu.predMode = MODE_INTER;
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
    if ( cu.cs->slice->isIntra() || (cu.lwidth() == 4 && cu.lheight() == 4) || cu.isConsIntra() )
#endif
#endif
    {
      cu.predMode = MODE_INTRA;
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      if (cu.cs->slice->getSPS()->getPLTMode() && cu.lwidth() <= 64 && cu.lheight() <= 64 && (((!isLuma(cu.chType)) && (cu.chromaSize().width * cu.chromaSize().height > 16)) || ((isLuma(cu.chType)) && ((cu.lumaSize().width * cu.lumaSize().height) > 16))) && (CS::isDualITree(*cu.cs) || isLuma(cu.chType)))
#else
      if (cu.cs->slice->getSPS()->getPLTMode() && cu.lwidth() <= 64 && cu.lheight() <= 64 && ( ( (!isLuma(cu.chType)) && (cu.chromaSize().width * cu.chromaSize().height > 16) ) || ((isLuma(cu.chType)) && ((cu.lumaSize().width * cu.lumaSize().height) > 16 ) )  ) && (!cu.isLocalSepTree() || isLuma(cu.chType)  )  )
#endif
      {
        if (m_binDecoder.decodeBin(Ctx::PLTFlag(0)))
        {
          cu.predMode = MODE_PLT;
        }
      }
    }
    else
    {
      cu.predMode = m_binDecoder.decodeBin(Ctx::PredMode(DeriveCtx::CtxPredModeFlag(cu))) ? MODE_INTRA : MODE_INTER;
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      if (CU::isIntra(cu) && cu.cs->slice->getSPS()->getPLTMode() && cu.lwidth() <= 64 && cu.lheight() <= 64 && (((!isLuma(cu.chType)) && (cu.chromaSize().width * cu.chromaSize().height > 16)) || ((isLuma(cu.chType)) && ((cu.lumaSize().width * cu.lumaSize().height) > 16))) && (CS::isDualITree(*cu.cs) || isLuma(cu.chType)))
#else
      if (CU::isIntra(cu) && cu.cs->slice->getSPS()->getPLTMode() && cu.lwidth() <= 64 &&  cu.lheight() <= 64 && ( ( (!isLuma(cu.chType)) && (cu.chromaSize().width * cu.chromaSize().height > 16) ) || ((isLuma(cu.chType)) && ((cu.lumaSize().width * cu.lumaSize().height) > 16 ) )  ) && (!cu.isLocalSepTree() || isLuma(cu.chType)  )  )
#endif
      {
        if (m_binDecoder.decodeBin(Ctx::PLTFlag(0)))
        {
          cu.predMode = MODE_PLT;
        }
      }
    }
  }
}

void CABACReader::bdpcm_mode( CodingUnit& cu, const ComponentID compID )
{
  if (!CU::bdpcmAllowed(cu, compID))
  {
    if (isLuma(compID))
    {
      cu.bdpcmMode = BdpcmMode::NONE;
      if (!CS::isDualITree(*cu.cs))
      {
        cu.bdpcmModeChroma = BdpcmMode::NONE;
      }
    }
    else
    {
      cu.bdpcmModeChroma = BdpcmMode::NONE;
    }
    return;
  }

  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET_SIZE2( STATS__CABAC_BITS__BDPCM_MODE, cu.block(compID).lumaSize(), compID );

  BdpcmMode bdpcmMode;
  unsigned ctxId = isLuma( compID ) ? 0 : 2;
  if (m_binDecoder.decodeBin(Ctx::BDPCMMode(ctxId)))
  {
    bdpcmMode = m_binDecoder.decodeBin(Ctx::BDPCMMode(ctxId + 1)) ? BdpcmMode::VER : BdpcmMode::HOR;
  }
  else
  {
    bdpcmMode = BdpcmMode::NONE;
  }
  if (isLuma(compID))
  {
    cu.bdpcmMode = bdpcmMode;
  }
  else
  {
    cu.bdpcmModeChroma = bdpcmMode;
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

void CABACReader::cu_pred_data( CodingUnit &cu )
{
  if( CU::isIntra( cu ) )
  {
    if( cu.Y().valid() )
	{
      bdpcm_mode(cu, COMPONENT_Y );
    }
    intra_luma_pred_modes( cu );
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if ((!cu.Y().valid() || (!CS::isDualITree(*cu.cs) && cu.Y().valid())) && isChromaEnabled(cu.chromaFormat))
#else
    if( ( !cu.Y().valid() || (!cu.isSepTree() && cu.Y().valid() ) ) && isChromaEnabled(cu.chromaFormat) )
#endif
    {
      bdpcm_mode(cu, ComponentID(ChannelType::CHROMA));
    }
#if INTRA_OBMC
    cu.obmcFlag = isLuma(cu.chType) && cu.lumaSize().area() >= 32;
#endif
    intra_chroma_pred_modes( cu );
    return;
  }
  if (!cu.Y().valid()) // dual tree chroma CU
  {
    cu.predMode = MODE_IBC;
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
  cu_lic_flag(cu); // local illumination compensation
#endif
  cu_bcw_flag( cu );
#if ENABLE_OBMC
  obmc_flag  ( cu );
#endif
}

void CABACReader::cu_bcw_flag(CodingUnit& cu)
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

  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET(STATS__CABAC_BITS__BCW_IDX);

  uint32_t idx = 0;

  uint32_t symbol = m_binDecoder.decodeBin(Ctx::BcwIdx(0));

  int32_t numBcw = (cu.slice->getCheckLDC()) ? 5 : 3;
  if(symbol == 1)
  {
    uint32_t prefixNumBits = numBcw - 2;
    uint32_t step = 1;

    idx = 1;

    for(int ui = 0; ui < prefixNumBits; ++ui)
    {
      symbol = m_binDecoder.decodeBinEP();
      if (symbol == 0)
      {
        break;
      }
      idx += step;
    }
  }

  cu.bcwIdx = (uint8_t) g_BcwParsingOrder[idx];

  DTRACE(g_trace_ctx, D_SYNTAX, "cu_bcw_flag() bcw_idx=%d\n", cu.bcwIdx ? 1 : 0);
#if MULTI_HYP_PRED
  mh_pred_data(*cu.firstPU);
#endif
}
#if ENABLE_OBMC
void CABACReader::obmc_flag(CodingUnit& cu)
{
#if INTRA_OBMC
  if (!cu.cs->sps->getUseOBMC() || cu.predMode == MODE_INTRA || cu.predMode == MODE_PLT
#else
  if (!cu.cs->sps->getUseOBMC() || CU::isIBC(cu) || cu.predMode == MODE_INTRA || cu.predMode == MODE_PLT 
#endif
    || cu.lwidth() * cu.lheight() < 32
#if INTRA_OBMC
#if JVET_AC0112_IBC_CIIP
    || cu.firstPU->ibcCiipFlag
#endif
#if JVET_AC0112_IBC_GPM
    || cu.firstPU->ibcGpmFlag
#endif
#endif
    )
  {
    cu.obmcFlag = false;
    return;
  }
#if INTRA_OBMC
  if (CU::isIBC(cu))
  {
    cu.obmcFlag = true;
    return;
  }
#endif
#if JVET_AG0098_AMVP_WITH_SBTMVP
  if (cu.firstPU->amvpSbTmvpFlag)
  {
      cu.obmcFlag = true;
      return;
  }
#endif
  if (cu.firstPU->mergeFlag)
  {
    cu.obmcFlag = true;    
    return;
  }
  bool ctxCond = cu.affine == false;
#if MULTI_HYP_PRED
  ctxCond = ctxCond || cu.firstPU->addHypData.size() > 0;
#endif
  cu.obmcFlag = (bool)m_binDecoder.decodeBin(ctxCond ? Ctx::ObmcFlag(0) : Ctx::ObmcFlag(1));
  DTRACE(g_trace_ctx, D_SYNTAX, "obmc_flag() pos=(%d,%d) ctx=%d obmc_flag=%d\n", cu.lx(), cu.ly(), ctxCond ? 0 : 1, cu.obmcFlag);
}
#endif
void CABACReader::xReadTruncBinCode(uint32_t &symbol, uint32_t numSymbols)
{
  const int thresh = floorLog2(numSymbols);
  const int val    = 1 << thresh;
  const int b      = numSymbols - val;

  symbol = m_binDecoder.decodeBinsEP(thresh);
  if (symbol >= val - b)
  {
    symbol = 2 * symbol - (val - b) + m_binDecoder.decodeBinEP();
  }
}

void CABACReader::extend_ref_line(CodingUnit& cu)
{
  if (!cu.Y().valid() || !CU::isIntra(cu) || !isLuma(cu.chType) || cu.bdpcmMode != BdpcmMode::NONE)
  {
    cu.firstPU->multiRefIdx = 0;
    return;
  }
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET(STATS__CABAC_BITS__MULTI_REF_LINE);

  const int numBlocks = CU::getNumPUs(cu);
  PredictionUnit* pu = cu.firstPU;

  for (int k = 0; k < numBlocks; k++)
  {
    if( !cu.cs->sps->getUseMRL() )
    {
      pu->multiRefIdx = 0;
      pu = pu->next;
      continue;
    }
#if JVET_AH0065_RELAX_LINE_BUFFER
    bool isFirstLineOfCtu = cu.block(COMPONENT_Y).y == 0;
#else
    bool isFirstLineOfCtu = (((cu.block(COMPONENT_Y).y)&((cu.cs->sps)->getMaxCUWidth() - 1)) == 0);
#endif
    if (isFirstLineOfCtu)
    {
      pu->multiRefIdx = 0;
      continue;
    }
    int multiRefIdx = 0;

#if JVET_Y0116_EXTENDED_MRL_LIST
    if (MRL_NUM_REF_LINES > 1)
    {
      multiRefIdx =
        m_binDecoder.decodeBin(Ctx::MultiRefLineIdx(0)) == 1 ? MULTI_REF_LINE_IDX[1] : MULTI_REF_LINE_IDX[0];
      if (MRL_NUM_REF_LINES > 2 && multiRefIdx != MULTI_REF_LINE_IDX[0])
      {
        multiRefIdx = m_binDecoder.decodeBin(Ctx::MultiRefLineIdx(1)) == 1 ? MULTI_REF_LINE_IDX[2] : MULTI_REF_LINE_IDX[1];
        if (MRL_NUM_REF_LINES > 3 && multiRefIdx != MULTI_REF_LINE_IDX[1]
          )
        {
          multiRefIdx = m_binDecoder.decodeBin(Ctx::MultiRefLineIdx(2)) == 1 ? MULTI_REF_LINE_IDX[3] : MULTI_REF_LINE_IDX[2];
          if (MRL_NUM_REF_LINES > 4 && multiRefIdx != MULTI_REF_LINE_IDX[2])
          {
            multiRefIdx = m_binDecoder.decodeBin(Ctx::MultiRefLineIdx(3)) == 1 ? MULTI_REF_LINE_IDX[4] : MULTI_REF_LINE_IDX[3];
            if (MRL_NUM_REF_LINES > 5 && multiRefIdx != MULTI_REF_LINE_IDX[3])
            {
              multiRefIdx = m_binDecoder.decodeBin(Ctx::MultiRefLineIdx(4)) == 1 ? MULTI_REF_LINE_IDX[5] : MULTI_REF_LINE_IDX[4];
            }
          }
        }
      }
    }
#else
    if (MRL_NUM_REF_LINES > 1)
    {
      multiRefIdx = m_binDecoder.decodeBin(Ctx::MultiRefLineIdx(0)) == 1 ? MULTI_REF_LINE_IDX[1] : MULTI_REF_LINE_IDX[0];
      if (MRL_NUM_REF_LINES > 2 && multiRefIdx != MULTI_REF_LINE_IDX[0])
      {
        multiRefIdx = m_binDecoder.decodeBin(Ctx::MultiRefLineIdx(1)) == 1 ? MULTI_REF_LINE_IDX[2] : MULTI_REF_LINE_IDX[1];
      }
    }
#endif
    pu->multiRefIdx = multiRefIdx;
    pu = pu->next;
  }
}
#if JVET_AJ0249_NEURAL_NETWORK_BASED
void CABACReader::cu_pnn_flag(CodingUnit& cu)
{
  if (!cu.Y().valid())
  {
    return;
  }
  if (cu.slice->getPnnMode() && IntraPredictionNN::hasPnnPrediction(cu))
  {
    const uint16_t ctxId = DeriveCtx::CtxPnnLuminanceFlag(cu);
    if (m_binDecoder.decodeBin(Ctx::PnnLuminanceFlag(ctxId)))
    {
      (cu.firstPU)->intraDir[ChannelType::LUMA] = PNN_IDX;
    }
    DTRACE(g_trace_ctx, D_SYNTAX, "cu_pnn_flag() ctx=%d pos=(%d,%d) pnn=%d\n", ctxId, cu.lumaPos().x, cu.lumaPos().y, (cu.firstPU)->intraDir[ChannelType::LUMA] == PNN_IDX ? 1 : 0);
  }
}
#endif
void CABACReader::intra_luma_pred_modes( CodingUnit &cu )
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
#endif
#if DIMD
  dimd_flag(cu);
  if (cu.dimdFlag)
  {
    return;
  }
#endif
#if INTRA_TMP
  int tmpMaxSize=cu.cs->sps->getIntraTMPMaxSize();
  if( cu.lwidth() <= tmpMaxSize && cu.lheight() <= tmpMaxSize )
  {
    tmp_flag(cu);
    if( cu.tmpFlag )
    {
      return;
    }
  }
  else
  {
    cu.tmpFlag = 0;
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

  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET_SIZE2(STATS__CABAC_BITS__INTRA_DIR_ANG, cu.lumaSize(),
                                                      ChannelType::LUMA);

  // prev_intra_luma_pred_flag
  int numBlocks = CU::getNumPUs( cu );
  int mpmFlag[4];
  for( int k = 0; k < numBlocks; k++ )
  {
    CHECK(numBlocks != 1, "not supported yet");
    if ( cu.firstPU->multiRefIdx )
    {
      mpmFlag[0] = true;
    }
    else
    {
      mpmFlag[k] = m_binDecoder.decodeBin(Ctx::IntraLumaMpmFlag());
    }
  }

  PredictionUnit *pu = cu.firstPU;
  for( int k = 0; k < numBlocks; k++ )
  {
    unsigned int ipredIdx;
    if( mpmFlag[k] )
    {
      unsigned ctx = 1;
#if SECONDARY_MPM
      unsigned ctx2 = (ctx ? (cu.firstPU->multiRefIdx == 0 ? 2 : 1) : 0);
#endif
#if JVET_AL0125_IMPROVEMENT_ON_MPM
      bool plannar = false;
      if (pu->cu->slice->getPnnMode() && IntraPredictionNN::hasPnnPrediction(cu))
      {
        plannar = true;
      }
#endif
      if (pu->multiRefIdx == 0)
      {
#if JVET_AL0125_IMPROVEMENT_ON_MPM
        if (plannar)
        {
          ipredIdx = m_binDecoder.decodeBin(Ctx::IntraLumaMPMfistIdxFlag());
        }
        else
        {
          ipredIdx = m_binDecoder.decodeBin(Ctx::IntraLumaPlanarFlag(ctx));
        }
#else
        ipredIdx = m_binDecoder.decodeBin(Ctx::IntraLumaPlanarFlag(ctx));
#endif
      }
      else
      {
        ipredIdx = 1;
      }
      if( ipredIdx )
      {
#if SECONDARY_MPM
        ipredIdx += m_binDecoder.decodeBin(Ctx::IntraLumaMPMIdx(0 + ctx2));
#else
        ipredIdx += m_binDecoder.decodeBinEP();
#endif
      }
      if (ipredIdx > 1)
      {
        ipredIdx += m_binDecoder.decodeBinEP();
      }
      if (ipredIdx > 2)
      {
        ipredIdx += m_binDecoder.decodeBinEP();
      }
      if (ipredIdx > 3)
      {
        ipredIdx += m_binDecoder.decodeBinEP();
      }
#if SECONDARY_MPM
      pu->secondMpmFlag = false;
#endif
    }
    else
    {
#if SECONDARY_MPM
      if (m_binDecoder.decodeBin(Ctx::IntraLumaSecondMpmFlag()))
      {
#if JVET_AD0085_MPM_SORTING
        if (cu.cs->sps->getUseMpmSorting())
        {
          const int maxNumCtxBins = (NUM_SECONDARY_MOST_PROBABLE_MODES / 4) - 1;
          int       prefixIdx     = 0;
          int       ctxId         = 0;
          for (int val = 0; val < maxNumCtxBins; val++)
          {
            unsigned int bin = m_binDecoder.decodeBin(Ctx::IntraLumaSecondMpmIdx(ctxId++));
            prefixIdx += bin;
            if (!bin)
            {
              break;
            }
          }

          ipredIdx = m_binDecoder.decodeBinsEP(2) + prefixIdx * 4;
          ipredIdx += NUM_PRIMARY_MOST_PROBABLE_MODES;
        }
        else
        {
          ipredIdx = m_binDecoder.decodeBinsEP(4) + NUM_PRIMARY_MOST_PROBABLE_MODES;
        }
#else
        ipredIdx = m_binDecoder.decodeBinsEP(4) + NUM_PRIMARY_MOST_PROBABLE_MODES;
#endif
#if SECONDARY_MPM
        pu->secondMpmFlag = true;
#endif
      }
      else
      {
        xReadTruncBinCode(ipredIdx, CU::getNumNonMPMs(cu));
#if SECONDARY_MPM
        pu->secondMpmFlag = false;
#endif
      }
#else
      xReadTruncBinCode(ipredIdx, NUM_LUMA_MODE - NUM_MOST_PROBABLE_MODES);
#endif
    }

#if JVET_AC0105_DIRECTIONAL_PLANAR
#if PDP
    const bool& enablePlanarSort = PU::determinePDPTemp(*pu);
#if JVET_AL0125_IMPROVEMENT_ON_MPM
    bool planarDisable = false;
    if (cu.slice->getPnnMode() && IntraPredictionNN::hasPnnPrediction(cu))
    {
      planarDisable = true;
    }
    if (CU::isDirectionalPlanarAvailable(cu) && !(enablePlanarSort || planarDisable) && ipredIdx == 0 && mpmFlag[k])
#else
    if (CU::isDirectionalPlanarAvailable(cu) && !enablePlanarSort && ipredIdx == 0 && mpmFlag[k])
#endif
#else
    if (CU::isDirectionalPlanarAvailable(cu) && ipredIdx == 0 && mpmFlag[k])
#endif
    {
      uint8_t plIdx = 0;
      plIdx = m_binDecoder.decodeBin(Ctx::IntraLumaPlanarFlag(2));
      if (plIdx)
      {
        plIdx += m_binDecoder.decodeBin(Ctx::IntraLumaPlanarFlag(3));
      }
      cu.plIdx = (PlanarMode) plIdx;
      DTRACE(g_trace_ctx, D_SYNTAX, "intra_luma_pred_modes() idx=%d pos=(%d,%d) pl_idx=%d\n", k, pu->lumaPos().x, pu->lumaPos().y, cu.plIdx);
    }
    else
    {
      cu.plIdx = PlanarMode::PLANAR;
    }
#endif

    pu->parseLumaMode = true;
    pu->mpmFlag       = mpmFlag[k];
    pu->intraPredIdx  = ipredIdx;

    DTRACE(g_trace_ctx, D_SYNTAX, "intra_luma_pred_modes() idx=%d pos=(%d,%d) intraPredIdx=%d\n", k, pu->lumaPos().x, pu->lumaPos().y, pu->intraPredIdx);

    pu = pu->next;
  }
}

void CABACReader::intra_chroma_pred_modes( CodingUnit& cu )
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
  PredictionUnit *pu = cu.firstPU;

  CHECK(pu->cu != &cu, "Inconsistent PU-CU mapping");
  intra_chroma_pred_mode(*pu);
}

#if JVET_Z0050_CCLM_SLOPE
void CABACReader::cclmDelta(PredictionUnit& pu, int8_t &delta)
{
  if (delta)
  {
    int flag = 1;

    while (flag && delta < 4)
    {
      flag = m_binDecoder.decodeBinEP();
      delta += flag;
    }

    delta *= m_binDecoder.decodeBin(Ctx::CclmDeltaFlags(4)) ? -1 : +1;
  }
}

void CABACReader::cclmDeltaSlope(PredictionUnit& pu)
{
#if INTRA_CHROMA_CCCM
  if (pu.cccmFlag)
  {
    return;
  }
#endif

  if (PU::hasCclmDeltaFlag(pu))
  {
    bool deltaActive = m_binDecoder.decodeBin(Ctx::CclmDeltaFlags(0));

    if (deltaActive)
    {
      bool bothActive = m_binDecoder.decodeBin(Ctx::CclmDeltaFlags(3));

      pu.cclmOffsets.cb0 = bothActive;
      pu.cclmOffsets.cr0 = bothActive;

      if (!bothActive)
      {
        pu.cclmOffsets.cb0 = m_binDecoder.decodeBin(Ctx::CclmDeltaFlags(1));

#if MMLM
        if (PU::isMultiModeLM(pu.intraDir[ChannelType::CHROMA]) && !pu.cclmOffsets.cb0)
        {
          pu.cclmOffsets.cr0 = m_binDecoder.decodeBin(Ctx::CclmDeltaFlags(2));
        }
        else
#endif
        {
          pu.cclmOffsets.cr0 = !pu.cclmOffsets.cb0;
        }
      }

      cclmDelta(pu, pu.cclmOffsets.cb0);
      cclmDelta(pu, pu.cclmOffsets.cr0);

#if MMLM
      // Now the same for the second model (if applicable)
      if (PU::isMultiModeLM(pu.intraDir[ChannelType::CHROMA]))
      {
        bool bothActive = m_binDecoder.decodeBin(Ctx::CclmDeltaFlags(3));

        pu.cclmOffsets.cb1 = bothActive;
        pu.cclmOffsets.cr1 = bothActive;

        if (!bothActive)
        {
          pu.cclmOffsets.cb1 = m_binDecoder.decodeBin(Ctx::CclmDeltaFlags(1));

          if (pu.cclmOffsets.cb1)
          {
            pu.cclmOffsets.cr1 = 0;
          }
          else if (pu.cclmOffsets.cb0 == 0 && pu.cclmOffsets.cr0 == 0 && pu.cclmOffsets.cb1 == 0)
          {
            pu.cclmOffsets.cr1 = 1;
          }
          else
          {
            pu.cclmOffsets.cr1 = m_binDecoder.decodeBin(Ctx::CclmDeltaFlags(2));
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

#if JVET_AD0188_CCP_MERGE || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
void CABACReader::intraCcpMergeIndex(PredictionUnit &pu)
{
  pu.idxIntraCcpMerge = 0;

  if (PU::hasIntraCcpMerge(pu))
  {
    pu.idxIntraCcpMerge = m_binDecoder.decodeBin(Ctx::IntraCcpMerge(0));
    if (pu.idxIntraCcpMerge)
    {
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
      //if (pu.cu->slice->getSPS()->getUseDdCcpFusion())
      {
        pu.decoderDerivedNonLocalCCPFusion = m_binDecoder.decodeBin(Ctx::decoderDerivedNonLocalCCP(0));
      }
      if (pu.decoderDerivedNonLocalCCPFusion)
      {
        pu.decoderDerivedNonLocalCCPFusion += unary_max_eqprob(MAX_DDCCP_FUSION_NUM - 1);
      }
      else
      {
#endif
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
        if( PU::hasCcpMergeAdjustFlag( pu ) )
        {
          pu.ccpMergeAdjustFlag = m_binDecoder.decodeBin( Ctx::ccpMergeAdjust( 0 ) );
          if( pu.ccpMergeAdjustFlag )
          {
            pu.ccpMergeAdjustFlag += m_binDecoder.decodeBin( Ctx::ccpMergeAdjust( 1 ) );
          }
        }
        if( pu.ccpMergeAdjustFlag )
        {
          pu.idxIntraCcpMerge += unary_max_eqprob( pu.cs->sps->getMaxNumCcpMergeAdjustCand() - 1 );
        }
        else
#endif
      pu.idxIntraCcpMerge += unary_max_eqprob(MAX_CCP_CAND_LIST_SIZE - 1);
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
      }
#endif
      pu.cccmFlag    = 0;
      pu.intraDir[ChannelType::CHROMA] = LM_CHROMA_IDX;
    }
  }
}
#endif

bool CABACReader::intra_chroma_lmc_mode(PredictionUnit& pu)
{
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  decoderDerivedCcpModes(pu);
  if (pu.decoderDerivedCcpMode)
  {
    return true;
  }
#endif

#if JVET_AD0188_CCP_MERGE || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  intraCcpMergeIndex(pu);
  if (pu.idxIntraCcpMerge)
  {
    return true;
  }
#endif
#if MMLM
  int lmModeList[NUM_CHROMA_MODE];
#else 
  int lmModeList[10];
#endif
  PU::getLMSymbolList(pu, lmModeList);

  int symbol = m_binDecoder.decodeBin(Ctx::CclmModeIdx(0));

  if (symbol == 0)
  {
    pu.intraDir[ChannelType::CHROMA] = lmModeList[symbol];
    CHECK(pu.intraDir[ChannelType::CHROMA] != LM_CHROMA_IDX, "should be LM_CHROMA");
  }
  else
  {
#if MMLM // Modifying signalling may get minor gain
    int modeIdx = 1; // MMLM_Chroma
    modeIdx += m_binDecoder.decodeBin(Ctx::MMLMFlag(0));

    if (modeIdx > 1) // = 2 means MDLM_L
    {
      modeIdx += m_binDecoder.decodeBinEP();
    }
    if (modeIdx > 2) // == 3 means MDLM_T
    {
      modeIdx += m_binDecoder.decodeBinEP();
    }
    if (modeIdx > 3) // == 4 MMLM_L
    {
      modeIdx += m_binDecoder.decodeBinEP();
    } // == 5 mean MMLM_T
    pu.intraDir[ChannelType::CHROMA] = lmModeList[modeIdx];
#else
    symbol += m_binDecoder.decodeBinEP();
    pu.intraDir[ChannelType::CHROMA] = lmModeList[symbol];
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
  return true; //it will only enter this function for LMC modes, so always return true ;
}

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
void CABACReader::decoderDerivedCcpModes(PredictionUnit &pu)
{
  pu.decoderDerivedCcpMode = 0;
  if (PU::hasDecoderDerivedCCP(pu))
  {
    pu.decoderDerivedCcpMode = m_binDecoder.decodeBin(Ctx::decoderDerivedCCP(0));
    pu.intraDir[ChannelType::CHROMA] = LM_CHROMA_IDX;
  }
}
#endif

#if INTRA_CHROMA_CCCM
void CABACReader::cccmFlag(PredictionUnit& pu)
{
  if ( pu.cs->sps->getUseCccm() == 0 )
  {    
    return;
  }

  const unsigned intraDir = pu.intraDir[ChannelType::CHROMA];

  if ( PU::cccmSingleModeAvail(pu, intraDir) || PU::cccmMultiModeAvail(pu, intraDir) )
  {
    pu.cccmFlag = m_binDecoder.decodeBin( Ctx::CccmFlag( 0 ) );
    if (pu.cccmFlag)
    {
#if MMLM
      pu.cccmFlag = (intraDir == MDLM_T_IDX || intraDir == MMLM_T_IDX) ? 3 : (intraDir == MDLM_L_IDX || intraDir == MMLM_L_IDX) ? 2 : 1;
#else
      pu.cccmFlag = (intraDir == MDLM_T_IDX) ? 3 : (intraDir == MDLM_L_IDX) ? 2 : 1;
#endif

      if (intraDir != MMLM_T_IDX && intraDir != MMLM_L_IDX)
      {
        pu.cccmMultiFilterIdx = m_binDecoder.decodeBin(Ctx::CccmMdfFlag(0));
      }
      if (pu.cccmMultiFilterIdx > 0)
      {
        if (intraDir == LM_CHROMA_IDX || intraDir == MMLM_CHROMA_IDX)
        {
          pu.cccmMultiFilterIdx += m_binDecoder.decodeBin(Ctx::CccmMdfFlag(1));
          if (pu.cccmMultiFilterIdx > 1)
          {
            pu.cccmMultiFilterIdx += m_binDecoder.decodeBin(Ctx::CccmMdfFlag(2));
          }
        }
        else if (intraDir == MDLM_L_IDX)
        {
          pu.cccmMultiFilterIdx = 3;
        }
        else
        {
          pu.cccmMultiFilterIdx = 2;
        }
      }
      pu.cccmNoSubFlag = 0;
      if ( pu.cs->sps->getUseCccm() == 2 )
      {
        if (pu.cccmMultiFilterIdx == 0 && !(intraDir == MMLM_T_IDX || intraDir == MDLM_T_IDX))
        {
          pu.cccmNoSubFlag += m_binDecoder.decodeBin( Ctx::CccmFlag( 1 ) );
        }
      }
    }
  }
}
#endif

#if JVET_AD0120_LBCCP
void CABACReader::lbccpFlag(PredictionUnit &pu)
{
#if JVET_AE0100_BVGCCCM
  if (pu.bvgCccmFlag)
  {
    return;
  }
#endif
  const unsigned intraDir = pu.intraDir[ChannelType::CHROMA];
  pu.lbccpFlag       = 0;

  if (PU::hasLbccpFlag(pu, intraDir))
  {
    pu.lbccpFlag = m_binDecoder.decodeBin(Ctx::LbccpFlag(0));
  }
}
#endif

#if JVET_AA0126_GLM
void CABACReader::glmIdc(PredictionUnit& pu)
{
  if (PU::hasGlmFlag(pu))
  {
    bool glmActive = m_binDecoder.decodeBin(Ctx::GlmFlags(0));

    if (glmActive)
    {
      pu.glmIdc = 1;
      pu.glmIdc += m_binDecoder.decodeBin(Ctx::GlmFlags(1)) ? NUM_GLM_PATTERN : 0;
      if (m_binDecoder.decodeBin(Ctx::GlmFlags(2)))
      {
        pu.glmIdc += 1;
        if (m_binDecoder.decodeBin(Ctx::GlmFlags(3)))
        {
          pu.glmIdc += 1;
          if (m_binDecoder.decodeBin(Ctx::GlmFlags(4)))
          {
            pu.glmIdc += 1;
          }
        }
      }
    }
  }
}
#endif

void CABACReader::intra_chroma_pred_mode(PredictionUnit& pu)
{
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET_SIZE2(STATS__CABAC_BITS__INTRA_DIR_ANG,
                                                      pu.cu->block(pu.chType).lumaSize(), ChannelType::CHROMA);
  if (pu.cu->colorTransform)
  {
    pu.intraDir[ChannelType::CHROMA] = DM_CHROMA_IDX;
    return;
  }

  // LM chroma mode

#if CCLM_LATENCY_RESTRICTION_RMV
  if (pu.cs->sps->getUseLMChroma())
#else
  if (pu.cs->sps->getUseLMChroma() && pu.cu->checkCCLMAllowed())
#endif
  {
    bool isLMCMode = m_binDecoder.decodeBin(Ctx::CclmModeFlag(0)) ? true : false;
    if (isLMCMode)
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
      CHECK(pu.chromaTmrlIdx >= CHROMA_TMRL_LIST_SIZE, "Chroma tmrl index out of bounds");
      return;
    }
  }
#endif


  if (m_binDecoder.decodeBin(Ctx::IntraChromaPredMode(0)) == 0)
  {
    pu.intraDir[ChannelType::CHROMA] = DM_CHROMA_IDX;
    return;
  }

#if DIMD
  if (pu.cu->slice->getSPS()->getUseDimd())
  {
    if (m_binDecoder.decodeBin(Ctx::DimdChromaFlag()) == 0)
    {
      pu.intraDir[ChannelType::CHROMA] = DIMD_CHROMA_IDX;
#if CCCM_CHROMA_FUSION
      const int sumLength = pu.blocks[COMPONENT_Cb].width + pu.blocks[COMPONENT_Cb].height;
      if (PU::cccmMultiModeAvail(pu, MMLM_CHROMA_IDX) && sumLength > 8)
#endif
      if (m_binDecoder.decodeBin(Ctx::ChromaFusionFlag()) == 1)
      {
        pu.isChromaFusion = true;
      }
      return;
    }
  }
#endif

  unsigned candId = m_binDecoder.decodeBinsEP(2);
  CHECK(candId >= NUM_CHROMA_MODE, "Chroma prediction mode index out of bounds");
  pu.parseChromaMode = true;
  pu.candId          = candId;
}

void CABACReader::cu_residual( CodingUnit& cu, Partitioner &partitioner, CUCtx& cuCtx )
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
      cu.rootCbf = true;
    }
    if( cu.rootCbf )
    {
      sbt_mode( cu );
    }
    if( !cu.rootCbf )
    {
      cu.colorTransform = false;
      cu.cs->addEmptyTUs( partitioner );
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
  cuCtx.mtsCoeffAbsSum                                = 0;
#endif
  ChromaCbfs chromaCbfs;
  transform_tree( *cu.cs, partitioner, cuCtx             );
  residual_lfnst_mode( cu, cuCtx );
#if JVET_AE0102_LFNST_CTX
  // call coeff coding, check the ordering of tus
  for (auto& currTU : CU::traverseTUs(cu))
  {
    transform_unit(currTU, cuCtx, partitioner, -1, true);
  }
#endif
  mts_idx            ( cu, cuCtx );
#if SIGN_PREDICTION
  for( auto &currTU : CU::traverseTUs( cu ) )
  {
    for( int compIdx = COMPONENT_Y; compIdx < MAX_NUM_COMPONENT; ++compIdx)
    {
      ComponentID compID = (ComponentID)compIdx;
      parsePredictedSigns(currTU, compID);
    }
  }
#endif
}

void CABACReader::rqt_root_cbf( CodingUnit& cu )
{
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__QT_ROOT_CBF );

  cu.rootCbf = (m_binDecoder.decodeBin(Ctx::QtRootCbf()));

  DTRACE( g_trace_ctx, D_SYNTAX, "rqt_root_cbf() ctx=0 root_cbf=%d pos=(%d,%d)\n", cu.rootCbf ? 1 : 0, cu.lumaPos().x, cu.lumaPos().y );
}

void CABACReader::adaptive_color_transform(CodingUnit& cu)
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
    return;
  }

  if (CU::isInter(cu) || CU::isIBC(cu) || CU::isIntra(cu))
  {
    RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__ACT );
    cu.colorTransform = (m_binDecoder.decodeBin(Ctx::ACTFlag()));
  }
}

void CABACReader::sbt_mode( CodingUnit& cu )
{
  const uint8_t sbtAllowed = cu.checkAllowedSbt();
  if( !sbtAllowed )
  {
    return;
  }

  SizeType cuWidth = cu.lwidth();
  SizeType cuHeight = cu.lheight();

  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__SBT_MODE );
  //bin - flag
  uint8_t ctxIdx = ( cuWidth * cuHeight <= 256 ) ? 1 : 0;
  bool    sbtFlag = m_binDecoder.decodeBin(Ctx::SbtFlag(ctxIdx));
  if( !sbtFlag )
  {
    return;
  }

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

      CHECKD( !sbtVerHalfAllow && !sbtHorHalfAllow, "Wrong SBT QUAD setting" );

      // SBT QUAD restriction
      CHECKD( cuWidth < SBT_QUAD_MIN_BLOCK_SIZE, "Width must be SBT_QUAD_MIN_BLOCK_SIZE or larger for SBT QUAD" );
      CHECKD( cuHeight < SBT_QUAD_MIN_BLOCK_SIZE, "Height must be SBT_QUAD_MIN_BLOCK_SIZE or larger for SBT QUAD" );

      bool sbtQuad = isLast ? true : m_binDecoder.decodeBin( Ctx::SbtQuadFlag( 2 ) );

      if( sbtQuad )
      {
        cu.setSbtIdx( SBT_QUAD );
        //pos
        uint8_t horIdx = m_binDecoder.decodeBin( Ctx::SbtPosFlag( 1 ) );
        uint8_t verIdx = m_binDecoder.decodeBin( Ctx::SbtPosFlag( 2 ) );
        cu.setSbtPos( ( verIdx << 1 ) + horIdx );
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

      // SBT QUARTER restriction
      CHECKD( cuWidth < SBT_QUAD_MIN_BLOCK_SIZE, "Width must be SBT_QUAD_MIN_BLOCK_SIZE or larger for SBT QUAD" );
      CHECKD( cuHeight < SBT_QUAD_MIN_BLOCK_SIZE, "Height must be SBT_QUAD_MIN_BLOCK_SIZE or larger for SBT QUAD" );

      bool bSbtQuarter = isLast ? true : m_binDecoder.decodeBin( Ctx::SbtQuadFlag( 3 ) );

      if( bSbtQuarter )
      {
        cu.setSbtIdx( SBT_QUARTER );
        //pos
        uint8_t horIdx = m_binDecoder.decodeBin( Ctx::SbtPosFlag( 3 ) );
        uint8_t verIdx = m_binDecoder.decodeBin( Ctx::SbtPosFlag( 4 ) );
        cu.setSbtPos( ( verIdx << 1 ) + horIdx );
        DTRACE( g_trace_ctx, D_SYNTAX, "sbt_mode() pos=(%d,%d) sbtInfo=%d\n", cu.lx(), cu.ly(), ( int ) cu.sbtInfo );
        return true;
      }
    }

    return false;
  };

  auto sbtRectMode = [&]( const bool isLast, int& modeIdx )
  {
    modeIdx++;

    const bool sbtRect = isLast ? true : m_binDecoder.decodeBin( Ctx::SbtQuadFlag( 1 ) );

    if( !sbtRect )
    {
      return false;
    }
#endif

  //bin - type
  bool sbtQuadFlag = false;
  if( ( sbtHorHalfAllow || sbtVerHalfAllow ) && ( sbtHorQuadAllow || sbtVerQuadAllow ) )
  {
    sbtQuadFlag = m_binDecoder.decodeBin(Ctx::SbtQuadFlag(0));
  }
  else
  {
    sbtQuadFlag = 0;
  }

  //bin - dir
  bool sbtHorFlag = false;
  if( ( sbtQuadFlag && sbtVerQuadAllow && sbtHorQuadAllow ) || ( !sbtQuadFlag && sbtVerHalfAllow && sbtHorHalfAllow ) ) //both direction allowed
  {
    uint8_t ctxIdx = ( cuWidth == cuHeight ) ? 0 : ( cuWidth < cuHeight ? 1 : 2 );
    sbtHorFlag     = m_binDecoder.decodeBin(Ctx::SbtHorFlag(ctxIdx));
  }
  else
  {
    sbtHorFlag = ( sbtQuadFlag && sbtHorQuadAllow ) || ( !sbtQuadFlag && sbtHorHalfAllow );
  }
  cu.setSbtIdx( sbtHorFlag ? ( sbtQuadFlag ? SBT_HOR_QUAD : SBT_HOR_HALF ) : ( sbtQuadFlag ? SBT_VER_QUAD : SBT_VER_HALF ) );

  //bin - pos
  bool sbtPosFlag = m_binDecoder.decodeBin(Ctx::SbtPosFlag(0));
  cu.setSbtPos( sbtPosFlag ? SBT_POS1 : SBT_POS0 );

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


void CABACReader::end_of_ctu( CodingUnit& cu, CUCtx& cuCtx )
{
  const Position rbPos =
    recalcPosition(cu.chromaFormat, cu.chType, ChannelType::LUMA, cu.block(cu.chType).bottomRight().offset(1, 1));

  if (((rbPos.x & cu.cs->pcv->maxCUWidthMask) == 0 || rbPos.x == cu.cs->pps->getPicWidthInLumaSamples())
      && ((rbPos.y & cu.cs->pcv->maxCUHeightMask) == 0 || rbPos.y == cu.cs->pps->getPicHeightInLumaSamples())
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      && (!CS::isDualITree(*cu.cs) || !isChromaEnabled(cu.chromaFormat) || isChroma(cu.chType)))
#else
      && (!cu.isSepTree() || !isChromaEnabled(cu.chromaFormat) || isChroma(cu.chType)))
#endif
  {
    cuCtx.isDQPCoded = ( cu.cs->pps->getUseDQP() && !cuCtx.isDQPCoded );
  }
}

void CABACReader::cu_palette_info(CodingUnit& cu, ComponentID compBegin, uint32_t numComp, CUCtx& cuCtx)
{
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__PLT_MODE );

  const SPS&      sps = *(cu.cs->sps);
  TransformUnit&   tu = *cu.firstTU;
  int curPLTidx = 0;

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if( cu.isLocalSepTree() )
  {
    cu.cs->prevPLT.curPLTSize[compBegin] = cu.cs->prevPLT.curPLTSize[COMPONENT_Y];
  }
#endif
  cu.lastPLTSize[compBegin] = cu.cs->prevPLT.curPLTSize[compBegin];

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  int maxPltSize = CS::isDualITree(*cu.cs) ? MAXPLTSIZE_DUALTREE : MAXPLTSIZE;
#else
  int maxPltSize = cu.isSepTree() ? MAXPLTSIZE_DUALTREE : MAXPLTSIZE;
#endif

  if (cu.lastPLTSize[compBegin])
  {
    xDecodePLTPredIndicator(cu, maxPltSize, compBegin);
  }

  for (int idx = 0; idx < cu.lastPLTSize[compBegin]; idx++)
  {
    if (cu.reuseflag[compBegin][idx])
    {
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      if( cu.isLocalSepTree() )
      {
        for( int comp = COMPONENT_Y; comp < MAX_NUM_COMPONENT; comp++ )
        {
          cu.curPLT[comp][curPLTidx] = cu.cs->prevPLT.curPLT[comp][idx];
        }
      }
      else
      {
#endif
        for (int comp = compBegin; comp < (compBegin + numComp); comp++)
        {
          cu.curPLT[comp][curPLTidx] = cu.cs->prevPLT.curPLT[comp][idx];
        }
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      }
#endif
      curPLTidx++;
    }
  }

  cu.reusePLTSize[compBegin] = curPLTidx;
  uint32_t recievedPLTnum = 0;
  if (curPLTidx < maxPltSize)
  {
    recievedPLTnum = exp_golomb_eqprob(0);
  }

  cu.curPLTSize[compBegin] = curPLTidx + recievedPLTnum;
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  if (cu.isLocalSepTree())
  {
    cu.curPLTSize[COMPONENT_Y] = cu.curPLTSize[compBegin];
  }
#endif

  for (int comp = compBegin; comp < (compBegin + numComp); comp++)
  {
    for (int idx = curPLTidx; idx < cu.curPLTSize[compBegin]; idx++)
    {
      ComponentID compID = (ComponentID)comp;
      const int  channelBitDepth = sps.getBitDepth(toChannelType(compID));
      cu.curPLT[compID][idx]      = m_binDecoder.decodeBinsEP(channelBitDepth);
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      if( cu.isLocalSepTree() )
      {
        if( isLuma( cu.chType ) )
        {
          cu.curPLT[COMPONENT_Cb][idx] = 1 << (cu.cs->sps->getBitDepth(ChannelType::CHROMA) - 1);
          cu.curPLT[COMPONENT_Cr][idx] = 1 << (cu.cs->sps->getBitDepth(ChannelType::CHROMA) - 1);
        }
        else
        {
          cu.curPLT[COMPONENT_Y][idx] = 1 << (cu.cs->sps->getBitDepth(ChannelType::LUMA) - 1);
        }
      }
#endif
    }
  }

  cu.useEscape[compBegin] = true;
  if (cu.curPLTSize[compBegin] > 0)
  {
    uint32_t escCode = 0;
    escCode                 = m_binDecoder.decodeBinEP();
    cu.useEscape[compBegin] = (escCode != 0);
  }
  uint32_t    indexMaxSize = cu.useEscape[compBegin] ? (cu.curPLTSize[compBegin] + 1) : cu.curPLTSize[compBegin];
  //encode index map
  uint32_t    height = cu.block(compBegin).height;
  uint32_t    width = cu.block(compBegin).width;

  uint32_t total = height * width;
  if (indexMaxSize > 1)
  {
    parseScanRotationModeFlag(cu, compBegin);
  }
  else
  {
    cu.useRotation[compBegin] = false;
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
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if (!CS::isDualITree(*tu.cs) || isChroma(tu.chType))
#else
    if (!cu.isSepTree() || isChroma(tu.chType))
#endif
    {
      cu_chroma_qp_offset(cu);
      cuCtx.isChromaQpAdjCoded = true;
    }
  }

  m_scanOrder = g_scanOrder[SCAN_UNGROUPED][(cu.useRotation[compBegin]) ? CoeffScanType::TRAV_VER : CoeffScanType::TRAV_HOR][gp_sizeIdxInfo->idxFrom(width)][gp_sizeIdxInfo->idxFrom(height)];
  uint32_t prevRunPos = 0;
  auto     prevRunType = PLTRunMode::INDEX;
  for (int subSetId = 0; subSetId <= (total - 1) >> LOG2_PALETTE_CG_SIZE; subSetId++)
  {
    cuPaletteSubblockInfo(cu, compBegin, numComp, subSetId, prevRunPos, prevRunType);
  }
  CHECK(cu.curPLTSize[compBegin] > maxPltSize, " Current palette size is larger than maximum palette size");
}

void CABACReader::cuPaletteSubblockInfo(CodingUnit& cu, ComponentID compBegin, uint32_t numComp, int subSetId,
                                        uint32_t& prevRunPos, PLTRunMode& prevRunType)
{
  const SPS&      sps = *(cu.cs->sps);
  TransformUnit&  tu = *cu.firstTU;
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
    unsigned identityFlag = 1;

    const CtxSet& ctxSet = (prevRunType == PLTRunMode::INDEX) ? Ctx::IdxRunModel : Ctx::CopyRunModel;
    if (curPos > 0)
    {
      int dist = curPos - prevRunPos - 1;
      const unsigned  ctxId = DeriveCtx::CtxPltCopyFlag(prevRunType, dist);
      identityFlag          = m_binDecoder.decodeBin(ctxSet(ctxId));
      DTRACE(g_trace_ctx, D_SYNTAX, "plt_copy_flag() bin=%d ctx=%d\n", identityFlag, ctxId);
      runCopyFlag[curPos - minSubPos] = identityFlag;
    }

    if ( identityFlag == 0 || curPos == 0 )
    {
      if (((posy == 0) && !cu.useRotation[compBegin]) || ((posx == 0) && cu.useRotation[compBegin]))
      {
        runType.at(posx, posy) = PLTRunMode::INDEX;
      }
      else if (curPos != 0 && runType.at(posxprev, posyprev) == PLTRunMode::COPY)
      {
        runType.at(posx, posy) = PLTRunMode::INDEX;
      }
      else
      {
        runType.at(posx, posy) = m_binDecoder.decodeBin(Ctx::RunTypeFlag()) ? PLTRunMode::COPY : PLTRunMode::INDEX;
      }
      DTRACE(g_trace_ctx, D_SYNTAX, "plt_type_flag() bin=%d sp=%d\n", runType.at(posx, posy), curPos);
      prevRunType = runType.at(posx, posy);
      prevRunPos  = curPos;
    }
    else //assign run information
    {
      runType.at(posx, posy) = runType.at(posxprev, posyprev);
    }
  }

  // PLT index values - bypass coded
  uint32_t adjust;
  uint32_t symbol = 0;
  curPos = minSubPos;
  if (indexMaxSize > 1)
  {
    for (; curPos < maxSubPos; curPos++)
    {
      if (curPos > 0)
      {
        adjust = 1;
      }
      else
      {
        adjust = 0;
      }

      uint32_t posy = m_scanOrder[curPos].y;
      uint32_t posx = m_scanOrder[curPos].x;
      uint32_t posyprev = (curPos == 0) ? 0 : m_scanOrder[curPos - 1].y;
      uint32_t posxprev = (curPos == 0) ? 0 : m_scanOrder[curPos - 1].x;
      if (runCopyFlag[curPos - minSubPos] == 0 && runType.at(posx, posy) == PLTRunMode::INDEX)
      {
        xReadTruncBinCode(symbol, indexMaxSize - adjust);
        xAdjustPLTIndex(cu, symbol, curPos, curPLTIdx, runType, indexMaxSize, compBegin);
        DTRACE(g_trace_ctx, D_SYNTAX, "plt_idx_idc() value=%d sp=%d\n", curPLTIdx.at(posx, posy), curPos);
      }
      else if (runType.at(posx, posy) == PLTRunMode::INDEX)
      {
        curPLTIdx.at(posx, posy) = curPLTIdx.at(posxprev, posyprev);
      }
      else
      {
        curPLTIdx.at(posx, posy) = (cu.useRotation[compBegin]) ? curPLTIdx.at(posx - 1, posy) : curPLTIdx.at(posx, posy - 1);
      }
    }
  }
  else
  {
    for (; curPos < maxSubPos; curPos++)
    {
      uint32_t posy = m_scanOrder[curPos].y;
      uint32_t posx = m_scanOrder[curPos].x;
      uint32_t posyprev = (curPos == 0) ? 0 : m_scanOrder[curPos - 1].y;
      uint32_t posxprev = (curPos == 0) ? 0 : m_scanOrder[curPos - 1].x;
      runType.at(posx, posy) = PLTRunMode::INDEX;
      if (runCopyFlag[curPos - minSubPos] == 0 && runType.at(posx, posy) == PLTRunMode::INDEX)
      {
        curPLTIdx.at(posx, posy) = 0;
      }
      else
      {
        curPLTIdx.at(posx, posy) = curPLTIdx.at(posxprev, posyprev);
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
          PLTescapeBuf    escapeValue = tu.getescapeValue((ComponentID)comp);
          if (compID == COMPONENT_Y || compBegin != COMPONENT_Y)
          {
            escapeValue.at(posx, posy) = exp_golomb_eqprob(5);
            assert(escapeValue.at(posx, posy) < (TCoeff(1) << (cu.cs->sps->getBitDepth(toChannelType((ComponentID)comp)) + 1)));
            DTRACE(g_trace_ctx, D_SYNTAX, "plt_escape_val() value=%d etype=%d sp=%d\n", escapeValue.at(posx, posy), comp, curPos);
          }
          if (compBegin == COMPONENT_Y && compID != COMPONENT_Y && posy % (1 << scaleY) == 0 && posx % (1 << scaleX) == 0)
          {
            uint32_t posxC = posx >> scaleX;
            uint32_t posyC = posy >> scaleY;
            escapeValue.at(posxC, posyC) = exp_golomb_eqprob(5);
            assert(escapeValue.at(posxC, posyC) < (TCoeff(1) << (cu.cs->sps->getBitDepth(toChannelType(compID)) + 1)));
            DTRACE(g_trace_ctx, D_SYNTAX, "plt_escape_val() value=%d etype=%d sp=%d\n", escapeValue.at(posx, posy), comp, curPos);
          }
      }
    }
  }
}

void CABACReader::parseScanRotationModeFlag(CodingUnit& cu, ComponentID compBegin)
{
  cu.useRotation[compBegin] = m_binDecoder.decodeBin(Ctx::RotationFlag());
}

void CABACReader::xDecodePLTPredIndicator(CodingUnit& cu, uint32_t maxPLTSize, ComponentID compBegin)
{
  uint32_t symbol, numPltPredicted = 0, idx = 0;

  symbol = exp_golomb_eqprob(0);

  if (symbol != 1)
  {
    while (idx < cu.lastPLTSize[compBegin] && numPltPredicted < maxPLTSize)
    {
      if (idx > 0)
      {
        symbol = exp_golomb_eqprob(0);
      }
      if (symbol == 1)
      {
        break;
      }

      if (symbol)
      {
        idx += symbol - 1;
      }
      cu.reuseflag[compBegin][idx] = 1;
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      if( cu.isLocalSepTree() )
      {
        cu.reuseflag[COMPONENT_Y][idx] = 1;
      }
#endif
      numPltPredicted++;
      idx++;
    }
  }
}
void CABACReader::xAdjustPLTIndex(CodingUnit& cu, Pel curLevel, uint32_t idx, PelBuf& paletteIdx, PLTtypeBuf& paletteRunType, int maxSymbol, ComponentID compBegin)
{
  uint32_t symbol;
  int refLevel = MAX_INT;
  uint32_t posy = m_scanOrder[idx].y;
  uint32_t posx = m_scanOrder[idx].x;
  if (idx)
  {
    uint32_t prevposy = m_scanOrder[idx - 1].y;
    uint32_t prevposx = m_scanOrder[idx - 1].x;
    if (paletteRunType.at(prevposx, prevposy) == PLTRunMode::INDEX)
    {
      refLevel = paletteIdx.at(prevposx, prevposy);
      if (paletteIdx.at(prevposx, prevposy) == cu.curPLTSize[compBegin]) // escape
      {
        refLevel = maxSymbol - 1;
      }
    }
    else
    {
      if (cu.useRotation[compBegin])
      {
        assert(prevposx > 0);
        refLevel = paletteIdx.at(posx - 1, posy);
        if (paletteIdx.at(posx - 1, posy) == cu.curPLTSize[compBegin]) // escape mode
        {
          refLevel = maxSymbol - 1;
        }
      }
      else
      {
        assert(prevposy > 0);
        refLevel = paletteIdx.at(posx, posy - 1);
        if (paletteIdx.at(posx, posy - 1) == cu.curPLTSize[compBegin]) // escape mode
        {
          refLevel = maxSymbol - 1;
        }
      }
    }
    maxSymbol--;
  }
  symbol = curLevel;
  if (curLevel >= refLevel) // include escape mode
  {
    symbol++;
  }
  paletteIdx.at(posx, posy) = symbol;
}

//================================================================================
//  clause 7.3.8.6
//--------------------------------------------------------------------------------
//    void  prediction_unit ( pu, mrgCtx );
//    void  merge_flag      ( pu );
//    void  merge_data      ( pu, mrgCtx );
//    void  merge_idx       ( pu );
//    void  inter_pred_idc  ( pu );
//    void  ref_idx         ( pu, refList );
//    void  mvp_flag        ( pu, refList );
//================================================================================

void CABACReader::prediction_unit( PredictionUnit& pu )
{
  if( pu.cu->skip )
  {
    pu.mergeFlag = true;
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
      CHECK(pu.cu->imv != 0, "Multi Hyp: pu.cu->imv != 0");
      mh_pred_data(pu);
    }
#endif
  }
  else if (CU::isIBC(*pu.cu))
  {
#if JVET_AE0169_BIPREDICTIVE_IBC
    ibcBiPredictionFlag(pu);
    if (pu.interDir == 3)
    {
      pu.amvpMergeModeFlag[REF_PIC_LIST_1] = true;
    }
#endif
#if JVET_AC0112_IBC_CIIP
    ibcCiipFlag(pu);
    if (pu.ibcCiipFlag)
    {
      ibcCiipIntraIdx(pu);
    }
#endif
#if !JVET_AE0169_BIPREDICTIVE_IBC
    pu.interDir = 1;
#endif
    pu.cu->affine = false;
    pu.refIdx[REF_PIC_LIST_0] = IBC_REF_IDX;
#if JVET_Z0131_IBC_BVD_BINARIZATION
#if JVET_AC0104_IBC_BVD_PREDICTION && JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    pu.bvdSuffixInfo.isFracBvEnabled = pu.cs->sps->getIBCFracFlag();
#endif
    bvdCoding(pu.mvd[REF_PIC_LIST_0]
#if JVET_AC0104_IBC_BVD_PREDICTION
            , pu.bvdSuffixInfo, pu.isBvdPredApplicable()
#endif
#if JVET_AA0070_RRIBC
            , pu.cu->rribcFlipType
#endif
            );
#else
#if JVET_AC0104_IBC_BVD_PREDICTION
    #error "Not implemented in ECM"
#endif
    mvd_coding(pu.mvd[REF_PIC_LIST_0]
#if JVET_AA0070_RRIBC
             , pu.cu->rribcFlipType
#endif
             );
#endif

    if (pu.cs->sps->getMaxNumIBCMergeCand() == 1)
    {
      pu.mvpIdx[REF_PIC_LIST_0] = 0;
    }
    else
    {
      mvp_flag(pu, REF_PIC_LIST_0);
    }
#if JVET_AE0169_BIPREDICTIVE_IBC
    if (pu.amvpMergeModeFlag[REF_PIC_LIST_1])
    {
      merge_idx(pu);
      pu.mvd[REF_PIC_LIST_1].set(0, 0);
    }
#endif
  }
  else
  {
#if AMVP_MERGE_MODE
    amvpMerge_mode(pu);
    if (pu.amvpMergeModeFlag[0] || pu.amvpMergeModeFlag[1])
    {
      pu.cu->affine = 0;
      pu.cu->smvdMode = 0;
      CHECK(pu.interDir != 3, "this is not possible");
      CHECK(CU::isIBC(*pu.cu) != 0, "this is not possible");
    }
    else
    {
#endif
    inter_pred_idc( pu );
    affine_flag   ( *pu.cu );
#if JVET_AG0098_AMVP_WITH_SBTMVP
    amvpSbTmvpFlag(pu);
#endif
    smvd_mode( pu );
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
      if( pu.cu->affine )
      {
        for (int i = 0; i < pu.cu->getNumAffineMvs(); i++)
        {
          mvd_coding(pu.mvdAffi[REF_PIC_LIST_0][i]);
        }
      }
#if JVET_AG0098_AMVP_WITH_SBTMVP
      else if (pu.amvpSbTmvpFlag)
      {
        amvpSbTmvpMvdCoding(pu, pu.mvd[REF_PIC_LIST_0]);
      }
#endif
#if AMVP_MERGE_MODE
      else if (pu.amvpMergeModeFlag[REF_PIC_LIST_1])
      {
        pu.mvd[REF_PIC_LIST_0].setZero();
      }
#endif
      else
      {
        mvd_coding( pu.mvd[REF_PIC_LIST_0] );
      }
#if !AMVP_MERGE_MODE
      mvp_flag    ( pu, REF_PIC_LIST_0 );
#endif
    }

    if( pu.interDir != 1 /* PRED_L0 */ 
#if AMVP_MERGE_MODE
    && !pu.amvpMergeModeFlag[REF_PIC_LIST_1]
#endif
#if AMVP_MERGE_MODE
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
        mvp_flag    ( pu, REF_PIC_LIST_1 );
#endif
        if (pu.cu->cs->picHeader->getMvdL1ZeroFlag() && pu.interDir == 3 /* PRED_BI */)
        {
          pu.mvd[REF_PIC_LIST_1]        = Mv();
          pu.mvdAffi[REF_PIC_LIST_1][0] = Mv();
          pu.mvdAffi[REF_PIC_LIST_1][1] = Mv();
          pu.mvdAffi[REF_PIC_LIST_1][2] = Mv();
        }
        else if (pu.cu->affine)
        {
          for (int i = 0; i < pu.cu->getNumAffineMvs(); i++)
          {
            mvd_coding(pu.mvdAffi[REF_PIC_LIST_1][i]);
          }
        }
#if JVET_AG0098_AMVP_WITH_SBTMVP
        else if (pu.amvpSbTmvpFlag)
        {
          amvpSbTmvpMvdCoding(pu, pu.mvd[REF_PIC_LIST_1]);
        }
#endif
#if AMVP_MERGE_MODE
        else if (pu.amvpMergeModeFlag[REF_PIC_LIST_0])
        {
          pu.mvd[REF_PIC_LIST_1].setZero();
        }
#endif
        else
        {
          mvd_coding(pu.mvd[REF_PIC_LIST_1]);
        }
      }
#if !AMVP_MERGE_MODE
      mvp_flag(pu, REF_PIC_LIST_1);
#endif
    }
#if AMVP_MERGE_MODE
    if (pu.cu->smvdMode == 1)
    {
      pu.refIdx[REF_PIC_LIST_1] = pu.cs->slice->getSymRefIdx(REF_PIC_LIST_1);
      mvp_flag(pu, REF_PIC_LIST_1);
    }
#endif
  }
  if( pu.interDir == 3 /* PRED_BI */ && PU::isBipredRestriction(pu) )
  {
    pu.mv    [REF_PIC_LIST_1] = Mv(0, 0);
    pu.refIdx[REF_PIC_LIST_1] = -1;
    pu.interDir               =  1;
    pu.cu->bcwIdx             = BCW_DEFAULT;
  }

  if ( pu.cu->smvdMode )
  {
    RefPicList eCurRefList = (RefPicList)(pu.cu->smvdMode - 1);
    pu.mvd[1 - eCurRefList].set( -pu.mvd[eCurRefList].hor, -pu.mvd[eCurRefList].ver );
    CHECK(!((pu.mvd[1 - eCurRefList].getHor() >= MVD_MIN) && (pu.mvd[1 - eCurRefList].getHor() <= MVD_MAX)) || !((pu.mvd[1 - eCurRefList].getVer() >= MVD_MIN) && (pu.mvd[1 - eCurRefList].getVer() <= MVD_MAX)), "Illegal MVD value");
    pu.refIdx[1 - eCurRefList] = pu.cs->slice->getSymRefIdx( 1 - eCurRefList );
  }
}

#if JVET_AC0104_IBC_BVD_PREDICTION
void CABACReader::mvsd_data(PredictionUnit&  pu)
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

void CABACReader::smvd_mode( PredictionUnit& pu )
{
  pu.cu->smvdMode = 0;
  if ( pu.interDir != 3 || pu.cu->affine )
  {
    return;
  }

  if ( pu.cs->slice->getBiDirPred() == false )
  {
    return;
  }

  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__SYMMVD_FLAG );

  pu.cu->smvdMode = m_binDecoder.decodeBin(Ctx::SmvdFlag()) ? 1 : 0;

  DTRACE( g_trace_ctx, D_SYNTAX, "symmvd_flag() symmvd=%d pos=(%d,%d) size=%dx%d\n", pu.cu->smvdMode ? 1 : 0, pu.lumaPos().x, pu.lumaPos().y, pu.lumaSize().width, pu.lumaSize().height );
}

#if JVET_AG0098_AMVP_WITH_SBTMVP 
void CABACReader::amvpSbTmvpFlag(PredictionUnit& pu)
{
  pu.amvpSbTmvpFlag = false;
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

  pu.amvpSbTmvpFlag = m_binDecoder.decodeBin(Ctx::amvpSbTmvpFlag(0)) ? 1 : 0;

  if (pu.amvpSbTmvpFlag)
  {
    RefPicList colRefList = RefPicList(pu.cs->slice->isInterB() ? 1 - pu.cs->slice->getColFromL0Flag() : 0);
    pu.interDir = (1 << colRefList);
    pu.refIdx[colRefList] = pu.cs->slice->getColRefIdx();
    pu.cu->smvdMode = 0;
    g_picAmvpSbTmvpEnabledArea += pu.lwidth() * pu.lheight();
  }
  DTRACE(g_trace_ctx, D_SYNTAX, "amvpSbTmvpFlag() amvpSbTmvpFlag=%d pos=(%d,%d) size=%dx%d\n", pu.amvpSbTmvpFlag ? 1 : 00, pu.lumaPos().x, pu.lumaPos().y, pu.lumaSize().width, pu.lumaSize().height);
}

void CABACReader::amvpSbTmvpMvdCoding(PredictionUnit& pu, Mv& rMvd)
{
  if (m_binDecoder.decodeBin(Ctx::amvpSbTmvpMvdIdx(0)))
  {
    pu.amvpSbTmvpMvdIdx = -1;
    rMvd.setZero();
    DTRACE(g_trace_ctx, D_SYNTAX, "amvpSbTmvpMvdCoding() pos=(%d,%d) size=(%d,%d) amvpSbTmvpMvdIdx:%d\n", pu.lx(), pu.ly(), pu.lwidth(), pu.lheight(), -1);
  }
  else
  {
    unsigned int uiUnaryIdx = 0;
    int numStepCandMinus1 = pu.cs->slice->getAmvpSbTmvpNumOffset() - 1;
    int temp = 0;
    temp = m_binDecoder.decodeBinsEP(2);
    for (; uiUnaryIdx < numStepCandMinus1; ++uiUnaryIdx)
    {
      if (!m_binDecoder.decodeBin(Ctx::amvpSbTmvpMvdIdx(uiUnaryIdx + 1)))
      {
        break;
      }
    }
    uiUnaryIdx <<= 2;
    uiUnaryIdx += temp;

    pu.amvpSbTmvpMvdIdx = uiUnaryIdx;
    rMvd.set(1, 1);
    DTRACE(g_trace_ctx, D_SYNTAX, "amvpSbTmvpMvdCoding() pos=(%d,%d) size=(%d,%d) amvpSbTmvpMvdIdx:%d numStepCandMinus1:%d\n", pu.lx(), pu.ly(), pu.lwidth(), pu.lheight(), pu.amvpSbTmvpMvdIdx, numStepCandMinus1);
  }
}
#endif

void CABACReader::subblock_merge_flag( CodingUnit& cu )
{
  cu.affine = false;

  if ( !cu.cs->slice->isIntra() && (cu.slice->getPicHeader()->getMaxNumAffineMergeCand() > 0) && 
#if JVET_AJ0085_SUBBLOCK_MERGE_MODE_EXTENSION
    CU::isAffineAllowed(cu)
#else
    cu.lumaSize().width >= 8 && cu.lumaSize().height >= 8
#endif
    )
  {
    RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__AFFINE_FLAG );

    unsigned ctxId = DeriveCtx::CtxAffineFlag( cu );
#if JVET_AJ0085_SUBBLOCK_MERGE_MODE_EXTENSION
    if (CU::affineCtxInc(cu))
    {
      ctxId += 3;
    }
#endif
    cu.affine      = m_binDecoder.decodeBin(Ctx::SubblockMergeFlag(ctxId));
    DTRACE( g_trace_ctx, D_SYNTAX, "subblock_merge_flag() subblock_merge_flag=%d ctx=%d pos=(%d,%d)\n", cu.affine ? 1 : 0, ctxId, cu.Y().x, cu.Y().y );
  }
}

void CABACReader::affine_flag( CodingUnit& cu )
{
#if INTER_RM_SIZE_CONSTRAINTS
  if ( !cu.cs->slice->isIntra() && cu.cs->sps->getUseAffine() && cu.lumaSize().width >= 8 && cu.lumaSize().height >= 8 )
#else
  if ( !cu.cs->slice->isIntra() && cu.cs->sps->getUseAffine() && cu.lumaSize().width > 8 && cu.lumaSize().height > 8 )
#endif
  {
    RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__AFFINE_FLAG );

    unsigned ctxId = DeriveCtx::CtxAffineFlag( cu );
    cu.affine      = m_binDecoder.decodeBin(Ctx::AffineFlag(ctxId));
    DTRACE( g_trace_ctx, D_SYNTAX, "affine_flag() affine=%d ctx=%d pos=(%d,%d)\n", cu.affine ? 1 : 0, ctxId, cu.Y().x, cu.Y().y );

    if ( cu.affine && cu.cs->sps->getUseAffineType() )
    {
      ctxId = 0;
      cu.affineType = m_binDecoder.decodeBin(Ctx::AffineType(ctxId)) ? AffineModel::_6_PARAMS : AffineModel::_4_PARAMS;
      DTRACE(g_trace_ctx, D_SYNTAX, "affine_type() affine_type=%d ctx=%d pos=(%d,%d)\n",
             cu.affineType == AffineModel::_6_PARAMS ? 1 : 0, ctxId, cu.Y().x, cu.Y().y);
    }
    else
    {
      cu.affineType = AffineModel::_4_PARAMS;
    }
  }
}

#if JVET_AC0112_IBC_CIIP
void CABACReader::ibcCiipFlag(PredictionUnit& pu)
{
  if (!pu.cs->sps->getUseIbcCiip() || ( pu.lx() == 0 && pu.ly() == 0))
  {
    pu.ibcCiipFlag = false;
    return;
  }
  if (pu.lwidth() * pu.lheight() < 32 || pu.lwidth() > 32 || pu.lheight() > 32)
  {
    pu.ibcCiipFlag = false;
    return;
  }
#if JVET_AE0169_BIPREDICTIVE_IBC
  if (pu.interDir == 3)
  {
    pu.ibcCiipFlag = false;
    return;
  }
#endif
  if (pu.mergeFlag)
  {
    if (pu.cu->skip)
    {
      pu.ibcCiipFlag = false;
      return;
    }
    pu.ibcCiipFlag = m_binDecoder.decodeBin(Ctx::IbcCiipFlag(0));
  }
  else
  {
#if JVET_AA0070_RRIBC
    if (pu.cu->rribcFlipType)
    {
      pu.ibcCiipFlag = false;
      return;
    }
#endif
#if JVET_AC0112_IBC_LIC
    if (pu.cu->ibcLicFlag)
    {
      pu.ibcCiipFlag = false;
      return;
    }
#endif
    if (pu.cs->slice->getSliceType() != I_SLICE)
    {
      pu.ibcCiipFlag = false;
      return;
    }
    pu.ibcCiipFlag = m_binDecoder.decodeBin(Ctx::IbcCiipFlag(1));
  }
  DTRACE(g_trace_ctx, D_SYNTAX, "ibc_ciip_flag() ibc_ciip_flag=%d\n", pu.ibcCiipFlag);
}

void CABACReader::ibcCiipIntraIdx(PredictionUnit& pu)
{
  pu.ibcCiipIntraIdx = m_binDecoder.decodeBin( Ctx::IbcCiipIntraIdx() );
  DTRACE(g_trace_ctx, D_SYNTAX, "ibc_ciip_intra_idx() ibc_ciip_intra_idx=%d\n", pu.ibcCiipIntraIdx);
}
#endif

#if JVET_AC0112_IBC_GPM
void CABACReader::ibcGpmFlag(PredictionUnit& pu)
{
  if (!pu.cs->sps->getUseIbcGpm() || (pu.lx() == 0 && pu.ly() == 0))
  {
    pu.ibcGpmFlag = false;
    return;
  }
  if (pu.lwidth() < 8 || pu.lheight() < 8 || pu.lwidth() > 32 || pu.lheight() > 32)
  {
    pu.ibcGpmFlag = false;
    return;
  }
  pu.ibcGpmFlag = (m_binDecoder.decodeBin(Ctx::IbcGpmFlag()));
  DTRACE(g_trace_ctx, D_SYNTAX, "ibc_gpm_flag() ibc_gpm_flag=%d\n", pu.ibcGpmFlag);
}

void CABACReader::ibcGpmMergeIdx(PredictionUnit& pu)
{
  uint32_t splitDir = 0;
  bool splitDirFirstSet = m_binDecoder.decodeBin( Ctx::IbcGpmSplitDirSetFlag() );
  if (splitDirFirstSet)
  {
    int splitDirIdx = m_binDecoder.decodeBinsEP(3);
#if JVET_AJ0107_GPM_SHAPE_ADAPT 
    splitDir = splitDirIdx;
    for(int i = 0; IBC_GPM_MAX_SPLIT_DIR_FIRST_SET_NUM+ IBC_GPM_MAX_SPLIT_DIR_SECOND_SET_NUM; i++)
    {
      if(g_ibcGpmSplitDirFirstSetRank[i] == splitDirIdx+1)
      {
        splitDir = i;
        break;
      }
    }
#else
    splitDir = g_ibcGpmFirstSetSplitDir[splitDirIdx];
#endif
  }
  else
  {
    xReadTruncBinCode(splitDir, IBC_GPM_MAX_SPLIT_DIR_SECOND_SET_NUM);
    uint8_t prefix = splitDir;
    splitDir++;
    for (uint8_t i = 0; i < GEO_NUM_PARTITION_MODE && splitDir != 0; i++)
    {
#if JVET_AJ0107_GPM_SHAPE_ADAPT
      if (g_ibcGpmSplitDirFirstSetRank[i] != 0)
#else
      if (!g_ibcGpmSecondSetSplitDir[i])
#endif
      {
        prefix++;
      }
      else
      {
        splitDir--;
      }
    }
    splitDir = prefix;
  }
  pu.ibcGpmSplitDir = splitDir;

  bool isIntra0 = m_binDecoder.decodeBin( Ctx::IbcGpmIntraFlag() ) ? true : false;
  bool isIntra1 = isIntra0 ? false : true;

  const int maxNumIbcGpmCand = pu.cs->sps->getMaxNumIBCMergeCand();
  int numCandminus2 = maxNumIbcGpmCand - 2;
  int mergeCand0 = 0;
  int mergeCand1 = 0;
  if (isIntra0)
  {
    mergeCand0 = IBC_GPM_MAX_NUM_UNI_CANDS + unary_max_eqprob(IBC_GPM_MAX_NUM_INTRA_CANDS-1);
  }
  else if (numCandminus2 >= 0)
  {
    if (m_binDecoder.decodeBin(Ctx::MergeIdx()))
    {
      mergeCand0 += unary_max_eqprob(numCandminus2) + 1;
    }
  }
  if (isIntra1)
  {
    mergeCand1 = IBC_GPM_MAX_NUM_UNI_CANDS + unary_max_eqprob(IBC_GPM_MAX_NUM_INTRA_CANDS-1);
  }
  else if (numCandminus2 >= 0)
  {
    if (m_binDecoder.decodeBin(Ctx::MergeIdx()))
    {
      mergeCand1 += unary_max_eqprob(numCandminus2) + 1;
    }
  }
  pu.ibcGpmMergeIdx0 = mergeCand0;
  pu.ibcGpmMergeIdx1 = mergeCand1;
  DTRACE(g_trace_ctx, D_SYNTAX, "ibc_gpm_merge_idx() ibc_gpm_splt_dir=%d merge_idx0=%d merge_idx1=%d\n", pu.ibcGpmSplitDir, pu.ibcGpmMergeIdx0, pu.ibcGpmMergeIdx1);
}

void CABACReader::ibcGpmAdaptBlendIdx(PredictionUnit& pu)
{
  if (IBC_GPM_NUM_BLENDING == 1
  )
  {
    pu.ibcGpmBldIdx = 0;
    return;
  }
  int bin0 = m_binDecoder.decodeBin(Ctx::IbcGpmBldIdx(0));
  if (bin0 == 1)
  {
    pu.ibcGpmBldIdx = 0;
  }
  else
  {
    int bin1 = m_binDecoder.decodeBin(Ctx::IbcGpmBldIdx(1));
    if (bin1 == 0)
    {
      int bin2 = m_binDecoder.decodeBin(Ctx::IbcGpmBldIdx(3));
      if (bin2 == 0)
      {
        pu.ibcGpmBldIdx = 4;
      }
      else
      {
        pu.ibcGpmBldIdx = 3;
      }
    }
    else
    {
      int bin2 = m_binDecoder.decodeBin(Ctx::IbcGpmBldIdx(2));
      if (bin2 == 0)
      {
        pu.ibcGpmBldIdx = 1;
      }
      else
      {
        pu.ibcGpmBldIdx = 2;
      }
    }
  }
  DTRACE(g_trace_ctx, D_SYNTAX, "ibc_gpm_adapt_blend_idx() ibc_gpm_bld_idx=%d\n", pu.ibcGpmBldIdx);
}
#endif

#if JVET_AC0112_IBC_LIC
void CABACReader::ibcLicFlag( CodingUnit& cu )
{
  cu.ibcLicFlag = false;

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

  cu.ibcLicFlag = m_binDecoder.decodeBin( Ctx::IbcLicFlag() );
  DTRACE(g_trace_ctx, D_SYNTAX, "cu_ibc_lic_flag() lic_flag=%d\n", cu.ibcLicFlag);
}
#endif

#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
void CABACReader::affBmFlag(PredictionUnit& pu)
{
  pu.affBMDir = 0;
  pu.affBMMergeFlag = false;
  if (!PU::isAffBMMergeFlagCoded(pu))
  {
    return;
  }
  pu.affBMMergeFlag = (m_binDecoder.decodeBin(Ctx::affBMFlag(0)));
  DTRACE(g_trace_ctx, D_SYNTAX, "aff_bm_flag() aff_bm_flag=%d\n", pu.affBMMergeFlag);
  if (pu.affBMMergeFlag)
  {
    pu.affBMDir = 1 << m_binDecoder.decodeBin(Ctx::affBMFlag(1));
    DTRACE(g_trace_ctx, D_SYNTAX, "aff_bm_flag() aff_bm_dir=%d\n", pu.affBMDir);
  }
}
#endif
void CABACReader::merge_flag( PredictionUnit& pu )
{
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  if( CU::isIBC( *pu.cu ) && !pu.cu->slice->getSPS()->getUseIbcMerge() )
  {
    pu.mergeFlag = false;
    return;
  }
#endif
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__MERGE_FLAG );

  pu.mergeFlag = (m_binDecoder.decodeBin(Ctx::MergeFlag()));

  DTRACE( g_trace_ctx, D_SYNTAX, "merge_flag() merge=%d pos=(%d,%d) size=%dx%d\n", pu.mergeFlag ? 1 : 0, pu.lumaPos().x, pu.lumaPos().y, pu.lumaSize().width, pu.lumaSize().height );

  if (pu.mergeFlag && CU::isIBC(*pu.cu))
  {
    pu.mmvdMergeFlag = false;
    pu.regularMergeFlag = false;
    return;
  }
}

void CABACReader::merge_data( PredictionUnit& pu )
{
  if (CU::isIBC(*pu.cu))
  {
#if JVET_AE0169_BIPREDICTIVE_IBC
    ibcBiPredictionFlag(pu);
#else
    pu.interDir = 1;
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
#if JVET_AA0061_IBC_MBVD
                            && !pu.ibcMbvdMergeFlag
#endif
#if JVET_AC0112_IBC_CIIP
                            && !pu.ibcCiipFlag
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
        ibcGpmAdaptBlendIdx(pu);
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
  else
  {
    CodingUnit cu = *pu.cu;
    subblock_merge_flag(*pu.cu);
    if (pu.cu->affine)
    {
#if AFFINE_MMVD
      affine_mmvd_data(pu);
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
      pu.affBMMergeFlag = false;
      if (!pu.afMmvdFlag)
      {
        affBmFlag(pu);
      }
#endif
#if INTER_LIC
      pu.affineOppositeLic = false;
      if (PU::hasOppositeLICFlag(pu) && pu.cs->sps->getUseAffMergeOppositeLic()
#if AFFINE_MMVD
        && !pu.afMmvdFlag
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
        && !pu.affBMMergeFlag
#endif
        )
      {
        pu.affineOppositeLic = m_binDecoder.decodeBin(Ctx::AffineFlagOppositeLic(0));
#if JVET_AG0276_NLIC
        if (pu.cs->sps->getUseAffAltLM() && !CU::isTLCond(*pu.cu))
        {
          pu.cu->altLMFlag = m_binDecoder.decodeBin(Ctx::AltLMFlag(0));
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
          pu.cu->altLMFlag = m_binDecoder.decodeBin(Ctx::AltLMFlag(0));
        }
      }
#endif
      merge_idx(pu);
      cu.firstPU->regularMergeFlag = false;
      return;
    }

    RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__MERGE_FLAG );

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
    const bool geoAvailable  = pu.cu->cs->slice->getSPS()->getUseGeo() && pu.cu->cs->slice->isInterB()
                              && pu.cs->sps->getMaxNumGeoCand() > 1 && pu.cu->lwidth() >= GEO_MIN_CU_SIZE
                              && pu.cu->lheight() >= GEO_MIN_CU_SIZE && pu.cu->lwidth() <= GEO_MAX_CU_SIZE
                              && pu.cu->lheight() <= GEO_MAX_CU_SIZE && pu.cu->lwidth() < 8 * pu.cu->lheight()
                              && pu.cu->lheight() < 8 * pu.cu->lwidth();
    if (geoAvailable || ciipAvailable)
    {
      cu.firstPU->regularMergeFlag = m_binDecoder.decodeBin(Ctx::RegularMergeFlag(cu.skip ? 0 : 1));
    }
    else
    {
      cu.firstPU->regularMergeFlag = true;
    }
    if (cu.firstPU->regularMergeFlag)
    {
#if ADAPT_DMVR
      bm_merge_flag(pu);
#endif
      if (cu.cs->slice->getSPS()->getUseMMVD()
#if ADAPT_DMVR
        && !pu.bmMergeFlag
#endif
        )
      {
        cu.firstPU->mmvdMergeFlag = m_binDecoder.decodeBin(Ctx::MmvdFlag(0));
        DTRACE(g_trace_ctx, D_SYNTAX, "mmvd_merge_flag() mmvd_merge=%d pos=(%d,%d) size=%dx%d\n", pu.mmvdMergeFlag ? 1 : 0, pu.lumaPos().x, pu.lumaPos().y, pu.lumaSize().width, pu.lumaSize().height);
      }
      else
      {
        cu.firstPU->mmvdMergeFlag = false;
      }
      if (cu.skip)
      {
        cu.mmvdSkip = cu.firstPU->mmvdMergeFlag;
      }
    }
    else
    {
#if ADAPT_DMVR
      pu.bmMergeFlag = false;
#endif
      pu.mmvdMergeFlag = false;
      pu.cu->mmvdSkip = false;
#if CIIP_EXTENSION
      pu.ciipPDPC = false;
#endif
      if (geoAvailable && ciipAvailable)
      {
        ciip_flag(pu);
      }
      else if (ciipAvailable)
      {
#if CIIP_EXTENSION || JVET_AG0135_AFFINE_CIIP
        ciip_flag(pu, false);
#else
        pu.ciipFlag = true;
#endif
      }
      else
      {
        pu.ciipFlag = false;
      }
      if (pu.ciipFlag)
      {
        pu.intraDir[ChannelType::LUMA]   = PLANAR_IDX;
        pu.intraDir[ChannelType::CHROMA] = PLANAR_IDX;
      }
      else
      {
        pu.cu->geoFlag = true;
#if GPM_EXTENSION
        PU::setGpmDirMode(pu);
#endif
      }

    }
  }
  if (pu.mmvdMergeFlag || pu.cu->mmvdSkip)
  {
    mmvd_merge_idx(pu);
  }
  else
  {
#if INTER_LIC
    pu.mergeOppositeLic = false;
#if JVET_AG0276_NLIC
    pu.cu->altLMFlag = false;
#endif
    if (pu.regularMergeFlag
#if ADAPT_DMVR
      && !pu.bmMergeFlag
#endif
      )
    {
      if (pu.cs->sps->getUseMergeOppositeLic() && PU::hasOppositeLICFlag(pu))
      {
        pu.mergeOppositeLic = m_binDecoder.decodeBin(Ctx::MergeFlagOppositeLic(0));
#if JVET_AG0276_NLIC
        if (pu.cs->sps->getUseAltLM() && !CU::isTLCond(*pu.cu))
        {
          pu.cu->altLMFlag = m_binDecoder.decodeBin(Ctx::AltLMFlag(0));
        }
#endif
      }
#if JVET_AG0276_NLIC
      else if (pu.cs->sps->getUseAltLM() && !CU::isTLCond(*pu.cu))
      {
        pu.cu->altLMFlag = m_binDecoder.decodeBin(Ctx::AltLMFlag(0));
      }
#endif
    }
#endif
    merge_idx(pu);
  }
}

#if GPM_BASE_CHANGE
int CABACReader::geo_merge_idx_1part(PredictionUnit& pu, const int maxCand
#if GPM_EXTENSION
  , bool isAffine
#endif
)
{
  int mrgIdx = 0;

#if GPM_EXTENSION
  CtxSet mrgIdxCtxSet = isAffine ? Ctx::GpmAffMergeIdx : Ctx::GpmMergeIdx;
#else
  CtxSet mrgIdxCtxSet = Ctx::GpmMergeIdx;
#endif
  for (; mrgIdx < maxCand + 1; ++mrgIdx)
  {
    if (!m_binDecoder.decodeBin(mrgIdxCtxSet((mrgIdx > GPM_LAST_MERGE_IDX_CABAC - 1 ? GPM_LAST_MERGE_IDX_CABAC - 1 : mrgIdx))))
    {
      break;
    }
  }

  return mrgIdx;
}
#endif

#if GPM_EXTENSION
void CABACReader::geo_mmvd_idx(PredictionUnit& pu, uint8_t partIdx)
{
  bool extMMVD = pu.cs->picHeader->getGPMMMVDTableFlag();
  int numStepCandMinus1 = (extMMVD ? GPM_EXT_MMVD_REFINE_STEP : GPM_MMVD_REFINE_STEP) - 1;
  int step = 0;
  if (m_binDecoder.decodeBin(Ctx::GeoMmvdStepMvpIdx()))
  {
    step++;
    for (; step < numStepCandMinus1; step++)
    {
      if (!m_binDecoder.decodeBinEP())
      {
        break;
      }
    }
  }

  int idxToMMVDStep[GPM_EXT_MMVD_REFINE_STEP] = { 1, 2, 3, 4, 5, 0, 6, 7, 8 };
  step = idxToMMVDStep[step];

  int direction = 0;
  int maxMMVDDir = (extMMVD ? GPM_EXT_MMVD_REFINE_DIRECTION : GPM_MMVD_REFINE_DIRECTION);
  direction = m_binDecoder.decodeBinsEP(maxMMVDDir > 4 ? 3 : 2);
  int mvpIdx = (step * maxMMVDDir + direction);
  pu.geoMMVDIdx[partIdx] = mvpIdx;
  DTRACE(g_trace_ctx, D_SYNTAX, "geo_mmvd_idx() geo_mmvd_idx%d=%d\n", (int)partIdx, mvpIdx);
}
#endif

#if GPM_EXTENSION
void CABACReader::geoAdaptiveBlendingIdx(PredictionUnit& pu)
{
  const bool largeBlend = PU::useLargeBlend(pu);
  const int ctxOffset = largeBlend ? 4 : 0;

  int bin0 = m_binDecoder.decodeBin(Ctx::GeoBldFlag(0 + ctxOffset));
  if (bin0 == 1)
  {
    pu.geoBldIdx = GEO_BLEND_DEFAULT; //1
  }
  else
  {
    int bin1 = m_binDecoder.decodeBin(Ctx::GeoBldFlag(1 + ctxOffset));
    if (bin1 == 0)
    {
      int bin2 = m_binDecoder.decodeBin(Ctx::GeoBldFlag(3 + ctxOffset));
      if (bin2 == 0)
      {
        pu.geoBldIdx = 4; //000
      }
      else
      {
        pu.geoBldIdx = 3; //001
      }
    }
    else
    {
      int bin2 = m_binDecoder.decodeBin(Ctx::GeoBldFlag(2 + ctxOffset));
      if (bin2 == 0)
      {
        pu.geoBldIdx = 1; //010
      }
      else
      {
        pu.geoBldIdx = 0; //011
      }
    }
  }

  if (largeBlend)
  {
    pu.geoBldIdx++;
  }

  DTRACE(g_trace_ctx, D_SYNTAX, "geo_adaptive_blending_idx() geo_bld_idx=%d\n", pu.geoBldIdx);
}
#endif

void CABACReader::merge_idx( PredictionUnit& pu )
{
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__MERGE_INDEX );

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
      pu.mergeIdx = 0;
      return ;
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
    pu.mergeIdx = 0;
    if ( numCandminus1 > 0 )
    {
      unsigned int unaryIdx = 0;
      for (; unaryIdx < numCandminus1; ++unaryIdx)
      {
        if (!m_binDecoder.decodeBin(Ctx::AffMergeIdx((unaryIdx > 2 ? 2 : unaryIdx))))
        {
          break;
        }
      }
      pu.mergeIdx = unaryIdx;
    }
    DTRACE( g_trace_ctx, D_SYNTAX, "aff_merge_idx() aff_merge_idx=%d\n", pu.mergeIdx );
  }
  else
  {
    int numCandminus1 = int(pu.cs->sps->getMaxNumMergeCand()) - 1;
    pu.mergeIdx       = 0;

    if (pu.cu->geoFlag)
    {
      RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET(STATS__CABAC_BITS__GEO_INDEX);
      uint32_t splitDir = 0;
      xReadTruncBinCode(splitDir, GEO_NUM_PARTITION_MODE);
      pu.geoSplitDir          = splitDir;
      const int maxNumGeoCand = pu.cs->sps->getMaxNumGeoCand();
      CHECK(maxNumGeoCand < 2, "Incorrect max number of geo candidates");
      CHECK(pu.cu->lheight() > 64 || pu.cu->lwidth() > 64, "Incorrect block size of geo flag");
      int numCandminus2 = maxNumGeoCand - 2;
      pu.mergeIdx       = 0;
      uint8_t mergeCand0 = 0;
      uint8_t mergeCand1 = 0;

#if GPM_BASE_CHANGE
#if GPM_EXTENSION
      PU::setGpmDirMode(pu);

      pu.geoBldIdx = GEO_BLEND_DEFAULT;
      if (pu.cs->sps->getUseGeoAdaptBlend())
      {
        geoAdaptiveBlendingIdx(pu);
      }
#endif

      bool isIntra0 = false;
      bool isIntra1 = false;

#if GPM_EXTENSION
      const bool mmvdAvail = PU::gpmMmvdAvail(pu);
      if (mmvdAvail)
      {
        pu.geoMMVDFlag[0] = m_binDecoder.decodeBin(Ctx::GeoMmvdFlag());
        if (pu.geoMMVDFlag[0])
        {
          geo_mmvd_idx(pu, 0);
        }
      }
      else
      {
        pu.geoMMVDFlag[0] = false;
      }

      const int maxNumAffGpmCand = pu.cs->sps->getMaxNumAffineMergeCand();
      int numAffGpmCandMinus2 = maxNumAffGpmCand - 2;
      const bool isAffGPMValid = PU::isAffineGPMValid(pu);

      bool parseAffineP0 = isAffGPMValid;
      parseAffineP0 = parseAffineP0 && !pu.geoMMVDFlag[0];
      pu.gpmAffFlag[0] = parseAffineP0 ? m_binDecoder.decodeBin( Ctx::AffineFlag( DeriveCtx::CtxAffineFlag(*pu.cu) ) ) : false;

      const int numGpmInterCand = pu.cs->sps->getNumGpmInterCand();

      bool parseIntraP0 = PU::gpmIntraAvail(pu);
      parseIntraP0 = parseIntraP0 && !pu.gpmAffFlag[0];
      parseIntraP0 = parseIntraP0 && !pu.geoMMVDFlag[0];

      if (parseIntraP0)
      {
        isIntra0 = m_binDecoder.decodeBin(Ctx::GPMIntraFlag()) ? true : false;
      }

      if (mmvdAvail)
      {
        pu.geoMMVDFlag[1] = m_binDecoder.decodeBin(Ctx::GeoMmvdFlag());
        if (pu.geoMMVDFlag[1])
        {
          geo_mmvd_idx(pu, 1);
        }
      }
      else
      {
        pu.geoMMVDFlag[1] = false;
      }

      bool parseAffineP1 = isAffGPMValid;
      parseAffineP1 = parseAffineP1 && !pu.geoMMVDFlag[1];
      pu.gpmAffFlag[1] = parseAffineP1 ? m_binDecoder.decodeBin( Ctx::AffineFlag( DeriveCtx::CtxAffineFlag(*pu.cu) ) ) : false;

      bool parseIntraP1 = PU::gpmIntraAvail(pu) && !isIntra0;
      parseIntraP1 = parseIntraP1 && !pu.gpmAffFlag[1];
      parseIntraP1 = parseIntraP1 && !pu.geoMMVDFlag[1];

      if (parseIntraP1)
      {
        isIntra1 = m_binDecoder.decodeBin(Ctx::GPMIntraFlag()) ? true : false;
      }
#endif

      if (isIntra0)
      {
#if GPM_EXTENSION
        mergeCand0 = numGpmInterCand + unary_max_eqprob(GEO_MAX_NUM_INTRA_CANDS - 1);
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
        mergeCand0 = geo_merge_idx_1part(pu, numCandPart0, pu.gpmAffFlag[0]);
#else
        mergeCand0 = geo_merge_idx_1part(pu, numCandPart0);
#endif
      }

      if (isIntra1)
      {
#if GPM_EXTENSION
        mergeCand1 = numGpmInterCand + unary_max_eqprob(GEO_MAX_NUM_INTRA_CANDS - 1);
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
          mergeCand1 = geo_merge_idx_1part(pu, numCandPart1, pu.gpmAffFlag[1]);
#else
          mergeCand1 = geo_merge_idx_1part(pu, numCandPart1);
#endif
        }
#if GPM_EXTENSION
        else if (pu.gpmAffFlag[1] || pu.gpmAffFlag[0])
        {
          if (!pu.gpmAffFlag[1])
          {
            // part0 affine, part1 normal
            mergeCand1 = geo_merge_idx_1part(pu, numCandminus2);
          }
          else if (pu.gpmAffFlag[1] && pu.gpmAffFlag[0])
          {
            // part0 affine, part1 affine
            int numCandPart1 = numAffGpmCandMinus2 - 1;
            mergeCand1 = geo_merge_idx_1part(pu, numCandPart1, true);
            mergeCand1 += mergeCand1 >= mergeCand0 ? 1 : 0;
          }
          else
          {
            // part0 normal, part1 affine
            mergeCand1 = geo_merge_idx_1part(pu, numAffGpmCandMinus2, true);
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
          int numCandPart1 = numCandminus2 - 1;
          mergeCand1 = geo_merge_idx_1part(pu, numCandPart1);
          mergeCand1 += mergeCand1 >= mergeCand0 ? 1 : 0;
#if GPM_EXTENSION
          }
          else
          {
            mergeCand1 = geo_merge_idx_1part(pu, numCandminus2);
          }
#endif
        }
      }

#if GPM_EXTENSION
      pu.gpmIntraFlag = isIntra0 || isIntra1;
#endif
#else
      if (m_binDecoder.decodeBin(Ctx::MergeIdx()))
      {
        mergeCand0 += unary_max_eqprob(numCandminus2) + 1;
      }
      if (numCandminus2 > 0)
      {
        if (m_binDecoder.decodeBin(Ctx::MergeIdx()))
        {
          mergeCand1 += unary_max_eqprob(numCandminus2 - 1) + 1;
        }
      }
      mergeCand1 += mergeCand1 >= mergeCand0 ? 1 : 0;
#endif
      pu.geoMergeIdx = { mergeCand0, mergeCand1 };
      DTRACE(g_trace_ctx, D_SYNTAX, "merge_idx() geo_split_dir=%d\n", splitDir);
      DTRACE(g_trace_ctx, D_SYNTAX, "merge_idx() geo_idx0=%d\n", mergeCand0);
      DTRACE(g_trace_ctx, D_SYNTAX, "merge_idx() geo_idx1=%d\n", mergeCand1);
      return;
    }

    if (CU::isIBC(*pu.cu))
    {
#if JVET_AA0061_IBC_MBVD
#if JVET_AE0169_BIPREDICTIVE_IBC
      if (pu.ibcMbvdMergeFlag && (pu.interDir == 1 || pu.ibcMergeIdx1 >= 0))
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
        pu.mergeIdx = pu.ibcGpmMergeIdx0 < IBC_GPM_MAX_NUM_UNI_CANDS ? pu.ibcGpmMergeIdx0 : pu.ibcGpmMergeIdx1;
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
    }
#endif
#if CMVP
    else
    {
      int blkSizeThresForAddCMVP = 128;
      uint32_t numCmvpCands = (pu.lumaSize().width + pu.lumaSize().height < blkSizeThresForAddCMVP) ? NUM_ADD_CMVP_CANDS : 0;
      numCandminus1 = int(pu.cs->sps->getMaxNumMergeCand()) + numCmvpCands - 1;
    }
#endif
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
    if (numCandminus1 > 0)
    {
#if NON_ADJACENT_MRG_CAND
      unsigned int uiUnaryIdx = 0;
      for (; uiUnaryIdx < numCandminus1; ++uiUnaryIdx)
      {
        if (!m_binDecoder.decodeBin(Ctx::MergeIdx((uiUnaryIdx > LAST_MERGE_IDX_CABAC - 1 ? LAST_MERGE_IDX_CABAC - 1 : uiUnaryIdx))))
        {
          break;
        }
      }
#if JVET_AE0169_BIPREDICTIVE_IBC && JVET_AA0061_IBC_MBVD
      if (pu.ibcMbvdMergeFlag)
      {
        pu.ibcMergeIdx1 = uiUnaryIdx;
      }
      else
#endif
      pu.mergeIdx = uiUnaryIdx;
#else
      if (m_binDecoder.decodeBin(Ctx::MergeIdx()))
      {
        pu.mergeIdx++;
        for (; pu.mergeIdx < numCandminus1; pu.mergeIdx++)
        {
          if (!m_binDecoder.decodeBinEP())
          {
            break;
          }
        }
      }
#endif
     
    }
#if JVET_AE0169_BIPREDICTIVE_IBC && JVET_AA0061_IBC_MBVD
    if (pu.ibcMbvdMergeFlag) 
      DTRACE( g_trace_ctx, D_SYNTAX, "merge_idx() ibc_merge_idx1=%d\n", pu.ibcMergeIdx1 ); 
    else 
#endif
    DTRACE(g_trace_ctx, D_SYNTAX, "merge_idx() merge_idx=%d\n", pu.mergeIdx);
#if ADAPT_DMVR
    if (pu.bmMergeFlag && pu.bmDir == 2)
    {
      pu.mergeIdx += BM_MRG_MAX_NUM_CANDS;
    }
#endif
  }
}

#if JVET_AE0169_BIPREDICTIVE_IBC
void CABACReader::ibcBiPredictionFlag( PredictionUnit& pu )
{
  if (!pu.cs->slice->getBiPredictionIBCFlag())
  {
    pu.interDir = 1;
    return;
  }
#if JVET_AC0112_IBC_LIC || JVET_AA0070_RRIBC
  if (!pu.mergeFlag)
  {
#if JVET_AC0112_IBC_LIC
    if (pu.cu->ibcLicFlag)
    {
      pu.interDir = 1;
      return;
    }
#endif
#if JVET_AA0070_RRIBC
    if (pu.cu->rribcFlipType)
    {
      pu.interDir = 1;
      return;
    }
#endif
  }
#endif
  pu.interDir = m_binDecoder.decodeBin(Ctx::BiPredIbcFlag(pu.mergeFlag ? 0 : 1)) ? 3 : 1;

  DTRACE( g_trace_ctx, D_SYNTAX, "ibc_bi_prediction_flag() inter_dir=%d\n", pu.interDir );
}

void CABACReader::ibcMergeIdx1( PredictionUnit& pu )
{
  if (pu.interDir != 3)
  {
    return;
  }

  int numCandminus2 = int(pu.cs->sps->getMaxNumIBCMergeCand()) - pu.mergeIdx - 2;
  pu.ibcMergeIdx1   = pu.mergeIdx + 1;
  if( numCandminus2 > 0 )
  {
    const CtxSet mrgIdxCtxSet = Ctx::MergeIdx;
    unsigned int uiUnaryIdx = 0;
    for (; uiUnaryIdx < numCandminus2; ++uiUnaryIdx)
    {
      if (!m_binDecoder.decodeBin(mrgIdxCtxSet((uiUnaryIdx > LAST_MERGE_IDX_CABAC - 1 ? LAST_MERGE_IDX_CABAC - 1 : uiUnaryIdx))))
      {
        break;
      }
    }
    pu.ibcMergeIdx1 += uiUnaryIdx;
  }

  DTRACE( g_trace_ctx, D_SYNTAX, "ibc_merge_idx1() ibc_merge_idx1=%d\n", pu.ibcMergeIdx1 );
}
#endif

void CABACReader::mmvd_merge_idx(PredictionUnit& pu)
{
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET(STATS__CABAC_BITS__MERGE_INDEX);

  int mvdBaseIdx = 0;
  if (pu.cs->sps->getMaxNumMergeCand() > 1)
  {
    static_assert(MmvdIdx::BASE_MV_NUM == 2, "");
    mvdBaseIdx = m_binDecoder.decodeBin(Ctx::MmvdMergeIdx());
  }
  DTRACE(g_trace_ctx, D_SYNTAX, "base_mvp_idx() base_mvp_idx=%d\n", mvdBaseIdx);
  int numStepCandMinus1 = MmvdIdx::REFINE_STEP - 1;
  int mvdStep           = 0;
  if (m_binDecoder.decodeBin(Ctx::MmvdStepMvpIdx()))
  {
    mvdStep++;
    for (; mvdStep < numStepCandMinus1; mvdStep++)
    {
      if (!m_binDecoder.decodeBinEP())
      {
        break;
      }
    }
  }
  DTRACE(g_trace_ctx, D_SYNTAX, "MmvdStepMvpIdx() MmvdStepMvpIdx=%d\n", mvdStep);
  const int mvdPosition = m_binDecoder.decodeBinsEP(2);
  DTRACE(g_trace_ctx, D_SYNTAX, "pos() pos=%d\n", mvdPosition);
  pu.mmvdMergeIdx.pos.position = mvdPosition;
  pu.mmvdMergeIdx.pos.step     = mvdStep;
  pu.mmvdMergeIdx.pos.baseIdx  = mvdBaseIdx;
  DTRACE(g_trace_ctx, D_SYNTAX, "mmvd_merge_idx() mmvd_merge_idx=%d\n", pu.mmvdMergeIdx);
}

#if AFFINE_MMVD
void CABACReader::affine_mmvd_data(PredictionUnit& pu)
{
  if (!pu.cs->sps->getUseAffineMmvdMode() || !pu.mergeFlag || !pu.cu->affine)
  {
    return;
  }

  pu.afMmvdFlag = (m_binDecoder.decodeBin(Ctx::AfMmvdFlag()));
  DTRACE(g_trace_ctx, D_SYNTAX, "affine_mmvd_flag() af_mmvd_merge=%d pos=(%d,%d) size=%dx%d\n", pu.afMmvdFlag ? 1 : 0, pu.lumaPos().x, pu.lumaPos().y, pu.lumaSize().width, pu.lumaSize().height);

  if (!pu.afMmvdFlag)
  {
    return;
  }

  // Base affine merge candidate idx
  uint8_t afMmvdBaseIdx = 0;
  int numCandminus1_base = AF_MMVD_BASE_NUM - 1;
  if (numCandminus1_base > 0)
  {
    // to support more base candidates
    if (m_binDecoder.decodeBin(Ctx::AfMmvdIdx()))
    {
      afMmvdBaseIdx++;
      for (; afMmvdBaseIdx < numCandminus1_base; afMmvdBaseIdx++)
      {
        if (!m_binDecoder.decodeBinEP())
        {
          break;
        }
      }
    }
  }
  pu.afMmvdBaseIdx = afMmvdBaseIdx;
  DTRACE(g_trace_ctx, D_SYNTAX, "afMmvd_base_idx() afMmvd_base_idx=%d\n", afMmvdBaseIdx);

  {
    // Decode Step Value
    uint8_t stepOffset = 0;
    int numCandminus1_step = AF_MMVD_STEP_NUM - 1;
    if (numCandminus1_step > 0)
    {
      if (m_binDecoder.decodeBin(Ctx::AfMmvdOffsetStep()))
      {
        stepOffset++;
        for (; stepOffset < numCandminus1_step; stepOffset++)
        {
          if (!m_binDecoder.decodeBinEP())
          {
            break;
          }
        }
      }
    }
    pu.afMmvdStep = stepOffset;
    DTRACE(g_trace_ctx, D_SYNTAX, "afMmvd_offsetStep() afMmvd_offSetstep=%d\n", stepOffset);

    // Decode offset direction
    uint8_t b0 = 0, b1 = 0;
    b0 = m_binDecoder.decodeBinEP();
    b1 = m_binDecoder.decodeBinEP();
    uint8_t offDir = (b1 << 1) | b0;
    pu.afMmvdDir = offDir;
    DTRACE(g_trace_ctx, D_SYNTAX, "afMmvd_offsetDir() afMmvd_offsetDir=%d\n", offDir);
  }
}
#endif

#if JVET_AA0061_IBC_MBVD
void CABACReader::ibcMbvdData(PredictionUnit& pu)
{
  if (!pu.cs->sps->getUseIbcMbvd() || !pu.mergeFlag || !CU::isIBC(*pu.cu))
  {
    return;
  }

  pu.ibcMbvdMergeFlag = (m_binDecoder.decodeBin(Ctx::IbcMbvdFlag()));
  DTRACE(g_trace_ctx, D_SYNTAX, "ibc_mbvd_data() ibc_mbvd_flag=%d pos=(%d,%d) size=%dx%d\n", pu.ibcMbvdMergeFlag ? 1 : 0, pu.lumaPos().x, pu.lumaPos().y, pu.lumaSize().width, pu.lumaSize().height);

  if (!pu.ibcMbvdMergeFlag)
  {
    return;
  }
#if JVET_AE0169_BIPREDICTIVE_IBC
  int biMbvdMode = 0;
  if (pu.interDir == 3)
  {
    biMbvdMode = m_binDecoder.decodeBin(Ctx::IbcMbvdFlag(1)) + 1;
    DTRACE(g_trace_ctx, D_SYNTAX, "ibc_mbvd_data() bi_mbvd_mode=%d\n", biMbvdMode);
  }
#endif

  // Base IBC merge candidate idx
  uint8_t var0 = 0;
#if JVET_AE0169_BIPREDICTIVE_IBC
  int numBaseCandMinus1 = std::min(int(pu.cs->sps->getMaxNumIBCMergeCand()) - 1, IBC_MBVD_BASE_NUM - 1);
#else
  int numBaseCandMinus1 = IBC_MBVD_BASE_NUM - 1;
#endif
  if (numBaseCandMinus1 > 0)
  {
    // to support more base candidates
    if (m_binDecoder.decodeBin(Ctx::IbcMbvdMergeIdx()))
    {
      var0++;
      for (; var0 < numBaseCandMinus1; var0++)
      {
        if (!m_binDecoder.decodeBinEP())
        {
          break;
        }
      }
    }
  }
  DTRACE(g_trace_ctx, D_SYNTAX, "ibc_mbvd_data() base_idx=%d\n", var0);

  const int mbvdsPerBase =
                           IBC_MBVD_MAX_REFINE_NUM;

#if JVET_AE0169_BIPREDICTIVE_IBC
  int ibcMbvdSizeEnc = IBC_MBVD_SIZE_ENC;
  uint8_t var1 = var0;
  if (biMbvdMode == 2)
  {
    // Base IBC merge candidate idx
    if (var1 < numBaseCandMinus1 && numBaseCandMinus1 > 0)
    {
      if (m_binDecoder.decodeBinEP())
      {
        var1++;
        // to support more base candidates
        if (var1 < numBaseCandMinus1 && m_binDecoder.decodeBin(Ctx::IbcMbvdMergeIdx()))
        {
          var1++;
          for (; var1 < numBaseCandMinus1; var1++)
          {
            if (!m_binDecoder.decodeBinEP())
            {
              break;
            }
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
  int numCandStepMinus1 = ((ibcMbvdSizeEnc + riceParVal - 1) >> ricePar) - 1;
  unsigned int uiUnaryIdx = 0;
  int remain = ibcMbvdSizeEnc;
  for (; uiUnaryIdx < numCandStepMinus1; ++uiUnaryIdx, remain -= riceParVal)
  {
    if (!m_binDecoder.decodeBin(Ctx::IbcMbvdStepMvpIdx((uiUnaryIdx > LAST_MERGE_MMVD_IDX_CABAC - 1 ? LAST_MERGE_MMVD_IDX_CABAC - 1 : uiUnaryIdx))))
    {
      break;
    }
  }
  int length = (biMbvdMode != 2 || uiUnaryIdx < numCandStepMinus1) ? ricePar : ceilLog2(remain);
  uiUnaryIdx <<= ricePar;
  int temp = 0;
  if (length > 0)
  {
    temp = m_binDecoder.decodeBinsEP(length);
  }
  uiUnaryIdx += temp;
  pu.ibcMbvdMergeIdx = var0 * mbvdsPerBase + uiUnaryIdx;
  DTRACE(g_trace_ctx, D_SYNTAX, "ibc_mbvd_data() ibc_merge_idx=%d\n", pu.ibcMbvdMergeIdx);

  if (biMbvdMode == 1)
  {
    pu.ibcMergeIdx1 = -1;
  }
  else if (biMbvdMode == 2)
  {
    if (var0 == var1)
    {
      ibcMbvdSizeEnc = IBC_MBVD_SIZE_ENC - (uiUnaryIdx + 1);
    }
    else
    {
      ibcMbvdSizeEnc = IBC_MBVD_SIZE_ENC;
    }
    numCandStepMinus1 = ((ibcMbvdSizeEnc + riceParVal - 1) >> ricePar) - 1;
    unsigned int uiUnaryIdx1 = 0;

    int remain1 = ibcMbvdSizeEnc;
    for (; uiUnaryIdx1 < numCandStepMinus1; ++uiUnaryIdx1, remain1 -= riceParVal)
    {
      if (!m_binDecoder.decodeBin(Ctx::IbcMbvdStepMvpIdx((uiUnaryIdx1 > LAST_MERGE_MMVD_IDX_CABAC - 1 ? LAST_MERGE_MMVD_IDX_CABAC - 1 : uiUnaryIdx1))))
      {
        break;
      }
    }
    int length1 = ((var0 != var1) || (uiUnaryIdx1 < numCandStepMinus1)) ? ricePar : ceilLog2(remain1);
    uiUnaryIdx1 <<= ricePar;
    int temp1 = 0;
    if (length1 > 0)
    {
      temp1 = m_binDecoder.decodeBinsEP(length1);
    }
    uiUnaryIdx1 += temp1;
    if (var0 == var1)
    {
      uiUnaryIdx1 += (uiUnaryIdx + 1);
    }
    pu.ibcMergeIdx1 = var1 * mbvdsPerBase + uiUnaryIdx1 + IBC_MRG_MAX_NUM_CANDS;
    DTRACE(g_trace_ctx, D_SYNTAX, "ibc_mbvd_data() ibc_merge_idx1=%d\n", pu.ibcMergeIdx1 - IBC_MRG_MAX_NUM_CANDS);
  }
#else
  unsigned int uiUnaryIdx = 0;
  unsigned int ricePar = 1;
  int numCandStepMinus1 = (IBC_MBVD_SIZE_ENC >> ricePar) - 1;
  int temp = 0;
  temp = m_binDecoder.decodeBinsEP(ricePar);

  for (; uiUnaryIdx < numCandStepMinus1; ++uiUnaryIdx)
  {
    if (!m_binDecoder.decodeBin(Ctx::IbcMbvdStepMvpIdx((uiUnaryIdx > LAST_MERGE_MMVD_IDX_CABAC - 1 ? LAST_MERGE_MMVD_IDX_CABAC - 1 : uiUnaryIdx))))
    {
      break;
    }
  }
  uiUnaryIdx <<= ricePar;
  uiUnaryIdx += temp;
  pu.ibcMbvdMergeIdx = var0 * mbvdsPerBase + uiUnaryIdx;
  DTRACE(g_trace_ctx, D_SYNTAX, "ibc_mbvd_data() merge_idx=%d\n", pu.ibcMbvdMergeIdx);
#endif
}
#endif

void CABACReader::inter_pred_idc( PredictionUnit& pu )
{
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__INTER_DIR );

  if( pu.cs->slice->isInterP() )
  {
    pu.interDir = 1;
    return;
  }
  if( !(PU::isBipredRestriction(pu)) )
  {
    unsigned ctxId = DeriveCtx::CtxInterDir(pu);
    if (m_binDecoder.decodeBin(Ctx::InterDir(ctxId)))
    {
      DTRACE( g_trace_ctx, D_SYNTAX, "inter_pred_idc() ctx=%d value=%d pos=(%d,%d)\n", ctxId, 3, pu.lumaPos().x, pu.lumaPos().y );
      pu.interDir = 3;
      return;
    }
  }
#if CTU_256
  if (m_binDecoder.decodeBin(Ctx::InterDir(7)))
#else
  if (m_binDecoder.decodeBin(Ctx::InterDir(5)))
#endif
  {
#if CTU_256
    DTRACE( g_trace_ctx, D_SYNTAX, "inter_pred_idc() ctx=7 value=%d pos=(%d,%d)\n", 2, pu.lumaPos().x, pu.lumaPos().y );
#else
    DTRACE( g_trace_ctx, D_SYNTAX, "inter_pred_idc() ctx=5 value=%d pos=(%d,%d)\n", 2, pu.lumaPos().x, pu.lumaPos().y );
#endif
    pu.interDir = 2;
    return;
  }
#if CTU_256
  DTRACE( g_trace_ctx, D_SYNTAX, "inter_pred_idc() ctx=7 value=%d pos=(%d,%d)\n", 1, pu.lumaPos().x, pu.lumaPos().y );
#else
  DTRACE( g_trace_ctx, D_SYNTAX, "inter_pred_idc() ctx=5 value=%d pos=(%d,%d)\n", 1, pu.lumaPos().x, pu.lumaPos().y );
#endif
  pu.interDir = 1;
  return;
}

void CABACReader::ref_idx( PredictionUnit &pu, RefPicList eRefList )
{
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__REF_FRM_IDX );

  if ( pu.cu->smvdMode )
  {
    pu.refIdx[eRefList] = pu.cs->slice->getSymRefIdx( eRefList );
    return;
  }
#if AMVP_MERGE_MODE
  if (pu.amvpMergeModeFlag[1 - eRefList])
  {
    if (pu.cs->slice->getAmvpMergeModeOnlyOneValidRefIdx(eRefList) >= 0)
    {
      pu.refIdx[eRefList] = pu.cs->slice->getAmvpMergeModeOnlyOneValidRefIdx(eRefList);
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

  if (numRef <= 1 || !m_binDecoder.decodeBin(Ctx::RefPic()))
  {
    if( numRef > 1 )
    {
      DTRACE( g_trace_ctx, D_SYNTAX, "ref_idx() value=%d pos=(%d,%d)\n", 0, pu.lumaPos().x, pu.lumaPos().y );
    }
    pu.refIdx[eRefList] = 0;
    return;
  }
  if (numRef <= 2 || !m_binDecoder.decodeBin(Ctx::RefPic(1)))
  {
    DTRACE( g_trace_ctx, D_SYNTAX, "ref_idx() value=%d pos=(%d,%d)\n", 1, pu.lumaPos().x, pu.lumaPos().y );
    pu.refIdx[eRefList] = 1;
    return;
  }
  for( int idx = 3; ; idx++ )
  {
    if (numRef <= idx || !m_binDecoder.decodeBinEP())
    {
      pu.refIdx[eRefList] = (signed char)( idx - 1 );
      DTRACE( g_trace_ctx, D_SYNTAX, "ref_idx() value=%d pos=(%d,%d)\n", idx-1, pu.lumaPos().x, pu.lumaPos().y );
      return;
    }
  }
}
#if MULTI_HYP_PRED
int CABACReader::ref_idx_mh(const int numRef)
{
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET(STATS__CABAC_BITS__REF_FRM_IDX);

  if (numRef <= 1 || !m_binDecoder.decodeBin(Ctx::MHRefPic()))
  {
    return 0;
  }
  if (numRef <= 2 || !m_binDecoder.decodeBin(Ctx::MHRefPic(1)))
  {
    return 1;
  }
  for (int idx = 3; ; idx++)
  {
    if (numRef <= idx || !m_binDecoder.decodeBinEP())
    {
      return(idx - 1);
    }
  }
}
#endif
void CABACReader::mvp_flag( PredictionUnit& pu, RefPicList eRefList )
{
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__MVP_IDX );

#if AMVP_MERGE_MODE
  if (pu.amvpMergeModeFlag[eRefList])
  {
    return;
  }
#endif
#if AMVP_MERGE_MODE
  if (pu.amvpMergeModeFlag[1 - eRefList] == true
#if JVET_AE0169_BIPREDICTIVE_IBC
      && !CU::isIBC(*pu.cu)
#endif
  )
  {
    unsigned mvpIdx = 0;
    mvpIdx = m_binDecoder.decodeBin(Ctx::MVPIdx());
    if (mvpIdx == 0)
    {
      pu.mvpIdx[eRefList] = mvpIdx + m_binDecoder.decodeBinEP();
    }
    else
    {
      pu.mvpIdx[eRefList] = mvpIdx + 1;
    }
    return;
  }
#endif
  unsigned mvpIdx = m_binDecoder.decodeBin(Ctx::MVPIdx());
  DTRACE(g_trace_ctx, D_SYNTAX, "mvp_flag() value=%d pos=(%d,%d)\n", mvpIdx, pu.lumaPos().x, pu.lumaPos().y);
  pu.mvpIdx[eRefList] = mvpIdx;
  DTRACE(g_trace_ctx, D_SYNTAX, "mvpIdx(refList:%d)=%d\n", eRefList, mvpIdx);
}

#if JVET_AG0135_AFFINE_CIIP
void CABACReader::ciipAffineFlag(PredictionUnit& pu)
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
    pu.ciipAffine = m_binDecoder.decodeBin(Ctx::CiipAffineFlag(ctxId));

    DTRACE( g_trace_ctx, D_SYNTAX, "ciipAffineFlag() pos=(%d,%d) size=%dx%d ciipAffine=%d ctxId=%d\n", pu.lumaPos().x, pu.lumaPos().y, pu.lumaSize().width, pu.lumaSize().height, pu.ciipAffine ? 1 : 0, ctxId );
  }
  else
  {
    pu.ciipAffine = false;
  }
}
#endif

void CABACReader::ciip_flag(PredictionUnit &pu
#if CIIP_EXTENSION || JVET_AG0135_AFFINE_CIIP
                          , bool parseFlag
#endif
)
{
  if (!pu.cs->sps->getUseCiip())
  {
    pu.ciipFlag = false;
#if CIIP_EXTENSION
    pu.ciipPDPC = false;
#endif
#if JVET_AG0135_AFFINE_CIIP
    pu.ciipAffine = false;
#endif
    return;
  }
  if (pu.cu->skip)
  {
    pu.ciipFlag = false;
#if CIIP_EXTENSION
    pu.ciipPDPC = false;
#endif
#if JVET_AG0135_AFFINE_CIIP
    pu.ciipAffine = false;
#endif
    return;
  }

  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET(STATS__CABAC_BITS__MH_INTRA_FLAG);

#if CIIP_EXTENSION || JVET_AG0135_AFFINE_CIIP
  if (parseFlag)
  {
#endif
  pu.ciipFlag = (m_binDecoder.decodeBin(Ctx::CiipFlag()));
  DTRACE(g_trace_ctx, D_SYNTAX, "ciip_flag() Ciip=%d pos=(%d,%d) size=%dx%d\n", pu.ciipFlag ? 1 : 0, pu.lumaPos().x,
         pu.lumaPos().y, pu.lumaSize().width, pu.lumaSize().height);
#if CIIP_EXTENSION || JVET_AG0135_AFFINE_CIIP
  }
  else
  {
    pu.ciipFlag = true;
  }
#endif

#if CIIP_EXTENSION && JVET_AG0135_AFFINE_CIIP
  pu.ciipPDPC = false;
  if (pu.ciipFlag)
  {
    ciipAffineFlag( pu );

    if (pu.ciipAffine)
    {
      pu.cu->affine = true;
    }
    else
    {
    pu.ciipPDPC = (m_binDecoder.decodeBin(Ctx::CiipFlag(1)));
    DTRACE(g_trace_ctx, D_SYNTAX, "ciip_flag() ciip_pdpc_flag=%d pos=(%d,%d) size=%dx%d\n", pu.ciipPDPC ? 1 : 0, pu.lumaPos().x, pu.lumaPos().y, pu.lumaSize().width, pu.lumaSize().height);
    }
  }
#elif CIIP_EXTENSION
  pu.ciipPDPC = false;
  if (pu.ciipFlag)
  {
    pu.ciipPDPC = (m_binDecoder.decodeBin(Ctx::CiipFlag(1)));
    DTRACE(g_trace_ctx, D_SYNTAX, "ciip_flag() ciip_pdpc_flag=%d pos=(%d,%d) size=%dx%d\n", pu.ciipPDPC ? 1 : 0, pu.lumaPos().x, pu.lumaPos().y, pu.lumaSize().width, pu.lumaSize().height);
  }
#elif JVET_AG0135_AFFINE_CIIP
  if (pu.ciipFlag)
  {
    ciipAffineFlag(pu);
    if (pu.ciipAffine)
    {
      pu.cu->affine = true;
    }
  }
#endif
}
#if MULTI_HYP_PRED
void CABACReader::mh_pred_data(PredictionUnit& pu)
{
  pu.numSignalledHyps = 0;
  pu.numAddHyps = 0;
  pu.addHypData.clear();
  if (!pu.cs->sps->getUseInterMultiHyp() || !pu.cs->slice->isInterB())
  {
    return;
  }
  if (pu.ciipFlag)
  {
    return;
  }
#if ADAPT_DMVR
  if (pu.bmMergeFlag)
  {
    return;
  }
#endif
#if JVET_AG0276_NLIC
  if (pu.mergeFlag && pu.cu->altLMFlag)
  {
    return;
  }
#endif
  if (pu.mergeFlag && pu.cu->affine)
  {
    return;
  }
#if INTER_LIC
  if (pu.mergeFlag && pu.mergeOppositeLic)
  {
    return;
  }
  if (pu.mergeFlag && pu.affineOppositeLic)
  {
    return;
  }
#endif
  if (pu.cu->geoFlag)
  {
    return;
  }
  if (!pu.mergeFlag && pu.cu->bcwIdx == BCW_DEFAULT)
  {
    return;
  }
  if (!pu.mergeFlag && pu.cu->affine && pu.cu->imv)
  {
    return;
  }
  if( CU::isIBC( *pu.cu ) )
  {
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
    return;
  }
  const int numMHRef = pu.cs->slice->getNumMultiHypRefPics();
  const int maxNumGeoCand = pu.cs->sps->getMaxNumGeoCand();

  CHECK(maxNumGeoCand < 2, "Incorrect max number of geo candidates");
  int numCandminus2 = maxNumGeoCand - 2;
  const size_t maxNumAddHyps = pu.cs->sps->getMaxNumAddHyps();
  pu.numSignalledHyps = 0;
  for (int i = 0; i < maxNumAddHyps; i++)
  {
    if (m_binDecoder.decodeBin(Ctx::MultiHypothesisFlag(i == 0 ? 0 : 1)) == 0)
    {
      break;
    }
    pu.numSignalledHyps++;
    CHECK(numMHRef <= 0, "Multi Hyp: numMHRef <= 0");
    MultiHypPredictionData mhData;
    mhData.isMrg = m_binDecoder.decodeBin(Ctx::MultiHypothesisFlag(2));
    if (mhData.isMrg)
    {
      int mergeCand0 = 0;
      if (m_binDecoder.decodeBin(Ctx::MergeIdx()))
      {
        mergeCand0 += unary_max_eqprob(numCandminus2) + 1;
      }
      mhData.mrgIdx = mergeCand0;
    }
    else
    {
      mhData.refIdx = ref_idx_mh(numMHRef);
      CHECK(mhData.refIdx < 0, "Multi Hyp: mhData.refIdx < 0");
      CHECK(mhData.refIdx >= numMHRef, "Multi Hyp: mhData.refIdx >= numMHRef");
      mvd_coding(mhData.mvd);
      mhData.mvpIdx = m_binDecoder.decodeBin(Ctx::MVPIdx());
    }
    mhData.weightIdx = unary_max_symbol(Ctx::MHWeight(), Ctx::MHWeight(1), pu.cs->sps->getNumAddHypWeights() - 1);
    pu.addHypData.push_back(mhData);
    pu.numAddHyps++;
  }
}
#endif
//================================================================================
//  clause 7.3.8.8
//--------------------------------------------------------------------------------
//    void  transform_tree      ( cs, area, cuCtx, chromaCbfs )
//    bool  split_transform_flag( depth )
//    bool  cbf_comp            ( area, depth )
//================================================================================

void CABACReader::transform_tree( CodingStructure &cs, Partitioner &partitioner, CUCtx& cuCtx,                         const PartSplit ispType, const int subTuIdx 
#if JVET_AE0102_LFNST_CTX
  , const bool codeTuCoeff
#endif
)
{
  const UnitArea&   area = partitioner.currArea();
  CodingUnit       &cu           = *cs.getCU(area.block(partitioner.chType), partitioner.chType);
  int       subTuCounter = subTuIdx;

  // split_transform_flag
  bool split = partitioner.canSplit(TU_MAX_TR_SPLIT, cs
#if JVET_AI0087_BTCUS_RESTRICTION
    , false, false
#endif
  );
  const unsigned  trDepth = partitioner.currTrDepth;

  if( cu.sbtInfo && partitioner.canSplit( PartSplit( cu.getSbtTuSplit() ), cs 
#if JVET_AI0087_BTCUS_RESTRICTION
    , false, false
#endif
  ) )
  {
    split = true;
  }

  if( split )
  {
    if (partitioner.canSplit(TU_MAX_TR_SPLIT, cs
#if JVET_AI0087_BTCUS_RESTRICTION
      , false, false
#endif
    ))
    {
#if ENABLE_TRACING
      const CompArea &tuArea = partitioner.currArea().block(partitioner.chType);
      DTRACE(g_trace_ctx, D_SYNTAX, "transform_tree() maxTrSplit chType=%d pos=(%d,%d) size=%dx%d\n",
             partitioner.chType, tuArea.x, tuArea.y, tuArea.width, tuArea.height);

#endif
      partitioner.splitCurrArea(TU_MAX_TR_SPLIT, cs);
    }
    else if (cu.sbtInfo && partitioner.canSplit(PartSplit(cu.getSbtTuSplit()), cs
#if JVET_AI0087_BTCUS_RESTRICTION
      , false, false
#endif
    ))
    {
      partitioner.splitCurrArea(PartSplit(cu.getSbtTuSplit()), cs);
    }
    else
    {
      THROW("Implicit TU split not available!");
    }

    do
    {
      transform_tree( cs, partitioner, cuCtx,          ispType, subTuCounter );
      subTuCounter += subTuCounter != -1 ? 1 : 0;
    } while( partitioner.nextPart( cs ) );

    partitioner.exitCurrSplit();
  }
  else
  {
    TransformUnit &tu = cs.addTU( CS::getArea( cs, area, partitioner.chType ), partitioner.chType );
    unsigned numBlocks = ::getNumberValidTBlocks( *cs.pcv );
    tu.checkTuNoResidual( partitioner.currPartIdx() );
    const bool usePlt = cs.sps->getPLTMode();

    for( unsigned compID = COMPONENT_Y; compID < numBlocks; compID++ )
    {
      if( tu.blocks[compID].valid() )
      {
        tu.getCoeffs( ComponentID( compID ) ).fill( 0 );
        if (usePlt)
        {
          tu.getcurPLTIdx( ComponentID( compID ) ).fill( 0 );
        }
      }
    }
    tu.depth = trDepth;
    DTRACE(g_trace_ctx, D_SYNTAX, "transform_unit() pos=(%d,%d) size=%dx%d depth=%d trDepth=%d\n",
           tu.block(tu.chType).x, tu.block(tu.chType).y, tu.block(tu.chType).width, tu.block(tu.chType).height,
           cu.depth, partitioner.currTrDepth);

    transform_unit(tu, cuCtx, partitioner, subTuCounter);
  }
}

bool CABACReader::cbf_comp(const CompArea &area, unsigned depth, const bool prevCbf, const BdpcmMode bdpcmMode)
{
  unsigned  ctxId = DeriveCtx::CtxQtCbf(area.compID, prevCbf);
  const CtxSet&   ctxSet  = Ctx::QtCbf[ area.compID ];

  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET_SIZE2(STATS__CABAC_BITS__QT_CBF, area.size(), area.compID);

  if (bdpcmMode != BdpcmMode::NONE)
  {
    ctxId = area.compID == COMPONENT_Cr ? 2 : 1;
  }

  const bool cbf = m_binDecoder.decodeBin(ctxSet(ctxId)) != 0;

  DTRACE(g_trace_ctx, D_SYNTAX, "cbf_comp() etype=%d pos=(%d,%d) ctx=%d cbf=%d\n", area.compID, area.x, area.y, ctxId,
         cbf ? 1 : 0);

  return cbf;
}

//================================================================================
//  clause 7.3.8.9
//--------------------------------------------------------------------------------
//    void  mvd_coding( pu, refList )
//================================================================================

void CABACReader::mvd_coding( Mv &rMvd 
#if JVET_AA0070_RRIBC
                            , const int rribc_flip_type
#endif
)
{
#if RExt__DECODER_DEBUG_BIT_STATISTICS
  CodingStatisticsClassType ctype_mvd    ( STATS__CABAC_BITS__MVD );
  CodingStatisticsClassType ctype_mvd_ep ( STATS__CABAC_BITS__MVD_EP );
#endif

  RExt__DECODER_DEBUG_BIT_STATISTICS_SET( ctype_mvd );

  // abs_mvd_greater0_flag[ 0 | 1 ]
#if JVET_AA0070_RRIBC
  int horAbs = 0, verAbs = 0;
  if (rribc_flip_type != 2)
  {
    horAbs = (int) m_binDecoder.decodeBin(Ctx::Mvd());
  }
  if (rribc_flip_type != 1)
  {
    verAbs = (int) m_binDecoder.decodeBin(Ctx::Mvd());
  }
#else
  int horAbs = (int) m_binDecoder.decodeBin(Ctx::Mvd());
  int verAbs = (int) m_binDecoder.decodeBin(Ctx::Mvd());
#endif

  // abs_mvd_greater1_flag[ 0 | 1 ]
  if (horAbs)
  {
    horAbs += (int) m_binDecoder.decodeBin(Ctx::Mvd(1));
  }
  if (verAbs)
  {
    verAbs += (int) m_binDecoder.decodeBin(Ctx::Mvd(1));
  }

  RExt__DECODER_DEBUG_BIT_STATISTICS_SET( ctype_mvd_ep );

  // abs_mvd_minus2[ 0 | 1 ] and mvd_sign_flag[ 0 | 1 ]
  if (horAbs)
  {
    if (horAbs > 1)
    {
      horAbs += m_binDecoder.decodeRemAbsEP(1, 0, MV_BITS - 1);
    }
    if (m_binDecoder.decodeBinEP())
    {
      horAbs = -horAbs;
    }
  }
  if (verAbs)
  {
    if (verAbs > 1)
    {
      verAbs += m_binDecoder.decodeRemAbsEP(1, 0, MV_BITS - 1);
    }
    if (m_binDecoder.decodeBinEP())
    {
      verAbs = -verAbs;
    }
  }
  rMvd = Mv(horAbs, verAbs);
  CHECK(!((horAbs >= MVD_MIN) && (horAbs <= MVD_MAX)) || !((verAbs >= MVD_MIN) && (verAbs <= MVD_MAX)), "Illegal MVD value");
}


#if JVET_Z0131_IBC_BVD_BINARIZATION
// bvd coding
void CABACReader::bvdCoding(Mv &rMvd
#if JVET_AC0104_IBC_BVD_PREDICTION
                          , MvdSuffixInfo &si, const bool useBvdPred
#endif
#if JVET_AA0070_RRIBC
                          , const int rribcFlipType
#endif
)
{
  int horAbs = 0, verAbs = 0;

#if JVET_AA0070_RRIBC
  if (rribcFlipType != 2)
  {
    horAbs = (int) m_binDecoder.decodeBin(Ctx::Bvd(HOR_BVD_CTX_OFFSET));
  }
  if (rribcFlipType != 1)
  {
    verAbs = (int) m_binDecoder.decodeBin(Ctx::Bvd(VER_BVD_CTX_OFFSET));
  }
#else
  horAbs = (int)m_binDecoder.decodeBin(Ctx::Bvd(HOR_BVD_CTX_OFFSET));
  verAbs = (int)m_binDecoder.decodeBin(Ctx::Bvd(VER_BVD_CTX_OFFSET));
#endif

#if JVET_AC0104_IBC_BVD_PREDICTION
  if (useBvdPred)
  {
    int horParam = (0 != horAbs) ?
      xReadBvdContextPrefix(NUM_HOR_BVD_CTX, HOR_BVD_CTX_OFFSET, BVD_CODING_GOLOMB_ORDER) : -1;
    int verParam = (0 != verAbs) ?
      xReadBvdContextPrefix(NUM_VER_BVD_CTX, VER_BVD_CTX_OFFSET, BVD_CODING_GOLOMB_ORDER) : -1;
    si.horPrefix = horParam;
    si.verPrefix = verParam;
  }
  else
  {
#endif
  if (horAbs)
  {
    horAbs += xReadBvdContext(NUM_HOR_BVD_CTX, HOR_BVD_CTX_OFFSET, BVD_CODING_GOLOMB_ORDER);
    if (m_binDecoder.decodeBinEP())
    {
      horAbs = -horAbs;
    }
  }
  if (verAbs)
  {
    verAbs += xReadBvdContext(NUM_VER_BVD_CTX, VER_BVD_CTX_OFFSET, BVD_CODING_GOLOMB_ORDER);
    if (m_binDecoder.decodeBinEP())
    {
      verAbs = -verAbs;
    }
  }
#if JVET_AC0104_IBC_BVD_PREDICTION
  }
#endif
  rMvd = Mv(horAbs, verAbs);

  CHECK(!((horAbs >= MVD_MIN) && (horAbs <= MVD_MAX)) || !((verAbs >= MVD_MIN) && (verAbs <= MVD_MAX)), "Illegal BVD value");

}

unsigned CABACReader::xReadBvdContext(unsigned ctxT, int offset, int param)
{
  unsigned symbol = 0;
  unsigned bit    = 1;
  unsigned uiIdx = 0;
  while( bit )
  {
    if (uiIdx >= ctxT)
    {
      bit = m_binDecoder.decodeBinEP();
    }
    else
    {
      bit = m_binDecoder.decodeBin(Ctx::Bvd( offset + uiIdx + 1));
    }
    uiIdx++;
    symbol += bit << param++;
  }
  if( --param )
  {
    bit = m_binDecoder.decodeBinsEP(param);
    symbol += bit;
  }
  return symbol;
}
#endif

#if JVET_AC0104_IBC_BVD_PREDICTION
unsigned CABACReader::xReadBvdContextPrefix( unsigned ctxT, int offset, int param )
{
  unsigned bit    = 1;
  unsigned uiIdx = 0;

  while (bit)
  {
    if (uiIdx >= ctxT)
    {
      bit = m_binDecoder.decodeBinEP();
    }
    else
    {
      bit = m_binDecoder.decodeBin(Ctx::Bvd( offset + uiIdx + 1));
    }

    uiIdx++;
  }

  --uiIdx;

  return uiIdx;
}

unsigned CABACReader::xReadBvdContextSuffix( int symbol, int param )
{
  unsigned bit = 0;
  ++param;
  CHECK(param < 0,"param < 0");
  if (0!=param)
  {
    CHECK(param == 0, "param == 0");

    bit = m_binDecoder.decodeBinsEP(param);    

    symbol += bit;
  }
  return symbol;
}

void CABACReader::bvdCodingRemainder( Mv& rMvd, MvdSuffixInfo& si, const int imv )
{
  int horAbs = rMvd.getAbsHor();
  int verAbs = rMvd.getAbsVer();

  const int horParam = si.horPrefix;
  const int verParam = si.verPrefix;

  unsigned int& horOffsetPrediction = si.horOffsetPrediction;
  unsigned int& verOffsetPrediction = si.verOffsetPrediction;
  horOffsetPrediction = 0;
  verOffsetPrediction = 0;

  const int numMSBhor = si.horOffsetPredictionNumBins;
  const int numMSBver = si.verOffsetPredictionNumBins;

  unsigned horSuffix = 0;
  unsigned verSuffix = 0;

  if (horParam >= 0 || verParam >= 0) 
  {    

    if (horParam >= 0)
    {
      for (int i = numMSBhor - 1; i >= 0; --i)
      {
        const int prev2Bin = (i + 1 > numMSBhor  - 1) ? -1 : 
                             (i + 1 == numMSBhor - 1) ? si.horSignHypMatch : 
                                     /*otherwise*/      (horOffsetPrediction>>1) & 1;
        const int prevBin  = (i == numMSBhor - 1) ? si.horSignHypMatch : (horOffsetPrediction & 1);
        const int imvShift = Mv::getImvPrecShift(imv
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                                               , si.isFracBvEnabled
#endif
        );
        const int iCtxIdx = DeriveCtx::CtxSmBvdBin(prev2Bin, prevBin, true, i + imvShift);

        horOffsetPrediction <<= 1;

        int bin = (int)m_binDecoder.decodeBin(Ctx::MvsdIdxBVDMSB(iCtxIdx));

        bin = (0 == bin) ? 1 : 0;
        horOffsetPrediction |= bin;
      }

      CHECK(horParam < 0, "horParam < 0");
      CHECK(horParam + 1 < numMSBhor, "horParam + 1 < numMSBhor");

      horSuffix = xReadBvdContextSuffix(si.horPrefixGroupStartValue, horParam - numMSBhor );
      horAbs = horSuffix + 1;
    }
    if (verParam >= 0)
    {
      for (int i = numMSBver - 1; i >= 0; --i)
      {
        const int prev2Bin = (i + 1 > numMSBver  - 1) ? -1 : 
                             (i + 1 == numMSBver - 1) ? si.verSignHypMatch : 
                                     /*otherwise*/      (verOffsetPrediction>>1) & 1;
        const int prevBin = (i == numMSBver - 1) ? si.verSignHypMatch : (verOffsetPrediction & 1);
        const int imvShift = Mv::getImvPrecShift(imv
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                                               , si.isFracBvEnabled
#endif
        );
        const int iCtxIdx = DeriveCtx::CtxSmBvdBin(prev2Bin, prevBin, false, i + imvShift);

        verOffsetPrediction <<= 1;

        int bin = (int)m_binDecoder.decodeBin(Ctx::MvsdIdxBVDMSB(iCtxIdx));

        bin = (0 == bin) ? 1 : 0;

        verOffsetPrediction |= bin;
      }


      int verPrefix = si.verPrefixGroupStartValue;


      verSuffix = xReadBvdContextSuffix(verPrefix, verParam - numMSBver );
      verAbs = verSuffix + 1;
    }

    rMvd = Mv(horAbs, verAbs);

    CHECK(!((horAbs >= MVD_MIN) && (horAbs <= MVD_MAX)) || !((verAbs >= MVD_MIN) && (verAbs <= MVD_MAX)), "Illegal BVD value");
  }
  else
  {
    unsigned horSuffix = 0;
    unsigned verSuffix = 0;
    if (horAbs != 0)
    {
      int horGolombMin = si.horPrefixGroupStartValue;

      horSuffix = xReadBvdContextSuffix(horGolombMin, horParam );
      horAbs = horSuffix + 1;
    }

    if (verAbs != 0)
    {
      int verGolombMin = si.verPrefixGroupStartValue;

      verSuffix = xReadBvdContextSuffix(verGolombMin, verParam );
      verAbs = verSuffix + 1;
    }

    rMvd = Mv(horAbs, verAbs);
  }
}
#endif

#if JVET_AC0104_IBC_BVD_PREDICTION
void CABACReader::mvsdIdxFunc( PredictionUnit &pu, RefPicList eRefList )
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
  
  Mv trMv = pu.mvd[eRefList].getAbsMv();
  trMv.changeTransPrecAmvr2Internal(pu.cu->imv);
  int Thres = THRES_TRANS;
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET_SIZE(STATS__CABAC_BITS__MVS, pu.lumaSize());
  
  int mvsdIdx = 0;
  int shift = 0;
#if JVET_AC0104_IBC_BVD_PREDICTION
  if (CU::isIBC(*pu.cu))
  {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    pu.bvdSuffixInfo.isFracBvEnabled = pu.cs->sps->getIBCFracFlag();
#endif
    pu.bvdSuffixInfo.initSuffixesAndSigns(pu.mvd[REF_PIC_LIST_0], pu.cu->imv);

    const int horPrefix = pu.bvdSuffixInfo.horPrefix;
    const int verPrefix = pu.bvdSuffixInfo.verPrefix;

    trMv = pu.mvd[eRefList].getAbsMv();
    trMv.changeTransPrecAmvr2Internal(pu.cu->imv);

    pu.bvdSuffixInfo.horSignHypMatch = -1;
    pu.bvdSuffixInfo.verSignHypMatch = -1;

    if (horPrefix < 0 && verPrefix < 0)
    {
      return;
    }

    bool setHorSignToNegative = false;
    bool setVerSignToNegative = false;
    Mv trMv = Mv(horPrefix < 0 ? 0 : MvdSuffixInfo::xGetGolombGroupMinValue(horPrefix),
                 verPrefix < 0 ? 0 : MvdSuffixInfo::xGetGolombGroupMinValue(verPrefix));
    trMv.changeTransPrecAmvr2Internal(pu.cu->imv);

    if (pu.mvd[eRefList].getHor())
    {
      if (pu.bvdSuffixInfo.horEncodeSignInEP)
      {
        setHorSignToNegative = m_binDecoder.decodeBinEP();
      }
      else
      {
        uint8_t ctxId = (trMv.getHor() <= Thres) ? 0 : 1;
        uint8_t bin   = m_binDecoder.decodeBin(Ctx::MvsdIdx(ctxId));

        pu.bvdSuffixInfo.horSignHypMatch = 0==bin;

        mvsdIdx += (bin << shift);
        shift++;
      }
    } // if (pu.mvd[eRefList].getHor())
    if (pu.mvd[eRefList].getVer())
    {
      if (pu.bvdSuffixInfo.verEncodeSignInEP)
      {
        setVerSignToNegative = m_binDecoder.decodeBinEP();
      }
      else
      {
        uint8_t ctxId = (trMv.getVer() <= Thres) ? 0 : 1;
        uint8_t bin = m_binDecoder.decodeBin(Ctx::MvsdIdx(ctxId));
        pu.bvdSuffixInfo.verSignHypMatch = 0 == bin;

        mvsdIdx += (bin << shift);
        shift++;
      }
    } // if (pu.mvd[eRefList].getVer())

    pu.mvsdIdx[eRefList] = mvsdIdx;
    bvdCodingRemainder(pu.mvd[REF_PIC_LIST_0], pu.bvdSuffixInfo, pu.cu->imv);

    if (setHorSignToNegative)
    {
      pu.mvd[REF_PIC_LIST_0].setHor(-pu.mvd[REF_PIC_LIST_0].getHor());
    }
    if (setVerSignToNegative)
    {
      pu.mvd[REF_PIC_LIST_0].setVer(-pu.mvd[REF_PIC_LIST_0].getVer());
    }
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
void CABACReader::transform_unit( TransformUnit& tu, CUCtx& cuCtx, Partitioner& partitioner, const int subTuCounter
#if JVET_AE0102_LFNST_CTX  
  , const bool codeTuCoeff
#endif  
)
{
  const UnitArea&         area = partitioner.currArea();
  const unsigned          trDepth = partitioner.currTrDepth;

  CodingUnit&       cu = *tu.cu;
  ChromaCbfs        chromaCbfs;
  chromaCbfs.Cb = chromaCbfs.Cr = false;
#if JVET_AE0102_LFNST_CTX
  if (codeTuCoeff == false)
  {
#endif
  // cbf_cb & cbf_cr
  if (isChromaEnabled(area.chromaFormat) && area.blocks[COMPONENT_Cb].valid()
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      && (!CS::isDualITree(*tu.cs) || partitioner.chType == ChannelType::CHROMA)
#else
      && (!cu.isSepTree() || partitioner.chType == ChannelType::CHROMA)
#endif
    )
  {
    const int cbfDepth = 
      trDepth;
    if (!(cu.sbtInfo && tu.noResidual))
    {
      chromaCbfs.Cb = cbf_comp(area.blocks[COMPONENT_Cb], cbfDepth, false, cu.bdpcmModeChroma);
    }

    if (!(cu.sbtInfo && tu.noResidual))
    {
      chromaCbfs.Cr = cbf_comp(area.blocks[COMPONENT_Cr], cbfDepth, chromaCbfs.Cb, cu.bdpcmModeChroma);
    }
  }
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  else if (!CS::isDualITree(*tu.cs))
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
      TU::setCbfAtDepth(tu, COMPONENT_Y, trDepth, 1);
    }
    else if (cu.sbtInfo && tu.noResidual)
    {
      TU::setCbfAtDepth(tu, COMPONENT_Y, trDepth, 0);
    }
    else if (cu.sbtInfo && !chromaCbfs.sigChroma(area.chromaFormat))
    {
      assert(!tu.noResidual);
      TU::setCbfAtDepth(tu, COMPONENT_Y, trDepth, 1);
    }
    else
    {
      bool lumaCbfIsInferredACT =
        (cu.colorTransform && CU::isIntra(cu) && trDepth == 0 && !chromaCbfs.sigChroma(area.chromaFormat));
      bool lastCbfIsInferred    = lumaCbfIsInferredACT; // ISP and ACT are mutually exclusive
      bool previousCbf          = false;
      bool cbfY = lastCbfIsInferred ? true : cbf_comp(tu.Y(), trDepth, previousCbf, cu.bdpcmMode);
      TU::setCbfAtDepth(tu, COMPONENT_Y, trDepth, (cbfY ? 1 : 0));
    }
  }
  if (isChromaEnabled(area.chromaFormat)
    )
  {
    TU::setCbfAtDepth(tu, COMPONENT_Cb, trDepth, (chromaCbfs.Cb ? 1 : 0));
    TU::setCbfAtDepth(tu, COMPONENT_Cr, trDepth, (chromaCbfs.Cr ? 1 : 0));
  }
  bool        lumaOnly   = !isChromaEnabled(cu.chromaFormat) || !tu.blocks[COMPONENT_Cb].valid();
  bool        cbfLuma    = ( tu.cbf[ COMPONENT_Y ] != 0 );
  bool        cbfChroma  = ( lumaOnly ? false : ( chromaCbfs.Cb || chromaCbfs.Cr ) );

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
    joint_cb_cr( tu, ( tu.cbf[COMPONENT_Cb] ? 2 : 0 ) + ( tu.cbf[COMPONENT_Cr] ? 1 : 0 ) );
  }
#if JVET_AE0102_LFNST_CTX
  }
#endif
#if JVET_AE0102_LFNST_CTX
  if (tu.cbf[COMPONENT_Y] != 0)
#else
  if (cbfLuma)
#endif
  {
    residual_coding(tu, COMPONENT_Y, cuCtx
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
      if (tu.cbf[compID])
      {
        residual_coding(tu, compID, cuCtx
#if JVET_AE0102_LFNST_CTX
          , codeTuCoeff
#endif        
        );
      }
    }
  }
}

void CABACReader::cu_qp_delta( CodingUnit& cu, int predQP, int8_t& qp )
{
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__DELTA_QP_EP );

  CHECK( predQP == std::numeric_limits<int>::max(), "Invalid predicted QP" );
  int qpY = predQP;
  int DQp = unary_max_symbol( Ctx::DeltaQP(), Ctx::DeltaQP(1), CU_DQP_TU_CMAX );
  if( DQp >= CU_DQP_TU_CMAX )
  {
    DQp += exp_golomb_eqprob( CU_DQP_EG_k  );
  }
  if( DQp > 0 )
  {
    if (m_binDecoder.decodeBinEP())
    {
      DQp = -DQp;
    }
    int qpBdOffsetY = cu.cs->sps->getQpBDOffset(ChannelType::LUMA);
    qpY = ( (predQP + DQp + (MAX_QP + 1) + 2 * qpBdOffsetY) % ((MAX_QP + 1) + qpBdOffsetY)) - qpBdOffsetY;
  }
  qp = (int8_t)qpY;

  DTRACE(g_trace_ctx, D_DQP, "x=%d, y=%d, d=%d, pred_qp=%d, DQp=%d, qp=%d\n", cu.block(cu.chType).lumaPos().x,
         cu.block(cu.chType).lumaPos().y, cu.qtDepth, predQP, DQp, qp);
}


void CABACReader::cu_chroma_qp_offset( CodingUnit& cu )
{
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET_SIZE2(STATS__CABAC_BITS__CHROMA_QP_ADJUSTMENT,
                                                      cu.block(cu.chType).lumaSize(), ChannelType::CHROMA);

  // cu_chroma_qp_offset_flag
  int       length  = cu.cs->pps->getChromaQpOffsetListLen();
  unsigned  qpAdj   = m_binDecoder.decodeBin(Ctx::ChromaQpAdjFlag());
  if( qpAdj && length > 1 )
  {
    // cu_chroma_qp_offset_idx
    qpAdj += unary_max_symbol( Ctx::ChromaQpAdjIdc(), Ctx::ChromaQpAdjIdc(), length-1 );
  }
  /* NB, symbol = 0 if outer flag is not set,
   *              1 if outer flag is set and there is no inner flag
   *              1+ otherwise */
  cu.chromaQpAdj = cu.cs->chromaQpAdj = qpAdj;
}

//================================================================================
//  clause 7.3.8.11
//--------------------------------------------------------------------------------
//    void        residual_coding         ( tu, compID )
//    bool        transform_skip_flag     ( tu, compID )
//    int         last_sig_coeff          ( coeffCtx )
//    void        residual_coding_subblock( coeffCtx )
//================================================================================

void CABACReader::joint_cb_cr( TransformUnit& tu, const int cbfMask )
{
  if ( !tu.cu->slice->getSPS()->getJointCbCrEnabledFlag() )
  {
    return;
  }

  if ((CU::isIntra(*tu.cu) && cbfMask != 0) || cbfMask == CBF_MASK_CBCR)
  {
    RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET_SIZE2(STATS__CABAC_BITS__JOINT_CB_CR,
                                                        tu.blocks[COMPONENT_Cr].lumaSize(), ChannelType::CHROMA);
    tu.jointCbCr = (m_binDecoder.decodeBin(Ctx::JointCbCrFlag(cbfMask - 1)) ? cbfMask : 0);
  }
}

void CABACReader::residual_coding( TransformUnit& tu, ComponentID compID, CUCtx& cuCtx 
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
    if (codeTuCoeff)
    {
#endif
    residual_codingTS( tu, compID );
#if JVET_AE0102_LFNST_CTX
    }
#endif
    return;
  }

  // determine sign hiding
  bool signHiding = cu.cs->slice->getSignDataHidingEnabledFlag();

  // init coeff coding context
  CoeffCodingContext  cctx(tu, compID, signHiding, cu.getBdpcmMode(compID));
  TCoeff*             coeff   = tu.getCoeffs( compID ).buf;
#if JVET_AE0102_LFNST_CTX
  if (codeTuCoeff == false)
  {
#endif
  // parse last coeff position
  cctx.setScanPosLast( last_sig_coeff( cctx, tu, compID ) );
#if JVET_AE0102_LFNST_CTX
  tu.lastPosition[compID] = cctx.scanPosLast();
#endif
  if (tu.mtsIdx[compID] != MtsType::SKIP && tu.blocks[compID].height >= 4 && tu.blocks[compID].width >= 4)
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
    cuCtx.violatesLfnstConstrained[toChannelType(compID)] |= cctx.scanPosLast() > maxLfnstPos;
#if JVET_AG0061_INTER_LFNST_NSPT
    const int lfnstLastScanPosTh = isLuma(compID) ? (CU::isIntra(cu) ? LFNST_LAST_SIG_LUMA : LFNST_LAST_SIG_LUMA_INTER) : LFNST_LAST_SIG_CHROMA;
    cuCtx.lfnstLastScanPos |= (CU::isIntra(cu) || isLuma(compID)) ? (cctx.scanPosLast() >= lfnstLastScanPosTh) : false;
#else
    const int lfnstLastScanPosTh = isLuma(compID) ? LFNST_LAST_SIG_LUMA : LFNST_LAST_SIG_CHROMA;
    cuCtx.lfnstLastScanPos |= cctx.scanPosLast() >= lfnstLastScanPosTh;
#endif
  }

  if (isLuma(compID) && tu.mtsIdx[compID] != MtsType::SKIP)
  {
    cuCtx.mtsLastScanPos |= cctx.scanPosLast() >= 1;
  }
#if JVET_AE0102_LFNST_CTX
  return;
  }
  else
  {
    cctx.setScanPosLast(tu.lastPosition[compID]);
}
#endif
#if SIGN_PREDICTION
  SignBuf signBuff = tu.getCoeffSigns(compID);
  tu.initSignBuffers(compID);
#endif

  // parse subblocks
#if TCQ_8STATES
  const uint64_t stateTransTab = g_stateTransTab[tu.cs->slice->getDepQuantEnabledIdc()];
#else
  const int stateTransTab = (tu.cs->slice->getDepQuantEnabledFlag() ? 32040 : 0);
#endif
  int       state         = 0;

  int ctxBinSampleRatio = (compID == COMPONENT_Y) ? MAX_TU_LEVEL_CTX_CODED_BIN_CONSTRAINT_LUMA : MAX_TU_LEVEL_CTX_CODED_BIN_CONSTRAINT_CHROMA;
  cctx.regBinLimit = (tu.getTbAreaAfterCoefZeroOut(compID) * ctxBinSampleRatio) >> 4;

  int baseLevel = m_binDecoder.getCtx().getBaseLevel();
  cctx.setBaseLevel(baseLevel);
  if (tu.cs->slice->getSPS()->getSpsRangeExtension().getPersistentRiceAdaptationEnabledFlag())
  {
    cctx.setUpdateHist(1);
    unsigned riceStats    = m_binDecoder.getCtx().getGRAdaptStats((unsigned) compID);
    TCoeff historyValue = (TCoeff)1 << riceStats;
    cctx.setHistValue(historyValue);
  }
  for (int subSetId = (cctx.scanPosLast() >> cctx.log2CGSize()); subSetId >= 0; subSetId--)
  {
    cctx.initSubblock(subSetId);

#if !TU_256
    if (tu.cs->sps->getMtsEnabled() && cu.sbtInfo != 0 && tu.blocks[compID].height <= 32
        && tu.blocks[compID].width <= 32 && compID == COMPONENT_Y)
    {
      if ((tu.blocks[compID].height == 32 && cctx.cgPosY() >= (16 >> cctx.log2CGHeight()))
          || (tu.blocks[compID].width == 32 && cctx.cgPosX() >= (16 >> cctx.log2CGWidth())))
      {
        continue;
      }
    }
#endif
    residual_coding_subblock(cctx, coeff
#if SIGN_PREDICTION
                             , signBuff.buf
#endif
                             , stateTransTab, state
#if JVET_AE0102_LFNST_CTX
                             , cu.lfnstIdx
#endif
    );

#if !TU_256
    if (isLuma(compID) && cctx.isSigGroup() && (cctx.cgPosY() > 3 || cctx.cgPosX() > 3))
    {
      cuCtx.violatesMtsCoeffConstraint = true;
    }
#endif
#if JVET_Y0142_ADAPT_INTRA_MTS
    if (isLuma(compID) && tu.mtsIdx[compID] != MtsType::SKIP)
    {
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
      cuCtx.mtsCoeffAbsSum = (int64_t)coeffAbsSum;
    }
#endif
  }
}

void CABACReader::ts_flag( TransformUnit& tu, ComponentID compID )
{
  int tsFlag = tu.cu->getBdpcmMode(compID) != BdpcmMode::NONE || tu.mtsIdx[compID] == MtsType::SKIP ? 1 : 0;
  int ctxIdx = isLuma(compID) ? 0 : 1;

  if( TU::isTSAllowed ( tu, compID ) )
  {
    RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET_SIZE2( STATS__CABAC_BITS__MTS_FLAGS, tu.blocks[compID], compID );
    tsFlag = m_binDecoder.decodeBin(Ctx::TransformSkipFlag(ctxIdx)) != 0;
  }

  tu.mtsIdx[compID] = tsFlag ? MtsType::SKIP : MtsType::DCT2_DCT2;

  DTRACE(g_trace_ctx, D_SYNTAX, "ts_flag() etype=%d pos=(%d,%d) mtsIdx=%d\n", COMPONENT_Y, tu.blocks[compID].x, tu.blocks[compID].y, (int) tsFlag);
}

void CABACReader::mts_idx( CodingUnit& cu, CUCtx& cuCtx )
{
  TransformUnit &tu = *cu.firstTU;
  MtsType        mtsIdx = tu.mtsIdx[COMPONENT_Y];   // Transform skip flag has already been decoded

  if (CU::isMtsAllowed(cu, COMPONENT_Y) && !cuCtx.violatesMtsCoeffConstraint && cuCtx.mtsLastScanPos && cu.lfnstIdx == 0
      && mtsIdx != MtsType::SKIP)
  {
    RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET_SIZE2( STATS__CABAC_BITS__MTS_FLAGS, tu.blocks[COMPONENT_Y], COMPONENT_Y );
#if JVET_W0103_INTRA_MTS
#if JVET_Y0142_ADAPT_INTRA_MTS
    int ctxIdx = 0;
    if (CU::isIntra(cu))
    {
      ctxIdx = (cuCtx.mtsCoeffAbsSum > MTS_TH_COEFF[1]) ? 2 : (cuCtx.mtsCoeffAbsSum > MTS_TH_COEFF[0]) ? 1 : 0;
    }
#else
    int ctxIdx = (cu.mipFlag) ? 3 : 0;
#endif
#else
    int ctxIdx = 0;
#endif
    int symbol = m_binDecoder.decodeBin(Ctx::MtsIdx(ctxIdx));

    if( symbol )
    {
#if JVET_W0103_INTRA_MTS
#if JVET_Y0142_ADAPT_INTRA_MTS
      int nCands = CU::isIntra(cu) ? MTS_NCANDS[ctxIdx] : 4;
#if JVET_Y0142_ADAPT_INTRA_MTS_SPS
      if (cu.cs->sps->getIntraMtsOneCand() && CU::isIntra(cu))
      {
        nCands = 1;
      }
#endif
      uint32_t val;
      if (nCands > 1)
      {
        xReadTruncBinCode(val, nCands);
      }
      else
      {
        val = 0;
      }
      mtsIdx = MtsType::DST7_DST7 + val;
#else
      int bins[2];
      bins[0] = m_binDecoder.decodeBin(Ctx::MtsIdx(1));
      bins[1] = m_binDecoder.decodeBin(Ctx::MtsIdx(2));
      mtsIdx = MtsType::DST7_DST7 + (bins[0] << 1) + bins[1];
#endif
#else
      ctxIdx = 1;
      mtsIdx = MtsType::DST7_DST7;   // mtsIdx = 2 -- 4
      for( int i = 0; i < 3; i++, ctxIdx++ )
      {
        symbol = m_binDecoder.decodeBin(Ctx::MtsIdx(ctxIdx));

        if( !symbol )
        {
          break;
        }

        mtsIdx++;
      }
#endif
    }
  }

#if TU_256
  for( auto &tmpTu : CU::traverseTUs( cu ) )
  {
    tmpTu.mtsIdx[COMPONENT_Y] = mtsIdx;
  }
#else
  tu.mtsIdx[COMPONENT_Y] = mtsIdx;
#endif

  DTRACE(g_trace_ctx, D_SYNTAX, "mts_idx() etype=%d pos=(%d,%d) mtsIdx=%d\n", COMPONENT_Y, tu.cu->lx(), tu.cu->ly(), mtsIdx);
}

void CABACReader::residual_lfnst_mode( CodingUnit& cu,  CUCtx& cuCtx  )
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
      || (CS::isDualITree(*cu.cs) && isChroma(cu.chType) && std::min(cu.chromaSize().width, cu.chromaSize().height) < 4)
#else
      || (cu.isSepTree() && isChroma(cu.chType) && std::min(cu.chromaSize().width, cu.chromaSize().height) < 4)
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

  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__LFNST );

  if( lfnstEnabled )
  {
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    const bool lumaFlag              = CS::isDualITree(*cu.cs) ? (  isLuma(cu.chType) ? true : false) : true;
    const bool chromaFlag            = CS::isDualITree(*cu.cs) ? (isChroma(cu.chType) ? true : false) : true;
#else
    const bool lumaFlag              = cu.isSepTree() ? (   isLuma( cu.chType ) ? true : false ) : true;
    const bool chromaFlag            = cu.isSepTree() ? ( isChroma( cu.chType ) ? true : false ) : true;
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
      cu.lfnstIdx = 0;
      return;
    }
  }
  else
  {
    cu.lfnstIdx = 0;
    return;
  }
#if JVET_AG0061_INTER_LFNST_NSPT
  if (CU::isInter(cu))
  {
    uint32_t idxLfnst = m_binDecoder.decodeBin(Ctx::InterLfnstIdx(0));
    if (idxLfnst)
    {
      idxLfnst += m_binDecoder.decodeBin(Ctx::InterLfnstIdx(1));
      if( CU::getUseLfnstExtSignaling(cu, chIdx) )
      {
        if (idxLfnst == 2)
        {
          idxLfnst += m_binDecoder.decodeBin(Ctx::InterLfnstIdx(2));
        }
      }
    }
    cu.lfnstIdx = idxLfnst;
#if JVET_AI0050_INTER_MTSS
    if (cu.cs->sps->getUseInterMtss() && cu.lfnstIdx > 0 && cu.geoFlag)
    {
      cu.lfnstIntra = m_binDecoder.decodeBin(Ctx::InterLfnstIntraIdx());
    }
#endif
  }
  else
  {
#endif
    unsigned cctx = 0;
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if (CS::isDualITree(*cu.cs)) cctx++;
#else
    if ( cu.isSepTree() ) cctx++;
#endif

    uint32_t idxLfnst = 0;
#if JVET_W0119_LFNST_EXTENSION
    if (CU::getUseLfnstExtSignaling(cu, chIdx))
    {
      uint32_t firstBit  = m_binDecoder.decodeBin(Ctx::ExtLfnstIdx(cctx));
      cctx               = 2 + firstBit;
      uint32_t secondBit = m_binDecoder.decodeBin(Ctx::ExtLfnstIdx(cctx));
      idxLfnst = firstBit + ( secondBit << 1 );
    }
    else // vvc lfnst
#endif
    {
      idxLfnst = m_binDecoder.decodeBin(Ctx::VvcLfnstIdx(cctx));
      if( idxLfnst )
      {
        idxLfnst += m_binDecoder.decodeBin(Ctx::VvcLfnstIdx(2));
      }
    }
    cu.lfnstIdx = idxLfnst;
#if JVET_AJ0249_NEURAL_NETWORK_BASED
    if (isLuma(cu.chType) && cu.lfnstIdx && isAllowedMultiple(cu.lwidth(), cu.lheight()))
    {
      const uint32_t intraMode = PU::getFinalIntraMode(*cu.firstPU, cu.chType);
      if (intraMode == PNN_IDX)
      {
#if JVET_W0119_LFNST_EXTENSION
        if (CU::getUseLfnstExtSignaling(cu, chIdx))
        {
          cu.lfnstSecFlag = m_binDecoder.decodeBin(Ctx::ExtLfnstIdx(4));
        }
        else
#endif
        {
          cu.lfnstSecFlag = m_binDecoder.decodeBin(Ctx::VvcLfnstIdx(3));
        }
      }
    }
#endif
#if JVET_AK0217_INTRA_MTSS
    if (CU::isMdirAllowed(cu) && idxLfnst <= (cu.lwidth() * cu.lheight() < 256 ? MTSS_CAND_NUM[0] : MTSS_CAND_NUM[1]))
    {
      int mdirIdx;
#if JVET_W0119_LFNST_EXTENSION
      if (CU::getUseLfnstExtSignaling(cu, chIdx))
      {
        mdirIdx = m_binDecoder.decodeBin(Ctx::ExtLfnstIdx(4));
      }
      else
#endif
      {
        mdirIdx = m_binDecoder.decodeBin(Ctx::VvcLfnstIdx(3));
      }
      for (auto& tmpTu: CU::traverseTUs(cu))
      {
        tmpTu.mdirIdx[COMPONENT_Y] = mdirIdx;
      }
    }
#endif
#if JVET_AG0061_INTER_LFNST_NSPT
  }
#endif
  DTRACE( g_trace_ctx, D_SYNTAX, "residual_lfnst_mode() etype=%d pos=(%d,%d) mode=%d\n", COMPONENT_Y, cu.lx(), cu.ly(), ( int ) cu.lfnstIdx );
}

int CABACReader::last_sig_coeff( CoeffCodingContext& cctx, TransformUnit& tu, ComponentID compID )
{
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET_SIZE2( STATS__CABAC_BITS__LAST_SIG_X_Y, Size( cctx.width(), cctx.height() ), cctx.compID() );

  unsigned PosLastX = 0, PosLastY = 0;
  unsigned maxLastPosX = cctx.maxLastPosX();
  unsigned maxLastPosY = cctx.maxLastPosY();
  unsigned zoTbWdith   = getNonzeroTuSize(cctx.width());
  unsigned zoTbHeight  = getNonzeroTuSize(cctx.height());

#if !TU_256
  if (tu.cs->sps->getMtsEnabled() && tu.cu->sbtInfo != 0 && tu.blocks[compID].width <= 32
      && tu.blocks[compID].height <= 32 && compID == COMPONENT_Y)
  {
    maxLastPosX = (tu.blocks[compID].width == 32) ? g_groupIdx[15] : maxLastPosX;
    maxLastPosY = (tu.blocks[compID].height == 32) ? g_groupIdx[15] : maxLastPosY;
    zoTbWdith  = (tu.blocks[compID].width == 32) ? 16 : zoTbWdith;
    zoTbHeight = (tu.blocks[compID].height == 32) ? 16 : zoTbHeight;
  }
#endif

  for( ; PosLastX < maxLastPosX; PosLastX++ )
  {
    if (!m_binDecoder.decodeBin(cctx.lastXCtxId(PosLastX)))
    {
      break;
    }
  }
  for( ; PosLastY < maxLastPosY; PosLastY++ )
  {
    if (!m_binDecoder.decodeBin(cctx.lastYCtxId(PosLastY)))
    {
      break;
    }
  }
  if( PosLastX > 3 )
  {
#if JVET_AK0097_LAST_POS_SIGNALING
    bool isMaxX = false;
    bool isMaxXisSignaled = false;

    if ((cctx.width() >= SECONDARY_PREFIX_START_SIZE) && PosLastX == maxLastPosX)
    {
      int ctxId = compID == 0 ? g_aucLog2[cctx.width() / SECONDARY_PREFIX_START_SIZE] : (5 + compID - 1);
      isMaxX = (m_binDecoder.decodeBin(Ctx::lastXSecondaryPrefix(ctxId)) == 1 ? true : false);
      isMaxXisSignaled = true;
      DTRACE(g_trace_ctx, D_SYNTAX, "last_sig_coeff() isMaxX=%d\n", isMaxX ? 1 : 0);
    }

    if (isMaxX)
    {
      CHECKD(PosLastX >= (LAST_SIGNIFICANT_GROUPS - 1), "Abnormal situation");
      PosLastX = g_minInGroup[PosLastX + 1] - 1;
    }
    else
    {
#endif
    uint32_t temp    = 0;
    uint32_t uiCount = ( PosLastX - 2 ) >> 1;
#if JVET_AK0097_LAST_POS_SIGNALING
    bool allTo1 = true;
    for (int i = uiCount - 1; i >= 1; i--)
#else
    for ( int i = uiCount - 1; i >= 0; i-- )
#endif
    {
#if JVET_AK0097_LAST_POS_SIGNALING
      if (i == (uiCount - 1))
      {
        int ctxOf = g_aucLog2[(cctx.width() / ID_SUFFIX_CTX_START_SIZE)];
        CHECKD(ctxOf<0 || ctxOf>g_aucLog2[128 / ID_SUFFIX_CTX_START_SIZE], "Abnormal value of ctxOf");
        temp += m_binDecoder.decodeBin(Ctx::lastXSuffix[compID](ctxOf)) << i;
      }
      else
      {
        temp += m_binDecoder.decodeBinEP() << i;
      }
      DTRACE(g_trace_ctx, D_SYNTAX, "last_sig_coeff() lastXSuffixBin(%d)=%d\n", i, (temp >> i) & 1);
      allTo1 &= (((temp >> i) & 1) == 1);
#else
      temp += m_binDecoder.decodeBinEP() << i;
#endif
    }
#if JVET_AK0097_LAST_POS_SIGNALING
    if (!isMaxXisSignaled || !allTo1)
    {
      temp += m_binDecoder.decodeBinEP() << 0;
    }
    DTRACE(g_trace_ctx, D_SYNTAX, "last_sig_coeff() uiTempX=%d\n", temp);
#endif
    PosLastX = g_minInGroup[PosLastX] + temp;
#if JVET_AK0097_LAST_POS_SIGNALING
    }
#endif
  }
  if( PosLastY > 3 )
  {
#if JVET_AK0097_LAST_POS_SIGNALING
    bool isMaxY = false;
    bool isMaxYisSignaled = false;

    if (cctx.height() >= SECONDARY_PREFIX_START_SIZE && PosLastY == maxLastPosY)
    {
      int ctxId = compID == 0 ? g_aucLog2[cctx.height() / SECONDARY_PREFIX_START_SIZE] : (5 + compID - 1);
      isMaxY = (m_binDecoder.decodeBin(Ctx::lastYSecondaryPrefix(ctxId)) == 1 ? true : false);
      DTRACE(g_trace_ctx, D_SYNTAX, "last_sig_coeff() isMaxY=%d\n", isMaxY ? 1 : 0);
      isMaxYisSignaled = true;
    }

    if (isMaxY)
    {
      CHECK(PosLastY >= (LAST_SIGNIFICANT_GROUPS - 1), "Abnormal situation");
      CHECKD(PosLastY >= (LAST_SIGNIFICANT_GROUPS - 1), "Abnormal situation");
      PosLastY = g_minInGroup[PosLastY + 1] - 1;
    }
    else
    {
#endif
    uint32_t temp    = 0;
    uint32_t uiCount = ( PosLastY - 2 ) >> 1;
#if JVET_AK0097_LAST_POS_SIGNALING
    bool allTo1 = true;
    for (int i = uiCount - 1; i >= 1; i--)
#else
    for ( int i = uiCount - 1; i >= 0; i-- )
#endif
    {
#if JVET_AK0097_LAST_POS_SIGNALING
      if (i == (uiCount - 1))
      {
        int ctxOf = g_aucLog2[(cctx.height() / ID_SUFFIX_CTX_START_SIZE)];
        CHECK(ctxOf<0 || ctxOf>g_aucLog2[128 / ID_SUFFIX_CTX_START_SIZE], "Abnormal value of ctxOf");
        temp += m_binDecoder.decodeBin(Ctx::lastYSuffix[compID](ctxOf)) << i;
      }
      else
      {
        temp += m_binDecoder.decodeBinEP() << i;
      }
      DTRACE(g_trace_ctx, D_SYNTAX, "last_sig_coeff() lastYSuffixBin(%d)=%d\n", i, (temp >> i) & 1);
      allTo1 &= (((temp >> i) & 1) == 1);
#else
      temp += m_binDecoder.decodeBinEP() << i;
#endif
    }
#if JVET_AK0097_LAST_POS_SIGNALING
    if (!isMaxYisSignaled || !allTo1)
    {
      temp += m_binDecoder.decodeBinEP() << 0;
    }
    DTRACE(g_trace_ctx, D_SYNTAX, "last_sig_coeff() uiTempY=%d\n", temp);
#endif
    PosLastY = g_minInGroup[PosLastY] + temp;
#if JVET_AK0097_LAST_POS_SIGNALING
    }
#endif
  }

  if (tu.cu->slice->getReverseLastSigCoeffFlag())
  {
    PosLastX = zoTbWdith - 1 - PosLastX;
    PosLastY = zoTbHeight - 1 - PosLastY;
  }
  int blkPos;
  blkPos = PosLastX + (PosLastY * cctx.width());

  int scanPos = 0;
  for( ; scanPos < cctx.maxNumCoeff() - 1; scanPos++ )
  {
    if( blkPos == cctx.blockPos( scanPos ) )
    {
      break;
    }
  }
  return scanPos;
}

static void checkCoeffInRange(const CoeffCodingContext &cctx, const TCoeff coeff)
{
  CHECK( coeff < cctx.minCoeff() || coeff > cctx.maxCoeff(),
         "TransCoeffLevel outside allowable range" );
}

void CABACReader::residual_coding_subblock( CoeffCodingContext& cctx, TCoeff* coeff
#if SIGN_PREDICTION
                                           , SignType* sign
#endif
#if TCQ_8STATES
                                           , const uint64_t stateTransTable
#else
                                           , const int stateTransTable
#endif
                                           , int& state
#if JVET_AE0102_LFNST_CTX
                                           , int lfnstIdx
#endif
)
{
  // NOTE: All coefficients of the subblock must be set to zero before calling this function
#if RExt__DECODER_DEBUG_BIT_STATISTICS
  CodingStatisticsClassType ctype_group ( STATS__CABAC_BITS__SIG_COEFF_GROUP_FLAG,  cctx.width(), cctx.height(), cctx.compID() );
  CodingStatisticsClassType ctype_map   ( STATS__CABAC_BITS__SIG_COEFF_MAP_FLAG,    cctx.width(), cctx.height(), cctx.compID() );
  CodingStatisticsClassType ctype_par   ( STATS__CABAC_BITS__PAR_FLAG,              cctx.width(), cctx.height(), cctx.compID() );
  CodingStatisticsClassType ctype_gt1   ( STATS__CABAC_BITS__GT1_FLAG,              cctx.width(), cctx.height(), cctx.compID() );
  CodingStatisticsClassType ctype_gt2   ( STATS__CABAC_BITS__GT2_FLAG,              cctx.width(), cctx.height(), cctx.compID() );
  CodingStatisticsClassType ctype_escs  ( STATS__CABAC_BITS__ESCAPE_BITS,           cctx.width(), cctx.height(), cctx.compID() );
#endif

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
  const bool signPredQualified = cctx.getPredSignsQualified() && isFirst && cctx.width() >= 4 && cctx.height() >= 4;
#endif
#endif
  int         firstSigPos = ( isLast ? cctx.scanPosLast() : cctx.maxSubPos() );
  int         nextSigPos  = firstSigPos;
  int baseLevel = cctx.getBaseLevel();
  bool updateHistory = cctx.getUpdateHist();

  //===== decode significant_coeffgroup_flag =====
  RExt__DECODER_DEBUG_BIT_STATISTICS_SET( ctype_group );
  bool sigGroup = ( isLast || !minSubPos );
  if( !sigGroup )
  {
    sigGroup = m_binDecoder.decodeBin(cctx.sigGroupCtxId());
  }
  if( sigGroup )
  {
    cctx.setSigGroup();
  }
  else
  {
    return;
  }

  uint8_t   ctxOffset[16];

  //===== decode absolute values =====
  const int inferSigPos   = nextSigPos != cctx.scanPosLast() ? ( cctx.isNotFirst() ? minSubPos : -1 ) : nextSigPos;
  int       firstNZPos    = nextSigPos;
  int       lastNZPos     = -1;
  int       numNonZero    =  0;
  int       remRegBins    = cctx.regBinLimit;
  int       firstPosMode2 = minSubPos - 1;
  int       sigBlkPos[ 1 << MLS_CG_SIZE ];

  for( ; nextSigPos >= minSubPos && remRegBins >= 4; nextSigPos-- )
  {
    int      blkPos     = cctx.blockPos( nextSigPos );
    unsigned sigFlag    = ( !numNonZero && nextSigPos == inferSigPos );
    if( !sigFlag )
    {
      RExt__DECODER_DEBUG_BIT_STATISTICS_SET( ctype_map );
#if JVET_AE0102_LFNST_CTX 
      const unsigned sigCtxId = cctx.sigCtxIdAbs(nextSigPos, coeff, state, lfnstIdx);
#else
      const unsigned sigCtxId = cctx.sigCtxIdAbs(nextSigPos, coeff, state);
#endif
      sigFlag                 = m_binDecoder.decodeBin(sigCtxId);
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
      uint8_t&  ctxOff = ctxOffset[ nextSigPos - minSubPos ];
      ctxOff           = cctx.ctxOffsetAbs();
      sigBlkPos[ numNonZero++ ] = blkPos;
      firstNZPos = nextSigPos;
      lastNZPos  = std::max<int>( lastNZPos, nextSigPos );

      RExt__DECODER_DEBUG_BIT_STATISTICS_SET( ctype_gt1 );
      unsigned gt1Flag = m_binDecoder.decodeBin(cctx.greater1CtxIdAbs(ctxOff));
      DTRACE( g_trace_ctx, D_SYNTAX_RESI, "gt1_flag() bin=%d ctx=%d\n", gt1Flag, cctx.greater1CtxIdAbs(ctxOff) );
      remRegBins--;

      unsigned parFlag = 0;
      unsigned gt2Flag = 0;
#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
      unsigned gtX = 0;
      unsigned gtN = 0;
#endif
      if( gt1Flag )
      {
#if !JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
        RExt__DECODER_DEBUG_BIT_STATISTICS_SET( ctype_par );
        parFlag = m_binDecoder.decodeBin(cctx.parityCtxIdAbs(ctxOff));
        DTRACE( g_trace_ctx, D_SYNTAX_RESI, "par_flag() bin=%d ctx=%d\n", parFlag, cctx.parityCtxIdAbs( ctxOff ) );

        remRegBins--;
#endif
        RExt__DECODER_DEBUG_BIT_STATISTICS_SET(ctype_gt2);
        gt2Flag = m_binDecoder.decodeBin(cctx.greater2CtxIdAbs(ctxOff));
        DTRACE( g_trace_ctx, D_SYNTAX_RESI, "gt2_flag() bin=%d ctx=%d\n", gt2Flag, cctx.greater2CtxIdAbs( ctxOff ) );
        remRegBins--;
#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
        if (gt2Flag)
        {
          gtX = 1;
          for (int i = 1; i < GTN - 1; i++)
          {
            if (gtX)
            {
              unsigned int ctxId = (i == 1) ? cctx.greater3CtxIdAbs(ctxOff) : cctx.greater4CtxIdAbs(ctxOff);
              gtX = m_binDecoder.decodeBin(ctxId);
              DTRACE(g_trace_ctx, D_SYNTAX_RESI, "gt%d_flag() bin=%d ctx=%d\n", i + 2, gtX, ctxId);
              gtN += gtX;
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
            parFlag = m_binDecoder.decodeBinEP();
            DTRACE(g_trace_ctx, D_SYNTAX_RESI, "par_flag() bin=%d \n", parFlag);
          }
      }
#endif
      }
#if !JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
      coeff[blkPos] += 1 + parFlag + gt1Flag + (gt2Flag << 1);
#else
      coeff[blkPos] += 1 + parFlag + gt1Flag + gt2Flag + gtN;
#endif
    }

#if TCQ_8STATES
    state = int((stateTransTable >> ((state << 3) + ((coeff[blkPos] & 1) << 2))) & 15);
#else
    state = (stateTransTable >> ((state << 2) + ((coeff[blkPos] & 1) << 1))) & 3;
#endif
  }
  firstPosMode2 = nextSigPos;
  cctx.regBinLimit = remRegBins;

  //===== 2nd PASS: Go-rice codes =====
  for( int scanPos = firstSigPos; scanPos > firstPosMode2; scanPos-- )
  {
    TCoeff& tcoeff = coeff[ cctx.blockPos( scanPos ) ];
#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
    if (tcoeff >= GTN_LEVEL)
#else
    if (tcoeff >= 4)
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

      RExt__DECODER_DEBUG_BIT_STATISTICS_SET( ctype_escs );
      int rem = m_binDecoder.decodeRemAbsEP(ricePar, COEF_REMAIN_BIN_REDUCTION, cctx.maxLog2TrDRange());
      DTRACE( g_trace_ctx, D_SYNTAX_RESI, "rem_val() bin=%d ctx=%d\n", rem, ricePar );
      tcoeff += (rem<<1);
      if ((updateHistory) && (rem > 0))
      {
        unsigned &riceStats = m_binDecoder.getCtx().getGRAdaptStats((unsigned) (cctx.compID()));
        cctx.updateRiceStat(riceStats, rem, 1);
        cctx.setUpdateHist(0);
        updateHistory = 0;
      }
    }
  }

  //===== coeff bypass ====
  for( int scanPos = firstPosMode2; scanPos >= minSubPos; scanPos-- )
  {
    int rice = (cctx.*(cctx.deriveRiceRRC))(scanPos, coeff, 0
#if JVET_AE0102_LFNST_CTX
      , lfnstIdx
#endif
#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
      , false
#endif
      );
    int       pos0   = g_goRicePosCoeff0(state, rice);
    RExt__DECODER_DEBUG_BIT_STATISTICS_SET(ctype_escs);
    int rem = m_binDecoder.decodeRemAbsEP(rice, COEF_REMAIN_BIN_REDUCTION, cctx.maxLog2TrDRange());
    DTRACE( g_trace_ctx, D_SYNTAX_RESI, "rem_val() bin=%d ctx=%d\n", rem, rice );
    TCoeff    tcoeff  = ( rem == pos0 ? 0 : rem < pos0 ? rem+1 : rem );
#if TCQ_8STATES
    state = int((stateTransTable >> ((state << 3) + ((tcoeff & 1) << 2))) & 15);
#else
    state = (stateTransTable >> ((state << 2) + ((tcoeff & 1) << 1))) & 3;
#endif
    if ((updateHistory) && (rem > 0))
    {
      unsigned &riceStats = m_binDecoder.getCtx().getGRAdaptStats((unsigned) (cctx.compID()));
      cctx.updateRiceStat(riceStats, rem, 0);
      cctx.setUpdateHist(0);
      updateHistory = 0;
    }
    if( tcoeff )
    {
      int        blkPos         = cctx.blockPos( scanPos );
      sigBlkPos[ numNonZero++ ] = blkPos;
      firstNZPos = scanPos;
      lastNZPos  = std::max<int>( lastNZPos, scanPos );
      coeff[blkPos] = tcoeff;
    }
  }

  //===== decode sign's =====
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET_SIZE2( STATS__CABAC_BITS__SIGN_BIT, Size( cctx.width(), cctx.height() ), cctx.compID() );
  const unsigned  numSigns    = ( cctx.hideSign( firstNZPos, lastNZPos ) ? numNonZero - 1 : numNonZero );
#if SIGN_PREDICTION
  unsigned        signPattern = (!signPredQualified && numSigns > 0) ? m_binDecoder.decodeBinsEP(numSigns) << (32 - numSigns) : 0;
#else
  unsigned        signPattern = numSigns > 0 ? m_binDecoder.decodeBinsEP(numSigns) << (32 - numSigns) : 0;
#endif

  //===== set final coefficents =====
  TCoeff sumAbs = 0;
#if SIGN_PREDICTION
  if( !signPredQualified)
  {
#endif
  for( unsigned k = 0; k < numSigns; k++ )
  {
    TCoeff AbsCoeff       = coeff[ sigBlkPos[ k ] ];
    sumAbs               += AbsCoeff;
    coeff[ sigBlkPos[k] ] = ( signPattern & ( 1u << 31 ) ? -AbsCoeff : AbsCoeff );
    signPattern         <<= 1;

    checkCoeffInRange(cctx, coeff[sigBlkPos[k]]);
    // NOTE: when Slice::getDepQuantEnabledFlag() is true, additional checks are required to determine
    // whether coeff is in valid range (see DQIntern::Quantizer::dequantBlock)
  }
#if SIGN_PREDICTION
  }
#endif
  if( numNonZero > numSigns )
  {
    int k                 = numSigns;
    TCoeff AbsCoeff       = coeff[ sigBlkPos[ k ] ];
    sumAbs               += AbsCoeff;
    coeff[ sigBlkPos[k] ] = ( sumAbs & 1 ? -AbsCoeff : AbsCoeff );
    checkCoeffInRange(cctx, coeff[sigBlkPos[k]]);
#if SIGN_PREDICTION
    sign [ sigBlkPos[k] ] = SignType::HIDDEN;
#endif
  }
}

void CABACReader::residual_codingTS( TransformUnit& tu, ComponentID compID )
{
  DTRACE( g_trace_ctx, D_SYNTAX, "residual_codingTS() etype=%d pos=(%d,%d) size=%dx%d\n", tu.blocks[compID].compID, tu.blocks[compID].x, tu.blocks[compID].y, tu.blocks[compID].width, tu.blocks[compID].height );

  // init coeff coding context
  CoeffCodingContext  cctx(tu, compID, false, tu.cu->getBdpcmMode(compID));
  TCoeff*             coeff   = tu.getCoeffs( compID ).buf;
  int maxCtxBins = (cctx.maxNumCoeff() * 7) >> 2;
  cctx.setNumCtxBins(maxCtxBins);

  for( int subSetId = 0; subSetId <= ( cctx.maxNumCoeff() - 1 ) >> cctx.log2CGSize(); subSetId++ )
  {
    cctx.initSubblock         ( subSetId );
    int goRiceParam = 1;
    if (tu.cu->slice->getSPS()->getSpsRangeExtension().getTSRCRicePresentFlag() && tu.mtsIdx[compID] == MtsType::SKIP)
    {
      goRiceParam = goRiceParam + tu.cu->slice->getTsrcIndex();
    }
    residual_coding_subblockTS( cctx, coeff, goRiceParam);
  }
}

void CABACReader::residual_coding_subblockTS(CoeffCodingContext &cctx, TCoeff *coeff, const int riceParam)
{
  // NOTE: All coefficients of the subblock must be set to zero before calling this function
#if RExt__DECODER_DEBUG_BIT_STATISTICS
  CodingStatisticsClassType ctype_group ( STATS__CABAC_BITS__SIG_COEFF_GROUP_FLAG,  cctx.width(), cctx.height(), cctx.compID() );
#if TR_ONLY_COEFF_STATS
  CodingStatisticsClassType ctype_map   ( STATS__CABAC_BITS__SIG_COEFF_MAP_FLAG_TS, cctx.width(), cctx.height(), cctx.compID() );
  CodingStatisticsClassType ctype_par   ( STATS__CABAC_BITS__PAR_FLAG_TS,           cctx.width(), cctx.height(), cctx.compID() );
  CodingStatisticsClassType ctype_gt1   ( STATS__CABAC_BITS__GT1_FLAG_TS,           cctx.width(), cctx.height(), cctx.compID() );
  CodingStatisticsClassType ctype_gt2   ( STATS__CABAC_BITS__GT2_FLAG_TS,           cctx.width(), cctx.height(), cctx.compID() );
  CodingStatisticsClassType ctype_escs  ( STATS__CABAC_BITS__ESCAPE_BITS_TS,        cctx.width(), cctx.height(), cctx.compID() );
#else
  CodingStatisticsClassType ctype_map   ( STATS__CABAC_BITS__SIG_COEFF_MAP_FLAG,    cctx.width(), cctx.height(), cctx.compID() );
  CodingStatisticsClassType ctype_par   ( STATS__CABAC_BITS__PAR_FLAG,              cctx.width(), cctx.height(), cctx.compID() );
  CodingStatisticsClassType ctype_gt1   ( STATS__CABAC_BITS__GT1_FLAG,              cctx.width(), cctx.height(), cctx.compID() );
  CodingStatisticsClassType ctype_gt2   ( STATS__CABAC_BITS__GT2_FLAG,              cctx.width(), cctx.height(), cctx.compID() );
  CodingStatisticsClassType ctype_escs  ( STATS__CABAC_BITS__ESCAPE_BITS,           cctx.width(), cctx.height(), cctx.compID() );
#endif

#endif

  //===== init =====
  const int   minSubPos   = cctx.maxSubPos();
  int         firstSigPos = cctx.minSubPos();
  int         nextSigPos  = firstSigPos;
  unsigned    signPattern = 0;

  //===== decode significant_coeffgroup_flag =====
  RExt__DECODER_DEBUG_BIT_STATISTICS_SET( ctype_group );
  bool sigGroup = cctx.isLastSubSet() && cctx.noneSigGroup();
  if( !sigGroup )
  {
    sigGroup = m_binDecoder.decodeBin(cctx.sigGroupCtxId(true));
    DTRACE(g_trace_ctx, D_SYNTAX_RESI, "ts_sigGroup() bin=%d ctx=%d\n", sigGroup, cctx.sigGroupCtxId());
  }
  if( sigGroup )
  {
    cctx.setSigGroup();
  }
  else
  {
    return;
  }

  //===== decode absolute values =====
  const int inferSigPos   = minSubPos;
  int       numNonZero    =  0;
  int       sigBlkPos[ 1 << MLS_CG_SIZE ];

  int lastScanPosPass1 = -1;
  int lastScanPosPass2 = -1;
  for (; nextSigPos <= minSubPos && cctx.numCtxBins() >= 4; nextSigPos++)
  {
    int      blkPos     = cctx.blockPos( nextSigPos );
    unsigned sigFlag    = ( !numNonZero && nextSigPos == inferSigPos );
    if( !sigFlag )
    {
      RExt__DECODER_DEBUG_BIT_STATISTICS_SET( ctype_map );
      const unsigned sigCtxId = cctx.sigCtxIdAbsTS(nextSigPos, coeff);
      sigFlag                 = m_binDecoder.decodeBin(sigCtxId);
      DTRACE(g_trace_ctx, D_SYNTAX_RESI, "ts_sig_bin() bin=%d ctx=%d\n", sigFlag, sigCtxId);
      cctx.decimateNumCtxBins(1);
    }

    if( sigFlag )
    {
      //===== decode sign's =====
#if TR_ONLY_COEFF_STATS
      RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET_SIZE2(STATS__CABAC_BITS__SIGN_BIT_TS, Size(cctx.width(), cctx.height()), cctx.compID());
#else
      RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET_SIZE2( STATS__CABAC_BITS__SIGN_BIT, Size( cctx.width(), cctx.height() ), cctx.compID() );
#endif
      int sign;
      const unsigned signCtxId = cctx.signCtxIdAbsTS(nextSigPos, coeff, cctx.bdpcm());
      sign                     = m_binDecoder.decodeBin(signCtxId);
      cctx.decimateNumCtxBins(1);

      signPattern += ( sign << numNonZero );

      sigBlkPos[numNonZero++] = blkPos;

      RExt__DECODER_DEBUG_BIT_STATISTICS_SET( ctype_gt1 );
      unsigned gt1Flag;
      const unsigned gt1CtxId = cctx.lrg1CtxIdAbsTS(nextSigPos, coeff, cctx.bdpcm());
      gt1Flag                 = m_binDecoder.decodeBin(gt1CtxId);
      DTRACE(g_trace_ctx, D_SYNTAX_RESI, "ts_gt1_flag() bin=%d ctx=%d\n", gt1Flag, gt1CtxId);
      cctx.decimateNumCtxBins(1);

      unsigned parFlag = 0;
      if( gt1Flag )
      {
        RExt__DECODER_DEBUG_BIT_STATISTICS_SET( ctype_par );
        parFlag = m_binDecoder.decodeBin(cctx.parityCtxIdAbsTS());
        DTRACE(g_trace_ctx, D_SYNTAX_RESI, "ts_par_flag() bin=%d ctx=%d\n", parFlag, cctx.parityCtxIdAbsTS());
        cctx.decimateNumCtxBins(1);
      }
      coeff[ blkPos ] = (sign ? -1 : 1 ) * (TCoeff)(1 + parFlag + gt1Flag);
    }
    lastScanPosPass1 = nextSigPos;
  }

  int cutoffVal = 2;
  const int numGtBins = 4;

  //===== 2nd PASS: gt2 =====
  for (int scanPos = firstSigPos; scanPos <= minSubPos && cctx.numCtxBins() >= 4; scanPos++)
  {
    TCoeff& tcoeff = coeff[cctx.blockPos(scanPos)];
    cutoffVal = 2;
    for (int i = 0; i < numGtBins; i++)
    {
      if( tcoeff < 0)
      {
        tcoeff = -tcoeff;
      }
      if (tcoeff >= cutoffVal)
      {
        RExt__DECODER_DEBUG_BIT_STATISTICS_SET(ctype_gt2);
        unsigned gt2Flag;
        gt2Flag = m_binDecoder.decodeBin(cctx.greaterXCtxIdAbsTS(cutoffVal >> 1));
        tcoeff += (gt2Flag << 1);
        DTRACE(g_trace_ctx, D_SYNTAX_RESI, "ts_gt%d_flag() bin=%d ctx=%d sp=%d coeff=%d\n", i, gt2Flag,
               cctx.greaterXCtxIdAbsTS(cutoffVal >> 1), scanPos, tcoeff);
        cctx.decimateNumCtxBins(1);
      }
      cutoffVal += 2;
    }
    lastScanPosPass2 = scanPos;
  }
  //===== 3rd PASS: Go-rice codes =====
  for( int scanPos = firstSigPos; scanPos <= minSubPos; scanPos++ )
  {
    TCoeff& tcoeff = coeff[ cctx.blockPos( scanPos ) ];
    RExt__DECODER_DEBUG_BIT_STATISTICS_SET( ctype_escs );

    cutoffVal = (scanPos <= lastScanPosPass2 ? 10 : (scanPos <= lastScanPosPass1 ? 2 : 0));
    if (tcoeff < 0)
    {
      tcoeff = -tcoeff;
    }
    if( tcoeff >= cutoffVal )
    {
      int       rice = riceParam;
      int       rem  = m_binDecoder.decodeRemAbsEP(rice, COEF_REMAIN_BIN_REDUCTION, cctx.maxLog2TrDRange());
      DTRACE( g_trace_ctx, D_SYNTAX_RESI, "ts_rem_val() bin=%d ctx=%d sp=%d\n", rem, rice, scanPos );
      tcoeff += (scanPos <= lastScanPosPass1) ? (rem << 1) : rem;
      if (tcoeff && scanPos > lastScanPosPass1)
      {
        int      blkPos = cctx.blockPos(scanPos);
        int      sign   = m_binDecoder.decodeBinEP();
        signPattern += (sign << numNonZero);
        sigBlkPos[numNonZero++] = blkPos;
      }
    }
    if (cctx.bdpcm() == BdpcmMode::NONE && cutoffVal)
    {
      if (tcoeff > 0)
      {
        int rightPixel, belowPixel;
        cctx.neighTS(rightPixel, belowPixel, scanPos, coeff);
        tcoeff = cctx.decDeriveModCoeff(rightPixel, belowPixel, tcoeff);
      }
    }
  }

  //===== set final coefficents =====
  for( unsigned k = 0; k < numNonZero; k++ )
  {
    TCoeff AbsCoeff       = coeff[ sigBlkPos[ k ] ];
    coeff[ sigBlkPos[k] ] = ( signPattern & 1 ? -AbsCoeff : AbsCoeff );
    signPattern         >>= 1;
    checkCoeffInRange(cctx, coeff[sigBlkPos[k]]);
  }
}

//================================================================================
//  helper functions
//--------------------------------------------------------------------------------
//    unsigned  unary_max_symbol ( ctxId0, ctxId1, maxSymbol )
//    unsigned  unary_max_eqprob (                 maxSymbol )
//    unsigned  exp_golomb_eqprob( count )
//================================================================================

unsigned CABACReader::unary_max_symbol( unsigned ctxId0, unsigned ctxIdN, unsigned maxSymbol  )
{
  unsigned onesRead = 0;
  while (onesRead < maxSymbol && m_binDecoder.decodeBin(onesRead == 0 ? ctxId0 : ctxIdN) == 1)
  {
    ++onesRead;
  }
  return onesRead;
}

unsigned CABACReader::unary_max_eqprob( unsigned maxSymbol )
{
  for( unsigned k = 0; k < maxSymbol; k++ )
  {
    if (!m_binDecoder.decodeBinEP())
    {
      return k;
    }
  }
  return maxSymbol;
}

unsigned CABACReader::exp_golomb_eqprob( unsigned count )
{
  unsigned symbol = 0;
  unsigned bit    = 1;
  while( bit )
  {
    bit = m_binDecoder.decodeBinEP();
    symbol += bit << count++;
  }
  if( --count )
  {
    symbol += m_binDecoder.decodeBinsEP(count);
  }
  return symbol;
}
#if INTRA_TMP
void CABACReader::tmp_flag(CodingUnit& cu)
{
  if (!cu.Y().valid())
  {
    return;
  }

#if DIMD
  if (cu.dimdFlag)
  {
    cu.tmpFlag = false;
    return;
  }
#endif

  if (!cu.cs->sps->getUseIntraTMP())
  {
    cu.tmpFlag = false;
    return;
  }

  unsigned ctxId = DeriveCtx::CtxTmpFlag(cu);
  cu.tmpFlag     = m_binDecoder.decodeBin(Ctx::TmpFlag(ctxId));
  DTRACE(g_trace_ctx, D_SYNTAX, "tmp_flag() pos=(%d,%d) mode=%d\n", cu.lumaPos().x, cu.lumaPos().y, cu.tmpFlag ? 1 : 0);
#if JVET_AD0086_ENHANCED_INTRA_TMP
  if (cu.tmpFlag)
  {
    unsigned ctxId_fusion = DeriveCtx::CtxTmpFusionFlag(cu);
    cu.tmpFusionFlag      = m_binDecoder.decodeBin(Ctx::TmpFusion(ctxId_fusion));
    DTRACE(g_trace_ctx, D_SYNTAX, "tmp_fusion_flag() pos=(%d,%d) mode=%d\n", cu.lumaPos().x, cu.lumaPos().y,
           cu.tmpFusionFlag ? 1 : 0);
    if (cu.tmpFusionFlag)
    {
      cu.tmpIdx = 0;
      int tmpFusionIdx = m_binDecoder.decodeBin(Ctx::TmpFusion(4))? TMP_GROUP_IDX : 0;

      cu.tmpIdx =  m_binDecoder.decodeBin(Ctx::TmpFusion(5));
      if(cu.tmpIdx)
      {
        cu.tmpIdx += m_binDecoder.decodeBinEP();
      }
      cu.tmpIdx += tmpFusionIdx;
#if JVET_AG0136_INTRA_TMP_LIC
      cu.tmpLicFlag = m_binDecoder.decodeBin(Ctx::TmpLic(0));
      cu.ibcLicFlag = cu.tmpLicFlag;
#endif

      DTRACE(g_trace_ctx, D_SYNTAX, "tmp_fusion_idx() pos=(%d,%d) mode=%d\n", cu.lumaPos().x, cu.lumaPos().y, cu.tmpIdx);
    }
    else
    {
      if (m_binDecoder.decodeBin(Ctx::TmpIdx(0)))
      {
        if (m_binDecoder.decodeBin(Ctx::TmpIdx(1)))
        {
          cu.tmpIdx = 0;
        }
        else
        {
          if (m_binDecoder.decodeBin(Ctx::TmpIdx(2)))
          {
            cu.tmpIdx = 1;
          }
          else
          {
            cu.tmpIdx = 2;
          }
        }
      }
      else
      {
        uint32_t tmpIdx = 0;
        xReadTruncBinCode(tmpIdx, MTMP_NUM - 3);
        cu.tmpIdx = tmpIdx + 3;
      }
      DTRACE(g_trace_ctx, D_SYNTAX, "tmp_idx() pos=(%d,%d) mode=%d\n", cu.lumaPos().x, cu.lumaPos().y, cu.tmpIdx);

#if !REMOVE_INTRATMP_FLM
      cu.tmpFlmFlag = m_binDecoder.decodeBin(Ctx::TmpFusion(3));
      DTRACE(g_trace_ctx, D_SYNTAX, "tmp_flm_flag() pos=(%d,%d) mode=%d\n", cu.lumaPos().x, cu.lumaPos().y,
             cu.tmpFlmFlag);
#endif
#if JVET_AG0136_INTRA_TMP_LIC
      if (!cu.tmpFlmFlag)
      {
        cu.tmpLicFlag = m_binDecoder.decodeBin(Ctx::TmpLic(0));
        cu.ibcLicFlag = cu.tmpLicFlag;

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
        if (cu.lwidth() * cu.lheight() > TMP_SKIP_REFINE_THRESHOLD)
        {
          cu.tmpFracIdx = 0;
        }
        else
        {
          cu.tmpFracIdx = m_binDecoder.decodeBin( Ctx::TmpFlag( 7 ) );
        }
        cu.tmpIsSubPel = 0;
        cu.tmpSubPelIdx = -1;

        DTRACE( g_trace_ctx, D_SYNTAX, "tmp_is_subpel() pos=(%d,%d) tmpFracIdx=%d\n", cu.lumaPos().x, cu.lumaPos().y, cu.tmpFracIdx );
#else
        cu.tmpIsSubPel = m_binDecoder.decodeBin(Ctx::TmpFlag(4));
        if (cu.tmpIsSubPel)
        {
          cu.tmpIsSubPel += m_binDecoder.decodeBin(Ctx::TmpFlag(5));
          if (cu.tmpIsSubPel == 2)
          {
            cu.tmpIsSubPel += m_binDecoder.decodeBin(Ctx::TmpFlag(6));
          }
          cu.tmpSubPelIdx = m_binDecoder.decodeBinsEP(3);
        }
        DTRACE(g_trace_ctx, D_SYNTAX, "tmp_is_subpel() pos=(%d,%d) mode=%d\n", cu.lumaPos().x, cu.lumaPos().y, cu.tmpIsSubPel);
#endif
      }
      else
      {
        cu.tmpIsSubPel  = 0;
        cu.tmpSubPelIdx = -1;
      }
    }
  }
#endif
}
#endif
void CABACReader::mip_flag( CodingUnit& cu )
{
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__OTHER );

  if( !cu.Y().valid() )
  {
    return;
  }
  if( !cu.cs->sps->getUseMIP() )
  {
    cu.mipFlag = false;
    return;
  }

  unsigned ctxId = DeriveCtx::CtxMipFlag( cu );
  cu.mipFlag     = m_binDecoder.decodeBin(Ctx::MipFlag(ctxId));
  DTRACE( g_trace_ctx, D_SYNTAX, "mip_flag() pos=(%d,%d) mode=%d\n", cu.lumaPos().x, cu.lumaPos().y, cu.mipFlag ? 1 : 0 );
}

void CABACReader::mip_pred_modes( CodingUnit &cu )
{
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__OTHER );

  if( !cu.Y().valid() )
  {
    return;
  }
  for( auto &pu : CU::traversePUs( cu ) )
  {
    mip_pred_mode( pu );
  }
}

void CABACReader::mip_pred_mode( PredictionUnit &pu )
{
  pu.mipTransposedFlag = bool(m_binDecoder.decodeBinEP());

  uint32_t mipMode;
  const int numModes = MatrixIntraPrediction::getNumModesMip(pu.Y());
  xReadTruncBinCode( mipMode, numModes );
  pu.intraDir[ChannelType::LUMA] = mipMode;
  CHECKD(pu.intraDir[ChannelType::LUMA] < 0 || pu.intraDir[ChannelType::LUMA] >= numModes, "Invalid MIP mode");

  DTRACE(g_trace_ctx, D_SYNTAX, "mip_pred_mode() pos=(%d,%d) mode=%d transposed=%d\n", pu.lumaPos().x, pu.lumaPos().y,
         pu.intraDir[ChannelType::LUMA], pu.mipTransposedFlag ? 1 : 0);
}


#if JVET_AA0070_RRIBC
void CABACReader::rribc_data(CodingUnit &cu)
{
  if (!CU::isIBC(cu) || cu.firstPU->mergeFlag
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    || !cu.cs->sps->getUseRRIbc()
#endif
    )
  {
    return;
  }

  cu.rribcFlipType = 0;

  unsigned ctxId   = DeriveCtx::CtxRribcFlipType(cu);
  cu.rribcFlipType = (m_binDecoder.decodeBin(Ctx::rribcFlipType(ctxId)));
  if (cu.rribcFlipType)
  {
    cu.rribcFlipType += m_binDecoder.decodeBin(Ctx::rribcFlipType(3));
  }
  DTRACE(g_trace_ctx, D_SYNTAX, "rribc_data() rribcFlipType = %d\n", cu.rribcFlipType);
}
#endif

#if SIGN_PREDICTION
void CABACReader::parsePredictedSigns(TransformUnit& tu, ComponentID compID)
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

  uint32_t      bin;
  const CtxSet* ctx             = &Ctx::SignPred[to_underlying(toChannelType(compID))];
  const int     ctxOffset       = CU::isIntra(*tu.cu) ? 0 : 2;
#if JVET_Y0141_SIGN_PRED_IMPROVE
  bool lfnstEnabled = TU::isLfnstAppliedToComponent(tu, compID);
  const int32_t maxNumPredSigns = lfnstEnabled ? std::min(SIGN_PRED_NUM_PRED_SIGN_LFNST, tu.cs->sps->getNumPredSigns())
                                               : tu.cs->sps->getNumPredSigns();
#else
  const int32_t maxNumPredSigns = tu.cs->sps->getNumPredSigns();
#endif
  const bool    useSignPred     = TU::getUseSignPred(tu, compID);
  int           numSignPred     = 0;

  CoeffBuf  buff     = tu.getCoeffs(compID);
  SignBuf   signBuff = tu.getCoeffSigns(compID);
  TCoeff*   coeff    = buff.buf;
  SignType* signs    = signBuff.buf;

#if JVET_Y0141_SIGN_PRED_IMPROVE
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
          bin = m_binDecoder.decodeBinEP();
          if (bin)
          {
            coeff[x] = -coef;
          }
        }
      }
      coeff += buff.stride;
      signs += signBuff.stride;
    }
    return;
  }

#if JVET_Y0141_SIGN_PRED_IMPROVE
  uint32_t extAreaSize  = lfnstEnabled ? SIGN_PRED_FREQ_RANGE_LFNST : tu.cs->sps->getSignPredArea(); // SP size
  uint32_t spAreaWidth  = std::min(tu.blocks[compID].width, extAreaSize); // Area coded using SP if used, otherwise = extArea
  uint32_t spAreaHeight = std::min(tu.blocks[compID].height, extAreaSize);
#else
  constexpr uint32_t spAreaWidth  = SIGN_PRED_FREQ_RANGE;
  constexpr uint32_t spAreaHeight = SIGN_PRED_FREQ_RANGE;
#endif
  for (uint32_t y = 0; y < spAreaHeight; y++)
  {
    for (uint32_t x = 0; x < spAreaWidth; x++)
    {
      TCoeff coef = coeff[x];

      if (coef)
      {
        if (signs[x] != SignType::HIDDEN)
        {
          if (numSignPred >= maxNumPredSigns)
          {
            bin = m_binDecoder.decodeBinEP();
          }
          else
          {
#if JVET_Y0141_SIGN_PRED_IMPROVE
            int ctxId = (coef < 2) ? 0 : 1;
#else
            int ctxId = (x || y) ? 1 : 0;
#endif
            bin = m_binDecoder.decodeBin((*ctx)(ctxId + ctxOffset));
            numSignPred++;
          }

          if (bin)
          {
            coeff[x] = -coef;
          }
        }
      }
    }
    coeff += buff.stride;
    signs += signBuff.stride;
  }
#if JVET_Y0141_SIGN_PRED_IMPROVE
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
          bin = m_binDecoder.decodeBinEP();
          if (bin)
          {
            coeff[x] = -coef;
          }
        }
      }
      coeff += buff.stride;
    }
  }
#endif
}
#endif

#if INTER_LIC
void CABACReader::cu_lic_flag(CodingUnit& cu)
{
  if (CU::isLICFlagPresent(cu))
  {
    RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET_SIZE(STATS__CABAC_BITS__LIC_FLAG, cu.lumaSize());
    cu.licFlag = m_binDecoder.decodeBin(Ctx::LICFlag(0));
    DTRACE(g_trace_ctx, D_SYNTAX, "cu_lic_flag() lic_flag=%d\n", cu.licFlag ? 1 : 0);
  }
}
#endif

#if DIMD
void CABACReader::dimd_flag( CodingUnit& cu )
{
  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET( STATS__CABAC_BITS__OTHER );
  cu.dimdFlag = false;
  if( !cu.Y().valid() || !cu.cs->sps->getUseDimd())
  {
    return;
  }

  unsigned ctxId = DeriveCtx::CtxDimdFlag( cu );
  cu.dimdFlag    = m_binDecoder.decodeBin(Ctx::DimdFlag(ctxId));
  obic_flag(cu);
  DTRACE( g_trace_ctx, D_SYNTAX, "dimd_flag() pos=(%d,%d) mode=%d\n", cu.lumaPos().x, cu.lumaPos().y, cu.dimdFlag ? 1 : 0 );
}

void CABACReader::obic_flag(CodingUnit& cu )
{
  cu.obicFlag = false;
  if (!cu.dimdFlag || !cu.Y().valid() || cu.predMode != MODE_INTRA || !isLuma(cu.chType))
  {
    return;
  }
  if (!CU::isObicAvail(cu))
  {
    return;
  }
  cu.obicFlag = m_binDecoder.decodeBin( Ctx::ObicFlag(0) );
}
#endif

#if EIP
void CABACReader::cu_eip_flag(CodingUnit& cu)
{
  if (cu.timdFlag || cu.dimdFlag || !cu.Y().valid() || !isLuma(cu.chType))
  {
    cu.eipFlag = false;
    return;
  }

  const bool bCanUseEip = getAllowedEip(cu, COMPONENT_Y) || getAllowedEipMerge(cu, COMPONENT_Y);
  if (bCanUseEip)
  {
    cu.eipFlag = m_binDecoder.decodeBin(Ctx::EipFlag(0));
    if (cu.eipFlag)
    {
      if (getAllowedEip(cu, COMPONENT_Y) && getAllowedEipMerge(cu, COMPONENT_Y))
      {
        cu.eipMerge = m_binDecoder.decodeBin(Ctx::EipFlag(1));
      }
      else if (getAllowedEipMerge(cu, COMPONENT_Y))
      {
        cu.eipMerge = true;
      }
      else
      {
        cu.eipMerge = false;
      }
      if(cu.eipMerge)
      {
        cu.firstPU->intraDir[ChannelType::LUMA] = unary_max_eqprob(NUM_EIP_MERGE_SIGNAL - 1);
      }
      else
      {
        unsigned int symbol = 0;
        static_vector<EIPInfo, NUM_DERIVED_EIP> eipInfoList;
        cu.eipMmFlag = m_binDecoder.decodeBin(Ctx::EipFlag(2));
        int eipNum = getAllowedCurEip(cu, COMPONENT_Y, eipInfoList, cu.eipMmFlag);
        if (eipNum > 1)
        {
          xReadTruncBinCode(symbol, eipNum);
        }
        cu.firstPU->intraDir[ChannelType::LUMA] = symbol;
      }
    }
  }
  else
  {
    cu.eipFlag = false;
  }
  DTRACE(g_trace_ctx, D_SYNTAX, "eip_flag() pos=(%d,%d) mode=%d\n", cu.lumaPos().x, cu.lumaPos().y, cu.eipFlag ? 1 : 0);
}
#endif

#if JVET_AK0059_MDIP
void CABACReader::mdip_flag(CodingUnit& cu)
{
  cu.mdipFlag = false;
#if DIMD && !JVET_AJ0249_NEURAL_NETWORK_BASED
  if (cu.dimdFlag)
  {
    cu.mdipFlag = false;
    return;
  }
#endif
  if (!cu.Y().valid() || cu.predMode != MODE_INTRA || !isLuma(cu.chType)
#if TIMD
      || cu.timdFlag
#endif
   )
  {
    cu.mdipFlag = false;
    return;
  }
  if (CU::allowMdip(cu))
  {
    cu.mdipFlag = m_binDecoder.decodeBin(Ctx::MdipFlag());
  }
}
#endif

#if TIMD
void CABACReader::cu_timd_flag( CodingUnit& cu )
{
  cu.timdFlag = false;

  if (!PU::isTimdApplicable(*cu.firstPU))
  {
    return;
  }

  RExt__DECODER_DEBUG_BIT_STATISTICS_CREATE_SET_SIZE2(STATS__CABAC_BITS__INTRA_TIMD, cu.lumaSize(), COMPONENT_Y);
  unsigned ctxId = DeriveCtx::CtxTimdFlag( cu );
  cu.timdFlag = m_binDecoder.decodeBin( Ctx::TimdFlag(ctxId) );
  DTRACE(g_trace_ctx, D_SYNTAX, "cu_timd_flag() ctx=%d pos=(%d,%d) timd=%d\n", ctxId, cu.lumaPos().x, cu.lumaPos().y, cu.timdFlag);

  cu_timd_merge_flag(cu);
}

void CABACReader::cu_timd_merge_flag( CodingUnit& cu)
{
  cu.timdMrg = 0;
  if (!cu.timdFlag)
  {
    return;
  }
  if (!PU::canTimdMerge(*cu.firstPU))
  {
    return;
  }
  int ctxId = cu.lwidth() * cu.lheight() >= 64 ? 0 : 1;
  cu.timdMrg = m_binDecoder.decodeBin( Ctx::TimdMrgFlag(ctxId) ) ? 1 : 0;
}
#endif

#if AMVP_MERGE_MODE
void CABACReader::amvpMerge_mode(PredictionUnit& pu)
{
  if (PU::isBipredRestriction(pu))
  {
    return;
  }
  unsigned useAmMode = 0;

  if (pu.cu->slice->getUseAmvpMergeMode() == true)
  {
    useAmMode = m_binDecoder.decodeBin(Ctx::amFlagState());
  }
  if (useAmMode)
  {
    pu.interDir = 3; // implicit BI prediction
    unsigned mergeDir = 0;
    if (pu.cu->cs->picHeader->getMvdL1ZeroFlag() == false)
    {
      mergeDir = m_binDecoder.decodeBinEP();
    }
    else
    {
      // when L1ZeroFlag is true, only L1 can be mergeDir
      mergeDir = 1;
    }
    pu.mvpIdx[mergeDir] = 2;
    pu.amvpMergeModeFlag[mergeDir] = true;
    pu.amvpMergeModeFlag[1 - mergeDir] = false;
  }
}
#endif

#if SGPM
void CABACReader::sgpm_flag(CodingUnit& cu)
{
  if (!cu.cs->sps->getUseSgpm())
  {
    cu.sgpmFlag = false;
    return;
  }
  if (!(cu.lwidth() >= GEO_MIN_CU_SIZE_EX && cu.lheight() >= GEO_MIN_CU_SIZE_EX && cu.lwidth() <= GEO_MAX_CU_SIZE_EX
    && cu.lheight() <= GEO_MAX_CU_SIZE_EX && cu.lwidth() < 8 * cu.lheight() && cu.lheight() < 8 * cu.lwidth()
    && cu.lwidth() * cu.lheight() >= SGPM_MIN_PIX))
  {
    cu.sgpmFlag = false;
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
    cu.sgpmFlag = false;
    return;
  }
  if (!cu.Y().valid() || cu.predMode != MODE_INTRA || !isLuma(cu.chType))
  {
    cu.sgpmFlag = false;
    return;
  }
  if (!(cu.lx() && cu.ly()))
  {
    cu.sgpmFlag = false;
    return;
  }

  unsigned ctxId = DeriveCtx::CtxSgpmFlag(cu);
  cu.sgpmFlag = m_binDecoder.decodeBin(Ctx::SgpmFlag(ctxId));
  DTRACE(g_trace_ctx, D_SYNTAX, "sgpm_flag() pos=(%d,%d) ctx=%d sgpm_flag=%d\n", cu.lumaPos().x, cu.lumaPos().y, ctxId, cu.sgpmFlag);

  if (cu.sgpmFlag)
  {
    uint32_t sgpmIdx = 0;
    xReadTruncBinCode(sgpmIdx, SGPM_NUM);
    cu.sgpmIdx = sgpmIdx;
    DTRACE(g_trace_ctx, D_SYNTAX, "sgpm_flag() pos=(%d,%d) sgpm_idx=%d\n", cu.lumaPos().x, cu.lumaPos().y, cu.sgpmIdx);
  }
}
#endif

#if TMRL
void CABACReader::cuTmrlFlag(CodingUnit& cu)
{
  int ctxId = 0;
  const auto ctx = Ctx::TmrlDerive(ctxId++);
  cu.tmrlFlag = bool(m_binDecoder.decodeBin(ctx));
  DTRACE(g_trace_ctx, D_SYNTAX,
         "cu_tmrl_flag() ctx=%d pos=(%d,%d) tmrl=%d\n",
         ctx, cu.lumaPos().x, cu.lumaPos().y, cu.tmrlFlag);
  if (cu.tmrlFlag)
  {
    const int maxNumCtxBins = (MRL_LIST_SIZE / MRL_IDX_RICE_CODE_DIVISOR) - 1;
    int mrlIdxPrefix = 0;
    for (int val = 0; val < maxNumCtxBins; val++)
    {
      unsigned int bin = m_binDecoder.decodeBin(Ctx::TmrlDerive(ctxId++));
      mrlIdxPrefix += bin;
      if (!bin)
      {
        break;
      }
    }
    uint32_t mrlSuffixBin0 = 0, mrlSuffixBin1 = 0;
    const auto ctxPrefix = Ctx::TmrlDerive(maxNumCtxBins + 1);
    mrlSuffixBin0 = m_binDecoder.decodeBin(ctxPrefix);
    const auto ctxSuffix = Ctx::TmrlDerive(maxNumCtxBins + 2);
    mrlSuffixBin1 = m_binDecoder.decodeBin(ctxSuffix);
    cu.tmrlListIdx = mrlIdxPrefix * MRL_IDX_RICE_CODE_DIVISOR + (mrlSuffixBin0 + (mrlSuffixBin1 << 1));
    DTRACE(g_trace_ctx, D_SYNTAX,
           "cu_tmrl_idx() ctx=%d,%d pos=(%d,%d) tmrlidx=%d\n",
           ctxPrefix, ctxSuffix, cu.lumaPos().x, cu.lumaPos().y, cu.tmrlListIdx);
  }
  else
  {
    cu.tmrlListIdx = 0;
  }
}
#endif

#if TMRL_CHROMA
void CABACReader::intraChromaTmrl(PredictionUnit& pu)
{
  pu.chromaTmrlIdx = 0;
  const auto ctx = Ctx::ChromaTmrlFlag();
  pu.chromaTmrlFlag = bool(m_binDecoder.decodeBin(ctx));
  if (pu.chromaTmrlFlag)
  {
    pu.chromaTmrlIdx = unary_max_eqprob(CHROMA_TMRL_LIST_SIZE - 1);
  }
  DTRACE(g_trace_ctx, D_SYNTAX,
         "intraChromaTmrl() ctx=%d pos=(%d,%d) chromaTmrlFlag=%d chromaTmrlIdx=%d\n",
         ctx, pu.block(ChannelType::CHROMA).x, pu.block(ChannelType::CHROMA).y, pu.chromaTmrlFlag ? 1 : 0, pu.chromaTmrlIdx);
}
#endif

#if INTER_CCCM
void CABACReader::interCccm(TransformUnit& tu)
{
  if (TU::interCccmAllowed(tu))
  {
    tu.interCccm = m_binDecoder.decodeBin(Ctx::InterCccmFlag(0));
    DTRACE(g_trace_ctx, D_SYNTAX, "inter_cccm() pos=(%d,%d) inter_cccm_flag=%d\n", tu.lumaPos().x, tu.lumaPos().y, tu.interCccm);
  }
}
#endif
#if ADAPT_DMVR
void CABACReader::bm_merge_flag(PredictionUnit& pu)
{
  pu.bmDir = 0;
  pu.bmMergeFlag = false;
  if (!PU::isBMMergeFlagCoded(pu))
  {
    return;
  }

  unsigned ctxId = DeriveCtx::CtxBMMrgFlag(*pu.cu);
  pu.bmMergeFlag = (m_binDecoder.decodeBin(Ctx::BMMergeFlag(ctxId)));
  if (pu.bmMergeFlag)
  {
    pu.bmDir = 1 << m_binDecoder.decodeBin(Ctx::BMMergeFlag(3));
  }
  DTRACE(g_trace_ctx, D_SYNTAX, "bm_merge_flag() bmMergeFlag=%d, bmDir = %d\n", pu.bmMergeFlag ? 1 : 0, pu.bmDir);
}
#endif
