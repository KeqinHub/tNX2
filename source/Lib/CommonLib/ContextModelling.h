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

/** \file     ContextModelling.h
 *  \brief    Classes providing probability descriptions and contexts (header)
 */

#ifndef __CONTEXTMODELLING__
#define __CONTEXTMODELLING__

#include "Rom.h"
#include "CommonDef.h"
#include "Contexts.h"
#include "Slice.h"
#include "Unit.h"
#include "UnitPartitioner.h"
#if JVET_AG0143_INTER_INTRA
#include "CodingStructure.h"
#endif
#include <bitset>


struct CoeffCodingContext
{
public:
#if TU_256
  static const int prefixCtx[MAX_CU_DEPTH+1];
#else
  static const int prefixCtx[8];
#endif

  CoeffCodingContext(const TransformUnit &tu, ComponentID component, bool signHide, const BdpcmMode bdpcm);

public:
  void  initSubblock     ( int SubsetId, bool sigGroupFlag = false );
public:
  void  resetSigGroup   ()                      { m_sigCoeffGroupFlag.reset( m_subSetPos ); }
  void  setSigGroup     ()                      { m_sigCoeffGroupFlag.set( m_subSetPos ); }
  bool  noneSigGroup    ()                      { return m_sigCoeffGroupFlag.none(); }
  int   lastSubSet      ()                      { return ( maxNumCoeff() - 1 ) >> log2CGSize(); }
  bool  isLastSubSet    ()                      { return lastSubSet() == m_subSetId; }
  bool  only1stSigGroup ()                      { return m_sigCoeffGroupFlag.count()-m_sigCoeffGroupFlag[lastSubSet()]==0; }
  void  setScanPosLast  ( int       posLast )   { m_scanPosLast = posLast; }
#if JVET_AE0102_LFNST_CTX
  static inline bool isLfnst(const CodingUnit & cu) {
    return cu.lfnstIdx > 0;
  }
#endif
#if JVET_AG0143_INTER_INTRA
  static inline bool getSwitchCondition(const CodingUnit& cu, ChannelType channelType) {
    bool            condition = cu.predMode == MODE_INTRA && cu.slice->getSliceType() != I_SLICE;
    condition = condition || (cu.predMode == MODE_IBC && isLuma(channelType) && cu.slice->getSliceType() == I_SLICE);
    return condition;
  }
#endif
#if SIGN_PREDICTION
  int getPredSignsQualified() { return m_bSignPredQualified; }
#endif
public:
  ComponentID     compID          ()                        const { return m_compID; }
  int             subSetId        ()                        const { return m_subSetId; }
  int             subSetPos       ()                        const { return m_subSetPos; }
  int             cgPosY          ()                        const { return m_subSetPosY; }
  int             cgPosX          ()                        const { return m_subSetPosX; }
  unsigned        width           ()                        const { return m_width; }
  unsigned        height          ()                        const { return m_height; }
  unsigned        log2CGWidth     ()                        const { return m_log2CGWidth; }
  unsigned        log2CGHeight    ()                        const { return m_log2CGHeight; }
  unsigned        log2CGSize      ()                        const { return m_log2CGSize; }
  bool            extPrec         ()                        const { return m_extendedPrecision; }
  int             maxLog2TrDRange ()                        const { return m_maxLog2TrDynamicRange; }
  unsigned        maxNumCoeff     ()                        const { return m_maxNumCoeff; }
  int             scanPosLast     ()                        const { return m_scanPosLast; }
  int             minSubPos       ()                        const { return m_minSubPos; }
  int             maxSubPos       ()                        const { return m_maxSubPos; }
  bool            isLast          ()                        const { return ( ( m_scanPosLast >> m_log2CGSize ) == m_subSetId ); }
  bool            isNotFirst      ()                        const { return ( m_subSetId != 0 ); }
  bool            isSigGroup(int scanPosCG) const { return m_sigCoeffGroupFlag[m_scanCG[scanPosCG].idx]; }
  bool            isSigGroup      ()                        const { return m_sigCoeffGroupFlag[ m_subSetPos ]; }
  bool            signHiding      ()                        const { return m_signHiding; }
  bool hideSign(int posFirst, int posLast) const { return (m_signHiding && (posLast - posFirst >= SBH_THRESHOLD)); }
  unsigned        blockPos(int scanPos) const { return m_scan[scanPos].idx; }
  unsigned        posX(int scanPos) const { return m_scan[scanPos].x; }
  unsigned        posY(int scanPos) const { return m_scan[scanPos].y; }
  unsigned        maxLastPosX     ()                        const { return m_maxLastPosX; }
  unsigned        maxLastPosY     ()                        const { return m_maxLastPosY; }
  unsigned        lastXCtxId      ( unsigned  posLastX  )   const { return m_CtxSetLastX( m_lastOffsetX + ( posLastX >> m_lastShiftX ) ); }
  unsigned        lastYCtxId      ( unsigned  posLastY  )   const { return m_CtxSetLastY( m_lastOffsetY + ( posLastY >> m_lastShiftY ) ); }
  int             numCtxBins      ()                        const { return   m_remainingContextBins;      }
  void            setNumCtxBins   ( int n )                       {          m_remainingContextBins  = n; }
#if JVET_AG0143_INTER_INTRA
  unsigned sigGroupCtxId(bool ts = false) const
  {
    if (m_switchCondition)
    {
      return ts ?
        m_sigGroupCtxIdTSSwitch
        :
        m_sigGroupCtxIdSwitch;
    }
    else
    {
      return ts ? m_sigGroupCtxIdTS : m_sigGroupCtxId;
    }
  }
#else
  unsigned        sigGroupCtxId(bool ts = false)   const { return ts ? m_sigGroupCtxIdTS : m_sigGroupCtxId; }
#endif
  BdpcmMode       bdpcm() const { return m_bdpcm; }

  void            decimateNumCtxBins(int n) { m_remainingContextBins -= n; }
  void            increaseNumCtxBins(int n) { m_remainingContextBins += n; }

  TCoeff          minCoeff()                                const { return m_minCoeff; }
  TCoeff          maxCoeff()                                const { return m_maxCoeff; }

#if JVET_AE0102_LFNST_CTX 
  unsigned sigCtxIdAbs(int scanPos, const TCoeff* coeff, const int state, int lfnstIdx = -1)
#else
  unsigned sigCtxIdAbs(int scanPos, const TCoeff* coeff, const int state)
#endif
  {
    const uint32_t posY      = m_scan[scanPos].y;
    const uint32_t posX      = m_scan[scanPos].x;
    const TCoeff* pData     = coeff + posX + posY * m_width;
    const int     diag      = posX + posY;
    int           numPos    = 0;
    TCoeff        sumAbs    = 0;
#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
#define UPDATE(x) {TCoeff a=abs(x);sumAbs+=std::min(GTN_LEVEL+(a&1),a);numPos+=int(!!a);}
#else
#define UPDATE(x) {TCoeff a=abs(x);sumAbs+=std::min(4+(a&1),a);numPos+=int(!!a);}
#endif
#if JVET_AE0102_LFNST_CTX
    if (lfnstIdx == 0)
    {
#endif
    if( posX < m_width-1 )
    {
      UPDATE( pData[1] );
      if( posX < m_width-2 )
      {
        UPDATE( pData[2] );
      }
      if( posY < m_height-1 )
      {
        UPDATE( pData[m_width+1] );
      }
    }
    if( posY < m_height-1 )
    {
      UPDATE( pData[m_width] );
      if( posY < m_height-2 )
      {
        UPDATE( pData[m_width<<1] );
      }
    }
#if JVET_AE0102_LFNST_CTX
  }
    else if (lfnstIdx > 0)
    {
    for (int k = 1; k <= std::min(5, scanPosLast() - scanPos); k++)
    {
      UPDATE(coeff[blockPos(scanPos + k)]);
    }
    }
#endif
#undef UPDATE

#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
    int ctxOfs = int(std::min<TCoeff>((sumAbs + 1) >> 1, NSIGCTX - 1)) + (diag < 2 ? NSIGCTX : 0);
#else
    int ctxOfs = int(std::min<TCoeff>((sumAbs+1)>>1, 3)) + ( diag < 2 ? 4 : 0 );
#endif

    if (isLuma(m_chType))
    {
#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
      ctxOfs += diag < 5 ? NSIGCTX : 0;
#else
      ctxOfs += diag < 5 ? 4 : 0;
#endif
    }

    m_tmplCpDiag = diag;
    m_tmplCpSum1 = sumAbs - numPos;
#if TCQ_8STATES
    return m_sigFlagCtxSet[state & 3](ctxOfs);
#else
    return m_sigFlagCtxSet[std::max(0, state - 1)](ctxOfs);
#endif
  }

  uint8_t ctxOffsetAbs()
  {
    int offset = 0;
    if( m_tmplCpDiag != -1 )
    {
#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
      offset = int(std::min<TCoeff>(m_tmplCpSum1, NGTXCTX - 1)) + 1;
      offset += (!m_tmplCpDiag ? (isLuma(m_chType) ? NGTXCTX * 3 : NGTXCTX) : isLuma(m_chType) ? m_tmplCpDiag < 3 ? NGTXCTX * 2 : (m_tmplCpDiag < 10 ? NGTXCTX : 0) : 0);
#else
      offset  = int(std::min<TCoeff>( m_tmplCpSum1, 4 )) + 1;
      offset += (!m_tmplCpDiag ? (isLuma(m_chType) ? 15 : 5)
        : isLuma(m_chType) ? m_tmplCpDiag < 3 ? 10 : (m_tmplCpDiag < 10 ? 5 : 0)
        : 0);
#endif

    }
    return uint8_t(offset);
  }


#if !JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
  unsigned parityCtxIdAbs(uint8_t offset)  const { return m_parFlagCtxSet(offset); }
  unsigned greater1CtxIdAbs(uint8_t offset)  const { return m_gtxFlagCtxSet[1](offset); }
  unsigned greater2CtxIdAbs(uint8_t offset)  const { return m_gtxFlagCtxSet[0](offset); }
#else
  unsigned greater1CtxIdAbs(uint8_t offset)  const { return m_gtxFlagCtxSet[1](offset); }
  unsigned greater2CtxIdAbs(uint8_t offset)  const { return m_gtxFlagCtxSet[2](offset); }
  unsigned greater3CtxIdAbs(uint8_t offset)  const { return m_gtxFlagCtxSet[0](offset); }
  unsigned greater4CtxIdAbs(uint8_t offset)  const { return m_gtxFlagCtxSet[3](offset); }
#endif


#if JVET_AE0102_LFNST_CTX
  void updateCtxSets()
  {
#if JVET_AG0143_INTER_INTRA
    if (m_switchCondition)
    {
      m_sigFlagCtxSet[0] = Ctx::SigFlagCtxSetSwitch[to_underlying(m_chType)];
      m_sigFlagCtxSet[1] = Ctx::SigFlagCtxSetSwitch[to_underlying(m_chType) + 2];
#if TCQ_8STATES
      m_sigFlagCtxSet[2] = Ctx::SigFlagCtxSetSwitch[to_underlying(m_chType)];
      m_sigFlagCtxSet[3] = Ctx::SigFlagCtxSetSwitch[to_underlying(m_chType) + 4];
#else
      m_sigFlagCtxSet[2] = Ctx::SigFlagCtxSetSwitch[to_underlying(m_chType) + 4];
#endif

      m_gtxFlagCtxSet[0] = Ctx::GtxFlagCtxSetSwitch[to_underlying(m_chType)];
      m_gtxFlagCtxSet[1] = Ctx::GtxFlagCtxSetSwitch[to_underlying(m_chType) + 2];
#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
      m_gtxFlagCtxSet[2] = Ctx::GtxFlagCtxSetSwitch[to_underlying(m_chType) + 4];
      m_gtxFlagCtxSet[3] = Ctx::GtxFlagCtxSetSwitch[to_underlying(m_chType) + 6];
#else
      m_parFlagCtxSet = Ctx::ParFlagCtxSetSwitch[to_underlying(m_chType)];
#endif
    }
    else
    {
      m_sigFlagCtxSet[0] = Ctx::SigFlag[to_underlying(m_chType)];
      m_sigFlagCtxSet[1] = Ctx::SigFlag[to_underlying(m_chType) + 2];
#if TCQ_8STATES
      m_sigFlagCtxSet[2] = Ctx::SigFlag[to_underlying(m_chType)];
      m_sigFlagCtxSet[3] = Ctx::SigFlag[to_underlying(m_chType) + 4];
#else
      m_sigFlagCtxSet[2] = Ctx::SigFlag[to_underlying(m_chType) + 4];
#endif
      
      m_gtxFlagCtxSet[0] = Ctx::GtxFlag[to_underlying(m_chType)];
      m_gtxFlagCtxSet[1] = Ctx::GtxFlag[to_underlying(m_chType) + 2];
#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
      m_gtxFlagCtxSet[2] = Ctx::GtxFlag[to_underlying(m_chType) + 4];
      m_gtxFlagCtxSet[3] = Ctx::GtxFlag[to_underlying(m_chType) + 6];
#else
      m_parFlagCtxSet = Ctx::ParFlag[to_underlying(m_chType)];
#endif
    }
#else
    m_sigFlagCtxSet[0] = Ctx::SigFlag[to_underlying(m_chType)];
    m_sigFlagCtxSet[1] = Ctx::SigFlag[to_underlying(m_chType) + 2];
#if TCQ_8STATES
    m_sigFlagCtxSet[2] = Ctx::SigFlag[to_underlying(m_chType)];
    m_sigFlagCtxSet[3] = Ctx::SigFlag[to_underlying(m_chType) + 4];
#else
    m_sigFlagCtxSet[2] = Ctx::SigFlag[to_underlying(m_chType) + 4];
#endif
    m_gtxFlagCtxSet[0] = Ctx::GtxFlag[to_underlying(m_chType)];
    m_gtxFlagCtxSet[1] = Ctx::GtxFlag[to_underlying(m_chType) + 2];
#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
    m_gtxFlagCtxSet[2] = Ctx::GtxFlag[to_underlying(m_chType) + 4];
    m_gtxFlagCtxSet[3] = Ctx::GtxFlag[to_underlying(m_chType) + 6];
#else
    m_parFlagCtxSet = Ctx::ParFlag[to_underlying(m_chType)];
#endif
#endif

  }

  unsigned templateAbsSum(int scanPos, const TCoeff* coeff, int baseLevel, int lfnstIdx = 0)
#else
  unsigned templateAbsSum( int scanPos, const TCoeff* coeff, int baseLevel )
#endif
  {
    const uint32_t  posY  = m_scan[scanPos].y;
    const uint32_t  posX  = m_scan[scanPos].x;
    const TCoeff*   pData = coeff + posX + posY * m_width;
    TCoeff          sum   = 0;
#if JVET_AE0102_LFNST_CTX
    if (lfnstIdx == 0)
    {
#endif
    if (posX < m_width - 1)
    {
      sum += abs(pData[1]);
      if (posX < m_width - 2)
      {
        sum += abs(pData[2]);
      }
      else
      {
        sum += m_histValue;
      }
      if (posY < m_height - 1)
      {
        sum += abs(pData[m_width + 1]);
      }
      else
      {
        sum += m_histValue;
      }
    }
    else
    {
      sum += 2 * m_histValue;
    }

    if (posY < m_height - 1)
    {
      sum += abs(pData[m_width]);
      if (posY < m_height - 2)
      {
        sum += abs(pData[m_width << 1]);
      }
      else
      {
        sum += m_histValue;
      }
    }
    else
    {
      sum += m_histValue;
    }
#if JVET_AE0102_LFNST_CTX
  }
    else if (lfnstIdx > 0)
    {
      for (int k = 1; k <= std::min(5, scanPosLast() - scanPos); k++)
      {
        sum += abs(coeff[blockPos(scanPos + k)]);
      }
    }
#endif
    return unsigned(std::max<TCoeff>(std::min<TCoeff>(sum - 5 * baseLevel, 31), 0));
  }

#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
#if JVET_AE0102_LFNST_CTX
  unsigned templateAbsSum2(int scanPos, const TCoeff* coeff, int baseLevel, int lfnstIdx = 0)
#else
  unsigned templateAbsSum2(int scanPos, const TCoeff* coeff, int baseLevel)
#endif
  {
    const uint32_t  posY = m_scan[scanPos].y;
    const uint32_t  posX = m_scan[scanPos].x;
    const TCoeff* pData = coeff + posX + posY * m_width;
    TCoeff          sum = 0;
    TCoeff c = 0;

#if JVET_AE0102_LFNST_CTX
    if (lfnstIdx == 0)
    {
#endif
      if (posX < m_width - 1)
      {
        c = abs(pData[1]);
        sum += (c - (TCoeff)!!c);
        if (posX < m_width - 2)
        {
          c = abs(pData[2]);
          sum += (c - (TCoeff)!!c);
        }
        if (posY < m_height - 1)
        {
          c = abs(pData[m_width + 1]);
          sum += (c - (TCoeff)!!c);
        }
      }
      if (posY < m_height - 1)
      {
        c = abs(pData[m_width]);
        sum += (c - (TCoeff)!!c);
        if (posY < m_height - 2)
        {
          c = abs(pData[m_width << 1]);
          sum += (c - (TCoeff)!!c);
        }
      }
#if JVET_AE0102_LFNST_CTX
    }
    else if (lfnstIdx > 0)
    {
      for (int k = 1; k <= std::min(5, scanPosLast() - scanPos); k++)
      {
        c = abs(coeff[blockPos(scanPos + k)]);
        sum += (c - (TCoeff)!!c);
      }
    }
#endif
    return unsigned(std::max<TCoeff>(std::min<TCoeff>(sum, GTN_MAXSUM - 1), 0));
  }
#endif

  void updateRiceStat(unsigned &riceStat, TCoeff rem, int remainderFlag)
  {
    if (remainderFlag)
    {
      riceStat = (riceStat + floorLog2((uint32_t)rem) + 2) >> 1;
    }
    else
    {
      riceStat = (riceStat + floorLog2((uint32_t)rem)) >> 1;
    }
  }

  static unsigned templateAbsCompare(TCoeff sum)
  {
    for (int rangeIdx = 0; rangeIdx < g_riceThreshold.size(); rangeIdx++)
    {
      if (sum < g_riceThreshold[rangeIdx])
      {
        return g_riceShift[rangeIdx];
      }
    }

    return g_riceShift[g_riceThreshold.size()];
  }

  unsigned templateAbsSumExt(int scanPos, const TCoeff* coeff, int baseLevel)
  {
    unsigned riceParam;
    const uint32_t  posY = m_scan[scanPos].y;
    const uint32_t  posX = m_scan[scanPos].x;
    const TCoeff*   data = coeff + posX + posY * m_width;
    TCoeff          sum = 0;
    if (posX < m_width - 1)
    {
      sum += abs(data[1]);
      if (posX < m_width - 2)
      {
        sum += abs(data[2]);
      }
      else
      {
        sum += m_histValue;
      }

      if (posY < m_height - 1)
      {
        sum += abs(data[m_width + 1]);
      }
      else
      {
        sum += m_histValue;
      }
    }
    else
    {
      sum += 2 * m_histValue;
    }
    if (posY < m_height - 1)
    {
      sum += abs(data[m_width]);
      if (posY < m_height - 2)
      {
        sum += abs(data[m_width << 1]);
      }
      else
      {
        sum += m_histValue;
      }
    }
    else
    {
      sum += m_histValue;
    }

    const int currentShift = templateAbsCompare(sum);
    sum = sum >> currentShift;
    if (baseLevel == 0)
    {
      riceParam = unsigned(std::min<TCoeff>(sum, 31));
    }
    else
    {
      riceParam = unsigned(std::max<TCoeff>(std::min<TCoeff>(sum - baseLevel, 31), 0));
    }

    riceParam = g_goRiceParsCoeff[riceParam] + currentShift;

    return riceParam;
  }

  unsigned (CoeffCodingContext::*deriveRiceRRC)(int scanPos, const TCoeff* coeff, int baseLevel
#if JVET_AE0102_LFNST_CTX
    , int lfnstIdx 
#endif
#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
    , bool bAltRice
#endif
    );


  unsigned deriveRice(int scanPos, const TCoeff* coeff, int baseLevel
#if JVET_AE0102_LFNST_CTX
    , int lfnstIdx = 0
#endif
#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
    , bool bAltRice = 0
#endif
  )
  {
#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
    unsigned sumAbs = bAltRice? (templateAbsSum2(scanPos, coeff, baseLevel
#if JVET_AE0102_LFNST_CTX
      , lfnstIdx
#endif
    ))
    :
      (templateAbsSum(scanPos, coeff, baseLevel
#if JVET_AE0102_LFNST_CTX
        , lfnstIdx
#endif
      ));
    unsigned riceParam = bAltRice ? g_goRiceParsCoeffGTN[sumAbs]: g_goRiceParsCoeff[sumAbs];
#else
    unsigned sumAbs = templateAbsSum(scanPos, coeff, baseLevel
#if JVET_AE0102_LFNST_CTX
      , lfnstIdx
#endif
    );
    unsigned riceParam = g_goRiceParsCoeff[sumAbs];
#endif
    return riceParam;
  }

  unsigned deriveRiceExt(int scanPos, const TCoeff* coeff, int baseLevel
#if JVET_AE0102_LFNST_CTX
    , int lfnstIdx = 0
#endif
#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
    , bool bAltRice = 0
#endif
  )
  {
    unsigned riceParam = templateAbsSumExt(scanPos, coeff, baseLevel);
    return riceParam;
  }

  unsigned sigCtxIdAbsTS( int scanPos, const TCoeff* coeff )
  {
    const uint32_t  posY   = m_scan[scanPos].y;
    const uint32_t  posX   = m_scan[scanPos].x;
    const TCoeff*   posC   = coeff + posX + posY * m_width;
    int             numPos = 0;
#define UPDATE(x) {TCoeff a=abs(x);numPos+=int(!!a);}
    if( posX > 0 )
    {
      UPDATE( posC[-1] );
    }
    if( posY > 0 )
    {
      UPDATE( posC[-(int)m_width] );
    }
#undef UPDATE

    return m_tsSigFlagCtxSet( numPos );
  }

  unsigned parityCtxIdAbsTS   ()                  const { return m_tsParFlagCtxSet(      0 ); }
  unsigned greaterXCtxIdAbsTS ( uint8_t offset )  const { return m_tsGtxFlagCtxSet( offset ); }

  unsigned lrg1CtxIdAbsTS(int scanPos, const TCoeff *coeff, const BdpcmMode bdpcm)
  {
    const uint32_t  posY = m_scan[scanPos].y;
    const uint32_t  posX = m_scan[scanPos].x;
    const TCoeff*   posC = coeff + posX + posY * m_width;

    int             numPos = 0;
#define UPDATE(x) {TCoeff a=abs(x);numPos+=int(!!a);}

    if (bdpcm != BdpcmMode::NONE)
    {
      numPos = 3;
    }
    else
    {
      if (posX > 0)
      {
        UPDATE(posC[-1]);
      }
      if (posY > 0)
      {
        UPDATE(posC[-(int)m_width]);
      }
    }

#undef UPDATE
    return m_tsLrg1FlagCtxSet(numPos);
  }

  unsigned signCtxIdAbsTS(int scanPos, const TCoeff *coeff, const BdpcmMode bdpcm)
  {
    const uint32_t  posY = m_scan[scanPos].y;
    const uint32_t  posX = m_scan[scanPos].x;
    const TCoeff*   pData = coeff + posX + posY * m_width;

    int rightSign = 0, belowSign = 0;
    unsigned signCtx = 0;

    if (posX > 0)
    {
      rightSign = sgn(pData[-1]);
    }
    if (posY > 0)
    {
      belowSign = sgn(pData[-(int)m_width]);
    }

    if ((rightSign == 0 && belowSign == 0) || ((rightSign*belowSign) < 0))
    {
      signCtx = 0;
    }
    else if (rightSign >= 0 && belowSign >= 0)
    {
      signCtx = 1;
    }
    else
    {
      signCtx = 2;
    }
    if (bdpcm != BdpcmMode::NONE)
    {
      signCtx += 3;
    }
    return m_tsSignFlagCtxSet(signCtx);
  }

  void neighTS(int &rightPixel, int &belowPixel, int scanPos, const TCoeff* coeff)
  {
    const uint32_t  posY = m_scan[scanPos].y;
    const uint32_t  posX = m_scan[scanPos].x;
    const TCoeff*   data = coeff + posX + posY * m_width;

    rightPixel = belowPixel = 0;

    if (posX > 0)
    {
      rightPixel = int(data[-1]);
    }
    if (posY > 0)
    {
      belowPixel = int(data[-(int)m_width]);
    }
  }

  int deriveModCoeff(int rightPixel, int belowPixel, TCoeff absCoeff, const bool bdpcm)
  {

    if (absCoeff == 0)
    {
      return 0;
    }
    int pred1, absBelow = abs(belowPixel), absRight = abs(rightPixel);

    int absCoeffMod = int(absCoeff);

    if (!bdpcm)
    {
      pred1 = std::max(absBelow, absRight);

      if (absCoeffMod == pred1)
      {
        absCoeffMod = 1;
      }
      else
      {
        absCoeffMod = absCoeffMod < pred1 ? absCoeffMod + 1 : absCoeffMod;
      }
    }

    return(absCoeffMod);
  }

  TCoeff decDeriveModCoeff(int rightPixel, int belowPixel, TCoeff absCoeff)
  {

    if (absCoeff == 0)
    {
      return 0;
    }

    int pred1, absBelow = abs(belowPixel), absRight = abs(rightPixel);
    pred1 = std::max(absBelow, absRight);

    TCoeff absCoeffMod;

    if (absCoeff == 1 && pred1 > 0)
    {
      absCoeffMod = pred1;
    }
    else
    {
      absCoeffMod = absCoeff - (absCoeff <= pred1);
    }
    return(absCoeffMod);
  }

  unsigned templateAbsSumTS( int scanPos, const TCoeff* coeff )
  {
    return 1;
  }

  int                       regBinLimit;

  unsigned  getBaseLevel()                                   { return m_cctxBaseLevel; };
  void setBaseLevel(int value)                               { m_cctxBaseLevel = value; };
  TCoeff getHistValue()                                      { return m_histValue; };
  void setHistValue(TCoeff value)                            { m_histValue = value; };
  bool getUpdateHist() { return m_updateHist; };
  void setUpdateHist(bool value) { m_updateHist = value; };

private:
  // constant
  const ComponentID         m_compID;
  const ChannelType         m_chType;
  const unsigned            m_width;
  const unsigned            m_height;
  const unsigned            m_log2CGWidth;
  const unsigned            m_log2CGHeight;
  const unsigned            m_log2CGSize;
  const unsigned            m_widthInGroups;
  const unsigned            m_heightInGroups;
  const unsigned            m_log2BlockWidth;
  const unsigned            m_log2BlockHeight;
  const unsigned            m_maxNumCoeff;
  const bool                m_signHiding;
  const bool                m_extendedPrecision;
  const int                 m_maxLog2TrDynamicRange;
  const ScanElement *       m_scan;
  const ScanElement *       m_scanCG;
#if JVET_AE0102_LFNST_CTX
    const bool                m_isLfnst;
#endif
#if JVET_AG0143_INTER_INTRA
  const bool                m_switchCondition;
#endif
  const CtxSet              m_CtxSetLastX;
  const CtxSet              m_CtxSetLastY;
  const unsigned            m_maxLastPosX;
  const unsigned            m_maxLastPosY;
  const int                 m_lastOffsetX;
  const int                 m_lastOffsetY;
  const int                 m_lastShiftX;
  const int                 m_lastShiftY;
  const TCoeff              m_minCoeff;
  const TCoeff              m_maxCoeff;
  // modified
  int                       m_scanPosLast;
  int                       m_subSetId;
  int                       m_subSetPos;
  int                       m_subSetPosX;
  int                       m_subSetPosY;
  int                       m_minSubPos;
  int                       m_maxSubPos;
  unsigned                  m_sigGroupCtxId;
  TCoeff                    m_tmplCpSum1;
  int                       m_tmplCpDiag;
#if JVET_AG0143_INTER_INTRA
  unsigned                  m_sigGroupCtxIdSwitch;
  unsigned                  m_sigGroupCtxIdTSSwitch;
#endif
#if TCQ_8STATES
  CtxSet                    m_sigFlagCtxSet[4];
#else
  CtxSet                    m_sigFlagCtxSet[3];
#endif

#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
  CtxSet                    m_gtxFlagCtxSet[4];
#else
  CtxSet                    m_gtxFlagCtxSet[2];
  CtxSet                    m_parFlagCtxSet;
#endif
  unsigned                  m_sigGroupCtxIdTS;
  CtxSet                    m_tsSigFlagCtxSet;
  CtxSet                    m_tsParFlagCtxSet;
  CtxSet                    m_tsGtxFlagCtxSet;
  CtxSet                    m_tsLrg1FlagCtxSet;
  CtxSet                    m_tsSignFlagCtxSet;
  int                       m_remainingContextBins;
  std::bitset<MLS_GRP_NUM>  m_sigCoeffGroupFlag;
  const BdpcmMode           m_bdpcm;
  int                       m_cctxBaseLevel;
  TCoeff                    m_histValue;
  bool                      m_updateHist;
#if SIGN_PREDICTION
  bool                      m_bSignPredQualified;
#endif
};


class CUCtx
{
public:
  CUCtx()              : isDQPCoded(false), isChromaQpAdjCoded(false),
                         qgStart(false)
  {
    violatesLfnstConstrained.fill(false);
    lfnstLastScanPos           = false;
    violatesMtsCoeffConstraint = false;
    mtsLastScanPos             = false;
#if JVET_Y0142_ADAPT_INTRA_MTS
    mtsCoeffAbsSum             = 0;
#endif
  }
  CUCtx(int _qp)       : isDQPCoded(false), isChromaQpAdjCoded(false),
                         qgStart(false),
                         qp(_qp)
                         {
                           violatesLfnstConstrained.fill(false);
                           lfnstLastScanPos                              = false;
                           violatesMtsCoeffConstraint                    = false;
                           mtsLastScanPos                                = false;
#if JVET_Y0142_ADAPT_INTRA_MTS
                           mtsCoeffAbsSum = 0;
#endif
                         }
  ~CUCtx() {}
public:
  bool      isDQPCoded;
  bool      isChromaQpAdjCoded;
  bool      qgStart;
  bool      lfnstLastScanPos;
  int8_t    qp;                   // used as a previous(last) QP and for QP prediction
  EnumArray<bool, ChannelType> violatesLfnstConstrained;
  bool      violatesMtsCoeffConstraint;
  bool      mtsLastScanPos;
#if JVET_Y0142_ADAPT_INTRA_MTS
  int64_t   mtsCoeffAbsSum;
#endif
};

namespace DeriveCtx
{
void     CtxSplit     ( const CodingStructure& cs, Partitioner& partitioner, unsigned& ctxSpl, unsigned& ctxQt, unsigned& ctxHv, unsigned& ctxHorBt, unsigned& ctxVerBt, bool* canSplit = nullptr 
#if JVET_AI0087_BTCUS_RESTRICTION
  , bool disableBTV = false, bool disableBTH = false
#endif
);
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
unsigned CtxModeConsFlag( const CodingStructure& cs, Partitioner& partitioner );
#endif
unsigned CtxQtCbf     ( const ComponentID compID, const bool prevCbf = false
);
unsigned CtxInterDir  ( const PredictionUnit& pu );
unsigned CtxSkipFlag  ( const CodingUnit& cu );
unsigned CtxAffineFlag( const CodingUnit& cu );
#if ADAPT_DMVR
unsigned CtxBMMrgFlag(const CodingUnit& cu);
#endif
#if JVET_AG0135_AFFINE_CIIP
unsigned CtxCiipAffineFlag(const CodingUnit& cu);
#endif
#if JVET_AA0070_RRIBC
unsigned CtxRribcFlipType(const CodingUnit& cu);
#endif
unsigned CtxPredModeFlag( const CodingUnit& cu );
unsigned CtxIBCFlag(const CodingUnit& cu);
unsigned CtxMipFlag   ( const CodingUnit& cu );
#if INTRA_TMP
unsigned CtxTmpFlag(const CodingUnit& cu);
#if JVET_AD0086_ENHANCED_INTRA_TMP
unsigned CtxTmpFusionFlag( const CodingUnit& cu );
#endif
#endif
#if TIMD
unsigned CtxTimdFlag( const CodingUnit& cu );
#endif
unsigned CtxPltCopyFlag(PLTRunMode prevRunType, const unsigned dist);
#if JVET_AC0104_IBC_BVD_PREDICTION
int CtxSmBvdBin(const int iPreviousBinIsCorrect2, const int iPreviousBinIsCorrect, const int isHor, const int significance);
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
uint16_t CtxPnnLuminanceFlag(const CodingUnit& cu);
#endif
#if DIMD
unsigned CtxDimdFlag( const CodingUnit& cu );
#endif
#if SGPM
unsigned CtxSgpmFlag(const CodingUnit& cu);
#endif
}

#endif // __CONTEXTMODELLING__
