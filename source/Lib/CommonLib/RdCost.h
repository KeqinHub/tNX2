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

/** \file     RdCost.h
    \brief    RD cost computation classes (header)
*/

#ifndef __RDCOST__
#define __RDCOST__

#include "CommonDef.h"
#include "Mv.h"
#include "Unit.h"
#include "Buffer.h"
#include "Slice.h"
#include "RdCostWeightPrediction.h"
#include <math.h>
#include <functional>

//! \ingroup CommonLib
//! \{

#if JVET_Z0131_IBC_BVD_BINARIZATION || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
struct EstBvdBitsStruct
{
  uint32_t bitsGt0FlagH[2];
  uint32_t bitsGt0FlagV[2];
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && !JVET_Z0131_IBC_BVD_BINARIZATION
  uint32_t bitsGt1FlagH[2];
  uint32_t bitsGt1FlagV[2];
#endif

  uint32_t bitsH[BVD_IBC_MAX_PREFIX];
  uint32_t bitsV[BVD_IBC_MAX_PREFIX];

  uint32_t bitsIdx[2];
  uint32_t bitsImv[2];
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  uint32_t bitsFracImv[4];
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
  uint32_t bitsMerge[IBC_MRG_MAX_NUM_CANDS];
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
#if JVET_AA0070_RRIBC
  uint32_t bitsBvType[3];
#endif
#endif
};
#endif

class DistParam;
class EncCfg;

// ====================================================================================================================
// Type definition
// ====================================================================================================================

using DistFunc = std::function<Distortion(const DistParam &)>;

#if WCG_EXT
class RdCost;
using DistFuncWtd = std::function<Distortion(const RdCost *, const DistParam &)>;
#endif
// ====================================================================================================================
// Class definition
// ====================================================================================================================

/// distortion parameter class
class DistParam
{
public:
  CPelBuf               org;
  CPelBuf               cur;
#if WCG_EXT
  CPelBuf               orgLuma;
  DistFuncWtd           distFuncWtd;
#endif
  const Pel*            mask;
  ptrdiff_t             maskStride;
  int                   stepX;
  ptrdiff_t             maskStride2;
  int                   step;
  DistFunc              distFunc;
  int                   bitDepth;

  bool                  useMR;
  bool                  applyWeight;     // whether weighted prediction is used or not
  bool                  isBiPred;

  const WPScalingParam *wpCur;           // weighted prediction scaling parameters for current ref
  ComponentID           compID;
  Distortion            maximumDistortionForEarlyExit; /// During cost calculations, if distortion exceeds this value, cost calculations may early-terminate.

  // (vertical) subsampling shift (for reducing complexity)
  // - 0 = no subsampling, 1 = even rows, 2 = every 4th, etc.
  int                   subShift;
  int                   cShiftX;
  int                   cShiftY;
#if ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
  int                   tmWeightIdx;
#endif
  DistParam() :
  org(), cur(),
  mask( nullptr ),
  maskStride( 0 ),
  stepX(0),
  maskStride2(0),
  step( 1 ), bitDepth( 0 ), useMR( false ), applyWeight( false ), isBiPred( false ), wpCur( nullptr ), compID( MAX_NUM_COMPONENT ), maximumDistortionForEarlyExit( std::numeric_limits<Distortion>::max() ), subShift( 0 )
  , cShiftX(-1), cShiftY(-1)
#if ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
  , tmWeightIdx(-1)
#endif
  { }
};

/// RD cost computation class
class RdCost
{
private:
  // for distortion

  static EnumArray<DistFunc, DFunc> m_distortionFunc;
  CostMode                m_costMode;
  double                  m_distortionWeight[MAX_NUM_COMPONENT]; // only chroma values are used.
  double                  m_dLambda;
  bool                    m_isLosslessRDCost;

#if WCG_EXT
  static EnumArray<DistFuncWtd, DFuncWtd> m_distortionFuncWtd;
  double                  m_dLambda_unadjusted; // TODO: check is necessary
  double                  m_distScaleUnadjusted;

  std::vector<int32_t> m_reshapeLumaLevelToWeightPLUT;   // scaled by MSE_WEIGHT_ONE
  std::vector<double>  m_lumaLevelToWeightPLUT;

  int32_t  m_chromaWeight = RESHAPE_SIGNAL_NULL;   // scaled by MSE_WEIGHT_ONE
  uint32_t m_signalType = MSE_WEIGHT_ONE;
  int      m_lumaBD = 10;

  ChromaFormat            m_cf;
#endif
  double                  m_distScale;
  double                  m_dLambdaMotionSAD;
  double                  m_lambdaStore[2][3];   // 0-org; 1-act
  double                  m_distScaleStore[2][3];   // 0-org; 1-act
  bool                    m_resetStore;
  int                     m_pairCheck;

  // for motion cost
  Mv                      m_mvPredictor;
#if JVET_AA0070_RRIBC
  Mv                      m_bvPredictors[3][2];
#else
  Mv                      m_bvPredictors[2];
#endif
  double                  m_motionLambda;
  int                     m_iCostScale;

  double                  m_dCost; // for ibc
#if JVET_Z0131_IBC_BVD_BINARIZATION || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  EstBvdBitsStruct        m_cBvdBitCosts;
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  bool                    m_useFullPelImvForZeroBvd;
#endif

  template<bool allowOddSizes> static DFuncDiff sizeOffset(const uint32_t width)
  {
#if CTU_256
    if (isPowerOf2(width))
    {
      return static_cast<DFuncDiff>( std::min<int>(7, floorLog2(width)) );
    }
#else
    if (width <= 64 && isPowerOf2(width))
    {
      return static_cast<DFuncDiff>(floorLog2(width));
    }
#endif
    else if (width % 16 == 0)
    {
      return DFunc::SAD16N - DFunc::SAD;
    }
    else if (allowOddSizes && width == 12)
    {
      return DFunc::SAD12 - DFunc::SAD;
    }
    else if (allowOddSizes && width == 24)
    {
      return DFunc::SAD24 - DFunc::SAD;
    }
    else if (allowOddSizes && width == 48)
    {
      return DFunc::SAD48 - DFunc::SAD;
    }
    else
    {
      return DFunc::SAD - DFunc::SAD;
    }
  }

public:
  RdCost();
  virtual ~RdCost();

#if WCG_EXT
  void          setChromaFormat       ( const ChromaFormat & _cf) { m_cf = _cf; }
  double        calcRdCost            ( uint64_t fracBits, Distortion distortion, bool useUnadjustedLambda = true );
#else
  double        calcRdCost            ( uint64_t fracBits, Distortion distortion );
#endif

  void          setDistortionWeight   ( const ComponentID compID, const double distortionWeight ) { m_distortionWeight[compID] = distortionWeight; }
  void          setLambda             ( double dLambda, const BitDepths &bitDepths );

#if WCG_EXT
  double        getLambda( bool unadj = false )
                                      { return unadj ? m_dLambda_unadjusted : m_dLambda; }
#else
  double        getLambda()           { return m_dLambda; }
#endif
  double        getChromaWeight()     { return ((m_distortionWeight[COMPONENT_Cb] + m_distortionWeight[COMPONENT_Cr]) / 2.0); }
#if RDOQ_CHROMA_LAMBDA
  double        getDistortionWeight   ( const ComponentID compID ) const { return m_distortionWeight[compID % MAX_NUM_COMPONENT]; }
#endif

  void          setCostMode(CostMode m) { m_costMode = m; }
  void          setLosslessRDCost(bool m) { m_isLosslessRDCost = m; }

  // Distortion Functions
  void          init();
#ifdef TARGET_SIMD_X86
  void          initRdCostX86();
  template <X86_VEXT vext>
  void          _initRdCostX86();
#endif

  void setDistParam(DistParam &rcDP, const CPelBuf &org, const Pel *piRefY, ptrdiff_t iRefStride, int bitDepth,
                    ComponentID compID, int subShiftMode = 0, int step = 1, bool useHadamard = false);
  void setDistParam(DistParam &rcDP, const CPelBuf &org, const CPelBuf &cur, int bitDepth, ComponentID compID, bool useHadamard = false);
  void setDistParam(DistParam &rcDP, const Pel *pOrg, const Pel *piRefY, ptrdiff_t iOrgStride, ptrdiff_t iRefStride,
                    int bitDepth, ComponentID compID, int width, int height, int subShiftMode = 0, int step = 1,
                    bool useHadamard = false, bool bioApplied = false);
#if TIMD || SGPM || JVET_AH0136_CHROMA_REORDERING
  void setTimdDistParam(DistParam &rcDP, const Pel* pOrg, const Pel* piRefY, ptrdiff_t iOrgStride, ptrdiff_t iRefStride, int bitDepth, ComponentID compID, int width, int height, int subShiftMode = 0, int step = 1, bool useHadamard = false);
#endif
  void setDistParam(DistParam &rcDP, const CPelBuf &org, const Pel *piRefY, ptrdiff_t iRefStride, const Pel *mask,
                    ptrdiff_t iMaskStride, int stepX, ptrdiff_t iMaskStride2, int bitDepth, ComponentID compID);
#if ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
  void setDistParam(DistParam &rcDP, const CPelBuf &org, const CPelBuf &cur, int bitDepth, bool trueAfalseL, int wIdx, int subShift, ComponentID compID);
#endif

  double         getMotionLambda          ( )  { return m_dLambdaMotionSAD; }
  void           selectMotionLambda       ( )  { m_motionLambda = getMotionLambda( ); }
  void           setPredictor             ( const Mv& rcMv )
  {
    m_mvPredictor = rcMv;
  }
  void           setCostScale             ( int iCostScale )           { m_iCostScale = iCostScale; }
  Distortion     getCost                  ( uint32_t b )                   { return Distortion( m_motionLambda * b ); }
  // for ibc
  void           getMotionCost(int add) { m_dCost = m_dLambdaMotionSAD + add; }

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  inline Distortion getBvCostSingle(Mv mv, AMVPInfo& amvpInfo, uint8_t imv, uint8_t imvForZeroBvd, bool zeroMvdCheckX, bool zeroMvdCheckY, uint32_t addExtraBits, uint8_t& mvpIdx)
  {
    Mv bv = mv;
    bv.changeIbcPrecInternal2Amvr(imv);

    auto getMvBinCost = [&](int mvpIdx)
    {
      Mv bvp = amvpInfo.mvCand[mvpIdx];
      bvp.changeIbcPrecInternal2Amvr(imv);
      Mv bvd = bv - bvp;

      if (imv != imvForZeroBvd && (zeroMvdCheckX || bvd.getHor() == 0) && (zeroMvdCheckY || bvd.getVer() == 0)) // note: zero mvd is allowed only for default IMV mode
      {
        return std::numeric_limits<uint32_t>::max();
      }
      else
      {
        return (uint32_t)getBvCost<false, false>(bvd, imv, imvForZeroBvd, zeroMvdCheckX, zeroMvdCheckY, addExtraBits, mvpIdx);
      }
    };

    uint32_t b0       = getMvBinCost(0);
    uint32_t b1       = getMvBinCost(1);
    uint32_t bBest    = (b1 < b0) ? b1 : b0;
    int      bBestIdx = (b1 < b0) ? 1 : 0;

    mvpIdx = bBestIdx;
    return Distortion(m_dCost * bBest) >> SCALE_BITS;
  }

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS || JVET_AE0169_BIPREDICTIVE_IBC
  template <bool trueCostFalseBits = true, bool mvdInInternalPrec = true> // trueCostFalseBits=true for returning bit cost, while false for returning bit count
                                                                          // mvdInInternalPrec=true indicates the input mvd is represented in MvPrecision::INTERNAL, while false indidates mvd is already represented in given amvr precision of imv
  inline Distortion getBvCost(Mv mvd, uint8_t imv, uint8_t imvForZeroBvd, bool zeroMvdCheckX, bool zeroMvdCheckY,
                              uint32_t addExtraBits, uint8_t mvpIdx
  )
  {
    Mv bvd = mvd;
    if (mvdInInternalPrec)
    {
      bvd.changeIbcPrecInternal2Amvr(imv);
    }

    uint32_t binCost = (zeroMvdCheckX ? 0 : xGetExpGolombNumberOfBitsIBCH(bvd.getHor()))
                     + (zeroMvdCheckY ? 0 : xGetExpGolombNumberOfBitsIBCV(bvd.getVer()))
                     + m_cBvdBitCosts.bitsIdx[mvpIdx];
    if (!(imv == imvForZeroBvd && (zeroMvdCheckX || bvd.getHor() == 0) && (zeroMvdCheckY || bvd.getVer() == 0)))
    {
      binCost += m_cBvdBitCosts.bitsFracImv[imv];
    }
#if JVET_AA0070_RRIBC
    if (addExtraBits >= 1 && addExtraBits <= 3)
    {
      binCost += m_cBvdBitCosts.bitsBvType[addExtraBits - 1];
    }
#endif

    if(!trueCostFalseBits)
    {
       return Distortion(binCost);
    }
    return Distortion(m_dCost * binCost) >> SCALE_BITS;
  }
#endif

  void setFullPelImvForZeroBvd(bool b) { m_useFullPelImvForZeroBvd = b; }
#endif

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  inline Mv getBvPred()
  {
#if JVET_AA0070_RRIBC
    return Mv(m_bvPredictors[0][0].getHor(), m_bvPredictors[0][0].getVer());
#else
    return Mv(m_bvPredictors[0].getHor(), m_bvPredictors[0].getVer());
#endif
  }
#endif


#if JVET_AE0169_BIPREDICTIVE_IBC
  inline Distortion getBvpMergeCost(int idx)
  {
#if !JVET_Z0131_IBC_BVD_BINARIZATION && !JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    int bits = idx < IBC_MRG_MAX_NUM_CANDS - 1 ? idx + 1 : IBC_MRG_MAX_NUM_CANDS - 1;
    return Distortion(m_dCost * bits);
#else
    return Distortion(m_dCost * m_cBvdBitCosts.bitsMerge[idx]) >> SCALE_BITS;
#endif
  }
#endif

#if JVET_AA0070_RRIBC
  void    setPredictors(Mv pcMv[3][2])
#else
  void    setPredictors(Mv* pcMv)
#endif
  {
    for (int i = 0; i<2; i++)
    {
#if JVET_AA0070_RRIBC
      m_bvPredictors[0][i] = pcMv[0][i];
      m_bvPredictors[1][i] = pcMv[1][i];
      m_bvPredictors[2][i] = pcMv[2][i];
#else
      m_bvPredictors[i] = pcMv[i];
#endif
    }
  }

#if JVET_Z0131_IBC_BVD_BINARIZATION || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  EstBvdBitsStruct* getBvdBitCosts()
  {
    return &m_cBvdBitCosts;
  }
#endif

  inline Distortion getBvCostMultiplePreds(int x, int y, bool useIMV
#if JVET_AA0070_RRIBC
                                         , int rribcFlipType
#endif
#if JVET_Z0131_IBC_BVD_BINARIZATION || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                                         , uint8_t *bvImvResBest = nullptr, int *bvpIdxBest = nullptr
#endif
  )
  {
#if !JVET_Z0131_IBC_BVD_BINARIZATION && !JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    return Distortion(m_dCost * getBitsMultiplePreds(x, y, useIMV
#if JVET_AA0070_RRIBC
                    , rribcFlipType
#endif
    ));

#else
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    if (!useIMV || bvImvResBest == nullptr)
    {
      return Distortion(m_dCost * getBitsMultiplePreds(x, y, useIMV
#if JVET_AA0070_RRIBC
                      , rribcFlipType
#endif
      ));
    }
#endif
#if JVET_AA0070_RRIBC
    uint32_t b0 = (rribcFlipType == 1) ? 0 : xGetExpGolombNumberOfBitsIBCV(y - m_bvPredictors[rribcFlipType][0].getVer());
    b0         += (rribcFlipType == 2) ? 0 : xGetExpGolombNumberOfBitsIBCH(x - m_bvPredictors[rribcFlipType][0].getHor());
    b0         += m_cBvdBitCosts.bitsIdx[0];

    uint32_t b1 = (rribcFlipType == 1) ? 0 : xGetExpGolombNumberOfBitsIBCV(y - m_bvPredictors[rribcFlipType][1].getVer());
    b1         += (rribcFlipType == 2) ? 0 : xGetExpGolombNumberOfBitsIBCH(x - m_bvPredictors[rribcFlipType][1].getHor());
    b1         += m_cBvdBitCosts.bitsIdx[1];
#else
    uint32_t b0 = xGetExpGolombNumberOfBitsIBCH(x - m_bvPredictors[0].getHor()) + xGetExpGolombNumberOfBitsIBCV(y - m_bvPredictors[0].getVer()) + m_cBvdBitCosts.bitsIdx[0];
    uint32_t b1 = xGetExpGolombNumberOfBitsIBCH(x - m_bvPredictors[1].getHor()) + xGetExpGolombNumberOfBitsIBCV(y - m_bvPredictors[1].getVer()) + m_cBvdBitCosts.bitsIdx[1];
#endif

    if (useIMV)
    {
#if JVET_AA0070_RRIBC
      if (rribcFlipType == 0)
      {
        b0 += (x != m_bvPredictors[rribcFlipType][0].getHor() || y != m_bvPredictors[rribcFlipType][0].getVer()) ? m_cBvdBitCosts.bitsImv[0] : 0;
        b1 += (x != m_bvPredictors[rribcFlipType][1].getHor() || y != m_bvPredictors[rribcFlipType][1].getVer()) ? m_cBvdBitCosts.bitsImv[0] : 0;
      }
      else if (rribcFlipType == 1)
      {
        b0 += (x != m_bvPredictors[rribcFlipType][0].getHor()) ? m_cBvdBitCosts.bitsImv[0] : 0;
        b1 += (x != m_bvPredictors[rribcFlipType][1].getHor()) ? m_cBvdBitCosts.bitsImv[0] : 0;
      }
      else
      {
        b0 += (y != m_bvPredictors[rribcFlipType][0].getVer()) ? m_cBvdBitCosts.bitsImv[0] : 0;
        b1 += (y != m_bvPredictors[rribcFlipType][1].getVer()) ? m_cBvdBitCosts.bitsImv[0] : 0;
      }
#else
      b0 += (x != m_bvPredictors[0].getHor() || y != m_bvPredictors[0].getVer()) ? m_cBvdBitCosts.bitsImv[0] : 0;
      b1 += (x != m_bvPredictors[1].getHor() || y != m_bvPredictors[1].getVer()) ? m_cBvdBitCosts.bitsImv[0] : 0;
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && !JVET_AE0169_BIPREDICTIVE_IBC
      if (!m_useFullPelImvForZeroBvd
#if JVET_AA0070_RRIBC
        && rribcFlipType == 0
#endif
        ) // Zero BVD is not allowed for integer-pel BV
      {
#if JVET_AA0070_RRIBC
        b0 = (x != m_bvPredictors[rribcFlipType][0].getHor() || y != m_bvPredictors[rribcFlipType][0].getVer()) ? b0 : std::numeric_limits<uint32_t>::max();
        b1 = (x != m_bvPredictors[rribcFlipType][1].getHor() || y != m_bvPredictors[rribcFlipType][1].getVer()) ? b1 : std::numeric_limits<uint32_t>::max();
#else
        b0 = (x != m_bvPredictors[0].getHor() || y != m_bvPredictors[0].getVer()) ? b0 : std::numeric_limits<uint32_t>::max();
        b1 = (x != m_bvPredictors[1].getHor() || y != m_bvPredictors[1].getVer()) ? b1 : std::numeric_limits<uint32_t>::max();
#endif
      }
#endif
    }

    uint32_t bBest = (b1 < b0) ? b1 : b0;
    int bBestIdx = (b1 < b0) ? 1 : 0;
#if JVET_AA0070_RRIBC
    uint8_t bestRes = 1;
#else
    uint8_t bestRes = 
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                      !m_useFullPelImvForZeroBvd ? 1 :
#endif
                      (useIMV && (x != m_bvPredictors[bBestIdx].getHor() || y != m_bvPredictors[bBestIdx].getVer())) ? 1 : 0;
#endif
#if JVET_AA0070_RRIBC
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    if (m_useFullPelImvForZeroBvd)
    {
#endif
    if (rribcFlipType == 0)
    {
      bestRes = (useIMV && (x != m_bvPredictors[rribcFlipType][bBestIdx].getHor() || y != m_bvPredictors[rribcFlipType][bBestIdx].getVer())) ? 1 : 0;
    }
    else if (rribcFlipType == 1)
    {
      bestRes = (useIMV && (x != m_bvPredictors[rribcFlipType][bBestIdx].getHor())) ? 1 : 0;
    }
    else
    {
      bestRes = (useIMV && (y != m_bvPredictors[rribcFlipType][bBestIdx].getVer())) ? 1 : 0;
    }
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    }
#endif
#endif

    if (bvImvResBest)
    {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
      *bvImvResBest = IMV_FPEL;
#else
      *bvImvResBest = bestRes;
#endif
      *bvpIdxBest   = bBestIdx;
    }

    if (bestRes && x % 4 == 0 && y % 4 == 0
#if JVET_AE0169_BIPREDICTIVE_IBC
      && useIMV
#endif
      )
    {
      Mv cMv(x >> 2, y >> 2);

#if JVET_AA0070_RRIBC
      Mv tmpBv0 = m_bvPredictors[rribcFlipType][0];
      Mv tmpBv1 = m_bvPredictors[rribcFlipType][1];
#else
      Mv tmpBv0 = m_bvPredictors[0];
      Mv tmpBv1 = m_bvPredictors[1];
#endif
      tmpBv0.changePrecision(MvPrecision::ONE, MvPrecision::FOUR);
      tmpBv1.changePrecision(MvPrecision::ONE, MvPrecision::FOUR);

#if JVET_AA0070_RRIBC
      uint32_t bQ0, bQ1;
      if (rribcFlipType == 0)
      {
        bQ0 = (cMv == tmpBv0) ? std::numeric_limits<uint32_t>::max() : (xGetExpGolombNumberOfBitsIBCH(cMv.getHor() - tmpBv0.getHor()) + xGetExpGolombNumberOfBitsIBCV(cMv.getVer() - tmpBv0.getVer()) + m_cBvdBitCosts.bitsIdx[0]);
        bQ1 = (cMv == tmpBv1) ? std::numeric_limits<uint32_t>::max() : (xGetExpGolombNumberOfBitsIBCH(cMv.getHor() - tmpBv1.getHor()) + xGetExpGolombNumberOfBitsIBCV(cMv.getVer() - tmpBv1.getVer()) + m_cBvdBitCosts.bitsIdx[1]);
      }
      else if (rribcFlipType == 1)
      {
        bQ0 = (cMv.getHor() == tmpBv0.getHor()) ? std::numeric_limits<uint32_t>::max() : (xGetExpGolombNumberOfBitsIBCH(cMv.getHor() - tmpBv0.getHor()) + m_cBvdBitCosts.bitsIdx[0]);
        bQ1 = (cMv.getHor() == tmpBv1.getHor()) ? std::numeric_limits<uint32_t>::max() : (xGetExpGolombNumberOfBitsIBCH(cMv.getHor() - tmpBv1.getHor()) + m_cBvdBitCosts.bitsIdx[1]);
      }
      else
      {
        bQ0 = (cMv.getVer() == tmpBv0.getVer()) ? std::numeric_limits<uint32_t>::max() : (xGetExpGolombNumberOfBitsIBCV(cMv.getVer() - tmpBv0.getVer()) + m_cBvdBitCosts.bitsIdx[0]);
        bQ1 = (cMv.getVer() == tmpBv1.getVer()) ? std::numeric_limits<uint32_t>::max() : (xGetExpGolombNumberOfBitsIBCV(cMv.getVer() - tmpBv1.getVer()) + m_cBvdBitCosts.bitsIdx[1]);
      }
#else
      uint32_t bQ0 = (cMv == tmpBv0) ? std::numeric_limits<uint32_t>::max() : (xGetExpGolombNumberOfBitsIBCH(cMv.getHor() - tmpBv0.getHor()) + xGetExpGolombNumberOfBitsIBCV(cMv.getVer() - tmpBv0.getVer()) + m_cBvdBitCosts.bitsIdx[0]);
      uint32_t bQ1 = (cMv == tmpBv1) ? std::numeric_limits<uint32_t>::max() : (xGetExpGolombNumberOfBitsIBCH(cMv.getHor() - tmpBv1.getHor()) + xGetExpGolombNumberOfBitsIBCV(cMv.getVer() - tmpBv1.getVer()) + m_cBvdBitCosts.bitsIdx[1]);
#endif

      uint32_t bQBest = (bQ1 < bQ0) ? bQ1 : bQ0;
      bQBest += (bQBest < std::numeric_limits<uint32_t>::max()) ? m_cBvdBitCosts.bitsImv[1] : 0;

      if (bQBest < bBest)
      {
        if (bvImvResBest)
        {
          *bvImvResBest = 2;
          *bvpIdxBest   = (bQ1 < bQ0) ? 1 : 0;
        }
        bBest = bQBest;
      }
    }
    return Distortion(m_dCost * bBest) >> SCALE_BITS;
#endif
  }

#if !JVET_Z0131_IBC_BVD_BINARIZATION || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  unsigned int    getBitsMultiplePreds(int x, int y, bool useIMV
#if JVET_AA0070_RRIBC
                                     , int rribcFlipType
#endif
  )
  {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS || JVET_AA0070_RRIBC
    auto adjustBvdAndNorm = [&](int (&norm)[2], int (&bvdH)[2], int(&bvdV)[2])
    {
#if JVET_AA0070_RRIBC
      if (rribcFlipType == 2)
      {
        bvdH[0] = std::numeric_limits<int>::max();
        bvdH[1] = std::numeric_limits<int>::max();
        norm[0] = abs(bvdV[0]);
        norm[1] = abs(bvdV[1]);
      }
      else if (rribcFlipType == 1)
      {
        bvdV[0] = std::numeric_limits<int>::max();
        bvdV[1] = std::numeric_limits<int>::max();
        norm[0] = abs(bvdH[0]);
        norm[1] = abs(bvdH[1]);
      }
      else
      {
#endif
      norm[0] = abs(bvdH[0]) + abs(bvdV[0]);
      norm[1] = abs(bvdH[1]) + abs(bvdV[1]);
#if JVET_AA0070_RRIBC
      }
#endif

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && !JVET_AE0169_BIPREDICTIVE_IBC
      if (useIMV && !m_useFullPelImvForZeroBvd
#if JVET_AA0070_RRIBC
       && rribcFlipType == 0
#endif
        )
      {
        norm[0] = norm[0] == 0 ? std::numeric_limits<int>::max() : norm[0];
        norm[1] = norm[1] == 0 ? std::numeric_limits<int>::max() : norm[1];
      }
#endif
    };
#endif

    int rmvH[2];
    int rmvV[2];
#if JVET_AA0070_RRIBC
    rmvH[0] = x - m_bvPredictors[rribcFlipType][0].getHor();
    rmvH[1] = x - m_bvPredictors[rribcFlipType][1].getHor();
#else
    rmvH[0] = x - m_bvPredictors[0].getHor();
    rmvH[1] = x - m_bvPredictors[1].getHor();
#endif

#if JVET_AA0070_RRIBC
    rmvV[0] = y - m_bvPredictors[rribcFlipType][0].getVer();
    rmvV[1] = y - m_bvPredictors[rribcFlipType][1].getVer();
#else
    rmvV[0] = y - m_bvPredictors[0].getVer();
    rmvV[1] = y - m_bvPredictors[1].getVer();
#endif
    int absCand[2];
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS || JVET_AA0070_RRIBC
    adjustBvdAndNorm(absCand, rmvH, rmvV);
#else
    absCand[0] = abs(rmvH[0]) + abs(rmvV[0]);
    absCand[1] = abs(rmvH[1]) + abs(rmvV[1]);
#endif

    int rmvHQP[2];
    int rmvVQP[2];
    if (x % 4 == 0 && y % 4 == 0 && useIMV)
    {
      int imvShift = 2;
      int offset = 1 << (imvShift - 1);

#if JVET_AA0070_RRIBC
      rmvHQP[0] = (x >> 2) - ((m_bvPredictors[rribcFlipType][0].getHor() + offset) >> 2);
      rmvHQP[1] = (x >> 2) - ((m_bvPredictors[rribcFlipType][1].getHor() + offset) >> 2);
      rmvVQP[0] = (y >> 2) - ((m_bvPredictors[rribcFlipType][0].getVer() + offset) >> 2);
      rmvVQP[1] = (y >> 2) - ((m_bvPredictors[rribcFlipType][1].getVer() + offset) >> 2);
#else
      rmvHQP[0] = (x >> 2) - ((m_bvPredictors[0].getHor() + offset) >> 2);
      rmvHQP[1] = (x >> 2) - ((m_bvPredictors[1].getHor() + offset) >> 2);
      rmvVQP[0] = (y >> 2) - ((m_bvPredictors[0].getVer() + offset) >> 2);
      rmvVQP[1] = (y >> 2) - ((m_bvPredictors[1].getVer() + offset) >> 2);
#endif

      int absCandQP[2];
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS || JVET_AA0070_RRIBC
      adjustBvdAndNorm(absCandQP, rmvHQP, rmvVQP);
#else
      absCandQP[0] = abs(rmvHQP[0]) + abs(rmvVQP[0]);
      absCandQP[1] = abs(rmvHQP[1]) + abs(rmvVQP[1]);
#endif
      unsigned int candBits0QP, candBits1QP;
      if (absCand[0] < absCand[1])
      {
        unsigned int candBits0 = getIComponentBits(rmvH[0]) + getIComponentBits(rmvV[0]);
        if (absCandQP[0] < absCandQP[1])
        {
          candBits0QP = getIComponentBits(rmvHQP[0]) + getIComponentBits(rmvVQP[0]);
          return candBits0QP < candBits0 ? candBits0QP : candBits0;
        }
        else
        {
          candBits1QP = getIComponentBits(rmvHQP[1]) + getIComponentBits(rmvVQP[1]);
          return candBits1QP < candBits0 ? candBits1QP : candBits0;
        }
      }
      else
      {
        unsigned int candBits1 = getIComponentBits(rmvH[1]) + getIComponentBits(rmvV[1]);
        if (absCandQP[0] < absCandQP[1])
        {
          candBits0QP = getIComponentBits(rmvHQP[0]) + getIComponentBits(rmvVQP[0]);
          return candBits0QP < candBits1 ? candBits0QP : candBits1;
        }
        else
        {
          candBits1QP = getIComponentBits(rmvHQP[1]) + getIComponentBits(rmvVQP[1]);
          return candBits1QP < candBits1 ? candBits1QP : candBits1;
        }
      }
    }
    else
    {
      if (absCand[0] < absCand[1])
      {
        return getIComponentBits(rmvH[0]) + getIComponentBits(rmvV[0]);
      }
      else
      {
        return getIComponentBits(rmvH[1]) + getIComponentBits(rmvV[1]);
      }
    }
  }

  unsigned int getIComponentBits(int val)
  {
#if JVET_AA0070_RRIBC
    if (val == std::numeric_limits<int>::max()) return 0;
#endif
    if (!val) return 1;

    unsigned int length = 1;
    unsigned int temp = (val <= 0) ? (-val << 1) + 1 : (val << 1);

    while (1 != temp)
    {
      temp >>= 1;
      length += 2;
    }

    return length;
  }
#endif

  // for motion cost
  static uint32_t    xGetExpGolombNumberOfBits( int iVal )
  {
    CHECKD( iVal == std::numeric_limits<int>::min(), "Wrong value" );
    unsigned uiLength2 = 1, uiTemp2 = ( iVal <= 0 ) ? ( unsigned( -iVal ) << 1 ) + 1 : unsigned( iVal << 1 );

    while( uiTemp2 > MAX_CU_SIZE )
    {
      uiLength2 += ( MAX_CU_DEPTH << 1 );
      uiTemp2  >>=   MAX_CU_DEPTH;
    }

    return uiLength2 + ( floorLog2(uiTemp2) << 1 );
  }
  Distortion     getCostOfVectorWithPredictor( const int x, const int y, const unsigned imvShift )  { return Distortion( m_motionLambda * getBitsOfVectorWithPredictor(x, y, imvShift )); }
  uint32_t       getBitsOfVectorWithPredictor(const int x, const int y, const unsigned imvShift
#if JVET_AA0070_RRIBC && (!JVET_Z0131_IBC_BVD_BINARIZATION || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS)
                                            , const int &rribcFlipType = 0
#endif
  )
  {
    return
#if JVET_AA0070_RRIBC && !JVET_Z0131_IBC_BVD_BINARIZATION
           rribcFlipType == 2 ? 0 :
#endif
           xGetExpGolombNumberOfBits(((x * (1 << m_iCostScale)) - m_mvPredictor.getHor()) >> imvShift) +
#if JVET_AA0070_RRIBC && !JVET_Z0131_IBC_BVD_BINARIZATION
           rribcFlipType == 1 ? 0 :
#endif           
           xGetExpGolombNumberOfBits(((y * (1 << m_iCostScale)) - m_mvPredictor.getVer()) >> imvShift);
  }

#if JVET_Z0131_IBC_BVD_BINARIZATION || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  // for block vector cost
  uint32_t    xGetExpGolombNumberOfBitsIBCH( int iVal )
  {
    CHECKD( iVal == std::numeric_limits<int>::min(), "Wrong value" );
    
    unsigned int temp = (iVal <= 0) ? -iVal : iVal;
    if (!temp) 
    {
      return m_cBvdBitCosts.bitsGt0FlagH[0];
    }
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && !JVET_Z0131_IBC_BVD_BINARIZATION
    else if (temp == 1)
    {
      return m_cBvdBitCosts.bitsGt0FlagH[1]
           + m_cBvdBitCosts.bitsGt1FlagH[0];
    }
#endif
    else
    {
      unsigned int order = BVD_CODING_GOLOMB_ORDER;
      unsigned int bins = 0;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && !JVET_Z0131_IBC_BVD_BINARIZATION
      temp -= 2;
#else
      temp -= 1;
#endif

      while (temp >= (1<<order))
      {
        temp -= (1<<order);
        order += 1;
        bins += 1;
      }
      CHECKD( bins >= BVD_IBC_MAX_PREFIX, "Prefix is too large" );
      return m_cBvdBitCosts.bitsGt0FlagH[1]
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && !JVET_Z0131_IBC_BVD_BINARIZATION
             + m_cBvdBitCosts.bitsGt1FlagH[1]
#endif
             + m_cBvdBitCosts.bitsH[bins] + (1<<SCALE_BITS);
    }
  }

  uint32_t    xGetExpGolombNumberOfBitsIBCV( int iVal )
  {
    CHECKD( iVal == std::numeric_limits<int>::min(), "Wrong value" );
    
    unsigned int temp = (iVal <= 0) ? -iVal : iVal;
    if (!temp) 
    {
      return m_cBvdBitCosts.bitsGt0FlagV[0];
    }
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && !JVET_Z0131_IBC_BVD_BINARIZATION
    else if (temp == 1)
    {
      return m_cBvdBitCosts.bitsGt0FlagV[1]
           + m_cBvdBitCosts.bitsGt1FlagV[0];
    }
#endif
    else
    {
      unsigned int order = BVD_CODING_GOLOMB_ORDER;
      unsigned int bins = 0;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && !JVET_Z0131_IBC_BVD_BINARIZATION
      temp -= 2;
#else
      temp -= 1;
#endif

      while (temp >= (1<<order))
      {
        temp -= (1<<order);
        order += 1;
        bins += 1;
      }
      CHECKD( bins >= BVD_IBC_MAX_PREFIX, "Prefix is too large" );
      return m_cBvdBitCosts.bitsGt0FlagV[1]
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && !JVET_Z0131_IBC_BVD_BINARIZATION
             + m_cBvdBitCosts.bitsGt1FlagV[1]
#endif
             + m_cBvdBitCosts.bitsV[bins] + (1<<SCALE_BITS);
    }
  }

#if !JVET_AA0070_RRIBC
  Distortion     getCostOfVectorWithPredictorIBC( const int x, const int y, const unsigned imvShift )  
  { 
    return Distortion( m_motionLambda * getBitsOfVectorWithPredictorIBC(x, y, imvShift )) >> SCALE_BITS; 
  }
  uint32_t           getBitsOfVectorWithPredictorIBC( const int x, const int y, const unsigned imvShift )  
  { 
    return xGetExpGolombNumberOfBitsIBCH(((x << m_iCostScale) - m_mvPredictor.getHor())>>imvShift) + xGetExpGolombNumberOfBitsIBCV(((y << m_iCostScale) - m_mvPredictor.getVer())>>imvShift); 
  }
#endif
#endif

#if JVET_AG0098_AMVP_WITH_SBTMVP
  Distortion     getAmvpSbTmvpCostOfVectorWithPredictor(const int amvpSbTmvpMvdOffset, const int numOffset)
  {
      return Distortion(m_motionLambda * getAmvpSbTmvpBitsOfVectorWithPredictor(amvpSbTmvpMvdOffset, numOffset));
  }
  const int m_estAmvpSbTmvpIdxBits[3][3] = { { 3, 0, 0 },
                                             { 4, 4, 0 },
                                             { 4, 5, 5 } };
  uint32_t       getAmvpSbTmvpBitsOfVectorWithPredictor(const int amvpSbTmvpMvdOffset, const int numOffset)
  {
      if (amvpSbTmvpMvdOffset < 0)
      {
          return 1;
      }
      else
      {
          return m_estAmvpSbTmvpIdxBits[numOffset - 1][amvpSbTmvpMvdOffset];
    }
  }
#endif

#if WCG_EXT
  void saveUnadjustedLambda();
  void initLumaLevelToWeightTable(int bitDepth);
  void initLumaLevelToWeightTableReshape();
  void updateReshapeLumaLevelToWeightTableChromaMD(std::vector<Pel> &ILUT);
  void restoreReshapeLumaLevelToWeightTable();
  void updateReshapeLumaLevelToWeightTable(SliceReshapeInfo &sliceReshape, Pel *wtTable, double cwt);

  void setReshapeInfo(uint32_t type, int lumaBD)
  {
    m_signalType = type;
    m_lumaBD     = lumaBD;
  }

  double               getWPSNRLumaLevelWeight(int val) { return m_lumaLevelToWeightPLUT[val]; }
  std::vector<double> &getLumaLevelWeightTable() { return m_lumaLevelToWeightPLUT; }
#endif

  void           lambdaAdjustColorTrans(bool forward, ComponentID compID, bool applyChromaScale = false,
                                        int *resScaleInv = nullptr);
  void           resetStore() { m_resetStore = true; }

private:

  static Distortion xGetSSE           ( const DistParam& pcDtParam );
  static Distortion xGetSSE4          ( const DistParam& pcDtParam );
  static Distortion xGetSSE8          ( const DistParam& pcDtParam );
  static Distortion xGetSSE16         ( const DistParam& pcDtParam );
  static Distortion xGetSSE32         ( const DistParam& pcDtParam );
  static Distortion xGetSSE64         ( const DistParam& pcDtParam );
  static Distortion xGetSSE16N        ( const DistParam& pcDtParam );

#if WCG_EXT
  Distortion getWeightedMSE(const int compIdx, const Pel org, const Pel cur, const uint32_t shift, const Pel orgLuma) const;
  Distortion xGetSSE_WTD       ( const DistParam& pcDtParam ) const;
  Distortion xGetSSE2_WTD      ( const DistParam& pcDtParam ) const;
  Distortion xGetSSE4_WTD      ( const DistParam& pcDtParam ) const;
  Distortion xGetSSE8_WTD      ( const DistParam& pcDtParam ) const;
  Distortion xGetSSE16_WTD     ( const DistParam& pcDtParam ) const;
  Distortion xGetSSE32_WTD     ( const DistParam& pcDtParam ) const;
  Distortion xGetSSE64_WTD     ( const DistParam& pcDtParam ) const;
  Distortion xGetSSE16N_WTD    ( const DistParam& pcDtParam ) const;
#endif

  static Distortion xGetSAD           ( const DistParam& pcDtParam );
  static Distortion xGetSAD4          ( const DistParam& pcDtParam );
  static Distortion xGetSAD8          ( const DistParam& pcDtParam );
  static Distortion xGetSAD16         ( const DistParam& pcDtParam );
  static Distortion xGetSAD32         ( const DistParam& pcDtParam );
  static Distortion xGetSAD64         ( const DistParam& pcDtParam );
  static Distortion xGetSAD16N        ( const DistParam& pcDtParam );

  static Distortion xGetSAD12         ( const DistParam& pcDtParam );
  static Distortion xGetSAD24         ( const DistParam& pcDtParam );
  static Distortion xGetSAD48         ( const DistParam& pcDtParam );

  static Distortion xGetSAD_full      ( const DistParam& pcDtParam );
  static Distortion xGetSADwMask      ( const DistParam& pcDtParam );

  static Distortion xGetMRSAD         ( const DistParam& pcDtParam );
  static Distortion xGetMRSAD4        ( const DistParam& pcDtParam );
  static Distortion xGetMRSAD8        ( const DistParam& pcDtParam );
  static Distortion xGetMRSAD16       ( const DistParam& pcDtParam );
  static Distortion xGetMRSAD32       ( const DistParam& pcDtParam );
  static Distortion xGetMRSAD64       ( const DistParam& pcDtParam );
  static Distortion xGetMRSAD16N      ( const DistParam& pcDtParam );
  static Distortion xGetMRSAD12       ( const DistParam& pcDtParam );
  static Distortion xGetMRSAD24       ( const DistParam& pcDtParam );
  static Distortion xGetMRSAD48       ( const DistParam& pcDtParam );
  static Distortion xGetMRHADs        ( const DistParam& pcDtParam );

  static Distortion xGetHADs          ( const DistParam& pcDtParam );
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
  static Distortion xCalcHADs1xN      ( const Pel* piOrg, const Pel* piCurr, ptrdiff_t iStrideOrg, ptrdiff_t iStrideCur, int iRows, int iCols);
#endif
  static Distortion xCalcHADs2x2(const Pel *piOrg, const Pel *piCurr, ptrdiff_t strideOrg, ptrdiff_t strideCur,
                                 int step);
  static Distortion xCalcHADs4x4(const Pel *piOrg, const Pel *piCurr, ptrdiff_t strideOrg, ptrdiff_t strideCur,
                                 int step);
  static Distortion xCalcHADs8x8(const Pel *piOrg, const Pel *piCurr, ptrdiff_t strideOrg, ptrdiff_t strideCur,
                                 int step);

  static Distortion xCalcHADs16x8(const Pel *piOrg, const Pel *piCur, ptrdiff_t strideOrg, ptrdiff_t strideCur);
  static Distortion xCalcHADs8x16(const Pel *piOrg, const Pel *piCur, ptrdiff_t strideOrg, ptrdiff_t strideCur);
  static Distortion xCalcHADs4x8(const Pel *piOrg, const Pel *piCur, ptrdiff_t strideOrg, ptrdiff_t strideCur);
  static Distortion xCalcHADs8x4(const Pel *piOrg, const Pel *piCur, ptrdiff_t strideOrg, ptrdiff_t strideCur);

#if ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
  template < bool trueAfalseL, bool mr >
  static Distortion xGetTMErrorFull(const DistParam& rcDtParam);
#endif

#ifdef TARGET_SIMD_X86
  template<X86_VEXT vext>
  static Distortion xGetSSE_SIMD    ( const DistParam& pcDtParam );
  template<int width, X86_VEXT vext> static Distortion xGetSSE_NxN_SIMD(const DistParam &pcDtParam);
#if RExt__HIGH_BIT_DEPTH_SUPPORT
  template<X86_VEXT vext>
  static Distortion xGetSSE_HBD_SIMD(const DistParam& pcDtParam);
#endif

  template<X86_VEXT vext>
  static Distortion xGetSAD_SIMD    ( const DistParam& pcDtParam );
  template<int width, X86_VEXT vext> static Distortion xGetSAD_NxN_SIMD(const DistParam &pcDtParam);
  template<X86_VEXT vext>
  static Distortion xGetSAD_IBD_SIMD( const DistParam& pcDtParam );
#if RExt__HIGH_BIT_DEPTH_SUPPORT
  template<X86_VEXT vext>
  static Distortion xGetHADs_HBD_SIMD(const DistParam& pcDtParam);
#else
  template<X86_VEXT vext>
  static Distortion xGetHADs_SIMD   ( const DistParam& pcDtParam );
#endif
#if INTER_LIC || ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
  template< X86_VEXT vext >
  static Distortion xGetMRSAD_SIMD(const DistParam &rcDtParam);
#endif
#if ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
  template < X86_VEXT vext, bool trueAfalseL, bool mr >
  static Distortion xGetTMErrorFull_SIMD(const DistParam& rcDtParam);
#endif
  template< X86_VEXT vext >
  static Distortion xGetSADwMask_SIMD( const DistParam& pcDtParam );
#if RExt__HIGH_BIT_DEPTH_SUPPORT
  template<X86_VEXT vext>
  static Distortion xGetSAD_HBD_SIMD(const DistParam& pcDtParam);

  template< X86_VEXT vext >
  static Distortion xGetSADwMask_HBD_SIMD(const DistParam& pcDtParam);
#endif
#endif

public:

#if WCG_EXT
  Distortion getDistPart(const CPelBuf &org, const CPelBuf &cur, int bitDepth, const ComponentID compID, DFuncWtd distFuncWtd,
                         const CPelBuf &orgLuma) const;
#endif
  Distortion getDistPart(const CPelBuf &org, const CPelBuf &cur, int bitDepth, const ComponentID compID,
                         DFunc distFunc) const;

  Distortion getDistPart(const CPelBuf &org, const CPelBuf &cur, const Pel *mask, int bitDepth,
                         const ComponentID compID, DFunc distFunc);
};// END CLASS DEFINITION RdCost

//! \}

#endif // __RDCOST__
