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
 *    and/or other materials provided with th
 e distribution.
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

/** \file     MotionInfo.h
    \brief    motion information handling classes (header)
    \todo     MvField seems to be better to be inherited from Mv
*/

#ifndef __MOTIONINFO__
#define __MOTIONINFO__

#include "CommonDef.h"
#include "Mv.h"

//! \ingroup CommonLib
//! \{

// ====================================================================================================================
// Type definition
// ====================================================================================================================
#if MULTI_HYP_PRED 
struct MultiHypPredictionData
{
  int      mvpIdx;
  int8_t   refList;
  int8_t   refIdx;
  int8_t   weightIdx;
  Mv       mv;
  Mv       mvd;
  int8_t   mrgIdx;
  bool     isMrg;
  int      imv;
#if INTER_LIC
  bool    licFlag;
#endif
};

typedef static_vector<MultiHypPredictionData, MULTI_HYP_PRED_MAX_CANDS> MultiHypVec;
#endif
#if GDR_ENABLED
enum MvpType
{
  MVP_LEFT,
  MVP_ABOVE,
  MVP_ABOVE_RIGHT,
  MVP_BELOW_LEFT,
  MVP_ABOVE_LEFT,

  MVP_BELOW_RIGHT,
  MVP_COMPOSITE,

  MVP_TMVP_C0,
  MVP_TMVP_C1,
  MVP_HMVP,
  MVP_ZERO,

  AFFINE_INHERIT,
  AFFINE_INHERIT_LB_RB,

  NUM_MVPTYPES
};
#endif

#if JVET_AI0183_MVP_EXTENSION
struct IntersectingMvData
{
  int8_t intersectingNr;
  int8_t intersectingRefIdx[INTERSECTING_MV_MAX_NR][2];
  Mv     intersectingMv[INTERSECTING_MV_MAX_NR][2];
};
#endif

/// parameters for AMVP
struct AMVPInfo
{
  Mv       mvCand[ AMVP_MAX_NUM_CANDS_MEM ];  ///< array of motion vector predictor candidates
  unsigned numCand{ 0 };                      ///< number of motion vector predictor candidates
#if GDR_ENABLED
  bool allCandSolidInAbove{ true };
  bool mvSolid[AMVP_MAX_NUM_CANDS_MEM]{ true };
  bool mvValid[AMVP_MAX_NUM_CANDS_MEM]{ true };

  Position mvPos[AMVP_MAX_NUM_CANDS_MEM];
  MvpType  mvType[AMVP_MAX_NUM_CANDS_MEM]{ MVP_ZERO };
#endif

#if AMVP_MERGE_MODE
  void convToAmvpMerge()
  {
    if (numCand > 1)
    {
      copyMvpCand(2, *this, 1);
    }
    copyMvpCand(1, *this, 0);
    ++numCand;
  }
  void convFromAmvpMerge()
  {
    --numCand;
    if (numCand > 1)
    {
      copyMvpCand(1, *this, 2);
    }
  }
#endif

#if defined(TOOLS)
  unsigned maxSimilarityThreshold{ 0 };   // note: 0 to turn off the feature 
  inline void init()
  {
    numCand = 0;
    maxSimilarityThreshold = 0;
#if GDR_ENABLED
    allCandSolidInAbove = true;
#endif
  }

  inline void copyMvpCand(int dstCandIdx, const AMVPInfo& src, int srcCandIdx)
  {
    mvCand [dstCandIdx] = src.mvCand [srcCandIdx];
#if GDR_ENABLED
    mvSolid[dstCandIdx] = src.mvSolid[srcCandIdx];
    mvValid[dstCandIdx] = src.mvValid[srcCandIdx];
    mvPos  [dstCandIdx] = src.mvPos  [srcCandIdx];
    mvType [dstCandIdx] = src.mvType [srcCandIdx];
#endif
  }

  inline bool hasSimilarmMvp(int mvpIdx, int numCand, int th = 1)
  {
    if (th == 1)
    {
      for (int i = numCand - 1; i >= 0 ; i--)
      {
        if (mvCand[i] == mvCand[mvpIdx])
        {
          return true;
        }
      }
    }
    else if (th > 1)
    {
      for (int i = numCand - 1; i >= 0; i--)
      {
        if (mvCand[i].isSimilarMv(mvCand[mvpIdx], (uint32_t)th))
        {
          return true;
        }
      }
    }
    return false;
  }

  inline bool pushBack(const AMVPInfo& src, int srcCandIdx)
  {
    mvCand[numCand] = src.mvCand[srcCandIdx];
    if (!hasSimilarmMvp(numCand, numCand, maxSimilarityThreshold))
    {
      copyMvpCand(numCand, src, srcCandIdx);
      ++numCand;
      return true;
    }
    return false;
  }

  inline bool pushBack(const Mv& mv)
  {
    mvCand[numCand] = mv;
    if (!hasSimilarmMvp(numCand, numCand, maxSimilarityThreshold))
    {
      ++numCand;
      return true;
    }
    return false;
  }
#endif

};

struct AffineAMVPInfo
{
  Mv       mvCandLT[ AMVP_MAX_NUM_CANDS_MEM ];  ///< array of affine motion vector predictor candidates for left-top corner
  Mv       mvCandRT[ AMVP_MAX_NUM_CANDS_MEM ];  ///< array of affine motion vector predictor candidates for right-top corner
  Mv       mvCandLB[ AMVP_MAX_NUM_CANDS_MEM ];  ///< array of affine motion vector predictor candidates for left-bottom corner
  unsigned numCand{ 0 };                  ///< number of motion vector predictor candidates
#if GDR_ENABLED
  bool allCandSolidInAbove{ true };

  bool     mvSolidLT[AMVP_MAX_NUM_CANDS_MEM];
  bool     mvSolidRT[AMVP_MAX_NUM_CANDS_MEM];
  bool     mvSolidLB[AMVP_MAX_NUM_CANDS_MEM];

  bool     mvValidLT[AMVP_MAX_NUM_CANDS_MEM];
  bool     mvValidRT[AMVP_MAX_NUM_CANDS_MEM];
  bool     mvValidLB[AMVP_MAX_NUM_CANDS_MEM];

  MvpType  mvTypeLT[AMVP_MAX_NUM_CANDS_MEM];
  MvpType  mvTypeRT[AMVP_MAX_NUM_CANDS_MEM];
  MvpType  mvTypeLB[AMVP_MAX_NUM_CANDS_MEM];

  Position mvPosLT[AMVP_MAX_NUM_CANDS_MEM];
  Position mvPosRT[AMVP_MAX_NUM_CANDS_MEM];
  Position mvPosLB[AMVP_MAX_NUM_CANDS_MEM];
#endif

#if defined(TOOLS)
  inline void init()
  {
    numCand = 0;
#if GDR_ENABLED
    allCandSolidInAbove = true;
#endif
  }

  inline void copyMvpCand(int dstCandIdx, AffineAMVPInfo& src, int srcCandIdx)
  {
    mvCandLT [dstCandIdx] = src.mvCandLT [srcCandIdx];
    mvCandRT [dstCandIdx] = src.mvCandRT [srcCandIdx];
    mvCandLB [dstCandIdx] = src.mvCandLB [srcCandIdx];
#if GDR_ENABLED
    mvSolidLT[dstCandIdx] = src.mvSolidLT[srcCandIdx];
    mvSolidRT[dstCandIdx] = src.mvSolidRT[srcCandIdx];
    mvSolidLB[dstCandIdx] = src.mvSolidLB[srcCandIdx];
    mvValidLT[dstCandIdx] = src.mvValidLT[srcCandIdx];
    mvValidRT[dstCandIdx] = src.mvValidRT[srcCandIdx];
    mvValidLB[dstCandIdx] = src.mvValidLB[srcCandIdx];
    mvPosLT  [dstCandIdx] = src.mvPosLT  [srcCandIdx];
    mvPosRT  [dstCandIdx] = src.mvPosRT  [srcCandIdx];
    mvPosLB  [dstCandIdx] = src.mvPosLB  [srcCandIdx];
    mvTypeLT [dstCandIdx] = src.mvTypeLT [srcCandIdx];
    mvTypeRT [dstCandIdx] = src.mvTypeRT [srcCandIdx];
    mvTypeLB [dstCandIdx] = src.mvTypeLB [srcCandIdx];
#endif
  }
#endif
};


#if AFFINE_MERGE_CAND_EXT || AFFINE_DMVR
struct RMVFInfo
{
  Mv mvp;
  Position pos;
  int8_t refIdx;
  RMVFInfo() : mvp(Mv(0, 0)), pos(Position(0, 0)), refIdx(-1) {};
  RMVFInfo(Mv const cMv, Position const cPos, int8_t const cIdx) : mvp(cMv), pos(cPos), refIdx(cIdx) {};
};
#endif

// ====================================================================================================================
// Class definition
// ====================================================================================================================

/// class for motion vector with reference index
struct MvField
{
  Mv     mv;
  int8_t refIdx;

  MvField()                                    :            refIdx( NOT_VALID ) {}
  MvField(Mv const &cMv, const int _refIdx) : mv(cMv), refIdx(_refIdx) {}

  void setMvField(Mv const &cMv, const int _refIdx)
  {
    CHECK(_refIdx == -1 && cMv != Mv(0, 0), "Must not happen.");
    mv     = cMv;
    refIdx = _refIdx;
  }

  bool operator==( const MvField& other ) const
  {
    CHECK( refIdx == -1 && mv != Mv(0,0), "Error in operator== of MvField." );
    CHECK( other.refIdx == -1 && other.mv != Mv(0,0), "Error in operator== of MvField." );
    return refIdx == other.refIdx && mv == other.mv;
  }
  bool operator!=( const MvField& other ) const
  {
    CHECK( refIdx == -1 && mv != Mv(0,0), "Error in operator!= of MvField." );
    CHECK( other.refIdx == -1 && other.mv != Mv(0,0), "Error in operator!= of MvField." );
    return refIdx != other.refIdx || mv != other.mv;
  }
};

struct MotionInfo
{
  bool     isInter;
  bool     isIBCmot;
  char     interDir;
  bool     useAltHpelIf;
  uint16_t sliceIdx;
  Mv       mv[NUM_REF_PIC_LIST_01];
#if MULTI_PASS_DMVR && !REFINED_MV_PROPAGATION
  Mv       dmvrDeltaMvL0;
#endif
  int8_t   refIdx[NUM_REF_PIC_LIST_01];
  uint8_t  bcwIdx;
#if MULTI_HYP_PRED  
  MultiHypVec addHypData;
#endif
#if INTER_LIC
  bool     usesLIC;
#endif
#if JVET_AC0112_IBC_LIC
  bool     useIbcLic;
#endif
#if JVET_AA0070_RRIBC
  int  rribcFlipType;
  Position centerPos;
#endif
#if GPM_EXTENSION
  int8_t     gpmPartIdx;
#endif
#if ENABLE_OBMC
  bool isSCC;
  bool isRefSCC;
  bool isRefRefSCC;
#endif
  Mv       bv;
#if GDR_ENABLED
  bool      sourceClean;  // source Position is clean/dirty
  Position  sourcePos;    // source Position of Mv
#endif
  MotionInfo()
    : isInter(false)
    , isIBCmot(false)
    , interDir(0)
    , useAltHpelIf(false)
    , sliceIdx(0)
    , refIdx{ NOT_VALID, NOT_VALID }
    , bcwIdx(0)
#if INTER_LIC
    , usesLIC(false)
#endif

#if GPM_EXTENSION
    , gpmPartIdx(-1)
#endif
#if ENABLE_OBMC
    , isSCC(false)
    ,isRefSCC(false)
    ,isRefRefSCC(false)
#endif 
  {
  }
  // ensure that MotionInfo(0) produces '\x000....' bit pattern - needed to work with AreaBuf - don't use this constructor for anything else
  MotionInfo(int i)
    :isInter(i != 0), isIBCmot(false), interDir(0), useAltHpelIf(false), sliceIdx(0), refIdx{ 0, 0 }, bcwIdx(0)
#if INTER_LIC
    , usesLIC(false)
#endif
#if GPM_EXTENSION
    , gpmPartIdx(-1)
#endif
#if ENABLE_OBMC
    ,isSCC(false)
    ,isRefSCC(false)
    ,isRefRefSCC(false)
#endif 
  {
    CHECKD(i != 0, "The argument for this constructor has to be '0'");
  }

  bool operator==( const MotionInfo& mi ) const
  {
    if( isInter != mi.isInter  ) return false;
    if (isIBCmot != mi.isIBCmot) return false;
    if( isInter )
    {
      if( sliceIdx != mi.sliceIdx ) return false;
      if( interDir != mi.interDir ) return false;

      if( interDir != 2 )
      {
        if( refIdx[0] != mi.refIdx[0] ) return false;
        if( mv[0]     != mi.mv[0]     ) return false;
      }

      if( interDir != 1 )
      {
        if( refIdx[1] != mi.refIdx[1] ) return false;
        if( mv[1]     != mi.mv[1]     ) return false;
      }
    }

    return true;
  }

  bool operator!=( const MotionInfo& mi ) const
  {
    return !( *this == mi );
  }
};
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
struct RefineTmvpSbTmvpParams
{
  bool     refineTmvpValid;
  int16_t  refineTmvpCol;
  int16_t  refineTmvpSubIdx;
  int16_t  refineTmvpFixRefIdx;
  int16_t  refineTmvpSbTmvpType;
  bool     refineTmvpIsRefined;
};
struct RefineTmvpSbTmvpSubParams
{
  RefPicList         refineTmvpSubRefList[NUM_REF_PIC_LIST_01];
  int16_t            refineTmvpSubPosition[NUM_REF_PIC_LIST_01][2];
  int16_t            refineTmvpSubTargetRefIdx[NUM_REF_PIC_LIST_01];
  RefPicList         refineTmvpSubColRefPicList[NUM_REF_PIC_LIST_01];
  int16_t            refineTmvpSubColRefPOC[NUM_REF_PIC_LIST_01];
  const MotionInfo*  refineTmvpSubMi[NUM_REF_PIC_LIST_01];
};
struct RefineTmvpTmvpFirstPassParams
{
  bool                refineTmvpNeedDoRefine;
  RefPicList          refineTmvpColRefPicList;
  int16_t             refineTmvpColRefPOC;
  const MotionInfo*   refineTmvpMiPtr;
  Position            refineTmvpPos;
  RefPicList          refineTmvpRefList;
  int16_t             refineTmvpRefIdx;
  int16_t             refineTmvpCol;
  bool                refineTmvpSbFlag;
  int16_t             refineTmvpTargetRefIdx;
};
struct RefineTmvpCtxModellingParams
{
  RefPicList  refineTmvpRefList[NUM_MERGE_CANDS << 1];
  bool        refineTmvpSbFlag[NUM_MERGE_CANDS << 1];
  int16_t     refineTmvpPosition[NUM_MERGE_CANDS << 1][2];
  int16_t     refineTmvpRefIdx[NUM_MERGE_CANDS << 1];
  int16_t     refineTmvpTargetRefIdx[NUM_MERGE_CANDS << 1];
  int16_t     refineTmvpCol[NUM_MERGE_CANDS << 1];
  RefPicList  refineTmvpColRefPicList[NUM_MERGE_CANDS << 1];
  int16_t     refineTmvpColRefPOC[NUM_MERGE_CANDS << 1];
  const MotionInfo* refineTmvpMiPtr[NUM_MERGE_CANDS << 1];
};
#endif

class BcwMotionParam
{
  RefSetArray<bool>       m_readOnly;
  RefSetArray<Mv>         m_mv;
  RefSetArray<Distortion> m_dist;

#if GDR_ENABLED
  RefSetArray<bool> m_mvSolid;
#endif

  EnumArray<RefSetArray<bool>, AffineModel>       m_readOnlyAffine;
  EnumArray<RefSetArray<Mv[3]>, AffineModel>      m_mvAffine;
  EnumArray<RefSetArray<Distortion>, AffineModel> m_distAffine;
  EnumArray<RefSetArray<int>, AffineModel>        m_mvpIdx;

#if GDR_ENABLED
  EnumArray<RefSetArray<bool[3]>, AffineModel> m_mvAffineSolid;
#endif

public:

  void reset()
  {
    Mv* pMv = &(m_mv[0][0]);
    for (int ui = 0; ui < NUM_REF_PIC_LIST_01 * MAX_NUM_REF; ++ui, ++pMv)
    {
      pMv->set(std::numeric_limits<int16_t>::max(), std::numeric_limits<int16_t>::max());
    }

    Mv *pAffineMv = &(m_mvAffine[AffineModel::_4_PARAMS][0][0][0]);
    for (int ui = 0; ui < 2 * NUM_REF_PIC_LIST_01 * MAX_NUM_REF * 3; ++ui, ++pAffineMv)
    {
      pAffineMv->set(0, 0);
    }

    std::fill_n(m_readOnly[0], sizeof(m_readOnly) / sizeof(bool), false);
    std::fill_n(m_dist[0], sizeof(m_dist) / sizeof(Distortion), MAX_UINT64);
    std::fill_n(m_readOnlyAffine[AffineModel::_4_PARAMS][0], sizeof(m_readOnlyAffine) / sizeof(bool), false);
    std::fill_n(m_distAffine[AffineModel::_4_PARAMS][0], sizeof(m_distAffine) / sizeof(Distortion), MAX_UINT64);
    std::fill_n(m_mvpIdx[AffineModel::_4_PARAMS][0], sizeof(m_mvpIdx) / sizeof(int), 0);

#if GDR_ENABLED
    std::fill_n(m_mvSolid[0], sizeof(m_mvSolid) / sizeof(bool), false);
    std::fill_n(m_mvAffineSolid[AffineModel::_4_PARAMS][0][0], sizeof(m_mvAffineSolid) / sizeof(bool), false);
#endif
  }

  void setReadMode(bool b, uint32_t refList, uint32_t refIdx) { m_readOnly[refList][refIdx] = b; }
  bool isReadMode(uint32_t refList, uint32_t refIdx) { return m_readOnly[refList][refIdx]; }

  void setReadModeAffine(bool b, uint32_t refList, uint32_t refIdx, AffineModel am)
  {
    m_readOnlyAffine[am][refList][refIdx] = b;
  }
  bool isReadModeAffine(uint32_t refList, uint32_t refIdx, AffineModel am)
  {
    return m_readOnlyAffine[am][refList][refIdx];
  }

  Mv &getMv(uint32_t refList, uint32_t refIdx) { return m_mv[refList][refIdx]; }

  void copyFrom(Mv &rcMv, Distortion dist, uint32_t refList, uint32_t refIdx)
  {
    m_mv[refList][refIdx]   = rcMv;
    m_dist[refList][refIdx] = dist;
  }

#if GDR_ENABLED
  void copyFrom(Mv &rcMv, bool &rcMvSolid, Distortion dist, uint32_t refList, uint32_t refIdx)
  {
    m_mv[refList][refIdx]      = rcMv;
    m_dist[refList][refIdx]    = dist;
    m_mvSolid[refList][refIdx] = rcMvSolid;
  }
#endif

  void copyTo(Mv &rcMv, Distortion &dist, uint32_t refList, uint32_t refIdx)
  {
    rcMv = m_mv[refList][refIdx];
    dist = m_dist[refList][refIdx];
  }

#if GDR_ENABLED
  void copyTo(Mv &rcMv, bool &rcMvSolid, Distortion &dist, uint32_t refList, uint32_t refIdx)
  {
    rcMv      = m_mv[refList][refIdx];
    dist      = m_dist[refList][refIdx];
    rcMvSolid = m_mvSolid[refList][refIdx];
  }
#endif

  void copyAffineMvFrom(Mv (&racAffineMvs)[3], Distortion dist, uint32_t refList, uint32_t refIdx, AffineModel am,
                        const int mvpIdx)
  {
    memcpy(m_mvAffine[am][refList][refIdx], racAffineMvs, 3 * sizeof(Mv));
    m_distAffine[am][refList][refIdx] = dist;
    m_mvpIdx[am][refList][refIdx]     = mvpIdx;
  }

  void copyAffineMvTo(Mv acAffineMvs[3], Distortion &dist, uint32_t refList, uint32_t refIdx, AffineModel am,
                      int &mvpIdx)
  {
    memcpy(acAffineMvs, m_mvAffine[am][refList][refIdx], 3 * sizeof(Mv));
    dist   = m_distAffine[am][refList][refIdx];
    mvpIdx = m_mvpIdx[am][refList][refIdx];
  }

#if GDR_ENABLED
  void copyAffineMvFrom(Mv (&racAffineMvs)[3], bool (&racAffineMvsSolid)[3], Distortion dist, uint32_t refList,
                        uint32_t refIdx, AffineModel am, const int mvpIdx)
  {
    memcpy(m_mvAffine[am][refList][refIdx], racAffineMvs, 3 * sizeof(Mv));
    memcpy(m_mvAffineSolid[am][refList][refIdx], racAffineMvsSolid, 3 * sizeof(bool));
    m_distAffine[am][refList][refIdx] = dist;
    m_mvpIdx[am][refList][refIdx]     = mvpIdx;
  }
#endif

#if GDR_ENABLED
  void copyAffineMvTo(Mv acAffineMvs[3], bool acAffineMvsSolid[3], Distortion &dist, uint32_t refList, uint32_t refIdx,
                      AffineModel am, int &mvpIdx)
  {
    memcpy(acAffineMvs, m_mvAffine[am][refList][refIdx], 3 * sizeof(Mv));
    memcpy(acAffineMvsSolid, m_mvAffineSolid[am][refList][refIdx], 3 * sizeof(bool));
    dist   = m_distAffine[am][refList][refIdx];
    mvpIdx = m_mvpIdx[am][refList][refIdx];
  }
#endif
};

#if AFFINE_MERGE_CAND_EXT
struct AffineMotionInfo
{
  union
  {
    uint64_t oneSetAffineParametersPattern;
    short    oneSetAffineParameters[4];
  };
  AffineMotionInfo(uint64_t p) { oneSetAffineParametersPattern = p; };
  AffineMotionInfo() { oneSetAffineParametersPattern = 0; };

  bool operator==(const AffineMotionInfo& motInfo)
  {
    return oneSetAffineParametersPattern == motInfo.oneSetAffineParametersPattern;
  }
};

struct AffineInheritInfo
{
  Position basePos;
  MvField  baseMV[2];

  union
  {
    uint64_t oneSetAffineParametersPattern0;
    short    oneSetAffineParameters0[4];
  };
  union
  {
    uint64_t oneSetAffineParametersPattern1;
    short    oneSetAffineParameters1[4];
  };
  AffineInheritInfo() { baseMV[0].refIdx = baseMV[1].refIdx = -1; };

  bool operator==(const AffineInheritInfo& motInfo)
  {
    if (baseMV[0].refIdx != motInfo.baseMV[0].refIdx)
    {
      return false;
    }
    if (baseMV[1].refIdx != motInfo.baseMV[1].refIdx)
    {
      return false;
    }
    if (baseMV[0].refIdx != -1 && oneSetAffineParametersPattern0 != motInfo.oneSetAffineParametersPattern0)
    {
      return false;
    }
    if (baseMV[1].refIdx != -1 && oneSetAffineParametersPattern1 != motInfo.oneSetAffineParametersPattern1)
    {
      return false;
    }
    return true;
  }
};
#endif

struct LutMotionCand
{
  static_vector<MotionInfo, MAX_NUM_HMVP_CANDS> lut;
#if IBC_ARMC_TM
  static_vector<MotionInfo, MAX_NUM_HMVP_IBC_CANDS> lutIbc;
#else
  static_vector<MotionInfo, MAX_NUM_HMVP_CANDS> lutIbc;
#endif

#if AFFINE_MERGE_CAND_EXT
  static_vector<AffineMotionInfo, MAX_NUM_AFF_HMVP_CANDS>          lutAff[2 * MAX_NUM_AFFHMVP_ENTRIES_ONELIST];
  static_vector<AffineInheritInfo, MAX_NUM_AFF_INHERIT_HMVP_CANDS> lutAffInherit;
#endif
};
#endif // __MOTIONINFO__
