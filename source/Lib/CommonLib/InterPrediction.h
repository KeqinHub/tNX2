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

/** \file     InterPrediction.h
    \brief    inter prediction class (header)
*/

#ifndef __INTERPREDICTION__
#define __INTERPREDICTION__


// Include files
#include "InterpolationFilter.h"
#include "WeightPrediction.h"
#if GPM_EXTENSION || JVET_AJ0249_NEURAL_NETWORK_BASED || INTER_CCCM || JVET_AC0112_IBC_GPM
#include "IntraPrediction.h"
#endif

#include "Buffer.h"
#include "Unit.h"
#include "Picture.h"

#include "RdCost.h"
#if GPM_EXTENSION || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
#include "IntraPrediction.h"
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
class IntraPrediction;
#endif
#endif
// forward declaration
class Mv;
#if INTER_LIC || ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
class Reshape;
#endif
#if ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
namespace InterTM
{
  enum class DeriveMvOption // note: must be exact power-of-2 numbers
  {
    DEFAULT         = 0,
    NO_BI2UNI       = 1,
  };

  template <int tplSize, int sr> class TplMatchingCtrl;
}
#endif

//! \ingroup CommonLib
//! \{

#if AFFINE_DMVR
struct BMSubBlkInfo : Area
{
  uint32_t m_bmCost;
  Mv       m_mv[2];
  Mv       m_mvRefine[2];
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  Mv       m_mvRefineL0[2];
  Mv       m_mvRefineL1[2];
#endif
  PosType  m_cXInPU; // x coordinate of center relative to PU's top left sample
  PosType  m_cYInPU; // y coordinate of center relative to PU's top left sample
};
#endif

// ====================================================================================================================
// Class definition
// ====================================================================================================================

class MergeCtx
{
public:
#if SKIP_ZERO_PAD_CAND || ADAPT_DMVR
  MergeCtx() : numValidMergeCand(0), numCandToTestEnc(0), hasMergedCandList(false) {}
#else
  MergeCtx() : numValidMergeCand(0), hasMergedCandList(false){}
#endif
  ~MergeCtx() {}
public:
#if IBC_ARMC_TM
  MvField mvFieldNeighbours[NUM_MERGE_CANDS][2];
#if GDR_ENABLED
  // note : check if source of mv and mv itself is valid
  bool     mvSolid[NUM_MERGE_CANDS][2];
  bool     mvValid[NUM_MERGE_CANDS][2];
  Position mvPos[NUM_MERGE_CANDS][2];
  MvpType  mvType[NUM_MERGE_CANDS][2];
#endif
  uint8_t       bcwIdx[NUM_MERGE_CANDS];
#if INTER_LIC
  bool          licFlags[NUM_MERGE_CANDS];
#if JVET_AG0276_NLIC
  bool          altLMFlag[NUM_MERGE_CANDS];
  AltLMInterUnit altLMParaNeighbours[NUM_MERGE_CANDS];
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  bool          licInheritPara[NUM_MERGE_CANDS];
  int           licScale[NUM_MERGE_CANDS][2][3];
  int           licOffset[NUM_MERGE_CANDS][2][3];
#endif
#endif
#if JVET_AC0112_IBC_LIC
  bool          ibcLicFlags[NUM_MERGE_CANDS];
#endif
#if JVET_AA0070_RRIBC
  int           rribcFlipTypes[NUM_MERGE_CANDS];
#endif
  unsigned char interDirNeighbours[ NUM_MERGE_CANDS      ];
#if MULTI_HYP_PRED
  MultiHypVec   addHypNeighbours[NUM_MERGE_CANDS];
#endif
#if CMVP
  int           candtype[NUM_MERGE_CANDS];
#endif
#else
  MvField mvFieldNeighbours[MRG_MAX_NUM_CANDS][2];
#if GDR_ENABLED
  // note : check if source of mv and mv itself is valid
  bool     mvSolid[MRG_MAX_NUM_CANDS][2];
  bool     mvValid[MRG_MAX_NUM_CANDS][2];
  Position mvPos[MRG_MAX_NUM_CANDS][2];
  MvpType  mvType[MRG_MAX_NUM_CANDS][2];
#endif
  uint8_t       bcwIdx[MRG_MAX_NUM_CANDS];
#if INTER_LIC
  bool          licFlags[MRG_MAX_NUM_CANDS];
#if JVET_AG0276_NLIC
  bool          altLMFlag[MRG_MAX_NUM_CANDS];
  AltLMInterUnit altLMParaNeighbours[MRG_MAX_NUM_CANDS];
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  bool          licInheritPara[MRG_MAX_NUM_CANDS];
  int16_t       licScale[MRG_MAX_NUM_CANDS][2][3];
  int16_t       licOffset[MRG_MAX_NUM_CANDS][2][3];
#endif
#endif
#if JVET_AC0112_IBC_LIC
  bool          ibcLicFlags       [ MRG_MAX_NUM_CANDS      ];
#endif
#if JVET_AA0070_RRIBC
  int rribcFlipTypes[MRG_MAX_NUM_CANDS];
#endif
  unsigned char interDirNeighbours[ MRG_MAX_NUM_CANDS      ];
#if MULTI_HYP_PRED
  MultiHypVec   addHypNeighbours[MRG_MAX_NUM_CANDS];
#endif
#endif

  int           numValidMergeCand;
#if SKIP_ZERO_PAD_CAND || ADAPT_DMVR
  int           numCandToTestEnc;
#endif
  bool          hasMergedCandList;

  MotionBuf     subPuMvpMiBuf;
#if JVET_AL0160_SBSMVP
  MotionBuf     subSpatialPuMvpMiBuf[NUM_SUB_SMVP];
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
  RefineTmvpCtxModellingParams refineTmvpParams;
  void copyRefineTmvpCtxModellingParams(MergeCtx &orgMergeCtx, uint32_t srcMrgIdxL0, uint32_t srcMrgIdxL1, uint32_t dstMrgIdxL0, uint32_t dstMrgIdxL1);
#endif
  MvField       mmvdBaseMv[MmvdIdx::BASE_MV_NUM][2];
#if GDR_ENABLED
  bool mmvdSolid[MmvdIdx::BASE_MV_NUM][2];
  bool mmvdValid[MmvdIdx::BASE_MV_NUM][2];
#endif
  void          setMmvdMergeCandiInfo(PredictionUnit &pu, MmvdIdx candIdx);
  void          getMmvdDeltaMv(const Slice& slice, const MmvdIdx candIdx, Mv deltaMv[NUM_REF_PIC_LIST_01]) const;
  bool          mmvdUseAltHpelIf[MmvdIdx::BASE_MV_NUM];
#if JVET_AA0061_IBC_MBVD
  MvField ibcMbvdBaseBv[IBC_MBVD_BASE_NUM][2];
  bool setIbcMbvdMergeCandiInfo(PredictionUnit& pu, int candIdx, int candIdxMaped = -1
#if JVET_AE0169_BIPREDICTIVE_IBC
                              , int candIdx1 = -1, int candIdxMaped1 = -1
#endif
  );
#endif
#if IBC_ARMC_TM
  bool          useAltHpelIf      [ NUM_MERGE_CANDS ];
#else
  bool          useAltHpelIf      [ MRG_MAX_NUM_CANDS ];
#endif
  void setMergeInfo(PredictionUnit& pu, int candIdx) const;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  template <typename MergeCtxType> static void setLICParamToPu(const MergeCtxType& src, PredictionUnit& pu, int candIdx, bool hasLIC);
  template <typename MergeCtxType> static void loadLICParamFromPu(MergeCtxType& dst, const PredictionUnit* pu, int candIdx, bool allowAltModel, bool hasLIC);
  template <typename MergeCtxType> static void loadLICParamFromMotInfo(MergeCtxType& dst, const MotionInfo*     mi, int candIdx, bool allowAltModel, bool hasLIC);
  template <typename MergeCtxType> static void copyLICParamFromCtx(MergeCtxType& dst, int candIdxDst, const MergeCtxType& src, int candIdxSrc);
  template <typename MergeCtxType> static void setDefaultLICParamToCtx(MergeCtxType& dst, int candIdx);
  template <typename MergeCtxType> static void setInheritAndLICFlags(MergeCtxType& dst, int candIdx);
#if JVET_AG0276_NLIC
  template <typename MergeCtxType> static void setLICParamUsingAltLM(MergeCtxType& dst, int candIdx);
#endif

  void setLICParamToPu(PredictionUnit& pu, int candIdx, bool hasLIC);
  void setLICParamToPu(PredictionUnit& pu, int candIdx, bool hasLIC) const;
  void loadLICParamFromPu(const PredictionUnit* pu, int candIdx, bool allowAltModel, bool hasLIC);
  void loadLICParamFromMotInfo(const MotionInfo*     mi, int candIdx, bool allowAltModel, bool hasLIC);
  void copyLICParamFromCtx(int candIdx, const MergeCtx& src, int candIdxSrc);
  void setDefaultLICParamToCtx(int candIdx);
  void setInheritAndLICFlags(int candIdx);
#if JVET_AG0276_NLIC
  void setLICParamUsingAltLM(int candIdx);
#endif
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
  void setIbcL1Info(PredictionUnit& pu, int candIdx);
#endif
#if NON_ADJACENT_MRG_CAND || ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS || MULTI_PASS_DMVR || GPM_EXTENSION || (IBC_ARMC_TM || IBC_LIST_MODIFY) || GPM_EXTENSION
  bool xCheckSimilarMotion(int mergeCandIndex, uint32_t mvdSimilarityThresh = 1, int compareNum = -1) const;
#endif
#if IBC_LIST_MODIFY
  bool xCheckSimilarIbcMotion(int mergeCandIndex, uint32_t mvdSimilarityThresh = 1, int compareNum = -1) const;
#endif
#if INTER_LIC || defined(TOOLS)
  void initMrgCand(int cnt);
  void clearAll(int num);
#endif
#if INTER_LIC
  void swapLICFlag(int num = NOT_VALID);
#endif

#if defined(TOOLS)
  template <bool isIBC = false> void copyMrgCand(int dstCandIdx, MergeCtx& srcCtx, int srcCandIdx);
#endif
#if GPM_EXTENSION
  void setGeoMmvdMergeInfo(PredictionUnit& pu, int mergeIdx, int mmvdIdx) const;
#endif
};

class AffineMergeCtx
{
public:
  AffineMergeCtx() : numValidMergeCand(0)
#if SKIP_ZERO_PAD_CAND
                   , numCandToTestEnc(0)
#endif
  {
    for (int i = 0; i < AFFINE_MRG_MAX_NUM_CANDS; i++)
    {
      affineType[i] = AffineModel::_4_PARAMS;
#if ENABLE_OBMC
      obmcFlags[i] = true;
#endif
    }
#if GPM_EXTENSION
    m_indexOffset = 0;
#endif
  }
  ~AffineMergeCtx() {}
public:
  std::array<MvField[2], AFFINE_MAX_NUM_CP> mvFieldNeighbours[AFFINE_MRG_MAX_NUM_CANDS];
#if GDR_ENABLED
  std::array<bool[2], AFFINE_MAX_NUM_CP> mvSolid[AFFINE_MRG_MAX_NUM_CANDS];
  std::array<bool[2], AFFINE_MAX_NUM_CP> mvValid[AFFINE_MRG_MAX_NUM_CANDS];

  bool isSolid(const int idx, const int l)
  {
    bool solid = true;
    for (auto &c: mvSolid[idx])
    {
      solid &= c[l];
    }
    return solid;
  }

  bool isValid(const int idx, const int l)
  {
    bool valid = true;
    for (auto &c: mvValid[idx])
    {
      valid &= c[l];
    }
    return valid;
  }
#endif
#if JVET_AL0160_SBSMVP
  int colIdx[AFFINE_MRG_MAX_NUM_CANDS];
  bool xCheckSimilarSbTMVP(PredictionUnit pu, int mergeCandIndex, uint32_t mvdSimilarityThresh = 1) const;
#endif
#if GPM_EXTENSION || AFFINE_DMVR 
  bool xCheckSimilarMotion(int mergeCandIndex, uint32_t mvdSimilarityThresh = 1) const;
  void setAffMergeInfo(PredictionUnit& pu, int candIdx) const;
  int  m_indexOffset;
#endif
#if JVET_AG0276_NLIC
  bool xCheckSimilarMotionNLic(int mergeCandIndex, uint32_t mvdSimilarityThresh = 1, bool isAltLM = false) const;
#endif
  unsigned char interDirNeighbours[AFFINE_MRG_MAX_NUM_CANDS];
  AffineModel   affineType[AFFINE_MRG_MAX_NUM_CANDS];
  uint8_t       bcwIdx[AFFINE_MRG_MAX_NUM_CANDS];
#if INTER_LIC
  bool licFlags[AFFINE_MRG_MAX_NUM_CANDS];
#if JVET_AG0276_NLIC
  bool           altLMFlag[AFFINE_MRG_MAX_NUM_CANDS];
  AltLMInterUnit altLMParaNeighbours[AFFINE_MRG_MAX_NUM_CANDS];
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  bool    licInheritPara[AFFINE_MRG_MAX_NUM_CANDS];
  int     licScale[AFFINE_MRG_MAX_NUM_CANDS][2][3];
  int     licOffset[AFFINE_MRG_MAX_NUM_CANDS][2][3];
#endif
#endif
  int           numValidMergeCand;
#if SKIP_ZERO_PAD_CAND
  int           numCandToTestEnc;
#endif
  int           maxNumMergeCand;

  MergeCtx     *mrgCtx;
  MergeType     mergeType[AFFINE_MRG_MAX_NUM_CANDS];
#if ENABLE_OBMC
  bool obmcFlags[AFFINE_MRG_MAX_NUM_CANDS];
#endif
#if INTER_LIC
  void swapLICFlag(int num = NOT_VALID);
#endif
#if defined(TOOLS)
  void initAffMrgCand(int candIdx);
  void copyAffMrgCand(int dstCandIdx, AffineMergeCtx& srcCtx, int srcCandIdx);
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  void setLICParamToPu(PredictionUnit &pu, int candIdx, bool hasLIC);
  void setLICParamToPu(PredictionUnit &pu, int candIdx, bool hasLIC) const;
  void loadLICParamFromPu(const PredictionUnit *pu, int candIdx, bool allowAltModel, bool hasLIC);
  void loadLICParamFromMotInfo(const MotionInfo *mi, int candIdx, bool allowAltModel, bool hasLIC);
  void copyLICParamFromCtx(int candIdx, const AffineMergeCtx &src, int candIdxSrc);
  void setDefaultLICParamToCtx(int candIdx);
  void setInheritAndLICFlags(int candIdx);
#if JVET_AG0276_NLIC
  void setLICParamUsingAltLM(int candIdx);
#endif
#endif
};
#if JVET_AG0276_NLIC
class AltLMMergeCtx
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  : public MergeCtx
#endif
{
public:
  AltLMInterUnit altLMParaNeighbours[ALT_MRG_MAX_NUM_CANDS];
#if !JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  MvField        mvFieldNeighbours[ALT_MRG_MAX_NUM_CANDS][2];
  uint8_t        bcwIdx[ALT_MRG_MAX_NUM_CANDS];
  unsigned char  interDirNeighbours[ALT_MRG_MAX_NUM_CANDS];
  bool           useAltHpelIf[ALT_MRG_MAX_NUM_CANDS];
  int            numValidMergeCand;
#endif
  void           initAltLMMergeCtx(int idx);
  bool           xCheckSameMotion(int cnt, uint32_t mvdSimilarityThresh);
};

class AltLMAffineMergeCtx
{
public:
  AltLMInterUnit  altLMParaNeighbours[ALT_AFF_MRG_MAX_NUM_CANDS];
  std::array<MvField[2], AFFINE_MAX_NUM_CP> mvFieldNeighbours[ALT_AFF_MRG_MAX_NUM_CANDS];
  unsigned char   interDirNeighbours[ALT_AFF_MRG_MAX_NUM_CANDS];
  AffineModel     affineType[ALT_AFF_MRG_MAX_NUM_CANDS];
  uint8_t         bcwIdx[ALT_AFF_MRG_MAX_NUM_CANDS];
#if ENABLE_OBMC
  bool            obmcFlags[ALT_AFF_MRG_MAX_NUM_CANDS];
#endif
  int             numValidMergeCand;

  bool            xCheckSameAffMotion(const PredictionUnit& pu, int cnt);
  void            initAltLMAffMergeCtx(int idx);
  void            init();
  bool            xCheckSameAffMotion(const PredictionUnit& pu, int cnt, AltLMAffineMergeCtx& altAffMrgCtx1);
};
#endif

class InterPrediction : public WeightPrediction
{
#if INTER_LIC || (JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && JVET_AC0112_IBC_LIC)
public:
  PelUnitBuf        m_predictionBeforeLIC;
  bool              m_storeBeforeLIC;
#if INTER_LIC
  PelStorage        m_acPredBeforeLICBuffer[2];
#endif
#if INTER_LIC
  bool              m_encMotionEstimation;
#endif
  bool              m_isAddHypMC;
  bool              m_encMhpMrgHasLic;
#if JVET_AG0276_NLIC
  bool              m_skipDoLic;
#endif
#endif
#if JVET_Z0136_OOB
  bool isMvOOB(const Mv& rcMv, const struct Position pos, const struct Size size, const SPS* sps, const PPS* pps, bool *mcMask, bool *mcMaskChroma, bool lumaOnly = false);
  bool isMvOOBSubBlk(const Mv& rcMv, const struct Position pos, const struct Size size, const SPS* sps, const PPS* pps,
                     bool* mcMask, ptrdiff_t mcStride, bool* mcMaskChroma, ptrdiff_t mcCStride, bool lumaOnly = false);
#endif

#if INTER_LIC || (JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && JVET_AC0112_IBC_LIC) || ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
  Reshape*          m_pcReshape;
#endif

private:
#if INTER_LIC || JVET_AC0112_IBC_LIC
  static const int  m_licShift     = LIC_SHIFT;
  static const int  m_licRegShift  = LIC_REG_SHIFT;
  static const int  m_licShiftDiff = LIC_SHIFT_DIFF;
  int               m_licMultApprox[64];
#endif
#if JVET_AG0136_INTRA_TMP_LIC
  std::array<int, 7> m_arrayLicParams;
#endif
#if INTER_LIC
  // buffer size for left/above current templates and left/above reference templates
  Pel* m_pcLICRefLeftTemplate[2][MAX_NUM_COMPONENT];
  Pel* m_pcLICRefAboveTemplate[2][MAX_NUM_COMPONENT];
  Pel* m_pcLICRecLeftTemplate[MAX_NUM_COMPONENT];
  Pel* m_pcLICRecAboveTemplate[MAX_NUM_COMPONENT];
#if JVET_AC0112_IBC_LIC
  Pel* m_pcIBCLICRecLeftTemplate[MAX_NUM_COMPONENT];
  Pel* m_pcIBCLICRecAboveTemplate[MAX_NUM_COMPONENT];
#endif

  Pel* m_curLICRefLeftTemplate[2][MAX_NUM_COMPONENT];
  Pel* m_curLICRefAboveTemplate[2][MAX_NUM_COMPONENT];
  Pel* m_curLICRecLeftTemplate[MAX_NUM_COMPONENT];
  Pel* m_curLICRecAboveTemplate[MAX_NUM_COMPONENT];

  int  m_numTemplate[MAX_NUM_COMPONENT][2];
  int  m_shift[2][3] = { {0} }, m_scale[2][3] = { {0} }, m_offset[2][3] = { {0} };
  bool m_fillLicTpl[MAX_NUM_COMPONENT];
#endif
#if JVET_AC0112_IBC_LIC && !INTER_LIC
  Pel* m_pcLICRefLeftTemplate;
  Pel* m_pcLICRefAboveTemplate;
  Pel* m_pcLICRecLeftTemplate;
  Pel* m_pcLICRecAboveTemplate;
  int  m_shift[2][3] = { {0} }, m_scale[2][3] = { {0} }, m_offset[2][3] = { {0} };
#endif
#if ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
  Pel* m_pcTplBuffers[4]; // buffer size for left/above templates
#endif

protected:
  InterpolationFilter  m_if;

  Pel*                 m_acYuvPred            [NUM_REF_PIC_LIST_01][MAX_NUM_COMPONENT];
  Pel*                 m_filteredBlock        [LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS_SIGNAL][LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS_SIGNAL][MAX_NUM_COMPONENT];
  Pel*                 m_filteredBlockTmp     [LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS_SIGNAL][MAX_NUM_COMPONENT];
#if MULTI_HYP_PRED
  PelStorage           m_additionalHypothesisStorage;
#endif
#if ENABLE_OBMC
  PelStorage           m_obmcPelStorage;
#endif

  Pel *m_filteredBlockTmpRPR;

  ChromaFormat         m_currChromaFormat;

  ComponentID          m_maxCompIDToPred;      ///< tells the predictor to only process the components up to (inklusive) this one - useful to skip chroma components during RD-search

#if INTER_LIC || (INTRA_OBMC && JVET_AC0112_IBC_LIC)
  int                  m_iRefListIdx;
#endif

  RdCost*              m_pcRdCost;

  PelStorage           m_geoPartBuf[2];
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  PelStorage           m_ibcInterpolationBuf;
#endif

  static constexpr int MVBUFFER_SIZE = MAX_CU_SIZE / MIN_PU_SIZE;

  Mv*                  m_storedMv;
  // buffers for initial prediction that is used to calculate DMVR refinement
  Pel   *m_yuvPredTempDmvr[NUM_REF_PIC_LIST_01];
  PelBuf m_dmvrInitialPred[NUM_REF_PIC_LIST_01];

  // buffers for padded data, initially filled by xDmvrPrefetch(), padded by xDmvrPad()
  Pel       *m_refSamplesDmvr[NUM_REF_PIC_LIST_01][MAX_NUM_COMPONENT];
  PelUnitBuf m_yuvRefBufDmvr[NUM_REF_PIC_LIST_01];

  static const std::array<Mv, DMVR_AREA> m_dmvrSearchOffsets;

  static constexpr int AFFINE_SUBBLOCK_WIDTH_EXT  = AFFINE_SUBBLOCK_SIZE + 2 * PROF_BORDER_EXT_W;
  static constexpr int AFFINE_SUBBLOCK_HEIGHT_EXT = AFFINE_SUBBLOCK_SIZE + 2 * PROF_BORDER_EXT_H;

#if MULTI_PASS_DMVR
  Mv m_pSearchEnlargeOffset_bilMrg[5][BDMVR_INTME_AREA];
  uint16_t m_pSearchEnlargeOffsetToIdx[5][BDMVR_INTME_AREA];
  uint16_t m_pSearchEnlargeOffsetNum[5];
  uint64_t m_SADsEnlargeArray_bilMrg[BDMVR_INTME_AREA];
  int costShift_1_bilMrg[BDMVR_INTME_AREA];
  int costShift_2_bilMrg[BDMVR_INTME_AREA];
#endif
  Pel m_gradBuf[2][AFFINE_SUBBLOCK_WIDTH_EXT * AFFINE_SUBBLOCK_HEIGHT_EXT];

#if AFFINE_DMVR
  const Picture* m_bmRefPic[2];
  CPelBuf   m_bmRefBuf[2];
  PelBuf    m_bmInterpolationTmpBuf;
  int       m_bmFilterSize;
  ptrdiff_t m_bmInterpolationHOfst;
  ptrdiff_t m_bmInterpolationVOfst;

  ClpRng    m_bmClpRng;
  //ChromaFormat m_bmChFmt;
  //PelBuf    m_bmPredBuf[2];
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  PelBuf    m_bmPredBuf[2];
#endif
  DistParam m_bmDistParam;
  int32_t   m_bmCostShift;   // bilateral matching cost shift

  int32_t   m_bmSubBlkW;
  int32_t   m_bmSubBlkH;
  std::vector<BMSubBlkInfo> m_bmSubBlkList;
#endif
  // PROF skip flags for encoder speedup
#if AFFINE_MMVD_FAST_MC
  bool m_useFastAffineMC{ false };
#endif
  bool m_skipProf{ false };
  bool m_encOnly{ false };
  bool m_skipProfCond{ false };
  bool m_biPredSearchAffine{ false };

#if JVET_AJ0237_INTERNAL_12BIT
  uint8_t              m_dmvrCostLambda;
#endif
#if GPM_EXTENSION
  bool                 m_lumaBdofReady;
#endif
  Pel*                 m_gradX0;
  Pel*                 m_gradY0;
  Pel*                 m_gradX1;
  Pel                 *m_gradY1;
#if MULTI_PASS_DMVR
  Pel*                 m_absGx;
  Pel*                 m_absGy;
  Pel*                 m_dIx;
  Pel*                 m_dIy;
  Pel*                 m_dI;
  Pel*                 m_signGxGy;
  int*                 m_tmpxSample32bit;
  int*                 m_tmpySample32bit;
  int*                 m_sumAbsGxSample32bit;
  int*                 m_sumAbsGySample32bit;
  int*                 m_sumDIXSample32bit;
  int*                 m_sumDIYSample32bit;
  int*                 m_sumSignGyGxSample32bit;
  bool                 m_bdofMvRefined;
  Mv                   m_bdofSubPuMvOffset[BDOF_SUBPU_MAX_NUM];
#if MULTI_PASS_DMVR_EXTENSION
  Mv                   m_bdofSubPuMvOffse2[BDOF_SUBPU_MAX_NUM];
  int32_t*             m_piDotProduct1;
  int32_t*             m_piDotProduct2;
  int32_t*             m_piDotProduct3;
  int32_t*             m_piDotProduct5;
  int32_t*             m_piDotProduct6;
  Pel*                 m_Gx;
  Pel*                 m_Gy;
#endif
#endif
#if INTER_LIC
  bool                 m_useHighPrecMv;
#endif
#if ENABLE_OBMC
  PelStorage           m_tmpObmcBufL0;
  PelStorage           m_tmpObmcBufT0;
  PelStorage           m_tmpSubObmcBuf;
  PelStorage           m_tmpNbObmcBufA;
  PelStorage           m_tmpNbObmcBufL;
#if INTRA_OBMC
  PelStorage           m_tmpNbIntraObmcBufA;
  PelStorage           m_tmpNbIntraObmcBufL;
  PelStorage           m_beforeOBMCBuf;
#endif
#endif
  int                  m_IBCBufferWidth;
#if JVET_Z0153_IBC_EXT_REF
  int                  m_ibcBufferHeight;
#endif
  PelStorage           m_IBCBuffer;
#if INTER_CCCM || INTRA_OBMC
  IntraPrediction*     m_pcIntraPred;
  Area                 m_ibcRefArea;
#endif

#if AFFINE_MC_ENHANCEMENT
  Mv                   m_pixelAffineMotionBuf[MAX_CU_SIZE][MAX_CU_SIZE];
#if IF_12TAP
  Mv                   m_pixelAffineMotion64Buf[MAX_CU_SIZE][MAX_CU_SIZE];
#endif
  bool                 m_wrapRefBuf[MAX_CU_SIZE][MAX_CU_SIZE];
#endif

  void xIntraBlockCopy          (PredictionUnit &pu, PelUnitBuf &predBuf, const ComponentID compID);
  int             rightShiftMSB(int numer, int    denom);

#if JVET_Z0136_OOB && SPEEDUP_OOB_IN_BDOF
  bool            checkEntireOOB(bool* mcMaskLuma[2], bool* isOOB, int maskTR, int maskBL, int width = 4, int height = 4);
  bool            check4x4EntireOOB(bool* mcMaskLuma[2], bool* isOOB, int maskTR, int maskBL);
  void            checkPartialOOB(bool* mcMaskLuma[2], bool* isOrgOOB, bool* isOOB, int maskTR, int maskBL);
#endif
#if MULTI_PASS_DMVR
#if MULTI_PASS_DMVR_EXTENSION
  void            xPredInterBiSubPuBDOF(PredictionUnit& pu, PelUnitBuf& pcYuvPred, const bool luma, const bool chroma, const bool isSubPu);
#else
  void            xPredInterBiSubPuBDOF(PredictionUnit& pu, PelUnitBuf& pcYuvPred, const bool luma, const bool chroma);
#endif
#if JVET_Z0136_OOB
  void            applyBiOptFlow(const bool isBdofMvRefine, const int bdofBlockOffset, const PredictionUnit& pu, const CPelUnitBuf& yuvSrc0, const CPelUnitBuf& yuvSrc1, const int& refIdx0, const int& refIdx1,
                      PelUnitBuf& yuvDst, const BitDepths& clipBitDepths, bool* mcMask[2] = NULL,
                      bool* mcMaskChroma[2] = NULL, bool* isOOB = NULL
#if MULTI_PASS_DMVR_EXTENSION   //
                   ,
                   bool isSubPu = false
                   ,
                   int ww = 4, int hh = 4
                   ,
                   int iter = 0
#endif
  );
#else
  void            applyBiOptFlow(const bool isBdofMvRefine, const int bdofBlockOffset, const PredictionUnit& pu,
                      const CPelUnitBuf& yuvSrc0, const CPelUnitBuf& yuvSrc1, const int& refIdx0, const int& refIdx1,
                      PelUnitBuf& yuvDst, const BitDepths& clipBitDepths
#if MULTI_PASS_DMVR_EXTENSION   //
                   ,
                   bool isSubPu = false
                   ,
                   int ww = 4, int hh = 4
                   ,
                   int iter = 0
#endif
  );
#endif

  void            xPredInterUni(const PredictionUnit& pu, const RefPicList& eRefPicList, PelUnitBuf& pcYuvPred, const bool bi,
#if SPEEDUP_BDOF_BILINEAR_MC
                                const bool bioApplied, const bool luma, const bool chroma, const bool isBdofMvRefine = false, const bool useSmallFilter = false);
#else
                                const bool bioApplied, const bool luma, const bool chroma, const bool isBdofMvRefine = false);
#endif
  void xPredInterBiBDMVR(PredictionUnit& pu, PelUnitBuf& pcYuvPred, const bool luma, const bool chroma, PelUnitBuf* yuvPredTmp = NULL, const bool isSubPu = false);
#if MULTI_PASS_DMVR_EXTENSION
  void xPredInterBiBDMVR2(PredictionUnit& pu, PelUnitBuf& pcYuvPred, const bool luma, const bool chroma, PelUnitBuf* yuvPredTmp = NULL, const bool isSubPu = false, int iter = 1 );
#endif
#else
#if JVET_Z0136_OOB
  void            applyBiOptFlow(const PredictionUnit &pu, const CPelUnitBuf &yuvSrc0, const CPelUnitBuf &yuvSrc1, const int &refIdx0, const int &refIdx1, PelUnitBuf &yuvDst, const BitDepths &clipBitDepths, bool *mcMask[2] = NULL, bool *mcMaskChroma[2] = NULL, bool *isOOB = NULL);
#else
  void            applyBiOptFlow(const PredictionUnit &pu, const CPelUnitBuf &yuvSrc0, const CPelUnitBuf &yuvSrc1, const int &refIdx0, const int &refIdx1, PelUnitBuf &yuvDst, const BitDepths &clipBitDepths);
#endif
  void xPredInterUni(const PredictionUnit &pu, const RefPicList &eRefPicList, PelUnitBuf &pcYuvPred, const bool bi,
                     const bool bioApplied, const bool luma, const bool chroma);
#endif
#if MULTI_PASS_DMVR
#if JVET_Z0136_OOB
  void subBlockBiOptFlow(Pel* dstY, const ptrdiff_t dstStride, const Pel* src0, const ptrdiff_t src0Stride,
                         const Pel* src1, const ptrdiff_t src1Stride, int bioParamOffset, const int bioParamStride,
                         int width, int height, const ClpRng& clpRng, const int shiftNum, const int offset,
                         const int limit, bool* mcMask[2], ptrdiff_t mcStride, bool* isOOB = NULL);
#else
  void subBlockBiOptFlow(Pel* dstY, const ptrdiff_t dstStride, const Pel* src0, const ptrdiff_t src0Stride, const Pel* src1,
                         const ptrdiff_t src1Stride, int bioParamOffset, const int bioParamStride, int width, int height,
                         const ClpRng& clpRng, const int shiftNum, const int offset, const int limit);
#endif
#endif
  void xPredInterBi(PredictionUnit &pu, PelUnitBuf &pcYuvPred, bool luma, bool chroma, PelUnitBuf *yuvPredTmp,
                    bool isSubPu);

  void xPredInterBlk(const ComponentID compID, const PredictionUnit &pu, const Picture *refPic, const Mv &_mv,
                     PelUnitBuf &dstPic, bool bi, const ClpRng &clpRng, bool bioApplied, bool isIBC,
                     const ScalingRatio scalingRatio, bool bilinearMC, Pel *srcPadBuf, ptrdiff_t srcPadStride,

                     Pel *bdofDstBuf
#if SPEEDUP_BDOF_BILINEAR_MC
                     , const bool useSmallFilter = false
#endif
                    );
#if SPEEDUP_BDOF_BILINEAR_MC
  void xPadFinalPredBuf(Pel* srcFinalY, int bioDx, int bioDy, ptrdiff_t stridePredMC);
#endif
  void xPredInterBlk(const ComponentID compID, const PredictionUnit &pu, const Picture *refPic, const Mv &_mv,
                     PelUnitBuf &dstPic, bool bi, const ClpRng &clpRng, bool bioApplied, bool isIBC, RefPicList l)
  {
    xPredInterBlk(compID, pu, refPic, _mv, dstPic, bi, clpRng, bioApplied, isIBC, SCALE_1X, false, nullptr, 0,
                  isLuma(compID) && bioApplied ? m_filteredBlockTmp[2 + l][compID] : nullptr);
  }

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  void xPredIBCBlkPadding       (const PredictionUnit& pu, ComponentID compID, const Picture* refPic, const ClpRng& clpRng
                               , CPelBuf& refBufBeforePadding, const Position& refOffsetByIntBv, int xFrac, int yFrac
                               , int width, int height, int filterIdx);
#endif

  void xAddBIOAvg4(const Pel *src0, ptrdiff_t src0Stride, const Pel *src1, ptrdiff_t src1Stride, Pel *dst,
                   ptrdiff_t dstStride, const Pel *gradX0, const Pel *gradX1, const Pel *gradY0, const Pel *gradY1,
                   ptrdiff_t gradStride, int width, int height, int tmpx, int tmpy, int shift, int offset,
                   const ClpRng &clpRng);
  void xBioGradFilter(Pel *pSrc, ptrdiff_t srcStride, int width, int height, ptrdiff_t gradStride, Pel *gradX,
                      Pel *gradY, int bitDepth);
  void xCalcBIOPar              (const Pel* srcY0Temp, const Pel* srcY1Temp, const Pel* gradX0, const Pel* gradX1, const Pel* gradY0, const Pel* gradY1, int* dotProductTemp1, int* dotProductTemp2, int* dotProductTemp3, int* dotProductTemp5, int* dotProductTemp6, const int src0Stride, const int src1Stride, const int gradStride, const int widthG, const int heightG, int bitDepth);
  void xCalcBlkGradient         (int sx, int sy, int    *arraysGx2, int     *arraysGxGy, int     *arraysGxdI, int     *arraysGy2, int     *arraysGydI, int     &sGx2, int     &sGy2, int     &sGxGy, int     &sGxdI, int     &sGydI, int width, int height, int unitSize);
#if MULTI_PASS_DMVR
#if JVET_Z0136_OOB
  void xWeightedAverage(const bool isBdofMvRefine, const int bdofBlockOffset, const PredictionUnit& pu, const CPelUnitBuf& pcYuvSrc0, const CPelUnitBuf& pcYuvSrc1,
                        PelUnitBuf& pcYuvDst, const BitDepths& clipBitDepths, const ClpRngs& clpRngs, bool bioApplied, bool lumaOnly = false,
                        const bool chromaOnly = false, PelUnitBuf* yuvDstTmp = NULL, bool* mcMask[2] = NULL,
                        ptrdiff_t mcStride = -1, bool* mcMaskChroma[2] = NULL, int mcCStride = -1, bool* isOOB = NULL
#if MULTI_PASS_DMVR_EXTENSION
                        ,
                        bool isSubPu = false
                        ,
                        int ww = 4, int hh = 4
                        ,
                        int iter = 0
#endif
  );
#else
  void xWeightedAverage(const bool isBdofMvRefine, const int bdofBlockOffset, const PredictionUnit& pu,
                        const CPelUnitBuf& pcYuvSrc0, const CPelUnitBuf& pcYuvSrc1, PelUnitBuf& pcYuvDst,
                        const BitDepths& clipBitDepths, const ClpRngs& clpRngs, bool bioApplied, bool lumaOnly = false,
                        const bool chromaOnly = false, PelUnitBuf* yuvDstTmp = NULL
#if MULTI_PASS_DMVR_EXTENSION
                        , bool isSubPu = false
                                 , int ww = 4, int  hh = 4
                                 ,int iter = 0
#endif
  );
#endif
#else
#if JVET_Z0136_OOB
  void xWeightedAverage(const PredictionUnit& pu, const CPelUnitBuf& pcYuvSrc0, const CPelUnitBuf& pcYuvSrc1,
                        PelUnitBuf& pcYuvDst, const BitDepths& clipBitDepths, const ClpRngs& clpRngs,
                        const bool& bioApplied, const bool lumaOnly = false, const bool chromaOnly = false,
                        PelUnitBuf* yuvDstTmp = NULL, bool* mcMask[2] = NULL, ptrdiff_t mcStride = -1,
                        bool* mcMaskChroma[2] = NULL, int mcCStride = -1, bool* isOOB = NULL
#if MULTI_PASS_DMVR_EXTENSION
                        , bool isSubPu = false
                                 , int ww = 4, int  hh = 4
                                 ,int iter = 0
#endif
                        );
#else
  void xWeightedAverage(const PredictionUnit &pu, const CPelUnitBuf &pcYuvSrc0, const CPelUnitBuf &pcYuvSrc1,
                        PelUnitBuf &pcYuvDst, const BitDepths &clipBitDepths, const ClpRngs &clpRngs, bool bioApplied,
                        bool lumaOnly, bool chromaOnly, PelUnitBuf *yuvDstTmp
#if MULTI_PASS_DMVR_EXTENSION
                        ,
                        bool isSubPu = false
                        ,
                        int ww = 4, int hh = 4
                        ,
                        int iter = 0
#endif
  );
#endif
#endif
#if GDR_ENABLED
#if JVET_Z0136_OOB
  bool xPredAffineBlk(const ComponentID& compID, const PredictionUnit& pu, const Picture* refPic, const Mv* _mv,
                      PelUnitBuf& dstPic, const bool& bi, const ClpRng& clpRng, RefPicList eRefPicList,
                      const bool genChromaMv = false, const ScalingRatio scalingRatio = SCALE_1X);
#else
  bool xPredAffineBlk(const ComponentID &compID, const PredictionUnit &pu, const Picture *refPic, const Mv *_mv,
                      PelUnitBuf &dstPic, const bool bi, const ClpRng &clpRng, const bool genChromaMv = false,
                      const ScalingRatio = SCALE_1X); // should it add < const bool calGradient = false >
#endif
#else
#if JVET_Z0136_OOB
  void xPredAffineBlk(const ComponentID& compID, const PredictionUnit& pu, const Picture* refPic, const Mv* _mv,
                      PelUnitBuf& dstPic, const bool& bi, const ClpRng& clpRng, RefPicList eRefPicList,
                      const bool genChromaMv = false, const ScalingRatio scalingRatio = SCALE_1X);
#else
  void xPredAffineBlk(const ComponentID &compID, const PredictionUnit &pu, const Picture *refPic, const Mv *_mv,
                      PelUnitBuf &dstPic, const bool bi, const ClpRng &clpRng, const bool genChromaMv = false,
                      const ScalingRatio = SCALE_1X);
#endif
#endif

  static bool xCheckIdenticalMotion( const PredictionUnit& pu );
#if ENABLE_OBMC
#if INTRA_OBMC
  void xSubblockOBMC(const ComponentID eComp, PredictionUnit &pu, PelUnitBuf &pcYuvPredDst, PelUnitBuf &pcYuvPredSrc, PelUnitBuf &pcYuvBefore, int iDir, std::vector<Pel>* lmcsLut = nullptr, bool bSubMotion = false, bool isIntra = false);
#else
  void xSubblockOBMC               (const ComponentID eComp, PredictionUnit &pu, PelUnitBuf &pcYuvPredDst, PelUnitBuf &pcYuvPredSrc, int iDir, bool bSubMotion = false);
#endif
#if INTRA_OBMC
  void xSubBlockMotionCompensation(PredictionUnit &pu, PelUnitBuf &pcYuvPred, bool bLuma, bool bChroma, std::vector<Pel>* lmcsLut = nullptr);
#else
  void xSubBlockMotionCompensation (PredictionUnit &pu, PelUnitBuf &pcYuvPred, bool bLuma, bool bChroma);
#endif
  void xSubblockOBMCBlending       (const ComponentID eComp, PredictionUnit &pu, PelUnitBuf &pcYuvPredDst, PelUnitBuf &pcYuvPredSrc1, PelUnitBuf &pcYuvPredSrc2, PelUnitBuf &pcYuvPredSrc3, PelUnitBuf &pcYuvPredSrc4, bool isAboveAvail = false, bool isLeftAvail = false, bool isBelowAvail = false, bool isRightAvail = false, bool bSubMotion = false);
#endif
  void xSubPuMC(PredictionUnit &pu, PelUnitBuf &predBuf, const RefPicList &eRefPicList, bool luma, bool chroma);
#if !MULTI_PASS_DMVR_EXTENSION
  void xSubPuBio(PredictionUnit &pu, PelUnitBuf &predBuf, const RefPicList &eRefPicList, PelUnitBuf *yuvDstTmp);
#endif
  void destroy();


  MotionInfo      m_SubPuCommonMiBuf[(MAX_CU_SIZE * MAX_CU_SIZE) >> (MIN_CU_LOG2 << 1)];
#if IBC_ARMC_TM || JVET_AA0061_IBC_MBVD
  bool m_bARMCTemplateAvailabe[2];
  Pel* m_acYuvCurARMCTemplate[2];   //0: top, 1: left
  Pel* m_acYuvRefAboveTemplate[2];   //0: list0, 1: list1
  Pel* m_acYuvRefLeftTemplate[2];   //0: list0, 1: list1
  Pel* m_acYuvRefARMCTemplate[2];   //0: top, 1: left
#endif
#if JVET_J0090_MEMORY_BANDWITH_MEASURE
  CacheModel      *m_cacheModel;
#endif
  PelStorage       m_colorTransResiBuf[3];  // 0-org; 1-act; 2-tmp
#if MULTI_HYP_PRED
  void xAddHypMC(PredictionUnit& pu, PelUnitBuf& predBuf, PelUnitBuf* predBufWOBIO, bool luma, bool chroma, bool isSubPu);
#endif
public:
  InterPrediction();
  virtual ~InterPrediction();

#if ENABLE_OBMC
  bool              m_geoOBMC;
  uint8_t           m_obmcSLmode; // 0: normal, 1: save neighbor MC results, 2: load neighbor MC results
  bool              m_nbIsSCC;
  bool              m_neighbSccChecked;
#endif

#if GPM_MMVD_SAD_USE_SHORT_TAP
  bool              m_encEvalGpmMmvd;
#endif
#if INTRA_OBMC
private:
  bool m_dimdForOBMCFilled;
  uint32_t m_modeBuf[2][MAX_CU_SIZE >> MIN_CU_LOG2];
  bool m_modeGetCheck[2];
public:
  bool m_obmcLoadIntraPred;
  void setDIMDForOBMC(bool b) { m_dimdForOBMCFilled = b; }
  void setModeGetCheck(int i, bool b) { m_modeGetCheck[i] = b; }
  void setClearModeBuf(int i) { memset(m_modeBuf[i], -1, sizeof(int) * (MAX_CU_SIZE >> MIN_CU_LOG2)); }
#endif

  void init(RdCost* pcRdCost, ChromaFormat chromaFormatIdc, const int ctuSize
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
  );

  // inter
  void motionCompensation(PredictionUnit &pu, PelUnitBuf &predBuf, RefPicList eRefPicList, bool luma, bool chroma,
                          PelUnitBuf *predBufWOBIO, bool isSubPu);

  void motionCompensation(PredictionUnit &pu, PelUnitBuf &predBuf, RefPicList eRefPicList)
  {
    motionCompensation(pu, predBuf, eRefPicList, true, true, nullptr, false);
  }
  void motionCompensatePu(PredictionUnit &pu, RefPicList eRefPicList, bool luma, bool chroma);
  void motionCompensateCu(CodingUnit &cu, RefPicList eRefPicList, bool luma, bool chroma);

#if AFFINE_MMVD_FAST_MC
  void setUseFastAffineMC(bool b) { m_useFastAffineMC = b; }
#endif

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  inline void getPredIBCBlk   (const PredictionUnit& pu, ComponentID comp, const Picture* refPic, const Mv& _mv, PelUnitBuf& dstPic, bool bilinearMC = false
#if JVET_AC0112_IBC_LIC
                          , bool bypassIBCLic = false
#endif
  )
  {
#if JVET_AC0112_IBC_LIC
    bool ibcLicFlag     = pu.cu->ibcLicFlag;
    bool storeBeforeLIC = m_storeBeforeLIC;
    if (bypassIBCLic)
    {
      pu.cu->ibcLicFlag = false;
      m_storeBeforeLIC  = false;
    }
#endif
    xPredInterBlk             (comp, pu, refPic, _mv, dstPic, false, pu.cu->slice->clpRng(comp), false, true, SCALE_1X, bilinearMC, nullptr, 0, nullptr);
#if JVET_AC0112_IBC_LIC
    if (bypassIBCLic)
    {
      pu.cu->ibcLicFlag = ibcLicFlag;
      m_storeBeforeLIC  = storeBeforeLIC;
    }
#endif
  }
#endif
#if JVET_AG0136_INTRA_TMP_LIC
  std::array<int, 7>& getArrayLicParams() { return m_arrayLicParams; }
#endif

  void motionCompensationGeo(CodingUnit &cu,
                             MergeCtx &geoMrgCtx
#if GPM_EXTENSION
                           , AffineMergeCtx& gpmAffMrgCtx
                           , Mv(&subMvBuf)[2][MAX_NUM_SUBCU_DMVR]
                           , Mv(&subBdofBuf)[GEO_MAX_NUM_UNI_CANDS][BDOF_SUBPU_MAX_NUM]
                           , IntraPrediction* pcIntraPred, std::vector<Pel>* reshapeLUT
#endif
  );

#if JVET_AL0079_AFFINE_MC_OBMC_CONDITION
  void    setEncOnly(bool b) { m_encOnly = b; }
#endif
#if GPM_EXTENSION
  void    setLumaBdofReady(bool isReady) { m_lumaBdofReady = isReady; }
  void    convert2HighPrec(PredictionUnit& pu, PelUnitBuf& predBuf, bool lumaOnly, bool chromaOnly, PelUnitBuf* yuvPredTmp = nullptr);
#endif
#if JVET_AG0136_INTRA_TMP_LIC
  inline void LicItmp(PredictionUnit &pu, PelBuf &dstBuf, const bool isLinearTransformDone)
  {
    CHECK(pu.cu->ibcLicFlag!=pu.cu->tmpLicFlag, "InterPrediction::LicItmp: abnormal: pu.cu->ibcLicFlag and pu.cu->tmpLicFlag should be equal");
    //CHECK((pu.cu)->ibcFilterFlag, "`pu.cu->ibcFilterFlag` is not false.");
    if(pu.cu->ibcLicFlag || pu.cu->tmpLicFlag )
    {
      xLocalIlluComp(pu, COMPONENT_Y, pu.mv[0], dstBuf, isLinearTransformDone);
    }
  }
#endif
#if ENABLE_OBMC
  void    subBlockOBMC        (PredictionUnit  &pu, PelUnitBuf *pDst = nullptr, bool doLuma = true, bool doChroma = true);
  inline bool  adaptiveObmcSccCondition (const PredictionUnit  &pu)
  {
    if (!m_neighbSccChecked)
    {
      m_nbIsSCC = isSCC(pu);
      m_neighbSccChecked = true;
    }
    if (m_nbIsSCC)
    {
      return true;
    }
    return false;
  }
  bool    isSCC                   (const PredictionUnit  &pu);
  bool    skipObmcConditionByPixel(PredictionUnit& pu, ComponentID comp, int width, int height, const Pel* src, ptrdiff_t strideSrc, const Pel* dst, ptrdiff_t strideDst, int bitDepth
#if INTRA_OBMC
    , std::vector<Pel>* lmcsLut
#endif
  );
#if INTRA_OBMC
  void subBlockIntraForOBMC(PredictionUnit &subPu, const int iSub, const bool isAbove, PelUnitBuf &cTmp, bool doLuma = true, bool doChroma = true);
#endif
#endif
  void    weightedGeoBlk(PredictionUnit &pu, const uint8_t splitDir, ChannelType channel, PelUnitBuf &predDst,
                         PelUnitBuf &predSrc0, PelUnitBuf &predSrc1, bool rounded = false
#if GPM_EXTENSION
                         , int8_t bldIdx = GEO_BLEND_DEFAULT
#endif
                        );
#if ENABLE_OBMC
  void    weightObmcBoundary(Pel* orgDst, Pel* orgSrc, ptrdiff_t strideDst, ptrdiff_t strideSrc, const int width, const int height, const int dir, const ComponentID comp, const int blendMode = -1, const bool subMotion = false);
  void    weightObmcInnerBoundary(const ComponentID comp, Pel* pOrgDst, Pel* pOrgSrc1, Pel* pOrgSrc2, Pel* pOrgSrc3, Pel* pOrgSrc4, ptrdiff_t dstStride, ptrdiff_t srcStride, const int width, const int height, bool isAboveAvail, bool isLeftAvail, bool isBelowAvail, bool isRightAvail);
#endif
  // DMVR related definitions
  using DmvrDist = int32_t;

  static constexpr DmvrDist UNDEFINED_DMVR_DIST = -1;
  bool     dmvrEnableEncoderCheck;
  void     xDmvrSetEncoderCheckFlag(bool enableFlag) { dmvrEnableEncoderCheck = enableFlag; }
  bool     xDmvrGetEncoderCheckFlag() { return dmvrEnableEncoderCheck; }
  void     xDmvrPrefetch(const PredictionUnit &pu, bool forLuma);
  void     xDmvrPad(const PredictionUnit &pu);
  void     xDmvrFinalMc(const PredictionUnit &pu, PelUnitBuf yuvSrc[NUM_REF_PIC_LIST_01], bool applyBdof,
                        const Mv startMV[NUM_REF_PIC_LIST_01], bool blockMoved);
  void     xDmvrIntegerRefine(int bd, DmvrDist &minCost, Mv &deltaMv, DmvrDist *sadPtr, int width, int height
#if MULTI_PASS_DMVR_EXTENSION
    , bool useMR = false
#endif
  );
  Mv       xDmvrSubpelRefine(const DmvrDist *sadPtr);
  DmvrDist xDmvrCost(int bitDepth, const Mv &mvd, int width, int height
#if MULTI_PASS_DMVR_EXTENSION
    , bool useMR = false
#endif
  );
  void     xDmvrInitialMc(const PredictionUnit &pu, const ClpRngs &clpRngs);
  void     xProcessDMVR(PredictionUnit &pu, PelUnitBuf &pcYuvDst, const ClpRngs &clpRngs, const bool applyBdof);
#if JVET_AC0104_IBC_BVD_PREDICTION
  static constexpr bool checkBitMatch(unsigned int value1, unsigned int value2, int bitpos)
  {
    return ((value1 >> bitpos) & 1) == ((value2 >> bitpos) & 1);
  };
  void     deriveBvdSignIBC(const Mv& cMvPred, const Mv& cMvdKnownAtDecoder, PredictionUnit& pu, std::vector<Mv>& cMvdDerived, int imv );
  void     initOffsets     (Mv& cMvdInput, std::vector<Mv>& cMvdDerived,       MvdSuffixInfo& si, int imv);
  void     applyOffsets    (Mv& cMvdInput, std::vector<Mv>& cMvdDerived, const MvdSuffixInfo& si, int imv);
#endif
#if JVET_AC0104_IBC_BVD_PREDICTION
  int      deriveMVSDIdxFromMVDTransIBC(const Mv& cMvd, const std::vector<Mv>& cMvdDerived, const MvdSuffixInfo& si) const;
  Mv       deriveMVDFromMVSDIdxTransIBC(int mvsdIdx, const std::vector<Mv>& cMvdDerived, const MvdSuffixInfo& si) const;
#endif
#if AFFINE_DMVR
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
  void     xProcessDMVR4Affine(PredictionUnit& pu, const ClpRngs& clpRngs, int mergeIdx = -1);
#else
  void     xProcessDMVR4Affine(PredictionUnit& pu, const ClpRngs& clpRngs);
#endif
  void     xInitBilateralMatching(const int width, const int height, const int bitDepth, const bool useMR, const bool useHadmard);
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
  void     xBmAffineInit(const PredictionUnit& pu, int mergeIdx = -1);
#else
  void     xBmAffineInit(const PredictionUnit& pu);
#endif
  void     xBmInitAffineSubBlocks(const Position puPos, const int width, const int height, const int dx, const int dy);
  uint32_t xGetBilateralMatchingErrorAffine(const PredictionUnit& pu, Mv(&mvAffi)[2][3], bool skipInterpolation = false);
  void       xDeriveCPMV(PredictionUnit &pu, const Mv(&curShiftMv)[2][3], int deltaMvHorX, int deltaMvHorY, int deltaMvVerX, int deltaMvVerY, int baseCP, Mv(&cpMV)[2][3]);
  Distortion xBDMVRMv6ParameterSearchAffine(Distortion curBestCost, PredictionUnit& pu);
  void        bmAffineCpmvSearch(PredictionUnit& pu, DmvrDist& minCost);
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  bool       processBDMVR4AdaptiveAffine(PredictionUnit& pu, Mv(&mvAffiL0)[2][3], Mv(&mvAffiL1)[2][3], AffineModel& affTypeL0, AffineModel& affTypeL1);
  void       bmAdaptiveAffineIntSearch(const PredictionUnit& pu, Mv(&mvOffsetL0)[2], Distortion& minCostL0, Mv(&mvOffsetL1)[2], Distortion& minCostL1);
  void       bmAdaptiveAffineHPelSearch(const PredictionUnit& pu, Mv(&mvOffset)[2], Distortion& minCost, Distortion localCostArray[9], RefPicList refList);
  Distortion xGetBilateralMatchingErrorAdaptiveAffine(const PredictionUnit& pu, Mv(&mvOffset)[2], RefPicList refList, bool skipOtherRef);
  bool       bmAdaptiveAffineRegression(PredictionUnit& pu, Distortion& minCost, RefPicList refList);
#endif
#if AMVP_MERGE_MODE
#if INTER_LIC
  void      getAmvpMergeModeMergeList(PredictionUnit& pu, MvField* mvFieldAmListCommon, bool* licAmListCommon, const int decAmvpRefIdx = -1);
  void      amvpMergeModeMvRefinement(PredictionUnit& pu, MvField* mvFieldAmListCommon, bool* licAmListCommon, const int mvFieldMergeIdx, const int mvFieldAmvpIdx);
#else
  void      getAmvpMergeModeMergeList(PredictionUnit& pu, MvField* mvFieldAmListCommon, const int decAmvpRefIdx = -1);
  void      amvpMergeModeMvRefinement(PredictionUnit& pu, MvField* mvFieldAmListCommon, const int mvFieldMergeIdx, const int mvFieldAmvpIdx);
#endif
#endif
#if JVET_J0090_MEMORY_BANDWITH_MEASURE
  void    cacheAssign( CacheModel *cache );
#endif
  static bool isSubblockVectorSpreadOverLimit( int a, int b, int c, int d, int predType );
#if IBC_ARMC_TM || JVET_AA0061_IBC_MBVD
  bool    xARMCGetCurBlkTemplate(PredictionUnit& pu, int nCurBlkWidth, int nCurBlkHeight);
  bool    xARMCIsTopTempAvailable(PredictionUnit& pu);
  bool    xARMCIsLeftTempAvailable(PredictionUnit& pu);
#endif
#if JVET_AA0070_RRIBC || IBC_ARMC_TM
  void    updateCandList        (uint32_t uiCand, Distortion uiCost, uint32_t uiMrgCandNum, uint32_t* rdCandList, Distortion* candCostList);
#if JVET_AG0276_NLIC || JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  void    updateCandList(uint32_t uiCand, uint32_t uiCandGrp, Distortion uiCost, uint32_t uiMrgCandNum, uint32_t* rdCandList, uint32_t* rdCandGrpList, Distortion* candCostList);
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  void    updateCandInMultiGroups(MergeCtx& mrgCtx, MergeCtx mrgCtx2, MergeCtx mrgCtx3, uint32_t* rdCandList, uint32_t* rdCandGrpList, int numCandInCategory);
#else
  void    updateCandInMultiGroups(MergeCtx& mrgCtx, MergeCtx mrgCtx2, uint32_t* rdCandList, uint32_t* rdCandGrpList, int numCandInCategory);
#endif
  void    updateAffineCandInMultiGroups(AffineMergeCtx& affMrgCtx, AltLMAffineMergeCtx& altLMAffMrgCtx, uint32_t* rdCandList, uint32_t* rdCandGrpList, int listsize);
#endif
#endif
#if IBC_ARMC_TM
  void    adjustIBCMergeCandidates(PredictionUnit& pu, MergeCtx& mrgCtx, int mrgCandIdx = -1);
  void    updateIBCCandInfo       (PredictionUnit& pu, MergeCtx& mrgCtx, uint32_t(*RdCandList)[IBC_MRG_MAX_NUM_CANDS], int mrgCandIdx = -1);
  void    adjustIBCMergeCandidates(PredictionUnit& pu, MergeCtx& mrgCtx, uint32_t startPos, uint32_t endPos);
  void    updateIBCCandInfo       (PredictionUnit& pu, MergeCtx& mrgCtx, uint32_t* RdCandList, uint32_t startPos, uint32_t endPos);
#endif

#if JVET_AC0112_IBC_GPM
  void    motionCompensationIbcGpm (CodingUnit &cu, MergeCtx &ibcGpmMrgCtx, IntraPrediction* pcIntraPred);
#if JVET_AA0070_RRIBC
  void    adjustIbcMergeRribcCand  (PredictionUnit &pu, MergeCtx& mrgCtx, uint32_t startPos, uint32_t endPos, bool *isSkipThisCand = NULL);
#endif
#endif

#if INTER_LIC || JVET_AC0112_IBC_LIC
  void xGetLICParamGeneral (const CodingUnit& cu, const ComponentID compID, int* numTemplate, Pel* refLeftTemplate, Pel* refAboveTemplate, Pel* recLeftTemplate, Pel* recAboveTemplate, int& shift, int& scale, int& offset
						  );
#endif
#if INTER_CCCM || INTRA_OBMC
  void setIntraPrediction    ( IntraPrediction* intra );
#endif
#if JVET_AC0112_IBC_LIC
  void xLocalIlluComp          (const PredictionUnit& pu, const ComponentID compID, const Mv& bv, PelBuf& dstBuf
#if JVET_AG0136_INTRA_TMP_LIC
                              , const bool isLinearTransformDone
#endif
                       );
  void xGetSublkTemplate       (const CodingUnit& cu, const ComponentID compID, const Mv& bv, const int sublkWidth, const int sublkHeight, const int posW, const int posH, int* numTemplate, Pel* refLeftTemplate, Pel* refAboveTemplate, Pel* recLeftTemplate, Pel* recAboveTemplate);
  template <bool trueAfalseL>
  void xGetIbcLicPredBlkTpl     (const CodingUnit& cu, const ComponentID compID, const CPelBuf& refBuf, const Mv& mv, const int posW, const int posH, const int tplSize, Pel* predBlkTpl);
#endif

#if MULTI_PASS_DMVR
  void       xBDMVRFillBlkPredPelBuffer(const PredictionUnit& pu, const Picture& refPic, const Mv& _mv, PelUnitBuf& dstBuf, const ClpRng& clpRng, const ScalingRatio *scalingRatio = 0 );
#endif
#if MULTI_PASS_DMVR
  static Distortion getDecoderSideDerivedMvCost(const Mv& mvStart, const Mv& mvCur, int searchRangeInFullPel, int weight);
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
  bool refineTmvpCompareTwoMotionInfo(MotionInfo& srcMotionInfo, const MotionInfo& dstMotionInfo, RefPicList targetRefList, int scaleFactor);
  void refineTmvpCoverSearchForRefinedMv(bool refineTmvpIsSbTmvp, const PredictionUnit &pu, const RefPicList &eRefPicList, const Position &_pos, Mv& rcMv,
      const int &refIdx, bool sbFlag, int col, int* targetRefIdx, int sbTmvpType, RefPicList refineTmvpColRefPicList, int colRefPOC, const MotionInfo& refineTmvpMiAddr);
  void refineTmvpSearchForRefinedMv(bool refineTmvpIsSbTmvp, const PredictionUnit& pu,
      const int srcRefList, const int srcRefIdx, const int dstRefList, const int dstRefIdx,
      Mv& dstMv, int horMin, int horMax, int verMin, int verMax);
#endif
  void       xBDMVRUpdateSquareSearchCostLog(Distortion* costLog, int bestDirect);
private:
#if ADAPT_DMVR
  template <uint8_t dir>
#endif
  void       xBDMVRPreInterpolation    (const PredictionUnit& pu, const Mv(&mvCenter)[2], bool doPreInterpolationFP, bool doPreInterpolationHP, int phaseStepHP = 1);
  Distortion xBDMVRGetMatchingError    (const PredictionUnit& pu, const Mv(&mv)[2], bool useMR, bool useHadmard = false);
#if ADAPT_DMVR
  template <uint8_t dir>
#endif
  Distortion xBDMVRGetMatchingError    (const PredictionUnit& pu, const Mv(&mv)[2], const int subPuOffset, bool useHadmard, bool useMR
                                      , bool& doPreInterpolation, int32_t searchStepShift, const Mv(&mvCenter)[2]
                                      , const Mv(&mvInitial)[2]  // only used for full-pel MVD
                                      , int nDirect              // only used for half-pel MVD
                                      , int phaseStepHP = 1);
  template <bool adaptRange, bool useHadamard>
  Distortion xBDMVRMvIntPelFullSearch(Mv& mvOffset, Distortion curBestCost,
                                      const Mv(&initialMv)[2],
                                      const int32_t maxSearchRounds,
                                      const int maxHorOffset, const int maxVerOffset,
                                      const bool earlySkip,
                                      const Distortion earlyTerminateTh, DistParam& cDistParam, Pel* pelBuffer[2], const int stride);
  template<bool hPel>
  Distortion xBDMVRMvSquareSearch(Mv(&curBestMv)[2], Distortion curBestCost, PredictionUnit& pu, const Mv(&initialMv)[2], int32_t maxSearchRounds, int32_t searchStepShift, bool useMR, bool useHadmard);
#if ADAPT_DMVR
  template <uint8_t dir>
  Distortion xBDMVRMvOneTemplateHPelSquareSearch(Mv(&curBestMv)[2], Distortion curBestCost, PredictionUnit& pu,
    const Mv(&initialMv)[2], int32_t maxSearchRounds, int32_t searchStepShift,
    bool useMR, bool useHadmard);
#endif
  Mv*        m_bdmvrSubPuMvBuf[2];
public:
  Mv*       getBdofSubPuMvOffset       ()                       { return m_bdofSubPuMvOffset; }
  void      setBdmvrSubPuMvBuf         (Mv* mvBuf0, Mv* mvBuf1) { m_bdmvrSubPuMvBuf[0] = mvBuf0; m_bdmvrSubPuMvBuf[1] = mvBuf1; }
  bool      processBDMVR               (PredictionUnit& pu
#if ADAPT_DMVR_FAST_TERMINATE
                                      , bool saveDMVRmv = false, MvField* DMVRmvBufL0 = nullptr, MvField* DMVRmvBufL1 = nullptr
#endif
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
                                      , int mergeIdx = -1
#endif
  );
#if ADAPT_DMVR
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
  bool      processBDMVRPU2Dir(PredictionUnit& pu, bool subPURefine[2], Mv(&finalMvDir)[2], int mergeIdx = -1);
  void      processBDMVRSubPU(PredictionUnit& pu, bool subPURefine, int mergeIdx = -1);
#else
  bool      processBDMVRPU2Dir(PredictionUnit& pu, bool subPURefine[2], Mv(&finalMvDir)[2]);
  void      processBDMVRSubPU(PredictionUnit& pu, bool subPURefine);
#endif
#endif
#endif
#if MULTI_PASS_DMVR_EXTENSION
protected:
  Mv*                  m_bdofSubPuMvBuf;
  uint8_t              m_sbtmvpSubPuDerived[AFFINE_SUBPU_MAX_NUM];
  bool                 m_doAffineSubPuBdof;
  bool xGetSubPuGroupArea2D(PredictionUnit& pu, PredictionUnit& subPu, uint8_t* sbtmvpSubPuDerivedPtr, Position& subPuStartPos);
  bool xGetSubPuGroupAreaStartPos(PredictionUnit& pu, Position& subPuStartPos, uint8_t* sbtmvpSubPuDerivedPtr);
  bool xCheckIdenticalMotionInfo(MotionInfo orgMotionInfo, MotionInfo targetMotionInfo, MergeType puMergeType);
public:
  void      setBdofSubPuMvBuf(Mv* bdofMvBuf)       { m_bdofSubPuMvBuf   = bdofMvBuf;   }
  Mv*       getBdofSubPuMvBuf()                    { return m_bdofSubPuMvBuf;          }
  void      setDoAffineSubPuBdof(bool doAffineSubPuBdof)  { m_doAffineSubPuBdof = doAffineSubPuBdof; }
  bool      getDoAffineSubPuBdof()                        { return m_doAffineSubPuBdof; }
#endif
#if JVET_AA0061_IBC_MBVD
  void sortIbcMergeMbvdCandidates        (PredictionUnit &pu, MergeCtx& mrgCtx, uint32_t * ibcMbvdLUT, uint32_t * ibcMbvdValidNum, int ibcMbvdIdx= -1);
#endif
#if JVET_AC0112_IBC_LIC || IBC_ARMC_TM || JVET_AA0061_IBC_MBVD
  bool xARMCIBCGetCurBlkTemplate(PredictionUnit& pu, int nCurBlkWidth, int nCurBlkHeight);
  void getIBCARMCRefTemplate(PredictionUnit& pu, int nCurBlkWidth, int nCurBlkHeight
#if JVET_AC0112_IBC_LIC
                          , bool doIbcLic = false
#endif
  );
#endif
  void xFillIBCBuffer(CodingUnit &cu);
  void resetIBCBuffer(const ChromaFormat chromaFormatIdc, const int ctuSize);
  void resetVPDUforIBC(const ChromaFormat chromaFormatIdc, const int ctuSize, const int vSize, const int xPos,
                       const int yPos);
  bool isLumaBvValid(const int ctuSize, const int xCb, const int yCb, const int width, const int height, const int xBv, const int yBv);

#if INTER_CCCM
  inline void getNonDownSampledLumaValsOffset(const PredictionUnit* pu, const PelBuf& luma, const int x, const int y, Pel* s, const int offset, const int flipType = 0);
  inline void getNonDownSampledLumaVals(const PredictionUnit* pu, const PelBuf& luma, const int x, const int y, Pel* s, const int flipType = 0);
  inline int computeOffset(const PelBuf& buf);
  bool deriveInterCccmPrediction(const TransformUnit* tu, const PelBuf& lumaPrediction, const PelBuf& lumaReconstruction, const PelBuf& inBufCb, const PelBuf& inBufCr, PelBuf& outBufCb, PelBuf& outBufCr);
#endif

#if INTER_LIC || JVET_AC0112_IBC_LIC
  void xGetSublkTemplate(const CodingUnit& cu, const ComponentID compID, const Picture& refPic, const Mv& mv, const int sublkWidth, const int sublkHeight, const int posW, const int posH, int* numTemplate, Pel* refLeftTemplate, Pel* refAboveTemplate, Pel* recLeftTemplate, Pel* recAboveTemplate
    , const ScalingRatio* scalingRatio = NULL
  );
  void xLocalIlluComp(const PredictionUnit& pu, const ComponentID compID, const Picture& refPic, const Mv& mv, const bool biPred, PelBuf& dstBuf
    , const ScalingRatio* scalingRatio = NULL
  );
  inline static bool disallowInterCiipLIC(const CodingUnit& cu, bool ciipFlag)
  {
#if INTER_LIC
    ciipFlag &= !(((cu.slice->getPOC() - cu.slice->getRefPOC(REF_PIC_LIST_0, 0)) == 1) && cu.slice->getCheckLDC());
#endif
    return ciipFlag;
  }
#if JVET_AC0112_IBC_LIC
  inline static bool disallowIbcLIC(const PredictionUnit& pu) { return false
#if JVET_AC0112_IBC_CIIP
                                                                    || pu.ibcCiipFlag
#endif
#if JVET_AC0112_IBC_GPM
                                                                    || pu.ibcGpmFlag
#endif
                                                                 ;
                                                               }
#endif
#if INTER_LIC
  void xGetSublkTemplateAndRef(const CodingUnit& cu, const ComponentID compID, const Picture& refPic, const Mv& mv, const int sublkWidth, const int sublkHeight, const int posW, const int posH, int* numTemplate, Pel* refLeftTemplate, Pel* refAboveTemplate, Pel* recLeftTemplate, Pel* recAboveTemplate, bool recSample, bool refSample
    , const ScalingRatio* scalingRatio = NULL
  );
  void xLicRemHighFreq(const CodingUnit& cu, int compID, int licIdx);
  void setLicParam(int refList, int compID, int& licScale, int& licOffset) { licScale = m_scale[refList][compID]; licOffset = m_offset[refList][compID]; }
public:
  inline void copyLicParam            (                                          bool luma, bool chroma, const int(&srcScale   )[2][3], const int(&srcOffset   )[2][3], int(&dstScale)[2][3], int(&dstOffset)[2][3]) { setLicParam(true, 0, 0, luma, chroma, srcScale, srcOffset, dstScale, dstOffset); }
  inline void setDefaultLicParam      (                                          bool luma, bool chroma,                                                                int(&dstScale)[2][3], int(&dstOffset)[2][3]) { setLicParam(false, NOT_VALID, NOT_VALID, luma, chroma, dstScale, dstOffset, dstScale, dstOffset); }
  inline void readLicParamFromExternal(bool licFlag, int refIdxL0, int refIdxL1, bool luma, bool chroma, const int(&licScaleSrc)[2][3], const int(&licOffsetSrc)[2][3])                                              { setLicParam(licFlag, refIdxL0, refIdxL1, luma, chroma, licScaleSrc, licOffsetSrc, m_scale, m_offset); }
  void resetFillLicTpl() { m_fillLicTpl[COMPONENT_Y] = m_fillLicTpl[COMPONENT_Cb] = m_fillLicTpl[COMPONENT_Cr] = false; }
  void xLicCompAdj(const PredictionUnit& pu, PelUnitBuf& pcYuvPred, const bool lumaOnly, const bool chromaOnly, bool refIsScaled);
  void xLicCompAdjBdof(const PredictionUnit& pu, PelUnitBuf& pcYuvPred, const bool lumaOnly, const bool chromaOnly, bool refIsScaled);
#endif
#if INTER_LIC || JVET_AC0112_IBC_LIC
  private:
    void xSetLicParam(bool licFlag, int refIdx, bool luma, bool chroma, const int(&srcScale)[3], const int(&srcOffset)[3], int(&dstScale)[3], int(&dstOffset)[3])
    {
      if (licFlag && refIdx >= 0)
      {
        if (luma)
        {
          dstScale[0] = srcScale[0];
          dstOffset[0] = srcOffset[0];
        }
        if (chroma)
        {
          dstScale[1] = srcScale[1];   dstScale[2] = srcScale[2];
          dstOffset[1] = srcOffset[1];   dstOffset[2] = srcOffset[2];
        }
      }
      else
      {
        if (luma)
        {
          dstScale[0] = LIC_BASE_SCALE;
          dstOffset[0] = 0;
        }
        if (chroma)
        {
          dstScale[1] = dstScale[2] = LIC_BASE_SCALE;
          dstOffset[1] = dstOffset[2] = 0;
        }
    }
  }
public:
    inline void setLicParam(bool licFlag, int refIdxL0, int refIdxL1, bool luma, bool chroma, const int(&srcScale)[2][3], const int(&srcOffset)[2][3], int(&dstScale)[2][3], int(&dstOffset)[2][3]) { xSetLicParam(licFlag, refIdxL0, luma, chroma, srcScale[0], srcOffset[0], dstScale[0], dstOffset[0]); xSetLicParam(licFlag, refIdxL1, luma, chroma, srcScale[1], srcOffset[1], dstScale[1], dstOffset[1]); }
    inline void writeLicParamToExternal(bool licFlag, int refIdxL0, int refIdxL1, bool luma, bool chroma, int(&licScaleDst)[2][3], int(&licOffsetDst)[2][3]) { setLicParam(licFlag, refIdxL0, refIdxL1, luma, chroma, m_scale, m_offset, licScaleDst, licOffsetDst); }
#endif
#endif
#if INTER_LIC || JVET_AC0112_IBC_LIC
  template <bool trueAfalseL>
  void xGetPredBlkTpl(const CodingUnit& cu, const ComponentID compID, const CPelBuf& refBuf, const Mv& mv, const int posW, const int posH, const int tplSize, Pel* predBlkTpl
    , const Picture*             refPic = NULL
    , const ScalingRatio* scalingRatio = NULL
  );
#endif
  bool xPredInterBlkRPR(const ScalingRatio scalingRatio, const SPS& sps, const PPS& pps, const CompArea& blk,
                        const Picture *refPic, const Mv &mv, Pel *dst, const ptrdiff_t dstStride, const bool bi,
                        const bool wrapRef, const ClpRng &clpRng, const InterpolationFilter::Filter filterIndex,
                        const bool useAltHpelIf = false);

#if JVET_AA0096_MC_BOUNDARY_PADDING
  void mcFramePad(Picture *pcCurPic, Slice &slice);
  void mcFramePadOneSide(Picture *pcCurPic, Slice &slice, PadDirection padDir, PelStorage *pPadBuffYUV,
                         PredictionUnit *blkDataTmp, PelStorage *pPadYUVContainerDyn, const UnitArea blkUnitAreaBuff,
                         PelStorage *pCurBuffYUV);
  void mcFramePadRepExt(Picture *pcCurPic, Slice &slice);
#endif
#if JVET_AG0276_NLIC
public:
  void xPredWoRefinement(PredictionUnit& pu, PelUnitBuf &pcYuvPred, const bool luma = true, const bool chroma = true);
#if INTER_LIC
    template <bool isBRcand>
#endif
    void xDevSecLicPara(CodingUnit& cu, PelUnitBuf& predBuf, PelUnitBuf& dstBuf);
#endif
#if ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
  template <int tplSize, int sr> friend class InterTM::TplMatchingCtrl;
#endif
};

#if ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
namespace InterTM
{
  enum class SearchPattern : uint32_t
  {
    CROSS_4PT,
    DIAMOND_8PT,
    NUMBER_OF_METHODS
  };

  namespace Lib
  {
    template <bool isLog2Lambda>  Distortion  getTMMvCost             (const Mv& mvStart, const Mv& mvCur, int searchRangeInFullPel, int lambda);
                                  int         getDeltaMean            (const PelBuf& bufCur, const PelBuf& bufRef, const int rowSubShift, const int bd);
                                  uint32_t    getTMMvdThreshold       (const PredictionUnit& pu);
                                  void        saveMotionFromPu        (const PredictionUnit& pu, MergeCtx& dst, int dstIdx);
                            const Picture*    getRefPic               (const PredictionUnit& pu, RefPicList eRefList, int refIdx);
#if MULTI_PASS_DMVR
    extern Distortion tmCostArray[9];
    template <SearchPattern searchPattern>  void        nextTmCostAarray        (int bestDirect, Distortion* costLog);
    template <SearchPattern searchPattern>  void        deriveCostBasedMv       (Mv& mv, Distortion minCost, Distortion* costLog);
                                            void        deriveCostBasedOffset   (int& mvComp, Distortion costLorA, Distortion costCenter, Distortion costRorB, int log2StepSize);
                                            int         binaryDivision          (int64_t numerator, int64_t denominator, int fracBits);
#endif
  };
};
#endif

#if ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
namespace InterTM
{
  template <int tplSize = TM_TPL_SIZE, int sr = TM_SEARCH_RANGE>
  class TplMatchingCtrl
  {
    struct InterPredResources // Bridge required resource from InterPrediction
    {
      Reshape*              m_pcReshape;
      RdCost*               m_pcRdCost;
      InterpolationFilter*  m_if;
      Pel*                  m_ifBuf;           // m_filteredBlockTmp[0][0]: temporary interpolation buffer used to buffer horizontal interpolation output before vertical one performs
      Pel*                  m_preFillBufA;     // m_filteredBlock[3][1][0]: Pre-interpolation buffer used to store search area samples of above template
      Pel*                  m_preFillBufL;     // m_filteredBlock[3][0][0]: Pre-interpolation buffer used to store search area samples of left  template

      Pel*                  m_curTplBuf[2];    // InterTM::pcTplBuffer[0,1]: left/above template block samples of current    block
      Pel*                  m_refTplBuf[2];    // InterTM::pcTplBuffer[2,3]: left/above template block samples of prediction block

      void set (InterPrediction* interPred);
    };

    const CodingUnit*         m_cu;
    const PredictionUnit*     m_pu;
          InterPredResources  m_interRes;
          InterPrediction*    m_interPred;
  
    const Picture*    m_refPic;
    const Mv          m_mvStart;
          Mv          m_mvFinal;
    const Mv*         m_mvInvalid;
          Distortion  m_minCost;
          bool        m_useWeight;
          int         m_maxSearchRounds;
          ComponentID m_compID;
#if JVET_X0056_DMVD_EARLY_TERMINATION
          Distortion  m_earlyTerminateTh;
#endif

    bool   m_useAbove;      // note: m_useAbove is to configure whether above template is used in TM, when above template exists
    bool   m_useLeft;
    bool   m_curTplPoluted; // note: true for indicating current block's template samples are modified (e.g., by removeHighFreq)
    PelBuf m_curTplAbove;   // note: presence of m_curTplAbove indicates whether above template exists physically
    PelBuf m_curTplLeft;
    PelBuf m_refTplAbove;
    PelBuf m_refTplLeft;
    PelBuf m_refSrAbove;   // pre-filled samples on search area
    PelBuf m_refSrLeft;    // pre-filled samples on search area
  
  public:
    TplMatchingCtrl(const PredictionUnit&     pu,
                          InterPrediction*    interPred, // Bridge required resource from InterPrediction
                          bool*               curTplFilled,
                    const ComponentID         compID,
                    const bool                useWeight,
                    const int                 maxSearchRounds,
                    const RefPicList          eRefList,
                    const int                 refIdx,
                    const Mv&                 mvStart,
                    const MvField*            otherRefListMvf,
                    const Distortion          curBestCost
                   );

    inline bool getTemplatePresentFlag  ()       { return m_curTplAbove.buf != nullptr || m_curTplLeft.buf != nullptr; }
    inline bool getAboveTplPresentFlag  ()       { return m_curTplAbove.buf != nullptr; }
    inline bool getLeftTplPresentFlag   ()       { return m_curTplLeft.buf  != nullptr; }
    inline bool isCurTemplatePoluted    ()       { return m_curTplPoluted;              }
  
    inline bool getUseAboveFlag         ()       { return m_useAbove && m_curTplAbove.buf != nullptr; }
    inline bool getUseLeftFlag          ()       { return m_useLeft  && m_curTplLeft.buf  != nullptr; }
    inline void setUseAboveFlag         (bool b) { m_useAbove = b && m_curTplAbove.buf != nullptr;    }
    inline void setUseLeftFlag          (bool b) { m_useLeft  = b && m_curTplLeft.buf  != nullptr;    }
  
    inline Distortion& getMinCost       ()       { return m_minCost; }
    inline Mv          getFinalMv       ()       { return m_mvFinal; }
    inline void        setUseWeight     (bool b) { m_useWeight = b;  }
    void       deriveMvUni              (RefPicList eRefList, int maxSearchRounds);
  
    void       removeHighFreq           (const Picture& otherRefPic, const Mv& otherRefMv, const uint8_t curRefBcwWeight, int shift = MAX_INT, int scale = 0, int offset = 0);
    Distortion getTempMatchError        (const Mv& mv, int shift = MAX_INT, int scale = 0, int offset = 0);
#if INTER_LIC
    void       inverseCurTemplateLIC    (int shift, int scale, int offset);
    void       getLICParamAndCost       (RefPicList eRefList, int& shift, int& scale, int& offset);
#endif
    
    // static functions for external calling
    template <DeriveMvOption methodIdx = DeriveMvOption::DEFAULT>
    static Distortion deriveTMMvPu      (PredictionUnit&  pu
                                       , InterPrediction* interPred
                                       , bool*            curTplFilled
                                       , bool             useWeightedCost    = true
                                       , int              maxSearchRoundsUni = TM_MAX_NUM_OF_ITERATIONS
                                       , int              maxSearchRoundsBi  = TM_MAX_NUM_OF_ITERATIONS
#if MULTI_PASS_DMVR
                                       , Mv               (*mvBufBDMVR)[2][MAX_NUM_SUBCU_DMVR] = nullptr
#endif
                                        );

    template <DeriveMvOption methodIdx = DeriveMvOption::DEFAULT>
    static Distortion deriveTMMv        (PredictionUnit&  pu
                                       , InterPrediction* interPred
                                       , bool*            curTplFilled
                                       , bool             useWeightedCost
                                       , ComponentID      compId
                                       , Distortion       curBestCost
                                       , RefPicList       eRefList
                                       , int              refIdx
                                       , int              maxSearchRounds
                                       , Mv&              mv    // Refine the mv to minimize diff between cur tpl and ref tpl. When otherMvf!=null, mv is refined to minimize the diff between cur tpl and the avg of two ref tpl's.
                                       , const MvField*   otherMvf = nullptr
                                        );

  private:
    template <bool trueAfalseL>                       bool       xFindCurTemplate    ();
    template <bool trueAfalseL>                       void       xFillCurTemplate    (Pel* tpl);
    template <bool trueAfalseL, bool preFill = false> bool       xFindRefTemplate    (Mv _mv);
    template <bool trueAfalseL, bool preFill = false> PelBuf     xGetRefTemplate     (const PredictionUnit& curPu, const Picture& refPic, const Mv& _mv, PelBuf& dstBuf, int shift = MAX_INT, int scale = 0, int offset = 0);

    template <bool trueAfalseL>                       void       xRemoveHighFreq     (const Picture& otherRefPic, const Mv& otherRefMv, const uint8_t curRefBcwWeight, int shift = MAX_INT, int scale = 0, int offset = 0);
    template <bool trueAfalseL>                       Distortion xGetTempMatchError  (const Mv& mv, int shift = MAX_INT, int scale = 0, int offset = 0);

    template <SearchPattern searchPattern>            bool       xRefineMvSearch     (const Mv mvSeed, const int maxSearchRounds, const int searchStepShift, int* prevState = nullptr);
 
#if !ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
    // note: (Legacy functions to remove) Below functions area adapter to legacy functions in ECM-16.1 and thus may be removed
#if JVET_AC0104_IBC_BVD_PREDICTION
                                        inline Distortion xGetTempMatchErrorBvd   (const Mv& mv) { return getTempMatchError(mv); }
                                    //  inline bool&      getCurTopRefAvailFlag   ()             { return m_useAbove; }   // note: not safe. replace it by using getUseAboveFlag() and setUseAboveFlag(bool b)
                                    //  inline bool&      getCurLeftRefAvailFlag  ()             { return m_useLeft;  }   // note: not safe. replace it by using getUseLeftFlag()  and setUseLeftFlag(bool b)
#endif
#if INTER_LIC
                                        inline Distortion xGetTempMatchLICError   (const Mv& mv, int shift, int scale, int offset) { return getTempMatchError(mv, shift, scale, offset);               }
    template <bool trueAfalseL>         inline Distortion xGetTempMatchLICError   (const Mv& mv, int shift, int scale, int offset) { return xGetTempMatchError<trueAfalseL>(mv, shift, scale, offset); }
#endif
#if JVET_AC0104_IBC_BVD_PREDICTION
    template <bool trueAfalseL>         inline bool       xGetCurTemplateAvailable() { return xFindCurTemplate<tplSize, trueAfalseL>(); }
    template <bool trueAfalseL>         inline PelBuf     xGetCurTemplateBvd      (const PredictionUnit& curPu, const Picture& refPic,                PelBuf& dstBuf) { xFillCurTemplate<trueAfalseL>(dstBuf.buf); return dstBuf; }
    template <bool trueAfalseL>         inline PelBuf     xGetRefTemplateBvd      (const PredictionUnit& curPu, const Picture& refPic, const Mv& _mv, PelBuf& dstBuf) { return xGetRefTemplate<trueAfalseL, false>(curPu, refPic, _mv, dstBuf); };
#endif
#endif
  };
};

#endif // ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS

#if ENABLE_AMVP_INFO_CACHE
namespace EncAmvpBufList
{
  enum BUF_MODES
  {
    // Block-based AMVP
    //
    DEFAULT = 0,        // Inter block
    DEFAULT_DUMMY = DEFAULT + NUM_IMV_MODES - 1,
    IBC,
    IBC_DUMMY = IBC + NUM_IMV_MODES - 1,
#if JVET_AA0070_RRIBC
    IBC_1D_HOR,
    IBC_1D_HOR_DUMMY = IBC_1D_HOR + NUM_IMV_MODES - 1,
    IBC_1D_VER,
    IBC_1D_VER_DUMMY = IBC_1D_VER + NUM_IMV_MODES - 1,
#endif
    NUM_BUF_MODES,

    NUM_BUF_MODES_DUMMY = NUM_BUF_MODES - 1, // note: if any, add intermediate amvp list between this line and NUM_BUF_MODES_MEM
    NUM_BUF_MODES_MEM,

    // Affine AMVP
    //
    AFF_4_PARAM = 0,    // Affine 4 param
    AFF_4_PARAM_DUMMY = AFF_4_PARAM + NUM_IMV_MODES - 1,
    AFF_6_PARAM,        // Affine 6 param
    AFF_6_PARAM_DUMMY = AFF_6_PARAM + NUM_IMV_MODES - 1,
    NUM_BUF_MODES_AFFINE,

    NUM_BUF_MODES_AFFINE_DUMMY = NUM_BUF_MODES_AFFINE - 1, // note: if any, add intermediate affine amvp list between this line and  NUM_BUF_MODES_AFFINE_MEM
    NUM_BUF_MODES_AFFINE_MEM,

  };

  template <typename AmvpInfoT, int N>
  class AmvpBufList
  {
    static_assert(N == BUF_MODES::NUM_BUF_MODES_MEM || N == BUF_MODES::NUM_BUF_MODES_AFFINE_MEM, "Invalid size for EncAmvpBufList");

    static AmvpInfoT m_amvpBufList[N][NUM_REF_PIC_LIST_01][MAX_NUM_REF];
    static int       m_curBufModeRead; // the most recent BUF_MODES that is accessed by writeAmvpInfo
  
    static        int        getModeIdx        (                      const PredictionUnit& pu, RefPicList eRefList, int refIdx, InterPrediction* interPred = nullptr);
    static        bool       readAmvpInfo      (      AmvpInfoT& dst, const int modeIdx, RefPicList eRefList, int refIdx);

  public:
    static        void       clearAll          ();
    static inline int        getCurBufModeRead () { return m_curBufModeRead; }
    static        void       writeAmvpInfo     (const AmvpInfoT& src, const PredictionUnit& pu, RefPicList eRefList, int refIdx, InterPrediction* interPred = nullptr);
    static        void       writeAmvpInfo     (const AmvpInfoT& src, const int modeIdx, RefPicList eRefList, int refIdx);
    static        bool       readAmvpInfo      (      AmvpInfoT& dst, const PredictionUnit& pu, RefPicList eRefList, int refIdx, InterPrediction* interPred = nullptr);

  };
};

using EncAmvpBuf    = EncAmvpBufList::AmvpBufList<AMVPInfo,       EncAmvpBufList::NUM_BUF_MODES_MEM       >;
using EncAmvpBufAff = EncAmvpBufList::AmvpBufList<AffineAMVPInfo, EncAmvpBufList::NUM_BUF_MODES_AFFINE_MEM>;
#endif
//! \}

#endif // __INTERPREDICTION__
