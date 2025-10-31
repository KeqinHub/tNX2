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

/** \file     UnitTool.h
 *  \brief    defines operations for basic units
 */

#ifndef __UNITTOOLS__
#define __UNITTOOLS__

#include "Unit.h"
#include "UnitPartitioner.h"
#include "ContextModelling.h"
#include "InterPrediction.h"

// CS tools
namespace CS
{
  UnitArea getArea                    ( const CodingStructure &cs, const UnitArea &area, const ChannelType chType );
  bool   isDualITree                  ( const CodingStructure &cs );
#if MULTI_PASS_DMVR
  void   setMultiPassDmvrRefinedMotionField(CodingStructure &cs);
#else
  void   setRefinedMotionField(CodingStructure &cs);
#endif
#if EIP
  void   saveTemporalEipModel(CodingStructure &cs);
#endif
}   // namespace CS

// CU tools
namespace CU
{
#if JVET_AJ0085_SUBBLOCK_MERGE_MODE_EXTENSION
  bool hasAffineNb(const CodingUnit& cu);
  bool isAffineAllowed(const CodingUnit& cu);
  bool affineCtxInc(const CodingUnit& cu);
#endif
#if JVET_AG0276_NLIC
  bool isSecLicParaNeeded(const CodingUnit &cu);
  bool isPredRefined(const CodingUnit &cu);
  bool isAllowSecLicPara(const CodingUnit &cu);
  bool isTLCond(const CodingUnit &cu);
#endif
  static inline bool isIntra(const CodingUnit &cu)
  {
    return cu.predMode == MODE_INTRA;
  }

  static inline bool isInter(const CodingUnit &cu)
  {
    return cu.predMode == MODE_INTER;
  }

  static inline bool isIBC(const CodingUnit &cu)
  {
    return cu.predMode == MODE_IBC;
  }

  static inline bool isPLT(const CodingUnit &cu)
  {
    return cu.predMode == MODE_PLT;
  }

  bool isSameCtu                      (const CodingUnit &cu, const CodingUnit &cu2);
  bool isSameSlice                    (const CodingUnit &cu, const CodingUnit &cu2);
  bool isSameTile                     (const CodingUnit &cu, const CodingUnit &cu2);
  bool isSameSliceAndTile             (const CodingUnit &cu, const CodingUnit &cu2);
  bool isSameSubPic                   (const CodingUnit &cu, const CodingUnit &cu2);
  bool isLastSubCUOfCtu               (const CodingUnit &cu);
  uint32_t getCtuAddr                     (const CodingUnit &cu);
#if JVET_AG0117_CABAC_SPATIAL_TUNING
  bool isOnCtuBottom(const CodingUnit& cu);
#endif
#if INTRA_TMP
  Position getCtuXYAddr               (const CodingUnit& cu);
#endif
  int  predictQP                      (const CodingUnit& cu, const int prevQP );

  uint32_t getNumPUs                      (const CodingUnit& cu);
  void addPUs                         (      CodingUnit& cu);

  void saveMotionForHmvp(const CodingUnit &cu);
#if JVET_AD0188_CCP_MERGE
  void saveModelsInHCCP               (const CodingUnit &cu);
#endif
#if EIP
  void saveModelsInHEIP               (const CodingUnit &cu);
#endif
#if INTER_LIC
  bool isLICFlagPresent(const CodingUnit& cu);
#endif
  PartSplit getSplitAtDepth           (const CodingUnit& cu, const unsigned depth);
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  ModeType  getModeTypeAtDepth        (const CodingUnit& cu, const unsigned depth);
#endif

  uint32_t getNumNonZeroCoeffNonTsCorner8x8( const CodingUnit& cu, const bool lumaFlag = true, const bool chromaFlag = true );
  bool  isPredRegDiffFromTB(const CodingUnit& cu, const ComponentID compID);
  bool  isFirstTBInPredReg(const CodingUnit& cu, const ComponentID compID, const CompArea &area);
  bool  isMinWidthPredEnabledForBlkSize(const int w, const int h);
  bool  isBcwIdxCoded                 (const CodingUnit& cu);
  uint8_t  getValidBcwIdx(const CodingUnit &cu);
  bool bdpcmAllowed                   (const CodingUnit& cu, const ComponentID compID);
  bool isMtsAllowed                   (const CodingUnit& cu, const ComponentID compID);
#if JVET_AK0217_INTRA_MTSS
  bool isMdirAllowed                  (const CodingUnit& cu);
#endif
#if JVET_AC0105_DIRECTIONAL_PLANAR
  bool isDirectionalPlanarAvailable   (const CodingUnit &cu);
#endif
  bool    isLfnstEnabled              (const CodingUnit& cu);
#if JVET_W0119_LFNST_EXTENSION
  Size    getLfnstSize                (const CodingUnit& cu, const ChannelType chType);
#endif
  bool    getUseLfnstExtSignaling     (const CodingUnit& cu, int chIdx);
#if JVET_AC0130_NSPT
  // Checks SPS and dimension conditions
  bool    isNsptAllowed               (const CodingUnit& cu, int width, int height);
#endif
  bool    isLmcsEnabled               (const CodingUnit& cu, ComponentID compID, bool ctuFlag);

#if TIMD || SGPM || JVET_AH0136_CHROMA_REORDERING
  TemplateType deriveTimdRefType      ( int iCurX, int iCurY, uint32_t uiCurWidth, uint32_t uiCurHeight, int iTemplateWidth, int iTemplateHeight, int& iRefX, int& iRefY, uint32_t& uiRefWidth, uint32_t& uiRefHeight );
#endif

  inline bool canUseIbc(const UnitArea& a) { return a.lwidth() <= IBC_MAX_CU_SIZE && a.lheight() <= IBC_MAX_CU_SIZE; }

  PUTraverser traversePUs             (      CodingUnit& cu);
  TUTraverser traverseTUs             (      CodingUnit& cu);
  cPUTraverser traversePUs            (const CodingUnit& cu);
  cTUTraverser traverseTUs            (const CodingUnit& cu);

  bool  hasSubCUNonZeroMVd            (const CodingUnit& cu);
  bool  hasSubCUNonZeroAffineMVd      ( const CodingUnit& cu );

  uint8_t getSbtInfo                  (uint8_t idx, uint8_t pos);
  uint8_t getSbtIdx                   (const uint8_t sbtInfo);
  uint8_t getSbtPos                   (const uint8_t sbtInfo);
  uint8_t getSbtMode                  (const uint8_t sbtIdx, const uint8_t sbtPos);
  uint8_t getSbtIdxFromSbtMode        (const uint8_t sbtMode);
  uint8_t getSbtPosFromSbtMode        (const uint8_t sbtMode);
  uint8_t targetSbtAllowed            (uint8_t idx, uint8_t sbtAllowed);
  uint8_t numSbtModeRdo               (uint8_t sbtAllowed);
  bool    isSbtMode                   (const uint8_t sbtInfo);
  bool    isSameSbtSize               (const uint8_t sbtInfo1, const uint8_t sbtInfo2);
#if JVET_AJ0260_SBT_CORNER_MODE || JVET_AI0050_SBT_LFNST
  void    getSbtPosAndSize            ( const CodingUnit& cu, Position& pos, Size& size, uint8_t sbtMode );
#endif
  bool    getRprScaling(const SPS *sps, const PPS *curPPS, Picture *refPic, ScalingRatio &scalingRatio);
  void    checkConformanceILRP        (Slice *slice);
#if TMRL
  bool allowTmrl(const CodingUnit& cu);
#endif
#if DIMD  
  bool isObicAvail(const CodingUnit &cu);
#endif
#if DIMD || TIMD
  std::array<const CodingUnit *, MAX_NONADJACENT_CU> nonAdjacentNeighbours(const CodingUnit &cu);
  bool checkAvailBlocks(const CodingUnit &cu);
  bool isObicEligible(const CodingUnit *cu);
  void checkObicEligiblity(const CodingUnit *cu, static_vector<const CodingUnit*, MAX_CU_MAP> &cuNeighbours);
#endif
#if INTER_CCCM
  bool interCccmSearchAllowed(const CodingUnit& cu);
#endif
#if JVET_AK0059_MDIP
  bool allowMdip(const CodingUnit& cu);
#endif
  int getNumNonMPMs(const CodingUnit &cu);
#if INTRA_OBMC
  bool isIntraObmcAllowed(const CodingUnit &cu);
#endif
}

// PU tools
namespace PU
{
#if (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
  int  getItmpMergeCandidate      (const PredictionUnit& pu, std::vector<Mv>& pBvs
#if JVET_AH0200_INTRA_TMP_BV_REORDER
    , std::vector<Mv>& pSgpmMvs
#endif
  );
  bool validItmpBv                (const PredictionUnit& pu, int tmpXdisp, int tmpYdisp);
  bool checkValidIntraTmpMergeCand(const PredictionUnit& pu, Mv Bv);
#if JVET_AH0055_INTRA_TMP_ARBVP
  bool CheckBvAvailable(std::vector<Mv> &pBv, Mv curBv);
#endif
#if JVET_AH0200_INTRA_TMP_BV_REORDER
  bool validIBCItmpMv(const PredictionUnit& pu, Mv curMv, int templateSize);
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
  void  getSparseArBvMergeCandidate(const PredictionUnit& pu, std::vector<Mv>& pBvs, static_vector<TempLibFast, MTMP_NUM_SPARSE>& sparseMtmpCandList);
#endif
#endif
  int      getLMSymbolList(const PredictionUnit &pu, int *modeList);
#if JVET_AD0085_MPM_SORTING
  bool allowMPMSorted(const PredictionUnit& pu);
#endif
#if SECONDARY_MPM
  int      getIntraMPMs(const PredictionUnit &pu, uint8_t *mpm, uint8_t* nonMpm
#if PDP
                      , const bool& enableNonSortPDP = false
                      , const bool& mpmSort = false
#endif
#if JVET_AD0085_MPM_SORTING || PDP
                      , IntraPrediction* pIntraPred = nullptr
#endif
  );
#else
  int  getIntraMPMs(const PredictionUnit &pu, unsigned *mpm);
#endif
#if PDP
  bool determinePDPTemp(const PredictionUnit& pu);
#endif

#if INTRA_TMP
  bool          isTmp(const PredictionUnit& pu, const ChannelType& chType = ChannelType::LUMA);
#endif
#if EIP
  bool isEIP(const PredictionUnit& pu, const ChannelType& chType = ChannelType::LUMA);
#endif
  bool     isMIP(const PredictionUnit &pu, const ChannelType chType = ChannelType::LUMA);
  bool     isDMChromaMIP(const PredictionUnit &pu);
  uint32_t getIntraDirLuma(const PredictionUnit& pu
#if SGPM
                         , const int partIdx = 0
#endif
#if TIMD || TMRL
                         , const bool extPrecision = false
#endif
#if JVET_AH0136_CHROMA_REORDERING
                         , const bool isChroma = false
#endif
  );
  void     getIntraChromaCandModes(const PredictionUnit &pu, unsigned modeList[NUM_CHROMA_MODE]);
#if SGPM
  uint32_t getFinalIntraMode(const PredictionUnit& pu, const ChannelType& chType, const int partIdx = 0);
  uint32_t getCoLocatedIntraLumaMode(const PredictionUnit& pu, const int partIdx = 0);
#else
  uint32_t getFinalIntraMode(const PredictionUnit& pu, const ChannelType& chType);
  uint32_t getCoLocatedIntraLumaMode(const PredictionUnit& pu);
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  uint32_t getCoLocatedIdxRepresentationPnn(const PredictionUnit& pu);
#endif
  int      getWideAngle(const TransformUnit &tu, const uint32_t dirMode, const ComponentID compID);
#if TIMD
  bool isTimdApplicable(const PredictionUnit &pu);
  int canTimdMergeImplicitDst7(const TransformUnit &tu);
  bool canTimdMerge(const PredictionUnit &pu);
  bool hasTimdMergeCandidate(const PredictionUnit &pu);
#endif
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  bool hasCcpMergeAdjustFlag( const PredictionUnit& pu );
#endif
#if SGPM
  bool isSgpm(const PredictionUnit& pu, const ChannelType& chType = ChannelType::LUMA);
  void getSgpmIntraMPMs(const PredictionUnit& pu, uint8_t* mpm, uint8_t splitDir, uint8_t shape);
  bool sgpmUsesTIMD(const PredictionUnit& pu);
#if RSGPM
  bool isRegressionSgpm(const PredictionUnit& pu);
  bool isRegressionSgpmAllow(const PredictionUnit& pu);
#endif
#endif
#if MULTI_PASS_DMVR || GPM_BASE_CHANGE
  uint32_t getBDMVRMvdThreshold(const PredictionUnit& pu);
#endif
#if TMRL_CHROMA
  bool hasChromaTmrl(const PredictionUnit& pu);
#endif

#if GPM_EXTENSION
  uint32_t getBiGpmThreshold(const PredictionUnit& pu);
  void     setGpmDirMode(PredictionUnit& pu);
  void     spanPuMv2DmvrBuffer(const PredictionUnit& pu, Mv* bdmvrSubPuMv0, Mv* bdmvrSubPuMv1);
  bool     useLargeBlend(const PredictionUnit& pu);
#endif
#if JVET_AH0136_CHROMA_REORDERING || JVET_AD0188_CCP_MERGE
  const PredictionUnit *getPUFromPos(const PredictionUnit &pu, const ChannelType &chType, const Position &refPos);
#endif
  const PredictionUnit &getCoLocatedLumaPU(const PredictionUnit &pu);

#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
  int getRoundMvComp(int x);
  void refineTmvpGetInterMergeSubPuMvpCand(InterPrediction* refineTmvpInterPred, const PredictionUnit &pu, MergeCtx& mrgCtx, RefineTmvpSbTmvpParams* refineTmvpSbTmvpParams, RefineTmvpSbTmvpSubParams* refineTmvpSbTmvpSubParams, int idxSbTmvpParams);
#endif
  void getInterMergeCandidates(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
      InterPrediction* refineTmvpInterPred,
#endif
      const PredictionUnit &pu, MergeCtx &mrgCtx, int mmvdList
      , const int &mrgCandIdx = -1
#if GPM_EXTENSION
    , bool enableTh4Gpm = false
#endif
  );
#if JVET_AG0276_NLIC || JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  void     getAltMergeCandidates(const PredictionUnit &pu, AltLMMergeCtx& cMrgCtx
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    , bool isLicInheritCand = false
#endif
  );
#if INTER_LIC
  void     getAltBRMergeCandidates(const PredictionUnit &pu, AltLMMergeCtx& cMrgCtx);
  bool     isValidAltMergeCandidate(const PredictionUnit &pu, bool isBRCand = false
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    , bool isLicInheritCand = false
#endif
  );
#else
  bool     isValidAltMergeCandidate(const PredictionUnit &pu
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    , bool isLicInheritCand = false
#endif
  );
#endif
  uint32_t getAltMergeMvdThreshold(const PredictionUnit &pu);
#endif
  void getIBCMergeCandidates(const PredictionUnit& pu, MergeCtx& mrgCtx, const int mrgCandIdx);
  bool isValidBv(const PredictionUnit& pu, int xPos, int yPos, int width, int height, int picWidth, int picHeight, int xBv, int yBv, int ctuSize
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
               , int xFilterTap = 0, int yFilterTap = 0, ComponentID compID = COMPONENT_Y
#endif
  );
#if JVET_AA0070_RRIBC
  void rribcAdjustMotion(const PredictionUnit &pu, const Position *cPos, MotionInfo &miNeighbor, InterPrediction* interPred = nullptr);
#endif
#if  IBC_LIST_MODIFY || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  bool checkIsIBCCandidateValid(const PredictionUnit &pu
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                              ,       MotionInfo miNeighbor
                              , int  filterIdx = 0
#else
                              , const MotionInfo miNeighbor
#endif
                              , bool isRefTemplate = false, bool isRefAbove = false
  );
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
#if JVET_AE0169_BIPREDICTIVE_IBC
  bool checkIsIBCCandidateValidBi(const PredictionUnit &pu, MotionInfo miNeighbor);
#endif
  uint32_t checkValidBvPU (const PredictionUnit& pu, ComponentID compID,                                Mv mv, bool ignoreFracMv = false, int filterIdx = 0);
  uint32_t checkValidBv   (const PredictionUnit& pu, ComponentID compID, int compWidth, int compHeight, Mv mv, bool ignoreFracMv = false, int filterIdx = 0
                         , bool isFinalMC = false // this flag is for non-normative SW speedup
                         , bool checkAllRefValid = false
  );
#endif
#if INTRA_OBMC
  bool checkValidBvModeForObmc(const PredictionUnit &pu, const PredictionUnit &puNeighbor, MotionInfo miNeighbor);
#endif

#if JVET_AA0061_IBC_MBVD
  void getIbcMbvdMergeCandidates(const PredictionUnit &pu, MergeCtx& mrgCtx, int numValidBv);
#if JVET_AE0169_BIPREDICTIVE_IBC
  int32_t getIbcMbvdEstBits      (const PredictionUnit &pu, int mmvdMergeCand, int mmvdMergeCand1 = -1);
#else
  int32_t getIbcMbvdEstBits      (const PredictionUnit &pu, unsigned int mmvdMergeCand);
#endif
#endif
  void getInterMMVDMergeCandidates(const PredictionUnit &pu, MergeCtx &mrgCtx);
  int getDistScaleFactor(const int &currPOC, const int &currRefPOC, const int &colPOC, const int &colRefPOC);
  bool isDiffMER                      (const Position &pos1, const Position &pos2, const unsigned plevel);
  bool getColocatedMVP                (const PredictionUnit &pu, const RefPicList &eRefPicList, const Position &pos, Mv& rcMv,
#if !JVET_Y0134_TMVP_REFPIC
                                       const
#endif
                                       int &refIdx
                                     , bool sbFlag
#if JVET_Y0134_TMVP_REFPIC
                                     , bool adaptiveRefPic
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
                                     , RefineTmvpTmvpFirstPassParams* refineTmvpFirstPassParams = nullptr
#endif
                                     );
  void fillMvpCand                    (      PredictionUnit &pu, const RefPicList &eRefPicList, const int &refIdx, AMVPInfo &amvpInfo
#if ENABLE_AMVP_INFO_CACHE || JVET_AL0214_MV_REFINEMENT_FOR_TMVP
                                     , InterPrediction* interPred = nullptr
#endif
#if MULTI_HYP_PRED
                                     , bool amvp4Mhp = false
#endif
  );
  void fillIBCMvpCand                 (PredictionUnit &pu, AMVPInfo &amvpInfo
#if JVET_AE0169_BIPREDICTIVE_IBC
                                     , MergeCtx* returnMergeCtxUsedInMvpDerivation = nullptr
#endif
  );
  void fillAffineMvpCand              (
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
      InterPrediction* refineTmvpInterPred,
#endif
      PredictionUnit &pu, const RefPicList &eRefPicList, const int &refIdx, AffineAMVPInfo &affiAMVPInfo);
  bool addMVPCandUnscaled(const PredictionUnit &pu, const RefPicList &eRefPicList, const int &refIdx,
                          const Position &pos, const MvpDir &eDir, AMVPInfo &amvpInfo);
#if GDR_ENABLED
  void xInheritedAffineMv(const PredictionUnit &pu, const PredictionUnit *puNeighbour, RefPicList eRefPicList,
                          Mv rcMv[3], bool rcMvSolid[3], MvpType rcMvType[3], Position rcMvPos[3]);
#endif
  void xInheritedAffineMv             ( const PredictionUnit &pu, const PredictionUnit* puNeighbour, RefPicList eRefPicList, Mv rcMv[3] );
  bool addMergeHmvpCand(const CodingStructure &cs, MergeCtx &mrgCtx, const int &mrgCandIdx,
                        const uint32_t maxNumMergeCandMin1, int &cnt, const bool isAvailableA1,
                        const MotionInfo &miLeft, const bool isAvailableB1, const MotionInfo &miAbove
#if !IBC_ARMC_TM
                      , const bool ibcFlag, const bool isGt4x4
#endif
#if GDR_ENABLED || IBC_LIST_MODIFY
                      , const PredictionUnit& pu
#if GDR_ENABLED
                      , bool& allCandSolidInAbove
#endif
#endif
                      , const uint32_t mvdSimilarityThresh = 1
  );
#if IBC_ARMC_TM
  bool addIbcMergeHmvpCand               (const CodingStructure& cs, MergeCtx& mrgCtx, const int& mrgCandIdx, const uint32_t maxNumMergeCandMin1, int& cnt
                                        , const PredictionUnit& pu
#if GDR_ENABLED
                                        , bool& allCandSolidInAbove
#endif
                                        , const uint32_t mvdSimilarityThresh = 1
  );
#endif
  void addAMVPHMVPCand                (const PredictionUnit &pu, const RefPicList eRefPicList, const Picture* currRefPic, AMVPInfo &info);
  bool addAffineMVPCandUnscaled       ( const PredictionUnit &pu, const RefPicList &refPicList, const int &refIdx, const Position &pos, const MvpDir &dir, AffineAMVPInfo &affiAmvpInfo
#if GPM_EXTENSION || (AFFINE_MERGE_CAND_EXT && !HIST_AFF_CLEANUP)
                                      , int aiNeibeInherited[5]
                                      , bool checkAffGPM = false
#endif
  );
#if AFFINE_MERGE_CAND_EXT
  void xGetAffineMvFromLUT(AffineMotionInfo* affHistInfo, int rParameters[4]);
  bool checkLastAffineMergeCandRedundancy(const PredictionUnit& pu, AffineMergeCtx& affMrgCtx);

  bool addOneAffineMergeHMVPCand(const PredictionUnit& pu, AffineMergeCtx& affMrgCtx,
                                 static_vector<AffineMotionInfo, MAX_NUM_AFF_HMVP_CANDS>* lutAff, int affHMVPIdx,
                                 const MotionInfo& mvInfo, Position neiPosition, int iGBiIdx
#if INTER_LIC
                                 ,
                                 bool bICflag
#endif
  );
  bool addSpatialAffineMergeHMVPCand(const PredictionUnit& pu, AffineMergeCtx& affMrgCtx,
                                     static_vector<AffineMotionInfo, MAX_NUM_AFF_HMVP_CANDS>* lutAff, int affHMVPIdx,
                                     const PredictionUnit* neiPUs[], Position neiPositions[], int iNeiNum,
                                     const int mrgCandIdx = -1);
  bool addSpatialAffineAMVPHMVPCand(PredictionUnit& pu, const RefPicList& eRefPicList, const int& refIdx,
                                    AffineAMVPInfo&                                          affiAMVPInfo,
                                    static_vector<AffineMotionInfo, MAX_NUM_AFF_HMVP_CANDS>* lutAff, int iHMVPlistIdx,
                                    int neiIdx[], int iNeiNum, int aiNeibeInherited[], bool bFoundOne);
  bool addMergeHMVPCandFromAffModel(const PredictionUnit& pu, MergeCtx& mrgCtx, const int& mrgCandIdx, int& cnt
#if GPM_EXTENSION
                                    ,
                                    const uint32_t mvdSimilarityThresh = 1
#endif
  );
  bool addOneMergeHMVPCandFromAffModel(const PredictionUnit& pu, MergeCtx& mrgCtx, int& cnt,
                                       static_vector<AffineMotionInfo, MAX_NUM_AFF_HMVP_CANDS>* lutAff, int listIdx,
                                       const MotionInfo& mvInfo, Position neiPosition
#if INTER_LIC
                                       ,bool bICflag
#endif
    ,int iGBiIdx ,const uint32_t mvdSimilarityThresh = 1);

  bool addOneInheritedHMVPAffineMergeCand(const PredictionUnit& pu, AffineMergeCtx& affMrgCtx,
                                          static_vector<AffineInheritInfo, MAX_NUM_AFF_INHERIT_HMVP_CANDS>& lutAffInherit,
                                          int                                                               affHMVPIdx);
  void xGetAffineMvFromLUT(short affineParameters[4], int rParameters[4]);
  void deriveMVsFromAffineParameters(const PredictionUnit& pu, Mv rcMv[3], int* affinePara, const Mv& cBaseMv, const Position& cBasePos);
  void storeAffParas(int* affinePara);
  void deriveCenterMVFromAffineParameters(const PredictionUnit& pu, Mv& rcMv, int* affinePara, const Mv& cBaseMv,
                                          const Position& cBasePos);
  bool checkLastAffineAMVPCandRedundancy(const PredictionUnit& pu, AffineAMVPInfo& affiAMVPInfo);
#endif
#if AFFINE_MERGE_CAND_EXT || JVET_AG0276_NLIC
  void deriveAffineParametersFromMVs(const PredictionUnit& pu, const Mv acMvTemp[3], int* affinePara, AffineModel affModel);
#endif
#if AMVP_MERGE_MODE
  bool checkIsValidMergeMvCand(const PredictionUnit &pu, const int8_t mergeRefIdx[NUM_REF_PIC_LIST_01]);
  bool isAmvpMergeMode(const PredictionUnit &pu);
#endif
  bool isBipredRestriction            (const PredictionUnit &pu);
  void spanMotionInfo                 (      PredictionUnit &pu, const MergeCtx &mrgCtx = MergeCtx()
#if MULTI_HYP_PRED
    , bool skipSpanSCC = false
#endif 
  );
  void spanMotionInfo                 (      PredictionUnit &pu, const MotionBuf& subPuMvpMiBuf
#if MULTI_HYP_PRED
    , bool skipSpanSCC = false
#endif 
  );
#if MULTI_PASS_DMVR
  void spanDmvrDeltaMvL0              (      PredictionUnit &pu, Mv* bdmvrSubPuMv0, Mv* bdmvrSubPuMv1, Mv* bdofSubPuMvOffset);
#endif

  void applyImv(PredictionUnit &pu, MergeCtx &mrgCtx, InterPrediction *interPred = nullptr);
#if GDR_ENABLED
#if AFFINE_MERGE_CAND_EXT
  bool getAffineControlPointCand(const PredictionUnit& pu, MotionInfo mi[4], bool isAvailable[4], int verIdx[4], int8_t bcwIdx, int modelIdx, int verNum, AffineMergeCtx& affMrgCtx, bool isEncodeGdrClean, bool modelSolid[6]);
#else
  void getAffineControlPointCand(const PredictionUnit& pu, MotionInfo mi[4], bool isAvailable[4], int verIdx[4], int8_t bcwIdx, int modelIdx, int verNum, AffineMergeCtx& affMrgCtx, bool isEncodeGdrClean, bool modelSolid[6]);
#endif
#else
#if AFFINE_MERGE_CAND_EXT
  bool getAffineControlPointCand(const PredictionUnit& pu, MotionInfo mi[4], bool isAvailable[4], int verIdx[4], int8_t bcwIdx, int modelIdx, int verNum, AffineMergeCtx& affMrgCtx);
#else
  void getAffineControlPointCand(const PredictionUnit &pu, MotionInfo mi[4], bool isAvailable[4], int verIdx[4], int8_t bcwIdx, int modelIdx, int verNum, AffineMergeCtx& affMrgCtx);
#endif
#endif
#if JVET_AL0160_SBSMVP
  int  getNeiAffNum(const PredictionUnit& pu);
  bool isInsertSubSmvp(const PredictionUnit& pu, AffineMergeCtx &affMrg, int affThres = 1);
  bool isSubMvAvail(const PredictionUnit& pu, Position neiPos, int sbSmvpType, MotionInfo& subMvInfo, MotionInfo& fistSubMvInfo, bool& allTheSame, bool isFirstSubMv = false);
  bool deriveOneSubMv(const PredictionUnit& pu, Position neiPos, int sbSmvpType, MotionInfo& subMvInfo);
  bool checkSimilarMotion(const MotionInfo& mvInfoA, const MotionInfo& mvInfoB, uint32_t mvdSimilarityThresh = 2);
  bool getOneSbSmvpCand(const PredictionUnit& pu, MergeCtx& mrgCtx, int sbSmvpType);
  void setMotion2Buf(const PredictionUnit& pu, MergeCtx& mrgCtx, MotionInfo mi, MotionBuf &mb, int bufX, int bufY, int bufW, int bufH);
#endif
#if AFFINE_MERGE_CAND_EXT || AFFINE_DMVR
  void xCalcRMVFParameters(std::vector<RMVFInfo>& mvpInfoVec, int64_t dMatrix[2][4], int64_t sumbb[2][3][3], int64_t sumeb[2][3], uint8_t shift, uint16_t addedSize);
#endif 
#if AFFINE_MERGE_CAND_EXT
  void xReturnMvpVec(std::vector<RMVFInfo> mvp[NUM_REF_PIC_LIST_01][MAX_NUM_REF], const PredictionUnit& pu, const Position& pos);
  int  getRMVFAffineGuideCand(const PredictionUnit& pu, const PredictionUnit& abovePU, AffineMergeCtx& affMrgCtx, std::vector<RMVFInfo> mvp[NUM_REF_PIC_LIST_01][MAX_NUM_REF], int mrgCandIdx = -1
#if JVET_AG0276_NLIC
    , AltLMAffineMergeCtx* altAffineMergeCtx = NULL
#if INTER_LIC
    , AltLMAffineMergeCtx* altBRAffineMergeCtx = NULL
#endif
#endif
  );
  Position convertNonAdjAffineBlkPos(const Position& pos, int curCtuX, int curCtuY);
  void collectNeiMotionInfo(std::vector<RMVFInfo> mvpInfoVec[NUM_REF_PIC_LIST_01][MAX_NUM_REF], const PredictionUnit& pu);
  int  getMvDiffThresholdByWidthAndHeight(const PredictionUnit& pu, bool width);
  bool xCPMVSimCheck(const PredictionUnit& pu, AffineMergeCtx& affMrgCtx, Mv curCpmv[2][3], unsigned char curdir, const int8_t curRefIdx[2], const AffineModel curType, const int bcwIdx);
  void getNonAdjCstMergeCand(const PredictionUnit& pu, AffineMergeCtx& affMrgCtx, const int mrgCandIdx = -1);
  int  getNonAdjAffParaDivFun(int num1, int num2);
  bool addNonAdjAffineConstructedCPMV(const PredictionUnit& pu, MotionInfo miNew[4], bool isAvaNew[4], Position pos[4], int8_t bcwId, AffineMergeCtx& affMrgCtx, int mrgCandIdx);
#endif
#if CMVP
  void getChainedNonAdjCstMergeCand(const PredictionUnit &pu, AffineMergeCtx &affMrgCtx, int list, const int mrgCandIdx = -1);
  void getChainedCstMergeCand(const PredictionUnit &pu, AffineMergeCtx &affMrgCtx, int list, const int mrgCandIdx = -1);
  void deriveChainedMVForAff(const PredictionUnit &pu, int list, MvField mvField, const MotionInfo miCascaded, int& interDir, int8_t* chainedRefIdx, Mv* chainedMv);
#endif
#if AFFINE_DMVR
  int deriveAffineSubBlkSize(const int sz, const int minSbSz, const int deltaMvX, const int deltaMvY, const int shift);
  void deriveAffineCandFromMvField(Position posLT, const int width, const int height, std::vector<RMVFInfo> mvInfoVec, Mv mvAffi[3]);
#endif
  void getAffineMergeCand(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
      InterPrediction* refineTmvpInterPred, RefineTmvpSbTmvpParams* refineTmvpSbTmvpParams, RefineTmvpSbTmvpSubParams* refineTmvpSbTmvpSubParams,
#endif
      const PredictionUnit& pu, AffineMergeCtx& affMrgCtx,
#if AFFINE_MMVD
      int mrgCandIdx = -1, bool isAfMmvd = false
#else
      const int mrgCandIdx = -1
#endif
#if GPM_EXTENSION || INTER_LIC
                           ,bool skipSbTmvp = false
#endif
                         );
#if JVET_AG0276_NLIC
  void getAltLMAffineMergeCand(const PredictionUnit &pu, AltLMAffineMergeCtx& altLMAffMrgCtx);
#if INTER_LIC
  void getAltLMBRAffineMergeCand(const PredictionUnit &pu, AltLMAffineMergeCtx& altLMAffMrgCtx);
#endif
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  bool isAffBMMergeFlagCoded ( const PredictionUnit& pu );
  bool checkBDMVR4Affine     ( const PredictionUnit& pu );
  void getBMAffineMergeCand (
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
      InterPrediction* refineTmvpInterPred,
#endif
      const PredictionUnit& pu, AffineMergeCtx& affineBMMergeCtx, int mrgCandIdx = -1 );
  bool getBMNonAdjCstMergeCand ( const PredictionUnit& pu, AffineMergeCtx& affMrgCtx, const int mrgCandIdx = -1 );
#endif
#if AFFINE_MMVD
  void    getAfMmvdMvf(const PredictionUnit& pu, const AffineMergeCtx& affineMergeCtx, std::array<MvField[2], AFFINE_MAX_NUM_CP>& mvfMmvd, const uint16_t afMmvdBaseIdx, const uint16_t offsetStep, const uint16_t offsetDir);
  uint8_t getMergeIdxFromAfMmvdBaseIdx(const AffineMergeCtx& affMrgCtx, uint16_t afMmvdBaseIdx);
#endif
  void setAllAffineMvField(PredictionUnit &pu, std::array<MvField[2], AFFINE_MAX_NUM_CP> &mvField, RefPicList eRefList);
  void setAllAffineMv                 (      PredictionUnit &pu, Mv affLT, Mv affRT, Mv affLB, RefPicList eRefList, bool clipCPMVs = false );
#if MULTI_PASS_DMVR_EXTENSION
  void setAffineBdofRefinedMotion     (      PredictionUnit &pu, Mv* mvBufCommonAffineBDOF);
  bool checkDoAffineBdofRefine        (const PredictionUnit &pu);
#endif
  bool getInterMergeSubPuMvpCand(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
      InterPrediction* refineTmvpInterPred, RefineTmvpSbTmvpParams* refineTmvpSbTmvpParams, RefineTmvpSbTmvpSubParams* refineTmvpSbTmvpSubParams,
#endif
      const PredictionUnit &pu, MergeCtx &mrgCtx, const int count, int mmvdList);
  bool getInterMergeSubPuRecurCand(const PredictionUnit &pu, MergeCtx &mrgCtx, const int count);
  bool isBiRefScaled(const CodingStructure& cs, const int refIdx0, const int refIdx1);
  bool isSimpleSymmetricBiPred(const PredictionUnit &pu);
#if MULTI_PASS_DMVR_EXTENSION
  bool isSimpleSymmetricGenBiPred(const PredictionUnit &pu);
#endif
#if JVET_AJ0097_BDOF_LDB
  bool isBiPredFromSameDirUnEqDistPoc(const PredictionUnit& pu, bool resetRefIdx = true, int refIdx0 = -99, int refIdx1 = -99);
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
  bool isMergeIndexBDOFCondition(const PredictionUnit& pu);
#endif
#if JVET_AL0081_BDOF_LDB_MV_REFINE
  uint8_t getLdbMvRefineMode(const PredictionUnit& pu);
#endif
#endif
  void restrictBiPredMergeCandsOne    (PredictionUnit &pu);
#if JVET_AG0098_AMVP_WITH_SBTMVP
  void getAmvpSbTmvp(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
      InterPrediction* refineTmvpInterPred,
#endif
      PredictionUnit& pu, MergeCtx& mrgCtx, const Mv mvShift);
  void clipColPos(int& posX, int& posY, const PredictionUnit& pu);
#endif
#if ENABLE_OBMC
  unsigned int getSameNeigMotion(PredictionUnit &pu, MotionInfo& mi, Position off, int  iDir, int& iLength, int iMaxLength, uint8_t checkLevel = 0);
  bool identicalMvOBMC(MotionInfo curMI, MotionInfo neighMI, bool bLD);
  void scalePositionInRef(PredictionUnit& pu, const SPS* sps, const PPS* pps, RefPicList refList, int refIdx, Position& PosY);
  void spanSCCInfo(PredictionUnit& pu);
  bool getNeighborMotion(PredictionUnit& pu, MotionInfo& currMi, MotionInfo& mi, Position nbPos);
#if OBMC_MVD_BASED_SPEED_UP
  void nbrDisableOnThr(MotionInfo currMi, MotionInfo neighMi, bool& isNbrAvail, int minThr
#if OBMC_MI_BASED_BEST_NBR
                       ,
                       int& mvdSum
#endif
  );
#endif
#if OBMC_MI_BASED_BEST_NBR
  void getPrunedNbrList(MotionInfo& currMi, MotionInfo* NeighMi, int* mvdSum, std::vector<bool>& nbrAvailBefore,
                        std::vector<bool>& nbrAvailAfter);
#endif
#endif
  bool isLMCMode                      (                          unsigned mode);
#if MMLM
  bool isMultiModeLM (unsigned mode);
#endif
#if JVET_Z0050_CCLM_SLOPE
  bool hasCclmDeltaFlag(const PredictionUnit &pu, const int mode = -1);
#endif
#if JVET_AA0126_GLM
  bool hasGlmFlag(const PredictionUnit &pu, const int mode = -1);
#endif
  bool isLMCModeEnabled(const PredictionUnit &pu, unsigned mode);
#if CONVO_CROSS_COMP_MODEL
  void getCccmRefLineNum  (const PredictionUnit& pu, const Area area, int& th, int& tv);
#endif
#if INTRA_CHROMA_CCCM
  bool cccmSingleModeAvail(const PredictionUnit& pu, int intraMode);
  bool cccmMultiModeAvail (const PredictionUnit& pu, int intraMode);
#endif

#if JVET_AD0120_LBCCP
  bool hasLbccpFlag(const PredictionUnit &pu, int intraMode);
  bool isMultiModel(int intraMode);
#endif
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  bool  hasDecoderDerivedCCP(const PredictionUnit &pu);
#endif
  void getGeoMergeCandidates          (
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
      InterPrediction* refineTmvpInterPred,
#endif
      const PredictionUnit &pu, MergeCtx &GeoMrgCtx);
  void spanGeoMotionInfo( PredictionUnit &pu,
                          const MergeCtx &GeoMrgCtx,
#if GPM_EXTENSION
                          const AffineMergeCtx& geoAffMrgCtx,
#endif
                          const uint8_t splitDir,
                          const MergeIdxPair &candIdx
#if GPM_EXTENSION
                        , Mv* bdofSubPuMvOffsetPart0 = nullptr
                        , Mv* bdofSubPuMvOffsetPart1 = nullptr
#endif
  );
#if ENABLE_OBMC
  void spanGeoMotionInfoOnePart( PredictionUnit& pu
#if GPM_EXTENSION
                                ,bool hasRefine = false
                                ,Mv* bdofSubPuMvOffset = nullptr
#endif
  );
#endif
#if INTER_LIC
  void spanLicFlags(PredictionUnit &pu, const bool LICFlag);
  bool isOppositeLIC(const PredictionUnit &pu);
  bool hasOppositeLICFlag(const PredictionUnit &pu);
#endif
  bool addNeighborMv  (const Mv& currMv, static_vector<Mv, IBC_NUM_CANDIDATES>& neighborMvs);
  void getIbcMVPsEncOnly(PredictionUnit &pu, static_vector<Mv, IBC_NUM_CANDIDATES>& mvPred);
  bool getDerivedBV(PredictionUnit &pu, const Mv& currentMv, Mv& derivedMv
#if JVET_AE0169_BIPREDICTIVE_IBC
                  , Mv& derivedMvL1
#endif
  );
  bool checkDMVRCondition(const PredictionUnit& pu);
#if AFFINE_DMVR
  bool checkDMVR4AffineCondition(const PredictionUnit& pu);
#if JVET_AG0135_AFFINE_CIIP
  bool checkDMVR4CIIPAffineCondition(const PredictionUnit& pu);
#endif
  bool checkBDMVRCpmvRefinementPuUsage(const PredictionUnit& pu);
#endif
#if ADAPT_DMVR
  bool isBMMergeFlagCoded(const PredictionUnit& pu);
  bool addBMMergeHMVPCand(const CodingStructure &cs, MergeCtx& mrgCtx, const int& mrgCandIdx, const uint32_t maxNumMergeCandMin1, int &cnt
    , const bool isAvailableA1, const MotionInfo miLeft, const bool isAvailableB1, const MotionInfo miAbove, const bool ibcFlag, const bool isGt4x4
#if CMVP
    , MergeCtx& tmpMrgCtx, int& tmpMrgIdx
#endif
    , const uint32_t mvdSimilarityThresh = 1
  );
  void getInterBMCandidates(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
      InterPrediction* refineTmvpInterPred,
#endif
      const PredictionUnit &pu, MergeCtx& mrgCtx, const int& mrgCandIdx = -1);
#if CMVP
  void getBMCMVPMergeCandidates(const PredictionUnit &pu, MergeCtx& mergeCtx, MergeCtx& tmpMrgCtx, int maxNumMergeCand, int& cnt);
#endif
#endif
#if ADAPT_DMVR || JVET_AG0276_NLIC
  bool isBiPredFromDifferentDirEqDistPoc(const PredictionUnit& pu, int refIdx0, int refIdx1);
#endif
#if MULTI_PASS_DMVR
  bool checkBDMVRCondition(const PredictionUnit& pu);
#endif
  void getNeighborAffineInfo(const PredictionUnit& pu, int& numNeighborAvai, int& numNeighborAffine);

  static inline bool dmvrBdofSizeCheck(const PredictionUnit &pu)
  {
#if MULTI_PASS_DMVR_EXTENSION || INTER_RM_SIZE_CONSTRAINTS
    return true;
#endif
    return pu.lheight() >= 8 && pu.lwidth() >= 8 && pu.lheight() * pu.lwidth() >= 128;
  }
#if GPM_EXTENSION || JVET_AC0112_IBC_GPM
  void getGeoIntraMPMs(const PredictionUnit& pu, uint8_t* mpm, uint8_t splitDir, uint8_t shape
#if DIMD
    , int dimdMode = -1
#endif
#if TIMD
    , int timdMode = -1
#endif
  );
#endif
#if GPM_EXTENSION
  bool gpmIntraAvail(const PredictionUnit& pu);

  bool isAffineGPMValid(const PredictionUnit& pu);
  void getGeoAffMergeCandidates(PredictionUnit& pu, AffineMergeCtx& gpmAffMrgCtx, InterPrediction* pcInterPred
#if !JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    , AffineMergeCtx* affMergeCtx = NULL
#endif
  );

  bool gpmMmvdAvail(const PredictionUnit& pu);
  Mv   getGpmMmvdOffset(const bool extMMVD, const int mmvdIdx);
  void getGpmMmvdOffsetBi(PredictionUnit& pu, const int refIdxL0, const int refIdxL1, const Mv& baseMv, Mv mvOffsetBi[NUM_REF_PIC_LIST_01]);
#endif
#if JVET_AK0065_TALF && !ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
  uint32_t getTMMvdThreshold(const PredictionUnit& pu);
#endif
#if MULTI_HYP_PRED
  Mv   getMultiHypMVP(PredictionUnit &pu, const MultiHypPredictionData &mhData);
  AMVPInfo getMultiHypMVPCands(PredictionUnit &pu, const MultiHypPredictionData &mhData);
  AMVPInfo getMultiHypMVPCandsMerge(PredictionUnit &pu, const RefPicList eRefPicList, const int refIdx);
  AMVPInfo getMultiHypMVPCandsAMVP(PredictionUnit &pu, const RefPicList eRefPicList, const int refIdx);
#endif
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
  std::pair<uint32_t, uint32_t> getFinalIntraModeForTransform(const TransformUnit &tu, const ComponentID compID
#else
  uint32_t getFinalIntraModeForTransform  ( const TransformUnit &tu, const ComponentID compID
#endif
#if JVET_AK0217_INTRA_MTSS
    , bool& secondGroup
#endif
  );
#if NSPT_GROUPS
  int      getNSPTGroup              ( const TransformUnit &tu, const ComponentID compID
#if JVET_AK0217_INTRA_MTSS
    , bool secondGroup
#endif
  );
#endif

#if JVET_AD0188_CCP_MERGE || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  void ccpParamsToCclmModel(const ComponentID compID, const CcpModelCandidate& params, CclmModel& cclmModel);
  void cclmModelToCcpParams(const ComponentID compId, CcpModelCandidate& params, const CclmModel& cclmModel);
  void cccmModelToCcpParams(CcpModelCandidate& params, const CccmModel cccmModelCb[2], const CccmModel cccmModelCr[2], const int yThres = 0, const int cccmLumaOffset = 0);
  void ccpParamsToCccmModel(const CcpModelCandidate& params, CccmModel cccmModelCb[2], CccmModel cccmModelCr[2]);
#endif
#if JVET_AD0188_CCP_MERGE
  int getMeanValue(int sum, int div);
  

#if JVET_AA0126_GLM
  void glmModelToCcpParams(const ComponentID compId, CcpModelCandidate& params, const CccmModel& glmModel, const int lumaOffset);
  void ccpParamsToGlmModel(const ComponentID compId, const CcpModelCandidate& params, CccmModel& glmModel);
#endif
  bool  hasIntraCcpMerge(const PredictionUnit &pu);
  int   getIntraCcpCandidateList(const PredictionUnit &pu, CcpModelCandidate candList[], int selIdx = -1
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
    , CcpModelCandidate candList2[] = nullptr, int candNum = 0
#endif
  );
#endif
}

// TU tools
namespace TU
{
  uint32_t getNumNonZeroCoeffsNonTSCorner8x8(const TransformUnit &tu, const bool hasLuma = true,
                                             const bool hasChroma = true);
  bool isNonTransformedResidualRotated(const TransformUnit &tu, const ComponentID &compID);
  bool getCbf                         (const TransformUnit &tu, const ComponentID &compID);
  bool getCbfAtDepth                  (const TransformUnit &tu, const ComponentID &compID, const unsigned &depth);
  void setCbfAtDepth                  (      TransformUnit &tu, const ComponentID &compID, const unsigned &depth, const bool &cbf);
  bool isTSAllowed                    (const TransformUnit &tu, const ComponentID  compID);

  bool needsSqrt2Scale                ( const TransformUnit &tu, const ComponentID &compID );
  bool needsBlockSizeTrafoScale       ( const TransformUnit &tu, const ComponentID &compID );
  TransformUnit* getPrevTU          ( const TransformUnit &tu, const ComponentID compID );
  bool           getPrevTuCbfAtDepth( const TransformUnit &tu, const ComponentID compID, const int trDepth );
  int            getICTMode         ( const TransformUnit &tu, int jointCbCr = -1 );
#if SIGN_PREDICTION
  bool getDelayedSignCoding           (const TransformUnit &tu, const ComponentID compID);
  bool getUseSignPred                 (const TransformUnit &tu, const ComponentID compID);
  void predBorderResi                 (const Position blkPos, const CPelBuf &recoBuf, const CPelBuf &predBuf, const ComponentID compID,
                                       const uint32_t uiWidth, const uint32_t uiHeight, Pel *predResiBorder, const Pel defaultPel);
#endif

  bool isLfnstAppliedToComponent      (const TransformUnit &tu, const ComponentID compID);
  void setMtsLfnstParameters          (      TransformUnit &tu, const ComponentID compID, MtsType mtsIdx);
#if NSPT_GROUPS
  int getNsptGroup                    (const TransformUnit &tu, const ComponentID compID
#if JVET_AK0217_INTRA_MTSS
    , bool secondGroup
#endif
  );
#endif
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
  std::pair<uint32_t, uint32_t>
#else
  uint32_t
#endif
    getFinalIntraModeForTransform     (const TransformUnit &tu, const ComponentID compID
#if JVET_AK0217_INTRA_MTSS
    , bool& secondGroup
#endif
  );

#if INTER_CCCM
  bool interCccmAllowed(const TransformUnit& tu);
#endif
}

uint32_t getCtuAddr(const Position &pos, const PreCalcValues &pcv);
#if GREEN_METADATA_SEI_ENABLED
void writeGMFAOutput(FeatureCounterStruct& featureCounter, FeatureCounterStruct& featureCounterReference, std::string GMFAFile, bool lastFrame);
void featureToFile(std::ofstream& featureFile,int featureCounterReference[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1], std::string featureName,bool calcDifference=false,int featureCounter[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1]=NULL);
void countFeatures  (FeatureCounterStruct& featureCounterStruct, CodingStructure& cs, const UnitArea& ctuArea);
#endif
template<typename T, size_t N>
uint32_t updateCandListTmp(T uiMode, uint64_t uiCost, static_vector<T, N>& candModeList, static_vector<uint64_t, N>& candCostList
  , size_t uiFastCandNum = N, int* iserttPos = nullptr)
{
  CHECK(std::min(uiFastCandNum, candModeList.size()) != std::min(uiFastCandNum, candCostList.size()), "Sizes do not match!");
  CHECK(uiFastCandNum > candModeList.capacity(), "The vector is to small to hold all the candidates!");

  size_t i;
  size_t shift = 0;
  size_t currSize = std::min(uiFastCandNum, candCostList.size());

  while (shift < uiFastCandNum && shift < currSize && uiCost < candCostList[currSize - 1 - shift])
  {
    shift++;
  }

  if (candModeList.size() >= uiFastCandNum && shift != 0)
  {
    for (i = 1; i < shift; i++)
    {
      candModeList[currSize - i] = candModeList[currSize - 1 - i];
      candCostList[currSize - i] = candCostList[currSize - 1 - i];
    }
    candModeList[currSize - shift] = uiMode;
    candCostList[currSize - shift] = uiCost;
    if (iserttPos != nullptr)
    {
      *iserttPos = int(currSize - shift);
    }
    return 1;
  }
  else if (currSize < uiFastCandNum)
  {
    candModeList.insert(candModeList.end() - shift, uiMode);
    candCostList.insert(candCostList.end() - shift, uiCost);
    if (iserttPos != nullptr)
    {
      *iserttPos = int(candModeList.size() - shift - 1);
    }
    return 1;
  }
  if (iserttPos != nullptr)
  {
    *iserttPos = -1;
  }
  return 0;
}
template<typename Cand, typename Cost, size_t N>
uint32_t updateCandList(Cand uiMode, Cost uiCost, static_vector<Cand, N>& candModeList, static_vector<Cost, N>& candCostList
  , size_t uiFastCandNum = N, int* iserttPos = nullptr, const bool lowerIsBetter = true)
{
  CHECK(std::min(uiFastCandNum, candModeList.size()) != std::min(uiFastCandNum, candCostList.size()), "Sizes do not match!");
  CHECK(uiFastCandNum > candModeList.capacity(), "The vector is to small to hold all the candidates!");

  size_t i;
  size_t shift = 0;
  size_t currSize = std::min(uiFastCandNum, candCostList.size());

  const auto costIsBetter = [lowerIsBetter](Cost a, Cost b) -> bool { return lowerIsBetter ? a < b : a > b; };
  while (shift < uiFastCandNum && shift < currSize && costIsBetter(uiCost, candCostList[currSize - 1 - shift]))
  {
    shift++;
  }

  if (candModeList.size() >= uiFastCandNum && shift != 0)
  {
    for (i = 1; i < shift; i++)
    {
      candModeList[currSize - i] = candModeList[currSize - 1 - i];
      candCostList[currSize - i] = candCostList[currSize - 1 - i];
    }
    candModeList[currSize - shift] = uiMode;
    candCostList[currSize - shift] = uiCost;
    if (iserttPos != nullptr)
    {
      *iserttPos = int(currSize - shift);
    }
    return 1;
  }
  else if (currSize < uiFastCandNum)
  {
    candModeList.insert(candModeList.end() - shift, uiMode);
    candCostList.insert(candCostList.end() - shift, uiCost);
    if (iserttPos != nullptr)
    {
      *iserttPos = int(candModeList.size() - shift - 1);
    }
    return 1;
  }
  if (iserttPos != nullptr)
  {
    *iserttPos = -1;
  }
  return 0;
}
#if JVET_AC0112_IBC_GPM
template<size_t N>
uint32_t updateGeoIbcCandList(double uiCost, int splitDir, int mergeCand0, int mergeCand1, int mmvdCand0, int mmvdCand1,
  static_vector<double, N>& candCostList, static_vector<int, N>& geoSplitDirList, static_vector<int, N>& geoMergeCand0, static_vector<int, N>& geoMergeCand1, size_t uiFastCandNum)
{
  size_t i;
  size_t shift = 0;
  size_t currSize = std::min(uiFastCandNum, candCostList.size());

  while (shift < uiFastCandNum && shift < currSize && uiCost < candCostList[currSize - 1 - shift])
  {
    shift++;
  }

  if (candCostList.size() >= uiFastCandNum && shift != 0)
  {
    for (i = 1; i < shift; i++)
    {
      geoSplitDirList[currSize - i] = geoSplitDirList[currSize - 1 - i];
      geoMergeCand0[currSize - i] = geoMergeCand0[currSize - 1 - i];
      geoMergeCand1[currSize - i] = geoMergeCand1[currSize - 1 - i];
      candCostList[currSize - i] = candCostList[currSize - 1 - i];
    }
    geoSplitDirList[currSize - shift] = splitDir;
    geoMergeCand0[currSize - shift] = mergeCand0;
    geoMergeCand1[currSize - shift] = mergeCand1;
    candCostList[currSize - shift] = uiCost;
    return 1;
  }
  else if (currSize < uiFastCandNum)
  {
    geoSplitDirList.insert(geoSplitDirList.end() - shift, splitDir);
    geoMergeCand0.insert(geoMergeCand0.end() - shift, mergeCand0);
    geoMergeCand1.insert(geoMergeCand1.end() - shift, mergeCand1);
    candCostList.insert(candCostList.end() - shift, uiCost);
    return 1;
  }
  return 0;
}

template<size_t N>
void sortCandList(double uiCost, uint8_t mergeCand, static_vector<double, N>& candCostList, static_vector<uint8_t, N>& mergeCandList, int fastCandNum)
{
  size_t i;
  size_t shift = 0;
  size_t currSize = candCostList.size();
  CHECK(currSize > fastCandNum, "list overflow!");

  while (shift < currSize && uiCost < candCostList[currSize - 1 - shift])
  {
    shift++;
  }

  if (currSize == fastCandNum && shift != 0)
  {
    for (i = 1; i < shift; i++)
    {
      mergeCandList[currSize - i] = mergeCandList[currSize - 1 - i];
      candCostList[currSize - i] = candCostList[currSize - 1 - i];
    }
    mergeCandList[currSize - shift] = mergeCand;
    candCostList[currSize - shift] = uiCost;
  }
  else if (currSize < fastCandNum)
  {
    mergeCandList.insert(mergeCandList.end() - shift, mergeCand);
    candCostList.insert(candCostList.end() - shift, uiCost);
  }
}
#endif

bool     allowLfnstWithMip(const Size& block);
#if INTRA_TMP
bool     allowLfnstWithTmp();
#endif
uint32_t getLfnstIntraMode          ( int wideAngPredMode );
bool     getTransposeFlag           ( uint32_t intraMode  );
bool     getUseLfnstExtSignaling    ( const SPS& sps, int width, int height );
#if JVET_W0119_LFNST_EXTENSION
bool     getUseLfnst8               ( int width, int height );
bool     getUseLfnst16              ( int width, int height );
int      getLfnstMatrixDim          ( int width, int height, bool lfnstExtFlag );
#else
int      getLfnstMatrixDim          ( int width, int height );
#endif
#if JVET_AC0130_NSPT
int      getNsptMatrixDim           ( int width, int height );
// Checks dimension conditions
bool     isNsptAllowed              ( int width, int height );
#endif

#if JVET_AC0112_IBC_GPM || GPM_EXTENSION
template<size_t N>
void sortIntraCandList(double uiCost, uint8_t mergeCand, static_vector<double, N>& candCostList, static_vector<uint8_t, N>& intraCandList)
{
  size_t shift = 0;
  size_t currSize = candCostList.size();
  CHECK(currSize >= GEO_MAX_NUM_INTRA_CANDS, "list overflow!");

  while (shift < currSize && uiCost < candCostList[currSize - 1 - shift])
  {
    shift++;
  }

  intraCandList.insert(intraCandList.end() - shift, mergeCand);
  candCostList.insert(candCostList.end() - shift, uiCost);
}
#endif

#if JVET_Z0135_TEMP_CABAC
bool storeContexts(const Slice* slice, const int ctuXPosInCtus, const int ctuYPosInCtus);
#endif

#if TMRL
int getSpatialIpm(
#if JVET_AL0125_IMPROVEMENT_ON_MPM
                  bool planarDisable,
#endif
  const PredictionUnit& pu, uint8_t* spatialIpm, const int maxCands
    , bool extPrecision = false
#if PDP
                , const bool& pdpRefAvailable = false
                , const bool& mpmSort = false
#endif
#if JVET_AD0085_MPM_SORTING || PDP
                , IntraPrediction* pIntraPred = nullptr
#endif
);
void fillMPMList(
#if JVET_AL0125_IMPROVEMENT_ON_MPM
                 const bool& mpmSort, bool planarDisable,
#endif 
                 const PredictionUnit& pu, uint8_t* mpm, const int numToFill, const int numCand, bool extPrecision = false
#if PDP
               , const bool& pdpRefAvailable = false
#endif
);
void fillNonMPMList(uint8_t* mpm, uint8_t* nonMpm
#if PDP
               , const PredictionUnit& pu, const bool& pdpRefAvailable = false
#elif JVET_AK0059_MDIP
               , const PredictionUnit& pu
#endif
);
#endif
#if PDP
int getPDPPredMode(const SizeType& width, const SizeType& height, const uint8_t& uiMode, const bool includedMode[]);
#endif

#if EIP
Position getRecoLinesEIP(const CodingUnit& cu, const ComponentID compId);
bool     getAllowedEipMerge(const CodingUnit &cu, const ComponentID compId);
bool     getAllowedEip(const CodingUnit &cu, const ComponentID compId);
int getAllowedCurEip(const CodingUnit& cu, const ComponentID compId, static_vector<EIPInfo, NUM_DERIVED_EIP>& eipInfoList, bool bMmEip = false);
#endif


#if GPM_BASE_CHANGE
template<size_t N>
uint32_t updateGeoMMVDCandList(double uiCost, int splitDir, int mergeCand0, int mergeCand1, int mmvdCand0, int mmvdCand1,
  static_vector<double, N>& candCostList, static_vector<int, N>& geoSplitDirList, static_vector<int, N>& geoMergeCand0, static_vector<int, N>& geoMergeCand1,
#if GPM_EXTENSION
  static_vector<int, N>& geoMmvdCand0, static_vector<int, N>& geoMmvdCand1,
#endif
  size_t uiFastCandNum)
{
  CHECKD(std::min(uiFastCandNum, geoSplitDirList.size()) != std::min(uiFastCandNum, candCostList.size()), "Sizes do not match!");
  CHECKD(uiFastCandNum > candCostList.capacity(), "The vector is to small to hold all the candidates!");

  size_t i;
  size_t shift = 0;
  size_t currSize = std::min(uiFastCandNum, candCostList.size());

  while (shift < uiFastCandNum && shift < currSize && uiCost < candCostList[currSize - 1 - shift])
  {
    shift++;
  }

  if (candCostList.size() >= uiFastCandNum && shift != 0)
  {
    for (i = 1; i < shift; i++)
    {
      geoSplitDirList[currSize - i] = geoSplitDirList[currSize - 1 - i];
      geoMergeCand0[currSize - i]   = geoMergeCand0[currSize - 1 - i];
      geoMergeCand1[currSize - i]   = geoMergeCand1[currSize - 1 - i];
#if GPM_EXTENSION
      geoMmvdCand0[currSize - i]    = geoMmvdCand0[currSize - 1 - i];
      geoMmvdCand1[currSize - i]    = geoMmvdCand1[currSize - 1 - i];
#endif
      candCostList[currSize - i]    = candCostList[currSize - 1 - i];
    }
    geoSplitDirList[currSize - shift] = splitDir;
    geoMergeCand0[currSize - shift]   = mergeCand0;
    geoMergeCand1[currSize - shift]   = mergeCand1;
#if GPM_EXTENSION
    geoMmvdCand0[currSize - shift]    = mmvdCand0;
    geoMmvdCand1[currSize - shift]    = mmvdCand1;
#endif
    candCostList[currSize - shift]    = uiCost;
    return 1;
  }
  else if (currSize < uiFastCandNum)
  {
    geoSplitDirList.insert(geoSplitDirList.end() - shift, splitDir);
    geoMergeCand0.insert(geoMergeCand0.end() - shift, mergeCand0);
    geoMergeCand1.insert(geoMergeCand1.end() - shift, mergeCand1);
#if GPM_EXTENSION
    geoMmvdCand0.insert(geoMmvdCand0.end() - shift, mmvdCand0);
    geoMmvdCand1.insert(geoMmvdCand1.end() - shift, mmvdCand1);
#endif
    candCostList.insert(candCostList.end() - shift, uiCost);
    return 1;
  }
  return 0;
}

template<size_t N>
void sortCandList(double uiCost, int mergeCand, int mmvdCand, static_vector<double, N>& candCostList, static_vector<int, N>& mergeCandList, static_vector<int, N>& mmvdCandList, int fastCandNum)
{
  size_t i;
  size_t shift = 0;
  size_t currSize = candCostList.size();
  CHECKD(currSize > fastCandNum, "list overflow!");

  while (shift < currSize && uiCost < candCostList[currSize - 1 - shift])
  {
    shift++;
  }

  if (currSize == fastCandNum && shift != 0)
  {
    for (i = 1; i < shift; i++)
    {
      mergeCandList[currSize - i] = mergeCandList[currSize - 1 - i];
      mmvdCandList[currSize - i] = mmvdCandList[currSize - 1 - i];
      candCostList[currSize - i] = candCostList[currSize - 1 - i];
    }
    mergeCandList[currSize - shift] = mergeCand;
    mmvdCandList[currSize - shift] = mmvdCand;
    candCostList[currSize - shift] = uiCost;
  }
  else if (currSize < fastCandNum)
  {
    mergeCandList.insert(mergeCandList.end() - shift, mergeCand);
    mmvdCandList.insert(mmvdCandList.end() - shift, mmvdCand);
    candCostList.insert(candCostList.end() - shift, uiCost);
  }
}
#endif

#endif

#if JVET_AJ0249_NEURAL_NETWORK_BASED
bool isAllowedMultiple(const SizeType width, const SizeType height);
#endif

#if JVET_AK0059_MDIP
void buildExcludingMode(CodingUnit& cu, int *histogram, bool *includedMode);
#endif
