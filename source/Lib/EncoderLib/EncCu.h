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

/** \file     EncCu.h
    \brief    Coding Unit (CU) encoder class (header)
*/

#ifndef __ENCCU__
#define __ENCCU__

// Include files
#include "CommonLib/CommonDef.h"
#include "CommonLib/IntraPrediction.h"
#include "CommonLib/InterPrediction.h"
#include "CommonLib/TrQuant.h"
#include "CommonLib/Unit.h"
#include "CommonLib/UnitPartitioner.h"
#include "CommonLib/IbcHashMap.h"
#include "CommonLib/DeblockingFilter.h"
#if JVET_V0094_AF0112_BILATERAL_FILTER
#include "CommonLib/BilateralFilter.h"
#endif

#include "DecoderLib/DecCu.h"

#include "CABACWriter.h"
#include "IntraSearch.h"
#include "InterSearch.h"
#include "RateCtrl.h"
#include "EncModeCtrl.h"
//! \ingroup EncoderLib
//! \{

class EncLib;
class HLSWriter;
class EncSlice;
class EncGOP;

// ====================================================================================================================
// Class definition
// ====================================================================================================================

/// CU encoder class
struct GeoMergeCombo
{
  int splitDir;
  MergeIdxPair mergeIdx;
  double cost;
#if GPM_EXTENSION
  int mmvdIdx0;
  int mmvdIdx1;
#endif
#if GPM_EXTENSION
  bool refineP0;
  bool refineP1;
#endif
  GeoMergeCombo() : splitDir(0), mergeIdx{ 0, 0 }, cost(0.0)
#if GPM_EXTENSION
    , mmvdIdx0(0)
    , mmvdIdx1(0)
#endif
#if GPM_EXTENSION
    , refineP0(false)
    , refineP1(false)
#endif
  {};
  GeoMergeCombo(int _splitDir,
                const MergeIdxPair &idx,
                double _cost
#if GPM_EXTENSION
               ,int _mmvdIdx0
               ,int _mmvdIdx1
#endif
#if GPM_EXTENSION
              ,bool _refineP0
              ,bool _refineP1
#endif
  )
    : splitDir(_splitDir), mergeIdx(idx), cost(_cost)
#if GPM_EXTENSION
    , mmvdIdx0(_mmvdIdx0)
    , mmvdIdx1(_mmvdIdx1)
#endif
#if GPM_EXTENSION
    , refineP0(_refineP0)
    , refineP1(_refineP1)
#endif
  {};
};

#if GPM_BASE_CHANGE
struct GpmMergeInfo
{
  int splitDir;
#if GPM_EXTENSION
  int8_t bldIdx;

  std::array<bool, 2> isMMVD;
  std::array<int, 2> mmvdIdx;
  std::array<bool, 2> isIntra;
  std::array<bool, 2> isAffine;
  std::array<bool, 2> hasRefine;
  int8_t       gpmPartRefIdx[2][NUM_REF_PIC_LIST_01];
  AffineModel  gpmPartAffType[2];
  Mv           gpmPartmvAffi[2][NUM_REF_PIC_LIST_01][AFFINE_MAX_NUM_CP];
#endif
  MergeIdxPair mrgIdx;

  GpmMergeInfo() :
    splitDir(0),
#if GPM_EXTENSION
    bldIdx(GEO_BLEND_DEFAULT),
    isMMVD{ false, false },
    mmvdIdx{ 0, 0 },
    isIntra{ false, false },
    isAffine{ false, false },
    hasRefine{ false, false },
#endif
    mrgIdx{ 0, 0 }
  {
  };

  GpmMergeInfo( int _splitDir,
#if GPM_EXTENSION
                int8_t _bldIdx,

                bool _isMMVD0,
                int  _mmvdIdx0,
                bool _isMMVD1,
                int  _mmvdIdx1,
                bool _isIntra0,
                bool _isIntra1,
                bool _isAffine0,
                bool _isAffine1,

                bool _hasRefine0,
                bool _hasRefine1,
#endif
                const MergeIdxPair& _mrgIdx
              ) :
    splitDir(_splitDir),
#if GPM_EXTENSION
    bldIdx(_bldIdx),

    isMMVD{ _isMMVD0,_isMMVD1 },
    mmvdIdx{ _mmvdIdx0, _mmvdIdx1 },
    isIntra{ _isIntra0, _isIntra1 },
    isAffine{ _isAffine0, _isAffine1 },
    hasRefine{ _hasRefine0, _hasRefine1 },
#endif
    mrgIdx(_mrgIdx)
  {
  };

  void reset()
  {
    splitDir     = 0;
#if GPM_EXTENSION
    bldIdx = GEO_BLEND_DEFAULT;

    isMMVD[0] = false;
    isMMVD[1] = false;
    mmvdIdx[0] = 0;
    mmvdIdx[1] = 0;
    
    isIntra[0]   = false;
    isIntra[1]   = false;

    isAffine[0] = false;
    isAffine[1] = false;

    hasRefine[0] = false;
    hasRefine[1] = false;
#endif
    mrgIdx[0]    = 0;
    mrgIdx[1]    = 0;
  }
};
#endif

class GeoComboCostList
{
public:
  GeoComboCostList() {};
  ~GeoComboCostList() {};
  std::vector<GeoMergeCombo> list;

  void sortByCost()
  {
    std::stable_sort(list.begin(), list.end(),
                     [](const GeoMergeCombo &a, const GeoMergeCombo &b) { return a.cost < b.cost; });
  };
};

class FastGeoCostList
{
#if GPM_BASE_CHANGE
public:
  int m_maxNumGeoCand{ 0 };
  int m_maxNumGeoMmvdCand{ 0 };

  using CostArray = double[GEO_NUM_PARTITION_MODE][2];

  CostArray** m_singleDistList;

  FastGeoCostList() {}
  ~FastGeoCostList()
  {
    release();
  };

  void release()
  {
    for (int baseCand = 0; baseCand < m_maxNumGeoCand; baseCand++)
    {
      delete[] m_singleDistList[baseCand];
      m_singleDistList[baseCand] = nullptr;
    }
    m_singleDistList = nullptr;
  }

  void init(int maxNumGeoCand, int maxNumMmvdCand)
  {
    if (m_maxNumGeoCand != maxNumGeoCand || m_maxNumGeoMmvdCand != (maxNumMmvdCand + 1))
    {
      release();

      m_singleDistList = new CostArray* [maxNumGeoCand];
      for (int baseCand = 0; baseCand < maxNumGeoCand; baseCand++)
      {
        m_singleDistList[baseCand] = new CostArray[maxNumMmvdCand + 1];
      }

      m_maxNumGeoCand = maxNumGeoCand;
      m_maxNumGeoMmvdCand = maxNumMmvdCand + 1;
    }
  }

  void insert(int splitDir, int partIdx, int mergeIdx, int mmvdIdx, double cost)
  {
    CHECKD(splitDir >= GEO_NUM_PARTITION_MODE, "geoIdx is too large");
#if !JVET_AC0112_IBC_GPM
    CHECKD(mergeIdx >= m_maxNumGeoCand, "mergeIdx is too large");
#endif
    CHECKD(partIdx >= 2, "partIdx is too large");

    m_singleDistList[mergeIdx][mmvdIdx][splitDir][partIdx] = cost;
  }

  double getCost(const int splitDir, const int mergeIdx0, const int mmvdIdx0, const int mergeIdx1, const int mmvdIdx1)
  {
    return m_singleDistList[mergeIdx0][mmvdIdx0][splitDir][0] + m_singleDistList[mergeIdx1][mmvdIdx1][splitDir][1];
  }
#else
  int m_maxNumGeoCand{ 0 };

  using CostArray = double[GEO_NUM_PARTITION_MODE][2];

  CostArray *m_singleDistList{ nullptr };

public:
  FastGeoCostList() {}
  ~FastGeoCostList()
  {
    delete[] m_singleDistList;
    m_singleDistList = nullptr;
  }

  void init(int maxNumGeoCand)
  {
    if (m_maxNumGeoCand != maxNumGeoCand)
    {
      delete[] m_singleDistList;
      m_singleDistList = nullptr;

#if !JVET_AC0112_IBC_GPM
      CHECK(maxNumGeoCand > MRG_MAX_NUM_CANDS, "Too many candidates");
#endif
      m_singleDistList = new CostArray[maxNumGeoCand];
      m_maxNumGeoCand  = maxNumGeoCand;
    }
  }

  void insert(int geoIdx, int partIdx, int mergeIdx, double cost)
  {
    CHECKD(geoIdx >= GEO_NUM_PARTITION_MODE, "geoIdx is too large");
#if !JVET_AC0112_IBC_GPM
    CHECKD(mergeIdx >= m_maxNumGeoCand, "mergeIdx is too large");
#endif
    CHECKD(partIdx >= 2, "partIdx is too large");

    m_singleDistList[mergeIdx][geoIdx][partIdx] = cost;
  }

  double getCost(const int splitDir, const MergeIdxPair &mergeCand)
  {
    return m_singleDistList[mergeCand[0]][splitDir][0] + m_singleDistList[mergeCand[1]][splitDir][1];
  }
#endif
};

class MergeItem
{
private:
  PelStorage m_pelStorage;
  std::vector<MotionInfo> m_mvStorage;
public:
  enum class MergeItemType
  {
    REGULAR,
    SBTMVP,
    AFFINE,
    MMVD,
    CIIP,
    GPM,
    IBC,
#if AFFINE_MMVD
    AFFINEMMVD,
#endif
#if JVET_AG0135_AFFINE_CIIP
    AFFINECIIP,
    SBTMVPCIIP,
#endif
#if ADAPT_DMVR
    BM,
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
    AFFINEBM,
#endif
#if INTER_LIC
    REGULARLICFLIP,
    AFFINELICFLIP,
#endif
#if JVET_AG0276_NLIC
    REGULARALTLM,
    AFFINEALTLM,
#endif
    NUM,
  };

  double        cost;
  std::array<MvField[2], AFFINE_MAX_NUM_CP> mvField;
  int           mergeIdx;
  uint8_t       bcwIdx;
#if INTER_LIC
  bool          licFlag;
  int           licScale[NUM_REF_PIC_LIST_01][MAX_NUM_COMPONENT];
  int           licOffset[NUM_REF_PIC_LIST_01][MAX_NUM_COMPONENT];
#if JVET_AG0276_NLIC
  bool          altLMFlag;
  AltLMInterUnit altLMParaUnit;
#if INTER_LIC
  AltLMInterUnit altLMBRParaUnit;
  bool          isBRCand;
#endif
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
  bool          licInheritPara;
#endif
#endif
#if CIIP_EXTENSION && TIMD
  int           intraMode;
#endif
  uint8_t       interDir;
  bool          useAltHpelIf;
  bool          useInterLayerRef;
  AffineModel   affineType;
#if AFFINE_MMVD
  bool          afMmvdFlag;
  uint8_t       afMmvdBaseIdx; // base vector's merge index at the affine merge list, excluding sbTmvp
  uint8_t       afMmvdStep;
  uint8_t       afMmvdDir;
  uint8_t       afMmvdBaseIdxToMergeIdxOffset;
  bool          useSimpleAffineMC;
#endif
  bool          noResidual;
  bool          noBdofRefine;
#if CIIP_EXTENSION
  bool          ciipPDPC;
#endif
#if ADAPT_DMVR
  bool          bmMergeFlag;
  uint8_t       bmDir;
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  uint8_t       affBmDir;
#endif
  bool          lumaPredReady;
  bool          chromaPredReady;

  MergeItemType mergeItemType;
  MotionBuf     mvBuf;

#if GDR_ENABLED
  bool          mvSolid[2];
  bool          mvValid[2];
#endif

#if GPM_BASE_CHANGE
  GpmMergeInfo  gpmMrgInfo;
#endif
  MergeItem();
  ~MergeItem();

  void          create(ChromaFormat chromaFormat, const Area& area);
  void          importMergeInfo(const MergeCtx& mergeCtx, int _mergeIdx, MergeItemType _mergeItemType, PredictionUnit& pu
#if CIIP_EXTENSION
                              , bool _ciipPDPC = false
#endif
#if ADAPT_DMVR
                              , int8_t bmDirection = 0
#endif
  );
#if GPM_BASE_CHANGE
  void          importMergeInfo(const MergeCtx& mergeCtx,
#if GPM_EXTENSION
                                const AffineMergeCtx& affMergeCtx,  
#endif
                                GpmMergeInfo& _mergeInfo,
                                MergeItemType _mergeItemType, PredictionUnit& pu);
#endif
#if AFFINE_MMVD
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  void          importMergeInfo(const AffineMergeCtx& mergeCtx, int _mergeIdx, MergeItemType _mergeItemType, const PredictionUnit& pu, int8_t bmAffDirection = 0);
#else
  void          importMergeInfo(const AffineMergeCtx& mergeCtx, int _mergeIdx, MergeItemType _mergeItemType, const PredictionUnit& pu);
#endif
#else
  void          importMergeInfo(const AffineMergeCtx& mergeCtx, int _mergeIdx, MergeItemType _mergeItemType, const UnitArea& unitArea);
#endif
  bool          exportMergeInfo(PredictionUnit& pu, bool forceNoResidual
#if MULTI_HYP_PRED
                              , const MergeCtx* mergeCtx = nullptr
#endif
  );
#if JVET_AG0276_NLIC
  void          importMergeInfo(const AltLMMergeCtx& mergeCtx, int _mergeIdx, MergeItemType _mergeItemType);
  void          importMergeInfo(const AltLMAffineMergeCtx& mergeCtx, int _mergeIdx, MergeItemType _mergeItemType);
#endif
  PelUnitBuf    getPredBuf(const UnitArea& unitArea) { return m_pelStorage.getBuf(unitArea); }
  MotionBuf     getMvBuf(const UnitArea& unitArea) { return MotionBuf(m_mvStorage.data(), g_miScaling.scale(unitArea.lumaSize())); }

  static int getGpmUnfiedIndex(int splitDir, const MergeIdxPair& geoMergeIdx)
  {
    return (splitDir << 8) | (geoMergeIdx[0] << 4) | geoMergeIdx[1];
  }
  static void updateGpmIdx(int mergeIdx, uint8_t& splitDir, MergeIdxPair& geoMergeIdx)
  {
    splitDir = (mergeIdx >> 8) & 0xFF;
    geoMergeIdx[0] = (mergeIdx >> 4) & 0xF;
    geoMergeIdx[1] = mergeIdx & 0xF;
  }

#if MULTI_PASS_DMVR
  bool isBDMVR(bool *applyBDMVR
#if ADAPT_DMVR
             , bool *applyBDMVR4BM
#endif
  ) const
  {
    switch (mergeItemType)
    {
      //
      // These merge modes are BDMVR-applicable.
      //
      case MergeItemType::REGULAR:
      case MergeItemType::CIIP:
#if JVET_AG0276_NLIC
      case MergeItemType::REGULARALTLM:
#endif
#if INTER_LIC
      case MergeItemType::REGULARLICFLIP:
#endif
        return applyBDMVR[mergeIdx];

#if ADAPT_DMVR
      case MergeItemType::BM:
        return applyBDMVR4BM[mergeIdx];
#endif
      //
      // These merge modes are not BDMVR-applicable.
      //
      case MergeItemType::AFFINE:
      case MergeItemType::SBTMVP:
      case MergeItemType::MMVD:
      case MergeItemType::GPM:
#if AFFINE_MMVD
      case MergeItemType::AFFINEMMVD:
#endif
#if JVET_AG0135_AFFINE_CIIP
      case MergeItemType::AFFINECIIP:
      case MergeItemType::SBTMVPCIIP:
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
      case MergeItemType::AFFINEBM:
#endif
#if JVET_AG0276_NLIC
      case MergeItemType::AFFINEALTLM:
#endif
#if INTER_LIC
      case MergeItemType::AFFINELICFLIP:
#endif
        return false;

      // It would be preferable if we could explicitly list MergeItemType::IBC
      // and MergeItemType::NUM here as this would make not handling a new type
      // a compilation error as opposed to a runtime error, but non-exhaustive
      // switch statements are not a compilation error on some older compilers
      // unfortunately.
      default:
        THROW("Merge type "
              << static_cast<int>(mergeItemType)
              << " not handled in MergeItemType::isBDMVR");
    }
  }
#endif
};

class MergeItemList
{
private:
  Pool<MergeItem> m_mergeItemPool;
  std::vector<MergeItem *> m_list;
  size_t m_maxTrackingNum = 0;
  std::vector<MergeItem *> m_backupList;
  size_t m_maxTrackingBackupNum = 0;
#if GPM_BASE_CHANGE
  std::vector<MergeItem*> m_gpmList;
  size_t m_maxTrackingGpmNum = 0;
#endif
  int m_numInterLayers = 0;
  ChromaFormat  m_chromaFormat;
  Area m_ctuArea;

public:
  MergeItemList();
  ~MergeItemList();

  void          init(size_t maxSize, ChromaFormat chromaFormat, int ctuWidth, int ctuHeight);
  MergeItem*    allocateNewMergeItem();
  void          insertMergeItemToList(MergeItem* p, bool trackInterLayerCand=false);
  void          resetList(size_t maxTrackingNum);
  MergeItem*    getMergeItemInList(size_t index);
  size_t        size() { return m_list.size(); }

  void          insertMergeItemToBackupList(MergeItem* p);
  void          resetBackupList(size_t maxTrackingBackupNum);
  void          insertBackupItemsToList();
  void          swapItems(int index_first, int index_second) { std::swap(m_list[index_first], m_list[index_second]); }
  int           getNumInterLayerItems() { return m_numInterLayers; }

#if GPM_BASE_CHANGE
  void          resetGpmList(size_t maxNumGpmRD);
  void          insertMergeItemToGpmList(MergeItem* p);
  void          insertGpmItemsToList(int pos = -1);
  MergeItem*    getMergeItemInGpmList(size_t index);
#if GPM_EXTENSION
  size_t        getGpmListSize() { return m_gpmList.size(); }
#endif
#endif
};

class EncCu
  : DecCu
{
private:
  bool m_bestModeUpdated;
  struct CtxPair
  {
    Ctx start;
    Ctx best;
  };

  std::vector<CtxPair>  m_ctxBuffer;
  CtxPair*              m_CurrCtx;
  CtxPool              *m_ctxPool;

  //  Data : encoder control
  int                   m_cuChromaQpOffsetIdxPlus1; // if 0, then cu_chroma_qp_offset_flag will be 0, otherwise cu_chroma_qp_offset_flag will be 1.

  XuPool m_unitPool;
  PelUnitBufPool m_pelUnitBufPool;

  CodingStructure    ***m_pTempCS;
  CodingStructure    ***m_pBestCS;
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  CodingStructure    ***m_pTempCS2;
  CodingStructure    ***m_pBestCS2;
#endif
#if INTER_LIC
  CodingStructure    ***m_pTempCSLIC;
  PelStorage         m_predBeforeLicBuffer;
#endif
#if MULTI_HYP_PRED
  MEResultVec           m_baseResultsForMH;
#endif
#if ENABLE_OBMC
  CodingStructure    ***m_pTempCUWoOBMC; ///< Temporary CUs in each depth
  PelStorage          **m_pPredBufWoOBMC;
  PelStorage            m_tempWoOBMCBuffer;
#endif
  //  Access channel
  EncCfg*               m_pcEncCfg;
  IntraSearch*          m_pcIntraSearch;
  InterSearch*          m_pcInterSearch;
  TrQuant*              m_pcTrQuant;
  RdCost*               m_pcRdCost;
  EncSlice*             m_pcSliceEncoder;
  DeblockingFilter*     m_deblockingFilter;
  EncGOP*               m_pcGOPEncoder;

  CABACWriter*          m_CABACEstimator;
  RateCtrl*             m_pcRateCtrl;
  IbcHashMap            m_ibcHashMap;
  EncModeCtrl          *m_modeCtrl;
#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_GPM || MULTI_HYP_PRED
  PelStorage            m_acMergeBuffer[GEO_NUM_RDO_BUFFER];
#endif
#if JVET_AA0061_IBC_MBVD
  PelStorage            m_acMbvdBuffer[IBC_MBVD_BASE_NUM * IBC_MBVD_SIZE_ENC];
  PelStorage            m_acMergeTmpBuffer[IBC_MBVD_BASE_NUM];
#endif
  FastGeoCostList       m_geoCostList;
  double                m_AFFBestSATDCost;
  double                m_mergeBestSATDCost;
  MotionInfo            m_SubPuEncMiBuf      [( MAX_CU_SIZE * MAX_CU_SIZE ) >> ( MIN_CU_LOG2 << 1 )];
#if JVET_AL0160_SBSMVP
  MotionInfo            m_subSpatialPuEncMiBuf[NUM_SUB_SMVP][(MAX_CU_SIZE * MAX_CU_SIZE) >> (MIN_CU_LOG2 << 1)];
#endif
#if MULTI_PASS_DMVR
  Mv                    m_mvBufBDMVR      [(MRG_MAX_NUM_CANDS << 1)][MAX_NUM_SUBCU_DMVR];
  Mv                    m_mvBufEncBDOF    [MRG_MAX_NUM_CANDS][BDOF_SUBPU_MAX_NUM];
#endif
#if GPM_EXTENSION
  Mv                    m_mvBufBDMVR4GPM[2][MAX_NUM_SUBCU_DMVR];
  Mv*                   m_mvBufEncBDOF4GPM[GEO_MAX_NUM_UNI_CANDS];
#endif
#if MULTI_PASS_DMVR_EXTENSION
  Mv                    m_mvBufEncAffineBDOF[AFFINE_MRG_MAX_NUM_CANDS][AFFINE_SUBPU_MAX_NUM];
  bool                  m_doEncAffineBDOF[AFFINE_MRG_MAX_NUM_CANDS];
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  Mv                    m_mvBufEncAffineBmBDOF[AFFINE_ADAPTIVE_DMVR_MAX_CAND << 1][AFFINE_SUBPU_MAX_NUM];
  bool                  m_doEncAffineBmBDOF[AFFINE_ADAPTIVE_DMVR_MAX_CAND << 1];
#endif
#if MULTI_HYP_PRED
  MergeCtx              m_geoMrgCtx;
  Mv                    m_mvBufEncMhpAffineBDOF[BDOF_SUBPU_MAX_NUM];
  Mv                    m_mvBufEncMhpBDOF    [MRG_MAX_NUM_CANDS][BDOF_SUBPU_MAX_NUM];
#endif
#endif
#if AMVP_MERGE_MODE
  Mv                    m_mvBufEncAmBDMVR[2][MAX_NUM_SUBCU_DMVR];
  MvField               mvField_amList_enc[MAX_NUM_AMVP_CANDS_MAX_REF << 1];
#if INTER_LIC
  bool                  m_licAmListEnc[MAX_NUM_AMVP_CANDS_MAX_REF << 1];
#endif
#endif
#if ADAPT_DMVR
  Mv                    m_mvBufBDMVR4BM[(BM_MRG_MAX_NUM_CANDS << 1) << 1][MAX_NUM_SUBCU_DMVR];
  Mv                    m_mvBufEncBDOF4BM[BM_MRG_MAX_NUM_CANDS << 1][BDOF_SUBPU_MAX_NUM];
#endif
  int                   m_ctuIbcSearchRangeX;
  int                   m_ctuIbcSearchRangeY;

  std::array<int, 2>    m_bestBcwIdx;
  std::array<double, 2> m_bestBcwCost;

#if ADAPT_DMVR_FAST_TERMINATE
  MvField m_regularDMVRmv[2][MRG_MAX_NUM_CANDS];
  int m_regularDMVRCnt;
#endif

#if !GPM_BASE_CHANGE
  static const MergeIdxPair m_geoModeTest[GEO_MAX_NUM_CANDS];
#endif

#if SHARP_LUMA_DELTA_QP || ENABLE_QPA_SUB_CTU
  void    updateLambda      ( Slice* slice, const int dQP,
#if WCG_EXT && ER_CHROMA_QP_WCG_PPS
                              const bool useWCGChromaControl,
#endif
#if BIM_IMPROVEMENTS_FOR_LAMBDA_ADAPTATION
                              double deltaQPForLambda,
#endif
                              const bool updateRdCostLambda );
#endif
  double                m_sbtCostSave[2];
#if JVET_AG0061_INTER_LFNST_NSPT
  double                m_LNCostSave;
#endif
#if JVET_AA0133_INTER_MTS_OPT
  double                m_mtsCostSave;
#endif
  GeoComboCostList      m_comboList;
#if GPM_EXTENSION
  GeoComboCostList      m_comboListMmvd;
#endif
#if GPM_BASE_CHANGE
  int                   m_numCandPerPar;
#endif
  MergeItemList         m_mergeItemList;
#if GPM_EXTENSION
  bool                  m_fastGpmMmvdSearch;
  bool                  m_gpmSecondPass;
  int                   m_maxNumGpmDir4MMVD;
  PelStorage            m_acGeoMMVDBuffer[GEO_MAX_NUM_UNI_CANDS][GPM_EXT_MMVD_MAX_REFINE_NUM];
#if !ENABLE_OBMC
  PelStorage            m_acGeoMMVDTmpBuffer[GEO_MAX_NUM_UNI_CANDS][GPM_EXT_MMVD_MAX_REFINE_NUM];
#endif
#endif
#if GPM_BASE_CHANGE  || MULTI_HYP_PRED
  PelStorage            m_acGeoBlendedBuffer[GEO_MAX_TRY_WEIGHTED_SAD];
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
  bool                  m_skipIbcMerge;
#endif
public:
  /// copy parameters from encoder class
  void  init                ( EncLib* pcEncLib, const SPS& sps );

  void setDecCuReshaperInEncCU(EncReshape* pcReshape, ChromaFormat chromaFormatIdc)
  {
    initDecCuReshaper((Reshape*) pcReshape, chromaFormatIdc);
  }
  /// create internal buffers
  void  create              ( EncCfg* encCfg );

  /// destroy internal buffers
  void  destroy             ();

  /// CTU analysis function
  void compressCtu(CodingStructure &cs, const UnitArea &area, const unsigned ctuRsAddr,
                   const EnumArray<int, ChannelType> &prevQP, const EnumArray<int, ChannelType> &currQP);
  /// CTU encoding function
  int   updateCtuDataISlice ( const CPelBuf buf );
#if JVET_AI0087_BTCUS_RESTRICTION
  bool isLumaNonBoundaryCu(const Partitioner &partitioner, SizeType picWidth, SizeType picHeight);
  bool xStoreRDcostandPredMode(CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &pm, const EncTestMode &encTestmode, double tempcost);
#endif

  EncModeCtrl* getModeCtrl  () { return m_modeCtrl; }

#if JVET_V0094_AF0112_BILATERAL_FILTER
  BilateralFilter* m_bilateralFilter;
#endif


  void   setMergeBestSATDCost(double cost) { m_mergeBestSATDCost = cost; }
  double getMergeBestSATDCost()            { return m_mergeBestSATDCost; }
  void   setAFFBestSATDCost(double cost)   { m_AFFBestSATDCost = cost; }
  double getAFFBestSATDCost()              { return m_AFFBestSATDCost; }
  IbcHashMap& getIbcHashMap()              { return m_ibcHashMap;        }
  EncCfg*     getEncCfg()            const { return m_pcEncCfg;          }

  EncCu();
  ~EncCu();

protected:

  void xCalDebCost            ( CodingStructure &cs, Partitioner &partitioner, bool calDist = false );
  Distortion getDistortionDb  ( CodingStructure &cs, CPelBuf org, CPelBuf reco, ComponentID compID, const CompArea& compArea, bool afterDb );
#if JVET_AJ0226_MTT_SKIP
  void xStoreMttSplitFlagCabacBits(CodingStructure*& tempCS, Partitioner& partitioner, int mttSplitFlagCabacBits);
#endif

  void xCompressCU            ( CodingStructure*& tempCS, CodingStructure*& bestCS, Partitioner& pm, double maxCostAllowed = MAX_DOUBLE 
#if JVET_AJ0226_MTT_SKIP 
    , int mttSplitFlagCabacBits = 0
#endif
  );

  bool
    xCheckBestMode         ( CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &pm, const EncTestMode& encTestmode );

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  void xCheckModeSplit        ( CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &pm, const EncTestMode& encTestMode, double *splitRdCostBest
#else
  void xCheckModeSplit        ( CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &pm, const EncTestMode& encTestMode, const ModeType modeTypeParent, bool &skipInterPass, double *splitRdCostBest
#endif
#if JVET_AJ0226_MTT_SKIP
    , int mttSplitFlagCabacBits
#endif
  );
#if MULTI_HYP_PRED
  void xCheckRDCostInterMultiHyp2Nx2N(CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &partitioner, const EncTestMode& encTestMode);
  void predInterSearchAdditionalHypothesisMulti(const MEResultVec& in, MEResultVec& out, PredictionUnit& pu, const MergeCtx &mrgCtx);
#endif
#if ENABLE_OBMC 
  void xCheckRDCostInterWoOBMC(CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &pm, const EncTestMode& encTestMode);
#endif
  bool xCheckRDCostIntra(CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &pm, const EncTestMode& encTestMode, bool adaptiveColorTrans);

  void xCheckDQP              ( CodingStructure& cs, Partitioner& partitioner, bool bKeepCtx = false);
  void xCheckChromaQPOffset   ( CodingStructure& cs, Partitioner& partitioner);

  void xCheckRDCostHashInter  ( CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &pm, const EncTestMode& encTestMode );
  void xCheckRDCostInter      ( CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &pm, const EncTestMode& encTestMode );
  bool xCheckRDCostInterAmvr(CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &pm,
                             const EncTestMode &encTestMode, double &bestIntPelCost);
  void xEncodeDontSplit       ( CodingStructure &cs, Partitioner &partitioner);


  void xCheckRDCostUnifiedMerge ( CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &pm, const EncTestMode& encTestMode );

  void xEncodeInterResidual(CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &partitioner,
                            const EncTestMode &encTestMode, int residualPass = 0, bool *bestHasNonResi = nullptr,
                            double *equBcwCost = nullptr
#if MERGE_RDO_SPEED_UP
    ,double* curRdCost = nullptr
#endif 
  );
#if REUSE_CU_RESULTS
  void xReuseCachedResult     ( CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &Partitioner );
#endif
  bool xIsBcwSkip(const CodingUnit& cu)
  {
    if (cu.slice->getSliceType() != B_SLICE)
    {
      return true;
    }
    return((m_pcEncCfg->getBaseQP() > 32) && ((cu.slice->getTLayer() >= 4)
       || ((cu.refIdxBi[0] >= 0 && cu.refIdxBi[1] >= 0)
       && (abs(cu.slice->getPOC() - cu.slice->getRefPOC(REF_PIC_LIST_0, cu.refIdxBi[0])) == 1
       ||  abs(cu.slice->getPOC() - cu.slice->getRefPOC(REF_PIC_LIST_1, cu.refIdxBi[1])) == 1))));
  }
  void xCheckRDCostIBCMode    ( CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &pm, const EncTestMode& encTestMode 
#if JVET_AA0070_RRIBC
                              , bool isSecondPass = false
#endif
  );
  void xCheckRDCostIBCModeMerge2Nx2N( CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &partitioner, const EncTestMode& encTestMode );

  void xCheckPLT              ( CodingStructure *&tempCS, CodingStructure *&bestCS, Partitioner &partitioner, const EncTestMode& encTestMode );

  PredictionUnit* getPuForInterPrediction(CodingStructure* cs);
  unsigned int updateRdCheckingNum(double threshold, unsigned int numMergeSatdCand);

  void generateMergePrediction(const UnitArea& unitArea, MergeItem* mergeItem, PredictionUnit& pu, bool luma, bool chroma,
    PelUnitBuf& dstBuf, bool finalRd, bool forceNoResidual, PelUnitBuf* predBuf1, PelUnitBuf* predBuf2
#if MULTI_PASS_DMVR
  , bool applyBDMVR = false
#endif
  );
  double calcLumaCost4MergePrediction(const TempCtx& ctxStart, const PelUnitBuf& predBuf, double lambda, PredictionUnit& pu, DistParam& distParam
#if MULTI_HYP_PRED
    ,Distortion* saveDist = nullptr
#endif
  );

  template <size_t N>
  void addRegularCandsToPruningList(const MergeCtx& mergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPassIntra,
    const TempCtx& ctxStart, int numDmvrMvd, Mv dmvrL0Mvd[MRG_MAX_NUM_CANDS][MAX_NUM_SUBCU_DMVR], bool dmvrImpreciseMv[MRG_MAX_NUM_CANDS],
    PelUnitBufVector<N>& mrgPredBufNoCiip, PelUnitBufVector<N>& mrgPredBufNoMvRefine, DistParam& distParam, PredictionUnit* pu
#if MULTI_PASS_DMVR
  , bool* applyBDMVR = nullptr
#endif
  );
#if JVET_AG0276_NLIC
  void addRegularAltLicCandsToPruningList(const AltLMMergeCtx& mergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPassIntra,
    const TempCtx& ctxStart, DistParam& distParam, PredictionUnit* pu
#if INTER_LIC
    , bool isBRCand
#endif
  );
#endif
#if INTER_LIC
  void addRegularLicFlipCandsToPruningList(const MergeCtx& mergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPassIntra,
    const TempCtx& ctxStart, DistParam& distParam, PredictionUnit* pu);
#endif
  template <size_t N>
  void addCiipCandsToPruningList(const MergeCtx& mergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPassIntra,
    const TempCtx& ctxStart, PelUnitBufVector<N>& mrgPredBufNoCiip, PelUnitBufVector<N>& mrgPredBufNoMvRefine, DistParam& distParam, PredictionUnit* pu);
  void addMmvdCandsToPruningList(const MergeCtx& mergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPassIntra,
    const TempCtx& ctxStart, DistParam& distParam, PredictionUnit* pu);
#if JVET_AG0135_AFFINE_CIIP
  template <size_t N>
  void addAffineCandsToPruningList(AffineMergeCtx& affineMergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPass,
    const TempCtx& ctxStart, PelUnitBufVector<N>& affMrgPredBufwoCIIP, PelUnitBufVector<N>& affMrgPredBuf4CIIP, DistParam& distParam, PredictionUnit* pu);
#else
  void addAffineCandsToPruningList(AffineMergeCtx& affineMergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPass,
    const TempCtx& ctxStart, DistParam& distParam, PredictionUnit* pu);
#endif
#if JVET_AG0276_NLIC
  void addAffineAltLicCandsToPruningList(AltLMAffineMergeCtx& affineMergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPass,
    const TempCtx& ctxStart, DistParam& distParam, PredictionUnit* pu
#if INTER_LIC
    , bool isBRCand
#endif
  );
#endif
#if INTER_LIC
  void addAffineLicFlipCandsToPruningList(AffineMergeCtx& affineMergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPass,
    const TempCtx& ctxStart, DistParam& distParam, PredictionUnit* pu);
#endif
#if AFFINE_MMVD
  void addAffineMmvdCandsToPruningList(AffineMergeCtx& affineMergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPass,
    const TempCtx& ctxStart, DistParam& distParam, PredictionUnit* pu);
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  void addAffineBMMergeCandsToPruningList(AffineMergeCtx& affineMergeCtx, AffineMergeCtx* affineBMMergeLX, const UnitArea& localUnitArea, double sqrtLambdaForFirstPass,
    const TempCtx& ctxStart, DistParam& distParam, PredictionUnit* pu);
#endif
#if JVET_AG0135_AFFINE_CIIP
  template <size_t N>
  void addAffCiipCandsToPruningList(const AffineMergeCtx& affineMergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPassIntra,
    const TempCtx& ctxStart, PelUnitBufVector<N>& affMrgPredBufwoCIIP, PelUnitBufVector<N>& affMrgPredBufForCIIP, DistParam& distParam, PredictionUnit* pu);
#endif
#if ADAPT_DMVR
  template <size_t N>
#if MULTI_PASS_DMVR
  void addBMMergeCandsToPruningList(const MergeCtx& mergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPassIntra,
    const TempCtx& ctxStart, PelUnitBufVector<N>& bmmrgPredBuf, DistParam& distParam, PredictionUnit* pu, bool* applyBDMVR);
#else
  void addBMMergeCandsToPruningList(const MergeCtx& mergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPassIntra,
    const TempCtx& ctxStart, int numDmvrMvd, Mv dmvrL0Mvd[MRG_MAX_NUM_CANDS][MAX_NUM_SUBCU_DMVR], bool dmvrImpreciseMv[MRG_MAX_NUM_CANDS],
    PelUnitBufVector<N>& mrgPredBufNoCiip, PelUnitBufVector<N>& mrgPredBufNoMvRefine, DistParam& distParam, PredictionUnit* pu);
#endif
#endif
  template <size_t N>
  void addGpmCandsToPruningList(const MergeCtx& mergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPass,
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
                               );

  template<size_t N>
  bool prepareGpmComboList(const MergeCtx& mergeCtx, const UnitArea& localUnitArea, double sqrtLambdaForFirstPass,
    GeoComboCostList& comboList, PelUnitBufVector<N>& geoBuffer, PredictionUnit* pu
#if GPM_EXTENSION
    , GeoComboCostList& comboListMmvd
    , PelUnitBuf geoMMVDBuf[GEO_MAX_NUM_UNI_CANDS][GPM_EXT_MMVD_MAX_REFINE_NUM]
    , CodedCUInfo& relatedCU
    , uint8_t mpmList[GEO_NUM_PARTITION_MODE][2][GEO_MAX_NUM_INTRA_CANDS]
    , int8_t* intraRDOBufIdx
    , PelUnitBufVector<GEO_NUM_INTRA_RDO_BUFFER>& geoIntraBuffer
    , const AffineMergeCtx& gpmAffMergeCtx
#endif
    );
  void checkEarlySkip(const CodingStructure* bestCS, const Partitioner &partitioner);

};

//! \}

#endif // __ENCMB__
