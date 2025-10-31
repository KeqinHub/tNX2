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

/**
 \file     EncSampleAdaptiveOffset.h
 \brief    estimation part of sample adaptive offset class (header)
 */

#ifndef __ENCSAMPLEADAPTIVEOFFSET__
#define __ENCSAMPLEADAPTIVEOFFSET__

#include "CommonLib/SampleAdaptiveOffset.h"

#include "CABACWriter.h"

//! \ingroup EncoderLib
//! \{

// ====================================================================================================================
// Class definition
// ====================================================================================================================

struct SAOStatData //data structure for SAO statistics
{
  int64_t diff[MAX_NUM_SAO_CLASSES];
  int64_t count[MAX_NUM_SAO_CLASSES];

  SAOStatData(){}
  ~SAOStatData(){}
  void reset()
  {
    ::memset(diff, 0, sizeof(int64_t)*MAX_NUM_SAO_CLASSES);
    ::memset(count, 0, sizeof(int64_t)*MAX_NUM_SAO_CLASSES);
  }
  const SAOStatData& operator=(const SAOStatData& src)
  {
    ::memcpy(diff, src.diff, sizeof(int64_t)*MAX_NUM_SAO_CLASSES);
    ::memcpy(count, src.count, sizeof(int64_t)*MAX_NUM_SAO_CLASSES);
    return *this;
  }
  const SAOStatData& operator+= (const SAOStatData& src)
  {
    for(int i=0; i< MAX_NUM_SAO_CLASSES; i++)
    {
      diff[i] += src.diff[i];
      count[i] += src.count[i];
    }
    return *this;
  }
};

#if CCSAO
struct CcSaoStatData
{
  int64_t  diff [MAX_CCSAO_CLASS_NUM];
  uint32_t count[MAX_CCSAO_CLASS_NUM];

  CcSaoStatData(){}
  ~CcSaoStatData(){}
  void reset()
  {
    ::memset(diff,  0, sizeof(int64_t)  * MAX_CCSAO_CLASS_NUM);
    ::memset(count, 0, sizeof(uint32_t) * MAX_CCSAO_CLASS_NUM);
  }
  const CcSaoStatData& operator=(const CcSaoStatData& src)
  {
    ::memcpy(diff,  src.diff,  sizeof(int64_t)  * MAX_CCSAO_CLASS_NUM);
    ::memcpy(count, src.count, sizeof(uint32_t) * MAX_CCSAO_CLASS_NUM);
    return *this;
  }
  const CcSaoStatData& operator+= (const CcSaoStatData& src)
  {
    for(int i = 0; i < MAX_CCSAO_CLASS_NUM; i++)
    {
      diff [i] += src.diff [i];
      count[i] += src.count[i];
    }
    return *this;
  }
};

struct CcSaoEncParam
{
  int      reusePrv;
  int      reusePrvId;
  uint8_t  setNum;
  bool     setEnabled [MAX_CCSAO_SET_NUM];
  uint8_t  setType    [MAX_CCSAO_SET_NUM];
  uint16_t candPos    [MAX_CCSAO_SET_NUM][MAX_NUM_COMPONENT];
  uint16_t bandNum    [MAX_CCSAO_SET_NUM][MAX_NUM_COMPONENT];
  short    offset     [MAX_CCSAO_SET_NUM][MAX_CCSAO_CLASS_NUM];
  uint8_t  mapIdxToIdc[MAX_CCSAO_SET_NUM + 1];

  CcSaoEncParam() {}
  ~CcSaoEncParam() {}
  void reset()
  {
    reusePrv   = false;
    reusePrvId = 0;
    setNum     = 0;
    ::memset(setEnabled,  false, sizeof(setEnabled));
    ::memset(setType,         0, sizeof(setType));
    ::memset(candPos,         0, sizeof(candPos));
    ::memset(bandNum,         0, sizeof(bandNum));
    ::memset(offset,          0, sizeof(offset));
    ::memset(mapIdxToIdc,     0, sizeof(mapIdxToIdc));
  }
  const CcSaoEncParam& operator= (const CcSaoEncParam& src)
  {
    reusePrv   = src.reusePrv;
    reusePrvId = src.reusePrvId;
    setNum     = src.setNum;
    ::memcpy(setEnabled,  src.setEnabled,  sizeof(setEnabled));
    ::memcpy(setType,     src.setType,     sizeof(setType));
    ::memcpy(candPos,     src.candPos,     sizeof(candPos));
    ::memcpy(bandNum,     src.bandNum,     sizeof(bandNum));
    ::memcpy(offset,      src.offset,      sizeof(offset));
    ::memcpy(mapIdxToIdc, src.mapIdxToIdc, sizeof(mapIdxToIdc));
    return *this;
  }
};

struct CtbCost
{
  int16_t pos;
  double  cost;
};
#endif

class EncSampleAdaptiveOffset : public SampleAdaptiveOffset
{
  using StatDataArray = EnumArray<SAOStatData, SAOModeNewTypes>;

public:
  EncSampleAdaptiveOffset();
  virtual ~EncSampleAdaptiveOffset();

  //interface
  void createEncData(bool isPreDBFSamplesUsed, uint32_t numCTUsPic);
  void destroyEncData();
  void initCABACEstimator(CABACEncoder *cabacEncoder, CtxPool *ctxPool, Slice *pcSlice);
  void SAOProcess(CodingStructure &cs, bool *sliceEnabled, const double *lambdas,
#if ENABLE_QPA
                  const double lambdaChromaWeight,
#endif
                  const bool testSAODisableAtPictureLevel, const double saoEncodingRate,
                  const double saoEncodingRateChroma, const bool isPreDBFSamplesUsed, bool isGreedyMergeEncoding
#if JVET_V0094_AF0112_BILATERAL_FILTER
                                          , BIFCabacEst* bifCABACEstimator
#endif
    , bool usingTrueOrg);

  void disabledRate(CodingStructure &cs, SAOBlkParam *reconParams, const double saoEncodingRate,
                    const double saoEncodingRateChroma);
  void getPreDBFStatistics(CodingStructure &cs, bool usingTrueOrg);
#if CCSAO
  void CCSAOProcess(CodingStructure& cs, const double* lambdas, const int intraPeriod);
#endif
private:   // methods
  void deriveLoopFilterBoundaryAvailability(CodingStructure &cs, const Position &pos, bool &isLeftAvail,
                                            bool &isAboveAvail, bool &isAboveLeftAvail) const;
  void getStatistics(std::vector<StatDataArray *> &blkStats, PelUnitBuf &orgYuv, PelUnitBuf &srcYuv,
#if JVET_V0094_AF0112_BILATERAL_FILTER
                     PelUnitBuf& bifYuv,
#endif
                     CodingStructure &cs, bool isCalculatePreDeblockSamples = false);
  void decidePicParams(const Slice& slice, bool* sliceEnabled, const double saoEncodingRate, const double saoEncodingRateChroma);
  void decideBlkParams(CodingStructure &cs, bool *sliceEnabled, std::vector<StatDataArray *> &blkStats,
                       PelUnitBuf &srcYuv, PelUnitBuf &resYuv, SAOBlkParam *reconParams, SAOBlkParam *codedParams,
                       const bool testSAODisableAtPictureLevel,
#if ENABLE_QPA
                       const double chromaWeight,
#endif
                       const double saoEncodingRate, const double saoEncodingRateChroma,
                       const bool isGreedymergeEncoding);
  void    getBlkStats(const ComponentID compIdx, const int channelBitDepth, StatDataArray &statsDataTypes, Pel *srcBlk,
                      Pel *orgBlk, 
#if JVET_V0094_AF0112_BILATERAL_FILTER
                   Pel* bifBlk, ptrdiff_t bifStride,
#endif    
    ptrdiff_t srcStride, ptrdiff_t orgStride, int width, int height, bool isLeftAvail,
                      bool isRightAvail, bool isAboveAvail, bool isBelowAvail, bool isAboveLeftAvail,
                      bool isAboveRightAvail, bool isCalculatePreDeblockSamples, bool isCtuCrossedByVirtualBoundaries,
                      int horVirBndryPos[], int verVirBndryPos[], int numHorVirBndry, int numVerVirBndry);
  void    deriveModeNewRDO(const BitDepths &bitDepths, int ctuRsAddr, MergeBlkParams &mergeList, bool *sliceEnabled,
                           std::vector<StatDataArray *> &blkStats, SAOBlkParam &modeParam, double &modeNormCost);
  void    deriveModeMergeRDO(const BitDepths &bitDepths, int ctuRsAddr, MergeBlkParams &mergeList, bool *sliceEnabled,
                             std::vector<StatDataArray *> &blkStats, SAOBlkParam &modeParam, double &modeNormCost);
  int64_t getDistortion(const int channelBitDepth, SAOModeNewTypes typeIdc, int typeAuxInfo, int *offsetVal,
                        SAOStatData &statData);
  void    deriveOffsets(ComponentID compIdx, const int channelBitDepth, SAOModeNewTypes typeIdc, SAOStatData &statData,
                        int *quantOffsets, int &typeAuxInfo);
#if JVET_AJ0237_INTERNAL_12BIT
  inline int64_t estSaoDist(int64_t count, int64_t offset, int64_t diffSum, int shift, int bdShift = 0);
#else
  inline int64_t estSaoDist(int64_t count, int64_t offset, int64_t diffSum, int shift);
#endif
  int  estIterOffset(SAOModeNewTypes typeIdx, double lambda, int offsetInput, int64_t count, int64_t diffSum, int shift,
                     int bitIncrease, int64_t &bestDist, double &bestCost, int offsetTh);
  void addPreDBFStatistics(std::vector<StatDataArray *> &blkStats);
#if CCSAO
  void setupCcSaoLambdas(CodingStructure& cs, const double* lambdas);
  void setupCcSaoSH(CodingStructure& cs, const CPelUnitBuf& orgYuv);
  void deriveCcSao(CodingStructure& cs, const ComponentID compID, const CPelUnitBuf& orgYuv, const CPelUnitBuf& srcYuv, const CPelUnitBuf& dstYuv);
  void setupInitCcSaoParam(CodingStructure &cs, const ComponentID compID, const int setNum, int64_t *trainingDistortion[MAX_CCSAO_SET_NUM], CcSaoEncParam &initCcSaoParam, CcSaoEncParam &bestCcSaoParam, uint8_t *initCcSaoControl, uint8_t *bestCcSaoControl);
  void setupTempCcSaoParam(CodingStructure& cs, const ComponentID compID, const int setNum, const int edgeCmp, const int candPosY, const int bandNumY, const int bandNumU, const int bandNumV, CcSaoEncParam& tempCcSaoParam, CcSaoEncParam& initCcSaoParam, uint8_t* tempCcSaoControl, uint8_t* initCcSaoControl, int setType = CCSAO_SET_TYPE_BAND);
  void setupTempCcSaoParamFromPrv(CodingStructure& cs, const ComponentID compID, const int prvId, const int reuseMode, CcSaoEncParam& tempCcSaoParam, CcSaoPrvParam& prvCcSaoParam, uint8_t* tempCcSaoControl);
  inline int getCcSaoBandStatIdx(const int candPosY, const int bandY, const int bandU, const int bandV);
  inline int getCcSaoEdgeStatIdx(const int bandIdc, const int edgeCmp, const int edgeIdc, const SAOModeNewTypes edgeDir, const int edgeThr);
  void getCcSaoStat(CodingStructure& cs, const ComponentID compID, const CPelUnitBuf& orgYuv, const CPelUnitBuf& srcYuv, const CPelUnitBuf& dstYuv);
  inline int estCcSaoIterOffset(const double lambda, const int offsetInput, const int64_t count, const int64_t diffSum, const int shift, const int bitIncrease, int64_t& bestDist, double& bestCost, const int offsetTh);
  int getStoreIdx(const int setIdx, CcSaoEncParam& ccsaoEncParam);
  void getCcSaoFrameStats(const ComponentID compID, const int setIdx, const uint8_t* ccSaoControl, CcSaoEncParam& ccsaoEncParam);
  void deriveCcSaoOffsets(const ComponentID compID, const int bitDepth, short offset[MAX_CCSAO_CLASS_NUM]);
#if JVET_AJ0237_INTERNAL_12BIT  
  void getCcSaoDistortion(const ComponentID compID, const int setIdx, CcSaoEncParam& ccsaoEncParam, int64_t* trainingDistortion[MAX_CCSAO_SET_NUM], const int shift);
#else
  void getCcSaoDistortion(const ComponentID compID, const int setIdx, CcSaoEncParam& ccsaoEncParam, int64_t* trainingDistortion[MAX_CCSAO_SET_NUM]);
#endif
  void deriveCcSaoRDO(CodingStructure& cs, const ComponentID compID, int64_t* trainingDistortion[MAX_CCSAO_SET_NUM], CcSaoEncParam& bestCcSaoParam, CcSaoEncParam& tempCcSaoParam, uint8_t* bestCcSaoControl, uint8_t* tempCcSaoControl, double& bestCost, double& tempCost);
  void determineCcSaoControlIdc(CodingStructure& cs, const ComponentID compID
                              , const int ctuWidthC, const int ctuHeightC, const int picWidthC, const int picHeightC
                              , CcSaoEncParam& ccSaoParam, uint8_t* ccSaoControl, int64_t* trainingDistorsion[MAX_CCSAO_SET_NUM]
                              , int64_t& curTotalDist, double& curTotalRate);
  int getCcSaoParamRate(const ComponentID compID, const CcSaoEncParam& ccSaoParam);
  int lengthUvlc(int uiCode);
  int getCcSaoClassNumEnc(const int setIdx, const CcSaoEncParam& ccSaoParam);  // for CcSaoEncParam
  void setupCcSaoPrv(CodingStructure& cs);
#endif
private: //members
  //for RDO
  CABACWriter *m_CABACEstimator{ nullptr };
  CtxPool     *m_ctxPool{ nullptr };
  double       m_lambda[MAX_NUM_COMPONENT];

  //statistics
  std::vector<StatDataArray *> m_statData;   //[ctu][comp][classes]
  std::vector<StatDataArray *> m_preDBFstatData;

  double m_saoDisabledRate[MAX_NUM_COMPONENT][MAX_TLAYER];

  EnumArray<int, SAOModeNewTypes> m_skipLinesR[MAX_NUM_COMPONENT];
  EnumArray<int, SAOModeNewTypes> m_skipLinesB[MAX_NUM_COMPONENT];
#if CCSAO
  bool                   m_createdEnc = false;
  int                    m_intraPeriod;
  bool                   m_extChroma = false;
  const int              maxCombinations[NUM_CCSAO_SET_TYPES] = { MAX_CCSAO_BAND_NUM_Y * MAX_CCSAO_BAND_NUM_U * MAX_CCSAO_BAND_NUM_V * MAX_CCSAO_CAND_POS_Y, MAX_CCSAO_EDGE_DIR* MAX_CCSAO_EDGE_THR* MAX_CCSAO_BAND_IDC* MAX_NUM_COMPONENT* MAX_CCSAO_EDGE_IDC};
  CcSaoStatData**        m_ccSaoStatCtb[NUM_CCSAO_SET_TYPES];
  CtbCost*               m_ctbCost;
  CcSaoStatData          m_ccSaoStatFrame;
  CcSaoEncParam          m_bestCcSaoParam;
  CcSaoEncParam          m_tempCcSaoParam;
  CcSaoEncParam          m_initCcSaoParam;
  uint8_t*               m_bestCcSaoControl;
  uint8_t*               m_tempCcSaoControl;
  uint8_t*               m_initCcSaoControl;
  int64_t*               m_trainingDistortion[MAX_CCSAO_SET_NUM];
#endif
};


//! \}

#endif
