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

/** \file     IntraSearch.h
    \brief    intra search class (header)
*/

#ifndef __INTRASEARCH__
#define __INTRASEARCH__

// Include files

#include <memory>

#include "CABACWriter.h"
#include "EncCfg.h"

#include "CommonLib/IntraPrediction.h"
#include "CommonLib/TrQuant.h"
#include "CommonLib/Unit.h"
#include "CommonLib/RdCost.h"
#include <unordered_map>
#if JVET_V0094_AF0112_BILATERAL_FILTER
#include "CommonLib/BilateralFilter.h"
#endif
#if INTRA_OBMC
#include "CommonLib/InterPrediction.h"
#endif
#include "EncReshape.h"
#if SGPM
#include "CommonLib/CommonDef.h"
#endif

//! \ingroup EncoderLib
//! \{

// ====================================================================================================================
// Class definition
// ====================================================================================================================
class EncModeCtrl;

enum PLTScanMode
{
  PLT_SCAN_HORTRAV = 0,
  PLT_SCAN_VERTRAV = 1,
  NUM_PLT_SCAN = 2
};
class SortingElement
{
public:
  SortingElement() {
    cnt[0] = cnt[1] = cnt[2] = cnt[3] = 0;
    shift[0] = shift[1] = shift[2] = 0;
    lastCnt[0] = lastCnt[1] = lastCnt[2] = 0;
    data[0] = data[1] = data[2] = 0;
    sumData[0] = sumData[1] = sumData[2] = 0;
  }
  uint32_t  getCnt(int idx) const         { return cnt[idx]; }
  void      setCnt(uint32_t val, int idx) { cnt[idx] = val; }
  int       getSumData (int id) const   { return sumData[id]; }

  void resetAll(ComponentID compBegin, uint32_t numComp)
  {
    shift[0] = shift[1] = shift[2] = 0;
    lastCnt[0] = lastCnt[1] = lastCnt[2] = 0;
    for (int ch = compBegin; ch < (compBegin + numComp); ch++)
    {
      data[ch] = 0;
      sumData[ch] = 0;
    }
  }
  void setAll(uint32_t* ui, ComponentID compBegin, uint32_t numComp)
  {
    for (int ch = compBegin; ch < (compBegin + numComp); ch++)
    {
      data[ch] = ui[ch];
    }
  }
  bool almostEqualData(SortingElement element, int errorLimit, const BitDepths& bitDepths, ComponentID compBegin, uint32_t numComp, bool lossless)
  {
    bool almostEqual = true;
    for (int comp = compBegin; comp < (compBegin + numComp); comp++)
    {
      if (lossless)
      {
        if ((std::abs(data[comp] - element.data[comp])) > errorLimit)
        {
          almostEqual = false;
          break;
        }
      }
      else
      {
      uint32_t absError = 0;
      if (isChroma((ComponentID) comp))
      {
        absError += int(double(std::abs(data[comp] - element.data[comp])) * PLT_CHROMA_WEIGHTING)
                    >> (bitDepths[ChannelType::CHROMA] - PLT_ENCBITDEPTH);
      }
      else
      {
        absError += (std::abs(data[comp] - element.data[comp])) >> (bitDepths[ChannelType::LUMA] - PLT_ENCBITDEPTH);
      }
      if (absError > errorLimit)
      {
        almostEqual = false;
        break;
      }
      }
    }
    return almostEqual;
  }
  uint32_t getSAD(SortingElement element, const BitDepths &bitDepths, ComponentID compBegin, uint32_t numComp, bool lossless)
  {
    uint32_t sumAd = 0;
    for (int comp = compBegin; comp < (compBegin + numComp); comp++)
    {
      ChannelType chType = (comp > 0) ? ChannelType::CHROMA : ChannelType::LUMA;
      if (lossless)
      {
        sumAd += (std::abs(data[comp] - element.data[comp]));
      }
      else
      {
        sumAd += (std::abs(data[comp] - element.data[comp]) >> (bitDepths[chType] - PLT_ENCBITDEPTH));
      }
    }
    return sumAd;
  }
  void copyDataFrom(SortingElement element, ComponentID compBegin, uint32_t numComp)
  {
    for (int comp = compBegin; comp < (compBegin + numComp); comp++)
    {
      data[comp] = element.data[comp];
      sumData[comp] = data[comp];
      shift[comp] = 0;
      lastCnt[comp] = 1;
    }
  }
  void copyAllFrom(SortingElement element, ComponentID compBegin, uint32_t numComp)
  {
    copyDataFrom(element, compBegin, numComp);
    for (int comp = compBegin; comp < (compBegin + numComp); comp++)
    {
      sumData[comp] = element.sumData[comp];
      cnt[comp]     = element.cnt[comp];
      shift[comp]   = element.shift[comp];
      lastCnt[comp] = element.lastCnt[comp];
    }
    cnt[MAX_NUM_COMPONENT] = element.cnt[MAX_NUM_COMPONENT];
  }
  void addElement(const SortingElement& element, ComponentID compBegin, uint32_t numComp)
  {
    for (int i = compBegin; i<(compBegin + numComp); i++)
    {
      sumData[i] += element.data[i];
      cnt[i]++;
      if( cnt[i] > 1 && cnt[i] == 2 * lastCnt[i] )
      {
        uint32_t rnd = 1 << shift[i];
        shift[i]++;
        data[i] = (sumData[i] + rnd) >> shift[i];
        lastCnt[i] = cnt[i];
      }
    }
  }
private:
  uint32_t cnt[MAX_NUM_COMPONENT+1];
  int shift[3], lastCnt[3], data[3], sumData[3];
};
/// encoder search class
class IntraSearch : public IntraPrediction
{
private:
  EncModeCtrl    *m_modeCtrl;
  Pel*            m_pSharedPredTransformSkip[MAX_NUM_TBLOCKS];
#if JVET_W0103_INTRA_MTS
#if JVET_Y0142_ADAPT_INTRA_MTS
  int             m_testAMTForFullRD[6];
  bool            m_validMtsReturn;
#else
  int             m_testAMTForFullRD[4];
#endif
  int             m_numCandAMTForFullRD;
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  std::array<std::array<uint32_t, NUM_INDICES_REP>, MAX_NUM_COMPONENT> m_indicesRepresentationPnn;
#endif
  XuPool m_unitPool;

  CodingStructure ****m_pSplitCS;
  CodingStructure ****m_pFullCS;

  CodingStructure ***m_pTempCS;
  CodingStructure ***m_pBestCS;

  CodingStructure **m_pSaveCS;

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  bool            m_saveCuCostInSCIPU;
  uint8_t         m_numCuInSCIPU;
  Area            m_cuAreaInSCIPU[NUM_INTER_CU_INFO_SAVE];
  double          m_cuCostInSCIPU[NUM_INTER_CU_INFO_SAVE];
#endif

  struct ModeInfo
  {
    bool     mipFlg; // CU::mipFlag
    bool     mipTrFlg; // PU::mipTransposedFlag
    uint8_t  mRefId;   // PU::multiRefIdx
    uint32_t modeId;   // PU::intraDir[ChannelType::LUMA]
#if INTRA_TMP
    bool     tmpFlag; // CU::tmpFlag
#if JVET_AD0086_ENHANCED_INTRA_TMP
    int      tmpIdx;
    bool     tmpFusionFlag;
    bool     tmpFlmFlag;
#if JVET_AG0136_INTRA_TMP_LIC
    bool tmpLicFlag;
#endif
    int      tmpIsSubPel;
    int      tmpSubPelIdx;
#if JVET_AH0200_INTRA_TMP_BV_REORDER
    int      tmpFracIdx;
#endif
#endif
#endif
    ModeInfo() : mipFlg(false), mipTrFlg(false), mRefId(0)
      , modeId(0)
#if INTRA_TMP
      , tmpFlag(0)
#if JVET_AD0086_ENHANCED_INTRA_TMP
      , tmpIdx(0), tmpFusionFlag(false), tmpFlmFlag(false)
#if JVET_AG0136_INTRA_TMP_LIC
      , tmpLicFlag(false)
#endif
      , tmpIsSubPel(0), tmpSubPelIdx(0)
#endif
#if JVET_AH0200_INTRA_TMP_BV_REORDER
      , tmpFracIdx(-1)
#endif
#endif
    {}
    ModeInfo(const bool mipf, const bool miptf, const int mrid
      , const uint32_t mode
#if INTRA_TMP
      , const bool tmpf = 0
#if JVET_AD0086_ENHANCED_INTRA_TMP
      , const int tmpi = 0, const bool tmpff = 0, const int tmpflmf = 0
#if JVET_AG0136_INTRA_TMP_LIC
      , const int tmpLic = 0
#endif
      , const int tmpsp = 0, const int tmpspi = 0
#if JVET_AH0200_INTRA_TMP_BV_REORDER
      , const int tmpfi = -1
#endif
#endif
#endif
    )
      : mipFlg(mipf), mipTrFlg(miptf), mRefId(mrid)
      , modeId(mode)
#if INTRA_TMP
      , tmpFlag(tmpf)
#if JVET_AD0086_ENHANCED_INTRA_TMP
      , tmpIdx(tmpi), tmpFusionFlag(tmpff), tmpFlmFlag(tmpflmf)
#if JVET_AG0136_INTRA_TMP_LIC
      , tmpLicFlag(tmpLic)
#endif
      , tmpIsSubPel(tmpsp), tmpSubPelIdx(tmpspi)
#if JVET_AH0200_INTRA_TMP_BV_REORDER
      , tmpFracIdx(tmpfi)
#endif
#endif
#endif
    {
    }

    bool operator==(const ModeInfo cmp) const
    {
      return (modeId == cmp.modeId
           && mipFlg == cmp.mipFlg
           && mipTrFlg == cmp.mipTrFlg
           && mRefId == cmp.mRefId
#if INTRA_TMP
           && tmpFlag == cmp.tmpFlag
#if JVET_AD0086_ENHANCED_INTRA_TMP
           && tmpIdx == cmp.tmpIdx
           && tmpFusionFlag == cmp.tmpFusionFlag
           && tmpFlmFlag == cmp.tmpFlmFlag
#if JVET_AG0136_INTRA_TMP_LIC
           && tmpLicFlag == cmp.tmpLicFlag
#endif
           && tmpIsSubPel == cmp.tmpIsSubPel
           && tmpSubPelIdx == cmp.tmpSubPelIdx
#if JVET_AH0200_INTRA_TMP_BV_REORDER
           && tmpFracIdx == cmp.tmpFracIdx
#endif
#endif
#endif
      );
    }
  };

  struct ModeInfoWithCost : public ModeInfo
  {
    double rdCost;
    ModeInfoWithCost() : ModeInfo(), rdCost(MAX_DOUBLE) {}
    ModeInfoWithCost(const bool mipf, const bool miptf, const int mrid
      , const uint32_t mode
#if INTRA_TMP
      , const bool tpmf
#if JVET_AD0086_ENHANCED_INTRA_TMP
      , const int tmpi, const bool tmpff, const int tmpflmf
#if JVET_AG0136_INTRA_TMP_LIC
      , const int tmpLicItmp
#endif
      , const int tmpsp, const int tmpspi
#if JVET_AH0200_INTRA_TMP_BV_REORDER
      , const int tmpfi
#endif
#endif
#endif    
      , double cost)
      : ModeInfo(mipf, miptf, mrid
        , mode
#if INTRA_TMP
        , tpmf
#if JVET_AD0086_ENHANCED_INTRA_TMP
        , tmpi, tmpff, tmpflmf
#if JVET_AG0136_INTRA_TMP_LIC
        , tmpLicItmp
#endif
        , tmpsp, tmpspi
#if JVET_AH0200_INTRA_TMP_BV_REORDER
        , tmpfi
#endif
#endif
#endif
      ), rdCost(cost)
    {
    }
    bool operator==(const ModeInfoWithCost cmp) const { return (mipFlg == cmp.mipFlg && mipTrFlg == cmp.mipTrFlg && mRefId == cmp.mRefId 
      && modeId == cmp.modeId && rdCost == cmp.rdCost
#if INTRA_TMP
      && tmpFlag == cmp.tmpFlag
#if JVET_AD0086_ENHANCED_INTRA_TMP
      && tmpIdx == cmp.tmpIdx
      && tmpFusionFlag == cmp.tmpFusionFlag
      && tmpFlmFlag == cmp.tmpFlmFlag
#if JVET_AG0136_INTRA_TMP_LIC
      && tmpLicFlag == cmp.tmpLicFlag
#endif
      && tmpIsSubPel == cmp.tmpIsSubPel
      && tmpSubPelIdx == cmp.tmpSubPelIdx
#if JVET_AH0200_INTRA_TMP_BV_REORDER
      && tmpFracIdx == cmp.tmpFracIdx
#endif
#endif
#endif
      ); }
    static bool compare(const ModeInfoWithCost &a, const ModeInfoWithCost &b) { return a.rdCost < b.rdCost; }
  };
  static_vector<ModeInfoWithCost, FAST_UDI_MAX_RDMODE_NUM> m_regIntraRDListWithCosts;

#if CACHE_INTRA_PREDICTIONS
  class PredictionCache;

  class PredictionCacheEntry
  {
  private:
    static const constexpr SizeType m_maxWidth = MAX_CU_SIZE;
    static const constexpr SizeType m_maxHeight = MAX_CU_SIZE;
#if PREDICTION_CACHE_STRUCT_OF_ARRAYS
    PredictionCache *m_cache;
    size_t          m_idx;
#else
    bool                            m_isValid;
#if JVET_AK0118_BF_FOR_INTRA_PRED
    bool                            m_isBfFiltered;
#endif
#if SGPM && PDP
    bool                            m_isPDPMode;
#endif
    Pel                            *m_data;
#endif

    PelBuf  getBuf(const Size& area)
    {
      CHECKD(area.width > m_maxWidth || area.height > m_maxHeight,
             "Prediction cache only supports blocks up to " << m_maxWidth << "x" << m_maxHeight);
#if PREDICTION_CACHE_STRUCT_OF_ARRAYS
      Pel *buf = m_cache->m_predictionData[m_idx].get();
      return PelBuf(buf, area);
#else
      return PelBuf(m_data, area);
#endif
    }

    CPelBuf getBuf(const Size& area) const
    {
      CHECKD(area.width > m_maxWidth || area.height > m_maxHeight,
             "Prediction cache only supports blocks up to " << m_maxWidth << "x" << m_maxHeight);
#if PREDICTION_CACHE_STRUCT_OF_ARRAYS
      const Pel *buf = m_cache->m_predictionData[m_idx].get();
      return CPelBuf(buf, area);
#else
      return CPelBuf(m_data, area);
#endif
    }

  protected:
    friend PredictionCache;
    friend std::pair<const ModeInfo, PredictionCacheEntry>;


#if PREDICTION_CACHE_STRUCT_OF_ARRAYS
    PredictionCacheEntry(PredictionCache& cache, size_t idx) : m_cache(&cache), m_idx(idx) {}
#else
    PredictionCacheEntry()
    {
      m_isValid = false;
#if JVET_AK0118_BF_FOR_INTRA_PRED
      m_isBfFiltered = false;
#endif
#if SGPM && PDP
      m_isPDPMode = false;
#endif
      m_data = new Pel[m_maxWidth * m_maxHeight];
    }

    ~PredictionCacheEntry()
    {
      delete[] m_data;
    }
#endif

    PredictionCacheEntry(PredictionCacheEntry&& other) noexcept
#if PREDICTION_CACHE_STRUCT_OF_ARRAYS
      : m_cache(std::exchange(other.m_cache, nullptr)),
        m_idx(std::exchange(other.m_idx, 0)) {}
#else
      : m_isValid(std::exchange(other.m_isValid, false)),
#if JVET_AK0118_BF_FOR_INTRA_PRED
        m_isBfFiltered(std::exchange(other.m_isBfFiltered, false)),
#endif
#if SGPM && PDP
        m_isPDPMode(std::exchange(other.m_isPDPMode, false)),
#endif
        m_data(std::exchange(other.m_data, nullptr)) {}
#endif

    PredictionCacheEntry& operator=(const PredictionCacheEntry& other) = delete;

    PredictionCacheEntry& operator=(PredictionCacheEntry&& other) noexcept
    {
#if PREDICTION_CACHE_STRUCT_OF_ARRAYS
      std::swap(m_cache, other.m_cache);
      std::swap(m_idx, other.m_idx);
#else
      std::swap(m_isValid, other.m_isValid);
#if JVET_AK0118_BF_FOR_INTRA_PRED
      std::swap(m_isBfFiltered, other.m_isBfFiltered);
#endif
#if SGPM && PDP
      std::swap(m_isPDPMode, other.m_isPDPMode);
#endif
      std::swap(m_data, other.m_data);
#endif
      return *this;
    }

  public:
    bool isValid() const
    {
#if PREDICTION_CACHE_STRUCT_OF_ARRAYS
      return m_cache->m_isValid[m_idx];
#else
      return m_isValid;
#endif
    }

#if JVET_AK0118_BF_FOR_INTRA_PRED
    bool isBfFiltered() const
    {
#if PREDICTION_CACHE_STRUCT_OF_ARRAYS
      return m_cache->m_isBfFiltered[m_idx];
#else
      return m_isBfFiltered;
#endif
    }

    void setBfFiltered()
    {
#if PREDICTION_CACHE_STRUCT_OF_ARRAYS
      m_cache->m_isBfFiltered[m_idx] = true;
#else
      m_isBfFiltered = true;
#endif
    }
#endif

#if SGPM && PDP
    bool isPDPMode() const
    {
#if PREDICTION_CACHE_STRUCT_OF_ARRAYS
      return m_cache->m_isPDPMode[m_idx];
#else
      return m_isPDPMode;
#endif
    }

    void setPDPMode(bool pdpMode)
    {
#if PREDICTION_CACHE_STRUCT_OF_ARRAYS
      m_cache->m_isPDPMode[m_idx] = pdpMode;
#else
      m_isPDPMode = pdpMode;
#endif
    }
#endif

    void retrieve(PelBuf& dst) const
    {
      CHECK(!isValid(), "Trying to retrieve invalid cache entry");
      const CPelBuf src = getBuf(dst);
      dst.copyFrom(src);
    }

    void invalidate()
    {
#if PREDICTION_CACHE_STRUCT_OF_ARRAYS
      m_cache->m_isValid[m_idx] = false;
#else
      m_isValid = false;
#endif
#if JVET_AK0118_BF_FOR_INTRA_PRED
#if PREDICTION_CACHE_STRUCT_OF_ARRAYS
      m_cache->m_isBfFiltered[m_idx] = false;
#else
      m_isBfFiltered = false;
#endif
#endif
    }

    void store(const PelBuf& src)
    {
#if JVET_AK0118_BF_FOR_INTRA_PRED
      CHECK(isValid() && isBfFiltered(), "Trying to overwrite valid cache entry with bf filtered");
#else
      CHECK(isValid(), "Trying to overwrite valid cache entry");
#endif
      PelBuf dst = getBuf(src);
      dst.copyFrom(src);
#if PREDICTION_CACHE_STRUCT_OF_ARRAYS
      m_cache->m_isValid[m_idx] = true;
#else
      m_isValid = true;
#endif
    }
  };

  class PredictionCache
  {
  protected:
    // Implement a hash function for ModeInfo, such that it can be used to index
    // the unordered_map below.  Should return a unique value for a unique modeInfo.
    struct ModeInfoHash
    {
      std::size_t operator()(const ModeInfo& modeInfo) const noexcept
      {
        std::size_t hash = modeInfo.modeId;
        hash = (hash << 1) | (std::size_t) modeInfo.mipFlg;
        hash = (hash << 1) | (std::size_t) modeInfo.mipTrFlg;
        hash = (hash << ceilLog2(MAX_REF_LINE_IDX)) | (std::size_t) modeInfo.mRefId;
        return hash;
      }
    };

#if PREDICTION_CACHE_STRUCT_OF_ARRAYS
    static const constexpr size_t m_bufSize = PredictionCacheEntry::m_maxWidth
                                            * PredictionCacheEntry::m_maxHeight;
    using OwnedBuf = std::unique_ptr<Pel[]>;

    // Use std::vector<char> instead of std::vector<bool> because std::vector<bool> may
    // not be stored in contiguous storage. See https://en.cppreference.com/w/cpp/container/vector_bool.html
    std::vector<char>                                                m_isValid;
#if JVET_AK0118_BF_FOR_INTRA_PRED
    std::vector<char>                                                m_isBfFiltered;
#endif
#if SGPM && PDP
    std::vector<char>                                                m_isPDPMode;
#endif
    std::vector<OwnedBuf>                                            m_predictionData;

    std::unordered_map<ModeInfo, PredictionCacheEntry, ModeInfoHash> m_map;
    size_t                                                           m_numCacheEntries;

    friend class PredictionCacheEntry;
#else
    std::unordered_map<ModeInfo, PredictionCacheEntry, ModeInfoHash> m_map;
#endif

  public:
    PredictionCacheEntry& operator[](const ModeInfo& modeInfo)
    {
#if PREDICTION_CACHE_STRUCT_OF_ARRAYS
      const auto [it, inserted] = m_map.try_emplace(modeInfo, *this, m_numCacheEntries);
      if (inserted)
      {
        if (m_numCacheEntries >= m_isValid.size())
        {
          extendBufs();
          CHECKD(m_numCacheEntries >= m_isValid.size(),
                 "PredictionCache: We should only have to extend bufs by one at a time");
        }
        m_numCacheEntries++;
      }

      return it->second;
#else
      return m_map[modeInfo];
#endif
    }

    void invalidate()
    {
#if PREDICTION_CACHE_STRUCT_OF_ARRAYS
      if (m_isValid.size() > 0)
      {
        std::memset(m_isValid.data(),      false, m_numCacheEntries * sizeof(m_isValid[0]));
#if JVET_AK0118_BF_FOR_INTRA_PRED
        std::memset(m_isBfFiltered.data(), false, m_numCacheEntries * sizeof(m_isBfFiltered[0]));
#endif
      }
      m_map.clear();
      m_numCacheEntries = 0;
#else
      for (auto& [_, cacheEntry] : m_map)
      {
        cacheEntry.invalidate();
      }
#endif
    }

  private:
#if PREDICTION_CACHE_STRUCT_OF_ARRAYS
    void extendBufs()
    {
#if defined( _DEBUG )
      const size_t prevCount = m_isValid.size();
#endif
      m_isValid.push_back(false);
      CHECKD(m_isValid.size() != prevCount + 1,        "PredictionCache: isValid buf size mismatched");
#if JVET_AK0118_BF_FOR_INTRA_PRED
      m_isBfFiltered.push_back(false);
      CHECKD(m_isBfFiltered.size() != prevCount + 1,   "PredictionCache: isBfFiltered buf size mismatched");
#endif
#if SGPM && PDP
      m_isPDPMode.push_back(false);
      CHECKD(m_isPDPMode.size() != prevCount + 1,      "PredictionCache: isPDPMode buf size mismatched");
#endif
      m_predictionData.emplace_back(new Pel[m_bufSize]);
      CHECKD(m_predictionData.size() != prevCount + 1, "PredictionCache: image data buf size mismatched");
    }
#endif
  };

  // Associates ModeInfos to predictions made using the prediction method described
  // by that ModeInfo.  Can be used to avoid making the same prediction a number of times,
  // for example in different iterations of the MTS loop or in making different fusion
  // predictions.
  PredictionCache m_cachedPredictions;
#endif

  //cost variables for the EMT algorithm and new modes list
  double     m_bestModeCostStore[ NUM_LFNST_NUM_PER_SET ];                                    // RD cost of the best mode for each PU using DCT2
  bool       m_bestModeCostValid[ NUM_LFNST_NUM_PER_SET ];
  double     m_modeCostStore[ NUM_LFNST_NUM_PER_SET ][ NUM_LUMA_MODE ];                   // RD cost of each mode for each PU using DCT2
  ModeInfo   m_savedRdModeList[ NUM_LFNST_NUM_PER_SET ][ NUM_LUMA_MODE ];
  int32_t    m_savedNumRdModes[ NUM_LFNST_NUM_PER_SET ];
#if JVET_AE0169_BIPREDICTIVE_IBC
  double     m_bestIntraSADHADCost;
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  double     m_bestIntraSADCost;
#endif

#if JVET_AK0059_MDIP
  bool m_includeExcludingMode[NUM_LUMA_MODE];
#if JVET_AK0059_MDIP_ADD_RDO
  double m_dSavedSadHadRdCostMdip;
#endif
#endif

#if JVET_W0103_INTRA_MTS
  double     m_globalBestCostStore;
  bool       m_globalBestCostValid;
#if JVET_Y0142_ADAPT_INTRA_MTS
  static_vector<ModeInfo, NUM_LUMA_MODE> m_modesForMts;
  static_vector<int64_t, NUM_LUMA_MODE> m_modesCoeffAbsSumDCT2;
  int64_t m_coeffAbsSumDCT2;
#endif
#endif
  ModeInfo  m_savedRdModeFirstColorSpace[4 * NUM_LFNST_NUM_PER_SET * 2][FAST_UDI_MAX_RDMODE_NUM];
  BdpcmMode m_savedBDPCMModeFirstColorSpace[4 * NUM_LFNST_NUM_PER_SET * 2][FAST_UDI_MAX_RDMODE_NUM];
  double    m_savedRdCostFirstColorSpace[4 * NUM_LFNST_NUM_PER_SET * 2][FAST_UDI_MAX_RDMODE_NUM];
  int       m_numSavedRdModeFirstColorSpace[4 * NUM_LFNST_NUM_PER_SET * 2];
  int       m_savedRdModeIdx;

#if SECONDARY_MPM
  int m_mpmListSize;
#endif
  static_vector<ModeInfo, FAST_UDI_MAX_RDMODE_NUM> m_savedRdModeListLfnst;
  static_vector<ModeInfo, FAST_UDI_MAX_RDMODE_NUM> m_savedHadModeListLfnst;
  uint32_t                                         m_savedNumRdModesLfnst;
  static_vector<double, FAST_UDI_MAX_RDMODE_NUM>   m_savedModeCostLfnst;
  static_vector<double, FAST_UDI_MAX_RDMODE_NUM>   m_savedHadListLfnst;

#if SGPM
  static_vector<ModeInfo, SGPM_NUM> m_savedRdModeListSGPM;
  static_vector<ModeInfo, SGPM_NUM> m_savedHadModeListSGPM;
  static_vector<double, SGPM_NUM>   m_savedModeCostSGPM;
  static_vector<double, SGPM_NUM>   m_savedHadListSGPM;
#endif
#if PDP
  static_vector<ModeInfo, NUM_MOST_PROBABLE_MODES> m_mpmSavedPdpModeList;
  static_vector<double, NUM_MOST_PROBABLE_MODES>   m_mpmSavedPdpRdList;
  std::pair<ModeInfo, double>                      m_timdMergeRdModeList;
#endif
#if PDP_STORAGE
  Pel* m_pdpIntraPredBuf[NUM_LUMA_MODE];
  uint8_t         m_intraModeReady[NUM_LUMA_MODE];
#endif
#if EIP
  Pel* m_eipPredBuf[NUM_DERIVED_EIP];
  Pel* m_eipMergePredBuf[MAX_MERGE_EIP];
  static_vector<ModeInfo, NUM_DERIVED_EIP + MAX_MERGE_EIP> m_uiSavedRdModeListEip;
  static_vector<ModeInfo, NUM_DERIVED_EIP + MAX_MERGE_EIP> m_uiSavedHadModeListEip;
  static_vector<double, NUM_DERIVED_EIP + MAX_MERGE_EIP>   m_dSavedModeCostEip;
  static_vector<double, NUM_DERIVED_EIP + MAX_MERGE_EIP>   m_dSavedHadListEip;
  double m_encBestEipCost;
#endif
  PelStorage      m_tmpStorageCtu;
  PelStorage      m_colorTransResiBuf;
#if JVET_AA0126_GLM
  PelStorage      m_glmStorage[NUM_CCP_MODES_IN_GLM][NUM_GLM_PATTERN * NUM_GLM_MODE];
#endif
#if TMRL_CHROMA
  PelStorage      m_chromaMrlStorage[CHROMA_TMRL_LIST_SIZE];
#endif
#if JVET_Z0050_CCLM_SLOPE
  PelStorage      m_cclmSlopeAdjStorage[NUM_CCP_MODES_IN_CCLM_SLOPE_ADJ];
#endif
#if JVET_AD0188_CCP_MERGE
  PelStorage      m_intraCcpMergeStorage[MAX_CCP_CAND_LIST_SIZE];
#endif

  std::vector<TransformUnit *> m_orgTUs;

#if INTRA_CHROMA_ENCODER_OPT
  struct ChromaIntraPredictionModeInfo
  {
    uint32_t intraModeIndex; // indicate which intra mode index
    uint32_t ccpModeIndex;   // 1:regular cccm, 2~4:cccm-mdf, 5:noSubCccm
                             // 11: LBCCP
                             // 12: TMRL
                             // 15:ddccp, 16:glm
                             // 21:ccpMergeMode, 22:ccpMergeMode fusions
                             // 31:slopeAdj
                             // 41:intraFusionMode
                             // 51:adjusted mode
    double cost = MAX_DOUBLE;
  };
#endif

#if JVET_AD0120_LBCCP
  PelStorage      m_lbccpStorage[LBCCP_MM_MODE_NUM];
  struct LbCcpModeInfo
  {
    int    bufIdx;
    int    isCccm;
    int    isCccmNoSub;
    int    cccmMultiFilterIdx;
    double cost;
  };
#endif

protected:
  // interface to option
  EncCfg*         m_pcEncCfg;

  // interface to classes
#if JVET_V0094_AF0112_BILATERAL_FILTER
  BilateralFilter* m_bilateralFilter;
#endif
  TrQuant*        m_pcTrQuant;
  RdCost*         m_pcRdCost;
  EncReshape*     m_pcReshape;

  // RD computation
  CABACWriter*    m_CABACEstimator;
  CtxPool        *m_ctxPool;

  bool            m_isInitialized;
  bool            m_bestEscape;
  double*         m_indexError[MAXPLTSIZE + 1];
  uint8_t*        m_minErrorIndexMap; // store the best index in terms of distortion for each pixel
  uint8_t         m_indexMapRDOQ   [2][NUM_TRELLIS_STATE][2 * MAX_CU_BLKSIZE_PLT];
  PLTRunMode      m_runMapRDOQ[2][NUM_TRELLIS_STATE][2 * MAX_CU_BLKSIZE_PLT];
  uint8_t*        m_statePtRDOQ    [NUM_TRELLIS_STATE];
  PLTRunMode      m_prevRunTypeRDOQ[2][NUM_TRELLIS_STATE];
  int             m_prevRunPosRDOQ [2][NUM_TRELLIS_STATE];
  double          m_stateCostRDOQ  [2][NUM_TRELLIS_STATE];
public:
#if SKIP_IBC_BY_INTRATMP
  double m_bestIntraSATDCost;
  double m_bestIntratmpSATDCost;
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  bool            m_isDimdPredictionSaved;
  bool            m_isObicPredictionSaved;
#endif
#if INTRA_CHROMA_CCCM
  bool            m_firstTransformCccmSatd;
  int             m_satdCccmModeList[TOTAL_NUM_CCCM_MODES];
  double          m_satdSortedCccmCost[TOTAL_NUM_CCCM_MODES];
  bool            m_rdCccmModeEnabled[TOTAL_NUM_CCCM_MODES];
  double          m_rdCccmBestCost[TOTAL_NUM_CCCM_MODES];
  double          m_rdIntraChromaBestCost;
  PelStorage      m_cccmStorage[NUM_CCP_MODES_IN_CCCM][NUM_CCCM_MODES];
  PelUnitBuf      m_cccmStorageTemp[NUM_CCP_MODES_IN_CCCM][NUM_CCCM_MODES];
#if JVET_AD0188_CCP_MERGE
  CcpModelCandidate m_cccmParamsStorage[NUM_CCP_MODES_IN_CCCM][NUM_CCCM_MODES];
  CcpModelCandidate m_glmParamsStorage[NUM_CCP_MODES_IN_GLM][NUM_GLM_PATTERN * NUM_GLM_MODE];
#endif
#endif
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  bool            m_skipDdCcpListConstruction;
  bool            firstTransformDdccp;
  PelStorage      m_ddCcpStorage;
  PelUnitBuf      m_ddCcpStorageTemp;
  std::vector<DecoderDerivedCcpCandidate> m_decoderDerivedCcpList;
  bool            m_skipDdCcpMergeFusionList;
  int             m_numCcpMergefusionRdo;
  double          m_ddccpMergeFusionCost[5];
  int             m_ddCcpMergeFusionModeIndex[5];
  PelStorage      m_ccpFusionStorage[MAX_DDCCP_FUSION_NUM];
#endif
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
  bool            m_skipCcpMergeAdjustSatd;
  bool            m_isCcpMergeAdjustEnabledInRdo[MAX_CCP_CAND_LIST_SIZE << 1];
  bool            m_skipCcpMergeAdjustListConstruction;
  int             m_ccpMergeAdjustListSize;
  CcpModelCandidate m_candListAdjust[MAX_CCP_CAND_LIST_INIT_SIZE << 1];

  bool            m_skipCcpMergeListConstruction;
  int             m_ccpMergeListSize;
  CcpModelCandidate m_candListCcpMerge[MAX_CCP_CAND_LIST_SIZE];
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  int             m_fusionList[ MAX_DDCCP_FUSION_NUM * 2 ];
#endif
  PelStorage      m_ccpMergeAdjustStorage[MAX_CCP_CAND_LIST_SIZE << 1];
#endif
#if INTRA_CHROMA_PREDICTOR_REUSE
  PelStorage      m_normalChromaModesStorage[NUM_CHROMA_INTRA_MODE];
  PelUnitBuf      m_normalChromaModesStorageTemp[NUM_CHROMA_INTRA_MODE];
  PelStorage      m_dimdFusionStorage;
  PelUnitBuf      m_dimdFusionStorageTemp;
#if JVET_AD0188_CCP_MERGE
  CcpModelCandidate m_cclmCcpParamsStorage[NUM_LMC_MODE];
  CcpModelCandidate m_dimdFusionCcpParamsStorage;
#endif
#endif
  IntraSearch();
  ~IntraSearch();

  void init(EncCfg *pcEncCfg, 
#if JVET_V0094_AF0112_BILATERAL_FILTER
            BilateralFilter* bilateralFilter,
#endif    
    TrQuant *pcTrQuant, RdCost *pcRdCost, CABACWriter *CABACEstimator, CtxPool *ctxPool,
            const uint32_t maxCUWidth, const uint32_t maxCUHeight, const uint32_t maxTotalCUDepth,
            EncReshape *m_pcReshape, const unsigned bitDepthY);

  void destroy                    ();

  CodingStructure****getSplitCSBuf() { return m_pSplitCS; }
  CodingStructure****getFullCSBuf () { return m_pFullCS; }
  CodingStructure  **getSaveCSBuf () { return m_pSaveCS; }

  void setModeCtrl                ( EncModeCtrl *modeCtrl ) { m_modeCtrl = modeCtrl; }

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  bool getSaveCuCostInSCIPU       ()               { return m_saveCuCostInSCIPU; }
  void setSaveCuCostInSCIPU       ( bool b )       { m_saveCuCostInSCIPU = b;  }
  void setNumCuInSCIPU            ( uint8_t i )    { m_numCuInSCIPU = i; }
  void saveCuAreaCostInSCIPU      ( Area area, double cost );
  void initCuAreaCostInSCIPU      ();
  double findInterCUCost          ( CodingUnit &cu );
#endif

#if DIMD
  bool            m_skipObicLfnstMtsPass;
  bool            m_skipDimdLfnstMtsPass;
#endif
#if EIP
  bool            m_skipEipLfnstMtsPass;
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  bool            m_skipNnLfnstMtsPass;
#endif
#if TIMD
  bool            m_skipTimdLfnstMtsPass;
  bool            m_skipTimdMergeLfnstPass;
#endif
#if SGPM
  bool            m_skipSgpmLfnstMtsPass;
#endif

public:
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  void resetIndicesRepresentationPnnMemories();
  void resetAreDimdObicPredictionsSaved() { m_isDimdPredictionSaved = false; m_isObicPredictionSaved = false; }
#endif
  void intraPredWithCache(CodingUnit &cu, Partitioner &partitioner, const ModeInfo &mi, PelBuf &piPred);

#if SGPM
  void generateCandListSgpm(CodingUnit &cu, Partitioner &partitioner, PelBuf &piPred,
      const TempCtx &ctxStartIntraLuma,
      DistParam &distParamSad,
      DistParam &distParamHad
      );
#endif
#if EIP
  bool generateCandListEip(CodingUnit &cu, Partitioner &partitioner, PelBuf &piPred,
      const TempCtx &ctxStartIntraLuma,
      DistParam &distParamSad,
      DistParam &distParamHad,
      const int numRdEIP
      );
#endif
  void updateIntraCandListWithMip(CodingUnit &cu, Partitioner &partitioner, PelBuf &piPred,
      static_vector<ModeInfo, FAST_UDI_MAX_RDMODE_NUM> &rdModeList,
      static_vector<double, FAST_UDI_MAX_RDMODE_NUM>   &candCostList,
      static_vector<ModeInfo, FAST_UDI_MAX_RDMODE_NUM> &hadModeList,
      static_vector<double, FAST_UDI_MAX_RDMODE_NUM>   &candHadList,
      const TempCtx &ctxStartIntraLuma,
      int   numModesForFullRD,
      const int numHadCand,
      double &tmpBestSatdCost,
      DistParam &distParamSad,
      DistParam &distParamHad,
      double    *mipHadCost
      );
#if INTRA_TMP
  bool updateIntraCandListWithITmp(CodingUnit &cu, Partitioner &partitioner, PelBuf &piPred,
      static_vector<ModeInfo, FAST_UDI_MAX_RDMODE_NUM> &rdModeList,
      static_vector<double, FAST_UDI_MAX_RDMODE_NUM>   &candCostList,
      static_vector<ModeInfo, FAST_UDI_MAX_RDMODE_NUM> &hadModeList,
      static_vector<double, FAST_UDI_MAX_RDMODE_NUM>   &candHadList,
      const TempCtx &ctxStartIntraTmp,
      const TempCtx &ctxStartIntraLuma,
      int   numModesForFullRD,
      const int numHadCand,
      double &tmpBestSatdCost,
      DistParam &distParamSad,
      DistParam &distParamHad
#if JVET_AG0136_INTRA_TMP_LIC
      , InterPrediction* pcInterPred 
#endif
      );
#endif
  bool     estIntraPredLumaQT(CodingUnit &cu, Partitioner &pm, const double bestCostSoFar = MAX_DOUBLE,
                              bool mtsCheckRangeFlag = false, int mtsFirstCheckId = 0, int mtsLastCheckId = 0,
                              bool moreProbMtsIdxFirst = false, CodingStructure *bestCS = nullptr
  #if JVET_AG0136_INTRA_TMP_LIC
    , InterPrediction* pcInterPred = nullptr
#endif
  );
  void estIntraPredChromaQT       ( CodingUnit &cu, Partitioner& pm 
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                                  , InterPrediction* pcInterPred = nullptr
#endif
  );
#if JVET_AA0126_GLM
  void estGlmPred                  ( PredictionUnit& pu, const TempCtx& ctxStartIntraChroma, std::vector<ChromaIntraPredictionModeInfo>& chromaIntraModeList, int* satdGlmIdcBest );
#endif
#if JVET_Z0050_CCLM_SLOPE
  void estCclmSlopePred            ( PredictionUnit& pu, const TempCtx& ctxStartIntraChroma, std::vector<ChromaIntraPredictionModeInfo>& chromaIntraModeList, CclmOffsets* satdCclmOffsetsBest );
#endif
  void estRegularChromaPred        ( PredictionUnit& pu, const TempCtx& ctxStartIntraChroma, std::vector<ChromaIntraPredictionModeInfo>& chromaIntraModeList, uint32_t* chromaCandModes, InterPrediction* pcInterPred
#if JVET_AD0120_LBCCP && MMLM
                                   , const int lbccpCandIdx, CcpModelCandidate* ccpCandLbccp
#endif
                                   );
#if INTRA_CHROMA_CCCM
  void estIntraCccmPred            ( PredictionUnit& pu, const TempCtx& ctxStartIntraChroma, std::vector<ChromaIntraPredictionModeInfo>& chromaIntraModeList );
#endif

#if JVET_AD0120_LBCCP && MMLM
  void estLbCcpPred                ( PredictionUnit& pu, const TempCtx& ctxStartIntraChroma, std::vector<ChromaIntraPredictionModeInfo>& chromaIntraModeList, int& lbccpCandIdx, CcpModelCandidate* ccpCandLbccp, std::vector<LbCcpModeInfo>& miLbccpList );
#endif

#if JVET_AD0188_CCP_MERGE
  void estIntraCcpMergePred       ( PredictionUnit& pu, const TempCtx& ctxStartIntraChroma, std::vector<ChromaIntraPredictionModeInfo>& chromaIntraModeList, CcpModelCandidate* candList
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
    , int* fusionList
#endif
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
    , int& numPosAdjust, CcpModelCandidate* ccpMergeAdjustCandList
#endif
  );
#endif

#if DIMD
  void estDimdFusionPred            ( PredictionUnit& pu, const TempCtx& ctxStartIntraChroma, std::vector<ChromaIntraPredictionModeInfo>& chromaIntraModeList );
#endif

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  void estDecodeDerivedCcpPred      ( PredictionUnit& pu, const TempCtx& ctxStartIntraChroma, std::vector<ChromaIntraPredictionModeInfo>& chromaIntraModeList );
#endif

  void PLTSearch                  ( CodingStructure &cs, Partitioner& partitioner, ComponentID compBegin, uint32_t numComp);
  uint64_t xFracModeBitsIntra(PredictionUnit &pu, const uint32_t &mode, const ChannelType &compID);
  void invalidateBestModeCost     () { for( int i = 0; i < NUM_LFNST_NUM_PER_SET; i++ ) m_bestModeCostValid[ i ] = false; };

  void sortRdModeListFirstColorSpace(ModeInfo mode, double cost, BdpcmMode bdpcmMode, ModeInfo *rdModeList,
                                     double *rdCostList, BdpcmMode *bdpcmModeList, int &candNum);
  void invalidateBestRdModeFirstColorSpace();
  void setSavedRdModeIdx(int idx) { m_savedRdModeIdx = idx; }
#if JVET_AD0120_LBCCP
  void fillLbccpCandList(PredictionUnit pu, const TempCtx& ctxStartIntraChroma, const PelUnitBuf& lbccpBuf, int &lbccpCandIdx, std::vector<LbCcpModeInfo> &miLbccpList);
#endif

#if JVET_AE0169_BIPREDICTIVE_IBC
  double getBestIntraSADHADCost() { return m_bestIntraSADHADCost; }
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  double getBestIntraSADCost()    { return m_bestIntraSADCost; }
#endif
#if GDR_ENABLED
  int  getNumTopRecons(PredictionUnit &pu, int lumaDirMode, bool isChroma);
  bool isValidIntraPredLuma(PredictionUnit &pu, int lumaDirMode);
  bool isValidIntraPredChroma(PredictionUnit &pu, int lumaDirMode, int chromaDirMode);
#endif
#if SECONDARY_MPM
  int& getMpmListSize()           { return m_mpmListSize; }
  void setLumaIntraPredIdx(PredictionUnit& pu);
#endif
#if EIP
  EipModelCandidate m_eipModel[NUM_DERIVED_EIP];
  EipModelCandidate m_eipMergeModel[MAX_MERGE_EIP];
  void fillEipDimdModes(CodingUnit& cu);
#endif
#if CACHE_INTRA_PREDICTIONS
  void invalidateCachedPredictions()
  {
    m_cachedPredictions.invalidate();
  }
#endif
protected:

  // -------------------------------------------------------------------------------------------------------------------
  // T & Q & Q-1 & T-1
  // -------------------------------------------------------------------------------------------------------------------


  // -------------------------------------------------------------------------------------------------------------------
  // Intra search
  // -------------------------------------------------------------------------------------------------------------------

  void     xEncIntraHeader                         ( CodingStructure &cs, Partitioner& pm, const bool &luma, const bool &chroma, const int subTuIdx = -1 );
  void     xEncSubdivCbfQT                         ( CodingStructure &cs, Partitioner& pm, const bool &luma, const bool &chroma, const int subTuIdx = -1 );
  uint64_t xGetIntraFracBitsQT                     ( CodingStructure &cs, Partitioner& pm, const bool &luma, const bool &chroma, const int subTuIdx = -1, CUCtx * cuCtx = nullptr  );
  uint64_t xGetIntraFracBitsQTSingleChromaComponent( CodingStructure &cs, Partitioner& pm, const ComponentID compID );

  uint64_t xGetIntraFracBitsQTChroma(TransformUnit& tu, const ComponentID &compID);
  void xEncCoeffQT                                 ( CodingStructure &cs, Partitioner& pm, const ComponentID compID, const int subTuIdx = -1, CUCtx * cuCtx = nullptr );

  void xIntraCodingTUBlock(TransformUnit &tu, const ComponentID &compID, Distortion &dist, const ModeInfo *modeInfo,
                           const int &default0Save1Load2 = 0, uint32_t *numSig = nullptr, TrModeList *trModes = nullptr,
                           const bool loadTr = false
#if JVET_AG0136_INTRA_TMP_LIC
    , InterPrediction* pcInterPred=nullptr
#endif
  );
  void xIntraCodingACTTUBlock(TransformUnit &tu, const ComponentID &compID, Distortion &dist,
                              TrModeList *trModes = nullptr, const bool loadTr = false);
#if JVET_W0103_INTRA_MTS
  void xSelectAMTForFullRD(TransformUnit &tu, const ModeInfo& modeInfo
#if JVET_AG0136_INTRA_TMP_LIC
    , InterPrediction* pcInterPred=nullptr
#endif
  );
#endif
  ChromaCbfs xRecurIntraChromaCodingQT( CodingStructure &cs, Partitioner& pm
#if INTRA_CHROMA_ENCODER_OPT
                                      , const PelUnitBuf& predStorage = UnitBuf<Pel>()
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                                      , InterPrediction* pcInterPred = nullptr
#endif
  );
  bool       xRecurIntraCodingLumaQT  ( CodingStructure &cs, Partitioner& pm, const ModeInfo& modeInfo, bool mtsCheckRangeFlag = false, int mtsFirstCheckId = 0, int mtsLastCheckId = 0, bool moreProbMtsIdxFirst = false
#if JVET_AG0136_INTRA_TMP_LIC
    , InterPrediction* pcInterPred=NULL
#endif
  );
  bool       xRecurIntraCodingACTQT(CodingStructure &cs, Partitioner& pm, bool mtsCheckRangeFlag = false, int mtsFirstCheckId = 0, int mtsLastCheckId = 0, bool moreProbMtsIdxFirst = false);

  template<typename T, size_t N>
  void reduceHadCandList(static_vector<T, N>& candModeList, static_vector<double, N>& candCostList, int& numModesForFullRD, const double thresholdHadCost, const double* mipHadCost, const PredictionUnit &pu, const bool fastMip
#if TMRL
    , const double* tmrlCostList
#endif
#if JVET_AC0105_DIRECTIONAL_PLANAR
    , const double* dirPlanarCostList
#endif
#if TIMDM_OBIC_OPT
    , int addRDO=0
#endif
  ); 
  void   derivePLTLossy  (      CodingStructure& cs, Partitioner& partitioner, ComponentID compBegin, uint32_t numComp);
  void   calcPixelPred   (      CodingStructure& cs, Partitioner& partitioner, uint32_t    yPos,      uint32_t xPos,             ComponentID compBegin, uint32_t  numComp);
  void     preCalcPLTIndexRD      (CodingStructure& cs, Partitioner& partitioner, ComponentID compBegin, uint32_t numComp);
  void     calcPixelPredRD        (CodingStructure& cs, Partitioner& partitioner, Pel* orgBuf, Pel* pixelValue, Pel* recoValue, ComponentID compBegin, uint32_t numComp);
  void     deriveIndexMap(CodingStructure &cs, Partitioner &partitioner, ComponentID compBegin, uint32_t numComp,
                          PLTScanMode pltScanMode, double &cost, bool *idxExist);
  bool     deriveSubblockIndexMap(CodingStructure& cs, Partitioner& partitioner, ComponentID compBegin, PLTScanMode pltScanMode, int minSubPos, int maxSubPos, const BinFracBits& fracBitsPltRunType, const BinFracBits* fracBitsPltIndexINDEX, const BinFracBits* fracBitsPltIndexCOPY, const double minCost, bool useRotate);
  double   rateDistOptPLT(PLTRunMode RunType, uint8_t RunIndex, PLTRunMode prevRunType, uint8_t prevRunIndex,
                          uint8_t aboveRunIndex, PLTRunMode& prevCodedRunType, int& prevCodedRunPos, int scanPos,
                          uint32_t width, int dist, int indexMaxValue, const BinFracBits* IndexfracBits,
                          const BinFracBits& TypefracBits);
  uint32_t getTruncBinBits(uint32_t symbol, uint32_t numSymbols);
  uint32_t getEpExGolombNumBins   (uint32_t symbol, uint32_t count);
#if JVET_Z0050_CCLM_SLOPE
  void xFindBestCclmDeltaSlopeSATD(PredictionUnit &pu, ComponentID compID, int cclmModel, int &deltaBest, int64_t &satdBest);
#endif
#if JVET_AA0126_GLM
  void xFindBestGlmIdcSATD(PredictionUnit &pu, ComponentID compID, int &idcBest, int64_t &satdBest);
#endif
};// END CLASS DEFINITION EncSearch

//! \}

#endif // __ENCSEARCH__
