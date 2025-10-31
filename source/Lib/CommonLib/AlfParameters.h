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

/** \file     AlfParameters.h
    \brief    Define types for storing ALF parameters
*/

#ifndef __ALFPARAMETERS__
#define __ALFPARAMETERS__

#include <vector>
#include "CommonDef.h"

//! \ingroup AlfParameters
//! \{
enum AlfFilterType
{
  ALF_FILTER_5,
  ALF_FILTER_7,
  CC_ALF,
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  ALF_FILTER_13_FIX_DB,
  ALF_FILTER_9_FIX,
#endif
  ALF_NUM_OF_FILTER_TYPES
};

static const int size_CC_ALF = -1;
#if JVET_AK0065_TALF
static const int size_TALF = -2;
#endif

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
enum AlfFixedFilterType
{
  ALF_FIXED_FILTER_13_DB_9,
  ALF_FIXED_FILTER_9_DB_9
};
const int alfTypeToSize[ALF_NUM_OF_FILTER_TYPES] = { 5, 7, size_CC_ALF, 13, 9 };
#endif

struct AlfFilterShape
{
  AlfFilterShape(int size) : filterLength(size), numCoeff(size * size / 4 + 1)
  {
    if( size == 5 )
    {
#if ALF_IMPROVEMENT
      transposePattern[0] = { 0, 1, 2, 3, 4, 5, 6 };
      transposePattern[1] = { 4, 1, 5, 3, 0, 2, 6 };
      transposePattern[2] = { 0, 3, 2, 1, 4, 5, 6 };
      transposePattern[3] = { 4, 3, 5, 1, 0, 2, 6 };
#endif
      pattern = {
                 0,
             1,  2,  3,
         4,  5,  6,  5,  4,
             3,  2,  1,
                 0
      };

      filterType = ALF_FILTER_5;
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
      numOrder = 0;
      indexSecOrder = numCoeff - 1;
      offset0 = 0;
#endif
    }
    else if( size == 7 )
    {
#if ALF_IMPROVEMENT
      transposePattern[0] = { 0, 1,  2, 3, 4, 5,  6, 7, 8, 9, 10, 11, 12 };
      transposePattern[1] = { 9, 4, 10, 8, 1, 5, 11, 7, 3, 0,  2,  6, 12 };
      transposePattern[2] = { 0, 3,  2, 1, 8, 7,  6, 4, 4, 9, 10, 11, 12 };
      transposePattern[3] = { 9, 8, 10, 4, 3, 7, 11, 5, 1, 0,  2,  6, 12 };
#endif
      pattern = {
                     0,
                 1,  2,  3,
             4,  5,  6,  7,  8,
         9, 10, 11, 12, 11, 10, 9,
             8,  7,  6,  5,  4,
                 3,  2,  1,
                     0
      };

      filterType = ALF_FILTER_7;
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
      numOrder = 0;
      indexSecOrder = numCoeff - 1;
      offset0 = 0;
#endif
    }
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
    else if( size == 13 )
    {
      transposePattern[0] = { 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
      , 34, 35, 36,
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
      37
#endif
#else
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
      , 34
#endif
#endif
      };
      transposePattern[1] = { 6, 7, 8, 3, 9, 5, 0, 1, 2, 4, 22, 23, 24, 25, 17, 26, 21, 14, 18, 27, 20, 16, 10, 11, 12, 13, 15, 19, 28, 29, 30, 31, 32, 33
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
      , 34, 35, 36,
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
      37
#endif
#else
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
      , 34
#endif
#endif
      };
      transposePattern[2] = { 0, 1, 2, 5, 4, 3, 6, 7, 8, 9, 10, 11, 12, 13, 16, 15, 14, 21, 20, 19, 18, 17, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
      , 34, 35, 36,
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
      37
#endif
#else
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
      , 34
#endif
#endif
      };
      transposePattern[3] = { 6, 7, 8, 5, 9, 3, 0, 1, 2, 4, 22, 23, 24, 25, 21, 26, 17, 16, 20, 27, 18, 14, 10, 11, 12, 13, 15, 19, 28, 29, 30, 31, 32, 33
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
      , 34, 35, 36,
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
      37
#endif
#else
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
      , 34
#endif
#endif
      };
      pattern = {};
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
      numCoeff = 34 + 3 + JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT;
#else
      numCoeff = 34 + JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT;
#endif
      filterType = ALF_FILTER_13_FIX_DB;
      numOrder = 2;
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER || JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
      indexSecOrder = 30 + 2;
#else
      indexSecOrder = 30;
#endif
      offset0 = 0;
    }
    else if( size == 9 )
    {
      transposePattern[0] = { 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25 };
      transposePattern[1] = { 16, 9, 17, 15, 4, 10, 18, 14, 8, 1, 5, 11, 19, 13, 7, 3, 0, 2, 6, 12, 22, 23, 20, 21, 24, 25 };
      transposePattern[2] = {  0, 3, 2, 1, 8, 7, 6, 5, 4, 15, 14, 13, 12, 11, 10, 9, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25 };
      transposePattern[3] = {  16, 15, 17, 9, 8, 14, 18, 10, 4, 3, 7, 13, 19, 11, 5, 1, 0, 2, 6, 12, 22, 23, 20, 21, 24, 25};
      pattern = {};
      numCoeff = 26;
      filterType = ALF_FILTER_9_FIX;
      numOrder = 2;
      indexSecOrder = 24;
      offset0 = 0;
    }
#endif
    else if (size == size_CC_ALF)
    {
      size = 4;
#if JVET_X0071_LONGER_CCALF
      filterLength = MAX_NUM_CC_ALF_CHROMA_COEFF;
      numCoeff = MAX_NUM_CC_ALF_CHROMA_COEFF;
#else
      filterLength = 8;
      numCoeff = 8;
#endif
      filterType   = CC_ALF;
    }
#if JVET_AK0065_TALF
    else if (size == size_TALF)
    {
      numCoeff = NUM_TALF_COEFF + 1;
    }
#endif
    else
    {
      filterType = ALF_NUM_OF_FILTER_TYPES;
      THROW("Wrong ALF filter shape");
    }
  }

  AlfFilterType filterType;
  int filterLength;
  int              numCoeff;
#if ALF_IMPROVEMENT
  std::vector<int> transposePattern[4];
#endif
  std::vector<int> pattern;
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  int numOrder;
  int indexSecOrder;
  int offset0;
#endif
};
#if JVET_AK0065_TALF
using AlfApsList = static_vector<int, TALF_ALF_CTB_MAX_NUM_APS>;
struct TAlfControl
{
  bool             enabledFlag;
  AlfApsList       apsIds;
  TAlfMode         mode;
  bool             newFilters;
  void reset()
  {
    enabledFlag = false;
    apsIds.clear();
    mode = TAlfMode::FORWARD_TALF_MV;
    newFilters = false;
  }

  TAlfControl()
  {
    reset();
  }
};
struct refComb
{
  RefPicList rplId;
  int refId;
  int poc;
  int absPocDiff;
  refComb(const RefPicList _rplId, const int _refId, const int _poc, const int _absPocDiff)
  {
    rplId = _rplId;
    refId = _refId;
    poc = _poc;
    absPocDiff = _absPocDiff;
  }
  bool operator==(const refComb& other) const
  {
    return poc == other.poc;
  }
};

struct TAlfFilterParam
{
  bool        newFlag;
  uint8_t     filterCount;
  int         shapeIdx;
  int         shift[MAX_NUM_TALF_FILTERS];
  int         clipFlag[MAX_NUM_TALF_FILTERS];
  AlfCoeff    coeff[MAX_NUM_TALF_FILTERS][NUM_TALF_COEFF + 1];
  AlfClipIdx  clipIdx[MAX_NUM_TALF_FILTERS][NUM_TALF_COEFF + 1];
  TAlfFilterParam()
  {
    reset();
  }
  void reset()
  {
    newFlag = false;
    filterCount = 0;
    shapeIdx = 0;
    std::memset(shift, 0, sizeof(shift));
    std::memset(clipFlag, 0, sizeof(clipFlag));
    std::memset(coeff, 0, sizeof(coeff));
    std::memset(clipIdx, 0, sizeof(clipIdx));
  }
  const TAlfFilterParam& operator = (const TAlfFilterParam& src)
  {
    newFlag = src.newFlag;
    filterCount = src.filterCount;
    shapeIdx = src.shapeIdx;
    std::memcpy(shift, src.shift, sizeof(shift));
    std::memcpy(clipFlag, src.clipFlag, sizeof(clipFlag));
    std::memcpy(coeff, src.coeff, sizeof(coeff));
    std::memcpy(clipIdx, src.clipIdx, sizeof(clipIdx));

    return *this;
  }

  bool operator!=(const TAlfFilterParam& other)
  {
    if (filterCount != other.filterCount || shapeIdx != other.shapeIdx)
    {
      return true;
    }
    for (int fIdx = 0; fIdx < filterCount; fIdx++)
    {
      if (shift[fIdx] != other.shift[fIdx] || clipFlag[fIdx] != other.clipFlag[fIdx])
      {
        return true;
      }
      for (int cIdx = 0; cIdx < NUM_TALF_COEFF; cIdx++)
      {
        if (coeff[fIdx][cIdx] != other.coeff[fIdx][cIdx])
        {
          return true;
        }
        if (coeff[fIdx][cIdx] && clipIdx[fIdx][cIdx] != other.clipIdx[fIdx][cIdx])
        {
          return true;
        }
      }
    }

    return false;
  }
};

struct TAlfCtbParam
{
  bool    enabledFlag;
  uint8_t setIdx;
  uint8_t filterIdx;

  void reset()
  {
    enabledFlag = false;
    setIdx = 0;
    filterIdx = 0;
  }

  TAlfCtbParam()
  {
    reset();
  }

  const TAlfCtbParam& operator = (const TAlfCtbParam& src)
  {
    enabledFlag = src.enabledFlag;
    setIdx = src.setIdx;
    filterIdx = src.filterIdx;

    return *this;
  }
};

struct TAlfPosInfo
{
  int refIdx;
  RefPicList refPicList;
  Position offset;

  TAlfPosInfo()
  {
    refIdx = -1;
    refPicList = NUM_REF_PIC_LIST_01;
    offset = Position();
  }
  TAlfPosInfo(const int _refIdx, const int _refPicList, const int _offsetX, const int _offsetY)
  {
    refIdx = _refIdx;
    refPicList = RefPicList(_refPicList);
    offset.x = _offsetX;
    offset.y = _offsetY;
  }
};
#else
using AlfApsList = static_vector<int, ALF_CTB_MAX_NUM_APS>;
#endif
struct AlfParam
{
  bool                         enabledFlag[MAX_NUM_COMPONENT];                          // alf_slice_enable_flag, alf_chroma_idc
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  char                         lumaClassifierIdx[ALF_MAX_NUM_ALTERNATIVES_LUMA];
#endif
#if ALF_IMPROVEMENT
  EnumArray<bool[8], ChannelType> nonLinearFlag;
  EnumArray<AlfFilterType, ChannelType> filterType;
  int                          numAlternativesLuma;
  AlfCoeff                     lumaCoeff[ALF_MAX_NUM_ALTERNATIVES_LUMA][MAX_NUM_ALF_CLASSES * MAX_NUM_ALF_LUMA_COEFF];
  AlfClipIdx                   lumaClipp[ALF_MAX_NUM_ALTERNATIVES_LUMA][MAX_NUM_ALF_CLASSES * MAX_NUM_ALF_LUMA_COEFF];
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  char                         coeffBits[ALF_MAX_NUM_ALTERNATIVES_LUMA];
#endif
#else
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  char                         coeffBits;
#endif
  EnumArray<bool, ChannelType> nonLinearFlag;
  AlfCoeff                     lumaCoeff[MAX_NUM_ALF_CLASSES * MAX_NUM_ALF_LUMA_COEFF];   // alf_coeff_luma_delta[i][j]
  AlfClipIdx                   lumaClipp[MAX_NUM_ALF_CLASSES * MAX_NUM_ALF_LUMA_COEFF];   // alf_clipp_luma_[i][j]
#endif
  int                          numAlternativesChroma;                                                  // alf_chroma_num_alts_minus_one + 1
  AlfCoeff chromaCoeff[ALF_MAX_NUM_ALTERNATIVES_CHROMA][MAX_NUM_ALF_CHROMA_COEFF];   // alf_coeff_chroma[i]
  AlfClipIdx chromaClipp[ALF_MAX_NUM_ALTERNATIVES_CHROMA][MAX_NUM_ALF_CHROMA_COEFF];   // alf_clipp_chroma[i]
#if ALF_IMPROVEMENT
  AlfBankIdx filterCoeffDeltaIdx[ALF_MAX_NUM_ALTERNATIVES_LUMA][MAX_NUM_ALF_CLASSES];                                 // filter_coeff_delta[i]
  bool                         alfLumaCoeffFlag[ALF_MAX_NUM_ALTERNATIVES_LUMA][MAX_NUM_ALF_CLASSES];                   // alf_luma_coeff_flag[i]
  int                          numLumaFilters[ALF_MAX_NUM_ALTERNATIVES_LUMA];                                          // number_of_filters_minus1 + 1
#else
  AlfBankIdx filterCoeffDeltaIdx[MAX_NUM_ALF_CLASSES];                                 // filter_coeff_delta[i]
  bool                         alfLumaCoeffFlag[MAX_NUM_ALF_CLASSES];                   // alf_luma_coeff_flag[i]
  int                          numLumaFilters;                                          // number_of_filters_minus1 + 1
#endif
  bool                         alfLumaCoeffDeltaFlag;                                   // alf_luma_coeff_delta_flag
  EnumArray<std::vector<AlfFilterShape>, ChannelType> *filterShapes;
  EnumArray<bool, ChannelType>                         newFilterFlag;

  AlfParam()
  {
    reset();
  }

  void reset()
  {
    std::memset( enabledFlag, false, sizeof( enabledFlag ) );
#if ALF_IMPROVEMENT
    std::memset( nonLinearFlag[ChannelType::LUMA], false, sizeof( bool ) * 8);
    std::memset( nonLinearFlag[ChannelType::CHROMA], false, sizeof(bool) * 8);
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    std::memset(coeffBits, 0, sizeof(coeffBits));
#endif
#else
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    coeffBits = 0;
#endif
    nonLinearFlag.fill(false);
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
    std::memset( lumaClassifierIdx, 0, sizeof( lumaClassifierIdx ) );
#endif
    std::memset( lumaCoeff, 0, sizeof( lumaCoeff ) );
    std::memset( lumaClipp, 0, sizeof( lumaClipp ) );
    numAlternativesChroma = 1;
    std::memset( chromaCoeff, 0, sizeof( chromaCoeff ) );
    std::memset( chromaClipp, 0, sizeof( chromaClipp ) );
    std::memset( filterCoeffDeltaIdx, 0, sizeof( filterCoeffDeltaIdx ) );
    std::memset( alfLumaCoeffFlag, true, sizeof( alfLumaCoeffFlag ) );
#if ALF_IMPROVEMENT
    filterType.fill( ALF_NUM_OF_FILTER_TYPES );
    numAlternativesLuma = 1;
    for ( int i = 0; i < ALF_MAX_NUM_ALTERNATIVES_LUMA; i++ )
    {
      numLumaFilters[i] = 1;
    }
#else
    numLumaFilters = 1;
#endif
    alfLumaCoeffDeltaFlag = false;
    newFilterFlag.fill(false);
  }

  const AlfParam& operator = ( const AlfParam& src )
  {
    std::memcpy( enabledFlag, src.enabledFlag, sizeof( enabledFlag ) );
#if ALF_IMPROVEMENT
    std::memcpy( nonLinearFlag[ChannelType::LUMA], src.nonLinearFlag[ChannelType::LUMA], sizeof( bool ) * 8 );
    std::memcpy( nonLinearFlag[ChannelType::CHROMA], src.nonLinearFlag[ChannelType::CHROMA], sizeof( bool ) * 8 );
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    std::memcpy( coeffBits, src.coeffBits, sizeof( coeffBits ) );
#endif
#else
    nonLinearFlag = src.nonLinearFlag;
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
   coeffBits = src.coeffBits;
#endif
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
    std::memcpy( lumaClassifierIdx, src.lumaClassifierIdx, sizeof( lumaClassifierIdx ) );
#endif
    std::memcpy( lumaCoeff, src.lumaCoeff, sizeof( lumaCoeff ) );
    std::memcpy( lumaClipp, src.lumaClipp, sizeof( lumaClipp ) );
    numAlternativesChroma = src.numAlternativesChroma;
    std::memcpy( chromaCoeff, src.chromaCoeff, sizeof( chromaCoeff ) );
    std::memcpy( chromaClipp, src.chromaClipp, sizeof( chromaClipp ) );
    std::memcpy( filterCoeffDeltaIdx, src.filterCoeffDeltaIdx, sizeof( filterCoeffDeltaIdx ) );
    std::memcpy( alfLumaCoeffFlag, src.alfLumaCoeffFlag, sizeof( alfLumaCoeffFlag ) );
#if ALF_IMPROVEMENT
    filterType = src.filterType;
    numAlternativesLuma = src.numAlternativesLuma;
    std::memcpy( numLumaFilters, src.numLumaFilters, sizeof( numLumaFilters ) );
#else
    numLumaFilters = src.numLumaFilters;
#endif
    alfLumaCoeffDeltaFlag = src.alfLumaCoeffDeltaFlag;
    filterShapes = src.filterShapes;
    newFilterFlag         = src.newFilterFlag;
    return *this;
  }

  bool operator==( const AlfParam& other )
  {
    if( memcmp( enabledFlag, other.enabledFlag, sizeof( enabledFlag ) ) )
    {
      return false;
    }
#if ALF_IMPROVEMENT
    if( filterType != other.filterType )
    {
      return false;
    }
    if( memcmp( nonLinearFlag[ChannelType::CHROMA], other.nonLinearFlag[ChannelType::CHROMA], sizeof( bool ) * 8  ) )
    {
      return false;
    }
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    if( memcmp( coeffBits, other.coeffBits, sizeof( coeffBits ) ) )
    {
      return false;
    }
#endif
    if( memcmp( nonLinearFlag[ChannelType::LUMA], other.nonLinearFlag[ChannelType::LUMA], sizeof( bool ) * 8  ) )
#else
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    if( coeffBits != other.coeffBits )
    {
      return false;
    }
#endif
    if (nonLinearFlag != other.nonLinearFlag)
#endif
    {
      return false;
    }
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
    if( memcmp( lumaClassifierIdx, other.lumaClassifierIdx, sizeof( lumaClassifierIdx ) ) )
    {
      return false;
    }
#endif

    if( memcmp( lumaCoeff, other.lumaCoeff, sizeof( lumaCoeff ) ) )
    {
      return false;
    }
    if( memcmp( lumaClipp, other.lumaClipp, sizeof( lumaClipp ) ) )
    {
      return false;
    }
    if( memcmp( chromaCoeff, other.chromaCoeff, sizeof( chromaCoeff ) ) )
    {
      return false;
    }
    if( memcmp( chromaClipp, other.chromaClipp, sizeof( chromaClipp ) ) )
    {
      return false;
    }
    if( memcmp( filterCoeffDeltaIdx, other.filterCoeffDeltaIdx, sizeof( filterCoeffDeltaIdx ) ) )
    {
      return false;
    }
    if( memcmp( alfLumaCoeffFlag, other.alfLumaCoeffFlag, sizeof( alfLumaCoeffFlag ) ) )
    {
      return false;
    }
    if (newFilterFlag != other.newFilterFlag)
    {
      return false;
    }
    if( numAlternativesChroma != other.numAlternativesChroma )
    {
      return false;
    }
#if ALF_IMPROVEMENT
    if( numAlternativesLuma != other.numAlternativesLuma )
    {
      return false;
    }
    if( memcmp( numLumaFilters, other.numLumaFilters, sizeof( numLumaFilters ) ) )
#else
    if( numLumaFilters != other.numLumaFilters )
#endif
    {
      return false;
    }
    if( alfLumaCoeffDeltaFlag != other.alfLumaCoeffDeltaFlag )
    {
      return false;
    }

    return true;
  }

  bool operator!=( const AlfParam& other )
  {
    return !( *this == other );
  }
};
#if CCSAO
struct CcSaoComParam
{
  bool     enabled   [MAX_NUM_COMPONENT];
  bool     extChroma [MAX_NUM_COMPONENT];
  int      reusePrv  [MAX_NUM_COMPONENT];
  int      reusePrvId[MAX_NUM_COMPONENT];
  uint8_t  setNum    [MAX_NUM_COMPONENT];
  bool     setEnabled[MAX_NUM_COMPONENT][MAX_CCSAO_SET_NUM];
  bool     setType   [MAX_NUM_COMPONENT][MAX_CCSAO_SET_NUM];
  uint16_t candPos   [MAX_NUM_COMPONENT][MAX_CCSAO_SET_NUM][MAX_NUM_COMPONENT];  // BO 0: candPosY, EO 0: edgeDir, 1: edgeCmp, 2: dummy
  uint16_t bandNum   [MAX_NUM_COMPONENT][MAX_CCSAO_SET_NUM][MAX_NUM_COMPONENT];
  short    offset    [MAX_NUM_COMPONENT][MAX_CCSAO_SET_NUM][MAX_CCSAO_CLASS_NUM];
  CcSaoComParam()
  {
    reset();
  }
  void reset()
  {
    std::memset( enabled,    false, sizeof( enabled    ) );
    std::memset( extChroma,  false, sizeof( extChroma  ) );
    std::memset( reusePrv,   false, sizeof( reusePrv   ) );
    std::memset( reusePrvId,     0, sizeof( reusePrvId ) );
    std::memset( setNum,         0, sizeof( setNum     ) );
    std::memset( setEnabled, false, sizeof( setEnabled ) );
    std::memset( setType,        0, sizeof( setType    ) );
    std::memset( candPos,        0, sizeof( candPos    ) );
    std::memset( bandNum,        0, sizeof( bandNum    ) );
    std::memset( offset,         0, sizeof( offset     ) );
  }
  void reset(ComponentID compID)
  {
    enabled   [compID] = false;
    extChroma [compID] = false;
    reusePrv  [compID] = false;
    reusePrvId[compID] = 0;
    setNum    [compID] = 0;
    std::memset( setEnabled[compID], false, sizeof( setEnabled[compID]) );
    std::memset( setType   [compID],     0, sizeof( setType   [compID]) );
    std::memset( candPos   [compID],     0, sizeof( candPos   [compID]) );
    std::memset( bandNum   [compID],     0, sizeof( bandNum   [compID]) );
    std::memset( offset    [compID],     0, sizeof( offset    [compID]) );
  }
  const CcSaoComParam& operator = ( const CcSaoComParam& src )
  {
    std::memcpy( enabled,    src.enabled,    sizeof( enabled    ) );
    std::memcpy( extChroma,  src.extChroma,  sizeof( extChroma  ) );
    std::memcpy( reusePrv,   src.reusePrv,   sizeof( reusePrv   ) );
    std::memcpy( reusePrvId, src.reusePrvId, sizeof( reusePrvId ) );
    std::memcpy( setNum,     src.setNum,     sizeof( setNum     ) );
    std::memcpy( setEnabled, src.setEnabled, sizeof( setEnabled ) );
    std::memcpy( setType,    src.setType,    sizeof( setType    ) );
    std::memcpy( candPos,    src.candPos,    sizeof( candPos    ) );
    std::memcpy( bandNum,    src.bandNum,    sizeof( bandNum    ) );
    std::memcpy( offset,     src.offset,     sizeof( offset     ) );
    return *this;
  }
};

struct CcSaoPrvParam
{
  bool     enabled;
  bool     extChroma;
  int      reusePrv;
  int      reusePrvId;
  int      temporalId;
  uint8_t  setNum;
  bool     setEnabled[MAX_CCSAO_SET_NUM];
  bool     setType   [MAX_CCSAO_SET_NUM];
  uint16_t candPos   [MAX_CCSAO_SET_NUM][MAX_NUM_COMPONENT];
  uint16_t bandNum   [MAX_CCSAO_SET_NUM][MAX_NUM_COMPONENT];  
  short    offset    [MAX_CCSAO_SET_NUM][MAX_CCSAO_CLASS_NUM];
  uint8_t  ccSaoControl[MAX_CCSAO_CTU_NUM];
  int      picHeight;
  int      picWidth;
  CcSaoPrvParam()
  {
    reset();
  }
  void reset()
  {
    enabled    = false;
    extChroma  = false;
    reusePrv   = false;
    reusePrvId = 0;
    temporalId = 0;
    setNum = 0;
    std::memset( setEnabled, false, sizeof( setEnabled ) );
    std::memset( setType,        0, sizeof( setType    ) );
    std::memset( candPos,        0, sizeof( candPos    ) );
    std::memset( bandNum,        0, sizeof( bandNum    ) );
    std::memset( offset,         0, sizeof( offset     ) );
    std::memset( ccSaoControl,   0, sizeof( ccSaoControl ) );
  }
  const CcSaoPrvParam& operator = ( const CcSaoPrvParam& src )
  {
    enabled    = src.enabled;
    extChroma  = src.extChroma;
    reusePrv   = src.reusePrv;
    reusePrvId = src.reusePrvId;
    temporalId = src.temporalId;
    setNum     = src.setNum;
    std::memcpy( setEnabled, src.setEnabled, sizeof( setEnabled ) );
    std::memcpy( setType,    src.setType,    sizeof( setType    ) );
    std::memcpy( candPos,    src.candPos,    sizeof( candPos    ) );
    std::memcpy( bandNum,    src.bandNum,    sizeof( bandNum    ) );
    std::memcpy( offset,     src.offset,     sizeof( offset     ) );
    std::memcpy( ccSaoControl, src.ccSaoControl, sizeof( ccSaoControl ) );
    return *this;
  }
};
#endif
struct CcAlfFilterParam
{
  bool    ccAlfFilterEnabled[2];
  bool    ccAlfFilterIdxEnabled[2][MAX_NUM_CC_ALF_FILTERS];
  uint8_t ccAlfFilterCount[2];
#if JVET_AH0057_CCALF_COEFF_PRECISION
  uint8_t ccAlfCoeffPrec[2];
#endif
  AlfCoeff ccAlfCoeff[2][MAX_NUM_CC_ALF_FILTERS][MAX_NUM_CC_ALF_CHROMA_COEFF];
  int     newCcAlfFilter[2];
  int     numberValidComponents;
  CcAlfFilterParam()
  {
    reset();
  }
  void reset()
  {
    std::memset( ccAlfFilterEnabled, false, sizeof( ccAlfFilterEnabled ) );
    std::memset( ccAlfFilterIdxEnabled, false, sizeof( ccAlfFilterIdxEnabled ) );
    std::memset( ccAlfCoeff, 0, sizeof( ccAlfCoeff ) );
    ccAlfFilterCount[0] = ccAlfFilterCount[1] = MAX_NUM_CC_ALF_FILTERS;
#if JVET_AH0057_CCALF_COEFF_PRECISION
    ccAlfCoeffPrec[0] = ccAlfCoeffPrec[1] = 0;
#endif
    numberValidComponents = 3;
    newCcAlfFilter[0] = newCcAlfFilter[1] = 0;
  }
  const CcAlfFilterParam& operator = ( const CcAlfFilterParam& src )
  {
    std::memcpy( ccAlfFilterEnabled, src.ccAlfFilterEnabled, sizeof( ccAlfFilterEnabled ) );
    std::memcpy( ccAlfFilterIdxEnabled, src.ccAlfFilterIdxEnabled, sizeof( ccAlfFilterIdxEnabled ) );
    std::memcpy( ccAlfCoeff, src.ccAlfCoeff, sizeof( ccAlfCoeff ) );
    ccAlfFilterCount[0] = src.ccAlfFilterCount[0];
    ccAlfFilterCount[1] = src.ccAlfFilterCount[1];
    numberValidComponents = src.numberValidComponents;
    newCcAlfFilter[0] = src.newCcAlfFilter[0];
    newCcAlfFilter[1] = src.newCcAlfFilter[1];
#if JVET_AH0057_CCALF_COEFF_PRECISION
    ccAlfCoeffPrec[0] = src.ccAlfCoeffPrec[0];
    ccAlfCoeffPrec[1] = src.ccAlfCoeffPrec[1];
#endif
    return *this;
  }
};
//! \}

#if JVET_AI0084_ALF_RESIDUALS_SCALING
static const int shiftPrecis = 3;

static const int shiftCorr = 3;
static const int oneCorr = (1 << shiftCorr);
static const int offCorr = (1 << (shiftCorr - 1));

static const int shiftCorrChroma = 3;
static const int oneCorrChroma = (1 << shiftCorrChroma);
static const int offCorrChroma = (1 << (shiftCorrChroma - 1));

static const int nbCorrAlfScale[4] = { 0, 5, 5, 9 };

static const int nbCorrChromaAlfScale[4] = { 5, 5, 5, 5 };


struct ScaleAlfEnc
{
  static const int nbCorr = 12;

  std::vector<int>  num;
  uint64_t  mse[MAX_NUM_ALF_CLASSES][nbCorr];
  double bestCost[MAX_NUM_ALF_CLASSES];

  void reset()
  {
    num.resize(MAX_NUM_ALF_CLASSES, 0);
    memset(num.data(), 0, sizeof(int) * num.size());
    memset(mse, 0, sizeof(mse));
  }

  void addMse(const int idxClass, const int idxCorr, const int s)
  {
    mse[idxClass][idxCorr] += s * s;
    if (idxCorr == 0)
    {
      num[idxClass]++;
    }
  }

};

struct ScaleAlf
{
  static const int maxGroupShift = 4;

  bool  initDone = false;
  bool  initMinMaxDone = false;
  int filterSetIndex;
  int classifierIdx;
  int alt_num;
  std::vector<int>  idxCorr;
  int idxClassMin, idxClassMax;
  // group :
  std::vector<int>  groupIdxCorr;
  int groupShift;
  int groupSize;
  int groupNum;
  bool usePrev;

  int apsIdx;
  int bitDepth;

  void reset()
  {
    idxCorr.resize(MAX_NUM_ALF_CLASSES, 0);
    groupIdxCorr.resize(MAX_NUM_ALF_CLASSES, 0);

    std::fill(idxCorr.begin(), idxCorr.end(), 0);
    idxClassMin = 0;
    idxClassMax = MAX_NUM_ALF_CLASSES - 1;

    std::fill(groupIdxCorr.begin(), groupIdxCorr.end(), 0);
    groupShift = groupNum = 0;
    groupSize = MAX_NUM_ALF_CLASSES;

    apsIdx = -1;

    usePrev = false;

    initDone = false;
  }

  void setMinMax(const Pel lumaMin = 0, const Pel lumaMax = 1024, const bool bCheckClassifier = true)
  {
    const int c = classifierIdx;
    idxClassMin = (!bCheckClassifier || c == 1) ? ((lumaMin * MAX_NUM_ALF_CLASSES) >> bitDepth) : 0;
    idxClassMax = (!bCheckClassifier || c == 1) ? ((lumaMax * MAX_NUM_ALF_CLASSES) >> bitDepth) : (MAX_NUM_ALF_CLASSES - 1);

    initMinMaxDone = true;
  }

  void init(const int f, const int a, const int c, const int bDepth)
  {
    filterSetIndex = f;
    alt_num = a;
    classifierIdx = c;

    reset();

    idxClassMin = 0;
    idxClassMax = MAX_NUM_ALF_CLASSES - 1;
    bitDepth = bDepth;
    initDone = true;
  }

  int setGroupSize(const int _groupShift)
  {
    groupShift = _groupShift;
    groupNum = 1 << groupShift;

    const int kMin = idxClassMin;
    const int kMax = idxClassMax;
    groupSize = (kMax - kMin + 1) >> groupShift;
    return groupSize;
  }

  void  fillIdxCorr()
  {
    if (usePrev)
    {
      return;
    }

    const int kMin = idxClassMin;
    const int kMax = idxClassMax;

    CHECK(groupSize != ((kMax - kMin + 1) >> groupShift), "fillIdxCorr() check groupSize failed.");

    memset(idxCorr.data(), 0, sizeof(int) * idxCorr.size());
    for (int g = 0; g < groupNum; g++)
    {
      int kMinG = kMin + g * groupSize;
      int kMaxG = (g == groupNum - 1) ? (kMax + 1) : (kMin + (g + 1) * groupSize);
      for (int k = kMinG; k < kMaxG; k++)
      {
        idxCorr[k] = groupIdxCorr[g];
      }
    }

  }

  void setApsIdx(const int _apsIdx)
  {
    apsIdx = _apsIdx;
  }

  void copyFrom(ScaleAlf& other)
  {
    *this = other;
  }

};
#endif

#if JVET_AK0065_TALF
const Position templateShape0[NUM_TALF_COEFF] = {
  Position(0, 0), Position(1, 0), Position(0, 1), Position(1, 1), Position(-1, 1), Position(2, 0), Position(0, 2), Position(-2, 1), Position(2, 1), Position(-1, 2), Position(1, 2), Position(3, 0), Position(0, 3)
};
const Position templateShape1[NUM_TALF_COEFF] = {
  Position(0, 0), Position(1, 0), Position(0, 1), Position(1, 1), Position(-1, 1), Position(2, 0), Position(0, 2), Position(3, 0), Position(0, 3), Position(4, 0), Position(0, 4), Position(5, 0), Position(0, 5)
};
#endif
#endif  // end of #ifndef  __ALFPARAMETERS__
