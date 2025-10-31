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

/** \file     AdaptiveLoopFilter.cpp
    \brief    adaptive loop filter class
*/

#include "AdaptiveLoopFilter.h"
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
#include "AlfFixedFilters.h"
#endif
#include "CodingStructure.h"
#include "Picture.h"
#include <array>
#include <cmath>

const EnumArray<int, ChannelType> AdaptiveLoopFilter::ALF_NUM_CLIP_VALS = { 4, 4 };

AdaptiveLoopFilter::AdaptiveLoopFilter()
#if !JVET_X0071_ALF_BAND_CLASSIFIER && !JVET_AD0222_ALF_RESI_CLASS && !JVET_AE0139_ALF_IMPROVED_FIXFILTER
  : m_classifier( nullptr )
#endif
{
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS || JVET_AE0139_ALF_IMPROVED_FIXFILTER
  for( int i = 0; i < ALF_NUM_CLASSIFIER_STORAGE; i++ )
  {
    m_classifier[i] = nullptr;
  }
#endif
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION
  m_classifierCodingInfo = nullptr;
#endif
  for (size_t i = 0; i < NUM_DIRECTIONS; i++)
  {
    m_laplacian[i] = m_laplacianPtr[i];
    for (size_t j = 0; j < sizeof(m_laplacianPtr[i]) / sizeof(m_laplacianPtr[i][0]); j++)
    {
      m_laplacianPtr[i][j] = m_laplacianData[i][j];
    }
  }

  for( int compIdx = 0; compIdx < MAX_NUM_COMPONENT; compIdx++ )
  {
    m_modes[compIdx] = nullptr;
  }

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  for (size_t i = 0; i < 4; i++)
  {
    m_tempData[i] = m_tempDataPtr[i];
    for (size_t j = 0; j < sizeof(m_tempDataPtr[i]) / sizeof(m_tempDataPtr[i][0]); j++)
    {
      m_tempDataPtr[i][j] = m_tempDataData[i][j];
    }
  }
  int ind = 0;
  memset(m_mappingDir, 0, sizeof(m_mappingDir));
  for (int i = 0; i < NUM_DIR_FIX; i++)
  {
    for (int j = 0; j <= i; j++)
    {
      m_mappingDir[i][j] = ind;
      ind++;
    }
  }
  m_ctuPadFlag = nullptr;
  m_fixFilter13x13Db9Blk = fixedFilterBlk<ALF_FIXED_FILTER_13_DB_9>;
  m_fixFilter9x9Db9Blk = fixedFilterBlk<ALF_FIXED_FILTER_9_DB_9>;
  m_filter13x13BlkFixDb = filterBlk<ALF_FILTER_13_FIX_DB>;
  m_filter9x9BlkFix = filterBlk<ALF_FILTER_9_FIX>;
  m_deriveClassificationLaplacian = deriveClassificationLaplacian;
  m_deriveClassificationLaplacianBig = deriveClassificationLaplacianBig;
  m_deriveVariance = deriveVariance;
  m_calcClass0 = calcClass0Var;
  m_calcClass1 = calcClass;
#else
  m_deriveClassificationBlk = deriveClassificationBlk;
#endif
  m_filterCcAlf = filterBlkCcAlf<CC_ALF>;
  m_filter5x5Blk = filterBlk<ALF_FILTER_5>;
  m_filter7x7Blk = filterBlk<ALF_FILTER_7>;
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  m_calcClass2 = calcClassNew;
#endif
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION
  m_textureClassMapping = textureClassMapping;
  m_calcAlfLumaCodingInfoBlk = calcAlfLumaCodingInfoBlk;
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
  m_gaussFilterBlk = gaussFilterBlk;
#endif
#if ENABLE_SIMD_OPT_ALF_CHOLESKY
  m_fastCholeskyDec = fastCholeskyDec;
#endif

#if JVET_AK0065_TALF
  m_setTAlfInput[1] = setBiInput;
  m_setTAlfInput[0] = setUniInput;
  m_groupSumTAlf = groupSumTAlf;
  m_filterBatchTAlf = filterBatchTAlf;
#endif

#if ENABLE_SIMD_OPT_ALF
#ifdef TARGET_SIMD_X86
  initAdaptiveLoopFilterX86();
#endif
#endif
}

bool AdaptiveLoopFilter::isCrossedByVirtualBoundaries( const CodingStructure& cs, const int xPos, const int yPos, const int width, const int height, bool& clipTop, bool& clipBottom, bool& clipLeft, bool& clipRight, int& numHorVirBndry, int& numVerVirBndry, int horVirBndryPos[], int verVirBndryPos[], int& rasterSliceAlfPad )
{
  clipTop = false; clipBottom = false; clipLeft = false; clipRight = false;
  numHorVirBndry = 0; numVerVirBndry = 0;
  const PPS*   pps = cs.pps;
  const PicHeader* picHeader = cs.picHeader;

  if( picHeader->getVirtualBoundariesPresentFlag() )
  {
    for( int i = 0; i < picHeader->getNumHorVirtualBoundaries(); i++ )
    {
      if( picHeader->getVirtualBoundariesPosY(i) == yPos )
      {
        clipTop = true;
      }
      else if( picHeader->getVirtualBoundariesPosY(i) == yPos + height )
      {
        clipBottom = true;
      }
      else if( yPos < picHeader->getVirtualBoundariesPosY(i) && picHeader->getVirtualBoundariesPosY(i) < yPos + height )
      {
        horVirBndryPos[numHorVirBndry++] = picHeader->getVirtualBoundariesPosY(i);
      }
    }
    for( int i = 0; i < picHeader->getNumVerVirtualBoundaries(); i++ )
    {
      if( picHeader->getVirtualBoundariesPosX(i) == xPos )
      {
        clipLeft = true;
      }
      else if( picHeader->getVirtualBoundariesPosX(i) == xPos + width )
      {
        clipRight = true;
      }
      else if( xPos < picHeader->getVirtualBoundariesPosX(i) && picHeader->getVirtualBoundariesPosX(i) < xPos + width )
      {
        verVirBndryPos[numVerVirBndry++] = picHeader->getVirtualBoundariesPosX(i);
      }
    }
  }

  const Slice& slice = *(cs.slice);
  int   ctuSize = slice.getSPS()->getCTUSize();
  const Position currCtuPos(xPos, yPos);
  const CodingUnit *currCtu   = cs.getCU(currCtuPos, ChannelType::LUMA);
  const SubPic& curSubPic = slice.getPPS()->getSubPicFromPos(currCtuPos);

  bool loopFilterAcrossSubPicEnabledFlag = curSubPic.getloopFilterAcrossEnabledFlag();
  //top
  if (yPos >= ctuSize && clipTop == false)
  {
    const Position prevCtuPos(xPos, yPos - ctuSize);
    const CodingUnit *prevCtu = cs.getCU(prevCtuPos, ChannelType::LUMA);
    if ((!pps->getLoopFilterAcrossSlicesEnabledFlag() && !CU::isSameSlice(*currCtu, *prevCtu)) ||
        (!pps->getLoopFilterAcrossTilesEnabledFlag()  && !CU::isSameTile(*currCtu,  *prevCtu))
      || (!loopFilterAcrossSubPicEnabledFlag && !CU::isSameSubPic(*currCtu, *prevCtu))
      )
    {
      clipTop = true;
    }
  }

  //bottom
  if (yPos + ctuSize < cs.pcv->lumaHeight && clipBottom == false)
  {
    const Position nextCtuPos(xPos, yPos + ctuSize);
    const CodingUnit *nextCtu = cs.getCU(nextCtuPos, ChannelType::LUMA);
    if ((!pps->getLoopFilterAcrossSlicesEnabledFlag() && !CU::isSameSlice(*currCtu, *nextCtu)) ||
        (!pps->getLoopFilterAcrossTilesEnabledFlag()  && !CU::isSameTile(*currCtu,  *nextCtu))
      || (!loopFilterAcrossSubPicEnabledFlag && !CU::isSameSubPic(*currCtu, *nextCtu))
      )
    {
      clipBottom = true;
    }
  }

  //left
  if (xPos >= ctuSize && clipLeft == false)
  {
    const Position prevCtuPos(xPos - ctuSize, yPos);
    const CodingUnit *prevCtu = cs.getCU(prevCtuPos, ChannelType::LUMA);
    if ((!pps->getLoopFilterAcrossSlicesEnabledFlag() && !CU::isSameSlice(*currCtu, *prevCtu)) ||
        (!pps->getLoopFilterAcrossTilesEnabledFlag()  && !CU::isSameTile(*currCtu,  *prevCtu))
      || (!loopFilterAcrossSubPicEnabledFlag && !CU::isSameSubPic(*currCtu, *prevCtu))
      )
    {
      clipLeft = true;
    }
  }

  //right
  if (xPos + ctuSize < cs.pcv->lumaWidth && clipRight == false)
  {
    const Position nextCtuPos(xPos + ctuSize, yPos);
    const CodingUnit *nextCtu = cs.getCU(nextCtuPos, ChannelType::LUMA);
    if ((!pps->getLoopFilterAcrossSlicesEnabledFlag() && !CU::isSameSlice(*currCtu, *nextCtu)) ||
        (!pps->getLoopFilterAcrossTilesEnabledFlag()  && !CU::isSameTile(*currCtu,  *nextCtu))
      || (!loopFilterAcrossSubPicEnabledFlag && !CU::isSameSubPic(*currCtu, *nextCtu))
      )
    {
      clipRight = true;
    }
  }

  rasterSliceAlfPad = 0;
  if ( !clipTop && !clipLeft )
  {
    //top-left CTU
    if ( xPos >= ctuSize && yPos >= ctuSize )
    {
      const Position prevCtuPos( xPos - ctuSize, yPos - ctuSize );
      const CodingUnit *prevCtu = cs.getCU(prevCtuPos, ChannelType::LUMA);
      if ( !pps->getLoopFilterAcrossSlicesEnabledFlag() && !CU::isSameSlice( *currCtu, *prevCtu ) )
      {
        rasterSliceAlfPad = 1;
      }
    }
  }

  if ( !clipBottom && !clipRight )
  {
    //bottom-right CTU
    if ( xPos + ctuSize < cs.pcv->lumaWidth && yPos + ctuSize < cs.pcv->lumaHeight )
    {
      const Position nextCtuPos( xPos + ctuSize, yPos + ctuSize );
      const CodingUnit *nextCtu = cs.getCU(nextCtuPos, ChannelType::LUMA);
      if ( !pps->getLoopFilterAcrossSlicesEnabledFlag() && !CU::isSameSlice( *currCtu, *nextCtu ) )
      {
        rasterSliceAlfPad += 2;
      }
    }
  }

  return numHorVirBndry > 0 || numVerVirBndry > 0 || clipTop || clipBottom || clipLeft || clipRight || rasterSliceAlfPad;
}

#if !JVET_AE0139_ALF_IMPROVED_FIXFILTER
const AlfCoeff AdaptiveLoopFilter::m_fixedFilterSetCoeff[ALF_FIXED_FILTER_NUM][MAX_NUM_ALF_LUMA_COEFF] = {
  { 0, 0, 2, -3, 1, -4, 1, 7, -1, 1, -1, 5, 0 },       { 0, 0, 0, 0, 0, -1, 0, 1, 0, 0, -1, 2, 0 },
  { 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0 },           { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, 1, 0 },
  { 2, 2, -7, -3, 0, -5, 13, 22, 12, -3, -3, 17, 0 },  { -1, 0, 6, -8, 1, -5, 1, 23, 0, 2, -5, 10, 0 },
  { 0, 0, -1, -1, 0, -1, 2, 1, 0, 0, -1, 4, 0 },       { 0, 0, 3, -11, 1, 0, -1, 35, 5, 2, -9, 9, 0 },
  { 0, 0, 8, -8, -2, -7, 4, 4, 2, 1, -1, 25, 0 },      { 0, 0, 1, -1, 0, -3, 1, 3, -1, 1, -1, 3, 0 },
  { 0, 0, 3, -3, 0, -6, 5, -1, 2, 1, -4, 21, 0 },      { -7, 1, 5, 4, -3, 5, 11, 13, 12, -8, 11, 12, 0 },
  { -5, -3, 6, -2, -3, 8, 14, 15, 2, -7, 11, 16, 0 },  { 2, -1, -6, -5, -2, -2, 20, 14, -4, 0, -3, 25, 0 },
  { 3, 1, -8, -4, 0, -8, 22, 5, -3, 2, -10, 29, 0 },   { 2, 1, -7, -1, 2, -11, 23, -5, 0, 2, -10, 29, 0 },
  { -6, -3, 8, 9, -4, 8, 9, 7, 14, -2, 8, 9, 0 },      { 2, 1, -4, -7, 0, -8, 17, 22, 1, -1, -4, 23, 0 },
  { 3, 0, -5, -7, 0, -7, 15, 18, -5, 0, -5, 27, 0 },   { 2, 0, 0, -7, 1, -10, 13, 13, -4, 2, -7, 24, 0 },
  { 3, 3, -13, 4, -2, -5, 9, 21, 25, -2, -3, 12, 0 },  { -5, -2, 7, -3, -7, 9, 8, 9, 16, -2, 15, 12, 0 },
  { 0, -1, 0, -7, -5, 4, 11, 11, 8, -6, 12, 21, 0 },   { 3, -2, -3, -8, -4, -1, 16, 15, -2, -3, 3, 26, 0 },
  { 2, 1, -5, -4, -1, -8, 16, 4, -2, 1, -7, 33, 0 },   { 2, 1, -4, -2, 1, -10, 17, -2, 0, 2, -11, 33, 0 },
  { 1, -2, 7, -15, -16, 10, 8, 8, 20, 11, 14, 11, 0 }, { 2, 2, 3, -13, -13, 4, 8, 12, 2, -3, 16, 24, 0 },
  { 1, 4, 0, -7, -8, -4, 9, 9, -2, -2, 8, 29, 0 },     { 1, 1, 2, -4, -1, -6, 6, 3, -1, -1, -3, 30, 0 },
  { -7, 3, 2, 10, -2, 3, 7, 11, 19, -7, 8, 10, 0 },    { 0, -2, -5, -3, -2, 4, 20, 15, -1, -3, -1, 22, 0 },
  { 3, -1, -8, -4, -1, -4, 22, 8, -4, 2, -8, 28, 0 },  { 0, 3, -14, 3, 0, 1, 19, 17, 8, -3, -7, 20, 0 },
  { 0, 2, -1, -8, 3, -6, 5, 21, 1, 1, -9, 13, 0 },     { -4, -2, 8, 20, -2, 2, 3, 5, 21, 4, 6, 1, 0 },
  { 2, -2, -3, -9, -4, 2, 14, 16, 3, -6, 8, 24, 0 },   { 2, 1, 5, -16, -7, 2, 3, 11, 15, -3, 11, 22, 0 },
  { 1, 2, 3, -11, -2, -5, 4, 8, 9, -3, -2, 26, 0 },    { 0, -1, 10, -9, -1, -8, 2, 3, 4, 0, 0, 29, 0 },
  { 1, 2, 0, -5, 1, -9, 9, 3, 0, 1, -7, 20, 0 },       { -2, 8, -6, -4, 3, -9, -8, 45, 14, 2, -13, 7, 0 },
  { 1, -1, 16, -19, -8, -4, -3, 2, 19, 0, 4, 30, 0 },  { 1, 1, -3, 0, 2, -11, 15, -5, 1, 2, -9, 24, 0 },
  { 0, 1, -2, 0, 1, -4, 4, 0, 0, 1, -4, 7, 0 },        { 0, 1, 2, -5, 1, -6, 4, 10, -2, 1, -4, 10, 0 },
  { 3, 0, -3, -6, -2, -6, 14, 8, -1, -1, -3, 31, 0 },  { 0, 1, 0, -2, 1, -6, 5, 1, 0, 1, -5, 13, 0 },
  { 3, 1, 9, -19, -21, 9, 7, 6, 13, 5, 15, 21, 0 },    { 2, 4, 3, -12, -13, 1, 7, 8, 3, 0, 12, 26, 0 },
  { 3, 1, -8, -2, 0, -6, 18, 2, -2, 3, -10, 23, 0 },   { 1, 1, -4, -1, 1, -5, 8, 1, -1, 2, -5, 10, 0 },
  { 0, 1, -1, 0, 0, -2, 2, 0, 0, 1, -2, 3, 0 },        { 1, 1, -2, -7, 1, -7, 14, 18, 0, 0, -7, 21, 0 },
  { 0, 1, 0, -2, 0, -7, 8, 1, -2, 0, -3, 24, 0 },      { 0, 1, 1, -2, 2, -10, 10, 0, -2, 1, -7, 23, 0 },
  { 0, 2, 2, -11, 2, -4, -3, 39, 7, 1, -10, 9, 0 },    { 1, 0, 13, -16, -5, -6, -1, 8, 6, 0, 6, 29, 0 },
  { 1, 3, 1, -6, -4, -7, 9, 6, -3, -2, 3, 33, 0 },     { 4, 0, -17, -1, -1, 5, 26, 8, -2, 3, -15, 30, 0 },
  { 0, 1, -2, 0, 2, -8, 12, -6, 1, 1, -6, 16, 0 },     { 0, 0, 0, -1, 1, -4, 4, 0, 0, 0, -3, 11, 0 },
  { 0, 1, 2, -8, 2, -6, 5, 15, 0, 2, -7, 9, 0 },       { 1, -1, 12, -15, -7, -2, 3, 6, 6, -1, 7, 30, 0 },
};

// clang-format off
const int AdaptiveLoopFilter::m_classToFilterMapping[ALF_NUM_FIXED_FILTER_SETS][MAX_NUM_ALF_CLASSES] =
{
  {  8,   2,   2,   2,   3,   4,  53,   9,   9,  52,   4,   4,   5,   9,   2,   8,  10,   9,   1,   3,  39,  39,  10,   9,  52 },
  { 11,  12,  13,  14,  15,  30,  11,  17,  18,  19,  16,  20,  20,   4,  53,  21,  22,  23,  14,  25,  26,  26,  27,  28,  10 },
  { 16,  12,  31,  32,  14,  16,  30,  33,  53,  34,  35,  16,  20,   4,   7,  16,  21,  36,  18,  19,  21,  26,  37,  38,  39 },
  { 35,  11,  13,  14,  43,  35,  16,   4,  34,  62,  35,  35,  30,  56,   7,  35,  21,  38,  24,  40,  16,  21,  48,  57,  39 },
  { 11,  31,  32,  43,  44,  16,   4,  17,  34,  45,  30,  20,  20,   7,   5,  21,  22,  46,  40,  47,  26,  48,  63,  58,  10 },
  { 12,  13,  50,  51,  52,  11,  17,  53,  45,   9,  30,   4,  53,  19,   0,  22,  23,  25,  43,  44,  37,  27,  28,  10,  55 },
  { 30,  33,  62,  51,  44,  20,  41,  56,  34,  45,  20,  41,  41,  56,   5,  30,  56,  38,  40,  47,  11,  37,  42,  57,   8 },
  { 35,  11,  23,  32,  14,  35,  20,   4,  17,  18,  21,  20,  20,  20,   4,  16,  21,  36,  46,  25,  41,  26,  48,  49,  58 },
  { 12,  31,  59,  59,   3,  33,  33,  59,  59,  52,   4,  33,  17,  59,  55,  22,  36,  59,  59,  60,  22,  36,  59,  25,  55 },
  { 31,  25,  15,  60,  60,  22,  17,  19,  55,  55,  20,  20,  53,  19,  55,  22,  46,  25,  43,  60,  37,  28,  10,  55,  52 },
  { 12,  31,  32,  50,  51,  11,  33,  53,  19,  45,  16,   4,   4,  53,   5,  22,  36,  18,  25,  43,  26,  27,  27,  28,  10 },
  {  5,   2,  44,  52,   3,   4,  53,  45,   9,   3,   4,  56,   5,   0,   2,   5,  10,  47,  52,   3,  63,  39,  10,   9,  52 },
  { 12,  34,  44,  44,   3,  56,  56,  62,  45,   9,  56,  56,   7,   5,   0,  22,  38,  40,  47,  52,  48,  57,  39,  10,   9 },
  { 35,  11,  23,  14,  51,  35,  20,  41,  56,  62,  16,  20,  41,  56,   7,  16,  21,  38,  24,  40,  26,  26,  42,  57,  39 },
  { 33,  34,  51,  51,  52,  41,  41,  34,  62,   0,  41,  41,  56,   7,   5,  56,  38,  38,  40,  44,  37,  42,  57,  39,  10 },
  { 16,  31,  32,  15,  60,  30,   4,  17,  19,  25,  22,  20,   4,  53,  19,  21,  22,  46,  25,  55,  26,  48,  63,  58,  55 },
};
#endif
// clang-format on

void AdaptiveLoopFilter::applyCcAlfFilter(CodingStructure& cs, ComponentID compID, const PelBuf& dstBuf,
                                          const PelUnitBuf& recYuvExt, uint8_t* filterControl,
                                          const AlfCoeff filterSet[MAX_NUM_CC_ALF_FILTERS][MAX_NUM_CC_ALF_CHROMA_COEFF],
                                          const int      selectedFilterIdx
#if JVET_AH0057_CCALF_COEFF_PRECISION
                                        , const int coeffPrec
#endif
                                          )
{
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
  PelUnitBuf recBeforeDbfYuv = m_tempBufBeforeDb.getBuf( cs.area );
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
  PelUnitBuf resiYuv = m_tempBufResi.getBuf( cs.area );
#endif
  bool clipTop = false, clipBottom = false, clipLeft = false, clipRight = false;
  int  numHorVirBndry = 0, numVerVirBndry = 0;
  int  horVirBndryPos[] = { 0, 0, 0 };
  int  verVirBndryPos[] = { 0, 0, 0 };

  for( int yPos = 0; yPos < m_picHeight; yPos += m_maxCUHeight )
  {
    for( int xPos = 0; xPos < m_picWidth; xPos += m_maxCUWidth )
    {
      int filterIdx =
        (filterControl == nullptr)
          ? selectedFilterIdx
          : filterControl[(yPos >> cs.pcv->maxCUHeightLog2) * cs.pcv->widthInCtus + (xPos >> cs.pcv->maxCUWidthLog2)];
      bool skipFiltering = (filterControl != nullptr && filterIdx == 0) ? true : false;
      if (!skipFiltering)
      {
        if (filterControl != nullptr)
        {
          filterIdx--;
        }

        const int16_t *filterCoeff = filterSet[filterIdx];

        const int width        = (xPos + m_maxCUWidth > m_picWidth) ? (m_picWidth - xPos) : m_maxCUWidth;
        const int height       = (yPos + m_maxCUHeight > m_picHeight) ? (m_picHeight - yPos) : m_maxCUHeight;
        const int chromaScaleX = getComponentScaleX(compID, m_chromaFormat);
        const int chromaScaleY = getComponentScaleY(compID, m_chromaFormat);

        int rasterSliceAlfPad = 0;
        if (isCrossedByVirtualBoundaries(cs, xPos, yPos, width, height, clipTop, clipBottom, clipLeft, clipRight,
                                         numHorVirBndry, numVerVirBndry, horVirBndryPos, verVirBndryPos,
                                         rasterSliceAlfPad))
        {
          int yStart = yPos;
          for (int i = 0; i <= numHorVirBndry; i++)
          {
            const int  yEnd   = i == numHorVirBndry ? yPos + height : horVirBndryPos[i];
            const int  h      = yEnd - yStart;
            const bool clipT  = (i == 0 && clipTop) || (i > 0) || (yStart == 0);
            const bool clipB  = (i == numHorVirBndry && clipBottom) || (i < numHorVirBndry) || (yEnd == m_picHeight);
            int        xStart = xPos;
            for (int j = 0; j <= numVerVirBndry; j++)
            {
              const int  xEnd  = j == numVerVirBndry ? xPos + width : verVirBndryPos[j];
              const int  w     = xEnd - xStart;
              const bool clipL = (j == 0 && clipLeft) || (j > 0) || (xStart == 0);
              const bool clipR = (j == numVerVirBndry && clipRight) || (j < numVerVirBndry) || (xEnd == m_picWidth);
              const int  wBuf  = w + (clipL ? 0 : MAX_ALF_PADDING_SIZE) + (clipR ? 0 : MAX_ALF_PADDING_SIZE);
              const int  hBuf  = h + (clipT ? 0 : MAX_ALF_PADDING_SIZE) + (clipB ? 0 : MAX_ALF_PADDING_SIZE);
              PelUnitBuf buf   = m_tempBuf2.subBuf(UnitArea(cs.area.chromaFormat, Area(0, 0, wBuf, hBuf)));
              buf.copyFrom(recYuvExt.subBuf(
                UnitArea(cs.area.chromaFormat, Area(xStart - (clipL ? 0 : MAX_ALF_PADDING_SIZE),
                                                    yStart - (clipT ? 0 : MAX_ALF_PADDING_SIZE), wBuf, hBuf))));
              // pad top-left unavailable samples for raster slice
              if (xStart == xPos && yStart == yPos && (rasterSliceAlfPad & 1))
              {
                buf.padBorderPel(MAX_ALF_PADDING_SIZE, 1);
              }

              // pad bottom-right unavailable samples for raster slice
              if (xEnd == xPos + width && yEnd == yPos + height && (rasterSliceAlfPad & 2))
              {
                buf.padBorderPel(MAX_ALF_PADDING_SIZE, 2);
              }
#if JVET_AA0095_ALF_MIRRORED_PADDING
              buf.mirrorBorderPel(MAX_ALF_PADDING_SIZE);
#else
              buf.extendBorderPel(MAX_ALF_PADDING_SIZE);
#endif
              buf = buf.subBuf(UnitArea(
                cs.area.chromaFormat, Area(clipL ? 0 : MAX_ALF_PADDING_SIZE, clipT ? 0 : MAX_ALF_PADDING_SIZE, w, h)));
              const Area blkSrc(0, 0, w, h);

#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
              PaddingInfo pDbf( true, xStart, xPos, xEnd, yStart, yPos, yEnd, wBuf, hBuf, rasterSliceAlfPad, width, height, clipL, clipR, clipT, clipB );
              PelUnitBuf bufDbf = padSubBuf(cs, m_tempBufBeforeDb, m_tempBufBeforeDb2, m_chromaFormat, pDbf, false);
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
              PaddingInfo pResi( true, xStart, xPos, xEnd, yStart, yPos, yEnd, wBuf, hBuf, rasterSliceAlfPad, width, height, clipL, clipR, clipT, clipB );
              PelUnitBuf bufResi = padSubBuf(cs, m_tempBufResi, m_tempBufResi2, ChromaFormat::_400, pResi, false);
#endif

              const Area blkDst(xStart >> chromaScaleX, yStart >> chromaScaleY, w >> chromaScaleX, h >> chromaScaleY);
              m_filterCcAlf(dstBuf, buf, blkDst, blkSrc, compID, filterCoeff, m_clpRngs, cs
#if !ALF_IMPROVEMENT
                , m_alfVBLumaCTUHeight, m_alfVBLumaPos
#endif
#if JVET_AH0057_CCALF_COEFF_PRECISION
                , coeffPrec
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
                , bufDbf
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
                , bufResi
#endif
              );
#if GREEN_METADATA_SEI_ENABLED
              cs.m_featureCounter.ccalf++;
#endif
              xStart = xEnd;
            }

            yStart = yEnd;
          }
        }
        else
        {
          const UnitArea area(m_chromaFormat, Area(xPos, yPos, width, height));

          Area blkDst(xPos >> chromaScaleX, yPos >> chromaScaleY, width >> chromaScaleX, height >> chromaScaleY);
          Area blkSrc(xPos, yPos, width, height);

          m_filterCcAlf(dstBuf, recYuvExt, blkDst, blkSrc, compID, filterCoeff, m_clpRngs, cs
#if !ALF_IMPROVEMENT
            , m_alfVBLumaCTUHeight, m_alfVBLumaPos
#endif
#if JVET_AH0057_CCALF_COEFF_PRECISION
            , coeffPrec
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
            , recBeforeDbfYuv
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
            , resiYuv
#endif
          );
#if GREEN_METADATA_SEI_ENABLED
          cs.m_featureCounter.ccalf++;
#endif
        }
      }
    }
  }
}

void AdaptiveLoopFilter::ALFProcess(CodingStructure& cs)
{

  // set clipping range
  m_clpRngs = cs.slice->getClpRngs();

  // set CTU enable flags
  for( int compIdx = 0; compIdx < MAX_NUM_COMPONENT; compIdx++ )
  {
    m_modes[compIdx] = cs.picture->getAlfModes(compIdx);
  }
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
  for (int compIdx = 1; compIdx < MAX_NUM_COMPONENT; compIdx++)
  {
    ComponentID compID = (ComponentID)compIdx;
    if (cs.slice->getAlfEnabledFlag(compID) && cs.slice->getAlfReuseFlag(compID))
    {
      int apsIdxChroma = cs.slice->getAlfApsIdChroma();
      memcpy(m_modes[compID], g_pictureControlInfo[apsIdxChroma].bufAlfMode[compID].data(), sizeof(AlfMode) * m_numCTUsInPic);
    }

    if (cs.slice->m_ccAlfFilterParam.ccAlfFilterEnabled[compIdx - 1] && cs.slice->getCcalfReuseFlag(compID))
    {
      int apsIdxCcalf = compID == COMPONENT_Cb ? cs.slice->getCcAlfCbApsId() : cs.slice->getCcAlfCrApsId();
      memcpy(m_ccAlfFilterControl[compIdx - 1], g_pictureControlInfo[apsIdxCcalf].bufCcalfFilter[compIdx].data(), sizeof(uint8_t) * m_numCTUsInPic);
    }
  }
#endif
  AlfMode *lumaModes    = nullptr;
  uint32_t lastSliceIdx = 0xFFFFFFFF;

  PelUnitBuf recYuv = cs.getRecoBuf();
  m_tempBuf.copyFrom( recYuv );
  PelUnitBuf tmpYuv = m_tempBuf.getBuf( cs.area );
#if JVET_X0071_LONGER_CCALF
#if JVET_AA0095_ALF_MIRRORED_PADDING
  tmpYuv.mirrorBorderPel( MAX_ALF_PADDING_SIZE );
#else
  tmpYuv.extendBorderPel( MAX_ALF_PADDING_SIZE );
#endif
#else
#if JVET_AA0095_ALF_MIRRORED_PADDING
  tmpYuv.mirrorBorderPel( MAX_ALF_FILTER_LENGTH >> 1 );
#else
  tmpYuv.extendBorderPel( MAX_ALF_FILTER_LENGTH >> 1 );
#endif
#endif
#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF
  PelUnitBuf tmpYuvBeforeDb = m_tempBufBeforeDb.getBuf(cs.area);
#if JVET_AA0095_ALF_MIRRORED_PADDING
  tmpYuvBeforeDb.mirrorBorderPel(NUM_DB_PAD);
#else
  tmpYuvBeforeDb.extendBorderPel(NUM_DB_PAD);
#endif
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  memset(m_ctuPadFlag, 0, sizeof(uint8_t) * m_numCTUsInPic);
#endif
#if JVET_AD0222_ALF_RESI_CLASS || JVET_AF0197_CCALF_LUMA_RESI_INPUT || JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
  PelUnitBuf tmpYuvResi = m_tempBufResi.getBuf(UnitArea(ChromaFormat::_400, cs.area.blocks[COMPONENT_Y]));
#if JVET_AA0095_ALF_MIRRORED_PADDING
  tmpYuvResi.mirrorBorderPel(MAX_ALF_FILTER_LENGTH >> 1);
#else
  tmpYuvResi.extendBorderPel(MAX_ALF_FILTER_LENGTH >> 1);
#endif
#endif
#if JVET_AI0084_ALF_RESIDUALS_SCALING
  setAlfScaleMode(cs.sps->getAlfScaleMode());
  resetAlfScalePrev(*cs.slice);
  getAlfScalePrev(cs, *cs.slice);
#endif
  const PreCalcValues& pcv = *cs.pcv;

  int ctuIdx = 0;
  bool clipTop = false, clipBottom = false, clipLeft = false, clipRight = false;
  int numHorVirBndry = 0, numVerVirBndry = 0;
  int horVirBndryPos[] = { 0, 0, 0 };
  int verVirBndryPos[] = { 0, 0, 0 };

  for( int yPos = 0; yPos < pcv.lumaHeight; yPos += pcv.maxCUHeight )
  {
    for( int xPos = 0; xPos < pcv.lumaWidth; xPos += pcv.maxCUWidth )
    {
      // get first CU in CTU
      const CodingUnit *cu = cs.getCU(Position(xPos, yPos), ChannelType::LUMA);

      // skip this CTU if ALF is disabled
      if (!cu->slice->getAlfEnabledFlag(COMPONENT_Y) && !cu->slice->getAlfEnabledFlag(COMPONENT_Cb) && !cu->slice->getAlfEnabledFlag(COMPONENT_Cr))
      {
        ctuIdx++;
        continue;
      }

      // reload ALF APS each time the slice changes during raster scan filtering
      if (ctuIdx == 0 || lastSliceIdx != cu->slice->getSliceID() || lumaModes == nullptr)
      {
        cs.slice = cu->slice;
        reconstructCoeffAPSs(cs, true, cu->slice->getAlfEnabledFlag(COMPONENT_Cb) || cu->slice->getAlfEnabledFlag(COMPONENT_Cr), false);
        lumaModes          = cu->slice->getPic()->getAlfModes(COMPONENT_Y);
        m_ccAlfFilterParam = cu->slice->m_ccAlfFilterParam;
      }
      lastSliceIdx = cu->slice->getSliceID();

      const int width = ( xPos + pcv.maxCUWidth > pcv.lumaWidth ) ? ( pcv.lumaWidth - xPos ) : pcv.maxCUWidth;
      const int height = ( yPos + pcv.maxCUHeight > pcv.lumaHeight ) ? ( pcv.lumaHeight - yPos ) : pcv.maxCUHeight;
      bool      ctuEnableFlag = m_modes[COMPONENT_Y][ctuIdx] != AlfMode::OFF;
      for( int compIdx = 1; compIdx < MAX_NUM_COMPONENT; compIdx++ )
      {
        ctuEnableFlag |= m_modes[compIdx][ctuIdx] != AlfMode::OFF;
        if (cu->slice->m_ccAlfFilterParam.ccAlfFilterEnabled[compIdx - 1])
        {
          ctuEnableFlag |= m_ccAlfFilterControl[compIdx - 1][ctuIdx] > 0;
        }
      }
      int rasterSliceAlfPad = 0;
      if( ctuEnableFlag && isCrossedByVirtualBoundaries( cs, xPos, yPos, width, height, clipTop, clipBottom, clipLeft, clipRight, numHorVirBndry, numVerVirBndry, horVirBndryPos, verVirBndryPos, rasterSliceAlfPad ) )
      {
        int yStart = yPos;
        for( int i = 0; i <= numHorVirBndry; i++ )
        {
          const int yEnd = i == numHorVirBndry ? yPos + height : horVirBndryPos[i];
          const int h = yEnd - yStart;
          const bool clipT = ( i == 0 && clipTop ) || ( i > 0 ) || ( yStart == 0 );
          const bool clipB = ( i == numHorVirBndry && clipBottom ) || ( i < numHorVirBndry ) || ( yEnd == pcv.lumaHeight );
          int xStart = xPos;
          for( int j = 0; j <= numVerVirBndry; j++ )
          {
            const int xEnd = j == numVerVirBndry ? xPos + width : verVirBndryPos[j];
            const int w = xEnd - xStart;
            const bool clipL = ( j == 0 && clipLeft ) || ( j > 0 ) || ( xStart == 0 );
            const bool clipR = ( j == numVerVirBndry && clipRight ) || ( j < numVerVirBndry ) || ( xEnd == pcv.lumaWidth );
            const int wBuf = w + (clipL ? 0 : MAX_ALF_PADDING_SIZE) + (clipR ? 0 : MAX_ALF_PADDING_SIZE);
            const int hBuf = h + (clipT ? 0 : MAX_ALF_PADDING_SIZE) + (clipB ? 0 : MAX_ALF_PADDING_SIZE);
            PelUnitBuf buf = m_tempBuf2.subBuf( UnitArea( cs.area.chromaFormat, Area( 0, 0, wBuf, hBuf ) ) );
            buf.copyFrom( tmpYuv.subBuf( UnitArea( cs.area.chromaFormat, Area( xStart - (clipL ? 0 : MAX_ALF_PADDING_SIZE), yStart - (clipT ? 0 : MAX_ALF_PADDING_SIZE), wBuf, hBuf ) ) ) );
            // pad top-left unavailable samples for raster slice
            if ( xStart == xPos && yStart == yPos && ( rasterSliceAlfPad & 1 ) )
            {
              buf.padBorderPel( MAX_ALF_PADDING_SIZE, 1 );
            }

            // pad bottom-right unavailable samples for raster slice
            if ( xEnd == xPos + width && yEnd == yPos + height && ( rasterSliceAlfPad & 2 ) )
            {
              buf.padBorderPel( MAX_ALF_PADDING_SIZE, 2 );
            }
#if JVET_AA0095_ALF_MIRRORED_PADDING
            buf.mirrorBorderPel( MAX_ALF_PADDING_SIZE );
#else
            buf.extendBorderPel( MAX_ALF_PADDING_SIZE );
#endif
            buf = buf.subBuf( UnitArea ( cs.area.chromaFormat, Area( clipL ? 0 : MAX_ALF_PADDING_SIZE, clipT ? 0 : MAX_ALF_PADDING_SIZE, w, h ) ) );

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
            PaddingInfo p( true, xStart, xPos, xEnd, yStart, yPos, yEnd, wBuf, hBuf, rasterSliceAlfPad, width, height, clipL, clipR, clipT, clipB ); 
#endif
            if (m_modes[COMPONENT_Y][ctuIdx] != AlfMode::OFF)
            {
              const Area blkSrc( 0, 0, w, h );
              const Area blkDst( xStart, yStart, w, h );
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER     
              alfReconLuma(cs, m_modes[COMPONENT_Y][ctuIdx], blkSrc, blkDst, buf, p, true);
#else
              deriveClassification( m_classifier, buf.get(COMPONENT_Y), blkDst, blkSrc );
              const AlfMode m     = lumaModes[ctuIdx];
              const AlfCoeff* coeff = getCoeffVals(m);
              const Pel*    clip  = getClipVals(m);
#if GREEN_METADATA_SEI_ENABLED
              cs.m_featureCounter.alfLumaType7+= (width * height / 16) ;
              cs.m_featureCounter.alfLumaPels += (width * height);
#endif
              m_filter7x7Blk(m_classifier, recYuv, buf, blkDst, blkSrc, COMPONENT_Y, coeff, clip, m_clpRngs.comp[COMPONENT_Y], cs
#if JVET_AI0084_ALF_RESIDUALS_SCALING
                , isAlfLumaFixed(m) == false && cs.sps->getAlfScaleMode()
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
                , getCoeffPrecision(m)
#endif
#if !ALF_IMPROVEMENT
                , m_alfVBLumaCTUHeight, m_alfVBLumaPos
#endif
              );
#if JVET_AI0084_ALF_RESIDUALS_SCALING
              if (isAlfLumaFixed(m) == false && cs.sps->getAlfScaleMode())
              {
                ScaleAlf& curScaleAlfParam = cs.slice->getAlfScale(m - AlfMode::LUMA0, 0);

                if (!curScaleAlfParam.initMinMaxDone)
                {
                  curScaleAlfParam.setMinMax(0, (1 << curScaleAlfParam.bitDepth) - 1);
                  curScaleAlfParam.setGroupSize(curScaleAlfParam.groupShift);
                  curScaleAlfParam.fillIdxCorr();
                }

                alfAddCorrect(m_classifier, recYuv, buf, blkDst, curScaleAlfParam.idxCorr.data());
              }
#endif
#endif
            }
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
            bool padDone = false;
#endif
            for( int compIdx = 1; compIdx < MAX_NUM_COMPONENT; compIdx++ )
            {
              ComponentID compID = ComponentID( compIdx );
              const int chromaScaleX = getComponentScaleX( compID, tmpYuv.chromaFormat );
              const int chromaScaleY = getComponentScaleY( compID, tmpYuv.chromaFormat );

              if (m_modes[compIdx][ctuIdx] != AlfMode::OFF)
              {
                const Area blkSrc( 0, 0, w >> chromaScaleX, h >> chromaScaleY );
                const Area blkDst( xStart >> chromaScaleX, yStart >> chromaScaleY, w >> chromaScaleX, h >> chromaScaleY );
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
                alfReconChroma(cs, compID, m_modes[compIdx][ctuIdx], blkSrc, blkDst, buf, p, padDone, true);
#else
                const int  altNum = m_modes[compIdx][ctuIdx] - AlfMode::CHROMA0;
                m_filter5x5Blk(m_classifier, recYuv, buf, blkDst, blkSrc, compID, m_chromaCoeffFinal[altNum],
                               m_chromaClipValsFinal[altNum], m_clpRngs.comp[compIdx], cs
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
                  , COEFF_SCALE_BITS
#endif
#if !ALF_IMPROVEMENT
                  , m_alfVBChmaCTUHeight, m_alfVBChmaPos
#endif
#if JVET_AI0084_ALF_RESIDUALS_SCALING
                  , false
#endif
                );
#if GREEN_METADATA_SEI_ENABLED
                cs.m_featureCounter.alfChromaType5+= ((width >> chromaScaleX) * (height >> chromaScaleY) / 16) ;
                cs.m_featureCounter.alfChromaPels += ((width >> chromaScaleX) * (height >> chromaScaleY)) ;
#endif
#endif
              }
              if (cu->slice->m_ccAlfFilterParam.ccAlfFilterEnabled[compIdx - 1])
              {
                const int filterIdx = m_ccAlfFilterControl[compIdx - 1][ctuIdx];

                if (filterIdx != 0)
                {
                  const Area blkSrc(0, 0, w, h);
                  Area blkDst(xStart >> chromaScaleX, yStart >> chromaScaleY, w >> chromaScaleX, h >> chromaScaleY);
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
                  PelUnitBuf bufDbf = padSubBuf(cs, m_tempBufBeforeDb, m_tempBufBeforeDb2, m_chromaFormat, p, false);
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
                  PelUnitBuf bufResi = padSubBuf(cs, m_tempBufResi, m_tempBufResi2, ChromaFormat::_400, p, false);
#endif

                  const AlfCoeff* filterCoeff = m_ccAlfFilterParam.ccAlfCoeff[compIdx - 1][filterIdx - 1];
#if GREEN_METADATA_SEI_ENABLED
                  cs.m_featureCounter.alfLumaType7+= (width * height / 16) ;
                  cs.m_featureCounter.alfLumaPels += (width * height);
#endif
                  m_filterCcAlf(recYuv.get(compID), buf, blkDst, blkSrc, compID, filterCoeff, m_clpRngs, cs
#if !ALF_IMPROVEMENT
                    , m_alfVBLumaCTUHeight, m_alfVBLumaPos
#endif
#if JVET_AH0057_CCALF_COEFF_PRECISION
                    , m_ccAlfFilterParam.ccAlfCoeffPrec[compIdx - 1]
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
                    , bufDbf
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
                    , bufResi
#endif
                  );
                }
              }
            }

            xStart = xEnd;
          }

          yStart = yEnd;
        }
      }
      else
      {
        const UnitArea area( cs.area.chromaFormat, Area( xPos, yPos, width, height ) );
        if (m_modes[COMPONENT_Y][ctuIdx] != AlfMode::OFF)
        {
          Area blk( xPos, yPos, width, height );
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER     
          alfReconLuma(cs, m_modes[COMPONENT_Y][ctuIdx], blk, blk, m_tempBuf, PaddingInfo(), true);
#else
          deriveClassification( m_classifier, tmpYuv.get( COMPONENT_Y ), blk, blk );
          const AlfMode m     = lumaModes[ctuIdx];
          const AlfCoeff* coeff = getCoeffVals(m);
          const Pel*    clip  = getClipVals(m);
#if GREEN_METADATA_SEI_ENABLED
          cs.m_featureCounter.alfLumaType7+= (width * height / 16) ;
          cs.m_featureCounter.alfLumaPels += (width * height);
#endif
          m_filter7x7Blk(m_classifier, recYuv, tmpYuv, blk, blk, COMPONENT_Y, coeff, clip, m_clpRngs.comp[COMPONENT_Y], cs
#if JVET_AI0084_ALF_RESIDUALS_SCALING
            , isAlfLumaFixed(m) == false && cs.sps->getAlfScaleMode()
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
            , getCoeffPrecision(m)
#endif
#if !ALF_IMPROVEMENT
            , m_alfVBLumaCTUHeight, m_alfVBLumaPos
#endif
#if JVET_AI0084_ALF_RESIDUALS_SCALING

#endif
          );
#if JVET_AI0084_ALF_RESIDUALS_SCALING
          if (isAlfLumaFixed(m) == false && cs.sps->getAlfScaleMode())
          {
            ScaleAlf& curScaleAlfParam = cs.slice->getAlfScale(m - AlfMode::LUMA0, 0);

            if (!curScaleAlfParam.initMinMaxDone)
            {
              curScaleAlfParam.setMinMax(0, (1 << curScaleAlfParam.bitDepth) - 1);
              curScaleAlfParam.setGroupSize(curScaleAlfParam.groupShift);
              curScaleAlfParam.fillIdxCorr();
            }

            alfAddCorrect(m_classifier, recYuv, tmpYuv, blk, curScaleAlfParam.idxCorr.data());
          }
#endif
#endif
        }
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
        bool padDone = false;
#endif
        for( int compIdx = 1; compIdx < MAX_NUM_COMPONENT; compIdx++ )
        {
          ComponentID compID = ComponentID( compIdx );
          const int chromaScaleX = getComponentScaleX( compID, tmpYuv.chromaFormat );
          const int chromaScaleY = getComponentScaleY( compID, tmpYuv.chromaFormat );

          if (m_modes[compIdx][ctuIdx] != AlfMode::OFF)
          {
            Area    blk(xPos >> chromaScaleX, yPos >> chromaScaleY, width >> chromaScaleX, height >> chromaScaleY);
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
            alfReconChroma(cs, compID, m_modes[compIdx][ctuIdx], blk, blk, m_tempBuf, PaddingInfo(), padDone, true);
#else
            const int altNum = m_modes[compIdx][ctuIdx] - AlfMode::CHROMA0;
#if GREEN_METADATA_SEI_ENABLED
            cs.m_featureCounter.alfChromaType5+= ((width >> chromaScaleX) * (height >> chromaScaleY) / 16) ;
            cs.m_featureCounter.alfChromaPels += ((width >> chromaScaleX) * (height >> chromaScaleY)) ;
#endif
            m_filter5x5Blk(m_classifier, recYuv, tmpYuv, blk, blk, compID, m_chromaCoeffFinal[altNum], m_chromaClipValsFinal[altNum], m_clpRngs.comp[compIdx], cs
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
              , COEFF_SCALE_BITS
#endif
#if JVET_AI0084_ALF_RESIDUALS_SCALING
              , false
#endif
#if !ALF_IMPROVEMENT
              , m_alfVBChmaCTUHeight, m_alfVBChmaPos
#endif
            );
#endif
          }
          if (cu->slice->m_ccAlfFilterParam.ccAlfFilterEnabled[compIdx - 1])
          {
            const int filterIdx = m_ccAlfFilterControl[compIdx - 1][ctuIdx];

            if (filterIdx != 0)
            {
              Area blkDst(xPos >> chromaScaleX, yPos >> chromaScaleY, width >> chromaScaleX, height >> chromaScaleY);
              Area blkSrc(xPos, yPos, width, height);

              const int16_t *filterCoeff = m_ccAlfFilterParam.ccAlfCoeff[compIdx - 1][filterIdx - 1];
#if GREEN_METADATA_SEI_ENABLED
              cs.m_featureCounter.ccalf++;
#endif
              m_filterCcAlf(recYuv.get(compID), tmpYuv, blkDst, blkSrc, compID, filterCoeff, m_clpRngs, cs
#if !ALF_IMPROVEMENT
                , m_alfVBLumaCTUHeight, m_alfVBLumaPos
#endif
#if JVET_AH0057_CCALF_COEFF_PRECISION
                , m_ccAlfFilterParam.ccAlfCoeffPrec[compIdx - 1]
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
                , tmpYuvBeforeDb
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
                , tmpYuvResi
#endif
              );
            }
          }
        }
      }
      ctuIdx++;
    }
  }

#if JVET_AI0084_ALF_RESIDUALS_SCALING
  if ( cs.slice->getAlfResidualScaleEnabledFlag() )
  {
    storeAlfScalePrev( cs, *cs.slice );
  }
  if ( cs.slice->getAlfScaleChroma(COMPONENT_Cb) || cs.slice->getAlfScaleChroma(COMPONENT_Cr) )
  {
    alfAddCorrectChroma( cs, tmpYuv);
  }
#endif
#if JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU
  for (int compIdx = 1; compIdx < MAX_NUM_COMPONENT; compIdx++)
  {
    ComponentID compID = (ComponentID)compIdx;
    if (cs.slice->getAlfEnabledFlag(compID) && !cs.slice->getAlfReuseFlag(compID))
    {
      int apsIdxChroma = cs.slice->getAlfApsIdChroma();
      {
        memcpy(g_pictureControlInfo[apsIdxChroma].bufAlfMode[compID].data(), m_modes[compID], sizeof(AlfMode) * m_numCTUsInPic);        
        g_pictureControlInfo[apsIdxChroma].alfTemporalLayer[compID] = cs.slice->getTLayer();
      }
    }

    if (cs.slice->m_ccAlfFilterParam.ccAlfFilterEnabled[compIdx - 1] && !cs.slice->getCcalfReuseFlag(compID))
    {
      int apsIdxCcalf = compID == COMPONENT_Cb ? cs.slice->getCcAlfCbApsId() : cs.slice->getCcAlfCrApsId();
      {
        memcpy(g_pictureControlInfo[apsIdxCcalf].bufCcalfFilter[compIdx].data(), m_ccAlfFilterControl[compIdx - 1], sizeof(uint8_t) * m_numCTUsInPic);
        g_pictureControlInfo[apsIdxCcalf].ccalfTemporalLayer[compID] = cs.slice->getTLayer();
      }
    }
  }
#endif
}

void AdaptiveLoopFilter::reconstructCoeffAPSs(CodingStructure& cs, bool luma, bool chroma, bool isRdo)
{
  //luma
  APS** aps = cs.slice->getAlfAPSs();
  AlfParam alfParamTmp;
  APS* curAPS;
  if (luma)
  {
    for (int i = 0; i < cs.slice->getNumAlfApsIdsLuma(); i++)
    {
      int apsIdx = cs.slice->getAlfApsIdsLuma()[i];
      curAPS = aps[apsIdx];
      CHECK(curAPS == nullptr, "invalid APS");
      alfParamTmp = curAPS->getAlfAPSParam();
      reconstructCoeff(alfParamTmp, ChannelType::LUMA, isRdo, true);
      memcpy(m_coeffApsLuma[i], m_coeffFinal, sizeof(m_coeffFinal));
      memcpy(m_clippApsLuma[i], m_clippFinal, sizeof(m_clippFinal));
      memcpy(m_clipValsApsLuma[i], m_clipValsFinal, sizeof(m_clipValsFinal));
#if ALF_IMPROVEMENT     
      m_numLumaAltAps[i] = alfParamTmp.numAlternativesLuma;
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
      memcpy(m_coeffBitsApsLuma[i], m_coeffBitsFinal, sizeof(m_coeffBitsFinal));
#endif
#elif JVET_AG0158_ALF_LUMA_COEFF_PRECISION
      m_coeffBitsApsLuma[i] = m_coeffBitsFinal;
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
      memcpy(m_classifierIdxApsLuma[i], m_classifierFinal, sizeof(m_classifierFinal));
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
      m_filterTypeApsLuma[i] = alfParamTmp.filterType[ChannelType::LUMA];
#endif
    }
  }

  //chroma
  if (chroma)
  {
    int apsIdxChroma = cs.slice->getAlfApsIdChroma();
    curAPS = aps[apsIdxChroma];
    m_alfParamChroma = &curAPS->getAlfAPSParam();
    alfParamTmp = *m_alfParamChroma;
    reconstructCoeff(alfParamTmp, ChannelType::CHROMA, isRdo, true);
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
    m_filterTypeApsChroma = alfParamTmp.filterType[ChannelType::CHROMA];
#endif
  }
}

void AdaptiveLoopFilter::reconstructCoeff(AlfParam &alfParam, const ChannelType channel, const bool isRdo,
                                          const bool isRedo)
{
#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF
  int factor = 0;
#else
  const int factor = isRdo ? 0 : 1 << COEFF_SCALE_BITS;
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  AlfFilterType filterType = isLuma(channel) ? alfParam.filterType[ChannelType::LUMA] : alfParam.filterType[ChannelType::CHROMA];
  int numClasses = isLuma(channel) ? MAX_NUM_ALF_CLASSES : 1;
  int numCoeff = m_filterShapes[channel][m_filterTypeToStatIndex[channel][filterType]].numCoeff;
#else
  AlfFilterType filterType = isLuma( channel ) ? ALF_FILTER_7 : ALF_FILTER_5;
  int numClasses = isLuma( channel ) ? MAX_NUM_ALF_CLASSES : 1;
  int numCoeff = filterType == ALF_FILTER_5 ? 7 : 13;
#endif
  int numCoeffMinus1 = numCoeff - 1;
#if ALF_IMPROVEMENT
  const int numAlts = isLuma( channel ) ? alfParam.numAlternativesLuma : alfParam.numAlternativesChroma;
#else
  const int numAlts = isLuma( channel ) ? 1 : alfParam.numAlternativesChroma;
#endif

  for( int altIdx = 0; altIdx < numAlts; ++ altIdx )
  {
#if ALF_IMPROVEMENT
    int numFilters    = isLuma( channel ) ? alfParam.numLumaFilters[altIdx] : 1;
    AlfCoeff* coeff   = isLuma( channel ) ? alfParam.lumaCoeff[altIdx] : alfParam.chromaCoeff[altIdx];
    AlfClipIdx* clipp = isLuma( channel ) ? alfParam.lumaClipp[altIdx] : alfParam.chromaClipp[altIdx];
#else
    int numFilters = isLuma( channel ) ? alfParam.numLumaFilters : 1;
    AlfCoeff* coeff      = isLuma(channel) ? alfParam.lumaCoeff : alfParam.chromaCoeff[altIdx];
    AlfClipIdx* clipp      = isLuma(channel) ? alfParam.lumaClipp : alfParam.chromaClipp[altIdx];
#endif

    for( int filterIdx = 0; filterIdx < numFilters; filterIdx++ )
    {
      coeff[filterIdx* MAX_NUM_ALF_LUMA_COEFF + numCoeffMinus1] = factor;
    }

    if( isChroma( channel ) )
    {
      for( int coeffIdx = 0; coeffIdx < numCoeffMinus1; ++coeffIdx )
      {
        m_chromaCoeffFinal[altIdx][coeffIdx] = coeff[coeffIdx];
#if ALF_IMPROVEMENT
        const AlfClipIdx clipIdx             = alfParam.nonLinearFlag[channel][altIdx] ? clipp[coeffIdx] : 0;
#else
        const int clipIdx                    = alfParam.nonLinearFlag[channel] ? clipp[coeffIdx] : 0;
#endif
        m_chromaClippFinal[altIdx][coeffIdx]    = clipIdx;
        m_chromaClipValsFinal[altIdx][coeffIdx] = m_alfClippingValues[channel][clipIdx];
      }
      m_chromaCoeffFinal[altIdx][numCoeffMinus1] = factor;
      m_chromaClippFinal[altIdx][numCoeffMinus1]    = 0;
      m_chromaClipValsFinal[altIdx][numCoeffMinus1] = m_alfClippingValues[channel][0];
      continue;
    }
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
    m_classifierFinal[altIdx] = alfParam.lumaClassifierIdx[altIdx];
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION && ALF_IMPROVEMENT
    m_coeffBitsFinal[altIdx] = alfParam.coeffBits[altIdx];
#elif JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    m_coeffBitsFinal = alfParam.coeffBits;
#endif
    for( int classIdx = 0; classIdx < numClasses; classIdx++ )
    {
#if ALF_IMPROVEMENT
      AlfBankIdx filterIdx = alfParam.filterCoeffDeltaIdx[altIdx][classIdx];
      CHECK(!(filterIdx >= 0 && filterIdx < alfParam.numLumaFilters[altIdx]), "Bad coeff delta idx in ALF");
      for (int coeffIdx = 0; coeffIdx < numCoeffMinus1; ++coeffIdx)
      {
        m_coeffFinal[altIdx][classIdx * MAX_NUM_ALF_LUMA_COEFF + coeffIdx] = coeff[filterIdx * MAX_NUM_ALF_LUMA_COEFF + coeffIdx];
      }
      m_coeffFinal[altIdx][classIdx* MAX_NUM_ALF_LUMA_COEFF + numCoeffMinus1] = factor;
      m_clippFinal[altIdx][classIdx * MAX_NUM_ALF_LUMA_COEFF + numCoeffMinus1]    = 0;
      m_clipValsFinal[altIdx][classIdx * MAX_NUM_ALF_LUMA_COEFF + numCoeffMinus1] = m_alfClippingValues[channel][0];
      for( int coeffIdx = 0; coeffIdx < numCoeffMinus1; ++coeffIdx )
      {
        AlfClipIdx clipIdx = alfParam.nonLinearFlag[channel] ? clipp[filterIdx * MAX_NUM_ALF_LUMA_COEFF + coeffIdx] : 0;
        CHECK(!(clipIdx >= 0 && clipIdx < MAX_ALF_NUM_CLIP_VALS), "Bad clip idx in ALF");
        m_clippFinal[altIdx][classIdx * MAX_NUM_ALF_LUMA_COEFF + coeffIdx]    = clipIdx;
        m_clipValsFinal[altIdx][classIdx * MAX_NUM_ALF_LUMA_COEFF + coeffIdx] = m_alfClippingValues[channel][clipIdx];
      }
      m_clippFinal[altIdx][classIdx * MAX_NUM_ALF_LUMA_COEFF + numCoeffMinus1]    = 0;
      m_clipValsFinal[altIdx][classIdx * MAX_NUM_ALF_LUMA_COEFF + numCoeffMinus1] = m_alfClippingValues[channel][0];
#else
      AlfBankIdx filterIdx = alfParam.filterCoeffDeltaIdx[classIdx];

      CHECK(!(filterIdx >= 0 && filterIdx < alfParam.numLumaFilters), "Bad coeff delta idx in ALF");

      for (int coeffIdx = 0; coeffIdx < numCoeffMinus1; ++coeffIdx)
      {
        m_coeffFinal[classIdx * MAX_NUM_ALF_LUMA_COEFF + coeffIdx] = coeff[filterIdx * MAX_NUM_ALF_LUMA_COEFF + coeffIdx];
      }
      m_coeffFinal[classIdx* MAX_NUM_ALF_LUMA_COEFF + numCoeffMinus1] = factor;
      m_clippFinal[classIdx * MAX_NUM_ALF_LUMA_COEFF + numCoeffMinus1]    = 0;
      m_clipValsFinal[classIdx * MAX_NUM_ALF_LUMA_COEFF + numCoeffMinus1] = m_alfClippingValues[channel][0];
      for( int coeffIdx = 0; coeffIdx < numCoeffMinus1; ++coeffIdx )
      {
        int clipIdx = alfParam.nonLinearFlag[channel] ? clipp[filterIdx * MAX_NUM_ALF_LUMA_COEFF + coeffIdx] : 0;
        CHECK(!(clipIdx >= 0 && clipIdx < MAX_ALF_NUM_CLIP_VALS), "Bad clip idx in ALF");
        m_clippFinal[classIdx * MAX_NUM_ALF_LUMA_COEFF + coeffIdx]    = clipIdx;
        m_clipValsFinal[classIdx * MAX_NUM_ALF_LUMA_COEFF + coeffIdx] = m_alfClippingValues[channel][clipIdx];
      }
      m_clippFinal[classIdx * MAX_NUM_ALF_LUMA_COEFF + numCoeffMinus1]    = 0;
      m_clipValsFinal[classIdx * MAX_NUM_ALF_LUMA_COEFF + numCoeffMinus1] = m_alfClippingValues[channel][0];
#endif
    }
  }
}

void AdaptiveLoopFilter::create(const int picWidth, const int picHeight, const ChromaFormat format, const int maxCUWidth, const int maxCUHeight, const int maxCUDepth, const BitDepths &inputBitDepth
  , const SPS* sps
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
, bool useFixedFilter
#endif
)
{
  destroy();
  m_inputBitDepth = inputBitDepth;
  m_picWidth = picWidth;
  m_picHeight = picHeight;
  m_maxCUWidth = maxCUWidth;
  m_maxCUHeight = maxCUHeight;
  m_maxCUDepth = maxCUDepth;
  m_chromaFormat = format;

  m_numCTUsInWidth = ( m_picWidth / m_maxCUWidth ) + ( ( m_picWidth % m_maxCUWidth ) ? 1 : 0 );
  m_numCTUsInHeight = ( m_picHeight / m_maxCUHeight ) + ( ( m_picHeight % m_maxCUHeight ) ? 1 : 0 );
  m_numCTUsInPic = m_numCTUsInHeight * m_numCTUsInWidth;
  m_filterShapesCcAlf[0].push_back(AlfFilterShape(size_CC_ALF));
  m_filterShapesCcAlf[1].push_back(AlfFilterShape(size_CC_ALF));
  m_filterShapes[ChannelType::LUMA].push_back(AlfFilterShape(7));
  m_filterShapes[ChannelType::CHROMA].push_back(AlfFilterShape(5));
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER || JVET_AK0065_TALF
  m_picWidthChroma = picWidth >> getChannelTypeScaleX(ChannelType::CHROMA, format);
  m_picHeightChroma = picHeight >> getChannelTypeScaleY(ChannelType::CHROMA, format);
#endif
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
  m_filterShapes[ChannelType::CHROMA].push_back(AlfFilterShape(9));
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  m_filterShapes[ChannelType::LUMA].push_back(AlfFilterShape(13));
  
  m_filterTypeTest[ChannelType::LUMA].resize(ALF_NUM_OF_FILTER_TYPES, false);
  m_filterTypeTest[ChannelType::CHROMA].resize(ALF_NUM_OF_FILTER_TYPES, false);
  m_filterTypeToStatIndex[ChannelType::LUMA].resize(ALF_NUM_OF_FILTER_TYPES, -1);
  m_filterTypeToStatIndex[ChannelType::CHROMA].resize(ALF_NUM_OF_FILTER_TYPES, -1);

  m_filterTypeToStatIndex[ChannelType::LUMA][ALF_FILTER_7] = 0;
  m_filterTypeToStatIndex[ChannelType::LUMA][ALF_FILTER_13_FIX_DB] = 1;
  m_filterTypeToStatIndex[ChannelType::CHROMA][ALF_FILTER_5] = 0;
  m_filterTypeToStatIndex[ChannelType::CHROMA][ALF_FILTER_9_FIX] = 1;

  m_filterTypeTest[ChannelType::LUMA][ALF_FILTER_7] = true;
  m_filterTypeTest[ChannelType::LUMA][ALF_FILTER_13_FIX_DB] = true;
  m_filterTypeTest[ChannelType::CHROMA][ALF_FILTER_5] = true;
  m_filterTypeTest[ChannelType::CHROMA][ALF_FILTER_9_FIX] = true;
#endif

#if !ALF_IMPROVEMENT
  m_alfVBLumaPos = m_maxCUHeight - ALF_VB_POS_ABOVE_CTUROW_LUMA;
  m_alfVBChmaPos = (m_maxCUHeight >> ((m_chromaFormat == ChromaFormat::_420) ? 1 : 0)) - ALF_VB_POS_ABOVE_CTUROW_CHMA;

  m_alfVBLumaCTUHeight = m_maxCUHeight;
  m_alfVBChmaCTUHeight = (m_maxCUHeight >> ((m_chromaFormat == ChromaFormat::_420) ? 1 : 0));
#endif
  CHECK(ALF_NUM_CLIP_VALS[ChannelType::LUMA] < 1, "ALF_NUM_CLIP_VALS[ChannelType::LUMA] must be at least one");
  m_alfClippingValues[ChannelType::LUMA][0] = 1 << m_inputBitDepth[ChannelType::LUMA];
  int shiftLuma                             = m_inputBitDepth[ChannelType::LUMA] - 8;
  for (int i = 1; i < ALF_NUM_CLIP_VALS[ChannelType::LUMA]; ++i)
  {
    m_alfClippingValues[ChannelType::LUMA][i] = 1 << (7 - 2 * i + shiftLuma);
  }
  CHECK(ALF_NUM_CLIP_VALS[ChannelType::CHROMA] < 1, "ALF_NUM_CLIP_VALS[ChannelType::CHROMA] must be at least one");
  m_alfClippingValues[ChannelType::CHROMA][0] = 1 << m_inputBitDepth[ChannelType::CHROMA];
  int shiftChroma                             = m_inputBitDepth[ChannelType::CHROMA] - 8;
  for (int i = 1; i < ALF_NUM_CLIP_VALS[ChannelType::CHROMA]; ++i)
  {
    m_alfClippingValues[ChannelType::CHROMA][i] = 1 << (7 - 2 * i + shiftChroma);
  }
  if (m_created)
  {
    return;
  }

  m_tempBuf.destroy();
  // NOTE: make border 1 sample wider to avoid out-of-bounds memory access in SIMD code (simdDeriveClassificationBlk
  // function)
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  m_tempBuf.create(format, Area(0, 0, picWidth, picHeight), maxCUWidth, MAX_FILTER_LENGTH_FIXED, 0, false);
#elif JVET_X0071_LONGER_CCALF
  m_tempBuf.create(format, Area(0, 0, picWidth, picHeight), maxCUWidth, MAX_ALF_PADDING_SIZE, 0, false);
#else
  m_tempBuf.create(format, Area(0, 0, picWidth, picHeight), maxCUWidth, (MAX_ALF_FILTER_LENGTH + 1) >> 1, 0, false);
#endif
  m_tempBuf2.destroy();
  m_tempBuf2.create( format, Area( 0, 0, maxCUWidth + (MAX_ALF_PADDING_SIZE << 1), maxCUHeight + (MAX_ALF_PADDING_SIZE << 1) ), maxCUWidth, MAX_ALF_PADDING_SIZE, 0, false );

#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF
  m_tempBufBeforeDb.destroy();
  m_tempBufBeforeDb.create(format, Area(0, 0, picWidth, picHeight), maxCUWidth, NUM_DB_PAD, 0, false);
  m_tempBufBeforeDb2.destroy();
  m_tempBufBeforeDb2.create(format, Area(0, 0, maxCUWidth + (NUM_DB_PAD << 1), maxCUHeight + (NUM_DB_PAD << 1)), maxCUWidth, NUM_DB_PAD, 0, false);
#endif
#if JVET_AD0222_ALF_RESI_CLASS || JVET_AJ0188_CODING_INFO_CLASSIFICATION || JVET_AF0197_CCALF_LUMA_RESI_INPUT \
  || JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
  m_tempBufResi.destroy();
  m_tempBufResi.create(ChromaFormat::_400, Area(0, 0, picWidth, picHeight), maxCUWidth, MAX_FILTER_LENGTH_FIXED, 0, false);
  m_tempBufResi2.destroy();
  m_tempBufResi2.create(ChromaFormat::_400, Area(0, 0, maxCUWidth + (MAX_ALF_PADDING_SIZE << 1), maxCUHeight + (MAX_ALF_PADDING_SIZE << 1)), maxCUWidth, MAX_ALF_PADDING_SIZE, 0, false);
#endif
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION || JVET_AK0121_LOOPFILTERS_OFFSET_REFINEMENT
  m_tempBufCodingInfo.destroy();
  m_tempBufCodingInfo.create(ChromaFormat::_400, Area(0, 0, picWidth, picHeight), maxCUWidth, MAX_FILTER_LENGTH_FIXED, 0, false);
  m_tempBufCodingInfo2.destroy();
  m_tempBufCodingInfo2.create(ChromaFormat::_400, Area( 0, 0, maxCUWidth + (MAX_ALF_PADDING_SIZE << 1), maxCUHeight + (MAX_ALF_PADDING_SIZE << 1) ), maxCUWidth, MAX_ALF_PADDING_SIZE, 0, false );
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
  m_tempBufGaussFilter.destroy();
  m_tempBufGaussFilter.create( ChromaFormat::_400, Area(0, 0, picWidth, picHeight), maxCUWidth, MAX_FILTER_LENGTH_FIXED, 0, false);
  m_tempBufGaussFilter2.destroy();
  m_tempBufGaussFilter2.create(ChromaFormat::_400, Area( 0, 0, maxCUWidth + (MAX_ALF_PADDING_SIZE << 1), maxCUHeight + (MAX_ALF_PADDING_SIZE << 1) ), maxCUWidth, MAX_ALF_PADDING_SIZE, 0, false );
#endif

  // Classification
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS || JVET_AE0139_ALF_IMPROVED_FIXFILTER
  for( int classifier = 0; classifier < ALF_NUM_CLASSIFIER_STORAGE; classifier++ )
  {
    if( m_classifier[classifier] == nullptr )
    {
      m_classifier[classifier] = new AlfClassifier*[picHeight];
      m_classifier[classifier][0] = new AlfClassifier[picWidth * picHeight];

      for( int i = 1; i < picHeight; i++ )
      {
        m_classifier[classifier][i] = m_classifier[classifier][0] + i * picWidth;
      }
    }
  }
#else
  if ( m_classifier == nullptr )
  {
    m_classifier = new AlfClassifier*[picHeight];
    m_classifier[0] = new AlfClassifier[picWidth * picHeight];

    for (int i = 1; i < picHeight; i++)
    {
      m_classifier[i] = m_classifier[0] + i * picWidth;
    }
  }
#endif

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  for (int i = 0; i < NUM_FIX_SETS_STORAGE; i++)
  {
    m_fixedFilterPel[i].destroy();
    m_fixedFilterPel[i].create( format, Area(0, 0, picWidth, picHeight), 0, ALF_PADDING_SIZE_FIXED_RESULTS, 0, false );
    if(i < NUM_FIX_CLASSIFIER)
    {
      m_tempBufFixedFilter[i].destroy();
      m_tempBufFixedFilter[i].create( format, Area(0, 0, maxCUWidth + (MAX_ALF_PADDING_SIZE << 1), maxCUHeight + (MAX_ALF_PADDING_SIZE << 1)), maxCUWidth, MAX_ALF_PADDING_SIZE, 0, false);
    }
  }

  if( m_ctuPadFlag )
  {
    delete[] m_ctuPadFlag;
    m_ctuPadFlag = nullptr;
  }
  //create
  m_ctuPadFlag = new uint8_t[m_numCTUsInPic];
  memset( m_ctuPadFlag, 0, sizeof( uint8_t ) * m_numCTUsInPic );
#else
  for (int filterSetIndex = 0; filterSetIndex < ALF_NUM_FIXED_FILTER_SETS; filterSetIndex++)
  {
    for (int classIdx = 0; classIdx < MAX_NUM_ALF_CLASSES; classIdx++)
    {
      int fixedFilterIdx = m_classToFilterMapping[filterSetIndex][classIdx];
      for (int i = 0; i < MAX_NUM_ALF_LUMA_COEFF - 1; i++)
      {
       m_fixedFilterSetCoeffDec[filterSetIndex][classIdx * MAX_NUM_ALF_LUMA_COEFF + i] = m_fixedFilterSetCoeff[fixedFilterIdx][i];
      }
      m_fixedFilterSetCoeffDec[filterSetIndex][classIdx * MAX_NUM_ALF_LUMA_COEFF + MAX_NUM_ALF_LUMA_COEFF - 1] =
        1 << COEFF_SCALE_BITS;
    }
  }
  for (int i = 0; i < MAX_NUM_ALF_LUMA_COEFF * MAX_NUM_ALF_CLASSES; i++)
  {
    m_clipDefault[i] = m_alfClippingValues[ChannelType::LUMA][0];
  }
#endif
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION
  if (m_classifierCodingInfo == nullptr)
  {
    m_classifierCodingInfo = new AlfClassifier * [picHeight];
    m_classifierCodingInfo[0] = new AlfClassifier[picWidth * picHeight];

    for (int i = 1; i < picHeight; i++)
    {
      m_classifierCodingInfo[i] = m_classifierCodingInfo[0] + i * picWidth;
    }
  }
#endif
  m_created = true;

  m_ccAlfFilterControl[0] = new uint8_t[m_numCTUsInPic];
  m_ccAlfFilterControl[1] = new uint8_t[m_numCTUsInPic];
#if JVET_AK0065_TALF
  m_tAlfCtbControl = new TAlfCtbParam[m_numCTUsInPic];
#endif
}

void AdaptiveLoopFilter::destroy()
{
  if (!m_created)
  {
    return;
  }

#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS || JVET_AE0139_ALF_IMPROVED_FIXFILTER
  for( int classifier = 0; classifier < ALF_NUM_CLASSIFIER_STORAGE; classifier++ )
  {
    if( m_classifier[classifier] )
    {
      delete[] m_classifier[classifier][0];
      delete[] m_classifier[classifier];
      m_classifier[classifier] = nullptr;
    }
  }
#else
  if( m_classifier )
  {
    delete[] m_classifier[0];
    delete[] m_classifier;
    m_classifier = nullptr;
  }
#endif
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION
  if (m_classifierCodingInfo )
  {
    delete[] m_classifierCodingInfo[0];
    delete[] m_classifierCodingInfo;
    m_classifierCodingInfo = nullptr;
  }
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  for (int i = 0; i < NUM_FIX_SETS_STORAGE; i++)
  {
    m_fixedFilterPel[i].destroy();
  }
  for (int i = 0; i < NUM_FIX_CLASSIFIER; i++)
  {
    m_tempBufFixedFilter[i].destroy();
  }
  if( m_ctuPadFlag )
  {
    delete[] m_ctuPadFlag;
    m_ctuPadFlag = nullptr;
  }
#endif
#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF
  m_tempBufBeforeDb.destroy();
  m_tempBufBeforeDb2.destroy();
#endif
#if JVET_AD0222_ALF_RESI_CLASS || JVET_AJ0188_CODING_INFO_CLASSIFICATION || JVET_AF0197_CCALF_LUMA_RESI_INPUT \
  || JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
  m_tempBufResi.destroy();
  m_tempBufResi2.destroy();
#endif
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION || JVET_AK0121_LOOPFILTERS_OFFSET_REFINEMENT
  m_tempBufCodingInfo.destroy();
  m_tempBufCodingInfo2.destroy();
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
  m_tempBufGaussFilter.destroy();
  m_tempBufGaussFilter2.destroy();
#endif

  m_tempBuf.destroy();
  m_tempBuf2.destroy();
  m_filterShapes[ChannelType::LUMA].clear();
  m_filterShapes[ChannelType::CHROMA].clear();
  m_created = false;

  m_filterShapesCcAlf[0].clear();
  m_filterShapesCcAlf[1].clear();
  if ( m_ccAlfFilterControl[0] )
  {
    delete [] m_ccAlfFilterControl[0];
    m_ccAlfFilterControl[0] = nullptr;
  }

  if ( m_ccAlfFilterControl[1] )
  {
    delete [] m_ccAlfFilterControl[1];
    m_ccAlfFilterControl[1] = nullptr;
  }
 #if JVET_AK0065_TALF
  if( m_tAlfCtbControl )
  {
    delete [] m_tAlfCtbControl;
    m_tAlfCtbControl = nullptr;
  }
#endif
}

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
void AdaptiveLoopFilter::alfFiltering( AlfClassifier** classifier, const PelUnitBuf& recDst, const PelUnitBuf& recBeforeDb, const CPelUnitBuf& recSrc, const Area& blkDst, const Area& blk, const ComponentID compId, const AlfCoeff* filterSet, const Pel* fClipSet, const ClpRng& clpRng, CodingStructure& cs
#if JVET_AI0084_ALF_RESIDUALS_SCALING
  , bool applyScaling
#endif
  , AlfFilterType filterType, const PelUnitBuf& recF0, const PelUnitBuf& recF1
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
  , const PelUnitBuf& recGauss
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
  , const PelUnitBuf& resi
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  , char coeffBits
#endif
)
{
  if( filterType == ALF_FILTER_5 )
  {
    m_filter5x5Blk( classifier, recDst, recBeforeDb, recSrc, blkDst, blk, compId, filterSet, fClipSet, clpRng, cs 
#if JVET_AI0084_ALF_RESIDUALS_SCALING
      , applyScaling
#endif
      , recF0, recF1
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
      , recGauss
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
      , resi
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
      , coeffBits
#endif
    );
  }
  else if( filterType == ALF_FILTER_7 )
  {
    m_filter7x7Blk( classifier, recDst, recBeforeDb, recSrc, blkDst, blk, compId, filterSet, fClipSet, clpRng, cs
#if JVET_AI0084_ALF_RESIDUALS_SCALING
      , applyScaling
#endif
      , recF0, recF1
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
      , recGauss
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
      , resi
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
      , coeffBits
#endif
    );
  }
  else if( filterType == ALF_FILTER_13_FIX_DB )
  {
    m_filter13x13BlkFixDb(classifier, recDst, recBeforeDb, recSrc, blkDst, blk, compId, filterSet, fClipSet, clpRng, cs
#if JVET_AI0084_ALF_RESIDUALS_SCALING
      , applyScaling
#endif
      , recF0, recF1
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
      , recGauss
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
      , resi
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
      , coeffBits
#endif
    );
  }
  else if( filterType == ALF_FILTER_9_FIX)
  {
    m_filter9x9BlkFix(classifier, recDst, recBeforeDb, recSrc, blkDst, blk, compId, filterSet, fClipSet, clpRng, cs
#if JVET_AI0084_ALF_RESIDUALS_SCALING
      , applyScaling
#endif
      , recF0, recF1
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
      , recGauss
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
      , resi
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
      , coeffBits
#endif
    );
  }
  else
  {
    CHECK( 1, "unsupported filter type" );
  }
}

void AdaptiveLoopFilter::deriveVariance(const CPelBuf& srcLuma, const Area& blkDst, const Area& blk, uint32_t*** laplacian, int bits, int64_t*** tempData)
{
  //memset(tempData, 0, sizeof(int64_t) * 4 * ((AdaptiveLoopFilter::m_CLASSIFICATION_BLK_SIZE + 10) >> 1) * (((AdaptiveLoopFilter::m_CLASSIFICATION_BLK_SIZE + 16) >> 1) + 8));
  
  int fl = DIST_CLASS;
  const ptrdiff_t stride = srcLuma.stride;
  const ptrdiff_t stride2 = 2 * stride;
  const Pel* src = srcLuma.buf + (blk.pos().y - fl) * stride + blk.pos().x - fl;
  int numSample = (fl * 2 + 2) * (fl * 2 + 2);
  int numSample2 = 128 * 128;
  int offset = numSample2 >> 1;
  int fl2 = fl << 1;
  for (int i = 0; i < blk.height + fl2; i += 2)
  {
    const Pel* src1 = src + stride;
    int iOffset = i >> 1;
    for (int j = 0; j < blk.width + fl2; j += 2)
    {
      int jOffset = j >> 1;

      tempData[0][iOffset][jOffset] = src[j] + src[j + 1] + src1[j] + src1[j + 1];
      tempData[1][iOffset][jOffset] = src[j] * src[j] + src[j + 1] * src[j + 1] + src1[j] * src1[j] + src1[j + 1] * src1[j + 1];

      int iOffsetM4 = iOffset - 4;
      int jOffsetM4 = jOffset - 4;

      if (jOffsetM4 == 0)
      {
        tempData[2][iOffset][jOffsetM4] = tempData[0][iOffset][jOffset - 4] + tempData[0][iOffset][jOffset - 3] + tempData[0][iOffset][jOffset - 2] + tempData[0][iOffset][jOffset - 1] + tempData[0][iOffset][jOffset];
        tempData[3][iOffset][jOffsetM4] = tempData[1][iOffset][jOffset - 4] + tempData[1][iOffset][jOffset - 3] + tempData[1][iOffset][jOffset - 2] + tempData[1][iOffset][jOffset - 1] + tempData[1][iOffset][jOffset];
      }
      else if (jOffsetM4 > 0)
      {
        tempData[2][iOffset][jOffsetM4] = tempData[2][iOffset][jOffset - 5] - tempData[0][iOffset][jOffset - 5] + tempData[0][iOffset][jOffset];
        tempData[3][iOffset][jOffsetM4] = tempData[3][iOffset][jOffset - 5] - tempData[1][iOffset][jOffset - 5] + tempData[1][iOffset][jOffset];
      }

      if ((iOffsetM4 >= 0) && (jOffsetM4 >= 0))
      {
        if (iOffsetM4 == 0)
        {
          tempData[0][iOffsetM4][jOffsetM4] = tempData[2][iOffsetM4][jOffsetM4] + tempData[2][iOffset - 3][jOffsetM4] + tempData[2][iOffset - 2][jOffsetM4] + tempData[2][iOffset - 1][jOffsetM4] + tempData[2][iOffset][jOffsetM4];
          tempData[1][iOffsetM4][jOffsetM4] = tempData[3][iOffsetM4][jOffsetM4] + tempData[3][iOffset - 3][jOffsetM4] + tempData[3][iOffset - 2][jOffsetM4] + tempData[3][iOffset - 1][jOffsetM4] + tempData[3][iOffset][jOffsetM4];
        }
        else
        {
          tempData[0][iOffsetM4][jOffsetM4] = tempData[0][iOffsetM4 - 1][jOffsetM4] - tempData[2][iOffsetM4 - 1][jOffsetM4] + tempData[2][iOffset][jOffsetM4];
          tempData[1][iOffsetM4][jOffsetM4] = tempData[1][iOffsetM4 - 1][jOffsetM4] - tempData[3][iOffsetM4 - 1][jOffsetM4] + tempData[3][iOffset][jOffsetM4];
        }

        int bdShift = 2 * std::max(0, bits - 10);
        laplacian[VARIANCE][iOffsetM4][jOffsetM4] = (uint32_t)((13 * ((numSample * tempData[1][iOffsetM4][jOffsetM4] - tempData[0][iOffsetM4][jOffsetM4] * tempData[0][iOffsetM4][jOffsetM4] + offset) >> 3)) >> (14 + bdShift));
      }
    }
    src += stride2;
  }
}

void AdaptiveLoopFilter::calcClass0Var( AlfClassifier **classifier, const Area &blkDst, const Area &curBlk, int dirWindSize, int classDir, int noDir, int noAct, int bitDepth, int subBlkSize, int mappingDir[NUM_DIR_FIX][NUM_DIR_FIX], uint32_t **laplacian[NUM_DIRECTIONS] )
{
  int shift = 9 + bitDepth;
  const int multTab[] = { 5628, 1407, 624, 351, 225, 156 };
  const int divShift2[16] = { 2, 2, 4, 4, 6, 6, 6, 6,  8,  8,  8,  8, 10, 10, 10, 10 };
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
  int mult = multTab[dirWindSize % 10];
#else  
  int mult = multTab[dirWindSize];
#endif
  int noDirAll = NUM_DIR_FIX * ( NUM_DIR_FIX + 1 );
  int noDirActAll = noDirAll * NUM_ACT_FIX;
  const int sqrtSum[50] = { 0, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 7 };

  for( int i = 0; i < curBlk.height; i += subBlkSize )
  {
    for( int j = 0; j < curBlk.width; j += subBlkSize )
    {
      int sum = 0, sumV = 0, sumH = 0, sumD0 = 0, sumD1 = 0;
      if( dirWindSize == 1 )
      {
        int yOffset = ( i >> 1 ) + 2;
        int xOffset = ( j >> 1 ) + 2;
        sumV = laplacian[VER][yOffset][xOffset];
        sumH = laplacian[HOR][yOffset][xOffset];
        sumD0 = laplacian[DIAG0][yOffset][xOffset];
        sumD1 = laplacian[DIAG1][yOffset][xOffset];
      }
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
      else if( dirWindSize == 5 || dirWindSize == 11 )
#else
      else if( dirWindSize == 5 )
#endif
      {
        int yOffset = i >> 1;
        int xOffset = j >> 1;
        sumV = laplacian[VER][yOffset][xOffset];
        sumH = laplacian[HOR][yOffset][xOffset];
        sumD0 = laplacian[DIAG0][yOffset][xOffset];
        sumD1 = laplacian[DIAG1][yOffset][xOffset];
      }
      else
      {
        CHECK( 1, "other window sizes are not supported" );
      }
      sum += sumV + sumH;
      int direction = 0, mainDirection, secondaryDirection, dirTempHV = 0, dirTempD = 0, hv1, hv0, d1, d0, hvd1, hvd0;
      if( sumV > sumH )
      {
        hv1 = sumV;
        hv0 = sumH;
        dirTempHV = 1;
      }
      else
      {
        hv1 = sumH;
        hv0 = sumV;
        dirTempHV = 3;
      }
      if( sumD0 > sumD1 )
      {
        d1 = sumD0;
        d0 = sumD1;
        dirTempD = 0;
      }
      else
      {
        d1 = sumD1;
        d0 = sumD0;
        dirTempD = 2;
      }

      if( ( uint64_t )d1 * hv0 > ( uint64_t )d0 * hv1 )
      {
        mainDirection = dirTempD;
        secondaryDirection = dirTempHV;
        hvd1 = d1;
        hvd0 = d0;
      }
      else
      {
        mainDirection = dirTempHV;
        secondaryDirection = dirTempD;
        hvd1 = hv1;
        hvd0 = hv0;
      }
      //activity
      int activity = 0;
      if( noAct == 5 )
      {
        const int th[] = { 0, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3, 4 };
#if JVET_X0071_ALF_BAND_CLASSIFIER
        activity = th[std::min( ( mult * 3 * sum ) >> shift, 15 )];
#else
        activity = th[std::min( (mult * sum ) >> shift, 15 )];
#endif
      }
      else
      {
        const int th[193] = { 0,  1,  2,  3,  4,  4,  5,  5,  6,  6,  6,  6,  7,  7,  7,  7,  8,  8,  8,  8,  8,  8,  8,  8,  9,  9,  9,  9,  9,  9,  9,  9, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 15 };
        activity = th[std::min( ( mult * sum ) >> ( shift - 4 ), 192 )];
      }
      //direction
      if( classDir == 0 )
      {
        int directionStrength = 0;
        if( hvd1 * 2 > 9 * hvd0 )
        {
          directionStrength = 2;
        }
        else if( hvd1 > 2 * hvd0 )
        {
          directionStrength = 1;
        }

        if( directionStrength )
        {
          direction = ( ( mainDirection & 0x1 ) << 1 ) + directionStrength;
        }
      }
      else
      {
        int edgeStrengthHV = 0, edgeStrengthD = 0;
        if( hv1 > 8 * hv0 )
        {
          edgeStrengthHV = 6;
        }
        else if( hv1 * 2 > 9 * hv0 )
        {
          edgeStrengthHV = 5;
        }
        else if( hv1 > 3 * hv0 )
        {
          edgeStrengthHV = 4;
        }
        else if (hv1 > 2 * hv0)
        {
          edgeStrengthHV = 3;
        }
        else if( hv1 * 2 > 3 * hv0 )
        {
          edgeStrengthHV = 2;
        }
        else if( hv1 * 4 > 5 * hv0 )
        {
          edgeStrengthHV = 1;
        }

        if( d1 > 8 * d0 )
        {
          edgeStrengthD = 6;
        }
        else if( d1 * 2 > 9 * d0 )
        {
          edgeStrengthD = 5;
        }
        else if( d1 > 3 * d0 )
        {
          edgeStrengthD = 4;
        }
        else if( d1 > 2 * d0 )
        {
          edgeStrengthD = 3;
        }
        else if( d1 * 2 > 3 * d0 )
        {
          edgeStrengthD = 2;
        }
        else if( d1 * 4 > 5 * d0 )
        {
          edgeStrengthD = 1;
        }

        if( ( uint64_t )hv1 * d0 >  ( uint64_t )hv0 * d1 )
        {
          direction = mappingDir[edgeStrengthHV][edgeStrengthD];
        }
        else
        {
          direction = 28 + mappingDir[edgeStrengthD][edgeStrengthHV];
        }
      }
      int actDirInd = 0;
      if( classDir == 0 )
      {
        actDirInd = noDir * activity + direction;
      }
      else
      {
        actDirInd = noDir * ( noDir + 1 ) * activity + direction;
      }

      uint32_t sum2 = laplacian[VARIANCE][i >> 1][j >> 1] >> divShift2[activity];
      if( sum2 > 49 )
      {
        sum2 = 49;
      }

      actDirInd = sqrtSum[sum2] * noDirActAll + actDirInd;
      const int transposeTable[8] = { 0, 1, 0, 2, 2, 3, 1, 3 };
      int transposeIdx = transposeTable[mainDirection * 2 + ( secondaryDirection >> 1 )];

      int posYDst = blkDst.pos().y;
      int posXDst = blkDst.pos().x;

      for( int ii = posYDst + i; ii < posYDst + i + subBlkSize; ii++ )
      {
        for( int jj = posXDst + j; jj < posXDst + j + subBlkSize; jj++ )
        {
          classifier[ii][jj] = (actDirInd << 2) + transposeIdx;
        }
      }
    }
  }
}

void AdaptiveLoopFilter::deriveClassificationLaplacian(const CPelBuf &srcLuma, const Area &blkDst, const Area &blk, uint32_t **laplacian[NUM_DIRECTIONS], const int side)
{
  int fl = side;
  int fl2 = 2 * fl;
  const Pel* src = srcLuma.buf;
  const ptrdiff_t stride = srcLuma.stride;
  const ptrdiff_t yOffset = (blk.pos().y - fl) * stride;
  const Pel *src0 = &src[yOffset - stride];
  const Pel *src1 = &src[yOffset];
  const Pel *src2 = &src[yOffset + stride];
  const ptrdiff_t stride2 = 2 * stride;
  const Pel *src3 = &src[yOffset + stride2];
  for (int i = 0; i < blk.height + fl2; i += 2)
  {
    for (int j = 0; j < blk.width + fl2; j += 2)
    {
      int xOffset = blk.pos().x - fl + j;
      const Pel *pY = src1 + xOffset;
      const Pel *pYup = src0 + xOffset;
      const Pel *pYdn = src2 + xOffset;
      const Pel *pYdn2 = src3 + xOffset;
      Pel y0 = pY[0] << 1;
      Pel y01 = pY[1] << 1;
      Pel y1 = pYdn[0] << 1;
      Pel y11 = pYdn[1] << 1;
      laplacian[VER][i >> 1][j >> 1] = abs(y0 - pYup[0] - pYdn[0]) + abs(y01 - pYup[1] - pYdn[1]) + abs(y1 - pY[0] - pYdn2[0]) + abs(y11 - pY[1] - pYdn2[1]);
      laplacian[HOR][i >> 1][j >> 1] = abs(y0 - pY[-1] - pY[1]) + abs(y01 - pY[0] - pY[2]) + abs(y1 - pYdn[-1] - pYdn[1]) + abs(y11 - pYdn[0] - pYdn[2]);
      laplacian[DIAG0][i >> 1][j >> 1] = abs(y0 - pYup[-1] - pYdn[1]) + abs(y01 - pYup[0] - pYdn[2]) + abs(y1 - pY[-1] - pYdn2[1]) + abs(y11 - pY[0] - pYdn2[2]);
      laplacian[DIAG1][i >> 1][j >> 1] = abs(y0 - pYup[1] - pYdn[-1]) + abs(y01 - pYup[2] - pYdn[0]) + abs(y1 - pY[1] - pYdn2[-1]) + abs(y11 - pY[2] - pYdn2[0]);
    }
    src0 = src0 + stride2;
    src1 = src1 + stride2;
    src2 = src2 + stride2;
    src3 = src3 + stride2;
  }

  for (int i = 0; i < (blk.height + fl2) >> 1; i++)
  {
    for (int j = 1; j < (blk.width + fl2) >> 1; j++)
    {
      int jM1 = j - 1;
      laplacian[VER][i][jM1] = laplacian[VER][i][jM1] + laplacian[VER][i][j];
      laplacian[HOR][i][jM1] = laplacian[HOR][i][jM1] + laplacian[HOR][i][j];
      laplacian[DIAG0][i][jM1] = laplacian[DIAG0][i][jM1] + laplacian[DIAG0][i][j];
      laplacian[DIAG1][i][jM1] = laplacian[DIAG1][i][jM1] + laplacian[DIAG1][i][j];
    }
    if (i > 0)
    {
      int iM1 = i - 1;
      for (int j = 0; j < (blk.width + fl2) >> 1; j++)
      {
        laplacian[VER][iM1][j] = laplacian[VER][iM1][j] + laplacian[VER][i][j];
        laplacian[HOR][iM1][j] = laplacian[HOR][iM1][j] + laplacian[HOR][i][j];
        laplacian[DIAG0][iM1][j] = laplacian[DIAG0][iM1][j] + laplacian[DIAG0][i][j];
        laplacian[DIAG1][iM1][j] = laplacian[DIAG1][iM1][j] + laplacian[DIAG1][i][j];
      }
    }
  }
}

void AdaptiveLoopFilter::deriveClassificationLaplacianBig(const Area &curBlk, uint32_t **laplacian[NUM_DIRECTIONS])
{
  int fl2 = ALF_CLASSIFIER_FL << 1;
  for (int i = 0; i < (curBlk.height + fl2) >> 1; i++)
  {
    for (int j = 4; j <= (curBlk.width + fl2 - 2) >> 1; j++)
    {
      int jM2 = j - 2;
      int jM4 = j - 4;
      laplacian[VER][i][jM4] += laplacian[VER][i][jM2] + laplacian[VER][i][j];
      laplacian[HOR][i][jM4] += laplacian[HOR][i][jM2] + laplacian[HOR][i][j];
      laplacian[DIAG0][i][jM4] += laplacian[DIAG0][i][jM2] + laplacian[DIAG0][i][j];
      laplacian[DIAG1][i][jM4] += laplacian[DIAG1][i][jM2] + laplacian[DIAG1][i][j];
    }
    if (i >= 4)
    {
      int iM4 = i - 4;
      int iM2 = i - 2;
      for (int j = 0; j <= (curBlk.width + fl2 - 11) >> 1; j++)
      {
        laplacian[VER][iM4][j] += laplacian[VER][iM2][j] + laplacian[VER][i][j];
        laplacian[HOR][iM4][j] += laplacian[HOR][iM2][j] + laplacian[HOR][i][j];
        laplacian[DIAG0][iM4][j] += laplacian[DIAG0][iM2][j] + laplacian[DIAG0][i][j];
        laplacian[DIAG1][iM4][j] += laplacian[DIAG1][iM2][j] + laplacian[DIAG1][i][j];
      }
    }
  }
}

void AdaptiveLoopFilter::calcClass(AlfClassifier **classifier, const Area &blkDst, const Area &curBlk, int dirWindSize, int classDir, int noDir, int noAct, int bitDepth, int subBlkSize, int mappingDir[NUM_DIR_FIX][NUM_DIR_FIX], uint32_t **laplacian[NUM_DIRECTIONS])
{
  int shift = 9 + bitDepth;
  const int multTab[] = { 5628, 1407, 624, 351, 225, 156 };
  int mult = multTab[dirWindSize];

  for( int i = 0; i < curBlk.height; i += subBlkSize)
  {
    for( int j = 0; j < curBlk.width; j += subBlkSize)
    {
      int sum = 0, sumV = 0, sumH = 0, sumD0 = 0, sumD1 = 0;
      if( dirWindSize == 1 )
      {
        int yOffset = (i >> 1) + 2;
        int xOffset = (j >> 1) + 2;
        sumV = laplacian[VER][yOffset][xOffset];
        sumH = laplacian[HOR][yOffset][xOffset];
        sumD0 = laplacian[DIAG0][yOffset][xOffset];
        sumD1 = laplacian[DIAG1][yOffset][xOffset];
      }
      else if (dirWindSize == 5)
      {
        int yOffset = i >> 1;
        int xOffset = j >> 1;
        sumV = laplacian[VER][yOffset][xOffset];
        sumH = laplacian[HOR][yOffset][xOffset];
        sumD0 = laplacian[DIAG0][yOffset][xOffset];
        sumD1 = laplacian[DIAG1][yOffset][xOffset];
      }
      else
      {
        CHECK(1, "other window sizes are not supported");
      }
      sum += sumV + sumH;
      int direction = 0, mainDirection, secondaryDirection, dirTempHV = 0, dirTempD = 0, hv1, hv0, d1, d0, hvd1, hvd0;
      if (sumV > sumH)
      {
        hv1 = sumV;
        hv0 = sumH;
        dirTempHV = 1;
      }
      else
      {
        hv1 = sumH;
        hv0 = sumV;
        dirTempHV = 3;
      }
      if (sumD0 > sumD1)
      {
        d1 = sumD0;
        d0 = sumD1;
        dirTempD = 0;
      }
      else
      {
        d1 = sumD1;
        d0 = sumD0;
        dirTempD = 2;
      }

      if ( ( uint64_t )d1 * hv0 > ( uint64_t )d0 * hv1 )
      {
        mainDirection = dirTempD;
        secondaryDirection = dirTempHV;
        hvd1 = d1;
        hvd0 = d0;
      }
      else
      {
        mainDirection = dirTempHV;
        secondaryDirection = dirTempD;
        hvd1 = hv1;
        hvd0 = hv0;
      }
      //activity
      int activity = 0;
      if (noAct == 5)
      {
        const int th[] = { 0, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3, 4 };
#if JVET_X0071_ALF_BAND_CLASSIFIER
        activity = th[std::min((mult * 3 * sum) >> shift, 15)];
#else
        activity = th[std::min((mult * sum) >> shift, 15)];
#endif
      }
      else
      {
        const int th[193] = { 0,  1,  2,  3,  4,  4,  5,  5,  6,  6,  6,  6,  7,  7,  7,  7,  8,  8,  8,  8,  8,  8,  8,  8,  9,  9,  9,  9,  9,  9,  9,  9, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 15 };
        activity = th[std::min((mult * sum) >> (shift - 4), 192)];
      }

      //direction
      if (classDir == 0)
      {
        int directionStrength = 0;
        if (hvd1 * 2 > 9 * hvd0)
        {
          directionStrength = 2;
        }
        else if (hvd1 > 2 * hvd0)
        {
          directionStrength = 1;
        }

        if (directionStrength)
        {
          direction = ((mainDirection & 0x1) << 1) + directionStrength;
        }
      }
      else
      {
        int edgeStrengthHV = 0, edgeStrengthD = 0;
        if (hv1 > 8 * hv0)
        {
          edgeStrengthHV = 6;
        }
        else if (hv1 * 2 > 9 * hv0)
        {
          edgeStrengthHV = 5;
        }
        else if (hv1 > 3 * hv0)
        {
          edgeStrengthHV = 4;
        }
        else if (hv1 > 2 * hv0)
        {
          edgeStrengthHV = 3;
        }
        else if (hv1 * 2 > 3 * hv0)
        {
          edgeStrengthHV = 2;
        }
        else if (hv1 * 4 > 5 * hv0)
        {
          edgeStrengthHV = 1;
        }

        if (d1 > 8 * d0)
        {
          edgeStrengthD = 6;
        }
        else if (d1 * 2 > 9 * d0)
        {
          edgeStrengthD = 5;
        }
        else if (d1 > 3 * d0)
        {
          edgeStrengthD = 4;
        }
        else if (d1 > 2 * d0)
        {
          edgeStrengthD = 3;
        }
        else if (d1 * 2 > 3 * d0)
        {
          edgeStrengthD = 2;
        }
        else if (d1 * 4 > 5 * d0)
        {
          edgeStrengthD = 1;
        }

        if ( ( uint64_t )hv1 * d0 >  ( uint64_t )hv0 * d1)
        {
          direction = mappingDir[edgeStrengthHV][edgeStrengthD];
        }
        else
        {
          direction = 28 + mappingDir[edgeStrengthD][edgeStrengthHV];
        }
      }

      int actDirInd = 0;
      if ( classDir == 0 )
      {
        actDirInd = noDir * activity + direction;
      }
      else
      {
        actDirInd = noDir * ( noDir + 1 ) * activity + direction;
      }

      const int transposeTable[8] = { 0, 1, 0, 2, 2, 3, 1, 3 };
      int transposeIdx = transposeTable[mainDirection * 2 + (secondaryDirection >> 1)];

      int posYDst = blkDst.pos().y;
      int posXDst = blkDst.pos().x;

      for (int ii = posYDst + i; ii < posYDst + i + subBlkSize; ii++)
      {
        for (int jj = posXDst + j; jj < posXDst + j + subBlkSize; jj++)
        {
          classifier[ii][jj] = (actDirInd << 2) + transposeIdx;
        }
      }
    }
  }
}

int AdaptiveLoopFilter::assignAct( int avg_varPrec, int shift, int noAct )
{
  if (noAct == 5)
  {
    int th[] = { 0, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3, 4 };
    return th[std::min(avg_varPrec >> shift, 15)];
  }
  else
  {
    int avg_var = avg_varPrec >> (shift - 4);
    const int th[193] = { 0,  1,  2,  3,  4,  4,  5,  5,  6,  6,  6,  6,  7,  7,  7,  7,  8,  8,  8,  8,  8,  8,  8,  8,  9,  9,  9,  9,  9,  9,  9,  9, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 15 };
    return th[std::min(avg_var, 192)];
  }
}

void AdaptiveLoopFilter::alfFixedFilterBlk(AlfClassifier** classifier, const CPelBuf& src, const Area& curBlk, const Area& blkDst, const CPelBuf& srcBeforeDb, const CPelBuf& srcF0, PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], int fixedFiltInd, int picWidth, int fixedFiltQpInd, int dirWindSize, const ClpRng& clpRng, const Pel clippingValues[4], ComponentID compID)
{
  if( dirWindSize == 0 || isChroma(compID))
  { 
    m_fixFilter9x9Db9Blk( classifier, src, curBlk, blkDst, srcBeforeDb, srcF0, fixedFilterPel, fixedFiltInd, picWidth, m_classIdnFixedFilter9Db9[fixedFiltQpInd], fixedFiltQpInd, dirWindSize, clpRng, clippingValues, compID);
  }
  else
  {
    m_fixFilter13x13Db9Blk( classifier, src, curBlk, blkDst, srcBeforeDb, srcF0, fixedFilterPel, fixedFiltInd, picWidth, m_classIdnFixedFilter13Db9[fixedFiltQpInd], fixedFiltQpInd, dirWindSize, clpRng, clippingValues, compID);
  }
}

void AdaptiveLoopFilter::alfFixedFilterBlkNonSimd(AlfClassifier** classifier, const CPelBuf& src, const Area& curBlk, const Area& blkDst, const CPelBuf& srcBeforeDb, const CPelBuf& srcF0, PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], int fixedFiltInd, int picWidth, int fixedFiltQpInd, int dirWindSize, const ClpRng& clpRng, const Pel clippingValues[4], ComponentID compID)
{
  if( dirWindSize == 0 || isChroma(compID))
  { 
    fixedFilterBlk<ALF_FIXED_FILTER_9_DB_9>( classifier, src, curBlk, blkDst, srcBeforeDb, srcF0, fixedFilterPel, fixedFiltInd, picWidth, m_classIdnFixedFilter9Db9[fixedFiltQpInd], fixedFiltQpInd, dirWindSize, clpRng, clippingValues, compID);
  }
  else
  {
    fixedFilterBlk<ALF_FIXED_FILTER_13_DB_9>( classifier, src, curBlk, blkDst, srcBeforeDb, srcF0, fixedFilterPel, fixedFiltInd, picWidth, m_classIdnFixedFilter13Db9[fixedFiltQpInd], fixedFiltQpInd, dirWindSize, clpRng, clippingValues, compID);
  }
}

template<AlfFixedFilterType filtType>
void AdaptiveLoopFilter::fixedFilterBlk( AlfClassifier **classifier, const CPelBuf &src, const Area &curBlk, const Area &blkDst, const CPelBuf &srcBeforeDb, const CPelBuf& srcF0, PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], int fixedFiltInd, int picWidth, const short classIndFixed[NUM_CLASSES_FIX], int fixedFiltQpInd, int dirWindSize, const ClpRng &clpRng, const Pel clippingValues[4], ComponentID compID)
{
  const int shift = m_NUM_BITS_FIXED_FILTER - 1;
  const int offset = 1 << (shift - 1);
  const ptrdiff_t srcStride = src.stride;
  const ptrdiff_t dstStride = fixedFilterPel[fixedFiltInd].getBuf(compID).stride;
  const ptrdiff_t srcBeforeDbStride = srcBeforeDb.stride;

  int posYDst = blkDst.y;
  int posXDst = blkDst.x;

  int posY = curBlk.y;
  int posX = curBlk.x;
  const Pel *pImgYPad0 = src.buf + posY * srcStride + posX;
  Pel* dst = fixedFilterPel[fixedFiltInd].getBuf(compID).buf + posYDst * dstStride + posXDst;
  const Pel *pImgYBeforeDbPad0 = srcBeforeDb.buf + posY * srcBeforeDbStride + posX;

  const int clsSizeY = 2;
  const int clsSizeX = 2;
  const ptrdiff_t srcStride2 = srcStride * clsSizeY;
  const ptrdiff_t dstStride2 = dstStride * clsSizeY;
  const ptrdiff_t srcBeforeDbStride2 = srcBeforeDbStride * clsSizeY;

  const Pel *pImg0, *pImg1, *pImg2, *pImg3, *pImg4, *pImg5, *pImg6, *pImg7, *pImg8, *pImg9, *pImg10, *pImg11, *pImg12, *pImg0BeforeDb, *pImg1BeforeDb, *pImg2BeforeDb, *pImg3BeforeDb, *pImg4BeforeDb, *pImg5BeforeDb, *pImg6BeforeDb, *pImg7BeforeDb, *pImg8BeforeDb;
  Pel *dst0;

  int numCoeff;
  if( filtType == ALF_FIXED_FILTER_13_DB_9 )
  {
    numCoeff = FIX_FILTER_NUM_COEFF_13_DB_9;
  }
  else if( filtType == ALF_FIXED_FILTER_9_DB_9 )
  {
    numCoeff = FIX_FILTER_NUM_COEFF_9_DB_9;
  }
  else
  {
    CHECK( 1, "not supported" );
  }

  std::vector<AlfCoeff> filterCoeff( numCoeff, 0 );
  std::vector<Pel> filterClipp( numCoeff, 0 );

  for( int i = 0; i < curBlk.height; i += clsSizeY )
  {
    for( int j = 0; j < curBlk.width; j += clsSizeX )
    {
      int classIdx = classifier[posYDst + i][posXDst + j] >> 2;
      int transposeIdx = classifier[posYDst + i][posXDst + j] & 0x3;

      int filterIdx = classIndFixed[classIdx];

      const AlfCoeff*   coeff;
      const AlfClipIdx* clipp;

      if( filtType == ALF_FIXED_FILTER_13_DB_9 )
      {
        coeff = m_filterCoeffFixed13Db9[fixedFiltQpInd][filterIdx];
        clipp = m_clippingFixed13Db9[fixedFiltQpInd][filterIdx];
        if( transposeIdx == 0 )
        {
          filterCoeff = { coeff[0], coeff[1], coeff[2], coeff[3], coeff[4], coeff[5], coeff[6], coeff[7], coeff[8], coeff[9], coeff[10], coeff[11], coeff[12], coeff[13], coeff[14], coeff[15], coeff[16], coeff[17], coeff[18], coeff[19], coeff[20], coeff[21], coeff[22], coeff[23], coeff[24], coeff[25], coeff[26], coeff[27], coeff[28], coeff[29], coeff[30], coeff[31], coeff[32], coeff[33], coeff[34], coeff[35], coeff[36], coeff[37], coeff[38], coeff[39], coeff[40], coeff[41], coeff[42], coeff[43], coeff[44], coeff[45], coeff[46], coeff[47], coeff[48], coeff[49], coeff[50], coeff[51], coeff[52], coeff[53], coeff[54], coeff[55], coeff[56], coeff[57], coeff[58], coeff[59], coeff[60], coeff[61], coeff[62], coeff[63] };
          filterClipp = { clipp[0], clipp[1], clipp[2], clipp[3], clipp[4], clipp[5], clipp[6], clipp[7], clipp[8], clipp[9], clipp[10], clipp[11], clipp[12], clipp[13], clipp[14], clipp[15], clipp[16], clipp[17], clipp[18], clipp[19], clipp[20], clipp[21], clipp[22], clipp[23], clipp[24], clipp[25], clipp[26], clipp[27], clipp[28], clipp[29], clipp[30], clipp[31], clipp[32], clipp[33], clipp[34], clipp[35], clipp[36], clipp[37], clipp[38], clipp[39], clipp[40], clipp[41], clipp[42], clipp[43], clipp[44], clipp[45], clipp[46], clipp[47], clipp[48], clipp[49], clipp[50], clipp[51], clipp[52], clipp[53], clipp[54], clipp[55], clipp[56], clipp[57], clipp[58], clipp[59], clipp[60], clipp[61], clipp[62], clipp[63] };
        }
        else if (transposeIdx == 1)
        {
          filterCoeff = { coeff[36], coeff[25], coeff[37], coeff[35], coeff[16], coeff[26], coeff[38], coeff[34], coeff[24], coeff[9], coeff[17], coeff[27], coeff[39], coeff[33], coeff[23], coeff[15], coeff[4], coeff[10], coeff[18], coeff[28], coeff[40], coeff[32], coeff[22], coeff[14], coeff[8], coeff[1], coeff[5], coeff[11], coeff[19], coeff[29], coeff[41], coeff[31], coeff[21], coeff[13], coeff[7], coeff[3], coeff[0], coeff[2], coeff[6], coeff[12], coeff[20], coeff[30], coeff[58], coeff[51], coeff[59], coeff[57], coeff[46], coeff[52], coeff[60], coeff[56], coeff[50], coeff[43], coeff[47], coeff[53], coeff[61], coeff[55], coeff[49], coeff[45], coeff[42], coeff[44], coeff[48], coeff[54], coeff[62], coeff[63] };
          filterClipp = { clipp[36], clipp[25], clipp[37], clipp[35], clipp[16], clipp[26], clipp[38], clipp[34], clipp[24], clipp[9], clipp[17], clipp[27], clipp[39], clipp[33], clipp[23], clipp[15], clipp[4], clipp[10], clipp[18], clipp[28], clipp[40], clipp[32], clipp[22], clipp[14], clipp[8], clipp[1], clipp[5], clipp[11], clipp[19], clipp[29], clipp[41], clipp[31], clipp[21], clipp[13], clipp[7], clipp[3], clipp[0], clipp[2], clipp[6], clipp[12], clipp[20], clipp[30], clipp[58], clipp[51], clipp[59], clipp[57], clipp[46], clipp[52], clipp[60], clipp[56], clipp[50], clipp[43], clipp[47], clipp[53], clipp[61], clipp[55], clipp[49], clipp[45], clipp[42], clipp[44], clipp[48], clipp[54], clipp[62], clipp[63] };
        }
        else if (transposeIdx == 2)
        {
          filterCoeff = { coeff[0], coeff[3], coeff[2], coeff[1], coeff[8], coeff[7], coeff[6], coeff[5], coeff[4], coeff[15], coeff[14], coeff[13], coeff[12], coeff[11], coeff[10], coeff[9], coeff[24], coeff[23], coeff[22], coeff[21], coeff[20], coeff[19], coeff[18], coeff[17], coeff[16], coeff[35], coeff[34], coeff[33], coeff[32], coeff[31], coeff[30], coeff[29], coeff[28], coeff[27], coeff[26], coeff[25], coeff[36], coeff[37], coeff[38], coeff[39], coeff[40], coeff[41], coeff[42], coeff[45], coeff[44], coeff[43], coeff[50], coeff[49], coeff[48], coeff[47], coeff[46], coeff[57], coeff[56], coeff[55], coeff[54], coeff[53], coeff[52], coeff[51], coeff[58], coeff[59], coeff[60], coeff[61], coeff[62], coeff[63] };
          filterClipp = { clipp[0], clipp[3], clipp[2], clipp[1], clipp[8], clipp[7], clipp[6], clipp[5], clipp[4], clipp[15], clipp[14], clipp[13], clipp[12], clipp[11], clipp[10], clipp[9], clipp[24], clipp[23], clipp[22], clipp[21], clipp[20], clipp[19], clipp[18], clipp[17], clipp[16], clipp[35], clipp[34], clipp[33], clipp[32], clipp[31], clipp[30], clipp[29], clipp[28], clipp[27], clipp[26], clipp[25], clipp[36], clipp[37], clipp[38], clipp[39], clipp[40], clipp[41], clipp[42], clipp[45], clipp[44], clipp[43], clipp[50], clipp[49], clipp[48], clipp[47], clipp[46], clipp[57], clipp[56], clipp[55], clipp[54], clipp[53], clipp[52], clipp[51], clipp[58], clipp[59], clipp[60], clipp[61], clipp[62], clipp[63] };
        }
        else
        {
          filterCoeff = { coeff[36], coeff[35], coeff[37], coeff[25], coeff[24], coeff[34], coeff[38], coeff[26], coeff[16], coeff[15], coeff[23], coeff[33], coeff[39], coeff[27], coeff[17], coeff[9], coeff[8], coeff[14], coeff[22], coeff[32], coeff[40], coeff[28], coeff[18], coeff[10], coeff[4], coeff[3], coeff[7], coeff[13], coeff[21], coeff[31], coeff[41], coeff[29], coeff[19], coeff[11], coeff[5], coeff[1], coeff[0], coeff[2], coeff[6], coeff[12], coeff[20], coeff[30], coeff[58], coeff[57], coeff[59], coeff[51], coeff[50], coeff[56], coeff[60], coeff[52], coeff[46], coeff[45], coeff[49], coeff[55], coeff[61], coeff[53], coeff[47], coeff[43], coeff[42], coeff[44], coeff[48], coeff[54], coeff[62], coeff[63] };
          filterClipp = { clipp[36], clipp[35], clipp[37], clipp[25], clipp[24], clipp[34], clipp[38], clipp[26], clipp[16], clipp[15], clipp[23], clipp[33], clipp[39], clipp[27], clipp[17], clipp[9], clipp[8], clipp[14], clipp[22], clipp[32], clipp[40], clipp[28], clipp[18], clipp[10], clipp[4], clipp[3], clipp[7], clipp[13], clipp[21], clipp[31], clipp[41], clipp[29], clipp[19], clipp[11], clipp[5], clipp[1], clipp[0], clipp[2], clipp[6], clipp[12], clipp[20], clipp[30], clipp[58], clipp[57], clipp[59], clipp[51], clipp[50], clipp[56], clipp[60], clipp[52], clipp[46], clipp[45], clipp[49], clipp[55], clipp[61], clipp[53], clipp[47], clipp[43], clipp[42], clipp[44], clipp[48], clipp[54], clipp[62], clipp[63] };
        }
      }
      else if( filtType == ALF_FIXED_FILTER_9_DB_9 )
      {
        coeff = m_filterCoeffFixed9Db9[fixedFiltQpInd][filterIdx];
        clipp = m_clippingFixed9Db9[fixedFiltQpInd][filterIdx];
        if( transposeIdx == 0 )
        {
          filterCoeff = { coeff[0], coeff[1], coeff[2], coeff[3], coeff[4], coeff[5], coeff[6], coeff[7], coeff[8], coeff[9], coeff[10], coeff[11], coeff[12], coeff[13], coeff[14], coeff[15], coeff[16], coeff[17], coeff[18], coeff[19], coeff[20], coeff[21], coeff[22], coeff[23], coeff[24], coeff[25], coeff[26], coeff[27], coeff[28], coeff[29], coeff[30], coeff[31], coeff[32], coeff[33], coeff[34], coeff[35], coeff[36], coeff[37], coeff[38], coeff[39], coeff[40] };
          filterClipp = { clipp[0], clipp[1], clipp[2], clipp[3], clipp[4], clipp[5], clipp[6], clipp[7], clipp[8], clipp[9], clipp[10], clipp[11], clipp[12], clipp[13], clipp[14], clipp[15], clipp[16], clipp[17], clipp[18], clipp[19], clipp[20], clipp[21], clipp[22], clipp[23], clipp[24], clipp[25], clipp[26], clipp[27], clipp[28], clipp[29], clipp[30], clipp[31], clipp[32], clipp[33], clipp[34], clipp[35], clipp[36], clipp[37], clipp[38], clipp[39], clipp[40] };
        }
        else if( transposeIdx == 1 )
        {
          filterCoeff = { coeff[16], coeff[9], coeff[17], coeff[15], coeff[4], coeff[10], coeff[18], coeff[14], coeff[8], coeff[1], coeff[5], coeff[11], coeff[19], coeff[13], coeff[7], coeff[3], coeff[0], coeff[2], coeff[6], coeff[12], coeff[36], coeff[29], coeff[37], coeff[35], coeff[24], coeff[30], coeff[38], coeff[34], coeff[28], coeff[21], coeff[25], coeff[31], coeff[39], coeff[33], coeff[27], coeff[23], coeff[20], coeff[22], coeff[26], coeff[32], coeff[40] };
          filterClipp = { clipp[16], clipp[9], clipp[17], clipp[15], clipp[4], clipp[10], clipp[18], clipp[14], clipp[8], clipp[1], clipp[5], clipp[11], clipp[19], clipp[13], clipp[7], clipp[3], clipp[0], clipp[2], clipp[6], clipp[12],  clipp[36], clipp[29], clipp[37], clipp[35], clipp[24], clipp[30], clipp[38], clipp[34], clipp[28], clipp[21], clipp[25], clipp[31], clipp[39], clipp[33], clipp[27], clipp[23], clipp[20], clipp[22], clipp[26], clipp[32], clipp[40] };
        }
        else if( transposeIdx == 2 )
        {
          filterCoeff = { coeff[0], coeff[3], coeff[2], coeff[1], coeff[8], coeff[7], coeff[6], coeff[5], coeff[4], coeff[15], coeff[14] , coeff[13], coeff[12], coeff[11], coeff[10] , coeff[9], coeff[16], coeff[17], coeff[18], coeff[19], coeff[20], coeff[23], coeff[22], coeff[21], coeff[28], coeff[27], coeff[26], coeff[25], coeff[24], coeff[35], coeff[34] , coeff[33], coeff[32], coeff[31], coeff[30] , coeff[29], coeff[36], coeff[37], coeff[38], coeff[39], coeff[40] };
          filterClipp = { clipp[0], clipp[3], clipp[2], clipp[1], clipp[8], clipp[7], clipp[6], clipp[5], clipp[4], clipp[15], clipp[14] , clipp[13], clipp[12], clipp[11], clipp[10] , clipp[9], clipp[16], clipp[17], clipp[18], clipp[19], clipp[20], clipp[23], clipp[22], clipp[21], clipp[28], clipp[27], clipp[26], clipp[25], clipp[24], clipp[35], clipp[34] , clipp[33], clipp[32], clipp[31], clipp[30] , clipp[29], clipp[36], clipp[37], clipp[38], clipp[39], clipp[40] };
        }
        else
        {
          filterCoeff = { coeff[16], coeff[15], coeff[17], coeff[9], coeff[8], coeff[14], coeff[18], coeff[10], coeff[4], coeff[3], coeff[7], coeff[13], coeff[19], coeff[11], coeff[5], coeff[1], coeff[0], coeff[2], coeff[6], coeff[12], coeff[36], coeff[35], coeff[37], coeff[29], coeff[28], coeff[34], coeff[38], coeff[30], coeff[24], coeff[23], coeff[27], coeff[33], coeff[39], coeff[31], coeff[25], coeff[21], coeff[20], coeff[22], coeff[26], coeff[32], coeff[40] };
          filterClipp = { clipp[16], clipp[15], clipp[17], clipp[9], clipp[8], clipp[14], clipp[18], clipp[10], clipp[4], clipp[3], clipp[7], clipp[13], clipp[19], clipp[11], clipp[5], clipp[1], clipp[0], clipp[2], clipp[6], clipp[12], clipp[36], clipp[35], clipp[37], clipp[29], clipp[28], clipp[34], clipp[38], clipp[30], clipp[24], clipp[23], clipp[27], clipp[33], clipp[39], clipp[31], clipp[25], clipp[21], clipp[20], clipp[22], clipp[26], clipp[32], clipp[40] };
        }                  
      }
      else
      {
        CHECK( 1, "not supported" );
      }


      for( int k = 0; k < numCoeff; k++ )
      {
        filterClipp[k] = clippingValues[filterClipp[k]];
      }

      for( int ii = 0; ii < clsSizeY; ii++ )
      {
        const Pel* pImg0Cur = pImgYPad0 + ii * srcStride + j;
        pImg0BeforeDb = pImgYBeforeDbPad0 + ii * srcBeforeDbStride + j;
        dst0 = dst + ii * dstStride + j;
        for( int jj = 0; jj < clsSizeX; jj++ )
        {
          Pel curr = pImg0Cur[0];
          const ptrdiff_t curStride = filtType == ALF_FIXED_FILTER_13_DB_9 ? srcF0.stride : srcStride;
          pImg0 = filtType == ALF_FIXED_FILTER_13_DB_9 ? srcF0.bufAt(Position(posX + jj + j, posY + ii + i)) : pImg0Cur;
          
          pImg1 = pImg0 - curStride;
          pImg3 = pImg1 - curStride;
          pImg5 = pImg3 - curStride;
          pImg7 = pImg5 - curStride;
          pImg9 = pImg7 - curStride;
          pImg11 = pImg9 - curStride;
          pImg2 = pImg0 + curStride;
          pImg4 = pImg2 + curStride;
          pImg6 = pImg4 + curStride;
          pImg8 = pImg6 + curStride;
          pImg10 = pImg8 + curStride;
          pImg12 = pImg10 + curStride;

          pImg1BeforeDb = pImg0BeforeDb - srcBeforeDbStride;
          pImg3BeforeDb = pImg1BeforeDb - srcBeforeDbStride;
          pImg5BeforeDb = pImg3BeforeDb - srcBeforeDbStride;
          pImg7BeforeDb = pImg5BeforeDb - srcBeforeDbStride;
          pImg2BeforeDb = pImg0BeforeDb + srcBeforeDbStride;
          pImg4BeforeDb = pImg2BeforeDb + srcBeforeDbStride;
          pImg6BeforeDb = pImg4BeforeDb + srcBeforeDbStride;
          pImg8BeforeDb = pImg6BeforeDb + srcBeforeDbStride;

          int sum = 0;
          if( filtType == ALF_FIXED_FILTER_13_DB_9 )
          {
            sum += filterCoeff[0] * ( clipALF( filterClipp[0], curr, pImg11[+0], pImg12[+0] ) );

            sum += filterCoeff[1] * ( clipALF( filterClipp[1], curr, pImg9[-1], pImg10[+1] ) );
            sum += filterCoeff[2] * ( clipALF( filterClipp[2], curr, pImg9[+0], pImg10[+0] ) );
            sum += filterCoeff[3] * ( clipALF( filterClipp[3], curr, pImg9[+1], pImg10[-1] ) );

            sum += filterCoeff[4] * ( clipALF( filterClipp[4], curr, pImg7[-2], pImg8[+2] ) );
            sum += filterCoeff[5] * ( clipALF( filterClipp[5], curr, pImg7[-1], pImg8[+1] ) );
            sum += filterCoeff[6] * ( clipALF( filterClipp[6], curr, pImg7[+0], pImg8[+0] ) );
            sum += filterCoeff[7] * ( clipALF( filterClipp[7], curr, pImg7[+1], pImg8[-1] ) );
            sum += filterCoeff[8] * ( clipALF( filterClipp[8], curr, pImg7[+2], pImg8[-2] ) );

            sum += filterCoeff[9]  * ( clipALF( filterClipp[9] , curr, pImg5[-3], pImg6[+3] ) );
            sum += filterCoeff[10] * ( clipALF( filterClipp[10], curr, pImg5[-2], pImg6[+2] ) );
            sum += filterCoeff[11] * ( clipALF( filterClipp[11], curr, pImg5[-1], pImg6[+1] ) );
            sum += filterCoeff[12] * ( clipALF( filterClipp[12], curr, pImg5[+0], pImg6[+0] ) );
            sum += filterCoeff[13] * ( clipALF( filterClipp[13], curr, pImg5[+1], pImg6[-1] ) );
            sum += filterCoeff[14] * ( clipALF( filterClipp[14], curr, pImg5[+2], pImg6[-2] ) );
            sum += filterCoeff[15] * ( clipALF( filterClipp[15], curr, pImg5[+3], pImg6[-3] ) );

            sum += filterCoeff[16] * ( clipALF( filterClipp[16], curr, pImg3[-4], pImg4[+4] ) );
            sum += filterCoeff[17] * ( clipALF( filterClipp[17], curr, pImg3[-3], pImg4[+3] ) );
            sum += filterCoeff[18] * ( clipALF( filterClipp[18], curr, pImg3[-2], pImg4[+2] ) );
            sum += filterCoeff[19] * ( clipALF( filterClipp[19], curr, pImg3[-1], pImg4[+1] ) );
            sum += filterCoeff[20] * ( clipALF( filterClipp[20], curr, pImg3[+0], pImg4[+0] ) );
            sum += filterCoeff[21] * ( clipALF( filterClipp[21], curr, pImg3[+1], pImg4[-1] ) );
            sum += filterCoeff[22] * ( clipALF( filterClipp[22], curr, pImg3[+2], pImg4[-2] ) );
            sum += filterCoeff[23] * ( clipALF( filterClipp[23], curr, pImg3[+3], pImg4[-3] ) );
            sum += filterCoeff[24] * ( clipALF( filterClipp[24], curr, pImg3[+4], pImg4[-4] ) );

            sum += filterCoeff[25] * ( clipALF( filterClipp[25], curr, pImg1[-5], pImg2[+5] ) );
            sum += filterCoeff[26] * ( clipALF( filterClipp[26], curr, pImg1[-4], pImg2[+4] ) );
            sum += filterCoeff[27] * ( clipALF( filterClipp[27], curr, pImg1[-3], pImg2[+3] ) );
            sum += filterCoeff[28] * ( clipALF( filterClipp[28], curr, pImg1[-2], pImg2[+2] ) );
            sum += filterCoeff[29] * ( clipALF( filterClipp[29], curr, pImg1[-1], pImg2[+1] ) );
            sum += filterCoeff[30] * ( clipALF( filterClipp[30], curr, pImg1[+0], pImg2[+0] ) );
            sum += filterCoeff[31] * ( clipALF( filterClipp[31], curr, pImg1[+1], pImg2[-1] ) );
            sum += filterCoeff[32] * ( clipALF( filterClipp[32], curr, pImg1[+2], pImg2[-2] ) );
            sum += filterCoeff[33] * ( clipALF( filterClipp[33], curr, pImg1[+3], pImg2[-3] ) );
            sum += filterCoeff[34] * ( clipALF( filterClipp[34], curr, pImg1[+4], pImg2[-4] ) );
            sum += filterCoeff[35] * ( clipALF( filterClipp[35], curr, pImg1[+5], pImg2[-5] ) );

            sum += filterCoeff[36] * ( clipALF( filterClipp[36], curr, pImg0[-6], pImg0[+6] ) );
            sum += filterCoeff[37] * ( clipALF( filterClipp[37], curr, pImg0[-5], pImg0[+5] ) );
            sum += filterCoeff[38] * ( clipALF( filterClipp[38], curr, pImg0[-4], pImg0[+4] ) );
            sum += filterCoeff[39] * ( clipALF( filterClipp[39], curr, pImg0[-3], pImg0[+3] ) );
            sum += filterCoeff[40] * ( clipALF( filterClipp[40], curr, pImg0[-2], pImg0[+2] ) );
            sum += filterCoeff[41] * ( clipALF( filterClipp[41], curr, pImg0[-1], pImg0[+1] ) );

            sum += filterCoeff[42] * ( clipALF( filterClipp[42], curr, pImg7BeforeDb[+0], pImg8BeforeDb[+0] ) );

            sum += filterCoeff[43] * ( clipALF( filterClipp[43], curr, pImg5BeforeDb[-1], pImg6BeforeDb[+1] ) );
            sum += filterCoeff[44] * ( clipALF( filterClipp[44], curr, pImg5BeforeDb[+0], pImg6BeforeDb[+0] ) );
            sum += filterCoeff[45] * ( clipALF( filterClipp[45], curr, pImg5BeforeDb[+1], pImg6BeforeDb[-1] ) );

            sum += filterCoeff[46] * ( clipALF( filterClipp[46], curr, pImg3BeforeDb[-2], pImg4BeforeDb[+2] ) );
            sum += filterCoeff[47] * ( clipALF( filterClipp[47], curr, pImg3BeforeDb[-1], pImg4BeforeDb[+1] ) );
            sum += filterCoeff[48] * ( clipALF( filterClipp[48], curr, pImg3BeforeDb[+0], pImg4BeforeDb[+0] ) );
            sum += filterCoeff[49] * ( clipALF( filterClipp[49], curr, pImg3BeforeDb[+1], pImg4BeforeDb[-1] ) );
            sum += filterCoeff[50] * ( clipALF( filterClipp[50], curr, pImg3BeforeDb[+2], pImg4BeforeDb[-2] ) );

            sum += filterCoeff[51] * ( clipALF( filterClipp[51], curr, pImg1BeforeDb[-3], pImg2BeforeDb[+3] ) );
            sum += filterCoeff[52] * ( clipALF( filterClipp[52], curr, pImg1BeforeDb[-2], pImg2BeforeDb[+2] ) );
            sum += filterCoeff[53] * ( clipALF( filterClipp[53], curr, pImg1BeforeDb[-1], pImg2BeforeDb[+1] ) );
            sum += filterCoeff[54] * ( clipALF( filterClipp[54], curr, pImg1BeforeDb[+0], pImg2BeforeDb[+0] ) );
            sum += filterCoeff[55] * ( clipALF( filterClipp[55], curr, pImg1BeforeDb[+1], pImg2BeforeDb[-1] ) );
            sum += filterCoeff[56] * ( clipALF( filterClipp[56], curr, pImg1BeforeDb[+2], pImg2BeforeDb[-2] ) );
            sum += filterCoeff[57] * ( clipALF( filterClipp[57], curr, pImg1BeforeDb[+3], pImg2BeforeDb[-3] ) );

            sum += filterCoeff[58] * ( clipALF( filterClipp[58], curr, pImg0BeforeDb[-4], pImg0BeforeDb[+4] ) );
            sum += filterCoeff[59] * ( clipALF( filterClipp[59], curr, pImg0BeforeDb[-3], pImg0BeforeDb[+3] ) );
            sum += filterCoeff[60] * ( clipALF( filterClipp[60], curr, pImg0BeforeDb[-2], pImg0BeforeDb[+2] ) );
            sum += filterCoeff[61] * ( clipALF( filterClipp[61], curr, pImg0BeforeDb[-1], pImg0BeforeDb[+1] ) );
            sum += filterCoeff[62] * ( clipALF( filterClipp[62], curr, pImg0BeforeDb[+0] ) );

            sum += filterCoeff[63] * ( clipALF( filterClipp[63], curr, pImg0[+0] ) );
          }
          else if( filtType == ALF_FIXED_FILTER_9_DB_9 )
          {
            sum += filterCoeff[0] * ( clipALF( filterClipp[0], curr, pImg7[+0], pImg8[+0] ) );

            sum += filterCoeff[1] * ( clipALF( filterClipp[1], curr, pImg5[-1], pImg6[+1] ) );
            sum += filterCoeff[2] * ( clipALF( filterClipp[2], curr, pImg5[+0], pImg6[+0] ) );
            sum += filterCoeff[3] * ( clipALF( filterClipp[3], curr, pImg5[+1], pImg6[-1] ) );

            sum += filterCoeff[4] * ( clipALF( filterClipp[4], curr, pImg3[-2], pImg4[+2] ) );
            sum += filterCoeff[5] * ( clipALF( filterClipp[5], curr, pImg3[-1], pImg4[+1] ) );
            sum += filterCoeff[6] * ( clipALF( filterClipp[6], curr, pImg3[+0], pImg4[+0] ) );
            sum += filterCoeff[7] * ( clipALF( filterClipp[7], curr, pImg3[+1], pImg4[-1] ) );
            sum += filterCoeff[8] * ( clipALF( filterClipp[8], curr, pImg3[+2], pImg4[-2] ) );

            sum += filterCoeff[9]  * ( clipALF( filterClipp[9] , curr, pImg1[-3], pImg2[+3] ) );
            sum += filterCoeff[10] * ( clipALF( filterClipp[10], curr, pImg1[-2], pImg2[+2] ) );
            sum += filterCoeff[11] * ( clipALF( filterClipp[11], curr, pImg1[-1], pImg2[+1] ) );
            sum += filterCoeff[12] * ( clipALF( filterClipp[12], curr, pImg1[+0], pImg2[+0] ) );
            sum += filterCoeff[13] * ( clipALF( filterClipp[13], curr, pImg1[+1], pImg2[-1] ) );
            sum += filterCoeff[14] * ( clipALF( filterClipp[14], curr, pImg1[+2], pImg2[-2] ) );
            sum += filterCoeff[15] * ( clipALF( filterClipp[15], curr, pImg1[+3], pImg2[-3] ) );

            sum += filterCoeff[16] * ( clipALF( filterClipp[16], curr, pImg0[-4], pImg0[+4] ) );
            sum += filterCoeff[17] * ( clipALF( filterClipp[17], curr, pImg0[-3], pImg0[+3] ) );
            sum += filterCoeff[18] * ( clipALF( filterClipp[18], curr, pImg0[-2], pImg0[+2] ) );
            sum += filterCoeff[19] * ( clipALF( filterClipp[19], curr, pImg0[-1], pImg0[+1] ) );

            sum += filterCoeff[20] * ( clipALF( filterClipp[20], curr, pImg7BeforeDb[+0], pImg8BeforeDb[+0] ) );

            sum += filterCoeff[21] * ( clipALF( filterClipp[21], curr, pImg5BeforeDb[-1], pImg6BeforeDb[+1] ) );
            sum += filterCoeff[22] * ( clipALF( filterClipp[22], curr, pImg5BeforeDb[+0], pImg6BeforeDb[+0] ) );
            sum += filterCoeff[23] * ( clipALF( filterClipp[23], curr, pImg5BeforeDb[+1], pImg6BeforeDb[-1] ) );

            sum += filterCoeff[24] * ( clipALF( filterClipp[24], curr, pImg3BeforeDb[-2], pImg4BeforeDb[+2] ) );
            sum += filterCoeff[25] * ( clipALF( filterClipp[25], curr, pImg3BeforeDb[-1], pImg4BeforeDb[+1] ) );
            sum += filterCoeff[26] * ( clipALF( filterClipp[26], curr, pImg3BeforeDb[+0], pImg4BeforeDb[+0] ) );
            sum += filterCoeff[27] * ( clipALF( filterClipp[27], curr, pImg3BeforeDb[+1], pImg4BeforeDb[-1] ) );
            sum += filterCoeff[28] * ( clipALF( filterClipp[28], curr, pImg3BeforeDb[+2], pImg4BeforeDb[-2] ) );

            sum += filterCoeff[29] * ( clipALF( filterClipp[29], curr, pImg1BeforeDb[-3], pImg2BeforeDb[+3] ) );
            sum += filterCoeff[30] * ( clipALF( filterClipp[30], curr, pImg1BeforeDb[-2], pImg2BeforeDb[+2] ) );
            sum += filterCoeff[31] * ( clipALF( filterClipp[31], curr, pImg1BeforeDb[-1], pImg2BeforeDb[+1] ) );
            sum += filterCoeff[32] * ( clipALF( filterClipp[32], curr, pImg1BeforeDb[+0], pImg2BeforeDb[+0] ) );
            sum += filterCoeff[33] * ( clipALF( filterClipp[33], curr, pImg1BeforeDb[+1], pImg2BeforeDb[-1] ) );
            sum += filterCoeff[34] * ( clipALF( filterClipp[34], curr, pImg1BeforeDb[+2], pImg2BeforeDb[-2] ) );
            sum += filterCoeff[35] * ( clipALF( filterClipp[35], curr, pImg1BeforeDb[+3], pImg2BeforeDb[-3] ) );

            sum += filterCoeff[36] * ( clipALF( filterClipp[36], curr, pImg0BeforeDb[-4], pImg0BeforeDb[+4] ) );
            sum += filterCoeff[37] * ( clipALF( filterClipp[37], curr, pImg0BeforeDb[-3], pImg0BeforeDb[+3] ) );
            sum += filterCoeff[38] * ( clipALF( filterClipp[38], curr, pImg0BeforeDb[-2], pImg0BeforeDb[+2] ) );
            sum += filterCoeff[39] * ( clipALF( filterClipp[39], curr, pImg0BeforeDb[-1], pImg0BeforeDb[+1] ) );
            sum += filterCoeff[40] * ( clipALF( filterClipp[40], curr, pImg0BeforeDb[+0] ) );
          }
          else
          {
            CHECK( 1, "not supported" );
          }
          sum = ( sum + offset ) >> shift;
          sum += curr;
          dst0[0] = ClipPel( sum, clpRng );
          
          dst0++;
          pImg0Cur++;
          pImg0BeforeDb++;
        }//jj
      }//ii
    }//j
    pImgYBeforeDbPad0 += srcBeforeDbStride2;
    pImgYPad0 += srcStride2;
    dst += dstStride2;
  }
}

void AdaptiveLoopFilter::alfReconLuma(CodingStructure& cs, AlfMode m, const Area& blkSrc, const Area& blkDst, PelUnitBuf& bufSrc, PaddingInfo paddingInfo, bool decoder)
{
  int8_t filterSetApsIdx = alfLumaApsIdx(m);
  int8_t filterSetIdx = m < AlfMode::LUMA0 ? (m - AlfMode::LUMA_FIXED0) : (filterSetApsIdx + (int8_t)AlfMode::LUMA0);
  bool isFixedFilter = isAlfLumaFixed(m);
  int8_t altIdx = isFixedFilter ? -1 : alfLumaAltIdx(m);
  bool useFixedFilter = isFixedFilter || (filterSetApsIdx >= 0 && m_filterTypeApsLuma[filterSetApsIdx] == ALF_FILTER_13_FIX_DB);
  int fixedFilterSetIdx = cs.slice->getAlfFixedFilterSetIndex(COMPONENT_Y);
  PelUnitBuf bufDb = padSubBuf(cs, m_tempBufBeforeDb, m_tempBufBeforeDb2, ChromaFormat::_400, paddingInfo, false);
  PelUnitBuf bufF0, bufF1;
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
  PelUnitBuf bufGauss;
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
  PelUnitBuf tmpYuvResi;
#endif

  int classifierIdx = isFixedFilter ? -1 : m_classifierIdxApsLuma[filterSetApsIdx][altIdx];
  if (decoder)
  {
#if JVET_AD0222_ALF_RESI_CLASS || JVET_AJ0188_CODING_INFO_CLASSIFICATION || JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
    PelUnitBuf bufResi = padSubBuf(cs, m_tempBufResi, m_tempBufResi2, ChromaFormat::_400, paddingInfo, false);
    CPelBuf bufResiLuma = bufResi.get(COMPONENT_Y);
#endif
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION
    PelUnitBuf bufCodingInfo = padSubBuf(cs, m_tempBufCodingInfo, m_tempBufCodingInfo2, ChromaFormat::_400, paddingInfo, false);
    calcAlfLumaCodingInfoBlk(cs, m_classifierCodingInfo, blkDst, blkSrc, bufSrc.get(COMPONENT_Y), 2, 2, m_inputBitDepth[ChannelType::LUMA], bufResiLuma, m_laplacian[0], bufCodingInfo.get(COMPONENT_Y));
#endif
    deriveClassification(m_classifier, 
#if JVET_AD0222_ALF_RESI_CLASS || JVET_X0071_ALF_BAND_CLASSIFIER
     classifierIdx, 
#endif
     bufSrc.get(COMPONENT_Y)
#if JVET_AD0222_ALF_RESI_CLASS
    , bufResiLuma
#endif
    , bufDb.get(COMPONENT_Y), 0, useFixedFilter, cs, -1, blkDst, blkSrc);
  }

  if (filterSetIdx == 0)
  {
    copyFromFixedFilter(cs, blkDst, COMPONENT_Y, filterSetIdx * NUM_FIX_CANDIDATES + fixedFilterSetIdx);
    return;
  }

  if (useFixedFilter)
  {
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
    bufGauss = padSubBuf(cs, m_tempBufGaussFilter, m_tempBufGaussFilter2, ChromaFormat::_400, paddingInfo, false);
#endif
    bufF0 = padSubBuf(cs, m_fixedFilterPel[fixedFilterSetIdx], m_tempBufFixedFilter[0], ChromaFormat::_400, paddingInfo, false);
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
    tmpYuvResi = padSubBuf(cs, m_tempBufResi, m_tempBufResi2, ChromaFormat::_400, paddingInfo, false);
#endif

    if (decoder)
    {
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
      deriveGaussResults(cs, bufSrc.get(COMPONENT_Y), bufDb.get(COMPONENT_Y), bufGauss.get(COMPONENT_Y), blkDst, blkSrc, m_clpRngs.comp[COMPONENT_Y], m_alfClippingValues[ChannelType::LUMA].data() );

      deriveGaussResultsCtuBoundary(cs, bufGauss.get(COMPONENT_Y), bufSrc.get(COMPONENT_Y), bufDb.get(COMPONENT_Y), blkDst, m_clpRngs.comp[COMPONENT_Y], m_alfClippingValues[ChannelType::LUMA].data(), m_modes[COMPONENT_Y], paddingInfo );
#endif
      deriveFixedFilterResultsCtuBoundary(m_classifier, m_fixedFilterPel, bufSrc.get(COMPONENT_Y), bufDb.get(COMPONENT_Y), CPelBuf(), blkDst, m_inputBitDepth[ChannelType::LUMA], cs, m_clpRngs.comp[COMPONENT_Y], m_alfClippingValues[ChannelType::LUMA].data(), cs.slice->getSliceQp(), fixedFilterSetIdx, m_mappingDir, m_laplacian, m_modes[COMPONENT_Y], 0, paddingInfo, m_tempData);

      deriveFixedFilterResults(m_classifier, bufSrc.get(COMPONENT_Y), bufDb.get(COMPONENT_Y), bufF0.get(COMPONENT_Y), blkDst, blkSrc, cs, 1, fixedFilterSetIdx);

      deriveFixedFilterResultsCtuBoundary(m_classifier, m_fixedFilterPel, bufSrc.get(COMPONENT_Y), bufDb.get(COMPONENT_Y), bufF0.get(COMPONENT_Y), blkDst, m_inputBitDepth[ChannelType::LUMA], cs, m_clpRngs.comp[COMPONENT_Y], m_alfClippingValues[ChannelType::LUMA].data(), cs.slice->getSliceQp(), fixedFilterSetIdx, m_mappingDir, m_laplacian, m_modes[COMPONENT_Y], 1, paddingInfo, m_tempData);
    }

    if (filterSetIdx == 1)
    {
      copyFromFixedFilter(cs, blkDst, COMPONENT_Y, filterSetIdx * NUM_FIX_CANDIDATES + fixedFilterSetIdx);
      return;
    }
    bufF1 = padSubBuf(cs, m_fixedFilterPel[fixedFilterSetIdx + NUM_FIX_CANDIDATES], m_tempBufFixedFilter[1], ChromaFormat::_400, paddingInfo, false);
  }

  const AlfCoeff* coeff = getCoeffVals(m);
  const Pel* clip = getClipVals(m);
  alfFiltering(m_classifier[classifierIdx], cs.getRecoBuf(), bufDb, bufSrc, blkDst, blkSrc, COMPONENT_Y, coeff, clip, m_clpRngs.comp[COMPONENT_Y], cs
#if JVET_AI0084_ALF_RESIDUALS_SCALING
    , cs.sps->getAlfScaleMode()
#endif
    , m_filterTypeApsLuma[filterSetApsIdx], bufF0, bufF1
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
    , bufGauss
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
    , tmpYuvResi
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    , getCoeffPrecision(m)
#endif
    );
#if JVET_AI0084_ALF_RESIDUALS_SCALING
  if (cs.sps->getAlfScaleMode() && decoder)
  {
    ScaleAlf& curScaleAlfParam = cs.slice->getAlfScale(filterSetApsIdx, altIdx);

    if (cs.slice->getAlfResidualScaleEnabledFlag() && !curScaleAlfParam.initMinMaxDone)
    {
      curScaleAlfParam.setMinMax(0, (1 << curScaleAlfParam.bitDepth) - 1);
      curScaleAlfParam.setGroupSize(curScaleAlfParam.groupShift);
      curScaleAlfParam.fillIdxCorr();
    }

    alfAddCorrect(m_classifier[classifierIdx], cs.getRecoBuf(), bufSrc, blkDst, curScaleAlfParam.idxCorr.data());
  }
#endif
}

void AdaptiveLoopFilter::copyFromFixedFilter(CodingStructure& cs, const Area& blkDst, ComponentID compID, int filterIdx)
{
  Pel* dst = cs.getRecoBuf().bufs[compID].bufAt(blkDst.pos());
  const ptrdiff_t dstStride = cs.getRecoBuf().bufs[compID].stride;
  Pel* src = m_fixedFilterPel[filterIdx].bufs[compID].bufAt(blkDst.pos());
  const ptrdiff_t srcStride = m_fixedFilterPel[filterIdx].bufs[compID].stride;

  for (int y = 0; y < blkDst.height; y++)
  {
    for (int x = 0; x < blkDst.width; x++)
    {
      dst[x] = src[x];
    }
    dst += dstStride;
    src += srcStride;
  }
}

void AdaptiveLoopFilter::deriveFixedFilterResultsCtuBoundary(AlfClassifier*** classifier, PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], const CPelBuf& srcLuma, const CPelBuf& srcLumaBeforeDb, const CPelBuf& srcF0, const Area& blkDst, const int bits, CodingStructure& cs, const ClpRng& clpRng, const Pel clippingValues[4], int qp, int fixedFilterSetIdx, int mappingDir[NUM_DIR_FIX][NUM_DIR_FIX], uint32_t** laplacian[NUM_DIRECTIONS], AlfMode* mode, int classifierIdx, PaddingInfo p, int64_t ***tempData)
{
  //blk
  int yPos = blkDst.pos().y;
  int xPos = blkDst.pos().x;
  int ctuIdx = ( yPos / m_maxCUHeight ) * m_numCTUsInWidth + ( xPos / m_maxCUWidth );

  int width = blkDst.size().width;
  int height = blkDst.size().height;
  int padSize = ALF_PADDING_SIZE_FIXED_RESULTS;
  int maxBoundaryNum = 8;
  int numSampleForSIMD = classifierIdx == 0 ? 16 : 8;

  int ctuStride = m_numCTUsInWidth;
  Area blkCur[8];
  bool isBoundaryValid[8] = { false }; //left, right, top, bottom, topleft, topright, bottomleft, bottomright
  bool isNeighborAvai[8] = { false }; //left, right, top, bottom, topleft, topright, bottomleft, bottomright

  isBoundaryValid[0] = xPos > 0 ? true : false;
  isBoundaryValid[1] = xPos + width < m_picWidth ? true : false;
  isBoundaryValid[2] = yPos > 0 ? true : false;
  isBoundaryValid[3] = yPos + height < m_picHeight ? true : false;
  isBoundaryValid[4] = isBoundaryValid[0] && isBoundaryValid[2];
  isBoundaryValid[5] = isBoundaryValid[1] && isBoundaryValid[2];
  isBoundaryValid[6] = isBoundaryValid[0] && isBoundaryValid[3];
  isBoundaryValid[7] = isBoundaryValid[1] && isBoundaryValid[3];

  Area blkZero = Area(xPos, yPos, 0, 0);
  int extraSize = numSampleForSIMD;

  blkCur[0] = isBoundaryValid[0] ? Area(xPos - extraSize, yPos, extraSize, height) : blkZero;
  blkCur[1] = isBoundaryValid[1] ? Area(xPos + width, yPos, extraSize, height) : blkZero;
  blkCur[2] = isBoundaryValid[2] ? Area(xPos, yPos - extraSize, width, extraSize) : blkZero;
  blkCur[3] = isBoundaryValid[3] ? Area(xPos, yPos + height, width, extraSize) : blkZero;
  blkCur[4] = isBoundaryValid[4] ? Area(xPos - extraSize, yPos - extraSize, extraSize, extraSize) : blkZero;
  blkCur[5] = isBoundaryValid[5] ? Area(xPos + width, yPos - extraSize, extraSize, extraSize) : blkZero;
  blkCur[6] = isBoundaryValid[6] ? Area(xPos - extraSize, yPos + height, extraSize, extraSize) : blkZero;
  blkCur[7] = isBoundaryValid[7] ? Area(xPos + width, yPos + height, extraSize, extraSize) : blkZero;

  isNeighborAvai[0] = isBoundaryValid[0] ? isAlfLumaOnline(mode[ctuIdx - 1]) : false;
  //isNeighborAvai[1] = isBoundaryValid[1] ? ctuEnableFlagLuma[ctuIdx + 1] && ctuEnableOnlineLuma[ctuIdx + 1] : false;
  isNeighborAvai[2] = isBoundaryValid[2] ? isAlfLumaOnline(mode[ctuIdx - ctuStride]) : false;
  //isNeighborAvai[3] = isBoundaryValid[3] ? ctuEnableFlagLuma[ctuIdx + ctuStride] && ctuEnableOnlineLuma[ctuIdx + ctuStride] : false;
  isNeighborAvai[4] = isBoundaryValid[4] ? isAlfLumaOnline(mode[ctuIdx - ctuStride - 1]) : false;
  isNeighborAvai[5] = isBoundaryValid[5] ? isAlfLumaOnline(mode[ctuIdx - ctuStride + 1])  : false;
  //isNeighborAvai[6] = isBoundaryValid[6] ? ctuEnableFlagLuma[ctuIdx + ctuStride - 1] && ctuEnableOnlineLuma[ctuIdx + ctuStride - 1] : false;
  //isNeighborAvai[7] = isBoundaryValid[7] ? ctuEnableFlagLuma[ctuIdx + ctuStride + 1] && ctuEnableOnlineLuma[ctuIdx + ctuStride + 1] : false;

  for (int boundaryIdx = 0; boundaryIdx < maxBoundaryNum; boundaryIdx++)
  {
    if (isBoundaryValid[boundaryIdx] && !isNeighborAvai[boundaryIdx])
    {
      if (boundaryIdx == 1)
      {
        m_ctuPadFlag[ctuIdx + 1] = m_ctuPadFlag[ctuIdx + 1] | 0x01;
      }
      else if (boundaryIdx == 3)
      {
        m_ctuPadFlag[ctuIdx + ctuStride] = m_ctuPadFlag[ctuIdx + ctuStride] | 0x02;
      }
      deriveFixedFilterResultsPerBlk(classifier, fixedFilterPel, srcLuma, srcLumaBeforeDb, srcF0, blkCur[boundaryIdx], bits, cs, clpRng, clippingValues, qp, fixedFilterSetIdx, m_mappingDir, laplacian, classifierIdx, tempData);
    }
  }

  int filterSetIdx = classifierIdx * NUM_FIX_CANDIDATES + fixedFilterSetIdx;

  const ptrdiff_t stride = fixedFilterPel[filterSetIdx].getBuf(COMPONENT_Y).stride;
  Pel* srcBuf = fixedFilterPel[filterSetIdx].getBuf(COMPONENT_Y).buf;

  if (!isBoundaryValid[0]) //left
  {
    Pel* src = srcBuf + yPos * stride + xPos;
    for (int y = 0; y < height; y++)
    {
      for (int x = 0; x < padSize; x++)
      {
#if JVET_AA0095_ALF_MIRRORED_PADDING
        src[-1 - x] = src[0 + x];
#else
        src[-1 - x] = src[0];
#endif
      }
      src += stride;
    }
  }

  if (!isBoundaryValid[1]) //right
  {
    Pel* src = srcBuf + yPos * stride + xPos + width - 1;
    for (int y = 0; y < height; y++)
    {
      for (int x = 0; x < padSize; x++)
      {
#if JVET_AA0095_ALF_MIRRORED_PADDING
        src[1 + x] = src[0 - x];
#else
        src[1 + x] = src[0];
#endif
      }
      src += stride;
    }
  }

  if (!isBoundaryValid[2]) //top
  {
    Pel* src = srcBuf + yPos * stride + xPos;
    for (int y = 0; y < padSize; y++)
    {
#if JVET_AA0095_ALF_MIRRORED_PADDING
      memcpy(src - (y + 1) * stride, src + (y) * stride, sizeof(Pel) * width);
#else
      memcpy(src - (y + 1) * stride, src, sizeof(Pel) * width);
#endif
    }
  }

  if (!isBoundaryValid[3]) // bottom
  {
    Pel* src = srcBuf + (yPos + height - 1) * stride + xPos;
    for (int y = 0; y < padSize; y++)
    {
#if JVET_AA0095_ALF_MIRRORED_PADDING
      memcpy(src + (y + 1) * stride, src - (y) * stride, sizeof(Pel) * width);
#else
      memcpy(src + (y + 1) * stride, src, sizeof(Pel) * width);
#endif
    }
  }

  if (!isBoundaryValid[4]) //topleft
  {
    if (isBoundaryValid[2])
    {
      Pel* src = srcBuf + (yPos - 1) * stride;
      for (int y = 0; y < extraSize; y++)
      {
        for (int x = 0; x < padSize; x++)
        {
#if JVET_AA0095_ALF_MIRRORED_PADDING
          src[-1 - x] = src[0 + x];
#else
          src[-1 - x] = src[0];
#endif
        }
        src -= stride;
      }
    }
    else
    {
      int numX = isBoundaryValid[0] ? extraSize : padSize;
      Pel* src = srcBuf + yPos * stride + xPos - numX;
      for (int y = 0; y < padSize; y++)
      {
#if JVET_AA0095_ALF_MIRRORED_PADDING
        memcpy(src - (y + 1) * stride, src + (y) * stride, sizeof(Pel) * numX);
#else
        memcpy(src - (y + 1) * stride, src, sizeof(Pel) * numX);
#endif
      }
    }
  }

  if (!isBoundaryValid[5]) //topright
  {
    if (isBoundaryValid[2])
    {
      Pel* src = srcBuf + (yPos - 1 )* stride + xPos + width - 1;
      for (int y = 0; y < extraSize; y++)
      {        
        for (int x = 0; x < padSize; x++)
        {
#if JVET_AA0095_ALF_MIRRORED_PADDING
          src[1 + x] = src[0 - x];
#else
          src[1 + x] = src[0];
#endif
        }
        src -= stride;
      }
    }
    else
    {   
      int numX = isBoundaryValid[1] ? extraSize : padSize;
      Pel* src = srcBuf + yPos * stride + xPos + width;
      for (int y = 0; y < padSize; y++)
      {
#if JVET_AA0095_ALF_MIRRORED_PADDING
        memcpy(src - (y + 1) * stride, src + (y) * stride, sizeof(Pel)* numX);
#else
        memcpy(src - (y + 1) * stride, src, sizeof(Pel)* numX);
#endif
      }
    }
  }

  if (!isBoundaryValid[6]) //bottomleft
  {
    if (isBoundaryValid[3])
    {
      Pel* src = srcBuf + (yPos + height) * stride + xPos;
      for (int y = 0; y < extraSize; y++)
      {
        for (int x = 0; x < padSize; x++)
        {
#if JVET_AA0095_ALF_MIRRORED_PADDING
          src[-1 - x] = src[0 + x];
#else
          src[-1 - x] = src[0];
#endif
        }
        src += stride;
      }
    }
    else
    {
      int numX = isBoundaryValid[0] ? extraSize : padSize;
      Pel* src = srcBuf + (yPos + height - 1 ) * stride + xPos - numX;
      for (int y = 0; y < padSize; y++)
      {
#if JVET_AA0095_ALF_MIRRORED_PADDING
        memcpy(src + (y + 1) * stride, src - (y) * stride, sizeof(Pel) * numX);
#else
        memcpy(src + (y + 1) * stride, src, sizeof(Pel) * numX);
#endif
      }
    }
  }

  if (!isBoundaryValid[7]) //bottomright
  {
    if (isBoundaryValid[3])
    {
      Pel* src = srcBuf + (yPos + height) * stride + xPos + width - 1;
      for (int y = 0; y < extraSize; y++)
      {
        for (int x = 0; x < padSize; x++)
        {
#if JVET_AA0095_ALF_MIRRORED_PADDING
          src[1 + x] = src[0 - x];
#else
          src[1 + x] = src[0];
#endif
        }
        src += stride;
      }
    }
    else
    {
      int numX = isBoundaryValid[1] ? extraSize : padSize;
      Pel* src = srcBuf + (yPos + height - 1) * stride + xPos + width;
      for (int y = 0; y < padSize; y++)
      {
#if JVET_AA0095_ALF_MIRRORED_PADDING
        memcpy(src + (y + 1) * stride, src - (y) * stride, sizeof(Pel)* numX);
#else
        memcpy(src + (y + 1) * stride, src, sizeof(Pel)* numX);
#endif
      }
    }
  }
}

void AdaptiveLoopFilter::deriveFixedFilterResultsPerBlk(AlfClassifier*** classifier, PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], const CPelBuf& srcLuma, const CPelBuf& srcLumaBeforeDb, const CPelBuf& srcF0, const Area& blkCur, const int bits, CodingStructure& cs, const ClpRng& clpRng, const Pel clippingValues[4], int qp, int fixedFilterSetIdx, int mappingDir[NUM_DIR_FIX][NUM_DIR_FIX], uint32_t** laplacian[NUM_DIRECTIONS], const int classifierIdx, int64_t ***tempData)
{
  bool useSimd = (blkCur.size().width % 8 == 0) && (blkCur.size().height % 2 == 0) ? true : false;

  int fixedFiltSetIndMin = (qp - 22) / 4;
  int fixedFiltSetIndMax = (qp - 18) / 4;
  if (fixedFiltSetIndMin <= 0)
  {
    fixedFiltSetIndMin = 0;
    fixedFiltSetIndMax = 1;
  }

  if (fixedFiltSetIndMax > (NUM_SETS_FIXED_FILTERS - 1))
  {
    fixedFiltSetIndMin = NUM_SETS_FIXED_FILTERS - 2;
    fixedFiltSetIndMax = NUM_SETS_FIXED_FILTERS - 1;
  }

  int targetFixedFilterSetInd = fixedFilterSetIdx == 0 ? fixedFiltSetIndMin : fixedFiltSetIndMax;
  if (classifierIdx == 0)
  {
    if (useSimd)
    {
      m_deriveVariance(srcLuma, blkCur, blkCur, laplacian, bits, tempData);
      m_deriveClassificationLaplacian(srcLuma, blkCur, blkCur, laplacian, ALF_CLASSIFIER_FL);
      m_calcClass0(classifier[0], blkCur, blkCur, usedWindowIdx[0], 1, NUM_DIR_FIX, NUM_ACT_FIX, bits, 2, mappingDir, laplacian);
      alfFixedFilterBlk(classifier[0], srcLuma, blkCur, blkCur, srcLumaBeforeDb, srcF0, m_fixedFilterPel, classifierIdx * NUM_FIX_CANDIDATES + fixedFilterSetIdx, m_picWidth, targetFixedFilterSetInd, classifierIdx, clpRng, clippingValues, COMPONENT_Y);
      m_deriveClassificationLaplacianBig(blkCur, laplacian);
      m_calcClass0(classifier[ALF_NUM_CLASSIFIER], blkCur, blkCur, usedWindowIdx[1], 1, NUM_DIR_FIX, NUM_ACT_FIX, bits, 2, mappingDir, laplacian);
    }
    else
    {
      deriveVariance(srcLuma, blkCur, blkCur, laplacian, bits, tempData);
      deriveClassificationLaplacian(srcLuma, blkCur, blkCur, laplacian, ALF_CLASSIFIER_FL);
      calcClass0Var(classifier[0], blkCur, blkCur, usedWindowIdx[0], 1, NUM_DIR_FIX, NUM_ACT_FIX, bits, 2, mappingDir, laplacian);
      alfFixedFilterBlkNonSimd(classifier[0], srcLuma, blkCur, blkCur, srcLumaBeforeDb, srcF0, m_fixedFilterPel, classifierIdx * NUM_FIX_CANDIDATES + fixedFilterSetIdx, m_picWidth, targetFixedFilterSetInd, classifierIdx, clpRng, clippingValues, COMPONENT_Y);
      deriveClassificationLaplacianBig(blkCur, laplacian);
      calcClass0Var(classifier[ALF_NUM_CLASSIFIER], blkCur, blkCur, usedWindowIdx[1], 1, NUM_DIR_FIX, NUM_ACT_FIX, bits, 2, mappingDir, laplacian);
    }
  }
  else
  {
    if (useSimd)
    {
      alfFixedFilterBlk(classifier[ALF_NUM_CLASSIFIER], srcLuma, blkCur, blkCur, srcLumaBeforeDb, srcF0, m_fixedFilterPel, classifierIdx * NUM_FIX_CANDIDATES + fixedFilterSetIdx, m_picWidth, targetFixedFilterSetInd, classifierIdx, clpRng, clippingValues, COMPONENT_Y);
    }
    else
    {
      alfFixedFilterBlkNonSimd(classifier[ALF_NUM_CLASSIFIER], srcLuma, blkCur, blkCur, srcLumaBeforeDb, srcF0, m_fixedFilterPel, classifierIdx * NUM_FIX_CANDIDATES + fixedFilterSetIdx, m_picWidth, targetFixedFilterSetInd, classifierIdx, clpRng, clippingValues, COMPONENT_Y);
    }
  }
}
#endif

#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS || JVET_AE0139_ALF_IMPROVED_FIXFILTER
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
void AdaptiveLoopFilter::calcClassNew( AlfClassifier **classifier, const Area &blkDst, const Area &curBlk, const CPelBuf& srcLuma, int subBlkSize, AlfClassifier **classifier0, int classifierIdx, int bitDepth
#if JVET_AD0222_ALF_RESI_CLASS
  , const CPelBuf& srcLumaResi, uint32_t **buffer
#endif
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION
  , AlfClassifier ** classifierCodingInfo
#endif
)
{
#if JVET_X0071_ALF_BAND_CLASSIFIER && JVET_AD0222_ALF_RESI_CLASS
  if (classifierIdx == ALF_CLASSIFIER_INDEX_BAND)
#endif
  {
#if JVET_X0071_ALF_BAND_CLASSIFIER
    const Pel* src = srcLuma.buf;
    const ptrdiff_t stride = srcLuma.stride;
    const ptrdiff_t yOffset = blkDst.pos().y * stride;
    const Pel *src0 = &src[yOffset];
    const Pel *src1 = &src[yOffset + stride];
    const ptrdiff_t stride2 = 2 * stride;
    for (int i = 0; i < blkDst.height; i += subBlkSize)
    {
      for (int j = 0; j < blkDst.width; j += subBlkSize)
      {
        int xOffset = blkDst.pos().x + j;
        const Pel *pY0 = src0 + xOffset;
        const Pel *pY1 = src1 + xOffset;
        int sum = pY0[0] + pY0[1] + pY1[0] + pY1[1];
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION
        int boundShift = classifierCodingInfo[curBlk.y + i][curBlk.x + j ] >> 1;

        int classIdx = 0;
        if( boundShift == 0 )
        {
          classIdx = ( sum * 12 ) >> (bitDepth + 2);
        }
        else
        {
          classIdx = 12 + (( sum * 12 ) >> (bitDepth + 2));
        }
#else
        int classIdx = (sum * MAX_NUM_ALF_CLASSES) >> (bitDepth + 2);
#endif
        for (int ii = curBlk.y + i; ii < curBlk.y + i + subBlkSize; ii++)
        {
          for (int jj = curBlk.x + j; jj < curBlk.x + j + subBlkSize; jj++)
          {
            classifier[ii][jj] = classIdx << 2;
          }
        }
      }
      src0 += stride2;
      src1 += stride2;
    }
#endif
  }
#if JVET_AD0222_ALF_RESI_CLASS && JVET_X0071_ALF_BAND_CLASSIFIER
  else if (classifierIdx == ALF_CLASSIFIER_INDEX_RESI)
#endif
  {
#if JVET_AD0222_ALF_RESI_CLASS
    const Pel *src = srcLumaResi.buf;
    const ptrdiff_t  stride = srcLumaResi.stride;
    const ptrdiff_t  yOffset = blkDst.pos().y * stride;
    const Pel *src0 = &src[yOffset];
    const ptrdiff_t  stride2 = stride * 2;
    const Pel *srcUp = src0 - ALF_PADDING_SIZE_PRED * stride + blkDst.pos().x - ALF_PADDING_SIZE_PRED;
    const Pel *srcDn = srcUp + stride;
    //2x2 sum
    for (int i = 0; i < blkDst.height + ALF_PADDING_SIZE_PRED * 2; i += 2)
    {
      for (int j = 0; j < blkDst.width + ALF_PADDING_SIZE_PRED * 2; j += 2)
      {
        buffer[i >> 1][j >> 1] = abs(srcUp[j]) + abs(srcUp[j + 1]) + abs(srcDn[j]) + abs(srcDn[j + 1]);
      }
      srcUp += stride2;
      srcDn += stride2;
    }
    //2x4 sum
    for (int i = 0; i < (blkDst.height + ALF_PADDING_SIZE_PRED * 2) >> 1; i++)
    {
      for (int j = 0; j < ((blkDst.width + ALF_PADDING_SIZE_PRED * 2) >> 1) - 1; j++)
      {
        buffer[i][j] = buffer[i][j] + buffer[i][j + 1];
      }
    }
    //4x4 sum
    for (int i = 0; i < ((blkDst.height + ALF_PADDING_SIZE_PRED * 2) >> 1) - 1; i++)
    {
      for (int j = 0; j < ((blkDst.width + ALF_PADDING_SIZE_PRED * 2) >> 1) - 1; j++)
      {
        buffer[i][j] = buffer[i][j] + buffer[i + 1][j];
      }
    }
    for (int i = 0; i < blkDst.height; i += subBlkSize)
    {
      for (int j = 0; j < blkDst.width; j += subBlkSize)
      {
        int i2 = i >> 1;
        int j2 = j >> 1;
        int sum = buffer[i2][j2] + buffer[i2][j2 + 2] + buffer[i2 + 2][j2] + buffer[i2 + 2][j2 + 2];
        int shiftOffset = ALF_RESI_SHIFT_OFFSET;
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION
        int boundShift = classifierCodingInfo[curBlk.y + i][curBlk.x + j] >> 1;

        int classIdx = sum >> (bitDepth - shiftOffset);
        // Merge Neighbor Class, Then Clip
        classIdx >>= 1;
        if( boundShift == 0)
        {
          if( classIdx > 12 - 1)
          {
            classIdx = 12 - 1;
          }
        }
        else
        {
          if( classIdx > 12 - 1)
          {
            classIdx = 12 - 1;
          }
          classIdx +=  12;
        }
#else
        int classIdx = sum >> (bitDepth - shiftOffset);
        if (classIdx > 24)
        {
          classIdx = 24;
        }
#endif
        for (int ii = curBlk.y + i; ii < curBlk.y + i + subBlkSize; ii++)
        {
          for (int jj = curBlk.x + j; jj < curBlk.x + j + subBlkSize; jj++)
          {
            classifier[ii][jj] = classIdx << 2;
          }
        }
      }
    }
#endif
  }
#if JVET_AD0222_ALF_RESI_CLASS && JVET_X0071_ALF_BAND_CLASSIFIER
  else
  {
    CHECK(1, "not supported");
  }
#endif
}
#endif
void AdaptiveLoopFilter::paddingFixedFilterResultsPic(PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], const int fixedFilterSetIdx, ComponentID compID)
{
  int padSize = isLuma(compID) ? ALF_PADDING_SIZE_FIXED_RESULTS : ALF_PADDING_SIZE_FIXED_RESULTS_CHROMA;
#if JVET_AA0095_ALF_MIRRORED_PADDING
  fixedFilterPel[fixedFilterSetIdx].get(compID).mirrorBorderPel(padSize);
#else
  fixedFilterPel[fixedFilterSetIdx].get(compID).extendBorderPel(padSize);
#endif
}

void AdaptiveLoopFilter::deriveFixedFilterResultsBlk(AlfClassifier*** classifier, const CPelBuf& srcLuma, const CPelBuf& srcLumaBeforeDb, const CPelBuf& srcF0, const Area& blkDst, const Area& blk, const int bits, CodingStructure& cs, const ClpRng& clpRng, const Pel clippingValues[4], int qp, int winIdx, int fixedFilterSetIdx)
{
  int fixedFiltSetIndMin = (qp - 22) / 4;
  int fixedFiltSetIndMax = (qp - 18) / 4;

  if (fixedFiltSetIndMin <= 0)
  {
    fixedFiltSetIndMin = 0;
    fixedFiltSetIndMax = 1;
  }

  if (fixedFiltSetIndMax > (NUM_SETS_FIXED_FILTERS - 1))
  {
    fixedFiltSetIndMin = NUM_SETS_FIXED_FILTERS - 2;
    fixedFiltSetIndMax = NUM_SETS_FIXED_FILTERS - 1;
  }

  int targetFixedFilterSetInd = fixedFilterSetIdx == 0 ? fixedFiltSetIndMin : (fixedFilterSetIdx == 1 ? fixedFiltSetIndMax : -1);

  int fixedFiltInd = winIdx * NUM_FIX_CANDIDATES;
  for (int fixedFiltSetInd = fixedFiltSetIndMin; fixedFiltSetInd <= fixedFiltSetIndMax; fixedFiltSetInd++)
  {
    if(targetFixedFilterSetInd == -1 || targetFixedFilterSetInd == fixedFiltSetInd)
    {
      alfFixedFilterBlk(winIdx == 0 ? classifier[0] : classifier[ALF_NUM_CLASSIFIER], srcLuma, blk, blkDst, srcLumaBeforeDb, srcF0, m_fixedFilterPel, fixedFiltInd, m_picWidth, fixedFiltSetInd, winIdx, clpRng, clippingValues, COMPONENT_Y);
    }
    fixedFiltInd++;
  }
}
void AdaptiveLoopFilter::deriveFixedFilterResults(AlfClassifier*** classifier, const CPelBuf& srcLuma, const CPelBuf& srcLumaBeforeDb, const CPelBuf& srcF0, const Area& blkDst, const Area& blk, CodingStructure& cs, int winIdx, int fixedFilterSetIdx)
{
  if (cs.slice->getCuQpDeltaSubdiv())
  {
    UnitArea curArea(cs.area.chromaFormat, blkDst);
    for (auto& currCU : cs.traverseCUs(curArea, ChannelType::LUMA))
    {
      deriveFixedFilterResultsBlk(classifier, srcLuma, srcLumaBeforeDb, srcF0, Area(currCU.lumaPos().x, currCU.lumaPos().y, currCU.lwidth(), currCU.lheight()), Area(currCU.lumaPos().x, currCU.lumaPos().y, currCU.lwidth(), currCU.lheight()), m_inputBitDepth[ChannelType::LUMA], cs, m_clpRngs.comp[COMPONENT_Y], m_alfClippingValues[ChannelType::LUMA].data(), currCU.qp, winIdx, fixedFilterSetIdx);
    }
  }
  else
  {
    deriveFixedFilterResultsBlk(classifier, srcLuma, srcLumaBeforeDb, srcF0, blkDst, blk, m_inputBitDepth[ChannelType::LUMA], cs, m_clpRngs.comp[COMPONENT_Y], m_alfClippingValues[ChannelType::LUMA].data(), cs.slice->getSliceQp(), winIdx, fixedFilterSetIdx);
  }
}


void AdaptiveLoopFilter::deriveClassificationAndFixFilterResultsBlk( AlfClassifier*** classifier, PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], bool useFixedFilter, const CPelBuf& srcLuma
#if JVET_AD0222_ALF_RESI_CLASS
  , const CPelBuf& srcResiLuma
#endif
  , const CPelBuf& srcLumaBeforeDb, const uint8_t ctuPadFlag, const Area& blkDst, const Area& blk, const int bits, CodingStructure& cs, const ClpRng& clpRng, const Pel clippingValues[4], int qp, int fixedFilterSetIdx, int mappingDir[NUM_DIR_FIX][NUM_DIR_FIX], uint32_t** laplacian[NUM_DIRECTIONS], const int classifierIdx,
#if JVET_AD0222_ALF_RESI_CLASS || JVET_X0071_ALF_BAND_CLASSIFIER
  const int multipleClassifierIdx,
#endif
  int64_t*** tempData )
{
  if( useFixedFilter )
  {
    m_deriveVariance(srcLuma, blkDst, blk, laplacian, bits, tempData);
  }
  m_deriveClassificationLaplacian(srcLuma, blkDst, blk, laplacian, ALF_CLASSIFIER_FL);

  int fixedFiltSetIndMin = (qp - 22) / 4;
  int fixedFiltSetIndMax = (qp - 18) / 4;
  if (fixedFiltSetIndMin <= 0)
  {
    fixedFiltSetIndMin = 0;
    fixedFiltSetIndMax = 1;
  }

  if (fixedFiltSetIndMax > (NUM_SETS_FIXED_FILTERS - 1))
  {
    fixedFiltSetIndMin = NUM_SETS_FIXED_FILTERS - 2;
    fixedFiltSetIndMax = NUM_SETS_FIXED_FILTERS - 1;
  }

  int targetFixedFilterSetInd = fixedFilterSetIdx == 0 ? fixedFiltSetIndMin : (fixedFilterSetIdx == 1 ? fixedFiltSetIndMax : -1);
  int fixedFiltInd = 0;
  for( int dirWindSize = 0; dirWindSize < NUM_FIX_CLASSIFIER; dirWindSize++ )
  {
    int storeIdx = dirWindSize == 0 ? 0 : ALF_NUM_CLASSIFIER;
    bool reuse = false;
    for( int fixedFiltSetInd = fixedFiltSetIndMin; fixedFiltSetInd <= fixedFiltSetIndMax; fixedFiltSetInd++)
    {
      if( dirWindSize == classifierIdx || classifierIdx == -1 )
      {
        if (fixedFiltSetInd == targetFixedFilterSetInd || targetFixedFilterSetInd == -1)
        {
          if (!reuse)
          {
            if (dirWindSize > 0)
            {
              m_deriveClassificationLaplacianBig(blk, laplacian);
            }

            if (useFixedFilter)
            {
              m_calcClass0(classifier[storeIdx], blkDst, blk, usedWindowIdx[dirWindSize], 1, NUM_DIR_FIX, NUM_ACT_FIX, bits, 2, mappingDir, laplacian);
            }
            reuse = true;
          }

          int xShift = 0;
          int yShift = 0;
          if (ctuPadFlag > 0)
          {
            if (dirWindSize == 0)
            {
              if (ctuPadFlag & 0x01)
              {
                xShift = 16;
              }
              if (ctuPadFlag & 0x02)
              {
                yShift = 16;
              }
            }
            else
            {
              if (ctuPadFlag & 0x01)
              {
                xShift = 8;
              }
              if (ctuPadFlag & 0x02)
              {
                yShift = 8;
              }
            }
          }

          Area blkDstNew(blkDst.x + xShift, blkDst.y + yShift, blkDst.width - xShift, blkDst.height - yShift);
          Area blkNew(blk.x + xShift, blk.y + yShift, blk.width - xShift, blk.height - yShift);
          if (dirWindSize == 0 && useFixedFilter)
          {
            alfFixedFilterBlk(classifier[storeIdx], srcLuma, blkNew, blkDstNew, srcLumaBeforeDb, CPelBuf(), m_fixedFilterPel, fixedFiltInd, m_picWidth, fixedFiltSetInd, dirWindSize, clpRng, clippingValues, COMPONENT_Y);
          }
        }        
      }
      fixedFiltInd++;
    }
  }

  if( classifierIdx == -1 )
  {
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
    if (multipleClassifierIdx == ALF_NUM_CLASSIFIER || multipleClassifierIdx == 0)
    {
#endif
      m_calcClass1(classifier[0], blkDst, Area(blk.pos().x, blk.pos().y, blk.width, blk.height), 5, 0, 5, 5, bits, 2,
        mappingDir, laplacian);
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION
      m_textureClassMapping(classifier[0], blkDst, 0, 2, m_classifierCodingInfo);
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
    }
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
    for (int curClassifierIdx = 1; curClassifierIdx < ALF_NUM_CLASSIFIER; curClassifierIdx++)
    {
      if (multipleClassifierIdx == ALF_NUM_CLASSIFIER || curClassifierIdx == multipleClassifierIdx)
      {
#if JVET_AD0222_ALF_RESI_CLASS
        if (multipleClassifierIdx == ALF_NUM_CLASSIFIER && curClassifierIdx == ALF_CLASSIFIER_INDEX_RESI && cs.slice->isIntra())
        {
          continue;
        }
#endif
        m_calcClass2(classifier[curClassifierIdx], blk, Area(blkDst.pos().x, blkDst.pos().y, blkDst.width, blkDst.height), srcLuma, 2, classifier[0], curClassifierIdx, bits
#if JVET_AD0222_ALF_RESI_CLASS
          , srcResiLuma, laplacian[0]
#endif
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION
          , m_classifierCodingInfo
#endif
        );
      }
    }
#endif
  }
}
#endif

#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
void AdaptiveLoopFilter::alfReconChroma(CodingStructure &cs, ComponentID compID, AlfMode m, const Area& blkSrc, const Area& blkDst, PelUnitBuf& bufSrc, PaddingInfo paddingInfo, bool &padDone, bool decoder)
{
  int8_t altIdx = m - AlfMode::CHROMA0;
  bool useFixedFilter = m_filterTypeApsChroma == ALF_FILTER_9_FIX;
  int fixedFilterSetIdx = cs.slice->getAlfFixedFilterSetIndex(compID);
  PelUnitBuf bufDb = useFixedFilter ? padSubBuf(cs, m_tempBufBeforeDb, m_tempBufBeforeDb2, m_chromaFormat, paddingInfo, padDone) : PelUnitBuf();
  if (padDone)
  {
    padDone = true;
  }
  PelUnitBuf bufF0;

  if( useFixedFilter )
  {
    if( decoder )
    {
      deriveFixedFilterChroma(m_classifier, m_fixedFilterPel, bufSrc, bufDb, blkDst, blkSrc, cs, compID);
      deriveFixedFilterResultsCtuBoundaryChroma( m_classifier, m_fixedFilterPel, bufSrc.get(compID), bufDb.get(compID), blkDst, m_inputBitDepth[ChannelType::CHROMA], cs, m_clpRngs.comp[compID], m_alfClippingValues[ChannelType::CHROMA].data(), cs.slice->getSliceQp(), fixedFilterSetIdx, m_mappingDir, m_laplacian, m_modes[compID], compID, paddingInfo, m_tempData);     
    }    

    bufF0 = padSubBuf(cs, m_fixedFilterPel[fixedFilterSetIdx], m_tempBufFixedFilter[0], m_chromaFormat, paddingInfo, false);
  }

  alfFiltering( m_classifier[0], cs.getRecoBuf(), bufDb, bufSrc, blkDst, blkSrc, compID, m_chromaCoeffFinal[altIdx], m_chromaClipValsFinal[altIdx], m_clpRngs.comp[compID], cs 
#if JVET_AI0084_ALF_RESIDUALS_SCALING
    , false
#endif
    , m_filterTypeApsChroma, bufF0, PelUnitBuf()
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
    , PelUnitBuf()
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
    , PelUnitBuf()
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
    , COEFF_SCALE_BITS
#endif
  );
}

void AdaptiveLoopFilter::deriveFixFilterResultsBlkChroma(AlfClassifier*** classifier, PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], const CPelBuf& src, const CPelBuf& srcBeforeDb, const Area& blkDst, const Area& blk, const int bits, CodingStructure& cs, const ClpRng& clpRng, const Pel clippingValues[4], int qp, int fixedFilterSetIdx, int mappingDir[NUM_DIR_FIX][NUM_DIR_FIX], uint32_t** laplacian[NUM_DIRECTIONS], ComponentID compID, int64_t ***tempData)
{
  m_deriveVariance(src, blkDst, blk, laplacian, bits, tempData);
  m_deriveClassificationLaplacian(src, blkDst, blk, laplacian, ALF_CLASSIFIER_FL_CHROMA);
  m_calcClass0(classifier[ALF_NUM_CLASSIFIER], blkDst, blk, ALF_CLASSIFIER_FL_CHROMA + 10, 1, NUM_DIR_FIX, NUM_ACT_FIX, bits, 2, mappingDir, laplacian);

  int fixedFiltSetIndMin = (qp - 22) / 4;
  int fixedFiltSetIndMax = (qp - 18) / 4;
  if (fixedFiltSetIndMin <= 0)
  {
    fixedFiltSetIndMin = 0;
    fixedFiltSetIndMax = 1;
  }

  if (fixedFiltSetIndMax > (NUM_SETS_FIXED_FILTERS - 1))
  {
    fixedFiltSetIndMin = NUM_SETS_FIXED_FILTERS - 2;
    fixedFiltSetIndMax = NUM_SETS_FIXED_FILTERS - 1;
  }

  int targetFixedFilterSetInd = fixedFilterSetIdx == 0 ? fixedFiltSetIndMin : (fixedFilterSetIdx == 1 ? fixedFiltSetIndMax : -1);
  int fixedFiltInd = 0;

  for (int fixedFiltSetInd = fixedFiltSetIndMin; fixedFiltSetInd <= fixedFiltSetIndMax; fixedFiltSetInd++)
  {
    if (fixedFiltSetInd == targetFixedFilterSetInd || targetFixedFilterSetInd == -1)
    {
      //todo check chroma fixed filter classifier storage
      alfFixedFilterBlk(classifier[ALF_NUM_CLASSIFIER], src, blk, blkDst, srcBeforeDb, CPelBuf(), fixedFilterPel, fixedFiltInd, m_picWidth, fixedFiltSetInd, 0, clpRng, clippingValues, compID);
    }
    fixedFiltInd++;
  }
}

void AdaptiveLoopFilter::deriveFixedFilterChroma(AlfClassifier*** classifier, PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], const PelUnitBuf& src, const PelUnitBuf& srcBeforeDb, const Area& blkDst, const Area& blk, CodingStructure& cs, ComponentID compID)
{
  if (cs.slice->getCuQpDeltaSubdiv())
  {
    UnitArea curArea(cs.area.chromaFormat, blkDst);
    ChannelType ch = CS::isDualITree(cs) ? ChannelType::CHROMA : ChannelType::LUMA;
    for (auto& currCU : cs.traverseCUs(curArea, ch))
    {
      for (int compIdx = 1; compIdx < MAX_NUM_COMPONENT; compIdx++)
      {
        ComponentID curCompID = (ComponentID)compIdx;
        if (curCompID != compID && compID != MAX_NUM_COMPONENT)
        {
          continue;
        }
        deriveFixFilterResultsBlkChroma(classifier, fixedFilterPel, src.get(curCompID), srcBeforeDb.get(curCompID), currCU.blocks[curCompID], currCU.blocks[curCompID], m_inputBitDepth[ChannelType::CHROMA], cs, m_clpRngs.comp[curCompID], m_alfClippingValues[ChannelType::CHROMA].data(), currCU.qp, cs.slice->getAlfFixedFilterSetIndex(curCompID), m_mappingDir, m_laplacian, curCompID, m_tempData);
      }
    }
  }
  else
  {
    int height = blk.pos().y + blk.height;
    int width = blk.pos().x + blk.width;
    int qp[2] = { cs.slice->getSliceQp() + cs.slice->getSliceChromaQpDelta(COMPONENT_Cb), cs.slice->getSliceQp() + cs.slice->getSliceChromaQpDelta(COMPONENT_Cr) };
    int blkSize = m_CLASSIFICATION_BLK_SIZE;
    for (int i = blk.pos().y; i < height; i += blkSize)
    {
      int nHeight = std::min(i + blkSize, height) - i;

      for (int j = blk.pos().x; j < width; j += blkSize)
      {
        int nWidth = std::min(j + blkSize, width) - j;
        for (int compIdx = 1; compIdx < MAX_NUM_COMPONENT; compIdx++)
        {
          ComponentID curCompID = (ComponentID)compIdx;
          if (curCompID != compID && compID != MAX_NUM_COMPONENT)
          {
            continue;
          }
          deriveFixFilterResultsBlkChroma(classifier, fixedFilterPel, src.get(curCompID), srcBeforeDb.get(curCompID), Area(j - blk.pos().x + blkDst.pos().x, i - blk.pos().y + blkDst.pos().y, nWidth, nHeight), Area(j, i, nWidth, nHeight), m_inputBitDepth[ChannelType::CHROMA], cs, m_clpRngs.comp[curCompID], m_alfClippingValues[ChannelType::CHROMA].data(), qp[compIdx - 1], cs.slice->getAlfFixedFilterSetIndex(curCompID), m_mappingDir, m_laplacian, curCompID, m_tempData);
        }
      }
    }
  }
}

void AdaptiveLoopFilter::deriveFixedFilterResultsPerBlkChroma(AlfClassifier*** classifier, PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], const CPelBuf& src, const CPelBuf& srcBeforeDb, const Area& blk, const int bits, CodingStructure& cs, const ClpRng& clpRng, const Pel clippingValues[4], int qp, int fixedFilterSetIdx, int mappingDir[NUM_DIR_FIX][NUM_DIR_FIX], uint32_t** laplacian[NUM_DIRECTIONS], ComponentID compID, int64_t*** tempData)
{
  bool useSimd = (blk.size().width % 8 == 0) && (blk.size().height % 2 == 0) ? true : false;

  int fixedFiltSetIndMin = (qp - 22) / 4;
  int fixedFiltSetIndMax = (qp - 18) / 4;
  if (fixedFiltSetIndMin <= 0)
  {
    fixedFiltSetIndMin = 0;
    fixedFiltSetIndMax = 1;
  }

  if (fixedFiltSetIndMax > (NUM_SETS_FIXED_FILTERS - 1))
  {
    fixedFiltSetIndMin = NUM_SETS_FIXED_FILTERS - 2;
    fixedFiltSetIndMax = NUM_SETS_FIXED_FILTERS - 1;
  }

  int targetFixedFilterSetInd = fixedFilterSetIdx == 0 ? fixedFiltSetIndMin : fixedFiltSetIndMax;

  if (useSimd)
  {
    m_deriveVariance(src, blk, blk, laplacian, bits, tempData);
    m_deriveClassificationLaplacian(src, blk, blk, laplacian, ALF_CLASSIFIER_FL_CHROMA);
    m_calcClass0(classifier[ALF_NUM_CLASSIFIER], blk, blk, ALF_CLASSIFIER_FL_CHROMA + 10, 1, NUM_DIR_FIX, NUM_ACT_FIX, bits, 2, mappingDir, laplacian);
    alfFixedFilterBlk(classifier[ALF_NUM_CLASSIFIER], src, blk, blk, srcBeforeDb, CPelBuf(), fixedFilterPel, fixedFilterSetIdx, m_picWidth, targetFixedFilterSetInd, 0, clpRng, clippingValues, compID);
  }
  else
  {
    deriveVariance(src, blk, blk, laplacian, bits, tempData);
    deriveClassificationLaplacian(src, blk, blk, laplacian, ALF_CLASSIFIER_FL_CHROMA);
    calcClass0Var(classifier[ALF_NUM_CLASSIFIER], blk, blk, ALF_CLASSIFIER_FL_CHROMA + 10, 1, NUM_DIR_FIX, NUM_ACT_FIX, bits, 2, mappingDir, laplacian);
    alfFixedFilterBlkNonSimd(classifier[ALF_NUM_CLASSIFIER], src, blk, blk, srcBeforeDb, CPelBuf(), fixedFilterPel, fixedFilterSetIdx, m_picWidth, targetFixedFilterSetInd, 0, clpRng, clippingValues, compID);
  }
}

void AdaptiveLoopFilter::deriveFixedFilterResultsCtuBoundaryChroma(AlfClassifier*** classifier, PelStorage fixedFilterPel[NUM_FIX_SETS_STORAGE], const CPelBuf& src, const CPelBuf& srcBeforeDb, const Area& blkDst, const int bits, CodingStructure& cs, const ClpRng& clpRng, const Pel clippingValues[4], int qp, int fixedFilterSetIdx, int mappingDir[NUM_DIR_FIX][NUM_DIR_FIX], uint32_t** laplacian[NUM_DIRECTIONS], AlfMode *modes, ComponentID compID, PaddingInfo p, int64_t ***tempData)
{
  //todo virtual boundary padding
  //Ctu Info
  const int chromaScaleX = getComponentScaleX( compID, m_chromaFormat );
  const int chromaScaleY = getComponentScaleY( compID, m_chromaFormat );
  int yPos = blkDst.pos().y;
  int xPos = blkDst.pos().x;
  int ctuIdx = ( (yPos << chromaScaleY) / m_maxCUHeight ) * m_numCTUsInWidth + ( (xPos << chromaScaleX)/ m_maxCUWidth );
  int width = blkDst.size().width;
  int height = blkDst.size().height;
  int maxBoundaryNum = 4;
  int ctuStride = m_numCTUsInWidth;
  Area blkCur[4];
  bool isBoundaryValid[4] = {false}; //left, right, top, bottom
  bool isNeighborAvai[4] = {false}; //left, right, top, bottom

  isBoundaryValid[0] = xPos > 0 ? true : false;
  isBoundaryValid[1] = xPos + width < m_picWidthChroma ? true : false;
  isBoundaryValid[2] = yPos > 0 ? true : false;
  isBoundaryValid[3] = yPos + height < m_picHeightChroma ? true : false;

  Area blkZero = Area(xPos, yPos, 0, 0);

  blkCur[0] = isBoundaryValid[0] ? Area(xPos - ALF_PADDING_SIZE_FIXED_RESULTS_CHROMA, yPos, ALF_PADDING_SIZE_FIXED_RESULTS_CHROMA, height) : blkZero;
  blkCur[1] = isBoundaryValid[1] ? Area(xPos + width  , yPos, ALF_PADDING_SIZE_FIXED_RESULTS_CHROMA, height) : blkZero;
  blkCur[2] = isBoundaryValid[2] ? Area(xPos, yPos - ALF_PADDING_SIZE_FIXED_RESULTS_CHROMA, width, ALF_PADDING_SIZE_FIXED_RESULTS_CHROMA) : blkZero;
  blkCur[3] = isBoundaryValid[3] ? Area(xPos, yPos + height, width, ALF_PADDING_SIZE_FIXED_RESULTS_CHROMA) : blkZero;

  isNeighborAvai[0] = isBoundaryValid[0] ? modes[ctuIdx - 1] != AlfMode::OFF: false;
  isNeighborAvai[1] = false;
  isNeighborAvai[2] = isBoundaryValid[2] ? modes[ctuIdx - ctuStride] != AlfMode::OFF : false;
  isNeighborAvai[3] = false;

  for(int boundaryIdx = 0; boundaryIdx < maxBoundaryNum; boundaryIdx++)
  {
    if(isBoundaryValid[boundaryIdx] && !isNeighborAvai[boundaryIdx])
    {
      deriveFixedFilterResultsPerBlkChroma(classifier, fixedFilterPel, src, srcBeforeDb, blkCur[boundaryIdx], bits, cs, clpRng, clippingValues, qp, fixedFilterSetIdx, m_mappingDir, laplacian, compID, tempData);
    }
  }

  const ptrdiff_t stride = fixedFilterPel[fixedFilterSetIdx].getBuf(compID).stride;

  if( !isBoundaryValid[0] ) //left
  {
    Pel* src = fixedFilterPel[fixedFilterSetIdx].getBuf(compID).buf + yPos * stride + xPos;
    for(int y = 0; y < height; y++)
    {
      for(int x = 0; x < ALF_PADDING_SIZE_FIXED_RESULTS_CHROMA; x++)
      {
#if JVET_AA0095_ALF_MIRRORED_PADDING
        src[-1 - x] = src[0 + x];
#else
        src[-1 - x] = src[0];
#endif
      }
      src += stride;
    }
  }

  if( !isBoundaryValid[1] ) //right
  {
    Pel* src = fixedFilterPel[fixedFilterSetIdx].getBuf(compID).buf + yPos * stride + xPos + width - 1;
    for(int y = 0; y < height; y++)
    {
      for(int x = 0; x < ALF_PADDING_SIZE_FIXED_RESULTS_CHROMA; x++)
      {
#if JVET_AA0095_ALF_MIRRORED_PADDING
        src[1 + x] = src[0 - x];
#else
        src[1 + x] = src[0];
#endif
      }
      src += stride;
    }
  }

  if( !isBoundaryValid[2] ) //top
  {
    Pel* src = fixedFilterPel[fixedFilterSetIdx].getBuf(compID).buf + yPos * stride + xPos;
    for( int y = 0; y < ALF_PADDING_SIZE_FIXED_RESULTS_CHROMA; y++ )
    {
#if JVET_AA0095_ALF_MIRRORED_PADDING
      memcpy(src - (y + 1)* stride, src + (y) * stride, sizeof(Pel) * width);
#else
      memcpy(src - (y + 1)* stride, src, sizeof(Pel) * width);
#endif
    }
  }

  if( !isBoundaryValid[3] ) //bottom
  {
    Pel* src = fixedFilterPel[fixedFilterSetIdx].getBuf(compID).buf + (yPos + height - 1) * stride + xPos;
    for( int y = 0; y < ALF_PADDING_SIZE_FIXED_RESULTS_CHROMA; y++ )
    {
#if JVET_AA0095_ALF_MIRRORED_PADDING
      memcpy(src + (y + 1) * stride, src - (y) * stride, sizeof(Pel) * width);
#else
      memcpy(src + (y + 1) * stride, src, sizeof(Pel) * width);
#endif
    }
  }
}
#endif

void AdaptiveLoopFilter::deriveClassification( 
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS || JVET_AE0139_ALF_IMPROVED_FIXFILTER
  AlfClassifier*** classifier,
#else  
  AlfClassifier** classifier, 
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  const int multipleClassifierIdx,
#endif
  const CPelBuf& srcLuma, 
#if JVET_AD0222_ALF_RESI_CLASS
  const CPelBuf& srcResiLuma,
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  const CPelBuf& srcLumaBeforeDb, const uint8_t ctuPadFlag, bool useFixedFilter, CodingStructure& cs, const int fixedFilterclassifierIdx,
#endif
  const Area& blkDst, const Area& blk )
{
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  if( cs.slice->getCuQpDeltaSubdiv() )
  {
    UnitArea curArea(cs.area.chromaFormat, blkDst);
    for (auto& currCU : cs.traverseCUs(curArea, ChannelType::LUMA))
    {
      deriveClassificationAndFixFilterResultsBlk(classifier, m_fixedFilterPel, useFixedFilter, srcLuma
#if JVET_AD0222_ALF_RESI_CLASS
        , srcResiLuma
#endif
        , srcLumaBeforeDb, 0, Area(currCU.lumaPos().x, currCU.lumaPos().y, currCU.lwidth(), currCU.lheight()), Area(currCU.lumaPos().x, currCU.lumaPos().y, currCU.lwidth(), currCU.lheight()), m_inputBitDepth[ChannelType::LUMA], cs, m_clpRngs.comp[COMPONENT_Y], m_alfClippingValues[ChannelType::LUMA].data(), currCU.qp, cs.slice->getAlfFixedFilterSetIndex(COMPONENT_Y), m_mappingDir, m_laplacian, fixedFilterclassifierIdx, 
#if JVET_AD0222_ALF_RESI_CLASS || JVET_X0071_ALF_BAND_CLASSIFIER
         multipleClassifierIdx, 
#endif
         m_tempData);
    }
  }
  else
  {
    int height = blk.pos().y + blk.height;
    int width = blk.pos().x + blk.width;
    for (int i = blk.pos().y; i < height; i += m_CLASSIFICATION_BLK_SIZE)
    {
      int nHeight = std::min(i + m_CLASSIFICATION_BLK_SIZE, height) - i;

      for (int j = blk.pos().x; j < width; j += m_CLASSIFICATION_BLK_SIZE)
      {
        int nWidth = std::min(j + m_CLASSIFICATION_BLK_SIZE, width) - j;
        deriveClassificationAndFixFilterResultsBlk(classifier, m_fixedFilterPel, useFixedFilter, srcLuma
#if JVET_AD0222_ALF_RESI_CLASS
          , srcResiLuma
#endif
          , srcLumaBeforeDb, (j == blk.pos().x && i == blk.pos().y) ? ctuPadFlag : 0, Area(j - blk.pos().x + blkDst.pos().x, i - blk.pos().y + blkDst.pos().y, nWidth, nHeight), Area(j, i, nWidth, nHeight), m_inputBitDepth[ChannelType::LUMA], cs, m_clpRngs.comp[COMPONENT_Y], m_alfClippingValues[ChannelType::LUMA].data(), cs.slice->getSliceQp(), cs.slice->getAlfFixedFilterSetIndex(COMPONENT_Y), m_mappingDir, m_laplacian, fixedFilterclassifierIdx, 
#if JVET_AD0222_ALF_RESI_CLASS || JVET_X0071_ALF_BAND_CLASSIFIER
           multipleClassifierIdx, 
#endif
           m_tempData);
      }
    }
  }
#else
  int height = blk.pos().y + blk.height;
  int width = blk.pos().x + blk.width;

  for( int i = blk.pos().y; i < height; i += m_CLASSIFICATION_BLK_SIZE )
  {
    int nHeight = std::min( i + m_CLASSIFICATION_BLK_SIZE, height ) - i;

    for( int j = blk.pos().x; j < width; j += m_CLASSIFICATION_BLK_SIZE )
    {
      int nWidth = std::min( j + m_CLASSIFICATION_BLK_SIZE, width ) - j;
      m_deriveClassificationBlk(classifier, m_laplacian, srcLuma,
#if JVET_AD0222_ALF_RESI_CLASS
        srcResiLuma,
#endif
        Area(j - blk.pos().x + blkDst.pos().x, i - blk.pos().y + blkDst.pos().y, nWidth, nHeight), Area(j, i, nWidth, nHeight), m_inputBitDepth[ChannelType::LUMA] + 4
#if !ALF_IMPROVEMENT
        , m_alfVBLumaCTUHeight, m_alfVBLumaPos
#endif
      );
    }
  }
#endif
}

#if !JVET_AE0139_ALF_IMPROVED_FIXFILTER
void AdaptiveLoopFilter::deriveClassificationBlk(
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS
  AlfClassifier** classifier,
#else
  AlfClassifier **classifier, 
#endif
  int **laplacian[NUM_DIRECTIONS], const CPelBuf &srcLuma, 
#if JVET_AD0222_ALF_RESI_CLASS
  const CPelBuf& srcResiLuma,
#endif
  const Area &blkDst, const Area &blk, const int shift
#if !ALF_IMPROVEMENT
  , const int vbCTUHeight, int vbPos
#endif
)
{
#if !ALF_IMPROVEMENT
  CHECK((vbCTUHeight & (vbCTUHeight - 1)) != 0, "vbCTUHeight must be a power of 2");
#endif
  static const int th[16] = { 0, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3, 4 };

  const ptrdiff_t stride = srcLuma.stride;

  const Pel* src = srcLuma.buf;
  const int maxActivity = 15;

  int fl = 2;
  int flP1 = fl + 1;
  int fl2 = 2 * fl;

  int mainDirection, secondaryDirection, dirTempHV, dirTempD;

  int pixY;
  int height = blk.height + fl2;
  int width = blk.width + fl2;
  int posX = blk.pos().x;
  int posY = blk.pos().y;
  int startHeight = posY - flP1;

  for( int i = 0; i < height; i += 2 )
  {
    const ptrdiff_t yoffset = (i + 1 + startHeight) * stride - flP1;

    const Pel *src0 = &src[yoffset - stride];
    const Pel *src1 = &src[yoffset];
    const Pel *src2 = &src[yoffset + stride];
    const Pel *src3 = &src[yoffset + stride * 2];
#if !ALF_IMPROVEMENT
    const int y = blkDst.pos().y - 2 + i;
    if (y > 0 && (y & (vbCTUHeight - 1)) == vbPos - 2)
    {
      src3 = &src[yoffset + stride];
    }
    else if (y > 0 && (y & (vbCTUHeight - 1)) == vbPos)
    {
      src0 = &src[yoffset];
    }
#endif
    int* pYver = laplacian[VER][i];
    int* pYhor = laplacian[HOR][i];
    int* pYdig0 = laplacian[DIAG0][i];
    int* pYdig1 = laplacian[DIAG1][i];

    for( int j = 0; j < width; j += 2 )
    {
      pixY = j + 1 + posX;
      const Pel *pY = src1 + pixY;
      const Pel* pYdown = src0 + pixY;
      const Pel* pYup = src2 + pixY;
      const Pel* pYup2 = src3 + pixY;

      const Pel y0 = pY[0] << 1;
      const Pel yup1 = pYup[1] << 1;

      pYver[j] = abs( y0 - pYdown[0] - pYup[0] ) + abs( yup1 - pY[1] - pYup2[1] );
      pYhor[j] = abs( y0 - pY[1] - pY[-1] ) + abs( yup1 - pYup[2] - pYup[0] );
      pYdig0[j] = abs( y0 - pYdown[-1] - pYup[1] ) + abs( yup1 - pY[0] - pYup2[2] );
      pYdig1[j] = abs( y0 - pYup[-1] - pYdown[1] ) + abs( yup1 - pYup2[0] - pY[2] );

      if( j > 4 && ( j - 6 ) % 4 == 0 )
      {
        int jM6 = j - 6;
        int jM4 = j - 4;
        int jM2 = j - 2;
        pYver[jM6] += pYver[jM4] + pYver[jM2] + pYver[j];
        pYhor[jM6] += pYhor[jM4] + pYhor[jM2] + pYhor[j];
        pYdig0[jM6] += pYdig0[jM4] + pYdig0[jM2] + pYdig0[j];
        pYdig1[jM6] += pYdig1[jM4] + pYdig1[jM2] + pYdig1[j];
      }
    }
  }

  // classification block size
  const int clsSizeY = 4;
  const int clsSizeX = 4;

  for( int i = 0; i < blk.height; i += clsSizeY )
  {
    int* pYver = laplacian[VER][i];
    int* pYver2 = laplacian[VER][i + 2];
    int* pYver4 = laplacian[VER][i + 4];
    int* pYver6 = laplacian[VER][i + 6];

    int* pYhor = laplacian[HOR][i];
    int* pYhor2 = laplacian[HOR][i + 2];
    int* pYhor4 = laplacian[HOR][i + 4];
    int* pYhor6 = laplacian[HOR][i + 6];

    int* pYdig0 = laplacian[DIAG0][i];
    int* pYdig02 = laplacian[DIAG0][i + 2];
    int* pYdig04 = laplacian[DIAG0][i + 4];
    int* pYdig06 = laplacian[DIAG0][i + 6];

    int* pYdig1 = laplacian[DIAG1][i];
    int* pYdig12 = laplacian[DIAG1][i + 2];
    int* pYdig14 = laplacian[DIAG1][i + 4];
    int* pYdig16 = laplacian[DIAG1][i + 6];

    for( int j = 0; j < blk.width; j += clsSizeX )
    {
      int sumV = 0; int sumH = 0; int sumD0 = 0; int sumD1 = 0;
#if !ALF_IMPROVEMENT
      if (((i + blkDst.pos().y) % vbCTUHeight) == (vbPos - 4))
      {
        sumV = pYver[j] + pYver2[j] + pYver4[j];
        sumH = pYhor[j] + pYhor2[j] + pYhor4[j];
        sumD0 = pYdig0[j] + pYdig02[j] + pYdig04[j];
        sumD1 = pYdig1[j] + pYdig12[j] + pYdig14[j];
      }
      else if (((i + blkDst.pos().y) % vbCTUHeight) == vbPos)
      {
        sumV = pYver2[j] + pYver4[j] + pYver6[j];
        sumH = pYhor2[j] + pYhor4[j] + pYhor6[j];
        sumD0 = pYdig02[j] + pYdig04[j] + pYdig06[j];
        sumD1 = pYdig12[j] + pYdig14[j] + pYdig16[j];
      }
      else
#endif
      {
        sumV = pYver[j] + pYver2[j] + pYver4[j] + pYver6[j];
        sumH = pYhor[j] + pYhor2[j] + pYhor4[j] + pYhor6[j];
        sumD0 = pYdig0[j] + pYdig02[j] + pYdig04[j] + pYdig06[j];
        sumD1 = pYdig1[j] + pYdig12[j] + pYdig14[j] + pYdig16[j];
      }

      int tempAct = sumV + sumH;
      int activity = 0;
#if !ALF_IMPROVEMENT
      const int y = (i + blkDst.pos().y) & (vbCTUHeight - 1);
      if (y == vbPos - 4 || y == vbPos)
      {
        activity = (Pel)Clip3<int>(0, maxActivity, (tempAct * 96) >> shift);
      }
      else
#endif
      {
        activity = (Pel)Clip3<int>(0, maxActivity, (tempAct * 64) >> shift);
      }
      int classIdx = th[activity];

      int hv1, hv0, d1, d0, hvd1, hvd0;

      if( sumV > sumH )
      {
        hv1 = sumV;
        hv0 = sumH;
        dirTempHV = 1;
      }
      else
      {
        hv1 = sumH;
        hv0 = sumV;
        dirTempHV = 3;
      }
      if( sumD0 > sumD1 )
      {
        d1 = sumD0;
        d0 = sumD1;
        dirTempD = 0;
      }
      else
      {
        d1 = sumD1;
        d0 = sumD0;
        dirTempD = 2;
      }
#if RExt__HIGH_BIT_DEPTH_SUPPORT
      if( (uint64_t)d1 * (uint64_t)hv0 > (uint64_t)hv1 * (uint64_t)d0 )
#else
      if( (uint32_t)d1 * (uint32_t)hv0 > (uint32_t)hv1 * (uint32_t)d0 )
#endif
      {
        hvd1 = d1;
        hvd0 = d0;
        mainDirection = dirTempD;
        secondaryDirection = dirTempHV;
      }
      else
      {
        hvd1 = hv1;
        hvd0 = hv0;
        mainDirection = dirTempHV;
        secondaryDirection = dirTempD;
      }

      int directionStrength = 0;
      if( hvd1 > 2 * hvd0 )
      {
        directionStrength = 1;
      }
      if( hvd1 * 2 > 9 * hvd0 )
      {
        directionStrength = 2;
      }

      if( directionStrength )
      {
        classIdx += ( ( ( mainDirection & 0x1 ) << 1 ) + directionStrength ) * 5;
      }

      static const int transposeTable[8] = { 0, 1, 0, 2, 2, 3, 1, 3 };
      int transposeIdx = transposeTable[mainDirection * 2 + ( secondaryDirection >> 1 )];

      int yOffset = i + blkDst.pos().y;
      int xOffset = j + blkDst.pos().x;

      AlfClassifier *cl0 = classifier[yOffset] + xOffset;
      AlfClassifier *cl1 = classifier[yOffset + 1] + xOffset;
      AlfClassifier *cl2 = classifier[yOffset + 2] + xOffset;
      AlfClassifier *cl3 = classifier[yOffset + 3] + xOffset;
      cl0[0] = cl0[1] = cl0[2] = cl0[3] = cl1[0] = cl1[1] = cl1[2] = cl1[3] = cl2[0] = cl2[1] = cl2[2] = cl2[3] = cl3[0] = cl3[1] = cl3[2] = cl3[3] = AlfClassifier( classIdx, transposeIdx );
    }
  }
}
#endif

template<AlfFilterType filtType>
void AdaptiveLoopFilter::filterBlk(AlfClassifier** classifier, const PelUnitBuf& recDst, 
#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF
                               const PelUnitBuf& recBeforeDb,
#endif
                               const CPelUnitBuf& recSrc, const Area& blkDst, const Area& blk, const ComponentID compId, const AlfCoeff* filterSet, const Pel* fClipSet, const ClpRng& clpRng, CodingStructure& cs
#if JVET_AI0084_ALF_RESIDUALS_SCALING
                              , bool applyScaling
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
                              , const PelUnitBuf& recF0, const PelUnitBuf& recF1
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
                              , const PelUnitBuf& recGauss
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
                              , const PelUnitBuf& resi
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
                              , char coeffBits
#endif
#if !ALF_IMPROVEMENT
                             , const int vbCTUHeight, int vbPos
#endif
                                  )
{
#if !ALF_IMPROVEMENT
  CHECK((vbCTUHeight & (vbCTUHeight - 1)) != 0, "vbCTUHeight must be a power of 2");
#endif

  const bool hasChroma = isChroma(compId);
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  const Pel *pImgYPad7, *pImgYPad8, *pImg7, *pImg8;
  const Pel *pImg0Fixed, *pImg1Fixed, *pImg2Fixed, *pImg3Fixed, *pImg4Fixed, *pImg5Fixed, *pImg6Fixed, *pImg7Fixed, *pImg8Fixed, *pImg9Fixed, *pImg10Fixed, *pImg11Fixed, *pImg12Fixed, *pImg0Fixed1, *pImgYPad0Fixed0, *pImgYPad0Fixed1;
  ptrdiff_t fixedFilterStride0 = 0, fixedFilterStride1 = 0, fixedFilterStride0Double = 0, fixedFilterStride1Double = 0;
#else
  if (hasChroma)
  {
    CHECK( filtType != 0, "Chroma needs to have filtType == 0" );
  }
#endif

  const CPelBuf srcLuma = recSrc.get( compId );
  PelBuf dstLuma = recDst.get( compId );

  const ptrdiff_t srcStride = srcLuma.stride;
  const ptrdiff_t dstStride = dstLuma.stride;

  const int startHeight = blk.y;
  const int endHeight = blk.y + blk.height;
  const int startWidth = blk.x;
  const int endWidth = blk.x + blk.width;

  const Pel* src = srcLuma.buf;
  Pel* dst = dstLuma.buf + blkDst.y * dstStride;

#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF
  const ptrdiff_t recDbStride = isLuma( compId ) ? recBeforeDb.get( compId ).stride : 0;
  Pel* recDb = isLuma( compId ) ? recBeforeDb.get( compId ).buf + blk.y * recDbStride : nullptr;
#endif

#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
  const ptrdiff_t resiStride = isLuma(compId) ? resi.get(compId).stride : 0;
  Pel*            resiC      = isLuma(compId) ? resi.get(compId).buf + blk.y * resiStride + blk.x : nullptr;
#endif

  const Pel *pImgYPad0, *pImgYPad1, *pImgYPad2, *pImgYPad3, *pImgYPad4, *pImgYPad5, *pImgYPad6;
  const Pel *pImg0, *pImg1, *pImg2, *pImg3, *pImg4, *pImg5, *pImg6;
  const AlfCoeff* coef = filterSet;
  const Pel   *clip = fClipSet;
#if JVET_AI0084_ALF_RESIDUALS_SCALING
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  int adjustShift = coeffBits;
#else
  int adjustShift = COEFF_SCALE_BITS;
#endif
  if( applyScaling )
  {
    adjustShift -= shiftPrecis;
  }
  const int shift = adjustShift;
  const Pel currBase = 1 << (clpRng.bd - 1);
#else
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
  const int shift  = coeffBits;
#else
  const int shift  = COEFF_SCALE_BITS;
#endif
#endif
  const int offset = 1 << ( shift - 1 );

  int transposeIdx = 0;
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  const int clsSizeY = 2;
  const int clsSizeX = 2;
  if (filtType == ALF_FILTER_13_FIX_DB || filtType == ALF_FILTER_9_FIX)
  {
    fixedFilterStride0 = filtType == ALF_FILTER_13_FIX_DB ? recF1.get(compId).stride : recF0.get(compId).stride;
    fixedFilterStride1 = filtType == ALF_FILTER_13_FIX_DB ? recF0.get(compId).stride : (isLuma(compId) ? recF1.get(compId).stride : 0);
    fixedFilterStride0Double = fixedFilterStride0 * clsSizeY;
    fixedFilterStride1Double = fixedFilterStride1 * clsSizeY;
    pImgYPad0Fixed0 = (filtType == ALF_FILTER_13_FIX_DB ? recF1.get(compId).buf : recF0.get(compId).buf) + startHeight * fixedFilterStride0 + startWidth;
    pImgYPad0Fixed1 =  filtType == ALF_FILTER_13_FIX_DB ? recF0.get(compId).buf : (isLuma(compId) ? recF1.get(compId).buf : nullptr);
    if (pImgYPad0Fixed1)
    {
      pImgYPad0Fixed1 += startHeight * fixedFilterStride1 + startWidth;
    }
  }
#else
  const int clsSizeY = 4;
  const int clsSizeX = 4;
#endif

#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
  ptrdiff_t resiStride2 = resiStride * clsSizeY;
#endif

#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
  const ptrdiff_t recGaussStride = isLuma( compId ) ? recGauss.get(compId).stride : 0;
  Pel* recGaussPtr = isLuma(compId) ? recGauss.get(compId).buf + startHeight * recGaussStride + startWidth : nullptr;
#endif

  CHECK( startHeight % clsSizeY, "Wrong startHeight in filtering" );
  CHECK( startWidth % clsSizeX, "Wrong startWidth in filtering" );
  CHECK( ( endHeight - startHeight ) % clsSizeY, "Wrong endHeight in filtering" );
  CHECK( ( endWidth - startWidth ) % clsSizeX, "Wrong endWidth in filtering" );

  AlfClassifier *pClass = nullptr;

  const ptrdiff_t dstStride2 = dstStride * clsSizeY;
  const ptrdiff_t srcStride2 = srcStride * clsSizeY;
#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF
  const ptrdiff_t  recDbStride2 = recDbStride * clsSizeY;
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
  const ptrdiff_t recGaussStride2 = recGaussStride * clsSizeY;
#endif

  std::array<int, MAX_NUM_ALF_LUMA_COEFF> filterCoeff;
  std::array<int, MAX_NUM_ALF_LUMA_COEFF> filterClipp;

  pImgYPad0 = src + startHeight * srcStride + startWidth;
  pImgYPad1 = pImgYPad0 + srcStride;
  pImgYPad2 = pImgYPad0 - srcStride;
  pImgYPad3 = pImgYPad1 + srcStride;
  pImgYPad4 = pImgYPad2 - srcStride;
  pImgYPad5 = pImgYPad3 + srcStride;
  pImgYPad6 = pImgYPad4 - srcStride;
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
  pImgYPad7 = pImgYPad5 + srcStride;
  pImgYPad8 = pImgYPad6 - srcStride;
#endif
#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF
  Pel* pRecDb0 = isLuma( compId ) ? recDb + blk.x : nullptr;
  Pel* pRecDb1 = isLuma( compId ) ? pRecDb0 + recDbStride : nullptr;
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
  Pel* pRecGauss0 = isLuma( compId ) ? recGaussPtr                  : nullptr;
  Pel* pRecGauss1 = isLuma( compId ) ? recGaussPtr + recGaussStride : nullptr;
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
  Pel* pResi0 = isLuma(compId) ? resiC : nullptr;
  Pel* pResi1 = pResi0;
#endif
  Pel* pRec0 = dst + blkDst.x;
  Pel* pRec1 = pRec0 + dstStride;

  for( int i = 0; i < endHeight - startHeight; i += clsSizeY )
  {
    if (!hasChroma)
    {
      pClass = classifier[blkDst.y + i] + blkDst.x;
    }

    for( int j = 0; j < endWidth - startWidth; j += clsSizeX )
    {
      if (!hasChroma)
      {
        AlfClassifier& cl = pClass[j];
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
        transposeIdx = cl & 0x3;
        int classIdx = cl >> 2;
        coef = filterSet + classIdx * MAX_NUM_ALF_LUMA_COEFF;
        clip = fClipSet + classIdx * MAX_NUM_ALF_LUMA_COEFF;
#else
        transposeIdx = cl.transposeIdx;
        coef = filterSet + cl.classIdx * MAX_NUM_ALF_LUMA_COEFF;
        clip = fClipSet + cl.classIdx * MAX_NUM_ALF_LUMA_COEFF;
#endif
      }

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
      if( filtType == ALF_FILTER_13_FIX_DB )
      {
        if (transposeIdx == 1)
        {
          filterCoeff = { coef[6], coef[7], coef[8], coef[3], coef[9], coef[5], coef[0], coef[1], coef[2], coef[4], coef[22], coef[23], coef[24], coef[25], coef[17], coef[26], coef[21], coef[14], coef[18], coef[27], coef[20], coef[16], coef[10], coef[11], coef[12], coef[13], coef[15], coef[19], coef[28], coef[29], coef[30], coef[31], coef[32]
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
            , coef[33], coef[34], coef[35]
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
            , coef[36]
#endif
#else
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
            , coef[33]
#endif
#endif
            };
          filterClipp = { clip[6], clip[7], clip[8], clip[3], clip[9], clip[5], clip[0], clip[1], clip[2], clip[4], clip[22], clip[23], clip[24], clip[25], clip[17], clip[26], clip[21], clip[14], clip[18], clip[27], clip[20], clip[16], clip[10], clip[11], clip[12], clip[13], clip[15], clip[19], clip[28], clip[29], clip[30], clip[31], clip[32]
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
            , clip[33], clip[34], clip[35]
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
            , clip[36]
#endif
#else
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
            , clip[33]
#endif
#endif
            };
        }
        else if (transposeIdx == 2)
        {
          filterCoeff = { coef[0], coef[1], coef[2], coef[5], coef[4], coef[3], coef[6], coef[7], coef[8], coef[9], coef[10], coef[11], coef[12], coef[13], coef[16], coef[15], coef[14], coef[21], coef[20], coef[19], coef[18], coef[17], coef[22], coef[23], coef[24], coef[25], coef[26], coef[27], coef[28], coef[29], coef[30], coef[31], coef[32]
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
            , coef[33], coef[34], coef[35]
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
            , coef[36]
#endif
#else
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
            , coef[33]
#endif
#endif
            };
          filterClipp = { clip[0], clip[1], clip[2], clip[5], clip[4], clip[3], clip[6], clip[7], clip[8], clip[9], clip[10], clip[11], clip[12], clip[13], clip[16], clip[15], clip[14], clip[21], clip[20], clip[19], clip[18], clip[17], clip[22], clip[23], clip[24], clip[25], clip[26], clip[27], clip[28], clip[29], clip[30], clip[31], clip[32]
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
            , clip[33], clip[34], clip[35]
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
            , clip[36]
#endif
#else
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
            , clip[33]
#endif
#endif
            };
        }
        else if (transposeIdx == 3)
        {
          filterCoeff = { coef[6], coef[7], coef[8], coef[5], coef[9], coef[3], coef[0], coef[1], coef[2], coef[4], coef[22], coef[23], coef[24], coef[25], coef[21], coef[26], coef[17], coef[16], coef[20], coef[27], coef[18], coef[14], coef[10], coef[11], coef[12], coef[13], coef[15], coef[19], coef[28], coef[29], coef[30], coef[31], coef[32]
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
            , coef[33], coef[34], coef[35]
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
            , coef[36]
#endif
#else
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
            , coef[33]
#endif
#endif
            };
          filterClipp = { clip[6], clip[7], clip[8], clip[5], clip[9], clip[3], clip[0], clip[1], clip[2], clip[4], clip[22], clip[23], clip[24], clip[25], clip[21], clip[26], clip[17], clip[16], clip[20], clip[27], clip[18], clip[14], clip[10], clip[11], clip[12], clip[13], clip[15], clip[19], clip[28], clip[29], clip[30], clip[31], clip[32]
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
            , clip[33], clip[34], clip[35]
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
            , clip[36]
#endif
#else
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
            , clip[33]
#endif
#endif
            };
        }
        else
        {
          filterCoeff = { coef[0], coef[1], coef[2], coef[3], coef[4], coef[5], coef[6], coef[7], coef[8], coef[9], coef[10], coef[11], coef[12], coef[13], coef[14], coef[15], coef[16], coef[17], coef[18], coef[19], coef[20], coef[21], coef[22], coef[23], coef[24], coef[25], coef[26], coef[27], coef[28], coef[29], coef[30], coef[31], coef[32]
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
            , coef[33], coef[34], coef[35]
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
            , coef[36]
#endif
#else
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
            , coef[33]
#endif
#endif
            };
          filterClipp = { clip[0], clip[1], clip[2], clip[3], clip[4], clip[5], clip[6], clip[7], clip[8], clip[9], clip[10], clip[11], clip[12], clip[13], clip[14], clip[15], clip[16], clip[17], clip[18], clip[19], clip[20], clip[21], clip[22], clip[23], clip[24], clip[25], clip[26], clip[27], clip[28], clip[29], clip[30], clip[31], clip[32]
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
            , clip[33], clip[34], clip[35]
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
            , clip[36]
#endif
#else
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
            , clip[33]
#endif
#endif
            };
        }
      }
      else if( filtType == ALF_FILTER_9_FIX )
      {
        if( transposeIdx == 1 )
        {
          filterCoeff = { coef[16], coef[9], coef[17], coef[15], coef[4], coef[10], coef[18], coef[14], coef[8], coef[1], coef[5], coef[11], coef[19], coef[13], coef[7], coef[3], coef[0], coef[2], coef[6], coef[12], coef[22], coef[23], coef[20], coef[21], coef[24], coef[25] };
          filterClipp = { clip[16], clip[9], clip[17], clip[15], clip[4], clip[10], clip[18], clip[14], clip[8], clip[1], clip[5], clip[11], clip[19], clip[13], clip[7], clip[3], clip[0], clip[2], clip[6], clip[12], clip[22], clip[23], clip[20], clip[21], clip[24], clip[25] };
        }
        else if( transposeIdx == 2 )
        {
          filterCoeff = { coef[0], coef[3], coef[2], coef[1], coef[8], coef[7], coef[6], coef[5], coef[4], coef[15], coef[14] , coef[13], coef[12], coef[11], coef[10] , coef[9], coef[16], coef[17], coef[18], coef[19], coef[20], coef[21], coef[22], coef[23], coef[24], coef[25] };
          filterClipp = { clip[0], clip[3], clip[2], clip[1], clip[8], clip[7], clip[6], clip[5], clip[4], clip[15], clip[14] , clip[13], clip[12], clip[11], clip[10] , clip[9], clip[16], clip[17], clip[18], clip[19], clip[20], clip[21], clip[22], clip[23], clip[24], clip[25] };
        }
        else if( transposeIdx == 3 )
        {
          filterCoeff = { coef[16], coef[15], coef[17], coef[9], coef[8], coef[14], coef[18], coef[10], coef[4], coef[3], coef[7], coef[13], coef[19], coef[11], coef[5], coef[1], coef[0], coef[2], coef[6], coef[12], coef[22], coef[23], coef[20], coef[21], coef[24], coef[25] };
          filterClipp = { clip[16], clip[15], clip[17], clip[9], clip[8], clip[14], clip[18], clip[10], clip[4], clip[3], clip[7], clip[13], clip[19], clip[11], clip[5], clip[1], clip[0], clip[2], clip[6], clip[12], clip[22], clip[23], clip[20], clip[21], clip[24], clip[25] };
        }
        else
        {
          filterCoeff = { coef[0], coef[1], coef[2], coef[3], coef[4], coef[5], coef[6], coef[7], coef[8], coef[9], coef[10], coef[11], coef[12], coef[13], coef[14], coef[15], coef[16], coef[17], coef[18], coef[19], coef[20], coef[21], coef[22], coef[23], coef[24], coef[25] };
          filterClipp = { clip[0], clip[1], clip[2], clip[3], clip[4], clip[5], clip[6], clip[7], clip[8], clip[9], clip[10], clip[11], clip[12], clip[13], clip[14], clip[15], clip[16], clip[17], clip[18], clip[19], clip[20], clip[21], clip[22], clip[23], clip[24], clip[25] };
        }
      }
      else
#endif  
      if( filtType == ALF_FILTER_7 )
      {
        if( transposeIdx == 1 )
        {
          filterCoeff = { coef[9], coef[4], coef[10], coef[8], coef[1], coef[5], coef[11], coef[7], coef[3], coef[0], coef[2], coef[6], coef[12] };
          filterClipp = { clip[9], clip[4], clip[10], clip[8], clip[1], clip[5], clip[11], clip[7], clip[3], clip[0], clip[2], clip[6], clip[12] };
        }
        else if( transposeIdx == 2 )
        {
          filterCoeff = { coef[0], coef[3], coef[2], coef[1], coef[8], coef[7], coef[6], coef[5], coef[4], coef[9], coef[10], coef[11], coef[12] };
          filterClipp = { clip[0], clip[3], clip[2], clip[1], clip[8], clip[7], clip[6], clip[5], clip[4], clip[9], clip[10], clip[11], clip[12] };
        }
        else if( transposeIdx == 3 )
        {
          filterCoeff = { coef[9], coef[8], coef[10], coef[4], coef[3], coef[7], coef[11], coef[5], coef[1], coef[0], coef[2], coef[6], coef[12] };
          filterClipp = { clip[9], clip[8], clip[10], clip[4], clip[3], clip[7], clip[11], clip[5], clip[1], clip[0], clip[2], clip[6], clip[12] };
        }
        else
        {
          filterCoeff = { coef[0], coef[1], coef[2], coef[3], coef[4], coef[5], coef[6], coef[7], coef[8], coef[9], coef[10], coef[11], coef[12] };
          filterClipp = { clip[0], clip[1], clip[2], clip[3], clip[4], clip[5], clip[6], clip[7], clip[8], clip[9], clip[10], clip[11], clip[12] };
        }
      }
      else
      {
        if( transposeIdx == 1 )
        {
          filterCoeff = { coef[4], coef[1], coef[5], coef[3], coef[0], coef[2], coef[6] };
          filterClipp = { clip[4], clip[1], clip[5], clip[3], clip[0], clip[2], clip[6] };
        }
        else if( transposeIdx == 2 )
        {
          filterCoeff = { coef[0], coef[3], coef[2], coef[1], coef[4], coef[5], coef[6] };
          filterClipp = { clip[0], clip[3], clip[2], clip[1], clip[4], clip[5], clip[6] };
        }
        else if( transposeIdx == 3 )
        {
          filterCoeff = { coef[4], coef[3], coef[5], coef[1], coef[0], coef[2], coef[6] };
          filterClipp = { clip[4], clip[3], clip[5], clip[1], clip[0], clip[2], clip[6] };
        }
        else
        {
          filterCoeff = { coef[0], coef[1], coef[2], coef[3], coef[4], coef[5], coef[6] };
          filterClipp = { clip[0], clip[1], clip[2], clip[3], clip[4], clip[5], clip[6] };
        }
      }

      for( int ii = 0; ii < clsSizeY; ii++ )
      {
        pImg0 = pImgYPad0 + j + ii * srcStride;
        pImg1 = pImgYPad1 + j + ii * srcStride;
        pImg2 = pImgYPad2 + j + ii * srcStride;
        pImg3 = pImgYPad3 + j + ii * srcStride;
        pImg4 = pImgYPad4 + j + ii * srcStride;
        pImg5 = pImgYPad5 + j + ii * srcStride;
        pImg6 = pImgYPad6 + j + ii * srcStride;
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
        pImg7 = pImgYPad7 + j + ii * srcStride;
        pImg8 = pImgYPad8 + j + ii * srcStride;
#endif
        pRec1 = pRec0 + j + ii * dstStride;
#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF
        pRecDb1 = pRecDb0 + j + ii * recDbStride;
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
        pResi1 = pResi0 + j + ii * resiStride;
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
        pRecGauss1 = pRecGauss0 + j + ii * recGaussStride;
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
        if( filtType == ALF_FILTER_13_FIX_DB || filtType == ALF_FILTER_9_FIX )
        {
          pImg0Fixed  = pImgYPad0Fixed0 + j + ii * fixedFilterStride0;
          pImg1Fixed  = pImg0Fixed + fixedFilterStride0;
          pImg2Fixed  = pImg0Fixed - fixedFilterStride0;
          pImg3Fixed  = pImg1Fixed + fixedFilterStride0;
          pImg4Fixed  = pImg2Fixed - fixedFilterStride0;
          pImg5Fixed  = pImg3Fixed + fixedFilterStride0;
          pImg6Fixed  = pImg4Fixed - fixedFilterStride0;
          pImg7Fixed  = pImg5Fixed + fixedFilterStride0;
          pImg8Fixed  = pImg6Fixed - fixedFilterStride0;
          pImg9Fixed  = pImg7Fixed + fixedFilterStride0;
          pImg10Fixed = pImg8Fixed - fixedFilterStride0;
          pImg11Fixed = pImg9Fixed + fixedFilterStride0;
          pImg12Fixed = pImg10Fixed - fixedFilterStride0;
          if( filtType == ALF_FILTER_13_FIX_DB )
          {
            pImg0Fixed1 = pImgYPad0Fixed1 + j + ii * fixedFilterStride1;
          }
        }
#endif
#if !ALF_IMPROVEMENT
        const int yVb = (blkDst.y + i + ii) & (vbCTUHeight - 1);
        if (yVb < vbPos && (yVb >= vbPos - (hasChroma ? 2 : 4)))   // above
        {
          pImg1 = (yVb == vbPos - 1) ? pImg0 : pImg1;
          pImg3 = (yVb >= vbPos - 2) ? pImg1 : pImg3;
          pImg5 = (yVb >= vbPos - 3) ? pImg3 : pImg5;

          pImg2 = (yVb == vbPos - 1) ? pImg0 : pImg2;
          pImg4 = (yVb >= vbPos - 2) ? pImg2 : pImg4;
          pImg6 = (yVb >= vbPos - 3) ? pImg4 : pImg6;
        }
        else if (yVb >= vbPos && (yVb <= vbPos + (hasChroma ? 1 : 3)))   // bottom
        {
          pImg2 = (yVb == vbPos) ? pImg0 : pImg2;
          pImg4 = (yVb <= vbPos + 1) ? pImg2 : pImg4;
          pImg6 = (yVb <= vbPos + 2) ? pImg4 : pImg6;

          pImg1 = (yVb == vbPos) ? pImg0 : pImg1;
          pImg3 = (yVb <= vbPos + 1) ? pImg1 : pImg3;
          pImg5 = (yVb <= vbPos + 2) ? pImg3 : pImg5;
        }
        bool isNearVBabove = yVb < vbPos && (yVb >= vbPos - 1);
        bool isNearVBbelow = yVb >= vbPos && (yVb <= vbPos);
#endif
        for( int jj = 0; jj < clsSizeX; jj++ )
        {
          int32_t   sum  = 0;
          const Pel curr = pImg0[+0];
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
          if( filtType == ALF_FILTER_13_FIX_DB )
          {
            sum += filterCoeff[0] * ( clipALF(filterClipp[0], curr, pImg7[+0], pImg8[-0]) );
            sum += filterCoeff[1] * ( clipALF(filterClipp[1], curr, pImg5[+0], pImg6[-0]) );
            sum += filterCoeff[2] * ( clipALF(filterClipp[2], curr, pImg3[+0], pImg4[-0]) );

            sum += filterCoeff[3] * ( clipALF(filterClipp[3], curr, pImg1[+1], pImg2[-1]) );
            sum += filterCoeff[4] * ( clipALF(filterClipp[4], curr, pImg1[+0], pImg2[-0]) );
            sum += filterCoeff[5] * ( clipALF(filterClipp[5], curr, pImg1[-1], pImg2[+1]) );

            sum += filterCoeff[6] * ( clipALF(filterClipp[6], curr, pImg0[+4], pImg0[-4]) );
            sum += filterCoeff[7] * ( clipALF(filterClipp[7], curr, pImg0[+3], pImg0[-3]) );
            sum += filterCoeff[8] * ( clipALF(filterClipp[8], curr, pImg0[+2], pImg0[-2]) );
            sum += filterCoeff[9] * ( clipALF(filterClipp[9], curr, pImg0[+1], pImg0[-1]) );

            sum += filterCoeff[10] * ( clipALF(filterClipp[10], curr, pImg11Fixed[-0], pImg12Fixed[+0]) );
            sum += filterCoeff[11] * ( clipALF(filterClipp[11], curr, pImg9Fixed[-0], pImg10Fixed[+0]) );
            sum += filterCoeff[12] * ( clipALF(filterClipp[12], curr, pImg7Fixed[-0], pImg8Fixed[+0]) );
            sum += filterCoeff[13] * ( clipALF(filterClipp[13], curr, pImg5Fixed[-0], pImg6Fixed[+0]) );

            sum += filterCoeff[14] * ( clipALF(filterClipp[14], curr, pImg3Fixed[+1], pImg4Fixed[-1]) );
            sum += filterCoeff[15] * ( clipALF(filterClipp[15], curr, pImg3Fixed[+0], pImg4Fixed[-0]) );
            sum += filterCoeff[16] * ( clipALF(filterClipp[16], curr, pImg3Fixed[-1], pImg4Fixed[+1]) );

            sum += filterCoeff[17] * ( clipALF(filterClipp[17], curr, pImg1Fixed[+2], pImg2Fixed[-2]) );
            sum += filterCoeff[18] * ( clipALF(filterClipp[18], curr, pImg1Fixed[+1], pImg2Fixed[-1]) );
            sum += filterCoeff[19] * ( clipALF(filterClipp[19], curr, pImg1Fixed[+0], pImg2Fixed[-0]) );
            sum += filterCoeff[20] * ( clipALF(filterClipp[20], curr, pImg1Fixed[-1], pImg2Fixed[+1]) );
            sum += filterCoeff[21] * ( clipALF(filterClipp[21], curr, pImg1Fixed[-2], pImg2Fixed[+2]) );

            sum += filterCoeff[22] * ( clipALF(filterClipp[22], curr, pImg0Fixed[-6], pImg0Fixed[+6]) );
            sum += filterCoeff[23] * ( clipALF(filterClipp[23], curr, pImg0Fixed[-5], pImg0Fixed[+5]) );
            sum += filterCoeff[24] * ( clipALF(filterClipp[24], curr, pImg0Fixed[-4], pImg0Fixed[+4]) );
            sum += filterCoeff[25] * ( clipALF(filterClipp[25], curr, pImg0Fixed[-3], pImg0Fixed[+3]) );
            sum += filterCoeff[26] * ( clipALF(filterClipp[26], curr, pImg0Fixed[-2], pImg0Fixed[+2]) );
            sum += filterCoeff[27] * ( clipALF(filterClipp[27], curr, pImg0Fixed[-1], pImg0Fixed[+1]) );

            Pel* pRecDbTmp0 = pRecDb1 + jj;
            Pel* pRecDbTmp1 = pRecDbTmp0 + recDbStride;
            Pel* pRecDbTmp2 = pRecDbTmp0 - recDbStride;
            sum += filterCoeff[28] * ( clipALF(filterClipp[28], curr, pRecDbTmp1[+0], pRecDbTmp2[+0]));
            sum += filterCoeff[29] * ( clipALF(filterClipp[29], curr, pRecDbTmp0[-1], pRecDbTmp0[+1]));
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
            Pel* pRecGaussTmp0 = pRecGauss1 + jj;
            Pel* pRecGaussTmp1 = pRecGaussTmp0 + recGaussStride;
            Pel* pRecGaussTmp2 = pRecGaussTmp0 - recGaussStride;

            sum += filterCoeff[30] * ( clipALF(filterClipp[30], curr, pRecGaussTmp2[+0], pRecGaussTmp1[+0]));
            sum += filterCoeff[31] * ( clipALF(filterClipp[31], curr, pRecGaussTmp0[-1], pRecGaussTmp0[+1]));

            sum += filterCoeff[32] * ( clipALF(filterClipp[32], curr, pRecGaussTmp0[+0]));

            sum += filterCoeff[33] * ( clipALF(filterClipp[33], curr, pRecDbTmp0[+0]));

            sum += filterCoeff[34] * ( clipALF(filterClipp[34], curr, pImg0Fixed[0]));

            sum += filterCoeff[35] * ( clipALF(filterClipp[35], curr, pImg0Fixed1[0]));
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
            Pel* pResiTmp0 = pResi1 + jj;
            sum += filterCoeff[36] * (clipALF(filterClipp[36], 0, pResiTmp0[0]));
#endif
#else

            sum += filterCoeff[30] * ( clipALF(filterClipp[30], curr, pRecDbTmp0[+0]));

            sum += filterCoeff[31] * ( clipALF(filterClipp[31], curr, pImg0Fixed[0]));

            sum += filterCoeff[32] * ( clipALF(filterClipp[32], curr, pImg0Fixed1[0]));
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
            Pel* pResiTmp0 = pResi1 + jj;
            sum += filterCoeff[33] * (clipALF(filterClipp[33], 0, pResiTmp0[0]));
#endif
#endif
            
          }
          else if( filtType == ALF_FILTER_9_FIX )
          {
            sum += filterCoeff[0] * ( clipALF(filterClipp[0], curr, pImg7[+0], pImg8[+0]) );

            sum += filterCoeff[1] * ( clipALF(filterClipp[1], curr, pImg5[+1], pImg6[-1]) );
            sum += filterCoeff[2] * ( clipALF(filterClipp[2], curr, pImg5[+0], pImg6[+0]) );
            sum += filterCoeff[3] * ( clipALF(filterClipp[3], curr, pImg5[-1], pImg6[+1]) );

            sum += filterCoeff[4] * ( clipALF(filterClipp[4], curr, pImg3[+2], pImg4[-2]) );
            sum += filterCoeff[5] * ( clipALF(filterClipp[5], curr, pImg3[+1], pImg4[-1]) );
            sum += filterCoeff[6] * ( clipALF(filterClipp[6], curr, pImg3[+0], pImg4[+0]) );
            sum += filterCoeff[7] * ( clipALF(filterClipp[7], curr, pImg3[-1], pImg4[+1]) );
            sum += filterCoeff[8] * ( clipALF(filterClipp[8], curr, pImg3[-2], pImg4[+2]) );

            sum += filterCoeff[9] * ( clipALF(filterClipp[9], curr, pImg1[+3], pImg2[-3]) );
            sum += filterCoeff[10] * ( clipALF(filterClipp[10], curr, pImg1[+2], pImg2[-2]) );
            sum += filterCoeff[11] * ( clipALF(filterClipp[11], curr, pImg1[+1], pImg2[-1]) );
            sum += filterCoeff[12] * ( clipALF(filterClipp[12], curr, pImg1[+0], pImg2[+0]) );
            sum += filterCoeff[13] * ( clipALF(filterClipp[13], curr, pImg1[-1], pImg2[+1]) );
            sum += filterCoeff[14] * ( clipALF(filterClipp[14], curr, pImg1[-2], pImg2[+2]) );
            sum += filterCoeff[15] * ( clipALF(filterClipp[15], curr, pImg1[-3], pImg2[+3]) );

            sum += filterCoeff[16] * ( clipALF(filterClipp[16], curr, pImg0[+4], pImg0[-4]) );
            sum += filterCoeff[17] * ( clipALF(filterClipp[17], curr, pImg0[+3], pImg0[-3]) );
            sum += filterCoeff[18] * ( clipALF(filterClipp[18], curr, pImg0[+2], pImg0[-2]) );
            sum += filterCoeff[19] * ( clipALF(filterClipp[19], curr, pImg0[+1], pImg0[-1]) );

            sum += filterCoeff[20] * ( clipALF(filterClipp[20], curr, pImg3Fixed[0], pImg4Fixed[0]));
            sum += filterCoeff[21] * ( clipALF(filterClipp[21], curr, pImg1Fixed[0], pImg2Fixed[0]) );
            sum += filterCoeff[22] * ( clipALF(filterClipp[22], curr, pImg0Fixed[-2], pImg0Fixed[2]));
            sum += filterCoeff[23] * ( clipALF(filterClipp[23], curr, pImg0Fixed[-1], pImg0Fixed[1]) );
            sum += filterCoeff[24] * ( clipALF(filterClipp[24], curr, pImg0Fixed[0]));
          }
          else
#endif
          if( filtType == ALF_FILTER_7 )
          {
            sum += filterCoeff[0] * ( clipALF(filterClipp[0], curr, pImg5[+0], pImg6[+0]) );

            sum += filterCoeff[1] * ( clipALF(filterClipp[1], curr, pImg3[+1], pImg4[-1]) );
            sum += filterCoeff[2] * ( clipALF(filterClipp[2], curr, pImg3[+0], pImg4[+0]) );
            sum += filterCoeff[3] * ( clipALF(filterClipp[3], curr, pImg3[-1], pImg4[+1]) );

            sum += filterCoeff[4] * ( clipALF(filterClipp[4], curr, pImg1[+2], pImg2[-2]) );
            sum += filterCoeff[5] * ( clipALF(filterClipp[5], curr, pImg1[+1], pImg2[-1]) );
            sum += filterCoeff[6] * ( clipALF(filterClipp[6], curr, pImg1[+0], pImg2[+0]) );
            sum += filterCoeff[7] * ( clipALF(filterClipp[7], curr, pImg1[-1], pImg2[+1]) );
            sum += filterCoeff[8] * ( clipALF(filterClipp[8], curr, pImg1[-2], pImg2[+2]) );

            sum += filterCoeff[9] * ( clipALF(filterClipp[9], curr, pImg0[+3], pImg0[-3]) );
            sum += filterCoeff[10] * ( clipALF(filterClipp[10], curr, pImg0[+2], pImg0[-2]) );
            sum += filterCoeff[11] * ( clipALF(filterClipp[11], curr, pImg0[+1], pImg0[-1]) );
          }
          else
          {
            sum += filterCoeff[0] * ( clipALF(filterClipp[0], curr, pImg3[+0], pImg4[+0]) );

            sum += filterCoeff[1] * ( clipALF(filterClipp[1], curr, pImg1[+1], pImg2[-1]) );
            sum += filterCoeff[2] * ( clipALF(filterClipp[2], curr, pImg1[+0], pImg2[+0]) );
            sum += filterCoeff[3] * ( clipALF(filterClipp[3], curr, pImg1[-1], pImg2[+1]) );

            sum += filterCoeff[4] * ( clipALF(filterClipp[4], curr, pImg0[+2], pImg0[-2]) );
            sum += filterCoeff[5] * ( clipALF(filterClipp[5], curr, pImg0[+1], pImg0[-1]) );
          }
#if ALF_IMPROVEMENT
          sum = (sum + offset) >> shift;
#else
          if (!(isNearVBabove || isNearVBbelow))
          {
            sum = (sum + offset) >> shift;
          }
          else
          {
            sum = (sum + (1 << ((shift + 3) - 1))) >> (shift + 3);
          }
#endif
#if JVET_AI0084_ALF_RESIDUALS_SCALING
          sum += applyScaling ? currBase : curr;
#else
          sum += curr;
#endif
          pRec1[jj] = ClipPel( sum, clpRng );

          pImg0++;
          pImg1++;
          pImg2++;
          pImg3++;
          pImg4++;
          pImg5++;
          pImg6++;
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
          pImg7++;
          pImg8++;
          if( filtType == ALF_FILTER_13_FIX_DB || filtType == ALF_FILTER_9_FIX )
          {
            pImg0Fixed++;
            pImg1Fixed++;
            pImg2Fixed++;
            pImg3Fixed++;
            pImg4Fixed++;
            pImg5Fixed++;
            pImg6Fixed++;
            pImg7Fixed++;
            pImg8Fixed++;
            pImg9Fixed++;
            pImg10Fixed++;
            pImg11Fixed++;
            pImg12Fixed++;
            if (filtType == ALF_FILTER_13_FIX_DB)
            {
              pImg0Fixed1++;
            }
          }
#endif
        }
      }
    }

    pRec0 += dstStride2;
    pRec1 += dstStride2;
#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF
    if( isLuma( compId ) )
    {
      pRecDb0 += recDbStride2;
      pRecDb1 += recDbStride2;
    }
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
    if( isLuma( compId ) )
    {
      pRecGauss0 += recGaussStride2;
      pRecGauss1 += recGaussStride2;
    }
#endif
#if JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
    if (isLuma(compId) && filtType == ALF_FILTER_13_FIX_DB)
    {
      pResi0 += resiStride2;
      pResi1 += resiStride2;
    }
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
    if( filtType == ALF_FILTER_13_FIX_DB || filtType == ALF_FILTER_9_FIX )
    {
      pImgYPad0Fixed0 += fixedFilterStride0Double;
      if (pImgYPad0Fixed1)
      {
        pImgYPad0Fixed1 += fixedFilterStride1Double;
      }
    }
    pImgYPad7 += srcStride2;
    pImgYPad8 += srcStride2;
#endif
    pImgYPad0 += srcStride2;
    pImgYPad1 += srcStride2;
    pImgYPad2 += srcStride2;
    pImgYPad3 += srcStride2;
    pImgYPad4 += srcStride2;
    pImgYPad5 += srcStride2;
    pImgYPad6 += srcStride2;
  }
}

template<AlfFilterType filtTypeCcAlf>
void AdaptiveLoopFilter::filterBlkCcAlf(const PelBuf& dstBuf, const CPelUnitBuf& recSrc, const Area& blkDst, const Area& blkSrc, const ComponentID compId, const AlfCoeff* filterCoeff, const ClpRngs& clpRngs, CodingStructure& cs
#if !ALF_IMPROVEMENT
                                      , int vbCTUHeight, int vbPos
#endif
#if JVET_AH0057_CCALF_COEFF_PRECISION
                                      , const int coeffPrec
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
                                      , const CPelUnitBuf& srcCrossChroma
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
                                      , const CPelUnitBuf& srcResi
#endif
                                       )
{
#if !ALF_IMPROVEMENT
  CHECK(1 << floorLog2(vbCTUHeight) != vbCTUHeight, "Not a power of 2");
#endif
  CHECK(!isChroma(compId), "Must be chroma");

  const SPS*     sps           = cs.slice->getSPS();
  ChromaFormat nChromaFormat   = sps->getChromaFormatIdc();
  const int clsSizeY           = 4;
  const int clsSizeX           = 4;
  const int      startHeight        = blkDst.y;
  const int      endHeight          = blkDst.y + blkDst.height;
  const int      startWidth         = blkDst.x;
  const int      endWidth           = blkDst.x + blkDst.width;

  const int scaleX = getComponentScaleX(compId, nChromaFormat);
  const int scaleY = getComponentScaleY(compId, nChromaFormat);

  CHECK( startHeight % clsSizeY, "Wrong startHeight in filtering" );
  CHECK( startWidth % clsSizeX, "Wrong startWidth in filtering" );
  CHECK( ( endHeight - startHeight ) % clsSizeY, "Wrong endHeight in filtering" );
  CHECK( ( endWidth - startWidth ) % clsSizeX, "Wrong endWidth in filtering" );

  CPelBuf srcBuf = recSrc.get(COMPONENT_Y);
#if JVET_AI0166_CCALF_CHROMA_SAO_INPUT
  const ptrdiff_t saoStride = recSrc.get(compId).stride;
  const Pel* recSAOPtr = recSrc.get(compId).buf + blkDst.y * saoStride + blkDst.x;
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
  ComponentID crossChromaCompId = compId == COMPONENT_Cb ? COMPONENT_Cr : COMPONENT_Cb;
  const ptrdiff_t crossChromaStride = srcCrossChroma.get( crossChromaCompId ).stride;
  const Pel* crossChromaPtr = srcCrossChroma.get( crossChromaCompId ).buf + blkDst.y * crossChromaStride + blkDst.x;
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
  const ptrdiff_t resiStride = srcResi.get( COMPONENT_Y ).stride;
  const Pel* resiPtr = srcResi.get( COMPONENT_Y ).buf + blkSrc.y * resiStride + blkSrc.x;
#endif
  const ptrdiff_t lumaStride   = srcBuf.stride;
  const ptrdiff_t chromaStride = dstBuf.stride;

  const Pel  *lumaPtr      = srcBuf.buf + blkSrc.y * lumaStride + blkSrc.x;
  Pel *       chromaPtr    = dstBuf.buf + blkDst.y * chromaStride + blkDst.x;

  for( int i = 0; i < endHeight - startHeight; i += clsSizeY )
  {
    for( int j = 0; j < endWidth - startWidth; j += clsSizeX )
    {
      for( int ii = 0; ii < clsSizeY; ii++ )
      {
        int row       = ii;
        int col       = j;
        Pel *srcSelf  = chromaPtr + col + row * chromaStride;
#if JVET_AI0166_CCALF_CHROMA_SAO_INPUT
        const Pel* srcSAOCross = recSAOPtr + col + row * saoStride;
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
        const Pel* crossChromaPtrTmp = crossChromaPtr + row * crossChromaStride + col;
#endif
        ptrdiff_t offset1 = lumaStride;
        ptrdiff_t offset2 = -lumaStride;
        ptrdiff_t offset3 = 2 * lumaStride;
#if JVET_X0071_LONGER_CCALF
        ptrdiff_t offset4 = -2 * lumaStride;
        ptrdiff_t offset5 = 3 * lumaStride;
        ptrdiff_t offset6 = -3 * lumaStride;
        ptrdiff_t offset7 = 4 * lumaStride;
        ptrdiff_t offset8 = -4 * lumaStride;
#endif
        row <<= scaleY;
        col <<= scaleX;
        const Pel *srcCross = lumaPtr + col + row * lumaStride;
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
        const Pel* srcResiCross = resiPtr + row * resiStride + col;
#endif
#if !ALF_IMPROVEMENT
        int pos = ((startHeight + i + ii) << scaleY) & (vbCTUHeight - 1);
        if (scaleY == 0 && (pos == vbPos || pos == vbPos + 1))
        {
          continue;
        }
        if (pos == (vbPos - 2) || pos == (vbPos + 1))
        {
          offset3 = offset1;
        }
        else if (pos == (vbPos - 1) || pos == vbPos)
        {
          offset1 = 0;
          offset2 = 0;
          offset3 = 0;
        }
#endif
        for (int jj = 0; jj < clsSizeX; jj++)
        {
          const int jj2     = (jj << scaleX);
          const int offset0 = 0;

          int sum = 0;
          const Pel currSrcCross = srcCross[offset0 + jj2];
#if JVET_AI0166_CCALF_CHROMA_SAO_INPUT
          const Pel currSrcSAOCross = srcSAOCross[offset0 + jj];
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
          const Pel crossChromaCurrDou = crossChromaPtrTmp[offset0 + jj] << 1;
#endif
#if JVET_X0071_LONGER_CCALF
          sum += filterCoeff[0] * (srcCross[offset8 + jj2] - currSrcCross);
          sum += filterCoeff[1] * (srcCross[offset6 + jj2] - currSrcCross);
          sum += filterCoeff[2] * (srcCross[offset4 + jj2] - currSrcCross);
          sum += filterCoeff[3] * (srcCross[offset2 + jj2] - currSrcCross);

          sum += filterCoeff[4] * (srcCross[offset0 + jj2 - 4] - currSrcCross);
          sum += filterCoeff[5] * (srcCross[offset0 + jj2 - 3] - currSrcCross);
          sum += filterCoeff[6] * (srcCross[offset0 + jj2 - 2] - currSrcCross);
          sum += filterCoeff[7] * (srcCross[offset0 + jj2 - 1] - currSrcCross);
          sum += filterCoeff[8] * (srcCross[offset0 + jj2 + 1] - currSrcCross);
          sum += filterCoeff[9] * (srcCross[offset0 + jj2 + 2] - currSrcCross);
          sum += filterCoeff[10] * (srcCross[offset0 + jj2 + 3] - currSrcCross);
          sum += filterCoeff[11] * (srcCross[offset0 + jj2 + 4] - currSrcCross);

          sum += filterCoeff[12] * (srcCross[offset1 + jj2 - 4] - currSrcCross);
          sum += filterCoeff[13] * (srcCross[offset1 + jj2 - 3] - currSrcCross);
          sum += filterCoeff[14] * (srcCross[offset1 + jj2 - 2] - currSrcCross);
          sum += filterCoeff[15] * (srcCross[offset1 + jj2 - 1] - currSrcCross);
          sum += filterCoeff[16] * (srcCross[offset1 + jj2 - 0] - currSrcCross);
          sum += filterCoeff[17] * (srcCross[offset1 + jj2 + 1] - currSrcCross);
          sum += filterCoeff[18] * (srcCross[offset1 + jj2 + 2] - currSrcCross);
          sum += filterCoeff[19] * (srcCross[offset1 + jj2 + 3] - currSrcCross);
          sum += filterCoeff[20] * (srcCross[offset1 + jj2 + 4] - currSrcCross);

          sum += filterCoeff[21] * (srcCross[offset3 + jj2] - currSrcCross);
          sum += filterCoeff[22] * (srcCross[offset5 + jj2] - currSrcCross);
          sum += filterCoeff[23] * (srcCross[offset7 + jj2] - currSrcCross);
#if JVET_AI0166_CCALF_CHROMA_SAO_INPUT
          sum += filterCoeff[24] * (srcSAOCross[-1 * saoStride + jj + 0] - currSrcSAOCross);
          sum += filterCoeff[25] * (srcSAOCross[+0 * saoStride + jj - 1] - currSrcSAOCross);
          sum += filterCoeff[26] * (srcSAOCross[+0 * saoStride + jj + 1] - currSrcSAOCross);
          sum += filterCoeff[27] * (srcSAOCross[+1 * saoStride + jj + 0] - currSrcSAOCross);
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
          sum += filterCoeff[28] * ( crossChromaPtrTmp[-2 * crossChromaStride + jj + 0] + crossChromaPtrTmp[+2 * crossChromaStride + jj + 0] - crossChromaCurrDou );
          sum += filterCoeff[29] * ( crossChromaPtrTmp[-1 * crossChromaStride + jj + 0] + crossChromaPtrTmp[+1 * crossChromaStride + jj + 0] - crossChromaCurrDou );
          sum += filterCoeff[30] * ( crossChromaPtrTmp[+0 * crossChromaStride + jj - 2] + crossChromaPtrTmp[+0 * crossChromaStride + jj + 2] - crossChromaCurrDou );
          sum += filterCoeff[31] * ( crossChromaPtrTmp[+0 * crossChromaStride + jj - 1] + crossChromaPtrTmp[+0 * crossChromaStride + jj + 1] - crossChromaCurrDou );
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
          sum += filterCoeff[32] * ( srcResiCross[-1 * resiStride + jj2 + 0] );
          sum += filterCoeff[33] * ( srcResiCross[+1 * resiStride + jj2 + 0] );
          sum += filterCoeff[34] * ( srcResiCross[+0 * resiStride + jj2 - 1] );
          sum += filterCoeff[35] * ( srcResiCross[+0 * resiStride + jj2 + 1] );
#endif
#else
          sum += filterCoeff[0] * (srcCross[offset2 + jj2    ] - currSrcCross);
          sum += filterCoeff[1] * (srcCross[offset0 + jj2 - 1] - currSrcCross);
          sum += filterCoeff[2] * (srcCross[offset0 + jj2 + 1] - currSrcCross);
          sum += filterCoeff[3] * (srcCross[offset1 + jj2 - 1] - currSrcCross);
          sum += filterCoeff[4] * (srcCross[offset1 + jj2    ] - currSrcCross);
          sum += filterCoeff[5] * (srcCross[offset1 + jj2 + 1] - currSrcCross);
          sum += filterCoeff[6] * (srcCross[offset3 + jj2    ] - currSrcCross);
#endif
#if JVET_AH0057_CCALF_COEFF_PRECISION
          sum = (sum + ((1 << coeffPrec) >> 1)) >> coeffPrec;
#else
          sum = (sum + (1 << COEFF_SCALE_BITS >> 1)) >> COEFF_SCALE_BITS;
#endif

          const int offset = 1 << clpRngs.comp[compId].bd >> 1;
          sum = ClipPel(sum + offset, clpRngs.comp[compId]) - offset;
          sum += srcSelf[jj];
          srcSelf[jj] = ClipPel(sum, clpRngs.comp[compId]);
        }
      }
    }

    chromaPtr += chromaStride * clsSizeY;
#if JVET_AI0166_CCALF_CHROMA_SAO_INPUT
    recSAOPtr += saoStride * clsSizeY;
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
    crossChromaPtr += crossChromaStride * clsSizeY;
#endif
    lumaPtr += lumaStride * clsSizeY << getComponentScaleY(compId, nChromaFormat);
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
    resiPtr += resiStride * clsSizeY << getComponentScaleY(compId, nChromaFormat);
#endif
  }
}

#if JVET_AJ0188_CODING_INFO_CLASSIFICATION
void AdaptiveLoopFilter::textureClassMapping(AlfClassifier **classifier, const Area& blk, int classifierIdx, int subBlkSize, AlfClassifier **classifierCodingInfo )
{
  CHECK(classifierIdx != 0, "Wrong Classifier Index for DBF-BS Mapping");

  int bsMappingTable[2][25] =
  {
    //A: (0)(12)(3)(4)
    //D: (0)(12)(34)
    //4A x 3D
    {
      0, 1, 1, 2, 2,
      3, 4, 4, 5, 5,
      3, 4, 4, 5, 5,
      6, 7, 7, 8, 8,
      9, 10, 10, 11, 11,
    },
    //4A x 3D
    {
      0, 1, 1, 2, 2,
      3, 4, 4, 5, 5,
      3, 4, 4, 5, 5,
      6, 7, 7, 8, 8,
      9, 10, 10, 11, 11,
    },
  };

  int width  = blk.width;
  int height = blk.height;
  int posY   = blk.pos().y;
  int posX   = blk.pos().x;

  int bsUnit       = 0;
  int transposeIdx = 0;
  int classIdx     = 0;
  int classIdxMap  = 0;
  int bsClassOffet = 12;

  for(int y = 0; y < height; y += subBlkSize)
  {
    for(int x = 0; x < width; x += subBlkSize)
    {
      bsUnit = classifierCodingInfo[posY + y][posX + x] >> 1;

      transposeIdx = classifier[posY + y][posX + x] & 0x3;
      classIdx     = classifier[posY + y][posX + x] >> 2;

      classIdxMap = bsMappingTable[bsUnit][classIdx] + bsUnit * bsClassOffet;

      classIdxMap = (classIdxMap << 2) + transposeIdx;

      for(int ii = 0; ii < subBlkSize; ii++)
      {
        for(int jj = 0; jj < subBlkSize; jj++)
        {
          int curPosY = posY + y + ii;
          int curPosX = posX + x + jj;
          classifier[curPosY][curPosX] = classIdxMap;
        }
      }
      //Unit 2x2
    }
  }
}

void AdaptiveLoopFilter::calcAlfLumaCodingInfoBlk( CodingStructure& cs, AlfClassifier** classifier, const Area &blkDst, const Area &blkSrc, const CPelBuf& srcLuma, int subBlkSize, int classifierIdx, int bitDepth, const CPelBuf& srcLumaResi, uint32_t **buffer, const CPelBuf& srcCodingInfo )
{

  const bool isIntraSlice = cs.slice->isIntra();
  const bool calcResi = !isIntraSlice;

  const Pel *srcResiPtr = srcLumaResi.buf;
  const ptrdiff_t  srcResiStride = srcLumaResi.stride;
  const ptrdiff_t  yOffset = blkSrc.pos().y * srcResiStride;
  const Pel *srcResi0 = &srcResiPtr[yOffset];
  const ptrdiff_t srcResiStride2 = srcResiStride * 2;

  const Pel *srcResiUp = srcResi0 - 1 * srcResiStride + blkSrc.pos().x - 1;

  const Pel *srcResiDn = srcResiUp + srcResiStride;

  if( calcResi )
  {
    //2x2 sum
    for (int i = 0; i < blkSrc.height + 1 * 2; i += 2)
    {
      for (int j = 0; j < blkSrc.width + 1 * 2; j += 2)
      {
        buffer[i >> 1][j >> 1] = abs(srcResiUp[j]) + abs(srcResiUp[j + 1]) + abs(srcResiDn[j]) + abs(srcResiDn[j + 1]);
      }
      srcResiUp += srcResiStride2;
      srcResiDn += srcResiStride2;
    }
  }

  const ptrdiff_t srcCodingInfoStride = srcCodingInfo.stride;
  const Pel* srcCodingInfoPtr = srcCodingInfo.buf + blkSrc.pos().y * srcCodingInfoStride + blkSrc.pos().x;
  const Pel* srcCodingInfoPtr0 = srcCodingInfoPtr;
  const Pel* srcCodingInfoPtr1 = srcCodingInfoPtr;

  for (int i = 0; i < blkDst.height; i += subBlkSize)
  {
    for (int j = 0; j < blkDst.width; j += subBlkSize)
    {
      int classIdxResi = 0;
      if( calcResi )
      {
        int i2 = i >> 1;
        int j2 = j >> 1;

        int sum = buffer[i2][j2] + buffer[i2][j2 + 1] + buffer[i2 + 1][j2] + buffer[i2 + 1][j2 + 1];
        int shiftOffset = 6;

        int avgResi = sum >> (bitDepth - shiftOffset);
        int highResiTh = +4;
        classIdxResi = avgResi > highResiTh ? 1 : 0;
      }

      int classIdxCodingInfo = 0;
      srcCodingInfoPtr0 = srcCodingInfoPtr + i * srcCodingInfoStride + j;
      srcCodingInfoPtr1 = srcCodingInfoPtr0 + srcCodingInfoStride;
      classIdxCodingInfo = ( srcCodingInfoPtr0[+0] + srcCodingInfoPtr0[+1] + srcCodingInfoPtr1[+0] + srcCodingInfoPtr1[+1] ) > 0 ? 1 : 0;

      for (int ii = blkDst.y + i; ii < blkDst.y + i + subBlkSize; ii++)
      {
        for (int jj = blkDst.x + j; jj < blkDst.x + j + subBlkSize; jj++)
        {
          //0: BS0 Resi0, 1:BS0 Resi1, 2:BS1 Resi0 3:BS1 Resi1
          // A >> 1 = BS
          // A - ( A >> 1) * 2
          classifier[ii][jj] = classIdxCodingInfo * 2 + classIdxResi;
        }
      }

    }
  }

}
#endif

#if JVET_AJ0188_CODING_INFO_CLASSIFICATION || JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF || JVET_AD0222_ALF_RESI_CLASS \
  || JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
PelUnitBuf AdaptiveLoopFilter::padSubBuf(CodingStructure& cs, PelStorage& srcBuf, PelStorage& dstBuf, const ChromaFormat format, PaddingInfo &paddingInfo, bool padDone)
{
  if( paddingInfo.padding == false )
  {
    return srcBuf.getBuf(cs.area);
  }
  PelUnitBuf buf = dstBuf.subBuf( UnitArea( format, Area( 0, 0, paddingInfo.wBuf, paddingInfo.hBuf ) ) );
  const int w = paddingInfo.xEnd - paddingInfo.xStart;
  const int h = paddingInfo.yEnd - paddingInfo.yStart;
  
  if( !padDone )
  {    
    buf.copyFrom( srcBuf.subBuf( UnitArea( format, Area( paddingInfo.xStart - ( paddingInfo.clipL ? 0 : MAX_ALF_PADDING_SIZE ), paddingInfo.yStart - ( paddingInfo.clipT ? 0 : MAX_ALF_PADDING_SIZE ), paddingInfo.wBuf, paddingInfo.hBuf ) ) ) );
    // pad top-left unavailable samples for raster slice
    if( paddingInfo.xStart == paddingInfo.xPos && paddingInfo.yStart == paddingInfo.yPos && ( paddingInfo.rasterSliceAlfPad & 1 ) )
    {
      buf.padBorderPel( MAX_ALF_PADDING_SIZE, 1 );
    }
    // pad bottom-right unavailable samples for raster slice
    if( paddingInfo.xEnd == paddingInfo.xPos + paddingInfo.width && paddingInfo.yEnd == paddingInfo.yPos + paddingInfo.height && ( paddingInfo.rasterSliceAlfPad & 2 ) )
    {
      buf.padBorderPel( MAX_ALF_PADDING_SIZE, 2 );
    }
#if JVET_AA0095_ALF_MIRRORED_PADDING
    buf.mirrorBorderPel( MAX_ALF_PADDING_SIZE );
#else
    buf.extendBorderPel( MAX_ALF_PADDING_SIZE );
#endif
    //mirroredPaddingForAlf(cs, buf, MAX_ALF_PADDING_SIZE, true, false);
  }
  return buf.subBuf( UnitArea( format, Area( paddingInfo.clipL ? 0 : MAX_ALF_PADDING_SIZE, paddingInfo.clipT ? 0 : MAX_ALF_PADDING_SIZE, w, h ) ) );
}
#endif

#if JVET_AK0121_LOOPFILTERS_OFFSET_REFINEMENT
void AdaptiveLoopFilter::calcOffsetRefinement(CodingStructure& cs, PelUnitBuf& src0, PelUnitBuf& src1, PelUnitBuf& dst, int stageIdx, int refineIdx )
{
  const PreCalcValues& pcv = *cs.pcv;

  PelUnitBuf srcCodingInfo = m_tempBufCodingInfo.getBuf( cs.area );
#if JVET_AA0095_ALF_MIRRORED_PADDING
  srcCodingInfo.mirrorBorderPel( 4 );
#else
  srcCodingInfo.extendBorderPel( 4 );
#endif

  int ctuIdx = 0;

  const bool isAlfEnabled = cs.slice->getAlfEnabledFlag(COMPONENT_Y) && stageIdx > 0;
  AlfMode* alfCtuEnableFlag = isAlfEnabled ? cs.picture->getAlfModes( COMPONENT_Y ) : nullptr;

  for (int yPos = 0; yPos < pcv.lumaHeight; yPos += pcv.maxCUHeight)
  {
    for (int xPos = 0; xPos < pcv.lumaWidth; xPos += pcv.maxCUWidth)
    {
      const int width = (xPos + pcv.maxCUWidth > pcv.lumaWidth) ? (pcv.lumaWidth - xPos) : pcv.maxCUWidth;
      const int height = (yPos + pcv.maxCUHeight > pcv.lumaHeight) ? (pcv.lumaHeight - yPos) : pcv.maxCUHeight;

      Area blk(xPos, yPos, width, height);

      if( isAlfEnabled && alfCtuEnableFlag[ctuIdx] == AlfMode::OFF )
      {
        //No Need to Perform Refinement
        copyOffsetRefinementBlk(cs, src1, dst, blk);
      }
      else
      {
        calcOffsetRefinementBlk(cs, src0, src1, dst, srcCodingInfo, stageIdx, blk, refineIdx);
      }

      ctuIdx++;
    }
  }
}

void AdaptiveLoopFilter::calcOffsetRefinementBlk(CodingStructure& cs, PelUnitBuf& src0, PelUnitBuf& src1, PelUnitBuf& dst, PelUnitBuf& srcCodingInfo, int stageIdx, const Area& blk, int refineIdx )
{

  const int xPos = blk.pos().x;
  const int yPos = blk.pos().y;
  const int width = blk.width;
  const int height = blk.height;

  const ptrdiff_t src0Stride = src0.get(COMPONENT_Y).stride;
  const ptrdiff_t src1Stride = src1.get(COMPONENT_Y).stride;
  const ptrdiff_t dstStride = dst.get(COMPONENT_Y).stride;
  const ptrdiff_t codingInfoStride = srcCodingInfo.get(COMPONENT_Y).stride;
  Pel* src0Ptr = src0.get(COMPONENT_Y).buf + yPos * src0Stride + xPos;
  Pel* src1Ptr = src1.get(COMPONENT_Y).buf + yPos * src1Stride + xPos;
  Pel* dstPtr = dst.get(COMPONENT_Y).buf + yPos * dstStride + xPos;
  Pel* codingInfoPtr = srcCodingInfo.get(COMPONENT_Y).buf + yPos * codingInfoStride + xPos;

  const bool useDiffTh = cs.sps->getInloopOffsetRefineFunc() && !cs.slice->isIntra();

  int16_t log2Map[1024] =
  {
    0, 0, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5,
    6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6,
    6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6,
    7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7,
    7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7,
    7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7,
    7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7,
    8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8,
    8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8,
    8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8,
    8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8,
    8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8,
    8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8,
    8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8,
    8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8,
    9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9,
    9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9,
    9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9,
    9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9,
    9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9,
    9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9,
    9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9,
    9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9,
    9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9,
    9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9,
    9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9,
    9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9,
    9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9,
    9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9,
    9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9,
    9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9,
  };

  int paramA = 6, paramB = 31, paramC = 5;

  const int offsetThValue = ( 1 << cs.sps->getBitDepth(ChannelType::LUMA) ) - 1;
  int bdScale = std::max(0, cs.sps->getBitDepth(ChannelType::LUMA) - 10);

  int refineIdx0BoundThA = stageIdx ? 1 : 1;
  int refineIdx0BoundThB = stageIdx ? 3 : 3;

  int refineIdx1BoundThA = stageIdx ? 15 : 12;
  int refineIdx1BoundThB = stageIdx ? 12 : 9;

  for(int y = 0; y < height; y++)
  {
    for(int x = 0; x < width; x++)
    {
      int diff = src1Ptr[x] - src0Ptr[x];

      int absDiff = abs( diff );
      //Need Consider in SIMD
      int absDiffForLog2 = Clip3<int>(+0, +offsetThValue, absDiff) >> bdScale;

      int sign = diff < 0 ? +1 : -1; //inverse adjustment here

      int refine = 0;
      if( refineIdx == 1 )
      {
        bool isBound = codingInfoPtr[x] > 0 ? true : false;

        if( isBound )
        {
          absDiffForLog2 = useDiffTh ? ( absDiffForLog2 > refineIdx1BoundThB ? absDiffForLog2 : 0 ) : ( absDiffForLog2 > refineIdx1BoundThA ? absDiffForLog2 : 0 );
          refine = sign * ( ( paramA *  log2Map[absDiffForLog2] + paramB ) >> paramC );
        }
        else
        {
          refine = sign * ( ( paramA * log2Map[absDiffForLog2] + paramB ) >> paramC );
        }
      }
      else
      {
        bool isBound = codingInfoPtr[x] > 0 ? true : false;

        if( isBound )
        {
          absDiffForLog2 = useDiffTh ? ( absDiffForLog2 > refineIdx0BoundThB ? absDiffForLog2 : 0 ) : ( absDiffForLog2 > refineIdx0BoundThA ? absDiffForLog2 : 0 );
          refine = sign * ( ( paramA *  log2Map[absDiffForLog2] + paramB ) >> paramC );
        }
        else
        {
          refine = sign * ( ( paramA * log2Map[absDiffForLog2] + paramB ) >> paramC );
        }
      }

      dstPtr[x] = src1Ptr[x] + ( refine << bdScale );
    }
    src0Ptr += src0Stride;
    src1Ptr += src1Stride;
    dstPtr += dstStride;
    codingInfoPtr += codingInfoStride;
  }

}

void AdaptiveLoopFilter::copyOffsetRefinement(CodingStructure& cs, PelUnitBuf& src, PelUnitBuf& dst )
{
  const PreCalcValues& pcv = *cs.pcv;

  for (int yPos = 0; yPos < pcv.lumaHeight; yPos += pcv.maxCUHeight)
  {
    for (int xPos = 0; xPos < pcv.lumaWidth; xPos += pcv.maxCUWidth)
    {
      const int width = (xPos + pcv.maxCUWidth > pcv.lumaWidth) ? (pcv.lumaWidth - xPos) : pcv.maxCUWidth;
      const int height = (yPos + pcv.maxCUHeight > pcv.lumaHeight) ? (pcv.lumaHeight - yPos) : pcv.maxCUHeight;

      Area blk(xPos, yPos, width, height);

      const ptrdiff_t srcStride = src.get(COMPONENT_Y).stride;
      const ptrdiff_t dstStride = dst.get(COMPONENT_Y).stride;
      Pel* srcPtr = src.get(COMPONENT_Y).buf + blk.y * srcStride + blk.x;
      Pel* dstPtr = dst.get(COMPONENT_Y).buf + blk.y * dstStride + blk.x;

      for(int y = 0; y < blk.height; y++)
      {
        for(int x = 0; x < blk.width; x++)
        {
          dstPtr[x] = srcPtr[x];
        }
        srcPtr += srcStride;
        dstPtr += dstStride;
      }

    }
  }
}
void AdaptiveLoopFilter::copyOffsetRefinementBlk(CodingStructure& cs, PelUnitBuf& src, PelUnitBuf& dst, const Area& blk )
{
  const int xPos = blk.pos().x;
  const int yPos = blk.pos().y;
  const int width = blk.width;
  const int height = blk.height;

  const ptrdiff_t srcStride = src.get(COMPONENT_Y).stride;
  const ptrdiff_t dstStride = dst.get(COMPONENT_Y).stride;

  Pel* srcPtr = src.get(COMPONENT_Y).buf + yPos * srcStride + xPos;
  Pel* dstPtr = dst.get(COMPONENT_Y).buf + yPos * dstStride + xPos;

  for(int y = 0; y < height; y++)
  {
    for(int x = 0; x < width; x++)
    {
      dstPtr[x] = srcPtr[x];
    }
    srcPtr += srcStride;
    dstPtr += dstStride;
  }
}
#endif

#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
void AdaptiveLoopFilter::gaussFilterBlk(CodingStructure& cs, const CPelBuf& src, const Area& curBlk, const Area& blkDst, const CPelBuf& srcBeforeDb, PelBuf& recGauss, const ClpRng& clpRng, const Pel clippingValues[4])
{
  ptrdiff_t srcStride = srcBeforeDb.stride;
  ptrdiff_t dstStride = recGauss.stride;
  int xPosSrc = curBlk.pos().x;
  int yPosSrc = curBlk.pos().y;
  int xPosDst = blkDst.pos().x;
  int yPosDst = blkDst.pos().y;

  int width = curBlk.size().width;
  int height = curBlk.size().height;

  const int shift = 10;
  const int numCoeff = 12;

  int diffTH = 32 << std::max(0, cs.sps->getBitDepth(ChannelType::LUMA) - 10);

  int gaussTable[25] =
  {
    8, 22, 30, 22, 22, 60, 85, 60, 22, 8, 30, 85, 119, 85, 30, 8, 22, 60, 85, 60, 22, 22, 30, 22, 8,
  };

  int gaussClipTable[25] =
  {
    3, 2, 1, 2, 2, 1, 0, 1, 2, 3, 1, 0, 0, 0, 1, 3, 2, 1, 0, 1, 2, 2, 1, 2, 3,
  };

  Pel clipValueTable[numCoeff];
  for(int cIdx = 0; cIdx < numCoeff; cIdx++)
  {
    clipValueTable[cIdx] = clippingValues[gaussClipTable[cIdx]];
  }

  const Pel* srcPtr = srcBeforeDb.buf + yPosSrc * srcStride + xPosSrc;
  Pel* dstPtr = recGauss.buf + yPosDst * dstStride + xPosDst;

  const Pel *pImg0, *pImg1, *pImg2, *pImg3, *pImg4, *pImg5, *pImg6;

  for( int i = 0; i < height; i++)
  {
    for (int j = 0; j < width; j++)
    {
      pImg0 = srcPtr + i * srcStride + j;

      pImg1 = pImg0 + srcStride;
      pImg2 = pImg0 - srcStride;
      pImg3 = pImg1 + srcStride;
      pImg4 = pImg2 - srcStride;
      pImg5 = pImg3 + srcStride;
      pImg6 = pImg4 - srcStride;

      int sum = 0;
      int curr = pImg0[+0];
      //Add Gauss Filter Process Here
      Pel refSample[numCoeff];

      refSample[0] = clipALF(clipValueTable[0], curr, pImg6[+0], pImg5[-0]);

      refSample[1] = clipALF(clipValueTable[1], curr, pImg4[-1], pImg3[+1]);
      refSample[2] = clipALF(clipValueTable[2], curr, pImg4[-0], pImg3[+0]);
      refSample[3] = clipALF(clipValueTable[3], curr, pImg4[+1], pImg3[-1]);

      refSample[4] = clipALF(clipValueTable[4], curr, pImg2[-2], pImg1[+2]);
      refSample[5] = clipALF(clipValueTable[5], curr, pImg2[-1], pImg1[+1]);
      refSample[6] = clipALF(clipValueTable[6], curr, pImg2[-0], pImg1[+0]);
      refSample[7] = clipALF(clipValueTable[7], curr, pImg2[+1], pImg1[-1]);
      refSample[8] = clipALF(clipValueTable[8], curr, pImg2[+2], pImg1[-2]);

      refSample[9]  = clipALF(clipValueTable[9] , curr, pImg0[-3], pImg0[+3]);
      refSample[10] = clipALF(clipValueTable[10], curr, pImg0[-2], pImg0[+2]);
      refSample[11] = clipALF(clipValueTable[11], curr, pImg0[-1], pImg0[+1]);

      for(int c = 0; c < numCoeff; c++)
      {
        sum += refSample[c] * gaussTable[c];
      }

      sum += 1 << (shift - 1);
      sum >>= shift;

      int diff = Clip3<int>(-diffTH, +diffTH, sum);
      sum = curr + diff;

      dstPtr[i * dstStride + j] = ClipPel(sum, clpRng);

    }//width
  }//height

}

void AdaptiveLoopFilter::deriveGaussResultsCtuBoundary(CodingStructure& cs, PelBuf& recGauss, const CPelBuf& srcLuma, const CPelBuf& srcLumaBeforeDb, const Area& blkDst, const ClpRng& clpRng, const Pel clippingValues[4], AlfMode* mode, PaddingInfo p )
{
  //blk
  int yPos = blkDst.pos().y;
  int xPos = blkDst.pos().x;
  int ctuIdx = ( yPos / m_maxCUHeight ) * m_numCTUsInWidth + ( xPos / m_maxCUWidth );

  int width = blkDst.size().width;
  int height = blkDst.size().height;
  int padSize = ALF_PADDING_SIZE_GAUSS;
  int maxBoundaryNum = 8;
  int numSampleForSIMD = 8;

  int ctuStride = m_numCTUsInWidth;
  Area blkCur[8];
  bool isBoundaryValid[8] = { false }; //left, right, top, bottom, topleft, topright, bottomleft, bottomright
  bool isNeighborAvai[8] = { false }; //left, right, top, bottom, topleft, topright, bottomleft, bottomright

  isBoundaryValid[0] = xPos > 0 ? true : false;
  isBoundaryValid[1] = xPos + width < m_picWidth ? true : false;
  isBoundaryValid[2] = yPos > 0 ? true : false;
  isBoundaryValid[3] = yPos + height < m_picHeight ? true : false;
  isBoundaryValid[4] = isBoundaryValid[0] && isBoundaryValid[2];
  isBoundaryValid[5] = isBoundaryValid[1] && isBoundaryValid[2];
  isBoundaryValid[6] = isBoundaryValid[0] && isBoundaryValid[3];
  isBoundaryValid[7] = isBoundaryValid[1] && isBoundaryValid[3];

  Area blkZero = Area(xPos, yPos, 0, 0);
  int extraSize = numSampleForSIMD;

  blkCur[0] = isBoundaryValid[0] ? Area(xPos - extraSize, yPos, extraSize, height) : blkZero;
  blkCur[1] = isBoundaryValid[1] ? Area(xPos + width, yPos, extraSize, height) : blkZero;
  blkCur[2] = isBoundaryValid[2] ? Area(xPos, yPos - extraSize, width, extraSize) : blkZero;
  blkCur[3] = isBoundaryValid[3] ? Area(xPos, yPos + height, width, extraSize) : blkZero;
  blkCur[4] = isBoundaryValid[4] ? Area(xPos - extraSize, yPos - extraSize, extraSize, extraSize) : blkZero;
  blkCur[5] = isBoundaryValid[5] ? Area(xPos + width, yPos - extraSize, extraSize, extraSize) : blkZero;
  blkCur[6] = isBoundaryValid[6] ? Area(xPos - extraSize, yPos + height, extraSize, extraSize) : blkZero;
  blkCur[7] = isBoundaryValid[7] ? Area(xPos + width, yPos + height, extraSize, extraSize) : blkZero;

  isNeighborAvai[0] = isBoundaryValid[0] ? isAlfLumaOnline(mode[ctuIdx - 1]) : false;
  //isNeighborAvai[1] = isBoundaryValid[1] ? ctuEnableFlagLuma[ctuIdx + 1] && ctuEnableOnlineLuma[ctuIdx + 1] : false;
  isNeighborAvai[2] = isBoundaryValid[2] ? isAlfLumaOnline(mode[ctuIdx - ctuStride]) : false;
  //isNeighborAvai[3] = isBoundaryValid[3] ? ctuEnableFlagLuma[ctuIdx + ctuStride] && ctuEnableOnlineLuma[ctuIdx + ctuStride] : false;
  isNeighborAvai[4] = isBoundaryValid[4] ? isAlfLumaOnline(mode[ctuIdx - ctuStride - 1]) : false;
  isNeighborAvai[5] = isBoundaryValid[5] ? isAlfLumaOnline(mode[ctuIdx - ctuStride + 1])  : false;
  //isNeighborAvai[6] = isBoundaryValid[6] ? ctuEnableFlagLuma[ctuIdx + ctuStride - 1] && ctuEnableOnlineLuma[ctuIdx + ctuStride - 1] : false;
  //isNeighborAvai[7] = isBoundaryValid[7] ? ctuEnableFlagLuma[ctuIdx + ctuStride + 1] && ctuEnableOnlineLuma[ctuIdx + ctuStride + 1] : false;

  for (int boundaryIdx = 0; boundaryIdx < maxBoundaryNum; boundaryIdx++)
  {
    if (isBoundaryValid[boundaryIdx] && !isNeighborAvai[boundaryIdx])
    {
      deriveGaussResultsBlk(cs, srcLuma, srcLumaBeforeDb, recGauss, blkCur[boundaryIdx], blkCur[boundaryIdx], clpRng, clippingValues );
    }
  }

  const ptrdiff_t stride = recGauss.stride;
  Pel* srcBuf = recGauss.buf;

  if (!isBoundaryValid[0]) //left
  {
    Pel* src = srcBuf + yPos * stride + xPos;
    for (int y = 0; y < height; y++)
    {
      for (int x = 0; x < padSize; x++)
      {
#if JVET_AA0095_ALF_MIRRORED_PADDING
        src[-1 - x] = src[0 + x];
#else
        src[-1 - x] = src[0];
#endif
      }
      src += stride;
    }
  }

  if (!isBoundaryValid[1]) //right
  {
    Pel* src = srcBuf + yPos * stride + xPos + width - 1;
    for (int y = 0; y < height; y++)
    {
      for (int x = 0; x < padSize; x++)
      {
#if JVET_AA0095_ALF_MIRRORED_PADDING
        src[1 + x] = src[0 - x];
#else
        src[1 + x] = src[0];
#endif
      }
      src += stride;
    }
  }

  if (!isBoundaryValid[2]) //top
  {
    Pel* src = srcBuf + yPos * stride + xPos;
    for (int y = 0; y < padSize; y++)
    {
#if JVET_AA0095_ALF_MIRRORED_PADDING
      memcpy(src - (y + 1) * stride, src + (y) * stride, sizeof(Pel) * width);
#else
      memcpy(src - (y + 1) * stride, src, sizeof(Pel) * width);
#endif
    }
  }

  if (!isBoundaryValid[3]) // bottom
  {
    Pel* src = srcBuf + (yPos + height - 1) * stride + xPos;
    for (int y = 0; y < padSize; y++)
    {
#if JVET_AA0095_ALF_MIRRORED_PADDING
      memcpy(src + (y + 1) * stride, src - (y) * stride, sizeof(Pel) * width);
#else
      memcpy(src + (y + 1) * stride, src, sizeof(Pel) * width);
#endif
    }
  }

  if (!isBoundaryValid[4]) //topleft
  {
    if (isBoundaryValid[2])
    {
      Pel* src = srcBuf + (yPos - 1) * stride;
      for (int y = 0; y < extraSize; y++)
      {
        for (int x = 0; x < padSize; x++)
        {
#if JVET_AA0095_ALF_MIRRORED_PADDING
          src[-1 - x] = src[0 + x];
#else
          src[-1 - x] = src[0];
#endif
        }
        src -= stride;
      }
    }
    else
    {
      int numX = isBoundaryValid[0] ? extraSize : padSize;
      Pel* src = srcBuf + yPos * stride + xPos - numX;
      for (int y = 0; y < padSize; y++)
      {
#if JVET_AA0095_ALF_MIRRORED_PADDING
        memcpy(src - (y + 1) * stride, src + (y) * stride, sizeof(Pel) * numX);
#else
        memcpy(src - (y + 1) * stride, src, sizeof(Pel) * numX);
#endif
      }
    }
  }

  if (!isBoundaryValid[5]) //topright
  {
    if (isBoundaryValid[2])
    {
      Pel* src = srcBuf + (yPos - 1 )* stride + xPos + width - 1;
      for (int y = 0; y < extraSize; y++)
      {
        for (int x = 0; x < padSize; x++)
        {
#if JVET_AA0095_ALF_MIRRORED_PADDING
          src[1 + x] = src[0 - x];
#else
          src[1 + x] = src[0];
#endif
        }
        src -= stride;
      }
    }
    else
    {
      int numX = isBoundaryValid[1] ? extraSize : padSize;
      Pel* src = srcBuf + yPos * stride + xPos + width;
      for (int y = 0; y < padSize; y++)
      {
#if JVET_AA0095_ALF_MIRRORED_PADDING
        memcpy(src - (y + 1) * stride, src + (y) * stride, sizeof(Pel)* numX);
#else
        memcpy(src - (y + 1) * stride, src, sizeof(Pel)* numX);
#endif
      }
    }
  }

  if (!isBoundaryValid[6]) //bottomleft
  {
    if (isBoundaryValid[3])
    {
      Pel* src = srcBuf + (yPos + height) * stride + xPos;
      for (int y = 0; y < extraSize; y++)
      {
        for (int x = 0; x < padSize; x++)
        {
#if JVET_AA0095_ALF_MIRRORED_PADDING
          src[-1 - x] = src[0 + x];
#else
          src[-1 - x] = src[0];
#endif
        }
        src += stride;
      }
    }
    else
    {
      int numX = isBoundaryValid[0] ? extraSize : padSize;
      Pel* src = srcBuf + (yPos + height - 1 ) * stride + xPos - numX;
      for (int y = 0; y < padSize; y++)
      {
#if JVET_AA0095_ALF_MIRRORED_PADDING
        memcpy(src + (y + 1) * stride, src - (y) * stride, sizeof(Pel) * numX);
#else
        memcpy(src + (y + 1) * stride, src, sizeof(Pel) * numX);
#endif
      }
    }
  }

  if (!isBoundaryValid[7]) //bottomright
  {
    if (isBoundaryValid[3])
    {
      Pel* src = srcBuf + (yPos + height) * stride + xPos + width - 1;
      for (int y = 0; y < extraSize; y++)
      {
        for (int x = 0; x < padSize; x++)
        {
#if JVET_AA0095_ALF_MIRRORED_PADDING
          src[1 + x] = src[0 - x];
#else
          src[1 + x] = src[0];
#endif
        }
        src += stride;
      }
    }
    else
    {
      int numX = isBoundaryValid[1] ? extraSize : padSize;
      Pel* src = srcBuf + (yPos + height - 1) * stride + xPos + width;
      for (int y = 0; y < padSize; y++)
      {
#if JVET_AA0095_ALF_MIRRORED_PADDING
        memcpy(src + (y + 1) * stride, src - (y) * stride, sizeof(Pel)* numX);
#else
        memcpy(src + (y + 1) * stride, src, sizeof(Pel)* numX);
#endif
      }
    }
  }
}

void AdaptiveLoopFilter::paddingGaussResultsPic(PelStorage gaussPic)
{
  int padSize = ALF_PADDING_SIZE_GAUSS;
#if JVET_AA0095_ALF_MIRRORED_PADDING
  gaussPic.get(COMPONENT_Y).mirrorBorderPel(padSize);
#else
  gaussPic.get(COMPONENT_Y).extendBorderPel(padSize);
#endif
}

void AdaptiveLoopFilter::deriveGaussResultsBlk(CodingStructure& cs, const CPelBuf& srcLuma, const CPelBuf& srcLumaBeforeDb, PelBuf& recGauss, const Area& blkDst, const Area& blk, const ClpRng& clpRng, const Pel clippingValues[4] )
{
  bool useSimd = (blkDst.size().width % 8 == 0) && (blkDst.size().height % 2 == 0) ? true : false;

  if( useSimd )
  {
    m_gaussFilterBlk(cs, srcLuma, blk, blkDst, srcLumaBeforeDb, recGauss, clpRng, clippingValues );
  }
  else
  {
    gaussFilterBlk(cs, srcLuma, blk, blkDst, srcLumaBeforeDb, recGauss, clpRng, clippingValues );
  }
}

void AdaptiveLoopFilter::deriveGaussResults(CodingStructure& cs, const CPelBuf& srcLuma, const CPelBuf& srcLumaBeforeDb, PelBuf& recGauss, const Area& blkDst, const Area& blk, const ClpRng& clpRng, const Pel clippingValues[4] )
{
  deriveGaussResultsBlk(cs, srcLuma, srcLumaBeforeDb, recGauss, blkDst, blk, clpRng, clippingValues );
}
#endif

#if JVET_AI0084_ALF_RESIDUALS_SCALING
void  AdaptiveLoopFilter::alfAddCorrect( AlfClassifier** classifier, const PelUnitBuf& recDst, const CPelUnitBuf& recSrc, const Area& blkDst, int* idxCorr )
{
  const CPelBuf srcLuma = recSrc.get(COMPONENT_Y);
  PelBuf dstLuma = recDst.get(COMPONENT_Y);
  const ClpRng& clpRng = m_clpRngs.comp[COMPONENT_Y];

  const ptrdiff_t srcStride = srcLuma.stride;
  const ptrdiff_t dstStride = dstLuma.stride;

  const int startHeight = blkDst.y;
  const int endHeight = blkDst.y + blkDst.height;
  const int startWidth = blkDst.x;
  const int endWidth = blkDst.x + blkDst.width;

  const Pel* src = srcLuma.buf;
  Pel* dst = dstLuma.buf + blkDst.y * dstStride;

  const Pel*  pImgYPad0 = src + startHeight * srcStride + startWidth;
  const Pel* pImg0;

  Pel* pRec0 = dst + blkDst.x;
  Pel* pRec1 = pRec0 + dstStride;

#if ALF_IMPROVEMENT
  const int clsSizeY = 2;
  const int clsSizeX = 2;
#else
  const int clsSizeY = 4;
  const int clsSizeX = 4;
#endif

  const ptrdiff_t  dstStride2 = dstStride * clsSizeY;
  const ptrdiff_t  srcStride2 = srcStride * clsSizeY;

  const Pel currBase = 1 << (clpRng.bd - 1);
  const int adjustOffCorr = (1 << (shiftCorr + shiftPrecis - 1));
  const int offsetN = adjustOffCorr;
  const int offsetP = offsetN - 1;

  for (int i = 0; i < endHeight - startHeight; i += clsSizeY)
  {
    AlfClassifier* pClass = classifier[blkDst.y + i] + blkDst.x;

    for (int j = 0; j < endWidth - startWidth; j += clsSizeX)
    {
      AlfClassifier& cl = pClass[j];
#if ALF_IMPROVEMENT
      int classIdx = cl >> 2;
#else
      int classIdx = cl.classIdx;
#endif
      int sCorr = getScaleCorrInt( idxCorr[classIdx] );

      for (int ii = 0; ii < clsSizeY; ii++)
      {
        pRec1 = pRec0     + j + ii * dstStride;
        pImg0 = pImgYPad0 + j + ii * srcStride;

        for (int jj = 0; jj < clsSizeX; jj++)
        {
          const Pel curr = pImg0[+0];

          Pel dstO    = pRec1[jj];
          Pel corr    = dstO - currBase;
          Pel dstS    = curr + ((corr * sCorr + (corr > 0 ? offsetP : offsetN)) >> (shiftCorr + shiftPrecis));

          pRec1[jj]   = ClipPel( dstS, clpRng );
          pImg0++;
        }
      }
    }
    pRec0     += dstStride2;
    pRec1     += dstStride2;
    pImgYPad0 += srcStride2;
  }

}

void  AdaptiveLoopFilter::alfAddCorrectChroma( CodingStructure& cs, PelUnitBuf& tmpYuvRecSAO )
{
  int sBest[2];
  sBest[0] = cs.slice->getAlfScaleChroma(COMPONENT_Cb);
  sBest[1] = cs.slice->getAlfScaleChroma(COMPONENT_Cr);

  PelUnitBuf recYuvTmp = cs.getRecoBuf();

  const PreCalcValues& pcv = *cs.pcv;

  if ( sBest[0] == 0 && sBest[1] == 0 )
  {
    return;
  }

  int ccAlfUsedFlag[3];
  ccAlfUsedFlag[0] = false;
  ccAlfUsedFlag[1] = cs.slice->getCcAlfCbEnabledFlag() ? 1 : 0;
  ccAlfUsedFlag[2] = cs.slice->getCcAlfCrEnabledFlag() ? 1 : 0;;

  int alfUsedFlag[3];
  alfUsedFlag[0] = cs.slice->getAlfEnabledFlag(COMPONENT_Y) ? 1 : 0;
  alfUsedFlag[1] = cs.slice->getAlfEnabledFlag(COMPONENT_Cb) ? 1 : ccAlfUsedFlag[1];
  alfUsedFlag[2] = cs.slice->getAlfEnabledFlag(COMPONENT_Cr) ? 1 : ccAlfUsedFlag[2];

  int offset = (1 << (shiftCorrChroma - 1));

  const int offsetN = offset;
  const int offsetP = offsetN - 1;

  int shiftCorr = shiftCorrChroma;

  for ( int comp = 1; comp < MAX_NUM_COMPONENT; comp++ )
  {
    if ( !alfUsedFlag[comp] || sBest[comp-1] == 0 )
    {
      continue;
    }
    ComponentID compID  = ComponentID(comp);
    PelBuf& saoPelBuf   = tmpYuvRecSAO.get(compID);
    PelBuf& recPelBuf   = recYuvTmp.get(compID); 
    const int chromaScaleX = getComponentScaleX(compID, cs.getRecoBuf().chromaFormat);
    const int chromaScaleY = getComponentScaleY(compID, cs.getRecoBuf().chromaFormat);
    const ClpRng& clpRng = m_clpRngs.comp[comp];

    int ctuIdx = 0;
    for (int yPos = 0; yPos < pcv.lumaHeight; yPos += pcv.maxCUHeight)
    {
      for (int xPos = 0; xPos < pcv.lumaWidth; xPos += pcv.maxCUWidth)
      {        
        bool ccalfEnalbed = ccAlfUsedFlag[comp] && m_ccAlfFilterControl[comp - 1][ctuIdx];
        if (m_modes[compID][ctuIdx] == AlfMode::OFF && (!ccalfEnalbed))
        {
          ctuIdx++;
          continue;
        }

        const int width = ((xPos + pcv.maxCUWidth > pcv.lumaWidth) ? (pcv.lumaWidth - xPos) : pcv.maxCUWidth) >> chromaScaleX;
        const int height = ((yPos + pcv.maxCUHeight > pcv.lumaHeight) ? (pcv.lumaHeight - yPos) : pcv.maxCUHeight) >> chromaScaleY;
        Area blk( xPos >> chromaScaleX, yPos >> chromaScaleX, width, height );

        Pel* sao = saoPelBuf.buf + blk.y * saoPelBuf.stride + blk.x;
        Pel* rec = recPelBuf.buf + blk.y * recPelBuf.stride + blk.x;

        int sCorr = m_scaleCorrChroma[ sBest[comp - 1] ];

        for (int y = 0; y < height; y++)
        {
          for (int x = 0; x < width; x++)
          {
            int corr = rec[x] - sao[x];
            Pel dstS = sao[x] + ( (corr * sCorr + (corr > 0 ? offsetP : offsetN) ) >> shiftCorr);
            rec[x] = ClipPel( dstS, clpRng );
          }
          rec += recPelBuf.stride;
          sao += saoPelBuf.stride;
        }
        ctuIdx++;
      }
    }
  }
}

void  AdaptiveLoopFilter::storeAlfScalePrev( CodingStructure& cs, Slice& slice )
{
  if ( !cs.sps->getAlfScalePrevEnabled() )
  {
    return;
  }

  if ( slice.getSliceType() == I_SLICE )
  {
    return;
  }

  for (int f = 0; f < slice.getNumAlfApsIdsLuma(); f++)
  {
    int apsIdx = slice.getAlfApsIdsLuma()[f];

    APS* curAps = slice.getAlfAPSs()[apsIdx];
    if ( !curAps )
    {
      continue;
    }

    if ( curAps->getTemporalId() < cs.slice->getTLayer() )
    {
      continue;
    }

#if ALF_IMPROVEMENT
    AlfParam& alfParam = curAps->getAlfAPSParam();
    const int numAlts = alfParam.numAlternativesLuma;
#else
    const int numAlts = 1;
#endif
    for (int a = 0; a < numAlts; a++)
    {
      ScaleAlf& scaleAlfParam = slice.getAlfScale( f, a );
      if ( scaleAlfParam.initDone && !scaleAlfParam.usePrev ) 
      {
        getAlfScalePrev( apsIdx, a ) = scaleAlfParam.idxCorr;
      }
    }
  }
}

void AdaptiveLoopFilter::backupAlfScalePrev( std::vector<int> (&alfScalePrevBckup)[ALF_CTB_MAX_NUM_APS][ALF_MAX_NUM_ALTERNATIVES_LUMA] ) const
{
  for (int a = 0; a < ALF_CTB_MAX_NUM_APS; a++)
  {
    for (int b = 0; b < ALF_MAX_NUM_ALTERNATIVES_LUMA; b++)
    {
      alfScalePrevBckup[a][b] = m_idxCorrPrev[a][b];
    }
  }
}

void AdaptiveLoopFilter::restoreAlfScalePrev( const std::vector<int> (&alfScalePrevBckup)[ALF_CTB_MAX_NUM_APS][ALF_MAX_NUM_ALTERNATIVES_LUMA] )
{
  for (int a = 0; a < ALF_CTB_MAX_NUM_APS; a++)
  {
    for (int b = 0; b < ALF_MAX_NUM_ALTERNATIVES_LUMA; b++)
    {
      m_idxCorrPrev[a][b] = alfScalePrevBckup[a][b];
    }
  }
}

void  AdaptiveLoopFilter::getAlfScalePrev( CodingStructure& cs, Slice& slice )
{
  if ( !cs.sps->getAlfScalePrevEnabled() )
  {
    return;
  }

  if ( !cs.sps->getAlfScaleMode() )
  {
    return;
  }

  for (int f = 0; f < slice.getNumAlfApsIdsLuma(); f++)
  {
    int apsIdx = slice.getAlfApsIdsLuma()[f];

    APS* curAps = slice.getAlfAPSs()[apsIdx];
    if ( !curAps )
    {
      continue;
    }
#if ALF_IMPROVEMENT
    AlfParam& alfParam = curAps->getAlfAPSParam();
    const int numAlts = alfParam.numAlternativesLuma;
#else
    const int numAlts = 1;
#endif
    for (int a = 0; a < numAlts; a++)
    {
      ScaleAlf& scaleAlfParam = slice.getAlfScale( f, a );
      if ( scaleAlfParam.initDone && scaleAlfParam.usePrev ) 
      {
        scaleAlfParam.idxCorr = getAlfScalePrev( apsIdx, a );
      }
    }
  }
}

void  AdaptiveLoopFilter::resetAlfScalePrev( Slice& slice )
{
  if ( !slice.getSPS()->getAlfScalePrevEnabled() )
  {
    return;
  }
  static  bool  irapResetToBeDone = true;
  static  int   pocLastIRAP       = 0;

  if ( slice.getSliceType() == I_SLICE )
  {
    pocLastIRAP = slice.getPOC();
  }

  if ( slice.getSliceType() == I_SLICE || (pocLastIRAP < slice.getPOC() && irapResetToBeDone) )
  {
    if ( slice.getSliceType() == I_SLICE )
    {
      irapResetToBeDone = true;
    }
    else
    {
      irapResetToBeDone = false;
    }

    for (int i = 0; i < ALF_CTB_MAX_NUM_APS; i++)
    {
      for (int a = 0; a < ALF_MAX_NUM_ALTERNATIVES_LUMA; a++) 
      {
        std::vector<int>&  idxCorrPrev = getAlfScalePrev( i, a );
        idxCorrPrev.resize( MAX_NUM_ALF_CLASSES );
        std::memset( idxCorrPrev.data(), 0, sizeof(int) * MAX_NUM_ALF_CLASSES );
      }
    }
  }
}

void  AdaptiveLoopFilter::setAlfScaleMode( const int mode )
{
  m_nbCorr = nbCorrAlfScale[mode];
  m_scaleCorr.resize( m_nbCorr, oneCorr );
  if ( mode == 1 || mode == 2 )
  {
    CHECK( m_nbCorr != 5, "AdaptiveLoopFilter::setAlfScaleMode( mode=1 ) failed." );
    m_scaleCorr[0] = oneCorr ;
    m_scaleCorr[1] = oneCorr - 1 ;
    m_scaleCorr[2] = oneCorr - 2 ;
    m_scaleCorr[3] = oneCorr - 3 ;
    m_scaleCorr[4] = oneCorr + 1 ;
  }
  else if( mode == 3 )
  {
    CHECK( m_nbCorr != 9, "AdaptiveLoopFilter::setAlfScaleMode( mode=2 ) failed." );
    m_scaleCorr[0] = oneCorr;
    m_scaleCorr[1] = oneCorr - 1;
    m_scaleCorr[2] = oneCorr - 2;
    m_scaleCorr[3] = oneCorr - 3;
    m_scaleCorr[4] = oneCorr - 4;
    m_scaleCorr[5] = oneCorr - 6;
    m_scaleCorr[6] = oneCorr + 1;
    m_scaleCorr[7] = oneCorr + 2;
    m_scaleCorr[8] = oneCorr + 4;
  }

  m_nbCorrChroma = nbCorrChromaAlfScale[mode];
  m_scaleCorrChroma.resize( m_nbCorrChroma, oneCorrChroma );

  m_scaleCorrChroma[0] = oneCorrChroma; 
  m_scaleCorrChroma[1] = oneCorrChroma + 1;
  m_scaleCorrChroma[2] = oneCorrChroma - 3;
  m_scaleCorrChroma[3] = oneCorrChroma - 2;
  m_scaleCorrChroma[4] = oneCorrChroma - 1;
}

int   AdaptiveLoopFilter::getScaleCorrInt( const int s )
{
  CHECK( s < 0 || s >= m_nbCorr, "getScaleCorrInt() failed.");
  return m_scaleCorr[s];
}

double AdaptiveLoopFilter::getScaleCorrDouble( const int s )
{
  return (double)getScaleCorrInt( s ) / (double)oneCorr ;
}
#endif

#if JVET_AK0065_TALF
void AdaptiveLoopFilter::TAlfProcess(CodingStructure &cs)
{
  const auto talfControl = cs.slice->getTAlfControl();
  if(talfControl.enabledFlag)
  {
    getRefPics(cs);
    const ComponentID compId = COMPONENT_Y;
    PelUnitBuf recAfterALF  = cs.getRecoBuf();
    PelUnitBuf recBeforeALF = m_tempBuf.getBuf(cs.area);
    std::vector<TAlfFilterParam> params;
    
    APS** apss = cs.slice->getTAlfAPSs();
    for(auto apsId : talfControl.apsIds)
    {
      APS* aps = apss[apsId];
      params.push_back(aps->getTAlfAPSParam());
    }
    applyTAlfFilter(cs, compId, recAfterALF, recBeforeALF, params, m_tAlfCtbControl, talfControl);
  }
}

void AdaptiveLoopFilter::getRefPics(const CodingStructure &cs)
{
  m_refCombs.clear();
  const int curPoc = cs.slice->getPOC();
  for (int rplId = 0; rplId < (cs.slice->isInterB() ? 2 : 1); rplId++)
  {
    for (int refId = 0; refId < cs.slice->getNumRefIdx(RefPicList(rplId)); refId++)
    {
      if(cs.sps->getRprEnabledFlag())
      {
        const Picture* refPic = cs.slice->getRefPic(RefPicList(rplId), refId)->unscaledPic;
        if (refPic->getPicHeightInLumaSamples() != m_picHeight || refPic->getPicWidthInLumaSamples() != m_picWidth)
        {
          continue;
        }
      }
      const int refPoc = cs.slice->getRefPOC(RefPicList(rplId), refId);
      const int absPocDiff = abs(refPoc - curPoc);
      refComb curComb(RefPicList(rplId), refId, refPoc, absPocDiff);
      bool bIncluded = false;
      for(auto& cand: m_refCombs)
      {
        bIncluded |= (cand.poc == curComb.poc);
      }
      if(!bIncluded)
      {
        m_refCombs.push_back(curComb);
      }
    }
  }
  std::stable_sort(m_refCombs.begin(), m_refCombs.end(), [](const refComb& l, const refComb&r) { return l.absPocDiff < r.absPocDiff;} );
}

MotionInfo getMi(const CodingStructure &cs, const Position pos, const TAlfMode mode)
{
  const int sbbSize = TALF_SBB_SIZE;
  const int halfSbbSize = sbbSize >> 1;
  Position posCandList[] =
  {
    pos.offset(halfSbbSize, halfSbbSize),
    pos.offset(halfSbbSize, sbbSize),
    pos.offset(halfSbbSize, -1),
    pos.offset(sbbSize, halfSbbSize),
    pos.offset(-1, halfSbbSize),
    pos.offset(sbbSize, sbbSize),
    pos.offset(-1, -1),
    pos.offset(-1, sbbSize),
    pos.offset(sbbSize, -1)
  };

  if (!isMvTAlf(mode))
  {
    const PredictionUnit pu = *cs.getPU(pos, ChannelType::LUMA);
#if ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
    const int mvdSimilarityThresh = InterTM::Lib::getTMMvdThreshold(pu);
#else
    const int mvdSimilarityThresh = PU::getTMMvdThreshold(pu);
#endif
    bool isColPos = false;
    for (auto curPos: posCandList)
    {
      const PredictionUnit* targetPu = cs.getPU(curPos, ChannelType::LUMA);
      if (!targetPu)
      {
        continue;
      }
      MotionInfo mi = targetPu->getMotionInfo(curPos);
      if (mi.isInter && !mi.isIBCmot)
      {
        if (mi.interDir & 1)
        {
          Mv mv0 = mi.mv[0];
          isColPos |= (mv0.getAbsHor() <= mvdSimilarityThresh && mv0.getAbsVer() <= mvdSimilarityThresh);
        }
        if (mi.interDir > 1)
        {
          Mv mv1 = mi.mv[1];
          isColPos |= (mv1.getAbsHor() <= mvdSimilarityThresh && mv1.getAbsVer() <= mvdSimilarityThresh);
        }
      }
      if (isColPos)
      {
        return mi;
      }
    }
  }
  else
  {
    for (auto curPos: posCandList)
    {
      const PredictionUnit* targetPu = cs.getPU(curPos, ChannelType::LUMA);
      if (!targetPu)
      {
        continue;
      }
      MotionInfo mi = targetPu->getMotionInfo(curPos);
      if (mi.isInter && !mi.isIBCmot)
      {
        bool dirQualified = (isBiTalf(mode) && (mi.interDir == 3)) || (isFwdTAlf(mode) && (mi.interDir & 1)) || (mode == TAlfMode::BACKWARD_TALF_MV && (mi.interDir > 1));
        if (!dirQualified)
        {
          continue;
        }
        return mi;
      }
    }
  }

  return MotionInfo();
}

bool AdaptiveLoopFilter::getMotionOffset(const CodingStructure &cs, const Position pos, MvField* mvField, const TAlfMode mode, const int shapeIdx)
{
  const Position topLeft = pos;
  const Position bottomRight = pos.offset(TALF_SBB_SIZE, TALF_SBB_SIZE );

  MotionInfo mi = getMi(cs, pos, mode);
  if (mi == MotionInfo())
  {
    return false;
  }

  if (!isMvTAlf(mode))
  {
    bool posInPic = topLeft.x >= 0 && topLeft.y >= 0 && bottomRight.x <= (m_picWidth - 1) && bottomRight.y <= (m_picHeight - 1);
    if (!isFwdTAlf(mode))
    {
      return posInPic && m_refCombs.size() > 1;
    }
    else // isFwdTAlf(mode)
    {
      return posInPic && m_refCombs.size() > 0;
    }
  }
  else// isMvTAlf(mode)
  {
    if (mode == TAlfMode::BIDIR_TALF_MV && mi.interDir == 3)
    {
      if (cs.sps->getRprEnabledFlag())
      {
        const Picture* ref0 = cs.slice->getRefPic(REF_PIC_LIST_0, mi.refIdx[0])->unscaledPic;
        const Picture* ref1 = cs.slice->getRefPic(REF_PIC_LIST_1, mi.refIdx[1])->unscaledPic;
        if (ref0->getPicHeightInLumaSamples() != m_picHeight || ref0->getPicWidthInLumaSamples() != m_picWidth || ref1->getPicHeightInLumaSamples() != m_picHeight || ref1->getPicWidthInLumaSamples() != m_picWidth)
        {
          return false;
        }
      }
      Mv mv0 = mi.mv[0];
      mv0.changePrecision(MvPrecision::SIXTEENTH, MvPrecision::ONE);
      mvField[0].mv = mv0;
      mvField[0].refIdx = mi.refIdx[0];
      Mv mv1 = mi.mv[1];
      mv1.changePrecision(MvPrecision::SIXTEENTH, MvPrecision::ONE);
      mvField[1].mv = mv1;
      mvField[1].refIdx = mi.refIdx[1];
      CHECK(mi.refIdx[0] == NOT_VALID || mi.refIdx[1] == NOT_VALID, "mi.refIdx[0] == NOT_VALID || mi.refIdx[1] == NOT_VALID");
      const Position topLeftInPic0 = topLeft.offset(mv0.getHor(), mv0.getVer());
      const Position bottomRightInPic0 = bottomRight.offset(mv0.getHor(), mv0.getVer());
      bool  posInPic0 = (topLeftInPic0.x + TALF_EXT_SIZE) >= 0
        && (topLeftInPic0.y + TALF_EXT_SIZE) >= 0
        && bottomRightInPic0.x <= (m_picWidth - 1 + TALF_EXT_SIZE)
        && bottomRightInPic0.y <= (m_picHeight - 1 + TALF_EXT_SIZE);
      const Position topLeftInPic1 = topLeft.offset(mv1.getHor(), mv1.getVer());
      const Position bottomRightInPic1 = bottomRight.offset(mv1.getHor(), mv1.getVer());
      bool  posInPic1 = (topLeftInPic1.x + TALF_EXT_SIZE) >= 0
        && (topLeftInPic1.y + TALF_EXT_SIZE) >= 0
        && bottomRightInPic1.x <= (m_picWidth - 1 + TALF_EXT_SIZE)
        && bottomRightInPic1.y <= (m_picHeight - 1 + TALF_EXT_SIZE);   
      return posInPic0 && posInPic1;
    }
    else if (mode == TAlfMode::FORWARD_TALF_MV && (mi.interDir & 1))
    {
      if (cs.sps->getRprEnabledFlag())
      {
        const Picture* ref0 = cs.slice->getRefPic(REF_PIC_LIST_0, mi.refIdx[0])->unscaledPic;
        if (ref0->getPicHeightInLumaSamples() != m_picHeight || ref0->getPicWidthInLumaSamples() != m_picWidth)
        {
          return false;
        }
      }
      Mv mv0 = mi.mv[0];
      mv0.changePrecision(MvPrecision::SIXTEENTH, MvPrecision::ONE);
      mvField[0].mv = mv0;
      mvField[0].refIdx = mi.refIdx[0];
      CHECK(mi.refIdx[0] == NOT_VALID, "mi.refIdx[0] == NOT_VALID");
      const Position topLeftInPic0 = topLeft.offset(mv0.getHor(), mv0.getVer());
      const Position bottomRightInPic0 = bottomRight.offset(mv0.getHor(), mv0.getVer());
        bool  posInPic0 = (topLeftInPic0.x + TALF_EXT_SIZE) >= 0
        && (topLeftInPic0.y + TALF_EXT_SIZE) >= 0
        && bottomRightInPic0.x <= (m_picWidth - 1 + TALF_EXT_SIZE)
        && bottomRightInPic0.y <= (m_picHeight - 1 + TALF_EXT_SIZE);
      return posInPic0;
    }
    else if (mode == TAlfMode::BACKWARD_TALF_MV && (mi.interDir > 1))
    {
      if (cs.sps->getRprEnabledFlag())
      {
        const Picture* ref1 = cs.slice->getRefPic(REF_PIC_LIST_1, mi.refIdx[1])->unscaledPic;
        if (ref1->getPicHeightInLumaSamples() != m_picHeight || ref1->getPicWidthInLumaSamples() != m_picWidth)
        {
          return false;
        }
      }
      Mv mv1 = mi.mv[1];
      mv1.changePrecision(MvPrecision::SIXTEENTH, MvPrecision::ONE);
      mvField[1].mv = mv1;
      mvField[1].refIdx = mi.refIdx[1];
      CHECK(mi.refIdx[1] == NOT_VALID, "mi.refIdx[1] == NOT_VALID");
      const Position topLeftInPic1 = topLeft.offset(mv1.getHor(), mv1.getVer());
      const Position bottomRightInPic1 = bottomRight.offset(mv1.getHor(), mv1.getVer());
      bool  posInPic1 = (topLeftInPic1.x + TALF_EXT_SIZE) >= 0
        && (topLeftInPic1.y + TALF_EXT_SIZE) >= 0
        && bottomRightInPic1.x <= (m_picWidth - 1 + TALF_EXT_SIZE)
        && bottomRightInPic1.y <= (m_picHeight - 1 + TALF_EXT_SIZE);
      return posInPic1;
    }
  }
  return false;
}

void AdaptiveLoopFilter::setBiInput(Pel input[4][NUM_TALF_COEFF + 1][TALF_SBB_SIZE][TALF_SBB_SIZE], const CodingStructure& cs, const ComponentID compId, const CPelBuf& recBuf, const Pel clipMax[4][NUM_TALF_COEFF + 1], const Pel clipMin[4][NUM_TALF_COEFF + 1], const Position curPos, const int shapeIdx, const int picWidth, const int picHeight, const TAlfMode mode, std::vector<refComb>& refCombs,MvField* mvField, const int numOfClips
)
{
  bool isMv = isMvTAlf(mode);
  const CPelBuf& refBuf0 = isMv ? cs.slice->getRefPic(REF_PIC_LIST_0, mvField[0].refIdx)->unscaledPic->getRecoBuf(compId)
    : cs.slice->getRefPic(refCombs[0].rplId, refCombs[0].refId)->unscaledPic->getRecoBuf(compId);
  const CPelBuf& refBuf1 = isMv ? cs.slice->getRefPic(REF_PIC_LIST_1, mvField[1].refIdx)->unscaledPic->getRecoBuf(compId)
    : cs.slice->getRefPic(refCombs[1].rplId, refCombs[1].refId)->unscaledPic->getRecoBuf(compId);
  const Position posOffsetA(mvField[0].mv.getHor(), mvField[0].mv.getVer());
  const Position posOffsetB(mvField[1].mv.getHor(), mvField[1].mv.getVer());
  const Position* offsetTable = shapeIdx > 0 ? templateShape1 : templateShape0;
  Pel upper[NUM_TALF_COEFF];
  Pel lower[NUM_TALF_COEFF];
  for(int y = 0; y < TALF_SBB_SIZE; y++)
  {
    for(int x = 0; x < TALF_SBB_SIZE; x++)
    {
      Position sbbPos(curPos.offset(x, y));
      const Pel cVal = recBuf.at(sbbPos);
      Position refPosA(sbbPos.offset(posOffsetA));
      Position refPosB(sbbPos.offset(posOffsetB));

      for(int i = 0; i < NUM_TALF_COEFF; i++)
      {
        Position posA(refPosA.offset(offsetTable[i]));
        Position posB(refPosB.offset(offsetTable[i]));
        upper[i] = (refBuf0.at(posA) + refBuf1.at(posB)) >> 1;
      }
      for(int i = 1; i < NUM_TALF_COEFF; i++)
      {
        Position posA(refPosA - offsetTable[i]);
        Position posB(refPosB - offsetTable[i]);
        lower[i] = (refBuf0.at(posA) + refBuf1.at(posB)) >> 1;
      }
      lower[0] = cVal;

      for(int i = 0; i < NUM_TALF_COEFF; i++)
      {
        upper[i] -= cVal;
        lower[i] -= cVal;
      }

      // obtain four sets of clip values at encoder, one set of clip values at decoder.
      for (int clipIdx = 0; clipIdx < numOfClips; clipIdx++)
      {
        for(int i = 0; i < NUM_TALF_COEFF; i++)
        {
          input[clipIdx][i][y][x] = Clip3<Pel>(clipMin[clipIdx][i], clipMax[clipIdx][i], upper[i])
            + Clip3<Pel>(clipMin[clipIdx][i], clipMax[clipIdx][i], lower[i]);
        }
        input[clipIdx][NUM_TALF_COEFF][y][x] = cVal;
      }
    }
  }
}

void AdaptiveLoopFilter::setUniInput(Pel input[4][NUM_TALF_COEFF + 1][TALF_SBB_SIZE][TALF_SBB_SIZE], const CodingStructure& cs, const ComponentID compId, const CPelBuf& recBuf, const Pel clipMax[4][NUM_TALF_COEFF + 1], const Pel clipMin[4][NUM_TALF_COEFF + 1], const Position curPos, const int shapeIdx, const int picWidth, const int picHeight, const TAlfMode mode, std::vector<refComb>& refCombs, MvField* mvField, const int numOfClips
)
{
  bool refList = isFwdTAlf(mode) ? 0 : 1;
  bool isMv = isMvTAlf(mode);
  const CPelBuf& refBuf = isMv ? cs.slice->getRefPic(RefPicList(refList), mvField[refList].refIdx)->unscaledPic->getRecoBuf(compId)
    : cs.slice->getRefPic(refCombs[refList].rplId, refCombs[refList].refId)->unscaledPic->getRecoBuf(compId);
  const Position posOffset(mvField[refList].mv.getHor(), mvField[refList].mv.getVer());
  const Position* offsetTable = shapeIdx > 0 ? templateShape1 : templateShape0;
  Pel upper[NUM_TALF_COEFF];
  Pel lower[NUM_TALF_COEFF];
  for(int y = 0; y < TALF_SBB_SIZE; y++)
  {
    for(int x = 0; x < TALF_SBB_SIZE; x++)
    {
      Position sbbPos(curPos.offset(x, y));
      const Pel cVal = recBuf.at(sbbPos);
      Position refPos(sbbPos.offset(posOffset));
      for(int i = 0; i < NUM_TALF_COEFF; i++)
      {
        Position pos0(refPos.offset(offsetTable[i]));
        upper[i] = refBuf.at(pos0);
      }
      for(int i = 1; i < NUM_TALF_COEFF; i++)
      {
        Position pos1(refPos - offsetTable[i]);
        lower[i] = refBuf.at(pos1);
      }
      lower[0] = cVal;
      for(int i = 0; i < NUM_TALF_COEFF; i++)
      {
        upper[i] -= cVal;
        lower[i] -= cVal;
      }
      // obtain four sets of clip values at encoder, one set of clip values at decoder.
      for (int clipIdx = 0; clipIdx < numOfClips; clipIdx++)
      {
        for(int i = 0; i < NUM_TALF_COEFF; i++)
        {
          input[clipIdx][i][y][x] = Clip3<Pel>(clipMin[clipIdx][i], clipMax[clipIdx][i], upper[i]) + Clip3<Pel>(clipMin[clipIdx][i], clipMax[clipIdx][i], lower[i]);
        }
        input[clipIdx][NUM_TALF_COEFF][y][x] = cVal;
      }
    }
  }
}

void AdaptiveLoopFilter::filterBatchTAlf(Pel inputBatch[NUM_TALF_COEFF + 1][TALF_SBB_SIZE][TALF_SBB_SIZE], const AlfCoeff* filterCoeff, const Position pos, PelBuf &dstBuf, PelBuf &recBuf, const int numCoeff, const int offset, const int shift, const ClpRng& clpRng)
{
  for (int y = 0; y < TALF_SBB_SIZE; y++)
  {
    for (int x = 0; x < TALF_SBB_SIZE; x++)
    {
      int toAdd = 0;
      for(int i = 0; i < numCoeff; i++)
      {
        toAdd += filterCoeff[i] * inputBatch[i][y][x];
      }
      int signAdd = toAdd < 0 ? -1 : 1;
      toAdd = (abs(toAdd) + offset) >> shift;
      toAdd *= signAdd;
      dstBuf.at(pos.offset(x, y)) = ClipPel(dstBuf.at(pos.offset(x, y)) + toAdd, clpRng);
    }
  }
}

void AdaptiveLoopFilter::filterBlkTAlf(CodingStructure &cs, const ComponentID compId, PelBuf &recBuf0, PelBuf &recBuf1, const UnitArea& ctu, TAlfCtbParam& ctbControl, std::vector<TAlfFilterParam>& params, const TAlfControl talfControl)
{
  const int numCoeff = NUM_TALF_COEFF;
  int setIdx = ctbControl.setIdx;
  int filterIdx = ctbControl.filterIdx;
  const TAlfMode mode = talfControl.mode;
  const int isBiFilter = isBiTalf(mode);
  const int shapeIdx = params[setIdx].shapeIdx;
  const AlfCoeff*   filterCoeff = params[setIdx].coeff[filterIdx];
  const AlfClipIdx* clipIdx     = params[setIdx].clipIdx[filterIdx];
  const int shift = params[setIdx].shift[filterIdx];
  const int offset = 1 << (shift - 1);
  MvField mvField[2];
  Pel clipMax[4][NUM_TALF_COEFF + 1];
  Pel clipMin[4][NUM_TALF_COEFF + 1];
  for(int i = 0; i < numCoeff; i++)
  {
    clipMax[0][i] = m_alfClippingValues[toChannelType(compId)][clipIdx[i]];
    clipMin[0][i] = -clipMax[0][i];
  }
  Pel inputBatch[4][NUM_TALF_COEFF + 1][TALF_SBB_SIZE][TALF_SBB_SIZE];
  for(int y = ctu.blocks[compId].y; y < (ctu.blocks[compId].y + ctu.blocks[compId].height); y += TALF_SBB_SIZE)
  {
    for (int x = ctu.blocks[compId].x; x < (ctu.blocks[compId].x + ctu.blocks[compId].width); x += TALF_SBB_SIZE)
    {
      const Position pos(x, y);
      if (getMotionOffset(cs, pos, mvField, mode, shapeIdx))
      {
        m_setTAlfInput[isBiFilter](inputBatch, cs, compId, recBuf1, clipMax, clipMin, pos, shapeIdx, m_picWidth, m_picHeight, mode, m_refCombs, mvField, 1
          );
        m_filterBatchTAlf(inputBatch[0], filterCoeff, pos, recBuf0, recBuf1, numCoeff, offset, shift, cs.slice->clpRng(compId));
      }
    }
  }
}

void AdaptiveLoopFilter::applyTAlfFilter(CodingStructure &cs, const ComponentID compId, PelUnitBuf &recAfterALF, PelUnitBuf &recBeforeALF, std::vector<TAlfFilterParam>& params, TAlfCtbParam* tAlfControl, const TAlfControl talfControl)
{
  PelBuf recBuf0 = recAfterALF.get(compId);
  PelBuf recBuf1 = recBeforeALF.get(compId);
  int ctbIdx = 0;
  for( int yPos = 0; yPos < m_picHeight; yPos += m_maxCUHeight )
  {
    for( int xPos = 0; xPos < m_picWidth; xPos += m_maxCUWidth )
    {
      auto ctbControl = tAlfControl[ctbIdx];
      if (ctbControl.enabledFlag)
      {
        UnitArea ctuArea(cs.pcv->chrFormat, Area(xPos, yPos, m_maxCUWidth, m_maxCUHeight));
        UnitArea clippedCtu = clipArea(ctuArea, *cs.slice->getPic());
        filterBlkTAlf(cs, compId, recBuf0, recBuf1, clippedCtu, ctbControl, params, talfControl);
      }
      ctbIdx++;
    }
  }
}

int AdaptiveLoopFilter::groupSumTAlf(Pel* a, Pel* b)
{
  int sum = 0;
  for(int i = 0; i < 16; i++)
  {
    sum += a[i] * b[i];
  }
  return sum;
}
#endif

#if ENABLE_SIMD_OPT_ALF_CHOLESKY
int(*AdaptiveLoopFilter::m_fastCholeskyDec)(cholesky_matrix inpMatr, cholesky_matrix outMatr, int numEq);

int AdaptiveLoopFilter::fastCholeskyDec(cholesky_matrix inpMatr, cholesky_matrix outMatr, int numEq)
{
  for (int i = 0; i < numEq; i++)
  {
    cholesky_float_t scale = inpMatr[i][i];

#if JVET_AK0123_ALF_COEFF_RESTRICTION
    for (int k = 0; k < i; k++)
#else
    for (int k = i - 1; k >= 0; k--)
#endif
    {
      scale -= outMatr[k][i] * outMatr[k][i];
    }

    if (scale <= AdaptiveLoopFilter::cholesky_reg_sqr) // inpMatr is singular
    {
      return 0;
    }

    outMatr[i][i] = sqrt(scale);
    cholesky_float_t tmp = (cholesky_float_t)1 / outMatr[i][i];

    for (int j = i + 1; j < numEq; j++)
    {
      scale = inpMatr[i][j];
#if JVET_AK0123_ALF_COEFF_RESTRICTION
      for (int k = 0; k < i; k++)
#else
      for (int k = i - 1; k >= 0; k--)
#endif
      {
        scale -= outMatr[k][j] * outMatr[k][i];
      }

      outMatr[i][j] = scale * tmp; // Upper triangular
    }
  }

  return 1; // Signal that Cholesky factorization is successfully performed
}

#endif
